"""Export native sequential analyses and machine-readable ray checks."""
import argparse
import csv
import json
import math
from pathlib import Path
from zos_connect import ROOT, connect

ANALYSES = ['PrescriptionDataSettings','StandardSpot','FftMtf',
            'FieldCurvatureAndDistortion','LongitudinalAberration','LateralColor']
NAMES = ['Wide','Mid','Tele']
TARGETS = [50,100,150]

def csv_write(path, rows):
    if rows:
        with path.open('w',newline='',encoding='utf-8') as stream:
            writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

def native_rays(system,api,nsurf,requests):
    from System import Int32, Double
    tool = system.Tools.OpenBatchRayTrace()
    try:
        data = tool.CreateNormUnpol(len(requests),api.Tools.RayTrace.RaysType.Real,nsurf)
        for wave,hy,px,py in requests:
            data.AddRay(int(wave),0.,float(hy),float(px),float(py),getattr(api.Tools.RayTrace.OPDMode,'None'))
        tool.RunAndWaitForCompletion()
        data.StartReadingResults()
        read = next(m for t in data.GetType().GetInterfaces() if t.Name=='IRayTraceNormUnpolData'
                    for m in t.GetMethods() if m.Name=='ReadNextResult')
        params = read.GetParameters()
        types = {'System.Int32&':Int32,'System.Double&':Double}
        defaults = [types[str(p.ParameterType)](0) for p in params]
        output = []
        for _ in requests:
            values = data.ReadNextResult(*defaults)
            if not values[0]:
                raise RuntimeError('Batch ended prematurely')
            output.append(dict(zip((str(p.Name).lower() for p in params),values[1:])))
        return output
    finally:
        tool.Close()

def export_layout(system,config,path):
    tool = system.Tools.Layouts.OpenCrossSectionExport()
    try:
        tool.SaveImageAsFile = True
        tool.OutputFileName = str(path)
        tool.OutputPixelWidth = 1600
        tool.OutputPixelHeight = 650
        tool.NumberOfRays = 3
        tool.Configuration = config
        tool.RunAndWaitForCompletion()
        if not tool.Succeeded or not path.is_file():
            raise RuntimeError(str(tool.ErrorMessage))
    finally:
        tool.Close()

def analyze(system,api,out,analyses,fft_sampling,configurations=None):
    checks,first,prescription,errors = [],[],[],[]
    lde = system.LDE
    image = lde.NumberOfSurfaces-1
    operand = api.Editors.MFE.MeritOperandType
    if configurations is None:
        configurations=range(1,system.MCE.NumberOfConfigurations+1)
    for position,config in enumerate(configurations):
        system.MCE.SetCurrentConfiguration(config)
        name = NAMES[position]
        stem = name.lower()
        fields = system.SystemData.Fields
        angles = [fields.GetField(i).Y for i in range(1,fields.NumberOfFields+1)]
        maxfield = max(angles)
        wave_count = system.SystemData.Wavelengths.NumberOfWavelengths
        waves = [system.SystemData.Wavelengths.GetWavelength(i).Wavelength for i in range(1,wave_count+1)]
        surfaces = [lde.GetSurfaceAt(i) for i in range(1,image)]
        z = [0.]
        for s in surfaces:
            z.append(z[-1]+s.Thickness)
        for i,s in enumerate(surfaces,1):
            prescription.append(dict(config=name,surface=i,z_mm=z[i-1],radius_mm=s.Radius,
                                     thickness_mm=s.Thickness,glass=s.Material,semidiameter_mm=s.SemiDiameter))
        efl = system.MFE.GetOperandValue(operand.EFFL,0,0,0,0,0,0,0,0)
        fno = system.MFE.GetOperandValue(operand.WFNO,0,0,0,0,0,0,0,0)
        first.append(dict(config=name,target_efl_mm=TARGETS[position],efl_mm=efl,
                          efl_error_mm=efl-TARGETS[position],working_f_number=fno,
                          aperture_value=system.SystemData.Aperture.ApertureValue,
                          aperture_type=str(system.SystemData.Aperture.ApertureType),
                          detector_z_mm=z[-1],last_vertex_to_detector_mm=surfaces[-1].Thickness,
                          maximum_field_deg=maxfield))
        if maxfield:
            tags = [(i,w,px,py) for i in range(len(angles)) for w in range(1,wave_count+1)
                    for px,py in [(0,0),(0,-1),(0,1),(-1,0),(1,0),(.66,.66),(.66,-.66),(-.66,.66),(-.66,-.66)]]
            requests = [(w,angles[i]/maxfield,px,py) for i,w,px,py in tags]
            for (i,w,px,py),result in zip(tags,native_rays(system,api,image,requests)):
                checks.append(dict(config=name,field=i+1,field_deg=angles[i],wave_um=waves[w-1],
                                   px=px,py=py,**result))
        if analyses:
            for kind in ANALYSES:
                analysis = system.Analyses.New_Analysis(getattr(api.Analysis.AnalysisIDM,kind))
                try:
                    settings = analysis.GetSettings()
                    if kind=='FftMtf':
                        settings = settings.__implementation__
                        settings.MaximumFrequency = 50.
                        settings.SampleSize = getattr(api.Analysis.SampleSizes,f'S_{fft_sampling}x{fft_sampling}')
                    analysis.ApplyAndWaitForCompletion()
                    result = analysis.GetResults()
                    file = out/f'{stem}_{kind}.txt'
                    if not result.GetTextFile(str(file)) or not file.is_file():
                        raise RuntimeError('No analysis text returned')
                except Exception as exc:
                    errors.append(dict(config=name,analysis=kind,error=str(exc)))
                finally:
                    analysis.Close()
            try:
                export_layout(system,config,out/f'layout_{stem}.png')
            except Exception as exc:
                errors.append(dict(config=name,analysis='Layout',error=str(exc)))
    csv_write(out/'first_order_results.csv',first)
    csv_write(out/'prescription.csv',prescription)
    csv_write(out/'ray_checks.csv',checks)
    (out/'analysis_status.json').write_text(json.dumps(errors,indent=2),encoding='utf-8')

def main():
    p = argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('destination',type=Path)
    p.add_argument('--first-order-only',action='store_true')
    p.add_argument('--fft-sampling',type=int,choices=[512,1024,2048],default=512)
    args = p.parse_args()
    out = args.destination.resolve()
    out.mkdir(parents=True,exist_ok=True)
    with connect(args.design) as (system,api):
        analyze(system,api,out,not args.first_order_only,args.fft_sampling)

if __name__=='__main__':
    main()




