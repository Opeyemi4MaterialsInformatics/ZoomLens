"""Native multi-configuration DLS with mechanically paired MCE pickups."""
import argparse
import csv
import json
import math
from pathlib import Path
import numpy as np
from export_analysis import csv_write, export_layout, native_rays
from model import FIELDS, TARGETS, WAVES
from phase2_build import AIR, DATA, DETECTOR, GROUPS, IMAGE, LAST, gap_rows, fixed, matrix, save_new, set_fields, set_waves
from zos_connect import ROOT, connect

def zoom_targets(system):
    count=system.MCE.NumberOfConfigurations
    if count not in (3,11):
        raise ValueError(f'Expected three or eleven zoom configurations, got {count}')
    return np.linspace(50.,150.,count)

def nominal_fields(system):
    targets=zoom_targets(system)
    values=np.rad2deg(np.arctan(np.array([0.,17.5,np.hypot(17.5,17.5)])[None,:]/targets[:,None]))
    values[[0,(len(targets)-1)//2,-1]]=FIELDS
    return values

RIM = [(0.,0.),(0.,-1.),(0.,1.),(-1.,0.),(1.,0.),(.66,.66),(.66,-.66),(-.66,.66),(-.66,-.66)]

def azimuth_pupil():
    return [(0.,0.)]+[(r*math.cos(angle),r*math.sin(angle))
                      for r in (.25,.5,.75,.95,1.)
                      for angle in np.linspace(0,2*math.pi,24,endpoint=False)]

def add(system,api,label,parameters=(),target=0.,weight=0.):
    row = system.MFE.AddOperand()
    row.ChangeType(getattr(api.Editors.MFE.MeritOperandType,label))
    for j,value in enumerate(parameters,1):
        column = getattr(api.Editors.MFE.MeritColumn,f'Param{j}')
        cell = row.GetOperandCell(column)
        if isinstance(value,int):
            cell.IntegerValue = value
        else:
            cell.DoubleValue = float(value)
    row.Target = float(target)
    row.Weight = float(weight)
    return row

def build_merit(system,api,fraction,rgb,distortion_weight=.15,efl_weight=8.,focus_weight=.12,real_focus_weight=0.,contrast_weight=0.):
    mfe=system.MFE
    mfe.RemoveOperandsAt(1,mfe.NumberOfOperands)
    wizard=mfe.SEQOptimizationWizard2
    wizard.Type=api.Wizards.OptimizationTypes.RMS
    wizard.Criterion=api.Wizards.CriterionTypes.Spot
    wizard.Reference=api.Wizards.ReferenceTypes.Centroid
    wizard.UseAllConfigurations=True
    wizard.Rings=3
    wizard.Arms=api.Wizards.PupilArmsCount.Arms_6
    wizard.UseGlassBoundaryValues=False
    wizard.UseAirBoundaryValues=False
    wizard.OverallWeight=10.
    wizard.Apply()
    green=2 if rgb else 1
    for j in (1,2,3,4,5,7,8,9,10,11):
        if system.LDE.GetSurfaceAt(j).ConicCell.GetSolveData().Type==api.Editors.SolveType.Variable:
            add(system,api,'COGT',(j,),-12.,5.)
            add(system,api,'COLT',(j,),6.,5.)
    for j in (1,2,3,4,5,7,8,9,10,11):
        row=system.LDE.GetSurfaceAt(j)
        if str(row.Type).lower().startswith('evenasp'):
            limit=.8/(28. if j>=7 else 12.)**4
            add(system,api,'PMGT',(j,2),-limit,1.e7)
            add(system,api,'PMLT',(j,2),limit,1.e7)
    angles=nominal_fields(system)
    for i,target in enumerate(zoom_targets(system),1):
        add(system,api,'CONF',(i,))
        add(system,api,'EFFL',(green,),target,efl_weight)
        add(system,api,'LONA',(green,0,0.),0.,focus_weight)
        if real_focus_weight:
            for py in (.4,.7,.9):
                add(system,api,'REAY',(IMAGE,green,0.,0.,0.,py),0.,real_focus_weight)
        for j in AIR:
            add(system,api,'CTGT',(j,),.60,45.)
        for j in (3,9):
            add(system,api,'CTGT',(j,),1.2,35.)
        for j in (1,2,4,7,8,10):
            add(system,api,'ETGT',(j,),.70,20.)
        for j in (3,5,9):
            add(system,api,'ETGT',(j,),.65,15.)
        for fraction_y in (1,2):
            angle=angles[i-1,fraction_y]*fraction
            height=target*np.tan(np.deg2rad(angle))
            add(system,api,'REAY',(IMAGE,green,0.,angle/(angles[i-1,2]*fraction),0.,0.),height,distortion_weight)
        if contrast_weight and i in (1,(len(angles)+1)//2,len(angles)):
            add(system,api,'MECA',(0,1,10),0.,contrast_weight)
        if rgb:
            add(system,api,'AXCL',(1,3,0.),0.,.15)
            add(system,api,'LACL',(1,3),0.,.20)
    return float(mfe.CalculateMeritFunction())

def configure_pickups(system,api,variable):
    rows = gap_rows(system,api)
    mapping={system.MCE.GetOperandAt(r).Param1:r for r in range(1,system.MCE.NumberOfOperands+1)
             if system.MCE.GetOperandAt(r).Type==api.Editors.MCE.MultiConfigOperandType.THIC}
    for k in range(1,system.MCE.NumberOfConfigurations+1):
        system.MCE.SetCurrentConfiguration(k)
        values=[float(system.LDE.GetSurfaceAt(i).Thickness) for i in AIR]
        cells=[row.GetOperandCell(k) for row in rows]
        for index in (0,2):
            fixed(cells[index],values[index])
            if variable:
                cells[index].MakeSolveVariable()
        for destination,source in ((1,0),(3,2)):
            cell=cells[destination]
            fixed(cell,values[destination])
            if variable:
                data=cell.CreateSolveType(api.Editors.SolveType.ConfigPickup)
                pickup=data._S_ConfigPickup
                pickup.Configuration=k
                pickup.Operand=mapping[AIR[source]]
                pickup.ScaleFactor=-1.
                pickup.Offset=values[destination]+values[source]
                cell.SetSolveData(data)
                if abs(system.LDE.GetSurfaceAt(AIR[destination]).Thickness-values[destination])>1e-8:
                    raise RuntimeError(f'Pickup geometry mismatch in configuration {k}')

def variables(system,radii):
    for j in range(1,IMAGE):
        cell=system.LDE.GetSurfaceAt(j).RadiusCell
        (cell.MakeSolveVariable if j in radii else cell.MakeSolveFixed)()

def dls(system,api,cycles):
    tool=system.Tools.OpenLocalOptimization()
    try:
        tool.Algorithm=api.Tools.Optimization.OptimizationAlgorithm.DampedLeastSquares
        tool.Cycles=getattr(api.Tools.Optimization.OptimizationCycles,f'Fixed_{cycles}_Cycles')
        tool.NumberOfCores=4
        tool.RunAndWaitForCompletion()
        return [float(tool.InitialMeritFunction),float(tool.CurrentMeritFunction)]
    finally:
        tool.Close()

def value(system,api,kind,*parameters):
    return float(system.MFE.GetOperandValue(getattr(api.Editors.MFE.MeritOperandType,kind),
                                            *(list(parameters)+[0]*(8-len(parameters)))))

def props(system,api):
    out=[]
    for i in range(1,system.MCE.NumberOfConfigurations+1):
        system.MCE.SetCurrentConfiguration(i)
        lde=system.LDE
        z=[0.]
        radii=[float(lde.GetSurfaceAt(j).Radius) for j in range(1,IMAGE)]
        t=[float(lde.GetSurfaceAt(j).Thickness) for j in range(1,IMAGE)]
        materials=[str(lde.GetSurfaceAt(j).Material) for j in range(1,IMAGE)]
        apertures=[float(lde.GetSurfaceAt(j).SemiDiameter) for j in range(1,IMAGE+1)]
        for d in t:
            z.append(z[-1]+d)
        clearance=[]
        conics=[float(lde.GetSurfaceAt(j).Conic) for j in range(1,IMAGE)]
        clearance_surfaces=[]
        a4=[float(lde.GetSurfaceAt(j).GetSurfaceCell(api.Editors.LDE.SurfaceColumn.Par2).DoubleValue)
            if str(lde.GetSurfaceAt(j).Type).lower().startswith('evenasp') else 0. for j in range(1,IMAGE)]
        for j in [0,1,2,3,4,6,7,8,9]:
            nxt=j+2 if j==4 else j+1  # skip the powerless air datum
            h=min(apertures[j],apertures[nxt])
            heights=np.linspace(0.,h,65)
            sags=[]
            for r,k in zip((radii[j],radii[nxt]),(conics[j],conics[nxt])):
                if math.isinf(r) or r==0:
                    sags.append(np.zeros_like(heights))
                else:
                    discriminant=1-(1+k)*(heights/r)**2
                    with np.errstate(invalid='ignore'):
                        sags.append(heights**2/(r*(1+np.sqrt(discriminant))))
            sags[0]+=a4[j]*heights**4
            sags[1]+=a4[nxt]*heights**4
            clearance_surfaces.append(j+1)
            clearance.append(float(np.min(sum(t[j:nxt])+sags[1]-sags[0])))
        rgb=system.SystemData.Wavelengths.NumberOfWavelengths==3
        green=2 if rgb else 1
        powers=[]
        for a,b in GROUPS:
            powers.append(-matrix([1/r if r!=0 else 0. for r in radii[a-1:b]],
                                  t[a-1:b-1]+[0.],materials[a-1:b],WAVES[1])[1,0])
        out.append(dict(config=i,efl=value(system,api,'EFFL',green),focus=value(system,api,'LONA',green,0,0.),
                        detector=z[-1],rear=z[9],z2=z[3],z3=z[6],gaps=[t[2],t[4]+t[5],t[8]],
                        min_segment=min(t[2],t[4],t[5],t[8]),min_clearance=min(clearance),limit_surface=clearance_surfaces[int(np.nanargmin(clearance))] if np.isfinite(clearance).any() else None,
                        clearance_finite=bool(np.isfinite(clearance).all()),powers=powers,
                        max_aperture=max(apertures[:-1]),field_deg=system.SystemData.Fields.GetField(3).Y))
    return out

def trace(system,api,pupil=RIM,field_fractions=None,diagnose=False):
    output=[]
    fields=system.SystemData.Fields
    wavelengths=system.SystemData.Wavelengths
    for k in range(1,system.MCE.NumberOfConfigurations+1):
        system.MCE.SetCurrentConfiguration(k)
        angles=[fields.GetField(i).Y for i in range(1,4)]
        normal=[angle/angles[-1] for angle in angles] if field_fractions is None else field_fractions
        req=[(w,float(h),*p) for w in range(1,wavelengths.NumberOfWavelengths+1) for h in normal for p in pupil]
        hits=native_rays(system,api,IMAGE,req)
        for (wave,hy,px,py),hit in zip(req,hits,strict=True):
            failed=hit['errorcode'] or hit['vignettecode']
            surf=abs(int(failed))
            status=('TIR' if hit['errorcode']<0 else 'miss' if hit['errorcode']>0
                    else 'vignetted' if hit['vignettecode'] else 'passed')
            previous={}
            aperture=None
            if diagnose and surf:
                row=system.LDE.GetSurfaceAt(surf)
                aperture=row.SemiDiameter
                if surf>1:
                    last=native_rays(system,api,surf-1,[(wave,hy,px,py)])[0]
                    previous={f'previous_{key}':last[key] for key in ('x','y','z','l','m','n')}
            output.append(dict(config=k,field_deg=hy*angles[-1],wave_um=wavelengths.GetWavelength(wave).Wavelength,
                               px=px,py=py,result=status,failure_surface=surf,
                               failure_semidiameter_mm=aperture,
                               **{f'previous_{key}':previous.get(f'previous_{key}') for key in ('x','y','z','l','m','n')},**hit))
    return output

def spots(system,api):
    from make_summary_tables import native_text
    import re
    values=[]
    for k in [1,(system.MCE.NumberOfConfigurations+1)//2,system.MCE.NumberOfConfigurations]:
        system.MCE.SetCurrentConfiguration(k)
        tool=system.Analyses.New_Analysis(api.Analysis.AnalysisIDM.StandardSpot)
        try:
            tool.ApplyAndWaitForCompletion()
            filename=DATA/f'_stage_spots_{k}.txt'
            tool.GetResults().GetTextFile(str(filename))
            values.append([float(x) for x in re.findall(r'RMS Spot Radius\s*:\s*([-+\d.Ee]+)',native_text(filename))])
        finally:
            tool.Close()
    return values

def is_valid(report,rays,tol=.4):
    return (all(r['result']=='passed' for r in rays)
            and all(abs(row['efl']-target)<tol and abs(row['detector']-DETECTOR)<1e-6
                    and row['min_segment']>.15 and row['clearance_finite'] and row['min_clearance']>.1
                    and min(a*b for a,b in zip(row['powers'],[1,-1,1,1]))>0
                    for row,target in zip(report,np.linspace(50.,150.,len(report)))))

def record(system,api,label,merits,report,rays,stable,layouts=False):
    result=dict(label=label,merits=merits,fields=[r['field_deg'] for r in report],
                native=report,passed=sum(r['result']=='passed' for r in rays),count=len(rays),stable=stable)
    if stable:
        result['spots_um']=spots(system,api)
    with (DATA/'stages.jsonl').open('a',encoding='utf-8') as stream:
        stream.write(json.dumps(result)+'\n')
    print(label,merits,'EFL',[round(r['efl'],4) for r in report],
          'focus',[round(r['focus'],4) for r in report],
          'clear',[round(r['min_clearance'],3) for r in report],
          'pass',result['passed'],'/',result['count'],'stable',stable,flush=True)
    csv_write(DATA/f'{label}_rays.csv',rays)
    if stable and layouts:
        directory=DATA/'layouts'
        directory.mkdir(exist_ok=True)
        for i in [1,(system.MCE.NumberOfConfigurations+1)//2,system.MCE.NumberOfConfigurations]:
            system.MCE.SetCurrentConfiguration(i)
            export_layout(system,i,directory/f'{label}_{i}.png')

def load(system,path):
    if not system.LoadFile(str(path),False):
        raise RuntimeError(f'Load failed: {path}')

def run(args):
    source=ROOT/'zemax'/f'{args.source}.zos'
    best=source
    with connect(source) as (system,api):
        for fraction in args.fractions:
            load(system,best)
            set_fields(system,api,fraction)
            set_waves(system,api,args.rgb)
            configure_pickups(system,api,not args.radii_only)
            variables(system,tuple(range(1,6))+tuple(range(7,12)) if not args.central_only else (1,2,3,4,5,7,8,9))
            label=f'{args.prefix}_{round(fraction*100):03d}'
            report=props(system,api)
            rays=trace(system,api)
            if not all(r['result']=='passed' for r in rays):
                record(system,api,label+'_pretrace',[],report,trace(system,api,diagnose=True),False)
            initial=build_merit(system,api,fraction,args.rgb,args.distortion_weight,args.efl_weight,args.focus_weight)
            if not math.isfinite(initial) or initial>=1e8:
                print(label,'invalid native merit',initial,flush=True)
                if args.skip_invalid:
                    continue
                break
            merits=dls(system,api,args.cycles)
            report=props(system,api)
            rays=trace(system,api)
            stable=is_valid(report,rays,args.efl_tolerance)
            record(system,api,label,merits,report,rays,stable,args.layouts)
            save_new(system,label if stable else label+'_Rejected')
            if stable:
                best=ROOT/'zemax'/f'{label}.zos'
            elif not args.skip_invalid:
                break

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',default='Zoom_Phase2_G1G3Doublet')
    parser.add_argument('--prefix',default='Zoom_Phase2_DLS')
    parser.add_argument('--fractions',nargs='+',type=float,required=True)
    parser.add_argument('--cycles',type=int,choices=(5,10,50),default=10)
    parser.add_argument('--focus-weight',type=float,default=.12)
    parser.add_argument('--efl-weight',type=float,default=8.)
    parser.add_argument('--efl-tolerance',type=float,default=.4)
    parser.add_argument('--distortion-weight',type=float,default=.15)
    parser.add_argument('--radii-only',action='store_true')
    parser.add_argument('--central-only',action='store_true')
    parser.add_argument('--rgb',action='store_true')
    parser.add_argument('--layouts',action='store_true')
    parser.add_argument('--skip-invalid',action='store_true')
    run(parser.parse_args())

if __name__=='__main__':
    main()











