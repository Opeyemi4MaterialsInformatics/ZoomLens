"""Apply one independent candidate to a copy of the preserved real-lens model."""
import argparse
import numpy as np
from model import BACK, FIELDS, TARGETS
from zos_connect import ROOT, connect

def row_for(system, api, label, parameter):
    mce = system.MCE
    kind = getattr(api.Editors.MCE.MultiConfigOperandType,label)
    for i in range(1,mce.NumberOfOperands+1):
        row = mce.GetOperandAt(i)
        if row.Type == kind and row.Param1 == parameter:
            return row
    row = mce.AddOperand()
    row.ChangeType(kind)
    row.Param1 = parameter
    return row

def apply_candidate(system,api,seed):
    lde = system.LDE
    for i,c in enumerate(seed['curvature'],1):
        surface = lde.GetSurfaceAt(i)
        surface.RadiusCell.MakeSolveFixed()
        surface.Radius = float(1/c) if abs(c)>1e-12 else float('inf')
    gaps = seed['gaps']
    for parameter,spacing in zip((2,4,6,8),(*gaps.T,[BACK]*len(gaps))):
        row = row_for(system,api,'THIC',parameter)
        for j,value in enumerate(spacing,1):
            cell = row.GetOperandCell(j)
            cell.MakeSolveFixed()
            cell.DoubleValue = float(value)
    fields = system.SystemData.Fields
    fields.GetField(1).Y = 0.
    for j in (2,3):
        row = row_for(system,api,'YFIE',j-1)
        for i,value in enumerate(FIELDS[:,j-1]*float(seed['field_fraction']),1):
            cell = row.GetOperandCell(i)
            cell.MakeSolveFixed()
            cell.DoubleValue = float(value)
    wavelengths = system.SystemData.Wavelengths
    waves = seed['wavelengths']
    while wavelengths.NumberOfWavelengths > len(waves):
        wavelengths.RemoveWavelength(wavelengths.NumberOfWavelengths)
    for i,value in enumerate(waves,1):
        wave = wavelengths.GetWavelength(i)
        wave.Wavelength = float(value)
        wave.Weight = 1.
    wavelengths.GetWavelength(2 if len(waves)==3 else 1).MakePrimary()
    lde.GetSurfaceAt(9).SemiDiameterCell.MakeSolveFixed()
    lde.GetSurfaceAt(9).SemiDiameter = float(np.hypot(17.5,17.5))

def merit(system,api,weight=10.):
    mfe = system.MFE
    mfe.RemoveOperandsAt(1,mfe.NumberOfOperands)
    wizard = mfe.SEQOptimizationWizard2
    wizard.Type = api.Wizards.OptimizationTypes.RMS
    wizard.Criterion = api.Wizards.CriterionTypes.Spot
    wizard.Reference = api.Wizards.ReferenceTypes.Centroid
    wizard.Rings = 3
    wizard.Arms = api.Wizards.PupilArmsCount.Arms_6
    wizard.OverallWeight = 1.
    wizard.Apply()
    for configuration,target in enumerate(TARGETS,1):
        row = mfe.AddOperand()
        row.ChangeType(api.Editors.MFE.MeritOperandType.CONF)
        row.GetOperandCell(api.Editors.MFE.MeritColumn.Param1).IntegerValue = configuration
        row = mfe.AddOperand()
        row.ChangeType(api.Editors.MFE.MeritOperandType.EFFL)
        row.Target = float(target)
        row.Weight = weight
    return mfe.CalculateMeritFunction()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('stage',choices=['green_geometry','green_zoom','green_field','rgb','rgb_fraction','full_field'])
    parser.add_argument('output',type=str)
    args = parser.parse_args()
    output = ROOT/'zemax'/args.output
    if output.exists() or output.suffix.lower() != '.zos':
        raise RuntimeError(f'Expected a new .zos output path: {output}')
    seed = np.load(ROOT/'data'/f'{args.stage}_seed.npz')
    with connect(ROOT/'zemax'/'Zoom_RealLens_PreOptimization.zos') as (system,api):
        apply_candidate(system,api,seed)
        print('Merit:',merit(system,api))
        system.MCE.SetCurrentConfiguration(1)
        for j in range(1,4):
            system.MCE.SetCurrentConfiguration(j)
            print(j,[system.SystemData.Fields.GetField(i).Y for i in range(1,4)],
                  system.MFE.GetOperandValue(api.Editors.MFE.MeritOperandType.EFFL,0,0,0,0,0,0,0,0))
        system.MCE.SetCurrentConfiguration(1)
        system.SaveAs(str(output))

if __name__ == '__main__':
    main()




