"""Build power-matched achromatic seeds from the archived real prescription."""
import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from build_real_zoom import row_for
from model import BACK, TARGETS, WAVES, index
from zos_connect import ROOT, connect

START = ROOT/'zemax'/'Zoom_Phase2_Start.zos'
DATA = ROOT/'data'/'phase2'
LAST = 11
IMAGE = 12
AIR = (3,5,6,9)
GROUPS = ((1,3),(4,5),(7,9),(10,11))
WEIGHTS = (1.,1.,1.)
REAR_VERTEX = 135.87870
DETECTOR = REAR_VERTEX+4+BACK
EPD = 10.
# Schott Sellmeier N-F2, wavelengths in micrometers.
F2_B = (1.39757037,.159201403,1.2686543)
F2_C = (.00995906143,.0546931752,119.248346)
SF5_B = (1.52481889,.187085527,1.42729015)
SF5_C = (.011254756,.0588995392,129.141675)

def glass_index(glass, wavelength):
    if glass=='N-BK7':
        return float(index(wavelength))
    if glass in ('N-F2','N-SF5'):
        b,c = (F2_B,F2_C) if glass=='N-F2' else (SF5_B,SF5_C)
        return np.sqrt(1+np.sum(np.asarray(b)*wavelength**2/(wavelength**2-np.asarray(c))))
    if not glass:
        return 1.
    raise ValueError(glass)

def matrix(curvatures, thicknesses, materials, wavelength):
    total = np.eye(2)
    before = 1.
    for c,t,g in zip(curvatures,thicknesses,materials):
        after = glass_index(g,wavelength)
        total = np.array([[1.,0.],[(before-after)*c,1.]])@total
        if t:
            total = np.array([[1.,t/after],[0.,1.]])@total
        before = after
    return total

def achromat(old, thickness, flint='N-F2', reverse=False, bending=0.):
    glasses = [flint,'N-BK7',''] if reverse else ['N-BK7',flint,'']
    thicknesses = ([1.6,thickness-1.6,0.] if reverse else [thickness-1.6,1.6,0.])
    reference = matrix(old,[thickness,0.],['N-BK7',''],WAVES[1])
    target_power = -reference[1,0]
    def error(c):
        blue,green,red = [matrix(c,thicknesses,glasses,w) for w in WAVES]
        return [2000*(green[1,0]+target_power), 15000*(blue[1,0]-red[1,0]),
                2*(green[0,0]-reference[0,0]-bending), *(.75*c)]
    solution = least_squares(error,np.linspace(old[0],old[1],3),bounds=(-.12,.12),xtol=1e-12,ftol=1e-12)
    return solution.x,thicknesses,glasses

def fixed(cell,value):
    cell.MakeSolveFixed()
    cell.DoubleValue = float(value)

def gap_rows(system,api):
    return [row_for(system,api,'THIC',i) for i in AIR]

def set_fields(system,api,fraction):
    from model import FIELDS
    for j in (1,2):
        row = row_for(system,api,'YFIE',j)
        for k,angle in enumerate(FIELDS[:,j]*fraction,1):
            fixed(row.GetOperandCell(k),angle)

def set_waves(system,api,rgb=True):
    w = system.SystemData.Wavelengths
    values = WAVES if rgb else WAVES[1:2]
    while w.NumberOfWavelengths>len(values):
        w.RemoveWavelength(w.NumberOfWavelengths)
    while w.NumberOfWavelengths<len(values):
        w.AddWavelength(float(values[w.NumberOfWavelengths]),1.)
    for i,value in enumerate(values,1):
        item = w.GetWavelength(i)
        item.Wavelength = float(value)
        item.Weight = 1.
    w.GetWavelength(2 if rgb else 1).MakePrimary()

def snapshot(system):
    lde = system.LDE
    return [[float(lde.GetSurfaceAt(i).Radius), float(lde.GetSurfaceAt(i).Thickness),
             str(lde.GetSurfaceAt(i).Material)] for i in range(1,lde.NumberOfSurfaces-1)]

def save_new(system,name):
    path = ROOT/'zemax'/f'{name}.zos'
    if path.exists():
        raise FileExistsError(path)
    system.MCE.SetCurrentConfiguration(1)
    system.SaveAs(str(path))
    if not path.is_file():
        raise RuntimeError(f'OpticStudio failed to save {path}')

def apply(system,api,flint='N-F2',reverse=False,bending=(0.,0.),g1_only=False):
    gap_table = []
    for i in range(1,4):
        system.MCE.SetCurrentConfiguration(i)
        gap_table.append([system.LDE.GetSurfaceAt(j).Thickness for j in (2,4,6)])
    old = snapshot(system)
    curves = [1/s[0] for s in old]
    g1 = achromat(curves[:2],4.,flint,reverse,bending[0])
    g3 = achromat(curves[4:6],4.,flint,reverse,bending[1])
    lde = system.LDE
    if g1_only:
        lde.InsertNewSurfaceAt(2)
        for i,(c,t,g) in enumerate(zip(*g1),1):
            s = lde.GetSurfaceAt(i)
            s.Radius = float(1/c)
            s.Material = g
            if i<3:
                s.Thickness = t
        return
    # Insert in descending order so original powered surfaces retain their roles.
    lde.InsertNewSurfaceAt(6)
    lde.InsertNewSurfaceAt(5)
    lde.InsertNewSurfaceAt(2)
    system.MFE.RemoveOperandsAt(1,system.MFE.NumberOfOperands)
    # Keep the four original THIC slots in dependency order.
    thic = [system.MCE.GetOperandAt(i) for i in range(1,system.MCE.NumberOfOperands+1)
            if system.MCE.GetOperandAt(i).Type==api.Editors.MCE.MultiConfigOperandType.THIC]
    for row,surface in zip(thic,(3,6,5,9),strict=True):
        row.Param1 = surface
    groups = [list(zip(*g1)),[(curves[2],2.,'N-BK7'),(curves[3],0.,'')],
              [(0.,0.,'')],list(zip(*g3)),[(curves[6],4.,'N-BK7'),(curves[7],BACK,'')]]
    spec = [row for group in groups for row in group]
    if lde.NumberOfSurfaces!=13:
        raise RuntimeError('Unexpected surface count after doublet conversion')
    comments = {1:'G1 crown/flint doublet',4:'G2 negative variator',6:'Air datum for paired pickups',
                7:'G3 crown/flint compensator',10:'G4 fixed rear singlet'}
    for i,(c,t,g) in enumerate(spec,1):
        s = lde.GetSurfaceAt(i)
        s.RadiusCell.MakeSolveFixed()
        s.ThicknessCell.MakeSolveFixed()
        s.Radius = float(1/c) if abs(c)>1e-12 else float('inf')
        s.Thickness = float(t)
        s.Material = g
        s.Comment = comments.get(i,'')
    image = lde.GetSurfaceAt(IMAGE)
    image.SemiDiameterCell.MakeSolveFixed()
    image.SemiDiameter = float(np.hypot(17.5,17.5))
    air = gap_rows(system,api)
    new_gaps = []
    for i,(gaps,target) in enumerate(zip(gap_table,TARGETS),1):
        a,b,c = gaps
        def err(pair):
            x,y = pair
            z = REAR_VERTEX-10.-x-y
            thicknesses = [r[1] for r in spec]
            thicknesses[2],thicknesses[4],thicknesses[5],thicknesses[8],thicknesses[10] = x,y/2,y/2,z,0.
            m = matrix([r[0] for r in spec],thicknesses,[r[2] for r in spec],WAVES[1])
            return [100*(m[1,0]+1/target),m[0,0]+BACK*m[1,0],max(0.,2.-z)*.1]
        fit = least_squares(err,[a,b],bounds=([2.5,2.5],[111.,115.]),xtol=1e-12,ftol=1e-12)
        x,y = fit.x
        z = REAR_VERTEX-10.-x-y
        for operand,value in zip(air,[x,y/2,y/2,z]):
            fixed(operand.GetOperandCell(i),value)
        new_gaps.append([x,y,z])
    set_fields(system,api,.32)
    set_waves(system,api)
    return g1,g3,new_gaps

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--flint',choices=['N-F2','N-SF5'],default='N-F2')
    p.add_argument('--reverse',action='store_true')
    p.add_argument('--bending',nargs=2,type=float,default=(0.,0.))
    p.add_argument('--name',default='Zoom_Phase2_G1G3Doublet')
    p.add_argument('--g1-only',action='store_true')
    args=p.parse_args()
    with connect(START) as (system,api):
        print(apply(system,api,args.flint,args.reverse,args.bending,args.g1_only),flush=True)
        save_new(system,args.name)

if __name__=='__main__':
    main()


