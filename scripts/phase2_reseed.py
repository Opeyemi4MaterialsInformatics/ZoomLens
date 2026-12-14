"""Controlled stage-B thickness or conic alternatives for the six-element model."""
import argparse
import numpy as np
from scipy.optimize import least_squares
from model import BACK, TARGETS, WAVES
from phase2_build import AIR, GROUPS, REAR_VERTEX, fixed, gap_rows, glass_index, matrix, save_new, snapshot
from zos_connect import ROOT, connect

def thicken(system,api,new_crown,new_flint,preserve_bending):
    before=[]
    rows=gap_rows(system,api)
    for k in range(1,4):
        system.MCE.SetCurrentConfiguration(k)
        a,b,c,d=[system.LDE.GetSurfaceAt(j).Thickness for j in AIR]
        before.append([a,b+c,d])
        for row,t in zip(rows,(a,b,c,d)):
            fixed(row.GetOperandCell(k),t)
    spec=np.array(snapshot(system),dtype=object)
    radii=spec[:,0].astype(float)
    t=spec[:,1].astype(float)
    material=list(spec[:,2])
    c=np.where(np.isfinite(radii)&(radii!=0),1/radii,0.)
    original=matrix(c[6:9],[t[6],t[7],0.],material[6:9],WAVES[1])
    t[6:8]=[new_crown,new_flint]
    # Rebalance crown/flint bending while preserving the group's green power.
    def group_error(par):
        matrices=[matrix([par[0],c[7],par[1]],[t[6],t[7],0.],material[6:9],w) for w in WAVES]
        return [2500*(matrices[1][1,0]-original[1,0]),1200*(matrices[0][1,0]-matrices[2][1,0]),
                *(3*(par-c[[6,8]]))]
    if not preserve_bending:
        c[[6,8]]=least_squares(group_error,c[[6,8]]).x
    for j in (7,8,9):
        row=system.LDE.GetSurfaceAt(j)
        row.Radius=float(1/c[j-1])
        if j<9:
            row.Thickness=float(t[j-1])
    span=REAR_VERTEX-sum(t[i-1] for i in (1,2,4,7,8))
    for k,(gaps,target) in enumerate(zip(before,TARGETS),1):
        def err(par):
            a,b=par
            g=span-a-b
            thickness=t.copy()
            thickness[[2,4,5,8,10]]=[a,b/2,b/2,g,0.]
            m=matrix(c,thickness,material,WAVES[1])
            return [150*(m[1,0]+1/target),3*(m[0,0]+BACK*m[1,0]),min(g-1.,0.)*.5]
        fit=least_squares(err,np.maximum([gaps[0],gaps[1]],1.21),
                          bounds=([1.2,1.2],[span-2,span-2]),diff_step=1e-5,max_nfev=70)
        a,b=fit.x
        for row,value in zip(rows,(a,b/2,b/2,span-a-b)):
            fixed(row.GetOperandCell(k),value)

def add_conics(system,api,surfaces):
    for j in surfaces:
        row=system.LDE.GetSurfaceAt(j)
        row.ConicCell.MakeSolveVariable()

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('name')
    p.add_argument('--thicker-compensator',nargs=2,type=float)
    p.add_argument('--conics',type=int,nargs='+')
    p.add_argument('--stop',type=int)
    p.add_argument('--preserve-bending',action='store_true')
    p.add_argument('--flint',choices=['N-SF5'])
    p.add_argument('--pupil',type=float)
    p.add_argument('--rear-thickness',type=float)
    p.add_argument('--aim',action='store_true')
    p.add_argument('--a4',nargs='+',type=int)
    p.add_argument('--extra-flint',type=float,default=0.)
    args=p.parse_args()
    with connect(ROOT/'zemax'/f'{args.source}.zos') as (system,api):
        if args.thicker_compensator:
            thicken(system,api,*args.thicker_compensator,args.preserve_bending)
        if args.extra_flint:
            rear_gap=gap_rows(system,api)[3]
            values=[]
            for i in range(1,system.MCE.NumberOfConfigurations+1):
                system.MCE.SetCurrentConfiguration(i)
                values.append(float(system.LDE.GetSurfaceAt(9).Thickness))
            system.LDE.GetSurfaceAt(8).Thickness+=args.extra_flint
            for i,value in enumerate(values,1):
                fixed(rear_gap.GetOperandCell(i),value-args.extra_flint)
        if args.rear_thickness:
            front,last=(system.LDE.GetSurfaceAt(j) for j in (10,11))
            delta=args.rear_thickness-front.Thickness
            front.Thickness=args.rear_thickness
            last.Thickness-=delta
        if args.conics:
            add_conics(system,api,args.conics)
        if args.flint:
            lde=system.LDE
            for j in (2,8):
                first,last=lde.GetSurfaceAt(j),lde.GetSurfaceAt(j+1)
                crown=glass_index(str(lde.GetSurfaceAt(j-1).Material),WAVES[1])
                old=glass_index(str(first.Material),WAVES[1])
                new=glass_index(args.flint,WAVES[1])
                first.Radius *= (crown-new)/(crown-old)
                last.Radius *= (new-1.)/(old-1.)
                first.Material=args.flint
        if args.pupil:
            system.SystemData.Aperture.ApertureValue=args.pupil
        if args.a4:
            from System import Enum
            even=next(v for v in Enum.GetValues(api.Editors.LDE.SurfaceType)
                      if str(v).lower().startswith('evenasp'))
            for j in args.a4:
                row=system.LDE.GetSurfaceAt(j)
                if not row.ChangeType(row.GetSurfaceTypeSettings(even)):
                    raise RuntimeError(f'Could not convert surface {j} to Even Asphere')
                row.GetSurfaceCell(api.Editors.LDE.SurfaceColumn.Par2).MakeSolveVariable()
        if args.stop:
            system.LDE.GetSurfaceAt(args.stop).IsStop=True
        if args.aim:
            system.SystemData.RayAiming.RayAiming=api.SystemData.RayAimingMethod.Real
        save_new(system,args.name)

if __name__=='__main__':
    main()






