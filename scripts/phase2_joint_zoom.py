"""Optimize the same physical prescription across eleven actual Zemax configurations."""
import argparse
import math
import numpy as np
from scipy.interpolate import PchipInterpolator
from phase2_build import AIR,DATA,fixed,gap_rows,save_new,set_waves
from phase2_optimize import (build_merit,configure_pickups,dls,load,nominal_fields,props,
                             record,trace,variables,zoom_targets)
from zos_connect import ROOT,connect

def set_fraction(s,a,fraction):
    angles=nominal_fields(s)
    for m in range(1,s.MCE.NumberOfOperands+1):
        row=s.MCE.GetOperandAt(m)
        if row.Type==a.Editors.MCE.MultiConfigOperandType.YFIE:
            for k in range(1,s.MCE.NumberOfConfigurations+1):
                fixed(row.GetOperandCell(k),angles[k-1,row.Param1]*fraction)

def seed(s,a):
    anchors=props(s,a)
    if len(anchors)==11:
        return
    track=sum(anchors[0]['gaps'])
    law=PchipInterpolator([50.,100.,150.],np.asarray([r['gaps'][:2] for r in anchors]))
    rows=gap_rows(s,a)
    while s.MCE.NumberOfConfigurations<11:
        if not s.MCE.AddConfiguration(False):
            raise RuntimeError('MCE refused an intermediate configuration')
    for k,target in enumerate(zoom_targets(s),1):
        first,second=law(target)
        third=track-first-second
        for row,val in zip(rows,[first,second/2,second/2,third]):
            fixed(row.GetOperandCell(k),val)

def valid(report,rays,tolerance):
    return (all(r['result']=='passed' for r in rays)
            and all(abs(row['efl']-target)<tolerance and abs(row['detector']-190.63285)<1e-6
                    and row['min_segment']>1e-6 and min(row['gaps'])>.4 and row['clearance_finite'] and row['min_clearance']>.15
                    and min(a*b for a,b in zip(row['powers'],[1,-1,1,1]))>0
                    for row,target in zip(report,np.linspace(50.,150.,len(report)))))

def common_clearances(s,a):
    n=s.MCE.NumberOfConfigurations
    max_diameter=[0.]*11
    for i in range(1,n+1):
        s.MCE.SetCurrentConfiguration(i)
        for j in range(1,12):
            max_diameter[j-1]=max(max_diameter[j-1],float(s.LDE.GetSurfaceAt(j).SemiDiameter))
    for j in (1,2,3,4,5,7,8,9,10,11):
        row=s.LDE.GetSurfaceAt(j)
        row.SemiDiameterCell.MakeSolveFixed()
        row.SemiDiameter=max_diameter[j-1]+.08

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('--prefix',default='Zoom_Phase2_Joint')
    p.add_argument('--fractions',nargs='+',type=float,required=True)
    p.add_argument('--pupil',type=float,default=8.5)
    p.add_argument('--real-focus',type=float,default=4.)
    p.add_argument('--focus',type=float,default=.55)
    p.add_argument('--weights',type=float,default=12.)
    p.add_argument('--distortion',type=float,default=.45)
    p.add_argument('--contrast',type=float,default=0.)
    p.add_argument('--common',action='store_true')
    p.add_argument('--freeze-rear',action='store_true')
    p.add_argument('--freeze-comp-back',action='store_true')
    p.add_argument('--freeze-stop-front',action='store_true')
    p.add_argument('--cycles',type=int,choices=(5,10,50),default=50)
    args=p.parse_args()
    best=ROOT/'zemax'/f'{args.source}.zos'
    with connect(best) as (s,a):
        for fraction in args.fractions:
            load(s,best)
            seed(s,a)
            set_fraction(s,a,fraction)
            set_waves(s,a)
            s.SystemData.Aperture.ApertureValue=args.pupil
            configure_pickups(s,a,True)
            frozen={1,2} if args.freeze_stop_front else set()
            if args.freeze_rear:
                frozen.update((10,11))
            if args.freeze_comp_back:
                frozen.update((8,9))
            variables(s,[j for j in range(1,12) if j!=6 and j not in frozen])
            if frozen:
                for j in sorted(frozen):
                    row=s.LDE.GetSurfaceAt(j)
                    row.ConicCell.MakeSolveFixed()
                    if str(row.Type).lower().startswith('evenasp'):
                        row.GetSurfaceCell(a.Editors.LDE.SurfaceColumn.Par2).MakeSolveFixed()

            label=f'{args.prefix}_{round(fraction*100):03d}'
            initial=build_merit(s,a,fraction,True,args.distortion,args.weights,args.focus,args.real_focus,args.contrast)
            if initial>=1e8 or not math.isfinite(initial):
                print(label,'invalid native merit',initial,flush=True)
                record(s,a,label+'_Pretrace',[],props(s,a),trace(s,a,diagnose=True),False)
                break
            if args.common:
                common_clearances(s,a)
                initial=float(s.MFE.CalculateMeritFunction())
                if initial>=1e8 or not math.isfinite(initial):
                    print(label,'invalid merit for common aperture',initial,flush=True)
                    break
            merit=dls(s,a,args.cycles)
            report=props(s,a)
            hits=trace(s,a)
            stable=valid(report,hits,1.4)
            record(s,a,label,merit,report,hits,stable,stable)
            save_new(s,label if stable else label+'_Trial')
            if not stable:
                break
            best=ROOT/'zemax'/f'{label}.zos'

if __name__=='__main__':
    main()







