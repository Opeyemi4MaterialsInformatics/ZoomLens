"""Native eleven-configuration real-focus merit and staged optical freedoms."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from phase2_build import AIR,IMAGE,save_new
from phase2_optimize import add,configure_pickups,dls,props,value,variables,zoom_targets
from phase3_focus_optimizer import DATA,native_focus
from zos_connect import connect

RINGS=(.25,.5,.75,.95,1.)
SURFACES={'motion':(), 'compensator':(7,8,9), 'central':(4,5,7,8,9),
          'outer':(1,3,10,11), 'rear':(10,11), 'power':(7,8,9,10,11)}

def merit(s,a,efl_weight,focus_weight,spot_weight,mapping_weight,guard,wide_multiplier,efl_limit,asphere_bounds):
    mfe=s.MFE
    if mfe.NumberOfOperands:
        mfe.RemoveOperandsAt(1,mfe.NumberOfOperands)
    if spot_weight:
        wizard=mfe.SEQOptimizationWizard2
        wizard.Type=a.Wizards.OptimizationTypes.RMS
        wizard.Criterion=a.Wizards.CriterionTypes.Spot
        wizard.Reference=a.Wizards.ReferenceTypes.Centroid
        wizard.UseAllConfigurations=True
        wizard.Rings=3
        wizard.Arms=a.Wizards.PupilArmsCount.Arms_6
        wizard.UseGlassBoundaryValues=False
        wizard.UseAirBoundaryValues=False
        wizard.OverallWeight=spot_weight
        wizard.Apply()
    for surface,center in asphere_bounds:
        add(s,a,'PMGT',(surface,2),center-1.5e-7,1.e12)
        add(s,a,'PMLT',(surface,2),center+1.5e-7,1.e12)
    for k,target in enumerate(zoom_targets(s),1):
        s.MCE.SetCurrentConfiguration(k)
        add(s,a,'CONF',(k,))
        add(s,a,'EFFL',(2,),target,efl_weight)
        if efl_limit:
            efl_row=mfe.NumberOfOperands
            add(s,a,'OPGT',(efl_row,),target-efl_limit,150.)
            add(s,a,'OPLT',(efl_row,),target+efl_limit,150.)
        indices=[]
        slopes=[]
        for py in RINGS:
            ray=(IMAGE,2,0.,0.,0.,py)
            add(s,a,'REAY',ray)
            height=mfe.NumberOfOperands
            add(s,a,'RETY',ray)
            indices.append((height,mfe.NumberOfOperands))
            slopes.append(value(s,a,'RETY',*ray))
        start=mfe.NumberOfOperands+1
        for height,slope in indices:
            add(s,a,'PROD',(height,slope))
        add(s,a,'SUMM',(start,mfe.NumberOfOperands),0.,
            focus_weight*(wide_multiplier if k==1 else 1.)/max(1e-7,float(np.dot(slopes,slopes)))**2)
        for j in AIR:
            add(s,a,'CTGT',(j,),.18,75.)
        for j in (1,2,3,4,7,8,9,10):
            add(s,a,'ETGT',(j,),.30,70.)
        if guard:
            for j in (3,7,9,11):
                surface=s.LDE.GetSurfaceAt(j)
                for wave in (1,3):
                    for py in (-1.,1.):
                        add(s,a,'REAR',(j,wave,0.,1.,0.,py))
                        add(s,a,'OPLT',(mfe.NumberOfOperands,),surface.SemiDiameter-.025,guard)
            for j in (3,6):
                distance=s.LDE.GetSurfaceAt(j).Thickness
                add(s,a,'CTGT',(j,),max(.15,distance-5.),guard)
                add(s,a,'CTLT',(j,),distance+5.,guard)
        field=s.SystemData.Fields
        for hy in (field.GetField(2).Y/field.GetField(3).Y,1.):
            ray=(IMAGE,2,0.,hy,0.,0.)
            current=value(s,a,'REAY',*ray)
            desired=(17.5 if hy!=1. else math.hypot(17.5,17.5))
            add(s,a,'REAY',ray,desired if mapping_weight else current,mapping_weight or .05)
    return float(mfe.CalculateMeritFunction())

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('name')
    p.add_argument('--stage',choices=SURFACES,default='compensator')
    p.add_argument('--cycles',type=int,choices=(5,10,50),default=50)
    p.add_argument('--efl-weight',type=float,default=1.)
    p.add_argument('--efl-limit',type=float,default=0.)
    p.add_argument('--focus-weight',type=float,default=1.)
    p.add_argument('--spot-weight',type=float,default=.035)
    p.add_argument('--mapping-weight',type=float,default=0.)
    p.add_argument('--guard',type=float,default=0.)
    p.add_argument('--fixed-motion',action='store_true')
    p.add_argument('--wide-multiplier',type=float,default=1.)
    p.add_argument('--variable-asphere',type=int,nargs='*',default=[])
    args=p.parse_args()
    with connect(args.source) as (s,a):
        configure_pickups(s,a,not args.fixed_motion)
        variables(s,SURFACES[args.stage])
        for j in range(1,IMAGE):
            row=s.LDE.GetSurfaceAt(j)
            row.ConicCell.MakeSolveFixed()
            if str(row.Type).lower().startswith('evenasp'):
                cell=row.GetSurfaceCell(a.Editors.LDE.SurfaceColumn.Par2)
                (cell.MakeSolveVariable if j in args.variable_asphere else cell.MakeSolveFixed)()
        limits=[(j,float(s.LDE.GetSurfaceAt(j).GetSurfaceCell(a.Editors.LDE.SurfaceColumn.Par2).DoubleValue))
                for j in args.variable_asphere]
        initial=merit(s,a,args.efl_weight,args.focus_weight,args.spot_weight,args.mapping_weight,args.guard,args.wide_multiplier,args.efl_limit,limits)
        if not math.isfinite(initial) or initial>=1e8:
            print('Invalid native merit',initial,flush=True)
            return
        values=dls(s,a,args.cycles)
        geometry=props(s,a)
        for k,g in enumerate(geometry,1):
            s.MCE.SetCurrentConfiguration(k)
            g['real_focus_mm']=native_focus(s,a)[0]
        record=dict(name=args.name,stage=args.stage,merit=values,configs=geometry)
        def cleaned(x):
            return float(x) if isinstance(x,np.generic) else x
        with (DATA/'native_dls.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(record,default=cleaned)+'\n')
        print(args.name,values,[(round(g['efl'],3),round(g['real_focus_mm'],3),
               round(g['min_clearance'],3)) for g in geometry],flush=True)
        save_new(s,args.name)

if __name__=='__main__':
    main()






