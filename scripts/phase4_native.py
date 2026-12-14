"""Perform localized native DLS on the remaining Phase 4 compensation error."""
import argparse
from pathlib import Path
import math
import json
import numpy as np
from phase2_build import AIR, IMAGE, gap_rows, save_new
from phase2_optimize import add, configure_pickups, dls, props, value, variables, zoom_targets
from phase3_focus_optimizer import native_focus
from phase4_motion import ACTIVE, DATA
from zos_connect import connect

def merit(s,a,shape,wide_scale,guard,motion,efl_limit,efl_weight,focus_multiplier):
    mfe=s.MFE
    if mfe.NumberOfOperands:
        mfe.RemoveOperandsAt(1,mfe.NumberOfOperands)
    for j in shape:
        radius=s.LDE.GetSurfaceAt(j).Radius
        c=1/radius
        allowance=max(abs(c)*.035,.0002)
        add(s,a,'CVGT',(j,),c-allowance,1e9)
        add(s,a,'CVLT',(j,),c+allowance,1e9)
        add(s,a,'CVVA',(j,),c,3e4)
    sums=[]
    for k,target in enumerate(zoom_targets(s),1):
        s.MCE.SetCurrentConfiguration(k)
        add(s,a,'CONF',(k,))
        efl0=value(s,a,'EFFL',2)
        add(s,a,'EFFL',(2,),target if k in ACTIVE else efl0,efl_weight if k in ACTIVE else 24.)
        index=mfe.NumberOfOperands
        allowed=efl_limit if k in ACTIVE else .22
        desired=target if k in ACTIVE else efl0
        add(s,a,'OPGT',(index,),desired-allowed,230.)
        add(s,a,'OPLT',(index,),desired+allowed,230.)
        products=[]
        for py in (.25,.5,.75,.95,1.):
            ray=(IMAGE,2,0.,0.,0.,py)
            add(s,a,'REAY',ray)
            row=mfe.NumberOfOperands
            add(s,a,'RETY',ray)
            products.append((row,mfe.NumberOfOperands,value(s,a,'REAY',*ray),value(s,a,'RETY',*ray)))
        start=mfe.NumberOfOperands+1
        for x,y,_,_ in products:
            add(s,a,'PROD',(x,y))
        scale=max(sum(u*u for _,_,_,u in products),1e-7)
        prior=sum(y*u for _,_,y,u in products)
        # At the already solved settings preserve the projected-focus numerator.
        weights={1:wide_scale,3:1.4,4:3.5,5:1.8}
        sumrow=add(s,a,'OSUM',(start,mfe.NumberOfOperands),0. if k in ACTIVE else prior,
            (weights[k]*focus_multiplier if k in ACTIVE else 85.)/scale**2)
        sums.append((sumrow,prior))
        for j in AIR:
            add(s,a,'CTGT',(j,),.14,100.)
        for j in (1,2,3,4,7,8,9,10):
            add(s,a,'ETGT',(j,),.34,150.)
        if k in ACTIVE and motion:
            for j in (3,6):
                t=s.LDE.GetSurfaceAt(j).Thickness
                add(s,a,'CTGT',(j,),max(.145,t-motion),guard)
                add(s,a,'CTLT',(j,),t+motion,guard)
            for j in (3,7,8,9,10,11):
                dim=s.LDE.GetSurfaceAt(j).SemiDiameter
                for wave in (1,3):
                    for py in (-1.,1.):
                        add(s,a,'REAR',(j,wave,0.,1.,0.,py))
                        add(s,a,'OPLT',(mfe.NumberOfOperands,),dim-.02,guard)
    merit_value=float(mfe.CalculateMeritFunction())
    if merit_value<1e8:
        difference=max(abs(float(row.Value)-expected) for row,expected in sums)
        if difference>1e-6:
            raise RuntimeError(f'Native pupil sum differs from the sampled products by {difference:g}')
        print('Verified native pupil sum maximum deviation',difference,flush=True)
    return merit_value

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('name')
    p.add_argument('--surfaces',nargs='*',type=int,default=[])
    p.add_argument('--fixed-motion',action='store_true')
    p.add_argument('--cycles',type=int,choices=(5,10,50),default=50)
    p.add_argument('--motion',type=float,default=2.)
    p.add_argument('--active',type=int,nargs='+',choices=(1,3,4,5),default=[1,3,4,5])
    p.add_argument('--focus-multiplier',type=float,default=1.)
    p.add_argument('--guard',type=float,default=28.)
    p.add_argument('--wide-scale',type=float,default=3.5)
    p.add_argument('--efl-limit',type=float,default=1.9)
    p.add_argument('--efl-weight',type=float,default=1.8)
    args=p.parse_args()
    for key in tuple(ACTIVE):
        if key not in args.active:
            ACTIVE.pop(key)
    with connect(args.source) as (s,a):
        configure_pickups(s,a,not args.fixed_motion)
        if not args.fixed_motion:
            rows=gap_rows(s,a)
            for k in range(1,12):
                if k not in ACTIVE:
                    for i in (0,2):
                        rows[i].GetOperandCell(k).MakeSolveFixed()
        variables(s,args.surfaces)
        for j in range(1,IMAGE):
            row=s.LDE.GetSurfaceAt(j)
            row.ConicCell.MakeSolveFixed()
            if str(row.Type).lower().startswith('evenasp'):
                row.GetSurfaceCell(a.Editors.LDE.SurfaceColumn.Par2).MakeSolveFixed()
        initial=merit(s,a,args.surfaces,args.wide_scale,args.guard,
                      0. if args.fixed_motion else args.motion,args.efl_limit,args.efl_weight,args.focus_multiplier)
        if not math.isfinite(initial) or initial>1e8:
            print('Native merit unavailable',initial,flush=True)
            return
        merit_values=dls(s,a,args.cycles)
        model=props(s,a)
        for k,row in enumerate(model,1):
            s.MCE.SetCurrentConfiguration(k)
            row['real_focus_mm']=native_focus(s,a)[0]
        report=dict(name=args.name,surfaces=args.surfaces,merit=merit_values,configurations=model)
        with (DATA/'native_dls.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(report,default=lambda x:float(x))+'\n')
        print(args.name,merit_values,[(round(r['efl'],3),round(r['real_focus_mm'],3)) for r in model],flush=True)
        save_new(s,args.name)

if __name__=='__main__':
    main()




