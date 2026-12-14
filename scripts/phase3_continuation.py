"""Backtrack a native-DLS step against ray, aperture and fixed-track checks."""
import argparse
import math
from pathlib import Path
import numpy as np
from export_analysis import csv_write,native_rays
from phase2_build import AIR,IMAGE,gap_rows,save_new
from phase2_optimize import props,zoom_targets
from phase2_validate import field_trace
from phase3_focus_optimizer import DATA,apply,gaps,native_focus
from phase3_dense_ray_validation import audit
from zos_connect import connect

def snapshot(s,a):
    shape=[]
    for j in range(1,IMAGE):
        r=s.LDE.GetSurfaceAt(j)
        c=0. if math.isinf(r.Radius) or r.Radius==0 else 1./r.Radius
        a4=(r.GetSurfaceCell(a.Editors.LDE.SurfaceColumn.Par2).DoubleValue
            if str(r.Type).lower().startswith('evenasp') else 0.)
        shape.append((c,float(r.Conic),float(a4),float(r.Thickness)))
    air=[]
    for k in range(1,12):
        s.MCE.SetCurrentConfiguration(k)
        air.append(gaps(s))
    return np.array(shape),np.array(air)

def restore(s,a,tables):
    shape,air=tables
    for j,(c,k,q,t) in enumerate(shape,1):
        r=s.LDE.GetSurfaceAt(j)
        r.RadiusCell.MakeSolveFixed()
        r.ConicCell.MakeSolveFixed()
        r.Radius=float(1/c) if c else float('inf')
        r.Conic=float(k)
        if str(r.Type).lower().startswith('evenasp'):
            cell=r.GetSurfaceCell(a.Editors.LDE.SurfaceColumn.Par2)
            cell.MakeSolveFixed()
            cell.DoubleValue=float(q)
        if j not in AIR:
            r.Thickness=float(t)
    rows=gap_rows(s,a)
    for k,entries in enumerate(air,1):
        apply(rows,k,entries)

def quickcheck(s,a):
    result=[]
    for k,(g,target) in enumerate(zip(props(s,a),zoom_targets(s)),1):
        s.MCE.SetCurrentConfiguration(k)
        fields=s.SystemData.Fields
        h=fields.GetField(2).Y/fields.GetField(3).Y
        rays=[(w,fy,x,y) for w in (1,2,3) for fy in (h,.875,1.)
              for x,y in ((0,0),(0,1),(0,-1),(1,0),(-1,0),(0,.5),(.7,.7),(-.7,.7))]
        hits=native_rays(s,a,IMAGE,rays)
        f=native_focus(s,a)[0]
        margin=float('inf')
        for j in (7,8,9,10,11):
            maxrad=max((math.hypot(r['x'],r['y']) for r in native_rays(s,a,j,rays)
                        if not r['errorcode'] and not r['vignettecode']),default=float('inf'))
            margin=min(margin,s.LDE.GetSurfaceAt(j).SemiDiameter-maxrad)
        result.append(dict(config=k,focus=f,efl=g['efl'],error=g['efl']-target,clearance=g['min_clearance'],
                           aperture_margin=margin,failures=sum(bool(r['errorcode'] or r['vignettecode']) for r in hits),
                           detector=g['detector'],gap=min(g['gaps']),finite=g['clearance_finite']))
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('start',type=Path)
    p.add_argument('trial',type=Path)
    p.add_argument('name')
    p.add_argument('--steps',type=float,nargs='+',default=[.5,.30,.18,.10,.055])
    args=p.parse_args()
    with connect(args.trial) as (s,a):
        end=snapshot(s,a)
    with connect(args.start) as (s,a):
        first=snapshot(s,a)
        history=[]
        baseline=max(abs(r['focus']) for r in quickcheck(s,a))
        for step in args.steps:
            restore(s,a,tuple((1-step)*l+step*r for l,r in zip(first,end)))
            report=quickcheck(s,a)
            worst=max(abs(r['focus']) for r in report)
            print(step,'focus',worst,'fails',sum(r['failures'] for r in report),
                  'min clearance',min(r['clearance'] for r in report),
                  'min aperture',min(r['aperture_margin'] for r in report),flush=True)
            history.extend(dict(step=step,**r) for r in report)
            if math.isfinite(worst) and worst<baseline-.015 and all(
                abs(r['error'])<1.85 and r['failures']==0 and r['gap']>.4 and r['clearance']>0
                and r['aperture_margin']>=0 and r['finite'] and abs(r['detector']-190.63285)<1e-6 for r in report):
                tally,_=audit(s,a,DATA/f'{args.name}_{step:g}')
                if all(r['failed']==r['surface_ray_aperture_overruns']==0 for r in tally):
                    save_new(s,args.name)
                    break
        csv_write(DATA/f'{args.name}_steps.csv',history)

if __name__=='__main__':
    main()

