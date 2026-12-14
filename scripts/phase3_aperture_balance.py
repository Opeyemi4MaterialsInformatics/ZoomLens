"""Balance common apertures after a native vignette has been localized."""
import argparse
from collections import Counter
from pathlib import Path
import math
from export_analysis import csv_write
from phase2_build import save_new
from phase2_optimize import props
from phase2_validate import field_trace
from phase3_dense_ray_validation import audit
from phase3_focus_optimizer import DATA
from zos_connect import connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('name')
    p.add_argument('--increment',type=float,default=.08)
    args=p.parse_args()
    with connect(args.source) as (s,a):
        observations=[]
        for step in range(10):
            states=props(s,a)
            if not all(r['min_clearance']>0 and r['clearance_finite'] for r in states):
                print('Common-aperture geometry became invalid',flush=True)
                break
            violations=Counter()
            for k,g in enumerate(states,1):
                s.MCE.SetCurrentConfiguration(k)
                tags,hits=field_trace(s,a,s.LDE.NumberOfSurfaces-1)
                for (w,hy,px,py),hit in zip(tags,hits):
                    err=hit['errorcode']
                    vig=hit['vignettecode']
                    if err or vig:
                        typ='error' if err else 'vignette'
                        surf=abs(err or vig)
                        violations[(typ,surf)]+=1
                        observations.append(dict(step=step,config=k,wave=w,field_deg=hy*g['field_deg'],
                                                 px=px,py=py,errorcode=err,vignettecode=vig))
            print(step,dict(violations),min(g['min_clearance'] for g in states),flush=True)
            if not violations:
                result,_=audit(s,a,DATA/args.name)
                if all(not r['failed'] and not r['surface_ray_aperture_overruns'] for r in result):
                    save_new(s,args.name)
                break
            if any(typ!='vignette' or j==s.LDE.NumberOfSurfaces-1 or s.LDE.GetSurfaceAt(j).IsStop
                   for typ,j in violations):
                break
            for typ,j in violations:
                s.LDE.GetSurfaceAt(j).SemiDiameter+=args.increment
        csv_write(DATA/f'{args.name}_aperture_balance.csv',observations)

if __name__=='__main__':
    main()

