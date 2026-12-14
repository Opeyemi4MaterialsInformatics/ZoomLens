"""Retain only a dense-grid-valid fraction of a Phase 4 native step."""
import argparse
from pathlib import Path
import math
from export_analysis import csv_write
from phase3_continuation import quickcheck, restore, snapshot
from phase3_dense_ray_validation import audit
from phase2_build import save_new
from phase4_motion import DATA, ACTIVE
from zos_connect import connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('start',type=Path)
    p.add_argument('trial',type=Path)
    p.add_argument('name')
    p.add_argument('--steps',type=float,nargs='+',default=[1.,.85,.72,.60,.46,.30,.18,.10])
    args=p.parse_args()
    with connect(args.trial) as (s,a):
        goal=snapshot(s,a)
    with connect(args.start) as (s,a):
        base=snapshot(s,a)
        baseline=quickcheck(s,a)
        focus0=max(abs(r['focus']) for r in baseline)
        records=[]
        for fraction in args.steps:
            restore(s,a,tuple(x+fraction*(y-x) for x,y in zip(base,goal)))
            report=quickcheck(s,a)
            worst=max(abs(r['focus']) for r in report)
            protected=max(abs(r['focus']-old['focus']) for r,old in zip(report,baseline) if r['config'] not in ACTIVE)
            misses=sum(r['failures'] for r in report)
            print(fraction,worst,protected,misses,flush=True)
            records.extend(dict(step=fraction,**r) for r in report)
            if not math.isfinite(worst) or worst>=focus0-.015 or protected>.33:
                continue
            if any(abs(r['error'])>2.12 or r['failures'] or r['gap']<=.35 or r['clearance']<=0
                   or not r['finite'] or abs(r['detector']-190.63285)>1e-6 for r in report):
                continue
            output=DATA/f'{args.name}_{fraction:g}'
            checks,_=audit(s,a,output)
            if all(r['failed']==r['surface_ray_aperture_overruns']==0 and r['minimum_clearance_mm']>0 for r in checks):
                save_new(s,args.name)
                (DATA/f'{args.name}_accepted_fraction.txt').write_text(f'{fraction:g}\n',encoding='utf-8')
                break
        csv_write(DATA/f'{args.name}_steps.csv',records)

if __name__=='__main__':
    main()

