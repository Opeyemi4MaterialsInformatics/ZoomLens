"""Test bounded adjustments at the diagnosed stop interface on all eleven settings."""
import argparse
from collections import Counter
from pathlib import Path
from export_analysis import csv_write
from phase2_build import IMAGE,save_new
from phase2_validate import field_trace
from phase3_dense_ray_validation import audit
from phase3_focus_optimizer import DATA
from zos_connect import connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('name')
    p.add_argument('--configs',type=int,nargs='+',required=True)
    args=p.parse_args()
    with connect(args.source) as (s,a):
        surface=s.LDE.GetSurfaceAt(2)
        base=surface.Conic
        records=[]
        best_score=float('inf')
        best_delta=None
        for delta in [-.06,.06,-.18,.18,-.35,.35,-.60,.60,-.85,.85]:
            surface.Conic=base+delta
            counts=Counter()
            for k in args.configs:
                s.MCE.SetCurrentConfiguration(k)
                _,rays=field_trace(s,a,IMAGE)
                for ray in rays:
                    if ray['errorcode'] or ray['vignettecode']:
                        counts[(ray['errorcode'],ray['vignettecode'])]+=1
            errors=sum(count for (e,v),count in counts.items() if e)
            vig=sum(count for (e,v),count in counts.items() if not e)
            record=dict(conic_delta=delta,local_errors=errors,local_vignettes=vig,all_errors='',all_vignettes='')
            records.append(record)
            if errors==0:
                counts=Counter()
                for k in range(1,12):
                    s.MCE.SetCurrentConfiguration(k)
                    _,rays=field_trace(s,a,IMAGE)
                    for ray in rays:
                        if ray['errorcode'] or ray['vignettecode']:
                            counts[(ray['errorcode'],ray['vignettecode'])]+=1
                errors=sum(c for (e,v),c in counts.items() if e)
                vig=sum(c for (e,v),c in counts.items() if not e)
                record.update(all_errors=errors,all_vignettes=vig)
                if not errors and vig<best_score:
                    best_score=vig
                    best_delta=delta
                if not errors and not vig:
                    checks,_=audit(s,a,DATA/args.name)
                    if all(not r['failed'] and not r['surface_ray_aperture_overruns']
                           and r['minimum_clearance_mm']>0 for r in checks):
                        save_new(s,args.name)
                        best_delta=None
                        break
            print(record,flush=True)
        if best_delta is not None and best_score>0:
            surface.Conic=base+best_delta
            save_new(s,args.name+'_VignetteTrial')
        csv_write(DATA/f'{args.name}_stop_grid.csv',records)

if __name__=='__main__':
    main()

