"""Look for smaller feasible G2/G3 steps near the last validated configuration."""
import argparse
from pathlib import Path
import math
import numpy as np
from export_analysis import csv_write,native_rays
from phase2_build import IMAGE,gap_rows,save_new
from phase2_optimize import value,zoom_targets
from phase2_validate import field_trace
from phase3_focus_optimizer import DATA,apply,gaps,native_focus
from zos_connect import connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('name')
    args=p.parse_args()
    with connect(args.source) as (s,a):
        rows=gap_rows(s,a)
        logs=[]
        for k,target in enumerate(zoom_targets(s),1):
            s.MCE.SetCurrentConfiguration(k)
            geom=gaps(s)
            span=float(sum(geom))
            initial=native_focus(s,a)[0]
            if abs(initial)<1:
                continue
            best=initial
            fields=s.SystemData.Fields
            ratio=fields.GetField(2).Y/fields.GetField(3).Y
            tests=[(w,h,x,y) for w in (1,2,3) for h in (ratio,.875,1.)
                   for x,y in ((0,0),(0,.5),(0,1),(0,-1),(.5,.86),(-.5,.86))]
            for scale in (1.,.42,.16,.07):
                anchor=np.array([geom[0],sum(geom[:3])])
                trial=[]
                for dx in (-2,-1,0,1,2):
                    for dy in (-2,-1,0,1,2):
                        if not dx and not dy:
                            continue
                        x,y=anchor+scale*np.array([dx,dy])
                        pack=np.array([x,(y-x)/2,(y-x)/2,span-y])
                        if min(pack[0],pack[-1],pack[1]+pack[2])<=.4:
                            continue
                        apply(rows,k,pack)
                        efl=value(s,a,'EFFL',2)
                        if abs(efl-target)>1.65:
                            continue
                        z=native_focus(s,a)[0]
                        if math.isfinite(z) and abs(z)<abs(best)-.008:
                            trial.append((abs(z)+.035*abs(efl-target),z,efl,pack))
                for _,z,efl,pack in sorted(trial,key=lambda x:x[0]):
                    apply(rows,k,pack)
                    fast=native_rays(s,a,IMAGE,tests)
                    if any(r['errorcode'] or r['vignettecode'] for r in fast):
                        continue
                    _,hit=field_trace(s,a,IMAGE)
                    failures=sum(bool(r['errorcode'] or r['vignettecode']) for r in hit)
                    logs.append(dict(config=k,stage_mm=scale,focus_mm=z,efl_mm=efl,failures=failures))
                    if failures:
                        continue
                    geom=pack
                    best=z
                    break
                apply(rows,k,geom)
            print(k,'focus',initial,'->',best,flush=True)
        csv_write(DATA/f'{args.name}_local_search.csv',logs)
        save_new(s,args.name)

if __name__=='__main__':
    main()

