"""Try small stop-interface and aperture changes after a localized trial fails."""
import argparse
from collections import Counter
from pathlib import Path
from export_analysis import csv_write
from phase2_build import IMAGE, save_new
from phase2_optimize import props
from phase2_validate import field_trace
from phase3_dense_ray_validation import audit
from phase4_motion import DATA
from zos_connect import connect

def violations(s,a,configs):
    counts=Counter()
    for k in configs:
        s.MCE.SetCurrentConfiguration(k)
        _,hits=field_trace(s,a,IMAGE)
        for r in hits:
            err,vig=r['errorcode'],r['vignettecode']
            if err or vig:
                counts[('error' if err else 'vignette',abs(err or vig))]+=1
    return counts

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('name')
    p.add_argument('--test-config',type=int,nargs='+',default=[5])
    p.add_argument('--try-stop',action='store_true')
    args=p.parse_args()
    logs=[]
    with connect(args.source) as (s,a):
        stop=s.LDE.GetSurfaceAt(2)
        conic=stop.Conic
        surfaces=(1,3,4,5,7,8,9,10,11)
        radii={j:s.LDE.GetSurfaceAt(j).SemiDiameter for j in surfaces}
        deltas=(0.,.03,-.03,.09,-.09,.18,-.18,.3,-.3) if args.try_stop else (0.,)
        for delta in deltas:
            stop.Conic=conic+delta
            for j,sd in radii.items():
                s.LDE.GetSurfaceAt(j).SemiDiameter=sd
            if any(kind=='error' for kind,j in violations(s,a,args.test_config)):
                logs.append(dict(stop_conic_delta=delta,step=0,minimum_clearance='',status='local native miss',failures=''))
                continue
            for step in range(10):
                g=props(s,a)
                edge=min(r['min_clearance'] for r in g)
                if edge<=0 or any(not r['clearance_finite'] for r in g):
                    logs.append(dict(stop_conic_delta=delta,step=step,minimum_clearance=edge,status='clearance',failures=''))
                    break
                fail=violations(s,a,range(1,12))
                logs.append(dict(stop_conic_delta=delta,step=step,minimum_clearance=edge,status=str(dict(fail)),failures=sum(fail.values())))
                print(logs[-1],flush=True)
                if not fail:
                    checks,_=audit(s,a,DATA/args.name)
                    if all(not r['failed'] and not r['surface_ray_aperture_overruns'] for r in checks):
                        save_new(s,args.name)
                        csv_write(DATA/f'{args.name}_repair.csv',logs)
                        return
                    break
                if any(kind=='error' or j not in surfaces for kind,j in fail):
                    break
                for _,j in fail:
                    row=s.LDE.GetSurfaceAt(j)
                    row.SemiDiameter+=.06
                    if row.SemiDiameter>radii[j]+.65:
                        break
                else:
                    continue
                break
    csv_write(DATA/f'{args.name}_repair.csv',logs)

if __name__=='__main__':
    main()

