"""Apply the smallest supported clear-aperture increment to a diagnosed vignette."""
import argparse
from pathlib import Path
from export_analysis import csv_write,native_rays
from phase2_build import IMAGE,save_new
from phase2_optimize import props
from phase2_validate import field_trace
from phase3_focus_optimizer import DATA
from phase3_dense_ray_validation import audit
from zos_connect import connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('name')
    p.add_argument('surface',type=int)
    p.add_argument('--increments',type=float,nargs='+',default=[.06,.12,.20,.32,.5,.8])
    args=p.parse_args()
    with connect(args.design) as (s,a):
        row=s.LDE.GetSurfaceAt(args.surface)
        base=float(row.SemiDiameter)
        history=[]
        for increment in args.increments:
            row.SemiDiameter=base+increment
            geometry=props(s,a)
            if any(g['min_clearance']<=0 or not g['clearance_finite'] for g in geometry):
                break
            counts=[]
            for k in range(1,len(geometry)+1):
                s.MCE.SetCurrentConfiguration(k)
                _,hits=field_trace(s,a,IMAGE)
                counts.append(sum(bool(r['errorcode'] or r['vignettecode']) for r in hits))
            result=dict(surface=args.surface,increment_mm=increment,common_radius_mm=base+increment,
                        failures=sum(counts),min_clearance_mm=min(g['min_clearance'] for g in geometry))
            history.append(result)
            print(result,flush=True)
            if not sum(counts):
                checks,_=audit(s,a,DATA/args.name)
                if all(r['failed']==r['surface_ray_aperture_overruns']==0 for r in checks):
                    save_new(s,args.name)
                    break
        csv_write(DATA/f'{args.name}_aperture_grid.csv',history)

if __name__=='__main__':
    main()

