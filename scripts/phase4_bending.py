"""Try approximate power-preserving G2 and G3 rebends with the cam held fixed."""
import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from export_analysis import csv_write
from phase2_build import save_new
from phase2_optimize import props, value, zoom_targets
from phase3_focus_optimizer import native_focus
from phase4_motion import ACTIVE, DATA
from phase3_dense_ray_validation import audit
from zos_connect import connect

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('source',type=Path)
    parser.add_argument('name')
    args=parser.parse_args()
    with connect(args.source) as (s,a):
        rows=[s.LDE.GetSurfaceAt(j) for j in (4,5,7,9)]
        c0=np.array([1/r.Radius for r in rows])
        targets=zoom_targets(s)
        def set_bend(p):
            d2,d3=np.asarray(p)*.001
            # Preserve the thin-group power to first order. The G3 rear
            # glass index step is larger than its front crown index step.
            delta=np.array([d2,d2,d3,d3*.768])
            for r,c in zip(rows,c0+delta):
                r.RadiusCell.MakeSolveFixed()
                r.Radius=float(1/c)
        def measure(p):
            set_bend(p)
            efl=[]; focus=[]
            for k in range(1,12):
                s.MCE.SetCurrentConfiguration(k)
                efl.append(value(s,a,'EFFL',2))
                focus.append(native_focus(s,a)[0])
            return np.asarray(efl),np.array(focus)
        ef0,z0=measure([0.,0.])
        protected=np.array([k not in ACTIVE for k in range(1,12)])
        w=np.array([1.7 if k==4 else 1. for k in range(1,12)])
        def residual(p):
            f,z=measure(p)
            bad=np.where(np.isfinite(z),z,40.)
            use=~protected
            return np.r_[bad[use]*w[use],7.*(bad-z0)[protected],
                         2.*(f-ef0)[protected],np.maximum(abs(f-targets)-2.05,0.)*7.,
                         .08*np.asarray(p)]
        q=[]
        for start in ([0.,0.],[.6,-.6],[-.6,.6]):
            sol=least_squares(residual,start,bounds=(-1.7,1.7),diff_step=.001,max_nfev=15,xtol=1e-4)
            for alpha in (1.,.7,.45,.25,.12):
                p=sol.x*alpha
                f,z=measure(p)
                q.append((max(abs(z)),p,f,z))
        log=[]
        for i,(worst,p,f,z) in enumerate(sorted(q,key=lambda x:x[0]),1):
            result=dict(trial=i,bend_g2_per_mm=p[0]*.001,bend_g3_per_mm=p[1]*.001,max_focus_mm=worst,
                        max_efl_error_mm=max(abs(f-targets)),protected_focus_drift_mm=max(abs(z[protected]-z0[protected])),
                        failures='')
            log.append(result)
            if worst>=max(abs(z0))-.015 or max(abs(f-targets))>2.1 or max(abs(z[protected]-z0[protected]))>.32:
                continue
            set_bend(p)
            checks,_=audit(s,a,DATA/f'{args.name}_trial{i}')
            result['failures']=sum(r['failed'] for r in checks)
            print(result,flush=True)
            if all(r['failed']==r['surface_ray_aperture_overruns']==0 and r['minimum_clearance_mm']>0 for r in checks):
                save_new(s,args.name)
                break
        csv_write(DATA/f'{args.name}_grid.csv',log)

if __name__=='__main__':
    main()

