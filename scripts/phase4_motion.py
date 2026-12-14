"""Search independent G3 and coupled G2/G3 settings on four active positions."""
import argparse
import math
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from export_analysis import csv_write, native_rays
from phase2_build import IMAGE, gap_rows, save_new
from phase2_optimize import props, value
from phase2_validate import field_trace
from phase3_focus_optimizer import apply, gaps, native_focus
from zos_connect import ROOT, connect

DATA=ROOT/'data'/'phase4'
ACTIVE={1:50.,3:70.,4:80.,5:90.}

def solve(s,a,mode,out,efl_limit):
    rows=gap_rows(s,a)
    log=[]
    details=[]
    for k,target in ((k,ACTIVE[k]) for k in (4,5,1,3)):
        s.MCE.SetCurrentConfiguration(k)
        nominal=gaps(s)
        total=sum(nominal)
        origin=np.array([nominal[0],sum(nominal[:3])])
        focus0=native_focus(s,a)[0]
        fields=s.SystemData.Fields
        edge=fields.GetField(2).Y/fields.GetField(3).Y
        fast=[(w,h,px,py) for w in (1,2,3) for h in (edge,.875,1.)
              for px,py in [(0,0),(0,1),(0,-1),(0,.5),(.5,.86),(-.5,.86)]]
        def state(p):
            g2,g3=p
            mid=(g3-g2)/2
            pack=np.array([g2,mid,mid,total-g3])
            if min(pack[[0,3]])<.4 or mid<.2:
                return None,None
            apply(rows,k,pack)
            return pack,value(s,a,'EFFL',2)
        candidates={}
        def add(p):
            if tuple(np.round(p,5)) in candidates:
                return
            pack,f=state(p)
            if pack is None or abs(f-target)>efl_limit:
                return
            z=native_focus(s,a)[0]
            if np.isfinite(z) and abs(z)<abs(focus0)-.005:
                candidates[tuple(np.round(p,5))]=(abs(z)+.055*abs(f-target),z,f,pack)
        if mode=='g3':
            for delta in np.r_[np.arange(-12,12.01,.35),np.arange(-1.,1.01,.07)]:
                add(origin+[0.,delta])
        else:
            for efl_weight in (.18,.65,2.):
                def residual(p):
                    pack,f=state(p)
                    if pack is None:
                        return [30.+abs(p[1]-p[0]),10.,0.,0.]
                    z=native_focus(s,a)[0]
                    return [z if np.isfinite(z) else 50.,efl_weight*(f-target),
                            .012*(p[0]-origin[0]),.012*(p[1]-origin[1])]
                for seed in (origin,origin+[-2.,-3.],origin+[2.,3.]):
                    fit=least_squares(residual,seed,bounds=(origin-19.,origin+19.),
                                      diff_step=.0003,max_nfev=27)
                    for frac in (1.,.85,.65,.5,.35,.22,.13,.07):
                        add(origin+frac*(fit.x-origin))
            # Local alternatives to the fitted trajectory can preserve a marginal ray.
            for dx in (-1.2,-.6,-.3,-.12,0.,.12,.3,.6,1.2):
                for dy in (-2.,-1.,-.5,-.2,0.,.2,.5,1.,2.):
                    add(origin+[dx,dy])
        final=nominal
        best=focus0
        for _,z,f,pack in sorted(candidates.values(),key=lambda c:c[0]):
            apply(rows,k,pack)
            ray=native_rays(s,a,IMAGE,fast)
            rejected=sum(bool(r['errorcode'] or r['vignettecode']) for r in ray)
            if rejected:
                log.append(dict(config=k,efl_mm=f,focus_mm=z,trace='coarse',failed=rejected))
                continue
            tags,hit=field_trace(s,a,IMAGE)
            failed=0
            wavebook=s.SystemData.Wavelengths
            for tag,r in zip(tags,hit):
                err,vig=r['errorcode'],r['vignettecode']
                if not (err or vig):
                    continue
                failed+=1
                wave,hy,px,py=tag
                surf=abs(err or vig)
                pre=native_rays(s,a,surf-1,[tag])[0] if surf>1 else {}
                details.append(dict(config=k,efl_mm=f,focus_mm=z,field_deg=hy*fields.GetField(3).Y,
                                    wavelength_um=wavebook.GetWavelength(wave).Wavelength,px=px,py=py,surface=surf,
                                    failure='TIR' if err<0 else 'miss' if err else 'vignette',
                                    aperture_mm=s.LDE.GetSurfaceAt(surf).SemiDiameter,
                                    previous_height_mm=math.hypot(pre['x'],pre['y']) if pre else None,
                                    previous_angle_deg=math.degrees(math.atan2(math.hypot(pre['l'],pre['m']),pre['n'])) if pre else None))
            log.append(dict(config=k,efl_mm=f,focus_mm=z,trace='dense',failed=failed))
            if not failed:
                final=pack
                best=z
                break
        apply(rows,k,final)
        print(k,target,focus0,'->',best,value(s,a,'EFFL',2),flush=True)
    csv_write(out,log)
    csv_write(out.with_name(out.stem+'_failed_rays.csv'),details)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('name')
    p.add_argument('--mode',choices=('g3','coupled'),required=True)
    p.add_argument('--efl-limit',type=float,default=2.)
    args=p.parse_args()
    with connect(args.source) as (s,a):
        solve(s,a,args.mode,DATA/f'{args.name}_search.csv',args.efl_limit)
        r=props(s,a)
        if any(not g['clearance_finite'] or g['min_clearance']<=0 or abs(g['detector']-190.63285)>1e-6 for g in r):
            raise RuntimeError('Motion trial violates fixed-track or positive-clearance condition')
        save_new(s,args.name)

if __name__=='__main__':
    main()


