"""Probe the native focus surface along local EFL contours and test ray feasibility."""
import argparse
from pathlib import Path
import math
import numpy as np
from scipy.optimize import brentq
from export_analysis import csv_write,native_rays
from phase2_build import IMAGE,gap_rows,save_new
from phase2_optimize import props,value
from phase2_validate import field_trace
from phase3_focus_optimizer import apply,gaps,native_focus
from phase4_motion import DATA,ACTIVE
from zos_connect import connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('name')
    p.add_argument('--configs',nargs='+',type=int,default=[4,5,1,3])
    p.add_argument('--efl-limit',type=float,default=2.1)
    p.add_argument('--probe',action='store_true')
    args=p.parse_args()
    logs,failures,selected=[],[],[]
    with connect(args.source) as (s,a):
        rows=gap_rows(s,a)
        for k in args.configs:
            target=ACTIVE[k]
            s.MCE.SetCurrentConfiguration(k)
            base=gaps(s)
            span=sum(base)
            b2,b3=base[0],sum(base[:3])
            focus0=native_focus(s,a)[0]
            def assign(x,y):
                g=(x,(y-x)/2,(y-x)/2,span-y)
                apply(rows,k,g)
                return np.asarray(g)
            def ef(x,y):
                assign(x,y)
                return value(s,a,'EFFL',2)
            ref_ef=ef(b2,b3)
            candidates=[]
            for y in sorted(set(b3+np.r_[np.arange(-18.,18.1,1.5),[-.75,-.3,0.,.3,.75]]),key=lambda y:abs(y-b3)):
                hi=min(y-.45,b2+23.)
                lo=max(.43,b2-23.)
                if hi<=lo or span-y<.45:
                    continue
                abscissa=np.linspace(lo,hi,6)
                efls=[ef(x,y) for x in abscissa]
                for wanted in sorted(set([target-args.efl_limit+.015,target,target+args.efl_limit-.015,
                                          float(np.clip(ref_ef,target-args.efl_limit+.015,target+args.efl_limit-.015))])):
                    for xl,xh,fl,fh in zip(abscissa[:-1],abscissa[1:],efls[:-1],efls[1:]):
                        if (fl-wanted)*(fh-wanted)>0:
                            continue
                        root=brentq(lambda x:ef(x,y)-wanted,xl,xh,xtol=.001)
                        pack=assign(root,y)
                        z=native_focus(s,a)[0]
                        if math.isfinite(z):
                            candidates.append((abs(z)+.06*abs(wanted-target),z,wanted,pack))
            kept=base
            best=focus0
            j=0
            for score,z,f,pack in sorted(candidates,key=lambda r:r[0]):
                if abs(z)>=abs(focus0)-.008:
                    continue
                apply(rows,k,pack)
                tags,hits=field_trace(s,a,IMAGE)
                bad=[(tag,r) for tag,r in zip(tags,hits) if r['errorcode'] or r['vignettecode']]
                logs.append(dict(config=k,efl_mm=f,g2_gap_mm=pack[0],g3_coordinate_proxy_mm=sum(pack[:3]),
                                 native_focus_mm=z,failed=len(bad),trial=j))
                by_surface={}
                for index,(tag,hit) in enumerate(bad):
                    surface=abs(hit['errorcode'] or hit['vignettecode'])
                    if surface>1:
                        by_surface.setdefault(surface,[]).append(index)
                preceding={}
                for surface,indices in by_surface.items():
                    preceding.update(zip(indices,native_rays(s,a,surface-1,[bad[i][0] for i in indices]),strict=True))
                for index,((wave,hy,px,py),hit) in enumerate(bad):
                    err,vig=hit['errorcode'],hit['vignettecode']
                    surf=abs(err or vig)
                    previous=preceding.get(index,{})
                    failures.append(dict(config=k,trial=j,actual_efl_mm=f,wavelength_index=wave,
                                         field_deg=hy*s.SystemData.Fields.GetField(3).Y,px=px,py=py,
                                         surface=surf,errorcode=err,vignettecode=vig,
                                         wavelength_um=s.SystemData.Wavelengths.GetWavelength(wave).Wavelength,
                                         previous_height_mm=math.hypot(previous['x'],previous['y']) if previous else None,
                                         previous_angle_deg=math.degrees(math.atan2(math.hypot(previous['l'],previous['m']),previous['n'])) if previous else None,
                                         semi_diameter_mm=s.LDE.GetSurfaceAt(surf).SemiDiameter))
                j+=1
                if not bad or args.probe:
                    kept=pack
                    best=z
                    break
                if j>=12:
                    break
            apply(rows,k,kept)
            selected.append(dict(config=k,before_focus_mm=focus0,after_focus_mm=best,efl_mm=value(s,a,'EFFL',2)))
            print(selected[-1],flush=True)
        csv_write(DATA/f'{args.name}_contours.csv',logs)
        csv_write(DATA/f'{args.name}_failed_rays.csv',failures)
        csv_write(DATA/f'{args.name}_selections.csv',selected)
        g=props(s,a)
        if all(r['min_clearance']>0 and r['clearance_finite'] and abs(r['detector']-190.63285)<1e-6 for r in g):
            save_new(s,args.name)

if __name__=='__main__':
    main()



