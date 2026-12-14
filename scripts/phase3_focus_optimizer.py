"""Optimize both moving-group positions against native real-ray focus."""
import argparse
import math
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from export_analysis import csv_write,native_rays
from phase2_build import AIR,IMAGE,fixed,gap_rows,save_new
from phase2_optimize import azimuth_pupil,props,value,zoom_targets
from phase2_validate import field_trace
from zos_connect import ROOT,connect

DATA=ROOT/'data'/'phase3'
START=ROOT/'zemax'/'Zoom_Phase3_Start.zos'
FAST_PUPIL=[(0.,0.)]+[(r,0.) for r in (.25,.5,.75,.95,1.)]*4
AXIAL=[(2,0.,x,y) for x,y in azimuth_pupil()]
FAST_AXIAL=[(2,0.,x,y) for x,y in FAST_PUPIL]

def native_focus(system,api,dense=True):
    hits=native_rays(system,api,IMAGE,AXIAL if dense else FAST_AXIAL)
    if any(r['errorcode'] or r['vignettecode'] or r['n']<=0 for r in hits):
        return np.nan,np.nan,np.nan
    y=np.asarray([(r['x'],r['y']) for r in hits])
    u=np.asarray([(r['l']/r['n'],r['m']/r['n']) for r in hits])
    y-=y.mean(axis=0)
    u-=u.mean(axis=0)
    z=-np.sum(y*u)/np.sum(u*u)
    return float(z),float(np.sqrt(np.mean(np.sum(y*y,axis=1)))*1000),float(np.sqrt(np.mean(np.sum((y+z*u)**2,axis=1)))*1000)

def gaps(system):
    return np.array([float(system.LDE.GetSurfaceAt(j).Thickness) for j in AIR])

def apply(rows,k,values):
    for row,v in zip(rows,values,strict=True):
        fixed(row.GetOperandCell(k),v)

def search_motion(system,api,out,limits,efl_limit):
    rows=gap_rows(system,api)
    anchors=props(system,api)
    results=[]
    for k,target in enumerate(zoom_targets(system),1):
        system.MCE.SetCurrentConfiguration(k)
        original=gaps(system)
        span=sum(original)
        base=np.array([original[0],sum(original[:3])])
        f0=native_focus(system,api)[0]
        initial_valid=abs(anchors[k-1]['efl']-target)<=efl_limit
        fields=system.SystemData.Fields
        ratio=fields.GetField(2).Y/fields.GetField(3).Y
        quick=[(w,h,x,y) for w in (1,2,3) for h in (ratio,.875,1.)
               for x,y in ((0.,0.),(0.,-1.),(0.,1.),(.707,.707),(-.707,-.707),(0.,.5))]
        def place(x):
            front,comp=x
            a=comp-front
            b=span-comp
            if a<=.40 or b<=.45 or front<=.45:
                return None
            apply(rows,k,[front,a/2,a/2,b])
            return value(system,api,'EFFL',2)

        def evaluate(x):
            f=place(x)
            if f is None:
                penalty=20+15*max(x[0]+.4-x[1],.45-x[0],x[1]+.45-span,0.)
                return 0.,penalty
            z=native_focus(system,api)[0]
            return f,z if math.isfinite(z) else 30.

        candidates=[]
        for weight,offset in [(1.,(0.,0.)),(.27,(0.,0.)),(.65,(-3.,-3.)),(.65,(3.,3.))]:
            start=np.maximum(base+offset,.5)
            def residual(x):
                f,z=evaluate(x)
                return np.r_[z,weight*(f-target),.015*(x-base)]
            bounds=(np.maximum(base-limits,.46),np.minimum(base+limits,span-.46))
            start=np.clip(start,bounds[0]+1e-5,bounds[1]-1e-5)
            result=least_squares(residual,start,bounds=bounds,diff_step=3e-4,max_nfev=30,xtol=1e-5)
            print('fit',k,weight,np.round(result.x-base,3),np.round(evaluate(result.x),3),flush=True)
            for step in (1.,.9,.75,.58,.4,.22,.1):
                x=base+step*(result.x-base)
                f,z=evaluate(x)
                if f and abs(f-target)<=efl_limit and (not initial_valid or abs(z)<abs(f0)+.02):
                    candidates.append((abs(z)+.08*abs(f-target),tuple(x)))
        best=dict(score=abs(f0) if initial_valid else math.inf,focus=f0,efl=anchors[k-1]['efl'],settings=tuple(original),count=3630)
        checks=0
        tried=set()
        for _,position in sorted(candidates):
            key=tuple(round(x,3) for x in position)
            if key in tried:
                continue
            tried.add(key)
            focal=place(position)
            focus,*_=native_focus(system,api)
            score=abs(focus)+.08*abs(focal-target)
            if not math.isfinite(score) or score>=best['score']:
                continue
            hit=native_rays(system,api,IMAGE,quick)
            if any(r['errorcode'] or r['vignettecode'] for r in hit):
                continue
            checks+=1
            tags,hit=field_trace(system,api,IMAGE)
            bad=[(tag,r) for tag,r in zip(tags,hit) if r['errorcode'] or r['vignettecode']]
            if bad:
                for (w,h,px,py),r in bad:
                    results.append(dict(config=k,target=target,selection='rejected_ray',efl=focal,focus_mm=focus,
                                        field_deg=h*fields.GetField(3).Y,wavelength=w,px=px,py=py,
                                        errorcode=r['errorcode'],vignettecode=r['vignettecode']))
                if checks>=8:
                    break
                continue
            best=dict(score=score,focus=focus,efl=focal,settings=tuple(gaps(system)),count=len(hit))
            break
        apply(rows,k,best['settings'])
        print('retained setting',k,target,best['efl'],f0,best['focus'],flush=True)
        results.append(dict(config=k,target=target,selection='retained',efl=best['efl'],focus_mm=best['focus'],
                            field_deg='',wavelength='',px='',py='',errorcode='',vignettecode=''))
    csv_write(out,results)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,default=START)
    p.add_argument('--name',default='Zoom_Phase3_MotionFocus_v01')
    p.add_argument('--range',type=float,default=13.)
    p.add_argument('--efl-limit',type=float,default=1.35)
    args=p.parse_args()
    with connect(args.source) as (s,a):
        search_motion(s,a,DATA/f'{args.name}_search.csv',args.range,args.efl_limit)
        save_new(s,args.name)

if __name__=='__main__':
    main()



