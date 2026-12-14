"""Try full-field seeds while preserving the fixed mechanical datums."""
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from model import *

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data'

def solve():
    rng = np.random.default_rng(5370)
    maximum = np.r_[np.full(8,6.5),np.full(6,119.)]
    minimum = np.r_[np.full(8,-6.5),np.full(6,2.5)]
    pupil = PUPIL[[0,1,2,3,4,9,12]]
    def assess(v,waves=WAVES, fraction=1, mode=1):
        gaps = gaps_from_parameters(v[8:])
        c = v[:8]/100
        result = []
        failures = 0
        bfls, efls = [],[]
        powers = (c[::2]-c[1::2])*(index(.5876)-1) + index(.5876)**-1*(index(.5876)-1)**2*c[::2]*c[1::2]*GLASS
        for g, angles, target in zip(gaps,FIELDS,TARGETS):
            efl,bfl = first_order(c,g,index(.5876))
            bfls.append(bfl)
            efls.append(efl)
            xy,m = trace(c,g,angles*fraction,pupil,waves)
            failures += np.count_nonzero(np.min(m,axis=0)<0)
            cent = xy.mean(axis=(1,2),keepdims=True)
            radial = target*np.tan(np.deg2rad(angles*fraction))
            result.extend(np.r_[(np.arcsinh((xy-cent)/3)*1.4).ravel(),
                                 .06*(xy[:,len(waves)//2,0,1]-radial),
                                 (np.minimum(m-.009,0).clip(-30)*12).ravel()])
        order = np.r_[np.diff(gaps[:,0]), -np.diff(gaps[:,:2].sum(axis=1))]
        fit = np.r_[np.arcsinh((np.array(efls)-TARGETS)/6)*30,
                    np.arcsinh((np.array(bfls)-BACK)/6)*12,
                    np.minimum(gaps-2.4,0).ravel()*6, np.minimum(order-0.1,0)*1.5,
                    np.minimum(powers*np.array([1,-1,1,1])-.003,0)*450,
                    (v[:8]-100/RADII)*.025]
        if mode==2:
            return failures,efls,bfls
        return np.r_[fit,result]

    best = float('inf')
    for trial in range(18):
        if trial==0:
            start = np.r_[100/RADII,GAPS[:,:2].ravel()]
        elif trial==1:
            start = np.r_[[2,-1,-1,-.2,1,-1,1,-1],[20,72,37,49,48,34]]
        elif trial==2:
            start = np.r_[[2,-1,.6,2.6,2,-1,1,-1],[20,72,37,49,48,34]]
        else:
            power = rng.uniform([1,1,1,.55],[5,5,4,3])*[1,-1,1,1]
            bend = rng.uniform(-2.2,2.2,4)
            optical = np.column_stack((bend+.5*power,bend-.5*power)).ravel()
            start = np.r_[optical,[25,70,41,48,52,34]+rng.normal(0,6,6)]
        v = np.clip(start,minimum+.01,maximum-.01)
        for frac,waves,steps in [(0.55,WAVES[1:2],45),(.82,WAVES[1:2],65),(1.,WAVES,115)]:
            solution = least_squares(assess,v,args=(waves,frac),bounds=(minimum,maximum),
                                     max_nfev=steps,diff_step=2e-5,x_scale='jac')
            v = solution.x
        fail,efl,bfl = assess(v,mode=2)
        score = solution.cost + fail*14
        print(trial, round(solution.cost,2),fail,np.round(efl,3),np.round(bfl,3),flush=True)
        if score < best:
            best = score
            np.savez(DATA/'full_field_seed.npz',curvature=v[:8]/100,gaps=gaps_from_parameters(v[8:]),
                     wavelengths=WAVES,field_fraction=1.,efl=efl,bfl=bfl,cost=solution.cost)

if __name__=='__main__':
    solve()

