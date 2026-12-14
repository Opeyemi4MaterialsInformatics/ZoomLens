"""Refine a traceable green seed in RGB with a gradual field continuation."""
import numpy as np
from scipy.optimize import least_squares
from model import BACK, FIELDS, PUPIL, RADII, TARGETS, WAVES, first_order, gaps_from_parameters, index, trace
from zos_connect import ROOT

def main():
    seed = np.load(ROOT/'data'/'green_zoom_seed.npz')
    p = np.r_[seed['curvature']*100,seed['gaps'][:,:2].ravel()]
    high = np.r_[np.full(8,7.),np.full(6,119.)]
    low = np.r_[np.full(8,-7.),np.full(6,2.5)]
    best = None
    for fraction in np.r_[.35,np.arange(.37,1.,.02),1.]:
        def residual(v, checks=False):
            blocks = []
            curv = v[:8]/100
            gaps = gaps_from_parameters(v[8:])
            efls, bfls, minimum = [], [], []
            for gap, angles in zip(gaps,FIELDS):
                xy,margins = trace(curv,gap,angles*fraction,PUPIL,WAVES)
                efl,bfl = first_order(curv,gap,index(.5876))
                efls.append(efl)
                bfls.append(bfl)
                minimum.append(margins.min())
                blocks.extend([(xy-xy.mean(axis=(1,2),keepdims=True)).ravel()*.16,
                               np.minimum(margins-.012,0).clip(-50).ravel()*85])
            if checks:
                return np.asarray(efls),np.asarray(bfls),minimum
            return np.r_[*blocks,(np.asarray(efls)-TARGETS)*14,(np.array(bfls)-BACK)*5,
                         np.minimum(gaps-2.5,0).ravel()*15,(v[:8]-100/RADII)*.03]
        fit = least_squares(residual,p,bounds=(low,high),x_scale='jac',max_nfev=125)
        p = fit.x
        efl,bfl,margins = residual(p,True)
        print(fraction,fit.cost,efl,bfl,margins,flush=True)
        if min(margins)>0 and max(abs(efl-TARGETS))<.2 and max(abs(bfl-BACK))<.75:
            best = fraction
            np.savez(ROOT/'data'/'rgb_fraction_seed.npz',curvature=p[:8]/100,
                     gaps=gaps_from_parameters(p[8:]),field_fraction=fraction,wavelengths=WAVES,
                     efl=efl,bfl=bfl,cost=fit.cost)
        elif best is not None:
            break

if __name__=='__main__':
    main()

