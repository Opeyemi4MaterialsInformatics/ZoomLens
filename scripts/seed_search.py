"""Staged bounded search. All candidates require native validation."""
import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from model import BACK, FIELDS, GAPS, PUPIL, RADII, TARGETS, WAVES, first_order, gaps_from_parameters, index, trace

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--iterations',type=int,default=220)
    args = parser.parse_args()
    p = np.r_[100/RADII, GAPS[:,:2].ravel()]
    for name, indices, waves, field_frac, efw in [
        ('green_geometry',np.arange(2,6),WAVES[1:2],.12,.35),
        ('green_zoom',np.arange(14),WAVES[1:2],.35,3),
        *[(f'continuation_{fraction:.2f}',np.arange(14),WAVES[1:2],fraction,8) for fraction in np.arange(.40,1.,.05)],
        ('green_field',np.arange(14),WAVES[1:2],1.,5),
        ('rgb',np.arange(14),WAVES,1.,8),
    ]:
        def residual(values, diagnostic=False):
            v = p.copy()
            v[indices] = values
            curv = v[:8]/100
            gaps = gaps_from_parameters(v[8:])
            image = []
            penal = []
            ef = []
            bf = []
            for config,(gap, angles, target) in enumerate(zip(gaps,FIELDS,TARGETS)):
                xy, margins = trace(curv,gap,angles*field_frac,PUPIL,waves)
                focal, bfl = first_order(curv,gap,index(.5876))
                ef.append(focal)
                bf.append(bfl)
                image.extend((xy-xy.mean(axis=(1,2),keepdims=True)).ravel())
                penal.extend((np.minimum(margins-.003,0).clip(-100)*25).ravel())
                # Keep image height close to the flat detector's radial references.
                height = target*np.tan(np.deg2rad(angles*field_frac))
                penal.extend(.08*(xy[:,len(waves)//2,0,1].clip(-500,500)-height))
            if diagnostic:
                return ef,bf,max(abs(np.array(image))),gaps
            return np.r_[np.asarray(image)*.35, penal,
                         (np.array(ef)-TARGETS).clip(-500,500)*efw,
                         (np.array(bf)-BACK).clip(-500,500)*2.,
                         np.minimum(gaps-2.,0).ravel()*15,
                         .025*(v[:8]-100/RADII)]
        initial = p[indices]
        ceiling = np.r_[np.full(8,7.),np.full(6,119.)]
        floor = np.r_[np.full(8,-7.),np.full(6,3.)]
        result = least_squares(residual, initial, bounds=(floor[indices],ceiling[indices]),
                               max_nfev=args.iterations, diff_step=1e-5, x_scale='jac')
        p[indices] = result.x
        efl,bfl,max_error,gaps = residual(result.x,True)
        print(name, result.cost, efl,bfl,max_error,flush=True)
        np.savez(ROOT/'data'/f'{name}_seed.npz', curvature=p[:8]/100,gaps=gaps,efl=efl,bfl=bfl,
                 field_fraction=field_frac, wavelengths=waves, cost=result.cost)

if __name__ == '__main__':
    main()



