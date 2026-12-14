"""Test dense pupils and a common set of physical clear apertures across zoom."""
import argparse
import math
from pathlib import Path
from export_analysis import csv_write,native_rays
from phase2_build import DATA,IMAGE,save_new
from phase2_optimize import azimuth_pupil,props
from zos_connect import connect

ANGULAR_SAMPLES=(0.,.125,.25,.375,.5,.625,.75,.875,1.)

def field_trace(system,api,through):
    fields=system.SystemData.Fields
    edge=fields.GetField(2).Y
    corner=fields.GetField(3).Y
    hys=sorted(set((*ANGULAR_SAMPLES,edge/corner)))
    w=system.SystemData.Wavelengths
    requests=[(wave,h,px,py) for wave in range(1,w.NumberOfWavelengths+1)
              for h in hys for px,py in azimuth_pupil()]
    return requests,native_rays(system,api,through,requests)

def validate(system,api,out,save=None):
    out.mkdir(parents=True,exist_ok=True)
    limits=[0.]*IMAGE
    checks=[]
    failures=[]
    for k in range(1,system.MCE.NumberOfConfigurations+1):
        system.MCE.SetCurrentConfiguration(k)
        cf=system.SystemData.Fields.GetField(3).Y
        w=system.SystemData.Wavelengths
        tags,rays=field_trace(system,api,IMAGE)
        for tag,ray in zip(tags,rays,strict=True):
            if ray['errorcode'] or ray['vignettecode']:
                nw,hy,px,py=tag
                code=ray['errorcode'] or ray['vignettecode']
                ns=abs(code)
                last=system.LDE.GetSurfaceAt(ns)
                pre=native_rays(system,api,ns-1,[tag])[0] if ns>1 else {}
                failures.append(dict(config=k,field_deg=cf*hy,wave_um=w.GetWavelength(nw).Wavelength,px=px,py=py,
                                     failure_surface=ns,clear_semidiameter_mm=last.SemiDiameter,
                                     failure='TIR' if ray['errorcode']<0 else 'miss' if ray['errorcode'] else 'vignetted',
                                     **{f'previous_{n}':pre.get(n) for n in ('x','y','z','l','m','n')}))
        valid=sum(h['errorcode']==h['vignettecode']==0 for h in rays)
        chiefs=[r['y'] for (wave,hy,px,py),r in zip(tags,rays) if hy==1 and px==py==0 and not r['errorcode']]
        checks.append(dict(config=k,corner_field_deg=cf,passed=valid,total=len(rays),failures=len(rays)-valid,
                           minimum_rgb_corner_chief_height_mm=min(chiefs,default=None),
                           maximum_rgb_corner_chief_height_mm=max(chiefs,default=None)))
        for j in range(1,IMAGE):
            _,results=field_trace(system,api,j)
            reached=[math.hypot(r['x'],r['y']) for r in results if r['errorcode']==r['vignettecode']==0]
            if reached:
                limits[j-1]=max(limits[j-1],max(reached))
    rows=[]
    for j,diameter in enumerate(limits[:-1],1):
        row=system.LDE.GetSurfaceAt(j)
        if j==6:
            continue
        row.SemiDiameterCell.MakeSolveFixed()
        row.SemiDiameter=diameter+.12
        rows.append(dict(surface=j,maximum_traced_radius_mm=diameter,common_semidiameter_mm=diameter+.12))
    physical=props(system,api)
    for check,geometry in zip(checks,physical,strict=True):
        check.update(fixed_detector_mm=geometry['detector'],common_aperture_min_clearance_mm=geometry['min_clearance'],
                     limiting_surface=geometry['limit_surface'],clearance_finite=geometry['clearance_finite'])
        print(check,flush=True)
    csv_write(out/'dense_rays_common_apertures.csv',checks)
    csv_write(out/'common_apertures.csv',rows)
    csv_write(out/'dense_ray_failures.csv',failures)
    if save and all(r['failures']==0 and r['common_aperture_min_clearance_mm']>.15 and r['clearance_finite'] for r in checks):
        for k in range(1,system.MCE.NumberOfConfigurations+1):
            system.MCE.SetCurrentConfiguration(k)
            _,results=field_trace(system,api,IMAGE)
            if any(h['errorcode'] or h['vignettecode'] for h in results):
                raise RuntimeError(f'Assigned clear apertures changed the validated trace in configuration {k}')
        save_new(system,save)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('--destination',type=Path,default=DATA/'dense')
    p.add_argument('--save')
    args=p.parse_args()
    with connect(args.design) as (system,api):
        validate(system,api,args.destination,args.save)

if __name__=='__main__':
    main()


