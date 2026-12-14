"""Audit the dense grid and the saved common physical apertures."""
import argparse
import math
from pathlib import Path
from export_analysis import csv_write,native_rays
from phase2_build import IMAGE,save_new
from phase2_optimize import props
from phase2_validate import field_trace
from zos_connect import connect

SURFACES=(1,2,3,4,5,7,8,9,10,11)

def audit(system,api,out,measure_apertures=True):
    geometry=props(system,api)
    tally,failures,apertures,overruns=[],[],[],[]
    for k,p in enumerate(geometry,1):
        system.MCE.SetCurrentConfiguration(k)
        waves=system.SystemData.Wavelengths
        tags,hits=field_trace(system,api,IMAGE)
        margin=float('inf')
        count=0
        if measure_apertures:
            for j in SURFACES:
                surf=system.LDE.GetSurfaceAt(j)
                radius=float(surf.SemiDiameter)
                rays=native_rays(system,api,j,tags)
                radial=[(math.hypot(r['x'],r['y']),index) for index,r in enumerate(rays)
                        if r['errorcode']==r['vignettecode']==0]
                if not radial:
                    continue
                maximum,index=max(radial)
                margin=min(margin,radius-maximum)
                for height,i in radial:
                    if height<=radius+1e-5:
                        continue
                    count+=1
                    wave,hy,px,py=tags[i]
                    ray=rays[i]
                    overruns.append(dict(config=k,efl_mm=p['efl'],field_deg=hy*p['field_deg'],
                                         wavelength_um=waves.GetWavelength(wave).Wavelength,px=px,py=py,
                                         surface=j,ray_height_mm=height,semi_diameter_mm=radius,
                                         ray_angle_deg=math.degrees(math.atan2(math.hypot(ray['l'],ray['m']),ray['n'])),
                                         failure='physical_aperture_overrun'))
                wave,hy,px,py=tags[index]
                apertures.append(dict(config=k,surface=j,common_semidiameter_mm=radius,max_hit_radius_mm=maximum,
                                      radial_margin_mm=radius-maximum,wave_um=waves.GetWavelength(wave).Wavelength,
                                      field_deg=hy*p['field_deg'],px=px,py=py))
        passed=0
        chief=None
        failure_surfaces={}
        for i,ray in enumerate(hits):
            failed_at=abs(ray['errorcode'] or ray['vignettecode'])
            if failed_at>1:
                failure_surfaces.setdefault(failed_at,[]).append(i)
        preceding={}
        for surface,indices in failure_surfaces.items():
            arrived=native_rays(system,api,surface-1,[tags[i] for i in indices])
            preceding.update(zip(indices,arrived,strict=True))
        for i,(tag,ray) in enumerate(zip(tags,hits,strict=True)):
            wave,hy,px,py=tag
            error=ray['errorcode']
            vig=ray['vignettecode']
            if not error and not vig:
                passed+=1
                if wave==2 and hy==1 and px==py==0:
                    chief=ray['y']
                continue
            j=abs(error or vig)
            before=preceding.get(i,{})
            failures.append(dict(config=k,efl_mm=p['efl'],wavelength_um=waves.GetWavelength(wave).Wavelength,
                                 field_deg=p['field_deg']*hy,px=px,py=py,surface=j,
                                 failure='TIR' if error<0 else 'miss' if error>0 else 'vignette',
                                 semi_diameter_mm=system.LDE.GetSurfaceAt(j).SemiDiameter,
                                 previous_ray_height_mm=math.hypot(before['x'],before['y']) if before else None,
                                 previous_ray_angle_deg=math.degrees(math.atan2(math.hypot(before['l'],before['m']),before['n'])) if before else None,
                                 **{f'previous_{key}':before.get(key) for key in ('x','y','z','l','m','n')}))
        tally.append(dict(config=k,passed=passed,failed=len(hits)-passed,corner_deg=p['field_deg'],
                          corner_green_chief_height_mm=chief,efl_mm=p['efl'],detector_mm=p['detector'],
                          minimum_air_gap_mm=min(p['gaps']),minimum_clearance_mm=p['min_clearance'],
                          minimum_ray_to_clear_aperture_mm=margin if measure_apertures else '',
                          surface_ray_aperture_overruns=count,clearance_finite=p['clearance_finite']))
        print(tally[-1],flush=True)
    out.mkdir(exist_ok=True,parents=True)
    csv_write(out/'dense.csv',tally)
    csv_write(out/'failed_rays.csv',failures)
    csv_write(out/'aperture_margins.csv',apertures)
    csv_write(out/'aperture_overruns.csv',overruns)
    return tally,apertures

def main():
    p=argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--no-apertures',action='store_true')
    p.add_argument('--resize-and-save')
    p.add_argument('--radial-reserve',type=float,default=.12)
    p.add_argument('--auto-apertures',action='store_true')
    args=p.parse_args()
    with connect(args.design) as (s,a):
        if args.auto_apertures:
            for j in SURFACES:
                row=s.LDE.GetSurfaceAt(j)
                if not row.IsStop:
                    cell=row.SemiDiameterCell
                    cell.SetSolveData(cell.CreateSolveType(a.Editors.SolveType.Automatic))
        _,apertures=audit(s,a,args.out,not args.no_apertures)
        if args.resize_and_save:
            for j in SURFACES:
                surface=s.LDE.GetSurfaceAt(j)
                room=max(r['max_hit_radius_mm'] for r in apertures if r['surface']==j)+args.radial_reserve
                # A narrower fixed clear aperture may reduce lens intersection risk.
                surface.SemiDiameterCell.MakeSolveFixed()
                surface.SemiDiameter=room
            tally,_=audit(s,a,args.out/'resized')
            if all(not r['failed'] and not r['surface_ray_aperture_overruns']
                   and r['minimum_clearance_mm']>0 and r['minimum_air_gap_mm']>.4 for r in tally):
                save_new(s,args.resize_and_save)

if __name__=='__main__':
    main()






