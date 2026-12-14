"""Localize sequential ray failures and separate aperture and geometry effects."""
import argparse
import math
import numpy as np
from export_analysis import csv_write, native_rays
from phase2_build import DATA
from zos_connect import ROOT, connect

def diagnose(system,api):
    system.MCE.SetCurrentConfiguration(1)
    fields=system.SystemData.Fields
    wave=system.SystemData.Wavelengths
    n=system.LDE.NumberOfSurfaces-1
    wavelength_order=range(1,wave.NumberOfWavelengths+1)
    pupil=[(0.,0.),(0.,-1.),(0.,1.),(-1.,0.),(1.,0.)]
    requests=[(w,1.,px,py) for w in wavelength_order for px,py in pupil]
    result=[]
    for req,last in zip(requests,native_rays(system,api,n,requests)):
        w,hy,px,py=req
        code=last['errorcode'] or last['vignettecode']
        surf=abs(int(code))
        row=system.LDE.GetSurfaceAt(surf or n)
        previous=system.LDE.GetSurfaceAt(max(1,surf-1))
        hit=native_rays(system,api,surf-1,[req])[0] if surf>1 else last
        disc=None
        plane_height=None
        if surf>1 and all(math.isfinite(hit[x]) for x in ('x','y','z','l','m','n')) and hit['n']!=0:
            point=np.array([hit['x'],hit['y'],hit['z']-previous.Thickness])
            vector=np.array([hit['l'],hit['m'],hit['n']])
            plane=point-point[2]/vector[2]*vector
            plane_height=float(np.linalg.norm(plane[:2]))
            radius=float(row.Radius)
            if radius and math.isfinite(radius):
                curv=1/radius
                b=vector[2]-curv*np.dot(point,vector)
                q=curv*np.dot(point,point)-2*point[2]
                disc=float(b*b-curv*q)
        result.append(dict(config='Wide',field_deg=fields.GetField(3).Y,
                           wave_um=wave.GetWavelength(w).Wavelength,px=px,py=py,
                           errorcode=last['errorcode'],vignettecode=last['vignettecode'],
                           failure=('TIR' if last['errorcode']<0 else 'miss' if last['errorcode']>0
                                    else 'vignetted' if last['vignettecode'] else 'passed'),
                           surface=surf,previous_x=hit['x'],previous_y=hit['y'],previous_z=hit['z'],
                           previous_l=hit['l'],previous_m=hit['m'],previous_n=hit['n'],
                           next_radius_mm=row.Radius,next_semi_diameter_mm=row.SemiDiameter,
                           projected_vertex_plane_height_mm=plane_height,sphere_discriminant=disc))
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source',default='Zoom_RealLens_RGB_FullField_Trial')
    args=p.parse_args()
    with connect(ROOT/'zemax'/f'{args.source}.zos') as (system,api):
        records=diagnose(system,api)
        csv_write(DATA/f'{args.source}_wide_corner_diagnosis.csv',records)
        print([r for r in records if r['px']==r['py']==0],flush=True)

if __name__=='__main__':
    main()

