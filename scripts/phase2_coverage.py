"""Determine the field that maps a green chief ray to the physical square corner."""
import argparse
import math
from pathlib import Path
from scipy.optimize import brentq
from export_analysis import csv_write,native_rays
from phase2_build import DATA,IMAGE,fixed
from phase2_optimize import azimuth_pupil
from zos_connect import connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('--out',type=Path,default=DATA/'physical_corner_coverage.csv')
    args=p.parse_args()
    with connect(args.design) as (s,a):
        mce=s.MCE
        row=next(r for j in range(1,mce.NumberOfOperands+1)
                 if (r:=mce.GetOperandAt(j)).Type==a.Editors.MCE.MultiConfigOperandType.YFIE and r.Param1==2)
        radius=math.hypot(17.5,17.5)
        result=[]
        for k in (1,(mce.NumberOfConfigurations+1)//2,mce.NumberOfConfigurations):
            mce.SetCurrentConfiguration(k)
            cell=row.GetOperandCell(k)
            nominal=s.SystemData.Fields.GetField(3).Y
            def chief(angle):
                fixed(cell,angle)
                ray=native_rays(s,a,IMAGE,[(2,1.,0.,0.)])[0]
                return ray['y'] if ray['errorcode']==ray['vignettecode']==0 else float('nan')
            nominal_y=chief(nominal)
            found=None
            endpoint=nominal
            for fraction in (1.02,1.04,1.06,1.08,1.10,1.12,1.15):
                endpoint=nominal*fraction
                height=chief(endpoint)
                if math.isfinite(height) and (height-radius)*(nominal_y-radius)<=0:
                    found=brentq(lambda angle:chief(angle)-radius,nominal,endpoint,xtol=1e-7)
                    break
            item=dict(config=k,nominal_corner_deg=nominal,nominal_green_chief_height_mm=nominal_y,
                      required_green_chief_height_mm=radius,equivalent_square_side_mm=math.sqrt(2)*nominal_y,
                      required_input_angle_deg=found,extended_pupil_samples=0,extended_ray_failures='',beyond_common_clearance='')
            if found is not None:
                fixed(cell,found)
                req=[(w,1.,px,py) for w in (1,2,3) for px,py in azimuth_pupil()]
                rays=native_rays(s,a,IMAGE,req)
                violations=0
                for surface in (1,2,3,4,5,7,8,9,10,11):
                    diameter=s.LDE.GetSurfaceAt(surface).SemiDiameter
                    hits=native_rays(s,a,surface,req)
                    violations+=sum(r['errorcode']==0 and math.hypot(r['x'],r['y'])>diameter+1e-5 for r in hits)
                item.update(extended_pupil_samples=len(rays),
                            extended_ray_failures=sum(r['errorcode']!=0 or r['vignettecode']!=0 for r in rays),
                            beyond_common_clearance=violations)
            fixed(cell,nominal)
            result.append(item)
            print(item,flush=True)
        csv_write(args.out,result)

if __name__=='__main__':
    main()

