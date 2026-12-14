"""Solve intermediate gaps against native EFFL and native focus and trace each point."""
import argparse
import math
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from export_analysis import csv_write, native_rays
from model import FIELDS, TARGETS
from phase2_build import AIR, DATA, DETECTOR, IMAGE, fixed, gap_rows, save_new
from phase2_optimize import azimuth_pupil, props, value
from zos_connect import ROOT, connect

def sweep(system,api,out,fraction,save_name=None):
    rows=gap_rows(system,api)
    starting=props(system,api)
    select=2
    for k in range(1,4):
        system.MCE.SetCurrentConfiguration(k)
        for j,row in zip(AIR,rows):
            fixed(row.GetOperandCell(k),system.LDE.GetSurfaceAt(j).Thickness)
    rgb=system.SystemData.Wavelengths.NumberOfWavelengths==3
    green=2 if rgb else 1
    wcount=3 if rgb else 1
    pupil=azimuth_pupil()
    fields=system.SystemData.Fields
    anchor_values={t:(i,r) for i,(t,r) in enumerate(zip(TARGETS,starting),1)}
    anchor_gaps=np.array([s['gaps'][:2] for s in starting])
    focus_target=[r['focus'] for r in starting]
    records,rays_out,settings=[],[],[]
    last_solution=None
    for target in np.linspace(50.,150.,11):
        angles=np.rad2deg(np.arctan(np.asarray([0,17.5,math.hypot(17.5,17.5)])/target))*fraction
        if target in anchor_values:
            i,record=anchor_values[target]
            if i==2:
                for row,s in zip(rows,anchor_split):
                    fixed(row.GetOperandCell(2),s)
                system.MCE.SetCurrentConfiguration(2)
            system.MCE.SetCurrentConfiguration(i)
            angles=np.array([0.,FIELDS[i-1,1]*fraction,FIELDS[i-1,2]*fraction])
            branch_success=True
        else:
            if last_solution is None:
                system.MCE.SetCurrentConfiguration(select)
                anchor_split=[float(system.LDE.GetSurfaceAt(j).Thickness) for j in AIR]
            i=select
            system.MCE.SetCurrentConfiguration(i)
            span = sum(starting[1]['gaps'])
            def evaluate(pair):
                a,b=pair
                c=span-a-b
                for row,v in zip(rows,(a,b/2,b/2,c)):
                    fixed(row.GetOperandCell(i),v)
                return value(system,api,'EFFL',green),value(system,api,'LONA',green,0,0.)
            def residual(pair):
                efl,focus=evaluate(pair)
                return [efl-target,focus-np.interp(target,TARGETS,focus_target),
                        min(span-sum(pair)-.8,0.)*3]
            guess=[np.interp(target,TARGETS,anchor_gaps[:,j]) for j in (0,1)]
            fits=[least_squares(residual,guess,bounds=([.8,1.2],[span-1.,span-1.]),
                                diff_step=1e-4,max_nfev=45)]
            if last_solution is not None and np.linalg.norm(fits[0].fun)>.015:
                fits.append(least_squares(residual,last_solution,bounds=([.8,1.2],[span-1.,span-1.]),
                                          diff_step=1e-4,max_nfev=45))
            fit=min(fits,key=lambda f:np.linalg.norm(f.fun))
            last_solution=fit.x
            evaluate(fit.x)
            branch_success=np.linalg.norm(fit.fun)<.03
        for j in (1,2):
            # YFIE MCE controls the assigned fields, including the working configuration.
            for p in range(1,system.MCE.NumberOfOperands+1):
                row=system.MCE.GetOperandAt(p)
                if row.Type==api.Editors.MCE.MultiConfigOperandType.YFIE and row.Param1==j:
                    fixed(row.GetOperandCell(i),angles[j])
        system.MCE.SetCurrentConfiguration(i)
        settings.append(([float(system.LDE.GetSurfaceAt(j).Thickness) for j in AIR],angles.copy()))
        record=props(system,api)[i-1]
        system.MCE.SetCurrentConfiguration(i)
        requests=[(w,float(a/angles[-1]),px,py) for w in range(1,wcount+1) for a in angles for px,py in pupil]
        results=native_rays(system,api,IMAGE,requests)
        failures=sum(bool(h['errorcode'] or h['vignettecode']) for h in results)
        axial=[r for (w,hy,px,py),r in zip(requests,results)
               if w==green and hy==0. and r['errorcode']==r['vignettecode']==0 and r['n']>0.]
        slope=np.asarray([[r['l']/r['n'],r['m']/r['n']] for r in axial])
        intercept=np.asarray([[r['x'],r['y']] for r in axial])
        real_focus=-float(np.sum(slope*intercept))/float(np.sum(slope*slope)) if np.sum(slope*slope)>0 else ''
        row=dict(target_efl_mm=target,efl_mm=record['efl'],efl_error_mm=record['efl']-target,
                 z_g2_mm=record['z2'],z_g3_mm=record['z3'],fixed_detector_mm=record['detector'],
                 focus_error_mm=record['focus'],real_axial_least_rms_focus_mm=real_focus,minimum_air_gap_mm=min(record['gaps']),
                 minimum_air_segment_mm=record['min_segment'],
                 minimum_spherical_edge_spacing_mm=record['min_clearance'],
                 edge_spacing_finite=record['clearance_finite'],corner_field_deg=angles[2],
                 rays_traced=len(results),ray_failures=failures,native_root_converged=branch_success,
                 anchor=target in anchor_values)
        records.append(row)
        print(row,flush=True)
        for (wave,hy,px,py),hit in zip(requests,results,strict=True):
            rays_out.append(dict(target_efl_mm=target,wave=wave,field_deg=hy*angles[-1],px=px,py=py,**hit))
    csv_write(out,records)
    csv_write(out.with_name(out.stem+'_rays.csv'),rays_out)
    if save_name:
        while system.MCE.NumberOfConfigurations<len(settings):
            if not system.MCE.AddConfiguration(False):
                raise RuntimeError('Could not add a real zoom configuration')
        field_rows=[system.MCE.GetOperandAt(j) for j in range(1,system.MCE.NumberOfOperands+1)
                    if system.MCE.GetOperandAt(j).Type==api.Editors.MCE.MultiConfigOperandType.YFIE]
        for k,(gaps,angles) in enumerate(settings,1):
            for row,gap in zip(rows,gaps):
                fixed(row.GetOperandCell(k),gap)
            for row in field_rows:
                fixed(row.GetOperandCell(k),angles[row.Param1])
        save_new(system,save_name)

def audit_native_configurations(system,api,out):
    """Audit saved eleven-position models without modifying their configuration data."""
    from phase2_optimize import zoom_targets
    geometry=props(system,api)
    pupil=azimuth_pupil()
    wcount=system.SystemData.Wavelengths.NumberOfWavelengths
    green=2 if wcount==3 else 1
    rows,all_rays=[],[]
    for k,(target,g) in enumerate(zip(zoom_targets(system),geometry),1):
        system.MCE.SetCurrentConfiguration(k)
        fields=system.SystemData.Fields
        angles=[fields.GetField(i).Y for i in range(1,4)]
        req=[(w,theta/angles[-1],px,py) for w in range(1,wcount+1) for theta in angles for px,py in pupil]
        hits=native_rays(system,api,IMAGE,req)
        axial=[r for (w,hy,px,py),r in zip(req,hits)
               if w==green and hy==0. and r['errorcode']==r['vignettecode']==0 and r['n']>0.]
        slope=np.array([[r['l']/r['n'],r['m']/r['n']] for r in axial])
        offsets=np.array([[r['x'],r['y']] for r in axial])
        defocus=-np.sum(slope*offsets)/np.sum(slope*slope) if np.sum(slope*slope)>0 else ''
        fails=sum(r['errorcode']!=0 or r['vignettecode']!=0 for r in hits)
        item=dict(target_efl_mm=target,efl_mm=g['efl'],efl_error_mm=g['efl']-target,z_g2_mm=g['z2'],z_g3_mm=g['z3'],
                  fixed_detector_mm=g['detector'],focus_error_mm=g['focus'],real_axial_least_rms_focus_mm=defocus,
                  minimum_air_gap_mm=min(g['gaps']),minimum_air_segment_mm=g['min_segment'],
                  minimum_spherical_edge_spacing_mm=g['min_clearance'],edge_spacing_finite=g['clearance_finite'],
                  corner_field_deg=angles[2],rays_traced=len(hits),ray_failures=fails,anchor=k in (1,6,11))
        print(item,flush=True)
        rows.append(item)
        for (wave,hy,px,py),r in zip(req,hits,strict=True):
            all_rays.append(dict(target_efl_mm=target,wave=wave,field_deg=hy*angles[-1],px=px,py=py,**r))
    csv_write(out,rows)
    csv_write(out.with_name(out.stem+'_rays.csv'),all_rays)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('--fraction',type=float,default=1.)
    p.add_argument('--out',type=Path,default=DATA/'zoom_motion_trial.csv')
    p.add_argument('--save-name')
    args=p.parse_args()
    with connect(args.design) as (system,api):
        if system.MCE.NumberOfConfigurations==11:
            audit_native_configurations(system,api,args.out)
        else:
            sweep(system,api,args.out,args.fraction,args.save_name)

if __name__=='__main__':
    main()




