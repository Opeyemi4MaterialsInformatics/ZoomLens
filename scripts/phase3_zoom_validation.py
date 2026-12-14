"""Generate phase-three performance and motion tables and plots."""
import argparse
import csv
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import numpy as np
from export_analysis import csv_write
from make_summary_tables import native_text
from phase2_optimize import props,zoom_targets
from phase3_focus_optimizer import DATA,native_focus
from zos_connect import connect

def read(file):
    with file.open(newline='',encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))

def summary(system,api,folder):
    dense=read(folder/'dense.csv')
    results=[]
    with TemporaryDirectory(dir=DATA) as tmp:
        for k,(target,geometry,d) in enumerate(zip(zoom_targets(system),props(system,api),dense,strict=True),1):
            system.MCE.SetCurrentConfiguration(k)
            focus,rms,best=native_focus(system,api)
            a=system.Analyses.New_Analysis(api.Analysis.AnalysisIDM.StandardSpot)
            b=Path(tmp)/f'config_{k}.txt'
            try:
                a.ApplyAndWaitForCompletion()
                a.GetResults().GetTextFile(str(b))
                measured=[float(x) for x in re.findall(r'RMS Spot Radius\s*:\s*([-+\d.Ee]+)',native_text(b))]
            finally:
                a.Close()
            center,edge,corner=(measured+['']*3)[:3]
            results.append(dict(config=k,target_efl_mm=target,actual_efl_mm=geometry['efl'],
                                efl_error_mm=geometry['efl']-target,z_g2_mm=geometry['z2'],z_g3_mm=geometry['z3'],
                                detector_mm=geometry['detector'],best_focus_mm=geometry['detector']+focus,
                                focus_error_mm=focus,paraxial_focus_error_mm=geometry['focus'],
                                green_axial_rms_at_detector_um=rms,green_axial_rms_at_best_focus_um=best,
                                center_rms_um=center,edge_rms_um=edge,corner_rms_um=corner,
                                **{key:d[key] for key in ('corner_deg','corner_green_chief_height_mm',
                                    'minimum_air_gap_mm','minimum_clearance_mm','minimum_ray_to_clear_aperture_mm',
                                    'surface_ray_aperture_overruns','passed','failed')}))
    csv_write(folder/'checkpoint_summary.csv',results)

def plot(files,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,(zf,zm)=plt.subplots(1,2,figsize=(8.8,3.4),layout='constrained')
    colors=['#657484','#196c5c','#264e9c','#9c4050']
    for i,file in enumerate(files):
        rows=read(file)
        efl=[float(r['actual_efl_mm']) for r in rows]
        zf.plot(efl,[float(r['focus_error_mm']) for r in rows],'o-',ms=4,color=colors[i],label=file.parent.name)
    rows=read(files[-1])
    for j,(key,label) in enumerate([('z_g2_mm','G2 variator'),('z_g3_mm','G3 compensator')]):
        zm.plot(efl,[float(r[key]) for r in rows],'o-',ms=4,color=colors[j+1],label=label)
    zf.axhline(0,c='.3',lw=.8)
    zf.set_ylabel('Real best focus − detector (mm)')
    zm.set_ylabel('Group front vertex (mm)')
    for ax in (zf,zm):
        ax.set_xlabel('Effective focal length (mm)')
        ax.grid(alpha=.22)
        ax.legend(frameon=False,fontsize=8)
    for ext in ('pdf','png'):
        fig.savefig(out/f'phase3_focus_and_motion.{ext}',dpi=180)
    plt.close(fig)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('folder',type=Path)
    p.add_argument('--reference',type=Path)
    args=p.parse_args()
    with connect(args.design) as (s,a):
        summary(s,a,args.folder)
    ordered=([args.reference] if args.reference else [])+[args.folder/'checkpoint_summary.csv']
    plot(ordered,args.folder)

if __name__=='__main__':
    main()

