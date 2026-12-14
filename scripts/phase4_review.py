"""Produce the Phase 4 focus summary, comparison and before/after figure."""
import argparse
import math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from export_analysis import csv_write
from phase3_zoom_validation import read
from phase4_motion import DATA, ACTIVE
from zos_connect import ROOT

REFERENCE=ROOT/'data'/'phase3'/'Reserve08'/'resized'/'checkpoint_summary.csv'

def main():
    p=argparse.ArgumentParser()
    p.add_argument('table',type=Path)
    p.add_argument('--label',default='Phase 4 checkpoint')
    args=p.parse_args()
    before,after=read(REFERENCE),read(args.table)
    results=[]
    for a,b in zip(before,after,strict=True):
        k=int(b['config'])
        assert k==int(a['config'])
        assert abs(float(b['detector_mm'])-190.63285)<1e-7
        assert abs(float(a['corner_deg'])-float(b['corner_deg']))<1e-7
        results.append(dict(**b,absolute_focus_error_mm=abs(float(b['focus_error_mm'])),
                            change_from_phase3_mm=float(b['focus_error_mm'])-float(a['focus_error_mm']),
                            motion_active=k in ACTIVE))
    worst=max(results,key=lambda row:row['absolute_focus_error_mm'])['config']
    for row in results:
        row['worst_residual']=row['config']==worst
    csv_write(DATA/'phase4_focus_summary.csv',results)
    def metrics(rows):
        n=lambda name:[float(r[name]) for r in rows]
        f=n('actual_efl_mm')
        z=n('focus_error_mm')
        return {
            'Worst absolute focus error (mm)':max(map(abs,z)),
            'Configurations within 2 mm':sum(abs(x)<2 for x in z),
            'Wide EFL (mm)':f[0],'Middle EFL (mm)':f[5],'Tele EFL (mm)':f[-1],
            'Passing sampled rays':sum(map(int,n('passed'))),
            'Failed sampled rays':sum(map(int,n('failed'))),
            'Minimum modeled clearance (mm)':min(n('minimum_clearance_mm')),
            'Radial aperture reserve (mm)':min(n('minimum_ray_to_clear_aperture_mm')),
        }
    m1,m2=metrics(before),metrics(after)
    csv_write(DATA/'phase3_vs_phase4.csv',[dict(metric=key,phase3=m1[key],phase4=m2[key]) for key in m1])
    fig,axes=plt.subplots(1,2,figsize=(9.5,3.65),layout='constrained')
    for r,label,color in [(before,'Phase 3','#68788c'),(after,args.label,'#19725e')]:
        f=[float(row['actual_efl_mm']) for row in r]
        axes[0].plot(f,[float(row['focus_error_mm']) for row in r],'-o',ms=4,label=label,color=color)
    axes[0].axhline(0,color='.3',lw=.75)
    for y in (-2,2):
        axes[0].axhline(y,color='#a05240',lw=.9,ls='--')
    axes[0].set_ylabel('Green best focus − detector (mm)')
    axes[1].plot(f,[float(r['z_g2_mm']) for r in after],'-o',ms=4,label='G2 variator',color='#246391')
    axes[1].plot(f,[float(r['z_g3_mm']) for r in after],'-s',ms=4,label='G3 compensator',color='#19725e')
    axes[1].set_ylabel('Group front vertex (mm)')
    for axis in axes:
        axis.set_xlabel('Measured effective focal length (mm)')
        axis.spines[['top','right']].set_visible(False)
        axis.grid(alpha=.18)
        axis.legend(frameon=False,fontsize=8)
    for ext in ('pdf','png'):
        fig.savefig(DATA/f'focus_phase3_vs_phase4.{ext}',dpi=190)
    plt.close(fig)
    print(m2,flush=True)

if __name__=='__main__':
    main()

