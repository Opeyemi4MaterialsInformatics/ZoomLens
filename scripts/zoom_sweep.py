"""Calculate and plot zoom motion from the native prescription exports."""
from model import BACK, GLASS, TARGETS, first_order, gaps_from_parameters, index
from make_summary_tables import read_csv, save, csv_write, COLORS, plt
from scipy.interpolate import PchipInterpolator
from scipy.optimize import root
from zos_connect import ROOT
import numpy as np

def main():
    data = ROOT/'data'
    prescription = read_csv(data/'rgb_candidate'/'prescription.csv')
    first = read_csv(data/'rgb_candidate'/'first_order_results.csv')
    settings = []
    rows = []
    for target,record in zip(TARGETS,first):
        lens = [r for r in prescription if r['config']==record['config']]
        radii = 1/np.array([float(r['radius_mm']) for r in lens])
        gaps = np.array([float(lens[s]['thickness_mm']) for s in (1,3,5)])
        settings.append(gaps[:2])
        efl,bfl = first_order(radii,gaps,index(.5876))
        rows.append(dict(source='native_anchor',target_mm=target,efl_mm=float(record['efl_mm']),
                         variator_z_mm=float(lens[2]['z_mm']),compensator_z_mm=float(lens[4]['z_mm']),
                         detector_z_mm=float(record['detector_z_mm']),paraxial_defocus_mm=bfl-BACK))
    seed = PchipInterpolator(TARGETS,np.array(settings))
    for target in np.linspace(50,150,11):
        if target in TARGETS:
            continue
        def err(pair):
            return np.array(first_order(radii,gaps_from_parameters(pair)[0],index(.5876)))-[target,BACK]
        candidate = root(err,seed(target))
        if not candidate.success or np.max(np.abs(err(candidate.x)))>1e-5:
            continue
        gaps = gaps_from_parameters(candidate.x)[0]
        if min(gaps)<2.5:
            continue
        d12,d23,_ = gaps
        rows.append(dict(source='calculated_paraxial_trial',target_mm=target,efl_mm=target,
                         variator_z_mm=GLASS[0]+d12,compensator_z_mm=sum(GLASS[:2])+d12+d23,
                         detector_z_mm=float(first[0]['detector_z_mm']),paraxial_defocus_mm=err(candidate.x)[1]))
    rows.sort(key=lambda r:r['target_mm'])
    csv_write(data/'zoom_motion.csv',rows)
    fig,axes = plt.subplots(1,2,figsize=(7.7,2.8),layout='constrained')
    for source,label,marker in [('native_anchor','OpticStudio configuration','o'),
                                ('calculated_paraxial_trial','Paraxial root trial','x')]:
        vals = [r for r in rows if r['source']==source]
        x = [r['efl_mm'] for r in vals]
        for i,(key,group) in enumerate([('variator_z_mm','Variator'),('compensator_z_mm','Compensator')]):
            axes[0].plot(x,[r[key] for r in vals],marker=marker,ls='',c=COLORS[i],label=f'{group} / {label}')
        axes[1].plot(x,[r['paraxial_defocus_mm'] for r in vals],marker=marker,ls='',label=label)
    axes[0].set_ylabel('Front vertex z (mm)')
    axes[1].set_ylabel('Paraxial focus − detector (mm)')
    axes[1].axhline(0,c='.5',lw=.7)
    for ax in axes:
        ax.set_xlabel('Effective focal length (mm)')
        ax.grid(alpha=.18)
        ax.legend(frameon=False,fontsize=6)
    save(fig,'group_motion')

if __name__=='__main__':
    main()

