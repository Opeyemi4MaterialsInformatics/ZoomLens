"""Build tables and figures from the native export directory."""
import argparse
import csv
from pathlib import Path
import re
import shutil
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from export_analysis import csv_write
from zos_connect import ROOT

NAMES = ['wide','mid','tele']
COLORS = ['#235487','#31806a','#9e4b41']
LABELS = ['Center','Edge','Corner']

def read_csv(path):
    with path.open(newline='',encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))

def native_text(path):
    blob = path.read_bytes()
    return blob.decode('utf-16') if blob[:2] in [b'\xff\xfe',b'\xfe\xff'] else blob.decode('cp1252')

def save(fig,name):
    for ext in ['pdf','png']:
        path = ROOT/'figures'/f'{name}.{ext}'
        fig.savefig(path,dpi=180,bbox_inches='tight')
        if ext=='pdf':
            shutil.copy2(path,ROOT/'latex'/'figures'/path.name)
    plt.close(fig)

def table(name, lines):
    (ROOT/'latex'/'tables'/f'{name}.tex').write_text('\n'.join(' & '.join(map(str,row))+r' \\' for row in lines)+'\n'+r'\bottomrule'+'\n',encoding='ascii')

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('native',type=Path)
    args = ap.parse_args()
    native = args.native
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
    first = read_csv(native/'first_order_results.csv')
    prescription = read_csv(native/'prescription.csv')
    rays = read_csv(native/'ray_checks.csv')
    spot,mtf,field = [],[],[]
    updates = []
    spotfig, sa = plt.subplots(3,3,figsize=(7.6,6.2),layout='constrained')
    mtffig, ma = plt.subplots(1,3,figsize=(8,2.7),sharex=True,sharey=True,layout='constrained')
    fieldfig, fa = plt.subplots(1,2,figsize=(7.6,2.7),layout='constrained')
    chromfig, ca = plt.subplots(1,2,figsize=(7.6,2.7),layout='constrained')
    for i,stem in enumerate(NAMES):
        data = first[i]
        name = data['config']
        for prefix,directory in [('',native),('paraxial_',ROOT/'data'/'paraxial')]:
            layout = directory/f'layout_{stem}.png'
            if layout.exists():
                image = plt.imread(layout)
                fig,ax = plt.subplots(figsize=(8,3.1))
                ax.imshow(image)
                ax.axis('off')
                save(fig,f'{prefix}layout_{stem}')
        txt = native_text(native/f'{stem}_StandardSpot.txt')
        rms = re.findall(r'RMS Spot Radius\s*:\s*([-+\d.Ee]+)',txt)
        geo = re.findall(r'Max Spot Radius\s*:\s*([-+\d.Ee]+)',txt)
        if len(rms)!=3 or len(geo)!=3:
            raise RuntimeError(f'Expected three native spot fields in {stem}')
        for j,(r,g) in enumerate(zip(rms,geo)):
            ax = sa[i,j]
            valid = [ray for ray in rays if ray['config']==name and int(ray['field'])==j+1
                     and ray['errorcode']=='0' and ray['vignettecode']=='0']
            spot.append(dict(config=name,field=LABELS[j],rms_um=float(r),geometric_radius_um=float(g),
                             sampled_valid_rays=len(valid)))
            if valid:
                x = np.array([float(row['x']) for row in valid])
                y = np.array([float(row['y']) for row in valid])
                wave = np.array([float(row['wave_um']) for row in valid])
                for w,color in zip([.4861,.5876,.6563],['#2463a9','#168044','#b72434']):
                    sel = np.isclose(wave,w)
                    ax.scatter(1000*(x[sel]-x.mean()),1000*(y[sel]-y.mean()),s=10,c=color)
            ax.set_title(f'{name} / {LABELS[j]}')
            ax.set_aspect('equal',adjustable='datalim')
            ax.set_xlabel('X offset (Âµm)')
            if j==0:
                ax.set_ylabel('Y offset (Âµm)')
            ax.grid(alpha=.18)
        exports = [(native/f'{stem}_FftMtf_2048.txt',2048),
                   (native/f'{stem}_FftMtf_1024.txt',1024),(native/f'{stem}_FftMtf.txt',512)]
        fft_file,sampling = next((path,samples) for path,samples in exports if path.exists())
        txt = native_text(fft_file)
        usable = 'sampling too low' not in txt.lower() and 'cannot compute' not in txt.lower()
        selected = ''
        for j,section in enumerate(re.split(r'(?m)^Field:\s*',txt)[1:]):
            numeric = np.array([tuple(map(float,match.groups())) for line in section.splitlines()
                                if (match:=re.fullmatch(r'\s*([-+.\dEe]+)\s+([-+.\dEe]+)\s+([-+.\dEe]+)\s*',line))])
            if numeric.size==0:
                continue
            f,t,s = numeric.T
            ma[i].plot(f,t,c=COLORS[j],label=LABELS[j])
            ma[i].plot(f,s,c=COLORS[j],ls='--')
            if j==0 and usable and f[0]<=10<=f[-1]:
                selected = float(np.interp(10,f,t))
            mtf.extend(dict(config=name,field=LABELS[j],frequency_cyc_mm=ff,tangential=tt,sagittal=ss,
                            pupil_sampling=sampling,native_sampling_warning=not usable) for ff,tt,ss in numeric)
        ma[i].set(title=name,xlabel='Spatial frequency (cycles/mm)',xlim=(0,50),ylim=(0,1.02))
        ma[i].grid(alpha=.18)
        if not usable:
            ma[i].text(.48,.88,'Sampling warning',transform=ma[i].transAxes,fontsize=8)
        txt = native_text(native/f'{stem}_FieldCurvatureAndDistortion.txt')
        dist_max = re.search(r'Maximum distortion\s*=\s*([-+\d.Ee]+)',txt)
        dist_max = float(dist_max[1]) if dist_max else ''
        numeric = np.array([tuple(map(float,m.groups())) for line in txt.splitlines()
                            if (m:=re.fullmatch(r'\s*' + r'\s+'.join([r'([-+.\dEe]+)']*6)+r'\s*%\s*',line))])
        if numeric.size:
            angle,tan,sag,real,reference,dist = numeric.T
            fa[0].plot(angle,tan,c=COLORS[i],label=name)
            fa[0].plot(angle,sag,c=COLORS[i],ls='--')
            fa[1].plot(angle,dist,c=COLORS[i],label=name)
            field.extend(dict(config=name,field_deg=a,tangential_shift_mm=t,sagittal_shift_mm=s,
                              actual_height_mm=r,reference_height_mm=h,distortion_percent=d)
                         for a,t,s,r,h,d in numeric)
        rx = native_text(native/f'{stem}_PrescriptionDataSettings.txt')
        bfl = re.search(r'^Back Focal Length\s*:\s*([-+\d.Ee]+)',rx,re.M)
        epd = re.search(r'^Entrance Pupil Diameter\s*:\s*([-+\d.Ee]+)',rx,re.M)
        updated = dict(data,back_focal_length_mm=float(bfl[1]) if bfl else '',
                       entrance_pupil_diameter_mm=float(epd[1]) if epd else '',
                       maximum_distortion_percent=dist_max,center_rms_um=float(rms[0]),
                       edge_rms_um=float(rms[1]),corner_rms_um=float(rms[2]),center_mtf_10_cyc_mm=selected,
                       valid_rgb_sample_rays=sum(row['errorcode']=='0' and row['vignettecode']=='0'
                                                 for row in rays if row['config']==name))
        updates.append(updated)
        # Lateral color measured from batch-traced chief rays.
        for wave,color in zip([.4861,.6563],['#2463a9','#b72434']):
            delta = []
            for j in range(1,4):
                chief = {round(float(r['wave_um']),4):float(r['y']) for r in rays if r['config']==name
                         and int(r['field'])==j and float(r['px'])==float(r['py'])==0. and r['errorcode']=='0'}
                if wave in chief and .5876 in chief:
                    delta.append(1000*(chief[wave]-chief[.5876]))
                else:
                    delta.append(float('nan'))
            ca[1].plot(LABELS,delta,marker=['o','s','^'][i],c=color,ls=['-','--',':'][i],
                       label=f'{name} / {wave:.4f} Âµm')
    ma[0].set_ylabel('Modulation')
    ma[-1].legend(frameon=False,fontsize=7)
    fa[0].set(xlabel='Radial field (Â°)',ylabel='Focal shift (mm)')
    fa[1].set(xlabel='Radial field (Â°)',ylabel='F-tan(Î¸) distortion (%)')
    fa[1].legend(frameon=False)
    for ax in fa:
        ax.grid(alpha=.18)
    ca[1].set_ylabel('Chief-ray offset from green (Âµm)')
    ca[1].legend(frameon=False,fontsize=6,ncol=2)
    # Independent paraxial derivation uses the prescription verified by ZOS-API.
    from model import first_order,index,WAVES
    for i,(name,color) in enumerate(zip(['Wide','Mid','Tele'],COLORS)):
        rows = [r for r in prescription if r['config']==name]
        c = 1/np.array([float(r['radius_mm']) for r in rows])
        gap = [float(rows[j]['thickness_mm']) for j in (1,3,5)]
        back = float(rows[-1]['thickness_mm'])
        values = [first_order(c,gap,index(w))[1]-back for w in WAVES]
        ca[0].plot(WAVES,values,'o-',c=color,label=name)
    ca[0].axhline(0,c='.5',lw=.7)
    ca[0].set(xlabel='Wavelength (Âµm)',ylabel='Paraxial focus âˆ’ detector (mm)')
    ca[0].legend(frameon=False)
    save(spotfig,'spots')
    save(mtffig,'mtf')
    save(fieldfig,'distortion')
    save(chromfig,'chromatic')
    csv_write(ROOT/'data'/'first_order_results.csv',updates)
    csv_write(ROOT/'data'/'spot_results.csv',spot)
    csv_write(ROOT/'data'/'mtf_results.csv',mtf)
    csv_write(ROOT/'data'/'field_curvature_distortion.csv',field)
    tab = lambda val,n: f'{float(val):.{n}f}' if val!='' else '--'
    table('first_order',[[r['config'],r['target_efl_mm'],tab(r['efl_mm'],3),tab(r['efl_error_mm'],3),
                         tab(r['working_f_number'],2),tab(r['last_vertex_to_detector_mm'],5),
                         tab(r['detector_z_mm'],5)] for r in updates])
    table('quality',[[r['config'],tab(r['center_rms_um'],1),tab(r['edge_rms_um'],1),
                      tab(r['corner_rms_um'],1),tab(r['maximum_distortion_percent'],2),
                      tab(r['center_mtf_10_cyc_mm'],3),r['valid_rgb_sample_rays']] for r in updates])
    table('prescription',[[i+1,tab(r['radius_mm'],2),*[tab(next(s for s in prescription if s['config']==n and
        s['surface']==r['surface'])['thickness_mm'],3) for n in ('Wide','Mid','Tele')],r['glass'] or '--',
        tab(r['semidiameter_mm'],2)] for i,r in enumerate(prescription[:8])])

if __name__=='__main__':
    main()




