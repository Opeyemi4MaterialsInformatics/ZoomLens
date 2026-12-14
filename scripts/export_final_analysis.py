"""Export native OpticStudio data and derived plots for a named six-element design."""
import argparse
import math
from pathlib import Path
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from export_analysis import analyze,csv_write
from make_summary_tables import native_text,read_csv
from phase2_build import DATA
from zos_connect import ROOT,connect

NAMES=['wide','mid','tele']
LABELS=['Center','Edge','Corner']
COLORS=['#225e9c','#0f7961','#a43f42']

def save(fig,folder,name):
    fig.savefig(folder/f'{name}.pdf',bbox_inches='tight')
    fig.savefig(folder/f'{name}.png',bbox_inches='tight',dpi=180)
    plt.close(fig)

def parse_numeric(txt,n,percent=False):
    expression=r'\s*'+r'\s+'.join([r'([-+.\dEe]+)']*n)+(r'\s*%\s*' if percent else r'\s*')
    return [tuple(map(float,m.groups())) for line in txt.splitlines() if (m:=re.fullmatch(expression,line))]

def render(raw,out,figures,prefix,sweep=None):
    first=read_csv(raw/'first_order_results.csv')
    spot_samples=raw/'spot_intercepts.csv'
    rays=read_csv(spot_samples if spot_samples.exists() else raw/'ray_checks.csv')
    spot,mtf,field,first_out,chrom=[],[],[],[],[]
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
    sp,sa=plt.subplots(3,3,figsize=(7.4,6.8),layout='constrained')
    mt,ma=plt.subplots(1,3,figsize=(8.5,2.8),layout='constrained',sharex=True,sharey=True)
    fc,fa=plt.subplots(1,2,figsize=(7.5,3),layout='constrained')
    lc,la=plt.subplots(1,3,figsize=(8.2,2.8),layout='constrained',sharey=True)
    for i,name in enumerate(NAMES):
        config=first[i]['config']
        layout=raw/f'layout_{name}.png'
        if layout.is_file():
            fig,ax=plt.subplots(figsize=(8,3))
            ax.imshow(plt.imread(layout))
            ax.axis('off')
            save(fig,figures,f'{prefix}layout_{name}')

        spot_path=raw/f'{name}_StandardSpot.txt'
        rms=[]
        if spot_path.is_file():
            txt=native_text(spot_path)
            rms=[float(x) for x in re.findall(r'RMS Spot Radius\s*:\s*([-+\d.Ee]+)',txt)]
            geo=[float(x) for x in re.findall(r'Max Spot Radius\s*:\s*([-+\d.Ee]+)',txt)]
            chief=[tuple(map(float,x)) for x in re.findall(r'Image coordinate\s*:\s*([-+\d.Ee]+)\s+([-+\d.Ee]+)',txt)]
            for j,(r,g,(x,y)) in enumerate(zip(rms,geo,chief,strict=True)):
                spot.append(dict(config=config,field=LABELS[j],rms_um=r,geometric_um=g,image_x_mm=x,image_y_mm=y))
        for j,label in enumerate(LABELS,1):
            ax=sa[i,j-1]
            data=[r for r in rays if r['config']==config and int(r['field'])==j
                  and r['errorcode']==r['vignettecode']=='0']
            if data:
                x,y,w=np.array([[float(r[k]) for k in ('x','y','wave_um')] for r in data]).T
                for wavelength,color in zip([.4861,.5876,.6563],['#2866b0','#2b8b4b','#bb334b']):
                    select=np.isclose(w,wavelength)
                    ax.scatter((x[select]-x.mean())*1000,(y[select]-y.mean())*1000,c=color,s=5,alpha=.7)
            ax.set_title(f'{config} / {label}')
            ax.set_aspect('equal',adjustable='datalim')
            ax.grid(alpha=.18)
    for key in range(3):
        sa[2,key].set_xlabel('X offset (Âµm)')
        sa[key,0].set_ylabel('Y offset (Âµm)')
    for i,name in enumerate(NAMES):
        config=first[i]['config']
        fft_files=[raw/f'{name}_FftMtf_2048.txt',raw/f'{name}_FftMtf_1024.txt',raw/f'{name}_FftMtf.txt']
        mfile=next((file for file in fft_files if file.is_file()),fft_files[-1])
        selected=''
        if mfile.exists():
            txt=native_text(mfile)
            usable='sampling too low' not in txt.lower() and 'cannot compute' not in txt.lower()
            for j,section in enumerate(re.split(r'(?m)^Field:\s*',txt)[1:]):
                parsed=np.array(parse_numeric(section,3))
                if parsed.size==0 or j>=3:
                    continue
                frequency,tan,sag=parsed.T
                ma[i].plot(frequency,tan,c=COLORS[j],label=LABELS[j])
                ma[i].plot(frequency,sag,c=COLORS[j],ls='--')
                if j==0 and usable and frequency.min()<=10<=frequency.max():
                    selected=float(np.interp(10,frequency,tan))
                for f,t,s in parsed:
                    mtf.append(dict(config=config,field=LABELS[j],frequency_lp_mm=f,tangential=t,sagittal=s,
                                    sampling_warning=not usable))
            if not usable:
                ma[i].text(.42,.9,'Sampling warning',transform=ma[i].transAxes,fontsize=7)
        ma[i].set(title=config,xlabel='Frequency (lp/mm)',xlim=(0,50),ylim=(0,1))
        ma[i].grid(alpha=.18)

        maximum=''
        ffile=raw/f'{name}_FieldCurvatureAndDistortion.txt'
        if ffile.exists():
            txt=native_text(ffile)
            match=re.search(r'Maximum distortion\s*=\s*([-+\d.Ee]+)',txt)
            maximum=float(match[1]) if match else ''
            sections=re.split(r'Data for wavelength\s*:\s*([\d.]+)[^\n]*\n',txt)
            for wave, section in zip(sections[1::2],sections[2::2],strict=True):
                parsed=np.array(parse_numeric(section,6,True))
                if not parsed.size:
                    continue
                angle,tan,sag,real,reference,dist=parsed.T
                if np.isclose(float(wave),.5876):
                    fa[0].plot(angle,tan,c=COLORS[i],label=config)
                    fa[0].plot(angle,sag,c=COLORS[i],ls='--')
                    fa[1].plot(angle,dist,c=COLORS[i],label=config)
                for a,t,s,r,h,d in parsed:
                    field.append(dict(config=config,wavelength_um=float(wave),field_deg=a,
                                      tangential_shift_mm=t,sagittal_shift_mm=s,
                                      actual_image_height_mm=r,ideal_height_mm=h,distortion_percent=d))
        lfile=raw/f'{name}_LongitudinalAberration.txt'
        chrom_spread=''
        if lfile.exists():
            parsed=np.array(parse_numeric(native_text(lfile),4))
            if len(parsed):
                for col,color in zip(range(1,4),COLORS):
                    la[i].plot(parsed[:,col],parsed[:,0],c=color,label=['Blue','Green','Red'][col-1])
                chrom_spread=abs(parsed[0,1]-parsed[0,3])
                for p,b,g,r in parsed:
                    chrom.append(dict(config=config,pupil=p,blue_focus_mm=b,green_focus_mm=g,red_focus_mm=r))
        la[i].set(title=config,xlabel='Longitudinal focus shift (mm)')
        la[i].grid(alpha=.18)

        rx=raw/f'{name}_PrescriptionDataSettings.txt'
        bfl=''
        if rx.exists():
            match=re.search(r'^Back Focal Length\s*:\s*([-+\d.Ee]+)',native_text(rx),re.M)
            if match:
                bfl=float(match[1])
        rms=[next((r['rms_um'] for r in spot if r['config']==config and r['field']==label),'') for label in LABELS]
        first_out.append(dict(first[i],back_focal_length_mm=bfl,center_rms_um=rms[0],edge_rms_um=rms[1],
                              corner_rms_um=rms[2],center_mtf_10_lp_mm=selected,max_distortion_percent=maximum,
                              blue_red_axial_spread_mm=chrom_spread))

    ma[0].set_ylabel('Modulation')
    ma[2].legend(frameon=False,fontsize=7)
    fa[0].set(xlabel='Radial field (Â°)',ylabel='Focal shift (mm)')
    fa[1].set(xlabel='Radial field (Â°)',ylabel='Distortion (%)')
    fa[1].legend(frameon=False)
    la[0].set_ylabel('Normalized pupil radius')
    la[2].legend(frameon=False,fontsize=7)
    for axis in fa:
        axis.grid(alpha=.18)
    for fig,name in [(sp,'spots'),(mt,'mtf'),(fc,'distortion'),(lc,'longitudinal_color')]:
        save(fig,figures,f'{prefix}{name}')
    for name,rows in [('first_order',first_out),('spots',spot),('mtf',mtf),('distortion',field),('longitudinal_color',chrom)]:
        csv_write(out/f'{prefix}{name}.csv',rows)
    if sweep and sweep.exists():
        motion=read_csv(sweep)
        csv_write(out/f'{prefix}zoom_motion.csv',motion)
        zf,za=plt.subplots(1,2,figsize=(8,3),layout='constrained')
        x=[float(r['efl_mm']) for r in motion]
        za[0].plot(x,[float(r['z_g2_mm']) for r in motion],'o-',c=COLORS[0],label='Variator')
        za[0].plot(x,[float(r['z_g3_mm']) for r in motion],'s-',c=COLORS[1],label='Compensator')
        za[1].plot(x,[float(r['focus_error_mm']) for r in motion],'o-',c=COLORS[0],label='Green paraxial focus')
        if 'real_axial_least_rms_focus_mm' in motion[0]:
            za[1].plot(x,[float(r['real_axial_least_rms_focus_mm'] or 'nan') for r in motion],
                       's--',c=COLORS[1],label='Green real-ray least-RMS focus')
        za[1].legend(frameon=False,fontsize=7)
        failing=[(float(r['efl_mm']),float(r['focus_error_mm'])) for r in motion if int(r['ray_failures'])]
        if failing:
            xx,yy=zip(*failing)
            za[1].scatter(xx,yy,marker='x',c=COLORS[2],label='Ray failure')
            za[1].legend(frameon=False,fontsize=7)
        za[0].set_ylabel('Front vertex (mm)')
        za[1].set_ylabel('Native green focus error (mm)')
        za[0].legend(frameon=False,fontsize=7)
        za[1].axhline(0.,c='.5',lw=.8)
        for ax in za:
            ax.set_xlabel('Native EFL (mm)')
            ax.grid(alpha=.18)
        save(zf,figures,f'{prefix}zoom_motion')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('--destination',type=Path,default=DATA/'candidate')
    p.add_argument('--fft-sampling',type=int,choices=[512,1024,2048],default=512)
    p.add_argument('--existing',action='store_true')
    p.add_argument('--sweep',type=Path)
    p.add_argument('--final',action='store_true')
    args=p.parse_args()
    if args.final and args.design.name!='Zoom_Final.zos':
        p.error('Final exports require the accepted Zoom_Final.zos')
    out=args.destination.resolve()
    out.mkdir(exist_ok=True,parents=True)
    if not args.existing:
        with connect(args.design) as (system,api):
            n=system.MCE.NumberOfConfigurations
            analyze(system,api,out,True,args.fft_sampling,[1,(n+1)//2,n])
    render(out,ROOT/'data' if args.final else out,ROOT/'figures' if args.final else out,
           'final_' if args.final else 'phase2_',args.sweep)

if __name__=='__main__':
    main()




