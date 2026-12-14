"""Bridge a marginal-ray field failure using a temporary pupil continuation."""
import argparse
import math
from phase2_build import DATA,set_fields,set_waves,save_new
from phase2_optimize import build_merit,configure_pickups,dls,is_valid,load,props,record,trace,variables
from zos_connect import ROOT,connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('--prefix',default='Zoom_Phase2_Bridge')
    p.add_argument('--fractions',nargs='+',type=float,required=True)
    p.add_argument('--rgb',action='store_true')
    p.add_argument('--pupil',type=float,default=10.)
    p.add_argument('--focus-weight',type=float,default=.4)
    p.add_argument('--distortion-weight',type=float,default=.2)
    args=p.parse_args()
    best=ROOT/'zemax'/f'{args.source}.zos'
    with connect(best) as (s,a):
        for fraction in args.fractions:
            load(s,best)
            set_fields(s,a,fraction)
            set_waves(s,a,args.rgb)
            configure_pickups(s,a,True)
            variables(s,[1,2,3,4,5,7,8,9,10,11])
            label=f'{args.prefix}_{round(fraction*100):03d}'
            pupil=s.SystemData.Aperture
            initial=None
            for size in [args.pupil,args.pupil*.9,args.pupil*.75,args.pupil*.60,args.pupil*.45]:
                pupil.ApertureValue=size
                rays=trace(s,a)
                if any(r['result']!='passed' for r in rays):
                    continue
                merit=build_merit(s,a,fraction,args.rgb,args.distortion_weight,20.,args.focus_weight)
                if merit<1e8:
                    initial=size
                    break
            if initial is None:
                report=props(s,a)
                record(s,a,label+'_Pretrace',[],report,trace(s,a,diagnose=True),False)
                break
            for size in sorted(set([initial]+[args.pupil*k for k in (.5,.55,.6,.65,.7,.75,.8,.85,.9,.95,1.) if args.pupil*k>initial])):
                pupil.ApertureValue=size
                rays=trace(s,a)
                if any(r['result']!='passed' for r in rays):
                    record(s,a,label+f'_Pupil{size:.1f}_Blocked',[],props(s,a),trace(s,a,diagnose=True),False)
                    break
                merit=build_merit(s,a,fraction,args.rgb,args.distortion_weight,20.,args.focus_weight)
                if merit>=1e8:
                    break
                merit_pair=dls(s,a,50)
                report=props(s,a)
                rays=trace(s,a)
                stable=is_valid(report,rays,.65)
                intermediate=label if math.isclose(size,args.pupil) else label+f'_Pupil{size:.1f}'
                record(s,a,intermediate,merit_pair,report,rays,stable,stable and math.isclose(size,args.pupil))
                if stable:
                    save_new(s,intermediate)
                if math.isclose(size,args.pupil) and stable:
                    best=ROOT/'zemax'/f'{label}.zos'
            if best.stem!=label:
                break

if __name__=='__main__':
    main()

