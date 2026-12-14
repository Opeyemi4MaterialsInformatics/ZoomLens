"""Trace a bounded interface perturbation grid at the internal stop."""
import argparse
from export_analysis import csv_write,native_rays
from phase2_build import DATA,IMAGE,save_new
from phase2_optimize import azimuth_pupil
from phase2_validate import field_trace,validate
from zos_connect import ROOT,connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('name')
    p.add_argument('--deltas',type=float,nargs='+',default=[-.25,.25,-.75,.75,-1.5,1.5])
    args=p.parse_args()
    with connect(ROOT/'zemax'/f'{args.source}.zos') as (s,a):
        r=s.LDE.GetSurfaceAt(2)
        starting=r.Conic
        rayset=[(w,h,x,y) for w in (1,2,3) for h in (0.,.75,.875,1.) for x,y in azimuth_pupil()]
        result=[]
        for delta in args.deltas:
            r.Conic=starting+delta
            s.MCE.SetCurrentConfiguration(3)
            state=native_rays(s,a,IMAGE,rayset)
            misses=sum(h['errorcode']!=0 or h['vignettecode']!=0 for h in state)
            record=dict(s2_conic_delta=delta,config_3_failures=misses,all_failures='')
            result.append(record)
            if not misses:
                failures=0
                for k in range(1,s.MCE.NumberOfConfigurations+1):
                    s.MCE.SetCurrentConfiguration(k)
                    _,state=field_trace(s,a,IMAGE)
                    failures+=sum(h['errorcode']!=0 or h['vignettecode']!=0 for h in state)
                record['all_failures']=failures
                if not failures:
                    print(record,flush=True)
                    save_new(s,args.name)
                    validate(s,a,DATA/args.name,args.name+'_Validated')
                    break
            print(record,flush=True)
        csv_write(DATA/f'{args.name}_grid.csv',result)

if __name__=='__main__':
    main()

