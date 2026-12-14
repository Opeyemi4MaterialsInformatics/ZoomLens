"""Isolate native ray-aiming failures at the internal stop."""
import argparse
from export_analysis import csv_write,native_rays
from phase2_build import DATA,IMAGE,save_new
from phase2_optimize import azimuth_pupil
from zos_connect import ROOT,connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('--save',default='Zoom_Phase2_AimRecovered')
    args=p.parse_args()
    with connect(ROOT/'zemax'/f'{args.source}.zos') as (s,a):
        aim=s.SystemData.RayAiming
        req=[(w,h,px,py) for w in (1,2,3) for h in (0.,.75,.875,1.) for px,py in azimuth_pupil()]
        log=[]
        for method,advanced,cache in [
            ('Real',False,False),('Real',True,False),('Real',True,True),
            ('Paraxial',False,False),('Off',False,False),
        ]:
            for name,val in [('UseAdvancedConvergence',advanced),('UseRayAimingCache',cache),
                             ('UseRobustRayAiming',advanced),('UseEnhancedRayAiming',advanced)]:
                if hasattr(aim,name):
                    setattr(aim,name,val)
            aim.RayAiming=getattr(a.SystemData.RayAimingMethod,method)
            s.MCE.SetCurrentConfiguration(3)
            hits=native_rays(s,a,IMAGE,req)
            misses=sum(r['errorcode']!=0 or r['vignettecode']!=0 for r in hits)
            log.append(dict(method=method,advanced=advanced,cache=cache,config_3_failure_count=misses,all_config_failure_count=''))
            print(log[-1],flush=True)
            if misses:
                continue
            failures=0
            for k in range(1,s.MCE.NumberOfConfigurations+1):
                s.MCE.SetCurrentConfiguration(k)
                failures+=sum(r['errorcode']!=0 or r['vignettecode']!=0 for r in native_rays(s,a,IMAGE,req))
            log[-1]['all_config_failure_count']=failures
            print(log[-1],flush=True)
            if failures==0:
                save_new(s,args.save)
                break
        csv_write(DATA/'stop_aiming_trials.csv',log)

if __name__=='__main__':
    main()

