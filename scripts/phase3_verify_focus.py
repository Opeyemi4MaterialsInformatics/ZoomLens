"""Cross-check the analytic focus metric against direct native image offsets."""
from export_analysis import csv_write
from phase2_build import LAST
from phase3_focus_optimizer import DATA,START,native_focus
from zos_connect import connect

def main():
    with connect(START) as (system,api):
        rows=[]
        back=system.LDE.GetSurfaceAt(LAST)
        nominal=float(back.Thickness)
        for k in (1,6,11):
            system.MCE.SetCurrentConfiguration(k)
            optimal,current,expected=native_focus(system,api)
            try:
                for delta in (0.,optimal-.5,optimal,optimal+.5):
                    back.Thickness=nominal+delta
                    residual,measured,_=native_focus(system,api)
                    rows.append(dict(config=k,temporary_offset_mm=delta,measured_rms_um=measured,
                                     remaining_focus_mm=residual,predicted_best_rms_um=expected,
                                     predicted_best_focus_mm=optimal))
            finally:
                back.Thickness=nominal
        csv_write(DATA/'focus_metric_native_crosscheck.csv',rows)

if __name__=='__main__':
    main()

