"""Measure native mapping and distortion at each saved zoom setting."""
import argparse
from pathlib import Path
import re
from export_analysis import csv_write
from make_summary_tables import native_text
from phase2_optimize import zoom_targets
from zos_connect import connect

def main():
    p=argparse.ArgumentParser()
    p.add_argument('design',type=Path)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    rows=[]
    with connect(args.design) as (s,a):
        for k,target in enumerate(zoom_targets(s),1):
            s.MCE.SetCurrentConfiguration(k)
            tool=s.Analyses.New_Analysis(a.Analysis.AnalysisIDM.FieldCurvatureAndDistortion)
            path=(args.out/f'config_{k:02d}_FieldCurvatureAndDistortion.txt').resolve()
            try:
                tool.ApplyAndWaitForCompletion()
                if not tool.GetResults().GetTextFile(str(path)):
                    raise RuntimeError(f'Native distortion export failed at config {k}')
            finally:
                tool.Close()
            text=native_text(path)
            m=re.search(r'Maximum distortion\s*=\s*([-+.\dEe]+)',text)
            rows.append(dict(config=k,target_efl_mm=target,
                             native_maximum_distortion_percent=float(m[1]) if m else ''))
    csv_write(args.out/'distortion_summary.csv',rows)

if __name__=='__main__':
    main()

