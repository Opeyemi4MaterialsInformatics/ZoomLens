"""Compare native Phase 1 and Phase 2 results at their own tested fields."""
import argparse
from pathlib import Path
from export_analysis import csv_write
from make_summary_tables import native_text,read_csv
from export_final_analysis import parse_numeric
from zos_connect import ROOT

def main():
    p=argparse.ArgumentParser()
    p.add_argument('phase2',type=Path)
    args=p.parse_args()
    d=args.phase2
    old=read_csv(ROOT/'data'/'first_order_results.csv')
    new=read_csv(d/'phase2_first_order.csv')
    rows=[]
    for a,b in zip(old,new,strict=True):
        stem=a['config'].lower()
        native=native_text(ROOT/'data'/'rgb_candidate'/f'{stem}_LongitudinalAberration.txt')
        longitudinal=parse_numeric(native,4)
        old_color=abs(longitudinal[0][1]-longitudinal[0][3])
        rows.append(dict(config=a['config'],phase1_elements=4,phase2_elements=6,
                         phase1_corner_field_deg=a['maximum_field_deg'],phase2_corner_field_deg=b['maximum_field_deg'],
                         phase1_efl_mm=a['efl_mm'],phase2_efl_mm=b['efl_mm'],
                         phase1_corner_rms_um=a['corner_rms_um'],phase2_corner_rms_um=b['corner_rms_um'],
                         phase1_max_distortion_percent=a['maximum_distortion_percent'],
                         phase2_max_distortion_percent=b['max_distortion_percent'],
                         phase1_blue_red_axial_spread_mm=old_color,
                         phase2_blue_red_axial_spread_mm=b['blue_red_axial_spread_mm'],
                         phase1_fixed_detector_mm=a['detector_z_mm'],phase2_fixed_detector_mm=b['detector_z_mm']))
    csv_write(d/'phase1_vs_phase2.csv',rows)

if __name__=='__main__':
    main()

