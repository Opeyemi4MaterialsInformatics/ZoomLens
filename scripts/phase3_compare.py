"""Create the eleven-position acceptance comparison from native summaries."""
import argparse
import math
from pathlib import Path
from export_analysis import csv_write
from phase3_zoom_validation import read

def metrics(rows):
    anchors=[rows[i] for i in (0,5,10)]
    result={}
    for name,row in zip(('Wide','Middle','Tele'),anchors,strict=True):
        for label,key,unit in [('EFL','actual_efl_mm','mm'),('corner image height','corner_green_chief_height_mm','mm'),
                               ('center RMS','center_rms_um','um'),('corner RMS','corner_rms_um','um'),
                               ('green focus offset','focus_error_mm','mm')]:
            result[f'{name} {label} ({unit})']=float(row[key])
    result['Maximum absolute green focus offset (mm)']=max(abs(float(r['focus_error_mm'])) for r in rows)
    result['Minimum modeled clearance (mm)']=min(float(r['minimum_clearance_mm']) for r in rows)
    result['Minimum intergroup air gap (mm)']=min(float(r['minimum_air_gap_mm']) for r in rows)
    result['Minimum ray to clear aperture margin (mm)']=min(float(r['minimum_ray_to_clear_aperture_mm']) for r in rows)
    result['Passing sampled rays']=sum(int(r['passed']) for r in rows)
    result['Failed sampled rays']=sum(int(r['failed']) for r in rows)
    result['Surface-ray aperture overruns']=sum(int(r['surface_ray_aperture_overruns']) for r in rows)
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('phase2',type=Path)
    p.add_argument('phase3',type=Path)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    ref=metrics(read(args.phase2))
    accepted=metrics(read(args.phase3))
    csv_write(args.output,[dict(metric=key,phase2=ref[key],phase3=accepted[key]) for key in ref])

if __name__=='__main__':
    main()

