"""Sample dense native RGB spot intercepts at the fixed detector."""
import math
from export_analysis import csv_write, native_rays
from export_final_native_results import DESIGN, NATIVE, frozen_hash
from zos_connect import connect


def main():
    frozen_hash()
    pupil = [(0., 0.)]
    for ring in range(1, 7):
        for point in range(6 * ring):
            azimuth = 2 * math.pi * point / (6 * ring)
            pupil.append((ring / 6 * math.cos(azimuth), ring / 6 * math.sin(azimuth)))
    rows = []
    with connect(DESIGN) as (system, api):
        for config, name in [(1, 'Wide'), (6, 'Mid'), (11, 'Tele')]:
            system.MCE.SetCurrentConfiguration(config)
            fields = system.SystemData.Fields
            waves = system.SystemData.Wavelengths
            maximum = fields.GetField(3).Y
            tags = [(f,w,px,py) for f in range(1,4) for w in range(1,4) for px,py in pupil]
            requests = [(w,fields.GetField(f).Y/maximum,px,py) for f,w,px,py in tags]
            image = system.LDE.NumberOfSurfaces - 1
            for (f,w,px,py),ray in zip(tags,native_rays(system,api,image,requests),strict=True):
                if ray['errorcode'] or ray['vignettecode']:
                    raise ValueError(f'Unexpected spot ray failure at configuration {config}, field {f}')
                rows.append(dict(config=name,field=f,field_deg=fields.GetField(f).Y,
                                 wave_um=waves.GetWavelength(w).Wavelength,px=px,py=py,**ray))
    csv_write(NATIVE / 'anchors/spot_intercepts.csv', rows)
    frozen_hash()


if __name__ == '__main__':
    main()
