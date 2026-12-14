"""Export anchor analyses and all 11 exact LDE prescriptions."""
import hashlib

from export_analysis import analyze, csv_write
from zos_connect import ROOT, connect

DESIGN = ROOT / 'zemax' / 'Zoom_Final.zos'
ACCEPTED = DESIGN.with_name('Zoom_Phase3_Focus5mm_Validated.zos')
NATIVE = ROOT / 'data' / 'final_native'


def frozen_hash():
    payload = DESIGN.read_bytes()
    if payload != ACCEPTED.read_bytes():
        raise ValueError('Final model differs from the accepted checkpoint')
    return hashlib.sha256(payload).hexdigest()


def prescription(system, api):
    rows = []
    lde = system.LDE
    groups = ['Object', 'G1', 'G1', 'G1', 'G2', 'G2', 'Air datum',
              'G3', 'G3', 'G3', 'G4', 'G4', 'Detector']
    for config in range(1, system.MCE.NumberOfConfigurations + 1):
        system.MCE.SetCurrentConfiguration(config)
        for index, group in enumerate(groups):
            surface = lde.GetSurfaceAt(index)
            kind = str(surface.Type)
            rows.append(dict(
                config=config, surface=index, group=group, type=kind,
                radius_mm=surface.Radius or 'inf', thickness_mm=surface.Thickness,
                glass=surface.Material, clear_semidiameter_mm=surface.SemiDiameter,
                mechanical_semidiameter_mm=surface.MechanicalSemiDiameter,
                stop=index == 2, config_dependent_thickness=index in (3, 5, 6, 9),
                conic=surface.Conic,
                a4=surface.GetSurfaceCell(api.Editors.LDE.SurfaceColumn.Par2).DoubleValue if 'EvenAspheric' in kind else 0,
                comment=surface.Comment))
    return rows


def main():
    digest = frozen_hash()
    destination = NATIVE / 'anchors'
    destination.mkdir(parents=True, exist_ok=True)
    with connect(DESIGN) as (system, api):
        csv_write(NATIVE / 'prescription_all.csv', prescription(system, api))
        analyze(system, api, destination, True, 1024, [1, 6, 11])
    if frozen_hash() != digest:
        raise ValueError('Model changed during characterization')
    (NATIVE / 'model_sha256.txt').write_text(digest + '\n', encoding='ascii')


if __name__ == '__main__':
    main()
