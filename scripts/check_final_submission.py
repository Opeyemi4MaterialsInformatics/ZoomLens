"""Check frozen-model identity, native data and rendered submission consistency."""
import math
import re

import pymupdf

from build_final_figures import DATA, FIG, RAW, TABLE, fmt
from export_final_analysis import native_text, read_csv
from export_final_native_results import NATIVE, ROOT, frozen_hash


def main():
    digest = frozen_hash()
    assert digest == (NATIVE / 'model_sha256.txt').read_text().strip()
    status = (RAW / 'analysis_status.json').read_text().strip()
    assert status == '[]', status
    zoom = read_csv(DATA / 'final_zoom_summary.csv')
    assert zoom == read_csv(NATIVE / 'validation/checkpoint_summary.csv')
    assert len(zoom) == 11 and sum(int(r['passed']) for r in zoom) == 39930
    assert all(r['failed'] == '0' and r['surface_ray_aperture_overruns'] == '0' for r in zoom)
    assert all(abs(float(r['detector_mm'])-190.63285) < 1e-8 for r in zoom)
    assert read_csv(DATA / 'final_prescription.csv') == read_csv(NATIVE / 'prescription_all.csv')
    for r,z in zip(read_csv(DATA / 'final_focus_vs_zoom.csv'),zoom,strict=True):
        assert all(v == z[k] for k,v in r.items())
    first = read_csv(DATA / 'final_first_order.csv')
    mtf = read_csv(DATA / 'final_mtf.csv')
    spots = read_csv(DATA / 'final_spots.csv')
    distortion = read_csv(DATA / 'final_distortion.csv')
    data_text = (ROOT / 'FINAL_RESULTS.md').read_text(encoding='utf-8')
    tex = (ROOT / 'latex/main.tex').read_text(encoding='utf-8')
    assert digest in data_text
    assert all('tables/' + name in tex for name in ('final_numbers','final_rx','final_zoom','final_anchors','final_trade'))
    numbers = re.findall(r'\\newcommand\{\\\w+\}\{([^}]+)\}', (TABLE / 'final_numbers.tex').read_text())
    assert all(number in data_text for number in numbers)
    table_text = (TABLE / 'final_anchors.tex').read_text(encoding='utf-8')
    with pymupdf.open(ROOT / 'Final_Zoom_Lens_Report.pdf') as pdf:
        pdf_text = '\n'.join(page.get_text() for page in pdf)
        for page in pdf:
            assert all(block[0] >= 0 and block[2] <= page.rect.width + 1 for block in page.get_text('blocks'))
        assert '??' not in pdf_text and 'References' in pdf_text
        for marker in ('Ansys.', 'SCHOTT.', 'Warren J. Smith', '4.847','78.392','190.63285','39,930','2.8968'):
            assert marker in pdf_text, marker
        for label in set(re.findall(r'\{((?:fig|tab):[^}]+)\}',tex)):
            assert re.search(r'\\ref\{'+re.escape(label)+r'\}',tex), label
        for a in first:
            name = a['config']
            stem = name.lower()
            for key in ('efl_mm','working_f_number','maximum_field_deg','corner_green_chief_height_mm',
                        'focus_error_mm','corner_shortfall_mm','blue_red_axial_spread_mm'):
                number = fmt(a[key])
                assert all(number in t for t in (data_text,table_text,pdf_text)), (key,number)
            for field in ('Center','Edge','Corner'):
                r = [r for r in mtf if r['config']==name and r['field']==field]
                assert len(r) and max(float(v['frequency_lp_mm']) for v in r) == 50
                assert all(v['sampling_warning']=='False' for v in r)
                spot = next(v for v in spots if v['config']==name and v['field']==field)
                assert float(spot['rms_um']) == float(a[f'{field.lower()}_rms_um'])
            mtf10 = next(r for r in mtf if r['config']==name and r['field']=='Center' and float(r['frequency_lp_mm'])==10)
            assert float(mtf10['tangential']) == float(a['center_mtf_10_lp_mm'])
            assert fmt(a['center_mtf_10_lp_mm'],6) in pdf_text
            source = native_text(RAW / f'{stem}_FieldCurvatureAndDistortion.txt')
            assert float(re.search(r'Maximum distortion\s*=\s*(\S+)%',source)[1]) == float(a['max_distortion_percent'])
            green = [r for r in distortion if r['config']==name and float(r['wavelength_um'])==.5876]
            assert math.isclose(float(green[-1]['actual_image_height_mm']),float(a['corner_green_chief_height_mm']),abs_tol=1e-6)
    for name in ('layout_wide','layout_mid','layout_tele','final_architecture','final_focus_vs_zoom',
                 'final_zoom_group_motion','final_spots','final_mtf','final_distortion','final_longitudinal_color'):
        for ext in ('png','pdf'):
            assert (FIG / f'{name}.{ext}').stat().st_size > 500
        assert (FIG / f'{name}.pdf').read_bytes() == (ROOT / 'latex/figures' / f'{name}.pdf').read_bytes()
    print('Verified frozen model SHA-256', digest)
    print('Verified native anchor exports, 11-position dense validation, tables, figures and final PDF.')


if __name__ == '__main__':
    main()
