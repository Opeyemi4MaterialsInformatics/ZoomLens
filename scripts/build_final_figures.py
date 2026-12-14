"""Build submission assets from the frozen native exports."""
import math
from shutil import copyfile
from export_final_analysis import COLORS, csv_write, native_text, parse_numeric, plt, read_csv, render, save
from export_final_native_results import NATIVE, ROOT, frozen_hash

DATA = ROOT / 'data'
FIG = ROOT / 'figures'
TABLE = ROOT / 'latex' / 'tables'
RAW = NATIVE / 'anchors'


def rows(name, values):
    text = ''.join(' & '.join(map(str, row)) + r' \\' + '\n' for row in values)
    (TABLE / f'{name}.tex').write_text(text + '\\bottomrule\n', encoding='utf-8')


def fmt(value, digits=3):
    return f'{float(value):.{digits}f}'


def make():
    digest = frozen_hash()
    assert digest == (NATIVE / 'model_sha256.txt').read_text().strip()
    zoom = read_csv(NATIVE / 'validation/checkpoint_summary.csv')
    dense = read_csv(NATIVE / 'validation/dense.csv')
    stored = read_csv(DATA / 'phase3/Reserve08/resized/checkpoint_summary.csv')
    assert [int(r['config']) for r in zoom] == list(range(1, 12))
    for z, d, s in zip(zoom, dense, stored, strict=True):
        for key in z:
            assert math.isclose(float(z[key]), float(s[key]), abs_tol=1e-7), key
        for key in (set(z) & set(d)) - {'config'}:
            assert math.isclose(float(z[key]), float(d[key]), abs_tol=1e-7), key
        assert abs(float(z['detector_mm']) - 190.63285) < 1e-8
        assert float(z['minimum_clearance_mm']) > 0
        assert int(z['passed']) == 3630 and z['failed'] == z['surface_ray_aperture_overruns'] == '0'
    render(RAW, DATA, FIG, 'final_')
    for name, title in [('wide','Wide'), ('mid','Middle'), ('tele','Telephoto')]:
        fig, ax = plt.subplots(figsize=(8.2,3.6), layout='constrained')
        ax.imshow(plt.imread(RAW / f'layout_{name}.png'))
        ax.set_ylim(705,-40)
        ax.text(78,-10,title,ha='left',va='center',weight='bold')
        ax.annotate('Fixed detector',xy=(1519,510),xytext=(1519,660),
                    ha='right',color='#26384c',arrowprops=dict(arrowstyle='-',color='#26384c'))
        ax.axis('off')
        save(fig,FIG,f'layout_{name}')
    anchor = read_csv(DATA / 'final_first_order.csv')
    radius = math.hypot(17.5, 17.5)
    lateral = []
    for name, a, z in zip(('wide', 'mid', 'tele'), anchor, zoom[::5], strict=True):
        for ka,kz in [('efl_mm','actual_efl_mm'), ('detector_z_mm','detector_mm'),
                      ('maximum_field_deg','corner_deg'), *[(f'{f}_rms_um',f'{f}_rms_um') for f in ('center','edge','corner')]]:
            assert math.isclose(float(a[ka]), float(z[kz]), abs_tol=1e-7), ka
        a.update(focus_error_mm=z['focus_error_mm'],
                 corner_green_chief_height_mm=z['corner_green_chief_height_mm'],
                 corner_shortfall_mm=radius-float(z['corner_green_chief_height_mm']),
                 efl_error_percent=100*float(a['efl_error_mm'])/float(a['target_efl_mm']))
        curve = parse_numeric(native_text(RAW / f'{name}_LateralColor.txt'), 2)
        assert curve[-1][0] == 1
        a['corner_lateral_color_um'] = curve[-1][1]
        lateral.extend(dict(config=a['config'], relative_field=f, lateral_color_um=y) for f,y in curve)
    csv_write(DATA / 'final_lateral_color.csv', lateral)
    csv_write(DATA / 'final_first_order.csv', anchor)
    csv_write(DATA / 'final_zoom_summary.csv', zoom)
    keys = ('config','target_efl_mm','actual_efl_mm','detector_mm','best_focus_mm','focus_error_mm')
    csv_write(DATA / 'final_focus_vs_zoom.csv', [{k:r[k] for k in keys} for r in zoom])
    rx = read_csv(NATIVE / 'prescription_all.csv')
    assert len(rx) == 143
    for i,z in enumerate(zoom):
        block = rx[13*i:13*i+13]
        assert [int(r['surface']) for r in block] == list(range(13))
        for end,name in [(3,'z_g2_mm'), (6,'z_g3_mm'), (11,'detector_mm')]:
            assert abs(sum(float(r['thickness_mm']) for r in block[1:end+1])-float(z[name])) < 1e-7
    csv_write(DATA / 'final_prescription.csv', rx)
    comparison = read_csv(DATA / 'phase4/phase3_vs_phase4.csv')
    csv_write(DATA / 'phase3_phase4_comparison.csv', comparison)
    x = [float(r['actual_efl_mm']) for r in zoom]
    offsets = [float(r['focus_error_mm']) for r in zoom]
    worst = max(range(11), key=lambda i: abs(offsets[i]))
    checked = {'Worst absolute focus error (mm)':abs(offsets[worst]),
               'Configurations within 2 mm':sum(abs(v)<=2 for v in offsets),
               'Passing sampled rays':sum(int(r['passed']) for r in zoom),
               'Minimum modeled clearance (mm)':min(float(r['minimum_clearance_mm']) for r in zoom),
               'Radial aperture reserve (mm)':min(float(r['minimum_ray_to_clear_aperture_mm']) for r in zoom)}
    for r in comparison:
        if r['metric'] in checked:
            assert math.isclose(float(r['phase3']), checked[r['metric']], abs_tol=1e-7)
    plot_motion(zoom, x, offsets, worst)
    tables(zoom, rx, comparison)
    metrics = [
        ('Target EFL (mm)','target_efl_mm',0), ('Actual EFL (mm)','efl_mm',3),
        (r'EFL error (\%)','efl_error_percent',3), (r'Working F/\#','working_f_number',3),
        (r'Corner field ($^\circ$)','maximum_field_deg',3),
        ('Green corner height (mm)','corner_green_chief_height_mm',3),
        ('Corner shortfall (mm)','corner_shortfall_mm',3), ('Focus offset (mm)','focus_error_mm',3),
        (r'Center RMS spot ($\mu$m)','center_rms_um',3), (r'Edge RMS spot ($\mu$m)','edge_rms_um',3),
        (r'Corner RMS spot ($\mu$m)','corner_rms_um',3), ('Center tangential MTF at 10 lp/mm','center_mtf_10_lp_mm',6),
        (r'Maximum absolute distortion (\%)','max_distortion_percent',4),
        ('Near-axis blue--red focus separation (mm)','blue_red_axial_spread_mm',3),
        (r'Corner lateral color, signed ($\mu$m)','corner_lateral_color_um',1)]
    rows('final_anchors', ([label]+[fmt(a[key], p) for a in anchor] for label,key,p in metrics))
    numbers = dict(ZoomRatio=fmt(x[-1]/x[0],4), FocusWorst=fmt(abs(offsets[worst])),
                   FocusWorstEFL=fmt(x[worst]), FocusCount=str(checked['Configurations within 2 mm']),
                   MinClear=fmt(checked['Minimum modeled clearance (mm)']),
                   MinReserve=fmt(checked['Radial aperture reserve (mm)']), CornerRadius=fmt(radius,4))
    (TABLE / 'final_numbers.tex').write_text(''.join(
        f'\\newcommand{{\\{key}}}{{{val}}}\n' for key,val in numbers.items()), encoding='ascii')
    results(digest, numbers, metrics, anchor)
    for name in ('layout_wide','layout_mid','layout_tele','final_architecture',
                 'final_focus_vs_zoom','final_zoom_group_motion','final_spots',
                 'final_mtf','final_distortion','final_longitudinal_color'):
        copyfile(FIG / f'{name}.pdf', ROOT / 'latex/figures' / f'{name}.pdf')
    assert frozen_hash() == digest


def plot_motion(zoom, x, offsets, worst):
    for name,ylabel,series in [
        ('final_focus_vs_zoom','Green best focus minus detector (mm)',[(offsets,'Green axial least-RMS focus')]),
        ('final_zoom_group_motion','Front vertex from S1 (mm)',
         [([float(r[key]) for r in zoom],lab) for key,lab in [('z_g2_mm','G2 variator'),('z_g3_mm','G3 compensator')]])
    ]:
        fig,ax = plt.subplots(figsize=(7.1,3.1),layout='constrained')
        if name.endswith('vs_zoom'):
            for y in [-2,0,2]:
                ax.axhline(y,color='.55',linestyle='-' if y==0 else '--',linewidth=.8)
            ax.annotate(f'{x[worst]:.2f} mm EFL',(x[worst],offsets[worst]),xytext=(9,6),textcoords='offset points')
        for i,(y,lab) in enumerate(series):
            ax.plot(x,y,'o-',color=COLORS[i],label=lab)
        ax.set(xlabel='Actual EFL (mm)',ylabel=ylabel)
        ax.grid(alpha=.18)
        ax.legend(frameon=False)
        save(fig,FIG,name)
    fig,ax = plt.subplots(figsize=(7,1.4),layout='constrained')
    ax.set(xlim=(-.5,5.6),ylim=(-.7,.85))
    ax.axhline(0,color='.7',linewidth=.8)
    for i,(label,role) in enumerate(zip(['G1 (+)','G2 (-)','G3 (+)','G4 (+)','Detector'],
                                     ['Fixed doublet','Moving variator','Moving compensator','Fixed singlet','Fixed plane'])):
        x0 = i*1.25
        ax.text(x0,0,label,ha='center',va='center',color='white',
                bbox=dict(boxstyle='round,pad=.35',facecolor=COLORS[int(i in (1,2))],edgecolor='none'))
        ax.text(x0,-.45,role,ha='center',va='center')
        if i in (1,2):
            ax.annotate('',(x0+.34,.53),(x0-.34,.53),arrowprops=dict(arrowstyle='<->',color=COLORS[1]))
    ax.axis('off')
    save(fig,FIG,'final_architecture')


def tables(zoom,rx,comparison):
    rows('final_zoom', ([fmt(r['target_efl_mm'],0)]+[fmt(r[k]) for k in
         ('actual_efl_mm','z_g2_mm','z_g3_mm','best_focus_mm','focus_error_mm',
          'corner_green_chief_height_mm','minimum_clearance_mm')]+[r['passed']] for r in zoom))
    rows('final_rx', ([r['surface'],r['group'],r['type'].replace('EvenAspheric','Even asp.').replace('Standard','Std.'),
          r'$\infty$' if r['radius_mm']=='inf' else fmt(r['radius_mm'],6),
          (r'$\infty$' if float(r['thickness_mm'])>=1e9 else fmt(r['thickness_mm'],6)) + ('*' if r['config_dependent_thickness']=='True' else ''),
          r['glass'] or '--',fmt(r['clear_semidiameter_mm'],6),fmt(r['conic'],6),f"{float(r['a4']):.5g}",
          'Stop' if r['stop']=='True' else ''] for r in rx[:13]))
    rows('final_trade', ([r['metric'],*[fmt(r[k],3 if '(mm)' in r['metric'] else 0) for k in ('phase3','phase4')]]
                         for r in comparison if 'EFL' not in r['metric']))


def results(digest,n,metrics,anchor):
    lines = [
        '# Final characterization','',
        'Zoom_Final.zos is a byte-for-byte copy of the accepted Phase 3 checkpoint.',
        f'SHA-256 {digest}.','',
        f'The lens achieves {n["ZoomRatio"]}x across 11 configurations with the detector fixed at 190.63285 mm.',
        f'All 39,930 sampled RGB rays passed, with zero sampled misses, TIR events, vignettes or clear-aperture overruns. Minimum modeled clearance is {n["MinClear"]} mm and minimum radial reserve is {n["MinReserve"]} mm.',
        f'The worst green axial best-focus offset is {n["FocusWorst"]} mm in magnitude at {n["FocusWorstEFL"]} mm EFL. {n["FocusCount"]}/11 positions are within 2 mm.',
        f'The full nominal angular field transmits. The physical detector corner is {n["CornerRadius"]} mm from center. The green chief ray falls short at each anchor.','',
        '| Metric | Wide | Middle | Telephoto |','|---|---:|---:|---:|']
    lines += ['| '+label.replace(r'\%','%').replace(r'\#','#').replace(r'$^\circ$','deg').replace(r'$\mu$m','um')+
              ' | '+' | '.join(fmt(a[key],p) for a in anchor)+' |' for label,key,p in metrics]
    lines += ['', 'The best stable Phase 4 trial reduced the worst offset from 4.847 to 4.709 mm, a 0.138 mm (2.8%) improvement, while reducing clearance from 0.410 to 0.288 mm and radial reserve from 0.080 to 0.049 mm. The five-ring trial reached 4.193 mm but failed 73 sampled rays. Common-aperture expansion recovered the rays with -0.760 mm modeled clearance.','',
              'The native anchor outputs, dense rerun and exact prescription exports are under data/final_native. The report tables and figures are rebuilt by scripts/build_final_figures.py.']
    (ROOT / 'FINAL_RESULTS.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


if __name__ == '__main__':
    make()
