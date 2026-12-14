# Phase 3 real-ray focus development

The authoritative input is `zemax/Zoom_Phase2_FocusInterface_Validated.zos`. The native lens file and its companion were copied to `Zoom_Phase3_Start`. The lens copies have the same SHA-256 hash as the retained Phase 2 file. The architecture, glasses, wavelengths, the eleven nominal fields, and the physical detector at 190.63285 mm were carried forward.

## Focus metric

For the green on-axis field, the native batch traces supply 121 image-plane intersections and outgoing directions at each configuration. With transverse position `r` and slope `u = (l/n, m/n)`, a plane displaced by `z` sees `r + z u`. Centering positions and slopes on their respective ray centroids gives the least-RMS focus offset `-sum(r·u)/sum(u·u)`. The 121-ray grid gives equal azimuthal sampling at five pupil radii and includes the chief. This is a geometric, on-axis, green focus metric. The RGB spots, nominal fields and axial color are separate optical checks.

The direct native plane-offset cross-check temporarily displaced the analysis plane in memory at wide, middle and tele. The measured RMS minima matched the predicted minima at those offsets. A further ±0.5 mm displacement increased the measured RMS on both sides. The file and all retained designs keep the physical detector fixed. See `data/phase3/focus_metric_native_crosscheck.csv`.

## Motion and optical trials

- Motion v01 used the existing eleven configurations and changed only G2 and G3 axial coordinates. It used compressed pupil sampling for motion seeds and the complete axial and field grids to evaluate retained positions. Tele focus improved from −11.33 to +1.28 mm.
- Motion v02 used the complete native axial pupil grid directly in the search. At 110, 120, 130, 140 and 150 mm the offsets were all within 0.129 mm. Wide remained at −6.96 mm. The exact EFL error stayed below 1.02 mm. The saved original common apertures passed the full 39,930-ray grid with the original 0.377 mm minimum modeled clearance. Their smallest sampled radial margin was 0.037 mm.
- Native DLS then added a real-focus merit in all eleven configurations. Within each configuration it uses image heights and image-space slopes with the `REAY`, `RETY`, `PROD`, and `SUMM` operands. Five rotational meridional pupil rings define the focus term. The full azimuthal pupil remains the acceptance metric.
- The first unrestricted G3-radius step lowered the largest native focus offset to 3.75 mm, but lost 963 samples. Most were S7 vignettes. Additional failures were S2 and S3 misses. Recalculating automatic apertures left 145 native misses and produced negative edge spacing. Fractional steps preserved less focus improvement and still had trace failures.
- The guarded G2/G3 and front/rear alternatives added radial aperture constraints and moderate motion bounds. The full steps were rejected for dense-ray misses despite lower focus errors. A thicker compensator flint gave a better focus result with only ten S7 vignettes before the aperture correction trials.

Native focus estimates and merit values for joint DLS are in `data/phase3/native_dls.jsonl`. Each stage's failure CSV identifies the configuration, wavelength, object field, pupil coordinates, surface, reported failure type, and preceding ray coordinates and direction when available. Aperture audits distinguish native vignetting from observed intercepts beyond the saved physical semi-diameters.


## Retained focus checkpoint

`zemax/Zoom_Phase3_Focus5mm_Validated.zos` is the retained Phase 3 model. The successful path used a fractional native power-redistribution step, all eleven motion settings, and a local dense-guided motion search. The final common clear apertures supply a measured 0.080 mm radial reserve. The 0.120 mm reserve trial also traced, but reduced modeled lens-edge clearance to 0.365 mm. The retained 0.080 mm reserve keeps the lens-edge and intergroup minimum at 0.410 mm, at the long end.

| Metric | Phase 2 | Retained Phase 3 |
|---|---:|---:|
| Maximum absolute green real-focus error (mm) | 11.328 | 4.847 |
| Wide EFL (mm) | 50.434 | 51.630 |
| Middle EFL (mm) | 100.026 | 101.628 |
| Tele EFL (mm) | 149.763 | 149.562 |
| Wide / middle / tele real focus error (mm) | −6.964 / +0.497 / −11.328 | −3.776 / +1.358 / −0.097 |
| Wide / middle / tele green corner image height (mm) | 23.380 / 23.586 / 23.294 | 23.753 / 23.570 / 23.043 |
| Wide native RGB RMS spot, center / corner (µm) | 474.8 / 684.1 | 267.9 / 723.7 |
| Tele native RGB RMS spot, center / corner (µm) | 256.0 / 328.0 | 116.6 / 209.6 |
| Minimum modeled edge clearance (mm) | 0.377 | 0.410 |
| Minimum sampled radial aperture reserve (mm) | 0.120 | 0.080 |
| Dense RGB rays passing / failing | 39,930 / 0 | 39,930 / 0 |

The worst position is configuration 4, at 78.392 mm EFL for its 80 mm target, with a positive focus offset of 4.847 mm. The worst absolute focus error decreased by 57.2%, and seven positions meet the 2 mm intermediate target. The detector stays at 190.63285 mm in all eleven configurations. The native ray counts have no sampled aperture overruns, misses, TIR, or vignetting. Wide, middle, and tele preserve their nominal 26.334°, 13.901°, and 9.369° corner angles. The total EFL change is approximately 2.897×.

The native 10-field dense grid used 121 pupil samples at three wavelengths in each configuration. Positive modeled clearance was verified at the eleven configurations, with the actual saved common semi-diameters. The checks apply to the optical geometry and sampled rays. Mechanical mounts, manufacturing tolerances, and points between the eleven configurations were outside this validation.

## Remaining optical limits

The common-aperture thicker-flint trial achieved a 4.792 mm worst focus error and preserved the ray count, but left the wide EFL at 54.469 mm. Motion refitting could not recover a near-target wide EFL on that prescription while meeting the trace guard. The tighter EFL-bounded optical and bounded-asphere trials gave 4.838 and 4.822 mm worst focus error before dense validation. They failed 32 and 122 rays, respectively. The stronger shape steps improved focus only by consuming clear aperture or changing the native S2 traceability.

After the retained motion reached the first 5 mm target, native field-curvature and distortion were recorded at all eleven settings. A detector-mapping trial raised green wide and middle chief-ray heights to 24.686 and 24.658 mm. It introduced 75 failed sampled rays and −0.265 mm minimum modeled clearance. The retained design still underfills the 24.749 mm detector-corner target. A separate MTF optimization was deferred.

The 5 mm milestone is achieved. The 2 mm all-zoom target, the full physical detector mapping, and the final image-quality acceptance remain open. The Phase 3 checkpoint retains its development filename. `Zoom_Final.zos` has not been created, and the Phase 1 LaTeX and PDF remain archived.

## Outputs

- Native saved design and session companion in `zemax/Zoom_Phase3_Focus5mm_Validated`.
- Eleven-position performance CSV, focus and motion figures, dense aperture and ray results, and the native distortion exports in `data/phase3/Reserve08/resized/`.
- Native Phase 2 versus Phase 3 comparison in `data/phase3/phase2_vs_phase3.csv`.
- Native focus cross-check, DLS merit records, per-stage results and ray failure diagnostics in `data/phase3/`.
