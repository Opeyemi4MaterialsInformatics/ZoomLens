# Phase 4 localized focus refinement

The authoritative lens was Phase 3's `Zoom_Phase3_Focus5mm_Validated.zos`. Its byte-identical copy is `Zoom_Phase4_Start.zos`. The six-element four-group architecture, glasses, 8.5 mm entrance pupil, RGB wavelengths and nominal configuration fields were used throughout. The physical detector datum is 190.63285 mm. Focus uses the Phase 3 least-RMS procedure based on native green axial ray positions and slopes, previously cross-checked against OpticStudio at displaced analysis planes.

## Search scope

Only four cam settings were active in the motion searches, at nominal 50, 70, 80 and 90 mm. Both air-space variables were expressed around the existing datums with the third spacing derived from the fixed total. The 60, 100 and 110–150 mm positions retained their Phase 3 motion in this stage. The G3-only sweep preceded the coupled G2/G3 fits. A wider contour search tested real focus at prescribed near-target EFLs and logged native ray failures.

Phase 4 native DLS used protected EFL and green focus terms on the seven inactive settings and stronger weighting on the 80 mm configuration. The active EFL weights were tested at both moderate and low values. The primary optical variations were limited to selected G2 and G3 radii. A small S2 conic perturbation was tested only as a diagnostic after the localized 80 mm candidate reported three S2 misses at the 90 mm setting. A separate paired-bending search used opposite refractive steps to approximately preserve thin-group powers and kept all cam settings fixed. Detector mapping, MTF and the final report were outside this phase.

## Development checkpoints

The initial DLS screening used SUMM, which adds the endpoint operands. This was corrected to OSUM to include all five pupil-ring products, and the native range sum was checked against the independently calculated products before the corrected DLS passes. All tabulated real focus offsets use the separately validated full-pupil metric. [OpticStudio operand definitions](https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v26103/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Optimization_Operands_Alphabetically.html)

| Trial | Main result |
|---|---|
| Phase 3 baseline | 4.847 mm worst focus error, at nominal 80 mm. 39,930 sampled rays pass. Minimum modeled clearance 0.410 mm and radial reserve 0.080 mm. |
| G3-only motion | Worst error 4.804 mm. Wide and 70 mm also improve modestly. |
| Coupled motion | Worst error stays at 4.804 mm. The 70 mm focus error reduces further to 3.378 mm. All seven other cam positions stay fixed. |
| Bounded native G3, central and power trials | The worst focus error widened to 5.252, 5.194 and 5.261 mm, respectively. Improving the wide configuration alone did not remove the 80 mm hump. |
| Native hump-weighted merit | Worst error 5.173 mm. |
| Native slack-EFL trials | With reduced EFL centering, G3-only and central trials still left worst errors of 5.235 and 5.206 mm. |
| Paired G2/G3 bending | Worst error 4.745 mm with 39,930 ray passes. Minimum modeled clearance fell to 0.288 mm. The protected focus drift was about 0.10 mm. |

Per-stage native analyses and ray diagnostics are under `data/phase4/`. Dense validation records the failed surface, error class, wavelength, field, pupil, aperture, and the ray height and angle on the preceding surface when an intersection exists. A surface miss has no at-surface ray height. Geometric aperture overruns have a separate per-ray table when present.



## Conclusion and comparison

The 2 mm target was not achieved. The best zero-failure trial is `zemax/Zoom_Phase4_BestStableTrial.zos`. It combines the bounded G2/G3 rebend with the improved 80 mm setting and restores the other settings of the validated paired-bend trial to recover aperture reserve. The protected 110–150 mm cam positions remain fixed. Their largest absolute green focus error is 0.134 mm. This trial is development evidence. The Phase 3 model remains the accepted checkpoint because the focus improvement was small and both clearance and radial reserve declined.

| Metric | Phase 3 | Best stable Phase 4 trial |
|---|---:|---:|
| Worst absolute green focus error | 4.847 mm | 4.709 mm |
| Worst setting | Nominal 80 mm | Nominal 80 mm (77.919 mm actual) |
| Configurations within 2 mm | 7/11 | 7/11 |
| Wide / middle / tele EFL | 51.630 / 101.628 / 149.562 mm | 51.953 / 101.581 / 149.517 mm |
| Passing / failed dense RGB samples | 39,930 / 0 | 39,930 / 0 |
| Physical clear-aperture overruns | 0 | 0 |
| Minimum modeled clearance | 0.410 mm | 0.288 mm |
| Minimum sampled radial aperture reserve | 0.080 mm | 0.049 mm |
| Fixed detector datum | 190.63285 mm | 190.63285 mm |

The stronger near-target EFL contour probe reached +3.107 mm at 80.000 mm actual EFL. OpticStudio reported 579 failed samples there, including 227 S3 misses and 352 S7 vignettes without a concurrent miss. For example, the blue chief ray at 15.041° was vignetted at S7. The preceding height was 23.850 mm and the preceding ray angle was 31.760° with a 31.410 mm S7 semi-diameter. The successful contour motion remained at the prior 4.804 mm residual.

After the corrected five-ring objective was verified, optimizing the nominal 80 mm setting alone reduced the worst focus error to 4.193 mm with a near-target EFL sequence. It also produced 73 failed samples. S7 clipping dominated this failure. The targeted stop correction and the measured common ray apertures restored all 39,930 rays in the diagnostic model, but modeled clearance was −0.760 mm. The required clear semi-diameters including the test allowance were about 32.698 mm at S7, 33.072 mm at S8 and 32.742 mm at S9. That prescription is rejected. Fractional steps toward the same optical solution continued to fail the ray screen.

The focus and clearance limitations above describe the tested local neighborhood, not a proof about every six-element prescription. The 2 mm requirement remains open. Detector mapping, MTF and the final LaTeX report were left for their designated later phases.

## Files

- `data/phase4/phase4_focus_summary.csv` contains the eleven native settings and flags the worst.
- `data/phase4/phase3_vs_phase4.csv` contains the quantitative comparison.
- `data/phase4/focus_phase3_vs_phase4.pdf` and `.png` show the focus curves, zero and ±2 mm references, and the two group trajectories.
- `data/phase4/BestStableTrial/` contains the saved trial's dense audit, aperture margins and native spot and focus summary. Other trial subfolders and the contour failure CSVs contain rejected-ray evidence.

The per-trial audit register at `data/phase4/phase4_trial_register.csv` records EFL, focus where tabulated, ray counts, and clearances. The optional follow-on 80/90 mm DLS seed from the already clipped 80 mm candidate evaluated to OpticStudio's invalid-merit penalty at initialization, so it produced no optimized model.
