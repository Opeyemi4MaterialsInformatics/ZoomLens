# PHYS 5370 zoom project

## Final submission

Zoom_Final.zos is a byte-for-byte copy of the accepted Phase 3 checkpoint. Final_Zoom_Lens_Report.pdf and FINAL_RESULTS.md document the fixed-detector characterization and Phase 4 trade-off.

To reproduce the package, run these scripts from final_submission in order.

    python scripts/export_final_native_results.py
    python scripts/export_final_spot_intercepts.py
    python scripts/validate_dense_rays.py
    python scripts/export_zoom_motion.py
    python scripts/build_final_figures.py

The native exports use licensed OpticStudio and Python.NET. The figure builder also uses NumPy and Matplotlib. Compile main.tex from the latex directory with BibTeX enabled. Save the PDF as Final_Zoom_Lens_Report.pdf and run the PyMuPDF-based cross-check from final_submission.

    python scripts/check_final_submission.py

## Phase 3 focus checkpoint

The current focus checkpoint is `zemax/Zoom_Phase3_Focus5mm_Validated.zos`. See `PHASE3_RESULTS.md` for the full-field validation, real focus comparisons, and remaining requirements. The Phase 1 and Phase 2 reference files remain available below.

## Phase 2 validation checkpoint

The Phase 2 package includes a native, six-element, eleven-configuration RGB design in `zemax/Zoom_Phase2_FocusInterface_Validated.zos`. The two doublets use N-BK7 and N-SF5. The two singlets use N-BK7. The entrance pupil diameter is 8.5 mm. The saved model uses common clear semi-diameters, a fixed rear group, and a fixed detector. The target-angle dense check passed at all eleven settings. The actual corner mapping, real best-focus shifts, and wide-field quality remain limiting. This checkpoint has not been promoted to `Zoom_Final.zos`.

- Native prescription, layouts, spots, MTF, field curvature and color are in `data/phase2/focusinterface_analysis/`.
- Eleven native configurations, motion and focus are tabulated in `data/phase2/focusinterface_motion.csv`.
- Common-aperture geometry and dense ray results are in `data/phase2/Zoom_Phase2_FocusInterface/`.
- Physical corner-height checks are in `data/phase2/focusinterface_coverage.csv`.
- Stages, rejected alternatives and the acceptance record are documented in `DESIGN_CHANGELOG.md`.

The Phase 1 report and its source remain archived in place. The Phase 1 reduced-field input has a byte-identical copy at `zemax/archived_phase1_design.zos`.

### Recheck the Phase 2 checkpoint

```powershell
python scripts/phase2_validate.py zemax/Zoom_Phase2_FocusInterface_Validated.zos --destination data/phase2/recheck
python scripts/zoom_sweep_real.py zemax/Zoom_Phase2_FocusInterface_Validated.zos --out data/phase2/recheck_motion.csv
python scripts/export_final_analysis.py zemax/Zoom_Phase2_FocusInterface_Validated.zos --destination data/phase2/recheck_analysis --sweep data/phase2/recheck_motion.csv
```

### Phase 1 reference

The reduced-field RGB prototype is the best validated checkpoint. The full-field trial is archived as a failed candidate. See the compiled report and design changelog for the limits of the result.

## Reproduce

Run from the project directory with a 64-bit Python environment containing the packages in scripts/requirements.txt. The ZOS-API scripts require a licensed OpticStudio installation. Set ZOS_INSTALL only if the installation is outside the default 2024 R1.03 path. The source designs and native session data are under zemax/.

```powershell
python scripts/optimize_green.py --iterations 110
python scripts/optimize_rgb.py
python scripts/full_field_search.py
python scripts/build_real_zoom.py rgb_fraction Zoom_RGB_Rebuild.zos
python scripts/export_analysis.py zemax/Zoom_RGB_Rebuild.zos data/rgb_candidate
python scripts/make_summary_tables.py data/rgb_candidate
python scripts/zoom_sweep.py
```

Use a new output filename for every design checkpoint. Use the archived export folders to rebuild the delivered report without OpticStudio. If rebuilding with Overleaf, upload the contents of latex/ and select main.tex. Standard native exports use the filename and configuration shown in their headers.

## Final OpticStudio settings

- Sequential lens units in mm, object at infinity, stop at surface 2, EPD 8.5 mm, 20 °C, SCHOTT catalog, real ray aiming.

### Phase 1 reconstruction settings

- MCE THIC surfaces 2, 4, 6 and 8. Surfaces 2/4/6 may vary through the independent two-gap parameterization used in Python. Surface 8 stays at 50.75415 mm in all configurations. Total air between groups stays at 125.87870 mm and each group thickness stays fixed.
- MCE YFIE uses zero-based parameters 1 and 2 for the second and third fields in the installed API. The full-field rows are 19.290 / 9.926 / 6.654 and 26.334 / 13.901 / 9.369 degrees. Field 1 is 0° throughout. The reduced-field prototype uses 39% of the nominal angles. Field offsets are radial with X = 0.
- Optimization Wizard uses RMS, Spot, Centroid, Gaussian Quadrature, three rings and six arms. Explicit CONF 1 / EFFL 50, CONF 2 / EFFL 100, CONF 3 / EFFL 150 pairs each have EFL weight 10. OPD and field settings are recorded in the native reports.
- Use the configuration-specific prescription.csv and raw PrescriptionDataSettings reports for thicknesses, radii, native semi-diameters and first-order readbacks. Batch rays tabulate missed/TIR error codes and vignetting separately.


At the prototype fields the standard ray check used the chief ray, the four cardinal pupil rim points, and four diagonal samples at radius 0.933 pupil units. This is a sampled check. It does not establish continuous pupil or continuous zoom traceability. The native layout tool supplies the cross sections; the vector plots have been regenerated from the archived analyses and batch data.


