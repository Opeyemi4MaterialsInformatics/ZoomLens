# PHYS 5370 design changelog

All new checkpoints were saved on 2026-12-12. The original files remain untouched. The paraxial and preoptimization copies were verified by SHA-256.

| Checkpoint | Change and merit function | Native EFLs W/M/T (mm) | Native ray and spot observations | Disposition |
|---|---|---|---|---|
| Paraxial baseline | Supplied thin-element design with three zoom configurations | 49.999 / 100.000 / 150.002 | Fixed image at z = 184.584 mm. Native reports and layouts in data/paraxial. | Preserve as first-order reference |
| Real lens v01 | Supplied first finite-thickness N-BK7 conversion. Earlier symmetric variator had a reported surface-4 TIR. | | The starting history records the subsequent G2 rebend. | Archive |
| Real lens preoptimization | Supplied R3 = −25 mm and R4 = +60 mm, with principal-plane-corrected gap table. Loaded prior merit unchanged. | 61.307 / 108.146 / 139.575 | A fresh broader RGB batch found wide and middle off-axis failures and a mixed tele corner. Positive ray codes identify missed surfaces. | Reference for real-glass optimization |
| Green geometry | R3–R6 only, fixed supplied gaps. Green at 12% of target angles. Applied RMS spot/centroid wizard and EFL weight 10. | 64.316 / 117.128 / 156.703 | Native ray results in data/green_geometry. | Geometry checkpoint |
| Green v01 | Released remaining radii and two independent air gaps per configuration. Fixed span derives the third gap. Green at 35% angles. Same native merit settings, value 0.07546. | 50.016 / 100.001 / 149.995 | Native spot and ray details in data/green_zoom. Wide RMS spots 142 / 361 / 518 µm under native chief-ray reporting. | Zoom-restoration checkpoint |
| RGB reduced field | Restored equal-weight 0.4861 / 0.5876 / 0.6563 µm, green primary, increased angle fraction to 39%. Same native merit settings, value 0.29129. | 50.011 / 100.001 / 149.996 | 243/243 sampled rays pass. Wide RMS 526 / 1267 / 1710 µm. Max distortion 21.07% at middle. Higher continuation to 41% produced invalid independent rays and paraxial focus drift. | Keep as reduced-field prototype |
| RGB full-field trial | Independent multi-start spherical search over the same mechanical span, all nominal angles and RGB. Same native merit settings, invalid penalty 9e9. | 54.842 / 99.426 / 150.171 | All 27 sampled wide-corner rays miss surface 2. Remaining sampled rays at nominal angles passed. | Reject as final design |

Native merit values from different field or wavelength settings are not directly comparable. The search geometry was generated in Python and evaluated in standalone OpticStudio. Standard Spot exports use the chief-ray analysis reference. The merit-function spot terms use the centroid. The exported native System/Prescription reports were inspected against the numerical extraction. An interactive GUI pass was not performed.

The reduced-field prototype retains the STOP on surface 1, the fixed rear-group front vertex at z = 135.87870 mm, and detector at z = 190.63285 mm. Its image surface is flat, with its circular semi-diameter set to the square detector's corner radius. The 35 mm square is an evaluation footprint specified through radial field targets. Full-square interception, full-field RGB performance, and continuous mechanical clearance have not been demonstrated. No checkpoint was promoted to Zoom_Final.zos.


## Phase 2 optical development, 2026-12-12 to 2026-12-13

The Phase 1 prototype was copied byte-for-byte to `archived_phase1_design.zos` and `Zoom_Phase2_Start.zos`. The six-element branch starts from that native prescription. Two cemented crown/flint doublets replace the front and compensator singlets. The variator and rear groups remain singlets. The ZOS-API scripts preserve the four-group roles while switching the gap rows to paired negative pickups. These allow two independent mechanical motions while fixing the rear front vertex and image plane.

| Development branch | Result or reason for the next trial |
|---|---|
| N-BK7/N-F2 power-matched seed and fixed-gap DLS | The first native radii-only solution traced at 32%. Its 39% successor had negative edge spacing and was rejected. |
| Spherical gap and thickness continuation | Released paired gaps and reached 40%. Wide flint edge clearance in the compensator then limited expansion. Thickening that flint and the rear singlet raised the green-tested field to 61%. |
| Unconstrained conic test | Reached 46%, but very high fitted conic constants approached the illuminated sag domain. At 50%, an S2 miss persisted after a clear-aperture increase from about 5.62 to 7 mm. The branch was superseded by bounded conics. |
| Deeper compensator with bounded conics | The green branch reached 92%. A wide meridional rim ray missed S2 at 96% and the middle rear-group edge spacing was about 0.067 mm. |
| Stop inside G1 and real ray aiming | With the rear lens thickened and the detector fixed, field increments to 100% gave 243/243 coarse RGB passes at the three anchors at a 10 mm entrance pupil. Dense testing exposed two wide ray misses and -18.68 mm clearance with common physical apertures. |
| N-SF5 glass alternative | The 8.5 mm pupil branch gave 10,890/10,890 dense rays at the three nominal fields, with common-aperture clearance -3.68 mm. The chief rays also underfilled the detector and the 60 to 90 mm native sweep failed. |
| Joint eleven-configuration native DLS | Used actual EFFL, paraxial and real-ray focus, geometric RMS spots, color, mapping and edge terms. The first joint branch reached 86% with 39,930/39,930 dense rays, and positive common-aperture edge clearance. Releasing bounded fourth-order asphere terms opened a second continuation branch. |

The archived failed trial's wide-corner miss was localized by native batch traces to S2. For its green chief ray, the projected vertex-plane height was 1.223 mm against a 6.128 mm semi-diameter, and the spherical intersection discriminant was positive. In the later 50% conic branch, direct expansion of S2's clear semi-diameter did not clear the miss. These tests rule out a simple clear-aperture enlargement as a demonstrated fix. They do not identify a unique cause for every miss. The stop and aiming changes were evaluated as an optical redesign, with the resulting full-angle anchor traces tested independently.

See `data/phase2/stages.jsonl` for native merit values, EFL, focus, clearance, ray outcomes and spot sizes at every recorded stage. Native layouts are in `data/phase2/layouts/`. The raw wide-corner diagnostic CSV includes the preceding ray position and direction and the failing semi-diameter.

### Phase 2 acceptance record

`Zoom_Phase2_FocusInterface_Validated.zos` is the best retained full-angle checkpoint. The selected groups are a positive N-BK7/N-SF5 front doublet, a negative N-BK7 variator, a positive N-BK7/N-SF5 compensator, and a positive N-BK7 rear singlet. The entrance pupil is 8.5 mm. Selected surfaces use bounded conic or fourth-order aspheric terms. The stop is on surface 2 with real ray aiming. The native DLS search used the same optical prescription at eleven mechanically linked EFL settings. The last bounded stop-interface change was a -0.25 change in S2 conic, tested after DLS against the complete dense grid.

| Acceptance item | Native checkpoint result |
|---|---|
| Ray transmission at the nominal center, edge, corner and intervening fields | 39,930/39,930 RGB samples pass over eleven configurations. No sampled miss, TIR, or vignetting was reported. |
| Structural clearance | Fixed common clear semi-diameters with 0.12 mm radial allowance over the traced requirement. Minimum modeled spherical/conic/aspheric edge spacing 0.377 mm. Minimum actual intergroup air gap 0.616 mm. Checks cover the optical envelopes at the eleven settings. |
| First-order zoom | 50.434 / 100.026 / 149.763 mm at the anchors, 2.969×; OpticStudio prescription text agrees with extraction. |
| Fixed detector and stationary rear group | Detector at 190.63285 mm from the front datum at all eleven configurations. Rear-group front vertex at 135.87870 mm. |
| Anchor nominal corners | 26.334°, 13.901°, and 9.369° tested in native RGB. |
| Physical image height | Nominal green corner chief rays reach 23.380 / 23.586 / 23.294 mm against a 24.7487 mm target. Extending the field at the frozen common apertures found a telephoto mapping at 10.291° with 363/363 sampled rays, but found no bracket for the wide or middle green chief ray up to 115% of nominal. |
| Real-focus behavior | Axial green least-RMS image-plane offsets calculated from native real-ray heights and image-space slopes range from -11.33 to +3.15 mm. W/M/T offsets are -6.96 / +0.50 / -11.33 mm. Native paraxial LONA is separately tabulated. |
| Native image quality | Center RMS radii 474.8 / 81.4 / 256.0 µm; corner RMS radii 684.1 / 604.3 / 328.0 µm. Center FFT MTF at 10 lp/mm 0.000893 / 0.099646 / 0.123041; wide was rerun at 1024 pupil samples per dimension. Maximum native distortion 10.36%. |
| Delivery | Native analysis text, CSVs, layouts, spots, FFT MTF, field curvature/distortion, longitudinal/lateral color and motion plots are under `data/phase2/focusinterface_analysis/`. The Phase 1 LaTeX and PDF were kept as the archived report. |

The rear singlet initially showed negative clearance when its physical semi-diameters were held common across the zoom, even though each native configuration separately traced. Thickening and freezing its profile protected that clearance during final DLS. The compensator flint thickness and its rear profiles received the same protection. A bounded stop-interface grid then cleared the remaining sampled red-ray miss at 70 mm. Both paraxial and real focus confirm that holding the detector mechanically fixed does not guarantee an in-focus detector image. Wide MTF and the underfilled image corners remain the limiting optical requirements after the tested redesigns. The evidence is specific to these six-element prescriptions and trials. No design was promoted to `Zoom_Final.zos`.

A final native Moore-Elliott contrast trial at 10 lp/mm retained the eleven nominal fields in the coarse grid. The dense grid caught one S2 miss at 70 mm, and the spot sizes and image heights were essentially unchanged. That branch was rejected in favor of the checkpoint above.

## Phase 3

Phase 3 has a full-angle, dense-ray-validated green focus checkpoint with a worst focus error of 4.847 mm and the fixed physical detector unchanged. See `PHASE3_RESULTS.md` for the staged motion and native DLS tests, the retained design, and the remaining optical limits.

## Phase 4

The localized motion and bounded G2/G3 trials are documented in `PHASE4_RESULTS.md`. The best zero-failure trial reached 4.709 mm worst green focus error with positive modeled clearance. The accepted Phase 3 design remains the reference because this gain was small and reduced clearance. The final-report and subsequent optical-optimization phases remain open.

## Final characterization

The Phase 3 validated model was selected as the final design because subsequent Phase 4 optimization produced insufficient focus improvement relative to the associated loss of clearance and robustness. Zoom_Final.zos is the byte-identical Phase 3 model. Final native results were rerun from that file and checked against the saved Phase 3 data. The Phase 1 report is archived under archive/phase1_report.
