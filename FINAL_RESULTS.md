# Final characterization

Zoom_Final.zos is a byte-for-byte copy of the accepted Phase 3 checkpoint.
SHA-256 ca426bda531d65f0c4e0aadea11865b9fd547c41c0119c4b252e3f5fd86ba794.

The lens achieves 2.8968x across 11 configurations with the detector fixed at 190.63285 mm.
All 39,930 sampled RGB rays passed, with zero sampled misses, TIR events, vignettes or clear-aperture overruns. Minimum modeled clearance is 0.410 mm and minimum radial reserve is 0.080 mm.
The worst green axial best-focus offset is 4.847 mm in magnitude at 78.392 mm EFL. 7/11 positions are within 2 mm.
The full nominal angular field transmits. The physical detector corner is 24.7487 mm from center. The green chief ray falls short at each anchor.

| Metric | Wide | Middle | Telephoto |
|---|---:|---:|---:|
| Target EFL (mm) | 50 | 100 | 150 |
| Actual EFL (mm) | 51.630 | 101.628 | 149.562 |
| EFL error (%) | 3.260 | 1.628 | -0.292 |
| Working F/# | 6.112 | 12.401 | 17.251 |
| Corner field (deg) | 26.334 | 13.901 | 9.369 |
| Green corner height (mm) | 23.753 | 23.570 | 23.043 |
| Corner shortfall (mm) | 0.996 | 1.179 | 1.705 |
| Focus offset (mm) | -3.776 | 1.358 | -0.097 |
| Center RMS spot (um) | 267.932 | 94.840 | 116.602 |
| Edge RMS spot (um) | 620.117 | 309.824 | 168.035 |
| Corner RMS spot (um) | 723.719 | 903.899 | 209.645 |
| Center tangential MTF at 10 lp/mm | 0.001108 | 0.087992 | 0.076560 |
| Maximum absolute distortion (%) | 7.8832 | 12.4379 | 5.2095 |
| Near-axis blue--red focus separation (mm) | 2.404 | 0.132 | 2.480 |
| Corner lateral color, signed (um) | 519.2 | 529.9 | 314.9 |

The best stable Phase 4 trial reduced the worst offset from 4.847 to 4.709 mm, a 0.138 mm (2.8%) improvement, while reducing clearance from 0.410 to 0.288 mm and radial reserve from 0.080 to 0.049 mm. The five-ring trial reached 4.193 mm but failed 73 sampled rays. Common-aperture expansion recovered the rays with -0.760 mm modeled clearance.

The native anchor outputs, dense rerun and exact prescription exports are under data/final_native. The report tables and figures are rebuilt by scripts/build_final_figures.py.
