# Study cohort: every number of sec:results-cohort (cohort_tables.py)

Plaque-free baseline; FU whole-scan quality flag; pruned BL tracer files; complete cases in both models. Counts 1-4 shown as <5 with their percentage kept; means from 5 values. Rules in the script header.

## 1. Flow (fig:results-flow)

| step | participants |
|---|---|
| BL participants | 1801 |
| plaque at baseline | 724 |
| plaque-free at baseline | 1077 |
| follow-up image quality too low (or no FU row) | 75 |
| follow-up scan gradable | 1002 |
| no tracer centerlines | <5 |
| analysed cohort | 999 |

| analysed cohort | value |
|---|---|
| developed plaque, n (%) | 449 (44.9) |
| developed plaque: outcome missing (all segments ungraded) | 0 |
| follow-up, years, median (IQR) | 10.1 (9.7 to 12.8) |
| curvature model: participants | 962 |
| curvature model: segments | 7884 |
| curvature model: segments with plaque | 820 |
| left out of the curvature model: no curvature in any segment | <5 |
| bifurcation model: participants | 796 |
| bifurcation model: plaque in the proximal LAD or LCx | 234 |
| left out of the bifurcation model: no asymmetry | 176 |
| left out of the bifurcation model: no angle | 120 |

## 2. Missing values (tab:results-missing)

Developed plaque, % (k/n), among those kept and those left out, on the outcome of the model.

| left out | outcome | n left out | kept | left out |
|---|---|---|---|---|
| Follow-up image quality too low | - | 75 | 44.9 (449/999) | not graded |
| No tracer centerlines | any segment | <5 | 44.9 (449/999) |  |
| Missing risk factor or follow-up | any segment | 33 | 44.6 (431/966) | 54.5 (18/33) |
| No bifurcation angle | proximal LAD or LCx | 115 | 29.7 (253/851) | 25.2 (29/115) |
| No LAD/LCx asymmetry | proximal LAD or LCx | 170 | 29.4 (234/796) | 28.2 (48/170) |
| No curvature: Proximal LAD | same segment | 85 | 26.7 (235/881) | 17.6 (15/85) |
| No curvature: Mid LAD | same segment | 43 | 19.0 (175/923) | 11.6 (5/43) |
| No curvature: Distal LAD | same segment | 49 | 7.9 (72/917) | 8.2 (<5/49) |
| No curvature: Proximal LCx | same segment | 223 | 10.1 (75/743) | 5.8 (13/223) |
| No curvature: Mid LCx | same segment | 129 | 3.5 (29/837) | 5.4 (7/129) |
| No curvature: Distal LCx | same segment | 173 | 1.4 (11/793) | 0.6 (<5/173) |
| No curvature: Proximal RCA | same segment | 39 | 8.6 (80/927) | 10.3 (<5/39) |
| No curvature: Mid RCA | same segment | 25 | 11.8 (111/941) | 12.0 (<5/25) |
| No curvature: Distal RCA | same segment | 44 | 3.5 (32/922) | 11.4 (5/44) |

Segments without an FU grade in the analysed cohort (no outcome, not in the curvature model):

| segment | n |
|---|---|
| Proximal LAD | 0 |
| Mid LAD | 0 |
| Distal LAD | 0 |
| Proximal LCx | 0 |
| Mid LCx | 0 |
| Distal LCx | 0 |
| Proximal RCA | 0 |
| Mid RCA | 0 |
| Distal RCA | 0 |

Reasons for a missing feature (analysed cohort):

| feature | reason | participants |
|---|---|---|
| angle | no LM label | 66 |
| angle | LAD or LCx missing | 35 |
| angle | no shared O or a daughter under 10 mm | 16 |
| angle | error:KeyError | <5 |
| asymmetry | a cut without a cross-section | 72 |
| asymmetry | no LM label | 66 |
| asymmetry | LAD or LCx missing | 35 |
| asymmetry | error:KeyError | <5 |
| curvature LAD (a segment missing) | fewer than two profile points | 67 |
| curvature LAD (a segment missing) | artery missing | 33 |
| curvature LAD (a segment missing) | error:KeyError | <5 |
| curvature LCx (a segment missing) | fewer than two profile points | 233 |
| curvature LCx (a segment missing) | artery missing | 65 |
| curvature LCx (a segment missing) | error:KeyError | <5 |
| curvature RCA (a segment missing) | fewer than two profile points | 42 |
| curvature RCA (a segment missing) | error:KeyError | <5 |
| curvature RCA (a segment missing) | artery missing | <5 |

## 3. Participant characteristics (tab:results-characteristics)

|  | developed plaque | did not develop plaque | excluded, image quality |
|---|---|---|---|
| n | 449 | 550 | 75 |
| Age, years, mean (SD) | 55.0 (7.6) | 52.1 (7.0) | 53.2 (7.7) |
| Men, n (%) | 213 (47.4) | 154 (28.0) | 28 (37.3) |
| Current smoking, n (%) | 48 (10.7) | 40 (7.3) | 5 (6.7) |
| Systolic blood pressure, mmHg, mean (SD) | 135 (16) | 128 (17) | 133 (17) |
| Total cholesterol, mmol/L, mean (SD) | 5.4 (1.0) | 5.2 (1.0) | 5.4 (1.1) |
| HDL cholesterol, mmol/L, mean (SD) | 1.5 (0.5) | 1.6 (0.5) | 1.6 (0.5) |
| Follow-up, years, median (IQR) | 10.2 (9.7 to 13.0) | 10.0 (9.6 to 12.1) | 10.2 (9.7 to 13.5) |
| Dominance right, n (%) | 363 (81.4) | 454 (83.0) | 62 (82.7) |
| Dominance co-dominant, n (%) | 35 (7.8) | 44 (8.0) | 5 (6.7) |
| Dominance left, n (%) | 48 (10.8) | 49 (9.0) | 8 (10.7) |
| missing values (any row) | 18 | 15 | <5 |

## 4. Where plaque developed (tab:results-location)

n (% of the 449 in the analysed cohort who developed plaque).

| artery | Proximal | Mid | Distal | any segment |
|---|---|---|---|---|
| LAD | 258 (57.5) | 187 (41.6) | 81 (18.0) | 360 (80.2) |
| LCx | 94 (20.9) | 36 (8.0) | 12 (2.7) | 120 (26.7) |
| RCA | 86 (19.2) | 120 (26.7) | 40 (8.9) | 181 (40.3) |

|  | n (%) |
|---|---|
| LAD, LCx or RCA | 420 (93.5) |
| LM or side branch only | 29 (6.5) |
| proximal LAD or proximal LCx (bifurcation outcome) | 292 (65.0) |
| mild or worse (sensitivity outcome) | 210 (46.8) |

## 5. Geometric features (tab:results-features)

The 999 participants of the analysed cohort.

| feature | available | mean (SD) | median (IQR) |
|---|---|---|---|
| Bifurcation angle, degrees | 879 | 69.4 (28.9) | 65.5 (48.1 to 88.3) |
| abs(a) | 823 | 0.173 (0.160) | 0.127 (0.063 to 0.227) |
| a = ln(D_LCx / D_LAD) | 823 | -0.074 (0.224) | -0.060 (-0.188 to 0.064) |
| Curvature Proximal LAD, 1e-3/mm | 911 | 55.5 (23.8) | 49.9 (40.1 to 65.1) |
| Curvature Mid LAD, 1e-3/mm | 954 | 53.3 (25.5) | 46.5 (36.7 to 63.3) |
| Curvature Distal LAD, 1e-3/mm | 946 | 76.9 (33.5) | 69.8 (50.5 to 99.8) |
| Curvature Proximal LCx, 1e-3/mm | 771 | 75.5 (35.7) | 67.8 (51.8 to 89.4) |
| Curvature Mid LCx, 1e-3/mm | 867 | 71.1 (34.1) | 60.3 (47.4 to 84.8) |
| Curvature Distal LCx, 1e-3/mm | 823 | 71.2 (35.3) | 62.1 (46.1 to 87.3) |
| Curvature Proximal RCA, 1e-3/mm | 960 | 60.1 (26.5) | 54.7 (40.7 to 74.1) |
| Curvature Mid RCA, 1e-3/mm | 974 | 51.9 (24.9) | 46.7 (36.9 to 59.3) |
| Curvature Distal RCA, 1e-3/mm | 954 | 50.2 (22.8) | 44.9 (36.6 to 57.5) |
