# Tracer against Medis: agreement of the geometric features (medis_compare.py)

Baseline. Differences are tracer - Medis. Every value is computed on its own tree by the cohort's functions (tree_features), so the tracer values are those the plaque-free cohort gets; nothing on the tracer side comes from Medis. A pair is compared when both trees give a value. Limits of agreement = bias +- 1.96 SD; 95% intervals from 2000 bootstrap samples of participants. Counts 1-4 shown as <5; statistics only from 5 pairs.

## Flow

| step | participants |
|---|---|
| Medis trees | 600 |
| with a tracer pair | 600 |
| both trees divided | 599 |
| tree not divided | <5 |

## Curvature per artery (average over the stretch both centerlines cover)

Compared only where the Medis artery is full (split_trunks.full_artery, 2026-11-19): along its path the first label of the artery is its proximal segment, the last its distal segment, and the proximal, mid and distal segments all occur. It must also be at least as long as the shortest tracer artery of the same kind with a curvature value in this run (reference_rows): LAD 18.7 mm, LCx 12.1 mm, RCA 14 mm. Rules on the reference only; the tracer side is unchanged.

| artery | Medis artery | reference (full, long enough) | left out, by reason |
|---|---|---|---|
| LAD | 561 | 475 | does not end in the distal segment 78; a segment is missing 6; does not start in the proximal segment <5 |
| LCx | 563 | 478 | does not end in the distal segment 83; does not start in the proximal segment <5 |
| RCA | 582 | 455 | does not end in the distal segment 124; does not start in the proximal segment <5 |

| artery | full Medis artery with a value | tracer value too (share) |
|---|---|---|
| LAD | 475 | 464 (98%) |
| LCx | 478 | 454 (95%) |
| RCA | 455 | 452 (99%) |

The reported comparison (2026-11-25, user): each tree's curvature averaged over the stretch both lines cover, less 5 mm at each end, at least 10 mm (shared_curvature).

| | pairs | bias (95% CI) | SD of differences | lower limit (95% CI) | upper limit (95% CI) | unit |
|---|---|---|---|---|---|---|
| LAD, shared stretch | 424 | 0.00709 (0.00653 to 0.00767) | 0.00608 | -0.00482 (-0.00593 to -0.00372) | 0.019 (0.0177 to 0.0202) | 1/mm |
| LCx, shared stretch | 346 | 0.00487 (0.00424 to 0.00552) | 0.00602 | -0.00692 (-0.00844 to -0.00552) | 0.0167 (0.0146 to 0.0189) | 1/mm |
| RCA, shared stretch | 414 | 0.00372 (0.00329 to 0.00414) | 0.00437 | -0.00485 (-0.00585 to -0.00387) | 0.0123 (0.0111 to 0.0135) | 1/mm |
| all arteries, shared stretch | 1184 | 0.00526 (0.00489 to 0.00563) | 0.0057 | -0.00591 (-0.00664 to -0.00526) | 0.0164 (0.0155 to 0.0174) | 1/mm |
| all arteries, shared stretch, also pairs failing the same-vessel check (sensitivity) | 1326 | 0.00457 (0.00405 to 0.00511) | 0.00929 | -0.0136 (-0.0166 to -0.0109) | 0.0228 (0.0205 to 0.0253) | 1/mm |

For comparison, each tree's whole artery (its own start to its own end, the value the cohort gets). The last row is on exactly the shared-stretch pairs, so its difference to the shared-stretch row comes from the stretch alone.

| | pairs | bias (95% CI) | SD of differences | lower limit (95% CI) | upper limit (95% CI) | unit |
|---|---|---|---|---|---|---|
| LAD, whole artery | 424 | 0.00739 (0.00655 to 0.00828) | 0.00931 | -0.0108 (-0.013 to -0.00867) | 0.0256 (0.0232 to 0.0279) | 1/mm |
| LCx, whole artery | 351 | 0.00503 (0.00366 to 0.00643) | 0.0134 | -0.0213 (-0.0257 to -0.0174) | 0.0313 (0.0271 to 0.0359) | 1/mm |
| RCA, whole artery | 416 | 0.0026 (0.00189 to 0.00326) | 0.00708 | -0.0113 (-0.0133 to -0.00918) | 0.0165 (0.014 to 0.019) | 1/mm |
| all arteries, whole artery | 1191 | 0.00502 (0.00442 to 0.00565) | 0.0103 | -0.0151 (-0.017 to -0.0133) | 0.0251 (0.0233 to 0.0271) | 1/mm |
| all arteries, whole artery, also pairs failing the same-vessel check (sensitivity) | 1370 | 0.00397 (0.00305 to 0.00487) | 0.0168 | -0.029 (-0.0343 to -0.0238) | 0.037 (0.0323 to 0.0414) | 1/mm |
| all arteries, whole artery, the shared-stretch pairs | 1184 | 0.00513 (0.00456 to 0.00571) | 0.00994 | -0.0143 (-0.0159 to -0.0129) | 0.0246 (0.0228 to 0.0265) | 1/mm |

Compared pairs: the same-vessel distance (per pair, the larger 90th percentile of the distances between the two centerlines, both ways) and the stretch both lines cover, in mm and as a share of each tree's whole artery. Median (90th percentile over pairs from 20 pairs).

| artery | pairs | same-vessel distance (mm) | shared stretch, tracer (mm) | shared stretch, Medis (mm) | share of the tracer artery | share of the Medis artery |
|---|---|---|---|---|---|---|
| LAD | 424 | 0.73 (0.96) | 143 (176) | 129 (158) | 99% (100%) | 98% (100%) |
| LCx | 351 | 0.70 (1.00) | 63 (96) | 56 (85) | 89% (100%) | 98% (100%) |
| RCA | 416 | 0.66 (0.93) | 119 (141) | 106 (127) | 100% (100%) | 95% (97%) |
| all arteries | 1191 | 0.69 (0.97) | 113 (162) | 101 (146) | 99% (100%) | 96% (100%) |

## Bifurcation angle (bifurcation_angle.angle_with_reason on each tree)

| | pairs | bias (95% CI) | SD of differences | lower limit (95% CI) | upper limit (95% CI) | unit |
|---|---|---|---|---|---|---|
| LAD-LCx angle | 344 | 1.1 (0.0607 to 2.16) | 10.1 | -18.7 (-20.6 to -16.8) | 20.8 (18.6 to 23.2) | degrees |
| LAD-LCx angle, also pairs failing the same-vessel check (sensitivity) | 504 | 2.2 (0.656 to 3.8) | 17.3 | -31.8 (-36.8 to -26.6) | 36.2 (30 to 42.3) | degrees |

Participants with both trees divided 599; Medis angle 543, tracer angle too 504 (93%). Angle missing, by reason (all divided participants):

| reason | tracer | Medis |
|---|---|---|
| LAD or LCx missing | 15 | <5 |
| no LM label | 30 | 50 |
| no shared O or a daughter under 10 mm | 6 | <5 |

Distance between the tracer's and Medis' bifurcation point O, angles compared: median 0.96 mm, 90th percentile 2.3 mm, 15 (3%) above 5 mm.

## Daughter asymmetry ln(D_LCx / D_LAD) (daughter_ratio.tree_asymmetry on each tree)

| | pairs | bias (95% CI) | SD of differences | lower limit (95% CI) | upper limit (95% CI) | unit |
|---|---|---|---|---|---|---|
| asymmetry | 39 | 0.00871 (-0.0255 to 0.0429) | 0.113 | -0.213 (-0.264 to -0.154) | 0.231 (0.163 to 0.291) | ln ratio |
| abs(a), the model feature | 39 | 0.0208 (-0.00907 to 0.0487) | 0.096 | -0.167 (-0.22 to -0.109) | 0.209 (0.164 to 0.246) | ln ratio |
| LAD diameter | 39 | -0.187 (-0.291 to -0.0929) | 0.325 | -0.824 (-1.08 to -0.572) | 0.449 (0.259 to 0.613) | mm |
| LCx diameter | 39 | -0.16 (-0.206 to -0.116) | 0.15 | -0.454 (-0.539 to -0.371) | 0.135 (0.0251 to 0.225) | mm |
| asymmetry, also pairs failing the same-vessel check (sensitivity) | 60 | 0.00627 (-0.0229 to 0.0364) | 0.121 | -0.232 (-0.28 to -0.174) | 0.244 (0.19 to 0.295) | ln ratio |

Plane cuts of each tree's own lumen surface at 11 depths, 5 to 10 mm from its own O; a daughter counts only when every cut has a diameter. Medis asymmetry 67, tracer asymmetry too 60 (90%). Asymmetry missing, by reason (all divided participants):

| reason | tracer | Medis |
|---|---|---|
| LAD or LCx missing | 15 | <5 |
| a cut without a cross-section | 42 | 468 |
| no LM label | 30 | 49 |
| no lumen surface | 0 | 13 |

Medis lumen exists only where Medis contoured, almost always diseased segments: every participant compared here has plaque at the bifurcation, unlike the plaque-free cohort.

## Same-vessel check (a condition of the main rows above)

Per artery: 90th percentile of the distances between the two centerlines over the stretch both cover, both ways, at most 2 mm, the stretch at least 10 mm. Pairs by reason (share of the artery's pairs):

| artery | missing in Medis | missing in Medis and tracer | missing in tracer | offset > 2 mm | ok | shared stretch < 10 mm |
|---|---|---|---|---|---|---|
| LAD | 35 (6%) | 0 (0%) | 14 (2%) | 60 (10%) | 482 (80%) | 8 (1%) |
| LCx | 32 (5%) | <5 (0%) | 25 (4%) | 110 (18%) | 413 (69%) | 18 (3%) |
| RCA | 8 (1%) | <5 (0%) | <5 (1%) | 41 (7%) | 489 (82%) | 57 (10%) |

Same-vessel pairs, distance (mm), median over pairs of the per-pair median (tracer to Medis) / of the per-pair 90th percentile (both ways), from 10 pairs: LAD 0.37 / 0.73, LCx 0.36 / 0.7, RCA 0.35 / 0.66

Angle and asymmetry: LAD and LCx both same vessel 364 (61%), and within the first 10 mm from O (near_o) 345 (58%) of 599.

## Reliability: measurement error against the spread between people

Same pairs as the main agreement rows above. ICC(C,1) (consistency) ignores a constant bias, which does not change a per-SD odds ratio; ICC(A,1) (absolute agreement) also counts the bias (McGraw and Wong 1996). With no ground truth, Medis is a second error-prone measurement, not the truth; the ICC is the share of the variance between pairs that the two methods agree on.

| | pairs | mean tracer | mean Medis | SD tracer | SD Medis | SD of differences | ICC(C,1) (95% CI) | ICC(A,1) (95% CI) | unit |
|---|---|---|---|---|---|---|---|---|---|
| curvature over the shared stretch, LAD | 424 | 0.0619 | 0.0548 | 0.0197 | 0.0162 | 0.00608 | 0.94 (0.93 to 0.95) | 0.88 (0.86 to 0.89) | 1/mm |
| curvature over the shared stretch, LCx | 346 | 0.0665 | 0.0616 | 0.021 | 0.0197 | 0.00602 | 0.96 (0.94 to 0.97) | 0.93 (0.91 to 0.95) | 1/mm |
| curvature over the shared stretch, RCA | 414 | 0.0543 | 0.0506 | 0.0144 | 0.0132 | 0.00437 | 0.95 (0.93 to 0.96) | 0.92 (0.89 to 0.93) | 1/mm |
| curvature over the shared stretch, all arteries | 1184 | 0.0606 | 0.0553 | 0.0191 | 0.017 | 0.0057 | 0.95 (0.94 to 0.96) | 0.91 (0.9 to 0.92) | 1/mm |
| curvature, whole artery, LAD | 424 | 0.0634 | 0.0561 | 0.02 | 0.0164 | 0.00931 | 0.87 (0.84 to 0.9) | 0.8 (0.77 to 0.84) | 1/mm |
| curvature, whole artery, LCx | 351 | 0.0676 | 0.0626 | 0.0207 | 0.0197 | 0.0134 | 0.78 (0.7 to 0.84) | 0.76 (0.68 to 0.82) | 1/mm |
| curvature, whole artery, RCA | 416 | 0.0545 | 0.0519 | 0.0143 | 0.0122 | 0.00708 | 0.86 (0.82 to 0.89) | 0.84 (0.8 to 0.88) | 1/mm |
| curvature, whole artery, all arteries | 1191 | 0.0616 | 0.0566 | 0.0192 | 0.0167 | 0.0103 | 0.84 (0.81 to 0.86) | 0.81 (0.78 to 0.83) | 1/mm |
| LAD-LCx angle | 344 | 75.6 | 74.5 | 26.9 | 24.6 | 10.1 | 0.92 (0.91 to 0.94) | 0.92 (0.9 to 0.94) | degrees |
| asymmetry a | 39 | -0.0152 | -0.024 | 0.202 | 0.182 | 0.113 | 0.83 (0.69 to 0.9) | 0.83 (0.69 to 0.9) | ln ratio |
| abs(a), the model feature | 39 | 0.164 | 0.143 | 0.116 | 0.113 | 0.096 | 0.65 (0.41 to 0.79) | 0.64 (0.41 to 0.78) | ln ratio |
| LAD diameter | 267 | 3.28 | 3.43 | 0.565 | 0.539 | 0.257 | 0.89 (0.86 to 0.92) | 0.86 (0.82 to 0.89) | mm |
| LCx diameter | 55 | 3.18 | 3.31 | 0.595 | 0.571 | 0.181 | 0.95 (0.92 to 0.97) | 0.93 (0.89 to 0.95) | mm |
