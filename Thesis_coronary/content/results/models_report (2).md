<!-- run_all.sh, 2026-12-11. Outcome: any plaque (minimal or worse). -->

# Association models (Methods §Statistical Analysis)

Aggregates only; counts 1-4 shown as <5. Logit link. Script sha256 493f1c415cad.

Outcome: any plaque (minimal or worse) at follow-up. Adjusted for: the six risk factors and log follow-up.

## Participants and events

| model | outcome | participants | rows | events (rows) | participants with the outcome |
|---|---|---|---|---|---|
| bifurcation | minimal or worse | 797 | 797 | 213 | 213 |
| curvature | minimal or worse | 954 | 7638 | 737 | 347 |

Follow-up of zero or less left out: bifurcation 0, curvature 0 participants.

Segment rows of the curvature model with the outcome, per segment (for the per-artery or per-segment question; a segment without events has no estimable intercept):

| segment | rows | minimal or worse |
|---|---|---|
| Proximal LAD | 833 | 202 |
| Mid LAD | 875 | 160 |
| Distal LAD | 869 | 63 |
| Proximal LCx | 715 | 65 |
| Mid LCx | 805 | 28 |
| Distal LCx | 765 | 10 |
| Proximal RCA | 923 | 76 |
| Mid RCA | 935 | 101 |
| Distal RCA | 918 | 32 |

## Main models

### Bifurcation model

| term | base OR (95% CI) | extended OR (95% CI) |
|---|---|---|
| age (per SD) | 1.46 (1.17 to 1.82) | 1.45 (1.17 to 1.81) |
| systolic blood pressure (per SD) | 1.09 (0.89 to 1.33) | 1.09 (0.89 to 1.34) |
| total cholesterol (per SD) | 1.20 (1.01 to 1.44) | 1.20 (1.00 to 1.43) |
| HDL cholesterol (per SD) | 0.99 (0.83 to 1.19) | 1.00 (0.83 to 1.20) |
| male | 1.74 (1.21 to 2.50) | 1.69 (1.16 to 2.45) |
| current smoking | 1.06 (0.58 to 1.92) | 1.05 (0.58 to 1.92) |
| log follow-up | 3.53 (1.27 to 9.83) | 3.60 (1.29 to 10.06) |
| angle (per SD) |  | 1.08 (0.91 to 1.28) |
| |a| (per SD) |  | 1.05 (0.89 to 1.24) |
| coefficients | 8 | 10 |
| log-likelihood (converged) | -433.38 (True) | -432.75 (True) |

**Bifurcation model, extended vs base: LR = 1.27, q = 2, p = 0.53.**

Wald p per feature (secondary to the joint LR test, not prespecified tests): angle (per SD) p = 0.373, |a| (per SD) p = 0.59.

### Curvature model

| term | base OR (95% CI) | extended OR (95% CI) |
|---|---|---|
| age (per SD) | 1.84 (1.48 to 2.28) | 1.86 (1.50 to 2.31) |
| systolic blood pressure (per SD) | 1.29 (1.06 to 1.56) | 1.29 (1.06 to 1.57) |
| total cholesterol (per SD) | 1.19 (1.01 to 1.42) | 1.20 (1.01 to 1.43) |
| HDL cholesterol (per SD) | 0.88 (0.73 to 1.05) | 0.88 (0.73 to 1.06) |
| male | 2.51 (1.76 to 3.59) | 2.51 (1.75 to 3.58) |
| current smoking | 1.14 (0.63 to 2.07) | 1.15 (0.64 to 2.08) |
| log follow-up | 11.07 (4.02 to 30.49) | 11.16 (4.05 to 30.75) |
| curvature (per SD) |  | 0.87 (0.78 to 0.98) |
| SD of the random intercept s | 1.70 (1.50 to 1.92) | 1.69 (1.50 to 1.91) |
| coefficients | 16 | 17 |
| log-likelihood (converged) | -1842.21 (True) | -1839.42 (True) |

**Curvature model, extended vs base: LR = 5.59, q = 1, p = 0.018.**

Quadrature check, extended curvature model, 30 vs 60 nodes: max |Δβ| 1.8e-04, |Δs| 2.7e-05, |Δ log-lik| 4.5e-04.

## Model checks of the extended main models

Linearity: nonlinear term of a restricted cubic spline (knots at the 10th, 50th and 90th percentiles) added to one continuous covariate at a time, LR test against the extended model (q = 1). Collinearity: variance inflation factor (VIF).

### Bifurcation model

| covariate | spline LR (q = 1) | p | converged | VIF |
|---|---|---|---|---|
| age (per SD) | 1.04 | 0.309 | True | 1.77 |
| systolic blood pressure (per SD) | 0.02 | 0.901 | True | 1.62 |
| total cholesterol (per SD) | 0.13 | 0.721 | True | 1.21 |
| HDL cholesterol (per SD) | 0.24 | 0.624 | True | 1.31 |
| male |  | |  | 1.25 |
| current smoking |  | |  | 1.07 |
| log follow-up | 5.16 | 0.0231 | True | 1.05 |
| angle (per SD) | 0.26 | 0.613 | True | 1.10 |
| |a| (per SD) | 0.92 | 0.338 | True | 1.04 |

### Curvature model

| covariate | spline LR (q = 1) | p | converged | VIF |
|---|---|---|---|---|
| age (per SD) | 0.01 | 0.915 | True | 1.71 |
| systolic blood pressure (per SD) | 2.33 | 0.127 | True | 1.55 |
| total cholesterol (per SD) | 0.72 | 0.397 | True | 1.19 |
| HDL cholesterol (per SD) | 0.02 | 0.898 | True | 1.30 |
| male |  | |  | 1.21 |
| current smoking |  | |  | 1.07 |
| log follow-up | 2.85 | 0.0912 | True | 1.05 |
| curvature (per SD) | 3.27 | 0.0705 | True | 1.03 |

## Secondary: curvature by artery

| term | artery OR (95% CI) |
|---|---|
| age (per SD) | 1.87 (1.50 to 2.31) |
| systolic blood pressure (per SD) | 1.29 (1.06 to 1.57) |
| total cholesterol (per SD) | 1.20 (1.01 to 1.42) |
| HDL cholesterol (per SD) | 0.88 (0.74 to 1.06) |
| male | 2.49 (1.74 to 3.56) |
| current smoking | 1.15 (0.64 to 2.09) |
| log follow-up | 11.28 (4.09 to 31.13) |
| curvature LAD (per SD) | 0.84 (0.72 to 0.98) |
| curvature LCx (per SD) | 0.78 (0.59 to 1.02) |
| curvature RCA (per SD) | 0.98 (0.82 to 1.17) |
| SD of the random intercept s | 1.70 (1.50 to 1.92) |
| coefficients | 19 |
| log-likelihood (converged) | -1838.16 (True) |

Estimates only, no test.

## Secondary: Mundlak split of curvature

| term | mundlak OR (95% CI) |
|---|---|
| age (per SD) | 1.89 (1.52 to 2.35) |
| systolic blood pressure (per SD) | 1.29 (1.06 to 1.57) |
| total cholesterol (per SD) | 1.21 (1.02 to 1.43) |
| HDL cholesterol (per SD) | 0.89 (0.74 to 1.07) |
| male | 2.48 (1.73 to 3.54) |
| current smoking | 1.14 (0.63 to 2.06) |
| log follow-up | 11.18 (4.06 to 30.80) |
| curvature, person mean (per SD) | 0.76 (0.56 to 1.03) |
| curvature, deviation from person mean (per SD) | 0.89 (0.79 to 1.01) |
| SD of the random intercept s | 1.69 (1.50 to 1.91) |
| coefficients | 18 |
| log-likelihood (converged) | -1838.91 (True) |

Between- and within-participant odds ratios; estimates only, no test.

## Curvature profile models

FPCA of the curves of each LAD and RCA segment (each shifted by its own mean; K = 3); logistic GLM, base = intercept + six risk factors + log follow-up + the segment's average curvature (per SD), extended = base + the K scores (per SD). The joint LR test (q = K) is the test of the model; the Wald p of each score are secondary. beta(t) with a 95% band that holds at all t together (eigenfunctions held fixed). Stability: median over 200 bootstrap samples of the largest |cos| with a component of the sample; stable when at least 0.9.

### Proximal LAD

Participants 599, with the outcome (minimal or worse) in the segment 159.

Left out of the model (tab:results-missing): segment rows with a graded outcome, the risk factors and follow-up > 0 but no curve; with the outcome in the segment, % (k/n).

|  | n left out | kept | left out |
|---|---|---|---|
| no curve | 363 | 26.5 (159/599) | 18.5 (67/363) |
|   under 10 mm or fewer than 5 profile points | 234 |  |  |
|   no curvature in the segment | 129 |  |  |

**Proximal LAD profile model, extended vs base: LR = 11.39, q = 3, p = 0.00979.**

| component | FVE, % | stability, median |cos| | stable | OR per SD (95% CI) | Wald p |
|---|---|---|---|---|---|
| 1 | 35.0 | 1.00 | yes | 1.12 (0.92 to 1.37) | 0.262 |
| 2 | 21.1 | 0.98 | yes | 0.81 (0.67 to 1.00) | 0.0461 |
| 3 | 12.1 | 0.98 | yes | 0.79 (0.65 to 0.97) | 0.0227 |

beta(t): the band lies above zero for t 0.27 to 0.47; below zero for t 0.78 to 0.82, and contains zero elsewhere.

### Mid LAD

Participants 782, with the outcome (minimal or worse) in the segment 150.

Left out of the model (tab:results-missing): segment rows with a graded outcome, the risk factors and follow-up > 0 but no curve; with the outcome in the segment, % (k/n).

|  | n left out | kept | left out |
|---|---|---|---|
| no curve | 180 | 19.2 (150/782) | 14.4 (26/180) |
|   under 10 mm or fewer than 5 profile points | 93 |  |  |
|   no curvature in the segment | 87 |  |  |

**Mid LAD profile model, extended vs base: LR = 8.37, q = 3, p = 0.0389.**

| component | FVE, % | stability, median |cos| | stable | OR per SD (95% CI) | Wald p |
|---|---|---|---|---|---|
| 1 | 28.8 | 0.99 | yes | 0.91 (0.74 to 1.12) | 0.363 |
| 2 | 16.5 | 0.98 | yes | 0.76 (0.62 to 0.94) | 0.0101 |
| 3 | 11.4 | 0.96 | yes | 0.89 (0.73 to 1.08) | 0.247 |

beta(t): the band contains zero along the whole segment.

## Added predictive value (cross-validation)

10-fold cross-validation split by participant, stratified on the participant outcome, repeated 50 times (seeds 0..49); standardisation and fits on the training folds only; the same folds for base and extended. Measures on the held-out risks of all folds together; means over the repeats, the difference extended - base an estimate, not a test. Calibration intercept: logit(risk) as an offset.

### Bifurcation model

Risk per participant; C over all pairs of participants.

| measure | base | extended | extended - base |
|---|---|---|---|
| calibration slope | 0.853 | 0.818 | -0.0356 |
| calibration intercept | -0.001 | -0.001 | +0.0002 |
| Brier score | 0.1852 | 0.1859 | +0.0007 |
| C | 0.658 | 0.651 | -0.0069 |

### Curvature model

Risk per segment, averaged over the random intercept (the held-out participant's is unknown). C pooled over the pairs of the same segment in two participants. Calibration and Brier score over all segment rows.

| measure | base | extended | extended - base |
|---|---|---|---|
| calibration slope | 0.970 | 0.968 | -0.0027 |
| calibration intercept | -0.010 | -0.010 | +0.0005 |
| Brier score | 0.0777 | 0.0776 | -0.0001 |
| C | 0.710 | 0.710 | +0.0003 |

### Proximal LAD curvature profile model

Risk per participant; C over all pairs of participants. The FPCA (mean curve, K components, score SDs) refitted in each training fold with K fixed; held-out curves scored on the training components.

| measure | base | extended | extended - base |
|---|---|---|---|
| calibration slope | 0.804 | 0.776 | -0.0279 |
| calibration intercept | -0.001 | -0.000 | +0.0011 |
| Brier score | 0.1846 | 0.1825 | -0.0020 |
| C | 0.657 | 0.663 | +0.0061 |

### Mid LAD curvature profile model

Risk per participant; C over all pairs of participants. The FPCA (mean curve, K components, score SDs) refitted in each training fold with K fixed; held-out curves scored on the training components.

| measure | base | extended | extended - base |
|---|---|---|---|
| calibration slope | 0.883 | 0.855 | -0.0280 |
| calibration intercept | -0.002 | -0.001 | +0.0008 |
| Brier score | 0.1408 | 0.1407 | -0.0001 |
| C | 0.726 | 0.729 | +0.0038 |
Forest plots: association_forest.pdf (main models), cross_sectional.pdf; severity.pdf, cross_sectional_severity.pdf.

## Severity: geometry and the grade of plaque at follow-up (sec:method-secondary)

Aggregates only; counts 1-4 shown as <5. Script sha256 02a4a518a282. Plaque-free cohort, rows of the main models. Partial proportional odds (cumulative logit, the geometry with its own OR at each cut point), OR per SD > 1: a higher grade. Bifurcation: worst grade of the pLAD and pLCx, one row per participant. Curvature: grade per segment, person random intercept (OR conditional on it).

### Rows per grade

| model | participants | none | minimal | mild | moderate or worse |
|---|---|---|---|---|---|
| bifurcation | 797 | 584 | 142 | 62 | 9 |
| curvature | 954 | 6901 | 501 | 196 | 40 |

### Odds ratios per SD (Wald 95% CI)

Partial proportional odds: the OR at each cut point. Proportional odds, for comparison: one OR over all cut points.

| model | term | at minimal or worse | at mild or worse | at moderate or worse | proportional odds (comparison) |
|---|---|---|---|---|---|
| bifurcation | angle (per SD) | 1.08 (0.92 to 1.29) | 0.88 (0.68 to 1.14) | 1.88 (0.95 to 3.72) | 1.06 (0.90 to 1.25) |
| bifurcation | |a| (per SD) | 1.05 (0.89 to 1.24) | 1.24 (1.01 to 1.53) | 1.86 (1.14 to 3.03) | 1.09 (0.93 to 1.28) |
| curvature | curvature (per SD) | 0.88 (0.78 to 0.98) | 0.83 (0.70 to 0.99) | 0.46 (0.28 to 0.78) | 0.86 (0.78 to 0.96) |

### Likelihood ratio tests

| model | test | LR | q | p |
|---|---|---|---|---|
| bifurcation | geometry, partial proportional odds vs risk factors | 13.33 | 6 | 0.038 |
| bifurcation | proportional odds of the geometry (partial vs proportional) | 11.47 | 4 | 0.022 |
| bifurcation | warning: partial proportional odds fit: P(moderate or worse) above P(mild or worse) in 8 rows (largest excess 2.6e-01) |  |  |  |
| curvature | geometry, partial proportional odds vs risk factors | 13.59 | 3 | 0.004 |
| curvature | proportional odds of the geometry (partial vs proportional) | 6.51 | 2 | 0.039 |

Curvature model: SD of the person random intercept 1.67.

## Cross-sectional and longitudinal designs side by side (sec:method-secondary)

Aggregates only; counts 1-4 shown as <5. Script sha256 02a4a518a282. Outcome any plaque (minimal or worse): in the same BL scan (cross-sectional) or at FU in the plaque-free cohort (longitudinal, the main models). Adjusted for the six risk factors; log follow-up in the longitudinal models only. Each design standardised over its own rows. In the cross-sectional rows the geometry is measured on the scan that holds the plaque.

### Participants and events

| design | model | participants | rows | rows with plaque |
|---|---|---|---|---|
| Longitudinal: plaque-free at baseline, plaque at follow-up | bifurcation | 797 | 797 | 213 |
| Longitudinal: plaque-free at baseline, plaque at follow-up | curvature | 954 | 7638 | 737 |
| Cross-sectional: plaque in the baseline scan | bifurcation | 1232 | 1232 | 325 |
| Cross-sectional: plaque in the baseline scan | curvature | 1470 | 11864 | 1166 |

### Odds ratios per SD (Wald 95% CI)

| model | term | Longitudinal: plaque-free at baseline, plaque at follow-up | Cross-sectional: plaque in the baseline scan |
|---|---|---|---|
| bifurcation | angle (per SD) | 1.08 (0.91 to 1.28) | 1.11 (0.96 to 1.28) |
| bifurcation | |a| (per SD) | 1.05 (0.89 to 1.24) | 1.12 (0.98 to 1.29) |
| curvature | curvature (per SD) | 0.87 (0.78 to 0.98) | 1.00 (0.90 to 1.11) |

### Likelihood ratio tests (geometry against the risk factors)

| model | Longitudinal: plaque-free at baseline, plaque at follow-up | Cross-sectional: plaque in the baseline scan |
|---|---|---|
| main bifurcation | LR 1.27, q = 2, p = 0.530 | LR 5.22, q = 2, p = 0.073 |
| main curvature | LR 5.59, q = 1, p = 0.018 | LR 0.00, q = 1, p = 0.993 |

### Severity: partial proportional odds on the grade in both designs

Grade none < minimal < mild < moderate or worse, in the same BL scan (cross-sectional) or at FU (longitudinal, as severity.md). The models of the tables above with the grade as the outcome. OR per SD > 1: a higher grade.

#### Rows per grade

| design | model | participants | none | minimal | mild | moderate or worse |
|---|---|---|---|---|---|---|
| Longitudinal: plaque-free at baseline, plaque at follow-up | bifurcation | 797 | 584 | 142 | 62 | 9 |
| Longitudinal: plaque-free at baseline, plaque at follow-up | curvature | 954 | 6901 | 501 | 196 | 40 |
| Cross-sectional: plaque in the baseline scan | bifurcation | 1232 | 907 | 179 | 129 | 17 |
| Cross-sectional: plaque in the baseline scan | curvature | 1470 | 10698 | 674 | 426 | 66 |

#### Odds ratios per SD (Wald 95% CI)

Partial proportional odds: the OR at each cut point. Proportional odds, for comparison: one OR over all cut points.

| design | model | term | at minimal or worse | at mild or worse | at moderate or worse | proportional odds (comparison) |
|---|---|---|---|---|---|---|
| Longitudinal: plaque-free at baseline, plaque at follow-up | bifurcation | angle (per SD) | 1.08 (0.92 to 1.29) | 0.88 (0.68 to 1.14) | 1.88 (0.95 to 3.72) | 1.06 (0.90 to 1.25) |
| Longitudinal: plaque-free at baseline, plaque at follow-up | bifurcation | |a| (per SD) | 1.05 (0.89 to 1.24) | 1.24 (1.01 to 1.53) | 1.86 (1.14 to 3.03) | 1.09 (0.93 to 1.28) |
| Longitudinal: plaque-free at baseline, plaque at follow-up | curvature | curvature (per SD) | 0.88 (0.78 to 0.98) | 0.83 (0.70 to 0.99) | 0.46 (0.28 to 0.78) | 0.86 (0.78 to 0.96) |
| Cross-sectional: plaque in the baseline scan | bifurcation | angle (per SD) | 1.10 (0.95 to 1.27) | 1.07 (0.88 to 1.29) | 1.25 (0.79 to 1.98) | 1.09 (0.95 to 1.26) |
| Cross-sectional: plaque in the baseline scan | bifurcation | |a| (per SD) | 1.13 (0.99 to 1.30) | 1.22 (1.01 to 1.48) | 1.75 (1.19 to 2.58) | 1.16 (1.01 to 1.33) |
| Cross-sectional: plaque in the baseline scan | curvature | curvature (per SD) | 1.01 (0.92 to 1.11) | 1.16 (1.03 to 1.31) | 1.27 (0.96 to 1.68) | 1.05 (0.96 to 1.15) |

#### Likelihood ratio tests

| design | model | test | LR | q | p |
|---|---|---|---|---|---|
| Longitudinal: plaque-free at baseline, plaque at follow-up | bifurcation | geometry, partial proportional odds vs risk factors | 13.33 | 6 | 0.038 |
| Longitudinal: plaque-free at baseline, plaque at follow-up | bifurcation | proportional odds of the geometry (partial vs proportional) | 11.47 | 4 | 0.022 |
| Longitudinal: plaque-free at baseline, plaque at follow-up | bifurcation | warning: partial proportional odds fit: P(moderate or worse) above P(mild or worse) in 8 rows (largest excess 2.6e-01) |  |  |  |
| Longitudinal: plaque-free at baseline, plaque at follow-up | curvature | geometry, partial proportional odds vs risk factors | 13.59 | 3 | 0.004 |
| Longitudinal: plaque-free at baseline, plaque at follow-up | curvature | proportional odds of the geometry (partial vs proportional) | 6.51 | 2 | 0.039 |
| Cross-sectional: plaque in the baseline scan | bifurcation | geometry, partial proportional odds vs risk factors | 11.70 | 6 | 0.069 |
| Cross-sectional: plaque in the baseline scan | bifurcation | proportional odds of the geometry (partial vs proportional) | 4.87 | 4 | 0.301 |
| Cross-sectional: plaque in the baseline scan | curvature | geometry, partial proportional odds vs risk factors | 8.89 | 3 | 0.031 |
| Cross-sectional: plaque in the baseline scan | curvature | proportional odds of the geometry (partial vs proportional) | 7.93 | 2 | 0.019 |
| Cross-sectional: plaque in the baseline scan | curvature | warning: partial proportional odds fit: P(mild or worse) above P(minimal or worse) in <5 rows (largest excess 4.0e-03) |  |  |  |

## Results 01 counts on the corrected sheets (data_chapter.py outcome_counts)

BL: `BL_inc_meta_corrected_anonymised_07_12_2026.xlsx`; FU: `DL_inc_meta_corrected_anonymised_07_12_2026.xlsx`. Aggregates only; counts 1-4 shown as <5. Percentages of the gradable follow-up scans.

### all BL participants

| | all | with centerlines and lumen |
|---|---|---|
| in the BL sheet | 2103 | 1546 |

### plaque-free at baseline

| | all | with centerlines and lumen |
|---|---|---|
| in the group | 1377 | 1018 |
| gradable follow-up scan | 1303 | 992 |
| developed plaque | 566 (43.4) | 406 (40.9) |
| plaque: Proximal LAD only | 106 (8.1) | 78 (7.9) |
| plaque: Mid LAD only | 51 (3.9) | 32 (3.2) |
| plaque: Distal LAD only | 12 (0.9) | 10 (1.0) |
| plaque: Proximal LCx only | 9 (0.7) | 7 (0.7) |
| plaque: Mid LCx only | <5 (0.3) | <5 (0.3) |
| plaque: Distal LCx only | <5 (0.1) | <5 (0.1) |
| plaque: Proximal RCA only | 17 (1.3) | 14 (1.4) |
| plaque: Mid RCA only | 15 (1.2) | 15 (1.5) |
| plaque: Distal RCA only | <5 (0.2) | <5 (0.1) |
| plaque: several of the nine segments | 316 (24.3) | 225 (22.7) |
| plaque: only outside the nine segments (LM or side branches) | 33 (2.5) | 20 (2.0) |
| no plaque at follow-up (every segment none) | 737 (56.6) | 586 (59.1) |

### Segments with plaque at follow-up, all 17 (the segment Sankey)

The analysed cohort (gradable follow-up scan, centerlines and lumen, every risk factor and the follow-up time; without the s04 rows only the first two); every segment graded minimal or worse counts once, so a participant can count in several segments.

#### plaque-free at baseline: 1059 segments with plaque in 391 participants

| segment | with plaque |
|---|---|
| Proximal LAD | 226 |
| Mid LAD | 176 |
| Distal LAD | 74 |
| Proximal LCx | 78 |
| Mid LCx | 38 |
| Distal LCx | 11 |
| Proximal RCA | 79 |
| Mid RCA | 104 |
| Distal RCA | 35 |
| LM | 75 |
| D1 | 66 |
| D2 | 14 |
| IM | 19 |
| OM1 | 29 |
| OM2 | 8 |
| PDA | 9 |
| PLA | 18 |


By follow-up grade (the third column of the segment Sankey):

| segment | Minimal | Mild | Moderate or worse |
|---|---|---|---|
| Proximal LAD | 158 | 57 | 11 |
| Mid LAD | 111 | 54 | 11 |
| Distal LAD | 35 | 31 | 8 |
| Proximal LCx | 61 | 16 | 1 |
| Mid LCx | 32 | 5 | 1 |
| Distal LCx | 8 | 1 | 2 |
| Proximal RCA | 62 | 16 | 1 |
| Mid RCA | 70 | 29 | 5 |
| Distal RCA | 26 | 5 | 4 |
| Other segments | 159 | 59 | 20 |

### Segment rows of the curvature model

#### plaque-free at baseline (992 analysed participants)

| step | segment rows |
|---|---|
| analysed participants x nine segments | 8928 |
| graded at follow-up | 8928 |
| with curvature | 7892 |
| curvature model rows | 7638 |
| plaque (minimal or worse) | 737 |
| minimal | 501 |
| mild | 196 |
| moderate or worse | 40 |
| no plaque | 6901 |
| plaque: Proximal LAD | 202 |
| plaque: Mid LAD | 160 |
| plaque: Distal LAD | 63 |
| plaque: Proximal LCx | 65 |
| plaque: Mid LCx | 28 |
| plaque: Distal LCx | 10 |
| plaque: Proximal RCA | 76 |
| plaque: Mid RCA | 101 |
| plaque: Distal RCA | 32 |

## Where the plaque is, per segment (data_chapter.py outcome_counts)

Analysed participants: gradable follow-up scan and centerlines and lumen. Each cell: n (% of the participants in the table); counts 1-4 shown as <5. The nine segments of the models are the proximal, mid and distal LAD, LCx and RCA.

### plaque-free at baseline: follow-up grade (n = 992)

| segment | none | minimal | mild | moderate or worse | unevaluable | missing |
|---|---|---|---|---|---|---|
| LM | 917 (92.4) | 65 (6.6) | 9 (0.9) | <5 (0.1) | 0 (0.0) | 0 (0.0) |
| proximal LAD | 758 (76.4) | 164 (16.5) | 58 (5.8) | 12 (1.2) | 0 (0.0) | 0 (0.0) |
| mid LAD | 810 (81.7) | 115 (11.6) | 56 (5.6) | 11 (1.1) | 0 (0.0) | 0 (0.0) |
| distal LAD | 915 (92.2) | 36 (3.6) | 33 (3.3) | 8 (0.8) | 0 (0.0) | 0 (0.0) |
| D1 | 925 (93.2) | 30 (3.0) | 26 (2.6) | 11 (1.1) | 0 (0.0) | 0 (0.0) |
| D2 | 977 (98.5) | 8 (0.8) | 5 (0.5) | <5 (0.2) | 0 (0.0) | 0 (0.0) |
| IM | 972 (98.0) | 8 (0.8) | 9 (0.9) | <5 (0.3) | 0 (0.0) | 0 (0.0) |
| proximal LCx | 909 (91.6) | 64 (6.5) | 18 (1.8) | <5 (0.1) | 0 (0.0) | 0 (0.0) |
| OM1 | 962 (97.0) | 25 (2.5) | <5 (0.3) | <5 (0.2) | 0 (0.0) | 0 (0.0) |
| mid LCx | 954 (96.2) | 32 (3.2) | 5 (0.5) | <5 (0.1) | 0 (0.0) | 0 (0.0) |
| OM2 | 983 (99.1) | 6 (0.6) | <5 (0.2) | <5 (0.1) | 0 (0.0) | 0 (0.0) |
| distal LCx | 981 (98.9) | 8 (0.8) | <5 (0.1) | <5 (0.2) | 0 (0.0) | 0 (0.0) |
| proximal RCA | 910 (91.7) | 65 (6.6) | 16 (1.6) | <5 (0.1) | 0 (0.0) | 0 (0.0) |
| mid RCA | 881 (88.8) | 76 (7.7) | 30 (3.0) | 5 (0.5) | 0 (0.0) | 0 (0.0) |
| distal RCA | 953 (96.1) | 29 (2.9) | 6 (0.6) | <5 (0.4) | 0 (0.0) | 0 (0.0) |
| PDA | 982 (99.0) | 10 (1.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) | 0 (0.0) |
| PLA | 974 (98.2) | 12 (1.2) | 6 (0.6) | 0 (0.0) | 0 (0.0) | 0 (0.0) |

## Curvature profile components in two participants (s05 extremes)

Single participants: the values the figure titles show (score, share, average curvature beside the cohort mean), plus where each curve peaks (t of its largest curvature, 0 = start of the segment, 1 = end). No ids. Same data rules as the figures (CHECK with Kit before they leave the server).

### Proximal LAD

| component | FVE, % | participant | score (SD) | share of shape, % | average curvature (degrees/mm) | cohort mean | peak at t |
|---|---|---|---|---|---|---|---|
| 1 | 35.0 | +2 SD | +1.94 | 79 | 2.96 | 3.06 | 0.00 |
| 1 | 35.0 | -2 SD | -1.96 | 60 | 4.31 | 3.06 | 1.00 |

### Mid LAD

| component | FVE, % | participant | score (SD) | share of shape, % | average curvature (degrees/mm) | cohort mean | peak at t |
|---|---|---|---|---|---|---|---|
| 1 | 28.8 | +2 SD | +2.00 | 80 | 4.28 | 3.01 | 0.00 |
| 1 | 28.8 | -2 SD | -2.00 | 47 | 2.92 | 3.01 | 1.00 |

## Tracer against Medis: agreement of the geometric features (medis_compare.py)

Baseline. Differences are tracer - Medis. Every value is computed on its own tree by the cohort's functions (tree_features), so the tracer values are those the plaque-free cohort gets; nothing on the tracer side comes from Medis. A pair is compared when both trees give a value. Limits of agreement = bias +- 1.96 SD; 95% intervals from 2000 bootstrap samples of participants. Counts 1-4 shown as <5; statistics only from 5 pairs.

### Flow

| step | participants |
|---|---|
| Medis trees | 600 |
| plaque-free at baseline (left out) | 197 |
| with plaque at baseline | 403 |
| with a tracer pair | 403 |
| both trees divided | 403 |

### Curvature per artery (average over the stretch both centerlines cover)

Compared only where the Medis artery is full (split_trunks.full_artery, 2026-11-19): along its path the first label of the artery is its proximal segment, the last its distal segment, and the proximal, mid and distal segments all occur. It must also be at least as long as the shortest tracer artery of the same kind with a curvature value in this run (reference_rows): LAD 18.7 mm, LCx 13.2 mm, RCA 14 mm. Rules on the reference only; the tracer side is unchanged.

| artery | Medis artery | reference (full, long enough) | left out, by reason |
|---|---|---|---|
| LAD | 368 | 320 | does not end in the distal segment 48 |
| LCx | 370 | 311 | does not end in the distal segment 58; full but shorter than the shortest tracer LCx <5 |
| RCA | 390 | 328 | does not end in the distal segment 60; does not start in the proximal segment <5 |

| artery | full Medis artery with a value | tracer value too (share) |
|---|---|---|
| LAD | 320 | 305 (95%) |
| LCx | 311 | 292 (94%) |
| RCA | 328 | 326 (99%) |

The reported comparison (2026-11-25, user): each tree's curvature averaged over the stretch both lines cover, less 5 mm at each end, at least 10 mm (shared_curvature).

| | pairs | bias (95% CI) | SD of differences | lower limit (95% CI) | upper limit (95% CI) | unit |
|---|---|---|---|---|---|---|
| LAD, shared stretch | 276 | 0.0069 (0.00616 to 0.00759) | 0.0059 | -0.00466 (-0.0061 to -0.00321) | 0.0185 (0.017 to 0.0199) | 1/mm |
| LCx, shared stretch | 236 | 0.0052 (0.00444 to 0.00606) | 0.00631 | -0.00716 (-0.00904 to -0.00537) | 0.0176 (0.0151 to 0.0204) | 1/mm |
| RCA, shared stretch | 302 | 0.00364 (0.00312 to 0.00417) | 0.00463 | -0.00543 (-0.00672 to -0.00418) | 0.0127 (0.0111 to 0.0143) | 1/mm |
| all arteries, shared stretch | 814 | 0.0052 (0.00476 to 0.00563) | 0.00575 | -0.00607 (-0.00694 to -0.00521) | 0.0165 (0.0153 to 0.0177) | 1/mm |
| all arteries, shared stretch, also pairs failing the same-vessel check (sensitivity) | 902 | 0.00467 (0.00402 to 0.0053) | 0.00912 | -0.0132 (-0.0171 to -0.0101) | 0.0226 (0.0197 to 0.0257) | 1/mm |

For comparison, each tree's whole artery (its own start to its own end, the value the cohort gets). The last row is on exactly the shared-stretch pairs, so its difference to the shared-stretch row comes from the stretch alone.

| | pairs | bias (95% CI) | SD of differences | lower limit (95% CI) | upper limit (95% CI) | unit |
|---|---|---|---|---|---|---|
| LAD, whole artery | 276 | 0.00735 (0.00625 to 0.00845) | 0.00945 | -0.0112 (-0.0138 to -0.00847) | 0.0259 (0.0229 to 0.0289) | 1/mm |
| LCx, whole artery | 238 | 0.00512 (0.00344 to 0.00684) | 0.0133 | -0.021 (-0.025 to -0.017) | 0.0312 (0.0262 to 0.0367) | 1/mm |
| RCA, whole artery | 303 | 0.00247 (0.00166 to 0.00327) | 0.0072 | -0.0116 (-0.0141 to -0.00918) | 0.0166 (0.0137 to 0.0195) | 1/mm |
| all arteries, whole artery | 817 | 0.00489 (0.00418 to 0.00563) | 0.0102 | -0.0152 (-0.0171 to -0.0132) | 0.025 (0.0225 to 0.0273) | 1/mm |
| all arteries, whole artery, also pairs failing the same-vessel check (sensitivity) | 923 | 0.00442 (0.00347 to 0.00542) | 0.014 | -0.023 (-0.0264 to -0.0195) | 0.0318 (0.0285 to 0.0352) | 1/mm |
| all arteries, whole artery, the shared-stretch pairs | 814 | 0.00492 (0.00421 to 0.00565) | 0.0101 | -0.0149 (-0.0169 to -0.013) | 0.0248 (0.0224 to 0.0271) | 1/mm |

Compared pairs: the same-vessel distance (per pair, the larger 90th percentile of the distances between the two centerlines, both ways) and the stretch both lines cover, in mm and as a share of each tree's whole artery. Median (90th percentile over pairs from 20 pairs).

| artery | pairs | same-vessel distance (mm) | shared stretch, tracer (mm) | shared stretch, Medis (mm) | share of the tracer artery | share of the Medis artery |
|---|---|---|---|---|---|---|
| LAD | 276 | 0.73 (0.97) | 146 (177) | 132 (159) | 99% (100%) | 98% (100%) |
| LCx | 238 | 0.71 (0.95) | 62 (93) | 55 (84) | 85% (100%) | 99% (100%) |
| RCA | 303 | 0.66 (0.99) | 119 (141) | 107 (127) | 100% (100%) | 95% (97%) |
| all arteries | 817 | 0.69 (0.97) | 114 (162) | 102 (146) | 99% (100%) | 96% (100%) |

### Bifurcation angle (bifurcation_angle.angle_with_reason on each tree)

| | pairs | bias (95% CI) | SD of differences | lower limit (95% CI) | upper limit (95% CI) | unit |
|---|---|---|---|---|---|---|
| LAD-LCx angle | 241 | 1.1 (-0.0669 to 2.29) | 9.69 | -17.9 (-20.1 to -15.6) | 20.1 (17.4 to 22.7) | degrees |
| LAD-LCx angle, also pairs failing the same-vessel check (sensitivity) | 344 | 2.19 (0.557 to 3.92) | 16.3 | -29.8 (-36.4 to -23.3) | 34.2 (26.5 to 41.7) | degrees |

Participants with both trees divided 403; Medis angle 368, tracer angle too 344 (93%). Angle missing, by reason (all divided participants):

| reason | tracer | Medis |
|---|---|---|
| LAD or LCx missing | 9 | <5 |
| no LM label | 16 | 30 |
| no shared O or a daughter under 10 mm | <5 | <5 |

Distance between the tracer's and Medis' bifurcation point O, angles compared: median 0.97 mm, 90th percentile 2.2 mm, 8 (2%) above 5 mm.

### Daughter asymmetry ln(D_LCx / D_LAD) (daughter_ratio.tree_asymmetry on each tree)

| | pairs | bias (95% CI) | SD of differences | lower limit (95% CI) | upper limit (95% CI) | unit |
|---|---|---|---|---|---|---|
| asymmetry | 31 | 0.0093 (-0.026 to 0.044) | 0.103 | -0.192 (-0.247 to -0.128) | 0.21 (0.151 to 0.258) | ln ratio |
| abs(a), the model feature | 31 | 0.0154 (-0.0172 to 0.0478) | 0.0944 | -0.17 (-0.227 to -0.106) | 0.201 (0.145 to 0.245) | ln ratio |
| LAD diameter | 31 | -0.198 (-0.289 to -0.102) | 0.271 | -0.729 (-0.874 to -0.56) | 0.333 (0.164 to 0.472) | mm |
| LCx diameter | 31 | -0.169 (-0.222 to -0.117) | 0.146 | -0.455 (-0.548 to -0.349) | 0.117 (0.00626 to 0.209) | mm |
| asymmetry, also pairs failing the same-vessel check (sensitivity) | 46 | 0.00583 (-0.0284 to 0.04) | 0.118 | -0.226 (-0.289 to -0.155) | 0.238 (0.183 to 0.288) | ln ratio |

Plane cuts of each tree's own lumen surface at 11 depths, 5 to 10 mm from its own O; a daughter counts only when every cut has a diameter. Medis asymmetry 48, tracer asymmetry too 46 (96%). Asymmetry missing, by reason (all divided participants):

| reason | tracer | Medis |
|---|---|---|
| LAD or LCx missing | 9 | <5 |
| a cut without a cross-section | 27 | 312 |
| no LM label | 16 | 30 |
| no lumen surface | 0 | 11 |

Medis lumen exists only where Medis contoured, almost always diseased segments: every participant compared here has plaque at the bifurcation, unlike the plaque-free cohort.

### Same-vessel check (a condition of the main rows above)

Per artery: 90th percentile of the distances between the two centerlines over the stretch both cover, both ways, at most 2 mm, the stretch at least 10 mm. Pairs by reason (share of the artery's pairs):

| artery | missing in Medis | missing in Medis and tracer | missing in tracer | offset > 2 mm | ok | shared stretch < 10 mm |
|---|---|---|---|---|---|---|
| LAD | 31 (8%) | <5 (0%) | 19 (5%) | 40 (10%) | 307 (76%) | <5 (1%) |
| LCx | 31 (8%) | <5 (0%) | 21 (5%) | 62 (15%) | 283 (70%) | <5 (1%) |
| RCA | 6 (1%) | <5 (0%) | <5 (0%) | 24 (6%) | 335 (83%) | 36 (9%) |

Same-vessel pairs, distance (mm), median over pairs of the per-pair median (tracer to Medis) / of the per-pair 90th percentile (both ways), from 10 pairs: LAD 0.37 / 0.73, LCx 0.36 / 0.71, RCA 0.36 / 0.66

Angle and asymmetry: LAD and LCx both same vessel 250 (62%), and within the first 10 mm from O (near_o) 241 (60%) of 403.

### Reliability: measurement error against the spread between people

Same pairs as the main agreement rows above. ICC(C,1) (consistency) ignores a constant bias, which does not change a per-SD odds ratio; ICC(A,1) (absolute agreement) also counts the bias (McGraw and Wong 1996). With no ground truth, Medis is a second error-prone measurement, not the truth; the ICC is the share of the variance between pairs that the two methods agree on.

| | pairs | mean tracer | mean Medis | SD tracer | SD Medis | SD of differences | ICC(C,1) (95% CI) | ICC(A,1) (95% CI) | unit |
|---|---|---|---|---|---|---|---|---|---|
| curvature over the shared stretch, LAD | 276 | 0.062 | 0.0551 | 0.0197 | 0.0164 | 0.0059 | 0.95 (0.93 to 0.96) | 0.88 (0.86 to 0.9) | 1/mm |
| curvature over the shared stretch, LCx | 236 | 0.0663 | 0.0611 | 0.0193 | 0.0184 | 0.00631 | 0.94 (0.92 to 0.96) | 0.91 (0.87 to 0.94) | 1/mm |
| curvature over the shared stretch, RCA | 302 | 0.0543 | 0.0507 | 0.0146 | 0.0134 | 0.00463 | 0.95 (0.92 to 0.96) | 0.91 (0.88 to 0.94) | 1/mm |
| curvature over the shared stretch, all arteries | 814 | 0.0604 | 0.0552 | 0.0185 | 0.0165 | 0.00575 | 0.95 (0.94 to 0.96) | 0.91 (0.89 to 0.92) | 1/mm |
| curvature, whole artery, LAD | 276 | 0.0637 | 0.0563 | 0.02 | 0.0163 | 0.00945 | 0.87 (0.82 to 0.9) | 0.8 (0.75 to 0.85) | 1/mm |
| curvature, whole artery, LCx | 238 | 0.0672 | 0.0621 | 0.0188 | 0.0186 | 0.0133 | 0.75 (0.65 to 0.82) | 0.72 (0.62 to 0.8) | 1/mm |
| curvature, whole artery, RCA | 303 | 0.0545 | 0.0521 | 0.0146 | 0.0126 | 0.0072 | 0.86 (0.81 to 0.9) | 0.85 (0.8 to 0.89) | 1/mm |
| curvature, whole artery, all arteries | 817 | 0.0613 | 0.0564 | 0.0186 | 0.0163 | 0.0102 | 0.83 (0.79 to 0.86) | 0.8 (0.76 to 0.83) | 1/mm |
| LAD-LCx angle | 241 | 75.3 | 74.2 | 26 | 23.3 | 9.69 | 0.92 (0.9 to 0.94) | 0.92 (0.9 to 0.94) | degrees |
| asymmetry a | 31 | -0.0197 | -0.029 | 0.199 | 0.186 | 0.103 | 0.86 (0.74 to 0.92) | 0.86 (0.74 to 0.92) | ln ratio |
| abs(a), the model feature | 31 | 0.159 | 0.143 | 0.117 | 0.119 | 0.0944 | 0.68 (0.39 to 0.84) | 0.68 (0.39 to 0.83) | ln ratio |
| LAD diameter | 189 | 3.31 | 3.46 | 0.558 | 0.53 | 0.252 | 0.89 (0.85 to 0.92) | 0.86 (0.82 to 0.89) | mm |
| LCx diameter | 38 | 3.14 | 3.28 | 0.533 | 0.531 | 0.181 | 0.94 (0.89 to 0.97) | 0.91 (0.85 to 0.94) | mm |

## Curvature by long-standing hypertension: known-groups check (hypertension_curvature.py)

Plaque-free baseline cohort, BL tracer curvature (whole-artery mean, 1/mm; tree average in z units). Long-standing hypertension: sys >= 140 or dia >= 90 or antihypertensive, at both BL and FU. Normotensive: no antihypertensive, sys < 130 and dia < 85, at both BL and FU. Expected before the run: higher curvature with hypertension (OR > 1, AUC > 0.5). Primary: BL tree average. Counts 1-4 shown as <5; statistics only from 5 per group.

### Flow

| step | participants |
|---|---|
| BL participants | 2103 |
| plaque-free at BL | 1377 |
| with BL tracer centerlines | 1018 |
| in a hypertension group | 461 |
| left out: borderline pressure at a visit | 346 |
| left out: status changed between the visits | 203 |
| left out: missing | 8 |
|   normotensive | 153 |
|   hypertension | 308 |
| BL trees that could not be divided (error:KeyError) | <5 |

### Curvature by group

| panel | n normo | n hyp | median (IQR) normo | median (IQR) hyp | AUC (95% CI) | OR per SD, adj. (95% CI) | one-sided p |
|---|---|---|---|---|---|---|---|
| LAD | 142 | 285 | 0.0542 (0.043-0.0707) | 0.069 (0.0542-0.0914) | 0.672 (0.617-0.726) | 1.78 (1.25-2.55) | 0.00075 |
| LCx | 133 | 277 | 0.0632 (0.053-0.0805) | 0.0675 (0.0553-0.0874) | 0.554 (0.494-0.615) | 1.45 (1.05-1.99) | 0.012 |
| RCA | 147 | 299 | 0.0436 (0.0367-0.0536) | 0.0542 (0.0452-0.068) | 0.692 (0.64-0.745) | 1.45 (1.04-2.03) | 0.015 |
| tree average (primary) | 131 | 269 | -0.459 (-0.786-0.0501) | 0.0112 (-0.389-0.571) | 0.689 (0.631-0.744) | 1.85 (1.28-2.69) | 0.00058 |

OR per SD of the panel's curvature over the people in the model, adjusted for age, sex and BSA; the p is one-sided (OR > 1) and is a test only in the primary row.

## Asymmetry by coronary dominance: known-groups check (dominance_check.py)

Cohort: plaque-free baseline. Tracer asymmetry a = ln(D_LCx / D_LAD) from the tracer tree and its own lumen surface, as in the cohort. Expected before the run: a higher in left- than in right-dominant hearts; co-dominant between; the difference mainly from D_LCx. Counts 1-4 shown as <5; statistics only from 5 participants.

### Flow

| step | participants |
|---|---|
| BL participants | 2103 |
| in the cohort | 1377 |
| with tracer centerlines | 1018 |
| with an asymmetry | 842 |

### ct_cag_dominance levels (participants with tracer centerlines)

| level | group | participants |
|---|---|---|
| right | right | 855 |
| left | left | 91 |
| balanced | co-dominant | 68 |
| (missing) | - | <5 |
| unevaluable | - | <5 |

### Missing asymmetry by group

| group | with tracer centerlines | with an asymmetry |
|---|---|---|
| right | 855 | 711 (83%) |
| left | 91 | 69 (76%) |
| co-dominant | 68 | 59 (87%) |

Reasons for no asymmetry (all groups): a cut without a cross-section 74, no LM label 64, LAD or LCx missing 34, error:KeyError <5

### Per group

| group | feature | n | mean | SD | median | unit |
|---|---|---|---|---|---|---|
| right | a = ln(D_LCx / D_LAD) | 711 | -0.0927 | 0.219 | -0.0702 |  |
| right | abs(a) | 711 | 0.173 | 0.163 | 0.125 |  |
| right | D_LAD | 711 | 3.18 | 0.625 | 3.17 | mm |
| right | D_LCx | 711 | 2.92 | 0.656 | 2.96 | mm |
| left | a = ln(D_LCx / D_LAD) | 69 | 0.0784 | 0.167 | 0.0699 |  |
| left | abs(a) | 69 | 0.146 | 0.112 | 0.119 |  |
| left | D_LAD | 69 | 3.25 | 0.636 | 3.24 | mm |
| left | D_LCx | 69 | 3.51 | 0.684 | 3.55 | mm |
| co-dominant | a = ln(D_LCx / D_LAD) | 59 | -0.00571 | 0.223 | 0.036 |  |
| co-dominant | abs(a) | 59 | 0.164 | 0.15 | 0.122 |  |
| co-dominant | D_LAD | 59 | 3.25 | 0.556 | 3.34 | mm |
| co-dominant | D_LCx | 59 | 3.25 | 0.645 | 3.31 | mm |

### Primary: left - right

| feature | left | right | difference (95% CI) | one-sided p (left > right) | difference / SD of a |
|---|---|---|---|---|---|
| a = ln(D_LCx / D_LAD) | 69 | 711 | 0.171 (0.131 to 0.212)  | 0.0005 | 0.77 |
| abs(a) | 69 | 711 | -0.0273 (-0.055 to 0.00167)  | 0.92 |  |
| D_LAD | 69 | 711 | 0.0687 (-0.0917 to 0.231) mm | 0.2 |  |
| D_LCx | 69 | 711 | 0.596 (0.429 to 0.749) mm | 0.0005 |  |

Primary row: a. The expected direction is a positive difference. The diameters show which daughter carries it; abs(a), the model feature, has no expected direction (left dominance can make the daughters more or less unequal). The p is one-sided (left > right) in every row and a test only in the primary row.

## Curves of the curvature profile model (sec:method-fpca)

Analysed cohort: 962 participants. Aggregates only; counts 1-4 shown as <5.

Curve length: arc length from the segment's first to its last profile point, the length the 10 mm rule reads. The pLAD curve starts about 5 mm after the bifurcation (the chord end behind each point). Segment length: bifurcation to pLAD/mLAD boundary (pLAD), boundary to boundary (mLAD); none for the dLAD. The same for the RCA from its ostium. Over the participants with the artery.

### Proximal LAD

|  | participants |
|---|---|
| curve | 599 |
| no LAD | 82 |
| under 10 mm or fewer than 5 profile points | 281 |

| curve length | participants |
|---|---|
| 0 to 5 mm | 145 |
| 5 to 7.5 mm | 66 |
| 7.5 to 10 mm | 70 |
| 10 to 15 mm | 157 |
| 15 to 20 mm | 131 |
| 20 mm or more | 311 |

|  | 10th / 50th / 90th percentile (mm) |
|---|---|
| curve length | 2.6 / 15.1 / 37.9 |
| segment length | 8.7 / 21.4 / 44.5 |

### Mid LAD

|  | participants |
|---|---|
| curve | 782 |
| no LAD | 82 |
| under 10 mm or fewer than 5 profile points | 98 |

| curve length | participants |
|---|---|
| 0 to 5 mm | 36 |
| 5 to 7.5 mm | 23 |
| 7.5 to 10 mm | 39 |
| 10 to 15 mm | 101 |
| 15 to 20 mm | 80 |
| 20 mm or more | 601 |

|  | 10th / 50th / 90th percentile (mm) |
|---|---|
| curve length | 9.3 / 28.1 / 48.1 |
| segment length | 9.7 / 28.4 / 48.4 |

### Distal LAD

|  | participants |
|---|---|
| curve | 845 |
| no LAD | 82 |
| under 10 mm or fewer than 5 profile points | 35 |

| curve length | participants |
|---|---|
| 0 to 5 mm | 22 |
| 5 to 7.5 mm | 7 |
| 7.5 to 10 mm | 6 |
| 10 to 15 mm | 19 |
| 15 to 20 mm | 23 |
| 20 mm or more | 803 |

|  | 10th / 50th / 90th percentile (mm) |
|---|---|
| curve length | 21.8 / 74.7 / 116.6 |
| segment length | - |

## Study cohort: every number of sec:results-cohort (cohort_tables.py)

Plaque-free at baseline; FU whole-scan quality flag; pruned BL tracer files; complete cases in both models. Counts 1-4 shown as <5 with their percentage kept; means from 5 values. Rules in the script header.

### 1. Flow (fig:results-flow)

| step | participants |
|---|---|
| BL participants | 2103 |
| plaque at baseline | 726 |
| plaque-free at baseline | 1377 |
| follow-up image quality too low (or no FU row) | 74 |
| follow-up scan gradable | 1303 |
| no tracer centerlines | 311 |
| analysed cohort | 992 |

| analysed cohort | value |
|---|---|
| developed plaque, n (%) | 406 (40.9) |
| with all risk factors and follow-up (analysed cohort of the text) | 962 |
|   of these developed plaque, n (%) | 391 (40.6) |
|   of these follow-up, years, median (IQR) | 10.1 (9.7 to 12.8) |
| developed plaque: outcome missing (all segments ungraded) | 0 |
| follow-up, years, median (IQR) | 10.1 (9.7 to 12.8) |
| curvature model: participants | 954 |
| curvature model: segments | 7638 |
| curvature model: segments with plaque | 737 |
| left out of the curvature model: no curvature in any segment | 8 |
| bifurcation model: participants | 797 |
| bifurcation model: plaque in the proximal LAD or LCx | 213 |
| left out of the bifurcation model: no asymmetry | 169 |
| left out of the bifurcation model: no angle | 116 |

### 2. Missing values (tab:results-missing)

Developed plaque, % (k/n), among those kept and those left out, on the outcome of the model.

| left out | outcome | n left out | kept | left out |
|---|---|---|---|---|
| Follow-up image quality too low | - | 74 | 40.6 (391/962) | not graded |
| No tracer centerlines | any segment | 311 | 40.9 (406/992) | 51.4 (160/311) |
| Missing risk factor or follow-up | any segment | 30 | 40.6 (391/962) | 50.0 (15/30) |
| No bifurcation angle | proximal LAD or LCx | 113 | 27.1 (230/849) | 22.1 (25/113) |
| No LAD/LCx asymmetry | proximal LAD or LCx | 165 | 26.7 (213/797) | 25.5 (42/165) |
| No curvature: Proximal LAD | same segment | 129 | 24.2 (202/833) | 18.6 (24/129) |
| No curvature: Mid LAD | same segment | 87 | 18.3 (160/875) | 18.4 (16/87) |
| No curvature: Distal LAD | same segment | 93 | 7.2 (63/869) | 11.8 (11/93) |
| No curvature: Proximal LCx | same segment | 247 | 9.1 (65/715) | 5.3 (13/247) |
| No curvature: Mid LCx | same segment | 157 | 3.5 (28/805) | 6.4 (10/157) |
| No curvature: Distal LCx | same segment | 197 | 1.3 (10/765) | 0.5 (<5/197) |
| No curvature: Proximal RCA | same segment | 39 | 8.2 (76/923) | 7.7 (<5/39) |
| No curvature: Mid RCA | same segment | 27 | 10.8 (101/935) | 11.1 (<5/27) |
| No curvature: Distal RCA | same segment | 44 | 3.5 (32/918) | 6.8 (<5/44) |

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
| angle | no LM label | 60 |
| angle | LAD or LCx missing | 34 |
| angle | no shared O or a daughter under 10 mm | 15 |
| angle | error:KeyError | <5 |
| asymmetry | a cut without a cross-section | 67 |
| asymmetry | no LM label | 60 |
| asymmetry | LAD or LCx missing | 34 |
| asymmetry | error:KeyError | <5 |
| curvature LAD (a segment missing) | no LM, LAD or LCx label | 67 |
| curvature LAD (a segment missing) | fewer than two profile points | 60 |
| curvature LAD (a segment missing) | artery missing | 9 |
| curvature LAD (a segment missing) | error:KeyError | <5 |
| curvature LCx (a segment missing) | fewer than two profile points | 222 |
| curvature LCx (a segment missing) | no LM, LAD or LCx label | 72 |
| curvature LCx (a segment missing) | artery missing | 19 |
| curvature LCx (a segment missing) | error:KeyError | <5 |
| curvature RCA (a segment missing) | fewer than two profile points | 40 |
| curvature RCA (a segment missing) | error:KeyError | <5 |
| curvature RCA (a segment missing) | artery missing | <5 |

Reasons for a missing curvature, in segments over the nine (1020 segments, the curvature rows above):

| reason | segments |
|---|---|
| fewer than two profile points | 477 |
| no LM, LAD or LCx label | 417 |
| artery missing | 90 |
| error:KeyError | 36 |

### 3. Participant characteristics (tab:results-characteristics)

|  | developed plaque | did not develop plaque | excluded, image quality |
|---|---|---|---|
| n | 406 | 586 | 74 |
| Age, years, mean (SD) | 60.2 (7.7) | 55.7 (8.0) | 59.3 (9.1) |
| Men, n (%) | 193 (47.5) | 164 (28.0) | 37 (50.0) |
| Current smoking, n (%) | 38 (9.4) | 39 (6.7) | 5 (6.8) |
| Systolic blood pressure, mmHg, mean (SD) | 135 (16) | 128 (17) | 134 (15) |
| Total cholesterol, mmol/L, mean (SD) | 5.4 (1.0) | 5.2 (1.0) | 5.5 (1.2) |
| HDL cholesterol, mmol/L, mean (SD) | 1.5 (0.5) | 1.6 (0.5) | 1.5 (0.4) |
| Follow-up, years, median (IQR) | 10.2 (9.7 to 13.0) | 10.0 (9.7 to 12.1) | 12.0 (9.9 to 13.8) |
| Dominance right, n (%) | 344 (84.9) | 489 (83.9) | 63 (85.1) |
| Dominance co-dominant, n (%) | 21 (5.2) | 44 (7.5) | <5 (4.1) |
| Dominance left, n (%) | 40 (9.9) | 50 (8.6) | 8 (10.8) |
| missing values (any row) | 15 | 15 | <5 |

### 4. Where plaque developed (tab:results-location)

n (% of the 391 in the analysed cohort (all risk factors and follow-up) who developed plaque).

| artery | Proximal | Mid | Distal | any segment |
|---|---|---|---|---|
| LAD | 226 (57.8) | 176 (45.0) | 74 (18.9) | 321 (82.1) |
| LCx | 78 (19.9) | 38 (9.7) | 11 (2.8) | 103 (26.3) |
| RCA | 79 (20.2) | 104 (26.6) | 35 (9.0) | 161 (41.2) |

|  | n (%) |
|---|---|
| LAD, LCx or RCA | 371 (94.9) |
| LM or side branch only | 20 (5.1) |
| proximal LAD or proximal LCx (bifurcation outcome) | 255 (65.2) |

### 5. Geometric features (tab:results-features)

The 962 participants of the analysed cohort (all risk factors and follow-up).

| feature | available | mean (SD) | median (IQR) |
|---|---|---|---|
| Bifurcation angle, degrees | 849 | 69.3 (28.9) | 65.5 (48.1 to 87.2) |
| abs(a) | 797 | 0.172 (0.160) | 0.125 (0.061 to 0.231) |
| a = ln(D_LCx / D_LAD) | 797 | -0.074 (0.223) | -0.060 (-0.189 to 0.062) |
| Curvature Proximal LAD, degrees/mm | 833 | 3.15 (1.28) | 2.87 (2.31 to 3.69) |
| Curvature Mid LAD, degrees/mm | 875 | 3.07 (1.46) | 2.67 (2.12 to 3.63) |
| Curvature Distal LAD, degrees/mm | 869 | 4.45 (1.93) | 4.06 (2.90 to 5.71) |
| Curvature Proximal LCx, degrees/mm | 715 | 4.32 (2.07) | 3.88 (2.95 to 5.14) |
| Curvature Mid LCx, degrees/mm | 805 | 4.07 (1.93) | 3.47 (2.75 to 4.86) |
| Curvature Distal LCx, degrees/mm | 765 | 4.03 (1.99) | 3.55 (2.64 to 4.93) |
| Curvature Proximal RCA, degrees/mm | 923 | 3.45 (1.52) | 3.14 (2.34 to 4.24) |
| Curvature Mid RCA, degrees/mm | 935 | 2.96 (1.39) | 2.68 (2.13 to 3.39) |
| Curvature Distal RCA, degrees/mm | 918 | 2.88 (1.31) | 2.56 (2.11 to 3.29) |
