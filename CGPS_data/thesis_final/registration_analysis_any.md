# Registered curvature: plaque-free vs any plaque at baseline (minimal or worse)

Registration following Sangalli et al. (2009) Section 3 (registration.py), first 65 mm of the LAD. The window is split at the mean registered pLAD/mLAD boundary; each part is its own model, plaque in that segment against plaque-free; BL data only. FPCA (A) around the sample mean (Sangalli), (B) each curve minus its own mean with the window's average curvature in the base. K = 3. Phase: the warp's stretch m and shift p.

## pLAD: window 11.0-24.5 mm, plaque-free 929, plaque 467

### Amplitude, variant A: LR p = 0.013 (q = 3)

| component | FVE, % | plaque-free, mean score (95% CI) | plaque, mean score (95% CI) | OR per SD (95% CI) |
|---|---|---|---|---|
| 1 | 45.2 | -0.09 (-0.15 to -0.03) | 0.18 (0.08 to 0.28) | 1.19 (1.05 to 1.35) |
| 2 | 22.4 | 0.04 (-0.03 to 0.11) | -0.08 (-0.17 to 0.01) | 0.95 (0.83 to 1.07) |
| 3 | 12.1 | 0.03 (-0.03 to 0.09) | -0.06 (-0.15 to 0.03) | 0.92 (0.81 to 1.04) |

### Amplitude, variant B: LR p = 0.433 (q = 3)

| component | FVE, % | plaque-free, mean score (95% CI) | plaque, mean score (95% CI) | OR per SD (95% CI) |
|---|---|---|---|---|
| 1 | 41.5 | 0.02 (-0.05 to 0.08) | -0.03 (-0.12 to 0.05) | 0.96 (0.85 to 1.10) |
| 2 | 21.8 | 0.02 (-0.04 to 0.09) | -0.05 (-0.14 to 0.04) | 0.92 (0.81 to 1.04) |
| 3 | 13.2 | 0.02 (-0.04 to 0.09) | -0.05 (-0.14 to 0.05) | 0.95 (0.83 to 1.07) |

### Phase: LR p = 0.760 (q = 2)

| warp | plaque-free, mean (95% CI) | plaque, mean (95% CI) | OR per SD (95% CI) |
|---|---|---|---|
| stretch m | 0.995 (0.985 to 1.004) | 0.981 (0.969 to 0.994) | 0.96 (0.85 to 1.09) |
| shift p (mm) | -0.201 (-0.426 to 0.024) | -0.321 (-0.637 to -0.005) | 1.03 (0.91 to 1.16) |

## mLAD: window 24.5-53.0 mm, plaque-free 944, plaque 397

### Amplitude, variant A: LR p = 0.116 (q = 3)

| component | FVE, % | plaque-free, mean score (95% CI) | plaque, mean score (95% CI) | OR per SD (95% CI) |
|---|---|---|---|---|
| 1 | 40.8 | -0.02 (-0.08 to 0.05) | 0.04 (-0.05 to 0.12) | 1.02 (0.89 to 1.17) |
| 2 | 18.5 | -0.05 (-0.12 to 0.01) | 0.13 (0.04 to 0.22) | 1.16 (1.02 to 1.33) |
| 3 | 11.1 | 0.01 (-0.06 to 0.07) | -0.01 (-0.11 to 0.09) | 0.93 (0.82 to 1.06) |

### Amplitude, variant B: LR p = 0.072 (q = 3)

| component | FVE, % | plaque-free, mean score (95% CI) | plaque, mean score (95% CI) | OR per SD (95% CI) |
|---|---|---|---|---|
| 1 | 30.3 | -0.05 (-0.12 to 0.01) | 0.13 (0.03 to 0.22) | 1.16 (1.01 to 1.33) |
| 2 | 20.8 | 0.01 (-0.05 to 0.08) | -0.03 (-0.13 to 0.06) | 0.92 (0.80 to 1.06) |
| 3 | 12.3 | -0.03 (-0.09 to 0.03) | 0.07 (-0.02 to 0.17) | 1.07 (0.94 to 1.22) |

### Phase: LR p = 0.635 (q = 2)

| warp | plaque-free, mean (95% CI) | plaque, mean (95% CI) | OR per SD (95% CI) |
|---|---|---|---|
| stretch m | 1.009 (0.999 to 1.018) | 0.989 (0.975 to 1.003) | 0.94 (0.82 to 1.08) |
| shift p (mm) | 0.095 (-0.131 to 0.322) | 0.008 (-0.344 to 0.360) | 1.03 (0.90 to 1.18) |
