# Registered curvature: plaque-free vs obstructive plaque at baseline

Registration following Sangalli et al. (2009) Section 3 (registration.py), first 65 mm of the LAD. The window is split at the mean registered pLAD/mLAD boundary; each part is its own model, plaque in that segment against plaque-free; BL data only. FPCA (A) around the sample mean (Sangalli), (B) each curve minus its own mean with the window's average curvature in the base. K = 3. Phase: the warp's stretch m and shift p.

## pLAD: window 11.0-24.5 mm, plaque-free 929, obstructive 31

### Amplitude, variant A: LR p = 0.005 (q = 3)

| component | FVE, % | plaque-free, mean score (95% CI) | obstructive, mean score (95% CI) | OR per SD (95% CI) |
|---|---|---|---|---|
| 1 | 43.4 | -0.03 (-0.09 to 0.03) | 0.84 (0.34 to 1.33) | 1.57 (1.15 to 2.13) |
| 2 | 23.7 | 0.01 (-0.05 to 0.08) | -0.32 (-0.64 to -0.00) | 0.85 (0.62 to 1.16) |
| 3 | 12.5 | 0.01 (-0.05 to 0.07) | -0.31 (-0.80 to 0.17) | 0.81 (0.60 to 1.09) |

### Amplitude, variant B: LR p = 0.509 (q = 3)

| component | FVE, % | plaque-free, mean score (95% CI) | obstructive, mean score (95% CI) | OR per SD (95% CI) |
|---|---|---|---|---|
| 1 | 42.1 | 0.01 (-0.06 to 0.07) | -0.17 (-0.47 to 0.13) | 0.89 (0.65 to 1.23) |
| 2 | 22.2 | 0.01 (-0.06 to 0.07) | -0.20 (-0.66 to 0.26) | 0.83 (0.61 to 1.12) |
| 3 | 13.1 | -0.00 (-0.07 to 0.06) | 0.06 (-0.44 to 0.57) | 1.10 (0.79 to 1.55) |

### Phase: LR p = 0.497 (q = 2)

| warp | plaque-free, mean (95% CI) | obstructive, mean (95% CI) | OR per SD (95% CI) |
|---|---|---|---|
| stretch m | 0.995 (0.985 to 1.004) | 0.974 (0.921 to 1.027) | 0.93 (0.62 to 1.37) |
| shift p (mm) | -0.201 (-0.426 to 0.024) | -1.161 (-2.404 to 0.083) | 0.81 (0.55 to 1.18) |

## mLAD: window 24.5-53.0 mm, plaque-free 944, obstructive 40

### Amplitude, variant A: LR p = 0.129 (q = 3)

| component | FVE, % | plaque-free, mean score (95% CI) | obstructive, mean score (95% CI) | OR per SD (95% CI) |
|---|---|---|---|---|
| 1 | 41.9 | -0.01 (-0.07 to 0.06) | 0.22 (-0.01 to 0.44) | 1.10 (0.79 to 1.53) |
| 2 | 18.8 | -0.02 (-0.08 to 0.05) | 0.45 (0.17 to 0.72) | 1.39 (1.01 to 1.90) |
| 3 | 10.9 | -0.00 (-0.07 to 0.06) | 0.10 (-0.27 to 0.47) | 0.96 (0.72 to 1.28) |

### Amplitude, variant B: LR p = 0.189 (q = 3)

| component | FVE, % | plaque-free, mean score (95% CI) | obstructive, mean score (95% CI) | OR per SD (95% CI) |
|---|---|---|---|---|
| 1 | 31.3 | -0.02 (-0.08 to 0.05) | 0.44 (0.17 to 0.72) | 1.39 (1.02 to 1.90) |
| 2 | 21.1 | -0.00 (-0.06 to 0.06) | 0.00 (-0.37 to 0.37) | 0.98 (0.72 to 1.34) |
| 3 | 12.4 | -0.00 (-0.06 to 0.06) | 0.01 (-0.34 to 0.36) | 0.88 (0.65 to 1.21) |

### Phase: LR p = 0.368 (q = 2)

| warp | plaque-free, mean (95% CI) | obstructive, mean (95% CI) | OR per SD (95% CI) |
|---|---|---|---|
| stretch m | 1.009 (0.999 to 1.018) | 0.958 (0.919 to 0.996) | 0.79 (0.55 to 1.14) |
| shift p (mm) | 0.095 (-0.131 to 0.322) | 0.402 (-0.719 to 1.523) | 1.14 (0.81 to 1.61) |
