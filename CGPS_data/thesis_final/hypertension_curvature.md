```markdown
# Curvature by long-standing hypertension: known-groups check (hypertension_curvature.py)

Plaque-free baseline cohort, BL tracer curvature (whole-artery mean, 1/mm; tree average in z units). Long-standing hypertension: BL sys >= 140 or dia >= 90 or antihypertensive, and FU demo_hypertension_deriv. Normotensive: BL no antihypertensive, sys < 130 and dia < 85, and not hypertensive at FU. Expected before the run: higher curvature with hypertension (OR > 1, AUC > 0.5). Primary: BL tree average. Counts 1-4 shown as <5; statistics only from 5 per group.

## Flow

| step | participants |
|---|---|
| BL participants | 1801 |
| plaque-free at BL | 1077 |
| with BL tracer centerlines | 1074 |
| left out: status changed between the visits | 581 |
| in a hypertension group | 462 |
| left out: borderline or incomplete BL pressure | 19 |
| left out: missing | 12 |
|   normotensive | 109 |
|   hypertension | 353 |
| BL trees that could not be divided (error:KeyError) | <5 |

## Curvature by group

| panel | n normo | n hyp | median (IQR) normo | median (IQR) hyp | AUC (95% CI) | OR per SD, adj. (95% CI) | one-sided p |
|---|---|---|---|---|---|---|---|
| LAD | 106 | 337 | 0.0547 (0.0443-0.0713) | 0.0706 (0.0542-0.0901) | 0.659 (0.599-0.719) | 2.33 (1.69-3.2) | 1.1e-07 |
| LCx | 94 | 329 | 0.0623 (0.0532-0.081) | 0.0679 (0.0553-0.086) | 0.57 (0.508-0.636) | 1.46 (1.1-1.93) | 0.0044 |
| RCA | 103 | 342 | 0.0457 (0.037-0.0574) | 0.0549 (0.0447-0.0678) | 0.667 (0.598-0.731) | 1.67 (1.23-2.26) | 0.00052 |
| tree average (primary) | 91 | 312 | -0.496 (-0.795--0.00109) | -0.000299 (-0.398-0.485) | 0.692 (0.627-0.754) | 2.34 (1.67-3.27) | 3.9e-07 |

OR per SD of the panel's curvature over the people in the model, adjusted for age, sex and BSA; the p is one-sided (OR > 1) and is a test only in the primary row.

```