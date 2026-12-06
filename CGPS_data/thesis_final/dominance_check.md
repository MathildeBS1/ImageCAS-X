```markdown
# Asymmetry by coronary dominance: known-groups check (dominance_check.py)

Cohort: plaque-free baseline. Tracer asymmetry a = ln(D_LCx / D_LAD) from the tracer tree and its own lumen surface, as in the cohort. Expected before the run: a higher in left- than in right-dominant hearts; co-dominant between; the difference mainly from D_LCx. Counts 1-4 shown as <5; statistics only from 5 participants.

## Flow

| step | participants |
|---|---|
| BL participants | 1801 |
| in the cohort | 1077 |
| with tracer centerlines | 1074 |
| with an asymmetry | 885 |

## ct_cag_dominance levels (participants with tracer centerlines)

| level | group | participants |
|---|---|---|
| right | right | 879 |
| left | left | 105 |
| balanced | co-dominant | 84 |
| (missing) | - | 5 |
| unevaluable | - | <5 |

## Missing asymmetry by group

| group | with tracer centerlines | with an asymmetry |
|---|---|---|
| right | 879 | 730 (83%) |
| left | 105 | 76 (72%) |
| co-dominant | 84 | 74 (88%) |

Reasons for no asymmetry (all groups): a cut without a cross-section 79, no LM label 70, LAD or LCx missing 36, error:KeyError <5

## Per group

| group | feature | n | mean | SD | median | unit |
|---|---|---|---|---|---|---|
| right | a = ln(D_LCx / D_LAD) | 730 | -0.097 | 0.22 | -0.0739 |  |
| right | abs(a) | 730 | 0.175 | 0.165 | 0.125 |  |
| right | D_LAD | 730 | 3.19 | 0.627 | 3.18 | mm |
| right | D_LCx | 730 | 2.91 | 0.658 | 2.96 | mm |
| left | a = ln(D_LCx / D_LAD) | 76 | 0.0816 | 0.163 | 0.0842 |  |
| left | abs(a) | 76 | 0.145 | 0.11 | 0.12 |  |
| left | D_LAD | 76 | 3.23 | 0.615 | 3.22 | mm |
| left | D_LCx | 76 | 3.5 | 0.652 | 3.48 | mm |
| co-dominant | a = ln(D_LCx / D_LAD) | 74 | 0.00504 | 0.209 | 0.035 |  |
| co-dominant | abs(a) | 74 | 0.154 | 0.14 | 0.123 |  |
| co-dominant | D_LAD | 74 | 3.24 | 0.581 | 3.31 | mm |
| co-dominant | D_LCx | 74 | 3.28 | 0.666 | 3.32 | mm |

## Primary: left - right

| feature | left | right | difference (95% CI) | one-sided p (left > right) | difference / SD of a |
|---|---|---|---|---|---|
| a = ln(D_LCx / D_LAD) | 76 | 730 | 0.179 (0.137 to 0.22)  | 0.0005 | 0.81 |
| abs(a) | 76 | 730 | -0.0296 (-0.0558 to -0.000657)  | 0.93 |  |
| D_LAD | 76 | 730 | 0.0406 (-0.103 to 0.184) mm | 0.29 |  |
| D_LCx | 76 | 730 | 0.588 (0.437 to 0.743) mm | 0.0005 |  |

Primary row: a. The expected direction is a positive difference. The diameters show which daughter carries it; abs(a), the model feature, has no expected direction (left dominance can make the daughters more or less unequal). The p is one-sided (left > right) in every row and a test only in the primary row.

```