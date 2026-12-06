# Registration diagnostics (Sangalli et al. 2009, Section 3)

No group or plaque data read. Smoothing: local polynomial degree 4, Gaussian kernel, bandwidth 3.0 mm. Loess span 20%. LAD only, first 65 mm from the ostium. Per step at most +-5 mm and +-10%; whole warp m in 0.8-1.25, |p| <= 10 mm; overlap with the reference at least 80% of the curve; mean m = 1, mean p = 0; stop when the median gain < 0.01. Rotation: yes (Kabsch, a deviation from Sangalli). Sangalli: similarity mean (SD) 0.80 (0.11) before, 0.93 (0.03) after five iterations. The index is an uncentred correlation, so a coordinate whose derivative keeps one sign along the artery (an artery heading steadily one way) gives a high similarity whatever the alignment; read the derivative figure, not only the number.

## Similarity and warps

Still gaining >= 0.01 in the last iteration: LAD 21.6% of curves.

| artery | curves | iterations | similarity before, mean (SD) | similarity after, mean (SD) | m, mean (SD), range | p mm, mean (SD), range |
|---|---|---|---|---|---|---|
| LAD | 1653 | 2 | 0.908 (0.097); median 0.933 | 0.956 (0.040); median 0.968 | 1.000 (0.130), 0.80 to 1.19 | 0.00 (5.08), -9.7 to 10.0 |

## Window (registered mm from the ostium) by coverage, from lengths only

| artery | curves covering | start | end | length mm | curves kept |
|---|---|---|---|---|---|
| LAD | 100% | - | - | 0.0 | 0 |
| LAD | 95% | 14.3 | 46.1 | 31.8 | 1489 |
| LAD | 90% | 12.8 | 50.8 | 38.0 | 1326 |

## Mean registered segment boundaries (mm from the ostium)

| artery | proximal/mid | mid/distal |
|---|---|---|
| LAD | 24.6 | 53.6 |

## To record before the follow-up outcome is linked (step 10)

Registration (Sangalli 2009 §3): bandwidth 3.0 mm, degree 4, loess span 20%, +-5 mm / +-10% per step, whole warp m 0.8-1.25 and |p| <= 10 mm, overlap >= 80%, median-gain stop, LAD first 65 mm, rotation yes; window LAD a-b mm (fill in from the table above), split at the mean pLAD/mLAD boundary; date.
