# Lumen prediction format (lumen_probe.py)

```
56560 files in /data/kimbr/predictions_CGPS-10Y_folds_01234
  BL: 16cls.nii.gz 1797, 16cls_ostium_pruned.nii.gz 1797, 29cls.nii.gz 1797, 29cls_ostium_pruned.nii.gz 1797, 3cls.nii.gz 1797, 3cls_ostium_pruned.nii.gz 1797, coronary_left_centerline.vtk 1797, coronary_left_centerline_ostium_pruned.vtk 1797, coronary_right_centerline.vtk 1797, coronary_right_centerline_ostium_pruned.vtk 1797, lumen_surface.vtk 1797, lumen_surface_ostium_pruned.vtk 1797, npz 1797, ostia.json 1797, outer_surface.vtk 1797, outer_surface_ostium_pruned.vtk 1797, pkl 1797
  FU: 16cls.nii.gz 1530, 16cls_ostium_pruned.nii.gz 1530, 29cls.nii.gz 1530, 29cls_ostium_pruned.nii.gz 1530, 3cls.nii.gz 1530, 3cls_ostium_pruned.nii.gz 1530, coronary_left_centerline.vtk 1530, coronary_left_centerline_ostium_pruned.vtk 1530, coronary_right_centerline.vtk 1530, coronary_right_centerline_ostium_pruned.vtk 1530, lumen_surface.vtk 1530, lumen_surface_ostium_pruned.vtk 1530, npz 1530, ostia.json 1530, outer_surface.vtk 1530, outer_surface_ostium_pruned.vtk 1530, pkl 1530
  other entries: dataset.json, evaluation, plans.json, predict_from_raw_data_args.json, totalsegmentator

Participants:
  BL lumen surface predicted                       1797
  Medis trees                                       600
    with a predicted BL lumen                       600
  with BL Medis lumen contours                      593
    and a Medis tree and a predicted lumen          593
  with Medis lumen named pLAD/LAD and pCx/LCx       84
    and a Medis tree and a predicted lumen          84
  (an upper bound: whether the contours cover 5-10 mm from O is decided after the trees are divided)

=== participant 1
  lumen_surface_ostium_pruned.vtk  (6044 kB)
    first line: # vtk DataFile Version 5.1
    67844 points; bounds [   -36.1,     96.9] [   -43.5,     58.9] [  1791.1,   1887.1]
    cells: POLYGONS 135676 (lengths 3-3)
    consecutive point spacing: median 0.301, 95th pct 4.104
  lumen_surface.vtk  (6150 kB)
    first line: # vtk DataFile Version 5.1
    69031 points; bounds [   -36.1,     96.9] [   -43.5,     58.9] [  1791.1,   1887.1]
    cells: POLYGONS 138014 (lengths 3-3)
    consecutive point spacing: median 0.302, 95th pct 4.265
  outer_surface_ostium_pruned.vtk  (6280 kB)
    first line: # vtk DataFile Version 5.1
    70438 points; bounds [   -36.1,     97.0] [   -43.5,     58.9] [  1791.1,   1887.3]
    cells: POLYGONS 140864 (lengths 3-3)
    consecutive point spacing: median 0.301, 95th pct 4.531
  coronary_left_centerline_ostium_pruned.vtk  (43 kB)
    first line: # vtk DataFile Version 5.1
    1365 points; bounds [    16.5,     96.8] [   -42.9,     58.4] [  1791.8,   1885.0]
    cells: LINES 19 (lengths 2-304)
    consecutive point spacing: median 0.476, 95th pct 0.500
    point_data:
    segment_voted: dtype int64, shape (1365,), 7 distinct; first: 1, 2, 3, 4, 6, 7, 8
    cell_data:
    branch_id: dtype int64, shape (19,), 19 distinct; first: 3, 4, 5, 6, 7, 8, 9, 10
    parent: dtype int64, shape (19,), 10 distinct; first: -1, 3, 4, 5, 6, 9, 10, 11
    root_seed: dtype int64, shape (19,), 1 distinct; first: 0
    segment_label: dtype int64, shape (19,), 6 distinct; first: 1, 2, 3, 4, 6, 7
    termination: dtype object, shape (19,), 1 distinct; first: skeleton_end
    segment_voted: dtype int64, shape (19,), 7 distinct; first: 1, 2, 3, 4, 6, 7, 8
    field_data:
    step_mm: dtype float64, shape (1,), 1 distinct; first: 0.5
    seed_points: dtype float64, shape (6,), 6 distinct; first: -9.916, 1.707, 14.831, 22.661, 1855.545, 1880.6
    seed_sides: dtype int64, shape (2,), 2 distinct; first: 0, 1
    ostia_predicted: dtype int64, shape (1,), 1 distinct; first: 1
  npz: 4 arrays
    probabilities_uint8: dtype uint8, shape (16, 395, 239, 311)
    bbox: dtype int64, shape (3, 2)
    bbox: dtype int64, shape (3, 2), 3 distinct; first: [108, 503], [118, 357], [154, 465]
      min 108, max 503
    shape: dtype int64, shape (4,)
    shape: dtype int64, shape (4,), 2 distinct; first: 16, 512
      min 16, max 512
    fill: dtype uint8, shape (16,)
    fill: dtype uint8, shape (16,), 2 distinct; first: 0, 255
      min 0, max 255
  pkl:
    dict, 5 keys
      ['sitk_stuff']
        dict, 3 keys
          ['spacing']
            tuple, length 3
          ['origin']
            tuple, length 3
          ['direction']
            tuple, length 9
      ['spacing']
        list, length 3
          first element:
            float64 float64 ()
          element types: {'float64': 3}
      ['shape_before_cropping']
        tuple, length 3
          first element:
            int
          element types: {'int': 3}
      ['bbox_used_for_cropping']
        list, length 3
          first element:
            list, length 2
          element types: {'list': 3}
      ['shape_after_cropping_and_before_resampling']
        tuple, length 3
          first element:
            int
          element types: {'int': 3}
  ostia.json: {"source": "predicted", "ostia": [{"point_mm": [14.831, 22.661, 1880.6], "side": "left"}, {"point_mm": [-9.916, 1.707, 1855.545], "side": "right"}], "method": {"left": "aorta", "right": "aorta"}, "aorta_mask": true, "aorta_mm": [0.4703298792114977, 1.1854199770050806], "mahal2": 8.537886001203745}
  left centerline against /data/kimbr/centerlines_for_mathilde: 1365 / 1365 points, distance new to old median 0.000, max 0.000 mm
  right centerline against /data/kimbr/centerlines_for_mathilde: 550 / 550 points, distance new to old median 0.000, max 0.000 mm
  Medis lumen d1: 29184 rings (cells), bounds [    29.5,     97.5] [   -10.3,     15.7] [  1821.0,   1883.4]; ring points to the nearest predicted surface vertex median 0.30, 90th pct 0.57 mm; Medis ring diameter median 0.19 mm
  Medis lumen dcx: 7552 rings (cells), bounds [    33.4,     39.5] [    51.6,     57.6] [  1828.9,   1857.1]; ring points to the nearest predicted surface vertex median 0.35, 90th pct 0.68 mm; Medis ring diameter median 0.19 mm
  Medis lumen dlad: 24576 rings (cells), bounds [    43.6,     71.6] [   -43.5,     -9.9] [  1793.6,   1870.9]; ring points to the nearest predicted surface vertex median 0.25, 90th pct 0.48 mm; Medis ring diameter median 0.19 mm
  Medis lumen drca: 7680 rings (cells), bounds [   -26.0,     -7.0] [    -9.9,     16.0] [  1797.9,   1803.7]; ring points to the nearest predicted surface vertex median 0.23, 90th pct 0.50 mm; Medis ring diameter median 0.24 mm
  Medis lumen im: 19456 rings (cells), bounds [    30.7,     83.9] [    17.5,     27.7] [  1843.5,   1885.4]; ring points to the nearest predicted surface vertex median 0.37, 90th pct 4.86 mm; Medis ring diameter median 0.18 mm
  Medis lumen mcx: 7680 rings (cells), bounds [    28.6,     39.1] [    35.7,     53.8] [  1856.0,   1877.7]; ring points to the nearest predicted surface vertex median 0.24, 90th pct 0.50 mm; Medis ring diameter median 0.21 mm
  Medis lumen mlad: 8704 rings (cells), bounds [    28.0,     47.0] [   -12.5,     14.1] [  1869.4,   1880.9]; ring points to the nearest predicted surface vertex median 0.27, 90th pct 0.50 mm; Medis ring diameter median 0.20 mm
  Medis lumen mrca: 11520 rings (cells), bounds [   -36.0,    -23.9] [   -17.1,     -5.3] [  1799.6,   1837.1]; ring points to the nearest predicted surface vertex median 0.22, 90th pct 0.45 mm; Medis ring diameter median 0.24 mm
  Medis lumen om2: 15872 rings (cells), bounds [    37.1,     76.7] [    38.5,     58.9] [  1829.5,   1859.7]; ring points to the nearest predicted surface vertex median 0.46, 90th pct 5.47 mm; Medis ring diameter median 0.18 mm
  Medis lumen pcx: 5632 rings (cells), bounds [    27.8,     35.5] [    18.7,     36.8] [  1873.0,   1886.5]; ring points to the nearest predicted surface vertex median 0.26, 90th pct 0.52 mm; Medis ring diameter median 0.22 mm
  Medis lumen pda: 9216 rings (cells), bounds [    -8.3,     23.9] [     9.6,     18.7] [  1793.5,   1800.9]; ring points to the nearest predicted surface vertex median 0.26, 90th pct 0.50 mm; Medis ring diameter median 0.20 mm
  Medis lumen plad: 1408 rings (cells), bounds [    26.2,     32.2] [    12.7,     18.5] [  1878.7,   1884.8]; ring points to the nearest predicted surface vertex median 0.31, 90th pct 0.63 mm; Medis ring diameter median 0.27 mm
  Medis lumen prca: 10240 rings (cells), bounds [   -27.6,     -4.1] [   -13.0,      6.7] [  1834.5,   1859.1]; ring points to the nearest predicted surface vertex median 0.22, 90th pct 0.54 mm; Medis ring diameter median 0.25 mm
  predicted lumen surface bounds [   -36.1,     96.9] [   -43.5,     58.9] [  1791.1,   1887.1]

=== participant 2
  lumen_surface_ostium_pruned.vtk  (5184 kB)
    first line: # vtk DataFile Version 5.1
    58224 points; bounds [   -10.2,    103.6] [   -82.7,     13.6] [  1876.0,   1963.5]
    cells: POLYGONS 116420 (lengths 3-3)
    consecutive point spacing: median 0.303, 95th pct 3.367
  lumen_surface.vtk  (5213 kB)
    first line: # vtk DataFile Version 5.1
    58542 points; bounds [   -10.2,    103.8] [   -82.7,     13.6] [  1868.3,   1963.5]
    cells: POLYGONS 117044 (lengths 3-3)
    consecutive point spacing: median 0.302, 95th pct 3.363
  outer_surface_ostium_pruned.vtk  (5445 kB)
    first line: # vtk DataFile Version 5.1
    61086 points; bounds [   -10.2,    103.6] [   -82.7,     13.6] [  1876.0,   1963.5]
    cells: POLYGONS 122144 (lengths 3-3)
    consecutive point spacing: median 0.302, 95th pct 3.907
  coronary_left_centerline_ostium_pruned.vtk  (50 kB)
    first line: # vtk DataFile Version 5.1
    1561 points; bounds [    26.5,    103.2] [   -81.8,     12.5] [  1877.2,   1962.8]
    cells: LINES 19 (lengths 2-245)
    consecutive point spacing: median 0.472, 95th pct 0.500
    point_data:
    segment_voted: dtype int64, shape (1561,), 9 distinct; first: 1, 2, 3, 4, 5, 6, 7, 13
    cell_data:
    branch_id: dtype int64, shape (19,), 19 distinct; first: 1, 2, 3, 4, 5, 6, 7, 8
    parent: dtype int64, shape (19,), 10 distinct; first: -1, 1, 2, 3, 5, 6, 8, 10
    root_seed: dtype int64, shape (19,), 1 distinct; first: 0
    segment_label: dtype int64, shape (19,), 8 distinct; first: 1, 2, 3, 4, 5, 6, 7, 13
    termination: dtype object, shape (19,), 1 distinct; first: skeleton_end
    segment_voted: dtype int64, shape (19,), 9 distinct; first: 1, 2, 3, 4, 5, 6, 7, 13
    field_data:
    step_mm: dtype float64, shape (1,), 1 distinct; first: 0.5
    seed_points: dtype float64, shape (6,), 6 distinct; first: -45.505, -22.244, 14.716, 26.052, 1941.002, 1960.513
    seed_sides: dtype int64, shape (2,), 2 distinct; first: 0, 1
    ostia_predicted: dtype int64, shape (1,), 1 distinct; first: 1
  npz: 4 arrays
    probabilities_uint8: dtype uint8, shape (16, 384, 310, 334)
    bbox: dtype int64, shape (3, 2)
    bbox: dtype int64, shape (3, 2), 3 distinct; first: [70, 454], [101, 411], [126, 460]
      min 70, max 460
    shape: dtype int64, shape (4,)
    shape: dtype int64, shape (4,), 2 distinct; first: 16, 512
      min 16, max 512
    fill: dtype uint8, shape (16,)
    fill: dtype uint8, shape (16,), 2 distinct; first: 0, 255
      min 0, max 255
  pkl:
    dict, 5 keys
      ['sitk_stuff']
        dict, 3 keys
          ['spacing']
            tuple, length 3
          ['origin']
            tuple, length 3
          ['direction']
            tuple, length 9
      ['spacing']
        list, length 3
          first element:
            float64 float64 ()
          element types: {'float64': 3}
      ['shape_before_cropping']
        tuple, length 3
          first element:
            int
          element types: {'int': 3}
      ['bbox_used_for_cropping']
        list, length 3
          first element:
            list, length 2
          element types: {'list': 3}
      ['shape_after_cropping_and_before_resampling']
        tuple, length 3
          first element:
            int
          element types: {'int': 3}
  ostia.json: {"source": "predicted", "ostia": [{"point_mm": [26.052, -22.244, 1960.513], "side": "left"}, {"point_mm": [14.716, -45.505, 1941.002], "side": "right"}], "method": {"left": "aorta", "right": "aorta"}, "aorta_mask": true, "aorta_mm": [1.1536083265747783, -0.13569395386775604], "mahal2": 0.807003376918803}
  left centerline against /data/kimbr/centerlines_for_mathilde: 1561 / 1561 points, distance new to old median 0.000, max 0.000 mm
  right centerline against /data/kimbr/centerlines_for_mathilde: 330 / 330 points, distance new to old median 0.000, max 0.000 mm
  Medis lumen cx: 19456 rings (cells), bounds [    29.4,     53.2] [   -10.5,     13.9] [  1899.4,   1955.6]; ring points to the nearest predicted surface vertex median 0.29, 90th pct 0.69 mm; Medis ring diameter median 0.20 mm
  Medis lumen d2: 16640 rings (cells), bounds [    55.1,     96.9] [   -55.8,    -33.6] [  1919.9,   1960.1]; ring points to the nearest predicted surface vertex median 0.28, 90th pct 0.53 mm; Medis ring diameter median 0.19 mm
  Medis lumen dlad: 23936 rings (cells), bounds [    53.0,     81.6] [   -83.0,    -35.3] [  1891.7,   1959.4]; ring points to the nearest predicted surface vertex median 0.25, 90th pct 0.49 mm; Medis ring diameter median 0.19 mm
  Medis lumen drca: 12928 rings (cells), bounds [     8.1,     51.3] [   -35.8,    -20.3] [  1875.5,   1888.6]; ring points to the nearest predicted surface vertex median 0.29, 90th pct 0.67 mm; Medis ring diameter median 0.19 mm
  Medis lumen mlad: 2944 rings (cells), bounds [    46.3,     55.3] [   -36.4,    -26.5] [  1957.2,   1962.2]; ring points to the nearest predicted surface vertex median 0.32, 90th pct 0.60 mm; Medis ring diameter median 0.22 mm
  Medis lumen mrca: 21120 rings (cells), bounds [   -10.1,      9.8] [   -66.0,    -31.0] [  1884.5,   1935.4]; ring points to the nearest predicted surface vertex median 0.22, 90th pct 0.44 mm; Medis ring diameter median 0.22 mm
  Medis lumen pcx: 4480 rings (cells), bounds [    34.5,     47.3] [   -22.7,     -7.7] [  1952.3,   1963.6]; ring points to the nearest predicted surface vertex median 0.29, 90th pct 0.52 mm; Medis ring diameter median 0.23 mm
  Medis lumen pda: 2048 rings (cells), bounds [    49.8,     57.1] [   -39.7,    -33.4] [  1874.0,   1878.1]; ring points to the nearest predicted surface vertex median 4.80, 90th pct 7.92 mm; Medis ring diameter median 0.18 mm
  Medis lumen plad: 3328 rings (cells), bounds [    35.8,     48.0] [   -28.8,    -20.2] [  1958.2,   1963.8]; ring points to the nearest predicted surface vertex median 0.31, 90th pct 0.55 mm; Medis ring diameter median 0.25 mm
  Medis lumen prca: 4096 rings (cells), bounds [     4.4,     16.7] [   -55.1,    -41.7] [  1932.6,   1943.5]; ring points to the nearest predicted surface vertex median 0.20, 90th pct 0.76 mm; Medis ring diameter median 0.24 mm
  predicted lumen surface bounds [   -10.2,    103.6] [   -82.7,     13.6] [  1876.0,   1963.5]

=== participant 3
  lumen_surface_ostium_pruned.vtk  (3553 kB)
    first line: # vtk DataFile Version 5.1
    40193 points; bounds [   -10.1,    100.6] [   -73.2,     12.9] [  1867.2,   1946.3]
    cells: POLYGONS 80370 (lengths 3-3)
    consecutive point spacing: median 0.300, 95th pct 4.437
  lumen_surface.vtk  (4065 kB)
    first line: # vtk DataFile Version 5.1
    45842 points; bounds [   -10.1,    100.6] [   -73.2,     12.9] [  1849.8,   1946.2]
    cells: POLYGONS 91628 (lengths 3-3)
    consecutive point spacing: median 0.303, 95th pct 4.184
  outer_surface_ostium_pruned.vtk  (3746 kB)
    first line: # vtk DataFile Version 5.1
    42314 points; bounds [   -10.0,    100.6] [   -73.2,     12.9] [  1867.2,   1946.3]
    cells: POLYGONS 84616 (lengths 3-3)
    consecutive point spacing: median 0.299, 95th pct 5.418
  coronary_left_centerline_ostium_pruned.vtk  (21 kB)
    first line: # vtk DataFile Version 5.1
    655 points; bounds [    30.9,    100.0] [   -72.3,     12.3] [  1889.5,   1944.2]
    cells: LINES 9 (lengths 19-148)
    consecutive point spacing: median 0.477, 95th pct 0.500
    point_data:
    segment_voted: dtype int64, shape (655,), 6 distinct; first: 1, 2, 3, 4, 5, 14
    cell_data:
    branch_id: dtype int64, shape (9,), 9 distinct; first: 183, 184, 185, 186, 187, 188, 189, 190
    parent: dtype int64, shape (9,), 5 distinct; first: -1, 183, 185, 187, 189
    root_seed: dtype int64, shape (9,), 1 distinct; first: 0
    segment_label: dtype int64, shape (9,), 6 distinct; first: 1, 2, 3, 4, 5, 14
    termination: dtype object, shape (9,), 1 distinct; first: skeleton_end
    segment_voted: dtype int64, shape (9,), 6 distinct; first: 1, 2, 3, 4, 5, 14
    field_data:
    step_mm: dtype float64, shape (1,), 1 distinct; first: 0.5
    seed_points: dtype float64, shape (6,), 6 distinct; first: -48.593, -22.069, 13.809, 28.988, 1926.305, 1943.482
    seed_sides: dtype int64, shape (2,), 2 distinct; first: 0, 1
    ostia_predicted: dtype int64, shape (1,), 1 distinct; first: 1
  npz: 4 arrays
    probabilities_uint8: dtype uint8, shape (16, 474, 317, 299)
    bbox: dtype int64, shape (3, 2)
    bbox: dtype int64, shape (3, 2), 3 distinct; first: [61, 378], [69, 543], [129, 428]
      min 61, max 543
    shape: dtype int64, shape (4,)
    shape: dtype int64, shape (4,), 3 distinct; first: 16, 512, 560
      min 16, max 560
    fill: dtype uint8, shape (16,)
    fill: dtype uint8, shape (16,), 2 distinct; first: 0, 255
      min 0, max 255
  pkl:
    dict, 5 keys
      ['sitk_stuff']
        dict, 3 keys
          ['spacing']
            tuple, length 3
          ['origin']
            tuple, length 3
          ['direction']
            tuple, length 9
      ['spacing']
        list, length 3
          first element:
            float64 float64 ()
          element types: {'float64': 3}
      ['shape_before_cropping']
        tuple, length 3
          first element:
            int
          element types: {'int': 3}
      ['bbox_used_for_cropping']
        list, length 3
          first element:
            list, length 2
          element types: {'list': 3}
      ['shape_after_cropping_and_before_resampling']
        tuple, length 3
          first element:
            int
          element types: {'int': 3}
  ostia.json: {"source": "predicted", "ostia": [{"point_mm": [28.988, -22.069, 1943.482], "side": "left"}, {"point_mm": [13.809, -48.593, 1926.305], "side": "right"}], "method": {"left": "aorta", "right": "aorta"}, "aorta_mask": true, "aorta_mm": [1.6717785051655092, 1.3069740547227167], "mahal2": 0.5965790776837067}
  left centerline against /data/kimbr/centerlines_for_mathilde: 655 / 655 points, distance new to old median 0.000, max 0.000 mm
  right centerline against /data/kimbr/centerlines_for_mathilde: 565 / 565 points, distance new to old median 0.000, max 0.000 mm
  Medis lumen dlad: 30208 rings (cells), bounds [    60.8,    109.2] [   -75.0,    -33.9] [  1861.7,   1942.9]; ring points to the nearest predicted surface vertex median 0.45, 90th pct 17.02 mm; Medis ring diameter median 0.23 mm
  Medis lumen drca: 11264 rings (cells), bounds [    -4.6,     17.6] [   -59.8,    -22.1] [  1848.2,   1857.6]; ring points to the nearest predicted surface vertex median 31.09, 90th pct 45.56 mm; Medis ring diameter median 0.26 mm
  Medis lumen mlad: 4224 rings (cells), bounds [    47.1,     62.8] [   -36.7,    -24.4] [  1939.5,   1944.5]; ring points to the nearest predicted surface vertex median 0.33, 90th pct 0.73 mm; Medis ring diameter median 0.24 mm
  Medis lumen mrca: 8448 rings (cells), bounds [   -10.8,     -1.1] [   -72.4,    -57.5] [  1854.8,   1885.7]; ring points to the nearest predicted surface vertex median 0.93, 90th pct 9.99 mm; Medis ring diameter median 0.26 mm
  Medis lumen pcx: 2816 rings (cells), bounds [    38.4,     47.7] [   -23.2,    -15.1] [  1937.1,   1945.3]; ring points to the nearest predicted surface vertex median 0.29, 90th pct 0.65 mm; Medis ring diameter median 0.23 mm
  Medis lumen pda: 15104 rings (cells), bounds [    15.6,     65.5] [   -34.7,    -14.6] [  1842.1,   1854.6]; ring points to the nearest predicted surface vertex median 67.99, 90th pct 74.45 mm; Medis ring diameter median 0.20 mm
  Medis lumen plad: 2944 rings (cells), bounds [    38.9,     51.0] [   -27.4,    -19.2] [  1939.8,   1945.9]; ring points to the nearest predicted surface vertex median 0.34, 90th pct 0.65 mm; Medis ring diameter median 0.28 mm
  Medis lumen prca: 13056 rings (cells), bounds [    -7.4,     17.4] [   -71.3,    -47.6] [  1883.7,   1926.2]; ring points to the nearest predicted surface vertex median 0.29, 90th pct 0.67 mm; Medis ring diameter median 0.29 mm
  predicted lumen surface bounds [   -10.1,    100.6] [   -73.2,     12.9] [  1867.2,   1946.3]

```