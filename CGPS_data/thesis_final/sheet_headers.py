"""Column headers of Kit's corrected BL and FU sheets (2026-12-07), in the format of the old header lists.

    python CGPS_data/thesis_final/sheet_headers.py [--out DIR]

Writes BL_headers.csv and FU_headers.csv (#, column, dtype, non_missing) to --out (default results/), one row per
column, no values. A non-missing count below MIN_CELL is written as "<5". Replaces the stale header lists of the old
1,801-patient files in outdated/thesis_retired/data/ (user, 2026-12-10: check which columns the scripts read still
exist after scan_age was missing).
"""

import argparse
from pathlib import Path

import pandas as pd

import helpers


def headers(path):
    df = helpers.load(path)
    n = df.notna().sum()
    return pd.DataFrame({"column": df.columns, "dtype": df.dtypes.astype(str).values,
                         "non_missing": [str(k) if k >= helpers.MIN_CELL or k == 0 else f"<{helpers.MIN_CELL}"
                                         for k in n.values]}).rename_axis("#")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results"))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for visit, path in (("BL", helpers.BL_PATH), ("FU", helpers.FU_PATH)):
        H = headers(path)
        H.to_csv(out / f"{visit}_headers.csv")
        print(f"{visit}: {len(H)} columns -> {out / f'{visit}_headers.csv'}")


if __name__ == "__main__":
    main()
