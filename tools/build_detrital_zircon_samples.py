"""Condense the detrital zircon databases of Puetz et al. (2024) into one table of samples.

The databases (Scientific Data 11, 56; figshare 10.6084/m9.figshare.24852987)
are Excel workbooks with one row per zircon analysis. plateqc needs one row
per sample: where it is, when it was deposited, and how the crystallisation
ages of its grains lie relative to that time. This script reads the workbooks
of accepted non-metamorphic cores (DB8, DB9 and DB10, which together make up
DB7) and writes a single CSV file.

For every sample the lag of a grain is its crystallisation age minus the
estimated stratigraphic age of the sample. Following Cawood et al. (2012) as
applied by Jian et al. (2022), a sample is

    C (extensional)  if the youngest 5% of its grains have a lag above 150 Myr,
    A (convergent)   otherwise, if more than 30% of its grains have a lag below 100 Myr,
    B (collisional)  otherwise.

Usage, from the plate_model_QC folder:

    python tools/build_detrital_zircon_samples.py data/detrital_zircon data/detrital_zircon/puetz2024_samples.csv

Each workbook is read in one pass and only the one output file is written.
"""
import csv
import sys
from pathlib import Path

import numpy as np
import openpyxl

WORKBOOKS = ("DB8", "DB9", "DB10")
COLUMNS = ["key", "sample_id", "lat", "lon", "strat_max_ma", "strat_est_ma", "strat_min_ma", "rock_class2",
           "rock_class3", "n_grains", "youngest_ma", "lag_p05_myr", "lag_p30_myr", "frac_lag_below_100",
           "category", "source"]


def category(lag):
    """Tectonic category of a sample from the lags of its grains (Myr)."""
    if np.percentile(lag, 5) > 150.0:
        return "C"
    return "A" if (lag < 100.0).mean() > 0.30 else "B"


def read_workbook(path):
    """Rows of the output table for one workbook."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    samples = {}
    rows = wb["Samples"].iter_rows(values_only=True)
    head = [" ".join(str(c).split()) if c is not None else "" for c in next(rows)]
    first = lambda name: next(k for k, h in enumerate(head) if h.startswith(name))
    col = {name: first(name) for name in (
        "Ref-Sample Key", "Sample_ID", "Latitude", "Longitude", "Max. Stratigraphic Age",
        "Est. Stratigraphic Age", "Min. Stratigraphic Age", "Class-2 Rock Type", "Class-3 Rock Type")}
    for r in rows:
        if r[col["Ref-Sample Key"]] is not None:
            samples[r[col["Ref-Sample Key"]]] = r
    ages = {}
    rows = wb["UPb_Data"].iter_rows(values_only=True)
    next(rows)
    for r in rows:                         # key, group, grain, best age, stratigraphic age, class, ...
        if r[0] is not None and isinstance(r[3], (int, float)):
            ages.setdefault(r[0], []).append(float(r[3]))
    out = []
    for key, a in ages.items():
        s = samples.get(key)
        if s is None:
            continue
        num = lambda name: s[col[name]] if isinstance(s[col[name]], (int, float)) else float("nan")
        est = num("Est. Stratigraphic Age")
        if not np.isfinite(est) or not np.isfinite(num("Latitude")) or not np.isfinite(num("Longitude")):
            continue
        a = np.array(a)
        lag = a - est
        out.append([key, s[col["Sample_ID"]], num("Latitude"), num("Longitude"), num("Max. Stratigraphic Age"),
                    est, num("Min. Stratigraphic Age"), s[col["Class-2 Rock Type"]], s[col["Class-3 Rock Type"]],
                    len(a), round(float(a.min()), 2), round(float(np.percentile(lag, 5)), 2),
                    round(float(np.percentile(lag, 30)), 2), round(float((lag < 100.0).mean()), 4),
                    category(lag), Path(path).name.split(" ")[0]])
    return out


def main(folder, target, only=None):
    """Read the workbooks in `folder` and write `target`; `only` restricts the run to one workbook and
    appends, so that the job can be split."""
    folder, target = Path(folder), Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    new = not target.exists() or only is None
    with open(target, "w" if new else "a", newline="") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow(COLUMNS)
        for name in WORKBOOKS if only is None else (only,):
            path = next(folder.glob(f"{name} *.xlsx"))
            rows = read_workbook(path)
            w.writerows(rows)
            print(f"{path.name}: {len(rows)} samples")


if __name__ == "__main__":
    main(*sys.argv[1:4])
