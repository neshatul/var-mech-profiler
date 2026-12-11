#!/usr/bin/env python
"""check_results -- compare a fresh run (results/) with the published outputs (expected/), table by table.

Acronyms: tab-separated values (TSV).

WHAT IT REPORTS
  For every TSV in expected/: rows, shared columns, the largest relative difference of numeric columns (tolerance 1e-4,
  the precision of the 5-significant-digit files) and mismatches of text columns; for reference.npz the largest
  absolute difference of every array. A run of run_analysis.sh with the default settings gives 0 differences, because
  every random step uses the fixed seed 20261112 in a fixed order.

ARGUMENTS
  --results DIR   (default results)    --expected DIR  (default expected)
LIMITATIONS
  * The repository does not ship expected/; the script stops if that folder holds no TSV or reference.npz. Only the
    files present in expected/ are compared, so a partial set (for example Supplementary Data S1-S6) works.
  * Other versions of numpy, scipy or scikit-learn can change the random streams or the solver, and so the permutation
    p values in the third decimal and the AUROC in the third decimal. requirements.txt lists the tested versions.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=os.path.join(ROOT, "results"))
    ap.add_argument("--expected", default=os.path.join(ROOT, "expected"))
    a = ap.parse_args(argv)
    bad = 0
    if not glob.glob(os.path.join(a.expected, "*.tsv")) and not os.path.exists(os.path.join(a.expected, "reference.npz")):
        sys.exit("[stop] no expected outputs in %s. The repository does not ship them: copy the published outputs "
                 "(Supplementary Data S1-S6) into that folder, or give --expected DIR." % a.expected)
    for pe in sorted(glob.glob(os.path.join(a.expected, "*.tsv"))):
        n = os.path.basename(pe)
        pr = os.path.join(a.results, n)
        if not os.path.exists(pr):
            print("%-32s MISSING in results" % n)
            bad += 1
            continue
        A, B = pd.read_csv(pe, sep="\t"), pd.read_csv(pr, sep="\t")
        if len(A) != len(B):
            print("%-32s ROWS expected %d, results %d" % (n, len(A), len(B)))
            bad += 1
            continue
        worst, notes = 0.0, []
        for c in [c for c in A.columns if c in B.columns]:
            x, y = A[c], B[c]
            if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
                x, y = x.to_numpy(float), y.to_numpy(float)
                if (np.isfinite(x) != np.isfinite(y)).any():
                    notes.append("%s missing-value pattern" % c)
                ok = np.isfinite(x) & np.isfinite(y)
                if ok.any():
                    rel = np.abs(x[ok] - y[ok]) / np.maximum(np.abs(x[ok]), 1e-3)
                    worst = max(worst, float(rel.max()))
                    if rel.max() > 1e-4:
                        notes.append("%s rel %.2g" % (c, rel.max()))
            elif (x.fillna("").astype(str) != y.fillna("").astype(str)).any():
                notes.append("%s text" % c)
        bad += bool(notes)
        print("%-32s %s rows %d, worst rel %.1e %s" % (n, "DIFF" if notes else "OK  ", len(A), worst, "; ".join(notes[:5])))
    pe = os.path.join(a.expected, "reference.npz")
    if os.path.exists(pe):
        ze, zr = np.load(pe, allow_pickle=True), np.load(os.path.join(a.results, "reference.npz"), allow_pickle=True)
        d = max(float(np.nanmax(np.abs(np.asarray(ze[k], float) - np.asarray(zr[k], float))))
                for k in ze.files if ze[k].dtype.kind in "fi")
        print("reference.npz                    max |diff| %.1e" % d)
        bad += d > 1e-9
    print("[summary] files with differences: %d" % bad)
    return int(bad > 0)


if __name__ == "__main__":
    sys.exit(main())
