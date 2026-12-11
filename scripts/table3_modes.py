#!/usr/bin/env python
"""table3_modes -- Table 3, mechanistic modes of pathogenic variants against VUS.

Acronyms: variant of uncertain significance (VUS); odds ratio (OR); confidence interval (CI); Holm-adjusted
permutation p value (p_adj); standard deviation (SD); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT MAKES
  Per family and state: pathogenic variants with the mode / pathogenic variants scored (percent), percent of VUS with
  the mode, and OR (95 % Woolf CI; p_adj, Holm over six families per state) in one cell, as printed. A mode is a family Z >= 1 benign SD.
  Formats: OR and CI 2 decimals; percentages as integers; p_adj 3 decimals or "< 0.001".

INPUT   results/mode_enrichment.tsv (a4_modes.py)
OUTPUT  tables/table3_modes.tsv
ARGUMENTS  --help only
LIMITATIONS
  * Coevolution is scored only for variants with an alignment column (43 pathogenic, 366 VUS).

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import os
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import pandas as pd                                                         # noqa: E402

import common as C                                                          # noqa: E402

E_ = S.res("mode_enrichment.tsv")
rows = []
for f in S.FAMS:
    r = {"Mode": f}
    for st in ("ATP", "APO"):
        e = E_[(E_.state == st) & (E_.family == f)].iloc[0]
        n = int(round(e.n_P_mode / e.frac_P_with_mode)) if e.frac_P_with_mode else int(e.n_scored)
        s = C.STATES[st]
        r[s + " Pathogenic"] = "%d/%d (%d%%)" % (e.n_P_mode, n, round(100 * e.n_P_mode / n))
        r[s + " VUS"] = "%d%%" % round(100 * e.frac_rest_with_mode)
        r[s + " OR (95% CI; p_adj)"] = "%.2f (%.2f\u2013%.2f; %s)" % (e.OR, e.ci_lo, e.ci_hi, S.fp(e.holm))
    rows.append(r)
T = pd.DataFrame(rows)
os.makedirs(S.TABDIR, exist_ok=True)
T.to_csv(os.path.join(S.TABDIR, "table3_modes.tsv"), sep="\t", index=False)
print(T.to_string(index=False))
