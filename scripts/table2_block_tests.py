#!/usr/bin/env python
"""table2_block_tests -- Table 2, block-level tests of pathogenic variants against VUS.

Acronyms: variant of uncertain significance (VUS); Holm-adjusted permutation p value (p_adj); area under the receiver
operating characteristic curve (AUROC); confidence interval (CI); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT MAKES
  Per block and state: directed shift D (p_adj), undirected size U (p_adj), block-only cross-validated AUROC (95 % CI).
  Formats: D and AUROC 2 decimals; U 3 decimals (U is a mean squared correlation, mostly below 0.05, and 2 decimals
  would print most blocks as 0.00 or 0.01); p_adj 3 decimals, "< 0.001" below that, and a 4th decimal only where
  rounding would cross 0.05. Holm over 9 blocks x 2 states.

INPUT   results/main_block_tests.tsv, results/main_block_cv.tsv (a2_enrichment.py)
OUTPUT  tables/table2_block_tests.tsv
ARGUMENTS  --help only
LIMITATIONS
  * The all-nine-block AUROC is given for comparison only; it has no D or U.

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

B, CV = S.res("main_block_tests.tsv"), S.res("main_block_cv.tsv")
rows = []
for b in C.BLOCKS + ["all nine blocks"]:
    r = {"Block": C.CODE.get(b, "All nine")}
    for stat in ("D", "U"):
        for st in ("ATP", "APO"):
            e = B[(B.state == st) & (B.set == b)]
            r["%s %s (p_adj)" % (stat, C.STATES[st])] = "–" if not len(e) else "%s (%s)" % (
                ("%.2f" if stat == "D" else "%.3f") % e[stat].iloc[0], S.fp(e["holm_" + stat].iloc[0]))
    for st in ("ATP", "APO"):
        e = CV[(CV.state == st) & (CV.set == b)].iloc[0]
        r["AUROC %s (95%% CI)" % C.STATES[st]] = "%.2f (%.2f–%.2f)" % (e.auroc, e.ci_lo, e.ci_hi)
    rows.append(r)
T = pd.DataFrame(rows)
os.makedirs(S.TABDIR, exist_ok=True)
T.to_csv(os.path.join(S.TABDIR, "table2_block_tests.tsv"), sep="\t", index=False)
print(T.to_string(index=False))
