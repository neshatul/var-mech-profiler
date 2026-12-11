#!/usr/bin/env python
"""table4_surfaces -- Table 4, pathogenic-variant enrichment on structural surfaces.

Acronyms: odds ratio (OR); confidence interval (CI); Holm-adjusted permutation p value (p_adj); Cochran-Mantel-Haenszel
(CMH); relative solvent accessibility (RSA); smallest OR detectable with 80 % power (mdOR80); 7VDV = ATP-bound model;
9A0K = apo model.

WHAT IT MAKES
  Per testable surface and state: pathogenic / n, OR (95 % Woolf CI), residue-cluster permutation p, p_adj (Holm over
  the surfaces of a state), CMH p (RSA tertiles), mdOR80. Formats: OR, CI and mdOR80 2 decimals; p 3 decimals or
  "< 0.001".

INPUT   results/main_group_P.tsv (a2_enrichment.py)
OUTPUT  tables/table4_surfaces.tsv
ARGUMENTS  --help only
LIMITATIONS
  * Surfaces overlap; each test compares one surface with all other module variants.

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

G = S.res("main_group_P.tsv")
G = G[(G.group_set == "surface") & G.testable & G.state.isin(["ATP", "APO"])]
order = ["nucleotide pocket", "DNA interface", "lobe1-lobe2 interface", "histone interface", "no listed surface"]
rows = []
for st in ("ATP", "APO"):
    for g in order:
        e = G[(G.state == st) & (G.group == g)]
        if not len(e):
            continue
        e = e.iloc[0]
        rows.append({"Surface": S.SURFACE_NAME[g], "State": C.STATES[st], "Pathogenic/n": "%d/%d" % (e.n_P, e.n_var),
                     "OR (95% CI)": "%.2f (%.2f–%.2f)" % (e.OR, e.ci_lo, e.ci_hi), "p": S.fp(e.p_perm),
                     "p_adj": S.fp(e.holm_perm), "CMH p": S.fp(e.p_cmh), "mdOR80": "%.2f" % e.mdOR80})
T = pd.DataFrame(rows)
os.makedirs(S.TABDIR, exist_ok=True)
T.to_csv(os.path.join(S.TABDIR, "table4_surfaces.tsv"), sep="\t", index=False)
print(T.to_string(index=False))
