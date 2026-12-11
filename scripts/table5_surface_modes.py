#!/usr/bin/env python
"""table5_surface_modes -- Table 5, modes of pathogenic variants by 7VDV surface.

Acronyms: 7VDV = ATP-bound model.

WHAT IT MAKES
  Counts of pathogenic variants carrying each mode in 7VDV, by the surface of their residue. A variant touching
  several surfaces is counted once, in the order pocket, DNA interface, lobe1-lobe2 interface; "None listed" = none
  of the three (histone-interface residues hold no pathogenic variant). A variant may carry several modes.

INPUT   results/variant_modes.tsv (a4_modes.py)
OUTPUT  tables/table5_surface_modes.tsv: Surface, n, one column per family, Variants
ARGUMENTS  --help only
LIMITATIONS
  * Counts only; the surface tests are in Table 4.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import os
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402
import pandas as pd                                                         # noqa: E402

VM = S.res("variant_modes.tsv")
P = VM[(VM.klass == "P") & VM.n_modes_ATP.notna() & VM.n_modes_APO.notna()].sort_values("pos").copy()
flag = lambda c: P[c].astype(str).str.lower().eq("true")                    # noqa: E731
P["surface"] = np.select([flag("nuc_pocket"), flag("dna_if_7VDV"), flag("interlobe_if_7VDV")],
                         ["Nucleotide pocket", "DNA interface", "Lobe1–lobe2 interface"], "None listed")
rows = []
for s in ["Nucleotide pocket", "DNA interface", "Lobe1–lobe2 interface", "None listed"]:
    d = P[P.surface == s]
    r = {"Surface": s, "n": len(d)}
    for f in S.FAMS:
        r[f] = int(d.modes_ATP.fillna("").str.split("+").apply(lambda m: f in m).sum())
    r["Variants"] = ", ".join(d.variant)
    rows.append(r)
T = pd.DataFrame(rows)
assert T.n.sum() == 50
os.makedirs(S.TABDIR, exist_ok=True)
T.to_csv(os.path.join(S.TABDIR, "table5_surface_modes.tsv"), sep="\t", index=False)
print(T.drop(columns="Variants").to_string(index=False))
