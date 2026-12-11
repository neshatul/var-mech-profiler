#!/usr/bin/env python
"""fig11_candidates -- Figure 11, VUS that share the mode profile of pathogenic variants.

Acronyms: variant of uncertain significance (VUS); conflicting classifications of pathogenicity (CCP); standard
deviation (SD); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT DRAWS
  The candidate VUS of a4_modes.py (rule: a coevolution mode in 7VDV or 9A0K, at least two modes in 7VDV or 9A0K,
  and a residue on a 7VDV surface enriched for pathogenic variants: nucleotide pocket, DNA interface or lobe1-lobe2
  interface), ordered by 7VDV coevolution Z. Same layout and symbols as Figure 9 (modemap.py). A dagger after a
  name marks a CCP variant.

INPUT   results/candidates.tsv (a4_modes.py)
OUTPUT  figures/fig11_candidates.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * The rule is descriptive and has no error rate; it captures 21 of the 50 pathogenic variants.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
from matplotlib.patches import Patch                                        # noqa: E402

import modemap as MM                                                        # noqa: E402

Cd = S.res("candidates.tsv")
fig = S.plt.figure(figsize=(7.2, 7.6))
lab = [v + (" †" if k == "CCP" else "") for v, k in zip(Cd.variant, Cd.klass)]
ax, ax2, im = MM.draw(fig, Cd, [0.12, 0.1, 0.44, 0.83], lab, fs_rows=5.2)
MM.keys(fig, im, 0.8, 0.93, extra=[Patch(fc="white", ec="white", label="†  Conflicting classifications (CCP)")])
S.save(fig, __file__)
