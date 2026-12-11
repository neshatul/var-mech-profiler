#!/usr/bin/env python
"""fig03_block_enrichment -- Figure 3, block-level enrichment of pathogenic variants against VUS in both states.

Acronyms: variant of uncertain significance (VUS); area under the receiver operating characteristic curve (AUROC);
cross-validation (CV); confidence interval (CI); Holm-adjusted permutation p value (p_adj); 7VDV = ATP-bound model;
9A0K = apo model.

WHAT IT DRAWS
  A  directed shift D per block (Eq. 5), 7VDV solid bars and 9A0K faded bars; stars = Holm p_adj.
  B  undirected size U = mean r^2 per block (Eq. 4); stars = Holm p_adj.
  C  block-only AUROC with 95 % residue-bootstrap CI (Eqs. 7-9); dashed line, chance (0.5).
  Stars: * < 0.05, ** < 0.01, *** < 0.001 (Holm over 9 blocks x 2 states).

INPUT   results/main_block_tests.tsv, results/main_block_cv.tsv (a2_enrichment.py)
OUTPUT  figures/fig03_block_enrichment.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * The AUROC is an effect size from 50 pathogenic variants; the all-nine-block model overfits (223 varying
    descriptors) and is shown only for comparison.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402
from matplotlib.patches import Patch                                        # noqa: E402

import common as C                                                          # noqa: E402

plt = S.plt
B, CV = S.res("main_block_tests.tsv"), S.res("main_block_cv.tsv")
fig, axs = plt.subplots(1, 3, figsize=(7.2, 4.2), gridspec_kw=dict(width_ratios=[1, 1, 1.15]))
fig.subplots_adjust(left=0.07, right=0.98, top=0.94, bottom=0.36, wspace=0.55)
blk = B[B.kind == "block"]
y = np.arange(len(C.BLOCKS))
for ax, stat, lab in ((axs[0], "D", "Directed shift D\n(reference-set direction)"),
                      (axs[1], "U", "Undirected size U = mean r$^2$")):
    for st in ("ATP", "APO"):
        d = blk[blk.state == st].set_index("set").reindex(C.BLOCKS)
        off = -0.2 if st == "ATP" else 0.2
        ax.barh(y + off, d[stat], height=0.38, color=[S.BLOCK_COLORS[b] for b in C.BLOCKS], edgecolor=S.STATE_COL[st],
                lw=1.0, alpha=1 if st == "ATP" else 0.55)
        for yy, v, q in zip(y + off, d[stat], d["holm_" + stat]):
            if S.stars(q):
                ax.text(max(v, 0) + 0.004, yy, S.stars(q), va="center", fontsize=6)
    ax.set_yticks(y)
    ax.set_yticklabels([C.CODE[b] for b in C.BLOCKS])
    ax.invert_yaxis()
    ax.axvline(0, color="black", lw=0.6)
    ax.set_xlabel(lab)
    ax.grid(axis="x", color="#eeeeee", lw=0.5)
ax = axs[2]
sets = C.BLOCKS + ["all nine blocks"]
for st in ("ATP", "APO"):
    d = CV[CV.state == st].set_index("set").reindex(sets)
    yy = np.arange(len(sets)) + (-0.17 if st == "ATP" else 0.17)
    ax.errorbar(d.auroc, yy, xerr=[d.auroc - d.ci_lo, d.ci_hi - d.auroc], fmt="o", ms=3, color=S.STATE_COL[st],
                lw=0.8, capsize=1.5)
ax.axvline(0.5, color="black", lw=0.6, ls="--")
ax.set_yticks(np.arange(len(sets)))
ax.set_yticklabels([C.CODE.get(b, "All nine blocks") for b in sets])
ax.invert_yaxis()
ax.set_xlim(0.3, 0.95)
ax.set_xlabel("Block-only AUROC,\npathogenic vs VUS")
ax.grid(axis="x", color="#eeeeee", lw=0.5)
for a_, l_ in zip(axs, "ABC"):
    S.letter(a_, l_)
h = [Patch(fc="#bbbbbb", ec=S.STATE_COL["ATP"], lw=1.2, label="7VDV ATP-bound (A, B: solid bars; C: green)"),
     Patch(fc="#dddddd", ec=S.STATE_COL["APO"], lw=1.2, label="9A0K apo (A, B: faded bars; C: purple)")]
h += [Patch(fc=S.BLOCK_COLORS[b], label=S.BLOCK_TEXT[b]) for b in C.BLOCKS]
fig.legend(handles=h, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.115), frameon=False, fontsize=5.6)
S.save(fig, __file__)
