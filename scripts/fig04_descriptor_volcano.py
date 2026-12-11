#!/usr/bin/env python
"""fig04_descriptor_volcano -- Figure 4, descriptor-level tests colored by block (no individual labels).

Acronyms: variant of uncertain significance (VUS); Benjamini-Hochberg (BH); adjusted p value (p_adj); 7VDV = ATP-bound
model; 9A0K = apo model.

WHAT IT DRAWS
  A (7VDV) and B (9A0K): each point is one varying descriptor; x = rank-biserial r of pathogenic vs VUS (> 0: higher in
  pathogenic variants), y = -log10 of the residue-cluster permutation p (10,000 permutations; smallest p 1e-4).
  Color and marker = descriptor block. Dashed line = the largest p with BH p_adj < 0.05 in that state. The same plot
  with every significant descriptor numbered and named is Supplementary Fig. S2 (figS2_descriptor_volcano_labeled.py).

INPUT   results/main_feature_tests.tsv (a2_enrichment.py)
OUTPUT  figures/fig04_descriptor_volcano.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * Constant descriptors (no variation among SMARCA4 variants) are not shown.
  * Potts descriptors are tested on the 409 variants whose residue has an alignment column.
  * Points of the same block are correlated (wild-type, mutant and difference forms of one quantity).

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402
import numpy as np                                                          # noqa: E402

import common as C                                                          # noqa: E402

plt = S.plt


def panel(ax, d, st):
    """volcano of one state; returns the significant descriptors sorted by p"""
    for b in C.BLOCKS:
        e = d[d.block == b]
        ax.scatter(e.r, -np.log10(e.p), s=9, color=S.BLOCK_COLORS[b],
                   edgecolor="#333333" if b in S.BLOCK_HATCH else "none", lw=0.4,
                   marker="s" if b in S.BLOCK_HATCH else "o", label=S.BLOCK_TEXT[b], alpha=0.9)
    qline = d.loc[d.q_bh < 0.05, "p"].max()
    if np.isfinite(qline):
        ax.axhline(-np.log10(qline), color="black", lw=0.6, ls="--")
        ax.text(-0.68, -np.log10(qline) + 0.06, "BH $p_\\mathrm{adj}$ = 0.05", fontsize=5.5)
    ax.axvline(0, color="#888888", lw=0.5)
    ax.set_xlim(-0.72, 0.6)
    ax.set_ylim(-0.15, 4.55)
    ax.set_xlabel("Rank-biserial r (> 0: higher in pathogenic)")
    ax.grid(color="#f0f0f0", lw=0.5)
    S.state_tag(ax, st, x=0.5, y=0.98, ha="center")
    return d[d.q_bh < 0.05].sort_values(["p", "r"])


def draw(fig, axs):
    F = S.res("main_feature_tests.tsv")
    tops = {}
    for ax, st, l_ in zip(axs, ("ATP", "APO"), "AB"):
        tops[st] = panel(ax, F[(F.state == st) & F.r.notna()], st)
        S.letter(ax, l_)
    axs[0].set_ylabel(r"$-\log_{10}$ permutation p")
    axs[1].legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, title="Descriptor block",
                  title_fontsize=6.3, markerscale=1.3)
    return tops


if __name__ == "__main__":
    S.main_guard(__doc__)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True)
    fig.subplots_adjust(left=0.08, right=0.72, top=0.93, bottom=0.15, wspace=0.08)
    draw(fig, axs)
    S.save(fig, __file__)
