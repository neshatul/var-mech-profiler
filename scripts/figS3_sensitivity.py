#!/usr/bin/env python
"""figS3_sensitivity -- Supplementary Figure S3, sensitivity of the headline statistics to the comparison group.

Acronyms: variant of uncertain significance (VUS); conflicting classifications of pathogenicity (CCP); odds ratio
(OR); Holm-adjusted p value (p_adj); 7VDV = ATP-bound model; 9A0K = apo model; delta = 7VDV minus 9A0K.

WHAT IT DRAWS
  Each statistic from the main analysis (pathogenic vs 470 VUS including CCP; black) and from the sensitivity run
  without the 39 CCP variants (431 VUS; green). Filled marker: Holm p_adj < 0.05 (A, C) or permutation p < 0.05 (B).
  A  family-score rank-biserial r; B  surface enrichment OR (log scale); C  burial-matched group shifts of family Z.
  Row labels give state and item. The sensitivity run used 5,000 permutations, the main run 10,000.

INPUT   results/sensitivity.tsv (a3_sensitivity.py)
OUTPUT  figures/figS3_sensitivity.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * Shows the two comparison groups only; the leave-one-motif-out runs are in results/sensitivity.tsv.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys
import textwrap

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
from matplotlib.lines import Line2D                                         # noqa: E402

plt = S.plt
T = S.res("sensitivity.tsv")
runs = ["main", "vusref"]
rlab = {"main": "Main analysis (VUS including CCP)", "vusref": "VUS without CCP"}
rcol = {"main": "#000000", "vusref": "#33a02c"}
SHORT = {"ATP": "7VDV", "APO": "9A0K", "delta": "Δ"}
items = [("family score P vs rest r", s, f) for s in ("ATP", "APO") for f in ("Coevolution", "Stability", "Substitution",
                                                                             "Packing")]
items += [("group P enrichment OR", s, g) for s in ("ATP", "APO") for g in ("nucleotide pocket", "DNA interface",
                                                                           "lobe1-lobe2 interface", "no listed surface")]
items += [("group shift (burial-matched)", s, g) for s, g in (("ATP", "nucleotide pocket | Coevolution"),
                                                              ("ATP", "lobe1-lobe2 interface | Stability"),
                                                              ("delta", "nucleotide pocket | Packing"),
                                                              ("delta", "lobe1-lobe2 interface, 7VDV only | Packing"))]


def nice(it):
    for k, v in S.SURFACE_NAME.items():
        it = it.replace(k, v)
    return it.replace(" | ", ", ")


fig, axs = plt.subplots(1, 3, figsize=(7.2, 4.2))
fig.subplots_adjust(left=0.17, right=0.97, top=0.95, bottom=0.22, wspace=1.35)
for ax, tab, xl, logx, l_ in zip(axs, ["family score P vs rest r", "group P enrichment OR",
                                       "group shift (burial-matched)"],
                                 ["Rank-biserial r", "Odds ratio (log scale)", "Group minus rest of\nmodule, family Z"],
                                 [False, True, False], "ABC"):
    its = [it for it in items if it[0] == tab]
    for i, (_, st, item) in enumerate(its):
        for k, r in enumerate(runs):
            e = T[(T.run == r) & (T.table == tab) & (T.state == st) & (T.item == item)]
            if len(e):
                v, q = e.value.iloc[0], e.q.iloc[0]
                ax.plot(v, i + (k - 0.5) * 0.22, "o", color=rcol[r], ms=3.2, mfc=rcol[r] if q < 0.05 else "white")
    ax.set_yticks(range(len(its)))
    ax.set_yticklabels([textwrap.fill("%s, %s" % (SHORT[st], nice(it)), 26) for _, st, it in its], fontsize=5.2)
    ax.invert_yaxis()
    if logx:
        ax.set_xscale("log")
        ax.axvline(1, color="black", lw=0.5)
        ax.set_xlim(0.15, 10)
        S.log_ticks(ax)
    else:
        ax.axvline(0, color="black", lw=0.5)
    ax.set_xlabel(xl)
    ax.grid(axis="x", color="#eeeeee", lw=0.5)
    S.letter(ax, l_)
h = [Line2D([], [], marker="o", ls="", color=rcol[r], label=rlab[r]) for r in runs]
h.append(Line2D([], [], marker="o", ls="", color="#555555", mfc="white",
                label="Open marker: $p_\\mathrm{adj}$ (A, C) or p (B) ≥ 0.05"))
h.append(Line2D([], [], ls="", label="Δ, 7VDV minus 9A0K"))
fig.legend(handles=h, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), frameon=False, fontsize=5.8)
S.save(fig, __file__)
