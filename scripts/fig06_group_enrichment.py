#!/usr/bin/env python
"""fig06_group_enrichment -- Figure 6, pathogenic-variant enrichment by structural surface, helicase motif and region.

Acronyms: odds ratio (OR); confidence interval (CI); Cochran-Mantel-Haenszel (CMH); relative solvent accessibility
(RSA); smallest OR detectable with 80 % power (mdOR80); Holm-adjusted permutation p value (p_adj); variant of uncertain
significance (VUS); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT DRAWS
  One panel. Rows: surfaces, helicase motifs with at least 5 variants, regions. Points: OR of pathogenic variants in
  the group against the rest of the helicase module with the 95 % Woolf CI (log scale); ticks: mdOR80. The table on
  the right gives pathogenic variants / variants in the group, the two-sided residue-cluster permutation p (10,000),
  the CMH p stratified by RSA tertile, and stars of the Holm p_adj within a group set and state
  (* < 0.05, ** < 0.01, *** < 0.001). Region names and colors are those of Figure 1.

INPUT   results/main_group_P.tsv (a2_enrichment.py)
OUTPUT  figures/fig06_group_enrichment.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * Histone interface exists only in 7VDV at testable size; 9A0K rows are absent where the group is untestable.
  * Groups overlap (a residue may lie on two surfaces); each test compares one group with everything else.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402
from matplotlib.lines import Line2D                                         # noqa: E402

import common as C                                                          # noqa: E402

plt = S.plt
G = S.res("main_group_P.tsv")
G = G[G.testable & (G.state != "delta")]
order = [("surface", "nucleotide pocket"), ("surface", "DNA interface"), ("surface", "lobe1-lobe2 interface"),
         ("surface", "histone interface"), ("surface", "no listed surface"), ("motif", "any SF2 motif"),
         ("motif", "Ia"), ("motif", "III"), ("motif", "VI")] + [("region", r) for r in C.REGIONS if r != "SnAC"]
SET = {"surface": "Surface", "motif": "Helicase motif", "region": "Region"}
fig, ax = plt.subplots(figsize=(7.2, 4.6))
fig.subplots_adjust(left=0.24, right=0.53, top=0.95, bottom=0.17)
rows, yl = [], []
for i, (gs, g) in enumerate(order):
    for st in ("ATP", "APO"):
        d = G[(G.state == st) & (G.group_set == gs) & (G.group == g)]
        if not len(d):
            continue
        r = d.iloc[0]
        y = i + (-0.17 if st == "ATP" else 0.17)
        ax.plot([r.ci_lo, r.ci_hi], [y, y], color=S.STATE_COL[st], lw=0.9)
        ax.plot(r.OR, y, "o", color=S.STATE_COL[st], ms=3.6)
        if np.isfinite(r.mdOR80):
            ax.plot(min(r.mdOR80, 40), y, "|", color="#444444", ms=5, mew=1.0)
        rows.append((y, st, "%d/%d" % (r.n_P, r.n_var), S.fp(r.p_perm), S.fp(r.p_cmh), S.stars(r.holm_perm) or "n.s."))
    if gs == "region":
        yl.append(S.REGION_NAME[g])
    elif gs == "motif":
        yl.append("Any helicase motif" if g == "any SF2 motif" else "Motif %s" % g)
    else:
        yl.append(S.SURFACE_NAME[g])
for i in range(1, len(order)):
    if order[i][0] != order[i - 1][0]:
        ax.axhline(i - 0.5, color="#999999", lw=0.5)
for gs in ("surface", "motif", "region"):
    idx = [i for i, o in enumerate(order) if o[0] == gs]
    ax.text(-0.75, np.mean(idx), SET[gs], transform=ax.get_yaxis_transform(), rotation=90, ha="center", va="center",
            fontsize=6.5, fontweight="bold")
ax.set_xscale("log")
ax.set_xlim(0.1, 45)
S.log_ticks(ax)
ax.axvline(1, color="black", lw=0.6)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(yl)
ax.set_ylim(len(order) - 0.5, -0.9)
ax.set_xlabel("Odds ratio of pathogenic variants, group vs rest of module\n(log scale; 95% CI)")
ax.grid(axis="x", color="#eeeeee", lw=0.5)
tx = [1.04, 1.36, 1.6, 1.84]
for x_, t_ in zip(tx, ("Pathogenic/n", "Perm. p", "CMH p", "Sig.")):
    ax.text(x_, -0.75, t_, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6, fontweight="bold",
            clip_on=False)
for y, st, *cells in rows:
    for x_, t_ in zip(tx, cells):
        ax.text(x_, y, t_, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5.4,
                color=S.STATE_COL[st], clip_on=False)
h = [Line2D([], [], color=S.STATE_COL[s], marker="o", ms=3.6, lw=0.9, label=S.STATE_TXT[s]) for s in ("ATP", "APO")]
h.append(Line2D([], [], color="#444444", marker="|", ls="", ms=6, mew=1, label="mdOR80"))
ax.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, -0.17), ncol=3, fontsize=5.8, frameon=False)
S.save(fig, __file__)
