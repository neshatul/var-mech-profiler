#!/usr/bin/env python
"""fig07_group_family_shifts -- Figure 7, mechanism families that set structural groups apart.

Acronyms: relative solvent accessibility (RSA); Holm-adjusted p value (p_adj); standard deviation (SD); not tested
(n.t.); 7VDV = ATP-bound model; 9A0K = apo model; delta = 7VDV minus 9A0K.

WHAT IT DRAWS
  Heat maps of the mean family score Z of the variants in a group minus that of the rest of the module (all classes
  pooled; benign SD; color clipped at +-1.5). A 7VDV, B 9A0K (motif, regions, surfaces), C per-variant change between
  states for the surfaces split by state. Stars: Holm p_adj of the burial-matched membership permutation (group
  membership permuted among residues of the same RSA tertile; 10,000), within group set and state. Hatched cell: the
  pocket x site-proximity pair, circular by construction (both measure distance to the nucleotide site). n.t.: group
  too small (< 3 residues or < 5 variants). Region names and colors as in Figure 1.

INPUT   results/main_group_shift.tsv (a2_enrichment.py)
OUTPUT  figures/fig07_group_family_shifts.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * Substitution is sequence-only, so its change between states is exactly 0 in C.
  * Burial matching uses tertiles, a coarse control.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402
from matplotlib.colors import TwoSlopeNorm                                  # noqa: E402
from matplotlib.patches import Patch, Rectangle                             # noqa: E402

import common as C                                                          # noqa: E402

plt = S.plt
FAMS = S.FAMS
G = S.res("main_group_shift.tsv")
G = G[G.set.isin(FAMS) & (G.comparison == "vs_rest") & G.testable]
within = [("motif", "any SF2 motif")] + [("region", r) for r in C.REGIONS] + \
         [("surface", s) for s in ("nucleotide pocket", "DNA interface", "lobe1-lobe2 interface", "histone interface",
                                   "no listed surface")]
delta = [("surface", "nucleotide pocket")] + [("surface", "%s, %s" % (s, w)) for s in
                                            ("lobe1-lobe2 interface", "DNA interface", "histone interface")
                                            for w in ("both states", "7VDV only", "9A0K only")]
delta = [g for g in delta if len(G[(G.state == "delta") & (G.group == g[1])])]


def rowname(gs, g):
    if gs == "region":
        return "Region: " + S.REGION_NAME[g]
    if gs == "motif":
        return "Any helicase motif"
    base, _, extra = g.partition(", ")
    return S.SURFACE_NAME.get(base, base) + (", " + extra if extra else "")


fig = plt.figure(figsize=(7.2, 8.4))
axa = fig.add_axes([0.2, 0.47, 0.36, 0.45])
axb = fig.add_axes([0.6, 0.47, 0.36, 0.45])
axc = fig.add_axes([0.32, 0.12, 0.36, 0.22])
norm = TwoSlopeNorm(vmin=-1.5, vcenter=0, vmax=1.5)
for ax, st, rows, lab, l_ in ((axa, "ATP", within, True, "A"), (axb, "APO", within, False, "B"),
                              (axc, "delta", delta, True, "C")):
    d = G[G.state == st]
    M = np.full((len(rows), len(FAMS)), np.nan)
    Q = np.full(M.shape, np.nan)
    for i, (gs_, g) in enumerate(rows):
        for j, f in enumerate(FAMS):
            e = d[(d.group_set == gs_) & (d.group == g) & (d.set == f)]
            if len(e):
                M[i, j], Q[i, j] = e.effect.iloc[0], e.holm_burial.iloc[0]
    im = ax.imshow(np.ma.masked_invalid(np.clip(M, -1.5, 1.5)), cmap="RdBu_r", norm=norm, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                s_ = S.stars(Q[i, j])
                ax.text(j, i, ("%.2f" % M[i, j]) + ("\n" + s_ if s_ else ""), ha="center", va="center", fontsize=4.8,
                        color="white" if abs(M[i, j]) > 1.0 else "black")
            else:
                ax.text(j, i, "n.t.", ha="center", va="center", fontsize=4.5, color="#555555")
            if FAMS[j] == "Site proximity" and rows[i][1] == "nucleotide pocket" and st != "delta":
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="black", lw=1.0, hatch="////"))
    for i in range(1, len(rows)):
        if rows[i][0] != rows[i - 1][0]:
            ax.axhline(i - 0.5, color="black", lw=0.9)
    ax.set_xticks(range(len(FAMS)))
    ax.set_xticklabels([S.FAM_TICK[f] for f in FAMS], rotation=90, fontsize=5.8)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([rowname(*r) for r in rows] if lab else [], fontsize=5.8)
    if st != "delta":
        S.state_tag(ax, st, x=0.5, y=1.045, ha="center")
    else:
        ax.text(0.5, 1.045, "Δ, 7VDV minus 9A0K per variant", transform=ax.transAxes, ha="center", va="top",
                fontsize=6.5, fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="black", lw=0.6))
    S.letter(ax, l_, y=1.04)
cax = fig.add_axes([0.73, 0.23, 0.22, 0.013])
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("Group mean minus rest-of-module mean\nof family Z (benign SD; clipped ±1.5)", fontsize=6)
h = [Patch(fc="white", ec="black", hatch="////", label="Circular pair, not interpreted"),
     Patch(fc="white", ec="white", label="n.t., not tested (group too small)"),
     Patch(fc="white", ec="white", label="*, **, ***: Holm $p_\\mathrm{adj}$ < 0.05, 0.01, 0.001")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.71, 0.165), frameon=False, fontsize=5.6)
S.save(fig, __file__)
