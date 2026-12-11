#!/usr/bin/env python
"""fig08_state_contrast -- Figure 8, what changes between the apo and ATP-bound states.

Acronyms: adenosine triphosphate (ATP); Benjamini-Hochberg (BH); adjusted p value (p_adj); folding free-energy change
(ddG); variant of uncertain significance (VUS); standard deviation (SD); 7VDV = ATP-bound model; 9A0K = apo model.
Change between states: delta = 7VDV value minus 9A0K value, per paired variant (520).

WHAT IT DRAWS
  A  delta family Z of packing, stability and coevolution for three groups: nucleotide pocket, lobe1-lobe2 interface
     present only in 7VDV, and the rest of the module; red dots, pathogenic variants.
  B  pocket, C 7VDV-only lobe interface: weight-free test of every raw descriptor delta, group vs rest of module
     (rank-biserial r, burial-matched residue permutation, BH within panel); the 7 most negative and 7 most positive
     significant descriptors. Names are plain-language labels (data/descriptor_dictionary.tsv); superscript w = wild
     type, m = mutant. Negative accessibility and positive contact or neighbor counts = residue more buried in 7VDV.
  D  delta ddG against delta van der Waals clash energy (1st-99th percentile shown), with the Spearman correlation.

INPUT   results/variant_modes.tsv, results/feature_drilldown.tsv, results/main_delta_checks.tsv, data/descriptors_*.tsv
OUTPUT  figures/fig08_state_contrast.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * Both models were cropped to the SMARCA4 chain for the burial descriptors, so burial changes are not ligand contacts.
  * A uniform packing offset between the two models affects every delta; B and C compare a group with the rest.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402
import pandas as pd                                                         # noqa: E402
from matplotlib.lines import Line2D                                         # noqa: E402
from matplotlib.patches import Patch                                        # noqa: E402

import common as C                                                          # noqa: E402

plt = S.plt
LAB = S.descriptor_labels()
# short forms so every label fits on one line (author request, v06); SASA and "Weighted contact" are defined in the key
SHORT = [("Hydrophobic minus hydrophilic", "Hydrophobic \u2212 hydrophilic"),
         ("Relative solvent accessibility", "Relative SASA"),
         ("Normalized solvent-accessible area", "Normalized SASA"),
         ("Solvent-accessible area", "SASA"),
         ("Weighted contact number", "Weighted contact")]


def short(lab):
    for a, b in SHORT:
        lab = lab.replace(a, b)
    return lab


VM, D = S.res("variant_modes.tsv"), S.res("feature_drilldown.tsv")
DC = S.res("main_delta_checks.tsv").set_index("check")["value"]
fig = plt.figure(figsize=(7.2, 7.4))
gs = fig.add_gridspec(2, 2, left=0.17, right=0.96, top=0.95, bottom=0.19, hspace=0.62, wspace=1.25)
ax = fig.add_subplot(gs[0, 0])
d = VM[VM.klass.isin(["P", "VUS", "CCP"]) & VM.delta_Packing.notna()]
only7 = d.interlobe_if_7VDV.astype(bool) & ~d.interlobe_if_9A0K.astype(bool)
grp = {"Pocket": d.nuc_pocket.astype(bool), "7VDV-only lobe interface": only7,
       "Rest of module": ~(d.nuc_pocket.astype(bool) | only7)}
for i, f in enumerate(["Packing", "Stability", "Coevolution"]):
    for j, (g, m) in enumerate(grp.items()):
        v = d.loc[m, "delta_%s" % f].dropna()
        x = i * 4 + j
        bp = ax.boxplot(v, positions=[x], widths=0.7, patch_artist=True, showfliers=False,
                        medianprops=dict(color="black", lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
        bp["boxes"][0].set(facecolor=S.FAM_COLORS[f], alpha=[0.95, 0.65, 0.25][j], lw=0.6)
        pv = d.loc[m & (d.klass == "P"), "delta_%s" % f].dropna()
        ax.scatter(np.full(len(pv), x) + np.random.default_rng(x).uniform(-0.2, 0.2, len(pv)), pv, s=4,
                   color=S.CLS["P"], zorder=3, lw=0)
ax.axhline(0, color="black", lw=0.5)
ax.set_xticks([i * 4 + 1 for i in range(3)])
ax.set_xticklabels(["Packing", "Stability", "Coevolution"])
ax.set_ylabel("Change in family Z\n(7VDV minus 9A0K)")
hg = [Patch(fc="#555555", alpha=a, ec="black", lw=0.5, label=g) for g, a in zip(grp, [0.95, 0.65, 0.25])]
hg.append(Line2D([], [], marker="o", ls="", color=S.CLS["P"], ms=3, label="Pathogenic variant"))
ax.legend(handles=hg, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, fontsize=5.4, frameon=False)
S.letter(ax, "A")
used = set()
for k, (g, l_) in enumerate((("nucleotide pocket", "B"), ("lobe1-lobe2 interface, 7VDV only", "C"))):
    ax = fig.add_subplot(gs[0, 1]) if k == 0 else fig.add_subplot(gs[1, 0])
    e = D[(D.state == "delta") & (D.group == g) & (D.q_bh < 0.05)].sort_values("r")
    e = pd.concat([e.head(7), e.tail(7)]).drop_duplicates("column")
    used |= set(e.block)
    ax.barh(range(len(e)), e.r, color=[S.BLOCK_COLORS[b] for b in e.block], edgecolor="#333333", lw=0.3)
    for yy, b in enumerate(e.block):
        if b in S.BLOCK_HATCH:
            ax.barh(yy, e.r.iloc[yy], color="none", hatch=S.BLOCK_HATCH[b], edgecolor="#333333", lw=0)
    ax.set_yticks(range(len(e)))
    ax.set_yticklabels([short(LAB[c]) for c in e.column], fontsize=5.4)
    ax.axvline(0, color="black", lw=0.5)
    n_sig = int(((D.state == "delta") & (D.group == g) & (D.q_bh < 0.05)).sum())
    ax.set_xlabel("Rank-biserial r, %s\nvs rest of module; %d descriptors with\nBenjamini\u2013Hochberg $p_\\mathrm{adj}$ < 0.05\n"
                  "(up to 7 per side shown)" % ("pocket" if k == 0 else "7VDV-only lobe interface", n_sig), fontsize=6)
    S.letter(ax, l_)
ax = fig.add_subplot(gs[1, 1])
ref = C.load_reference()
Ma, Xa = C.load_state("ATP", ref)
Mb, Xb = C.load_state("APO", ref)
assert (Ma.variant.to_numpy() == Mb.variant.to_numpy()).all()
jd, jc = ref["cols"].index("F_ddg_median"), ref["cols"].index("F_van_der_waals_clashes_median")
dd, dc = Xa[:, jd] - Xb[:, jd], Xa[:, jc] - Xb[:, jc]
kl = Ma.klass.to_numpy()
ax.scatter(dc[kl != "P"], dd[kl != "P"], s=4, color=S.CLS["VUS"], alpha=0.6, lw=0, label="VUS")
ax.scatter(dc[kl == "P"], dd[kl == "P"], s=8, color=S.CLS["P"], lw=0, label="Pathogenic")
ax.axhline(0, color="black", lw=0.4)
ax.axvline(0, color="black", lw=0.4)
ax.set_xlabel("Change in van der Waals clash\nenergy (kcal/mol; 7VDV minus 9A0K)")
ax.set_ylabel("Change in folding \u0394\u0394G\n(kcal/mol; 7VDV minus 9A0K)")
ax.text(0.97, 0.03, "Spearman ρ = %.2f" % DC["Spearman rho(delta FoldX ddG, delta FoldX vdW clash)"],
        transform=ax.transAxes, ha="right", va="bottom", fontsize=6)
ax.legend(fontsize=5.5, loc="upper left")
ax.set_xlim(np.nanpercentile(dc, 0.5), np.nanpercentile(dc, 99.5))
ax.set_ylim(np.nanpercentile(dd, 0.5), np.nanpercentile(dd, 99.5))
S.letter(ax, "D")
h = [Patch(fc=S.BLOCK_COLORS[b], hatch=S.BLOCK_HATCH.get(b, ""), ec="#333333", lw=0.3, label=S.BLOCK_TEXT[b])
     for b in C.BLOCKS if b in used]
h += [Patch(fc="white", ec="white", label="Superscript w, wild type; m, mutant; m\u2212w, mutant minus wild type"),
      Patch(fc="white", ec="white", label="SASA, solvent-accessible surface area"),
      Patch(fc="white", ec="white", label="Weighted contact, count of neighbor residues weighted by 1/distance$^2$")]
fig.legend(handles=h, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.06), frameon=False, fontsize=5.6)
S.save(fig, __file__)
