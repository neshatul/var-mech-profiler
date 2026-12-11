#!/usr/bin/env python
"""fig10_sequence_map -- Figure 10, dominant mechanism family of each variant along the helicase module.

Acronyms: variant of uncertain significance (VUS); standard deviation (SD); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT DRAWS
  Top bar: regions and helicase motifs, drawn as in Figure 1. A (7VDV) and B (9A0K): each variant at its residue,
  in the row of its dominant family (largest family Z if Z >= 1 benign SD, otherwise "None"); diamonds, pathogenic
  variants; small dots, VUS (vertical jitter only for visibility).

INPUT   results/variant_modes.tsv, data/residue_annotation.tsv
OUTPUT  figures/fig10_sequence_map.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * Only the largest family is shown; variants with several modes appear once.
  * Residues 1259-1291 are absent from the 7VDV construct and modelled; 1270-1288 are unresolved in both structures.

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
from matplotlib.lines import Line2D                                         # noqa: E402
from matplotlib.patches import Patch, Rectangle                             # noqa: E402

import common as C                                                          # noqa: E402

plt = S.plt
VM = S.res("variant_modes.tsv")
RA = pd.read_csv(os.path.join(C.DATA, "residue_annotation.tsv"), sep="\t")
fig, axs = plt.subplots(3, 1, figsize=(7.2, 4.6), sharex=True, gridspec_kw=dict(height_ratios=[0.4, 1, 1]))
fig.subplots_adjust(left=0.17, right=0.8, top=0.97, bottom=0.11, hspace=0.12)
ax0 = axs[0]
for nm, s, e in S.REGION_SPANS:
    ax0.add_patch(Rectangle((s - 0.5, 1.2), e - s + 1, 0.7, color=S.REGION_FILL[nm], ec="#555555", lw=0.4))
    if e - s > 90:
        ax0.text((s + e) / 2, 1.55, S.REGION_NAME[nm], ha="center", va="center", fontsize=5.6)
mo = RA[RA.motif.fillna("") != ""].groupby("motif").pos.agg(["min", "max"]).reindex(C.MOTIFS)
for m, r in mo.iterrows():
    ax0.add_patch(Rectangle((r["min"] - 0.5, 0.15), r["max"] - r["min"] + 1, 0.4, color=S.MOTIF_COL, lw=0))
    ax0.text((r["min"] + r["max"]) / 2, 0.6, m, ha="center", va="bottom", fontsize=5)
ax0.set_ylim(0, 2.0)
ax0.set_yticks([1.55, 0.35])
ax0.set_yticklabels(["Region", "Helicase motif"], fontsize=5.8)
ax0.tick_params(axis="y", length=0)
for s_ in ("top", "right", "left"):
    ax0.spines[s_].set_visible(False)
rng = np.random.default_rng(3)
fams = S.FAMS + ["None"]
for ax, st, l_ in zip(axs[1:], ("ATP", "APO"), "AB"):
    d = VM[VM["dominant_%s" % st].notna() & VM.klass.isin(["P", "VUS", "CCP"])]
    for k, f in enumerate(fams):
        e = d[d["dominant_%s" % st] == f.lower() if f == "None" else d["dominant_%s" % st] == f]
        yv = k + rng.uniform(-0.25, 0.25, len(e))
        isP = (e.klass == "P").to_numpy()
        ax.scatter(e.pos[~isP], yv[~isP], s=3, color=S.FAM_COLORS[f], alpha=0.45, lw=0)
        ax.scatter(e.pos[isP], yv[isP], s=16, color=S.FAM_COLORS[f], edgecolor="black", lw=0.5, marker="D")
    ax.set_yticks(range(len(fams)))
    ax.set_yticklabels(fams, fontsize=5.8)
    ax.invert_yaxis()
    ax.set_ylabel(S.STATE_TXT[st], fontsize=6.5, color=S.STATE_COL[st], fontweight="bold")
    ax.grid(axis="x", color="#eeeeee", lw=0.5)
    S.letter(ax, l_, x=-0.2, y=0.98)
axs[-1].set_xlabel("SMARCA4 helicase residues")
axs[-1].set_xlim(728, 1361)
h = [Line2D([], [], marker="D", ls="", color="#bbbbbb", mec="black", ms=4, label="Pathogenic variant"),
     Line2D([], [], marker="o", ls="", color="#bbbbbb", ms=2.5, label="VUS")]
h += [Patch(color=S.FAM_COLORS[f], label=f) for f in fams]
h += [Patch(color=S.REGION_FILL[r], label=S.REGION_NAME[r]) for r in ("Lobe1", "Lobe2", "SnAC")]
h += [Patch(color=S.REGION_FILL["Nflank"], label="N-flank, Linker, C-ext"), Patch(color=S.MOTIF_COL, label="Helicase motif")]
fig.legend(handles=h, loc="center left", bbox_to_anchor=(0.81, 0.5), frameon=False, fontsize=5.8)
S.save(fig, __file__)
