#!/usr/bin/env python
"""fig02_design -- Figure 2, study design: four inputs and five analysis layers.

Acronyms: variant of uncertain significance (VUS); adenosine triphosphate (ATP); area under the receiver operating
characteristic curve (AUROC); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT DRAWS
  Boxes for the inputs (variants, two states, nine descriptor blocks, reference set) and the analysis layers L1-L5
  (descriptor tests, block tests, family scores, structural surfaces, state contrast), and the output. Counts are read
  from data/ and results/ (no typed numbers).

INPUT   data/variants.tsv, results/reference.npz
OUTPUT  figures/fig02_design.pdf, figures/fig02_design.png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * A schematic: arrows show the order of the analysis, not data dependencies between every layer.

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
from matplotlib.patches import FancyBboxPatch                               # noqa: E402

import common as C                                                          # noqa: E402

plt = S.plt
V = pd.read_csv(os.path.join(C.DATA, "variants.tsv"), sep="\t")
z = np.load(os.path.join(C.RES, "reference.npz"), allow_pickle=True)
nP, nV, nR, nD = int((V.clinvar_class == "P").sum()), int((V.clinvar_class != "P").sum()), int(z["n_rows"]), \
    len(z["cols"])

fig = plt.figure(figsize=(7.2, 3.5))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100)
ax.set_ylim(0, 50)
ax.axis("off")


def box(x, y, w, h, title, body, fc, ts=7, bs=6.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=0.6", fc=fc, ec="#444444", lw=0.8))
    ax.text(x + w / 2, y + h - 2.2, title, ha="center", va="top", fontsize=ts, fontweight="bold")
    ax.text(x + w / 2, y + h - 6.4, body, ha="center", va="top", fontsize=bs, linespacing=1.3)


def arrow(x0, y0, x1, y1):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.9, color="#333333"))


ax.text(1, 48.5, "Inputs", fontsize=7.5, fontweight="bold", color="#555555", va="top")
ins = [("Variants", "%d helicase missense variants\n%d pathogenic, %d VUS" % (nP + nV, nP, nV), "#f5f5f5"),
       ("Two states", "7VDV, ATP-bound\n9A0K, apo", "#e5f5e0"),
       ("Nine descriptor blocks", "%d descriptors\nT  B  S  R  H  F  P  2°  M" % nD, "#fee6c6"),
       ("Reference set", "{:,} ClinVar variants\nin other proteins\n(direction and benign scale)".format(nR),
        "#deebf7")]
for i, (t, b, c) in enumerate(ins):
    box(1.2 + i * 24.8, 34, 23, 11, t, b, c)
    ax.plot([12.7 + i * 24.8, 12.7 + i * 24.8], [34, 32.4], color="#333333", lw=0.9)
ax.plot([12.7, 87.1], [32.4, 32.4], color="#333333", lw=0.9)
arrow(50, 32.4, 50, 30.2)
ax.text(1, 30.2, "Analysis layers", fontsize=7.5, fontweight="bold", color="#555555", va="top")
lay = [("L1  Descriptor tests", "Rank-biserial r\nfor each descriptor"),
       ("L2  Block tests", "Directed shift D,\nsize U, AUROC"),
       ("L3  Family scores", "Z for each variant;\nmode: Z ≥ 1"),
       ("L4  Structural surfaces", "Enrichment of\npathogenic variants"),
       ("L5  State contrast", "Δ = 7VDV − 9A0K\nfor each variant")]
for i, (t, b) in enumerate(lay):
    box(1.2 + i * 19.6, 15, 18.2, 10.5, t, b, "white", ts=6.6, bs=6.0)
    if i < 4:
        arrow(19.6 + i * 19.6, 20.3, 20.6 + i * 19.6, 20.3)
arrow(50, 14.6, 50, 12.2)
box(15, 2, 70, 8, "Output: a mechanism profile for every variant in both states",
    "Modes per family and state; VUS that share the profile of pathogenic variants", "#fff7bc")
S.save(fig, __file__)
