#!/usr/bin/env python
"""figS1_state_views -- Supplementary Figure S1, the variant residues on the ATP-bound (7VDV) and apo (9A0K) models
in the two views of Figure 1.

Acronyms: adenosine triphosphate (ATP); variant of uncertain significance (VUS; including conflicting
classifications, CCP); alpha carbon (CA); root-mean-square deviation (RMSD); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT DRAWS
  A, B  7VDV, views 1 and 2.   C, D  9A0K in the same views.
  9A0K is superposed on 7VDV by a Kabsch fit of the lobe-1 CA (757-1051; 5 cycles rejecting atoms > 2 x RMSD), so
  the lobe-2 shift between the states shows directly. Spheres: CA of every variant residue (red, residue with a
  pathogenic variant; gray, VUS only). Module opaque and colored by region; DNA, histones and other residues faded;
  depth cue on. Colors as in Figure 1. The state of each row is named at its left.

INPUT   data/variants.tsv, data/residue_annotation.tsv, data/structures/*.pdb, views.txt
OUTPUT  figures/figS1_state_views.pdf, .png (600 dpi); figures/pymol/figS1_*.pml, .png; 9A0K_on_7VDV_lobe1.pdb
ARGUMENTS
  --render   ray-trace again even if the renders exist (needs PyMOL 3.1)
LIMITATIONS
  * A residue with pathogenic and VUS variants is drawn as pathogenic; sphere size marks class, not count.
  * No labels; the annotated views are Figure 1B and 1D (same orientation).

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402
from matplotlib.lines import Line2D                                         # noqa: E402
from matplotlib.patches import Patch                                        # noqa: E402
from PIL import Image                                                       # noqa: E402

import struct3d as D                                                        # noqa: E402

plt = S.plt
FORCE = "--render" in sys.argv
V, RA, R = D.load()
views = D.read_views()
apo, ncom, rmsd, hel = D.superpose_apo()
print("[superpose] 9A0K on 7VDV, lobe-1 CA %d, RMSD %.3f A" % (ncom, rmsd))
renders = {}
for st, pdb, lig in (("7VDV", D.PDB["7VDV"], True), ("9A0K", apo, False)):
    for k, v in enumerate(views, 1):
        renders[(st, k)] = D.render("figS1_%s_view%d" % (st, k), D.scene(pdb, lig, R=R), v, FORCE)
fig = plt.figure(figsize=(7.2, 6.4))
boxes = {k: D.crop_box(D.project(hel, views[k - 1])) for k in (1, 2)}
for i, (st, key) in enumerate((("7VDV", "ATP"), ("9A0K", "APO"))):
    for k in (1, 2):
        im = Image.open(renders[(st, k)]).convert("RGB").crop(boxes[k])
        ax = fig.add_axes([0.05 + 0.48 * (k - 1), 0.56 - 0.47 * i, 0.46, 0.38])
        ax.imshow(np.asarray(im), interpolation="lanczos")
        ax.axis("off")
        S.letter(ax, "ABCD"[2 * i + k - 1], x=0.0, y=1.0)
    fig.text(0.02, 0.75 - 0.47 * i, S.STATE_TXT[key], rotation=90, ha="center", va="center", fontsize=7.5,
             fontweight="bold", color=S.STATE_COL[key])
h = [Line2D([], [], marker="o", ls="", color=S.CLS["P"], ms=4, label="Residue with a pathogenic variant"),
     Line2D([], [], marker="o", ls="", color=S.CLS["VUS"], ms=4, label="Residue with VUS only"),
     Patch(color=S.REGION_FILL["Lobe1"], label="Lobe1"), Patch(color=S.REGION_FILL["Lobe2"], label="Lobe2"),
     Patch(color=S.REGION_FILL["Nflank"], label="N-flank, Linker, C-ext, outside module"),
     Patch(color=S.REGION_FILL["SnAC"], label="SnAC"),
     Patch(color=S.SURFACE_COL["pocket"], label="Nucleotide (ADP-BeF3-Mg), 7VDV only"),
     Patch(color=S.SURFACE_COL["DNA"], label="DNA"), Patch(color=S.SURFACE_COL["histone"], label="Histones")]
fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.075), ncol=3, fontsize=5.6, frameon=False)
S.save(fig, __file__)
