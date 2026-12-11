#!/usr/bin/env python
"""fig01_variant_map -- Figure 1, the 520 analyzed SMARCA4 helicase variants in sequence (1D) and on the 7VDV
structure (3D).

Acronyms: SWI/SNF-related matrix-associated actin-dependent regulator of chromatin A4 (SMARCA4); one-dimensional (1D);
three-dimensional (3D); variant of uncertain significance (VUS; here including the 39 conflicting classifications,
CCP); adenosine triphosphate (ATP); ADP-BeF3-Mg, the nucleotide of 7VDV; 7VDV = ATP-bound model.

WHAT IT DRAWS
  A     1D map along residues 731-1358 (UniProt P51532). VUS point up, pathogenic variants point down; stem height =
        number of variants at the residue. Tracks under the axis: region, helicase motif, and four 7VDV surfaces.
  B, D  3D annotation views of 7VDV (no variants); regions, motifs, nucleotide, DNA and histones labeled in the
        margins with leader lines.
  C, E  The same two views with the variant residues (alpha-carbon spheres; red, residue with a pathogenic variant;
        gray, VUS only), no labels. B/C and D/E share one orientation (author views, data/structures/views.txt).
  The helicase module is opaque; DNA, histones and other residues are faded (transparency 0.65), depth cue on.

INPUT   data/variants.tsv, data/residue_annotation.tsv, data/structures/7VDV_ATP_bound_model.pdb, views.txt
OUTPUT  figures/fig01_variant_map.pdf, .png (600 dpi); figures/pymol/fig01_*.pml and .png (ray-traced renders)
ARGUMENTS
  --render   ray-trace again even if the renders exist (needs PyMOL 3.1 on the PATH; about 2 minutes)
LIMITATIONS
  * A residue with pathogenic and VUS variants is drawn as pathogenic in 3D; sphere size marks class, not count.
  * A label points to the projected centroid of its part; the anchor may lie behind other parts.
  * 3D panels are cropped to the projected module plus 10 %; nucleosome parts outside are cut.
  * Surfaces are the 7VDV definitions of the enrichment tests; 9A0K is in Supplementary Fig. S1.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402
from matplotlib.lines import Line2D                                         # noqa: E402
from matplotlib.patches import Patch, Rectangle                             # noqa: E402
from PIL import Image                                                       # noqa: E402

import common as C                                                          # noqa: E402
import struct3d as D                                                        # noqa: E402

plt = S.plt
FORCE = "--render" in sys.argv


def spread(ys, lo, hi, gap):
    o = np.argsort(ys)
    y = np.asarray(ys, float)[o].copy()
    for i in range(1, len(y)):
        y[i] = max(y[i], y[i - 1] + gap)
    if len(y) and y[-1] > hi:
        y -= y[-1] - hi
        for i in range(len(y) - 2, -1, -1):
            y[i] = min(y[i], y[i + 1] - gap)
    y = np.clip(y, lo, None)
    out = np.empty_like(y)
    out[o] = y
    return out


def panel_1d(ax, axt, R, RA):
    for r in R.itertuples():
        if r.n_VUS:
            ax.plot([r.pos, r.pos], [0, r.n_VUS], color="#bbbbbb", lw=0.4, zorder=1)
            ax.plot([r.pos], [r.n_VUS], "o", ms=2.2, color=S.CLS["VUS"], mec="none", zorder=2)
        if r.n_P:
            ax.plot([r.pos, r.pos], [0, -r.n_P], color="#bbbbbb", lw=0.4, zorder=1)
            ax.plot([r.pos], [-r.n_P], "o", ms=2.6, color=S.CLS["P"], mec="none", zorder=3)
    ax.axhline(0, color="#333333", lw=0.6)
    top, bot = int(R.n_VUS.max()), int(R.n_P.max())
    ax.set_ylim(-bot - 0.6, top + 0.6)
    ax.set_yticks(list(range(-bot, 0)) + list(range(1, top + 1)))
    ax.set_yticklabels([str(abs(t)) for t in range(-bot, 0)] + [str(t) for t in range(1, top + 1)], fontsize=5.5)
    ax.set_ylabel("Variants per residue", fontsize=6.5)
    ax.text(1.005, (top / 2 + 0.6 + bot) / (top + bot + 1.2), "VUS\n(n = %d)" % R.n_VUS.sum(), transform=ax.transAxes,
            fontsize=6, color=S.CLS["VUS"], va="center", ha="left", fontweight="bold")
    ax.text(1.005, (0.6 + bot / 2) / (top + bot + 1.2), "Pathogenic\n(n = %d)" % R.n_P.sum(), transform=ax.transAxes,
            fontsize=6, color=S.CLS["P"], va="center", ha="left", fontweight="bold")
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    yR, yM = 5.7, 4.5
    for nm, s, e in S.REGION_SPANS:
        axt.add_patch(Rectangle((s - 0.5, yR - 0.38), e - s + 1, 0.76, color=S.REGION_FILL[nm], ec="#555555", lw=0.4))
        if e - s > 90:
            axt.text((s + e) / 2, yR, S.REGION_NAME[nm], ha="center", va="center", fontsize=5.5)
    mo = RA[RA.motif.fillna("") != ""].groupby("motif").pos.agg(["min", "max"]).reindex(C.MOTIFS)
    for m, r in mo.iterrows():
        axt.add_patch(Rectangle((r["min"] - 0.5, yM - 0.3), r["max"] - r["min"] + 1, 0.6, color=S.MOTIF_COL, lw=0))
        axt.text((r["min"] + r["max"]) / 2, yM + 0.36, m, ha="center", va="bottom", fontsize=5.2)
    for j, (c, t, col) in enumerate(D.SURF_ROWS):
        for p in RA.loc[RA[c], "pos"]:
            axt.add_patch(Rectangle((p - 0.5, 3 - j - 0.3), 1, 0.6, color=col, lw=0))
    axt.set_yticks([yR, yM, 3, 2, 1, 0])
    axt.set_yticklabels(["Region", "Helicase motif"] + [t for _, t, _ in D.SURF_ROWS], fontsize=5.8)
    for tl, (_, _, col) in zip(axt.get_yticklabels()[2:], D.SURF_ROWS):
        tl.set_color(col)
    axt.set_ylim(-0.6, yR + 0.5)
    axt.spines[["top", "right", "left"]].set_visible(False)
    axt.tick_params(axis="y", length=0)
    for a_ in (ax, axt):
        a_.set_xlim(728, 1361)
    axt.set_xlabel("SMARCA4 helicase residues", fontsize=6.5)
    axt.tick_params(axis="x", labelsize=6)


def panel_3d(fig, rect, png, box, letter, labels=None):
    im = Image.open(png).convert("RGB").crop(box)
    ax = fig.add_axes(rect)
    ax.imshow(np.asarray(im), interpolation="lanczos")
    ax.set_xlim(-0.5, im.size[0] - 0.5)
    ax.set_ylim(im.size[1] - 0.5, -0.5)
    ax.axis("off")
    fig.text(rect[0] - 0.03, rect[1] + rect[3] + 0.004, letter, fontsize=10, fontweight="bold", ha="left", va="bottom")
    if labels:
        w, h = im.size
        pts = labels["xy"] - np.array([box[0], box[1]])
        o = np.argsort(pts[:, 0])
        left = np.zeros(len(pts), bool)
        left[o[:len(pts) // 2]] = True
        for side, msk in (("L", left), ("R", ~left)):
            idx = np.where(msk)[0]
            ys = spread(pts[idx, 1], 0.03 * h, 0.97 * h, h / 13.0)
            xl = -0.05 * w if side == "L" else 1.05 * w
            for i, y in zip(idx, ys):
                ax.plot([pts[i, 0]], [pts[i, 1]], "o", ms=1.6, color="black", clip_on=False, zorder=5)
                ax.annotate(labels["names"][i], (pts[i, 0], pts[i, 1]), xytext=(xl, y), textcoords="data",
                            ha="right" if side == "L" else "left", va="center", fontsize=5.4,
                            color=labels["cols"][i], fontweight="bold", annotation_clip=False,
                            arrowprops=dict(arrowstyle="-", lw=0.35, color="#444444", shrinkA=1, shrinkB=1.5))


V, RA, R = D.load()
St = D.pdb_table(D.PDB["7VDV"])
views = D.read_views()
ca = St[(St.chain == "A") & (St.name == "CA")].set_index("resi")[["x", "y", "z"]]
hel = ca.loc[(ca.index >= 731) & (ca.index <= 1358)].to_numpy()
A = {}
for nm, s, e in S.REGION_SPANS:
    A[S.REGION_NAME[nm]] = ca.loc[(ca.index >= s) & (ca.index <= e)].mean().to_numpy()
for m in C.MOTIFS:
    A["motif " + m] = ca.loc[ca.index.isin(RA.loc[RA.motif == m, "pos"])].mean().to_numpy()
A["DNA"] = St[St.resn.isin(["DA", "DC", "DG", "DT"]) & (St.name == "P")][["x", "y", "z"]].to_numpy()
A["Histones"] = St[(St.chain != "A") & (St.name == "CA")][["x", "y", "z"]].to_numpy()
A["ADP-BeF3-Mg"] = St[St.resn.isin(["ADP", "BEF", "MG"])][["x", "y", "z"]].mean().to_numpy()
motifs = RA.loc[RA.motif.fillna("") != "", "pos"].tolist()
renders = {}
for k, v in enumerate(views, 1):
    renders[("anno", k)] = D.render("fig01_anno_view%d" % k, D.scene(D.PDB["7VDV"], True, motifs=motifs), v, FORCE)
    renders[("var", k)] = D.render("fig01_var_view%d" % k, D.scene(D.PDB["7VDV"], True, R=R, motifs=motifs), v, FORCE)

fig = plt.figure(figsize=(7.2, 8.6))
ax = fig.add_axes([0.16, 0.825, 0.74, 0.15])
axt = fig.add_axes([0.16, 0.685, 0.74, 0.13])
panel_1d(ax, axt, R, RA)
fig.text(0.16 - 0.1, 0.975, "A", fontsize=10, fontweight="bold", ha="left", va="bottom")
nmcol = {"Lobe1": "#3a5f8f", "Lobe2": "#c46a1c", "N-flank": "#555555", "Linker": "#555555", "C-ext": "#555555",
         "SnAC": "#3f8f3a", "DNA": S.SURFACE_COL["DNA"], "Histones": S.SURFACE_COL["histone"],
         "ADP-BeF3-Mg": S.SURFACE_COL["pocket"]}
for (y0, k), (la, lb) in zip([(0.325, 1), (0.02, 2)], (("B", "C"), ("D", "E"))):
    box = D.crop_box(D.project(hel, views[k - 1]))
    bw, bh = box[2] - box[0], box[3] - box[1]
    hgt = 0.27
    wid = hgt * 8.6 / 7.2 * bw / bh
    if wid > 0.36:
        wid, hgt = 0.36, 0.36 * 7.2 / 8.6 * bh / bw
    names, xy = list(A), []
    hp = D.project(hel, views[k - 1])[:, :2]
    for n in names:
        pr = D.project(np.atleast_2d(A[n]), views[k - 1])
        if len(pr) > 1:          # partner molecule: front-most atom inside the crop and not covered by the module
            ins = ((pr[:, 0] > box[0] + 0.08 * bw) & (pr[:, 0] < box[2] - 0.08 * bw) &
                   (pr[:, 1] > box[1] + 0.08 * bh) & (pr[:, 1] < box[3] - 0.08 * bh))
            pr = pr[ins] if ins.any() else pr
            dmin = np.sqrt(((pr[:, None, :2] - hp[None, :, :]) ** 2).sum(-1)).min(1)
            free = dmin > 0.04 * max(bw, bh)
            pr = pr[free] if free.any() else pr
            pr = pr[[np.argmax(pr[:, 2])]]
        xy.append(pr[0, :2])
    disp = [n.replace("motif ", "") for n in names]
    cols = [S.MOTIF_COL if n.startswith("motif ") else nmcol.get(n, "#222222") for n in names]
    y1 = y0 + (0.27 - hgt) / 2
    panel_3d(fig, [0.11, y1, wid, hgt], renders[("anno", k)], box, la, dict(xy=np.array(xy), names=disp, cols=cols))
    panel_3d(fig, [0.11 + wid + 0.14, y1, wid, hgt], renders[("var", k)], box, lb)
h = [Patch(color=S.REGION_FILL["Lobe1"], label="Lobe1"), Patch(color=S.REGION_FILL["Lobe2"], label="Lobe2"),
     Patch(color=S.REGION_FILL["Nflank"], label="N-flank, Linker, C-ext\n(and residues 1359–1382 in 3D)"),
     Patch(color=S.REGION_FILL["SnAC"], label="SnAC"), Patch(color=S.MOTIF_COL, label="Helicase motif"),
     Patch(color=S.SURFACE_COL["pocket"], label="Nucleotide (ADP-BeF3-Mg)\nand nucleotide pocket"),
     Patch(color=S.SURFACE_COL["DNA"], label="DNA and DNA interface"),
     Patch(color=S.SURFACE_COL["histone"], label="Histones and histone interface"),
     Patch(color=S.SURFACE_COL["lobe"], label="Lobe1–lobe2 interface"),
     Line2D([], [], marker="o", ls="", color=S.CLS["P"], ms=4, label="Residue with a pathogenic variant"),
     Line2D([], [], marker="o", ls="", color=S.CLS["VUS"], ms=4, label="Residue with VUS only")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, -0.005), ncol=4, fontsize=5.3, frameon=False)
S.save(fig, __file__)
