#!/usr/bin/env python
"""figS2_descriptor_volcano_labeled -- Supplementary Figure S2, the descriptor-level tests of Figure 4 with every
descriptor that passes BH p_adj < 0.05 numbered and named.

Acronyms: variant of uncertain significance (VUS); Benjamini-Hochberg (BH); adjusted p value (p_adj); standard
deviation (SD); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT DRAWS
  The two panels of Figure 4 (A 7VDV, B 9A0K). Significant descriptors carry a number placed off the data with a
  leader line; the key under each panel gives block code and plain-language name (data/descriptor_dictionary.tsv).
  Superscripts: w, wild type; m, mutant; m-w, mutant minus wild type.

INPUT   results/main_feature_tests.tsv, data/descriptor_dictionary.tsv
OUTPUT  figures/figS2_descriptor_volcano_labeled.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * Label placement is greedy: each number takes the nearest free spot that hides no point.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402

import common as C                                                          # noqa: E402
import fig04_descriptor_volcano as V                                        # noqa: E402

plt = S.plt
LAB = S.descriptor_labels()
BLK = {}


def place_labels(ax, fig, items, data_xy, fs=4.8, pad=1.5):
    """each label at the nearest offset that hides no data point and no other label; leader line when moved"""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    tr = ax.transData
    P = tr.transform(np.asarray(data_xy, float))
    scale = fig.dpi / 72.0
    placed = []
    axbb = ax.get_window_extent(rend)
    offs = [(dx, dy) for rad in (4, 8, 13, 19, 26, 34) for dx, dy in
            ((rad, rad * .3), (rad, -rad * .3), (-rad, rad * .3), (-rad, -rad * .3), (0, rad), (0, -rad),
             (rad, rad), (-rad, rad), (rad, -rad), (-rad, -rad))]
    for txt, x, y in items:
        px, py = tr.transform((x, y))
        t = ax.text(x, y, txt, fontsize=fs, ha="center", va="center")
        bb = t.get_window_extent(rend)
        w, h = bb.width + pad * scale, bb.height + pad * scale
        t.remove()
        best = None
        for dx, dy in offs:
            cx, cy = px + dx * scale, py + dy * scale
            box = (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
            if box[0] < axbb.x0 or box[2] > axbb.x1 or box[1] < axbb.y0 or box[3] > axbb.y1 + 30 * scale:
                continue
            hit = np.any((P[:, 0] > box[0] - 2 * scale) & (P[:, 0] < box[2] + 2 * scale) &
                         (P[:, 1] > box[1] - 2 * scale) & (P[:, 1] < box[3] + 2 * scale))
            if hit or any(not (box[2] < b[0] or box[0] > b[2] or box[3] < b[1] or box[1] > b[3]) for b in placed):
                continue
            best = (dx, dy, box)
            break
        if best is None:
            best = (offs[-1][0], offs[-1][1], None)
        dx, dy, box = best
        if box is not None:
            placed.append(box)
        far = abs(dx) > 5 or abs(dy) > 5
        ax.annotate(txt, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=fs, ha="center", va="center",
                    annotation_clip=False,
                    arrowprops=dict(arrowstyle="-", lw=0.3, color="#777777", shrinkA=0, shrinkB=1.5) if far else None)


fig, axs = plt.subplots(1, 2, figsize=(7.2, 7.4), sharey=True)
fig.subplots_adjust(left=0.08, right=0.72, top=0.96, bottom=0.45, wspace=0.08)
tops = V.draw(fig, axs)
F = S.res("main_feature_tests.tsv")
for ax, st in zip(axs, ("ATP", "APO")):
    d = F[(F.state == st) & F.r.notna()]
    top = tops[st]
    place_labels(ax, fig, [(str(i), r.r, -np.log10(r.p)) for i, r in enumerate(top.itertuples(), 1)],
                 np.c_[d.r.values, -np.log10(d.p.values)])
    lst = ["%d  %s  %s" % (i, C.CODE[r.block], LAB[r.column]) for i, r in enumerate(top.itertuples(), 1)]
    ax.text(0.0, -0.16, "BH $p_\\mathrm{adj}$ < 0.05 (block, descriptor):\n" + "\n".join(lst), transform=ax.transAxes,
            ha="left", va="top", fontsize=4.9, linespacing=1.4)
fig.text(0.74, 0.43, "Abbreviations:\nw, wild type (superscript)\nm, mutant (superscript)\nm−w, mutant minus wild type\n"
         "SD, standard deviation over\nfive replicate models\nddG, folding free-energy change\nH-bond, hydrogen bond\n"
         "z, site z-score of the\ncoevolution energy\nBH, Benjamini–Hochberg", fontsize=5.4, va="top")
S.save(fig, __file__)
