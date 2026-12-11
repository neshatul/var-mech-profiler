"""modemap -- the mode-map layout shared by Figure 9 (pathogenic variants) and Figure 11 (candidate VUS); import only.

Acronyms: variant of uncertain significance (VUS); standard deviation (SD); 7VDV = ATP-bound model; 9A0K = apo model.

Layout: a heat map of family score Z (6 families x 2 states; benign SD; color clipped -2 to 3); black frame = mode
(Z >= 1); "-" = no alignment column (coevolution not scored). A triangle in the 7VDV cell marks a state-dependent
family: up, the family Z rose from 9A0K to 7VDV beyond the central 95 % of VUS changes; down, it fell beyond it.
Right of the map, yes/no columns drawn as filled squares (pocket, DNA interface, lobe1-lobe2 interface in 7VDV, and
any state-dependent family), a region color strip (colors as in Figure 1, keyed once) and the helicase motif name.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

import figstyle as S

FAMS = S.FAMS
YESNO = [("nuc_pocket", "Pocket"), ("dna_if_7VDV", "DNA\ninterface"), ("interlobe_if_7VDV", "Lobe\ninterface"),
         ("_sd", "State-\ndependent")]


def draw(fig, d, rect, ylabels, fs_rows=5.0):
    """d: one row per variant with ATP_<family>, APO_<family>, region, motif, surfaces, state_dependent"""
    ax = fig.add_axes(rect)
    M = d[["ATP_%s" % f for f in FAMS] + ["APO_%s" % f for f in FAMS]].to_numpy(float)
    im = ax.imshow(np.clip(M, -2, 3), cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-2, vcenter=0, vmax=3), aspect="auto")
    sd = d.state_dependent.fillna("").astype(str).tolist()
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]) and M[i, j] >= 1:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="black", lw=0.7))
            if not np.isfinite(M[i, j]):
                ax.text(j, i, "-", ha="center", va="center", fontsize=5, color="#666666")
        for t in [x for x in sd[i].split(";") if x]:
            f, dirn = t.split(":")
            ax.plot(FAMS.index(f), i, "^" if dirn == "ATP-gained" else "v", ms=2.8, mfc="white", mec="black",
                    mew=0.5)
    ax.axvline(5.5, color="black", lw=1.2)
    ax.set_xticks(range(12))
    ax.set_xticklabels([S.FAM_TICK[f] for f in FAMS] * 2, rotation=90, fontsize=5.6)
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(ylabels, fontsize=fs_rows)
    for x_, key in ((2.5, "ATP"), (8.5, "APO")):
        ax.text(x_, -0.9, S.STATE_TXT[key], ha="center", va="bottom", fontsize=7, fontweight="bold",
                color=S.STATE_COL[key])
    # yes/no columns, region strip and motif
    x0 = rect[0] + rect[2] + 0.01
    ax2 = fig.add_axes([x0, rect[1], 0.16, rect[3]], sharey=ax)
    flags = {c: d[c].fillna(False).astype(bool).to_numpy() for c, _ in YESNO if c != "_sd"}
    flags["_sd"] = np.array([bool(s) for s in sd])
    for j, (c, _) in enumerate(YESNO):
        for i, v in enumerate(flags[c]):
            if v:
                ax2.plot(j, i, "s", color="#333333", ms=2.8)
    jr, jm = len(YESNO), len(YESNO) + 1
    for i, v in enumerate(d.region):
        ax2.add_patch(Rectangle((jr - 0.4, i - 0.5), 0.8, 1.0, color=S.REGION_FILL.get(v, "#ffffff"), lw=0))
    for i, v in enumerate(d.motif):
        if isinstance(v, str) and v:
            ax2.text(jm, i, v, ha="center", va="center", fontsize=4.8, fontweight="bold")
    ax2.set_xlim(-0.6, jm + 0.6)
    ax2.set_xticks(range(jm + 1))
    ax2.set_xticklabels([t for _, t in YESNO] + ["Region", "Helicase\nmotif"], rotation=90, fontsize=5.6)
    ax2.tick_params(axis="y", left=False, labelleft=False)
    ax2.tick_params(axis="x", length=0)
    for s_ in ax2.spines.values():
        s_.set_visible(False)
    for j in range(jm + 1):
        ax2.axvline(j + 0.5, color="#eeeeee", lw=0.4, zorder=0)
    return ax, ax2, im


def keys(fig, im, x, y_top, extra=()):
    """colorbar and one key for frames, symbols and region colors"""
    cax = fig.add_axes([x, y_top - 0.2, 0.015, 0.2])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Family Z (benign SD;\nclipped −2 to 3)", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    h = [Patch(fc="white", ec="black", lw=0.8, label="Mode (Z ≥ 1)"),
         Line2D([], [], marker="^", ls="", mfc="white", mec="black", ms=4, label="State-dependent, higher in 7VDV"),
         Line2D([], [], marker="v", ls="", mfc="white", mec="black", ms=4, label="State-dependent, lower in 7VDV"),
         Line2D([], [], marker="s", ls="", color="#333333", ms=4, label="Yes (7VDV surface;\nany state-dependent family)"),
         Patch(fc="white", ec="white", label="–  Coevolution not scored")]
    h += [Patch(color=S.REGION_FILL[r], label=S.REGION_NAME[r]) for r in ("Lobe1", "Lobe2", "SnAC")]
    h += [Patch(color=S.REGION_FILL["Nflank"], label="N-flank, Linker, C-ext")]
    h += list(extra)
    fig.legend(handles=h, loc="upper left", bbox_to_anchor=(x - 0.01, y_top - 0.23), frameon=False, fontsize=5.4)
