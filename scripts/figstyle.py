"""figstyle -- fixed colors, labels, number formats and file output shared by the figure and table scripts (import only).

Acronyms: SWI/SNF-related matrix-associated actin-dependent regulator of chromatin A4 (SMARCA4); variant of uncertain
significance (VUS); adenosine triphosphate (ATP); portable document format (PDF); portable network graphics (PNG);
dots per inch (dpi); Holm-adjusted p value (p_adj).

Conventions applied to every figure (author, 2026-12-10):
  * Panels carry a bold capital letter (A, B, C) and no title. What a panel shows is stated in the manuscript caption;
    states and categories are named in keys or axis labels.
  * Every label starts with a capital letter, except symbols (r, p, Z, D, U) and codes (7VDV, 9A0K).
  * One color per entity in every figure: block colors, family colors, state colors, class colors and structure colors.
  * Numbers: effect sizes, odds ratios and CIs with 2 decimals; p and p_adj with 3 decimals, "< 0.001" below that.
  * Output: figures/<script>.pdf (vector, TrueType fonts) and figures/<script>.png (600 dpi), no caption text inside.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 7, "axes.titlesize": 8,
                            "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                            "legend.fontsize": 6.3, "font.family": "DejaVu Sans"})
import matplotlib.pyplot as plt                                             # noqa: E402
import matplotlib.ticker                                                    # noqa: E402,F401
import pandas as pd                                                         # noqa: E402

import common as C                                                          # noqa: E402

FIGDIR = os.path.join(C.ROOT, "figures")
TABDIR = os.path.join(C.ROOT, "tables")

BLOCK_COLORS = {"T": "#8c564b", "Smat": "#9467bd", "Shot": "#c5b0d5", "R": "#1f77b4", "H": "#2ca02c",
                "F": "#d62728", "P": "#ff7f0e", "SSP": "#17becf", "MDFS": "#e377c2"}
BLOCK_HATCH = {"Shot": "////", "H": "....", "SSP": "xxxx"}
BLOCK_TEXT = {"T": "T, 3Di structure topology", "Smat": "B, Substitution matrix", "Shot": "S, Substitution identity",
              "R": "R, Burial", "H": "H, Contact chemistry", "F": "F, Stability", "P": "P, Potts coevolution",
              "SSP": "2°, Window propensity", "MDFS": "M, Site proximity"}
FAMS = list(C.FAMILIES)
FAM_COLORS = {"Coevolution": "#ff7f0e", "Stability": "#d62728", "Packing": "#1f77b4", "Substitution": "#9467bd",
              "Local structure": "#8c564b", "Site proximity": "#e377c2", "None": "#9a9a9a"}
FAM_TEXT = {"Coevolution": "Coevolution (P)", "Stability": "Stability (F)", "Packing": "Packing (R + H)",
            "Substitution": "Substitution (B + S)", "Local structure": "Local structure (T + 2°)",
            "Site proximity": "Site proximity (M)"}
FAM_TICK = {"Coevolution": "Coevolution", "Stability": "Stability", "Packing": "Packing",
            "Substitution": "Substitution", "Local structure": "Local\nstructure", "Site proximity": "Site\nproximity"}
CLS = {"P": "#b2182b", "VUS": "#7f7f7f"}
STATE_COL = {"ATP": "#1b7837", "APO": "#762a83"}
STATE_TXT = {"ATP": "7VDV ATP-bound", "APO": "9A0K apo", "delta": "7VDV minus 9A0K"}
# regions: one name and one color in every figure (Fig. 1 is the reference)
REGION_SPANS = [("Nflank", 731, 756), ("Lobe1", 757, 1051), ("Linker", 1052, 1080), ("Lobe2", 1081, 1194),
                ("Cext", 1195, 1321), ("SnAC", 1322, 1358)]
REGION_NAME = {"Nflank": "N-flank", "Lobe1": "Lobe1", "Linker": "Linker", "Lobe2": "Lobe2", "Cext": "C-ext",
               "SnAC": "SnAC"}
REGION_FILL = {"Nflank": "#d9d9d9", "Lobe1": "#a6bddb", "Linker": "#d9d9d9", "Lobe2": "#fdbb84", "Cext": "#d9d9d9",
               "SnAC": "#c7e9c0"}
SURFACE_COL = {"pocket": "#e7298a", "DNA": "#1b9e77", "histone": "#a6761d", "lobe": "#7570b3"}
SURFACE_NAME = {"nucleotide pocket": "Nucleotide pocket", "DNA interface": "DNA interface",
                "lobe1-lobe2 interface": "Lobe1–lobe2 interface", "histone interface": "Histone interface",
                "no listed surface": "No listed surface", "any SF2 motif": "Any helicase motif"}
MOTIF_COL = "#000000"


def cap(s):
    """first letter upper case, rest unchanged"""
    return s[:1].upper() + s[1:] if s else s


def f2(x):
    return "%.2f" % x


def fp(p):
    """p or p_adj: 3 decimals, '< 0.001' below; a 4th decimal only where rounding would cross 0.05"""
    if p != p:
        return "–"
    if p < 0.001:
        return "< 0.001"
    if p < 0.05 <= round(p, 3):            # 3 decimals would hide p < 0.05 (e.g. 0.0495): keep a 4th decimal
        return "%.4f" % p
    return "%.3f" % p


def stars(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


def letter(ax, s, x=-0.02, y=1.02, **kw):
    """bold capital panel letter at the top-left corner of an axes; no title"""
    ax.text(x, y, s, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="right", va="bottom", **kw)


def fig_letter(fig, x, y, s):
    fig.text(x, y, s, fontsize=10, fontweight="bold", ha="left", va="bottom")


def state_tag(ax, st, x=0.98, y=0.98, ha="right"):
    """state named inside the panel (a key, not a title), in the state color"""
    ax.text(x, y, STATE_TXT[st], transform=ax.transAxes, ha=ha, va="top", fontsize=6.5, fontweight="bold",
            color=STATE_COL[st], bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=STATE_COL[st], lw=0.6))


def log_ticks(ax, ticks=(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50)):
    """plain-number ticks on a log x axis"""
    lo, hi = ax.get_xlim()
    t = [v for v in ticks if lo <= v <= hi]
    ax.set_xticks(t)
    ax.set_xticklabels(["%g" % v for v in t])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def res(name):
    return pd.read_csv(os.path.join(C.RES, name), sep="\t")


def descriptor_labels():
    d = pd.read_csv(os.path.join(C.DATA, "descriptor_dictionary.tsv"), sep="\t")
    return dict(zip(d.column, d.label_tex))


def save(fig, script_file, dpi=600):
    """figures/<script basename>.pdf and .png; tight crop, no caption text"""
    base = os.path.splitext(os.path.basename(script_file))[0]
    os.makedirs(FIGDIR, exist_ok=True)
    kw = dict(bbox_inches="tight", pad_inches=0.04)
    fig.savefig(os.path.join(FIGDIR, base + ".pdf"), **kw)
    fig.savefig(os.path.join(FIGDIR, base + ".png"), dpi=dpi, **kw)
    plt.close(fig)
    print("[figure] figures/%s.pdf, .png" % base)


def main_guard(doc):
    if "-h" in sys.argv or "--help" in sys.argv:
        print(doc)
        sys.exit(0)
