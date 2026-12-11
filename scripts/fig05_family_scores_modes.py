#!/usr/bin/env python
"""fig05_family_scores_modes -- Figure 5, per-variant family scores and the enrichment of mechanistic modes.

Acronyms: variant of uncertain significance (VUS); standard deviation (SD); odds ratio (OR); confidence interval (CI);
Holm-adjusted permutation p value (p_adj); not significant (n.s.); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT DRAWS
  A (7VDV), B (9A0K): family score Z (Eq. 12; reference benign SD) of pathogenic variants (dark boxes, black dots) and
     VUS (pale boxes); boxes = median and interquartile range, whiskers 1.5 x IQR; dotted line = mode threshold Z = 1.
     Above each family: rank-biserial r (pathogenic vs VUS) and stars of its Holm p_adj (6 families x 2 states).
  C  odds ratio (log scale, 95 % Woolf CI) of carrying each mode, pathogenic vs VUS, per state; the table on the
     right gives pathogenic variants with the mode / pathogenic variants scored (percent), the percent of VUS with the
     mode, and the stars of the Holm p_adj (6 families per state). Stars: * < 0.05, ** < 0.01, *** < 0.001.

INPUT   results/main_variant_scores.tsv, results/main_score_tests.tsv, results/mode_enrichment.tsv
OUTPUT  figures/fig05_family_scores_modes.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * Coevolution is scored only for variants whose residue has an alignment column (43 pathogenic, 366 VUS).
  * Boxes pool every variant of a class; several variants at one residue share their structure descriptors.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402
from matplotlib.patches import Patch                                        # noqa: E402
from matplotlib.lines import Line2D                                         # noqa: E402

plt = S.plt
FAMS = S.FAMS
VS, E, ST = S.res("main_variant_scores.tsv"), S.res("mode_enrichment.tsv"), S.res("main_score_tests.tsv")
fig = plt.figure(figsize=(7.2, 6.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], left=0.09, right=0.98, top=0.93, bottom=0.08, hspace=0.42,
                      wspace=0.3)
gs2 = fig.add_gridspec(2, 1, height_ratios=[1.15, 1], left=0.25, right=0.66, top=0.93, bottom=0.08, hspace=0.42)
for k, st in enumerate(("ATP", "APO")):
    ax = fig.add_subplot(gs[0, k])
    d = VS[VS.state == st]
    for i, f in enumerate(FAMS):
        for j, (grp, sel) in enumerate((("P", d.klass == "P"), ("VUS", d.klass != "P"))):
            v = d.loc[sel, "z_%s" % f].dropna().to_numpy()
            x = i + (-0.19 if grp == "P" else 0.19)
            bp = ax.boxplot(v, positions=[x], widths=0.32, patch_artist=True, showfliers=False,
                            medianprops=dict(color="black", lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
            bp["boxes"][0].set(facecolor=S.FAM_COLORS[f], alpha=0.95 if grp == "P" else 0.35, lw=0.6,
                               edgecolor=S.CLS[grp])
            if grp == "P":
                jit = np.random.default_rng(i * 10 + j).uniform(-0.1, 0.1, len(v))
                ax.scatter(x + jit, v, s=2.5, color="black", zorder=3, lw=0)
        e = ST[(ST.state == st) & (ST.set == f)].iloc[0]
        ax.text(i, 4.55, "r = %.2f\n%s" % (e.r, S.stars(e.holm) or "n.s."), ha="center", fontsize=5.3)
    ax.axhline(0, color="black", lw=0.5)
    ax.axhline(1, color="#555555", lw=0.6, ls=":")
    ax.set_ylim(-3, 5.6)
    ax.set_xticks(range(len(FAMS)))
    ax.set_xticklabels([S.FAM_TICK[f] for f in FAMS], fontsize=5.4)
    ax.set_ylabel("Family score Z (reference benign SD)")
    S.state_tag(ax, st, x=0.5, y=1.09, ha="center")
    S.letter(ax, "AB"[k])
h = [Patch(fc="#666666", ec=S.CLS["P"], label="Pathogenic (dark box; dots)"),
     Patch(fc="#cccccc", ec=S.CLS["VUS"], label="VUS (pale box)"),
     Line2D([], [], color="#555555", ls=":", lw=0.8, label="Mode threshold, Z = 1")]
fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.53, 0.505), ncol=3, frameon=False, fontsize=5.8)

ax = fig.add_subplot(gs2[1, 0])
y = np.arange(len(FAMS))
rows = []
for st in ("ATP", "APO"):
    d = E[E.state == st].set_index("family").reindex(FAMS)
    off = -0.17 if st == "ATP" else 0.17
    ax.errorbar(d.OR, y + off, xerr=[d.OR - d.ci_lo, d.ci_hi - d.OR], fmt="o", ms=3.5, color=S.STATE_COL[st], lw=0.8,
                capsize=1.5)
    for yy, r in zip(y + off, d.itertuples()):
        n = int(round(r.n_P_mode / r.frac_P_with_mode)) if r.frac_P_with_mode else int(r.n_scored)
        rows.append((yy, st, "%d/%d (%d%%)" % (r.n_P_mode, n, round(100 * r.n_P_mode / n)),
                     "%d%%" % round(100 * r.frac_rest_with_mode), S.stars(r.holm) or "n.s."))
ax.set_xscale("log")
ax.set_xlim(0.4, 20)
S.log_ticks(ax)
ax.axvline(1, color="black", lw=0.6)
ax.set_yticks(y)
ax.set_yticklabels([S.FAM_TEXT[f] for f in FAMS])
ax.invert_yaxis()
ax.set_xlabel("Odds ratio of carrying the mode, pathogenic vs VUS\n(log scale; 95% CI)")
S.letter(ax, "C")
# compact table aligned with the forest rows
tx = [1.05, 1.36, 1.55]
for x_, t_ in zip(tx, ("Pathogenic", "VUS", "Sig.")):
    ax.text(x_, -0.75, t_, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6, fontweight="bold")
for yy, st, a_, b_, s_ in rows:
    for x_, t_ in zip(tx, (a_, b_, s_)):
        ax.text(x_, yy, t_, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5.6,
                color=S.STATE_COL[st])
h = [Line2D([], [], color=S.STATE_COL[s], marker="o", ms=3.5, lw=0.8, label=S.STATE_TXT[s]) for s in ("ATP", "APO")]
ax.legend(handles=h, loc="lower right", fontsize=5.6, frameon=True, framealpha=0.9)
S.save(fig, __file__)
