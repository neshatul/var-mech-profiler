#!/usr/bin/env python
"""a4_modes -- mechanistic modes per variant, mode enrichment, state-dependent modes, candidate VUS and the
raw-descriptor test of the state change.

Acronyms: pathogenic or likely pathogenic (P); variant of uncertain significance (VUS); conflicting classifications of
pathogenicity (CCP); odds ratio (OR); Benjamini-Hochberg (BH); relative solvent accessibility (RSA).
States: 7VDV = ATP-bound (key ATP); 9A0K = apo (key APO); delta = 7VDV minus 9A0K.

WHAT IT COMPUTES (Methods 5.9, 5.12)
  mode            a family is a mode of a variant in a state when its family score Z >= 1 (one reference benign SD
                  toward the pathogenic side). Modes are counted per variant and state.
  mode enrichment for each family and state, a 2 x 2 table of P status against mode status; OR with Woolf CI, Fisher
                  p, residue-cluster label-permutation p (10,000), Holm over the six families of a state. Coevolution
                  is counted only among variants with an alignment column. Also the P-vs-VUS rank-biserial r of the
                  number of modes.
  state-dependent a family of a variant whose delta Z falls outside the central 95 % (2.5th-97.5th percentile) of the
                  VUS delta Z; "ATP-gained" above the band (higher in 7VDV), "ATP-lost" below it. Substitution is
                  sequence-only and never state-dependent.
  candidates      VUS (including CCP) with a coevolution mode in 7VDV or 9A0K, at least two modes in 7VDV or 9A0K,
                  and a residue on a 7VDV surface enriched for P (nucleotide pocket, DNA interface, lobe1-lobe2
                  interface). The same rule is applied to P to measure capture. The rule is descriptive.
  drill-down      raw descriptors (no weights), group vs rest of module: rank-biserial r with a burial-matched residue
                  membership null (10,000), BH within each group and state; groups listed in DRILL.

INPUT   results/main_variant_scores.tsv (a2_enrichment.py), results/reference.npz, data/*.
OUTPUT (results/)
  variant_modes.tsv        one row per variant: Z per state and family, delta Z, modes, n_modes, state_dependent,
                           residue annotation
  mode_enrichment.tsv      state, family, n_scored, n_mode, n_P_mode, frac_P_with_mode, frac_rest_with_mode, OR, ci_lo,
                           ci_hi, p_fisher, p_perm, holm
  mode_profiles_P.tsv      mode profile (7VDV and 9A0K) with counts of P and VUS
  candidates.tsv           candidate VUS sorted by 7VDV coevolution Z
  feature_drilldown.tsv    state, group, column, block, n_in, n_out, median_in, median_out, r, p, q_bh
  modes_summary.txt        mode counts, state-dependence bands, candidate capture, drill-down hits

ARGUMENTS
  --mode-min FLOAT  mode threshold in benign SD (default 1.0)
  --perm INT        permutations (default 10000)
  --seed INT        (default 20261112)

LIMITATIONS
  * The threshold Z >= 1 is a convention, not a fitted cut-off.
  * The state-dependence band is set by the VUS, which include unrecognized pathogenic variants.
  * Runtime under 1 minute.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import argparse
import sys

sys.dont_write_bytecode = True
import numpy as np                                                          # noqa: E402
import pandas as pd                                                         # noqa: E402

import common as C                                                          # noqa: E402
import a2_enrichment as A2                                                  # noqa: E402

FAMS = list(C.FAMILIES)
STATE_DEP = [f for f in FAMS if f != "Substitution"]
DRILL = [("ATP", "nucleotide pocket"), ("APO", "nucleotide pocket"), ("delta", "nucleotide pocket"),
         ("ATP", "DNA interface"), ("ATP", "lobe1-lobe2 interface"), ("APO", "lobe1-lobe2 interface"),
         ("delta", "lobe1-lobe2 interface, 7VDV only"), ("ATP", "no listed surface")]
ENRICHED_SURF = ["nuc_pocket", "dna_if_7VDV", "interlobe_if_7VDV"]
ID = ["variant", "pos", "wt", "mut", "klass"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode-min", type=float, default=1.0)
    ap.add_argument("--perm", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=C.SEED)
    a = ap.parse_args(argv)
    rng = np.random.default_rng(a.seed)
    VS = pd.read_csv(C.out_path("main_variant_scores.tsv"), sep="\t")
    RA = pd.read_csv(C.DATA + "/residue_annotation.tsv", sep="\t")
    wide = None
    for st in ("ATP", "APO", "delta"):
        s = VS[VS.state == st][ID + ["z_%s" % f for f in FAMS] + (["dominant_family"] if st != "delta" else [])]
        s = s.rename(columns={**{"z_%s" % f: "%s_%s" % (st, f) for f in FAMS}, "dominant_family": "dominant_%s" % st})
        wide = s if wide is None else wide.merge(s, on=ID, how="outer")
    wide = wide.merge(RA, on="pos", how="left", suffixes=("", "_res")).drop(columns="wt_res")
    lines = []
    for st in ("ATP", "APO"):
        Z = wide[["%s_%s" % (st, f) for f in FAMS]].to_numpy()
        has = np.isfinite(Z[:, 0]) | np.isfinite(Z[:, 1])
        M = (Z >= a.mode_min)
        wide["modes_%s" % st] = ["+".join(f for f, m in zip(FAMS, row) if m) if h else "" for row, h in zip(M, has)]
        wide["n_modes_%s" % st] = np.where(has, M.sum(1), np.nan)
    rest = wide.klass.isin(["VUS", "CCP"])
    dep = [[] for _ in range(len(wide))]
    for f in STATE_DEP:
        d = wide["delta_%s" % f]
        lo, hi = np.nanpercentile(d[rest], 2.5), np.nanpercentile(d[rest], 97.5)
        lines.append("state-dependence band %s: delta z in [%.3f, %.3f]" % (f, lo, hi))
        for i, v in enumerate(d):
            if np.isfinite(v) and v > hi:
                dep[i].append("%s:ATP-gained" % f)
            elif np.isfinite(v) and v < lo:
                dep[i].append("%s:ATP-lost" % f)
    wide["state_dependent"] = [";".join(x) for x in dep]
    wide["n_state_dependent"] = [len(x) for x in dep]
    wide.to_csv(C.out_path("variant_modes.tsv"), sep="\t", index=False, float_format="%.4g")

    # ------------------------------------------------------------------ mode enrichment (P vs VUS)
    rows = []
    for st in ("ATP", "APO"):
        S = wide[wide["n_modes_%s" % st].notna() & wide.klass.isin(["P", "VUS", "CCP"])].reset_index(drop=True)
        y = (S.klass == "P").to_numpy().astype(int)
        Lp = C.cluster_perm_labels(S.pos.to_numpy(), y, a.perm, rng)
        for f in FAMS:
            g = S["modes_%s" % st].str.split("+").apply(lambda m: f in m).to_numpy()
            ok = S["%s_Coevolution" % st].notna().to_numpy() if f == "Coevolution" else np.ones(len(S), bool)
            aa, bb = int((g & ok & (y == 1)).sum()), int((g & ok & (y == 0)).sum())
            cc, dd = int((~g & ok & (y == 1)).sum()), int((~g & ok & (y == 0)).sum())
            orv, lo, hi = C.or_ci(aa, bb, cc, dd)
            pp = C.count_perm_p((Lp[:, g & ok] == 1).sum(1), aa)
            rows.append(dict(state=st, family=f, n_scored=int(ok.sum()), n_mode=aa + bb, n_P_mode=aa,
                             frac_P_with_mode=aa / max(aa + cc, 1), frac_rest_with_mode=bb / max(bb + dd, 1),
                             OR=orv, ci_lo=lo, ci_hi=hi, p_fisher=C.fisher_p(aa, bb, cc, dd), p_perm=pp))
        R, F = C.midranks(S[["n_modes_%s" % st]].to_numpy(float))
        r0 = C.rank_biserial(R, F, y[None, :])[0][0]
        pn = C.perm_p_two_sided([r0], C.rank_biserial(R, F, Lp))[0]
        lines.append("%s: mode count P median %.0f (mean %.2f) vs rest median %.0f (mean %.2f); r = %.3f, p = %.4g"
                     % (st, S.loc[y == 1, "n_modes_%s" % st].median(), S.loc[y == 1, "n_modes_%s" % st].mean(),
                        S.loc[y == 0, "n_modes_%s" % st].median(), S.loc[y == 0, "n_modes_%s" % st].mean(), r0, pn))
    E = pd.DataFrame(rows)
    E["holm"] = E.groupby("state")["p_perm"].transform(lambda s: C.holm(s.to_numpy()))
    E.to_csv(C.out_path("mode_enrichment.tsv"), sep="\t", index=False, float_format="%.4g")

    # ------------------------------------------------------------------ mode profiles and state dependence
    pair = wide["n_modes_ATP"].notna() & wide["n_modes_APO"].notna()
    W2 = wide[pair & wide.klass.isin(["P", "VUS", "CCP"])].copy()
    W2["profile"] = "7VDV[" + W2.modes_ATP.replace("", "none") + "] 9A0K[" + W2.modes_APO.replace("", "none") + "]"
    prof = W2.groupby("profile").agg(n_P=("klass", lambda k: (k == "P").sum()),
                                     n_rest=("klass", lambda k: (k != "P").sum()))
    prof.sort_values(["n_P", "n_rest"], ascending=False).to_csv(C.out_path("mode_profiles_P.tsv"), sep="\t")
    for k, nm in (("P", "P"), ("rest", "VUS+CCP")):
        sel = W2.klass == "P" if k == "P" else W2.klass != "P"
        same = (W2.loc[sel, "modes_ATP"] == W2.loc[sel, "modes_APO"]).mean()
        sd = (W2.loc[sel, "n_state_dependent"] > 0).mean()
        lines.append("%s paired %d: identical mode set in both states %.3f; >= 1 state-dependent mode %.3f"
                     % (nm, sel.sum(), same, sd))
    for f in STATE_DEP:
        for dirn in ("ATP-gained", "ATP-lost"):
            tag = "%s:%s" % (f, dirn)
            nP = W2.loc[W2.klass == "P", "state_dependent"].str.contains(tag, regex=False).sum()
            nR = W2.loc[W2.klass != "P", "state_dependent"].str.contains(tag, regex=False).sum()
            lines.append("state-dependent %-28s P %2d / %d   rest %3d / %d" % (tag, nP, (W2.klass == "P").sum(), nR,
                                                                         (W2.klass != "P").sum()))

    # ------------------------------------------------------------------ candidates
    surf = wide[ENRICHED_SURF].fillna(False).astype(bool).any(axis=1)
    cA = wide.modes_ATP.fillna("").str.contains("Coevolution")
    cB = wide.modes_APO.fillna("").str.contains("Coevolution")
    tA, tB = wide.n_modes_ATP >= 2, wide.n_modes_APO >= 2
    rule = (cA | cB) & (tA | tB) & surf

    def both_lab(a_, b_):
        return np.where(a_ & b_, "both", np.where(a_, "7VDV", np.where(b_, "9A0K", "")))
    wide["coev_mode_in"] = both_lab(cA.to_numpy(), cB.to_numpy())
    wide["two_modes_in"] = both_lab(tA.to_numpy(), tB.to_numpy())
    cand = wide[rule & wide.klass.isin(["VUS", "CCP"])].copy()
    cand["surfaces_7VDV"] = cand.apply(lambda r: ",".join(n for c, n in zip(ENRICHED_SURF, ["pocket", "DNA",
                                                                                          "lobe interface"])
                                                          if bool(r[c])), axis=1)
    keepc = ["variant", "pos", "wt", "mut", "klass", "region", "motif", "nuc_pocket", "dna_if_7VDV",
             "interlobe_if_7VDV", "surfaces_7VDV", "modes_ATP", "modes_APO", "coev_mode_in", "two_modes_in",
             "state_dependent"] + ["ATP_%s" % f for f in FAMS] + ["APO_%s" % f for f in FAMS]
    cand = cand.sort_values("ATP_Coevolution", ascending=False)[keepc]
    cand.to_csv(C.out_path("candidates.tsv"), sep="\t", index=False, float_format="%.3g")
    nPr = int((rule & (wide.klass == "P")).sum())
    nP = int(((wide.klass == "P") & wide.n_modes_ATP.notna() & wide.n_modes_APO.notna()).sum())
    lines.append("candidate rule: %d VUS/CCP; captures %d / %d paired P; %d / %d paired VUS+CCP"
                 % (len(cand), nPr, nP, len(cand), int((pair & wide.klass.isin(["VUS", "CCP"])).sum())))

    # ------------------------------------------------------------------ raw-descriptor drill-down
    ref = C.load_reference()
    Ms, Xs = {}, {}
    for st in ("ATP", "APO"):
        M, X = C.load_state(st, ref)
        keep = M.klass.isin(["P", "VUS", "CCP"]).to_numpy()
        Ms[st], Xs[st] = M[keep].reset_index(drop=True), X[keep]
    ia = pd.Series(np.arange(len(Ms["ATP"])), index=Ms["ATP"].variant)
    ib = pd.Series(np.arange(len(Ms["APO"])), index=Ms["APO"].variant)
    com = ia.index.intersection(ib.index)
    Ms["delta"] = Ms["ATP"].iloc[ia[com].to_numpy()].reset_index(drop=True)
    Xs["delta"] = Xs["ATP"][ia[com].to_numpy()] - Xs["APO"][ib[com].to_numpy()]
    out = []
    for st, gname in DRILL:
        M, X = Ms[st], Xs[st]
        mask = C.groups_for(M, st)[("surface", gname)]
        pos = M.pos.to_numpy()
        res = np.unique(pos)
        ing = np.isin(res, np.unique(pos[mask]))
        strata = pd.Series(C.residue_strata(pos, M.rsa_wt.to_numpy()), index=pos).groupby(level=0).first() \
            .reindex(res).to_numpy()
        Rm = A2.membership_null(ing, strata, a.perm, rng)
        Lv = Rm[:, np.searchsorted(res, pos)]
        R, F = C.midranks(X)
        r0 = C.rank_biserial(R, F, mask.astype(int)[None, :])[0]
        p = C.perm_p_two_sided(r0, C.rank_biserial(R, F, Lv))
        const = ~(np.nanmax(X, 0) > np.nanmin(X, 0))
        r0[const], p[const] = np.nan, np.nan
        q = C.bh(p)
        for j, c in enumerate(ref["cols"]):
            out.append(dict(state=st, group=gname, column=c, block=ref["col_block"][j], n_in=int(mask.sum()),
                            n_out=int((~mask).sum()), median_in=np.nanmedian(X[mask, j]),
                            median_out=np.nanmedian(X[~mask, j]), r=r0[j], p=p[j], q_bh=q[j]))
    D = pd.DataFrame(out)
    D.to_csv(C.out_path("feature_drilldown.tsv"), sep="\t", index=False, float_format="%.4g")
    for (st, g), d in D.groupby(["state", "group"], sort=False):
        top = d[d.q_bh < 0.05].sort_values("p")
        lines.append("drill %s | %s: %d features q < 0.05; by block %s; top: %s" % (
            st, g, len(top), top.block.value_counts().to_dict(),
            ", ".join("%s %.2f" % (c, r) for c, r in zip(top.column.head(8), top.r.head(8)))))
    open(C.out_path("modes_summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("[done] results/variant_modes.tsv, mode_enrichment.tsv, candidates.tsv, feature_drilldown.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
