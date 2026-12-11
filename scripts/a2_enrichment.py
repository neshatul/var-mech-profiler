#!/usr/bin/env python
"""a2_enrichment -- statistical enrichment of the nine descriptor blocks on SMARCA4 helicase variants, per
conformational state, across structural groups and between states.

Acronyms: SWI/SNF-related matrix-associated actin-dependent regulator of chromatin A4 (SMARCA4); pathogenic or likely
pathogenic (P); variant of uncertain significance (VUS); conflicting classifications of pathogenicity (CCP); area under
the receiver operating characteristic curve (AUROC); Benjamini-Hochberg (BH); odds ratio (OR); confidence interval
(CI); Cochran-Mantel-Haenszel (CMH); relative solvent accessibility (RSA); superfamily 2 (SF2); cross-validation (CV);
smallest OR detectable with 80 % power (mdOR80).
States: 7VDV = ATP-bound model (analysis key ATP); 9A0K = apo model (key APO); delta = 7VDV minus 9A0K.

WHAT IT COMPUTES (Methods 5.5-5.12). Contrast: 50 P against 470 VUS (431 VUS + 39 CCP) in each state.
  L1 descriptor  rank-biserial r (Eqs. 1-2) of P vs VUS for every descriptor; two-sided p from residue-cluster label
                 permutations (Section 5.6, Eq. 3); BH within state.
  L2 block       from the same permutations: undirected U = mean r^2 over the block's descriptors (Eq. 4); directed
                 D = sum_j r_train_j r_j / sum_j |r_train_j| (Eq. 5); competitive K = U minus the mean r^2 of all
                 descriptors (Eq. 6). Holm over 9 blocks x 2 states. Effect size: block-only L2 logistic regression
                 (C = 0.1, median impute, standardize), 5-fold CV grouped by residue, 20 repeats; 95 % CI from 2,000
                 residue-bootstrap resamples of the averaged out-of-fold scores (Eqs. 7-9).
  L3 variant     block and family score Z (Eqs. 10-12) for every variant; P vs VUS r on each Z (same permutations);
                 dominant block and family (largest Z if >= 1, else "none") and their P enrichment.
  L4 groups      SF2 motifs, Pfam regions and structural surfaces: P enrichment (OR with Woolf CI, Eq. 13; Fisher p;
                 label-permutation p; RSA-tertile CMH, Eqs. 14-15; mdOR80); mean Z of the group minus the rest of the
                 module with a residue-membership null, plain and burial-matched (RSA tertile; Section 5.11); P vs VUS
                 inside the group and P inside vs P outside.
  L5 state       paired variants: delta of every descriptor and score; P vs VUS on delta; group vs rest on delta Z
                 (burial-matched, 7VDV RSA); checks (sequence-only blocks must have delta 0; Spearman of the ddG change
                 against the clash-term change).

RANDOM NUMBERS
  The published numbers come from two passes with the same seed: layers L1,L2 and layers L3,L4,L5, each starting a
  fresh generator (numpy default_rng(20261112)). Both passes draw the identical label permutations first. This script
  repeats the two passes, so it reproduces the published tables exactly. Changing the order of any loop changes the
  random stream and moves permutation p values in the third decimal.

OUTPUT (results/<tag>_*.tsv; tag "main" by default)
  feature_tests   state, column, block, n_P, n_rest, median_P, median_rest, r, p, r_train, agree_train, q_bh
  block_tests     state, set, kind, n_cols, U, p_U, D, p_D, K, p_K, holm_U, holm_D, holm_K
  block_cv        state, set, auroc, ci_lo, ci_hi, sd_repeats, n_P, n_rest
  variant_scores  state, variant, pos, wt, mut, klass, z_<9 blocks and 6 families>, dominant_block, dominant_family
  score_tests     state, set, kind, r, p, holm
  dominant_enrich state, level, label, n, n_P, OR, ci_lo, ci_hi, p_fisher, p_perm, holm
  group_P         state, group_set, group, n_var, n_res, n_P, frac_P, frac_P_rest, OR, ci_lo, ci_hi, p_fisher, p_perm,
                  cmh_OR, p_cmh, mdOR80, testable, holm_perm (Holm over groups of one set and state)
  group_shift     state, group_set, group, comparison, set, n_var, n_res, n_P, mean, rest_mean, effect, ci_lo, ci_hi
                  (bootstrap CI of the group mean, not of the effect), p, p_burial, testable, kind, holm, holm_burial
  group_Pcontrast state, group_set, group, contrast, set, n1, n0, effect, p, kind, holm
  delta_checks    check, value
  delta_feature_tests  as feature_tests, on the deltas (BH over all columns)
  ("rest" in column names = the VUS comparison group; klass P / VUS / CCP)

ARGUMENTS
  --perm INT        label permutations (default 10000)
  --gperm INT       membership permutations and sign flips (default 10000)
  --boot INT        bootstrap resamples (default 2000)
  --cv-repeats INT  repeats of the grouped 5-fold CV (default 20)
  --rest {vus_ccp,vus}  comparison group (default vus_ccp; vus drops the 39 CCP variants)
  --drop-motif NAME drop the variants of one SF2 motif (leave-one-motif-out)
  --passes LIST     semicolon-separated layer passes (default "L1,L2;L3,L4,L5", as published)
  --no-cv           skip the AUROC (sensitivity runs)
  --tag STR         output prefix (default main)
  --seed INT        (default 20261112)

LIMITATIONS
  * VUS hold unrecognized pathogenic variants, so every P-vs-VUS effect is biased toward 0.
  * 50 P overall and <= 10 P in most groups: power is low; mdOR80 reports what a group could detect.
  * Descriptor direction and the benign scale come from the reference set of other proteins.
  * Block scores weight correlated descriptors separately (wild-type, mutant and difference forms all count).
  * P descriptors exist only where the alignment has a column (409 of 520 variants).
  * The membership null keeps group size, not contiguity; burial matching uses RSA tertiles, a coarse control.
  * Runtime about 3 minutes on 4 cores; memory about 4 GB.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import argparse
import sys
import warnings

warnings.filterwarnings("ignore")
sys.dont_write_bytecode = True
import numpy as np                                                          # noqa: E402
import pandas as pd                                                         # noqa: E402
from scipy.stats import spearmanr                                           # noqa: E402

import common as C                                                          # noqa: E402

KEYS = ["feature_tests", "block_tests", "block_cv", "variant_scores", "score_tests", "dominant_enrich", "group_P",
        "group_shift", "group_Pcontrast", "delta_checks", "delta_feature_tests"]


# ---------------------------------------------------------------------------------------------- helpers
def residue_sums(pos, V):
    d = pd.DataFrame(V)
    d["pos"] = pos
    g = d.groupby("pos")
    S, N = g.sum(min_count=1).fillna(0.0), g.count()
    return S.index.to_numpy(), S.to_numpy(float), N.to_numpy(float)


def membership_null(ing, strata, nperm, rng):
    """nperm x n_res 0/1 group memberships; residue count kept overall (strata None) or within each stratum."""
    nres = len(ing)
    Pm = np.zeros((nperm, nres))
    if strata is None:
        k = int(ing.sum())
        for i in range(nperm):
            Pm[i, rng.choice(nres, k, replace=False)] = 1.0
        return Pm
    for s in np.unique(strata):
        idx = np.where(strata == s)[0]
        k = int(ing[idx].sum())
        if k == 0:
            continue
        for i in range(nperm):
            Pm[i, rng.choice(idx, k, replace=False)] = 1.0
    return Pm


def shift_stats(S, N, ing, nperm, rng, strata):
    tot_s, tot_n = S.sum(0), N.sum(0)

    def eff(Mk):
        gs, gn = Mk @ S, Mk @ N
        with np.errstate(invalid="ignore", divide="ignore"):
            return gs / gn - (tot_s - gs) / (tot_n - gn)
    obs = eff(ing.astype(float)[None, :])[0]
    p = C.perm_p_two_sided(obs, eff(membership_null(ing, None, nperm, rng)))
    pb = C.perm_p_two_sided(obs, eff(membership_null(ing, strata, nperm, rng)))
    return obs, p, pb


def boot_mean_ci(S, N, ing, nboot, rng):
    Sg, Ng = S[ing], N[ing]
    idx = rng.integers(0, len(Sg), size=(nboot, len(Sg)))
    with np.errstate(invalid="ignore", divide="ignore"):
        bs = Sg[idx].sum(1) / Ng[idx].sum(1)
    return np.nanpercentile(bs, 2.5, 0), np.nanpercentile(bs, 97.5, 0)


def signflip(S, N, ing, nperm, rng):
    Sg, Ng = S[ing], N[ing]
    with np.errstate(invalid="ignore", divide="ignore"):
        obs = Sg.sum(0) / Ng.sum(0)
        Fm = rng.choice([-1.0, 1.0], size=(nperm, len(Sg)))
        null = (Fm @ Sg) / Ng.sum(0)
    return obs, C.perm_p_two_sided(obs, null)


def block_cv_auroc(X, y, pos, cols_idx, repeats, nboot, rng, seed):
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import GroupKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    Xs = X[:, cols_idx]
    keep = np.isfinite(Xs).any(1)
    Xs, yy, gg = Xs[keep], y[keep], pos[keep]
    oof = np.zeros((repeats, len(yy)))
    aucs = []
    for r in range(repeats):
        gkf = GroupKFold(n_splits=5, shuffle=True, random_state=seed + r)
        for tr, te in gkf.split(Xs, yy, gg):
            m = make_pipeline(SimpleImputer(strategy="median", keep_empty_features=True), StandardScaler(),
                              LogisticRegression(C=0.1, max_iter=5000))
            m.fit(Xs[tr], yy[tr])
            oof[r, te] = m.decision_function(Xs[te])
        aucs.append(roc_auc_score(yy, oof[r]))
    mean_oof = oof.mean(0)
    res = np.unique(gg)
    members = [np.where(gg == u)[0] for u in res]
    bs = []
    for _ in range(nboot):
        pick = np.concatenate([members[i] for i in rng.integers(0, len(res), len(res))])
        if 0 < yy[pick].sum() < len(pick):
            bs.append(roc_auc_score(yy[pick], mean_oof[pick]))
    return float(np.mean(aucs)), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), \
        float(np.std(aucs)), int(yy.sum()), int((1 - yy).sum())


def dominant(Zs, names, dom_min=1.0):
    lab = []
    for row in Zs:
        if not np.isfinite(row).any():
            lab.append("")
            continue
        j = int(np.nanargmax(row))
        lab.append(names[j] if row[j] >= dom_min else "none")
    return np.array(lab, object)


# ---------------------------------------------------------------------------------------------- one pass
def run_pass(a, layers, ref, out):
    rng = np.random.default_rng(a.seed)
    sets = C.score_sets(ref)
    names = list(sets)
    fam_names = list(C.FAMILIES)
    cols, cb, wtrain = ref["cols"], ref["col_block"], ref["r_train"]
    data = {}
    for st in ("ATP", "APO"):
        M, X = C.load_state(st, ref)
        keep = M["klass"].isin(["P", "VUS"] if a.rest == "vus" else ["P", "VUS", "CCP"]).to_numpy().copy()
        if a.drop_motif:
            keep = keep & (M["motif"].fillna("") != a.drop_motif).to_numpy()
        M, X = M[keep].reset_index(drop=True), X[keep]
        y = (M["klass"] == "P").to_numpy().astype(int)
        pos = M["pos"].to_numpy()
        print("[%s %s] variants %d (P %d, VUS %d), residues %d" % (C.STATES[st], ",".join(sorted(layers)), len(y),
                                                                  y.sum(), (1 - y).sum(), len(np.unique(pos))),
              flush=True)
        Lp = C.cluster_perm_labels(pos, y, a.perm, rng)
        R, F = C.midranks(X)
        r_obs = C.rank_biserial(R, F, y[None, :])[0]
        r_null = C.rank_biserial(R, F, Lp)
        Zs = C.family_z(X, ref, sets)
        data[st] = dict(M=M, X=X, y=y, pos=pos, Lp=Lp, Zs=Zs)

        if "L1" in layers:
            p = C.perm_p_two_sided(r_obs, r_null)
            Fm = np.isfinite(X)
            for j, c in enumerate(cols):
                ok = Fm[:, j]
                out["feature_tests"].append(dict(
                    state=st, column=c, block=cb[j], n_P=int((ok & (y == 1)).sum()), n_rest=int((ok & (y == 0)).sum()),
                    median_P=np.nanmedian(X[(y == 1) & ok, j]) if (ok & (y == 1)).any() else np.nan,
                    median_rest=np.nanmedian(X[(y == 0) & ok, j]) if (ok & (y == 0)).any() else np.nan,
                    r=r_obs[j], p=p[j], r_train=wtrain[j],
                    agree_train=bool(np.sign(r_obs[j]) == np.sign(wtrain[j]))
                    if np.isfinite(r_obs[j]) and r_obs[j] != 0 else np.nan))

        if "L2" in layers:
            rall_obs = np.nanmean(r_obs ** 2)
            rall_null = np.nanmean(r_null ** 2, 1)
            for nm, idx in sets.items():
                kind = "block" if nm in C.BLOCKS else "family"
                if kind == "family" and len(C.FAMILIES[nm]) == 1:
                    continue
                w = wtrain[idx]
                U = np.nanmean(r_obs[idx] ** 2)
                Un = np.nanmean(r_null[:, idx] ** 2, 1)
                okc = np.isfinite(r_obs[idx])
                D = np.nansum(w * r_obs[idx]) / np.abs(w[okc]).sum()
                Dn = np.nansum(w[None, :] * r_null[:, idx], 1) / np.abs(w[okc]).sum()
                K, Kn = U - rall_obs, Un - rall_null
                out["block_tests"].append(dict(
                    state=st, set=nm, kind=kind, n_cols=len(idx), U=U, p_U=C.perm_p_upper([U], Un[:, None])[0],
                    D=D, p_D=C.perm_p_two_sided([D], Dn[:, None])[0], K=K, p_K=C.perm_p_upper([K], Kn[:, None])[0]))
                if a.no_cv:
                    continue
                r_ = block_cv_auroc(X, y, pos, idx, a.cv_repeats, a.boot, rng, a.seed)
                out["block_cv"].append(dict(state=st, set=nm, auroc=r_[0], ci_lo=r_[1], ci_hi=r_[2],
                                            sd_repeats=r_[3], n_P=r_[4], n_rest=r_[5]))
            if not a.no_cv:
                r_ = block_cv_auroc(X, y, pos, list(range(len(cols))), a.cv_repeats, a.boot, rng, a.seed)
                out["block_cv"].append(dict(state=st, set="all nine blocks", auroc=r_[0], ci_lo=r_[1], ci_hi=r_[2],
                                            sd_repeats=r_[3], n_P=r_[4], n_rest=r_[5]))

        if "L3" in layers or "L4" in layers:
            dom_b = dominant(Zs[:, :len(C.BLOCKS)], C.BLOCKS)
            dom_f = dominant(Zs[:, len(C.BLOCKS):], fam_names)
            VS = M[["variant", "pos", "wt", "mut", "klass"]].copy()
            VS.insert(0, "state", st)
            for k, nm in enumerate(names):
                VS["z_%s" % nm] = Zs[:, k]
            VS["dominant_block"], VS["dominant_family"] = dom_b, dom_f
            out["variant_scores"].append(VS)
        if "L3" in layers:
            Rz, Fz = C.midranks(Zs)
            zo = C.rank_biserial(Rz, Fz, y[None, :])[0]
            zp = C.perm_p_two_sided(zo, C.rank_biserial(Rz, Fz, Lp))
            for k, nm in enumerate(names):
                out["score_tests"].append(dict(state=st, set=nm, kind="block" if nm in C.BLOCKS else "family",
                                               r=zo[k], p=zp[k]))
            for level, lab in (("block", dom_b), ("family", dom_f)):
                for nm in (C.BLOCKS if level == "block" else fam_names) + ["none"]:
                    g = lab == nm
                    aa, bb = int((g & (y == 1)).sum()), int((g & (y == 0)).sum())
                    cc, dd = int((~g & (y == 1)).sum()), int((~g & (y == 0)).sum())
                    orv, lo, hi = C.or_ci(aa, bb, cc, dd)
                    pp = C.count_perm_p((Lp[:, g] == 1).sum(1), aa) if g.sum() else np.nan
                    out["dominant_enrich"].append(dict(state=st, level=level, label=nm, n=int(g.sum()), n_P=aa,
                                                       OR=orv, ci_lo=lo, ci_hi=hi,
                                                       p_fisher=C.fisher_p(aa, bb, cc, dd) if g.sum() else np.nan,
                                                       p_perm=pp))
        if "L4" in layers:
            group_layer(st, M, y, pos, Zs, Lp, names, a, rng, out)
    if "L5" in layers:
        delta_layer(data, ref, names, a, rng, out)


def group_layer(st, M, y, pos, Zs, Lp, names, a, rng, out):
    rsa_strata = C.residue_strata(pos, M["rsa_wt"].to_numpy())
    res_index, S, N = residue_sums(pos, {nm: Zs[:, k] for k, nm in enumerate(names)})
    res_str = pd.Series(rsa_strata, index=pos).groupby(level=0).first().reindex(res_index).to_numpy()
    for (gset, gname), mask in C.groups_for(M, st).items():
        ing = np.isin(res_index, np.unique(pos[mask]))
        nvar, nres = int(mask.sum()), int(ing.sum())
        aa, bb = int((mask & (y == 1)).sum()), int((mask & (y == 0)).sum())
        cc, dd = int((~mask & (y == 1)).sum()), int((~mask & (y == 0)).sum())
        testable = nres >= 3 and nvar >= 5 and nres < len(res_index)
        orv, lo, hi = C.or_ci(aa, bb, cc, dd)
        if testable:
            pp = C.count_perm_p((Lp[:, mask] == 1).sum(1), aa)
            tabs = []
            for s in np.unique(rsa_strata):
                m_s = rsa_strata == s
                tabs.append((int((mask & m_s & (y == 1)).sum()), int((mask & m_s & (y == 0)).sum()),
                             int((~mask & m_s & (y == 1)).sum()), int((~mask & m_s & (y == 0)).sum())))
            cor, cp = C.cmh(tabs)
            md = C.min_detectable_or(nvar, cc + dd, cc / max(cc + dd, 1), rng)
        else:
            pp = cor = cp = md = np.nan
        out["group_P"].append(dict(state=st, group_set=gset, group=gname, n_var=nvar, n_res=nres, n_P=aa,
                                   frac_P=aa / nvar if nvar else np.nan, frac_P_rest=cc / max(cc + dd, 1),
                                   OR=orv, ci_lo=lo, ci_hi=hi,
                                   p_fisher=C.fisher_p(aa, bb, cc, dd) if testable else np.nan, p_perm=pp,
                                   cmh_OR=cor, p_cmh=cp, mdOR80=md, testable=testable))
        with np.errstate(invalid="ignore", divide="ignore"):
            gmean = S[ing].sum(0) / N[ing].sum(0)
            rmean = S[~ing].sum(0) / N[~ing].sum(0)
        if testable:
            eff, p, pb = shift_stats(S, N, ing, a.gperm, rng, res_str)
            lo, hi = boot_mean_ci(S, N, ing, a.boot, rng)
        else:
            eff, p, pb, lo, hi = gmean - rmean, *(np.full(len(names), np.nan) for _ in range(4))
        rows = [("vs_rest", eff, p, pb, lo, hi)]
        if st == "delta" and testable:
            e0, p0 = signflip(S, N, ing, a.gperm, rng)
            rows.append(("vs_zero", e0, p0, np.full(len(names), np.nan), lo, hi))
        for comp, e_, p_, pb_, lo_, hi_ in rows:
            for k, nm in enumerate(names):
                out["group_shift"].append(dict(state=st, group_set=gset, group=gname, comparison=comp, set=nm,
                                               n_var=nvar, n_res=nres, n_P=aa, mean=gmean[k], rest_mean=rmean[k],
                                               effect=e_[k], ci_lo=lo_[k], ci_hi=hi_[k], p=p_[k], p_burial=pb_[k],
                                               testable=testable))
        Rz, Fz = C.midranks(Zs[mask])
        if aa >= 5 and bb >= 5:
            Lg = C.cluster_perm_labels(pos[mask], y[mask], a.perm, rng)
            ro = C.rank_biserial(Rz, Fz, y[mask][None, :])[0]
            pr = C.perm_p_two_sided(ro, C.rank_biserial(Rz, Fz, Lg))
            for k, nm in enumerate(names):
                out["group_Pcontrast"].append(dict(state=st, group_set=gset, group=gname, contrast="P vs rest in group",
                                                   set=nm, n1=aa, n0=bb, effect=ro[k], p=pr[k]))
        if aa >= 5 and cc >= 5:
            Pm = y == 1
            zP, posP, gP = Zs[Pm], pos[Pm], mask[Pm].astype(int)
            RzP, FzP = C.midranks(zP)
            Lg = C.cluster_perm_labels(posP, gP, a.perm, rng)
            ro = C.rank_biserial(RzP, FzP, gP[None, :])[0]
            pr = C.perm_p_two_sided(ro, C.rank_biserial(RzP, FzP, Lg))
            for k, nm in enumerate(names):
                out["group_Pcontrast"].append(dict(state=st, group_set=gset, group=gname,
                                                   contrast="P in group vs P outside", set=nm, n1=aa, n0=cc,
                                                   effect=ro[k], p=pr[k]))


def delta_layer(data, ref, names, a, rng, out):
    A, N_ = data["ATP"], data["APO"]
    ia = pd.Series(np.arange(len(A["M"])), index=A["M"]["variant"])
    ib = pd.Series(np.arange(len(N_["M"])), index=N_["M"]["variant"])
    common = ia.index.intersection(ib.index)
    xa, xb = ia[common].to_numpy(), ib[common].to_numpy()
    M = A["M"].iloc[xa].reset_index(drop=True)
    y, pos = A["y"][xa], A["pos"][xa]
    dX = A["X"][xa] - N_["X"][xb]
    dZ = A["Zs"][xa] - N_["Zs"][xb]
    cols, cb = ref["cols"], ref["col_block"]
    seq = [j for j, b in enumerate(cb) if b in C.SEQ_ONLY]
    out["delta_checks"].append(dict(check="paired variants", value=len(y)))
    out["delta_checks"].append(dict(check="paired P", value=int(y.sum())))
    out["delta_checks"].append(dict(check="max |delta| over sequence-only columns (Smat, Shot, SSP)",
                                    value=float(np.nanmax(np.abs(dX[:, seq])))))
    for nm in C.SEQ_ONLY:
        k = names.index(nm)
        out["delta_checks"].append(dict(check="max |delta z| %s" % nm, value=float(np.nanmax(np.abs(dZ[:, k])))))
    jd, jc = cols.index("F_ddg_median"), cols.index("F_van_der_waals_clashes_median")
    ok = np.isfinite(dX[:, jd]) & np.isfinite(dX[:, jc])
    out["delta_checks"].append(dict(check="Spearman rho(delta FoldX ddG, delta FoldX vdW clash)",
                                    value=float(spearmanr(dX[ok, jd], dX[ok, jc])[0])))
    okz = np.isfinite(dZ[:, names.index("F")]) & np.isfinite(dX[:, jc])
    out["delta_checks"].append(dict(check="Spearman rho(delta z_F, delta FoldX vdW clash)",
                                    value=float(spearmanr(dZ[okz, names.index("F")], dX[okz, jc])[0])))
    Lp = C.cluster_perm_labels(pos, y, a.perm, rng)
    R, F = C.midranks(dX)
    ro = C.rank_biserial(R, F, y[None, :])[0]
    p = C.perm_p_two_sided(ro, C.rank_biserial(R, F, Lp))
    Fm = np.isfinite(dX)
    for j, c in enumerate(cols):
        const = np.nanmax(np.abs(dX[:, j])) == 0 if Fm[:, j].any() else True
        out["delta_feature_tests"].append(dict(state="delta", column=c, block=cb[j],
                                               n_P=int((Fm[:, j] & (y == 1)).sum()),
                                               n_rest=int((Fm[:, j] & (y == 0)).sum()),
                                               median_P=np.nanmedian(dX[y == 1, j]),
                                               median_rest=np.nanmedian(dX[y == 0, j]),
                                               r=np.nan if const else ro[j], p=np.nan if const else p[j],
                                               r_train=ref["r_train"][j], agree_train=np.nan))
    Rz, Fz = C.midranks(dZ)
    zo = C.rank_biserial(Rz, Fz, y[None, :])[0]
    zp = C.perm_p_two_sided(zo, C.rank_biserial(Rz, Fz, Lp))
    for k, nm in enumerate(names):
        const = nm in C.SEQ_ONLY or (nm in C.FAMILIES and all(b in C.SEQ_ONLY for b in C.FAMILIES[nm]))
        out["score_tests"].append(dict(state="delta", set=nm, kind="block" if nm in C.BLOCKS else "family",
                                       r=np.nan if const else zo[k], p=np.nan if const else zp[k]))
    VS = M[["variant", "pos", "wt", "mut", "klass"]].copy()
    VS.insert(0, "state", "delta")
    for k, nm in enumerate(names):
        VS["z_%s" % nm] = dZ[:, k]
    out["variant_scores"].append(VS)
    M = M.copy()
    M["rsa_wt"] = A["M"]["rsa_wt"].to_numpy()[xa]
    group_layer("delta", M, y, pos, dZ, Lp, names, a, rng, out)


# ---------------------------------------------------------------------------------------------- adjust + write
def finish(out, tag):
    T = {k: (pd.concat(v, ignore_index=True) if v and isinstance(v[0], pd.DataFrame) else pd.DataFrame(v))
         for k, v in out.items()}
    if len(T["feature_tests"]):
        T["feature_tests"]["q_bh"] = T["feature_tests"].groupby("state")["p"].transform(lambda s: C.bh(s.to_numpy()))
    if len(T["delta_feature_tests"]):
        T["delta_feature_tests"]["q_bh"] = C.bh(T["delta_feature_tests"]["p"].to_numpy())
    if len(T["block_tests"]):
        for s in ("U", "D", "K"):
            T["block_tests"]["holm_" + s] = np.nan
            for kind, idx in T["block_tests"].groupby("kind").groups.items():
                T["block_tests"].loc[idx, "holm_" + s] = C.holm(T["block_tests"].loc[idx, "p_" + s].to_numpy())
    if len(T["score_tests"]):
        st = T["score_tests"]
        st["holm"] = np.nan
        for part in (st[st["state"] != "delta"], st[st["state"] == "delta"]):
            for kind, idx in part.groupby("kind").groups.items():
                st.loc[idx, "holm"] = C.holm(st.loc[idx, "p"].to_numpy())
    if len(T["dominant_enrich"]):
        T["dominant_enrich"]["holm"] = T["dominant_enrich"].groupby(["state", "level"])["p_perm"].transform(
            lambda s: C.holm(s.to_numpy()))
    if len(T["group_P"]):
        T["group_P"]["holm_perm"] = T["group_P"].groupby(["state", "group_set"])["p_perm"].transform(
            lambda s: C.holm(s.to_numpy()))
    if len(T["group_shift"]):
        g = T["group_shift"]
        g["kind"] = np.where(g["set"].isin(C.BLOCKS), "block", "family")
        for col, hc in (("p", "holm"), ("p_burial", "holm_burial")):
            g[hc] = g.groupby(["state", "group_set", "kind", "comparison"])[col].transform(lambda s: C.holm(s.to_numpy()))
    if len(T["group_Pcontrast"]):
        g = T["group_Pcontrast"]
        g["kind"] = np.where(g["set"].isin(C.BLOCKS), "block", "family")
        g["holm"] = g.groupby(["state", "contrast", "kind"])["p"].transform(lambda s: C.holm(s.to_numpy()))
    for k, df in T.items():
        if len(df):
            df.to_csv(C.out_path("%s_%s.tsv" % (tag, k)), sep="\t", index=False, float_format="%.5g")
    return T


def run(a):
    ref = C.load_reference()
    out = {k: [] for k in KEYS}
    for layers in a.passes.split(";"):
        run_pass(a, set(layers.split(",")), ref, out)
    return finish(out, a.tag)


def parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--perm", type=int, default=10000)
    ap.add_argument("--gperm", type=int, default=10000)
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--cv-repeats", type=int, default=20)
    ap.add_argument("--rest", choices=["vus_ccp", "vus"], default="vus_ccp")
    ap.add_argument("--drop-motif", default="")
    ap.add_argument("--passes", default="L1,L2;L3,L4,L5")
    ap.add_argument("--no-cv", action="store_true")
    ap.add_argument("--tag", default="main")
    ap.add_argument("--seed", type=int, default=C.SEED)
    return ap


def main(argv=None):
    a = parser().parse_args(argv)
    T = run(a)
    if len(T["block_tests"]):
        print(T["block_tests"].to_string(index=False, float_format=lambda v: "%.3g" % v))
    print("[done] results/%s_*.tsv" % a.tag)
    return 0


if __name__ == "__main__":
    sys.exit(main())
