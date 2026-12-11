"""common -- data loaders and statistics shared by the analysis scripts of this package (import only).

Acronyms: SWI/SNF-related matrix-associated actin-dependent regulator of chromatin A4 (SMARCA4); pathogenic or likely
pathogenic (P); variant of uncertain significance (VUS); conflicting classifications of pathogenicity (CCP); relative
solvent accessibility (RSA); superfamily 2 (SF2); odds ratio (OR); confidence interval (CI); Cochran-Mantel-Haenszel
(CMH); Benjamini-Hochberg (BH); area under the receiver operating characteristic curve (AUROC).
States: 7VDV = adenosine triphosphate (ATP)-bound model; 9A0K = apo model; delta = 7VDV value minus 9A0K value.

Block keys (data column prefixes) and the codes used in the paper:
  T  3Di structure topology       (T_)      Smat substitution matrix B  (S_)     Shot substitution identity S (S_hot_)
  R  burial                       (R_)      H    contact chemistry      (H_)     F    stability             (F_)
  P  Potts coevolution            (P_)      SSP  window propensity 2°   (SSP_)   MDFS site proximity M      (MDFS_)
Families: Coevolution = P; Stability = F; Packing = R + H; Substitution = Smat + Shot; Local structure = T + SSP;
Site proximity = MDFS.

Every function here is a plain implementation of an equation in the Methods (sections 5.5-5.12). Nothing is fitted
to SMARCA4 labels except the block-only logistic regression used for the AUROC effect size.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import os

import numpy as np
import pandas as pd
from scipy.special import ndtri
from scipy.stats import chi2, fisher_exact

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
RES = os.path.join(ROOT, "results")
SEED = 20261112

BLOCKS = ["T", "Smat", "Shot", "R", "H", "F", "P", "SSP", "MDFS"]
CODE = {"T": "T", "Smat": "B", "Shot": "S", "R": "R", "H": "H", "F": "F", "P": "P", "SSP": "2°", "MDFS": "M"}
FAMILIES = {"Coevolution": ["P"], "Stability": ["F"], "Packing": ["R", "H"], "Substitution": ["Smat", "Shot"],
            "Local structure": ["T", "SSP"], "Site proximity": ["MDFS"]}
SEQ_ONLY = ["Smat", "Shot", "SSP"]              # computed from sequence alone: identical in both states
STATES = {"ATP": "7VDV", "APO": "9A0K"}         # analysis key -> structure
MOTIFS = ["Q", "I", "Ia", "II", "III", "IV", "V", "VI"]
REGIONS = ["Nflank", "Lobe1", "Linker", "Lobe2", "Cext", "SnAC"]


def out_path(name):
    os.makedirs(RES, exist_ok=True)
    return os.path.join(RES, name)


# ---------------------------------------------------------------------------------------------- reference
def load_reference(path=None):
    """Reference summary written by 01_reference.py: descriptor columns, block of each column, sorted finite reference
    values per column, reference rank-biserial r_train (pathogenic vs benign), benign mean and SD of every block and
    family score."""
    z = np.load(path or os.path.join(RES, "reference.npz"), allow_pickle=True)
    ref = dict(cols=list(z["cols"]), col_block=list(z["col_block"]), r_train=z["r_train"],
               sorted=[z["sorted_%d" % i] for i in range(len(z["cols"]))],
               score_names=list(z["score_names"]), score_mu=z["score_mu"], score_sd=z["score_sd"])
    ref["blocks"] = {b: [c for c, cb in zip(ref["cols"], ref["col_block"]) if cb == b] for b in BLOCKS}
    return ref


def percentile_z(X, sorted_vals):
    """Eq. (10): probit of the mid-percentile of each value in the reference distribution of its column (ties split
    in half), clipped to [0.5/n, 1 - 0.5/n]. X: n x p; sorted_vals: p sorted finite arrays. NaN stays NaN."""
    Z = np.full(X.shape, np.nan)
    for j, v in enumerate(sorted_vals):
        x = X[:, j]
        ok = np.isfinite(x)
        n = len(v)
        u = (np.searchsorted(v, x[ok], "left") + np.searchsorted(v, x[ok], "right")) / (2.0 * n)
        Z[ok, j] = ndtri(np.clip(u, 0.5 / n, 1 - 0.5 / n))
    return Z


def score_sets(ref):
    """name -> column indices for the nine blocks and the six families."""
    ix = {c: i for i, c in enumerate(ref["cols"])}
    S = {b: [ix[c] for c in ref["blocks"][b]] for b in BLOCKS}
    for f, bl in FAMILIES.items():
        S[f] = [i for b in bl for i in S[b]]
    return S


def raw_block_scores(Z, weights, sets):
    """Eq. (11): weighted mean of signed probits, sum_j w_j z_j / sum_j |w_j| over the finite descriptors of a set."""
    out = np.full((Z.shape[0], len(sets)), np.nan)
    for k, (name, idx) in enumerate(sets.items()):
        Zs = Z[:, idx]
        w = np.broadcast_to(np.asarray(weights)[idx], Zs.shape)
        ok = np.isfinite(Zs) & np.isfinite(w)
        num = np.where(ok, w * Zs, 0.0).sum(1)
        den = np.where(ok, np.abs(w), 0.0).sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[:, k] = np.where(den > 0, num / den, np.nan)
    return out


def family_z(X, ref, sets):
    """Eq. (12): block and family scores in SD of the reference benign variants (0 = typical benign variant)."""
    S = raw_block_scores(percentile_z(X, ref["sorted"]), ref["r_train"], sets)
    return (S - ref["score_mu"][None, :]) / ref["score_sd"][None, :]


# ---------------------------------------------------------------------------------------------- SMARCA4 data
def load_state(state, ref):
    """Rows of one state in analysis order: (meta DataFrame, n x p descriptor matrix in reference column order).
    meta holds variant, pos, wt, mut, klass (P / VUS / CCP), the residue annotation and rsa_wt."""
    tag = STATES[state]
    D = pd.read_csv(os.path.join(DATA, "descriptors_%s.tsv" % tag), sep="\t")
    V = pd.read_csv(os.path.join(DATA, "variants.tsv"), sep="\t")
    M = D[["variant"]].merge(V, on="variant", how="left", validate="1:1").rename(columns={"clinvar_class": "klass"})
    assert M["klass"].notna().all(), "variant without ClinVar class"
    RA = pd.read_csv(os.path.join(DATA, "residue_annotation.tsv"), sep="\t")
    M = M.merge(RA, on="pos", how="left", suffixes=("", "_res"), validate="m:1")
    assert (M["wt"] == M["wt_res"]).all(), "wild-type residue differs from the residue annotation"
    M = M.drop(columns="wt_res")
    X = D[ref["cols"]].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    M["rsa_wt"] = pd.to_numeric(D["R_rsa_wt"], errors="coerce").to_numpy()
    return M.reset_index(drop=True), X


def groups_for(M, state):
    """(group set, group) -> boolean mask over the rows of M. state: 'ATP', 'APO' or 'delta' (paired rows)."""
    g = {("motif", "any SF2 motif"): M["motif"].fillna("") != ""}
    for m in MOTIFS:
        g[("motif", m)] = M["motif"] == m
    for r in REGIONS:
        g[("region", r)] = M["region"] == r
    g[("surface", "nucleotide pocket")] = M["nuc_pocket"].astype(bool)
    surf = (("dna_if", "DNA interface"), ("histone_if", "histone interface"),
            ("interlobe_if", "lobe1-lobe2 interface"), ("surf_none", "no listed surface"))
    if state in STATES:
        for col, nm in surf:
            g[("surface", nm)] = M["%s_%s" % (col, STATES[state])].astype(bool)
    else:
        for col, nm in (surf[0], surf[2], surf[1]):         # order fixes the random-number stream; keep it
            A_, N_ = M["%s_7VDV" % col].astype(bool), M["%s_9A0K" % col].astype(bool)
            g[("surface", "%s, both states" % nm)] = A_ & N_
            g[("surface", "%s, 7VDV only" % nm)] = A_ & ~N_
            g[("surface", "%s, 9A0K only" % nm)] = N_ & ~A_
    return {k: v.to_numpy(bool) for k, v in g.items()}


# ---------------------------------------------------------------------------------------------- statistics
def bh(p):
    """Benjamini-Hochberg adjusted p values (NaN ignored)."""
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    o = np.argsort(pv)
    m = len(pv)
    r = pv[o] * m / np.arange(1, m + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    qq = np.empty(m)
    qq[o] = np.minimum(r, 1.0)
    q[ok] = qq
    return q


def holm(p):
    """Holm step-down adjusted p values (NaN ignored)."""
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return q
    idx = np.where(ok)[0][np.argsort(p[ok])]
    m, run = len(idx), 0.0
    for k, i in enumerate(idx):
        run = max(run, (m - k) * p[i])
        q[i] = min(1.0, run)
    return q


def midranks(X):
    """Column-wise midranks among finite values; returns ranks (NaN -> 0) and the finite mask as 0/1."""
    R = np.zeros(X.shape)
    F = np.isfinite(X)
    for j in range(X.shape[1]):
        ok = F[:, j]
        if ok.any():
            R[ok, j] = pd.Series(X[ok, j]).rank(method="average").to_numpy()
    return R, F.astype(float)


def rank_biserial(R, F, L):
    """Eqs. (1)-(2): r = 2 A - 1, A = P(case value > control value), ties one half, over finite values.
    L: k x n 0/1 labels (1 = case). Returns k x p."""
    L = np.atleast_2d(L).astype(float)
    n1 = L @ F
    n0 = F.sum(0)[None, :] - n1
    s1 = L @ R
    with np.errstate(invalid="ignore", divide="ignore"):
        auc = (s1 - n1 * (n1 + 1) / 2.0) / (n1 * n0)
    return 2 * auc - 1


def cluster_perm_labels(pos, y, nperm, rng):
    """Section 5.6: residues stratified by their number of variants; label vectors permuted among the residues of one
    stratum and shuffled within each residue. Keeps the case count and how cases co-occur at one residue.
    Returns nperm x n 0/1 labels."""
    pos = np.asarray(pos)
    y = np.asarray(y).astype(np.int8)
    res, inv = np.unique(pos, return_inverse=True)
    members = [np.where(inv == r)[0] for r in range(len(res))]
    size = np.array([len(m) for m in members])
    out = np.zeros((nperm, len(y)), np.int8)
    for k in np.unique(size):
        rs = np.where(size == k)[0]
        M = np.stack([members[r] for r in rs])
        Y = y[M]
        for i in range(nperm):
            perm = rng.permutation(len(rs))
            Yp = Y[perm]
            if k > 1:
                Yp = np.take_along_axis(Yp, rng.random(Yp.shape).argsort(1), 1)
            out[i, M.ravel()] = Yp.ravel()
    return out


def perm_p_two_sided(obs, null):
    """Eq. (3): p = (1 + #{|null| >= |obs|}) / (B + 1), per column, NaN-aware."""
    obs = np.asarray(obs, float)
    ge = (np.abs(null) >= np.abs(obs)[None, :] - 1e-12) & np.isfinite(null)
    n = np.isfinite(null).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = (1 + ge.sum(0)) / (n + 1)
    p[~np.isfinite(obs)] = np.nan
    return p


def perm_p_upper(obs, null):
    """One-sided (upper) permutation p, used for the undirected size U and the competitive K."""
    obs = np.asarray(obs, float)
    ge = (null >= obs[None, :] - 1e-12) & np.isfinite(null)
    n = np.isfinite(null).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = (1 + ge.sum(0)) / (n + 1)
    p[~np.isfinite(obs)] = np.nan
    return p


def count_perm_p(null_counts, obs):
    """Fisher-type two-sided permutation p for a count: summed permutation probability of every count no more
    probable than the observed one (observed count included once)."""
    vals, freq = np.unique(np.append(null_counts, obs), return_counts=True)
    f = dict(zip(vals, freq / freq.sum()))
    return float(sum(v for k, v in f.items() if v <= f[obs] * (1 + 1e-9)))


def residue_strata(pos, rsa, nbin=3):
    """Per variant: RSA tertile of its residue (tertiles computed over residues, wild-type RSA)."""
    d = pd.DataFrame(dict(pos=pos, rsa=rsa)).groupby("pos")["rsa"].first()
    q = np.nanquantile(d.to_numpy(), np.linspace(0, 1, nbin + 1)[1:-1])
    lab = pd.Series(np.digitize(d.to_numpy(), q), index=d.index)
    return lab.reindex(pos).to_numpy()


def or_ci(a, b, c, d):
    """Eq. (13): odds ratio and Woolf 95 % CI; 0.5 added to every cell when any cell is 0."""
    if min(a, b, c, d) == 0:
        a, b, c, d = a + .5, b + .5, c + .5, d + .5
    lor = np.log(a * d / (b * c))
    se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return np.exp(lor), np.exp(lor - 1.96 * se), np.exp(lor + 1.96 * se)


def cmh(tables):
    """Eqs. (14)-(15): Mantel-Haenszel OR and continuity-corrected CMH p over strata tables (a, b, c, d)."""
    num = den = sa = ea = va = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n < 2 or (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0:
            continue
        num += a * d / n
        den += b * c / n
        sa += a
        ea += (a + b) * (a + c) / n
        va += (a + b) * (c + d) * (a + c) * (b + d) / (n * n * (n - 1))
    orm = num / den if den > 0 else np.nan
    if va <= 0:
        return orm, np.nan
    x2 = (abs(sa - ea) - 0.5) ** 2 / va
    return orm, float(chi2.sf(x2, 1))


_FCACHE = {}


def fisher_p(a, b, c, d):
    """Two-sided Fisher exact p of a 2 x 2 table (cached)."""
    k = (a, b, c, d)
    if k not in _FCACHE:
        _FCACHE[k] = fisher_exact([[a, b], [c, d]])[1]
    return _FCACHE[k]


def min_detectable_or(n1, n0, p0, rng, nsim=1000, power=0.8):
    """mdOR80: smallest OR on a log grid (1.25-200, 45 steps) that a two-sided Fisher test at alpha 0.05 detects in
    >= 80 % of 1,000 simulated binomial tables with the group's sizes."""
    if n1 < 3 or n0 < 3 or not (0 < p0 < 1):
        return np.nan
    for orv in np.exp(np.linspace(np.log(1.25), np.log(200), 45)):
        p1 = orv * p0 / (1 - p0 + orv * p0)
        a = rng.binomial(n1, p1, nsim)
        c = rng.binomial(n0, p0, nsim)
        hits = sum(fisher_p(int(ai), int(n1 - ai), int(ci), int(n0 - ci)) < 0.05 for ai, ci in zip(a, c))
        if hits / nsim >= power:
            return float(orv)
    return np.inf
