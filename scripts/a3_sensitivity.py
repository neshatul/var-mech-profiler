#!/usr/bin/env python
"""a3_sensitivity -- sensitivity runs of the enrichment analysis and one collated table of the headline statistics.

Acronyms: pathogenic or likely pathogenic (P); variant of uncertain significance (VUS); conflicting classifications of
pathogenicity (CCP); superfamily 2 (SF2); odds ratio (OR).

WHAT IT RUNS (Methods 5.13; calls a2_enrichment.run with other settings)
  vusref     comparison group = the 431 VUS only (39 CCP removed); layers L2-L5 in one pass, no AUROC.
  lomo_<m>   leave-one-motif-out: the variants of SF2 motif m removed; group layer L4 only; m in Q, I, Ia, II, III,
             IV, V, VI.
  Both use 5,000 permutations and 1,000 bootstrap resamples. A sensitivity run asks whether a result keeps its
  significance when one choice changes, not what its exact p value is. With 5,000 permutations the Monte-Carlo SD of
  a p value near 0.05 is sqrt(0.05 x 0.95 / 5000) = 0.003, small next to the margins being judged. The published
  sensitivity numbers use these settings, so the script keeps them.
  collate    gathers block D, family r, dominant-family OR, group OR and key group shifts of main, vusref and lomo_*
             into results/sensitivity.tsv.

OUTPUT (results/)
  vusref_*.tsv, lomo_<m>_*.tsv   as described in a2_enrichment.py --help
  sensitivity.tsv                run, table, state, item, value, q (Holm p_adj, or permutation p for group ORs)

ARGUMENTS
  --runs LIST   comma list of vusref, lomo (default vusref,lomo)
  --no-collate  skip the collated table
  --perm INT    permutations (default 5000)

LIMITATIONS
  * Needs results/main_*.tsv (a2_enrichment.py) for the collated table.
  * Runtime about 3 minutes.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import argparse
import os
import sys

sys.dont_write_bytecode = True
import pandas as pd                                                         # noqa: E402

import common as C                                                          # noqa: E402
import a2_enrichment as A2                                                  # noqa: E402

KEY_SHIFTS = [("ATP", "nucleotide pocket", "Coevolution"), ("APO", "nucleotide pocket", "Coevolution"),
              ("ATP", "lobe1-lobe2 interface", "Stability"), ("APO", "lobe1-lobe2 interface", "Stability"),
              ("delta", "nucleotide pocket", "Packing"), ("delta", "lobe1-lobe2 interface, 7VDV only", "Packing")]


def settings(tag, perm, **kw):
    a = A2.parser().parse_args([])
    a.perm = a.gperm = perm
    a.boot, a.no_cv, a.tag = 1000, True, tag
    for k, v in kw.items():
        setattr(a, k, v)
    return a


def collate():
    rows = []
    tags = ["main", "vusref"] + ["lomo_%s" % m for m in C.MOTIFS]
    for t in tags:
        f = lambda k: C.out_path("%s_%s.tsv" % (t, k))                     # noqa: E731
        if os.path.exists(f("block_tests")):
            for _, r in pd.read_csv(f("block_tests"), sep="\t").iterrows():
                rows.append(dict(run=t, table="block directed D", state=r.state, item=r.set, value=r.D, q=r.holm_D))
        if os.path.exists(f("score_tests")):
            S = pd.read_csv(f("score_tests"), sep="\t")
            for _, r in S[S.kind == "family"].iterrows():
                rows.append(dict(run=t, table="family score P vs rest r", state=r.state, item=r.set, value=r.r,
                                 q=r.holm))
        if os.path.exists(f("dominant_enrich")):
            D = pd.read_csv(f("dominant_enrich"), sep="\t")
            for _, r in D[D.level == "family"].iterrows():
                rows.append(dict(run=t, table="dominant family OR", state=r.state, item=r.label, value=r.OR, q=r.holm))
        if os.path.exists(f("group_P")):
            G = pd.read_csv(f("group_P"), sep="\t")
            for _, r in G[G.group_set.isin(["surface", "motif"]) & G.testable].iterrows():
                rows.append(dict(run=t, table="group P enrichment OR", state=r.state, item=r.group, value=r.OR,
                                 q=r.p_perm))
        if os.path.exists(f("group_shift")):
            H = pd.read_csv(f("group_shift"), sep="\t")
            for st, g, s in KEY_SHIFTS + [(x, "any SF2 motif", fam) for x in ("ATP", "APO") for fam in C.FAMILIES]:
                h = H[(H.state == st) & (H.group == g) & (H.set == s) & (H.comparison == "vs_rest")]
                if len(h):
                    rows.append(dict(run=t, table="group shift (burial-matched)", state=st, item="%s | %s" % (g, s),
                                     value=float(h.effect.iloc[0]), q=float(h.holm_burial.iloc[0])))
    T = pd.DataFrame(rows)
    T.to_csv(C.out_path("sensitivity.tsv"), sep="\t", index=False, float_format="%.4g")
    print("[collate] %d rows from %d runs" % (len(T), T.run.nunique()))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", default="vusref,lomo")
    ap.add_argument("--no-collate", action="store_true")
    ap.add_argument("--perm", type=int, default=5000)
    a = ap.parse_args(argv)
    for t in [x for x in a.runs.split(",") if x]:
        if t == "vusref":
            print("[run] vusref", flush=True)
            A2.run(settings("vusref", a.perm, rest="vus", passes="L2,L3,L4,L5"))
        elif t == "lomo":
            for m in C.MOTIFS:
                print("[run] lomo_%s" % m, flush=True)
                A2.run(settings("lomo_%s" % m, a.perm, drop_motif=m, passes="L4"))
        else:
            raise SystemExit("unknown run %s" % t)
    if not a.no_collate:
        collate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
