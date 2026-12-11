#!/usr/bin/env python
"""a1_reference -- summarize the reference set: descriptor direction, reference distributions and the benign scale.

Acronyms: pathogenic or likely pathogenic (P); benign or likely benign (B); standard deviation (SD); Protein Data Bank
(PDB); BRG1/BRM-associated factor (BAF).

WHAT IT COMPUTES (Methods 5.4, 5.5, 5.9)
  Input: data/reference_descriptors.tsv.gz, 60,149 ClinVar missense variants in other human proteins (41,076 P,
  19,073 B), each with the same 235 descriptors as the SMARCA4 variants. No model is fitted. Per descriptor j:
    r_train_j   rank-biserial correlation of reference P against reference B (Eqs. 1-2; > 0: higher in P). It is the
                pathogenic direction and the weight of j in the block and family scores.
    sorted_j    the sorted finite reference values, used to turn a SMARCA4 value into a percentile (Eq. 10).
  Per block and family S: mean and SD over the reference B rows of the raw score (Eq. 11), so that a SMARCA4 family
  score Z (Eq. 12) of 0 is a typical benign reference variant and 1 is one benign SD toward the pathogenic side.

OUTPUT (results/)
  reference.npz                     cols, col_block, r_train, sorted_<j>, score_names, score_mu, score_sd, n_rows, n_P,
                                    n_B
  reference_descriptor_summary.tsv  column, block, r_train, median_P, median_B, n_finite

ARGUMENTS
  --data PATH   reference table (default data/reference_descriptors.tsv.gz)

LIMITATIONS
  * data/reference_descriptors.tsv.gz is not in the repository (size); it is available from the authors on request.
    The script stops if the file is missing. Every later step needs results/reference.npz written here.
  * The reference rows were already filtered upstream: complete structure, Potts and window-propensity descriptors,
    and every Foldseek structural cluster holding a Pfam domain of a BAF subunit removed (397 variants in 38 domains,
    listed in data/reference_removed_domains.tsv). The 235 columns are those left after removing zero-variance and
    duplicated (|r| > 0.999) columns in the reference set.
  * Reference descriptors come from AlphaFold domain segments; SMARCA4 descriptors from the two completed cryo-EM-based
    models. A systematic offset between predicted and experimental structures shifts SMARCA4 percentiles.
  * r_train is univariate: correlated descriptors of one block each carry their own weight.
  * Needs about 2 GB of memory and 1-2 minutes.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import argparse
import os
import sys

sys.dont_write_bytecode = True
import numpy as np                                                          # noqa: E402
import pandas as pd                                                         # noqa: E402

import common as C                                                          # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=os.path.join(C.DATA, "reference_descriptors.tsv.gz"))
    a = ap.parse_args(argv)
    if not os.path.exists(a.data):
        sys.exit("[stop] %s not found. The reference descriptor table (60,149 variants) is not in the repository; "
                 "it is available from the authors on request. Copy it to data/ or give --data PATH." % a.data)
    H = pd.read_csv(a.data, sep="\t")
    dic = pd.read_csv(os.path.join(C.DATA, "descriptor_dictionary.tsv"), sep="\t")
    cols, col_block = dic.column.tolist(), dic.block.tolist()
    assert [c for c in H.columns if c not in ("domain", "pos", "wt", "mut", "label")] == cols
    y = H["label"].astype(int).to_numpy()
    print("[reference] %d rows, P %d, B %d" % (len(H), (y == 1).sum(), (y == 0).sum()), flush=True)
    X = H[cols].to_numpy(float)
    R, F = C.midranks(X)
    r_train = C.rank_biserial(R, F, y[None, :])[0]
    srt = [np.sort(X[np.isfinite(X[:, j]), j]) for j in range(len(cols))]
    ref = dict(cols=cols, col_block=col_block, r_train=r_train, sorted=srt)
    ref["blocks"] = {b: [c for c, cb in zip(cols, col_block) if cb == b] for b in C.BLOCKS}
    sets = C.score_sets(ref)
    S = C.raw_block_scores(C.percentile_z(X, srt), r_train, sets)
    mu, sd = np.nanmean(S[y == 0], 0), np.nanstd(S[y == 0], 0)
    np.savez_compressed(C.out_path("reference.npz"), cols=np.array(cols, object),
                        col_block=np.array(col_block, object), r_train=r_train,
                        score_names=np.array(list(sets), object), score_mu=mu, score_sd=sd, n_rows=len(H),
                        n_P=int((y == 1).sum()), n_B=int((y == 0).sum()),
                        **{"sorted_%d" % i: v for i, v in enumerate(srt)})
    T = pd.DataFrame(dict(column=cols, block=col_block, r_train=r_train, median_P=np.nanmedian(X[y == 1], 0),
                          median_B=np.nanmedian(X[y == 0], 0), n_finite=np.isfinite(X).sum(0)))
    T.to_csv(C.out_path("reference_descriptor_summary.tsv"), sep="\t", index=False, float_format="%.5g")
    for nm, m_, s_ in zip(sets, mu, sd):
        print("[score] %-16s benign mean %+.4f SD %.4f" % (nm, m_, s_))
    print("[done] results/reference.npz")
    return 0


if __name__ == "__main__":
    sys.exit(main())
