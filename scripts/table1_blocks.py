#!/usr/bin/env python
"""table1_blocks -- Table 1, descriptor blocks and mechanism families.

Acronyms: alpha carbon (CA); standard deviation (SD); three-dimensional (3D); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT MAKES
  One row per block: code, name, mechanism family, what the block holds (fixed text), number of descriptors (counted
  in data/descriptor_dictionary.tsv) and whether the block changes between states. The state column is checked against
  the data: a descriptor is state-dependent when any paired variant differs between descriptors_7VDV.tsv and
  descriptors_9A0K.tsv; n_state_dependent gives the count, n_varying the descriptors that vary at all. A block is
  "Yes" when every varying descriptor changes between states.

INPUT   data/descriptor_dictionary.tsv, data/descriptors_7VDV.tsv, data/descriptors_9A0K.tsv
OUTPUT  tables/table1_blocks.tsv: block_ID, block_name, family, description, n_descriptors, n_varying,
        state_dependent, n_state_dependent
ARGUMENTS  --help only
LIMITATIONS
  * The description column is fixed text; the counts are computed.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import os
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import numpy as np                                                          # noqa: E402
import pandas as pd                                                         # noqa: E402

import common as C                                                          # noqa: E402

DESC = {
    "T": "Foldseek 3Di descriptor of the wild-type site: seven angle cosines, distance to the nearest tertiary "
         "neighbor, two sequence-distance terms",
    "Smat": "BLOSUM62 score; wild-type, mutant and difference values of hydropathy, volume, charge, polarity and helix "
            "propensity; absolute volume and hydropathy change",
    "Shot": "One-hot wild-type and mutant amino acid",
    "R": "Relative solvent accessibility, solvent-accessible surface area, weighted contact number, heavy atoms within "
         "5, 8 and 10 Å, enclosed void at 6, 8 and 10 Å; wild type, mutant and difference",
    "H": "Hydrophobic and hydrophilic contact counts and their difference over four shells (own, 5, 8, 10 Å); "
         "wild type, mutant and difference",
    "F": "FoldX energy terms (mutant minus wild type), median and SD over five replicates",
    "P": "Statistical energy change: total, field and coupling terms, contact and long-range couplings, site z-score "
         "and rank, coupling density, alignment depth",
    "SSP": "Helix, strand and coil probability of the ±5-residue window for wild type and mutant; Chou–Fasman "
           "window and center propensities; truncation flag",
    "MDFS": "Distance to the nearest UniProt catalytic, ligand, modification and disulfide site: 3D Cα distance, "
            "sequence distance, log forms, site counts, presence flags"}
NAME = {b: S.BLOCK_TEXT[b].split(", ", 1)[1] for b in C.BLOCKS}
PARTIAL = {"P": "Contact terms only", "MDFS": "3D terms only"}
FAM = {b: f for f, bl in C.FAMILIES.items() for b in bl}
Dd = pd.read_csv(os.path.join(C.DATA, "descriptor_dictionary.tsv"), sep="\t")
A = pd.read_csv(os.path.join(C.DATA, "descriptors_7VDV.tsv"), sep="\t").set_index("variant")
B = pd.read_csv(os.path.join(C.DATA, "descriptors_9A0K.tsv"), sep="\t").set_index("variant").loc[A.index]
diff, vary = {}, {}
for c in Dd.column:
    a_, b_ = A[c].to_numpy(float), B[c].to_numpy(float)
    d_ = np.abs(a_ - b_)
    diff[c] = bool(np.isfinite(d_).any() and np.nanmax(d_) > 0)
    both = np.r_[a_, b_]
    vary[c] = bool(np.isfinite(both).any() and np.nanmax(both) > np.nanmin(both))
rows = []
for b in C.BLOCKS:
    cols = Dd.loc[Dd.block == b, "column"]
    k, nv = sum(diff[c] for c in cols), sum(vary[c] for c in cols)
    sd = "No" if k == 0 else "Yes" if k == nv else PARTIAL[b]
    rows.append(dict(block_ID=C.CODE[b], block_name=NAME[b], family=FAM[b], description=DESC[b],
                     n_descriptors=len(cols), n_varying=nv, state_dependent=sd, n_state_dependent=k))
T = pd.DataFrame(rows)
assert T.n_descriptors.sum() == 235
os.makedirs(S.TABDIR, exist_ok=True)
T.to_csv(os.path.join(S.TABDIR, "table1_blocks.tsv"), sep="\t", index=False)
print(T.drop(columns="description").to_string(index=False))
