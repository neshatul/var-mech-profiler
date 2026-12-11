#!/usr/bin/env python
"""fig09_P_mode_map -- Figure 9, mechanism modes of the 50 pathogenic variants in both states.

Acronyms: variant of uncertain significance (VUS); standard deviation (SD); 7VDV = ATP-bound model; 9A0K = apo model.

WHAT IT DRAWS
  One row per pathogenic variant, ordered by residue. Left: family score Z in 7VDV and in 9A0K (benign SD; clipped
  -2 to 3); black frame = mode (Z >= 1); "-" = no alignment column. A triangle in a 7VDV cell marks a state-dependent
  family (delta Z = 7VDV minus 9A0K outside the central 95 % of the VUS delta Z; up = higher in 7VDV, down = lower).
  Right: filled squares for yes/no columns (7VDV nucleotide pocket, DNA interface, lobe1-lobe2 interface, any
  state-dependent family), region color strip (colors as in Figure 1) and helicase motif. See modemap.py.

INPUT   results/variant_modes.tsv (a4_modes.py)
OUTPUT  figures/fig09_P_mode_map.pdf, .png (600 dpi)
ARGUMENTS  --help only
LIMITATIONS
  * The mode threshold Z >= 1 is a convention; a variant near the threshold can switch modes between states for small
    changes.
  * The state-dependence band comes from VUS, which include unrecognized pathogenic variants.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import sys

sys.dont_write_bytecode = True
import figstyle as S                                                        # noqa: E402

S.main_guard(__doc__)
import modemap as MM                                                        # noqa: E402

VM = S.res("variant_modes.tsv")
d = VM[(VM.klass == "P") & VM.n_modes_ATP.notna() & VM.n_modes_APO.notna()].sort_values("pos").reset_index(drop=True)
fig = S.plt.figure(figsize=(7.2, 8.6))
ax, ax2, im = MM.draw(fig, d, [0.12, 0.1, 0.44, 0.84], d.variant.tolist())
MM.keys(fig, im, 0.8, 0.94)
S.save(fig, __file__)
