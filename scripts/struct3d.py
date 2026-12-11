"""struct3d -- shared helpers for the structure figures (import only): variant counts per residue, PDB reading,
PyMOL views, projection of 3D points onto a render, crop box, PyMOL scene scripts and the lobe-1 superposition.

Acronyms: Protein Data Bank (PDB) format; alpha carbon (CA); root-mean-square deviation (RMSD); adenosine diphosphate
with beryllium fluoride and magnesium (ADP-BeF3-Mg, the nucleotide of 7VDV); 7VDV = ATP-bound model; 9A0K = apo model.

Highlight rule of every 3D panel: the helicase module (chain A, residues 731-1358), which holds every variant, is
opaque and colored by region; DNA, histones and chain-A residues outside the module have cartoon transparency 0.65;
depth cue (fog) is on. Colors are those of figstyle.py.

Authors:
    Neshatul Haque <nehaque@mcw.edu>, <neshatulhaque@gmail.com>
"""
import os
import re
import shutil
import subprocess

import numpy as np
import pandas as pd

import common as C
import figstyle as S

STR = os.path.join(C.DATA, "structures")
PDB = {"7VDV": os.path.join(STR, "7VDV_ATP_bound_model.pdb"), "9A0K": os.path.join(STR, "9A0K_apo_model.pdb")}
VIEWS = os.path.join(STR, "views.txt")
PYDIR = os.path.join(S.FIGDIR, "pymol")
FADE = 0.65
OUTSIDE = "#d9d9d9"
REN_W, REN_H = 2400, 1680
SURF_ROWS = [("nuc_pocket", "Nucleotide pocket", S.SURFACE_COL["pocket"]),
             ("dna_if_7VDV", "DNA interface", S.SURFACE_COL["DNA"]),
             ("interlobe_if_7VDV", "Lobe1–lobe2 interface", S.SURFACE_COL["lobe"]),
             ("histone_if_7VDV", "Histone interface", S.SURFACE_COL["histone"])]


def load():
    """variants (520), residue annotation (628 residues) and per-residue counts of pathogenic and VUS variants"""
    V = pd.read_csv(os.path.join(C.DATA, "variants.tsv"), sep="\t")
    V["cls"] = np.where(V.clinvar_class == "P", "P", "VUS")
    assert len(V) == 520 and (V.cls == "P").sum() == 50 and (V.clinvar_class == "CCP").sum() == 39
    RA = pd.read_csv(os.path.join(C.DATA, "residue_annotation.tsv"), sep="\t")
    assert RA.pos.min() == 731 and RA.pos.max() == 1358 and len(RA) == 628
    chk = V.merge(RA[["pos", "wt"]], on="pos", suffixes=("", "_ra"), validate="m:1")
    assert (chk.wt == chk.wt_ra).all(), "wild-type mismatch between variants.tsv and residue_annotation.tsv"
    for c, _, _ in SURF_ROWS:
        RA[c] = RA[c].astype(str).str.lower().eq("true")
    R = V.groupby("pos").agg(n_P=("cls", lambda s: int((s == "P").sum())),
                             n_VUS=("cls", lambda s: int((s == "VUS").sum()))).reset_index()
    R = R.merge(RA[["pos", "wt", "region", "motif"] + [c for c, _, _ in SURF_ROWS]], on="pos", how="left")
    return V, RA, R


def pdb_lines(path):
    return [l.rstrip("\n") for l in open(path) if l.startswith(("ATOM", "HETATM"))]


def pdb_table(path):
    rows = [(l[21], int(l[22:26]), l[17:20].strip(), l[12:16].strip(), float(l[30:38]), float(l[38:46]),
             float(l[46:54])) for l in pdb_lines(path)]
    return pd.DataFrame(rows, columns=["chain", "resi", "resn", "name", "x", "y", "z"])


def read_views():
    """the two author views of 7VDV (the same views are used for 9A0K after superposition)"""
    out, cur, buf = {"7VDV": [], "9A0K": []}, None, None
    for line in open(VIEWS).read().splitlines():
        if "atp_view" in line:
            cur = "7VDV"
        elif "apo_view" in line:
            cur = "9A0K"
        t = line.strip()
        if t.startswith("set_view"):
            buf = ""
        if buf is not None:
            buf += t.rstrip("\\").strip() + " "
            if buf.count("(") and buf.count("(") == buf.count(")"):
                out[cur].append(re.sub(r"\s+", " ", buf).strip())
                buf = None
    v = out["7VDV"]
    assert len(v) == 2 and all(len(re.findall(r"-?\d+\.\d+", x)) == 18 for x in v), "expected two 7VDV views"
    return v


def project(xyz, view, w=REN_W, h=REN_H):
    """PyMOL perspective projection of 3D points to pixel (x, y, depth) of a w x h render"""
    V = [float(t) for t in view.replace("set_view", "").replace("(", "").replace(")", "").replace("\\", "").split(",")]
    A = np.array(V[:9]).reshape(3, 3)
    c = (np.atleast_2d(xyz) - np.array(V[12:15])) @ A + np.array(V[9:12])
    t = np.tan(np.radians(abs(V[17]) / 2))
    yn = c[:, 1] / (-c[:, 2] * t)
    xn = c[:, 0] / (-c[:, 2] * t) / (w / h)
    return np.c_[(xn + 1) / 2 * w, (1 - yn) / 2 * h, c[:, 2]]


def crop_box(xy, frac=0.10):
    """projected helicase module plus a 10 % margin"""
    x0, y0, x1, y1 = xy[:, 0].min(), xy[:, 1].min(), xy[:, 0].max(), xy[:, 1].max()
    mx, my = frac * (x1 - x0), frac * (y1 - y0)
    return [int(max(0, x0 - mx)), int(max(0, y0 - my)), int(min(REN_W, x1 + mx)), int(min(REN_H, y1 + my))]


def scene(pdb, has_lig, R=None, motifs=None):
    """PyMOL commands: module opaque and colored by region, partners faded; optional motif color and variant spheres"""
    L = ["reinitialize", "bg_color white", "set ray_opaque_background, 1", "set ray_shadows, 0", "set antialias, 2",
         "set sphere_quality, 2", "set cartoon_ring_mode, 0", "set depth_cue, 1", "set ray_trace_fog, 1",
         "set fog_start, 0.40", "load %s, s" % pdb, "hide everything",
         "create hel, s and chain A and resi 731-1358 and polymer.protein",
         "create ctxA, s and chain A and not resi 731-1358 and polymer.protein",
         "create his, s and polymer.protein and not chain A", "create dna, s and polymer.nucleic"]
    if has_lig:
        L += ["create lig, s and resn ADP+BEF+MG", "show sticks, lig", "show spheres, lig and resn MG",
              "set sphere_scale, 0.5, lig", "color 0x%s, lig" % S.SURFACE_COL["pocket"][1:]]
    L += ["delete s", "show cartoon, hel or ctxA or his or dna", "color 0x%s, ctxA" % OUTSIDE[1:],
          "color 0x%s, his" % S.SURFACE_COL["histone"][1:], "color 0x%s, dna" % S.SURFACE_COL["DNA"][1:]]
    L += ["set cartoon_transparency, %.2f, %s" % (FADE, o) for o in ("ctxA", "his", "dna")]
    for nm, s, e in S.REGION_SPANS:
        L.append("color 0x%s, hel and resi %d-%d" % (S.REGION_FILL[nm][1:], s, e))
    if motifs:
        L += ["color 0x%s, hel and resi %s" % (S.MOTIF_COL[1:], "+".join(map(str, motifs))),
              "set cartoon_tube_radius, 0.9, hel"]
    if R is not None:
        for nm, rr, col in (("vP", R.loc[R.n_P > 0, "pos"], S.CLS["P"]), ("vV", R.loc[R.n_P == 0, "pos"], S.CLS["VUS"])):
            L += ["select %s, hel and name CA and resi %s" % (nm, "+".join(map(str, rr))), "show spheres, %s" % nm,
                  "set sphere_color, 0x%s, %s" % (col[1:], nm)]
        L += ["set sphere_scale, 0.95, vP", "set sphere_scale, 0.5, vV", "set sphere_transparency, 0.25, vV",
              "deselect"]
    return L


def render(name, commands, view, force):
    """ray-trace one scene with PyMOL unless the PNG exists (force=True renders again); returns the PNG path"""
    os.makedirs(PYDIR, exist_ok=True)
    png, pml = os.path.join(PYDIR, name + ".png"), os.path.join(PYDIR, name + ".pml")
    text = "\n".join(commands + [view, "png %s, width=%d, height=%d, dpi=300, ray=1" % (png, REN_W, REN_H)]) + "\n"
    # paths relative to the package root, so the .pml files run on any machine (PyMOL starts in that root)
    open(pml, "w").write(text.replace(C.ROOT + os.sep, ""))
    if force or not os.path.exists(png):
        exe = shutil.which("pymol")
        if exe is None:
            raise SystemExit("[stop] PyMOL not found; install PyMOL 3.1 or reuse renders in figures/pymol/")
        subprocess.run([exe, "-cq", os.path.relpath(pml, C.ROOT)], check=True, cwd=C.ROOT)
    return png


def superpose_apo():
    """Kabsch fit of the 9A0K lobe-1 CA (757-1051, matched by number and residue name) onto 7VDV, 5 cycles rejecting
    atoms > 2 x RMSD (as PyMOL super); writes figures/pymol/9A0K_on_7VDV_lobe1.pdb; returns path, n atoms, RMSD and
    the CA coordinates of both modules"""
    def ca(lines):
        return {int(l[22:26]): (l[17:20], np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]))
                for l in lines if l[21] == "A" and l[12:16] == " CA "}
    atp, apo = pdb_lines(PDB["7VDV"]), pdb_lines(PDB["9A0K"])
    a, b = ca(atp), ca(apo)
    com = [r for r in range(757, 1052) if r in a and r in b and a[r][0] == b[r][0]]
    assert len(com) > 250, "too few matched lobe-1 alpha carbons: %d" % len(com)
    P0, Q0 = np.array([b[r][1] for r in com]), np.array([a[r][1] for r in com])
    keep = np.ones(len(com), bool)
    for _ in range(5):
        P, Q = P0[keep], Q0[keep]
        pc, qc = P.mean(0), Q.mean(0)
        U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
        Rm = U @ np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))]) @ Vt
        dev = np.sqrt((((P0 - pc) @ Rm + qc - Q0) ** 2).sum(1))
        rmsd = float(np.sqrt((dev[keep] ** 2).mean()))
        new = dev < 2 * rmsd
        if (new == keep).all():
            break
        keep = new
    os.makedirs(PYDIR, exist_ok=True)
    out = os.path.join(PYDIR, "9A0K_on_7VDV_lobe1.pdb")
    with open(out, "w") as fh:
        fh.write("REMARK  9A0K apo model superposed on 7VDV by lobe-1 CA (%d atoms, RMSD %.3f A)\n" % (keep.sum(), rmsd))
        for l in apo:
            x = (np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) - pc) @ Rm + qc
            fh.write(l[:30] + "%8.3f%8.3f%8.3f" % tuple(x) + l[54:] + "\n")
        fh.write("END\n")
    hel = np.array([v[1] for r, v in a.items() if 731 <= r <= 1358] +
                   [(v[1] - pc) @ Rm + qc for r, v in b.items() if 731 <= r <= 1358])
    return out, int(keep.sum()), rmsd, hel
