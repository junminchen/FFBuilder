#!/usr/bin/env python3
"""Unified RESP / ESP atomic-charge module for FFBuilder.

One file, several interchangeable *engines* for computing fitted electrostatic
(RESP/ESP) atomic charges, plus implicit-solvent / RESP2 support and a force-field
charge-patcher. Pick the engine with ``--engine`` (CLI) or ``engine=`` (API).

Engines
-------
multiwfn   Canonical 2-stage RESP via **Multiwfn** (Tian Lu, main function 7 -> 18 -> 1).
           This is the gold-standard reference implementation. Needs a Multiwfn
           binary (env ``MULTIWFN_BIN`` or ``--multiwfn``) and a QM wavefunction;
           the wavefunction is generated here with pyscf (molden) unless one is
           supplied directly (.molden/.fch/.wfn).
pyscf      Self-contained native **2-stage RESP** via pyscf (Merz-Kollman grid +
           hyperbolic restraint a1=5e-4 / a2=1e-3, b=0.1; stage-2 refits the
           aliphatic C and its equivalent H, matching the Bayly-1993 / AMBER rule).
           No external program needed.
pyscf-esp  Single-stage Merz-Kollman ESP via pyscf (no restraint, no equivalence).
chelpg     Single-stage CHELPG cubic-grid ESP via pyscf (the original FFBuilder
           ``RESP_Workflow.calculate_real_resp`` method, kept for reproducibility).

Solvent / RESP2
---------------
Any engine can run gas-phase or in an implicit solvent (PCM, ``--pcm EPS``).
``--resp2 DELTA`` returns the RESP2(delta) charge = (1-delta)*q_gas + delta*q_pcm,
the recommended choice for condensed-phase non-polarizable MD (Sobereva,
http://sobereva.com/531). For polarizable force fields use gas-phase (no PCM).

QM level
--------
``--level hf``  : HF/6-31G*            (classic AMBER/GAFF RESP level; GAFF-compatible)
``--level dft`` : B3LYP/6-311G**(+D3BJ) (Sobereva-441 recommended; better polarity)

Validation (F6DEE, same HF/6-31G* geometry; see native/resp/README.md):
    pyscf-2stage vs Multiwfn canonical RESP agree to ~0.02-0.05 e on the polar
    atoms (ether-O, F); the engines diverge by up to ~0.1 e on buried aliphatic
    carbons, where the canonical Multiwfn engine is preferred.

CLI examples
------------
    python resp.py F6DEE.pdb --engine multiwfn --level dft --resp2 0.5
    python resp.py FSI.pdb   --engine pyscf --charge -1 --opt
    python resp.py --patch FSI F6DEE_resp.txt opls_solvent.xml opls_solvent_resp.xml
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

# ----------------------------------------------------------------------------- #
# constants
# ----------------------------------------------------------------------------- #
BOHR = 1.8897259886
VDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
       "P": 1.80, "S": 1.80, "Cl": 1.75, "B": 1.92, "Li": 1.81, "Na": 2.27}
COV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
       "P": 1.07, "S": 1.05, "Cl": 1.02, "B": 0.84, "Li": 1.28, "Na": 1.66}

try:
    from pyscf import gto, scf, dft  # noqa: F401
    PYSCF_OK = True
except Exception:  # noqa: BLE001
    PYSCF_OK = False


# ----------------------------------------------------------------------------- #
# geometry / topology helpers
# ----------------------------------------------------------------------------- #
def read_pdb(path: str | Path):
    """Return (elements, coords[Angstrom]) from a PDB's ATOM/HETATM records."""
    els, xyz = [], []
    for ln in Path(path).read_text().splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            xyz.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
            e = ln[76:78].strip() or "".join(c for c in ln[12:16] if c.isalpha())[:1]
            els.append(e[0].upper() + e[1:].lower() if len(e) > 1 else e.upper())
    return els, np.asarray(xyz, float)


def write_pdb(path: str | Path, els, xyz):
    with Path(path).open("w") as f:
        for i, (e, c) in enumerate(zip(els, xyz), 1):
            f.write(f"HETATM{i:5d} {e:<3s} MOL A   1    "
                    f"{c[0]:8.3f}{c[1]:8.3f}{c[2]:8.3f}  1.00  0.00          {e:>2s}\n")
        f.write("END\n")


def bonds(els, xyz):
    """Connectivity by 1.3 x sum-of-covalent-radii."""
    n = len(els)
    B = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(xyz[i] - xyz[j]) < 1.3 * (COV.get(els[i], .7) + COV.get(els[j], .7)):
                B[i].append(j); B[j].append(i)
    return B


def h_equivalence_groups(els, xyz):
    """H atoms sharing the same heavy parent (CH2/CH3...) -> equivalence groups,
    plus the parent heavy atom of each such group (needed for canonical RESP stage 2)."""
    B = bonds(els, xyz)
    by_parent: dict[int, list[int]] = {}
    for i, e in enumerate(els):
        if e == "H":
            heavy = [j for j in B[i] if els[j] != "H"]
            if heavy:
                by_parent.setdefault(heavy[0], []).append(i)
    groups = [g for g in by_parent.values() if len(g) > 1]
    parents = [p for p, g in by_parent.items() if len(g) > 1]
    return groups, parents


# ----------------------------------------------------------------------------- #
# Merz-Kollman ESP grid + QM ESP
# ----------------------------------------------------------------------------- #
def mk_grid(els, xyz, density=1.0, shells=(1.4, 1.6, 1.8, 2.0)):
    """Merz-Kollman fitting points: Fibonacci-sphere shells at ``shells`` x vdW,
    ``density`` points/A^2, excluding points inside 1.4 x vdW of any atom."""
    rv = np.array([VDW.get(e, 1.7) for e in els])
    pts = []
    for s in shells:
        for el, c in zip(els, xyz):
            r = s * VDW.get(el, 1.7)
            n = max(8, int(4 * np.pi * r * r * density))
            k = np.arange(n)
            phi = np.pi * (3 - np.sqrt(5))
            y = 1 - 2 * (k + 0.5) / n
            rad = np.sqrt(1 - y * y)
            sph = np.c_[np.cos(phi * k) * rad, y, np.sin(phi * k) * rad] * r + c
            for p in sph:
                if np.all(np.linalg.norm(xyz - p, axis=1) >= 1.4 * rv - 1e-6):
                    pts.append(p)
    return np.asarray(pts)


def qm_esp(mol, dm, pts_ang):
    """QM electrostatic potential at points (Angstrom): V_nuc - V_elec, atomic units."""
    ptsb = pts_ang * BOHR
    Rb = mol.atom_coords()
    Z = mol.atom_charges()
    V = np.array([np.sum(Z / np.linalg.norm(Rb - pb, axis=1)) for pb in ptsb])
    for k, pb in enumerate(ptsb):
        with mol.with_rinv_origin(pb):
            V[k] -= np.einsum("ij,ij->", dm, mol.intor("int1e_rinv"))
    return V, ptsb


# ----------------------------------------------------------------------------- #
# QM wavefunction (pyscf): opt + gas/PCM single point -> molden
# ----------------------------------------------------------------------------- #
LEVELS = {
    "hf":  dict(basis="6-31g*",  xc=None,     disp=None),
    "dft": dict(basis="6-311g**", xc="b3lyp", disp="d3bj"),
}


def gen_wavefunction(els, xyz, level="hf", charge=0, opt=False, pcm_eps=None,
                     molden_out=None, verbose=0):
    """Run pyscf SCF (optionally geometry-opt and/or PCM) and return
    (mol, mf, dm, coords_ang). Writes a molden file if ``molden_out`` given."""
    if not PYSCF_OK:
        raise RuntimeError("pyscf is required for QM wavefunction generation")
    cfg = LEVELS[level]

    def build(coords):
        return gto.M(atom=[(e, tuple(c)) for e, c in zip(els, coords)],
                     basis=cfg["basis"], unit="Angstrom", charge=charge, verbose=verbose)

    def make_mf(mol):
        if cfg["xc"] is None:
            mf = scf.RHF(mol)
        else:
            mf = dft.RKS(mol); mf.xc = cfg["xc"]
            if cfg["disp"]:
                mf.disp = cfg["disp"]
        return mf

    mol = build(xyz)
    mf = make_mf(mol); mf.kernel()
    if opt:
        from pyscf.geomopt.geometric_solver import optimize
        mol = optimize(mf, maxsteps=80)
        xyz = mol.atom_coords() / BOHR
        mf = make_mf(mol); mf.kernel()
    if pcm_eps is not None:
        mfs = make_mf(mol).PCM()
        mfs.with_solvent.eps = float(pcm_eps)
        mfs.kernel()
        mf = mfs
    dm = mf.make_rdm1()
    try:
        dm = dm.get()  # gpu4pyscf arrays
    except Exception:  # noqa: BLE001
        pass
    if molden_out:
        from pyscf.tools import molden
        molden.from_scf(mf, str(molden_out))
    return mol, mf, dm, np.asarray(xyz, float)


# ----------------------------------------------------------------------------- #
# Engine: pyscf native RESP (1- or 2-stage)
# ----------------------------------------------------------------------------- #
def _restrained_fit(AtA, AtV, natom, heavy, a, b, q_tot,
                    free=None, frozen=None, groups=None, nit=30):
    """Solve restrained-ESP normal equations with hyperbolic restraint (strength a,
    tightness b) on heavy atoms, a total-charge constraint, optional frozen charges,
    and optional equivalence groups. ``free`` (if given) limits which atoms are fit."""
    A_full = AtA
    q = np.linalg.lstsq(A_full + 1e-9 * np.eye(natom), AtV, rcond=None)[0]
    for _ in range(nit):
        D = np.where(heavy, a / np.sqrt(q * q + b * b), 0.0)
        if free is not None:
            # freeze everything not in `free` at its current value via equality cons
            frozen = {**(frozen or {}), **{i: q[i] for i in range(natom) if i not in free}}
        cons = [np.ones(natom)]; rhs = [q_tot]
        if frozen:
            for i, c in frozen.items():
                e = np.zeros(natom); e[i] = 1; cons.append(e); rhs.append(c)
        if groups:
            for g in groups:
                for j in g[1:]:
                    e = np.zeros(natom); e[g[0]] = 1; e[j] = -1; cons.append(e); rhs.append(0.0)
        nc = len(cons)
        M = np.zeros((natom + nc, natom + nc)); rv = np.zeros(natom + nc)
        M[:natom, :natom] = AtA + np.diag(D); rv[:natom] = AtV
        for c, (cc, r) in enumerate(zip(cons, rhs)):
            M[:natom, natom + c] = cc; M[natom + c, :natom] = cc; rv[natom + c] = r
        q = np.linalg.solve(M, rv)[:natom]
    return q


def resp_pyscf(els, xyz, dm, mol, charge=0, two_stage=True,
               a1=5e-4, a2=1e-3, b=0.1, grid_density=3.0):
    """Native pyscf RESP. two_stage=True -> canonical Bayly-1993 2-stage RESP
    (stage 2 refits the aliphatic C bearing equivalent H plus those H, others frozen).
    two_stage=False -> single-stage restrained ESP."""
    pts = mk_grid(els, xyz, density=grid_density)
    V, ptsb = qm_esp(mol, dm, pts)
    Rb = mol.atom_coords()
    A = 1.0 / np.linalg.norm(ptsb[:, None, :] - Rb[None, :, :], axis=2)
    AtA = A.T @ A; AtV = A.T @ V
    natom = len(els)
    heavy = np.array([e != "H" for e in els])

    q1 = _restrained_fit(AtA, AtV, natom, heavy, a1, b, float(charge))
    if not two_stage:
        return q1, _fit_rmse(A, V, q1)

    groups, parents = h_equivalence_groups(els, xyz)
    # canonical stage 2: free set = equivalent H + their parent aliphatic carbons
    free = {i for g in groups for i in g} | set(parents)
    frozen = {i: q1[i] for i in range(natom) if i not in free}
    q2 = _restrained_fit(AtA, AtV, natom, heavy, a2, b, float(charge),
                         frozen=frozen, groups=groups)
    return q2, _fit_rmse(A, V, q2)


def _fit_rmse(A, V, q):
    resid = A @ q - V
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    rrmse = float(rmse / np.sqrt(np.mean(V ** 2)))
    return dict(RMSE=round(rmse, 6), RRMSE=round(rrmse, 6))


# ----------------------------------------------------------------------------- #
# Engine: Multiwfn canonical 2-stage RESP
# ----------------------------------------------------------------------------- #
def resp_multiwfn(wavefunction, multiwfn_bin=None, workdir=None, keep=False):
    """Drive Multiwfn's standard 2-stage RESP (main 7 -> 18 -> 1) on a wavefunction
    file (.molden/.fch/.wfn). Returns (elements, charges, info). Requires a Multiwfn
    binary (arg, or env MULTIWFN_BIN, or 'Multiwfn' on PATH)."""
    mw = multiwfn_bin or os.environ.get("MULTIWFN_BIN") or shutil.which("Multiwfn") \
        or shutil.which("Multiwfn_noGUI")
    if not mw or not Path(mw).exists() and not shutil.which(mw):
        raise RuntimeError("Multiwfn binary not found (set --multiwfn or env MULTIWFN_BIN)")
    wfn = Path(wavefunction).resolve()
    wd = Path(workdir or tempfile.mkdtemp(prefix="mwfn_resp_"))
    wd.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_STACKSIZE=os.environ.get("OMP_STACKSIZE", "200M"))
    # main(7) population -> (18) RESP module -> (1) standard 2-stage RESP -> (y) export .chg
    inp = "7\n18\n1\ny\n"
    log = (wd / "multiwfn.log")
    with log.open("w") as lf:
        subprocess.run([mw, str(wfn)], input=inp, text=True, stdout=lf, stderr=lf,
                       cwd=str(wd), env=env, timeout=3600)
    chg = wfn.with_suffix(".chg")
    if not chg.exists():
        chg = wd / (wfn.stem + ".chg")
    if not chg.exists():
        raise RuntimeError(f"Multiwfn did not produce a .chg file; see {log}")
    els, q = [], []
    for ln in chg.read_text().splitlines():
        p = ln.split()
        if len(p) >= 5:
            els.append(p[0]); q.append(float(p[4]))
    info = _parse_multiwfn_rmse(log.read_text())
    if not keep and workdir is None:
        shutil.rmtree(wd, ignore_errors=True)
    return els, np.asarray(q, float), info


def _parse_multiwfn_rmse(txt):
    out = {}
    for ln in txt.splitlines():
        if "RMSE:" in ln and "RRMSE" in ln:
            parts = ln.replace("RMSE:", " ").replace("RRMSE:", " ").split()
            try:
                out = dict(RMSE=float(parts[0]), RRMSE=float(parts[1]))
            except (ValueError, IndexError):
                pass
    return out


# ----------------------------------------------------------------------------- #
# Engine: CHELPG cubic-grid (legacy FFBuilder method)
# ----------------------------------------------------------------------------- #
def esp_chelpg(els, xyz, dm, mol, charge=0, spacing=0.3, buffer=3.0):
    """Original FFBuilder single-stage CHELPG fit (cubic grid + symmetry grouping)."""
    ang = BOHR
    coords_b = mol.atom_coords()
    mn = coords_b.min(0) - buffer * ang
    mx = coords_b.max(0) + buffer * ang
    sp = spacing * ang
    gx, gy, gz = np.meshgrid(np.arange(mn[0], mx[0], sp),
                             np.arange(mn[1], mx[1], sp),
                             np.arange(mn[2], mx[2], sp))
    g = np.c_[gx.ravel(), gy.ravel(), gz.ravel()]
    vdw = {k: v * ang for k, v in VDW.items()}
    mask = np.zeros(len(g), bool)
    for i in range(mol.natm):
        r = np.linalg.norm(g - coords_b[i], axis=1)
        rv = vdw.get(mol.atom_symbol(i), 1.5 * ang)
        mask |= (r > rv) & (r < rv + 2.8 * ang)
    for i in range(mol.natm):
        r = np.linalg.norm(g - coords_b[i], axis=1)
        rv = vdw.get(mol.atom_symbol(i), 1.5 * ang)
        mask &= (r > rv)
    g = g[mask]
    V = np.zeros(len(g))
    for i in range(mol.natm):
        V += mol.atom_charge(i) / np.linalg.norm(g - coords_b[i], axis=1)
    for i, pt in enumerate(g):
        mol.set_rinv_origin(pt)
        V[i] -= np.einsum("ij,ij", dm, mol.intor("int1e_rinv"))
    A = 1.0 / np.linalg.norm(g[:, None, :] - coords_b[None, :, :], axis=2)
    natom = mol.natm
    M = np.zeros((natom + 1, natom + 1)); b = np.zeros(natom + 1)
    M[:natom, :natom] = A.T @ A; M[:natom, natom] = 1; M[natom, :natom] = 1
    b[:natom] = A.T @ V; b[natom] = charge
    q = np.linalg.solve(M, b)[:natom]
    return q, _fit_rmse(A, V, q)


# ----------------------------------------------------------------------------- #
# top-level dispatcher + RESP2
# ----------------------------------------------------------------------------- #
ENGINES = ("multiwfn", "pyscf", "pyscf-esp", "chelpg")


def _charges_one_phase(engine, els, xyz, level, charge, opt, pcm_eps,
                       multiwfn_bin=None, keep_wfn=None):
    """Compute charges for a single (gas or PCM) phase with the chosen engine."""
    molden_path = None
    if engine == "multiwfn":
        wd = Path(keep_wfn) if keep_wfn else Path(tempfile.mkdtemp(prefix="resp_wfn_"))
        wd.mkdir(parents=True, exist_ok=True)
        molden_path = wd / "mol.molden"
        gen_wavefunction(els, xyz, level=level, charge=charge, opt=opt,
                         pcm_eps=pcm_eps, molden_out=molden_path)
        _, q, info = resp_multiwfn(molden_path, multiwfn_bin=multiwfn_bin,
                                   workdir=wd, keep=bool(keep_wfn))
        if not keep_wfn:
            shutil.rmtree(wd, ignore_errors=True)
        return q, info
    # pyscf-backed engines share one wavefunction
    mol, mf, dm, xyz_used = gen_wavefunction(els, xyz, level=level, charge=charge,
                                             opt=opt, pcm_eps=pcm_eps)
    if engine == "pyscf":
        return resp_pyscf(els, xyz_used, dm, mol, charge=charge, two_stage=True)
    if engine == "pyscf-esp":
        return resp_pyscf(els, xyz_used, dm, mol, charge=charge, two_stage=False)
    if engine == "chelpg":
        return esp_chelpg(els, xyz_used, dm, mol, charge=charge)
    raise ValueError(f"unknown engine {engine!r}; choose from {ENGINES}")


def compute_charges(pdb=None, els=None, xyz=None, engine="multiwfn", level="hf",
                    charge=0, opt=False, pcm_eps=None, resp2_delta=None,
                    multiwfn_bin=None, keep_wfn=None):
    """Compute fitted atomic charges.

    resp2_delta : if set (e.g. 0.5), returns RESP2(delta) = (1-d)*q_gas + d*q_pcm,
                  computing BOTH a gas-phase and a PCM (pcm_eps required) charge set.
    Returns dict(elements, charges, engine, level, info, [components]).
    """
    if pdb is not None:
        els, xyz = read_pdb(pdb)
    if els is None or xyz is None:
        raise ValueError("provide pdb=... or els/xyz")

    if resp2_delta is not None:
        if pcm_eps is None:
            raise ValueError("resp2_delta requires pcm_eps (the solvent epsilon)")
        q_gas, ig = _charges_one_phase(engine, els, xyz, level, charge, opt, None,
                                       multiwfn_bin, keep_wfn)
        q_pcm, ip = _charges_one_phase(engine, els, xyz, level, charge, opt, pcm_eps,
                                       multiwfn_bin, keep_wfn)
        d = float(resp2_delta)
        q = (1 - d) * q_gas + d * q_pcm
        return dict(elements=els, charges=q, engine=engine, level=level,
                    resp2_delta=d, info=dict(gas=ig, pcm=ip),
                    components=dict(gas=q_gas, pcm=q_pcm))

    q, info = _charges_one_phase(engine, els, xyz, level, charge, opt, pcm_eps,
                                 multiwfn_bin, keep_wfn)
    return dict(elements=els, charges=np.asarray(q, float), engine=engine,
                level=level, pcm_eps=pcm_eps, info=info)


def save_charges(path, els, q):
    """Write a 2-column ``index charge`` file with an element-order header
    (the format read by patch_ff)."""
    arr = np.c_[np.arange(len(q)), np.asarray(q, float)]
    np.savetxt(path, arr, fmt=["%d", "%.4f"], header=" ".join(els))


# ----------------------------------------------------------------------------- #
# force-field charge patcher (OPLS xml NonbondedForce)
# ----------------------------------------------------------------------------- #
def patch_ff(resname, resp_txt, xml_in, xml_out):
    """Replace a residue's per-type NonbondedForce charges in an OpenMM/OPLS xml
    with fitted charges (averaging atoms that share an atom type). Element-order
    safety-checked against the residue."""
    import xml.etree.ElementTree as ET
    from collections import defaultdict
    els_resp = Path(resp_txt).read_text().splitlines()[0].lstrip("#").split()
    q = np.atleast_2d(np.loadtxt(resp_txt))[:, 1]
    tree = ET.parse(xml_in); root = tree.getroot()
    elem = {t.get("name"): t.get("element") for t in root.findall("./AtomTypes/Type")}
    res = root.find(f"./Residues/Residue[@name='{resname}']")
    if res is None:
        raise SystemExit(f"residue {resname} not found in {xml_in}")
    atoms = res.findall("Atom")
    els_xml = [elem[a.get("type")] for a in atoms]
    if len(atoms) != len(q):
        raise SystemExit(f"atom count {len(atoms)} != RESP {len(q)}")
    if els_xml != els_resp:
        raise SystemExit(f"ELEMENT ORDER MISMATCH\n xml : {els_xml}\n resp: {els_resp}")
    nb = {a.get("type"): a for a in root.findall("./NonbondedForce/Atom")}
    byid = defaultdict(list)
    for i, a in enumerate(atoms):
        byid[a.get("type")].append(i)
    for t, idx in byid.items():
        qs = [q[i] for i in idx]
        if max(qs) - min(qs) > 0.02:
            print(f"  WARN shared type {t}: RESP spread {[round(c, 3) for c in qs]}")
        nb[t].set("charge", f"{np.mean(qs):.6f}")
    tree.write(xml_out)
    tot = sum(float(nb[a.get("type")].get("charge")) for a in atoms)
    print(f"patched {resname}: {len(atoms)} atoms, residue total charge={tot:+.4f} -> {xml_out}")
    return xml_out


# ----------------------------------------------------------------------------- #
# CLI
# ----------------------------------------------------------------------------- #
def _summarize(els, q):
    Oi = [i for i, e in enumerate(els) if e == "O"]
    Fi = [i for i, e in enumerate(els) if e == "F"]
    print(f"  sum(q) = {np.sum(q):+.4f}")
    if Oi:
        print(f"  O  : {[round(float(q[i]), 3) for i in Oi]}  mean={np.mean([q[i] for i in Oi]):+.3f}")
    if Fi:
        print(f"  F  : mean={np.mean([q[i] for i in Fi]):+.3f}  ({len(Fi)} atoms)")


def main(argv=None):
    ap = argparse.ArgumentParser(description="FFBuilder RESP/ESP charges (multi-engine).")
    ap.add_argument("input", nargs="?", help="MOL.pdb (or .molden/.fch for --engine multiwfn)")
    ap.add_argument("--engine", choices=ENGINES, default="multiwfn")
    ap.add_argument("--level", choices=list(LEVELS), default="hf",
                    help="hf=HF/6-31G* (GAFF-compat), dft=B3LYP/6-311G**+D3BJ (recommended)")
    ap.add_argument("--charge", type=int, default=0, help="net molecular charge")
    ap.add_argument("--opt", action="store_true", help="geometry-optimize first")
    ap.add_argument("--pcm", type=float, default=None, metavar="EPS",
                    help="implicit-solvent dielectric (e.g. 7.2 for glyme/ether)")
    ap.add_argument("--resp2", type=float, default=None, metavar="DELTA",
                    help="RESP2(delta)=(1-d)*gas+d*PCM (needs --pcm); 0.5 recommended for MD")
    ap.add_argument("--multiwfn", default=None, help="Multiwfn binary (else $MULTIWFN_BIN/PATH)")
    ap.add_argument("-o", "--out", default=None, help="write charges to this .txt")
    ap.add_argument("--keep-wfn", default=None, help="keep generated wavefunction in this dir")
    # patch subcommand: --patch RESNAME resp.txt in.xml out.xml
    ap.add_argument("--patch", nargs=4, metavar=("RESNAME", "RESP_TXT", "IN_XML", "OUT_XML"),
                    help="patch fitted charges into an OPLS xml and exit")
    args = ap.parse_args(argv)

    if args.patch:
        patch_ff(*args.patch)
        return

    if not args.input:
        ap.error("input geometry required (unless --patch)")

    # direct-wavefunction shortcut for multiwfn
    if args.engine == "multiwfn" and args.input.lower().endswith((".molden", ".fch", ".wfn", ".wfx", ".mwfn")):
        els, q, info = resp_multiwfn(args.input, multiwfn_bin=args.multiwfn, keep=True)
        res = dict(elements=els, charges=q, engine="multiwfn", level="(given wfn)", info=info)
    else:
        res = compute_charges(pdb=args.input, engine=args.engine, level=args.level,
                              charge=args.charge, opt=args.opt, pcm_eps=args.pcm,
                              resp2_delta=args.resp2, multiwfn_bin=args.multiwfn,
                              keep_wfn=args.keep_wfn)
    els, q = res["elements"], res["charges"]
    tag = res["engine"] + (f"/RESP2({res['resp2_delta']})" if res.get("resp2_delta") is not None else "")
    print(f"=== {Path(args.input).stem}  engine={tag}  level={res.get('level')} ===")
    if res.get("info"):
        print(f"  fit: {res['info']}")
    _summarize(els, q)
    out = args.out or f"{Path(args.input).stem}_{args.engine}_charges.txt"
    save_charges(out, els, q)
    print(f"  wrote {out}")


if __name__ == "__main__":
    main()
