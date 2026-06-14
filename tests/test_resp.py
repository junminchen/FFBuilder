"""Dependency-light tests for the multi-engine RESP module (native/resp/resp.py).

Exercises the non-QM machinery (topology, grid, IO, FF patching) so it runs in CI
without pyscf or Multiwfn. The QM engines are smoke-tested only when pyscf exists.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

RESP_DIR = Path(__file__).resolve().parents[1] / "native" / "resp"
sys.path.insert(0, str(RESP_DIR))

import resp  # noqa: E402


# --- a tiny dimethyl ether geometry (C-O-C with 2 methyls): CH3-O-CH3 ----------
DME_PDB = """\
HETATM    1 C   MOL A   1       0.000   0.000   0.000  1.00  0.00           C
HETATM    2 O   MOL A   1       1.410   0.000   0.000  1.00  0.00           O
HETATM    3 C   MOL A   1       2.000   1.300   0.000  1.00  0.00           C
HETATM    4 H   MOL A   1      -0.380  -1.020   0.000  1.00  0.00           H
HETATM    5 H   MOL A   1      -0.380   0.510   0.880  1.00  0.00           H
HETATM    6 H   MOL A   1      -0.380   0.510  -0.880  1.00  0.00           H
HETATM    7 H   MOL A   1       3.090   1.200   0.000  1.00  0.00           H
HETATM    8 H   MOL A   1       1.700   1.850   0.880  1.00  0.00           H
HETATM    9 H   MOL A   1       1.700   1.850  -0.880  1.00  0.00           H
END
"""


def _write(tmp, text, name):
    p = Path(tmp) / name
    p.write_text(text)
    return p


def test_read_pdb_elements_and_coords(tmp_path):
    pdb = _write(tmp_path, DME_PDB, "dme.pdb")
    els, xyz = resp.read_pdb(pdb)
    assert els == ["C", "O", "C", "H", "H", "H", "H", "H", "H"]
    assert xyz.shape == (9, 3)


def test_pdb_roundtrip(tmp_path):
    pdb = _write(tmp_path, DME_PDB, "dme.pdb")
    els, xyz = resp.read_pdb(pdb)
    out = tmp_path / "rt.pdb"
    resp.write_pdb(out, els, xyz)
    els2, xyz2 = resp.read_pdb(out)
    assert els2 == els
    assert np.allclose(xyz2, xyz, atol=1e-3)


def test_bonds_topology(tmp_path):
    pdb = _write(tmp_path, DME_PDB, "dme.pdb")
    els, xyz = resp.read_pdb(pdb)
    B = resp.bonds(els, xyz)
    # O (index 1) bonds to both methyl carbons (0 and 2)
    assert set(B[1]) == {0, 2}
    # each methyl carbon bonds O + its 3 H
    assert 1 in B[0] and sum(1 for j in B[0] if els[j] == "H") == 3


def test_h_equivalence_groups(tmp_path):
    pdb = _write(tmp_path, DME_PDB, "dme.pdb")
    els, xyz = resp.read_pdb(pdb)
    groups, parents = resp.h_equivalence_groups(els, xyz)
    # two methyl groups -> two H-equivalence groups of 3, parents are the carbons
    assert len(groups) == 2
    assert all(len(g) == 3 for g in groups)
    assert set(parents) == {0, 2}


def test_mk_grid_outside_vdw(tmp_path):
    pdb = _write(tmp_path, DME_PDB, "dme.pdb")
    els, xyz = resp.read_pdb(pdb)
    pts = resp.mk_grid(els, xyz, density=1.0)
    assert len(pts) > 50
    # no grid point may sit inside 1.4x the smallest vdW radius of any atom
    for p in pts:
        d = np.linalg.norm(xyz - p, axis=1)
        rv = np.array([resp.VDW[e] for e in els])
        assert np.all(d >= 1.4 * rv - 1e-6)


def test_save_charges_header_format(tmp_path):
    els = ["C", "O", "C"]
    q = np.array([0.1, -0.4, 0.3])
    out = tmp_path / "q.txt"
    resp.save_charges(out, els, q)
    lines = out.read_text().splitlines()
    assert lines[0].lstrip("#").split() == els
    assert np.isclose(float(lines[1].split()[1]), 0.1, atol=1e-4)


# --- patch_ff roundtrip (no QM needed) ----------------------------------------
MINI_XML = """\
<ForceField>
  <AtomTypes>
    <Type name="t_O" class="t_O" element="O" mass="16.0"/>
    <Type name="t_C" class="t_C" element="C" mass="12.0"/>
    <Type name="t_H" class="t_H" element="H" mass="1.0"/>
  </AtomTypes>
  <Residues>
    <Residue name="DME">
      <Atom name="C0" type="t_C"/>
      <Atom name="O1" type="t_O"/>
      <Atom name="C2" type="t_C"/>
    </Residue>
  </Residues>
  <NonbondedForce coulomb14scale="0.5" lj14scale="0.5">
    <Atom type="t_O" charge="0.0" sigma="0.30" epsilon="0.5"/>
    <Atom type="t_C" charge="0.0" sigma="0.35" epsilon="0.3"/>
    <Atom type="t_H" charge="0.0" sigma="0.25" epsilon="0.1"/>
  </NonbondedForce>
</ForceField>
"""


def test_patch_ff_updates_and_averages_shared_type(tmp_path):
    import xml.etree.ElementTree as ET
    xml_in = _write(tmp_path, MINI_XML, "ff.xml")
    # residue order is C O C (two carbons share type t_C -> charges averaged)
    resp_txt = tmp_path / "q.txt"
    resp_txt.write_text("# C O C\n0 0.20\n1 -0.50\n2 0.10\n")
    xml_out = tmp_path / "ff_out.xml"
    resp.patch_ff("DME", str(resp_txt), str(xml_in), str(xml_out))
    root = ET.parse(xml_out).getroot()
    nb = {a.get("type"): float(a.get("charge")) for a in root.findall("./NonbondedForce/Atom")}
    assert np.isclose(nb["t_O"], -0.50, atol=1e-4)
    assert np.isclose(nb["t_C"], 0.15, atol=1e-4)      # mean(0.20, 0.10)


def test_patch_ff_element_order_mismatch_raises(tmp_path):
    xml_in = _write(tmp_path, MINI_XML, "ff.xml")
    bad = tmp_path / "bad.txt"
    bad.write_text("# O C C\n0 -0.5\n1 0.2\n2 0.1\n")   # wrong element order
    with pytest.raises(SystemExit):
        resp.patch_ff("DME", str(bad), str(xml_in), str(tmp_path / 'o.xml'))


def test_engines_constant_lists_cli():
    assert resp.ENGINES == ("multiwfn", "pyscf", "pyscf-esp", "chelpg")
    # CLI parses without error
    import argparse
    with pytest.raises(SystemExit):
        resp.main(["--help"])


@pytest.mark.skipif(not resp.PYSCF_OK, reason="pyscf not installed")
def test_pyscf_water_smoke(tmp_path):
    """Tiny end-to-end: water RESP charges are physical (O negative, H positive)."""
    water = ("HETATM    1 O   MOL A   1       0.000   0.000   0.000  1.00  0.00           O\n"
             "HETATM    2 H   MOL A   1       0.757   0.586   0.000  1.00  0.00           H\n"
             "HETATM    3 H   MOL A   1      -0.757   0.586   0.000  1.00  0.00           H\nEND\n")
    pdb = _write(tmp_path, water, "h2o.pdb")
    res = resp.compute_charges(pdb=str(pdb), engine="pyscf", level="hf")
    q = res["charges"]
    assert q[0] < -0.4 and q[1] > 0.2 and abs(q.sum()) < 1e-6
