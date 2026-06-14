# RESP / ESP atomic charges (`resp.py`)

Multi-engine fitted-electrostatic-potential charges for FFBuilder. One module,
several interchangeable engines, plus implicit-solvent / RESP2 support and an
OPLS force-field charge-patcher.

## Engines

| `--engine`  | method | needs | notes |
|-------------|--------|-------|-------|
| `multiwfn`  | **canonical 2-stage RESP** via [Multiwfn](http://sobereva.com/multiwfn) (main 7→18→1) | Multiwfn binary + pyscf (for the wavefunction) | **gold-standard reference**; recommended for production charges |
| `pyscf`     | native 2-stage RESP (MK grid + hyperbolic restraint a1=5e-4/a2=1e-3, b=0.1; canonical stage-2 refits aliphatic C + equivalent H) | pyscf only | self-contained, no external program |
| `pyscf-esp` | single-stage MK ESP (no restraint, no equivalence) | pyscf | quick/diagnostic |
| `chelpg`    | single-stage CHELPG cubic-grid ESP | pyscf | the original FFBuilder method (`RESP_Workflow.calculate_real_resp`), kept for reproducibility |

The 2-stage procedure follows Bayly, Cieplak, Cornell, Kollman, *J. Phys. Chem.*
**97**, 10269 (1993): stage 1 weakly restrains non-H charges (a=0.0005) with no
equivalence; stage 2 strongly restrains (a=0.001) and refits only the aliphatic
carbons bearing CH2/CH3 hydrogens together with those (equivalenced) hydrogens.

## QM level

| `--level` | geometry / ESP | when |
|-----------|----------------|------|
| `hf`  | HF/6-31G\*                  | classic AMBER/GAFF RESP level — use for GAFF/OPLS compatibility |
| `dft` | B3LYP/6-311G\*\* (+D3BJ)    | Sobereva-441 recommended — better polarity |

## Solvent / RESP2

Add `--pcm EPS` to run in an implicit solvent (e.g. `--pcm 7.2` for a glyme/ether
medium). `--resp2 0.5` returns **RESP2(0.5)** = ½·q(gas) + ½·q(PCM), the
recommended charge for condensed-phase non-polarizable MD
([Sobereva 531](http://sobereva.com/531)). For **polarizable** force fields use
gas-phase (no PCM) — the environment polarization is handled by the explicit
polarizable terms.

## Usage

```bash
# canonical RESP at the recommended DFT level, RESP2(0.5) for a glyme-like medium
python resp.py F6DEE.pdb --engine multiwfn --level dft --pcm 7.2 --resp2 0.5 -o F6DEE_resp.txt

# self-contained native 2-stage RESP at the classic level, with geometry opt
python resp.py F6DEE.pdb --engine pyscf --level hf --opt

# a charged species
python resp.py FSI.pdb --engine multiwfn --charge -1

# run Multiwfn directly on an existing wavefunction (Gaussian/ORCA/pyscf molden)
python resp.py mol.molden --engine multiwfn

# patch fitted charges into an OPLS xml (per-type, averaged, element-order checked)
python resp.py --patch F3D F6DEE_resp.txt opls_solvent.xml opls_solvent_resp.xml
```

API:

```python
from resp import compute_charges, patch_ff
res = compute_charges("F6DEE.pdb", engine="multiwfn", level="dft",
                      pcm_eps=7.2, resp2_delta=0.5)
res["elements"], res["charges"]          # per-atom
```

## Installing Multiwfn

Download the no-GUI Linux build and point the engine at it:

```bash
curl -LO http://sobereva.com/multiwfn/misc/Multiwfn_2026.6.2_bin_Linux_noGUI.zip
unzip Multiwfn_2026.6.2_bin_Linux_noGUI.zip
export MULTIWFN_BIN=$PWD/Multiwfn_2026.6.2_bin_Linux_noGUI/Multiwfn_noGUI
export OMP_STACKSIZE=200M       # Multiwfn needs a large OpenMP stack
```

`resp.py` finds the binary via `--multiwfn`, `$MULTIWFN_BIN`, or `Multiwfn`/`Multiwfn_noGUI` on `PATH`.

## Validation: `pyscf` engine vs `multiwfn` (canonical)

F6DEE, identical HF/6-31G\* geometry, same molecule:

| group | `pyscf` (native) | `multiwfn` (canonical) | Δ |
|-------|------------------|------------------------|---|
| ether O (mean)   | −0.286 | −0.329 | 0.043 |
| C–F (mean)       | −0.220 | −0.228 | 0.008 |
| O–CH₂ carbon     |  +0.06 |  +0.15 | 0.09 |

The engines **agree to ~0.01–0.04 e on the polar atoms** (ether-O, F) that govern
Li⁺ solvation, and both correctly differ from the LigParGen/CM1A charges used by
the web pipeline (which under-polarizes C–F to −0.16 and over-polarizes ether-O to
−0.38, flattening fluorination). They diverge by up to ~0.1 e on **buried aliphatic
carbons**, whose ESP fit is intrinsically ill-determined; for those the canonical
`multiwfn` engine is preferred. The residual ether-O difference is a known
consequence of different MK grid-point placement (cf. Multiwfn vs Antechamber,
[Sobereva 516](http://sobereva.com/516)) and does not shrink with grid density.

**Recommendation:** use `--engine multiwfn` for production force-field charges;
use `--engine pyscf` when Multiwfn is unavailable (it is faithful on the polar
atoms that matter most).

## Citation

If you use the `multiwfn` engine, cite Multiwfn:
Tian Lu, Feiwu Chen, *J. Comput. Chem.* **33**, 580 (2012);
Tian Lu, *J. Chem. Phys.* **161**, 082503 (2024).
