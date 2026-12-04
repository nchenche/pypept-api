"""MD-preparation check of the 3D output with tleap (AmberTools) and pdb2gmx (GROMACS).

Builds peptides through `prepare_hydrogens` + ETKDG + `finalize_output_mol` (the job pipeline without
the job), writes the PDBs and runs both tools. Needs Mongo `pepedit` and the conda envs `ambertools` and
`molecular-dynamics`. Run from the repository root:
    /home/nche/.virtualenvs/pypept-api/bin/python docs/dev/work/improvement-hydrogenation-handling/probe_md_tools.py

Results 2026-12-04 after step 2 (`4a8e971`), plan finding #16:
- K-D-E-H-R-W protonated + H: tleap fails only on TRP HD2 (CD1/CD2 swap, finding #17);
  pdb2gmx amber99sb-ildn fails on LYS HB3 (GROMACS port uses HB1/HB2, finding #18).
- K-D-E-H-R-W protonated, no H: pdb2gmx OK (but TRP ring bonded by swapped names); tleap fails on TRP.
- 20 natural residues + H: tleap creates ASN HD23, GLN HE23, TRP HD2 (findings #17, #19).
After step 3: 20 natural residues + H: tleap creates only TRP HD2 (finding #17); the rest unchanged.
After step 4 (pypeptdb `d98294f`, TRP CD1/CD2): tleap OK with no new atoms on all four PDBs; pdb2gmx OK
with no H, and with H it stops on HB3 (finding #18) but `pdb2gmx -ignh` writes both topologies.
"""
import logging
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from app.lib.conformer import get_molecule
from app.lib.hydrogens import finalize_output_mol, prepare_hydrogens

logging.disable(logging.CRITICAL)
CASES = {"KDEHRW": "K-D-E-H-R-W", "all20": "A-C-D-E-F-G-H-I-K-L-M-N-P-Q-R-S-T-V-W-Y"}


def build(biln: str, *, protonated: bool) -> Chem.Mol:
    rd, _, _ = get_molecule(biln)
    mol, _ = prepare_hydrogens(rd, is_protonated=protonated)
    params = AllChem.ETKDGv3()
    params.randomSeed, params.useRandomCoords = 3, True
    assert AllChem.EmbedMolecule(mol, params) == 0, biln
    AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    return mol


def tleap(pdb: Path) -> str:
    leap_in = pdb.with_suffix(".leap.in")
    leap_in.write_text(f"source leaprc.protein.ff14SB\nm = loadpdb {pdb}\n"
                       f"saveamberparm m {pdb.with_suffix('.prmtop')} {pdb.with_suffix('.inpcrd')}\nquit\n")
    out = subprocess.run(["conda", "run", "-n", "ambertools", "tleap", "-f", str(leap_in)],
                         capture_output=True, text=True).stdout
    created = sorted({ln.split("named:")[1].strip() for ln in out.splitlines() if "Created a new atom" in ln})
    ok = pdb.with_suffix(".prmtop").exists() and pdb.with_suffix(".prmtop").stat().st_size > 0
    return f"tleap {'OK' if ok else 'FAIL'}" + (f"; new atoms: {created}" if created else "")


def pdb2gmx(pdb: Path) -> str:
    out = subprocess.run(["conda", "run", "-n", "molecular-dynamics", "gmx", "pdb2gmx", "-f", str(pdb),
                          "-o", str(pdb.with_suffix(".gro")), "-p", str(pdb.with_suffix(".top")),
                          "-i", str(pdb.with_suffix(".itp")), "-ff", "amber99sb-ildn", "-water", "none"],
                         capture_output=True, text=True)
    text = out.stdout + out.stderr
    fatal = text.split("Fatal error:")[1].strip().splitlines()[0] if "Fatal error:" in text else ""
    return f"pdb2gmx {'OK' if out.returncode == 0 else 'FAIL'}" + (f": {fatal}" if fatal else "")


def main() -> None:
    work = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="mdcheck_"))
    work.mkdir(parents=True, exist_ok=True)
    for name, biln in CASES.items():
        mol = build(biln, protonated=True)
        for no_h in (False, True):
            pdb = work / f"{name}_{'noH' if no_h else 'H'}.pdb"
            pdb.write_text(Chem.MolToPDBBlock(finalize_output_mol(Chem.Mol(mol), no_hydrogens=no_h)))
            print(f"{pdb.name}: {tleap(pdb)} | {pdb2gmx(pdb)}")
    print(f"files in {work}")


if __name__ == "__main__":
    main()
