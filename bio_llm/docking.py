"""AutoDock Vina docking helpers."""

import re
import subprocess
import tempfile
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors

from .chem import prepare_ligand_3d, write_pdbqt
from .constants import DEFAULT_BOX, TARGET_PDBQT, VINA_EXE


def run_vina(ligand_pdbqt, target_pdbqt=TARGET_PDBQT):
    """Run AutoDock Vina and return the best docking score (kcal/mol)."""
    cmd = [
        VINA_EXE,
        "--receptor",
        target_pdbqt,
        "--ligand",
        ligand_pdbqt,
        "--center_x",
        str(DEFAULT_BOX["center_x"]),
        "--center_y",
        str(DEFAULT_BOX["center_y"]),
        "--center_z",
        str(DEFAULT_BOX["center_z"]),
        "--size_x",
        str(DEFAULT_BOX["size_x"]),
        "--size_y",
        str(DEFAULT_BOX["size_y"]),
        "--size_z",
        str(DEFAULT_BOX["size_z"]),
        "--num_modes",
        "1",
        "--exhaustiveness",
        "8",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    output = proc.stdout + "\n" + proc.stderr
    match = re.search(r"^\s*1\s+(-?\d+\.\d+)", output, re.MULTILINE)
    if not match:
        return None
    return float(match.group(1))


def dock_molecule(smiles):
    """Dock a SMILES molecule and return result metadata."""
    mol = prepare_ligand_3d(smiles)
    if mol is None:
        return None
    with tempfile.TemporaryDirectory() as tmpdir:
        ligand_path = Path(tmpdir) / "ligand.pdbqt"
        write_pdbqt(mol, ligand_path)
        score = run_vina(str(ligand_path))
        if score is None:
            return None
        mw = Descriptors.MolWt(Chem.MolFromSmiles(smiles))
        logp = Crippen.MolLogP(Chem.MolFromSmiles(smiles))
        return {
            "smiles": smiles,
            "score": score,
            "mw": mw,
            "logp": logp,
        }


__all__ = ["dock_molecule", "run_vina"]
