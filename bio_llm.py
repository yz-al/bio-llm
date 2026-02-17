#!/usr/bin/env python3
"""Generate, filter, and dock small molecules using RDKit + AutoDock Vina.

This script:
- Generates ~50 candidate molecules by substituting small fragments onto a seed scaffold
- Filters by Lipinski Rule of Five
- Docks each candidate with AutoDock Vina (requires target.pdbqt)
- Ranks by docking score and prints the top 10
"""

import os
import random
import re
import subprocess
import tempfile
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski

SEED_SCAFFOLDS = [
    "c1ccccc1",  # benzene
    "n1ccccc1",  # pyridine
]

SUBSTITUENTS = [
    "[*]F",
    "[*]Cl",
    "[*]Br",
    "[*]C",
    "[*]CC",
    "[*]CO",
    "[*]OC",
    "[*]CN",
    "[*]C#N",
    "[*]C(=O)O",
    "[*]N",
    "[*]S(=O)(=O)C",
]

DEFAULT_BOX = {
    "center_x": 0.0,
    "center_y": 0.0,
    "center_z": 0.0,
    "size_x": 20.0,
    "size_y": 20.0,
    "size_z": 20.0,
}

TARGET_PDBQT = "target.pdbqt"
VINA_EXE = "vina"


def sanitize_mol(mol):
    try:
        Chem.SanitizeMol(mol)
        return mol
    except Exception:
        return None


def autodock_atom_type(atom):
    """Assign a simple AutoDock atom type based on element/aromaticity."""
    element = atom.GetSymbol()
    if atom.GetIsAromatic():
        if element == "C":
            return "A"
        if element == "N":
            return "NA"
        if element == "O":
            return "OA"
        if element == "S":
            return "SA"
    return element


def attach_substituent(base, substituent_smiles, rng):
    """Attach a substituent to a random hydrogen-bearing atom on the scaffold."""
    base = Chem.Mol(base)
    base_h = Chem.AddHs(base)
    candidates = [
        a.GetIdx()
        for a in base_h.GetAtoms()
        if a.GetAtomicNum() > 1 and any(n.GetAtomicNum() == 1 for n in a.GetNeighbors())
    ]
    if not candidates:
        return None

    anchor_idx = rng.choice(candidates)
    sub = Chem.MolFromSmiles(substituent_smiles)
    if sub is None:
        return None

    dummy_indices = [a.GetIdx() for a in sub.GetAtoms() if a.GetAtomicNum() == 0]
    if not dummy_indices:
        return None
    dummy_idx = dummy_indices[0]
    dummy_atom = sub.GetAtomWithIdx(dummy_idx)
    neighbors = dummy_atom.GetNeighbors()
    if not neighbors:
        return None
    neighbor_idx = neighbors[0].GetIdx()

    combined = Chem.CombineMols(base, sub)
    rw = Chem.RWMol(combined)
    offset = base.GetNumAtoms()
    rw.AddBond(anchor_idx, neighbor_idx + offset, Chem.BondType.SINGLE)
    rw.RemoveAtom(dummy_idx + offset)
    new_mol = rw.GetMol()
    return sanitize_mol(new_mol)


def generate_candidates(num=50, seed=0):
    """Generate a set of unique candidate SMILES strings."""
    rng = random.Random(seed)
    smiles_set = set()
    candidates = []
    attempts = 0
    max_attempts = num * 40

    while len(candidates) < num and attempts < max_attempts:
        base_smiles = rng.choice(SEED_SCAFFOLDS)
        mol = Chem.MolFromSmiles(base_smiles)
        if mol is None:
            attempts += 1
            continue

        n_subs = rng.choice([1, 1, 2])
        for _ in range(n_subs):
            sub = rng.choice(SUBSTITUENTS)
            mol = attach_substituent(mol, sub, rng)
            if mol is None:
                break

        if mol is None:
            attempts += 1
            continue

        smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        if smi in smiles_set:
            attempts += 1
            continue

        smiles_set.add(smi)
        candidates.append(smi)
        attempts += 1

    return candidates


def passes_lipinski(mol):
    """Return True if the molecule passes Lipinski Rule of Five."""
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    return mw <= 500 and logp <= 5 and hbd <= 5 and hba <= 10


def prepare_ligand_3d(smiles):
    """Generate a 3D conformation and assign Gasteiger charges."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    if AllChem.EmbedMolecule(mol, params) != 0:
        return None
    AllChem.UFFOptimizeMolecule(mol, maxIters=200)
    AllChem.ComputeGasteigerCharges(mol)
    return mol


def write_pdbqt(mol, path):
    """Write a simple PDBQT file with coordinates + charges."""
    conf = mol.GetConformer()
    lines = []
    for idx, atom in enumerate(mol.GetAtoms()):
        pos = conf.GetAtomPosition(idx)
        charge = 0.0
        if atom.HasProp("_GasteigerCharge"):
            try:
                charge = float(atom.GetProp("_GasteigerCharge"))
            except Exception:
                charge = 0.0
        element = atom.GetSymbol()
        atype = autodock_atom_type(atom)
        name = f"{element}{idx+1}"
        lines.append(
            "ATOM  {serial:5d} {name:<4s} LIG A   1    "
            "{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          "
            "{element:>2s} {charge:6.3f} {atype:>2s}".format(
                serial=idx + 1,
                name=name,
                x=pos.x,
                y=pos.y,
                z=pos.z,
                element=element,
                charge=charge,
                atype=atype,
            )
        )
    lines.append("END")
    Path(path).write_text("\n".join(lines) + "\n")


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


def main():
    if not Path(TARGET_PDBQT).exists():
        raise FileNotFoundError(f"Missing target file: {TARGET_PDBQT}")

    candidates = generate_candidates(num=50, seed=42)
    filtered = []
    for smi in candidates:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        mol = sanitize_mol(mol)
        if mol is None:
            continue
        if not passes_lipinski(mol):
            continue
        filtered.append(smi)

    results = []
    for smi in filtered:
        res = dock_molecule(smi)
        if res is not None:
            results.append(res)

    results.sort(key=lambda x: x["score"])

    print(f"Generated candidates: {len(candidates)}")
    print(f"Filtered (Lipinski + valid): {len(filtered)}")
    print(f"Docked: {len(results)}")
    print("\nTop 10 by docking score (lower is better):")
    print("SMILES\tScore\tMolWt\tLogP")
    for row in results[:10]:
        print(
            f"{row['smiles']}\t{row['score']:.3f}\t{row['mw']:.2f}\t{row['logp']:.2f}"
        )


if __name__ == "__main__":
    main()
