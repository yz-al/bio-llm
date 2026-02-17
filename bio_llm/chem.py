"""RDKit helpers for molecule sanitization and property checks."""

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski


def sanitize_mol(mol):
    """Return a sanitized RDKit molecule or None if invalid."""
    try:
        Chem.SanitizeMol(mol)
        return mol
    except Exception:
        return None


def passes_lipinski(mol):
    """Return True if the molecule passes Lipinski Rule of Five."""
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    return mw <= 500 and logp <= 5 and hbd <= 5 and hba <= 10


def prepare_ligand_3d(smiles):
    """Generate a 3D conformer and assign Gasteiger charges."""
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


def write_pdbqt(mol, path):
    """Write a minimal PDBQT file suitable for Vina docking."""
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


__all__ = [
    "sanitize_mol",
    "passes_lipinski",
    "prepare_ligand_3d",
    "write_pdbqt",
]
