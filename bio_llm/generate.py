"""Candidate molecule generation."""

import random

from rdkit import Chem

from .chem import sanitize_mol
from .constants import SEED_SCAFFOLDS, SUBSTITUENTS
from .llm import generate_smiles_with_llm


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


def generate_random_candidates(num=50, seed=0):
    """Generate unique candidate SMILES strings via random substitutions."""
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


def generate_candidates(
    total=50,
    seed=42,
    use_llm=False,
    llm_model="",
    llm_count=25,
    llm_temperature=0.9,
    llm_top_p=0.95,
    llm_max_new_tokens=64,
    device="cpu",
):
    """Generate candidate SMILES, optionally mixing in LLM-generated ones."""
    results = []

    if use_llm and llm_model:
        scaffold = random.choice(SEED_SCAFFOLDS)
        llm_smiles = generate_smiles_with_llm(
            model_name=llm_model,
            scaffold_smiles=scaffold,
            num=min(llm_count, total),
            temperature=llm_temperature,
            top_p=llm_top_p,
            max_new_tokens=llm_max_new_tokens,
            device=device,
        )
        results.extend(llm_smiles)

    remaining = max(0, total - len(results))
    if remaining > 0:
        results.extend(generate_random_candidates(num=remaining, seed=seed))

    # Deduplicate while preserving order
    seen = set()
    uniq = []
    for smi in results:
        if smi in seen:
            continue
        seen.add(smi)
        uniq.append(smi)
    return uniq


__all__ = ["generate_candidates", "generate_random_candidates"]
