"""Optional LLM-backed SMILES generation."""

import re

from rdkit import Chem

from .chem import sanitize_mol

SMILES_PATTERN = re.compile(r"[A-Za-z0-9@+\-\[\]\(\)=#\\/\.]+")


def _extract_smiles(text):
    """Extract candidate SMILES-like tokens from generated text."""
    if "SMILES" in text:
        text = text.split("SMILES")[-1]
    candidates = SMILES_PATTERN.findall(text)
    return [c for c in candidates if len(c) >= 5]


def _load_generator(model_name, device):
    try:
        from transformers import AutoModelForCausalLM, AutoTokenizer
    except Exception as exc:
        raise RuntimeError(
            "LLM generation requires transformers. Install with: pip install transformers"
        ) from exc

    tokenizer = AutoTokenizer.from_pretrained(model_name)
    model = AutoModelForCausalLM.from_pretrained(model_name)
    model.to(device)
    return tokenizer, model


def generate_smiles_with_llm(
    model_name,
    scaffold_smiles,
    num=25,
    max_attempts=200,
    temperature=0.9,
    top_p=0.95,
    max_new_tokens=64,
    device="cpu",
):
    """Generate SMILES strings using a causal LLM model."""
    tokenizer, model = _load_generator(model_name, device)
    scaffold_mol = Chem.MolFromSmiles(scaffold_smiles) if scaffold_smiles else None

    smiles = []
    seen = set()
    attempts = 0

    while len(smiles) < num and attempts < max_attempts:
        prompt = (
            f"Generate one valid SMILES that contains scaffold {scaffold_smiles}. "
            "SMILES:"
        )
        inputs = tokenizer(prompt, return_tensors="pt").to(model.device)
        outputs = model.generate(
            **inputs,
            do_sample=True,
            temperature=temperature,
            top_p=top_p,
            max_new_tokens=max_new_tokens,
            pad_token_id=tokenizer.eos_token_id,
        )
        text = tokenizer.decode(outputs[0], skip_special_tokens=True)
        for candidate in _extract_smiles(text):
            mol = Chem.MolFromSmiles(candidate)
            mol = sanitize_mol(mol) if mol is not None else None
            if mol is None:
                continue
            if scaffold_mol is not None and not mol.HasSubstructMatch(scaffold_mol):
                continue
            smi = Chem.MolToSmiles(mol, isomericSmiles=True)
            if smi in seen:
                continue
            seen.add(smi)
            smiles.append(smi)
            if len(smiles) >= num:
                break
        attempts += 1

    return smiles


__all__ = ["generate_smiles_with_llm"]
