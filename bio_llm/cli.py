"""CLI entry point for molecule generation + docking."""

import argparse
from pathlib import Path

from rdkit import Chem

from .chem import passes_lipinski, sanitize_mol
from .constants import TARGET_PDBQT
from .docking import dock_molecule
from .generate import generate_candidates


def parse_args():
    parser = argparse.ArgumentParser(description="Generate, filter, and dock molecules.")
    parser.add_argument("--num", type=int, default=50, help="Total candidate molecules to generate.")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for generator.")
    parser.add_argument("--use-llm", action="store_true", help="Enable LLM-based generation.")
    parser.add_argument("--llm-model", default="", help="HuggingFace model name for SMILES generation.")
    parser.add_argument("--llm-count", type=int, default=25, help="Number of candidates to request from the LLM.")
    parser.add_argument("--llm-temperature", type=float, default=0.9)
    parser.add_argument("--llm-top-p", type=float, default=0.95)
    parser.add_argument("--llm-max-new-tokens", type=int, default=64)
    parser.add_argument("--llm-device", default="cpu", help="Device for LLM inference (cpu/cuda/mps).")
    return parser.parse_args()


def main():
    args = parse_args()

    if not Path(TARGET_PDBQT).exists():
        raise FileNotFoundError(f"Missing target file: {TARGET_PDBQT}")

    candidates = generate_candidates(
        total=args.num,
        seed=args.seed,
        use_llm=args.use_llm,
        llm_model=args.llm_model,
        llm_count=args.llm_count,
        llm_temperature=args.llm_temperature,
        llm_top_p=args.llm_top_p,
        llm_max_new_tokens=args.llm_max_new_tokens,
        device=args.llm_device,
    )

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
