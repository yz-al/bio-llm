# bio-llm

Generate candidate molecules, filter with Lipinski rules, and dock using AutoDock Vina.

## Requirements
- Python 3.10+
- RDKit installed
- AutoDock Vina installed and available as `vina`
- Target receptor file: `target.pdbqt` in the project directory

Optional (for LLM-based generation):
- `transformers`

## What it does
1. Starts from benzene/pyridine scaffolds.
2. Randomly attaches small substituents to generate ~50 molecules.
3. Filters by Lipinski Rule of Five.
4. Generates 3D conformers and writes temporary PDBQT ligands.
5. Runs Vina docking against `target.pdbqt`.
6. Ranks by docking score and prints the top 10 with MW and LogP.

## Run (default, no LLM)
```bash
python3 bio_llm.py
```

## Run with an LLM (SMILES generation)
This adds an LLM-based SMILES generator and blends it with the random generator.

```bash
python3 bio_llm.py --use-llm --llm-model ncfrey/ChemGPT-4.7M
```

Other SMILES-generating models that work with `transformers` include:
- `ncfrey/ChemGPT-4.7M`
- `jonghyunlee/MolGPT_pretrained-by-ZINC15`

BioGPT is a biomedical text model (not specifically a SMILES generator), but you can try it if you want the LLM to propose chemistry ideas.

### LLM options
- `--llm-count` (default 25)
- `--llm-temperature` (default 0.9)
- `--llm-top-p` (default 0.95)
- `--llm-max-new-tokens` (default 64)
- `--llm-device` (cpu/cuda/mps)

## Notes
- The docking box is set to a default center at `(0,0,0)` and size `(20,20,20)`.
- If your receptor is not centered at the origin, update the box values in `bio_llm/constants.py`.
- The PDBQT writer is minimal but sufficient for Vina; for production, consider a full PDBQT pipeline.

## Output
The script prints:
- Total candidates generated
- Filtered valid molecules
- Docked molecules
- Top 10 SMILES ranked by docking score
