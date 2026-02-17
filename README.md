# bio-llm

Generate candidate molecules, filter with Lipinski rules, and dock using AutoDock Vina.

## Requirements
- Python 3.10+
- RDKit installed
- AutoDock Vina installed and available as `vina`
- Target receptor file: `target.pdbqt` in the project directory

## What it does
1. Starts from benzene/pyridine scaffolds.
2. Randomly attaches small substituents to generate ~50 molecules.
3. Filters by Lipinski Rule of Five.
4. Generates 3D conformers and writes temporary PDBQT ligands.
5. Runs Vina docking against `target.pdbqt`.
6. Ranks by docking score and prints the top 10 with MW and LogP.

## Run
```bash
python3 bio_llm.py
```

## Notes
- The docking box is set to a default center at `(0,0,0)` and size `(20,20,20)`.
- If your receptor is not centered at the origin, update the box values in `bio_llm.py`.
- The PDBQT writer is minimal but sufficient for Vina; for production, consider a full PDBQT pipeline.

## Output
The script prints:
- Total candidates generated
- Filtered valid molecules
- Docked molecules
- Top 10 SMILES ranked by docking score
