"""Project-wide constants."""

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
