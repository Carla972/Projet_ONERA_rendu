
from pathlib import Path
import sys

# Dossier du projet
PROJECT_DIR = Path(__file__).resolve().parent.parent

# Dossier contenant les codes SRIM indépendants
SRIM_DIR = (
    PROJECT_DIR
    / "Code_complet"
    / "CODES_C"
    / "CODES_C"
    / "SRIM"
)

if str(SRIM_DIR) not in sys.path:
    sys.path.insert(0, str(SRIM_DIR))

import SRIM_ELDAR_cible_compound as srim


# Dossier des fichiers générés par l'application
GENERATED_DIR = (
    Path(__file__).resolve().parent
    / "data"
    / "SRIM"
    / "generated"
)


ION_Z = {
    "He": 2,
    "Li": 3,
    "Be": 4,
    "B": 5,
    "C": 6,
    "N": 7,
    "O": 8,
    "F": 9,
    "Ne": 10,
    "Na": 11,
    "Mg": 12,
    "Al": 13,
    "Si": 14,
}


def generate_srim_file(material, particle, ion=None):

    # Numéro atomique incident
    if particle == "proton":
        Zi = 1

    elif particle == "ion":
        Zi = ION_Z[ion]

    else:
        raise ValueError("Particule non prise en charge par SRIM.")

    # Génération du fichier .dat
    filepath = srim.generate_compound_dat(
        target=material,
        Zi=Zi,
        output_dir=GENERATED_DIR
    )

    return filepath
