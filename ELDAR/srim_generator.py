
from pathlib import Path
import sys
import numpy as np
import math

# Dossier du projet
PROJECT_DIR = Path(__file__).resolve().parent.parent

# Dossier contenant les codes SRIM indépendants
SRIM_DIR = (
    PROJECT_DIR
    / "CODES_C"
    / "SRIM"
)

if str(SRIM_DIR) not in sys.path:
    sys.path.insert(0, str(SRIM_DIR))

import SRIM_ELDAR_cible_compound as srim_compound
import SRIM_ELDAR_cible_simple as srim_simple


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



def generate_srim_file(
    material,
    material_type,
    Z_target,
    particle,
    ion=None,
    N=1000,
    Emin=1e-3,
    Emax=100
):

    # Numéro atomique de la particule incidente
    if particle == "proton":
        Zi = 1

    elif particle == "ion":
        if ion not in ION_Z:
            raise ValueError(f"Ion inconnu : {ion}")
        Zi = ION_Z[ion]

    else:
        raise ValueError("Particule non prise en charge par SRIM.")

    GENERATED_DIR.mkdir(parents=True, exist_ok=True)

    # Nom du fichier : on distingue aussi la particule incidente
    projectile = ion if particle == "ion" else "Proton"
    filepath = GENERATED_DIR / f"{material}_{projectile}.dat"

    # Gamme d'énergie
    energies = np.logspace(
        math.log10(Emin),
        math.log10(Emax),
        N
    )

    # -----------------------------------------
    # CAS 1 : ELEMENT
    # -----------------------------------------

    if material_type == "Element":

        if Z_target is None:
            raise ValueError("Le numéro atomique de la cible est nécessaire.")

        with open(filepath, "w", encoding="utf-8") as f:

            f.write(f"{projectile} in {material}\n\n")
            f.write("Kinetic   Electron  Nuclear   Total\n")
            f.write("Energy    Stp. Pow. Stp. Pow. Stp. Pow.\n")
            f.write("MeV       MeV cm2/g MeV cm2/g MeV cm2/g\n\n")

            for E in energies:

                if Zi == 1:
                    dedx_elec = srim_simple.TRIM85_stop_h(
                        E, Z_target
                    )
                else:
                    dedx_elec = srim_simple.TRIM85_stop_ion(
                        E, Zi, Z_target
                    )

                dedx_nuc = srim_simple.TRIM85_stop_nucl_ion(
                    E, Zi, Z_target
                )

                # Les fonctions actuelles renvoient des valeurs
                # en MeV.cm2/mg : conversion vers MeV.cm2/g
                dedx_elec *= 1000
                dedx_nuc *= 1000

                dedx_total = dedx_elec + dedx_nuc

                f.write(
                    f"{E:.6e} "
                    f"{dedx_elec:.6e} "
                    f"{dedx_nuc:.6e} "
                    f"{dedx_total:.6e}\n"
                )

    # -----------------------------------------
    # CAS 2 : COMPOUND
    # -----------------------------------------

    elif material_type == "Compound":

        filepath = srim_compound.generate_compound_dat(
            target=material,
            Zi=Zi,
            output_dir=GENERATED_DIR,
            N=N,
            Emin=Emin,
            Emax=Emax
        )

    else:
        raise ValueError(
            f"Type de matériau inconnu : {material_type}"
        )

    return filepath

