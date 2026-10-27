"""Traduction structurée de BASIC_FUNCTION_TEST.cc.

Le programme C++ original appelle electron_analytic_QG et des classes/données
qui ne sont pas incluses. Cette version traduit la grille profondeur/énergie/
angle et l'intégration angulaire, mais demande un objet dose_model possédant
range(...) et Dose(...). Aucun résultat physique n'est calculable sans ce modèle.
"""
from __future__ import annotations
import math
from pathlib import Path
from typing import Protocol

E_ELEC = [
    0.0001, 0.0002, 0.0003, 0.0004, 0.0005, 0.0006, 0.0007, 0.0008, 0.0009,
    0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01,
    0.014499, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06,
    0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.15, 0.2, 0.25,
    0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85,
    0.9, 0.95, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0
]
ANGLES_DEG = list(range(0, 91, 5))

class DoseModel(Protocol):
    def range(self, energy: float, target, flag: bool) -> float: ...
    def Dose(self, energy: float, depth: float, angle_deg: float, target) -> float: ...

def logarithmic_depths(n: int = 1000, rmin: float = 1e-7, rmax: float = 3.0):
    if n < 2 or rmin <= 0 or rmax <= rmin:
        raise ValueError("Il faut n >= 2 et 0 < rmin < rmax.")
    step = (math.log(rmax)-math.log(rmin))/(n-1)
    return [rmin*math.exp(i*step) for i in range(n)]

def calculate_dose_maps(target, dose_model: DoseModel, output_dir: str | Path = ".",
                        n_depth: int = 1000):
    """Produit les fichiers Al_E.map et Al_teta.map, comme le programme C++."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    depths = logarithmic_depths(n_depth)
    n_energy, n_angle = len(E_ELEC), len(ANGLES_DEG)
    dose_by_angle = [[[0.0 for _ in range(n_angle)] for _ in range(n_energy)]
                     for _ in range(n_depth)]
    dose_integrated = [[0.0 for _ in range(n_energy)] for _ in range(n_depth)]

    test_range = dose_model.range(E_ELEC[-1], target, True)
    print(f"Range electron 3 MeV: {test_range} g/cm^2")

    for i, depth in enumerate(depths):
        for j, energy in enumerate(E_ELEC):
            for k, angle in enumerate(ANGLES_DEG):
                radians = angle * math.pi / 180.0
                cosine = math.cos(radians)
                # Le C++ inclut 90 degrés ; cos(90°) est quasi nul en flottant.
                if abs(cosine) < 1e-12:
                    value = 0.0
                else:
                    value = dose_model.Dose(energy, depth/cosine, angle, target)/cosine
                dose_by_angle[i][j][k] = value
                dose_integrated[i][j] += (
                    0.25/4/3.1415 * value * math.sin(radians) * cosine * 5.0
                )

    with (output_dir / "Al_E.map").open("w", encoding="utf-8") as f:
        f.write("# Dose in Gray.cm2/e-; angles integrated; energies in MeV\n")
        f.write("# depth(g/cm^2) then one column per energy in E_ELEC\n")
        for depth, row in zip(depths, dose_integrated):
            f.write(f"{depth:.8e} " + " ".join(f"{v:.8e}" for v in row) + "\n")

    with (output_dir / "Al_teta.map").open("w", encoding="utf-8") as f:
        f.write("# Dose in Gray.cm2/e-; columns ordered energy then incidence angle\n")
        f.write("# depth(g/cm^2), followed by E_ELEC x ANGLES_DEG values\n")
        for depth, energy_rows in zip(depths, dose_by_angle):
            flattened = [v for row in energy_rows for v in row]
            f.write(f"{depth:.8e} " + " ".join(f"{v:.8e}" for v in flattened) + "\n")
    return depths, dose_integrated, dose_by_angle

if __name__ == "__main__":
    raise SystemExit(
        "Ce programme nécessite le modèle electron_analytic_QG et les données "
        "physiques du projet C++, absents des fichiers fournis. Importez "
        "calculate_dose_maps(...) et fournissez un dose_model compatible."
    )
