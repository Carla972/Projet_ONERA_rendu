import numpy as np
from slowing_down import compute_continous_slowing_down


def read_nist_file(filepath, density_g_cm3):
    """
    Lit un fichier PSTAR (texte brut) et retourne les énergies et les dE/dx convertis en MeV/mm.

    Parameters:
    - filepath: str
        Chemin du fichier texte PSTAR.
    - density_g_cm3: float
        Densité du matériau en g/cm³.

    Returns:
    - energies: list of float
    - dedx_elec: list of float (MeV/mm)
    - dedx_nuc: list of float (MeV/mm)
    - dedx_total: list of float (MeV/mm)
    """
    energies = []
    dedx_elec = []
    dedx_nuc = []
    dedx_total = []

    with open(filepath, 'r') as f:
        lines = f.readlines()

    # On saute l'en-tête jusqu'à la première ligne de données numériques
    data_started = False
    for line in lines:
        # détecter les lignes numériques : commence par un chiffre ou un point
        if not data_started and (line.strip().startswith('1') or line.strip().startswith('0')):
            data_started = True
        
        if data_started:
            try:
                parts = line.strip().split()
                if len(parts) < 4:
                    continue  # ligne vide ou invalide
                energy = float(parts[0])
                elec = float(parts[1]) * density_g_cm3 / 10.0
                nuc = float(parts[2]) * density_g_cm3 / 10.0
                total = float(parts[3]) * density_g_cm3 / 10.0

                energies.append(energy)
                dedx_elec.append(elec)
                dedx_nuc.append(nuc)
                dedx_total.append(total)
            except ValueError:
                continue  # ignorer les lignes mal formatées

    return energies, dedx_elec, dedx_nuc, dedx_total

def compute_dose_profile(e_profile, range_profile, density_g_cm3, verbose=0):
    """
        Calcule le profil de dose et la dose totale déposée par une particule.

        Paramètres :
            range_profile : np.ndarray
                Profil de profondeur (en mm)
            e_profile : np.ndarray
                Profil d'énergie (en MeV)
            density_g_cm3 : float
                Densité du matériau en g/cm³ (défaut : aluminium = 2.7)    

        Retourne :
            range_mid_mm : np.ndarray
                Profondeur moyenne par pas (mm)
            dose_Gy_per_step : np.ndarray
                Dose déposée à chaque pas (Gy/cm²/particule)        
    """

    # Constantes
    MeV_to_J = 1.60218e-13  # 1 MeV = 1.60218e-13 Joules
    area_cm2 = 1.0          # Surface traversée = 1 cm²
    density_kg_cm3 = density_g_cm3 / 1000.0  # Conversion en kg/cm³

    # Calcul des pas d’épaisseur (mm), puis en cm
    dx_mm = np.diff(range_profile)
    dx_cm = dx_mm / 10.0

    # Approximation du dE/dx en MeV/cm
    dedx_cm = -np.diff(e_profile) / dx_cm

    # Énergie déposée à chaque pas (MeV) ≈ dE = dE/dx * dx
    dE_MeV = dedx_cm * dx_cm

    # Conversion en Joules
    dE_J = dE_MeV * MeV_to_J

    # Masse du volume traversé à chaque pas = volume * densité
    # Volume = surface (cm²) * épaisseur (cm)
    volume_cm3 = area_cm2 * dx_cm
    mass_kg = volume_cm3 * density_kg_cm3

    # Dose à chaque pas (J/kg) = dE / masse
    dose_Gy_per_step = dE_J / mass_kg

    if verbose == 1:
        # Dose totale déposée par une particule (somme de tous les pas)
        total_dose_Gy_per_particle = np.sum(dE_J[dose_Gy_per_step>0]) / np.sum(mass_kg[dose_Gy_per_step>0])
        print(f"Deposited dose : {total_dose_Gy_per_particle:.3e} Gy/cm²/particle")

        # Énergie déposée à chaque pas (Joules)
        dE_J_reconstructed = dose_Gy_per_step * mass_kg
        dE_MeV_reconstructed = dE_J_reconstructed / MeV_to_J

        # Énergie déposée totale
        total_E_MeV = np.sum(dE_MeV_reconstructed)
        print(f"Total deposited energy : {total_E_MeV:.3e} MeV")

    # Position moyenne (profondeur) pour chaque pas (en mm)
    range_mid_mm = 0.5 * (range_profile[:-1] + range_profile[1:])

    return range_mid_mm, dose_Gy_per_step