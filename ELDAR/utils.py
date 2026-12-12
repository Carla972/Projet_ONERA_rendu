import numpy as np
from slowing_down import compute_continous_slowing_down
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
ANALYTIC_MODULE_DIR = PROJECT_ROOT / "trad_finale_python"

if ANALYTIC_MODULE_DIR.exists() and str(ANALYTIC_MODULE_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYTIC_MODULE_DIR))

try:
    from electron_analytic_QG import ElectronAnalyticQG
    from physical_constants import PhysicalConstant
    from target_material import TargetMaterial
    from compound_target_material import CompoundTargetMaterial
    ANALYTIC_IMPORT_OK = True
    ANALYTIC_IMPORT_ERROR = None
except Exception as exc:
    ElectronAnalyticQG = None
    PhysicalConstant = None
    TargetMaterial = None
    CompoundTargetMaterial = None
    ANALYTIC_IMPORT_OK = False
    ANALYTIC_IMPORT_ERROR = str(exc)


COMPOUND_EXCITATION_EV = {
    "Air": 85.7,
    "Water": 75.0,
    "Teflon": 99.1,
    "Kapton": 79.6,
    "SiO2": 139.2,
}


class _FallbackPhysicalConstant:
    me = 0.51099895  # MeV/c^2


class _MaterialTargetWrapper:
    """Adaptateur cible compatible avec ElectronAnalyticQG."""

    def __init__(self, symbol, z_val, a_val, rho_g_cm3, i_ev, is_compound=False):
        self.symbol = symbol
        self._z = float(z_val)
        self._a = float(a_val)
        self._rho = float(rho_g_cm3)
        self._i = float(i_ev)
        self._is_compound = is_compound

    def get_rho(self):
        return self._rho

    def get_Z(self):
        return self._z

    def get_A(self):
        return self._a

    def get_Z_eff(self):
        return self._z

    def get_A_eff(self):
        return self._a

    def get_Z_over_A(self):
        return self._z / self._a if self._a > 0 else 0.5

    def get_I(self):
        return self._i

    def get_I_eff(self):
        return self._i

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

def build_analytic_target(material_row, material_type="Element"):
    symbol = material_row["Symbole"]
    rho = float(material_row["Densité"])
    z_val = float(material_row["Z"]) if pd.notna(material_row["Z"]) else 6.0
    a_col = material_row["A"] if "A" in material_row.index else None
    a_val = float(a_col) if a_col is not None and pd.notna(a_col) and float(a_col) > 0 else 2.0 * z_val

    if material_type == "Element":
        i_ev = 10.0 * z_val if z_val >= 13 else 12.0 * z_val
        if TargetMaterial is not None:
            try:
                return TargetMaterial(symbol=symbol, Z=z_val, A=a_val, rho=rho, I=i_ev)
            except TypeError:
                pass
        return _MaterialTargetWrapper(
            symbol=symbol, z_val=z_val, a_val=a_val, rho_g_cm3=rho, i_ev=i_ev, is_compound=False
        )

    i_ev = COMPOUND_EXCITATION_EV.get(symbol, 10.0 * z_val)
    if CompoundTargetMaterial is not None:
        try:
            return CompoundTargetMaterial(
                symbol=symbol, Z_eff=z_val, A_eff=a_val, rho=rho, I_eff=i_ev
            )
        except TypeError:
            pass
    return _MaterialTargetWrapper(
        symbol=symbol, z_val=z_val, a_val=a_val, rho_g_cm3=rho, i_ev=i_ev, is_compound=True
    )


def create_electron_analytic_model(material_row, material_type="Element"):
    if not ANALYTIC_IMPORT_OK or ElectronAnalyticQG is None:
        raise ImportError(
            f"Impossible d'importer le modèle analytique depuis '{ANALYTIC_MODULE_DIR}' : {ANALYTIC_IMPORT_ERROR}"
        )

    target = build_analytic_target(material_row, material_type=material_type)
    model = ElectronAnalyticQG(target)

    if not hasattr(model, "phy") or model.phy is None:
        model.phy = PhysicalConstant() if PhysicalConstant is not None else _FallbackPhysicalConstant()
    elif not hasattr(model.phy, "me"):
        model.phy.me = 0.51099895

    return model


def compute_electron_analytic_simulation(
    material_row,
    material_type,
    energy_mev,
    thickness_mm,
    n_energy_points=200,
    verbose=0,
):
    density_g_cm3 = float(material_row["Densité"])
    qg = create_electron_analytic_model(material_row, material_type=material_type)

    energies = np.logspace(-2, 2, n_energy_points)
    dedx_elec_mev_mm = [
        qg.stopping_power_mev_cm2_g(float(e)) * density_g_cm3 / 10.0
        for e in energies
    ]
    dedx_nuc_mev_mm = [0.0 for _ in energies]
    dedx_total_mev_mm = list(dedx_elec_mev_mm)

    e_final, e_profile, range_profile = compute_continous_slowing_down(
        energy_mev,
        thickness_mm,
        energies,
        dedx_elec_mev_mm,
    )

    range_mid_mm, dose_Gy_per_step = compute_dose_profile(
        e_profile,
        range_profile,
        density_g_cm3,
        verbose=verbose,
    )

    extra_metrics = {
        "csda_range_mm": qg.range_cm(energy_mev) * 10.0,
        "let_mev_cm": qg.let_mev_cm(energy_mev),
    }

    return (
        energies,
        dedx_elec_mev_mm,
        dedx_nuc_mev_mm,
        dedx_total_mev_mm,
        e_final,
        e_profile,
        range_profile,
        range_mid_mm,
        dose_Gy_per_step,
        extra_metrics,
    )