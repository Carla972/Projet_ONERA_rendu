from target_material import TargetMaterial
from compound_target_material import CompoundTargetMaterial
from electron_analytic_QG import ElectronAnalyticQG
from kinetic import Kinetic
from donnees import Donnees
from CODES_C.trad_finale_python.BASIC_FUNCTION import step_function, kronecker

#facteur 2

if __name__ == "__main__":
    # 1. Test Matériau Pur (Silicium)
    si = TargetMaterial("Si")
    si.print_info()

    # 2. Test Matériau Composite (Silice SiO2)
    sio2 = CompoundTargetMaterial("SiO2", rho=2.2, elements=["Si", "O"], proportions=[1, 2])
    sio2.print_info()

    # 3. Test Modèle Analytique Électron sur SiO2
    model_e = ElectronAnalyticQG(sio2)
    E_test = 1.0  # 1 MeV
    print(f"Électron de {E_test} MeV dans SiO2 :")
    print(f"  - Parcours CSDA : {model_e.range_cm(E_test):.4f} cm")
    print(f"  - LET           : {model_e.let_mev_cm(E_test):.4f} MeV/cm\n")

    # 4. Test Cinématique (Proton de 100 MeV)
    proton = Kinetic(T=100.0, Z=1, A=1, part="Proton")
    proton.print_info()

    # 5. Test Histogramme Donnees & Fonctions de base
    hist = Donnees(50, 0.1, 100.0, "MeV", "Log")
    print(f"Histogramme créé avec {hist.nbligne} bins. Step(5, 2) = {step_function(5, 2)}")