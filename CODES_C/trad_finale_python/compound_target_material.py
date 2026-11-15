import math
from physical_constants import PhysicalConstant
from target_material import TargetMaterial

class CompoundTargetMaterial:
    def __init__(self, name="Compound", rho=1.0, elements=None, proportions=None, by_weight=False):
        """
        elements : liste de symboles ou de Z (ex: ["Si", "O"] ou [14, 8])
        proportions : liste des proportions stœchiométriques (ex: [1, 2]) ou massiques
        by_weight : True si les proportions sont des fractions massiques, False si stœchiométriques
        """
        self.phy = PhysicalConstant()
        self.name = name
        self.rho = rho
        self.components = []
        self.weight_fractions = []
        self.atomic_fractions = []

        if elements and proportions and len(elements) == len(proportions):
            mats = [TargetMaterial(el) for el in elements]
            
            if not by_weight:
                # Calcul à partir des proportions atomiques / stœchiométriques
                total_atoms = sum(proportions)
                self.atomic_fractions = [p / total_atoms for p in proportions]
                molar_mass = sum(af * m.get_A() for af, m in zip(self.atomic_fractions, mats))
                self.weight_fractions = [(af * m.get_A()) / molar_mass for af, m in zip(self.atomic_fractions, mats)]
            else:
                # Calcul à partir des fractions massiques
                total_w = sum(proportions)
                self.weight_fractions = [p / total_w for p in proportions]
                inv_molar = sum(wf / m.get_A() for wf, m in zip(self.weight_fractions, mats))
                self.atomic_fractions = [(wf / m.get_A()) / inv_molar for wf, m in zip(self.weight_fractions, mats)]

            self.components = mats
            self._compute_effective_properties()

    def _compute_effective_properties(self):
        # Z effectif, A effectif et potentiel d'ionisation moyen (Règle de Bragg)
        self.Z_eff = sum(wf * m.get_Z() for wf, m in zip(self.weight_fractions, self.components))
        self.A_eff = sum(wf * m.get_A() for wf, m in zip(self.weight_fractions, self.components))
        self.Z_over_A = sum(wf * (m.get_Z() / m.get_A()) for wf, m in zip(self.weight_fractions, self.components))
        
        ln_I = sum(wf * (m.get_Z() / m.get_A()) * math.log(m.get_I()) for wf, m in zip(self.weight_fractions, self.components))
        self.I_eff = math.exp(ln_I / self.Z_over_A) if self.Z_over_A > 0 else 0.0

    def get_rho(self): return self.rho
    def get_Z_eff(self): return self.Z_eff
    def get_A_eff(self): return self.A_eff
    def get_Z_over_A(self): return self.Z_over_A
    def get_I_eff(self): return self.I_eff

    def print_info(self):
        print(" ------------------------------------------------------------")
        print(f" COMPOUND MATERIAL : {self.name} (rho = {self.rho} g/cm3)")
        print(f"   - Effective Z/A = {self.Z_over_A:.4f}")
        print(f"   - Mean Ioniz. I = {self.I_eff:.2f} eV")
        for m, wf, af in zip(self.components, self.weight_fractions, self.atomic_fractions):
            print(f"     * {m.get_symbol():<3} : Weight = {wf*100:6.2f}% | Atomic = {af*100:6.2f}%")
        print(" ------------------------------------------------------------")