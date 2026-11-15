import math
from physical_constants import PhysicalConstant
from target_material import TargetMaterial
from compound_target_material import CompoundTargetMaterial

class ElectronAnalyticQG:
    def __init__(self, target):
        self.phy = PhysicalConstant()
        self.target = target
        self.rho = target.get_rho()
        
        if isinstance(target, TargetMaterial):
            self.Z = target.get_Z()
            self.A = target.get_A()
            self.Z_over_A = self.Z / self.A
            self.I = target.get_I()
        elif isinstance(target, CompoundTargetMaterial):
            self.Z = target.get_Z_eff()
            self.A = target.get_A_eff()
            self.Z_over_A = target.get_Z_over_A()
            self.I = target.get_I_eff()

    def range_csda_gcm2(self, E_MeV):
        """Parcours CSDA approximatif en g/cm^2 (formule semi-empirique de Tabata / Weber)"""
        if E_MeV <= 0:
            return 0.0
        a1 = 0.2335 * self.A / (self.Z ** 1.209)
        a2 = 1.78e-4 * self.Z
        a3 = 0.9891 - 3.01e-4 * self.Z
        a4 = 1.468 - 1.180e-2 * self.Z
        a5 = 1.232 / (self.Z ** 0.109)
        
        tau = E_MeV / self.phy.me
        r_ex = a1 * ((math.log(1.0 + a2 * tau) / a2) - (a3 * tau / (1.0 + a4 * (tau ** a5))))
        return max(r_ex, 0.0)

    def range_cm(self, E_MeV):
        """Parcours en cm"""
        return self.range_csda_gcm2(E_MeV) / self.rho if self.rho > 0 else 0.0

    def stopping_power_mev_cm2_g(self, E_MeV):
        """Pouvoir d'arrêt collisionnel massique (Bethe-Bloch électron) en MeV.cm^2/g"""
        if E_MeV <= 1e-4:
            return 0.0
        tau = E_MeV / self.phy.me
        gamma = tau + 1.0
        beta2 = 1.0 - 1.0 / (gamma * gamma)
        I_MeV = self.I * 1e-6

        F_tau = (1.0 - beta2) * (1.0 + (tau * tau) / 8.0 - (2.0 * tau + 1.0) * math.log(2.0))
        term_log = math.log((tau * tau * (tau + 2.0)) / (2.0 * (I_MeV / self.phy.me) ** 2)) + F_tau
        
        K = 0.153536  # Constante Bethe en MeV.cm^2/g
        dedx = K * self.Z_over_A * (1.0 / beta2) * term_log
        return max(dedx, 0.0)

    def let_mev_cm(self, E_MeV):
        """Transfert d'Énergie Linéique (LET) en MeV/cm"""
        return self.stopping_power_mev_cm2_g(E_MeV) * self.rho