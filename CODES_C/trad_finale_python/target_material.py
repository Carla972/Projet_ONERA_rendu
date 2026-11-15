from physical_constants import PhysicalConstant

class TargetMaterial:
    def __init__(self, identifier=14, rho=None):
        self.phy = PhysicalConstant()
        
        if isinstance(identifier, str):
            self.symbol = identifier
            self.Z = self.phy.get_Z_from_symbol(identifier)
        else:
            self.Z = int(identifier)
            self.symbol = self.phy.get_symbol(self.Z)

        self.A = self.phy.get_A(self.Z)
        self.rho = rho if rho is not None else self.phy.get_rho(self.Z)
        self.I = self.phy.get_I(self.Z)  # En eV
        
        # Densité atomique (atomes / cm^3)
        self.N_at = (self.rho * self.phy.Na / self.A) if self.A > 0 else 0.0
        # Densité électronique (électrons / cm^3)
        self.N_el = self.N_at * self.Z

    def get_Z(self): return self.Z
    def get_A(self): return self.A
    def get_rho(self): return self.rho
    def get_I(self): return self.I
    def get_symbol(self): return self.symbol
    def get_N_at(self): return self.N_at
    def get_N_el(self): return self.N_el

    def print_info(self):
        print(" ------------------------------------------------------------")
        print(f" TARGET MATERIAL : {self.symbol} (Z = {self.Z}, A = {self.A:.3f})")
        print(f"   - Density rho   = {self.rho} g/cm3")
        print(f"   - Ionization I  = {self.I} eV")
        print(f"   - Atomic dens.  = {self.N_at:.4e} at/cm3")
        print(" ------------------------------------------------------------")