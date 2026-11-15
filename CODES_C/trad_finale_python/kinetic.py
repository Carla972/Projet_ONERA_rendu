import math
from physical_constants import PhysicalConstant

class Kinetic:
    def __init__(self, T=0.0, Z=0, A=0, part=""):
        self.phy = PhysicalConstant()
        self.set_particle_properties(T, Z, A, part)

    def set_particle_properties(self, T, Z, A, part):
        self.T = T
        self.Z = Z
        self.A = A
        self.part = part
        
        if self.A == 0:
            self.M = self.phy.me
        else:
            self.M = (self.A - self.Z) * self.phy.mn + self.Z * self.phy.mp
            
        self.E = self.T + self.M
        self.gamma = (self.T / self.M) + 1.0 if self.M > 0 else 1.0
        val = 1.0 - (1.0 / (self.gamma * self.gamma))
        self.beta = math.sqrt(max(val, 0.0))
        self.v = self.beta * self.phy.c

    def set_T(self, T): self.set_particle_properties(T, self.Z, self.A, self.part)
    def set_A(self, A): self.set_particle_properties(self.T, self.Z, A, self.part)
    def set_Z(self, Z): self.set_particle_properties(self.T, Z, self.A, self.part)
    def set_part(self, part): self.part = part

    def get_Z(self): return self.Z
    def get_A(self): return self.A
    def get_T(self): return self.T
    def get_M(self): return self.M
    def get_beta(self): return self.beta
    def get_v(self): return self.v

    def print_info(self):
        print(" ------------------------------------------------------------")
        print("                KINETIC of INCIDENT PARTICLE")
        print(f"    - Incident particle : {self.part}   Z = {self.Z}   A = {self.A}   M = {self.M:.4f} MeV")
        print(f"    - Kinetic energy    T    = {self.T} MeV")
        print(f"    - Total   energy    E    = {self.E:.4f} MeV")
        print(f"    -                  gamma = {self.gamma:.6f} SU")
        print(f"    -                  beta  = {self.beta:.6f} SU")
        print(f"    - Incident speed   v     = {self.v:.4e} cm/s")
        print(" ------------------------------------------------------------")