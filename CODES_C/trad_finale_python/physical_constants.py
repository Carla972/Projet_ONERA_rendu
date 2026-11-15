class PhysicalConstant:
    def __init__(self):
        # Masses des particules en MeV/c^2
        self.me = 0.510998910
        self.mp = 938.272013
        self.mn = 939.565346
        self.uma = 931.494028
        
        # Constantes fondamentales
        self.c = 2.99792458e10        # Vitesse de la lumière (cm/s)
        self.e_charge = 1.602176487e-19 # Charge élémentaire (C)
        self.Na = 6.02214179e23       # Nombre d'Avogadro (mol^-1)
        self.re = 2.8179402894e-13    # Rayon classique de l'électron (cm)
        self.alpha = 1.0 / 137.035999 # Constante de structure fine

        # Tables simplifiées des éléments (index = Z, de 0 à 92)
        # Format: (Symbole, Masse atomique A, Densité g/cm3, Potentiel moyen d'ionisation I en eV)
        self.elements_data = {
            1:  ("H",  1.00794,  0.00008988, 19.2),
            2:  ("He", 4.002602, 0.0001785,  41.8),
            6:  ("C",  12.0107,  2.267,      78.0),
            7:  ("N",  14.0067,  0.0012506,  82.0),
            8:  ("O",  15.9994,  0.001429,   95.0),
            13: ("Al", 26.9815386, 2.70,     166.0),
            14: ("Si", 28.0855,  2.329,      173.0),
            22: ("Ti", 47.867,   4.506,      233.0),
            26: ("Fe", 55.845,   7.874,      286.0),
            29: ("Cu", 63.546,   8.96,       322.0),
            32: ("Ge", 72.64,    5.323,      350.0),
            47: ("Ag", 107.8682, 10.49,      470.0),
            73: ("Ta", 180.94788, 16.69,     718.0),
            74: ("W",  183.84,   19.25,      727.0),
            79: ("Au", 196.966569, 19.30,    790.0),
            82: ("Pb", 207.2,    11.34,      823.0),
        }

    def get_symbol(self, Z):
        return self.elements_data.get(Z, ("Unknown", 0.0, 0.0, 0.0))[0]

    def get_A(self, Z):
        return self.elements_data.get(Z, ("Unknown", 0.0, 0.0, 0.0))[1]

    def get_rho(self, Z):
        return self.elements_data.get(Z, ("Unknown", 0.0, 0.0, 0.0))[2]

    def get_I(self, Z):
        return self.elements_data.get(Z, ("Unknown", 0.0, 0.0, 0.0))[3]

    def get_Z_from_symbol(self, symbol):
        for z, data in self.elements_data.items():
            if data[0].lower() == symbol.lower():
                return z
        return 0