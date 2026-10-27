"""Traduction Python des calculs principaux de electron_analytic_QG.cc.

Les méthodes de portée, dérivée, portée inverse, Compton et Bethe-Heitler
reprennent les formules C++ fournies. Les variantes de dose/transmission
reposant sur des classes et tableaux externes non fournis sont signalées.
"""
from __future__ import annotations
import math
from physical_constant import (
    PhysicalConstant, Elec_range_coeff_power_QG, Elec_range_coeff_mult_QG,
    WeberModelLimit, RangeLimit_Al
)

def _z_ro(material):
    """Accepte target_material (get_Z/get_Ro) ou CompoundTargetMaterial."""
    if hasattr(material, "get_Z"):
        z = material.get_Z()
    else:
        z = getattr(material, "MoyenneZ")
    if hasattr(material, "get_Ro"):
        ro = material.get_Ro()
    else:
        ro = getattr(material, "Ro_comp")
    return float(z), float(ro)

class ElectronAnalyticQG:
    def __init__(self):
        self.phys = PhysicalConstant()

    @staticmethod
    def Get_P_LowEnergy(Z, E):
        return (1.772*math.exp(-(0.04*Z)**(2/3)) - 0.12)*E/0.002 + 1.6

    @staticmethod
    def Get_Q(Z, E):
        return -0.0022*Z + 1.44

    @staticmethod
    def Get_P(Z):
        # En C++, (2 / 3) est une division entière car les deux opérandes sont entiers.
        return 1.1 + 1.772*math.exp(-((0.04*Z)**(2//3)))

    @staticmethod
    def Weber_range_(Z, w, ro, gcm2=True):
        A = 1.06*Z**(-0.38)+0.18
        B = 0.22*Z**(-0.055)+0.78
        C = 1.10*Z**0.29+0.21
        R = A*w*(1-B/(1+C*w))
        return R if gcm2 else R/ro*1e4

    def Weber_range(self, w, material, gcm2=True):
        z, ro = _z_ro(material)
        return self.Weber_range_(z, w, ro, gcm2)

    def _range_parameters(self, Z, ro):
        if not 1 <= int(Z) <= len(Elec_range_coeff_power_QG):
            raise ValueError("Z doit être compris entre 1 et 92.")
        F = Elec_range_coeff_power_QG[int(Z)-1]
        G = Elec_range_coeff_mult_QG[int(Z)-1]
        wo, low, s = WeberModelLimit, 3e-6, 0.7
        Ral = RangeLimit_Al
        r0 = self.Weber_range_(Z, wo, ro, True)
        denom = r0/Ral/G - 1
        if denom <= 0:
            raise ValueError("Paramètres de portée invalides : puissance non réelle.")
        Er = wo/(denom**(1/F))
        D = r0/(wo+Er)**F
        ww = low/3
        sigma = D*(low+Er)**F/(1-math.exp(-(low/ww)**s))
        return F, wo, low, ww, s, Er, D, sigma

    def D_range_DE_Z(self, Z, w, ro, gcm2=True):
        F, wo, low, ww, s, Er, D, sigma = self._range_parameters(Z, ro)
        A = 1.06*Z**(-0.38)+0.18
        B = 0.22*Z**(-0.055)+0.78
        C = 1.10*Z**0.29+0.21
        if w >= wo:
            dr = A*(1-B/(1+C*w))+A*w*C*B/(1+C*w)**2
        elif w >= low:
            dr = D*F*(w+Er)**(F-1)
        else:
            dr = sigma*s*w**(s-1)/ww**s*math.exp(-(w/ww)**s) if w > 0 else 0.0
        return dr if gcm2 else dr/ro*1e4

    def D_range_DE(self, w, material, gcm2=True):
        z, ro = _z_ro(material)
        return self.D_range_DE_Z(int(z), w, ro, gcm2)

    def range_Z(self, Z, w, ro, gcm2=True):
        F, wo, low, ww, s, Er, D, sigma = self._range_parameters(Z, ro)
        if w >= wo:
            r = self.Weber_range_(Z, w, ro, True)
        elif w >= low:
            r = D*(w+Er)**F
        else:
            r = sigma*(1-math.exp(-(max(w,0)/ww)**s))
        return r if gcm2 else r/ro*1e4

    def range_(self, Z, w, ro, gcm2=True):
        return self.range_Z(Z,w,ro,gcm2)

    def range(self, w, material, gcm2=True):
        z, ro = _z_ro(material)
        return self.range_Z(int(z), w, ro, gcm2)

    def Er(self, Z_or_material, ro=None):
        if ro is None:
            Z_or_material, ro = _z_ro(Z_or_material)
        Z = int(Z_or_material)
        F = Elec_range_coeff_power_QG[Z-1]
        wo = WeberModelLimit
        denom = self.Weber_range_(Z, wo, ro, True)/RangeLimit_Al/Elec_range_coeff_mult_QG[Z-1]-1
        if denom <= 0:
            raise ValueError("Paramètres de portée invalides.")
        return wo/denom**(1/F)

    def rangeInverse_Z(self, Z, R, ro, gcm2=True):
        F, wo, low, ww, s, Er, D, sigma = self._range_parameters(Z, ro)
        RR = R if gcm2 else R*ro/1e4
        r_hi = self.Weber_range_(Z, wo, ro, True)
        r_low = self.range_Z(Z, low, ro, True)
        if RR >= r_hi:
            A = 1.06*Z**(-0.38)+0.18
            B = 0.22*Z**(-0.055)+0.78
            C = 1.10*Z**0.29+0.21
            a, b, c = A*C, A*(1-B)-RR*C, -RR
            delta = b*b-4*a*c
            return (-b+math.sqrt(delta))/(2*a)
        if RR > r_low:
            return (RR/D)**(1/F)-Er
        if RR < 0 or RR >= sigma:
            if RR == 0: return 0.0
            raise ValueError("La portée demandée est hors du domaine du modèle basse énergie.")
        return ww*(-math.log(1-RR/sigma))**(1/s)

    def rangeInverse(self, R, material, gcm2=True):
        z, ro = _z_ro(material)
        return self.rangeInverse_Z(int(z), R, ro, gcm2)

    def Compton_TdeTeta(self, teta, Eo):
        alpha=Eo/self.phys.me
        return Eo-Eo/(1+alpha*(1-math.cos(teta)))

    def Compton_dTsurTeta(self, teta, Eo):
        alpha=Eo/self.phys.me
        return alpha*Eo*math.sin(teta)/(1+alpha*(1-math.cos(teta)))**2

    def Compton_dsigma_dteta(self, teta, Eo):
        ro2=7.940775e-26
        alpha=Eo/self.phys.me
        epsilon=1/(1+alpha*(1-math.cos(teta)))
        return 2*self.phys.pi*math.sin(teta)*ro2/2*epsilon**2*(epsilon+1/epsilon-math.sin(teta)**2)

    def Compton_sigma(self, Eo):
        alpha=Eo/self.phys.me
        if alpha == 0:
            return 0.0
        ro2=7.940775e-26
        return 2*self.phys.pi*ro2*((1+alpha)/alpha**3*(2*alpha*(1+alpha)/(1+2*alpha))
             + math.log((1+2*alpha)/(2*alpha))-(1+3*alpha)/(1+2*alpha)**2)

    def Compton_dsigma_dE(self, teta, Eo):
        deriv=self.Compton_dTsurTeta(teta,Eo)
        return self.Compton_dsigma_dteta(teta,Eo)/deriv if deriv else math.inf

    def Bremsstrahlung_BetheHeitler_DCS(self, T, W, Z):
        # Énergie totale relativiste de l'électron, cohérente avec kinetic(T,...).
        E = T + self.phys.me
        gamma = E/self.phys.me
        epsilon = W/E
        if not (0 < epsilon < 1) or Z <= 0:
            return 0.0
        R=100*self.phys.ab/Z**(1/3)
        b=R*self.phys.me/self.phys.hbarc/2/gamma*epsilon/(1-epsilon)
        if b <= 0:
            return 0.0
        phi1=4*math.log(R*self.phys.me/self.phys.hbarc)+2-2*math.log(1+b*b)-4*b*math.atan(1/b)
        phi2=4*math.log(R*self.phys.me/self.phys.hbarc)+7/3-2*math.log(1+b*b)-6*b*math.atan(1/b)-b*b*(4-4*b*math.atan(1/b)-3*math.log(1+1/b/b))
        return self.phys.re**2*self.phys.Fst*Z**2/W*(epsilon**2*phi1+4/3*(1-epsilon)*phi2)

    def Dissipated_E(self, *args, **kwargs):
        raise NotImplementedError("La traduction complète des modèles de dose nécessite de valider les classes target_material, kinetic et les constantes/tableaux associés.")

    def Dose(self, *args, **kwargs):
        raise NotImplementedError("Le modèle Dose dépend des modèles de transmission et de dose externes; voir README.")
