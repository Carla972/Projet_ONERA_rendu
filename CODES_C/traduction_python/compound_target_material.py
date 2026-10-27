"""Traduction Python de compound_target_material_decl.h et compound_target_material.cc.

Les tables physiques et les fonctions SRIM_85_CI (T85_*) du projet C++ ne sont
pas présentes parmi les fichiers fournis. La classe accepte donc une composition
explicite, ou une base de données fournie par l'appelant. Les calculs SRIM
échouent explicitement tant que leurs fonctions ne sont pas injectées.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Callable, Iterable
from physical_constant import Molar_mass_Z

@dataclass
class TargetComponent:
    name: str
    atomic_number: int
    atomic_density: float
    mass_fraction: float
    ionization_energy: float = 0.0

class CompoundTargetMaterial:
    def __init__(self, name: str = ""):
        self.nbcomposant = 0
        self.natci = name
        self.Ro_comp = 0.0
        self.components: list[TargetComponent] = []
        self.MoyenneZ = 0.0
        self.MoyenneA = 0.0
        self._stopping_functions: dict[str, Callable] = {}

    @property
    def nat_cible(self):
        return [c.name for c in self.components]

    @property
    def Z_cible_comp(self):
        return [c.atomic_number for c in self.components]

    @property
    def heta_stochio(self):
        return [c.atomic_density for c in self.components]

    @property
    def Mass_fraction(self):
        return [c.mass_fraction for c in self.components]

    @property
    def Ionization_energyy(self):
        return [c.ionization_energy for c in self.components]

    def create_compound(self, name: str, *, density: float | None = None,
                        components: Iterable[dict] | None = None,
                        molar_masses: dict[int, float] | None = None):
        """Construit un composé à partir de données explicites.

        Chaque composant est un dict avec name, atomic_number, atomic_density,
        mass_fraction et, facultativement, ionization_energy.
        La base de données historique C++ n'étant pas fournie, elle n'est pas
        devinée ici.
        """
        if components is None or density is None:
            raise ValueError(
                "Les fichiers fournis ne contiennent pas la base physique des "
                "matériaux. Fournir density et components explicitement."
            )
        self.natci = name
        self.Ro_comp = float(density)
        self.components = [
            TargetComponent(
                name=str(c["name"]),
                atomic_number=int(c["atomic_number"]),
                atomic_density=float(c["atomic_density"]),
                mass_fraction=float(c["mass_fraction"]),
                ionization_energy=float(c.get("ionization_energy", 0.0)),
            ) for c in components
        ]
        if not self.components:
            raise ValueError("Le composé doit contenir au moins un composant.")
        if any(c.atomic_number <= 0 for c in self.components):
            raise ValueError("Les numéros atomiques doivent être positifs.")
        self.nbcomposant = len(self.components)
        if molar_masses is None:
            # Les masses molaires atomiques sont maintenant disponibles dans physical_constant.py.
            molar_masses = {z + 1: mass for z, mass in enumerate(Molar_mass_Z)}
        if molar_masses is not None:
            denom = sum(c.mass_fraction / molar_masses[c.atomic_number] for c in self.components)
            if denom == 0:
                raise ValueError("La somme pondérée utilisée pour les moyennes est nulle.")
            self.MoyenneZ = sum(c.atomic_number*c.mass_fraction/molar_masses[c.atomic_number]
                                for c in self.components) / denom
            self.MoyenneA = sum(c.mass_fraction for c in self.components) / denom
        else:
            # Moyennes non calculables exactement sans Molar_mass_Z de la base C++.
            self.MoyenneZ = float("nan")
            self.MoyenneA = float("nan")
        return self

    def set_stopping_functions(self, *, let=None, nuclet=None, range_=None):
        if let is not None: self._stopping_functions["LET"] = let
        if nuclet is not None: self._stopping_functions["NUCLET"] = nuclet
        if range_ is not None: self._stopping_functions["RANGE"] = range_
        return self

    def _call_physics(self, name, *args):
        if name not in self._stopping_functions:
            raise NotImplementedError(
                f"{name} dépend de la bibliothèque SRIM T85_* absente des fichiers fournis."
            )
        return float(self._stopping_functions[name](*args, self))

    def LET(self, Ei: float, Zi: int) -> float:
        return self._call_physics("LET", Ei, Zi)

    def NUCLET(self, Ei: float, Zi: int) -> float:
        return self._call_physics("NUCLET", Ei, Zi)

    def RANGE(self, Ei: float, Zi: int) -> float:
        return self._call_physics("RANGE", Ei, Zi)

    def RANGE_INVERSE(self, h: float, Zi: int) -> float:
        """Traduction de l'itération Newton-Raphson présente dans le C++."""
        if h == 0:
            raise ValueError("h ne doit pas être nul.")
        ro = self.Ro_comp
        Emin, Emax = 1e-7, 10000.0
        Rmin = self.RANGE(Emin, Zi)
        dEdh = (self.LET(Emin, Zi) + self.NUCLET(Emin, Zi))*ro*1000/10000
        E = Emin + 2*dEdh*(h-Rmin)
        precision = (h-Rmin)/h*100
        iteration = 0
        while abs(precision) > 1 and iteration < 500:
            dEdh = (self.LET(E, Zi)+self.NUCLET(E, Zi))*ro*1000/10000
            R = self.RANGE(E, Zi)
            precision = (h-R)/h*100
            E += dEdh*(h-R)
            iteration += 1
        if iteration >= 500 and precision >= 5:
            print("Newton Raphson convergence error !!")
            return -1.0
        return E

    def print_info(self):
        print(f" Nom du Compound {self.natci}")
        print(f" Density : {self.Ro_comp}")
        print(" Component :")
        print(f"Moyenne des Z : {self.MoyenneZ}")
        print(f"Moyenne des A : {self.MoyenneA}")
        for c in self.components:
            print(f" {c.name} : Z = {c.atomic_number}, heta = {c.atomic_density}, "
                  f"fraction massique = {c.mass_fraction}, Ionization_energy = {c.ionization_energy}")

# Nom alternatif proche de la classe C++ d'origine.
compound_target_material = CompoundTargetMaterial
