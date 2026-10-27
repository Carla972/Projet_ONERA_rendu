"""Adaptation Python de create_compound_decl.cc.

Le C++ lit deux fichiers de base de données au format propre au projet :
compound_material_databank.map et material_data_bank.map. Ces fichiers ne sont
pas dans les pièces jointes. Cette version évite de prétendre les reconstituer :
elle construit l'objet à partir de dictionnaires fournis par l'appelant.
"""
from __future__ import annotations
from compound_target_material import CompoundTargetMaterial

def create_compound(name: str, compound_database: dict, element_database: dict,
                    molar_masses: dict[int, float] | None = None):
    """Crée un matériau à partir de deux bases Python.

    compound_database[name] = {
      "density": float,
      "components": [{"name": str, "atomic_number": int,
                      "atomic_density": float, "mass_fraction": float,
                      "ionization_energy": float (optionnel)}, ...]
    }
    element_database est conservé comme argument pour refléter l'API du C++ ;
    il peut servir à valider les composants et à compléter les données.
    """
    if name in compound_database:
        row = compound_database[name]
        material = CompoundTargetMaterial()
        material.create_compound(
            name, density=row["density"], components=row["components"],
            molar_masses=molar_masses
        )
    elif name in element_database:
        row = element_database[name]
        material = CompoundTargetMaterial()
        components = [{
            "name": name,
            "atomic_number": row["atomic_number"],
            "atomic_density": row.get("atomic_density", row.get("density", 0.0)),
            "mass_fraction": 1.0,
            "ionization_energy": row.get("ionization_energy", 0.0),
        }]
        material.create_compound(name, density=row["density"], components=components,
                                 molar_masses=molar_masses)
    else:
        raise KeyError(f"Cible inconnue : {name!r}. Ajouter la cible à la base de données.")
    material.print_info()
    return material
