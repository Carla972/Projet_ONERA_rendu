Traduction C++ -> Python
========================

Fichiers Python
---------------
- basic_functions.py : fonctions numériques documentées dans BASIC_FUNCTION_decl.h.
- compound_target_material.py : représentation d'un matériau composé.
- create_compound.py : construction d'un matériau à partir de données explicites.
- basic_function_test.py : grille de calcul et export des fichiers de cartes de dose.
- physical_constant.py : constantes physiques et tableaux atomiques traduits de
  physical_constant_decl.h / physical_constant.cc.
- electron_analytic_QG.py : modèle analytique QG. Traduction des calculs de portée
  Weber, portée ONERA, dérivée de portée, portée inverse, énergie caractéristique,
  diffusion Compton et section efficace différentielle de Bethe-Heitler.

Utilisation rapide
------------------
from electron_analytic_QG import ElectronAnalyticQG
from compound_target_material import CompoundTargetMaterial

model = ElectronAnalyticQG()
al = CompoundTargetMaterial()
al.create_compound(
    "Aluminium", density=2.6989,
    components=[{"name": "Al", "atomic_number": 13,
                 "atomic_density": 1.0, "mass_fraction": 1.0}]
)
print(model.range(1.0, al, gcm2=True))

Limites importantes
-------------------
1. La traduction de electron_analytic_QG.cc se concentre sur les méthodes de
   portée et de physique atomique qui peuvent être rendues autonomes avec les
   fichiers fournis. Les modèles complets Dose/Dissipated_E, SEY, EscapeProbability,
   flux transmis et plusieurs dérivées de transmission ne sont pas encore
   implémentés car ils dépendent de classes/données externes (notamment
   target_material, kinetic et des modèles de transmission).
2. Les méthodes de portée utilisent Elec_range_coeff_power_QG,
   Elec_range_coeff_mult_QG, WeberModelLimit et RangeLimit_Al du fichier d'en-tête.
   Les unités sont conservées : MeV, g/cm² et µm selon gcm2.
3. physical_constant.py reprend les valeurs des constantes et les tableaux
   atomiques sélectionnés depuis l'en-tête. Le tableau I contient les potentiels
   de première ionisation présents dans physical_constant.cc.
4. La classe CompoundTargetMaterial précédente ne remplace pas la base de données
   originale. Pour des résultats scientifiques, fournir les mêmes densités,
   fractions massiques et propriétés que dans la base C++ d'origine.
5. La méthode Get_P conserve le comportement C++ littéral : dans l'expression
   pow((0.04*Z),(2 / 3)), 2/3 est une division entière en C++. Il peut s'agir
   d'un défaut historique du code, mais il n'a pas été corrigé silencieusement.
6. La méthode Dose de ElectronAnalyticQG lève volontairement NotImplementedError
   tant que les dépendances manquantes ne sont pas traduites et validées. Le
   programme basic_function_test.py ne peut donc pas encore produire de cartes
   de dose réalistes sans cette partie.

Les fichiers ont été vérifiés pour la syntaxe Python. Cette vérification ne
constitue pas une validation numérique des formules physiques.
