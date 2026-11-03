# -*- coding: utf-8 -*-
"""
Created on Mon Jun 16 14:20:05 2025

@author: cardisso
"""

import numpy as np
from SRYM_85_Cl import *
import matplotlib.pyplot as plt
import math


Zt = 14
Zi = 1

At_name = Symbol_Z[Zt - 1]


N = 100
Emax = 5e2 #*MeV    #MeV
Emin = 1e-1 #*MeV  #MeV
E = Emin
dE = (math.log(Emax)-math.log(Emin))/(N-1)

print("Ztarget = ", Zt)
print("Zincident = ", Zi)
print("Eincident entre ", Emin, "MeV et ", Emax, "MeV")


Ri = TRIM85_range_ion(E, Zi, Zt, False)#/m
Ri_affi = Ri



#Pour afficher les courbe de pouvoir d'arret
E_tab = np.zeros(N)
Range_Tab = np.zeros(N)


#def des unités
E_unit = "MeV"
Range_unit = "A"

# Nom du fichier
nom_fichier = "test_SRIM85_" + Symbol_Z[Zi - 1] +"_in_" + Symbol_Z[Zt - 1] +"_test.dat"

for i in range (N):
        
    E_tab[i] = E  #Pour afficher les courbe de pouvoir d'arret
    Range_Tab[i] = Ri
        
    E = E*math.exp(dE)
    Ri = TRIM85_range_ion(E, Zi, Zt, False)#/m
        
     
    
print ("E_tab ", E_tab) 
 
print  ("Range_tab ", Range_Tab)
