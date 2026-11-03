# -*- coding: utf-8 -*-
"""
Created on Thu Apr 24 13:58:12 2025

@author: cardisso
"""

import sys
from pathlib import Path

current_dir = Path(__file__).resolve().parent
codes_c_dir = current_dir.parent  # points to CODES_C
pir_dir = codes_c_dir.parent      # points to PIR

if str(pir_dir) not in sys.path:
    sys.path.append(str(pir_dir))


from SRYM_85_Cl_Phy_const import *
from CODES_C.traduction_python.physical_constant import *
import numpy as np
import math




###--------------------------------------------------------------------------------------
###                        FUNCTIONS
###--------------------------------------------------------------------------------------


def TRIM85_stop_h(Ei , Ztarget):


    Stop_h = 0.0
    Zcible = Ztarget
    Einc = Ei
    
    #Donnees Protons
    #-----
    M_proton = Pu_mp                                 #MeV
    gamma_proton = (Einc/M_proton) + 1.0             #MeV
    beta_proton = math.sqrt(1 - 1/(gamma_proton**2))
    
    
    Einc = Einc * 1e3 / Phy_Const[0][13]             #Einc en keV/amu 1.008 proton
    Z = tab_Z[Zcible - 1]
    Atarget = Phy_Const[Ztarget-1][13]
    
    
    if Z == Zcible:
        
        #if (Einc > 0.9 And Einc < 10) Then !! Einc en keV/amu
        if Einc <= 10:
            Stop_h = Phy_Const[Zcible-1][1] * pow(Einc,0.45)    # en eV/(10^15 atoms/cm2)
            Stop_h = Stop_h * Phy_Const[Zcible-1][12] / 1000    # en MeV/(g/cm2)
            
        elif Einc > 10 and Einc < 1000:
            Slow = Phy_Const[Zcible-1][1] * pow(Einc,0.45)
            Shigh = (Phy_Const[Zcible-1][2] / Einc) * math.log(1 + (Phy_Const[Zcible-1][3] / Einc) + (Phy_Const[Zcible-1][4] * Einc))
            Stop_h = Slow * Shigh / (Slow + Shigh)              # en eV/(10^15 atoms/cm2)
            Stop_h = Stop_h * Phy_Const[Zcible-1][12] / 1000    # en MeV/(g/cm2)
            
        # if (Einc > 1000 And Einc < 1000000) Then !! Einc en keV/amu
        elif Einc >= 1000:
            beta2 = pow(beta_proton , 2.0)
            Stop_h = ((Phy_Const[Zcible-1][5]/beta2) * (math.log(Phy_Const[Zcible-1][6]*beta2 / (1-beta2))-beta2-Phy_Const[Zcible-1][7]-Phy_Const[Zcible-1][8]*math.log(Einc)-Phy_Const[Zcible-1][9] * pow(math.log(Einc),2.0) - Phy_Const[Zcible-1][10] * (pow(math.log(Einc),3.0)) - Phy_Const[Zcible-1][11] * pow(math.log(Einc), 4.0)))
            Stop_h = Stop_h * Phy_Const[Zcible-1][12] / 1000
               
    else:
        Stop_h = -1.0
        
    return (Stop_h / 1000.0) #*(MeV / (mg/cm2))
        

### -------------------------------------------------------------------------------------------------------------------------


### -------------------------------------------------------------------------------------------------------------------------

        
def TRIM85_stop_ion(Ei , Zi , Zc):
    
    Stop_ion = 0.0
    Stop_h = 0.0
    Einc = Ei
    Zinc = Zi
    Zcible = Zc
    
    vf = Phy_Const[Zcible-1][15]                                #Fermi velocity of solid in units of the Bohr velocity
    LFCTR =  Phy_Const[Zcible-1][16]                            #Factor determining ion screening length
    Ainc = Phy_Const[Zinc-1][13]
    Acible = Phy_Const[Zcible-1][13]
    
    Einc = Einc * 1000.0                                        #Einc en keV
    E = Einc/Ainc                                               #energie/vitesse du proton en keV/amu
    
    
    ## Helium
    ## -------
    
    if (Zinc == 2):
        HE0 = 1
        HE = fonction_max(HE0, E)
        b = math.log(HE)
        a = 0.2865 + 0.1266 * b - 0.001429 * b * b + 0.02402 * (pow(b , 3)) - 0.01135 * (pow(b , 4)) + 0.001475 * (pow(b , 5))
        HEH = 1.0 - math.exp( - fonction_min(30.0, a))
        a1 = 1 + (0.007 + 0.00005 * Zcible) * math.exp(-(pow((7.6 - fonction_max(0, math.log(HE))), 2)))
        HEH = HEH * a1 * a1
        Stop_h = TRIM85_stop_h(HE/1000, Zcible)
        Stop_ion = Stop_h * HEH * Zinc * Zinc
        
        if E < HE0:
            Stop_ion = Stop_ion * math.sqrt(E/HE0)
        
    ## Others
    ## -------
    
    else:
        
        yrmin = 0.13                  # en vitesse  de Bohr
        vrmin = 1.0
        
        v = math.sqrt(E/25.0)/vf      # 25 Energy de Bohr en KeV/AMU -> sqrt(E/25) vitesse incident en unite de vitesse de bohr
        if v >= 1:
            vr = v*vf * (1 + 1.0/(5*v*v))
            bb = 1
            
        else:
            vr = 0.75*vf*(1 + 2*v*v/3 - (pow(v, 4))/15)
            bb = 2
            
        
        yr = fonction_max(yrmin, vr/pow(Zinc,(2.0/3.0)) )
        yr = fonction_max(yr, vrmin/pow(Zinc,(2.0/3.0)) )
        zA = -0.803*(pow(yr,0.3)) + 1.3167*(pow(yr,0.6)) + 0.38157*yr + 0.008983*(pow(yr,2.0))
        Q = fonction_min(1.0, fonction_max(0.0, 1.0 - math.exp(-fonction_min(zA, 50))))     # ionization level of the ion at yr velocity
        zB = fonction_min(0.43, fonction_max(0.32, 0.12 + 0.025*Zinc)) / pow((Zinc*1.0), (1.0/3.0))
        L0 = (0.8 - Q*fonction_min(1.2, 0.6 + Zinc/30.0)) / pow((Zinc*1.0), (1.0/3.0))
        
        if Q < 0.2:
            L1 = 0
            
        elif Q < fonction_max(0, 0.9 - 0.025*Zinc):
            Q1 = 0.2
            L1 = zB*(Q - 0.2) / np.abs(fonction_max(0, 0.9 - 0.025*Zinc) - 0.2000001)
            
        elif Q < fonction_max(0.0, 1 - 0.025*fonction_min(16.0, Zinc*1.0)):
            L1 = zB
            
        else:
            L1 = zB*(1.0 - Q) / (0.025*fonction_min(16.0, Zinc*1.0))
            
                   
            
        L = fonction_max(L1, L0*LFCTR)
        gamma = Q + 1.0/(2.0*vf**2)*(1 - Q)*math.log(1 + pow((4*L*vf/1.919), 2))
        Ap = -pow((7.6 - fonction_max(0.0, math.log(E))), 2)
        gamma = gamma * (1.0 + 1.0/pow(Zinc*1.0, 2) * (0.18 + 0.0015*Zcible) * math.exp(Ap))
        
        
        if yr < fonction_max(yrmin, vrmin/pow(Zinc, (2.0/3.0))):
            vrmin = fonction_max(vrmin, yr*pow(Zinc, (2.0/3.0)))
            vmin = 0.5*(vrmin + math.sqrt(fonction_max(0, vrmin*vrmin - 0.8*vf*vf)))
            EEE = 25 * vmin**2
            Stop_h = TRIM85_stop_h(EEE/1000, Zcible)
            power = 0.5
            
            if Zcible == 6 or (Zcible == 14 or Zcible == 32) and Zinc < 19:
                power = 0.375
                
            Stop_ion = Stop_h * pow(gamma*Zinc, 2) * pow(E/EEE, power)
            aa = 1
            
   
        else:
            Stop_h = TRIM85_stop_h(E/1000, Zcible)
            Stop_ion = Stop_h * pow((gamma*Zinc) , 2)
            aa = 2
            
    ###        
    ###Fin de else pour Others incident particles
    
    
    
    if Zi ==1:
        return TRIM85_stop_h(Einc/1000, Zcible)
    else:
        return Stop_ion
    
            
#-------------------------------------------------------------------------------------------------------
                  

#-------------------------------------------------------------------------------------------------------
        


def T85_LET_ion_fm(Ei, Zi, Ncomp, Zt, bt):
    LET = 0.0
    
    for i in range (0, Ncomp, 1):
        LET += bt[i]*TRIM85_stop_ion(Ei, Zi, Zt[i])
        
    return LET



        
        

def T85_LET_ion(Ei, Zi, Ncomp, Zt, at):
    
    # By default the calculation is done for pure silicon material
    # a1, a2, a3, a4 sont les coefficients stoechiometrique 0 si il n'y a pas 4 elements
    
    bt = np.zeros(Ncomp)
    MasseMol = 0.0
    LET = 0.0
    
    for i in range (0, Ncomp, 1):
        MasseMol = MasseMol + at[i]*Molar_mass_Z[Zt[i]-1]
    for i in range (0, Ncomp, 1):
        bt[i] = bt[i] + at[i] * Molar_mass_Z[Zt[i]-1]/MasseMol
        LET += bt[i] * TRIM85_stop_ion(Ei, Zi, Zt[i])
        
    return LET




#-------------------------------------------------------------------------------------------------------

#-------------------------------------------------------------------------------------------------------




def T85_NUCLET_ion(Ei, Zi, Ncomp, Zt, at):
    
    # By default the calculation is done for pure silicon material
    # a1, a2, a3, a4 sont les coefficients stoechiometrique 0 si il n'y a pas 4 elements
    
    
    bt = np.zeros(Ncomp)
    MasseMol = 0.0
    NUCLET = 0.0
    
    for i in range (0, Ncomp, 1):
        MasseMol += at[i]*Molar_mass_Z[Zt[i]-1]
    for i in range (0, Ncomp, 1):
        bt [i] += at[i] * Molar_mass_Z[Zt[i]-1] / MasseMol
        NUCLET += bt[i] * TRIM85_stop_nucl_ion(Ei, Zi, Zt[i])
        
    return NUCLET



def T85_NUCLET_ion_fm(Ei, Zi, Ncomp, Zt, bt):
    
    # By default the calculation is done for pure silicon material
    # a1, a2, a3, a4 sont les coefficients stoechiometrique 0 si il n'y a pas 4 elements
    
    NUCLET = 0.0
    
    for i in range (0, Ncomp, 1):
        NUCLET = NUCLET + bt[i] * TRIM85_stop_nucl_ion(Ei, Zi, Zt[i])
        
    return NUCLET


# -------------------------------------------------------------------------------------------------------------------------------



#-------------------------------------------------------------------------------------------------------------------------------
def T85_range_ion_fm(Ei, Zi, ro, Ncomp, Zt, bt):
    
    Einc = Ei
    Zinc = Zi
    
    # en MeV masse �quivalent e de l'atome cible
    Mcible = 0.0
    for i in range (Ncomp):
        Mcible = Mcible + bt[i] / Molar_mass_Z[Zt[i]-1]
        
    Mcible = 1/Mcible
    
    Minc = Phy_Const[Zinc-1][13]
    mu = Mcible / Minc
    
    nbpoint = 300
    Emin = 0.000001                      #  MeV
    Emax = 10000.0                       #  MeV
    LETmin = 3.4871507819589E-03         #  MeV/mg.cm�
    LETmax = 2.51584446633284            #  MeV/mg.cm�
    
    dE_inc = (math.log(Emax) - math.log(Emin)) / (nbpoint - 1)    #  MeV
    Einc_i = Emin
    
    #initialisation des tableaux
    LET_elec_proton = np.zeros(nbpoint)
    LET_elec_ion = np.zeros(nbpoint)
    LET_nucl_ion = np.zeros(nbpoint)
    Energy = np.zeros(nbpoint)
    Projected_Range = np.zeros(nbpoint)
    Range = np.zeros(nbpoint)
    
    # calcul du LET nucl�aire, du let des protons et du LET des ions sur toute la gamme d'�nergie
    for i in range (nbpoint):
        Energy[i] = Einc_i
        LET_nucl_ion[i] = T85_NUCLET_ion_fm(Einc_i, Zinc, Ncomp,  Zt, bt)
        LET_elec_ion[i] = T85_LET_ion_fm(Einc_i, Zinc, Ncomp,  Zt, bt)
        Einc_i = Einc_i * exp(dE_inc)
        
        
    #calcul du range
    for j in range (nbpoint): 
        
        if j == 0: #cas qui permet la gestion des Energie[j - 1] problematiques si j = 0 en python
            Projected_Range[j] = (Projected_Range[j - 1] + (1 - mu*LET_nucl_ion[j]*1000*ro*Projected_Range[j - 1]/(2)) *
                                  (Energy[j])/(LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)) # en cm
            Range[j] = Range[j - 1] + (Energy[j])/(LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)
            
        else:
            Projected_Range[j] = (Projected_Range[j - 1] + (1 - mu*LET_nucl_ion[j]*1000*ro*Projected_Range[j - 1] / (2*Energy[j - 1])) *
                                 (Energy[j] - Energy[j - 1]) / (LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)) # en cm
            Range[j] = Range[j - 1] + (Energy[j] - Energy[j - 1]) / (LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)
        
    
    # interpolation pour l'energie Einc   
    Parcours = interpol(Einc, Emin, Emax, Projected_Range[0], Projected_Range[nbpoint-1], Energy, Projected_Range)
    Parcours = Parcours * 1e8  # Angstrom    
    
    return Parcours*angstrom




#-------------------------------------------------------------------------------------------------------------------------------


def T85_range_ion( Ei, Zi, ro, Ncomp, Zt, at):
    
    # By default the calculation is done for pure silicon material
    # pas besoin de d�finir si c'est un Gaz car on calcule � partir du LET (en MeV/mg.cm� donc
    # ind�pendant de la densit� et donc de la nature Gaz ou pas. Ici c'est la densit� que l'on passe en param�tre qui 
    # est valide.
    
    Einc = Ei
    Zinc = Zi
    at_sum = 0
    
    Mcible = 0.0   # en MeV masse �quivalent e de l'atome cible
    for i in range (Ncomp):
        Mcible = Mcible + at[i]*Molar_mass_Z[Zt[i]-1]
        at_sum +=  at[i]
        
    Mcible = Mcible/at_sum
    
    
    Minc = Phy_Const[Zinc-1][13]  #en MeV
    mu = Mcible / Minc
    
    nbpoint = 300
    Emin = 0.000001               # MeV
    Emax = 10000.0                # MeV
    LETmin = 3.4871507819589E-03  # MeV/mg.cm�
    LETmax = 2.51584446633284     # MeV/mg.cm�

    dE_inc = (math.log(Emax) - math.log(Emin)) / (nbpoint - 1)    #  MeV
    Einc_i = Emin
    
    #initialisation des tableaux
    LET_elec_proton = np.zeros(nbpoint)
    LET_elec_ion = np.zeros(nbpoint)
    LET_nucl_ion = np.zeros(nbpoint)
    Energy = np.zeros(nbpoint)
    Projected_Range = np.zeros(nbpoint)
    Range = np.zeros(nbpoint)
    
    
    # calcul du LET nucl�aire, du let des protons et du LET des ions sur toute la gamme d'�nergie
    for i in range (nbpoint):
        Energy[i] = Einc_i
        LET_nucl_ion[i] = T85_NUCLET_ion(Einc_i, Zinc, Ncomp,  Zt, at) / (MeV / (mg/cm2))   ##Pour ne pas tout chambouler avec le systeme d'unités
        LET_elec_ion[i] = T85_LET_ion(Einc_i, Zinc, Ncomp,  Zt, at) / (MeV / (mg/cm2))      ##Pour ne pas tout chambouler avec le systeme d'unités
        Einc_i = Einc_i * math.exp(dE_inc)
        
        
    # calcul du range
    for j in range (nbpoint):
        
        
        if j==0: #cas qui permet la gestion des Energie[j - 1] problematiques si j = 0 en python
            Projected_Range[j] = (Projected_Range[j - 1] + (1 - mu*LET_nucl_ion[j]*1000*ro*Projected_Range[j - 1]/2) * 
                                  (Energy[j]) /(LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)) # en cm
            Range[j] = Range[j - 1] + (Energy[j]) / (LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)
        
        else:    
            Projected_Range[j] = (Projected_Range[j - 1] + (1 - mu*LET_nucl_ion[j]*1000*ro*Projected_Range[j - 1] / (2*Energy[j - 1])) * 
                                  (Energy[j] - Energy[j - 1]) /(LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)) # en cm
            Range[j] = Range[j - 1] + (Energy[j] - Energy[j - 1]) / (LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)
        
    
    # interpolation pour l'energie Einc
    
    Parcours = interpol(Einc, Emin, Emax, Projected_Range[0], Projected_Range[nbpoint-1], Energy, Projected_Range)
    Parcours = Parcours * 1e8   # Angstrom
    
    return Parcours*angstrom



#-------------------------------------------------------------------------------------------------------------------------------

def T85_E_ion( h, Zi, Zc):
    # Methode de convergence de Newton Raphson pour l'�quation E(n+1) = E(n) + dE/dh(h-R(E))
    # fonction valable uniquement pour les mat�riaux simples
    
    Converge = "Newton Raphson convergence error !!"
    
    
    ro = Specific_gravity_Z[Zc]                                 # not Gazes
    Emin = 0.000001                                             # MeV
    Emax = 10000.0                                              # MeV
    Rmin = TRIM85_range_ion(Emin, Zi, Zc, false)                # "False" : not a gaz range in �m
    dEdh = TRIM85_stop_ion(Emin, Zi, Zc) * ro * 1000 / 10000    # dE/dh en MeV/�m
    E0 = Emin + dEdh * (h - Rmin)                               # MeV
    R0 = TRIM85_range_ion(E0, Zi, Zc, false)                    # "False" : not a gaz in �m
    precision = (h - R0) / h * 100.0                            # %
    E = E0 + dEdh * (h - R0)                                    # in MeV
    iteration = 0
    
    while (np.abs(precision) > 1 and iteration < 500):          # precision en %
        
        dEdh = TRIM85_stop_ion(E, Zi, Zc) * ro * 1000 / 10000   # dE/dh en MeV/�m
        R = TRIM85_range_ion(E, Zi, Zc, false)                  # "False" : not a gaz in �m
        precision = (h - R) / h * 100.0                         # precision en %
        E = E + dEdh * (h - R)                                  # in MeV
        iteration = iteration + 1
        
        
    if (iteration >= 500 and precision >=5):                    # si j'arrive a 500 it�ration avec 5% de pr�cision c'est ok
        
        print(Converge)
        return -1
    
    else:
        return E
    
    
# -------------------------------------------------------------------------------------------------------------------------------


# -------------------------------------------------------------------------------------------------------------------------------

def TRIM85_stop_nucl_ion( Ei, Zi, Zc):
    
    Nav = 6.0221367E+23
        
    Einc = Ei
    Zinc = Zi
    Zcible = Zc
    Mcible = Phy_Const[Zcible-1][17]    # en MeV
    Minc = Phy_Const[Zinc-1][17]        # en MeV
    mmol = Phy_Const[Zcible-1][13]
    
    Einc = Einc * 1000                  # Einc en keV
    
    epsilon = 32.53*Mcible*Einc / (Zinc*Zcible*(Minc + Mcible)*(pow(Zinc , 0.23) + pow(Zcible , 0.23)))
    
    reduced_nucl_LET = 0.0
    nucl_LET = 0.0
    
    if (epsilon <= 30):
        reduced_nucl_LET = math.log(1 + 1.1383*epsilon) / (2*(epsilon + 0.01321*pow(epsilon, 0.21226) + 0.19593*pow(epsilon, 0.5)))
        
    if (epsilon > 30):
        reduced_nucl_LET = math.log(epsilon) / (2 * epsilon)
        
    nucl_LET = 8.462*0.000000000000001*Zinc*Zcible*Minc*reduced_nucl_LET / ((Minc + Mcible)*(pow(Zinc, 0.23) + pow(Zcible, 0.23)))
    nucl_LET = nucl_LET*Nav / (1000000*mmol)     #en Mev.cm2/g
    
    return (nucl_LET / 1000) #*(MeV / (mg/cm2))



#-------------------------------------------------------------------------------------------------------------------------------


#-------------------------------------------------------------------------------------------------------------------------------


def TRIM85_range_ion( Ei, Zi, Zc, Gaz):
    
    Einc = Ei
    Zinc = Zi    
    Zcible = Zc
    Mcible = Phy_Const[Zcible-1][13]     # en MeV
    Minc = Phy_Const[Zinc-1][13]         # en MeV
    mu = Mcible / Minc
    
    
    nbpoint = 300
    Emin = 0.000001                # MeV
    Emax = 10000.0                 # MeV
    LETmin = 3.4871507819589E-03   # MeV/mg.cm� 
    LETmax = 2.51584446633284      # MeV/mg.cm�
    
    dE_inc = (math.log(Emax) - math.log(Emin)) / (nbpoint - 1)   # MeV
    Einc_i = Emin
    
    # Ro = Phy_Const(Zcible, 15) are gazes
    # here we treat non gazes and Gazes
    if (Gaz == True):
        ro = Phy_Const[Zcible-1][14]
    else:
        ro = Specific_gravity_Z[Zcible-1]
    
    
    #initialisation des tableaux
    LET_elec_proton = np.zeros(nbpoint)
    LET_elec_ion = np.zeros(nbpoint)
    LET_nucl_ion = np.zeros(nbpoint)
    Energy = np.zeros(nbpoint)
    Projected_Range = np.zeros(nbpoint)
    Range = np.zeros(nbpoint)
    
    
    # calcul du LET nucleaire, du let des protons et du LET des ions sur toute la gamme d'energie 
    
    for i in range (nbpoint):
        Energy[i] = Einc_i
        LET_nucl_ion[i] = TRIM85_stop_nucl_ion(Einc_i, Zinc, Zcible) #/(MeV/(mg/cm2))
        LET_elec_proton[i] = TRIM85_stop_h(Einc_i, Zcible) #/(MeV/(mg/cm2))
        
        if (Zinc != 1):
            LET_elec_ion[i] = TRIM85_stop_ion(Einc_i, Zinc, Zcible) #/(MeV/(mg/cm2))
            
        Einc_i *= math.exp(dE_inc)
    
    # Calcul du range
    for j in range(nbpoint):
        
        Projected_Range[j] = 0.0;
        Range[j] = 0.0
        
        if j == 0:  #cas qui permet la gestion des Energie[j - 1] problematiques si j = 0 en python
            if (Zinc != 1):
                Projected_Range[j] = Projected_Range[j - 1] + (1 - mu*LET_nucl_ion[j]*1000*ro*Projected_Range[j - 1]/(2)) * (Energy[j])/(LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro) # en cm
                Range[j] = Range[j - 1] + (Energy[j]) / (LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)
            else:
                Projected_Range[j] = Projected_Range[j - 1] + (1 - mu*LET_nucl_ion[j]*1000*ro*Projected_Range[j - 1]/(2)) * (Energy[j])/(LET_nucl_ion[j]*1000*ro + LET_elec_proton[j]*1000*ro) # en cm
                Range[j] = Range[j - 1] + (Energy[j]) / (LET_nucl_ion[j]*1000*ro + LET_elec_proton[j]*1000*ro)
        
        else:
            if (Zinc != 1):
                Projected_Range[j] = Projected_Range[j - 1] + (1 - mu*LET_nucl_ion[j]*1000*ro*Projected_Range[j - 1]/(2*Energy[j - 1])) * (Energy[j] - Energy[j - 1])/(LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro) # en cm
                Range[j] = Range[j - 1] + (Energy[j] - Energy[j - 1]) / (LET_nucl_ion[j]*1000*ro + LET_elec_ion[j]*1000*ro)
            else:
                Projected_Range[j] = Projected_Range[j - 1] + (1 - mu*LET_nucl_ion[j]*1000*ro*Projected_Range[j - 1]/(2*Energy[j - 1])) * (Energy[j] - Energy[j - 1])/(LET_nucl_ion[j]*1000*ro + LET_elec_proton[j]*1000*ro) # en cm
                Range[j] = Range[j - 1] + (Energy[j] - Energy[j - 1]) / (LET_nucl_ion[j]*1000*ro + LET_elec_proton[j]*1000*ro)


    # interpolation pour l'energie Einc
    Parcours = np.interp(Einc,Energy, Projected_Range)
    #Parcours = interpol(Einc, Emin, Emax, Projected_Range[1], Projected_Range[nbpoint - 1], Energy, Projected_Range)
    #print(Parcours)
    Parcours = Parcours *1e8
    
    
    return Parcours #*angstrom








"""      
 
#########################################################################################
################################## TEST Target Compound #################################
#########################################################################################


       
Zconc = np.array([14, 8])
cconc = np.array([1, 2])
Ncomp = len(Zconc)

ro_conc = 0.0
Compound_name = ""
target = ""
atomic_percent = np.zeros(Ncomp)
nb_atom = 0.0

for i in range (Ncomp):
    ro_conc += Specific_gravity_Z[Zconc[i]]
    
    if (cconc[i] == 1):
        Compound_name += str(Symbol_Z[Zconc[i] - 1])
    else:  
        Compound_name += str(Symbol_Z[Zconc[i] - 1]) + str(cconc[i]) + " "
    
    target += str(Zconc[i]) + " "
    nb_atom += cconc[i]

for j in range (Ncomp):   #calcul des pourcentage atomique du compound
    atomic_percent[j] = (cconc[j]/nb_atom)*100
       
    
ro_conc = 2.32   #Valeurs à retrouver dans la lib PhysicalConstant de PCaron



Zi = 1


N = 100
Emax = 10    #MeV
Emin = 1e-2  #MeV
E = Emin
dE = (math.log(Emax)-math.log(Emin))/(N-1)



print("target = ", target)
print("Zincident = ", Zi)
print("Eincident entre ", Emin, "MeV et ", Emax, "MeV")

dedx_p_conc = T85_LET_ion(E, Zi, Ncomp,Zconc,cconc)/(MeV/(mg/cm2))
dedx_i_conc = T85_LET_ion(E, Zi, Ncomp,Zconc,cconc)/(MeV/(mg/cm2))
dedx_ni_conc = T85_NUCLET_ion(E, Zi, Ncomp,Zconc,cconc)/(MeV/(mg/cm2))
Ri_conc = T85_range_ion(E, Zi, ro_conc, Ncomp,Zconc,cconc)/angstrom
Ri_affi = Ri_conc


#def des unités
E_unit = "MeV"
Range_unit = "A"

# Nom du fichier
nom_fichier = "test_SRIM85_" + Symbol_Z[Zi - 1] +"_in_" + Compound_name +"_test.dat"

# Ouverture en mode ajout
with open(nom_fichier, "a") as f:
    f.write(" ------------------------------------------\n")
    f.write(" Programme de test de la DLL SRIM 85 ONELIB python\n")
    f.write(" ------------------------------------------\n")
    #f.write(f" E incident = {Ep}, Z incident = {Zi}, Z target = {Zt}\n")
    f.write(" ------------------------------------------\n")
    f.write("=========== Target Composition =========\n")
    f.write("     Atom      Atom     Atomic     Mass\n")
    f.write("     Name      Numb     Percent    Percent\n")
    f.write("     ----      ----     -------    -------\n")
    for i in range(Ncomp):     
        f.write(f"      {Symbol_Z[Zconc[i] - 1]}        {Zconc[i]}       {atomic_percent[i]}%     à voir\n")
    f.write("=============================================\n")
    f.write("\n\n")  
    f.write("     E                    dE/dx                    dE/dx                   dE/dx                   Range \n")
    f.write(" incident                proton                   Elec ion               Nuclear ion                \n\n")
        
        
    for i in range (N):
        dedx_p_conc = T85_LET_ion(E, 1, Ncomp,Zconc,cconc)/(MeV/(mg/cm2))
        dedx_i_conc = T85_LET_ion(E, Zi, Ncomp,Zconc,cconc)/(MeV/(mg/cm2))
        dedx_ni_conc = T85_NUCLET_ion(E, Zi, Ncomp,Zconc,cconc)/(MeV/(mg/cm2))
        Ri_conc = T85_range_ion(E, Zi, ro_conc, Ncomp,Zconc,cconc)/angstrom
        
        
        if  Ri_conc >= 1e7:
            Range_unit = "mm"
            Ri_affi = Ri_conc/1e7
        if Ri_conc >= 1e4:
            Range_unit = "um"
            Ri_affi = Ri_conc/1e4
        else:
            Ri_affi = Ri_conc
     
        f.write(f"{E:.4f} {E_unit},              {dedx_p_conc:.3e},             {dedx_i_conc:.3e},              {dedx_ni_conc:.3e},                 {Ri_affi:.2f}{Range_unit}\n")
     
        E = E*math.exp(dE)


    f.close()
        
        
"""        
        
#########################################################################################
################################## TEST Target 1 Element ################################
#########################################################################################


Zt = 14
Zi = 1

At_name = Symbol_Z[Zt - 1]



N = 5000
Emax = 100 #*MeV    #MeV #Je ne sais pas pourquoi on pultiplie comme ça
Emin = 1e-3 #*MeV  #MeV
E = Emin
dE = (math.log(Emax)-math.log(Emin))/(N-1)

print("Ztarget = ", Zt)
print("Zincident = ", Zi)
print("Eincident entre ", Emin, "MeV et ", Emax, "MeV")

dedx_p = TRIM85_stop_h(E, Zt) #/(MeV/(mg/cm2))
dedx_i = TRIM85_stop_ion(E, Zi, Zt) #/(MeV/(mg/cm2))
dedx_ni = TRIM85_stop_nucl_ion(E, Zi, Zt) #/(MeV/(mg/cm2))
Ri = TRIM85_range_ion(E, Zi, Zt, False) #/angstrom
Ri_affi = Ri




#Pour afficher les courbe de pouvoir d'arret
E_tab = np.zeros(N)
Stop_Pow_Nucl = np.zeros(N)
Stop_Pow_Elec = np.zeros(N)
Range_Tab = np.zeros(N)


#def des unités
E_unit = "MeV"
Range_unit = "A"

# Nom du fichier
nom_fichier = "test_SRIM85_" + Symbol_Z[Zi - 1] +"_in_" + Symbol_Z[Zt - 1] +"_test.dat"

# Ouverture en mode ajout
with open(nom_fichier, "a") as f:
    f.write(" ------------------------------------------\n")
    f.write(" Programme de test de la DLL SRIM 85 ONELIB python\n")
    f.write(" ------------------------------------------\n")
    #f.write(f" E incident = {Ep}, Z incident = {Zi}, Z target = {Zt}\n")
    f.write(" ------------------------------------------\n")
    f.write("=========== Target Composition =========\n")
    f.write("     Atom      Atom     Atomic     Mass\n")
    f.write("     Name      Numb     Percent    Percent\n")
    f.write("     ----      ----     -------    -------\n")     
    f.write(f"      {Symbol_Z[Zt - 1]}        {Zt}         à voir     à voir\n")
    f.write("=============================================\n")
    f.write("\n\n")  
    f.write("     E                       dE/dx                 dE/dx                 dE/dx               Range \n")
    f.write("  incident                   proton               Elec ion             Nuclear ion             \n\n")
    
    for i in range (N):
        
        E_tab[i] = E  #Pour afficher les courbe de pouvoir d'arret
        Stop_Pow_Nucl[i] = dedx_ni
        Stop_Pow_Elec[i] =  dedx_i 
        
        
        
        #Ri_affi pour afficher dans la bonne unité
        f.write(f"   {E:.4e} {E_unit}              {dedx_p:.3e}            {dedx_i:.3e}          {dedx_ni:.3e}           {Ri_affi:.2f} {Range_unit} \n")
        

        E = E*math.exp(dE)
        dedx_p = TRIM85_stop_h(E, Zt) #/(MeV/(mg/cm2)) #idem, pourquoi on divise par des unités ? Est ce que ça devait être commenté
        dedx_i = TRIM85_stop_ion(E, Zi, Zt) #/(MeV/(mg/cm2))
        dedx_ni = TRIM85_stop_nucl_ion(E, Zi, Zt) #/(MeV/(mg/cm2))
        Ri = TRIM85_range_ion(E, Zi, Zt, False) #/angstrom
        
        if  Ri >= 1e7:
            Range_unit = "mm"
            Ri_affi = Ri/1e7
        if Ri >= 1e4:
            Range_unit = "um"
            Ri_affi = Ri/1e4
        else:
            Ri_affi = Ri
        
    
  
    #f.write(f"dedx_p ionisant = {dedx_p}\n")
    #f.write(f"dedx_ion ionisant = {dedx_i}\n")
    #f.write(f"dedx_ion non ioni = {dedx_ni}\n")
    #f.write(f"range ion = {Ri}\n")
    f.write(" ------------------------------------------\n")
    f.write(" ------------------------------------------\n")
    f.write(" ------------------------------------------\n")
    f.write(" energie down to low limit\n")
    f.write(" ------------------------------------------\n")
    f.write(" E, dedx p, dedx_ion Zi,dedx_Zi non ioni, R\n")
    f.write(f"{E}, {dedx_p}, {dedx_i}, {dedx_ni}, {Ri}\n")
    

    f.close()        
        
        
      