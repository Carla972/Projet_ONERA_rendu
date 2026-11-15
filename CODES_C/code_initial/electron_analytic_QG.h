#ifndef ELECTRON_ANALYTIC_QG_H
#define ELECTRON_ANALYTIC_QG_H

#define WINVER		0x0501
#define WIN32_LEAN_AND_MEAN
#include <windows.h>

#ifdef	_DECL_API
#undef	_DECL_API
#endif
#ifdef _MODULE_8660E44A_48F8_4702_85D4_B5D34A79CFDF_
#define _DECL_API _MODULE_API
#else
#define _DECL_API __declspec(dllimport)
#endif

/*
#include <stdio.h>
#include <fstream.h>
#include <iomanip.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
#include <iostream.h>
#include <iostream>
#include <string>
#include <list>
#include <fstream>
*/
#include <cstdio>
#include <iomanip>
#include <string>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <list>
#include <fstream>

#include "../include/physical_constant_decl.h"
#include "compound_target_material_decl.h"
#include "../include/physical_constant_decl.h"
using namespace std;

class _DECL_API electron_analytic_QG
{
	public:

		electron_analytic_QG(void);

		~electron_analytic_QG(void);

		 // new definition of the model by Q Gibaru
		 double Get_Q(double Z, double E);
		 double Get_P(double Z);
		 double Get_P_LowEnergy(double Z,double E);

		//return the  range (in µm) of monoenergetic electrons of energy w (in MeV) in a material of density ro (in g/cm3) if gcm2 is false
		//or return the range (in g/cm2) of monoenergetic electrons of energy w (in MeV) in a material of density ro (in g/cm3)if gcm2 is true
		// This function is overloaded for different target material (Z, target_material or compound_target_material)
		double electron_analytic_QG::Weber_range_(int Z,double w,double ro, bool gcm2=true);
		double electron_analytic_QG::Weber_range(double w,target_material* target_essai, bool gcm2=true);
		double electron_analytic_QG::Weber_range(double w,compound_target_material* compound_essai, bool gcm2=true);

		// derivative of the range as a function of the incident energy E dr/dE
		// return for a given energy in MeV the derivative in g/cm²/MeV or µm/MeV depending on the status of gcm2 variable
		// This function is overloaded for different target material (Z, target_material or compound_target_material)
		double electron_analytic_QG::D_range_DE(int Z,double w,double ro, bool gcm2=true);	
		double electron_analytic_QG::D_range_DE(double w,target_material* target_essai, bool gcm2=true);
		double electron_analytic_QG::D_range_DE(double w,compound_target_material* compound_essai, bool gcm2=true);

		// return the energy w (in MeV) of monoenergetic electrons of  range R (in um) in a material of density ro (in g/cm3) if gcm2 is false 
		// return the energy w (in MeV) of monoenergetic electrons of  range R (in g/cm2) in a material of density ro (in g/cm3)if gcm2 is true
		// This function is overloaded for different target material (Z, target_material or compound_target_material)
		double electron_analytic_QG::rangeInverse(int Z,double R,double ro, bool gcm2=true);
		double electron_analytic_QG::rangeInverse(double R,target_material* target_essai, bool gcm2=true);
		double electron_analytic_QG::rangeInverse(double R,compound_target_material* compound_essai, bool gcm2=true);
		
		// ONERA MODEL return the  range (in µm) of monoenergetic electrons of energy w (in MeV) in a material of density ro (in g/cm3) if gcm2 is false
		//or return the range (in g/cm2) of monoenergetic electrons of energy w (in MeV) in a material of density ro (in g/cm3)if gcm2 is true
		// This function is overloaded for different target material (Z, target_material or compound_target_material)
		double electron_analytic_QG::range_(int Z,double w,double ro, bool gcm2=true);
		double electron_analytic_QG::range(double w,target_material* target_essai, bool gcm2=true);
		double electron_analytic_QG::range(double w,compound_target_material* compound_essai, bool gcm2=true);

		// ONERA MODEL return the  typical energy in MeV representative of the maximum yield deduced from
		// the low energy part of the range/energy function
		double electron_analytic_QG::Er(int Z,double ro);
		double electron_analytic_QG::Er(target_material* target_essai );
		double electron_analytic_QG::Er(compound_target_material* compound_essai);



        //transmission function, return the fraction of incident electrons of range R transmitted by a compound_target_material of thickness t
		//t in g/cm2, R in g/cm2 t and R in same unit !!!
        // This function is overloaded for different target material (target_material or compound_target_material)
		double electron_analytic_QG::hetadeX_R(double t, double R,target_material* target_essai);
		double electron_analytic_QG::hetadeX_R_element(double t, double R,compound_target_material* compound_essai,int numComposant);		// element of a compound
		double electron_analytic_QG::hetadeX_R(double t, double R,compound_target_material* compound_essai);	
		// Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative
		double electron_analytic_QG::hetadeX_R(double E, double t, double R,target_material* target_essai);
		double electron_analytic_QG::hetadeX_R_element(double E,double t, double R,compound_target_material* compound_essai,int numComposant);		// element of a compound
		double electron_analytic_QG::hetadeX_R(double E,double t, double R,compound_target_material* compound_essai);


		//transmission function, return the fraction of incident electrons of energy w transmitted by a compound_target_material of thickness t
		//t in g/cm2, w in MeV
		// This function is overloaded for different target material (target_material or compound_target_material)
		double electron_analytic_QG::hetadeX_w(double t, double w,compound_target_material* compound_essai, bool gcm2=true);
		double electron_analytic_QG::hetadeX_w(double t, double w,target_material* target_essai, bool gcm2=true);
		// Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative
		double electron_analytic_QG::hetadeX_w(double E, double t, double w,compound_target_material* compound_essai, bool gcm2=true);
		double electron_analytic_QG::hetadeX_w(double E, double t, double w,target_material* target_essai, bool gcm2=true);

		// derivative of the transmission function, return the derivative of the  fraction of incident electrons of range R transmitted by a compound_target_material of thickness t
		// t in g/cm2, R in g/cm2
		// This function is overloaded for different target material (target_material or compound_target_material)
		double electron_analytic_QG::derivehetadeX_R(double t, double R,compound_target_material* compound_essai);		// class compound
		double electron_analytic_QG::derivehetadeX_R(double t, double R,target_material* target_essai);
		double electron_analytic_QG::derivehetadeX_R_element(double t, double R,compound_target_material* compound_essai,int numComposant);// element of a compound
		// Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative
		double electron_analytic_QG::derivehetadeX_R(double E, double t, double R,compound_target_material* compound_essai);		// class compound
		double electron_analytic_QG::derivehetadeX_R(double E, double t, double R,target_material* target_essai);
		double electron_analytic_QG::derivehetadeX_R_element(double E, double t, double R,compound_target_material* compound_essai,int numComposant);// element of a compound

		double electron_analytic_QG::derivehetadeX_R_low(double E, double t, double R,compound_target_material* compound_essai);

		// derivative of the transmission function, return the derivative of the  fraction of incident electrons of energy w transmitted by a compound_target_material of thickness t
		//t in g/cm2, w in MeV
		// This function is overloaded for different target material (target_material or compound_target_material)
		double electron_analytic_QG::derivehetadeX_w(double t, double w,compound_target_material* compound_essai, bool gcm2=true);
		double electron_analytic_QG::derivehetadeX_w(double t, double w,target_material* target_essai, bool gcm2=true);
		// Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative
		double electron_analytic_QG::derivehetadeX_w(double E, double t, double w,compound_target_material* compound_essai, bool gcm2=true);
		double electron_analytic_QG::derivehetadeX_w(double E, double t, double w,target_material* target_essai, bool gcm2=true);

		// dose profile as a function of the thickness Dose(t) r are in g/cm² or in µm and the dose is in Gray or in MeV/g.cm²/electron)
		// E incident in MeV, t in g/cm² and Dose in MeV/g.cm² by electrons if gcm2 = true t is is gcm2 else t is in µm if Gray is true the 
		// return dose is in Gray/electron else it is in MeV/g.cm²/electron
		double Dissipated_E_target_material_2002(double E, double t, target_material* target_essai,bool gcm2=true, bool Gray=true);
		double electron_analytic_QG::Dissipated_E(double E, double t, compound_target_material* compound_essai,bool gcm2=true, bool Gray=true);
		double electron_analytic_QG::Dissipated_E(double E, double t, target_material* target_essai,bool gcm2=true, bool Gray=true);
		double electron_analytic_QG::DE_Dr_low(double E, compound_target_material* compound_essai);
		double electron_analytic_QG::DE_Dr_lownew(double E, compound_target_material* compound_essai);
		double electron_analytic_QG::DE_Dr_low(double E, target_material* target_essai);

		double Dose_target_material_2002 (double E, double t, target_material* target_essai,bool gcm2=true, bool Gray=true);

		double electron_analytic_QG::Dose(double E, double t, compound_target_material* compound_essai,bool gcm2=true, bool Gray=true);
		double electron_analytic_QG::Dose(double E, double t, target_material* target_essai,bool gcm2=true, bool Gray=true);
		double electron_analytic_QG::Dose(double E, double t, double TETAincident, compound_target_material* compound_essai, bool gcm2 = true, bool Gray = true);

		double electron_analytic_QG::EscapeProbability(double E, double t,double EscapeDepth, compound_target_material* compound_essai,bool gcm2=true,bool Gray=true);
		double electron_analytic_QG::SEY(double E, double t,double dt, compound_target_material* compound_essai,bool gcm2=true,bool Gray=true);


		// Bremsstrahlung
		// Radiation Physics and Chemistry 75 (2006) 1201–1219
		// Monte Carlo simulation of bremsstrahlung emission by electrons
		// F. Salvat,, J.M. Fernandez-Varea, J. Sempau, X. Llovet
		//														  T  incident Energy MeV, W Photon energy in MeV, Z atomic number of the target
		double electron_analytic_QG::Bremsstrahlung_BetheHeitler_DCS(double T, double W, int Z);
		//compton scattering
		// T recoil energy of secondary electrons in MeV as a function of Incident energy Eo in MeV and of the scattering angle teta in rad
		//											radian         MeV
		double electron_analytic_QG::Compton_TdeTeta(double teta, double Eo);
		double electron_analytic_QG::Compton_dTsurTeta(double teta, double Eo);
		//compton scattering
		// digma/dteta (cm²/rad)
		//											radian         MeV
		double electron_analytic_QG::Compton_dsigma_dteta(double teta, double Eo);
		double electron_analytic_QG::Compton_sigma(double Eo);

		//compton scattering
		// digma/de (cm²/MeV)
		//											radian         MeV
		double electron_analytic_QG::Compton_dsigma_dE(double teta, double Eo);


		// Transmited flux
		// Differential incident flux or fluence dF_dE (p/cm²/s/MeV or p/cm²/MeV), incident energy E (MeV), energy step dE (MeV), 
		// target material, thickness of shielding t_shield (g/cm² or µm), boolean gcm²
		// the function calculate the transmited flux (or fluence) behind a shielding of thickness t in g/cm² or µm
		// return a table of 2 values return[0] = differential flux (p/cm²/MeV) and return[1] = dw (step of energy in MeV corresponding to dE)
		double* electron_analytic_QG::transmited_flux(double dF_dE, double E, double dE, target_material* target_essai, double t_shield, bool gcm2=true);
		double* electron_analytic_QG::transmited_flux(double dF_dE, double E, double dE, compound_target_material* target_essai, double t_shield, bool gcm2=true);

		// -------------------------

		//travail mcursule 6 mars 2014
		//------------------------------------------------------------------------------------------------
		//		The following functions are useful to calculate energy differential cross section of 
		//	interaction between electron (object kinetic) and a target material (object target_material)
		//------------------------------------------------------------------------------------------------
		double electron_analytic_QG::deltaQmax(target_material target_essai, kinetic incident_particle);
		double electron_analytic_QG::deltaQdeTHETAcm(double thetacm, target_material target_essai, kinetic incident_particle);
		double electron_analytic_QG::dQsurdTHETA(double thetacm, target_material target_essai, kinetic incident_particle);
		double electron_analytic_QG::dSIGMAsurdTHETA(double thetacm, target_material target_essai, kinetic incident_particle);
		double electron_analytic_QG::dSIGMAsurdQ(double dQ, target_material target_essai, kinetic incident_particle);
		double electron_analytic_QG::Qmax(double dQ, target_material target_essai, kinetic incident_particle);

};
#endif