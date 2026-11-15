/****************************************************************
* BASIC_FUNCTION_TEST.cc
*
* Created by Christophe Inguimbert
* (C)ONERA/DESP 2009
*
* Neither the authors of this software system, nor their employing 
* institutes,nor the agencies providing financial support for this 
* work  make  any representation or  warranty, express or implied, 
* regarding  this  software system or assume any liability for its 
* use.                                                             
*
* Creation:      8/12/2009
* Last Modified: 8/12/2009
*
*****************************************************************/

// -------------------------------------------------------------------------------------------------------------------------------
//                       TEST OF DLL C++ BASIC_FUNCTION
//
// this code is used to test the BASIC_FUNCTION_ONELIB.lib that simulate 
// basic mathematic functions
//
// -------------------------------------------------------------------------------------------------------------------------------



#include "BASIC_FUNCTION_decl.h"


#include <stdlib.h>
#include <cstdio>
#include <iomanip>
#include <string>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <list>
#include <fstream>



using namespace std;



int main()
{

	// Dose calculation OMERE-TRAD-database full extended energy


	int i, j, k, ii;
	double  E, dE, Emax, Emin, r, dr, rmin, rmax, var;
	// *** for TRAD-OMERE database ***
	const int N = 1000; // default value  used during first calculations 
	const int NE = 63;
	double E_elec[NE] = { 0.0001, 0.0002, 0.0003, 0.0004, 0.0005, 0.0006, 0.0007, 0.0008, 0.0009, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.014499, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06, 0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0 };
	const int Nangle = 19;
	double Teta_inc[Nangle] = { 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0 };
	double dTeta_inc[Nangle] = { 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0 };


	// *** for TRAD-OMERE database ***
	// 
	// declaration du tableau des dose en fonction de la profondeur
	// i = N nb of depth
	// j = Number of energy
	// k = Number of angles - 1 because 90° is removed the dose is nul in that case by default but we add + 1 colum to define the thicknesses
	// Output_Dose[N][NE][0] = range of depths
	static double Output_Dose[N][NE][Nangle] = { 0 };
	static double Output_Dose_deE_intTeta[N][NE] = { 0 };
	std::vector<double> Output_Depth(N);

	compound_target_material* cible = new compound_target_material();
	cible->create_compound("Al");
	cible->print_info();

	// *** for TRAD-OMERE database ***
	rmax = 3.00; // in g/cm² estimated the maximum value for any elements of the Mendeleiev table (max for W is 0.000555 g/cm²)
	rmin = 0.0000001; // 0.0000001
	// *** for TRAD-OMERE database ***
	r = rmin;
	dr = (log(rmax) - log(rmin)) / (N - 1);
	//initialisation of tje depth range
	for (i = 0; i < N; i++) {
		Output_Depth[i] = r;
		r = r * exp(dr);
	}

	electron_analytic_QG* TestElectronDose = new electron_analytic_QG();
	double TestRange = TestElectronDose->range(E_elec[NE - 1], cible, true);
	cout << "Range electron 3 MeV: " << TestRange << " g/cm²" << endl;
	cout << "P : " << TestElectronDose->hetadeX_R(E_elec[NE - 1], TestRange / 1, TestRange, cible) << "  no unit" << endl;

	r = rmin;
	// loop on the number of thickness 1000 for TRAD-OMERE-database
	for (i = 0; i < N; i++) {
		// loop on the number of incident energy 20 for TRAD-OMERE-database
		for (j = 0; j < NE; j++) {
			// loop on the number of angle of  incidence 20 for TRAD-OMERE-database
			for (k = 0; k < Nangle; k++) {
				//ii = trouverIndice(Output_Depth, r / cos(Teta_inc[k] * 3.1415 / 180));
				//Output_Dose[i][j][k] = TestElectronDose->Dose(E_elec[j], r / cos(Teta_inc[k] * 3.1415 / 180), cible) / cos(Teta_inc[k] * 3.1415 / 180);
				Output_Dose[i][j][k] = TestElectronDose->Dose(E_elec[j], r / cos(Teta_inc[k] * 3.1415 / 180), Teta_inc[k], cible) / cos(Teta_inc[k] * 3.1415 / 180);
				Output_Dose_deE_intTeta[i][j] += 0.25 / 4 / 3.1415 * Output_Dose[i][j][k] * sin(Teta_inc[k] * 3.1415 / 180) * cos(Teta_inc[k] * 3.1415 / 180) * dTeta_inc[k];
				//fichier << "\t" << TestElectronDose->Dose(E_elec[j], r / cos(Teta_inc[k] * 3.1415 / 180), cible) / cos(Teta_inc[k] * 3.1415 / 180) << "\t";
			}
		}
		r = r * exp(dr);
	}


	// data intergrated other the angles 1/2xDosexsin(Q)cos(Q)dQ
	// 1/2 is for a single semi infinite slab (to be checked !!!!)
	ofstream DoseFile("Al_E.map", ios::out | ios::trunc);
	if (DoseFile) {
		DoseFile << "# Dose in Gray.cm2/e- in Aluminum for 63 electron energies of" << endl;
		DoseFile << "#{ 0.0001, 0.0002, 0.0003, 0.0004, 0.0005, 0.0006, 0.0007, 0.0008, 0.0009, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.014499, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06,  0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0  MeV" << endl;
		DoseFile << "# integration is made other a lambertain distribution (cos(Q)) for a single semi infinite slab other the list of following incidence angles : " << endl;
		DoseFile << "#{ 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0 degres" << endl;
		DoseFile << "# Dose(E,x) = 1/4 * 1/4pi* sum Dose(E,x,Q) sin(Q)cos(Q)dQ " << endl;
		DoseFile << "# factor 1/4 is accouting for integration of lambertian flux on a single surface , 1/4pi is to change the dF/DE (cm-2/MeV) in dF/dEdOmega (cm²/MeV/str)" << endl;
		DoseFile << "# in Monte Carlo an equivalent dose calculation with an isotropic flux on a semi infinite single slab (alf space) shall be calculated with 1/4 dF/dE" << endl;
		DoseFile << "# that correponds to the analytical calculation to a factor 1/4 in the expression integrated above" << endl;
		DoseFile << "# For a double infinite single slab the analytical calculation muse be multiplied by 2 as well as the flux used in Monte Carlo 1/2dF/dE = 2 w x 1/4 dF/dE " << endl;
		DoseFile << "# absciss are in g/cm²" << endl;
		DoseFile << "# Yaxis are in Gray.cm2 per incident electrons it means Gray par unit fluence" << endl;
		DoseFile << "# To calculate the dose(x) for an dF/dE spectrum these data shall be summed as is :" << endl;
		DoseFile << "# Dose(x) = sum dF/dE Dose(E,x) dE  " << endl;
		DoseFile << "#" << endl;
		DoseFile << std::scientific << std::setprecision(8);
		// loop on the number of thickness 1000 for TRAD-OMERE-database
		for (i = 0; i < N; i++) {
			DoseFile << Output_Depth[i];
			// loop on the number of incident energy 20 for TRAD-OMERE-database
			for (j = 0; j < NE; j++) {
				DoseFile << " " << Output_Dose_deE_intTeta[i][j];
			}
			DoseFile << endl;
		}
	}
	// data for all energies and all angles
	ofstream fichier("Al_teta.map", ios::out | ios::trunc);
	if (fichier) {
		fichier << "# Dose in Gray.cm2/e- in Aluminum for 29 electron energies of" << endl;
		fichier << "#{ 0.0001, 0.0002, 0.0003, 0.0004, 0.0005, 0.0006, 0.0007, 0.0008, 0.0009, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.014499, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06,  0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0  MeV" << endl;
		fichier << "#{ 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0 degres" << endl;
		fichier << "# absciss are in g/cm²" << endl;
		fichier << "# Yaxis are in Gray.cm2 per incident electrons it means Gray par unit fluence" << endl;
		fichier << "# for a given energy dose profiles are provided for the different angles" << endl;
		fichier << "# (E0,0°), (E0, 5°), (E0, 10°)....(E1,0°), (E1, 5°), (E1, 10°)...  " << endl;
		fichier << "#" << endl;
		fichier << std::scientific << std::setprecision(8);
		// loop on the number of thickness 1000 for TRAD-OMERE-database
		for (i = 0; i < N; i++) {
			fichier << Output_Depth[i];
			// loop on the number of incident energy 20 for TRAD-OMERE-database
			for (j = 0; j < NE; j++) {
				// loop on the number of angle of  incidence 20 for TRAD-OMERE-database
				for (k = 0; k < Nangle; k++) {
					fichier << " " << Output_Dose[i][j][k];
				}
			}
			fichier << endl;
		}
	}
	//Dose calculation OMERE - TRAD - database full extended energy
	// Dose calculation OMERE-TRAD-database full extended energy


	int i, j, k, ii;
	double  E, dE, Emax, Emin, r, dr, rmin, rmax, var;
	// *** for TRAD-OMERE database ***
	const int N = 1000; // default value  used during first calculations 
	const int NE = 63;
	double E_elec[NE] = { 0.0001, 0.0002, 0.0003, 0.0004, 0.0005, 0.0006, 0.0007, 0.0008, 0.0009, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.014499, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06, 0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0 };
	const int Nangle = 19;
	double Teta_inc[Nangle] = { 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0 };
	double dTeta_inc[Nangle] = { 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0 };


	// *** for TRAD-OMERE database ***
	// 
	// declaration du tableau des dose en fonction de la profondeur
	// i = N nb of depth
	// j = Number of energy
	// k = Number of angles - 1 because 90° is removed the dose is nul in that case by default but we add + 1 colum to define the thicknesses
	// Output_Dose[N][NE][0] = range of depths
	static double Output_Dose[N][NE][Nangle] = { 0 };
	static double Output_Dose_deE_intTeta[N][NE] = { 0 };
	std::vector<double> Output_Depth(N);

	compound_target_material* cible = new compound_target_material();
	cible->create_compound("Al");
	cible->print_info();

	// *** for TRAD-OMERE database ***
	rmax = 3.00; // in g/cm² estimated the maximum value for any elements of the Mendeleiev table (max for W is 0.000555 g/cm²)
	rmin = 0.0000001; // 0.0000001
	// *** for TRAD-OMERE database ***
	r = rmin;
	dr = (log(rmax) - log(rmin)) / (N - 1);
	//initialisation of tje depth range
	for (i = 0; i < N; i++) {
		Output_Depth[i] = r;
		r = r * exp(dr);
	}

	electron_analytic_QG* TestElectronDose = new electron_analytic_QG();
	double TestRange = TestElectronDose->range(E_elec[NE - 1], cible, true);
	cout << "Range electron 3 MeV: " << TestRange << " g/cm²" << endl;
	cout << "P : " << TestElectronDose->hetadeX_R(E_elec[NE - 1], TestRange / 1, TestRange, cible) << "  no unit" << endl;

	r = rmin;
	// loop on the number of thickness 1000 for TRAD-OMERE-database
	for (i = 0; i < N; i++) {
		// loop on the number of incident energy 20 for TRAD-OMERE-database
		for (j = 0; j < NE; j++) {
			// loop on the number of angle of  incidence 20 for TRAD-OMERE-database
			for (k = 0; k < Nangle; k++) {
				//ii = trouverIndice(Output_Depth, r / cos(Teta_inc[k] * 3.1415 / 180));
				//Output_Dose[i][j][k] = TestElectronDose->Dose(E_elec[j], r / cos(Teta_inc[k] * 3.1415 / 180), cible) / cos(Teta_inc[k] * 3.1415 / 180);
				Output_Dose[i][j][k] = TestElectronDose->Dose(E_elec[j], r / cos(Teta_inc[k] * 3.1415 / 180), Teta_inc[k], cible) / cos(Teta_inc[k] * 3.1415 / 180);
				Output_Dose_deE_intTeta[i][j] += 0.25 / 4 / 3.1415 * Output_Dose[i][j][k] * sin(Teta_inc[k] * 3.1415 / 180) * cos(Teta_inc[k] * 3.1415 / 180) * dTeta_inc[k];
				//fichier << "\t" << TestElectronDose->Dose(E_elec[j], r / cos(Teta_inc[k] * 3.1415 / 180), cible) / cos(Teta_inc[k] * 3.1415 / 180) << "\t";
			}
		}
		r = r * exp(dr);
	}


	// data intergrated other the angles 1/2xDosexsin(Q)cos(Q)dQ
	// 1/2 is for a single semi infinite slab (to be checked !!!!)
	ofstream DoseFile("Al_E.map", ios::out | ios::trunc);
	if (DoseFile) {
		DoseFile << "# Dose in Gray.cm2/e- in Aluminum for 63 electron energies of" << endl;
		DoseFile << "#{ 0.0001, 0.0002, 0.0003, 0.0004, 0.0005, 0.0006, 0.0007, 0.0008, 0.0009, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.014499, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06,  0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0  MeV" << endl;
		DoseFile << "# integration is made other a lambertain distribution (cos(Q)) for a single semi infinite slab other the list of following incidence angles : " << endl;
		DoseFile << "#{ 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0 degres" << endl;
		DoseFile << "# Dose(E,x) = 1/4 * 1/4pi* sum Dose(E,x,Q) sin(Q)cos(Q)dQ " << endl;
		DoseFile << "# factor 1/4 is accouting for integration of lambertian flux on a single surface , 1/4pi is to change the dF/DE (cm-2/MeV) in dF/dEdOmega (cm²/MeV/str)" << endl;
		DoseFile << "# in Monte Carlo an equivalent dose calculation with an isotropic flux on a semi infinite single slab (alf space) shall be calculated with 1/4 dF/dE" << endl;
		DoseFile << "# that correponds to the analytical calculation to a factor 1/4 in the expression integrated above" << endl;
		DoseFile << "# For a double infinite single slab the analytical calculation muse be multiplied by 2 as well as the flux used in Monte Carlo 1/2dF/dE = 2 w x 1/4 dF/dE " << endl;
		DoseFile << "# absciss are in g/cm²" << endl;
		DoseFile << "# Yaxis are in Gray.cm2 per incident electrons it means Gray par unit fluence" << endl;
		DoseFile << "# To calculate the dose(x) for an dF/dE spectrum these data shall be summed as is :" << endl;
		DoseFile << "# Dose(x) = sum dF/dE Dose(E,x) dE  " << endl;
		DoseFile << "#" << endl;
		DoseFile << std::scientific << std::setprecision(8);
		// loop on the number of thickness 1000 for TRAD-OMERE-database
		for (i = 0; i < N; i++) {
			DoseFile << Output_Depth[i];
			// loop on the number of incident energy 20 for TRAD-OMERE-database
			for (j = 0; j < NE; j++) {
				DoseFile << " " << Output_Dose_deE_intTeta[i][j];
			}
			DoseFile << endl;
		}
	}
	// data for all energies and all angles
	ofstream fichier("Al_teta.map", ios::out | ios::trunc);
	if (fichier) {
		fichier << "# Dose in Gray.cm2/e- in Aluminum for 29 electron energies of" << endl;
		fichier << "#{ 0.0001, 0.0002, 0.0003, 0.0004, 0.0005, 0.0006, 0.0007, 0.0008, 0.0009, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.014499, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06,  0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0  MeV" << endl;
		fichier << "#{ 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0 degres" << endl;
		fichier << "# absciss are in g/cm²" << endl;
		fichier << "# Yaxis are in Gray.cm2 per incident electrons it means Gray par unit fluence" << endl;
		fichier << "# for a given energy dose profiles are provided for the different angles" << endl;
		fichier << "# (E0,0°), (E0, 5°), (E0, 10°)....(E1,0°), (E1, 5°), (E1, 10°)...  " << endl;
		fichier << "#" << endl;
		fichier << std::scientific << std::setprecision(8);
		// loop on the number of thickness 1000 for TRAD-OMERE-database
		for (i = 0; i < N; i++) {
			fichier << Output_Depth[i];
			// loop on the number of incident energy 20 for TRAD-OMERE-database
			for (j = 0; j < NE; j++) {
				// loop on the number of angle of  incidence 20 for TRAD-OMERE-database
				for (k = 0; k < Nangle; k++) {
					fichier << " " << Output_Dose[i][j][k];
				}
			}
			fichier << endl;
		}
	}
	//Dose calculation OMERE - TRAD - database full extended energy
}