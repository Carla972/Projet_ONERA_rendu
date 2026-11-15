/****************************************************************
* compound_target_material_decl.h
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
* Creation:      22/02/2011
* Last Modified: 18/03/2014
*
*****************************************************************/

#ifndef COMPOUND_TARGET_MATERIAL_H
#define COMPOUND_TARGET_MATERIAL_H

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



#include "target_material_decl.h"
#include "liste_decl.h"
#include "kinetic_decl.h"



class _DECL_API compound_target_material:public liste, public target_material {

	public :int nbcomposant;
			
			//coumpound_target_material's name
			string natci;
             
			//coumpound_target_material's density
			double Ro_comp;

			//names of the coumpound_target_material's components 
			string *nat_cible;

			//compound_material's components atomic numbers
			//atomic numbers of the coumpound_target_material's components
			int  *Z_cible_comp;

			//atomic densities of the coumpound_target_material's components
			double *heta_stochio;

            //mass percent of the compound_material's components
			double *Mass_fraction;

			//average of the compound_material's components atomic numbers
			double MoyenneZ;

            //average of the compound_material's components molar mass
			double MoyenneA;

            //ionization_energy of the compound_material's components
			double *Ionization_energyy;
			
	public :	

			// Accesseurs et modificateurs

			inline double compound_target_material::get_MoyenneZ(){return MoyenneZ;}
			inline double compound_target_material::get_MoyenneA(){return MoyenneA;}
			inline double compound_target_material::get_nbcomposant(){return nbcomposant;}
			inline double compound_target_material::get_Ro_comp(){return Ro_comp;}
			inline string compound_target_material::get_natci(){return natci;}

			inline double compound_target_material::get_Ionization_energyy(int I){return Ionization_energyy[I];}
			inline double compound_target_material::get_heta_stochio(int I){return heta_stochio[I];}
			inline double compound_target_material::get_Z_cible_comp(int I){return Z_cible_comp[I];}
			inline double compound_target_material::get_Mass_fraction(int I){return Mass_fraction[I];}
		
		    //coumpound_target_material empty constructor
		    compound_target_material (){};

			//coumpound_target_material constructor using its name as parameter
		    compound_target_material(string name);

            //coumpound_target_material constructor
			compound_target_material::compound_target_material(string name,string* nom,int nbelement,int* z,double* densiteAt, double densite, double* densiteMass);
			
			//compound_target_material(int nbcomposant1,string natci1, double Ro_comp1, string *nat_cible1, int  *Z_cible_comp1, double *heta_stochio1, double *Mass_fraction1, double MoyenneZ1, double MoyenneA1);
			void print_info();

			//coumpound_target_material creation method using its name as parameter
			void create_compound(string name);

			/*coumpound_target_material creation method using for parameters : 
			the coumpound_target_material's name,the names of the coumpound_target_material's components ,the number of components,the atomic numbers of the compound_material's components,
			the atomic densities of the compound_material's components ,the compound_target_material's density, the mass percent of the compound_material's components*/
			void create_compound(string name,string* nom,int nbelement,int* z,double* densiteAt, double densite,double* densiteMass);
			
			// return proton & heavy ions electronic stopping power in Mev/mg.cm².
            //parameters : incidental particle's initial energy  in MeV and incidental particle's atomic number
			double LET(double Ei, int Zi);
			
            // return proton & heavy ions electronic stopping power in Mev/mg.cm².
             //parameter : a kinetic
			double LET(kinetic* particule);

            // return proton & heavy ions nuclear stopping power in Mev/mg.cm².
            //parameters : incidental particle's initial energy in MeV and incidental particle's atomic number
			double NUCLET(double Ei, int Zi);

            // return proton & heavy ions nuclear stopping power in Mev/mg.cm².
            //parameter : a kinetic
			double NUCLET(kinetic* particule);

            // return proton & heavy ions range in compoud material (µm)
            //parameters : incidental particle's initial energy in MeV, and incidental particle's atomic number
            double RANGE(double Ei, int Zi);
			
			//return proton & heavy ions range in compoud material (µm)
            //parameter : a kinetic
			double RANGE(kinetic* particule);

			// return the energie of the incident ion (MeV) for a given range (µm)
            //parameters : incidental particle's initial energy in MeV, and incidental particle's atomic number
            double RANGE_INVERSE(double h, int Zi);
};
//_DECL_API compound_target_material* create_compound (string name);
//_DECL_API compound_target_material* create_compound (char* name);
#endif
