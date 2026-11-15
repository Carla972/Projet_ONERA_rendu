/****************************************************************
* target_material_decl.h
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
* Last Modified: 22/02/2011
*
*****************************************************************/


#ifndef TARGET_MATERIAL_H
#define TARGET_MATERIAL_H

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

class _DECL_API target_material{
	private : 
			int       Z;     						// Atomic number							SU      
			int       A;     						// Mass   number							SU
			double    Ro;    						// density                 					(g/cm3)
			double    Td;    						// Displacement Energy     					(MeV)
			double    Ti;    						// Mean ionisdation Energy 					(MeV)
			double    heta;  						// atomic density	   						(atom/cm3)
			double    ratome;						// atomic ray	      	   					(cm)
			double    matome;						// atomic mass	           					(MeV)
			double    effective_mass; 				// masse effective 	   						(MeV)
			double    Mmol;           				// molar mass 								(g/mol)
			double    Cluster_size;					// size of a cluster 						(A)
			double    Cluster_density;				// density of displacement of a cluster 	(cm-3)
            string    Name;
			double    Ionization_Energy;			// Ionization_Energy 
        
	public :  

		  //empty constructor
		  target_material(){};

          //constructor
		  target_material(string Name,int Z,int A, double Ro, double Mmol, double Td=21.0e-6, double Ti=45e-3, double Cluster_size=1.0, double Cluster_density=1.0, double ionization_Energy=0.0 );
			
		  //target_material constructor using its name as parameter
		  target_material(string name);

		  //target_material constructor using its atomic number as parameter 
		  target_material(int NumeroAtomique);

		  //target_material creation method using its name as parameter
		  void set_target_material(string name);

		  //target_material creation method using atomic number as parameter
          void set_target_material(int NumeroAtomique);

		  // copy constructor
		  target_material(const target_material&); 								
		  
		   // = overload
		  target_material & operator = (const target_material&); 					
		  
           // destroyer
		  ~target_material(); 

		  void print_info();
		  int  get_A(){return A;};
		  void set_A(int var){ A = var;};
		  int  get_Z(){return Z;};
		  void set_Z(int var){ Z = var;};
		  double get_Ro(){return Ro;};
		  void   set_Ro(double var){Ro = var;};
		  double get_Td(){return Td;};
		  void   set_Td(double var){Td = var;};
		  double get_Ti(){return Ti;};
		  void   set_Ti(double var){Ti = var;};
		  double get_heta(){return heta;};
		  void   set_heta(double var){heta = var;};
		  double get_ratome(){return ratome;};
		  void   set_ratome(double var){ratome = var;};
		  double get_matome(){return matome;};
		  void   set_matome(double var){matome = var;};
		  double get_effective_mass(){return effective_mass;};
		  void   set_effective_mass(double var){effective_mass = var;};
		  
		  void initialise_target_material(string name,int z, int a, double ro, double mmol, double td, double ti, double cluster_size, double cluster_density,double ionization_Energy );
		  void   set_Mmol(double var){Mmol = var;};
		  double get_Mmol(){return Mmol;};
		  double get_Cluster_size(){return Cluster_size;};
		  void   set_Cluster_size(double var){Cluster_size = var;};
		  double get_Cluster_density(){return Cluster_density;};
		  void   set_Cluster_density(double var){Cluster_density = var;};
		  string  get_Name(){return Name;};
		  void set_Name(string var){ Name = var;};
          double  get_Ionization_Energy(){return Ionization_Energy;};
          void set_Ionization_Energy(double var){Ionization_Energy = var;};
          void   reset_target_material();
          
};

#endif
