/****************************************************************
* kinetic_decl.h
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

#ifndef KINETIC_H
#define KINETIC_H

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
//#include "./target_material.h"
#include "../include/physical_constant_decl.h"

using namespace std;

class _DECL_API kinetic{
	public  : double	T;		// Kinetic energy		(MeV)
	          double	E;		// Total Energy			(MeV)
		  double	beta;		// v/c				(SU)
		  double	gamma;		// sqrt(1-beta^2)		(SU)
		  double	v;			// speed	     		(cm/s)
		  int		A;			// atomic mass			(UMA)
		  int		Z;			// atomic number		(UMA)
		  double	M;			// mass of incident particle	(MeV)
		  string	part;		// name of particle
		  
		  
	public  :   kinetic(double T, int Z, int A, string part);
		   ~kinetic();
		    kinetic(const kinetic&); 							// copy constructor
		    kinetic & operator = (const kinetic&);
		    void print_info();
		    void set_T(double);
		    void set_A(int);
		    void set_Z(int);
		    void set_part(string);
		    int get_Z(){return Z;};
		    int get_A(){return A;};
		    double get_T(){return T;};
		    double get_M(){return M;};
		    double get_beta(){return beta;};
    		double get_v(){return v;};

};		  

#endif
