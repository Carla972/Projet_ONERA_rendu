/****************************************************************
* BASIC_FUNCTION_ONELIB_decl.h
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
* Creation:      12/12/2009
* Last Modified: 18/03/2014
*
*****************************************************************/


#ifndef	_BASIC_FUNCTION_ONELIB_DECL_H_
#define	_BASIC_FUNCTION_ONELIB_DECL_H_

#define WINVER		0x0501
#define WIN32_LEAN_AND_MEAN
#include <windows.h>

//	#pragma warning( disable : 4146 ) /* no "unsigned" warnings */

#ifdef	_DECL_API
#undef	_DECL_API
#endif
#ifdef _MODULE_8660E44A_48F8_4702_85D4_B5D34A79CFDF_
#define _DECL_API _MODULE_API
#else
#define _DECL_API __declspec(dllimport)
#endif

//---------------------------Definitions for the Normal Distribution function-----------------------------------------------------------------
#define PI 3.14159265359
#define RAND ((double) rand())/((double) RAND_MAX) //RAND is a macro which returns a pseudo-random numbers from a uniform distribution on the interval [0 1]
#define RANDN sqrt(-2.0*log(RAND))*cos(2.0*PI*RAND) //RANDN is a macro which returns a pseudo-random numbers from a normal distribution with mean zero and standard deviation one. 
													//This macro uses Box Muller's algorithm.
//--------------------------------------------------------------------------------------------------------------------------------------------

// ---------------------------------------------------------------------------------------------------
// Declaration of basic classes
#include "physical_constant_decl.h"		// some physical constants
#include "kinetic_decl.h"				// definition of a particle with its kinetic energy	
#include "target_material_decl.h"		// definition of single material Z, A, ro, name	
#include "liste_decl.h"					// liste for defining compound material with target materail object
#include "compound_target_material_decl.h" // list of target material
#include "electron_analytic.h"
#include "electron_analytic_QG.h"
#include "proton_analytic.h"
#include "electron_spectre.h"
#include "electron_slide.h"
#include "spectre_transmis.h"
#include "nuclear_reaction_database.h"
#include "DCNU_database.h"
#include "io_data.h"
#include "donnees.h"

//#include "RandomLib/Random.hpp"
//#include "RandomLib/NormalDistribution.hpp"
//#include "RandomLib/RandomSelect.hpp"

// ---------------------------------------------------------------------------------------------------
// ---------------------------------------------------------------------------------------------------
// ---------------------------------------------------------------------------------------------------
// Declaration of Basic functions
// ---------------------------------------------------------------------------------------------------
// ---------------------------------------------------------------------------------------------------
// ---------------------------------------------------------------------------------------------------

	//declaration of a pointer of a function
	//--------------------------------------
	//_MODULE_API int (*derivs)(int, double*, double*, double*);
	// affectation & utilisation
	// int (*toto)(int, double*, double*, double*);
	// toto = &	fonction_a_coder;  toto est un pointeur de fonction
	//(*toto)(entier,TableauDouble1, TableauDouble2, TableauDouble3);
	// proceduredappel (double, double, int (*toto)(int, double*, double*, double*)){ tata ();};
	// int (*tata)(int, double*, double*, double*);
	// tata = &	fonction_a_coder;  tata est un pointeur de fonction	
	// proceduredappel (x, y,tata); 

	// SIMPLE MATHEMATICAL FUNCTIONS
	// *****************************

	// return 1 if the first argument is greater than the second one (first is variable, second is the parameter)
	_DECL_API  double step_function(double, double); 
	_DECL_API  double step_function(int, int); 

	// return 1 if the first argument is equal to the second one (first is variable, second is the parameter)
	_DECL_API  double Kronecker(double, double); 
	_DECL_API  double Kronecker(int, int); 
	
	// Ap,n = n!/(n-p)!
	_DECL_API int Arrangement (int, int);

	// Cp,n = n!/(p!(n-p)!)
	_DECL_API int Combination (int, int);

	// 2.Cp,n + n = n!/(n-2)!+n = n²
	_DECL_API int Nb_possible_couple(int);

	// factorielle
	_DECL_API double fact(int);
	
	// EXP(-nu)*(nu^n)/(FACT(n))
	// Sum of probability = 1
	_DECL_API double PoissonProba(double, int);

	// tirage aléatoire d'un nombre entre 0 et 1 suivant une loi de Poisson
	// Sum of probability = 1
	_DECL_API int Gpoisson(double);

	_DECL_API int GpoissonRandom(double);

	//--------------------------------------------------------------------------------------
	//						Ajout 11 juin 2014
	//--------------------------------------------------------------------------------------
	_DECL_API double Rndm();
	_DECL_API double Polynomialeval(double x, double* a, unsigned int N);
	_DECL_API double Polynomial1eval(double x, double* a, unsigned int N);
	_DECL_API double LnGamma(double x);
	_DECL_API double Gaus(double mean, double sigma);
	_DECL_API int Poisson(double mean);
	_DECL_API double PoissonD(double mean);
	//--------------------------------------------------------------------------------------

	// tirage aléatoire d'un nombre entre 0 et 1 suivant une loi de Poisson

	_DECL_API double Normal_Distribution(double, double);

	// return the value of table y corresponding to x in table x
	// This method is valid only for monotonous increasing or decreasing functions
	// the Bisection method is used
	// xmin, xmax, ymin, ymax are the min & max values of the tables tabx and taby
	// the last boolean is used to define values out of the range
	// Extra_low_limit_null = true => si x < xmin is out of the tabx range y = 0
	// Extra_low_limit_null = false => si x < xmin is in of the tabx range y = y[0]
	// Extra_high_limit_null = true => si x > xmax is out of the tabx range y = 0
	// Extra_high_limit_null = false => si x > xmax is in of the tabx range y = y[Nmax]
	// interolation can be done liearly in x and y
	//									   x linear but y follow a logarithm
	//									   x logarithmic and y linear <=> exponential function
	//									   x and y logarithmic <=> linear law
	//										 FALSE FALSE = LINEAR
	//										 TRUE TRUE   = LINEAR
	//										 FALSE TRUE  = EXPONENTIAL (linear in lin log)
	//										 TRUE FALSE  =	LOGARITHME (logarithm in lin lin)


//                    x     tabx     taby     xlog scale, y log scale, Extra_low_limit_null, Extra_high_limit_null
	_DECL_API double interpol(double, double*, double*, int, bool, bool, bool, bool);

	_DECL_API double Random(double);
	_DECL_API double Random(int);
	_DECL_API double Random_a_b (double, double);
	
	// Runge Kutta solver
	// y is the function to be solved dy/dx = f(x,y) this is a table of n elements
	// dy/dx is the derivative of y, this is a function of n elements
	// n is the number of points of the function y to be estimated
	// h is the width of the step
	// yout is the table of the y function calculated 

	// given values for the variables y[1, n] and their derivate dydx[1, n] known at x,
	// use the fourth-order Runge Kutta method to advance the solution over an interval
	// h and return the incremented variables as yout[1, n], whixh need not be a distinct
	// array from y. The user suplies the function dervivs(x, y, dydx), which  returns
	// derivatives dydx at x.
	// The last parameter of the function is a pointer to the derivative function.
	// this pointer will be use in the function RungeKuttaSolver_4 to get f(x, y).
	// the derivs function return a table dydx corresponding to the derivative of the
	// table y along the table of x values  : derivs (x, y , dydx)
	// x table of doubles n elements, y a tables of n double and dydx a table of n double
	// x[n], y[n], yout[n], dydx[n]
	// n is of course the number of derivative function that can be calculated and not the number
	// of x values whichi is represented by ntsep in the other functions
	//										y      dy/dx    n     x       h       yout   fonction pointer to the derivative
	//                                                                                          n     x       y[]   dy/dx[](x)       
	_DECL_API double RungeKuttaSolver_4(double*, double*, int, double, double, double*, int(int, double, double*, double*)  );
	// Runge Kutta second order
	_DECL_API double RungeKuttaSolver_2(double*, double*, int, double, double, double*, int(int, double, double*, double*)  );
	// Runge Kutta calculation accuracy procedure
	// vstart : initial y value
	// nvar : number of point of initial vstart function
	// x1	: min value of X axis of the function solution of the differential equation
	// x2	: max value of X axis of the function solution of the differential equation
	// nstep: number of points of the plotted function
	// x2 must be > x1 if it is not the case by default x2 is set to 10*x1
	//
	// Starting from initial values vstart[1, nvar], known at x1 use the fourth order
	// Runge Kutta to advance nstep equal increments to x2. The user suplied the derivative
	// function dy/dx = f(x, y) function.
	// vstart[nvar], xout[nvar], yout[nvar][nstep]
	//                                         vstart  nvar  x1      x2   nstep   xout    yout pointer to the derivative function derivs
	//                                                                                               n     x       y[]   dy/dx[](x)
	_DECL_API double RungeKuttaDumb_4_Lin  (double*, int, double, double,int,double*, double**,int(int, double, double*, double*));

	// in logarithmic scale x1 must be different from 0 else the minimum value is taken by default equal to x1/10.0
	_DECL_API double RungeKuttaDumb_4_Log  (double*, int, double, double,int,double*, double**,int(int, double, double*, double*));
	
	
	_DECL_API double RungeKuttaDumb_2_Lin  (double*, int, double, double,int,double*, double**,int(int, double, double*, double*));
	_DECL_API double RungeKuttaDumb_2_Log  (double*, int, double, double,int,double*, double**,int(int, double, double*, double*));

#endif	// _BASIC_FUNCTION_DLL_H_
