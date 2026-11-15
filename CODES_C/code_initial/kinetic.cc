/****************************************************************
* kinetic.cc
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

#include "../include/kinetic_decl.h"
#include "../include/physical_constant_decl.h"

kinetic::kinetic(double t, int z, int a, string particule){
physical_constant Phy;

 T = t;                           	  	// MeV
 Z = z;					  				// UMA
 A = a;					  				// UMA
 if (A==0){M = Phy.me;} 	  			// MeV electron
 else {M = (A-Z)*Phy.mn+Z*Phy.mp;}		// MeV ions
 E = T+M;                            	// MeV
 gamma = T/M+1.0;                    	// MeV
 beta = pow((1-1/(gamma*gamma)), 0.5);  // SU
 v=beta*Phy.c*100;			  			// cm/s
 					
 part = particule;
}


kinetic::kinetic(const kinetic& incidente){
physical_constant Phy;
//Phy.print_info;

	T=incidente.T;							// (MeV)
	E=incidente.E;							// (MeV)
	A=incidente.A;							// (UMA)
	Z=incidente.Z;							// (UMA)
	M=incidente.M;							// (MeV)
	gamma=incidente.gamma;					// (MeV)
	beta=incidente.beta;					// (SU)
	v=incidente.v;							// (cm/s)
 					
	part = incidente.part;		
	
}


kinetic& kinetic::operator=(const kinetic& incidente){
physical_constant Phy;
//Phy.print_info;

if (this != & incidente){
	
	T=incidente.T;							// (MeV)
	E=incidente.E;							// (MeV)
	A=incidente.A;							// (UMA)
	Z=incidente.Z;							// (UMA)
	M=incidente.M;							// (MeV)
	gamma=incidente.gamma;					// (MeV)
	beta=incidente.beta;					// (SU)
	v=incidente.v;							// (cm/s)
	
	part = incidente.part;
}

return *this;
}





kinetic::~kinetic(){

 T = 0.0;           // MeV
 E = 0.0;           // MeV
 A = 0;				// UMA
 Z = 0;				// UMA
 M = 0.0;			// UMA
 gamma = 0.0;       // MeV
 beta = 0.0;    	// SU
 v=0.0;			  	// cm/s
 
 part = " ";
}



void kinetic::print_info(){
	cout <<" ------------------------------------------------------------"<<endl;
	cout <<"                KINETIC of INCIDENT PARTICLE"<<endl;
	cout <<" "<<endl;
	cout <<"    - Incident particle : "<<part<<"   Z = "<<Z<<"   A = "<<A<<"   M = "<<M<<" MeV"<<endl;
	cout <<"    - Kinetic energy    T    = "<< T  <<" MeV"<<endl;
	cout <<"    - Total   energy    E    = "<< E  <<" MeV"<<endl;
	cout <<"    -                  gamma = "<< gamma <<" SU"<<endl;
	cout <<"    -                  beta  = "<<beta<<" SU"<<endl;
	cout <<"    - Incident speed   v     = "<<v<<" cm/s"<<endl;
	cout <<" "<<endl;
	cout <<" ------------------------------------------------------------"<<endl;
}


void kinetic::set_T(double var){
physical_constant Phy;

 T = var;								// MeV
 if (A==0){M = Phy.me;} 	  			// MeV electron
 else {M = (A-Z)*Phy.mn+Z*Phy.mp;}		// MeV ions
 E = T+M;                            	// MeV
 gamma = T/M+1.0;                    	// MeV
 beta = pow((1-1/(gamma*gamma)), 0.5);  // SU
 v=beta*Phy.c*100;						// cm/s
 
}

void kinetic::set_A(int var){
physical_constant Phy;

 A = var;                           // UMA
 if (A==0){M = Phy.me;} 	  		// MeV electron
 else {M = (A-Z)*Phy.mn+Z*Phy.mp;}	// MeV ions
}

void kinetic::set_Z(int var){
physical_constant Phy;

 Z = var;                           // UMA
 if (A==0){M = Phy.me;} 	  		// MeV electron
 else {M = (A-Z)*Phy.mn+Z*Phy.mp;}	// MeV ions
}

void kinetic::set_part(string var){

part = var;
}

