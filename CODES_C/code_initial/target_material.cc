/****************************************************************
* target_material.cc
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

#include "../include/target_material_decl.h"



using namespace std;







//constructor
target_material::target_material(string name,int z, int a, double ro, double mmol, double td, double ti, double cluster_size, double cluster_density, double ionization_Energy ){

physical_constant Phy;
//Phy.print_info;

	Name=name;					//chaine de caractère : nom de la cible
	Z=z;						// (SU)
	A=a;						// (SU)
	Ro=ro;						// (g/cm3)
	Mmol=mmol;					// (g/mol)
	Td=td;						// (MeV)
	Ti=ti;						// (MeV)
	ratome=1.4e-13*pow(A,1./3.);            		// (cm)
	matome=(A-Z)*Phy.mn+Z*Phy.mp;					// (MeV)
	effective_mass=Phy.mp*matome/(Phy.mp+matome);	// (MeV)
	heta = Phy.Nav*Ro/Mmol;							// (atomes/cm3)
	Cluster_size=cluster_size;						// A
	Cluster_density=cluster_density;				// /cm3
	Ionization_Energy =ionization_Energy ;          // eV
}



//target_material constructor using its name as parameter
target_material::target_material(string Name){

physical_constant Phy;
//Phy.print_info;
int i;
bool Materiau_present;
Materiau_present = false;

for (i=0;i<TAILLE_SYMBOL_Z;i++) {
	
	if (Name == Symbol_Z[i] ) {

    Materiau_present = true;
    this->Name=Symbol_Z[i];						//chaine de caractère : nom de la cible
	this->Z=tab_Z[i];								// (SU)
	this->A=tab_A[i];								// (SU)
	this->Mmol=Molar_mass_Z[i];					// (g/mol)
	this->Ro=Specific_gravity_Z[i];				// (g/cm3)
	this->Td=Td_Z[i];											// (MeV)
	this->Ti=Ti_Z[i];										    // (MeV)
	ratome=1.4e-13*pow(A,1./3.);                        // (cm)
	matome=(A-Z)*Phy.mn+Z*Phy.mp;					    // (MeV)
	effective_mass=Phy.mp*matome/(Phy.mp+matome);	    // (MeV)
	heta = Phy.Nav*Ro/Mmol;							    // (atomes/cm3)
	Cluster_size=Cluster_size_Z[i];					    // A
	Cluster_density=Cluster_density_Z[i];				    // /cm3
    Ionization_Energy = Ionization_energy_Z[i];            // eV 

	}
	
}

if (Materiau_present == false) {
	cout<<"materiaux non present dans la data base"<<endl;
	//exit(-1);
}

	
}	




//target_material creation method using its name as parameter
void target_material::set_target_material(string Name)
{

physical_constant Phy;
//Phy.print_info;
int i;
bool Materiau_present;
Materiau_present = false;

for (i=0;i<TAILLE_SYMBOL_Z;i++) {
	
	if (Name == Symbol_Z[i] ) {
	
	Materiau_present = true;
    this->Name=Symbol_Z[i];						//chaine de caractère : nom de la cible
	this->Z=tab_Z[i];								// (SU)
	this->A=tab_A[i];								// (SU)
	this->Mmol=Molar_mass_Z[i];					// (g/mol)
	this->Ro=Specific_gravity_Z[i];				// (g/cm3)
	this->Td=Td_Z[i];											// (MeV)
	this->Ti=Ti_Z[i];										    // (MeV)
	ratome=1.4e-13*pow(A,1./3.);                        // (cm)
	matome=(A-Z)*Phy.mn+Z*Phy.mp;					    // (MeV)
	effective_mass=Phy.mp*matome/(Phy.mp+matome);	    // (MeV)
	heta = Phy.Nav*Ro/Mmol;							    // (atomes/cm3)
	Cluster_size=Cluster_size_Z[i];					    // A
	Cluster_density=Cluster_density_Z[i];				    // /cm3
    Ionization_Energy = Ionization_energy_Z[i];         // eV
	}
}

if (Materiau_present == false) {
	cout<<"materiaux non presents dans la data base"<<endl;
	//exit(-1);
}

	
}


//target_material constructor using its atomic number as parameter 
target_material::target_material(int NumeroAtomique){

physical_constant Phy;
//Phy.print_info;
int i;
bool Materiau_present;
Materiau_present = false;

for (i=0;i<TAILLE_SYMBOL_Z;i++) {
	
	if ( NumeroAtomique == tab_Z[i] ) {

	Materiau_present = true;
    this->Name=Symbol_Z[i];						//chaine de caractère : nom de la cible
	this->Z=tab_Z[i];								// (SU)
	this->A=tab_A[i];								// (SU)
	this->Mmol=Molar_mass_Z[i];					// (g/mol)
	this->Ro=Specific_gravity_Z[i];				// (g/cm3)
	this->Td=Td_Z[i];											// (MeV)
	this->Ti=Ti_Z[i];										    // (MeV)
	ratome=1.4e-13*pow(A,1./3.);                        // (cm)
	matome=(A-Z)*Phy.mn+Z*Phy.mp;					    // (MeV)
	effective_mass=Phy.mp*matome/(Phy.mp+matome);	    // (MeV)
	heta = Phy.Nav*Ro/Mmol;							    // (atomes/cm3)
	Cluster_size=Cluster_size_Z[i];					    // A
	Cluster_density=Cluster_density_Z[i];				// /cm3
    Ionization_Energy = Ionization_energy_Z[i];         // eV

	}
	}

if (Materiau_present == false) {
	cout<<"materiaux non presents dans la data base"<<endl;
	//exit(-1);
}

//this->print_info();	
}





//target_material creation method using atomic number as parameter
void target_material::set_target_material(int NumeroAtomique){

physical_constant Phy;
//Phy.print_info;
int i;
bool Materiau_present;
Materiau_present = false;

for (i=0;i<TAILLE_SYMBOL_Z;i++) {
	
	if ( NumeroAtomique == tab_Z[i] ) {
	
	Materiau_present = true;
    this->Name=Symbol_Z[i];						//chaine de caractère : nom de la cible
	this->Z=tab_Z[i];								// (SU)
	this->A=tab_A[i];								// (SU)
	this->Mmol=Molar_mass_Z[i];					// (g/mol)
	this->Ro=Specific_gravity_Z[i];				// (g/cm3)
	this->Td=Td_Z[i];											// (MeV)
	this->Ti=Ti_Z[i];										    // (MeV)
	ratome=1.4e-13*pow(A,1./3.);                        // (cm)
	matome=(A-Z)*Phy.mn+Z*Phy.mp;					    // (MeV)
	effective_mass=Phy.mp*matome/(Phy.mp+matome);	    // (MeV)
	heta = Phy.Nav*Ro/Mmol;							    // (atomes/cm3)
	Cluster_size=Cluster_size_Z[i];					    // A
	Cluster_density=Cluster_density_Z[i];				    // /cm3
    Ionization_Energy = Ionization_energy_Z[i];              // eV

	}
}
if (Materiau_present == false) {
	cout<<"materiaux non presents dans la data base"<<endl;
	//exit(-1);
}

	
}








// copy constructor
target_material::target_material(const target_material& target){
physical_constant Phy;
//Phy.print_info;

	Name=target.Name;						// (SU)
	Z=target.Z;								// (SU)
	A=target.A;								// (SU)
	Ro=target.Ro;							// (g/cm3)
	Td=target.Td;							// (MeV)
	Ti=target.Ti;							// (MeV)
	ratome=target.ratome;					// (cm)
	matome=target.matome;					// (MeV)
	effective_mass= target.effective_mass;  // (MeV)
	heta = target.heta;						// (atomes/cm3)
	Mmol=target.Mmol;						// (g/mol)
	Cluster_size=target.Cluster_size;		// A
	Cluster_density=target.Cluster_density; // /cm3
    Ionization_Energy = target.Ionization_Energy;  // eV

}



// = overload
target_material& target_material::operator=(const target_material& target){
physical_constant Phy;
//Phy.print_info;

if (this != & target){
	Name=target.Name;						// (SU)
	Z=target.Z;								// (SU)
	A=target.A;								// (SU)
	Ro=target.Ro;							// (g/cm3)
	Td=target.Td;							// (MeV)
	Ti=target.Ti;							// (MeV)
	ratome=target.ratome;					// (cm)
	matome=target.matome;					// (MeV)
	effective_mass= target.effective_mass;  // (MeV)
	heta = target.heta;						// (atomes/cm3)	
	Mmol=target.Mmol;						// (g/mol)
	Cluster_size=target.Cluster_size;		// A
	Cluster_density=target.Cluster_density; // /cm3
	Ionization_Energy =target.Ionization_Energy;   // eV

}

return *this;
}



//destroyer
target_material::~target_material(){

	Name="";
	Z=0;
	A=0;
	Ro=0.0;
	Td=0.0;
	Ti=0.0;
	ratome=0.0;
	matome=0.0;
	effective_mass=0.0;
	heta=0.0;
	Mmol=0.0;
	Cluster_size=0.0;
	Cluster_density=0.0;
	Ionization_Energy =0.0;   

}









void target_material::print_info(){
	cout <<" ------------------------------------------------"<<endl;
	cout <<"                 TARGET MATERIAL "                <<endl;
	cout <<" "<<endl;
    cout <<"    - Nom cible		 Name = "<< Name   <<" SU"    <<endl;
	cout <<"    - Atomic number  Z    = "<< Z      <<" SU"       <<endl;
	cout <<"    - Mass   number  A    = "<< A      <<" SU"       <<endl;
	cout <<"    - density        Ro   = "<< Ro     <<" g/cm3"    <<endl;
	cout <<"    - molar mass     Mmol = "<< Mmol   <<" g/cm3"    <<endl;
	cout <<"    - atomic density heta = "<< heta   <<" atoms/cm3"<<endl;
	cout <<"    - atomic mass    M    = "<< matome <<" MeV"      <<endl;
	cout <<"    - atomic ray     R    = "<< ratome <<" cm"       <<endl;
	cout <<" "<<endl; 
	cout <<"    - effective proton/atom mass    meff    = "<<effective_mass<<" MeV"<<endl;
	
	cout <<"      -------------------------------"<<endl;
	cout <<"    - Displacement  Energy Td = "<< Td<<" MeV"<<endl;
	cout <<"    - Mean ionising Energy Ti = "<< Ti<<" MeV"<<endl;
	cout <<"    - Cluster  Size = "<<Cluster_size<<" A"<<endl;
	cout <<"    - Cluster_density = "<< Cluster_density<<" p/cm3"<<endl;
	cout <<"      -------------------------------"<<endl;
	cout << "    - Ionization_Energy " << Ionization_Energy <<" eV"<<endl;
	cout <<" "<<endl;
	cout <<" ------------------------------------------------"<<endl;
}




//initialization method
void   target_material::initialise_target_material(string name,int z, int a, double ro, double mmol, double td=1, double ti=1, double cluster_size=30, double cluster_density=5e17,double ionization_Energy=0.0 ){
physical_constant Phy;
//Phy.print_info;


	Name=name;						// (SU)
	Z=z;							// (SU)
	A=a;							// (SU)
	Ro=ro;							// (g/cm3)
	Mmol=mmol;						// (g/mol)
	Td=td;							// (MeV)
	Ti=ti;							// (MeV)
	ratome=1.4e-13*pow(A,1./3.);	// (cm)
	matome=(A-Z)*Phy.mn+Z*Phy.mp;	// (MeV)
	effective_mass=Phy.mp*matome/(Phy.mp+matome);   // (MeV)
	heta = Phy.Nav*Ro/Mmol;							// (atomes/cm3)
	Cluster_size=cluster_size;						// A
	Cluster_density=cluster_density;				 // /cm3
	Ionization_Energy=ionization_Energy;             // eV
}



//reset method
void   target_material::reset_target_material(){
physical_constant Phy;
	ratome=1.4e-13*pow(A,1./3.);            		// (cm)
	matome=(A-Z)*Phy.mn+Z*Phy.mp;					// (MeV)
	effective_mass=Phy.mp*matome/(Phy.mp+matome);	// (MeV)
	heta = Phy.Nav*Ro/Mmol;							// (atomes/cm3)

}