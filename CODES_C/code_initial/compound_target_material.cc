/****************************************************************
* compound_target_material_decl.cc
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

#include "liste_decl.h"
#include "compound_target_material_decl.h"
#include "target_material_decl.h"
#include "SRIM_85_CI_decl.h"
		

void compound_target_material::print_info(){

    int i;

	cout<<" Nom du Compound "<<natci<<endl;
	cout<<" Density : "<<Ro_comp<<endl;
	cout<<" Component :"<<endl;
	cout<<"Moyenne des Z :  "<<MoyenneZ<<endl;
    cout<<"Moyenne des A :  "<<MoyenneA<<endl;
	
	for(i=0;i<nbcomposant;i++){
		cout<<" "<<nat_cible[i] <<" : Z = "<<Z_cible_comp[i]<<" ,heta = "<<heta_stochio[i]<< "  ,fraction massique = "<< Mass_fraction [i]<<"  ,Ionization_energy = "<<Ionization_energyy[i]<<endl;
	}
	cout<<" "<<endl;
		
	first();
	Print_NumberOfElement();
	while( !final() ) {
				Print_current_serial_number();
				target_material * ptr = (target_material *) next(); 
				ptr->print_info();
	
	}
}

/*compound_target_material::compound_target_material(int nbcomposant1,string natci1, double Ro_comp1, string *nat_cible1, int  *Z_cible_comp1, double *heta_stochio1, double *Mass_fraction1, double MoyenneZ1, double MoyenneA1){
	physical_constant Phy;
	//Phy.print_info;

	nbcomposant=nbcomposant1;			//chaine de caractère : nom de la cible
	natci=natci1;						// (SU)
	Ro_comp=Ro_comp1;					// (SU)
	MoyenneZ=MoyenneZ1;
	MoyenneA=MoyenneA1;
	nat_cible=nat_cible1;
    Z_cible_comp=Z_cible_comp1;
    heta_stochio=heta_stochio1;
    Mass_fraction=Mass_fraction1;
}*/

//-----------------------------------------------------------------------
//coumpound_target_material creation method using its name as parameter
//-----------------------------------------------------------------------
void compound_target_material::create_compound(string name){
	physical_constant Phy;

	int i,k,l,kk;
	this->nbcomposant = 1;
	this->MoyenneZ=0.0;
	this->MoyenneA=0.0;
	double c=0.0;
	k=0;
	kk=0;

	// loop on the list of compound material
	// Array CpoundMaterial_Name[]
	for (i=0;i<TAILLE_CPOUNDMATERIAL;i++) {
		if (name == CpoundMaterial_Name[i]) {
			this->nbcomposant = CpoundMaterial_NbElements[i];
			this->Z_cible_comp = new int [this->nbcomposant];
			this->heta_stochio = new double [this->nbcomposant];
			this->Mass_fraction = new double[this->nbcomposant];
			this->Ro_comp = CpoundMaterial_Density[i];
			this->natci=name;
            this->Ionization_energyy = new double [this->nbcomposant];
			for (l=0;l<this->nbcomposant;l++){
				this->Z_cible_comp [l] = AtomicNumberComposes[i][l];
				this->heta_stochio [l] = densiteAtomique[i][l];
				this->Mass_fraction [l] = MassPercent[i][l];
                this->Ionization_energyy[l]=Ionization_energy_Z[Z_cible_comp [l]-1];
			    this->MoyenneZ=MoyenneZ+(Z_cible_comp [l]*Mass_fraction [l]/Molar_mass_Z[Z_cible_comp [l]-1]);
				c=c+ (Mass_fraction [l]/Molar_mass_Z[Z_cible_comp [l]-1]);
				
				//cout<<"MoyenneZ"<<MoyenneZ<<endl;
				//cout<<"Z_cible_comp [l]"<<Z_cible_comp [l]<<endl;
                //cout<<"    Molar_mass_Z[Z_cible_comp [l]-1]"<<Molar_mass_Z[Z_cible_comp [l]-1]<<endl;
				//cout<<"res"<<MoyenneZ+(Z_cible_comp [l]/Molar_mass_Z[Z_cible_comp [l]-1])*Molar_mass_Z[Z_cible_comp [l]-1]<<endl;
	
				this->MoyenneA=MoyenneA+Mass_fraction [l];				
			}
			this->MoyenneZ=MoyenneZ/c;
			this->MoyenneA=MoyenneA/c;
			k++;
		}
	} // end for (i=0;i<TAILLE_CPOUNDMATERIAL;i++) {

// creation of the list of target material
	target_material *mat_cible = new target_material [this->nbcomposant];
	this->nat_cible = new string [this->nbcomposant]; // list of name of elements
           		
	if (k!=1) {										  // if a compound material was found
		for (i=0;i<TAILLE_SYMBOL_Z;i++) {
			if (name == Symbol_Z[i]) {
				mat_cible->set_target_material(Symbol_Z[i]);
				this->Z_cible_comp = new int [this->nbcomposant];
				this->Mass_fraction = new double[this->nbcomposant];
				this->heta_stochio = new double [this->nbcomposant];
				this->Ionization_energyy = new double [this->nbcomposant];
				this->Ro_comp = Specific_gravity_Z[i];
				this->natci=name;

				//cout<<this->nbcomposant<<endl;
				//cout<<k<<endl;

				for (l=0;l<this->nbcomposant;l++){
					// this->heta_stochio [l] = Densite[i];
					this->Z_cible_comp [l] = tab_Z[i];
					this->Ionization_energyy[l]=Ionization_energy_Z[Z_cible_comp [l]-1];
					this->heta_stochio [l] = Densite[i];
					this->Mass_fraction [l]=1;
					this->MoyenneZ=MoyenneZ+(Z_cible_comp [l]/Molar_mass_Z[i])*Molar_mass_Z[i];
					this->MoyenneA=MoyenneA+1.0*Molar_mass_Z[i];
				} // end for (l=0;l<this->nbcomposant;l++){
			
				// MoyenneZ=MoyenneZ;
				kk++;
			} // end if (name == Symbol_Z[i]) {
		}// end for (i=0;i<TAILLE_SYMBOL_Z;i++) {
	} // end if (k!=1) {		
	
	//if (k!=1) {	cout<<" Unknown target"<<endl;
	if (k==0 & kk ==0) {	
		cout<<" Unknown target"<<endl;
		cout<<" Please, put it into database"<<endl;
		exit(-1);
	}

	for (l=0;l<this->nbcomposant;l++){
		//if (this->nbcomposant == 1){
		if (kk!=0){
			this->nat_cible[l]=name;
			this->add(mat_cible);
		}
		else {	
			for (i=0;i<TAILLE_SYMBOL_Z;i++) {
				if (this->Z_cible_comp [l] == tab_Z[i]) {												
					mat_cible->set_target_material(Symbol_Z[i]);
					this->nat_cible[l]=Symbol_Z[i];   
					this->add(mat_cible);
					mat_cible++;
				}
			}
		} // end else
	} //end for (l=0;l<this->nbcomposant;l++){

} // end create compound

//-----------------------------------------------------------------------
//compound_target_material constructor using its name as parameter
//-----------------------------------------------------------------------
compound_target_material::compound_target_material(string name){
	this->nbcomposant = 1;
	int i,k,l, kk;
	this->MoyenneZ=0.0;
	this->MoyenneA=0.0;
	double c=0.0;
	physical_constant Phy;

	cout<<" "<<endl;
	k=0;
	kk=0;

	for (i=0;i<TAILLE_CPOUNDMATERIAL;i++) {
		if (name == CpoundMaterial_Name[i]) {
	        this->nbcomposant = CpoundMaterial_NbElements[i];
            this->Z_cible_comp = new int [this->nbcomposant];
            this->heta_stochio = new double [this->nbcomposant];
            this->Mass_fraction = new double[this->nbcomposant];
            this->Ionization_energyy = new double [this->nbcomposant];
			this->Ro_comp = CpoundMaterial_Density[i];
			this->natci=name;

			for (l=0;l<this->nbcomposant;l++){
				this->Z_cible_comp [l] = AtomicNumberComposes[i][l];
				this->heta_stochio [l] = densiteAtomique[i][l];
				this->Mass_fraction [l] = MassPercent[i][l];
                this->Ionization_energyy[l]=Ionization_energy_Z[Z_cible_comp [l]-1];
                this->MoyenneZ=MoyenneZ+(Z_cible_comp [l]*Mass_fraction [l]/Molar_mass_Z[Z_cible_comp [l]-1]);
				c=c+ (Mass_fraction [l]/Molar_mass_Z[Z_cible_comp [l]-1]);
				this->MoyenneA=MoyenneA+Mass_fraction [l];	   
			} // for (l=0;l<this->nbcomposant;l++){

			this->MoyenneZ=MoyenneZ/c;
			this->MoyenneA=MoyenneA/c;
			k++;
		}// fin if (name == CpoundMaterial_Name[i]) {
	} //fin for (i=0;i<TAILLE_CPOUNDMATERIAL;i++) {

	target_material *mat_cible = new target_material [this->nbcomposant];
	this->nat_cible = new string [this->nbcomposant];

	if (k!=1) {
		for (i=0;i<TAILLE_SYMBOL_Z;i++) {
			if (name == Symbol_Z[i]) {
				mat_cible->set_target_material(Symbol_Z[i]);
    
				this->Z_cible_comp = new int [this->nbcomposant];
				this->Ionization_energyy = new double [this->nbcomposant];
				this->Mass_fraction = new double[this->nbcomposant];
				this->heta_stochio = new double [this->nbcomposant];
				this->Ro_comp = Specific_gravity_Z[i];
           
				this->natci=name;

				for (l=0;l<this->nbcomposant;l++){
					// this->heta_stochio [l] = Densite[i];
					this->Z_cible_comp [l] = tab_Z[i];
					this->Ionization_energyy[l]=Ionization_energy_Z[Z_cible_comp [l]-1];
					this->heta_stochio [l] = Densite[i];
					this->Mass_fraction [l]=1;
					this->MoyenneZ=MoyenneZ+(Z_cible_comp [l]/Molar_mass_Z[i])*Molar_mass_Z[i];
					this->MoyenneA=MoyenneA+1.0*Molar_mass_Z[i];
				}

				kk++;
			}
		}
	}// fin if (k!=1)

	if ((k==0)&(kk==0)) {	
		cout<<" Unknown target"<<endl;
		cout<<" Please, put it into database"<<endl;
		exit(-1);
	}

	cout<<"k="<<k<<", kk = "<<kk<<endl;
	for (l=0;l<this->nbcomposant;l++){

		//if (this->nbcomposant == 1){
		if (kk != 0){	
			this->nat_cible[l]=name;
			this->add(mat_cible);
			mat_cible->print_info();
		}
		else {	
			for (i=0;i<TAILLE_SYMBOL_Z;i++) {
				if (this->Z_cible_comp [l] == tab_Z[i]) {										
					mat_cible->set_target_material(Symbol_Z[i]);
					this->nat_cible[l]=Symbol_Z[i];
					this->add(mat_cible);	               
					mat_cible++;
				}
			}
		}
	}
} 
//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
//coumpound_target_material creation method using for parameters : 
//the compound_target_material's name,the names of the coumpound_target_material's components ,the number of components,the atomic numbers of the compound_material's components,
//the atomic densities of the compound_material's components ,the compound_target_material's density, the mass percent of the compound_material's components
//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
void compound_target_material::create_compound(string name,string* nom,int nbelement,int* z,double* densiteAt, double densite, double* densiteMass){
	this->nbcomposant = 1;
	int i,k,l;
	this->MoyenneZ=0.0;
	double c =0.0;
	this->MoyenneA=0.0;

	physical_constant Phy;
	cout<<" "<<endl;
	k=0;

	this->nbcomposant = nbelement;
	this->Z_cible_comp = new int [this->nbcomposant];
	this->Ionization_energyy = new double [this->nbcomposant];
	this->heta_stochio = new double [this->nbcomposant];
	this->Mass_fraction = new double [this->nbcomposant];
	this->natci=name;
	this->Ro_comp = densite;

	for (l=0;l<nbelement;l++){
		this->Z_cible_comp [l] = z[l];
		this->Ionization_energyy[l]=Ionization_energy_Z[Z_cible_comp [l]-1];
		this->heta_stochio [l] = densiteAt[l];
		this->Mass_fraction [l] = densiteMass[l];
		this->MoyenneZ=MoyenneZ+(Z_cible_comp [l]*Mass_fraction [l]/Molar_mass_Z[Z_cible_comp [l]-1]);
		c=c+ (Mass_fraction [l]/Molar_mass_Z[Z_cible_comp [l]-1]);		
		this->MoyenneA=MoyenneA+Mass_fraction [l];
	}
			
	this->MoyenneZ=MoyenneZ/c;
	this->MoyenneA=MoyenneA/c;		

	target_material *mat_cible = new target_material [this->nbcomposant];
	this->nat_cible = new string [this->nbcomposant];
	for (i=0;i<nbelement;i++) {
		mat_cible->set_target_material(z[i]);
		this->nat_cible[i]=nom[i];
		this->add(mat_cible);
		mat_cible++; 
	}				
}
//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
//compound_target_material constructor using for parameters : 
//the compound_target_material's name,the names of the coumpound_target_material's components ,the number of components,the atomic numbers of the compound_material's components,
//the atomic densities of the compound_material's components ,the compound_target_material's density, the mass percent of the compound_material's components
//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
compound_target_material::compound_target_material(string name,string* nom,int nbelement,int* z,double* densiteAt, double densite, double* densiteMass){
	this->nbcomposant = 1;
	int i,k,l;
	this->MoyenneA=0.0;
	this->MoyenneZ=0.0;

	physical_constant Phy;
	cout<<" "<<endl;
	double c=0.0;
	k=0;

	this->nbcomposant = nbelement;
	this->Z_cible_comp = new int [this->nbcomposant];
	this->Ionization_energyy[l]=Ionization_energy_Z[Z_cible_comp [l]-1];
	this->heta_stochio = new double [this->nbcomposant];
	this->Mass_fraction = new double [this->nbcomposant];
	this->natci=name;
	this->Ro_comp = densite;

	for (l=0;l<nbelement;l++){
		this->Z_cible_comp [l] = z[l];
		this->Ionization_energyy[l]=Ionization_energy_Z[Z_cible_comp [l]-1];
		this->heta_stochio [l] = densiteAt[l];
		this->Mass_fraction [l] = densiteMass[l];
		this->MoyenneZ=MoyenneZ+(Z_cible_comp [l]*Mass_fraction [l]/Molar_mass_Z[Z_cible_comp [l]-1]);
		c=c+ (Mass_fraction [l]/Molar_mass_Z[Z_cible_comp [l]-1]);
		this->MoyenneA=MoyenneA+Mass_fraction [l];
	}
			
	this->MoyenneZ=MoyenneZ/c;
	this->MoyenneA=MoyenneA/c;		

	target_material *mat_cible = new target_material [this->nbcomposant];
	this->nat_cible = new string [this->nbcomposant];
	for (i=0;i<nbelement;i++) {										
		mat_cible->set_target_material(z[i]);
		this->nat_cible[i]=nom[i];
		this->add(mat_cible);
		mat_cible++; 
	}				
}
//----------------------------------------------------------------------------------------------------
// return proton & heavy ions electronic stopping power in Mev/mg.cm².
//parameters : incidental particle's initial energy  in MeV and incidental particle's atomic number
//----------------------------------------------------------------------------------------------------
double compound_target_material::LET(double Ei, int Zi){
	double res;
	res = T85_LET_ion_fm(Ei,Zi,nbcomposant,Z_cible_comp,Mass_fraction);
	return res;
}
//----------------------------------------------------------------------
// return proton & heavy ions electronic stopping power in Mev/mg.cm².
//parameter : a kinetic
//----------------------------------------------------------------------
double compound_target_material::LET(kinetic* particule){
	double res2;
	res2 = T85_LET_ion_fm(particule->T,particule->Z,nbcomposant,Z_cible_comp,Mass_fraction);
	return res2;
}
//----------------------------------------------------------------------------------------------------
// return proton & heavy ions nuclear stopping power in Mev/mg.cm².
//parameters : incidental particle's initial energy in MeV and incidental particle's atomic number
//----------------------------------------------------------------------------------------------------
double compound_target_material::NUCLET(double Ei, int Zi){
	double res;
	res= T85_NUCLET_ion_fm(Ei,Zi,nbcomposant,Z_cible_comp,Mass_fraction); 
	return res;
}
//----------------------------------------------------------------------
// return proton & heavy ions nuclear stopping power in Mev/mg.cm².
//parameter : a kinetic
//----------------------------------------------------------------------
double compound_target_material::NUCLET(kinetic* particule){
	double res2;
	res2 = T85_NUCLET_ion_fm(particule->T,particule->Z,nbcomposant,Z_cible_comp,Mass_fraction);
	return res2;
}
//----------------------------------------------------------------------------------------------------
// return proton & heavy ions range in compoud material (µm)
//parameters : incidental particle's initial energy in MeV, and incidental particle's atomic number
//----------------------------------------------------------------------------------------------------
double compound_target_material::RANGE(double Ei, int Zi){
	double res;
	res= T85_range_ion_fm(Ei,Zi,Ro_comp, nbcomposant,Z_cible_comp,Mass_fraction);
	return res;
}
//----------------------------------------------------------------------
//return proton & heavy ions range in compoud material (µm)
//parameter : a kinetic
//----------------------------------------------------------------------
double compound_target_material::RANGE(kinetic* particule){
	double res;
	res= T85_range_ion_fm(particule->T,particule->Z,Ro_comp, nbcomposant,Z_cible_comp,Mass_fraction);
	return res;
}
//----------------------------------------------------------------------------------------------------
//return the energie of the incident ion (MeV) for a given range (µm)
//parameters : incidental particle's initial energy in MeV, and incidental particle's atomic number
//----------------------------------------------------------------------------------------------------
double compound_target_material:: RANGE_INVERSE (double h, int Zi) {
//Méthode de convergence de Newton Raphson pour l'équation E(n+1) = E(n) + dE/dh(h-R(E))

	char * Converge = "Newton Raphson convergence error !!";

	double Emin, Emax, Rmin, dEdh, E0, E, R;
	int iteration;
	double precision, R0;
	double ro;

    ro = Ro_comp;													// not Gazes
    Emin = 0.0000001;												// MeV
    Emax = 10000.0;													// MeV
    Rmin = RANGE(Emin, Zi);											// µm
    dEdh = (LET(Emin, Zi)+NUCLET(Emin, Zi)) * ro * 1000 / 10000;    // dE/dh en MeV/µm
    E0 = Emin + dEdh * (h - Rmin);									// MeV
    R0 = RANGE(Emin, Zi);											// "False" : not a gaz in µm
    precision = (h - R0) / h * 100.0;								// %
    E = E0 + dEdh * (h - R0);										// in MeV
    iteration = 0;

    do {                   
        dEdh = (LET(E, Zi)+NUCLET(E, Zi)) * ro * 1000 / 10000;		// dE/dh en MeV/µm
        R = RANGE(E, Zi);											// µm
        precision = (h - R) / h * 100.0;							// precision en %
        E = E + dEdh * (h - R);										// MeV
        iteration = iteration + 1;
    }while (fabs(precision) > 1 && iteration < 500);				// precision en %
    
    if (iteration >= 500 && precision >= 5) {               		// si j'arrive a 500 itération avec 5% de précision c'est ok
        //*Last_Error = Converge;
		cout<<Converge<<endl;
		return -1;
    }
    else {
        return E;
    }
}