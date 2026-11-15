/****************************************************************
* create_compound_decl.cc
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



#include "../include/create_compound_decl.h"

char nomfichier0 [58] = "../../data_base/element/compound_material_databank.map";
donnees composes (nomfichier0,1);








compound_target_material* create_compound (char* name){


// element file data
// -----------------

char nomfichier1 [48] = "../../data_base/element/material_data_bank.map";
donnees simples (nomfichier1,0);


// target material
// ----------------

compound_target_material* mat_comp = new compound_target_material();
mat_comp->nbcomposant = 1;

//double Ro_comp;
//double * heta_stochio;
//int * Z_cible_comp;


// general variable
// ----------------

int i,k,l;
physical_constant Phy;

cout<<" "<<endl;
cout<<" "<<name<<endl;

// check Nature of the target
// ---------------------------
	k=0;
	for (i=0;i<composes.nbligne;i++) {
		if (strcmp(name,composes.xm[i])==0) {
			mat_comp->nbcomposant = int(composes.y[0][i]);

			mat_comp->Z_cible_comp = new int [mat_comp->nbcomposant];
			mat_comp->heta_stochio = new double [mat_comp->nbcomposant];
			mat_comp->Ro_comp = composes.y[1][i];
			for (l=0;l<mat_comp->nbcomposant;l++){
				mat_comp->Z_cible_comp [l] = int(composes.y[2*(l+1)][i]);
				mat_comp->heta_stochio [l] = composes.y[2*(l+1)+1][i];
			}
			k++;
		}
	}
	target_material *mat_cible = new target_material [mat_comp->nbcomposant];
	mat_comp->nat_cible = new char* [mat_comp->nbcomposant];
	if (k!=1) {
		for (i=0;i<simples.nbligne;i++) {
			if (strcmp(name,simples.xm[i])==0) {
				
//				mat_comp->nbcomposant = 1;
				mat_cible->set_Z(int(simples.y[0][i]));
				mat_cible->set_A(int(simples.y[1][i]));
				mat_cible->set_Mmol(simples.y[2][i]);
				mat_cible->set_Ro(simples.y[3][i]);
				mat_cible->set_Td(simples.y[4][i]);
				mat_cible->set_Ti(simples.y[5][i]);
				mat_cible->reset_target_material();

				k++;
			}
		}
	}
	if (k!=1) {	cout<<" Unknown target"<<endl;
			cout<<" Please, put it into database"<<endl;
			exit(-1);
	}

//target_material *mat_cible = new target_material [mat_comp->nbcomposant];


for (l=0;l<mat_comp->nbcomposant;l++){
	
	mat_comp->nat_cible[l] = new char[30];
	if (mat_comp->nbcomposant == 1){
			strcpy(mat_comp->nat_cible[l],name);
			
			
			mat_comp->add(mat_cible);
			}
			else {	for (i=0;i<simples.nbligne;i++) {
													if (mat_comp->Z_cible_comp [l] == simples.y[0][i]) {

																	mat_cible->set_Z(int(simples.y[0][i]));
																	mat_cible->set_A(int(simples.y[1][i]));
																	mat_cible->set_Mmol(simples.y[2][i]);
																	mat_cible->set_Ro(simples.y[3][i]);
																	mat_cible->set_Td(simples.y[4][i]);
																	mat_cible->set_Ti(simples.y[5][i]);
																	mat_cible->reset_target_material();
																	strcpy(mat_comp->nat_cible[l],simples.xm[i]);
				
																	mat_comp->add(mat_cible);
																	mat_cible++;
													}
							}
		}
}
mat_comp->print_info();
//delete simples;
return mat_comp;
}
