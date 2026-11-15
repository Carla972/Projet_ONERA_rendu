#ifndef DONNEES_H
#define DONNEES_H

#include <stdio.h>
#include <stdlib.h>
//#include <rw/cstring.h>
//#include <iostream.h>
//#include <fstream.h>
#include <math.h>

using namespace std;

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




class _DECL_API donnees{



	public :  int nbligne,nbcol;
		  char *unitex,*unitey;
		  char **nom;			// 100 characteres au max sur 200 definis
		  char* filename;
	          double *x,**y;               // y[nb de courbes][nb de points]
		  
		  
		  
		  
		  
		  
		  // travail integration
		  // -------------------
		  
		  double *xdemi;			//xdemi[i]= (x[i+1]+x[i])/2.0;
		  double *dx;				//dx[i]= (x[i+1]-x[i]);
		  double *histograme_up,*histograme_down;
		  double integrale, *spec_integre, *spec_derive, mean, sigma;		  
		  
		  // travail interpolation
		  // ---------------------
		  
		  int Nbextremum, numero_ordre_extr[100];










	public  :  donnees();
		   donnees ( int Nbligne,int Nbcol,char* Unitex, char *Unitey,char **Nom, double *X, double **Y );
		   donnees(char*);    		   // saisie du nombre de y et retranche 1 pour Nbcol
		   donnees(int Nbligne, double Min, double Max, char* Unitex,char* LinLog);
		   donnees(int NVol, double* Width, int * Accuracy, int NColonne=5);	// donnees speciale pour le calcul de dose
		   								// le nombre de volume
										// leur epaisseur
										// le nombre de pas de calcul dans un volume
		   
		  ~donnees();
		   donnees(const donnees &);       // constructeur de recopie
		   donnees & operator=(const donnees &);  // surcharge de =	      
		   friend donnees operator+(const donnees&, const donnees&);
		   void print_info();
		   void print_data();
		   //------------------------------------------------------------------------------------------------------------------------------
		   				   // uniquement valable pour des spectres avec abscisse lineaire et non logarithmique
						   // tout ceci s' utilise apres avoir utilise histo uniquement
		   void histo(int,int );           // ( y=probabilite, x= variable)
		   void print_histo();		   // cree 2 histogrammes up/down a partir d'un spectre derive
		   double integrhisto();	   // a utiliser uniquement apres avoir utilise histo : donne la valeur de l' integrale (up+down)/2
		   double moyenne(int, int);	   // numbery et numberx  numbery: nombre de la colonne[1-n] prog (numbery-1 cartableau begin [0]
		   double intspectre();		   // numberx : idem
		   double ecartquadra(int, int);
		   void derivespectre(int, int);   //numbery et numberx 
		   //--------------------------------------------------------------------------------------------------------------------------------
		   
		   void histoLog(int,int );    
		   double moyenneLog(int, int);
		   double ecartquadraLog(int, int);
		   void derivespectreLog(int, int);   //numbery et numberx 
		   
		   void create_file();
		   void create_file(char* Title,char* Ux,char* Uy,char ** name, char* nomfich);
		   void create_file(char* Title,char* Ux,char* Uy, char* Comments,char* nomfich = "Resultat.map"); // titre, unitex, unitey, flags





	public : void minmax(int);                                 // int = numero de la courbe y a etudie (>=1)
		 void x_de_y_lin(int,int,double,double*);          // numbery et numberx {=0 pour x}{ numbery>0}
		 void y_de_x_lin(int,int,double,double*);          // numbery et numberx {=0 pour x}{ numbery>0}
		 void x_de_y_log(int,int,double,double*);
		 void y_de_x_log(int,int,double,double*);
		 void y_de_x_loglog(int,int,double,double*);       //interpolation x log et y log
		 void x_de_y_loglog(int,int,double,double*);       //interpolation x log et y log
		 void y_de_x_loglin(int,int,double,double*);       //interpolation x log et y log
		 double FastYfromX(int , int ,double, bool, bool, bool, bool );
		 double FastXfromY(int , int ,double, bool, bool, bool, bool );
		 donnees MakeHistoLin(int);			   //definit que pour une abscisse et une colonne initialisee au depart a zero
		 void MakeHistoLinBis(double);			   //creer un histogramme avec la donnee et non plus le tableau X de la donnee
		 int MakeHistoLinAddata(double,double);	   //creer un histogramme qui va ajouter la deuxiemme donnee dans le bon canal
		 						   //definit par le premier "double"
		 int MakeHistoLinAddata(double,double,int);       // int = numero de la colonne
		 void MultColonneY(double , int);
};




class donnees_histo:public donnees{

	public : donnees_histo(int Nbligne, double Min, double Max, char* Unitex, char* LinLog);
	         donnees_histo(char*); 
		 donnees_histo( int Nbligne,int Nbcol,char* Unitex, char *Unitey,char **Nom, double *X, double **Y );
		 donnees_histo();
		 donnees_histo(int NVol, double* Width, int * Accuracy, int NColonne=5);	
		 donnees & operator=(const donnees_histo &);
		 friend donnees operator+(const donnees_histo&, const donnees&);
		 
		 donnees IntegreDeriveHisto();
		 donnees IntegreDerivefonction();
		 int DeriveFunction(double* Derivee);
		 double MoyenneHisto();
};






#endif
