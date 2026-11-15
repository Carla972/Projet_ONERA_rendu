#include "donnees.h"

//----------------------------------- Fonction Interne ------------------------------------------------


void erreur (char s[50]){
	cout<<s<<endl;
	int exit(-1);
}// FIN erreur /

//-----------------------------------------------------------------------------------------------------

void initdx(double *Dx, int Nbl, int Numberx,double *X, double **Y){
	int i;
 
	
	if(Numberx!=0){
		for (i=0;i<Nbl;i++){
			Dx[i]=Y[Numberx-1][i+1]-Y[Numberx-1][i];
	
		}
		}
	else{
		for (i=0;i<Nbl;i++){
			Dx[i]=X[i+1]-X[i];
	
		}
	
	}


}

//-----------------------------------------------------------------------------------------------------

void initxdemiLog(double *Xdemi, int Nbl, int Numberx,double *X, double **Y){
	int i;
 
	
	if(Numberx!=0){
		for (i=0;i<Nbl;i++){
			Xdemi[i]=sqrt(Y[Numberx-1][i+1]*Y[Numberx-1][i]) ;      // ==== exp((log (Y[Numberx-1][i+1])+log(Y[Numberx-1][i]))/2.0);
	
		}
		}
	else{
		for (i=0;i<Nbl;i++){
			Xdemi[i]=sqrt(X[i+1]*X[i]);
	
		}
	
	}


}

//-----------------------------------------------------------------------------------------------------

void initxdemi(double *Xdemi, int Nbl, int Numberx,double *X, double **Y){
	int i;
 
	
	if(Numberx!=0){
		for (i=0;i<Nbl;i++){
			Xdemi[i]=(Y[Numberx-1][i+1]+Y[Numberx-1][i])/2.0;
	
		}
		}
	else{
		for (i=0;i<Nbl;i++){
			Xdemi[i]=(X[i+1]+X[i])/2.0;
	
		}
	
	}


}




// 1-------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Constructeur STANDARD -------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

donnees::donnees (int Nbligne,int Nbcol,char* Unitex, char* Unitey,char **Nom,double *X, double **Y){
	int i,j,l;
	
	// nb ligne et nb colonnes
	//------------------------
		nbligne=Nbligne;
		nbcol=Nbcol;
	
	//lecture unitees
	//---------------
		l=strlen(Unitex);
		unitex=new char[l];
		strcpy(unitex,Unitex);
	
		l=strlen(Unitey);
		unitey=new char[l];
		strcpy(unitey,Unitey);
	
	//lecture donnees
	//---------------
	
		x=new double[nbligne];
		for (i=0;i<nbligne;i++){
			x[i]=X[i];
		}
	
		y=new double*[nbcol];
		for (j=0;j<nbcol;j++){
			y[j]=new double[nbligne];
		}
		for (i=0;i<nbligne;i++){
			for (j=0;j<nbcol;j++){
				y[j][i]=Y[j][i];
			}
	
		}

	//lecture Flags
	//-------------
	//
		nom=new char*[nbcol];
		for (j=0;j<nbcol;j++){
			nom[j]=new char[200];
		}
		for (j=0;j<nbcol;j++){
			strcpy(nom[j],Nom[j]);
		}
	
	
	// histogramme + spec_integre +spectre derive
	// --------------------------
	
		histograme_up=new double[nbligne-1];
		histograme_down=new double[nbligne-1];
		spec_integre=new double[nbligne-1];
		spec_derive=new double[nbligne-1];
		
	// dx
	// --
	
		dx=new double [nbligne-1];
		xdemi=new double [nbligne-1];

}//Fin du constructeur 1 standard

// 1bis----------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Constructeur Histogramme ----------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

donnees::donnees (int Nbligne, double Min, double Max, char* Unitex, char* LinLog){
	int i,j,l;
	double DELTAx;
	
	
	// forme de l' Histogramme
	// X : bornes min et sup de chaque barrette   |  |  |  |  |  |  |  |  |
	// y[0][i] : delta x 			       -  -  -  -  -  -  -  -   
	// y[1][i] : milieu des barrettes(Lin ou Log)   |  |  |  |  |  |  |  |
	// y[2][i] : valeur des ordonnees               y  y  y  y  y  y  y  y
	
	
	
	
	
	
	// nb ligne et nb colonnes
	//------------------------
		nbligne=Nbligne;
		nbcol=3;
	
	//lecture unitees
	//---------------
		l=strlen(Unitex);
		unitex=new char[l];
		strcpy(unitex,Unitex);
	
		unitey=new char[7];
		strcpy(unitey,"Default");
	
	
	//lecture donnees
	//---------------
		
		x=new double[nbligne];
		
		y=new double*[nbcol];
		for (j=0;j<nbcol;j++){
			y[j]=new double[nbligne];
		}
		
		
		
		if (strcmp(LinLog,"Lin")==0){
			DELTAx = (Max-Min)/(nbligne-1);
			x[0]=Min;
			y[0][0]=DELTAx;
			for (i=0;i<nbligne-1;i++){
				x[i+1]=x[i]+DELTAx;
				y[0][i+1]=DELTAx;						
										//cout<<"x["<<i+1<<"]="<<x[i+1]<<endl;
			}
	
	
										//cout<<"min max dx"<< min<<"- "<< max<<" -" <<DELTAx<<endl;
	
			y[1][0]=Min+DELTAx/2.0;
			y[2][0]=0.0;
										//cout<<"y1 ="<<y[1][0]<<endl;
			for (i=1;i<nbligne-1;i++){
				y[1][i]=y[1][i-1]+DELTAx;
				y[2][i]=0.0;
										//cout<<"y1 ="<<y[1][i]<<endl;
			}
			y[1][nbligne-1]=x[nbligne-1];
			y[2][nbligne-1]=0.0;
		
	
		}
		
		
		
		if (strcmp(LinLog,"Log")==0){
			
			DELTAx = (log(Max)-log(Min))/(nbligne-1);
			x[0]=Min;
			y[0][0]=x[0]*exp(DELTAx)-x[0];
			for (i=0;i<nbligne-1;i++){
				x[i+1]=x[i]*exp(DELTAx);
				y[0][i+1]=x[i+1]*exp(DELTAx)-x[i+1];            //derniere valeur virtuelle x[nbligne]-x[nbligne-1]					
										//cout<<"x["<<i+1<<"]="<<x[i+1]<<endl;
			}
	
	
										//cout<<"min max dx"<< min<<"- "<< max<<" -" <<DELTAx<<endl;
	
			y[1][0]=exp((log(x[0])+log(x[1]))/2.0);
			y[2][0]=0.0;
										//cout<<"x"<<y[1][0]<<endl;
			for (i=1;i<nbligne-1;i++){
				y[1][i]=exp((log(x[i])+log(x[i+1]))/2.0);
				y[2][i]=0.0;
										//cout<<"x"<<y[1][i]<<endl;
			}
			y[1][nbligne-1]=x[nbligne-1];
			y[2][nbligne-1]=0.0;
			
			
		}
	
	
		
		
		
		if (strcmp(LinLog,"Loi")==0){
			
			DELTAx = (log(Max)-log(Min))/(nbligne-1);
			x[0]=Min;
			y[0][0]=x[0]*exp(DELTAx)-x[0];
			for (i=0;i<nbligne-1;i++){
				x[i+1]=x[i]*exp(DELTAx);
				y[0][i+1]=x[i+1]*exp(DELTAx)-x[i+1];            //derniere valeur virtuelle x[nbligne]-x[nbligne-1]					
										//cout<<"x["<<i+1<<"]="<<x[i+1]<<endl;
			}
	
	
										//cout<<"min max dx"<< min<<"- "<< max<<" -" <<DELTAx<<endl;
	
			y[1][0]=Min+y[0][0]/2.0;
			y[2][0]=0.0;
										//cout<<"x"<<y[1][0]<<endl;
			for (i=1;i<nbligne-1;i++){
				y[1][i]=x[i]+y[0][i]/2.0;
				y[2][i]=0.0;
										//cout<<"x"<<y[1][i]<<endl;
			}
			y[1][nbligne-1]=x[nbligne-1];
			y[2][nbligne-1]=0.0;
			
			
		}
		

	//lecture Flags
	//-------------
	//
		nom=new char*[nbcol];
		for (j=0;j<nbcol;j++){
			nom[j]=new char[200];
		}
		for (j=0;j<nbcol;j++){
			strcpy(nom[j],"Default");
		}
	
	
	// histogramme + spec_integre +spectre derive
	// --------------------------
	
		histograme_up=new double[nbligne-1];
		histograme_down=new double[nbligne-1];
		spec_integre=new double[nbligne-1];
		spec_derive=new double[nbligne-1];
		
	// dx
	// --
	
		dx=new double [nbligne-1];
		xdemi=new double [nbligne-1];

}//Fin du constructeur 1 standard



// 1ter----------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Constructeur STANDARD -------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

donnees::donnees (){
	int i,j,l;
	
	// nb ligne et nb colonnes
	//------------------------
		nbligne=10;
		nbcol=2;
	
	//lecture unitees
	//---------------
		l=strlen("Default");
		unitex=new char[l];
		strcpy(unitex,"Default");
	
		l=strlen("Default");
		unitey=new char[l];
		strcpy(unitey,"Default");
	
	//lecture donnees
	//---------------
	
		x=new double[nbligne];
		for (i=0;i<nbligne;i++){
			x[i]=0.0;
		}
	
		y=new double*[nbcol];
		for (j=0;j<nbcol;j++){
			y[j]=new double[nbligne];
		}
		for (i=0;i<nbligne;i++){
			for (j=0;j<nbcol;j++){
				y[j][i]=0.0;
			}
	
		}

	//lecture Flags
	//-------------
	//
		nom=new char*[nbcol];
		for (j=0;j<nbcol;j++){
			nom[j]=new char[200];
		}
		for (j=0;j<nbcol;j++){
			strcpy(nom[j],"Default");
		}
	
	
	// histogramme + spec_integre +spectre derive
	// --------------------------
	
		histograme_up=new double[nbligne-1];
		histograme_down=new double[nbligne-1];
		spec_integre=new double[nbligne-1];
		spec_derive=new double[nbligne-1];
		
	// dx
	// --
	
		dx=new double [nbligne-1];
		xdemi=new double [nbligne-1];

}//Fin du constructeur 1 standard ter



// 1 quart-------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Constructeur Dose :           -----------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

donnees::donnees(int NVol, double* Width, int* Accuracy, int NColonne){

int i,j,l, curseur;
double Dx;
	
	// nb ligne et nb colonnes
	//------------------------
		nbligne=1;
		for (i=0;i<NVol;i++){
			nbligne = nbligne + Accuracy[i];
		}
		
		nbcol=NColonne;
	
	//lecture unitees
	//---------------
		l=strlen("Default");
		unitex=new char[l];
		strcpy(unitex,"Default");
	
		l=strlen("Default");
		unitey=new char[l];
		strcpy(unitey,"Default");
	
	//lecture donnees
	//---------------
	
		x=new double[nbligne];
		
		y=new double*[nbcol];
		for (j=0;j<nbcol;j++){
			y[j]=new double[nbligne];
		}
		
		x[0]=0.0;
		y[0][0]=Width[0]/Accuracy[0];
		
		for (j=0;j<NVol;j++){
		
			Dx=Width[j]/Accuracy[j];
			
			curseur=1;
			for (l=0;l<j;l++){
				curseur = curseur + Accuracy[l];
			}
			
			
			for (i=0;i<Accuracy[j];i++){
				x[curseur+i]=x[curseur+i-1]+Dx;
				
			}
		}
		
		
		for (i=0;i<nbligne-1;i++)
			{
			y[0][i]= x[i+1]-x[i];
			y[1][i]=(x[i]+x[i+1])/2.0;
			}
		for (j=2;j<nbcol-1;j++){
		
			y[j][nbligne-1]=0.0;
		
			for (i=0;i<nbligne-1;i++)
			{
			y[j][i]= 0.0;
			}
		}
		
		y[0][nbligne-1]=x[nbligne-1]-x[nbligne-2];
		y[1][nbligne-1]=x[nbligne-1];
		
		

	//lecture Flags
	//-------------
	//
		nom=new char*[nbcol];
		for (j=0;j<nbcol;j++){
			nom[j]=new char[200];
		}
		for (j=0;j<nbcol;j++){
			strcpy(nom[j],"Default");
		}
	
	
	// histogramme + spec_integre +spectre derive
	// --------------------------
	
		histograme_up=new double[nbligne-1];
		histograme_down=new double[nbligne-1];
		spec_integre=new double[nbligne-1];
		spec_derive=new double[nbligne-1];
		
	// dx
	// --
	
		dx=new double [nbligne-1];
		xdemi=new double [nbligne-1];











} //Fin du constructeur Dose







// 2-------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Constructeur 2 : open Fichier -----------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------





donnees::donnees (char* Filename){
		int l;
		FILE *f;
		int i,j;
		char texte[200], texteb[200];
		double val;

	
	
	// copy de Filename dans filename
	// ------------------------------
	
		l=strlen(Filename);
		filename=new char[l];
		strcpy(filename,Filename);
	
	
//-----------------------------------------------------------------

// Programme de lecture des fichiers sources donnees au format      
// de Sebastien dont un exemple suit :                              

// ---------------------------------------------------------------- 
        
	
	
				//ELECTRON AE8MIN                            /
        			//Champ Mag: Jensen & Cain 1960   + SAA rot. /                                     
        			//Perigee      =          1400.0 km          /
				//Apogee       =          1400.0 km          /
				//Inclinaison  =            30.0 degre       /
				//                                           /
				//Ec [MeV]                                   /
				//Flux [cm!e-2!n s!e-1!n]                    /
				//   31  2                                   /
				// no data flag : 0.                         /
				//Flux                                       /
 
				//     5.000000000000000    4862107.3326339  /
				//     1.000000000000000    3487269.8425538  /
				//    0.15000000000000    2115748.4499112    /
				// ---------------------------------------------------------------------- /

				// creation  classe : donnees{                                            /
				//			  int nbligne,nbcol;                              /
				//			  char *unitex,unitey*;                           /
				//			  char **nom;                                     /
				//			  double *x,**y;  y[nb de courbes][nb de points]  /
				//			  };                                              /

				// -----------------------------------------------------------------------/

				



// ---------------------------------------------------------------- /
// --------------------- DEBUT DU PROGRAMME------------------------ /
// ---------------------------------------------------------------- /

	
	//                  ouverture du fichier /
	//---------------------------------------/

		if (strlen(filename)>=150){erreur("pathname trop long");}
		f=fopen(filename,"r");

		if(f == NULL){erreur("Impossible lire le fichier de donnees");}



	// lecture des lignes de caracteres  /
	// --------------------------------- /

		cout<<" lecture :";

		for (i=0;i<6;i++){
			fgets(texte,100,f);
			cout<<texte;

		}


	// lecture des unites de x et y  /
	// ----------------------------- /

		fgets(texte,100,f);
		fgets(texteb,100,f);
		
		l=strlen(texte);
		unitex=new char[l];
		strcpy(unitex,texte);
		
		l=strlen(texteb);
		unitey=new char[l];
		strcpy(unitey,texteb);

		


	// lecture du nombre de ligne et du nombre de colonnes  /
	// ---------------------------------------------------- /

		if (2!=fscanf(f,"%d %d",&i,&j)){erreur("manque nbligne ou nbcol");}
		fgets(texte,100,f);
		nbligne=i;
		nbcol=j-1;


	// lecture du nodata flag et du Flag=nom des axes des ordonnees /
	// ------------------------------------------------------------ /


	//lecture du nodata flag /
	// --------------------- /
		fgets(texte,100,f);
		cout<<texte;


	//lecture du flag = nom il y en a spectre.nbcol cad le nombre d'ordonnees /
	// ---------------------------------------------------------------------- /

	// allocation /
	// ---------- /
	
		//lecture Flags
		//-------------
		//
		nom=new char*[nbcol];
		for (i=0;i<nbcol;i++){
			fgets(texte,50,f);
			l=strlen(texte);
			nom[i]=new char[l];
			strcpy(nom[i],texte);
		}



	// le Blanc /
	// -------- /

		fgets(texte,100,f);

	
	// ------------------------------------------------------------ /
	//                   lecture des donnees                        /
	// ------------------------------------------------------------ /

	// Tableau une dimension /
	// --------------------- /
		
		x=new double[nbligne];
		if (x==NULL){erreur("impossible creer tableau des X");}	
		
	// Tableau deux dimensions /
	// ----------------------- /
		
		y=new double*[nbcol];
		for (j=0;j<nbcol;j++){
			y[j]=new double[nbligne];
			if (y[j]==NULL){erreur("impossible creer tableau des Y");}
		}
		


		// lecture /
		// ------- /

		for (i=0;i<nbligne;i++){
			for (j=0;j<(nbcol+1);j++){
	
				fscanf(f,"%lf\n",&val);
	
				if (j==0){x[i]=val;}
			 		 else
			 		{y[j-1][i]=val;}
		
			}
	
		}
                
                                                                                       

fclose(f);



	// histogramme + drivee +integrale
	// -------------------------------
	
		histograme_up=new double[nbligne-1];
		histograme_down=new double[nbligne-1];
		spec_integre=new double[nbligne-1];
		spec_derive=new double[nbligne-1];
		
	// dx
	// --
	
		dx=new double [nbligne-1];
		xdemi=new double [nbligne-1];
		
		
}// Fin constructeur 2:  open fichier /
	
	
	
	
	
// 3-------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- destructeur STANDARD -------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------	
	




donnees::~donnees(){

	int i,j;

	
	// nb ligne et nb colonnes
	//------------------------
		nbligne=0, nbcol=0;
	
	// unitees
	//--------
		strcpy(unitex," ");
		strcpy(unitey," ");
	
	// donnees
	//--------
		for (i=0;i<nbligne;i++){
			x[i]=0.0;
		}
	
		for (i=0;i<nbligne;i++){
			for (j=0;j<nbcol;j++){
				y[j][i]=0.0;
			}
		}

		delete[] x;
		for (j=0;j<nbcol;j++){
			delete [] y[j];
		}
		delete[] y;
	
	
	
	// Flags
	//------
	
		for (j=0;j<nbcol;j++){
			strcpy(nom[j]," ");
		}
	
		for (j=0;j<nbcol;j++){
			delete [] nom[j];
		}
	
	// histogramme, dx, xdemi, spec_integre
	// ------------------------------------
	
		for (i=0;i<nbligne-1;i++){
			histograme_up[i]=0.0;
			histograme_down[i]=0.0;
			dx[i]=0.0;
			xdemi[i]=0.0;
			spec_integre[i]=0.0;
		}
		
		for (i=0;i<nbligne-1;i++){
			delete [] histograme_up;
			delete [] histograme_down;
			delete [] dx;
			delete [] xdemi;
			delete [] spec_integre;
		}
		
		
	
		mean=0.0;
		integrale=0.0;
	
	//cout<<"End Destructor ~donnees()"<<endl;
	
}//Fin du destructeur


// 4-------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction PRINT_info ---------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::print_info(){
		int j;
		
		cout<<"nombre de points : "<<nbligne<<"   Nombre de courbes : "<<nbcol<<endl;
		cout<<"unite des X : "<<unitex<<"   unite des Y : "<<unitey<<endl;
	
		for (j=0;j<nbcol;j++){
			cout<<"Flag"<<j<<" : "<<nom[j]<<endl;
		}
	
	
	

	
}//Fin print_info



// 5-------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction PRINT_data ---------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------




void donnees::print_data(){
		int i,j;
	
											//impression de X uniquement
											//--------------------------
	
											//for (i=0;i<nbligne;i++){
											//	cout<<"X["<<i<<"] = "<<x[i]<<endl;
											//}
		for (i=0;i<nbligne;i++){
				printf("x[%d]=%13.6le  ",i,x[i]);
				for (j=0;j<nbcol;j++){
					printf("y[%d,%d]=%13.6le  ",j,i,y[j][i]);
				}
			
				printf("\n");

		}
}//Fin print_data


// 6-------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction histo --------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::histo(int numbery,int numberx=0 ){
//
	int i,nbl;
//	
//	
	nbl=nbligne-1;

//	
	initdx(dx,nbl,numberx,x,y);
	initxdemi(xdemi,nbl,numberx,x,y);
	

	// creation de l'histogramme
	//--------------------------
	
		for (i=0;i<nbl;i++){
			histograme_up[i]=y[numbery-1][i]*dx[i];
			histograme_down[i]=y[numbery-1][i+1]*dx[i];
		}
	
		//for (i=0;i<nbl;i++){
		//	cout<<"x["<<i<<"]="<<x[i]<<"   dx["<<i<<"]="<<dx[i]<<"   histo["<<i<<"]="<<histograme[i]<<endl;	
		//}
	
	
		


}// Fin fonction 6 : histo

// 6bis----------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction histo Log-----------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::histoLog(int numbery,int numberx=0 ){
//
	int i,nbl;
//	
//	
	nbl=nbligne-1;

//	
	initdx(dx,nbl,numberx,x,y);
	initxdemiLog(xdemi,nbl,numberx,x,y);
	

	// creation de l'histogramme
	//--------------------------
	
		for (i=0;i<nbl;i++){
			histograme_up[i]=y[numbery-1][i]*dx[i];
			histograme_down[i]=y[numbery-1][i+1]*dx[i];
		}
	
		//for (i=0;i<nbl;i++){
		//	cout<<"x["<<i<<"]="<<x[i]<<"   dx["<<i<<"]="<<dx[i]<<"   histo["<<i<<"]="<<histograme[i]<<endl;	
		//}
	
	
		


}// Fin fonction 6bis : histoLog




// 7-------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction Print_histo --------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

void donnees::print_histo(){
	
	int i,nbl;
	
		
	nbl=nbligne-1;

	// impression
	// ----------
	
		for (i=0;i<nbl;i++){
			//cout<<x[i]<<" "<<histograme_up[i]<<endl;
			printf("x[%d]=%le, histo_up[%d]=%le, histo_down[%d]=%le \n",i,x[i],i,histograme_up[i],i,histograme_down[i]);
		}
		
		
} //Fin fonction 7 : print_histo



// 8-------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction integrale ---------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


double donnees::integrhisto(){
	int i,nbl,j;
	double resultat_up, resultat_down, resultat;
		
	nbl=nbligne-1;
	resultat_up=0.0;
	resultat_down=0.0;
	
	// impression
	// ----------
	
		for (i=0;i<nbl;i++){
			j=nbl-1-i;
			resultat_up=resultat_up+histograme_up[j];
			resultat_down=resultat_down+histograme_down[j];	
		}
		 						       //cout<<"res="<<resultat<<endl;
								
		resultat=(resultat_up+resultat_down)/2.0;
		integrale=resultat;
		return resultat;
		

} //Fin fonction 8 : integrhisto




// 9-------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction moyenne ---------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


double donnees::moyenne(int numbery,int numberx=0 ){
	int i,nbl,j;
	double resultat_up, resultat_down, resultat;
	double *mdif_up,*mdif_down;
//	
//	
	nbl=nbligne-1;
	mdif_up=new double[nbl];
	mdif_down=new double[nbl];
	
	initdx(dx,nbl,numberx,x,y);
	initxdemi(xdemi,nbl,numberx,x,y);
	
	resultat_up=0.0;
	resultat_down=0.0;
	
	// calcul
	// ------
		for (i=0;i<nbl;i++){
			mdif_up[i]=histograme_up[i]*xdemi[i];
			mdif_down[i]=histograme_down[i]*xdemi[i];
		}
		
		for (i=0;i<nbl;i++){
			j=nbl-1-i;
			resultat_up=resultat_up+mdif_up[j];
			resultat_down=resultat_down+mdif_down[j];	
		}
								
		resultat=(resultat_up+resultat_down)/2.0;
		resultat=resultat/integrale;
		mean=resultat;
		return resultat;
		

} //Fin fonction 9 : moyenne


// 9bis----------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction moyenneLog ---------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


double donnees::moyenneLog(int numbery,int numberx=0 ){
	int i,nbl,j;
	double resultat_up, resultat_down, resultat;
	double *mdif_up,*mdif_down;
//	
//	
	nbl=nbligne-1;
	mdif_up=new double[nbl];
	mdif_down=new double[nbl];
	
	initdx(dx,nbl,numberx,x,y);
	initxdemiLog(xdemi,nbl,numberx,x,y);
	
	resultat_up=0.0;
	resultat_down=0.0;
	
	// calcul
	// ------
		for (i=0;i<nbl;i++){
			mdif_up[i]=histograme_up[i]*xdemi[i];
			mdif_down[i]=histograme_down[i]*xdemi[i];
		}
		
		for (i=0;i<nbl;i++){
			j=nbl-1-i;
			resultat_up=resultat_up+mdif_up[j];
			resultat_down=resultat_down+mdif_down[j];	
		}
								
		resultat=(resultat_up+resultat_down)/2.0;
		resultat=resultat/integrale;
		mean=resultat;
		return resultat;
		

} //Fin fonction 9 : moyenne




// 10------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction intspectre ---------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


double donnees::intspectre(){
	int i,nbl,j;
	double *ispec_up, *ispec_down;
//	
//	
	nbl=nbligne-1;
	ispec_up = new double[nbl];
	ispec_down = new double[nbl];
	
	
	
	
	// calcul
	// ------
		for (i=0;i<nbl;i++){
			ispec_up[i]=0.0;
			ispec_down[i]=0.0;
		}
		
		ispec_up[nbl-1]=histograme_up[nbl-1];
		ispec_down[nbl-1]=histograme_down[nbl-1];
		
		for (i=0;i<nbl;i++){
			j=nbl-1-i;
			ispec_up[j-1]=ispec_up[j]+histograme_up[j-1];
			ispec_down[j-1]=ispec_down[j]+histograme_down[j-1];
		}
		
		
		for (i=0;i<nbl;i++){
			spec_integre[i]=(ispec_up[i]+ispec_down[i])/2.0;
		}
		
		/*
		for (i=0;i<nbl;i++){
			cout<<i<< "  "<<ispec_up[i]<<"  "<<ispec_down[i]<<"  "<<spec_integre[i] <<endl;				
		}
		*/
		
		
		
		return spec_integre[0];
		
} //Fin fonction 10 : creation spectre integre


// 11------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction ecart quadratique --------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

double donnees::ecartquadra(int numbery,int numberx=0){
	int i,nbl,j;
	double resultat_up, resultat_down, resultat;
	double *eqdif_up,*eqdif_down;
//	
//	
	
	nbl=nbligne-1;
	eqdif_up=new double[nbl];
	eqdif_down=new double[nbl];
	
	initdx(dx,nbl,numberx,x,y);
	initxdemi(xdemi,nbl,numberx,x,y);
	
	resultat_up=0.0;
	resultat_down=0.0;
	
	
	// calcul
	// ------
		for (i=0;i<nbl;i++){
			eqdif_up[i]=histograme_up[i]*(xdemi[i]-mean)*(xdemi[i]-mean);
			eqdif_down[i]=histograme_down[i]*(xdemi[i]-mean)*(xdemi[i]-mean);
		}
		
		for (i=0;i<nbl;i++){
			j=nbl-1-i;
			resultat_up=resultat_up+eqdif_up[j];
			resultat_down=resultat_down+eqdif_down[j];	
		}
								
		resultat=(resultat_up+resultat_down)/2.0;
		resultat=resultat/integrale;
		resultat=sqrt(resultat);
		sigma=resultat;
		return resultat;
		

} //Fin fonction 11 : ecart quadratique

// 11bis---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction ecart quadratique Log ----------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

double donnees::ecartquadraLog(int numbery,int numberx=0){
	int i,nbl,j;
	double resultat_up, resultat_down, resultat;
	double *eqdif_up,*eqdif_down;
//	
//	
	
	nbl=nbligne-1;
	eqdif_up=new double[nbl];
	eqdif_down=new double[nbl];
	
	initdx(dx,nbl,numberx,x,y);
	initxdemiLog(xdemi,nbl,numberx,x,y);
	
	resultat_up=0.0;
	resultat_down=0.0;
	
	
	// calcul
	// ------
		for (i=0;i<nbl;i++){
			eqdif_up[i]=histograme_up[i]*(xdemi[i]-mean)*(xdemi[i]-mean);
			eqdif_down[i]=histograme_down[i]*(xdemi[i]-mean)*(xdemi[i]-mean);
		}
		
		for (i=0;i<nbl;i++){
			j=nbl-1-i;
			resultat_up=resultat_up+eqdif_up[j];
			resultat_down=resultat_down+eqdif_down[j];	
		}
								
		resultat=(resultat_up+resultat_down)/2.0;
		resultat=resultat/integrale;
		resultat=sqrt(resultat);
		sigma=resultat;
		return resultat;
		

} //Fin fonction 11bis : ecart quadratique Log

// 12------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction create_file --------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

void donnees::create_file(){

	// declaration /
	//-------------/
		FILE *f;
		int i,j,k;
		char texte[200], nomfich[200];



	//                  ouverture du fichier /
	//---------------------------------------/

		cout<<"Donne le nom du fichier a creer (pathname relatif) : "<<endl;
		scanf("%199s",nomfich);
		/*
		fflush(stdin);
		gets(nomfich);
		*/
		//scanf("%149s", nomfich);

		if (strlen(nomfich)>=150){erreur("pathname trop long");}

		f=fopen(nomfich,"w");

		if(f == NULL){erreur("Impossible creer le fichier de donnees");}

	// ecriture des lignes de caracteres /
	// --------------------------------- /

		cout<<"Donne la nature des resultats (<150 caracteres) : "<<endl;
		/*
		fflush(stdin);
		gets(texte);
		*/
		scanf("%199s", texte);
		fprintf(f,"%s\n",texte);

		printf("line comment 1 (<150 caracteres) : ");
		//gets(texte);
		scanf("%199s", texte);
		fprintf(f,"%s\n",texte);

		printf("line comment 2 (<150 caracteres) : ");
		//gets(texte);
		scanf("%199s", texte);
		fprintf(f,"%s\n",texte);

		printf("line comment 3 (<150 caracteres) : ");
		//gets(texte);
		scanf("%199s", texte);
		fprintf(f,"%s\n",texte);

		printf("line comment 4 (<150 caracteres) : ");
		//gets(texte);
		scanf("%199s", texte);
		fprintf(f,"%s\n",texte);


	// le blanc /
	// -------- /
		fprintf(f,"%s\n"," ");

	// les unites X et Y /
	// ----------------- /

		printf("Nature et unite de X (<150 caracteres) : ");
		//gets(texte);
		scanf("%199s", texte);
		fprintf(f,"%s\n",texte);

		printf("Nature et unite de y (<150 caracteres) : ");
		//gets(texte);
		scanf("%199s", texte);
		fprintf(f,"%s\n",texte);


	// nombre ligne et colonnes /
	// ------------------------- /

	fprintf(f," %d  %d\n",nbligne,nbcol+1);


	// no data flags /
	// ------------- /

	fprintf(f,"%s\n", "no data flag : 0.");

	
	// ecriture des flags + 1 blanc  /
	// ----------------------------- /
		

		for (i=0;i<nbcol;i++){
			printf("FLAG %d : ",i);
			//gets(texte);
			scanf("%199s", texte);
			fprintf(f,"%s\n",texte);
		}
		fprintf(f,"%s\n", "");


	// ecriture des donnees  /
	// --------------------- /

		for (i=0;i<nbligne;i++){

			fprintf(f,"%13.6le  ",x[i]);
	
			for (j=0;j<nbcol;j++){
				fprintf(f,"%13.6le  ",y[j][i]);
			}
			
			fprintf(f,"\n");

		}





fclose(f);

} //Fin fonction 12 : create_file


// 12bis---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction create_file bis --------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

void donnees::create_file(char* Title ,char* Ux ,char* Uy , char* Comments, char * nomfich){

	// declaration /
	//-------------/
		FILE *f;
		int i,j, k;
		char texte[48];
		//char * nomfich = "Resultat.map";



	//                  ouverture du fichier /
	//---------------------------------------/


		if (strlen(nomfich)>=150){erreur("pathname trop long");}

		f=fopen(nomfich,"w");

		if(f == NULL){erreur("Impossible creer le fichier de donnees");}

	// ecriture des lignes de caracteres /
	// --------------------------------- /

		cout<<"sub 1"<<endl;
		fprintf(f,"%s\n",Title);
		cout<<"sub 2"<<endl;
		fprintf(f,"%s\n","-");

		fprintf(f,"%s\n","-");

		fprintf(f,"%s\n","-");

		fprintf(f,"%s\n","-");
		


	// le blanc /
	// -------- /
		fprintf(f,"%s\n"," ");

	// les unites X et Y /
	// ----------------- /

		
		fprintf(f,"%s\n",Ux);
		fprintf(f,"%s\n",Uy);


	// nombre ligne et colonnes /
	// ------------------------- /

	fprintf(f," %d  %d\n",nbligne,nbcol+1);


	// no data flags /
	// ------------- /

	fprintf(f,"%s\n", "no data flag : 0.");

	
	// ecriture des flags + 1 blanc  /
	// ----------------------------- /
	
	
	int Ni, Nk;
	i=0;
	j=0;
	do 
	{
		
		for (Nk=0;Nk<48;Nk++){texte[Nk]=' ';}
		k=0;
										//cout<<"avant while i++ k++ k = "<<k<<endl; 
		while((Comments[i]!=',')&&(Comments[i]!='.'))
		{
		texte[k]=Comments[i];
										//cout<<"texte["<<k<<"]="<<texte[k]<<"= Comments["<<i<<"]="<<Comments[i]<<endl;
		i++;
		k++;
										//cout<<"---- dans while i++ k++ k = "<<k<<" i = "<<i<< Comments[i-1]<<Comments[i] <<endl; 
		}
		
		
		char* textebis;
										//cout<<"- apres while i++ k++ k = "<<k<<" i = "<<i<<endl;
		
		textebis = new char[k+1];
		for(Ni=0;Ni<k;Ni++){textebis[Ni]=texte[Ni];}
		textebis[k]='\0';
										//cout<<"texte["<<j<<"]="<<textebis<<endl; 
		
		if(j<nbcol){fprintf(f,"%s\n",textebis);
			    j++;}
		for(Ni=0;Ni<k;Ni++){textebis[Ni]=' ';}
		delete textebis;
		
	}
	while(Comments[i++]!='.');	

		
		fprintf(f,"%s\n", "");


	// ecriture des donnees  /
	// --------------------- /

		for (i=0;i<nbligne;i++){

			fprintf(f,"%13.6le  ",x[i]);
	
			for (j=0;j<nbcol;j++){
				fprintf(f,"%13.6le  ",y[j][i]);
			}
			
			fprintf(f,"\n");

		}





fclose(f);

cout<<" File Resultat.map created."<<endl;

} //Fin fonction 12bis : create_file


// 12ter---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction create_file bis --------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

void donnees::create_file(char* Title ,char* Ux ,char* Uy, char** name, char * nomfich){

	// declaration /
	//-------------/
		FILE *f;
		int i,j, k;
		char texte[48];
		//char * nomfich = "Resultat.map";



	//                  ouverture du fichier /
	//---------------------------------------/


		if (strlen(nomfich)>=150){erreur("pathname trop long");}

		f=fopen(nomfich,"w");

		if(f == NULL){erreur("Impossible creer le fichier de donnees");}

	// ecriture des lignes de caracteres /
	// --------------------------------- /

		cout<<"sub 1"<<endl;
		fprintf(f,"%s\n",Title);
		cout<<"sub 2"<<endl;
		fprintf(f,"%s\n","-");

		fprintf(f,"%s\n","-");

		fprintf(f,"%s\n","-");

		fprintf(f,"%s\n","-");
		


	// le blanc /
	// -------- /
		fprintf(f,"%s\n"," ");

	// les unites X et Y /
	// ----------------- /

		
		fprintf(f,"%s\n",Ux);
		fprintf(f,"%s\n",Uy);


	// nombre ligne et colonnes /
	// ------------------------- /

	fprintf(f," %d  %d\n",nbligne,nbcol+1);


	// no data flags /
	// ------------- /

	fprintf(f,"%s\n", "no data flag : 0.");

	
	// ecriture des flags + 1 blanc  /
	// ----------------------------- /
		

		for (i=0;i<nbcol;i++){
			fprintf(f,"%s\n",name[i]);
		}
		fprintf(f,"%s\n", "");


	// ecriture des donnees  /
	// --------------------- /

		for (i=0;i<nbligne;i++){

			fprintf(f,"%13.6le  ",x[i]);
	
			for (j=0;j<nbcol;j++){
				fprintf(f,"%13.6le  ",y[j][i]);
			}
			
			fprintf(f,"\n");

		}





fclose(f);

cout<<" File Resultat.map created."<<endl;

} //Fin fonction 12bis : create_file




// 13------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction Min max de fonction ------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

void donnees::minmax(int numbery){     // numbery >0 

	// declaration /
	//-------------/
	
	int i,j;
	double diffy_courant, diffy[100]; 
	
	// debut /
	// ----- /
	
	j=1;
	diffy[0]=y[numbery-1][1]-y[numbery-1][0];
	numero_ordre_extr[0]=0;
	cout<<"diff[0] = "<<diffy[0]<<endl;
	for (i=0;i<nbligne-1;i++){
		diffy_courant=y[numbery-1][i+1]-y[numbery-1][i];
							//cout<<i<<"diff_courant = "<<diffy_courant<<endl;
		if ((diffy_courant*diffy[j-1])<0.0){
			diffy[j]=diffy_courant;
			numero_ordre_extr[j]=i;
			j=j+1;
			if (j>=95){erreur("trop d'oscillation !");}
		}
	}
	
	Nbextremum=j+1;
	numero_ordre_extr[Nbextremum-1]=nbligne-1;
	
	cout<< " le nombre d'extremuns avec le premier et le dernier point est : "<<Nbextremum<<endl;
	for (i=0;i<Nbextremum;i++){
		cout<<" indice "<<i<<" : "<<numero_ordre_extr[i]<<" = "<<y[numbery-1][numero_ordre_extr[i]]<<endl;
	}
	

} //Fin fonction 13 : minmax()




// 14------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction interpolation lineaire de y on obtient x----------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

void donnees::x_de_y_lin(int numbery, int numberx, double yconnue, double *findx){     // numbery >0 

	// declaration /
	//-------------/
	
	int i,j, val, Nfind;
	double *abscisse, xinconnue;
	double extremum_max, extremum_min;
	
	
	
	// debut /
	// ----- /
	
	
	// choix de l'abscisse
	// -------------------
	
	abscisse=new double[nbligne];
	val = numberx-1;
	if (numberx!=0){
		for (i=0;i<nbligne;i++){
			abscisse[i]=y[val][i];
		}
	}
	else{
		for (i=0;i<nbligne;i++){
			abscisse[i]=x[i];
		}
		
	
	}
	
	
	
	// Calcul des extremums
	// --------------------
	double diffy_courant, diffy[100]; 
	
	
	j=1;
	diffy[0]=y[numbery-1][1]-y[numbery-1][0];
	numero_ordre_extr[0]=0;
								//cout<<"diff[0] = "<<diffy[0]<<endl;
	for (i=0;i<nbligne-1;i++){
		diffy_courant=y[numbery-1][i+1]-y[numbery-1][i];
								//cout<<i<<"diff_courant = "<<diffy_courant<<endl;
		if ((diffy_courant*diffy[j-1])<0.0){
			diffy[j]=diffy_courant;
			numero_ordre_extr[j]=i;
			j=j+1;
			if (j>=95){erreur("trop d'oscillation !");}
		}
	}
	
	Nbextremum=j+1;
	numero_ordre_extr[Nbextremum-1]=nbligne-1;
	
	cout<< " le nombre d'extremuns avec le premier et le dernier point est : "<<Nbextremum<<endl;
	for (i=0;i<Nbextremum;i++){
		cout<<" indice "<<i<<" : "<<numero_ordre_extr[i]<<" = "<<y[numbery-1][numero_ordre_extr[i]]<<endl;
	}
	
	
	
	// calcul des extremums max et min
	// -------------------------------
	
	extremum_max=y[numbery-1][numero_ordre_extr[0]];
	extremum_min=y[numbery-1][numero_ordre_extr[0]];
	
	for (i=1;i<Nbextremum;i++){
		if (extremum_max<y[numbery-1][numero_ordre_extr[i]]){extremum_max=y[numbery-1][numero_ordre_extr[i]];}
		if (extremum_min>y[numbery-1][numero_ordre_extr[i]]){extremum_min=y[numbery-1][numero_ordre_extr[i]];}
	}
	
	
	
	
	
	// calcul de l'interpolation
	// -------------------------
	
	double diff, a, b;
	Nfind=0;
	if (   (yconnue>=extremum_max)  |  (yconnue<=extremum_min) ) 
									{ cout<<" attention valeur hors de la plage"<<endl;
									  findx[0]=0.0; }
	
	
	else{
		for (i=0;i<Nbextremum-1;i++){
		
			if (  ((yconnue>y[numbery-1][numero_ordre_extr[i+1]]) & (yconnue<y[numbery-1][numero_ordre_extr[i]])) |
			      ((yconnue<y[numbery-1][numero_ordre_extr[i+1]]) & (yconnue>y[numbery-1][numero_ordre_extr[i]]))   )
			      {
			      
			      
			      diff = y[numbery-1][numero_ordre_extr[i+1]]-y[numbery-1][numero_ordre_extr[i]];
			      j=numero_ordre_extr[i];
			      
			      
			      if ( diff>0.0 ) {
			      	while (yconnue>y[numbery-1][j]) {j=j+1;}
				a=(abscisse[j]-abscisse[j-1])/(y[numbery-1][j]-y[numbery-1][j-1]);	
			      	b= abscisse[j]-a*y[numbery-1][j];
				xinconnue=a*yconnue+ b;
				findx[Nfind]=xinconnue;
				Nfind=Nfind+1;
				
				cout<<"connue "<<y[numbery-1][j]<<">"<<yconnue<<">"<<y[numbery-1][j-1]<<endl;
				cout<<"inconnue "<<abscisse[j]<<">"<<xinconnue<<">"<<abscisse[j-1]<<endl;
					  
			      }
			      if ( diff<0.0 )  {
			      	while (yconnue<y[numbery-1][j]) {j=j+1;}
				a=(abscisse[j]-abscisse[j-1])/(y[numbery-1][j]-y[numbery-1][j-1]);	
			      	b= abscisse[j]-a*y[numbery-1][j];
				xinconnue=a*yconnue+ b;
				findx[Nfind]=xinconnue;
				Nfind=Nfind+1;
				
				cout<<"connue "<<y[numbery-1][j]<<"<"<<yconnue<<"<"<<y[numbery-1][j-1]<<endl;
				cout<<"inconnue "<<abscisse[j]<<">"<<xinconnue<<">"<<abscisse[j-1]<<endl;	  
			      }
			      
			      
			      
			      }
		
		
		
		
		}
	
	
	} // fin else dans la plage
	
	delete[] abscisse;
	
	
	
	
}// Fin fonction 14 x_de_y_lin de y on obtient x





// 15------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction interpolation lineaire avec x donne y-------------------------
//---------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::y_de_x_lin(int numbery, int numberx, double xconnue, double *findy){     // numbery >0 

	// declaration /
	//-------------/
	
	int i,j, val,Nfind;
	double *abscisse, yinconnue;
	double extremum_max, extremum_min;
	
	
	
	// debut /
	// ----- /
	
	
	// choix de l'abscisse
	// -------------------
	
	abscisse=new double[nbligne];
	val = numberx-1;
	if (numberx!=0){
		for (i=0;i<nbligne;i++){
			abscisse[i]=y[val][i];
		}
		
	}
	else{
		
		for (i=0;i<nbligne;i++){
			abscisse[i]=x[i];
		}
	
	}
	
	
	
	// Calcul des extremums
	// --------------------
	double diffx_courant, diffx[100]; 
	
	
	j=1;
	diffx[0]=abscisse[1]-abscisse[0];
	numero_ordre_extr[0]=0;
								//cout<<"diff[0] = "<<diffx[0]<<endl;
	for (i=0;i<nbligne-1;i++){
		diffx_courant=abscisse[i+1]-abscisse[i];
								//cout<<i<<"diff_courant = "<<diffx_courant<<endl;
		if ((diffx_courant*diffx[j-1])<0.0){
			diffx[j]=diffx_courant;
			numero_ordre_extr[j]=i;
			j=j+1;
			if (j>=95){erreur("trop d'oscillation !");}
		}
	}
	
	Nbextremum=j+1;
	numero_ordre_extr[Nbextremum-1]=nbligne-1;
	
	cout<< " le nombre d'extremuns avec le premier et le dernier point est : "<<Nbextremum<<endl;
	for (i=0;i<Nbextremum;i++){
		cout<<" indice "<<i<<" : "<<numero_ordre_extr[i]<<" = "<<abscisse[numero_ordre_extr[i]]<<endl;
	}
	
	
	
	// calcul des extremums max et min
	// -------------------------------
	
	extremum_max=abscisse[numero_ordre_extr[0]];
	extremum_min=abscisse[numero_ordre_extr[0]];
	
	for (i=1;i<Nbextremum;i++){
		if (extremum_max<abscisse[numero_ordre_extr[i]]){extremum_max=abscisse[numero_ordre_extr[i]];}
		if (extremum_min>abscisse[numero_ordre_extr[i]]){extremum_min=abscisse[numero_ordre_extr[i]];}
	}
	
	
	
	
	
	// calcul de l'interpolation
	// -------------------------
	
	double diff, a, b;
	Nfind=0;
	
	if (   (xconnue>=extremum_max)  |  (xconnue<=extremum_min) ) 
									{ cout<<" attention valeur hors de la plage "<<endl; 
									  findy[0]=0.0; }
	
	
	else{
		for (i=0;i<Nbextremum-1;i++){
		
			if (  ((xconnue>abscisse[numero_ordre_extr[i+1]]) & (xconnue<abscisse[numero_ordre_extr[i]])) |
			      ((xconnue<abscisse[numero_ordre_extr[i+1]]) & (xconnue>abscisse[numero_ordre_extr[i]]))   )
			      {
			      
			      
			      diff = abscisse[numero_ordre_extr[i+1]]-abscisse[numero_ordre_extr[i]];
			      j=numero_ordre_extr[i];
			      
			      
			      if ( diff>0.0 ) {
			      	while (xconnue>abscisse[j]) {j=j+1;}
				a=(y[numbery-1][j]-y[numbery-1][j-1])/(abscisse[j]-abscisse[j-1]);	
			      	b= y[numbery-1][j]-a*abscisse[j];
				yinconnue=a*xconnue+ b;
				findy[Nfind]=yinconnue;
				Nfind=Nfind+1;
				
				cout<<"connue "<<abscisse[j]<<">"<<xconnue<<">"<<abscisse[j-1]<<endl;
				cout<<"inconnue "<<y[numbery-1][j]<<"-"<<yinconnue<<"-"<<y[numbery-1][j-1]<<endl;
					  
			      }
			      if ( diff<0.0 )  {
			      	while (xconnue<abscisse[j]) {j=j+1;}
				a=(y[numbery-1][j]-y[numbery-1][j-1])/(abscisse[j]-abscisse[j-1]);	
			      	b= y[numbery-1][j]-a*abscisse[j];
				yinconnue=a*xconnue+ b;
				findy[Nfind]=yinconnue;
				Nfind=Nfind+1;
				
				cout<<"connue "<<abscisse[j]<<">"<<xconnue<<">"<<abscisse[j-1]<<endl;
				cout<<"inconnue "<<y[numbery-1][j]<<"<"<<yinconnue<<"<"<<y[numbery-1][j-1]<<endl;	  
			      }
			      
			      
			      
			      }
		
		
		
		
		}
	
	
	} // fin else dans la plage
	
	delete[] abscisse;
	
	
	

	
}// Fin fonction 15 y_de_x_lin avec x donne y





// 16------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction interpolation logarithmique de y on obtient x----------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

void donnees::x_de_y_log(int numbery, int numberx, double yconnue, double *findx){     // numbery >0 

	// declaration /
	//-------------/
	
	int i,j, val, Nfind;
	double *abscisse, xinconnue;
	double extremum_max, extremum_min;
	
	
	
	// debut /
	// ----- /
	
	
	// choix de l'abscisse
	// -------------------
	
	abscisse=new double[nbligne];
	val = numberx-1;
	if (numberx!=0){
		for (i=0;i<nbligne;i++){
			abscisse[i]=y[val][i];
		}
	}
	else{
		for (i=0;i<nbligne;i++){
			abscisse[i]=x[i];
		}
		
	
	}
	
	
	
	// Calcul des extremums
	// --------------------
	double diffy_courant, diffy[100]; 
	
	
	j=1;
	diffy[0]=y[numbery-1][1]-y[numbery-1][0];
	numero_ordre_extr[0]=0;
								//cout<<"diff[0] = "<<diffy[0]<<endl;
	for (i=0;i<nbligne-1;i++){
		diffy_courant=y[numbery-1][i+1]-y[numbery-1][i];
								//cout<<i<<"diff_courant = "<<diffy_courant<<endl;
		if ((diffy_courant*diffy[j-1])<0.0){
			diffy[j]=diffy_courant;
			numero_ordre_extr[j]=i;
			j=j+1;
			if (j>=95){erreur("trop d'oscillation !");}
		}
	}
	
	Nbextremum=j+1;
	numero_ordre_extr[Nbextremum-1]=nbligne-1;
	
	cout<< " le nombre d'extremuns avec le premier et le dernier point est : "<<Nbextremum<<endl;
	for (i=0;i<Nbextremum;i++){
		cout<<" indice "<<i<<" : "<<numero_ordre_extr[i]<<" = "<<y[numbery-1][numero_ordre_extr[i]]<<endl;
	}
	
	
	
	// calcul des extremums max et min
	// -------------------------------
	
	extremum_max=y[numbery-1][numero_ordre_extr[0]];
	extremum_min=y[numbery-1][numero_ordre_extr[0]];
	
	for (i=1;i<Nbextremum;i++){
		if (extremum_max<y[numbery-1][numero_ordre_extr[i]]){extremum_max=y[numbery-1][numero_ordre_extr[i]];}
		if (extremum_min>y[numbery-1][numero_ordre_extr[i]]){extremum_min=y[numbery-1][numero_ordre_extr[i]];}
	}
	
	
	
	
	
	// calcul de l'interpolation
	// -------------------------
	
	double diff, a, b;
	Nfind=0;
	if (   (yconnue>=extremum_max)  |  (yconnue<=extremum_min) ) 
									{ cout<<" attention valeur hors de la plage"<<endl;
									  findx[0]=0.0; }							   
	
	
	else{
		for (i=0;i<Nbextremum-1;i++){
		
			if (  ((yconnue>y[numbery-1][numero_ordre_extr[i+1]]) & (yconnue<y[numbery-1][numero_ordre_extr[i]])) |
			      ((yconnue<y[numbery-1][numero_ordre_extr[i+1]]) & (yconnue>y[numbery-1][numero_ordre_extr[i]]))   )
			      {
			      
			      
			      diff = y[numbery-1][numero_ordre_extr[i+1]]-y[numbery-1][numero_ordre_extr[i]];
			      j=numero_ordre_extr[i];
			      
			      
			      if ( diff>0.0 ) {
			      	while (yconnue>y[numbery-1][j]) {j=j+1;}
				a=(log(abscisse[j])-log(abscisse[j-1]))/(y[numbery-1][j]-y[numbery-1][j-1]);	
			      	b= log(abscisse[j])-a*y[numbery-1][j];
				xinconnue=exp(a*yconnue+ b);
				findx[Nfind]=xinconnue;
				Nfind=Nfind+1;
				
				cout<<"connue "<<y[numbery-1][j]<<">"<<yconnue<<">"<<y[numbery-1][j-1]<<endl;
				cout<<"inconnue "<<abscisse[j]<<">"<<xinconnue<<">"<<abscisse[j-1]<<endl;
					  
			      }
			      if ( diff<0.0 )  {
			      	while (yconnue<y[numbery-1][j]) {j=j+1;}
				a=(log(abscisse[j])-log(abscisse[j-1]))/(y[numbery-1][j]-y[numbery-1][j-1]);	
			      	b= log(abscisse[j])-a*y[numbery-1][j];
				xinconnue=exp(a*yconnue+ b);
				findx[Nfind]=xinconnue;
				Nfind=Nfind+1;
				
				cout<<"connue "<<y[numbery-1][j]<<"<"<<yconnue<<"<"<<y[numbery-1][j-1]<<endl;
				cout<<"inconnue "<<abscisse[j]<<">"<<xinconnue<<">"<<abscisse[j-1]<<endl;	  
			      }
			      
			      
			      
			      }
		
		
		
		
		}
	
	
	} // fin else dans la plage
	
	delete[] abscisse;
	
	
	
	
}// Fin fonction 16 x_de_y_log de y on obtient x







// 17------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction interpolation lineaire avec x donne y-------------------------
//---------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::y_de_x_log(int numbery, int numberx, double xconnue, double *findy){     // numbery >0 

	// declaration /
	//-------------/
	
	int i,j, val,Nfind;
	double *abscisse, yinconnue;
	double extremum_max, extremum_min;
	
	
	
	// debut /
	// ----- /
	
	
	// choix de l'abscisse
	// -------------------
	
	abscisse=new double[nbligne];
	val = numberx-1;
	if (numberx!=0){
		for (i=0;i<nbligne;i++){
			abscisse[i]=y[val][i];
		}
	}
	else{
		for (i=0;i<nbligne;i++){
			abscisse[i]=x[i];
		}
		
	
	}
	
	
	
	// Calcul des extremums
	// --------------------
	double diffx_courant, diffx[100]; 
	
	
	j=1;
	diffx[0]=abscisse[1]-abscisse[0];
	numero_ordre_extr[0]=0;
								//cout<<"diff[0] = "<<diffx[0]<<endl;
	for (i=0;i<nbligne-1;i++){
		diffx_courant=abscisse[i+1]-abscisse[i];
								//cout<<i<<"diff_courant = "<<diffx_courant<<endl;
		if ((diffx_courant*diffx[j-1])<0.0){
			diffx[j]=diffx_courant;
			numero_ordre_extr[j]=i;
			j=j+1;
			if (j>=95){erreur("trop d'oscillation !");}
		}
	}
	
	Nbextremum=j+1;
	numero_ordre_extr[Nbextremum-1]=nbligne-1;
	/*
	cout<< " le nombre d'extremuns avec le premier et le dernier point est : "<<Nbextremum<<endl;
	for (i=0;i<Nbextremum;i++){
		cout<<" indice "<<i<<" : "<<numero_ordre_extr[i]<<" = "<<abscisse[numero_ordre_extr[i]]<<endl;
	}
	*/
	
	
	// calcul des extremums max et min
	// -------------------------------
	
	extremum_max=abscisse[numero_ordre_extr[0]];
	extremum_min=abscisse[numero_ordre_extr[0]];
	
	for (i=1;i<Nbextremum;i++){
		if (extremum_max<abscisse[numero_ordre_extr[i]]){extremum_max=abscisse[numero_ordre_extr[i]];}
		if (extremum_min>abscisse[numero_ordre_extr[i]]){extremum_min=abscisse[numero_ordre_extr[i]];}
	}
	
	
	
	
	
	// calcul de l'interpolation
	// -------------------------
	
	double diff, a, b;
	Nfind=0;
	
	if (   (xconnue>=extremum_max)  |  (xconnue<=extremum_min) ) 
									{ cout<<" attention valeur hors de la plage "<<endl; 
									  findy[0]=0.0; }
	
	
	else{
		for (i=0;i<Nbextremum-1;i++){
		
			if (  ((xconnue>abscisse[numero_ordre_extr[i+1]]) & (xconnue<abscisse[numero_ordre_extr[i]])) |
			      ((xconnue<abscisse[numero_ordre_extr[i+1]]) & (xconnue>abscisse[numero_ordre_extr[i]]))   )
			      {
			      
			      
			      diff = abscisse[numero_ordre_extr[i+1]]-abscisse[numero_ordre_extr[i]];
			      j=numero_ordre_extr[i];
			      
			      
			      if ( diff>0.0 ) {
			      	while (xconnue>abscisse[j]) {j=j+1;}
				a=(log(y[numbery-1][j])-log(y[numbery-1][j-1]))/(abscisse[j]-abscisse[j-1]);	
			      	b= log(y[numbery-1][j])-a*abscisse[j];
				yinconnue=exp(a*xconnue+ b);
				findy[Nfind]=yinconnue;
				Nfind=Nfind+1;
				
				//cout<<"connue "<<abscisse[j]<<">"<<xconnue<<">"<<abscisse[j-1]<<endl;
				//cout<<"inconnue "<<y[numbery-1][j]<<"-"<<yinconnue<<"-"<<y[numbery-1][j-1]<<endl;
					  
			      }
			      if ( diff<0.0 )  {
			      	while (xconnue<abscisse[j]) {j=j+1;}
				a=(log(y[numbery-1][j])-log(y[numbery-1][j-1]))/(abscisse[j]-abscisse[j-1]);	
			      	b= log(y[numbery-1][j])-a*abscisse[j];
				yinconnue=exp(a*xconnue+ b);
				findy[Nfind]=yinconnue;
				Nfind=Nfind+1;
				
				//cout<<"connue "<<abscisse[j]<<">"<<xconnue<<">"<<abscisse[j-1]<<endl;
				//cout<<"inconnue "<<y[numbery-1][j]<<"<"<<yinconnue<<"<"<<y[numbery-1][j-1]<<endl;	  
			      }
			      
			      
			      
			      }
		
		
		
		
		}
	
	
	} // fin else dans la plage
	
	delete[] abscisse;
	
	
	

	
}// Fin fonction 17 y_de_x_log avec x donne y




// 18------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction interpolation lineaire avec x donne y-------------------------
//---------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::y_de_x_loglog(int numbery, int numberx, double xconnue, double *findy){     // numbery >0 

	// declaration /
	//-------------/
	
	int i,j, val,Nfind;
	double *abscisse, yinconnue;
	double extremum_max, extremum_min;
	
	
	
	// debut /
	// ----- /
	
	
	// choix de l'abscisse
	// -------------------
	
	abscisse=new double[nbligne];
	val = numberx-1;
	if (numberx!=0){
		for (i=0;i<nbligne;i++){
			abscisse[i]=y[val][i];
		}
	}
	else{
		for (i=0;i<nbligne;i++){
			abscisse[i]=x[i];
		}
		
	
	}
	
	
	
	// Calcul des extremums
	// --------------------
	double diffx_courant, diffx[100]; 
	
	
	j=1;
	diffx[0]=abscisse[1]-abscisse[0];
	numero_ordre_extr[0]=0;
								//cout<<"diff[0] = "<<diffx[0]<<endl;
	for (i=0;i<nbligne-1;i++){
		diffx_courant=abscisse[i+1]-abscisse[i];
								//cout<<i<<"diff_courant = "<<diffx_courant<<endl;
		if ((diffx_courant*diffx[j-1])<0.0){
			diffx[j]=diffx_courant;
			numero_ordre_extr[j]=i;
			j=j+1;
			if (j>=95){erreur("trop d'oscillation !");}
		}
	}
	
	Nbextremum=j+1;
	numero_ordre_extr[Nbextremum-1]=nbligne-1;
	
	//cout<< " le nombre d'extremuns avec le premier et le dernier point est : "<<Nbextremum<<endl;
	//for (i=0;i<Nbextremum;i++){
	//	cout<<" indice "<<i<<" : "<<numero_ordre_extr[i]<<" = "<<abscisse[numero_ordre_extr[i]]<<endl;
	//}
	
	
	
	// calcul des extremums max et min
	// -------------------------------
	
	extremum_max=abscisse[numero_ordre_extr[0]];
	extremum_min=abscisse[numero_ordre_extr[0]];
	
	for (i=1;i<Nbextremum;i++){
		if (extremum_max<abscisse[numero_ordre_extr[i]]){extremum_max=abscisse[numero_ordre_extr[i]];}
		if (extremum_min>abscisse[numero_ordre_extr[i]]){extremum_min=abscisse[numero_ordre_extr[i]];}
	}
	
	
	
	
	
	// calcul de l'interpolation
	// -------------------------
	
	double diff, a, b;
	Nfind=0;
	
	if (   (xconnue>=extremum_max)  |  (xconnue<=extremum_min) ) 
									{ //cout<<" attention valeur hors de la plage "<<endl; 
									  findy[0]=0.0; }
	
	
	else{
		for (i=0;i<Nbextremum-1;i++){
		
			if (  ((xconnue>abscisse[numero_ordre_extr[i+1]]) & (xconnue<abscisse[numero_ordre_extr[i]])) |
			      ((xconnue<abscisse[numero_ordre_extr[i+1]]) & (xconnue>abscisse[numero_ordre_extr[i]]))   )
			      {
			      
			      
			      diff = abscisse[numero_ordre_extr[i+1]]-abscisse[numero_ordre_extr[i]];
			      j=numero_ordre_extr[i];
			      
			      
			      if ( diff>0.0 ) {
			      	while (xconnue>abscisse[j]) {j=j+1;}
					if ((y[numbery-1][j]!=0.0) && (y[numbery-1][j-1]!=0.0)){
						a=(log(y[numbery-1][j])-log(y[numbery-1][j-1]))/(log(abscisse[j])-log(abscisse[j-1]));	
			      		b= log(y[numbery-1][j])-a*log(abscisse[j]);
						yinconnue=exp(a*log(xconnue)+ b);
					}
					else {
						a=(y[numbery-1][j]-y[numbery-1][j-1])/(log(abscisse[j])-log(abscisse[j-1]));	
			      		b= y[numbery-1][j]-a*log(abscisse[j]);
						yinconnue=a*log(xconnue)+ b;
					}
					findy[Nfind]=yinconnue;
					Nfind=Nfind+1;
				
					//cout<<"connue "<<abscisse[j]<<">"<<xconnue<<">"<<abscisse[j-1]<<endl;
					//cout<<"inconnue "<<y[numbery-1][j]<<"-"<<yinconnue<<"-"<<y[numbery-1][j-1]<<endl;
					  
			      }
			      if ( diff<0.0 )  {
			      	while (xconnue<abscisse[j]) {j=j+1;}
					if ((y[numbery-1][j]!=0.0) && (y[numbery-1][j-1]!=0.0)){
						a=(log(y[numbery-1][j])-log(y[numbery-1][j-1]))/(log(abscisse[j])-log(abscisse[j-1]));	
			      		b= log(y[numbery-1][j])-a*log(abscisse[j]);
						yinconnue=exp(a*log(xconnue)+ b);
					}
					else{
						a=(y[numbery-1][j]-y[numbery-1][j-1])/(log(abscisse[j])-log(abscisse[j-1]));	
			      		b= y[numbery-1][j]-a*log(abscisse[j]);
						yinconnue=a*log(xconnue)+ b;
					}
					findy[Nfind]=yinconnue;
					Nfind=Nfind+1;
				
					//cout<<"connue "<<abscisse[j]<<">"<<xconnue<<">"<<abscisse[j-1]<<endl;
					//cout<<"inconnue "<<y[numbery-1][j]<<"<"<<yinconnue<<"<"<<y[numbery-1][j-1]<<endl;	  
			      }
			      
			      
			      
			      }
		
		
		
		
		}
	
	
	} // fin else dans la plage
	
	delete[] abscisse;
	
	
	

	
}// Fin fonction 18 y_de_x_loglog avec x donne y

// 18bis---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction interpolation lineaire avec x donne y-------------------------
//---------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

// numbery >0 min = 1
double donnees::FastYfromX(int numbery, int numberx,double x, bool x_log_scale, bool y_log_scale, bool Extra_low_limit_null, bool Extra_high_limit_null )
{
double xmin;			// Premiere valeur x du tableau
double xmax;			// Derniere valeur x du tableau
double ymin;			// Premiere valeur y du tableau <-> xmin
double ymax;			// Derniere valeur y du tableau <-> xmin

int	   imin;			// Valeur inferieure de l'encadrement
int	   imax;			// Valeur supérieure de l'encadrement
int icurrent, i, j;			// vValeur courante
double y ;				// valeur extrapolée
double x1, y1, x2, y2;	// interpolation limits
double a, b;			// affine function interpolation


int N;
N = this->nbligne;
double * tabx;
double * taby;
tabx = new double[N];
taby = new double[N];


// choix de l'abscisse et de l'ordonnée
// ------------------------------------
	int val;
	val = numberx-1;
	if (numberx!=0){
		for (i=0;i<nbligne;i++){
			tabx[i]=this->y[val][i];
		}
	}
	else{
		for (i=0;i<nbligne;i++){
			tabx[i]=this->x[i];
		}
	}
	for (i=0;i<nbligne;i++){
			taby[i]=this->y[numbery-1][i];
		}


imin = 0;
imax = N-1;
xmin = tabx [0];
xmax = tabx [N-1];
ymin = taby [0];
ymax = taby [N-1];



	if (x<=xmin) {// if - 2
		imin = 0;
		imax = 0;
		icurrent = 0;
		if (Extra_low_limit_null == true) {y = 0.0;}
		else {y = ymin;}
	}
	else{ // if - 2
		if (x>=xmax) {// if -1
			imin = N-1;
			imax = N-1;
			icurrent = N-1;
			if (Extra_high_limit_null == true) {y = 0.0;}
			else {y = ymax;}
			
		}
		else {// if -1
			
			while ((imax - imin) > 1) { 
				icurrent=(imin+imax)/2;   
					if (x < tabx[icurrent]) { // if 0
						imax=icurrent;  
					}
					else {
						imin=icurrent; 
					}// end if - 0	
			}// end while		
			//
			
			// interpolation lin or log
			x2 = tabx[imax];
			x1 = tabx[imin];
			y1 = taby[imin];
			y2 = taby[imax];
			if (x_log_scale==false) { // x linear
				if (y_log_scale==false) { // interpolation liearly y with x linearly
					a = (y2 - y1) / (x2 - x1);
					b = y1 - a * x1;
					y = a * x + b;
				}
				else{					// interpolation logarithmic y with x linearly
					if ((y2!=0.0)&&(y1!=0)) {
						a = (log(y2)-log(y1))/(x2-x1);
						b = log(y1)-a*x1;
						y = exp(a*x+ b);
					}
					else{
						a = (y2 - y1) / (x2 - x1);
						b = y1 - a * x1;
						y = a * x + b;
					}
				}
			}
			
			else					  // logarithmic
			{
				if (y_log_scale==false) {// interpolation linaerly y with x logarithmic
			      	if ((x2!=0.0)&&(x1!=0)) {
						a = (y2 - y1) /(log(x2)-log(x1));
						b = y1 - a * log(x1);
						y = a*log(x)+ b;
					}
					else{
						a = (y2 - y1) / (x2 - x1);
						b = y1 - a * x1;
						y = a * x + b;
					}
				}
				else{					// interpolation logarithmic y with x logarithmic
					if (((x2!=0.0)&&(x1!=0))&&((y2!=0.0)&&(y1!=0))) {
						a = (log(y2)-log(y1))/(log(x2)-log(x1));	
						b = log(y1)-a*log(x1);
						y = exp(a*log(x)+ b);
					}
					else {
						a = (y2 - y1) / (x2 - x1);
						b = y1 - a * x1;
						y = a * x + b;
					}
				}
			}
			
		}// end if - 1

	}// end if - 2 


//cout<<"imin, imax = "<<imin<<", "<<imax<<endl;

delete [] tabx;
delete [] taby;

return y;
}
// 18ter---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction interpolation lineaire avec x donne y-------------------------
//---------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

// numbery >0 min = 1
double donnees::FastXfromY(int numbery, int numberx,double x, bool x_log_scale, bool y_log_scale, bool Extra_low_limit_null, bool Extra_high_limit_null )
{
double xmin;			// Premiere valeur x du tableau
double xmax;			// Derniere valeur x du tableau
double ymin;			// Premiere valeur y du tableau <-> xmin
double ymax;			// Derniere valeur y du tableau <-> xmin

int	   imin;			// Valeur inferieure de l'encadrement
int	   imax;			// Valeur supérieure de l'encadrement
int icurrent, i, j;			// vValeur courante
double y ;				// valeur extrapolée
double x1, y1, x2, y2;	// interpolation limits
double a, b;			// affine function interpolation


int N;
N = this->nbligne;
double * tabx;
double * taby;
tabx = new double[N];
taby = new double[N];


// choix de l'abscisse et de l'ordonnée
// ------------------------------------
	int val;
	val = numberx-1;
	if (numberx!=0){
		for (i=0;i<nbligne;i++){
			taby[i]=this->y[val][i];
		}
	}
	else{
		for (i=0;i<nbligne;i++){
			taby[i]=this->x[i];
		}
	}
	for (i=0;i<nbligne;i++){
			tabx[i]=this->y[numbery-1][i];
		}



	


imin = 0;
imax = N-1;
xmin = tabx [0];
xmax = tabx [N-1];
ymin = taby [0];
ymax = taby [N-1];



	if (x<=xmin) {// if - 2
		imin = 0;
		imax = 0;
		icurrent = 0;
		if (Extra_low_limit_null == true) {y = 0.0;}
		else {y = ymin;}
	}
	else{ // if - 2
		if (x>=xmax) {// if -1
			imin = N-1;
			imax = N-1;
			icurrent = N-1;
			if (Extra_high_limit_null == true) {y = 0.0;}
			else {y = ymax;}
			
		}
		else {// if -1
			
			while ((imax - imin) > 1) { 
				icurrent=(imin+imax)/2;   
					if (x < tabx[icurrent]) { // if 0
						imax=icurrent;  
					}
					else {
						imin=icurrent; 
					}// end if - 0	
			}// end while		
			//
			
			// interpolation lin or log
			x2 = tabx[imax];
			x1 = tabx[imin];
			y1 = taby[imin];
			y2 = taby[imax];
			if (x_log_scale==false) { // x linear
				if (y_log_scale==false) { // interpolation liearly y with x linearly
					a = (y2 - y1) / (x2 - x1);
					b = y1 - a * x1;
					y = a * x + b;
				}
				else{					// interpolation logarithmic y with x linearly
					if ((y2!=0.0)&&(y1!=0)) {
						a = (log(y2)-log(y1))/(x2-x1);
						b = log(y1)-a*x1;
						y = exp(a*x+ b);
					}
					else{
						a = (y2 - y1) / (x2 - x1);
						b = y1 - a * x1;
						y = a * x + b;
					}
				}
			}
			
			else					  // logarithmic
			{
				if (y_log_scale==false) {// interpolation linaerly y with x logarithmic
			      	if ((x2!=0.0)&&(x1!=0)) {
						a = (y2 - y1) /(log(x2)-log(x1));
						b = y1 - a * log(x1);
						y = a*log(x)+ b;
					}
					else{
						a = (y2 - y1) / (x2 - x1);
						b = y1 - a * x1;
						y = a * x + b;
					}
				}
				else{					// interpolation logarithmic y with x logarithmic
					if (((x2!=0.0)&&(x1!=0))&&((y2!=0.0)&&(y1!=0))) {
						a = (log(y2)-log(y1))/(log(x2)-log(x1));	
						b = log(y1)-a*log(x1);
						y = exp(a*log(x)+ b);
					}
					else {
						a = (y2 - y1) / (x2 - x1);
						b = y1 - a * x1;
						y = a * x + b;
					}
				}
			}
			
		}// end if - 1

	}// end if - 2 


//cout<<"imin, imax = "<<imin<<", "<<imax<<endl;

delete [] tabx;
delete [] taby;

return y;
}



// 19------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction interpolation logarithmique de y on obtient x----------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

void donnees::x_de_y_loglog(int numbery, int numberx, double yconnue, double *findx){     // numbery >0 

	// declaration /
	//-------------/
	
	int i,j, val, Nfind;
	double *abscisse, xinconnue;
	double extremum_max, extremum_min;
	
	
	
	// debut /
	// ----- /
	
	
	// choix de l'abscisse
	// -------------------
	
	abscisse=new double[nbligne];
	val = numberx-1;
	if (numberx!=0){
		for (i=0;i<nbligne;i++){
			abscisse[i]=y[val][i];
		}
	}
	else{
		for (i=0;i<nbligne;i++){
			abscisse[i]=x[i];
		}
		
	
	}
	
	
	
	// Calcul des extremums
	// --------------------
	double diffy_courant, diffy[100]; 
	
	
	j=1;
	diffy[0]=y[numbery-1][1]-y[numbery-1][0];
	numero_ordre_extr[0]=0;
								//cout<<"diff[0] = "<<diffy[0]<<endl;
	for (i=0;i<nbligne-1;i++){
		diffy_courant=y[numbery-1][i+1]-y[numbery-1][i];
								//cout<<i<<"diff_courant = "<<diffy_courant<<endl;
		if ((diffy_courant*diffy[j-1])<0.0){
			diffy[j]=diffy_courant;
			numero_ordre_extr[j]=i;
			j=j+1;
			if (j>=95){erreur("trop d'oscillation !");}
		}
	}
	
	Nbextremum=j+1;
	numero_ordre_extr[Nbextremum-1]=nbligne-1;
	
	//cout<< " le nombre d'extremuns avec le premier et le dernier point est : "<<Nbextremum<<endl;
	//for (i=0;i<Nbextremum;i++){
	//	cout<<" indice "<<i<<" : "<<numero_ordre_extr[i]<<" = "<<y[numbery-1][numero_ordre_extr[i]]<<endl;
	//}
	
	
	
	// calcul des extremums max et min
	// -------------------------------
	
	extremum_max=y[numbery-1][numero_ordre_extr[0]];
	extremum_min=y[numbery-1][numero_ordre_extr[0]];
	
	for (i=1;i<Nbextremum;i++){
		if (extremum_max<y[numbery-1][numero_ordre_extr[i]]){extremum_max=y[numbery-1][numero_ordre_extr[i]];}
		if (extremum_min>y[numbery-1][numero_ordre_extr[i]]){extremum_min=y[numbery-1][numero_ordre_extr[i]];}
	}
	
	
	
	
	
	// calcul de l'interpolation
	// -------------------------
	
	double diff, a, b;
	Nfind=0;
	if (   (yconnue>=extremum_max)  |  (yconnue<=extremum_min) ) 
									{ cout<<" attention valeur hors de la plage"<<endl;
									  findx[0]=0.0; }							   
	
	
	else{
		for (i=0;i<Nbextremum-1;i++){
		
			if (  ((yconnue>y[numbery-1][numero_ordre_extr[i+1]]) & (yconnue<y[numbery-1][numero_ordre_extr[i]])) |
			      ((yconnue<y[numbery-1][numero_ordre_extr[i+1]]) & (yconnue>y[numbery-1][numero_ordre_extr[i]]))   )
			      {
			      
			      
			      diff = y[numbery-1][numero_ordre_extr[i+1]]-y[numbery-1][numero_ordre_extr[i]];
			      j=numero_ordre_extr[i];
			      
			      
			      if ( diff>0.0 ) {
			      	while (yconnue>y[numbery-1][j]) {j=j+1;}
				a=(log(abscisse[j])-log(abscisse[j-1]))/(log(y[numbery-1][j])-log(y[numbery-1][j-1]));	
			      	b= log(abscisse[j])-a*log(y[numbery-1][j]);
				xinconnue=exp(a*log(yconnue)+ b);
				findx[Nfind]=xinconnue;
				Nfind=Nfind+1;
				
				//cout<<"connue "<<y[numbery-1][j]<<">"<<yconnue<<">"<<y[numbery-1][j-1]<<endl;
				//cout<<"inconnue "<<abscisse[j]<<">"<<xinconnue<<">"<<abscisse[j-1]<<endl;
					  
			      }
			      if ( diff<0.0 )  {
			      	while (yconnue<y[numbery-1][j]) {j=j+1;}
				a=(log(abscisse[j])-log(abscisse[j-1]))/(log(y[numbery-1][j])-log(y[numbery-1][j-1]));	
			      	b= log(abscisse[j])-a*log(y[numbery-1][j]);
				xinconnue=exp(a*log(yconnue)+ b);
				findx[Nfind]=xinconnue;
				Nfind=Nfind+1;
				
				//cout<<"connue "<<y[numbery-1][j]<<"<"<<yconnue<<"<"<<y[numbery-1][j-1]<<endl;
				//cout<<"inconnue "<<abscisse[j]<<">"<<xinconnue<<">"<<abscisse[j-1]<<endl;	  
			      }
			      
			      
			      
			      }
		
		
		
		
		}
	
	
	} // fin else dans la plage
	
	delete[] abscisse;
	
	
	
	
}// Fin fonction 19 x_de_y_loglog de y on obtient x


// 19bis---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction interpolation avec x donne y----------------------------------
//---------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::y_de_x_loglin(int numbery, int numberx, double xconnue, double *findy){     // numbery >0 

	// declaration /
	//-------------/
	
	int i,j, val,Nfind;
	double *abscisse, yinconnue;
	double extremum_max, extremum_min;
	
	
	
	// debut /
	// ----- /
	
	
	// choix de l'abscisse
	// -------------------
	
	abscisse=new double[nbligne];
	val = numberx-1;
	if (numberx!=0){
		for (i=0;i<nbligne;i++){
			abscisse[i]=y[val][i];
		}
	}
	else{
		for (i=0;i<nbligne;i++){
			abscisse[i]=x[i];
		}
		
	
	}
	
	
	
	// Calcul des extremums
	// --------------------
	double diffx_courant, diffx[100]; 
	
	
	j=1;
	diffx[0]=abscisse[1]-abscisse[0];
	numero_ordre_extr[0]=0;
								//cout<<"diff[0] = "<<diffx[0]<<endl;
	for (i=0;i<nbligne-1;i++){
		diffx_courant=abscisse[i+1]-abscisse[i];
								//cout<<i<<"diff_courant = "<<diffx_courant<<endl;
		if ((diffx_courant*diffx[j-1])<0.0){
			diffx[j]=diffx_courant;
			numero_ordre_extr[j]=i;
			j=j+1;
			if (j>=95){erreur("trop d'oscillation !");}
		}
	}
	
	Nbextremum=j+1;
	numero_ordre_extr[Nbextremum-1]=nbligne-1;
	
	//cout<< " le nombre d'extremuns avec le premier et le dernier point est : "<<Nbextremum<<endl;
	//for (i=0;i<Nbextremum;i++){
	//	cout<<" indice "<<i<<" : "<<numero_ordre_extr[i]<<" = "<<abscisse[numero_ordre_extr[i]]<<endl;
	//}
	
	
	
	// calcul des extremums max et min
	// -------------------------------
	
	extremum_max=abscisse[numero_ordre_extr[0]];
	extremum_min=abscisse[numero_ordre_extr[0]];
	
	for (i=1;i<Nbextremum;i++){
		if (extremum_max<abscisse[numero_ordre_extr[i]]){extremum_max=abscisse[numero_ordre_extr[i]];}
		if (extremum_min>abscisse[numero_ordre_extr[i]]){extremum_min=abscisse[numero_ordre_extr[i]];}
	}
	
	
	
	
	
	// calcul de l'interpolation
	// -------------------------
	
	double diff, a, b;
	Nfind=0;
	
	if (   (xconnue>=extremum_max)  |  (xconnue<=extremum_min) ) 
									{ cout<<" attention valeur hors de la plage "<<endl; 
									  findy[0]=0.0; }
	
	
	else{
		for (i=0;i<Nbextremum-1;i++){
		
			if (  ((xconnue>abscisse[numero_ordre_extr[i+1]]) & (xconnue<abscisse[numero_ordre_extr[i]])) |
			      ((xconnue<abscisse[numero_ordre_extr[i+1]]) & (xconnue>abscisse[numero_ordre_extr[i]]))   )
			      {
			      
			      
			      diff = abscisse[numero_ordre_extr[i+1]]-abscisse[numero_ordre_extr[i]];
			      j=numero_ordre_extr[i];
			      
			      
			      if ( diff>0.0 ) {
			      	while (xconnue>abscisse[j]) {j=j+1;}
				a=(y[numbery-1][j]-y[numbery-1][j-1])/(log(abscisse[j])-log(abscisse[j-1]));	
			      	b= y[numbery-1][j]-a*log(abscisse[j]);
				yinconnue=a*log(xconnue)+ b;
				findy[Nfind]=yinconnue;
				Nfind=Nfind+1;
				
				//cout<<"connue "<<abscisse[j]<<">"<<xconnue<<">"<<abscisse[j-1]<<endl;
				//cout<<"inconnue "<<y[numbery-1][j]<<"-"<<yinconnue<<"-"<<y[numbery-1][j-1]<<endl;
					  
			      }
			      if ( diff<0.0 )  {
			      	while (xconnue<abscisse[j]) {j=j+1;}
				a=(y[numbery-1][j]-y[numbery-1][j-1])/(log(abscisse[j])-log(abscisse[j-1]));	
			      	b= y[numbery-1][j]-a*log(abscisse[j]);
				yinconnue=a*log(xconnue)+ b;
				findy[Nfind]=yinconnue;
				Nfind=Nfind+1;
				
				//cout<<"connue "<<abscisse[j]<<">"<<xconnue<<">"<<abscisse[j-1]<<endl;
				//cout<<"inconnue "<<y[numbery-1][j]<<"<"<<yinconnue<<"<"<<y[numbery-1][j-1]<<endl;	  
			      }
			      
			      
			      
			      }
		
		
		
		
		}
	
	
	} // fin else dans la plage
	
	delete[] abscisse;
	
	
	

	
}// Fin fonction 19bis y_de_x_loglin avec x donne y





// 20------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction derivespectre ------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::derivespectre(int numbery, int numberx=0){ // numbery = numero de la colonne 0 pour x et 1,2,3... pour le reste
	int i,nbl,j;                                     // numbery-1 pour y[numbery-1][i]
	
//	
//	
	nbl=nbligne-1;
	initdx(dx,nbl,numberx,x,y);
	initxdemi(xdemi,nbl,numberx,x,y);
	
	// calcul
	// ------
		
		for (i=0;i<nbl;i++){
			spec_derive[i]=(y[numbery-1][i]-y[numbery-1][i+1])/(dx[i]);
		}
		
		
		for (i=0;i<nbl;i++){
			cout<<i<<" fonction "<< x[i] <<" "<<y[numbery-1][i]<<" derivee "<<xdemi[i]<<" "<<spec_derive[i]<<endl;				
		}
		
} //Fin fonction 20 : creation spectre derive




// 20bis---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction derivespectre Log --------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::derivespectreLog(int numbery, int numberx=0){ // numbery = numero de la colonne 0 pour x et 1,2,3... pour le reste
	int i,nbl,j;                                     // numbery-1 pour y[numbery-1][i]
	
//	
//	
	nbl=nbligne-1;
	initdx(dx,nbl,numberx,x,y);
	initxdemiLog(xdemi,nbl,numberx,x,y);
	
	// calcul
	// ------
		
		for (i=0;i<nbl;i++){
			spec_derive[i]=(y[numbery-1][i]-y[numbery-1][i+1])/(dx[i]);
		}
		
		
		for (i=0;i<nbl;i++){
			cout<<i<<" fonction "<< x[i] <<" "<<y[numbery-1][i]<<" derivee "<<xdemi[i]<<" "<<spec_derive[i]<<endl;				
		}
		
} //Fin fonction 20 : creation spectre derive Log


// 20ter---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction Makehistolin -------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


donnees donnees::MakeHistoLin(int Nbin){   // Number of bin a creer pour l' Histogramme
int i,nbl,j;
double min, max, **YHistogramLin, *XHistogramLin, *tab, DELTAx; 
char **flags;
//
//
	
	nbl=nbligne;
	min=0.0;
	max=0.0;
		
		XHistogramLin=new double [Nbin];
		tab=new double [Nbin+1];
		YHistogramLin=new double*[2];
		for (j=0;j<2;j++){
			YHistogramLin[j]=new double[Nbin];
		}
		
	
	
	
	// calcul
	// ------
	
	for (i=0;i<nbl;i++){
		if (min>x[i]) {min=x[i];}
		if (max<x[i]) {max=x[i];}
	}
	
	DELTAx = (max-min)/Nbin;
	
	
	tab[0]=min;
	for (i=0;i<Nbin;i++){
		tab[i+1]=tab[i]+DELTAx;
										//cout<<"tab["<<i+1<<"]="<<tab[i+1]<<endl;
	}
	
	tab[0]=tab[0]-tab[0]/10000.0;
	tab[Nbin]=tab[Nbin]+tab[Nbin]/10000.0;
	
										//cout<<"min max dx"<< min<<"- "<< max<<" -" <<DELTAx<<endl;
	
	XHistogramLin[0]=min+DELTAx/2.0;
	YHistogramLin[0][0]=DELTAx;
	YHistogramLin[1][0]=0.0;
										//cout<<"x"<<XHistogramLin[0]<<endl;
	for (i=1;i<Nbin;i++){
		XHistogramLin[i]=XHistogramLin[i-1]+DELTAx;
		YHistogramLin[0][i]=DELTAx;
		YHistogramLin[1][i]=0.0;
										//cout<<"x"<<XHistogramLin[i]<<endl;
	}
	
	
	
	
	
	// creation de l'Histogramme
	// -------------------------
	
	for (i=0;i<nbl;i++){
	
	j=0;
	while (x[i]>=tab[j]){j++;}
	j--;
	YHistogramLin[1][j]=YHistogramLin[1][j]+1.0;
										//cout<<"i="<<i<<" YHistogramLin["<<j<<"]="<<YHistogramLin[1][j]<<" x["<<i<<"]="<<x[i]<<endl;
	}
	
	// sortie
	// ------
	
	flags=new char*[2];
	for (j=0;j<2;j++){
		flags[j]=new char[13];
	}
	
	flags[0]="Delta x";
	flags[1]="Count";
	
	
	
	donnees HistogramLin(Nbin,2,unitex,unitey,flags,XHistogramLin,YHistogramLin);
	HistogramLin.print_info();
	HistogramLin.print_data();
	return HistogramLin;


}



// 21------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- copy constructor ------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


donnees::donnees(const donnees & don){
int i,j,l;
	
	// nb ligne et nb colonnes
	//------------------------
		nbligne=don.nbligne;
		nbcol=don.nbcol;
	
	//lecture unitees
	//---------------
		l=strlen(don.unitex);
		unitex=new char[l];
		strcpy(unitex,don.unitex);
	
		l=strlen(don.unitey);
		unitey=new char[l];
		strcpy(unitey,don.unitey);
	

	//lecture donnees
	//---------------
	
		x=new double[don.nbligne];
		for (i=0;i<don.nbligne;i++){
			x[i]=don.x[i];
		}
	
		y=new double*[don.nbcol];
		for (j=0;j<don.nbcol;j++){
			y[j]=new double[don.nbligne];
		}
		for (i=0;i<don.nbligne;i++){
			for (j=0;j<don.nbcol;j++){
				y[j][i]=don.y[j][i];
			}
	
		}

	//lecture Flags
	//-------------
	//
		nom=new char*[don.nbcol];
		for (j=0;j<don.nbcol;j++){
			nom[j]=new char[200];
		}
		for (j=0;j<don.nbcol;j++){
			strcpy(nom[j],don.nom[j]);
		}
	
	
	


}//Fin du constructeur de copy



// 22------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- surcharge de l'operateur = --------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


donnees & donnees::operator=(const donnees & don){
int i,j,l;
	
	
	if (this!=&don){
		delete unitex;
		delete unitey;
		delete nom;
		delete x;
		delete y;
		
		
			nbligne=don.nbligne;
			nbcol=don.nbcol;
			
			l=strlen(don.unitex);
			unitex=new char[l];
			
			l=strlen(don.unitey);
			unitey=new char[l];
			
			x=new double[don.nbligne];
			
			y=new double*[don.nbcol];
			for (j=0;j<don.nbcol;j++){
				y[j]=new double[don.nbligne];
			}
			
			nom=new char*[don.nbcol];
			for (j=0;j<don.nbcol;j++){
				nom[j]=new char[200];
			}
			
	
	
	
	
	//lecture unitees
	//---------------
		
		strcpy(unitex,don.unitex);
		strcpy(unitey,don.unitey);
	
	//lecture donnees
	//---------------
	
		for (i=0;i<don.nbligne;i++){
			x[i]=don.x[i];
		}
	
		for (i=0;i<don.nbligne;i++){
			for (j=0;j<don.nbcol;j++){
				y[j][i]=don.y[j][i];
			}
	
		}

	//lecture Flags
	//-------------
	//
		
		for (j=0;j<don.nbcol;j++){
			strcpy(nom[j],don.nom[j]);
		}
	
	
	}
	return *this;
	

}//Fin de la surcharge de =



// 23------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- Fonction MakehistolinBis- Addata --------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::MakeHistoLinBis(double Value){ 
int j;
double max, min;

	
	// creation de l'Histogramme
	// -------------------------
	
	max = x[nbligne-1];
	min = x[0];
	
	if (Value>=max){y[2][nbligne-1]=y[2][nbligne-1]+1.0;}
	    else{
		 if (Value<min){y[2][0]=y[2][0]+1.0;}
		     else{
	         	  j=0;
	         	  while (Value>=x[j]){j++;}
	         	  j--;
	         	  y[2][j]=y[2][j]+1.0;
			  }

	    }
	 
}



int donnees::MakeHistoLinAddata(double Abscisse, double Value){

int j;
double max, min;

	
	// creation de l'Histogramme
	// -------------------------
	
	max = x[nbligne-1];
	min = x[0];
	
	if (Abscisse>=max){y[2][nbligne-1]=y[2][nbligne-1]+Value;j =nbligne-1;}
	    else{
		 if (Abscisse<min){y[2][0]=y[2][0]+Value;j = 0;}
		     else{
	         	  j=0;
	         	  while (Abscisse>=x[j]){j++;}
	         	  j--;
	         	  y[2][j]=y[2][j]+Value;
			  }

	    }




return j;



}

int donnees::MakeHistoLinAddata(double Abscisse, double Value, int NumCol){

int j;
double max, min;

	
	// creation de l'Histogramme
	// -------------------------
	
	max = x[nbligne-1];
	min = x[0];
	
	if (Abscisse>=max){y[NumCol][nbligne-1]=y[NumCol][nbligne-1]+Value; j =nbligne-1; }
	    else{
		 if (Abscisse<min){y[NumCol][0]=y[NumCol][0]+Value; j = 0;}
		     else{
	         	  j=0;
	         	  while (Abscisse>=x[j]){j++;}
	         	  j--;
	         	  y[NumCol][j]=y[NumCol][j]+Value;
			  }

	    }




return j;


}




// 24------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- surcharge operateur + -------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------



donnees operator+(const donnees& A,const donnees& B){

int Nl, Nc, i, j;
double* retourX;
double** retourY;
char** ABnom;

	if (A.nbligne==B.nbligne){
		Nl=A.nbligne;
		Nc=A.nbcol+B.nbcol+1;
	
		//lecture Flags
		//-------------
								
		ABnom=new char*[Nc];
		for (j=0;j<Nc;j++){
			ABnom[j]=new char[200];
		}
		for (j=0;j<A.nbcol;j++){
			strcpy(ABnom[j],A.nom[j]);
		}
		for (j=0;j<B.nbcol;j++){
			strcpy(ABnom[j+A.nbcol],B.nom[j]);
		}
									
		
		//lecture donnees
		//---------------
	
		retourX=new double[Nl];
							
		retourY=new double*[Nc];
		for (j=0;j<Nc;j++){
			retourY[j]=new double[Nl];
		}
		
		
		for (i=0;i<A.nbligne;i++){
			retourX[i]=A.x[i];
		}
		
		for (j=0;j<A.nbcol;j++){
			for (i=0;i<Nl;i++){
				retourY[j][i]=A.y[j][i];
									//cout<<" merde["<<j+1<<","<<i<<"]"<<A.y[j][i]<<endl;
			}
	
		}
		
		for (i=0;i<Nl;i++){
			retourY[A.nbcol][i]=B.x[i];
		}
		
		
								
		
		for (j=0;j<B.nbcol;j++){
			for (i=0;i<Nl;i++){
				retourY[j+A.nbcol+1][i]=B.y[j][i];
			}
	
		}

		
			
		
		donnees retour(Nl,Nc,A.unitex,A.unitey,ABnom,retourX,retourY);
									
		return retour;
			
	}
	else { cout<<" les tableaux n'ont pas la meme taille !!!"<<endl;
	       cout<<" exit from the code !!!"<<endl;
	       donnees retour;
	       return retour;
	       exit(-1);
	       }
}



// 25------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- constructeurs de donnees_histo ----------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

donnees_histo::donnees_histo(int Nbligne, double Min, double Max, char* Unitex, char* LinLog):donnees(Nbligne, Min,Max,Unitex,LinLog){;}
donnees_histo::donnees_histo(char*Filename):donnees(Filename){;}
donnees_histo::donnees_histo( int Nbligne,int Nbcol,char* Unitex, char *Unitey,char **Nom, double *X, double **Y ):donnees(Nbligne,Nbcol,Unitex,Unitey,Nom,X,Y ){}
donnees_histo::donnees_histo():donnees(){}
donnees_histo::donnees_histo (int NVol, double* Width, int * Accuracy, int NColonne):donnees(NVol,Width,Accuracy,NColonne){;}




donnees operator+(const donnees_histo& A,const donnees& B){

int Nl, Nc, i, j;
double* retourX;
double** retourY;
char** ABnom;

	if (A.nbligne==B.nbligne){
		Nl=A.nbligne;
		Nc=A.nbcol+B.nbcol+1;
		
		//lecture Flags
		//-------------
								
		ABnom=new char*[Nc];
		for (j=0;j<Nc;j++){
			ABnom[j]=new char[200];
		}
		for (j=0;j<A.nbcol;j++){
			strcpy(ABnom[j],A.nom[j]);
		}
		for (j=0;j<B.nbcol;j++){
			strcpy(ABnom[j+A.nbcol],B.nom[j]);
		}
								
		
		//lecture donnees
		//---------------
	
		retourX=new double[Nl];
							
		retourY=new double*[Nc];
		for (j=0;j<Nc;j++){
			retourY[j]=new double[Nl];
		}
		
		
		for (i=0;i<A.nbligne;i++){
			retourX[i]=A.x[i];
		}
		
		for (j=0;j<A.nbcol;j++){
			for (i=0;i<Nl;i++){
				retourY[j][i]=A.y[j][i];
									//cout<<" merde["<<j+1<<","<<i<<"]"<<A.y[j][i]<<endl;
			}
	
		}
		
		for (i=0;i<Nl;i++){
			retourY[A.nbcol][i]=B.x[i];
		}
		
		
								
		
		for (j=0;j<B.nbcol;j++){
			for (i=0;i<Nl;i++){
				retourY[j+A.nbcol+1][i]=B.y[j][i];
			}
	
		}

		
		
		
		donnees retour(Nl,Nc,A.unitex,A.unitey,ABnom,retourX,retourY);
								
		return retour;
		
	}
	else { cout<<" les tableaux n'ont pas la meme taille !!!"<<endl;
	       cout<<" exit from the code !!!"<<endl;
	       donnees retour;
	       return retour;
	       exit(-1);
	       }
}






// 25bis---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- operator = ------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

donnees & donnees_histo::operator=(const donnees_histo & don){
int i,j,l;
	
	
	if (this!=&don){
		delete unitex;
		delete unitey;
		delete nom;
		delete x;
		delete y;
		
		
			nbligne=don.nbligne;
			nbcol=don.nbcol;
			
			l=strlen(don.unitex);
			unitex=new char[l];
			
			l=strlen(don.unitey);
			unitey=new char[l];
			
			x=new double[don.nbligne];
			
			y=new double*[don.nbcol];
			for (j=0;j<don.nbcol;j++){
				y[j]=new double[don.nbligne];
			}
			
			nom=new char*[don.nbcol];
			for (j=0;j<don.nbcol;j++){
				nom[j]=new char[200];
			}
			
	
	
	
	
	//lecture unitees
	//---------------
		
		strcpy(unitex,don.unitex);
		strcpy(unitey,don.unitey);
	
	//lecture donnees
	//---------------
	
		for (i=0;i<don.nbligne;i++){
			x[i]=don.x[i];
		}
	
		for (i=0;i<don.nbligne;i++){
			for (j=0;j<don.nbcol;j++){
				y[j][i]=don.y[j][i];
			}
	
		}

	//lecture Flags
	//-------------
	//
		
		for (j=0;j<don.nbcol;j++){
			strcpy(nom[j],don.nom[j]);
		}
	
	
	}
	return *this;
	





}



// 26------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- fonction derive integre histogramme -----------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

donnees donnees_histo::IntegreDeriveHisto(){

char **flags;
double *tabDfDx, **tabSf;
int Nl, Nc, i, j;




	Nl=nbligne;
	Nc=nbcol+2;
					
	tabDfDx=new double[Nl];
	tabSf=new double*[1];
	for (j=0;j<1;j++){
		tabSf[j]=new double[Nl];
	}
	
	
					
	for (i=0;i<Nl;i++){
		tabDfDx[i]=y[2][i]/y[0][i];	
	}
	
	tabSf[0][Nl-1]=y[2][Nl-1];
	for (i=1;i<Nl;i++){
		tabSf[0][Nl-1-i]=tabSf[0][Nl-i]+y[2][Nl-1-i];	
	}
	
					
	
	flags=new char*[1];
	for (j=0;j<1;j++){
		flags[j]=new char[13];
	}
	
	
	
	flags[0]="Integrale";
					
					
	donnees retour(Nl,1,"Derive","Integre",flags,tabDfDx,tabSf);  
	
	//donnees don;
	//don=*this;		// conversion explicite
	//retour=don+retour;
	retour=*this+retour;
				//retour.print_data();
	return retour;

}


// 26bis---------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- fonction derive integre fonction --------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------

donnees donnees_histo::IntegreDerivefonction(){

char **flags;
double *tabDfDx, **tabSf;
int Nl, Nc, i, j;



	Nl=nbligne;
	Nc=nbcol+2;
					
	tabDfDx=new double[Nl];
	tabSf=new double*[1];
	for (j=0;j<1;j++){
		tabSf[j]=new double[Nl];
	}
	
	
					
	for (i=0;i<Nl-1;i++){
		tabDfDx[i]=-(y[2][i+1]-y[2][i])/y[0][i];	
	}
	tabDfDx[Nl-1]=-(y[2][Nl-1]-y[2][Nl])/y[0][Nl-1];	
	
	tabSf[0][Nl-1]=y[2][Nl-1]*y[0][Nl-1];
	for (i=1;i<Nl;i++){
		tabSf[0][Nl-1-i]=tabSf[0][Nl-i]+y[2][Nl-1-i]*y[0][Nl-1-i];	
	}
	
				
	
	flags=new char*[1];
	for (j=0;j<1;j++){
		flags[j]=new char[13];
	}
	
	

	flags[0]="Integrale";
					
			
	donnees retour(Nl,1,"Derive","Integre",flags,tabDfDx,tabSf);  

	//donnees don;
	//don=*this;		// conversion explicite
	//retour=don+retour;
	//retour=*this+retour;
		
				//retour.print_data();
	return retour;

}


int donnees_histo::DeriveFunction(double* Derivee){

//double *tabDfDx;
int Nl, Nc, i, j;



	Nl=nbligne;
	Nc=nbcol+2;
					
	//tabDfDx=new double[Nl];

					
	for (i=0;i<Nl-1;i++){
		//tabDfDx[i]=-(y[2][i+1]-y[2][i])/y[0][i];
		//Derivee[i] = tabDfDx[i];
		Derivee[i]=-(y[2][i+1]-y[2][i])/y[0][i];

	}
	//tabDfDx[Nl-1]=-(y[2][Nl-1]-y[2][Nl])/y[0][Nl-1];	
	//Derivee[Nl-1] = tabDfDx[Nl-1];
	Derivee[Nl-1]=-(y[2][Nl-1]-y[2][Nl])/y[0][Nl-1];
	
	
	return 1;

}



// 27------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- fonction multiplication constante -------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


void donnees::MultColonneY(double Val, int col){  

int Nl, Nc, i, j;

	Nl=nbligne;
	Nc=nbcol-1;
	
	if (col<=Nc){
	
	for (i=0;i<Nl;i++){
		y[col][i]=y[col][i]*Val;	
	}
	}

}





// 27------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------
// -------------------------- fonction moyenne histogramme ------------------------------------------
// --------------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------------


double donnees_histo::MoyenneHisto(){  
double Moy, EcartQuadra, Integrale;
int Nl, Nc, i, j;

	Nl=nbligne;
	Nc=nbcol;
	Integrale=0.0;
	Moy=0.0;
	EcartQuadra=0.0;
	
	for (i=0;i<Nl;i++){
		Integrale=Integrale+y[2][i];
		Moy=Moy+y[1][i]*y[2][i];	
	}
	Moy=Moy/Integrale;
	
	for (i=0;i<Nl;i++){
		EcartQuadra=EcartQuadra+(y[1][i]-Moy)*(y[1][i]-Moy)*y[2][i];
	}
	
	EcartQuadra=sqrt(EcartQuadra/Integrale);
	
	cout<<""<<endl;
	cout<<""<<endl;
	cout<<"--------------------------------------------------------------------------"<<endl;
	cout<<"                                                                         "<<endl;
	cout<<"             - Moyenne           = "<<Moy<<"                             "<<endl;
	cout<<"             - Integrale         = "<<Integrale<<"                       "<<endl;
	cout<<"             - Ecart quadratique = "<<EcartQuadra<<"                     "<<endl;
	cout<<"                                                                         "<<endl;
	cout<<"--------------------------------------------------------------------------"<<endl;

	
	return Moy;

}


