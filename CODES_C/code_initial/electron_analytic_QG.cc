#include "electron_analytic_QG.h"
#include <cmath>

// version 1.4
electron_analytic_QG::electron_analytic_QG(void)
{
}

electron_analytic_QG::~electron_analytic_QG(void)
{
}

double electron_analytic_QG::Get_P_LowEnergy(double Z,double E) {
	//double p = (1.772*exp(-pow(0.04*Z, 2. / 3.)) - 0.12)*E / 0.002 + 1.22;
	double p = (1.772*exp(-pow(0.04*Z, 2. / 3.)) - 0.12)*E / 0.002 + 1.6;
	return p;
}

double electron_analytic_QG::Get_Q(double Z, double E) {

	//double q = 0.00649*pow(Z, 0.98) + 1.5;
	double q = -0.0022*Z + 1.44;
	//double q = (0.008*pow(Z, 0.98) + 1.2);
	//double q = 0.008*pow(Z, 0.98) + 1.78*(0.2356*pow(E, -0.135));
	return q;
}

double electron_analytic_QG::Get_P(double Z){
	double p = 1.1 + 1.772*exp(-pow((0.04*Z),(2 / 3)));
	return p;
}


double electron_analytic_QG::Weber_range_(int Z,double w,double ro, bool gcm2){

double A = 1.06*pow(Z,-0.38)+0.18;    // g/cm2/MeV
double B = 0.22*pow(Z,-0.055)+0.78;   // SU
double C = 1.10*pow(Z, 0.29)+0.21;    // /MeV
double R=0.0;						  //in g/cm²

	R=A*w*(1-(B/(1+C*w)));				//in g/cm²

	if (gcm2!=true) {
		R=R/ro*1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm
	}
	return R;
	

}


double electron_analytic_QG::Weber_range(double w,target_material* target_essai, bool gcm2){

double A = 1.06*pow(target_essai->get_Z(),-0.38)+0.18;    // g/cm2/MeV
double B = 0.22*pow(target_essai->get_Z(),-0.055)+0.78;   // SU
double C = 1.10*pow(target_essai->get_Z(), 0.29)+0.21;    // /MeV
double R=0.0;        //in um
double ro = target_essai->get_Ro(); //g/cm3

R=A*w*(1-(B/(1+C*w)));

	if (gcm2!=true) {
		R=R/ro*1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm
	}
	return R;

}




double electron_analytic_QG::Weber_range(double w,compound_target_material* compound_essai, bool gcm2){

double A = 1.06*pow(compound_essai->MoyenneZ,-0.38)+0.18;    // g/cm2/MeV
double B = 0.22*pow(compound_essai->MoyenneZ,-0.055)+0.78;   // SU
double C = 1.10*pow(compound_essai->MoyenneZ, 0.29)+0.21;    // /MeV
double R=0.0;        //in um
double ro = compound_essai->Ro_comp; //g/cm3

R=A*w*(1-(B/(1+C*w)));

	if (gcm2!=true) {
		R=R/ro*1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm
	}
	return R;

}

double electron_analytic_QG::D_range_DE(int Z,double w,double ro, bool gcm2){

double D;							  // g/cm²
double Er;								// MeV
double F=Elec_range_coeff_power_QG[Z-1];// SU
double wo=WeberModelLimit;						  // MeV
//double Elow = Elec_range_coeff_MaxdEdx[Z-1]*1e-6;	// in MeV
double Elow = 3.0e-06; //MeV
double ww = Elow/3;								// in MeV
double s = 0.7;
double Ro_Al = RangeLimit_Al;			// g/cm²

	
double A = 1.06*pow(Z,-0.38)+0.18;    // g/cm2/MeV
double B = 0.22*pow(Z,-0.055)+0.78;   // SU
double C = 1.10*pow(Z, 0.29)+0.21;    // /MeV
double DRDE=0.0;						  //in g/cm²/MeV

	Er = wo/(  pow((Weber_range_(Z,wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[Z-1]-1),1/F)     );
	D = Weber_range_(Z,wo,ro,true)/pow(wo+Er,F);

	double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));

if (w>=wo){
	DRDE=A*(1-(B/(1+C*w)))+A*w*C*B/( pow((1.0+C*w),2.0));				//in g/cm²/MeV
}
else{
		if (w>=Elow){ DRDE=D*F*pow(w+Er,F-1);}//in g/cm²
		else {DRDE = sigma * s * pow(w,s-1)/pow(ww,s)* exp(-pow(w/ww,s));}
	}


	if (gcm2!=true) {
		DRDE=DRDE/ro*1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm/MeV
	}
	return DRDE;
	

}


double electron_analytic_QG::D_range_DE(double w,target_material* target_essai, bool gcm2){

double D;							  // g/cm²
double Er;								// MeV
double F=Elec_range_coeff_power_QG[target_essai->get_Z()-1];// SU
double wo=WeberModelLimit;						  // MeV
//double Elow = Elec_range_coeff_MaxdEdx[target_essai->get_Z()-1]*1e-6;	// in MeV
double Elow = 3.0e-06; //MeV
double ww = Elow/3;								// in MeV
double s = 0.7;
double Ro_Al = RangeLimit_Al;			// g/cm²

double ro = target_essai->get_Ro(); //g/cm3
double A = 1.06*pow(target_essai->get_Z(),-0.38)+0.18;    // g/cm2/MeV
double B = 0.22*pow(target_essai->get_Z(),-0.055)+0.78;   // SU
double C = 1.10*pow(target_essai->get_Z(), 0.29)+0.21;    // /MeV
double DRDE=0.0;						  //in g/cm²/MeV

	Er = wo/(  pow((Weber_range_(target_essai->get_Z(),wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[target_essai->get_Z()-1]-1),1/F)     );
	D = Weber_range_(target_essai->get_Z(),wo,ro,true)/pow(wo+Er,F);

	double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));

if (w>=wo){
	DRDE=A*(1-(B/(1+C*w)))+A*w*C*B/(pow((1.0+C*w),2.0));				//in g/cm²/MeV
}
else{
		if (w>=Elow){ DRDE=D*F*pow(w+Er,F-1);}//in g/cm²
		else {DRDE = sigma * s * pow(w,s-1)/pow(ww,s)* exp(-pow(w/ww,s));}
	}

	if (gcm2!=true) {
		DRDE=DRDE/ro*1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm/MeV
	}
	
	
	
	return DRDE;

}


double electron_analytic_QG::D_range_DE(double w,compound_target_material* compound_essai, bool gcm2){

	
double D;							  // g/cm²
double Er;								// MeV
int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double F=Elec_range_coeff_power_QG[ZZ-1];// SU
double wo=WeberModelLimit;						  // MeV
double Ro_Al = RangeLimit_Al;			// g/cm²
//double Elow = Elec_range_coeff_MaxdEdx[ZZ-1]*1e-6;	// in MeV
double Elow = 3.0e-06; //MeV
double ww = Elow/3;								// in MeV
double s = 0.7;
double ro = compound_essai->Ro_comp; //g/cm3
double A = 1.06*pow(compound_essai->MoyenneZ,-0.38)+0.18;    // g/cm2/MeV
double B = 0.22*pow(compound_essai->MoyenneZ,-0.055)+0.78;   // SU
double C = 1.10*pow(compound_essai->MoyenneZ, 0.29)+0.21;    // /MeV
double DRDE=0.0;						  //in g/cm²/MeV

	Er = wo/(  pow((Weber_range_(ZZ,wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[ZZ-1]-1),1/F)     );
	D = Weber_range_(ZZ,wo,ro,true)/pow(wo+Er,F);

double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));

if (w>=wo){
	DRDE=A*(1-(B/(1+C*w)))+A*w*C*B/(pow((1.0+C*w),2.0));				//in g/cm²/MeV
}
else{
		if (w>=Elow){ DRDE=D*F*pow(w+Er,F-1);}//in g/cm²
		else {DRDE = sigma * s * pow(w,s-1)/pow(ww,s)* exp(-pow(w/ww,s));}
	}

	if (gcm2!=true) {
		DRDE=DRDE/ro*1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm/MeV
	}
	
	
	
	return DRDE;

}




// -------------------------


// -------------------------
double electron_analytic_QG::rangeInverse(int Z,double R,double ro, bool gcm2){

double D;							  // g/cm²
double Er;								// MeV
double F=Elec_range_coeff_power_QG[Z-1];// SU
double wo=WeberModelLimit;						  // MeV
double Ro_Al = RangeLimit_Al;			// g/cm²
double A = 1.06*pow(Z,-0.38)+0.18;    // g/cm2/MeV
double B = 0.22*pow(Z,-0.055)+0.78;   // SU
double C = 1.10*pow(Z, 0.29)+0.21;    // /MeV
double w=0.0;							//in MeV
double range_limit = Weber_range_(Z,wo,ro,true); // g/cm²
//double Elow = Elec_range_coeff_MaxdEdx[Z-1]*1e-6;	// in MeV
double Elow = 3.0e-06; //MeV
double ww = Elow/3;								// in MeV
double s = 0.7;
double range_limit_low = range_(Z,Elow,ro,true); // g/cm²

double RR=R;        //in um or g/cm²
	if (gcm2!=true) {
		RR=R*ro/1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm
	}

double a = A*C;
double b = A*(1-B)-(RR)*C;
double c = -(RR);
double delta = b*b-4*a*c;

Er = wo/(  pow((Weber_range_(Z,wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[Z-1]-1),1/F)     );
D = Weber_range_(Z,wo,ro,true)/pow(wo+Er,F);
double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));

if (RR>=range_limit){
	w=(-b+sqrt(delta))/(2*a);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
}
else{
	if (RR>range_limit_low) {w = pow(RR/D, 1/F)-Er;}
	else{w = ww*pow(-log(1-RR/sigma),1/s);}
}
return w; // MeV


}





double electron_analytic_QG::rangeInverse(double R,target_material* target_essai, bool gcm2){

double D;							  // g/cm²
double Er;								// MeV
double F=Elec_range_coeff_power_QG[target_essai->get_Z()-1];// SU
double wo=WeberModelLimit;						  // MeV
double Ro_Al = RangeLimit_Al;			// g/cm²
double A = 1.06*pow(target_essai->get_Z(),-0.38)+0.18;    // g/cm2/MeV
double B = 0.22*pow(target_essai->get_Z(),-0.055)+0.78;   // SU
double C = 1.10*pow(target_essai->get_Z(), 0.29)+0.21;    // /MeV
double ro = target_essai->get_Ro(); //g/cm3
double w=0.0;							//in MeV
double range_limit = Weber_range(wo,target_essai,true); // g/cm²
//double Elow = Elec_range_coeff_MaxdEdx[target_essai->get_Z()-1]*1e-6;	// in MeV
double Elow = 3.0e-06; //MeV
double ww = Elow/3;								// in MeV
double s = 0.7;
double range_limit_low = range(Elow,target_essai,true); // g/cm²


double RR=R;        //in um or g/cm²
	

	if (gcm2!=true) {
		RR=R*ro/1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm
	}

double a = A*C;
double b = A*(1-B)-(RR)*C;
double c = -(RR);
double delta = b*b-4*a*c;
Er = wo/(  pow((Weber_range_(target_essai->get_Z(),wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[target_essai->get_Z()-1]-1),1/F)     );
D = Weber_range_(target_essai->get_Z(),wo,ro,true)/pow(wo+Er,F);
double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));

if (RR>=range_limit){
	w=(-b+sqrt(delta))/(2*a);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
}
else{
	if (RR>range_limit_low) {w = pow(RR/D, 1/F)-Er;}
	else{w = ww*pow(-log(1-RR/sigma),1/s);}

}
return w; // MeV



}


double electron_analytic_QG::rangeInverse(double R,compound_target_material* compound_essai, bool gcm2){

double D;							  // g/cm²
double Er;								// MeV
double wo=WeberModelLimit;						  // MeV
double Ro_Al = RangeLimit_Al;			// g/cm²
int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double F=Elec_range_coeff_power_QG[ZZ-1];// SU
//double Elow = Elec_range_coeff_MaxdEdx[ZZ-1]*1e-6;	// in MeV
double Elow = 3.0e-06; //MeV
double ww = Elow/3;								// in MeV
double s = 0.7;
double range_limit_low = range(Elow,compound_essai,true); // g/cm²


double A = 1.06*pow(compound_essai->MoyenneZ,-0.38)+0.18;    // g/cm2/MeV
double B = 0.22*pow(compound_essai->MoyenneZ,-0.055)+0.78;   // SU
double C = 1.10*pow(compound_essai->MoyenneZ, 0.29)+0.21;    // /MeV
double ro = compound_essai->Ro_comp; //g/cm3
double w=0.0;							//in MeV
double range_limit = range(wo,compound_essai,true); // g/cm²


double RR=R;        //in um or g/cm²
	if (gcm2!=true) {
		RR=R*ro/1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm
	}

double a = A*C;
double b = A*(1-B)-(RR)*C;
double c = -(RR);
double delta = b*b-4*a*c;
Er = wo/(  pow(((Weber_range_(ZZ,wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[ZZ-1])-1),1/F ) );
D = Weber_range_(ZZ,wo,ro,true)/pow(wo+Er,F);
double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));


if (RR>=range_limit){
	w=(-b+sqrt(delta))/(2*a);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
}
else{
	if (RR>range_limit_low) {w = pow(RR/D, 1/F)-Er;}
	else{w = ww*pow(-log(1-RR/sigma),1/s);}
}

return w; // MeV


}

// ------------------------- ONERA MODEL extended down to 1 eV validated down to 50 eV

double electron_analytic_QG::range_(int Z,double w,double ro, bool gcm2){

double D;							  // g/cm²
double Er;							  // MeV
double F=Elec_range_coeff_power_QG[Z-1];// SU
double wo=WeberModelLimit;						  // MeV
//double Elow = Elec_range_coeff_MaxdEdx[Z-1]*1e-6;	// in MeV
double Elow = 3.0e-06; //MeV
double ww = Elow/3;								// in MeV
double s = 0.7;

double Ro_Al = RangeLimit_Al;			// g/cm²
double R=0.0;						//in g/cm²

Er = wo/(  pow((Weber_range_(Z,wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[Z-1]-1),1/F)     );
D = Weber_range_(Z,wo,ro,true)/pow(wo+Er,F);
double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));
	
	if (w>=wo){
		R=Weber_range_(Z,w,ro,true);		//in g/cm²
	}
	else{
		if (w>=Elow){ R = D*pow(w+Er,F);}//in g/cm²
		else {R = sigma * (1-exp(-pow(w/ww,s)));}
	}

	if (gcm2!=true) {
		R=R/ro*1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm
	}
	return R;
	

}

double electron_analytic_QG::Er(int Z,double ro){

double D;							  // g/cm²
double Er;							  // MeV
double F=Elec_range_coeff_power_QG[Z-1];// SU
double wo=WeberModelLimit;						  // MeV

double Ro_Al = RangeLimit_Al;			// g/cm²
double R=0.0;						//in g/cm²

Er = wo/(  pow((Weber_range_(Z,wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[Z-1]-1),1/F)     );	
	
return Er;
}

double electron_analytic_QG::range(double w,target_material* target_essai, bool gcm2){

double D;							  // g/cm²
double Er;	
double F=Elec_range_coeff_power_QG[target_essai->get_Z()-1];// SU
double wo=WeberModelLimit;						  // MeV
//double Elow = Elec_range_coeff_MaxdEdx[target_essai->get_Z()-1]*1e-6;	// in MeV
double Elow = 3.0e-06; //MeV
double ww = Elow/3;								// in MeV
double s = 0.7;
double Ro_Al = RangeLimit_Al;			// g/cm²
double R=0.0;        //in g/cm²
double ro = target_essai->get_Ro(); //g/cm3
Er = wo/(  pow((Weber_range_(target_essai->get_Z(),wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[target_essai->get_Z()-1]-1),1/F)     );
D = Weber_range_(target_essai->get_Z(),wo,ro,true)/pow(wo+Er,F);
double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));



	if (w>=wo){
		R=Weber_range(w,target_essai,true);			//in g/cm²
	}
	else{
		if (w>=Elow){ R = D*pow(w+Er,F);}//in g/cm²
		else {R = sigma * (1-exp(-pow(w/ww,s)));}
	}

	if (gcm2!=true) {
		R=R/ro*1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm
	}
	return R;
}


double electron_analytic_QG::Er(target_material* target_essai){

double D;							  // g/cm²
double Er;	
double F=Elec_range_coeff_power_QG[target_essai->get_Z()-1];// SU
double wo=WeberModelLimit;						  // MeV

double Ro_Al = RangeLimit_Al;			// g/cm²
double R=0.0;        //in g/cm²
double ro = target_essai->get_Ro(); //g/cm3

Er = wo/(  pow((Weber_range_(target_essai->get_Z(),wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[target_essai->get_Z()-1]-1),1/F)     );
	
return Er;
}



// Range used in dissipated e for dose
double electron_analytic_QG::range(double w,compound_target_material* compound_essai, bool gcm2){

double D;							  // g/cm²
double wo=WeberModelLimit;						  // MeV
double Er;	

double Ro_Al = RangeLimit_Al;			// g/cm²
double R=0.0;        //in g/cm²
double ro = compound_essai->Ro_comp; //g/cm3
int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double F=Elec_range_coeff_power_QG[ZZ-1];// SU
//double Elow = Elec_range_coeff_MaxdEdx[ZZ-1]*1e-6;	// in MeV
double Elow = 3.0e-06; //MeV
double ww = Elow/3;								// in MeV
double s = 0.7;
Er = wo/(  pow(((Weber_range_(ZZ,wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[ZZ-1])-1),1/F ) );
D = Weber_range_(ZZ,wo,ro,true)/pow(wo+Er,F);
double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));

	if (w>=wo){
		R=Weber_range(w,compound_essai,true);			//in g/cm²
	}
	else{
		if (w>=Elow){ R = D*pow(w+Er,F);}//in g/cm²
		else {R = sigma * (1-exp(-pow(w/ww,s)));}
	}

	if (gcm2!=true) {
		R=R/ro*1e4;   // g/cm²/MeV*MeV/(g/cm3)* 1e4 =  µm
	}
	return R;
}

double electron_analytic_QG::Er(compound_target_material* compound_essai){

double D;							  // g/cm²
double wo=WeberModelLimit;						  // MeV
double Er;	

double Ro_Al = RangeLimit_Al;			// g/cm²
double R=0.0;        //in g/cm²
double ro = compound_essai->Ro_comp; //g/cm3
int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double F=Elec_range_coeff_power_QG[ZZ-1];// SU

Er = wo/(  pow(((Weber_range_(ZZ,wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[ZZ-1])-1),1/F ) );
	
return Er;
}




// -------------------------
/*
double electron_analytic_QG::hetadeX_R_compound_material(double t, double R,compound_target_material* compound_essai){
double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ);
double q = 0.0059*pow(compound_essai->MoyenneZ, 0.98)+1.1;
double heta=0.0;
heta = exp(-pow(q*t/R, p));
return heta;
}*/

/*
double electron_analytic_QG::hetadeX_R_target_material(double t, double R,target_material* target_essai){
double p = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z());
double q = 0.0059*pow(target_essai->get_Z(), 0.98)+1.1;
double heta=0.0;
heta = exp(-pow(q*t/R, p));
return heta;

}*/
double electron_analytic_QG::hetadeX_R(double t, double R,target_material* target_essai){
double p = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z())+0.13;
double q = 0.0059*pow(target_essai->get_Z(), 0.98)+1.1+0.48;
double heta=0.0;
heta = exp(-pow(q*t/R, p));
return heta;

}
double electron_analytic_QG::hetadeX_R(double E, double t, double R,target_material* target_essai){
double hbaromega = hbaromegap[target_essai->get_Z()-1]*1e-6; //MeV
//double pa = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z())+0.13;
//double qa = 0.0059*pow(target_essai->get_Z(), 0.98)+1.1+0.48;
//double pa = 1.1 + 1.772*exp(-0.04*target_essai->get_Z());
//double qa = 0.00649*pow(target_essai->get_Z(), 0.98)+1.738;

double pa = Get_P(target_essai->get_Z());
double qa = Get_Q(target_essai->get_Z(),E);

double heta=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;
/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/
if (E<0.004){ // 4 keV in MeV
	//p=(1.772*exp(-pow(0.04*target_essai->get_Z(),2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p = Get_P_LowEnergy(target_essai->get_Z(), E);
	q = qa;
}
else{
	p = pa;
	q= qa;
}
//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative

heta = exp(-pow(q*t/R, p));
return heta;

}


double electron_analytic_QG::hetadeX_R(double t, double R,compound_target_material* compound_essai){
double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;
double q = 0.0059*pow(compound_essai->MoyenneZ, 0.98)+1.1+0.28;
double heta=0.0;
heta = exp(-pow(q*t/R, p));
return heta;
}


double electron_analytic_QG::hetadeX_R(double E,double t, double R,compound_target_material* compound_essai){
int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double hbaromega = hbaromegap[ZZ-1]*1e-6; //MeV;
//double pa = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;
//double pa = 1.1 + 1.772*exp(-0.04*compound_essai->MoyenneZ);
//double qa = 0.00649*pow(compound_essai->MoyenneZ, 0.98)+1.738;
double pa = Get_P(compound_essai->MoyenneZ);
double qa = Get_Q(compound_essai->MoyenneZ,E);

double heta=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;
/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/

if (E<0.002){ // 2 keV in MeV
	//p=(1.772*exp(-pow(0.04*compound_essai->MoyenneZ,2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p = Get_P_LowEnergy(compound_essai->MoyenneZ, E);
	q = qa;
}
else{
	p = pa;
	q = -0.0022*compound_essai->MoyenneZ + 1.6;
}

//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative

heta = exp(-pow(q*t/R, p));
return heta;
}

double electron_analytic_QG::hetadeX_R_element(double t, double R,compound_target_material* compound_essai,int numComposant){
double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->Z_cible_comp[numComposant-1])+0.13;
double q = 0.0059*pow(compound_essai->Z_cible_comp[numComposant-1], 0.98)+1.1+0.28;
double heta=0.0;
heta = exp(-pow(q*t/R, p));
return heta;


}

double electron_analytic_QG::hetadeX_R_element(double E, double t, double R,compound_target_material* compound_essai,int numComposant){
double hbaromega = hbaromegap[compound_essai->Z_cible_comp[numComposant-1]-1]*1e-6; //MeV;
//double pa = 1.2 + 1.3415*exp(-0.04723*compound_essai->Z_cible_comp[numComposant-1])+0.13;
//double qa = 0.0059*pow(compound_essai->Z_cible_comp[numComposant-1], 0.98)+1.1+0.48;
//double pa = 1.1 + 1.772*exp(-0.04*compound_essai->Z_cible_comp[numComposant-1]);
//double qa = 0.00649*pow(compound_essai->Z_cible_comp[numComposant-1], 0.98)+1.738;

double pa = Get_P(compound_essai->Z_cible_comp[numComposant - 1]);
double qa = Get_Q(compound_essai->Z_cible_comp[numComposant - 1],E);

double heta=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;


/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/

if (E<0.002){ // 2 keV in MeV
	//p=(1.772*exp(-pow(0.04*compound_essai->Z_cible_comp[numComposant-1],2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p = Get_P_LowEnergy(compound_essai->Z_cible_comp[numComposant - 1], E);
	q = qa;
}
else{
	p = pa;
	q= qa;
}

//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative
heta = exp(-pow(q*t/R, p));
return heta;


}


double electron_analytic_QG::hetadeX_w(double t, double w,compound_target_material* compound_essai, bool gcm2){

double R=0.0;
R = range(w,compound_essai,gcm2);

double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;
double q = 0.0059*pow(compound_essai->MoyenneZ, 0.98)+1.1+0.28;
double heta=0.0;
heta = exp(-pow(q*t/R, p));
return heta;

}
double electron_analytic_QG::hetadeX_w(double E, double t, double w,compound_target_material* compound_essai, bool gcm2){

int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double hbaromega = hbaromegap[ZZ-1]*1e-6; //MeV;
	
double R=0.0;
R = range(w,compound_essai,gcm2);

//double pa = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;
//double qa = 0.0059*pow(compound_essai->MoyenneZ, 0.98)+1.1+0.48;
//double pa = 1.1 + 1.772*exp(-0.04*compound_essai->MoyenneZ);
//double qa = 0.00649*pow(compound_essai->MoyenneZ, 0.98)+1.738;


double pa = Get_P(compound_essai->MoyenneZ);
double qa = Get_Q(compound_essai->MoyenneZ,E);

double heta=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;
/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/

if (E<0.002){ // 2 keV in MeV
	//p=(1.772*exp(-pow(0.04*compound_essai->MoyenneZ,2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p= Get_P_LowEnergy(compound_essai->MoyenneZ, E);
	q = qa;
}
else{
	p = pa;
	q= qa;
}

//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative
heta = exp(-pow(q*t/R, p));
return heta;

}

double electron_analytic_QG::hetadeX_w(double t, double w,target_material* target_essai, bool gcm2){

double R=0.0;
R = range(w,target_essai,gcm2);

double p = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z())+0.13;
double q = 0.0059*pow(target_essai->get_Z(), 0.98)+1.1+0.28;
double heta=0.0;
heta = exp(-pow(q*t/R, p));
return heta;

}
double electron_analytic_QG::hetadeX_w(double E, double t, double w,target_material* target_essai, bool gcm2){

double hbaromega = hbaromegap[target_essai->get_Z()-1]*1e-6; //MeV;
	
double R=0.0;
R = range(w,target_essai,gcm2);

//double pa = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z())+0.13;
//double qa = 0.0059*pow(target_essai->get_Z(), 0.98)+1.1+0.48;
//double pa = 1.1 + 1.772*exp(-0.04*target_essai->get_Z());
//double qa = 0.00649*pow(target_essai->get_Z(), 0.98)+1.738;
double pa = Get_P(target_essai->get_Z());
double qa = Get_Q(target_essai->get_Z(),E);

double heta=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;
/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/
if (E<0.002){ // 2 keV in MeV
	//p=(1.772*exp(-pow(0.04*target_essai->get_Z(),2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p = Get_P_LowEnergy(target_essai->get_Z(), E);
	q = qa;
}
else{
	p = pa;
	q= qa;
}


//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative
heta = exp(-pow(q*t/R, p));
return heta;

}




double electron_analytic_QG::derivehetadeX_R(double t, double R,compound_target_material* compound_essai){

double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;
double q = 0.0059*pow(compound_essai->MoyenneZ, 0.98)+1.1+0.28;
double hetaDerivee=0.0;
hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));
return hetaDerivee;
}
double electron_analytic_QG::derivehetadeX_R(double E, double t, double R,compound_target_material* compound_essai){

int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double hbaromega = hbaromegap[ZZ-1]*1e-6; //MeV;
//double pa = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;
//double qa = 0.0059*pow(compound_essai->MoyenneZ, 0.98)+1.1+0.48;
//double pa = 1.1 + 1.772*exp(-0.04*compound_essai->MoyenneZ);
//double qa = 0.00649*pow(compound_essai->MoyenneZ, 0.98)+1.738;
double pa = Get_P(compound_essai->MoyenneZ);
double qa = Get_Q(compound_essai->MoyenneZ,E);

double hetaDerivee=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;
/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/
if (E<0.002){ // 2 keV in MeV
	//p=(1.772*exp(-pow(0.04*compound_essai->MoyenneZ,2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p = Get_P_LowEnergy(compound_essai->MoyenneZ, E);
	q = qa;
}
else{
	p = pa;
	//q= qa;
	q = -0.0022*compound_essai->MoyenneZ + 1.6;
}

//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative

hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));
//hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p))/(1-exp(-pow(q,p))); // normalisation to get the integral equal to 1
return hetaDerivee;
}

double electron_analytic_QG::derivehetadeX_R_low(double E, double t, double R,compound_target_material* compound_essai){

double q = 2.8;
double hetaDerivee=0.0;
hetaDerivee = q/R/(1-exp(-q))* exp(-q*t/R);
return hetaDerivee;
}

double electron_analytic_QG::derivehetadeX_R(double t, double R,target_material* target_essai){

double p = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z())+0.13;
double q = 0.0059*pow(target_essai->get_Z(), 0.98)+1.1+0.28;
double hetaDerivee=0.0;
hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));
return hetaDerivee;

}
double electron_analytic_QG::derivehetadeX_R(double E, double t, double R,target_material* target_essai){


double hbaromega = hbaromegap[target_essai->get_Z()-1]*1e-6; //MeV;
//double pa = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z())+0.13;
//double qa = 0.0059*pow(target_essai->get_Z(), 0.98)+1.1+0.48;
//double pa = 1.1 + 1.772*exp(-0.04*target_essai->get_Z());
//double qa = 0.00649*pow(target_essai->get_Z(), 0.98)+1.738;
double pa = Get_P(target_essai->get_Z());
double qa = Get_Q(target_essai->get_Z(),E);

double hetaDerivee=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;
/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/
if (E<0.002){ // 2 keV in MeV
	//p=(1.772*exp(-pow(0.04*target_essai->get_Z(),2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p = Get_P_LowEnergy(target_essai->get_Z(), E);
	q = qa;
}
else{
	p = pa;
	q= qa;
}

//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative
hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));
return hetaDerivee;

}


double electron_analytic_QG::derivehetadeX_R_element(double t, double R,compound_target_material* compound_essai,int numComposant){

double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->Z_cible_comp[numComposant-1])+0.13;
double q = 0.0059*pow(compound_essai->Z_cible_comp[numComposant-1], 0.98)+1.1+0.28;
double hetaDerivee=0.0;
hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));
return hetaDerivee;

}
double electron_analytic_QG::derivehetadeX_R_element(double E, double t, double R,compound_target_material* compound_essai,int numComposant){


double hbaromega = hbaromegap[compound_essai->Z_cible_comp[numComposant-1]-1]*1e-6; //MeV;


//double pa = 1.2 + 1.3415*exp(-0.04723*compound_essai->Z_cible_comp[numComposant-1])+0.13;
//double qa = 0.0059*pow(compound_essai->Z_cible_comp[numComposant-1], 0.98)+1.1+0.48;
//double pa = 1.1 + 1.772*exp(-0.04*compound_essai->Z_cible_comp[numComposant-1]);
//double qa = 0.00649*pow(compound_essai->Z_cible_comp[numComposant-1], 0.98)+1.738;

double pa = Get_P(compound_essai->Z_cible_comp[numComposant - 1]);
double qa = Get_Q(compound_essai->Z_cible_comp[numComposant - 1],E);

double hetaDerivee=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;
/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/

if (E<0.002){ // 2 keV in MeV
	//p=(1.772*exp(-pow(0.04*compound_essai->Z_cible_comp[numComposant-1],2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p = Get_P_LowEnergy(compound_essai->Z_cible_comp[numComposant - 1], E);
	q = qa;
}
else{
	p = pa;
	q= qa;
}

//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative	
hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));
return hetaDerivee;

}


double electron_analytic_QG::derivehetadeX_w(double t, double w,compound_target_material* compound_essai, bool gcm2){

double R=0.0;
R = range(w,compound_essai,gcm2);

double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;
double q = 0.0059*pow(compound_essai->MoyenneZ, 0.98)+1.1+0.28;

double hetaDerivee=0.0;
hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));

return hetaDerivee;

}
double electron_analytic_QG::derivehetadeX_w(double E, double t, double w,compound_target_material* compound_essai, bool gcm2){


int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double hbaromega = hbaromegap[ZZ-1]*1e-6; //MeV;	
	
double R=0.0;
R = range(w,compound_essai,gcm2);

//double pa = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;
//double qa = 0.0059*pow(compound_essai->MoyenneZ, 0.98)+1.1+0.48;
//double pa = 1.1 + 1.772*exp(-0.04*compound_essai->MoyenneZ);
//double qa = 0.00649*pow(compound_essai->MoyenneZ, 0.98)+1.738;

double pa = Get_P(compound_essai->MoyenneZ);
double qa = Get_Q(compound_essai->MoyenneZ,E);


double hetaDerivee=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;
/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/
if (E<0.002){ // 2 keV in MeV
	//p=(1.772*exp(-pow(0.04*compound_essai->MoyenneZ,2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p = Get_P_LowEnergy(compound_essai->MoyenneZ, E);
	q = qa;
}
else{
	p = pa;
	q= qa;
}

//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative

hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));

return hetaDerivee;

}




double electron_analytic_QG::derivehetadeX_w(double t, double w,target_material* target_essai, bool gcm2){

double R=0.0;
R = range(w,target_essai,gcm2);

double p = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z())+0.13;
double q = 0.0059*pow(target_essai->get_Z(), 0.98)+1.1+0.28;

double hetaDerivee=0.0;
hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));

return hetaDerivee;

}
double electron_analytic_QG::derivehetadeX_w(double E, double t, double w,target_material* target_essai, bool gcm2){


double hbaromega = hbaromegap[target_essai->get_Z()-1]*1e-6; //MeV;

double R=0.0;
R = range(w,target_essai,gcm2);

//double pa = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z())+0.13;
//double qa = 0.0059*pow(target_essai->get_Z(), 0.98)+1.1+0.48;
//double pa = 1.1 + 1.772*exp(-0.04*target_essai->get_Z());
//double qa = 0.00649*pow(target_essai->get_Z(), 0.98)+1.738;

double pa = Get_P(target_essai->get_Z());
double qa = Get_Q(target_essai->get_Z(),E);

double hetaDerivee=0.0;
double b = 1.0;
double c = 1.0;
double p = 0.0;
double q = 0.0;
/*
if (E<WeberModelLimit){
	if (E>=hbaromega) {
		b = log(pa)/log(WeberModelLimit/hbaromega);
		p = pow(E/hbaromega,b);
		c = log(qa)/log(WeberModelLimit/hbaromega);
		q = 2.8*pow(E/hbaromega,c);
	}
	else{
		p= 1.0;
		q = 2.8;
	}
}
else {
		p = pa;
		q= qa;
}
*/
if (E<0.002){ // 2 keV in MeV
	//p=(1.772*exp(-pow(0.04*target_essai->get_Z(),2./3.))-0.12)*E/0.002+1.22;  // 0.002 = 1/2000 10-6 MeV = 2 keV
	p = Get_P_LowEnergy(target_essai->get_Z(), E);
	q = qa;
}
else{
	p = pa;
	q= qa;
}

//p =  p * (1.604*pow(E,0.0513)); // Energy OSMOSEE correction energy dependence not to be taken into acount into the derivative


hetaDerivee = -p*q/R*pow(q/R*t, p-1)* exp(-pow(q*t/R, p));

return hetaDerivee;

}
// -------------------------------------------





double electron_analytic_QG::Dissipated_E (double E, double t, compound_target_material* compound_essai, bool gcm2, bool Gray){

int ZZ = static_cast<int>(compound_essai->MoyenneZ);
//double F=Elec_range_coeff_power[ZZ-1];// SU
double F=Elec_range_coeff_power_QG[ZZ-1];// SU
double D;							  // g/cm²
double Err=Er(compound_essai);			// MeV
double wo=WeberModelLimit;				// MeV
double Ro_Al = RangeLimit_Al;			// g/cm²
//double G=Ro_Al*Elec_range_coeff_mult[ZZ-1]; // g/cm²
double G=Ro_Al*Elec_range_coeff_mult_QG[ZZ-1]; // g/cm²
//double Elow = Elec_range_coeff_MaxdEdx[ZZ-1]*1e-6;	// in MeV
double Elow = Err/2.0;	// in MeV
double Emin = hbaromegap[ZZ-1]*1e-6;				// in MeV
double s = 0.7;
double A = 1.06*pow(compound_essai->MoyenneZ,-0.38)+0.18;		// g/cm2/MeV
double B = 0.22*pow(compound_essai->MoyenneZ,-0.055)+0.78;		// SU
double C = 1.10*pow(compound_essai->MoyenneZ, 0.29)+0.21;		// /MeV
double ro = compound_essai->Ro_comp;							//g/cm3
double T = t;
double R = 0.0;
double Dose=0.0;												//MeV/g.cm²/electron or Gray					
R=this->range(E, compound_essai, true);							// R in g/cm²
D = Weber_range_(ZZ,wo,ro,true)/pow(wo+Err,F);


if (gcm2 == false){
	T = t*ro*1e-4;												// t in µm T in g/cm²
}


if (R-T<0.0) {
	Dose = 0.0;
}
else {
	double a = A*C;
	double b = A*(1-B)-(R-T)*C;
	double c = -(R-T);
	double delta = b*b-4*a*c;
	double W = 1;
	double factHE = 1-0.1;
	double factLE = 1-0.1;
//modif
	 // artung artung la valeur de q dans la proba de transmission joue éneormément sur la profondeur à lauell  la dose se dépose 
	// en réduisant q on décale la dose vers les prondeur plus grande et on décale la courbe de SEY vers la basses énergies
	if (E>Elow){// E > Er/2

			//if (rangeInverse(R-T,compound_essai, true)>wo){
			if (E>wo){
					Dose = -1/(2*a)* (-C+1/(2*sqrt(delta))*(2*C*b-4*a))*hetadeX_R(E,T,R,compound_essai)
						-( 1/(2*a)*( sqrt(delta)-b)  )*derivehetadeX_R(E,T,R,compound_essai);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
			}
			else{
				//if (rangeInverse(R-T,compound_essai, true)>Elow){
					Dose = (pow(R-T,1/F-1)/F/pow(D,1/F))*hetadeX_R(E,T,R,compound_essai)
						-factHE*(rangeInverse(R-T,compound_essai, true))*derivehetadeX_R(E,T,R,compound_essai);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
				//}
				//else {
				//	Dose = (DE_Dr_low(rangeInverse(R-T,compound_essai, true),compound_essai))*hetadeX_R(E,T,R,compound_essai)
				//		-(rangeInverse(R-T,compound_essai, true))*derivehetadeX_R(E,T,R,compound_essai);			
				//}
			}
	}
	else{		
		if (E>Emin) {
					//Dose = (pow(R-T,1/F-1)/F/pow(D,1/F))*hetadeX_R(E,T,R,compound_essai)*((rangeInverse(R-T,compound_essai, true)-Emin)/(Elow-Emin))
					//	-(rangeInverse(R-T,compound_essai, true))*derivehetadeX_R(E,T,R,compound_essai);
					Dose = (pow(R-T,1/F-1)/F/pow(D,1/F))*hetadeX_R(E,T,R,compound_essai)*(E-Emin)/(Elow-Emin)
						-(E*((Elow-E)/(Elow-Emin))+((E-Emin)/(Elow-Emin))*(factLE*rangeInverse(R-T,compound_essai, true)))*derivehetadeX_R(E,T,R,compound_essai);
		}
		else{
			Dose =-(E)*derivehetadeX_R(E,T,R,compound_essai);	// good sion la dose est surestimée impossible de déposer plus que l'énergie incidente
		}
				
				
	}
	
// modif
/*
// last good
	if (E>Elow){

			if (rangeInverse(R-T,compound_essai, true)>wo){
					Dose = -1/(2*a)* (-C+1/(2*sqrt(delta))*(2*C*b-4*a))*hetadeX_R(E,T,R,compound_essai)
						-( 1/(2*a)*( sqrt(delta)-b)  )*derivehetadeX_R(E,T,R,compound_essai);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
			}
			else{
				if (rangeInverse(R-T,compound_essai, true)>Elow){
					Dose = (pow(R-T,1/F-1)/F/pow(D,1/F))*hetadeX_R(E,T,R,compound_essai)
						-(rangeInverse(R-T,compound_essai, true))*derivehetadeX_R(E,T,R,compound_essai);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
				}
				else {  
					
					Dose = DE_Dr_low(rangeInverse(R-T,compound_essai, true), compound_essai)* hetadeX_R(E,T,R,compound_essai)
						   -(rangeInverse(R-T,compound_essai, true))*derivehetadeX_R(E,T,R,compound_essai);	
				}
			}
	}
	else{		//Dose = (DE_Dr_low(E,compound_essai))*hetadeX_R(E,T,R,compound_essai)
				//		+(E)*derivehetadeX_R_low(E,T,R,compound_essai);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
				Dose =(E)*derivehetadeX_R_low(E,T,R,compound_essai);	// good sion la dose est surestimée impossible de déposer plus que l'énergie incidente
				//Dose = (DE_Dr_low(rangeInverse(R-T,compound_essai, true),compound_essai))*hetadeX_R(E,T,R,compound_essai)
				//		-(rangeInverse(R-T,compound_essai, true))*derivehetadeX_R(E,T,R,compound_essai);	
	}
// last good
*/
	// DE_Dr_low(rangeInverse(R-T,compound_essai, true),compound_essai)


}	

//Dose = Dose * (1 - 0.0054*ZZ);
	//*/
	/*double doseMult = 1;
	

		if (ZZ == 4) {
			doseMult = 1;
		}
		if (ZZ == 6) {
			doseMult = 1.1;
		}	
		if (ZZ == 13) {
			doseMult = 0.98;
		}
		if (ZZ == 14) {
			doseMult = 0.94;
		}

		if (ZZ == 22) {
			doseMult = 0.87;
		}
		if (ZZ == 26) {

			doseMult = 0.87;
		}
		if (ZZ == 28) {

			doseMult = 0.84;
		}
		if (ZZ == 29) {

			doseMult = 0.9;
		}
		if (ZZ == 32) {

			doseMult = 0.85;
		}
		if (ZZ == 47) {
			doseMult = 0.85;
		}
	
	Dose = Dose * doseMult;//*/






if (Gray == false){
	return Dose;							// MeV/g.cm² / electron
}
else{
	return Dose * 1.6e-10;					// MeV/g * 1.6e-13 J / 10-3 kg = J/kg -> Gray.cm2/e-
}
}

double electron_analytic_QG::DE_Dr_low(double E, compound_target_material* compound_essai){

int ZZ = static_cast<int>(compound_essai->MoyenneZ);
//double F=Elec_range_coeff_power[ZZ-1];// SU
double F=Elec_range_coeff_power_QG[ZZ-1];// SU
double D;							  // g/cm²
double wo=WeberModelLimit;						  // MeV
double Ro_Al = RangeLimit_Al;			// g/cm²
double ro = compound_essai->Ro_comp;							//g/cm3
double Err = Er(compound_essai);
//double Elow = Err/3;
double Elow = Elec_range_coeff_MaxdEdx[ZZ-1]*1e-6;	// in MeV
D = Weber_range_(ZZ,wo,ro,true)/pow(wo+Err,F);
double alpha = 1/D/F*pow(Elow+Err,1-F)/pow(Elow,3/2);
return alpha*pow(E,3/2);
}


double electron_analytic_QG::DE_Dr_lownew(double E, compound_target_material* compound_essai){

int ZZ = static_cast<int>(compound_essai->MoyenneZ);
//double F=Elec_range_coeff_power[ZZ-1];// SU
double F=Elec_range_coeff_power_QG[ZZ-1];// SU
double D;							  // g/cm²
double wo=WeberModelLimit;						  // MeV
double Ro_Al = RangeLimit_Al;			// g/cm²
double ro = compound_essai->Ro_comp;							//g/cm3
//double Elow = Elec_range_coeff_MaxdEdx[ZZ-1]*1e-6;	// in MeV
double Elow = Elec_range_coeff_MaxdEdx_QG[ZZ-1]*1e-6;	// in MeV
double ww = Elow/3;								// in MeV
double s = 0.7;
double Er;
//Er = wo/(  pow(((Weber_range_(ZZ,wo,ro,true)/Ro_Al/Elec_range_coeff_mult[ZZ-1])-1),1/F ) );
Er = wo/(  pow(((Weber_range_(ZZ,wo,ro,true)/Ro_Al/Elec_range_coeff_mult_QG[ZZ-1])-1),1/F ) );
D = Weber_range_(ZZ,wo,ro,true)/pow(wo+Er,F);
double sigma = D*pow(Elow+Er,F)/(1-exp(-pow(Elow/ww,s)));

double derive = ww/s/sigma/(1-range(E   ,compound_essai,true)/sigma)*pow(-log(1-range(E   ,compound_essai,true)/sigma), 1/s-1) 
			  /(ww/s/sigma/(1-range(Elow,compound_essai,true)/sigma)*pow(-log(1-range(Elow,compound_essai,true)/sigma), 1/s-1))
			  *(pow(range(Elow,compound_essai,true),1/F-1)/F/pow(D,1/F));
			   
return derive;
}



double electron_analytic_QG::Dissipated_E (double E, double t, target_material* target_essai, bool gcm2, bool Gray){


double D;							  // g/cm²
double Err = Er(target_essai);								// MeV
//double F=Elec_range_coeff_power[target_essai->get_Z()-1];// SU
double F=Elec_range_coeff_power_QG[target_essai->get_Z()-1];// SU
double wo=WeberModelLimit;// MeV
double Ro_Al = RangeLimit_Al;			// g/cm²
//double Elow = Err/3;
//double Elow = Elec_range_coeff_MaxdEdx[target_essai->get_Z()-1];
double Elow = Elec_range_coeff_MaxdEdx_QG[target_essai->get_Z()-1];
double A = 1.06*pow(target_essai->get_Z(),-0.38)+0.18;		// g/cm2/MeV
double B = 0.22*pow(target_essai->get_Z(),-0.055)+0.78;   // SU
double C = 1.10*pow(target_essai->get_Z(), 0.29)+0.21;    // /MeV
double ro = target_essai->get_Ro();							//g/cm3
double T = t;
double R = 0.0;
double Dose=0.0;												//MeV/g.cm²/electron or Gray
R=this->range(E, target_essai, true);		// R in g/cm²
D = Weber_range_(target_essai->get_Z(),wo,ro,true)/pow(wo+Err,F);


if (gcm2 == false){
	T = t*ro*1e-4;												// t in g/cm²
}
if (R-T<0.0) {
	Dose = 0.0;
}
else {
	double a = A*C;
	double b = A*(1-B)-(R-T)*C;
	double c = -(R-T);
	double delta = b*b-4*a*c;

	if (E>Elow){

				if (rangeInverse(R-T,target_essai, true)>wo){
						Dose = -1/(2*a)* (-C+1/(2*sqrt(delta))*(2*C*b-4*a))*hetadeX_R(E,T,R,target_essai)
						-( 1/(2*a)*( sqrt(delta)-b)  )*derivehetadeX_R(E,T,R,target_essai);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
				}
				else{
		
				Dose = (pow(R-T,1/F-1)/F/pow(D,1/F))*hetadeX_R(E,T,R,target_essai)
					-(rangeInverse(R-T,target_essai, true))*derivehetadeX_R(E,T,R,target_essai);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV
				}
	}
	else{
				Dose =-(E)*derivehetadeX_R(E,T,R,target_essai);
	}



}	



if (Gray == false){
	return Dose;							// MeV/g.cm² / electron
}
else{
	return Dose * 1.6e-10;					// MeV/g * 1.6e-13 J / 10-3 kg = J/kg -> Gray.cm2/e-
}
}

double electron_analytic_QG::DE_Dr_low(double E, target_material* target_essai){

double D;							  // g/cm²
//double F=Elec_range_coeff_power[target_essai->get_Z()-1];// SU
double F=Elec_range_coeff_power_QG[target_essai->get_Z()-1];// SU
double wo=WeberModelLimit;						  // MeV
double Ro_Al = RangeLimit_Al;			// g/cm²
double Err = Er(target_essai);
//double Elow = Err/3;
//double Elow = Elec_range_coeff_MaxdEdx[target_essai->get_Z()-1];
double Elow = Elec_range_coeff_MaxdEdx_QG[target_essai->get_Z()-1];
double ro = target_essai->get_Ro();							//g/cm3

D = Weber_range_(target_essai->get_Z(),wo,ro,true)/pow(wo+Err,F);

double alpha = 1/D/F*pow(Elow+Err,1-F)/pow(Elow,3/2);
return alpha*pow(E,3/2);
}



double electron_analytic_QG::Dissipated_E_target_material_2002 (double E, double t, target_material* target_essai, bool gcm2, bool Gray){




double A = 1.06*pow(target_essai->get_Z(),-0.38)+0.18;		// g/cm2/MeV
double B = 0.22*pow(target_essai->get_Z(),-0.055)+0.78;   // SU
double C = 1.10*pow(target_essai->get_Z(), 0.29)+0.21;    // /MeV
double ro = target_essai->get_Ro();							//g/cm3
double T = t;
double dT;
double Dose_t=0.0;												// Dose at depth T
double Dose_tdt=0.0;											// Dose at depth T+dT for derivative calculation
double R = 0.0;
double Dose=0.0;											//MeV/g.cm²/electron or Gray


R=this->range(E, target_essai, true);		// R in g/cm²

if (gcm2 == false){
	T = t*ro*1e-4;												// t in g/cm²
}
dT = T/100.;													//dt in g/cm²

if (R-T<0.0) {
	Dose = 0.0;
}
else {
	double a = A*C;
	double b = A*(1-B)-(R-T)*C;
	double c = -(R-T);
	double delta = b*b-4*a*c;

	Dose_t = -( 1/(2*a)*( sqrt(delta)-b)  )*hetadeX_R(T,R,target_essai);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV

	T = T+dT;
	b = A*(1-B)-(R-T)*C;
	c = -(R-T);
	delta = b*b-4*a*c;
	
	Dose_tdt = -( 1/(2*a)*( sqrt(delta)-b)  )*hetadeX_R(T,R,target_essai);			// (um*g/cm3*1e-4)/(g/cm2/MeV)=MeV

	Dose = (Dose_tdt-Dose_t)/dT;
}	

if (Gray == false){
	return Dose;							// MeV/g.cm² / electron
}
else{
	return Dose * 1.6e-10;					// MeV/g * 1.6e-13 J / 10-3 kg = J/kg -> Gray.cm2/e-
}


}






double electron_analytic_QG::Dose_target_material_2002 (double E, double t, target_material* target_essai, bool gcm2, bool Gray){


double p = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z());	// no unit
double T = t;
double Dose=0.0;
double ro = 0.0;
double R = 0.0;

R=this->range(E, target_essai, true);		// R in g/cm²
ro = target_essai->get_Ro();	

if (gcm2 == false){
	T = t*ro*1e-4;												// t in g/cm²
}

//if ((R-T)>0.0) {
	if (T/R<=0.9) {Dose = Dissipated_E_target_material_2002(E, T,target_essai,true,Gray);}
	else{ Dose = Dissipated_E_target_material_2002(E, 0.9*R,target_essai,true,Gray) * pow((hetadeX_R(T, R,target_essai)/hetadeX_R(0.9*R, R,target_essai)),4/p);}
//}
//else{
//	Dose = 0.0;
//}


return Dose;
}
double electron_analytic_QG::Dose (double E, double t, compound_target_material* compound_essai, bool gcm2, bool Gray){


//double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;	// no unit
//double p = 1.1 + 1.772*exp(-0.04*compound_essai->MoyenneZ);





double p = Get_P_LowEnergy(compound_essai->MoyenneZ, E);
int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double wo=WeberModelLimit;				// MeV
double Emin = hbaromegap[ZZ-1]*1e-6;


double T = t;
double Dose=0.0;
double ro = 0.0;
double R = 0.0;
R=this->range(E, compound_essai, true);		// R in g/cm²
ro = compound_essai->Ro_comp;
double teta_inc = 0.0;
if (gcm2 == false){
	T = t*ro*1e-4;												// t in g/cm²
}

double BSYieldLow1 = 0.2;
double BSYieldELow1 = 20.0*1e-6;
double BSYieldELow2 = 200.0*1e-6;
double BSYield = 0;
double BSYieldYield = 0.25; // percentage reduction between energy min and max
double BSYieldmax = 0.22;	// max value for the minium enbergy 199 eV
double BSYieldEmin = 199*1e-6; // energy min corresponding to the max yield 
double BSYieldEmax = 700*1e-6; // energy ax corresponding to the min yield 
double BSYieldmin = BSYieldmax*(1-BSYieldYield);
double aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
double bLow = BSYieldmax-aLow*BSYieldEmin;

// Begin BSYield as a function of incident E at 0° incidence
if (ZZ < 15) {
	BSYield = 0.22;
	//BSYield=0.0709*log(E*1e6)-0.1073; // 60°
	
	if (ZZ == 4) {
		/*
		if (E>575*1e-6) {BSYield = 1.5*pow(575,-0.5);}
		else {
			BSYield = 1.5*pow(E*1e6,-0.5);
			if (E<=200*1e-6) {
				BSYield = 1.5*pow(200,-0.5);
				if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}	
			}
		}
		*/

		
		BSYieldLow1 = 0.2;
		BSYieldELow1 = 20.0*1e-6;
		BSYield=0.3;
		BSYieldYield = 0.25; // percentage reduction between energy min and max
		BSYieldmax = 0.3;	// max value for the minium energy 199 eV
		BSYieldEmin = 201*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 2000*1e-6; // energy ax corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;

		//if (E<=BSYieldELow) {BSYield =BSYieldLow;}
		//if (E>BSYieldELow && E<=BSYieldEmin) {BSYield =aLow*E+bLow;}
		if (E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}



	}
	if (ZZ == 6) {
		
		/*
		if (E>575*1e-6) {BSYield = 0.5*pow(575,-0.5);}
		else {
			BSYield = 0.5*pow(E*1e6,-0.5);
			if (E<=200*1e-6) {
				BSYield = 0.5*pow(200,-0.5);
				if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}	
			}
		}
		*/
		
		//BSYield=0.23;
		//BSYieldYield = 0.8; // percentage reduction between energy min and max
		//BSYieldmax = 0.23;	// max value for the minium energy 199 eV
		//BSYieldEmin = 21*1e-6; // energy min corresponding to the max yield 
		//BSYieldEmax = 500*1e-6; // energy ax corresponding to the min yield 
		
		BSYield=0.1;
		BSYieldYield = 0.8; // percentage reduction between energy min and max
		BSYieldmax = 0.1;	// max value for the minium energy 199 eV
		BSYieldEmin = 21*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 700*1e-6; // energy ax corresponding to the min yield 
		
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}




	}
	if (ZZ == 13) {
		/*
		if (E>575*1e-6) {BSYield = 3*pow(575,-0.5);}
		else {
			BSYield = 3*pow(E*1e6,-0.5);
			if (E<=200*1e-6) {
				BSYield = 3*pow(200,-0.5);
				if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}	
			}		
		}
		*/
		BSYieldLow1 = 0.2;
		BSYieldELow1 = 20.0*1e-6;
		BSYield=0.3;
		BSYieldYield = 0.25; // percentage reduction between energy min and max
		BSYieldmax = 0.3;	// max value for the minium energy 199 eV
		BSYieldEmin = 201*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 2000*1e-6; // energy ax corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;

		//if (E<=BSYieldELow) {BSYield =BSYieldLow;}
		//if (E>BSYieldELow && E<=BSYieldEmin) {BSYield =aLow*E+bLow;}
		if (E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}
	}

	if (ZZ == 14) {
		/*
		if (E>575*1e-6) {BSYield = 2.65*pow(575,-0.5);}
		else {
			BSYield = 2.65*pow(E*1e6,-0.5);
			if (E<=200*1e-6) {
				BSYield = 2.65*pow(200,-0.5);
				if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}	
			}		
		}
		*/
		BSYieldLow1 = 0.2;
		BSYieldELow1 = 20.0*1e-6;
		BSYield=0.3;
		BSYieldYield = 0.25; // percentage reduction between energy min and max
		BSYieldmax = 0.3;	// max value for the minium energy 199 eV
		BSYieldEmin = 201*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 2000*1e-6; // energy ax corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;

		//if (E<=BSYieldELow) {BSYield =BSYieldLow;}
		//if (E>BSYieldELow && E<=BSYieldEmin) {BSYield =aLow*E+bLow;}
		if (E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}
	}



}
else {// Cu and Ag Fe, Ni Ge 22 26 28 29 32 47
	if (ZZ == 22) {
		/*
		if (E>575*1e-6) {BSYield = 2.65*pow(575,-0.5);}
		else {
			BSYield = 2.65*pow(E*1e6,-0.5);
			if (E<=200*1e-6) {
				BSYield = 2.65*pow(200,-0.5);
				if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}	
			}		
		}
		*/
		BSYieldLow1 = 0.2;
		BSYieldELow1 = 20.0*1e-6;
		BSYield=0.3;
		BSYieldYield = 0.25; // percentage reduction between energy min and max
		BSYieldmax = 0.3;	// max value for the minium energy 199 eV
		BSYieldEmin = 201*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 2000*1e-6; // energy ax corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;
		
		//if (E<=BSYieldELow) {BSYield =BSYieldLow;}
		//if (E>BSYieldELow && E<=BSYieldEmin) {BSYield =aLow*E+bLow;}
		if (E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}

	}
	if (ZZ == 26) {
		/*
		if (E>575*1e-6) {BSYield = 4.5*pow(575,-0.5);}
		else {
			BSYield = 4.5*pow(E*1e6,-0.5);
			if (E<=200*1e-6) {
				BSYield = 4.5*pow(200,-0.5);
				if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}	
			}		
		}
		*/
		
		
		BSYieldLow1 = 0.35;
		BSYieldELow1 = 20.0*1e-6;
		BSYieldELow2 = 200.0*1e-6;
		BSYield=0.35;
		BSYieldYield = 0.6; // percentage reduction between energy min and max
		BSYieldmax = 0.35;	// max value for the minium energy 199 eV
		BSYieldEmin = 400*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 3000*1e-6; // energy max corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;
		
		if (E<=BSYieldELow1) {BSYield =BSYieldLow1;}
		if (E>BSYieldELow1 && E<=BSYieldELow2) {BSYield =aLow*E+bLow;}
		if (E>BSYieldELow2 && E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}
	}
	if (ZZ == 28) {
		/*
		if (E>575*1e-6) {BSYield = 4.5*pow(575,-0.5);}
		else {
			BSYield = 4.5*pow(E*1e6,-0.5);
			if (E<=200*1e-6) {
				BSYield = 4.5*pow(200,-0.5);
				if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}	
			}		
		}
		*/
		BSYieldLow1 = 0.35;
		BSYieldELow1 = 20.0*1e-6;
		BSYieldELow2 = 200.0*1e-6;
		BSYield=0.35;
		BSYieldYield = 0.6; // percentage reduction between energy min and max
		BSYieldmax = 0.35;	// max value for the minium energy 199 eV
		BSYieldEmin = 400*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 3000*1e-6; // energy max corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;
		
		if (E<=BSYieldELow1) {BSYield =BSYieldLow1;}
		if (E>BSYieldELow1 && E<=BSYieldELow2) {BSYield =aLow*E+bLow;}
		if (E>BSYieldELow2 && E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}

	}
	if (ZZ == 29) {
		/*
		if (E>575*1e-6) {BSYield = 4.5*pow(575,-0.5);}
		else {
			BSYield = 4.5*pow(E*1e6,-0.5);
			if (E<=200*1e-6) {
				BSYield = 4.5*pow(200,-0.5);
				if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}	
			}		
		}
		*/
		
		BSYieldLow1 = 0.35;
		BSYieldELow1 = 20.0*1e-6;
		BSYieldELow2 = 200.0*1e-6;
		BSYield=0.35;
		BSYieldYield = 0.6; // percentage reduction between energy min and max
		BSYieldmax = 0.35;	// max value for the minium energy 199 eV
		BSYieldEmin = 400*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 3000*1e-6; // energy max corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;
		
		if (E<=BSYieldELow1) {BSYield =BSYieldLow1;}
		if (E>BSYieldELow1 && E<=BSYieldELow2) {BSYield =aLow*E+bLow;}
		if (E>BSYieldELow2 && E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}
		
	}
	if (ZZ == 32) {

		//BSYield = 0.37;
		BSYieldLow1 = 0.35;
		BSYieldELow1 = 20.0*1e-6;
		BSYieldELow2 = 200.0*1e-6;
		BSYield=0.35;
		BSYieldYield = 0.6; // percentage reduction between energy min and max
		BSYieldmax = 0.35;	// max value for the minium energy 199 eV
		BSYieldEmin = 400*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 3000*1e-6; // energy max corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;
		
		if (E<=BSYieldELow1) {BSYield =BSYieldLow1;}
		if (E>BSYieldELow1 && E<=BSYieldELow2) {BSYield =aLow*E+bLow;}
		if (E>BSYieldELow2 && E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}
	}
	if (ZZ == 47) {
		//BSYield = 0.35;
		/*BSYield=0.3;
		BSYieldYield = 0.4; // percentage reduction between energy min and max
		BSYieldmax = 0.3;	// max value for the minium energy 199 eV
		BSYieldEmin = 501*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 3000*1e-6; // energy ax corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}*/

		BSYieldLow1 = 0.35;
		BSYieldELow1 = 20.0*1e-6;
		BSYieldELow2 = 200.0*1e-6;
		BSYield=0.35;
		BSYieldYield = 0.6; // percentage reduction between energy min and max
		BSYieldmax = 0.35;	// max value for the minium energy 199 eV
		BSYieldEmin = 400*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 3000*1e-6; // energy max corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;
		
		if (E<=BSYieldELow1) {BSYield =BSYieldLow1;}
		if (E>BSYieldELow1 && E<=BSYieldELow2) {BSYield =aLow*E+bLow;}
		if (E>BSYieldELow2 && E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}


	}
	if (ZZ == 74) {
		//BSYield = 0.4;
		//BSYield=0.3;
		BSYieldLow1 = 0.35;
		BSYieldELow1 = 20.0*1e-6;
		BSYieldELow2 = 200.0*1e-6;
		BSYield=0.35;
		BSYieldYield = 0.6; // percentage reduction between energy min and max
		BSYieldmax = 0.35;	// max value for the minium energy 199 eV
		BSYieldEmin = 400*1e-6; // energy min corresponding to the max yield 
		BSYieldEmax = 3000*1e-6; // energy max corresponding to the min yield 
		BSYieldmin = BSYieldmax*(1-BSYieldYield);
		aLow = (BSYieldmax-BSYieldLow1)/(BSYieldEmin-BSYieldELow1);
		bLow = BSYieldmax-aLow*BSYieldEmin;
		
		if (E<=BSYieldELow1) {BSYield =BSYieldLow1;}
		if (E>BSYieldELow1 && E<=BSYieldELow2) {BSYield =aLow*E+bLow;}
		if (E>BSYieldELow2 && E<=BSYieldEmin) {BSYield =BSYieldmax;}
		if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
		if (E>=BSYieldEmax){BSYield=BSYieldmin;}
		BSYield=0.35;
	}


}



if ((R-T)>0.0) {
	if (T/R<=0.9) {//Dose = Dissipated_E(E, T,compound_essai,true,Gray);
	Dose = Dissipated_E(E, T / cos(teta_inc*3.1415 / 180), compound_essai, gcm2, Gray) / cos(teta_inc*3.1415 / 180);
	
	double doseInt = 0;
	double rmax = R - 1e-8; // MeV 0.0001 normal
	double rmin = T + 1e-8; // 0.0000001
	double N = 100;
	double fact = 0.1;
	if (E<Er(compound_essai)/2.0) { fact=0.1;}
	if (E>wo||E<Emin) {fact=0.0;}

	double z = rmin;
	double dz = (rmax - rmin) / (N - 1);
	double delta = 0;
	

		for (int i = 0; i < N; i++) {
			//delta = z * exp(dz) - z;
	
			if(2*z-T<R)	doseInt += -fact*  derivehetadeX_R(E, z, R, compound_essai)*(rangeInverse(R - z, compound_essai, true)/z)* 1.6e-10 *dz;
			//doseInt += fact * (Dissipated_E(rangeInverse(R - z, compound_essai, true), T, compound_essai, gcm2, Gray)/z )* 1.6e-10 *dz;


			z = z + dz;
		}Dose += doseInt;//*/
	
	
	
	}
	else{ //Dose = Dissipated_E(E, 0.9*R,compound_essai,true,Gray) * pow((hetadeX_R(E,T, R,compound_essai)/hetadeX_R(E, 0.9*R, R,compound_essai)),4/p);
	Dose = Dissipated_E(E, 0.9*R, compound_essai, gcm2, Gray) * pow((hetadeX_R(E, T / cos(teta_inc*3.1415 / 180), R, compound_essai) / hetadeX_R(E, 0.9*R, R, compound_essai)), 4 / p) / cos(teta_inc*3.1415 / 180); }
	
}
else{
	Dose = 0.0;
}
//cout<<"**************** "<<BSYield<<endl;
return (1-BSYield)*Dose;
}


double electron_analytic_QG::Dose(double E, double t, double TETAincident, compound_target_material* compound_essai, bool gcm2, bool Gray) {


	//double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;	// no unit
	//double p = 1.1 + 1.772*exp(-0.04*compound_essai->MoyenneZ);





	double p = Get_P_LowEnergy(compound_essai->MoyenneZ, E);
	int ZZ = static_cast<int>(compound_essai->MoyenneZ);
	double wo = WeberModelLimit;				// MeV
	double Emin = hbaromegap[ZZ - 1] * 1e-6;


	double T = t;
	double Dose = 0.0;
	double ro = 0.0;
	double R = 0.0;
	R = this->range(E, compound_essai, true);		// R in g/cm²
	ro = compound_essai->Ro_comp;
	double teta_inc = 0.0;
	if (gcm2 == false) {
		T = t * ro * 1e-4;												// t in g/cm²
	}

	double BSYieldLow1 = 0.2;
	double BSYieldELow1 = 20.0 * 1e-6;
	double BSYieldELow2 = 200.0 * 1e-6;
	double BSYield = 0;
	double BSYieldYield = 0.25; // percentage reduction between energy min and max
	double BSYieldmax = 0.22;	// max value for the minium enbergy 199 eV
	double BSYieldEmin = 199 * 1e-6; // energy min corresponding to the max yield 
	double BSYieldEmax = 700 * 1e-6; // energy ax corresponding to the min yield 
	double BSYieldmin = BSYieldmax * (1 - BSYieldYield);
	double aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
	double bLow = BSYieldmax - aLow * BSYieldEmin;

	// Begin BSYield as a function of incident E at 0° incidence
	if (ZZ < 15) {
		BSYield = 0.22;
		//BSYield=0.0709*log(E*1e6)-0.1073; // 60°

		if (ZZ == 4) {
			/*
			if (E>575*1e-6) {BSYield = 1.5*pow(575,-0.5);}
			else {
				BSYield = 1.5*pow(E*1e6,-0.5);
				if (E<=200*1e-6) {
					BSYield = 1.5*pow(200,-0.5);
					if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}
				}
			}
			*/


			BSYieldLow1 = 0.2;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYield = 0.3;
			BSYieldYield = 0.25; // percentage reduction between energy min and max
			BSYieldmax = 0.3;	// max value for the minium energy 199 eV
			BSYieldEmin = 201 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 2000 * 1e-6; // energy ax corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			//if (E<=BSYieldELow) {BSYield =BSYieldLow;}
			//if (E>BSYieldELow && E<=BSYieldEmin) {BSYield =aLow*E+bLow;}
			if (E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }



		}
		if (ZZ == 6) {

			/*
			if (E>575*1e-6) {BSYield = 0.5*pow(575,-0.5);}
			else {
				BSYield = 0.5*pow(E*1e6,-0.5);
				if (E<=200*1e-6) {
					BSYield = 0.5*pow(200,-0.5);
					if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}
				}
			}
			*/

			//BSYield=0.23;
			//BSYieldYield = 0.8; // percentage reduction between energy min and max
			//BSYieldmax = 0.23;	// max value for the minium energy 199 eV
			//BSYieldEmin = 21*1e-6; // energy min corresponding to the max yield 
			//BSYieldEmax = 500*1e-6; // energy ax corresponding to the min yield 

			BSYield = 0.1;
			BSYieldYield = 0.8; // percentage reduction between energy min and max
			BSYieldmax = 0.1;	// max value for the minium energy 199 eV
			BSYieldEmin = 21 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 700 * 1e-6; // energy ax corresponding to the min yield 

			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }




		}
		if (ZZ == 13) {
			/*
			if (E>575*1e-6) {BSYield = 3*pow(575,-0.5);}
			else {
				BSYield = 3*pow(E*1e6,-0.5);
				if (E<=200*1e-6) {
					BSYield = 3*pow(200,-0.5);
					if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}
				}
			}
			*/
			BSYieldLow1 = 0.2;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYield = 0.3;
			BSYieldYield = 0.25; // percentage reduction between energy min and max
			BSYieldmax = 0.3;	// max value for the minium energy 199 eV
			BSYieldEmin = 201 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 2000 * 1e-6; // energy max corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			//if (E<=BSYieldELow) {BSYield =BSYieldLow;}
			//if (E>BSYieldELow && E<=BSYieldEmin) {BSYield =aLow*E+bLow;}
			if (E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }
		}

		if (ZZ == 14) {
			/*
			if (E>575*1e-6) {BSYield = 2.65*pow(575,-0.5);}
			else {
				BSYield = 2.65*pow(E*1e6,-0.5);
				if (E<=200*1e-6) {
					BSYield = 2.65*pow(200,-0.5);
					if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}
				}
			}
			*/
			BSYieldLow1 = 0.2;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYield = 0.3;
			BSYieldYield = 0.25; // percentage reduction between energy min and max
			BSYieldmax = 0.3;	// max value for the minium energy 199 eV
			BSYieldEmin = 201 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 2000 * 1e-6; // energy ax corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			//if (E<=BSYieldELow) {BSYield =BSYieldLow;}
			//if (E>BSYieldELow && E<=BSYieldEmin) {BSYield =aLow*E+bLow;}
			if (E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }
		}



	}
	else {// Cu and Ag Fe, Ni Ge 22 26 28 29 32 47
		if (ZZ == 22) {
			/*
			if (E>575*1e-6) {BSYield = 2.65*pow(575,-0.5);}
			else {
				BSYield = 2.65*pow(E*1e6,-0.5);
				if (E<=200*1e-6) {
					BSYield = 2.65*pow(200,-0.5);
					if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}
				}
			}
			*/
			BSYieldLow1 = 0.2;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYield = 0.3;
			BSYieldYield = 0.25; // percentage reduction between energy min and max
			BSYieldmax = 0.3;	// max value for the minium energy 199 eV
			BSYieldEmin = 201 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 2000 * 1e-6; // energy ax corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			//if (E<=BSYieldELow) {BSYield =BSYieldLow;}
			//if (E>BSYieldELow && E<=BSYieldEmin) {BSYield =aLow*E+bLow;}
			if (E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }

		}
		if (ZZ == 26) {
			/*
			if (E>575*1e-6) {BSYield = 4.5*pow(575,-0.5);}
			else {
				BSYield = 4.5*pow(E*1e6,-0.5);
				if (E<=200*1e-6) {
					BSYield = 4.5*pow(200,-0.5);
					if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}
				}
			}
			*/


			BSYieldLow1 = 0.35;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYieldELow2 = 200.0 * 1e-6;
			BSYield = 0.35;
			BSYieldYield = 0.6; // percentage reduction between energy min and max
			BSYieldmax = 0.35;	// max value for the minium energy 199 eV
			BSYieldEmin = 400 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 3000 * 1e-6; // energy max corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			if (E <= BSYieldELow1) { BSYield = BSYieldLow1; }
			if (E > BSYieldELow1 && E <= BSYieldELow2) { BSYield = aLow * E + bLow; }
			if (E > BSYieldELow2 && E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }
		}
		if (ZZ == 28) {
			/*
			if (E>575*1e-6) {BSYield = 4.5*pow(575,-0.5);}
			else {
				BSYield = 4.5*pow(E*1e6,-0.5);
				if (E<=200*1e-6) {
					BSYield = 4.5*pow(200,-0.5);
					if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}
				}
			}
			*/
			BSYieldLow1 = 0.35;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYieldELow2 = 200.0 * 1e-6;
			BSYield = 0.35;
			BSYieldYield = 0.6; // percentage reduction between energy min and max
			BSYieldmax = 0.35;	// max value for the minium energy 199 eV
			BSYieldEmin = 400 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 3000 * 1e-6; // energy max corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			if (E <= BSYieldELow1) { BSYield = BSYieldLow1; }
			if (E > BSYieldELow1 && E <= BSYieldELow2) { BSYield = aLow * E + bLow; }
			if (E > BSYieldELow2 && E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }

		}
		if (ZZ == 29) {
			/*
			if (E>575*1e-6) {BSYield = 4.5*pow(575,-0.5);}
			else {
				BSYield = 4.5*pow(E*1e6,-0.5);
				if (E<=200*1e-6) {
					BSYield = 4.5*pow(200,-0.5);
					if (E<=100*1e-6){BSYield = 0.0456*log(1e6*E)+0.002;}
				}
			}
			*/

			BSYieldLow1 = 0.35;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYieldELow2 = 200.0 * 1e-6;
			BSYield = 0.35;
			BSYieldYield = 0.6; // percentage reduction between energy min and max
			BSYieldmax = 0.35;	// max value for the minium energy 199 eV
			BSYieldEmin = 400 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 3000 * 1e-6; // energy max corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			if (E <= BSYieldELow1) { BSYield = BSYieldLow1; }
			if (E > BSYieldELow1 && E <= BSYieldELow2) { BSYield = aLow * E + bLow; }
			if (E > BSYieldELow2 && E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }

		}
		if (ZZ == 32) {

			//BSYield = 0.37;
			BSYieldLow1 = 0.35;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYieldELow2 = 200.0 * 1e-6;
			BSYield = 0.35;
			BSYieldYield = 0.6; // percentage reduction between energy min and max
			BSYieldmax = 0.35;	// max value for the minium energy 199 eV
			BSYieldEmin = 400 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 3000 * 1e-6; // energy max corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			if (E <= BSYieldELow1) { BSYield = BSYieldLow1; }
			if (E > BSYieldELow1 && E <= BSYieldELow2) { BSYield = aLow * E + bLow; }
			if (E > BSYieldELow2 && E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }
		}
		if (ZZ == 47) {
			//BSYield = 0.35;
			/*BSYield=0.3;
			BSYieldYield = 0.4; // percentage reduction between energy min and max
			BSYieldmax = 0.3;	// max value for the minium energy 199 eV
			BSYieldEmin = 501*1e-6; // energy min corresponding to the max yield
			BSYieldEmax = 3000*1e-6; // energy ax corresponding to the min yield
			BSYieldmin = BSYieldmax*(1-BSYieldYield);
			if (E>BSYieldEmin && E<BSYieldEmax) {BSYield = BSYieldmax*(1-BSYieldYield/(BSYieldEmax-BSYieldEmin)*(E-BSYieldEmin));}
			if (E>=BSYieldEmax){BSYield=BSYieldmin;}*/

			BSYieldLow1 = 0.35;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYieldELow2 = 200.0 * 1e-6;
			BSYield = 0.35;
			BSYieldYield = 0.6; // percentage reduction between energy min and max
			BSYieldmax = 0.35;	// max value for the minium energy 199 eV
			BSYieldEmin = 400 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 3000 * 1e-6; // energy max corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			if (E <= BSYieldELow1) { BSYield = BSYieldLow1; }
			if (E > BSYieldELow1 && E <= BSYieldELow2) { BSYield = aLow * E + bLow; }
			if (E > BSYieldELow2 && E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }


		}
		if (ZZ == 74) {
			//BSYield = 0.4;
			//BSYield=0.3;
			BSYieldLow1 = 0.35;
			BSYieldELow1 = 20.0 * 1e-6;
			BSYieldELow2 = 200.0 * 1e-6;
			BSYield = 0.35;
			BSYieldYield = 0.6; // percentage reduction between energy min and max
			BSYieldmax = 0.35;	// max value for the minium energy 199 eV
			BSYieldEmin = 400 * 1e-6; // energy min corresponding to the max yield 
			BSYieldEmax = 3000 * 1e-6; // energy max corresponding to the min yield 
			BSYieldmin = BSYieldmax * (1 - BSYieldYield);
			aLow = (BSYieldmax - BSYieldLow1) / (BSYieldEmin - BSYieldELow1);
			bLow = BSYieldmax - aLow * BSYieldEmin;

			if (E <= BSYieldELow1) { BSYield = BSYieldLow1; }
			if (E > BSYieldELow1 && E <= BSYieldELow2) { BSYield = aLow * E + bLow; }
			if (E > BSYieldELow2 && E <= BSYieldEmin) { BSYield = BSYieldmax; }
			if (E > BSYieldEmin && E < BSYieldEmax) { BSYield = BSYieldmax * (1 - BSYieldYield / (BSYieldEmax - BSYieldEmin) * (E - BSYieldEmin)); }
			if (E >= BSYieldEmax) { BSYield = BSYieldmin; }
			BSYield = 0.35;
		}


	}

	// end BSYield as a function of incident E at 0° incidence
	// definition of the law : BSYield(E,Q) = BSYield(E,0°) x (1+60/Z(E/E0)^-p (1-cos(Q))
	double p_BEY = 1.0;
	double A_BEY = 60 / ZZ;
	double E0_BEY = 0.010; // 1 keV
	
		if (E > E0_BEY) {
			BSYield = BSYield * (1 + A_BEY * pow(E / E0_BEY, -p_BEY) * (1 - cos(TETAincident * 3.1415 / 180)));
		}
		else {
			BSYield = BSYield * (1 + A_BEY * (1 - cos(TETAincident * 3.1415 / 180)));
		}
		if (BSYield > 1.0) { BSYield = 1.0; }
	

		if ((R - T) > 0.0) {
			if (T / R <= 0.9) {//Dose = Dissipated_E(E, T,compound_essai,true,Gray);
				Dose = Dissipated_E(E, T / cos(teta_inc * 3.1415 / 180), compound_essai, gcm2, Gray) / cos(teta_inc * 3.1415 / 180);

				double doseInt = 0;
				double rmax = R - 1e-8; // MeV 0.0001 normal
				double rmin = T + 1e-8; // 0.0000001
				double N = 100;
				double fact = 0.1;
				if (E < Er(compound_essai) / 2.0) { fact = 0.1; }
				if (E > wo || E < Emin) { fact = 0.0; }

				double z = rmin;
				double dz = (rmax - rmin) / (N - 1);
				double delta = 0;


				for (int i = 0; i < N; i++) {
					//delta = z * exp(dz) - z;

					if (2 * z - T < R)	doseInt += -fact * derivehetadeX_R(E, z, R, compound_essai) * (rangeInverse(R - z, compound_essai, true) / z) * 1.6e-10 * dz;
					//doseInt += fact * (Dissipated_E(rangeInverse(R - z, compound_essai, true), T, compound_essai, gcm2, Gray)/z )* 1.6e-10 *dz;


					z = z + dz;
				}Dose += doseInt;//*/



			}
			else { //Dose = Dissipated_E(E, 0.9*R,compound_essai,true,Gray) * pow((hetadeX_R(E,T, R,compound_essai)/hetadeX_R(E, 0.9*R, R,compound_essai)),4/p);
				Dose = Dissipated_E(E, 0.9 * R, compound_essai, gcm2, Gray) * pow((hetadeX_R(E, T / cos(teta_inc * 3.1415 / 180), R, compound_essai) / hetadeX_R(E, 0.9 * R, R, compound_essai)), 4 / p) / cos(teta_inc * 3.1415 / 180);
			}

		}
		else {
			Dose = 0.0;
		}
	//cout<<"**************** "<<BSYield<<endl;
	return (1 - BSYield) * Dose;
}



double electron_analytic_QG::Dose (double E, double t, target_material* target_essai, bool gcm2, bool Gray){


double p = 1.2 + 1.3415*exp(-0.04723*target_essai->get_Z())+0.13;	// no unit

double T = t;
double Dose=0.0;
double ro = 0.0;
double R = 0.0;

R=this->range(E, target_essai, true);		// R in g/cm²
ro = target_essai->get_Ro();	

if (gcm2 == false){
	T = t*ro*1e-4;												// t in g/cm²
}

//if ((R-T)>0.0) {
	if (T/R<=0.9) {Dose = Dissipated_E(E, T,target_essai,true,Gray);}
	else{ Dose = Dissipated_E(E, 0.9*R,target_essai,true,Gray) * pow((hetadeX_R(E, T, R,target_essai)/hetadeX_R(E, 0.9*R, R,target_essai)),4/p);}
//}
//else{
//	Dose = 0.0;
//}


return Dose;
}



double electron_analytic_QG::SEY (double E, double t, double dt, compound_target_material* compound_essai, bool gcm2, bool Gray){



int ZZ = static_cast<int>(compound_essai->MoyenneZ);
double Ro_Al = RangeLimit_Al;			// g/cm²
//double p = 1.2 + 1.3415*exp(-0.04723*compound_essai->MoyenneZ)+0.13;	// no unit
double p = 1.1 + 1.772*exp(-0.04*compound_essai->MoyenneZ);
double T = t;
double dT = dt;
double Dose=0.0;
double dDose=0.0;
double Sey=0.0;
double ro = 0.0;
double R = 0.0;
double teta_inc = 0.0; // in deg
R=this->range(E, compound_essai, true);		// R in g/cm²
//double EscapedDepth = Ro_Al*Elec_range_coeff_mult[ZZ-1]*5;		// R in g/cm²
//double EscapedDepth = Ro_Al*Elec_range_coeff_mult_QG[ZZ-1]*5;		// R in g/cm²
//double Average_E_secondaries = 0.00000439;// 19.03 = 7.43+11.6 eV	Al  8.88=4.39+5.49eV Ag   generation 7.43 eV Al 4.39 Ag but nb electron/2 car la moitié sont des plasmons qui ne passent pas la barriere de surface
double Average_E_secondaries;
/*
if (ZZ==13) {Average_E_secondaries= (3.666*log(E*1e6)-0.7189)*1e-6; }
else {
	if(ZZ==14) { Average_E_secondaries= (3.666*log(E*1e6)-0.7189)*1e-6*1.0;}
	else{Average_E_secondaries=(4.8769*log(E*1e6)-3.6914)*1e-6; }
}
*/
/*
Average_E_secondaries= (1.8*log(E*1e6)-0.8)*1e-6;
if (ZZ==14) {Average_E_secondaries = Average_E_secondaries*60/53;} //60 eV = moyenne OELF Si 53 eV = moyenne OELF AL
if (ZZ==47) {Average_E_secondaries = Average_E_secondaries*97/53;} //97 eV = moyenne OELF Ag 53 eV = moyenne OELF AL
if (ZZ==29) {Average_E_secondaries = Average_E_secondaries*110/53;} //110 eV = moyenne OELF Cu 53 eV = moyenne OELF AL
*/
double ws = WorkFunction[ZZ-1]*(1e-6); //Ag = 4.26 eV Al = 4.28 eV Si= 4.05 eV 

double I = ws;

Average_E_secondaries= hbaromegap[ZZ-1] * 1e-6;

if (ZZ==4)  {Average_E_secondaries = 18.4*1e-6;I=18.4e-6;} //hwp for avg nrj , median SE energy for I <---
if (ZZ == 6) { Average_E_secondaries = 20 * 1e-6; I = 20.0e-6; } //hwp for avg nrj , median SE energy for I <---
if (ZZ == 11) { Average_E_secondaries = 17.0*1e-6; }// }

if (ZZ==13) {Average_E_secondaries = 15*1e-6;I = 15 * 1e-6;} //hwp
if (ZZ == 14) { Average_E_secondaries = 16.7*1e-6; I = 16.7e-6; } //hwp for avg nrj, median SE energy for I <---

if (ZZ == 22) { Average_E_secondaries = 19.4 * 1e-6; I = 19.4 * 1e-6; } //hwp

if (ZZ == 26) { Average_E_secondaries = 23.6 * 1e-6; I = 23.6 * 1e-6; } //hwp
if (ZZ == 28) { Average_E_secondaries = 22*1e-6; I = 22 * 1e-6; } // 1st gen SE median ~ milieu du plateau
if (ZZ == 29) { Average_E_secondaries = 19*1e-6; I = 19e-6; } //1st gen SE median ~ milieu du plateau
if (ZZ == 32) { Average_E_secondaries = 13 * 1e-6; I = 13e-6; } //1st gen SE median ~ milieu plateau plasmon, I = milieu + Egap

if (ZZ==33) {Average_E_secondaries = 17.0*1e-6;}
if (ZZ == 47) { Average_E_secondaries = 22 * 1e-6; I = 22e-6; } //1st gen SE median ~ milieu du plateau
if (ZZ == 74) { Average_E_secondaries = 35 * 1e-6; I = 35e-6; }// ~ milieu du plateau plasmon/interband


//97 eV = moyenne OELF Ag 53 eV = moyenne OELF AL


if (E<Average_E_secondaries) {Average_E_secondaries = E;}

double K = 1;


if (ZZ == 4) {
	K = 2.5;
}
if (ZZ == 6) {
	K = 2.5;
}
if (ZZ == 13) {
	K = 1.05;
}
if (ZZ == 14) {
	K = 1.3;
}

if (ZZ == 22) {
	K = 0.85;
}
if (ZZ == 26) {

	K = 0.85;
}
if (ZZ == 28) {

	K = 0.75;
}
if (ZZ == 29) {

	K = 0.65;
}
if (ZZ == 32) {

	K = 0.65;
}
if (ZZ == 47) {
	K = 0.75;
}
if (ZZ == 74) {
	K = 1.15;
}
//K = 1;


//Average_E_secondaries = 10.0e-6;


double BSYield;

// BSYIELD fit approximatif des données de Bronstein

/*
if (ZZ<15) { // aL and Si 13,14 & Be Z = 4
	if(E*1e6<300){BSYield= 1.1*0.0368*pow(E*1e6,0.3125);} // 0°
	else{BSYield= 1.1*0.0368*pow(300,0.3125);}
	//BSYield=0.0709*log(E*1e6)-0.1073; // 60°
	if (ZZ==4) {
		BSYield=0.1;
	}
	
}
else {// Cu and Ag Fe, Ni Ge 22 26 28 29 32 47
	
	if (ZZ==26||ZZ==28||ZZ==29||ZZ==32||ZZ==47) {
	
			if(E*1e6<370){BSYield= 0.018*pow(E*1e6,0.5);}//0°
			else{BSYield= 0.018*pow(370.0,0.5);}
	}
	//BSYield=0.0514*log(E*1e6)+0.0443; // 60°

	if (ZZ==22) {
			if(E*1e6<200){BSYield= 0.018*pow(E*1e6,0.5);}//0°
			else{BSYield= 0.018*pow(200.0,0.5);}
	}

	// to be confirmed 
	if (ZZ==33) {
			if(E*1e6<370){BSYield= 0.018*pow(E*1e6,0.5);}//0°
			else{BSYield= 0.018*pow(370.0,0.5);}
	}



}
*/

// ici il faudrait pour les métaux 9/5Ef et pour le taux d'ionisation plus bas 4/5 Ef 
// pour les isolants on a 3 * Eg pour le calcul de l'énergie des secondaires et la même chose pour calculer le taux d'ionisation
// le travail de sortie est donnée dans la publie
// SURFACE AND INTERFACE ANALYSIS
// Surf. Interface Anal. 2005; 37: 895–900
// Published online inWiley InterScience (www.interscience.wiley.com). DOI: 10.1002/sia.2107
// "A new examination of secondary electron yield data"
// Yinghong Lin and David C. Joy

// une particule qui rentre dans le matériau avec une energie cinétique T acquiert une énergie cinétique W (travail de sortie) T+W
// et resort avec l'énergie cinétique T-DT+W-W or dans OSMOSEE la probabilité de transmission est déterminée indépendamment de la sortie du materiau
// donc pour une énergie cinétique équivalente de T+W. la proba de transmission est h(T). Donc pour un électron dans le matériau d'énergie cinétique Q.
// la probailité de transmission devient h(Q-W) (Al = 9.78-4.28 = 5.5 eV et Ag = 6-4.22 = 1.78 eV). Ensuite on applique une probabilité de
// transmission par la barriere de surface sur l'énergie : rangeinverse (range(Q)-depth) = ~9.78/4.28 eV Al et 6/4.22 eV Ag)
// le taux de production d'électrons est : Dose/Q ??


// ++++++++++++++++++++++++++
double EscapedDepth; 
EscapedDepth= this->range(Average_E_secondaries, compound_essai, true);
double EscapedDepthReduced;
double Average_E_secondaries_reduced = Average_E_secondaries-ws;
if (Average_E_secondaries-ws>0) {
	EscapedDepthReduced= this->range(Average_E_secondaries-ws, compound_essai, true);		// R in g/cm²
}

else
{
	EscapedDepth=0.0;
}




ro = compound_essai->Ro_comp;


if (gcm2 == false){
	T = t*ro*1e-4;												// t in g/cm²
	dT = dt*ro*1e-4;	
}
/*
if ((R-T)>0.0) {
	if (T/R<=0.9) {Dose = Dissipated_E(E, T/cos(teta_inc*3.1415/180),compound_essai,gcm2,Gray)/cos(teta_inc*3.1415/180);}
	else{ Dose = Dissipated_E(E, 0.9*R,compound_essai,gcm2,Gray) * pow((hetadeX_R(E, T/cos(teta_inc*3.1415/180), R,compound_essai)/hetadeX_R(E, 0.9*R, R,compound_essai)),4/p)/cos(teta_inc*3.1415/180);}
}
else{
	Dose = 0.0;
}
*/
dDose = this->Dose(E, T / cos(teta_inc* 3.1415 / 180), compound_essai, gcm2, Gray) / cos(teta_inc * 3.1415 / 180);

//Sey = dT*Dose*EscapeProbability(Average_E_secondaries, T,EscapedDepth,compound_essai)/Average_E_secondaries/4;// /4 =2pi(1-cos(60))/4pi  //  for Al
//Sey = dT*Dose*hetadeX_R(Average_E_secondaries,T,EscapedDepth/4,compound_essai)/(4.39e-6)/2;//   Al : 7.43e-6  // for Ag:(4.39e-6)/2 for Al: 7.4310-06
//													here divided by 4

if (Average_E_secondaries-ws>0) {
	//Sey = 0.5*0.8*exp(-Average_E_secondaries/ws/2)*dT*Dose*hetadeX_R(Average_E_secondaries_reduced,T,EscapedDepth,compound_essai)/ws;
	//Sey = 0.5*(1-BSYield)*dT*Dose*hetadeX_R(Average_E_secondaries,T,EscapedDepth,compound_essai)/ws/10;
	//Sey = 0.5/8.0*(1-BSYield)*dT*Dose*hetadeX_R(Average_E_secondaries,T,EscapedDepth,compound_essai)/ws*(0.5*(1-cos(2*asin(pow((Average_E_secondaries-ws)/Average_E_secondaries,0.5)))));
	//Sey = 0.5/8.0*(1-BSYield)*dT*Dose*hetadeX_R(Average_E_secondaries,T,EscapedDepthReduced,compound_essai)/ws*(0.5*(1-cos(2*asin(pow((Average_E_secondaries-ws)/Average_E_secondaries,0.5)))));
	//Sey = 0.5*0.8*dT*Dose*hetadeX_R(Average_E_secondaries_reduced,T,EscapedDepthReduced,compound_essai)/ws/10;
	Sey = K*0.5*dT*dDose*hetadeX_R(Average_E_secondaries,T,EscapedDepth,compound_essai)/ I *(0.5*(1-cos(2*asin(pow((Average_E_secondaries-ws)/Average_E_secondaries,0.5)))));
}

else
{
	Sey=0.0;
}
/*
if ((compound_essai->get_MoyenneZ()==13||compound_essai->get_MoyenneZ()==14)){
	if (E>=300e-6&&E<=303e-6){
	           //cout<<compound_essai->get_MoyenneZ()<<", E="<<E<<", depth="<<t<<", dose="<<Dose<<" dose funct ="<<this->Dose(E, t/cos(teta_inc*3.1415/180),compound_essai,gcm2,Gray)<<endl;
				cout<<compound_essai->get_MoyenneZ()<<", E="<<E<<", depth="<<t<<", dose="<<Dose<<", ws="<<ws<<", 1-BSYield ="<<1-BSYield<<", heta="<<hetadeX_R(Average_E_secondaries,T,EscapedDepth,compound_essai)<<", p="<<(0.5*(1-cos(2*asin(pow((Average_E_secondaries-ws)/Average_E_secondaries,0.5)))))<<endl;

	}
}
*/
return Sey;
}





double electron_analytic_QG::EscapeProbability(double E, double t, double EscapeDepth, compound_target_material* compound_essai, bool gcm2, bool Gray){
double Proba = 0.0;
if (t<=EscapeDepth){Proba = 1.0;}
return Proba;
}



// Bremsstrahlung
// Radiation Physics and Chemistry 75 (2006) 1201–1219
// Monte Carlo simulation of bremsstrahlung emission by electrons
// F. Salvat,, J.M. Fernandez-Varea, J. Sempau, X. Llovet
//														  E  incident Energy MeV, W Photon energy in MeV
double electron_analytic_QG::Bremsstrahlung_BetheHeitler_DCS(double T, double W, int Z){
physical_constant PhysCte;
kinetic electron (T, 1, 0, "electron");	// T in MeV, Z = 1, A = 0 for electron, name "electron"
double epsilon = W/electron.E; // MeV/MeV no unit E = T+mec²
double R = 100.0*PhysCte.ab/pow(Z,1.0/3.0);// ab in m R in cm
double b = R*PhysCte.me/PhysCte.hbarc/2/electron.gamma*epsilon/(1-epsilon);					// (cm) . MeV / MeV / cm = no unit
double phi1 = 4*log(R*PhysCte.me/PhysCte.hbarc)+2   -2*log(1+b*b)-4*b*atan(1/b);
double phi2 = 4*log(R*PhysCte.me/PhysCte.hbarc)+7/3 -2*log(1+b*b)-6*b*atan(1/b)-b*b*(4-4*b*atan(1/b)-3*log(1+1/b/b));
double BetheHeitler_DCS = PhysCte.re*PhysCte.re*PhysCte.Fst*Z*Z/W*(epsilon*epsilon*phi1+4.0/3.0*(1-epsilon)*phi2); // cm²/MeV
//cout<<"E="<<electron.E<<"T = "<<T<<", beta="<<electron.beta<<", W="<<W<<", epsilon="<<epsilon<<", R="<<R<<", b="<<b<<", phi1="<<phi1<<", phi2="<<phi2<<endl;

return BetheHeitler_DCS;//cm²/MeV

}

double electron_analytic_QG::Compton_TdeTeta(double teta, double Eo){
physical_constant PhysCte;
double alpha = Eo / PhysCte.me; // no unit
return Eo - Eo / (1 + alpha * (1 - cos(teta)));
}
double electron_analytic_QG::Compton_dTsurTeta(double teta, double Eo){
physical_constant PhysCte;
double alpha = Eo / PhysCte.me; // no unit
return alpha*Eo*sin(teta) / pow((1 + alpha * (1 - cos(teta))),2);
}

double electron_analytic_QG::Compton_dsigma_dteta(double teta, double Eo){
physical_constant PhysCte;
double ro2 = 7.940775E-26; // cm²
double alpha = Eo / PhysCte.me; // no unit
double epsilon = 1.0 / (1 + alpha * (1 - cos(teta)));
return 2 * PhysCte.pi * sin(teta) * ro2 / 2 * pow(epsilon, 2) * (epsilon + 1 / epsilon - sin(teta) * sin(teta));
}

// attention not valid formula
double electron_analytic_QG::Compton_sigma(double Eo){
physical_constant PhysCte;
double ro2 = 7.940775E-26; // cm²
double alpha = Eo / PhysCte.me; // no unit
return 2 * PhysCte.pi * ro2 *((1+alpha)/pow(alpha, 3)*(2*alpha*(1+alpha)/(1+2*alpha)) +log((1+2*alpha)/2/alpha)  -(1+3*alpha)/pow(1+2*alpha,2)  );
}

double electron_analytic_QG::Compton_dsigma_dE(double teta, double Eo){
return Compton_dsigma_dteta(teta,Eo)/Compton_dTsurTeta(teta,Eo);
}



double* electron_analytic_QG::transmited_flux(double dF_dE, double E, double dE, target_material* target_essai, double t_shield, bool gcm2){

double * Flux_Dw;
Flux_Dw = new double [3];


double ro = target_essai->get_Ro();
double Flux_trans = 0.0;
double T =t_shield;																		// T defined by  g/cm² 
double R = this->range(E, target_essai, gcm2);							// R defined by  g/cm² 
double RdR = this->range(E+dE, target_essai, gcm2);						// RdR defined by  g/cm² 
double w = 0.0;					// R defined by g/cm² w in MeV
double wdw = 0.0;				// R defined by g/cm² wdw in MeV
double dw = 0.0;

if (RdR-T<=0){ Flux_trans = 0.0;}
else{
	
	w = this->rangeInverse(R-T,target_essai, gcm2);					// R defined by g/cm² w in MeV
	wdw = this->rangeInverse(RdR-T,target_essai, gcm2);				// R defined by g/cm² wdw in MeV
	dw = wdw - w;
	Flux_trans = dF_dE * dE/dw * hetadeX_w(t_shield,E,target_essai, gcm2);

// Approximation valids if using csda stopping power instead of dR/dE with R(E) = projected range using this approximation, the deposited 
// energie is overestimated and thus dFt = dFi * G(E,t) * dt/dw is too large 
/*
 Flux_trans = dF_dE * dE * ( hetadeX_w_target_material(t_shield,E,target_essai, gcm2) 
       - w*derivehetadeX_w_target_material(t_shield,E,target_essai, gcm2)*D_range_target_material_DE(w,target_essai,gcm2));
*/
//Flux_trans = dF_dE *dE* Dissipated_E_target_material (E, t_shield, target_essai, gcm2, false)*D_range_target_material_DE(w,target_essai,gcm2);

}

Flux_Dw[0] = Flux_trans;
Flux_Dw[1] = w;
Flux_Dw[2] = dw;

return Flux_Dw;
}
double* electron_analytic_QG::transmited_flux(double dF_dE, double E, double dE, compound_target_material* compound, double t_shield, bool gcm2){

double * Flux_Dw;
Flux_Dw = new double [3];


double ro = compound->Ro_comp;
double Flux_trans = 0.0;
double T =t_shield;																		// T defined by  g/cm² 
double R = this->range(E, compound, gcm2);							// R defined by  g/cm² 
double RdR = this->range(E+dE, compound, gcm2);						// RdR defined by  g/cm² 
double w = 0.0;					// R defined by g/cm² w in MeV
double wdw = 0.0;				// R defined by g/cm² wdw in MeV
double dw = 0.0;

if (RdR-T<=0){ Flux_trans = 0.0;}
else{
	
	w = this->rangeInverse(R-T,compound, gcm2);					// R defined by g/cm² w in MeV
	wdw = this->rangeInverse(RdR-T,compound, gcm2);				// R defined by g/cm² wdw in MeV
	dw = wdw - w;
	Flux_trans = dF_dE * dE/dw * hetadeX_w(t_shield,E,compound, gcm2);

// Approximation valids if using csda stopping power instead of dR/dE with R(E) = projected range using this approximation, the deposited 
// energie is overestimated and thus dFt = dFi * G(E,t) * dt/dw is too large 
/*
 Flux_trans = dF_dE * dE * ( hetadeX_w_target_material(t_shield,E,compound, gcm2) 
       - w*derivehetadeX_w_target_material(t_shield,E,compound, gcm2)*D_range_target_material_DE(w,compound,gcm2));
*/
//Flux_trans = dF_dE *dE* Dissipated_E_target_material (E, t_shield, compound, gcm2, false)*D_range_target_material_DE(w,compound,gcm2);

}

Flux_Dw[0] = Flux_trans;
Flux_Dw[1] = w;
Flux_Dw[2] = dw;

return Flux_Dw;
}
//Travail mcursule 6 mars 2014
//------------------------------------------------------------------------------------------------
//		The following functions are useful to calculate energy differential cross section of 
//	interaction between electron (object kinetic) and a target material (object target_material)
//------------------------------------------------------------------------------------------------
double electron_analytic_QG::deltaQmax(target_material target_essai, kinetic incident_particle){
	double matome = target_essai.get_matome();		//target mass		(MeV)
	double minc = incident_particle.get_M();		//incident mass		(MeV)
	double gamma = incident_particle.gamma;			//gamma of incident	(SU)
	
	double	dQmax = 2.0*matome*(gamma*gamma-1)*(minc*minc)/((minc*minc)+(matome*matome)+2*gamma*minc*matome);		//(MeV)
		
	return dQmax;
}

double electron_analytic_QG::deltaQdeTHETAcm(double thetacm, target_material target_essai, kinetic incident_particle){
	double dQmax = deltaQmax(target_essai, incident_particle);
	return	dQmax*sin(thetacm/2.0)*sin(thetacm/2.0);		//(MeV)
}

double electron_analytic_QG::dQsurdTHETA(double thetacm, target_material target_essai, kinetic incident_particle){
	double dQmax = deltaQmax(target_essai, incident_particle);
	return	dQmax*sin(thetacm/2.0)*cos(thetacm/2.0);		//(MeV)
}

double electron_analytic_QG::dSIGMAsurdTHETA(double thetacm, target_material target_essai, kinetic incident_particle){
	
	physical_constant Phy;
	double pi = Phy.pi;									//pi					(rad)
	double ee = Phy.ee;									//e²/4piE0				(MeV.cm)

	double matome = target_essai.get_matome();			//target mass			(MeV)
	double minc = incident_particle.get_M();			//incident mass			(MeV)
	double effective_mass = minc*matome/(minc+matome);	//effective mass		(MeV)
	double Zcib = target_essai.get_Z();					//atomic number			(SU)
	double gamma = incident_particle.gamma;				//gamma of incident e-	(SU)
	double beta = incident_particle.get_beta();			//beta of incident e-	(SU)

	double alpha = Zcib*ee/(2*gamma*effective_mass*beta*beta);					//(cm)

	double McKinley = 1 - pow(beta,2)*pow(sin(thetacm/2.0),2)+ pi*Zcib/137.04*beta*sin(thetacm/2)*( 1- sin(thetacm/2) );
	double rutherford = alpha*alpha / pow(sin(thetacm/2.0),4)*McKinley*2*pi*sin(thetacm);			//(cm^2)

	return rutherford;
}

double electron_analytic_QG::dSIGMAsurdQ(double dQ, target_material target_essai, kinetic incident_particle){

	double dQmax = deltaQmax(target_essai, incident_particle);		//(MeV)
	double thetacm = 2*asin(sqrt(dQ/dQmax));						//(rad)

	//cout << "thetacm = " << thetacm << ", deltaQmax = " << deltaQdeTHETAcm(thetacm, target_essai, incident_particle) << endl;

	double dQdTHETA = dQsurdTHETA(thetacm, target_essai, incident_particle);			//(MeV)
	double dSIGMAdTHETA = dSIGMAsurdTHETA(thetacm, target_essai, incident_particle);	//(cm^2)

	double dSIGMAdQ = 0.0;		//(cm^2/MeV)

	try{
		if(dQdTHETA == 0.0)
			throw string("ERREUR : Division par zéro !");
		else 
			dSIGMAdQ = dSIGMAdTHETA/dQdTHETA;
	}
	catch(string const& chaine){
       cerr << chaine << endl;
	}

	//We convert the energy differential cross section from cm^2/Mev into mBarn/MeV because we will call these fonction in the code Daan which needs a cross section in mBarn/MeV.
	return dSIGMAdQ*1.0e27;	
}

double electron_analytic_QG::Qmax(double dQ, target_material target_essai, kinetic incident_particle){
	double matome = target_essai.get_matome();
	double minc = incident_particle.get_M();

	double Q = (dQ*matome-2*matome*minc+sqrt(matome*(matome*dQ*dQ + 4*matome*minc*minc + 2*dQ*minc*minc + 2*matome*matome*dQ)))/(2*matome);

	return Q;
}
