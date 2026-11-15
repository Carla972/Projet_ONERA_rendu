/****************************************************************
* BASIC_FUNCTION_DLL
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
* Creation:      8/12/2009
* Last Modified: 8/12/2009
*
*****************************************************************/

//---------------------------------------------------------------------------
//                       DLL C++ BASIC_FUNCTION_ONELIB
//---------------------------------------------------------------------------

#define		_MODULE_8660E44A_48F8_4702_85D4_B5D34A79CFDF_
#include "BASIC_FUNCTION_dll.h"
#include "BASIC_FUNCTION.h"

//---------------------------------------------------------------------------
//									FUNCTIONS
//---------------------------------------------------------------------------

//----------------------------------------------------
// step functions in double and surdefined for int
//----------------------------------------------------
double step_function(double x, double xmin) {
    if (x >= xmin) {return 1.0;}           
	else { return 0.0;}
}

double step_function(int x, int xmin) {
    if (x >= xmin) {return 1.0;}            
	else { return 0.0;}
}

//----------------------------------------------------  
// Dirac functions in double and surdefined for int
//----------------------------------------------------
double Kronecker(double x, double xmin) {
    if (x == xmin) {return 1.0;}
	else {return 0.0;}
}

double Kronecker(int x, int xmin) {
    if (x == xmin) {return 1.0;}            
	else {return 0.0;}
}

//----------------------------------------------------   
// Number of arrangement of p in n
// Ap,n = n!/(n-p)!
//----------------------------------------------------
int Arrangement (int p, int n){
	int A = 1;
	int i;
	int nfact = 1;
	int pfact = 1;
	int n_pfact = 1;

	for (i=1; i<=n; i++) {nfact = nfact*i;}
	//for (i=1; i<=p; i++) {pfact = pfact*i;}
	if (p<n) {for (i=1; i<=(n-p); i++) {n_pfact = n_pfact*i;}}
	if (p<=n) {	A = nfact/n_pfact;}
	else{A = 0;}
	return A;
}

//----------------------------------------------------       
// Number of combination of p in n
// Cp,n = n!/(p!(n-p)!)
//----------------------------------------------------
int Combination (int p, int n){
	int C = 1;
	int i;
	int nfact = 1;
	int pfact = 1;
	int n_pfact = 1;

	for (i=1; i<=n; i++) {nfact = nfact*i;}
	for (i=1; i<=p; i++) {pfact = pfact*i;}
	if (p<n) {for (i=1; i<=(n-p); i++) {n_pfact = n_pfact*i;}}
	if (p<=n) {C = nfact/n_pfact/pfact;}
	else{ C = 0;}
	return C;
}
// ----------------------------------------------------     
// Number of possible couple among n particles 
// 2.Cp,n + n = n!/(n-2)!+n = n²
//
//  a,b,c,d -> aa ab ac ad
//			   ba bb bc bd
//             ca cb cc cd
//             da db dc dd
//                        -> 16 = 4² elements
// ----------------------------------------------------
int Nb_possible_couple (int n){
	return n*n;
}
//-------------------------------------------------------------         
// Random function that return a number between 0 and Max value
//-------------------------------------------------------------      
double Random (double Max){
	return (rand () * 1.0) / RAND_MAX * Max ;  
}
double Random (int Max){
	return (rand () % Max) +1;  
}
//-------------------------------------------------------------        
// Random function that return a double number between a and b 
//-------------------------------------------------------------   
double Random_a_b (double a, double b){
	//Ne surtout pas initialiser avec "srand(time(NULL));" Sinon, à chaque appel de la fonction, 
	//Sinon le compilateur va replacer le curseur au même endroit de la chaine de nombre générée
	//Et on va toujours générer le même nombre...
	if(a>=b){cout<<"ERROR : a must be < b !"<<endl;}
	else{return ((rand()*1.0)/(double)RAND_MAX)*(b-a)+a;}
}
//----------------------------------------------------        
//						Factorielle
//----------------------------------------------------  
double fact(int n){
     double f = 1;
     while (n > 1) f *= n--;
     return f;
}
// ----------------------------------------------------  
// Poisson Law 
// EXP(-nu)*(nu^n)/(FACT(n))
// Sum of probability = 1
// ----------------------------------------------------  
double PoissonProba (double nu, int n){
	double f;
	f = fact(n);
	double P;
	P = exp(-nu) * pow(nu,n)  /f;
	return P;
}

// ----------------------------------------------------  
// Simulation suivant une loi de probabilité de Poisson
// ----------------------------------------------------  
int Gpoisson(double nu){
	int a = -1 ;
    double s = -1 ;
    double v = 0 ;
    double q = exp(-nu) ;						//-- nu est la moyenne de la loi de Poisson
    double u = (rand () * 1.0) / RAND_MAX ;		//-- tirage d'un nombre compris entre 0 et 1 suivant la loi uniforme
	while ((s < u)&&(a<int (100*nu))) {
        a = a + 1 ;
        v = v + pow(nu, a)/fact(a) ;			//-- nu^a signifie m à la puissance a et fact(a) est la factorielle de a 
        s = v*q ;
		//if (u = 1) {cout<<"a="<<a<<", u="<<u<<", s="<<s<<", nu="<<nu<<", exp(-nu)="<<q<<", v="<<v<<endl;system("pause -1");}
	}
    return a ;
}
int GpoissonRandom(double nu){
	int a = -1 ;
    double s = -1 ;
    double v = 0 ;
    double q = exp(-nu) ;						//-- nu est la moyenne de la loi de Poisson
/*   
	//Test de Reseed()
	ofstream fichier ("reseed.map", ios::out |ios::trunc);
	if (fichier){
		int i,j;
		RandomLib::Random rTest;
		for(i=0;i<10;i++){
			rTest.Reseed();
			fichier << "i = " << i << endl;
			//cout << "i = " << i << endl;
			for(j=0;j<50;j++){
				fichier << rTest.FixedN<long double>() << endl;
			}
			fichier << " " << endl;
		}
		fichier.close();
	}
	else{cout << "Impossible d'ouvrir le fichier" << endl;}
*/
	//RandomLib::Random r; // Create r
	//r.Reseed(); // and give it a unique seed
	//double u = r.FixedN<long double>(); //-- tirage d'un nombre compris entre 0 et 1 suivant la loi uniforme
	double u = Random(1.0);

	while ((s < u)&&(a<int (100*nu))) {
        a = a + 1 ;
        v = v + pow(nu, a)/fact(a) ;			//-- nu^a signifie m à la puissance a et fact(a) est la factorielle de a 
        s = v*q ;
		//if (u = 1) {cout<<"a="<<a<<", u="<<u<<", s="<<s<<", nu="<<nu<<", exp(-nu)="<<q<<", v="<<v<<endl;system("pause -1");}
	}
    return a ;
}

//---------------------------------------------------------------------------------------------------------------------------------------------------
// Nouvelle loi de Poisson, differentes fonctions utiles 23/05/2014
//---------------------------------------------------------------------------------------------------------------------------------------------------
double Rndm(){
	//  Machine independent random number generator.
	//  Based on the BSD Unix (Rand) Linear congrential generator.
	//  Produces uniformly-distributed floating points between 0 and 1.
	//  Identical sequence on all machines of >= 32 bits.
	//  Periodicity = 2**31, generates a number in (0,1).
	//  Note that this is a generator which is known to have defects
	//  (the lower random bits are correlated) and therefore should NOT be
	//  used in any statistical study).

	int	fSeed;

#ifdef OLD_TRANDOM_IMPL
	const double kCONS = 4.6566128730774E-10;
	const int kMASK24  = 2147483392;

	fSeed *= 69069;
	UInt_t jy = (fSeed&kMASK24); // Set lower 8 bits to zero to assure exact float
	if (jy) return kCONS*jy;
	return Rndm();
#endif

	// kCONS = 1./2147483648 = 1./(RAND_MAX+1) and RAND_MAX= 0x7fffffffUL
	const double kCONS = 4.6566128730774E-10; // (1/pow(2,31)
	fSeed = (1103515245 * fSeed + 12345) & 0x7fffffffUL;

	if (fSeed) return  kCONS*fSeed;
	return Rndm();
}
double Polynomialeval(double x, double* a, unsigned int N){
	// calculates a value of a polynomial of the form:
	//a[0]x^N+a[1]x^(N-1) + ... + a[N]
	if (N==0){return a[0];}
	else{
		double pom = a[0];
		for (unsigned int i=1; i <= N; i++) {pom = pom *x + a[i];}
		return pom;
	}
}

double Polynomial1eval(double x, double* a, unsigned int N){
	//calculates a value of a polynomial of the form:
	//x^N+a[0]x^(N-1) + ... + a[N-1]
	if (N==0) {return a[0];}
	else{
		double pom = x + a[0];
		for (unsigned int i=1; i < N; i++){pom = pom *x + a[i];}
		return pom;
	}
}

//A[]: Stirling's formula expansion of log gamma 
static double A[] = {
	8.11614167470508450300E-4,
	-5.95061904284301438324E-4,
	7.93650340457716943945E-4,
	-2.77777777730099687205E-3,
	8.33333333333331927722E-2
};

//B[], C[]: log gamma function between 2 and 3
static double B[] = {
	-1.37825152569120859100E3,
	-3.88016315134637840924E4,
	-3.31612992738871184744E5,
	-1.16237097492762307383E6,
	-1.72173700820839662146E6,
	-8.53555664245765465627E5
};	   
static double C[] = {
	-3.51815701436523470549E2,
	-1.70642106651881159223E4,
	-2.20528590553854454839E5,
	-1.13933444367982507207E6,
	-2.53252307177582951285E6,
	-2.01889141433532773231E6
};

double LnGamma(double x){
	//Logarithm of gamma function 
	physical_constant phys;
	phys.pi;
	double p, q, u, w, z;
	double kMAXLGM = 2.556348e305;
	int i;
	int sgngam = 1;
	double LS2PI = 0.91893853320467274178;
	
	if(x >= std::numeric_limits<double>::infinity()){return(std::numeric_limits<double>::infinity());}

	if(x < -34.0){
		q = -x;
		w = LnGamma(q); 
		p = floor(q);

		if(p == q){return (std::numeric_limits<double>::infinity());}

		i = (int) p;

		if((i & 1) == 0){sgngam = -1;}
		else{sgngam = 1;}

		z = q - p;

		if(z > 0.5){
			p += 1.0;
			z = p - q;
		}
		z = q * sin(phys.pi * z);
		if(z == 0){return (std::numeric_limits<double>::infinity());}
		z = log(phys.pi) - log(z) - w;
		return(z);
	}

	if(x < 13.0){
		z = 1.0;
		p = 0.0;
		u = x;
		while(u >= 3.0){
			p -= 1.0;
			u = x + p;
			z *= u;
		}
		while(u < 2.0){
			if(u == 0){return (std::numeric_limits<double>::infinity());}
			z /= u;
			p += 1.0;
			u = x + p;
		}
		if(z < 0.0){
			sgngam = -1;
			z = -z;
		}
		else{sgngam = 1;}
		if( u == 2.0 ){return log(z);}
		p -= 2.0;
		x = x + p;
		p = x * Polynomialeval(x, B, 5 ) / Polynomial1eval( x, C, 6);
		return( log(z) + p );
	}

	if(x > kMAXLGM){return( sgngam * std::numeric_limits<double>::infinity() );}

	q = ( x - 0.5 ) * log(x) - x + LS2PI;
	if(x > 1.0e8){return( q );}

	p = 1.0/(x*x);
	if(x >= 1000.0){q += ((   7.9365079365079365079365e-4 * p - 2.7777777777777777777778e-3) *p + 0.0833333333333333333333) / x;}
	else{q += Polynomialeval( p, A, 4 ) / x;}
	return( q );
}
double Gaus(double mean, double sigma){
	// Samples a random number from the standard Normal (Gaussian) Distribution with the given mean and sigma.                                         
	// Uses the Acceptance-complement ratio from W. Hoermann and G. Derflinger 
	// This is one of the fastest existing method for generating normal random variables. 
	// It is a factor 2/3 faster than the polar (Box-Muller) method used in the previous 
	// version of TRandom::Gaus. The speed is comparable to the Ziggurat method (from Marsaglia)
	// implemented for example in GSL and available in the MathMore library. 
	//                                                                           
	// REFERENCE:  - W. Hoermann and G. Derflinger (1990):                       
	//              The ACR Method for generating normal random variables,       
	//              OR Spektrum 12 (1990), 181-185.                             
	//                                                                           
	// Implementation taken from UNURAN (c) 2000  W. Hoermann & J. Leydold, Institut f. Statistik, WU Wien 

	const double kC1 = 1.448242853;
	const double kC2 = 3.307147487;
	const double kC3 = 1.46754004;
	const double kD1 = 1.036467755;
	const double kD2 = 5.295844968;
	const double kD3 = 3.631288474;
	const double kHm = 0.483941449;
	const double kZm = 0.107981933;
	const double kHp = 4.132731354;
	const double kZp = 18.52161694;
	const double kPhln = 0.4515827053;
	const double kHm1 = 0.516058551;
	const double kHp1 = 3.132731354;
	const double kHzm = 0.375959516;
	const double kHzmp = 0.591923442;
	const double kAs = 0.8853395638;
	const double kBs = 0.2452635696;
	const double kCs = 0.2770276848;
	const double kB  = 0.5029324303;
	const double kX0 = 0.4571828819;
	const double kYm = 0.187308492 ;
	const double kS  = 0.7270572718 ;
	const double kT  = 0.03895759111;

	double result,rn,x,y,z;
	//RandomLib::Random r1, r2, r3, r4; // Create r
	double a;

	do{
		y = Random(1.0);
		//y = Rndm();
		//r1.Reseed();
		//y = r1.FixedN<long double>();

		if (y>kHm1){
			result = kHp*y-kHp1; 
			break; 
		}
		else if (y<kZm){  
			rn = kZp*y-1;
			result = (rn>0) ? (1+rn) : (-1+rn);
			break;
		} 
		else if (y<kHm){  
			rn = Random(1.0);
			//rn = Rndm();
			//r2.Reseed();
			//rn = r2.FixedN<long double>();

			rn = rn-1+rn;
			z = (rn>0) ? 2-rn : -2-rn;
			if ((kC1-y)*(kC3+abs(z))<kC2){
				result = z; 
				break; 
			}
			else{  
				x = rn*rn;
				if ((y+kD1)*(kD3+x)<kD2){
					result = rn; 
					break;
				}
				else if (kHzmp-y<exp(-(z*z+kPhln)/2)){
					result = z; 
					break; 
				}
				else if (y+kHzm<exp(-(x+kPhln)/2)){
					result = rn; 
					break; 
				}
			}
		}

		while (1){
			x = Random(1.0);
			//x = Rndm();
			//r3.Reseed();
			//x = r3.FixedN<long double>();
			
			a = Random(1.0);
			//r4.Reseed();
			//a = r4.FixedN<long double>();

			//y = kYm * Rndm();
			y = kYm * a;

			z = kX0 - kS*x - y;
			if (z>0){rn = 2+y/x;}
			else{
				x = 1-x;
				y = kYm-y;
				rn = -(2+y/x);
			}
			if ((y-kAs+x)*(kCs+x)+kBs<0){
				result = rn; 
				break; 
			}
			else if (y<x+kT){
				if (rn*rn<4*(kB-log(x))){
					result = rn;
					break; 
				}
			}
		}
   } while(0);
   
   return mean + sigma * result;
}
int Poisson(double mean){
	// Generates a random integer N according to a Poisson law.
	// For lower value (mean < 25) use the rejection method based on the exponential.
	// For higher values use a rejection method comparing with a Lorentzian distribution, as suggested by several authors.
	// This routine since is returning 32 bits integer will not work for values larger than 2*10**9.
	// One should then use the PoissonD for such large values.

	int n;
	physical_constant phys;
	phys.pi;
	//RandomLib::Random r1, r2, r3;
	double a, b;

	if (mean <= 0) {return 0;}
	if (mean < 25) {
		double expMean = exp(-mean);
		double pir = 1;
		n = -1;
		while(1){
			n++;
			double y = Random(1.0);
			//pir *= Rndm();
			//r1.Reseed();
			//double y = r1.FixedN<long double>();
			pir *= y;

			if (pir <= expMean) {break;}
		}
		return n;
	}
	// for large value we use inversion method
	else if (mean < 1E9) {
		double em, t, y, sq, alxm, g;
		sq = sqrt(2.0*mean);
		alxm = log(mean);
		g = mean*alxm - LnGamma(mean + 1.0);
		do{
			do{
				//y = tan(phys.pi*Rndm());
				a = Random(1.0);
				//r2.Reseed();
				//a = r2.FixedN<long double>();
				y = tan(phys.pi*a);

				em = sq*y + mean;
			}while(em < 0.0);
			em = floor(em);
			t = 0.9*(1.0 + y*y)* exp(em*alxm - LnGamma(em + 1.0) - g);

			b = Random(1.0);
			//r3.Reseed();
			//b = r3.FixedN<long double>();
		//} while( Rndm() > t );
		} while( b > t );
		return static_cast<int> (em);
	}
	else {
		// use Gaussian approximation vor very large values
		n = (int)(Gaus(0,1)*sqrt(mean) + mean +0.5);
		return n;
	}
}
double PoissonD(double mean){
   // Generates a random number according to a Poisson law.
   // Prob(N) = exp(-mean)*mean^N/Factorial(N)
   // This function is a variant of Poisson returning a double instead of an integer.

	int n;
	physical_constant phys;
	phys.pi;
	//RandomLib::Random r1, r2, r3;
	double a, b, c;

	if (mean <= 0) {return 0;}
	if (mean < 25) {
		double expMean = exp(-mean);
		double pir = 1;
		n = -1;
		while(1) {
			n++;
			//pir *= Rndm();
			a = Random(1.0);
			//r1.Reseed();
			//a = r1.FixedN<long double>();
			pir *= a;

			if (pir <= expMean) {break;}
		}
		return static_cast<double>(n);
	}
	// for large value we use inversion method
	else if (mean < 1E9) {
		double em, t, y, sq, alxm, g;

		sq = sqrt(2.0*mean);
		alxm = log(mean);
		g = mean*alxm - LnGamma(mean + 1.0);
		do{
			do{
				b = Random(1.0);
				//r2.Reseed();
				//b = r2.FixedN<long double>();
				y = tan(phys.pi*b);
				em = sq*y + mean;
			} while(em < 0.0);
			em = floor(em);
			t = 0.9*(1.0 + y*y)* exp(em*alxm - LnGamma(em + 1.0) - g);
			c = Random(1.0);
			//r3.Reseed();
			//c = r3.FixedN<long double>();
		//}while(Rndm() > t);
		}while(c > t);

		return em;

	} 
	else{
		// use Gaussian approximation vor very large values
		return Gaus(0,1)*sqrt(mean) + mean + 0.5;
	}
}

/*
//double lgamma(double z) {   
//	#ifdef USE_CEPHES
//		return ROOT::Math::Cephes::lgam(z);
//	#else
//		return ::lgamma(z);
//	#endif
//}
*/

//---------------------------------------------------------------------------------------------------------------------------------------------------

// --------------------------------------------------------------------------------------
// Simulation suivant une loi de probabilité Normale de moyenne mu et de variance sigma
// --------------------------------------------------------------------------------------
double Normal_Distribution(double mu, double sigma){
	//This function returns a pseudo-random numbers from a normal distribution with
	//mean equal at mu and standard deviation equal at sigma > 0
	if(sigma<=0.0){
		cout<<"Error : sigma must be > 0 !"<<endl;
		exit(EXIT_FAILURE);
	}
	return (mu+sigma*RANDN);
}
// -------------------------------------------------------------------------------------------------------------------------------          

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

double interpol(double x, double* tabx, double* taby, int N, bool x_log_scale, bool y_log_scale, bool Extra_low_limit_null, bool Extra_high_limit_null ){
	double xmin;			// Premiere valeur x du tableau
	double xmax;			// Derniere valeur x du tableau
	double ymin;			// Premiere valeur y du tableau <-> xmin
	double ymax;			// Derniere valeur y du tableau <-> xmin

	int	   imin;			// Valeur inferieure de l'encadrement
	int	   imax;			// Valeur supérieure de l'encadrement
	int icurrent;			// vValeur courante
	double y ;				// valeur extrapolée
	double x1, y1, x2, y2;	// interpolation limits
	double a, b;			// affine function interpolation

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
				if (x < tabx[icurrent]) {imax=icurrent;}// if 0
				else {imin=icurrent;}// end if - 0	
			}
			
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
			      	a = (log(y2)-log(y1))/(x2-x1);
					b = log(y1)-a*x1;
					y = exp(a*x+ b);
				}
			}
			
			else{					  // logarithmic
				if (y_log_scale==false) {// interpolation linaerly y with x logarithmic
			      	a = (y2 - y1) /(log(x2)-log(x1));
					b = y1 - a * log(x1);
					y = a*log(x)+ b;
				}
				else{					// interpolation logarithmic y with x logarithmic
					a = (log(y2)-log(y1))/(log(x2)-log(x1));	
					b = log(y1)-a*log(x1);
					y = exp(a*log(x)+ b);
				}
			}
			
		}// end if - 1

	}// end if - 2 

	//cout<<"imin, imax = "<<imin<<", "<<imax<<endl;
	return y;
}

// -------------------------------------------------------------------------------------------------------------------------------  
// 
// y is the function to be solved dy/dx = f(x,y) this is a table of n elements
// dy/dx is the derivative of y, this is a function of n elements
// n is the number of points of the function y to be estimated
// h is the width of the step
// yout is the table of the y function calculated 

// given values for the variables y[1, n] and their derivate dydx[1, n] known at x,
// use the fourth-order Runge Kutta method to advance the solution over an interval
// h and return the incrementaed variables as yout[1, n], whixh need not be a distinct
// array from y. The user suplies the function dervivs(x, y, dydx), which  returns
// derivatives dydx at x.

double RungeKuttaSolver_4(double* y, double* dydx, int n, double x, double h, double* yout, int(*derivs)(int, double, double*, double*) ){
	int i;
	double h6,hh,xh;
	const int Nmax = n;
	double* dym;
	dym = new double[Nmax];
	double* dyt;
	dyt = new double[Nmax];
	double* yt;
	yt  = new double[Nmax];

	hh = h/2.0;
	h6 = h/6.0;
	xh = x+hh;

	// first step
	//-----------
	for (i=0; i<n; i++) {
		yt[i] = y[i] + hh*dydx[i];
	}
	// derivation
	(*derivs)(n, xh, yt, dyt);


	// second step
	//------------
	for (i=0; i<n; i++) {
		yt[i] = y[i] + hh*dyt[i];
	}
	// derivation
	(*derivs)(n, xh, yt, dym);

	// third step
	//-----------
	for (i=0; i<n; i++) {
		yt[i]  =   y[i] + h*dym[i];
		dym[i] = dyt[i] +   dym[i];
	}
	// derivation
	(*derivs)(n, x+h, yt, dyt);

	// fourth step
	//------------
	// accumulate increment with proper weight
	for (i=0; i<n; i++) {
		yout[i]  =   y[i] + h6*(dydx[i]+dyt[i]+2.0*dym[i]);
	}

	return 1.0;
}

// -------------------------------------------------------------------------------------------------------------------------------  
//
double RungeKuttaSolver_2(double* y, double* dydx, int n, double x, double h, double* yout, int(*derivs)(int, double, double*, double*) ){
	int i;
	double hh,xh;
	const int Nmax = n;
	double* dyt;
	dyt = new double[Nmax];
	double* yt;
	yt  = new double[Nmax];

	hh = h/2.0;
	xh = x+hh;

	// first step
	//-----------
	for (i=0; i<n; i++) {
		yt[i] = y[i] + hh*dydx[i];
	}
	// derivation
	(*derivs)(n, xh, yt, dyt);

	// second step
	//------------
	// accumulate increment with proper weight
	for (i=0; i<n; i++) {
		yout[i]  =   y[i] + h*dyt[i];
	}
	return 1.0;
}

// -------------------------------------------------------------------------------------------------------------------------------  
//
double RungeKuttaDumb_4_Lin  (double* vstart, int nvar, double x1, double x2,int nstep, double* xout, double** yout, int(*derivs)(int, double, double*, double*) ){

	int i, k;
	double h, x;
	const int Nmax = nvar;
	const int Nstepmax = nstep;
	double * dv;
	dv = new double[Nmax];
	double * v;
	v = new double[Nmax];
	// xout and y out must be defined by nvar and nstep
	//double	* xout;
	//xout = new double[Nstepmax];
	//double **  yout;
	//yout = new double*[Nmax];
	//for (i=0; i<Nmax; i++) {
	//	yout[i] = new double[Nstepmax];
	//}

	for (i=0; i<nvar; i++) {
		v[i] = vstart[i];
		yout[i][0] = v[i];
	}
	// security in order to have x2 > x1
	if (x2<x1) {x2 = 10.0*x1;}
	xout[0] = x1;
	x=x1;
	h=(x2-x1)/nstep;

	for (k=0; k<nstep; k++) {
		// derivative
		(*derivs)(nvar,x, v, dv);
		RungeKuttaSolver_4(v, dv, nvar, x, h, v, derivs);
		
		if (x+h == x) {
			perror("non significant stepsize : change x1 and/or x2" );
			exit(0);
		} // stepsize non significant
		
		xout[k] = x;
		x = x+h;
		// store intermediate steps
		for (i=0; i<nvar; i++) {
			yout[i][k+1]=v[i];
		}
	}
	return 1.0;
}

// -------------------------------------------------------------------------------------------------------------------------------  
//
double RungeKuttaDumb_2_Lin  (double* vstart, int nvar, double x1, double x2,int nstep, double* xout, double** yout, int(*derivs)(int, double, double*, double*) ){
	int i, k;
	double h, x;
	const int Nmax = nvar;
	const int Nstepmax = nstep;
	double * dv;
	dv = new double[Nmax];
	double * v;
	v = new double[Nmax];
	// xout and y out must be defined by nvar and nstep
	//double	* xout;
	//xout = new double[Nstepmax];
	//double **  yout;
	//yout = new double*[Nmax];
	//for (i=0; i<Nmax; i++) {
	//	yout[i] = new double[Nstepmax];
	//}

	for (i=0; i<nvar; i++) {
		v[i] = vstart[i];
		yout[i][0] = v[i];
	}
	// security in order to have x2 > x1
	if (x2<x1) {x2 = 10.0*x1;}
	xout[0] = x1;
	x=x1;
	h=(x2-x1)/nstep;

	for (k=0; k<nstep; k++) {
		// derivative
		(*derivs)(nvar,x, v, dv);
		RungeKuttaSolver_2(v, dv, nvar, x, h, v, derivs);
		
		if (x+h == x) {
			perror("non significant stepsize : change x1 and/or x2" );
			exit(0); 
		} // stepsize non significant
		
		xout[k] = x;
		x = x+h;
		// store intermediate steps
		for (i=0; i<nvar; i++) {yout[i][k+1]=v[i];}
	}
	return 1.0;
}

// -------------------------------------------------------------------------------------------------------------------------------  
//
double RungeKuttaDumb_4_Log  (double* vstart, int nvar, double x1, double x2,int nstep, double* xout, double** yout, int(*derivs)(int, double, double*, double*) ){
	int i, k;
	double h, x, dx;
	const int Nmax = nvar;
	const int Nstepmax = nstep;
	double * dv;
	dv = new double[Nmax];
	double * v;
	v = new double[Nmax];
	// xout and y out must be defined by nvar and nstep
	//double	* xout;
	//xout = new double[Nstepmax];
	//double **  yout;
	//yout = new double*[Nmax];
	//for (i=0; i<Nmax; i++) {
	//	yout[i] = new double[Nstepmax];
	//}

	for (i=0; i<nvar; i++) {
		v[i] = vstart[i];
		yout[i][0] = v[i];
	}

	// security to avoid error
	if ((x2<=0.0)||(x1<=0.0)) {x1=10.0; x2 = 10.0*x1;}
	if (x2 <= x1) { x2 = 10.0*x1;}
	if (x1 == 0.0) { x1 = x2/10.0;}

	xout[0] = x1;
	x=x1;
	dx = (log(x2)-log(x1))/nstep;
	h=(exp(dx)-1.0)*x1;

	for (k=0; k<nstep; k++) {
		// derivative
		(*derivs)(nvar,x, v, dv);
		RungeKuttaSolver_4(v, dv, nvar, x, h, v, derivs);
		
		if (x+h == x) {
			perror("non significant stepsize : change x1 and/or x2" );
			exit(0); 
		} // stepsize non significant
		
		xout[k] = x;
		x = x*exp(dx);
		h = (exp(dx)-1.0)*x;
		// store intermediate steps
		for (i=0; i<nvar; i++) {yout[i][k+1]=v[i];}
	}
	return 1.0;
}

// -------------------------------------------------------------------------------------------------------------------------------  
//
double RungeKuttaDumb_2_Log  (double* vstart, int nvar, double x1, double x2,int nstep, double* xout, double** yout, int(*derivs)(int, double, double*, double*) ){
	int i, k;
	double h, x, dx;
	const int Nmax = nvar;
	const int Nstepmax = nstep;
	double * dv;
	dv = new double[Nmax];
	double * v;
	v = new double[Nmax];
	// xout and y out must be defined by nvar and nstep
	//double	* xout;
	//xout = new double[Nstepmax];
	//double **  yout;
	//yout = new double*[Nmax];
	//for (i=0; i<Nmax; i++) {
	//	yout[i] = new double[Nstepmax];
	//}

	for (i=0; i<nvar; i++) {
		v[i] = vstart[i];
		yout[i][0] = v[i];
	}

	// security to avoid error
	if ((x2<=0.0)||(x1<=0.0)) {x1=10.0; x2 = 10.0*x1;}
	if (x2 <= x1) { x2 = 10.0*x1;}
	if (x1 == 0.0) { x1 = x2/10.0;}

	xout[0] = x1;
	x=x1;
	dx = (log(x2)-log(x1))/nstep;
	h=(exp(dx)-1.0)*x1;

	for (k=0; k<nstep; k++) {
		// derivative
		(*derivs)(nvar,x, v, dv);
		RungeKuttaSolver_2(v, dv, nvar, x, h, v, derivs);
		
		if (x+h == x) {perror("non significant stepsize : change x1 and/or x2" );
						exit(0); } // stepsize non significant
		
		xout[k] = x;
		x = x*exp(dx);
		h = (exp(dx)-1.0)*x;
		// store intermediate steps
		for (i=0; i<nvar; i++) {
			yout[i][k+1]=v[i];
		} 
	}
	return 1.0;
}

//double RungeKuttaSolver_ynp1(double YN, double h){
	//double ynp1

	// parameters from D. Goeken & O. Johnson
	/*
	double b1, b2, b3, b4;								
	b1=1/24; b2=125/336; b3=27/56; b4=5/48;

	double a21, a22;
	double a31, a32, a33;
	double a41, a42, a43, a44;

	a21=1/5; a22=1/50;
	a31=-52/27; a32 = 70/27; a33=-8/27;
	a41=43/5; a42 =-64/7; a43=54/35, a44=13/10;
	*/

	// parameters from D. Goeken & O. Johnson
	/*
	double b1, b2, b3, b4;								
	b1=1/6; b2=1/3; b3=1/3; b4=1/6;

	double a21, a22;
	double a31, a32, a33;
	double a41, a42, a43, a44;

	a21=1/2; a22=1/2;
	a31=-52/27; a32 = 70/27; a33=-8/27;
	a41=43/5; a42 =-64/7; a43=54/35, a44=13/10;
		
	return ynp1 = YN + b1*k1 + b2*k2 + b3*k3 + b4*k4;

}*/

// -------------------------------------------------------------------------------------------------------------------------------       
#if !MAKE_BASIC_FUNCTION_DLL

int main ()
{
int i, N;
double To, E, dE, Emax, Emin;

cout<<"give To [0, 100] = ";
cin>>To;

	N = 100;
	Emax = 100.0;
	Emin = 0.000001;
	E = Emin;
	dE = (log(Emax)-log(Emin))/(N-1);


    
	char nomfichier []= "test_BASIC_FUNCTION_ONELIB.dat";
	ofstream sortie (nomfichier, ios::out|ios::app);
	sortie<<" ------------------------------------------"<<endl;
	sortie<<" Programme de test de la DLL BASIC_FUNCTION_ONELIB"<<endl;
	sortie<<" ------------------------------------------"<<endl;
	sortie<<" ------------------------------------------"<<endl;
	sortie<<" energie down to low limit"<<endl;
	sortie<<" ------------------------------------------"<<endl;
	sortie<<" E, step, kronecker  "<<endl;
	
	for (i=0; i<N; i++) {
		sortie<<E<<", "<<step_function(E, To)<<", "<<KroneckerE, To)<<endl;
		E = E*exp(dE);
	}
	
	sortie.close();
	cin>>E;
}

#endif