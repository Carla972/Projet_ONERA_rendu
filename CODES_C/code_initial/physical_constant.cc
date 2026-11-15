/****************************************************************
* physical_constant.cc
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



#include "../include/physical_constant_decl.h"
using namespace std;

physical_constant::physical_constant(){

mp = 938.2796;				// MeV
mn = 939.5653;				// MeV
me = 0.511;					// MeV
ma = 2*mn+2*mp;				// MeV
ee = 1.44e-13;				// MeV.cm
pi = 3.1415;				// rad
hbarc = 1.97329e-11;		// MeV.cm
Fst = ee/hbarc;				// No unit
rproton = 1.2e-13;			// cm
c = 299792458.0;			// m/s
planck = 6.5821220e-16;		// eV.s
Nav = 6.0221367e23;			// mol-1
m_elec = 5.48579903e-4;		// amu
ab = 5.29177249e-11;		// m
vb = 2.1876913e6;			// m/s
re = 2.81794e-13;			// electron radius (cm)



// firts ionisation potential as a function of atomic number I[0]=13.6 -> Z=1 hydrogen
// data from : http://physics.nist.gov/PhysRefData/IonEnergy/ionEnergy.html
// in eV.

				I[0]=13.5984;
                I[1]=24.5874;
                I[2]=5.3917;  
                I[3]=9.3227;          
                I[4]=8.2980;
				I[5]=11.2603;
				I[6]=14.5341;
				I[7]=13.6181;
                I[8]=17.4228;
                I[9]=21.5646;
                I[10]=5.1391;
                I[11]=7.6462;
                I[12]=5.9858;
                I[13]=8.1517;
                I[14]=10.4867;
                I[15]=10.3600;
                I[16]=12.9676;
                I[17]=15.7596;
                I[18]=4.3407;
                I[19]=6.1132;
                I[20]=6.5615;
				I[21]=6.8281; 
                I[22]=6.7462; 
                I[23]=6.7665; 
                I[24]=7.4340; 
                I[25]=7.9024;
                I[26]=7.8810; 
                I[27]=7.6398; 
                I[28]=7.7264; 
                I[29]=9.3942; 
                I[30]=5.9993; 
                I[31]=7.8994; 
                I[32]=9.7886; 
                I[33]=9.7524; 
                I[34]=11.8138; 
                I[35]=13.9996; 
                I[36]=4.1771; 
                I[37]=5.6949;
                I[38]=6.2171; 
                I[39]=6.6339; 
                I[40]=6.7589; 
                I[41]=7.0924; 
                I[42]=7.28; 
                I[43]=7.3605; 
                I[44]=7.4589; 
                I[45]=8.3369; 
                I[46]=7.5762; 
                I[47]=8.9938; 
                I[48]=5.7864; 
                I[49]=7.3439; 
                I[50]=8.6084; 
                I[51]=9.0096; 
                I[52]=10.4513; 
                I[53]=12.1298; 
                I[54]=3.8939; 
                I[55]=5.2117; 
                I[56]=5.5769; 
                I[57]=5.5387; 
                I[58]=5.473; 
                I[59]=5.5250; 
                I[60]=5.582; 
                I[61]=5.6436; 
                I[62]=5.6704; 
                I[63]=6.1501; 
                I[64]=5.8638; 
                I[65]=5.9389; 
                I[66]=6.0215;
                I[67]=6.1077; 
                I[68]=6.843; 
                I[69]=6.2542; 
                I[70]=5.4259; 
                I[71]=6.8251; 
                I[72]=7.5496; 
                I[73]=7.8640; 
                I[74]=7.8335; 
                I[75]=8.4382; 
                I[76]=8.9670; 
                I[77]=8.9587; 
                I[78]=9.2255; 
                I[79]=10.4375; 
                I[80]=6.1082;
                I[81]=7.4167; 
                I[82]=7.2856; 
                I[83]=8.417;
                I[84]=10.7485; 
                I[85]=4.0727; 
                I[86]=5.2784; 
                I[87]=5.17; 
                I[88]=6.3067; 
                I[89]=5.89; 
                I[90]=6.1941; 
                I[91]=6.2657; 
                I[92]=6.0262; 
                I[93]=5.9738; 
                I[94]=5.9915; 
                I[95]=6.1979; 
                I[96]=6.2817; 
                I[97]=6.42; 
                I[98]=6.50;
                I[99]=6.58; 
                I[100]=6.65; 
                I[101]=4.9;
                I[102]=6.0; 
}

physical_constant::~physical_constant(){

mp = 938.2796;				// MeV
mn = 939.5653;				// MeV
me = 0.511;					// MeV
ee = 1.44e-13;				// MeV.cm
pi = 3.1415;				// rad
hbarc = 1.97329e-11;		// MeV.cm
Fst = hbarc/ee;				// No unit
rproton = 1.2e-13;			// cm
c = 299792458.0;			// m/s
planck = 6.5821220e-16;		// eV.s
Nav = 6.0221367e23;			// mol-1
m_elec = 5.48579903e-4;		// amu
ab = 5.29177249e-11;		// m
vb = 2.1876913e6;			// m/s
re = 2.81794e-13;			// electron radius (cm)

for (int i = 0;i<103;i++){I[i]=0.0;}	// eV

}

void physical_constant::print_info(){
	cout <<" -----------------------------------------------------------------"<<endl;
	cout <<"                LIST of PHYSICAL CONSTANT "       <<endl;
	cout <<" "<<endl;
	cout <<"    - proton mass    mp    = "<< mp  <<" MeV"   <<endl;
	cout <<"    - neutron mass   mn    = "<< mn  <<" MeV"   <<endl;
	cout <<"    - electron mass  me    = "<< me <<" MeV"<<endl;
	cout <<"    - e2/h           ee    = "<< ee <<" MeV.cm"<<endl;
	cout <<"    - pi             pi    = "<< pi <<" rad"<<endl;
	cout <<"    - Planck const.  hbarc = "<< hbarc <<" MeV.cm"<<endl;
	cout <<"    - proton ray     rp    = "<< rproton  <<" cm"   <<endl;
	cout <<"    - speed of light c     = "<< c <<"m/s"<<endl;
	cout <<" "<<endl;
	cout <<" ------------------------------------------------------------------"<<endl;
	cout <<" Also introduced the first ionisation potential for all eleements  "<<endl;
	cout <<" ------------------------------------------------------------------"<<endl;
	cout <<" "<<endl; 
	cout <<" ------------------------------------------------------------------"<<endl;
	cout <<" ------------------------------------------------------------------"<<endl;
}
