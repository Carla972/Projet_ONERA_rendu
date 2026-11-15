/****************************************************************
* create_compound_decl.h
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

#ifndef CREATE_COMPOUND_H
#define CREATE_COMPOUND_H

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

/*
#include <stdio.h>
#include <fstream.h>
#include <iomanip.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
#include <iostream.h>
#include <iostream>
#include <string>
#include <list>
#include <fstream>
*/
#include <cstdio>
#include <iomanip>
#include <string>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <list>
#include <fstream>


#include "../../../tools/source/include/target_material_decl.h"
#include "../../../tools/source/include/physical_constant_decl.h"
#include "../../../tools/source/include/compound_target_material_decl.h"

using namespace std;

_DECL_API compound_target_material* create_compound (char*);


#endif
