/*     CalculiX - A 3-Dimensional finite element program                 */
/*              Copyright (C) 1998-2015 Guido Dhondt                     */

/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);    */
/*                    */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the      */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

#include <stdio.h>
#include <string.h>
#include "CalculiX.h"

/* build information of the executable: the compile time and the
   version. The Makefiles recompile this file whenever any other object
   file changes. */

#ifndef CCX_VERSION
#define CCX_VERSION "DEVELOPMENT"
#endif

const char ccx_compiletime[]=__DATE__ " " __TIME__;
const char ccx_version[]=CCX_VERSION;

/* Fortran interface: version is a character*80 variable; it is filled
   with "Version <version>" and padded with blanks */

void FORTRAN(getversion,(char *version)){

  char buffer[81];

  ITG i,length;

  snprintf(buffer,81,"Version %s",ccx_version);
  length=strlen(buffer);

  memcpy(version,buffer,length);
  for(i=length;i<80;i++){version[i]=' ';}

  return;
}
