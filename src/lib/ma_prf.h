/*---------------------------------------------------------------------------*\
 *									     *
 *				     PANDAS				     *
 *									     *
 *	     Porous media Adaptive Nonlinear finite element solver	     *
 *		    based on Differential Algebraic Systems		     *
 *									     *
 *				 Peter Ellsiepen			     *
 *			Institut fuer Mechanik (Bauwesen)		     *
 *    Universitaet Stuttgart, Pfaffenwaldring 7, 70550 Stuttgart, Germany    *
 *			      Tel: ++49-711-685-6341			     *
 *		  e-mail:  ellsiepen@mechbau.uni-stuttgart.de		     *
 *									     *
 *		  Copyright (c) 1994-1999 by Peter Ellsiepen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *
 *	Module:		MatrixPRF
 *	Description:	This is the header file for ma_prf.f.
 *
 *	File name:	$RCSfile: ma_prf.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_prf.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_prf.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/02/19 16:58:05  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.3  1998/09/22 12:19:27  ellsiepe
 * Abfrage von Benutzer-Abbruch (Ctrl-C) innerhalb von DATRI/DASOL
 *
 * Revision 3.2  1998/09/11 14:47:30  ellsiepe
 * Startknoten bei Knoten-Renumerierung (ProfNodeRenumber) benutzerdefinierb.
 *
 * Revision 3.1  1998/06/04 15:10:03  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.0  1997/08/27 16:51:50  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.1  1996/07/31  12:08:03  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MA_PROFILE_F_H					/* include only once */
#define MA_PROFILE_F_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

#ifdef	MA_USE_PROFILE

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

#ifndef MY_FORTRAN_DEFS
#define MY_FORTRAN_DEFS

typedef int integer;
typedef char *address;
typedef short int shortint;
typedef float real;
typedef double doublereal;
typedef struct { real r, i; } complex;
typedef struct { doublereal r, i; } doublecomplex;
typedef int logical;
typedef short int shortlogical;
typedef char logical1;
typedef char integer1;

#endif	/* MY_FORTRAN_DEFS */

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*_____________ FEAP Profile-Loeser _________________________________________*/

EXTERN( int,	datri_,        (doublereal	*al,
				doublereal	*au,
				doublereal	*ad,
				integer		*jp,
				integer		*neq,
				logical		*flg,
				logical		*brk,
				integer		*info));

EXTERN( int,	dasol_,        (doublereal	*al,
				doublereal	*au,
				doublereal	*ad,
				doublereal	*b,
				integer		*jp,
				integer		*neq,
				doublereal	*energy,
				logical		*brk,
				integer		*info));

/*_____________ FEAP Profile-Front-Method ___________________________________*/

EXTERN( int,	opnum_,        (integer		*ix,
				integer		*nd,
				integer		*ln,
				integer		*ne,
				integer		*ndw,
				integer		*msum,
				integer		*nfrnt,
				integer		*numnp,
				integer		*numel,
				integer		*nen,
				logical		*prt,
				integer		*nfirst));

#endif	/* MA_USE_PROFILE */

#endif	/* MA_PROFILE_F_H */

/*______________________________ End of File ________________________________*/
