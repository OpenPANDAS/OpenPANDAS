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
 *	Module:		MatrixPRO
 *	Description:	This is the header file for ma_pro.c.
 *
 *	File name:	$RCSfile: ma_pro.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_pro.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_pro.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/02/19 16:58:06  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/09/11 14:47:34  ellsiepe
 * Startknoten bei Knoten-Renumerierung (ProfNodeRenumber) benutzerdefinierb.
 *
 * Revision 3.1  1998/06/04 15:10:03  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.0  1997/08/27 16:51:50  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/13  11:00:53  ellsiepe
 * Speicherung der Anzahl der Elemente je Dreieck in Feld "nd"
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.1  1996/07/31  12:07:04  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MA_PROFILE_C_H					/* include only once */
#define MA_PROFILE_C_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "mesh.h"

#ifdef	MA_USE_PROFILE

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Profile-Matrix (Speicherung wie FORTRAN fuer DATRI/DASOL!) __*/

typedef struct _MatrixProfile
{
  TCount	n;			/* Zahl  der Zeilen/Spalten	     */
  TCount	nd;			/* Zahl  der El. je  Dreieck	     */
  TValue       *al;			/* Array des oberen  Dreiecks	     */
  TValue       *au;			/* Array des unteren Dreiecks	     */
  TValue       *ad;			/* Array der Diagonalelemente	     */
  TIndex       *jd;			/* Array der Spalten-Enden	     */
  TBool		sym;			/* Flag fuer Symmetrie		     */

} TMatrixProfile, *PMatrixProfile;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		ProfileInit,	       (void));
EXTERN( void,		ProfNodeRenumber,      (PMesh		mesh,
						TIndex		nstart));

#endif	/* MA_USE_PROFILE */

#endif	/* MA_PROFILE_C_H */

/*______________________________ End of File ________________________________*/
