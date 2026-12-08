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
 *	Module:		FEM
 *	Description:	This is the header file for fem.c.
 *
 *	File name:	$RCSfile: fem.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/fem.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: fem.h,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:57:53  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/03/20 10:14:33  ellsiepe
 * Eigenwert-Analyse der Element-Matrizen (neues Macro "eigen")
 *
 * Revision 3.0  1997/08/27 16:51:47  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/14  08:00:10  ellsiepe
 * Neue Funktion FemRowRHS fuer Rosenbrock-Wanner-Verfahren (ROW)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.10  1997/01/30  08:55:23	ellsiepe
 * Variable "actconf_" global (wird in Boundary gebraucht)
 *
 * Revision 1.9  1997/01/20  14:12:09  ellsiepe
 * Include von phys.h wird nicht gebraucht
 *
 * Revision 1.8  1996/07/31  18:01:53  ellsiepe
 * Standard-Lastpfade mit FemForceScale und Macro "fpath"
 *
 * Revision 1.7  1996/07/30  21:15:12  ellsiepe
 * Kommentare / TABs
 * Ersatz von "flags" durch "info"
 * Ersatz von FemBandwidth durch allgemeines FemLearn mit New/Learn/Alloc
 *
 * Revision 1.6  1996/04/22  08:52:58  ellsiepe
 * Neue Funktion FemBandwidth zur Berechnung der Halbbandbreiten von J
 *
 * Revision 1.5  1996/04/17  10:42:10  ellsiepe
 * Neue Funktionen FemInit, FemSave und FemLoad
 *
 * Revision 1.4  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.3  1996/03/25  18:57:58  ellsiepe
 * "Taufe"
 *
 * Revision 1.2  1996/02/15  21:32:23  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
 * Revision 1.1  1995/06/14  16:34:00  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef FEM_H						/* include only once */
#define FEM_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "matrix.h"
#include "mesh.h"
#include "time.h"

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread TBool		actconf_;	/* Geometrisch nichtlinear?	     */

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

/*_____________ Modul initialisieren ________________________________________*/

EXTERN( void,		FemInit,	       (void));
EXTERN( void,		FemDone,	       (void));

/*_____________ Abspeichern/Laden von Status-Variablen ______________________*/

EXTERN( TBool,		FemSave,	       (FILE	       *f,
						TBool		binary));

EXTERN( TBool,		FemLoad,	       (FILE	       *f,
						TBool		binary));

/*_____________ Kraftsteuerung (Standard-Lastpfade) _________________________*/

EXTERN( TValue,		FemForceScale,	       (TValue		t,
						TBool		apply));

EXTERN( void,		FemForceGetParams,     (TIndex	       *fpath,
						TValue		param[]));

/*_____________ Globales Residuum ___________________________________________*/

EXTERN( TBool,		FemResidual,	       (PInfo		info,
						TValue		t,
						PVector		u,
						PVector		up,
						PVector        *r));

/*_____________ Globale Tangenten nach u und nach "u-Punkt" _________________*/

EXTERN( TBool,		FemTangentU,	       (PInfo		info,
						TValue		t,
						PVector		u,
						PVector		up,
						PMatrix        *K));

EXTERN( TBool,		FemTangentUP,	       (PInfo		info,
						TValue		t,
						PVector		u,
						PVector		up,
						PMatrix        *M));

/*_____________ Globale Tangente f"ur Zeitintegration _______________________*/

/*
 * select = 0:		factor * dF/du + dF/dup
 *
 * select = 1:		dF/du + 1.0/factor * dF/dup
 *
 */

EXTERN( TBool,		FemTangent,	       (PInfo		info,
						TValue		t,
						PVector		u,
						PVector		up,
						TValue		factor,
						TIndex		select,
						PMatrix        *J));

/*_____________ Struktur der globalen Tangente lernen _______________________*/

EXTERN( TBool,		FemLearn,	       (PInfo		info,
						TValue		t,
						PVector		u,
						PVector		up,
						TMatrixType	type,
						PMatrix        *J));

/*_____________ Globale rechte Seite fuer ROW-Verfahren _____________________*/

EXTERN( TBool,		FemRowRHS,	       (PInfo		info,
						TValue		t,
						PVector		u,
						PVector		up,
						PVector        *rhs));

/*_____________ Element Vektoren zusammensetzen */

EXTERN( void,		FemElemVectors,	       (PElem		elem,
						PVector		u,
						PVector		up,
						PVector		upp,
						PVector		u_e,
						PVector		up_e,
						PVector		upp_e));

#endif	/* FEM_H */

/*______________________________ End of File ________________________________*/
