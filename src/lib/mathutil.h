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
 *	Module:		MathUtil
 *	Description:	This is the header file for mathutil.c.
 *
 *	File name:	$RCSfile: mathutil.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/mathutil.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: mathutil.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/02/19 16:58:12  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.3  1999/02/02 09:57:51  ammann
 * - Erweiterung der Elementsuchroutine TransElemFind (nur fuer 2D) auf
 *   Plate4 und Plate8.
 * - Neue Funktionen in mathutil zur Bestimmung der Nullstellen von
 *   (beliebigen) Polynomen.
 *
 * Revision 3.2  1998/12/01 19:27:33  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.1  1998/02/25 10:32:20  ellsiepe
 * Neues Modul mathutil fuer kleine mathematische Funktionen
 *
\*---------------------------------------------------------------------------*/

#ifndef MATHUTIL_H					/* include only once */
#define MATHUTIL_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		Curve2Coeff,   (TCoord		p1,
					TCoord		p2,
					TCoord		p3,
					TCoord		a0,
					TCoord		a1,
					TCoord		a2));

EXTERN( void,		Curve2Eval,    (TCoord		a0,
					TCoord		a1,
					TCoord		a2,
					TValue		t,
					TCoord		p));

#if	(DIM==2)
EXTERN( void,		LineHNF,       (TCoord		a,
					TCoord		r,
					TCoord		n,
					TValue	       *d));

EXTERN( TCount,		CutLineCurve2, (TCoord		n,
					TValue		d,
					TCoord		a0,
					TCoord		a1,
					TCoord		a2,
					TValue		t[2],
					TCoord		p[2]));

EXTERN( TBool,		  IsSamePoint, (TCoord		p1,
					TCoord		p2));

#endif	/* DIM==2 */

EXTERN( TIndex,		SolveQuadPoly, (TValue	       *p,
					TValue	       *s));

EXTERN( TIndex,		 SolveKubPoly, (TValue	       *p,
					TValue	       *s));

EXTERN( TIndex,		SolvePolyIter, (TIndex		grad,
					TValue	       *p,
					TValue		interval[2],
					TValue	       *sol));

EXTERN( TValue,      EvaluateFunction, (TIndex		grad,
					TValue	       *p,
					TValue		x));

#endif	/* MATHUTIL_H */

/*______________________________ End of File ________________________________*/
