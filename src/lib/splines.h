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
 *	Module:		Splines
 *	Description:	This is the header file for splines.c.
 *
 *	File name:	$RCSfile: splines.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/splines.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: splines.h,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:58:30  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/12/01 19:27:41  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.0  1997/08/27 16:51:56  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.3  1996/07/30  16:06:26  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.2  1996/05/13  17:52:38  ellsiepe
 * Neue Funktion SplineDoFree; neues Macro SplineFree
 *
 * Revision 1.1  1996/05/12  12:30:56  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef SPLINES_H					/* include only once */
#define SPLINES_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct	_Spline		*PSpline;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "tspack.h"

#include <stdio.h>

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Definition einer Spline-Kurve (TSPACK) ______________________*/

typedef struct	_Spline
{
  integer	n;			/* Anzahl der Punkte		     */
  real	       *x;			/* Feld   der x-Koordinaten	     */
  real	       *y;			/* Feld   der y-Koordinaten	     */
  real	       *t;			/* Feld   der Param.interv.	     */
  real	       *xp;			/* Feld   der x-Ableitungen	     */
  real	       *yp;			/* Feld   der y-Ableitungen	     */
  real	       *sigma;			/* Feld   der Spannungen	     */
  integer	ncd;			/* Anzahl stetige Abl. (1 od.2)      */
  integer	iendc;			/* Randbedingungs-Indikator	     */
  logical	per;			/* geschlossene Kurve?		     */
  logical	unifrm;			/* gleichmaessige Spannung?	     */

} TSpline;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( PSpline,	SplineResize,	       (PSpline		s,
						integer		n));
#define			SplineNew(n) \
			SplineResize(NULL, n)

EXTERN( void,		SplineDoFree,	       (PSpline		s));

#define			SplineFree(s) \
			SplineDoFree(s), s = NULL

EXTERN( TBool,		SplineCalc,	       (PSpline		s));

EXTERN( TBool,		SplineEval,	       (PSpline		s,
						integer		iflag,
						integer		ne,
						real		te[],
						real		xe[],
						real		ye[]));

EXTERN( TBool,		SplineProject,	       (PSpline		s,
						real	       *x,
						real	       *y,
						real	       *t));

EXTERN( TBool,		SplineSave,	       (FILE	       *f,
						PSpline		s,
						TBool		binary));

EXTERN( TBool,		SplineLoad,	       (FILE	       *f,
						PSpline		s,
						TBool		binary));

#endif	/* SPLINES_H */

/*______________________________ End of File ________________________________*/
