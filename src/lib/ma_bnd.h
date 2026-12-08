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
 *	Module:		MatrixBanded
 *	Description:	This is the header file for ma_bnd.c.
 *
 *	File name:	$RCSfile: ma_bnd.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_bnd.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_bnd.h,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:57:59  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/06/04 15:10:01  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.0  1997/08/27 16:51:48  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.2  1996/07/30  16:54:47  ellsiepe
 * Kommentare / TABs
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 *
 * Revision 1.1  1996/04/17  10:56:52  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MA_BANDED_H					/* include only once */
#define MA_BANDED_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

#ifdef	MA_USE_BANDED

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Bandmatrix (Speicherung wie FORTRAN fuer LAPACK!) ___________*/

typedef struct _MatrixBanded
{
  TCount	m;			/* Zahl  der Zeilen		     */
  TCount	n;			/* Zahl  der Spalten		     */
  TCount	kl;			/* Zahl  der Subdiagonalen	     */
  TCount	ku;			/* Zahl  der Superdiagonalen	     */
  TCount	ld;			/* Zahl  der Baender maximal	     */
  TBool		sym;			/* Flag fuer Symmetrie		     */
  TCount	max_size;		/* Zahl  der Elemente (alloc)	     */
  TValue      **me;			/* Array der Elemente		     */
  TValue       *base;			/* Basis der Elemente		     */

} TMatrixBanded, *PMatrixBanded;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		BandedInit,    (void));

#endif	/* MA_USE_BANDED */

#endif	/* MA_BANDED_H */

/*______________________________ End of File ________________________________*/
