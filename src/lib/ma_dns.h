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
 *	Module:		MatrixDense
 *	Description:	This is the header file for ma_dns.c.
 *
 *	File name:	$RCSfile: ma_dns.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_dns.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_dns.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 16:58:00  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:49  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.5  1997/04/04  10:53:01  ellsiepe
 * Macros fuer schnellen Matrix-Zugriff (MatrixDenseXXX)
 *
 * Revision 1.4  1996/07/30  16:54:47  ellsiepe
 * Kommentare / TABs
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  18:59:27  ellsiepe
 * "Taufe"
 *
 * Revision 1.1  1996/02/15  21:31:41  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MA_DENSE_H					/* include only once */
#define MA_DENSE_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define MatrixDenseGetVal(A,i,j) \
	((A)->data.dns->me[(j)-1][(i)-1])

#define MatrixDenseSetVal(A,i,j,val) \
	((A)->data.dns->me[(j)-1][(i)-1]  = (val))

#define MatrixDenseAddVal(A,i,j,val) \
	((A)->data.dns->me[(j)-1][(i)-1] += (val))

#define MatrixDenseSubVal(A,i,j,val) \
	((A)->data.dns->me[(j)-1][(i)-1] -= (val))

#define MatrixDenseMltVal(A,i,j,val) \
	((A)->data.dns->me[(j)-1][(i)-1] *= (val))

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Vollbesetzte Matrix (spaltenorientiert wie FORTRAN!) ________*/

typedef struct _MatrixDense
{
  TCount	m;			/* Zahl  der Zeilen		     */
  TCount	n;			/* Zahl  der Spalten		     */
  TCount	max_m;			/* Zahl  der Zeilen   (alloc)	     */
  TCount	max_n;			/* Zahl  der Spalten  (alloc)	     */
  TCount	max_size;		/* Zahl  der Elemente (alloc)	     */
  TValue      **me;			/* Array der Elemente		     */
  TValue       *base;			/* Basis der Elemente		     */

} TMatrixDense, *PMatrixDense;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		DenseInit,     (void));

#endif	/* MA_DENSE_H */

/*______________________________ End of File ________________________________*/
