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
 *	Module:		MatrixSuperLU
 *	Description:	This is the header file for ma_slu.c.
 *
 *	File name:	$RCSfile: ma_slu.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_slu.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_slu.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:58:07  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/07/03 18:42:43  ellsiepe
 * Neues Modul Matrix/SuperLU zur Verwendung des SuperLU-Loesers (sparse LU)
 *
\*---------------------------------------------------------------------------*/

#ifndef MA_SUPERLU_H					/* include only once */
#define MA_SUPERLU_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct _MatrixSLU	*PMatrixSLU;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

#ifdef	MA_USE_SUPERLU

#include "superlu.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Duennbesetzte Matrix (SuperLU NCformat) _____________________*/

typedef struct _MatrixSuperLU
{
  SuperMatrix	A;			/* Matrix A			     */
  SuperMatrix	AC;			/* Matrix A nach Spalten-Permutation */
  SuperMatrix	L, U;			/* Faktoren L und U der Zerlegung    */
  int	       *etree;			/* Eliminations-Baum		     */

  TCount       *jl;			/* Array mit Spaltenlaengen  (Learn) */
  TIndex      **il;			/* Array mit Zeilennummern   (Learn) */

} TMatrixSuperLU;

/*===========================================================================*\
 *------------- Global Functions (internal C routines) ----------------------*
\*===========================================================================*/

EXTERN( void,		SuperLUInit,	(void));

#endif	/* MA_USE_SUPERLU */

#endif	/* MA_SUPERLU_H */

/*______________________________ End of File ________________________________*/
