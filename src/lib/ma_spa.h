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
 *	Module:		MatrixSparse
 *	Description:	This is the header file for ma_spa.c.
 *
 *	File name:	$RCSfile: ma_spa.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_spa.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_spa.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:58:07  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/06/04 15:10:04  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.0  1997/08/27 16:51:50  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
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

#ifndef MA_SPARSE_H					/* include only once */
#define MA_SPARSE_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

#ifdef	MA_USE_SPARSE13

#ifdef	EBUG
#define DEBUG	1			/* SPARSE13 benutzt DEBUG	     */
#endif

#include "spConfig.h"
#include "spMatrix.h"
#include "spDefs.h"

#undef	DEBUG				/* Das wird nicht mehr gebraucht     */

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef struct MatrixFrame	TMatrixSpa13, *PMatrixSpa13;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		Sparse13Init,	  (void));

#endif	/* MA_USE_SPARSE13 */

#endif	/* MA_SPARSE_H */

/*______________________________ End of File ________________________________*/
