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
 *	Module:		Grid2d
 *	Description:	This is the header file for grid2d.c.
 *
 *	File name:	$RCSfile: grid2d.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/grid2d.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/04/26 07:13:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: grid2d.h,v $
 * Revision 4.1  2000/04/26 07:13:07  ammann
 * Grid-Modul jetzt allgemeiner: die Seiten der Vierecksnetze muessen nicht
 * mehr parallel sein; Eingabe der vier Eckpunkte des zu vernetzenden Gebiets
 * ueber GEOM-File.
 * Zusatz in mesh.c (Zeilen 3687+3690) war noetig, da dort Abfrage gegen
 * MACHEPS zu scharf (mit 1e2 multipliziert)
 *
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 16:57:57  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:48  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.3  1996/07/30  16:09:34  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.2  1996/07/04  15:42:21  eipper
 * Header nur f"ur DIM=2 "ubersetzen
 *
 * Revision 1.1  1996/04/03  18:27:50  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef GRID2D_H					/* include only once */
#define GRID2D_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "basis.h"
#include "phys.h"

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/
#if   (DIM == 2)

EXTERN( TBool,		Grid2dGenerate,        (TShapeType	shape,
						TPhysType	phys,
						TCount		num_x,
						TCount		num_y));

EXTERN( TBool,		Grid2dConstrain,       (TIndex		axis,
						TIndex		side,
						TIndex		dof));

EXTERN( TBool,		Grid2dLoad,	       (TIndex		axis,
						TIndex		side,
						TIndex		dof,
						TValue		load));

#endif	/* DIM */

#endif	/* GRID2D_H */

/*______________________________ End of File ________________________________*/
