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
 *	Module:		Grid3d
 *	Description:	This is the header file for grid3d.c.
 *
 *	File name:	$RCSfile: grid3d.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/grid3d.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: grid3d.h,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 16:57:58  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:48  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/05/12  07:40:17  ellsiepe
 * Zu lange Zeilen (>79 Zeichen) korrigiert
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.6  1996/08/22  13:43:35  eipper
 * Last und DOFs an Teilen der Oberflaeche aufbringen
 * (Grid3dSurfLoad/Constrain)
 *
 * Revision 1.5  1996/07/30  16:09:34  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.4  1996/07/04  15:44:03  eipper
 * Header nur f"ur DIM=3 einbinden
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  18:59:27  ellsiepe
 * "Taufe"
 *
 * Revision 1.1  1995/10/28  18:47:51  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef GRID3D_H					/* include only once */
#define GRID3D_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "basis.h"
#include "phys.h"

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/
#if   (DIM == 3)

EXTERN( TBool,		Grid3dGenerate,        (TShapeType	shape,
						TPhysType	phys,
						TValue		min_x,
						TValue		max_x,
						TCount		num_x,
						TValue		min_y,
						TValue		max_y,
						TCount		num_y,
						TValue		min_z,
						TValue		max_z,
						TCount		num_z));

EXTERN( TBool,		Grid3dConstrain,       (TIndex		axis,
						TIndex		side,
						TIndex		dof));

EXTERN( TBool,		Grid3dLoad,	       (TIndex		axis,
						TIndex		side,
						TIndex		dof,
						TValue		load));

EXTERN( TBool,		Grid3dSurfLoad,        (TValue		pos_x,
						TValue		pos_y,
						TValue		len_x,
						TValue		len_y,
						TIndex		dof,
						TValue		load));

EXTERN( TBool,		Grid3dSurfConstrain,   (TValue		pos_x,
						TValue		pos_y,
						TValue		len_x,
						TValue		len_y,
						TIndex		dof,
						TIndex		fix));


#endif	/* DIM */

#endif	/* GRID3D_H */

/*______________________________ End of File ________________________________*/
