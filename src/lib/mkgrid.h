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
 *	Module:		MkGrid
 *	Description:	This is the header file for mkgrid.c.
 *
 *	File name:	$RCSfile: mkgrid.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/mkgrid.h,v $
 *	Author:		Gernot Eipper
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: mkgrid.h,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 16:58:26  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:52:34  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/27  15:59:46  ellsiepe
 * Erste Version im RCS/CVS.
 *
\*---------------------------------------------------------------------------*/

#ifndef MKGRID_H					/* include only once */
#define MKGRID_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		MkGridInit,	       (void));

#endif	/* MKGRID_H */

/*______________________________ End of File ________________________________*/
