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
 *	Module:		PosiHook
 *	Description:	This is the header file for posihook.c.
 *
 *	File name:	$RCSfile: posihook.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy3/posihook.h,v $
 *	Author:		Gernot Eipper
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:15 $
 *
 *---------------------------------------------------------------------------*
 * $Log: posihook.h,v $
 * Revision 4.0  1999/12/22 11:37:15  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/11/24 10:47:39  ammann
 * Name der Initialisierungsfunktion PosiHookInit nach PosihookInit geaendert
 *
 * Revision 3.2  1999/02/19 17:08:01  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/06/25 09:45:08  ellsiepe
 * Elemente von G. Eipper: Module darcy, elast, posihook, posineok, posiogdk
 *
\*---------------------------------------------------------------------------*/

#ifndef POSIHOOK_H					/* include only once */
#define POSIHOOK_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

EXTERN( void,		PosihookInit,		(void));

#endif	/* POSIHOOK_H */

/*______________________________ End of File ________________________________*/
