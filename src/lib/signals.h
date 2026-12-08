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
 *	Module:		Signals
 *	Description:	This is the header file for signals.c.
 *
 *	File name:	$RCSfile: signals.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/signals.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: signals.h,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 16:58:29  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:55  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.4  1996/07/30  16:06:45  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.3  1996/06/28  19:49:59  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.2  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.1  1996/03/25  19:35:54  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef SIGNALS_H					/* include only once */
#define SIGNALS_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include <signal.h>

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef struct sigcontext	TSignalContext, *PSignalContext;
typedef void		      (*FSignalHandler) (int, int, PSignalContext);

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		SignalInstall, (int		sig,
					FSignalHandler	handler));

EXTERN( void,		SignalEnable,  (int		sig));
EXTERN( void,		SignalDisable, (int		sig));

#endif	/* SIGNALS_H */

/*______________________________ End of File ________________________________*/
