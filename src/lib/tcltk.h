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
 *	Module:		TclTk
 *	Description:	This is the header file for tcltk.c.
 *
 *	File name:	$RCSfile: tcltk.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/tcltk.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: tcltk.h,v $
 * Revision 4.0  1999/12/22 11:37:07  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/02/19 16:58:31  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.3  1998/12/01 19:27:42  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.2  1998/09/11 21:15:11  ellsiepe
 * Einbindung der neuen Version Tcl/Tk 8.0.3 mit [incr Widgets] 3.0
 *
 * Revision 3.1  1998/01/13 21:35:23  ellsiepe
 * Verwendung von [incr Tcl] und [incr Tk] statt Tcl/Tk wegen Mega-Widgets
 * Unterstuetzung von Multi-Threading (ein Thread fuer GUI!) mit Queueing
 *
 * Revision 3.0  1997/08/27 16:51:56  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 1.2  1997/05/21  14:24:19  ellsiepe
 * Funktion TcltkMainLoop erhaelt Initialisierungs-Funktion als Parameter
 *
 * Revision 1.1  1997/05/21  13:30:12  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef TCLTK_H						/* include only once */
#define TCLTK_H

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define	DONT_USE_TCLTK
#ifdef	DONT_USE_TCLTK
#undef	USE_TCLTK
#else
#define USE_TCLTK
#endif

#ifndef USE_TCLTK		/**** Ab hier NUR OHNE TCL/TK ***************/

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define Tcl_Interp	void
#define TCL_OK		0

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef int   (*FAppInit)      (Tcl_Interp     *interp);

#endif	/* !USE_TCLTK */

#ifdef	USE_TCLTK		/**** Ab hier NUR MIT TCL/TK *****************/

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#undef	EXTERN
#define USE_PROTOTYPE
#include <itcl.h>			/* Tcl/Tk-Bibliotheks-Funktionen     */
#include <itk.h>			/* [incr Tcl] und [incr Tk]	     */
#undef	EXTERN
#undef	Complex
#undef	USE_PROTOTYPE

#include "global.h"

#ifndef EXTERN
#define EXTERN(type,func,args)	extern type func args
#endif

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef int   (*FAppInit)      (Tcl_Interp     *interp);

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( int,	TclTkMainLoop, (FAppInit	init,
				int		argc,
				char	       *argv[]));

EXTERN( void,	TclTkMessage,  (char	       *msg));
EXTERN( void,	TclTkStatus,   (TIndex		x,
				TIndex		y,
				char	       *msg));

EXTERN( void,	TclTkSetPrompt,(char	       *prompt));
EXTERN( void,	TclTkFlush,    (void));

EXTERN( void,	TclTkLinkVar,  (char	       *varName,
				Pointer		varData,
				int		varType));
EXTERN( void,	TclTkUpdtVar,  (char	       *varName));

#endif	/* USE_TCLTK */

#endif	/* TCLTK_H */

/*______________________________ End of File ________________________________*/
