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
 *	Module:		Main
 *	Description:	This is the header file for main.c.
 *
 *	File name:	$RCSfile: main.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/main.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: main.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.9  1999/02/19 16:58:11  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.8  1999/01/15 15:56:57  ellsiepe
 * Neue Funktionen PandasInit/PandasDone fuer Nutzung der PANDAS-Lib
 * durch beliebige Fremdprogramme, z.B. FEAP, LS-DYNA, ug, ...
 *
 * Revision 3.7  1999/01/15 15:17:44  ellsiepe
 * Neue Set-Macro-Typen MS_Estim und MS_Refine; korrekte Einbindung von
 * MS_Method, MS_Precond, MS_Solver, MS_Matrix in TMacroSetType
 *
 * Revision 3.6  1998/12/02 13:02:36  ellsiepe
 * - Vereinheitlichung von Kommando-Namen, z.T. Neuzuordnung
 * - Kommandos "quit" und "exit" funktionieren in jedem Untermenue
 * - Neues Untermenue PANDAS/PHYS> fuer Kommandos in Physik-Modulen
 *
 * Revision 3.5  1998/12/01 19:27:32  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.4  1998/09/11 14:45:50  ellsiepe
 * Neue Funktion MainInitExec fuer Aufruf in AppInitialize (Start-Scripten)
 *
 * Revision 3.3  1998/08/12 08:48:55  ellsiepe
 * Neuer Parameter "emergency" in MainDone zur Kennzeichnung von kill -TERM
 * Einbindung von Adaptivitaet mit Wiedervernetzung (Martin Ammann) -ALPHA-
 *
 * Revision 3.2  1998/06/04 15:10:05  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.1  1998/02/27 14:16:36  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.0  1997/08/27 16:51:51  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/05/21  13:37:26  ellsiepe
 * Neue Funktion MainArgs (Kommandozeile abarbeiten)
 * Einbindung von Tcl/Tk als User-Interface
 *
 * Revision 2.1  1997/04/15  20:58:42  ellsiepe
 * Ueberarbeitung der Module Main, DaeSolve und DaeLocal
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.6  1997/04/01  16:04:48  ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.5  1996/12/10 16:45:50  ellsiepe
 * Dummy-Routine MAIN__ fuer FORTRAN mit f2c-Uebersetzung (Linux)
 *
 * Revision 1.4  1996/07/30  20:59:00  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  19:01:04  ellsiepe
 * "Taufe"
 *
 * Revision 1.1  1996/02/15  21:31:41  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MAIN_H						/* include only once */
#define MAIN_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "daesolve.h"
#include "mesh.h"
#include <stdio.h>


/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define DONT_EXIT	-1			/* MainDone: Kein Abbruch    */

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread char		mainProgram_[MAX_FILENAME];
extern	__thread char		mainProblem_[MAX_FILENAME];
extern	__thread TDaeData	mainDaeData_;

extern	__thread TBool		mainEndAll_;
extern	__thread int		mainEndCode_;

extern	__thread TBool		stepRunning_;


/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*_____________ Initialisierung PANDAS _______________________________________*/

EXTERN( void,		MainMain,	(FAppInit	init,
					 int		argc,
					 char	       *argv[]));
EXTERN( void,		MainInit,	(void));
EXTERN( void,		MainInitExec,	(void));
EXTERN( void,		MainDone,	(TBool		emergency,
					 int		exitcode));

/*_____________ Initialisierung PANDAS-Lib-Nutzung fuer andere Programme _____*/

EXTERN( void,		PandasInit,	(void));
EXTERN( void,		PandasDone,	(int		exitcode));

/*_____________ Sonstige Funktionen im Main-Modul ____________________________*/

EXTERN( TBool,		MainSave,	(FILE	       *f,
					 TBool		binary,
					 TBool		mesh));
EXTERN( TBool,		MainLoad,	(FILE	       *f));

EXTERN( void,		MainOutput,	(char	       *format, ...));

EXTERN( void,		MainSetPrompt,	(char	       *prompt));
EXTERN( void,		MainLoop,	(void));
EXTERN( void,		WSI_MainLoop,	(void));		//WSI
EXTERN( void,		MainDisplay,	(void));
EXTERN( void,		MainOutParams,	(void));

EXTERN( void,		MainAllInit,	(PMesh		mesh));
EXTERN( void,		MainRenumber,	(PMesh		mesh));
EXTERN( void,		MainDaeConnect, (PMesh		mesh));
EXTERN( void,		MainDaeRestart, (PMesh		mesh,
					 TBool		hist,
					 TBool		zero));

/*_____________ Linux/f2c braucht ein Dummy-Hauptprogramm ____________________*/

#ifdef	linux
EXTERN( void,		MAIN__,		(int		argc,
					 char	       *argv[]));
#endif

#endif	/* MAIN_H */

/*______________________________ End of File ________________________________*/
