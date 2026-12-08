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
 *	Module:		Error
 *	Description:	This is the header file for error.c.
 *
 *	File name:	$RCSfile: error.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/error.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:03 $
 *
 *---------------------------------------------------------------------------*
 * $Log: error.h,v $
 * Revision 4.0  1999/12/22 11:37:03  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.7  1999/11/16 11:43:06  ellsiepe
 * Veraenderung der Fenstergroesse im CURSES-Modus moeglich
 * (ACHTUNG: Bug in ncurses-Library: neue Spaltenzahl --> core dump !!!)
 *
 * Revision 3.6  1999/11/15 16:28:41  ellsiepe
 * - ErrorInit gibt die Zeilenzahl des Terminals zurueck, dadurch Entkopplung
 *   der anderen PANDAS-Module von der CURSES/NCURSES-Bibliothek (-> MainInit)
 * - Generell Verwendung von NCURSES (GNU) statt CURSES (systemspezifisch)
 *   WICHTIG: Kombination mit GNU readline (s.u.) erfordert ncurses-5.0 !!!
 * - Verwendung von GNU readline zum Einlesen der Kommandozeile
 *   * Kommandozeile kann editiert werden (Cursor-Tasten "<-" und "->" etc.)
 *   * History-Funktion wie in bash/tcsh  (Cursor-Tasten "^" und "v")
 *
 * Revision 3.5  1999/02/19 16:57:51  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.4  1998/08/12 08:36:12  ellsiepe
 * - Abfangen des Signals TERM (kill -TERM ...) zum Speichern des Status
 *   (Setzen der Variablen errend_, die in main.c / MainLoop abgefragt wird)
 * - Neues Macro Message1 fuer Meldungen die IMMER angezeigt werden sollen
 *   (nicht abschaltbar mit "scrmsg off")
 * - Ueberarbeitung der CURSES-Bildschirmsteuerung (Geschwindigkeit!)
 *
 * Revision 3.3  1998/06/30 10:27:41  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.2  1998/02/23 15:37:50  eipper
 * Bildschirmposition fuer Randflaechen in 3d setzen
 *
 * Revision 3.1  1997/12/20 18:37:01  ellsiepe
 * Multi-Threading Unterstuetzung mit Mutexen fuer kritische Bereiche
 *
 * Revision 3.0  1997/08/27 16:51:47  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.4  1997/05/21  13:31:14  ellsiepe
 * Auswahl User-Interface ueber Variable errui_ (UI_Plain/UI_Curses/UI_TclTk)
 * Einbindung von Tcl/Tk als User-Interface
 *
 * Revision 2.3  1997/05/10  16:29:08  ellsiepe
 * Verfeinertes Debugging: Negativer Level fuer Element-Routinen
 *
 * Revision 2.2  1997/05/10  16:15:27  ellsiepe
 * Verfeinerung der Debug-Moeglichkeiten mit DebugLevel und Debug[1-9]
 *
 * Revision 2.1  1997/05/09  16:31:15  ellsiepe
 * Neues Macro DebugWarn() fuer Warnungen unter -DEBUG
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.13  1997/01/30  09:49:12	ellsiepe
 * Debug()-Meldungen nur an, wenn "debug_"-Flag gesetzt
 *
 * Revision 1.12  1996/11/06  11:22:20	ellsiepe
 * Neues Makro AssertFatal (wird auch ohne -DEBUG ausgefuehrt)
 *
 * Revision 1.11  1996/11/04  09:41:46	ellsiepe
 * Assert-Makro braucht #include <stdlib.h>
 *
 * Revision 1.10  1996/08/27  09:48:44	ellsiepe
 * Aenderungen fuer Lauffaehigkeit unter Linux
 *
 * Revision 1.9  1996/07/30  21:00:28  ellsiepe
 * Anzeige von Physik und Ansatz statt Bandbreite und Zeilenlaenge
 *
 * Revision 1.8  1996/07/30  16:03:38  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.7  1996/07/05  13:19:36  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.6  1996/06/28  18:50:11  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  18:55:21  ellsiepe
 * "Taufe"; Verwendung von curses f"ur Positionierung
 *
 * Revision 1.3  1996/02/15  21:32:23  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
 * Revision 1.2  1995/10/28  18:47:51  ellsiepe
 * erste funktionierende Version
 *
 * Revision 1.1  1995/06/14  16:34:00  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef ERROR_H						/* include only once */
#define ERROR_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "tcltk.h"

#ifdef	DONT_USE_CURSES
  #undef     USE_CURSES
#else
  #define    USE_CURSES
#endif

#ifdef	DONT_USE_READLINE
  #undef     USE_READLINE
#else
  #define    USE_READLINE
#endif

#include <stdlib.h>

#include "global.h"
#include "threads.h"

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*------------- Macros fuer Multi-Threading ---------------------------------*/

#ifdef	USE_THREADS
#define ErrorLock()		MutexLock(&errlock_)
#define ErrorUnlock()		MutexUnlock(&errlock_)
#else
#define ErrorLock()		/* */
#define ErrorUnlock()		/* */
#endif	/* USE_THREADS */

/*------------- Macros fuer Bildschirmausgabe (positions-orientiert) --------*/

/*
 * OutputXY:	Positionierung einer Meldung/Text bei (x,y) und Ausgabe+Flush
 * OutputNoXY:	Positionierung einer Meldung/Text bei (x,y) und Ausgabe
 */

#if	(defined(USE_CURSES) || defined(USE_TCLTK))

#ifdef	USE_THREADS
#define OutputXY(x,y,args)	\
  ErrorLock(),			\
  ErrorGotoXY(x,y),		\
  ErrorStatus args,		\
  ErrorFlush(),			\
  ErrorUnlock()
#define OutputNoXY(x,y,args)	\
  ErrorLock(),			\
  ErrorGotoXY(x,y),		\
  ErrorStatus args,		\
  ErrorUnlock()
#else	/* !USE_THREADS */
/*--- refresh whole window --------------------------------------------------*/
#define OutputXY(x,y,args)	ErrorGotoXY(x,y),ErrorStatus args,ErrorFlush()
/*--- refresh only current message ------------------------------------------*/
#define OutputNXY(x,y,args)	ErrorGotoXY(x,y),ErrorStatus args,refresh()
/*--- just write message (?) ------------------------------------------------*/
#define OutputNoXY(x,y,args)	ErrorGotoXY(x,y),ErrorStatus args
#endif	/* !USE_THREADS */

#else	/* !(USE_CURSES || USE_TCLTK) */

#define OutputXY(x,y,args)	/* */
#define OutputNoXY(x,y,args)	/* */

#endif	/* !(USE_CURSES || USE_TCLTK) */

/*------------- Macros fuer allgemeine Ausgaben (zeilen-orientiert) ---------*/

/*
 *
 * Message:	allgemeine Meldung, Programmablauf-Status
 * Message1:	allgemeine Meldung, Programmablauf-Status (immer ausgeben!)
 * Warning:	allgemeine Warnung, nicht so schlimm aber wichtig
 * Error:	allgemeiner Fehler, nicht fatal aber sehr wichtig
 * Fatal:	fataler Fehler, Programm muss abgebrochen werden
 * Return:	erwartete Bedingung, evtl. Funktionsabbruch
 * AssertFatal: erwartete Bedingung, evtl. Programmabbruch
 *
 * Assert:	erwartete Bedingung, evtl. Programmabbruch   (nur bei -DEBUG)
 * DebugLevel:	allgemeine Meldung, nur zu Debugging-Zwecken (debug_>=level)
 * DebugWarn:	allgemeine Warnung, nur zu Debugging-Zwecken
 * Debug?:	allgemeine Meldung, nur zu Debugging-Zwecken (debug_>=?)
 *
 */

#define Message(args)					\
  ErrorMessage("MSG(%12.12s:%4d) ", __FILE__, __LINE__),\
  ErrorMessage args ,					\
  ErrorMessage("\n")

#define Message1(args)					\
  ErrorOutput("MSG(%12.12s:%4d) ", __FILE__, __LINE__), \
  ErrorOutput args ,					\
  ErrorOutput("\n")

#define Error(args) 				   \
  ErrorOutput("ERR(%12.12s:%4d) ", __FILE__, __LINE__), \
  ErrorOutput args , 				   \
  ErrorOutput("\n"), 				   \
  ErrorFlush()

#define Warning(args)					\
  ErrorOutput("WAR(%12.12s:%4d) ", __FILE__, __LINE__), \
  ErrorOutput args ,					\
  ErrorOutput("\n"),					\
  ErrorFlush()						    

/* in case of Abaqus analysis, replace Fatal() by AbqFatal() 
 * in order to avoid unexpected Abaqus closure 
 */

  #define Fatal(args)  				   \
	ErrorOutput("FAT(%12.12s:%4d) ", __FILE__, __LINE__), \
	ErrorOutput args , 				   \
	ErrorOutput("\n"), 				   \
	ErrorFlush(),					   \
	ErrorDone(),					   \
	exit(EXIT_FAILURE)


#define Return(condition,message,result)		\
  if (!(condition))					\
  {							\
    Error(message);					\
    return result;					\
  }

#define AssertFatal(condition,message)			\
  if (!(condition))					\
    Fatal(message)

#ifdef	EBUG		/*--- Nur bei Uebersetzung mit -DEBUG ---------------*/
 #define DebugLevel(level,args)				\
  if (debug_ >= level)					\
  ErrorMessage("DBG(%12.12s:%4d) ", __FILE__, __LINE__),\
  ErrorMessage args ,					\
  ErrorMessage("\n")

 #define DebugLower(level,args)				\
  if (debug_ <= level)					\
  ErrorMessage("DBG(%12.12s:%4d) ", __FILE__, __LINE__),\
  ErrorMessage args ,					\
  ErrorMessage("\n")

 #define DebugWarn(args)					\
  ErrorOutput("DWA(%12.12s:%4d) ", __FILE__, __LINE__), \
  ErrorOutput args ,					\
  ErrorOutput("\n"),					\
  ErrorFlush()
 
 /* function Assert() is only activ in debug mode, 
  * in order to prevent slow-downs during computation
  * in non-debug version 
  */  
 #define Assert(condition,message)			\
  if (!(condition))					\
    Fatal(message)

#else	/* EBUG */

  #define DebugLevel(level, args)		/* */
  #define DebugLower(level, args)		/* */
  #define DebugWarn(args)			/* */

 /* function Assert() is only activ in debug mode, 
  * in order to prevent slow-downs during computation
  * in non-debug version 
  */  
  #define Assert(condition,message)	/* */

#endif	/* EBUG */	/*---------------------------------------------------*/

#define Debug1(args)	DebugLevel(1, args)
#define Debug2(args)	DebugLevel(2, args)
#define Debug3(args)	DebugLevel(3, args)
#define Debug4(args)	DebugLevel(4, args)
#define Debug5(args)	DebugLevel(5, args)
#define Debug6(args)	DebugLevel(6, args)
#define Debug7(args)	DebugLevel(7, args)
#define Debug8(args)	DebugLevel(8, args)
#define Debug9(args)	DebugLevel(9, args)

#define Debug(args)	Debug1(args)

#define DebugM1(args)	DebugLower(-1, args)
#define DebugM2(args)	DebugLower(-2, args)
#define DebugM3(args)	DebugLower(-3, args)
#define DebugM4(args)	DebugLower(-4, args)
#define DebugM5(args)	DebugLower(-5, args)
#define DebugM6(args)	DebugLower(-6, args)
#define DebugM7(args)	DebugLower(-7, args)
#define DebugM8(args)	DebugLower(-8, args)
#define DebugM9(args)	DebugLower(-9, args)

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

/*------------- Positionen auf dem Bildschirm -------------------------------*/

#define X_STATUS_TXT	 1
#define X_STATUS	(13 + X_STATUS_TXT)
#define Y_PROBLEM	 3
#define Y_PHYSICS	 4
#define Y_SHAPE		 5
#define Y_NODES		 6
#define Y_ELEMS		 7
#if	(DIM==2)
 #define Y_EDGES	 8
#else
 #define Y_SURFS	 8
#endif
#define Y_DOFS		 9
#define Y_ACTELEM	10
#define Y_CPUTIME	11

#define X_COUNTS_TXT	24
#define X_COUNTS	(13 + X_COUNTS_TXT)
#define Y_METHOD	 3
#define Y_SOLVER	 4
#define Y_STEPS		 5
#define Y_STAGE		 6
#define Y_NEWTON	 7
#define Y_JACEVS	 8
#define Y_FCNEVS	 9
#define Y_NS0SJS	10
#define Y_LOAD		11

#define X_VALUES_TXT	50
#define X_VALUES	(15 + X_VALUES_TXT)
#define Y_TIME		 3
#define Y_TEND		 4
#define Y_HMIN		 5
#define Y_H		 6
#define Y_HMAX		 7
#define Y_ERROR		 8
#define Y_CONVRATE	 9
#define Y_LOCRESID	10
#define Y_RESIDUAL	11

#define	Y_MAXSTATUS	11		/* MAX(Y_CPUTIME,Y_LOAD,Y_RESIDUAL)  */

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*------------- Moegliche User-Interfaces -----------------------------------*/

typedef enum   _ErrorUI
{
  UI_None,

  UI_Plain,				/* nur zeilenorientierte Ausgabe     */

#ifdef	USE_CURSES
  UI_Curses,				/* TERM-Ausgabe mit curses-Library   */
#endif

#ifdef	USE_TCLTK
  UI_TclTk,				/* DISPLAY-Ausgabe mit Tcl/Tk	     */
#endif

  UI_Max

} TErrorUI;

/*------------- Bildschirm-Initialisierungs-Funktion ------------------------*/

typedef	void	      (*FInitScreen) (TCount lines, TCount cols);

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

#ifdef	USE_CURSES
extern	__thread TBool		errmore_;	/* Flag    fuer "more?"		     */
extern	__thread TCount		errline_;	/* Zaehler fuer Zeilen (more)	     */
#endif

extern	__thread TBool		erridle_;	/* Flag fuer Programmzustand	     */
extern	__thread TBool		errbrk_;	/* Flag fuer SIGINT  (^C)	     */
extern	__thread TBool		errend_;	/* Flag fuer SIGTERM (Abbruch)	     */
extern	TErrorUI	errui_;		/* Welches User-Interface?	     */

#ifdef	USE_THREADS
extern	__thread TMutex		errlock_;	/* Mutex   fuer Ausgaben	     */
#endif

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,	ErrorInit,     (FInitScreen	initScreen));
EXTERN( void,	ErrorDone,     (void));

EXTERN( void,	ErrorLogOn,    (char	       *filename));
EXTERN( void,	ErrorLogOff,   (void));
EXTERN( void,	ErrorLogFlush, (void));

EXTERN( void,	ErrorMsgOn,    (void));
EXTERN( void,	ErrorMsgOff,   (void));
EXTERN( void,	ErrorMessage,  (char	       *format, ...));

EXTERN( void,	ErrorOutput,   (char	       *format, ...));

EXTERN( TBool,	ErrorInput,    (char	       *prompt,
				char	       *s,
				int		n));

EXTERN( void,	ErrorGotoXY,   (TIndex		x,
				TIndex		y));

EXTERN( void,	ErrorStatus,   (char	       *format, ...));

EXTERN( void,	ErrorFlush,    (void));

#endif	/* ERROR_H */

/*______________________________ End of File ________________________________*/
