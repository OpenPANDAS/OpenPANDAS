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
 *	Module:		Macro
 *	Description:	This is the header file for macro.c.
 *
 *	File name:	$RCSfile: macro.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/macro.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: macro.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.8  1999/12/02 12:56:43  ellsiepe
 * Neuer Sub-Typ MS_Bound fuer set-Makro (-> pandas.c, Variable "bc")
 *
 * Revision 3.7  1999/02/19 16:58:08  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.6  1999/01/15 15:17:45  ellsiepe
 * Neue Set-Macro-Typen MS_Estim und MS_Refine; korrekte Einbindung von
 * MS_Method, MS_Precond, MS_Solver, MS_Matrix in TMacroSetType
 *
 * Revision 3.5  1998/12/02 13:02:37  ellsiepe
 * - Vereinheitlichung von Kommando-Namen, z.T. Neuzuordnung
 * - Kommandos "quit" und "exit" funktionieren in jedem Untermenue
 * - Neues Untermenue PANDAS/PHYS> fuer Kommandos in Physik-Modulen
 *
 * Revision 3.4  1998/12/01 19:27:31  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.3  1998/07/03 18:34:14  ellsiepe
 * Gitter-Generator fuer QUAD-Gitter als Submodul (wie Visualisierung)
 *
 * Revision 3.2  1997/12/22 13:04:25  ellsiepe
 * Kleine Schoenheitsreparaturen wegen Warnings von Linux gcc
 *
 * Revision 3.1  1997/12/20 18:37:02  ellsiepe
 * Multi-Threading Unterstuetzung mit Mutexen fuer kritische Bereiche
 *
 * Revision 3.0  1997/08/27 16:51:50  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/14  13:56:07  ellsiepe
 * Abspeichern/Laden aller "set"-Parameter mit MacroSave/MacroLoad
 *
 * Revision 2.1  1997/05/21  13:34:07  ellsiepe
 * Neue Funktion MacroRunArgs
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.6  1996/11/06  15:16:16  ellsiepe
 * Erweiterung auf mehrere Macro-Saetze, Funktionen MacroDefPrompt/MacroSwitch
 *
 * Revision 1.5  1996/07/30  16:10:29  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.4  1996/05/18  17:03:25  ellsiepe
 * Das Makro "MacroMessage" benutzt nun ErrorOutput, d.h. Ausgaben
 * erscheinen auch auf dem Bildschirm, wenn die Ausgabe abgeschaltet ist
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  19:00:00  ellsiepe
 * "Taufe"; neue Makros fuer main.c
 *
 * Revision 1.1  1996/02/15  21:31:41  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MACRO_H						/* include only once */
#define MACRO_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct _SubMacro	*PSubMacro;
typedef struct _Macro		*PMacro;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "error.h"
#include "threads.h"
#include "util.h"
#include "main.h"

#include <stdio.h>

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define		LEN_KEYWORD	16
#define		LEN_ALIAS	3
#define		SET_MACRO	1

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define MacroMessage(args)				\
  ErrorOutput("    "),					\
  ErrorOutput args ,					\
  ErrorOutput("\n")

#define MacroError(keyword, args)			\
  ErrorOutput("MAC(%12.12s:%4d) ", __FILE__, __LINE__), \
  ErrorOutput("Macro \"%s\": ", keyword),		\
  ErrorOutput args ,					\
  ErrorOutput("\n")

#ifdef	USE_THREADS
#define MacroLock()		MutexLock(&macroLock_)
#define MacroUnlock()		MutexUnlock(&macroLock_)
#else
#define MacroLock()		/* */
#define MacroUnlock()		/* */
#endif	/* USE_THREADS */

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Makro-Funktion ______________________________________________*/

typedef TBool (*FMacro)(TIndex	self,	/* Makro-Nummer			     */
			int	argc,	/* Makro-Argumentzahl		     */
			char   *argv[]);/* Makro-Argumente		     */

/*_____________ Makro-Modi __________________________________________________*/

typedef enum   _MacroMode
{
  MM_Default,				/* Standard-Modus		     */
  MM_Visual,				/* Visualisierungs-Modus	     */
  MM_Grid,				/* Gitter-Generierungs-Modus	     */
  MM_Mesh,				/* Netz-Generierungs-Modus	     */
  MM_Dae,				/* Modus fuer Loeser Zeitintegration */
  MM_Newton,				/* Modus fuer Newton-Loeser	     */
  MM_Linear,				/* Modus fuer lineraren Loeser	     */
  MM_Phys,				/* Modus fuer Elemente (Physik)	     */
  MM_Max

} TMacroMode;

/*_____________ SubMacro-Daten ______________________________________________*/

typedef struct _SubMacro
{
  TIndex	number;			/* Nummer des Sub-Makros	     */

  char		keyword[LEN_KEYWORD];	/* Schluesselwort		     */
  char	       *syntax;			/* Kurz-Syntax			     */
  char	       *help;			/* Kurz-Erklaerung		     */
  TBool		readonly;		/* Feld nicht aenderbar		     */
  Pointer	client;			/* Zeiger auf private Daten	     */
  Pointer	data;			/* Zeiger auf Datum		     */

} TSubMacro;

/*_____________ Makro-Daten _________________________________________________*/

typedef struct _Macro
{
  TIndex	number;			/* Nummer des Makros		     */

  char		keyword[LEN_KEYWORD];	/* Schluesselwort		     */
  char		alias[LEN_ALIAS];	/* Schluesselwort (Kurzform)	     */
  char	       *syntax;			/* Kurz-Syntax			     */
  char	       *help;			/* Kurz-Erklaerung		     */
  FMacro	run;			/* Makro-"RUN"-Funktion		     */

  TList		sub;			/* Liste der Sub-Makros		     */

} TMacro;

/*_____________ Typen fuer das "set"-Macro __________________________________*/

typedef enum
{
  MS_None,

  MS_Int,				/* Standard-Typen		     */
  MS_Long,
  MS_Float,
  MS_Double,
  MS_Bool,
  MS_String,

  MS_Method,				/* Spezial-Typen (siehe main.c)      */
  MS_Precond,
  MS_Solver,
  MS_Matrix,

  MS_Estim,				/* Spezial-Typen (siehe mesh.c)      */
  MS_Refine,

  MS_Bound,				/* Spezial-Typ   (siehe pandas.c)    */

  MS_Max

} TMacroSetType;

typedef TBool (*FMacroSet)     (char	       *arg,	/* String mit Daten  */
				TMacroSetType	type,	/* Typ	  der Daten  */
				Pointer		data);	/* Zeiger auf Datum  */

typedef void  (*FMacroShow)    (char	       *out,	/* String fuer Ausg. */
				TMacroSetType	type,	/* Typ	  der Daten  */
				Pointer		data);	/* Zeiger auf Datum  */

typedef TBool (*FMacroSave)    (FILE	       *f,	/* Datei  fuer Ausg. */
				Pointer		data,	/* Zeiger auf Datum  */
				TBool		binary);/* Binaer?	     */

typedef TBool (*FMacroLoad)    (FILE	       *f,	/* Datei  fuer Eing. */
				Pointer		data,	/* Zeiger auf Datum  */
				TBool		binary);/* Binaer?	     */

typedef struct _MacroSetClient
{
  TMacroSetType type;			/* Feld-Typ			     */
  FMacroSet	set;			/* Aenderungs-Funktion		     */
  FMacroShow	show;			/* Anzeige   -Funktion		     */
  FMacroSave	save;			/* Speicher  -Funktion		     */
  FMacroLoad	load;			/* Lade      -Funktion		     */

} TMacroSetClient, *PMacroSetClient;

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define MacroDefInt(keyword, help, readonly, data)		\
	MacroDefSub(SET_MACRO, keyword, "<int>", help,		\
		    readonly, &macroSet_[MS_Int], data)

#define MacroDefLong(keyword, help, readonly, data)		\
	MacroDefSub(SET_MACRO, keyword, "<long int>", help,	\
		    readonly, &macroSet_[MS_Long], data)

#define MacroDefFloat(keyword, help, readonly, data)		\
	MacroDefSub(SET_MACRO, keyword, "<float>", help,	\
		    readonly, &macroSet_[MS_Float], data)

#define MacroDefDouble(keyword, help, readonly, data)		\
	MacroDefSub(SET_MACRO, keyword, "<double>", help,	\
		    readonly, &macroSet_[MS_Double], data)

#define MacroDefBool(keyword, help, readonly, data)		\
	MacroDefSub(SET_MACRO, keyword, "<boolean>", help,	\
		    readonly, &macroSet_[MS_Bool], data)

#define MacroDefString(keyword, help, readonly, data)		\
	MacroDefSub(SET_MACRO, keyword, "<string>", help,	\
		    readonly, &macroSet_[MS_String], data)

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread TMacroSetClient macroSet_[(int)MS_Max]; /* Def. fuer das "set"-Macro */

#ifdef	USE_THREADS
extern	__thread TMutex		macroLock_;		/* Lock fuer Macro-Ausf.     */
#endif

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		MacroInit,	       (void));
EXTERN( void,		MacroDone,	       (void));

EXTERN( TBool,		MacroSave,	       (FILE	       *f,
						TBool		binary));
EXTERN( TBool,		MacroLoad,	       (FILE	       *f,
						TBool		binary));

EXTERN( void,		MacroLogOn,	       (char	       *filename));
EXTERN( void,		MacroLogOff,	       (void));

EXTERN( TMacroMode,	MacroGetMode,	       (void));
EXTERN( void,		MacroSetMode,	       (TMacroMode	set));

EXTERN( void,		MacroDefPrompt,        (TMacroMode	set,
						char	       *prompt));

EXTERN( TIndex,		MacroDefine,	       (char	       *keyword,
						char	       *alias,
						char	       *syntax,
						char	       *help,
						FMacro		run));

EXTERN( TIndex,		MacroDefSub,	       (TIndex		macro,
						char	       *keyword,
						char	       *syntax,
						char	       *help,
						TBool		readonly,
						Pointer		client,
						Pointer		data));

EXTERN( PSubMacro,	MacroGetSub,	       (TIndex		macro,
						char	       *keyword));

EXTERN( PMacro,		MacroGetByNumber,      (TIndex		macro));
EXTERN( PMacro,		MacroGetByKeyword,     (char	       *keyword,
						TBool		warning));

EXTERN( TBool,		MacroCheck,	       (TIndex		macro,
						int		argc,
						char	       *argv[],
						TCount		argc_min,
						TCount		argc_max));

EXTERN( void,		MacroRun,	       (char	       *command,
						TBool		log));
EXTERN( void,		MacroRunArgs,	       (int		argc,
						char	       *argv[],
						TBool		log));
EXTERN( void,		MacroRunFile,	       (FILE	       *file,
						TBool		log));
EXTERN( void,		MacroRunMode,	       (TMacroMode	mode,
						char	       *command,
						TBool		log));

#endif	/* MACRO_H */

/*______________________________ End of File ________________________________*/
