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
 *	Description:	Macro language
 *
 *	File name:	$RCSfile: macro.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/macro.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: macro.c,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.14  1999/12/13 14:30:33  ellsiepe
 * Bug beim Update von set-Variablen im Tcl/Tk-Modus: bei Tcl_UpdateLinkedVar
 * auch den an die neue Struktur angepassten Variablen-Namen (Prefix) nehmen!
 *
 * Revision 3.13  1999/12/09 15:42:01  ellsiepe
 * Leerzeichen in Leerzeile in cmd-Datei fuehrte zu Absturz (Linux)
 *
 * Revision 3.12  1999/11/30 14:54:41  ellsiepe
 * Vorsilbe "App" in "Pandas" umgetauft (Pandas-Funktionsaufrufe aus Tcl)
 * Prompt-Verwaltung fuer neue Prompt-Struktur angepasst (DAE/LINEAR/...)
 * TCL-Variablen-Verwaltung fuer Variablen in "Unterverzeichnissen" von Pandas
 *
 * Revision 3.11  1999/02/19 16:58:08  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.10  1998/12/02 13:02:36  ellsiepe
 * - Vereinheitlichung von Kommando-Namen, z.T. Neuzuordnung
 * - Kommandos "quit" und "exit" funktionieren in jedem Untermenue
 * - Neues Untermenue PANDAS/PHYS> fuer Kommandos in Physik-Modulen
 *
 * Revision 3.9  1998/12/01 19:27:31  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.8  1998/09/14 18:45:56  ellsiepe
 * Bearbeitung von GCC-Warnungen
 *
 * Revision 3.7  1998/09/13 13:14:11  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
 * Revision 3.6  1998/08/12 08:47:43  ellsiepe
 * Neuer Parameter "emergency" in MainDone zur Kennzeichnung von kill -TERM
 *
 * Revision 3.5  1998/06/30 10:27:41  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.4  1998/02/20 15:13:17  ellsiepe
 * Kleine Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 3.3  1997/12/22 13:04:25  ellsiepe
 * Kleine Schoenheitsreparaturen wegen Warnings von Linux gcc
 *
 * Revision 3.2  1997/12/20 18:37:02  ellsiepe
 * Multi-Threading Unterstuetzung mit Mutexen fuer kritische Bereiche
 *
 * Revision 3.1  1997/10/06 16:16:05  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:05:06  ellsiepe
 * Speicherhaushalt: MacroDone gibt alle Macros und Benutzer-Macros frei
 *
 * Revision 3.0  1997/08/27 16:51:41  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.10  1997/08/27  16:49:26	ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.9  1997/08/14  13:56:07  ellsiepe
 * Abspeichern/Laden aller "set"-Parameter mit MacroSave/MacroLoad
 *
 * Revision 2.8  1997/08/14  08:06:36  ellsiepe
 * Neue Option "runq" beim Makro "user": ohne Ausgaben (quiet)
 * Bug in MacroCheck: Sowohl "keyword" als auch "alias" sind gueltig
 * Korrektur von GCC-Warnung in RunShow
 *
 * Revision 2.7  1997/06/16  12:11:59  ellsiepe
 * Typecasts mit const nicht auf SGI
 *
 * Revision 2.6  1997/06/15  17:15:51  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen (2)
 *
 * Revision 2.5  1997/06/15 16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.4  1997/05/21 13:34:07  ellsiepe
 * Einbindung von Tcl/Tk als User-Interface
 * Neue Funktion MacroRunArgs, Ueberarbeitung der Argument-Aufbereitung
 *
 * Revision 2.3  1997/05/09  16:30:19  ellsiepe
 * Verwendung von DebugWarn() bei Redefinition von Submacros
 *
 * Revision 2.2  1997/04/15  20:56:43  ellsiepe
 * Abbruch der Ausfuehrung einer Macro-Datei bei Ctrl-C (errbrk_)
 *
 * Revision 2.1  1997/04/14  19:19:05  ellsiepe
 * Bei Definition von Submacros pruefen, ob schon vorhanden (MacroDefSub)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.9  1997/02/28  15:43:58  ellsiepe
 * Fehler bei Ausgabe in RunUser/"run"
 *
 * Revision 1.8  1997/02/28  14:50:27  ellsiepe
 * Neues Macro "user" fuer benutzerdefinierte Macro-Folgen
 *
 * Revision 1.7  1996/11/07  16:00:03  ellsiepe
 * Kommentare am Zeilenende abschneiden
 *
 * Revision 1.6  1996/11/06  15:16:16  ellsiepe
 * Erweiterung auf mehrere Macro-Saetze, Funktionen MacroDefPrompt/MacroSwitch
 *
 * Revision 1.5  1996/07/30  16:10:29  ellsiepe
 * Kommentare / TABs
 * LCLint-Korrekturen
 * Neuer Variablen-Typ MS_Long fuer das "set"-Kommando
 *
 * Revision 1.4  1996/04/04  08:37:51  ellsiepe
 * lint cleanup
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  19:36:39  ellsiepe
 * "Taufe"; leicht veraenderte Ausgaben; neues Macro "logcmd"
 *
 * Revision 1.1  1996/02/15  21:21:15  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: macro.c,v 4.0 1999/12/22 11:37:05 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "macro.h"

#include "files.h"
#include "main.h"
#include "memory.h"
#include "text.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef struct _UserMacro	*PUserMacro;
typedef struct _UserMacro
{
  char		keyword[LEN_KEYWORD];
  PUserMacro	next;

  TCount	count;
  char	      **macro;

} TUserMacro;

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TBool		initialized = FALSE;		/* Initialisiert?    */
static	__thread FILE	       *logFile     = NULL;		/* Protokoll-Datei   */
static	__thread TMacroMode	macroLast   = MM_Default;	/* Letzter Modus     */
static	__thread TMacroMode	macroNow    = MM_Default;	/* Aktiver Modus     */
static	__thread TList		macroDef   [(int)MM_Max];	/* Macros	     */
static	__thread char		macroPrompt[(int)MM_Max][20];	/* Prompts	     */

static	__thread PUserMacro	userMacro   = NULL;		/* Benutzer-Macros   */

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#ifdef	USE_THREADS
#define IsStepThread()	ThreadEqual(ThreadSelf(), stepThread_)
#else
#define IsStepThread()	TRUE
#endif

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

EXTERN( void,	MainSetPrompt, (char *prompt));

/*===========================================================================*\
 *------------- Static Functions (shorties) ---------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
static	int	CompareNumber(const void *key, const void *data)
{
  if (((PMacro)key)->number == ((PMacro)data)->number)
    return 0;
  else
    return 1;
}

/*---------------------------------------------------------------------------*/
static	int	CompareKey(const void *key, const void *data)
{
  return strcasecmp(((PMacro)key )->keyword,
		    ((PMacro)data)->keyword);
}

/*---------------------------------------------------------------------------*/
static	int	CompareKeyAndAlias(const void *key, const void *data)
{
  if (strcasecmp(((PMacro)key )->keyword,
		 ((PMacro)data)->keyword) == 0
   || strcasecmp(((PMacro)key )->keyword,
		 ((PMacro)data)->alias	) == 0)
    return 0;
  else
    return 1;
}

/*---------------------------------------------------------------------------*/
static	int	CompareSubKey(const void *key, const void *data)
{
  return strcasecmp(((PSubMacro)key )->keyword,
		    ((PSubMacro)data)->keyword);
}

/*---------------------------------------------------------------------------*/
static	TBool	SetBool(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  int		i;

  Assert((type == MS_Bool), (TXT("INTERNAL ERROR: wrong data type")));

  if	  (sscanf(arg, "%d" , &i) == 1)
    *((TBool *) data) = i;
  else if (toupper(arg[0]) == 'T')
    *((TBool *) data) = TRUE;
  else if (toupper(arg[0]) == 'F')
    *((TBool *) data) = FALSE;
  else
    ok = FALSE;

  return ok;
}

static	void	ShowBool(char *out, TMacroSetType type, Pointer data)
{
  Assert((type == MS_Bool), (TXT("INTERNAL ERROR: wrong data type")));
  if (*((TBool *) data))
    sprintf(out, "%16s", "TRUE");
  else
    sprintf(out, "%16s", "FALSE");
}

static	TBool	SaveBool(FILE *f, Pointer data, TBool binary)
{
  TIndex	index = *((TBool *) data);
  return FileSaveIndex(f, &index, 1, binary);
}

static	TBool	LoadBool(FILE *f, Pointer data, TBool binary)
{
  TIndex	index;
  TBool		ok;

  if ((ok = FileLoadIndex(f, &index, 1, binary)))
    *((TBool *) data) = index;

  return ok;
}

/*---------------------------------------------------------------------------*/
static	TBool	SetInt(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  int		i;

  Assert((type == MS_Int), (TXT("INTERNAL ERROR: wrong data type")));

  if (sscanf(arg, "%d" , &i) == 1)
    *((int *) data) = i;
  else
    ok = FALSE;

  return ok;
}

static	void	ShowInt(char *out, TMacroSetType type, Pointer data)
{
  Assert((type == MS_Int), (TXT("INTERNAL ERROR: wrong data type")));
  sprintf(out, "%16d", *((int *)data));
}

static	TBool	SaveInt(FILE *f, Pointer data, TBool binary)
{
  TIndex	index = *((int *) data);
  return FileSaveIndex(f, &index, 1, binary);
}

static	TBool	LoadInt(FILE *f, Pointer data, TBool binary)
{
  TIndex	index;
  TBool		ok;

  if ((ok = FileLoadIndex(f, &index, 1, binary)))
    *((int *) data) = index;

  return ok;
}

/*---------------------------------------------------------------------------*/
static	TBool	SetLong(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  long		l;

  Assert((type == MS_Long), (TXT("INTERNAL ERROR: wrong data type")));

  if (sscanf(arg, "%ld", &l) == 1)
    *((long *) data) = l;
  else
    ok = FALSE;

  return ok;
}

static	void	ShowLong(char *out, TMacroSetType type, Pointer data)
{
  Assert((type == MS_Long), (TXT("INTERNAL ERROR: wrong data type")));
  sprintf(out, "%16ld", *((long *)data));
}

static	TBool	SaveLong(FILE *f, Pointer data, TBool binary)
{
  TIndex	index = *((long *) data);
  return FileSaveIndex(f, &index, 1, binary);
}

static	TBool	LoadLong(FILE *f, Pointer data, TBool binary)
{
  TIndex	index;
  TBool		ok;

  if ((ok = FileLoadIndex(f, &index, 1, binary)))
    *((long *) data) = index;

  return ok;
}

/*---------------------------------------------------------------------------*/
static	TBool	SetFloat(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  float		f;

  Assert((type == MS_Float), (TXT("INTERNAL ERROR: wrong data type")));

  if (sscanf(arg, "%f" , &f) == 1)
    *((float *) data) = f;
  else
    ok = FALSE;

  return ok;
}

static	void	ShowFloat(char *out, TMacroSetType type, Pointer data)
{
  Assert((type == MS_Float), (TXT("INTERNAL ERROR: wrong data type")));
  sprintf(out, "%16.9G", *((float *)data));
}

static	TBool	SaveFloat(FILE *f, Pointer data, TBool binary)
{
  TValue	value = *((float *) data);
  return FileSaveValue(f, &value, 1, binary);
}

static	TBool	LoadFloat(FILE *f, Pointer data, TBool binary)
{
  TValue	value;
  TBool		ok;

  if ((ok = FileLoadValue(f, &value, 1, binary)))
    *((float *) data) = value;

  return ok;
}

/*---------------------------------------------------------------------------*/
static	TBool	SetDouble(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  double	f;

  Assert((type == MS_Double), (TXT("INTERNAL ERROR: wrong data type")));

  if (sscanf(arg, "%lf" , &f) == 1)
    *((double *) data) = f;
  else
    ok = FALSE;

  return ok;
}

static	void	ShowDouble(char *out, TMacroSetType type, Pointer data)
{
  Assert((type == MS_Double), (TXT("INTERNAL ERROR: wrong data type")));
  sprintf(out, "%16.9G", *((double *)data));
}

static	TBool	SaveDouble(FILE *f, Pointer data, TBool binary)
{
  TValue	value = *((double *) data);
  return FileSaveValue(f, &value, 1, binary);
}

static	TBool	LoadDouble(FILE *f, Pointer data, TBool binary)
{
  TValue	value;
  TBool		ok;

  if ((ok = FileLoadValue(f, &value, 1, binary)))
    *((double *) data) = value;

  return ok;
}

/*---------------------------------------------------------------------------*/
static	TBool	SetString(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  PChar		s;

  Assert((type == MS_String), (TXT("INTERNAL ERROR: wrong data type")));

  Allocate((*((char **)data)), char, 15);
  s = *((char **)data);
  strncpy(s, arg, 14);
  s[14] = '\0';

  return ok;
}

static	void	ShowString(char *out, TMacroSetType type, Pointer data)
{
  Assert((type == MS_String), (TXT("INTERNAL ERROR: wrong data type")));
  sprintf(out+20, "\"%s\"", *((char **)data));
  sprintf(out, "%16s", out+20);
}

static	TBool	SaveString(FILE *f, Pointer data, TBool binary)
{
  PChar		s;
  char		buf[20];

  s = *((char **)data);
  strncpy(buf, s, 14);
  buf[14] = '\0';

  return FileSaveString(f, buf, 15, binary);
}

static	TBool	LoadString(FILE *f, Pointer data, TBool binary)
{
  TBool		ok;
  PChar		s;
  char		buf[20];

  if ((ok = FileLoadString(f, buf, 15, binary)))
  {
    Allocate((*((char **)data)), char, 14);
    s = *((char **)data);
    strncpy(s, buf, 14);
    s[14] = '\0';
  }

  return ok;
}

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread TMacroSetClient macroSet_[(int)MS_Max] =	/* Def. fuer das "set"-Macro */
		{{MS_None  , NULL     , NULL	  , NULL      , NULL	  },
		 {MS_Int   , SetInt   , ShowInt   , SaveInt   , LoadInt   },
		 {MS_Long  , SetLong  , ShowLong  , SaveLong  , LoadLong  },
		 {MS_Float , SetFloat , ShowFloat , SaveFloat , LoadFloat },
		 {MS_Double, SetDouble, ShowDouble, SaveDouble, LoadDouble},
		 {MS_Bool  , SetBool  , ShowBool  , SaveBool  , LoadBool  },
		 {MS_String, SetString, ShowString, SaveString, LoadString}};

#ifdef	USE_THREADS
__thread TMutex		macroLock_;
#endif

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

static	void	ShowValue(
PSubMacro	sub)
{
  PMacroSetClient	client = (PMacroSetClient)sub->client;
  char		out[80];

  client->show(out, client->type, sub->data);
  MacroMessage(("%-9s = %s", sub->keyword, out));
}

#ifdef	USE_TCLTK
static	void	BuildTclTkVarname(
TMacroMode	mode,
PSubMacro	sub,
char	       *varname)
{
  char	       *s;

  s = varname;
  switch (mode)
  {
    case MM_Visual : s += sprintf(varname, "vis_");	break;
    case MM_Grid   : s += sprintf(varname, "grid_");	break;
    case MM_Mesh   : s += sprintf(varname, "mesh_");	break;
    case MM_Dae    : s += sprintf(varname, "dae_");	break;
    case MM_Newton : s += sprintf(varname, "newton_");	break;
    case MM_Linear : s += sprintf(varname, "linear_");	break;
    case MM_Phys   : s += sprintf(varname, "phys_");	break;

    case MM_Default:					break;
    default:	  					break;
  }
  sprintf(s, "%s", sub->keyword);
}
#endif

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "set"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunSet(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacroSetClient	client;
  PMacro	macro;
  PSubMacro	sub;

  if (MacroCheck(self, argc, argv, 3, 3))
  {
    if ((sub = MacroGetSub(self, argv[1])) != NULL)
    {
      client = (PMacroSetClient)sub->client;
      macro  = MacroGetByNumber(self);

      if (sub->readonly)
	MacroMessage((TXT("Assignment to \"%s\" is not allowed"),
				sub->keyword));
      else
	if (!client->set(argv[2], client->type, sub->data))
	{
	  MacroMessage((TXT("Error during assignment to \"%s\""),
				sub->keyword));
	  MacroMessage((TXT("Syntax: %s %s %s"),
				macro->keyword, sub->keyword, sub->syntax));
	}

#ifdef	USE_TCLTK
	else if (errui_ == UI_TclTk)
	{
          char	varname[1024];

	  BuildTclTkVarname(macroNow, sub, varname);
	  TclTkUpdtVar(varname);
	}
#endif

      ShowValue(sub);
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "show"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunShow(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  PSubMacro	sub;

  if (MacroCheck(self, argc, argv, 1, 2))
  {
#ifdef	USE_CURSES
    errmore_ = TRUE;
    errline_ = 0;
#endif

    if (argc == 1 || (strcasecmp(argv[1], "all") == 0))
    {
      macro = MacroGetByNumber(SET_MACRO);
      if (ListSize(&macro->sub) > 0)
      {
	MacroMessage((TXT("List of parameters:")));
	ListEACH(&macro->sub, TSubMacro, sub)
	  ShowValue(sub);
	ListNEXT
      }
    }
    else if ((sub = MacroGetSub(SET_MACRO, argv[1])) != NULL)
    {
      ShowValue(sub);
    }

#ifdef	USE_CURSES
    errmore_ = FALSE;
#endif
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "help"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunHelp(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  PSubMacro	sub;

  if (MacroCheck(self, argc, argv, 1, 3))
  {
#ifdef	USE_CURSES
    errmore_ = TRUE;
    errline_ = 0;
#endif

    if (argc == 1 || (argc >= 2 && strcasecmp(argv[1], "all") == 0))
    {
      MacroMessage((TXT("List of commands (shortcuts):")));
      ListEACH(&macroDef[macroNow], TMacro, macro)
	if (strlen(macro->alias))
	  MacroMessage(("%-7s (%-2s) - %s", macro->keyword, macro->alias,
							    macro->help));
	else
	  MacroMessage(("%-8s     - %s"   , macro->keyword, macro->help));
      ListNEXT
    }
    else if (argc == 2)
    {
      if ((macro = MacroGetByKeyword(argv[1], TRUE)) != NULL)
      {
	if (strlen(macro->alias))
	  MacroMessage(("%-7s (%-2s) - %s", macro->keyword, macro->alias,
							    macro->help));
	else
	  MacroMessage(("%-8s     - %s"   , macro->keyword, macro->help));
	MacroMessage((TXT("Syntax: %s %s")  , macro->keyword, macro->syntax));

	if (ListSize(&macro->sub) > 0)
	{
	  if (macro->number == SET_MACRO)
	    MacroMessage((TXT("List of parameters:")));
	  else
	    MacroMessage((TXT("List of subcommands:")));

	  ListEACH(&macro->sub, TSubMacro, sub)
	    MacroMessage(("    %-8s - %s", sub->keyword, sub->help));
	  ListNEXT
	}
      }
    }
    else
    {
      if ((macro = MacroGetByKeyword(argv[1], TRUE)) != NULL)
      {
	if ((sub = MacroGetSub(macro->number, argv[2])) != NULL)
	{
	  MacroMessage(("%s %-8s - %s"	  , macro->keyword,
					    sub->keyword, sub->help));
	  MacroMessage((TXT("Syntax: %s %s %s"),
				macro->keyword, sub->keyword, sub->syntax));
	}
      }
    }

#ifdef	USE_CURSES
    errmore_ = FALSE;
#endif
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "user"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunUser(
TIndex		self,
int		argc,
char	       *argv[])
{
  PUserMacro	user;
  TBool		log = TRUE;
  char		this[256];
  char	       *r;
  char	       *s;
  char	       *t;
  TIndex	i, m;
  TBool		quiet;

  if (MacroCheck(self, argc, argv, 3, 100))
  {
    PMacro	macro = MacroGetByNumber(self);

    /*=======================================================================*\
     * 1. User-Macro definieren						     *
    \*=======================================================================*/
    if	    (strcasecmp(argv[1], "def") == 0 && argc >= 4)
    {
      /*___ User-Macro suchen _______________________________________________*/

      user = userMacro;
      while (user != NULL && strcasecmp(user->keyword, argv[2]) != 0)
	user = user->next;

      /*___ Pruefen, ob Macro schon vorhanden _______________________________*/

      if (user != NULL)
	MacroError(macro->keyword,
		   (TXT("User command \"%s\" is already defined"), argv[2]));
      else
      {
	/*___ User-Macro neu anlegen und in die Liste einhaengen ____________*/

	AllocNew(user, TUserMacro, 1);
	user->next = userMacro;
	userMacro  = user;

	/*___ Keyword merken ________________________________________________*/

	strncpy(user->keyword, argv[2], LEN_KEYWORD);

	/*___ Anzahl der Sub-Macros zaehlen (durch ';' begrenzt) ____________*/

	user->count = 0;
	for (i=3 ; i<argc ; i++)
	{
	  s = argv[i];
	  while ((s = strchr(s, ';')) != NULL)
	    user->count++, s++;
	}
	user->count++;

	/*___ String-Pointer anlegen ________________________________________*/

	AllocNew(user->macro, char *, user->count);

	/*___ Sub-Macros zusammenstellen ____________________________________*/

	m = 0;
	t = this;
	for (i=3 ; i<argc ; i++)
	{
	  s = argv[i];
	  while (s != NULL)
	  {
	    while (*s == ' ' || *s == '\t') s++;
	    r = strchr(s, ';');
	    if (r == NULL)
	    {
	      t += sprintf(t, "%s ", s);
	      s  = r;
	    }
	    else
	    {
	      *r = '\0'; t += sprintf(t, "%s ", s); *r = ';';
	      t = this; while (*t == ' ' || *t == '\t') t++;
	      AllocNew(user->macro[m], char, strlen(t)+1);
	      strcpy(user->macro[m++], t);
	      t  = this;
	      s  = r+1;
	    }
	  }
	}

	if (m < user->count && user->macro[m] == NULL)
	{
	  t = this; while (*t == ' ' || *t == '\t') t++;
	  AllocNew(user->macro[m], char, strlen(t)+1);
	  strcpy(user->macro[m++], t);
	}

	/*___ Anzeigen der Definition _______________________________________*/

	sprintf(this, "user show %s", argv[2]);
	MacroRun(this, FALSE);
      }
    }

    /*=======================================================================*\
     * 2. User-Macro anzeigen						     *
    \*=======================================================================*/
    else if (strcasecmp(argv[1], "show") == 0)
    {
      /*___ User-Macro suchen _______________________________________________*/

      user = userMacro;
      while (user != NULL && strcasecmp(user->keyword, argv[2]) != 0)
	user = user->next;

      /*___ Pruefen, ob Macro schon vorhanden _______________________________*/

      if (user == NULL)
	MacroError(macro->keyword,
		   (TXT("User command \"%s\" is not defined"), argv[2]));
      else
      {
	MacroMessage((TXT("User command \"%s\":"), argv[2]));
	for (m=0 ; m<user->count ; m++)
	  MacroMessage(("%s", user->macro[m]));
      }
    }

    /*=======================================================================*\
     * 3. User-Macro ausfuehren						     *
    \*=======================================================================*/
    else if (strcasecmp(argv[1], "run" ) == 0
	  || strcasecmp(argv[1], "r"   ) == 0
	  || strcasecmp(argv[1], "runq") == 0)
    {
      quiet = (strcasecmp(argv[1], "runq") == 0);

      /*___ User-Macro suchen _______________________________________________*/

      user = userMacro;
      while (user != NULL && strcasecmp(user->keyword, argv[2]) != 0)
	user = user->next;

      /*___ Pruefen, ob Macro schon vorhanden _______________________________*/

      if (user == NULL)
      {
	if (!quiet)
	  MacroError(macro->keyword,
		     (TXT("User command \"%s\" is not defined"), argv[2]));
      }
      else
      {
	for (m=0 ; m<user->count ; m++)
	{
	  if (!quiet)
	    MacroMessage((TXT("User command \"%s(%d)\": %s"),
			  argv[2], m+1, user->macro[m]));
	  MacroRun(user->macro[m], log);
	}
      }

      log = FALSE;
    }

    /*=======================================================================*\
     * 4. User-Macro loeschen						     *
    \*=======================================================================*/
    else if (strcasecmp(argv[1], "del") == 0)
    {
      PUserMacro	last;

      /*___ User-Macro suchen _______________________________________________*/

      last = NULL;
      user = userMacro;
      while (user != NULL && strcasecmp(user->keyword, argv[2]) != 0)
      {
	last = user;
	user = user->next;
      }

      /*___ Pruefen, ob Macro schon vorhanden _______________________________*/

      if (user == NULL)
	MacroError(macro->keyword,
		   (TXT("User command \"%s\" is not defined"), argv[2]));
      else
      {
	MacroMessage((TXT("User command \"%s\" has been deleted"),
			user->keyword));

	if (last == NULL)
	  userMacro  = user->next;
	else
	  last->next = user->next;

	for (m=0 ; m<user->count ; m++)
	  Free(user->macro[m]);
	Free(user->macro);
	Free(user);
      }
    }
    else
    {
      MacroError(macro->keyword, (TXT("Bad call")));
      log = FALSE;
    }
  }

  return log;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "run"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunRun(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  FILE	       *file;
  TBool		pipe;

  if (MacroCheck(self, argc, argv, 2, 2))
  {
    macro = MacroGetByNumber(self);

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    if ((file = FileOpenRead(argv[1], &pipe)) == NULL)
    {
      MacroError(macro->keyword,
		 ("Kann Datei \"%s\" nicht oeffnen (Fehler: %s)",
		  fileErrorName_, fileErrorText_[fileErrorCode_]));
      return FALSE;
    }

    MacroRunFile(file, TRUE);
    FileClose(file, pipe);

    if (errbrk_)
    {
      MacroMessage((">>> Ctrl-C ==> Ausfuehrung abgebrochen: \"run %s\" <<<",
		    argv[1]));
    }
  }

  return FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "quit"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunQuit(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 1, 1))
  {
    MacroMessage((">>> PROGRAMMABBRUCH <<<"));
    MainOutput("#\n#\n# PROGRAMMABBRUCH durch den Benutzer (quit)\n");
    MainOutParams();

    mainEndAll_ = TRUE;
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "exit"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunExit(
TIndex		self,
int		argc,
char	       *argv[])
{
  char		cmd[256];

  if (MacroCheck(self, argc, argv, 1, 1))
  {
    MacroMessage((">>> Programmende <<<"));
    MainOutput("#\n#\n# PROGRAMMENDE mit Abspeichern des Status (exit)\n");
    MainOutParams();
    sprintf(cmd, "save %s.state binary mesh", mainProblem_);
    MacroRunMode(MM_Default, cmd, TRUE);

    mainEndAll_ = TRUE;
  }

  return TRUE;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Macro-Modul initialisieren				     *
\*---------------------------------------------------------------------------*/
void		MacroInit()
{
  char		prompt[20];

  if (!initialized)
  {
    initialized = TRUE;

#ifdef	USE_THREADS
    MutexInit(&macroLock_, NULL);
#endif

    /*___ Initialisiere alle Macro-Saetze und definiere Standard-Macros _____*/

    for (macroNow=MM_Default ; macroNow<MM_Max ; macroNow++)
    {
      ListNew(&macroDef[macroNow]);
      sprintf(prompt, TXT("Command/Set%d> "), macroNow);
      MacroDefPrompt(macroNow, prompt);

      MacroDefine("set", "s",
		  "<parameter> <value>",
		  TXT("Set parameter value"),
		  RunSet);

      MacroDefine("show", "sh",
		  "[<parameter>|\"all\"]",
		  TXT("Show parameter value(s)"),
		  RunShow);

      MacroDefine("help", "?",
		  "[<macro> [<submacro>]|\"all\"]",
		  TXT("Show help about command(s)"),
		  RunHelp);

      MacroDefine("user", "u",
		  "def|show|run|r|runq|del <name> <macro_1> [; <macro_n> ...]",
		  TXT("Define/show/run/delete user-defined commands"),
		  RunUser);

      MacroDefine("run", "",
		  "<filename>",
		  TXT("Run commands from an ASCII file"),
		  RunRun);

      MacroDefine("quit", "q",
		  "",
		  TXT("Leave program (abort)"),
		  RunQuit);

      MacroDefine("exit", "x",
		  "",
		  TXT("Leave program (state is saved)"),
		  RunExit);
    }

    /*___ Setze den aktiven Macro-Satz ______________________________________*/

    MacroDefPrompt(MM_Default, TXT("PANDAS> "));
    MacroSetMode(MM_Default);
  }
}

/*---------------------------------------------------------------------------*\
 *		Macro-Modul schliessen					     *
\*---------------------------------------------------------------------------*/
void		MacroDone()
{
  PUserMacro	user, next;
  TIndex	m;

  /*___ Logging ausschalten _________________________________________________*/

  MacroLogOff();

  /*___ Alle Macro-Definitionen freigeben ___________________________________*/

  for (macroNow=MM_Default ; macroNow<MM_Max ; macroNow++)
  {
    ListEACH(&macroDef[macroNow], TMacro, macro)

      /*___ Speicher der Texte freigeben ____________________________________*/

      Free(macro->syntax);
      Free(macro->help);

      /*___ Alle Submacros freigeben ________________________________________*/

      ListEACH(&macro->sub, TSubMacro, subMacro)

	Free(subMacro->syntax);
	Free(subMacro->help);

	/*___ Strings freigeben _____________________________________________*/

	if (macro->number == SET_MACRO
	 && ((PMacroSetClient)subMacro->client)->type == MS_String)
	  Free((*((char **)subMacro->data)));

      ListNEXT
      ListFree(&macro->sub);

    ListNEXT
    ListFree(&macroDef[macroNow]);
  }

  /*___ Alle Benutzer-Macros freigeben ______________________________________*/

  user = userMacro;
  while (user != NULL)
  {
    next = user->next;
    for (m=0 ; m<user->count ; m++)
      Free(user->macro[m]);
    Free(user->macro);
    Free(user);
    user = next;
  }
  userMacro = NULL;

#ifdef	USE_THREADS
  MutexDestroy(&macroLock_);
#endif
}

/*---------------------------------------------------------------------------*\
 *		Macros abspeichern					     *
\*---------------------------------------------------------------------------*/
TBool		MacroSave(
FILE	       *f,
TBool		binary)
{
  TMacroMode		last;
  PMacro		macro;
  PMacroSetClient	client;
  TBool			ok = TRUE;

  MacroLock();
  last = macroNow;
  for (macroNow=MM_Default ; macroNow<MM_Max ; macroNow++)
  {
    macro = MacroGetByNumber(SET_MACRO);
    if (ListSize(&macro->sub) > 0)
    {
      /*___ Alle "set"-Macros durchgehen ____________________________________*/

      ListEACH(&macro->sub, TSubMacro, sub)

	/*___ Macro-Name speichern __________________________________________*/

	ok = ok && FileSaveString(f, sub->keyword, LEN_KEYWORD, binary);

	/*___ Macro-Daten speichern _________________________________________*/

	client = (PMacroSetClient)sub->client;
	ok = ok && client->save(f, sub->data, binary);

      ListNEXT
    }
  }
  macroNow = last;
  MacroUnlock();

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Macros laden						     *
\*---------------------------------------------------------------------------*/
TBool		MacroLoad(
FILE	       *f,
TBool		binary)
{
  TMacroMode		last;
  PMacro		macro;
  PMacroSetClient	client;
  char			keyword[LEN_KEYWORD];
  TBool			ok = TRUE;

  MacroLock();
  last = macroNow;
  for (macroNow=MM_Default ; macroNow<MM_Max ; macroNow++)
  {
    macro = MacroGetByNumber(SET_MACRO);
    if (ListSize(&macro->sub) > 0)
    {
      /*___ Alle "set"-Macros durchgehen ____________________________________*/

      ListEACH(&macro->sub, TSubMacro, sub)

	/*___ Macro-Name laden und vergleichen ______________________________*/

	ok = ok && FileLoadString(f, keyword, LEN_KEYWORD, binary)
		&& (strcasecmp(keyword, sub->keyword) == 0);

	/*___ Macro-Daten laden _____________________________________________*/

	client = (PMacroSetClient)sub->client;
	ok = ok && client->load(f, sub->data, binary);

      ListNEXT
    }
  }
  macroNow = last;
  MacroUnlock();

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Macro-Logging anschalten				     *
\*---------------------------------------------------------------------------*/
void		MacroLogOn(
char	       *name)
{
  MacroLogOff();

  if ((logFile = fopen(name, "w")) == NULL)
    Error((TXT("Error writing log file \"%s\""), name));
  else
    Message((TXT("Commands are logged to file \"%s\""), name));
}

/*---------------------------------------------------------------------------*\
 *		Macro-Logging ausschalten				     *
\*---------------------------------------------------------------------------*/
void		MacroLogOff()
{
  if (logFile != NULL)
  {
    Message((TXT("Commands are not logged anymore")));
    fclose(logFile);
    logFile = NULL;
  }
}

/*---------------------------------------------------------------------------*\
 *		Macro-Modus umschalten					     *
\*---------------------------------------------------------------------------*/
void		MacroSetMode(
TMacroMode	set)
{
  AssertFatal((set<MM_Max), (TXT("macro set %d not valid"), set));

  MacroLock();
  macroNow = macroLast = set;
  MainSetPrompt(macroPrompt[macroNow]);
  MacroUnlock();
}

/*---------------------------------------------------------------------------*\
 *		Macro-Modus abfragen					     *
\*---------------------------------------------------------------------------*/
TMacroMode	MacroGetMode(void)
{
  return macroNow;
}

/*---------------------------------------------------------------------------*\
 *		Macro-Prompt definieren					     *
\*---------------------------------------------------------------------------*/
void		MacroDefPrompt(
TMacroMode	set,
char	       *prompt)
{
  AssertFatal((set<MM_Max), (TXT("macro set %d not valid"), set));

  strncpy(macroPrompt[set], prompt, sizeof(macroPrompt[set]));
}

/*---------------------------------------------------------------------------*\
 *		Macro definieren					     *
\*---------------------------------------------------------------------------*/
TIndex		MacroDefine(
char	       *keyword,
char	       *alias,
char	       *syntax,
char	       *help,
FMacro		run)
{
  PListItem	item;
  PMacro	macro;

  Assert((strlen(keyword) > 0), (TXT("macro name must be given")));

  if (			    MacroGetByKeyword(keyword, FALSE) != NULL
   || (strlen(alias) > 0 && MacroGetByKeyword(alias  , FALSE) != NULL))
  {
    Error((TXT("Command \"%s\" or alias \"%s\" is already defined!"),
	  keyword, alias));
    return -1;
  }

  item	= ListItemNew(sizeof(TMacro));
  macro = ListData(item, TMacro);

  AllocNew(macro->syntax , char   , strlen(syntax) + 1);
  AllocNew(macro->help	 , char   , strlen(help)   + 1);

  strncpy( macro->keyword, keyword, LEN_KEYWORD);
	   macro->keyword[LEN_KEYWORD-1] = '\0';
  strncpy( macro->alias  , alias  , LEN_ALIAS);
	   macro->alias  [LEN_ALIAS  -1] = '\0';
  strncpy( macro->syntax , syntax , strlen(syntax) + 1);
  strncpy( macro->help	 , help   , strlen(help)   + 1);
	   macro->run	 = run;
  ListNew(&macro->sub);

  ListItemInsert(&macroDef[macroNow], item, CompareKey);
  macro->number = ListSize(&macroDef[macroNow]);

  return macro->number;
}

/*---------------------------------------------------------------------------*\
 *		Sub-Macro definieren					     *
\*---------------------------------------------------------------------------*/
TIndex		MacroDefSub(
TIndex		number,
char	       *keyword,
char	       *syntax,
char	       *help,
TBool		readonly,
Pointer		client,
Pointer		data)
{
  PListItem	item;
  PMacro	macro;
  TSubMacro	key;
  PSubMacro	subMacro;

  macro = MacroGetByNumber(number);

  strncpy(key.keyword, keyword, LEN_KEYWORD);
  item = ListSearch(&(macro->sub), &key, CompareSubKey);

  if (item && (strcasecmp(ListData(item, TSubMacro)->keyword, keyword) == 0))
  {
    subMacro = ListData(item, TSubMacro);

    if (subMacro->client != client || subMacro->data != data)
      MacroError(macro->keyword,
		 (TXT("Subcommand \"%s\" is already defined"), keyword));
#ifdef	EBUG
    else
      Warning((TXT("Subcommand \"%s %s\" identically redefined!"),
		macro->keyword, keyword));
#endif	/* EBUG */
  }
  else
  {
    item     = ListItemNew(sizeof(TSubMacro));
    subMacro = ListData(item, TSubMacro);

    AllocNew(subMacro->syntax	, char	 , strlen(syntax) + 1);
    AllocNew(subMacro->help	, char	 , strlen(help) + 1);

    strncpy( subMacro->keyword	, keyword, LEN_KEYWORD);
    strncpy( subMacro->syntax	, syntax , strlen(syntax));
    strncpy( subMacro->help	, help	 , strlen(help)  );
	     subMacro->readonly = readonly;
	     subMacro->client	= client;
	     subMacro->data	= data;

    ListItemInsert(&(macro->sub), item, CompareSubKey);
    subMacro->number = ListSize(&(macro->sub));

#ifdef	USE_TCLTK
    if (errui_ == UI_TclTk && number == SET_MACRO)
    {
      char	varname[1024];

      BuildTclTkVarname(macroNow, subMacro, varname);
      TclTkLinkVar(varname,
		   subMacro->data,
		   ((PMacroSetClient)client)->type);
    }
#endif
  }

  return subMacro->number;
}

/*---------------------------------------------------------------------------*\
 *		Sub-Macro nach Schluesselwort suchen			     *
\*---------------------------------------------------------------------------*/
PSubMacro	MacroGetSub(
TIndex		number,
char	       *keyword)
{
  PListItem	item;
  PMacro	macro;
  TSubMacro	key;

  macro = MacroGetByNumber(number);

  strncpy(key.keyword, keyword, LEN_KEYWORD);
  item = ListSearch(&(macro->sub), &key, CompareSubKey);

  if (item && (strcasecmp(ListData(item, TSubMacro)->keyword, keyword) == 0))
    return ListData(item, TSubMacro);
  else
  {
    MacroError(macro->keyword,
		(TXT("Subcommand \"%s\" is not defined"), keyword));
    return NULL;
  }
}

/*---------------------------------------------------------------------------*\
 *		Macro mit gegebener Nummer liefern			     *
\*---------------------------------------------------------------------------*/
PMacro		MacroGetByNumber(
TIndex		number)
{
  TMacro	key;
  PListItem	item;

  key.number = number;
  item = ListSearch(&macroDef[macroNow], &key, CompareNumber);

  Assert((item != NULL), (TXT("macro number %d is undefined"), number));

  return ListData(item, TMacro);
}

/*---------------------------------------------------------------------------*\
 *		Macro mit gegebenem Schluesselwort suchen		     *
\*---------------------------------------------------------------------------*/
PMacro		MacroGetByKeyword(
char	       *keyword,
TBool		warning)
{
  TMacro	key;
  PListItem	item;

  strncpy(key.keyword, keyword, LEN_KEYWORD);
  item = ListSearch(&macroDef[macroNow], &key, CompareKeyAndAlias);

  if (item == NULL)
  {
    if (warning)
      MacroError(keyword, (TXT("Command is unknown")));

    return NULL;
  }
  else
    return ListData(item, TMacro);
}

/*---------------------------------------------------------------------------*\
 *		Macro-Argumente ueberpruefen				     *
\*---------------------------------------------------------------------------*/
TBool		MacroCheck(
TIndex		number,
int		argc,
char	       *argv[],
TCount		argc_min,
TCount		argc_max)
{
  PMacro	macro;

  /*___ Keine Argumente? Fehler! ____________________________________________*/

  if (argc == 0)
    return FALSE;

  macro = MacroGetByNumber(number);

  /*___ Falsches Schluesselwort? Fehler! ____________________________________*/

  if (strcasecmp(argv[0], macro->keyword) != 0
   && strcasecmp(argv[0], macro->alias	) != 0)
  {
    MacroError(macro->keyword,
	       (TXT("INTERNAL ERROR: Call of \"%s\""), argv[0]));
    return FALSE;
  }

  /*___ Stimmt die Parameterzahl? ___________________________________________*/

  if (argc < argc_min || argc > argc_max)
  {
    MacroError(macro->keyword,
	       (TXT("Bad number of parameters %d\n\tSyntax: %s %s"),
		argc-1, macro->keyword, macro->syntax));
    return FALSE;
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Macro ausfuehren					     *
\*---------------------------------------------------------------------------*/
void		MacroRun(
char	       *cmd,
TBool		log)
{
  char	       *dest;
  char		arg[256];
  int		argc  = 0;
  char	      **argv  = NULL;
  TBool		mark  = FALSE;
  TBool		new   = TRUE;
  TIndex	i;
  char	       *s;

  while (*cmd == ' ' || *cmd == '\t')		/* White Space ueberlesen    */
    cmd++;

  if (strlen(cmd) == 0	) return;		/* Keine Leerzeilen bearb.   */
  if (cmd[0]	  == '#') return;		/* Keine Kommentare bearb.   */

  if ((s=strchr(cmd, '#')) != NULL)		/* Kommentare am Zeilenende  */
    *s = '\0';					/* abschneiden		     */

  /*___ Hole Kommando und Parameter _________________________________________*/

  dest = arg;					/* Ziel ist Parameter 0      */

  while ((*cmd != '\0') && (*cmd != '\n'))	/* Ganze Zeile oder String   */
  {
    switch (*cmd)
    {
      case '\t':				/* Tab ist "white space"     */
      case ' ':
	if (mark)				/* War schon ein '"' ?       */
	  *dest++ = *cmd;			/* ... kopiere das Zeichen   */
	else if (!new)
	{
	  new = TRUE;				/* Neuer Parameter:	     */
	 *dest = '\0';				/* Beende alten String	     */
	  Allocate(argv, PChar, argc+1);	/* ... speichere Parameter   */
	  AllocNew(argv[argc], char, strlen(arg)+1);
	  strncpy (argv[argc], arg , strlen(arg)+1);
	  argc++;				/* ... setze neue Anzahl     */
	  dest = arg;				/* ... und  neuen String     */
	}
      break;

      case '"':
	mark = !mark;				/* Toggle "quot. mark"	     */
      break;

      default :
	*dest++ = *cmd;				/* Kopiere das Zeichen	     */
	new = FALSE;				/* Kein neuer Parameter      */
      break;
    }
    cmd++;					/* Das naechste Zeichen!     */
  }

  *dest = '\0';					/* Beende alten String	     */
  if (arg[0] != '\0')				/* Letzter Parameter ok?     */
  {
    Allocate(argv, PChar, argc+1);		/* ... speichere Parameter   */
    AllocNew(argv[argc], char, strlen(arg)+1);
    strncpy (argv[argc], arg , strlen(arg)+1);
    argc++;					/* ... setze neue Anzahl     */
  }

  /*___ Kommando ausfuehren _________________________________________________*/

  MacroRunArgs(argc, argv, log);

  /*___ Speicher freigeben __________________________________________________*/

  for (i=0 ; i<argc ; i++)			/* Gib Argumente wieder frei */
    Free(argv[i]);

}

/*---------------------------------------------------------------------------*\
 *		Macro bestehend aus argc/argv ausfuehren		     *
\*---------------------------------------------------------------------------*/
void		MacroRunArgs(
int		argc,
char	       *argv[],
TBool		log)
{
  PMacro	macro;
  TIndex	i;

  /*___ Kommando suchen _____________________________________________________*/

  macro = MacroGetByKeyword(argv[0], TRUE);

  /*___ Kommando gefunden? Dann weiter! _____________________________________*/

  if (macro != NULL)
  {
    if (macro->run == NULL)
      MacroError(macro->keyword, (TXT("Missing execution function")));
    else
    {
      /*___ Kommando ausfuehren und evtl. in Log-Datei schreiben ____________*/

      log = macro->run(macro->number, argc, argv) && log;

      if (log && logFile != NULL)		/* Protokoll in Log-Datei?   */
      {
	fprintf(logFile, "%s\t", argv[0]);		/* Macro-Name + TAB  */
	for (i=1 ; i<argc ; i++)
	  fprintf(logFile, "\"%s\" ", argv[i]);		/* Argumente in ""   */
	fprintf(logFile, "\n");
	fflush(logFile);
      }
    }
  }

  /*___ Alle Meldungen jetzt schreiben ______________________________________*/

  ErrorFlush();

#ifdef	USE_TCLTK
  /*___ Programm beenden? ___________________________________________________*/

  if (errui_ == UI_TclTk && mainEndAll_)
    MainDone(FALSE, mainEndCode_);
#endif
}

/*---------------------------------------------------------------------------*\
 *		Macro-Datei ausfuehren					     *
\*---------------------------------------------------------------------------*/
void		MacroRunFile(
FILE	       *file,
TBool		log)
{
  char		line[256];
  char		*s;

  while (!errbrk_ &&				/* Kein Benutzerabbruch?     */
	 file != stdin && !feof(file))		/* Gehe ganze Datei durch    */
  {
    if (fgets(line, 256, file) != NULL)		/* Zeile aus Datei	     */
    {
      if ((s = strchr(line, '\n')) != NULL)
	*s = '\0';				/* Loesche Zeilenende	     */
      MacroRun(line, log);			/* Fuehre Macro aus	     */
    }
  }
}

/*---------------------------------------------------------------------------*\
 *		Macro ausfuehren (in gegebenem Modus!)			     *
\*---------------------------------------------------------------------------*/
void		MacroRunMode(
TMacroMode	mode,
char	       *cmd,
TBool		log)
{
  MacroLock();
  macroLast = macroNow;
  macroNow  = mode;
  MacroUnlock();

  MacroRun(cmd, log);

  MacroLock();
  macroNow  = macroLast;
  MacroUnlock();
}

/*______________________________ End of File ________________________________*/
