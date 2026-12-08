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
 *	Description:	Interface to Tcl/Tk GUI
 *
 *	File name:	$RCSfile: tcltk.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/tcltk.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/05/04 08:58:35 $
 *
 *---------------------------------------------------------------------------*
 * $Log: tcltk.c,v $
 * Revision 4.1  2000/05/04 08:58:35  ammann
 * Neuer Typ MS_Bound eingefuegt (sonst Fehlermeldung bei GUI)
 *
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.8  1999/11/30 14:54:41  ellsiepe
 * Vorsilbe "App" in "Pandas" umgetauft (Pandas-Funktionsaufrufe aus Tcl)
 * Prompt-Verwaltung fuer neue Prompt-Struktur angepasst (DAE/LINEAR/...)
 * TCL-Variablen-Verwaltung fuer Variablen in "Unterverzeichnissen" von Pandas
 *
 * Revision 3.7  1999/02/19 16:58:30  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.6  1999/01/15 15:17:45  ellsiepe
 * Neue Set-Macro-Typen MS_Estim und MS_Refine; korrekte Einbindung von
 * MS_Method, MS_Precond, MS_Solver, MS_Matrix in TMacroSetType
 *
 * Revision 3.5  1998/12/01 19:27:42  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.4  1998/09/11 21:15:11  ellsiepe
 * Einbindung der neuen Version Tcl/Tk 8.0.3 mit [incr Widgets] 3.0
 *
 * Revision 3.3  1998/08/12 08:52:21  ellsiepe
 * Neuer Parameter "emergency" in MainDone zur Kennzeichnung von kill -TERM
 *
 * Revision 3.2  1998/01/14 10:00:54  ellsiepe
 * Neues Tcl/Tk-Kommando AppMkList (in C) zur Erzeugung der DOF/IVAR-Listen
 *
 * Revision 3.1  1998/01/13 21:35:23  ellsiepe
 * Verwendung von [incr Tcl] und [incr Tk] statt Tcl/Tk wegen Mega-Widgets
 * Unterstuetzung von Multi-Threading (ein Thread fuer GUI!) mit Queueing
 *
 * Revision 3.0  1997/08/27 16:51:45  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 1.4  1997/08/27  16:49:30  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 1.3  1997/05/23  09:00:22  ellsiepe
 * Auskommentierten Code geloescht
 *
 * Revision 1.2  1997/05/21  14:24:19  ellsiepe
 * Funktion TcltkMainLoop erhaelt Initialisierungs-Funktion als Parameter
 * Globale Funktion AppInitialize wird nicht mehr benoetigt
 *
 * Revision 1.1  1997/05/21  13:30:12  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: tcltk.c,v 4.1 2000/05/04 08:58:35 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*
 * vgl. tkAppinit.c unter /local/src/tk/unix
 * vgl. tkAppinit.c unter /local/src/itcl/itk/unix
 */

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "tcltk.h"			/* prototyping			     */

#include <stdio.h>			/* C-Bibliotheks-Funktionen	     */
#include <fcntl.h>
#include <unistd.h>

#include "macro.h"			/* PANDAS-Bibliotheks-Funktionen     */
#include "main.h"
#include "memory.h"

#ifdef	USE_TCLTK

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

#ifdef	USE_THREADS

typedef enum
{
  TK_Message,
  TK_Status,
  TK_SetPrompt,
  TK_UpdtVar

} TTclTkAction;

typedef struct _TclTkQueue	*PTclTkQueue;
typedef struct _TclTkQueue
{
  PTclTkQueue	next;
  TTclTkAction	what;
  char	       *data;

} TTclTkQueue;

#endif	/* USE_THREADS */

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread FAppInit	appInit;	/* PANDAS-Initialisierungs-Funktion  */

#ifdef	USE_THREADS
static	__thread TBool		quse  = FALSE;	/* Benutze Befehls-Queue? (AppDone!) */
static	__thread TMutex		lock;		/* Mutex   Befehls-Queue-Zugriff     */
static	__thread PTclTkQueue	qhead = NULL;	/* Start   Befehls-Queue	     */
static	__thread PTclTkQueue	qtail = NULL;	/* Ende    Befehls-Queue	     */

#define Lock()		MutexLock(&lock)
#define Unlock()	MutexUnlock(&lock)
#endif	/* USE_THREADS */

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

/*
 * The following variable is a special hack that is needed in order for
 * Sun shared libraries to be used for Tcl.
 */

#ifdef	sun
extern __thread int matherr();
__thread int *tclDummyMathPtr = (int *) matherr;
#endif

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread Tcl_Interp     *tcltkInterp = NULL;	/* Tcl/Tk interpreter	     */

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		TclTkDoMessage	- Text im Meldungs-Fenster ausgeben	     *
\*---------------------------------------------------------------------------*/
static	void	TclTkDoMessage(
char	       *msg)
{
  char		cmd[1024];
  int		result;

  sprintf(cmd, "MsgText(Output) \"\" {%s}", msg);
  result = Tcl_GlobalEval(tcltkInterp, cmd);

  if (result == TCL_ERROR)
    fprintf(stderr,
	    "ERR(%12.12s:%4d) TclTkMessage: %s\n",
	    __FILE__, __LINE__, tcltkInterp->result);
}

/*---------------------------------------------------------------------------*\
 *		TclTkDoStatus	- Text im Status-Fenster ausgeben	     *
\*---------------------------------------------------------------------------*/
static	void	TclTkDoStatus(
TIndex		x,
TIndex		y,
char	       *msg)
{
  char		cmd[1024];
  int		result;

  if (y<3 || y>10)
  {
    fprintf(stderr,
	    "ERR(%12.12s:%4d) TclTkStatus: y=%d ungueltig:\n"
	    "\t\t\tmsg=\"%s\"\n",
	    __FILE__, __LINE__, y, msg);
    return;
  }

  if (x<1 || x>80)
  {
    fprintf(stderr,
	    "ERR(%12.12s:%4d) TclTkStatus: x=%d ungueltig:\n"
	    "\t\t\tmsg=\"%s\"\n",
	    __FILE__, __LINE__, x, msg);
    return;
  }

  y -= 2;

  sprintf(cmd, "StatusText(Output) \"\" %d %d {%s}", x, y, msg);
  result = Tcl_GlobalEval(tcltkInterp, cmd);

  if (result == TCL_ERROR)
    fprintf(stderr,
	    "ERR(%12.12s:%4d) TclTkStatus: %s\n",
	    __FILE__, __LINE__, tcltkInterp->result);
}

/*---------------------------------------------------------------------------*\
 *		TclTkDoSetPrompt- Neuen Prompt setzen			     *
\*---------------------------------------------------------------------------*/
static	void	TclTkDoSetPrompt(
char	       *prompt)
{
  char		cmd[1024];
  int		result;
  char	       *prefix;

  switch (MacroGetMode())
  {
    case MM_Visual : prefix = "vis";	break;
    case MM_Grid   : prefix = "grid";	break;
    case MM_Mesh   : prefix = "mesh";	break;
    case MM_Dae    : prefix = "dae";	break;
    case MM_Newton : prefix = "newton";	break;
    case MM_Linear : prefix = "linear";	break;
    case MM_Phys   : prefix = "phys";	break;

    case MM_Default: prefix = "";	break;
    default        : prefix = "";	break;
  }

  sprintf(cmd, "CmdLine(SetPrompt) \"\" {%s} {%s}", prompt, prefix);
  result = Tcl_GlobalEval(tcltkInterp, cmd);

  if (result == TCL_ERROR)
    fprintf(stderr,
	    "ERR(%12.12s:%4d) TclTkDoSetPrompt: %s\n",
	    __FILE__, __LINE__, tcltkInterp->result);

  ErrorFlush();
}

/*---------------------------------------------------------------------------*\
 *		TclTkDoFlush	- Ausgaben rauschreiben!		     *
\*---------------------------------------------------------------------------*/
static	void	TclTkDoFlush()
{
  int		result;

  result = Tcl_GlobalEval(tcltkInterp, "update idletasks");

  if (result == TCL_ERROR)
    fprintf(stderr,
	    "ERR(%12.12s:%4d) TclTkFlush: %s\n",
	    __FILE__, __LINE__, tcltkInterp->result);
}

/*---------------------------------------------------------------------------*\
 *		TclTkDoUpdtVar	- C-Variable an Tcl/Tk "updaten"	     *
\*---------------------------------------------------------------------------*/
static	void	TclTkDoUpdtVar(
char	       *varName)
{
  Tcl_UpdateLinkedVar(tcltkInterp, varName);
}

#ifdef	USE_THREADS
/*---------------------------------------------------------------------------*\
 *		TclTkQueueExec	- Befehl(e) der Warteschlange abarbeiten     *
\*---------------------------------------------------------------------------*/
static	void	TclTkQueueExec(
ClientData	client)
{
  PTclTkQueue	q, next;

  Lock();

  q = qhead;
  while (q != NULL)
  {
#ifdef	EBUG_TCLTK
    fprintf(stderr, "TclTkQueueExec %d (%s)\n", q->what, q->data);
#endif

    switch (q->what)
    {
      case TK_Message:
	TclTkDoMessage(q->data);
      break;

      case TK_Status:
      {
	TIndex	x, y;

	sscanf(q->data, "%d/%d/", &x, &y);
	TclTkDoStatus(x, y, q->data + 6);
      }
      break;

      case TK_SetPrompt:
	TclTkDoSetPrompt(q->data);
      break;

      case TK_UpdtVar:
	TclTkDoUpdtVar(q->data);
      break;

      default:
      break;
    }

    next = q->next;

    Free(q->data);
    Free(q);

    q = next;
  }

  qhead = qtail = NULL;

  Tk_CancelIdleCall(TclTkQueueExec, NULL);

  Unlock();

  TclTkDoFlush();
}

/*---------------------------------------------------------------------------*\
 *		TclTkQueueAdd	- Befehl in die Warteschlange aufnehmen      *
\*---------------------------------------------------------------------------*/
static	void	TclTkQueueAdd(
TTclTkAction	what,
char	       *data)
{
  PTclTkQueue	q;

  AllocNew(q, TTclTkQueue, 1);

  if (data != NULL)
  {
    AllocNew(q->data, char, strlen(data)+1);
    strncpy (q->data, data, strlen(data)+1);
  }

  q->what = what;
  q->next = NULL;

  Lock();

#ifdef	EBUG_TCLTK
  fprintf(stderr, "TclTkQueueAdd  %d (%s)\n", what, data);
#endif

  if (qhead == NULL) qhead	 = q;
  if (qtail != NULL) qtail->next = q;

  qtail = q;

  Tk_DoWhenIdle(TclTkQueueExec, NULL);

  Unlock();
}
#endif	/* USE_THREADS */

#ifdef	EBUG_TCLTK
/*---------------------------------------------------------------------------*\
 *		TclTkTrace	- Alle Tcl-Befehle "mitschneiden"	     *
\*---------------------------------------------------------------------------*/
static	void	TclTkTrace(
ClientData	clientData,
Tcl_Interp     *interp,
int		level,
char	       *command,
int	      (*cmdProc)(),
ClientData	cmdClientData,
int		argc,
char	      **argv)
{
  TIndex	i;

  for (i=0 ; i<level ; i++)
    fprintf(stderr, " ");
  for (i=0 ; i<argc ; i++)
    fprintf(stderr, "%s ", argv[i]);
  fprintf(stderr, "\n");
}
#endif

/*---------------------------------------------------------------------------*\
 *		TclTkPandasGetValue	- Daten eines "set"-Parameters geben *
\*---------------------------------------------------------------------------*/
static	int	TclTkPandasGetValue(
ClientData	clientData,
Tcl_Interp     *interp,
int		argc,
char	       *argv[])
{
  static __thread char	out[80];
  PSubMacro	sub;
  PMacroSetClient client;

  if (argc != 2)
    return TCL_ERROR;

  if ((sub = MacroGetSub(SET_MACRO, argv[1])) == NULL)
    return TCL_ERROR;

  client = (PMacroSetClient)sub->client;
  client->show(out, client->type, sub->data);

  Tcl_SetResult(interp, out, TCL_STATIC);

  return TCL_OK;
}

/*---------------------------------------------------------------------------*\
 *		TclTkPandasSetValue	- Daten eines "set"-Parameters setzen*
\*---------------------------------------------------------------------------*/
static	int	TclTkPandasSetValue(
ClientData	clientData,
Tcl_Interp     *interp,
int		argc,
char	       *argv[])
{
  PSubMacro	sub;
  PMacroSetClient client;

  if (argc != 3)
    return TCL_ERROR;

  if ((sub = MacroGetSub(SET_MACRO, argv[1])) == NULL)
    return TCL_ERROR;

  client = (PMacroSetClient)sub->client;
  if (!client->set(argv[2], client->type, sub->data))
    return TCL_ERROR;

  return TCL_OK;
}

/*---------------------------------------------------------------------------*\
 *		TclTkPandasMacroRun	- PANDAS-Macro von Tcl/Tk aus rufen  *
\*---------------------------------------------------------------------------*/
static	int	TclTkPandasMacroRun(
ClientData	clientData,
Tcl_Interp     *interp,
int		argc,
char	       *argv[])
{
  if (argc != 2)
    return TCL_ERROR;

  erridle_ = FALSE;				/* Jetzt passiert was ...    */
  errbrk_  = FALSE;				/* Abbruch-Flag loeschen     */
  MacroRunMode(MM_Default, argv[1], TRUE);	/* Macro ausfuehren	     */
  MacroMessage((""));				/* Eine Leerzeile zw. Macros */
  MainDisplay();				/* Parameter anzeigen	     */

  if (errend_)					/* Abbruch durch SIGTERM?    */
    MainDone(TRUE, EXIT_FAILURE);

  erridle_ = TRUE;				/* Wieder in Wartestellung!  */

  return TCL_OK;
}

/*---------------------------------------------------------------------------*\
 *		TclTkPandasInit		- PANDAS-System initialisieren	     *
\*---------------------------------------------------------------------------*/
static	int	TclTkPandasInit(
ClientData	clientData,
Tcl_Interp     *interp,
int		argc,
char	       *argv[])
{
  int		result;

  result = appInit(interp);
  MainInitExec();

#ifdef	USE_THREADS
  quse = TRUE;
#endif

  return result;
}

/*---------------------------------------------------------------------------*\
 *		TclTkPandasDone		- PANDAS-System beenden		     *
\*---------------------------------------------------------------------------*/
static	int	TclTkPandasDone(
ClientData	clientData,
Tcl_Interp     *interp,
int		argc,
char	       *argv[])
{
#ifdef	USE_THREADS
  TclTkQueueExec(NULL);
  quse = FALSE;
#endif

  MainDone(FALSE, EXIT_SUCCESS);

  /*
   * This cannot be reached! Just to please the compiler ...
   */
  return TCL_ERROR;
}

/*---------------------------------------------------------------------------*\
 *		TclTkPandasMkList	- Liste mit DOFs oder IVARs erzeugen *
\*---------------------------------------------------------------------------*/
static	int	TclTkPandasMkList(
ClientData	clientData,
Tcl_Interp     *interp,
int		argc,
char	       *argv[])
{
  PElem		elem;
  char		cmd[256];

  if (argc != 3)
    return TCL_ERROR;

  if (mesh_ == NULL)
  {
    Warning(("PandasMkList: Netz muss vorhanden sein"));
    return TCL_ERROR;
  }

  if	  (strcasecmp(argv[1], "dof") == 0)
  {
    elem = MeshFirstElem(mesh_);

    sprintf(cmd, "%s delete 0 end", argv[2]);
    Tcl_Eval(interp, cmd);

    ArrayEACH(elem->shape->dof, TDofDef, dofdef)
      sprintf(cmd, "%s insert end \"%s\"", argv[2], dofdef->name);
      Tcl_Eval(interp, cmd);
    ArrayNEXT
  }
  else if (strcasecmp(argv[1], "var") == 0)
  {
    TVarDefArray	vardef;
    PVarDef		var;
    TIndex		j;

    elem = MeshFirstElem(mesh_);

    sprintf(cmd, "%s delete 0 end", argv[2]);
    Tcl_Eval(interp, cmd);

    vardef = elem->phys->var;
    for (j=0 ; j<ArrayUsed(vardef) ; j++)
    {
      var = &ArrayAt(vardef, j);

      if (var->hist || var->index != -1)
      {
	sprintf(cmd, "%s insert end \"%s\"", argv[2], var->name);
	Tcl_Eval(interp, cmd);
      }
    }
  }
  else
  {
    Warning(("PandasMkList: Unbekannter Parameter %s", argv[1]));
    return TCL_ERROR;
  }

  return TCL_OK;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*
 *----------------------------------------------------------------------
 *
 * Tcl_AppInit --
 *
 *	This procedure performs application-specific initialization.
 *	Most applications, especially those that incorporate additional
 *	packages, will have their own version of this procedure.
 *
 * Results:
 *	Returns a standard Tcl completion code, and leaves an error
 *	message in interp->result if an error occurs.
 *
 * Side effects:
 *	Depends on the startup script.
 *
 *----------------------------------------------------------------------
 */

int		Tcl_AppInit(
Tcl_Interp     *interp)			/* Interpreter for application.      */
{
#ifdef	EBUG_TCLTK
    Tcl_CreateTrace(interp, 5, TclTkTrace, NULL);
#endif

    if (Tcl_Init(interp) == TCL_ERROR) {
	return TCL_ERROR;
    }
    if (Tk_Init(interp) == TCL_ERROR) {
	return TCL_ERROR;
    }
    Tcl_StaticPackage(interp, "Tk", Tk_Init, Tk_SafeInit);

    /*
     * Call the init procedures for included packages.	Each call should
     * look like this:
     *
     * if (Mod_Init(interp) == TCL_ERROR) {
     *	   return TCL_ERROR;
     * }
     *
     * where "Mod" is the name of the module.
     */
    if (Itcl_Init(interp) == TCL_ERROR) {
	return TCL_ERROR;
    }
    if (Itk_Init(interp) == TCL_ERROR) {
	return TCL_ERROR;
    }
    Tcl_StaticPackage(interp, "Itcl", Itcl_Init, Itcl_SafeInit);
    Tcl_StaticPackage(interp, "Itk", Itk_Init, (Tcl_PackageInitProc *) NULL);

    /*
     *	This is itkwish, so import all [incr Tcl] commands by
     *	default into the global namespace.  Fix up the autoloader
     *	to do the same.
     */
    if (Tcl_Import(interp, Tcl_GetGlobalNamespace(interp),
	    "::itk::*", /* allowOverwrite */ 1) != TCL_OK) {
	return TCL_ERROR;
    }

    if (Tcl_Import(interp, Tcl_GetGlobalNamespace(interp),
	    "::itcl::*", /* allowOverwrite */ 1) != TCL_OK) {
	return TCL_ERROR;
    }

    if (Tcl_Eval(interp, "auto_mkindex_parser::slavehook { _%@namespace import -force ::itcl::* ::itk::* }") != TCL_OK) {
	return TCL_ERROR;
    }

    /*
     * Call Tcl_CreateCommand for application-specific commands, if
     * they weren't already created by the init procedures called above.
     */

    Tcl_CreateCommand(interp, "PandasGetValue", TclTkPandasGetValue, 0, NULL);
    Tcl_CreateCommand(interp, "PandasSetValue", TclTkPandasSetValue, 0, NULL);
    Tcl_CreateCommand(interp, "PandasMacroRun", TclTkPandasMacroRun, 0, NULL);
    Tcl_CreateCommand(interp, "PandasInit"    , TclTkPandasInit    , 0, NULL);
    Tcl_CreateCommand(interp, "PandasDone"    , TclTkPandasDone    , 0, NULL);
    Tcl_CreateCommand(interp, "PandasMkList"  , TclTkPandasMkList  , 0, NULL);

    tcltkInterp = interp;

    /*
     * Specify a user-specific startup file to invoke if the application
     * is run interactively.  Typically the startup file is "~/.apprc"
     * where "app" is the name of the application.  If this line is deleted
     * then no user-specific startup file will be run under any conditions.
     */

    Tcl_SetVar(interp, "tcl_rcFileName", "~/.pandasrc", TCL_GLOBAL_ONLY);
    return TCL_OK;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TclTkMainLoop	- Tcl/Tk Initialisierung und Hauptschleife   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : init	  (i  ) - PANDAS-Initialisierungs-Funktion	     *
 *		argc	  (i  ) - Argument-Anzahl			     *
 *		argv	  (i  ) - Argument-Vektor			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Remarks    : "Tk_Main never returns here, so this procedure does neither."*
 * Side Effect: "Whatever the application does."			     *
 *									     *
 * Revisions  : 21-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

int		TclTkMainLoop(
FAppInit	init,
int		argc,
char	       *argv[])
{
  static __thread char	tclFile[] = "pandas.tcl";
  static __thread char  *tclPath[] = { ".",
			      "gui",
			      "../gui",
			      "../../gui",
			      "../../../gui",
			      "../../../../gui",
			      NULL };
  char		script[MAX_FILENAME];
  TBool		found;
  char	       *s;
  TIndex	i;
  int		my_argc = 0;
  char	      **my_argv = NULL;

  /*___ PANDAS-Initialisierungs-Funktion speichern __________________________*/

  appInit = init;

  /*___ Tcl/Tk-Script-File suchen (in allen "tclPath"-Pfaden) _______________*/

  found = FALSE;
  for (i=0, s=tclPath[i] ; !found && s != NULL ; i++,s=tclPath[i])
  {
    sprintf(script, "%s/%s", s, tclFile);
    found = (access(script, F_OK | R_OK) == 0);
  }

  if (!found)
  {
    fprintf(stderr,
	    "FAT(%12.12s:%4d) TclTkMainLoop: Tcl/Tk-Script %s fehlt!\n",
	    __FILE__, __LINE__, tclFile);
    exit(EXIT_FAILURE);
  }

#ifdef	EBUG
  fprintf(stderr,
	  "DBG(%12.12s:%4d) TclTkMainLoop: Verwendetes Tcl/Tk-Script:\n"
	  "\t\t\t%s\n",
	  __FILE__, __LINE__, script);
#else
  fprintf(stderr, "Loading Tcl/Tk script %s ...\n", script);
#endif

  /*___ Argumente fuer Tk_Main: "<program> <script> [args]" _________________*/

  my_argc = 2 + argc;

  AllocNew(my_argv, PChar, my_argc+1);
  my_argv[0] = mainProgram_;
  my_argv[1] = script;
  for (i=0 ; i<argc ; i++)
    my_argv[2+i] = argv[i];
  my_argv[2+argc] = NULL;

  /*___ Aufruf der Hauptschleife Tk_Main ____________________________________*/

#ifdef	USE_THREADS
  MutexInit(&lock, NULL);
#endif

  erridle_ = TRUE;		/* Ab sofort in Wartestellung auf Eingaben!  */

  Tk_Main(my_argc, my_argv, Tcl_AppInit);

  return 0;			 /* Needed only to prevent compiler warning. */
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TclTkMessage	- Text im Meldungs-Fenster ausgeben	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : msg	  (i  ) - Text					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		TclTkMessage(
char	       *msg)
{
#ifdef	USE_THREADS
  if (quse)
    TclTkQueueAdd(TK_Message, msg);
  else
#endif
    TclTkDoMessage(msg);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TclTkStatus	- Text im Status-Fenster ausgeben	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : x	  (i  ) - x-Position				     *
 *		y	  (i  ) - y-Position				     *
 *		msg	  (i  ) - Text					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		TclTkStatus(
TIndex		x,
TIndex		y,
char	       *msg)
{
#ifdef	USE_THREADS
  char		data[256];

  if (quse)
  {
    sprintf(data, "%02d/%02d/%s", x, y, msg);
    TclTkQueueAdd(TK_Status, data);
  }
  else
#endif
    TclTkDoStatus(x, y, msg);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TclTkSetPrompt	- Neuen Prompt setzen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : prompt	  (i  ) - Neuer Prompt				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		TclTkSetPrompt(
char	       *prompt)
{
#ifdef	USE_THREADS
  if (quse)
    TclTkQueueAdd(TK_SetPrompt, prompt);
  else
#endif
    TclTkDoSetPrompt(prompt);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TclTkFlush	- Alle Aenderungen anzeigen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :		  (i  ) -					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		TclTkFlush()
{
#ifdef	USE_THREADS
  if (!quse)
#endif
    TclTkDoFlush();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TclTkLinkVar	- C-Variable an Tcl/Tk "heften"		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : varName   (i  ) - Name	 der Variablen			     *
 *		varData   (i  ) - Zeiger auf Datum			     *
 *		varType   (i  ) - Typ	 der Variablen			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		TclTkLinkVar(
char	       *varName,
Pointer		varData,
int		intType)
{
  int		result;
  int		tclType;
  TMacroSetType varType = (TMacroSetType)intType;

  switch (varType)
  {
    case MS_Bound:
    case MS_Method:
    case MS_Precond:
    case MS_Solver:
    case MS_Matrix:
    case MS_Estim:
    case MS_Refine:
    case MS_Int:
    case MS_Long:
      tclType = TCL_LINK_INT;
    break;

    case MS_Bool:
      tclType = TCL_LINK_BOOLEAN;
    break;

    case MS_Double:
      tclType = TCL_LINK_DOUBLE;
    break;

    case MS_String:
      tclType = TCL_LINK_STRING;
    break;

    default:
      fprintf(stderr,
	      "ERR(%12.12s:%4d) TclTkLinkVar: Typ %d nicht linkbar\n",
	      __FILE__, __LINE__, varType);
    return;
  }

  result = Tcl_LinkVar(tcltkInterp, varName, (char *)varData, tclType);

  if (result == TCL_ERROR)
    fprintf(stderr,
	    "ERR(%12.12s:%4d) TclTkLinkVar: %s\n",
	    __FILE__, __LINE__, tcltkInterp->result);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TclTkUpdtVar	- C-Variable an Tcl/Tk "updaten"	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : varName   (i  ) - Name	 der Variablen			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		TclTkUpdtVar(
char	       *varName)
{
#ifdef	USE_THREADS
  if (quse)
    TclTkQueueAdd(TK_UpdtVar, varName);
  else
#endif
    TclTkDoUpdtVar(varName);
}

#endif	/* USE_TCLTK */

/*______________________________ End of File ________________________________*/
