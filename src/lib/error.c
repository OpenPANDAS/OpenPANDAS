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
 *	Description:	Error handling
 *
 *	File name:	$RCSfile: error.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/error.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:03 $
 *
 *---------------------------------------------------------------------------*
 * $Log: error.c,v $
 * Revision 4.0  1999/12/22 11:37:03  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.15  1999/12/21 21:14:40  ellsiepe
 * Bei "--ui=plain"-Option wird die Readline-Library NICHT benutzt
 * (Bugs: TABs im Eingabe-Strom; stty-Aufruf auf Nicht-Terminal)
 *
 * Revision 3.14  1999/12/09 15:43:09  ellsiepe
 * Wegen Bug in ncurses (?) funktioniert Aenderung der Fenstergroesse nur,
 * wenn Prompt aktiv ist (readline). Dies wird abgefangen.
 *
 * Revision 3.13  1999/11/16 11:51:18  ellsiepe
 * ErrorInit: Funktion initScreen auch im Tcl/Tk-Modus aufrufen
 *
 * Revision 3.12  1999/11/16 11:43:06  ellsiepe
 * Veraenderung der Fenstergroesse im CURSES-Modus moeglich
 * (ACHTUNG: Bug in ncurses-Library: neue Spaltenzahl --> core dump !!!)
 *
 * Revision 3.11  1999/11/15 16:28:41  ellsiepe
 * - ErrorInit gibt die Zeilenzahl des Terminals zurueck, dadurch Entkopplung
 *   der anderen PANDAS-Module von der CURSES/NCURSES-Bibliothek (-> MainInit)
 * - Generell Verwendung von NCURSES (GNU) statt CURSES (systemspezifisch)
 *   WICHTIG: Kombination mit GNU readline (s.u.) erfordert ncurses-5.0 !!!
 * - Verwendung von GNU readline zum Einlesen der Kommandozeile
 *   * Kommandozeile kann editiert werden (Cursor-Tasten "<-" und "->" etc.)
 *   * History-Funktion wie in bash/tcsh  (Cursor-Tasten "^" und "v")
 *
 * Revision 3.10  1999/02/19 16:58:34  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.9  1999/02/19 16:48:14  ellsiepe
 * Bug in CURSES-Steuerung unter Linux behoben
 *
 * Revision 3.8  1998/12/01 19:27:30  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.7  1998/11/06 16:48:28  ellsiepe
 * Portierung auf AIX: Verwende wgetstr statt wgetnstr
 *
 * Revision 3.6  1998/09/14 13:45:49  ellsiepe
 * Include-Datei "main.h" wegen MainDone benoetigt
 *
 * Revision 3.5  1998/08/12 08:36:12  ellsiepe
 * - Abfangen des Signals TERM (kill -TERM ...) zum Speichern des Status
 *   (Setzen der Variablen errend_, die in main.c / MainLoop abgefragt wird)
 * - Neues Macro Message1 fuer Meldungen die IMMER angezeigt werden sollen
 *   (nicht abschaltbar mit "scrmsg off")
 * - Ueberarbeitung der CURSES-Bildschirmsteuerung (Geschwindigkeit!)
 *
 * Revision 3.4  1998/07/03 21:07:20  ellsiepe
 * AIX kennt Funktionen vwprintw und redrawwin nicht (CURSES)
 *
 * Revision 3.3  1998/01/12 12:47:38  ellsiepe
 * Deadlock bei USE_THREADS und USE_CURSES in ErrorFlush (kein ErrorLock!)
 *
 * Revision 3.2  1997/12/22 13:04:24  ellsiepe
 * Kleine Schoenheitsreparaturen wegen Warnings von Linux gcc
 *
 * Revision 3.1  1997/12/20 18:37:01  ellsiepe
 * Multi-Threading Unterstuetzung mit Mutexen fuer kritische Bereiche
 *
 * Revision 3.0  1997/08/27 16:51:37  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.5  1997/08/27  16:49:22  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.4  1997/07/02  09:57:29  ellsiepe
 * Eigenes Fenster fuer die Status-Ausgaben im CURSES-Modus
 *
 * Revision 2.3  1997/06/15  16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.2  1997/05/21 13:31:14  ellsiepe
 * Auswahl User-Interface ueber Variable errui_ (UI_Plain/UI_Curses/UI_TclTk)
 * Einbindung von Tcl/Tk als User-Interface
 *
 * Revision 2.1  1997/04/15  20:56:17  ellsiepe
 * Optik: Meldung bei Ctrl-C
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.9  1996/08/27  09:48:44  ellsiepe
 * Aenderungen fuer Lauffaehigkeit unter Linux
 *
 * Revision 1.8  1996/07/30  16:04:10  ellsiepe
 * Kommentare / TABs
 * Korrektur von More/PrintMore
 *
 * Revision 1.7  1996/06/28  18:50:11  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.6  1996/04/09  17:43:23  ellsiepe
 * Beendigung von CURSES durch endwin()
 *
 * Revision 1.5  1996/03/28  19:48:09  ellsiepe
 * IBM hat folgende Funktionen nicht in CURSES: curs_set, wgetnstr
 *
 * Revision 1.4  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.3  1996/03/25  19:06:23  ellsiepe
 * "Taufe"; Verwendung von curses fuer Positionierung
 *
 * Revision 1.2  1996/02/15  21:21:15  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
 * Revision 1.1  1995/06/14  16:33:37  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: error.c,v 4.0 1999/12/22 11:37:03 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include <stdio.h>
#include <string.h>

#include "error.h"

#ifdef	USE_CURSES
#include <ncurses.h>
#endif

#ifdef	USE_READLINE
#include <readline/readline.h>
#include <readline/history.h>
#endif

#include "main.h"
#include "signals.h"
#include "text.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define		ERROR_FLUSH_COUNT	90	/* Alle soviel Meldungen f.! */

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

#ifdef		USE_CURSES
__thread TBool		errmore_ = FALSE;		/* Flag    fuer "more?"      */
__thread TCount		errline_ = 0;			/* Zaehler fuer Zeilen (more)*/
#endif

__thread TBool		erridle_ = FALSE;		/* Flag fuer Programmzustand */
__thread TBool		errbrk_  = FALSE;		/* Flag fuer SIGINT  (^C)    */
__thread TBool		errend_  = FALSE;		/* Flag fuer SIGTERM (Abbr.) */

#ifdef		USE_CURSES
  TErrorUI	errui_	 = UI_Curses;		/* User-Interface ist Curses */
#else
  TErrorUI	errui_	 = UI_Plain;		/* User-Interface ist Plain  */
#endif

#ifdef		USE_THREADS
__thread TMutex		errlock_;			/* Mutex   fuer Ausgaben     */
#endif

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

#ifdef	USE_CURSES
static	__thread WINDOW *msgwin	 = NULL;		/* Fenster fuer Meldungen    */
static	__thread WINDOW *cmdwin	 = NULL;		/* Fenster fuer Eingaben     */
static	__thread TCount	stsstart = 0;			/* Anfang  des	Status-F.    */
static	__thread TCount	stslines = 0;			/* Groesse des	Status-F.    */
static	__thread TCount	msgstart = 0;			/* Anfang  des	Meldungs-F.  */
static	__thread TCount	msglines = 0;			/* Groesse des	Meldungs-F.  */
static	__thread TCount	cmdstart = 0;			/* Anfang  des	Eingabe-F.   */
#endif

#ifdef	USE_READLINE
static	__thread TBool	in_readline = FALSE;		/* Innerhalb GNU readline?   */
static	__thread char	stty_reset[256];		/* Terminal-Settings         */
#endif

static	__thread FILE   *logFile  = NULL;		/* Datei   fuer Meldungen    */
static	__thread TBool	msgOn	 = TRUE;		/* Flag    fuer Meld. an/aus */

static	__thread TIndex	cur_x = 1;			/* Aktuelle Position im      */
static	__thread TIndex	cur_y = 1;			/* Status-Fenster	     */

static	__thread FInitScreen    initScreen;			/* Initialisierungs-Funktion */

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Signal INT (Ctrl-C) abfangen				     *
\*---------------------------------------------------------------------------*/
static	void	ErrorCatchInt(
int		sig,
/*@unused@*/
int		code,
/*@unused@*/
PSignalContext	sc)
{
  SignalDisable(sig);

#if	defined(USE_CURSES) && defined(USE_READLINE)
  if (in_readline)
    refresh();
#endif

  ErrorOutput("\n    ==========================================================================="
	      "\n    ---------------------- Signal INT (Ctrl-C) received! ----------------------"
	      "\n    ===========================================================================\n\n");

  errbrk_ = TRUE;

#if	defined(USE_CURSES) && defined(USE_READLINE)
  if (in_readline)
  {
    wmove(cmdwin, 0, 0);
    wclrtoeol(cmdwin);
    refresh();
    endwin();
    rl_forced_update_display();
  }
#endif

  SignalEnable(sig);
}

/*---------------------------------------------------------------------------*\
 *		Signal TERM (Abbruch) abfangen				     *
\*---------------------------------------------------------------------------*/
static	void	ErrorCatchTerm(
int		sig,
/*@unused@*/
int		code,
/*@unused@*/
PSignalContext	sc)
{
  SignalDisable(sig);

#if	defined(USE_CURSES) && defined(USE_READLINE)
  if (in_readline)
    refresh();
#endif

  if (erridle_)
  {
    ErrorOutput("\n    ==========================================================================="
		"\n    ------------------ Signal TERM received, terminating now. -----------------"
		"\n    ===========================================================================\n\n");

    MainDone(TRUE, EXIT_FAILURE);
  }
  else
  {
    ErrorOutput("\n    ==========================================================================="
		"\n    --------------- Signal TERM received, termination scheduled. --------------"
		"\n    ===========================================================================\n\n");

    errbrk_ = TRUE;
    errend_ = TRUE;
  }

#if	defined(USE_CURSES) && defined(USE_READLINE)
  if (in_readline)
  {
    wmove(cmdwin, 0, 0);
    wclrtoeol(cmdwin);
    refresh();
    endwin();
    rl_forced_update_display();
  }
#endif

  SignalEnable(sig);
}

#ifdef	USE_CURSES

/*---------------------------------------------------------------------------*\
 *		Signal WINCH (WINdow CHange) abfangen			     *
\*---------------------------------------------------------------------------*/
static	void	ErrorCatchWinch(
int		sig,
/*@unused@*/
int		code,
/*@unused@*/
PSignalContext	sc)
{
  if (!in_readline)			/* corriger la fortune ...           */
    return;				/* WINCH funktioniert nur, wenn der  */
  					/* Prompt zu sehen ist ...           */
  SignalDisable(sig);

#ifdef	USE_READLINE
  if (!in_readline || !isendwin())
    endwin();
#endif
  refresh();

  delwin(msgwin);
  delwin(cmdwin);

  stsstart = 0;
  stslines =	     Y_MAXSTATUS + 1;
  msgstart =	     Y_MAXSTATUS + 1;
  msglines = LINES - Y_MAXSTATUS - 3;
  cmdstart = LINES - 1;

  msgwin   = subwin(stdscr, msglines, COLS, msgstart, 0);
  cmdwin   = subwin(stdscr,        1, COLS, cmdstart, 0);

  scrollok(stdscr, FALSE);
  scrollok(msgwin, TRUE);
  scrollok(cmdwin, FALSE);
  wmove   (stdscr, 	    0, 0);
  wmove   (msgwin, msglines-1, 0);
  wmove   (cmdwin, 	    0, 0);

  wclear(msgwin);
  wclear(cmdwin);
  wclear(stdscr);

  initScreen(LINES, COLS);

  ErrorOutput("\n    ==========================================================================="
	      "\n    ---------------- Signal WINCH received, LINES=%2d, COLS=%2d. ----------------"
	      "\n    ===========================================================================\n\n",
	      LINES, COLS);

  refresh();

#ifdef	USE_READLINE
  if (in_readline)
  {
    wmove(cmdwin, 0, 0);
    wclrtoeol(cmdwin);
    refresh();
    endwin();
    rl_forced_update_display();
  }
#endif

  SignalEnable(sig);
}

/*---------------------------------------------------------------------------*\
 *		"More?" anzeigen und auf Taste warten			     *
\*---------------------------------------------------------------------------*/
static	int	More(void)
{
  int		answer, x, y, x1, y1;
  TBool		ok;

  getyx(msgwin, y, x);

  wstandout(msgwin);
  wprintw(msgwin, TXT("More? (ENTER or SPACE) "));
  wstandend(msgwin);
  wrefresh(msgwin);

  getyx(msgwin, y1, x1);
  wprintw(msgwin, " ");
  wmove(msgwin, y1, x1);
  noecho();
  do
  {
    answer = wgetch(msgwin);
    ok = (answer == ' '       ||
	  answer == KEY_ENTER ||
	  answer == '\n'      ||
	  answer == '\r');
    if (!ok)
    {
      wmove(msgwin, y1, x1);
      wclrtoeol(msgwin);
    }
  } while (!ok);
  echo();

  wprintw(msgwin, "\r"); wclrtoeol(msgwin);
  wmove(msgwin, y, x);

  return answer;
}


/*---------------------------------------------------------------------------*\
 *		"more" simulieren					     *
\*---------------------------------------------------------------------------*/
static	void	PrintMore(
char	       *s)
{
  char	       *p;

  if (errmore_)
  {
    while ((p = strchr(s, '\n')) != NULL)
    {
      *p = '\0';
      wprintw(msgwin, "%s\n", s);
      s = p+1;

      errline_++;
      if (errline_ >= msglines-1)
      {
	switch (More())
	{
	  case ' ':
	    errline_ = 0;
	  break;

	  case '\r':
	  case '\n':
	  case KEY_ENTER:
	    errline_--;
	  break;
	  
	  default:
	  break;
	}
      }

      wrefresh(msgwin);
    }
    wprintw(msgwin, "%s", s);
  }
  else
  {
    wprintw(msgwin, "%s", s);

    if (strchr(s, '\n') != NULL)
    {
      wrefresh(msgwin);
    }
  }
}

#endif	/* USE_CURSES */

#ifdef	USE_READLINE

/*
 * N.B.: whitespace() ist ein Macro, wird in <readline/chardefs.h> definiert.
 */

/*---------------------------------------------------------------------------*\
 *		Whitespace (Leerzeichen) entfernen			     *
\*---------------------------------------------------------------------------*/
static	char   *StripWhite(
char	       *string)
{
  register char *s, *t;
  
  for (s = string ; whitespace(*s) ; s++)	/* Blanks am Anfang  weg     */
    ;

  if (*s == '#')			/* Kommentarzeilen (mit '#') weg     */
    *s = '\0';

  if (*s == '\0')			/* Leerzeilen und Kommentare weg     */
    return s;

  t = s + strlen(s) - 1;			/* Blanks am Ende    weg     */
  while (t > s && whitespace(*t))
    t--;

  *(++t) = '\0';
  
  return s;
}

/*---------------------------------------------------------------------------*\
 *		GNU Readline mit History verwenden			     *
\*---------------------------------------------------------------------------*/
static	TBool	ReadLine(
char	       *prompt,
char	       *s,
TCount		n)
{
  TBool		ok = FALSE;
  char	       *temp, *t;

  in_readline = TRUE;
  temp = readline(prompt);
  in_readline = FALSE;

  if (temp != NULL)
  {
    t = StripWhite(temp);
    strncpy(s, t, n);
    free(temp);
    if (*s)
      add_history(s);
    ok = TRUE;
  }

  return ok;
}

#endif	/* USE_READLINE */

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Error-Modul initialisieren (inclusive Curses)		     *
\*---------------------------------------------------------------------------*/
void		ErrorInit(
FInitScreen	initScr)
{
  /*
   * Unter Linux steht die LANG-Variable normalerweise auf "german".
   * Dies fuehrt leider auch zu anderen Interpretationen des Zahlen-
   * formats ("," statt "." bei Floats etc.).
   * ==> Fehlermeldung und raus!
   */

/*   if (strcasecmp(getenv("LANG"), "german") == 0)
  {
    fprintf(stderr,
            "FAT(%12.12s:%4d) "
	    "LANG=german fuehrt zu Fehlern beim Lesen von\n"
	    "\t\t       Gleitkommazahlen (Komma als \",\" statt \".\").\n"
	    "\t\t       Abhilfe: \"setenv LANG de\" (csh, tcsh)\n"
	    "\t\t           bzw. \"export LANG=de\" (ksh, bash)\n",
	    __FILE__, __LINE__);
    exit(EXIT_FAILURE);
  } */

  /*___ Bildschirm-Initialisierungs-Funktion merken _________________________*/

  initScreen = initScr;

  /*___ Je nach User-Interface Bildschirm initialisieren ____________________*/

  switch (errui_)
  {
    case UI_Plain:
    break;

#ifdef	USE_CURSES
    case UI_Curses:
      /*
       * Verwendet wird die ncurses-Library in Verbindung mit
       * der readline-Library zum Einlesen einer Kommandozeile
       * (siehe Funktion ErrorInput).
       * Dazu ist folgendes zu beachten:
       * - VOR Aufruf von readline() muss man mit endwin()
       *   den curses-Modus verlassen, damit innerhalb von readline()
       *   alle Tasten und Terminal-Funktionen laufen
       * - das fuehrt bei manchen Terminals (insbesondere xterm)
       *   dazu, dass der beim Start des Programms sichtbare
       *   Bildschirminhalt wiederhergestellt wird (und damit der
       *   aktuelle Bildschirminhalt nicht sichtbar ist)
       * - als Abhilfe wird das Terminal in diesem Fall immer auf
       *   ein "relativ dummes" Standard-Terminal gesetzt (z.B. vt100)
       *
       * Ein weiterer Vorteil des "dummen" Terminals ist, dass die
       * Taste BACKSPACE unabhaengig von "stty erase '^H'" auch unter
       * Linux funktioniert. Corriger la fortune ... ;-)
       */
      
      if (strstr("xterm", getenv("TERM")) != NULL)
        putenv("TERM=vt100");
	
      (void)initscr();
      cbreak();
      echo();
      intrflush(stdscr, FALSE);
      keypad(stdscr, TRUE);

      stsstart = 0;
      stslines =	 Y_MAXSTATUS + 1;
      msgstart =	 Y_MAXSTATUS + 1;
      msglines = LINES - Y_MAXSTATUS - 3;
      cmdstart = LINES - 1;

      msgwin   = subwin(stdscr, msglines, COLS, msgstart, 0);
      cmdwin   = subwin(stdscr,        1, COLS, cmdstart, 0);

      scrollok(stdscr, FALSE);
      scrollok(msgwin, TRUE);
      scrollok(cmdwin, FALSE);
      wmove   (stdscr,		0, 0);
      wmove   (msgwin, msglines-1, 0);
      wmove   (cmdwin,		0, 0);

      initScreen(LINES, COLS);
    break;
#endif

#ifdef	USE_TCLTK
    case UI_TclTk:
      initScreen(80, 25);
    break;
#endif

    default:
      fprintf(stderr, TXT("Unknown user interface, terminating."));
    exit(EXIT_FAILURE);
  }

  SignalInstall(SIGINT  , ErrorCatchInt);
  SignalInstall(SIGTERM , ErrorCatchTerm);
#ifdef	USE_CURSES
  SignalInstall(SIGWINCH, ErrorCatchWinch);
#endif

#ifdef	USE_THREADS
  MutexInit(&errlock_, NULL);
#endif

#ifdef	USE_READLINE
  /*
   * GNU readline() veraendert die Terminal-Settings (stty).
   * Dadurch werden die Tasten fuer wichtige Signale (z.B.
   * INTerrupt <Ctrl-C> und SUSPend <Ctrl-Z>) auf "undefiniert"
   * gesetzt. Ergo: beides geht nicht mehr :-(
   *
   * Corriger la fortune:
   * Hier werden die aktuellen stty-Settings in einem String
   * gespeichert (stty_reset) und in der Funktion ErrorInput()
   * nach dem Aufruf von GNU readline() wieder zurueckgesetzt.
   */
  {
    FILE *pipe;

    /*___ Default setzen, falls gleich was schief laeuft ____________________*/

    strcpy(stty_reset, "stty intr '^C' susp '^Z'");

    /*___ Kommando zum Zuruecksetzen der aktuellen stty-Settings erzeugen ___*/

    if ((pipe = popen("echo \"stty `stty -g`\"", "r")) != NULL)
    {
      fgets(stty_reset, sizeof(stty_reset)-1, pipe);
      pclose(pipe);
    }
  }
#endif	/* USE_READLINE */
}

/*---------------------------------------------------------------------------*\
 *		Error-Modul schliessen					     *
\*---------------------------------------------------------------------------*/
void		ErrorDone()
{
  ErrorLogOff();

  switch (errui_)
  {
#ifdef	USE_CURSES
    case UI_Curses:
      delwin(msgwin);
      delwin(cmdwin);
      move(LINES-1, 0);
      clrtobot();
      refresh();
      endwin();
    break;
#endif	/* USE_CURSES */

    default:
    break;
  }

#ifdef	USE_THREADS
  MutexDestroy(&errlock_);
#endif
}

/*---------------------------------------------------------------------------*\
 *		Error-Logging anschalten				     *
\*---------------------------------------------------------------------------*/
void		ErrorLogOn(
char	       *name)
{
  ErrorLogOff();

  ErrorLock();
  logFile = fopen(name, "w");
  ErrorUnlock();

  if (logFile == NULL)
    Message((TXT("Error writing log file \"%s\""), name));
  else
    Message((TXT("Message logging to file \"%s\" activated"), name));
}

/*---------------------------------------------------------------------------*\
 *		Error-Logging ausschalten				     *
\*---------------------------------------------------------------------------*/
void		ErrorLogOff()
{
  if (logFile != NULL)
  {
    Message((TXT("Message logging disabled")));

    ErrorLock();
    fclose(logFile);
    logFile = NULL;
    ErrorUnlock();
  }
}

/*---------------------------------------------------------------------------*\
 *		Error-Logging speichern (flush)				     *
\*---------------------------------------------------------------------------*/
void		ErrorLogFlush()
{
  if (logFile != NULL)
  {
    ErrorLock();
    fflush(logFile);
    ErrorUnlock();
  }
}

/*---------------------------------------------------------------------------*\
 *		Meldungen anschalten					     *
\*---------------------------------------------------------------------------*/
void		ErrorMsgOn()
{
  msgOn = TRUE;
  Message((TXT("Screen messages activated")));
}

/*---------------------------------------------------------------------------*\
 *		Meldungen ausschalten					     *
\*---------------------------------------------------------------------------*/
void		ErrorMsgOff()
{
  Message((TXT("Screen messages disabled")));
  msgOn = FALSE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ErrorMessage	- Ausgabe einer Meldung			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : format	  (i  ) - printf Format-String			     *
 *		...	  (i  ) - Argumente				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 01-03-95	- written by Peter Ellsiepen		     *
 *		21-02-96	- Erweiterung auf curses-Benutzung	     *
 *		18-05-97	- Erweiterung auf Tcl/Tk-Benutzung	     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ErrorMessage(char *format, ...)
{
  static __thread TCount count = 0;
  va_list	list;

  ErrorLock();

  if (msgOn)
  {
    count++;

    switch (errui_)
    {
      case UI_Plain:
	VA_START(list, format);
	vfprintf(stderr, format, list);
	va_end(list);
#ifdef EBUG // Meldungen werden direkt rausgeschrieben
      fflush(stderr);
      fflush(stdout);
#endif
      break;
      

#ifdef	USE_CURSES
      case UI_Curses:
      {
	char	msg[1024];

	VA_START(list, format);
	vsprintf(msg, format, list);
	va_end(list);
	PrintMore(msg);
      }
      break;
#endif

#ifdef	USE_TCLTK
      case UI_TclTk:
      {
	char	msg[1024];

	VA_START(list, format);
	vsprintf(msg, format, list);
	va_end(list);
	TclTkMessage(msg);
      }
      break;
#endif

      default:
      break;
    }

    if (count % ERROR_FLUSH_COUNT == 0)
    {
      count = 0;
      ErrorFlush();
    }
  }

  if (logFile != NULL)
  {
    VA_START(list, format);
    vfprintf(logFile, format, list);
    va_end(list);
#ifdef EBUG // Meldungen werden direkt rausgeschrieben
      fflush(logFile);
#endif
  }

  ErrorUnlock();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ErrorOutput	- Ausgabe eines Fehlers			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : format	  (i  ) - printf Format-String			     *
 *		...	  (i  ) - Argumente				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 01-03-95	- written by Peter Ellsiepen		     *
 *		21-02-96	- Erweiterung auf curses-Benutzung	     *
 *		18-05-97	- Erweiterung auf Tcl/Tk-Benutzung	     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ErrorOutput(char *format, ...)
{
  va_list	list;

  ErrorLock();

  switch (errui_)
  {
    case UI_Plain:
      VA_START(list, format);
      vfprintf(stderr, format, list);
      va_end(list);
    break;

#ifdef	USE_CURSES
    case UI_Curses:
    {
      char	msg[1024];

      VA_START(list, format);
      vsprintf(msg, format, list);
      va_end(list);
      PrintMore(msg);
    }
    break;
#endif

#ifdef	USE_TCLTK
    case UI_TclTk:
    {
      char	msg[1024];

      VA_START(list, format);
      vsprintf(msg, format, list);
      va_end(list);
      TclTkMessage(msg);
    }
    break;
#endif

    default:
    break;
  }

  if (logFile != NULL)
  {
    VA_START(list, format);
    vfprintf(logFile, format, list);
    va_end(list);
  }

  ErrorUnlock();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ErrorInput	- Einlesen einer Eingabe-Zeile		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : prompt	  (i  ) - Prompt vor der Eingabe		     *
 *		s	  (  o) - String				     *
 *		n	  (i  ) - Laenge				     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 21-02-96	- written by Peter Ellsiepen		     *
 *		09-11-99	- P.E.: Kombination ncurses/readline         *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		ErrorInput(
char	       *prompt,
char	       *s,
int		n)
{
  TBool		ok;

  s[0]    = '\0';        /* Feldinitialisierung fuer "if (s[0]..."   	     */ 
  switch (errui_)
  {
    case UI_Plain:
#ifdef	USE_READLINE_PLAIN
      ok = ReadLine(prompt, s, n);
#else	/* !USE_READLINE_PLAIN */
      /*--- TERES: Abfangen ob nur leerer Prompt ---*/
      if (s[0] != '\0')
      { 
	ErrorOutput(prompt);
      }
      ok = (fgets(s, n, stdin) != NULL);
#endif	/* !USE_READLINE_PLAIN */
    break;

#ifdef	USE_CURSES
    case UI_Curses:
      ErrorLock();

#ifdef	USE_READLINE
      wmove(cmdwin, 0, 0);
      wclrtoeol(cmdwin);
      refresh();
      endwin();
      ok = ReadLine(prompt, s, n);
      refresh();
#else	/* !USE_READLINE */
      mvwprintw(cmdwin, 0, 0, prompt);
      wclrtoeol(cmdwin);
      ok = (wgetnstr(cmdwin, s, n) != ERR);
#endif	/* !USE_READLINE */

      redrawwin(msgwin);
      redrawwin(cmdwin);
      redrawwin(stdscr);
      ErrorUnlock();
    break;
#endif	/* USE_CURSES */

#ifdef	USE_TCLTK
    case UI_TclTk:
      fprintf(stderr, TXT("ErrorInput called in Tcl/Tk mode, terminating."));
    exit(EXIT_FAILURE);
#endif	/* USE_TCLTK */

    default:
      fprintf(stderr, TXT("ErrorInput called in unknown mode, terminating."));
    exit(EXIT_FAILURE);
  }

#ifdef	USE_READLINE
  /*
   * Terminal zuruecksetzen (siehe Erklaerung in ErrorInit)
   */
#ifndef	USE_READLINE_PLAIN
  if (errui_ != UI_Plain)
#endif
  if (system(stty_reset) == -1)
    Error((TXT("system call to stty command failed")));
#endif	/* USE_READLINE */

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ErrorGotoXY	- Position im Status-Fenster setzen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : x	  (i  ) - x-Position				     *
 *		y	  (i  ) - y-Position				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ErrorGotoXY(
TIndex		x,
TIndex		y)
{
  cur_x = x;
  cur_y = y;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ErrorStatus	- Ausgabe einer Status-Meldung		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : format	  (i  ) - printf Format-String			     *
 *		...	  (i  ) - Argumente				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ErrorStatus(char *format, ...)
{
  va_list	list;

  switch (errui_)
  {
    case UI_Plain:
      /*
       * Dies wird einfach ignoriert ...
       */
    break;

#ifdef	USE_CURSES
    case UI_Curses:
    {
      char	msg[1024];

      VA_START(list, format);
      vsprintf(msg, format, list);
      va_end(list);
      if (cur_y <= stslines)		/* Im richtigen Fenster?	     */
      {
	mvprintw(cur_y-1, cur_x-1, msg);
      }
      else if (cur_y == LINES-1)	/* Zeile ueber Kommandozeile?	     */
      {
	mvprintw(cur_y-1, cur_x-1, msg);
      }
      else
      {
	Warning((TXT("Bad output to status window at x=%d,y=%d:\n\t\t\t%s"),
		  cur_x, cur_y, msg));
      }
    }
    break;
#endif

#ifdef	USE_TCLTK
    case UI_TclTk:
    {
      char	msg[1024];

      VA_START(list, format);
      vsprintf(msg, format, list);
      va_end(list);
      TclTkStatus(cur_x, cur_y, msg);
    }
    break;
#endif

    default:
    break;
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ErrorFlush	- Ausgabe-Puffer leeren			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ErrorFlush()
{
  switch (errui_)
  {
    case UI_Plain:
      fflush(stderr);
    break;

#ifdef	USE_CURSES
    case UI_Curses:
      wrefresh(msgwin);
      refresh();
    break;
#endif

#ifdef	USE_TCLTK
    case UI_TclTk:
      TclTkFlush();
    break;
#endif

    default:
    break;
  }
}

/*______________________________ End of File ________________________________*/
