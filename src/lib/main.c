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
 *	Description:	Main module and definitions of global macros
 *
 *	File name:	$RCSfile: main.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/main.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.2 $ ($State: Exp $)
 *	Date:		$Date: 2001/02/22 08:47:17 $
 *
 *---------------------------------------------------------------------------*
 * $Log: main.c,v $
 * Revision 4.2  2001/02/22 08:47:17  ammann
 * Neuer Befehl writetec fuer Tecplot-Ausgabe + neue Funktion FileWriteTec
 *
 * Revision 4.1  2000/10/10 14:23:29  ammann
 * Neuer Befehl "ugwrite", der FE-Netz im UG-Format (name.mesh, name.bnd)
 * rausschreibt
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.40  1999/12/21 12:58:54  ammann
 * Bug bei Reihenfolge beim Status lesen: Aufruf von MainDaeConnect mit
 * Initialisierung der Toleranzen etc. erst NACH dem Lesen des Netzes
 *
 * Revision 3.39  1999/12/02 13:47:59  ellsiepe
 * Generell Auswerten der Randbedingungen, falls GEOMETRY-Datei vorhanden
 *
 * Revision 3.38  1999/12/01 16:15:51  ellsiepe
 * Unsinnige Abfrage bei Kommando "resid" verhindert Status laden ...
 *
 * Revision 3.37  1999/11/17 15:20:30  ellsiepe
 * Kommando "resid (re)": Berechnen eines Residuums (Aktualisierung int. Var.)
 *
 * Revision 3.36  1999/11/16 11:55:36  ellsiepe
 * Aufruf von ErrorInit() in PandasInit() korrigiert (fuer PANDAS als Lib)
 *
 * Revision 3.35  1999/11/16 11:43:06  ellsiepe
 * Veraenderung der Fenstergroesse im CURSES-Modus moeglich
 * (ACHTUNG: Bug in ncurses-Library: neue Spaltenzahl --> core dump !!!)
 *
 * Revision 3.34  1999/11/15 16:30:28  ellsiepe
 * - ErrorInit gibt die Zeilenzahl des Terminals zurueck, dadurch Entkopplung
 *   der anderen PANDAS-Module von der CURSES/NCURSES-Bibliothek (-> MainInit)
 * - Beim Aufruf von Shell-Befehlen (PANDAS-Kommando "shell") werden in
 *   der Funktion RunShell alle Ausgaben (auch standard error) auf das PANDAS-
 *   Ausgabefenster umgeleitet (unterschiedl. Behandlung von csh/sh)
 *
 * Revision 3.33  1999/11/04 10:16:26  ellsiepe
 * Neue set-Parameter doequil, fillin, permtol, droptol
 *
 * Revision 3.32  1999/02/19 19:14:52  ellsiepe
 * Anpassungen, damit PANDAS 3D wieder laeuft
 *
 * Revision 3.31  1999/02/19 16:58:09  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.30  1999/02/16 20:49:02  ellsiepe
 * - Neue Zeitintegrationsverfahren ("dae set method")
 * - Neue Macros "dae coeff" und "dae check": Koeffizienten anzeigen / pruefen
 *
 * Revision 3.29  1999/02/02 09:43:16  ammann
 * Namesaenderung: MAX_S -> MAX_STAGES (wegen UG-Schnittstelle)
 *
 * Revision 3.28  1999/01/25 12:56:08  ellsiepe
 * Abfangen von ungueltigen Eingaben bei "prfnode" (Profil-Optimierung)
 *
 * Revision 3.27  1999/01/15 17:56:04  ellsiepe
 * Variable "height" in PandasInit nicht benutzen!
 *
 * Revision 3.26  1999/01/15 15:56:56  ellsiepe
 * Neue Funktionen PandasInit/PandasDone fuer Nutzung der PANDAS-Lib
 * durch beliebige Fremdprogramme, z.B. FEAP, LS-DYNA, ug, ...
 *
 * Revision 3.25  1999/01/15 15:17:41  ellsiepe
 * Neue Set-Macro-Typen MS_Estim und MS_Refine; korrekte Einbindung von
 * MS_Method, MS_Precond, MS_Solver, MS_Matrix in TMacroSetType
 *
 * Revision 3.24  1998/12/07 15:43:26  ellsiepe
 * PANDAS automatisch auf nice-Wert 20 setzen ... vielleicht hilft's
 *
 * Revision 3.23  1998/12/07 13:04:46  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.22  1998/12/02 16:26:16  ellsiepe
 * Macro-Definition fuer PANDAS/PHYS> Untermenue im Hauptmenue ergaenzt
 *
 * Revision 3.21  1998/12/02 13:02:36  ellsiepe
 * - Vereinheitlichung von Kommando-Namen, z.T. Neuzuordnung
 * - Kommandos "quit" und "exit" funktionieren in jedem Untermenue
 * - Neues Untermenue PANDAS/PHYS> fuer Kommandos in Physik-Modulen
 *
 * Revision 3.20  1998/12/01 19:27:32  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.19  1998/09/14 18:48:00  ellsiepe
 * Bugfix wegen Stackueberlauf in DefMacros (String txt[] zu kurz!)
 * Setzen des Problemnamens (Anzeige links oben) in Funktion DefProblem
 *
 * Revision 3.18  1998/09/13 13:14:11  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
 * Revision 3.17  1998/09/11 14:44:56  ellsiepe
 * - Neue Macros "prfopt" und "set prfnode" zur Bestimmung eines optimalen
 *   Startknotens beim Profilloeser (moeglichst kleine Bandbreite)
 * - Neue Funktion MainInitExec fuer Aufruf in AppInitialize (Start-Scripten)
 *
 * Revision 3.16  1998/09/07 13:21:05  ellsiepe
 * Updates wegen 3-d Kompatibilitaet (2)
 *
 * Revision 3.15  1998/09/07 13:18:06  ellsiepe
 * Updates wegen 3-d Kompatibilitaet
 *
 * Revision 3.14  1998/08/12 08:48:54  ellsiepe
 * Neuer Parameter "emergency" in MainDone zur Kennzeichnung von kill -TERM
 * Einbindung von Adaptivitaet mit Wiedervernetzung (Martin Ammann) -ALPHA-
 *
 * Revision 3.13  1998/06/30 10:27:41  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.12  1998/06/29 09:32:38  ellsiepe
 * Initialisierungs-Ablauf in main.c ueberarbeitet (ALPHA-Version!)
 *
 * Revision 3.11  1998/06/16 14:14:32  ellsiepe
 * Lizenzueberpruefung vor Start von PANDAS
 *
 * Revision 3.10  1998/06/04 15:10:04  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.9  1998/04/29 18:53:03  ellsiepe
 * Keine Leerzeilen bei Ausgaben in GNUPLOT-Datei (immer '#' am Anfang!)
 *
 * Revision 3.8  1998/04/15 12:42:52  ellsiepe
 * Neuer Name fuer Standar-Log-Datei: "<problem>.log" (default: <problem>="out")
 * Vorhandene Datei "<problem>" wird umbenannt in "<problem>.bak"
 *
 * Revision 3.7  1998/03/20 10:14:33  ellsiepe
 * Eigenwert-Analyse der Element-Matrizen (neues Macro "eigen")
 *
 * Revision 3.6  1998/02/27 17:36:39  ellsiepe
 * Bug in MainSave/MainLoad: Netz speichern (BisectSave/BisectLoad) nur in 2D
 *
 * Revision 3.5  1998/02/27 14:16:36  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.4  1998/02/23 15:40:36  eipper
 * Auswerten der programmierten Randbedingungen auch in 3d
 * Makro "bounds" zum Auswerten der RB
 * Dummy-Aufruf fuer vis in 3d
 *
 * Revision 3.3  1998/01/13 21:33:17  ellsiepe
 * Neues Kommando "break" zum Ausloesen einer Unterbrechung (wie Ctrl-C)
 *
 * Revision 3.2  1997/12/20 18:37:02  ellsiepe
 * Multi-Threading Unterstuetzung mit Mutexen fuer kritische Bereiche
 *
 * Revision 3.1  1997/10/06 16:16:05  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.3  1997/10/06 15:00:45  ellsiepe
 * Angabe von <shape_type> und <phys_type> bei Macro "meshgen" ist optional
 *
 * Revision 3.0.2.2  1997/09/23 14:08:43  ellsiepe
 * Neues Datenformat MTV: Netz-Ausgabe fuer PlotMTV (z.B. 3D-Plots ueber Netz)
 *
 * Revision 3.0.2.1  1997/09/03 15:07:10  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Speicherstatistik: Neues Kommando "mem" zum Anzeigen der Speicherauslastung
 * Logfile: Am Anfang wird IMMER die Datei "log" geoeffnet wg. Startmeldungen
 *
 * Revision 3.0  1997/08/27 16:51:41  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.16  1997/08/27  16:49:26	ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.15  1997/08/14  14:19:25	ellsiepe
 * Tippfehler MacroDefSUB bereinigt: MacroDefSub
 *
 * Revision 2.14  1997/08/14  13:57:26	ellsiepe
 * Abspeichern/Laden aller "set"-Parameter (Status: MainSave/MainLoad)
 * String-Eingabe von "method", "precond", "solver" und "matrix"
 * Bei fatalern Fehlern Abspeichern von Netz UND Status
 * Anpassungen fuer Ortsadaptivitaet
 *
 * Revision 2.13  1997/07/02  09:21:30	ellsiepe
 * Auswertung der Randbedingungen nur bei DIM=2
 *
 * Revision 2.12  1997/06/23  17:12:09	ellsiepe
 * Verwendung von ZERO statt 0.0
 * Richtige Zeitangabe beim Schreiben ("write") und bei Randbedingungen
 *
 * Revision 2.11  1997/06/19 11:40:26  ellsiepe
 * Aenderung der Logik beim Einlesen von Dateien (RunRead)
 * Netzgenerator ist nun im Modul TRIANGLE (TriangleMeshGen)
 *
 * Revision 2.10  1997/06/15  17:44:53	ellsiepe
 * Vektor dae->vec.qp existiert NICHT bei Implizit Euler (MainDaeRestart)
 *
 * Revision 2.9  1997/06/15 16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.8  1997/05/21 13:35:23  ellsiepe
 * Einbindung von Tcl/Tk als User-Interface
 * Neue Macros "shell" (Unix-Aufruf) und "logo" (Hintergrundbild)
 * Suchen und bearbeiten einer Start-Datei .pandasrc bzw. ~/.pandasrc
 *
 * Revision 2.7  1997/05/10  16:30:39  ellsiepe
 * Verfeinertes Debugging: Negativer Level fuer Element-Routinen
 *
 * Revision 2.6  1997/05/10  16:02:31  ellsiepe
 * Globale Variable debug_ ist TIndex statt TBool (Debugging-Level)
 *
 * Revision 2.5  1997/05/09  15:25:44  ellsiepe
 * MainDaeConnect ruft DaeDone auf (Freigabe aller dynamischen Daten)
 *
 * Revision 2.4  1997/04/22  10:57:42  ellsiepe
 * Kleine Korrekturen fuer 3D (me_ezz und me_nvb weg)
 *
 * Revision 2.3  1997/04/21  18:31:04  ellsiepe
 * Aufnahme des Verfahrens Cash 3(2) mit steif genauem Schaetzer (P.Fritzen)
 * Eingabe des Verfahrens auch ueber den Namen
 *
 * Revision 2.2  1997/04/20  14:17:54  ellsiepe
 * Bug in RunInit: History-Variablen duerfen NICHT neu angelegt werden
 *
 * Revision 2.1  1997/04/15  20:58:42  ellsiepe
 * Ueberarbeitung der Module Main, DaeSolve und DaeLocal
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.24  1997/04/07  14:20:37	ellsiepe
 * Ausgabe der Anzahl lokaler FCN-/JAC-Auswertungen
 *
 * Revision 1.23  1997/04/01  16:04:48	ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.22  1996/12/10  16:45:50	ellsiepe
 * Dummy-Routine MAIN__ fuer FORTRAN mit f2c-Uebersetzung (Linux)
 *
 * Revision 1.21  1996/11/26  20:33:17	ellsiepe
 * Bug beim Speichern/Laden des Status: Nach dem Laden initialisieren
 *
 * Revision 1.20  1996/11/26  09:35:12	ellsiepe
 * Neue "Schrittweitensteuerung" ueber Newton-Schritte (ncontrol, nstepxxx)
 *
 * Revision 1.19  1996/11/15  20:41:30	ellsiepe
 * Ueberarbeitung der printf/scanf-Formate: Benutze Makros PF_../SF_..
 *
 * Revision 1.18  1996/11/12  18:26:12	ellsiepe
 * Schreiben des Problem-Namens nur direkt nach der Element-Datei
 *
 * Revision 1.17  1996/11/12  13:54:52	ellsiepe
 * Kanten-Benutzung nur im 2D-Fall
 *
 * Revision 1.16  1996/11/12  13:26:40	ellsiepe
 * BoundaryInit nur im 2D-Fall aufrufen
 *
 * Revision 1.15  1996/11/11  19:36:27	ellsiepe
 * Abschneiden der Endung vom Problemnamen (nicht nur ".descr" sondern ".*")
 * Mehrfache Initialisierung verhindern
 *
 * Revision 1.14  1996/11/06  18:42:48	ellsiepe
 * Anpassung an Aenderungen im Modul Mesh
 * Explizite Typecasts bei enum/int-Mischung
 * Zeitangaben muessen long statt int sein
 * Auswertung der Randbedingungen (experimentell) im Macro meshgen (t=0)
 *
 * Revision 1.13  1996/08/27  10:05:46	ellsiepe
 * Umstellung der History-Variablen fuer RK: Speicherung auf allen Stufen
 *
 * Revision 1.12  1996/08/01  09:46:04	ellsiepe
 * ProfNodeRenumber nur aufrufen, falls MA_USE_PROFILE gesetzt ist
 *
 * Revision 1.11  1996/07/30  17:06:55	ellsiepe
 * Kommentare / TABs
 * Macro-Definitionen aus den Modulen DaeSolve, Newton und Matrix
 * Anzeige von Physik und Ansatz statt Bandbreite und Zeilenlaenge
 * Ausgaben in die Haupt-Ausgabedatei stark erweitert
 *
 * Revision 1.10  1996/07/03  14:31:10	ellsiepe
 * LCLint-Korrekturen
 * Macros 'meshout' und 'meshgen' nur bei DIM=2
 *
 * Revision 1.9  1996/06/17  09:52:43  ellsiepe
 * Neues Macro 'meshout' zur Ausgabe des Netzes (GNUPLOT/XFIG)
 * Macro 'mesh' umbenannt in 'meshgen'
 *
 * Revision 1.8  1996/06/11  14:28:26  ellsiepe
 * Beschriftung fuer Fehlerindikator korrigiert: "Quot. err/tol"
 *
 * Revision 1.7  1996/06/11  13:43:54  ellsiepe
 * Neues Macro 'mesh' fuer Netzgenerierung mit Dreiecken
 *
 * Revision 1.6  1996/04/30  07:50:18  ellsiepe
 * Globales Debugging-Flag (debug)
 *
 * Revision 1.5  1996/04/17  10:44:23  ellsiepe
 * Status des Moduls FEM mit abspeichern/laden (FemSave/FemLoad)
 *
 * Revision 1.4  1996/04/04  08:39:12  ellsiepe
 * lint cleanup
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  19:38:08  ellsiepe
 * "Taufe"; viele neue Macros ...
 *
 * Revision 1.1  1996/02/15  21:21:15  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: main.c,v 4.2 2001/02/22 08:47:17 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "main.h"			/* prototyping			     */

#include <stdio.h>			/* C-Bibliotheks-Funktionen	     */
#include <errno.h>
#include <fcntl.h>
#include <unistd.h>
#include <limits.h>
#include <time.h>
#include <sys/types.h>
#include <sys/times.h>


#include "basis.h"			/* PANDAS-Bibliotheks-Funktionen     */
#include "boundary.h"
#include "daesolve.h"
#include "error.h"
#include "fem.h"
#include "files.h"
#include "getopt.h"
#include "macro.h"
#include "matrix.h"
#include "mesh.h"
#if	(DIM==2)
#include "me_nvb.h"
#endif
#include "me_rem.h"
#if	(DIM==2)
#include "me_tri.h"
#endif
#include "mkgrid.h"
#include "newton.h"
#include "phys.h"
#include "tensor.h"
#include "text.h"
#include "threads.h"



/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread char		mainProgram_[MAX_FILENAME] = "";
__thread char		mainProblem_[MAX_FILENAME] = "out";
__thread TDaeData	mainDaeData_;

__thread TBool		mainEndAll_  = FALSE;		/* Programm-Ende?	     */
__thread int		mainEndCode_ = EXIT_SUCCESS;	/* Programm-Exitcode	     */

__thread TBool		stepRunning_ = FALSE;		/* Zeitschritt laeuft	     */
#ifdef	USE_THREADS
__thread TThread		stepThread_;			/* Thread fuer die Rechnung  */
#endif

__thread TBool           useWS = FALSE;                  /* WebServer benutzen?       */
__thread TBool           stopServer = FALSE;             /* WebServer laeuft          */
__thread long long       simID = 0;                      /* Simulations ID            */
__thread char            cSimID[20] = "";
__thread char            cProblemName[100] = "";
__thread TIndex          WSexitCode = 0;
__thread char            WSerrorMsg[100] = "";

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

// pointer on DAE data will now be assigned in each function which needs it because of error message:
// 'error: initializer element is not constant'
//static __thread PDaeData dae	     = &mainDaeData_;	/* Daten des DAE-Solvers     */

static __thread FAppInit appInit      = NULL;		/* Initialisierungs-Funktion */

static	__thread char	prompt[20]   = "PANDAS> ";	/* Prompt fuer Kommandozeile */
static	__thread char	problem[MAX_FILENAME] = "";	/* Problem-Name (eingelesen) */

static	__thread char	cmd_init[256] = "";		/* Initialisierungs-Kommando */
						/* auf Kommandozeile (-c)    */

static	__thread FILE   *out_file = NULL;		/* Haupt-Ausgabe-Datei	     */
static	__thread TBool	out_pipe = FALSE;

static	__thread TBool	log_flag = FALSE;		/* Meldungen in Log-Datei?   */
static	__thread char	log_name[MAX_FILENAME] = "";	/* Dateiname	Log-Datei    */

static	__thread TBool	scr_flag = TRUE;		/* Bildschirmmeldungen an/aus*/

static	__thread FILE   *isv_pipe = NULL;		/* Pipe zum Programm isvas3  */
static	__thread char   *isv_name = NULL;

static	__thread TBool	quadtec  = FALSE;		/* Ausg. Tecplot quad. Ans.? */
static	__thread TBool	gziptec  = FALSE;		/* Komprim. Tecplot Ausgabe? */

#ifdef	MA_USE_PROFILE
static	__thread TIndex	prfnode  = 0;			/* Startknoten Profil-Optim. */
#endif



/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#ifdef	USE_THREADS
#define IsStepThread()	ThreadEqual(ThreadSelf(), stepThread_)
#else
#define IsStepThread()	TRUE
#endif

/*===========================================================================*\
 *------------- Static Prototypes -------------------------------------------*
\*===========================================================================*/

#ifndef DONT_CHECK_LICENSE
STATIC( void,	CheckLicense,	(void));
#endif

STATIC( void,	InitScreen,	(TCount lines, TCount cols));
STATIC( void,	LinDisplay,	(void));
STATIC( void,	NwtDisplay,	(void));

STATIC( TBool,	SetMethod,	(char *arg, TMacroSetType type, Pointer data));
STATIC( void,	ShowMethod,	(char *out, TMacroSetType type, Pointer data));
STATIC( TBool,	SaveMethod,	(FILE *f, Pointer data, TBool binary));
STATIC( TBool,	LoadMethod,	(FILE *f, Pointer data, TBool binary));
#ifdef	MA_USE_SPARSKIT
STATIC( TBool,	SetPrecond,	(char *arg, TMacroSetType type, Pointer data));
STATIC( void,	ShowPrecond,	(char *out, TMacroSetType type, Pointer data));
STATIC( TBool,	SavePrecond,	(FILE *f, Pointer data, TBool binary));
STATIC( TBool,	LoadPrecond,	(FILE *f, Pointer data, TBool binary));
STATIC( TBool,	SetSolver,	(char *arg, TMacroSetType type, Pointer data));
STATIC( void,	ShowSolver,	(char *out, TMacroSetType type, Pointer data));
STATIC( TBool,	SaveSolver,	(FILE *f, Pointer data, TBool binary));
STATIC( TBool,	LoadSolver,	(FILE *f, Pointer data, TBool binary));
#endif	/* MA_USE_SPARSKIT */
STATIC( TBool,	SetMatrix,	(char *arg, TMacroSetType type, Pointer data));
STATIC( void,	ShowMatrix,	(char *out, TMacroSetType type, Pointer data));
STATIC( TBool,	SaveMatrix,	(FILE *f, Pointer data, TBool binary));
STATIC( TBool,	LoadMatrix,	(FILE *f, Pointer data, TBool binary));

STATIC( TBool,	RunSave,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunLoad,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunMem,		(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunShell,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunLogo,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunLogMsg,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunLogCmd,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunScrMsg,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunRead,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunWrite,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunUGWrite,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunInit,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunStep,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunGo,		(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunBreak,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunResidual,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunCoeff,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunCheck,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunIsvas,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunWritetec,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunTanDiscrete,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunMeshOut,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunBounds,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunPrfOpt,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunRenum,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunSubDir,	(TIndex self, int argc, char *argv[]));
STATIC( TBool,	RunReturn,	(TIndex self, int argc, char *argv[]));

STATIC( void,	DefMacros,	(void));
STATIC( void,	DefProblem,	(char *));


/*===========================================================================*\
 *------------- Static Functions (1) ----------------------------------------*
\*===========================================================================*/

#ifndef DONT_CHECK_LICENSE
/*---------------------------------------------------------------------------*\
 *		"Lizenz" pruefen, d.h. IP-Domain 129.69.106.xx		     *
\*---------------------------------------------------------------------------*/
static	void	CheckLicense()
{
  TBool		ok;
struct hostent *hostent;
  char		hostname[256];

  hostent = NULL;

  ok = (gethostname(hostname, sizeof(hostname)) == 0)
    && ((hostent = gethostbyname(hostname)) != NULL);

  if (!ok)
  {
    Fatal(("Error in gethostname/gethostbyname"));
  }

  ok = (unsigned char)hostent->h_addr[0] == 129
    && (unsigned char)hostent->h_addr[1] == 69
    && (unsigned char)hostent->h_addr[2] == 106;

  if (!ok)
  {
    Fatal(("No license"));
  }

  Message(("License found for %s", hostent->h_name));
}
#endif	/* DONT_CHECK_LICENSE */

/*---------------------------------------------------------------------------*\
 *		Bildschirmaufbau festlegen				     *
\*---------------------------------------------------------------------------*/
static	void	InitScreen(
TCount		lines,
TCount		cols)
{
  TCount	height = Y_MAXSTATUS;

#ifdef	USE_CURSES
  if (errui_ == UI_Curses)
  {
    char       *s;
    TIndex	i;

    AllocNew(s, char, cols);
    for (i=0 ; i<cols ; i++)
      s[i] = '-';
    s[cols-1] = '\0';

      OutputNoXY((cols-9)/2,	  1, ("PANDAS %dD", DIM));

    OutputNoXY( 1        ,	  2, ("%s", s));
    OutputNoXY( 1        , height+1, ("%s", s));
    OutputNoXY( 1        ,  lines-1, ("%s", s));

    if (cols < 80)
      Warning((TXT("Please use window with >= 80 columns")));

    Free(s);
  }
#endif

  OutputNoXY(X_STATUS_TXT, Y_PROBLEM  , (TXT("Problem  :")));
  OutputNoXY(X_STATUS_TXT, Y_PHYSICS  , (TXT("Physics 1:")));
  OutputNoXY(X_STATUS_TXT, Y_SHAPE    , (TXT("Shape   1:")));
  OutputNoXY(X_STATUS_TXT, Y_NODES    , (TXT("Nodes    :")));
  OutputNoXY(X_STATUS_TXT, Y_ELEMS    , (TXT("Elements :")));
#if	(DIM==2)
  OutputNoXY(X_STATUS_TXT, Y_EDGES    , (TXT("Edges    :")));
#else
  OutputNoXY(X_STATUS_TXT, Y_SURFS    , (TXT("Surfaces :")));
#endif
  OutputNoXY(X_STATUS_TXT, Y_DOFS     , (TXT("D.O.F.'s :")));

  OutputNoXY(X_STATUS_TXT, Y_ACTELEM  , (TXT("# El./GP :")));

  OutputNoXY(X_STATUS_TXT, Y_CPUTIME  , (TXT("CPU time :")));
  OutputNoXY(X_STATUS	 , Y_CPUTIME  ,     ("%-11s", "00:00:00"));

  OutputNoXY(X_COUNTS_TXT, Y_METHOD   , (TXT("Time method:")));
  OutputNoXY(X_COUNTS_TXT, Y_SOLVER   , (TXT("Lin. solver:")));
  OutputNoXY(X_COUNTS_TXT, Y_STEPS    , (TXT("Time step  :")));
  OutputNoXY(X_COUNTS_TXT, Y_STAGE    , (TXT("Stage in RK:")));
  OutputNoXY(X_COUNTS_TXT, Y_NEWTON   , (TXT("Newton step:")));
  OutputNoXY(X_COUNTS_TXT, Y_JACEVS   , (TXT("# JAC evals:")));
  OutputNoXY(X_COUNTS_TXT, Y_FCNEVS   , (TXT("# FCN evals:")));

  OutputNoXY(X_COUNTS_TXT, Y_NS0SJS   , (TXT("J_S - nS_0S:")));

  OutputNoXY(X_COUNTS_TXT, Y_LOAD     , (TXT("Load factor:")));
  OutputNoXY(X_COUNTS	 , Y_LOAD     ,     ("%11.4G", 1.0));

  OutputNoXY(X_VALUES_TXT, Y_TIME     , (TXT("Time     t   :")));
  OutputNoXY(X_VALUES_TXT, Y_TEND     , (TXT("Final t. tend:")));
  OutputNoXY(X_VALUES_TXT, Y_HMIN     , (TXT("Stepsize hmin:")));
  OutputNoXY(X_VALUES_TXT, Y_H	      , (TXT("Stepsize h   :")));
  OutputNoXY(X_VALUES_TXT, Y_HMAX     , (TXT("Stepsize hmax:")));
  OutputNoXY(X_VALUES_TXT, Y_ERROR    , (TXT("Quot. err/tol:")));
  OutputNoXY(X_VALUES_TXT, Y_CONVRATE , (TXT("Converg. rate:")));

  OutputNoXY(X_VALUES_TXT, Y_LOCRESID , (TXT("Loc. res.norm:")));

  OutputNoXY(X_VALUES_TXT, Y_RESIDUAL , (TXT("Residual |r| :")));

  ErrorFlush();
}

/*---------------------------------------------------------------------------*\
 *		Matrix-Parameter anzeigen				     *
\*---------------------------------------------------------------------------*/
static	void	LinDisplay(void)
{
  PDaeData dae	     = &mainDaeData_;
  PMatrixParams linpar = &dae->newton.linpar;

#ifdef	MA_USE_SPARSKIT

  if (linpar->matrix >= MT_CSR)
  {
    char	txtpre[256], *p;
    char	txtslv[256], *s;
    TCount	lenpre;
    TCount	lenslv;

    ShowPrecond(txtpre, MS_Precond, &linpar->precond);
    ShowSolver (txtslv, MS_Solver , &linpar->solver);
    p = txtpre; while (*p == ' ') p++;
    s = txtslv; while (*s == ' ') s++;
    lenpre = strlen(p);
    lenslv = strlen(s);

    if (lenpre+1+lenslv <= 11)
      OutputNoXY(X_COUNTS, Y_SOLVER,
		 ("%*s/%*s", 10-lenslv, p, 10-lenslv-lenpre, s));
    else
      OutputNoXY(X_COUNTS, Y_SOLVER,
		 ("%11s", solverName_[(int)linpar->solver]));
  }
  else

#endif	/* MA_USE_SPARSKIT */

  {
    OutputNoXY(X_COUNTS, Y_SOLVER,
	       ("%11s", matrixDef_[(int)linpar->matrix].name));
  }
}

/*---------------------------------------------------------------------------*\
 *		Newton-Parameter anzeigen				     *
\*---------------------------------------------------------------------------*/
static	void	NwtDisplay(void)
{
  PDaeData dae	     = &mainDaeData_;
  PNewtonData	newton = &dae->newton;

  OutputNoXY(X_COUNTS, Y_NEWTON  , ("%11d", newton->steps));
  OutputNoXY(X_COUNTS, Y_JACEVS  , ("%11d", newton->jevs));
  OutputNoXY(X_COUNTS, Y_FCNEVS  , ("%11d", newton->fevs));
}

/*===========================================================================*\
 *------------- Macro Definitions -------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
static	TBool	SetMethod(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  int		i;
  PDaeData dae	     = &mainDaeData_;

  Assert((type == MS_Method), ("Falscher Typ"));

  /*	Erstmal versuchen, als Zahl zu lesen (Kompatibilitaet)		     */

  ok = ((sscanf(arg, "%d" , &i) == 1)
     && (i > (int)DM_None) && (i < (int)DM_Max));

  /*	Sonst als String mit den vordefinierten Namen (methodNick_) vergl.   */

  if (!ok)
    for (i=(int)DM_None + 1 ; i<(int)DM_Max ; i++)
      if ((ok = (strcasecmp(arg, methodNick_[i]) == 0)))
	break;

  /*	Alles klar? Dann neues Verfahren speichern und DAE-Loeser benachr.   */

  if (ok)
  {
    *((TDaeMethod *) data) = (TDaeMethod)i;

    if (dae->vec.y != NULL && dae->vec.yp != NULL)
      MainDaeRestart(mesh_, TRUE, FALSE);
  }

  return ok;
}

static	void	ShowMethod(char *out, TMacroSetType type, Pointer data)
{
  Assert((type == MS_Method), ("Falscher Typ"));
  sprintf(out, "%16s", methodName_[(int) *((TDaeMethod *) data)]);
}

static	TBool	SaveMethod(FILE *f, Pointer data, TBool binary)
{
  TIndex	i = (TIndex) *((TDaeMethod *) data);
  return FileSaveIndex(f, &i, 1, binary);
}

static	TBool	LoadMethod(FILE *f, Pointer data, TBool binary)
{
  TBool		ok;
  TIndex	i;

  if ((ok = FileLoadIndex(f, &i, 1, binary)))
    *((TDaeMethod *) data) = (TDaeMethod)i;

  return ok;
}

static	TMacroSetClient MethodSetClient =
	{MS_Method, SetMethod, ShowMethod, SaveMethod, LoadMethod};

#ifdef	MA_USE_SPARSKIT

/*---------------------------------------------------------------------------*/
static	TBool	SetPrecond(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  int		i;
  char		s[80];

  Assert((type == MS_Precond), ("Falscher Typ"));

  /*	Erstmal versuchen, als Zahl zu lesen (Kompatibilitaet)		     */

  ok = ((sscanf(arg, "%d" , &i) == 1)
     && (i > (int)PC_None) && (i < (int)PC_Max));

  /*	Sonst als String mit den vordefinierten Namen (precondName_) vergl.  */

  if (!ok)
  {
    for (i=(int)PC_None + 1 ; i<(int)PC_ILUK0 ; i++)
      if ((ok = (strcasecmp(arg, precondName_[i]) == 0)))
	break;

    if (!ok)
      for (i=(int)PC_ILUK0 ; i<(int)PC_Max ; i++)
      {
	sprintf(s, "%s%d", precondName_[(int)PC_ILUK0], i-(int)PC_ILUK0);
	if ((ok = (strcasecmp(arg, s) == 0)))
	  break;
      }
  }

  if (ok)
    *((TPrecond *) data) = (TPrecond)i;

  LinDisplay();
  ErrorFlush();

  return ok;
}

static	void	ShowPrecond(char *out, TMacroSetType type, Pointer data)
{
  TPrecond	pre;

  Assert((type == MS_Precond), ("Falscher Typ"));

  pre = *((TPrecond *) data);
  if (pre < PC_ILUK0)
    sprintf(out, "%16s", precondName_[(int)pre]);
  else
    sprintf(out, "%15s%d",
		 precondName_[(int)PC_ILUK0], pre-(int)PC_ILUK0);
}

static	TBool	SavePrecond(FILE *f, Pointer data, TBool binary)
{
  TIndex	i = (TIndex) *((TPrecond *) data);
  return FileSaveIndex(f, &i, 1, binary);
}

static	TBool	LoadPrecond(FILE *f, Pointer data, TBool binary)
{
  TBool		ok;
  TIndex	i;

  if ((ok = FileLoadIndex(f, &i, 1, binary)))
    *((TPrecond *) data) = (TPrecond)i;

  return ok;
}

static	TMacroSetClient PrecondSetClient =
	{MS_Precond, SetPrecond, ShowPrecond, SavePrecond, LoadPrecond};

/*---------------------------------------------------------------------------*/
static	TBool	SetSolver(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  int		i;

  Assert((type == MS_Solver), ("Falscher Typ"));

  /*	Erstmal versuchen, als Zahl zu lesen (Kompatibilitaet)		     */

  ok = ((sscanf(arg, "%d" , &i) == 1)
     && (i > (int)SL_None) && (i < (int)SL_Max));

  /*	Sonst als String mit den vordefinierten Namen (solverName_) vergl.   */

  if (!ok)
    for (i=(int)SL_None + 1 ; i<(int)SL_Max ; i++)
      if ((ok = (strcasecmp(arg, solverName_[i]) == 0)))
	break;

  if (ok)
    *((TSolver *) data) = (TSolver)i;

  LinDisplay();
  ErrorFlush();

  return ok;
}

static	void	ShowSolver(char *out, TMacroSetType type, Pointer data)
{
  TSolver	slv;

  Assert((type == MS_Solver), ("Falscher Typ"));

  slv = *((TSolver *) data);
  sprintf(out, "%16s", solverName_[(int)slv]);
}

static	TBool	SaveSolver(FILE *f, Pointer data, TBool binary)
{
  TIndex	i = (TIndex) *((TSolver *) data);
  return FileSaveIndex(f, &i, 1, binary);
}

static	TBool	LoadSolver(FILE *f, Pointer data, TBool binary)
{
  TBool		ok;
  TIndex	i;

  if ((ok = FileLoadIndex(f, &i, 1, binary)))
    *((TSolver *) data) = (TSolver)i;

  return ok;
}

static	TMacroSetClient SolverSetClient =
	{MS_Solver, SetSolver, ShowSolver, SaveSolver, LoadSolver};

#endif	/* MA_USE_SPARSKIT */

/*---------------------------------------------------------------------------*/
static	TBool	SetMatrix(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  int		i;
  PDaeData dae	     = &mainDaeData_;

  Assert((type == MS_Matrix), ("Falscher Typ"));

  /*	Erstmal versuchen, als Zahl zu lesen (Kompatibilitaet)		     */

  ok = ((sscanf(arg, "%d" , &i) == 1)
     && (i > (int)MT_None) && (i < (int)MT_Max));

  /*	Sonst als String mit den vordefinierten Namen (matrixDef_) vergl.    */

  if (!ok)
    for (i=(int)MT_None + 1 ; i<(int)MT_Max ; i++)
      if ((ok = (strcasecmp(arg, matrixDef_[(TMatrixType)i].name) == 0)))
	break;

  if (ok && matrixDef_[(TMatrixType)i].type != (TMatrixType)i)
  {
    MacroMessage(("Matrix-Typ %d nicht eingebunden", i));
    ok = FALSE;
  }

  if (ok && (*((TMatrixType *)data) != (TMatrixType)i))
  {
    if (dae->vec.jac != NULL)
      Warning(("Matrix ist schon angelegt; Loeser-Wechsel unmoeglich!"));
    else
      *((TMatrixType *) data) = (TMatrixType)i;
  }

  LinDisplay();
  ErrorFlush();

  return ok;
}

static	void	ShowMatrix(char *out, TMacroSetType type, Pointer data)
{
  TMatrixType	matrix;

  Assert((type == MS_Matrix), ("Falscher Typ"));

  matrix = *((TMatrixType *) data);
  sprintf(out, "%16s", matrixDef_[(int)matrix].name);
}

static	TBool	SaveMatrix(FILE *f, Pointer data, TBool binary)
{
  TIndex	i = (TIndex) *((TMatrixType *) data);
  return FileSaveIndex(f, &i, 1, binary);
}

static	TBool	LoadMatrix(FILE *f, Pointer data, TBool binary)
{
  TBool		ok;
  TIndex	i;
  PDaeData dae	     = &mainDaeData_;

  ok = FileLoadIndex(f, &i, 1, binary);

  if (ok && (*((TMatrixType *)data) != (TMatrixType)i))
  {
    if (dae->vec.jac != NULL)
      Warning(("Matrix ist schon angelegt; Loeser-Wechsel unmoeglich!"));
    else
      *((TMatrixType *) data) = (TMatrixType)i;
  }

  return ok;
}

static	TMacroSetClient MatrixSetClient =
	{MS_Matrix, SetMatrix, ShowMatrix, SaveMatrix, LoadMatrix};

/*===========================================================================*\
 *------------- Static Functions (2) ----------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "save"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunSave(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  FILE	       *file;
  TBool		pipe;
  TBool		binary = TRUE;
  TBool		mesh   = FALSE;
  TFileCompress comp   = FC_Gnuzip;
  TFileCompress comp_save;
  TIndex	arg;

  if (MacroCheck(self, argc, argv, 2, 6))
  {
    macro = MacroGetByNumber(self);

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    for (arg=2 ; arg<argc ; arg++)
    {
      if (tolower(argv[arg][0]) == 'm')		/* "mesh"		     */
	mesh = TRUE;
      if (tolower(argv[arg][0]) == 'a')		/* "ascii"		     */
	binary = FALSE;
      if (tolower(argv[arg][0]) == 'b')		/* "binary"		     */
	binary = TRUE;
      if (tolower(argv[arg][0]) == 'n')		/* "none"		     */
	comp = FC_None;
      if (tolower(argv[arg][0]) == 'g')		/* "gzip"		     */
	comp = FC_Gnuzip;
      if (tolower(argv[arg][0]) == 'c')		/* "compress"		     */
	comp = FC_Compress;
    }

    comp_save = fileCompress_;
    fileCompress_ = comp;

    if (((file = FileOpenWrite(argv[1], &pipe)) != NULL)
     && MainSave(file, binary, mesh))
    {
      FileClose(file, pipe);
      if (mesh)
      {
	MacroMessage(("Netz+Status wurden in Datei '%s' gespeichert.",
			fileErrorName_));
	MainOutput("#\n# Netz+Status wurden in Datei '%s' gespeichert.\n#\n",
			fileErrorName_);
      }
      else
      {
	MacroMessage(("Status wurde in Datei '%s' gespeichert.",
			fileErrorName_));
	MainOutput("#\n# Status wurde in Datei '%s' gespeichert.\n#\n",
			fileErrorName_);
      }
    }
    else
      MacroError(macro->keyword, ("Fehler beim Schreiben des Status"));

    fileCompress_ = comp_save;
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "load"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunLoad(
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

    if ((file = FileOpenRead(argv[1], &pipe)) != NULL)
    {
      if (MainLoad(file))
      {
	MacroMessage(("Status wurde aus Datei '%s' geladen.", argv[1]));
	MainOutput("#\n# Status wurde aus Datei '%s' geladen.\n#\n", argv[1]);
      }
      else
	MacroError(macro->keyword, ("Fehler beim Lesen des Status"));

      FileClose(file, pipe);
    }
    else
      MacroError(macro->keyword, ("Fehler beim Oeffnen von %s", argv[1]));
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "mem"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunMem(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 1, 1))
  {

#if	defined(EBUG_MEM) || defined(STAT_MEM)

    MemReport();

#else

    PMacro	macro = MacroGetByNumber(self);
    MacroError(macro->keyword, ("Compiler-Schalter STAT_MEM fehlt"));

#endif

  }

  return FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "shell"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunShell(
TIndex		self,
int		argc,
char	       *argv[])
{
  char		cmd[1024];
  char	       *s;
  TIndex	i;
  FILE	       *file;
  TBool		csh;

  if (MacroCheck(self, argc, argv, 2, 100))
  {
    s  = cmd;
    s += sprintf(s, "%s -c '", getenv("SHELL"));
    csh = (strstr(cmd, "csh") != NULL);
    for (i=1 ; i<argc ; i++)
      if (i == 1)
	s += sprintf(s, "%s", argv[i]);
      else
	s += sprintf(s, " %s", argv[i]);
    if (csh)
      s += sprintf(s, " |& cat");
    else
      s += sprintf(s, " 2>&1");
    sprintf(s, "'");

    Debug5(("Kommando: %s", cmd));

    if ((file = popen(cmd, "r")) != NULL)
    {
      while (!feof(file))
      {
	if (fgets(cmd, sizeof(cmd), file) != NULL)
	  ErrorOutput("%s", cmd);
      }

      pclose(file);
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "logo"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunLogo(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  char		cmd[1024];

  if (MacroCheck(self, argc, argv, 2, 2))
  {
    if (access(argv[1], F_OK | R_OK) == 0 && getenv("DISPLAY") != NULL)
    {
      sprintf(cmd, "xv -root -rmode 7 %s -quit &", argv[1]);
      if (system(cmd) == -1)
	Error(("Fehler beim Ausfuehren von xv"));
    }
    else
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, ("Datei nicht lesbar oder kein DISPLAY"));
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "logmsg"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunLogMsg(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 2, 2))
  {
    if (strcasecmp(argv[1], "off") == 0)
    {
      ErrorLogOff();
      log_flag = FALSE;
      strcpy(log_name, "");
    }
    else
    {
      if (!log_flag || (strcmp(argv[1], log_name) != 0))
      {
	ErrorLogOn(argv[1]);
	log_flag = TRUE;
	strcpy(log_name, argv[1]);
      }
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "logcmd"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunLogCmd(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 2, 2))
  {
    if (strcasecmp(argv[1], "off") == 0)
      MacroLogOff();
    else
      MacroLogOn(argv[1]);
  }

  return FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "scrmsg"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunScrMsg(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;

  if (MacroCheck(self, argc, argv, 1, 2))
  {
    if (argc == 1)
      ErrorMsgOn(), scr_flag = TRUE;
    else
    {
      if      (strcasecmp(argv[1], "off") == 0)
	ErrorMsgOff(), scr_flag = FALSE;
      else if (strcasecmp(argv[1], "on") == 0)
	ErrorMsgOn() , scr_flag = TRUE;
      else
      {
	macro = MacroGetByNumber(self);
	MacroError(macro->keyword, ("Falscher Parameter: %s", argv[1]));
      }
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "read"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunRead(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok, new;
  char		filename[MAX_FILENAME];

  if (MacroCheck(self, argc, argv, 2, 2))
  {
    macro = MacroGetByNumber(self);

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    /*___ Problemname festlegen _____________________________________________*/

    ok = TRUE;

    if (ok)
    {
      sprintf(filename, "%s", argv[1]);			/* filename	     */
      ok = (access(filename, F_OK | R_OK) == 0);
    }

    if (!ok)
    {
      Message(("Failed to read %s. Trying to open %s.Z", filename, filename));
      sprintf(filename, "%s.Z", argv[1]);		/* filename.Z	     */
      ok = (access(filename, F_OK | R_OK) == 0);
    }

    if (!ok)
    {
      Message(("Failed to read %s. Trying to open %s.gz", filename, filename));
      sprintf(filename, "%s.gz", argv[1]);		/* filename.gz	     */
      ok = (access(filename, F_OK | R_OK) == 0);
    }

    if (!ok)
    {
      Message(("Failed to read %s. Trying to open %s.descr", filename, filename));
      sprintf(filename, "%s.descr", argv[1]);		/* filename.descr    */
    }

    /*___ Ist bisher schon ein Netz da? _____________________________________*/

#ifdef IMPLICITBC
#if	(DIM==2)
    new = (!mesh_->dofs_ok && !mesh_->hist_ok && !mesh_->histedge_ok);
#elif	(DIM==3)
    new = (!mesh_->dofs_ok && !mesh_->hist_ok && !mesh_->histsurf_ok);
#endif	/* DIM */
#else /*IMPLICITBC*/
    new = (!mesh_->dofs_ok && !mesh_->hist_ok);
#endif /*IMPLICITBC*/
    /*___ Datei(en) einlesen in PANDAS-Format _______________________________*/

    ok	= FileRead(filename, 0);

    /*___ War das Lesen erfolgreich? ________________________________________*/

    if (ok)
    {
      if (FileType(filename) == FT_Problem)
	DefProblem(filename);

#ifdef IMPLICITBC
#if	(DIM==2)
      if ( new				/* War vorher noch kein Netz da ...  */
       &&  mesh_->geo.node != NULL	/* ... wurde ein Netz eingelesen ... */
       &&  mesh_->geo.elem != NULL
       && !mesh_->dofs_ok		/* ... aber noch keine DOFs ...      */
       && !mesh_->hist_ok		/*     noch keine Element HVs?       */
       && !mesh_->histedge_ok)		/* ... und  noch keine Kante HVs?    */
#elif	(DIM==3)
      if ( new				/* War vorher noch kein Netz da ...  */
       &&  mesh_->geo.node != NULL	/* ... wurde ein Netz eingelesen ... */
       &&  mesh_->geo.elem != NULL
       &&  mesh_->geo.surf != NULL
       && !mesh_->dofs_ok		/* ... aber noch keine DOFs ...      */
       && !mesh_->hist_ok		/*     noch keine Element HVs?       */
       && !mesh_->histsurf_ok)		/* ... und  noch keine Kante HVs?    */
#endif	/* DIM */
#else /*IMPLICITBC*/
      if ( new				/* War vorher noch kein Netz da ...  */
       &&  mesh_->geo.node != NULL	/* ... wurde ein Netz eingelesen ... */
       &&  mesh_->geo.elem != NULL
       && !mesh_->dofs_ok		/* ... aber noch keine DOFs ...      */
       && !mesh_->hist_ok)		/* ... und  noch keine HVs?	     */
#endif /*IMPLICITBC*/
      {
	if (MeshDofs(mesh_) == 0)	/* Noch keine DOFs allokiert?	     */
	  MeshDofsAlloc(mesh_);

	MainAllInit(mesh_);		/* Jetzt alles initialisieren!	     */

      }
    }
    else
      MacroError(macro->keyword, ("Fehler beim Lesen von \"%s\"", argv[1]));
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "write"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunWrite(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok;
  char	       *s;
  PDaeData dae	     = &mainDaeData_;

  if (MacroCheck(self, argc, argv, 3, 3))
  {
    macro = MacroGetByNumber(self);

    if (mesh_ == NULL || !mesh_->initialized)
    {
      MacroError(macro->keyword, ("Keine Daten vorhanden"));
      return FALSE;
    }

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    if ((s = strstr(argv[1], ".descr")) != NULL)
      *s = '\0';

    ok = (FileWriteProblem(argv[1], argv[2], dae->sca.t) > 0);

    if (!ok)
      MacroError(macro->keyword, ("Fehler beim Schreiben von \"%s\"",argv[1]));
    else
      DefProblem(argv[1]);
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "ugwrite"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunUGWrite(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok;
  char	       *s;
  char		name[MAX_FILENAME];

  if (MacroCheck(self, argc, argv, 2, 2))
  {
    macro = MacroGetByNumber(self);

    if (mesh_ == NULL || !mesh_->initialized)
    {
      MacroError(macro->keyword, ("Keine Daten vorhanden"));
      return FALSE;
    }

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    sprintf(name, "%s.mesh", argv[1]);
    ok = FileWriteUGMesh(name);
    sprintf(name, "%s.bnd", argv[1]);
    ok = ok && FileWriteUGBnd(name);

    if (!ok)
      MacroError(macro->keyword, ("Fehler beim Schreiben von \"%s\"",argv[1]));
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "init"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunInit(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TValue	tend;
  TBool		ok = FALSE;
  PDaeData dae	     = &mainDaeData_;

  if (MacroCheck(self, argc, argv, 1, 2))
  {
    macro = MacroGetByNumber(self);

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    tend = dae->sca.tend;
    if (argc == 1 || sscanf(argv[1], SF_V, &tend) == 1)
    {
      if (dae->sca.t <= tend)
      {
	dae->sca.tend = tend;
	ok = TRUE;
      }
    }

    if (!ok)
    {
      MacroError(macro->keyword, ("Ungueltige Endzeit"));
      return FALSE;
    }

    if (!mesh_->initialized)
      MainAllInit(mesh_);			/* PANDAS initialisieren!    */
  }

  return TRUE;
}

static	__thread TCount	steps_to_do = 0;

/*---------------------------------------------------------------------------*\
 *		Das "step"-Macro laeuft in einem eigenen Thread		     *
\*---------------------------------------------------------------------------*/
static	void   *RunStepThread(void *dummy)
{
  TBool		ok;
  TDaeInfo	info;
  TCount	steps = steps_to_do;
  PDaeData dae	     = &mainDaeData_;

  stepRunning_ = TRUE;

  info = DI_Ok;
    ok   = DaeSteps(dae, steps, &info);


  if	  (info == DI_EndReached)
  {
    MainOutput("#\n#\n# Berechnungs-Ende erreicht (normales Ende).\n");
    MainOutParams();
    MacroMessage((">>> Berechnungs-Ende erreicht. <<<"));
  }
  else if (info == DI_UserBreak)
  {
    MacroMessage((">>> Ctrl-C ==> Zeitschritt abgebrochen <<<"));
    ok = TRUE;
  }

  if (!ok)
  {
    switch(info)
    {
      case DI_NewtonError:
	MainOutput("#\n#\n# PROGRAMMABBRUCH " \
		   "(fataler Fehler im Newton-Verfahren)\n");
	MainOutParams();
	MacroMessage((">>> PROGRAMMABBRUCH: "
		      "Fataler Fehler im Newton-Verfahren! <<<"));
      break;

      case DI_StepTooSmall:
	MainOutput("#\n#\n# PROGRAMMABBRUCH " \
		   "(H=HMIN erreicht, keine Verbesserung mehr)\n");
	MainOutParams();
	MacroMessage((">>> PROGRAMMABBRUCH: "
		      "H=HMIN erreicht, keine Verbesserung mehr! <<<"));
      break;

      default:
	MainOutput("#\n#\n# PROGRAMMABBRUCH " \
		   "(unbekannter Fehler %d im DAE-Loeser)\n", info);
	MainOutParams();
	MacroMessage((">>> PROGRAMMABBRUCH: "
		      "Unbekannter Fehler %d im DAE-Loeser! <<<", info));
      break;
    }

    MacroRunMode(MM_Default, "save fatal.state binary mesh", FALSE);
    MacroMessage(("Neustart mit Kommando \"load fatal.state.gz\""));

    errbrk_	 = TRUE;
    mainEndAll_  = TRUE;
    mainEndCode_ = EXIT_FAILURE;
  }

  stepRunning_ = FALSE;

  return NULL;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "step"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunStep(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TCount	steps;
  TBool		ok;

  if (mesh_ == NULL || !mesh_->initialized)
  {
    macro = MacroGetByNumber(self);
    MacroError(macro->keyword, ("Netz fehlt!"));
    return FALSE;
  }

  if (MacroCheck(self, argc, argv, 1, 2))
  {
    if (stepRunning_)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft bereits"));
      return FALSE;
    }

    steps = 1;
    ok	  = (argc == 1 || ((sscanf(argv[1],SF_C,&steps) == 1) && steps >= 0));

    if (!ok)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, ("Ungueltige Anzahl Schritte"));
      return FALSE;
    }

    steps_to_do = steps;
#ifdef	USE_THREADS
    ThreadCreate(&stepThread_, RunStepThread, NULL);
#else
    RunStepThread(NULL);
#endif
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "go"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunGo(
TIndex		self,
int		argc,
char	       *argv[])
{
  MacroRunMode(MM_Default, "step 0", FALSE);

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "break"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunBreak(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;

  if (MacroCheck(self, argc, argv, 1, 1))
  {
    if (stepRunning_)
      errbrk_ = TRUE;
    else
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft nicht"));
    }
  }

  return FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "resid"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunResidual(
TIndex		self,
int		argc,
char	       *argv[])
{
  PDaeData	dae = &mainDaeData_;
  PMacro	macro;
  TBool		ok;

  if (mesh_ == NULL || !mesh_->initialized)
  {
    macro = MacroGetByNumber(self);
    MacroError(macro->keyword, ("Netz fehlt!"));
    return FALSE;
  }

  if (MacroCheck(self, argc, argv, 1, 1))
  {
    if (stepRunning_)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft bereits"));
      return FALSE;
    }

    ok = dae->fcn.fcn  != NULL
      && dae->vec.y    != NULL
      && dae->vec.yp   != NULL
      && dae->fcn.fcn(&dae->info,
      		       dae->sca.t, dae->vec.y, dae->vec.yp,
		      &dae->newton.r);

    if (ok)
      Message(("Residuumsnorm   ||r||_2 = " PF_V, VectorNorm2(dae->newton.r)));
    else
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, ("Fehler beim Auswerten des Residuums"));
      return FALSE;
    }
  }

  /*___ Erzwinge ErrorLogFlush in out.log nach jeder(!) Residuumsauswertung! */

  ErrorLogFlush();

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "coeff"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunCoeff(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 1, 1))
  {
    DaeMethodCoeff(&mainDaeData_);
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "check"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunCheck(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 1, 1))
  {
    DaeMethodCheck(&mainDaeData_);
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "isvas"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunIsvas(
TIndex		self,
int		argc,
char	       *argv[])
{
  static __thread TBool	first = TRUE;
  PMacro	macro;
  char		cmd[1024];
  TIndex	i;

  if (mesh_ == NULL || !mesh_->initialized)
    return FALSE;

  if (MacroCheck(self, argc, argv, 1, 100))
  {
    macro = MacroGetByNumber(self);

    /*___ "start"-Kommando? Dann ISVAS starten und Pipe oeffnen! ____________*/

    if (argc == 1 || strcasecmp(argv[1], "start") == 0)
    {
      if (isv_pipe != NULL)
	MacroError(macro->keyword, ("ISVAS laeuft schon"));
      else
      {
	sprintf(cmd, "%s >/dev/null", isv_name);
	isv_pipe = popen(cmd, "w");
	sleep(5);
	if (isv_pipe == NULL)
	  MacroError(macro->keyword, ("Fehler beim Aufruf von ISVAS"));
	else
	  MacroMessage((">>> ISVAS gestartet <<<"));
      }
    }
    else
    {
      /*___ "close"-Kommando? Dann ISVAS beenden! ___________________________*/

      if (argc == 2 && strcasecmp(argv[1], "close") == 0)
      {
	if (isv_pipe == NULL)
	  MacroError(macro->keyword, ("ISVAS laeuft nicht"));
	else
	{
	  MacroRunMode(MM_Default, "isvas Hide Isvas", FALSE);
	  pclose(isv_pipe);
	  isv_pipe = NULL;
	  MacroMessage((">>> ISVAS beendet <<<"));
	}
      }

      /*___ "mesh"-Kommando? Dann das Netz plotten! _________________________*/

      else if (argc == 2 && strcasecmp(argv[1], "mesh") == 0)
      {
	if (isv_pipe == NULL)
	  MacroRunMode(MM_Default, "isvas start", FALSE);

	if (isv_pipe == NULL)
	  MacroError(macro->keyword, ("ISVAS laeuft nicht"));
	else
	{
	  if (first)
	    first = FALSE;
	  else
	  {
	    MacroRunMode(MM_Default, "isvas Select Source NODE", FALSE);
	    MacroRunMode(MM_Default, "isvas Cancel File", FALSE);
	  }

	  sprintf(cmd, "isvas Load File %s.nodes", mainProblem_);
	  MacroRunMode(MM_Default, cmd, FALSE);
	  sprintf(cmd, "isvas Load File %s.elems", mainProblem_);
	  MacroRunMode(MM_Default, cmd, FALSE);

	  MacroRunMode(MM_Default, "isvas Switch Lines", FALSE);
	}
      }

      /*___ Alles andere sind ISVAS-Kommandos: An ISVAS schicken! ___________*/

      else if (isv_pipe != NULL)
      {
	cmd[0] = '\0';					/* Kommando loeschen */

	for (i=1 ; i<argc ; i++)			/* und zusammenbauen */
	{
	  strcat(cmd, argv[i]);
	  strcat(cmd, " ");
	}

	MacroMessage(("ISVAS: %s", cmd));
	strcat(cmd, "\n");
	fprintf(isv_pipe, cmd);				/* an ISVAS schicken */
	fflush(isv_pipe);
      }
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "writetec"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunWritetec(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok;
  char		name[MAX_FILENAME];
  TFileCompress comp   = FC_None;
  TFileCompress comp_save;

  if (MacroCheck(self, argc, argv, 2, 2))
  {
    macro = MacroGetByNumber(self);

    if (mesh_ == NULL || !mesh_->initialized)
    {
      MacroError(macro->keyword, ("Keine Daten vorhanden"));
      return FALSE;
    }

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    /*___ Macro gziptec: aktiviere GNUzip Kompression fuer Tecplot-Dateien __*/

    if (gziptec)
      comp = FC_Gnuzip;

    comp_save	  = fileCompress_;
    fileCompress_ = comp;

    ok = FileWriteTec(argv[1], quadtec);

    if (!ok)
      MacroError(macro->keyword, ("Fehler beim Schreiben von \"%s\"",argv[1]));

    fileCompress_ = comp_save;
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "tandiscrete"-Macro	     *
\*---------------------------------------------------------------------------*/
static	TBool	RunTanDiscrete(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok = FALSE;
  TIndex	entry;
  TValue	value;

  PElem		elem;
  TInfo		info;
  TValue	t  = 0.0;
  PVector	u   = NULL;
  PVector	up  = NULL;
  PVector	upp  = NULL;
  PMatrix       tan = NULL;
  TCount	d_e;

  FILE         *numf;
  char    	filename[MAX_FILENAME];
  TIndex     	i,j;

  if (MacroCheck(self, argc, argv, 3, 3))
  {
    macro = MacroGetByNumber(self);

    if (mesh_ == NULL || !mesh_->initialized)
    {
      MacroError(macro->keyword, ("Keine Daten vorhanden"));
      return FALSE;
    }

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    elem = MeshFirstElem(mesh_);

    sscanf(argv[1], SF_C, &entry);
    sscanf(argv[2], SF_V, &value);

    d_e  = ElemDofs(elem);
    tan  = MatrixResize(tan , MT_Dense, d_e, d_e, 0, 0);
    u    = VectorResize(u , d_e);
    up   = VectorResize(up, d_e);


    VectorZero(u);
    VectorZero(up);
    VectorZero(upp);
    VectorSetVal(u, entry, value);
    /*info.flags = 0;*/

    /*___ NUMTAN FALSE ___*/

    MatrixZero(tan);
    MacroRunMode(MM_Default, "newton set numtan false", FALSE);
    ok = PhysTangent(elem, &info, t, u, up, upp, 1., 1., &tan);

    sprintf(filename, "%s.algtan", mainProblem_);
    numf = fopen(filename,"w");
    fprintf(numf, "# ALGTAN Ausgabedatei\n\n");

    for (i=1;i<=d_e;i++)
    {
      for (j=1;j<=d_e;j++)
      {
	fprintf(numf,"%15.10e \t",MatrixGetVal(tan, i, j));
        if (j==d_e)
	  fprintf(numf,"\n");
      }
    }

    fclose(numf);

    /*___ NUMTAN FALSE ___*/

    MatrixZero(tan);
    MacroRunMode(MM_Default, "newton set numtan true", FALSE);
    ok = PhysTangent(elem, &info, t, u, up, upp, 1., 1., &tan);

    sprintf(filename, "%s.numtan", mainProblem_);
    numf = fopen(filename,"w");
    fprintf(numf, "# NUMTAN Ausgabedatei\n\n");

    for (i=1;i<=d_e;i++)
    {
      for (j=1;j<=d_e;j++)
      {
	fprintf(numf,"%15.10e \t",MatrixGetVal(tan, i, j));

	if (j==d_e)
	  fprintf(numf,"\n");
      }
    }

    fclose(numf);

    VectorFree(up);
    VectorFree(u);
    MatrixFree(tan);
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "bounds"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunBounds(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  char	       *basename;
  char	       *options;
  char	       *shape_id;
  char	       * phys_id;
  PMesh		new_mesh;
  PDaeData dae	     = &mainDaeData_;


  if (MacroCheck(self, argc, argv, 1, 1))
  {
    macro = MacroGetByNumber(self);

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    if (boundary_ != NULL)		/* Evtl. Randbedingungen auswerten   */
    {
      Message((TXT("Evaluation of boundary conditions (b.c.)")));
      NodeEACH(node)
	if (!BoundaryCondEval(node, dae->sca.t))
	  Error((TXT(" error evaluating b.c. at node %d"),
		 node->global));
      NodeNEXT
    }
    else
    {
      MacroError(macro->keyword, (TXT("No GEOMETRY file read")));
      MacroError(macro->keyword, (TXT("or BOUNDARY file read afterwards")));
    }
  }

  return TRUE;
}

#ifdef	MA_USE_PROFILE
/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "prfopt"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunPrfOpt(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok;
  TIndex	node_now, node_best, node_first, node_last;
  TCount	band_now, band_best;
  PDaeData dae	     = &mainDaeData_;

  if (MacroCheck(self, argc, argv, 1, 3))
  {
    macro = MacroGetByNumber(self);

    if (!mesh_->initialized)
    {
      MacroError(macro->keyword, ("Netz ist noch nicht initialisiert"));
      return FALSE;
    }

    if (dae->vec.jac != NULL)
    {
      MacroError(macro->keyword,
		 ("Matrix ist schon angelegt; Renumerierung unmoeglich!"));
      return FALSE;
    }

    node_first = 1;
    node_last  = MeshNodes(mesh_);

    ok = TRUE;
    ok = ok && (argc < 2 || (sscanf(argv[1], SF_C, &node_first) == 1));
    ok = ok && (argc < 3 || (sscanf(argv[2], SF_C, &node_last ) == 1));
    ok = ok && (	 1 <= node_first)
	    && (node_first <= node_last)
	    && (node_last  <= MeshNodes(mesh_));

    if (!ok)
    {
      MacroError(macro->keyword, ("Fehler in der Eingabe: first=%d, last=%d\n",
				  node_first,node_last));
      return FALSE;
    }

    errbrk_   = FALSE;
    node_best = 0;
    band_best = MeshDofs(mesh_);
    for (node_now=node_first ; !errbrk_ && node_now<=node_last ; node_now++)
    {
      ProfNodeRenumber(mesh_, node_now);
      MeshDofsAssign(mesh_);
      band_now = MeshCalcBandwidth(mesh_);
      Debug(("Bandbreite bei Startknoten %4d: %4d", node_now, band_now));
      if (band_now < band_best)
      {
	band_best = band_now;
	node_best = node_now;
	Message1(("Aktuelle Minimalbandbreite %4d bei Startknoten %4d",
		  band_best, node_best));
      }
    }
    errbrk_ = FALSE;
    prfnode = node_best;
    mesh_->node_ok = mesh_->dofs_ok = mesh_->time_ok = FALSE;
    MainAllInit(mesh_);
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "renum"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunRenum(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  PDaeData dae	     = &mainDaeData_;

  if (MacroCheck(self, argc, argv, 1, 1))
  {
    macro = MacroGetByNumber(self);

    if (!mesh_->initialized)
    {
      MacroError(macro->keyword, ("Netz ist noch nicht initialisiert"));
      return FALSE;
    }

    if (dae->vec.jac != NULL)
    {
      MacroError(macro->keyword,
		 ("Matrix ist schon angelegt; Renumerierung unmoeglich!"));
      return FALSE;
    }

    mesh_->node_ok = mesh_->dofs_ok = mesh_->time_ok = FALSE;
    MainAllInit(mesh_);
  }

  return TRUE;
}
#endif	/* MA_USE_PROFILE */

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer dae, lin und new		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunSubDir(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TCount	length;
  char	       *cmd;
  TIndex	i;
  TMacroMode	mode;

  if (MacroCheck(self, argc, argv, 1, 20))
  {
    if	    ((strcasecmp(argv[0], "dae") == 0) ||
	     (strcasecmp(argv[0], "d") == 0))
      mode = MM_Dae;
    else if ((strcasecmp(argv[0], "linear") == 0) ||
	     (strcasecmp(argv[0], "l") == 0))
      mode = MM_Linear;
    else if ((strcasecmp(argv[0], "newton") == 0) ||
	     (strcasecmp(argv[0], "n") == 0))
      mode = MM_Newton;
    else if ((strcasecmp(argv[0], "phys") == 0) ||
	     (strcasecmp(argv[0], "p") == 0))
      mode = MM_Phys;
    else
      mode = MM_Default;

    if (argc == 1)		 /* Keine Argumente ==> Unterverzeichnis an  */
      MacroSetMode(mode);
    else
    {
      length = strlen(argv[1]) + 1;	/* Sonst: Speicher fuer Kommando ... */
      for (i=2 ; i<argc ; i++)
	length += strlen(argv[i]) + 1;
      AllocNew(cmd, char, length);

      strcpy(cmd, argv[1]);		   /* ...  Kommando erstellen ...    */
      for (i=2 ; i<argc ; i++)
      {
	strcat(cmd, " ");
	strcat(cmd, argv[i]);
      }

      MacroRunMode(mode,		/* ... im entsprechenden Modus	     */
		   cmd, FALSE);		/*     ausfuehren ...		     */

      Free(cmd);			/* ... und Speicher freigeben!	     */
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "return"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunReturn(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 1, 1))
  {
    MacroSetMode(MM_Default);
    return TRUE;
  }

  return FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Macros definieren					     *
\*---------------------------------------------------------------------------*/
static	void	DefMacros(void)
{
  PDaeData dae	     = &mainDaeData_;

  /*___ Speicher fuer String-Macros _________________________________________*/

  AllocNew(isv_name, char, MAX_FILENAME);
  strcpy  (isv_name, "isvas3");

  /*___ Definition der globalen Macros ______________________________________*/

  MacroDefine("save", "",
	      "<filename> [mesh] [binary|ascii] [none|gzip|compress]",
	      TXT("Save state to file " \
		  "(defaults: no mesh, binary, gzip)"),
	      RunSave);

  MacroDefine("load", "",
	      "<filename>",
	      TXT("Load state from file"),
	      RunLoad);

  MacroDefine("mem", "",
	      "",
	      TXT("Show memory statistics"),
	      RunMem);

  MacroDefine("shell", "!",
	      "[command]",
	      TXT("Run commands via the shell (UNIX)"),
	      RunShell);

  MacroDefine("logo", "",
	      "<filename>",
	      TXT("Show an image as background logo"),
	      RunLogo);

  MacroDefine("logcmd", "lc",
	      "<filename>|off",
	      TXT("Log commands to a file"),
	      RunLogCmd);

  MacroDefine("logmsg", "lm",
	      "<filename>|off",
	      TXT("Log messages to a file"),
	      RunLogMsg);

  MacroDefine("scrmsg", "sm",
	      "[on|off]",
	      TXT("Screen messages on/off"),
	      RunScrMsg);

  MacroDefine("write", "w",
	      "<filename> <nickname>",
	      TXT("Save problem in PANDAS format"),
	      RunWrite);

  MacroDefine("ugwrite", "",
	      "<filename>",
	      TXT("Write mesh in UG format"),
	      RunUGWrite);

   MacroDefine("read", "r",
	      "<filename> [isvas|feap]",
	      TXT("Load problem/files in PANDAS format"),
	      RunRead);       


  MacroDefine("init", "",
	      "[<double>]",
	      TXT("Initialize solver, set end time"),
	      RunInit);

  MacroDefine("step", "st",
	      "[<int>]",
	      TXT("Compute one or more time steps"),
	      RunStep);

  MacroDefine("go", "g",
	      "",
	      TXT("Compute time steps until end time is reached"),
	      RunGo);

  MacroDefine("break", "",
	      "",
	      TXT("Interrupt a running computation (step/go)"),
	      RunBreak);

  MacroDefine("resid", "re",
	      "",
	      TXT("Evaluate one residual => update internal variables"),
	      RunResidual);

  MacroDefine("writetec", "",
	      "<filename>",
	      TXT("Tecplot: Write outputfile for tecplot"),
	      RunWritetec);

  MacroDefBool("quadtec",
	      TXT("Tecplot: Output of quadratic ansatz functions?"),
	      FALSE, &quadtec);

  MacroDefine("tandiscrete", "td",
	      "[<double>]",
	      TXT("Test TangentU with discrete values of your choice"),
	      RunTanDiscrete);

  MacroDefBool("gziptec",
	      TXT("Tecplot: Ggnuzip compressed output?"),
	      FALSE, &gziptec);

  MacroSetMode(MM_Grid);

  MacroDefine("bounds", "",
	      "",
	      TXT("Evaluate boundary conditions (use with grid command!)"),
	      RunBounds);

  MacroSetMode(MM_Default);

  MacroDefine("dae", "d",
	      "[<command> <args>]",
	      TXT("Enter PANDAS/DAE or run dae commands"),
	      RunSubDir);

  MacroDefine("linear", "l",
	      "[<command> <args>]",
	      TXT("Enter PANDAS/LINEAR or run linear commands"),
	      RunSubDir);

  MacroDefine("newton", "n",
	      "[<command> <args>]",
	      TXT("Enter PANDAS/NEWTON or run newton commands"),
	      RunSubDir);

  MacroDefine("phys", "p",
	      "[<command> <args>]",
	      TXT("Enter PANDAS/PHYS or run physics commands"),
	      RunSubDir);


  MacroDefInt	("debug",
		 TXT("debugging level " \
		     "(0: off, >0: LIB debug, <0: APP debug)"),
		 FALSE, &debug_);

  /*___ Definition der Macros fuer den DAE-Loeser ___________________________*/

  MacroDefPrompt(MM_Dae, "PANDAS/DAE> ");
  MacroSetMode	(MM_Dae);

  MacroDefine("dae", "d",
	      "[<command> <args>]",
	      TXT("Duplicate of dae command inside PANDAS/DAE"),
	      RunSubDir);

  MacroDefine("return", "r",
	      "",
	      TXT("Leave PANDAS/DAE"),
	      RunReturn);

  MacroDefine("init", "",
	      "[<double>]",
	      TXT("Initialize solver, set end time"),
	      RunInit);

  MacroDefine("step", "st",
	      "[<int>]",
	      TXT("Compute one or more time steps"),
	      RunStep);

  MacroDefine("go", "g",
	      "",
	      TXT("Compute time steps until end time is reached"),
	      RunGo);

  MacroDefine("break", "",
	      "",
	      TXT("Interrupt a running computation (step/go)"),
	      RunBreak);

  MacroDefine("coeff", "",
	      "",
	      TXT("Print coefficients of current time integration method"),
	      RunCoeff);

  MacroDefine("check", "",
	      "",
	      TXT("Check order conditions of current DIRK method"),
	      RunCheck);

  MacroDefSub	(SET_MACRO,
		 "method", "<int>|<string>",
		 TXT("Select time integration method\n\t\t   " \
		     "(1=Euler  ,  2=Trapez ,  3=Midpnt,\n\t\t   " \
		     " 4=Alex2  ,  5=TrapEu ,  6=MidpEu,\n\t\t   " \
		     " 7=Alex21 ,  8=Alex21S,\n\t\t   " \
		     " 9=Cash32 , 10=Cash32S, 11=Cash43,\n\t\t   " \
		     "12=HW1    , 13=HW2,\n\t\t   " \
		     "14=RODAS1 , 15=RODAS2 , 16=RODAS3, 17=DAE34)"),
		 FALSE, &MethodSetClient, &dae->sca.method);

  MacroDefDouble("hout",
		 TXT("Stepsize for output (0=all steps)"),
		 FALSE, &dae->sca.hout);

  MacroDefDouble("rtol",
		 TXT("Relative tolerance for DAE solver"),
		 FALSE, &dae->sca.reltol);

  MacroDefDouble("atol",
		 TXT("Absolute tolerance for DAE solver"),
		 FALSE, &dae->sca.abstol);

  MacroDefDouble("small",
		 TXT("\"small\" value in weighted norms"),
		 FALSE, &dae->sca.small);

  MacroDefBool	("richext",
		 TXT("Error estimation by Richardson extrapolation " \
		     "H,H/2"),
		 FALSE, &dae->sca.richardson);

  MacroDefBool	("gusctrl",
		 TXT("Use Gustafsson predictive controller for new " \
		     "step size"),
		 FALSE, &dae->sca.gustafsson);

  MacroDefBool	("control",
		 TXT("Stepsize control on/off"),
		 FALSE, &dae->sca.control);

  MacroDefBool	("lower",
		 TXT("Use solution of lower order p^"),
		 FALSE, &dae->sca.use_yhat);

  MacroDefBool	("hminok",
		 TXT("Always accept steps with H=HMIN"),
		 FALSE, &dae->sca.accept_hmin);

  MacroDefDouble("h0",
		 TXT("Stepsize at start of integration"),
		 FALSE, &dae->sca.h0);

  MacroDefDouble("hnew",
		 TXT("Stepsize for next time step"),
		 FALSE, &dae->sca.hnew);

  MacroDefDouble("hmin",
		 TXT("Minimum stepsize allowed"),
		 FALSE, &dae->sca.hmin);

  MacroDefDouble("hmax",
		 TXT("Maximum stepsize allowed"),
		 FALSE, &dae->sca.hmax);

  MacroDefDouble("hthresh",
		 TXT("Threshold for stepsize growth"),
		 FALSE, &dae->sca.hthresh);

  MacroDefDouble("hgrowth",
		 TXT("Maximum stepsize growth factor >1"),
		 FALSE, &dae->sca.hgrowth);

  MacroDefDouble("hshrink",
		 TXT("Minimum stepsize shrink factor <1"),
		 FALSE, &dae->sca.hshrink);

  MacroDefDouble("hsafety",
		 TXT("Safety factor <1 for error estimation"),
		 FALSE, &dae->sca.hsafety);

  MacroDefInt	("hkeep",
		 TXT("Number of steps w/o growth after rejected step"),
		 FALSE, &dae->sca.hkeep);

  MacroDefBool	("ncontrol",
		 TXT("\"Stepsize control\" via number of Newton steps"),
		 FALSE, &dae->sca.ncontrol);

  MacroDefInt	("nstepmin",
		 TXT("Mimimum number of Newton steps, increase H"),
		 FALSE, &dae->sca.nstepmin);

  MacroDefInt	("nstepmax",
		 TXT("Maximum number of Newton steps, decrease H"),
		 FALSE, &dae->sca.nstepmax);

  MacroDefBool	("doequil",
		 TXT("Compute equilibration steps at mesh changes (adapt.)?"),
		 FALSE, &dae->sca.do_equil);

  /*___ Definition der Macros fuer den DAE-Loeser (nur Status-Anzeige) ______*/

  MacroDefDouble("hfactor",
		 TXT("Last stepsize change factor (growth/shrink)"),
		 TRUE, &dae->sca.hfactor);

  MacroDefDouble("h",
		 TXT("Current stepsize"),
		 TRUE, &dae->sca.h);

  MacroDefDouble("t0",
		 TXT("Starting time"),
		 TRUE, &dae->sca.t0);

  MacroDefDouble("t",
		 TXT("Current time"),
		 TRUE, &dae->sca.t);

  MacroDefDouble("tend",
		 TXT("Final time"),
		 TRUE, &dae->sca.tend);

  MacroDefDouble("tout",
		 TXT("Time at which next output is scheduled"),
		 TRUE, &dae->sca.tout);

  /*___ Definition der Macros fuer Newton ___________________________________*/

  MacroDefPrompt(MM_Newton, "PANDAS/NEWTON> ");
  MacroSetMode	(MM_Newton);

  MacroDefine("newton", "n",
	      "[<command> <args>]",
	      TXT("Duplicate of newton command inside PANDAS/NEWTON"),
	      RunSubDir);

  MacroDefine("return", "r",
	      "",
	      TXT("Leave PANDAS/NEWTON"),
	      RunReturn);

  MacroDefDouble("rtol",
		 TXT("Relative tolerance for Newton (residual)"),
		 FALSE, &dae->newton.reltol);

  MacroDefDouble("atol",
		 TXT("Absolute tolerance for Newton (residual)"),
		 FALSE, &dae->newton.abstol);

  MacroDefDouble("kappa",
		 TXT("Tolerance factor for Newton (should be <1)"),
		 FALSE, &dae->newton.kappa);

  MacroDefDouble("jacth",
		 TXT("Contraction threshold for new Jacobian " \
		     "(->simp)"),
		 FALSE, &dae->newton.jacthresh);

  MacroDefBool(  "min1n",
		 TXT("Always compute at least one Newton step"),
		 FALSE, &dae->newton.minonestep);

  MacroDefBool(  "simp",
		 TXT("Use simplified Newton"),
		 FALSE, &dae->newton.simplified);

  MacroDefInt(	 "iter",
		 TXT("Maximum number of Newton iterations"),
		 FALSE, &dae->newton.steps_max);

  /*___ Definition der Macros fuer Matrix (lineare Loeser) __________________*/

  MacroDefPrompt(MM_Linear, "PANDAS/LINEAR> ");
  MacroSetMode	(MM_Linear);

  MacroDefine("linear", "l",
	      "[<command> <args>]",
	      TXT("Duplicate of linear command inside PANDAS/LINEAR"),
	      RunSubDir);

  MacroDefine("return", "r",
	      "",
	      TXT("Leave PANDAS/LINEAR"),
	      RunReturn);

  MacroDefSub	(SET_MACRO,
		 "matrix", "<int>|<string>",
		 TXT("Select the matrix type / linear solver\n\t\t   " \
		     "(1=Dense, 2=Banded, 3=Meschach, 4=Sparse13,\n\t\t   " \
		     " 5=Profile, 6=SuperLU, 7=CSR (iter.), 8=LNK (iter.))"),
		 FALSE, &MatrixSetClient, &dae->newton.linpar.matrix);

  MacroDefBool	("estcon",
		 TXT("Estimate condition number (only Dense + Banded)"),
		 FALSE, &dae->newton.linpar.estcon);

  MacroDefBool	("diags",
		 TXT("Use diagonal scaling to reduce condition number"),
		 FALSE, &dae->newton.linpar.scale);

#ifdef	MA_USE_SPARSKIT

  MacroDefDouble("rtol",
		 TXT("Relative tolerance for iterative solver"),
		 FALSE, &dae->newton.linpar.reltol);

  MacroDefDouble("atol",
		 TXT("Absolute tolerance for iterative solver"),
		 FALSE, &dae->newton.linpar.abstol);

  MacroDefInt	("iter",
		 TXT("Maximum number of solver iterations"),
		 FALSE, &dae->newton.linpar.steps_max);

  MacroDefSub	(SET_MACRO,
		"precond", "<int>|<string>",
		 TXT("Select preconditioner (iterative solver)\n\t\t   " \
		     "(1=ILUT, 2=ILUTP, 3=ILUD, 4=ILUDP,\n\t\t   " \
		     " 5=ILUK0, ..., 25=ILUK20)"),
		 FALSE, &PrecondSetClient, &dae->newton.linpar.precond);

  MacroDefSub	(SET_MACRO,
		 "solver", "<int>|<string>",
		 TXT("Select iterative solver\n\t\t   " \
		     "(1=CG, 2=CGNR, 3=BCG, 4=DBCG, 5=BCGSTAB,\n\t\t   " \
		     " 6=TFQMR, 7=FOM, 8=GMRES, 9=DQGMRES)"),
		 FALSE, &SolverSetClient, &dae->newton.linpar.solver);

  MacroDefInt	("krylov",
		 TXT("Dimension of Krylov subspace (only GMRES + FOM)"),
		 FALSE, &dae->newton.linpar.krylov);

  MacroDefDouble("fillin",
		 TXT("Fill-in factor for ILUT/ILUTP preconditioner"),
		 FALSE, &dae->newton.linpar.fillin);

  MacroDefDouble("droptol",
		 TXT("Drop tolerance for ILUT/ILUTP/ILUD/ILUDP preconditioner"),
		 FALSE, &dae->newton.linpar.droptol);

  MacroDefDouble("permtol",
		 TXT("Permutation tolerance for ILUTP/ILUDP preconditioner"),
		 FALSE, &dae->newton.linpar.permtol);

  MacroDefBool	("preauto",
		 TXT("Automatic preconditioner selection (ILUK0-20)"),
		 FALSE, &dae->newton.linpar.preauto);

  MacroDefInt	("premin",
		 TXT("Mimimum number of iterations (->preauto)"),
		 FALSE, &dae->newton.linpar.premin);

  MacroDefInt	("premax",
		 TXT("Maximum number of iterations (->preauto)"),
		 FALSE, &dae->newton.linpar.premax);

#endif	/* MA_USE_SPARSKIT */

#ifdef	MA_USE_PROFILE
  MacroDefine("prfopt", "",
	      "[<first node>] [<last node>]",
	      TXT("Determine \"optimal\" start node for profile solver"),
	      RunPrfOpt);

  MacroDefine("renum", "",
	      "",
	      TXT("Manually start node renumbering (-> set prfnode)"),
	      RunRenum);

  MacroDefInt	("prfnode",
		 TXT("start node for profile optimization"),
		 FALSE, &prfnode);
#endif	/* MA_USE_PROFILE */

  /*___ Definition der Macros fuer Elemente (Physik) ________________________*/

  MacroDefPrompt(MM_Phys, "PANDAS/PHYS> ");
  MacroSetMode	(MM_Phys);

  MacroDefine("phys", "p",
	      "[<command> <args>]",
	      TXT("Duplicate of phys command inside PANDAS/PHYS"),
	      RunSubDir);

  MacroDefine("return", "r",
	      "",
	      TXT("Leave PANDAS/PHYS"),
	      RunReturn);

  MacroSetMode(MM_Default);
}

/*---------------------------------------------------------------------------*\
 *		Problemnamen fuer Anzeige setzen			     *
\*---------------------------------------------------------------------------*/
static	void	DefProblem(
char		*name)
{
  char		*s;

  /*___ Problem-Namen setzen ________________________________________________*/

  strncpy(problem, name, sizeof(problem));

  /*___ Problem-Namen nachbehandeln _________________________________________*/

  s = strchr(problem, '.');		/* Endung abschneiden		     */
  if (s != NULL)
    *s = '\0';

  if (strlen(problem) > 8)		/* Auf 8 Zeichen begrenzen	     */
    problem[8] = '\0';

  /*___ Problem-Namen anzeigen ______________________________________________*/

  OutputNoXY(X_STATUS, Y_PROBLEM, ( "%8s", problem));
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainMain	- Kommandozeile abarbeiten		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : init	  (i  ) - Initialisierungs-Funktion der Anwendung    *
 *		argc	  (i  ) - Anzahl der Argumente			     *
 *		argv	  (i  ) - Vektor der Argumente			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

struct option longopts[] =
{
  {"command", 1, 0, 'c'},
  {"command-file", 1, 0, 'c'},
#ifdef	USE_TCLTK
  {"gui", 0, (int *)&errui_, (int)UI_TclTk},
#else	/* !USE_TCLTK */
  {"gui", 0, (int *)&errui_, (int)UI_Plain},
#endif	/* !USE_TCLTK */
  {"help", 0, 0, 'h'},
  {"output", 1, 0, 'o'},
  {"output-file", 1, 0, 'o'},
  {"ui", 1, 0, 'u'},
  {"user-interface", 1, 0, 'u'},
  {"id", 1, 0, 'i'},
  {"simulation-id", 1, 0, 'i'},
  {"pn", 1, 0, 'p'},
  {"problem-name", 1, 0, 'p'},
  {0, 0, 0, 0}
};

static	void	MainUsage(
FILE	       *stream)
{
  fprintf(stream, "%s: %s\t[-h]           [--help]\n"
	"\t\t[-c cmdfile]   [--command=cmdfile] [--command-file=cmdfile]\n"
	"\t\t[-o outfile]   [--output=outfile]  [--output-file=outfile]\n"
	"\t\t[-u interface] [--ui=interface]    [--user-interface=interface]\n"
	"\t\t[-i simID]     [--id=simid]        [--simulation-id=simid]\n"
	"\t\t[-p problem]   [--pn=problemname   [--problem-name=problemname]\n"
	"\t\t[-g]           [--gui]\n", TXT("Usage"), mainProgram_);
}

void		MainMain(
FAppInit	init,
int		argc,
char	       *argv[])
{
  register int	c;
  TIndex	i;

  /*___ Initialisierung der Basis-Module ____________________________________*/

  GlobalInit();
  TextInit();

  /*___ Abarbeiten der Kommandozeilen-Optionen ______________________________*/

  strncpy(mainProgram_, argv[0], sizeof(mainProgram_));
  strncpy(mainProblem_, "out"  , sizeof(mainProblem_));
#ifdef	USE_CURSES
  errui_ = UI_Curses;
#else	/* !USE_CURSES */
  errui_ = UI_Plain;
#endif	/* !USE_CURSES */

  //while ((c = getopt_long(argc, argv, "hgo:u:", longopts, (int *)NULL)) != EOF)
  while ((c = getopt_long(argc, argv, "hgo:u:c:i:p:", longopts, (int *)NULL)) != EOF)
  {
    switch (c)
    {
      case 0:
	/* Certain long options cause getopt_long to return 0.	*/
	break;

      case 'c':
	strncpy(cmd_init, optarg, sizeof(cmd_init));
	break;

      case 'g':
#ifdef	USE_TCLTK
	errui_ = UI_TclTk;
	break;
#else
	fprintf(stderr, TXT("Graphical user interface not available\n"));
	exit(EXIT_FAILURE);
#endif

      case 'h':
	MainUsage(stdout);
	exit(EXIT_SUCCESS);
      case 'i':
          strncpy(cSimID, optarg, sizeof(cSimID));
          useWS = TRUE;
          break;
      case 'p':
          strncpy(cProblemName, optarg, sizeof(cProblemName));
          break;
      case 'o':
	strncpy(mainProblem_, optarg, sizeof(mainProblem_));
	break;

      case 'u':
	if	(strcmp(optarg, "plain") == 0)
	  errui_ = UI_Plain;

#ifdef	USE_CURSES
	else if (strcmp(optarg, "curses") == 0)
	  errui_ = UI_Curses;
#endif
#ifdef	USE_TCLTK
	else if (strcmp(optarg, "tcltk") == 0)
	  errui_ = UI_TclTk;
#endif
	else
	{
	  fprintf(stderr, TXT("Unknown user interface %s\n"), optarg);
	  exit(EXIT_FAILURE);
	}
	break;

      default:
	MainUsage(stderr);
	exit(EXIT_FAILURE);
    }
  }

  if (optind < argc - 1)
    fprintf(stderr, TXT("%s: extra arguments ignored after '%s'\n"),
		mainProgram_, argv[optind]);

  /*___ Interaktiver Modus: Hauptschleife aufrufen __________________________*/

  switch (errui_)
  {
#ifdef	USE_TCLTK
    case UI_TclTk:
      TclTkMainLoop(init, 0, NULL);
    break;
#endif	/* USE_TCLTK */

    default:
      appInit = init;
      appInit(NULL);
      MainInitExec();
      // if (useWS == TRUE)
      // {WSI_MainLoop();}
      // else
      {MainLoop();}
    break;
  }

  /*___ Aus der Haupt-Schleife gibt es kein Zurueck!! _______________________*/

  Error((TXT("!!! INTERNAL ERROR, RETURN FROM MAINLOOP !!!")));
  exit(EXIT_FAILURE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainInit	- Initialisierung aller Module		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainInit(void)
{
  char		new_name[MAX_FILENAME]; /* Dateiname fuer Umbenennung "out"  */
  TCount	bak_count;
  PDaeData dae	     = &mainDaeData_;

  /*___ Initialisierung der Basis-Module ____________________________________*/

  MemInit();				/* Speicherverwaltung initialisieren */
  ErrorInit(InitScreen);		/* Bildschirmaufbau festlegen        */

  /*___ Lizenz ueberpruefen _________________________________________________*/

#ifndef DONT_CHECK_LICENSE
  CheckLicense();
#endif

  /*___ Sofort neuen nice-Wert setzen (immer auf niedrigste Prioritaet!) ____*/

  nice(20);

  /*___ Log-Datei oeffnen (ab jetzt wird alles protokolliert!) ______________*/

  sprintf(log_name, "%s.log", mainProblem_);
  ErrorLogOn(log_name);
  log_flag = TRUE;

  Message((TXT("Main problem files are \"%s\" and \"%s.xxxxx\""),
	   mainProblem_, mainProblem_));

  /*___ Initialisierung der restlichen Module _______________________________*/

  Message(("Initializing PANDAS %dD ... please wait.", DIM));
  Message(("PANDAS process ID: %i", getpid()));
  MacroInit();
  TensorInit();
  BoundaryInit();
  PhysInit();
  MeshInit();
  MeshMacroInit();
  BasisInit();
  FemInit();
  MatrixInit();
  DaeInit(dae);

  MkGridInit();



  /*___ Oeffnen der Ausgabe-Datei / setzen des Problems _____________________*/

  if ((out_file = FileOpenRead(mainProblem_, &out_pipe)) != NULL)
  {
    FileClose(out_file, out_pipe);
    sprintf(new_name, "%s.bak", mainProblem_);
    Warning((TXT("Existing file \"%s\" renamed to \"%s\""),
	     mainProblem_, new_name));
    if (rename(mainProblem_, new_name) == -1)
      Error((TXT("Error in 'rename': %s"), strerror(errno)));
  }

  if ((out_file = FileOpenWrite(mainProblem_, &out_pipe)) == NULL)
  {
    Error((TXT("Error writing to %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    mainEndAll_  = TRUE;
    mainEndCode_ = EXIT_FAILURE;
    MainDone(FALSE, mainEndCode_);
  }

  /*___ Macros definieren ___________________________________________________*/

  DefMacros();

  /*___ Erzwinge ErrorLogFlush in out.log nach Initialisierung! _____________*/

  ErrorLogFlush();

}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainInitExec	- Ablauf von Start-Scripts etc.		     *
 *				  nach der vollstaendigen Initialisierung    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 11-09-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainInitExec(void)
{
  FILE	       *file;			/* Daten der Initialisierungs-Datei  */
  char		name[MAX_FILENAME];
  TBool		pipe;

  /*___ Evtl. Initialisierungs-Datei einlesen _______________________________*/

  sprintf(name, ".pandasrc");
  if ((file = FileOpenRead(name, &pipe)) != NULL)
  {
    Message(("Initialisierungs-Datei %s wird ausgefuehrt", name));
    MacroRunFile(file, FALSE);
    FileClose(file, pipe);
  }
  else
  {
    sprintf(name, "%s/.pandasrc", getenv("HOME"));
    if ((file = FileOpenRead(name, &pipe)) != NULL)
    {
      Message(("Initialisierungs-Datei ~/.pandasrc wird ausgefuehrt"));
      MacroRunFile(file, FALSE);
      FileClose(file, pipe);
    }
  }

  /*___ Evtl. auf der Kommandozeile gegebenes Kommando ausfuehren (-c) ______*/

  if (strlen(cmd_init) > 0)
    MacroRun(cmd_init, FALSE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainDone	- Schliessen aller Module		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : emergency (i  ) - Programmabbruch im Notfall (Sicherung!)    *
 *		exitcode  (i  ) - Exitcode des Prozesses		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *		06-08-98	- P.E.: Flag "emergency" fuer SIGTERM	     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainDone(
TBool		emergency,
int		exitcode)
{
  char		cmd[256];
  PDaeData dae	     = &mainDaeData_;

  if (emergency)
  {
    MacroMessage((">>> PROGRAMMABBRUCH <<<"));
    MainOutput("#\n#\n# PROGRAMMABBRUCH mit Abspeichern des Status (kill)\n");
    MainOutParams();

    sprintf(cmd, "save %s.state binary mesh", mainProblem_);
    MacroRunMode(MM_Default, cmd, TRUE);
  }

  if (isv_pipe)
    MacroRunMode(MM_Default, "isvas close", FALSE);

#if (DIM==2)
  BisectDone();
  RemeshDone();
#endif



  DaeDone(dae);
  MatrixDone();
  FemDone();
  BasisDone();
  PhysDone();
  MeshDone();
  BoundaryDone();
  TensorDone();
  MacroDone();

  MemDone();
  ErrorDone();
  TextDone();

  FileClose(out_file, out_pipe);
  if ( (useWS == TRUE) && (stopServer == FALSE) )
      { stopServer = TRUE; }
  exit(exitcode);
}

/*===========================================================================*\
 *!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*
 *!!Initialisierungsroutinen fuer PANDAS-Lib-Nutzung durch andere Programme!!*
 *!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PandasInit	- Initialisierung der genutzten Module	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-01-99	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		PandasInit(void)
{
  char		new_name[MAX_FILENAME]; /* Dateiname fuer Umbenennung "out"  */
  PDaeData dae	     = &mainDaeData_;

  /*___ Initialisierung der Basis-Module ____________________________________*/

  GlobalInit();
  TextInit();
  MemInit();
  ErrorInit(InitScreen);

  /*___ Abarbeiten der Kommandozeilen-Optionen ______________________________*/

  strncpy(mainProblem_, "out", sizeof(mainProblem_));
  errui_ = UI_Plain;

  /*___ Sofort neuen nice-Wert setzen (immer auf niedrigste Prioritaet!) ____*/

  nice(20);

  /*___ Log-Datei oeffnen (ab jetzt wird alles protokolliert!) ______________*/


  sprintf(log_name, "%s.log", mainProblem_);
  ErrorLogOn(log_name);
  log_flag = TRUE;

  Message((TXT("Main problem files are \"%s\" and \"%s.xxxxx\""),
	mainProblem_, mainProblem_));
  /*___ Initialisierung der restlichen Module _______________________________*/

  MacroInit();
  TensorInit();
  BoundaryInit();
  PhysInit();
  MeshInit();
  MeshMacroInit();
  BasisInit();
  FemInit();
  MatrixInit();
  DaeInit(dae);


  /*___ Oeffnen der Ausgabe-Datei / setzen des Problems _____________________*/

  if ((out_file = FileOpenRead(mainProblem_, &out_pipe)) != NULL)
  {
    FileClose(out_file, out_pipe);
    sprintf(new_name, "%s.bak", mainProblem_);
    Warning((TXT("Existing file \"%s\" renamed to \"%s\""),
	     mainProblem_, new_name));
    if (rename(mainProblem_, new_name) == -1)
      Error((TXT("Error in 'rename': %s"), strerror(errno)));
  }

  if ((out_file = FileOpenWrite(mainProblem_, &out_pipe)) == NULL)
  {
    Error((TXT("Error writing to %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    mainEndAll_  = TRUE;
    mainEndCode_ = EXIT_FAILURE;
    PandasDone(mainEndCode_);
  }

  /*___ Macros definieren ___________________________________________________*/

  DefMacros();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PandasDone	- Schliessen aller genutzten Module	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : exitcode  (i  ) - Exitcode des Prozesses		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-01-99	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		PandasDone(
int		exitcode)
{
  char		cmd[256];
  PDaeData dae	     = &mainDaeData_;

  if (isv_pipe)
    MacroRunMode(MM_Default, "isvas close", FALSE);

#if (DIM==2)
  BisectDone();
  RemeshDone();
#endif

  DaeDone(dae);
  MatrixDone();
  FemDone();
  BasisDone();
  MeshDone();
  PhysDone();
  BoundaryDone();
  TensorDone();
  MacroDone();

  MemDone();
  ErrorDone();
  TextDone();

  FileClose(out_file, out_pipe);

  if (exitcode == EXIT_FAILURE)
    exit(exitcode);
}

/*===========================================================================*\
 *!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*
 *!!!!!!!! Ende der Initialisierungsroutinen fuer PANDAS-Lib-Nutzung !!!!!!!!*
 *!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainSave	- Zustand in Datei sichern		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *		mesh	  (i  ) - Ausgabe der Netz-Hierarchie?		     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		MainSave(
FILE	       *f,
TBool		binary,
TBool		mesh)
{
  TBool		ok;
  TCount	dummy;
  TIndex	i;
  PDaeData dae	     = &mainDaeData_;

  if (mesh_ == NULL || !mesh_->initialized)
  {
    Error(("Problem ist nicht initialisiert"));
    return FALSE;
  }

  ok =		FileSaveBool  (f, &binary,	     1,		FALSE);

#if	(DIM==2)

#ifdef IMPLICITBC
  ok = ok &&	FileSaveBool  (f, &mesh,	     1,		binary)
	  &&	FileSaveCount (f, &mesh_->geo.nodes, 1,		binary)
	  &&	FileSaveCount (f, &mesh_->geo.elems, 1,		binary)
	  &&	FileSaveCount (f, &mesh_->alg.dofs,  1,		binary)
	  &&	FileSaveCount (f, &mesh_->alg.hist,      1,	binary)
	  &&	FileSaveCount (f, &mesh_->alg.histedge,  1,	binary);
#else
  ok = ok &&	FileSaveBool  (f, &mesh,	     1,		binary)
	  &&	FileSaveCount (f, &mesh_->geo.nodes, 1,		binary)
	  &&	FileSaveCount (f, &mesh_->geo.elems, 1,		binary)
	  &&	FileSaveCount (f, &mesh_->alg.dofs,  1,		binary)
	  &&	FileSaveCount (f, &mesh_->alg.hist,  1,		binary);
#endif

#elif	(DIM==3)

  if (mesh)
    Warning(("Speichern des Netzes in 3D nicht implementiert."));

#endif	/* DIM==3 */

  ok = ok &&	MacroSave     (f,				binary)
	  &&	DaeSave       (f,  dae,				binary);

#if	(DIM==2)
  if (mesh)
  {
    ok = ok &&	BasisSave     (f,				binary)
	    &&	BoundarySave  (f,				binary)
	    &&	BisectSave    (f,  mesh_,			binary)
	    &&	PhysSave      (f,				binary);
  }
#endif

  ok = ok &&	MeshSave      (f,  mesh_,			binary)
	  &&	FemSave       (f,				binary)
	  &&	FileSaveBool  (f, &log_flag, 1,			binary)
	  &&	FileSaveString(f,  log_name, sizeof(log_name),	binary)
	  &&	FileSaveBool  (f, &scr_flag, 1,			binary);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainLoad	- Zustand aus Datei laden		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		MainLoad(
FILE	       *f)
{
  TBool		ok;
  TBool		binary;
  char		dummy;
#if	(DIM==2)
  TBool		mesh;
  TCount	nodes, elems, dofs, hist;
#ifdef IMPLICITBC
  TCount histedge;
#endif
  PMesh		save_mesh;
  TIndex	i;
#endif
  TBool		new_flag;
  char		new_name[MAX_FILENAME];
  char		cmd[256];
  PDaeData dae	     = &mainDaeData_;

  ok =		FileLoadBool  (f, &binary,	     1,		FALSE);

  /*
   * N.B.: Beim Speichern wird ein Zeilenende abgelegt (ASCII-Speicherung),
   *	   das hier "weggelesen" werden muss, damit der Rest wieder stimmt.
   */
  ok = ok &&	(fscanf(f, "%c", &dummy) == 1);
  if (dummy != '\n')
  {
    Warning((TXT("Internal Error")));
    ok = FALSE;
  }

#if	(DIM==2)

#ifdef IMPLICITBC
  ok = ok &&	FileLoadBool  (f, &mesh,	     1,		binary)
	  &&	FileLoadCount (f, &nodes,	     1,		binary)
	  &&	FileLoadCount (f, &elems,	     1,		binary)
	  &&	FileLoadCount (f, &dofs,	     1,		binary)
	  &&	FileLoadCount (f, &hist,	     1,		binary)
	  &&	FileLoadCount (f, &histedge,	     1,		binary);
#else
  ok = ok &&	FileLoadBool  (f, &mesh,	     1,		binary)
	  &&	FileLoadCount (f, &nodes,	     1,		binary)
	  &&	FileLoadCount (f, &elems,	     1,		binary)
	  &&	FileLoadCount (f, &dofs,	     1,		binary)
	  &&	FileLoadCount (f, &hist,	     1,		binary);
#endif
  if (!ok)
  {
    Warning((TXT("Internal Error")));
    return ok;
  }

  if (!mesh)
  {
    if (mesh_ == NULL || !mesh_->initialized)
    {
      Error(("Kein Netz im Status! Netz muss vorher gelesen werden!"));
      return FALSE;
    }

#ifdef IMPLICITBC
    if (nodes != mesh_->geo.nodes
     || elems != mesh_->geo.elems
     || dofs  != mesh_->alg.dofs
     || hist      != mesh_->alg.hist
     || histedge  != mesh_->alg.histedge)
    {
      Error(("Status passt nicht zum aktuellen Netz:\n\t\t\t"
	     "Status: %5d Knoten  , Netz: %5d Knoten\n\t\t\t"
	     "Status: %5d Elemente, Netz: %5d Elemente\n\t\t\t"
	     "Status: %5d DOFs    , Netz: %5d DOFs\n\t\t\t"
	     "Status: %5d Element History, Netz: %5d Element History\n\t\t\t"
	     "Status: %5d Kante   History, Netz: %5d Kante   History\n\t\t\t",
	     nodes, mesh_->geo.nodes,
	     elems, mesh_->geo.elems,
	     dofs , mesh_->alg.dofs,
	     hist     , mesh_->alg.hist,
	     histedge , mesh_->alg.histedge));
      return FALSE;
    }
#else
    if (nodes != mesh_->geo.nodes
     || elems != mesh_->geo.elems
     || dofs  != mesh_->alg.dofs
     || hist  != mesh_->alg.hist)
    {
      Error(("Status passt nicht zum aktuellen Netz:\n\t\t\t"
	     "Status: %5d Knoten  , Netz: %5d Knoten\n\t\t\t"
	     "Status: %5d Elemente, Netz: %5d Elemente\n\t\t\t"
	     "Status: %5d DOFs    , Netz: %5d DOFs\n\t\t\t"
	     "Status: %5d History , Netz: %5d History\n\t\t\t",
	     nodes, mesh_->geo.nodes,
	     elems, mesh_->geo.elems,
	     dofs , mesh_->alg.dofs,
	     hist , mesh_->alg.hist));
      return FALSE;
    }
#endif
  }

#elif	(DIM==3)

  if (mesh_ == NULL || !mesh_->initialized)
  {
    Error(("Problem ist nicht initialisiert"));
    return FALSE;
  }

#endif	/* DIM==3 */

  ok = ok &&	MacroLoad    (f,				binary)
	  &&	DaeLoad      (f, dae,				binary);

#if	(DIM==2)
  if (mesh)
  {
    /*___ Netz freigeben ____________________________________________________*/

    if (mesh_ != NULL && mesh_->initialized)
    {
      MeshDone();
      MeshInit();
      RemeshDone();
    }

    /*___ Shape und Geom laden ______________________________________________*/

    ok = ok &&	BasisLoad    (f,				binary)
	    &&	BoundaryLoad (f,				binary);

    /*___ Netz laden ________________________________________________________*/

    save_mesh = mesh_;
    mesh_     = NULL;
    MeshInit();
    ok = ok &&	BisectLoad   (f, mesh_,				binary);
    if (ok)
    {
      MeshFree(save_mesh);
      MeshDofsAlloc(mesh_);
      mesh_->initialized = FALSE;
      mesh_->time_ok	 = TRUE;
      mesh_->node_ok	 = TRUE;
      mesh_->dofs_ok	 = FALSE;
      mesh_->hist_ok	 = FALSE;
#ifdef IMPLICITBC
      mesh_->histedge_ok = FALSE;
#endif
      MainAllInit(mesh_);
    }
    else
    {
      MeshFree(mesh_);
      mesh_ = save_mesh;
      Error(("Fehler beim Laden des Netzes"));
      return FALSE;
    }

    /*___ Ivars und Param laden _____________________________________________*/

    ok = ok &&	PhysLoad     (f,				binary);
  }
#endif	/* DIM==2 */

  ok = ok &&  MeshLoad	     (f, mesh_,				binary)
	  &&   FemLoad	     (f,				binary)
	  &&  FileLoadBool   (f, &new_flag, 1,			binary)
	  &&  FileLoadString (f,  new_name, sizeof(new_name),	binary)
	  &&  FileLoadBool   (f, &scr_flag, 1,			binary);

  /*___ Jetzt ist alles da, Toleranzen etc. initialisieren __________________*/

#if	(DIM==2)
  if (mesh)
    MainDaeConnect(mesh_);
#endif

  /*___ Zum Schluss noch log-Datei und Screen-Ausgabestatus setzen __________*/

  if (ok)
  {
    if (!log_flag && new_flag)
    {
      sprintf(cmd, "logmsg %s", new_name);
      MacroRunMode(MM_Default, cmd, TRUE);
    }

    if (scr_flag)
      MacroRunMode(MM_Default, "scrmsg on" , TRUE);
    else
      MacroRunMode(MM_Default, "scrmsg off", TRUE);
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainOutput	- Ausgabe in die Haupt-Ausgabe-Datei	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : format	  (i  ) - printf-Format				     *
 *		...	  (i  ) - Parameter				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainOutput(char *format, ...)
{
  va_list	list;

  if (out_file != NULL)
  {
    VA_START(list, format);

    vfprintf(out_file, format, list);
    if (strchr(format, '\n'))
      fflush(out_file);

    va_end(list);
  }

  /*___ Erzwinge ErrorLogFlush in out.log nach jedem(!) Zeitschritt _________*/

  ErrorLogFlush();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainSetPrompt	- Kommandozeilen-Prompt setzen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : new_prompt(i  ) - Prompt-String				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainSetPrompt(
char	       *new_prompt)
{
  strncpy(prompt, new_prompt, sizeof(prompt));

#ifdef	USE_TCLTK
  if (errui_ == UI_TclTk)
    TclTkSetPrompt(prompt);
#endif
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainLoop	- Haupt-Schleife des Programms		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :		  (i  ) -					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainLoop()
{
  char		line[1024];
  TBool		lineok;
  char		*s;

  while (!mainEndAll_)
  {
    erridle_ = TRUE;
    lineok   = ErrorInput(prompt, line, 1024);	/* Zeile einlesen	     */
    erridle_ = FALSE;

    if (lineok)
    {
      if ((s = strchr(line, '\n')) != NULL)
	*s = '\0';				/* Loesche Zeilenende	     */
      errbrk_ = FALSE;				/* Loesche Abbruch-Flag      */
      MacroRun(line, TRUE);			/* Fuehre Macro aus	     */
      MacroMessage((""));			/* Eine Leerzeile zw. Macros */
      MainDisplay();				/* Parameter anzeigen	     */
      line[0] = '\0';				/* L�sche erledigtes kommando*/
  						/* damit bei UI_Plain out.log*/
  						/* nicht �berl�uft           */
      if (errend_)				/* Abbruch durch SIGTERM?    */
      {
	mainEndAll_  = TRUE;
	mainEndCode_ = EXIT_FAILURE;
      }
    }
  }
  MainDone(errend_, mainEndCode_);
}



/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainDisplay	- Parameter am Bildschirm anzeigen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :		  (i  ) -					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainDisplay()
{
  PElem		elem;
  PDaeData dae	     = &mainDaeData_;

  if (mesh_ != NULL && mesh_->initialized)
  {
    elem = MeshFirstElem(mesh_);

    if (strlen(problem) == 0)
      DefProblem(mesh_->name);

    OutputNoXY(X_STATUS, Y_PROBLEM, ( "%8s", problem));
    if (elem != NULL)
    {
    OutputNoXY(X_STATUS, Y_PHYSICS, ( "%8s", elem->phys->name));
    OutputNoXY(X_STATUS, Y_SHAPE  , ( "%8s", elem->shape->name));
    }
    OutputNoXY(X_STATUS, Y_NODES  , ( "%8d", MeshNodes(mesh_)));
    OutputNoXY(X_STATUS, Y_ELEMS  , ( "%8d", MeshElems(mesh_)));
#if	(DIM==2)
    OutputNoXY(X_STATUS, Y_EDGES  , ( "%8d", MeshEdges(mesh_)));
#else
    OutputNoXY(X_STATUS, Y_SURFS  , ( "%8d", MeshSurfs(mesh_)));
#endif
    OutputNoXY(X_STATUS, Y_DOFS   , ( "%8d", MeshDofs(mesh_)));
  }

  LinDisplay();
  NwtDisplay();
  DaeDisplay(dae);

  ErrorFlush();

  /*
     folgende Ausgaben sind in den entsprechenden Physiken
     zu finden, z.B. poshfivl.c und mathfivl.c

     OutputNoXY(X_COUNTS, Y_ACTELEM , ...
     OutputNoXY(X_COUNTS, Y_NS0SJS  , ...
     OutputNoXY(X_COUNTS, Y_LOCRESID, ...
  */

}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainOutParams	- Rechenparameter in Ausgabe-Datei schreiben *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :		  (i  ) -					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 01-12-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainOutParams(void)
{
  static __thread TValue tout = ZERO;			/* Zeit der letzten Ausgabe  */
  static __thread char  *ausan [] = {"aus" , "an"};
  static __thread char  *neinja[] = {"nein", "ja"};

  PDaeData dae	     = &mainDaeData_;

  PNewtonData	newton = &dae->newton;
  PMatrixParams linpar = &dae->newton.linpar;
  clock_t	runtime;			/* Laufzeit nach ANSI C	     */
  long		hours, minutes, seconds;

  runtime  = clock();
  seconds  = runtime / CLOCKS_PER_SEC;
  hours    = seconds / 3600;
  seconds -= hours   * 3600;
  minutes  = seconds /	 60;
  seconds -= minutes *	 60;

  if (dae->sca.t == tout) return;
  tout = dae->sca.t;

  MainOutput("# ----------------------------------------------------------\n");
  MainOutput("# Verwendete Parameter:\n#\n");

  MainOutput("# Zeitintegrator         : %s\n", methodName_[dae->sca.method]);
  MainOutput("# Zeitschrittsteuerung   : %s\n", ausan [dae->sca.control]);
  MainOutput("# Gustafsson-Controller  : %s\n", neinja[dae->sca.gustafsson]);
  MainOutput("# Richardson-Extrapolat. : %s\n", neinja[dae->sca.richardson]);
  MainOutput("# Verwende Loesung YHAT  : %s\n", neinja[dae->sca.use_yhat]);
  MainOutput("# Akzeptiere HMIN immer  : %s\n", neinja[dae->sca.accept_hmin]);

  if (dae->sca.hout > ZERO)
    MainOutput("# Ausgabeschrittweite    : %g\n", dae->sca.hout);
  else
    MainOutput("# Ausgabeschrittweite    : kontinuierlich\n");

  MainOutput("# Mindestens  1 Newton-S.: %s\n", neinja[newton->minonestep]);
  MainOutput("# Vereinfachtes Newton-V.: %s\n", neinja[newton->simplified]);
  MainOutput("# Maximalzahl   Newton-S.: %d\n", newton->steps_max);

#ifdef	MA_USE_SPARSKIT

  if (linpar->matrix >= MT_CSR)
  {
    char	txtpre[256], *p;
    char	txtslv[256], *s;

    ShowPrecond(txtpre, (TMacroSetType)MS_Precond, &linpar->precond);
    ShowSolver (txtslv, (TMacroSetType)MS_Solver , &linpar->solver);

    p = txtpre; while (*p == ' ') p++;
    s = txtslv; while (*s == ' ') s++;

    MainOutput("# Loeser fuer lin. GLS   : iterativ " \
	       "(precond=%d (%s), solver=%d (%s))\n",
	       linpar->precond, p, linpar->solver, s);
    MainOutput("# Maximalzahl Iterationen: %d\n", linpar->steps_max);
    MainOutput("# Krylovraum-Dimension   : %d\n", linpar->krylov);
  }
  else

#endif	/* MA_USE_SPARSKIT */

  {
    MainOutput("# Loeser fuer lin. GLS   : direkt " \
	       "(matrix=%d (%s))\n",
	       linpar->matrix,	matrixDef_[linpar->matrix].name);
  }

  MainOutput("# Diagonalskalierung     : %s\n", ausan[linpar->scale]);

#ifdef	MA_USE_SPARSKIT

  MainOutput("#\n");
  MainOutput("# Toleranzen   %11s  / %14s  / %14s\n",
			"DAESOLVE", "NEWTON", "LINEAR (iter.)");
  MainOutput("# RELTOL  = " PF_V " / " PF_V " / " PF_V "\n",
			dae->sca.reltol, newton->reltol, linpar->reltol);
  MainOutput("# ABSTOL  = " PF_V " / " PF_V " / " PF_V "\n",
			dae->sca.abstol, newton->abstol, linpar->abstol);

#else	/* MA_USE_SPARSKIT */

  MainOutput("#\n");
  MainOutput("# Toleranzen   %11s  / %14s\n",
			"DAESOLVE", "NEWTON");
  MainOutput("# RELTOL  = " PF_V " / " PF_V "\n",
			dae->sca.reltol, newton->reltol);
  MainOutput("# ABSTOL  = " PF_V " / " PF_V "\n",
			dae->sca.abstol, newton->abstol);

#endif	/* MA_USE_SPARSKIT */

  MainOutput("#\n" \
	     "# Parameter DAESOLVE:\n");
  MainOutput("# SMALLY  = " PF_V "\n", dae->sca.small);
  MainOutput("# H0      = " PF_V "\n", dae->sca.h0);
  MainOutput("# HMIN    = " PF_V "\n", dae->sca.hmin);
  MainOutput("# HMAX    = " PF_V "\n", dae->sca.hmax);
  MainOutput("# HTHRESH = " PF_V "\n", dae->sca.hthresh);
  MainOutput("# HGROWTH = " PF_V "\n", dae->sca.hgrowth);
  MainOutput("# HSHRINK = " PF_V "\n", dae->sca.hshrink);
  MainOutput("# HSAFETY = " PF_V "\n", dae->sca.hsafety);
  MainOutput("#\n" \
	     "# Parameter NEWTON:\n");
  MainOutput("# KAPPA   = " PF_V "\n", newton->kappa);
  MainOutput("# JACTH   = " PF_V "\n", newton->jacthresh);
  if (mesh_->alg.q)
  {
  MainOutput("#\n" \
	     "# Anzahl FCN-Ausw.(innere V.): %d\n", dae->sca.local_fevs);
  MainOutput("# Anzahl JAC-Ausw.(innere V.): %d\n", dae->sca.local_jevs);
  }
  MainOutput("#\n" \
	     "# Anzahl gerechnete  Schritte: %d\n", dae->sca.steps);
  MainOutput("# Anzahl akzeptierte Schritte: %d\n", dae->sca.steps_ok);
  MainOutput("# Anzahl verworfene  Schritte: %d\n", dae->sca.steps_bad);
  MainOutput("# Anzahl Abbrueche bei Newton: %d\n", dae->sca.steps_abort);
  MainOutput("# Gesamtzahl FCN-Auswertungen: %d\n", newton->fevs);
  MainOutput("# Gesamtzahl JAC-Auswertungen: %d\n", newton->jevs);
  MainOutput("# Gesamtrechenzeit (CPU-Zeit): %02ld:%02ld:%02ld\n",
	     hours, minutes, seconds);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainAllInit	- Initialisiere PANDAS nach dem		     *
 *				  Laden/Generieren eines Netzes		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainAllInit(
PMesh		mesh)
{
  char	       *s;
  PDaeData dae	     = &mainDaeData_;

  AssertFatal((mesh == mesh_), ("Interner Fehler: Falsches Netz"));

  if (mesh == NULL || mesh->geo.nodes == 0 || mesh->geo.elems == 0)
    return;

  /*___ Bandbreitenoptimierung / Freiheitsgrad-Zuweisungen __________________*/

  if (!mesh->node_ok)
    MainRenumber(mesh);

  if (!mesh->dofs_ok)
  {
    MeshDofsAssign(mesh);
    MeshPrintInfo(mesh);
  }

  /*___ DAE-Loeser initialisieren (History-V. und Anfangswerte 0.0) _________*/

  if (!mesh->hist_ok || !mesh->time_ok)
    MainDaeRestart(mesh, !mesh->hist_ok, !mesh->time_ok);

  /*___ Evtl. Randbedingunen auswerten ______________________________________*/

  if (boundary_ != NULL)
  {
    Message((TXT("Evaluation of boundary conditions (b.c.)")));
    NodeEACH(node)
      if (!BoundaryCondEval(node, dae->sca.t))
	Error((TXT(" error evaluating b.c. at node %d"),
	       node->global));
    NodeNEXT
  }

  /*___ Nun ist das Problem geladen, zeige Daten an! ________________________*/

  MainDisplay();

  /*___ Ist alles fertig? ___________________________________________________*/

  mesh->initialized = mesh->node_ok && mesh->dofs_ok && mesh->time_ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainRenumber	- Knoten-Numerierung durchf"uhren            *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainRenumber(
PMesh		mesh)
{
  PDaeData dae	     = &mainDaeData_;
  PMatrixParams linpar = &dae->newton.linpar;

  if (!mesh_->node_ok)
  {
    /*___ Profil-Optimierung bzw. Bandbreiten-Optimierung ___________________*/

#ifdef	MA_USE_PROFILE
    if (linpar->matrix == MT_Profile		/* Profil-Loeser oder ...    */
     || linpar->matrix == MT_SuperLU		/* ... SuperLU	 oder ...    */
     || linpar->matrix >= MT_CSR)		/* ... Iterativer Loeser?    */
    {
      if (prfnode < 0 || prfnode > MeshNodes(mesh))
      {
	Error((TXT("bad start node for profile optimization (prfnode=%d)"),
		   prfnode));
	prfnode = 0;
      }

      ProfNodeRenumber(mesh, prfnode);
    }
    else
#endif
      MeshNodeRenumber(mesh);

    mesh_->node_ok = TRUE;
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainDaeConnect	- DAE-Loeser mit neuen Daten fuettern	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainDaeConnect(
PMesh		mesh)
{
  TIndex	i;
  PDaeData dae	     = &mainDaeData_;

  if (mesh != NULL && mesh->geo.nodes > 0 && mesh->geo.elems > 0)
  {
    /*___ Globale Vektoren der Freiheitsgrade identifizieren ________________*/

    dae->vec.y	= mesh->alg.u;
    dae->vec.yp = mesh->alg.up;

    AssertFatal((dae->vec.y == NULL || dae->vec.y->n == MeshDofs(mesh)),
		("INTERNER FEHLER: Falsche Anzahl Freiheitsgrade"));

    /*___ Globale Vektoren der History-Variablen identifizieren _____________*/

    dae->vec.q	= mesh->alg.q;
    dae->vec.qp = mesh->alg.qp;

    for (i=0 ; i<MAX_STAGES ; i++)
      dae->vec.qps[i] = mesh->alg.qps[i];

    dae->vec.qs = mesh->alg.qs;

    AssertFatal((dae->vec.q == NULL || dae->vec.q->n == MeshHist(mesh)),
		("INTERNER FEHLER: Falsche Anzahl Element History-Variablen"));

#ifdef IMPLICITBC
#if	(DIM==2)
    /*___ Globale Vektoren der Kante History-Variablen identifizieren ______*/

    dae->vec.q_edge  = mesh->alg.q_edge;
    dae->vec.qp_edge = mesh->alg.qp_edge;

    for (i=0 ; i<MAX_STAGES ; i++)
      dae->vec.qps_edge[i] = mesh->alg.qps_edge[i];

    dae->vec.qs_edge = mesh->alg.qs_edge;

    AssertFatal((dae->vec.q_edge == NULL || dae->vec.q_edge->n == MeshHistEdge(mesh)),
		("INTERNER FEHLER: Falsche Anzahl Kante History-Variablen"));

#elif	(DIM==3)
    /*___ Globale Vektoren der Oberflaechen Histories identifizieren ______*/

    dae->vec.q_surf  = mesh->alg.q_surf;
    dae->vec.qp_surf = mesh->alg.qp_surf;

    for (i=0 ; i<MAX_STAGES ; i++)
      dae->vec.qps_surf[i] = mesh->alg.qps_surf[i];

    dae->vec.qs_surf = mesh->alg.qs_surf;

    AssertFatal((dae->vec.q_surf == NULL || dae->vec.q_surf->n == MeshHistSurf(mesh)),
		("INTERNER FEHLER: Falsche Anzahl Kante History-Variablen"));

#endif
#endif
  }

  /*___ DAE-Loeser reinitialisieren _________________________________________*/

  DaeDone(dae);
  DaeStart(dae);
  mesh->time_ok = TRUE;

  mesh->initialized = mesh->node_ok && mesh->dofs_ok && mesh->time_ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MainDaeRestart	- DAE-Loeser neu starten und Zeiger setzen   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *		hist	  (i  ) - History-Variablen anlegen?		     *
 *		zero	  (i  ) - Vektoren loeschen?			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 15-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MainDaeRestart(
PMesh		mesh,
TBool		hist,
TBool		zero)
{
  PDaeData dae	     = &mainDaeData_;

  /*___ DAE-Loeser Butcher-Array setzen _____________________________________*/

  DaeMethod(dae);

  /*___ History-Variablen allokieren ________________________________________*/

  if (mesh != NULL && mesh->geo.nodes > 0 && mesh->geo.elems > 0
   && mesh->node_ok && hist)
  {
    MeshHistAlloc(mesh, dae->rkm.s, dae->rkm.euler);
    Message(("System hat %d History-Variablen", MeshHist(mesh)));

#ifdef IMPLICITBC
#if	(DIM==2)
    /*____ Kante History-Var.  _______*/

       MeshHistEdgeAlloc(mesh, dae->rkm.s, dae->rkm.euler);
       Message(("System hat %d Kante History-Variablen", MeshHistEdge(mesh)));
#elif	(DIM==3)
    /*____ Oberflaeche History-Var.  _______*/

       MeshHistSurfAlloc(mesh, dae->rkm.s, dae->rkm.euler);
       Message(("System hat %d Oberflaechen Histories", MeshHistSurf(mesh)));
#endif
#endif
    mesh->time_ok = FALSE;
  }

  /*___ DAE-Loeser initialisieren ___________________________________________*/

  if (!mesh->time_ok)
    MainDaeConnect(mesh);

  /*___ Startwerte y=0, yp=0 und q=0, qp=0 setzen ___________________________*/

  if (zero)
  {
    VectorZero(dae->vec.y);
    VectorZero(dae->vec.yp);

    if (dae->vec.q)
      VectorZero(dae->vec.q);

    if (dae->vec.qp)
      VectorZero(dae->vec.qp);

#ifdef IMPLICITBC
#if	(DIM==2)
    if (dae->vec.q_edge)
      VectorZero(dae->vec.q_edge);

    if (dae->vec.qp_edge)
      VectorZero(dae->vec.qp_edge);
#elif	(DIM==3)
    if (dae->vec.q_surf)
      VectorZero(dae->vec.q_surf);

    if (dae->vec.qp_edge)
      VectorZero(dae->vec.qp_surf);
#endif
#endif
  }

  mesh->initialized = mesh->node_ok && mesh->dofs_ok && mesh->time_ok;
}

#ifdef	linux
/*---------------------------------------------------------------------------*\
 *		FORTRAN-Hauptprogramm bei f2c-Uebersetzung (Linux)	     *
\*---------------------------------------------------------------------------*/
void		MAIN__(
int		argc,
char	       *argv[])
{
  Error(("Dummy MAIN__ routine called"));
  exit(1);
}
#endif



/*______________________________ End of File ________________________________*/
