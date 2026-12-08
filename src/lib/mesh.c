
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
 *	Module:		Mesh
 *	Description:	Finite element mesh routines
 *
 *	File name:	$RCSfile: mesh.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/mesh.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.2 $ ($State: Exp $)
 *	Date:		$Date: 2000/11/03 15:57:18 $
 *
 *---------------------------------------------------------------------------*
 * $Log: mesh.c,v $
 * Revision 4.2  2000/11/03 15:57:18  ammann
 * Funktion NodeGetDofValue: Interpretation des Bubble-Funktion-Knotens bei
 * Druck p
 *
 * Revision 4.1  2000/04/26 07:13:07  ammann
 * Grid-Modul jetzt allgemeiner: die Seiten der Vierecksnetze muessen nicht
 * mehr parallel sein; Eingabe der vier Eckpunkte des zu vernetzenden Gebiets
 * ueber GEOM-File.
 * Zusatz in mesh.c (Zeilen 3687+3690) war noetig, da dort Abfrage gegen
 * MACHEPS zu scharf (mit 1e2 multipliziert)
 *
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.29  1999/12/21 12:57:08  ammann
 * Keine unnuetze Speicherung von qs, qps[] (temporaere Daten DAE-Solver)
 *
 * Revision 3.28  1999/12/03 08:34:04  ammann
 * Fehlermeldung in MeshBefore und MeshAccept nur dann, wenn Ortsadaptivitaet
 * eingeschaltet ist (mesh.c); Absturz behoben (linux, me_ezz.c)
 *
 * Revision 3.27  1999/12/02 12:57:43  ellsiepe
 * Bei Adaptivitaet (MeshBefore/MeshAccept) pruefen, ob GEOMETRY-Datei geladen
 *
 * Revision 3.26  1999/11/04 09:20:11  ammann
 * Ortsadaptivitaet ist nun defaultmaessig aus ...
 *
 * Revision 3.25  1999/09/02 15:38:00  ellsiepe
 * Bugfix: wiederholtes Laden von Kanten bzw. Oberflaechen fuehrt zu Absturz
 *
 * Revision 3.24  1999/06/15 13:55:48  ammann
 * 3D: Bugs beim Freigeben von Oberflaechen (SurfDoFree) und
 *     Elementen (ElemDoFree) behoben
 *
 * Revision 3.23  1999/02/19 19:14:57  ellsiepe
 * Anpassungen, damit PANDAS 3D wieder laeuft
 *
 * Revision 3.22  1999/02/19 16:58:24  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.21  1999/02/16 20:55:30  ellsiepe
 * - Neue Verfeinerungsstrategie Ortsadaptivitaet: Fixed Fraction (FF)
 * - Neue Funktionen NodePrintInfo / ElemPrintInfo zur Daten-Anzeige
 * - Ueberarbeitung MeshAccept bei Remeshing
 *
 * Revision 3.20  1999/02/02 09:43:17  ammann
 * Namesaenderung: MAX_S -> MAX_STAGES (wegen UG-Schnittstelle)
 *
 * Revision 3.19  1999/01/25 13:09:30  ellsiepe
 * - Neue Datenstruktur fuer alle Daten der Ortsadaptivitaet: TMeshAdaptData
 * - Macros "mesh set emeth" und "mesh set rmeth" mit Namen statt Zahlen
 * - Ueberarbeitung der Texte in MeshBefore/MeshAccept
 * - Ueberarbeitung der Macro-Texte
 * - Zuweisung der Freiheitsgrade (MeshDofsAssign) mit stark verbessertem
 *   Algorithmus: O(n) statt O(n^2) !
 *
 * Revision 3.18  1998/12/07 13:04:49  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.17  1998/12/02 13:02:37  ellsiepe
 * - Vereinheitlichung von Kommando-Namen, z.T. Neuzuordnung
 * - Kommandos "quit" und "exit" funktionieren in jedem Untermenue
 * - Neues Untermenue PANDAS/PHYS> fuer Kommandos in Physik-Modulen
 *
 * Revision 3.16  1998/12/01 19:27:39  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.15  1998/11/06 17:14:23  ellsiepe
 * Korrektur in ElemVolume bei Rotationssymmetrie: Flaeche des 2-d Elements!
 *
 * Revision 3.14  1998/11/06 16:50:53  ellsiepe
 * Genauere Fehlermeldung bei falschen Mittelknoten in quadr. Elementen
 *
 * Revision 3.13  1998/09/14 13:07:10  ellsiepe
 * 3-d: Freigeben des Knotenfeldes in einer Flaeche (in SurfDoFree)
 *
 * Revision 3.12  1998/09/14 12:58:35  ellsiepe
 * 3-d: Freigeben der Oberflaechen in Elementen in ElemFree
 *
 * Revision 3.11  1998/09/14 12:36:09  ellsiepe
 * Einige Bugfixes fuer 3-d (allokieren von Flaechen in Elementen!)
 *
 * Revision 3.10  1998/09/13 13:15:00  ellsiepe
 * Abfrage auf stumpfe Winkel entschaerft, erst ab 120 Grad melden
 *
 * Revision 3.9  1998/06/30 10:27:42  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.8  1998/06/29 09:56:56  ellsiepe
 * Initialisierungs-Ablauf in main.c ueberarbeitet (ALPHA-Version!)
 *
 * Revision 3.7  1998/06/24 15:26:23  ellsiepe
 * Namensgebung sub-/superparametrisch war vertauscht. Richtig ist:
 * superparametrisch: Geometrie hoehere Ansaetze als Funktion
 * subparametrisch: Geometrie niedrigere Ansaetze als Funktion
 *
 * Revision 3.6  1998/04/16 12:59:08  ellsiepe
 * Erweiterung aller Datenstrukturen: Neben TETRA- auch BRICK-Elemente moeglich
 *
 * Revision 3.5  1998/02/27 14:16:37  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.4  1998/02/23 15:46:05  eipper
 * Datenstruktur surf fuer Randflaechen in 3d
 *
 * Revision 3.3  1997/10/06 16:16:08  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.2  1997/09/25 12:27:26  ellsiepe
 * Freigeben evtl. angelegter Benutzer-Daten (TElem.user) in ElemDoFree
 *
 * Revision 3.1  1997/09/25 12:22:31  ellsiepe
 * Feld TElem.user fuer interne Benutzer-Variablen je Element (void-Zeiger)
 *
 * Revision 3.0.2.2  1997/09/23 14:14:49  ellsiepe
 * ElemGetVarValue greift immer auf aktuelle History-Variablen ueber die Macros
 * ElemHistNew/ElemHistNewQ zu (wichtig fuer Fehlerschaetzung Adaptivitaet!)
 *
 * Revision 3.0.2.1  1997/09/03 15:11:51  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Speicherstatistik: Verwendung von MemENTER/MemLEAVE fuer Zuordnung
 *
 * Revision 3.0  1997/08/27 16:51:42  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.10  1997/08/27  16:49:27	ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.9  1997/08/14  08:10:54  ellsiepe
 * Bei der Kantenberechnung automatisch Randkanten auf eine vorher
 * eingelesene Geometrie projizieren und Randmarkierungen speichern.
 * Mit jedem neuen Knoten Bounding Box des Gebiets mitfuehren (NodeAdd).
 *
 * Revision 2.8  1997/06/23  17:10:27  ellsiepe
 * Verwendung der Konstanten ZERO und ONE statt 0.0 und 1.0
 *
 * Revision 2.7  1997/06/19 11:31:53  ellsiepe
 * Beim Berechnen der Kanten (MeshCalcEdges) Randkanten suchen
 *
 * Revision 2.6  1997/06/15  17:15:51  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen (2)
 *
 * Revision 2.5  1997/06/15 16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.4  1997/05/12 07:40:17  ellsiepe
 * Zu lange Zeilen (>79 Zeichen) korrigiert
 *
 * Revision 2.3  1997/05/10  16:22:36  ellsiepe
 * Verwendung von Debug3() zur Ausgabe der Groessen der Datenstrukturen
 *
 * Revision 2.2  1997/04/22  13:48:58  ellsiepe
 * Neue Funktion ElemVolume zur Berechnung des Element-Volumens
 * (entweder undeformiert oder deformiert, Parameter refconf)
 *
 * Revision 2.1  1997/04/15  09:26:55  ellsiepe
 * Korrekturen fuer 3D
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.19  1997/04/04  15:00:36	ellsiepe
 * Funktion MeshDofsUpdate braucht den Vektor u (geom. nichtlinear!)
 *
 * Revision 1.18  1997/04/01  16:04:48	ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.17  1997/01/20  11:48:46	ellsiepe
 * Aufbau des Datentyps TFlags ohne Bitfelder (Portabilitaet)
 * Ueberarbeitete Macros fuer History- und interne Variablen
 * Aenderung der Funktion ElemAdd: Physik-Typ als 2. Parameter
 * Neue Funktionen NodeGetDofValue und ElemGetVarValue mit
 *   Beruecksichtigung der jeweiligen Skalierung (dim.lose GLn)
 *
 * Revision 1.16  1996/11/26  19:57:21	ellsiepe
 * Bug in ElemHistAlloc: Ueberpruefung, ob schon angelegt bzw. was sich aendert
 *
 * Revision 1.15  1996/11/22  15:44:21	ellsiepe
 * Merker je Element fuer Anzahl History-Variablen (histcnt)
 *
 * Revision 1.14  1996/11/15  20:42:18	ellsiepe
 * Quadratur-Formeln speichern auch die Quadraturordnung
 *
 * Revision 1.13  1996/11/12  13:53:07	ellsiepe
 * Kanten-Benutzung nur im 2D-Fall
 *
 * Revision 1.12  1996/11/11  19:38:52	ellsiepe
 * Berechnung von Kanten/Bandbreite/Zeilenlaenge wieder eingebaut
 * (mit Benutzung der neuen Datenstrukturen des Moduls Mesh)
 *
 * Revision 1.11  1996/11/06  18:45:41	ellsiepe
 * Umstellung aller Netz-Datenstrukturen:
 * - Objekt-Typ als Bit-Feld an jedem Netz-Objekt
 * - Listen-Speicherung direkt in die Datentypen integriert
 *
 * Revision 1.10  1996/08/27  10:05:46	ellsiepe
 * Umstellung der History-Variablen fuer RK: Speicherung auf allen Stufen
 *
 * Revision 1.9  1996/07/30  21:02:59  ellsiepe
 * Kommentare / TABs
 * Neues Konzept fuer interne Variablen: verlegt ins Modul PHYS
 *
 * Revision 1.8  1996/05/13  17:50:36  ellsiepe
 * Neue Funktion MeshDoFree; neues Macro MeshFree
 *
 * Revision 1.7  1996/04/26  13:48:23  ellsiepe
 * Index-Numerierung bei Listen (ListAt) auch ab 0 (wie bei Arrays)
 *
 * Revision 1.6  1996/04/16  15:31:38  ellsiepe
 * Neue Funktion MeshDofsUpdate fuer Update der DOF-Werte und
 * berechnen der aktuellen Konfiguration (d.h. "node->act = node->ref + u")
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  19:38:52  ellsiepe
 * "Taufe"; History-Variablen fuer Plastizitaet
 *
 * Revision 1.3  1996/02/15  21:21:15  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
 * Revision 1.2  1995/10/28  18:42:11  ellsiepe
 * erste funktionierende Version
 *
 * Revision 1.1  1995/06/14  16:33:37  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: mesh.c,v 4.2 2000/11/03 15:57:18 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "mesh.h"				/* prototyping		     */
#include "boundary.h"
#include "files.h"
#include "me_ezz.h"
#if	(DIM==2)
#include "me_nvb.h"
#endif
#include "me_rem.h"
#include "me_tra.h"
#if (DIM == 2)
#include "me_tri.h"
#endif
#include "daesolve.h"
#include "macro.h"
#include "text.h"
#include "main.h"


/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define SWAP_INT(i1,i2) { int	help = i1; i1 = i2; i2 = help; }
#define SWAP_PTR(p1,p2) { void *help = p1; p1 = p2; p2 = help; }
#ifdef	USE_THREADS
#define IsStepThread()	ThreadEqual(ThreadSelf(), stepThread_)
#else
#define IsStepThread()	TRUE
#endif

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread PMesh		mesh_	   = NULL;	/* Aktuelles Netz		     */
__thread TMeshAdaptData	adapt_;			/* Daten fuer Ortsadaptivitaet	     */

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TBool	histEuler  = TRUE;		/* History f. Implizit Euler?*/
static	__thread TCount	histStages = 1;			/* History m. Anzahl Stufen  */

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

STATIC( int,	cmp_pointer,	(const void *n1, const void *n2));
#if (DIM == 2) 
STATIC( TBool,	SetEstim,	(char *arg, TMacroSetType type, Pointer data));
STATIC( void,	ShowEstim,	(char *out, TMacroSetType type, Pointer data));
STATIC( TBool,	SaveEstim,	(FILE *f, Pointer data, TBool binary));
STATIC( TBool,	LoadEstim,	(FILE *f, Pointer data, TBool binary));
STATIC( TBool,	SetRefine,	(char *arg, TMacroSetType type, Pointer data));
STATIC( void,	ShowRefine,	(char *out, TMacroSetType type, Pointer data));
STATIC( TBool,	SaveRefine,	(FILE *f, Pointer data, TBool binary));
STATIC( TBool,	LoadRefine,	(FILE *f, Pointer data, TBool binary));
#endif

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
static	int	cmp_pointer(const void *n1, const void *n2)
{
  if (*((const PNode *)n1) == *((const PNode *)n2))
    return 0;
  else
    return 1;
}

#if (DIM ==2)

/*---------------------------------------------------------------------------*/
static	TBool	SetEstim(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  int		i;

  Assert((type == MS_Estim), ("Falscher Typ"));

  /*	Erstmal versuchen, als Zahl zu lesen (Kompatibilitaet)		     */

  ok = ((sscanf(arg, "%d" , &i) == 1)
     && (i >= (int)EM_None) && (i < (int)EM_Max));

  /*	Sonst als String mit den vordefinierten Namen (estimName_) vergl.    */

  if (!ok)
    for (i=(int)EM_None ; i<(int)EM_Max ; i++)
      if ((ok = (strcasecmp(arg, estimName_[i]) == 0)))
	break;

  if (ok)
    *((TEstimMethod *) data) = (TEstimMethod)i;

  return ok;
}

static	void	ShowEstim(char *out, TMacroSetType type, Pointer data)
{
  TEstimMethod	m;

  Assert((type == MS_Estim), ("Falscher Typ"));

  m = *((TEstimMethod *) data);
  sprintf(out, "%16s", estimName_[(int)m]);
}

static	TBool	SaveEstim(FILE *f, Pointer data, TBool binary)
{
  TIndex	i = (TIndex) *((TEstimMethod *) data);
  return FileSaveIndex(f, &i, 1, binary);
}

static	TBool	LoadEstim(FILE *f, Pointer data, TBool binary)
{
  TBool		ok;
  TIndex	i;

  if ((ok = FileLoadIndex(f, &i, 1, binary)))
    *((TEstimMethod *) data) = (TEstimMethod)i;

  return ok;
}

static	TMacroSetClient EstimSetClient =
	{MS_Estim, SetEstim, ShowEstim, SaveEstim, LoadEstim};

/*---------------------------------------------------------------------------*/
static	TBool	SetRefine(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  int		i;

  Assert((type == MS_Refine), ("Falscher Typ"));

  /*	Erstmal versuchen, als Zahl zu lesen (Kompatibilitaet)		     */

  ok = ((sscanf(arg, "%d" , &i) == 1)
     && (i >= (int)RM_None) && (i < (int)RM_Max));

  /*	Sonst als String mit den vordefinierten Namen (refineName_) vergl.   */

  if (!ok)
    for (i=(int)RM_None ; i<(int)RM_Max ; i++)
      if ((ok = (strcasecmp(arg, refineName_[i]) == 0)))
	break;

  if (ok)
    *((TRefineMethod *) data) = (TRefineMethod)i;

  return ok;
}

static	void	ShowRefine(char *out, TMacroSetType type, Pointer data)
{
  TRefineMethod m;

  Assert((type == MS_Refine), ("Falscher Typ"));

  m = *((TRefineMethod *) data);
  sprintf(out, "%16s", refineName_[(int)m]);
}

static	TBool	SaveRefine(FILE *f, Pointer data, TBool binary)
{
  TIndex	i = (TIndex) *((TRefineMethod *) data);
  return FileSaveIndex(f, &i, 1, binary);
}

static	TBool	LoadRefine(FILE *f, Pointer data, TBool binary)
{
  TBool		ok;
  TIndex	i;

  if ((ok = FileLoadIndex(f, &i, 1, binary)))
    *((TRefineMethod *) data) = (TRefineMethod)i;

  return ok;
}

static	TMacroSetClient RefineSetClient =
	{MS_Refine, SetRefine, ShowRefine, SaveRefine, LoadRefine};

#endif /* DIM == 2 */

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "mesh"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunMesh(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TCount	length;
  char	       *cmd;
  TIndex	i;

  if (MacroCheck(self, argc, argv, 1, 20))
  {
    if (argc == 1)			/* Keine Argumente ==> Mesh-Modus an */
      MacroSetMode(MM_Mesh);
    else
    {
      length = strlen(argv[1]) + 1;	/* Sonst: Speicher fuer Kommando ... */
      for (i=2 ; i<argc ; i++)
	length += strlen(argv[i]) + 1;
      AllocNew(cmd, char, length+2);

      strcpy(cmd, argv[1]);		/* ... Mesh-Kommando erstellen ...   */


      /* N.B.:
	 Problem bei "gen"-Befehl: Jede Option wird sonst als separater
	 Befehl gezaehlt, z.B. bei <mesh gen out -q30 -o2 -a625> kommt
	 dann Fehlermeldung, dass Anzahl Parameter gleich 5 ist!!!
	 --> Das geht wahrscheinlich auch eleganter !!!
      */

      if (strcasecmp(cmd, "gen") == 0)
      {
	for (i=2 ; i<argc ; i++)
	{
	  if (i == 3)
	  {
	    strcat(cmd, " \"");
	    strcat(cmd, argv[i]);
	    strcat(cmd, "\"");
	  }
	  else
	  {
	    strcat(cmd, " ");
	    strcat(cmd, argv[i]);
	  }
	}
      }
      else
	for (i=2 ; i<argc ; i++)
	{
	  strcat(cmd, " ");
	  strcat(cmd, argv[i]);
	}

      MacroRunMode(MM_Mesh,		/* ... im Mesh-Modus		     */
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

#if	(DIM==2)

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "estim"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunEstim(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 1, 1))
  {
    MeshEstim(mesh_);

#ifdef	EBUG
    ElemEACH(elem)
      if (Mark(elem) & OM_Refine)
	Debug3(("Element %4d wird verfeinert", ElemNumber(elem)));

      if (Mark(elem) & OM_Derefine)
	Debug3(("Element %4d wird vergroebert", ElemNumber(elem)));
    ElemNEXT
#endif	/* EBUG */
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "rmark"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunRmark(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 2, 20))
  {
    TIndex	i;
    TIndex	mark;
    PElem	elem;

    for (i=1 ; i<argc ; i++)
      if (sscanf(argv[i], "%d", &mark) == 1)
      {
	elem = ElemFromIndex(mark);
	if (elem != NULL)
	{
	  Mark(elem) |= OM_Refine;
	  MacroMessage(("Element %3d wurde zum Verfeinern markiert",
			ElemNumber(elem)));
	}
      }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "umark"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunUmark(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 1, 20))
  {
    TIndex	i;
    TIndex	mark;
    PElem	elem;

    if (argc == 1)
    {
      ElemEACH(elem)
	Mark(elem) = 0;
      ElemNEXT
      MacroMessage(("Alle Elemente wurden entmarkiert"));
    }
    else
    for (i=1 ; i<argc ; i++)
      if (sscanf(argv[i], "%d", &mark) == 1)
      {
	elem = ElemFromIndex(mark);
	if (elem != NULL)
	{
	  Mark(elem) |= OM_Derefine;
	  MacroMessage(("Element %3d wurde zum Vergroebern markiert",
			ElemNumber(elem)));
	}
      }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "adapt"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunAdapt(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 1, 1))
  {
    BisectAdapt(mesh_);
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "refine"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunRefine(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TCount	count = 1;

  if (MacroCheck(self, argc, argv, 1, 2))
  {
    if (argc == 2)
      if (sscanf(argv[1], "%d", &count) != 1)
      {
	macro = MacroGetByNumber(self);
	MacroError(macro->keyword, ("Falscher Parameter"));
	return FALSE;
      }

    while (count--)
    {
      ElemEACH(elem)
	Mark(elem) |= OM_Refine;
      ElemNEXT
      BisectAdapt(mesh_);
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "remesh"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunRemesh(
TIndex		self,
int		argc,
char	       *argv[])
{
  TBool		ok;
  TDaeInfo	info;

  if (MacroCheck(self, argc, argv, 1, 1))
  {
    RemeshAdapt(mesh_, TRUE);
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "meshgen"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunMeshGen(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  PMesh		new_mesh;

  if (MacroCheck(self, argc, argv, 2, 3))
  {
    macro = MacroGetByNumber(self);

    if (stepRunning_)
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    /*___ Je nach Anzahl Argumenten Fallunterscheidung ______________________*/

    switch (argc)
    {
      case 2:			/* <basename>				     */
	sprintf(adapt_.basename, "%s", argv[1]);
      break;

      case 3:			/* <basename> "<options>"		     */
	sprintf(adapt_.basename, "%s", argv[1]);
	sprintf(adapt_.options, "%s", argv[2]);
      break;

      default:
	MacroError(macro->keyword, ("DIES KANN NICHT VORKOMMEN"));
      break;
    }

    /*___ Ist schon eine Randbeschreibung vorhanden? ________________________*/

    if (boundary_ == NULL)
      MacroError(macro->keyword, ("Randbeschreibung nicht vorhanden"));
    else
    {
      /*___ Netzgenerator aufrufen __________________________________________*/

      new_mesh = TriangleMeshGen(boundary_,
				 adapt_.basename,
				 adapt_.options,
				 adapt_.reflevel);

      /*___ Fehler? Dann melden und raus! ___________________________________*/

      if (new_mesh == NULL)
	MacroError(macro->keyword, ("Fehler bei der Netzgenerierung"));
      else
      {
	/*___ Alles ok, altes Netz freigeben und neues setzen _______________*/

	MeshFree(mesh_);
	mesh_ = new_mesh;

	MeshDofsAlloc(mesh_);

	/*___ Randbedinungen ausrechnen _____________________________________*/

	NodeEACH(node)
	  if (!BoundaryCondEval(node, mainDaeData_.sca.t))
	    Error(("Fehler beim Auswerten der Randbedingungen an Knoten %d",
		   node->global));
	NodeNEXT

	/*___ Initialisierung des PANDAS-Kerns mit neuem Netz _______________*/

	MainAllInit(mesh_);
      }
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "meshout"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunMeshOut(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  char		name[MAX_FILENAME];
  TFileFormat	format = FF_Gnuplot;
  TCount	count;

  if (MacroCheck(self, argc, argv, 3, 4))
  {
    macro = MacroGetByNumber(self);

    if (stepRunning_ && !IsStepThread())
    {
      MacroError(macro->keyword, ("PANDAS-Rechnung laeuft"));
      return FALSE;
    }

    if (argc == 4)
    {
      if      (strncasecmp(argv[3], "gnu", 3) == 0)
	format = FF_Gnuplot;
      else if (strncasecmp(argv[3], "fig", 3) == 0)
	format = FF_Xfig;
      else if (strncasecmp(argv[3], "mtv", 3) == 0)
	format = FF_MTV;
    }

    strncpy(name, argv[1], MAX_FILENAME);
    if (strchr(name, '.') == NULL)
    {
      switch (format)
      {
	case FF_Gnuplot: strcat(name, ".gnu"); break;
	case FF_Xfig   : strcat(name, ".fig"); break;
	case FF_MTV    : strcat(name, ".mtv"); break;
	default        :		       break;
      }
    }

    count = FileWriteMesh(name, argv[2], format);

    if (count < 0)
      MacroError(macro->keyword, ("Fehler beim Schreiben des Netzes"));
    else
      MacroMessage(("Netz mit %d Punkten in Datei '%s' geschrieben",
		    count, name));
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "meshread"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunMeshRead(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok;
  TDaeInfo	info;
  char	       *basename;
  TIndex	reflevel;

  if (MacroCheck(self, argc, argv, 3, 3))
  {
    basename = argv[1];

    ok = TRUE;

    ok = (sscanf(argv[2], "%d", &reflevel) == 1);

    if (!ok)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, (TXT("Wrong number or error in parameters")));
    }
    else
     RemeshMeshRead(basename, reflevel);
  }

  return TRUE;
}
#endif	/* DIM==2 */

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

#if	(DIM==2)		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshBefore	- Ortsadaptivitaet VOR dem Zeitschritt	     *
 *				  (nur Vergroeberung)			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten des Loesers			     *
 *									     *
 * Return     : TBool		- Netz adaptiert?			     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *		14-01-99	- P.E.: ueberarbeitet			     *
 *		02-12-99	- P.E.: pruefen, ob Geometrie eingelesen     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		MeshBefore(
PDaeData	data)
{
  TCount	  refine = 0;
  TCount	derefine = 0;
  TBool		adapted  = FALSE;
  char		cmd[256];

  /*___ Pruefe, ob Ortsadaptivitaet eingeschaltet ist _______________________*/

  if (adapt_.emeth == EM_None || adapt_.rmeth == RM_None || adapt_.rtol == 0.0)
    return adapted;

  /*___ Pruefen, ob GEOMETRY-Datei eingelesen wurde _________________________*/

  if (boundary_ == NULL)
  {
    Error((TXT("MeshBefore: adaptivity  impossible (no GEOMETRY file)")));
    return adapted;
  }

  /*___ Anzahl Elemente zur Verfeinerung/Vergroeberung bestimmen ____________*/

  ElemEACH(elem)
    if (Mark(elem) & OM_Refine)
      refine++;
    if ((Mark(elem) & OM_Derefine) && (elem->parent != NULL))
      derefine++;
  ElemNEXT

  /*___ Vergroeberung moeglich? _____________________________________________*/

  if (derefine >= 4)
  {
    if (refine != 0)
       Error((TXT("MeshBefore: %5d elements marked for refinement, ERROR!"),
	      refine));

    Message1((TXT("MeshBefore: %5d elements marked for coarsening"),
	      derefine));

    /*___ Netz anpassen _____________________________________________________*/

    if (!adapt_.remesh)			/* Hierarchische Netzanpassung	     */
    {
      adapted = BisectAdapt(mesh_);
    }
    else				/* Wiedervernetzung		     */
    {
      /*___ Erstes remeshing in diesem Zeitschritt? _________________________*/

      if (adapt_.last_t != data->sca.t)
      {
	adapt_.last_t = data->sca.t;
	adapted = RemeshAdapt(mesh_, TRUE);
      }
      else
	adapted = RemeshAdapt(mesh_, FALSE);
    }

    /*___ Daten des neuen Netzes in die Ausgabe-Datei schreiben _____________*/

    if (adapted)
    {
      MainOutput("#\n# Netz-Vergroeberung: "
		 "%5d Knoten, %5d Elemente, %5d DOFs\n#\n",
		  MeshNodes(mesh_), MeshElems(mesh_), MeshDofs(mesh_));
    }
    else
      Warning((TXT("MeshBefore: mesh coarsening impossible")));
  }

  /*___ Benutzer-Macros VOR dem Zeitschritt ausfuehren ______________________*/

  MacroRunMode(MM_Default, "user runq before", FALSE);

  return adapted;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshAccept	- Zeitschritt akzeptieren? Ortsadaptivitaet! *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten des Loesers			     *
 *									     *
 * Return     : TBool		- Netz akzeptiert?			     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *		14-01-99	- P.E.: ueberarbeitet			     *
 *		02-12-99	- P.E.: pruefen, ob Geometrie eingelesen     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		MeshAccept(
PDaeData	data)
{
  static __thread TBool	first = TRUE;
  TBool		accepted = TRUE;
  TBool		adapted  = FALSE;
  TCount	  refine = 0;
  TCount	derefine = 0;
  TBool		step1;
  char		cmd[256];

  /*___ Benutzer-Macros NACH dem Zeitschritt ausfuehren _____________________*/

  MacroRunMode(MM_Default, "user runq after", FALSE);

  /*___ Pruefe, ob Ortsadaptivitaet eingeschaltet ist _______________________*/

  if (adapt_.emeth == EM_None || adapt_.rmeth == RM_None || adapt_.rtol == 0.0)
    return accepted;

  /*___ Pruefen, ob GEOMETRY-Datei eingelesen wurde _________________________*/

  if (boundary_ == NULL)
  {
    Error((TXT("MeshAccept: adaptivity  impossible (no GEOMETRY file)")));
    return accepted;
  }

  /*___ Daten des Startnetzes in die Ausgabe-Datei schreiben ________________*/

  if (first)
  {
    MainOutput("#\n# Start-Netz:         "
	       "%5d Knoten, %5d Elemente, %5d DOFs\n#\n",
		MeshNodes(mesh_), MeshElems(mesh_), MeshDofs(mesh_));
    first = FALSE;
  }

  /*___ Ortsfehler schaetzen ________________________________________________*/

  accepted = MeshEstim(mesh_);

  /*___ Erster Adaptionsschritt im aktuellen Zeitschritt? ___________________*/

  step1 = (adapt_.last_t != data->sca.t);
  if (step1)
    adapt_.last_t = data->sca.t;	/* Aktuelle Zeit merken		     */

  /*___ Anzahl Adaptionsschritte ueberschritten? Dann akzeptieren! __________*/

  if (step1)
    adapt_.cntadapt = 0;		/* Anzahl Adaptionsschritte init.    */

  if (!accepted && adapt_.cntadapt >= adapt_.maxadapt)
  {
    accepted = TRUE;
    Warning((TXT("MeshAccept: accepting mesh after %d adaption steps"),
	      adapt_.maxadapt));

    adapt_.cntadapt = 0;
  }

  /*___ Fehler zu gross? Dann Netz verfeinern! ______________________________*/

  if (!accepted)
  {
    /*___ Anzahl Elemente zur Verfeinerung/Vergroeberung bestimmen __________*/

    ElemEACH(elem)
      if (Mark(elem) & OM_Refine)
	refine++;
      if ((Mark(elem) & OM_Derefine) && (elem->parent != NULL))
	derefine++;
    ElemNEXT

    Message1((TXT("MeshAccept: %5d elements marked for refinement"),
	      refine));
    Message1((TXT("MeshAccept: %5d elements marked for coarsening"),
	      derefine));

    /*___ Netz anpassen _____________________________________________________*/

    if (!adapt_.remesh)			/* Hierarchische Netzanpassung	     */
    {
      adapted = BisectAdapt(mesh_);

      if (refine == 0 || !adapted)
	Error((TXT("MeshAccept: NO MESH REFINEMENT ==> INTERNAL ERROR")));
    }
    else				/* Wiedervernetzung		     */
    {
      /*___ "step1" zeigt erstes Remeshing in diesem Zeitschritt an _________*/

      adapted = RemeshAdapt(mesh_, step1);
    }

    /*___ Daten des neuen Netzes in die Ausgabe-Datei schreiben _____________*/

    if (adapted)
    {
      MainOutput("#\n# Netz-Verfeinerung:  "
		 "%5d Knoten, %5d Elemente, %5d DOFs\n#\n",
		  MeshNodes(mesh_), MeshElems(mesh_), MeshDofs(mesh_));

      adapt_.cntadapt++;
    }
  }

  return accepted;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshEdgeInit	- Kanten-Liste loeschen/erzeugen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshEdgeInit(
PMesh		mesh)
{
  PEdge		head;
  TIndex	e;

  MemENTER(MEM_MeshGeo);

  if (mesh->geo.edge != NULL)
  {
    MeshNodeEACH(mesh, node)		/* Knoten-Kanten-Referenzen loeschen */
      NodeEdgeEACH(node, edge)
	Free(_listwalk_);
      NodeEdgeNEXT
      node->edge  = NULL;
      node->edges = 0;
    MeshNodeNEXT

    MeshElemEACH(mesh, elem)		/* Element-Kanten-Referenzen loeschen*/
      for (e=0; e<elem->edges; e++)
        elem->edge[e] = NULL;
      elem->edges = 0;
    MeshElemNEXT

    MeshEdgeEACH(mesh, edge)		/* Kanten-Liste loeschen	     */
      EdgeFree(edge);
    MeshEdgeNEXT

    mesh->geo.edges = 0;
    mesh->geo.edmax = 0;
#ifdef IMPLICITBC
    mesh->histedge_ok = 0;	/* Bereits allokierte Kante-Hist. Var. loeschen */
#endif
  }
  else
  {
    AllocNew(head, TEdge, 1);
    Succ(head)	    = head;
    Pred(head)	    = head;
    mesh->geo.edge  = head;
    mesh->geo.edges = 0;
    mesh->geo.edmax = 0;
  }

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : EdgeDoFree	- Kante freigeben			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : edge	  (i  ) - Kante					     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		EdgeDoFree(
PEdge		edge)
{
  Free(edge);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshEdgeAdd	- Kante erzeugen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *		node1	  (i  ) - Endknoten 1  der Kante		     *
 *		node2	  (i  ) - Endknoten 2  der Kante		     *
 *		node3	  (i  ) - Mittelknoten der Kante		     *
 *									     *
 * Return     : PEdge		- Zeiger auf  die Kante			     *
 *									     *
 * Revisions  : 04-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PEdge		MeshEdgeAdd(
PMesh		mesh,
PNode		node1,
PNode		node2,
PNode		node3)
{
  PEdge		edge;
  TIndex	index;
  PEdgeDef	edgeDef;
  PNode		node1e;
  PNode		node2e;
  TIndex	elem_now, edge_now, e;

  MemENTER(MEM_MeshGeo);

  AllocNew(edge, TEdge, 1);				/* Neue Kante ...    */
  DL_ADD_LAST(mesh->geo.edges, mesh->geo.edge, edge);	/* ... ans Ende      */
  index		 = ++mesh->geo.edmax;			/* ... letzte Nummer */

  TypeOf(edge)	 = OT_Edge;				/* Objekt-Typ setzen */
  edge->number	 = index;				/* Nummer     merken */

  edge->mark	 = 0;					/* Kein Randstueck   */
  edge->s[0]	 = ZERO;
  edge->s[1]	 = ZERO;
  edge->s[2]	 = ZERO;

  edge->node[0]  = node1;				/* Knoten 1   merken */
  edge->node[1]  = node2;				/* Knoten 2   merken */
  edge->node[2]  = node3;				/* Mittelkn.  merken */
  
  if (node3 != NULL)        
    edge->nodes    = 3;
  else
    edge->nodes    = 2;

  NodeEdgeAdd(node1, edge);				/* Kante an Knoten 1 */
  NodeEdgeAdd(node2, edge);				/* Kante an Knoten 2 */
  if (node3 != NULL)
    NodeEdgeAdd(node3, edge);				/* Kante an Mittelkn.*/

  edge->elem[0]  = NULL;				/* Elemente loeschen */
  edge->elem[1]  = NULL;

  edge->parent	 = NULL;				/* Im groebsten Netz */
  edge->child[0] = NULL;				/* Noch keine Kinder */
  edge->child[1] = NULL;
  edge->child[2] = NULL;
  edge->child[3] = NULL;

  elem_now = 0;
  NodeElemEACH(node1, elem)				/* Angrenz. Elemente */
    edgeDef = ShapeTrans(elem->shape)->edge;

    for (edge_now=0 ; edge_now<edgeDef->edges ; edge_now++)
    {
      node1e = ElemNode(elem, edgeDef->edge[edge_now].node[0]-1);
      node2e = ElemNode(elem, edgeDef->edge[edge_now].node[1]-1);

      if ((node1 == node1e && node2 == node2e)		/* Kante gefunden?   */
       || (node1 == node2e && node2 == node1e))
      {
	AssertFatal((elem_now < 2), ("Zu viele Elemente an einer Kante!"));

	AssertFatal((node3 == NULL ||
		     node3 == ElemNode(elem,
				       edgeDef->edge[edge_now].midnode-1)),
		    ("Falscher Mittelknoten bei Kante %d: %d!=%d",
		     index,
		     node3->global,
		     ElemNode(elem, edgeDef->edge[edge_now].midnode-1)->global));

	elem->edge[edge_now] = edge;			/* Kante an Element  */
	edge->elem[elem_now] = elem;			/* Element an Kante  */
	edge->edge[elem_now] = edge_now;		/* Element-Kante Nr. */
	elem_now++;					/* naechstes Element */

	elem->edges = 0;				/* Kanten zaehlen    */
	for (e=0 ; e<edgeDef->edges ; e++)
	  if (elem->edge[e] != NULL)
	    elem->edges++;

	break;						/* nicht weitersuchen*/
      }
    }
  NodeElemNEXT

  MemLEAVE();

  return(edge);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshEdgeDel	- Kante loeschen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *		edge	  (i  ) - Kante					     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 24-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshEdgeDel(
PMesh		mesh,
PEdge		edge)
{
  if (edge->number == mesh->geo.edmax)
    mesh->geo.edmax--;

  DL_DELETE(mesh->geo.edges, edge);
  EdgeFree(edge);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : EdgeTreePreorder - Durchlaufe Kanten-Baum in "preorder"      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : edge	  (i  ) - Kante (Wurzel des Baums)		     *
 *		data	  (i  ) - Zeiger auf Benutzer-Daten		     *
 *		visit	  (i  ) - "Besuchs"-Funktion			     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 22-01-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		EdgeTreePreorder(
PEdge		edge,
Pointer		data,
FObjectVisit	visit)
{
  TIndex	i;

  visit((PObject)edge, data);

  for (i=0 ; i<4 ; i++)
    if (edge->child[i])
      EdgeTreePreorder(edge->child[i], data, visit);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : EdgeTreePostorder - Durchlaufe Kanten-Baum in "postorder"    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : edge	  (i  ) - Kante (Wurzel des Baums)		     *
 *		data	  (i  ) - Zeiger auf Benutzer-Daten		     *
 *		visit	  (i  ) - "Besuchs"-Funktion			     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 22-01-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		EdgeTreePostorder(
PEdge		edge,
Pointer		data,
FObjectVisit	visit)
{
  TIndex	i;

  for (i=0 ; i<4 ; i++)
    if (edge->child[i])
      EdgeTreePostorder(edge->child[i], data, visit);

  visit((PObject)edge, data);
}

#endif	/* DIM==2 */		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

#if	(DIM==3)		/*>>>>>>>>>>>>>>>>> 3D-Code <<<<<<<<<<<<<<<<<*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshSurfInit	- Flaechen-Liste loeschen/erzeugen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 22-01-98	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshSurfInit(
PMesh		mesh)
{
  PSurf		head;
  TIndex	s;

  MemENTER(MEM_MeshGeo);

  if (mesh->geo.surf != NULL)
  {
    MeshNodeEACH(mesh, node)		/* Knoten-Flaechen-Ref. loesch.      */
      NodeSurfEACH(node, surf)
	Free(_listwalk_);
      NodeSurfNEXT
      node->surf  = NULL;
      node->surfs = 0;
    MeshNodeNEXT

    MeshElemEACH(mesh, elem)		/* Element-Flaechen-Ref. loeschen    */
      for (s=0; s<elem->surfs; s++)
        elem->surf[s] = NULL;
      elem->surfs = 0;
    MeshElemNEXT

    MeshSurfEACH(mesh, surf)		/* Oberflaechen-Liste loeschen	     */
      SurfFree(surf);
    MeshSurfNEXT

    mesh->geo.surfs = 0;
    mesh->geo.sfmax = 0;
#ifdef IMPLICITBC
    mesh->histsurf_ok = 0;		/* HACK! */
#endif
  }
  else
  {
    AllocNew(head, TSurf, 1);
    Succ(head)	    = head;
    Pred(head)	    = head;
    mesh->geo.surf  = head;
    mesh->geo.surfs = 0;
    mesh->geo.sfmax = 0;
  }

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : SurfDoFree	- Flaeche freigeben			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : surf	  (i  ) - Oberflaeche				     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 22-01-98	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		SurfDoFree(
PSurf		surf)
{
  Free(surf->node);
  Free(surf);
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshSurfAdd	- Oberflaeche erzeugen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *		nodes	  (i  ) - Anzahl der Knoten			     *
 *		node	  (i  ) - Feld	 der Knoten			     *
 *									     *
 * Return     : PSurf		- Zeiger auf  die Oberflaeche		     *
 *									     *
 * Remark     : Im Feld "node" stehen zuerst die Eck- und danach die	     *
 *		Mittelknoten, entsprechend der Numerierung bei den	     *
 *		2-d Elementen PLATE6 und PLATE8.			     *
 *									     *
 * Revisions  : 23-01-98	- written by Gernot Eipper		     *
 *		14-04-98	- P.E.: Auch PLATE8-Unterstuetzung!	     *
 *									     *
\*---------------------------------------------------------------------------*/

PSurf		MeshSurfAdd(
PMesh		mesh,
TCount		nodes,
PNode		node[])
{
  PSurf		surf;
  TIndex	index, i, j;
  TCount	verts;
  PSurfDef	surfDef;
  TBool		found;
  PNode		thisSurfNode[4];
  PNode		elemSurfNode[4];
  TIndex	elem_now, surf_now, s;

  MemENTER(MEM_MeshGeo);

  switch (nodes)
  {
    case  3: verts = 3; break;
    case  6: verts = 3; break;
    case  4: verts = 4; break;
    case  5: verts = 4; break;
    case  8: verts = 4; break;
    default:
      Error(("MeshSurfAdd: Nur 3-, 4-, 5-, 6- oder 8-knotige Flaechen!"));
      MemLEAVE();
      return NULL;
  }

  AllocNew(surf, TSurf, 1);				/* Neue Flaeche ...  */
  DL_ADD_LAST(mesh->geo.surfs, mesh->geo.surf, surf);	/* ... ans Ende     */
  index		 = ++mesh->geo.sfmax;			/* ... letzte Nummer */

  TypeOf(surf)	 = OT_Surf;				/* Objekt-Typ setzen */
  surf->number	 = index;				/* Nummer     merken */

  surf->mark	 = 0;					/* Keine Randflaeche */

  surf->nodes	 = nodes;				/* Anzahl Knoten     */
  AllocNew(surf->node, PNode, nodes);			/* Neues  Knotenfeld */

  for (i=0 ; i<nodes ; i++)				/* Knoten eintragen  */
    surf->node[i] = node[i];

  for (i=0 ; i<nodes ; i++)				/* Flaeche an Knoten */
    if (node[i] != NULL)
      NodeSurfAdd(node[i], surf);

  /*___ Angrenzende Elemente bestimmen ______________________________________*/

  surf->elem[0]  = NULL;				/* Elemente loeschen */
  surf->elem[1]  = NULL;

  for (i=0 ; i<verts ; i++)				/* Eckknoten f.Suche */
    thisSurfNode[i] = node[i];

  for (i=0 ; i<verts ; i++)				/* Eckknoten sort.   */
    for (j=i+1 ; j<verts ; j++)
      if (thisSurfNode[i] > thisSurfNode[j])
	SWAP_PTR(thisSurfNode[i], thisSurfNode[j]);

  elem_now = 0;
  NodeElemEACH(node[0], elem)				/* Angrenz. Elemente */
    surfDef = ShapeTrans(elem->shape)->surf;

    for (surf_now=0 ; surf_now<surfDef->surfs ; surf_now++)
    {
      /*___ Eckknoten der aktuellen Elementflaeche holen und sortieren ______*/

      for (i=0 ; i<verts ; i++)
	elemSurfNode[i] = ElemNode(elem, surfDef->surf[surf_now].node[i]-1);

      for (i=0 ; i<verts ; i++)
	for (j=i+1 ; j<verts ; j++)
	  if (elemSurfNode[i] > elemSurfNode[j])
	    SWAP_PTR(elemSurfNode[i], elemSurfNode[j]);

      /*___ Eckknoten der aktuellen Elementflaeche mit Flaeche vergleichen __*/

      found = TRUE;
      for (i=0 ; found && i<verts ; i++)
	found = thisSurfNode[i] == elemSurfNode[i];

      if (found)
      {
	/*___ Flaeche gefunden? _____________________________________________*/

	AssertFatal((elem_now < 2), ("Zu viele Elemente an einer Flaeche!"));

	elem->surf[surf_now] = surf;			/* Flaeche an Element*/
	surf->elem[elem_now] = elem;			/* Element an Flaeche*/
	surf->surf[elem_now] = surf_now;		/* Element-Flaeche Nr*/
	elem_now++;					/* naechstes Element */

	elem->surfs = 0;				/* Flaechen zaehlen  */
	for (s=0 ; s<surfDef->surfs ; s++)
	  if (elem->surf[s] != NULL)
	    elem->surfs++;

	break;						/* nicht weitersuchen*/
      }
    }
  NodeElemNEXT

  MemLEAVE();

  return(surf);
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshSurfDel	- Oberflaeche loeschen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *		surf	  (i  ) - Oberflaeche				     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 23-01-98	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshSurfDel(
PMesh		mesh,
PSurf		surf)
{
  if (surf->number == mesh->geo.sfmax)
    mesh->geo.sfmax--;

  DL_DELETE(mesh->geo.surfs, surf);
  SurfFree(surf);
}

#endif	/* DIM==3 */		/*>>>>>>>>>>>>>>>>> 3D-Code <<<<<<<<<<<<<<<<<*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshNodeInit	- Knoten-Liste loeschen/erzeugen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 10-09-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshNodeInit(
PMesh		mesh)
{
  PNode		head;

  MemENTER(MEM_MeshGeo);

  if (mesh->geo.node != NULL)
  {
    MeshNodeEACH(mesh, node)
      NodeFree(node);
    MeshNodeNEXT

    mesh->geo.nodes = 0;
    mesh->geo.ndmax = 0;
  }
  else
  {
    AllocNew(head, TNode, 1);
    Succ(head)	    = head;
    Pred(head)	    = head;
    mesh->geo.node  = head;
    mesh->geo.nodes = 0;
    mesh->geo.ndmax = 0;
  }

  Debug3(("Groesse der Datenstruktur TDof : %3d Bytes", sizeof(TDof )));
  Debug3(("Groesse der Datenstruktur TNode: %3d Bytes", sizeof(TNode)));
  Debug3(("Groesse der Datenstruktur TElem: %3d Bytes", sizeof(TElem)));
#if	(DIM==2)
  Debug3(("Groesse der Datenstruktur TEdge: %3d Bytes", sizeof(TEdge)));
#else
  Debug3(("Groesse der Datenstruktur TSurf: %3d Bytes", sizeof(TSurf)));
#endif	/* DIM */
  Debug3(("Groesse der Datenstruktur TMesh: %3d Bytes", sizeof(TMesh)));

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeDoFree	- Knoten freigeben			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NodeDoFree(
PNode		node)
{
  NodeElemEACH(node, elem)
    Free(_listwalk_);
  NodeElemNEXT

#if	(DIM==2)
  NodeEdgeEACH(node, edge)
    Free(_listwalk_);
  NodeEdgeNEXT
#endif	/* DIM==2 */

#if	(DIM==3)
  NodeSurfEACH(node, surf)
    Free(_listwalk_);
  NodeSurfNEXT
#endif	/* DIM==3 */

  Free(node->dof);
  Free(node);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshNodeAdd	- Knoten erzeugen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *		coord	  (i  ) - Koordinaten des Knotens		     *
 *									     *
 * Return     : PNode		- Zeiger auf  den Knoten		     *
 *									     *
 * Revisions  : 20-04-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PNode		MeshNodeAdd(
PMesh		mesh,
TCoord		coord)
{
  PNode		node;
  TIndex	index;
  TIndex	d;

  MemENTER(MEM_MeshGeo);

  if (mesh->geo.nodes == 0)				/* Erster Knoten?    */
  {
    for (d=0 ; d<DIM ; d++)				/* BB initialisieren */
      mesh->geo.bbmin[d] = mesh->geo.bbmax[d] = coord[d];
  }
  else
  {
    for (d=0 ; d<DIM ; d++)				/* sonst:	     */
    {							/* BB aktualisieren  */
      if (mesh->geo.bbmin[d] > coord[d])
	  mesh->geo.bbmin[d] = coord[d];
      if (mesh->geo.bbmax[d] < coord[d])
	  mesh->geo.bbmax[d] = coord[d];
    }
  }

  AllocNew(node, TNode, 1);				/* Neuer Knoten ...  */
  DL_ADD_LAST(mesh->geo.nodes, mesh->geo.node, node);	/* ... ans Ende      */
  index		= ++mesh->geo.ndmax;			/* ... letzte Nummer */

  TypeOf(node)	= OT_Node;				/* Objekt-Typ setzen */
  node->global	= node->number	 = index;		/* Nummer merken     */
  node->ref[X]	= node->act[X]	 = coord[X];		/* Koord. merken     */
  node->ref[Y]	= node->act[Y]	 = coord[Y];
#if	(DIM==3)
  node->ref[Z]	= node->act[Z]	 = coord[Z];
#endif

  node->dofs	= 0;					/* Keine DOFs	     */
  node->dof	= NULL;

  node->elems	= 0;					/* Keine Elemente    */
  node->elem	= NULL;

#if	(DIM==2)
  node->edges	= 0;					/* Keine Kanten      */
  node->edge	= NULL;
#endif

#if	(DIM==3)
  node->surfs	= 0;					/* Keine Flaechen    */
  node->surf	= NULL;
#endif	/* DIM==3 */

  MemLEAVE();

  return(node);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshNodeDel	- Knoten loeschen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *		node	  (i  ) - Knoten				     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 24-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshNodeDel(
PMesh		mesh,
PNode		node)
{
  if (node->number == mesh->geo.ndmax)
    mesh->geo.ndmax--;

  DL_DELETE(mesh->geo.nodes, node);
  NodeFree(node);
}

#if	(DIM==2)		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeEdgeAdd	- Kante an Knoten anfuegen (sortiert!)	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		edge	  (i  ) - Kante					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 22-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NodeEdgeAdd(
PNode		node,
PEdge		edge)
{
  PEdgeList	last, this, item;
  PNode		node1;
  PEdge		edge2;
  PNode		node2;

  MemENTER(MEM_MeshGeo);

  /*___ Bestimme den anderen Knoten der Kante _______________________________*/

  node1 = (node != edge->node[0] ? edge->node[0] : edge->node[1]);

  /*___ Gehe alle schon eingefuegten Kanten durch ___________________________*/

  last = NULL;
  this = node->edge;
  while (this != NULL)
  {
    /*___ Bestimme den anderen Knoten der momentanen Kante __________________*/

    edge2 = this->data;
    node2 = (node != edge2->node[0] ? edge2->node[0] : edge2->node[1]);

    /*___ Liegt der Knoten der einzufuegenden Kante "davor" (im Uhrz.sinn) __*/

    if (CoordBefore(node->ref, node1->ref, node2->ref))
      break;

    /*___ Nein, dann weiter suchen __________________________________________*/

    last = this;
    this = this->next;
  }

  /*___ Lege neuen Listeneintrag an; Nachfolger ist die gefundene Kante _____*/

  AllocNew(item, TEdgeList, 1);
  item->data = edge;
  item->next = this;

  /*___ Kein Vorgaenger? Dann am Listenkopf anhaengen, sonst hinter "last" __*/

  if (last == NULL)
    node->edge = item;
  else
    last->next = item;

  /*___ Jetzt gibt es eine Kante mehr _______________________________________*/

  node->edges++;

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeEdgeDel	- Kante an einem Knoten loeschen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		edge	  (i  ) - Kante					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 25-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NodeEdgeDel(
PNode		node,
PEdge		edge)
{
  SL_DELETE(TEdgeList, node->edges, node->edge, edge);
}

#endif	/* DIM==2 */		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

#if	(DIM==3)		/*>>>>>>>>>>>>>>>>> 3D-Code <<<<<<<<<<<<<<<<<*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeSurfAdd	- Flaeche an Knoten anfuegen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		surf	  (i  ) - Flaeche				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 29-01-98	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NodeSurfAdd(
PNode		node,
PSurf		surf)
{
  PSurfList	last, this, item;

  MemENTER(MEM_MeshGeo);

  /*___ Gehe alle schon eingefuegten Flaechen durch _________________________*/

  last = NULL;
  this = node->surf;
  while (this != NULL)
  {
    last = this;
    this = this->next;
  }

  /*___ Lege neuen Listeneintrag an; Nachfolger ist die gefundene Flaeche ___*/

  AllocNew(item, TSurfList, 1);
  item->data = surf;
  item->next = this;

  /*___ Kein Vorgaenger? Dann am Listenkopf anhaengen, sonst hinter "last" __*/

  if (last == NULL)
    node->surf = item;
  else
    last->next = item;

  /*___ Jetzt gibt es eine Flaeche mehr _____________________________________*/

  node->surfs++;

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeSurfDel	- Flaeche an einem Knoten loeschen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		surf	  (i  ) - Flaeche				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 29-01-98	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NodeSurfDel(
PNode		node,
PSurf		surf)
{
  SL_DELETE(TSurfList, node->surfs, node->surf, surf);
}

#endif	/* DIM==3 */		/*>>>>>>>>>>>>>>>>> 3D-Code <<<<<<<<<<<<<<<<<*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeElemAdd	- Element an einem Knoten anfuegen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		elem	  (i  ) - Element				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 25-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NodeElemAdd(
PNode		node,
PElem		elem)
{
  MemENTER(MEM_MeshGeo);
  SL_ADD(TElemList, node->elems, node->elem, elem);
  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeElemDel	- Element an einem Knoten loeschen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		elem	  (i  ) - Element				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 25-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NodeElemDel(
PNode		node,
PElem		elem)
{
  SL_DELETE(TElemList, node->elems, node->elem, elem);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshNodeFromIndex	- Hole Knoten nach Knoten-Index      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *		index	  (i  ) - Knoten-Index				     *
 *									     *
 * Return     : PNode		- Zeiger auf den Knoten			     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PNode		MeshNodeFromIndex(
PMesh		mesh,
TIndex		index)
{
  TCount	nodes = mesh->geo.nodes;
  PNode		node;

  if (index < nodes/2)
  {
    node = Succ(mesh->geo.node);
    while (node != mesh->geo.node && NodeGlobal(node) != index)
      node = Succ(node);
  }
  else
  {
    node = Pred(mesh->geo.node);
    while (node != mesh->geo.node && NodeGlobal(node) != index)
      node = Pred(node);
  }

  if (NodeGlobal(node) == index)
    return node;
  else
    return NULL;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshNodeFromNumber	- Hole Knoten nach Knoten-Nummer     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *		number	  (i  ) - Knoten-Nummer				     *
 *									     *
 * Return     : PNode		- Zeiger auf den Knoten			     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PNode		MeshNodeFromNumber(
PMesh		mesh,
TIndex		number)
{
  PNode		node = NULL;

  MeshNodeEACH(mesh, walk)
    if (NodeNumber(walk) == number)
    {
      node = walk;
      break;
    }
  MeshNodeNEXT

  return node;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeNeighbours	- Knoten-Nachbarn von Mittelknoten	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		node1	  (  o) - Nachbar 1				     *
 *		node2	  (  o) - Nachbar 2				     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 13-02-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		NodeNeighbours(
PNode		node,
PNode	       *node1,
PNode	       *node2)
{
  TBool		ok;

#if	(DIM==2)

  if ((ok = (NodeEdges(node) == 1)))			/* Mittelknoten?     */
  {
   *node1 = node->edge[0].data->node[0];		/* 1. Knoten	     */
   *node2 = node->edge[0].data->node[1];		/* 2. Knoten	     */

    /*
     * N.B.: Bei infiniten Elementen haben die Aussenknoten nur EINEN Nachbarn,
     *	     es handelt sich also nicht um einen "gewoehnlichen" Mittelknoten!
     */

    if (node->edge[0].data->node[2] == NULL)
    {
      /*___ Pruefen, ob auch ein infinites Element dranhaengt! ______________*/

      Assert((ShapeTrans(node->elem->data->shape)->type >= BT_MapPl3),
	     ("Fehler in Kanten-Struktur (Knoten %d):\n\t\t"
	      "Infinites Element erwartet", NodeGlobal(node)));

      /*___ Es gibt keine Nachbarn! _________________________________________*/

      ok = FALSE;
    }
#ifdef	EBUG
    else
    {
      Assert((node->edge[0].data->node[2] == node),
	     ("Fehler in Kanten-Struktur (Knoten %d)", NodeGlobal(node)));
    }
#endif
  }
  else //if (NodeEdges(node) == 0)	// wenn keine edges eingelesen sind, bzw. eine .edges datei, innere kanten werden müssen 
 {	    // einen nachbarn haben, das ist aus #elif	(DIM==3) so übernommen
	 
  PElem		elem;
  PEdgeDef	edgeDef;
  TBool		midnode;
  TCount	edges;
  TEdgeLocal   *edge;
  PNode		node3 = NULL;
  TIndex	e;

  /*___ Finde lokale Kante mit diesem Knoten als Mittelknoten _______________*/

  elem = node->elem->data;
  ok   = (elem != NULL);
  if (ok)
  {
    edgeDef = ShapeTrans(elem->shape)->edge;
    midnode = edgeDef->midnode;
    edges   = edgeDef->edges;
    edge    = edgeDef->edge;

    for (e=0 ; e<edges ; e++)
    {
     *node1 =		ElemNode(elem, edge[e].node[0]-1);
     *node2 =		ElemNode(elem, edge[e].node[1]-1);



      // node3 = midnode ? ElemNode(elem, edge[e].midnode-1) : NULL;
      node3 = edge[e].midnode != 0 ? ElemNode(elem, edge[e].midnode-1) : NULL;

      if (node3 == node)
	break;
    }

    ok = (node == node3);
	 
	 
	 }
  }	
#elif	(DIM==3)

  PElem		elem;
  PEdgeDef	edgeDef;
  TBool		midnode;
  TCount	edges;
  TEdgeLocal   *edge;
  PNode		node3 = NULL;
  TIndex	e;

  /*___ Finde lokale Kante mit diesem Knoten als Mittelknoten _______________*/

  elem = node->elem->data;
  ok   = (elem != NULL);
  if (ok)
  {
    edgeDef = ShapeTrans(elem->shape)->edge;
    midnode = edgeDef->midnode;
    edges   = edgeDef->edges;
    edge    = edgeDef->edge;

    for (e=0 ; e<edges ; e++)
    {
     *node1 =		ElemNode(elem, edge[e].node[0]-1);
     *node2 =		ElemNode(elem, edge[e].node[1]-1);


      // node3 = midnode ? ElemNode(elem, edge[e].midnode-1) : NULL;
      node3 = edge[e].midnode != 0 ? ElemNode(elem, edge[e].midnode-1) : NULL;

      if (node3 == node)
	break;
    }

    ok = (node == node3);
  }

#endif	/* DIM==3 */

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeGetDofValue - Skalierter Knotenwert (evtl. interpoliert) *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		dof	  (i  ) - Freiheitsgrad				     *
 *									     *
 * Return     : TValue		- (interpolierter) Wert			     *
 *									     *
 * Revisions  : 13-02-1996	- written by Peter Ellsiepen		     *
 *		30-12-1996	- P.E.: Skalierung (dimensionslose GLn)      *
 *									     *
\*---------------------------------------------------------------------------*/

TValue		NodeGetDofValue(
PNode		node,
TIndex		dof)
{
  PNode		node1, node2;
  TValue	value;
  PDofDef	dofdef;

  if (dof < NodeDofs(node))				/* Knotenwert vorh.? */
    value = NodeDofValue(node, dof);
  else							/* nein: dann interp.*/
  {

#if	(DIM==2)

    if ((NodeEdges(node) == 1)
     && (node->edge[0].data->node[2] == NULL))
    {
      PElem		elem, elem2;
      PShapeDef		shape;
      FBasisEval	eval;
      TCoord		local;
      TTrans		inv;
      TValue		shval[50];
      TCoord		dummy[50];
      TCount		nodes;
      TIndex		n;

      /*
       * Bei infiniten Elementen haben die Aussenknoten nur EINEN Nachbarn,
       * es handelt sich also nicht um einen "gewoehnlichen" Mittelknoten!
       */

      /*___ Pruefen, ob auch ein infinites Element dranhaengt! ______________*/

      elem = node->elem->data;

      Assert((elem != NULL && NodeElems(node) == 1),
	     ("NodeGetDofValue: Fehler an Knoten %d:\n\t\t"
	      "Nur ein Element erwartet", NodeGlobal(node)));

      shape = elem->shape;

      Assert((ShapeTrans(shape)->type >= BT_MapPl3),
	     ("NodeGetDofValue: Fehler an Knoten %d:\n\t\t"
	      "Infinites Element erwartet", NodeGlobal(node)));

      /*___ Formfunktionen auswerten ________________________________________*/

      eval  = ShapeBasis(shape, ShapeDofTrial(shape, dof))->eval;

      elem2 = TransElemFindOld(elem, node->ref, local);

      Assert((elem2 == elem),
	     ("NodeGetDofValue: Fehler an Knoten %d:\n\t\t"
	      "Umrechnen global->lokal", NodeGlobal(node)));

      nodes = eval(local, inv, shval, dummy, dummy);
      value = 0.0;
      for (n=0 ; n<nodes ; n++)
	value += shval[n] * NodeDofValue(ElemNode(elem, n), dof);
    }
    else if (  (NodeEdges(node) == 0)  && (ShapeTrans(node->elem->data->shape)->type == BT_Plat3b) )
    {
      PElem		elem;
      PShapeDef		shape;
      TIndex		n;
    
     elem = node->elem->data;
    
     shape = elem->shape;
    
   
   
     Assert((ShapeTrans(shape)->type == BT_Plat3b),
	    ("NodeGetDofValue: Fehler an Knoten %d:\n\t\t"
	     "MINI Element erwartet", NodeGlobal(node)));

      value = 0.0;
      for (n=0 ; n<3 ; n++)
	value += NodeDofValue(ElemNode(elem, n), dof) / 3.0;
	
	
    }
    else

#endif	/* DIM==2 */

    if (NodeNeighbours(node, &node1, &node2)		/* Nachbarn gefunden?*/
     && NodeDofs(node1) > dof				/* DOF vorhanden?    */
     && NodeDofs(node2) > dof)
    {
      value = 0.5 * (NodeDofValue(node1, dof) + NodeDofValue(node2, dof));
    }
    else
    {
      Warning(("DOF %d an Knoten %d existiert nicht; Wert ist 0.0",
	       dof, NodeGlobal(node)));
      value = ZERO;
    }
  }

  dofdef = &ArrayAt(node->elem->data->shape->dof, dof); /* DOF-Definition    */

  return value * dofdef->scale;				/* Skalierter Wert   */
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeDofsAlloc	- Allokiere Knoten-Freiheitsgrade	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i/o) - Knoten				     *
 *		index	  (i  ) - Index des Knotens im Element (1..n)	     *
 *		shape	  (i  ) - Ansatzfunktionen des Elements		     *
 *									     *
 * Return     : TCount		- Anzahl der neu allokierten Freiheitsgrade  *
 *									     *
 * Revisions  : 26-02-1997	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		NodeDofsAlloc(
PNode		node,
TIndex		index,
PShapeDef	shape)
{
  TCount	node_dofs;

  MemENTER(MEM_MeshAlg);

  /*___ Bestimme die Zahl der DOFs des Knotens aus den Ansatzfunktionen _____*/

  node_dofs = 0;
  ArrayEACH(shape->dof, TDofDef, dofDef)

    /*
     * Wenn der Index des Knotens im Element <= der Anzahl der Knoten der
     * Ansatzfunktionen dieses Freiheitsgrades ist, dann "lebt" dieser
     * Freiheitsgrad an diesem Knoten.
     * ACHTUNG: Hier wird angenommen, dass nur superparametrische Elemente
     *		vorkommen und dass Knoten mit h"oheren Ans"atzen immmer
     *		gr"o"sere Indizes haben als Knoten mit niedrigeren Ans"atzen.
     *		(Beispiel: Dreieck mit linearen Ans"atzen hat die Eckknoten
     *		 1,2 und 3; mit quadratischen Ans"atzen bleiben diese erhalten
     *		 und zus"atzlich gibt es Kantenmittelknoten 4,5 und 6).
     */

    if (index <= ShapeBasis(shape, dofDef->trial)->nodes)
      node_dofs++;
  ArrayNEXT

  /*___ Pruefe Integritaet __________________________________________________*/

  if (node->dofs == 0)				/* Noch keine DOF-Anzahl?    */
    node->dofs = node_dofs;

  if (node->dofs != node_dofs)
    Fatal(("Knoten %d hat inkompatible DOF-Anzahlen", NodeGlobal(node)));

  /*___ Allokiere und initialisiere neues DOF-Feld __________________________*/

  if (node->dof == NULL)			/* Noch kein DOF-Feld?	     */
  {
    AllocNew(node->dof, TDof, node_dofs);
    NodeDofEACH(node, dof)
      DofNumber(dof) = -1;
      DofType(dof)   = DT_None;
      dof->assign    = ZERO;
      dof->delta     = ZERO;
      dof->u	     = NULL;
      dof->up	     = NULL;
    NodeDofNEXT
  }
  else
    node_dofs = 0;

  MemLEAVE();

  return node_dofs;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodePrintInfo	- Informationen ueber einen Knoten anzeigen  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		indent	  (i  ) - Einrueckung				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 29-01-1999	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NodePrintInfo(
PNode		node,
TCount		indent)
{
  if (node == NULL)
  {
    Error((TXT("NodePrintInfo: NULL pointer")));
    return;
  }

  ErrorOutput(TXT("%*snode number=%5d, global=%5d, mark=0x%02x\n"),
	      indent, "", node->number, node->global, node->flags.mark);
#if	(DIM==2)
  ErrorOutput(TXT("%*s     dofs=%d, elems=%d, edges=%d\n"),
	      indent, "", node->dofs, node->elems, node->edges);
  ErrorOutput(TXT("%*s     ref=(%16.9e,%16.9e)\n"),
	      indent, "", node->ref[X], node->ref[Y]);
#else
  ErrorOutput(TXT("%*s     dofs=%d, elems=%d, surfs=%d\n"),
	      indent, "", node->dofs, node->elems, node->surfs);
  ErrorOutput(TXT("%*s     ref=(%16.9e,%16.9e,%16.9e)\n"),
	      indent, "", node->ref[X], node->ref[Y], node->ref[Z]);
#endif
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshElemInit	- Element-Liste loeschen/erzeugen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 10-09-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshElemInit(
PMesh		mesh)
{
  PElem		head;

  MemENTER(MEM_MeshGeo);

  if (mesh->geo.elem != NULL)
  {
    MeshElemEACH(mesh, elem)
      ElemFree(elem);
    MeshElemNEXT

    mesh->geo.elems = 0;
    mesh->geo.elmax = 0;
  }
  else
  {
    AllocNew(head, TElem, 1);
    Succ(head)	    = head;
    Pred(head)	    = head;
    mesh->geo.elem  = head;
    mesh->geo.elems = 0;
    mesh->geo.elmax = 0;
  }

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemDoFree	- Element freigeben			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ElemDoFree(
PElem		elem)
{
  Free(elem->hist);
  Free(elem->var);
  Free(elem->user);
  Free(elem->node);
#if	(DIM==2)
  Free(elem->edge);
#endif
#if	(DIM==3)
  Free(elem->surf);
#endif
  Free(elem);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshElemDel	- Element loeschen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *		elem	  (i  ) - Element				     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 24-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshElemDel(
PMesh		mesh,
PElem		elem)
{
  if (elem->number == mesh->geo.elmax)
    mesh->geo.elmax--;

  DL_DELETE(mesh->geo.elems, elem);
  ElemFree(elem);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshElemAdd	- Element erzeugen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Zeiger auf das Netz			     *
 *		shape_type(i  ) - Typ der Ansatzfunktionen		     *
 *		phys_type (i  ) - Typ der Physik			     *
 *									     *
 * Return     : PElem		- Zeiger auf das Element		     *
 *									     *
 * Revisions  : 20-04-95	- written by Peter Ellsiepen		     *
 *		18-01-97	- P.E.: Physik-Typ wird auch gleich gesetzt  *
 *									     *
\*---------------------------------------------------------------------------*/

PElem		MeshElemAdd(
PMesh		mesh,
TShapeType	shape_type,
TPhysType	phys_type)
{
  PElem		elem;
  TIndex	index;

  MemENTER(MEM_MeshGeo);

  AllocNew(elem, TElem, 1);				/* Neues Element ... */
  DL_ADD_LAST(mesh->geo.elems, mesh->geo.elem, elem);	/* ... ans Ende      */
  index		  = ++mesh->geo.elmax;			/* ... letzte Nummer */

  TypeOf(elem)	  = OT_Elem;				/* Objekt-Typ setzen */
  elem->number	  = index;				/* Nummer merken     */

  elem->dofs	  = 0;					/* Keine DOFs	     */
  elem->shape	  = &shapeDef_[shape_type];		/* Setze Formfunktion*/
  elem->phys	  = &physDef_[phys_type];		/* Setze Physik      */
  elem->mat	  = 0;					/* Setze 1.Mat.par.s.*/

  elem->hist	  = NULL;				/* Keine History-V.! */
  elem->var	  = NULL;				/* Keine interne V.! */
  elem->user	  = NULL;				/* Keine Benutzer-V. */

  elem->nodes	  = 0;					/* Keine Knoten      */
  AllocNew(elem->node, PNode, ElemShapeNodes(elem));	/* Neues Knotenfeld  */

#if	(DIM==2)
  elem->edges	  = 0;					/* Keine Kanten      */
  AllocNew(elem->edge, PEdge, ElemShapeEdges(elem));	/* Neues Kantenfeld  */
#endif

#if	(DIM==3)
  elem->surfs	  = 0;					/* Keine Flaechen    */
  AllocNew(elem->surf, PSurf, ElemShapeSurfs(elem));	/* Neues Flaechenfeld*/
#endif

  elem->parent	  = NULL;				/* Im groebsten Netz */
  elem->child	  = NULL;				/* Noch keine Kinder */
  elem->next	  = NULL;

  MemLEAVE();

  return(elem);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemNodeAdd	- Knoten an Element anfuegen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		node	  (i  ) - Knoten				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 20-04-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ElemNodeAdd(
PElem		elem,
PNode		node)
{
  ElemNode(elem, ElemNodes(elem)) = node;		/* Knoten an Element */
  ElemNodes(elem)++;

  NodeElemAdd(node, elem);				/* Element an Knoten */

#if	(DIM==2)

    if ( ElemNodes(elem) == ElemShapeNodes(elem)		/* Max. Winkel best. */
     && (ElemNodes(elem) == 3 || ElemNodes(elem) == 6))
    {
      TValue	phi[3];

      CoordAngles(ElemNode(elem,0)->ref,
		ElemNode(elem,1)->ref,
		ElemNode(elem,2)->ref,
		phi);
      ElemPeak(elem) = ArgMax(3, phi);

      if (phi[ElemPeak(elem)]/PI*180.0 > 120.0)
        Message(("Dreieck %4d hat stumpfen Winkel %5.1f Grad",
	       ElemNumber(elem), phi[ElemPeak(elem)]/PI*180.0));
    }

  if (ShapeTrans(elem->shape)->axial			/* Pruefe Rot.-Symm. */
   && NodeRefX(node) < ZERO)

    Warning(("Stupid User Error:\n\t\t       " \
	     "Element %4d ist rotations-symmetrisch und\n\t\t       " \
	     "Knoten  %4d hat negative r-Koordinate!!",
	     ElemNumber(elem), NodeGlobal(node)));

#endif	/* DIM==2 */

}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshElemFromIndex	- Hole Element nach Element-Index    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *		index	  (i  ) - Element-Index				     *
 *									     *
 * Return     : PElem		- Zeiger auf das Element		     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PElem		MeshElemFromIndex(
PMesh		mesh,
TIndex		index)
{
  TCount	elems = mesh->geo.elems;
  PElem		elem;

  if (index < elems/2)
  {
    elem = Succ(mesh->geo.elem);
    while (elem != mesh->geo.elem && ElemNumber(elem) != index)
      elem = Succ(elem);
  }
  else
  {
    elem = Pred(mesh->geo.elem);
    while (elem != mesh->geo.elem && ElemNumber(elem) != index)
      elem = Pred(elem);
  }

  if (ElemNumber(elem) == index)
    return elem;
  else
    return NULL;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemGaussCount	- Anzahl Gauss-Knoten bestimmen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		ordidx	  (i  ) - Nummer Quadratur-Ordnung		     *
 *									     *
 * Return     : TCount		- Anzahl				     *
 *									     *
 * Revisions  : 19-10-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		ElemGaussCount(
PElem		elem,
TIndex		ordidx)
{
  PShapeDef	shape = elem->shape;
  PQuadrature	gauss;

  /*___ Quadraturformel holen _______________________________________________*/

  gauss = ShapeGauss(shape, ordidx);

  Assert((gauss != NULL), ("Quadraturformel nicht initialisiert"));

  /*___ Anzahl Quadratur-Knoten zurueckgeben ________________________________*/

  return gauss->count;
}

//#ifdef IMPLICITBC
/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : EdgeGaussCount	- Anzahl Gauss-Knoten einer Kante bestimmen  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *			     *
 *									     *
 * Return     : TCount		- Anzahl				     *
 *									     *
 * Revisions  : 25-08-05	- written by A. Salinas			     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		EdgeGaussCount(
PElem		elem)
{
  PShapeDef	shape = elem->shape;
  PQuadrature	gauss;

  /*___ Hole Rand-Quadraturformel __________________________________________*/

  gauss = ShapeBound(shape);

  Assert((gauss != NULL), ("Quadraturformel nicht initialisiert"));

  /*___ Anzahl Quadratur-Knoten zurueckgeben ________________________________*/

  return gauss->count;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : SurfGaussCount	- Anzahl Gauss-Knoten einer Oberfl. bestim.  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *			     *
 *									     *
 * Return     : TCount		- Anzahl				     *
 *									     *
 * Revisions  : 07-06-06	- written by B.M.			     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		SurfGaussCount(
PElem		elem)
{
  PShapeDef	shape = elem->shape;
  PQuadrature	gauss;

  /*___ Hole Rand-Quadraturformel __________________________________________*/

  gauss = ShapeBound(shape);

  Assert((gauss != NULL), ("Quadraturformel nicht initialisiert"));

  /*___ Anzahl Quadratur-Knoten zurueckgeben ________________________________*/

  return gauss->count;
}
//#endif

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemGaussPoint	- Position und Gewicht eines Gauss-Kn. best. *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		ordidx	  (i  ) - Nummer Quadratur-Ordnung		     *
 *		num	  (i  ) - Nummer Gauss-Knoten			     *
 *		pos	  (  o) - Position des Knotens			     *
 *		wgt	  (  o) - Gewicht  des Knotens			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 19-10-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ElemGaussPoint(
PElem		elem,
TIndex		ordidx,
TIndex		num,
TCoord		pos,
TValue	       *wgt)
{
  PShapeDef	shape = elem->shape;
  PQuadrature	gauss;
  PQuadPoint	point;
  TIndex	i;

  /*___ Quadraturformel holen _______________________________________________*/

  gauss = ShapeGauss(shape, ordidx);

  Assert((gauss != NULL), ("Quadraturformel nicht initialisiert"));

  /*___ Quadraturknoten holen und Position und Gewicht zurueckgeben _________*/

  point = &(gauss->point[num]);

  for (i=0 ; i<DIM ; i++)
    pos[i] = point->local[i];

  *wgt = point->weight;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemBoundGaussPoint	- Position und Gewicht eines Gauss-Kn. 
 *                         			  am Elementrand (Kante/Flaeche) bestimmen. *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem    (i  ) - elem				     *
 *              num	    (i  ) - Nummer Gauss-Knoten			     *
 *              pos	    (  o) - Position des Knotens			     *
 *              wgt	    (  o) - Gewicht  des Knotens			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 09-12-13	- written by Maik Schenke   		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ElemBoundGaussPoint(
PElem		elem,
TIndex		num,
TCoord		pos,
TValue	       *wgt)
{
  PShapeDef     shape = elem->shape;
  PQuadrature   gauss;
  PQuadPoint    point;
  TIndex        i;

  /*___ Quadraturformel holen _______________________________________________*/

  gauss = ShapeBound(shape);

  Assert((gauss != NULL), ("Quadraturformel nicht initialisiert"));

  /*___ Quadraturknoten holen und Position und Gewicht zurueckgeben _________*/

  point = &(gauss->point[num]);

  for (i=0 ; i<DIM ; i++)
    pos[i] = point->local[i];

  *wgt = point->weight;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemVarsAlloc	- Interne Variablen fuer Element allokieren  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		vars	  (i  ) - Anzahl interne Variablen		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 07-03-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ElemVarsAlloc(
PElem		elem,
TCount		vars)
{
  TCount	size;
  TCount	count;

  MemENTER(MEM_MeshAlg);

  Free(elem->var);					/* Altes freigeben   */

  if (ElemVars(elem) != vars)
    Fatal(("INTERNER FEHLER: Falsche Variablenanzahl in Element %d",
	   ElemNumber(elem)));

  if (vars > 0)
  {
    count = ElemGaussCount(elem, 0);			/* normale Ordnung   */


#if (DIM==2)
    size  = 5 * count * vars;			/* Gesamtzahl	(2-d) */
#elif (DIM==3)
    size  = 7 * count * vars;			/* Gesamtzahl	(3-d) */
#endif	/* DIM */
    //orig: size  = count * vars;				/* Gesamtzahl	     */
    
    Allocate(elem->var, TValue, size);			/* Interne Variablen */
  }

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemGetVarValue - Skalierter Variablenwert (History/intern)  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		q	  (i  ) - Gausspunkt				     *
 *		vardef	  (i  ) - Definition der Variablen		     *
 *									     *
 * Return     : TValue		- (skalierter) Wert			     *
 *									     *
 * Revisions  : 20-01-1997	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TValue		ElemGetVarValue(
PElem		elem,
TIndex		q,
PVarDef		vardef)
{
  TValue	value;
  PValue	hist;

  if (vardef == NULL)
    value = ZERO;
  else
  {
    if (vardef->hist)					/* History-Variable  */
    {
      if (histEuler)
	hist = ElemHistNew(elem, q);
      else
	hist = ElemHistNewQ(elem, q, histStages);

      if (vardef->index < 0)
	value = 0.0;
      else
	value = hist[vardef->index];
    }
    else
      value = ElemGetVar(elem, q, vardef->index);	/* interne Variable  */

    value *= vardef->scale;				/* Skalierter Wert   */
  }

  return value;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemVolume	- Volumen eines Elements		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		refconf   (i  ) - Auswertung auf Referenz?		     *
 *									     *
 * Return     : TValue		- Volumen				     *
 *									     *
 * Revisions  : 22-04-1997	- written by Peter Ellsiepen		     *
 *		19-02-1999	- P.E.: axial nur in 2-d abfragen	     *
 *									     *
\*---------------------------------------------------------------------------*/

TValue		ElemVolume(
PElem		elem,
TBool		refconf)
{
  TValue	volume;
  TIndex	order;
  TCount	count;
  TIndex	q;
  TCoord	local;
  TValue	weight;
  TCoord	global;
  TValue	jacobian;
  TTrans	inv;
  TValue	value[27];
  TCoord	deriv[27];

  /*___ Integral V = (\int 1 dv) bilden _____________________________________*/

  volume = ZERO;				/* Initialisierung mit 0.0   */
  order  = 0;					/* Normale Integrationsordn. */
  count  = ElemGaussCount(elem, order);
  for (q=0 ; q<count ; q++)			/* Schleife ueber Gauss-Pkt. */
  {
    /*___ Auswertung der Geometrie-Transformation ___________________________*/

    ElemGaussPoint(elem, order, q,  local, &weight);
    ShapeTransEval(elem, refconf, local, global, &jacobian, inv, value, deriv);

#if	(DIM==2)
    if (ShapeTrans(elem->shape)->axial)		/* Rotationssymmetrie?	     */
      jacobian /= global[X];			/* Nicht mit r multiplizieren*/

    /*
     * N.B.: In ShapeTransEval wird bei Rotationssymmetrie das Volumenelement
     *	     dv = r dr dz berechnet und (hier) nach "jacobian" zurueckgegeben.
     *	     Hier soll aber in 2-d die Flaeche des Elements berechnet werden!
     *	     (Ohne die Korrektur wuerde das Volumen des Rotationskoerpers
     *	      berechnet, der durch das Element dargestellt wird!)
     */
#endif	/* DIM==2 */

    /*___ Volumen gemaess Quadraturformel aufsummieren ______________________*/

    volume += weight * jacobian;		/* Funktion "Identisch 1"    */
  }

  return volume;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : EdgeTreePreorder - Durchlaufe Element-Baum in "preorder"     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element (Wurzel des Baums)		     *
 *		data	  (i  ) - Zeiger auf Benutzer-Daten		     *
 *		visit	  (i  ) - "Besuchs"-Funktion			     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 22-01-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ElemTreePreorder(
PElem		elem,
Pointer		data,
FObjectVisit	visit)
{
  PElem		child;

  visit((PObject)elem, data);

  for (child = elem->child; child != NULL; child = child->next)
    ElemTreePreorder(child, data, visit);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : EdgeTreePostorder - Durchlaufe Element-Baum in "postorder"   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element (Wurzel des Baums)		     *
 *		data	  (i  ) - Zeiger auf Benutzer-Daten		     *
 *		visit	  (i  ) - "Besuchs"-Funktion			     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 22-01-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ElemTreePostorder(
PElem		elem,
Pointer		data,
FObjectVisit	visit)
{
  PElem		child;

  for (child = elem->child; child != NULL; child = child->next)
    ElemTreePostorder(child, data, visit);

  visit((PObject)elem, data);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemPrintInfo	- Informationen ueber ein Element anzeigen   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		indent	  (i  ) - Einrueckung				     *
 *		nodes	  (i  ) - Auch Knoten-Infos anzeigen?		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 29-01-1999	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ElemPrintInfo(
PElem		elem,
TCount		indent,
TBool		nodes)
{
  char		s[20];

  if (elem == NULL)
  {
    Error((TXT("ElemPrintInfo: NULL pointer")));
    return;
  }

  ErrorOutput(TXT("%*selem number=%5d, mark=0x%02x, peak=%d, refs=%d\n"),
	      indent, "",
	      elem->number, elem->flags.mark, ElemPeak(elem), ElemRefs(elem));
  ErrorOutput(TXT("%*s     dofs=%d, shape=%s, phys=%s, mat=%d\n"),
	      indent, "",
	      elem->dofs, elem->shape->name, elem->phys->name, elem->mat);

  if (elem->parent == NULL)
    strcpy(s, "NULL");
  else
    sprintf(s, "%5d", elem->parent->number);

#if	(DIM==2)
  ErrorOutput(TXT("%*s     nodes=%d, edges=%d, parent=%s\n"),
	      indent, "", elem->nodes, elem->edges, s);
#else
  ErrorOutput(TXT("%*s     nodes=%d, surfs=%d, parent=%s\n"),
	      indent, "", elem->nodes, elem->surfs, s);
#endif

  if (nodes)
  {
    ElemNodeEACH(elem, node)
      NodePrintInfo(node, indent+5);
    ElemNodeNEXT
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshInit	- Modul initialisieren			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 07-03-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshInit()
{
  TIndex	d;

  if (mesh_ == NULL)
  {
    MemENTER(MEM_MeshGeo);

    AllocNew(mesh_, TMesh, 1);

    TypeOf(mesh_) = OT_Mesh;
    Number(mesh_) = 1;

    for (d=0 ; d<DIM ; d++)
    {
      mesh_->geo.bbmin[d] = 0.0;
      mesh_->geo.bbmax[d] = 0.0;
    }

    mesh_->geo.ndmax  = 0;
    mesh_->geo.nodes  = 0;
    mesh_->geo.node   = NULL;

    mesh_->geo.elmax  = 0;
    mesh_->geo.elems  = 0;
    mesh_->geo.elem   = NULL;

    mesh_->geo.elems0 = 0;
    mesh_->geo.elem0  = NULL;

#if	(DIM==2)
    mesh_->geo.edmax  = 0;
    mesh_->geo.edges  = 0;
    mesh_->geo.edge   = NULL;

    mesh_->geo.edges0 = 0;
    mesh_->geo.edge0  = NULL;
#endif

    mesh_->initialized = FALSE;
    mesh_->node_ok     = FALSE;
    mesh_->time_ok     = FALSE;
    mesh_->dofs_ok     = FALSE;
    mesh_->hist_ok     = FALSE;
#ifdef IMPLICITBC
#if	(DIM==2)
    mesh_->histedge_ok = FALSE;
#elif	(DIM==3)
    mesh_->geo.sfmax  = 0;
    mesh_->geo.surfs  = 0;
    mesh_->geo.surf   = NULL;

    mesh_->geo.surfs0 = 0;
    mesh_->geo.surf0  = NULL;

    mesh_->histsurf_ok = FALSE;
#endif
#endif
    MemLEAVE();
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshMacroInit	- Module fuer me_... initialisieren	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 23-10-98	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshMacroInit()
{
  TIndex	i;
  char		name[20];
  char		help[80];

#if (DIM == 2)

  /*___ Defaults fuer Adaptivitaets-Makros __________________________________*/

  adapt_.remesh    = FALSE;
  adapt_.last_t    = -1.0;
  adapt_.reflevel  = 0;

  strcpy  (adapt_.basename, "");
  strcpy  (adapt_.options, "");
  AllocNew(adapt_.refopt, char, 4);
  strcpy  (adapt_.refopt, "-d1");

  adapt_.emeth	   = EM_SPR;
  adapt_.rmeth	   = RM_GLP;
  adapt_.errtol    = TRUE;

  adapt_.rtol	   = 0.0;		 /* defaultmaessig keine Ortsadapt.  */
  adapt_.coath	   = 0.2;

  adapt_.order	   = 0.0;
  adapt_.gvol	   = 0.0;
  adapt_.emin	   = 0.001;
  adapt_.emax	   = 0.01;
  adapt_.eshrink   = 0.1;
  adapt_.egrowth   = 1.5;
  adapt_.esafety   = 0.9;

  adapt_.ffmaxel   = 5000;
  adapt_.ffequal   = 2.0;
  adapt_.ffcoarse  = 0.2;
  adapt_.ffrefine  = 0.1;

  adapt_.maxadapt  = 20;
  adapt_.cntadapt  = 0;

  adapt_.evol	   = NULL;
  adapt_.sizef	   = NULL;

#endif /* DIM == 2 */

  /*___ Standard-Makros definieren __________________________________________*/

  MacroSetMode(MM_Default);

  MacroDefine("mesh", "m",
	      "[<command> <args>]",
	      TXT("Enter PANDAS/MESH mesh generator or run mesh commands"),
	      RunMesh);

  /*___ Mesh-Makros definieren ______________________________________________*/

  MacroDefPrompt(MM_Mesh, "PANDAS/MESH> ");
  MacroSetMode	(MM_Mesh);

  MacroDefine("mesh", "m",
	      "[<command> <args>]",
	      TXT("Duplicate of mesh command inside PANDAS/MESH"),
	      RunMesh);

  MacroDefine("return", "r",
	      "n/a",
	      TXT("Leave PANDAS/MESH mesh generator"),
	      RunReturn);

#if (DIM == 2)

  MacroDefSub	(SET_MACRO,
		 "emeth", "<int>|<string>",
		 TXT("Select error indicator\n\t\t   " \
		     "(1=ZZ, 2=SPR, 3=OMX)"),
		 FALSE, &EstimSetClient, &adapt_.emeth);

  MacroDefSub	(SET_MACRO,
		 "rmeth", "<int>|<string>",
		 TXT("Select refinement strategy\n\t\t   " \
		     "(1=ZZ, 2=OB, 3=GLP/LB)"),
		 FALSE, &RefineSetClient, &adapt_.rmeth);

  MacroDefBool	("errtol", TXT("Use tolerance-weighted error measures?"),
		 FALSE, &adapt_.errtol);

  MacroDefDouble("rtol", TXT("Relative tolerance for h-adaptivity in space"),
		 FALSE, &adapt_.rtol);

  for (i=0 ; i<MAX_INDICATORS ; i++)
  {
    sprintf(name, "atol%d", i+1);
    sprintf(help, TXT("Absolute tolerance for error indicator %d"), i+1);
    MacroDefDouble(name, help, FALSE, &adapt_.atolx[i]);
    adapt_.atolx[i] = 0.0;

    sprintf(name, "wind%d", i+1);
    sprintf(help, TXT("Weight of error indicator for variable %d"), i+1);
    MacroDefDouble(name, help, FALSE, &adapt_.windx[i]);
    adapt_.windx[i] = 0.0;
  }
  adapt_.windx[0] = 1.0;

  MacroDefDouble("coath", TXT("Coarsening threshold <1"),
		 FALSE, &adapt_.coath);

  MacroDefDouble("order", TXT("User defined convergence order (0=automatic)"),
		 FALSE, &adapt_.order);

  MacroDefDouble("gvol", TXT("Volume (area) of computational domain"),
		 TRUE, &adapt_.gvol);

  MacroDefDouble("emin", TXT("Minimum element size (area relative to domain)"),
		 FALSE, &adapt_.emin);

  MacroDefDouble("emax", TXT("Maximum element size (area relative to domain)"),
		 FALSE, &adapt_.emax);

  MacroDefDouble("eshrink", TXT("Refinement limit (remeshing)"),
		 FALSE, &adapt_.eshrink);

  MacroDefDouble("egrowth", TXT("Coarsening limit (remeshing)"),
		 FALSE, &adapt_.egrowth);

  MacroDefDouble("esafety", TXT("Safety factor < 1 (remeshing)"),
		 FALSE, &adapt_.esafety);

  MacroDefInt	("ffmaxel", TXT("FF: Maximum number of elements"),
		 FALSE, &adapt_.ffmaxel);

  MacroDefDouble("ffequal", TXT("FF: Maximum error quotient emax/emin (>1)"),
		 FALSE, &adapt_.ffequal);

  MacroDefDouble("ffcoarse", TXT("FF: Proportion of elements to be coarsened"),
		 FALSE, &adapt_.ffcoarse);

  MacroDefDouble("ffrefine", TXT("FF: Proportion of elements to be refined"),
		 FALSE, &adapt_.ffrefine);

  MacroDefInt	("maxadapt", TXT("Maximum number of adaptions per time step"),
		 FALSE, &adapt_.maxadapt);

  MacroDefBool("remesh",
	       TXT("Remeshing (density) or refinement (bisection)"),
	       FALSE, &adapt_.remesh);

  MacroDefine("estim", "",
	      "",
	      TXT("Test adaptivity: invoke error estimator"),
	      RunEstim);

  MacroDefine("rmark", "",
	      "<index> ...",
	      TXT("Test adaptivity: " \
		  "mark elements for refinement"),
	      RunRmark);

  MacroDefine("umark", "",
	      "[<index>] ...",
	      TXT("Test adaptivity: " \
		  "mark elements for unrefinement"),
	      RunUmark);

  MacroDefine("adapt", "",
	      "",
	      TXT("Test adaptivity: " \
		  "invoke refinement/coarsening"),
	      RunAdapt);

  MacroDefine("refine", "",
	      "[n]",
	      TXT("Global refinement by triangle bisection"),
	      RunRefine);

  MacroDefine("remesh", "",
	      "",
	      TXT("Test adaptivity: invoke remeshing"),
	      RunRemesh);

  MacroDefString("refopt",
		 TXT("Options for remeshing: -d1, -d0 or -r" \
		     " (default: -d1)"),
		 FALSE, &adapt_.refopt);

  MacroDefine("gen", "",
	      "<basename> [\"<triangle options>\"]",
	      TXT("Run mesh generator TRIANGLE " \
		  "(with options and/or defaults)"),
	      RunMeshGen);

  MacroDefine("out", "",
	      "<filename> <nickname>|<varOrDofName> [gnu|fig|mtv]",
	      TXT("Save mesh in GNUPLOT, XFIG or MTV format"),
	      RunMeshOut);

  MacroDefine("read", "",
	      "<basename> <reflevel>",
	      TXT("Load triangle mesh"),
	      RunMeshRead);

#endif	/* DIM==2 */

  MacroSetMode(MM_Default);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshDone	- Modul schliessen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshDone()
{
  MeshFree(mesh_);
  VectorFree(adapt_.evol);
  VectorFree(adapt_.sizef);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshDoFree	- Freigeben eines Netzes		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 13-05-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	ElemFreeObject(
PObject		object,
PIndex		data)
{
  PElem		elem = (PElem)object;
  ElemFree(elem);
}

#if	(DIM==2)

static	void	EdgeFreeObject(
PObject		object,
PIndex		data)
{
  PEdge		edge = (PEdge)object;
  EdgeFree(edge);
}

#endif	/* DIM==2 */

void		MeshDoFree(
PMesh		mesh)
{
  TIndex	i;

  if (mesh != NULL)
  {
    if (mesh->geo.node != NULL)			/* Knotenliste freigeben     */
    {
      MeshNodeEACH(mesh, node)
	NodeFree(node);
      MeshNodeNEXT
      Free(mesh->geo.node);

      mesh->geo.ndmax = 0;
      mesh->geo.nodes = 0;
    }

    if (mesh->geo.elem != NULL)			/* Elementbaum freigeben     */
    {
      if (mesh->geo.elem0 != NULL)
      {
	StartMeshElemEACH(mesh, elem)
	  ElemTreePostorder(elem, NULL, ElemFreeObject);
	  Free(_listwalk_);
	StartMeshElemNEXT
	mesh->geo.elems0 = 0;
      }
      else
      {
	MeshElemEACH(mesh, elem)
	  ElemFree(elem);
	MeshElemNEXT
      }
      Free(mesh->geo.elem);

      mesh->geo.elmax = 0;
      mesh->geo.elems = 0;
    }

#if	(DIM==2)
    if (mesh->geo.edge != NULL)			/* Kantenbaum freigeben      */
    {
      if (mesh->geo.edge0 != NULL)
      {
	StartMeshEdgeEACH(mesh, edge)
	  EdgeTreePostorder(edge, NULL, EdgeFreeObject);
	  Free(_listwalk_);
	StartMeshEdgeNEXT
	mesh->geo.edges0 = 0;
      }
      else
      {
	MeshEdgeEACH(mesh, edge)
	  EdgeFree(edge);
	MeshEdgeNEXT
      }
      Free(mesh->geo.edge);

      mesh->geo.edmax = 0;
      mesh->geo.edges = 0;
    }
#endif	/* DIM==2 */

#if	(DIM==3)
    if (mesh->geo.surf != NULL)			/* Flaechenliste freigeben   */
    {
      MeshSurfEACH(mesh, surf)
	SurfFree(surf);
      MeshSurfNEXT
      Free(mesh->geo.surf);

      mesh->geo.sfmax = 0;
      mesh->geo.surfs = 0;
    }
#endif	/* DIM==3 */

    VectorFree(mesh->alg.u);			/* Algebraische Daten freig. */
    VectorFree(mesh->alg.up);
    VectorFree(mesh->alg.q);
    VectorFree(mesh->alg.qs);
    for (i=0 ; i<MAX_STAGES ; i++)
      VectorFree(mesh->alg.qps[i]);
    mesh->alg.qp = NULL;

    Free(mesh);					/* Netz freigeben	     */
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshSave	- Algebraische Daten in Daten sichern	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		mesh	  (i  ) - Zeiger auf das Netz			     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 07-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		MeshSave(
FILE	       *f,
PMesh		mesh,
TBool		binary)
{
  TBool		ok;
  TIndex	i;
  char		name[20];
  char		nodename[MAX_FILENAME];
  char		elemname[MAX_FILENAME];

  /*___ Algebraische Daten (Freiheitsgrade/History-Variablen) speichern _____*/

  ok = VectorSave   (f,  mesh->alg.u , "U"     , binary)
    && VectorSave   (f,  mesh->alg.up, "UP"    , binary)
    && VectorSave   (f,  mesh->alg.q , "Q"     , binary)
    && VectorSave   (f,  mesh->alg.qp, "QP"    , binary)
    && FileSaveIndex(f, &mesh->alg.rkmStages, 1, binary);

  /*___ Freiheitsgrade / Randwertvorgaben speichern _________________________*/

  MeshDofEACH(mesh, dof)
    ok = ok && FileSaveBytes(f, &dof->flags  , sizeof(TFlags), binary)
	    && FileSaveIndex(f, &dof->number ,		    1, binary)
	    && FileSaveValue(f, &dof->assign ,		    1, binary)
	    && FileSaveValue(f, &dof->delta  ,		    1, binary);
  MeshDofNEXT

  /*___ Globale Variablen speichern _________________________________________*/

  ok = ok && FileSaveIndex (f, &adapt_.reflevel,	    1, binary)
	  && FileSaveString(f,	adapt_.basename, MAX_FILENAME, binary)
	  && FileSaveString(f,	adapt_.options,		  100, binary);

  if (adapt_.emeth != 0   && adapt_.rmeth != 0 &&
      adapt_.rtol  != 0.0 && adapt_.remesh)
				/* -> Ortsadaptivitaet mit Wiedervernetzung */
  {
    sprintf(nodename, "%s.%d.node", adapt_.basename, adapt_.reflevel+1);
    sprintf(elemname, "%s.%d.ele", adapt_.basename, adapt_.reflevel+1);

    Warning((" Um nach dem Laden des Status weiterrechnen zu\n\t\t\t"
	     "koennen, duerfen die folgenden Dateien nicht geloescht\n\t\t\t"
	     "werden: %s, %s", nodename, elemname));
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshLoad	- Algebraische Daten aus Datei laden	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *		mesh	  (i  ) - Zeiger auf das Netz			     *
 *		binary	  (i  ) - Eingabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 07-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		MeshLoad(
FILE	       *f,
PMesh		mesh,
TBool		binary)
{
  TBool		ok;
  TIndex	i, stages;

  /*___ Algebraische Daten (Freiheitsgrade/History-Variablen) laden _________*/

  ok = VectorLoad   (f, &mesh->alg.u , binary)
    && VectorLoad   (f, &mesh->alg.up, binary)
    && VectorLoad   (f, &mesh->alg.q , binary)
    && VectorLoad   (f, &mesh->alg.qp, binary)
    && FileLoadIndex(f, &stages, 1   , binary);

  if (ok && stages != mesh->alg.rkmStages)
  {
    Error(("Falsche Anzahl Runge-Kutta-Stufen!"));
    ok = FALSE;
  }

  /*___ Freiheitsgrade / Randwertvorgaben laden _____________________________*/

  MeshDofEACH(mesh, dof)
    ok = ok && FileLoadBytes(f, &dof->flags  , sizeof(TFlags), binary)
	    && FileLoadIndex(f, &dof->number ,		    1, binary)
	    && FileLoadValue(f, &dof->assign ,		    1, binary)
	    && FileLoadValue(f, &dof->delta  ,		    1, binary);
  MeshDofNEXT

  /*___ Globale Variablen laden _____________________________________________*/

  ok = ok && FileLoadIndex (f, &adapt_.reflevel,	    1, binary)
	  && FileLoadString(f,	adapt_.basename, MAX_FILENAME, binary)
	  && FileLoadString(f,	adapt_.options,		  100, binary);

  return ok;
}

#if	(DIM==2)		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

/*---------------------------------------------------------------------------*\
 *                                                                           *
 * Name       EdgeNodeDofIndex	-   Computes an array of dof indicies within *
 *                                  the element of the dofs at the nodes     *
 *                                  of the given surface                     *
 *                                                                           *
 *---------------------------------------------------------------------------*
 *                                                                           *
 * Parameter  : mesh	  (i  ) - pointer on element                         *
 *              edge	  (i  ) - pointer on edge                            *
 *              dof       (i  ) - compute indicies list for which dof        *
 *              dofIndex  (  o) - pointer on dof array                       *
 *                                                                           * 
 * Return     : TBool           - alles klar?                                *
 *                                                                           *
 * Revisions  : 01-02-14	- written by Maik Schenke                        *
 *                                                                           *
\*---------------------------------------------------------------------------*/

TBool   EdgeNodeDofIndex(
PElem           elem,
PEdge           edge,
TIndex          dof,
TIndex         *dofIndex)
{
  PNode     node=NULL;
  
  TCount    index = 0;
  TIndex    n;

  ElemNodeEACH(elem, node)
    for (n=0; n < edge->nodes; n++)
    {
        if (node == edge->node[n])
        {
            dofIndex[n] = index + dof - 1;
        }
    }
    index += node->dofs;
  ElemNodeNEXT
  
  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshCalcEdges	- Berechnet die Kantenliste des Netzes	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 11-11-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

/*
 * Von jedem Element werden alle lokalen Kanten durchlaufen. Wenn diese Kante
 * noch nicht eingefuegt ist (d.h. nicht in der Kantenliste eines Endknotens
 * vorhanden ist), wird sie eingefuegt und mitgezaehlt.
 */

void		MeshCalcEdges(
PMesh		mesh)
{
  PEdgeDef	edgeDef;
  TBool		midnode;
  TCount	edges;
  TEdgeLocal   *edge;
  PNode		node1, node2, node3;
  TIndex	e, p, j;
  TBool		found, ok;
  PBoundaryPart part;
  TCoord	n, p1, p2;
  TValue	b, norm;

  Message(("Bestimme die Kantenverbindungen des Netzes ..."));

  /*___ Kanten-Liste neu anlegen ____________________________________________*/

  MeshEdgeInit(mesh);

  /*___ Alle Elemente durchgehen ____________________________________________*/

  MeshElemEACH(mesh, elem)

    /*___ Alle Elementkanten durchgehen _____________________________________*/

    edgeDef = ShapeTrans(elem->shape)->edge;
    midnode = edgeDef->midnode;
    edges   = edgeDef->edges;
    edge    = edgeDef->edge;

    for (e=0 ; e<edges ; e++)
    {
      node1 =		ElemNode(elem, edge[e].node[0]-1);
      node2 =		ElemNode(elem, edge[e].node[1]-1);


      // node3 = midnode ? ElemNode(elem, edge[e].midnode-1) : NULL;
      node3 = edge[e].midnode != 0 ? ElemNode(elem, edge[e].midnode-1) : NULL;

      /*___ Pruefen, ob Kante schon aufgenommen _____________________________*/

      found = FALSE;
      NodeEdgeEACH(node1, edge1)
	if ((edge1->node[0] == node1 && edge1->node[1] == node2)
	 || (edge1->node[1] == node1 && edge1->node[0] == node2))
	{
	  found = TRUE;
	  break;
	}
      NodeEdgeNEXT

      /*___ Nicht gefunden? Dann Kante aufnehmen! ___________________________*/

      if (!found)
	EdgeAdd(node1, node2, node3);
    }
  MeshElemNEXT

  /*___ Gibt es eine Geometrie? Dann Randstuecknummern bestimmen! ___________*/

  if (boundary_ != NULL)
  {
    /*___ Alle Randstuecke durchsuchen ______________________________________*/

    ok = TRUE;
    for (p=0 ; ok && p<boundary_->parts ; p++)
    {
      part = boundary_->part[p];
      if (part->verts > 2)
	Warning(("Kantensuche auf gekruemmtem Rand %d nicht moeglich", p+1));
      else
      {
	/*___ Berechne Hesse-Normalform der Geraden des Randstuecks _________*/

	p1[X] = boundary_->vx[part->vert[0]];	/* Punkt 1 des Randstuecks   */
	p1[Y] = boundary_->vy[part->vert[0]];
	p2[X] = boundary_->vx[part->vert[1]];	/* Punkt 2 des Randstuecks   */
	p2[Y] = boundary_->vy[part->vert[1]];

	n [X] = -(p2[Y] - p1[Y]);		/* Normalenvektor	     */
	n [Y] =   p2[X] - p1[X];
	norm  = SQRT(n[X]*n[X] + n[Y]*n[Y]);
	if (norm < MACHEPS)
	  Error(("Randstueck %d hat Laenge 0", p+1));
	else
	{
	  n[X] /= norm;
	  n[Y] /= norm;
	}
	b = n[X]*p1[X] + n[Y]*p1[Y];		/* Abstand vom Ursprung      */

	MeshEdgeEACH(mesh, edge)
	  if (ok
	   && edge->elem[1] == NULL		/* Randkante ...	     */
	   && edge->mark    == 0)		/* ... noch ohne Randstueck? */
	  {
	    if (FABS(n[X]*NodeRefX(edge->node[0]) +	/* Knoten 1 auf RS?  */
		     n[Y]*NodeRefY(edge->node[0]) - b) < MACHEPS*1.0E2
	     && FABS(n[X]*NodeRefX(edge->node[1]) +	/* Knoten 2 auf RS?  */
		     n[Y]*NodeRefY(edge->node[1]) - b) < MACHEPS*1.0E2)
	    {
	      /*___ Knoten auf den Rand projizieren _________________________*/

	      edge->mark = part->mark;

	      for (j=0 ; ok && j<3 && edge->node[j] != NULL ; j++)
	      {
		ok = BoundPartProject(part, edge->node[j], &edge->s[j]);
		if (!ok)
		  Message(("Projektionsfehler: Knoten %d (s=%6f), Rand %d",
			   NodeGlobal(edge->node[j]), edge->s[j], part->mark));
	      }

	      /*___ Lag Kante auf der Geraden des RS aber nicht innerhalb? __*/

	      if (!ok)
	      {
		edge->mark = 0;			/* Randstueck-Eintrag weg ...*/
		edge->s[0] = ZERO;
		edge->s[1] = ZERO;
		edge->s[2] = ZERO;
		ok = TRUE;			/* ... und weiter suchen!    */
	      }
	      else
	      {
		/*___ Knoten nach Parameter s sortieren _____________________*/

		if (edge->s[0] > edge->s[1])
		{
		  real	sh;
		  PNode nh;

		  sh		= edge->s   [0];
		  nh		= edge->node[0];
		  edge->s   [0] = edge->s   [1];
		  edge->node[0] = edge->node[1];
		  edge->s   [1] = sh;
		  edge->node[1] = nh;
		}

		if (! (edge->node[2] == NULL ||
		       (edge->s[0] <= edge->s[2] && edge->s[2] <= edge->s[1])))
		{
		  Error(("Fehler in der Knoten-Reihenfolge an Kante %d",
			 Number(edge)));
		  ok = FALSE;
		}

		/*
		 * N.B.: Die Knoten-Reihenfolge muss sein: Anfang-Ende-Mitte
		 *	 (vgl. Auswertung Basis-Funktion BasisLine3)
		 */

		/*___ Pruefen, ob Kante auch innerhalb des Randstuecks ist __*/

		if (edge->s[0] < ZERO || edge->s[1] > ONE)
		{
		  edge->mark = 0;
		  edge->s[0] = ZERO;
		  edge->s[1] = ZERO;
		  edge->s[2] = ZERO;
		}
	      }
	    }
	  }
	MeshEdgeNEXT
      }
    }
  }
}
#else /* DIM == 3 */

/*---------------------------------------------------------------------------*\
 *                                                                           *
 * Name       SurfNodeDofIndex	-   Computes an array of dof indicies within *
 *                                  the element of the dofs at the nodes     *
 *                                  of the given surface                     *
 *                                                                           *
 *---------------------------------------------------------------------------*
 *                                                                           *
 * Parameter  : mesh	  (i  ) - pointer on element                         *
 *              surf	  (i  ) - pointer on surf                            *
 *              dof       (i  ) - compute indicies list for which dof        *
 *              dofIndex  (  o) - pointer on dof array                       *
 *                                                                           * 
 * Return     : TBool           - alles klar?                                *
 *                                                                           *
 * Revisions  : 01-02-14	- written by Maik Schenke                        *
 *                                                                           *
\*---------------------------------------------------------------------------*/

TBool   SurfNodeDofIndex(
PElem           elem,
PSurf           surf,
TIndex          dof,
TIndex         *dofIndex)
{
  PNode     node=NULL;
  
  TCount    index = 0;
  TIndex    n;

  ElemNodeEACH(elem, node)
    for (n=0; n < surf->nodes; n++)
    {
        if (node == surf->node[n])
        {
            dofIndex[n] = index + dof - 1;
        }
    }
    index += node->dofs;
  ElemNodeNEXT
  
  return TRUE;
}

#endif

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshCalcBandwidth- Schaetze Bandbreite der Steifigkeitsmatrix*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *									     *
 * Return     : TCount		- geschaetzte Bandbreite		     *
 *									     *
 * Revisions  : 04-11-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

/*
 * Die Bandbreite ist bestimmt durch den groessten Abstand von benachbarten
 * Knoten multipliziert mit der Anzahl der Freiheitsgrade an diesen Knoten.
 *
 */

TCount		MeshCalcBandwidth(
PMesh		mesh)
{
  TCount	max_band = 0;
  TCount	cur_band;
  TIndex	min_idx;
  TIndex	max_idx;
  TIndex	cur_idx;

  Message(("Schaetze die Bandbreite der Systemmatrix ..."));

  /*___ Berechne obere Schranke fuer die Bandbreite _________________________*/

  MeshElemEACH(mesh, elem)

    /*___ Berechne maximale DOF-Differenz an diesem Element _________________*/

    min_idx = MeshDofs(mesh);
    max_idx = 0;
    ElemDofEACH(elem, dof)
      cur_idx = DofNumber(dof);
      min_idx = MIN(cur_idx, min_idx);
      max_idx = MAX(cur_idx, max_idx);
    ElemDofNEXT

    /*___ Berechne die Bandbreite aus diesem Element ________________________*/

    cur_band = max_idx - min_idx;

    /*___ Nimm immer das Maximum ____________________________________________*/

    max_band = MAX(cur_band, max_band);
  MeshElemNEXT

  MeshBandwidth(mesh) = max_band;
  Debug(("Geschaetzte Bandbreite ist %d.", MeshBandwidth(mesh)));

  return MeshBandwidth(mesh);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshCalcRowlength- Schaetze max. Zeilenlaenge der Steif.m.   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *									     *
 * Return     : TCount		- geschaetzte Zeilenlaenge		     *
 *									     *
 * Revisions  : 04-11-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

/*
 * Von jedem Knoten werden die Knoten aller Nachbarelemente durchlaufen und,
 * falls der nicht gleich dem Knoten selbst ist, an die Nachbarliste gehaengt.
 * Dabei wird vorher nachgeschaut, ob der Knoten schon vorhanden ist, so dass
 * jeder Nachbarknoten nur einmal vorkommt.
 *
 * Die Zeilenlaenge ist bestimmt durch die mit einem Freiheitsgrad eines
 * Knotens gekoppelten Freiheitsgrade von Nachbarknoten.
 * Deshalb muss man die Anzahl der Freiheitsgrade aller Nachbarknoten eines
 * Knotens addieren und erhaelt eine obere Schranke der Zeilenlaenge einer
 * Zeile von einem diesem Knoten zugeordneten Freiheitsgrad.
 *
 * Nachbarknoten sind hier Knoten, die ueber ein Element gekoppelt sind!
 */

TCount		MeshCalcRowlength(
PMesh		mesh)
{
  TCount	max_len = 0;
  TCount	min_len = INT_MAX;
  TCount	cur_len;
  TList		list;
  PListItem	item;
  PNode        *nopp;

  Message(("Berechne Abschaetzungen fuer die Zeilenlaengen ..."));

  /*___ Alle Knoten durchgehen ______________________________________________*/

  MeshNodeEACH(mesh, node)

    /*___ Neue Nachbarliste anlegen, Zeilenlaenge mitzaehlen ________________*/

    ListNew(&list);
    cur_len = NodeDofs(node);			/* Zeilenlaenge=1+Nachbarn   */

    /*___ Alle Nachbarknoten (d.h. Element-Knoten von Nachbarelementen) _____*/

    NodeElemEACH(node, elem)
      ElemNodeEACH(elem, node2)

	/*___ Der Knoten selbst kommt auch vor, ist aber kein Nachbar! ______*/

	if (node2 != node)
	{
	  /*___ Nachbarknoten in der Liste suchen ___________________________*/

	  item = ListSearch(&list, (PItemData)node2, cmp_pointer);

	  /*___ Wenn nicht gefunden, dann an die Liste anhaengen ____________*/

	  if (item == NULL)
	  {
	     nopp = ListAddLast(&list, PNode, 1);	/* Knoten als neuer  */
	    *nopp = node2;				/* ... knoten-Nachbar*/

	    cur_len += NodeDofs(node2);			/* Zaehlen der DOFs  */
	  }
	}
      ElemNodeNEXT
    NodeElemNEXT

    /*___ Bestimme Maximum/Minimum der Zeilenlaengen ________________________*/

    max_len = MAX(cur_len, max_len);
    min_len = MIN(cur_len, min_len);

    /*___ Nachbarliste freigeben (war nur zum Aussortieren von doppelten!)___*/

    ListFree(&list);

  MeshNodeNEXT

  MeshMinRowlen(mesh) = min_len;
  MeshMaxRowlen(mesh) = max_len;

  Debug(("Min./max. Zeilenlaenge ist %d/%d.",
	 MeshMinRowlen(mesh), MeshMaxRowlen(mesh)));

  return MeshMaxRowlen(mesh);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshPrintInfo	- Gib Zusammenfassung der Netz-Daten aus     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 04-11-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshPrintInfo(
PMesh		mesh)
{
#if	(DIM==2)
  if (mesh->geo.edge == NULL)
    MeshCalcEdges(mesh);
#endif

  MeshCalcRowlength(mesh);
  MeshCalcBandwidth(mesh);

#ifdef	ENGLISH
  ErrorOutput("\n");
  ErrorOutput("\t\t     Information about current mesh\n");
  ErrorOutput("\t=======================================================\n\n");
#if	(DIM==2)
  ErrorOutput("\tNumber nodes:   %6d     Number edges:         %6d\n",
		MeshNodes(mesh), MeshEdges(mesh));
#else
  ErrorOutput("\tNumber nodes:   %6d     Number surfaces:      %6d\n",
		MeshNodes(mesh), MeshSurfs(mesh));
#endif
  ErrorOutput("\tNumber elements:%6d     Matrix bandwidth:     %6d\n",
		MeshElems(mesh), MeshBandwidth(mesh));
  ErrorOutput("\tNumber D.O.F.'s:%6d     Max. entries per row: %6d\n",
		MeshDofs(mesh) , MeshMaxRowlen(mesh));
  ErrorOutput("\n");
#endif	/* ENGLISH */

#ifdef	GERMAN
  ErrorOutput("\n");
  ErrorOutput("\t\t      Informationen ueber das Netz\n");
  ErrorOutput("\t=======================================================\n\n");
#if	(DIM==2)
  ErrorOutput("\tAnzahl Knoten:  %6d     Anzahl Kanten:        %6d\n",
		MeshNodes(mesh), MeshEdges(mesh));
#else
  ErrorOutput("\tAnzahl Knoten:  %6d     Anzahl Oberflaechen:  %6d\n",
		MeshNodes(mesh), MeshSurfs(mesh));
#endif
  ErrorOutput("\tAnzahl Elemente:%6d     Matrix-Bandbreite:    %6d\n",
		MeshElems(mesh), MeshBandwidth(mesh));
  ErrorOutput("\tAnzahl D.O.F.'s:%6d     Zeilen-Besetzung (max):%5d\n",
		MeshDofs(mesh) , MeshMaxRowlen(mesh));
  ErrorOutput("\n");
#endif	/* GERMAN */
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshDofsAlloc	- Allokiere Speicher fuer die Knoten-DOFs    *
 *				  und pruefe die Integritaet		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 20-04-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshDofsAlloc(
PMesh		mesh)
{
  TIndex	elem_node;
  TCount	elem_dofs;
  TCount	mesh_dofs;

  MemENTER(MEM_MeshAlg);

  Message(("Allokiere DOF-Speicher, pruefe Netzintegritaet ..."));

  /*___ Gehe alle Elemente durch ____________________________________________*/

  MeshElemEACH(mesh, elem)

    /*___ Gehe alle Element-Knoten durch ____________________________________*/

    elem_dofs = 0;
    elem_node = 1;

    ElemNodeEACH(elem, node)

      /*___ Allokiere neue Knoten-DOFs bzw. pr"ufe Integrit"at ______________*/

      (void) NodeDofsAlloc(node, elem_node, elem->shape);

      /*___ Summiere Element-Freiheitsgrade _________________________________*/

      elem_dofs += NodeDofs(node);

      elem_node++;
    ElemNodeNEXT

    /*___ Speichere Element-Freiheitsgrade __________________________________*/

    ElemDofs(elem) = elem_dofs;
  MeshElemNEXT

  /*___ Zaehle und speichere Netz-Freiheitsgrade ____________________________*/

  mesh_dofs = 0;
  MeshNodeEACH(mesh, node)
    mesh_dofs += NodeDofs(node);
  MeshNodeNEXT

  MeshDofs(mesh) = mesh_dofs;

  Message(("System hat %d Freiheitsgrade (D.O.F.'s)", MeshDofs(mesh)));

  /*___ Allokiere Netz-Freiheitsgrad-Vektoren _______________________________*/

  mesh->alg.u  = VectorResize(mesh->alg.u , mesh_dofs);
  mesh->alg.up = VectorResize(mesh->alg.up, mesh_dofs);

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshDofsAssign	- Bestimme Indizes fuer alle Freiheitsgrade  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 20-04-95	- written by Peter Ellsiepen		     *
 *		18-01-99	- P.E.: Knotensuche mit O(n^2) durch	     *
 *					Knotenfeld  mit O(n)   ersetzt	     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshDofsAssign(
PMesh		mesh)
{
  PNode        *ndarr;
  TIndex	index;
  TCount	nodes;
  PNode		node;
  TIndex	n;

  Message(("Bestimme DOF-Indizes im Gleichungssystem ..."));

  /*___ Lege Knoten-Feld zur schnellen Zuordnung Nummer -> Knoten an ________*/

  /*
   * Das Feld wird nach den internen Nummern sortiert (node->number), die
   * durch die Renumerierung aus den externen Nummern (node->global) entstehen.
   * Die Knotenliste (MeshNodeEACH) ist nach den externen Nummern sortiert, so
   * dass darueber nicht effizient der Knoten mit einer gegebenen internen
   * Nummer bestimmt werden kann.
   */

  nodes = MeshNodes(mesh);
  AllocNew(ndarr, PNode, nodes+1);
  MeshNodeEACH(mesh, node)
    ndarr[node->number] = node;
  MeshNodeNEXT

  /*___ Gehe alle Knoten durch ______________________________________________*/

  index = 1;
  for (n=1 ; n<=nodes ; n++)
  {
    /*___ Hole Knoten mit Nummer 'n' ueber das Umsetzungs-Feld ______________*/

    node = ndarr[n];

    /*___ Weise allen DOFs ihre Indizes zu __________________________________*/

    NodeDofEACH(node, dof)
      dof->number = index++;
    NodeDofNEXT
  }

  /*___ Setze die Zeiger in den Vektor der Freiheitsgrade ___________________*/

  DofEACH(dof)
    dof->u  = VectorGetPtr(mesh->alg.u , dof->number);
    dof->up = VectorGetPtr(mesh->alg.up, dof->number);
  DofNEXT

  mesh->dofs_ok = TRUE;

  /*___ Gib das Knoten-Feld wieder frei _____________________________________*/

  Free(ndarr);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshDofsUpdate	- Update der Knoten auf aktuelle Konf.	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *		u	  (i  ) - Vektor mit aktuellen Knoten-Freiwerten     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 16-04-96	- written by Peter Ellsiepen		     *
 *		31-12-96	- P.E.: Skalierung (dimensionslose GLn)      *
 *		07-02-97	- P.E.: Nur Update auf aktuelle Konf.	     *
 *		04-04-97	- P.E.: Bug-Korrektur geometrisch nichtlinear*
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshDofsUpdate(
PMesh		mesh,
PVector		u)
{
  TIndex	d;
  PDofDef	dofdef;
  TValue	dofval;

  /*___ Update der aktuellen Konfiguration fuer alle Knoten _________________*/

  /*
   * ACHTUNG: Es wird angenommen, dass die Verschiebung in den ersten 2 (3)
   *	      Freiheitsgraden abgelegt ist!!
   *
   */

  MeshNodeEACH(mesh, node)
    for (d=0 ; d<DIM ; d++)
    {
      dofdef	   = &ArrayAt(node->elem->data->shape->dof, d);
      dofval	   = VectorGetVal(u, NodeDofNumber(node,d)) * dofdef->scale;
      node->act[d] = node->ref[d] + dofval;
    }
  MeshNodeNEXT
}

#ifdef IMPLICITBC
#if	(DIM==2)
/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshHistEdgeAlloc - Allokiere Speicher fuer die              * 
 *                                 History-Var. der am Rand liegenden Kanten *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *		s	  (i  ) - Anzahl der Runge-Kutta-Stufen		     *
 *		euler	  (i  ) - Implizit Euler?			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 25-08-05	- written by A. Salinas   		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshHistEdgeAlloc(
PMesh		mesh,
TCount		s,
TBool		euler)
{
  TCount	hists;
  TCount	count;
  TIndex	index;
  TBool		found;
  TIndex	i;

  MemENTER(MEM_MeshAlg);

  /*___ Verfahren und Stufenzahl merken (fuer ElemGetVarValue) ______________*/

  histEuler  = euler;
  histStages = s;

  /*___ Bestimme die Anzahl der History-Variablen des Netzes ________________*/

  hists = 0;
  MeshEdgeEACH(mesh, edge)
    /* ___ Ist die Kante dieses Elementes am Rand? und liegt sie auf Rand z.B. 3? _________________*/
      
    if (edge->elem[1] == NULL)
    {
       hists += EdgeHists(edge) * EdgeGaussCount(edge->elem[0]);
    }
  MeshEdgeNEXT
  MeshHistEdge(mesh) = hists;

  if (hists > 0)
  {
    /*___ Speichere die Anzahl der Runge-Kutta-Stufen _______________________*/

    mesh->alg.rkmStages = s;

    /*___ Gib Speicher der History-Variablen evtl. frei _____________________*/

    if (mesh->alg.q_edge)
    {
      /*___ Gibt es schon History-Variablen != 0.0? Dann warnen! ____________*/

      found = FALSE;
      for (i=1 ; !found && i<=mesh->alg.q_edge->n ; i++)
	found = VectorGetVal(mesh->alg.q_edge, i) != ZERO;

      if (found)
	Error(("Aenderung der History waehrend der Integration\n"
         "\t\t\t==> History-Daten aller auf dem Rand liegenden Kanten verloren!"));

      /*___ History-Variablen freigeben _____________________________________*/

      VectorFree(mesh->alg.q_edge);
      VectorFree(mesh->alg.qs_edge);
      for (i=0 ; i<MAX_STAGES ; i++)
	VectorFree(mesh->alg.qps_edge[i]);
      mesh->alg.qp_edge = NULL;
    }

    /*___ Allokiere Speicher fuer die Vektoren ______________________________*/

    mesh->alg.q_edge  = VectorNew(hists);	/* Loesung bei t_n	     */
    mesh->alg.qs_edge = VectorNew(hists);	/* Loesung bei t_{n+1}	     */

    for (i=0 ; i<MAX_STAGES ; i++)		/* Vorsichtshalber loeschen  */
      mesh->alg.qps_edge[i] = NULL;
    mesh->alg.qp_edge = NULL;

    if (euler)					/* Implizit Euler?	     */
      count = 2;				/* ==> 2 Felder		     */
    else
    {						/* Sonst: Runge-Kutta	     */
      count = s + 3;				/* ==> 4 + (s-1) Felder      */

      for (i=0 ; i<=s ; i++)			/* Stufenableitungen	     */
	mesh->alg.qps_edge[i] = VectorNew(hists);

      mesh->alg.qp_edge = mesh->alg.qps_edge[0];/* Stufe 0 ist q'(t_n)	     */
    }

    /*___ Setze die Zeiger von den Kanten in die Vektoren ________________*/

    index = 1;
    MeshEdgeEACH(mesh, edge)
    
    /* ___ Liegt diese Kante am Rand? und liegt sie auf Rand z.B. 3?_________*/
      if (edge->elem[1] == NULL)
      {
         Allocate(edge->hist, PValue, count);	/* Zeiger-Feld allokieren    */

         if (euler)				/* Implizit Euler?	     */
         {
	   edge->hist[0] = VectorGetPtr(mesh->alg.q_edge , index);
	   edge->hist[1] = VectorGetPtr(mesh->alg.qs_edge, index);
         }
         else					/* Sonst: Runge-Kutta	     */
         {
	   edge->hist[    0] = VectorGetPtr(mesh->alg.q_edge     , index);

	   for (i=0 ; i<=s ; i++)
	     edge->hist[i+1] = VectorGetPtr(mesh->alg.qps_edge[i], index);

	   edge->hist[  s+2] = VectorGetPtr(mesh->alg.qs_edge    , index);
         }

         index += EdgeHists(edge) * EdgeGaussCount(edge->elem[0]);
      }
    MeshEdgeNEXT
  }

  mesh->histedge_ok = TRUE;

  MemLEAVE();
}
#elif	(DIM==3)
/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshHistSurfAlloc - Allokiere Speicher fuer die              * 
 *                               History-Var. der am Rand liegenden Flaechen *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *		s	  (i  ) - Anzahl der Runge-Kutta-Stufen		     *
 *		euler	  (i  ) - Implizit Euler?			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 07-06-06	- written by B.M.	   		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshHistSurfAlloc(
PMesh		mesh,
TCount		s,
TBool		euler)
{
  TCount	hists;
  TCount	count;
  TIndex	index;
  TBool		found;
  TIndex	i;

  MemENTER(MEM_MeshAlg);

  /*___ Verfahren und Stufenzahl merken (fuer ElemGetVarValue) ______________*/

  histEuler  = euler;
  histStages = s;

  /*___ Bestimme die Anzahl der History-Variablen des Netzes ________________*/

  hists = 0;

  MeshSurfEACH(mesh, surf)
    /* ___ Ist die Kante dieses Elementes am Rand? und liegt sie auf Rand z.B. 3? _________________*/
      
    if (surf->elem[1] == NULL)
    {
       hists += SurfHists(surf) * SurfGaussCount(surf->elem[0]);
    }
  MeshSurfNEXT
  MeshHistSurf(mesh) = hists;

  if (hists > 0)
  {
    /*___ Speichere die Anzahl der Runge-Kutta-Stufen _______________________*/

    mesh->alg.rkmStages = s;

    /*___ Gib Speicher der History-Variablen evtl. frei _____________________*/

    if (mesh->alg.q_surf)
    {
      /*___ Gibt es schon History-Variablen != 0.0? Dann warnen! ____________*/

      found = FALSE;
      for (i=1 ; !found && i<=mesh->alg.q_surf->n ; i++)
	found = VectorGetVal(mesh->alg.q_surf, i) != ZERO;

      if (found)
	Error(("Aenderung der History waehrend der Integration\n"
         "\t\t\t==> History-Daten aller auf dem Rand liegenden Kanten verloren!"));

      /*___ History-Variablen freigeben _____________________________________*/

      VectorFree(mesh->alg.q_surf);
      VectorFree(mesh->alg.qs_surf);
      for (i=0 ; i<MAX_STAGES ; i++)
	VectorFree(mesh->alg.qps_surf[i]);
      mesh->alg.qp_surf = NULL;
    }

    /*___ Allokiere Speicher fuer die Vektoren ______________________________*/

    mesh->alg.q_surf  = VectorNew(hists);	/* Loesung bei t_n	     */
    mesh->alg.qs_surf = VectorNew(hists);	/* Loesung bei t_{n+1}	     */

    for (i=0 ; i<MAX_STAGES ; i++)		/* Vorsichtshalber loeschen  */
      mesh->alg.qps_surf[i] = NULL;
    mesh->alg.qp_surf = NULL;

    if (euler)					/* Implizit Euler?	     */
      count = 2;				/* ==> 2 Felder		     */
    else
    {						/* Sonst: Runge-Kutta	     */
      count = s + 3;				/* ==> 4 + (s-1) Felder      */

      for (i=0 ; i<=s ; i++)			/* Stufenableitungen	     */
	mesh->alg.qps_surf[i] = VectorNew(hists);

      mesh->alg.qp_surf = mesh->alg.qps_surf[0];/* Stufe 0 ist q'(t_n)	     */
    }

    /*___ Setze die Zeiger von den Kanten in die Vektoren ________________*/

    index = 1;
    MeshSurfEACH(mesh, surf)
    
    /* ___ Liegt diese Kante am Rand? und liegt sie auf Rand z.B. 3?_________*/
      if (surf->elem[1] == NULL)
      {
         Allocate(surf->hist, PValue, count);	/* Zeiger-Feld allokieren    */

         if (euler)				/* Implizit Euler?	     */
         {
	   surf->hist[0] = VectorGetPtr(mesh->alg.q_surf , index);
	   surf->hist[1] = VectorGetPtr(mesh->alg.qs_surf, index);
         }
         else					/* Sonst: Runge-Kutta	     */
         {
	   surf->hist[    0] = VectorGetPtr(mesh->alg.q_surf     , index);

	   for (i=0 ; i<=s ; i++)
	     surf->hist[i+1] = VectorGetPtr(mesh->alg.qps_surf[i], index);

	   surf->hist[  s+2] = VectorGetPtr(mesh->alg.qs_surf    , index);
         }

         index += SurfHists(surf) * SurfGaussCount(surf->elem[0]);
      }
    MeshSurfNEXT
  }

  mesh->histsurf_ok = TRUE;

  MemLEAVE();
}
#endif
#endif


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshHistAlloc - Allokiere Speicher fuer die History-Var. 	*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *		s	  (i  ) - Anzahl der Runge-Kutta-Stufen		     *
 *		euler	  (i  ) - Implizit Euler?			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 07-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshHistAlloc(
PMesh		mesh,
TCount		s,
TBool		euler)
{
  TCount	hists;
  TCount	count;
  TIndex	index;
  TBool		found;
  TIndex	i;

  MemENTER(MEM_MeshAlg);

  /*___ Verfahren und Stufenzahl merken (fuer ElemGetVarValue) ______________*/

  histEuler  = euler;
  histStages = s;

  /*___ Bestimme die Anzahl der History-Variablen des Netzes ________________*/

  hists = 0;
  MeshElemEACH(mesh, elem)
    hists += ElemHists(elem) * ElemGaussCount(elem,0);
  MeshElemNEXT
  MeshHist(mesh) = hists;

  if (hists > 0)
  {
    /*___ Speichere die Anzahl der Runge-Kutta-Stufen _______________________*/

    mesh->alg.rkmStages = s;

    /*___ Gib Speicher der History-Variablen evtl. frei _____________________*/

    if (mesh->alg.q)
    {
      /*___ Gibt es schon History-Variablen != 0.0? Dann warnen! ____________*/

      found = FALSE;
      for (i=1 ; !found && i<=mesh->alg.q->n ; i++)
	found = VectorGetVal(mesh->alg.q, i) != ZERO;

      if (found)
	Error(("Aenderung der History waehrend der Integration\n"
	       "\t\t\t==> History-Daten aller Elemente verloren!"));

      /*___ History-Variablen freigeben _____________________________________*/

      VectorFree(mesh->alg.q);
      VectorFree(mesh->alg.qs);
      for (i=0 ; i<MAX_STAGES ; i++)
	VectorFree(mesh->alg.qps[i]);
      mesh->alg.qp = NULL;
    }

    /*___ Allokiere Speicher fuer die Vektoren ______________________________*/

    mesh->alg.q  = VectorNew(hists);		/* Loesung bei t_n	     */
    mesh->alg.qs = VectorNew(hists);		/* Loesung bei t_{n+1}	     */

    for (i=0 ; i<MAX_STAGES ; i++)		/* Vorsichtshalber loeschen  */
      mesh->alg.qps[i] = NULL;
    mesh->alg.qp = NULL;

    if (euler)					/* Implizit Euler?	     */
      count = 2;				/* ==> 2 Felder		     */
    else
    {						/* Sonst: Runge-Kutta	     */
      count = s + 3;				/* ==> 4 + (s-1) Felder      */

      for (i=0 ; i<=s ; i++)			/* Stufenableitungen	     */
	mesh->alg.qps[i] = VectorNew(hists);

      mesh->alg.qp = mesh->alg.qps[0];		/* Stufe 0 ist q'(t_n)	     */
    }

    /*___ Setze die Zeiger von den Elementen in die Vektoren ________________*/

    index = 1;
    MeshElemEACH(mesh, elem)
      Allocate(elem->hist, PValue, count);	/* Zeiger-Feld allokieren    */

      if (euler)				/* Implizit Euler?	     */
      {
	elem->hist[0] = VectorGetPtr(mesh->alg.q , index);
	elem->hist[1] = VectorGetPtr(mesh->alg.qs, index);
      }
      else					/* Sonst: Runge-Kutta	     */
      {
	elem->hist[    0] = VectorGetPtr(mesh->alg.q	 , index);

	for (i=0 ; i<=s ; i++)
	  elem->hist[i+1] = VectorGetPtr(mesh->alg.qps[i], index);

	elem->hist[  s+2] = VectorGetPtr(mesh->alg.qs	 , index);
      }

      index += ElemHists(elem) * ElemGaussCount(elem,0);
    MeshElemNEXT
  }

  mesh->hist_ok = TRUE;

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshGetMaxCoord - ermittelt maximale x/y-Komponenten im Netz *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Zeiger auf das Netz			     *
 *		max	  (  o) - Maximale Komponenten (betragsmaessig!)     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 04-11-98	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshGetMaxCoord(
PMesh		mesh,
TCoord		max)
{
  TIndex	d;

  for (d=0 ; d<DIM ; d++)
  {
    if (FABS(mesh->geo.bbmax[d]) >= FABS(mesh->geo.bbmin[d]))
      max[d] = FABS(mesh->geo.bbmax[d]);
    else
      max[d] = FABS(mesh->geo.bbmin[d]);
  }
}

/*______________________________ End of File ________________________________*/
