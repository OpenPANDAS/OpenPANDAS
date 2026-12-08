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
 *	Module:		FEM
 *	Description:	Finite element core routines
 *
 *	File name:	$RCSfile: fem.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/fem.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: fem.c,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.11  1999/12/02 12:55:58  ellsiepe
 * Kommando "fpath" ueberarbeitet: bessere Ausgaben, Abfrage momentaner Status
 *
 * Revision 3.10  1999/11/04 12:05:48  markert
 * FemInit: Mode wird explizit auf MM_Default gesetzt
 *
 * Revision 3.9  1999/02/19 16:57:52  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.8  1999/02/04 10:32:28  ellsiepe
 * Neue Funktion PhysTangent fuer zeitdiskrete Tangente auf Elementebene
 *
 * Revision 3.7  1998/12/01 19:27:30  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.6  1998/09/13 13:14:10  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
 * Revision 3.5  1998/06/30 10:27:41  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.4  1998/05/11 19:52:31  ellsiepe
 * Korrekturen wegen gcc-Warnungen
 *
 * Revision 3.3  1998/03/20 10:14:32  ellsiepe
 * Eigenwert-Analyse der Element-Matrizen (neues Macro "eigen")
 *
 * Revision 3.2  1998/02/16 13:06:19  ellsiepe
 * Numerische Tangente wieder allgemein verfuegbar (Macros numtan/numeps)
 *
 * Revision 3.1  1997/10/06 16:16:03  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 16:33:33  ellsiepe
 * Verwendung von MemENTER/MemLEAVE mit MEM_Element um Aufrufe Physik-Funktionen
 *
 * Revision 3.0  1997/08/27 16:51:38  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/08/27  16:49:23  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.2  1997/08/14  08:00:10  ellsiepe
 * Neue Funktion FemRowRHS fuer Rosenbrock-Wanner-Verfahren (ROW)
 *
 * Revision 2.1  1997/06/23  17:15:34  ellsiepe
 * Ueberarbeitung der Float-Konstanten
 *
 * Revision 2.0  1997/04/09 11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.20  1997/04/04  15:00:05	ellsiepe
 * Funktion MeshDofsUpdate braucht den Vektor u (geom. nichtlinear!)
 *
 * Revision 1.19  1997/04/01  16:27:30	ellsiepe
 * Bug in Abfrage von IF_DofsUpdate ... verwende info->flags statt info!
 *
 * Revision 1.18  1997/04/01  16:13:56	ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.17  1997/02/19  17:46:53	ellsiepe
 * Default fuer "actconf" ist FALSE (d.h. geometrisch linear!)
 *
 * Revision 1.16  1997/01/30  08:55:23	ellsiepe
 * Variable "actconf_" global (wird in Boundary gebraucht)
 *
 * Revision 1.15  1997/01/20  14:12:09	ellsiepe
 * Verwendung von elem->phys->residual	statt PhysResidual
 * Verwendung von elem->phys->tangentU	statt PhysTangentU
 * Verwendung von elem->phys->tangentUP statt PhysTangentUP
 *
 * Revision 1.14  1996/11/26  20:52:10	ellsiepe
 * Verwendung der globalen printf-Formate
 * Speichern von Kraftpfad, Freiheitsgraden und History-Var. (FemSave/Load)
 *
 * Revision 1.13  1996/11/06  18:38:53	ellsiepe
 * Anpassung an Aenderungen im Modul Mesh
 * Konsequente Verwendung der Macros aus dem Modul Mesh
 * Verwendung von Macros fuer Mathe-Funktionen (z.B. FABS statt fabs)
 *
 * Revision 1.12  1996/08/29  17:53:30	ellsiepe
 * Falscher Kommentar ...
 *
 * Revision 1.11  1996/08/29  17:52:07	ellsiepe
 * Kommentare verbessert (fuer c2man)
 *
 * Revision 1.10  1996/07/31  18:01:53	ellsiepe
 * Standard-Lastpfade mit FemForceScale und Macro "fpath"
 *
 * Revision 1.9  1996/07/30  21:14:14  ellsiepe
 * Kommentare / TABs
 * Ersatz von "flags" durch "info"
 * Anpassung an geaenderte Matrix-Routinen: New/Learn/Alloc in FemLearn
 *
 * Revision 1.8  1996/04/26  18:29:56  ellsiepe
 * Einbauen der Randbedingungen in globale Matrizen bei nichtlinearer Dynamik
 *
 * Revision 1.7  1996/04/22  08:52:58  ellsiepe
 * Neue Funktion FemBandwidth zur Berechnung der Halbbandbreiten von J
 *
 * Revision 1.6  1996/04/17  10:42:10  ellsiepe
 * Update auf aktuelle Konfiguration in FemResidual; Parameter "actconf"
 * Neue Funktionen FemInit, FemSave und FemLoad
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  19:08:27  ellsiepe
 * "Taufe"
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
static	const char	id[] = "@(#) $Id: fem.c,v 4.0 1999/12/22 11:37:04 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "fem.h"				/* prototyping		     */
#include "files.h"
#include "macro.h"
#include "phys.h"
#include "text.h"

#include "lapack.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#ifdef	AIX

#define DGEEV	dgeev

#else

#define DGEEV	dgeev_

#endif

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread TBool   actconf_ = FALSE;	/* Geometrisch nichtlinear?	     */

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

#define		FPATHCOUNT	7	/* Anzahl    der Last-Pfade	     */
static	__thread TIndex	fpathselect   = 1;	/* Auswahl   des Last-Pfades	     */
static	__thread TValue	fpathparam[6];		/* Parameter der Last-Pfade	     */


#define		VARNAMES	6	/* Anzahl    der Variablen-Namen     */
static	__thread char   *varname [] = {"t0", "s0", "t1", "s1", "a", "b"};
static	__thread TIndex	varindex[] = {	0 ,   1 ,   2 ,   3 ,  4 ,  5 };

#define T0	fpathparam[0]		/* Symbolische Abkuerzungen	     */
#define S0	fpathparam[1]
#define T1	fpathparam[2]
#define S1	fpathparam[3]
#define A	fpathparam[4]
#define B	fpathparam[5]

static	__thread TCount	eigen_count = 0;	/* Anzahl Elemente Eigenwertausgabe  */
static	__thread PIndex	eigen_elem  = NULL;	/* Feld   Elemente Eigenwertausgabe  */

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
static	TBool	ReadSymbol(
char	       *arg)
{
  TBool		found;
  char		format[20];
  TValue	value;
  TIndex	index;
  TIndex	i;

  /*___ Paar "<symbol>=<value>" aus dem String lesen ________________________*/

  index = 0;
  found = FALSE;
  for (i=0 ; !found && i<VARNAMES ; i++)	/* alle Variablen probieren  */
  {
    sprintf(format, "%s=%s", varname[i], SF_V);
    if ((found = (sscanf(arg, format, &value) == 1)))
      index = i;
  }

  /*___ Symbol-Wert zuweisen ________________________________________________*/

  if (found)
    fpathparam[varindex[index]] = value;

  return found;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "fpath"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunFPath(
TIndex		self,
int		argc,
char	       *argv[])
{
  TBool		ok = FALSE;
  PMacro	macro;
  TIndex	i;

  if (MacroCheck(self, argc, argv, 1, 8))
  {
    /*___ Keine Parameter? Dann nur anzeigen (s.u.). ________________________*/

    if (argc == 1)
      ok = TRUE;
    else
    {
      /*___ 1. Parameter ist Auswahl des Kraftpfades ________________________*/

      ok = (sscanf(argv[1], SF_I, &i) == 1)
        && (i >= 0)
	&& (i <= FPATHCOUNT);

      if (ok)
        fpathselect = i;

      /*___ Danach kommen nur noch Zuweisungen "<symbol>=<value>" ___________*/

      for (i=2 ; ok && i<argc ; i++)	/* Alle Argumente lesen		     */
	ok = ReadSymbol(argv[i]);
    }

    /*___ War alles in Ordnung? _____________________________________________*/

    if (!ok)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, (TXT("Error reading parameters")));
    }
    else
    {
      switch (fpathselect)
      {
        case 0:
          MacroMessage((TXT("Force path 0 (user-defined) with:")));
          for (i=0 ; i<VARNAMES ; i++)
	    MacroMessage(("  %2s=%g", varname[i], fpathparam[varindex[i]]));
	break;

	case 1:
          MacroMessage((TXT("Force path 1: f(t) = " \
			    "\"jump at t=%g from %g to %g\""),
		      	    T0, S0, S1));
	break;

	case 2:
          MacroMessage((TXT("Force path 2: f(t) = %g + %g*(t-%g)^%g"),
		      	    S0, A, T0, B));
	break;

	case 3:
          MacroMessage((TXT("Force path 3: f(t) = %g + %g*exp(%g*(t-%g))"),
		      	    S0, A, B, T0));
	break;

	case 4:
          MacroMessage((TXT("Force path 4: f(t) = %g + %g*sin(%g*(t-%g))"),
		      	    S0, A, B, T0));
	break;

	case 5:
          MacroMessage((TXT("Force path 5: f(t) = " \
			    "\"C^0 (ramp) from (%g,%g) to (%g,%g)\""),
		      	    T0, S0, T1, S1));
	break;

	case 6:
          MacroMessage((TXT("Force path 6: f(t) = " \
			    "\"C^1-funct. from (%g,%g) to (%g,%g)\""),
		      	    T0, S0, T1, S1));
	break;

	case 7:
          MacroMessage((TXT("Force path 7: f(t) = " \
			    "\"C^2-funct. from (%g,%g) to (%g,%g)\""),
		      	    T0, S0, T1, S1));
	break;

	default:
          macro = MacroGetByNumber(self);
          MacroError(macro->keyword,
		     (TXT("Invalid force path %d!"), fpathselect));
	break;
      }
    }
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "eigen"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunEigen(
TIndex		self,
int		argc,
char	       *argv[])
{
  TBool		ok = FALSE;
  PMacro	macro;
  TIndex	i, j, cnt;
  char		line[80], *s;

  if (MacroCheck(self, argc, argv, 2, 100))
  {
    eigen_count = 0;
    Free(eigen_elem);

    ok = TRUE;
    if (strcasecmp(argv[1], "off") != 0)
    {
      AllocNew(eigen_elem, TIndex, argc-1);
      eigen_count = 0;
      for (i=1 ; ok && i<argc ; i++)
	if ((ok = (sscanf(argv[i], SF_I, &eigen_elem[eigen_count]) == 1)))
	  eigen_count++;

      if (!ok)
      {
	eigen_count = 0;
	Free(eigen_elem);

	macro = MacroGetByNumber(self);
	MacroError(macro->keyword, ("Fehler beim Lesen der Argumente"));
      }
      else
      {
	MacroMessage(("Eigenwert-Ausgabe (Log-Datei) "
		      "fuer folgende Elemente:"));
	s   = line;
	cnt = 0;
	for (i=0 ; ok && i<eigen_count ; i++)
	{
	  if ((ok = (j = sprintf(s, "  %4d", eigen_elem[i])) > 0))
	  {
	    s	+= j;
	    cnt += j;
	    if (cnt > 60)
	    {
	      MacroMessage(("%s", line));
	      s   = line;
	      cnt = 0;
	    }
	  }
	}

	if (cnt)
	  MacroMessage(("%s", line));
      }
    }
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Erzeuge die lokalisierten Element-Vektoren		     *
\*---------------------------------------------------------------------------*/
void	FemElemVectors(
PElem		elem,				/* Benutzte dieses Element   */
PVector		u,				/* globaler Vektor U	     */
PVector		up,				/* globaler Vektor UP	     */
PVector		upp,				/* globaler Vektor UPP	     */
PVector		u_e,				/* lokaler  Vektor U_e	     */
PVector		up_e,				/* lokaler  Vektor UP_e      */
PVector		upp_e)				/* lokaler  Vektor UPP_e      */
{
  TIndex	i;

  /*___ Erstelle die Element-Vektoren u_e und up_e __________________________*/

  i = 1;
  ElemDofEACH(elem, dof)

#ifdef	MANIPULATE_RESIDUAL		/* macht eigentlich keinen Sinn!     */

    switch (DofType(dof))
    {
      /*=====================================================================*\
       * 1. Fall: Verschiebungsvorgabe:    u -Inkrement uebernehmen	     *
      \*=====================================================================*/
      case DT_U:
	VectorSetVal(u_e , i, DofDelta(dof));
	VectorSetVal(up_e, i, VectorGetVal(up, DofNumber(dof)));
      break;

      /*=====================================================================*\
       * 2. Fall: Geschwindigkeitsvorgabe: up-Inkrement uebernehmen	     *
      \*=====================================================================*/
      case DT_UP:
	VectorSetVal(u_e , i, VectorGetVal(u , DofNumber(dof)));
	VectorSetVal(up_e, i, DofDelta(dof));
      break;

      /*=====================================================================*\
       * 3. Fall: Keine Vorgabe bzw. Kraft-Vorgabe: Globale Werte einsetzen  *
      \*=====================================================================*/
      default:
	VectorSetVal(u_e , i, VectorGetVal(u , DofNumber(dof)));
	VectorSetVal(up_e, i, VectorGetVal(up, DofNumber(dof)));
      break;
    }

#else	/* MANIPULATE_RESIDUAL */

#ifdef	DOFS_ELIMINIEREN

    if (DofNumber(dof) > 0)
    {
      VectorSetVal(u_e , i, VectorGetVal(u , DofNumber(dof)));
      VectorSetVal(up_e, i, VectorGetVal(up, DofNumber(dof)));
    }
    else
    {
      if (DofType(dof) == DT_U)
      {
	VectorSetVal(u_e , i, DofDelta(dof));
	VectorSetVal(up_e, i, ZERO);
      }
      else if (DofType(dof) == DT_UP)
      {
	VectorSetVal(u_e , i, ZERO);
	VectorSetVal(up_e, i, DofDelta(dof));
      }
    }

#else

    VectorSetVal(u_e , i, VectorGetVal(u , DofNumber(dof)));
    VectorSetVal(up_e, i, VectorGetVal(up, DofNumber(dof)));

#endif

#endif	/* MANIPULATE_RESIDUAL */

    i++;
  ElemDofNEXT
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemInit		- Initialisierung des Moduls		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 25-03-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		FemInit(void)
{
  T0 = 0.0;				/* Default-Werte fuer "fpath" setzen */
  S0 = 0.0;
  T1 = 1.0;
  S1 = 1.0;
  A  = 1.0;
  B  = 1.0;

  MacroSetMode(MM_Default);

  MacroDefBool("actconf",
	       TXT("Update current configuration during iteration"),
	       FALSE, &actconf_);

  MacroDefine("fpath", "",
	      "[<int> [<symbol>=<value> ...]]",
	      TXT("Display/set force path and parameters, s=f(t) with:\n" \
	      "\t\t   0: user-defined\n" \
	      "\t\t   1: jump at t=t0 from s0 to s1\n" \
	      "\t\t   2: f(t) = s0 + a*(t-t0)^b\n" \
	      "\t\t   3: f(t) = s0 + a*exp(b*(t-t0))\n" \
	      "\t\t   4: f(t) = s0 + a*sin(b*(t-t0))\n" \
	      "\t\t   5: C^0-funct. (ramp) from (t0,s0) to (t1,s1)\n" \
	      "\t\t   6: C^1-function      from (t0,s0) to (t1,s1)\n" \
	      "\t\t   7: C^2-function      from (t0,s0) to (t1,s1)\n" \
	      "\t\t   Paths 5-7: s=s0 for t<t0 and s=s1 for t>t1"),
	      RunFPath);

  MacroDefine("eigen", "",
	      "off | <elem1> [<elem2> ...]",
	      TXT("Output of eigenvalues of element matrices"),
	      RunEigen);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemDone		- Abschliessen des Moduls		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 20-03-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		FemDone(void)
{
  eigen_count = 0;
  Free(eigen_elem);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemSave		- Zustand in Datei sichern		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 25-03-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FemSave(
FILE	       *f,
TBool		binary)
{
  TBool		ok;

  /*___ Globale Variablen speichern _________________________________________*/

  ok = FileSaveIndex(f, &fpathselect, 1, binary)
    && FileSaveValue(f,  fpathparam,  6, binary);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemLoad		- Zustand aus Datei laden		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *		binary	  (i  ) - Eingabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 25-03-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FemLoad(
FILE	       *f,
TBool		binary)
{
  TBool		ok;

  /*___ Globale Variablen laden _____________________________________________*/

  ok = FileLoadIndex(f, &fpathselect, 1, binary)
    && FileLoadValue(f,  fpathparam,  6, binary);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemForceScale	- Skalierung aller Kraftvorgaben	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : t	  (i  ) - Zeitpunkt t				     *
 *		apply	  (i  ) - wirklich durchf"uhren?		     *
 *									     *
 * Return     : TValue		- Skalierungsfaktor			     *
 *									     *
 * Revisions  : 31-07-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TValue		FemForceScale(
TValue		t,
TBool		apply)
{
  TValue	s, x;

  switch (fpathselect)
  {
    case 1: /*--- Sprungfunktion bei t=t0 von s0 nach s1 --------------------*/
      s = (t < T0 ? S0 : S1);
    break;

    case 2: /*--- lineare/polynomiale Laststeigerung ------------------------*/
      s = S0 + A * POW(t-T0, B);
    break;

    case 3: /*--- Exponentialfunktion ---------------------------------------*/
      s = S0 + A*EXP(B*(t-T0));
    break;

    case 4: /*--- Sinusfunktion ---------------------------------------------*/
      s = S0 + A*SIN(B*(t-T0));
    break;

    case 5: /*--- Rampenfunktion von (t0,s0) nach (t1,s1) -------------------*/
      Return((FABS(T1-T0)>MACHEPS), ("t1=t0 ist nicht zulaessig"), ZERO);
      x = (t-T0) / (T1-T0);
      if (x < ZERO)
	s = S0;
      else if (x > ONE)
	s = S1;
      else
	s = S0 + (S1-S0) * x;
    break;

    case 6: /*--- C1-stetige Funktion von (t0,s0) nach (t1,s1) --------------*/
      Return((FABS(T1-T0)>MACHEPS), ("t1=t0 ist nicht zulaessig"), ZERO);
      x = (t-T0) / (T1-T0);
      if (x < ZERO)
	s = S0;
      else if (x > ONE)
	s = S1;
      else
	s = S0 + (S1-S0) * (-2.0*POW(x, 3.0)
			    +3.0*POW(x, 2.0));
    break;

    case 7: /*--- C2-stetige Funktion von (t0,s0) nach (t1,s1) --------------*/
      Return((FABS(T1-T0)>MACHEPS), ("t1=t0 ist nicht zulaessig"), ZERO);
      x = (t-T0) / (T1-T0);
      if (x < ZERO)
	s = S0;
      else if (x > ONE)
	s = S1;
      else
	s = S0 + (S1-S0) * (  6.0*POW(x, 5.0)
			    -15.0*POW(x, 4.0)
			    +10.0*POW(x, 3.0));
    break;

    default:/*--- Ungueltig -------------------------------------------------*/
      Warning(("FemForceScale: Ungueltiger Wert von fpath"));
      s = 0.0;
    break;
  }

  if (apply)
  {
    Message(("FemForceScale: t=%f, s=%f", t, s));
    OutputXY(X_COUNTS, Y_LOAD, ("%11.4G", s));

    DofEACH(dof)
      if (DofType(dof) == DT_F)
	DofDelta(dof) = s * DofAssign(dof);
    DofNEXT
  }

  return s;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemForceGetParam- Parameter des Last-Pfads holen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : fpath	  (  o) - Momentan gewaehlter Last-Pfad		     *
 *		param	  (  o) - Feld der Parameter			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 31-07-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		FemForceGetParams(
TIndex	       *fpath,
TValue		param[])
{
  *fpath = fpathselect;
  MemCopy(fpathparam, param, sizeof(fpathparam));
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemResidual	- Berechne Residuum F(t,u,up)		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		r	  (  o) - Vektor mit Residuum			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 01-05-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FemResidual(
PInfo		info,
TValue		t,
PVector		u,
PVector		up,
PVector        *r)
{
  TBool		ok   = TRUE;
  PVector	r_e  = NULL;
  PVector	u_e  = NULL;
  PVector	up_e = NULL;
  PVector	upp_e = NULL;
  TCount	d_e;
  TIndex	i;
  TValue	r_i;
  int		flagsave;
  clock_t   sTime, eTime;
  
  Message(("Berechne Residuum F(t,u,up) ... "));

  // HACK: wg. Hilbert-Hughes-Taylor
  PVector	upp = NULL;
  upp = VectorResize(upp, u->n);
  VectorZero(upp);

  /*__________ Zeit für das Zusammenbauen messen (Startzeit)________________*/
  
  sTime = clock();

  /*___ Update auf aktuelle Konfiguration ___________________________________*/

  if (actconf_ || (info->flags & IF_DofsUpdate))
    MeshDofsUpdate(mesh_, u);

  /*___ Hole Speicher _______________________________________________________*/

  *r = VectorResize(*r, MeshDofs(mesh_));
  VectorZero(*r);

  /*___ Gehe alle Elemente durch ____________________________________________*/

  flagsave = info->flags;
  info->flags &= ~IF_NoClear;

  ElemEACH(elem)

    /*___ Hole Speicher _____________________________________________________*/

    d_e  = ElemDofs(elem);
    r_e  = VectorResize(r_e , d_e);
    u_e  = VectorResize(u_e , d_e);
    up_e = VectorResize(up_e, d_e);
    upp_e = VectorResize(upp_e, d_e);
    
    /*___ Erstelle die Element-Vektoren _____________________________________*/

    FemElemVectors(elem, u, up, upp, u_e, up_e, upp_e);

    /*___ Berechne das Element-Residuum r_e _________________________________*/

    MemENTER(MEM_Element);
    ok = ok && PhysResidual(elem, info, t, u_e, up_e, upp_e, &r_e);
    MemLEAVE();

    /*___ Setze r_e in das Gesamtresiduum ein _______________________________*/

    if (ok)
    {
      i = 1;
      ElemDofEACH(elem, dof)			/* Schleife: alle DOFs	     */

	/*___ Verschiebungsvorgabe: Residuum ist (u_i - inkr. Vorg.) ________*/

	if	(DofType(dof) == DT_U)
	  r_i = VectorGetVal(u , DofNumber(dof)) - DofDelta(dof);

	/*___ Geschwindigk.vorgabe: Residuum ist (up_i - inkr. Vorg.) _______*/

	else if (DofType(dof) == DT_UP)
	  r_i = VectorGetVal(up, DofNumber(dof)) - DofDelta(dof);

	/*___ sonst: Residuum aus Element-Residuum uebernehmen ______________*/

	else
	  r_i = VectorGetVal(r_e, i);

	/*___ Wert dazu addieren ____________________________________________*/

	VectorAddVal(*r, DofNumber(dof), r_i);
	i++;
      ElemDofNEXT
    }
  ElemNEXT

  info->flags = flagsave;

  /*___ Beruecksichtige punktuelle Kraft-Vorgaben -f_i an allen DOFs ________*/

  DofEACH(dof)
    if (DofType(dof) == DT_F)
      VectorSubVal(*r, DofNumber(dof), DofDelta(dof));
  DofNEXT

 /*_____________ Zeit für das Zusammenbauen der messen (Endzeit)____________*/

  eTime =clock();
  Message(("Residual assembled (%gs)",(double)(eTime-sTime)/CLOCKS_PER_SEC));


  /*___ Gib Speicher wieder frei ____________________________________________*/

  VectorFree(r_e );
  VectorFree(u_e );
  VectorFree(up_e);
  VectorFree(upp_e);
  // HACK: wg. Hilbert-Hughes-Taylor
  VectorFree(upp);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemTangentU	- Berechne Tangente dF/du(t,u,up)	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		K	  (  o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 01-05-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FemTangentU(
PInfo		info,
TValue		t,
PVector		u,
PVector		up,
PMatrix        *K)
{
  TBool		ok   = TRUE;
  PMatrix	K_e  = NULL;
  PVector	u_e  = NULL;
  PVector	up_e = NULL;
  PVector	upp_e = NULL;

  TCount	d_e;
  TIndex	i, j;
  TValue	Kij;
  int		flagsave;

  Message(("Berechne Tangente dF/du ... "));

  Assert((K != NULL && *K != NULL && MatrixValid(*K)),
	 ("Matrix muss definiert sein"));

  // HACK: wg. Hilbert-Hughes-Taylor
  PVector	upp = NULL;
  upp = VectorResize(upp, u->n);
  VectorZero(upp);

  /*___ Loesche Matrix ______________________________________________________*/

  MatrixZero(*K);

  /*___ Gehe alle Elemente durch ____________________________________________*/

  flagsave = info->flags;
  info->flags &= ~IF_NoClear;

  ElemEACH(elem)

    /*___ Hole Speicher _____________________________________________________*/

    d_e  = ElemDofs(elem);
    K_e  = MatrixResize(K_e , MT_Dense, d_e, d_e, 0, 0);
    u_e  = VectorResize(u_e , d_e);
    up_e = VectorResize(up_e, d_e);
    upp_e = VectorResize(upp_e, d_e);

    /*___ Erstelle die Element-Vektoren _____________________________________*/

    FemElemVectors(elem, u, up, upp, u_e, up_e, upp_e);

    /*___ Berechne die "Elementsteifigkeitsmatrix" K_e ______________________*/

    MemENTER(MEM_Element);
    ok = ok && PhysTangentU(elem, info, t, u_e, up_e, upp_e, &K_e);
    MemLEAVE();

    /*___ Setze K_e in die globale "Steifigkeitsmatrix" ein _________________*/

    if (ok)
    {
      i = 1;
      ElemDofEACH(elem, d_i)			/* 1. Schleife: Alle DOFs    */

	/*___ Verschiebungsvorgabe: Zeile mit 1.0 auf der Diagonalen add. ___*/

	if	(DofType(d_i) == DT_U)
	  MatrixAddVal( *K, DofNumber(d_i), DofNumber(d_i), 1.0);

	/*___ Geschwindigk.vorgabe: Zeile weglassen; sonst: dazu addieren ___*/

	else if (DofType(d_i) != DT_UP)
	{
	  j = 1;
	  ElemDofEACH(elem, d_j)		/* 2. Schleife: Alle DOFs    */
	    Kij = MatrixGetVal(K_e, i,		 j);
	    if (Kij != ZERO)
	      MatrixAddVal(   *K, DofNumber(d_i), DofNumber(d_j), Kij);
	    j++;
	  ElemDofNEXT
	}
	i++;
      ElemDofNEXT
    }
  ElemNEXT

  info->flags = flagsave;

  /*___ Gib Speicher wieder frei ____________________________________________*/

  VectorFree(upp_e);
  VectorFree(up_e);
  VectorFree(u_e );
  MatrixFree(K_e );
  // HACK: wg. Hilbert-Hughes-Taylor
  VectorFree(upp);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemTangentUP	- Berechne Tangente dF/dup(t,u,up)	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		M	  (  o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 19-12-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FemTangentUP(
PInfo		info,
TValue		t,
PVector		u,
PVector		up,
PMatrix        *M)
{
  TBool		ok   = TRUE;
  PMatrix	M_e  = NULL;
  PVector	u_e  = NULL;
  PVector	up_e = NULL;
  PVector	upp_e = NULL;

  TCount	d_e;
  TIndex	i, j;
  TValue	Mij;
  int		flagsave;

  Message(("Berechne Tangente dF/dup ... "));

  Assert((M != NULL && *M != NULL && MatrixValid(*M)),
	 ("Matrix muss definiert sein"));

  // HACK: wg. Hilbert-Hughes-Taylor
  PVector	upp = NULL;
  upp = VectorResize(upp, u->n);
  VectorZero(upp);

  /*___ Loesche Matrix ______________________________________________________*/

  MatrixZero(*M);

  /*___ Gehe alle Elemente durch ____________________________________________*/

  flagsave = info->flags;
  info->flags &= ~IF_NoClear;

  ElemEACH(elem)

    /*___ Hole Speicher _____________________________________________________*/

    d_e  = ElemDofs(elem);
    M_e  = MatrixResize(M_e , MT_Dense, d_e, d_e, 0, 0);
    u_e  = VectorResize(u_e , d_e);
    up_e = VectorResize(up_e, d_e);
    upp_e = VectorResize(upp_e, d_e);
    
    /*___ Erstelle die Element-Vektoren _____________________________________*/

    FemElemVectors(elem, u, up, upp, u_e, up_e, upp_e);

    /*___ Berechne die "Elementmassenmatrix" M_e ____________________________*/

    MemENTER(MEM_Element);
    ok = ok && PhysTangentUP(elem, info, t, u_e, up_e, upp_e, &M_e);
    MemLEAVE();

    /*___ Setze M_e in die globale "Massenmatrix" ein _______________________*/

    if (ok)
    {
      i = 1;
      ElemDofEACH(elem, d_i)			/* 1. Schleife: Alle DOFs    */

	/*___ Geschwindigk.vorgabe: Zeile mit 1.0 auf der Diagonalen add. ___*/

	if	(DofType(d_i) == DT_UP)
	  MatrixAddVal( *M, DofNumber(d_i), DofNumber(d_i), 1.0);

	/*___ Verschiebungsvorgabe: Zeile weglassen; sonst: dazu addieren ___*/

	else if (DofType(d_i) != DT_U)
	{
	  j = 1;
	  ElemDofEACH(elem, d_j)		/* 2. Schleife: Alle DOFs    */
	    Mij = MatrixGetVal(M_e, i,		 j);
	    if (Mij != ZERO)
	      MatrixAddVal(   *M, DofNumber(d_i), DofNumber(d_j), Mij);
	    j++;
	  ElemDofNEXT
	}
	i++;
      ElemDofNEXT
    }
  ElemNEXT

  info->flags = flagsave;

  /*___ Gib Speicher wieder frei ____________________________________________*/
  
  VectorFree(upp_e);
  VectorFree(up_e);
  VectorFree(u_e );
  MatrixFree(M_e );
  // HACK: wg. Hilbert-Hughes-Taylor
  VectorFree(upp);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemTangent	- Berechne Tangente fuer Zeitintegration     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		factor	  (i  ) - Multiplikator vor dF/du bzw. dF/dup	     *
 *		select	  (i  ) - Auswahl der Tangente			     *
 *		J	  (  o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 15-01-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FemTangent(
PInfo		info,
TValue		t,
PVector		u,
PVector		up,
TValue		factor,
TIndex		select,
PMatrix        *J)
{
  TBool		ok   = TRUE;
  PMatrix	J_e  = NULL;
  PVector	u_e  = NULL;
  PVector	up_e = NULL;
  PVector	upp_e = NULL;

  TCount	d_e;
  TIndex	i, j;
  TValue	Jij;
  TValue	fac_tanu;
  TValue	fac_tanup;
  int		flagsave;
  TBool		do_eigen;
  clock_t sTime, eTime;

  if (select == 0)
    Message(("Berechne Tangente a*dF/du + dF/dup ... "));
  else
    Message(("Berechne Tangente dF/du + b*dF/dup ... "));

  Assert((J != NULL && *J != NULL && MatrixValid(*J)),
	 ("Matrix muss definiert sein"));

  // HACK: wg. Hilbert-Hughes-Taylor
  PVector	upp = NULL;
  upp = VectorResize(upp, u->n);
  VectorZero(upp);

  /*___ Zeit für das Zusammenbauen der Matrix messen (Startzeit)____________*/
  
  sTime = clock();
  
  /*___ Loesche Matrix ______________________________________________________*/

  MatrixZero(*J);

  /*___ Bestimme Faktoren vor K und M _______________________________________*/

  if (select == 0)
    fac_tanu = factor, fac_tanup = 1.0;
  else
    fac_tanu = 1.0   , fac_tanup = 1.0/factor;

  /*___ Gehe alle Elemente durch ____________________________________________*/

  flagsave = info->flags;
  info->flags &= ~IF_NoClear;

  ElemEACH(elem)

    /*___ Hole Speicher _____________________________________________________*/

    d_e  = ElemDofs(elem);
    J_e  = MatrixResize(J_e , MT_Dense, d_e, d_e, 0, 0);
    u_e  = VectorResize(u_e , d_e);
    up_e = VectorResize(up_e, d_e);
    upp_e = VectorResize(upp_e, d_e);

    /*___ Erstelle die Element-Vektoren _____________________________________*/

    FemElemVectors(elem, u, up, upp, u_e, up_e, upp_e);

    /*___ Berechne die zusammengesetzte Element-Tangente ____________________*/

    MemENTER(MEM_Element);
    ok = ok && PhysTangent(elem, info, t, u_e, up_e, upp_e, fac_tanu, fac_tanup, &J_e);
    MemLEAVE();

    /*___ Eigenwert-Analyse der Elementmatrix vor dem Assemblieren __________*/

    do_eigen = FALSE;
    if (eigen_count)
    {
      for (i=0 ; i<eigen_count ; i++)
	if (eigen_elem[i] == elem->number)
	{
	  do_eigen = TRUE;
	  break;
	}
    }

    if (do_eigen)
    {
      PMatrix	ev_A	 = NULL;	/* Variablen fuer Eigenwertanalyse   */
      PVector	ev_WR	 = NULL;
      PVector	ev_WI	 = NULL;
      PVector	ev_WORK  = NULL;
      int	ev_N;
      int	ev_LDA;
      int	ev_LDVL  = 1;
      int	ev_LDVR  = 1;
      int	ev_LWORK;
      int	ev_INFO;
      char	ev_JOBVL = 'n';
      char	ev_JOBVR = 'n';

      /* Uebergabegroessen */
      ev_N     =      d_e;
      ev_LDA   =      d_e;
      ev_LWORK = 40 * d_e;

      ev_A     = MatrixNew( MT_Dense, ev_N, ev_N);

      ev_WR    = VectorNew( ev_N     );
      ev_WI    = VectorNew( ev_N     );
      ev_WORK  = VectorNew( ev_LWORK );

      /* Elementsteifigkeitsmatrix kopieren */
      MatrixCopy(J_e, ev_A);

      /* Eigenwerte berechnen: BLAS-Routine
	dgeev( JOBVL, JOBRL, N, A, LDA, WR, WI,
	       VL, LDVL, VR, LDVR, WORK, LWORK, INFO)

	character*1	 JOBVL	 : 'Y' Linkseigenvektoren berechnen
	character*1	 JOBRL	 : 'Y' Rechtseigenvektoren berechnen
	integer		 N	 : Groesse der Matrix, N x N
	double precision A(LDA,N): Matrix
	integer		 LDA	 : Leading dimension >= max(1,N)
	double precision WR(N)	 : Realteile der Eigenwerte
	double precision WI(N)	 : Imaginaerteile der Eigenwerte
	double precision VL(.,.) : Linkseigenvektoren,
				   JOBVL == 'N' not referenced
	integer		 LDVL	 : Leading dimension >= 1
	double precision VR(.,.) : Rechtseigenvektoren,
				   JOBVR == 'N' not referenced
	integer		 LDVR	 : Leading dimension >= 1
	double precision WORK(LWORK): Work-Array,
				   WORK(1) liefert optimale Groesse
	integer		 LWORK	 : Groesse von Work >= max(1,3*N), bei
				   Berechnung der Eigenvektoren >= 4*N
	integer		 INFO	 : = 0 ok, < 0 Fehler beim Berechnen des
				   INFO.ten Eigenwertes
      */

      DGEEV( &ev_JOBVL, &ev_JOBVR, &ev_N,
	      ev_A->data.dns->base, &ev_LDA,
	      ev_WR->ve,    ev_WI->ve,
	      NULL,	   &ev_LDVL,
	      NULL,	   &ev_LDVR,
	      ev_WORK->ve, &ev_LWORK, &ev_INFO );

      /* Ausgabe */
      Message(("::::::::: Eigenwerte Element %4d :::::::::", elem->number));
      Message(("INFO: %d", ev_INFO));

      for(i=1; i<=ev_N; i++ )
	Message(("%2d: RE=%15.6E  IM=%15.6E",
		 i, VectorGetVal(ev_WR, i), VectorGetVal(ev_WI, i)));

      VectorFree(ev_WR);
      VectorFree(ev_WI);
      VectorFree(ev_WORK);

      MatrixFree(ev_A);
    }

    /*___ Setze lokale Tangente in globale "Steifigkeitsmatrix" ein _________*/

    if (ok)
    {
      i = 1;
      ElemDofEACH(elem, d_i)			/* 1. Schleife: Alle DOFs    */

#ifndef DOFS_ELIMINIEREN

	/*___ Verschiebungsvorgabe: Zeile mit 1.0 auf der Diag. von K add. __*/

	if	(DofType(d_i) == DT_U)
	  MatrixAddVal( *J, DofNumber(d_i), DofNumber(d_i), fac_tanu);

	/*___ Geschwindigk.vorgabe: Zeile mit 1.0 auf der Diag. von M add. __*/

	else if (DofType(d_i) == DT_UP)
	  MatrixAddVal( *J, DofNumber(d_i), DofNumber(d_i), fac_tanup);

	/*___ sonst: addieren der Zeile aus der Element-Tangente ____________*/

	else

#endif

	{
	  j = 1;
	  ElemDofEACH(elem, d_j)		/* 2. Schleife: Alle DOFs    */
	    Jij = MatrixGetVal(J_e, i,		 j);
#ifdef	DOFS_ELIMINIEREN
	    if (DofNumber(d_i) > 0 && DofNumber(d_j) > 0)
#endif
	    if (Jij != ZERO)
	      MatrixAddVal(   *J, DofNumber(d_i), DofNumber(d_j), Jij);
	    j++;
	  ElemDofNEXT
	}
	i++;
      ElemDofNEXT
    }
  ElemNEXT

 /*___ Zeit für das Zusammenbauen der Matrix messen (Endzeit)____________*/

  eTime =clock();
  Message(("Matrix assembled (%gs)",(double)(eTime-sTime)/CLOCKS_PER_SEC));

  info->flags = flagsave;

  /*___ Gib Speicher wieder frei ____________________________________________*/

  VectorFree(upp_e);
  VectorFree(up_e);
  VectorFree(u_e );
  MatrixFree(J_e );
  // HACK: wg. Hilbert-Hughes-Taylor
  VectorFree(upp);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemLearn	- Berechne Matrixstruktur der Tangente	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		type	  (i  ) - Matrix-Typ fuer neue Matrix		     *
 *		J	  (  o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 17-07-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FemLearn(
PInfo		info,
TValue		t,
PVector		u,
PVector		up,
TMatrixType	type,
PMatrix        *J)
{
  TBool		ok = TRUE;
  TIndex	i, j;

  Message(("Berechne Struktur der Tangentenmatrix ..."));

  /*___ Matrix evtl. neu anlegen ____________________________________________*/

  if (!MatrixValid(*J))
    *J = MatrixNew(type, MeshDofs(mesh_), MeshDofs(mesh_));

  /*___ Gehe alle Elemente durch ____________________________________________*/

  ElemEACH(elem)

    /*___ Setze lokale Tangente fiktiv in globale Tangente ein ______________*/

    if (ok)
    {
      i = 1;
      ElemDofEACH(elem, d_i)			/* 1. Schleife: Alle DOFs    */
	j = 1;
	ElemDofEACH(elem, d_j)			/* 2. Schleife: Alle DOFs    */

#ifdef	DOFS_ELIMINIEREN
	  if (DofNumber(d_i) > 0 && DofNumber(d_j) > 0)
#endif
	    MatrixLearn(*J, DofNumber(d_i), DofNumber(d_j));

	  j++;
	ElemDofNEXT
	i++;
      ElemDofNEXT
    }
  ElemNEXT

  /*___ Hole Speicher fuer die gelernte Struktur ____________________________*/

  if (ok)
    MatrixAlloc(*J);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FemRowRHS	- Berechne rechte Seite M.up+f(t,u) fuer ROW *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		r	  (  o) - Vektor mit rechter Seite		     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 14-07-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FemRowRHS(
PInfo		info,
TValue		t,
PVector		u,
PVector		up,
PVector        *r)
{
  TBool		ok   = TRUE;
  PVector	r_e  = NULL;
  PVector	u_e  = NULL;
  PVector	up_e = NULL;
  PVector	upp_e = NULL;

  TCount	d_e;
  TIndex	i;
  TValue	r_i;

  Message(("Berechne rechte Seite M.up+f(t,u) fuer ROW ... "));

  // HACK: wg. Hilbert-Hughes-Taylor
  PVector	upp = NULL;
  upp = VectorResize(upp, u->n);
  VectorZero(upp);

  /*___ Update auf aktuelle Konfiguration ___________________________________*/

  if (actconf_ || (info->flags & IF_DofsUpdate))
    MeshDofsUpdate(mesh_, u);

  /*___ Hole Speicher _______________________________________________________*/

  *r = VectorResize(*r, MeshDofs(mesh_));
  VectorZero(*r);

  /*___ Gehe alle Elemente durch ____________________________________________*/

  ElemEACH(elem)

    /*___ Hole Speicher _____________________________________________________*/

    d_e  = ElemDofs(elem);
    r_e  = VectorResize(r_e , d_e);
    u_e  = VectorResize(u_e , d_e);
    up_e = VectorResize(up_e, d_e);
    upp_e = VectorResize(upp_e, d_e);

    /*___ Erstelle die Element-Vektoren _____________________________________*/

    FemElemVectors(elem, u, up, upp, u_e, up_e, upp_e);

    /*___ Berechne die r. Seite auf Element-Ebende: r_e _____________________*/

    MemENTER(MEM_Element);
    ok = ok && elem->phys->rowrhs(elem, info, t, u_e, up_e, upp_e, &r_e);
    MemLEAVE();

    /*___ Setze r_e in den globalen Vektor der r. Seite ein _________________*/

    if (ok)
    {
      i = 1;
      ElemDofEACH(elem, dof)			/* Schleife: alle DOFs	     */

	/*___ Verschiebungsvorgabe: Residuum ist (inkr. Vorg. - u_i) ________*/

	if	(DofType(dof) == DT_U)
	  r_i = DofDelta(dof) - VectorGetVal(u , DofNumber(dof));

	/*___ Geschwindigk.vorgabe: Residuum ist (inkr. Vorg. - up_i) _______*/

	else if (DofType(dof) == DT_UP)
	  r_i = DofDelta(dof) - VectorGetVal(up, DofNumber(dof));

	/*___ sonst: Residuum aus Element-Residuum uebernehmen ______________*/

	else
	  r_i = VectorGetVal(r_e, i);

	/*___ Wert dazu addieren ____________________________________________*/

	VectorAddVal(*r, DofNumber(dof), r_i);
	i++;
      ElemDofNEXT
    }
  ElemNEXT

  /*___ Beruecksichtige punktuelle Kraft-Vorgaben +f_i an allen DOFs ________*/

  DofEACH(dof)
    if (DofType(dof) == DT_F)
      VectorAddVal(*r, DofNumber(dof), DofDelta(dof));
  DofNEXT

  /*___ Gib Speicher wieder frei ____________________________________________*/

  VectorFree(r_e );
  VectorFree(u_e );
  VectorFree(up_e);
  VectorFree(upp_e);

  // HACK: wg. Hilbert-Hughes-Taylor
  VectorFree(upp);
  
  return(ok);
}

/*______________________________ End of File ________________________________*/
