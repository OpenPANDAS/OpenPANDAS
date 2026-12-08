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
 *	Module:		Transfer Operators
 *	Description:	Transfer of mesh data
 *
 *	File name:	$RCSfile: me_tra.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_tra.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_tra.c,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.17  1999/03/01 08:11:10  ammann
 * kleinere Fehler in CalcEta und CalcLocal behoben!
 *
 * Revision 3.16  1999/02/19 16:58:20  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.15  1999/02/16 20:59:10  ellsiepe
 * - Vereinheitlichung der Namensgebung bei externen Funktionen
 * - Ueberarbeitung einiger Funktionen
 *
 * Revision 3.14  1999/02/03 09:08:55  ammann
 * - Bug bei Plate8-Ansatzfunktionen behoben
 * - neue Methode, um eta zu berechnen (-> CalcEta, wegen Problemen bei
 *   der modifizierten Cramerschen Regel).
 *
 * Revision 3.13  1999/02/02 09:57:52  ammann
 * - Erweiterung der Elementsuchroutine TransElemFind (nur fuer 2D) auf
 *   Plate4 und Plate8.
 * - Neue Funktionen in mathutil zur Bestimmung der Nullstellen von
 *   (beliebigen) Polynomen.
 *
 * Revision 3.12  1999/01/25 13:13:18  ellsiepe
 * - Neue Datenstruktur fuer alle Daten der Ortsadaptivitaet: TMeshAdaptData
 * - Anforderungen an Anzahl Gauss-Punkte in TransCalcLS verschaerft
 *   (bei Viereckelementen war sonst der LS-Fit wegen lin. Abh. unbrauchbar)
 * - Neu: bi-quadratischer LS-Fit in 2-d mit 8 Basispolynomen moeglich
 *
 * Revision 3.11  1999/01/14 09:34:00  ammann
 * Normierung auf Bereich [0;1] bei Elementsuche wieder entfernt --> noch genauere Ueberlegungen noetig
 *
 * Revision 3.10  1998/12/07 13:04:48  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.9  1998/12/01 19:27:37  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.8  1998/09/23 11:42:39  ellsiepe
 * Abbruch in TransElemFind, falls Ctrl-C gedrueckt (DIES IST EIN BUG!)
 *
 * Revision 3.7  1998/09/13 14:20:03  ellsiepe
 * Modul QuadTree nur bei DIM=2 benutzen
 *
 * Revision 3.6  1998/09/07 13:18:07  ellsiepe
 * Updates wegen 3-d Kompatibilitaet
 *
 * Revision 3.5  1998/08/12 08:38:42  ellsiepe
 * Martin Ammann: Adaptivitaet mit Wiedervernetzung - ALPHA RELEASE -
 *
 * Revision 3.4  1998/03/24 08:42:20  ellsiepe
 * Funktion TransElemFind auch in 3D (fuer Vis3)
 *
 * Revision 3.3  1998/02/26 14:46:08  ellsiepe
 * "Innen"-Abfrage mit Toleranzen (TransGeomInvert)
 *
 * Revision 3.2  1998/02/25 10:58:28  ellsiepe
 * Unterstuetzung quadratische Elemente und infinite Elemente
 *
 * Revision 3.1  1997/10/06 16:16:11  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:14:15  ellsiepe
 * Fehlermeldung "statement not reached" (return und break) entfernt
 *
 * Revision 3.0  1997/08/27 16:51:45  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.12  1997/08/27  16:49:30	ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.11  1997/08/26  15:49:15	ellsiepe
 * Feldgroesse fuer value/deriv bei Auswertung Formfunktionen korrigiert
 *
 * Revision 2.10  1997/08/07  11:53:08	ellsiepe
 * Compiler-Warnungen von GCC (Linux) bereinigt
 *
 * Revision 2.9  1997/06/23 17:06:14  ellsiepe
 * Verwendung von ZERO statt 0.0
 *
 * Revision 2.8  1997/06/18 08:25:03  ellsiepe
 * Verwendung von MeshFirstXXX statt XXXFromIndex(1)
 *
 * Revision 2.7  1997/06/15  16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.6  1997/06/12 10:47:30  ellsiepe
 * Warning in TransElemFind auf 2 Zeilen verteilt
 *
 * Revision 2.5  1997/06/04  15:45:14  ellsiepe
 * Kantennumerierung im Modul Basis geaendert
 * ==> Anpassung in Funktion TransGeomInvert fuer Hinweis-Element
 *
 * Revision 2.4  1997/05/14  16:09:46  ellsiepe
 * Funktionen TransHists[Calc|Eval]LS zum Transfer von History-Variablen
 * Funktion ShapeEval gibt "ok" statt "nodes" zurueck
 *
 * Revision 2.3  1997/05/10  19:39:57  ellsiepe
 * Verwendung der Debug?-Makros (Debug-Level)
 * Korrekturen fuer LS-Fits durch einen Element-Patch
 *
 * Revision 2.2  1997/04/21  20:33:52  ellsiepe
 * Neue Funktionen TransCalcLS/TransEvalLS fuer Least Squares Fitting
 *
 * Revision 2.1  1997/04/15  09:26:55  ellsiepe
 * Korrekturen fuer 3D
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.1  1997/04/03  09:46:38  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: me_tra.c,v 4.0 1999/12/22 11:37:06 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "me_tra.h"				/* prototyping		     */
#include "basis.h"
#include "lapack.h"
#include "matrix.h"
#include "vector.h"
#if	(DIM==2)
#include "me_qua.h"
#endif
#include "mathutil.h"				/* fuer FindNextElem	     */
#include "text.h"


/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#if	(DIM==2)
#define MAX_VALUES	9*7
#endif

#if	(DIM==3)
#define MAX_VALUES	27*10
#endif

#ifdef	AIX
#define DGESV	dgesv
#define DGELS	dgels
#else
#define DGESV	dgesv_
#define DGELS	dgels_
#endif

#define USE_NORMALIZED

#define ORDINDX		0
#define REFCONF		TRUE
#define NULLTOL		1E-14
#define INOUTTOL	1E-6
#define GROBTOL		1E-4

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TCount	steps_max = 20;		/* Max. Schritte in TransGeomInv     */
static	__thread TValue	tolerance = 1E-6;	/* Max. Abstand  in TransGeomInv     */

/*===========================================================================*\
 *------------- Static Prototypes -------------------------------------------*
\*===========================================================================*/

STATIC( TBool,		FindPlate3,    (PElem		elem,
					TCoord		global,
					TCoord		local));

STATIC( TBool,		FindPlate4,    (PElem		elem,
					TCoord		global,
					TCoord		local));

STATIC( TBool,		FindPlate6,    (PElem		elem,
					TCoord		global,
					TCoord		local));

STATIC( TBool,		FindPlate8,    (PElem		elem,
					TCoord		global,
					TCoord		local));

STATIC( void,		GetCoeff,      (PElem		elem,
					TCoord		global,
					TValue	       *a,
					TValue	       *b));

STATIC( void,		WeightPoly,    (TIndex		grad,
					TValue	       *p));

STATIC( TBool,		CalcLocal,     (TIndex		grad,
					TIndex		elem_nodes,
					TIndex		number,
					TValue	       *sol,
					TValue	       *a,
					TValue	       *b,
					TCoord		local));

STATIC( TBool,		CalcEta,       (TValue	       *p1,
					TValue	       *p2,
					TValue	       *eta));

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : GetCoeff	- Koeffizienten fuer Invertierung	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - zu untersuchendes Element		     *
 *		global	  (i  ) - globale Koordinaten des geg. Punktes	     *
 *		a	  (  o) - Koeffizienten				     *
 *		b	  (  o) - Koeffizienten				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 04-11-98	- written by Martin Ammann		     *
 *		25-01-99	- MA: Erweiterung PLATE4 und PLATE8	     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	GetCoeff(
PElem		elem,
TCoord		global,
TValue	       *a,
TValue	       *b)
{
  /*
   *  Dreieck mit linearem Ansatz (PLATE3):
   * --------------------------------------
   *
   *	       a[0]*xi + a[1]*eta = a[2]
   *
   *	       b[0]*xi + b[1]*eta = b[2]
   *
   *	       [ a[0]  a[1] ]	[ xi  ]    [ a[2] ]
   *	       [	    ] * [     ] =  [	  ]
   *	       [ b[0]  b[1] ]	[ eta ]    [ b[2] ]
   *
   */

  if (elem->nodes == 3)			      /* Dreieck mit linearem Ansatz */
  {
    a[0] = elem->node[1]->ref[X] - elem->node[0]->ref[X];
    a[1] = elem->node[2]->ref[X] - elem->node[0]->ref[X];
    a[2] = global[X]		 - elem->node[0]->ref[X];

    b[0] = elem->node[1]->ref[Y] - elem->node[0]->ref[Y];
    b[1] = elem->node[2]->ref[Y] - elem->node[0]->ref[Y];
    b[2] = global[Y]		 - elem->node[0]->ref[Y];

    return;
  }

  /*
   *  Dreieck mit quadratischem Ansatz (PLATE6):
   * -------------------------------------------
   *
   *	       (		  a[1]) * eta^2 +
   *	       (	  a[2]*xi+a[4]) * eta	+
   *	       (a[0]*xi^2+a[3]*xi+a[5]) * 1	  = 0
   *
   *	       --> ka*eta^2 + kb*eta + kc = 0
   *
   *	       (		  b[1]) * eta^2 +
   *	       (	  b[2]*xi+b[4]) * eta	+
   *	       (b[0]*xi^2+b[3]*xi+b[5]) * 1	  = 0
   *
   *	       --> kd*eta^2 + ke*eta + kf = 0
   *
   *		a[1]=b[1]=0 --> kb*eta + kc = 0
   *				ke*eta + kf = 0
   *
   */

  else if (elem->nodes == 6)		 /* Dreieck mit quadratischem Ansatz */
  {
    a[0] =  2.0*elem->node[0]->ref[X] +
	    2.0*elem->node[1]->ref[X] -
	    4.0*elem->node[3]->ref[X];
    a[1] =  2.0*elem->node[0]->ref[X] +
	    2.0*elem->node[2]->ref[X] -
	    4.0*elem->node[5]->ref[X];
    a[2] =  4.0*elem->node[0]->ref[X] -
	    4.0*elem->node[3]->ref[X] +
	    4.0*elem->node[4]->ref[X] -
	    4.0*elem->node[5]->ref[X];
    a[3] = -3.0*elem->node[0]->ref[X] -
		elem->node[1]->ref[X] +
	    4.0*elem->node[3]->ref[X];
    a[4] = -3.0*elem->node[0]->ref[X] -
		elem->node[2]->ref[X] +
	    4.0*elem->node[5]->ref[X];
    a[5] =	elem->node[0]->ref[X] - global[X];

    b[0] =  2.0*elem->node[0]->ref[Y] +
	    2.0*elem->node[1]->ref[Y] -
	    4.0*elem->node[3]->ref[Y];
    b[1] =  2.0*elem->node[0]->ref[Y] +
	    2.0*elem->node[2]->ref[Y] -
	    4.0*elem->node[5]->ref[Y];
    b[2] =  4.0*elem->node[0]->ref[Y] -
	    4.0*elem->node[3]->ref[Y] +
	    4.0*elem->node[4]->ref[Y] -
	    4.0*elem->node[5]->ref[Y];
    b[3] = -3.0*elem->node[0]->ref[Y] -
		elem->node[1]->ref[Y] +
	    4.0*elem->node[3]->ref[Y];
    b[4] = -3.0*elem->node[0]->ref[Y] -
		elem->node[2]->ref[Y] +
	    4.0*elem->node[5]->ref[Y];
    b[5] =	elem->node[0]->ref[Y] - global[Y];

    return;
  }

  /*
   *  Quadrat mit linearem Ansatz (PLATE4):
   * --------------------------------------
   *
   *		(a[0] + a[1]*xi) *	eta  +
   *		(a[2] + a[3]*xi) *	1	= 0
   *
   *		-->  ka*eta + kb = 0
   *
   *		(b[0] + b[1]*xi) *	eta  +
   *		(b[2] + b[3]*xi) *	1	= 0
   *
   *		-->  kc*eta + kd = 0
   */

  else if (elem->nodes == 4)		      /* Quadrat mit linearem Ansatz */
  {
    a[0] = (elem->node[0]->ref[X] + elem->node[1]->ref[X] -
	    elem->node[2]->ref[X] - elem->node[3]->ref[X]) / 4.0;
    a[1] = (elem->node[0]->ref[X] - elem->node[1]->ref[X] +
	    elem->node[2]->ref[X] - elem->node[3]->ref[X]) / 4.0;
    a[2] = (elem->node[0]->ref[X] + elem->node[1]->ref[X] +
	    elem->node[2]->ref[X] + elem->node[3]->ref[X]) / 4.0 - global[X];
    a[3] = (elem->node[0]->ref[X] - elem->node[1]->ref[X] -
	    elem->node[2]->ref[X] + elem->node[3]->ref[X]) / 4.0;

    b[0] = (elem->node[0]->ref[Y] + elem->node[1]->ref[Y] -
	    elem->node[2]->ref[Y] - elem->node[3]->ref[Y]) / 4.0;
    b[1] = (elem->node[0]->ref[Y] - elem->node[1]->ref[Y] +
	    elem->node[2]->ref[Y] - elem->node[3]->ref[Y]) / 4.0;
    b[2] = (elem->node[0]->ref[Y] + elem->node[1]->ref[Y] +
	    elem->node[2]->ref[Y] + elem->node[3]->ref[Y]) / 4.0 - global[Y];
    b[3] = (elem->node[0]->ref[Y] - elem->node[1]->ref[Y] -
	    elem->node[2]->ref[Y] + elem->node[3]->ref[Y]) / 4.0;

    return;
  }

  /*
   *  Quadrat mit quadratischem Ansatz (PLATE8):
   * -------------------------------------------
   *
   *	       (	  a[0]*xi+a[1]) * eta^2 +
   *	       (a[2]*xi^2+a[3]*xi+a[4]) * eta	+
   *	       (a[5]*xi^2+a[6]*xi+a[7]) * 1	  = 0
   *
   *	       --> ka*eta^2 + kb*eta + kc = 0
   *
   *	       (	  b[0]*xi+b[1]) * eta^2 +
   *	       (b[2]*xi^2+b[3]*xi+b[4]) * eta	+
   *	       (b[5]*xi^2+b[6]*xi+b[7]) * 1	  = 0
   *
   *	       --> kd*eta^2 + ke*eta + kf = 0
   *
   */

  else if (elem->nodes == 8)		 /* Quadrat mit quadratischem Ansatz */
  {
    a[0] = (elem->node[0]->ref[X] - elem->node[1]->ref[X] -
	    elem->node[2]->ref[X] + elem->node[3]->ref[X]) / 4.0 +
	   (elem->node[5]->ref[X] - elem->node[7]->ref[X]) / 2.0;
    a[1] = (elem->node[0]->ref[X] + elem->node[1]->ref[X] +
	    elem->node[2]->ref[X] + elem->node[3]->ref[X]) / 4.0 -
	   (elem->node[5]->ref[X] + elem->node[7]->ref[X]) / 2.0;
    a[2] = (elem->node[0]->ref[X] + elem->node[1]->ref[X] -
	    elem->node[2]->ref[X] - elem->node[3]->ref[X]) / 4.0 +
	   (elem->node[6]->ref[X] - elem->node[4]->ref[X]) / 2.0;
    a[3] = (elem->node[0]->ref[X] - elem->node[1]->ref[X] +
	    elem->node[2]->ref[X] - elem->node[3]->ref[X]) / 4.0;
    a[4] = (elem->node[4]->ref[X] - elem->node[6]->ref[X]) / 2.0;
    a[5] = (elem->node[0]->ref[X] + elem->node[1]->ref[X] +
	    elem->node[2]->ref[X] + elem->node[3]->ref[X]) / 4.0 -
	   (elem->node[4]->ref[X] + elem->node[6]->ref[X]) / 2.0;
    a[6] = (elem->node[7]->ref[X] - elem->node[5]->ref[X]) / 2.0;
    a[7] =(-elem->node[0]->ref[X] - elem->node[1]->ref[X] -
	    elem->node[2]->ref[X] - elem->node[3]->ref[X]) / 4.0 +
	   (elem->node[4]->ref[X] + elem->node[5]->ref[X] +
	    elem->node[6]->ref[X] + elem->node[7]->ref[X]) / 2.0 - global[X];	    ;

    b[0] = (elem->node[0]->ref[Y] - elem->node[1]->ref[Y] -
	    elem->node[2]->ref[Y] + elem->node[3]->ref[Y]) / 4.0 +
	   (elem->node[5]->ref[Y] - elem->node[7]->ref[Y]) / 2.0;
    b[1] = (elem->node[0]->ref[Y] + elem->node[1]->ref[Y] +
	    elem->node[2]->ref[Y] + elem->node[3]->ref[Y]) / 4.0 -
	   (elem->node[5]->ref[Y] + elem->node[7]->ref[Y]) / 2.0;
    b[2] = (elem->node[0]->ref[Y] + elem->node[1]->ref[Y] -
	    elem->node[2]->ref[Y] - elem->node[3]->ref[Y]) / 4.0 +
	   (elem->node[6]->ref[Y] - elem->node[4]->ref[Y]) / 2.0;
    b[3] = (elem->node[0]->ref[Y] - elem->node[1]->ref[Y] +
	    elem->node[2]->ref[Y] - elem->node[3]->ref[Y]) / 4.0;
    b[4] = (elem->node[4]->ref[Y] - elem->node[6]->ref[Y]) / 2.0;
    b[5] = (elem->node[0]->ref[Y] + elem->node[1]->ref[Y] +
	    elem->node[2]->ref[Y] + elem->node[3]->ref[Y]) / 4.0 -
	   (elem->node[4]->ref[Y] + elem->node[6]->ref[Y]) / 2.0;
    b[6] = (elem->node[7]->ref[Y] - elem->node[5]->ref[Y]) / 2.0;
    b[7] =(-elem->node[0]->ref[Y] - elem->node[1]->ref[Y] -
	    elem->node[2]->ref[Y] - elem->node[3]->ref[Y]) / 4.0 +
	   (elem->node[4]->ref[Y] + elem->node[5]->ref[Y] +
	    elem->node[6]->ref[Y] + elem->node[7]->ref[Y]) / 2.0 - global[Y];	    ;
  }
  else
  {
    Warning((TXT("GetCoeff: Unknown element type !!")));
    return;
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : WeightPoly	- gewichtet alle Koeffizienten		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : grad	  (i  ) - Polynomgrad				     *
 *		p	  (i/o) - Koeffizienten des Polynoms		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 28-01-99	- written by Martin Ammann		     *
 *		16-02-99	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	WeightPoly(
TIndex		grad,
TValue	       *p)
{
  TBool		first = TRUE, ok = FALSE;
  TIndex	i;
  TValue	min_value = 0.0, factor = 1.0;

  /*___ minimalen Wert der Koeffizienten ermitteln __________________________*/

  for(i=0; i<grad+1; i++)
  {
    if (first && p[i] != 0.0)
    {
      min_value = FABS(p[i]);
      first	= FALSE;
    }
    else if (FABS(p[i]) < min_value && p[i] != 0.0)
      min_value = FABS(p[i]);
  }

  /*___ Faktor fuer Wichtung ermitteln ______________________________________*/

  if (min_value != 0.0)
  {
    while (!ok)
    {
      if      (min_value / factor > 10.0)
	factor	 *= 10.0;
      else if (min_value / factor < 1.0)
	factor	 /= 10.0;
      else
	ok = TRUE;
    }
  }

  /*___ Koeffizienten wichten _______________________________________________*/

  for(i=0; i<grad+1; i++)
  {
    p[i] /= factor;
  }

  return;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : CalcLocal	- berechnet, wenn moeglich, die lokalen Koord*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : grad	  (i  ) - Polynomgrad der urspr. Fkt		     *
 *		elem_nodes(i  ) - Elementtyp				     *
 *		number	  (i  ) - Anzahl gefundener Nullstellen		     *
 *		sol	  (i  ) - gefundenen Nullstellen		     *
 *		a	  (i  ) - Koeffizienten				     *
 *		b	  (i  ) - Koeffizienten				     *
 *		local	  (i/o) - lokale Koordinaten			     *
 *									     *
 * Return     : TBool		- konnte local berechnet werden ?	     *
 *									     *
 * Revisions  : 28-01-99	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	CalcLocal(
TIndex		grad,
TIndex		elem_nodes,
TIndex		number,
TValue	       *sol,
TValue	       *a,
TValue	       *b,
TCoord		local)
{
  TValue	ka, kb, kc, kd, ke, kf;   /* Erlaeuterung hierzu in GetCoeff */
  TIndex	i;
  TValue	xi, eta;
  TValue	p1[3], p2[3];

  for(i=0; i<number; i++)
  {
    xi = sol[i];

    if (elem_nodes == 6)					   /* Plate6 */
    {
      ka = a[1];
      kb = a[4] + a[2]*xi;
      kc = a[5] + a[3]*xi + a[0]*xi*xi;
      kd = b[1];
      ke = b[4] + b[2]*xi;
      kf = b[5] + b[3]*xi + b[0]*xi*xi;

      p1[0] = ka;     p1[1] = kb;     p1[2] = kc;
      p2[0] = kd;     p2[1] = ke;     p2[2] = kf;
    }
    else if (elem_nodes == 4)					   /* Plate4 */
    {
      ka = a[0] + a[1]*xi;
      kb = a[2] + a[3]*xi;
      kc = b[0] + b[1]*xi;
      kd = b[2] + b[3]*xi;

      p1[0] = 0.0;     p1[1] = ka;     p1[2] = kb;
      p2[0] = 0.0;     p2[1] = kc;     p2[2] = kd;
    }
    else if (elem_nodes == 8)					   /* Plate8 */
    {
      ka = a[1] + a[0]*xi;
      kb = a[4] + a[3]*xi + a[2]*xi*xi;
      kc = a[7] + a[6]*xi + a[5]*xi*xi;
      kd = b[1] + b[0]*xi;
      ke = b[4] + b[3]*xi + b[2]*xi*xi;
      kf = b[7] + b[6]*xi + b[5]*xi*xi;

      p1[0] = ka;     p1[1] = kb;     p1[2] = kc;
      p2[0] = kd;     p2[1] = ke;     p2[2] = kf;
    }
    else
    {
      Warning((TXT("CalcLocal: Internal Error!!")));
      return(FALSE);
    }
    
    if (elem_nodes == 6 && CalcEta(p1, p2, &eta)) 
    {
      if (-GROBTOL <= eta && eta <= (1.0+GROBTOL) &&
           FABS(xi+eta) <= (1.0+GROBTOL))       /* passendes eta gefunden  ? */
      {
        local[X] = xi;
        local[Y] = eta;
	return(TRUE);
      }
    }  
    else if ((elem_nodes == 4 || elem_nodes == 8) && 
    	      CalcEta(p1, p2, &eta)) 
    {
      if (-(1.0+GROBTOL) <= eta && eta <= (1.0+GROBTOL) &&
           FABS(xi+eta) <= (2.0+GROBTOL))       /* passendes eta gefunden  ? */
      {
        local[X] = xi;
        local[Y] = eta;
	return(TRUE);
      }    
    }    
#ifdef	EBUG      
    else
      Debug2((TXT("CalcLocal: No common solution found!!")));
#endif
  }  
  return(FALSE);      
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : CalcEta		- berechnet eta (falls moeglich)	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : p1	  (i  ) - Koeffizienten des ersten Polynoms	     *
 *		p2	  (i  ) - Koeffizienten des zweiten Polynoms	     *
 *		eta	  (  o) - Loesung der beiden Polynome		     *
 *									     *
 * Return     : TBool		- existiert gemeinsame Loesung?		     *
 *									     *
 * Revisions  : 02-02-99	- written by Martin Ammann		     *
 *		16-02-99	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	CalcEta(
TValue	       *p1,
TValue	       *p2,
TValue	       *eta)
{
  TValue	sol[2], p[3];
  TIndex	number, i;
  
  /*
   *	p1[0]*eta^2 + p1[1]*eta + p1[2]=0
   *	p2[0]*eta^2 + p2[1]*eta + p2[2]=0
   *
   *	--> (p1[0]-p2[0])*eta^2 + (p1[1]-p2[1])*eta + (p1[1]-p2[1])=0
   */
  
  p[0] = p1[0]-p2[0];
  p[1] = p1[1]-p2[1];
  p[2] = p1[2]-p2[2];
   
  number = SolveQuadPoly(p, sol);
  
  if (number==0)
    return (FALSE);
  else
  {
    for (i=0; i<number; i++)
    {
      if (FABS(p1[0]*sol[i]*sol[i]+p1[1]*sol[i]+p1[2]) < INOUTTOL)
      {
        *eta = sol[i];
        return(TRUE);
      }
    }
    return(FALSE);
  }  
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FindPlate3	- prueft, ob der Punkt (global) im Element   *
 *				  liegt					     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		global	  (i  ) - globale Koordinaten			     *
 *		local	  (  o) - lokale Koordinaten			     *
 *									     *
 * Return     : TBool		- liegt Punkt im  Element?		     *
 *									     *
 * Revisions  : 26-01-99	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	FindPlate3(
PElem		elem,
TCoord		global,
TCoord		local)
{
  TValue	a[3], b[3];
  TValue	detA, xi, eta;

  /*___ Koeffizienten ermitteln _____________________________________________*/

  GetCoeff(elem, global, a, b);

  /*___ Lokale Koordinaten xi/eta ermitteln -> LGS loesen ___________________*/

  detA = a[0]*b[1] - a[1]*b[0];
    if (FABS(detA) > NULLTOL)
    {
      xi  = (a[2]*b[1] - a[1]*b[2]) / detA;
      eta = (a[0]*b[2] - a[2]*b[0]) / detA;

      if (-INOUTTOL <= xi  && xi  <= (1.0+INOUTTOL) &&
	  -INOUTTOL <= eta && eta <= (1.0+INOUTTOL) &&
	  FABS(xi+eta) <= (1.0+GROBTOL))
      {
	local[X] = xi;
	local[Y] = eta;
	Debug2(("FindPlate3: Element Nr.%d gefunden!", elem->number));
	return (TRUE);
      }
      else
	return (FALSE);
    }
    else
    {
      Debug2(("FindPlate3: Determinante bei LGS ist Null!"));
      return (FALSE);
    }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FindPlate6	- prueft, ob der Punkt (global) im Element   *
 *				  liegt					     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		global	  (i  ) - globale Koordinaten			     *
 *		local	  (  o) - lokale Koordinaten			     *
 *									     *
 * Return     : TBool		- liegt Punkt im  Element?		     *
 *									     *
 * Revisions  : 26-01-99	- written by Martin Ammann		     *
 *									     *
 * Remarks    : Invertierung der Ansatzfunktionen mit dem Verfahren aus dem  *
 *		Paper: "Mesh rezoning of 2D isoparametric elements by        *
 *		inversion" von R.H. Crawford, D.C. Anderson und W.N.         *
 *		Waggenspack, Int. j. numer. methods eng., 28, 1989, 523-531  *
\*---------------------------------------------------------------------------*/

static	TBool	FindPlate6(
PElem		elem,
TCoord		global,
TCoord		local)
{
  TValue	a[6], b[6];
  TValue	detA, xi, eta;
  TIndex	grad, number;
  TValue	p[5];
  TValue	sol[4], interval[2];

  /*___ Koeffizienten ermitteln _____________________________________________*/

  GetCoeff(elem, global, a, b);

  /*___ Lokale Koordinaten xi/eta ermitteln _________________________________*/

  /*___ wird der quadratische Ansatz wirklich benoetigt?? ... _______________*/

  if (FABS(a[0]) < NULLTOL && FABS(b[0]) < NULLTOL &&
      FABS(a[1]) < NULLTOL && FABS(b[1]) < NULLTOL &&
      FABS(a[2]) < NULLTOL && FABS(b[2]) < NULLTOL)
  {
    /*
     *	wie Plate3:
     *
     *	a[3]*xi + a[4]*eta +a[5] = 0
     *	b[3]*xi + b[4]*eta +b[5] = 0
     *
     */

    detA = a[3]*b[4] - a[4]*b[3];
    if (FABS(detA) > NULLTOL)
    {
      xi  = (a[4]*b[5] - a[5]*b[4]) / detA;
      eta = (a[5]*b[3] - a[3]*b[5]) / detA;

      if (-INOUTTOL <= xi  && xi  <= (1.0+INOUTTOL) &&
	  -INOUTTOL <= eta && eta <= (1.0+INOUTTOL) &&
	  FABS(xi+eta) <= (1.0+GROBTOL))
      {
	local[X] = xi;
	local[Y] = eta;
	Debug2(("FindPlate6: Element Nr.%d gefunden!", elem->number));
	return (TRUE);
      }
      else
	return (FALSE);
    }
    else
    {
      Debug2(("FindPlate6: Determinante bei LGS ist Null!"));
      return (FALSE);
    }
  }

  /*___ ... quadratischer Ansatz wird benoetigt _____________________________*/

  if (FABS(a[1]) > NULLTOL || FABS(b[1]) > NULLTOL)
  {
    grad = 4;						/* Polynom 4. Grades */

    /*
     *	p[0]*xi^4 + p[1]*xi^3 + p[2]*xi^2 + p[3]*xi + p[4] = 0
     *
     */

    p[0] =    a[0]*a[0]*b[1]*b[1] - a[0]*a[2]*b[1]*b[2] +
	      a[1]*a[1]*b[0]*b[0] - a[1]*a[2]*b[0]*b[2] +
	      a[2]*a[2]*b[0]*b[1] + a[0]*a[1]*b[2]*b[2] -
	  2.0*a[0]*a[1]*b[0]*b[1];

    p[1] =    a[1]*a[3]*b[2]*b[2] - a[2]*a[3]*b[1]*b[2] -
	  2.0*a[0]*a[1]*b[1]*b[3] - a[1]*a[2]*b[0]*b[4] +
	  2.0*a[0]*a[1]*b[2]*b[4] - a[0]*a[4]*b[1]*b[2] -
	  2.0*a[1]*a[3]*b[0]*b[1] - a[0]*a[2]*b[1]*b[4] +
	  2.0*a[2]*a[4]*b[0]*b[1] + a[2]*a[2]*b[1]*b[3] +
	  2.0*a[0]*a[3]*b[1]*b[1] - a[1]*a[2]*b[2]*b[3] +
	  2.0*a[1]*a[1]*b[0]*b[3] - a[1]*a[4]*b[0]*b[2];

    p[2] =2.0*a[0]*a[5]*b[1]*b[1] - a[3]*a[4]*b[1]*b[2] +
	  2.0*a[2]*a[4]*b[1]*b[3] - a[0]*a[4]*b[1]*b[4] +
	      a[2]*a[2]*b[1]*b[5] - a[1]*a[2]*b[3]*b[4] -
	      a[1]*a[4]*b[2]*b[3] + a[1]*a[5]*b[2]*b[2] -
	  2.0*a[0]*a[1]*b[1]*b[5] + a[3]*a[3]*b[1]*b[1] +
	      a[0]*a[1]*b[4]*b[4] - a[2]*a[3]*b[1]*b[4] -
	  2.0*a[1]*a[3]*b[1]*b[3] + a[1]*a[1]*b[3]*b[3] +
	  2.0*a[1]*a[1]*b[0]*b[5] - a[2]*a[5]*b[1]*b[2] +
	  2.0*a[1]*a[3]*b[2]*b[4] + a[4]*a[4]*b[0]*b[1] -
	  2.0*a[1]*a[5]*b[0]*b[1] - a[1]*a[2]*b[2]*b[5] -
	      a[1]*a[4]*b[0]*b[4];

    p[3] =    a[1]*a[3]*b[4]*b[4] - a[1]*a[4]*b[2]*b[5] -
	  2.0*a[1]*a[3]*b[1]*b[5] - a[1]*a[4]*b[3]*b[4] +
	  2.0*a[2]*a[4]*b[1]*b[5] - a[2]*a[5]*b[1]*b[4] +
	  2.0*a[1]*a[5]*b[2]*b[4] - a[4]*a[5]*b[1]*b[2] +
	  2.0*a[3]*a[5]*b[1]*b[1] - a[1]*a[2]*b[4]*b[5] +
	  2.0*a[1]*a[1]*b[3]*b[5] + a[4]*a[4]*b[1]*b[3] -
	  2.0*a[1]*a[5]*b[1]*b[3] - a[3]*a[4]*b[1]*b[4];

    p[4] =    a[4]*a[4]*b[1]*b[5] + a[1]*a[5]*b[4]*b[4] +
	      a[5]*a[5]*b[1]*b[1] + a[1]*a[1]*b[5]*b[5] -
	      a[4]*a[5]*b[1]*b[4] - a[1]*a[4]*b[4]*b[5] -
	  2.0*a[1]*a[5]*b[1]*b[5];
  }
  else if (FABS(a[1]) < NULLTOL && FABS(b[1]) < NULLTOL)
  {
    grad = 3;						/* Polynom 3. Grades */

    /*
     *	p[0]*xi^3 + p[1]*xi^2 + p[2]*xi + p[3] = 0
     *
     */

    p[0] = a[2]*b[0] - a[0]*b[2];

    p[1] = a[4]*b[0] - a[0]*b[4] + a[2]*b[3] - a[3]*b[2];

    p[2] = a[4]*b[3] - a[3]*b[4] + a[2]*b[5] - a[5]*b[2];

    p[3] = a[4]*b[5] - a[5]*b[4];
  }
  else
  {
    Warning((TXT("FindPlate6: Internal error!!")));
    return (FALSE);
  }

  /*___ Koeffizienten des Polynoms auf Groessenordnung 1 wichten ____________*/

  /*
   *  (p[0]*x^(grad) + .... + p[grad]*x^0)*weight = 0*weight = 0
   *
   */

  WeightPoly(grad, p);

  /*___ alle Nullstellen im Intervall [0;1] ermitteln _______________________*/

  interval[0] = 0.0;
  interval[1] = 1.0;

  number = SolvePolyIter(grad, p, interval, sol);

  /*___ Auswerten der ermittelten Nullstellen
	--> existiert passendes Paar (xi/eta)  ?? ___________________________*/

  if (number == 0)
    return (FALSE);
  else if (CalcLocal(grad, elem->nodes, number, sol, a, b, local))
  {
    Debug2(("FindPlate6: Element Nr.%d gefunden!", elem->number));
    return(TRUE);
  }
  else
    return(FALSE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FindPlate4	- prueft, ob der Punkt (global) im Element   *
 *				  liegt					     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		global	  (i  ) - globale Koordinaten			     *
 *		local	  (  o) - lokale Koordinaten			     *
 *									     *
 * Return     : TBool		- liegt Punkt im  Element?		     *
 *									     *
 * Revisions  : 26-01-99	- written by Martin Ammann		     *
 *									     *
 * Remarks    : Invertierung der Ansatzfunktionen mit dem Verfahren aus dem  *
 *		Paper: "Mesh rezoning of 2D isoparametric elements by        *
 *		inversion" von R.H. Crawford, D.C. Anderson und W.N.         *
 *		Waggenspack, Int. j. numer. methods eng., 28, 1989, 523-531  *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	FindPlate4(
PElem		elem,
TCoord		global,
TCoord		local)
{
  TValue	a[4], b[4];
  TValue	p[3], sol[2], sol_calc[2];
  TIndex	number, number_calc, i;

  /*___ Koeffizienten ermitteln _____________________________________________*/

  GetCoeff(elem, global, a, b);

  /*___ Lokale Koordinaten xi/eta ermitteln _________________________________*/

  /*
   *	p[0]*xi^2 + p[1]*xi + p[2<] = 0
   *
   */

  p[0] = a[1]*b[3] - a[3]*b[1];

  p[1] = a[0]*b[3] - a[3]*b[0] + a[1]*b[2] - a[2]*b[1];

  p[2] = a[0]*b[2] - a[2]*b[0];

  /*___ Koeffizienten des Polynoms auf Groessenordnung 1 wichten ____________*/

  /*
   *  (p[0]*x^2 + p[1]*x + p[2])*weight = 0*weight = 0
   *
   */

  WeightPoly(2, p);

  number = SolveQuadPoly(p, sol);

  if (number==0)
    return (FALSE);

  /*___ liegen xi's zwischen [-1;1] ?________________________________________*/

  number_calc=0;
  for(i=0; i<number; i++)
  {
    if (-(1.0+INOUTTOL) <= sol[i] && sol[i] <= (1.0+INOUTTOL))
    {
      sol_calc[number_calc] = sol[i];
      number_calc++;
    }
  }

  /*___ Auswerten der ermittelten Nullstellen
	--> existiert passendes Paar (xi/eta)  ?? ___________________________*/
  if (number_calc == 0)
    return (FALSE);
  else if (CalcLocal(2, elem->nodes, number_calc, sol_calc, a, b, local))
  {
    Debug2(("FindPlate4: Element Nr.%d gefunden!", elem->number));
    return(TRUE);
  }
  else
    return(FALSE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FindPlate8	- prueft, ob der Punkt (global) im Element   *
 *				  liegt					     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		global	  (i  ) - globale Koordinaten			     *
 *		local	  (  o) - lokale Koordinaten			     *
 *									     *
 * Return     : TBool		- liegt Punkt im  Element?		     *
 *									     *
 * Revisions  : 26-01-99	- written by Martin Ammann		     *
 *									     *
 * Remarks    : Invertierung der Ansatzfunktionen mit dem Verfahren aus dem  *
 *		Paper: "Mesh rezoning of 2D isoparametric elements by        *
 *		inversion" von R.H. Crawford, D.C. Anderson und W.N.         *
 *		Waggenspack, Int. j. numer. methods eng., 28, 1989, 523-531  *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	FindPlate8(
PElem		elem,
TCoord		global,
TCoord		local)
{
  TValue	a[8], b[8], interval[2];
  TValue	p[8], sol[7], sol_calc[2];
  TIndex	number, number_calc, i;
  TIndex	grad;

  /*___ Koeffizienten ermitteln _____________________________________________*/

  GetCoeff(elem, global, a, b);

  /*___ Lokale Koordinaten xi/eta ermitteln _________________________________*/

  /*___ wird der quadratische Ansatz wirklich benoetigt?? ... _______________*/

  if (FABS(a[0]) < NULLTOL && FABS(b[0]) < NULLTOL &&
      FABS(a[1]) < NULLTOL && FABS(b[1]) < NULLTOL &&
      FABS(a[2]) < NULLTOL && FABS(b[2]) < NULLTOL &&
      FABS(a[5]) < NULLTOL && FABS(b[5]) < NULLTOL)
  {
    /*
     *	wie Plate4:
     *
     *	(a[4] + a[3]*xi) * eta	+ (a[7] + a[6]*xi) * 1 = 0
     *
     *	(b[4] + b[3]*xi) * eta	+ (b[7] + b[6]*xi) * 1 = 0
     *
     */

    p[0] = a[3]*b[6] - a[6]*b[3];

    p[1] = a[3]*b[7] - a[7]*b[3] + a[4]*b[6] - a[6]*b[4];

    p[2] = a[4]*b[7] - a[7]*b[4];

    /*___ Koeffizienten des Polynoms auf Groessenordnung 1 wichten __________*/

    /*
     *	(p[0]*x^2 + p[1]*x + p[2])*weight = 0*weight = 0
     *
     */

    WeightPoly(2, p);

    number = SolveQuadPoly(p, sol);

    if (number==0)
      return (FALSE);

    /*___ liegen xi's zwischen [-1;1] ?______________________________________*/

    number_calc=0;
    for(i=0; i<number; i++)
    {
      if (-(1.0+INOUTTOL) <= sol[i] && sol[i] <= (1.0+INOUTTOL))
      {
	sol_calc[number_calc] = sol[i];
	number_calc++;
      }
    }

    /*___ Auswerten der ermittelten Nullstellen
	  --> existiert passendes Paar (xi/eta)  ?? _________________________*/
    if (number_calc == 0)
      return (FALSE);
    else if (CalcLocal(2, elem->nodes, number_calc, sol_calc, a, b, local))
    {
      Debug2(("FindPlate8: Element Nr.%d gefunden!", elem->number));
      return(TRUE);
    }
    else
      return(FALSE);
  }

  /*___ ... quadratischer Ansatz wird benoetigt _____________________________*/

  if (FABS(a[0]) < NULLTOL && FABS(b[0]) < NULLTOL &&
      FABS(a[1]) < NULLTOL && FABS(b[1]) < NULLTOL)
  {
    grad = 4;						/* Polynom 4. Grades */

    /*
     *	p[0]*xi^4 + p[1]*xi^3 + p[2]*xi^2 + p[3]*xi + p[4] = 0
     *
     */

    p[0] = a[2]*b[5] - a[5]*b[2];

    p[1] = a[2]*b[6] - a[6]*b[2] + a[3]*b[5] - a[5]*b[3];

    p[2] = a[2]*b[7] - a[7]*b[2] + a[4]*b[5] - a[5]*b[4] +
	   a[3]*b[6] - a[6]*b[3];

    p[3] = a[3]*b[7] - a[7]*b[3] + a[4]*b[6] - a[6]*b[4];

    p[4] = a[4]*b[7] - a[7]*b[4];
  }
  else
  {
    grad = 7;						/* Polynom 7. Grades */

    /*
     *	p[0]*xi^7 + p[1]*xi^6 + p[2]*xi^5 + p[3]*xi^4 +
     *	p[4]*xi^3 + p[5]*xi^2 + p[6]*xi   + p[7]	= 0
     *
     */

    p[0] =    a[2]*a[2]*b[1]*b[5] + a[1]*a[5]*b[2]*b[2] -
	      a[1]*a[2]*b[2]*b[5] - a[2]*a[5]*b[1]*b[2];

    p[1] =    a[2]*a[2]*b[1]*b[6] + a[1]*a[6]*b[2]*b[2] -
	      a[2]*a[5]*b[1]*b[3] - a[2]*a[5]*b[0]*b[2] +
	      a[5]*a[5]*b[1]*b[1] - a[1]*a[2]*b[2]*b[6] -
	  2.0*a[1]*a[5]*b[1]*b[5] - a[3]*a[5]*b[1]*b[2] +
	  2.0*a[2]*a[3]*b[1]*b[5] - a[1]*a[3]*b[2]*b[5] +
	      a[2]*a[2]*b[0]*b[5] - a[2]*a[6]*b[1]*b[2] -
	      a[0]*a[2]*b[2]*b[5] + a[1]*a[1]*b[5]*b[5] +
	  2.0*a[1]*a[5]*b[2]*b[3] - a[1]*a[2]*b[3]*b[5] +
	      a[0]*a[5]*b[2]*b[2];

    p[2] =2.0*a[0]*a[5]*b[2]*b[3] - a[0]*a[2]*b[2]*b[6] -
	  2.0*a[1]*a[5]*b[1]*b[6] - a[0]*a[3]*b[2]*b[5] -
	  2.0*a[1]*a[6]*b[1]*b[5] - a[0]*a[2]*b[3]*b[5] -
	  2.0*a[0]*a[5]*b[1]*b[5] - a[2]*a[6]*b[1]*b[3] -
	  2.0*a[1]*a[5]*b[0]*b[5] - a[2]*a[7]*b[1]*b[2] -
	      a[3]*a[5]*b[1]*b[3] - a[1]*a[2]*b[2]*b[7] +
	  2.0*a[1]*a[6]*b[2]*b[3] - a[1]*a[3]*b[2]*b[6] -
	      a[1]*a[2]*b[3]*b[6] - a[1]*a[3]*b[3]*b[5] +
	  2.0*a[0]*a[1]*b[5]*b[5] - a[3]*a[6]*b[1]*b[2] -
	      a[2]*a[6]*b[0]*b[2] - a[2]*a[5]*b[0]*b[3] +
	  2.0*a[2]*a[3]*b[0]*b[5] - a[3]*a[5]*b[0]*b[2] -
	      a[2]*a[5]*b[1]*b[4] - a[1]*a[4]*b[2]*b[5] +
	  2.0*a[2]*a[4]*b[1]*b[5] - a[1]*a[2]*b[4]*b[5] +
	  2.0*a[1]*a[5]*b[2]*b[4] - a[4]*a[5]*b[1]*b[2] +
	  2.0*a[5]*a[5]*b[0]*b[1] + a[2]*a[2]*b[0]*b[6] +
	  2.0*a[5]*a[6]*b[1]*b[1] + a[2]*a[2]*b[1]*b[7] +
	      a[3]*a[3]*b[1]*b[5] + a[1]*a[7]*b[2]*b[2] +
	  2.0*a[1]*a[1]*b[5]*b[6] + a[1]*a[5]*b[3]*b[3] +
	  2.0*a[2]*a[3]*b[1]*b[6] + a[0]*a[6]*b[2]*b[2];

    p[3] =4.0*a[0]*a[1]*b[5]*b[6] - a[0]*a[2]*b[2]*b[7] -
	  2.0*a[1]*a[6]*b[1]*b[6] - a[0]*a[3]*b[2]*b[6] -
	  2.0*a[1]*a[7]*b[1]*b[5] - a[0]*a[4]*b[2]*b[5] -
	  2.0*a[1]*a[5]*b[1]*b[7] - a[0]*a[2]*b[3]*b[6] +
	  2.0*a[0]*a[5]*b[2]*b[4] - a[0]*a[3]*b[3]*b[5] +
	  2.0*a[0]*a[6]*b[2]*b[3] - a[0]*a[2]*b[4]*b[5] -
	  2.0*a[0]*a[5]*b[0]*b[5] - a[1]*a[2]*b[4]*b[6] -
	  2.0*a[0]*a[5]*b[1]*b[6] - a[1]*a[3]*b[4]*b[5] -
	  2.0*a[0]*a[6]*b[1]*b[5] + a[5]*a[5]*b[0]*b[0] +
	  2.0*a[1]*a[5]*b[3]*b[4] - a[2]*a[6]*b[1]*b[4] +
	  2.0*a[2]*a[3]*b[1]*b[7] - a[2]*a[7]*b[1]*b[3] -
	  2.0*a[1]*a[5]*b[0]*b[6] - a[3]*a[5]*b[1]*b[4] +
	  2.0*a[2]*a[4]*b[1]*b[6] - a[1]*a[3]*b[2]*b[7] +
	  2.0*a[3]*a[4]*b[1]*b[5] - a[1]*a[4]*b[2]*b[6] +
	  2.0*a[1]*a[6]*b[2]*b[4] - a[1]*a[2]*b[3]*b[7] +
	  2.0*a[1]*a[7]*b[2]*b[3] - a[1]*a[3]*b[3]*b[6] -
	      a[1]*a[4]*b[3]*b[5] - a[3]*a[6]*b[1]*b[3] -
	      a[3]*a[7]*b[1]*b[2] - a[2]*a[5]*b[0]*b[4] -
	      a[2]*a[6]*b[0]*b[3] - a[2]*a[7]*b[0]*b[2] +
	  2.0*a[2]*a[4]*b[0]*b[5] - a[3]*a[5]*b[0]*b[3] -
	      a[4]*a[5]*b[1]*b[3] - a[4]*a[6]*b[1]*b[2] -
	      a[3]*a[6]*b[0]*b[2] - a[4]*a[5]*b[0]*b[2] +
	  2.0*a[2]*a[3]*b[0]*b[6] + a[6]*a[6]*b[1]*b[1] +
	      a[0]*a[0]*b[5]*b[5] + a[1]*a[1]*b[6]*b[6] +
	      a[2]*a[2]*b[0]*b[7] + a[3]*a[3]*b[0]*b[5] +
	  2.0*a[5]*a[7]*b[1]*b[1] + a[3]*a[3]*b[1]*b[6] +
	  2.0*a[1]*a[1]*b[5]*b[7] + a[1]*a[6]*b[3]*b[3] +
	  4.0*a[5]*a[6]*b[0]*b[1] + a[0]*a[7]*b[2]*b[2] -
	  2.0*a[1]*a[6]*b[0]*b[5] + a[0]*a[5]*b[3]*b[3];

    p[4] =4.0*a[0]*a[1]*b[5]*b[7] - a[0]*a[3]*b[2]*b[7] -
	  2.0*a[1]*a[6]*b[0]*b[6] - a[0]*a[4]*b[2]*b[6] -
	  2.0*a[1]*a[7]*b[0]*b[5] - a[0]*a[2]*b[3]*b[7] -
	  2.0*a[1]*a[7]*b[1]*b[6] - a[0]*a[3]*b[3]*b[6] -
	  2.0*a[1]*a[5]*b[0]*b[7] - a[0]*a[4]*b[3]*b[5] -
	  2.0*a[1]*a[6]*b[1]*b[7] - a[0]*a[2]*b[4]*b[6] +
	  2.0*a[0]*a[6]*b[2]*b[4] - a[0]*a[3]*b[4]*b[5] +
	  2.0*a[0]*a[7]*b[2]*b[3] - a[1]*a[2]*b[4]*b[7] +
	  2.0*a[0]*a[5]*b[3]*b[4] - a[1]*a[3]*b[4]*b[6] -
	  2.0*a[0]*a[5]*b[0]*b[6] - a[3]*a[5]*b[0]*b[4] -
	  2.0*a[0]*a[6]*b[0]*b[5] - a[2]*a[7]*b[1]*b[4] -
	  2.0*a[0]*a[6]*b[1]*b[6] - a[1]*a[4]*b[2]*b[7] -
	  2.0*a[0]*a[7]*b[1]*b[5] - a[1]*a[3]*b[3]*b[7] +
	  2.0*a[1]*a[6]*b[3]*b[4] - a[1]*a[4]*b[3]*b[6] -
	  2.0*a[0]*a[5]*b[1]*b[7] - a[3]*a[6]*b[1]*b[4] +
	  2.0*a[2]*a[4]*b[1]*b[7] - a[3]*a[7]*b[1]*b[3] +
	  2.0*a[3]*a[4]*b[1]*b[6] - a[2]*a[6]*b[0]*b[4] +
	  2.0*a[1]*a[7]*b[2]*b[4] - a[2]*a[7]*b[0]*b[3] +
	  2.0*a[2]*a[4]*b[0]*b[6] - a[4]*a[6]*b[1]*b[3] +
	  2.0*a[3]*a[4]*b[0]*b[5] - a[4]*a[7]*b[1]*b[2] +
	  2.0*a[2]*a[3]*b[0]*b[7] - a[3]*a[7]*b[0]*b[2] +
	  2.0*a[6]*a[6]*b[0]*b[1] - a[4]*a[6]*b[0]*b[2] +
	  2.0*a[6]*a[7]*b[1]*b[1] - a[4]*a[5]*b[0]*b[3] -
	      a[1]*a[4]*b[4]*b[5] - a[4]*a[5]*b[1]*b[4] +
	      a[1]*a[5]*b[4]*b[4] + a[4]*a[4]*b[1]*b[5] +
	  2.0*a[5]*a[6]*b[0]*b[0] + a[3]*a[3]*b[0]*b[6] +
	  2.0*a[0]*a[0]*b[5]*b[6] + a[3]*a[3]*b[1]*b[7] +
	  2.0*a[1]*a[1]*b[6]*b[7] + a[1]*a[7]*b[3]*b[3] +
	  2.0*a[0]*a[1]*b[6]*b[6] + a[0]*a[6]*b[3]*b[3] +
	  4.0*a[5]*a[7]*b[0]*b[1] - a[3]*a[6]*b[0]*b[3];

    p[5] =4.0*a[0]*a[1]*b[6]*b[7] - a[0]*a[4]*b[2]*b[7] -
	  2.0*a[1]*a[7]*b[0]*b[6] - a[0]*a[3]*b[3]*b[7] -
	  2.0*a[1]*a[6]*b[0]*b[7] - a[0]*a[4]*b[3]*b[6] -
	  2.0*a[1]*a[7]*b[1]*b[7] - a[0]*a[2]*b[4]*b[7] +
	  2.0*a[0]*a[7]*b[2]*b[4] - a[0]*a[3]*b[4]*b[6] +
	  2.0*a[0]*a[6]*b[3]*b[4] - a[0]*a[4]*b[4]*b[5] -
	  2.0*a[0]*a[6]*b[0]*b[6] - a[1]*a[4]*b[3]*b[7] -
	  2.0*a[0]*a[7]*b[0]*b[5] - a[1]*a[3]*b[4]*b[7] -
	  2.0*a[0]*a[7]*b[1]*b[6] - a[1]*a[4]*b[4]*b[6] -
	  2.0*a[0]*a[5]*b[0]*b[7] - a[3]*a[7]*b[1]*b[4] +
	  2.0*a[1]*a[7]*b[3]*b[4] - a[4]*a[6]*b[1]*b[4] -
	  2.0*a[0]*a[6]*b[1]*b[7] - a[4]*a[7]*b[1]*b[3] +
	  2.0*a[3]*a[4]*b[1]*b[7] - a[2]*a[7]*b[0]*b[4] +
	  2.0*a[2]*a[4]*b[0]*b[7] - a[3]*a[7]*b[0]*b[3] +
	  2.0*a[3]*a[4]*b[0]*b[6] - a[3]*a[6]*b[0]*b[4] +
	  4.0*a[6]*a[7]*b[0]*b[1] - a[4]*a[6]*b[0]*b[3] -
	      a[4]*a[5]*b[0]*b[4] + a[7]*a[7]*b[1]*b[1] +
	      a[0]*a[0]*b[6]*b[6] + a[1]*a[1]*b[7]*b[7] +
	      a[3]*a[3]*b[0]*b[7] + a[4]*a[4]*b[0]*b[5] +
	      a[4]*a[4]*b[1]*b[6] + a[1]*a[6]*b[4]*b[4] +
	  2.0*a[0]*a[0]*b[5]*b[7] + a[0]*a[7]*b[3]*b[3] +
	  2.0*a[5]*a[7]*b[0]*b[0] + a[0]*a[5]*b[4]*b[4] -
	      a[4]*a[7]*b[0]*b[2] + a[6]*a[6]*b[0]*b[0];

    p[6] =2.0*a[0]*a[0]*b[6]*b[7] - a[4]*a[6]*b[0]*b[4] -
	  2.0*a[0]*a[7]*b[1]*b[7] - a[3]*a[7]*b[0]*b[4] -
	  2.0*a[0]*a[7]*b[0]*b[6] - a[4]*a[7]*b[1]*b[4] +
	  2.0*a[6]*a[7]*b[0]*b[0] + a[4]*a[4]*b[1]*b[7] -
	  2.0*a[1]*a[7]*b[0]*b[7] - a[0]*a[4]*b[3]*b[7] +
	  2.0*a[0]*a[1]*b[7]*b[7] - a[1]*a[4]*b[4]*b[7] +
	  2.0*a[7]*a[7]*b[0]*b[1] + a[4]*a[4]*b[0]*b[6] -
	      a[0]*a[3]*b[4]*b[7] + a[0]*a[6]*b[4]*b[4] -
	  2.0*a[0]*a[6]*b[0]*b[7] - a[0]*a[4]*b[4]*b[6] +
	  2.0*a[0]*a[7]*b[3]*b[4] - a[4]*a[7]*b[0]*b[3] +
	  2.0*a[3]*a[4]*b[0]*b[7] + a[1]*a[7]*b[4]*b[4];

    p[7] =    a[0]*a[0]*b[7]*b[7] - a[0]*a[4]*b[4]*b[7] +
	      a[4]*a[4]*b[0]*b[7] + a[7]*a[7]*b[0]*b[0] -
	      a[4]*a[7]*b[0]*b[4] + a[0]*a[7]*b[4]*b[4] -
	  2.0*a[0]*a[7]*b[0]*b[7];
  }

  /*___ Koeffizienten des Polynoms auf Groessenordnung 1 wichten ____________*/

  /*
   *  (p[0]*x^(grad) + .... + p[grad]*x^0)*weight = 0*weight = 0
   *
   */

  WeightPoly(grad, p);

  /*___ alle Nullstellen im Intervall [-1;1] ermitteln ______________________*/

  interval[0] = -1.0;
  interval[1] =  1.0;

  number = SolvePolyIter(grad, p, interval, sol);

  /*___ Auswerten der ermittelten Nullstellen
	--> existiert passendes Paar (xi/eta)  ?? ___________________________*/

  if (number == 0)
    return (FALSE);
  else if (CalcLocal(grad, elem->nodes, number, sol, a, b, local))
  {
    Debug2(("FindPlate8: Element Nr.%d gefunden!", elem->number));
    return(TRUE);
  }
  else
    return(FALSE);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransGeomInvert - Invertiere die Geometrie-Transformation    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		global	  (i  ) - Position global			     *
 *		local	  (  o) - Position lokal			     *
 *		hint	  (  o) - Element-Hinweis fuer Suche		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 11-12-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransGeomInvert(
PElem		elem,
TCoord		global,
TCoord		local,
PElem	       *hint)
{
  /*--- Variablen allgemein -------------------------------------------------*/
  FBasisEval	eval;			/* Auswertungsfunktion		     */
  TTrans	inv;			/* Inverse der Transformations-Matrix*/
  TCoord	coord[MAX_VALUES];	/* Koordinaten der Elementknoten     */
  TValue	value[MAX_VALUES];	/* Formfunktionen: Werte	     */
  TCoord	shape[MAX_VALUES];	/* Formfunktionen: lokale Ableitungen*/
  TCoord	deriv[MAX_VALUES];	/* Formfunktionen: glob.  Ableitungen*/
  TCount	nodes;			/* Knotenzahl			     */
  TCoord	u, x;			/* lokale/globale Position (Newton)  */
  TBool		converged;		/* Konvergenz erreicht?		     */
  TIndex	i, j, k;		/* Schleifenindizes		     */
  TValue	distance;		/* Residuumsnorm = Abstand	     */
  TCount	steps;			/* Anzahl Newton-Schritte	     */

  /*--- Variablen fuer den linearen Loeser DGESV ----------------------------*/
  integer	n    = DIM;		/* Dimension des Gleichungssystems   */
  integer	nrhs = 1;		/* Anzahl der rechten Seiten	     */
  doublereal	A[DIM][DIM];		/* Koeffizientenmatrix		     */
  integer	lda  = DIM;		/* fuehrende Dimension von A	     */
  integer	ipiv  [DIM];		/* Pivotisierung		     */
  doublereal	B[1  ][DIM];		/* rechte Seite / Loesung	     */
  integer	ldb  = DIM;		/* fuehrende Dimension von X	     */
  integer	info;			/* Ergebnis-Information		     */

#define r(i)	B[0][i]			/* Residuum	 = rechte Seite      */
#define J(i,j)	A[j][i]			/* Jacobi-Matrix = Koeff.matrix      */
#define d(i)	B[0][i]			/* Update	 = Loesung	     */

  /*___ Initialisierungen ___________________________________________________*/

  MemSet(inv, 0, sizeof(inv));		/* globale Abl. sind uninteressant   */

  eval = ShapeTrans(elem->shape)->eval; /* hole Auswertungsfunktion	     */

  k = 0;				/* hole alle Knoten-Koordinaten      */
  ElemNodeEACH(elem, node)
    coord[k][X] = NodeRefX(node);
    coord[k][Y] = NodeRefY(node);
#if	(DIM==3)
    coord[k][Z] = NodeRefZ(node);
#endif
    k++;
  ElemNodeNEXT

  for (i=0 ; i<DIM ; i++)
  {
    u[i] = ZERO;				/* Startwert in lokalen Koordinaten  */
    x[i] = global[i];			/* Position in globalen Koordinaten  */
  }

  /*___ Newton-Verfahren zur Bestimmung der lokalen Position u ______________*/

  nodes = eval(u, inv, value, shape, deriv);	/* Werte Formfunktionen aus  */

  for (i=0 ; i<DIM ; i++)		/* Berechne Residuumsvektor:	     */
  {					/* r = N_k x^k - x		     */
    r(i) = -x[i];
    for (k=0 ; k<nodes ; k++)
      r(i) += value[k] * coord[k][i];
  }

  steps     = 0;
  converged = FALSE;
  while (!converged && steps++ < steps_max)
  {
    for (i=0 ; i<DIM ; i++)		/* Berechne Jacobimaxtrix:	     */
      for (j=0 ; j<DIM ; j++)		/* J = (\sum dN_k/du^j * x^k_i)_i,j  */
      {
	J(i,j) = ZERO;
	for (k=0 ; k<nodes ; k++)
	  J(i,j) += shape[k][j] * coord[k][i];
      }

    DGESV(&n, &nrhs, A[0], &lda, ipiv,	/* Loese das Gleichungssystem	     */
		     B[0], &ldb, &info);

    if (info != 0)
      return FALSE;

    for (i=0 ; i<DIM ; i++)		/* Berechne neue Loesung: u=u-d      */
      u[i] -= d(i);

    eval(u, inv, value, shape, deriv);	/* Werte Formfunktionen aus	     */

    for (i=0 ; i<DIM ; i++)		/* Berechne Residuumsvektor:	     */
    {					/* r = N_k x^k - x		     */
      r(i) = -x[i];
      for (k=0 ; k<nodes ; k++)
	r(i) += value[k] * coord[k][i];
    }

    distance = ZERO;
    for (i=0 ; i<DIM ; i++)		/* Berechne Residuumsnorm: ||r||_2   */
      distance += r(i)*r(i);		/* (d.i. der Abstand in glob.Koord.) */
    distance = sqrt(distance);

    converged = (distance < tolerance);
  }

  Debug4(("Element: %4d, Newtonschritte: %2d", ElemNumber(elem), steps));

  /*___ Bestimmung eines Nachbarelements zum Weitersuchen (hint) ____________*/

  if (converged)			/* Konvergenz erreicht?		     */
  {

#if	(DIM==2)
    /*--- Variablen fuer die Suche der Nachbarkante (hint-Element) ----------*/
    TIndex	edgeHint;		/* Lokaler Index Nachbarkante	     */
    TEdgeLocal *ledge;			/* Lokale  Kanteninformation	     */
    PNode	node1, node2;		/* Knoten an der Nachbarkante	     */
    TCount	edges;			/* Anzahl Elementkanten		     */
    PEdge	edge;			/* Eine   Elementkante		     */
    TIndex	e;			/* Schleifenzaehler		     */
    TBool	found;			/* Kante gefunden?		     */

    switch (nodes)
    {
      case 3:
      case 6:
	if (FABS(u[X]	 ) < tolerance) u[X] = 0.0;
	if (FABS(u[Y]	 ) < tolerance) u[Y] = 0.0;
	if (FABS(u[X]-1.0) < tolerance) u[X] = 1.0;
	if (FABS(u[Y]-1.0) < tolerance) u[Y] = 1.0;

	if (u[X] >= 0.0 - tolerance)
	  if (u[Y] >= 0.0 - tolerance)
	    if (u[X] + u[Y] <= 1.0 + tolerance)
	      edgeHint = -1;		/* Punkt ist im Element!	     */
	    else
	      edgeHint = 0;		/* Punkt ist rechts oben	     */
	  else
	    edgeHint = 2;		/* Punkt ist rechts unten	     */
	else
	  if (u[Y] >= 0.0)
	    edgeHint = 1;		/* Punkt ist links oben		     */
	  else
	    if (u[X] < u[Y])
	      edgeHint = 1;		/* Punkt ist links oben		     */
	    else
	      edgeHint = 2;		/* Punkt ist rechts unten	     */
      break;

      case 5:
	if (FABS(u[X]+1.0) < tolerance) u[X] = -1.0;
	if (FABS(u[Y]+1.0) < tolerance) u[Y] = -1.0;
	if (FABS(u[X]-1.0) < tolerance) u[X] =	1.0;
	if (FABS(u[Y]-1.0) < tolerance) u[Y] =	1.0;

	if (u[X] >= -1.0 && u[X] <= 1.0
	 && u[Y] >= -1.0 && u[Y] <= 1.0)
	  edgeHint = -1;		/* Punkt ist im Element!	     */
	else
	{
	  if (u[X] - u[Y] < 0.0)
	    if (u[X] + u[Y] < 0.0)
	      edgeHint = 2;		/* Punkt ist links		     */
	    else
	      Fatal(("Dies kann nicht vorkommen"));
					/* Punkt ist oben (=unendlich ...)   */
	  else
	    if (u[X] + u[Y] < 0.0)
	      edgeHint = 0;		/* Punkt ist unten		     */
	    else
	      edgeHint = 1;		/* Punkt ist rechts		     */
	}
      break;

      case 4:
      case 8:
      case 9:
	if (FABS(u[X]+1.0) < tolerance) u[X] = -1.0;
	if (FABS(u[Y]+1.0) < tolerance) u[Y] = -1.0;
	if (FABS(u[X]-1.0) < tolerance) u[X] =	1.0;
	if (FABS(u[Y]-1.0) < tolerance) u[Y] =	1.0;

	if (u[X] >= -1.0 && u[X] <= 1.0
	 && u[Y] >= -1.0 && u[Y] <= 1.0)
	  edgeHint = -1;		/* Punkt ist im Element!	     */
	else
	{
	  if (u[X] - u[Y] < 0.0)
	    if (u[X] + u[Y] < 0.0)
	      edgeHint = 1;		/* Punkt ist links		     */
	    else
	      edgeHint = 0;		/* Punkt ist oben		     */
	  else
	    if (u[X] + u[Y] < 0.0)
	      edgeHint = 2;		/* Punkt ist unten		     */
	    else
	      edgeHint = 3;		/* Punkt ist rechts		     */
	}
      break;

      default:
	Fatal(("GeomInvert: Unbekannter Elementtyp"));
      break;
    }

    if (hint != NULL)			/* Hinweis erwuenscht?		     */
    {
      if (edgeHint == -1)
	*hint = elem;
      else
      {
	*hint = NULL;			/* Suche die Kante; hole Nachbar     */
	ledge = ShapeTrans(elem->shape)->edge->edge;
	node1 = ElemNode(elem, ledge[edgeHint].node[0]-1);
	node2 = ElemNode(elem, ledge[edgeHint].node[1]-1);
	edges = elem->edges;
	for (e=0, found=FALSE ; !found && e<edges ; e++)
	{
	  edge	=  elem->edge[e];
	  found = ((edge->node[0] == node1 && edge->node[1] == node2)
		|| (edge->node[0] == node2 && edge->node[1] == node1));
	  if (found)
	  {
	    if (edge->elem[0] == elem)
	      *hint = edge->elem[1];
	    else
	      *hint = edge->elem[0];
	  }
	}

	if (!found)
	  Warning(("GeomInvert: Nachbarkante nicht gefunden!"));
	else if (*hint == NULL)
	  Warning(("GeomInvert: Nachbarkante liegt am Rand!"));
      }
    }
#endif	/* DIM==2 */

#if	(DIM==3)
    if (hint != NULL)			/* Hinweis erwuenscht?		     */
    {
      /*___ Nachbarschafts-Suche in 3D fehlt! _______________________________*/

      Warning(("GeomInvert: Kein Hinweis-Element in 3D"));
     *hint = elem;
    }
#endif	/* DIM==3 */

    for (i=0 ; i<DIM ; i++)		/* Ergebnis: lokale Koordinaten      */
      local[i] = u[i];
  }
  else if (hint != NULL)
    *hint = NULL;

  return converged;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransElemFindOld- Suche Element, das den Punkt "global" enth.*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : hint	  (i  ) - Element-Hinweis			     *
 *		global	  (i  ) - Position global			     *
 *		local	  (  o) - Position lokal			     *
 *									     *
 * Return     : PElem		- Element oder NULL			     *
 *									     *
 * Revisions  : 12-12-96	- written by Peter Ellsiepen		     *
 *		12-03-98	- P.E.: Auch fuer 3D moeglich		     *
 *									     *
\*---------------------------------------------------------------------------*/
#if (DIM==2)
PElem		TransElemFindOld(
#elif (DIM==3)
PElem		TransElemFind(
#endif
PElem		hint,
TCoord		global,
TCoord		local)
{
  PElem		elem = NULL;
  TBool		ok   = TRUE;

  while (ok && hint != elem && hint != NULL)
  {
    elem = hint;
    ok	 = TransGeomInvert(elem, global, local, &hint);
  }

  if (hint != elem)
#if	(DIM==2)
    Warning(("ElemFind: Kein Element an Position"
	     "\n\t\t\t(%12.5e,%12.5e) gefunden",
	     global[X], global[Y]));
#else
    Warning(("ElemFind: Kein Element an Position"
	     "\n\t\t\t(%12.5e,%12.5e,%12.5e) gefunden",
	     global[X], global[Y], global[Z]));
#endif

  return hint;
}

#if	(DIM==2)		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransNearestEdge- ermittelt naechsten Kantenpunkt + lokale   *
 *				  Koordinaten fuer nicht gefundenen Punkt    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - (altes) Netz				     *
 *		point	  (i  ) - Punkt ausserhalb von mesh (globale Koord.) *
 *		edgePoint (  o) - ermittelter Kantenpunkt   (lokale  Koord.) *
 *		elem	  (  o) - ermitteltes Element			     *
 *									     *
 * Return     : TBool		- Element und lokale Koordinaten ermittelt?  *
 *									     *
 * Revisions  : 14-07-98	- written by Martin Ammann		     *
 *		16-02-99	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransNearestEdge(
PMesh		mesh,
TCoord		point,
TCoord		edgePoint,
PElem	       *elem)
{
  TBool		first, found;
  TValue	t, dist, min_dist, d;
  TValue	xP1, xP2, yP1, yP2, tk[2];
  TCoord	pg, a0, a1, a2, r, n, p[2];
  TCount	count;
  PEdge		edgeFound;
  TCoord	edgePointGlobal;

  first = TRUE;
  found = FALSE;
  min_dist  = 0.0;
  edgeFound = NULL;

  MeshEdgeEACH(mesh, edge)

    /*
     *
					  |
					  |
	 P1				  | Pg			P2
	 x--------------------------------x---------------------x
	t=0				  | rechter Winkel	t=1
					  |
					  |
					  |
					  | -> Gerade 1
					  |
					  x Point
			 ____	  _______
      --> Skalarprodukt (P1P2) * (PointPg) == 0, wobei Pg auf der Geraden
	  P1P2 liegen soll
     *
     */

    /*___ Ermittlung des Schnittpunktes Pg __________________________________*/

    xP1 = edge->node[0]->ref[X];
    yP1 = edge->node[0]->ref[Y];
    xP2 = edge->node[1]->ref[X];
    yP2 = edge->node[1]->ref[Y];

    if (FABS(xP2*xP2 - 2*xP1*xP2    + xP1*xP1 +
	     yP2*yP2 - 2*yP1*yP2    + yP1*yP1) > NULLTOL)
    {
      t   = -(xP1*xP2 - xP2*point[X] - xP1*xP1 + xP1*point[X] +
	      yP1*yP2 - yP2*point[Y] - yP1*yP1 + yP1*point[Y]) /
	     (xP2*xP2 - 2*xP1*xP2    + xP1*xP1 +
	      yP2*yP2 - 2*yP1*yP2    + yP1*yP1);

      if (-INOUTTOL < t && t < (1.0+INOUTTOL))	     /* t zwischen 0 und 1 ? */
      {
	pg[X] = xP1 + t*(xP2-xP1);
	pg[Y] = yP1 + t*(yP2-yP1);

	/*___ Koeffizienten der Parabel (Kante) ermitteln ___________________*/

	Curve2Coeff(edge->node[0]->ref, edge->node[1]->ref,
		    edge->node[2]->ref, a0, a1, a2);

	/*___ HNF der Geraden 1 (s.o.) ermitteln ____________________________*/

	r[X] = (pg[X] - point[X]);
	r[Y] = (pg[Y] - point[Y]);

	/*___ ist |r|=0, dann sind die Punkte gleich: Edgepoint gefunden ____*/

	if (SQRT(r[X]*r[X]+r[Y]*r[Y]) < NULLTOL)
	{
	  found     = TRUE;
	  edgeFound = edge;
	 *elem	    = edge->elem[0];

	  edgePointGlobal[X] = pg[X];
	  edgePointGlobal[Y] = pg[Y];

	  break;			  /* MeshEdgeEACH-Schleife verlassen */
	}

	LineHNF(point, r, n, &d);

	/*__ Gerade 1 mit Kante schneiden ___________________________________*/

	count = CutLineCurve2(n, d, a0, a1, a2, tk, p);

	if (count >= 1)
	{					/* tk zwischen 0 und 1 ?     */
	  if (-INOUTTOL < tk[0] && tk[0] < (1.0+INOUTTOL))
	  {
	    dist = SQRT((point[X]-p[0][X])*(point[X]-p[0][X]) +
			(point[Y]-p[0][Y])*(point[Y]-p[0][Y]));

	    if (first || dist < min_dist)
	    {
	      first	= FALSE;
	      edgeFound = edge;
	     *elem	= edge->elem[0];
	      min_dist	= dist;
	      edgePointGlobal[X] = p[0][X];
	      edgePointGlobal[Y] = p[0][Y];
	    }
	  }
	}

	if (count == 2)
	{					/* tk zwischen 0 und 1 ?     */
	  if (-INOUTTOL < tk[1] && tk[1] < (1.0+INOUTTOL))
	  {
	    dist = SQRT((point[X]-p[1][X])*(point[X]-p[1][X]) +
			(point[Y]-p[1][Y])*(point[Y]-p[1][Y]));

	    if (first || dist < min_dist)
	    {
	      first	= FALSE;
	      edgeFound = edge;
	     *elem	= edge->elem[0];
	      min_dist	= dist;
	      edgePointGlobal[X] = p[1][X];
	      edgePointGlobal[Y] = p[1][Y];
	    }
	  }
	}
      }
    }
  MeshEdgeNEXT

  /*
   * Jetzt sind Element und globale Koordinaten des Kantenpunkts bekannt.
   * Berechne die lokalen Koordinaten durch Invertierung der Formfunktionen!
   */

  if (TransGeomInvert(*elem, edgePointGlobal, edgePoint, NULL))
  {
    found = TRUE;
    Warning(("... und mit (%4f,%4f) gehts weiter",
		edgePointGlobal[0], edgePointGlobal[1]));
  }
  else
  {
    found = FALSE;
    Warning((TXT("TransNearestEdge: Internal error!!")));
  }

  return found;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransElemCheck	- Liegt der Punkt (global) im Element?	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		global	  (i  ) - globale Koordinaten			     *
 *		local	  (  o) - lokale Koordinaten			     *
 *									     *
 * Return     : TBool		- liegt Punkt im Element?		     *
 *									     *
 * Revisions  : 03-07-98	- written by Martin Ammann		     *
 *		26-01-99	- MA: Erweiterung PLATE4 und PLATE8	     *
 *		16-02-99	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransElemCheck(
PElem		elem,
TCoord		global,
TCoord		local)
{
  TBool		ok;

  switch (elem->nodes)
  {
    case 3:
      ok = FindPlate3(elem, global, local);
    break;

    case 6:
      ok = FindPlate6(elem, global, local);
    break;

    case 4:
      ok = FindPlate4(elem, global, local);
    break;

    case 8:
      ok = FindPlate8(elem, global, local);
    break;

    default:
      Warning((TXT("TransElemCheck: Unknwon element type!!")));
      ok = FALSE;
    break;
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransElemFind	- Element finden			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : global	  (i  ) - Position global			     *
 *		cut	  (i  ) - von cut-Modul aus aufgerufen?		     *
 *				  => Meldungen ausblenden		     *
 *		tree	  (i  ) - Quadtree des aktuellen Netzes		     *
 *		local	  (  o) - Position lokal			     *
 *									     *
 * Return     : PElem		- gefundenes Element			     *
 *									     *
 * Revisions  : 07-07-98	- written by Martin Ammann		     *
 *		29-01-99	- MA: Quadtree kann mit uebergeben werden!   *
 *									     *
\*---------------------------------------------------------------------------*/

PElem		TransElemFind(
TCoord		global,
TBool		cut,
PQuadTree	tree,
TCoord		local)
{
  PQuadNode	p;
  TValue	x, y, w, h, com_x, com_y;
  PElem		data, elem, hint;
  PElemList	head, walk;
  TBool		found;
  TBool		last, created_tree;

  /*___ Liste initialisieren ________________________________________________*/

  AllocNew(head, TElemList, 1);
  head->next = NULL;

  last = FALSE;
  elem = NULL;

  if (tree == NULL)				       /* Quadtree anlegen?? */
  {
    created_tree = TRUE;

    /*___ Bounding-Box des QUAD-TREE's ermitteln + Baum anlegen _____________*/

    x	 = (mesh_->geo.bbmin[X] + mesh_->geo.bbmax[X])/2;
    y	 = (mesh_->geo.bbmin[Y] + mesh_->geo.bbmax[Y])/2;
    w	 =  FABS(mesh_->geo.bbmax[X] - mesh_->geo.bbmin[X]);
    h	 =  FABS(mesh_->geo.bbmax[Y] - mesh_->geo.bbmin[Y]);

    tree = QuadTreeCreate(x, y, w, h);

    /*___ Baum erstellen + alle Elemente als nicht besucht markieren ________*/

    MeshElemEACH(mesh_, elem)
      if (elem->nodes == 3 || elem->nodes == 6)
      {				       /* Schwerpunkt des Dreiecks berechnen */
	com_x = (float)(elem->node[0]->ref[X] +
			elem->node[1]->ref[X] +
			elem->node[2]->ref[X]) /3;
	com_y = (float)(elem->node[0]->ref[Y] +
			elem->node[1]->ref[Y] +
			elem->node[2]->ref[Y]) /3;
      }
      else if (elem->nodes == 4 || elem->nodes == 8)
      {				       /* Schwerpunkt des Vierecks berechnen */
	com_x = (float)(elem->node[0]->ref[X] +
			elem->node[1]->ref[X] +
			elem->node[2]->ref[X] +
			elem->node[3]->ref[X]) /4;
	com_y = (float)(elem->node[0]->ref[Y] +
			elem->node[1]->ref[Y] +
			elem->node[2]->ref[Y] +
			elem->node[3]->ref[Y]) /4;
      }
      else
      {
	Warning((TXT("TransElemFind: Internal error!!")));
	return (NULL);
      }

      data  =  elem;

      p = QuadNodeCreate(data, com_x, com_y);

      if (!QuadTreeInsert(tree, p))
      {
	Warning((TXT("Point (%4f,%4f) already existent"), com_x, com_y));
	Free(p);
      }
      Mark(elem) &= ~OM_Used;
    MeshElemNEXT
  }
  else			    /* nur alle Elemente als nicht besucht markieren */
  {
    created_tree = FALSE;
    MeshElemEACH(mesh_, elem)
      Mark(elem) &= ~OM_Used;
    MeshElemNEXT
  }

  /*___ Suchalgorithmus _____________________________________________________*/

  p = QuadTreeSearch(tree, global[0], global[1]);
  found = FALSE;

  if (p->data != NULL)
  {
    elem = p->data;
    Mark(elem) |= OM_Used;
    found = TransElemCheck(elem, global, local);

#ifdef	EBUG
    if (found)
      Debug2(("TransElemFind: local (%.4f, %.4f)", local[X], local[Y]));
#endif

    if (!found)
      p = p->parent;
  }

  /*___ Im Baum weitersuchen, immer um einen Knoten zurueck _________________*/

  while (!found && !last)
  {
    if (p == tree->root)			   /* Baumwurzel erreicht ?? */
      last = TRUE;				/* ... ein letztesmal suchen */

    QuadElemListFree(head);

    /*___ Liste der moeglichen Elemente anlegen _____________________________*/

    head = QuadElemListCreate(head, p);

    /*___ Liste durchlaufen _________________________________________________*/

    walk = head;
    while (walk->data != NULL && !found)
    {
      elem = walk->data;
      if (!(Mark(elem) & OM_Used))	       /* Element noch nicht besucht */
      {
	found = TransElemCheck(elem, global, local);
	Mark(elem) |= OM_Used;

#ifdef	EBUG
	if (found)
	  Debug2(("TransElemFind: local (%.4f, %.4f)", local[X], local[Y]));
#endif
      }
      walk = walk->next;
    }
    p = p->parent;
  }

  /*__ Speicher wieder freigeben ____________________________________________*/

  QuadElemListFree(head);
  Free(head);

  if (created_tree)
  {
    QuadTreeFree(tree, tree->root);
    tree = NULL;
  }

  if (!found)
  {
    if (!cut)
      Warning((TXT("TransElemFind: No element found!!")));
    return (NULL);
  }

#ifdef NEVER

  /*___ Vergleich mit TransElemFind _________________________________________*/

  hint = MeshFirstElem(mesh_);
  elem = TransElemFindOld(hint, global, local);
  Debug2(("Peter : Element-Nr.%d", elem->number));
  Debug2(("Peter : local (%.4f, %.4f)", local[X], local[Y]));

#endif

  return (elem);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransferNode	- Transfer der Knoten-Daten an Knoten "node" *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : hint	  (i/o) - Element-Hinweis			     *
 *		node	  (i  ) - Knoten				     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 22-01-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransferNode(
PElem	       *hint,
PNode		node)
{
  PElem		elem;			/* Gefundenes Element		     */
  TCoord	global;			/* Globale Koordinaten		     */
  TCoord	local;			/* Lokale  Koordinaten im Element    */
  TCount	nodes;			/* Anzahl der Element-Knoten	     */
  TValue	det;			/* Determinante		     (dummy) */
  TValue	value[MAX_VALUES];	/* Formfunktionswerte		     */
  TCoord	deriv[MAX_VALUES];	/* Formfunktionsabl.	     (dummy) */
  TCount	dof_nodes;		/* Anzahl Formfkt. eines D.O.F.      */
  PValue	dof_value;		/* Feld   Formfkt. eines D.O.F.      */
  PDof		old_dof;		/* Freiheitsgrad im alten Netz	     */
  TValue	new_assign;		/* Neuer Knotenwert (Randwert)	     */
  TValue	new_u;			/* Neuer Knotenwert (aktuell)	     */
  TValue	new_up;			/* Neue  Knotenabl. (aktuell)	     */
  TIndex	d, j;			/* Schleifenindizes		     */

  /*___ Suche das Element, in dem der Knoten liegt __________________________*/

  for (j=0 ; j<DIM ; j++)
    global[j] = node->ref[j];

  elem = TransElemFindOld(*hint, global, local);

  /*___ Nicht gefunden? Dann ist was faul! __________________________________*/

  if (elem == NULL)
    return FALSE;
  else
  {
    /*___ Werte die Formfunktionen aus ______________________________________*/

    if (!ShapeEval(elem, REFCONF, local, global, &det, value, deriv))
      return FALSE;

    nodes = ElemShapeNodes(elem);

    /*___ Gehe alle Freiheitsgrade durch ____________________________________*/

    d = 0;
    NodeDofEACH(node, new_dof)

      /*___ Bestimme Anzahl Knoten und Feld der Formfunktionswerte __________*/

      dof_nodes = TrialNodes(elem->shape, d);
      dof_value = TrialValue(elem, value, d);

      /*___ Bestimme neue Knoten-Werte als \sum_j N_j u_j ___________________*/

      new_assign = ZERO;
      new_u	 = ZERO;
      new_up	 = ZERO;
      for (j=0 ; j<dof_nodes ; j++)
      {
	old_dof     = &ElemNode(elem,j)->dof[d];
	new_assign += dof_value[j] *   old_dof->assign;
	new_u	   += dof_value[j] *  *old_dof->u;
	new_up	   += dof_value[j] *  *old_dof->up;
      }

      new_dof->assign = new_assign;
     *new_dof->u      = new_u;
     *new_dof->up     = new_up;

      /*___ Naechster Freiheitsgrad ist dran ________________________________*/

      d++;
    NodeDofNEXT

    *hint = elem;

    return TRUE;
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransferNodes	- Transfer aller Knoten-Daten mesh1->mesh2   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh1	  (i  ) - Altes Netz				     *
 *		mesh2	  (i  ) - Neues Netz				     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 22-01-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransferNodes(
PMesh		mesh1,
PMesh		mesh2)
{
  TBool		ok;			/* Alles klar?			     */
  PMesh		mesh_save;		/* Zwischenspeicher globales Netz    */
  PElem		hint;			/* Hinweis-Element  im alten Netz    */
  TBool		done, found;		/* Alles fertig? / Knoten gefunden?  */
  PNode		node, node2;		/* Aktueller / Naechster Knoten      */

  /*___ Verwende mesh2 als aktuelles Netz ___________________________________*/

  mesh_save = mesh_;
  mesh_     = mesh2;

  hint	    = MeshFirstElem(mesh1);		/* Suche in Netz 1	     */

  /*___ Markiere alle Knoten als noch nicht behandelt _______________________*/

  NodeEACH(node)
    Mark(node) = FALSE;
  NodeNEXT

  /*___ Gehe alle Knoten des neuen Netzes durch _____________________________*/

  ok	= TRUE;
  done	= FALSE;
  node	= MeshFirstNode(mesh_);			/* Start bei Knoten 1	     */
  node2 = NULL;
  while (!done)
  {
    /*___ Interpoliere Knoten-Daten und markiere Knoten als fertig __________*/

    if (!TransferNode(&hint, node))
    {
      Error(("Transfer-Fehler an Knoten %d des neuen Netzes",
	     NodeNumber(node)));
      ok = FALSE;
    }
    Mark(node) = TRUE;

    /*___ Suche den naechsten Nachbarknoten ueber die Kanten ________________*/

    found = FALSE;
    NodeEdgeEACH(node, edge)
      if (node == edge->node[0])
	node2 = edge->node[1];
      else
	node2 = edge->node[0];

      if ((found = !Mark(node2)))
	break;
    NodeEdgeNEXT

    /*___ Nicht gefunden? Dann Suche den naechsten Knoten in der Liste ______*/

    if (!found)
    {
      node2 = Succ(node);
      while (!found && node2 != node)
      {
	if (!(found = !Mark(node2)))
	  node2 = Succ(node2);
      }
    }

    /*___ Nicht gefunden? Dann sind alle Knoten behandelt, sonst weiter _____*/

    if (found)
      node = node2;
    else
      done = TRUE;
  }

  /*___ Setze das urspruengliche Netz zurueck _______________________________*/

  mesh_ = mesh_save;

  return ok;
}

#endif	/* DIM==2 */		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransCalcLS	- Least Squares Fit fuer 'points' Punkte     *
 *				  und 'MatrixCols(B)' Funktioswerte	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : points	  (i  ) - Anzahl  der Punkte			     *
 *		point	  (i  ) - Feld	  der Punkte			     *
 *		B	  (i/o) - F-Werte und Least Squares Loesung	     *
 *		deg	  (i  ) - Grad	  des Polynomansatzes		     *
 *		min	  (  o) - Minimum der Punkt-Koordinaten		     *
 *		max	  (  o) - Maximum der Punkt-Koordinaten		     *
 *		ord	  (  o) - Anzahl  der Ansatz-Polynome		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 17-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransCalcLS(
TCount		points,
TCoord		point[],
PMatrix		B,
TIndex		deg,
TCoord		min,
TCoord		max,
TCount	       *ord)
{
  TIndex	i, d;			/* Schleifenzaehler		     */
  char		trans = 'N';		/* Daten fuer DGELS (Least Squares)  */
  integer	m, n, nrhs;
  doublereal   *work;
  integer	lwork, info;
  PMatrix	A = NULL;		/* Least Squares Matrix		     */
  TValue	x, y;			/* Position (2D+3D)		     */
#if	(DIM==3)
  TValue	z;			/* Position (3D)		     */
#endif

  /*___ Anzahl der Punkte = Anzahl der Zeilen des Systems ___________________*/

  Assert((points == MatrixRows(B)),
	 ("CalcLS: Anzahl Punkte != Anzahl Zeilen von B"));

  m = points;

  /*___ Ausdehnung des Patch bestimmen (fuer normalisierte Koordinaten) _____*/

  for (d=0 ; d<DIM ; d++)
    min[d] = max[d] = point[0][d];

  for (i=0 ; i<points ; i++)
  {
    for (d=0 ; d<DIM ; d++)
    {
      min[d] = MIN(min[d], point[i][d]);
      max[d] = MAX(max[d], point[i][d]);
    }
  }

  /*___ Anzahl Ansatz-Funktionen n ermitteln ________________________________*/

  /*
   * Die folgende Wahl ist kritisch! Wenn man einen zu hohen Ansatz waehlt,
   * kann (vor allem bei regelmaessigen Netzen) wegen linearer Abhaengigkeiten
   * in den Gauss-Punkt-Koordinaten beim LS-Fit Muell herauskommen.
   *
   * Hier wird heuristisch festgelegt,
   * dass fuer einen bi-/tri-linearen Ansatz
   * - in 2-d mindestens 2 Punkte (m) mehr als Freiheitsgrade (n)
   * - in 3-d mindestens 3 Punkte (m) mehr als Freiheitsgrade (n)
   * und fuer einen (bi-)quadratischen Ansatz
   * - in 2-d mindestens 3 Punkte (m) mehr als Freiheitsgrade (n)
   * - in 3-d mindestens 4 Punkte (m) mehr als Freiheitsgrade (n)
   * erforderlich sind.
   */

#if	(DIM==2)
  switch (deg)
  {
    case 1:
      if      (m < 4+2)
	n = 3;				/* linearer Ansatz		     */
      else
	n = 4;				/* bi-linearer Ansatz		     */
    break;

    case 2:
      if      (m < 4+2)
	n = 3;				/* linearer Ansatz		     */
      else if (m < 6+3)
	n = 4;				/* bi-linearer Ansatz		     */
      else if (m < 8+3)
	n = 6;				/* quadratischer Ansatz		     */
      else
	n = 8;				/* bi-quadratischer Ansatz	     */
    break;

    default:
      Error(("CalcLS: Polynomgrad %d nicht unterstuetzt", deg));
    return FALSE;
  }
#endif	/* DIM==2 */

#if	(DIM==3)
  switch (deg)
  {
    case 1:
      if      (m <  7+3)
	n =  4;				/* linearer Ansatz		     */
      else
	n =  7;				/* tri-linearer Ansatz		     */
    break;

    case 2:
      if      (m <  7+3)
	n =  4;				/* linearer Ansatz		     */
      else if (m < 10+4)
	n =  7;				/* tri-linearer Ansatz		     */
      else
	n = 10;				/* quadratischer Ansatz		     */
    break;

    default:
      Error(("CalcLS: Polynomgrad %d nicht unterstuetzt", deg));
    return FALSE;
  }
#endif	/* DIM==3 */

 *ord = n;				/* Anzahl Polynome zurueck geben     */

  Debug3(("CalcLS: Verwende %d Ansatz-Polynome", n));

  if (m < n)
  {
    Error(("CalcLS: Nur %d Gauss-Punkte: LS-Fit unmoeglich", m));
    return FALSE;
  }

  /*___ Matrix A aufbauen (dies ist die System-Matrix, Groesse m*n) _________*/

  A = MatrixResize(A, MT_Dense, m, n, 0, 0);

  for (i=0 ; i<points ; i++)
  {
    /*___ Punkt in Patch-normalisierten Koordinaten _________________________*/

#ifdef	USE_NORMALIZED
    x = -1.0 + 2.0 * (point[i][X] - min[X]) / (max[X] - min[X]);
    y = -1.0 + 2.0 * (point[i][Y] - min[Y]) / (max[Y] - min[Y]);
#if	(DIM==3)
    z = -1.0 + 2.0 * (point[i][Z] - min[Z]) / (max[Z] - min[Z]);
#endif
#else	/* !USE_NORMALIZED */
    x = point[i][X];
    y = point[i][Y];
#if	(DIM==3)
    z = point[i][Z];
#endif
#endif	/* !USE_NORMALIZED */

    /*___ Least-Squares-Matrix: Ansatz-Polynome eintragen ___________________*/

#if	(DIM==2)
    switch (n)
    {
      case 3:					/* linearer Ansatz	     */
	MatrixDenseSetVal(A, i+1, 1, 1.0);
	MatrixDenseSetVal(A, i+1, 2, x	);
	MatrixDenseSetVal(A, i+1, 3, y	);
      break;

      case 4:					/* bi-linearer Ansatz	     */
	MatrixDenseSetVal(A, i+1, 1, 1.0);
	MatrixDenseSetVal(A, i+1, 2, x	);
	MatrixDenseSetVal(A, i+1, 3, y	);
	MatrixDenseSetVal(A, i+1, 4, x*y);
      break;

      case 6:					/* quadratischer Ansatz      */
	MatrixDenseSetVal(A, i+1, 1, 1.0);
	MatrixDenseSetVal(A, i+1, 2, x	);
	MatrixDenseSetVal(A, i+1, 3, y	);
	MatrixDenseSetVal(A, i+1, 4, x*y);
	MatrixDenseSetVal(A, i+1, 5, x*x);
	MatrixDenseSetVal(A, i+1, 6, y*y);
      break;

      case 8:					/* bi-quadratischer Ansatz   */
	MatrixDenseSetVal(A, i+1, 1, 1.0);
	MatrixDenseSetVal(A, i+1, 2, x	);
	MatrixDenseSetVal(A, i+1, 3, y	);
	MatrixDenseSetVal(A, i+1, 4, x*y);
	MatrixDenseSetVal(A, i+1, 5, x*x);
	MatrixDenseSetVal(A, i+1, 6, y*y);
	MatrixDenseSetVal(A, i+1, 7, x*x*y);
	MatrixDenseSetVal(A, i+1, 8, x*y*y);
      break;

      default:
	Fatal((TXT("Internal Error")));
      break;
    }
#endif	/* DIM==2 */

#if	(DIM==3)
    switch (n)
    {
      case 4:					/* linearer Ansatz	     */
	MatrixDenseSetVal(A, i+1, 1, 1.0);
	MatrixDenseSetVal(A, i+1, 2, x	);
	MatrixDenseSetVal(A, i+1, 3, y	);
	MatrixDenseSetVal(A, i+1, 4, z	);
      break;

      case 7:					/* tri-linearer Ansatz	     */
	MatrixDenseSetVal(A, i+1, 1, 1.0);
	MatrixDenseSetVal(A, i+1, 2, x	);
	MatrixDenseSetVal(A, i+1, 3, y	);
	MatrixDenseSetVal(A, i+1, 4, z	);
	MatrixDenseSetVal(A, i+1, 5, x*y);
	MatrixDenseSetVal(A, i+1, 6, x*z);
	MatrixDenseSetVal(A, i+1, 7, y*z);
      break;

      case 10:					/* quadratischer Ansatz      */
	MatrixDenseSetVal(A, i+1, 1, 1.0);
	MatrixDenseSetVal(A, i+1, 2, x	);
	MatrixDenseSetVal(A, i+1, 3, y	);
	MatrixDenseSetVal(A, i+1, 4, z	);
	MatrixDenseSetVal(A, i+1, 5, x*y);
	MatrixDenseSetVal(A, i+1, 6, x*z);
	MatrixDenseSetVal(A, i+1, 7, y*z);
	MatrixDenseSetVal(A, i+1, 8, x*x);
	MatrixDenseSetVal(A, i+1, 9, y*y);
	MatrixDenseSetVal(A, i+1,10, z*z);
      break;

      default:
	Fatal((TXT("Internal Error")));
      break;
    }
#endif	/* DIM==3 */

  }

  /*___ Least Squares Problem loesen (LAPACK-Routine DGELS) _________________*/

  nrhs	= MatrixCols(B);
  lwork = MIN(m,n) + MAX(nrhs, MAX(m,n));
  AllocNew(work, doublereal, lwork);
  DGELS(&trans, &m, &n, &nrhs,
	A->data.dns->base, &A->data.dns->m,
	B->data.dns->base, &B->data.dns->m,
	work, &lwork, &info);
  Free(work);

  /*___ Matrix A freigeben (System-Matrix) __________________________________*/

  MatrixFree(A);

  return (info == 0);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransPatchCalcLS- Berechnung der Least Squares Loesung fuer  *
 *				  interne Variablen eines Element-Patches    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elems	  (i  ) - Anzahl  der Patch-Elemente		     *
 *		elem	  (i  ) - Feld	  der Patch-Elemente		     *
 *		vars	  (i  ) - Anzahl  der internen Variablen	     *
 *		varid	  (i  ) - Feld	  der internen Variablen (Namen)     *
 *		B	  (  o) - Loesung des Least Square Problems	     *
 *		min	  (  o) - Minimum der Gauss-Punkt-Koordinaten	     *
 *		max	  (  o) - Maximum der Gauss-Punkt-Koordinaten	     *
 *		ord	  (  o) - Anzahl  der Ansatz-Polynome		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 16-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransPatchCalcLS(
TCount		elems,
PElem		elem[],
TCount		vars,
char	       *varid[],
PMatrix        *B,
TCoord		min,
TCoord		max,
TCount	       *ord)
{
  TBool		ok;
  TIndex	d, e, i, j, q;		/* Schleifenzaehler		     */
  TIndex	deg = 1;		/* Grad   des Polynomansatzes	     */
  TCount	points;			/* Anzahl der Punkte		     */
  PCoord	point;			/* Feld   der Punkte		     */
  TCount	count;			/* Anzahl der Quadraturknoten	     */
  TCoord	local;			/* Quadraturknoten: Lokale  Position */
  TValue	weight;			/* Quadraturknoten: Gewicht	     */
  TCoord	global;			/* Quadraturknoten: Globale Position */
  TValue	det;			/* Quadraturknoten: Determinante     */
  TTrans	inv;			/* Transformations-Matrix	     */
  TValue	value[MAX_VALUES];	/* Feld der Formfunktionen	     */
  TCoord	deriv[MAX_VALUES];	/* Feld der Ableitungen		     */
  PVarDef	vardef;			/* Definition der int. Variablen     */
  PMatrix	Bsave = NULL;		/* Zwischenspeicher fuer rechte Seite*/

  /*___ Anzahl der Gauss-Punkte im Patch und Polynomgrad bestimmen __________*/

  points = 0;
  for (e=0 ; e<elems ; e++)
  {
    points += ElemGaussCount(elem[e], ORDINDX);

    switch (ElemNodes(elem[e]))
    {
#if	(DIM==2)
      case 3:
      case 4:
	deg = 1;			/* linear			     */
      break;

      case 6:
      case 8:
      case 9:
	deg = 2;			/* quadratisch			     */
      break;
#endif	/* DIM==2 */

#if	(DIM==3)
      case 4:
      case 8:
	deg = 1;			/* linear			     */
      break;

      case 10:
      case 20:
      case 27:
	deg = 2;			/* quadratisch			     */
      break;
#endif	/* DIM==3 */

      default:
	Error(("Unbekannte Anzahl Elementknoten: %d", ElemNodes(elem[e])));
      return FALSE;
    }
  }

  /*___ Gauss-Punkte in Feld 'point' sammeln ________________________________*/

  AllocNew(point, TCoord, points);

  i = 0;
  for (e=0 ; e<elems ; e++)
  {
    /*___ Alle Gauss-Punkte aller Elemente durchgehen _______________________*/

    count = ElemGaussCount(elem[e], ORDINDX);
    for (q=0 ; q<count ; q++)
    {
      /*___ Gauss-Punkt holen und globale Position berechnen ________________*/

      ElemGaussPoint(elem[e], ORDINDX, q, local, &weight);
      ShapeTransEval(elem[e], REFCONF, local, global, &det, inv, value, deriv);

      /*___ Gauss-Punkt in Feld 'point' aufnehmen ___________________________*/

      for (d=0 ; d<DIM ; d++)
	point[i][d] = global[d];

      i++;
    }
  }

  /*___ Matrix B aufbauen (rechte Seiten, d.h. Funktions-Werte) _____________*/

 *B = MatrixResize(*B, MT_Dense, points, vars, 0, 0);

  MatrixZero(*B);
  for (j=0 ; j<vars ; j++)
  {
    i = 0;
    for (e=0 ; e<elems ; e++)
    {
      /*___ Bestimme Variable _______________________________________________*/

      vardef = PhysVarFromId(elem[e]->phys->type, varid[j]);
      if (vardef == NULL || vardef->index == -1)
      {
	Error(("PatchCalcLS: Variable %s in Element %d unbekannt",
	       varid[j], ElemNumber(elem[e])));
	continue;
      }

      /*___ Alle Gauss-Punkte des Elements durchgehen _______________________*/

      count = ElemGaussCount(elem[e], ORDINDX);
      for (q=0 ; q<count ; q++)
      {
	/*___ Matrix B: Funktionswert eintragen _____________________________*/

	MatrixSetVal(*B, i+1, j+1, ElemGetVarValue(elem[e], q, vardef));

	/*___ Matrix B: naechste Zeile ______________________________________*/

	i++;
      }
    }
  }

  /*___ Least Squares Problem loesen ________________________________________*/

  Bsave = MatrixCopy(*B, NULL);

  ok = TransCalcLS(points, point, *B, deg, min, max, ord);

  if (!ok && deg == 2)
  {
    Warning(("PatchCalcLS: Matrix singulaer, linearer Ansatz"));
   *B	= MatrixCopy(Bsave, *B);
    deg = 1;
    ok	= TransCalcLS(points, point, *B, deg, min, max, ord);
  }

  MatrixFree(Bsave);

  /*___ Feld der Gauss-Punkte freigeben _____________________________________*/

  Free(point);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransEvalLS	- Auswertung des Least Squares Fit	     *
 *				  an einem beliebigen Punkt		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : B	  (i  ) - Loesung  des Least Square Problems	     *
 *		min	  (i  ) - Minimum  der Patch-Knoten-Koordinaten      *
 *		max	  (i  ) - Maximum  der Patch-Knoten-Koordinaten      *
 *		ord	  (i  ) - Anzahl   der Ansatz-Polynome		     *
 *		pos	  (i  ) - Position zur Auswertung im Patch-Bereich   *
 *		val	  (  o) - Feld	   der internen Variablen (Werte)    *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 16-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransEvalLS(
PMatrix		B,
TCoord		min,
TCoord		max,
TCount		ord,
TCoord		pos,
TValue		val[])
{
#if	(DIM==2)
  TValue	x, y;			/* Position (2D)		     */
#else
  TValue	x, y, z;		/* Position (3D)		     */
#endif
  TCount	vars;			/* Anzahl der Funktions-Werte	     */
  TIndex	j;			/* Schleifenzaehler		     */

  /*___ Position in Patch-normalisierten Koordinaten ________________________*/

#ifdef	USE_NORMALIZED
  x = -1.0 + 2.0 * (pos[X] - min[X]) / (max[X] - min[X]);
  y = -1.0 + 2.0 * (pos[Y] - min[Y]) / (max[Y] - min[Y]);
#if	(DIM==3)
  z = -1.0 + 2.0 * (pos[Z] - min[Z]) / (max[Z] - min[Z]);
#endif
#else	/* !USE_NORMALIZED */
  x = pos[X];
  y = pos[Y];
#if	(DIM==3)
  z = pos[Z];
#endif
#endif	/* !USE_NORMALIZED */

  /*___ Auswertung des Least Squares Ansatzes fuer alle Funktions-Werte _____*/

  vars = MatrixCols(B);
  for (j=0 ; j<vars ; j++)
  {

#if	(DIM==2)
    switch (ord)
    {
      case 3:					/* linearer Ansatz	     */
	val[j] = MatrixDenseGetVal(B, 1, j+1)*1.0
	       + MatrixDenseGetVal(B, 2, j+1)*x
	       + MatrixDenseGetVal(B, 3, j+1)*y;
      break;

      case 4:					/* bi-linearer Ansatz	     */
	val[j] = MatrixDenseGetVal(B, 1, j+1)*1.0
	       + MatrixDenseGetVal(B, 2, j+1)*x
	       + MatrixDenseGetVal(B, 3, j+1)*y
	       + MatrixDenseGetVal(B, 4, j+1)*x*y;
      break;

      case 6:					/* quadratischer Ansatz      */
	val[j] = MatrixDenseGetVal(B, 1, j+1)*1.0
	       + MatrixDenseGetVal(B, 2, j+1)*x
	       + MatrixDenseGetVal(B, 3, j+1)*y
	       + MatrixDenseGetVal(B, 4, j+1)*x*y
	       + MatrixDenseGetVal(B, 5, j+1)*x*x
	       + MatrixDenseGetVal(B, 6, j+1)*y*y;
      break;

      case 8:					/* bi-quadratischer Ansatz   */
	val[j] = MatrixDenseGetVal(B, 1, j+1)*1.0
	       + MatrixDenseGetVal(B, 2, j+1)*x
	       + MatrixDenseGetVal(B, 3, j+1)*y
	       + MatrixDenseGetVal(B, 4, j+1)*x*y
	       + MatrixDenseGetVal(B, 5, j+1)*x*x
	       + MatrixDenseGetVal(B, 6, j+1)*y*y
	       + MatrixDenseGetVal(B, 7, j+1)*x*x*y
	       + MatrixDenseGetVal(B, 8, j+1)*x*y*y;
      break;

      default:
	Fatal((TXT("Internal Error")));
      break;
    }
#endif	/* DIM==2 */

#if	(DIM==3)
    switch (ord)
    {
      case 4:					/* linearer Ansatz	     */
	val[j] = MatrixDenseGetVal(B, 1, j+1)*1.0
	       + MatrixDenseGetVal(B, 2, j+1)*x
	       + MatrixDenseGetVal(B, 3, j+1)*y
	       + MatrixDenseGetVal(B, 4, j+1)*z;
      break;

      case 7:					/* tri-linearer Ansatz	     */
	val[j] = MatrixDenseGetVal(B, 1, j+1)*1.0
	       + MatrixDenseGetVal(B, 2, j+1)*x
	       + MatrixDenseGetVal(B, 3, j+1)*y
	       + MatrixDenseGetVal(B, 4, j+1)*z
	       + MatrixDenseGetVal(B, 5, j+1)*x*y
	       + MatrixDenseGetVal(B, 6, j+1)*x*z
	       + MatrixDenseGetVal(B, 7, j+1)*y*z;
      break;

      case 10:					/* quadratischer Ansatz      */
	val[j] = MatrixDenseGetVal(B, 1, j+1)*1.0
	       + MatrixDenseGetVal(B, 2, j+1)*x
	       + MatrixDenseGetVal(B, 3, j+1)*y
	       + MatrixDenseGetVal(B, 4, j+1)*z
	       + MatrixDenseGetVal(B, 5, j+1)*x*y
	       + MatrixDenseGetVal(B, 6, j+1)*x*z
	       + MatrixDenseGetVal(B, 7, j+1)*y*z
	       + MatrixDenseGetVal(B, 8, j+1)*x*x
	       + MatrixDenseGetVal(B, 9, j+1)*y*y
	       + MatrixDenseGetVal(B,10, j+1)*z*z;
      break;

      default:
	Fatal((TXT("Internal Error")));
      break;
    }
#endif	/* DIM==3 */

  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransHistsCalcLS- Berechnung der Least Squares Loesung fuer  *
 *				  History-Variablen eines Element-Patches    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elems	  (i  ) - Anzahl  der Patch-Elemente		     *
 *		elem	  (i  ) - Feld	  der Patch-Elemente		     *
 *		B	  (  o) - Loesung des Least Square Problems	     *
 *		min	  (  o) - Minimum der Gauss-Punkt-Koordinaten	     *
 *		max	  (  o) - Maximum der Gauss-Punkt-Koordinaten	     *
 *		ord	  (  o) - Anzahl  der Ansatz-Polynome		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 12-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransHistsCalcLS(
TCount		elems,
PElem		elem[],
PMatrix        *B,
TCoord		min,
TCoord		max,
TCount	       *ord)
{
  TBool		ok;
  TIndex	d, e, i, j, q;		/* Schleifenzaehler		     */
  TIndex	deg = 1;		/* Grad   des Polynomansatzes	     */
  TCount	points;			/* Anzahl der Punkte		     */
  PCoord	point;			/* Feld   der Punkte		     */
  TCount	count;			/* Anzahl der Quadraturknoten	     */
  TCoord	local;			/* Quadraturknoten: Lokale  Position */
  TValue	weight;			/* Quadraturknoten: Gewicht	     */
  TCoord	global;			/* Quadraturknoten: Globale Position */
  TValue	det;			/* Quadraturknoten: Determinante     */
  TTrans	inv;			/* Transformations-Matrix	     */
  TValue	value[MAX_VALUES];	/* Feld der Formfunktionen	     */
  TCoord	deriv[MAX_VALUES];	/* Feld der Ableitungen		     */
  TCount	hists;			/* Anzahl der History-Variablen      */
  PValue	hist_value;		/* Feld der History-Var. an 1 GP     */
  PValue	hist_deriv;		/* Feld der History-Abl. an 1 GP     */
  PMatrix	Bsave = NULL;		/* Zwischenspeicher fuer rechte Seite*/

  /*___ Anzahl der Gauss-Punkte im Patch und Polynomgrad bestimmen __________*/

  points = 0;
  for (e=0 ; e<elems ; e++)
  {
    points += ElemGaussCount(elem[e], ORDINDX);

    switch (ElemNodes(elem[e]))
    {
#if	(DIM==2)
      case 3:
      case 4:
	deg = 1;			/* linear			     */
      break;

      case 6:
      case 8:
      case 9:
	deg = 2;			/* quadratisch			     */
      break;
#endif	/* DIM==2 */

#if	(DIM==3)
      case 4:
      case 8:
	deg = 1;			/* linear			     */
      break;

      case 10:
      case 20:
      case 27:
	deg = 2;			/* quadratisch			     */
      break;
#endif	/* DIM==3 */

      default:
	Error(("Unbekannte Anzahl Elementknoten: %d", ElemNodes(elem[e])));
      return FALSE;
    }
  }

  /*___ Gauss-Punkte in Feld 'point' sammeln ________________________________*/

  AllocNew(point, TCoord, points);

  i = 0;
  for (e=0 ; e<elems ; e++)
  {
    /*___ Alle Gauss-Punkte aller Elemente durchgehen _______________________*/

    count = ElemGaussCount(elem[e], ORDINDX);
    for (q=0 ; q<count ; q++)
    {
      /*___ Gauss-Punkt holen und globale Position berechnen ________________*/

      ElemGaussPoint(elem[e], ORDINDX, q, local, &weight);
      ShapeTransEval(elem[e], REFCONF, local, global, &det, inv, value, deriv);

      /*___ Gauss-Punkt in Feld 'point' aufnehmen ___________________________*/

      for (d=0 ; d<DIM ; d++)
	point[i][d] = global[d];

      i++;
    }
  }

  /*___ Anzahl der History-Variablen bestimmen ______________________________*/

  hists = ElemHists(elem[0]);

  /*___ Matrix B aufbauen (rechte Seiten, d.h. Funktions-Werte) _____________*/

 *B = MatrixResize(*B, MT_Dense, points, 2*hists, 0, 0);
  MatrixZero(*B);

  i = 0;
  for (e=0 ; e<elems ; e++)
  {
    /*___ Alle Gauss-Punkte aller Elemente durchgehen _______________________*/

    count = ElemGaussCount(elem[e], ORDINDX);
    for (q=0 ; q<count ; q++)
    {
      /*___ Matrix B: History-Variable und -Zeitableitung eintragen _________*/

      hist_value = ElemHistOldQ (elem[e], q);	/* Zeiger History-Variablen  */
      hist_deriv = ElemHistOldQP(elem[e], q);	/* Zeiger History-Ableitungen*/
      for (j=0 ; j<hists ; j++)
      {
	MatrixSetVal(*B, i+1, j      +1, hist_value[j]);
	MatrixSetVal(*B, i+1, j+hists+1, hist_deriv[j]);
      }

      /*___ Matrix B: naechste Zeile ________________________________________*/

      i++;
    }
  }

  /*___ Least Squares Problem loesen ________________________________________*/

  Bsave = MatrixCopy(*B, NULL);

  ok = TransCalcLS(points, point, *B, deg, min, max, ord);

  if (!ok && deg == 2)
  {
    Warning(("HistsCalcLS: Matrix singulaer, linearer Ansatz"));
   *B	= MatrixCopy(Bsave, *B);
    deg = 1;
    ok	= TransCalcLS(points, point, *B, deg, min, max, ord);
  }

  MatrixFree(Bsave);

  /*___ Feld der Gauss-Punkte freigeben _____________________________________*/

  Free(point);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransHistsEvalLS- Auswertung der Least Squares Loesung fuer  *
 *				  History-Variablen eines Elementes	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i/o) - Element				     *
 *		B	  (i  ) - Loesung des Least Square Problems	     *
 *		min	  (i  ) - Minimum der Gauss-Punkt-Koordinaten	     *
 *		max	  (i  ) - Maximum der Gauss-Punkt-Koordinaten	     *
 *		ord	  (i  ) - Anzahl  der Ansatz-Polynome		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 12-05-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TransHistsEvalLS(
PElem		elem,
PMatrix		B,
TCoord		min,
TCoord		max,
TCount		ord)
{
  TBool		ok = TRUE;
  TIndex	j, q;			/* Schleifenzaehler		     */
  TCount	hists;			/* Anzahl der History-Variablen      */
  PValue	val;			/* Feld der Werte (LS-Loesung)	     */
  PValue	hist_value;		/* Feld der History-Var. an 1 GP     */
  PValue	hist_deriv;		/* Feld der History-Abl. an 1 GP     */
  TCount	count;			/* Anzahl der Quadraturknoten	     */
  TCoord	local;			/* Quadraturknoten: Lokale  Position */
  TValue	weight;			/* Quadraturknoten: Gewicht	     */
  TCoord	global;			/* Quadraturknoten: Globale Position */
  TValue	det;			/* Quadraturknoten: Determinante     */
  TTrans	inv;			/* Transformations-Matrix	     */
  TValue	value[MAX_VALUES];	/* Feld der Formfunktionen	     */
  TCoord	deriv[MAX_VALUES];	/* Feld der Ableitungen		     */

  /*___ Anzahl der History-Variablen bestimmen und Speicher holen ___________*/

  hists = ElemHists(elem);

  Assert((2*hists == MatrixCols(B)), ("INTERNER FEHLER"));

  AllocNew(val, TValue, 2*hists);

  /*___ LS-Loesung an allen Gauss-Punkten des Elements auswerten ____________*/

  count = ElemGaussCount(elem, ORDINDX);
  for (q=0 ; ok && q<count ; q++)
  {
    /*___ Gauss-Punkt holen und globale Position berechnen __________________*/

    ElemGaussPoint(elem, ORDINDX, q, local, &weight);
    ShapeTransEval(elem, REFCONF, local, global, &det, inv, value, deriv);

    /*___ LS-Loesung auswerten ______________________________________________*/

    ok = TransEvalLS(B, min, max, ord, global, val);

    /*___ Werte in den History-Variablen ablegen ____________________________*/

    hist_value = ElemHistOldQ (elem, q);	/* Zeiger History-Variablen  */
    hist_deriv = ElemHistOldQP(elem, q);	/* Zeiger History-Ableitungen*/
    for (j=0 ; j<hists ; j++)
    {
      hist_value[j] = val[j	 ];
      hist_deriv[j] = val[j+hists];
    }
  }

  /*___ Speicher freigeben __________________________________________________*/

  Free(val);

  return ok;
}

/*______________________________ End of File ________________________________*/
