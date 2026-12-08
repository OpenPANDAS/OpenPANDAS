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
 *	Module:		Boundary
 *	Description:	This is the header file for boundary.c.
 *
 *	File name:	$RCSfile: boundary.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/boundary.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:03 $
 *
 *---------------------------------------------------------------------------*
 * $Log: boundary.h,v $
 * Revision 4.0  1999/12/22 11:37:03  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.6  1999/12/09 13:47:30  ellsiepe
 * Bei teilweise definierten AB je Knoten (z.B. Druck def., Versch. undef.)
 * gibt es eine entsprechende Hinweis-Meldung
 *
 * Revision 3.5  1999/09/02 15:38:29  ellsiepe
 * Return-Typ von InitialCondEval geaendert (genauere Fehlermeldung moeglich!)
 *
 * Revision 3.4  1999/05/17 11:21:02  ammann
 * Funktion "BoundCalcNormal" jetzt global verfuegbar (wegen bound, bounds)
 *
 * Revision 3.3  1999/02/19 16:57:46  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/12/01 19:27:28  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.1  1997/10/06 16:16:01  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.2  1997/10/06 15:01:38  ellsiepe
 * Anfangsbedingungen mit neuen Funktionen InitialCondAdd / InitialCondEval
 *
 * Revision 3.0.2.1  1997/09/03 14:59:34  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 *
 * Revision 3.0  1997/08/27 16:51:46  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/14  08:03:57  ellsiepe
 * Parameter "flag" bestimmt, welcher Aspekt der RB ausgewertet wird
 *
 * Revision 2.1  1997/06/19  11:35:28  ellsiepe
 * Attribute fuer Gebiete: Ansatz+Physik+Material
 * Aufruf des Netzgenerators ausgelagert in Modul TRIANGLE
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.7  1997/04/01  16:01:57  ellsiepe
 * Funktion BoundPartProject zur Projektion auf ein Randstueck
 *
 * Revision 1.6  1997/02/19  10:14:01  ellsiepe
 * Behandlung von "area attributes", d.h. Material-Kennzeichnung fuer Gebiete
 *
 * Revision 1.5  1996/11/22  15:42:14  ellsiepe
 * Teilgebiete mit Area-Constraints; innere "Randkurven" zum Abtrennen
 *
 * Revision 1.4  1996/11/06  18:32:04  ellsiepe
 * Auswerten von Dirichlet-Randbedingungen an den Knoten
 * Auswerten von Neumann-Randbedingungen ueber Rand-Integrale (Trial+Test-F.)
 *
 * Revision 1.3  1996/07/30  16:02:14  ellsiepe
 * LCLint-Korrekturen / Kommentare
 *
 * Revision 1.2  1996/06/28  07:36:30  ellsiepe
 * FBoundaryCond war ohne Typ
 *
 * Revision 1.1  1996/05/13  17:53:49  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef BOUNDARY_H					/* include only once */
#define BOUNDARY_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct	_InitialCond	*PInitialCond;
typedef struct	_BoundaryCond	*PBoundaryCond;
typedef struct	_BoundaryPart	*PBoundaryPart;
typedef struct	_Boundary	*PBoundary;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "basis.h"
#include "mesh.h"
#include "phys.h"
#include "splines.h"
#include "util.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Anfangsbedingungen					     *
\*---------------------------------------------------------------------------*/

/*_____________ Anfangsbedingungs-Funktion f(x) je Freiheitsgrad ____________*/

typedef TBool (*FInitialCond)  (TCoord		pos,	/* Referenzposition i*/
				TValue	       *val);	/* Wert der AB	    o*/

/*_____________ Anfangsbedingungs-Datenstruktur _____________________________*/

typedef struct _InitialCond
{
  TCount	ics;			/* Zahl der Anfangsbedingungen (DOFs)*/
  FInitialCond *ic;			/* Feld der Anfangsbedingungen	     */

} TInitialCond;

/*_____________ DOF-Markierungen Datenstruktur ______________________________*/

typedef struct _DOFMark
{
  TCount	markcount;		/* Zahl der DOF-Markierungen	     */
  TDofType     *doftypes;		/* Typen-Feld			     */

} TDOFMark;

/*_____________ Ergebnis bei AB-Auswertung (InitialCondEval) ________________*/

#define  IC_Ok			0x00	/* Alles ok			     */
#define  IC_EvalError		0x01	/* Auswertungsfehler		     */
#define  IC_PartiallyDefined	0x02	/* Teilw. undef.    Anfangsbedingung */
#define  IC_NotDefined		0x04	/* Nicht definierte Anfangsbedingung */

/*---------------------------------------------------------------------------*\
 *		Randbedingungen						     *
\*---------------------------------------------------------------------------*/

/*_____________ Randbedingungs-Typ __________________________________________*/

typedef enum
{
  RT_None,

  RT_D,					/* "D"ispl. (essential/Dirichlet)    */
  RT_F,					/* "F"orce  (natural  /Neumann	)    */

  RT_Max

} TBoundaryType;

/*_____________ Randbedingungs-Funktion _____________________________________*/

/*
 * Parameter "flag":
 * flag=1: Auswertung RB-Wert: r(t,s,u,n)
 * flag=2: Auswertung RB-Abl.: dr/dt		}
 * flag=3: Auswertung RB-Abl.: dr/ds		} partielle
 * flag=4: Auswertung RB-Abl.: dr/du		} Ableitungen
 * flag=5: Auswertung RB-Abl.: dr/dn		}
 */

#if	(DIM==2)
typedef TBool (*FBoundaryCond) (TValue		t,	/* Zeit		    i*/
				TValue		s,	/* Kurvenparameter  i*/
				TValue		u[],	/* Freiheitsgrade   i*/
				TCoord		n,	/* Normalenvektor   i*/
				TIndex		flag,	/* s.o.		    i*/
				TCount	       *dofs,	/* Anz. Kopplungen  o*/
				TIndex		dof[],	/* Kopplungen zu... o*/
				TValue		val[]); /* Wert/Ableitungen o*/
#elif (DIM==3)
typedef TBool (*FBoundaryCond) (TValue		t,	/* Zeit		    i*/
				TCoord		refnode,/* Knotenkoord.     i*/
				TValue		u[],	/* Freiheitsgrade   i*/
				TCoord		n,	/* Normalenvektor   i*/
				TIndex		flag,	/* s.o.		    i*/
				TCount	       *dofs,	/* Anz. Kopplungen  o*/
				TIndex		dof[],	/* Kopplungen zu... o*/
				TValue		val[]); /* Wert/Ableitungen o*/
#endif	/* DIM */

/*_____________ Randbedingungs-Datenstruktur ________________________________*/

typedef struct _BoundaryCond
{
  TCount	bcs;			/* Zahl der Randbedingungen (DOFs)   */
  FBoundaryCond *dbc;			/* Feld der Dirichlet-RB ("d"ispl)   */
  FBoundaryCond *fbc;			/* Feld der Neumann-RB	 ("f"orce)   */

} TBoundaryCond;

/*---------------------------------------------------------------------------*\
 *		Geometrie						     *
\*---------------------------------------------------------------------------*/

/*_____________ Randkurve/Randstueck ________________________________________*/

typedef struct _BoundaryPart
{
  PBoundary	parent;			/* Teil dieser Randbeschreibung      */
  TIndex	mark;			/* Markierung der Randkurve	     */
  TBool		bound;			/* Echte Randkurve? (sonst: innen)   */
  TCount	verts;			/* Zahl der Rand-Punkte		     */
  PIndex	vert;			/* Feld der Rand-Punkte		     */
  PSpline	spline;			/* Spline-Darstellung		     */

} TBoundaryPart;

/*_____________ Randbeschreibung ____________________________________________*/

typedef struct _Boundary
{
  char		filename[MAX_FILENAME]; /* Dateiname  Geometrie		     */
  char		name[MAX_IDENTIFIER];	/* Kurzname / Identifikation	     */

  TCount	verts;			/* Zahl der Randpunkte		     */
  PValue	vx;			/* Feld der x-Koordinaten	     */
  PValue	vy;			/* Feld der y-Koordinaten	     */

  TCount	parts;			/* Zahl der Randstuecke		     */
  PBoundaryPart *part;			/* Feld der Randstuecke		     */

  TCount	holes;			/* Zahl der Loecher		     */
  PValue	hx;			/* Feld der x-Koordinaten	     */
  PValue	hy;			/* Feld der y-Koordinaten	     */

  TCount	attrs;			/* Zahl der Attribut-Definitionen    */
  PShapeType	as;			/* Feld der Attribute: Ansatz	     */
  PPhysType	ap;			/* Feld der Attribute: Physik	     */
  PIndex	am;			/* Feld der Attribute: Mat.p.-Satz   */

  TCount	areas;			/* Zahl der Teilgebiete		     */
  PValue	ax;			/* Feld der x-Koordinaten	     */
  PValue	ay;			/* Feld der y-Koordinaten	     */
  PIndex	aa;			/* Feld der Area Attributes	     */
  PValue	ac;			/* Feld der Area Constraints	     */

} TBoundary;

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread PBoundary	boundary_;	/* momentane Randbeschreibung	     */

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*_____________ Modul initialisieren / schliessen ___________________________*/

EXTERN( void,		BoundaryInit,	       (void));
EXTERN( void,		BoundaryDone,	       (void));

/*_____________ Funktionen fuer Anfangsbedingungen __________________________*/

EXTERN( void,		InitialCondAdd,        (TIndex		dof,
						FInitialCond	ic));

EXTERN( TBool,		InitialCondGet,        (TIndex		dof,
						FInitialCond   *ic));

EXTERN( int,		InitialCondEval,       (PNode		node));

/*_____________ Funktionen fuer DOF-Markierungen ____________________________*/

EXTERN( TBool,		BoundaryCondMark,      (TIndex		dof,
						TDofType	type));

EXTERN( TBool,		BoundaryCondMarkEval,  (PNode		node));

/*_____________ Funktionen fuer Randstuecke _________________________________*/

EXTERN( PBoundaryPart,	BoundPartResize,       (PBoundary	boundary,
						PBoundaryPart	part,
						TCount		verts));
#define			BoundPartNew(boundary, verts) \
			BoundPartResize(boundary, NULL, verts)

EXTERN( void,		BoundPartDoFree,       (PBoundaryPart	part));

#define			BoundPartFree(part) \
			BoundPartDoFree(part), part = NULL

EXTERN( TBool,		BoundPartProject,      (PBoundaryPart	part,
						PNode		node,
						real	       *s));

/*_____________ Funktionen fuer Randbeschreibungen __________________________*/

#if	(DIM==2)
EXTERN(	TBool,		BoundCalcNormal,       (PBoundaryPart	part,
						TValue		s,
						TCoord		n));
#endif

#if	(DIM==3)
EXTERN(	TBool,		BoundCalcNormal,       (PSurf		surf,
						TCoord		n));
#endif

#if (DIM == 2)
EXTERN( TBool,      EdgeCalcVec,           (PElem   elem,       /* reference on element             */
                                             PEdge   edge,       /* reference on edge                */
                                             TBool   refconf,    /* evaluation on reference config?  */
                                             TCount  nodes,
                                             TCoord  deriv[],
                                             TCoord  n,          /* normal vector in global coords   */
                                             TCoord  t1));          /* tangent vector in global coords   */
#else /* DIM == 3 */
EXTERN( TBool,      SurfCalcVec,           (PElem   elem,       /* reference on element             */
                                             PSurf   surf,       /* reference on edge                */
                                             TBool   refconf,    /* evaluation on reference config?  */
                                             TCount  nodes,
                                             TCoord  deriv[],
                                             TCoord  n,          /* normal vector in global coords   */
                                             TCoord  t1,
                                             TCoord  t2));          /* tangent vector in global coords   */
#endif

EXTERN( PBoundary,	BoundaryResize,        (PBoundary	boundary,
						TCount		verts,
						TCount		parts,
						TCount		holes,
						TCount		attrs,
						TCount		areas));

EXTERN( void,		BoundaryDoFree,        (PBoundary	boundary));

#define			BoundaryFree(boundary) \
			BoundaryDoFree(boundary), boundary = NULL

EXTERN( PBoundaryPart,	BoundaryPartAdd,       (PBoundary	boundary,
						TIndex		mark,
						TCount		verts));

EXTERN( void,		BoundaryCondAdd,       (TIndex		mark,
						TIndex		dof,
						FBoundaryCond	dbc,
						FBoundaryCond	fbc));

EXTERN( TBool,		BoundaryCondGet,       (TIndex		mark,
						TIndex		dof,
						FBoundaryCond  *dbc,
						FBoundaryCond  *fbc));

EXTERN( TBool,		BoundaryCondEval,      (PNode		node,
						TValue		t));

EXTERN( TBool,		BoundaryCondDerD,      (PNode		node,
						TValue		t,
						PVector		u,
						TIndex		d,
						TCount	       *dofs,
						TIndex		dof[],
						TValue		val[]));

EXTERN( TBool,		BoundaryCondDerF,      (PNode		node,
						TValue		t,
						PVector		u,
						TIndex		d,
						TCount	       *dofs,
						TIndex		dof[],
						TValue		val[]));

/*_____________ Status speichern + laden ____________________________________*/

EXTERN( TBool,		BoundarySave,	       (FILE	       *f,
						TBool		binary));

EXTERN( TBool,		BoundaryLoad,	       (FILE	       *f,
						TBool		binary));

#endif	/* BOUNDARY_H */

/*______________________________ End of File ________________________________*/
