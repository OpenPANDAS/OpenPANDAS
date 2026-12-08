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
 *	Description:	Boundary curves and functions for mesh generation
 *
 *	File name:	$RCSfile: boundary.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/boundary.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:03 $
 *
 *---------------------------------------------------------------------------*
 * $Log: boundary.c,v $
 * Revision 4.0  1999/12/22 11:37:03  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.12  1999/12/09 13:47:30  ellsiepe
 * Bei teilweise definierten AB je Knoten (z.B. Druck def., Versch. undef.)
 * gibt es eine entsprechende Hinweis-Meldung
 *
 * Revision 3.11  1999/09/02 15:38:28  ellsiepe
 * Return-Typ von InitialCondEval geaendert (genauere Fehlermeldung moeglich!)
 *
 * Revision 3.10  1999/05/17 11:21:01  ammann
 * Funktion "BoundCalcNormal" jetzt global verfuegbar (wegen bound, bounds)
 *
 * Revision 3.9  1999/02/19 16:57:46  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.8  1999/02/15 10:55:33  ellsiepe
 * Randbedingungsauswertung IMMER auf Referenzkonfiguration
 * (sonst gibt's Fehler, weil ungetestet ... ;-)
 *
 * Revision 3.7  1998/12/01 19:27:28  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.6  1998/09/14 18:45:55  ellsiepe
 * Bearbeitung von GCC-Warnungen
 *
 * Revision 3.5  1998/08/12 08:25:24  ellsiepe
 * Einfuehrung der Toleranz BOUND_TOL beim Projizieren von Randpunkten
 *
 * Revision 3.4  1998/03/02 12:30:35  ellsiepe
 * Abfrage auf Aussenflaechen in BoundaryCondEval nur bei -DEBUG
 *
 * Revision 3.3  1998/02/27 14:05:15  ellsiepe
 * Warnungen statt Abbruch bei inneren Kanten/Flaechen mit Randbedingungen
 *
 * Revision 3.2  1998/02/23 15:52:26  eipper
 * Randbedingungsfunktion auswerten auch in 3d moeglich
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
 * Revision 3.0  1997/08/27 16:51:36  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.10  1997/08/27  16:49:22	ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.9  1997/08/26  15:54:31  ellsiepe
 * Feldgroesse fuer value/deriv bei Auswertung Formfunktionen korrigiert
 *
 * Revision 2.8  1997/08/14  08:02:57  ellsiepe
 * Zeitableitung der RB auswerten mit flag=2 (Speicherung in DofDeriv(dof))
 *
 * Revision 2.7  1997/06/23  17:14:18  ellsiepe
 * Verwendung der Konstanten ZERO und ONE statt 0.0 und 1.0
 *
 * Revision 2.6  1997/06/22 10:54:18  ellsiepe
 * Korrektur der Typen bei den Attributen (Felder as und ap von TBoundary)
 *
 * Revision 2.5  1997/06/19 11:35:28  ellsiepe
 * Attribute fuer Gebiete: Ansatz+Physik+Material
 * Aufruf des Netzgenerators ausgelagert in Modul TRIANGLE
 *
 * Revision 2.4  1997/06/15  16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.3  1997/05/27 19:02:03  ellsiepe
 * Falsche Fehlermeldung bei "Physik nicht gefunden"
 *
 * Revision 2.2  1997/05/14  16:10:57  ellsiepe
 * Funktion BoundEval gibt "ok" statt "nodes" zurueck
 *
 * Revision 2.1  1997/04/22  16:13:40  ellsiepe
 * Dirichlet-RB hat hoehere Prioritaet als Neumann-RB
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.11  1997/04/01  16:01:57	ellsiepe
 * Funktion BoundPartProject zur Projektion auf ein Randstueck
 *
 * Revision 1.10  1997/02/19 10:14:38  ellsiepe
 * Behandlung von "area attributes", d.h. Material-Kennzeichnung fuer Gebiete
 *
 * Revision 1.9  1997/01/30  09:40:42  ellsiepe
 * Verwendung von "actconf_" bei Auswertung der Rand-Ansatzfunktionen
 * Bug bei der Berechnung der DOFs am Gauss-Punkt: j statt i
 *
 * Revision 1.8  1997/01/20  11:56:26  ellsiepe
 * Aenderung der Funktion ElemAdd: Physik-Typ als 2. Parameter
 *
 * Revision 1.7  1996/12/09  16:26:00  ellsiepe
 * Bugfix vom Bugfix: sowohl NodeRef als auch NodePos setzen ...
 *
 * Revision 1.6  1996/12/09  15:47:07  ellsiepe
 * Bug beim "Zurueckziehen" auf gekruemmte Randstuecke: NodeRef statt NodePos!
 *
 * Revision 1.5  1996/11/22  15:43:21  ellsiepe
 * Teilgebiete mit Area-Constraints; innere "Randkurven" zum Abtrennen
 *
 * Revision 1.4  1996/11/15  20:41:30  ellsiepe
 * Ueberarbeitung der printf/scanf-Formate: Benutze Makros PF_../SF_..
 *
 * Revision 1.3  1996/11/06  18:32:04  ellsiepe
 * Auswerten von Dirichlet-Randbedingungen an den Knoten
 * Auswerten von Neumann-Randbedingungen ueber Rand-Integrale (Trial+Test-F.)
 *
 * Revision 1.2  1996/07/30  16:02:14  ellsiepe
 * LCLint-Korrekturen / Kommentare
 *
 * Revision 1.1  1996/05/13  17:53:43  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: boundary.c,v 4.0 1999/12/22 11:37:03 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "boundary.h"
#include "memory.h"
#include "files.h"
#include "basis.h"
#include "phys.h"
#include "fem.h"
#include "mesh.h"
#include "macro.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define MAX_DOFS	20		/* Maximalzahl Freiheitsgrade	     */
#define MAX_PARTS	100		/* Maximalzahl Randstuecke	     */
#define MAX_VALUES	100		/* Maximalzahl Werte Formfunktionen  */

#define BOUNDTOL	1E-6
#define BOE_TOL		1E-5

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread    PBoundary	 boundary_ = NULL;	/* globale Randbeschreibung	     */

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TInitialCond	icond;			/* Anfangsbedingungen	     */
static	__thread TDOFMark	dofmark;		/* DOF-Markierungen	     */
static	__thread TBoundaryCond	bcond[MAX_PARTS];	/* Randbedingungen	     */

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryInit	- Modul initialisieren			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 13-05-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		BoundaryInit()
{
  TIndex	p;

  icond.ics	    = 0;
  icond.ic	    = NULL;

  dofmark.markcount = 0;
  dofmark.doftypes  = NULL;

  for (p=0 ; p<MAX_PARTS ; p++)
  {
    bcond[p].bcs = 0;
    bcond[p].dbc = NULL;
    bcond[p].fbc = NULL;
  }
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryDone	- Modul schliessen			     *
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

void		BoundaryDone()
{
  TIndex	p;

  for (p=0 ; p<MAX_PARTS ; p++)
  {
    Free(bcond[p].dbc);
    Free(bcond[p].fbc);
    bcond[p].bcs = 0;
  }

  Free(icond.ic);
  icond.ics = 0;

  Free(dofmark.doftypes);
  dofmark.markcount = 0;

  BoundaryFree(boundary_);
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : InitialCondAdd	- Anfangsbedingungs-Funktion eintragen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : dof	  (i  ) - Nummer des Element-Freiheitsgrads	     *
 *		ic	  (i  ) - Anfangs-Bedingung			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 06-10-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		InitialCondAdd(
TIndex		dof,
FInitialCond	ic)
{
  TCount	ics;
  TIndex	i;

  /*___ Feld der AB evtl. vergroessern ______________________________________*/

  ics = icond.ics;

  if (dof >= ics)
  {
    icond.ics = dof+1;
    Allocate(icond.ic, FInitialCond, icond.ics);

    for (i=ics ; i<icond.ics ; i++)	/* Neue ICs initialisieren (NULL)    */
      icond.ic[i] = NULL;
  }

  /*___ AB-Funktion eintragen _______________________________________________*/

  icond.ic[dof] = ic;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : InitialCondGet	- Anfangsbedingungs-Funktion erfragen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : dof	  (i  ) - Nummer des Element-Freiheitsgrads	     *
 *		ic	  (  o) - Anfangs-Bedingung			     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 06-10-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		InitialCondGet(
TIndex		dof,
FInitialCond   *ic)
{
  /*___ Anfangsbedingungs-Funktion vorhanden? _______________________________*/

  if (dof >= icond.ics)
  {
    *ic = NULL;
    return FALSE;
  }

  /*___ Anfangsbedingungs-Funktion zurueckgeben _____________________________*/

  *ic = icond.ic[dof];

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryCondMark - Knoten-DOF markieren			     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : index	  (i  ) - Knoten-DOF Index			     *
 *		type	  (i  ) - Knoten-DOF Typ			     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 07-09-10	- written by Hans-Uwe Rempler		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundaryCondMark(
TIndex		dof,
TDofType	type)
{
  TCount	markcount;
  TIndex	i;
  
  /*___ Feld evtl. vergroessern _____________________________________________*/
  
  markcount = dofmark.markcount;
  
  if (dof >= markcount) {
    dofmark.markcount = dof+1;
    Allocate(dofmark.doftypes, TDofType, dofmark.markcount); }
  
  /*___ AB-Funktion eintragen _______________________________________________*/
  
  dofmark.doftypes[dof] = type;
  
  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryCondMarkEval - Knoten-DOF Markierung setzen	     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 07-09-10	- written by Hans-Uwe Rempler		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundaryCondMarkEval(
PNode		node)
{
  TIndex	d;			/* Zaehler Freiheitsgrade (0..max-1) */

  d = 0;
  
  if (dofmark.markcount > 0)
  {
    NodeDofEACH(node, dof)		/* Alle Knoten-Freiheitsgrade	     */
      DofType(dof) = dofmark.doftypes[d];
      d++;
    NodeDofNEXT
  }
  
  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : InitialCondEval - Knoten-Anfangsbedingungen auswerten	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *									     *
 * Return     : int		- Fehlercode				     *
 *									     *
 * Revisions  : 06-10-97	- written by Peter Ellsiepen		     *
 *		31-08-99	- changed by P.E.: neuer Ergebnis-Typ	     *
 *									     *
\*---------------------------------------------------------------------------*/

int		InitialCondEval(
PNode		node)
{
  int		result;			/* Fehlercode			     */
  TIndex	d;			/* Zaehler Freiheitsgrade (0..max-1) */
  FInitialCond	ic;			/* Anfangsbedingungs-Funktion	     */
  TCount	undef_dofs;		/* Anzahl DOFs mit undef. AB	     */

  undef_dofs = 0;
  result     = IC_Ok;
  d          = 0;
  NodeDofEACH(node, dof)		/* Alle Knoten-Freiheitsgrade	     */
    if (!InitialCondGet(d, &ic) || (ic == NULL))	/* AB-Funktion holen */
      undef_dofs++;
    else if (!ic(node->ref, dof->u))			/* AB-Funktion ausw. */
      result |= IC_EvalError;
    d++;
  NodeDofNEXT

  if (undef_dofs)
  {
    if (undef_dofs < NodeDofs(node))
      result |= IC_PartiallyDefined;
    else
      result |= IC_NotDefined;
  }

  return result;
}

#if	(DIM==2)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundCalcNormal - Berechne Normalenvektor am Rand (Spline!)  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : part	  (i  ) - Randstueck				     *
 *		s	  (i  ) - Randparameter				     *
 *		n	  (  o) - Normalenvektor			     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 02-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundCalcNormal(
PBoundaryPart	part,
TValue		s,
TCoord		n)
{
  real		tt, tx, ty, tl;

  /*___ Berechne den Tangentenvektor ________________________________________*/

  tt = s;
  if (!SplineEval(part->spline, 1, 1, &tt, &tx, &ty))
  {
    Warning(("Fehler beim Ausw. d. Tangenten-Vektors in Randstueck %d",
	     part->mark));
    return FALSE;
  }

  /*___ Berechne den Normalenvektor (normiert) ______________________________*/

  tl   = SQRT(tx*tx + ty*ty);
  n[X] =  ty / tl;
  n[Y] = -tx / tl;

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *                                                                           *
 * Name       : EdgeCalcVec - computer normal and tangent on element edge    *
 *                                                                           *
 *---------------------------------------------------------------------------*
 *                                                                           *
 * Parameter  : elem      (i  ) - element                                    *
 *              edge      (i  ) - element edge                               *
 *              refconf   (i  ) - work on reference configuration?           *
 *              nodes     (i  ) - number of FE nodes on edge                 *
 *              deriv     (i  ) - array of spatial derivatives of shape fun. *
 *              n         (  o) - normal vector                              *
 *              t         (  o) - tangent vector                             *
 *                                                                           *
 * Return     : TBool           - Alles ok?                                  *
 *                                                                           *
 * Revisions  : 18-12-13        - written by Maik Schenke                    *
 *                                                                           *
\*---------------------------------------------------------------------------*/

TBool   EdgeCalcVec(
PElem   elem,       /* reference on element             */
PEdge   edge,       /* reference on edge                */
TBool   refconf,    /* evaluation on reference config?  */
TCount  nodes,
TCoord  deriv[],
TCoord  n,          /* normal vector in global coords   */
TCoord  t)   /* tangent vector in global coords   */
{
  TValue        tl = 0;
  TCount        i;
//#ifdef NEVER
  if (refconf)
  {
    t[X] = edge->node[1]->ref[X] - edge->node[0]->ref[X];
    t[Y] = edge->node[1]->ref[Y] - edge->node[0]->ref[Y];
  }
  else
  {
    t[X] = edge->node[1]->act[X] - edge->node[0]->act[X];
    t[Y] = edge->node[1]->act[Y] - edge->node[0]->act[Y];
  }
//#endif
#ifdef NEVER // BUGGY
  /* compute tangent(s) on the element boundary */

  if (refconf) /* work on ref. conf */
  {
    for (i=0; i < nodes; i++)
    {
      /* tangent in element-local u-v plane */
      t[0] += deriv[i][0] * edge->node[i]->ref[0];
      t[1] += deriv[i][1] * edge->node[i]->ref[1];
    }
  }
  else /* work on act. conf */
  {
    for (i=0; i < nodes; i++)
    {
      /* tangent in element-local u-v plane */
      t[0] += deriv[i][0] * edge->node[i]->act[0];
      t[1] += deriv[i][1] * edge->node[i]->act[1];
    }
  }
#endif

  /* normalise tangent */

  tl  = SQRT(SQR(t[X]) + SQR(t[Y]));
  Assert((tl != MACHEPS),("EdgeCalcVec(): Tangent vector is ZERO.")); 

  for (i=0; i<DIM; i++)  
  {
       t[i] = t[i]/tl;
  }  

  /* compute normal vector */
  
  n[X] =  t[Y];
  n[Y] = -t[X];
/*
#ifdef EBUG
  printf("elem %d, edge %d:\n", elem->number, edge->number);
  printf("\t t [%f,%f]\n", t[X], t[Y]);
  printf("\t n [%f,%f]\n", n[X], n[Y]);
#endif
*/
  return TRUE;
}
#endif // DIM == 2

#if (DIM == 3)
/*---------------------------------------------------------------------------*\
 *                                                                           *
 * Name       : SurfCalcVec - computer normal and tangent on element surface *
 *                                                                           *
 *---------------------------------------------------------------------------*
 *                                                                           *
 * Parameter  : elem      (i  ) - element                                    *
 *              surf      (i  ) - element surf                               *
 *              refconf   (i  ) - work on reference configuration?           *
 *              nodes     (i  ) - number of FE nodes on edge                 *
 *              deriv     (i  ) - array of spatial derivatives of shape fun. *
 *              n         (  o) - normal vector                              *
 *              t1        (  o) - first tangent vector                       *
 *              t1        (  o) - second tangent vector                      *
 *                                                                           *
 * Return     : TBool           - Alles ok?                                  *
 *                                                                           *
 * Revisions  : 18-12-13        - written by Maik Schenke                    *
 *                                                                           *
\*---------------------------------------------------------------------------*/

TBool   SurfCalcVec(
PElem   elem,       /* reference on element             */
PSurf   surf,       /* reference on surf                */
TBool   refconf,    /* evaluation on reference config?  */
TCount  nodes,
TCoord  deriv[],
TCoord  n,          /* normal vector in global coords   */
TCoord  t1,
TCoord  t2)          /* tangent vector in global coords   */
{
//#ifdef NEVER
  TValue norm_n, norm_t1,norm_t2;
  if (refconf)
  {
    t1[X] = surf->node[1]->ref[X] - surf->node[0]->ref[X];
    t1[Y] = surf->node[1]->ref[Y] - surf->node[0]->ref[Y];
    t1[Z] = surf->node[1]->ref[Z] - surf->node[0]->ref[Z];

    t2[X] = surf->node[0]->ref[X] - surf->node[3]->ref[X];
    t2[Y] = surf->node[0]->ref[Y] - surf->node[3]->ref[Y];
    t2[Z] = surf->node[0]->ref[Z] - surf->node[3]->ref[Z];
/*
    t1[X] = surf->node[3]->ref[X] - surf->node[0]->ref[X];
    t1[Y] = surf->node[3]->ref[Y] - surf->node[0]->ref[Y];
    t1[Z] = surf->node[3]->ref[Z] - surf->node[0]->ref[Z];

    t2[X] = surf->node[1]->ref[X] - surf->node[0]->ref[X];
    t2[Y] = surf->node[1]->ref[Y] - surf->node[0]->ref[Y];
    t2[Z] = surf->node[1]->ref[Z] - surf->node[0]->ref[Z];
*/
  }
  else
  {
    t1[X] = surf->node[1]->ref[X] - surf->node[0]->ref[X];
    t1[Y] = surf->node[1]->ref[Y] - surf->node[0]->ref[Y];
    t1[Z] = surf->node[1]->ref[Z] - surf->node[0]->ref[Z];

    t2[X] = surf->node[0]->ref[X] - surf->node[3]->ref[X];
    t2[Y] = surf->node[0]->ref[Y] - surf->node[3]->ref[Y];
    t2[Z] = surf->node[0]->ref[Z] - surf->node[3]->ref[Z];
/*
    t1[X] = surf->node[3]->act[X] - surf->node[0]->act[X];
    t1[Y] = surf->node[3]->act[Y] - surf->node[0]->act[Y];
    t1[Z] = surf->node[3]->act[Z] - surf->node[0]->act[Z];  

    t2[X] = surf->node[1]->act[X] - surf->node[0]->act[X];
    t2[Y] = surf->node[1]->act[Y] - surf->node[0]->act[Y];
    t2[Z] = surf->node[1]->act[Z] - surf->node[0]->act[Z];
*/
  }
  
  /*___ Normalenvektor aus Kreuzprodukt + NV normieren ______________________*/

  n[X] = t1[Y]*t2[Z] - t1[Z]*t2[Y];
  n[Y] = t1[Z]*t2[X] - t1[X]*t2[Z];
  n[Z] = t1[X]*t2[Y] - t1[Y]*t2[X];
  
  norm_n = SQRT(SQR(n[Y])+SQR(n[X])+SQR(n[Z]));
  norm_t1 = SQRT(SQR(t1[Y])+SQR(t1[X])+SQR(t1[Z]));
  norm_t2 = SQRT(SQR(t2[Y])+SQR(t2[X])+SQR(t2[Z]));
  
    n[X] /= norm_n;
    n[Y] /= norm_n;
    n[Z] /= norm_n;

    t1[X] /= norm_t1;
    t1[Y] /= norm_t1;
    t1[Z] /= norm_t1;

    t2[X] /= norm_t2;
    t2[Y] /= norm_t2;
    t2[Z] /= norm_t2;
//#endif
#ifdef NEVER
/* ist irgendwie buggy */
  TValue    t1l = 0;
  TValue    t2l = 0;
  TCount    i = 0;
  TBool     ok = TRUE;

  /* compute tangent(s) on the element boundary */

  if (refconf) /* work on ref. conf */
  {
    for (i=0; i < nodes; i++)
    {
      /* tangent in element-local u-w plane */
      t1[0] += deriv[i][0] * surf->node[i]->ref[0]; 
      t1[2] += deriv[i][2] * surf->node[i]->ref[2];
      
      /* tangent in element-local v-w plane */
      t2[1] += deriv[i][1] *  surf->node[i]->ref[1];
      t2[2] += deriv[i][2] *  surf->node[i]->ref[2];
    }
  }
  else /* work on act. conf */
  {
    for (i=0; i < nodes; i++)
    {
      /* tangent in element-local u-w plane */
      t1[0] += deriv[i][0] * surf->node[i]->act[0]; 
      t1[2] += deriv[i][2] * surf->node[i]->act[2];
      
      /* tangent in element-local v-w plane */
      t2[1] += deriv[i][1] *  surf->node[i]->act[1];
      t2[2] += deriv[i][2] *  surf->node[i]->act[2];
      
    }
  }
  
  /* normalised tangents */

  t1l  = SQRT(SQR(t1[X]) + SQR(t1[Y]) + SQR(t1[Z]));
  t2l  = SQRT(SQR(t2[X]) + SQR(t2[Y]) + SQR(t2[Z]));
  
  Assert((t1l != MACHEPS),("SurfCalcVec(): tangent vector 1 is ZERO.")); 
  Assert((t2l != MACHEPS),("SurfCalcVec(): Tangent vector 2 is ZERO.")); 
  
  for (i=0; i<DIM; i++)  
  {
       t1[i] = t1[i]/t1l;
       t2[i] = t2[i]/t2l;
  }  

  /* compute normal vector via cross product */

  n[X] = t1[Y]*t2[Z] - t1[Z]*t2[Y];
  n[Y] = t1[Z]*t2[X] - t1[X]*t2[Z];
  n[Z] = t1[X]*t2[Y] - t1[Y]*t2[X];

  //Fatal(("BoundCalcVector(): 3d normal not implemented! Use BoundCalcNormal() instead."));
#endif  
/*
#ifdef EBUG
  printf("elem %d, surf %d:\n", elem->number, surf->number);
  printf("\t t1 [%f,%f,%f]\n", t1[X], t1[Y], t1[Z]);
  printf("\t t2 [%f,%f,%f]\n", t2[X], t2[Y], t2[Z]);
  printf("\t n [%f,%f,%f]\n", n[X], n[Y], n[Z]);
#endif
*/
  return TRUE;
}
#endif // DIM == 3

#if	(DIM==3)

/*---------------------------------------------------------------------------*\
*									     *
 *									     *
 * Name       : BoundCalcNormal - Berechne Normalenvektor auf Oberflaeche    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : surf	  (i  ) - Oberflaeche				     *
 *		n	  (  o) - Normalenvektor			     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 17-01-01	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundCalcNormal(
PSurf		surf,
TCoord		n)
{
  TCoord	a, b;
  TValue	norm, scalar_product=0.0;
  TIndex	i;
  PNode		interior_node;
  TBool		found;
  
  /*___ Vektoren fuer Kreuzpodukt ___________________________________________*/
  // TERES /* war frueher mal ref[X,...] */
  
  a[X] = surf->node[1]->act[X] - surf->node[0]->act[X];
  a[Y] = surf->node[1]->act[Y] - surf->node[0]->act[Y];
  a[Z] = surf->node[1]->act[Z] - surf->node[0]->act[Z];

  b[X] = surf->node[2]->act[X] - surf->node[0]->act[X];
  b[Y] = surf->node[2]->act[Y] - surf->node[0]->act[Y];
  b[Z] = surf->node[2]->act[Z] - surf->node[0]->act[Z];

  /*___ Normalenvektor aus Kreuzprodukt + NV normieren ______________________*/

  n[X] = a[Y]*b[Z] - a[Z]*b[Y];
  n[Y] = a[Z]*b[X] - a[X]*b[Z];
  n[Z] = a[X]*b[Y] - a[Y]*b[X];

  norm = SQRT(SQR(n[Y])+SQR(n[X])+SQR(n[Z]));

  if (norm > MACHEPS)
  {
    n[X] /= norm;
    n[Y] /= norm;
    n[Z] /= norm;
  }
  else
  {
    Warning(("Norm des Einheitsvektors ist gleich Null"));
    return FALSE;
  }

  /*___ Richtiges Vorzeichen des NV ermitteln (aus Element heraus) __________*/

  for (i=0; i<surf->elem[0]->nodes; i++)
  {
    interior_node = surf->elem[0]->node[i];
    
    found = TRUE;
    SurfNodeEACH(surf, node)
      if (interior_node == node)
        found = FALSE;
    SurfNodeNEXT
    
    if (found)
      break;
  }
  
  if (!found)
  {
    Warning(("Fehler bei Berechnung des Normalenvektors"));
    return FALSE;
  }
  else
  {
  // TERES /* war frueher mal ref[X,...] */
    a[X] = surf->node[0]->act[X] - interior_node->act[X];
    a[Y] = surf->node[0]->act[Y] - interior_node->act[Y];
    a[Z] = surf->node[0]->act[Z] - interior_node->act[Z];
    
    for (i=0; i<DIM; i++)
      scalar_product += n[i]*a[i];
  }
  if (scalar_product < 0.0)
  {
    for (i=0; i<DIM; i++)
      n[i] *= -1.0;    
  }

  return TRUE;
}

#endif	/* DIM==3 */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundPartResize - Randstueck anlegen/vergroessern	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : boundary  (i  ) - Randbeschreibung			     *
 *		part	  (i  ) - Randstueck				     *
 *		verts	  (i  ) - neue Anzahl Randpunkte		     *
 *									     *
 * Return     : PBoundaryPart	- neues/vergroessertes Randstueck	     *
 *									     *
 * Revisions  : 13-05-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PBoundaryPart	BoundPartResize(
PBoundary	boundary,
PBoundaryPart	part,
TCount		verts)
{
  if (part == NULL)
  {
    AllocNew(part, TBoundaryPart, 1);

    part->parent = boundary;
    part->mark	 = 0;
    part->verts  = verts;

#if	(DIM==2)

    AllocNew(part->vert, TIndex, verts);

    part->spline = SplineNew(verts);

#endif	/* DIM==2 */
  }
  else
  {
    part->parent = boundary;
    part->verts  = verts;

#if	(DIM==2)

    Allocate(part->vert, TIndex, verts);

    part->spline = SplineResize(part->spline, verts);

#endif	/* DIM==2 */
  }

  return part;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundPartDoFree - Randstueck freigeben			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : part	  (i  ) - Randstueck				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 13-05-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		BoundPartDoFree(
PBoundaryPart	part)
{
  if (part != NULL)
  {
    SplineFree(part->spline);
    Free(part->vert);
    Free(part);
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundPartProject- Knoten auf den Rand projizieren	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : part	  (i  ) - Randstueck				     *
 *		node	  (i/o) - Knoten				     *
 *		s	  (  o) - Randparameter s			     *
 *									     *
 * Return     : TBool		- Projektion ok?			     *
 *									     *
 * Revisions  : 24-02-97	- written by Peter Ellsiepen		     *
 *		07-03-97	- P.E.: Float-Cast der Knoten-Koordinaten    *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundPartProject(
PBoundaryPart	part,
PNode		node,
real	       *s)
{
  TBool		ok = TRUE;
  real		x, y;
  TValue	xdiff, ydiff;

  x = (real)NodeRefX(node);			/* Auf float abgeschnittene  */
  y = (real)NodeRefY(node);			/* Koordinaten des Knotens   */

  if (part->spline->n > 2)			/* Gekruemmte Randkurve?     */
  {
    ok = SplineProject(part->spline, &x, &y, s);
    if (ok)
    {
      NodeRefX(node) = NodePosX(node) = x;
      NodeRefY(node) = NodePosY(node) = y;
    }
  }
  else						/* Geradenstueck!	     */
  {
    xdiff = part->spline->x[1] - part->spline->x[0];
    ydiff = part->spline->y[1] - part->spline->y[0];

    if (FABS(xdiff) > FABS(ydiff))
    {
      if (FABS(xdiff) < MACHEPS)
	ok = FALSE;
      else
	*s = (real)((x - part->spline->x[0]) / xdiff);
    }
    else
    {
      if (FABS(ydiff) < MACHEPS)
	ok = FALSE;
      else
	*s = (real)((y - part->spline->y[0]) / ydiff);
    }
  }

  ok = ok && (*s >= ZERO-BOUNDTOL && *s <= ONE+BOUNDTOL);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryResize	- Randbeschreibung anlegen/vergroessern      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : boundary  (i  ) - Randbeschreibung			     *
 *		verts	  (i  ) - neue Anzahl Randpunkte		     *
 *		parts	  (i  ) - neue Anzahl Randstuecke		     *
 *		holes	  (i  ) - neue Anzahl Loecher			     *
 *		attrs	  (i  ) - neue Anzahl Attribute			     *
 *		areas	  (i  ) - neue Anzahl Gebiete			     *
 *									     *
 * Return     : PBoundary	- neue/vergroesserte Randbeschreibung	     *
 *									     *
 * Revisions  : 13-05-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PBoundary	BoundaryResize(
PBoundary	boundary,
TCount		verts,
TCount		parts,
TCount		holes,
TCount		attrs,
TCount		areas)
{
  if (boundary == NULL)
  {
    AllocNew(boundary, TBoundary, 1);

    boundary->verts = verts;
    if (verts > 0)
    {
      AllocNew(boundary->vx  , TValue	    , verts);
      AllocNew(boundary->vy  , TValue	    , verts);
    }

    boundary->parts = parts;
    if (parts > 0)
    {
      AllocNew(boundary->part, PBoundaryPart, parts);
    }

    boundary->holes = holes;
    if (holes > 0)
    {
      AllocNew(boundary->hx  , TValue	    , holes);
      AllocNew(boundary->hy  , TValue	    , holes);
    }

    boundary->attrs = attrs;
    if (attrs > 0)
    {
      AllocNew(boundary->as  , TShapeType   , attrs);
      AllocNew(boundary->ap  , TPhysType    , attrs);
      AllocNew(boundary->am  , TIndex	    , attrs);
    }

    boundary->areas = areas;
    if (areas > 0)
    {
      AllocNew(boundary->ax  , TValue	    , areas);
      AllocNew(boundary->ay  , TValue	    , areas);
      AllocNew(boundary->aa  , TIndex	    , areas);
      AllocNew(boundary->ac  , TValue	    , areas);
    }
  }
  else
  {
    if (boundary->verts != verts)
    {
      boundary->verts = verts;
      Allocate(boundary->vx  , TValue	    , verts);
      Allocate(boundary->vy  , TValue	    , verts);
    }

    if (boundary->parts != parts)
    {
      TCount	old_parts = boundary->parts;
      TIndex	p;

      boundary->parts = parts;
      Allocate(boundary->part, PBoundaryPart, parts);

      for (p=old_parts ; p<parts ; p++)
	boundary->part[p] = NULL;
    }

    if (boundary->holes != holes)
    {
      boundary->holes = holes;
      Allocate(boundary->hx  , TValue	    , holes);
      Allocate(boundary->hy  , TValue	    , holes);
    }

    if (boundary->attrs != attrs)
    {
      boundary->attrs = attrs;
      Allocate(boundary->as  , TShapeType   , attrs);
      Allocate(boundary->ap  , TPhysType    , attrs);
      Allocate(boundary->am  , TIndex	    , attrs);
    }

    if (boundary->areas != areas)
    {
      boundary->areas = areas;
      Allocate(boundary->ax  , TValue	    , areas);
      Allocate(boundary->ay  , TValue	    , areas);
      Allocate(boundary->aa  , TIndex	    , areas);
      Allocate(boundary->ac  , TValue	    , areas);
    }
  }

  return boundary;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryDoFree	- Randbeschreibung freigeben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : boundary  (i  ) - Randbeschreibung			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 13-05-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		BoundaryDoFree(
PBoundary	boundary)
{
  PBoundaryPart part;
  TIndex	p;

  if (boundary != NULL)
  {
    Free(boundary->vx);
    Free(boundary->vy);

    for (p=0 ; p<boundary->parts ; p++)
      if ((part = boundary->part[p]) != NULL)
	BoundPartFree(part);

    Free(boundary->part);

    Free(boundary->hx);
    Free(boundary->hy);

    Free(boundary->as);
    Free(boundary->ap);
    Free(boundary->am);

    Free(boundary->ax);
    Free(boundary->ay);
    Free(boundary->aa);
    Free(boundary->ac);

    Free(boundary);
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryPartAdd - Randstueck an Randbeschreibung anfuegen    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : boundary  (i  ) - Randbeschreibung			     *
 *		mark	  (i  ) - Randstueck-Markierung			     *
 *		verts	  (i  ) - Anzahl Randpunkte			     *
 *									     *
 * Return     : PBoundaryPart	- neues Randstueck			     *
 *									     *
 * Revisions  : 13-05-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PBoundaryPart	BoundaryPartAdd(
PBoundary	boundary,
TIndex		mark,
TCount		verts)
{
  PBoundaryPart part;

  /*___ Neues Randstueck holen ______________________________________________*/

  part = BoundPartNew(boundary, verts);

  part->mark  = mark;
  part->bound = TRUE;

  /*___ Freier Platz fuer Randstueck? Sonst erst vergroessern _______________*/

  if (mark <= boundary->parts)
  {
    AssertFatal((boundary->part[mark-1] == NULL),
		("Randstueck %d: doppelte Eintragung", mark));
    boundary->part[mark-1] = part;
  }
  else
  {
    boundary = BoundaryResize(boundary,
			      boundary->verts,
			      boundary->parts + 1,
			      boundary->holes,
			      boundary->attrs,
			      boundary->areas);

    boundary->part[mark-1] = part;
  }

  return part;
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryCondAdd - Randbedingungs-Funktionen eintragen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mark	  (i  ) - Randstueck-Markierung			     *
 *		dof	  (i  ) - Nummer des Element-Freiheitsgrads	     *
 *		dbc	  (i  ) - Dirichlet-Randbedingung ("d"isplacement)   *
 *		fbc	  (i  ) - Neumann-Randbedingung ("f"orce)	     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		BoundaryCondAdd(
TIndex		mark,
TIndex		dof,
FBoundaryCond	dbc,
FBoundaryCond	fbc)
{
  PBoundaryCond bc;
  TCount	bcs;
  TIndex	i;

  /*___ RBen fuer Randstueck 'mark' holen ___________________________________*/

  Return((mark < MAX_PARTS),
	 ("Zu viele Randstuecke, MAX_PARTS vergroessern"), /**/);

  bc  = &bcond[mark];
  bcs = bc->bcs;

  /*___ Feld der RB evtl. vergroessern ______________________________________*/

  if (dof >= bcs)
  {
    bc->bcs = dof+1;
    Allocate(bc->dbc, FBoundaryCond, bc->bcs);
    Allocate(bc->fbc, FBoundaryCond, bc->bcs);

    for (i=bcs ; i<bc->bcs ; i++)	/* Neue BCs initialisieren (NULL)    */
    {
      bc->dbc[i] = NULL;
      bc->fbc[i] = NULL;
    }
  }

  /*___ RB-Funktionen eintragen _____________________________________________*/

  bc->dbc[dof] = dbc;
  bc->fbc[dof] = fbc;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryCondGet - Randbedingungs-Funktion erfragen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mark	  (i  ) - Randstueck-Markierung			     *
 *		dof	  (i  ) - Nummer des Element-Freiheitsgrads	     *
 *		dbc	  (  o) - Dirichlet-Randbedingung ("d"isplacement)   *
 *		fbc	  (  o) - Neumann-Randbedingung ("f"orce)	     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 03-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundaryCondGet(
TIndex		mark,
TIndex		dof,
FBoundaryCond  *dbc,
FBoundaryCond  *fbc)
{
  PBoundaryCond bc;

  *dbc = NULL;
  *fbc = NULL;

  /*___ RBen fuer Randstueck 'mark' holen ___________________________________*/

  Return((mark < MAX_PARTS),
	 ("Zu viele Randstuecke, MAX_PARTS vergroessern"), FALSE);

  bc = &bcond[mark];

  /*___ Randbedingungs-Funktion vorhanden? __________________________________*/

  if (dof >= bc->bcs)
    return FALSE;

  /*___ Randbedingungs-Funktionen zurueckgeben ______________________________*/

  *dbc =bc->dbc[dof];
  *fbc =bc->fbc[dof];

  return TRUE;
}

#if	(DIM==2)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryCondEval- Knoten-Randbedingungen berechnen (2-d)     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		t	  (i  ) - Zeitpunkt				     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 01-09-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundaryCondEval(	/* --- 2-d --------------------------*/
PNode		node,
TValue		t)
{
  static __thread TCount warn = 0;		/* Anzahl Warnungs-Meldungen?	     */
  TBool		ok   = TRUE;		/* Alles klar?			     */
  PElem		elem;			/* Randelement			     */
  PBoundaryPart part;			/* Randstueck			     */
  TCount	nodes;			/* Anzahl  Randknoten		     */
  TCount	node_dofs;		/* Randfreiheitsgrade		     */
  TIndex	this_node;		/* Index von "node" an diesem Randel.*/
  TIndex	d;			/* Freiheitsgrad-Index		     */
  FBoundaryCond dbc;			/* Dirichlet-Randbedingungs-Funktion */
  FBoundaryCond fbc;			/* Neumann  -Randbedingungs-Funktion */
  TValue	s;			/* Randparameter		     */
  TCoord	n;			/* Normalenvektor		     */
  TIndex	flag;			/* Auswertung Wert/Ableitung	     */
  TValue	u  [MAX_DOFS];		/* Freiheitsgrad-Werte		     */
  TCount	dofs;			/* Anzahl  Koppel-DOFs (n. benutzt)  */
  TIndex	idx[MAX_DOFS];		/* Indizes Koppel-DOFs (n. benutzt)  */
  TValue	val[MAX_DOFS];		/* Wert der RB			     */
  PQuadrature	gauss;			/* Randquadraturformel		     */
  TCoord	global;			/* Globale Position des Gauss-Punkts */
  TValue	value[MAX_VALUES];	/* Rand-Basisfunktionswerte	     */
  TCoord	deriv[MAX_VALUES];	/* Rand-Ableitungswerte (dummy)      */
  TValue	norm;			/* Norm in Substitution ||d(x,y)/du||*/
  TValue	sg;			/* Randparameter  am Gauss-Punkt     */
  TCoord	ng;			/* Normalenvektor am Gauss-Punkt     */
  TValue	ug[MAX_DOFS];		/* Freiheitsgrade am Gauss-Punkt     */
  TCount	geomb_nodes, trial_nodes, testb_nodes, dof_nodes;
  PValue	geomb_value, trial_value, testb_value, dof_value;
  TIndex	i, j, q;		/* Schleifenzaehler		     */
  
#if (DIM==2)
  /*___ HACK: Knotenkoordinaten werden in val-Feld uebergeben _______________*/

  val[X] = node->ref[X];
  val[Y] = node->ref[Y];

  /*___ HACK: Knoten-Index mit uebergeben ___________________________________*/

  idx[0] = node->global;
#endif	/* DIM */

  /*___ Setze Default-Randbedingung (frei) fuer Fehler-Faelle _______________*/

  NodeDofEACH(node, dof)
    {
    DofType(dof)   = DT_None;
    DofAssign(dof) = ZERO;
    DofDeriv(dof)  = ZERO;
    }
  NodeDofNEXT

  /*___ Alle Kanten durchgehen (d.h. Integration ueber alle Randelemente) ___*/

  NodeEdgeEACH(node, edge)

    /*___ Ist die Kante am Rand? ____________________________________________*/

    if (edge->mark != 0)
    {
      /*___ Hole Randelement ________________________________________________*/

      elem = edge->elem[0];

      AssertFatal((elem != NULL),
		  ("Kante %d (Randstueck %d): Element fehlt",
		   EdgeNumber(edge), edge->mark));

//      if (edge->elem[1] != NULL)
//      {
//	warn++;
//	if (warn <= 5)
//	{
//	  Warning(("Kante %d (Randstueck %d) liegt nicht am Rand\n\t\t\t"
//		   "(Fehler in GEOMETRY-Datei? Innere Spline-Kante?)\n\t\t\t"
//		   "==> Randbedingung wird im folgenden ignoriert!",
//		   EdgeNumber(edge), edge->mark));
//	}
//	else
//	{
//	  if (warn == 6)
//	    Warning(("Weitere \"Kante nicht am Rand\"-Warnungen in Log"));
//	  Message(("Kante %d (Randstueck %d) liegt nicht am Rand\n\t\t\t"
//		   "(Fehler in GEOMETRY-Datei? Innere Spline-Kante?)\n\t\t\t"
//		   "==> Randbedingung wird im folgenden ignoriert!",
//		   EdgeNumber(edge), edge->mark));
//	}
//	//in 3d wurde das auch hier auch auskommentiert um innere randbedingungen zu ermöglichen 
//	//edge->mark = 0;
//	//NodeEdgeSKIP
//      }

      /*___ Hole das zugehoerige Randstueck _________________________________*/

      Return((edge->mark <= boundary_->parts),
	     ("Randstueck %d existiert nicht", edge->mark), FALSE);

      part = boundary_->part[edge->mark - 1];

      /*___ Finde den eigenen Knoten-Index innerhalb der Kante ______________*/

      nodes = (edge->node[2] == NULL ? 2 : 3);

      if      (edge->node[0] == node)
	this_node = 0;
      else if (edge->node[1] == node)
	this_node = 1;
      else if (edge->node[2] == node)
	this_node = 2;
      else
	Fatal(("Interner Fehler: Knoten %d liegt nicht auf Kante %d",
	       NodeGlobal(node), EdgeNumber(edge)));

      node_dofs = NodeDofs(node);

      /*___ Berechne den Normalenvektor am Knoten ___________________________*/

      s = edge->s[this_node];
      if (!BoundCalcNormal(part, s, n))
	return FALSE;

      /*___ Alle Freiheitsgrade durchgehen __________________________________*/

      d = 0;
      NodeDofEACH(node, dof)

	/*___ Hole Randbedingungen; weiter nur wenn vorhanden _______________*/

	if (BoundaryCondGet(part->mark, d, &dbc, &fbc))
	{
	  /*___ Pruefe RB-Funktionen ________________________________________*/

	  if (dbc != NULL && fbc != NULL)
	  {
	    Message(("Gleichzeitig DRB und NRB an Randstueck %d, DOF %d",
		     part->mark, d));
	  }

	  /*-----------------------------------------------------------------*\
	   * Dirichlet-Randbedingung: Einfach am Knoten auswerten	     *
	  \*-----------------------------------------------------------------*/

	  else if (dbc != NULL)
	  {
	    /*___ Kopiere den Vektor der Freiheitsgrade _____________________*/

	    for (i=0 ; i<node_dofs ; i++)
	      u[i] = NodeGetDofValue(node, i);

	    /*___ Werte DRB aus _____________________________________________*/

	    flag = 1;
	    if (!dbc(t, s, u, n, flag, &dofs, idx, val))
	    {
	      Warning(("Fehler beim Auswerten der DRB an Knoten %d, DOF %d",
			NodeGlobal(node), d));
	    }
	    else
	    {
	      DofType(dof)   = DT_U;
	      DofAssign(dof) = val[0];

	      /*___ Werte Zeitableitung der DRB aus _________________________*/

	      flag = 2;
	      if (!dbc(t, s, u, n, flag, &dofs, idx, val))
	      {
		Warning(("Fehler beim Auswerten der DRB an Knoten %d, DOF %d",
			  NodeGlobal(node), d));
	      }
	      else
		DofDeriv(dof) = val[0];
	    }
	  }

	  /*-----------------------------------------------------------------*\
	   * Neumann-Randbedingung: Ueber das Randelement integrieren	     *
	  \*-----------------------------------------------------------------*/

	  else if (fbc != NULL			/* Neumann-RB vorhanden?     */
		&& DofType(dof) != DT_U)	/* Dirichlet-RB geht vor!    */
	  {
	    DofType(dof) = DT_F;

	    /*___ Setze Zeiger in das Feld 'value' + Anzahlen _______________*/

	    geomb_nodes = BoundTrialNodes(elem->shape, 0);
	    geomb_value = BoundTrialValue(elem, value, 0);

	    trial_nodes = BoundTrialNodes(elem->shape, d);
	    trial_value = BoundTrialValue(elem, value, d);

	    testb_nodes = BoundTestNodes(elem->shape, d);
	    testb_value = BoundTestValue(elem, value, d);

	    Assert((nodes == geomb_nodes),
		   ("Rand-Knotenzahl ist inkonsistent in Element %d",
		     elem->number));

	    /*___ Hole Rand-Quadraturformel _________________________________*/

	    gauss = ShapeBound(elem->shape);	/* Rand-Quadraturformel      */

	    Assert((   gauss != NULL	&& geomb_nodes != 0
		    && trial_nodes != 0 && testb_nodes != 0),
		     ("Rand-Ansatz falsch bei Knoten %d, DOF %d, Element %d",
		     NodeGlobal(node), d, elem->number));

	    /*___ Fuehre Quadratur ueber alle Gauss-Punkte aus ______________*/

	    for (q=0 ; ok && q<gauss->count ; q++)
	    {
	      /*___ Werte Rand-Basisfunktionen am Gauss-Punkt aus ___________*/

	      ok = BoundEval(elem, TRUE, edge->node,
			     gauss->point[q].local,
			     global, &norm, &nodes, value, deriv);

	      /*___ Berechne den Randparameter s am Gauss-Punkt _____________*/

	      sg = ZERO;
	      for (i=0 ; i<nodes ; i++)
		sg += geomb_value[i] * edge->s[i];

	      /*___ Berechne den Normalenvektor am Gauss-Punkt ______________*/

	      if (!BoundCalcNormal(part, sg, ng))
		return FALSE;

	      /*___ Berechne den Vektor der Freiheitsgrade am Gauss-Punkt ___*/

	      for (i=0 ; i<node_dofs ; i++)
	      {
		dof_nodes = BoundTrialNodes(elem->shape, i);
		dof_value = BoundTrialValue(elem, value, i);

		ug[i] = ZERO;
		for (j=0 ; j<dof_nodes ; j++)
		  ug[i] += dof_value[j] * NodeGetDofValue(edge->node[j], i);
	      }

	      /*___ Werte die Randfunktion aus ______________________________*/

	      flag = 1;
	      if (!fbc(t, sg, ug, ng, flag, &dofs, idx, val))
	      {
		Warning(("Fehler beim Auswerten der NRB in Element %d, DOF %d",
			  elem->number, d));
		break;
	      }

	      /*___ Berechne das Randintegral _______________________________*/

	      DofAssign(dof) += val[0] * testb_value[this_node]
				       * norm * gauss->point[q].weight;

	      /*___ Werte die Zeitableitung aus _____________________________*/

	      flag = 2;
	      if (!fbc(t, sg, ug, ng, flag, &dofs, idx, val))
	      {
		Warning(("Fehler beim Auswerten der NRB in Element %d, DOF %d",
			  elem->number, d));
		break;
	      }

	      /*___ Berechne das Randintegral _______________________________*/

	      DofDeriv(dof) += val[0] * testb_value[this_node]
				      * norm * gauss->point[q].weight;

	    }
	  }
	}

	DofDelta(dof) = DofAssign(dof);		/* Inkrement gleich Vorgabe  */
	d++;					/* Naechster DOF	     */

	if (!ok) break;
      NodeDofNEXT
    }

    if (!ok) break;
  NodeEdgeNEXT

  return ok;
}

#endif	/* DIM==2 */

#if	(DIM==3)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryCondEval- Knoten-Randbedingungen berechnen (3-d)     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		t	  (i  ) - Zeitpunkt				     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 06-02-98	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundaryCondEval(	/* --- 3-d --------------------------*/
PNode		node,
TValue		t)
{
  static __thread TCount warn = 0;		/* Anzahl Warnungs-Meldungen?	     */
  TBool		ok   = TRUE;		/* Alles klar?			     */
  PElem		elem;			/* Randelement			     */
  PBoundaryPart part;			/* Randstueck			     */
  TCount	nodes;			/* Anzahl  Randknoten		     */
  TCount	node_dofs;		/* Randfreiheitsgrade		     */
  TIndex	this_node = -1;		/* Index von "node" an diesem Randel.*/
  TIndex	d;			/* Freiheitsgrad-Index		     */
  FBoundaryCond dbc;			/* Dirichlet-Randbedingungs-Funktion */
  FBoundaryCond fbc;			/* Neumann  -Randbedingungs-Funktion */
  TValue	s = ZERO;		/* Randparameter		     */
  TCoord	n;			/* Normalenvektor		     */
  TIndex	flag;			/* Auswertung Wert/Ableitung	     */
  TValue	u  [MAX_DOFS];		/* Freiheitsgrad-Werte		     */
  TCount	dofs;			/* Anzahl  Koppel-DOFs (n. benutzt)  */
  TIndex	idx[MAX_DOFS];		/* Indizes Koppel-DOFs (n. benutzt)  */
  TValue	val[MAX_DOFS];		/* Wert der RB			     */
  PQuadrature	gauss;			/* Randquadraturformel		     */
  TCoord	global;			/* Globale Position des Gauss-Punkts */
  TValue	value[MAX_VALUES];	/* Rand-Basisfunktionswerte	     */
  TCoord	deriv[MAX_VALUES];	/* Rand-Ableitungswerte (dummy)      */
  TValue	det;			/* Jacobi-Determinante		     */
#if (DIM==2)
  TValue	sg = ZERO;		/* Randparameter  am Gauss-Punkt     */
#endif	/* DIM */
  TCoord	ng;			/* Normalenvektor am Gauss-Punkt     */
  TValue	ug[MAX_DOFS];		/* Freiheitsgrade am Gauss-Punkt     */
  TCount	geomb_nodes, trial_nodes, testb_nodes, dof_nodes;
  PValue	geomb_value, trial_value, testb_value, dof_value;
  TIndex	i, j, q;		/* Schleifenzaehler		     */

  /*___ Knoten-Index mit uebergeben ..... ;-)) ______________________________*/

  idx[0] = node->global;

  /*___ Setze Default-Randbedingung (frei) fuer Fehler-Faelle _______________*/

  NodeDofEACH(node, dof)
    {
    DofType(dof)   = DT_None;
    DofAssign(dof) = ZERO;
    DofDeriv(dof)  = ZERO;
    }
  NodeDofNEXT

  /*___ Alle Flaechen durchgehen (d.h. Integration ueber alle Randelemente) _*/

  NodeSurfEACH(node, surf)

    /*___ Ist die Kante am Rand? ____________________________________________*/

    if (surf->mark != 0)
    {
      /*___ Hole Randelement ________________________________________________*/

      elem = surf->elem[0];

      AssertFatal((elem != NULL),
		  ("Flaeche %d (Randstueck %d): Element fehlt",
		   SurfNumber(surf), surf->mark));

#ifdef	EBUG
      if (surf->elem[1] != NULL)
      {
		warn++;
		if (warn <= 5)
		{
				Warning(("Flaeche %d (Randstueck %d) liegt nicht am Rand\n\t\t\t"
				"(Fehler in den Eingabedaten?)\n\t\t\t",
				SurfNumber(surf), surf->mark));
		}
		else
		{
		if (warn == 6)
				Warning(("Weitere \"Flaeche nicht am Rand\"-Warnungen in Log"));
				Message(("Flaeche %d (Randstueck %d) liegt nicht am Rand\n\t\t\t"
				"(Fehler in den Eingabedaten?)\n\t\t\t",
				SurfNumber(surf), surf->mark));
		}
		//surf->mark = 0;   /* Interne Raender sind jetzt zulaessig (fuer aniso) */
		//NodeEdgeSKIP
      }
#endif	/* EBUG */

      /*___ Hole das zugehoerige Randstueck _________________________________*/

      Return((surf->mark <= boundary_->parts),
	     ("Randstueck %d existiert nicht", surf->mark), FALSE);

      part = boundary_->part[surf->mark - 1];

      nodes = BoundTrialNodes(elem->shape, 0);

      node_dofs = NodeDofs(node);

      /*___ Finde den eigenen Knoten-Index innerhalb der Flaeche ____________*/

      for (i=0 ; i<nodes ; i++)
      {
	if (surf->node[i] == node)
	{
	  this_node = i;
	  break;
	}
      }

      if (this_node < 0)
	Fatal(("Interner Fehler: Knoten %d liegt nicht auf Oberflaeche %d",
	       NodeGlobal(node), SurfNumber(surf)));

      /*___ Berechne den Normalenvektor am Knoten ___________________________*/

      if (!BoundCalcNormal(surf, n))
	return FALSE;

      /*___ Alle Freiheitsgrade durchgehen __________________________________*/

      d = 0;
      NodeDofEACH(node, dof)

	/*___ Hole Randbedingungen; weiter nur wenn vorhanden _______________*/

	if (BoundaryCondGet(part->mark, d, &dbc, &fbc))
	{
	  /*___ Pruefe RB-Funktionen ________________________________________*/

	  if (dbc != NULL && fbc != NULL)
	  {
	    Message(("Gleichzeitig DRB und NRB an Randstueck %d, DOF %d",
		     part->mark, d));
	  }

	  /*-----------------------------------------------------------------*\
	   * Dirichlet-Randbedingung: Einfach am Knoten auswerten	     *
	  \*-----------------------------------------------------------------*/

	  else if (dbc != NULL)
	  {
	    /*___ Kopiere den Vektor der Freiheitsgrade _____________________*/

	    for (i=0 ; i<node_dofs ; i++)
	      u[i] = NodeGetDofValue(node, i);

	    /*___ Werte DRB aus _____________________________________________*/

	    flag = 1;
#if (DIM==2)
	    if (!dbc(t, s, u, n, flag, &dofs, idx, val))
	    {
	      Warning(("Fehler beim Auswerten der DRB an Knoten %d, DOF %d",
			NodeGlobal(node), d));
	    }
	    else
#elif (DIM==3)
	    if (dbc(t, node->ref, u, n, flag, &dofs, idx, val))
#endif	/* DIM */
	    {
	      DofType(dof)   = DT_U;
	      DofAssign(dof) = val[0];

	      /*___ Werte Zeitableitung der DRB aus _________________________*/

	      flag = 2;
#if (DIM==2)
	      if (!dbc(t, s, u, n, flag, &dofs, idx, val))
#elif (DIM==3)
	      if (!dbc(t, node->ref, u, n, flag, &dofs, idx, val))
#endif	/* DIM */
	      {
		Warning(("Fehler beim Auswerten der DRB an Knoten %d, DOF %d",
			  NodeGlobal(node), d));
	      }
	      else
		DofDeriv(dof) = val[0];
	    }
	  }

	  /*-----------------------------------------------------------------*\
	   * Neumann-Randbedingung: Ueber das Randelement integrieren	     *
	  \*-----------------------------------------------------------------*/

	  else if (fbc != NULL			/* Neumann-RB vorhanden?     */
		&& DofType(dof) != DT_U)	/* Dirichlet-RB geht vor!    */
	  {
	    DofType(dof) = DT_F;

	    /*___ Setze Zeiger in das Feld 'value' + Anzahlen _______________*/

	    geomb_nodes = BoundTrialNodes(elem->shape, 0);
	    geomb_value = BoundTrialValue(elem, value, 0);

	    trial_nodes = BoundTrialNodes(elem->shape, d);
	    trial_value = BoundTrialValue(elem, value, d);

	    testb_nodes = BoundTestNodes(elem->shape, d);
	    testb_value = BoundTestValue(elem, value, d);

	    /*___ Hole Rand-Quadraturformel _________________________________*/

	    gauss = ShapeBound(elem->shape);	/* Rand-Quadraturformel      */

	    Assert((   gauss != NULL	&& geomb_nodes != 0
		    && trial_nodes != 0 && testb_nodes != 0),
		     ("Rand-Ansatz falsch bei Knoten %d, DOF %d, Element %d",
		     NodeGlobal(node), d, elem->number));

	    /*___ Fuehre Quadratur ueber alle Gauss-Punkte aus ______________*/

	    for (q=0 ; ok && q<gauss->count ; q++)
	    {
	      /*___ Werte Rand-Basisfunktionen am Gauss-Punkt aus ___________*/

	      ok = BoundEval(elem, TRUE, surf->node,
			     gauss->point[q].local,
			     global, &det, &nodes, value, deriv);

	      /*___ Berechne den Normalenvektor am Gauss-Punkt ______________*/
	      /*___ Hier wird von "geraden" Oberflaechen ausgegangen ________*/
	      /*___ --> d.h. NV von Knoten = NV von Gausspunkt !!! __________*/

	      ng[X] = n[X];
	      ng[Y] = n[Y];
	      ng[Z] = n[Z];

	      /*___ Berechne den Vektor der Freiheitsgrade am Gauss-Punkt ___*/

	      for (i=0 ; i<node_dofs ; i++)
	      {
		dof_nodes = BoundTrialNodes(elem->shape, i);
		dof_value = BoundTrialValue(elem, value, i);

		ug[i] = ZERO;
		for (j=0 ; j<dof_nodes ; j++)
		  ug[i] += dof_value[j] * NodeGetDofValue(surf->node[j], i);
	      }


	      /*___ Werte die Randfunktion aus ______________________________*/

	      flag = 1;
#if (DIM==2)
	      if (!fbc(t, sg, ug, ng, flag, &dofs, idx, val))
#elif (DIM==3)
	      if (!fbc(t, global, ug, ng, flag, &dofs, idx, val))
#endif	/* DIM */
	      {
		Warning(("Fehler beim Auswerten der NRB in Element %d, DOF %d",
			  elem->number, d));
		break;
	      }

	      /*___ Berechne das Randintegral _______________________________*/

	      DofAssign(dof) += val[0] * testb_value[this_node]
				       * det * gauss->point[q].weight;

	      /*___ Werte die Zeitableitung aus _____________________________*/

	      flag = 2;
#if (DIM==2)
	      if (!fbc(t, sg, ug, ng, flag, &dofs, idx, val))
#elif (DIM==3)
	      if (!fbc(t, global, ug, ng, flag, &dofs, idx, val))
#endif	/* DIM */
	      {
		Warning(("Fehler beim Auswerten der NRB in Element %d, DOF %d",
			  elem->number, d));
		break;
	      }

	      /*___ Berechne das Randintegral _______________________________*/

	      DofDeriv(dof) += val[0] * testb_value[this_node]
				      * det * gauss->point[q].weight;
	    }
	  }
	}

	DofDelta(dof) = DofAssign(dof);		/* Inkrement gleich Vorgabe  */
	d++;					/* Naechster DOF	     */

	if (!ok) break;
      NodeDofNEXT
    }

    if (!ok) break;
  NodeSurfNEXT

  return ok;
}

#endif	/* DIM==3 */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundarySave	- Geometrie speichern			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 09-11-98 MA						     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundarySave(
FILE	       *f,
TBool		binary)
{
  TBool		ok;
  PBoundary	b;
  TIndex	p;
  PBoundaryPart part;

  b  = boundary_;

  ok =		FileSaveCount	(f, &b->verts,	   1,			binary)
	  &&	FileSaveCount	(f, &b->parts,	   1,			binary)
	  &&	FileSaveCount	(f, &b->holes,	   1,			binary)
	  &&	FileSaveCount	(f, &b->attrs,	   1,			binary)
	  &&	FileSaveCount	(f, &b->areas,	   1,			binary);

  ok = ok &&	FileSaveString	(f, b->filename,   sizeof(b->filename), binary)
	  &&	FileSaveString	(f, b->name    ,   sizeof(b->name)    , binary)
	  &&	FileSaveValue	(f, b->vx   ,	   b->verts,		binary)
	  &&	FileSaveValue	(f, b->vy   ,	   b->verts,		binary);

  for (p=0 ; ok && p<b->parts ; p++)
  {
    part = b->part[p];

    ok = ok &&	FileSaveCount	(f, &part->verts,	1,		binary)
	    &&	FileSaveIndex	(f, &part->mark,	1,		binary)
	    &&	FileSaveBool	(f, &part->bound,	1,		binary)
	    &&	FileSaveIndex	(f,  part->vert,	part->verts,	binary);

    ok = ok &&	SplineSave	(f,  part->spline,			binary);
  }

  ok = ok &&	FileSaveValue	(f, b->hx   ,	   b->holes,		binary)
	  &&	FileSaveValue	(f, b->hy   ,	   b->holes,		binary);

  ok = ok &&	FileSaveIndex	(f, (PIndex)b->as, b->attrs,		binary)
	  &&	FileSaveIndex	(f, (PIndex)b->ap, b->attrs,		binary)
	  &&	FileSaveIndex	(f,	    b->am, b->attrs,		binary);

  ok = ok &&	FileSaveValue	(f, b->ax   ,	   b->areas,		binary)
	  &&	FileSaveValue	(f, b->ay   ,	   b->areas,		binary)
	  &&	FileSaveIndex	(f, b->aa   ,	   b->areas,		binary)
	  &&	FileSaveValue	(f, b->ac   ,	   b->areas,		binary);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundaryLoad	- Geometrie laden			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *		binary	  (i  ) - Eingabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 09-11-98 MA						     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundaryLoad(
FILE	       *f,
TBool		binary)
{
  TBool		ok;
  TIndex	p;
  PIndex	as    = NULL;
  PIndex	ap    = NULL;
  TCount	verts = 0;
  TCount	parts = 0;
  TCount	holes = 0;
  TCount	attrs = 0;
  TCount	areas = 0;
  TCount	pvs   = 0;
  TCount	pcs   = 0;
  PBoundary	b     = NULL;
  PBoundaryPart part  = NULL;

  ok =		FileLoadCount	(f, &verts,	   1,			binary)
	  &&	FileLoadCount	(f, &parts,	   1,			binary)
	  &&	FileLoadCount	(f, &holes,	   1,			binary)
	  &&	FileLoadCount	(f, &attrs,	   1,			binary)
	  &&	FileLoadCount	(f, &areas,	   1,			binary);

  AllocNew(as, TIndex, attrs);
  AllocNew(ap, TIndex, attrs);

  b  = BoundaryResize(b, verts, parts, holes, attrs, areas);

  ok = ok &&	FileLoadString	(f, b->filename,   sizeof(b->filename), binary)
	  &&	FileLoadString	(f, b->name    ,   sizeof(b->name)    , binary)
	  &&	FileLoadValue	(f, b->vx,	   verts,		binary)
	  &&	FileLoadValue	(f, b->vy,	   verts,		binary);

  for (p=0 ; ok && p<parts ; p++)
  {
    part = b->part[p];

    ok = ok &&	FileLoadCount	(f, &pvs,	   1,			binary)
	    &&	FileLoadIndex	(f, &pcs,	   1,			binary);

    part = BoundaryPartAdd(b, pcs, pvs);

    ok = ok &&	FileLoadBool	(f, &part->bound,  1,			binary)
	    &&	FileLoadIndex	(f,  part->vert,   pvs,			binary);

    ok = ok &&	SplineLoad	(f,  part->spline,			binary);
  }

  ok = ok &&	FileLoadValue	(f, b->hx,	   holes,		binary)
	  &&	FileLoadValue	(f, b->hy,	   holes,		binary);

  ok = ok &&	FileLoadIndex	(f, as,		   attrs,		binary)
	  &&	FileLoadIndex	(f, ap,		   attrs,		binary);

  for (p=0 ; ok && p<attrs ; p++)
  {
    b->as[p] = (TShapeType) as[p];
    b->ap[p] = (TPhysType)  ap[p];
  }

  ok = ok &&	FileLoadIndex	(f, b->am,	   attrs,		binary)
	  &&	FileLoadValue	(f, b->ax,	   areas,		binary)
	  &&	FileLoadValue	(f, b->ay,	   areas,		binary)
	  &&	FileLoadIndex	(f, b->aa,	   areas,		binary)
	  &&	FileLoadValue	(f, b->ac,	   areas,		binary);

  BoundaryFree(boundary_);
  boundary_ = b;

  Free(as);
  Free(ap);

  return ok;
}

/*______________________________ End of File ________________________________*/
