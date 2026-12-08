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
 *	Module:		ReMesh
 *	Description:	Neuvernetzung fuer Ortsadaptivitaet
 *
 *	File name:	$RCSfile: me_rem.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_rem.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_rem.c,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.11  1999/10/28 14:16:09  ammann
 * Zwei Fehler behoben, die zu core dumps unter linux fuehren (Zeile 1228 + 1844)
 *
 * Revision 3.10  1999/05/18 15:11:31  ellsiepe
 * Fehlender Semikolon
 *
 * Revision 3.9  1999/02/27 21:19:24  ellsiepe
 * Funktion RemeshPolyFile komplett neu geschrieben (seltsame Abstuerze ...)
 *
 * Revision 3.8  1999/02/19 19:14:55  ellsiepe
 * Anpassungen, damit PANDAS 3D wieder laeuft
 *
 * Revision 3.7  1999/02/19 16:58:18  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.6  1999/02/16 20:59:11  ellsiepe
 * - Vereinheitlichung der Namensgebung bei externen Funktionen
 * - Ueberarbeitung einiger Funktionen
 *
 * Revision 3.5  1999/01/25 13:16:06  ellsiepe
 * - Neue Datenstruktur fuer alle Daten der Ortsadaptivitaet: TMeshAdaptData
 * - Ueberarbeitung beim AREA-File: Quelle ist nicht mehr die interne
 *   Variable SIZEF sondern ein Vektor in der neuen Datenstruktur
 * - Anpassung an Aenderungen in MeshEstim (me_ezz.c)
 *
 * Revision 3.4  1998/12/07 13:04:48  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.3  1998/12/02 11:56:40  ellsiepe
 * Bug beim Schreiben des Polyfile: Punkte haben NIE Attribute oder Marker
 *
 * Revision 3.2  1998/12/01 19:27:36  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.1  1998/08/12 08:37:58  ellsiepe
 * Martin Ammann: Adaptivitaet mit Wiedervernetzung - ALPHA RELEASE -
 *
\*---------------------------------------------------------------------------*/

#ifndef lint
static __thread const char	id[] = "@(#) $Id: me_rem.c,v 4.0 1999/12/22 11:37:05 ellsiepe Exp $";			/* for what or ident */
#endif

#if	(DIM==2)		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "boundary.h"			/* prototyping			     */
#include "files.h"
#include "global.h"
#include "lapack.h"
#include "macro.h"
#include "main.h"
#include "mesh.h"
#include "me_ezz.h"
#include "me_qua.h"
#include "me_rem.h"
#include "me_tra.h"
#include "me_tri.h"
#include "mathutil.h"
#include "text.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define		MAX_VALUES	9*7

#define		MAX_VARS	100
#define		ORDINDX		0
#define		NULLTOL		1E-14
#define		INOUTTOL	1E-5

#define		USE_NORMALIZED

/*#define		EXP_WEIGHTED*/
#define		DIST_WEIGHTED
/*#define		NOT_WEIGHTED*/

#ifdef	AIX
#define DGELS	dgels
#else
#define DGELS	dgels_
#endif

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Randpunkt ___________________________________________________*/

typedef	struct	_Vertex
{
  PNode		node;				/* Knotendaten		     */
  TCoord	pos;				/* Koordinaten		     */
  real		s;				/* Randparameter	     */
  TIndex	mark;				/* Randmarkierung	     */
  
} TVertex, *PVertex;

ArrayTypedef(_VertexArray, TVertex, TVertexArray);

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread PMesh		old_mesh   = NULL;	/* altes N. f. Datentransfer */

/*===========================================================================*\
 *------------- Static Prototypes -------------------------------------------*
\*===========================================================================*/

STATIC( PElem,		GetElemAndLocal,       (PQuadTree	tree,
						TCoord		global,
						TCoord		local));

STATIC( TBool,		TransferDOF,	       (PQuadTree	tree));
STATIC( TBool,		TransferVAR1,	       (PQuadTree	tree));
STATIC( TBool,		TransferVAR2,	       (PQuadTree	tree));
STATIC( TBool,		TransferVAR3,	       (PQuadTree	tree));

STATIC( PElemList,	ElemNeighbours,        (PElemList	liste,
						PElem		gauss_elem,
						TCount	       *count));

STATIC( TValue,		CalcDist,	       (TCoord		point1,
						TCoord		point2));

STATIC( TBool,		CalcLS,		       (TCount		points,
						TCoord		point[],
						PMatrix		B,
						TIndex		deg,
						TCoord		global,
						TCoord		min,
						TCoord		max,
						TCoord		weight_min,
						TCoord		weight_max,
						TCount	       *ord));

STATIC( TBool,		MeshHistsAtNodes,      (PMesh		mesh,
						TCount		hists,
						PVector        *vnode));

STATIC( TBool,		RemeshPolyFile,        (PMesh		mesh,
						PBoundary	boundary));


/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : GetElemAndLocal - fuer geg. Punkt (global) das Element im    *
 *				  alten Netz und zugehoerige lokale Koord.   *
 *				  ermitteln				     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : tree	  (i  ) - Quadtree des alten Netzes		     *
 *		global	  (i  ) - geg. Punkt (globale Koord.)		     *
 *		local	  (  o) - lokale Koordinaten			     *
 *									     *
 * Return     : PElem		- ermitteltes Element			     *
 *									     *
 * Revisions  : 15-07-98	- written by Martin Ammann		     *
 *		16-02-99	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	PElem	GetElemAndLocal(
PQuadTree	tree,
TCoord		global,
TCoord		local)
{
  TBool		found;
  TBool		last;
  PQuadNode	treenode;
  PElemList	head, walk;
  TCoord	edgePoint;
  PElem		elem;

  /*___ Liste initialisieren ______________________________________________*/

  AllocNew(head, TElemList, 1);
  head->next = NULL;

  /*___ alle Elemente als nicht besucht markieren ___________________________*/

  MeshElemEACH(old_mesh, elem)
    Mark(elem) &= ~OM_Used;
  MeshElemNEXT

  last	= FALSE;
  found = FALSE;

  /*___ Element im alten Netz + dazu passende lokale Koordinaten finden _____*/

  treenode = QuadTreeSearch(tree, global[X], global[Y]);

  if (treenode->data != NULL)
  {
    elem = treenode->data;
    Mark(elem) |= OM_Used;
    found = TransElemCheck(elem, global, local);

    if (!found)
      treenode = treenode->parent;
  }

  /*___ Im Baum weitersuchen, immer um einen Knoten zurueck _________________*/

  while (!found && !last)
  {
    if (treenode == tree->root)			   /* Baumwurzel erreicht ?? */
      last = TRUE;				/* ... ein letztesmal suchen */

    QuadElemListFree(head);		    /* alte Listeneintraege loeschen */

    /*___ Liste der moeglichen Elemente anlegen _____________________________*/

    head = QuadElemListCreate(head, treenode);

    /*___ Liste durchlaufen _________________________________________________*/

    walk = head;
    while (walk->data != NULL && !found)
    {
      elem = walk->data;
      if (!(Mark(elem) & OM_Used))	       /* Element noch nicht besucht */
      {
	found = TransElemCheck(elem, global, local);
	Mark(elem) |= OM_Used;
      }
      walk = walk->next;
    }
    treenode = treenode->parent;
  }

  /*___ Kein Element gefunden ? --> Knoten liegt ausserhalb des Netztes _____*/

  if (!found)
  {
    Warning(("TransNearestEdge fuer (%4f,%4f) gestartet ...",
	      global[0], global[1]));
    found  = TransNearestEdge(old_mesh, global, edgePoint, &elem);

    if (found)
    {
      local[X] = edgePoint[X];
      local[Y] = edgePoint[Y];
    }
  }

  /*___ Liste wieder freigeben ______________________________________________*/

  QuadElemListFree(head);
  Free(head);

  if (found)
    return (elem);
  else
    return (NULL);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransferDOF	- Transfer der Knotenvariablen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : tree	  (i  ) - Quadtree des alten Netzes		     *
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 15-07-98	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	TransferDOF(
PQuadTree	tree)
{
  TIndex	j, d;
  TValue	det;
  TValue	value[MAX_VALUES];
  TCoord	deriv[MAX_VALUES];
  TValue	u;				/* Wert  des Freiheitsgrades */
  TValue	up;				/* Abl.  des Freiheitsgrades */
  TCount	trial_nodes;			/* Zahl  der Ansatzfunktionen*/
  PValue	trial_value;			/* Feld  der Ansatzfunktionen*/
  TBool		found;
  TCoord	local, global;
  PElem		elem;

  /*___ Schleife ueber alle Knoten des neuen Netzes _________________________*/

  MeshNodeEACH(mesh_, node)

    /*___ Element + lokale Koord. fuer Knoten im alten Netz ermitteln _______*/

    elem = GetElemAndLocal(tree, node->ref, local);

    /*___ Transfer der Knotenvariablen ______________________________________*/

    if (elem != NULL)
    {
      /*___ Ansatzfunktion mit lokalen Koordinaten auswerten ________________*/

      if (!ShapeEval(elem, TRUE, local, global, &det, value, deriv))
	Error(("TransferDOF: Auswertungsfehler Formfunktion!"));

      d = 0;
      NodeDofEACH(node, dof)

      /*___ Bestimme Ansatzfunktionen des DOF _______________________________*/

	trial_nodes = TrialNodes(elem->shape, d);
	trial_value = TrialValue(elem, value, d);

	/*___ Berechne Wert und Ableitung als SUM N_j u_j ___________________*/

	u  = ZERO;
	up = ZERO;
	for (j=0 ; j<trial_nodes ; j++)
	{
	  u  += trial_value[j] * NodeDofValue(ElemNode(elem,j),d);
	  up += trial_value[j] * NodeDofSpeed(ElemNode(elem,j),d);
	}
	*dof->u  = u;
	*dof->up = up;

	d++;
      NodeDofNEXT

    }
    else
    {
      Warning(("(%.2f|%.2f): kein Element im alten Netz gefunden!!"\
		, node->ref[X], node->ref[Y]));
      return (FALSE);
    }
  MeshNodeNEXT

  return (TRUE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransferVAR1	- Transfer der Elementvariablen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : tree	  (i  ) - Quadtree des alten Netzes		     *
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 16-07-98	- written by Martin Ammann		     *
 *									     *
 * Remarks    : Werte der Gausspunkte auf die Knoten bringen, Transfer	     *
 *		erfolgt dann durch Auswertung der Ansatzfunktionen	     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	TransferVAR1(
PQuadTree	tree)
{
  TCount	hists, items, count;
  TIndex	i, j, k, nodes;
  PVector	*vnode;
  TCoord	global, local;
  TValue	wgt, val_var[MAX_VARS][6], val_der[MAX_VARS][6];
  PElem		gauss_elem, old_elem;
  TValue	det, value_var, value_der;
  TValue	shape_value[MAX_VALUES];
  TCoord	deriv[MAX_VALUES];
  PValue	trial_value;			/* Feld  der Ansatzfunktionen*/
  TBool		ok;
  PValue	histQ, histQP;

  /*___ Anzahl der history-Varibalen ermitteln ______________________________*/

  old_elem = MeshFirstElem(old_mesh);
  hists    = ElemHists(old_elem);
  items    = 2*hists;				/* auch Ableitungen der VARs */

  /*___ Vektor der auf die Knoten projezierten Gausspunkte initialisieren ___*/

  AllocNew(vnode, PVector, items);

  /*___ vnode auf richtige Groesse bringen __________________________________*/

  for (j=0; j<items; j++)
    vnode[j] = VectorResize(vnode[j], MeshNodes(old_mesh));

  /*___ alle VARs von Gausspunkten auf die Knoten bringen ___________________*/

  ok = MeshHistsAtNodes(old_mesh, hists, vnode);

  /*___ Schleife ueber alle Elemente im neuen Netz __________________________*/

  MeshElemEACH(mesh_, elem)

    /*__ Anzahl Gausspunkte pro Element _____________________________________*/

    count = ElemGaussCount(elem, ORDINDX);

    /*___ Schleife ueber alle Gausspunkte des Elements ______________________*/

    for (i=0; i<count; i++)
    {
      /*___ Felder der history-Variablen zum Ueberschreiben holen ___________*/

      histQ  = ElemHistOldQ(elem, i);
      histQP = ElemHistOldQP(elem, i);

      /*___ Koordinaten des Gausspunktes ermitteln __________________________*/

      ElemGaussPoint(elem, ORDINDX, i, local, &wgt);
      ShapeEval(elem, TRUE, local, global, &det, shape_value, deriv);

      /*___ Element + lokale Koord. fuer Gausspunkt im alten Netz ermitteln _*/

      gauss_elem = GetElemAndLocal(tree, global, local);

      /*___ Transfer der Elementvariablen ___________________________________*/

      if (gauss_elem != NULL)
      {
	/*__ Knotenwerte aller VARs in diesem Element bestimmen _____________*/

	k=0;
	ElemNodeEACH(gauss_elem, node)
	  for(j=0; j<hists; j++)
	  {
	    val_var[j][k] = VectorGetVal(vnode[j], NodeGlobal(node));
	    val_der[j][k] = VectorGetVal(vnode[j+hists], NodeGlobal(node));
	  }
	  k++;
	ElemNodeNEXT
	nodes = k;

	/*___ Ansatzfunktion mit lokalen Koordinaten auswerten ______________*/

	if (!ShapeEval(gauss_elem, TRUE, local, global, &det,
		       shape_value, deriv))
	  Error(("TransferVAR1: Auswertungsfehler Formfunktion!"));

	trial_value = TrialValue(elem, shape_value, 0);

	/*___ Schleife ueber alle VARs	_____________________________________*/

	for(j=0; j<hists; j++)
	{
	  /*___ Berechne Wert als SUM N_j u_j _______________________________*/

	  value_var = ZERO;
	  value_der = ZERO;

	  for(k=0; k<nodes; k++)
	  {
	    value_var += trial_value[k] * val_var[j][k];
	    value_der += trial_value[k] * val_der[j][k];
	  }
	  /*___ Setzen des Gausspunkt--Wertes _______________________________*/

	  histQ[j]  = value_var;
	  histQP[j] = value_der;
	}
      }
      else
      {
	Warning(("(%.2f|%.2f): kein Element im alten Netz gefunden!!"\
		  , global[X], global[Y]));
	return (FALSE);
      }
    }
  MeshElemNEXT

  /*___ Speicher freigeben __________________________________________________*/

  for (j=0 ; j<items ; j++)
    VectorFree(vnode[j]);

  Free(vnode);

  return (ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransferVAR2	- Transfer der Elementvariablen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : tree	  (i  ) - Quadtree des alten Netzes		     *
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 17-07-98	- written by Martin Ammann		     *
 *									     *
 * Remarks    : Aufstellen einer lokalen Funktion mit Hilfe der "inverse     *
 *		distance weighted method" von Shepard			     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	TransferVAR2(
PQuadTree	tree)
{
  TCount	hists, count, count_old, items;
  TIndex	i, j, k;
  TValue	det;
  TValue	value[MAX_VALUES];
  TCoord	deriv[MAX_VALUES];
  TCoord	local, global, global_old;
  TValue	wgt, zaehler_var[MAX_VARS], zaehler_der[MAX_VARS];
  TValue	nenner, dist;
  PElem		gauss_elem, old_elem;
  PElemList	head, walk;
  PValue	histQ_new, histQP_new, histQ_old, histQP_old;

  /*___ Liste initialisieren ________________________________________________*/

  AllocNew(head, TElemList, 1);
  head->next = NULL;

  /*___ Anzahl der history-Varibalen ermitteln ______________________________*/

  old_elem = MeshFirstElem(old_mesh);
  hists    = ElemHists(old_elem);

  /*___ Schleife ueber alle Elemente im neuen Netz __________________________*/

  MeshElemEACH(mesh_, elem)

    /*__ Anzahl Gausspunkte pro Element _____________________________________*/

    count = ElemGaussCount(elem, ORDINDX);

    /*___ Schleife ueber alle Gausspunkte des Elements ______________________*/

    for (i=0; i<count; i++)
    {
      /*___ Felder der history-Variablen zum Ueberschreiben holen ___________*/

      histQ_new  = ElemHistOldQ(elem, i);
      histQP_new = ElemHistOldQP(elem, i);

      /*___ Koordinaten des Gausspunktes ermitteln __________________________*/

      ElemGaussPoint(elem, ORDINDX, i, local, &wgt);
      ShapeEval(elem, TRUE, local, global, &det, value, deriv);

      /*___ Element + lokale Koord. fuer Gausspunkt im alten Netz ermitteln _*/

      gauss_elem = GetElemAndLocal(tree, global, local);

      if (gauss_elem != NULL)
      {
	/*___ Liste der angrenzenden Elemente erstellen _____________________*/

	QuadElemListFree(head);			 /* Listeneintraege loeschen */
	head = ElemNeighbours(head, gauss_elem, &items);

	/*___ Liste der angrenzenden Elemente abarbeiten ____________________*/

	for (k=0; k<hists; k++)
	{
	  zaehler_var[k] = ZERO;
	  zaehler_der[k] = ZERO;
	}

	nenner = ZERO;

	walk = head;
	while (walk != NULL)
	{
	  count_old = ElemGaussCount(walk->data, ORDINDX);

	  for (j=0; j<count_old; j++)
	  {
	    ElemGaussPoint(walk->data, ORDINDX, j, local, &wgt);
	    ShapeEval(walk->data, TRUE, local, global_old, &det, value, deriv);
	    dist = CalcDist(global, global_old);

	    /*___ Felder der history-Variablen zum Lesen holen ______________*/

	    histQ_old  = ElemHistOldQ(gauss_elem, j);
	    histQP_old = ElemHistOldQP(gauss_elem, j);

	    /*___ Schleife ueber alle VARs __________________________________*/

	    for (k=0; k<hists; k++)
	    {
	      zaehler_var[k]   += histQ_old[k]/(dist*dist);
	      zaehler_der[k]   += histQP_old[k]/(dist*dist);
	    }

	    nenner += 1/(dist*dist);
	  }
	  walk = walk->next;
	}

	/*___ Setzen der Gausspunkt--Werte __________________________________*/

	if (nenner > NULLTOL)
	{
	  for (j=0; j<hists; j++)
	  {
	    histQ_new[j]  = zaehler_var[j]/nenner;
	    histQP_new[j] = zaehler_der[j]/nenner;
	  }
	}
	else
	{
	  Warning(("TransferVAR2: Nenner ist Null (Shepard) !!"));
	  return (FALSE);
	}
      }
      else
      {
	Warning(("(%.2f|%.2f): kein Element im alten Netz gefunden!!"\
		  , global[X], global[Y]));
	return (FALSE);
      }
    }
  MeshElemNEXT

  /*___ Speicher freigeben __________________________________________________*/

  QuadElemListFree(head);
  Free(head);

  return (TRUE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TransferVAR3	- Transfer der Elementvariablen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : tree	  (i  ) - Quadtree des alten Netzes		     *
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 20-07-98	- written by Martin Ammann		     *
 *									     *
 * Remarks    : Aufstellen einer lokalen Funktion mit Hilfe der Methode von  *
 *		M. Tabbara, T. Blacker and T. Belytschko "Finite element     *
 *		derivative recovery by moving least square interpolants",    *
 *		Comput. Methods Appl. Mech. Engrg., 117 (1994), 211-223      *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	TransferVAR3(
PQuadTree	tree)
{
  TCount	hists, count, count_old;
  TIndex	i, j, k, items, points;
  PVarDef	*vardef, *vardef_old;
  TValue	det, value_var, value_der;
  TValue	value[MAX_VALUES];
  TCoord	deriv[MAX_VALUES];
  TCoord	local, global, global_old;
  TValue	wgt;
  PElem		gauss_elem, old_elem;
  PElemList	head, walk;
  TCoord	*point, min, max, weight_min, weight_max;
  PMatrix	B = NULL;
  TCount	ord;
  TValue	a[6], b[6];
  PValue	histQ_new, histQP_new, histQ_old, histQP_old;

  /*___ Liste initialisieren ________________________________________________*/

  AllocNew(head, TElemList, 1);
  head->next = NULL;

  /*___ Anzahl der history-Varibalen ermitteln ______________________________*/

  old_elem = MeshFirstElem(old_mesh);
  hists    = ElemHists(old_elem);

  /*___ Schleife ueber alle Elemente im neuen Netz __________________________*/

  MeshElemEACH(mesh_, elem)

    /*__ Anzahl Gausspunkte pro Element _____________________________________*/

    count = ElemGaussCount(elem, ORDINDX);

    /*___ Schleife ueber alle Gausspunkte des Elements ______________________*/

    for (i=0; i<count; i++)
    {
      /*___ Felder der history-Variablen zum Ueberschreiben holen ___________*/

      histQ_new  = ElemHistOldQ(elem, i);
      histQP_new = ElemHistOldQP(elem, i);

      /*___ Koordinaten des Gausspunktes ermitteln __________________________*/

      ElemGaussPoint(elem, ORDINDX, i, local, &wgt);
      ShapeEval(elem, TRUE, local, global, &det, value, deriv);

      /*___ Element + lokale Koord. fuer Gausspunkt im alten Netz ermitteln _*/

      gauss_elem = GetElemAndLocal(tree, global, local);

      if (gauss_elem != NULL)
      {
	/*___ Liste der angrenzenden Elemente erstellen _____________________*/

	QuadElemListFree(head);			 /* Listeneintraege loeschen */
	head = ElemNeighbours(head, gauss_elem, &items);

	/*___ Point-Feld + B-Matrix initialisieren __________________________*/

	AllocNew(point, TCoord, items);
	B = MatrixResize(B, MT_Dense, items, 2*hists, 0, 0);

	points = 0;
	walk   = head;
	while (walk != NULL)
	{
	  count_old = ElemGaussCount(walk->data, ORDINDX);

	  for (j=0; j<count_old; j++)
	  {
	    ElemGaussPoint(walk->data, ORDINDX, j, local, &wgt);
	    ShapeEval(walk->data, TRUE, local, global_old, &det, value, deriv);

	    point[points][X] = global_old[X];
	    point[points][Y] = global_old[Y];
	    points++;

	    /*___ Felder der history-Variablen zum Lesen holen ______________*/

	    histQ_old  = ElemHistOldQ(gauss_elem, j);
	    histQP_old = ElemHistOldQP(gauss_elem, j);

	    /*___ Schleife ueber alle VARs __________________________________*/

	    for (k=0; k<hists; k++)
	    {
	      MatrixDenseSetVal(B, points, k+1, histQ_old[k]);
	      MatrixDenseSetVal(B, points, k+1+hists, histQP_old[k]);
	    }

	  }
	  walk = walk->next;
	}

	/*___ lokale Fkt mit Hilfe eines least-squares-fit __________________*/

	if (CalcLS(items, point, B, 2, global, min, max,
		   weight_min, weight_max, &ord))
	{
	  for (j=0; j<hists; j++)
	  {
	    switch (ord)
	    {
	      case 3:
		a[0] = MatrixDenseGetVal(B, 1, j+1);
		a[1] = MatrixDenseGetVal(B, 2, j+1);
		a[2] = MatrixDenseGetVal(B, 3, j+1);

		b[0] = MatrixDenseGetVal(B, 1, j+1+hists);
		b[1] = MatrixDenseGetVal(B, 2, j+1+hists);
		b[2] = MatrixDenseGetVal(B, 3, j+1+hists);

		value_var = a[0] + a[1]*global[X] + a[2]*global[Y];
		value_der = b[0] + b[1]*global[X] + b[2]*global[Y];
	      break;

	      case 4:
		a[0] = MatrixDenseGetVal(B, 1, j+1);
		a[1] = MatrixDenseGetVal(B, 2, j+1);
		a[2] = MatrixDenseGetVal(B, 3, j+1);
		a[3] = MatrixDenseGetVal(B, 4, j+1);

		b[0] = MatrixDenseGetVal(B, 1, j+1+hists);
		b[1] = MatrixDenseGetVal(B, 2, j+1+hists);
		b[2] = MatrixDenseGetVal(B, 3, j+1+hists);
		b[3] = MatrixDenseGetVal(B, 4, j+1+hists);

		value_var = a[0] + a[1]*global[X] + a[2]*global[Y] +
			    a[3]*global[X]*global[Y];

		value_der = b[0] + b[1]*global[X] + b[2]*global[Y] +
			    b[3]*global[X]*global[Y];
	      break;

	      case 6:
		a[0] = MatrixDenseGetVal(B, 1, j+1);
		a[1] = MatrixDenseGetVal(B, 2, j+1);
		a[2] = MatrixDenseGetVal(B, 3, j+1);
		a[3] = MatrixDenseGetVal(B, 4, j+1);
		a[4] = MatrixDenseGetVal(B, 5, j+1);
		a[5] = MatrixDenseGetVal(B, 6, j+1);

		b[0] = MatrixDenseGetVal(B, 1, j+1+hists);
		b[1] = MatrixDenseGetVal(B, 2, j+1+hists);
		b[2] = MatrixDenseGetVal(B, 3, j+1+hists);
		b[3] = MatrixDenseGetVal(B, 4, j+1+hists);
		b[4] = MatrixDenseGetVal(B, 5, j+1+hists);
		b[5] = MatrixDenseGetVal(B, 6, j+1+hists);

		value_var = a[0] + a[1]*global[X] + a[2]*global[Y] +
			    a[3]*global[X]*global[Y] +
			    a[4]*global[X]*global[X] +
			    a[5]*global[Y]*global[Y];

		value_der = b[0] + b[1]*global[X] + b[2]*global[Y] +
			    b[3]*global[X]*global[Y] +
			    b[4]*global[X]*global[X] +
			    b[5]*global[Y]*global[Y];
	      break;

	      default:
		Warning(("Interner Fehler"));
		value_var = 0.0;
		value_der = 0.0;
	      break;
	    }
	    histQ_new[j]  = value_var;
	    histQP_new[j] = value_der;
	  }
	}
	else
	{
	  Warning(("TransferVAR3: Fehler bei least-squares-fit !"));
	  return(FALSE);
	}

	/*___ Speicher wieder freigeben _____________________________________*/

	Free(point);
	MatrixFree(B);
      }
      else
      {
	Warning(("(%.2f|%.2f): kein Element im alten Netz gefunden!!"\
		  , global[X], global[Y]));
	return (FALSE);
      }
    }
  MeshElemNEXT

  /*___ Speicher freigeben __________________________________________________*/

  QuadElemListFree(head);
  Free(head);

  return (TRUE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElemNeighbours	- ermittelt bei geg. Element alle	     *
 *				  angrenzenden Elemente (knotenorieniert)    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : head	  (i  ) - Listenkopf				     *
 *		gauss_elem(i  ) - zu untersuchendes Element		     *
 *		count	  (  o) - Anzahl der Listenelemente		     *
 *									     *
 * Return     : PElemList	- Liste der angrenzenden Elemente	     *
 *									     *
 * Revisions  : 17-07-98	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

static PElemList ElemNeighbours(
PElemList	head,
PElem		gauss_elem,
TCount		*count)
{
  TIndex	i, j, elems;
  PElemList	elemlist;
  PElem		elem;
  TCount	points;

  *count = 0;

  /*___ alle Elemente als nicht besucht markieren ___________________________*/

  MeshElemEACH(old_mesh, elem)
    Mark(elem) &= ~OM_Used;
  MeshElemNEXT

  /*___ Schleife ueber alle drei Eckknoten __________________________________*/

  for (i=0; i<3; i++)
  {
    /*___ Anzahl der Elemente pro Knoten + Elementliste ermitteln ___________*/

    elems    = gauss_elem->node[i]->elems;
    elemlist = gauss_elem->node[i]->elem;

    /*___ Elementenliste abarbeiten + in Liste einfuegen ____________________*/

    for (j=0; j<elems; j++)
    {
      elem = elemlist->data;

      if (elem != NULL && !(Mark(elem) & OM_Used))
      {
	head = QuadElemListAdd(head, elem);
	Mark(elem) |= OM_Used;
	points = ElemGaussCount(elem, ORDINDX);
	*count += points;
      }
      elemlist = elemlist->next;
    }
  }

  return(head);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : CalcDist	- Berechnet den Abstand zweier Punkte	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : point1	  (i  ) - Punkt1				     *
 *		point2	  (i  ) - Punkt2				     *
 *									     *
 * Return     : TValue		- Abstand				     *
 *									     *
 * Revisions  : 17-07-98	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TValue	CalcDist(
TCoord		point1,
TCoord		point2)
{
  TValue	dist;

  dist = SQRT((point1[X]-point2[X])*(point1[X]-point2[X]) +
	      (point1[Y]-point2[Y])*(point1[Y]-point2[Y]));

  if (dist < NULLTOL)
    return (NULLTOL);
  else
    return (dist);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : CalcLS		- gewichteter Least Squares Fit fuer 'points'*
 *				  Punkte und 'MatrixCols(B)' Funktionswerte  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : points	  (i  ) - Anzahl  der Punkte			     *
 *		point	  (i  ) - Feld	  der Punkte			     *
 *		B	  (i/o) - F-Werte und Least Squares Loesung	     *
 *		deg	  (i  ) - Grad	  des Polynomansatzes		     *
 *		global	  (i  ) - auszuwertender Punkt			     *
 *		min	  (  o) - Minimum der Punkt-Koordinaten		     *
 *		max	  (  o) - Maximum der Punkt-Koordinaten		     *
 *		weight_min(  o) - betragsmaessiges Minimum		     *
 *		weight_max(  o) - betragsmaessiges Maximum		     *
 *		ord	  (  o) - Anzahl  der Ansatz-Polynome		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 17-04-97	- written by Peter Ellsiepen		     *
 *		20-07-98	- changed by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	CalcLS(
TCount		points,
TCoord		point[],
PMatrix		B,
TIndex		deg,
TCoord		global,
TCoord		min,
TCoord		max,
TCoord		weight_min,
TCoord		weight_max,
TCount	       *ord)
{
  TIndex	i, d;			/* Schleifenzaehler		     */
  char		trans = 'N';		/* Daten fuer DGELS (Least Squares)  */
  integer	m, n, nrhs;
  doublereal   *work;
  integer	lwork, info;
  PMatrix	A = NULL;		/* Least Squares Matrix		     */
  TValue	x, y;			/* Position (2D+3D)		     */
  TValue	weight, dist;
  TCoord	dist_point;

  /*___ Anzahl der Punkte = Anzahl der Zeilen des Systems ___________________*/

  Assert((points == MatrixRows(B)),
	 ("CalcLS: Anzahl Punkte != Anzahl Zeilen von B"));

  m = points;

  /*___ Ausdehnung des Patch bestimmen (fuer normalisierte Koordinaten) _____*/

  for (d=0 ; d<DIM ; d++)
  {
    min[d] = max[d] = point[0][d];
    weight_min[d] = weight_max[d] = FABS(point[0][d]);
  }

  for (i=0 ; i<points ; i++)
  {
    for (d=0 ; d<DIM ; d++)
    {
      min[d] = MIN(min[d], point[i][d]);
      max[d] = MAX(max[d], point[i][d]);
      weight_min[d] = MIN(weight_min[d], FABS(point[i][d]));
      weight_max[d] = MAX(weight_max[d], FABS(point[i][d]));
    }
  }

  /*___ Anzahl Ansatz-Funktionen n ermitteln ________________________________*/

  switch (deg)
  {
    case 1:
      if      (m <= 4)
	n = 3;				/* linearer Ansatz		     */
      else
	n = 4;				/* bi-linearer Ansatz		     */
    break;

    case 2:
      if      (m <= 4)
	n = 3;				/* linearer Ansatz		     */
      else if (m <= 6)
	n = 4;				/* bi-linearer Ansatz		     */
      else
	n = 6;				/* quadratischer Ansatz		     */
    break;

    default:
      Error(("CalcLS: Polynomgrad %d nicht unterstuetzt", deg));
    return FALSE;
  }

 *ord = n;				/* Anzahl Polynome zurueck geben     */

  Debug3(("CalcLS: Verwende %d Ansatz-Polynome", n));

  if (m < n)
  {
    Error(("CalcLS: Nur %d Gauss-Punkte: LS-Fit unmoeglich", m));
    return FALSE;
  }

  /*___ Matrix A aufbauen (dies ist die System-Matrix, Groesse m*n) _________*/

  A = MatrixResize(A, MT_Dense, m, n, 0, 0);

#ifdef	USE_NORMALIZED
  weight_min[X] = -1.0 + 2.0 * (weight_min[X] - min[X]) / (max[X] - min[X]);
  weight_min[Y] = -1.0 + 2.0 * (weight_min[Y] - min[X]) / (max[X] - min[X]);
  weight_max[X] = -1.0 + 2.0 * (weight_max[X] - min[X]) / (max[X] - min[X]);
  weight_max[Y] = -1.0 + 2.0 * (weight_max[Y] - min[X]) / (max[X] - min[X]);

  global[X] = -1.0 + 2.0 * (global[X] - min[X]) / (max[X] - min[X]);
  global[Y] = -1.0 + 2.0 * (global[Y] - min[Y]) / (max[Y] - min[Y]);
#endif


  for (i=0 ; i<points ; i++)
  {
    /*___ Punkt in Patch-normalisierten Koordinaten _________________________*/

#ifdef	USE_NORMALIZED
    x = -1.0 + 2.0 * (point[i][X] - min[X]) / (max[X] - min[X]);
    y = -1.0 + 2.0 * (point[i][Y] - min[Y]) / (max[Y] - min[Y]);

#else	/* !USE_NORMALIZED */
    x = point[i][X];
    y = point[i][Y];

#endif	/* USE_NORMALIZED */

#ifdef EXP_WEIGHTED
    weight = SQRT(EXP(-9*(x*x/(weight_max[X]*weight_max[X]) +
		     y*y/(weight_max[Y]*weight_max[Y]))));
#endif
#ifdef DIST_WEIGHTED
    dist_point[X] = x;
    dist_point[Y] = y;
    dist = CalcDist(global, dist_point);

    weight = 1/dist;
#endif
#ifdef	NOT_WEIGHTED
    weight = 1.0;
#endif

    /*___ Least-Squares-Matrix: gewichtete Ansatz-Polynome eintragen ________*/

    switch (n)
    {
      case 3:					/* linearer Ansatz	     */
	MatrixDenseSetVal(A, i+1, 1, 1.0*weight);
	MatrixDenseSetVal(A, i+1, 2, x*weight  );
	MatrixDenseSetVal(A, i+1, 3, y*weight  );
      break;

      case 4:					/* bi-linearer Ansatz	     */
	MatrixDenseSetVal(A, i+1, 1, 1.0*weight);
	MatrixDenseSetVal(A, i+1, 2, x*weight  );
	MatrixDenseSetVal(A, i+1, 3, y*weight  );
	MatrixDenseSetVal(A, i+1, 4, x*y*weight);
      break;

      case 6:					/* quadratischer Ansatz      */
	MatrixDenseSetVal(A, i+1, 1, 1.0*weight);
	MatrixDenseSetVal(A, i+1, 2, x*weight  );
	MatrixDenseSetVal(A, i+1, 3, y*weight  );
	MatrixDenseSetVal(A, i+1, 4, x*y*weight);
	MatrixDenseSetVal(A, i+1, 5, x*x*weight);
	MatrixDenseSetVal(A, i+1, 6, y*y*weight);
      break;
    }

    /*___ "Vektor der rechten Seite" (-> B) auch mit "weight" wichten _______*/

    MatrixMltRow(B, i+1, weight);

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
 * Name       : MeshHistsAtNodes- Projiziert die Historyvariblen an Knoten   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *		hists	  (i  ) - Anzahl der history-Variablen		     *
 *		vnode	  (  o) - Vektor der an die Knoten projezierten Werte*
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 22-07-98	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	MeshHistsAtNodes(
PMesh		mesh,
TCount		hists,
PVector        *vnode)
{
  PElem        *elemarr;
  PElemList	elemlist;
  TIndex	i, j, items;
  PMatrix	B = NULL;
  TCoord	min, max;
  TCount	ord;
  PValue	val;
  TBool		ok = FALSE;

  MeshNodeEACH(mesh, node)

    /*___ Speicher fuer Elementarray initialisieren _________________________*/

    AllocNew(elemarr, PElem, node->elems);

    /*___ alle Elemente, die an 'node' haengen, ins Elementarray ____________*/

    elemlist = node->elem;

    i=0;
    while(elemlist != NULL)
    {
      elemarr[i] = elemlist->data;
      elemlist	 = elemlist->next;
      i++;
    }

    /*___ LS-fit ueber alle history Varibalen _______________________________*/

    ok = TransHistsCalcLS(node->elems, elemarr, &B, min, max, &ord);

    /*___ Speicher fuer val-Feld initialisieren _____________________________*/

    Assert((2*hists == MatrixCols(B)), ("Interner Fehler"));

    items = 2*hists;
    AllocNew(val, TValue, items);

    /*___ LS-fit am Knoten auswerten ________________________________________*/

    ok = ok && TransEvalLS(B, min, max, ord, node->ref, val);

    /*___ berechnete Knotenwerte in vnode speichern _________________________*/

    for(j=0; j<items; j++)
      VectorSetVal(vnode[j], NodeGlobal(node), val[j]);

    /*___ Speicher freigeben ________________________________________________*/

    Free(elemarr);
    Free(val);

  MeshNodeNEXT

  MatrixFree(B);
  return (ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : RemeshPolyFile	- Neue .poly-Datei fuer Remeshing schreiben  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *		boundary  (i  ) - Randbeschreibung			     *
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 26-02-99	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static TBool	RemeshPolyFile(
PMesh		mesh,
PBoundary	boundary)
{
  TBool		ok    = TRUE;

  TCount	verts;
  TVertexArray	vertarr;
  TVertex	vert;
  PVertex	vertp;

  TCount	polys;
  TIndex	poly;
  PIndex	v1    = NULL;
  PIndex	v2    = NULL;
  PIndex	mark  = NULL;

  TBool		first;
  TValue	s;
  TValue	smin;
  TIndex	vmin;

  TIndex	p, v, h, a;
  PBoundaryPart part;

  char		polyname[MAX_FILENAME];
  char		filename[MAX_FILENAME];
  FILE	       *file;
  TBool		pipe;

  FILE	       *date;
  char		today[40];
  
  /*___ Gesamtzahl der Randknoten ermitteln _________________________________*/

  verts = boundary->verts;			/* Fest vorgegebene Punkte   */

  MeshNodeEACH(mesh, node)
    Mark(node) &= ~OM_Used;
  MeshNodeNEXT

  for (p=0 ; p<boundary->parts ; p++)
  {
    if ((part = boundary->part[p]) != NULL)
    {
      if (part->bound && part->verts > 2)	/* Gekruemmte Randkante?     */
      {
        MeshEdgeEACH(mesh, edge)		/* Neue Knoten zaehlen       */
	  if (edge->mark == part->mark)
	  {
	    PNode	node;

	    node = edge->node[0];
	    if ((!(Mark(node) & OM_Used)) && (node->global > boundary->verts))
	    {
	      Mark(node) |= OM_Used;
	      verts++;
	    }
	    node = edge->node[1];
	    if ((!(Mark(node) & OM_Used)) && (node->global > boundary->verts))
	    {
	      Mark(node) |= OM_Used;
	      verts++;
	    }
	  }
	MeshEdgeNEXT
      }
    }
  }

  /*___ Randknoten in Feld 'vertarr' eintragen ______________________________*/

  ArrayNew(vertarr, TVertex, verts);

  for (v=0 ; v<boundary->verts ; v++)		/* Fest vorgegebene Punkte   */
  {
    vert.node   = NodeFromIndex(v+1);
    vert.pos[X] = boundary->vx[v];
    vert.pos[Y] = boundary->vy[v];
    vert.s      = 0.0;
    vert.mark   = 0;
    ArrayAdd(vertarr, vert);

    Assert((FABS(vert.pos[X] - NodeRefX(vert.node)) < INOUTTOL),
           (TXT("Internal error")));
    Assert((FABS(vert.pos[Y] - NodeRefY(vert.node)) < INOUTTOL),
           (TXT("Internal error")));
  }

  for (p=0 ; p<boundary->parts ; p++)		/* Neue Punkte		     */
  {
    if ((part = boundary->part[p]) != NULL)
    {
      if (part->bound && part->verts > 2)	/* Gekruemmte Randkante?     */
      {
        MeshEdgeEACH(mesh, edge)		/* Neue Knoten eintragen     */
	  if (edge->mark == part->mark)
	  {
	    if (Mark(edge->node[0]) & OM_Used)
	    {
	      Mark(edge->node[0]) &= ~OM_Used;
	      vert.node   = edge->node[0];
	      vert.pos[X] = NodeRefX(vert.node);
	      vert.pos[Y] = NodeRefY(vert.node);
	      vert.s      = edge->s[0];
	      vert.mark   = edge->mark;
	      ArrayAdd(vertarr, vert);
	    }
	    if (Mark(edge->node[1]) & OM_Used)
	    {
	      Mark(edge->node[1]) &= ~OM_Used;
	      vert.node   = edge->node[1];
	      vert.pos[X] = NodeRefX(vert.node);
	      vert.pos[Y] = NodeRefY(vert.node);
	      vert.s      = edge->s[1];
	      vert.mark   = edge->mark;
	      ArrayAdd(vertarr, vert);
	    }
	  }
	MeshEdgeNEXT
      }
    }
  }

  /*___ Gesamtzahl der Randstuecke ermitteln ________________________________*/

  polys = 0;
  for (p=0 ; p<boundary->parts ; p++)
  {
    if ((part = boundary->part[p]) != NULL)
    {
      if (part->bound && part->verts > 2)	/* Gekruemmte Randkante?     */
      {
        ArrayEACH(vertarr, TVertex, vert)
	  if (vert->mark == part->mark)
	    polys++;
	ArrayNEXT
      }
      polys += part->verts - 1;
    }
  }

  /*___ Speicher allokieren _________________________________________________*/

  AllocNew(v1  , TIndex, polys);
  AllocNew(v2  , TIndex, polys);
  AllocNew(mark, TIndex, polys);

  /*___ Alle Randstuecke in Polygonsegmente zerlegen ________________________*/

  /*
   * N.B.: Bisher werden nur die den Spline beschreibenden Segmente
   *	   (Strecken zwischen je zwei Punkten) in die Eingabedatei
   *	   uebernommen.
   *	   Verbesserungsmoeglichkeit: Je nach Kruemmung des Splines
   *	   Mehr oder weniger Punkte in die Eingabedatei aufnehmen.
   *
   *       Speziell fuer Remeshing werden auf gekruemmten Kanten weitere
   *	   Knoten dazugenommen.
   */

  poly = 0;
  for (p=0 ; p<boundary->parts ; p++)
  {
    if ((part = boundary->part[p]) != NULL)
    {
      if (part->bound && part->verts > 2)	/* Gekruemmte Randkante?     */
      {
        /*___ Fuer urspruengliche Knoten Randparameter s berechnen __________*/
	
	for (v=0 ; v<part->verts ; v++)
	{
	  vertp = &ArrayAt(vertarr, part->vert[v]);
	  vertp->mark = part->mark;
	  BoundPartProject(part, vertp->node, &vertp->s);
	}

        /*___ Alle Knoten dieses Randstuecks nach s sortiert aufnehmen ______*/
	
	first = TRUE;
	s = 0.0;
	while (s < 1.0-INOUTTOL)
	{
	  /*___ Knoten auf aktuellem Randstueck mit kleinstem s suchen ______*/

	  smin = 2.0;
	  vmin = 0;
	  v    = 1;
	  ArrayEACH(vertarr, TVertex, vert)
	    if (vert->mark == part->mark && vert->s < smin)
	    {
	      smin = vert->s;
	      vmin = v;
	    }
	    v++;
	  ArrayNEXT
	  
	  /*___ Gefundenen Knoten in Polygon eintragen ______________________*/

	  if (vmin > 0)
	  {
	    if (first)
	      v1[poly] = vmin;
	    else
	    {
	      v2[poly-1] = vmin;
	      if ((poly < polys) && (smin < 1.0-INOUTTOL))
		v1[poly] = vmin;
	    }
	    vertp = &ArrayAt(vertarr, vmin-1);
	    vertp->s    = 2.0;			/* Als ungueltig markieren   */
	    vertp->mark = 0;

	    /*___ Polygon-Marker eintragen und zum naechsten Polygon ________*/

	    if ((poly < polys) && (smin < 1.0-INOUTTOL))
	    {
	      mark[poly] = part->mark;
	      poly++;
	    }
	    s = smin;
	  }
	  else
	    s = 1.0;				/* sicherheitshalber beenden */

	  first = FALSE;
	}
      }
      else
      {
	for (v=0 ; v<part->verts-1 ; v++)
	{
	  v1[poly] = part->vert[v  ] + 1;
	  v2[poly] = part->vert[v+1] + 1;
	  if (part->bound)
	    mark[poly] = part->mark;
	  else
	    mark[poly] = 0;
	  poly++;
	}
      }
    }
  }

  /*___ Kopieren der alten .poly-Datei nach .reflevel.poly.org-Datei ________*/

  sprintf(polyname, "%s.%d.poly.org", adapt_.basename, adapt_.reflevel);
  sprintf(filename, "%s.poly", adapt_.basename);
  rename(filename, polyname);

  /*___ Datei oeffnen _______________________________________________________*/

  if (ok)
  {
    if ((file = FileOpenWrite(filename, &pipe)) == NULL)
    {
      Error(("Kann Datei %s nicht schreiben", filename));
      ok = FALSE;
    }
    else
    {
      /*___ Hole aktuelles Datum ____________________________________________*/

      if ((date = popen("date", "r")) == NULL)
	strcpy(today, "(error getting current date)");
      else
      {
	if (fgets(today, sizeof(today)-1, date) == NULL)
	  strcpy(today, "(error getting current date)");

	pclose(date);

	while (today[strlen(today)-1] == '\n')
	  today[strlen(today)-1] = '\0';
      }

      /*___ Kommentar zur Identifikation ____________________________________*/

      fprintf(file, "# TRIANGLE input file, "
		      "automatically generated by PANDAS\n"
		    "# Date:           %s\n"
		    "# Geometry file:  %s\n"
		    "# Identification: %s\n\n",
		    today, boundary->filename, boundary->name);

      /*___ Randpunkte schreiben ____________________________________________*/

      fprintf(file, "# <verts>  <dim>    <attrs>  <markers>\n");
      fprintf(file, "  %-8d %-8d %-8d %-8d\n", verts, DIM, 0, 0);

      fprintf(file, "# <vert>       <x>      <y>\n");
      v = 1;
      ArrayEACH(vertarr, TVertex, vert)
	fprintf(file, "%8d  %8g %8g\n", v, vert->pos[X], vert->pos[Y]);
        v++;
      ArrayNEXT

      /*___ Polygonsegmente schreiben _______________________________________*/

      fprintf(file, "#\n");
      fprintf(file, "# <polys>  <markers>\n");
      fprintf(file, "  %-8d %-8d\n", polys, 1);

      fprintf(file, "# <poly>      <v1>     <v2>  <marker>\n");
      for (p=0 ; p<polys ; p++)
	fprintf(file, "%8d  %8d %8d  %8d\n", p+1, v1[p], v2[p], mark[p]);

      /*___ Loecher schreiben _______________________________________________*/

      fprintf(file, "#\n");
      fprintf(file, "# <holes>\n");
      fprintf(file, "  %-8d\n", boundary->holes);

      fprintf(file, "# <hole>       <x>      <y>\n");
      for (h=0 ; h<boundary->holes ; h++)
	fprintf(file, "%8d  %8g %8g\n", h+1, boundary->hx[h], boundary->hy[h]);

      /*___ Constraints schreiben ___________________________________________*/

      fprintf(file, "#\n");
      fprintf(file, "# <constraints>\n");
      fprintf(file, "  %-8d\n", boundary->areas);

      fprintf(file, "# <constraint> <x>      <y>    <attr>    <area>\n");
      for (a=0 ; a<boundary->areas ; a++)
	fprintf(file, "%8d  %8g %8g  %8d  %8g\n",
		      a+1, boundary->ax[a], boundary->ay[a],
			   boundary->aa[a], boundary->ac[a]);

      /*___ Datei schliessen ________________________________________________*/

      FileClose(file, pipe);
    }
  }

  /*___ Speicher freigeben __________________________________________________*/

  ArrayFree(vertarr);
  Free(v1);
  Free(v2);
  Free(mark);

  return ok;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : RemeshAdapt	- Adaptivit"at mit neuem Netz		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Netz					     *
 *	      timefirstref(i  ) - erstes remeshing in diesem Zeitschritt     *
 *									     *
 * Return     : TBool		- Waren Aenderungen am Netz?		     *
 *									     *
 * Revisions  : 25-06-98	- written by Martin Ammann		     *
 *		13-01-99	- P.E.: Ueberarbeitung, neue Datenstrukturen *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		RemeshAdapt(
PMesh		mesh,
TBool		timefirstref)
{
  PMesh		new_mesh;
  FILE	       *f;
  TBool		p, ok;
  TValue	area, sizef, area_old;
  PVarDef	vardef;
  TIndex	index;
  char		areaname[MAX_FILENAME], cmd[30];
  char		filename[MAX_FILENAME];
  char		nodename[MAX_FILENAME];
  PQuadTree	tree;
  PQuadNode	treenode;
  TValue	x, y, w, h, com_x, com_y;
  PElem		elem;
  TValue	order, relax;

  ok	 = TRUE;

  /*=========================================================================*\
   * I. Als ERSTES die alten Daten des Solvers freigeben		     *
  \*=========================================================================*/

  DaeDone(&mainDaeData_);
  mesh->time_ok     = FALSE;
  mesh->initialized = FALSE;

  /*
   * N.B.: Dies MUSS hier passieren, damit die neu generierten Elemente
   *	   nicht eine "Barriere" im Hauptspeicher bilden.
   *	   Ansonsten reicht naemlich das "Loch" im Heap, was durch frei-
   *	   geben der JAC-Matrix (incl. Vorkonditionierung bei iterativen
   *	   Loesern) entsteht nach der Adaption gerade nicht mehr fuer die
   *	   neue (groessere!) Matrix und bleibt brach liegen.
   *	   Folge: Immenser Speicherbedarf, da malloc/free keine Garbage-
   *	   Collection durchfuehrt, sondern neuen Speicher immer hinten
   *	   dranhaengt!
   */


  /*=========================================================================*\
   * II. AREA-File schreiben und neues Netz generieren			     *
  \*=========================================================================*/

  adapt_.reflevel++;

  /*___ Ermittlung der Ordnung der Ansatzfunktion (Verw. als Konv.ord.) _____*/

  elem = MeshFirstElem(mesh);
  switch(ShapeTrans(elem->shape)->type)
  {
    case BT_Plate3:
    case BT_Axial3:
    case BT_Plate4:
    case BT_Axial4: order = 1.0;	break;		/* lineare Ans"atze  */

    case BT_Plate6:
    case BT_Axial6:
    case BT_Plate8:
    case BT_Axial8: order = 2.0;	break;		/* quadr. Ans"atze   */

    default:
      Error((TXT("RemeshAdapt: Shape type %s not supported"),
	     ShapeTrans(elem->shape)->name));
      adapt_.reflevel--;
      DaeStart(&mainDaeData_);
      return FALSE;
  }

  if (adapt_.order > MACHEPS)		/* benutzer-definierte Konv.ord.?    */
    order = adapt_.order;

  /*___ Relaxationsfaktor k nach Zienkiewicz und Zhu ________________________*/

  relax = POW(adapt_.esafety, 1.0/order);

  /*___ Knoten-Koordinaten schreiben ________________________________________*/

  sprintf(nodename, "%s.%d.node", adapt_.basename, adapt_.reflevel);
  sprintf(filename, "%s.%d.node.org", adapt_.basename, adapt_.reflevel);
  rename(nodename, filename);
  f = FileOpenWrite(nodename, &p);
  fprintf(f, "%-4d %-2d %-2d %d\n", MeshNodes(mesh), DIM, 0, 0);
  MeshNodeEACH(mesh, node)
    fprintf(f, "%4d    %.17g  %.17g\n",
	       NodeGlobal(node), NodeRefX(node), NodeRefY(node));
  MeshNodeNEXT
  fprintf(f, "# Generated by PANDAS: projected node coordinates\n");
  FileClose(f, p);

  /*___ Neues .poly-File schreiben __________________________________________*/

  if (!RemeshPolyFile(mesh, boundary_))
  {
    adapt_.reflevel--;
    DaeStart(&mainDaeData_);
    return FALSE;
  }

  /*___ Area-File fuer Netzgenerator TRIANGLE schreiben _____________________*/

  Message((TXT("RemeshAdapt: generating AREA-File no.%d"), adapt_.reflevel));

  sprintf(areaname, "%s.%d.area", adapt_.basename, adapt_.reflevel);
  f = FileOpenWrite(areaname, &p);
  fprintf(f, "%d\n", MeshElems(mesh));
  MeshElemEACH(mesh, elem)
    index    = ElemNumber(elem);

    /*___ Groessenveraenderung holen und mit egrowth beschraenken ___________*/

    sizef    = VectorGetVal(adapt_.sizef, index);
    sizef    = MIN(adapt_.egrowth, sizef);

    /*
     * eshrink wird bereits in MeshEstim beruecksichtigt
     */

    /*___ Neue Soll-Elementflaeche berechnen ________________________________*/

    area_old = VectorGetVal(adapt_.evol , index);
    area     = sizef * area_old;
    area     = relax * area;

    /*___ Absolute Elementgroesse nach oben begrenzen _______________________*/

    area = MIN(adapt_.emax*adapt_.gvol, area);

    /*
     * emin wird bereits in MeshEstim beruecksichtigt
     */

    /*___ Neue Soll-Elementflaeche schreiben ________________________________*/

    fprintf(f, "%d\t%14.7e\n", index, area);
  MeshElemNEXT
  FileClose(f, p);

  /*___ Neues Netz wird generiert ___________________________________________*/

  new_mesh = TriangleMeshGen(boundary_,
			     adapt_.basename,
			     adapt_.options,
			     adapt_.reflevel);

  /*___ Fehler? Dann melden und raus! _______________________________________*/

  if (new_mesh == NULL)
  {
    adapt_.reflevel--;
    DaeStart(&mainDaeData_);
  }
  else
  {
    /*___ Alles ok, neues Netz setzen _______________________________________*/

    if (timefirstref)			/* Erstes Remeshing im Zeitschritt?  */
    {
      MeshFree(old_mesh);		/* Dann altes Netz merken!	     */
      old_mesh = mesh_;
    }
    else
      MeshFree(mesh_);

    mesh_ = new_mesh;			/* Neues Netz wird ab sofort verw.!  */

    MeshDofsAlloc(mesh_);

    /*=======================================================================*\
     * III. PANDAS mit neuem Netz initialisieren			     *
    \*=======================================================================*/

    /*___ Randbedinungen ausrechnen _________________________________________*/

    NodeEACH(node)
      if (!BoundaryCondEval(node, mainDaeData_.sca.t))
	Error(("Fehler beim Auswerten der Randbedingungen an Knoten %d",
	       node->global));
    NodeNEXT

    /*___ Initialisierung des PANDAS-Kerns mit neuem Netz ___________________*/

    MainAllInit(mesh_);

    /*___ Allokieren der internen Variablen _________________________________*/

    Message(("Allokiere interne Variablen ..."));
    ElemEACH(elem)
      if (ElemVars(elem) > 0)
	ElemVarsAlloc(elem, ElemVars(elem));
    ElemNEXT

    /*=======================================================================*\
     * IV. Daten auf neues Netz transferieren				     *
    \*=======================================================================*/

    elem = MeshFirstElem(mesh_);

    if (elem->hist != NULL)				/* Transfer noetig ? */
    {
      /*___ Zuerst den QUADTREE des alten Netzes erstellen ... ______________*/

      /*    Bounding-Box des QUAD-TREE's ermitteln			     */

      x    = (old_mesh->geo.bbmin[X] + old_mesh->geo.bbmax[X])/2;
      y    = (old_mesh->geo.bbmin[Y] + old_mesh->geo.bbmax[Y])/2;
      w    =  FABS(old_mesh->geo.bbmax[X] - old_mesh->geo.bbmin[X]);
      h    =  FABS(old_mesh->geo.bbmax[Y] - old_mesh->geo.bbmin[Y]);

      tree = QuadTreeCreate(x, y, w, h);

      /*    Baum erstellen						     */

      MeshElemEACH(old_mesh, elem)	/* Schwerpunkt des Elements berechnen*/
	com_x = com_y = ZERO;
	ElemNodeEACH(elem, node)
	  com_x += node->ref[X];
	  com_y += node->ref[Y];
	ElemNodeNEXT
	com_x /= (double)ElemNodes(elem);
	com_y /= (double)ElemNodes(elem);

	treenode = QuadNodeCreate((Pointer)elem, (float)com_x, (float)com_y);

	if (!QuadTreeInsert(tree, treenode))
	{
	  Warning(("RemeshAdapt: Punkt (%4f,%4f) schon vorhanden",
		    com_x, com_y));
	  Free(treenode);
	}
      MeshElemNEXT

      /*___ Transfer der Knotenvariablen ____________________________________*/

      ok = TransferDOF(tree);

      /*___ Transfer der Elementvariablen ___________________________________*/

      ok = ok && TransferVAR1(tree);

      /*___ QUADTREE faellen ________________________________________________*/

      QuadTreeFree(tree, tree->root);
      Free(tree);

      if (!ok)
      {
	Warning((TXT("RemeshAdapt: fatal error during data transfer")));
	errbrk_ = TRUE;
      }
    }
  }

  if (!ok)
  {
    Warning((TXT("RemeshAdapt: fatal error during mesh generation")));
    errbrk_ = TRUE;
  }

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : RemeshMeshRead	- Netz laden				     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : basename  (i  ) - Problemname				     *
 *		reflevel  (i  ) - refinement-level
 *									     *
 * Return     : TBool		-					     *
 *									     *
 * Revisions  : 18-09-98	- Hackversion MA			     *
 *		27-10-98	- Ueberarbeitung MA			     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		RemeshMeshRead(
char	       *basename,
TIndex		reflevel)
{
  PMesh		new_mesh, mesh_old;
  TBool		ok;
  TShapeType	defshape;
  TPhysType	defphys;
  PShapeDef	shape;

  /*___ Als ERSTES die alten Daten des Solvers freigeben ____________________*/

  DaeDone(&mainDaeData_);
  mesh_->time_ok     = FALSE;
  mesh_->initialized = FALSE;

  /*
   * N.B.: s.o.
   */

  /*___ Physik und Ansatz bestimmen _________________________________________*/

  defshape = boundary_->as[0];

  Return((defshape != ST_None),
	 ("Ansatz nicht gefunden !!"), FALSE);

  shape = &shapeDef_[defshape];
  Return((ShapeNodes(shape) == 3 || ShapeNodes(shape) == 6),
	 ("Nur 3- oder 6-knotige Dreiecke"), FALSE);

  defphys  = boundary_->ap[0];

  Return((defphys != PT_None),
	 ("Physik nicht gefunden !!"), FALSE);

 /*___ Altes Netz zwischenspeichern, neues Netz anlegen _____________________*/

  mesh_old = mesh_;
  mesh_    = NULL;
  MeshInit();
  new_mesh = mesh_;

  /*___ Damit in TriangleReadXXX auch das richtige Netz gelesen wird ... ____*/

  reflevel--;

  /*___ Beginn: Einlesen des gewuenschten Netzes ____________________________*/

  ok = TRUE;

  /*___ Knoten-Datei (Ausgabe von TRIANGLE) einlesen ________________________*/

  ok = ok && TriangleReadNodes(boundary_, basename, reflevel);

  /*___ Element-Datei (Ausgabe von TRIANGLE) einlesen _______________________*/

  ok = ok && TriangleReadElems(boundary_, basename,
			       reflevel, defshape, defphys);

  /*___ Kanten-Datei (Ausgabe von TRIANGLE) einlesen ________________________*/

  ok = ok && TriangleReadEdges(boundary_, basename, reflevel);

  /*___ Altes Netz wiederherstellen _________________________________________*/

  mesh_ = mesh_old;

  /*___ Bei Fehler neues Netz freigeben, sonst altes Netz freigeben und  ____*/
  /*___ alles initialisieren ________________________________________________*/

  if (!ok)
  {
    MeshFree(new_mesh);
    Error(("Fehler beim Lesen des Netzes"));
  }
  else
  {
    MeshFree(mesh_);
    mesh_ = new_mesh;

    MeshDofsAlloc(mesh_);

    /*___ Randbedinungen ausrechnen _________________________________________*/

    NodeEACH(node)
      if (!BoundaryCondEval(node, mainDaeData_.sca.t))
	Error(("Fehler beim Auswerten der Randbedingungen an Knoten %d",
		node->global));
    NodeNEXT

    /*___ Initialisierung des PANDAS-Kerns mit neuem Netz ___________________*/

    MainAllInit(mesh_);

    /*___ Allokieren der internen Variablen _________________________________*/

    Message(("Allokiere interne Variablen ..."));
    ElemEACH(elem)
      if (ElemVars(elem) > 0)
	ElemVarsAlloc(elem, ElemVars(elem));
    ElemNEXT
  }

  return (ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : RemeshDone	- Beenden des Moduls			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 27-07-98	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		RemeshDone()
{
  MeshFree(old_mesh);
}

#endif	/* DIM==2 */		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

/*______________________________ End of File ________________________________*/
