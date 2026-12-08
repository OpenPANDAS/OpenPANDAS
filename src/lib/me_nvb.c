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
 *	Module:		MeshNVB
 *	Description:	Meshing using "newest vertex bisection"
 *
 *	File name:	$RCSfile: me_nvb.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_nvb.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_nvb.c,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.11  1999/02/27 20:23:21  ellsiepe
 * - Ueberarbeitung der Macro-Texte
 * - Zuweisung der Freiheitsgrade (vgl. MeshDofsAssign) mit stark verbessertem
 *   Algorithmus: O(n) statt O(n^2) !
 *
 * Revision 3.10  1999/02/19 16:58:15  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.9  1999/02/02 09:43:16  ammann
 * Namesaenderung: MAX_S -> MAX_STAGES (wegen UG-Schnittstelle)
 *
 * Revision 3.8  1998/12/01 19:27:34  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.7  1998/09/13 13:14:11  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
 * Revision 3.6  1998/09/04 15:17:38  ellsiepe
 * Interpolation History doch mit INTER_HISTS_PATCH, da numerische Diffusion
 * an den Kanten eher fuer Netzunabhaengigkeit sorgt ...
 *
 * Revision 3.5  1998/09/04 08:17:11  ellsiepe
 * Interpolation der History-Variablen: nur im Vater-El. (INTER_HISTS_ELEM)
 * Beim Freigeben der History-Variablen auf NULL-Pointer abfragen (Linux!)
 *
 * Revision 3.4  1998/08/12 08:50:01  ellsiepe
 * Kopplung Zeit-/Ortsadaptivitaet ueberarbeitet
 *
 * Revision 3.3  1998/06/30 10:27:42  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.2  1998/02/27 14:16:37  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.1  1997/10/06 16:16:07  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.2  1997/09/23 14:18:08  ellsiepe
 * Bug beim Vergroebern: Endlosschleife wegen falschem Listen-Nachfolger
 * Freigeben int.Var./Hist.var. von verfeinerten Elementen (Speicherbedarf!)
 *
 * Revision 3.0.2.1  1997/09/03 15:29:23  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Ortsadaptivitaet: Speicherloecher entfernt
 * Speicherstatistik: Verwendung von MemENTER/MemLEAVE
 *
 * Revision 3.0  1997/08/27 16:51:42  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.8  1997/08/27  16:49:27  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.7  1997/08/26  16:12:24  ellsiepe
 * Neues Macro "refine" fuer regelmaessige Verfeinerung
 *
 * Revision 2.6  1997/08/07  11:52:44  ellsiepe
 * Compiler-Warnungen von GCC (Linux) bereinigt
 *
 * Revision 2.5  1997/06/23 17:11:27  ellsiepe
 * Verwendung von ZERO statt 0.0
 *
 * Revision 2.4  1997/06/19 11:33:21  ellsiepe
 * Daten-Projektion nur durchfuehren, wenn Aenderungen am Netz waren
 * Nach der Netz-Adaptivitaet neue Daten anzeigen (MainDisplay)
 *
 * Revision 2.3  1997/06/15 16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.2  1997/05/14 16:14:02  ellsiepe
 * Interpolation/Extrapolation der History-Variablen
 * Funktion BoundEval gibt "ok" statt "nodes" zurueck
 *
 * Revision 2.1  1997/05/10  19:43:28  ellsiepe
 * Verwendung der Debug?-Makros (Debug-Level)
 * Korrektur der Kanten-Liste (neue innere Element-Kanten!)
 * Korrektur der Anzahl-Bestimmung und Max.Index-Bestimmung
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.2  1997/04/01  15:08:53  ellsiepe
 * Vergroebern: Dreieck richtig ausklinken (Funktion UnsectTriangle)
 *
 * Revision 1.1  1997/02/28  14:52:08  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: me_nvb.c,v 4.0 1999/12/22 11:37:05 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

#if	(DIM==2)

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "me_nvb.h"			/* prototyping			     */
#include "basis.h"
#include "boundary.h"
#include "daesolve.h"
#include "error.h"
#include "files.h"
#include "macro.h"
#include "main.h"
#include "text.h"
#include "me_tra.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

/*------------- Interpolation History-Variablen -----------------------------*/

#undef	INTER_HISTS_ELEM		/* Nur im Vater-Element seblst	     */
#define INTER_HISTS_PATCH		/* In allen Nachbarn des Vaters      */

#if	(DIM==2)
#define MAX_VALUES	9*7
#endif

#if	(DIM==3)
#define MAX_VALUES	27*10
#endif

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define SWAP_INT(i1,i2) { int	help = i1; i1 = i2; i2 = help; }
#define SWAP_PTR(p1,p2) { void *help = p1; p1 = p2; p2 = help; }

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TIndex	node11[] = {4, 0, 1, 8, 7, 5};	/* Knoten-Indizes der vier   */
static	__thread TIndex	node12[] = {4, 2, 0, 6, 9, 8};	/* Sub-Elemente		     */
static	__thread TIndex	node21[] = {4, 1, 3, 5,10,11};
static	__thread TIndex	node22[] = {4, 3, 2,11,12, 6};
static	__thread TIndex	edge11[] = {0, 3, 1};		/* Kanten-Indizes der vier   */
static	__thread TIndex	edge12[] = {2, 1, 4};		/* Sub-Elemente		     */
static	__thread TIndex	edge21[] = {5, 6, 3};
static	__thread TIndex	edge22[] = {7, 4, 6};

static	__thread TBool	inDone	 = FALSE;		/* Aufruf aus BisectDone()?  */

static	__thread PMesh	currMesh = NULL;		/* Aktuelles Netz	     */

static	__thread TCount	childRef = 0;			/* Kinder zur Verfeinerung?  */

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

#ifdef	EBUG

/*---------------------------------------------------------------------------*\
 *		Debugging: Alle Kanten-Informationen ausgeben		     *
\*---------------------------------------------------------------------------*/
static	void	PrintEdgeInfo(
PEdge		edge)
{
  Debug(("Kante %3d: n=(%3d,%3d,%3d), e=(%3d(%d),%3d(%d))",
	 edge->number,
	 edge->node[0]->global,
	 edge->node[1]->global,
	 edge->node[2] ? edge->node[2]->global : -1,
	 edge->elem[0]->number,
	 edge->edge[0],
	 edge->elem[1] ? edge->elem[1]->number : -1,
	 edge->edge[1]));
}

/*---------------------------------------------------------------------------*\
 *		Debugging: Alle Knoten-Informationen ausgeben		     *
\*---------------------------------------------------------------------------*/
static	void	PrintNodeInfo(
PNode		node)
{
  char		msg[256];
  char	       *s;
  PNode		node2;

  s = msg;
  NodeElemEACH(node, elem)
    s += sprintf(s, " %3d", elem->number);
  NodeElemNEXT
  Debug(("Kn. %3d, Elemente: %s", node->global, msg));

  if (node->edges > 1)			/* Kein Mittelknoten?		     */
  {
    s = msg;
    NodeEdgeEACH(node, edge)
      node2 = edge->node[0] == node ? edge->node[1] : edge->node[0];
      s += sprintf(s, " %3d", node2->global);
    NodeEdgeNEXT
    Debug(("Kn. %3d, Nachbarn: %s", node->global, msg));
  }
}

/*---------------------------------------------------------------------------*\
 *		Debugging: Alle Element-Informationen ausgeben		     *
\*---------------------------------------------------------------------------*/
static	void	PrintElemInfo(
PElem		elem)
{
  char		msg[256];
  char	       *s;
  TIndex	i;

  s = msg;
  ElemNodeEACH(elem, node)
    s += sprintf(s, "%3d ", node->global);
  ElemNodeNEXT

  Debug(("El. %3d, Knoten : %s", elem->number, msg));

  i = 1;
  ElemEdgeEACH(elem, edge)
    Debug(("El. %3d, Kante %d: n=(%3d,%3d,%3d), e=(%3d,%3d)",
	   elem->number,
	   i,
	   edge->node[0]->global,
	   edge->node[1]->global,
	   edge->node[2] ? edge->node[2]->global : -1,
	   edge->elem[0]->number,
	   edge->elem[1] ? edge->elem[1]->number : -1));
    i++;
  ElemEdgeNEXT
}

#endif	/* EBUG */

/*---------------------------------------------------------------------------*\
 *		"Besuchs-Funktionen" fuer Netz-Objekte			     *
\*---------------------------------------------------------------------------*/
static	void	ObjMarkUsed(PObject object, PIndex data)
{
  Mark(object) |=  OM_Used;
}

static	void	ObjMarkUnused(PObject object, PIndex data)
{
  Mark(object) &= ~OM_Used;
}

static	void	ObjCount(PObject object, PCount count)
{
  (*count)++;
}

static	void	ObjCountIfUnused(PObject object, PCount count)
{
  if (!(Mark(object) & OM_Used))
  {
    (*count)++;
    ObjMarkUsed(object, NULL);
  }
}

static	void	ObjMaxNumber(PObject object, PIndex number)
{
  *number = MAX(*number, object->number);
}

/*---------------------------------------------------------------------------*\
 *		Zaehle alle Knoten im Netz				     *
\*---------------------------------------------------------------------------*/
static	TCount	CountNodes(
PMesh		mesh)
{
  TCount	count = 0;

  MeshNodeEACH(mesh, node)
    count++;
  MeshNodeNEXT

  return count;
}

/*---------------------------------------------------------------------------*\
 *		Zaehle alle Elemente im Netz (gesamter Baum)		     *
\*---------------------------------------------------------------------------*/
static	TCount	CountElems(
PMesh		mesh)
{
  TCount	count = 0;

  /*___ Alle Elemente sind im Baum des Ausgangsnetzes _______________________*/

  StartMeshElemEACH(mesh, elem)
    ElemTreePreorder(elem, &count, ObjCount);
  StartMeshElemNEXT

  return count;
}

/*---------------------------------------------------------------------------*\
 *		Zaehle alle Kanten im Netz (gesamter Baum)		     *
\*---------------------------------------------------------------------------*/
static	TCount	CountEdges(
PMesh		mesh)
{
  TCount	count = 0;

  /*___ Alle Kanten sind im Baum des Ausgangsnetzes _________________________*/

  StartMeshEdgeEACH(mesh, edge)
    EdgeTreePreorder(edge, &count, ObjCount);
  StartMeshEdgeNEXT

  return count;
}

/*---------------------------------------------------------------------------*\
 *		Bestimme groesste benutze Knoten-Nummer im Netz		     *
\*---------------------------------------------------------------------------*/
static	TIndex	MaxNodeNumber(
PMesh		mesh)
{
  TIndex	number = 0;

  MeshNodeEACH(mesh, node)
    number = MAX(number, node->global);
  MeshNodeNEXT

  return number;
}

/*---------------------------------------------------------------------------*\
 *		Bestimme groesste benutze Element-Nummer (gesamter Baum)     *
\*---------------------------------------------------------------------------*/
static	TIndex	MaxElemNumber(
PMesh		mesh)
{
  TIndex	number = 0;

  /*___ Elemente im Ausgangsnetz durchgehen _________________________________*/

  StartMeshElemEACH(mesh, elem)
    ElemTreePreorder(elem, &number, ObjMaxNumber);
  StartMeshElemNEXT

  return number;
}

/*---------------------------------------------------------------------------*\
 *		Bestimme groesste benutze Kanten-Nummer (gesamter Baum)      *
\*---------------------------------------------------------------------------*/
static	TIndex	MaxEdgeNumber(
PMesh		mesh)
{
  TIndex	number = 0;

  /*___ Kanten im Ausgangsnetz durchgehen ___________________________________*/

  StartMeshEdgeEACH(mesh, edge)
    EdgeTreePreorder(edge, &number, ObjMaxNumber);
  StartMeshEdgeNEXT

  return number;
}

/*---------------------------------------------------------------------------*\
 *		Erzeuge eine neue Kante mit Default-Werten aus Vater	     *
\*---------------------------------------------------------------------------*/
static	PEdge	CreateEdgeChild(
PEdge		parent,
PNode		node1,
PNode		node2,
PNode		node3,
TValue		s1,
TValue		s2,
TValue		s3)
{
  PEdge		edge;
  TIndex	index;

  AllocNew(edge, TEdge, 1);				/* Neue Kante ...    */
  currMesh->geo.edges++;				/* ... mitzaehlen    */
  index		 = ++currMesh->geo.edmax;		/* ... letzte Nummer */

  TypeOf(edge)	 = OT_Edge;				/* Objekt-Typ setzen */
  edge->number	 = index;				/* Nummer     merken */

  if (parent != NULL)
    edge->mark	 = parent->mark;			/* Erbe Randstueck   */
  else
    edge->mark	 = 0;					/* Innere Kante      */
  edge->s[0]	 = s1;
  edge->s[1]	 = s2;
  edge->s[2]	 = s3;

  edge->node[0]  = node1;				/* Knoten 1   merken */
  edge->node[1]  = node2;				/* Knoten 2   merken */
  edge->node[2]  = node3;				/* Mittelkn.  merken */

  NodeEdgeAdd(node1, edge);				/* Kante an Knoten 1 */
  NodeEdgeAdd(node2, edge);				/* Kante an Knoten 2 */
  if (node3 != NULL)
    NodeEdgeAdd(node3, edge);				/* Kante an Mittelkn.*/

  edge->elem[0]  = NULL;				/* Elemente loeschen */
  edge->elem[1]  = NULL;

  edge->parent	 = parent;				/* Vater merken      */
  edge->child[0] = NULL;				/* Noch keine Kinder */
  edge->child[1] = NULL;
  edge->child[2] = NULL;
  edge->child[3] = NULL;

  return(edge);
}

/*---------------------------------------------------------------------------*\
 *		Erzeuge ein neues Element mit Default-Werten aus Vater	     *
\*---------------------------------------------------------------------------*/
static	PElem	CreateElemChild(
PElem		parent)
{
  PElem		elem, child;
  TIndex	index;

  AllocNew(elem, TElem, 1);				/* Neues Element ... */
  currMesh->geo.elems++;				/* ... mitzaehlen    */
  index		  = ++currMesh->geo.elmax;		/* ... letzte Nummer */

  TypeOf(elem)	  = OT_Elem;				/* Objekt-Typ setzen */
  elem->number	  = index;				/* Nummer merken     */

  elem->dofs	  = parent->dofs;			/* Erbe  DOFs	     */
  elem->shape	  = parent->shape;			/* Erbe  Formfunktion*/
  elem->phys	  = parent->phys;			/* Erbe  Physik      */
  elem->mat	  = parent->mat;			/* Erbe  Material    */

  elem->hist	  = NULL;				/* Keine History-V.! */
  elem->var	  = NULL;				/* Keine interne V.! */

  elem->nodes	  = 0;					/* Keine Knoten      */
  AllocNew(elem->node, PNode, ElemShapeNodes(elem));	/* Neues Knotenfeld  */

#if	(DIM==2)
  elem->edges	  = parent->edges;			/* Erbe  Kantenzahl  */
  AllocNew(elem->edge, PEdge, ElemShapeEdges(elem));	/* Neues Kantenfeld  */
#endif

  elem->parent	  = parent;				/* Merke Vater	     */
  elem->child	  = NULL;				/* Noch keine Kinder */
  elem->next	  = NULL;

  if (parent->child == NULL)				/* Noch keine Kinder?*/
    parent->child = elem;				/* Dann erstes Kind! */
  else
  {
    child = parent->child;				/* Sonst ans Ende    */
    while (child->next != NULL)
      child = child->next;
    child->next   = elem;
  }

  ElemVarsAlloc(elem, ElemVars(elem));			/* Speicher fuer i.V.*/

  Mark(elem) |= OM_Changed;				/* Element ist neu   */

  return(elem);
}

#ifdef	INTER_HISTS_ELEM
/*---------------------------------------------------------------------------*\
 *		Interpoliere die History-Variablen (parent -> children)      *
\*---------------------------------------------------------------------------*/
static	TBool	InterElemHists(
PElem		parent)
{
  TBool		ok    = TRUE;
  TCount	hists = ElemHists     (parent  );
  TCount	count = ElemGaussCount(parent,0);
  PElem		child;

  /*___ Gibt es etwas zu tun? _______________________________________________*/

  if (hists > 0 && parent->child != NULL)
  {
    /*___ Konsistenz-Pruefung bei -DEBUG ____________________________________*/

#ifdef	EBUG
    for (child = parent->child ; child != NULL ; child = child->next)
    {
      Assert((hists == ElemHists     (child  )), ("INTERNER FEHLER"));
      Assert((count == ElemGaussCount(child,0)), ("INTERNER FEHLER"));
    }
#endif

    /*___ Speicher fuer History-Variablen allokieren ________________________*/

    for (child = parent->child ; child != NULL ; child = child->next)
    {
      Allocate(child->hist   , PValue, 2);
      AllocNew(child->hist[0], TValue, hists*count);
      AllocNew(child->hist[1], TValue, hists*count);
    }

    /*
     * N.B.: Makros ElemHistOldQ/QP (s.u.) greifen auf hist-Felder 0 und 1 zu!
     */

    /*___ Je nach Anzahl GP verschiedene Interpolation ______________________*/

    switch (count)
    {
      /*---------------------------------------------------------------------*/
      case 1:	/*--- 1 Gauss-Punkt: Daten direkt kopieren ------------------*/
      /*---------------------------------------------------------------------*/
      {
	PValue	parent_value = ElemHistOldQ (parent, 0);
	PValue	parent_deriv = ElemHistOldQP(parent, 0);
	PValue	child_value;
	PValue	child_deriv;
	TIndex	j;

	for (child = parent->child ; child != NULL ; child = child->next)
	{
	  child_value = ElemHistOldQ (child, 0);
	  child_deriv = ElemHistOldQP(child, 0);

	  for (j=0 ; j<hists ; j++)
	  {
	    child_value[j] = parent_value[j];
	    child_deriv[j] = parent_deriv[j];
	  }
	}
      }
      break;

      /*---------------------------------------------------------------------*/
      default:	/*--- n Gauss-Punkte: Least Squares Fit ---------------------*/
      /*---------------------------------------------------------------------*/
      {
	PMatrix B = NULL;
	TCoord	min, max;
	TCount	ord;

	ok = TransHistsCalcLS(1, &parent, &B, min, max, &ord);

	for (child = parent->child ; ok && child != NULL ; child = child->next)
	  ok = TransHistsEvalLS(   child,  B, min, max,  ord);

	MatrixFree(B);
      }
      break;
    }
  }

  return ok;
}
#endif	/* INTER_HISTS_ELEM */

#ifdef	INTER_HISTS_PATCH
/*---------------------------------------------------------------------------*\
 *		Interpoliere die History-Variablen (parent -> children)      *
\*---------------------------------------------------------------------------*/
static	TBool	InterElemHists(
PElem		parent)
{
  TBool		ok    = TRUE;
  TCount	hists = ElemHists     (parent  );
  TCount	count = ElemGaussCount(parent,0);
  PMatrix	B     = NULL;
  TCount	elems;
  PElem        *elemarr;
  TCoord	min, max;
  TCount	ord;
  TIndex	i, j;
  PElem		child;
  TBool		found;

  /*___ Gibt es etwas zu tun? _______________________________________________*/

  if (hists > 0 && parent->child != NULL)
  {
    /*___ Konsistenz-Pruefung bei -DEBUG ____________________________________*/

#ifdef	EBUG
    for (child = parent->child ; child != NULL ; child = child->next)
    {
      Assert((hists == ElemHists     (child  )), ("INTERNER FEHLER"));
      Assert((count == ElemGaussCount(child,0)), ("INTERNER FEHLER"));
    }
#endif

    /*___ Speicher fuer History-Variablen allokieren ________________________*/

    for (child = parent->child ; child != NULL ; child = child->next)
    {
      Allocate(child->hist   , PValue, 2);
      AllocNew(child->hist[0], TValue, hists*count);
      AllocNew(child->hist[1], TValue, hists*count);
    }

    /*
     * N.B.: Makros ElemHistOldQ/QP (s.u.) greifen auf hist-Felder 0 und 1 zu!
     */

    /*=======================================================================*\
     *	  Least Squares Fit im Patch um das Vater-Element		     *
    \*=======================================================================*/

    /*___ Nachbarn zaehlen und Feld elemarr allokieren ______________________*/

    elems = 1;					/* Element selbst auch dazu! */
    for (j=0 ; j<parent->edges ; j++)
      if (parent->edge[j]->elem[1] != NULL)	/* Nachbar vorhanden?	     */
	elems++;

    AllocNew(elemarr, PElem, elems);

    /*___ Alle Patch-Elemente in elemarr eintragen __________________________*/

    i = 0;
    elemarr[i++] = parent;
    for (j=0 ; j<parent->edges ; j++)
    {
      PEdge	edge = parent->edge[j];
      if (edge->elem[1] != NULL)		/* Nachbar vorhanden?	     */
	elemarr[i++] = edge->elem[0] == parent ? edge->elem[1] : edge->elem[0];
    }

#ifdef	EBUG
    Message((TXT("InterElemHists: neighbours of %d"), parent->number));
    for (j=1 ; j<elems ; j++)
      Message((TXT("neighbour %d: %d"), j, elemarr[j]->number));
#endif

#ifdef	DIES_SIND_DIE_KNOTEN_NACHBARN

    /*___ Nachbarn in Feld elemarr sammeln __________________________________*/

    elems = 0;					/* Element selbst auch dazu! */
    AllocNew(elemarr, PElem, elems+1);
    elemarr[elems++] = parent;

    ElemNodeEACH(parent, node)			/* elem2 hat Nachbar-Elemente*/
      NodeElemEACH(node, elem2)
	found = FALSE;				/* Element schon vorhanden?  */
	for (j=0 ; !found && j<elems ; j++)
	  if (elemarr[j] == elem2)
	    found = TRUE;

	if (!found)				/* Nein, dann eintragen!     */
	{
	  Allocate(elemarr, PElem, elems+1)
	  elemarr[elems++] = elem2;
	}
      NodeElemNEXT
    ElemNodeNEXT

#endif	/* DIES_SIND_DIE_KNOTEN_NACHBARN */

    /*___ Least Squares Fit durch GP des Patch legen und auswerten __________*/

    ok = TransHistsCalcLS(elems, elemarr, &B, min, max, &ord);

    for (child = parent->child ; ok && child != NULL ; child = child->next)
      ok = TransHistsEvalLS(child, B, min, max,  ord);

    /*___ Matrix und Feld freigeben _________________________________________*/

    MatrixFree(B);
    Free(elemarr);
  }

  return ok;
}
#endif	/* INTER_HISTS_PATCH */

/*---------------------------------------------------------------------------*\
 *		Extrapoliere die History-Variablen (children -> parent)      *
\*---------------------------------------------------------------------------*/
static	TBool	ExtraElemHists(
PElem		parent)
{
  TBool		ok    = TRUE;
  TCount	hists = ElemHists     (parent  );
  TCount	count = ElemGaussCount(parent,0);
  PElem		child;
  TCount	children;

  /*___ Gibt es etwas zu tun? _______________________________________________*/

  if (hists > 0 && parent->child != NULL)
  {
    /*___ Konsistenz-Pruefung bei -DEBUG ____________________________________*/

#ifdef	EBUG
    for (child = parent->child ; child != NULL ; child = child->next)
    {
      Assert((hists == ElemHists     (child  )), ("INTERNER FEHLER"));
      Assert((count == ElemGaussCount(child,0)), ("INTERNER FEHLER"));
    }
#endif

    /*___ Speicher fuer History-Variablen allokieren ________________________*/

    Allocate(parent->hist   , PValue, 2);
    AllocNew(parent->hist[0], TValue, hists*count);
    AllocNew(parent->hist[1], TValue, hists*count);

    /*
     * N.B.: Makros ElemHistOldQ/QP (s.u.) greifen auf hist-Felder 0 und 1 zu!
     */

    /*___ Je nach Anzahl GP verschiedene Extrapolation ______________________*/

    switch (count)
    {
      /*---------------------------------------------------------------------*/
      case 1:	/*--- 1 Gauss-Punkt: Daten mitteln --------------------------*/
      /*---------------------------------------------------------------------*/
      {
	PValue	parent_value = ElemHistOldQ (parent, 0);
	PValue	parent_deriv = ElemHistOldQP(parent, 0);
	PValue	child_value;
	PValue	child_deriv;
	TIndex	j;

	for (j=0 ; j<hists ; j++)
	{
	  parent_value[j] = ZERO;
	  parent_deriv[j] = ZERO;
	}

	children = 0;
	for (child = parent->child ; child != NULL ; child = child->next)
	{
	  child_value = ElemHistOldQ (child, 0);
	  child_deriv = ElemHistOldQP(child, 0);

	  for (j=0 ; j<hists ; j++)
	  {
	    parent_value[j] += child_value[j];
	    parent_deriv[j] += child_deriv[j];
	  }
	  children++;
	}

	for (j=0 ; j<hists ; j++)
	{
	  parent_value[j] /= (TValue)children;
	  parent_deriv[j] /= (TValue)children;
	}
      }
      break;

      /*---------------------------------------------------------------------*/
      default:	/*--- n Gauss-Punkte: Least Squares Fit ---------------------*/
      /*---------------------------------------------------------------------*/
      {
	PMatrix B = NULL;
	PElem  *chldarr;
	TCoord	min, max;
	TCount	ord;
	TIndex	j;

	/*___ Kinder zaehlen und Feld chldarr allokieren ____________________*/

	children = 0;
	for (child = parent->child ; child != NULL ; child = child->next)
	  children++;

	AllocNew(chldarr, PElem, children);

	/*___ Alle Kinder in Feld chldarr eintragen _________________________*/

	j = 0;
	for (child = parent->child ; child != NULL ; child = child->next)
	  chldarr[j++] = child;

	/*___ Least Squares Fit durch GP der Kinder legen und auswerten _____*/

	ok = TransHistsCalcLS(children, chldarr, &B, min, max, &ord)
	  && TransHistsEvalLS(		 parent,  B, min, max,	ord);

	/*___ Matrix und Feld freigeben _____________________________________*/

	MatrixFree(B);
	Free(chldarr);
      }
      break;
    }
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Erzeuge neuen Knoten auf einer Kante			     *
\*---------------------------------------------------------------------------*/
static	PNode	CreateEdgeNode(
PEdge		edge,				/* Kante		    i*/
TValue		xi,				/* Koordinate	 aus [-1,1] i*/
real	       *s)				/* Randparameter aus [ 0,1] o*/
{
  PElem		elem = edge->elem[0];		/* Angrenzendes Element      */
  PNode		node;				/* Neuer Knoten		     */
  TCoord	local;				/* Daten fuer Auswertung     */
  TCoord	global;
  TValue	norm;
  TCount	nodes;
  TValue	value[MAX_VALUES];
  TCoord	deriv[MAX_VALUES];
  TCount	dofs;				/* Zahl  der Freiheitsgrade  */
  TIndex	d;				/* Index des Freiheitsgrades */
  TValue	u;				/* Wert  des Freiheitsgrades */
  TValue	up;				/* Abl.  des Freiheitsgrades */
  TCount	trial_nodes;			/* Zahl  der Ansatzfunktionen*/
  PValue	trial_value;			/* Feld  der Ansatzfunktionen*/
  TIndex	j;

  /*___ Berechne neuen Knoten mit lokaler Koordinate xi aus [-1,1] __________*/

  local[0] = xi;
  (void) BoundEval(elem, TRUE, edge->node, local,
		   global, &norm, &nodes, value, deriv);

  /*___ Erzeuge neuen Knoten und projiziere ggf. auf den Rand _______________*/

  node = NodeAdd(global);
 *s    = ZERO;

  if (edge->elem[1] == NULL)			/* Randelement?		     */
  {
    TBool	ok;

    AssertFatal((edge->mark > 0 && edge->mark <= boundary_->parts),
		("CreateEdgeNode: Randstueck %d existiert nicht", edge->mark));

    ok = BoundPartProject(boundary_->part[edge->mark-1], node, s);

    if (!ok)
      Fatal(("Projektionsfehler: Knoten %d (s=%6f), Rand %d",
	      NodeGlobal(node), *s, edge->mark));
  }

  /*___ Allokiere Speicher f"ur die DOFs ____________________________________*/

  if (edge->node[2] == NULL)			/* Linearer Ansatz?	     */
    dofs = NodeDofsAlloc(node, 1, elem->shape); /* Eckknoten!		     */
  else
    dofs = NodeDofsAlloc(node, 4, elem->shape); /* Mittelknoten!	     */

  MeshDofs(currMesh) += dofs;			/* Netz-DOFs mitz"ahlen      */

  /*___ Interpoliere die Werte der DOFs mit den Ansatzfunktionen ____________*/

  Mark(node) |= OM_Changed;			/* Knoten ist neu!	     */

  d = 0;
  NodeDofEACH(node, dof)

    /*___ Bestimme Ansatzfunktionen des DOF _________________________________*/

    trial_nodes = BoundTrialNodes(elem->shape, d);
    trial_value = BoundTrialValue(elem, value, d);

    /*___ Berechne Wert und Ableitung als SUM N_j u_j _______________________*/

    u  = ZERO;
    up = ZERO;
    for (j=0 ; j<trial_nodes ; j++)
    {
      u  += trial_value[j] * NodeDofValue(edge->node[j], d);
      up += trial_value[j] * NodeDofSpeed(edge->node[j], d);
    }

    /*___ Speichere Wert und Ableitung am Freiheitsgrad _____________________*/

    Mark(dof) |= OM_Changed;
    AllocNew(dof->u , TValue, 1);
    AllocNew(dof->up, TValue, 1);
   *dof->u  = u;
   *dof->up = up;

    d++;
  NodeDofNEXT

  return node;
}

/*---------------------------------------------------------------------------*\
 *		Erzeuge neuen Knoten in einem Element			     *
\*---------------------------------------------------------------------------*/
static	PNode	CreateElemNode(
PElem		elem,				/* Element		    i*/
TCoord		global)				/* Koordinate (x,y)	    i*/
{
  TBool		ok;				/* Invertierung Formfunkt.   */
  PElem		hint;				/* Hinweis-Element	     */
  PNode		node;				/* Neuer Knoten		     */
  TCoord	local;				/* Daten fuer Auswertung     */
  TValue	det;
  TValue	value[MAX_VALUES];
  TCoord	deriv[MAX_VALUES];
  TCount	dofs;				/* Zahl  der Freiheitsgrade  */
  TIndex	d;				/* Index des Freiheitsgrades */
  TValue	u;				/* Wert  des Freiheitsgrades */
  TValue	up;				/* Abl.  des Freiheitsgrades */
  TCount	trial_nodes;			/* Zahl  der Ansatzfunktionen*/
  PValue	trial_value;			/* Feld  der Ansatzfunktionen*/
  TIndex	j;

  /*___ Berechne die lokalen Koordinaten des neuen Knotens __________________*/

  ok = TransGeomInvert(elem, global, local, &hint);

  Assert((ok && hint == elem), ("INTERNER FEHLER"));

  /*___ Berechne neuen Knoten aus lokalen Koordinaten _______________________*/

  if (!ShapeEval(elem, TRUE, local, global, &det, value, deriv))
    Error((TXT("CreateElemNode: error evaluating shape function")));

  /*___ Erzeuge neuen Knoten und allokiere Speicher f"ur die DOFs ___________*/

  node = NodeAdd(global);			/* Neuer Knoten ist	     */
  dofs = NodeDofsAlloc(node, 4, elem->shape);	/* Mittelknoten!	     */
  MeshDofs(currMesh) += dofs;			/* Netz-DOFs mitz"ahlen      */

  /*___ Interpoliere die Werte der DOFs mit den Ansatzfunktionen ____________*/

  Mark(node) |= OM_Changed;			/* Knoten ist neu!	     */

  d = 0;
  NodeDofEACH(node, dof)
    /*___ Bestimme Ansatzfunktionen des DOF _________________________________*/

    trial_nodes = TrialNodes(elem->shape, d);
    trial_value = TrialValue(elem, value, d);

    /*___ Berechne Wert und Ableitung als SUM N_j u_j _______________________*/

    u  = ZERO;
    up = ZERO;
    for (j=0 ; j<trial_nodes ; j++)
    {
      u  += trial_value[j] * NodeDofValue(ElemNode(elem,j),d);
      up += trial_value[j] * NodeDofSpeed(ElemNode(elem,j),d);
    }

    /*___ Speichere Wert und Ableitung am Freiheitsgrad _____________________*/

    Mark(dof) |= OM_Changed;
    AllocNew(dof->u , TValue, 1);
    AllocNew(dof->up, TValue, 1);
   *dof->u  = u;
   *dof->up = up;

    d++;
  NodeDofNEXT

  return node;
}

/*---------------------------------------------------------------------------*\
 *		Loesche eine Kante					     *
\*---------------------------------------------------------------------------*/
static	void	DeleteEdge(
PEdge		edge)
{
  Assert((edge->child[0] == NULL && edge->child[1] == NULL),
	 ("DeleteEdge: Kann nur Blaetter im Kantenbaum loeschen (%d)",
	  EdgeNumber(edge)));

  NodeEdgeDel(edge->node[0], edge);
  NodeEdgeDel(edge->node[1], edge);
  if (edge->node[2] != NULL)
    NodeEdgeDel(edge->node[2], edge);

  if (edge->number == currMesh->geo.edmax)
    currMesh->geo.edmax--;

  currMesh->geo.edges--;

  EdgeFree(edge);
}

/*---------------------------------------------------------------------------*\
 *		Loesche einen Knoten (incl. Ausfuegen aus der Knotenliste)   *
\*---------------------------------------------------------------------------*/
static	void	DeleteNode(
PNode		node)
{
  MeshDofs(currMesh) -= NodeDofs(node);		/* Netz-DOFs mitz"ahlen      */
  NodeDel(node);
}

/*---------------------------------------------------------------------------*\
 *		Loesche ein Element					     *
\*---------------------------------------------------------------------------*/
static	void	DeleteElem(
PElem		elem)
{
  Assert((elem->child == NULL),
	 ("DeleteElem: Kann nur Blaetter im Elementbaum loeschen (%d)",
	  ElemNumber(elem)));

  if (elem->number == currMesh->geo.elmax)
    currMesh->geo.elmax--;

  currMesh->geo.elems--;

  ElemFree(elem);
}

/*---------------------------------------------------------------------------*\
 *		Setze die Kante->Element-Beziehungen einer Kante	     *
\*---------------------------------------------------------------------------*/
static	void	UpdateEdge(
PEdge		edge,				/* Kante		     */
PElem		elem1,				/* 1. angrenzendes Element   */
PElem		elem2)				/* 2. angrenzendes Element   */
{
  TIndex	e;

  /*___ Elemente an die Kante heften (edge->elem[]) _________________________*/

  edge->elem[0] = elem1;
  edge->elem[1] = elem2;

  /*___ Lokale Kanten-Nummern der Elemente in edge->edge[] bestimmen ________*/

  for (e=0 ; e<3 ; e++)
  {
    if (elem1->edge[e] == edge)
      edge->edge[0] = e;

    if (elem2 != NULL)
      if (elem2->edge[e] == edge)
	edge->edge[1] = e;
  }
}

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread PNodeArray	nodeArray;		/* Feld aller Knoten -Zeiger */
static	__thread PEdgeArray	edgeArray;		/* Feld aller Kanten -Zeiger */
static	__thread PElemArray	elemArray;		/* Feld aller Element-Zeiger */

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
static	void	EdgeToArray(PObject object, PIndex data)
{
  PEdge		edge = (PEdge)object;

  Assert((TypeOf(object) == OT_Edge),
	 ("EdgeToArray: Falscher Typ"));
  Assert((edge->number < ArraySize(edgeArray)),
	 ("EdgeToArray: Feld zu klein, Nummer=%d, Groesse=%d",
	  edge->number,  ArraySize(edgeArray)));
  Assert((ArrayAt(edgeArray, edge->number) == NULL),
	 ("EdgeToArray: Doppelter Eintrag von Kante %d", edge->number));

  ArrayAt(edgeArray, edge->number) = edge;
  ArrayUsed(edgeArray)++;
}

/*---------------------------------------------------------------------------*/
static	void	NodeToArray(PObject object, PIndex data)
{
  PNode		node = (PNode)object;

  Assert((TypeOf(object) == OT_Node),
	 ("NodeToArray: Falscher Typ"));
  Assert((node->number < ArraySize(nodeArray)),
	 ("NodeToArray: Feld zu klein, Nummer=%d, Groesse=%d",
	  node->number,  ArraySize(nodeArray)));
  Assert((ArrayAt(nodeArray, node->number) == NULL),
	 ("NodeToArray: Doppelter Eintrag von Knoten %d", node->number));

  ArrayAt(nodeArray, node->number) = node;
  ArrayUsed(nodeArray)++;
}

/*---------------------------------------------------------------------------*/
static	void	ElemToArray(PObject object, PIndex data)
{
  PElem		elem = (PElem)object;

  Assert((TypeOf(object) == OT_Elem),
	 ("ElemToArray: Falscher Typ"));
  Assert((elem->number < ArraySize(elemArray)),
	 ("ElemToArray: Feld zu klein, Nummer=%d, Groesse=%d",
	  elem->number,  ArraySize(elemArray)));
  Assert((ArrayAt(elemArray, elem->number) == NULL),
	 ("ElemToArray: Doppelter Eintrag von Element %d", elem->number));

  ArrayAt(elemArray, elem->number) = elem;
  ArrayUsed(elemArray)++;
}

/*---------------------------------------------------------------------------*/
static	PEdge	RefToEdge(
TIndex		e)
{
  PEdge		edge;

  Assert((e < ArraySize(edgeArray)),
	 ("RefToEdge: Index %d nicht im Feld (Groesse=%d)",
	  e,  ArraySize(edgeArray)));

  if (e < 0 || e >= ArraySize(edgeArray))
  {
    Warning((TXT("RefToEdge: invalid index %d"), e));
    edge = NULL;
  }
  else
  if (e == 0)
    edge = NULL;
  else
    edge = ArrayAt(edgeArray, e);

  return edge;
}

/*---------------------------------------------------------------------------*/
static	PNode	RefToNode(
TIndex		n)
{
  PNode		node;

  Assert((n < ArraySize(nodeArray)),
	 ("RefToNode: Index %d nicht im Feld (Groesse=%d)",
	  n,  ArraySize(nodeArray)));

  if (n < 0 || n >= ArraySize(nodeArray))
  {
    Warning((TXT("RefToNode: invalid index %d"), n));
    node = NULL;
  }
  else
  if (n == 0)
    node = NULL;
  else
    node = ArrayAt(nodeArray, n);

  return node;
}

/*---------------------------------------------------------------------------*/
static	PElem	RefToElem(
TIndex		e)
{
  PElem		elem;

  Assert((e < ArraySize(elemArray)),
	 ("RefToElem: Index %d nicht im Feld (Groesse=%d)",
	  e,  ArraySize(elemArray)));

  if (e < 0 || e >= ArraySize(elemArray))
  {
    Warning((TXT("RefToElem: invalid index %d"), e));
    elem = (PElem)e;
  }
  else
  if (e == 0)
    elem = NULL;
  else
    elem = ArrayAt(elemArray, e);

  return elem;
}

/*---------------------------------------------------------------------------*\
 *		Abspeichern eines Netz-Objekts				     *
\*---------------------------------------------------------------------------*/
static	TBool	ObjectSave(
FILE	       *f,
PObject		object,
TBool		binary)
{
  TBool		objectExists = (object != NULL);
  TBool		ok;

  ok = FileSaveBool(f, &objectExists, 1, binary);

  if (!objectExists)
    return ok;

  ok = FileSaveBytes(f, &object->flags, sizeof(TFlags), binary)
    && FileSaveIndex(f, &object->number,	     1, binary);

  switch (TypeOf(object))
  {
    case OT_Edge:	/*=== Kante =========================================*/
    {
      PEdge	edge = (PEdge)object;
      TIndex	n, e;

      ok = ok && FileSaveIndex(f, &edge->mark, 1	      , binary)
	      && FileSaveBytes(f,  edge->s   , 3*sizeof(float), binary);

      for (n=0 ; n<3 ; n++)
	ok = ok && ObjectSaveRef(f, (PObject)edge->node[n], binary);

      for (e=0 ; e<2 ; e++)
	ok = ok && ObjectSaveRef(f, (PObject)edge->elem[e], binary);

      ok = ok && FileSaveBytes(f, edge->edge , 2*sizeof(TByte), binary)
	      && ObjectSaveRef(f, (PObject)edge->parent,	binary);

      for (e=0 ; e<4 ; e++)
	ok = ok && ObjectSaveRef(f, (PObject)edge->child[e], binary);

      ok = ok && ObjectSaveRef(f, (PObject)edge->pred, binary)
	      && ObjectSaveRef(f, (PObject)edge->succ, binary);
    }
    break;

    case OT_Node:	/*=== Knoten ========================================*/
    {
      PNode	node = (PNode)object;

      ok = ok && FileSaveIndex(f, &node->global,   1, binary)
	      && FileSaveValue(f,  node->ref   , DIM, binary)
	      && FileSaveValue(f,  node->act   , DIM, binary)
	      && FileSaveIndex(f, &node->dofs  ,   1, binary);

      ok = ok && FileSaveIndex(f, &node->elems, 1, binary);
      NodeElemEACH(node, elem)
	ok = ok && ObjectSaveRef(f, (PObject)elem, binary);
      NodeElemNEXT

      ok = ok && FileSaveIndex(f, &node->edges, 1, binary);
      NodeEdgeEACH(node, edge)
	ok = ok && ObjectSaveRef(f, (PObject)edge, binary);
      NodeEdgeNEXT

      ok = ok && ObjectSaveRef(f, (PObject)node->pred, binary)
	      && ObjectSaveRef(f, (PObject)node->succ, binary);
    }
    break;

    case OT_Elem:	/*=== Element =======================================*/
    {
      PElem	elem = (PElem)object;

      ok = ok && FileSaveIndex(f, &elem->dofs, 1		 , binary)
	      && FileSaveBytes(f, &elem->shape->type,
					       sizeof(TShapeType), binary)
	      && FileSaveBytes(f, &elem->phys->type,
					       sizeof(TPhysType) , binary)
	      && FileSaveIndex(f, &elem->mat,  1,		   binary);

      ok = ok && FileSaveIndex(f, &elem->nodes, 1, binary);
      ElemNodeEACH(elem, node)
	ok = ok && ObjectSaveRef(f, (PObject)node, binary);
      ElemNodeNEXT

      ok = ok && FileSaveIndex(f, &elem->edges, 1, binary);
      ElemEdgeEACH(elem, edge)
	ok = ok && ObjectSaveRef(f, (PObject)edge, binary);
      ElemEdgeNEXT

      ok = ok && ObjectSaveRef(f, (PObject)elem->parent,    binary)
	      && ObjectSaveRef(f, (PObject)elem->child ,    binary)
	      && ObjectSaveRef(f, (PObject)elem->next  ,    binary)
	      && ObjectSaveRef(f, (PObject)elem->pred  ,    binary)
	      && ObjectSaveRef(f, (PObject)elem->succ  ,    binary);
    }
    break;

    case OT_Mesh:	/*=== Netz ==========================================*/
    {
      PMesh	mesh = (PMesh)object;

      /*---------------------------------------------------------------------*\
       * 1. Basis-Daten (TMesh)						     *
      \*---------------------------------------------------------------------*/

      ok = ok && FileSaveString(f,  mesh->name,    MAX_NICKNAME, binary);

      /*---------------------------------------------------------------------*\
       * 2. Geometrie-Daten (TMeshGeo)					     *
      \*---------------------------------------------------------------------*/

      ok = ok && FileSaveValue (f,	    mesh->geo.bbmin , DIM, binary)
	      && FileSaveValue (f,	    mesh->geo.bbmax , DIM, binary)

	      && FileSaveIndex (f,	   &mesh->geo.ndmax ,	1, binary)
	      && FileSaveIndex (f,	   &mesh->geo.nodes ,	1, binary)
	      && ObjectSaveRef (f, (PObject)mesh->geo.node->pred,  binary)
	      && ObjectSaveRef (f, (PObject)mesh->geo.node->succ,  binary)

	      && FileSaveIndex (f,	   &mesh->geo.elmax ,	1, binary)
	      && FileSaveIndex (f,	   &mesh->geo.elems ,	1, binary)
	      && ObjectSaveRef (f, (PObject)mesh->geo.elem->pred,  binary)
	      && ObjectSaveRef (f, (PObject)mesh->geo.elem->succ,  binary);

      ok = ok && FileSaveIndex (f,	   &mesh->geo.elems0,	1, binary);
      StartMeshElemEACH(mesh, elem)
	ok = ok && ObjectSaveRef(f, (PObject)elem, binary);
      StartMeshElemNEXT

      ok = ok && FileSaveIndex (f,	   &mesh->geo.edmax ,	1, binary)
	      && FileSaveIndex (f,	   &mesh->geo.edges ,	1, binary)
	      && ObjectSaveRef (f, (PObject)mesh->geo.edge->pred,  binary)
	      && ObjectSaveRef (f, (PObject)mesh->geo.edge->succ,  binary);

      ok = ok && FileSaveIndex (f,	   &mesh->geo.edges0,	1, binary);
      StartMeshEdgeEACH(mesh, edge)
	ok = ok && ObjectSaveRef(f, (PObject)edge, binary);
      StartMeshEdgeNEXT

      /*___ Felder fuer Kanten-/Knoten-/Element-Zeiger anlegen ______________*/

      ArrayNew(edgeArray, PEdge, mesh->geo.edmax+1);
      ArrayNew(nodeArray, PNode, mesh->geo.ndmax+1);
      ArrayNew(elemArray, PElem, mesh->geo.elmax+1);

      /*___ Kanten in Feld eintragen (Baum ausgehend vom Ausgangsnetz) ______*/

      if (mesh->geo.edges0 > 0 && mesh->geo.edge0 != NULL)
      {
	StartMeshEdgeEACH(mesh, edge)
	  EdgeTreePreorder(edge, NULL, EdgeToArray);
	StartMeshEdgeNEXT
      }
      else
      {
	MeshEdgeEACH(mesh, edge)
	  EdgeToArray((PObject)edge, NULL);
	MeshEdgeNEXT
      }

      /*___ Knoten in Feld eintragen (aktuelles Netz) _______________________*/

      MeshNodeEACH(mesh, node)
	NodeToArray((PObject)node, NULL);
      MeshNodeNEXT

      /*___ Elemente in Feld eintragen (Baum ausgehend vom Ausgangsnetz) ____*/

      if (mesh->geo.elems0 > 0 && mesh->geo.elem0 != NULL)
      {
	StartMeshElemEACH(mesh, elem)
	  ElemTreePreorder(elem, NULL, ElemToArray);
	StartMeshElemNEXT
      }
      else
      {
	MeshElemEACH(mesh, elem)
	  ElemToArray((PObject)elem, NULL);
	MeshElemNEXT
      }

      /*___ Knoten in Reihenfolge der Numerierung speichern (node->number) __*/

      ArrayEACH(nodeArray, PNode, pnode)
	ok = ok && ObjectSave(f, (PObject)(*pnode), binary);
      ArrayNEXT

      /*___ Kanten in Reihenfolge der Numerierung speichern (edge->number) __*/

      ArrayEACH(edgeArray, PEdge, pedge)
	ok = ok && ObjectSave(f, (PObject)(*pedge), binary);
      ArrayNEXT

      /*___ Elemente in Reihenfolge der Numerierung speichern (elem->number) */

      ArrayEACH(elemArray, PElem, pelem)
	ok = ok && ObjectSave(f, (PObject)(*pelem), binary);
      ArrayNEXT

      /*___ Felder wieder freigeben _________________________________________*/

      ArrayFree(nodeArray);
      ArrayFree(edgeArray);
      ArrayFree(elemArray);

      /*---------------------------------------------------------------------*\
       * 3. Algebraische Daten (TMeshAlg)				     *
      \*---------------------------------------------------------------------*/

      /*
       * N.B.: Die algebraischen Daten des Netzes werden in der Routine
       *       MeshSave() gespeichert.
       */
    }
    break;

    default:
      Fatal(("ObjectSave: Unbekannter Objekt-Typ"));
    break;
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Laden eines Netz-Objekts				     *
\*---------------------------------------------------------------------------*/
static	TBool	ObjectLoad(
FILE	       *f,
PObject		object,
TBool		binary)
{
  TBool		objectExists;
  TBool		ok;

  Assert((object != NULL), ("ObjectLoad: Objekt ist NULL"));

  ok = FileLoadBool(f, &objectExists, 1, binary);

  if (!objectExists)
    return ok;

  ok = FileLoadBytes(f, &object->flags, sizeof(TFlags), binary)
    && FileLoadIndex(f, &object->number,	     1, binary);

  switch (TypeOf(object))
  {
    case OT_Edge:	/*=== Kante =========================================*/
    {
      PEdge	edge = (PEdge)object;
      TIndex	n, e;

      ok = ok && FileLoadIndex(f, &edge->mark, 1	      , binary)
	      && FileLoadBytes(f,  edge->s   , 3*sizeof(float), binary);

      for (n=0 ; n<3 ; n++)
	ok = ok && ObjectLoadRef(f, (PIndex)&edge->node[n], binary);

      for (e=0 ; e<2 ; e++)
	ok = ok && ObjectLoadRef(f, (PIndex)&edge->elem[e], binary);

      ok = ok && FileLoadBytes(f, edge->edge , 2*sizeof(TByte), binary)
	      && ObjectLoadRef(f, (PIndex)&edge->parent,	binary);

      for (e=0 ; e<4 ; e++)
	ok = ok && ObjectLoadRef(f, (PIndex)&edge->child[e], binary);

      ok = ok && ObjectLoadRef(f, (PIndex)&edge->pred, binary)
	      && ObjectLoadRef(f, (PIndex)&edge->succ, binary);

      EdgeToArray(object, NULL);
    }
    break;

    case OT_Node:	/*=== Knoten ========================================*/
    {
      PNode	node = (PNode)object;
      TCount	elems, edges;
      TIndex	elem , edge, e;

      ok = ok && FileLoadIndex(f, &node->global,   1, binary)
	      && FileLoadValue(f,  node->ref   , DIM, binary)
	      && FileLoadValue(f,  node->act   , DIM, binary)
	      && FileLoadIndex(f, &node->dofs  ,   1, binary);

      ok = ok && FileLoadIndex(f, &elems, 1, binary);
      node->elems = 0;
      for (e=0 ; e<elems ; e++)
      {
	ok = ok && ObjectLoadRef(f, &elem, binary);
	if (ok)
	  SL_ADD_LAST(TElemList, node->elems, node->elem, (PElem)elem);
      }
      Assert((node->elems == elems), ("INTERNER FEHLER"));

      ok = ok && FileLoadIndex(f, &edges, 1, binary);
      node->edges = 0;
      for (e=0 ; e<edges ; e++)
      {
	ok = ok && ObjectLoadRef(f, &edge, binary);
	if (ok)
	  SL_ADD_LAST(TEdgeList, node->edges, node->edge, (PEdge)edge);
      }
      Assert((node->edges == edges), ("INTERNER FEHLER"));

      ok = ok && ObjectLoadRef(f, (PIndex)&node->pred, binary)
	      && ObjectLoadRef(f, (PIndex)&node->succ, binary);

      NodeToArray(object, NULL);
    }
    break;

    case OT_Elem:	/*=== Element =======================================*/
    {
      PElem		elem = (PElem)object;
      TShapeType	shape;
      TPhysType		phys;
      TCount		nodes, edges;
      TIndex		n, e;

      ok = ok && FileLoadIndex(f, &elem->dofs, 1		 , binary)
	      && FileLoadBytes(f, &shape,      sizeof(TShapeType), binary)
	      && FileLoadBytes(f, &phys,       sizeof(TPhysType) , binary)
	      && FileLoadIndex(f, &elem->mat,  1,		   binary);

      elem->shape = &shapeDef_[shape];
      elem->phys  =  &physDef_[phys];

      ok = ok && FileLoadIndex(f, &nodes, 1, binary);
      AllocNew(elem->node, PNode, nodes);
      elem->nodes = 0;
      for (n=0 ; n<nodes ; n++)
      {
	ok = ok && ObjectLoadRef(f, (PIndex)&elem->node[n], binary);
	if (ok)
	  elem->nodes++;
      }
      Assert((elem->nodes == nodes), ("INTERNER FEHLER"));

      ok = ok && FileLoadIndex(f, &edges, 1, binary);
      AllocNew(elem->edge, PEdge, edges);
      elem->edges = 0;
      for (e=0 ; e<edges ; e++)
      {
	ok = ok && ObjectLoadRef(f, (PIndex)&elem->edge[e], binary);
	if (ok)
	  elem->edges++;
      }
      Assert((elem->edges == edges), ("INTERNER FEHLER"));

      ok = ok && ObjectLoadRef(f, (PIndex)&elem->parent,    binary)
	      && ObjectLoadRef(f, (PIndex)&elem->child ,    binary)
	      && ObjectLoadRef(f, (PIndex)&elem->next  ,    binary)
	      && ObjectLoadRef(f, (PIndex)&elem->pred  ,    binary)
	      && ObjectLoadRef(f, (PIndex)&elem->succ  ,    binary);

      if ((TIndex)elem->child == 0)
	ElemVarsAlloc(elem, ElemVars(elem));

      ElemToArray(object, NULL);
    }
    break;

    case OT_Mesh:	/*=== Netz ==========================================*/
    {
      PMesh	mesh = (PMesh)object;
      TCount	nodes, elems, edges;
      TIndex	       elem , edge , n, e;
      TIndex	node_pred, node_succ;
      TIndex	elem_pred, elem_succ;
      TIndex	edge_pred, edge_succ;

      MeshNodeInit(mesh);
      MeshElemInit(mesh);
      MeshEdgeInit(mesh);

      /*---------------------------------------------------------------------*\
       * 1. Basis-Daten (TMesh)						     *
      \*---------------------------------------------------------------------*/

      ok = ok && FileLoadString(f,  mesh->name,    MAX_NICKNAME, binary);

      /*---------------------------------------------------------------------*\
       * 2. Geometrie-Daten (TMeshGeo)					     *
      \*---------------------------------------------------------------------*/

      ok = ok && FileLoadValue (f,  mesh->geo.bbmin , DIM, binary)
	      && FileLoadValue (f,  mesh->geo.bbmax , DIM, binary)

	      && FileLoadIndex (f, &mesh->geo.ndmax ,	1, binary)
	      && FileLoadIndex (f, &mesh->geo.nodes ,	1, binary)
	      && ObjectLoadRef (f, &node_pred	    ,	   binary)
	      && ObjectLoadRef (f, &node_succ	    ,	   binary)

	      && FileLoadIndex (f, &mesh->geo.elmax ,	1, binary)
	      && FileLoadIndex (f, &mesh->geo.elems ,	1, binary)
	      && ObjectLoadRef (f, &elem_pred	    ,	   binary)
	      && ObjectLoadRef (f, &elem_succ	    ,	   binary);

      ok = ok && FileLoadIndex (f, &elems, 1, binary);
      mesh->geo.elems0 = 0;
      for (e=0 ; e<elems ; e++)
      {
	ok = ok && ObjectLoadRef(f, &elem, binary);
	if (ok)
	  SL_ADD_LAST(TElemList,
		      mesh->geo.elems0, mesh->geo.elem0, (PElem)elem);
      }
      Assert((mesh->geo.elems0 == elems), ("INTERNER FEHLER"));

      ok = ok && FileLoadIndex (f, &mesh->geo.edmax ,	1, binary)
	      && FileLoadIndex (f, &mesh->geo.edges ,	1, binary)
	      && ObjectLoadRef (f, &edge_pred	    ,	   binary)
	      && ObjectLoadRef (f, &edge_succ	    ,	   binary);

      ok = ok && FileLoadIndex (f, &edges, 1, binary);
      mesh->geo.edges0 = 0;
      for (e=0 ; e<edges ; e++)
      {
	ok = ok && ObjectLoadRef(f, &edge, binary);
	if (ok)
	  SL_ADD_LAST(TEdgeList,
		      mesh->geo.edges0, mesh->geo.edge0, (PEdge)edge);
      }
      Assert((mesh->geo.edges0 == edges), ("INTERNER FEHLER"));

      /*___ Felder fuer Kanten-/Knoten-/Element-Zeiger anlegen ______________*/

      ArrayNew(edgeArray, PEdge, mesh->geo.edmax+1);
      ArrayNew(nodeArray, PNode, mesh->geo.ndmax+1);
      ArrayNew(elemArray, PElem, mesh->geo.elmax+1);

      /*___ Knoten aus der Datei laden ______________________________________*/

      nodes = mesh->geo.ndmax;
      for (n=0 ; ok && n<=nodes ; n++)
      {
	PNode	node;

	AllocNew(node, TNode, 1);
	ok = ObjectLoad(f, (PObject)node, binary);

	if (!ok || Number(node) == 0)
	  NodeFree(node);

	Assert((node == NULL || TypeOf(node) == OT_Node), ("INTERNER FEHLER"));
      }

      /*___ Kanten aus der Datei laden ______________________________________*/

      edges = mesh->geo.edmax;
      for (e=0 ; ok && e<=edges ; e++)
      {
	PEdge	edge;

	AllocNew(edge, TEdge, 1);
	ok = ObjectLoad(f, (PObject)edge, binary);

	if (!ok || Number(edge) == 0)
	  EdgeFree(edge);

	Assert((edge == NULL || TypeOf(edge) == OT_Edge), ("INTERNER FEHLER"));
      }

      /*___ Elemente aus der Datei laden ____________________________________*/

      elems = mesh->geo.elmax;
      for (e=0 ; ok && e<=elems ; e++)
      {
	PElem	elem;

	AllocNew(elem, TElem, 1);
	ok = ObjectLoad(f, (PObject)elem, binary);

	if (!ok || Number(elem) == 0)
	  ElemFree(elem);

	Assert((elem == NULL || TypeOf(elem) == OT_Elem), ("INTERNER FEHLER"));
      }

      /*___ Zeiger in den Knoten richtig setzen _____________________________*/

      ArrayEACH(nodeArray, PNode, pnode)
	if (*pnode != NULL)
	{
	  PNode		node = *pnode;
	  PElemList	elemList;
	  PEdgeList	edgeList;

	  for (elemList=node->elem ; elemList!=NULL ; elemList=elemList->next)
	    elemList->data = RefToElem((TIndex)elemList->data);

	  for (edgeList=node->edge ; edgeList!=NULL ; edgeList=edgeList->next)
	    edgeList->data = RefToEdge((TIndex)edgeList->data);

	  node->pred = RefToNode((TIndex)node->pred);
	  node->succ = RefToNode((TIndex)node->succ);
	}
      ArrayNEXT

      /*___ Zeiger in den Kanten richtig setzen _____________________________*/

      ArrayEACH(edgeArray, PEdge, pedge)
	if (*pedge != NULL)
	{
	  PEdge		edge = *pedge;
	  TIndex	n, e;

	  for (n=0 ; n<3 ; n++)
	    edge->node[n] = RefToNode((TIndex)edge->node[n]);

	  for (e=0 ; e<2 ; e++)
	    edge->elem[e] = RefToElem((TIndex)edge->elem[e]);

	  edge->parent = RefToEdge((TIndex)edge->parent);

	  for (e=0 ; e<4 ; e++)
	    edge->child[e] = RefToEdge((TIndex)edge->child[e]);

	  edge->pred = RefToEdge((TIndex)edge->pred);
	  edge->succ = RefToEdge((TIndex)edge->succ);
	}
      ArrayNEXT

      /*___ Zeiger in den Elementen richtig setzen __________________________*/

      ArrayEACH(elemArray, PElem, pelem)
	if (*pelem != NULL)
	{
	  PElem		elem = *pelem;
	  TIndex	n, e;

	  for (n=0 ; n<elem->nodes ; n++)
	    elem->node[n] = RefToNode((TIndex)elem->node[n]);

	  for (e=0 ; e<elem->edges ; e++)
	    elem->edge[e] = RefToEdge((TIndex)elem->edge[e]);

	  elem->parent = RefToElem((TIndex)elem->parent);
	  elem->child  = RefToElem((TIndex)elem->child );
	  elem->next   = RefToElem((TIndex)elem->next  );
	  elem->pred   = RefToElem((TIndex)elem->pred  );
	  elem->succ   = RefToElem((TIndex)elem->succ  );
	}
      ArrayNEXT

      /*___ Zeiger im Netz richtig setzen ___________________________________*/

      {
	PElemList	elemList;
	PEdgeList	edgeList;

	mesh->geo.node->pred = RefToNode(node_pred);
	mesh->geo.node->succ = RefToNode(node_succ);
	Assert((mesh->geo.node->pred->succ == NULL), ("INTERNER FEHLER"));
	Assert((mesh->geo.node->succ->pred == NULL), ("INTERNER FEHLER"));
	mesh->geo.node->pred->succ = mesh->geo.node;
	mesh->geo.node->succ->pred = mesh->geo.node;

	mesh->geo.elem->pred = RefToElem(elem_pred);
	mesh->geo.elem->succ = RefToElem(elem_succ);
	Assert((mesh->geo.elem->pred->succ == NULL), ("INTERNER FEHLER"));
	Assert((mesh->geo.elem->succ->pred == NULL), ("INTERNER FEHLER"));
	mesh->geo.elem->pred->succ = mesh->geo.elem;
	mesh->geo.elem->succ->pred = mesh->geo.elem;

	for (elemList=mesh->geo.elem0 ; elemList!=NULL ;
	     elemList=elemList->next)
	  elemList->data = RefToElem((TIndex)elemList->data);

	mesh->geo.edge->pred = RefToEdge(edge_pred);
	mesh->geo.edge->succ = RefToEdge(edge_succ);
	Assert((mesh->geo.edge->pred->succ == NULL), ("INTERNER FEHLER"));
	Assert((mesh->geo.edge->succ->pred == NULL), ("INTERNER FEHLER"));
	mesh->geo.edge->pred->succ = mesh->geo.edge;
	mesh->geo.edge->succ->pred = mesh->geo.edge;

	for (edgeList=mesh->geo.edge0 ; edgeList!=NULL ;
	     edgeList=edgeList->next)
	  edgeList->data = RefToEdge((TIndex)edgeList->data);
      }

      /*___ Felder wieder freigeben _________________________________________*/

      ArrayFree(nodeArray);
      ArrayFree(edgeArray);
      ArrayFree(elemArray);

      /*---------------------------------------------------------------------*\
       * 3. Algebraische Daten (TMeshAlg)				     *
      \*---------------------------------------------------------------------*/

      /*
       * N.B.: Die algebraischen Daten des Netzes werden in der Routine
       *       MeshLoad() geladen.
       */
    }
    break;

    default:
      Fatal(("ObjectLoad: Unbekannter Objekt-Typ"));
    break;
  }

  return ok;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BisectSave	- Netz-Hierarchie in Datei sichern	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		mesh	  (i  ) - Zeiger auf das Netz			     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 21-01-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BisectSave(
FILE	       *f,
PMesh		mesh,
TBool		binary)
{
  TBool		ok;

  MemENTER(MEM_MeshGeo);
  ok = ObjectSave(f, (PObject)mesh, binary);
  MemLEAVE();

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BisectLoad	- Netz-Hierarchie aus Datei laden	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *		mesh	  (i  ) - Zeiger auf das Netz			     *
 *		binary	  (i  ) - Eingabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 21-01-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BisectLoad(
FILE	       *f,
PMesh		mesh,
TBool		binary)
{
  TBool		ok;

  MemENTER(MEM_MeshGeo);
  ok = ObjectLoad(f, (PObject)mesh, binary);
  MemLEAVE();

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BisectEdge	- Zerlegung einer Kante in zwei Teilkanten;  *
 *				  dabei werden neue Knoten erzeugt	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : edge	  (i/o) - Kante					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 25-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		BisectEdge(
PEdge		edge)
{
  /*-------------------------------------------------------------------------*\
   * Fall 1: Kante hat keinen Mittelknoten (linearer Ansatz)		     *
  \*-------------------------------------------------------------------------*/

  if (edge->node[2] == NULL)
  {
    PNode	node;
    real	s;

    /*___ Berechne Kantenmittelpunkt (lokale Koordinate 0 in [-1,1]) ________*/

    node = CreateEdgeNode(edge, ZERO, &s);

    /*___ Loesche alte Kante aus den beiden Endknoten _______________________*/

    NodeEdgeDel(edge->node[0], edge);
    NodeEdgeDel(edge->node[1], edge);

    /*___ Erzeuge zwei neue Kanten mit dem neuen Kantenmittelpunkt __________*/

    /*
     *		      0		      1
     *	 Alte Kante : +---------------+
     *	 Neue Kanten: +-------+-------+
     *			    node
     */

    edge->child[0] = CreateEdgeChild(edge, edge->node[0], node, NULL,
					   edge->s   [0], s   , ZERO);
    edge->child[1] = CreateEdgeChild(edge, node, edge->node[1], NULL,
					   s   , edge->s   [1], ZERO);
    currMesh->geo.edges--;

    Assert((edge->child[0]->s[0] <= edge->child[0]->s[1]),
	   ("BisectEdge: Falsche Sortierung der Randparameter"));

    Assert((edge->child[1]->s[0] <= edge->child[1]->s[1]),
	   ("BisectEdge: Falsche Sortierung der Randparameter"));
  }

  /*-------------------------------------------------------------------------*\
   * Fall 2: Kante hat Mittelknoten (quadratischer Ansatz)		     *
   * ACHTUNG: Der ehemalige Mittelknoten wird nun zum Eckknoten (DOFs!) !!!  *
  \*-------------------------------------------------------------------------*/

  else
  {
    PElem	elem  = edge->elem[0];		/* Angrenzendes Element      */
    PNode	node  = edge->node[2];		/* Alter Mittelknoten	     */
    TIndex	index = 1;			/* Index eines Eckknotens    */
    TCount	olddofs, newdofs;		/* Zahl  der Freiheitsgrade  */
    PNode	node1, node2;			/* Neue Kanten-Mittelknoten  */
    real	s1   , s2;

    /*___ Berechne die neue Zahl der DOFs am alten Mittelknoten _____________*/

    olddofs = NodeDofs(node);
    newdofs = 0;				/* vgl. NodeDofsAlloc	     */
    ArrayEACH(elem->shape->dof, TDofDef, dofDef)
      if (index <= ShapeBasis(elem->shape, dofDef->trial)->nodes)
	newdofs++;
    ArrayNEXT

    if (newdofs > olddofs)
    {
      TCoord	local;				/* Daten fuer Auswertung     */
      TCoord	global;
      TValue	norm;
      TCount	nodes;
      TValue	value[MAX_VALUES];
      TCoord	deriv[MAX_VALUES];
      TIndex	d;				/* Index des Freiheitsgrades */
      TValue	u;				/* Wert  des Freiheitsgrades */
      TValue	up;				/* Abl.  des Freiheitsgrades */
      TCount	trial_nodes;			/* Zahl  der Ansatzfunktionen*/
      PValue	trial_value;			/* Feld  der Ansatzfunktionen*/
      TIndex	j;

      /*___ Vergroessere das Feld der Freiheitsgrade ________________________*/

      Allocate(node->dof, TDof, newdofs);
      NodeDofs(node) = newdofs;

      MeshDofs(currMesh) += newdofs-olddofs;	/* Netz-DOFs mitz"ahlen      */

      /*___ Markiere alle neuen Freiheitsgrade und hole Speicher f"ur Wert __*/

      d = 0;
      NodeDofEACH(node, dof)
	if (d >= olddofs)
	{
	  Mark(dof) |= OM_Changed;
	  AllocNew(dof->u , TValue, 1);
	  AllocNew(dof->up, TValue, 1);
	}
	d++;
      NodeDofNEXT

      /*___ Werte Formfunktionen auf Kante aus, xi=0 aus [-1,1] (Mitte) _____*/

      local[0] = ZERO;
      (void) BoundEval(elem, TRUE, edge->node, local,
		       global, &norm, &nodes, value, deriv);

      /*___ Interpoliere die Werte der DOFs mit den Ansatzfunktionen ________*/

      Mark(node) |= OM_Changed;			/* Knoten ist geaendert!     */

      d = 0;
      NodeDofEACH(node, dof)

	/*___ Bestimme Ansatzfunktionen des DOF _____________________________*/

	trial_nodes = BoundTrialNodes(elem->shape, d);
	trial_value = BoundTrialValue(elem, value, d);

	/*___ Berechne Wert und Ableitung als SUM N_j u_j ___________________*/

	u  = ZERO;
	up = ZERO;
	for (j=0 ; j<trial_nodes ; j++)
	{
	  u  += trial_value[j] * NodeDofValue(edge->node[j], d);
	  up += trial_value[j] * NodeDofSpeed(edge->node[j], d);
	}

	/*___ Speichere Wert und Ableitung am Freiheitsgrad _________________*/

       *dof->u	= u;
       *dof->up = up;

	d++;
      NodeDofNEXT
    }

    /*___ Berechne Kantenmittelpunkte der beiden neuen Kanten _______________*/

    node1 = CreateEdgeNode(edge, -0.5, &s1);	/* Mittelpunkt linke  Kante  */
    node2 = CreateEdgeNode(edge,  0.5, &s2);	/* Mittelpunkt rechte Kante  */

    /*___ Loesche alte Kante aus allen drei Knoten __________________________*/

    NodeEdgeDel(edge->node[0], edge);
    NodeEdgeDel(edge->node[1], edge);
    NodeEdgeDel(edge->node[2], edge);

    /*___ Erzeuge zwei neue Kanten __________________________________________*/

    /*
     *		      0       2       1
     *	 Alte Kante : +-------+-------+
     *	 Neue Kanten: +---+---+---+---+
     *			node1	node2
     */

    edge->child[0] = CreateEdgeChild(edge, edge->node[0], edge->node[2], node1,
					   edge->s   [0], edge->s   [2], s1  );
    edge->child[1] = CreateEdgeChild(edge, edge->node[2], edge->node[1], node2,
					   edge->s   [2], edge->s   [1], s2  );
    currMesh->geo.edges--;

    Assert((edge->child[0]->s[0] <= edge->child[0]->s[2] &&
	    edge->child[0]->s[2] <= edge->child[0]->s[1]),
	   ("BisectEdge: Falsche Sortierung der Randparameter"));

    Assert((edge->child[1]->s[0] <= edge->child[1]->s[2] &&
	    edge->child[1]->s[2] <= edge->child[1]->s[1]),
	   ("BisectEdge: Falsche Sortierung der Randparameter"));
  }

  /*___ Ersetze alte Kante in der Kantenliste durch die Kinder ______________*/

  Succ(Pred(edge))	    = edge->child[0];
       Succ(edge->child[0]) = edge->child[1];
       Succ(edge->child[1]) = Succ(edge);
  Pred(Succ(edge))	    = edge->child[1];
       Pred(edge->child[1]) = edge->child[0];
       Pred(edge->child[0]) = Pred(edge);

  Succ(edge) = NULL;
  Pred(edge) = NULL;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : UnsectEdge	- Zerlegung einer Kante rueckgaengig machen  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : edge	  (i/o) - Kante					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 26-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		UnsectEdge(
PEdge		edge)
{
  PEdge		edge1, edge2;		/* Teilkanten			     */

  /*___ Hole Teilkanten und loesche Kinder __________________________________*/

  edge1 = edge->child[0];
  edge2 = edge->child[1];

  edge->child[0] = NULL;
  edge->child[1] = NULL;

  /*___ Fuege Kante wieder statt der Kinder in die Kantenliste ein __________*/

       Pred(edge)  = Pred(edge1);
       Succ(edge)  = Succ(edge2);
  Succ(Pred(edge)) = edge;
  Pred(Succ(edge)) = edge;

  /*-------------------------------------------------------------------------*\
   * Fall 1: Kante hat keinen Mittelknoten (linearer Ansatz)		     *
  \*-------------------------------------------------------------------------*/

  if (edge->node[2] == NULL)
  {
    PNode	node = edge1->node[1];

    /*___ Loesche die beiden Teilkanten _____________________________________*/

    DeleteEdge(edge1);
    DeleteEdge(edge2);
    currMesh->geo.edges++;

    /*___ Loesche Kantenmittelpunkt _________________________________________*/

    DeleteNode(node);

    /*___ Fuege Kante wieder an den beiden Endknoten an _____________________*/

    NodeEdgeAdd(edge->node[0], edge);
    NodeEdgeAdd(edge->node[1], edge);
  }

  /*-------------------------------------------------------------------------*\
   * Fall 2: Kante hat Mittelknoten (quadratischer Ansatz)		     *
   * ACHTUNG: Der ehemalige Mittelknoten wird nun restauriert (DOFs!) !!!    *
  \*-------------------------------------------------------------------------*/

  else
  {
    PElem	elem  = edge->elem[0];		/* Angrenzendes Element      */
    PNode	node  = edge->node[2];		/* Alter Mittelknoten	     */
    TIndex	index = 4;			/* Index eines Mittelknotens */
    TCount	olddofs, newdofs;		/* Zahl  der Freiheitsgrade  */
    PNode	node1, node2;			/* Kanten-Mittelknoten	     */

    /*___ Berechne die neue Zahl der DOFs am alten Mittelknoten _____________*/

    olddofs = NodeDofs(node);
    newdofs = 0;				/* vgl. NodeDofsAlloc	     */
    ArrayEACH(elem->shape->dof, TDofDef, dofDef)
      if (index <= ShapeBasis(elem->shape, dofDef->trial)->nodes)
	newdofs++;
    ArrayNEXT

    if (newdofs < olddofs)
    {
      TCoord	local;				/* Daten fuer Auswertung     */
      TCoord	global;
      TValue	norm;
      TCount	nodes;
      TValue	value[MAX_VALUES];
      TCoord	deriv[MAX_VALUES];
      TIndex	d;				/* Index des Freiheitsgrades */
      TValue	u;				/* Wert  des Freiheitsgrades */
      TValue	up;				/* Abl.  des Freiheitsgrades */
      TCount	trial_nodes;			/* Zahl  der Ansatzfunktionen*/
      PValue	trial_value;			/* Feld  der Ansatzfunktionen*/
      TIndex	j;

      /*___ Verkleinere das Feld der Freiheitsgrade _________________________*/

      Allocate(node->dof, TDof, newdofs);
      NodeDofs(node) = newdofs;

      MeshDofs(currMesh) -= olddofs-newdofs;	/* Netz-DOFs mitz"ahlen      */

      /*___ Werte Formfunktionen auf Kante aus, xi=0 aus [-1,1] (Mitte) _____*/

      local[0] = ZERO;
      (void) BoundEval(elem, TRUE, edge->node, local,
		       global, &norm, &nodes, value, deriv);

      /*___ Interpoliere die Werte der DOFs mit den Ansatzfunktionen ________*/

      Mark(node) |= OM_Changed;			/* Knoten ist geaendert!     */

      d = 0;
      NodeDofEACH(node, dof)

	/*___ Bestimme Ansatzfunktionen des DOF _____________________________*/

	trial_nodes = BoundTrialNodes(elem->shape, d);
	trial_value = BoundTrialValue(elem, value, d);

	/*___ Berechne Wert und Ableitung als SUM N_j u_j ___________________*/

	u  = ZERO;
	up = ZERO;
	for (j=0 ; j<trial_nodes ; j++)
	{
	  u  += trial_value[j] * NodeDofValue(edge->node[j], d);
	  up += trial_value[j] * NodeDofSpeed(edge->node[j], d);
	}

	/*___ Speichere Wert und Ableitung am Freiheitsgrad _________________*/

       *dof->u	= u;
       *dof->up = up;

	d++;
      NodeDofNEXT
    }

    /*___ Zwischenspeicher fuer die Kantenmittelpunkte ______________________*/

    node1 = edge1->node[2];
    node2 = edge2->node[2];

    /*___ Loesche die beiden Teilkanten _____________________________________*/

    DeleteEdge(edge1);
    DeleteEdge(edge2);
    currMesh->geo.edges++;

    /*___ Loesche die beiden Kantenmittelpunkte der Teilkanten ______________*/

    DeleteNode(node1);
    DeleteNode(node2);

    /*___ Fuege Kante wieder an allen drei Knoten an ________________________*/

    NodeEdgeAdd(edge->node[0], edge);
    NodeEdgeAdd(edge->node[1], edge);
    NodeEdgeAdd(edge->node[2], edge);
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BisectTriangle	- Zerlegung eines Dreiecks nach dem	     *
 *				  Algorithmus der "newest node bisection"    *
 *					      bzw "marked edge bisection"    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem1	  (i/o) - Dreieck				     *
 *									     *
 * Return     : PElem		- Zweites Kind (elem12) als Ersatz in Liste  *
 *									     *
 * Revisions  : 25-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PElem		BisectTriangle(
PElem		elem1)
{
  PEdge		bedge;			/* Gemeinsame Kante (bisected edge)  */
  TIndex	eidx2;			/* Lokale Kante im Nachbar-Element   */
  TIndex	peak1, peak2;		/* Peaks der beiden Elemente	     */
  PElem		elem2;			/* Nachbar-Element		     */
  PElem		child;			/* Kind, dass dieses Element ersetzt */

  Assert((ElemNodes(elem1) == 3 || ElemNodes(elem1) == 6),
	 ("BisectTriangle: 3- oder 6-knotige Dreiecke"));

  /*___ Nachbarelement bestimmen ____________________________________________*/

  peak1 = ElemPeak(elem1);
  bedge = elem1->edge[peak1];
  elem2 = bedge->elem[0] == elem1 ? bedge->elem[1] : bedge->elem[0];
  eidx2 = bedge->elem[0] == elem1 ? bedge->edge[1] : bedge->edge[0];

  if (elem2 != NULL)
    peak2 = ElemPeak(elem2);
  else
    peak2 = -1;

#ifdef	EBUG
  if (elem2 == NULL)
  {
    Debug3(("BisectTriangle: Dreieck %4d wird zerlegt (Randelement)",
	    ElemNumber(elem1)));
  }
  else
  {
    Debug3(("BisectTriangle: Dreieck %4d wird zerlegt (Nachbar ist %d)",
	    ElemNumber(elem1), ElemNumber(elem2)));
  }
#endif	/* EBUG */

  /*___ Element nicht direkt teilbar, dann erst Nachbarn teilen _____________*/

  if (elem2 != NULL			/* Element liegt nicht am Rand ...   */
   && peak2 != eidx2)			/* ... und Kante passt nicht zum Peak*/
  {
    Debug4(("Rekursive Zerlegung des Nachbarn"));

    (void) BisectTriangle(elem2);	/* Nachbarn teilen (Rekursion!)      */

    elem2 = bedge->elem[0] == elem1 ? bedge->elem[1] : bedge->elem[0];
    eidx2 = bedge->elem[0] == elem1 ? bedge->edge[1] : bedge->edge[0];
    peak2 = ElemPeak(elem2);		/* Danach neuen Nachbarn bestimmen   */
  }

  /*___ Jetzt ist das Element direkt teilbar ==> teilen _____________________*/

  {
    /*
     * Hier beginnt ein neuer Block, damit moeglichst wenige Variablen
     * in die obige Rekursion eingehen!
     */

    /*
     * Knoten-Numerierung fuer beide Elemente zusammen (Feld node[]):
     * --------------------------------------------------------------
     *
     *	       0=peak1		Element 1
     *	       *
     *	      /|\
     *	     / | \		'*': bei linearem und quadratischem Ansatz
     *	   7+  |  +9		'+': existiert nur im quadratischem Ansatz
     *	   /   +8  \		'?': 0 oder 1 je nach Orientierung der Kante
     *	  /    |    \		     (siehe leftnode / rightnode)
     *	1*--+--*--+--*2
     *	    5  4  6
     *
     *	     bedge
     *	 *-----+-----*		Gemeinsame Kante mit lokalen Knoten-Nummern
     *	 ?     2     ?
     *
     *	 ledge	 redge
     *	*--+--* *--+--*		Kinder der Kante mit lokalen Knoten-Nummern
     *	?  2  ? ?  2  ?
     *
     *
     *	    5  4  6
     *	1*--+--*--+--*2
     *	  \    |    /
     *	   \   +11 /
     *	  10+  |  +12
     *	     \ | /
     *	      \|/
     *	       *
     *	       3=peak2		Element 2
     */

    /*
     * Element- und Kanten-Numerierung:
     * --------------------------------
     *
     *	       *
     * 11     /|\     12
     *	     / | \
     *	    0  |  2
     *	   /   1   \
     *	  /    |    \
     *	 *--3--*--4--*
     *	  \    |    /
     *	   \   6   /
     *	    5  |  7
     *	     \ | /
     * 21     \|/     22
     *	       *
     *
     */

    TBool	linear;			/* Linearer Ansatz, keine Mittelkn.? */
    TBool	boundary;		/* Liegt die Kante am Rand?	     */
    TIndex	leftnode;		/* Lok. Index linker  Knoten an edge */
    TIndex	rightnode;		/* Lok. Index rechter Knoten an edge */
    TCoord	midpoint;		/* Kanten-Mittelpunkt in (x,y)-Koord.*/
    TCount	nodes;			/* Anzahl Element-Knoten	     */
    PEdge	ledge , redge;		/* Kinder der Kante		     */
    PElem	elem11, elem12;		/* Kinder von Element 1		     */
    PElem	elem21, elem22;		/* Kinder von Element 2		     */
    PNode	node[13];		/* Knoten gemaess obigem Bild	     */
    PEdge	edge[ 8];		/* Kanten gemaess obigem Bild	     */
    PElem	elem3;			/* Element ausserhalb (fuer Update)  */
    TIndex	i;

    /*___ Initialisierungen _________________________________________________*/

    linear    = (bedge->node[2] == NULL);
    boundary  = (bedge->elem[1] == NULL);
    leftnode  =  bedge->node[0] == elem1->node[(peak1+1)%3] ? 0 : 1;
    rightnode = 1 - leftnode;
    nodes     = linear ? 3 : 6;

    Assert((nodes == ElemNodes(elem1)), ("INTERNER FEHLER"));

    /*___ Vergroebern dieser Dreiecke ist jetzt nicht mehr moeglich _________*/

    Mark(elem1) &= ~OM_Derefine;
    if (!boundary)
      Mark(elem2) &= ~OM_Derefine;

    /*___ Kante teilen und linke/rechte Kante merken (bzgl. Bild) ___________*/

    BisectEdge(bedge);

    ledge = bedge->child[ leftnode];
    redge = bedge->child[rightnode];

    Assert((ledge->node[rightnode] == redge->node[leftnode]),
	   ("INTERNER FEHLER"));

    /*___ Zwei bzw. vier neue Elemente erzeugen (incl. Element-Baum) ________*/

    elem11 = CreateElemChild(elem1);
    elem12 = CreateElemChild(elem1);
    currMesh->geo.elems--;

    if (boundary)
    {
      elem21 = NULL;
      elem22 = NULL;
    }
    else
    {
      elem21 = CreateElemChild(elem2);
      elem22 = CreateElemChild(elem2);
      currMesh->geo.elems--;
    }

    /*___ Elementliste: Altes Element durch neue Elemente ersetzen __________*/

    Succ(Pred(elem1)) = elem11;			/* ...->elem1->... ersetzen: */
	 Succ(elem11) = elem12;			/* ...->elem11->elem12->...  */
	 Succ(elem12) = Succ(elem1);
    Pred(Succ(elem1)) = elem12;			/* ...<-elem1<-... ersetzen: */
	 Pred(elem12) = elem11;			/* ...<-elem11<-elem12<-...  */
	 Pred(elem11) = Pred(elem1);

    if (!boundary)
    {
      Succ(Pred(elem2)) = elem21;		/* ...->elem2->... ersetzen: */
	   Succ(elem21) = elem22;		/* ...->elem21->elem22->...  */
	   Succ(elem22) = Succ(elem2);
      Pred(Succ(elem2)) = elem22;		/* ...<-elem2<-... ersetzen: */
	   Pred(elem22) = elem21;		/* ...<-elem21<-elem22<-...  */
	   Pred(elem21) = Pred(elem2);
    }

    /*___ Listen-Zeiger in geteilten Elementen sind ungueltig _______________*/

    Pred(elem1) = Succ(elem1) = NULL;
    if (!boundary)
      Pred(elem2) = Succ(elem2) = NULL;

    child = elem12;

    /*___ Knoten gemaess obiger Numerierung in Feld node[] sammeln __________*/

    for (i=0 ; i<13 ; i++)
      node[i] = NULL;

    node[0] = elem1->node[ peak1     ];
    node[1] = elem1->node[(peak1+1)%3];
    node[2] = elem1->node[(peak1+2)%3];
    node[4] = ledge->node[rightnode];

    if (!linear)
    {
      node[5] = ledge->node[2];
      node[6] = redge->node[2];
      node[7] = elem1->node[(peak1+3-3)%3+3];
      node[9] = elem1->node[(peak1+5-3)%3+3];

      midpoint[X] = 0.5*(node[7]->ref[X] + node[9]->ref[X]);
      midpoint[Y] = 0.5*(node[7]->ref[Y] + node[9]->ref[Y]);
      node[8] = CreateElemNode(elem1, midpoint);
    }

    if (!boundary)
    {
      node[3] = elem2->node[peak2];

      if (!linear)
      {
	node[10] = elem2->node[(peak2+5-3)%3+3];
	node[12] = elem2->node[(peak2+3-3)%3+3];

	midpoint[X] = 0.5*(node[10]->ref[X] + node[12]->ref[X]);
	midpoint[Y] = 0.5*(node[10]->ref[Y] + node[12]->ref[Y]);
	node[11] = CreateElemNode(elem2, midpoint);
      }

      Assert((node[1] == elem2->node[(peak2+2)%3]), ("INTERNER FEHLER"));
      Assert((node[2] == elem2->node[(peak2+1)%3]), ("INTERNER FEHLER"));
    }

    /*___ Kanten gemaess obiger Numerierung in Feld edge[] sammeln __________*/

    for (i=0 ; i<8 ; i++)
      edge[i] = NULL;

    edge[0] = elem1->edge[(peak1+2)%3];

    edge[1] = CreateEdgeChild(NULL, node[0], node[4], node[8],
				    ZERO   , ZERO   , ZERO   );
    bedge->child[2] = edge[1];
    edge[1]->parent = bedge;

    edge[2] = elem1->edge[(peak1+1)%3];
    edge[3] = ledge;
    edge[4] = redge;

    if (!boundary)
    {
      edge[5] = elem2->edge[(peak2+1)%3];

      edge[6] = CreateEdgeChild(NULL, node[3], node[4], node[11],
				      ZERO   , ZERO   , ZERO	);
      bedge->child[3] = edge[6];
      edge[6]->parent = bedge;

      edge[7] = elem2->edge[(peak2+2)%3];
    }

    /*___ Kantenliste: Neue innere Kanten eintragen _________________________*/

    DL_ADD_NOCOUNT(currMesh->geo.edge, edge[1]);

    if (!boundary)
      DL_ADD_NOCOUNT(currMesh->geo.edge, edge[6]);

    /*___ Knoten->Element-Beziehungen updaten: Element(e) loeschen __________*/

    for (i=0 ; i<nodes ; i++)
    {
      NodeElemDel(elem1->node[i], elem1);

      if (!boundary)
	NodeElemDel(elem2->node[i], elem2);
    }

    /*___ Knoten setzen _____________________________________________________*/

    for (i=0 ; i<nodes ; i++)
    {
      ElemNodeAdd(elem11, node[node11[i]]);
      ElemNodeAdd(elem12, node[node12[i]]);
    }

    ElemPeak(elem11) = 0;
    ElemPeak(elem12) = 0;

    if (!boundary)
    {
      for (i=0 ; i<nodes ; i++)
      {
	ElemNodeAdd(elem21, node[node21[i]]);
	ElemNodeAdd(elem22, node[node22[i]]);
      }

      ElemPeak(elem21) = 0;
      ElemPeak(elem22) = 0;
    }

    /*___ Element-History-Variablen interpolieren ___________________________*/

    /*
     * WICHTIG: Die Knoten der neuen Elemente MUESSEN schon gesetzt sein,
     *		damit ShapeTransEval funktioniert (in TransHistsEvalLS)!
     *
     * ABER:	Die Kanten DUERFEN aber noch nicht geaendert worden sein,
     *		damit noch auf die Nachbarn des Vater-Elementes zugegriffen
     *		werden kann (altes Netz!).
     */

    if (!InterElemHists(elem1))
      Error((TXT("error in history interpolation (%d)"), ElemNumber(elem1)));

    if (!boundary)
      if (!InterElemHists(elem2))
        Error((TXT("error in history interpolation (%d)"), ElemNumber(elem2)));

    /*___ Bei schon verfeinerten Elementen lokalen Speicher freigeben _______*/

    if (Mark(elem1) & OM_Changed)
    {
      if (elem1->hist)
      {
	Free(elem1->hist[0]);
	Free(elem1->hist[1]);
	Free(elem1->hist   );
      }
      Mark(elem1) &= ~OM_Changed;
    }

    if (!boundary && (Mark(elem2) & OM_Changed))
    {
      if (elem2->hist)
      {
	Free(elem2->hist[0]);
	Free(elem2->hist[1]);
	Free(elem2->hist   );
      }
      Mark(elem2) &= ~OM_Changed;
    }

    /*___ Kanten setzen _____________________________________________________*/

    for (i=0 ; i<3 ; i++)
    {
      elem11->edge[i] = edge[edge11[i]];
      elem12->edge[i] = edge[edge12[i]];

      if (!boundary)
      {
	elem21->edge[i] = edge[edge21[i]];
	elem22->edge[i] = edge[edge22[i]];
      }
    }

    /*___ Kanten->Element-Beziehungen _______________________________________*/

    elem3  = ( edge[0]->elem[0] == elem1	/*  linke Kante Element 1    */
	     ? edge[0]->elem[1]
	     : edge[0]->elem[0]);
    UpdateEdge(edge[0], elem11, elem3);

    UpdateEdge(edge[1], elem11, elem12);	/* Mittel-Kante Element 1    */

    elem3  = ( edge[2]->elem[0] == elem1	/* rechte Kante Element 1    */
	     ? edge[2]->elem[1]
	     : edge[2]->elem[0]);
    UpdateEdge(edge[2], elem12, elem3);

    UpdateEdge(edge[3], elem11, elem21);	/*  linke Zwischen-Kante     */

    UpdateEdge(edge[4], elem12, elem22);	/* rechte Zwischen-Kante     */

    if (!boundary)
    {
      elem3  = ( edge[5]->elem[0] == elem2	/*  linke Kante Element 2    */
	       ? edge[5]->elem[1]
	       : edge[5]->elem[0]);
      UpdateEdge(edge[5], elem21, elem3);

      UpdateEdge(edge[6], elem21, elem22);	/* Mittel-Kante Element 2    */

      elem3  = ( edge[7]->elem[0] == elem2	/* rechte Kante Element 2    */
	       ? edge[7]->elem[1]
	       : edge[7]->elem[0]);
      UpdateEdge(edge[7], elem22, elem3);
    }

    /*___ Element-Freiheitsgrade der neuen Elemente z"ahlen _________________*/

    ElemDofs(elem11) = 0;
    ElemNodeEACH(elem11, node)
      ElemDofs(elem11) += NodeDofs(node);
    ElemNodeNEXT
    Debug4(("Dreieck %4d hat %d DOFs", ElemNumber(elem11), ElemDofs(elem11)));

    ElemDofs(elem12) = 0;
    ElemNodeEACH(elem12, node)
      ElemDofs(elem12) += NodeDofs(node);
    ElemNodeNEXT
    Debug4(("Dreieck %4d hat %d DOFs", ElemNumber(elem12), ElemDofs(elem12)));

    if (!boundary)
    {
      ElemDofs(elem21) = 0;
      ElemNodeEACH(elem21, node)
	ElemDofs(elem21) += NodeDofs(node);
      ElemNodeNEXT
      Debug4(("Dreieck %4d hat %d DOFs",
	      ElemNumber(elem21), ElemDofs(elem21)));

      ElemDofs(elem22) = 0;
      ElemNodeEACH(elem22, node)
	ElemDofs(elem22) += NodeDofs(node);
      ElemNodeNEXT
      Debug4(("Dreieck %4d hat %d DOFs",
	      ElemNumber(elem22), ElemDofs(elem22)));
    }

    /*___ Element(e) sind nun verfeinert: Speicher freigeben ________________*/

    Mark(elem1) &= ~OM_Refine;
    Free(elem1->hist);
    Free(elem1->var );

    if (!boundary)
    {
      Mark(elem2) &= ~OM_Refine;
      Free(elem2->hist);
      Free(elem2->var );
    }

    /*___ Evtl. die Kinder im naechsten Durchgang weiter verfeinern? ________*/

    if (ElemRefs(elem1) > 1)
    {
      childRef += 2;			/* Meldung an BisectAdapt! Bescheid! */

      ElemRefs(elem11) = ElemRefs(elem1) - 1; Mark(elem11) |= OM_Refine;
      ElemRefs(elem12) = ElemRefs(elem1) - 1; Mark(elem12) |= OM_Refine;

#ifdef	EBUG
      Debug3(("Element %4d -> (%4d,%4d) mit %d-fach-Verfeinerung",
	       ElemNumber(elem1),
	       ElemNumber(elem11), ElemNumber(elem12), ElemRefs(elem1)));
#endif
    }

    if (!boundary && ElemRefs(elem2) > 1)
    {
      childRef += 2;			/* Meldung an BisectAdapt! Bescheid! */

      ElemRefs(elem21) = ElemRefs(elem2) - 1; Mark(elem21) |= OM_Refine;
      ElemRefs(elem22) = ElemRefs(elem2) - 1; Mark(elem22) |= OM_Refine;

#ifdef	EBUG
      Debug3(("Element %4d -> (%4d,%4d) mit %d-fach-Verfeinerung",
	       ElemNumber(elem2),
	       ElemNumber(elem21), ElemNumber(elem22), ElemRefs(elem2)));
#endif
    }

#ifdef	EBUG

    /*___ Debugging-Ausgaben ________________________________________________*/

    if (debug_ >= 5)
    {
      Debug5(("\nAlle Knoten an den zwei Elementen:"));
      for (i=0 ; i<13 ; i++)
	if (node[i] != NULL)
	  Debug5(("Knoten node[%d]:", i)), PrintNodeInfo(node[i]);

      Debug5(("\nAlle Kanten an den zwei Elementen:"));
      for (i=0 ; i<8 ; i++)
	if (edge[i] != NULL)
	  Debug5(("Kante  edge[%d]:", i)), PrintEdgeInfo(edge[i]);

      Debug5(("\nSub-Elemente von Element 1 (%3d):", elem1->number));
      PrintElemInfo(elem11);
      PrintElemInfo(elem12);

      if (!boundary)
      {
	Debug5(("\nSub-Elemente von Element 2 (%3d):", elem2->number));
	PrintElemInfo(elem21);
	PrintElemInfo(elem22);
      }
    }

#endif	/* EBUG */
  }

  return child;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : UnsectTriangle	- Vergroebern eines Dreiecks mit Nachbarn    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem11	  (i/o) - Dreieck				     *
 *									     *
 * Return     : PElem		- elem11: Vergroeberung unmoeglich	     *
 *				  sonst : elem11->parent		     *
 *									     *
 * Revisions  : 26-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PElem		UnsectTriangle(
PElem		elem11)
{
  PEdge		bedge;			/* Gemeinsame Kante (bisected edge)  */
  TBool		linear;			/* Linearer Ansatz, keine Mittelkn.? */
  TBool		boundary;		/* Liegt die Kante am Rand?	     */
  TCount	nodes;			/* Anzahl Element-Knoten	     */
  PElem		elem1, elem2;		/* Elemente auf groeberem Netz	     */
  TIndex	peak1, peak2;		/* Peaks der beiden Elemente	     */
  PElem		elem12, elem21, elem22; /* Nachbarelemente		     */
  TBool		ok1, ok2;		/* Vergroeberung moeglich?	     */
  PElem		elem3;			/* Element ausserhalb (fuer Update)  */
  PEdge		edge;			/* Kante fuer Update		     */
  TIndex	i;

  Assert((ElemNodes(elem11) == 3 || ElemNodes(elem11) == 6),
	 ("UnsectTriangle: 3- oder 6-knotige Dreiecke"));

  /*___ Ist dieses Element ueberhaupt verfeinert worden? ____________________*/

  elem3 = elem11;
  if (elem11->parent == NULL)
  {
    Debug((TXT("UnsectTriangle: triangle %4d is on coarsest mesh"),
	   ElemNumber(elem11)));
    return elem3;
  }

  /*___ Eltern und Nachbarn bestimmen _______________________________________*/

  elem1  = elem11->parent;		/* Element auf groeberem Netz	     */
  peak1  = ElemPeak(elem1);
  elem12 = elem11 == elem1->child	/* Nachbarelement		     */
	 ? elem1->child->next
	 : elem1->child;

  bedge  = elem1->edge[peak1];		/* Kante zwischen den Eltern	     */

  elem2  = bedge->elem[0] == elem1	/* Zweites Eltern-Element	     */
	 ? bedge->elem[1]
	 : bedge->elem[0];
  if (elem2 != NULL)
  {
    peak2  = ElemPeak(elem2);
    elem21 = elem2->child;
    elem22 = elem2->child->next;
  }
  else
  {
    peak2  = -1;
    elem21 = NULL;
    elem22 = NULL;
  }

  linear   = (bedge->node[2] == NULL);
  boundary = (bedge->elem[1] == NULL);
  nodes    = linear ? 3 : 6;

  Assert((boundary || elem2 != NULL), ("INTERNER FEHLER"));

  /*___ Sortieren der Kinder nach Element-Nummern ___________________________*/

  if (!boundary && elem11->number > elem21->number)
  {
    SWAP_INT(peak1 , peak2 );
    SWAP_PTR(elem1 , elem2 );
    SWAP_PTR(elem11, elem21);
    SWAP_PTR(elem12, elem22);
  }

  if (elem11->number > elem12->number)
    SWAP_PTR(elem11, elem12);

  if (!boundary && elem21->number > elem22->number)
    SWAP_PTR(elem21, elem22);

  /*___ Pruefen, ob Vergroeberung moeglich __________________________________*/

  ok1 = (Mark(elem11) & OM_Derefine)	/* Eltern-Element 1 pruefen	     */
     && (Mark(elem12) & OM_Derefine);
  ok2 = (elem2 == NULL)			/* Eltern-Element 2 pruefen	     */
     || ((Mark(elem21) & OM_Derefine)
      && (Mark(elem22) & OM_Derefine));

  if (!ok1 || !ok2)			/* Vergroeberung nicht moeglich?     */
  {
    Mark(elem11) &= ~OM_Derefine;	/* Markierungen ueberall loeschen... */
    Mark(elem12) &= ~OM_Derefine;
    if (elem2 != NULL)
    {
      Mark(elem21) &= ~OM_Derefine;
      Mark(elem22) &= ~OM_Derefine;
    }
    return elem3;			/* ... und tschuess!		     */
  }

#ifdef	EBUG
  if (elem2 == NULL)
  {
    Debug3(("UnsectTriangle: Dreieck %4d wird vergroebert (Randelement)",
	    ElemNumber(elem1)));
  }
  else
  {
    Debug3(("UnsectTriangle: Dreieck %4d wird vergroebert (Nachbar ist %4d)",
	    ElemNumber(elem1), ElemNumber(elem2)));
  }
#endif	/* EBUG */

  /*___ Element-History-Variablen extrapolieren (Kinder -> Eltern) __________*/

  if (!ExtraElemHists(elem1))
    Error((TXT("error in history extrapolation (%d)"), ElemNumber(elem1)));

  if (!boundary)
    if (!ExtraElemHists(elem2))
      Error((TXT("error in history extrapolation (%d)"), ElemNumber(elem2)));

  /*___ Kanten->Element-Beziehungen _________________________________________*/

  edge	 = elem11->edge[0];			/*  linke Kante Element 1    */
  elem3  = ( edge->elem[0] == elem11
	   ? edge->elem[1]
	   : edge->elem[0]);
  UpdateEdge(edge, elem1, elem3);

  edge	 = elem12->edge[0];			/* rechte Kante Element 1    */
  elem3  = ( edge->elem[0] == elem12
	   ? edge->elem[1]
	   : edge->elem[0]);
  UpdateEdge(edge, elem1, elem3);

  if (!boundary)
  {
    edge   = elem21->edge[0];			/*  linke Kante Element 2    */
    elem3  = ( edge->elem[0] == elem21
	     ? edge->elem[1]
	     : edge->elem[0]);
    UpdateEdge(edge, elem2, elem3);

    edge   = elem22->edge[0];			/* rechte Kante Element 2    */
    elem3  = ( edge->elem[0] == elem22
	     ? edge->elem[1]
	     : edge->elem[0]);
    UpdateEdge(edge, elem2, elem3);
  }

  /*___ Knoten->Element-Beziehungen updaten: Kind-Referenzen loeschen _______*/

  for (i=0 ; i<nodes ; i++)
  {
    NodeElemDel(elem11->node[i], elem11);
    NodeElemDel(elem12->node[i], elem12);

    if (!boundary)
    {
      NodeElemDel(elem21->node[i], elem21);
      NodeElemDel(elem22->node[i], elem22);
    }
  }

  /*___ Knoten->Element-Beziehungen updaten: Eltern-Referenzen anfuegen _____*/

  for (i=0 ; i<nodes ; i++)
  {
    NodeElemAdd(elem1->node[i], elem1);

    if (!boundary)
      NodeElemAdd(elem2->node[i], elem2);
  }

  /*___ Kanten innerhalb der Elemente loeschen ______________________________*/

  Assert((elem11->edge[2]->parent == bedge), ("INTERNER FEHLER"));

  bedge->child[2] = NULL;
  DL_DEL_NOCOUNT(elem11->edge[2]);
  DeleteEdge(elem11->edge[2]);

  if (!boundary)
  {
    Assert((elem22->edge[2]->parent == bedge), ("INTERNER FEHLER"));

    bedge->child[3] = NULL;
    DL_DEL_NOCOUNT(elem22->edge[2]);
    DeleteEdge(elem22->edge[2]);
  }

  /*___ Mittelknoten in den Elementen loeschen ______________________________*/

  if (!linear)
  {
    DeleteNode(elem11->node[3]);

    if (!boundary)
      DeleteNode(elem22->node[3]);
  }

  /*___ Elementliste: Kinder wieder durch Eltern ersetzen ___________________*/

       Pred(elem1)  = Pred(elem11);
       Succ(elem1)  = Succ(elem12);
  Succ(Pred(elem1)) = elem1;
  Pred(Succ(elem1)) = elem1;

  if (!boundary)
  {
	 Pred(elem2)  = Pred(elem21);
	 Succ(elem2)  = Succ(elem22);
    Succ(Pred(elem2)) = elem2;
    Pred(Succ(elem2)) = elem2;
  }

  /*___ Kind-Elemente loeschen ______________________________________________*/

  elem1->child = NULL;
  DeleteElem(elem11);
  DeleteElem(elem12);
  currMesh->geo.elems++;

  if (!boundary)
  {
    elem2->child = NULL;
    DeleteElem(elem21);
    DeleteElem(elem22);
    currMesh->geo.elems++;
  }

  /*___ Teilung der Kante rueckgaengig machen _______________________________*/

  UnsectEdge(bedge);

  /*___ Element(e) sind nun vergroebert: Speicher fuer i.Var. holen _________*/

  Mark(elem1) &= ~OM_Derefine;
  Mark(elem1) |=  OM_Changed;
  ElemVarsAlloc(elem1, ElemVars(elem1));

  if (!boundary)
  {
    Mark(elem2) &= ~OM_Derefine;
    Mark(elem2) |=  OM_Changed;
    ElemVarsAlloc(elem2, ElemVars(elem2));
  }

  return elem1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BisectAdapt	- Adaptivit"at mit "newest node bisection"   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i/o) - Netz					     *
 *									     *
 * Return     : TBool		- Waren Aenderungen am Netz?		     *
 *									     *
 * Revisions  : 26-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BisectAdapt(
PMesh		mesh)
{
  PDaeData	dae = &mainDaeData_;
  TBool		changed;
  PNode        *ndarr;
  TIndex	index;
  TCount	nodes;
  PNode		node;
  TIndex	n;
  TCount	elems;
  TCount	edges;
  PVector	u, up;
  PVector	q, qp;
  TCount	hists;
  PValue	hist_value;
  PValue	hist_deriv;
  TCount	hist_count;
  PValue	temp_value;
  PValue	temp_deriv;
  TIndex	i, j;

  currMesh = mesh;				/* Dies ist das Arbeits-Netz */

  MemENTER(MEM_Adaptive);

  /*=========================================================================*\
   * I. Als ERSTES die alten Daten des Solvers freigeben		     *
  \*=========================================================================*/

  if (!inDone)
    DaeDone(dae);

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
   * II. Am Anfang das Ausgangsnetz speichern				     *
  \*=========================================================================*/

  if (mesh->geo.elems0 == 0 && mesh->geo.elem0 == NULL)
  {
    MeshElemEACH(mesh, elem)
      SL_ADD(TElemList, mesh->geo.elems0, mesh->geo.elem0, elem);
    MeshElemNEXT

    MeshEdgeEACH(mesh, edge)
      SL_ADD(TEdgeList, mesh->geo.edges0, mesh->geo.edge0, edge);
    MeshEdgeNEXT
  }

  /*=========================================================================*\
   * 1. Verfeinern/Vergroebern des Netzes				     *
  \*=========================================================================*/

  /*___ Zuerst alle Dreiecke mit Markierung OM_Refine verfeinern ____________*/

  do
  {
    childRef = 0;			/* Keine Kinder zur Verfeinerung     */

    MeshElemEACH(mesh, elem)
      if (Mark(elem) & OM_Refine)
      {
	_listwalk_ = BisectTriangle(elem);
	_listnext_ = _listwalk_->succ;
      }
    MeshElemNEXT

    if (childRef)
      Message1((TXT("BisectAdapt: %4d elements are re-refined"), childRef));

  } while (childRef);			/* Solange Verfeinerung erwuenscht   */

  /*___ Dann uebrige Dreiecke mit Markierung OM_Derefine vergroebern ________*/

  MeshElemEACH(mesh, elem)
    if (Mark(elem) & OM_Derefine)
    {
      _listwalk_ = UnsectTriangle(elem);
      _listnext_ = _listwalk_->succ;
    }
  MeshElemNEXT

  /*___ Ist ueberhaupt etwas veraendert worden? _____________________________*/

  changed = FALSE;
  MeshNodeEACH(mesh, node)
    if (Mark(node) & OM_Changed)
      changed = TRUE;
    NodeDofEACH(node, dof)
      if (Mark(dof) & OM_Changed)
	changed = TRUE;
    NodeDofNEXT
  MeshNodeNEXT

  MeshElemEACH(mesh, elem)
    if (Mark(elem) & OM_Changed)
      changed = TRUE;
  MeshElemNEXT

  if (!changed)				/* Nichts veraendert? Dann ...	     */
  {
    if (!inDone)
      DaeStart(dae);			/* ... DAE-Loeser reinitialisieren,  */

    MemLEAVE();				/* ... Speicher-Statistik zurueck,   */

    return FALSE;			/* ... und raus!		     */
  }

  mesh->initialized = FALSE;		/* Alles muss neu gemacht werden!    */
  mesh->time_ok     = FALSE;
  mesh->node_ok     = FALSE;
  mesh->dofs_ok     = FALSE;
  mesh->hist_ok     = FALSE;

  /*=========================================================================*\
   * 2. Knoten-Numerierung neu berechnen				     *
  \*=========================================================================*/

  /*___ Daten der Numerierung korrigieren und anzeigen ______________________*/

  mesh->geo.ndmax = MaxNodeNumber(mesh);
  mesh->geo.elmax = MaxElemNumber(mesh);
  mesh->geo.edmax = MaxEdgeNumber(mesh);

  nodes		  = CountNodes(mesh);
  elems		  = CountElems(mesh);
  edges		  = CountEdges(mesh);

  Debug2(("Max. Index Knoten   im Baum: %4d"  , mesh->geo.ndmax));
  Debug2(("Gesamtzahl Knoten   im Baum: %4d"  ,		  nodes));
  Debug2(("Gesamtzahl Knoten   im Netz: %4d\n", mesh->geo.nodes));

  Debug2(("Max. Index Element  im Baum: %4d"  , mesh->geo.elmax));
  Debug2(("Gesamtzahl Elemente im Baum: %4d"  ,		  elems));
  Debug2(("Gesamtzahl Elemente im Netz: %4d\n", mesh->geo.elems));

  Debug2(("Max. Index Kante    im Baum: %4d"  , mesh->geo.edmax));
  Debug2(("Gesamtzahl Kanten   im Baum: %4d"  ,		  edges));
  Debug2(("Gesamtzahl Kanten   im Netz: %4d"  , mesh->geo.edges));

  /*___ Globale Knoten-Numerierung in Ordnung bringen (z.B. fuer "write") ___*/

  n = 1;
  MeshNodeEACH(mesh, node)
    NodeNumber(node) = n;
    NodeGlobal(node) = n;
    n++;
  MeshNodeNEXT

  /*___ Knoten intern neu numerieren (Matrix-Struktur!) _____________________*/

  if (!inDone)
    MainRenumber(mesh);

  /*=========================================================================*\
   * 3. Freiheitsgrade umkopieren					     *
  \*=========================================================================*/

#ifdef	EBUG

  /*___ Debugging: Pruefen der Anzahl der DOFs im Netz ______________________*/

  {
    TCount	mesh_dofs = 0;
    MeshNodeEACH(mesh, node)
      mesh_dofs += NodeDofs(node);
    MeshNodeNEXT

    Assert((mesh_dofs == MeshDofs(mesh)),
	   ("Unterschied Netz-DOFs: Netz=%d, Knotensumme=%d",
	    MeshDofs(mesh), mesh_dofs));
  }

#endif	/* EBUG */

  /*___ Neue globale Vektoren _______________________________________________*/

  u  = VectorNew(MeshDofs(mesh));
  up = VectorNew(MeshDofs(mesh));

  if (!inDone)
    Message(("System hat %d Freiheitsgrade (D.O.F.'s)", MeshDofs(mesh)));

  /*___ Weise allen DOFs einen neuen Index zu (vgl. MeshDofsAssign) _________*/

  if (!inDone)
  {
    Message(("Bestimme DOF-Indizes im Gleichungssystem ..."));

    /*___ Lege Knoten-Feld zur schnellen Zuordnung Nummer -> Knoten an ______*/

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

    /*___ Gehe alle Knoten durch ____________________________________________*/

    index = 1;
    for (n=1 ; n<=nodes ; n++)
    {
      /*___ Hole Knoten mit Nummer 'n' ueber das Umsetzungs-Feld ____________*/

      node = ndarr[n];

      /*___ Weise allen DOFs ihre Indizes zu ________________________________*/

      NodeDofEACH(node, dof)
	dof->number = index++;
      NodeDofNEXT
    }

    /*___ Gib das Knoten-Feld wieder frei ___________________________________*/

    Free(ndarr);
  }
  else
  {
    index = 1;					/* Falls von BisectDone aus, */
    MeshDofEACH(mesh, dof)			/* nur schnell Dummy-Indizes */
      dof->number = index++;			/* zuweisen!		     */
    MeshDofNEXT
  }

  /*___ Kopiere Daten und setze neue Zeiger _________________________________*/

  MeshDofEACH(mesh, dof)

    /*___ Daten aus den DOFs in die globalen Vektoren kopieren ______________*/

    VectorSetVal(u , dof->number, *dof->u );
    VectorSetVal(up, dof->number, *dof->up);

    /*___ Neuer DOF? Dann Hilfszeiger freigeben _____________________________*/

    if (Mark(dof) & OM_Changed)
    {
      Free(dof->u );
      Free(dof->up);
      Mark(dof) &= ~OM_Changed;
    }

    /*___ Zeiger in die neuen globalen Vektoren setzen ______________________*/

    dof->u  = VectorGetPtr(u , dof->number);
    dof->up = VectorGetPtr(up, dof->number);
  MeshDofNEXT

  /*___ Neue globale Vektoren sind nun ok ___________________________________*/

  VectorFree(mesh->alg.u );
  VectorFree(mesh->alg.up);

  mesh->alg.u	= u;
  mesh->alg.up	= up;
  mesh->dofs_ok = TRUE;

  /*=========================================================================*\
   * 4. History-Variablen umkopieren					     *
  \*=========================================================================*/

  /*___ Bestimme die Anzahl der History-Variablen des (neuen) Netzes ________*/

  hists = 0;
  MeshElemEACH(mesh, elem)
    hists += ElemHists(elem) * ElemGaussCount(elem,0);
  MeshElemNEXT
  MeshHist(mesh) = hists;

  if (hists > 0)
  {
    /*___ Kopiere alle History-Variablen in temp. globale Vektoren __________*/

    q  = VectorNew(hists);			/* Speicher fuer Vektoren    */
    qp = VectorNew(hists);

    index = 1;
    MeshElemEACH(mesh, elem)
      hist_value = ElemHistOldQ (elem, 0);
      hist_deriv = ElemHistOldQP(elem, 0);
      hist_count = ElemHists(elem) * ElemGaussCount(elem,0);
      temp_value = VectorGetPtr(q , index);
      temp_deriv = VectorGetPtr(qp, index);

      /*___ Kopiere die Daten _______________________________________________*/

      for (j=0 ; j<hist_count ; j++)
      {
	temp_value[j] = hist_value[j];
	temp_deriv[j] = hist_deriv[j];
      }

      /*___ Gib den lokalen Speicher frei (bei neuen Elementen) _____________*/

      if (Mark(elem) & OM_Changed)
      {
	if (elem->hist)
	{
	  Free(elem->hist[0]);
	  Free(elem->hist[1]);
	  Free(elem->hist   );
	}
	Mark(elem) &= ~OM_Changed;
      }

      index += hist_count;
    MeshElemNEXT

    /*___ Gib alte (globale) History-Vektoren frei und allokiere neue _______*/

    VectorFree(mesh->alg.q);
    VectorFree(mesh->alg.qs);
    for (i=0 ; i<MAX_STAGES ; i++)
      VectorFree(mesh->alg.qps[i]);
    mesh->alg.qp = NULL;

    MeshHistAlloc(mesh, dae->rkm.s, dae->rkm.euler);

    if (!inDone)
      Message(("System hat %d History-Variablen", MeshHist(mesh)));

    /*___ Kopiere alle History-Variablen aus temp. globalen Vektoren ________*/

    index = 1;
    MeshElemEACH(mesh, elem)
      hist_value = ElemHistOldQ (elem,0);
      hist_deriv = ElemHistOldQP(elem,0);
      hist_count = ElemHists(elem) * ElemGaussCount(elem,0);
      temp_value = VectorGetPtr(q , index);
      temp_deriv = VectorGetPtr(qp, index);

      for (j=0 ; j<hist_count ; j++)
      {
	hist_value[j] = temp_value[j];
	hist_deriv[j] = temp_deriv[j];
      }

      index += hist_count;
    MeshElemNEXT

    /*___ Gib temp. globale Vektoren wieder frei ____________________________*/

    VectorFree(q);
    VectorFree(qp);

    if (!inDone)
    {
      /*___ History-Variable LAMPL auf 0 setzen _____________________________*/

#ifdef	NEVER
      Warning(("History-Variable LAMPL wird ueberall auf 0 gesetzt"));
      MeshElemEACH(mesh, elem)
      {
	PVarDef vardef;
	TCount	count;
	TIndex	q;
	PValue	hist;

	vardef = PhysVarFromId(elem->phys->type, "LAMPL");
	if (vardef != NULL && vardef->hist)
	{
	  count = ElemGaussCount(elem, 0);
	  for (q=0 ; q<count ; q++)
	  {
	    hist = ElemHistOldQ(elem, q);
	    hist[vardef->index] = ZERO;
	  }
	}
      }
      MeshElemNEXT
#endif

      /*___ History-Variable LAMPL (Lambda pl.) auf Positivitaet pruefen ____*/

#ifdef	NEVER
      MeshElemEACH(mesh, elem)
      {
	PVarDef vardef;
	TCount	count;
	TIndex	q;
	PValue	hist;

	vardef = PhysVarFromId(elem->phys->type, "LAMPL");
	if (vardef != NULL && vardef->hist)
	{
	  count = ElemGaussCount(elem, 0);
	  for (q=0 ; q<count ; q++)
	  {
	    hist = ElemHistOldQ(elem, q);
	    if (hist[vardef->index] < ZERO)
	    {
	      Warning(("LAMPL (El.%4d, GP %d) ist %14.7E",
		       ElemNumber(elem), q, hist[vardef->index]));
	      hist[vardef->index] = ZERO;
	    }
	  }
	}
      }
      MeshElemNEXT
#endif
    }
  }

  mesh->hist_ok = TRUE;

  /*=========================================================================*\
   * 5. Alle Markierungen loeschen					     *
  \*=========================================================================*/

#ifdef	EBUG

  MeshElemEACH(mesh, elem)
    if (Mark(elem) & OM_Changed)
      Debug4(("Element %3d wurde erzeugt/geaendert (%2d DOFs)",
	      ElemNumber(elem), ElemDofs(elem)));
  MeshElemNEXT

  MeshNodeEACH(mesh, node)
    if (Mark(node) & OM_Changed)
      Debug4(("Knoten  %3d wurde erzeugt/geaendert (%2d DOFs)",
	      NodeNumber(node), NodeDofs(node)));
  MeshNodeNEXT

#endif	/* EBUG */

  MeshNodeEACH(mesh, node)
    Mark(node) = 0;
    NodeDofEACH(node, dof)
      Mark(dof) = 0;
    NodeDofNEXT
  MeshNodeNEXT

  MeshElemEACH(mesh, elem)
    Mark(elem) = 0;
  MeshElemNEXT

  /*=========================================================================*\
   * 6. History-Variablen "nachglaetten"				     *
  \*=========================================================================*/

#ifdef	DIES_FUEHRT_ZUM_GNADENLOSEN_ABSTURZ

  /*
   * Dies fuehrt dazu, dass Verfeinerung die Fliessbedingung verletzt ist
   * und liefert anschliessend negative Lambdas ....
   */

  {
    PElem	elem1;			/* Erstes Element im Netz	     */
    TCount	vars;			/* Anzahl History-Variablen	     */
    char      **varid;			/* Namen  History-Variablen	     */
    PVector    *vnode;			/* Knoten-Vektoren mit SPR-Werten    */
    TIndex	i, j, q;		/* Schleifenzaehler		     */
    TIndex	order;			/* Index der Integrationsordnung     */
    TCount	count;			/* Zahl der Quadraturknoten	     */
    TCoord	local;			/* Quadraturknoten: Lokale  Position */
    TValue	weight;			/* Quadraturknoten: Gewicht	     */
    TCoord	global;			/* Quadraturknoten: Globale Position */
    TValue	det;			/* Quadraturknoten: Determinante     */
    TTrans	inv;			/* Transformations-Matrix	     */
    TValue	value[MAX_VALUES];	/* Feld der Formfunktionen	     */
    TCoord	deriv[MAX_VALUES];	/* Feld der Ableitungen		     */

    /*
     * Voraussetzung: Alle Elemente im Netz sind GLEICHARTIG, d.h. gleiche HV!
     */

    elem1 = MeshFirstElem(mesh);
    vars  = ElemHists(elem1);

    /*___ Speicher fuer die Variablen-Namen und Knoten-Vektoren holen _______*/

    AllocNew(varid, char * , vars);
    AllocNew(vnode, PVector, vars);

    /*___ Variablen-Namen der History-Variablen eintragen ___________________*/

    j = 0;
    ArrayEACH(elem1->phys->var, TVarDef, var)
      if (var->hist)
      {
	AllocNew(varid[j], char,      MAX_NICKNAME);
	strncpy (varid[j], var->name, MAX_NICKNAME);
	j++;
      }
    ArrayNEXT

    /*___ History-Variablen an die Knoten projizieren (glaetten) ____________*/

    MeshCalcSPR(mesh, vars, varid, vnode);

    /*___ Geglaettete History-Variablen an den Gauss-Punkten auswerten ______*/

    order = 0;
    MeshElemEACH(mesh, elem)
      count = ElemGaussCount(elem, order);
      for (q=0 ; q<count ; q++)
      {
	/*___ Gauss-Punkt holen und Formfunktionen auswerten ________________*/

	ElemGaussPoint(elem, order, q, local, &weight);
	ShapeTransEval(elem, TRUE, local, global, &det, inv, value, deriv);

	/*___ Geglaettete History-Variablen ausrechnen ______________________*/

	hist_value = ElemHistOldQ(elem, q);
	for (j=0 ; j<vars ; j++)
	  hist_value[j] = 0.0;

	i = 0;
	ElemNodeEACH(elem, node)
	  for (j=0 ; j<vars ; j++)
	    hist_value[j] += value[i]
			   * VectorGetVal(vnode[j], NodeGlobal(node));
	  i++;
	ElemNodeNEXT
      }
    MeshElemNEXT

    /*___ Speicher freigeben ________________________________________________*/

    for (j=0 ; j<vars ; j++)
    {
	    Free(varid[j]);
      VectorFree(vnode[j]);
    }

    Free(varid);
    Free(vnode);
  }

#endif	/* DIES_FUEHRT_ZUM_GNADENLOSEN_ABSTURZ */

  /*=========================================================================*\
   * 7. DAE-Loeser mit neuen Daten fuettern				     *
  \*=========================================================================*/

  if (!inDone)
  {
    MainDaeConnect(mesh);
    MeshPrintInfo(mesh);
    MainDisplay();
  }

  /*=========================================================================*\
   * 8. Residuums-Auswertung zur Aktualisierung der internen Variablen	     *
  \*=========================================================================*/

  if (!inDone)
  {
    dae->fcn.fcn(&dae->info,
		  dae->sca.t, dae->vec.y, dae->vec.yp,
		 &dae->newton.r);
    Message(("Residuumsnorm   ||r||_2 = " PF_V, VectorNorm2(dae->newton.r)));
  }

  MemLEAVE();

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Schliessen des Moduls					     *
\*---------------------------------------------------------------------------*/
void		BisectDone()
{
#ifdef	EBUG

  /*
   * Das Netz wird auch in MeshDone (bzw. MeshDoFree) freigegeben;
   * dies hier nur zum Test der kompletten Vergroeberung!
   */

  PMesh		mesh = currMesh = mesh_;
  TBool		ok;

  if (mesh->geo.elem0 && mesh->geo.edge0)
  {
    /*___ Gesamte Hierarchie durch Vergroebern freigeben ____________________*/

    inDone = TRUE;
    ok	   = TRUE;

    while (ok && mesh->geo.elems > mesh->geo.elems0)
    {
      /*___ Alle Elemente zum Vergroebern markieren _________________________*/

      MeshElemEACH(mesh, elem)
	Mark(elem) = OM_Derefine;
      MeshElemNEXT

      ok = BisectAdapt(mesh);
    }

    /*___ Ausgangsnetz freigeben (nur Zeiger!) ______________________________*/

    MeshElemEACH(mesh, elem)
      SL_DELETE(TElemList, mesh->geo.elems0, mesh->geo.elem0, elem);
    MeshElemNEXT

    MeshEdgeEACH(mesh, edge)
      SL_DELETE(TEdgeList, mesh->geo.edges0, mesh->geo.edge0, edge);
    MeshEdgeNEXT

    inDone = FALSE;
  }

#endif	/* EBUG */
}

/*---------------------------------------------------------------------------*\
 *		Abspeichern einer Referenz auf ein Netz-Objekt		     *
\*---------------------------------------------------------------------------*/
TBool		ObjectSaveRef(
FILE	       *f,
PObject		object,
TBool		binary)
{
  TIndex	objidx;

  if (object == NULL)
    objidx = 0;
  else
    objidx = object->number;

  return FileSaveIndex(f, &objidx, 1, binary);
}

/*---------------------------------------------------------------------------*\
 *		Laden einer Referenz auf ein Netz-Objekt		     *
\*---------------------------------------------------------------------------*/
TBool		ObjectLoadRef(
FILE	       *f,
PIndex		objidx,
TBool		binary)
{
  return FileLoadIndex(f, objidx, 1, binary);
}


#endif	/* DIM==2 */

/*______________________________ End of File ________________________________*/
