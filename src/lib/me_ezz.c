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
 *	Module:		MeshEstimZZ
 *	Description:	Error estimation with Zienkiewicz/Zhu (ZZ)
 *			Superconvergent Patch Recovery (SPR) technique
 *
 *	File name:	$RCSfile: me_ezz.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_ezz.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/11/03 14:51:17 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_ezz.c,v $
 * Revision 4.1  2000/11/03 14:51:17  ammann
 * Neue Auswahlmoeglichkeit bei emeth (OMX); nur der maximale Fehler pro Element
 * wird beruecksichtigt
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.17  1999/12/21 20:21:21  markert
 * Erweiterung von MeshVarOrDofAtNodes auf 3-d
 *
 * Revision 3.16  1999/12/03 08:34:04  ammann
 * Fehlermeldung in MeshBefore und MeshAccept nur dann, wenn Ortsadaptivitaet
 * eingeschaltet ist (mesh.c); Absturz behoben (linux, me_ezz.c)
 *
 * Revision 3.15  1999/11/04 10:27:02  ellsiepe
 * ZZ-Fehlerindikator (emeth=ZZ) liefert die Energienorm statt der L2-Norm
 *
 * Revision 3.14  1999/11/04 09:20:10  ammann
 * Ortsadaptivitaet ist nun defaultmaessig aus ...
 *
 * Revision 3.13  1999/09/03 06:50:44  ammann
 * Anzahl von MAX_INDICATORS auf 15 erhoeht
 *
 * Revision 3.12  1999/02/19 19:14:54  ellsiepe
 * Anpassungen, damit PANDAS 3D wieder laeuft
 *
 * Revision 3.11  1999/02/19 16:58:14  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.10  1999/02/16 18:07:55  ellsiepe
 * Neue Verfeinerungsstrategie Ortsadaptivitaet: Fixed Fraction (FF)
 *
 * Revision 3.9  1999/01/25 13:17:33  ellsiepe
 * Vollstaendige Ueberarbeitung der Dichtefunktion (MeshEstim) und Routinen
 * fuer die Berechnung der Fehlerindikatoren (MeshEstimZZ / MeshEstimSPR)
 *
 * Revision 3.8  1998/12/07 13:04:47  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.7  1998/12/01 19:27:34  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.6  1998/09/13 13:14:11  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
 * Revision 3.5  1998/08/12 08:50:31  ellsiepe
 * Martin Ammann: Adaptivitaet mit Wiedervernetzung - ALPHA RELEASE -
 *
 * Revision 3.4  1998/07/03 18:49:23  ellsiepe
 * Residuenbasierter Fehlerindikator geloescht (war Test-Version)
 *
 * Revision 3.3  1998/06/30 10:27:42  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.2  1998/02/27 14:16:36  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.1  1997/10/06 16:16:06  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/23 14:20:20  ellsiepe
 * Neue Funktion MeshVarOrDofAtNodes: Werte an FEM-Knoten (auch fuer VIS)
 * Neue Funktion MeshEstimTPM: Fehlerindikator T^S_E / w_F / eps_Sp gewichtet
 *
 * Revision 3.0  1997/08/27 16:51:41  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.7  1997/08/27  16:49:27  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.6  1997/08/26  16:08:05  ellsiepe
 * Aufteilung von MeshCalcSPR: Neue Funktionen NodeCalcSPR und NodeCalcVar
 * Ueberarbeitung Adaptivitaet (Test-Version!): Optimale Netz-Verfeinerung
 *
 * Revision 2.5  1997/05/10  18:41:01  ellsiepe
 * Noch ein paar Debug?-Makros
 *
 * Revision 2.4  1997/05/10  16:55:42  ellsiepe
 * Verfeinertes Debugging mit Debug?-Makros
 *
 * Revision 2.3  1997/05/09  19:18:21  ellsiepe
 * Saubere Behandlung von Rand-Knoten sowie Erkennung von Knoten,
 * fuer die kein LS-Fit ueber einen Element-Patch existiert
 *
 * Revision 2.2  1997/04/21  20:34:53  ellsiepe
 * Verwendung von Modul TRANSFER fuer den Least Squares Fit
 *
 * Revision 2.1  1997/04/15  09:26:55  ellsiepe
 * Korrekturen fuer 3D
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.2  1997/04/01  16:04:48  ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.1  1997/02/28  14:52:08  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: me_ezz.c,v 4.1 2000/11/03 14:51:17 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "me_ezz.h"			/* prototyping			     */
#include "lapack.h"
#include "files.h"
#include "macro.h"
#include "main.h"
#include "matrix.h"
#include "phynames.h"
#include "text.h"
#include "me_tra.h"
#include "vector.h"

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
#define DGELS	dgels
#else
#define DGELS	dgels_
#endif

#define USE_NORMALIZED
#define ORDINDX		0

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define SWAP_INT(i1,i2) { int	help = i1; i1 = i2; i2 = help; }
#define SWAP_PTR(p1,p2) { void *help = p1; p1 = p2; p2 = help; }

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread char	       *estimName_[] =
		{"None",
		 "ZZ",
		 "SPR",
		 "OMX"};

__thread char	       *refineName_[] =
		{"None",
		 "ZZ",
		 "OB",
		 "GLP",
		 "FF"};

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeCalcSPR	- Superconvergent Patch Recovery (Knoten)    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Netz					     *
 *		mat	  (i  ) - Material-Index (-1 = alle Materialien)     *
 *		vars	  (i  ) - Zahl der Variablen			     *
 *		varid	  (i  ) - Feld der Variablen-Namen		     *
 *		val	  (  o) - Feld der Variablen-Werte am Knoten (proj.) *
 *		patch	  (i  ) - Alle Knoten: Feld mit Angabe ob eig. Patch *
 *		count	  (i/o) - Alle Knoten: Feld mit Anzahlen fuer Mitt.  *
 *		vnode	  (i/o) - Alle Knoten: Feld der Knoten-Projektionen  *
 *									     *
 * Return     : TBool		- LS-Fit in Ordnung?			     *
 *									     *
 * Revisions  : 27-02-97	- written by Peter Ellsiepen		     *
 *		16-04-97	- P.E.: Auslagerung Least Squ. -> Transfer   *
 *		22-08-97	- P.E.: Trennung in NodeCalcSPR/MeshCalcSPR  *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		NodeCalcSPR(
PNode		node,			/* Knoten			    i*/
TIndex		mat,			/* Nur Elemente mit diesem Material i*/
TCount		vars,			/* Zahl der inneren Variablen	    i*/
char	       *varid[],		/* Feld der Variablen-Namen	    i*/
TValue		val[],			/* Feld der Werte (dieser Knoten)   o*/
TBool		patch[],		/* Feld mit Booleans, ob eig. Patch i*/
TCount		count[],		/* Feld mit Anzahlen fuer Mittelung o*/
PVector		vnode[])		/* Feld der Knoten-Projektionen     o*/
{
  TIndex	index;			/* Knotenindex			     */
  TIndex	order;			/* Index Quadraturordnung	     */
  PVarDef	vardef;			/* Variablendefinition im Element    */
  TCount	qnum;			/* Anzahl der Gauss-P. im Element    */
  TIndex	q;			/* Index  der Gauss-P. im Element    */
  TCount	gauss;			/* Anzahl der Gauss-K. im Patch      */
  TCount	elems;			/* Anzahl der Elemente im Patch      */
  PElem        *elem = NULL;		/* Feld   der Elemente im Patch      */
  PMatrix	B    = NULL;		/* Funktionswerte / LS-Loesung	     */
  TCoord	min, max;		/* Bounding Box der Patch-Gausspunkte*/
  TCount	ord;			/* Anzahl der Ansatz-Polynome	     */
  TIndex	e, j;			/* Schleifenzaehler		     */

  /*=========================================================================*\
   * 1. Initialisierung							     *
  \*=========================================================================*/

  /*___ Knotenindex _________________________________________________________*/

  index = NodeGlobal(node);

  /*___ Anzahl Gauss-Knoten im Knoten-Patch bestimmen (Material beachten!) __*/

  order = 0;
  gauss = 0;
  elems = 0;
  NodeElemEACH(node, this)
    if (mat < 0 || this->mat == mat)		/* Richtiges Material?	     */
    {
      gauss += ElemGaussCount(this, order);
      elems++;
    }
  NodeElemNEXT

  /*=========================================================================*\
   * 2a. Bei zu wenigen Gauss-Punkten einfache Mittelung der Werte	     *
  \*=========================================================================*/

  /*___ LS-Fit erst ab 3 Gauss-Punkten moeglich! ____________________________*/

  if (gauss < 3)				/* 3 Punkte def. eine Ebene  */
  {
    Warning((TXT("NodeCalcSPR: only %d gauss points at node %d"),
	     gauss, index));

    /*___ Einfache Mittelung ueber die vorhandenen Werte ____________________*/

    for (j=0 ; j<vars ; j++)
      val[j] = ZERO;

    NodeElemEACH(node, this)
      if (mat < 0 || this->mat == mat)		/* Richtiges Material?	     */
      {
	for (j=0 ; j<vars ; j++)
	{
	  /*___ Bestimme Variable ___________________________________________*/

	  vardef = PhysVarFromId(this->phys->type, varid[j]);
	  if (vardef == NULL || vardef->index == -1)
	  {
	    Error((TXT("NodeCalcSPR: unknown variable %s in element %d"),
		   varid[j], ElemNumber(this)));
	    continue;
	  }

	  /*___ Alle Gauss-Punkte des Elements durchgehen ___________________*/

	  qnum = ElemGaussCount(this, ORDINDX);
	  for (q=0 ; q<qnum ; q++)
	    val[j] += ElemGetVarValue(this, q, vardef);
	}
      }
    NodeElemNEXT

    for (j=0 ; j<vars ; j++)
      val[j] /= (TValue)gauss;

    return TRUE;
  }

  /*=========================================================================*\
   * 2b. Ausfuehren von SPR mit LS-Fit je "brauchbarem" Knoten		     *
  \*=========================================================================*/

  /*___ Alle Elemente des Knoten-Patch im Feld 'elem' sammeln _______________*/

  Allocate(elem, PElem, elems);

  elems = 0;
  NodeElemEACH(node, this)
    if (mat < 0 || this->mat == mat)		/* Richtiges Material?	     */
      elem[elems++] = this;
  NodeElemNEXT

  Assert((elems <= NodeElems(node)), ("INTERNER FEHLER"));

  /*___ Least Squares Fit auf dem Patch berechnen ___________________________*/

  Debug3(("SPR: Patch fuer Knoten %d", index));

  if (!TransPatchCalcLS(elems, elem, vars, varid, &B, min, max, &ord))
  {
    Error(("SPR: Fehler im Patch von Knoten %d", index));
    Free(elem);
    Free(B);
    return FALSE;
  }

  /*=========================================================================*\
   * 3a. Evtl. Projektion an andere Patch-Knoten			     *
  \*=========================================================================*/

  if (count && vnode && patch)
  {
    /*___ Projektion an andere Patch-Knoten: Initialisierung ________________*/

    for (e=0 ; e<elems ; e++)
    {
      ElemNodeEACH(elem[e], node2)
	Mark(node2) &= ~OM_Used;
      ElemNodeNEXT
    }
    Mark(node) |= OM_Used;

    /*___ Projektion an andere Patch-Knoten: Ausfuehrung ____________________*/

    for (e=0 ; e<elems ; e++)
    {
      ElemNodeEACH(elem[e], node2)
	index = NodeGlobal(node2);

	if (!patch[index]			/* Kein eigener Patch ...    */
	 && !(Mark(node2) & OM_Used))		/* ... und nicht bearbeitet? */
	{

#ifdef	EBUG
  /* function NodeEdges() in this Block works only in 2D.
   * I have no idea what this block is for.
   */
  #if (DIM == 2)    
	  if	  (Mark(node2) & OM_Boundary)
	    Debug4(("SPR: Knoten %4d: Patch-Randknoten   %4d",
		    NodeGlobal(node), NodeGlobal(node2)));
	  else if (NodeEdges(node2) == 1)
	    Debug4(("SPR: Knoten %4d: Patch-Mittelknoten %4d",
		    NodeGlobal(node), NodeGlobal(node2)));
	  else
	    Debug4(("SPR: Knoten %4d: Patch-Eckknoten    %4d",
		    NodeGlobal(node), NodeGlobal(node2)));
  #endif
#endif

	  (void) TransEvalLS(B, min, max, ord, node2->ref, val);

	  count[index]++;
	  for (j=0 ; j<vars ; j++)
	    VectorAddVal(vnode[j], index, val[j]);

	  Mark(node2) |= OM_Used;
	}
      ElemNodeNEXT
    }
  }

  /*=========================================================================*\
   * 3b. Projektion an den Knoten selbst				     *
  \*=========================================================================*/

  index = NodeGlobal(node);

  (void) TransEvalLS(B, min, max, ord, node->ref, val);

  if (count)
    count[index]++;

  if (vnode)
    for (j=0 ; j<vars ; j++)
      VectorAddVal(vnode[j], index, val[j]);

  /*___ Felder freigeben ____________________________________________________*/

  MatrixFree(B);
  Free(elem);

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NodeCalcVar	- Wert einer internen Variablen am Knoten    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Netz					     *
 *		mat	  (i  ) - Material-Index fuer Patch-Elemente	     *
 *		varid	  (i  ) - Variablen-Name			     *
 *									     *
 * Return     : TValue		- Wert der Variablen			     *
 *									     *
 * Revisions  : 22-08-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TValue		NodeCalcVar(
PNode		node,
TIndex		mat,
char	       *varid)
{
  PVarDef	vardef;
  TValue	val;

  /*___ Pruefen, ob Variable vorhanden ______________________________________*/

  vardef = PhysVarFromId(node->elem->data->phys->type, varid);
  if (vardef == NULL || vardef->index == -1)
    return 0.0;

  /*___ SPR fuer Knoten berechnen ___________________________________________*/

  if (!NodeCalcSPR(node, mat, 1, &varid, &val, NULL, NULL, NULL))
  {
    Warning(("SPR: Knotenpatch fuer Knoten %d zu klein", NodeGlobal(node)));
    return 0.0;
  }

  return val;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshCalcSPR	- Superconvergent Patch Recovery	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *		vars	  (i  ) - Zahl der inneren Variablen		     *
 *		varid	  (i  ) - Feld der Variablen-Namen		     *
 *		vnode	  (i/o) - Feld der Knoten-Projektionen		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 27-02-97	- written by Peter Ellsiepen		     *
 *		16-04-97	- P.E.: Auslagerung Least Squ. -> Transfer   *
 *		22-08-97	- P.E.: Trennung in NodeCalcSPR/MeshCalcSPR  *
 *		25-02-99	- B.M.: Erweiterung 3-d			     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshCalcSPR(
PMesh		mesh,			/* Netz				    i*/
TCount		vars,			/* Zahl der inneren Variablen	    i*/
char	       *varid[],		/* Feld der Variablen-Namen	    i*/
PVector		vnode[])		/* Feld der Knoten-Projektionen     o*/
{
  PCount	count = NULL;		/* Feld mit Anzahlen fuer Mittelung  */
  PBool		patch = NULL;		/* Feld mit Booleans, ob eig. Patch  */
  PValue	val   = NULL;		/* Knotenwerte der int. Variablen    */
  TIndex	index;			/* Knotenindex			     */
  TBool		bound;			/* Randknoten?			     */
  TCount	gauss;			/* Anzahl der Gauss-K. im Patch      */
  TIndex	j;			/* Schleifenzaehler		     */

  /*=========================================================================*\
   * 1. Initialisierungen						     *
  \*=========================================================================*/

  AllocNew(count, TCount, MeshNodes(mesh)+1);
  AllocNew(patch, TBool , MeshNodes(mesh)+1);
  AllocNew(val	, TValue, vars);

  for (j=0 ; j<vars ; j++)
  {
    vnode[j] = VectorResize(vnode[j], MeshNodes(mesh));
    VectorZero(vnode[j]);
  }

  MeshNodeEACH(mesh, node)
    index = NodeGlobal(node);

    /*___ Randknoten markieren ______________________________________________*/

    /* !!! WICHTIG !!! */
    /* Hier muss auf Materialgrenzen geachtet werden (>1 Wert je Knoten)     */

    bound = FALSE;

#if	(DIM == 2)
    NodeEdgeEACH(node, edge)
      if ( edge->elem[1] == NULL		/* Kante mit nur 1 Element...*/
       && (edge->node[0] == node		/* ... und Knoten auf Kante? */
	|| edge->node[1] == node
	|| edge->node[2] == node))
      {
	bound = TRUE;				/* Dann ist es ein Randknoten*/
	break;
      }
    NodeEdgeNEXT

#elif	(DIM == 3)
    /*___ Alle Flaechen durchgehen __________________________________________*/

    NodeSurfEACH(node, surf)

    /*___ Ist die Flaeche am Rand? __________________________________________*/

    if (surf->mark != 0)
    {
	bound = TRUE;				/* Dann ist es ein Randknoten*/
	break;
    }
    NodeSurfNEXT

#endif	/* DIM */
  
    if (bound)
      Mark(node) |=  OM_Boundary;
    else
      Mark(node) &= ~OM_Boundary;

    /*___ Zaehler fuer Mittelung initialisieren _____________________________*/

    count[index] = 0;

    /*___ Anzahl Gauss-Knoten im Knoten-Patch bestimmen _____________________*/

    /* !!! WICHTIG !!! */
    /* Hier muss auf Materialgrenzen geachtet werden (>1 Wert je Knoten)     */

    gauss = 0;
    NodeElemEACH(node, elem)
      gauss += ElemGaussCount(elem, 0);
    NodeElemNEXT

    /*___ LS-Fit ab 3 Gauss-Punkten (auch fuer Randknoten!) _________________*/

#if	(DIM == 2)
    patch[index] = (gauss >= 3);
#elif	(DIM == 3)
    patch[index] = (gauss >= 4);
#endif	/* DIM */

  MeshNodeNEXT

  /*=========================================================================*\
   * 2. Ausfuehren von SPR je "brauchbarem" Knoten			     *
  \*=========================================================================*/

  MeshNodeEACH(mesh, node)
    index = NodeGlobal(node);
    if (patch[index])
      (void) NodeCalcSPR(node, -1, vars, varid, val, patch, count, vnode);
  MeshNodeNEXT

  /*=========================================================================*\
   * 3. Mittelwerte ueber alle Patches bilden				     *
  \*=========================================================================*/

  MeshNodeEACH(mesh, node)
    index = NodeGlobal(node);
    if (count[index] == 0)
      Error(("SPR: Knoten %4d wurde nicht beruecksichtigt", index));
    else
      for (j=0 ; j<vars ; j++)
	VectorMltVal(vnode[j], index, 1.0 / (TValue)count[index]);
  MeshNodeNEXT

  /*___ Felder freigeben ____________________________________________________*/

  Free(count);
  Free(patch);
  Free(val);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshVarOrDofAtNodes	- Build vector of nodal values	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *		varOrDof  (i  ) - Variablen- oder Freiheitsgrad-Name	     *
 *		vnode	  (i/o) - Vektor der Knoten-Werte		     *
 *									     *
 * Return     : TIndex		- 1=DOF, 2=VAR, sonstiges=Fehler	     *
 *									     *
 * Revisions  : 15-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		MeshVarOrDofAtNodes(
PMesh		mesh,
char	       *varOrDof,
PVector        *vnode)
{
  PElem		elem;
  PVarDef	var;
  TIndex	dof;
  TIndex	ret = -1;

  elem = MeshFirstElem(mesh);
  var  = PhysVarFromId (elem->phys->type, varOrDof);
  dof  = ShapeDofFromId(elem->shape	, varOrDof);

  if	  (dof != -1)
  {
    /*___ Knoten-Freiheitsgrade sammeln _____________________________________*/

    *vnode = VectorResize(*vnode, MeshNodes(mesh));

    MeshNodeEACH(mesh, node)
      dof = ShapeDofFromId(node->elem->data->shape, varOrDof);
      VectorSetVal(*vnode, NodeGlobal(node), NodeGetDofValue(node, dof));
    MeshNodeNEXT

    ret = 1;
  }
  else if (var != NULL && var->index != -1)
  {
    /*___ Variable an die Knoten projizieren ________________________________*/

    MeshCalcSPR(mesh, 1, &varOrDof, vnode);

    ret = 2;
  }
  else
  {
    Error(("Freiheitsgrad/Variable unbekannt: \"%s\"", varOrDof));
    VectorFree((*vnode));
  }

  return ret;
}

#if	(DIM == 2)		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/
/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshEstimSPR	- Beliebiger Fehler-Indikator mit SPR	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *		energy    (i  ) - Verwende "Energienorm"?		     *
 *		vars	  (i  ) - Groesse: Zahl der internen Variablen	     *
 *		varid	  (i  ) - Groesse: Feld der internen Variablen	     *
 *		estim	  (  o) - Fehlerindikator je Element		     *
 *		vnorm	  (  o) - Integralnorm der Groesse ueber das Gebiet  *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 27-02-97	- written by Peter Ellsiepen		     *
 *		04-09-97	- P.E.: verallgemeinert fuer bel. Groessen   *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshEstimSPR(
PMesh		mesh,
TBool		energy,
TCount		vars,
char	       *varid[],
PVector        *estim,
TValue	       *vnorm)
{
  PVector      *vnode;			/* Knoten-Vektoren mit SPR-Werten    */
  TValue       *sigspr;			/* Groesse an den GP (geglaettet)    */
  TValue       *sigfem;			/* Groesse an den GP (aus V.feld)    */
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
  TValue	factor;			/* Quadratur-Faktor		     */
  PVarDef	vardef;			/* Definition der int. Variablen     */
  TValue	enorm;			/* Norm des Fehlerindikators	     */
  TCount	vars2;			/* Anzahl Variablen fuer Energienorm */

  /*___ Bei Energienorm muss Variablenzahl durch 2 teilbar sein! ____________*/

  AssertFatal((!energy || (vars % 2 == 0)),
	      (TXT("MeshEstimSPR: Even #variables required for energy norm")));

  vars2 = vars/2;

  /*___ Speicher fuer die Knoten-Vektoren und GP-Werte holen ________________*/

  AllocNew(vnode , PVector, vars);
  AllocNew(sigspr, TValue , vars);
  AllocNew(sigfem, TValue , vars);

  /*___ Groessen glaetten mit Superconvergent Patch Recovery (SPR) __________*/

  MeshCalcSPR(mesh, vars, varid, vnode);

  /*___ Vektor mit Fehler-Indikatoren initialisieren ________________________*/

  count = 0;
  MeshElemEACH(mesh, elem)
    count = MAX(count, ElemNumber(elem));
  MeshElemNEXT

  *estim = VectorResize(*estim, count);
  VectorZero(*estim);

  /*___ Norm der FEM-Groesse ueber das Gebiet initialisieren ________________*/

  *vnorm = ZERO;

  /*___ Fehler-Indikatoren ausrechnen _______________________________________*/

  /*
   * Energienorm: (Int_e (eps^*-eps^h):(sig^*-sig^h) dv)^1/2
   * L_2-Norm   : (Int_e ||sig-sig^*||^2 dv)^1/2
   */

  order = 0;				/* normale Integrationsordnung	     */
  MeshElemEACH(mesh, elem)

    /*___ Fehlernorm initialisieren _________________________________________*/

    enorm = ZERO;

    /*___ Integration ueber alle Gauss-Punkte des Elements __________________*/

    count = ElemGaussCount(elem, order);
    for (q=0 ; q<count ; q++)
    {
      /*___ Gauss-Punkt holen und Formfunktionen auswerten __________________*/

      ElemGaussPoint(elem, order, q, local, &weight);
      ShapeTransEval(elem, TRUE, local, global, &det, inv, value, deriv);
      factor = det * weight;

      /*___ Geglaettete Groesse sigma^* ausrechnen __________________________*/

      for (j=0 ; j<vars ; j++)
	sigspr[j] = ZERO;

      i = 0;				/* sigma^* = Sum_i N_i sigma^*_i     */
      ElemNodeEACH(elem, node)
	for (j=0 ; j<vars ; j++)
	  sigspr[j] += value[i] * VectorGetVal(vnode[j], NodeGlobal(node));
	i++;
      ElemNodeNEXT

      /*___ FEM-Groesse sigma^h (aus den Freiheitsgraden berechnet) holen ___*/

      for (j=0 ; j<vars ; j++)
      {
	vardef = PhysVarFromId(elem->phys->type, varid[j]);
	if (vardef == NULL || vardef->index == -1)
	  Error((TXT("MeshEstimSPR: Variable %s in element %d unknown"),
		 varid[j], ElemNumber(elem)));
	else
	  sigfem[j] = ElemGetVarValue(elem, q, vardef);
      }

      /*___ Energienorm (1.Haelfte d.Var. * 2.Haelfte d.Var.) _______________*/

      if (energy)
      {
        for (j=0 ; j<vars2 ; j++)	/* Schleife bis zur Haelfte der Var. */
	{
	  /*___ Integral vom Typ (eps^* - eps^h) : (sig^* - sig^h) __________*/

	  enorm += (sigspr[j      ] - sigfem[j      ]) 
		 * (sigspr[j+vars2] - sigfem[j+vars2]) * factor;

	  /*___ Integral vom Typ eps^h : sig^h ______________________________*/

	 *vnorm += sigfem[j] * sigfem[j+vars2] * factor;
	}
      }

      /*___ Frobenius- bzw. 2-Norm (alle Var.) ______________________________*/

      else
      {
        for (j=0 ; j<vars ; j++)	/* Schleife ueber alle Variablen     */
	{
	  /*___ Integral vom Typ (sig^* - sig^h) : (sig^* - sig^h) __________*/

	  enorm += (sigspr[j] - sigfem[j]) * (sigspr[j] - sigfem[j]) * factor;

	  /*___ Integral vom Typ sig^h : sig^h ______________________________*/

	 *vnorm += sigfem[j] * sigfem[j] * factor;
	}
      }
    }

    /*___ Fehlernorm abspeichern ____________________________________________*/

    enorm = SQRT(enorm);
    VectorSetVal(*estim, ElemNumber(elem), enorm);

  MeshElemNEXT

  /*___ Integralnorm der FEM-Groesse ueber das Gebiet _______________________*/

  *vnorm = SQRT(*vnorm);

  /*___ Speicher freigeben __________________________________________________*/

  for (j=0 ; j<vars ; j++)
    VectorFree(vnode[j]);

  Free(vnode);
  Free(sigspr);
  Free(sigfem);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshEstimZZ	- Standard-Fehler-Indikator nach ZZ mit SPR  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *		estim	  (  o) - Fehlerindikator je Element		     *
 *		enorm	  (  o) - Globale Fehler-Norm			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 04-09-97	- written by Peter Ellsiepen		     *
 *		13-01-99	- P.E.: komplette Ueberarbeitung	     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshEstimZZ(
PMesh		mesh,
PVector        *estim,
TValue	       *enorm)
{
  TCount	vars = 8;
  char	       *varid[] = { VARNAME_EPS11, VARNAME_EPS22,
			    VARNAME_EPS12, VARNAME_EPS12,
			    VARNAME_SIG11, VARNAME_SIG22,
			    VARNAME_SIG12, VARNAME_SIG12 };
  TValue	vnorm;
  TValue	eta_e;
  TValue	xi_e;
  TValue	denom;
  TIndex	index;
  PVarDef	vardef;
  TCount	count;
  TIndex	q;

  /*___ Fehlerindikatoren nach ZZ mit SPR ausrechnen (Spannungen) ___________*/

  MeshEstimSPR(mesh, TRUE, vars, varid, estim, &vnorm);

  if (vnorm == ZERO)
  {
    Warning((TXT("MeshEstimZZ: Stress integral is zero")));
    vnorm = 1.0;
  }

  /*___ Elementfehlerindikatoren berechnen (toleranz-gew. bzw. relativ) _____*/

  if (adapt_.errtol)			/* toleranz-gewichtete Fehlermasse   */
  {
    denom = vnorm * adapt_.rtol + adapt_.atolx[0];
  }
  else					/* relative Element-Fehler	     */
  {
    denom = vnorm;
  }

  *enorm = ZERO;			/* Gesamt-Fehlermass bzw. -Fehler    */

  MeshElemEACH(mesh, elem)

    index = ElemNumber(elem);

    /*___ Absoluten Element-Fehlerindikator eta_e holen _____________________*/

    eta_e = VectorGetVal(*estim, index);

    /*___ Mit dem jeweils gueltigen Nenner gewichten ________________________*/

    xi_e = eta_e / denom;
    VectorSetVal(*estim, index, xi_e);

    /*___ Wert in der internen Variable ESTIM speichern (Visualisierung) ____*/

    vardef = PhysVarFromId(elem->phys->type, VARNAME_ESTIM);
    if (vardef != NULL && vardef->index != -1)
    {
      count = ElemGaussCount(elem, 0);
      for (q=0 ; q<count ; q++)
	ElemSetVar(elem, q, vardef->index, xi_e);
    }

    /*___ Gesamt-Fehlermass bzw -Fehler aufsummieren ________________________*/

    *enorm += SQR(xi_e);

  MeshElemNEXT

  *enorm = SQRT(*enorm);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshEstimComp	- Zusammengesetzter SPR-Fehler-Indikator     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *		maxval	  (i  ) - zusammengestzt oder nur max Fehler?	     *
 *		estim	  (  o) - Fehlerindikator je Element		     *
 *		enorm	  (  o) - Globale Fehler-Norm			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 17-05-98	- written by Peter Ellsiepen		     *
 *		13-01-99	- P.E.: komplette Ueberarbeitung	     *
 *		20-07-00	- M.A.: maxval eingebaut        	     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshEstimComp(
PMesh		mesh,
TBool		maxval,
PVector        *estim,
TValue	       *enorm)
{
  PElem		elem1;
  PPhysDef	phys1;

  TCount	sets;
  TIndex	set;
  TCount	set_vars;
  char	      **set_varid;
  PVector	set_estim[MAX_INDICATORS];
  TValue	set_vnorm[MAX_INDICATORS];
  TValue	set_denom[MAX_INDICATORS];
  TValue	wind_sum;

  TIndex	index;
  TValue	eta_e_set, xi_e_set, xi_e2, xi_e;
  PVarDef	vardef;
  TCount	count;
  TIndex	q;

  TValue	xi_e_set2[MAX_INDICATORS], xi_e_max;   /* fuer maxval = TRUE */
  TIndex	meshcol;

  /*___ Fehlerindikatoren mit SPR ausrechnen ________________________________*/

  elem1 = MeshFirstElem(mesh);			/* Anzahl Fehlerindikatoren  */
  phys1 = elem1->phys;				/* anhand des 1. Elements    */
  sets	= ArraySize(phys1->est);		/* im Netz bestimmen	     */

  Return((sets >  0		), (TXT("Missing error indicator"  )), /**/);
  Return((sets <= MAX_INDICATORS), (TXT("Too many error indicators")), /**/);

  wind_sum = ZERO;
  set	   = 0;
  ArrayEACH(phys1->est, TEstDef, est)		/* Alle Saetze durchgehen    */
    set_estim[set] = NULL;
    set_vnorm[set] = ZERO;

    if (adapt_.windx[set] > MACHEPS || maxval)
      MeshEstimSPR(mesh, FALSE,			/* Indikatoren berechnen     */
		    est->vars, est->varid,
		   &set_estim[set], &set_vnorm[set]);
    else
    {
      set_vnorm[set]	= 1.0;
      adapt_.windx[set] = ZERO;
    }

    if (FABS(set_vnorm[set]) < MACHEPS)		/* Pruefen der Integralnorm  */
    {
      Message((TXT("MeshEstimComp: Integral of indicator %d is zero"), set+1));
      set_vnorm[set] = 1.0;
    }

    wind_sum += adapt_.windx[set];
    set++;
  ArrayNEXT

  /*___ Pruefen der Summe der Fehlerindikatoren _____________________________*/

  if (FABS(wind_sum - 1.0) > 1e-8 && !maxval)
    Warning((TXT("MeshEstimComp: Sum of error indicators != 1"), wind_sum));

  /*___ Elementfehlerindikatoren berechnen (toleranz-gew. bzw. relativ) _____*/

  if (adapt_.errtol)			/* toleranz-gewichtete Fehlermasse   */
  {
    for (set=0 ; set<sets ; set++)
      set_denom[set] = set_vnorm[set] * adapt_.rtol + adapt_.atolx[set];
  }
  else					/* relative Element-Fehler	     */
  {
    for (set=0 ; set<sets ; set++)
      set_denom[set] = set_vnorm[set];
  }

  for (set=0 ; set<sets ; set++)
  {
    if (adapt_.windx[set] > MACHEPS)
      break;
  }  
  
  *estim = VectorResize(*estim, set_estim[set]->n);
  *enorm = ZERO;

  MeshElemEACH(mesh, elem)

    index = ElemNumber(elem);

    /*___ Gewichteten Element-Fehlerindikator xi_e zusammenbauen ____________*/

    xi_e2 = ZERO;
    if (!maxval)
    { 
      for (set=0 ; set<sets ; set++)
      {
	if (adapt_.windx[set] > MACHEPS && set_denom[set] > MACHEPS)
	{
	  eta_e_set = VectorGetVal(set_estim[set], index);
	  xi_e_set  = eta_e_set / set_denom[set];
	  xi_e2	 += adapt_.windx[set] * SQR(xi_e_set);
	}
      }
    }
    else						   /* maxval == TRUE */
    {
      for (set=0 ; set<sets ; set++)
      {
	if (set_denom[set] > MACHEPS && adapt_.windx[set] > MACHEPS)
	{
	  eta_e_set = VectorGetVal(set_estim[set], index);
	  xi_e_set2[set]  = eta_e_set / set_denom[set];
	}
	else
	  xi_e_set2[set]  = 0.0;
      }
      
      xi_e_max = ZERO;
      meshcol  = 0;      
      for (set=0 ; set<sets ; set++)
      {
        if (set == 0)
	  xi_e_max = xi_e_set2[0];  
	else if (xi_e_set2[set] > xi_e_max)
	{
	  xi_e_max = xi_e_set2[set];
	  meshcol  = set;
	}
      }
      xi_e2 = SQR(xi_e_max);
    }
    xi_e = SQRT(xi_e2);

    VectorSetVal(*estim, index, xi_e);

    /*___ Werte in der internen Variable ESTIM speichern (Visualisierung) ___*/

    vardef = PhysVarFromId(elem->phys->type, VARNAME_ESTIM);
    if (vardef != NULL && vardef->index != -1)
    {
      count = ElemGaussCount(elem, 0);
      for (q=0 ; q<count ; q++)
      {
	if (!maxval)
	{
	  ElemSetVar(elem, q, vardef->index, xi_e);
	}
	else
	{
	  ElemSetVar(elem, q, vardef->index, (TValue)meshcol);
	}
      }
    }

    /*___ Gesamt-Fehlermass bzw -Fehler aufsummieren ________________________*/

    *enorm += xi_e2;

  MeshElemNEXT

  *enorm = SQRT(*enorm);

  /*___ Speicher der einzelnen SPR-Indikatoren freigeben ____________________*/

  for (set=0 ; set<sets ; set++)
    VectorFree(set_estim[set]);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshEstim	- Fehlerschaetzung + Dichtefunktion	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz					     *
 *									     *
 * Return     : TBool		- Fehlerkriterium erreicht?		     *
 *									     *
 * Revisions  : 28-02-97	- written by Peter Ellsiepen		     *
 *		13-01-99	- P.E.: komplette Ueberarbeitung	     *
 *									     *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
static	__thread PVector estim = NULL;

/*---------------------------------------------------------------------------*\
 *		Vergleichsfunktion fuer Elementsortierung nach Fehlern	     *
\*---------------------------------------------------------------------------*/
static	int	MeshEstimCompare(
const	void   *p1,
const	void   *p2)
{
  PElem		elem1 = *((PElem *)p1);
  PElem		elem2 = *((PElem *)p2);
  TValue	diff;

  diff = VectorGetVal(estim, ElemNumber(elem1))
       - VectorGetVal(estim, ElemNumber(elem2));

  return (diff < 0.0 ? -1 : (diff > 0.0 ? 1 : 0));
}

/*---------------------------------------------------------------------------*\
 *		Test, ob Vergroeberung moeglich (hierarchisch)		     *
\*---------------------------------------------------------------------------*/
static	TBool	CheckUnsectTrianglePossibleAndCount(
PElem		elem11,
TCount	       *coarse)
{
  PEdge		bedge;			/* Gemeinsame Kante (bisected edge)  */
  TBool		boundary;		/* Liegt die Kante am Rand?	     */
  PElem		elem1, elem2;		/* Elemente auf groeberem Netz	     */
  TIndex	peak1, peak2;		/* Peaks der beiden Elemente	     */
  PElem		elem12, elem21, elem22; /* Nachbarelemente		     */
  TBool		ok1, ok2;		/* Vergroeberung moeglich?	     */

  /*___ Ist dieses Element ueberhaupt verfeinert worden? ____________________*/

  if (elem11->parent == NULL)
    return FALSE;

  /*___ Ist dieses Element schon gezaehlt worden? ___________________________*/

  if (Mark(elem11) & OM_Used)
    return TRUE;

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

  boundary = (bedge->elem[1] == NULL);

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

  if (ok1 && ok2)			/* Vergroeberung moeglich?	     */
  {
    Mark(elem11) |= OM_Used;		/* Elemente als gezaehlt setzen ...  */
    Mark(elem12) |= OM_Used;
    (*coarse) += 2;			/* ... und mitzaehlen!		     */

    if (elem2 != NULL)			/* Desgleichen mit Element 21/22     */
    {
      Mark(elem21) |= OM_Used;
      Mark(elem22) |= OM_Used;
      (*coarse) += 2;
    }
  }

  return ok1 && ok2;
}

/*---------------------------------------------------------------------------*/
TBool		MeshEstim(
PMesh		mesh)
{
  static  __thread TBool last_ff = FALSE;
  TBool		done;
  TValue	order;
  PElem		elem;
  TIndex	index;
  TValue	enorm;
  TValue	xi, xi_e;
  TValue	tol;
  TCount	refine;
  TValue	sizef, hgrowth, hshrink;
  TValue	log2s;
  PVarDef	vardef;
  TCount	count;
  TIndex	i;

  done	= FALSE;
  estim = NULL;

  /*___ Pruefe, ob Ortsadaptivitaet eingeschaltet ist _______________________*/

  if (adapt_.emeth == EM_None || adapt_.rmeth == RM_None || adapt_.rtol == 0.0)
  {
    MeshElemEACH(mesh, elem)
      Mark(elem) &= ~(OM_Refine | OM_Derefine);
    MeshElemNEXT

    return TRUE;
  }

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
      Error((TXT("MeshEstim: unsupported shape type %s"),
	     ShapeTrans(elem->shape)->name));
      return FALSE;
  }

  if (adapt_.order > MACHEPS)		/* benutzer-definierte Konv.ord.?    */
    order = adapt_.order;

  /*___ Berechne Fehlerindikatoren __________________________________________*/

  switch (adapt_.emeth)
  {
    case EM_ZZ:   /*___ ZZ92-Fehlerindikator ||sig^* - sig^h||_2 ____________*/
      MeshEstimZZ(mesh, &estim, &enorm);
    break;

    case EM_SPR:  /*___ PE-Fehlerindikator (zusammengesetzt, allg. SPR) _____*/
      MeshEstimComp(mesh, FALSE, &estim, &enorm);
    break;

    case EM_OMX:  /*___ PE-Fehlerind. (nur der max. Fehler zaehlt, allg. SPR)*/
      MeshEstimComp(mesh, TRUE, &estim, &enorm);
    break;

    default:
      Error(("MeshEstim: invalid error indicator %d", adapt_.emeth));
      return FALSE;
  }

  AssertFatal((estim != NULL && estim->n > 0), 
  	      (TXT("Internal error in MeshEstim")));

  /*___ Berechne die Elementflaechen und die Gesamtflaeche (Ref.konf.) ______*/

  adapt_.evol = VectorResize(adapt_.evol, estim->n);
  VectorZero(adapt_.evol);
  MeshElemEACH(mesh, elem)
    index = ElemNumber(elem);
    VectorSetVal(adapt_.evol, index, ElemVolume(elem, TRUE));
  MeshElemNEXT
  adapt_.gvol = VectorNorm1(adapt_.evol);	/* Summe der Elementflaechen */
  Message((TXT("MeshEstim: area of computational domain: %f"), adapt_.gvol));

  /*___ Berechne den korrigierten Fehlerindikator ___________________________*/

  /*
   * Die Fehler von zu kleinen Elementen (<=emin*gvol) werden ignoriert!
   * (d.h. xi^2 = sum_e xi_e^2, wobei nicht ueber alle e summiert wird)
   */

  xi = ZERO;
  MeshElemEACH(mesh, elem)
    index = ElemNumber(elem);
    if (VectorGetVal(adapt_.evol, index) > adapt_.emin * adapt_.gvol)
    {
      xi_e = VectorGetVal(estim, index);
      xi  += SQR(xi_e);
    }
  MeshElemNEXT
  xi = SQRT(xi);

  /*___ Pruefe je nach Strategie auf Konvergenz _____________________________*/

  switch (adapt_.rmeth)
  {
    case RM_ZZ:
    case RM_OB:
    case RM_GLP:
    case RM_FF:
      if (adapt_.errtol)
      {
	tol = 1.0;
	Message1((TXT("MeshEstim: tolerance-weighted error: %10.3e"), enorm));
	Message1((TXT("MeshEstim: excluding small elements: %10.3e"), xi));
	Message1((TXT("MeshEstim: global tolerance        : %10.3e"), tol));
      }
      else
      {
	tol = adapt_.rtol;
	Message1((TXT("MeshEstim: global relative error   : %10.3e"), enorm));
	Message1((TXT("MeshEstim: excluding small elements: %10.3e"), xi));
	Message1((TXT("MeshEstim: global tolerance        : %10.3e"), tol));
      }

      if (xi <= tol)
      {
	Message((TXT("MeshEstim: err<tol ==> mesh ok")));
	done = TRUE;
      }
      else
      {
	Message((TXT("MeshEstim: err>tol ==> mesh NOT ok, refinement")));
      }
    break;

    default:
      Error((TXT("MeshEstim: invalid refinement strategy %d"), adapt_.rmeth));
      VectorFree(estim);
      return FALSE;
  }

  /*___ Berechne die verschiedenen Dichtefunktionen _________________________*/

  adapt_.sizef = VectorResize(adapt_.sizef, estim->n);
  VectorSet(adapt_.sizef, 1.0);		/* Groessenvektor mit 1 vorbelegen   */

  switch (adapt_.rmeth)
  {
    case RM_ZZ:			/*___ Dichtefunktion nach Zienkiewicz & Zhu _*/
    {
      TValue	elems = (TValue)MeshElems(mesh);
      MeshElemEACH(mesh, elem)
	index = ElemNumber(elem);
	xi_e  = VectorGetVal(estim, index);
	if (xi_e > ZERO)
	{
	  sizef = POW((xi_e/tol*SQRT(elems)), -1.0/order);
	  VectorSetVal(adapt_.sizef, index, sizef);
	}
      MeshElemNEXT
    }
    break;

    case RM_OB:			/*___ Dichtefunktion nach Onate & Bugeda ____*/
    {
      TValue	om, om_e;
      om = adapt_.gvol;
      MeshElemEACH(mesh, elem)
	index = ElemNumber(elem);
	xi_e  = VectorGetVal(estim, index);
	om_e  = VectorGetVal(adapt_.evol, index);
	if (xi_e > ZERO)
	{
	  sizef = POW(xi_e/tol * SQRT(om/om_e), -1.0/order);
	  VectorSetVal(adapt_.sizef, index, sizef);
	}
      MeshElemNEXT
    }
    break;

    case RM_FF:
    case RM_GLP:		/*___ Dichtefunktion nach Li & Bettess_______*/
    {				/*___ bzw. Gallimard/Ladeveze/Pelle _________*/
      TValue	term;

      term = ZERO;		/* Berechne Vorfaktor			     */
      MeshElemEACH(mesh, elem)
	index = ElemNumber(elem);
	xi_e  = VectorGetVal(estim, index);
	term += POW(xi_e, 2.0/(order+1.0));
      MeshElemNEXT
      term = POW(term, 1.0/(2.0*order));

      if (term > 0.0)
      {
	term = POW(tol, 1.0/order) / term;

	MeshElemEACH(mesh, elem)
	  index = ElemNumber(elem);
	  xi_e	= VectorGetVal(estim, index);
	  if (xi_e > 0.0)
	  {
	    sizef = term * POW(xi_e, -1.0/(order+1.0));
	    VectorSetVal(adapt_.sizef, index, sizef);
	  }
	MeshElemNEXT
      }
      else
      {
	Warning((TXT("MeshEstim: GLP: all error indicators zero!")));
	done = TRUE;
      }
    }
    break;

    default:
    break;
  }

  /*___ OM_Refine/Derefine-Flags setzen, Dichtefunkton in Vektor sizef ______*/

  refine = 0;

  MeshElemEACH(mesh, elem)

    /*___ Bestimme den Groessenfaktor sizef (Flaechenfaktor) ________________*/

    index = ElemNumber(elem);
    sizef = VectorGetVal(adapt_.sizef, index);

    /*	  Aufgrund der Dichtefunktion ist sizef bis jetzt ein Faktor	     */
    /*	  fuer die charakteristische Elementlaenge h.			     */
    /*	  Umrechnung in Flaechenfaktor durch quadrieren!!		     */

    sizef *= sizef;

    /*	  Minimalflaeche = Gesamtflaeche * emin				     */

    if (VectorGetVal(adapt_.evol, index) <= adapt_.emin*adapt_.gvol)
      sizef = MAX(1.0, sizef);

    /*	  Groessenveraenderung nach unten begrenzen			     */

    sizef = MAX(adapt_.eshrink, sizef);

    /*	  Groessenfaktor fuer weitere Verwendung in RemeshAdapt ablegen      */

    VectorSetVal(adapt_.sizef, index, sizef);

    /*___ Flags OM_Refine bzw. OM_Derefine setzen (hierarch. Netzanp.) ______*/

    if (!done && sizef < 1.0)
    {
      Mark(elem) |= OM_Refine;
      refine++;
    }

    if (sizef * adapt_.coath > 1.0)
      Mark(elem) |= OM_Derefine;

    /*___ Anzahl Verfeinerungen je Element setzen (hierarch. Netzanp.) ______*/

    /*
     * Jede Verfeinerung halbiert die Groesse.
     * Damit kann die Anzahl der Halbierungen aus dem Groessenfaktor
     * mit dem 2-er Logarithmus berechnet werden.
     */

    if (Mark(elem) & OM_Refine)
    {
      log2s = LOG(1.0/sizef) / LOG(2.0);
      ElemRefs(elem) = (int) (log2s + 0.5);

#ifdef	EBUG
      if (ElemRefs(elem) > 1)
	Debug3((TXT("MeshEstim: element %4d is refined %d times"),
		 ElemNumber(elem), ElemRefs(elem)));
#endif
    }
    else
      ElemRefs(elem) = 0;

  MeshElemNEXT

  /*___ "Fixed fraction"-Strategie? _________________________________________*/

  /*
   * Andeutungsweise steht dies z.B. in Verfuerth (1996), Suttmeier (1996);
   * die folgende Strategie ist aber stark ueberarbeitet, damit es auch
   * wirklich stabil laeuft!
   */

  if (adapt_.rmeth == RM_FF)
  {
    TCount	elems_old;
    TValue	elems_est;
    TValue	estim_avg;
    TValue	estim_max;
    TValue	estim_equ;
    PElemArray	elemArray;
    PElem	elem;
    TCount	elems_coarse, really_coarse;
    TCount	elems_refine;
    TIndex	e, minidx, maxidx;

    /*___ Elementzahl im neuen Netz schaetzen _______________________________*/

    /*
     * Dabei wird "nebenbei" der durchschnittliche und der maximale
     * Fehlerindikator berechnet; dies wird unten beim Akzeptanz-Kriterium
     * benoetigt.
     */

    elems_old = MeshElems(mesh);
    elems_est = elems_old;
    estim_avg = 0.0;
    estim_max = 0.0;
    MeshElemEACH(mesh, elem)
      index = ElemNumber(elem);
      sizef = VectorGetVal(adapt_.sizef, index);
      xi_e  = VectorGetVal(estim, index);

      if (Mark(elem) & OM_Refine)
	elems_est += (1.0 / MIN(0.5, sizef)) - 1.0;
      else if (Mark(elem) & OM_Derefine)
	elems_est -= 0.5 * 0.25;

      estim_avg += xi_e;
      if (estim_max < xi_e)
	estim_max = xi_e;
    MeshElemNEXT
    estim_avg /= (double)elems_old;

    Message((TXT("MeshEstim: est. #elems in new mesh : %d"),
	      (int)(elems_est+0.5)));

    /*___ Zu gross? Dann Fehler gleichverteilen mit "fixed fraction" ________*/

    if ((last_ff && (elems_est <= adapt_.ffmaxel*0.70))
     || (	    (elems_est >= adapt_.ffmaxel*0.90)))
    {
      Message((TXT("MeshEstim: Fixed Fraction Strategy!!")));

      /*___ Pruefen, ob alle Elemente in gleicher Groessenordnung sind ______*/

      estim_equ = estim_max / estim_avg;

      Message1((TXT("MeshEstim: FF: error equil. max/avg: %10.3e"),estim_equ));

      done = estim_equ <= adapt_.ffequal;

      /*___ Ok? Dann alle Markierungen loeschen, sonst Netz anpassen! _______*/

      if (done)
      {
	VectorSet(adapt_.sizef, 1.0);

	MeshElemEACH(mesh, elem)
	  Mark(elem) &= ~(OM_Refine | OM_Derefine);
	  ElemRefs(elem) = 0;
	MeshElemNEXT
      }
      else
      {
	/*___ Feld mit Element-Zeigern anlegen ______________________________*/

	ArrayNew(elemArray, PElem, elems_old);
	MeshElemEACH(mesh, elem)
	  ArrayAdd(elemArray, elem);
	MeshElemNEXT

	/*___ Elemente nach Groesse des Fehlers sortieren ___________________*/

	ArraySort(elemArray, PElem, MeshEstimCompare);

	/*___ Dichtefunktion initialisieren _________________________________*/

	VectorSet(adapt_.sizef, 1.0);

	MeshElemEACH(mesh, elem)
	  Mark(elem) &= ~(OM_Refine | OM_Derefine | OM_Used);
	  ElemRefs(elem) = 0;
	MeshElemNEXT

	/*___ Elemente mit kleinen Fehlern vergroebern ______________________*/

	/*    Benutzervorgabe						     */

	elems_coarse = (TCount)(adapt_.ffcoarse * elems_old + 0.5);

	/*    Mind. soviel vergroebern, dass auch Verfeinerung moeglich      */

	elems_coarse = MAX(elems_coarse,
			   (int)(elems_old - adapt_.ffmaxel*0.90));

	if (adapt_.remesh)		/* Remeshing: Dichtefunktion auf 2.0 */
	{
	  minidx = 0;
	  maxidx = minidx + elems_coarse;
	  maxidx = MIN(maxidx, elems_old);
	  for (e=minidx ; e<maxidx ; e++)
	  {
	    elem  = ArrayAt(elemArray, e);
	    index = ElemNumber(elem);
	    VectorSetVal(adapt_.sizef, index, 2.0);
	    Mark(elem) |= OM_Derefine;
	  }
	}
	else				/* Hierarchisch: Vergroeberung best. */
	{
	  really_coarse = 0;
	  e = 0;
	  while ((really_coarse < elems_coarse) && (e < elems_old))
	  {
	    elem = ArrayAt(elemArray, e);
	    if (elem->parent != NULL)
	    {
	      index = ElemNumber(elem);
	      VectorSetVal(adapt_.sizef, index, 2.0);
	      Mark(elem) |= OM_Derefine;
	      CheckUnsectTrianglePossibleAndCount(elem, &really_coarse);
	    }
	    e++;
	  }
	  elems_coarse = really_coarse;
	}

	/*___ Elemente mit grossen Fehlern verfeinern _______________________*/

	/*
	 * Da zuerst verfeinert und dann vergroebert wird (BisectAdapt),
	 * wird hier als "Sicherheitsbeiwert" angenommen, dass nur 80%
	 * der moeglichen Elemente tatsaechlich vergroebert werden.
	 * Weiter unten wird weiter angenommen, dass ein verfeinertes
	 * Element durch den noetigen Netzabschluss etwa 10% mehr Elemente
	 * erzeugt.
	 *
	 * Dies sind "Frimelfaktoren"; die eingesetzten Werte laufen stabil.
	 *
	 * ACHTUNG: Bei Remeshing sind die Werte nicht ueberprueft !!!
	 */

	elems_refine = 0;
	elems_est = elems_old - (elems_coarse/2) * 0.80;
	e = elems_old - 1;
	while ((elems_est < adapt_.ffmaxel) && (e > 0))
	{
	  elem	= ArrayAt(elemArray, e);
	  index = ElemNumber(elem);

	  /*___ Nur genuegend grosse Elemente verfeinern (emin) _____________*/

	  if (VectorGetVal(adapt_.evol, index) > adapt_.emin*adapt_.gvol)
	  {
	    /*___ Dichtefunktion setzen: 1/2 ________________________________*/

	    sizef = 0.5;
	    VectorSetVal(adapt_.sizef, index, sizef);

	    /*___ Element schon zur Vergroeberung markiert? Anzahl updaten! _*/

	    if (Mark(elem) & OM_Derefine)
	    {
	      elems_est += 2.0;
	      Mark(elem) &= ~OM_Derefine;
	    }

	    /*___ Element zur Verfeinerung markieren ________________________*/

	    Mark(elem) |= OM_Refine;
	    ElemRefs(elem) = 1;
	    elems_refine++;
	    elems_est += 1.10;
	  }

	  e--;
	}

	Message((TXT("MeshEstim: %6d elements estim. for refinement"),
		 (int)(elems_est - elems_old + elems_coarse/2 + 0.5)));
	Message((TXT("MeshEstim: %6d elements estim. for coarsening"),
		 elems_coarse));

	refine = elems_refine;

	/*___ Feld mit Element-Zeigern freigeben ____________________________*/

	ArrayFree(elemArray);
      }

      /*___ Merken, dass dies eine FF-Adaption war __________________________*/

      last_ff = TRUE;
    }
    else
      last_ff = FALSE;
  }

  /*___ Werte in der internen Variable SIZEF speichern (Visualisierung) _____*/

  MeshElemEACH(mesh, elem)
    index = ElemNumber(elem);
    sizef = VectorGetVal(adapt_.sizef, index);
    vardef = PhysVarFromId(elem->phys->type, VARNAME_SIZEF);
    if (vardef != NULL && vardef->index != -1)
    {
      count = ElemGaussCount(elem, 0);
      for (i=0 ; i<count ; i++)
	ElemSetVar(elem, i, vardef->index, sizef);
    }
  MeshElemNEXT

  /*___ Abschlussarbeiten ___________________________________________________*/

  VectorFree(estim);

  return done || (refine == 0);
}

#endif	/* DIM==2 */		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

/*______________________________ End of File ________________________________*/
