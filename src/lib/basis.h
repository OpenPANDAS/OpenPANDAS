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
 *	Module:		Basis
 *	Description:	This is the header file for basis.c.
 *
 *	File name:	$RCSfile: basis.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/basis.h,v $
 *	Author:		Peter Ellsiepen (Peter Fritzen)
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.2 $ ($State: Exp $)
 *	Date:		$Date: 2003/01/16 15:16:01 $
 *
 *---------------------------------------------------------------------------*
 * $Log: basis.h,v $
 * Revision 4.2  2003/01/16 15:16:01  ammann
 * Bibliothek "stdio" mit included, da in BasisLoad und BasisSave benoetigt
 *
 * Revision 4.1  2000/11/03 15:47:03  ammann
 * - Neue Formfunktion (plat3b: Dreieck mit Bubble-Funktion) eingefuehrt
 * - Modifikation bei q1e4 (Auswertung Jacobidet. in Elementmittelpunkt)
 *
 * Revision 4.0  1999/12/22 11:37:03  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.9  1999/12/02 17:51:02  ellsiepe
 * Unterstuetzung fuer Enhanced Basisfunktionen (mehr Funktionen als Knoten)
 *
 * Revision 3.8  1999/02/19 16:57:45  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.7  1998/12/01 19:27:27  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.6  1998/11/06 16:47:24  ellsiepe
 * Neue infinite Elemente fuer Rotationssymmetrie (MapAx? und InfAx?)
 *
 * Revision 3.5  1998/09/14 12:36:08  ellsiepe
 * Einige Bugfixes fuer 3-d (allokieren von Flaechen in Elementen!)
 *
 * Revision 3.4  1998/04/16 12:59:04  ellsiepe
 * Erweiterung aller Datenstrukturen: Neben TETRA- auch BRICK-Elemente moeglich
 *
 * Revision 3.3  1998/02/25 10:57:24  ellsiepe
 * Infinite Elemente; ShapeQuadrature geaendert; neu: TBasisDef.quad/quadb
 *
 * Revision 3.2  1998/02/23 15:51:05  eipper
 * Randdefinitionen fuer 3d, Oberflaechenliste fuer Tetraederelemente
 * Bug in BasisTetra10 verbessert
 * BoundTransEval auch in 3d
 *
 * Revision 3.1  1997/10/06 16:16:00  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.2  1997/09/24 08:03:09  ellsiepe
 * Unnoetige Zeiger-Typen PGaussPoint/PGaussArray geloescht
 *
 * Revision 3.0.2.1  1997/09/03 14:59:34  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 *
 * Revision 3.0  1997/08/27 16:50:58  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/06/17  17:25:04  ellsiepe
 * Zeiger auf Basis/ShapeType deklariert
 *
 * Revision 2.1  1997/05/14  16:11:18  ellsiepe
 * Funktionen BoundEval/BoundTransEval, ShapeEval/ShapeTransEval
 * geben "ok" statt "nodes" zurueck (abfangen von "det=0"-Fehler)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.14  1997/01/30  09:42:30	ellsiepe
 * Rotationssymmetrische Elemente in 2D (Flag "axial" in TBasisDef)
 *
 * Revision 1.13  1997/01/20  10:12:12	ellsiepe
 * Skalierung (dimensionslose GLn) je Freiheitsgrad
 *
 * Revision 1.12  1996/11/15  20:42:18	ellsiepe
 * Quadratur-Formeln speichern auch die Quadraturordnung
 *
 * Revision 1.11  1996/11/06  18:28:21	ellsiepe
 * Neuer Typ TQuadrature (Quadraturformel) separat von Ansaetzen
 * Auswertung von Basisfunktionen an Element-Raendern
 *
 * Revision 1.10  1996/07/30  16:01:17	ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.9  1996/06/28  18:46:22  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.8  1996/05/16  12:45:51  ellsiepe
 * Neue Funktion ShapeDofFromId zum Ermitteln der Freiheitsgrad-Nummer
 *
 * Revision 1.7  1996/04/26  13:49:14  ellsiepe
 * Neue Macros TrialNodes/TestNodes: Anzahl benutzte Knoten des D.O.F.'s
 *
 * Revision 1.6  1996/04/16  15:31:05  ellsiepe
 * - Auswertung der Geometrie-Transformation wahlweise auf der
 *   Referenz- oder der aktuellen Konfiguration (ShapeTransEval)
 * - Neue Funktion ShapeEval zur Auswertung aller Basisfunktionen
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/05  16:21:35  ellsiepe
 * Trennung von Geometrie-Transformation und Ansatz- bzw. Test-Funktion
 * fuer echte sub-/iso-/superparametrische Ansaetze
 *
 * Revision 1.3  1996/02/15  21:32:03  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
 * Revision 1.2  1995/10/28  18:47:51  ellsiepe
 * erste funktionierende Version
 *
 * Revision 1.1  1995/06/14  16:34:00  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef BASIS_H						/* include only once */
#define BASIS_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct _BasisDef	*PBasisDef;
typedef struct _EdgeDef		*PEdgeDef;
#if	(DIM==3)
typedef struct _SurfDef		*PSurfDef;
#endif

typedef struct _DofDef		*PDofDef;
typedef struct _ShapeDef	*PShapeDef;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "util.h"		/* fuer M++ wird hier panutil.h gebraucht */
#include <stdio.h>

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef struct _Elem	*PElem_;	/* Redefinition von PElem	     */
typedef struct _Node	*PNode_;	/* Redefinition von PNode	     */

typedef TValue	TTrans[DIM][DIM];	/* Transformations-Matrix	     */

/*---------------------------------------------------------------------------*\
 *------------- Quadraturformeln (Gauss-Quadratur) --------------------------*
\*---------------------------------------------------------------------------*/

/*------------- Typen von Quadraturen ---------------------------------------*/

typedef enum
{
  QT_None,
  QT_1D,				/* 1D-Quadratur			     */
  QT_2D3,				/* 2D-Quadratur im Dreieck	     */
  QT_2D4,				/* 2D-Quadratur im Viereck	     */
  QT_3D4,				/* 3D-Quadratur im Tetraeder	     */
  QT_3D8,				/* 3D-Quadratur im Quader	     */
  QT_3D8ug,				/* 3D-Quadratur im Quader (fuer ug)  */
  QT_Max

} TQuadType;

/*------------- Quadratur-Knoten --------------------------------------------*/

typedef struct _QuadPoint
{
  TValue	local[3];		/* Position des Knotens		     */
  TValue	weight;			/* Gewicht  des Knotens		     */

} TQuadPoint, *PQuadPoint;

/*------------- Quadratur-Formel --------------------------------------------*/

typedef struct _Quadrature
{
  TIndex	order;			/* Quadratur-Ordnung		     */
  TCount	count;			/* Zahl der Knoten/Gewichte	     */
  PQuadPoint	point;			/* Feld der Knoten/Gewichte	     */

} TQuadrature, *PQuadrature;

/*---------------------------------------------------------------------------*\
 *------------- Basis-Funktionen --------------------------------------------*
\*---------------------------------------------------------------------------*/

/*------------- Typen von Basis-Funktionen ----------------------------------*/

typedef enum
{
  BT_None,
#if	(DIM==2)
  BT_Line2,				/* 1D-Linie   mit  2 Knoten (linear) */
  BT_Line3,				/* 1D-Linie   mit  3 Knoten (quadr.) */
  BT_Plate3,				/* 2D-Dreieck mit  3 Knoten (linear) */
  BT_Plat3b,				/*   "      4 Knoten (linear+bubble) */
  BT_Plate6,				/* 2D-Dreieck mit  6 Knoten (quadr.) */
  BT_Plate4,				/* 2D-Viereck mit  4 Knoten (linear) */
  BT_Plate8,				/* 2D-Viereck mit  8 Knoten (quadr.) */
  BT_Plate9,				/* 2D-Viereck mit  9 Knoten (quadr.) */
  BT_ALine2,				/* 1D-Linie   mit  2 Knoten (linear) */
  BT_ALine3,				/* 1D-Linie   mit  3 Knoten (quadr.) */
  BT_Axial3,				/* 2D-Dreieck mit  3 Knoten (linear) */
  BT_Axial6,				/* 2D-Dreieck mit  6 Knoten (quadr.) */
  BT_Axial4,				/* 2D-Viereck mit  4 Knoten (linear) */
  BT_Axial8,				/* 2D-Viereck mit  8 Knoten (quadr.) */
  BT_Axial9,				/* 2D-Viereck mit  9 Knoten (quadr.) */
  BT_MapPl3,				/* 2D-Mapping mit  3 Knoten (quadr.) */
  BT_InfPl1,				/* 2D-Inf.El. mit  1 Knoten (linear) */
  BT_InfPl3,				/* 2D-Inf.El. mit  3 Knoten (quadr.) */
  BT_MapPl4,				/* 2D-Mapping mit  4 Knoten (lin/qu) */
  BT_InfPl2,				/* 2D-Inf.El. mit  2 Knoten (linear) */
  BT_InfPl4,				/* 2D-Inf.El. mit  4 Knoten (lin/qu) */
  BT_MapPl5,				/* 2D-Mapping mit  5 Knoten (quadr.) */
  BT_InfPl5,				/* 2D-Inf.El. mit  5 Knoten (quadr.) */
  BT_MapAx3,				/* 2D-Mapping mit  3 Knoten (quadr.) */
  BT_InfAx1,				/* 2D-Inf.El. mit  1 Knoten (linear) */
  BT_InfAx3,				/* 2D-Inf.El. mit  3 Knoten (quadr.) */
  BT_MapAx4,				/* 2D-Mapping mit  4 Knoten (lin/qu) */
  BT_InfAx2,				/* 2D-Inf.El. mit  2 Knoten (linear) */
  BT_InfAx4,				/* 2D-Inf.El. mit  4 Knoten (lin/qu) */
  BT_MapAx5,				/* 2D-Mapping mit  5 Knoten (quadr.) */
  BT_InfAx5,				/* 2D-Inf.El. mit  5 Knoten (quadr.) */

  BT_Q1E4,				/* 2D-Enh.St. mit  4 Kn., 4 Enh.Mod. */
#endif
#if	(DIM==3)
  BT_Plate3,				/* 2D-Dreieck mit  3 Knoten (linear) */
  BT_Plate6,				/* 2D-Dreieck mit  6 Knoten (quadr.) */
  BT_Tetra4,				/* 3D-Tetra   mit  4 Knoten (linear) */
  BT_Tet4b,				/* 3D-Tetra   mit  5 Knoten (bubble) */
  BT_Tetra10,				/* 3D-Tetra   mit 10 Knoten (quadr.) */
  BT_Brick8,				/* 3D-Brick   mit  8 Knoten (linear) */
  BT_Brick20,				/* 3D-Brick   mit 20 Knoten (quadr.) */
  BT_Brick27,				/* 3D-Brick   mit 27 Knoten (quadr.) */

  BT_UGtet4,				/* 3D-Tetra   mit  4 Knoten (linear) */
  BT_UGtet10,				/* 3D-Tetra   mit 10 Knoten (quadr.) */
  BT_UGbri8,				/* 3D-Brick   mit  8 Knoten (linear) */
  BT_UGbri20,				/* 3D-Brick   mit 20 Knoten (quadr.) */
					/* bei UG-Elementen: andere 
					   Numerierung (fuer Schnittstelle)  */

  BT_MapBr12,				/* 3D-Brick   mit 12 Knoten (quadr., Infinite) geom. mapping */
  BT_InfBr12,				/* 3D-Brick   mit 12 Knoten (quadr., Infinite) shape function */

  BT_MapBr8,				/* 3D-Brick   mit 8 Knoten (lin., Infinite) geom. mapping */
  BT_InfBr8,				/* 3D-Brick   mit 8 Knoten (lin., Infinite) shape function */
#endif
  BT_Max

} TBasisType, *PBasisType;

/*------------- Auswertung einer Basis-Funktion -----------------------------*/

typedef TCount	(*FBasisEval)  (TCoord	local,		/* lokale  Position i*/
				TTrans	inv,		/* Inverse Transf.  i*/
				TValue	value[],	/* Funktionwerte    o*/
				TCoord	shape[],	/* lokale  Abl.     o*/
				TCoord	deriv[]);	/* globale Abl.     o*/

/*------------- Kante zwischen zwei (lokalen) Knoten ------------------------*/

typedef struct _EdgeLocal
{
  TIndex	node[2];		/* Indizes der Endknoten	     */
  TIndex	midnode;		/* Index   des Mittelknotens	     */

} TEdgeLocal;

typedef struct _EdgeDef
{
  TBool		midnode;		/* Gibt es  Mittelknoten?	     */
  TCount	edges;			/* Zahl der Kanten		     */
  TEdgeLocal   *edge;			/* Feld der Kanten		     */

} TEdgeDef;

/*------------- Oberflaeche mit n (lokalen) Knoten --------------------------*/

#if	(DIM==3)

typedef struct _SurfLocal
{
  TCount	nodes;			/* Anzahl der Knoten		     */
  TIndex       *node;			/* Feld   der Knoten (PLATEx)	     */
  TIndex       *poly;			/* Feld   der Knoten (Polygon)	     */

} TSurfLocal;

typedef struct _SurfDef
{
  TBool		midnode;		/* Gibt es  Mittelknoten?	     */
  TCount	surfs;			/* Zahl der Oberflaechen	     */
  TSurfLocal   *surf;			/* Feld der Kanten		     */

} TSurfDef;

#endif	/* DIM==3 */

/*------------- Definition einer Basis-Funktion -----------------------------*/

typedef struct _BasisDef
{
  char		name[MAX_IDENTIFIER];	/* Name der Basisfunktion	     */
  TBasisType	type;			/* Typ	der Basisfunktion	     */
  TQuadType	quad;			/* Typ	der Quadratur		     */
  TQuadType	quadb;			/* Typ	der Quadratur	  am Rand    */
  TCount	nodes;			/* Zahl der Knoten		     */
  TCount	nodesb;			/* Zahl der Knoten	  am Rand    */
  TCount	emodes;			/* Zahl der Enhanced Modes           */
  TCount	ecomps;			/* Zahl der Enhanced Komponenten     */
  FBasisEval	eval;			/* Auswert. Basisfunktion im Innern  */
  FBasisEval	evalb;			/* Auswert. Basisfunktion am Rand    */

  PEdgeDef	edge;			/* Feld der geom. Kanten	     */

#if	(DIM==3)
  PSurfDef	surf;			/* Feld der geom. Flaechen	     */
#endif

#if	(DIM==2)
  TBool		axial;			/* Rotationssymmetrie? (Koord. r,z)  */
#endif	/* DIM==2 */

} TBasisDef;

ArrayTypedef(_BasisDefArray, PBasisDef, PBasisDefs);

/*---------------------------------------------------------------------------*\
 *------------- Form-Funktionen (zusammengesetzt) ---------------------------*
\*---------------------------------------------------------------------------*/

/*------------- Typen von Shape-Funktionen ----------------------------------*/

typedef enum
{
  ST_None,
  ST_Shape1,				/* benutzerdefinierbar		     */
  ST_Shape2,				/* benutzerdefinierbar		     */
  ST_Shape3,				/* benutzerdefinierbar		     */
  ST_Shape4,				/* benutzerdefinierbar		     */
  ST_Shape5,				/* benutzerdefinierbar		     */
  ST_Shape6,				/* benutzerdefinierbar		     */
  ST_Shape7,				/* benutzerdefinierbar		     */
  ST_Shape8,				/* benutzerdefinierbar		     */
  ST_Shape9,				/* benutzerdefinierbar		     */
  ST_Shape10,				/* benutzerdefinierbar		     */
  ST_Max

} TShapeType, *PShapeType;

/*------------- Definition des Ansatzes fuer einen Freiheitsgrad ------------*/

typedef struct	_DofDef
{
  char		name[MAX_NICKNAME];	/* Name   des Freiheitsgrades	     */
  TIndex	trial;			/* Nummer der Ansatzfunktion	     */
  TIndex	test;			/* Nummer der Testfunktion	     */
  TValue	scale;			/* Skalierung (dimensionslose GLn)   */

} TDofDef;

ArrayTypedef(_DofDefArray, TDofDef, TDofDefArray);

/*------------- Definition des Ansatzes fuer ein Element --------------------*/

typedef struct	_ShapeDef
{
  char		name[MAX_IDENTIFIER];	/* Name der Approximation	     */
  TShapeType	type;			/* Typ	der Approximation	     */
  TCount	nodes;			/* Zahl der Elementknoten	     */
  TCount	funcs;			/* Zahl der Elementfunktionen        */
  					/* MAX_b {nodes+emodes*ecomps}       */
					/*     b=1..basis                    */

  PQuadrature	gauss[MAX_ORDERS];	/* Feld der Quadraturformeln	     */
  PQuadrature	bound;			/* Rand  -  Quadraturformel	     */

  TDofDefArray	dof;			/* Feld der Freiheitsgrade	     */
  PBasisDefs	basis;			/* Feld der Basis-Funktionen	     */

} TShapeDef;

/*
 * Im Feld "dof" stehen die Namen aller Freiheitsgrade sowie jeweils ein
 * Index in das Feld "basis" fuer die zugehoerige Trial- und Testfunktion.
 *
 * Im Feld "basis" stehen alle verwendeten Basis-Funktionen dieses
 * Elementes, d.h. sowohl die Trial- als auch die Test-Funktionen der
 * Freiheitsgrade (s.o.) als auch die Geometrie-Transformation (s.u.).
 *
 * Die Basisfunktion mit Index 0 hat eine Sonderrolle: dies ist IMMER die
 * Geometrie-Transformation des Elementes. Natuerlich koennen einige
 * Freiheitsgrade diese auch gleichzeitig als Basisfunktion benutzen.
 *
 */

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define BasisType(    basis)		(basis)->type
#define BasisNodes(   basis)		(basis)->nodes
#define BasisEmodes(  basis)		(basis)->emodes
#define BasisEcomps(  basis)		(basis)->ecomps
#define BasisEdges(   basis)		(basis)->edge->edges
#define BasisEdge(    basis, e)		(basis)->edge->edge[e]

#if	(DIM==3)
#define BasisSurfs(   basis)		(basis)->surf->surfs
#define BasisSurf(    basis, e)		(basis)->surf->surf[e]
#endif

#define ShapeType(    shape)		(shape)->type
#define ShapeNodes(   shape)		(shape)->nodes
#define ShapeFuncs(   shape)		(shape)->funcs
#define ShapeGauss(   shape, ordidx)	(shape)->gauss[ordidx]
#define ShapeBound(   shape)		(shape)->bound
#define ShapeDofs(    shape)		ArraySize((shape)->dof)
#define ShapeDof(     shape, d)		ArrayAt((shape)->dof, d)
#define ShapeDofName( shape, d)		ShapeDof(shape, d).name
#define ShapeDofTrial(shape, d)		ShapeDof(shape, d).trial
#define ShapeDofTest( shape, d)		ShapeDof(shape, d).test

#define ShapeBasis(   shape, b)		ArrayAt((shape)->basis, b)

#define ShapeTrans(   shape)		ShapeBasis(shape, 0)

#define TrialNodes(shape, d) \
	BasisNodes(ShapeBasis(shape, ShapeDofTrial(shape, d)))

#define TestNodes(shape, d) \
	BasisNodes(ShapeBasis(shape, ShapeDofTest(shape, d)))

#define TrialValue(elem, value, d) \
	(value) + (ShapeDofTrial(elem->shape, d) * ShapeFuncs(elem->shape))

#define TestValue(elem, value, d) \
	(value) + (ShapeDofTest( elem->shape, d) * ShapeFuncs(elem->shape))

#define TrialDeriv(elem, deriv, d) \
	(deriv) + (ShapeDofTrial(elem->shape, d) * ShapeFuncs(elem->shape))

#define TestDeriv(elem, deriv, d) \
	(deriv) + (ShapeDofTest( elem->shape, d) * ShapeFuncs(elem->shape))

#define	TrialEmodes(shape, d) \
	BasisEmodes(ShapeBasis(shape, ShapeDofTrial(shape, d)))

#define	TestEmodes(shape, d) \
	BasisEmodes(ShapeBasis(shape, ShapeDofTest(shape, d)))

#define	TrialEcomps(shape, d) \
	BasisEcomps(ShapeBasis(shape, ShapeDofTrial(shape, d)))

#define	TestEcomps(shape, d) \
	BasisEcomps(ShapeBasis(shape, ShapeDofTest(shape, d)))

#define TrialEnhancedValue(elem, value, d) \
	TrialValue(elem, value, d) + TrialNodes(elem->shape, d)

#define TestEnhancedValue(elem, value, d) \
	TestValue(elem, value, d) + TestNodes(elem->shape, d)

#define BoundNodes(   basis)		(basis)->nodesb

#define BoundTrialNodes(shape, d) \
	BoundNodes(ShapeBasis(shape, ShapeDofTrial(shape, d)))

#define BoundTestNodes(shape, d) \
	BoundNodes(ShapeBasis(shape, ShapeDofTest(shape, d)))

#define BoundTrialValue(elem, value, d) \
	(value) + (ShapeDofTrial(elem->shape, d) \
		* BoundNodes(ShapeTrans(elem->shape)))

#define BoundTestValue(elem, value, d) \
	(value) + (ShapeDofTest(elem->shape, d) \
		* BoundNodes(ShapeTrans(elem->shape)))

#define BoundTrialDeriv(elem, value, d) \
	(deriv) + (ShapeDofTrial(elem->shape, d) \
		* BoundNodes(ShapeTrans(elem->shape)))

#define BoundTestDeriv(elem, value, d) \
	(deriv) + (ShapeDofTest(elem->shape, d) \
		* BoundNodes(ShapeTrans(elem->shape)))

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread TBasisDef	basisDef_[BT_Max];
extern	__thread TShapeDef	shapeDef_[ST_Max];
extern	__thread TCount		shapeCount_;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*_____________ Modul initialisieren / schliessen ___________________________*/

EXTERN( void,		BasisInit,	       (void));
EXTERN( void,		BasisDone,	       (void));

/*_____________ Suchfunktionen ______________________________________________*/

EXTERN( TBasisType,	BasisTypeFromId,       (char	       *id));
EXTERN( TShapeType,	ShapeTypeFromId,       (char	       *id));

EXTERN( TIndex,		ShapeBasisFromId,      (PShapeDef	shape,
						char	       *id));

EXTERN( TIndex,		ShapeDofFromId,        (PShapeDef	shape,
						char	       *id));

/*_____________ Quadraturformel holen _______________________________________*/

EXTERN( PQuadrature,	ShapeQuadrature,       (TIndex		dim,
						TQuadType	type,
						TIndex		order));

/*_____________ Auswertung der Geometrie-Transformation _____________________*/

EXTERN( TBool,		ShapeTransEval,        (PElem_		elem,
						TBool		refconf,
						TCoord		local,
						TCoord		global,
						PValue		det,
						TTrans		inv,
						TValue		value[],
						TCoord		deriv[]));

/*_____________ Auswertung einer beliebigen Basisfunktion ___________________*/

EXTERN( TCount,		ShapeBasisEval,        (PElem_		elem,
						TIndex		which,
						TCoord		local,
						TTrans		inv,
						TValue		value[],
						TCoord		deriv[]));

/*_____________ Auswertung aller Basisfunktionen incl. Geometrie-T. _________*/

EXTERN( TBool,		ShapeEval,	       (PElem_		elem,
						TBool		refconf,
						TCoord		local,
						TCoord		global,
						PValue		det,
						TValue		value[],
						TCoord		deriv[]));

/*_____________ Auswertung der Geometrie-Transformation am Rand _____________*/

EXTERN( TBool,		BoundTransEval,        (PElem_		elem,
						TBool		refconf,
						PNode_		nodeb[],
						TCoord		local,
						TCoord		global,
						PValue		norm,
						TCount	       *nodes,
						TValue		value[],
						TCoord		deriv[]));

/*_____________ Auswertung einer beliebigen Basisfunktion am Rand ___________*/

EXTERN( TCount,		BoundBasisEval,        (PElem_		elem,
						TIndex		which,
						TCoord		local,
						TValue		value[],
						TCoord		deriv[]));

/*_____________ Auswertung aller Basisfunktionen am Rand ____________________*/

EXTERN( TBool,		BoundEval,	       (PElem_		elem,
						TBool		refconf,
						PNode_		nodeb[],
						TCoord		local,
						TCoord		global,
						PValue		norm,
						TCount	       *nodes,
						TValue		value[],
						TCoord		deriv[]));

/*_____________ Status speichern + laden ____________________________________*/

EXTERN( TBool,		BasisSave,	       (FILE	       *f,
						TBool		binary));

EXTERN( TBool,		BasisLoad,	       (FILE	       *f,
						TBool		binary));

#endif	/* BASIS_H */

/*______________________________ End of File ________________________________*/
