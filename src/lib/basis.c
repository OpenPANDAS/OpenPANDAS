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
 *	Description:	Basis/shape functions (sub-/iso-/super-parametric)
 *
 *	File name:	$RCSfile: basis.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/basis.c,v $
 *	Author:		Peter Ellsiepen (Peter Fritzen)
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/11/03 15:47:03 $
 *
 *---------------------------------------------------------------------------*
 * $Log: basis.c,v $
 * Revision 4.1  2000/11/03 15:47:03  ammann
 * - Neue Formfunktion (plat3b: Dreieck mit Bubble-Funktion) eingefuehrt
 * - Modifikation bei q1e4 (Auswertung Jacobidet. in Elementmittelpunkt)
 *
 * Revision 4.0  1999/12/22 11:37:02  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.14  1999/12/16 15:52:27  markert
 * - Bei BoundTransEval/BoundBasisEval: Dummy-Arrays fuer "deriv" uebergeben,
 *   damit in den einzelnen Basisfunktionen kein Absturz wegen NULL-Pointer
 * - Abfragen bei Enhanced Basisfunktionen korrigiert (Stichwort "funcs")
 * - Neues Feld "funcs" in Datenstruktur TShapeDef speichern und laden
 *   (Funktionen BasisSave, BasisLoad)
 *
 * Revision 3.13  1999/12/16 12:37:57  ammann
 * shapeDef_[type].funcs wird jetzt in ShapeInit mit "0" initialisiert
 * (sonst AssertFatal bei Status laden)
 *
 * Revision 3.12  1999/12/16 09:57:58  markert
 * Absturz unter Linux in BasisPlate3 wegen deriv == NULL behoben
 *
 * Revision 3.11  1999/12/02 17:51:02  ellsiepe
 * Unterstuetzung fuer Enhanced Basisfunktionen (mehr Funktionen als Knoten)
 *
 * Revision 3.10  1999/02/19 16:57:44  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.9  1999/02/16 21:00:51  ellsiepe
 * Ueberarbeitung der Texte und Ausgaben; Verwendung von TXT("...")
 *
 * Revision 3.8  1998/12/01 19:27:27  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.7  1998/11/06 16:46:50  ellsiepe
 * Neue infinite Elemente fuer Rotationssymmetrie (MapAx? und InfAx?);
 * Fehlermeldungen bzgl. singulaerer Geometrie-Transformation genauer
 *
 * Revision 3.6  1998/04/16 12:59:02  ellsiepe
 * Erweiterung aller Datenstrukturen: Neben TETRA- auch BRICK-Elemente moeglich
 *
 * Revision 3.5  1998/02/25 10:57:24  ellsiepe
 * Infinite Elemente; ShapeQuadrature geaendert; neu: TBasisDef.quad/quadb
 *
 * Revision 3.4  1998/02/23 15:51:05  eipper
 * Randdefinitionen fuer 3d, Oberflaechenliste fuer Tetraederelemente
 * Bug in BasisTetra10 verbessert
 * BoundTransEval auch in 3d
 *
 * Revision 3.3  1998/02/20 15:13:16  ellsiepe
 * Kleine Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 3.2  1997/10/06 16:16:00  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.1.2.1  1997/09/03 14:59:33  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 *
 * Revision 3.1  1997/08/27 16:59:49  ellsiepe
 * Schreibfehler: einmal "id_p" zuviel
 *
 * Revision 3.0  1997/08/27  16:50:58  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.5  1997/08/27  16:49:21  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.4  1997/06/23  17:14:53  ellsiepe
 * Ueberarbeitung der Float-Konstanten
 *
 * Revision 2.3  1997/06/15 16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.2  1997/05/14 16:11:18  ellsiepe
 * Funktionen BoundEval/BoundTransEval, ShapeEval/ShapeTransEval
 * geben "ok" statt "nodes" zurueck (abfangen von "det=0"-Fehler)
 *
 * Revision 2.1  1997/05/11  11:07:57  ellsiepe
 * Abbruch bei 0-Determinante mit AssertFatal (auch ohne -DEBUG!)
 *
 * Revision 2.0  1997/04/09 11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.18  1997/04/01  15:01:01	ellsiepe
 * Neue Numerierung der Kanten an Dreiecken (TEdgeLocal):
 * Kante gegenueber vom Eckpunkt hat dessen Index
 *
 * Revision 1.17  1997/01/30 09:43:03  ellsiepe
 * Rotationssymmetrische Elemente in 2D (Flag "axial" in TBasisDef)
 * Beruecksichtigung von "axial"  in 2D bei xxxxxTransEval ("det" bzw. "norm")
 *
 * Revision 1.16  1996/11/19  12:51:43	ellsiepe
 * Bug-Fix im Fall DIM=3
 *
 * Revision 1.15  1996/11/15  20:42:18	ellsiepe
 * Quadratur-Formeln speichern auch die Quadraturordnung
 *
 * Revision 1.14  1996/11/06  18:28:21	ellsiepe
 * Neuer Typ TQuadrature (Quadraturformel) separat von Ansaetzen
 * Auswertung von Basisfunktionen an Element-Raendern
 *
 * Revision 1.13  1996/08/29  11:07:32	ellsiepe
 * Kommentare verbessert (fuer c2man)
 *
 * Revision 1.12  1996/07/30  16:01:17	ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.11  1996/07/03  13:10:47	eipper
 * Bug in Brick20 verbessert
 *
 * Revision 1.10  1996/06/28  18:46:22	ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.9  1996/05/16  12:45:51  ellsiepe
 * Neue Funktion ShapeDofFromId zum Ermitteln der Freiheitsgrad-Nummer
 *
 * Revision 1.8  1996/04/26  13:45:51  ellsiepe
 * Summation fuer F-Werte und Ableitungen mit EINER Schleife
 *
 * Revision 1.7  1996/04/22  08:12:37  ellsiepe
 * ShapeTransEval: Multiplikation der zurueckgegebenen Determinante mit
 * 1/2 (Dreiecke) bzw. 1/6 (Tetraeder). Damit wird die Flaeche bzw. das
 * Volumen des Elementes im Parameter 'det' zurueckgegeben
 *
 * Revision 1.6  1996/04/16  15:30:20  ellsiepe
 * - Auswertung der Geometrie-Transformation wahlweise auf der
 *   Referenz- oder der aktuellen Konfiguration (ShapeTransEval)
 * - Neue Funktion ShapeEval zur Auswertung aller Basisfunktionen
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/05  16:20:01  ellsiepe
 * Trennung von Geometrie-Transformation und Ansatz- bzw. Test-Funktion
 * fuer echte sub-/iso-/superparametrische Ansaetze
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
static	const char	id[] = "@(#) $Id: basis.c,v 4.1 2000/11/03 15:47:03 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "basis.h"			/* prototyping			     */

#include "files.h"
#include "memory.h"
#include "mesh.h"
#include "text.h"


/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#if	(DIM==2)
#define MAX_NODES	9
#endif

#if	(DIM==3)
#define MAX_NODES	27
#endif

/*___ Welche Quadraturformel fuer den Tetraeder? ____________________________*/

#ifdef USE_QUADSTR
  #undef	QUAD3D4_ZIENKIEWICZ
  #define	QUAD3D4_STROUD
#else  /* USE_QUADSTR */
  #define	QUAD3D4_ZIENKIEWICZ
  #undef	QUAD3D4_STROUD
#endif /* USE_QUADSTR */

/*___ Defines fuer Quadraturformel Tetraeder, Stroud 1971 ___________________*/
#ifdef	QUAD3D4_STROUD
#define s_1 0.091971078 	   /* (7 - sq(15) ) / 34		     */
#define s_2 0.31979363  	   /* (7 + sq(15) ) / 34		     */
#define t_1 0.72408677  	   /* (13 + 3*sq(15) ) / 34		     */
#define t_2 0.040619117 	   /* (13 - 3*sq(15) ) / 34		     */
#define U   0.056350833 	   /* (10 - 2*sq(15) ) / 40		     */
#define V   0.44364917  	   /* (10 + 2*sq(15) ) / 40		     */
#define A   0.11851852  	   /* 16 / 135  			     */
#define B_1 0.071937084 	   /* (2665 - 14*sq(15) ) / 37800	     */
#define B_2 0.069068207 	   /* (2665 - 14*sq(15) ) / 37800	     */
#define C   0.052910053 	   /* 20 / 378  			     */
#endif /* QUAD3D4_STROUD */

/*___ Benutze Tetraeder Mini-Element? _______________________________________*/

#define MINI_ELEM
#undef  MINI_ELEM

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

/*_____________ Mini-Element ________________________________________________*/

static 	__thread TBool		mini_elem = FALSE;

/*_____________ Definitionen der Kanten-Verbindungen der Element-Typen ______*/

/* REMARK: Explanation on the definition pattern (here: line2edge):
 * 
 * line2Edges[] = {{{ local corner node id, local corner node id }, local mid-edge node id }}
 * line2Edge    = {is there midpoint an edge?,  no. of edges,  line2Edges};
 * 
 */

#if	(DIM==2)

static	const TEdgeLocal line2Edges[]	= {{{ 1, 2}, 0}};
static	__thread TEdgeDef	line2Edge	= {FALSE,  1,  line2Edges};

static	const TEdgeLocal	line3Edges[]	= {{{ 1, 2}, 3}};
static	__thread TEdgeDef	line3Edge	= { TRUE,  1,  line3Edges};

#endif	/* DIM==2 */

static	const TEdgeLocal	plate3Edges[]	= {{{ 2, 3}, 0},
					   {{ 3, 1}, 0},
					   {{ 1, 2}, 0}};
static	__thread TEdgeDef	plate3Edge	= {FALSE,  3, plate3Edges};

static	const TEdgeLocal	plate6Edges[]	= {{{ 2, 3}, 5},
					   {{ 3, 1}, 6},
					   {{ 1, 2}, 4}};
static	__thread TEdgeDef	plate6Edge	= { TRUE,  3, plate6Edges};

static	const TEdgeLocal	plate4Edges[]	= {{{ 1, 2}, 0}, {{ 2, 3}, 0},
					   {{ 3, 4}, 0}, {{ 4, 1}, 0}};
static	__thread TEdgeDef	plate4Edge	= {FALSE,  4, plate4Edges};

static	const TEdgeLocal	plate8Edges[]	= {{{ 1, 2}, 5}, {{ 2, 3}, 6},
					   {{ 3, 4}, 7}, {{ 4, 1}, 8}};
static	__thread TEdgeDef	plate8Edge	= { TRUE,  4, plate8Edges};

static	const TEdgeLocal	infpl1Edges[]	= {{{ 1, 1}, 0}};
static	__thread TEdgeDef	infpl1Edge	= {FALSE,  0, infpl1Edges};

static	const TEdgeLocal	infpl2Edges[]	= {{{ 1, 2}, 0}};
static	__thread TEdgeDef	infpl2Edge	= {FALSE,  1, infpl2Edges};

static	const TEdgeLocal	infpl3Edges[]	= {{{ 1, 2}, 0},
					   {{ 1, 3}, 0}};
static	__thread TEdgeDef	infpl3Edge	= {FALSE,  2, infpl3Edges};

static	const TEdgeLocal	infpl4Edges[]	= {{{ 1, 2}, 0},
					   {{ 2, 3}, 0},
					   {{ 1, 4}, 0}};
static	__thread TEdgeDef	infpl4Edge	= {FALSE,  3, infpl4Edges};

/* REMARK:  5-noded infinite element has mid point only on the first edge.
 *          However, to ensure always compatibility, we set midpoint flag to FALSE
 */

static	const TEdgeLocal	infpl5Edges[]	= {{{ 1, 2}, 5},
					   {{ 2, 3}, 0},
					   {{ 1, 4}, 0}};
static	__thread TEdgeDef	infpl5Edge	= {FALSE,  3, infpl5Edges};

#if	(DIM==3)

static	const TEdgeLocal	tetra4Edges[]	= {{{ 1, 2}, 0},
					   {{ 2, 3}, 0},
					   {{ 1, 3}, 0},
					   {{ 1, 4}, 0},
					   {{ 2, 4}, 0},
					   {{ 3, 4}, 0}};
static	__thread TEdgeDef	tetra4Edge	= {FALSE,  6, tetra4Edges};

static	const TIndex		tetra4Surf1[]	= { 1, 2, 3};
static	const TIndex		tetra4Surf2[]	= { 1, 4, 2};
static	const TIndex		tetra4Surf3[]	= { 2, 4, 3};
static	const TIndex		tetra4Surf4[]	= { 1, 3, 4};
static	const TSurfLocal	tetra4Surfs[]	= {{3, tetra4Surf1, tetra4Surf1},
					   {3, tetra4Surf2, tetra4Surf2},
					   {3, tetra4Surf3, tetra4Surf3},
					   {3, tetra4Surf4, tetra4Surf4}};
static	__thread TSurfDef	tetra4Surf	= {FALSE,  4, tetra4Surfs};

static	const TEdgeLocal	tetra10Edges[]	= {{{ 1, 2}, 5},
					   {{ 2, 3}, 6},
					   {{ 1, 3}, 7},
					   {{ 1, 4}, 8},
					   {{ 2, 4}, 9},
					   {{ 3, 4},10}};
static	__thread TEdgeDef	tetra10Edge	= { TRUE,  6, tetra10Edges};

static	const TIndex		tetra10Surf1[]	 = { 1, 2, 3, 5, 6, 7};
static	const TIndex		tetra10Surf2[]	 = { 1, 4, 2, 8, 9, 5};
static	const TIndex		tetra10Surf3[]	 = { 2, 4, 3, 9,10, 6};
static	const TIndex		tetra10Surf4[]	 = { 1, 3, 4, 7,10, 8};
static	const TIndex		tetra10Poly1[]	 = { 1, 5, 2, 6, 3, 7};
static	const TIndex		tetra10Poly2[]	 = { 1, 8, 4, 9, 2, 5};
static	const TIndex		tetra10Poly3[]	 = { 2, 9, 4,10, 3, 6};
static	const TIndex		tetra10Poly4[]	 = { 1, 7, 3,10, 4, 8};
static	const TSurfLocal	tetra10Surfs[]	= {{6, tetra10Surf1, tetra10Poly1},
					   {6, tetra10Surf2, tetra10Poly2},
					   {6, tetra10Surf3, tetra10Poly3},
					   {6, tetra10Surf4, tetra10Poly4}};
static __thread	TSurfDef	tetra10Surf	= { TRUE,  4, tetra10Surfs};

static const	TEdgeLocal	brick8Edges[]	= {{{ 1, 2}, 0}, {{ 2, 3}, 0},
					   {{ 3, 4}, 0}, {{ 4, 1}, 0},
					   {{ 5, 6}, 0}, {{ 6, 7}, 0},
					   {{ 7, 8}, 0}, {{ 8, 5}, 0},
					   {{ 1, 5}, 0}, {{ 2, 6}, 0},
					   {{ 3, 7}, 0}, {{ 4, 8}, 0}};
static __thread	TEdgeDef	brick8Edge	= {FALSE, 12, brick8Edges};

static const	TIndex		brick8Surf1[]	= { 1, 2, 3, 4};
static const	TIndex		brick8Surf2[]	= { 1, 5, 6, 2};
static const	TIndex		brick8Surf3[]	= { 5, 8, 7, 6};
static const	TIndex		brick8Surf4[]	= { 3, 7, 8, 4};
static const	TIndex		brick8Surf5[]	= { 1, 4, 8, 5};
static const	TIndex		brick8Surf6[]	= { 2, 6, 7, 3};
static const	TSurfLocal	brick8Surfs[]	= {{4, brick8Surf1, brick8Surf1},
					   {4, brick8Surf2, brick8Surf2},
					   {4, brick8Surf3, brick8Surf3},
					   {4, brick8Surf4, brick8Surf4},
					   {4, brick8Surf5, brick8Surf5},
					   {4, brick8Surf6, brick8Surf6}};
static __thread	TSurfDef	brick8Surf	= {FALSE,  6, brick8Surfs};

/* Brick 20 */

static const 	TEdgeLocal	brick20Edges[]	= {{{ 1, 2}, 9}, {{ 2, 3},10},
					   {{ 3, 4},11}, {{ 4, 1},12},
					   {{ 5, 6},13}, {{ 6, 7},14},
					   {{ 7, 8},15}, {{ 8, 5},16},
					   {{ 1, 5},17}, {{ 2, 6},18},
					   {{ 3, 7},19}, {{ 4, 8},20}};
static __thread	TEdgeDef	brick20Edge	= { TRUE, 12, brick20Edges};

static const	TIndex		brick20Surf1[]	= { 1, 2, 3, 4, 9,10,11,12};
static const	TIndex		brick20Surf2[]	= { 1, 5, 6, 2,17,13,18, 9};
static const	TIndex		brick20Surf3[]	= { 5, 8, 7, 6,16,15,14,13};
static const	TIndex		brick20Surf4[]	= { 3, 7, 8, 4,19,15,20,11};
static const	TIndex		brick20Surf5[]	= { 1, 4, 8, 5,12,20,16,17};
static const	TIndex		brick20Surf6[]	= { 2, 6, 7, 3,18,14,19,10};
static const	TIndex		brick20Poly1[]	= { 1, 9, 2,10, 3,11, 4,12};
static const	TIndex		brick20Poly2[]	= { 1,17, 5,13, 6,18, 2, 9};
static const	TIndex		brick20Poly3[]	= { 5,16, 8,15, 7,14, 6,13};
static const	TIndex		brick20Poly4[]	= { 3,19, 7,15, 8,20, 4,11};
static const	TIndex		brick20Poly5[]	= { 1,12, 4,20, 8,16, 5,17};
static const	TIndex		brick20Poly6[]	= { 2,18, 6,14, 7,19, 3,10};
static const	TSurfLocal	brick20Surfs[]	= {{8, brick20Surf1, brick20Poly1},
					   {8, brick20Surf2, brick20Poly2},
					   {8, brick20Surf3, brick20Poly3},
					   {8, brick20Surf4, brick20Poly4},
					   {8, brick20Surf5, brick20Poly5},
					   {8, brick20Surf6, brick20Poly6}};
static __thread	TSurfDef	brick20Surf	= { TRUE,  6, brick20Surfs};

/* inf. Brick 8 (infinite element) */

static const 	TEdgeLocal	infbr8Edges[]	=   {{{ 1, 2}, 0}, 
                                                {{ 2, 3}, 0},
                                                {{ 3, 4}, 0}, 
                                                {{ 4, 1}, 0},
                                                {{ 1, 9}, 0}, 
                                                {{ 2, 10},0},
                                                {{ 3, 11},0}, 
                                                {{ 4, 12},0}};
                                                
static __thread	TEdgeDef	infbr8Edge	= { FALSE, 8, infbr8Edges};

static const	TIndex		infbr8Surf1[]	= { 1, 2, 3, 4};
static const	TIndex		infbr8Surf2[]	= { 1, 5, 6, 2};
static const	TIndex		infbr8Surf3[]	= { 3, 7, 8, 4};
static const	TIndex		infbr8Surf4[]	= { 1, 4, 8, 5};
static const	TIndex		infbr8Surf5[]	= { 2, 6, 7, 3};

static const	TSurfLocal	infbr8Surfs[]	= {{4, infbr8Surf1, infbr8Surf1},
					   {4, infbr8Surf2, infbr8Surf2},
					   {4, infbr8Surf3, infbr8Surf3},
					   {4, infbr8Surf4, infbr8Surf4},
					   {4, infbr8Surf5, infbr8Surf5}};

static __thread	TSurfDef	infbr8Surf	= {FALSE,  5, infbr8Surfs};

/* inf. Brick 12 (infinite element) */

static const 	TEdgeLocal	infbr12Edges[]	=   {{{ 1, 2}, 9}, 
                                                {{ 2, 3}, 10},
                                                {{ 3, 4}, 11}, 
                                                {{ 4, 1}, 12},
                                                {{ 1, 5}, 0}, 
                                                {{ 2, 6},0},
                                                {{ 3, 7},0}, 
                                                {{ 4, 8},0}};
                                                
static __thread	TEdgeDef	infbr12Edge	= { FALSE, 8, infbr12Edges};

static const	TIndex		infbr12Surf1[]	= { 1, 2, 3, 4, 9, 10, 11, 12};
static const	TIndex		infbr12Surf2[]	= { 1, 5, 6, 2, 9};
static const	TIndex		infbr12Surf3[]	= { 2, 6, 7, 3, 10};
static const	TIndex		infbr12Surf4[]	= { 4, 3, 7, 8, 11};
static const	TIndex		infbr12Surf5[]	= { 1, 4, 8, 5, 12};

static const	TIndex		infbr12Poly1[]	= { 1, 9, 2, 10, 3, 11, 4, 12};
static const	TIndex		infbr12Poly2[]	= { 1, 9, 2, 6, 5};
static const	TIndex		infbr12Poly3[]	= { 2,10, 3, 7, 6};
static const	TIndex		infbr12Poly4[]	= { 3,11, 4, 8, 7};
static const	TIndex		infbr12Poly5[]	= { 4,12, 1, 5, 8};

static const	TSurfLocal	infbr12Surfs[]	= {{8, infbr12Surf1, infbr12Poly1},
					   {5, infbr12Surf2, infbr12Poly2},
					   {5, infbr12Surf3, infbr12Poly3},
					   {5, infbr12Surf4, infbr12Poly4},
					   {5, infbr12Surf5, infbr12Poly5}};

static __thread	TSurfDef	infbr12Surf	= { FALSE,  5, infbr12Surfs};

/* UG Tetraeter 4 */

static const	TIndex		ugtet4Surf1[]	= { 1, 3, 2};
static const	TIndex		ugtet4Surf2[]	= { 2, 3, 4};
static const	TIndex		ugtet4Surf3[]	= { 1, 4, 3};
static const	TIndex		ugtet4Surf4[]	= { 1, 2, 4};
static const	TSurfLocal	ugtet4Surfs[]	= {{3, ugtet4Surf1, ugtet4Surf1},
					   {3, ugtet4Surf2, ugtet4Surf2},
					   {3, ugtet4Surf3, ugtet4Surf3},
					   {3, ugtet4Surf4, ugtet4Surf4}};
static __thread	TSurfDef	ugtet4Surf	= {FALSE,  4, ugtet4Surfs};

static const	TIndex		ugtet10Surf1[]	 = { 1, 3, 2, 7, 6, 5};
static const	TIndex		ugtet10Surf2[]	 = { 2, 3, 4, 6,10, 9};
static const	TIndex		ugtet10Surf3[]	 = { 1, 4, 3, 8,10, 7};
static const	TIndex		ugtet10Surf4[]	 = { 1, 2, 4, 5, 9, 8};
static const	TIndex		ugtet10Poly1[]	 = { 1, 7, 3, 6, 2, 5};
static const	TIndex		ugtet10Poly2[]	 = { 2, 6, 3,10, 4, 9};
static const	TIndex		ugtet10Poly3[]	 = { 1, 8, 4,10, 3, 7};
static const	TIndex		ugtet10Poly4[]	 = { 1, 5, 2, 9, 4, 8};
static const	TSurfLocal	ugtet10Surfs[]	= {{6, ugtet10Surf1, ugtet10Poly1},
					   {6, ugtet10Surf2, ugtet10Poly2},
					   {6, ugtet10Surf3, ugtet10Poly3},
					   {6, ugtet10Surf4, ugtet10Poly4}};
static __thread	TSurfDef	ugtet10Surf	= { TRUE,  4, ugtet10Surfs};

static const	TEdgeLocal	ugbri8Edges[]	= {{{ 1, 2}, 0}, {{ 2, 3}, 0},
					   {{ 3, 4}, 0}, {{ 4, 1}, 0},
					   {{ 1, 5}, 0}, {{ 2, 6}, 0},
					   {{ 3, 7}, 0}, {{ 4, 8}, 0},
					   {{ 5, 6}, 0}, {{ 6, 7}, 0},
					   {{ 7, 8}, 0}, {{ 8, 5}, 0}};
static __thread	TEdgeDef	ugbri8Edge	= {FALSE, 12, ugbri8Edges};

static const	TIndex		ugbri8Surf1[]	= { 1, 4, 3, 2};
static const	TIndex		ugbri8Surf2[]	= { 1, 2, 6, 5};
static const	TIndex		ugbri8Surf3[]	= { 2, 3, 7, 6};
static const	TIndex		ugbri8Surf4[]	= { 3, 4, 8, 7};
static const	TIndex		ugbri8Surf5[]	= { 4, 1, 5, 8};
static const	TIndex		ugbri8Surf6[]	= { 5, 6, 7, 8};
static const	TSurfLocal	ugbri8Surfs[]	= {{4, ugbri8Surf1, ugbri8Surf1},
					   {4, ugbri8Surf2, ugbri8Surf2},
					   {4, ugbri8Surf3, ugbri8Surf3},
					   {4, ugbri8Surf4, ugbri8Surf4},
					   {4, ugbri8Surf5, ugbri8Surf5},
					   {4, ugbri8Surf6, ugbri8Surf6}};
static __thread	TSurfDef	ugbri8Surf	= {FALSE,  6, ugbri8Surfs};

static const	TEdgeLocal	ugbri20Edges[]	= {{{ 1, 2}, 9}, {{ 2, 3},10},
					   {{ 3, 4},11}, {{ 4, 1},12},
					   {{ 1, 5},13}, {{ 2, 6},14},
					   {{ 3, 7},15}, {{ 4, 8},16},
					   {{ 5, 6},17}, {{ 6, 7},18},
					   {{ 7, 8},19}, {{ 8, 5},20}};
static __thread	TEdgeDef	ugbri20Edge	= { TRUE, 12, ugbri20Edges};

static const	TIndex		ugbri20Surf1[]	= { 1, 4, 3, 2,12,11,10, 9};
static const	TIndex		ugbri20Surf2[]	= { 1, 2, 6, 5, 9,14,17,13};
static const	TIndex		ugbri20Surf3[]	= { 2, 3, 7, 6,10,15,18,14};
static const	TIndex		ugbri20Surf4[]	= { 3, 4, 8, 7,11,16,19,15};
static const	TIndex		ugbri20Surf5[]	= { 4, 1, 5, 8,12,13,20,16};
static const	TIndex		ugbri20Surf6[]	= { 5, 6, 7, 8,17,18,19,20};

static const	TIndex		ugbri20Poly1[]	= { 1,12, 4,11, 3,10, 2, 9};
static const	TIndex		ugbri20Poly2[]	= { 1, 9, 2,14, 6,17, 5,13};
static const	TIndex		ugbri20Poly3[]	= { 2,10, 3,15, 7,18, 6,14};
static const	TIndex		ugbri20Poly4[]	= { 3,11, 4,16, 8,19, 7,15};
static const	TIndex		ugbri20Poly5[]	= { 4,12, 1,13, 5,20, 8,16};
static const	TIndex		ugbri20Poly6[]	= { 5,17, 6,18, 7,19, 8,20};
static const	TSurfLocal	ugbri20Surfs[]	= {{8, ugbri20Surf1, ugbri20Poly1},
					   {8, ugbri20Surf2, ugbri20Poly2},
					   {8, ugbri20Surf3, ugbri20Poly3},
					   {8, ugbri20Surf4, ugbri20Poly4},
					   {8, ugbri20Surf5, ugbri20Poly5},
					   {8, ugbri20Surf6, ugbri20Poly6}};
static __thread	TSurfDef	ugbri20Surf	= { TRUE,  6, ugbri20Surfs};
#endif	/* DIM==3 */

/*_____________ Quadraturformeln ____________________________________________*/

static __thread	TQuadrature	quad1D [5];	/* Gauss-Quadratur 1D in [-1,+1]     */

static __thread	TQuadrature	quad2D3[5];	/* Gauss-Quadratur 2D im Dreieck     */
static __thread	TQuadrature	quad2D4[5];	/* Gauss-Quadratur 2D im Viereck     */

#ifdef	QUAD3D4_ZIENKIEWICZ
static __thread	TQuadrature	quad3D4[4];	/* Gauss-Quadratur 3D im Tetraeder   */
#endif	/* QUAD3D4_ZIENKIEWICZ */
#ifdef	QUAD3D4_STROUD
static __thread	TQuadrature	quad3D4[5];	/* Gauss-Quadratur 3D im Tetraeder   */
#endif	/* QUAD3D4_STROUD */
static __thread	TQuadrature	quad3D8[5];	/* Gauss-Quadratur 3D im Quader      */
static __thread	TQuadrature	quad3D8ug[4];	/* Gauss-Quadratur 3D im Quader (UG!)*/

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread TBasisDef	basisDef_[BT_Max];
__thread TShapeDef	shapeDef_[ST_Max];
__thread TCount		shapeCount_;

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisLineX	- Formfunktionen fuer 1D X-Knoten-Element    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : local	  (i  ) - lokale  Position			     *
 *		inv	  (i  ) - inverse Jacobi-Matrix der Transformation   *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		shape	  (  o) - Ableitungen der Formfunktionen nach u      *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x      *
 *									     *
 * Return     : TCount		- Knotenzahl				     *
 *									     *
 * Revisions  : 30-08-96	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

#undef	NODES
#define NODES	2

static	TCount	BasisLine2 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* NOT USED			     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u      */
TCoord		deriv[])		/* NOT USED			     */
{
  TValue	u;			/* Lokale Koordinate		     */
  TValue	um, up;			/* Faktoren			     */

  u  = local[X];			/* Voraussetzung: u in [-1,+1]	     */
  um = u - 1.0;
  up = u + 1.0;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = -0.5*um;	shape[0][X] = -0.5;
  value[1] =  0.5*up;	shape[1][X] =  0.5;

  /*
   * ACHTUNG: Die globalen Ableitungen werden nicht gesetzt, da sie nicht
   *	      eindeutig sind (Abb. von 1D --> 2D)!
   */

  return NODES;
}

#undef	NODES
#define NODES	3

static	TCount	BasisLine3 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* NOT USED			     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u      */
TCoord		deriv[])		/* NOT USED			     */
{
  TValue	u;			/* Lokale Koordinate		     */
  TValue	um, up;			/* Faktoren			     */

  u  = local[X];			/* Voraussetzung: u in [-1,+1]	     */
  um = u - 1.0;
  up = u + 1.0;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = 0.5*u*um;	shape[0][X] = u - 0.5;
  value[1] = 0.5*u*up;	shape[1][X] = u + 0.5;
  value[2] =   -um*up;	shape[2][X] =  -2.0*u;

  /*
   * ACHTUNG: Die globalen Ableitungen werden nicht gesetzt, da sie nicht
   *	      eindeutig sind (Abb. von 1D --> 2D)!
   */

  return NODES;
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisPlateX	- Formfunktionen fuer 2D X-Knoten-Element    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : local	  (i  ) - lokale  Position			     *
 *		inv	  (i  ) - inverse Jacobi-Matrix der Transformation   *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		shape	  (  o) - Ableitungen der Formfunktionen nach u, v   *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x, y   *
 *									     *
 * Return     : TCount		- Knotenzahl				     *
 *									     *
 * Revisions  : 01-07-94	- P.F.: erstellt			     *
 *		01-03-95	- P.E.: Veraenderte Datenstrukturen	     *
 *		01-03-96	- P.E.: Ausgliederung der Geometrie-Transf.  *
 *		28-06-96	- P.E.: Parameter "elem" entfernt	     *
 *									     *
\*---------------------------------------------------------------------------*/

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 3-Knoten-Elementes in 2 Dimensionen   *|
|*---------------------------------------------------------------------------*|
|* 3									     *|
|*   *									     *|
|*   | \								     *|
|*   |	 \								     *|
|*   |	   \								     *|
|*   *-------*								     *|
|* 1	       2							     *|
|*									     *|
|*	i | n(u, v)	| n_u(u, v)	| n_v(u, v)			     *|
|*	------------------------------------------------		     *|
|*	1 | 1 - u - v	| -1		| -1				     *|
|*	2 | u		|  1		|  0				     *|
|*	3 | v		|  0		|  1				     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	3

static	TCount	BasisPlate3 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u , v;			/* Lokale Koordinaten		     */
  TIndex	i;

  u = local[X];		v = local[Y];

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = 1.0-u-v;	shp_u[0] = -1.0;	shp_v[0] = -1.0;
  value[1] = u;		shp_u[1] =  1.0;	shp_v[1] =  0.0;
  value[2] = v;		shp_u[2] =  0.0;	shp_v[2] =  1.0;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Formfunktion des 3-Knt-Elements + 1 Bubble-Funktion in 2 Dimensionen      *|
|*---------------------------------------------------------------------------*|
|* 3									     *|
|*   *									     *|
|*   | \								     *|
|*   |	 \								     *|
|*   |	*4 \								     *|
|*   *-------*								     *|
|* 1	       2							     *|
|*									     *|
|*	i | n(u, v)	| n_u(u, v)	| n_v(u, v)			     *|
|*	------------------------------------------------		     *|
|*	1 | 1 - u - v	| -1		| -1				     *|
|*	2 | u		|  1		|  0				     *|
|*	3 | v		|  0		|  1				     *|
|*	4 |(1-u-v)uv/27 | (v-2uv-vv)/27	| (u-uu-2uv)/27			     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	4

static	TCount	BasisPlat3b (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u , v;			/* Lokale Koordinaten		     */
  TIndex	i;

  u = local[X];		v = local[Y];

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = 1.0-u-v;		shp_u[0] = -1.0;		shp_v[0] = -1.0;
  value[1] = u;			shp_u[1] =  1.0;		shp_v[1] =  0.0;
  value[2] = v;			shp_u[2] =  0.0;		shp_v[2] =  1.0;
  value[3] = (1-u-v)*u*v/27.0;	shp_u[3] =  (v-2*u*v-v*v)/27.0;
  				shp_v[3] =  (u-u*u-2*u*v)/27.0;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 6-Knoten-Elementes in 2 Dimensionen   *|
|*---------------------------------------------------------------------------*|
|* 3									     *|
|*   *									     *|
|*   | \   5								     *|
|* 6 *	 *		r = 1-u-v	}				     *|
|*   |	   \		s = u		} Baryzentrische Koordinaten	     *|
|*   *---*---*		t = v		}				     *|
|* 1	 4     2							     *|
|*									     *|
|*	i | n(u, v)	| n_u(u, v)	| n_v(u, v)			     *|
|*	------------------------------------------------		     *|
|*	1 | r*(2*r-1)	| -4*r+1	| -4*r+1			     *|
|*	2 | s*(2*s-1)	|  4*s-1	|  0				     *|
|*	3 | t*(2*t-1)	|  0		|  4*t-1			     *|
|*	4 | 4*r*s	|  4*(r-s)	| -4*s				     *|
|*	5 | 4*s*t	|  4*t		|  4*s				     *|
|*	6 | 4*t*r	| -4*t		|  4*(r-t)			     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	6

static	TCount	BasisPlate6 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	r ,s ,t ;		/* Baryzentr. Koordinaten	     */
  TValue	r2,s2,t2;		/* Ausdruecke 2r-1 etc.		     */
  TValue	r4,s4,t4;		/* Ausdruecke 4r   etc.		     */
  TIndex	i;

  s  = local[X];	t  = local[Y];		r  = 1 - s - t;

  s2 = 2.0*s - 1.0;	t2 = 2.0*t - 1.0;	r2 = 2.0*r - 1.0;
  s4 = 4.0*s;		t4 = 4.0*t;		r4 = 4.0*r;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = r*r2;	shp_u[0] = -r4+1.0;	shp_v[0] = -r4+1.0;
  value[1] = s*s2;	shp_u[1] =  s4-1.0;	shp_v[1] =     0.0;
  value[2] = t*t2;	shp_u[2] =     0.0;	shp_v[2] =  t4-1.0;

  value[3] = r*s4;	shp_u[3] =  r4-s4;	shp_v[3] = -s4;
  value[4] = s*t4;	shp_u[4] =  t4;		shp_v[4] =  s4;
  value[5] = t*r4;	shp_u[5] = -t4;		shp_v[5] =  r4-t4;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 4-Knoten-Elementes in 2 Dimensionen   *|
|*---------------------------------------------------------------------------*|
|* 2	       1							     *|
|*   *-------*								     *|
|*   |	     |		up = (1+u) / 2		um = (1-u) / 2		     *|
|*   |	     |								     *|
|*   |	     |		vp = (1+v) / 2		vm = (1-v) / 2		     *|
|*   *-------*								     *|
|* 3	       4							     *|
|*									     *|
|*	i | n(u, v)		  | n_u(u, v)	     | n_v(u, v)	     *|
|*	---------------------------------------------------------------      *|
|*	1 | (1+u)*(1+v)/4 = up*vp |  (1+v)/4 =	vp/2 |	(1+u)/4 =  up/2      *|
|*	2 | (1-u)*(1+v)/4 = um*vp | -(1+v)/4 = -vp/2 |	(1-u)/4 =  um/2      *|
|*	3 | (1-u)*(1-v)/4 = um*vm | -(1-v)/4 = -vm/2 | -(1-u)/4 = -um/2      *|
|*	4 | (1+u)*(1-v)/4 = up*vm |  (1-v)/4 =	vm/2 | -(1+u)/4 = -up/2      *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	4

static	TCount	BasisPlate4 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u , v;			/* Lokale Koordinaten		     */
  TValue	up, vp;			/* Fuer (1+u)/2, (1+v)/2	     */
  TValue	um, vm;			/* Fuer (1-u)/2, (1-v)/2	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];

  up = (1+u)/2.0;	vp = (1+v)/2.0;
  um = (1-u)/2.0;	vm = (1-v)/2.0;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = up*vp;	shp_u[0] =  vp/2.0;	shp_v[0] =  up/2.0;
  value[1] = um*vp;	shp_u[1] = -vp/2.0;	shp_v[1] =  um/2.0;
  value[2] = um*vm;	shp_u[2] = -vm/2.0;	shp_v[2] = -um/2.0;
  value[3] = up*vm;	shp_u[3] =  vm/2.0;	shp_v[3] = -up/2.0;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 8-Knoten-Elementes in 2 Dimensionen   *|
|*---------------------------------------------------------------------------*|
|* 2	 5     1							     *|
|*   *---*---*								     *|
|*   |	     |		up = (1+u)/2	um = (1-u)/2	uq = 1-u2   uh = u/2 *|
|* 6 *	     * 8							     *|
|*   |	     |		vp = (1+v)/2	vm = (1-v)/2	vq = 1-v2   vh = v/2 *|
|*   *---*---*								     *|
|* 3	 7     4							     *|
|*									     *|
|*   i | n(u, v)                       | n_u(u, v)                           *|
|*   ----------------------------------------------------------------------  *|
|*   1 | (1+u) * (1+v) * ( u+v-1) / 4  | (2u+v) * (1+v ) / 4 = (u+v/2) * vp  *|
|*   2 | (1-u) * (1+v) * (-u+v-1) / 4  | (2u-v) * (1+v ) / 4 = (u-v/2) * vp  *|
|*   3 | (1-u) * (1-v) * (-u-v-1) / 4  | (2u+v) * (1-v ) / 4 = (u+v/2) * vm  *|
|*   4 | (1+u) * (1-v) * ( u-v-1) / 4  | (2u-v) * (1-v ) / 4 = (u-v/2) * vm  *|
|*                                                                           *|
|*   5 | (1-u2) * (1+v ) / 2 = uq * vp |-(2u  ) * (1+v ) / 2 = (- 2u ) * vp  *|
|*   6 | (1-u ) * (1-v2) / 2 = um * vq |-(1   ) * (1-v2) / 2 = (- 0.5) * vq  *|
|*   7 | (1-u2) * (1-v ) / 2 = uq * vm |-(2u  ) * (1-v ) / 2 = (- 2u ) * vm  *|
|*   8 | (1+u ) * (1-v2) / 2 = up * vq | (1   ) * (1-v2) / 2 = (  0.5) * vq  *|
|*                                                                           *|
\*****************************************************************************/

#undef	NODES
#define NODES	8

static	TCount	BasisPlate8 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v;			/* Lokale Koordinaten		     */
  TValue	up , vp ;		/* Fuer (1+u)/2, (1+v)/2	     */
  TValue	um , vm ;		/* Fuer (1-u)/2, (1-v)/2	     */
  TValue	uh , vh ;		/* Fuer    u /2,    v /2	     */
  TValue	uq , vq ;		/* Fuer (1-u2) , (1-v2)		     */
  TIndex	i;

  u  = local[X];	v  = local[Y];

  up = (1.0+u)/2.0;	vp = (1.0+v)/2.0;
  um = (1.0-u)/2.0;	vm = (1.0-v)/2.0;
  uh =	    u /2.0;	vh =	  v /2.0;
  uq = (1.0-u*u);	vq = (1.0-v*v);

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = up*vp*( u+v-1.0);	shp_u[0] = ( u+vh )*vp; shp_v[0] = up*( v+uh );
  value[1] = um*vp*(-u+v-1.0);	shp_u[1] = ( u-vh )*vp; shp_v[1] = um*( v-uh );
  value[2] = um*vm*(-u-v-1.0);	shp_u[2] = ( u+vh )*vm; shp_v[2] = um*( v+uh );
  value[3] = up*vm*( u-v-1.0);	shp_u[3] = ( u-vh )*vm; shp_v[3] = up*( v-uh );

  value[4] = uq*vp;		shp_u[4] = (-2.0*u)*vp; shp_v[4] = uq*( 0.5  );
  value[5] = um*vq;		shp_u[5] = (-0.5  )*vq; shp_v[5] = um*(-2.0*v);
  value[6] = uq*vm;		shp_u[6] = (-2.0*u)*vm; shp_v[6] = uq*(-0.5  );
  value[7] = up*vq;		shp_u[7] = ( 0.5  )*vq; shp_v[7] = up*(-2.0*v);

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 9-Knoten-Elementes in 2 Dimensionen   *|
|*---------------------------------------------------------------------------*|
|* 2	 5     1							     *|
|*   *---*---*								     *|
|*   |	     |		up = u(u+1) / 2     um = u(u-1) / 2	uq = 1-u2    *|
|* 6 *	 *   * 8							     *|
|*   |	9    |		vp = v(v+1) / 2     vm = v(v-1) / 2	vq = 1-v2    *|
|*   *---*---*								     *|
|* 3	 7     4							     *|
|*									     *|
|*   i | n(u, v)			|  n_u(u, v)	 |  n_v(u, v)	     *|
|*   ---------------------------------------------------------------------   *|
|*   1 | u(u+1) * v(v+1) / 4 = up * vp	|  (u+1/2) * vp  |  up *  (v+1/2)    *|
|*   2 | u(u-1) * v(v+1) / 4 = um * vp	|  (u-1/2) * vp  |  um *  (v+1/2)    *|
|*   3 | u(u-1) * v(v-1) / 4 = um * vm	|  (u-1/2) * vm  |  um *  (v-1/2)    *|
|*   4 | u(u+1) * v(v-1) / 4 = up * vm	|  (u+1/2) * vm  |  up *  (v-1/2)    *|
|*									     *|
|*   5 | (1-u2) * v(v+1) / 2 = uq * vp	| -(u*	2) * vp  |  uq * -(v+1/2)    *|
|*   6 | u(u-1) * (1-v2) / 2 = um * vq	|  (u-1/2) * vq  |  um *  (v*  2)    *|
|*   7 | (1-u2) * v(v-1) / 2 = uq * vm	| -(u*	2) * vm  |  uq * -(v-1/2)    *|
|*   8 | u(u+1) * (1-v2) / 2 = up * vq	|  (u+1/2) * vq  |  up *  (v*  2)    *|
|*									     *|
|*   9 | (1-u2) * (1-v2)     = uq * vq	| -(u*	2) * vq  |  uq * -(v*  2)    *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	9

static	TCount	BasisPlate9 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u , v;			/* Lokale Koordinaten		     */
  TValue	up, vp;			/* Fuer u(u+1)/2, v(v+1)/2	     */
  TValue	um, vm;			/* Fuer u(u-1)/2, v(v-1)/2	     */
  TValue	uq, vq;			/* Fuer (1-u2)	, (1-v2)	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];

  up = u*(u+1.0)/2.0;	vp = v*(v+1.0)/2.0;
  um = u*(u-1.0)/2.0;	vm = v*(v-1.0)/2.0;
  uq = (1.0-u*u);	vq = (1.0-v*v);

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = up*vp;	shp_u[0] =  (u+0.5)*vp;    shp_v[0] =  up*(v+0.5);
  value[1] = um*vp;	shp_u[1] =  (u-0.5)*vp;    shp_v[1] =  um*(v+0.5);
  value[2] = um*vm;	shp_u[2] =  (u-0.5)*vm;    shp_v[2] =  um*(v-0.5);
  value[3] = up*vm;	shp_u[3] =  (u+0.5)*vm;    shp_v[3] =  up*(v-0.5);

  value[4] = uq*vp;	shp_u[4] = -(u*2.0)*vp;    shp_v[4] =  uq*(v+0.5);
  value[5] = um*vq;	shp_u[5] =  (u-0.5)*vq;    shp_v[5] = -um*(v*2.0);
  value[6] = uq*vm;	shp_u[6] = -(u*2.0)*vm;    shp_v[6] =  uq*(v-0.5);
  value[7] = up*vq;	shp_u[7] =  (u+0.5)*vq;    shp_v[7] = -up*(v*2.0);

  value[8] = uq*vq;	shp_u[8] = -(u*2.0)*vq;    shp_v[8] = -uq*(v*2.0);

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisMapPlX	- Map-Funktionen fuer 2D infinite Elemente   *
 *		BasisInfPlX	- Formfunktionen fuer 2D infinite Elemente   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : local	  (i  ) - lokale  Position			     *
 *		inv	  (i  ) - inverse Jacobi-Matrix der Transformation   *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		shape	  (  o) - Ableitungen der Formfunktionen nach u, v   *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x, y   *
 *									     *
 * Return     : TCount		- Knotenzahl				     *
 *									     *
 * Revisions  : 21-02-97	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

/*
 * aus: Marques/Owen:
 *	Infinite elements in quasi-static materially nonlinear problems,
 *	Comp. Struct. 18 (1984), 739-751
 */

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 3-Knoten infiniten Elements in 2D     *|
|*---------------------------------------------------------------------------*|
|*									     *|
|* infty		- Doppelt infinites Element, quadratisch	     *|
|*   ^	  v								     *|
|*   |	  ^		- Richtungen mit unendlicher Ausdehnung: u,v	     *|
|*   |	  |		  (u=1 und v=1 entspr. den Linien im Unendlichen)    *|
|* 3 *	  +->u								     *|
|*   |			- Abklingverhalten: 1/r fuer r->infty		     *|
|*   |									     *|
|*   *----*--->infty	- Lokale Koordinaten: [-1,1]x[-1,1]		     *|
|* 1	  2								     *|
|*									     *|
|*	 Mapping functions		  Shape functions		     *|
|*	 (Geometrie-Abbildung)		  (Ansatz-Funktionen)		     *|
|*									     *|
|*   i | M(u, v)			| N(u, v)			     *|
|*   ----------------------------------------------------------------------  *|
|*   1 | [u*v+3*(-1-u-v)]/[(1-u)*(1-v)] | (1-u ) * (1-v ) * (-1-u-v) / 4     *|
|*   2 |      2*( 1+u  ) /[(1-u)*(1-v)] | (1-u2) * (1-v )	     / 2     *|
|*   3 |      2*( 1  +v) /[(1-u)*(1-v)] | (1-u ) * (1-v2)	     / 2     *|
|*									     *|
|* Anwendung:								     *|
|*									     *|
|* 1. MapPl3 + InfPl1: Geometrie quadratisch in u und v, Ansatz linear	     *|
|* 2. MapPl3 + InfPl3: Geometrie quadratisch in u und v, Ansatz ebenso	     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	3

static	TCount	BasisMapPl3(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v;			/* Lokale Koordinaten		     */
  TValue	up , vp;		/* Fuer 1+u  , 1+v		     */
  TValue	um , vm;		/* Fuer 1-u  , 1-v		     */
  TValue	d;			/* Nenner fuer Abklingverhalten      */
  TIndex	i;

  u   = local[X];	v  = local[Y];

  if (u >= 1.0)
  {
    Warning((TXT("BasisMapPl3: u>1 (infty) in infinite element")));
    local[X] = u = 0.99;
  }

  if (v >= 1.0)
  {
    Warning((TXT("BasisMapPl3: v>1 (infty) in infinite element")));
    local[Y] = v = 0.99;
  }

  up  = 1.0+u;		vp = 1.0+v;
  um  = 1.0-u;		vm = 1.0-v;

  /*____ Berechne Map-Funktionen und lokale Ableitungen _____________________*/

  d	   = um * vm;
  value[0] = (u*v + 3.0*(-1.0-u-v)) / d;
  value[1] =	    2.0*      up    / d;
  value[2] =	    2.0*	vp  / d;

  d	   = um*um * vm;
  shp_u[0] = -2.0 * (v+3.0) / d;
  shp_u[1] =  4.0	    / d;
  shp_u[2] =  2.0 *  vp     / d;

  d	   = um * vm*vm;
  shp_v[0] = -2.0 * (u+3.0) / d;
  shp_u[1] =  2.0 *  up     / d;
  shp_v[2] =  4.0	    / d;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

#undef	NODES
#define NODES	1

static	TCount	BasisInfPl1(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v;			/* Lokale Koordinaten		     */
  TValue	up , vp;		/* Fuer   (1+u)/2,  (1+v)/2	     */
  TValue	um , vm;		/* Fuer   (1-u)/2,  (1-v)/2	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];

  um = (1.0-u)/2.0;	vm  = (1.0-v)/2.0;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = um*vm;	shp_u[0] = -0.5*vm;		shp_v[0] = -0.5*um;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

#undef	NODES
#define NODES	3

static	TCount	BasisInfPl3(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v;			/* Lokale Koordinaten		     */
  TValue	um , vm ;		/* Fuer (1-u)/2, (1-v)/2	     */
  TValue	uh , vh ;		/* Fuer    u /2,    v /2	     */
  TValue	uq , vq ;		/* Fuer (1-u*u), (1-v*v)	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];

  um = (1.0-u)/2.0;	vm = (1.0-v)/2.0;
  uh =	    u /2.0;	vh =	  v /2.0;
  uq = (1.0-u*u);	vq = (1.0-v*v);

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = um*vm*(-1.0-u-v);	shp_u[0] = ( u+vh )*vm; shp_v[0] = um*( v+uh );
  value[1] = uq*vm;		shp_u[1] = (-2.0*u)*vm; shp_v[1] = uq*(-0.5  );
  value[2] = um*vq;		shp_u[2] = (-0.5  )*vq; shp_v[2] = um*(-2.0*v);

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 4-Knoten infiniten Elements in 2D     *|
|*---------------------------------------------------------------------------*|
|*									     *|
|* infty     infty	- Einfach infinites Element			     *|
|*   ^	  v    ^							     *|
|*   |	  ^    |	- Richtung mit unendlicher Ausdehnung: v	     *|
|*   |	  |    |	  (v=1 entspricht der Linie im Unendlichen)	     *|
|* 4 *	  +->u * 3							     *|
|*   |	       |	- Abklingverhalten: 1/r fuer r->infty		     *|
|*   |	       |							     *|
|*   *---------*	- Lokale Koordinaten: [-1,1]x[-1,1]		     *|
|* 1		 2							     *|
|*									     *|
|*	 Mapping functions		  Shape functions		     *|
|*	 (Geometrie-Abbildung)		  (Ansatz-Funktionen)		     *|
|*									     *|
|*   i | M(u, v)			| N(u, v)			     *|
|*   -------------------------------------------------------------------     *|
|*   1 |     (1-u ) * ( -v) / (1-v)	| (1-u ) * (v2-v) / 4		     *|
|*   2 |     (1+u ) * ( -v) / (1-v)	| (1+u ) * (v2-v) / 4		     *|
|*   3 | 1/2*(1+u ) * (1+v) / (1-v)	| (1+u ) * (1-v2) / 2		     *|
|*   4 | 1/2*(1-u ) * (1+v) / (1-v)	| (1-u ) * (1-v2) / 2		     *|
|*									     *|
|* Anwendung:								     *|
|*									     *|
|* 1. MapPl4 + InfPl2: Geometrie linear in u, quadr. in v, Ansatz linear     *|
|* 2. MapPl4 + InfPl4: Geometrie linear in u, quadr. in v, Ansatz ebenso     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	4

static	TCount	BasisMapPl4(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v;			/* Lokale Koordinaten		     */
  TValue	up , vp;		/* Fuer 1+u, 1+v		     */
  TValue	um , vm;		/* Fuer 1-u, 1-v		     */
  TValue	d  , d2;		/* Nenner fuer Abklingverhalten      */
  TIndex	i;

  u   = local[X];	v  = local[Y];

  if (v >= 1.0)
  {
    Warning((TXT("BasisMapPl4: v>1 (infty) in infinite element")));
    local[Y] = v = 0.99;
  }

  up  = 1.0+u;		vp = 1.0+v;
  um  = 1.0-u;		vm = 1.0-v;

  d   = vm;
  d2  = d*d;

  /*____ Berechne Map-Funktionen und lokale Ableitungen _____________________*/

  value[0] =  um * (-v)  /  d;
  value[1] =  up * (-v)  /  d;
  value[2] =  up * vp	 / (d*2.0);
  value[3] =  um * vp	 / (d*2.0);

  shp_u[0] =	     v	 /  d;
  shp_u[1] =	    -v	 /  d;
  shp_u[2] =	   vp	 / (d*2.0);
  shp_u[3] =	  -vp	 / (d*2.0);

  shp_v[0] = -um	 /  d2;
  shp_v[1] = -up	 /  d2;
  shp_v[2] =  up	 /  d2;
  shp_v[3] =  um	 /  d2;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

#undef	NODES
#define NODES	2

static	TCount	BasisInfPl2(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v;			/* Lokale Koordinaten		     */
  TValue	up , vp;		/* Fuer   (1+u)/2,  (1+v)/2	     */
  TValue	um , vm;		/* Fuer   (1-u)/2,  (1-v)/2	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];

  up = (1.0+u)/2.0;	vp  = (1.0+v)/2.0;
  um = (1.0-u)/2.0;	vm  = (1.0-v)/2.0;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = um*vm;	shp_u[0] = -0.5*vm;		shp_v[0] = -0.5*um;
  value[1] = up*vm;	shp_u[1] =  0.5*vm;		shp_v[1] = -0.5*up;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

#undef	NODES
#define NODES	4

static	TCount	BasisInfPl4(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v;			/* Lokale Koordinaten		     */
  TValue	up , vp;		/* Fuer   (1+u)/2,  (1+v)/2	     */
  TValue	um , vm;		/* Fuer   (1-u)/2,  (1-v)/2	     */
  TValue	     vq;		/* Fuer		    (1-v*v)	     */
  TValue	v2v, vh;		/* Fuer (v*v-v)/2, (2v-1)/2	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];

  up = (1.0+u	 )/2.0; vp  = (1.0+v	)/2.0;
  um = (1.0-u	 )/2.0; vm  = (1.0-v	)/2.0;
			vq  =  1.0-v*v;
			v2v = (v*v-v	)/2.0;
			vh  = (2.0*v-1.0)/2.0;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = um*v2v;	shp_u[0] = (-0.5  )*v2v;	shp_v[0] = um*vh;
  value[1] = up*v2v;	shp_u[1] = ( 0.5  )*v2v;	shp_v[1] = up*vh;
  value[2] = up*vq;	shp_u[2] = ( 0.5  )*vq;		shp_v[2] = up*(-2.0*v);
  value[3] = um*vq;	shp_u[3] = (-0.5  )*vq;		shp_v[3] = um*(-2.0*v);

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 5-Knoten infiniten Elements in 2D     *|
|*---------------------------------------------------------------------------*|
|*									     *|
|* infty     infty	- Einfach infinites Element, quadratisch	     *|
|*   ^	  v    ^							     *|
|*   |	  ^    |	- Richtung mit unendlicher Ausdehnung: v	     *|
|*   |	  |    |	  (v=1 entspricht der Linie im Unendlichen)	     *|
|* 4 *	  +->u * 3							     *|
|*   |	       |	- Abklingverhalten: 1/r fuer r->infty		     *|
|*   |	       |							     *|
|*   *----*----*	- Lokale Koordinaten: [-1,1]x[-1,1]		     *|
|* 1	  5	 2							     *|
|*									     *|
|*	 Mapping functions		  Shape functions		     *|
|*	 (Geometrie-Abbildung)		  (Ansatz-Funktionen)		     *|
|*									     *|
|*   i | M(u, v)			| N(u, v)			     *|
|*   -------------------------------------------------------------------     *|
|*   1 |     (1-u ) * (-1-u-v) / (1-v)	| (1-u ) * (1-v ) * (-1-u-v) / 4     *|
|*   2 |     (1+u ) * (-1+u-v) / (1-v)	| (1+u ) * (1-v ) * (-1-u-v) / 4     *|
|*									     *|
|*   3 | 1/2*(1+u ) * (   1+v) / (1-v)	| (1+u ) * (1-v2)	     / 2     *|
|*   4 | 1/2*(1-u ) * (   1+v) / (1-v)	| (1-u ) * (1-v2)	     / 2     *|
|*   5 |   2*(1-u2)	       / (1-v)	| (1-u2) * (1-v )	     / 2     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	5

static	TCount	BasisMapPl5(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v;			/* Lokale Koordinaten		     */
  TValue	up , vp;		/* Fuer 1+u  , 1+v		     */
  TValue	um , vm;		/* Fuer 1-u  , 1-v		     */
  TValue	uq , vq;		/* Fuer 1-u*u, 1-v*v		     */
  TValue	upv, umv;		/* Fuer 1+u+v, 1-u+v		     */
  TValue	d  , d2;		/* Nenner fuer Abklingverhalten      */
  TIndex	i;

  u   = local[X];	v  = local[Y];

  if (v >= 1.0)
  {
    Warning((TXT("BasisMapPl5: v>1 (infty) in infinite element")));
    local[Y] = v = 0.99;
  }

  up  = 1.0+u;		vp = 1.0+v;
  um  = 1.0-u;		vm = 1.0-v;
  uq  = 1.0-u*u;	vq = 1.0-v*v;
  upv = up+v;
  umv = um+v;

  d   = vm;
  d2  = d*d;

  /*____ Berechne Map-Funktionen und lokale Ableitungen _____________________*/

  value[0] = -um * upv	 /  d;
  value[1] = -up * umv	 /  d;
  value[2] =  up * vp	 / (d*2.0);
  value[3] =  um * vp	 / (d*2.0);
  value[4] = 2.0 * uq	 /  d;

  shp_u[0] =  (2.0*u+v)  /  d;
  shp_u[1] =  (2.0*u-v)  /  d;
  shp_u[2] =	   vp	 / (d*2.0);
  shp_u[3] =	  -vp	 / (d*2.0);
  shp_u[4] =  -4.0*u	 /  d;

  shp_v[0] = (-2.0-u)*um /  d2;
  shp_v[1] = (-2.0+u)*up /  d2;
  shp_v[2] =	   up	 /  d2;
  shp_v[3] =	   um	 /  d2;
  shp_v[4] =   2.0   *uq /  d2;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

static	TCount	BasisInfPl5(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v;			/* Lokale Koordinaten		     */
  TValue	up , vp ;		/* Fuer (1+u)/2, (1+v)/2	     */
  TValue	um , vm ;		/* Fuer (1-u)/2, (1-v)/2	     */
  TValue	uh , vh ;		/* Fuer    u /2,    v /2	     */
  TValue	uq , vq ;		/* Fuer (1-u*u), (1-v*v)	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];

  up = (1.0+u)/2.0;	vp = (1.0+v)/2.0;
  um = (1.0-u)/2.0;	vm = (1.0-v)/2.0;
  uh =	    u /2.0;	vh =	  v /2.0;
  uq = (1.0-u*u);	vq = (1.0-v*v);

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = um*vm*(-1.0-u-v);	shp_u[0] = ( u+vh )*vm; shp_v[0] = um*( v+uh );
  value[1] = up*vm*(-1.0+u-v);	shp_u[1] = ( u-vh )*vm; shp_v[1] = up*( v-uh );

  value[2] = up*vq;		shp_u[2] = ( 0.5  )*vq; shp_v[2] = up*(-2.0*v);
  value[3] = um*vq;		shp_u[3] = (-0.5  )*vq; shp_v[3] = um*(-2.0*v);
  value[4] = uq*vm;		shp_u[4] = (-2.0*u)*vm; shp_v[4] = uq*(-0.5  );

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 8-Knoten infiniten Elements in 3D    *|
|*---------------------------------------------------------------------------*|
|*     inf         inf                                                         *|
|*       ^          ^					     *|
|* inf   8     inf  7    - Einfach infinites Element, linear	     *|
|*   ^   | w    ^   |						     *|
|*   |   | ^ v  |   |    - Richtung mit unendlicher Ausdehnung: w	     *|
|*   |   4 |/   |   3    (w=1 entspricht der Linie im Unendlichen)	     *|
|*   5  /  +->u 6  / 							     *|
|*   | /        | /	    - Abklingverhalten: 1/r fuer r->infty		     *|
|*   |/         |/                                                           *|
|*   1----------2	    - Lokale Koordinaten: u=[-1,1], v=[-1,1], w=[-1,1]          *|
|*   	   							     *|
|*									     *|
|* 	cf. Marquest & Owen, 1983											     *|
\*****************************************************************************/

#undef	NODES
#define NODES	8

static	TCount	BasisMapBr8(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v,  w;			/* Lokale Koordinaten		     */
  TValue	up , vp, wp;		/* Fuer 1+u  , 1+v		     */
  TValue	um , vm, wm;		/* Fuer 1-u  , 1-v		     */
  TValue	uq , vq, wq;		/* Fuer 1-u*u, 1-v*v		     */
  TValue	d2;		        /* Nenner fuer Abklingverhalten      */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];

  if (w >= 1.0)
  {
    Warning((TXT("BasisMapPl12: w>1 (infty) in infinite element")));
    local[Y] = w = 0.99;
  }
  
  /* Teilausdruecke berechnen */
  up = (1.0+u);	vp = (1.0+v);	wp = (1.0+w);
  um = (1.0-u);	vm = (1.0-v);	wm = (1.0-w);

  uq = (1.0-u*u);	vq = (1.0-v*v);		wq = (1.0-w*w);
  d2  = wm*wm;
  
  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/
  
  /* Eckknoten Grundflaeche */
  value[ 0] = um*vm*(-w)/(2*wm);    //shp_u[ 0] = vm*w/(2*wm);
  value[ 1] = up*vm*(-w)/(2*wm);    //shp_u[ 1] = -vm*w/(2*wm);
  value[ 2] = up*vp*(-w)/(2*wm);    //shp_u[ 2] = vm*w/(2*wm);
  value[ 3] = um*vp*(-w)/(2*wm);    //shp_u[ 3] = -vm*w/(2*wm);

//  shp_v[ 0] = um*w/(2*wm);    shp_w[ 0] = -um*vm/(2*d2);
//  shp_v[ 1] = -up*w/(2*wm);   shp_w[ 1] =  up*vm/(2*d2);
//  shp_v[ 2] = up*w/(2*wm);    shp_w[ 2] = -up*vp/(2*d2);
//  shp_v[ 3] = -um*w/(2*wm);   shp_w[ 3] =  um*vp/(2*d2);

  /* Eckknoten Flaeche im Unendlichen */

  value[4]  = um*vm*wp/(4*wm);  //shp_u[8] = -vm*wp/(4*wm);
  value[5]  = up*vm*wp/(4*wm);  //shp_u[9] =  vm*wp/(4*wm);
  value[6] = up*vp*wp/(4*wm);  //shp_u[10] =-vp*wp/(4*wm);
  value[7] = um*vp*wp/(4*wm);  //shp_u[11] = vp*wp/(4*wm);  

//  shp_v[8] = -um*wp/(4*wm);     shp_w[8] = um*vm*(2*d2);
//  shp_v[9] =  up*wp/(4*wm);     shp_w[9] = -up*vm*(2*d2);
//  shp_v[10] =-up*wp/(4*wm);     shp_w[10] = up*vp*(-2.0*d2);
//  shp_v[11] = um*wp/(4*wm);     shp_w[11] = um*vp*(-2.0*d2);
shp_u[0] = 0.50e0 * (-0.1e1 + v) * w / (-0.1e1 + w);
shp_u[1] = -0.50e0 * (-0.1e1 + v) * w / (-0.1e1 + w);
shp_u[2] = 0.50e0 * (0.1e1 + v) * w / (-0.1e1 + w);
shp_u[3] = -0.50e0 * (0.1e1 + v) * w / (-0.1e1 + w);
shp_u[4] = -0.25e0 * (-0.1e1 + v) * (0.1e1 + w) / (-0.1e1 + w);
shp_u[5] = 0.25e0 * (-0.1e1 + v) * (0.1e1 + w) / (-0.1e1 + w);
shp_u[6] = -0.25e0 * (0.1e1 + v) * (0.1e1 + w) / (-0.1e1 + w);
shp_u[7] = 0.25e0 * (0.1e1 + v) * (0.1e1 + w) / (-0.1e1 + w);

shp_v[0] = 0.50e0 * (-0.1e1 + u) * w / (-0.1e1 + w);
shp_v[1] = -0.50e0 * (0.1e1 + u) * w / (-0.1e1 + w);
shp_v[2] = 0.50e0 * (0.1e1 + u) * w / (-0.1e1 + w);
shp_v[3] = -0.50e0 * (-0.1e1 + u) * w / (-0.1e1 + w);
shp_v[4] = -0.25e0 * (-0.1e1 + u) * (0.1e1 + w) / (-0.1e1 + w);
shp_v[5] = 0.25e0 * (0.1e1 + u) * (0.1e1 + w) / (-0.1e1 + w);
shp_v[6] = -0.25e0 * (0.1e1 + u) * (0.1e1 + w) / (-0.1e1 + w);
shp_v[7] = 0.25e0 * (-0.1e1 + u) * (0.1e1 + w) / (-0.1e1 + w);

shp_w[0] = -0.50e0 * (-0.1e1 + u) * (-0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[1] = 0.50e0 * (0.1e1 + u) * (-0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[2] = -0.50e0 * (0.1e1 + u) * (0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[3] = 0.50e0 * (-0.1e1 + u) * (0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[4] = 0.50e0 * (-0.1e1 + u) * (-0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[5] = -0.50e0 * (0.1e1 + u) * (-0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[6] = 0.50e0 * (0.1e1 + u) * (0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[7] = -0.50e0 * (-0.1e1 + u) * (0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] = shp_u[i];
    shape[i][Y] = shp_v[i];
    shape[i][Z] = shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

static	TCount	BasisInfBr8(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach v		     */

  TValue	u  , v, w;			/* Lokale Koordinaten		     */
  TValue	up , vp , wp;		/* Fuer (1+u)/2, (1+v)/2	     */
  TValue	um , vm , wm;		/* Fuer (1-u)/2, (1-v)/2	     */
  TValue	uh , vh , wh;		/* Fuer    u /2,    v /2	     */
  TValue	uq , vq , wq;		/* Fuer (1-u*u), (1-v*v)	     */
  TValue   ww;                 /* Fuer w*w */

  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];
  
  /* Teilausdruecke berechnen */
  up = (1.0+u)/2.0;	vp = (1.0+v)/2.0;	wp = (1.0+w)/2.0;
  um = (1.0-u)/2.0;	vm = (1.0-v)/2.0;	wm = (1.0-w)/2.0;
  uh =	    u /2.0;	vh =	  v /2.0;	wh =	  w /2.0;
  uq = (1.0-u*u);	vq = (1.0-v*v);		wq = (1.0-w*w);
  ww = w*w;
  
  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/
  
  value[ 0] = um*vm*(ww-w)/2;
  value[ 1] = up*vm*(ww-w)/2;
  value[ 2] = up*vp*(ww-w)/2;
  value[ 3] = um*vp*(ww-w)/2;

  value[ 4] = um*vm*wq;
  value[ 5] = up*vm*wq;
  value[ 6] = up*vp*wq;
  value[ 7] = um*vp*wq;
#ifdef NEVER
  /* Eckknoten Grundflaeche */
  value[ 0] = um*vm*wm*wh;    // shp_u[ 0] = (u+vh+wh+0.5)*vm*wm;
  value[ 1] = up*vm*wm*wh;    // shp_u[ 1] = (u-vh-wh-0.5)*vm*wm; 
  value[ 2] = up*vp*wm*wh;    // shp_u[ 2] = (u+vh-wh-0.5)*vp*wm; 
  value[ 3] = um*vp*wm*wh;    // shp_u[ 3] = (u-vh+wh+0.5)*vp*wm;  

  // shp_v[ 0] = um*(v+uh+wh+0.5)*wm;      shp_w[ 0] = um*vm*(w+uh+vh+0.5);
  // shp_v[ 1] = up*(v-uh+wh+0.5)*wm;      shp_w[ 1] = up*vm*(w-uh+vh+0.5);
  // shp_v[ 2] = up*(v+uh-wh-0.5)*wm;      shp_w[ 2] = up*vp*(w-uh-vh+0.5);
  // shp_v[ 3] = um*(v-uh-wh-0.5)*wm;      shp_w[ 3] = um*vp*(w+uh-vh+0.5);  

  /* Eckknoten Flaeche im Unendlichen */
  value[4] = um*vm*wq;        // shp_u[8] = (-0.5  )*vm*wq;
  value[5] = up*vm*wq;        // shp_u[9] = ( 0.5  )*vm*wq;
  value[6] = up*vp*wq;       // shp_u[10] = ( 0.5  )*vp*wq;
  value[7] = um*vp*wq;       // shp_u[11] = (-0.5  )*vp*wq;

  // shp_v[8] = um*(-0.5	)*wq;  shp_w[8] = um*vm*(-2.0*w);
  // shp_v[9] = up*(-0.5	)*wq;  shp_w[9] = up*vm*(-2.0*w);
  // shp_v[10] = up*( 0.5	)*wq;  shp_w[10] = up*vp*(-2.0*w);
  // shp_v[11] = um*( 0.5	)*wq;  shp_w[11] = um*vp*(-2.0*w);
#endif
shp_u[0] = 0.125e0 * (-0.1e1 + v) * w * (w - 0.1e1);
shp_u[1] = -0.125e0 * (-0.1e1 + v) * w * (w - 0.1e1);
shp_u[2] = 0.125e0 * (0.1e1 + v) * w * (w - 0.1e1);
shp_u[3] = -0.125e0 * (0.1e1 + v) * w * (w - 0.1e1);
shp_u[4] = -0.250e0 * (-0.1e1 + v) * (-0.1e1 + w * w);
shp_u[5] = 0.250e0 * (-0.1e1 + v) * (-0.1e1 + w * w);
shp_u[6] = -0.250e0 * (0.1e1 + v) * (-0.1e1 + w * w);
shp_u[7] = 0.250e0 * (0.1e1 + v) * (-0.1e1 + w * w);

shp_v[0] = 0.125e0 * (-0.1e1 + u) * w * (w - 0.1e1);
shp_v[1] = -0.125e0 * (0.1e1 + u) * w * (w - 0.1e1);
shp_v[2] = 0.125e0 * (0.1e1 + u) * w * (w - 0.1e1);
shp_v[3] = -0.125e0 * (-0.1e1 + u) * w * (w - 0.1e1);
shp_v[4] = -0.250e0 * (-0.1e1 + u) * (-0.1e1 + w * w);
shp_v[5] = 0.250e0 * (0.1e1 + u) * (-0.1e1 + w * w);
shp_v[6] = -0.250e0 * (0.1e1 + u) * (-0.1e1 + w * w);
shp_v[7] = 0.250e0 * (-0.1e1 + u) * (-0.1e1 + w * w);

shp_w[0] = 0.125e0 * (-0.1e1 + u) * (-0.1e1 + v) * (0.2e1 * w - 0.1e1);
shp_w[1] = -0.125e0 * (0.1e1 + u) * (-0.1e1 + v) * (0.2e1 * w - 0.1e1);
shp_w[2] = 0.125e0 * (0.1e1 + u) * (0.1e1 + v) * (0.2e1 * w - 0.1e1);
shp_w[3] = -0.125e0 * (-0.1e1 + u) * (0.1e1 + v) * (0.2e1 * w - 0.1e1);
shp_w[4] = -0.500e0 * (-0.1e1 + u) * (-0.1e1 + v) * w;
shp_w[5] = 0.500e0 * (0.1e1 + u) * (-0.1e1 + v) * w;
shp_w[6] = -0.500e0 * (0.1e1 + u) * (0.1e1 + v) * w;
shp_w[7] = 0.500e0 * (-0.1e1 + u) * (0.1e1 + v) * w;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}
//--------------------------

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 12-Knoten infiniten Elements in 3D    *|
|*---------------------------------------------------------------------------*|
|*     inf        inf                                                         *|
|*       ^          ^					     *|
|* inf   |     inf  |    - Einfach infinites Element, quadratisch	     *|
|*   ^   |  w    ^  |						     *|
|*   |   |  ^  v | |    - Richtung mit unendlicher Ausdehnung: w	     *|
|*   |   *  |/   | |    (w=1 entspricht der Linie im Unendlichen)	     *|
|*    
|* 4 *  /  +->u * / 							     *|
|*   | *       | 3	    - Abklingverhalten: 1/r fuer r->infty		     *|
|*   |/        |/                                                           *|
|*   1----*----2	    - Lokale Koordinaten: u=[-1,1], v=[-1,1], w=[-1,1]          *|
|*  1	  5	   2							     *|
|*									     *|
|* 	cf. Marquest & Owen, 1983											     *|
\*****************************************************************************/

#undef	NODES
#define NODES	12

static	TCount	BasisMapBr12(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach v		     */
  TValue	u  , v,  w;			/* Lokale Koordinaten		     */
  TValue	up , vp, wp;		/* Fuer 1+u  , 1+v		     */
  TValue	um , vm, wm;		/* Fuer 1-u  , 1-v		     */
  TValue	uq , vq, wq;		/* Fuer 1-u*u, 1-v*v		     */
  TValue	d2;		        /* Nenner fuer Abklingverhalten      */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];

  if (w >= 1.0)
  {
    Warning((TXT("BasisMapPl12: w>1 (infty) in infinite element")));
    local[Y] = w = 0.99;
  }
  
  /* Teilausdruecke berechnen */
  up = (1.0+u);	vp = (1.0+v);	wp = (1.0+w);
  um = (1.0-u);	vm = (1.0-v);	wm = (1.0-w);

  uq = (1.0-u*u);	vq = (1.0-v*v);		wq = (1.0-w*w);
  d2  = wm*wm;
  
  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/
  
  /* Eckknoten Grundflaeche */
  value[ 0] = um*vm*(-u-v-w-2.0)/(2*wm);    //shp_u[ 0] = (2*u+v+w+1.0)*vm/(2*wm);
  value[ 1] = up*vm*( u-v-w-2.0)/(2*wm);    //shp_u[ 1] = (2*u-v-w-1.0)*vm/(2*wm);
  value[ 2] = up*vp*( u+v-w-2.0)/(2*wm);    //shp_u[ 2] = (2*u+v-w-1.0)*vp/(2*wm);
  value[ 3] = um*vp*(-u+v-w-2.0)/(2*wm);    //shp_u[ 3] = (2*u-v+w+1.0)*vp/(2*wm);

  //shp_v[ 0] = ( u+2*v+w+1.0)*um/(2*wm);     shp_w[ 0] = -um*vm*(u+v+3.0)/(2*d2);
  //shp_v[ 1] = ( u-2*v-w-1.0)*up/(2*wm);     shp_w[ 1] =  up*vm*(u-v-3.0)/(2*d2);
  //shp_v[ 2] = ( u+2*v-w+1.0)*up/(2*wm);     shp_w[ 2] =  up*vp*(u+v-3.0)/(2*d2);
  //shp_v[ 3] = (-u+2*v-w-1.0)*um/(2*wm);     shp_w[ 3] = -um*vp*(u-v+3.0)/(2*d2);  

  /* Eckknoten Flaeche im Unendlichen */
  value[4]  = um*vm*wp/(4*wm);  //shp_u[8] = -vm*wp/(4*wm);
  value[5]  = up*vm*wp/(4*wm);  //shp_u[9] =  vm*wp/(4*wm);
  value[6] = up*vp*wp/(4*wm);  //shp_u[10] = vp*wp/(4*wm);
  value[7] = um*vp*wp/(4*wm);  //shp_u[11] =-vp*wp/(4*wm);

  //shp_v[8] = -um*wp/wm;         shp_w[8] = um*vm*(2*d2);
  //shp_v[9] = -up*wp/wm;         shp_w[9] = up*vm*(2*d2);
  //shp_v[10] = up*wp/wm;        shp_w[10] = up*vp*(-2.0*d2);
  //shp_v[11] = um*wp/wm;        shp_w[11] = um*vp*(-2.0*d2);

  /* Mittelknoten Grundflaeche */
  value[8] = uq*vm/wm;         //shp_u[4] = (-2.0*u)*vm/wm;
  value[9] = up*vq/wm;         //shp_u[5] = vq/wm;
  value[10] = uq*vp/wm;         //shp_u[6] = (-2.0*u)*vp/wm;
  value[11] = um*vq/wm;         //shp_u[7] = -vq/wm;

  //shp_v[4] = -uq/wm;           shp_w[4] = uq*vm/d2;
  //shp_v[5] = up*(-2.0*v)/wm;   shp_w[5] = -up*vq/d2;
  //shp_v[6] = uq/wm;            shp_w[6] = uq*vp/d2;
  //shp_v[7] = um*(-2.0*v)/wm;   shp_w[7] = um*vq/d2;

shp_u[0] = 0.50e0 * (-0.1e1 + v) * (0.2e1 * u + v + w + 0.1e1) / (-0.1e1 + w);
shp_u[1] = 0.50e0 * (-0.1e1 + v) * (0.2e1 * u - 0.1e1 * v - 0.1e1 * w - 0.1e1) / (-0.1e1 + w);
shp_u[2] = -0.50e0 * (0.1e1 + v) * (0.2e1 * u + v - 0.1e1 * w - 0.1e1) / (-0.1e1 + w);
shp_u[3] = -0.50e0 * (0.1e1 + v) * (0.2e1 * u - 0.1e1 * v + w + 0.1e1) / (-0.1e1 + w);
shp_u[4] = -0.25e0 * (-0.1e1 + v) * (0.1e1 + w) / (-0.1e1 + w);
shp_u[5] = 0.25e0 * (-0.1e1 + v) * (0.1e1 + w) / (-0.1e1 + w);
shp_u[6] = -0.25e0 * (0.1e1 + v) * (0.1e1 + w) / (-0.1e1 + w);
shp_u[7] = 0.25e0 * (0.1e1 + v) * (0.1e1 + w) / (-0.1e1 + w);
shp_u[8] = -0.2e1 * u * (-0.1e1 + v) / (-0.1e1 + w);
shp_u[9] = (-0.1e1 + v * v) / (-0.1e1 + w);
shp_u[10] = 0.2e1 * u * (0.1e1 + v) / (-0.1e1 + w);
shp_u[11] = -0.1e1 * (-0.1e1 + v * v) / (-0.1e1 + w);


shp_v[0] = 0.50e0 * (-0.1e1 + u) * (u + 0.2e1 * v + w + 0.1e1) / (-0.1e1 + w);
shp_v[1] = 0.50e0 * (0.1e1 + u) * (u - 0.2e1 * v - 0.1e1 * w - 0.1e1) / (-0.1e1 + w);
shp_v[2] = -0.50e0 * (0.1e1 + u) * (u + 0.2e1 * v - 0.1e1 * w - 0.1e1) / (-0.1e1 + w);
shp_v[3] = -0.50e0 * (-0.1e1 + u) * (u - 0.2e1 * v + w + 0.1e1) / (-0.1e1 + w);
shp_v[4] = -0.25e0 * (-0.1e1 + u) * (0.1e1 + w) / (-0.1e1 + w);
shp_v[5] = 0.25e0 * (0.1e1 + u) * (0.1e1 + w) / (-0.1e1 + w);
shp_v[6] = -0.25e0 * (0.1e1 + u) * (0.1e1 + w) / (-0.1e1 + w);
shp_v[7] = 0.25e0 * (-0.1e1 + u) * (0.1e1 + w) / (-0.1e1 + w);
shp_v[8] = -0.1e1 * (-0.1e1 + u * u) / (-0.1e1 + w);
shp_v[9] = 0.2e1 * (0.1e1 + u) * v / (-0.1e1 + w);
shp_v[10] = (-0.1e1 + u * u) / (-0.1e1 + w);
shp_v[11] = -0.2e1 * (-0.1e1 + u) * v / (-0.1e1 + w);

shp_w[0] = -0.50e0 * (-0.1e1 + u) * (-0.1e1 + v) * (0.3e1 + u + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[1] = -0.50e0 * (0.1e1 + u) * (-0.1e1 + v) * (-0.3e1 + u - 0.1e1 * v) * pow(-0.1e1 + w, -0.2e1);
shp_w[2] = 0.50e0 * (0.1e1 + u) * (0.1e1 + v) * (-0.3e1 + u + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[3] = 0.50e0 * (-0.1e1 + u) * (0.1e1 + v) * (0.3e1 + u - 0.1e1 * v) * pow(-0.1e1 + w, -0.2e1);
shp_w[4] = 0.50e0 * (-0.1e1 + u) * (-0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[5] = -0.50e0 * (0.1e1 + u) * (-0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[6] = 0.50e0 * (0.1e1 + u) * (0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[7] = -0.50e0 * (-0.1e1 + u) * (0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[8] = (-0.1e1 + u * u) * (-0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[9] = -0.1e1 * (0.1e1 + u) * (-0.1e1 + v * v) * pow(-0.1e1 + w, -0.2e1);
shp_w[10] = -0.1e1 * (-0.1e1 + u * u) * (0.1e1 + v) * pow(-0.1e1 + w, -0.2e1);
shp_w[11] = (-0.1e1 + u) * (-0.1e1 + v * v) * pow(-0.1e1 + w, -0.2e1);

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] = shp_u[i];
    shape[i][Y] = shp_v[i];
    shape[i][Z] = shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

static	TCount	BasisInfBr12(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach v		     */

  TValue	u  , v, w;			/* Lokale Koordinaten		     */
  TValue	up , vp , wp;		/* Fuer (1+u)/2, (1+v)/2	     */
  TValue	um , vm , wm;		/* Fuer (1-u)/2, (1-v)/2	     */
  TValue	uh , vh , wh;		/* Fuer    u /2,    v /2	     */
  TValue	uq , vq , wq;		/* Fuer (1-u*u), (1-v*v)	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];
  
  /* Teilausdruecke berechnen */
  up = (1.0+u)/2.0;	vp = (1.0+v)/2.0;	wp = (1.0+w)/2.0;
  um = (1.0-u)/2.0;	vm = (1.0-v)/2.0;	wm = (1.0-w)/2.0;
  uh =	    u /2.0;	vh =	  v /2.0;	wh =	  w /2.0;
  uq = (1.0-u*u);	vq = (1.0-v*v);		wq = (1.0-w*w);

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/
  
  /* Eckknoten Grundflaeche */
  value[ 0] = um*vm*wm*(-u-v-w-2.0);    //shp_u[ 0] = (u+vh+wh+0.5)*vm*wm;
  value[ 1] = up*vm*wm*( u-v-w-2.0);    //shp_u[ 1] = (u-vh-wh-0.5)*vm*wm; 
  value[ 2] = up*vp*wm*( u+v-w-2.0);    //shp_u[ 2] = (u+vh-wh-0.5)*vp*wm; 
  value[ 3] = um*vp*wm*(-u+v-w-2.0);    //shp_u[ 3] = (u-vh+wh+0.5)*vp*wm;  

  //shp_v[ 0] = um*(v+uh+wh+0.5)*wm;      shp_w[ 0] = um*vm*(w+uh+vh+0.5);
  //shp_v[ 1] = up*(v-uh+wh+0.5)*wm;      shp_w[ 1] = up*vm*(w-uh+vh+0.5);
  //shp_v[ 2] = up*(v+uh-wh-0.5)*wm;      shp_w[ 2] = up*vp*(w-uh-vh+0.5);
  //shp_v[ 3] = um*(v-uh-wh-0.5)*wm;      shp_w[ 3] = um*vp*(w+uh-vh+0.5);  

  /* Eckknoten Flaeche im Unendlichen */
  value[4] = um*vm*wq;         //shp_u[8] = (-0.5  )*vm*wq;
  value[5] = up*vm*wq;         //shp_u[9] = ( 0.5  )*vm*wq;
  value[6] = up*vp*wq;        //shp_u[10] = ( 0.5  )*vp*wq;
  value[7] = um*vp*wq;        //shp_u[11] = (-0.5  )*vp*wq;

  //shp_v[8] = um*(-0.5	)*wq;  shp_w[8] = um*vm*(-2.0*w);
  //shp_v[9] = up*(-0.5	)*wq;  shp_w[9] = up*vm*(-2.0*w);
  //shp_v[10] = up*( 0.5	)*wq;  shp_w[10] = up*vp*(-2.0*w);
  //shp_v[11] = um*( 0.5	)*wq;  shp_w[11] = um*vp*(-2.0*w);

  /* Mittelknoten Grundflaeche */
  value[8] = uq*vm*wm;         //shp_u[4] = (-2.0*u)*vm*wm;
  value[9] = up*vq*wm;         //shp_u[5] = ( 0.5  )*vq*wm;
  value[10] = uq*vp*wm;         //shp_u[6] = (-2.0*u)*vp*wm;
  value[11] = um*vq*wm;         //shp_u[7] = (-0.5  )*vq*wm;

  //shp_v[4] = uq*(-0.5	)*wm;  shp_w[4] = uq*vm*(-0.5  );
  //shp_v[5] = up*(-2.0*v)*wm;   shp_w[5] = up*vq*(-0.5  );
  //shp_v[6] = uq*( 0.5	)*wm;  shp_w[6] = uq*vp*(-0.5  );
  //shp_v[7] = um*(-2.0*v)*wm;   shp_w[7] = um*vq*(-0.5  );

shp_u[0] = 0.25e0 * u + 0.12e0 - 0.25e0 * w * u - 0.12e0 * w * w - 0.25e0 * v * u - 0.12e0 * v * v + 0.25e0 * v * w * u + 0.12e0 * v * v * w + 0.12e0 * v * w * w - 0.12e0 * v * w;
shp_u[1] = 0.25e0 * u - 0.12e0 - 0.25e0 * w * u + 0.12e0 * w * w - 0.25e0 * v * u + 0.12e0 * v * v + 0.25e0 * v * w * u - 0.12e0 * v * v * w - 0.12e0 * v * w * w + 0.12e0 * v * w;
shp_u[2] = 0.25e0 * u - 0.12e0 - 0.25e0 * w * u + 0.12e0 * w * w + 0.25e0 * v * u + 0.12e0 * v * v - 0.25e0 * v * w * u - 0.12e0 * v * v * w + 0.12e0 * v * w * w - 0.12e0 * v * w;
shp_u[3] = 0.25e0 * u + 0.12e0 - 0.25e0 * w * u - 0.12e0 * w * w + 0.25e0 * v * u - 0.12e0 * v * v - 0.25e0 * v * w * u + 0.12e0 * v * v * w - 0.12e0 * v * w * w + 0.12e0 * v * w;
shp_u[4] = -0.25e0 * (-0.1e1 + v) * (-0.1e1 + w * w);
shp_u[5] = 0.25e0 * (-0.1e1 + v) * (-0.1e1 + w * w);
shp_u[6] = -0.25e0 * (0.1e1 + v) * (-0.1e1 + w * w);
shp_u[7] = 0.25e0 * (0.1e1 + v) * (-0.1e1 + w * w);
shp_u[8] = -0.50e0 * u * (-0.1e1 + v) * (-0.1e1 + w);
shp_u[9] = 0.25e0 * (-0.1e1 + v * v) * (-0.1e1 + w);
shp_u[10] = 0.50e0 * u * (0.1e1 + v) * (-0.1e1 + w);
shp_u[11] = -0.25e0 * (-0.1e1 + v * v) * (-0.1e1 + w);

shp_v[0] = 0.25e0 * v + 0.12e0 - 0.25e0 * v * w - 0.12e0 * w * w - 0.12e0 * u * u - 0.25e0 * v * u + 0.12e0 * w * u * u + 0.25e0 * v * w * u + 0.12e0 * w * w * u - 0.12e0 * w * u;
shp_v[1] = 0.25e0 * v + 0.12e0 - 0.25e0 * v * w - 0.12e0 * w * w - 0.12e0 * u * u + 0.25e0 * v * u + 0.12e0 * w * u * u - 0.25e0 * v * w * u - 0.12e0 * w * w * u + 0.12e0 * w * u;
shp_v[2] = 0.25e0 * v - 0.12e0 - 0.25e0 * v * w + 0.12e0 * w * w + 0.12e0 * u * u + 0.25e0 * v * u - 0.12e0 * w * u * u - 0.25e0 * v * w * u + 0.12e0 * w * w * u - 0.12e0 * w * u;
shp_v[3] = 0.25e0 * v - 0.12e0 - 0.25e0 * v * w + 0.12e0 * w * w + 0.12e0 * u * u - 0.25e0 * v * u - 0.12e0 * w * u * u + 0.25e0 * v * w * u - 0.12e0 * w * w * u + 0.12e0 * w * u;
shp_v[4] = -0.25e0 * (-0.1e1 + u) * (-0.1e1 + w * w);
shp_v[5] = 0.25e0 * (0.1e1 + u) * (-0.1e1 + w * w);
shp_v[6] = -0.25e0 * (0.1e1 + u) * (-0.1e1 + w * w);
shp_v[7] = 0.25e0 * (-0.1e1 + u) * (-0.1e1 + w * w);
shp_v[8] = -0.25e0 * (-0.1e1 + u * u) * (-0.1e1 + w);
shp_v[9] = 0.50e0 * (0.1e1 + u) * v * (-0.1e1 + w);
shp_v[10] = 0.25e0 * (-0.1e1 + u * u) * (-0.1e1 + w);
shp_v[11] = -0.50e0 * (-0.1e1 + u) * v * (-0.1e1 + w);

shp_w[0] = 0.25e0 * w + 0.12e0 - 0.12e0 * v * v - 0.25e0 * v * w - 0.12e0 * u * u - 0.25e0 * w * u + 0.12e0 * v * u * u + 0.12e0 * v * v * u + 0.25e0 * v * w * u - 0.12e0 * v * u;
shp_w[1] = 0.25e0 * w + 0.12e0 - 0.12e0 * v * v - 0.25e0 * v * w - 0.12e0 * u * u + 0.25e0 * w * u + 0.12e0 * v * u * u - 0.12e0 * v * v * u - 0.25e0 * v * w * u + 0.12e0 * v * u;
shp_w[2] = 0.25e0 * w + 0.12e0 - 0.12e0 * v * v + 0.25e0 * v * w - 0.12e0 * u * u + 0.25e0 * w * u - 0.12e0 * v * u * u - 0.12e0 * v * v * u + 0.25e0 * v * w * u - 0.12e0 * v * u;
shp_w[3] = 0.25e0 * w + 0.12e0 - 0.12e0 * v * v + 0.25e0 * v * w - 0.12e0 * u * u - 0.25e0 * w * u - 0.12e0 * v * u * u + 0.12e0 * v * v * u - 0.25e0 * v * w * u + 0.12e0 * v * u;
shp_w[4] = -0.50e0 * (-0.1e1 + u) * (-0.1e1 + v) * w;
shp_w[5] = 0.50e0 * (0.1e1 + u) * (-0.1e1 + v) * w;
shp_w[6] = -0.50e0 * (0.1e1 + u) * (0.1e1 + v) * w;
shp_w[7] = 0.50e0 * (-0.1e1 + u) * (0.1e1 + v) * w;
shp_w[8] = -0.25e0 * (-0.1e1 + u * u) * (-0.1e1 + v);
shp_w[9] = 0.25e0 * (0.1e1 + u) * (-0.1e1 + v * v);
shp_w[10] = 0.25e0 * (-0.1e1 + u * u) * (0.1e1 + v);
shp_w[11] = -0.25e0 * (-0.1e1 + u) * (-0.1e1 + v * v);

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}


/*****************************************************************************\
|* Zur Berechnung der Formfunktion des Elementes Q1E4 in 2 Dimensionen       *|
|*---------------------------------------------------------------------------*|
|* 2	       1							     *|
|*   *-------*								     *|
|*   |	     |		up = (1+u) / 2		um = (1-u) / 2		     *|
|*   |	     |								     *|
|*   |	     |		vp = (1+v) / 2		vm = (1-v) / 2		     *|
|*   *-------*								     *|
|* 3	       4							     *|
|*									     *|
|*	i | n(u, v)		  | n_u(u, v)	     | n_v(u, v)	     *|
|*	---------------------------------------------------------------      *|
|*	1 | (1+u)*(1+v)/4 = up*vp |  (1+v)/4 =	vp/2 |	(1+u)/4 =  up/2      *|
|*	2 | (1-u)*(1+v)/4 = um*vp | -(1+v)/4 = -vp/2 |	(1-u)/4 =  um/2      *|
|*	3 | (1-u)*(1-v)/4 = um*vm | -(1-v)/4 = -vm/2 | -(1-u)/4 = -um/2      *|
|*	4 | (1+u)*(1-v)/4 = up*vm |  (1-v)/4 =	vm/2 | -(1+u)/4 = -up/2      *|
|*									     *|
|*	Ab hier kommt die Matrix der 4 Enhanced Modes fuer die 3 Komponenten *|
|*	des Verzerrungstensors (symmetrisch, 2D, plane strain).   	     *|
|*									     *|
|*	  | a_1	| a_2 | a_3 | a_4					     *|
|*  ------+----------------------					     *|
|*  eps_uu|  u  |  0  |  0  |  0                                             *|
|*  eps_vv|  0  |  v  |  0  |  0                                             *|
|*  eps_uv|  0  |  0  |  u  |  v                                             *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	4

static	TCount	BasisQ1E4(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v    */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	u , v;			/* Lokale Koordinaten		     */
  TValue	up, vp;			/* Fuer (1+u)/2, (1+v)/2	     */
  TValue	um, vm;			/* Fuer (1-u)/2, (1-v)/2	     */
  TIndex	i;
  
  u  = local[X];	v  = local[Y];

  up  = (1+u)/2.0;	vp  = (1+v)/2.0;
  um  = (1-u)/2.0;	vm  = (1-v)/2.0;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = up*vp;	shp_u[0] =  vp/2.0;	shp_v[0] =  up/2.0;
  value[1] = um*vp;	shp_u[1] = -vp/2.0;	shp_v[1] =  um/2.0;
  value[2] = um*vm;	shp_u[2] = -vm/2.0;	shp_v[2] = -um/2.0;
  value[3] = up*vm;	shp_u[3] =  vm/2.0;	shp_v[3] = -up/2.0;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i];
  }

  /*____ Berechne Enhanced Modes fuer die Komponenten des Verz.tensors ______*/

  value[ 4] = u;   value[ 5] = 0.0;   value[ 6] = 0.0;   value[ 7] = 0.0;
  value[ 8] = 0.0; value[ 9] = v;     value[10] = 0.0;   value[11] = 0.0;
  value[12] = 0.0; value[13] = 0.0;   value[14] = u;     value[15] = v;

  return NODES;
}

#if	(DIM==3)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisTetraX	- Formfunktionen fuer 3D X-Knoten-Element    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : local	  (i  ) - lokale  Position			     *
 *		inv	  (i  ) - inverse Jacobi-Matrix der Transformation   *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		shape	  (  o) - Ableitungen der Formfunktionen nach u, v   *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x, y   *
 *									     *
 * Return     : TCount		- Knotenzahl				     *
 *									     *
 * Revisions  : 30-08-96	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 4-Knoten-Elementes in 3 Dimensionen   *|
|*---------------------------------------------------------------------------*|
|*	 *4								     *|
|*	/|\								     *|
|*     / | \		t = 1-u-v-w  }					     *|
|*    /  |  \		u = u	     } Baryzentrische Koordinaten	     *|
|*  3*---|---*2		v = v	     } ("volume coordinates")		     *|
|*    \  |  /		w = w	     }					     *|
|*     \ | /								     *|
|*	\|/								     *|
|*	 *1								     *|
|*									     *|
|*	i | n(u, v, w)	  | n_u(u, v, w)				     *|
|*	--------------------------------				     *|
|*	1 | 1-u-v-w	  | -1.0					     *|
|*	2 | u		  |  1.0					     *|
|*	3 | v		  |  0.0					     *|
|*	4 | w		  |  0.0					     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	4

static	TCount	BasisTetra4 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v,w  */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach w		     */
  TValue	u , v , w ;		/* Lokale Koordinaten		     */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = 1.0-u-v-w;		shp_u[0] = -1.0;
  value[1] = u;			shp_u[1] =  1.0;
  value[2] = v;			shp_u[2] =  0.0;
  value[3] = w;			shp_u[3] =  0.0;

  shp_v[0] = -1.0;		shp_w[0] = -1.0;
  shp_v[1] =  0.0;		shp_w[1] =  0.0;
  shp_v[2] =  1.0;		shp_w[2] =  0.0;
  shp_v[3] =  0.0;		shp_w[3] =  1.0;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 4-Knoten-Elementes                    *|
|*                   + 1 Bubble-Function in 3 Dimensionen                    *|
|*---------------------------------------------------------------------------*|
|*	 *4								     *|
|*	/|\								     *|
|*     / | \		t = 1-u-v-w  }					     *|
|*    / 5|  \		u = u	     } Baryzentrische Koordinaten	     *|
|*  3*--*|---*2		v = v	     } ("volume coordinates")		     *|
|*    \  |  /		w = w	     }					     *|
|*     \ | /								     *|
|*	\|/								     *|
|*	 *1								     *|
|*									     *|
|*	i | n(u, v, w)	   | n_u(u, v, w)  | n_v(u, v, w)   | n_w(u, v, w)   *|
|*	-------------------------------------------------------------------- *|
|*	1 | 1-u-v-w	   | -1.0          | -1.0	    | -1.0 	     *|
|*	2 | u		   |  1.0	   |  0.0	    |  0.0	     *|
|*	3 | v		   |  0.0	   |  1.0	    |  0.0	     *|
|*	4 | w		   |  0.0	   |  0.0  	    |  1.0	     *|
|*	5 | 256uvw(1-u-v-w)|256vw(1-2u-v-w)|256uw(1-u-2v-w) |256uv(1-u-v-2w) *| 
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	5

static	TCount	BasisTet4b (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v,w  */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach w		     */
  TValue	u , v , w ;		/* Lokale Koordinaten		     */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = 1.0-u-v-w;			 shp_u[0] = -1.0;
  value[1] = u;				 shp_u[1] =  1.0;
  value[2] = v;				 shp_u[2] =  0.0;
  value[3] = w;				 shp_u[3] =  0.0;
  value[4] = 256.0*u*v*w*(1.0-u-v-w);	 shp_u[4] =  256.0*v*w*(1.0-2.0*u-v-w);

  shp_v[0] = -1.0;			 shp_w[0] = -1.0;
  shp_v[1] =  0.0;			 shp_w[1] =  0.0;
  shp_v[2] =  1.0;			 shp_w[2] =  0.0;
  shp_v[3] =  0.0;			 shp_w[3] =  1.0;
  shp_v[4] =  256.0*u*w*(1.0-u-2.0*v-w); shp_w[4] =  256.0*u*v*(1.0-u-v-2.0*w);

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 10-Knoten-Elementes in 3 Dimensionen  *|
|*---------------------------------------------------------------------------*|
|*	 *4								     *|
|*	/|\								     *|
|*   10* | *9		t = 1-u-v-w  }					     *|
|*    /  |6 \		u = u	     } Baryzentrische Koordinaten	     *|
|*  3*---|*--*2		v = v	     } ("volume coordinates")		     *|
|*    \  *8 /		w = w	     }					     *|
|*    7* | *5								     *|
|*	\|/								     *|
|*	 *1								     *|
|*									     *|
|*	i | n(u, v, w)	  | n_u(u, v, w)				     *|
|*	--------------------------------				     *|
|*	1 | (2*t-1)*t	  | -4*t+1					     *|
|*	2 | (2*u-1)*u	  |  4*u-1					     *|
|*	3 | (2*v-1)*v	  |  0						     *|
|*	4 | (2*w-1)*w	  |  0						     *|
|*	5 |  4*t*u	  | -4*u + 4*t					     *|
|*	6 |  4*u*v	  |  4*v					     *|
|*	7 |  4*t*v	  | -4*v					     *|
|*	8 |  4*t*w	  | -4*w					     *|
|*	9 |  4*u*w	  |  4*w					     *|
|*	10|  4*v*w	  |  0						     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	10

static	TCount	BasisTetra10(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v,w  */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach w		     */
  TValue	t ,u ,v ,w ;		/* Baryzentr. Koordinaten	     */
  TValue	t2,u2,v2,w2;		/* Ausdruecke 2t-1 etc.		     */
  TValue	t4,u4,v4,w4;		/* Ausdruecke 4t   etc.		     */
  TIndex	i;

  u  = local[X];     v	= local[Y];	w  = local[Z];	   t  = 1.0-u-v-w;
  u2 = 2.0*u-1.0;    v2 = 2.0*v-1.0;	w2 = 2.0*w-1.0;    t2 = 2.0*t-1.0;
  u4 = 4.0*u;	     v4 = 4.0*v;	w4 = 4.0*w;	   t4 = 4.0*t;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] = t*t2;		shp_u[0] = -t4 + 1.0;
  value[1] = u*u2;		shp_u[1] =  u4 - 1.0;
  value[2] = v*v2;		shp_u[2] =  0.0;
  value[3] = w*w2;		shp_u[3] =  0.0;
  value[4] = u*t4;		shp_u[4] = -u4 + t4;
  value[5] = u*v4;		shp_u[5] =  v4;
  value[6] = v*t4;		shp_u[6] = -v4;
  value[7] = w*t4;		shp_u[7] = -w4;
  value[8] = u*w4;		shp_u[8] =  w4;
  value[9] = v*w4;		shp_u[9] =  0.0;

  shp_v[0] = -t4 + 1.0;		shp_w[0] = -t4 + 1.0;
  shp_v[1] =  0.0;		shp_w[1] =  0.0;
  shp_v[2] =  v4 - 1.0;		shp_w[2] =  0.0;
  shp_v[3] =  0.0;		shp_w[3] =  w4 - 1.0;
  shp_v[4] = -u4;		shp_w[4] = -u4;
  shp_v[5] =  u4;		shp_w[5] = 0.0;
  shp_v[6] =  t4 - v4;		shp_w[6] = -v4;
  shp_v[7] = -w4;		shp_w[7] = t4 - w4;
  shp_v[8] =  0.0;		shp_w[8] = u4;
  shp_v[9] =  w4;		shp_w[9] = v4;


  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisBrickX	- Formfunktionen fuer 3D X-Knoten-Element    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : local	  (i  ) - lokale  Position			     *
 *		inv	  (i  ) - inverse Jacobi-Matrix der Transformation   *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		shape	  (  o) - Ableitungen der Formfunktionen nach u, v   *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x, y   *
 *									     *
 * Return     : TCount		- Knotenzahl				     *
 *									     *
 * Revisions  : 01-07-94	- P.F.: erstellt			     *
 *		01-03-95	- P.E.: Veraenderte Datenstrukturen	     *
 *		01-03-96	- P.E.: Ausgliederung der Geometrie-Transf.  *
 *		28-06-96	- P.E.: Parameter "elem" entfernt	     *
 *		03-07-96	- G.E.: Bug in Brick20 verbessert	     *
 *									     *
\*---------------------------------------------------------------------------*/

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 8-Knoten-Elementes in 3 Dimensionen   *|
|*---------------------------------------------------------------------------*|
|*	6*-------*5							     *|
|*     / |     / |	up = (1+u) / 2		um = (1-u) / 2		     *|
|*  2*-------*1  |							     *|
|*   |	 |   |	 |	vp = (1+v) / 2		vm = (1-v) / 2		     *|
|*   |	7*---|---*8							     *|
|*   | /     | /	wp = (1+w) / 2		wm = (1-w) / 2		     *|
|*  3*-------*4								     *|
|*									     *|
|*	i | n(u, v, w)			   | n_u(u, v, w)		     *|
|*	--------------------------------------------------------------	     *|
|*	1 | (1+u)*(1+v)*(1+w)/8 = up*vp*wp |  (1+v)*(1+w)/8 =  vp*wp/2	     *|
|*	2 | (1-u)*(1+v)*(1+w)/8 = um*vp*wp | -(1+v)*(1+w)/8 = -vp*wp/2	     *|
|*	3 | (1-u)*(1-v)*(1+w)/8 = um*vm*wp | -(1-v)*(1+w)/8 = -vm*wp/2	     *|
|*	4 | (1+u)*(1-v)*(1+w)/8 = up*vm*wp |  (1-v)*(1+w)/8 =  vm*wp/2	     *|
|*	5 | (1+u)*(1+v)*(1-w)/8 = up*vp*wm |  (1+v)*(1-w)/8 =  vp*wm/2	     *|
|*	6 | (1-u)*(1+v)*(1-w)/8 = um*vp*wm | -(1+v)*(1-w)/8 = -vp*wm/2	     *|
|*	7 | (1-u)*(1-v)*(1-w)/8 = um*vm*wm | -(1-v)*(1-w)/8 = -vm*wm/2	     *|
|*	8 | (1+u)*(1-v)*(1-w)/8 = up*vm*wm |  (1-v)*(1-w)/8 =  vm*wm/2	     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	8

static	TCount	BasisBrick8 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v,w  */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach w		     */
  TValue	u , v , w ;		/* Lokale Koordinaten		     */
  TValue	up, vp, wp;		/* (1+u)/2, (1+v)/2, (1+w)/2	     */
  TValue	um, vm, wm;		/* (1-u)/2, (1-v)/2, (1-w)/2	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];

  up = (1.0+u)/2.0;	vp = (1.0+v)/2.0;	wp = (1.0+w)/2.0;
  um = (1.0-u)/2.0;	vm = (1.0-v)/2.0;	wm = (1.0-w)/2.0;

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] =  up*vp*wp;       shp_u[0] =     vp*wp/2.0;
  value[1] =  um*vp*wp;       shp_u[1] =    -vp*wp/2.0;
  value[2] =  um*vm*wp;       shp_u[2] =    -vm*wp/2.0;
  value[3] =  up*vm*wp;       shp_u[3] =     vm*wp/2.0;
  value[4] =  up*vp*wm;       shp_u[4] =     vp*wm/2.0;
  value[5] =  um*vp*wm;       shp_u[5] =    -vp*wm/2.0;
  value[6] =  um*vm*wm;       shp_u[6] =    -vm*wm/2.0;
  value[7] =  up*vm*wm;       shp_u[7] =     vm*wm/2.0;

  shp_v[0] =  up*   wp/2.0;   shp_w[0] =  up*vp   /2.0;
  shp_v[1] =  um*   wp/2.0;   shp_w[1] =  um*vp   /2.0;
  shp_v[2] = -um*   wp/2.0;   shp_w[2] =  um*vm   /2.0;
  shp_v[3] = -up*   wp/2.0;   shp_w[3] =  up*vm   /2.0;
  shp_v[4] =  up*   wm/2.0;   shp_w[4] = -up*vp   /2.0;
  shp_v[5] =  um*   wm/2.0;   shp_w[5] = -um*vp   /2.0;
  shp_v[6] = -um*   wm/2.0;   shp_w[6] = -um*vm   /2.0;
  shp_v[7] = -up*   wm/2.0;   shp_w[7] = -up*vm   /2.0;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 20-Knoten-Elementes in 3 Dimensionen  *|
|*---------------------------------------------------------------------------*|
|*		     13							     *|
|*	    6*--------*--------*5					     *|
|*	   / |		     / |					     *|
|*     18*   |		 17*   |					     *|
|*     /     | 9	 /     |					     *|
|*  2*-------**--------*1      *16					     *|
|*   |	   14|	       |       |					     *|
|*   |	     |	       |       |					     *|
|*   |	     |	       |12     |					     *|
|* 10*	    7*--------**-------*8					     *|
|*   |	   /	     15|     /						     *|
|*   | 19*	       | 20*						     *|
|*   | /	       | /						     *|
|*  3*--------*--------*4						     *|
|*	     11								     *|
\*****************************************************************************/

#undef	NODES
#define NODES	20

static	TCount	BasisBrick20(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v,w  */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach w		     */
  TValue	u , v , w ;		/* Lokale Koordinaten		     */
  TValue	up, vp, wp;		/* (1+u)/2, (1+v)/2, (1+w)/2	     */
  TValue	um, vm, wm;		/* (1-u)/2, (1-v)/2, (1-w)/2	     */
  TValue	uh, vh, wh;		/*    u /2,    v /2	w /2	     */
  TValue	uq, vq, wq;		/* (1-u*u), (1-v*v), (1-w*w)	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];

  up = (1.0+u)/2.0;	vp = (1.0+v)/2.0;	wp = (1.0+w)/2.0;
  um = (1.0-u)/2.0;	vm = (1.0-v)/2.0;	wm = (1.0-w)/2.0;
  uh =	    u /2.0;	vh =	  v /2.0;	wh =	  w /2.0;
  uq = (1.0-u*u);	vq = (1.0-v*v);		wq = (1.0-w*w);

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[ 0] = up*vp*wp*( u+v+w-2.0);	shp_u[ 0] = (u+vh+wh-0.5)*vp*wp;
  value[ 1] = um*vp*wp*(-u+v+w-2.0);	shp_u[ 1] = (u-vh-wh+0.5)*vp*wp;
  value[ 2] = um*vm*wp*(-u-v+w-2.0);	shp_u[ 2] = (u+vh-wh+0.5)*vm*wp;
  value[ 3] = up*vm*wp*( u-v+w-2.0);	shp_u[ 3] = (u-vh+wh-0.5)*vm*wp;
  value[ 4] = up*vp*wm*( u+v-w-2.0);	shp_u[ 4] = (u+vh-wh-0.5)*vp*wm;
  value[ 5] = um*vp*wm*(-u+v-w-2.0);	shp_u[ 5] = (u-vh+wh+0.5)*vp*wm;
  value[ 6] = um*vm*wm*(-u-v-w-2.0);	shp_u[ 6] = (u+vh+wh+0.5)*vm*wm;
  value[ 7] = up*vm*wm*( u-v-w-2.0);	shp_u[ 7] = (u-vh-wh-0.5)*vm*wm;

  value[ 8] = uq*vp*wp;			shp_u[ 8] = (-2.0*u)*vp*wp;
  value[ 9] = um*vq*wp;			shp_u[ 9] = (-0.5  )*vq*wp;
  value[10] = uq*vm*wp;			shp_u[10] = (-2.0*u)*vm*wp;
  value[11] = up*vq*wp;			shp_u[11] = ( 0.5  )*vq*wp;
  value[12] = uq*vp*wm;			shp_u[12] = (-2.0*u)*vp*wm;
  value[13] = um*vq*wm;			shp_u[13] = (-0.5  )*vq*wm;
  value[14] = uq*vm*wm;			shp_u[14] = (-2.0*u)*vm*wm;
  value[15] = up*vq*wm;			shp_u[15] = ( 0.5  )*vq*wm;
  value[16] = up*vp*wq;			shp_u[16] = ( 0.5  )*vp*wq;
  value[17] = um*vp*wq;			shp_u[17] = (-0.5  )*vp*wq;
  value[18] = um*vm*wq;			shp_u[18] = (-0.5  )*vm*wq;
  value[19] = up*vm*wq;			shp_u[19] = ( 0.5  )*vm*wq;

  shp_v[ 0] = up*(v+uh+wh-0.5)*wp;	shp_w[ 0] = up*vp*(w+uh+vh-0.5);
  shp_v[ 1] = um*(v-uh+wh-0.5)*wp;	shp_w[ 1] = um*vp*(w-uh+vh-0.5);
  shp_v[ 2] = um*(v+uh-wh+0.5)*wp;	shp_w[ 2] = um*vm*(w-uh-vh-0.5);
  shp_v[ 3] = up*(v-uh-wh+0.5)*wp;	shp_w[ 3] = up*vm*(w+uh-vh-0.5);
  shp_v[ 4] = up*(v+uh-wh-0.5)*wm;	shp_w[ 4] = up*vp*(w-uh-vh+0.5);
  shp_v[ 5] = um*(v-uh-wh-0.5)*wm;	shp_w[ 5] = um*vp*(w+uh-vh+0.5);
  shp_v[ 6] = um*(v+uh+wh+0.5)*wm;	shp_w[ 6] = um*vm*(w+uh+vh+0.5);
  shp_v[ 7] = up*(v-uh+wh+0.5)*wm;	shp_w[ 7] = up*vm*(w-uh+vh+0.5);

  shp_v[ 8] = uq*( 0.5	)*wp;		shp_w[ 8] = uq*vp*( 0.5  );
  shp_v[ 9] = um*(-2.0*v)*wp;		shp_w[ 9] = um*vq*( 0.5  );
  shp_v[10] = uq*(-0.5	)*wp;		shp_w[10] = uq*vm*( 0.5  );
  shp_v[11] = up*(-2.0*v)*wp;		shp_w[11] = up*vq*( 0.5  );
  shp_v[12] = uq*( 0.5	)*wm;		shp_w[12] = uq*vp*(-0.5  );
  shp_v[13] = um*(-2.0*v)*wm;		shp_w[13] = um*vq*(-0.5  );
  shp_v[14] = uq*(-0.5	)*wm;		shp_w[14] = uq*vm*(-0.5  );
  shp_v[15] = up*(-2.0*v)*wm;		shp_w[15] = up*vq*(-0.5  );
  shp_v[16] = up*( 0.5	)*wq;		shp_w[16] = up*vp*(-2.0*w);
  shp_v[17] = um*( 0.5	)*wq;		shp_w[17] = um*vp*(-2.0*w);
  shp_v[18] = um*(-0.5	)*wq;		shp_w[18] = um*vm*(-2.0*w);
  shp_v[19] = up*(-0.5	)*wq;		shp_w[19] = up*vm*(-2.0*w);

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 27-Knoten-Elementes in 3 Dimensionen  *|
|*---------------------------------------------------------------------------*|
|*		     13							     *|
|*	    6*--------*--------*5					     *|
|*	   / |		     / |	up = u*(u+1)/2			     *|
|*     18*   |		 17*   |	um = u*(u-1)/2			     *|
|*     /     | 9	 /     |	uq = (1-u*u)			     *|
|*  2*-------**--------*1      *16					     *|
|*   |	   14|	       |       |	vp = v*(v+1)/2			     *|
|*   |	     |	       |       |	vm = v*(v-1)/2			     *|
|*   |	     |	       |12     |	vq = (1-v*v)			     *|
|* 10*	    7*--------**-------*8					     *|
|*   |	   /	     15|     /		wp = w*(w+1)/2			     *|
|*   | 19*	       | 20*		wm = w*(w-1)/2			     *|
|*   | /	       | /		wq = (1-w*w)			     *|
|*  3*--------*--------*4						     *|
|*	     11								     *|
|*									     *|
|*	i | n(u,v,w) |	n_u(u, v, w)  |  n_v(u, v, w)  |  n_w(u, v, w)	|    *|
|*	-----------------------------------------------------------------    *|
|*	1 | up*vp*wp |	(u+1/2)*vp*wp |  up*(v+1/2)*wp |  up*vp*(w+1/2) |    *|
|*	2 | um*vp*wp |	(u-1/2)*vp*wp |  um*(v+1/2)*wp |  um*vp*(w+1/2) |    *|
|*	3 | um*vm*wp |	(u-1/2)*vm*wp |  um*(v-1/2)*wp |  um*vm*(w+1/2) |    *|
|*	4 | up*vm*wp |	(u+1/2)*vm*wp |  up*(v-1/2)*wp |  up*vm*(w+1/2) |    *|
|*	5 | up*vp*wm |	(u+1/2)*vp*wm |  up*(v+1/2)*wm |  up*vp*(w-1/2) |    *|
|*	6 | um*vp*wm |	(u-1/2)*vp*wm |  um*(v+1/2)*wm |  um*vp*(w-1/2) |    *|
|*	7 | um*vm*wm |	(u-1/2)*vm*wm |  um*(v-1/2)*wm |  um*vm*(w-1/2) |    *|
|*	8 | up*vm*wm |	(u+1/2)*vm*wm |  up*(v-1/2)*wm |  up*vm*(w-1/2) |    *|
|*									     *|
|*	9 | uq*vp*wp | -(u*  2)*vp*wp |  uq*(v+1/2)*wp |  uq*vp*(w+1/2) |    *|
|*     10 | um*vq*wp |	(u-1/2)*vq*wp | -um*(v*  2)*wp |  um*vq*(w+1/2) |    *|
|*     11 | uq*vm*wp | -(u*  2)*vm*wp |  uq*(v-1/2)*wp |  uq*vm*(w+1/2) |    *|
|*     12 | up*vq*wp |	(u+1/2)*vq*wp | -up*(v*  2)*wp |  up*vq*(w+1/2) |    *|
|*     13 | uq*vp*wm | -(u*  2)*vp*wm |  uq*(v+1/2)*wm |  uq*vp*(w-1/2) |    *|
|*     14 | um*vq*wm |	(u-1/2)*vq*wm | -um*(v*  2)*wm |  um*vq*(w-1/2) |    *|
|*     15 | uq*vm*wm | -(u*  2)*vm*wm |  uq*(v-1/2)*wm |  uq*vm*(w-1/2) |    *|
|*     16 | up*vq*wm |	(u+1/2)*vq*wm | -up*(v*  2)*wm |  up*vq*(w-1/2) |    *|
|*     17 | up*vp*wq |	(u+1/2)*vp*wq |  up*(v+1/2)*wq | -up*vp*(w*  2) |    *|
|*     18 | um*vp*wq |	(u-1/2)*vp*wq |  um*(v+1/2)*wq | -um*vp*(w*  2) |    *|
|*     19 | um*vm*wq |	(u-1/2)*vm*wq |  um*(v-1/2)*wq | -um*vm*(w*  2) |    *|
|*     20 | up*vm*wq |	(u+1/2)*vm*wq |  up*(v-1/2)*wq | -up*vm*(w*  2) |    *|
|*									     *|
|*     21 | up*vq*wq |	(u+1/2)*vq*wq | -up*(v*  2)*wq | -up*vq*(w*  2) |    *|
|*     22 | um*vq*wq |	(u-1/2)*vq*wq | -um*(v*  2)*wq | -um*vq*(w*  2) |    *|
|*     23 | uq*vp*wq | -(u*  2)*vp*wq |  uq*(v+1/2)*wq | -uq*vp*(w*  2) |    *|
|*     24 | uq*vm*wq | -(u*  2)*vm*wq |  uq*(v-1/2)*wq | -uq*vm*(w*  2) |    *|
|*     25 | uq*vq*wp | -(u*  2)*vq*wp | -uq*(v*  2)*wp |  uq*vq*(w+1/2) |    *|
|*     26 | uq*vq*wm | -(u*  2)*vq*wm | -uq*(v*  2)*wm |  uq*vq*(w-1/2) |    *|
|*									     *|
|*     27 | uq*vq*wq | -(u*  2)*vq*wq | -uq*(v*  2)*wq | -uq*vq*(w*  2) |    *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	27

static	TCount	BasisBrick27(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v,w  */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach w		     */
  TValue	u , v , w ;		/* Lokale Koordinaten		     */
  TValue	up, vp, wp;		/* (1+u)/2, (1+v)/2, (1+w)/2	     */
  TValue	um, vm, wm;		/* (1-u)/2, (1-v)/2, (1-w)/2	     */
  TValue	uq, vq, wq;		/* (1-u*u), (1-v*v), (1-w*w)	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];

  up = u*(u+1.0)/2.0;	vp = v*(v+1.0)/2.0;	wp = w*(w+1.0)/2.0;
  um = u*(u-1.0)/2.0;	vm = v*(v-1.0)/2.0;	wm = w*(w-1.0)/2.0;
  uq = (1.0-u*u);	vq = (1.0-v*v);		wq = (1.0-w*w);

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[ 0] =  up*vp*wp;	shp_u[ 0] = (u+0.5)*vp*wp;
  value[ 1] =  um*vp*wp;	shp_u[ 1] = (u-0.5)*vp*wp;
  value[ 2] =  um*vm*wp;	shp_u[ 2] = (u-0.5)*vm*wp;
  value[ 3] =  up*vm*wp;	shp_u[ 3] = (u+0.5)*vm*wp;
  value[ 4] =  up*vp*wm;	shp_u[ 4] = (u+0.5)*vp*wm;
  value[ 5] =  um*vp*wm;	shp_u[ 5] = (u-0.5)*vp*wm;
  value[ 6] =  um*vm*wm;	shp_u[ 6] = (u-0.5)*vm*wm;
  value[ 7] =  up*vm*wm;	shp_u[ 7] = (u+0.5)*vm*wm;

  value[ 8] =  uq*vp*wp;	shp_u[ 8] =-(u*2.0)*vp*wp;
  value[ 9] =  um*vq*wp;	shp_u[ 9] = (u-0.5)*vq*wp;
  value[10] =  uq*vm*wp;	shp_u[10] =-(u*2.0)*vm*wp;
  value[11] =  up*vq*wp;	shp_u[11] = (u+0.5)*vq*wp;
  value[12] =  uq*vp*wm;	shp_u[12] =-(u*2.0)*vp*wm;
  value[13] =  um*vq*wm;	shp_u[13] = (u-0.5)*vq*wm;
  value[14] =  uq*vm*wm;	shp_u[14] =-(u*2.0)*vm*wm;
  value[15] =  up*vq*wm;	shp_u[15] = (u+0.5)*vq*wm;
  value[16] =  up*vp*wq;	shp_u[16] = (u+0.5)*vp*wq;
  value[17] =  um*vp*wq;	shp_u[17] = (u-0.5)*vp*wq;
  value[18] =  um*vm*wq;	shp_u[18] = (u-0.5)*vm*wq;
  value[19] =  up*vm*wq;	shp_u[19] = (u+0.5)*vm*wq;

  value[20] =  up*vq*wq;	shp_u[20] = (u+0.5)*vq*wq;
  value[21] =  um*vq*wq;	shp_u[21] = (u-0.5)*vq*wq;
  value[22] =  uq*vp*wq;	shp_u[22] =-(u*2.0)*vp*wq;
  value[23] =  uq*vm*wq;	shp_u[23] =-(u*2.0)*vm*wq;
  value[24] =  uq*vq*wp;	shp_u[24] =-(u*2.0)*vq*wp;
  value[25] =  uq*vq*wm;	shp_u[25] =-(u*2.0)*vq*wm;

  value[26] =  uq*vq*wq;	shp_u[26] =-(u*2.0)*vq*wq;

  shp_v[ 0] =  up*(v+0.5)*wp;	shp_w[ 0] = up*vp*(w+0.5);
  shp_v[ 1] =  um*(v+0.5)*wp;	shp_w[ 1] = um*vp*(w+0.5);
  shp_v[ 2] =  um*(v-0.5)*wp;	shp_w[ 2] = um*vm*(w+0.5);
  shp_v[ 3] =  up*(v-0.5)*wp;	shp_w[ 3] = up*vm*(w+0.5);
  shp_v[ 4] =  up*(v+0.5)*wm;	shp_w[ 4] = up*vp*(w-0.5);
  shp_v[ 5] =  um*(v+0.5)*wm;	shp_w[ 5] = um*vp*(w-0.5);
  shp_v[ 6] =  um*(v-0.5)*wm;	shp_w[ 6] = um*vm*(w-0.5);
  shp_v[ 7] =  up*(v-0.5)*wm;	shp_w[ 7] = up*vm*(w-0.5);

  shp_v[ 8] =  uq*(v+0.5)*wp;	shp_w[ 8] = uq*vp*(w+0.5);
  shp_v[ 9] = -um*(v*2.0)*wp;	shp_w[ 9] = um*vq*(w+0.5);
  shp_v[10] =  uq*(v-0.5)*wp;	shp_w[10] = uq*vm*(w+0.5);
  shp_v[11] = -up*(v*2.0)*wp;	shp_w[11] = up*vq*(w+0.5);
  shp_v[12] =  uq*(v+0.5)*wm;	shp_w[12] = uq*vp*(w-0.5);
  shp_v[13] = -um*(v*2.0)*wm;	shp_w[13] = um*vq*(w-0.5);
  shp_v[14] =  uq*(v-0.5)*wm;	shp_w[14] = uq*vm*(w-0.5);
  shp_v[15] = -up*(v*2.0)*wm;	shp_w[15] = up*vq*(w-0.5);
  shp_v[16] =  up*(v+0.5)*wq;	shp_w[16] =-up*vp*(w*2.0);
  shp_v[17] =  um*(v+0.5)*wq;	shp_w[17] =-um*vp*(w*2.0);
  shp_v[18] =  um*(v-0.5)*wq;	shp_w[18] =-um*vm*(w*2.0);
  shp_v[19] =  up*(v-0.5)*wq;	shp_w[19] =-up*vm*(w*2.0);

  shp_v[20] = -up*(v*2.0)*wq;	shp_w[20] =-up*vq*(w*2.0);
  shp_v[21] = -um*(v*2.0)*wq;	shp_w[21] =-um*vq*(w*2.0);
  shp_v[22] =  uq*(v+0.5)*wq;	shp_w[22] =-uq*vp*(w*2.0);
  shp_v[23] =  uq*(v-0.5)*wq;	shp_w[23] =-uq*vm*(w*2.0);
  shp_v[24] = -uq*(v*2.0)*wp;	shp_w[24] = uq*vq*(w+0.5);
  shp_v[25] = -uq*(v*2.0)*wm;	shp_w[25] = uq*vq*(w-0.5);

  shp_v[26] = -uq*(v*2.0)*wq;	shp_w[26] =-uq*vq*(w*2.0);

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 8-Knoten-Elementes in 3 Dimensionen   *|
|*---------------------------------------------------------------------------*|
|*	5*-------*8							     *|
|*     / |     / |	                ugbri8  --> gleiches Element wie     *|
|*  6*-------*7  |				    brick8, nur Nummerierung *|
|*   |	 |   |	 |	                	    wie in UG		     *|
|*   |	1*---|---*4							     *|
|*   | /     | /	                				     *|
|*  2*-------*3								     *|
|*									     *|
\*****************************************************************************/

#undef	NODES
#define NODES	8

static	TCount	BasisUgbri8 (
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v,w  */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach w		     */
  TValue	u , v , w ;		/* Lokale Koordinaten		     */
  TValue	up, vp, wp;		/* (1.0-u), (1.0-v), (1.0-w)	     */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];

  up = (1.0-u);		vp = (1.0-v);		wp = (1.0-w);

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[0] =  up*vp*wp;       shp_u[0] = -vp*wp;
  value[1] =  u *vp*wp;       shp_u[1] =  vp*wp;
  value[2] =  u *v *wp;       shp_u[2] =  v *wp;
  value[3] =  up*v *wp;       shp_u[3] = -v *wp;
  value[4] =  up*vp*w ;       shp_u[4] = -vp*w ;
  value[5] =  u *vp*w ;       shp_u[5] =  vp*w ;
  value[6] =  u *v *w ;       shp_u[6] =  v *w ;
  value[7] =  up*v *w ;       shp_u[7] = -v *w ;

  shp_v[0] = -up*wp;	      shp_w[0] = -up*vp;
  shp_v[1] = -u *wp;	      shp_w[1] = -u *vp;
  shp_v[2] =  u *wp;	      shp_w[2] = -u *v ;
  shp_v[3] =  up*wp;	      shp_w[3] = -up*v ;
  shp_v[4] = -up*w ;	      shp_w[4] =  up*vp;
  shp_v[5] = -u *w ;	      shp_w[5] =  u *vp;
  shp_v[6] =  u *w ;	      shp_w[6] =  u *v ;
  shp_v[7] =  up*w ;	      shp_w[7] =  up*v ;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

/*****************************************************************************\
|* Zur Berechnung der Formfunktion des 20-Knoten-Elementes in 3 Dimensionen  *|
|*---------------------------------------------------------------------------*|
|*		     20    	  					     *|
|*	    5*--------*--------*8 					     *|
|*	   / |  	     / |  	ugbri20 --> gleiches Element wie     *|
|*     17*   |  	 19*   |  		    brick20, nur Nummerierung*|
|*     /     | 13	 /     |  		    wie in UG		     *|
|*  6*-------**--------*7      *16					     *|
|*   |     18|         |       |  					     *|
|*   |       |         |       |  					     *|
|*   |       |         |12     |  					     *|
|* 14*      1*--------**-------*4 					     *|
|*   |     /	     15|     /	  					     *|
|*   |  9*	       | 11*	  					     *|
|*   | /	       | / 	  					     *|
|*  2*--------*--------*3  	  					     *|
|*	     10 	   	  					     *|
\*****************************************************************************/

#undef	NODES
#define NODES	20

static	TCount	BasisUgbri20(
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		shape[],		/* Ableitungen Formfunktionen u,v,w  */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TValue	shp_u[NODES];		/* Ableitungen nach u		     */
  TValue	shp_v[NODES];		/* Ableitungen nach v		     */
  TValue	shp_w[NODES];		/* Ableitungen nach w		     */
  TValue	u , v , w ;		/* Lokale Koordinaten		     */
  TIndex	i;

  u  = local[X];	v  = local[Y];		w  = local[Z];

  /*____ Berechne Formfunktionen und lokale Ableitungen _____________________*/

  value[ 0] =  1.0           + (-3.0)*u       + (-3.0)*v       + (-3.0)*w     +
	      (2.0)*u*u      + (5.0)*u*v      + (5.0)*u*w      + (2.0)*v*v    +
	      (5.0)*v*w      + (2.0)*w*w      + (-2.0)*u*u*v   + (-2.0)*u*u*w +
	      (-2.0)*u*v*v   + (-7.0)*u*v*w   + (-2.0)*u*w*w   + (-2.0)*v*v*w +
	      (-2.0)*v*w*w   + (2.0)*u*u*v*w  + (2.0)*u*v*v*w  + (2.0)*u*v*w*w;
  value[ 1] = (-1.0)*u       + (2.0)*u*u      + (-1.0)*u*v     + (-1.0)*u*w   +
	      (-2.0)*u*u*v   + (-2.0)*u*u*w   + (2.0)*u*v*v    + (3.0)*u*v*w  +
	      (2.0)*u*w*w    + (2.0)*u*u*v*w  + (-2.0)*u*v*v*w + (-2.0)*u*v*w*w;
  value[ 2] = (-3.0)*u*v     + (2.0)*u*u*v    + (2.0)*u*v*v    + (1.0)*u*v*w  +
	      (-2.0)*u*u*v*w + (-2.0)*u*v*v*w + (2.0)*u*v*w*w;
  value[ 3] = (-1.0)*v       + (-1.0)*u*v     + (2.0)*v*v      + (-1.0)*v*w   +
	      (2.0)*u*u*v    + (-2.0)*u*v*v   + (3.0)*u*v*w    + (-2.0)*v*v*w +
	      (2.0)*v*w*w    + (-2.0)*u*u*v*w + (2.0)*u*v*v*w  + (-2.0)*u*v*w*w;
  value[ 4] = (-1.0)*w       + (-1.0)*u*w     + (-1.0)*v*w     + (2.0)*w*w    +
	      (2.0)*u*u*w    + (3.0)*u*v*w    + (-2.0)*u*w*w   + (2.0)*v*v*w  +
	      (-2.0)*v*w*w   + (-2.0)*u*u*v*w + (-2.0)*u*v*v*w + (2.0)*u*v*w*w;
  value[ 5] = (-3.0)*u*w     + (2.0)*u*u*w    + (1.0)*u*v*w    + (2.0)*u*w*w  +
	      (-2.0)*u*u*v*w + (2.0)*u*v*v*w  + (-2.0)*u*v*w*w;
  value[ 6] = (-5.0)*u*v*w   + (2.0)*u*u*v*w  + (2.0)*u*v*v*w  + (2.0)*u*v*w*w;
  value[ 7] = (-3.0)*v*w     + (1.0)*u*v*w    + (2.0)*v*v*w    + (2.0)*v*w*w  +
	      (2.0)*u*u*v*w  + (-2.0)*u*v*v*w + (-2.0)*u*v*w*w;
  value[ 8] = (4.0)*u	     + (-4.0)*u*u     + (-4.0)*u*v     + (-4.0)*u*w   +
	      (4.0)*u*u*v    + (4.0)*u*u*w    + (4.0)*u*v*w    + (-4.0)*u*u*v*w;
  value[ 9] = (4.0)*u*v      + (-4.0)*u*v*v   + (-4.0)*u*v*w   + (4.0)*u*v*v*w;
  value[10] = (4.0)*u*v      + (-4.0)*u*u*v   + (-4.0)*u*v*w   + (4.0)*u*u*v*w;
  value[11] = (4.0)*v        + (-4.0)*u*v     + (-4.0)*v*v     + (-4.0)*v*w   +
	      (4.0)*u*v*v    + (4.0)*u*v*w    + (4.0)*v*v*w    + (-4.0)*u*v*v*w;
  value[12] = (4.0)*w        + (-4.0)*u*w     + (-4.0)*v*w     + (-4.0)*w*w   +
	      (4.0)*u*v*w    + (4.0)*u*w*w    + (4.0)*v*w*w    + (-4.0)*u*v*w*w;
  value[13] = (4.0)*u*w      + (-4.0)*u*v*w   + (-4.0)*u*w*w   + (4.0)*u*v*w*w;
  value[14] = (4.0)*u*v*w    + (-4.0)*u*v*w*w;
  value[15] = (4.0)*v*w      + (-4.0)*u*v*w   + (-4.0)*v*w*w   + (4.0)*u*v*w*w;
  value[16] = (4.0)*u*w      + (-4.0)*u*u*w   + (-4.0)*u*v*w   + (4.0)*u*u*v*w;
  value[17] = (4.0)*u*v*w    + (-4.0)*u*v*v*w; 
  value[18] = (4.0)*u*v*w    + (-4.0)*u*u*v*w; 
  value[19] = (4.0)*v*w      + (-4.0)*u*v*w   + (-4.0)*v*v*w   + (4.0)*u*v*v*w;

  shp_u[ 0] = -3.0           + (4.0)*u        + (5.0)*v        + (5.0)*w      +
  	      (-4.0)*u*v     + (-4.0)*u*w     + (-2.0)*v*v     + (-7.0)*v*w   +
	      (-2.0)*w*w     + (4.0)*u*v*w    + (2.0)*v*v*w    + (2.0)*v*w*w;
  shp_u[ 1] = -1.0           + (4.0)*u        + (-1.0)*v       + (-1.0)*w     +
	      (-4.0)*u*v     + (-4.0)*u*w     + (2.0)*v*v      + (3.0)*v*w    +
	      (2.0)*w*w      + (4.0)*u*v*w    + (-2.0)*v*v*w   + (-2.0)*v*w*w;
  shp_u[ 2] = (-3.0)*v       + (4.0)*u*v      + (2.0)*v*v      + (1.0)*v*w    +
  	      (-4.0)*u*v*w   + (-2.0)*v*v*w   + (2.0)*v*w*w;
  shp_u[ 3] = (-1.0)*v       + (4.0)*u*v      + (-2.0)*v*v     + (3.0)*v*w    +
  	      (-4.0)*u*v*w   + (2.0)*v*v*w    + (-2.0)*v*w*w;
  shp_u[ 4] = (-1.0)*w       + (4.0)*u*w      + (3.0)*v*w      + (-2.0)*w*w   +
  	      (-4.0)*u*v*w   + (-2.0)*v*v*w   + (2.0)*v*w*w;
  shp_u[ 5] = (-3.0)*w       + (4.0)*u*w      + (1.0)*v*w      + (2.0)*w*w    +
  	      (-4.0)*u*v*w   + (2.0)*v*v*w    + (-2.0)*v*w*w;
  shp_u[ 6] = (-5.0)*v*w     + (4.0)*u*v*w    + (2.0)*v*v*w    + (2.0)*v*w*w;
  shp_u[ 7] = (1.0)*v*w      + (4.0)*u*v*w    + (-2.0)*v*v*w   + (-2.0)*v*w*w;
  shp_u[ 8] =  4.0           + (-8.0)*u       + (-4.0)*v       + (-4.0)*w     +
  	      (8.0)*u*v      + (8.0)*u*w      + (4.0)*v*w      + (-8.0)*u*v*w;
  shp_u[ 9] = (4.0)*v        + (-4.0)*v*v     + (-4.0)*v*w     + (4.0)*v*v*w;
  shp_u[10] = (4.0)*v        + (-8.0)*u*v     + (-4.0)*v*w     + (8.0)*u*v*w;
  shp_u[11] = (-4.0)*v       + (4.0)*v*v      + (4.0)*v*w      + (-4.0)*v*v*w;
  shp_u[12] = (-4.0)*w       + (4.0)*v*w      + (4.0)*w*w      + (-4.0)*v*w*w;
  shp_u[13] = (4.0)*w        + (-4.0)*v*w     + (-4.0)*w*w     + (4.0)*v*w*w;
  shp_u[14] = (4.0)*v*w      + (-4.0)*v*w*w;
  shp_u[15] = (-4.0)*v*w     + (4.0)*v*w*w;
  shp_u[16] = (4.0)*w        + (-8.0)*u*w     + (-4.0)*v*w     + (8.0)*u*v*w;
  shp_u[17] = (4.0)*v*w      + (-4.0)*v*v*w;
  shp_u[18] = (4.0)*v*w      + (-8.0)*u*v*w;
  shp_u[19] = (-4.0)*v*w     + (4.0)*v*v*w;

  shp_v[ 0] = (-3.0)         + (5.0)*u        + (4.0)*v        + (5.0)*w      +
	      (-2.0)*u*u     + (-4.0)*u*v     + (-7.0)*u*w     + (-4.0)*v*w   +
	      (-2.0)*w*w     + (2.0)*u*u*w    + (4.0)*u*v*w    + (2.0)*u*w*w;
  shp_v[ 1] = (-1.0)*u       + (-2.0)*u*u     + (4.0)*u*v      + (3.0)*u*w    +
	      (2.0)*u*u*w    + (-4.0)*u*v*w   + (-2.0)*u*w*w;
  shp_v[ 2] = (-3.0)*u       + (2.0)*u*u      + (4.0)*u*v      + (1.0)*u*w    +
  	      (-2.0)*u*u*w   + (-4.0)*u*v*w   + (2.0)*u*w*w;
  shp_v[ 3] = (-1.0)         + (-1.0)*u       + (4.0)*v        + (-1.0)*w     +
	      (2.0)*u*u      + (-4.0)*u*v     + (3.0)*u*w      + (-4.0)*v*w   +
	      (2.0)*w*w      + (-2.0)*u*u*w   + (4.0)*u*v*w    + (-2.0)*u*w*w;
  shp_v[ 4] = (-1.0)*w       + (3.0)*u*w      + (4.0)*v*w      + (-2.0)*w*w   +
  	      (-2.0)*u*u*w   + (-4.0)*u*v*w   + (2.0)*u*w*w;
  shp_v[ 5] = (1.0)*u*w      + (-2.0)*u*u*w   + (4.0)*u*v*w    + (-2.0)*u*w*w;
  shp_v[ 6] = (-5.0)*u*w     + (2.0)*u*u*w    + (4.0)*u*v*w    + (2.0)*u*w*w;
  shp_v[ 7] = (-3.0)*w       + (1.0)*u*w      + (4.0)*v*w      + (2.0)*w*w    +
  	      (2.0)*u*u*w    + (-4.0)*u*v*w   + (-2.0)*u*w*w;
  shp_v[ 8] = (-4.0)*u       + (4.0)*u*u      + (4.0)*u*w      + (-4.0)*u*u*w;
  shp_v[ 9] = (4.0)*u        + (-8.0)*u*v     + (-4.0)*u*w     + (8.0)*u*v*w;
  shp_v[10] = (4.0)*u        + (-4.0)*u*u     + (-4.0)*u*w     + (4.0)*u*u*w;
  shp_v[11] = (4.0)          + (-4.0)*u       + (-8.0)*v       + (-4.0)*w     +
  	      (8.0)*u*v      + (4.0)*u*w      + (8.0)*v*w      + (-8.0)*u*v*w;
  shp_v[12] = (-4.0)*w       + (4.0)*u*w      + (4.0)*w*w      + (-4.0)*u*w*w;
  shp_v[13] = (-4.0)*u*w     + (4.0)*u*w*w;
  shp_v[14] = (4.0)*u*w      + (-4.0)*u*w*w;
  shp_v[15] = (4.0)*w        + (-4.0)*u*w     + (-4.0)*w*w     + (4.0)*u*w*w;
  shp_v[16] = (-4.0)*u*w     + (4.0)*u*u*w;
  shp_v[17] = (4.0)*u*w      + (-8.0)*u*v*w;
  shp_v[18] = (4.0)*u*w      + (-4.0)*u*u*w;
  shp_v[19] = (4.0)*w        + (-4.0)*u*w     + (-8.0)*v*w     + (8.0)*u*v*w;

  shp_w[ 0] = (-3.0)         + (5.0)*u        + (5.0)*v        + (4.0)*w      +
	      (-2.0)*u*u     + (-7.0)*u*v     + (-4.0)*u*w     + (-2.0)*v*v   +
	      (-4.0)*v*w     + (2.0)*u*u*v    + (2.0)*u*v*v    + (4.0)*u*v*w;
  shp_w[ 1] = (-1.0)*u       + (-2.0)*u*u     + (3.0)*u*v      + (4.0)*u*w    +
  	      (2.0)*u*u*v    + (-2.0)*u*v*v   + (-4.0)*u*v*w;
  shp_w[ 2] = (1.0)*u*v      + (-2.0)*u*u*v   + (-2.0)*u*v*v   + (4.0)*u*v*w;
  shp_w[ 3] = (-1.0)*v       + (3.0)*u*v      + (-2.0)*v*v     + (4.0)*v*w    +
  	      (-2.0)*u*u*v   + (2.0)*u*v*v    + (-4.0)*u*v*w;
  shp_w[ 4] = (-1.0)         + (-1.0)*u       + (-1.0)*v       + (4.0)*w      +
	      (2.0)*u*u      + (3.0)*u*v      + (-4.0)*u*w     + (2.0)*v*v    +
	      (-4.0)*v*w     + (-2.0)*u*u*v   + (-2.0)*u*v*v   + (4.0)*u*v*w;
  shp_w[ 5] = (-3.0)*u       + (2.0)*u*u      + (1.0)*u*v      + (4.0)*u*w    +
  	      (-2.0)*u*u*v   + (2.0)*u*v*v    + (-4.0)*u*v*w;
  shp_w[ 6] = (-5.0)*u*v     + (2.0)*u*u*v    + (2.0)*u*v*v    + (4.0)*u*v*w;
  shp_w[ 7] = (-3.0)*v       + (1.0)*u*v      + (2.0)*v*v      + (4.0)*v*w    +
  	      (2.0)*u*u*v    + (-2.0)*u*v*v   + (-4.0)*u*v*w;
  shp_w[ 8] = (-4.0)*u       + (4.0)*u*u      + (4.0)*u*v      + (-4.0)*u*u*v;
  shp_w[ 9] = (-4.0)*u*v     + (4.0)*u*v*v;
  shp_w[10] = (-4.0)*u*v     + (4.0)*u*u*v;
  shp_w[11] = (-4.0)*v       + (4.0)*u*v      + (4.0)*v*v      + (-4.0)*u*v*v;
  shp_w[12] = (4.0)          + (-4.0)*u       + (-4.0)*v       + (-8.0)*w     +
  	      (4.0)*u*v      + (8.0)*u*w      + (8.0)*v*w      + (-8.0)*u*v*w;
  shp_w[13] = (4.0)*u        + (-4.0)*u*v     + (-8.0)*u*w     + (8.0)*u*v*w;
  shp_w[14] = (4.0)*u*v      + (-8.0)*u*v*w;
  shp_w[15] = (4.0)*v        + (-4.0)*u*v     + (-8.0)*v*w     + (8.0)*u*v*w;
  shp_w[16] = (4.0)*u        + (-4.0)*u*u     + (-4.0)*u*v     + (4.0)*u*u*v;
  shp_w[17] = (4.0)*u*v      + (-4.0)*u*v*v;
  shp_w[18] = (4.0)*u*v      + (-4.0)*u*u*v;
  shp_w[19] = (4.0)*v        + (-4.0)*u*v     + (-4.0)*v*v     + (4.0)*u*v*v;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<NODES; i++)
  {
    shape[i][X] =	    shp_u[i];
    shape[i][Y] =				 shp_v[i];
    shape[i][Z] =						      shp_w[i];
    deriv[i][X] = inv[X][X]*shp_u[i] + inv[X][Y]*shp_v[i] + inv[X][Z]*shp_w[i];
    deriv[i][Y] = inv[Y][X]*shp_u[i] + inv[Y][Y]*shp_v[i] + inv[Y][Z]*shp_w[i];
    deriv[i][Z] = inv[Z][X]*shp_u[i] + inv[Z][Y]*shp_v[i] + inv[Z][Z]*shp_w[i];
  }

  return NODES;
}

#endif	/* DIM==3 */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadInit	- Initialisiere alle Quadraturformeln	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 30-08-96	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	QuadInit(void)
{
  TValue	gp[5][4];		/* Punkte   der Gauss-Knoten 1D      */
  TValue	gpug[1][4];		/* Punkte   der Gauss-Knoten 1D (UG!)*/
  TValue	gw[5][4];		/* Gewichte der Gauss-Knoten 1D      */
  TValue	gwug[3];		/* Punkte   der Gauss-Knoten 1D (UG!)*/
  TIndex	num;			/* Schleifenzaehler Anzahl je Dim.   */
  TIndex	i, j, k;		/* Schleifenzaehler Knoten je Dim.   */
  TValue	alpha, beta;		/* Quadratur-Knoten Tetraeder	     */

  /*____ Berechne/setze Knoten und Gewichte fuer Gauss-Quadratur in 1D ______*/

  /* vgl. z.B. Abramowitz/Stegun S.916; Bathe S. 276; Zienkiewicz S. 173     */

  gp[1][0] =  0.0;			gw[1][0] = 2.0;

  gp[2][0] = -SQRT(1.0/3.0);		gw[2][0] = 1.0;
  gp[2][1] = +SQRT(1.0/3.0);		gw[2][1] = 1.0;

  gp[3][0] = -SQRT(3.0/5.0);		gw[3][0] = 5.0/9.0;
  gp[3][1] =  0.0;			gw[3][1] = 8.0/9.0;
  gp[3][2] = +SQRT(3.0/5.0);		gw[3][2] = 5.0/9.0;

  gp[4][0] = -0.861136311594053;	gw[4][0] = 0.347854845137454;
  gp[4][1] = -0.339981043584856;	gw[4][1] = 0.652145154862546;
  gp[4][2] = +0.339981043584856;	gw[4][2] = 0.652145154862546;
  gp[4][3] = +0.861136311594053;	gw[4][3] = 0.347854845137454;

  gpug[0][0] = 0.211324865405187;	gwug[0] = 0.125;
  gpug[0][1] = 0.788675134594813;	gwug[1] = 0.277777777777777;
  gpug[0][2] = 0.112701665379258;	gwug[2] = 0.444444444444444;
  gpug[0][3] = 0.887298334620742;

  /*____ Definiere die 1D Quadraturformeln __________________________________*/

  quad1D[1].order = 1;
  quad1D[2].order = 3;
  quad1D[3].order = 5;
  quad1D[4].order = 7;

  for (num=1; num<5; num++)
  {
    quad1D[num].count = num;
    AllocNew(quad1D[num].point, TQuadPoint, quad1D[num].count);

    for (i=0; i<num; i++)
    {
      quad1D[num].point[i].local[X] = gp[num][i];
      quad1D[num].point[i].weight   = gw[num][i];
    }
  }

  /*____ Definiere die 2D Quadraturformeln fuer Vierecks-Elemente ___________*/

  quad2D4[1].order = quad1D[1].order;
  quad2D4[2].order = quad1D[2].order;
  quad2D4[3].order = quad1D[3].order;
  quad2D4[4].order = quad1D[4].order;

  for (num=1; num<5; num++)
  {
    quad2D4[num].count = num*num;
    AllocNew(quad2D4[num].point, TQuadPoint, quad2D4[num].count);

    for (i=0; i<num; i++)
      for (j=0; j<num; j++)
      {
	quad2D4[num].point[i+num*j].local[X] = gp[num][i];
	quad2D4[num].point[i+num*j].local[Y] = gp[num][j];
	quad2D4[num].point[i+num*j].weight   = gw[num][i]
					     * gw[num][j];
      }
  }

  /*____ Definiere die 3D Quadraturformeln fuer Quader-Elemente _____________*/

  quad3D8[1].order = quad1D[1].order;
  quad3D8[2].order = quad1D[2].order;
  quad3D8[3].order = quad1D[3].order;
  quad3D8[4].order = quad1D[4].order;

  for (num=1; num<5; num++)
  {
    quad3D8[num].count = num*num*num;
    AllocNew(quad3D8[num].point, TQuadPoint, quad3D8[num].count);

    for (i=0; i<num; i++)
      for (j=0; j<num; j++)
	for (k=0; k<num; k++)
	{
	  quad3D8[num].point[i+num*(j+num*k)].local[X] = gp[num][i];
	  quad3D8[num].point[i+num*(j+num*k)].local[Y] = gp[num][j];
	  quad3D8[num].point[i+num*(j+num*k)].local[Z] = gp[num][k];
	  quad3D8[num].point[i+num*(j+num*k)].weight   = gw[num][i]
						       * gw[num][j]
						       * gw[num][k];
	}
  }

  /*____ Definiere die 3D Quadraturformeln fuer Quader-Elemente _____________*/
  /*____ UG-Schnittstelle (Quelle ug/np/algebra/quadrature.c) _______________*/

  quad3D8ug[1].order = 1;
  quad3D8ug[1].count = 1;
  AllocNew(quad3D8ug[1].point, TQuadPoint, quad3D8ug[1].count);

  quad3D8ug[1].point[0].local[X] =   0.5;
  quad3D8ug[1].point[0].local[Y] =   0.5;
  quad3D8ug[1].point[0].local[Z] =   0.5;
  quad3D8ug[1].point[0].weight   =   1.0;

  quad3D8ug[2].order = 3;
  quad3D8ug[2].count = 8;
  AllocNew(quad3D8ug[2].point, TQuadPoint, quad3D8ug[2].count);

  quad3D8ug[2].point[0].local[X] =   gpug[0][0];
  quad3D8ug[2].point[0].local[Y] =   gpug[0][0];
  quad3D8ug[2].point[0].local[Z] =   gpug[0][0];
  quad3D8ug[2].point[0].weight   =   gwug[0];
  quad3D8ug[2].point[1].local[X] =   gpug[0][1];
  quad3D8ug[2].point[1].local[Y] =   gpug[0][0];
  quad3D8ug[2].point[1].local[Z] =   gpug[0][0];
  quad3D8ug[2].point[1].weight   =   gwug[0];
  quad3D8ug[2].point[2].local[X] =   gpug[0][0];
  quad3D8ug[2].point[2].local[Y] =   gpug[0][1];
  quad3D8ug[2].point[2].local[Z] =   gpug[0][0];
  quad3D8ug[2].point[2].weight   =   gwug[0];
  quad3D8ug[2].point[3].local[X] =   gpug[0][1];
  quad3D8ug[2].point[3].local[Y] =   gpug[0][1];
  quad3D8ug[2].point[3].local[Z] =   gpug[0][0];
  quad3D8ug[2].point[3].weight   =   gwug[0];
  quad3D8ug[2].point[4].local[X] =   gpug[0][0];
  quad3D8ug[2].point[4].local[Y] =   gpug[0][0];
  quad3D8ug[2].point[4].local[Z] =   gpug[0][1];
  quad3D8ug[2].point[4].weight   =   gwug[0];
  quad3D8ug[2].point[5].local[X] =   gpug[0][1];
  quad3D8ug[2].point[5].local[Y] =   gpug[0][0];
  quad3D8ug[2].point[5].local[Z] =   gpug[0][1];
  quad3D8ug[2].point[5].weight   =   gwug[0];
  quad3D8ug[2].point[6].local[X] =   gpug[0][0];
  quad3D8ug[2].point[6].local[Y] =   gpug[0][1];
  quad3D8ug[2].point[6].local[Z] =   gpug[0][1];
  quad3D8ug[2].point[6].weight   =   gwug[0];
  quad3D8ug[2].point[7].local[X] =   gpug[0][1];
  quad3D8ug[2].point[7].local[Y] =   gpug[0][1];
  quad3D8ug[2].point[7].local[Z] =   gpug[0][1];
  quad3D8ug[2].point[7].weight   =   gwug[0];

  quad3D8ug[3].order = 5;
  quad3D8ug[3].count = 27;
  AllocNew(quad3D8ug[3].point, TQuadPoint, quad3D8ug[3].count);

  quad3D8ug[3].point[0].local[X]  =  gpug[0][2];
  quad3D8ug[3].point[0].local[Y]  =  gpug[0][2];
  quad3D8ug[3].point[0].local[Z]  =  gpug[0][2];
  quad3D8ug[3].point[1].local[X]  =  0.5;
  quad3D8ug[3].point[1].local[Y]  =  gpug[0][2];
  quad3D8ug[3].point[1].local[Z]  =  gpug[0][2];
  quad3D8ug[3].point[2].local[X]  =  gpug[0][3];
  quad3D8ug[3].point[2].local[Y]  =  gpug[0][2];
  quad3D8ug[3].point[2].local[Z]  =  gpug[0][2];
  quad3D8ug[3].point[3].local[X]  =  gpug[0][2];
  quad3D8ug[3].point[3].local[Y]  =  0.5;
  quad3D8ug[3].point[3].local[Z]  =  gpug[0][2];
  quad3D8ug[3].point[4].local[X]  =  0.5;
  quad3D8ug[3].point[4].local[Y]  =  0.5;
  quad3D8ug[3].point[4].local[Z]  =  gpug[0][2];
  quad3D8ug[3].point[5].local[X]  =  gpug[0][3];
  quad3D8ug[3].point[5].local[Y]  =  0.5;
  quad3D8ug[3].point[5].local[Z]  =  gpug[0][2];
  quad3D8ug[3].point[6].local[X]  =  gpug[0][2];
  quad3D8ug[3].point[6].local[Y]  =  gpug[0][3];
  quad3D8ug[3].point[6].local[Z]  =  gpug[0][2];
  quad3D8ug[3].point[7].local[X]  =  0.5;
  quad3D8ug[3].point[7].local[Y]  =  gpug[0][3];
  quad3D8ug[3].point[7].local[Z]  =  gpug[0][2];
  quad3D8ug[3].point[8].local[X]  =  gpug[0][3];
  quad3D8ug[3].point[8].local[Y]  =  gpug[0][3];
  quad3D8ug[3].point[8].local[Z]  =  gpug[0][2];
  quad3D8ug[3].point[9].local[X]  =  gpug[0][2];
  quad3D8ug[3].point[9].local[Y]  =  gpug[0][2];
  quad3D8ug[3].point[9].local[Z]  =  0.5;
  quad3D8ug[3].point[10].local[X] =  0.5;
  quad3D8ug[3].point[10].local[Y] =  gpug[0][2];
  quad3D8ug[3].point[10].local[Z] =  0.5;
  quad3D8ug[3].point[11].local[X] =  gpug[0][3];
  quad3D8ug[3].point[11].local[Y] =  gpug[0][2];
  quad3D8ug[3].point[11].local[Z] =  0.5;
  quad3D8ug[3].point[12].local[X] =  gpug[0][2];
  quad3D8ug[3].point[12].local[Y] =  0.5;
  quad3D8ug[3].point[12].local[Z] =  0.5;
  quad3D8ug[3].point[13].local[X] =  0.5;
  quad3D8ug[3].point[13].local[Y] =  0.5;
  quad3D8ug[3].point[13].local[Z] =  0.5;
  quad3D8ug[3].point[14].local[X] =  gpug[0][3];
  quad3D8ug[3].point[14].local[Y] =  0.5;
  quad3D8ug[3].point[14].local[Z] =  0.5;
  quad3D8ug[3].point[15].local[X] =  gpug[0][2];
  quad3D8ug[3].point[15].local[Y] =  gpug[0][3];
  quad3D8ug[3].point[15].local[Z] =  0.5;
  quad3D8ug[3].point[16].local[X] =  0.5;
  quad3D8ug[3].point[16].local[Y] =  gpug[0][3];
  quad3D8ug[3].point[16].local[Z] =  0.5;
  quad3D8ug[3].point[17].local[X] =  gpug[0][3];
  quad3D8ug[3].point[17].local[Y] =  gpug[0][3];
  quad3D8ug[3].point[17].local[Z] =  0.5;
  quad3D8ug[3].point[18].local[X] =  gpug[0][2];
  quad3D8ug[3].point[18].local[Y] =  gpug[0][2];
  quad3D8ug[3].point[18].local[Z] =  gpug[0][3];
  quad3D8ug[3].point[19].local[X] =  0.5;
  quad3D8ug[3].point[19].local[Y] =  gpug[0][2];
  quad3D8ug[3].point[19].local[Z] =  gpug[0][3];
  quad3D8ug[3].point[20].local[X] =  gpug[0][3];
  quad3D8ug[3].point[20].local[Y] =  gpug[0][2];
  quad3D8ug[3].point[20].local[Z] =  gpug[0][3];
  quad3D8ug[3].point[21].local[X] =  gpug[0][2];
  quad3D8ug[3].point[21].local[Y] =  0.5;
  quad3D8ug[3].point[21].local[Z] =  gpug[0][3];
  quad3D8ug[3].point[22].local[X] =  0.5;
  quad3D8ug[3].point[22].local[Y] =  0.5;
  quad3D8ug[3].point[22].local[Z] =  gpug[0][3];
  quad3D8ug[3].point[23].local[X] =  gpug[0][3];
  quad3D8ug[3].point[23].local[Y] =  0.5;
  quad3D8ug[3].point[23].local[Z] =  gpug[0][3];
  quad3D8ug[3].point[24].local[X] =  gpug[0][2];
  quad3D8ug[3].point[24].local[Y] =  gpug[0][3];
  quad3D8ug[3].point[24].local[Z] =  gpug[0][3];
  quad3D8ug[3].point[25].local[X] =  0.5;
  quad3D8ug[3].point[25].local[Y] =  gpug[0][3];
  quad3D8ug[3].point[25].local[Z] =  gpug[0][3];
  quad3D8ug[3].point[26].local[X] =  gpug[0][3];
  quad3D8ug[3].point[26].local[Y] =  gpug[0][3];
  quad3D8ug[3].point[26].local[Z] =  gpug[0][3];
  quad3D8ug[3].point[0].weight    =  gwug[1]*gwug[1]*gwug[1];
  quad3D8ug[3].point[1].weight    =  gwug[2]*gwug[1]*gwug[1];
  quad3D8ug[3].point[2].weight    =  gwug[1]*gwug[1]*gwug[1];
  quad3D8ug[3].point[3].weight    =  gwug[1]*gwug[2]*gwug[1];
  quad3D8ug[3].point[4].weight    =  gwug[2]*gwug[2]*gwug[1];
  quad3D8ug[3].point[5].weight    =  gwug[1]*gwug[2]*gwug[1];
  quad3D8ug[3].point[6].weight    =  gwug[1]*gwug[1]*gwug[1];
  quad3D8ug[3].point[7].weight    =  gwug[2]*gwug[1]*gwug[1];
  quad3D8ug[3].point[8].weight    =  gwug[1]*gwug[1]*gwug[1];
  quad3D8ug[3].point[9].weight    =  gwug[1]*gwug[1]*gwug[2];
  quad3D8ug[3].point[10].weight   =  gwug[2]*gwug[1]*gwug[2];
  quad3D8ug[3].point[11].weight   =  gwug[1]*gwug[1]*gwug[2];
  quad3D8ug[3].point[12].weight   =  gwug[1]*gwug[2]*gwug[2];
  quad3D8ug[3].point[13].weight   =  gwug[2]*gwug[2]*gwug[2];
  quad3D8ug[3].point[14].weight   =  gwug[1]*gwug[2]*gwug[2];
  quad3D8ug[3].point[15].weight   =  gwug[1]*gwug[1]*gwug[2];
  quad3D8ug[3].point[16].weight   =  gwug[2]*gwug[1]*gwug[2];
  quad3D8ug[3].point[17].weight   =  gwug[1]*gwug[1]*gwug[2];
  quad3D8ug[3].point[18].weight   =  gwug[1]*gwug[1]*gwug[1];
  quad3D8ug[3].point[19].weight   =  gwug[2]*gwug[1]*gwug[1];
  quad3D8ug[3].point[20].weight   =  gwug[1]*gwug[1]*gwug[1];
  quad3D8ug[3].point[21].weight   =  gwug[1]*gwug[2]*gwug[1];
  quad3D8ug[3].point[22].weight   =  gwug[2]*gwug[2]*gwug[1];
  quad3D8ug[3].point[23].weight   =  gwug[1]*gwug[2]*gwug[1];
  quad3D8ug[3].point[24].weight   =  gwug[1]*gwug[1]*gwug[1];
  quad3D8ug[3].point[25].weight   =  gwug[2]*gwug[1]*gwug[1];
  quad3D8ug[3].point[26].weight   =  gwug[1]*gwug[1]*gwug[1];

  /*____ Ende UG-Schnittstelle ______________________________________________*/

  /*____ Definiere die 2D Quadraturformeln fuer Dreiecks-Elemente ___________*/

  /* vgl. Zienkiewicz S. 176					   Ordnung 1 */

  quad2D3[1].order = 1;
  quad2D3[1].count = 1;
  AllocNew(quad2D3[1].point, TQuadPoint, quad2D3[1].count);

  quad2D3[1].point[0].local[X] =   1.0/ 3.0;	/* p=(1/3,1/3,1/3)	     */
  quad2D3[1].point[0].local[Y] =   1.0/ 3.0;
  quad2D3[1].point[0].weight   =   1.0;		/* w= 1			     */

  /* vgl. Bathe S. 280						   Ordnung 2 */

  quad2D3[2].order = 2;
  quad2D3[2].count = 3;
  AllocNew(quad2D3[2].point, TQuadPoint, quad2D3[2].count);

  quad2D3[2].point[0].local[X] =   1.0/ 6.0;	/* p=(4/6,1/6,1/6)	     */
  quad2D3[2].point[0].local[Y] =   1.0/ 6.0;
  quad2D3[2].point[0].weight   =   1.0/ 3.0;	/* w= 1/3		     */
  quad2D3[2].point[1].local[X] =   4.0/ 6.0;	/* p=(1/6,4/6,1/6)	     */
  quad2D3[2].point[1].local[Y] =   1.0/ 6.0;
  quad2D3[2].point[1].weight   =   1.0/ 3.0;	/* w= 1/3		     */
  quad2D3[2].point[2].local[X] =   1.0/ 6.0;	/* p=(1/6,1/6,4/6)	     */
  quad2D3[2].point[2].local[Y] =   4.0/ 6.0;
  quad2D3[2].point[2].weight   =   1.0/ 3.0;	/* w= 1/3		     */

  /* vgl. Zienkiewicz S. 176					   Ordnung 3 */

  quad2D3[3].order = 3;
  quad2D3[3].count = 4;
  AllocNew(quad2D3[3].point, TQuadPoint, quad2D3[3].count);

  quad2D3[3].point[0].local[X] =   1.0/ 3.0;	/* p=(1/3,1/3,1/3)	     */
  quad2D3[3].point[0].local[Y] =   1.0/ 3.0;
  quad2D3[3].point[0].weight   = -27.0/48.0;	/* w=-27/48		     */
  quad2D3[3].point[1].local[X] =   0.2;		/* p=(0.6,0.2,0.2)	     */
  quad2D3[3].point[1].local[Y] =   0.2;
  quad2D3[3].point[1].weight   =  25.0/48.0;	/* w= 25/48		     */
  quad2D3[3].point[2].local[X] =   0.6;		/* p=(0.2,0.6,0.2)	     */
  quad2D3[3].point[2].local[Y] =   0.2;
  quad2D3[3].point[2].weight   =  25.0/48.0;	/* w= 25/48		     */
  quad2D3[3].point[3].local[X] =   0.2;		/* p=(0.2,0.2,0.6)	     */
  quad2D3[3].point[3].local[Y] =   0.6;
  quad2D3[3].point[3].weight   =  25.0/48.0;	/* w= 25/48		     */

  /* vgl. Bathe S. 280 bzw. Schwarz S. 121			   Ordnung 5 */
  /* Original: G.R.Cowper: "Gaussian quadrature formulas for triangles",     */
  /*	       Int. J. Num. Meth. Engng. (7), 405-408			     */

  quad2D3[4].order = 5;
  quad2D3[4].count = 7;
  AllocNew(quad2D3[4].point, TQuadPoint, quad2D3[4].count);

  quad2D3[4].point[0].local[X] = 1.0 /	3.0;
  quad2D3[4].point[0].local[Y] = 1.0 /	3.0;
  quad2D3[4].point[0].weight   = 9.0 / 40.0;
  quad2D3[4].point[1].local[X] = (  6.0 +     SQRT(15.0)) /   21.0;
  quad2D3[4].point[1].local[Y] = (  6.0 +     SQRT(15.0)) /   21.0;
  quad2D3[4].point[1].weight   = (155.0 +     SQRT(15.0)) / 1200.0;
  quad2D3[4].point[2].local[X] = (  9.0 - 2.0*SQRT(15.0)) /   21.0;
  quad2D3[4].point[2].local[Y] = (  6.0 +     SQRT(15.0)) /   21.0;
  quad2D3[4].point[2].weight   = (155.0 +     SQRT(15.0)) / 1200.0;
  quad2D3[4].point[3].local[X] = (  6.0 +     SQRT(15.0)) /   21.0;
  quad2D3[4].point[3].local[Y] = (  9.0 - 2.0*SQRT(15.0)) /   21.0;
  quad2D3[4].point[3].weight   = (155.0 +     SQRT(15.0)) / 1200.0;
  quad2D3[4].point[4].local[X] = (  6.0 -     SQRT(15.0)) /   21.0;
  quad2D3[4].point[4].local[Y] = (  6.0 -     SQRT(15.0)) /   21.0;
  quad2D3[4].point[4].weight   = (155.0 -     SQRT(15.0)) / 1200.0;
  quad2D3[4].point[5].local[X] = (  9.0 + 2.0*SQRT(15.0)) /   21.0;
  quad2D3[4].point[5].local[Y] = (  6.0 -     SQRT(15.0)) /   21.0;
  quad2D3[4].point[5].weight   = (155.0 -     SQRT(15.0)) / 1200.0;
  quad2D3[4].point[6].local[X] = (  6.0 -     SQRT(15.0)) /   21.0;
  quad2D3[4].point[6].local[Y] = (  9.0 + 2.0*SQRT(15.0)) /   21.0;
  quad2D3[4].point[6].weight   = (155.0 -     SQRT(15.0)) / 1200.0;

  /*____ Definiere die 3D Quadraturformeln fuer Tetraeder-Elemente __________*/

#ifdef	QUAD3D4_ZIENKIEWICZ

  /* vgl. Zienkiewicz S. 177						     */

  quad3D4[1].order = 1;
  quad3D4[1].count = 1;
  AllocNew(quad3D4[1].point, TQuadPoint, quad3D4[1].count);

  quad3D4[1].point[0].local[X] = 1.0/4.0;
  quad3D4[1].point[0].local[Y] = 1.0/4.0;
  quad3D4[1].point[0].local[Z] = 1.0/4.0;
  quad3D4[1].point[0].weight   = 1.0;

  quad3D4[2].order = 2;
  quad3D4[2].count = 4;
  AllocNew(quad3D4[2].point, TQuadPoint, quad3D4[2].count);

  alpha = 0.58541020;
  beta	= 0.13819660;
  quad3D4[2].point[0].local[X] = alpha;
  quad3D4[2].point[0].local[Y] = beta;
  quad3D4[2].point[0].local[Z] = beta;
  quad3D4[2].point[0].weight   = 1.0/4.0;
  quad3D4[2].point[1].local[X] = beta;
  quad3D4[2].point[1].local[Y] = alpha;
  quad3D4[2].point[1].local[Z] = beta;
  quad3D4[2].point[1].weight   = 1.0/4.0;
  quad3D4[2].point[2].local[X] = beta;
  quad3D4[2].point[2].local[Y] = beta;
  quad3D4[2].point[2].local[Z] = alpha;
  quad3D4[2].point[2].weight   = 1.0/4.0;
  quad3D4[2].point[3].local[X] = beta;
  quad3D4[2].point[3].local[Y] = beta;
  quad3D4[2].point[3].local[Z] = beta;
  quad3D4[2].point[3].weight   = 1.0/4.0;

  quad3D4[3].order = 3;
  quad3D4[3].count = 5;
  AllocNew(quad3D4[3].point, TQuadPoint, quad3D4[3].count);

  quad3D4[3].point[0].local[X] =  1.0/ 4.0;
  quad3D4[3].point[0].local[Y] =  1.0/ 4.0;
  quad3D4[3].point[0].local[Z] =  1.0/ 4.0;
  quad3D4[3].point[0].weight   = -4.0/ 5.0;
  quad3D4[3].point[1].local[X] =  1.0/ 2.0;
  quad3D4[3].point[1].local[Y] =  1.0/ 6.0;
  quad3D4[3].point[1].local[Z] =  1.0/ 6.0;
  quad3D4[3].point[1].weight   =  9.0/20.0;
  quad3D4[3].point[2].local[X] =  1.0/ 6.0;
  quad3D4[3].point[2].local[Y] =  1.0/ 2.0;
  quad3D4[3].point[2].local[Z] =  1.0/ 6.0;
  quad3D4[3].point[2].weight   =  9.0/20.0;
  quad3D4[3].point[3].local[X] =  1.0/ 6.0;
  quad3D4[3].point[3].local[Y] =  1.0/ 6.0;
  quad3D4[3].point[3].local[Z] =  1.0/ 2.0;
  quad3D4[3].point[3].weight   =  9.0/20.0;
  quad3D4[3].point[4].local[X] =  1.0/ 6.0;
  quad3D4[3].point[4].local[Y] =  1.0/ 6.0;
  quad3D4[3].point[4].local[Z] =  1.0/ 6.0;
  quad3D4[3].point[4].weight   =  9.0/20.0;

#endif	/* QUAD3D4_ZIENKIEWICZ */

#ifdef	QUAD3D4_STROUD

  /* vgl. Stroud (1971) 						     */

  quad3D4[1].order = 1;
  quad3D4[1].count = 1;
  AllocNew(quad3D4[1].point, TQuadPoint, quad3D4[1].count);

  quad3D4[1].point[0].local[X] = 0.25;
  quad3D4[1].point[0].local[Y] = 0.25;
  quad3D4[1].point[0].local[Z] = 0.25;
  quad3D4[1].point[0].weight   = 1.0;

  quad3D4[2].order = 2;
  quad3D4[2].count = 4;
  AllocNew(quad3D4[2].point, TQuadPoint, quad3D4[2].count);

  alpha = 0.58541020;
  beta	= 0.13819660;
  quad3D4[2].point[0].local[X] = alpha;
  quad3D4[2].point[0].local[Y] = beta;
  quad3D4[2].point[0].local[Z] = beta;
  quad3D4[2].point[0].weight   = 0.25;
  quad3D4[2].point[1].local[X] = beta;
  quad3D4[2].point[1].local[Y] = alpha;
  quad3D4[2].point[1].local[Z] = beta;
  quad3D4[2].point[1].weight   = 0.25;
  quad3D4[2].point[2].local[X] = beta;
  quad3D4[2].point[2].local[Y] = beta;
  quad3D4[2].point[2].local[Z] = alpha;
  quad3D4[2].point[2].weight   = 0.25;
  quad3D4[2].point[3].local[X] = beta;
  quad3D4[2].point[3].local[Y] = beta;
  quad3D4[2].point[3].local[Z] = beta;
  quad3D4[2].point[3].weight   = 0.25;

  quad3D4[3].order = 3;
  quad3D4[3].count = 8;
  AllocNew(quad3D4[3].point, TQuadPoint, quad3D4[3].count);

  quad3D4[3].point[0].local[X] =  0.0;
  quad3D4[3].point[0].local[Y] =  0.0;
  quad3D4[3].point[0].local[Z] =  0.0;
  quad3D4[3].point[0].weight   =  0.025;
  quad3D4[3].point[1].local[X] =  1.0;
  quad3D4[3].point[1].local[Y] =  0.0;
  quad3D4[3].point[1].local[Z] =  0.0;
  quad3D4[3].point[1].weight   =  0.025;
  quad3D4[3].point[2].local[X] =  0.0;
  quad3D4[3].point[2].local[Y] =  1.0;
  quad3D4[3].point[2].local[Z] =  0.0;
  quad3D4[3].point[2].weight   =  0.025;
  quad3D4[3].point[3].local[X] =  1.0;
  quad3D4[3].point[3].local[Y] =  0.0;
  quad3D4[3].point[3].local[Z] =  1.0;
  quad3D4[3].point[3].weight   =  0.025;
  quad3D4[3].point[4].local[X] =  0.333333333333;
  quad3D4[3].point[4].local[Y] =  0.333333333333;
  quad3D4[3].point[4].local[Z] =  0.0;
  quad3D4[3].point[4].weight   =  0.225;
  quad3D4[3].point[5].local[X] =  0.333333333333;
  quad3D4[3].point[5].local[Y] =  0.0;
  quad3D4[3].point[5].local[Z] =  0.333333333333;
  quad3D4[3].point[5].weight   =  0.225;
  quad3D4[3].point[6].local[X] =  0.0;
  quad3D4[3].point[6].local[Y] =  0.333333333333;
  quad3D4[3].point[6].local[Z] =  0.333333333333;
  quad3D4[3].point[6].weight   =  0.225;
  quad3D4[3].point[7].local[X] =  0.333333333333;
  quad3D4[3].point[7].local[Y] =  0.333333333333;
  quad3D4[3].point[7].local[Z] =  0.333333333333;
  quad3D4[3].point[7].weight   =  0.225;

  quad3D4[4].order = 5;
  quad3D4[4].count = 15;
  AllocNew(quad3D4[4].point, TQuadPoint, quad3D4[4].count);

  quad3D4[4].point[0].local[X] =  0.25;
  quad3D4[4].point[0].local[Y] =  0.25;
  quad3D4[4].point[0].local[Z] =  0.25;
  quad3D4[4].point[0].weight   =  A;
  quad3D4[4].point[1].local[X] =  s_1;
  quad3D4[4].point[1].local[Y] =  s_1;
  quad3D4[4].point[1].local[Z] =  s_1;
  quad3D4[4].point[1].weight   =  B_1;
  quad3D4[4].point[2].local[X] =  t_1;
  quad3D4[4].point[2].local[Y] =  s_1;
  quad3D4[4].point[2].local[Z] =  s_1;
  quad3D4[4].point[2].weight   =  B_1;
  quad3D4[4].point[3].local[X] =  s_1;
  quad3D4[4].point[3].local[Y] =  t_1;
  quad3D4[4].point[3].local[Z] =  s_1;
  quad3D4[4].point[3].weight   =  B_1;
  quad3D4[4].point[4].local[X] =  s_1;
  quad3D4[4].point[4].local[Y] =  s_1;
  quad3D4[4].point[4].local[Z] =  t_1;
  quad3D4[4].point[4].weight   =  B_1;
  quad3D4[4].point[5].local[X] =  s_2;
  quad3D4[4].point[5].local[Y] =  s_2;
  quad3D4[4].point[5].local[Z] =  s_2;
  quad3D4[4].point[5].weight   =  B_2;
  quad3D4[4].point[6].local[X] =  t_2;
  quad3D4[4].point[6].local[Y] =  s_2;
  quad3D4[4].point[6].local[Z] =  s_2;
  quad3D4[4].point[6].weight   =  B_2;
  quad3D4[4].point[7].local[X] =  s_2;
  quad3D4[4].point[7].local[Y] =  t_2;
  quad3D4[4].point[7].local[Z] =  s_2;
  quad3D4[4].point[7].weight   =  B_2;
  quad3D4[4].point[8].local[X] =  s_2;
  quad3D4[4].point[8].local[Y] =  s_2;
  quad3D4[4].point[8].local[Z] =  t_2;
  quad3D4[4].point[8].weight   =  B_2;
  quad3D4[4].point[9].local[X] =  V;
  quad3D4[4].point[9].local[Y] =  U;
  quad3D4[4].point[9].local[Z] =  U;
  quad3D4[4].point[9].weight   =  C;
  quad3D4[4].point[10].local[X] =  U;
  quad3D4[4].point[10].local[Y] =  V;
  quad3D4[4].point[10].local[Z] =  U;
  quad3D4[4].point[10].weight   =  C;
  quad3D4[4].point[11].local[X] =  U;
  quad3D4[4].point[11].local[Y] =  U;
  quad3D4[4].point[11].local[Z] =  V;
  quad3D4[4].point[11].weight   =  C;
  quad3D4[4].point[12].local[X] =  V;
  quad3D4[4].point[12].local[Y] =  V;
  quad3D4[4].point[12].local[Z] =  U;
  quad3D4[4].point[12].weight   =  C;
  quad3D4[4].point[13].local[X] =  V;
  quad3D4[4].point[13].local[Y] =  U;
  quad3D4[4].point[13].local[Z] =  V;
  quad3D4[4].point[13].weight   =  C;
  quad3D4[4].point[14].local[X] =  U;
  quad3D4[4].point[14].local[Y] =  V;
  quad3D4[4].point[14].local[Z] =  V;
  quad3D4[4].point[14].weight   =  C;

#endif	/* QUAD3D4_STROUD */

}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadDone	- Gib alle Quadraturformeln frei	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-09-97	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	QuadDone(void)
{
  TIndex	num;

  for (num=1; num<5; num++)
  {
    Free(quad1D [num].point);
    Free(quad2D3[num].point);
    Free(quad2D4[num].point);
    Free(quad3D8[num].point);
#ifdef	QUAD3D4_STROUD
    Free(quad3D4[num].point);
#endif	/* QUAD3D4_STROUD */
  }

  for (num=1; num<4; num++)
  {
#ifdef	QUAD3D4_ZIENKIEWICZ
    Free(quad3D4[num].point);
#endif	/* QUAD3D4_ZIENKIEWICZ */
    Free(quad3D8ug[num].point);
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeInit	- Initialisiere zusammengesetzte Ansaetze    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 01-03-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	ShapeInit(void)
{
  TShapeType	type;
  TIndex	o;

  for (type=ST_None; type<ST_Max; type++)
  {
    strncpy(shapeDef_[type].name, "NONE", sizeof(shapeDef_[type].name));
    shapeDef_[type].type       = type;
    shapeDef_[type].nodes      = -1;
    shapeDef_[type].funcs      = 0;

    for (o=0 ; o<MAX_ORDERS ; o++)
    shapeDef_[type].gauss[o]   = NULL;

    shapeDef_[type].dof.size   = 0;
    shapeDef_[type].dof.data   = NULL;
    shapeDef_[type].basis.size = 0;
    shapeDef_[type].basis.data = NULL;
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeDone	- Gib zusammengesetzte Ansaetze frei	     *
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

static	void	ShapeDone(void)
{
  TShapeType	type;

  for (type=ST_None; type<ST_Max; type++)
  {
    ArrayFree(shapeDef_[type].dof);
    ArrayFree(shapeDef_[type].basis);
  }
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

#if	(DIM==2)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisInit	- Definiere die 1D- und 2D Element-Typen     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 01-07-94	- P.F.: erstellt			     *
 *		01-03-95	- P.E.: angepasst fuer PANDAS		     *
 *		30-08-96	- P.E.: verwende neue Quadraturformeln	     *
 *		30-01-97	- P.E.: rotationssymmetrische Elemente	     *
 *									     *
\*---------------------------------------------------------------------------*/

void		BasisInit(void)
{
  TBasisType	type;			/* Schleifenzaehler Typ		     */

  /*____ Definiere Knotenzahl fuer die Elementtypen _________________________*/

  basisDef_[BT_None   ].nodes = 0;
  basisDef_[BT_Line2  ].nodes = 2;
  basisDef_[BT_Line3  ].nodes = 3;
  basisDef_[BT_Plate3 ].nodes = 3;
  basisDef_[BT_Plat3b ].nodes = 4;
  basisDef_[BT_Plate6 ].nodes = 6;
  basisDef_[BT_Plate4 ].nodes = 4;
  basisDef_[BT_Plate8 ].nodes = 8;
  basisDef_[BT_Plate9 ].nodes = 9;
  basisDef_[BT_ALine2 ].nodes = 2;
  basisDef_[BT_ALine3 ].nodes = 3;
  basisDef_[BT_Axial3 ].nodes = 3;
  basisDef_[BT_Axial6 ].nodes = 6;
  basisDef_[BT_Axial4 ].nodes = 4;
  basisDef_[BT_Axial8 ].nodes = 8;
  basisDef_[BT_Axial9 ].nodes = 9;

  basisDef_[BT_MapPl3 ].nodes = 3;
  basisDef_[BT_InfPl1 ].nodes = 1;
  basisDef_[BT_InfPl3 ].nodes = 3;
  basisDef_[BT_MapPl4 ].nodes = 4;
  basisDef_[BT_InfPl2 ].nodes = 2;
  basisDef_[BT_InfPl4 ].nodes = 4;
  basisDef_[BT_MapPl5 ].nodes = 5;
  basisDef_[BT_InfPl5 ].nodes = 5;

  basisDef_[BT_MapAx3 ].nodes = 3;
  basisDef_[BT_InfAx1 ].nodes = 1;
  basisDef_[BT_InfAx3 ].nodes = 3;
  basisDef_[BT_MapAx4 ].nodes = 4;
  basisDef_[BT_InfAx2 ].nodes = 2;
  basisDef_[BT_InfAx4 ].nodes = 4;
  basisDef_[BT_MapAx5 ].nodes = 5;
  basisDef_[BT_InfAx5 ].nodes = 5;

  basisDef_[BT_Q1E4   ].nodes = 4;

  /*____ Definiere Anzahl Enhanced Modes fuer die Elementtypen ______________*/

  basisDef_[BT_None   ].emodes = 0;
  basisDef_[BT_Line2  ].emodes = 0;
  basisDef_[BT_Line3  ].emodes = 0;
  basisDef_[BT_Plate3 ].emodes = 0;
  basisDef_[BT_Plat3b ].emodes = 0;
  basisDef_[BT_Plate6 ].emodes = 0;
  basisDef_[BT_Plate4 ].emodes = 0;
  basisDef_[BT_Plate8 ].emodes = 0;
  basisDef_[BT_Plate9 ].emodes = 0;
  basisDef_[BT_ALine2 ].emodes = 0;
  basisDef_[BT_ALine3 ].emodes = 0;
  basisDef_[BT_Axial3 ].emodes = 0;
  basisDef_[BT_Axial6 ].emodes = 0;
  basisDef_[BT_Axial4 ].emodes = 0;
  basisDef_[BT_Axial8 ].emodes = 0;
  basisDef_[BT_Axial9 ].emodes = 0;

  basisDef_[BT_MapPl3 ].emodes = 0;
  basisDef_[BT_InfPl1 ].emodes = 0;
  basisDef_[BT_InfPl3 ].emodes = 0;
  basisDef_[BT_MapPl4 ].emodes = 0;
  basisDef_[BT_InfPl2 ].emodes = 0;
  basisDef_[BT_InfPl4 ].emodes = 0;
  basisDef_[BT_MapPl5 ].emodes = 0;
  basisDef_[BT_InfPl5 ].emodes = 0;

  basisDef_[BT_MapAx3 ].emodes = 0;
  basisDef_[BT_InfAx1 ].emodes = 0;
  basisDef_[BT_InfAx3 ].emodes = 0;
  basisDef_[BT_MapAx4 ].emodes = 0;
  basisDef_[BT_InfAx2 ].emodes = 0;
  basisDef_[BT_InfAx4 ].emodes = 0;
  basisDef_[BT_MapAx5 ].emodes = 0;
  basisDef_[BT_InfAx5 ].emodes = 0;

  basisDef_[BT_Q1E4   ].emodes = 4;	/* 4 Innere Freiheitsgrade (a_i)     */

  /*____ Definiere Anzahl Enhanced Komponenten fuer die Elementtypen ________*/

  basisDef_[BT_None   ].ecomps = 0;
  basisDef_[BT_Line2  ].ecomps = 0;
  basisDef_[BT_Line3  ].ecomps = 0;
  basisDef_[BT_Plate3 ].ecomps = 0;
  basisDef_[BT_Plat3b ].ecomps = 0;
  basisDef_[BT_Plate6 ].ecomps = 0;
  basisDef_[BT_Plate4 ].ecomps = 0;
  basisDef_[BT_Plate8 ].ecomps = 0;
  basisDef_[BT_Plate9 ].ecomps = 0;
  basisDef_[BT_ALine2 ].ecomps = 0;
  basisDef_[BT_ALine3 ].ecomps = 0;
  basisDef_[BT_Axial3 ].ecomps = 0;
  basisDef_[BT_Axial6 ].ecomps = 0;
  basisDef_[BT_Axial4 ].ecomps = 0;
  basisDef_[BT_Axial8 ].ecomps = 0;
  basisDef_[BT_Axial9 ].ecomps = 0;

  basisDef_[BT_MapPl3 ].ecomps = 0;
  basisDef_[BT_InfPl1 ].ecomps = 0;
  basisDef_[BT_InfPl3 ].ecomps = 0;
  basisDef_[BT_MapPl4 ].ecomps = 0;
  basisDef_[BT_InfPl2 ].ecomps = 0;
  basisDef_[BT_InfPl4 ].ecomps = 0;
  basisDef_[BT_MapPl5 ].ecomps = 0;
  basisDef_[BT_InfPl5 ].ecomps = 0;

  basisDef_[BT_MapAx3 ].ecomps = 0;
  basisDef_[BT_InfAx1 ].ecomps = 0;
  basisDef_[BT_InfAx3 ].ecomps = 0;
  basisDef_[BT_MapAx4 ].ecomps = 0;
  basisDef_[BT_InfAx2 ].ecomps = 0;
  basisDef_[BT_InfAx4 ].ecomps = 0;
  basisDef_[BT_MapAx5 ].ecomps = 0;
  basisDef_[BT_InfAx5 ].ecomps = 0;

  basisDef_[BT_Q1E4   ].ecomps = 3;	/* 3 Komp. des 2D-Verzerrungstensors */

  /*____ Definiere Name/Typ   fuer die Elementtypen _________________________*/

  strcpy(basisDef_[BT_None   ].name, "none");
  strcpy(basisDef_[BT_Line2  ].name, "line2");
  strcpy(basisDef_[BT_Line3  ].name, "line3");
  strcpy(basisDef_[BT_Plate3 ].name, "plate3");
  strcpy(basisDef_[BT_Plat3b ].name, "plat3b");
  strcpy(basisDef_[BT_Plate6 ].name, "plate6");
  strcpy(basisDef_[BT_Plate4 ].name, "plate4");
  strcpy(basisDef_[BT_Plate8 ].name, "plate8");
  strcpy(basisDef_[BT_Plate9 ].name, "plate9");
  strcpy(basisDef_[BT_ALine2 ].name, "aline2");
  strcpy(basisDef_[BT_ALine3 ].name, "aline3");
  strcpy(basisDef_[BT_Axial3 ].name, "axial3");
  strcpy(basisDef_[BT_Axial6 ].name, "axial6");
  strcpy(basisDef_[BT_Axial4 ].name, "axial4");
  strcpy(basisDef_[BT_Axial8 ].name, "axial8");
  strcpy(basisDef_[BT_Axial9 ].name, "axial9");

  strcpy(basisDef_[BT_MapPl3 ].name, "mappl3");
  strcpy(basisDef_[BT_InfPl1 ].name, "infpl1");
  strcpy(basisDef_[BT_InfPl3 ].name, "infpl3");
  strcpy(basisDef_[BT_MapPl4 ].name, "mappl4");
  strcpy(basisDef_[BT_InfPl2 ].name, "infpl2");
  strcpy(basisDef_[BT_InfPl4 ].name, "infpl4");
  strcpy(basisDef_[BT_MapPl5 ].name, "mappl5");
  strcpy(basisDef_[BT_InfPl5 ].name, "infpl5");

  strcpy(basisDef_[BT_MapAx3 ].name, "mapax3");
  strcpy(basisDef_[BT_InfAx1 ].name, "infax1");
  strcpy(basisDef_[BT_InfAx3 ].name, "infax3");
  strcpy(basisDef_[BT_MapAx4 ].name, "mapax4");
  strcpy(basisDef_[BT_InfAx2 ].name, "infax2");
  strcpy(basisDef_[BT_InfAx4 ].name, "infax4");
  strcpy(basisDef_[BT_MapAx5 ].name, "mapax5");
  strcpy(basisDef_[BT_InfAx5 ].name, "infax5");

  strcpy(basisDef_[BT_Q1E4   ].name, "q1e4");

  for (type=BT_None; type<BT_Max; type++)
    basisDef_[type].type = type;

  /*____ Definiere Quadraturtypen fuer die Elementtypen _____________________*/

  basisDef_[BT_None   ].quad   = QT_None;
  basisDef_[BT_Line2  ].quad   = QT_1D;
  basisDef_[BT_Line3  ].quad   = QT_1D;
  basisDef_[BT_Plate3 ].quad   = QT_2D3;
  basisDef_[BT_Plat3b ].quad   = QT_2D3;
  basisDef_[BT_Plate6 ].quad   = QT_2D3;
  basisDef_[BT_Plate4 ].quad   = QT_2D4;
  basisDef_[BT_Plate8 ].quad   = QT_2D4;
  basisDef_[BT_Plate9 ].quad   = QT_2D4;
  basisDef_[BT_ALine2 ].quad   = QT_1D;
  basisDef_[BT_ALine3 ].quad   = QT_1D;
  basisDef_[BT_Axial3 ].quad   = QT_2D3;
  basisDef_[BT_Axial6 ].quad   = QT_2D3;
  basisDef_[BT_Axial4 ].quad   = QT_2D4;
  basisDef_[BT_Axial8 ].quad   = QT_2D4;
  basisDef_[BT_Axial9 ].quad   = QT_2D4;

  basisDef_[BT_MapPl3 ].quad   = QT_2D4;
  basisDef_[BT_InfPl1 ].quad   = QT_2D4;
  basisDef_[BT_InfPl3 ].quad   = QT_2D4;
  basisDef_[BT_MapPl4 ].quad   = QT_2D4;
  basisDef_[BT_InfPl2 ].quad   = QT_2D4;
  basisDef_[BT_InfPl4 ].quad   = QT_2D4;
  basisDef_[BT_MapPl5 ].quad   = QT_2D4;
  basisDef_[BT_InfPl5 ].quad   = QT_2D4;

  basisDef_[BT_MapAx3 ].quad   = QT_2D4;
  basisDef_[BT_InfAx1 ].quad   = QT_2D4;
  basisDef_[BT_InfAx3 ].quad   = QT_2D4;
  basisDef_[BT_MapAx4 ].quad   = QT_2D4;
  basisDef_[BT_InfAx2 ].quad   = QT_2D4;
  basisDef_[BT_InfAx4 ].quad   = QT_2D4;
  basisDef_[BT_MapAx5 ].quad   = QT_2D4;
  basisDef_[BT_InfAx5 ].quad   = QT_2D4;

  basisDef_[BT_Q1E4   ].quad   = QT_2D4;

  basisDef_[BT_None   ].quadb  = QT_None;
  basisDef_[BT_Line2  ].quadb  = QT_None;
  basisDef_[BT_Line3  ].quadb  = QT_None;
  basisDef_[BT_Plate3 ].quadb  = QT_1D;
  basisDef_[BT_Plat3b ].quadb  = QT_1D;
  basisDef_[BT_Plate6 ].quadb  = QT_1D;
  basisDef_[BT_Plate4 ].quadb  = QT_1D;
  basisDef_[BT_Plate8 ].quadb  = QT_1D;
  basisDef_[BT_Plate9 ].quadb  = QT_1D;
  basisDef_[BT_ALine2 ].quadb  = QT_None;
  basisDef_[BT_ALine3 ].quadb  = QT_None;
  basisDef_[BT_Axial3 ].quadb  = QT_1D;
  basisDef_[BT_Axial6 ].quadb  = QT_1D;
  basisDef_[BT_Axial4 ].quadb  = QT_1D;
  basisDef_[BT_Axial8 ].quadb  = QT_1D;
  basisDef_[BT_Axial9 ].quadb  = QT_1D;

  basisDef_[BT_MapPl3 ].quadb  = QT_1D;
  basisDef_[BT_InfPl1 ].quadb  = QT_1D;
  basisDef_[BT_InfPl3 ].quadb  = QT_1D;
  basisDef_[BT_MapPl4 ].quadb  = QT_1D;
  basisDef_[BT_InfPl2 ].quadb  = QT_1D;
  basisDef_[BT_InfPl4 ].quadb  = QT_1D;
  basisDef_[BT_MapPl5 ].quadb  = QT_1D;
  basisDef_[BT_InfPl5 ].quadb  = QT_1D;

  basisDef_[BT_MapAx3 ].quadb  = QT_1D;
  basisDef_[BT_InfAx1 ].quadb  = QT_1D;
  basisDef_[BT_InfAx3 ].quadb  = QT_1D;
  basisDef_[BT_MapAx4 ].quadb  = QT_1D;
  basisDef_[BT_InfAx2 ].quadb  = QT_1D;
  basisDef_[BT_InfAx4 ].quadb  = QT_1D;
  basisDef_[BT_MapAx5 ].quadb  = QT_1D;
  basisDef_[BT_InfAx5 ].quadb  = QT_1D;

  basisDef_[BT_Q1E4   ].quadb  = QT_1D;

  /*____ Definiere Formfunktionen fuer die Elementtypen _____________________*/

  basisDef_[BT_None   ].eval   = NULL;
  basisDef_[BT_Line2  ].eval   = BasisLine2;
  basisDef_[BT_Line3  ].eval   = BasisLine3;
  basisDef_[BT_Plate3 ].eval   = BasisPlate3;
  basisDef_[BT_Plat3b ].eval   = BasisPlat3b;
  basisDef_[BT_Plate6 ].eval   = BasisPlate6;
  basisDef_[BT_Plate4 ].eval   = BasisPlate4;
  basisDef_[BT_Plate8 ].eval   = BasisPlate8;
  basisDef_[BT_Plate9 ].eval   = BasisPlate9;
  basisDef_[BT_ALine2 ].eval   = BasisLine2;
  basisDef_[BT_ALine3 ].eval   = BasisLine3;
  basisDef_[BT_Axial3 ].eval   = BasisPlate3;
  basisDef_[BT_Axial6 ].eval   = BasisPlate6;
  basisDef_[BT_Axial4 ].eval   = BasisPlate4;
  basisDef_[BT_Axial8 ].eval   = BasisPlate8;
  basisDef_[BT_Axial9 ].eval   = BasisPlate9;

  basisDef_[BT_MapPl3 ].eval   = BasisMapPl3;
  basisDef_[BT_InfPl1 ].eval   = BasisInfPl1;
  basisDef_[BT_InfPl3 ].eval   = BasisInfPl3;
  basisDef_[BT_MapPl4 ].eval   = BasisMapPl4;
  basisDef_[BT_InfPl2 ].eval   = BasisInfPl2;
  basisDef_[BT_InfPl4 ].eval   = BasisInfPl4;
  basisDef_[BT_MapPl5 ].eval   = BasisMapPl5;
  basisDef_[BT_InfPl5 ].eval   = BasisInfPl5;

  basisDef_[BT_MapAx3 ].eval   = BasisMapPl3;
  basisDef_[BT_InfAx1 ].eval   = BasisInfPl1;
  basisDef_[BT_InfAx3 ].eval   = BasisInfPl3;
  basisDef_[BT_MapAx4 ].eval   = BasisMapPl4;
  basisDef_[BT_InfAx2 ].eval   = BasisInfPl2;
  basisDef_[BT_InfAx4 ].eval   = BasisInfPl4;
  basisDef_[BT_MapAx5 ].eval   = BasisMapPl5;
  basisDef_[BT_InfAx5 ].eval   = BasisInfPl5;

  basisDef_[BT_Q1E4   ].eval   = BasisQ1E4;

  /*____ Definiere Randknotenzahl fuer die Elementtypen _____________________*/

  basisDef_[BT_None   ].nodesb = 0;
  basisDef_[BT_Line2  ].nodesb = 0;
  basisDef_[BT_Line3  ].nodesb = 0;
  basisDef_[BT_Plate3 ].nodesb = 2;
  basisDef_[BT_Plat3b ].nodesb = 2;
  basisDef_[BT_Plate6 ].nodesb = 3;
  basisDef_[BT_Plate4 ].nodesb = 2;
  basisDef_[BT_Plate8 ].nodesb = 3;
  basisDef_[BT_Plate9 ].nodesb = 3;
  basisDef_[BT_ALine2 ].nodesb = 0;
  basisDef_[BT_ALine3 ].nodesb = 0;
  basisDef_[BT_Axial3 ].nodesb = 2;
  basisDef_[BT_Axial6 ].nodesb = 3;
  basisDef_[BT_Axial4 ].nodesb = 2;
  basisDef_[BT_Axial8 ].nodesb = 3;
  basisDef_[BT_Axial9 ].nodesb = 3;

  basisDef_[BT_MapPl3 ].nodesb = 0;
  basisDef_[BT_InfPl1 ].nodesb = 0;
  basisDef_[BT_InfPl3 ].nodesb = 0;
  basisDef_[BT_MapPl4 ].nodesb = 2; /* enable integration of element edge (vdb) */
  basisDef_[BT_InfPl2 ].nodesb = 0; 
  basisDef_[BT_InfPl4 ].nodesb = 2; /* enable integration of element edge (vdb) */
  basisDef_[BT_MapPl5 ].nodesb = 3; /* enable integration of element edge (vdb) */
  basisDef_[BT_InfPl5 ].nodesb = 3; /* enable integration of element edge (vdb) */

  basisDef_[BT_MapAx3 ].nodesb = 0;
  basisDef_[BT_InfAx1 ].nodesb = 0;
  basisDef_[BT_InfAx3 ].nodesb = 0;
  basisDef_[BT_MapAx4 ].nodesb = 0;
  basisDef_[BT_InfAx2 ].nodesb = 0;
  basisDef_[BT_InfAx4 ].nodesb = 0;
  basisDef_[BT_MapAx5 ].nodesb = 0;
  basisDef_[BT_InfAx5 ].nodesb = 0;

  basisDef_[BT_Q1E4   ].nodesb = 2;

  /*____ Definiere Randfunktionen fuer die Elementtypen _____________________*/

  basisDef_[BT_None   ].evalb  = NULL;
  basisDef_[BT_Line2  ].evalb  = NULL;
  basisDef_[BT_Line3  ].evalb  = NULL;
  basisDef_[BT_Plate3 ].evalb  = BasisLine2;
  basisDef_[BT_Plat3b ].evalb  = BasisLine2;
  basisDef_[BT_Plate6 ].evalb  = BasisLine3;
  basisDef_[BT_Plate4 ].evalb  = BasisLine2;
  basisDef_[BT_Plate8 ].evalb  = BasisLine3;
  basisDef_[BT_Plate9 ].evalb  = BasisLine3;
  basisDef_[BT_ALine2 ].evalb  = NULL;
  basisDef_[BT_ALine3 ].evalb  = NULL;
  basisDef_[BT_Axial3 ].evalb  = BasisLine2;
  basisDef_[BT_Axial6 ].evalb  = BasisLine3;
  basisDef_[BT_Axial4 ].evalb  = BasisLine2;
  basisDef_[BT_Axial8 ].evalb  = BasisLine3;
  basisDef_[BT_Axial9 ].evalb  = BasisLine3;

  basisDef_[BT_MapPl3 ].evalb  = NULL;
  basisDef_[BT_InfPl1 ].evalb  = NULL;
  basisDef_[BT_InfPl3 ].evalb  = NULL;
  basisDef_[BT_MapPl4 ].evalb  = BasisLine2;    /* enable integration of element edge (vdb) */
  basisDef_[BT_InfPl2 ].evalb  = NULL;
  basisDef_[BT_InfPl4 ].evalb  = BasisLine2;    /* enable integration of element edge (vdb) */
  basisDef_[BT_MapPl5 ].evalb  = BasisLine3;    /* enable integration of element edge (vdb) */
  basisDef_[BT_InfPl5 ].evalb  = BasisLine3;    /* enable integration of element edge (vdb) */

  basisDef_[BT_MapAx3 ].evalb  = NULL;
  basisDef_[BT_InfAx1 ].evalb  = NULL;
  basisDef_[BT_InfAx3 ].evalb  = NULL;
  basisDef_[BT_MapAx4 ].evalb  = NULL;
  basisDef_[BT_InfAx2 ].evalb  = NULL;
  basisDef_[BT_InfAx4 ].evalb  = NULL;
  basisDef_[BT_MapAx5 ].evalb  = NULL;
  basisDef_[BT_InfAx5 ].evalb  = NULL;

  basisDef_[BT_Q1E4   ].evalb  = BasisLine2;

  /*____ Definiere Kantenlisten fuer die Elementtypen _______________________*/

  basisDef_[BT_Line2  ].edge   =  &line2Edge;
  basisDef_[BT_Line3  ].edge   =  &line3Edge;
  basisDef_[BT_Plate3 ].edge   = &plate3Edge;
  basisDef_[BT_Plat3b ].edge   = &plate3Edge;
  basisDef_[BT_Plate6 ].edge   = &plate6Edge;
  basisDef_[BT_Plate4 ].edge   = &plate4Edge;
  basisDef_[BT_Plate8 ].edge   = &plate8Edge;
  basisDef_[BT_Plate9 ].edge   = &plate8Edge;
  basisDef_[BT_ALine2 ].edge   =  &line2Edge;
  basisDef_[BT_ALine3 ].edge   =  &line3Edge;
  basisDef_[BT_Axial3 ].edge   = &plate3Edge;
  basisDef_[BT_Axial6 ].edge   = &plate6Edge;
  basisDef_[BT_Axial4 ].edge   = &plate4Edge;
  basisDef_[BT_Axial8 ].edge   = &plate8Edge;
  basisDef_[BT_Axial9 ].edge   = &plate8Edge;

  basisDef_[BT_MapPl3 ].edge   = &infpl3Edge;
  basisDef_[BT_InfPl1 ].edge   = &infpl1Edge;
  basisDef_[BT_InfPl3 ].edge   = &infpl3Edge;
  basisDef_[BT_MapPl4 ].edge   = &infpl4Edge;
  basisDef_[BT_InfPl2 ].edge   = &infpl2Edge;
  basisDef_[BT_InfPl4 ].edge   = &infpl4Edge;
  basisDef_[BT_MapPl5 ].edge   = &infpl5Edge;
  basisDef_[BT_InfPl5 ].edge   = &infpl5Edge;

  basisDef_[BT_MapAx3 ].edge   = &infpl3Edge;
  basisDef_[BT_InfAx1 ].edge   = &infpl1Edge;
  basisDef_[BT_InfAx3 ].edge   = &infpl3Edge;
  basisDef_[BT_MapAx4 ].edge   = &infpl4Edge;
  basisDef_[BT_InfAx2 ].edge   = &infpl2Edge;
  basisDef_[BT_InfAx4 ].edge   = &infpl4Edge;
  basisDef_[BT_MapAx5 ].edge   = &infpl5Edge;
  basisDef_[BT_InfAx5 ].edge   = &infpl5Edge;

  basisDef_[BT_Q1E4   ].edge   = &plate4Edge;

  /*____ Definiere die Flags fuer Rotationssymmetrie ________________________*/

  basisDef_[BT_Line2  ].axial  = FALSE;
  basisDef_[BT_Line3  ].axial  = FALSE;
  basisDef_[BT_Plate3 ].axial  = FALSE;
  basisDef_[BT_Plat3b ].axial  = FALSE;
  basisDef_[BT_Plate6 ].axial  = FALSE;
  basisDef_[BT_Plate4 ].axial  = FALSE;
  basisDef_[BT_Plate8 ].axial  = FALSE;
  basisDef_[BT_Plate9 ].axial  = FALSE;
  basisDef_[BT_ALine2 ].axial  = TRUE;
  basisDef_[BT_ALine3 ].axial  = TRUE;
  basisDef_[BT_Axial3 ].axial  = TRUE;
  basisDef_[BT_Axial6 ].axial  = TRUE;
  basisDef_[BT_Axial4 ].axial  = TRUE;
  basisDef_[BT_Axial8 ].axial  = TRUE;
  basisDef_[BT_Axial9 ].axial  = TRUE;

  basisDef_[BT_MapPl3 ].axial  = FALSE;
  basisDef_[BT_InfPl1 ].axial  = FALSE;
  basisDef_[BT_InfPl3 ].axial  = FALSE;
  basisDef_[BT_MapPl4 ].axial  = FALSE;
  basisDef_[BT_InfPl2 ].axial  = FALSE;
  basisDef_[BT_InfPl4 ].axial  = FALSE;
  basisDef_[BT_MapPl5 ].axial  = FALSE;
  basisDef_[BT_InfPl5 ].axial  = FALSE;

  basisDef_[BT_MapAx3 ].axial  = TRUE;
  basisDef_[BT_InfAx1 ].axial  = TRUE;
  basisDef_[BT_InfAx3 ].axial  = TRUE;
  basisDef_[BT_MapAx4 ].axial  = TRUE;
  basisDef_[BT_InfAx2 ].axial  = TRUE;
  basisDef_[BT_InfAx4 ].axial  = TRUE;
  basisDef_[BT_MapAx5 ].axial  = TRUE;
  basisDef_[BT_InfAx5 ].axial  = TRUE;

  basisDef_[BT_Q1E4   ].axial  = FALSE;

  /*____ Initialisiere die Quadraturformeln _________________________________*/

  QuadInit();

  /*____ Initialisiere die zusammengesetzten Formfunktionen _________________*/

  ShapeInit();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeTransEval	- Berechne globale Koordinaten & Geom.transf.*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		refconf   (i  ) - arbeite auf Referenzkonfiguration?	     *
 *		local	  (i  ) - lokale  Position			     *
 *		global	  (  o) - globale Position			     *
 *		det	  (  o) - Jacobi-Determinante	der Transformation   *
 *		inv	  (  o) - inverse Jacobi-Matrix der Transformation   *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x, y   *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 01-07-94	- P.F.: erstellt (BasisGlobal)		     *
 *		01-03-96	- P.E.: Benutzung nur zur Geometrie-Transf.  *
 *		14-05-97	- P.E.: Rueckgabewert ist "ok" statt "nodes" *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		ShapeTransEval(
PElem		elem,			/* Element			     */
TBool		refconf,		/* Referenzkonfiguration?	     */
TCoord		local,			/* lokale  Position		     */
TCoord		global,			/* globale Position		     */
PValue		det,			/* Jacobi-Determinante		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y    */
{
  TCount	nodes;			/* Knotenzahl			     */
  TCoord	shape[MAX_NODES];	/* Ableitungen Formfunktionen u,v    */
  TValue	x  , y	;		/* Globale Koordinaten		     */
  TValue	x_u, x_v;		/* Ableitungen von  x		     */
  TValue	y_u, y_v;		/* Ableitungen von  y		     */
  TIndex	i  , j;			/* Schleifenzaehler		     */
  FBasisEval	eval;			/* Auswertungsfunktion		     */
  PValue	pos;			/* Knotenposition Ref./akt.	     */

  /*___ Groessen fuer Trafo der enhancden Matrix ____________________________*/

  TValue	u , v;			/* Lokale Koordinaten		     */
  TValue	u0, v0, u0p, v0p, u0m, v0m;
  TValue	shp_u0[4], shp_v0[4];
  TValue	J11, J12;
  TValue	J21, J22;
  TValue	shape0[4][2];
  TValue	t1, t2, t4, t5, t7, t8, t11, t16, t17, t19, t25, t33;

  /*____ Loesche Transformationsmatrix (da sonst nicht definiert!) __________*/

  for (i=0 ; i<DIM ; i++)
    for (j=0 ; j<DIM ; j++)
      inv[i][j] = ZERO;

  /*____ Berechne Formfunktion der Geometrie-Transformation _________________*/

  eval	= ShapeTrans(elem->shape)->eval;	/* Funktionszeiger holen     */

  AssertFatal((eval != NULL), (TXT("ShapeTransEval(): basis function undefined")));

  nodes = eval(local, inv, value, shape, deriv);

  /*____ Berechne globale Koordinaten und deren Ableitungen _________________*/

  x = x_u = x_v = ZERO;
  y = y_u = y_v = ZERO;

  if (refconf)
  {
    for (i=0 ; i<nodes ; i++)
    {
      pos  = ElemNode(elem, i)->ref;

      x   += value[i]	 * pos[X];
      x_u += shape[i][X] * pos[X];
      x_v += shape[i][Y] * pos[X];

      y   += value[i]	 * pos[Y];
      y_u += shape[i][X] * pos[Y];
      y_v += shape[i][Y] * pos[Y];
    }
  }
  else
  {
    for (i=0 ; i<nodes ; i++)
    {
      pos  = ElemNode(elem, i)->act;

      x   += value[i]	 * pos[X];
      x_u += shape[i][X] * pos[X];
      x_v += shape[i][Y] * pos[X];

      y   += value[i]	 * pos[Y];
      y_u += shape[i][X] * pos[Y];
      y_v += shape[i][Y] * pos[Y];
    }
  }

  /*____ Kopiere globale Position ___________________________________________*/

  global[X] = x;
  global[Y] = y;

  /*____ Berechne Determinante und Inverse der Jacobi-Matrix ________________*/

  *det	    =  x_u*y_v - x_v*y_u;		/* Jacobi-Determinante	     */

  if (*det == ZERO)
  {
    Error((TXT("ShapeTransEval: Jacobian determinant = 0")));
    ElemPrintInfo(elem, 9, TRUE);
    return FALSE;
  }

  if (*det < ZERO)
  {
    Error((TXT("ShapeTransEval: Jacobian determinant < 0")));
    ElemPrintInfo(elem, 9, TRUE);
  }

  inv[X][X] =  y_v / *det;			/* Inverse der Jacobi-Matrix */
  inv[Y][X] = -x_v / *det;
  inv[X][Y] = -y_u / *det;
  inv[Y][Y] =  x_u / *det;

  /*____ Ist es ein Dreieck? Dann Determinante halbieren! ___________________*/

  if (eval == BasisPlate3			/* Die "Determinante" ist nun*/
   || eval == BasisPlate6			/* die Flaeche des Elementes!*/
   || eval == BasisPlat3b)
    *det /= 2.0;

  /*____ Rotationssymmetrie? Dann mit Radius multiplizieren! ________________*/

  if (ShapeTrans(elem->shape)->axial)
    *det *= global[X];

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<nodes; i++)
  {
    deriv[i][X] = inv[X][X]*shape[i][X] + inv[X][Y]*shape[i][Y];
    deriv[i][Y] = inv[Y][X]*shape[i][X] + inv[Y][Y]*shape[i][Y];
  }

  /*____ Berechene Komponenten der Jacobi-Matrix (am Elementmittelpunkt) ____*/
  
  if (ShapeTrans(elem->shape)->emodes != 0 &&
      ShapeTrans(elem->shape)->ecomps != 0)
  {
    u  = local[X];		v  = local[Y];
    u0 =      0.0;		v0 =      0.0;

    u0p = (1+u0)/2.0;	v0p = (1+v0)/2.0;
    u0m = (1-u0)/2.0;	v0m = (1-v0)/2.0;

    shp_u0[0] =  v0p/2.0;	  shp_v0[0] =  u0p/2.0;
    shp_u0[1] = -v0p/2.0;	  shp_v0[1] =  u0m/2.0;
    shp_u0[2] = -v0m/2.0;	  shp_v0[2] = -u0m/2.0;
    shp_u0[3] =  v0m/2.0;	  shp_v0[3] = -u0p/2.0;

    for (i=0; i<nodes; i++)
    {
      shape0[i][X] = shp_u0[i];
      shape0[i][Y] = shp_v0[i];
    }

    J11 = J12 = ZERO;
    J21 = J22 = ZERO;

    for (i=0 ; i<nodes ; i++)
    {
      pos  = ElemNode(elem, i)->ref;

      J11 += shape0[i][X] * pos[X];
      J12 += shape0[i][Y] * pos[X];

      J21 += shape0[i][X] * pos[Y];
      J22 += shape0[i][Y] * pos[Y];
    }
  }

  /*____ Berechne Enhanced Modes fuer die Komponenten des Verz.tensors ______*/
  /*____ globale Werte mit J_o^T * M * J_o transformiert ____________________*/

  if (ShapeTrans(elem->shape)->emodes == 4 &&		/* q1e4 */
      ShapeTrans(elem->shape)->ecomps == 3)
  {

    t1 = J22*J22;   t2 = J11*J11;   t4 = J12*J21;      t5 = J11*J22;
    t7 = J21*J21;   t8 = J12*J12;   

    if (FABS(t2*t1-2.0*t4*t5+t7*t8) > MACHEPS)
      t11 = 1/(t2*t1-2.0*t4*t5+t7*t8);
    else
     Fatal(("Fehler bei Trafo der enh. Verzerrungen")); 

    t16 = J21*J22;  t17 = t11*u;       t19 = t11*v;       
    t25 = J11*J12;  t33 = (t4+t5)*t11;

    value[4]  = t1*t11*u;
    value[5]  = t7*t11*v;
    value[6]  = -2.0*t16*t17;
    value[7]  = -2.0*t16*t19;
    value[8]  = t8*t11*u;
    value[9]  = t2*t11*v;
    value[10] = -2.0*t25*t17;
    value[11] = -2.0*t25*t19;
    value[12] = -J22*J12*t17;
    value[13] = -J21*J11*t19;
    value[14] = t33*u;
    value[15] = t33*v;
  }
  else if (ShapeTrans(elem->shape)->emodes != 0 &&
      	   ShapeTrans(elem->shape)->ecomps != 0)
    Fatal(("Trafo.-beziehungen fuer enh. Ans.-funkt. fehlen!!"));

  return TRUE;
}

#elif	(DIM==3)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisInit	- Definiere Element-Typen und Gauss-Knoten   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 01-07-94	- P.F.: erstellt			     *
 *		01-03-95	- P.E.: angepasst fuer PANDAS		     *
 *		30-08-96	- P.E.: verwende neue Quadraturformeln	     *
 *		17-02-98	- G.E.: auch PLATE[3|6], wg. Randintegral    *
 *									     *
\*---------------------------------------------------------------------------*/

void		BasisInit(void)
{
  TBasisType	type;			/* Schleifenzaehler Typ		     */

  /*____ Definiere Knotenzahl fuer die Elementtypen _________________________*/

  basisDef_[BT_None   ].nodes = 0;
  basisDef_[BT_Plate3 ].nodes = 3;
  basisDef_[BT_Plate6 ].nodes = 6;
  basisDef_[BT_Tetra4 ].nodes = 4;
  basisDef_[BT_Tet4b  ].nodes = 5;
  basisDef_[BT_Tetra10].nodes = 10;
  basisDef_[BT_Brick8 ].nodes = 8;
  basisDef_[BT_Brick20].nodes = 20;
  basisDef_[BT_Brick27].nodes = 27;

  basisDef_[BT_UGtet4 ].nodes = 4;
  basisDef_[BT_UGtet10].nodes = 10;
  basisDef_[BT_UGbri8 ].nodes = 8;
  basisDef_[BT_UGbri20].nodes = 20;

  basisDef_[BT_InfBr12].nodes = 12;
  basisDef_[BT_MapBr12].nodes = 12;

  basisDef_[BT_InfBr8].nodes = 8;
  basisDef_[BT_MapBr8].nodes = 8;
    
  /*____ Definiere Name/Typ   fuer die Elementtypen _________________________*/

  strcpy(basisDef_[BT_None   ].name, "none");
  strcpy(basisDef_[BT_Plate3 ].name, "plate3");
  strcpy(basisDef_[BT_Plate6 ].name, "plate6");
  strcpy(basisDef_[BT_Tetra4 ].name, "tetra4");
  strcpy(basisDef_[BT_Tet4b  ].name, "tet4b");
  strcpy(basisDef_[BT_Tetra10].name, "tetra10");
  strcpy(basisDef_[BT_Brick8 ].name, "brick8");
  strcpy(basisDef_[BT_Brick20].name, "brick20");
  strcpy(basisDef_[BT_Brick27].name, "brick27");

  strcpy(basisDef_[BT_UGtet4 ].name, "ugtet4");
  strcpy(basisDef_[BT_UGtet10].name, "ugtet10");
  strcpy(basisDef_[BT_UGbri8 ].name, "ugbri8");
  strcpy(basisDef_[BT_UGbri20].name, "ugbri20");

  strcpy(basisDef_[BT_InfBr12].name, "infbr12");
  strcpy(basisDef_[BT_MapBr12].name, "mapbr12");

  strcpy(basisDef_[BT_InfBr8].name, "infbr8");
  strcpy(basisDef_[BT_MapBr8].name, "mapbr8");

  for (type=BT_None; type<BT_Max; type++)
    basisDef_[type].type = type;

  /*____ Definiere Quadraturtypen fuer die Elementtypen _____________________*/

  basisDef_[BT_None   ].quad   = QT_None;
  basisDef_[BT_Plate3 ].quad   = QT_2D3;
  basisDef_[BT_Plate6 ].quad   = QT_2D3;
  basisDef_[BT_Tetra4 ].quad   = QT_3D4;
  basisDef_[BT_Tet4b  ].quad   = QT_3D4;
  basisDef_[BT_Tetra10].quad   = QT_3D4;
  basisDef_[BT_Brick8 ].quad   = QT_3D8;
  basisDef_[BT_Brick20].quad   = QT_3D8;
  basisDef_[BT_Brick27].quad   = QT_3D8;

  basisDef_[BT_UGtet4 ].quad   = QT_3D4;
  basisDef_[BT_UGtet10].quad   = QT_3D4;
  basisDef_[BT_UGbri8 ].quad   = QT_3D8ug;
  basisDef_[BT_UGbri20].quad   = QT_3D8ug;

  basisDef_[BT_InfBr12].quad   = QT_3D8;
  basisDef_[BT_MapBr12].quad   = QT_3D8;

  basisDef_[BT_InfBr8].quad   = QT_3D8;
  basisDef_[BT_MapBr8].quad   = QT_3D8;

  basisDef_[BT_None   ].quadb  = QT_None;
  basisDef_[BT_Plate3 ].quadb  = QT_1D;
  basisDef_[BT_Plate6 ].quadb  = QT_1D;
  basisDef_[BT_Tetra4 ].quadb  = QT_2D3;
  basisDef_[BT_Tet4b  ].quadb  = QT_2D3;
  basisDef_[BT_Tetra10].quadb  = QT_2D3;
  basisDef_[BT_Brick8 ].quadb  = QT_2D4;
  basisDef_[BT_Brick20].quadb  = QT_2D4;
  basisDef_[BT_Brick27].quadb  = QT_2D4;

  basisDef_[BT_UGtet4 ].quadb  = QT_2D3;
  basisDef_[BT_UGtet10].quadb  = QT_2D3;
  basisDef_[BT_UGbri8 ].quadb  = QT_2D4;
  basisDef_[BT_UGbri20].quadb  = QT_2D4;

  basisDef_[BT_InfBr12].quadb  = QT_2D4;
  basisDef_[BT_MapBr12].quadb  = QT_2D4;

  basisDef_[BT_InfBr8].quadb  = QT_2D4;
  basisDef_[BT_MapBr8].quadb  = QT_2D4;
    
  /*____ Definiere Formfunktionen fuer die Elementtypen _____________________*/

  basisDef_[BT_None   ].eval   = NULL;
  basisDef_[BT_Plate3 ].eval   = BasisPlate3;
  basisDef_[BT_Plate6 ].eval   = BasisPlate6;
  basisDef_[BT_Tetra4 ].eval   = BasisTetra4;
  basisDef_[BT_Tet4b  ].eval   = BasisTet4b;
  basisDef_[BT_Tetra10].eval   = BasisTetra10;
  basisDef_[BT_Brick8 ].eval   = BasisBrick8;
  basisDef_[BT_Brick20].eval   = BasisBrick20;
  basisDef_[BT_Brick27].eval   = BasisBrick27;

  basisDef_[BT_UGtet4 ].eval   = BasisTetra4;
  basisDef_[BT_UGtet10].eval   = BasisTetra10;
  basisDef_[BT_UGbri8 ].eval   = BasisUgbri8;
  basisDef_[BT_UGbri20].eval   = BasisUgbri20;

  basisDef_[BT_InfBr12].eval   = BasisInfBr12;
  basisDef_[BT_MapBr12].eval   = BasisMapBr12;

  basisDef_[BT_InfBr8].eval   = BasisInfBr8;
  basisDef_[BT_MapBr8].eval   = BasisMapBr8;
  
  /*____ Definiere Randknotenzahl fuer die Elementtypen _____________________*/

  basisDef_[BT_None   ].nodesb = 0;
  basisDef_[BT_Plate3 ].nodesb = 2;
  basisDef_[BT_Plate6 ].nodesb = 3;
  basisDef_[BT_Tetra4 ].nodesb = 3;
  basisDef_[BT_Tet4b  ].nodesb = 3;
  basisDef_[BT_Tetra10].nodesb = 6;
  basisDef_[BT_Brick8 ].nodesb = 4;
  basisDef_[BT_Brick20].nodesb = 8;
  basisDef_[BT_Brick27].nodesb = 9;

  basisDef_[BT_UGtet4 ].nodesb = 3;
  basisDef_[BT_UGtet10].nodesb = 6;
  basisDef_[BT_UGbri8 ].nodesb = 4;
  basisDef_[BT_UGbri20].nodesb = 8;

  basisDef_[BT_InfBr12].nodesb = 8; /* enable integration of element edge (vdb) -> 8 nodes on boundary */
  basisDef_[BT_MapBr12].nodesb = 8; /* enable integration of element edge (vdb) -> 8 nodes on boundary*/

  basisDef_[BT_InfBr8].nodesb = 4; /* enable integration of element edge (vdb) -> 4 nodes on boundary*/
  basisDef_[BT_MapBr8].nodesb = 4; /* enable integration of element edge (vdb) -> 4 nodes on boundary*/

  /*____ Definiere Randfunktionen fuer die Elementtypen _____________________*/

  basisDef_[BT_None   ].evalb  = NULL;
  basisDef_[BT_Plate3 ].evalb  = BasisLine2;
  basisDef_[BT_Plate6 ].evalb  = BasisLine3;
  basisDef_[BT_Tetra4 ].evalb  = BasisPlate3;
  basisDef_[BT_Tet4b  ].evalb  = BasisPlate3;
  basisDef_[BT_Tetra10].evalb  = BasisPlate6;
  basisDef_[BT_Brick8 ].evalb  = BasisPlate4;
  basisDef_[BT_Brick20].evalb  = BasisPlate8;
  basisDef_[BT_Brick27].evalb  = BasisPlate9;

  basisDef_[BT_UGtet4 ].evalb  = BasisPlate3;
  basisDef_[BT_UGtet10].evalb  = BasisPlate6;
  basisDef_[BT_UGbri8 ].evalb  = BasisPlate4;
  basisDef_[BT_UGbri20].evalb  = BasisPlate8;

  basisDef_[BT_InfBr12].evalb  = BasisPlate8; /* enable integration of element edge (vdb) -> plate8 nodes on boundary*/
  basisDef_[BT_MapBr12].evalb  = BasisPlate8; /* enable integration of element edge (vdb) -> plate8 nodes on boundary*/

  basisDef_[BT_InfBr8].evalb  = BasisPlate4; /* enable integration of element edge (vdb) -> plate4 nodes on boundary*/
  basisDef_[BT_MapBr8].evalb  = BasisPlate4; /* enable integration of element edge (vdb) -> plate4 nodes on boundary*/

  /*____ Definiere Kantenlisten fuer die 3D-Elemente ________________________*/

  basisDef_[BT_Plate3 ].edge   = &plate3Edge;
  basisDef_[BT_Plate6 ].edge   = &plate6Edge;
  basisDef_[BT_Tetra4 ].edge   = &tetra4Edge;
  basisDef_[BT_Tet4b  ].edge   = &tetra4Edge;
  basisDef_[BT_Tetra10].edge   = &tetra10Edge;
  basisDef_[BT_Brick8 ].edge   = &brick8Edge;
  basisDef_[BT_Brick20].edge   = &brick20Edge;
  basisDef_[BT_Brick27].edge   = &brick20Edge;

  basisDef_[BT_UGtet4 ].edge   = &tetra4Edge;
  basisDef_[BT_UGtet10].edge   = &tetra10Edge;
  basisDef_[BT_UGbri8 ].edge   = &ugbri8Edge;
  basisDef_[BT_UGbri20].edge   = &ugbri20Edge;

  basisDef_[BT_InfBr12].edge   = &infbr12Edge;
  basisDef_[BT_MapBr12].edge   = &infbr12Edge;

  basisDef_[BT_InfBr8].edge   = &infbr8Edge;
  basisDef_[BT_MapBr8].edge   = &infbr8Edge;

  /*____ Definiere Oberflaechenlisten fuer die 3D-Elemente __________________*/

  basisDef_[BT_Tetra4 ].surf   = &tetra4Surf;
  basisDef_[BT_Tet4b  ].surf   = &tetra4Surf;
  basisDef_[BT_Tetra10].surf   = &tetra10Surf;
  basisDef_[BT_Brick8 ].surf   = &brick8Surf;
  basisDef_[BT_Brick20].surf   = &brick20Surf;

  basisDef_[BT_UGtet4 ].surf   = &ugtet4Surf;
  basisDef_[BT_UGtet10].surf   = &ugtet10Surf;
  basisDef_[BT_UGbri8 ].surf   = &ugbri8Surf;
  basisDef_[BT_UGbri20].surf   = &ugbri20Surf;

  basisDef_[BT_InfBr12].surf   = &infbr12Surf;
  basisDef_[BT_MapBr12].surf   = &infbr12Surf;

  basisDef_[BT_InfBr8].surf   = &infbr8Surf;
  basisDef_[BT_MapBr8].surf   = &infbr8Surf;

  /*____ Initialisiere die Quadraturformeln _________________________________*/

  QuadInit();

  /*____ Initialisiere die zusammengesetzten Formfunktionen _________________*/

  ShapeInit();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeTransEval	- Berechne globale Koordinaten & Geom.transf.*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		refconf   (i  ) - arbeite auf Referenzkonfiguration?	     *
 *		local	  (i  ) - lokale  Position			     *
 *		global	  (  o) - globale Position			     *
 *		det	  (  o) - Jacobi-Determinante	der Transformation   *
 *		inv	  (  o) - inverse Jacobi-Matrix der Transformation   *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x,y,z  *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 01-07-94	- P.F.: erstellt (BasisGlobal)		     *
 *		01-03-96	- P.E.: Benutzung nur zur Geometrie-Transf.  *
 *		14-05-97	- P.E.: Rueckgabewert ist "ok" statt "nodes" *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		ShapeTransEval(
PElem		elem,			/* Element			     */
TBool		refconf,		/* Referenzkonfiguration?	     */
TCoord		local,			/* lokale  Position		     */
TCoord		global,			/* globale Position		     */
PValue		det,			/* Jacobi-Determinante		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TCount	nodes;			/* Knotenzahl			     */
  TCoord	shape[MAX_NODES];	/* Ableitungen Formfunktionen u,v,w  */
  TValue	x  , y	, z  ;		/* Globale Koordinaten		     */
  TValue	x_u, x_v, x_w;		/* Ableitungen von  x		     */
  TValue	y_u, y_v, y_w;		/* Ableitungen von  y		     */
  TValue	z_u, z_v, z_w;		/* Ableitungen von  z		     */
  TIndex	i  , j;			/* Schleifenzaehler		     */
  FBasisEval	eval;			/* Auswertungsfunktion		     */
  PValue	pos;			/* Knotenposition Ref./akt.	     */

  /*____ Loesche Transformationsmatrix (da sonst nicht definiert!) __________*/

  for (i=0 ; i<DIM ; i++)
    for (j=0 ; j<DIM ; j++)
      inv[i][j] = ZERO;

  /*____ Berechne Formfunktion der Geometrie-Transformation _________________*/

  eval	= ShapeTrans(elem->shape)->eval;	/* Funktionszeiger holen     */

  AssertFatal((eval != NULL), (TXT("ShapeTransEval(): basis function undefined")));

  nodes = eval(local, inv, value, shape, deriv);

  /*____ Berechne globale Koordinaten und deren Ableitungen _________________*/

  x = x_u = x_v = x_w = ZERO;
  y = y_u = y_v = y_w = ZERO;
  z = z_u = z_v = z_w = ZERO;

  if (refconf)
  {
    for (i=0 ; i<nodes ; i++)
    {
      pos  = ElemNode(elem, i)->ref;

      x   += value[i]	 * pos[X];
      x_u += shape[i][X] * pos[X];
      x_v += shape[i][Y] * pos[X];
      x_w += shape[i][Z] * pos[X];

      y   += value[i]	 * pos[Y];
      y_u += shape[i][X] * pos[Y];
      y_v += shape[i][Y] * pos[Y];
      y_w += shape[i][Z] * pos[Y];

      z   += value[i]	 * pos[Z];
      z_u += shape[i][X] * pos[Z];
      z_v += shape[i][Y] * pos[Z];
      z_w += shape[i][Z] * pos[Z];
    }
  }
  else
  {
    for (i=0 ; i<nodes ; i++)
    {
      pos  = ElemNode(elem, i)->act;

      x   += value[i]	 * pos[X];
      x_u += shape[i][X] * pos[X];
      x_v += shape[i][Y] * pos[X];
      x_w += shape[i][Z] * pos[X];

      y   += value[i]	 * pos[Y];
      y_u += shape[i][X] * pos[Y];
      y_v += shape[i][Y] * pos[Y];
      y_w += shape[i][Z] * pos[Y];

      z   += value[i]	 * pos[Z];
      z_u += shape[i][X] * pos[Z];
      z_v += shape[i][Y] * pos[Z];
      z_w += shape[i][Z] * pos[Z];
    }
  }

  /*____ Kopiere globale Position ___________________________________________*/

  global[X] = x;
  global[Y] = y;
  global[Z] = z;

  /*____ Berechne Determinante und Inverse der Jacobi-Matrix ________________*/

  *det	    = (y_v*z_w - z_v*y_w)*x_u		/* Jacobi-Determinante	     */
	    + (y_w*z_u - z_w*y_u)*x_v
	    + (y_u*z_v - z_u*y_v)*x_w;

  if (*det == ZERO)
  {
    Error((TXT("ShapeTransEval: Jacobian determinant = 0")));
    ElemPrintInfo(elem, 9, TRUE);
    return FALSE;
  }

  if (*det < ZERO)
  {
    Error((TXT("ShapeTransEval: Jacobian determinant < 0")));
    ElemPrintInfo(elem, 9, TRUE);
  }

  inv[X][X] = (y_v*z_w - z_v*y_w) / *det;	/* Inverse der Jacobi-Matrix */
  inv[Y][X] = (z_v*x_w - x_v*z_w) / *det;
  inv[Z][X] = (x_v*y_w - y_v*x_w) / *det;
  inv[X][Y] = (y_w*z_u - z_w*y_u) / *det;
  inv[Y][Y] = (z_w*x_u - x_w*z_u) / *det;
  inv[Z][Y] = (x_w*y_u - y_w*x_u) / *det;
  inv[X][Z] = (y_u*z_v - z_u*y_v) / *det;
  inv[Y][Z] = (z_u*x_v - x_u*z_v) / *det;
  inv[Z][Z] = (x_u*y_v - y_u*x_v) / *det;

  /*____ Ist es ein Tetraeder? Dann Determinante korrigieren! _______________*/

  if (eval == BasisTetra4 
   || eval == BasisTet4b			/* Die "Determinante" ist nun*/
   || eval == BasisTetra10)			/* das Volumen des Elementes!*/
    *det /= 6.0;

  /*____ Berechne globale Ableitungen mit inverser Jacobi-Matrix ____________*/

  for (i=0; i<nodes; i++)
  {
    deriv[i][X] = inv[X][X]*shape[i][X]
		+ inv[X][Y]*shape[i][Y]
		+ inv[X][Z]*shape[i][Z];
    deriv[i][Y] = inv[Y][X]*shape[i][X]
		+ inv[Y][Y]*shape[i][Y]
		+ inv[Y][Z]*shape[i][Z];
    deriv[i][Z] = inv[Z][X]*shape[i][X]
		+ inv[Z][Y]*shape[i][Y]
		+ inv[Z][Z]*shape[i][Z];
  }

  return TRUE;
}

#endif	/* DIM */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisDone	- Modul schliessen			     *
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

void		BasisDone(void)
{
  ShapeDone();
  QuadDone();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeQuadrature - Hole Quadraturformel mit Dimension+Ordnung *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : dim	  (i  ) - Dimension (1, 2 oder 3)		     *
 *		type	  (i  ) - Typ	  der Quadraturformel		     *
 *		order	  (i  ) - Ordnung der Quadraturformel		     *
 *									     *
 * Return     : PQuadrature	- Zeiger auf Quadraturformel		     *
 *									     *
 * Revisions  : 30-08-96	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

PQuadrature	ShapeQuadrature(
TIndex		dim,
TQuadType	type,
TIndex		order)
{
  switch (dim)
  {
    case 1:
      AssertFatal((type == QT_1D),
		  (TXT("dimension/quadrature type inconsistent")));

      switch (order)
      {
	case 1: return &quad1D[1];
	case 3: return &quad1D[2];
	case 5: return &quad1D[3];
	case 7: return &quad1D[4];
      }
    break;

    case 2:
      switch (type)
      {
	case QT_2D3:
	  switch (order)
	  {
	    case 1: return &quad2D3[1];
	    case 2: return &quad2D3[2];
	    case 3: return &quad2D3[3];
	    case 5: return &quad2D3[4];
	  }

	case QT_2D4:
	  switch (order)
	  {
	    case 1: return &quad2D4[1];
	    case 3: return &quad2D4[2];
	    case 5: return &quad2D4[3];
	    case 7: return &quad2D4[4];
	  }

	default:
	  Fatal(("dimension/quadrature type inconsistent (%s)",type));
      }
    break;

    case 3:
      switch (type)
      {
	case QT_3D4:
	  switch (order)
	  {
	    case 1: return &quad3D4[1];
	    case 2: return &quad3D4[2];
	    case 3: return &quad3D4[3];
	    case 5: return &quad3D4[4];
	  }

	case QT_3D8:
	  switch (order)
	  {
	    case 1: return &quad3D8[1];
	    case 3: return &quad3D8[2];
	    case 5: return &quad3D8[3];
	    case 7: return &quad3D8[4];
	  }

	case QT_3D8ug:
	  switch (order)
	  {
	    case 1: return &quad3D8ug[1];
	    case 3: return &quad3D8ug[2];
	    case 5: return &quad3D8ug[3];
	  }

	default:
	  Fatal(("dimension/quadrature type inconsistent (%s)",type));
      }
    break;
  }

  Fatal((TXT("no quadrature formula for\n\t\t  "
	     "dimension %d, type %d, order %d"), dim, type, order));

  return NULL;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisTypeFromId - Suche Basisfunktionstyp anhand von String  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : id	  (i  ) - String mit Id				     *
 *									     *
 * Return     : TBasisType	- Approximationstyp			     *
 *									     *
 * Revisions  : 20-04-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBasisType	BasisTypeFromId(
char	       *id)
{
  TBasisType	type;

  if (id == NULL)				/* 'id' muss definiert sein! */
    return(BT_None);

  for (type=(TBasisType)(BT_None+1) ; type<BT_Max ; type++)
    if (strcasecmp(id, basisDef_[(int)type].name) == 0)
      return(type);

  return(BT_None);				/* 'id' nicht gefunden!      */
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeTypeFromId - Suche Approximationstyp anhand von String  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : id	  (i  ) - String mit Id				     *
 *									     *
 * Return     : TShapeType	- Approximationstyp			     *
 *									     *
 * Revisions  : 20-04-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TShapeType	ShapeTypeFromId(
char	       *id)
{
  TShapeType	type;

  if (id == NULL)				/* 'id' muss definiert sein! */
    return(ST_None);

  for (type=(TShapeType)(ST_None+1) ; type<ST_Max ; type++)
    if (strcasecmp(id, shapeDef_[(int)type].name) == 0)
      return(type);

  return(ST_None);				/* 'id' nicht gefunden!      */
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeBasisFromId- Suche Basisfunktion anhand von String      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : id	  (i  ) - String mit Id				     *
 *									     *
 * Return     : TIndex		- Basisfunktions-Index in TShapeDef.basis    *
 *									     *
 * Revisions  : 01-03-96	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		ShapeBasisFromId(
PShapeDef	shape,
char	       *id)
{
  TIndex	index;				/* Index der Basisfunktion   */

  if (id == NULL)				/* 'id' muss definiert sein! */
    return(-1);

  index = 0;
  ArrayEACH(shape->basis, PBasisDef, basis)
    if (strcasecmp(id, (*basis)->name) == 0)
      return(index);
    index++;
  ArrayNEXT

  return(-1);					/* 'id' nicht gefunden!      */
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeDofFromId	- Suche Freiheitsgrad anhand von String      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : id	  (i  ) - String mit Id				     *
 *									     *
 * Return     : TIndex		- Freiheitsgrads-Index in TShapeDef.dof      *
 *									     *
 * Revisions  : 16-05-96	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		ShapeDofFromId(
PShapeDef	shape,
char	       *id)
{
  TIndex	index;				/* Index des Freiheitsgrades */

  if (id == NULL)				/* 'id' muss definiert sein! */
    return(-1);

  index = 0;
  ArrayEACH(shape->dof, TDofDef, dof)
    if (strcasecmp(id, dof->name) == 0)
      return(index);
    index++;
  ArrayNEXT

  return(-1);					/* 'id' nicht gefunden!      */
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeBasisEval	- Werte die Basisfunktion Nummer "which" aus *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		which	  (i  ) - Nummer				     *
 *		local	  (i  ) - lokale  Position			     *
 *		inv	  (i  ) - inverse Jacobi-Matrix der Transformation   *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x,y,z  *
 *									     *
 * Return     : TCount		- Knotenzahl				     *
 *									     *
 * Revisions  : 01-03-96	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		ShapeBasisEval(
PElem		elem,			/* Element			     */
TIndex		which,			/* Nummer			     */
TCoord		local,			/* lokale Position		     */
TTrans		inv,			/* Inverse der Jacobi-Matrix	     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TCoord	shape[MAX_NODES];	/* Dummy: Abl. Formfunktionen u,v,w  */
  FBasisEval	eval;			/* Auswertungsfunktion		     */

  eval = ShapeBasis(elem->shape, which)->eval;

  AssertFatal((eval != NULL), (TXT("ShapeBasisEval(): basis function undefined")));

  return eval(local, inv, value, shape, deriv);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ShapeEval	- Werte alle Basisfunktionen aus	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		refconf   (i  ) - arbeite auf Referenzkonfiguration?	     *
 *		local	  (i  ) - lokale  Position			     *
 *		global	  (  o) - globale Position			     *
 *		det	  (  o) - Jacobi-Determinante	der Transformation   *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x,y,z  *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 16-04-96	- P.E.: erstellt			     *
 *		14-05-97	- P.E.: Rueckgabewert ist "ok" statt "nodes" *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		ShapeEval(
PElem		elem,			/* Element			     */
TBool		refconf,		/* Referenzkonfiguration?	     */
TCoord		local,			/* lokale  Position		     */
TCoord		global,			/* globale Position		     */
PValue		det,			/* Jacobi-Determinante		     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		deriv[])		/* Ableitungen Formfunktionen x,y,z  */
{
  TBool		ok;			/* Alles klar?			     */
  TTrans	inv;			/* Inverse der Jacobi-Matrix	     */
  PShapeDef	shape;			/* Ansatz			     */
  TCount	nodes;			/* Anzahl der Knoten		     */
  TCount	funcs;			/* Anzahl der Elementfunktionen	     */
  TCount	count;			/* Anzahl der Basisfunktionen	     */
  TIndex	this;			/* Index  der Basisfunktion	     */
  TCount	this_nodes;		/* Anzahl der Knoten		     */
  TCount	this_funcs;		/* Anzahl der Elementfunktionen	     */
  PValue	this_value;		/* Funktionsw. Formfunktionen	     */
  PCoord	this_deriv;		/* Ableitungen Formfunktionen	     */
  TIndex	i;

  /*___ Auswerten der Geometrie-Transformation ______________________________*/

  ok = ShapeTransEval(elem, refconf, local, global, det, inv, value, deriv);

  shape = elem->shape;
  nodes = BasisNodes(ShapeTrans(shape));	/* Anzahl Knoten	     */
  funcs = ShapeFuncs(shape);			/* Anzahl Elementfunktionen  */

  this_value = value + funcs;			/* Zeiger weiterschalten     */
  this_deriv = deriv + funcs;

  /*_____________ Hack fuer Mini-Element ____________________________________*/

#ifdef MINI_ELEM
  for (i=0; i<elem->shape->basis.size; i++)
    if (elem->shape->basis.data[i]->type == 5)
      mini_elem = TRUE; 
#endif /* MINI_ELEM */

  if (!mini_elem)
  {
    AssertFatal((nodes == ShapeNodes(shape)),
		(TXT("invalid number of nodes in geometry transformation")));
  }
  else
  {
    AssertFatal((nodes == ShapeNodes(shape)-1),
		(TXT("invalid number of nodes in geometry transformation")));
  }

  AssertFatal((funcs >= BasisNodes (ShapeTrans(shape))
	              + BasisEmodes(ShapeTrans(shape))
	              * BasisEcomps(ShapeTrans(shape))),
	      (TXT("invalid number of funcs in geometry transformation")));

  /*___ Auswerten aller weiteren Basis-Funktionen ___________________________*/

  count = ArraySize(shape->basis);
  for (this=1 ; ok && this<count ; this++)
  {
    this_nodes	= ShapeBasisEval(elem, this,local,inv, this_value, this_deriv);
    this_funcs  = BasisNodes (ShapeBasis(shape, this))
	        + BasisEmodes(ShapeBasis(shape, this))
	        * BasisEcomps(ShapeBasis(shape, this));
    this_value += funcs;
    this_deriv += funcs;

    /*_____________ Hack fuer Mini-Element __________________________________*/

    if (!mini_elem)
    {
      AssertFatal((this_nodes <= nodes),
		  (TXT("superparametric elements not supported")));
    }
    else
    {
      AssertFatal((this_nodes-1 <= nodes),
		  (TXT("superparametric elements not supported")));
    }

    AssertFatal((this_funcs <= funcs),
		(TXT("invalid number of element basis functions")));
  }

  return ok;
}

#if	(DIM==2)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundTransEval	- Berechne globale Koordinaten & Geom.transf.*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		refconf   (i  ) - arbeite auf Referenzkonfiguration?	     *
 *		nodeb	  (i  ) - Sortiertes Feld der Randknoten	     *
 *		local	  (i  ) - lokale  Position			     *
 *		global	  (  o) - globale Position			     *
 *		norm	  (  o) - Norm ||d(x,y)/du|| (fuer Substitution)     *
 *		nodes	  (  o) - Knotenzahl				     *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach u      *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 02-09-96	- P.E.: erstellt fuer Rand-Basisfunktionen   *
 *		14-05-97	- P.E.: Rueckgabewert ist "ok" statt "nodes" *
 *		16-12-99	- P.E.: Rueckgabe in "deriv" ist Abl. nach u *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundTransEval(
PElem		elem,			/* Element			     */
TBool		refconf,		/* Referenzkonfiguration?	     */
PNode		nodeb[],		/* Feld der Randknoten (sortiert)    */
TCoord		local,			/* lokale  Position		     */
TCoord		global,			/* globale Position		     */
PValue		norm,			/* Norm des Vektors d(x,y)/du	     */
TCount	       *nodes,			/* Knotenzahl			     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		deriv[])		/* Ableitungen Formfunktionen u      */
{
  TCoord	shape[MAX_NODES];	/* Ableitungen Formfunktionen u      */
  TCoord	deriv_dummy[MAX_NODES];	/* Ableitungen Formf. nach x (Dummy) */
  TTrans	inv_dummy;		/* Inverse der Jacobi-Matrix (Dummy) */
  TValue	x  , y	;		/* Globale Koordinaten		     */
  TValue	x_u, y_u;		/* Ableitungen von  x und y	     */
  TIndex	i;			/* Schleifenzaehler		     */
  FBasisEval	evalb;			/* Auswertungsfunktion		     */
  PValue	pos;			/* Knotenposition Ref./akt.	     */

  /*____ Berechne Formfunktion der Geometrie-Transformation _________________*/

  evalb = ShapeTrans(elem->shape)->evalb;	/* Funktionszeiger holen     */

  AssertFatal((evalb != NULL), (TXT("BoundTransEval(): basis function undefined")));

  *nodes = evalb(local, inv_dummy, value, shape, deriv);

  /*____ Berechne globale Koordinaten und deren Ableitungen _________________*/

  x = x_u = ZERO;
  y = y_u = ZERO;

  if (refconf)
  {
    for (i=0 ; i<(*nodes) ; i++)
    {
      pos  = nodeb[i]->ref;

      x   += value[i]	 * pos[X];
      x_u += shape[i][X] * pos[X];

      y   += value[i]	 * pos[Y];
      y_u += shape[i][X] * pos[Y];
    }
  }
  else
  {
    for (i=0 ; i<(*nodes) ; i++)
    {
      pos  = nodeb[i]->act;

      x   += value[i]	 * pos[X];
      x_u += shape[i][X] * pos[X];

      y   += value[i]	 * pos[Y];
      y_u += shape[i][X] * pos[Y];
    }
  }

  /*____ Kopiere globale Position ___________________________________________*/

  global[X] = x;
  global[Y] = y;

  /*____ Berechne Norm ||d(x,y)/du|| fuer die Substition in Integralen ______*/

  *norm = SQRT(x_u*x_u + y_u*y_u);		/* Norm ||d(x,y)/du||	     */

  if (*norm == ZERO)
  {
    Error((TXT("BoundTransEval: transf. norm ||d(x,y)/du|| = 0")));
    ElemPrintInfo(elem, 9, TRUE);
    return FALSE;
  }

  if (*norm < ZERO)
  {
    Error((TXT("BoundTransEval: transf. norm ||d(x,y)/du|| < 0")));
    ElemPrintInfo(elem, 9, TRUE);
  }

  /*____ Rotationssymmetrie? Dann mit Radius multiplizieren! ________________*/

  if (ShapeTrans(elem->shape)->axial)
    *norm *= global[X];

  /*____ Setze globale Ableitung gleich der lokalen (nur wegen Rueckgabe) ___*/

  for (i=0 ; i<(*nodes) ; i++)
    deriv[i][X] = shape[i][X];

  return TRUE;
}

#elif	(DIM==3)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundTransEval	- Berechne globale Koordinaten & Geom.transf.*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		refconf   (i  ) - arbeite auf Referenzkonfiguration?	     *
 *		nodeb	  (i  ) - Feld der Randknoten			     *
 *		local	  (i  ) - lokale  Position			     *
 *		global	  (  o) - globale Position			     *
 *		det	  (  o) - Jacobi-Determinante (fuer Substitution)    *
 *		nodes	  (  o) - Knotenzahl				     *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach x, y   *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 02-09-96	- P.E.: erstellt fuer Rand-Basisfunktionen   *
 *		14-05-97	- P.E.: Rueckgabewert ist "ok" statt "nodes" *
 *		18-02-98	- G.E.: Funktion auch fuer DIM = 3	     *
 *		16-12-99	- P.E.: Rueckgabe in "deriv" ist Abl. n. u,v *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundTransEval(
PElem		elem,			/* Element			     */
TBool		refconf,		/* Referenzkonfiguration?	     */
PNode		nodeb[],		/* Feld der Randknoten		     */
TCoord		local,			/* lokale  Position		     */
TCoord		global,			/* globale Position		     */
PValue		det,			/* Jacobi-Determinante		     */
TCount	       *nodes,			/* Knotenzahl			     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		deriv[])		/* Ableitungen Formfunktionen u,v    */
{
  TCoord	shape[MAX_NODES];	/* Ableitungen Formfunktionen u,v    */
  TCoord	deriv_dummy[MAX_NODES];	/* Ableitungen Formf. n. x,y (Dummy) */
  TTrans	inv_dummy;		/* Inverse der Jacobi-Matrix (Dummy) */
  TValue	x  , y	, z;		/* Globale Koordinaten		     */
  TValue	x_u, y_u, z_u;		/* Ableitungen von  x, y und z	     */
  TValue	x_v, y_v, z_v;		/* Ableitungen von  x, y und z	     */
  TValue	u, v, w;		/* Ergebnis des Kreuzprodukts	     */
  TIndex	i;			/* Schleifenzaehler		     */
  FBasisEval	evalb;			/* Auswertungsfunktion		     */
  PValue	pos;			/* Knotenposition Ref./akt.	     */

  /*____ Berechne Formfunktion der Geometrie-Transformation _________________*/

  evalb = ShapeTrans(elem->shape)->evalb;	/* Funktionszeiger holen     */

  AssertFatal((evalb != NULL), (TXT("BoundTransEval(): basis function undefined")));

  *nodes = evalb(local, inv_dummy, value, shape, deriv_dummy);

  /*____ Berechne globale Koordinaten und deren Ableitungen _________________*/

  x = x_u = x_v = ZERO;
  y = y_u = y_v = ZERO;
  z = z_u = z_v = ZERO;

  if (refconf)
  {
    for (i=0 ; i<(*nodes) ; i++)
    {
      pos  = nodeb[i]->ref;

      x   += value[i]	 * pos[X];
      x_u += shape[i][X] * pos[X];
      x_v += shape[i][Y] * pos[X];

      y   += value[i]	 * pos[Y];
      y_u += shape[i][X] * pos[Y];
      y_v += shape[i][Y] * pos[Y];

      z   += value[i]	 * pos[Z];
      z_u += shape[i][X] * pos[Z];
      z_v += shape[i][Y] * pos[Z];
     }
  }
  else
  {
    for (i=0 ; i<(*nodes) ; i++)
    {
      pos  = nodeb[i]->act;

      x   += value[i]	 * pos[X];
      x_u += shape[i][X] * pos[X];
      x_v += shape[i][Y] * pos[X];

      y   += value[i]	 * pos[Y];
      y_u += shape[i][X] * pos[Y];
      y_v += shape[i][Y] * pos[Y];

      z   += value[i]	 * pos[Z];
      z_u += shape[i][X] * pos[Z];
      z_v += shape[i][Y] * pos[Z];
    }
  }

  /*____ Kopiere globale Position ___________________________________________*/

  global[X] = x;
  global[Y] = y;
  global[Z] = z;

  /*___ Berechne Norm fuer die Substition in Integralen _____________________*/
  /*___ Flaeche des Parallelograms aus _u und _v: ___________________________*/
  /*___ A= |(x_u, y_u, z_u) x (x_v, y_v, z_v)| ______________________________*/

  u = y_u*z_v - y_v*z_u;
  v = x_v*z_u - x_u*z_v;
  w = x_u*y_v - x_v*y_u;

  *det = SQRT(u*u + v*v + w*w);

  /*____ Ist es ein Dreieck? Dann Determinante halbieren! ___________________*/

  if (evalb == BasisPlate3			/* Die "Determinante" ist nun*/
   || evalb == BasisPlate6)			/* die Flaeche des Elementes!*/
    *det /= 2.0;

  if (*det == ZERO)
  {
    Error((TXT("BoundTransEval: transf. norm ||d(x,y,z)/d(u,v)|| = 0")));
    ElemPrintInfo(elem, 9, TRUE);
    return FALSE;
  }

  if (*det < ZERO)
  {
    Error((TXT("BoundTransEval: transf. norm ||d(x,y,z)/d(u,v)|| < 0")));
    ElemPrintInfo(elem, 9, TRUE);
  }

  /*____ Setze globale Ableitung gleich der lokalen (nur wegen Rueckgabe) ___*/

  for (i=0 ; i<(*nodes) ; i++)
  {
    deriv[i][X] = shape[i][X];
    deriv[i][Y] = shape[i][Y];
  }

  return TRUE;
}

#endif	/* DIM */


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundBasisEval	- Werte die Basisfunktion Nummer "which" aus *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		which	  (i  ) - Nummer				     *
 *		local	  (i  ) - lokale  Position			     *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach u,v    *
 *									     *
 * Return     : TCount		- Knotenzahl				     *
 *									     *
 * Revisions  : 02-09-96	- P.E.: erstellt			     *
 *		16-12-99	- P.E.: Rueckgabe in "deriv" ist Abl. n. u,v *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		BoundBasisEval(
PElem		elem,			/* Element			     */
TIndex		which,			/* Nummer			     */
TCoord		local,			/* lokale Position		     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		deriv[])		/* Ableitungen Formfunktionen u,v    */
{
  TCoord	deriv_dummy[MAX_NODES];	/* Ableitungen Formf. n. x,y (Dummy) */
  TTrans	inv_dummy;		/* Inverse der Jacobi-Matrix (Dummy) */
  FBasisEval	evalb;			/* Auswertungsfunktion		     */

  evalb = ShapeBasis(elem->shape, which)->evalb;

  AssertFatal((evalb != NULL), (TXT("BoundBasisEval(): basis function undefined")));

  return evalb(local, inv_dummy, value, deriv, deriv_dummy);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BoundEval	- Werte alle Rand-Basisfunktionen aus	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		refconf   (i  ) - arbeite auf Referenzkonfiguration?	     *
 *		nodeb	  (i  ) - Sortiertes Feld der Randknoten	     *
 *		local	  (i  ) - lokale  Position			     *
 *		global	  (  o) - globale Position			     *
 *		norm	  (  o) - Norm ||d(x,y)/du|| (fuer Substitution)     *
 *		nodes	  (  o) - Knotenzahl				     *
 *		value	  (  o) - Werte       der Formfunktionen	     *
 *		deriv	  (  o) - Ableitungen der Formfunktionen nach u,v    *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 16-04-96	- P.E.: erstellt			     *
 *		14-05-97	- P.E.: Rueckgabewert ist "ok" statt "nodes" *
 *		16-12-99	- P.E.: Rueckgabe in "deriv" ist Abl. n. u,v *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BoundEval(
PElem		elem,			/* Element			     */
TBool		refconf,		/* Referenzkonfiguration?	     */
PNode		nodeb[],		/* Feld der Randknoten (sortiert)    */
TCoord		local,			/* lokale  Position		     */
TCoord		global,			/* globale Position		     */
PValue		norm,			/* Norm des Vektors d(x,y)/du	     */
TCount	       *nodes,			/* Knotenzahl			     */
TValue		value[],		/* Funktionsw. Formfunktionen	     */
TCoord		deriv[])		/* Ableitungen Formfunktionen u,v    */
{
  TBool		ok;			/* Alles klar?			     */
  TCount	count;			/* Anzahl der Basisfunktionen	     */
  TIndex	this;			/* Index  der Basisfunktion	     */
  TCount	this_nodes;		/* Anzahl der Knoten		     */
  PValue	this_value;		/* Funktionsw. Formfunktionen	     */
  PCoord	this_deriv;		/* Ableitungen Formfunktionen	     */

  /*___ Auswerten der Geometrie-Transformation ______________________________*/

  ok = BoundTransEval(elem, refconf, nodeb, local,
		      global, norm, nodes, value, deriv);

  this_value = value + (*nodes);		/* Zeiger weiterschalten     */
  this_deriv = deriv + (*nodes);

  /*___ Auswerten aller weiteren Basis-Funktionen ___________________________*/

  count = ArraySize(elem->shape->basis);
  for (this=1 ; ok && this<count ; this++)
  {
    this_nodes	= BoundBasisEval(elem, this, local, this_value, this_deriv);
    this_value += (*nodes);
    this_deriv += (*nodes);

    AssertFatal((this_nodes <= (*nodes)),
		(TXT("superparametric elements not supported")));
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisSave	- Ansatz speichern			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 09-11-98	- M.A.: erstellt			     *
 * 		16-12-99	- P.E.: Neues Feld "funcs" mit speichern     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BasisSave(
FILE	       *f,
TBool		binary)
{
  TBool		ok;
  TIndex	i;
  PShapeDef	s;

  ok =		FileSaveCount (f,  &shapeCount_,     1,		binary);

  for (i=1; i<=shapeCount_; i++)
  {
    s = &shapeDef_[i];

    ok = ok &&	FileSaveString	(f, s->name,	      sizeof(s->name),	binary)
	    &&	FileSaveIndex	(f, (PIndex)&s->type,	    1,		binary)
	    &&	FileSaveCount	(f, (PIndex)&s->nodes,	    1,		binary)
	    &&	FileSaveCount	(f, (PIndex)&s->funcs,	    1,		binary);

    /*___ Speichern: Typen der Basis-Funktionen _____________________________*/

    ok = ok &&	FileSaveCount	(f, &ArraySize(s->basis),   1,		binary);

    ArrayEACH(s->basis, PBasisDef, basis)
    ok = ok &&	FileSaveIndex	(f, (PIndex)&(*basis)->type,1,		binary);
    ArrayNEXT

    ok = ok &&	FileSaveIndex	(f, &s->gauss[0]->order,    1,		binary)
	    &&	FileSaveIndex	(f, &s->gauss[1]->order,    1,		binary)
	    &&	FileSaveIndex	(f, &s->bound->order,	    1,		binary);

    /*___ Speichern: Feld der Freiheitsgrade ________________________________*/

    ok = ok &&	FileSaveIndex	(f, &ArraySize(s->dof),     1,		binary);

    ArrayEACH(s->dof, TDofDef, dof)
    ok = ok &&	FileSaveString	(f, dof->name,	      sizeof(dof->name),binary)
	    &&	FileSaveIndex	(f, &dof->trial,	    1,		binary)
	    &&	FileSaveIndex	(f, &dof->test,		    1,		binary)
	    &&	FileSaveValue	(f, &dof->scale,	    1,		binary);
    ArrayNEXT
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BasisLoad	- Ansatz laden				     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *		binary	  (i  ) - Eingabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 11-11-98	- M.A.: erstellt			     *
 * 		16-12-99	- P.E.: Neues Feld "funcs" mit laden	     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		BasisLoad(
FILE	       *f,
TBool		binary)
{
  TBool		ok;
  TIndex	j;
  PShapeDef	s;
  TIndex	i, dofs, dummy;
  TCount	basis;
  TIndex	order1, order2, orderb;
  TDofDef	dof;
  TBasisType	geom;

  BasisDone();
  BasisInit();

  ok =		FileLoadCount(f, &shapeCount_,	  1,		binary);

  for (j=1; j<=shapeCount_; j++)
  {
    s = &shapeDef_[j];

    ok = ok &&	FileLoadString	(f, s->name,	      sizeof(s->name),	binary)
	    &&	FileLoadIndex	(f, &dummy,		    1,		binary);

    s->type  = (TShapeType)(dummy);

    ok = ok &&	FileLoadCount	(f, &s->nodes,		    1,		binary);
    ok = ok &&	FileLoadCount	(f, &s->funcs,		    1,		binary);

    /*___ Laden: Typen der Basis-Funktionen _________________________________*/

    ok = ok &&	FileLoadCount	(f, &basis,		    1,		binary);

    ArrayNew(s->basis, PBasisDef, basis);

    for (i=0; i<basis; i++)
    {
      ok = ok && FileLoadIndex	(f, &dummy,		    1,		binary);
      geom     = (TBasisType)(dummy);
      s->basis.data[i] = &basisDef_[geom];
    }

    ok = ok &&	FileLoadIndex	(f, &order1,		    1,		binary);
    ok = ok &&	FileLoadIndex	(f, &order2,		    1,		binary);
    ok = ok &&	FileLoadIndex	(f, &orderb,		    1,		binary);

    /*___ Quadraturen im Element / am Rand initialisieren ___________________*/

    ShapeGauss(s,0) = ShapeQuadrature(DIM,
					  ShapeTrans(s)->quad,
					  order1);
    ShapeGauss(s,1) = ShapeQuadrature(DIM,
					  ShapeTrans(s)->quad,
					  order2);
    ShapeBound(s  ) = ShapeQuadrature(DIM-1,
					  ShapeTrans(s)->quadb,
					  orderb);

    /*___ Laden: Feld der Freiheitsgrade ____________________________________*/

    ok = ok &&	FileLoadIndex	(f, &dofs,		    1,		binary);

    ArrayNew(s->dof, TDofDef, dofs);

    for (i=0; i<dofs; i++)
    {
      ok = ok && FileLoadString (f, dof.name,	     sizeof(dof.name),	binary)
	      && FileLoadIndex	(f, &dof.trial,		    1,		binary)
	      && FileLoadIndex	(f, &dof.test,		    1,		binary)
	      && FileLoadValue	(f, &dof.scale,		    1,		binary);

      ArrayAdd(s->dof, dof);
    }
  }

  return ok;
}

/*______________________________ End of File ________________________________*/
