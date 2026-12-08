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
 *	Description:	This is the header file for mesh.c.
 *
 *	File name:	$RCSfile: mesh.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/mesh.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: mesh.h,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.14  1999/09/03 06:50:44  ammann
 * Anzahl von MAX_INDICATORS auf 15 erhoeht
 *
 * Revision 3.13  1999/02/19 16:58:26  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.12  1999/02/16 20:53:55  ellsiepe
 * - Neue Verfeinerungsstrategie Ortsadaptivitaet: Fixed Fraction (FF)
 * - Neue Funktionen NodePrintInfo / ElemPrintInfo zur Daten-Anzeige
 * - Definition von MAX_STAGES in global.h
 *
 * Revision 3.11  1999/02/02 09:43:17  ammann
 * Namesaenderung: MAX_S -> MAX_STAGES (wegen UG-Schnittstelle)
 *
 * Revision 3.10  1999/01/25 13:05:37  ellsiepe
 * Neue Datenstruktur fuer alle Daten der Ortsadaptivitaet: TMeshAdaptData
 *
 * Revision 3.9  1998/12/01 19:27:39  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.8  1998/09/14 12:36:08  ellsiepe
 * Einige Bugfixes fuer 3-d (allokieren von Flaechen in Elementen!)
 *
 * Revision 3.7  1998/06/30 10:27:42  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.6  1998/06/29 09:32:38  ellsiepe
 * Initialisierungs-Ablauf in main.c ueberarbeitet (ALPHA-Version!)
 *
 * Revision 3.5  1998/04/16 12:59:09  ellsiepe
 * Erweiterung aller Datenstrukturen: Neben TETRA- auch BRICK-Elemente moeglich
 *
 * Revision 3.4  1998/02/27 14:16:38  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.3  1998/02/23 15:46:05  eipper
 * Datenstruktur surf fuer Randflaechen in 3d
 *
 * Revision 3.2  1997/10/06 16:16:09  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.1  1997/09/25 12:22:32  ellsiepe
 * Feld TElem.user fuer interne Benutzer-Variablen je Element (void-Zeiger)
 *
 * Revision 3.0.2.2  1997/09/23 14:12:52  ellsiepe
 * ElemGetHist Macro entfaellt (ElemGetVarValue benutzt immer aktuelle HV)
 * Bug in doppelt verketteten Listen-Macros (beim Freigeben von Listen!)
 *
 * Revision 3.0.2.1  1997/09/03 15:11:51  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Speicherstatistik: Verwendung von MemENTER/MemLEAVE fuer Zuordnung
 *
 * Revision 3.0  1997/08/27 16:51:52  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.7  1997/08/14  08:09:38  ellsiepe
 * Neuer Eintrag "deriv" je Freiheitsgrad fuer Zeitableitung
 * Neue Eintraege "bbmin/bbmax" in der Netzgeometrie fuer Bounding Box
 *
 * Revision 2.6  1997/06/23  17:10:04  ellsiepe
 * Verwendung von ZERO statt 0.0
 *
 * Revision 2.5  1997/06/18 08:24:25  ellsiepe
 * Neue Macros MeshFirstXXX und MeshLastXXX zum Zugriff auf Geometrie
 *
 * Revision 2.4  1997/05/11  11:09:40  ellsiepe
 * Macros DL_ADD_xxx und DL_DELETE/DL_DEL_xxx:
 * Trennung der Befehle mit "," statt ";" (Macro zaehlt als EIN Befehl)
 *
 * Revision 2.3  1997/05/10 16:35:03  ellsiepe
 * Neues Makro DL_ADD_NOCOUNT; Umbennung: DL_DEL_NOCOUNT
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
 * Revision 1.17  1997/04/04  15:00:36	ellsiepe
 * Funktion MeshDofsUpdate braucht den Vektor u (geom. nichtlinear!)
 *
 * Revision 1.16  1997/04/01  16:04:48	ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.15  1997/01/20  11:48:46	ellsiepe
 * Aufbau des Datentyps TFlags ohne Bitfelder (Portabilitaet)
 * Ueberarbeitete Macros fuer History- und interne Variablen
 * Aenderung der Funktion ElemAdd: Physik-Typ als 2. Parameter
 * Neue Funktionen NodeGetDofValue und ElemGetVarValue mit
 *   Beruecksichtigung der jeweiligen Skalierung (dim.lose GLn)
 *
 * Revision 1.14  1996/11/22  15:44:21	ellsiepe
 * Merker je Element fuer Anzahl History-Variablen (histcnt)
 * Kurzname fuer das Netz (name)
 *
 * Revision 1.13  1996/11/12  13:53:07	ellsiepe
 * Kanten-Benutzung nur im 2D-Fall
 *
 * Revision 1.12  1996/11/06  18:45:41	ellsiepe
 * Umstellung aller Netz-Datenstrukturen:
 * - Objekt-Typ als Bit-Feld an jedem Netz-Objekt
 * - Listen-Speicherung direkt in die Datentypen integriert
 *
 * Revision 1.11  1996/08/27  10:05:46	ellsiepe
 * Umstellung der History-Variablen fuer RK: Speicherung auf allen Stufen
 *
 * Revision 1.10  1996/07/30  21:02:06	ellsiepe
 * Kommentare / TABs
 * Neues Konzept fuer interne Variablen: verlegt ins Modul PHYS
 *
 * Revision 1.9  1996/05/13  17:50:36  ellsiepe
 * Neue Funktion MeshDoFree; neues Macro MeshFree
 *
 * Revision 1.8  1996/04/26  13:47:26  ellsiepe
 * Unnoetige Macros geloescht (vor allem ElemNodeXXX)
 * Index-Numerierung bei Listen (ListAt) auch ab 0 (wie bei Arrays)
 *
 * Revision 1.7  1996/04/25  11:00:58  ellsiepe
 * ElemVariable ersetzt durch ElemSetVar/ElemGetVar
 *
 * Revision 1.6  1996/04/16  15:31:38  ellsiepe
 * Neue Funktion MeshDofsUpdate fuer Update der D.O.F.-Werte und
 * berechnen der aktuellen Konfiguration (d.h. "node->act = node->ref + u")
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  19:39:25  ellsiepe
 * "Taufe"; History-Variablen fuer Plastizitaet
 *
 * Revision 1.3  1996/02/15  21:32:23  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
 * Revision 1.2  1995/10/28  18:47:51  ellsiepe
 * erste funktionierende Version
 *
 * Revision 1.1  1995/06/14  16:34:00  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MESH_H						/* include only once */
#define MESH_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

#if	(DIM==2)
typedef struct _Edge		*PEdge;
typedef struct _EdgeList	*PEdgeList;
#endif

#if	(DIM==3)
typedef struct _Surf		*PSurf;
typedef struct _SurfList	*PSurfList;
#endif

typedef struct _Dof		*PDof;
typedef struct _Node		*PNode;
typedef struct _Elem		*PElem;
typedef struct _Mesh		*PMesh;

typedef struct _NodeList	*PNodeList;
typedef struct _ElemList	*PElemList;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "util.h"

#include "basis.h"
#include "phys.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define MAX_INDICATORS	15		/* Maximalzahl Fehlerindikatoren     */
#if (DIM == 3)
  #define MAXSURFACENODES 8       /* maximum number of nodes an element surface can consist of */
#endif

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*------------- Objekt-Typ fuer Netz-Objekte --------------------------------*/

#define OT_None 0x00
#define OT_Dof	0x01			/* Freiheitsgrad		     */
#define OT_Edge 0x02			/* Kante			     */
#define OT_Surf 0x03			/* Oberflaeche			     */
#define OT_Node 0x04			/* Knoten			     */
#define OT_Elem 0x05			/* Element			     */
#define OT_Mesh 0x06			/* Netz				     */
#define OT_Max	0x07

typedef TByte	TObjectType;

/*------------- Objekt-Markierung fuer Netz-Objekte -------------------------*/

#define OM_None		0x00
#define OM_Refine	0x01		/* Objekt soll	verfeinert  werden   */
#define OM_Derefine	0x02		/* Objekt soll "entfeinert" werden   */
#define OM_Changed	0x04		/* Objekt wurde veraendert	     */
#define OM_Boundary	0x08		/* Objekt liegt am Rand		     */
#define OM_Used		0x10		/* Objekt benutzt (fuer Algorithmen) */
#define OM_Max		0xff

typedef TByte	TObjectMark;

/*------------- Freiheitsgrad-Typ (inkl. Markierungen) ----------------------*/

#define DT_None		0x00		/* DOF ist frei			     */
#define DT_U		0x01		/* DOF hat Versch.-Vorgabe (Datei)   */
#define DT_UP		0x02		/* DOF hat Geschw.-Vorgabe (Datei)   */
#define DT_F		0x03		/* DOF hat Kraft  -Vorgabe (Datei)   */
#define DT_D		0x05		/* DOF hat Dirichlet-RB (Boundary)   */
#define DT_N		0x07		/* DOF hat Neumann  -RB (Boundary)   */
#define DT_Non1		0x08		/* DOF: Void			     */
#define DT_Non2		0x09		/* DOF: Void			     */
#define DT_Mark_POST	0x0C		/* DOF -- Beginn der Markierungen -- */
#define DT_POST1	0x0D		/* DOF Markierung Postprocessing(GTA)*/
#define DT_POST1_SET	0x0E		/* DOF Markierung (GTA Wert gesetzt) */
#define DT_POST2	0x0F		/* DOF Markierung Postprocessing(GTA)*/
#define DT_POST2_SET	0x10		/* DOF Markierung (GTA Wert gesetzt) */
#define DT_Max		0x11

typedef TByte	TDofType;

/*------------- Spezielle Flags fuer TDof-Objekte ---------------------------*/

typedef struct _DofSpecials
{
  TDofType	type;			/* Typ des Freiheitsgrades	     */

} TDofSpecials;

/*------------- Spezielle Flags fuer TElem-Objekte --------------------------*/

typedef struct _ElemSpecials
{
  TByte		peak;			/* "Peak" des Elements (newest v.)   */
  TByte		refs;			/* Anzahl Verfeinerungen	     */

} TElemSpecials;

/*------------- Spezielle Flags fuer Netz-Objekte ---------------------------*/

typedef union  _Specials
{
  TByte		pad[2];			/* Padding auf 2 Bytes		     */
  TDofSpecials	dof;			/* Spez.Flags von TDof-Objekten      */
  TElemSpecials elem;			/* Spez.Flags von TElem-Objekten     */

} TSpecials;

/*------------- Flags fuer alle Netz-Objekte (insgesamt 4 Bytes!) -----------*/

typedef struct _Flags
{
  TObjectMark	mark;			/* Markierung des Objekts	     */
  TObjectType	type;			/* Typ	      des Objekts	     */
  TSpecials	spec;			/* Spez.Flags des Objekts	     */

} TFlags, *PFlags;

/*------------- Generelles Objekt -------------------------------------------*/

typedef struct _Object
{
  TFlags	flags;			/* Objekt-Flags			     */
  TIndex	number;			/* Objekt-Nummer (Kennzeichnung)     */

} TObject, *PObject;

/*------------- Freiheitsgrad (Degree Of Freedom) ---------------------------*/

typedef struct _Dof
{
  TFlags	flags;			/* Objekt-Flags			     */
  TIndex	number;			/* Gleichungs-Nummer		     */

  TValue	assign;			/* Wert der Vorgabe  (Randbedingung) */
  TValue	delta;			/* Wert inkrementell (Randbedingung) */
  TValue	deriv;			/* Zeitableitung     (Randbedingung) */

  PValue	u;			/* Freiheitsgrad   (-> mesh->alg.u ) */
  PValue	up;			/* Zeitableitung   (-> mesh->alg.up) */

} TDof;

/*
 * Wert der Vorgabe (assign): Aus einer BOUNDARY-Datei od. ausgewertet an t=0
 * Wert inkrementell (delta): Skaliert (z.B. "fpath")  od. ausgewertet an t
 * Wert aktuell      (value): Zeiger in Vektor der Freiheitsgrade (mesh.alg.u)
 */

/*------------- Kante -------------------------------------------------------*/

#if	(DIM==2)

typedef struct _Edge
{
  TFlags	flags;			/* Objekt-Flags			     */
  TIndex	number;			/* Kanten-Nummer		     */

  TIndex	mark;			/* Randmarkierung		     */
  float		s[3];			/* Randparameter der Knoten	     */

  
#ifdef IMPLICITBC
  PValue       *hist;			/* Felder History-Variablen	     */
#endif

  PNode		node[3];		/* Endknoten (0,1) und Mittelkn. (2) */
  TCount    nodes;          /* Anzahl der Knoten */
  PElem		elem[2];		/* Elemente			     */
  TByte		edge[2];		/* Element-Kantenindizes (lokal)     */

  PEdge		parent;			/* Kanten-Baum:  Vater		     */
  PEdge		child[4];		/* Kanten-Baum:  Kinder		     */

  PEdge		pred;			/* Kanten-Liste: Vorgaenger	     */
  PEdge		succ;			/* Kanten-Liste: Nachfolger	     */

} TEdge;

/*------------- Kanten-Liste ------------------------------------------------*/

typedef struct _EdgeList
{
  PEdge		data;
  PEdgeList	next;

} TEdgeList;

ArrayTypedef( _EdgeArray, TEdge, TEdgeArray);
ArrayTypedef(_PEdgeArray, PEdge, PEdgeArray);

#endif	/* DIM==2 */

/*------------- Oberflaeche -------------------------------------------------*/

#if	(DIM==3)

typedef struct _Surf
{
  TFlags	flags;			/* Objekt-Flags			     */
  TIndex	number;			/* Flaechen-Nummer		     */

  TIndex	mark;			/* Randmarkierung		     */

#ifdef IMPLICITBC
  PValue       *hist;			/* Felder History-Variablen	     */
#endif

  TByte		nodes;			/* Anzahl der Flaechenknoten	     */
  PNode        *node;			/* Feld   der Flaechenknoten	     */
  PElem		elem[2];		/* Elemente			     */
  TByte		surf[2];		/* Element-Flaechenindizes (lokal)   */

  PSurf		pred;			/* Flaechen-Liste: Vorgaenger	     */
  PSurf		succ;			/* Flaechen-Liste: Nachfolger	     */

} TSurf;

/*------------- Oberflaechen-Liste ------------------------------------------*/

typedef struct _SurfList
{
  PSurf		data;
  PSurfList	next;

} TSurfList;

#ifdef IMPLICITBC
ArrayTypedef( _SurfArray, TSurf, TSurfArray);
ArrayTypedef(_PSurfArray, PSurf, PSurfArray);
#endif

#endif	/* DIM==3 */

/*------------- Knoten ------------------------------------------------------*/

typedef struct _Node
{
  TFlags	flags;			/* Objekt-Flags			     */
  TIndex	number;			/* Knoten-Nummer (intern)	     */

  TIndex	global;			/* Knoten-Nummer (global)	     */

  TCoord	ref;			/* Koordinate Referenz-Konfiguration */
  TCoord	act;			/* Koordinate aktuelle Konfiguration */

  TCount	dofs;			/* Anzahl der Freiheitsgrade	     */
  PDof		dof;			/* Feld   der Freiheitsgrade	     */
  TValue	dof_0;			/* Initialwert eines Freiheitsgrads  */

  TCount	elems;			/* Anzahl der angrenzenden Elemente  */
  PElemList	elem;			/* Liste  der angrenzenden Elemente  */

#if	(DIM==2)
  TCount	edges;			/* Anzahl der Kanten-Verbindungen    */
  PEdgeList	edge;			/* Liste  der Kanten-Verbindungen    */
#endif

#if	(DIM==3)
  TCount	surfs;			/* Anzahl der Flaechen-Verbindungen  */
  PSurfList	surf;			/* Liste  der Flaechen-Verbindungen  */
#endif

  PNode		pred;			/* Knoten-Liste: Vorgaenger	     */
  PNode		succ;			/* Knoten-Liste: Nachfolger	     */

} TNode;

ArrayTypedef( _NodeArray, TNode, TNodeArray);
ArrayTypedef(_PNodeArray, PNode, PNodeArray);

/*------------- Knoten-Liste ------------------------------------------------*/

typedef struct _NodeList
{
  PNode		data;
  PNodeList	next;

} TNodeList;

/*------------- Element -----------------------------------------------------*/

typedef struct _Elem
{
  TFlags	flags;			/* Objekt-Flags			     */
  TIndex	number;			/* Element-Nummer		     */

  TCount	dofs;			/* Zahl der Freiheitsgrade	     */
  PShapeDef	shape;			/* Ansatz- und Test-Funktionen	     */
  PPhysDef	phys;			/* Physik-Definition		     */
  TIndex	mat;			/* Welche Material-Parameter?	     */
  TValue    R[3][3];    	/* rotation matrix between local and global 
							   coordinate system (always 3d):
							   e_local = R * e_global */
  PValue       *hist;		/* Felder History-Variablen	     */
  PValue	var;			/* Feld   interne Variablen	     */
  Pointer	user;			/* Feld   Benutzer-Variablen	     */

  TCount	nodes;			/* Anzahl Element-Knoten (aktuell)   */
  PNode        *node;			/* Feld   Element-Knoten	     */

#if	(DIM==2)
  TCount	edges;			/* Anzahl Element-Kanten (aktuell)   */
  PEdge        *edge;			/* Feld   Element-Kanten	     */
#endif

#if	(DIM==3)
  TCount	surfs;			/* Anzahl Element-Flaechen (aktuell) */
  PSurf        *surf;			/* Feld   Element-Flaechen	     */
#endif

  PElem		parent;			/* Element-Baum:  Vater		     */
  PElem		child;			/* Element-Baum:  Kind(er)	     */
  PElem		next;			/* Element-Baum:  Bruder	     */

  PElem		pred;			/* Element-Liste: Nachfolger	     */
  PElem		succ;			/* Element-Liste: Vorgaenger	     */



} TElem;

ArrayTypedef( _ElemArray, TElem, TElemArray);
ArrayTypedef(_PElemArray, PElem, PElemArray);

/*------------- Element-Liste -----------------------------------------------*/

typedef struct _ElemList
{
  PElem		data;
  PElemList	next;

} TElemList;

/*------------- Netz: geometrische Daten ------------------------------------*/

typedef struct _MeshGeoData
{
  TCoord	bbmin;			/* Bounding Box des Gebiets: li. u.  */
  TCoord	bbmax;			/* Bounding Box des Gebiets: re. o.  */

  TIndex	ndmax;			/* Index  des letzten Knotens	     */
  TCount	nodes;			/* Anzahl der Knoten		     */
  PNode		node;			/* Liste  der Knoten		     */

  TIndex	elmax;			/* Index  des letzten Elements	     */
  TCount	elems;			/* Anzahl der Elemente		     */
  PElem		elem;			/* Liste  der Elemente		     */

  TCount	elems0;			/* Anzahl der Elemente von T_0	     */
  PElemList	elem0;			/* Liste  der Elemente von T_0	     */

#if	(DIM==2)
  TIndex	edmax;			/* Index  der letzten Kante	     */
  TCount	edges;			/* Anzahl der Kanten		     */
  PEdge		edge;			/* Liste  der Kanten		     */

  TCount	edges0;			/* Anzahl der Kanten von T_0	     */
  PEdgeList	edge0;			/* Liste  der Kanten von T_0	     */
#endif

#if	(DIM==3)
  TIndex	sfmax;			/* Index  der letzten Oberflaeche    */
  TCount	surfs;			/* Anzahl der Oberflaechen	     */
  PSurf		surf;			/* Liste  der Oberflaechen	     */
  TCount	surfs0;			/* Anzahl der Kanten von T_0	     */
  PSurfList	surf0;			/* Liste  der Kanten von T_0	     */
#endif


} TMeshGeoData;

/*------------- Netz: algebraische Daten ------------------------------------*/

typedef struct _MeshAlgData
{
  TCount	minRowlen;		/* Minimalzahl Eintraege je Zeile    */
  TCount	maxRowlen;		/* Maximalzahl Eintraege je Zeile    */
  TCount	bandWidth;		/* Bandbreite  der Systemmatrix      */
  TCount	rkmStages;		/* Stufenzahl  des Runge-Kutta-Verf. */

  TCount	dofs;			/* Anzahl der  Freiheitsgrade	     */
  PVector	u;			/* Loesung     Freiheitsgrade	     */
  PVector	up;			/* Ableitungen Freiheitsgrade	     */

  TCount	hist;			/* Anzahl der  History-Variablen     */
  PVector	q;			/* Loesung     History-Variablen     */
  PVector	qp;			/* Ableitungen History-Variablen     */
  PVector	qps[MAX_STAGES];	/* Stufen-Abl. History-Variablen     */
  PVector	qs;			/* Stufen-Lsg. History-Variablen     */

#ifdef IMPLICITBC
#if	(DIM==2)
  TCount	histedge;	 /* Anzahl der  Kante History-Variablen      */
  PVector	q_edge;		 /* Loesung     Kante History-Variablen      */
  PVector	qp_edge;	 /* Ableitungen Kante History-Variablen      */
  PVector	qps_edge[MAX_STAGES]; /* Stufen-Abl. Kante History-Variablen */
  PVector	qs_edge;	 /* Stufen-Lsg. Kante History-Variablen      */
#else
  TCount	histsurf;	 /* Anzahl der  Kante History-Variablen      */
  PVector	q_surf;		 /* Loesung     Kante History-Variablen      */
  PVector	qp_surf;	 /* Ableitungen Kante History-Variablen      */
  PVector	qps_surf[MAX_STAGES]; /* Stufen-Abl. Kante History-Variablen */
  PVector	qs_surf;	 /* Stufen-Lsg. Kante History-Variablen      */
#endif
#endif
} TMeshAlgData;

/*------------- Netz --------------------------------------------------------*/

typedef struct _Mesh
{
  TFlags	flags;			/* Objekt-Flags			     */
  TIndex	number;			/* Netz-Nummer			     */

  char		name[MAX_NICKNAME];	/* Name des Problems		     */
  TBool		initialized;		/* Gesamtes Netz  initialisiert?     */
  TBool		time_ok;		/* Zeitintegrator initialisiert?     */
  TBool		node_ok;		/* Numerierung	  fertig?	     */
  TBool		dofs_ok;		/* Freiheitsgrade initialisiert?     */
  TBool		hist_ok;		/* History-Var.   initialisiert?     */

#ifdef IMPLICITBC
#if	(DIM==2)
  TBool		histedge_ok;	    /* Kante History-Var.initialisiert?      */
#else
  TBool		histsurf_ok;	    /* Kante History-Var.initialisiert?      */
#endif
#endif

  TMeshGeoData	geo;			/* Geometrische Daten des Netzes     */
  TMeshAlgData	alg;			/* Algebraische Daten des Netzes     */

} TMesh;

/*------------- "Besuchs"-Funktion fuer Baum-Funktionen ---------------------*/

typedef void	(*FObjectVisit)        (PObject		object,
					PIndex		data);

/*------------- Daten fuer Ortsadaptivitaet ---------------------------------*/

typedef struct _MeshAdaptData
{
  TBool		remesh;			/* Remeshing oder hierarchisch?      */
  TValue	last_t;			/* Remeshing: letzter Zeitpunkt      */

  char		basename[MAX_FILENAME]; /* Problemname			     */
  char		options[100];		/* Optionen bei Netzgenerierung      */
  TIndex	reflevel;		/* Verfeinerungs-Level		     */
  char	       *refopt;			/* Optionen bei Remeshing -d1,-d0,-r */

  TIndex	emeth;			/* Auswahl des Fehlerindikators      */
  TIndex	rmeth;			/* Auswahl der Verfeinerungs-Strat.  */
  TBool		errtol;			/* Benutze gewichtete Fehlermasse?   */

  TValue	rtol;			/* Relative Toleranz Gesamtfehler    */
  TValue	atolx[MAX_INDICATORS];	/* Absolute Tol. der Fehler-Indikat. */
  TValue	windx[MAX_INDICATORS];	/* Gewichte fuer Fehler-Indikatoren  */
  TValue	coath;			/* Vergroeberungs-Schwellwert	     */

  TValue	order;			/* Benutzerdefinierte Konv.ordnung   */
  TValue	gvol;			/* Flaeche des Rechengebiets	     */
  TValue	emin;			/* Minimale relative Elementgroesse  */
  TValue	emax;			/* Maximale relative Elementgroesse  */
  TValue	eshrink;		/* Grenze der Verfeinerung	     */
  TValue	egrowth;		/* Grenze der Vergroesserung	     */
  TValue	esafety;		/* Relaxationsfaktor		     */

  TCount	ffmaxel;		/* FF: Maximalzahl Elemente	     */
  TValue	ffequal;		/* FF: Maximaler Quot. emax/emin (>1)*/
  TValue	ffcoarse;		/* FF: Anteil zur Vergroeberung (0,1)*/
  TValue	ffrefine;		/* FF: Anteil zur Verfeinerung	(0,1)*/

  TCount	maxadapt;		/* Maximalzahl Adapt. je Zeitschritt */
  TCount	cntadapt;		/* Akt. Anzahl Adapt. im Zeitschritt */

  PVector	evol;			/* Flaechen der einzelnen Elemente   */
  PVector	sizef;			/* Flaechenfaktoren fuer Remeshing   */

  TBool		chkmesh;		/* pos. Transmis. --> Netz ok?       */
} TMeshAdaptData, *PMeshAdaptData;

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*------------- Macros fuer alle Netz-Objekte -------------------------------*/

#define TypeOf(obj)			(obj)->flags.type
#define Mark(obj)			(obj)->flags.mark
#define Specials(obj)			(obj)->flags.spec
#define Number(obj)			(obj)->number

#define IsType(obj, type)		(TypeOf(obj) == type)
#define IsDof(obj)			IsType(obj, OT_Dof)
#define IsNode(obj)			IsType(obj, OT_Node)
#define IsElem(obj)			IsType(obj, OT_Elem)
#define IsEdge(obj)			IsType(obj, OT_Edge)
#define IsSurf(obj)			IsType(obj, OT_Surf)

/*------------- Macros fuer Freiheitsgrade ----------------------------------*/

#define DofNumber(_dof_)		Number(_dof_)
#define DofType(_dof_)			Specials(_dof_).dof.type
#define DofAssign(_dof_)		(_dof_)->assign
#define DofDelta(_dof_)			(_dof_)->delta
#define DofDeriv(_dof_)			(_dof_)->deriv
#define DofValue(_dof_)		       ((_dof_)->u  ? *(_dof_)->u  : ZERO)
#define DofSpeed(_dof_)		       ((_dof_)->up ? *(_dof_)->up : ZERO)

/*------------- Macros fuer Kanten ------------------------------------------*/

#define EdgeNumber(edge)		Number(edge)

/*------------- Macros fuer Oberflaechen ------------------------------------*/

#define SurfNumber(surf)		Number(surf)

/*------------- Macros fuer Knoten ------------------------------------------*/

#define NodeNumber(node)		Number(node)
#define NodeGlobal(node)		(node)->global
#define NodeRefX(node)			(node)->ref[X]
#define NodeRefY(node)			(node)->ref[Y]
#define NodeRefZ(node)			(node)->ref[Z]
#define NodePosX(node)			(node)->act[X]
#define NodePosY(node)			(node)->act[Y]
#define NodePosZ(node)			(node)->act[Z]
#define NodeDofs(node)			(node)->dofs
#define NodeDof(node, d)	       (&(node)->dof[d])
#define NodeDofNumber(node, d)		(DofNumber(NodeDof(node, d)))
#define NodeDofType(  node, d)		(DofType(  NodeDof(node, d)))
#define NodeDofAssign(node, d)		(DofAssign(NodeDof(node, d)))
#define NodeDofDelta( node, d)		(DofDelta( NodeDof(node, d)))
#define NodeDofValue( node, d)		(DofValue( NodeDof(node, d)))
#define NodeDofSpeed( node, d)		(DofSpeed( NodeDof(node, d)))
#define NodeElems(node)			(node)->elems
#if	(DIM==2)
  #define NodeEdges(node)			(node)->edges
#endif
#if	(DIM==3)
  #define NodeSurfs(node)			(node)->surfs
#endif
#define	NodeEnrich(node)		(node)->enrich

/*------------- Macros fuer Elemente ----------------------------------------*/

#define ElemNumber(elem)		Number(elem)
#define ElemPeak(_elem_)		Specials(_elem_).elem.peak
#define ElemRefs(_elem_)		Specials(_elem_).elem.refs
#define ElemDofs(elem)			(elem)->dofs
#define ElemShapeType(elem)		ShapeType( (elem)->shape)
#define ElemShapeNodes(elem)		ShapeNodes((elem)->shape)

#define ElemNodes(elem)			(elem)->nodes
#define ElemNode(elem, n)		(elem)->node[n]

#if	(DIM==2)
#define ElemShapeEdges(elem)		BasisEdges(ShapeTrans((elem)->shape))
#define ElemEdges(elem)			(elem)->edges
#define ElemEdge(elem, e)		(elem)->edge[e]
#endif

#if	(DIM==3)
#define ElemShapeSurfs(elem)		BasisSurfs(ShapeTrans((elem)->shape))
#define ElemSurfs(elem)			(elem)->surfs
#define ElemSurf(elem, s)		(elem)->surf[s]
#endif

/*		Zugriff auf Materialparameter				     */

#define ElemMaterial(elem)		PhysMaterial((elem)->phys, (elem)->mat)

/*		Anzahl	der History-Variablen				     */

#define ElemHists(elem)			((elem)->phys->hists)

#ifdef IMPLICITBC
#define EdgeHists(edge)		        ((edge)->elem[0]->phys->hists)

#define SurfHists(surf)		        ((surf)->elem[0]->phys->hists)
#endif

/*		Zugriff auf History-Variablen bei Implizit Euler	     */

#define ElemHistOld(elem, g)		((elem)->hist[0] + (g)*ElemHists(elem))
#define ElemHistNew(elem, g)		((elem)->hist[1] + (g)*ElemHists(elem))

#ifdef IMPLICITBC
#define EdgeHistOld(edge, g)	 	((edge)->hist[0] + (g)*EdgeHists(edge))
#define EdgeHistNew(edge, g)		((edge)->hist[1] + (g)*EdgeHists(edge))

#define SurfHistOld(surf, g)	 	((surf)->hist[0] + (g)*SurfHists(surf))
#define SurfHistNew(surf, g)		((surf)->hist[1] + (g)*SurfHists(surf))
#endif


/*		Zugriff auf History-Variablen bei Runge-Kutta		     */

#define ElemHistOldQ( elem, g)		((elem)->hist[0  ]+(g)*ElemHists(elem))
#define ElemHistOldQP(elem, g)		((elem)->hist[1  ]+(g)*ElemHists(elem))
#define ElemHistStage(elem, g, i)	((elem)->hist[i+1]+(g)*ElemHists(elem))
#define ElemHistNewQP(elem, g, s)	((elem)->hist[s+1]+(g)*ElemHists(elem))
#define ElemHistNewQ( elem, g, s)	((elem)->hist[s+2]+(g)*ElemHists(elem))

/*		Zugriff auf interne Variablen				     */

#define ElemVars(elem)			((elem)->phys->ivars)
#define ElemVar(elem, g)		((elem)->var	 + (g)*ElemVars(elem))

#define ElemGetVar(elem, g, v)		(v<0 ? ZERO : ElemVar(elem,g)[v])
#define ElemSetVar(elem, g, v, val)	if ((v)>=0) { ElemVar(elem,g)[v]=val; }

/*------------- Macros fuer Netze -------------------------------------------*/

#define MeshNodes(mesh)			(mesh)->geo.nodes
#define MeshElems(mesh)			(mesh)->geo.elems
#define MeshEdges(mesh)			(mesh)->geo.edges
#define MeshSurfs(mesh)			(mesh)->geo.surfs

#define MeshFirstElem(mesh)		(mesh)->geo.elem->succ
#define MeshFirstNode(mesh)		(mesh)->geo.node->succ
#define MeshFirstEdge(mesh)		(mesh)->geo.edge->succ
#define MeshFirstSurf(mesh)		(mesh)->geo.surf->succ

#define MeshLastElem(mesh)		(mesh)->geo.elem->pred
#define MeshLastNode(mesh)		(mesh)->geo.node->pred
#define MeshLastEdge(mesh)		(mesh)->geo.edge->pred
#define MeshLastSurf(mesh)		(mesh)->geo.surf->pred

#define MeshMinRowlen(mesh)		(mesh)->alg.minRowlen
#define MeshMaxRowlen(mesh)		(mesh)->alg.maxRowlen
#define MeshBandwidth(mesh)		(mesh)->alg.bandWidth

#define MeshDofs(mesh)			(mesh)->alg.dofs
#define MeshHist(mesh)			(mesh)->alg.hist
#ifdef IMPLICITBC
#define MeshHistEdge(mesh)		(mesh)->alg.histedge
#define MeshHistSurf(mesh)		(mesh)->alg.histsurf
#endif

/*------------- Macros fuer einfach+doppelt verkettete Listen ---------------*/

#define Data(_item_)			(_item_)->data
#define Next(_item_)			(_item_)->next
#define Succ(_item_)			(_item_)->succ
#define Pred(_item_)			(_item_)->pred

/*------------- Macros fuer einfach verkettete Listen -----------------------*/

#define SL_ADD	SL_ADD_FIRST

#define SL_ADD_FIRST(_listtype_,_num_,_listhead_,_dataitem_)	\
{						\
  _listtype_	*_listitem_;			\
						\
  AllocNew(_listitem_, _listtype_, 1);		\
  _listitem_->data = _dataitem_;		\
  _listitem_->next = _listhead_;		\
  _listhead_	   = _listitem_;		\
  (_num_)++;					\
}

#define SL_ADD_LAST(_listtype_,_num_,_listhead_,_dataitem_)	\
{						\
  _listtype_	*_listitem_;			\
  _listtype_	*_listwalk_, *_listlast_;	\
						\
  AllocNew(_listitem_, _listtype_, 1);		\
  _listitem_->data = _dataitem_;		\
  _listitem_->next = NULL;			\
  (_num_)++;					\
						\
  if (_listhead_ == NULL)			\
    _listhead_ = _listitem_;			\
  else						\
  {						\
    _listlast_ = NULL;				\
    _listwalk_ = _listhead_;			\
    while (_listwalk_ != NULL)			\
    {						\
      _listlast_ = _listwalk_;			\
      _listwalk_ = _listwalk_->next;		\
    }						\
						\
    _listlast_->next = _listitem_;		\
  }						\
}

#define SL_ADD_AFTER(_listtype_,_num_,_thisitem_,_dataitem_)	\
{						\
  _listtype_	*_listitem_;			\
						\
  AllocNew(_listitem_, _listtype_, 1);		\
  _listitem_->data = _dataitem_;		\
  _listitem_->next = _thisitem_->next;		\
  _thisitem_->next = _listitem_;		\
  (_num_)++;					\
}

#define SL_DELETE(_listtype_,_num_,_listhead_,_dataitem_)	\
{						\
  _listtype_	*_last_, *_this_;		\
						\
  _last_ = NULL;				\
  _this_ = _listhead_;				\
  while (_this_       != NULL			\
      && _this_->data != _dataitem_)		\
  {						\
    _last_ = _this_;				\
    _this_ = _this_->next;			\
  }						\
						\
  if (_this_	   != NULL			\
   && _this_->data == _dataitem_)		\
  {						\
    if (_last_ == NULL)				\
      _listhead_   = _this_->next;		\
    else					\
      _last_->next = _this_->next;		\
    Free(_this_);				\
    (_num_)--;					\
  }						\
  else						\
    Warning(("SL_DELETE: Item not found!"));	\
}

#define SL_EACH(_listtype_,_listhead_,_datatype_,_datawalk_)	\
{						\
  _listtype_	*_listwalk_;			\
  _listtype_	*_listnext_;			\
  _datatype_	*_datawalk_;			\
						\
  _listwalk_ = _listhead_;			\
  while (_listwalk_ != NULL)			\
  {						\
    _datawalk_ = _listwalk_->data;		\
    _listnext_ = _listwalk_->next;

#define SL_NEXT					\
    _listwalk_ = _listnext_;			\
  }						\
}

#define SL_SKIP					\
    _listwalk_ = _listnext_;			\
    continue;

/*------------- Macros fuer doppelt verkettete Listen -----------------------*/

#define DL_ADD_FIRST(_num_,_head_,_item_)	\
	     Succ(_item_)  = Succ(_head_),	\
	     Pred(_item_)  =	  _head_,	\
	Pred(Succ(_item_)) =	  _item_,	\
	Succ(Pred(_item_)) =	  _item_,	\
	(_num_)++

#define DL_ADD_LAST(_num_,_head_,_item_)	\
	     Succ(_item_)  =	  _head_,	\
	     Pred(_item_)  = Pred(_head_),	\
	Pred(Succ(_item_)) =	  _item_,	\
	Succ(Pred(_item_)) =	  _item_,	\
	(_num_)++

#define DL_ADD_AFTER(_num_,_this_,_item_)	\
	     Succ(_item_)  = Succ(_this_),	\
	     Pred(_item_)  =	  _this_,	\
	Pred(Succ(_item_)) =	  _item_,	\
	Succ(Pred(_item_)) =	  _item_,	\
	(_num_)++

#define DL_ADD_BEFORE(_num_,_this_,_item_)	\
	     Succ(_item_)  =	  _this_,	\
	     Pred(_item_)  = Pred(_this_),	\
	Pred(Succ(_item_)) =	  _item_,	\
	Succ(Pred(_item_)) =	  _item_,	\
	(_num_)++

#define DL_DELETE(_num_,_item_)			\
	Pred(Succ(_item_)) = Pred(_item_),	\
	Succ(Pred(_item_)) = Succ(_item_),	\
	(_num_)--

#define DL_ADD_NOCOUNT(_head_,_item_)		\
	     Succ(_item_)  =	  _head_,	\
	     Pred(_item_)  = Pred(_head_),	\
	Pred(Succ(_item_)) =	  _item_,	\
	Succ(Pred(_item_)) =	  _item_

#define DL_DEL_NOCOUNT(_item_)			\
	Pred(Succ(_item_)) = Pred(_item_),	\
	Succ(Pred(_item_)) = Succ(_item_)

#define DL_EACH(_head_,_type_,_walk_)		\
{						\
  _type_	*_walk_;			\
  _type_	*_listwalk_, *_listnext_;	\
						\
  _listwalk_ = Succ(_head_);			\
  while (_listwalk_ != _head_)			\
  {						\
    _walk_     = _listwalk_;			\
    _listnext_ = _listwalk_->succ;

#define DL_NEXT					\
    _listwalk_ = _listnext_;			\
  }						\
}

#define DL_SKIP					\
    _listwalk_ = _listnext_;			\
    continue;

/*------------- Macros fuer Arrays ------------------------------------------*/

#define AR_EACH(_num_,_array_,_type_,_walk_)	\
{						\
  TCount	_n_ = _num_;			\
  TIndex	_i_;				\
  _type_	*_walk_;			\
						\
  for (_i_=0 ; _i_<_n_ ; _i_++)			\
  {						\
    _walk_ = &(_array_[_i_]);			\
    {

#define AR_NEXT					\
    }						\
  }						\
}

#define AR_SKIP					\
      continue;

/*------------- Iteratoren --------------------------------------------------*/

#define NodeDofEACH(node, _dof_)	AR_EACH((node)->dofs, (node)->dof,    \
						TDof, _dof_)
#define NodeDofNEXT			AR_NEXT
#define NodeDofSKIP			AR_SKIP

#define NodeElemEACH(node, _elem_)	SL_EACH(TElemList, (node)->elem,      \
						TElem, _elem_)
#define NodeElemNEXT			SL_NEXT
#define NodeElemSKIP			SL_SKIP

#define NodeEdgeEACH(node, _edge_)	SL_EACH(TEdgeList, (node)->edge,      \
						TEdge, _edge_)
#define NodeEdgeNEXT			SL_NEXT
#define NodeEdgeSKIP			SL_SKIP

#define NodeSurfEACH(node, _surf_)	SL_EACH(TSurfList, (node)->surf,      \
						TSurf, _surf_)
#define NodeSurfNEXT			SL_NEXT
#define NodeSurfSKIP			SL_SKIP

//#ifdef IMPLICITBC
#define EdgeNodeEACH(edge, _node_)	AR_EACH(3, (edge)->node,  \
						PNode, _ppnode_)	      \
					  PNode _node_ = *_ppnode_;
#define EdgeNodeNEXT			AR_NEXT
#define EdgeNodeSKIP			AR_SKIP
//#endif

#define ElemEdgeEACH(elem, _edge_)	AR_EACH((elem)->edges, (elem)->edge,  \
						PEdge, _ppedge_)	      \
					  PEdge _edge_ = *_ppedge_;
#define ElemEdgeNEXT			AR_NEXT
#define ElemEdgeSKIP			AR_SKIP

#define ElemNodeEACH(elem, _node_)	AR_EACH((elem)->nodes, (elem)->node,  \
						PNode, _ppnode_)	      \
					  PNode _node_ = *_ppnode_;
#define ElemNodeNEXT			AR_NEXT
#define ElemNodeSKIP			AR_SKIP

#define ElemDofEACH(elem, _dof_)	ElemNodeEACH(elem,_node_)	      \
					  NodeDofEACH(_node_,_dof_)
#define ElemDofNEXT			  NodeDofNEXT			      \
					ElemNodeNEXT

#define MeshEdgeEACH(mesh, _edge_)	DL_EACH(mesh->geo.edge, TEdge, _edge_)
#define MeshEdgeNEXT			DL_NEXT
#define MeshEdgeSKIP			DL_SKIP

#define MeshSurfEACH(mesh, _surf_)	DL_EACH(mesh->geo.surf, TSurf, _surf_)
#define MeshSurfNEXT			DL_NEXT
#define MeshSurfSKIP			DL_SKIP

#define StartMeshEdgeEACH(mesh, _edge_) SL_EACH(TEdgeList, (mesh)->geo.edge0, \
						TEdge, _edge_)
#define StartMeshEdgeNEXT		SL_NEXT
#define StartMeshEdgeSKIP		SL_SKIP

#ifdef IMPLICITBC
#define StartMeshSurfEACH(mesh, _surf_) SL_EACH(TSurfList, (mesh)->geo.surf0, \
						TSurf, _surf_)
#define StartMeshSurfNEXT		SL_NEXT
#define StartMeshSurfSKIP		SL_SKIP
#endif

#define MeshNodeEACH(mesh, _node_)	DL_EACH(mesh->geo.node, TNode, _node_)
#define MeshNodeNEXT			DL_NEXT
#define MeshNodeSKIP			DL_SKIP

#define MeshDofEACH(mesh, _dof_)	MeshNodeEACH(mesh, _node_)	      \
					  NodeDofEACH(_node_,_dof_)
#define MeshDofNEXT			  NodeDofNEXT			      \
					MeshNodeNEXT

#define MeshElemEACH(mesh, _elem_)	DL_EACH(mesh->geo.elem, TElem, _elem_)
#define MeshElemNEXT			DL_NEXT
#define MeshElemSKIP			DL_SKIP

#define StartMeshElemEACH(mesh, _elem_) SL_EACH(TElemList, (mesh)->geo.elem0, \
						TElem, _elem_)
#define StartMeshElemNEXT		SL_NEXT
#define StartMeshElemSKIP		SL_SKIP

#define EdgeEACH(_edge_)		MeshEdgeEACH(mesh_, _edge_)
#define EdgeNEXT			MeshEdgeNEXT
#define EdgeSKIP			MeshEdgeSKIP

#define SurfEACH(_surf_)		MeshSurfEACH(mesh_, _surf_)
#define SurfNEXT			MeshSurfNEXT
#define SurfSKIP			MeshSurfSKIP

#define SurfNodeEACH(surf, _node_)	AR_EACH((surf)->nodes, (surf)->node,  \
						PNode, _ppnode_)	      \
					  PNode _node_ = *_ppnode_;
#define SurfNodeNEXT			AR_NEXT
#define SurfNodeSKIP			AR_SKIP

#define NodeEACH(_node_)		MeshNodeEACH(mesh_, _node_)
#define NodeNEXT			MeshNodeNEXT
#define NodeSKIP			MeshNodeSKIP

#define DofEACH(dof)			MeshDofEACH(mesh_, dof)
#define DofNEXT				MeshDofNEXT

#define ElemEACH(_elem_)		MeshElemEACH(mesh_, _elem_)
#define ElemNEXT			MeshElemNEXT
#define ElemSKIP			MeshElemSKIP

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread PMesh		mesh_;		/* Aktuelles Netz		     */
extern	__thread TMeshAdaptData	adapt_;		/* Daten fuer Ortsadaptivitaet	     */

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

/*_____________ Funktionen fuer Kanten ______________________________________*/

#if	(DIM==2)

EXTERN( void,		MeshEdgeInit,	       (PMesh		mesh));
EXTERN( PEdge,		MeshEdgeAdd,	       (PMesh		mesh,
						PNode		node1,
						PNode		node2,
						PNode		node3));
EXTERN( void,		MeshEdgeDel,	       (PMesh		mesh,
						PEdge		edge));

EXTERN( void,		EdgeDoFree,	       (PEdge		edge));
#define			EdgeFree(edge) \
			EdgeDoFree(edge), edge = NULL

#define			EdgeInit()		MeshEdgeInit(mesh_)
#define			EdgeAdd(n1,n2,n3)	MeshEdgeAdd(mesh_, n1,n2,n3)
#define			EdgeDel(edge)		MeshEdgeDel(mesh_, edge)

EXTERN( void,		EdgeTreePreorder,      (PEdge		edge,
						Pointer		data,
						FObjectVisit	visit));

EXTERN( void,		EdgeTreePostorder,     (PEdge		edge,
						Pointer		data,
						FObjectVisit	visit));

#endif	/* DIM==2 */

/*_____________ Funktionen fuer Oberflaechen ________________________________*/

#if	(DIM==3)

EXTERN( void,		MeshSurfInit,	       (PMesh		mesh));
EXTERN( PSurf,		MeshSurfAdd,	       (PMesh		mesh,
						TCount		nodes,
						PNode		node[]));
EXTERN( void,		MeshSurfDel,	       (PMesh		mesh,
						PSurf		surf));

EXTERN( void,		SurfDoFree,	       (PSurf		surf));
#define			SurfFree(surf) \
			SurfDoFree(surf), surf = NULL

#define			SurfInit()		MeshSurfInit(mesh_)
#define			SurfAdd(nodes,node)	MeshSurfAdd(mesh_,nodes,node)
#define			SurfDel(surf)		MeshSurfDel(mesh_, surf)

#endif	/* DIM==3 */

/*_____________ Funktionen fuer Knoten ______________________________________*/

EXTERN( void,		MeshNodeInit,	       (PMesh		mesh));
EXTERN( PNode,		MeshNodeAdd,	       (PMesh		mesh,
						TCoord		coord));
EXTERN( void,		MeshNodeDel,	       (PMesh		mesh,
						PNode		node));

EXTERN( void,		NodeDoFree,	       (PNode		node));
#define			NodeFree(node) \
			NodeDoFree(node), node = NULL

#define			NodeInit()		MeshNodeInit(mesh_)
#define			NodeAdd(coord)		MeshNodeAdd(mesh_, coord)
#define			NodeDel(node)		MeshNodeDel(mesh_, node)

#if	(DIM==2)

EXTERN( void,		NodeEdgeAdd,	       (PNode		node,
						PEdge		edge));
EXTERN( void,		NodeEdgeDel,	       (PNode		node,
						PEdge		edge));
#endif	/* DIM==2 */

#if	(DIM==3)

EXTERN( void,		NodeSurfAdd,	       (PNode		node,
						PSurf		surf));
EXTERN( void,		NodeSurfDel,	       (PNode		node,
						PSurf		surf));
#endif	/* DIM==3 */

EXTERN( void,		NodeElemAdd,	       (PNode		node,
						PElem		elem));
EXTERN( void,		NodeElemDel,	       (PNode		node,
						PElem		elem));

EXTERN( PNode,		MeshNodeFromIndex,     (PMesh		mesh,
						TIndex		index));
EXTERN( PNode,		MeshNodeFromNumber,    (PMesh		mesh,
						TIndex		number));

#define			NodeFromIndex(idx)	MeshNodeFromIndex(mesh_,idx)
#define			NodeFromNumber(num)	MeshNodeFromNumber(mesh_,num)
#define			NodeHeavi(node)		(node)->heaviside

EXTERN( TBool,		NodeNeighbours,        (PNode		node,
						PNode	       *node1,
						PNode	       *node2));

EXTERN( TValue,		NodeGetDofValue,       (PNode		node,
						TIndex		dof));

EXTERN( TCount,		NodeDofsAlloc,	       (PNode		node,
						TIndex		index,
						PShapeDef	shape));

EXTERN( void,		NodePrintInfo,	       (PNode		node,
						TCount		indent));

/*_____________ Funktionen fuer Elemente ____________________________________*/

EXTERN( void,		MeshElemInit,	       (PMesh		mesh));
EXTERN( PElem,		MeshElemAdd,	       (PMesh		mesh,
						TShapeType	shape_type,
						TPhysType	phys_type));
EXTERN( void,		MeshElemDel,	       (PMesh		mesh,
						PElem		elem));

EXTERN( void,		ElemDoFree,	       (PElem		elem));
#define			ElemFree(elem) \
			ElemDoFree(elem), elem = NULL

#define			ElemInit()		MeshElemInit(mesh_)
#define			ElemAdd(shape,phys)	MeshElemAdd(mesh_, shape,phys)
#define			ElemDel(elem)		MeshElemDel(mesh_, elem)

EXTERN( void,		ElemNodeAdd,	       (PElem		elem,
						PNode		node));

EXTERN( PElem,		MeshElemFromIndex,     (PMesh		mesh,
						TIndex		index));

#define			ElemFromIndex(idx)	MeshElemFromIndex(mesh_,idx)

#define			ElemInter(obj)		(obj)->intersected

EXTERN( TCount,		ElemGaussCount,        (PElem		elem,
						TIndex		ordidx));

EXTERN( TCount,		EdgeGaussCount,        (PElem       elem));

EXTERN( TCount,		SurfGaussCount,        (PElem       elem));

EXTERN( void,		ElemBoundGaussPoint,        (PElem      elem,
                                            TIndex      num,
                                            TCoord      pos,
                                            TValue      *wgt));

EXTERN( void,		ElemGaussPoint,        (PElem		elem,
						TIndex		ordidx,
						TIndex		num,
						TCoord		pos,
						TValue	       *wgt));

EXTERN( void,		ElemVarsAlloc,	       (PElem		elem,
						TCount		vars));
EXTERN( TValue,		ElemGetVarValue,       (PElem		elem,
						TIndex		q,
						PVarDef		vardef));

EXTERN( TValue,		ElemVolume,	       (PElem		elem,
						TBool		refconf));

EXTERN( void,		ElemTreePreorder,      (PElem		elem,
						Pointer		data,
						FObjectVisit	visit));

EXTERN( void,		ElemTreePostorder,     (PElem		elem,
						Pointer		data,
						FObjectVisit	visit));

EXTERN( void,		ElemPrintInfo,	       (PElem		elem,
						TCount		indent,
						TBool		nodes));

/*_____________ Funktionen fuer das Netz ____________________________________*/

EXTERN(TBool,		MeshBefore,	       (PDaeData_	data));
EXTERN(TBool,		MeshAccept,	       (PDaeData_	data));

EXTERN( void,		MeshMacroInit,	       (void));
EXTERN( void,		MeshInit,	       (void));
EXTERN( void,		MeshDone,	       (void));

EXTERN( void,		MeshDoFree,	       (PMesh		mesh));
#define			MeshFree(mesh) \
			MeshDoFree(mesh), mesh = NULL

EXTERN( TBool,		MeshSave,	       (FILE	       *f,
						PMesh		mesh,
						TBool		binary));
EXTERN( TBool,		MeshLoad,	       (FILE	       *f,
						PMesh		mesh,
						TBool		binary));

#if	(DIM==2)
EXTERN( void,		MeshCalcEdges,         (PMesh		mesh));

EXTERN( TBool,      EdgeNodeDofIndex,      (PElem       elem,
                                            PEdge       edge,
                                            TIndex      dof,
                                            TIndex *dofIndex));
#else /* DIM ==3 */
EXTERN( void,       MeshCalcSurfs,         (PMesh		mesh));

EXTERN( TBool,      SurfNodeDofIndex,      (PElem       elem,
                                            PSurf       surf,
                                            TIndex      dof,
                                            TIndex *dofIndex));
#endif	/* DIM==2 */

EXTERN( void,		MeshNodeRenumber,      (PMesh		mesh));

EXTERN( TCount,		MeshCalcBandwidth,     (PMesh		mesh));
EXTERN( TCount,		MeshCalcRowlength,     (PMesh		mesh));
EXTERN( void,		MeshPrintInfo,	       (PMesh		mesh));

EXTERN( void,		MeshDofsAlloc,	       (PMesh		mesh));
EXTERN( void,		MeshDofsAssign,        (PMesh		mesh));
EXTERN( void,		MeshDofsUpdate,        (PMesh		mesh,
						PVector		u));

EXTERN( void,		MeshHistAlloc,	       (PMesh		mesh,
						TCount		s,
						TBool		euler));

#ifdef IMPLICITBC
#if	(DIM==2)
EXTERN( void,		MeshHistEdgeAlloc,     (PMesh		mesh,
						TCount		s,
						TBool		euler));
#else
EXTERN( void,		MeshHistSurfAlloc,     (PMesh		mesh,
						TCount		s,
						TBool		euler));			
#endif	/* DIM */						
#endif


EXTERN( void,		MeshGetMaxCoord,       (PMesh		mesh,
						TCoord		max));
#endif	/* MESH_H */

/*______________________________ End of File ________________________________*/
