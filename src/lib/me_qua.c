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
 *	Module:		QuadTree
 *	Description:	Region based quadtree for fast 2D point search
 *
 *	File name:	$RCSfile: me_qua.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_qua.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/11/03 15:49:08 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_qua.c,v $
 * Revision 4.1  2000/11/03 15:49:08  ammann
 * Modifikationen in Funktion QuadTreePrint
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.10  1999/02/19 16:58:17  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.9  1999/02/16 20:59:11  ellsiepe
 * - Vereinheitlichung der Namensgebung bei externen Funktionen
 * - Ueberarbeitung einiger Funktionen
 *
 * Revision 3.8  1999/02/02 09:57:51  ammann
 * - Erweiterung der Elementsuchroutine TransElemFind (nur fuer 2D) auf
 *   Plate4 und Plate8.
 * - Neue Funktionen in mathutil zur Bestimmung der Nullstellen von
 *   (beliebigen) Polynomen.
 *
 * Revision 3.7  1998/12/08 14:46:03  ammann
 * Bug in QuadElemListFree behoben!!
 *
 * Revision 3.6  1998/12/07 13:04:47  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.5  1998/12/01 19:27:35  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.4  1998/09/14 18:45:57  ellsiepe
 * Bearbeitung von GCC-Warnungen
 *
 * Revision 3.3  1998/08/12 08:41:05  ellsiepe
 * Martin Ammann: Adaptivitaet mit Wiedervernetzung - ALPHA RELEASE -
 *
 * Revision 3.2  1997/12/20 18:31:39  ellsiepe
 * Literaturangabe eingefuegt
 *
 * Revision 3.1  1997/11/03 11:55:27  ellsiepe
 * Neues Modul QuadTree fuer geometrische "Quadranten-Suchbaeume"
 *
\*---------------------------------------------------------------------------*/

#ifndef lint
static __thread  const char	id[] = "@(#) $Id: me_qua.c,v 4.1 2000/11/03 15:49:08 ammann Exp $";			/* for what or ident */
#endif

/*
 * Literatur zu Quad-Trees:
 *
 * - H. Samet: The Design and Analysis of Spatial Data Structures,
 *   Addison-Wesley 1994 (in Stuttgart vorhanden bei Prof. Holzer)
 *   => PR-quadtree (region based quadtree)
 *
 * - R. Krause / E. Rank: A Fast Algorithm for Point-Location in a
 *   Finite Element Mesh, Computing 57, 49-62 (1996)
 *
 */

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "me_qua.h"				/* prototyping		     */
#include "memory.h"
#include <values.h>
#include "mesh.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define IsLeafNode(p)		((p)->data != NULL)
#define IsTreeNode(p)		((p)->data == NULL)
#define LinkChild(p,q,c)	 (p)->child[q] = c, (p)->child[q]->parent = p
#define Child(p,q)		 (p)->child[q]

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

/*_____________ Positionen der Quadranten-Mittelpunkte ______________________*/

/*			  NW	 NE	SW     SE			     */
static	__thread float	xf[4] = {-0.25,  0.25, -0.25,  0.25};
static	__thread float	yf[4] = { 0.25,  0.25, -0.25, -0.25};

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadNodeCompare - Quadranten bzgl. (x,y), in dem P liegt     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : node	  (i  ) - Knoten				     *
 *		x, y	  (i  ) - Mittelpunkt				     *
 *									     *
 * Return     : TQuadrant	- Nummer des Quadranten			     *
 *									     *
 * Revisions  : 03-11-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static
TQuadrant	QuadNodeCompare(
PQuadNode	node,
float		x,
float		y)
{
  if (node->x < x)
  {
    if (node->y < y)
      return Q_SW;
    else
      return Q_NW;
  }
  else
  {
    if (node->y < y)
      return Q_SE;
    else
      return Q_NE;
  }
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadNodeCreate	- Knoten im QuadTree erzeugen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten (NULL: Baum-Knoten)		     *
 *		x, y	  (i  ) - Position				     *
 *									     *
 * Return     : PQuadNode	- Knoten				     *
 *									     *
 * Revisions  : 03-11-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PQuadNode	QuadNodeCreate(
Pointer		data,
float		x,
float		y)
{
  PQuadNode	node;

  AllocNew(node, TQuadNode, 1);

  node->child[0] = NULL;
  node->child[1] = NULL;
  node->child[2] = NULL;
  node->child[3] = NULL;
  node->parent	 = NULL;
  node->data	 = data;
  node->x	 = x;
  node->y	 = y;

  return node;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadTreeCreate	- Neuen QuadTree erzeugen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : x, y	  (i  ) - Mittelpunkt  des Gebiets		     *
 *		w, h	  (i  ) - Breite/Hoehe des Gebiets		     *
 *									     *
 * Return     : PQuadTree	- Baum					     *
 *									     *
 * Revisions  : 03-11-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PQuadTree	QuadTreeCreate(
float		x,
float		y,
float		w,
float		h)
{
  PQuadTree	tree;

  AllocNew(tree, TQuadTree, 1);

  tree->root   = NULL;
  tree->x      = x;
  tree->y      = y;
  tree->w      = w;
  tree->h      = h;

  return tree;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadTreeSearch	- Suche Position (x,y) im QuadTree	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : tree	  (i  ) - Baum					     *
 *		x, y	  (i  ) - Gesuchte Position			     *
 *									     *
 * Return     : PQuadNode	- Knoten, in dem Position liegt		     *
 *									     *
 * Revisions  : 03-11-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PQuadNode	QuadTreeSearch(
PQuadTree	tree,
float		x,
float		y)
{
  TQuadNode	p;
  PQuadNode	t;
  TQuadrant	q;
  float		w, h;

  /*___ Bestimme den Quadranten, in dem P liegt _____________________________*/

  p.x = x;
  p.y = y;

  t   = tree->root;
  x   = tree->x;
  y   = tree->y;
  w   = tree->w;
  h   = tree->h;
  q   = QuadNodeCompare(&p, x, y);

  if (t == NULL)
    return NULL;

  while (Child(t,q) != NULL && IsTreeNode(Child(t,q)))
  {
    t	= Child(t,q);
    x  += xf[q] * w;
    y  += yf[q] * h;
    w /= 2.0;
    h /= 2.0;
    q	= QuadNodeCompare(&p, x, y);
  }

  if (Child(t,q) != NULL)
    return Child(t,q);
  else
    return t;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadTreeInsert	- Neuen Blatt-Knoten in den Baum einfuegen   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : tree	  (i  ) - Baum					     *
 *		p	  (i  ) - Knoten				     *
 *									     *
 * Return     : TBool		- FALSE: Position ist schon belegt	     *
 *									     *
 * Revisions  : 03-11-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		QuadTreeInsert(
PQuadTree	tree,
PQuadNode	p)
{
  float		x, y, w, h;
  TQuadrant	q, qu;
  PQuadNode	r, t, u;

  /*___ Leerer Baum? Dann ist der Baum der neue Knoten. _____________________*/

  if (tree->root == NULL)
  {
    tree->root = p;
    p->parent  = NULL;
    return TRUE;
  }

  r = tree->root;
  x = tree->x;
  y = tree->y;
  w = tree->w;
  h = tree->h;

  /*___ Baum mit genau einem Blatt-Knoten? __________________________________*/

  if (IsLeafNode(r))
  {
    /*___ Neuer Knoten schon im Baum? Dann raus! ____________________________*/

    if (p->x == r->x && p->y == r->y)
      return FALSE;

    /*___ Baum um eine Stufe vergroessern, damit P eingefuegt werden kann ___*/

    u = tree->root;
    r = tree->root = QuadNodeCreate(NULL, x, y);
    q = QuadNodeCompare(u, x, y);
    LinkChild(r,q, u);
  }

  /*___ Bestimme den Quadranten, in dem P liegt _____________________________*/

  t = r;
  q = QuadNodeCompare(p, x, y);

  while (Child(t,q) != NULL && IsTreeNode(Child(t,q)))
  {
    t	= Child(t,q);
    x  += xf[q] * w;
    y  += yf[q] * h;
    w /= 2.0;
    h /= 2.0;
    q	= QuadNodeCompare(p, x, y);
  }

  /*___ Neuen Knoten P in den Baum einfuegen ________________________________*/

  if (Child(t,q) == NULL)		/* Einfuegen direkt moeglich?	     */
  {
    LinkChild(t,q, p);
    return TRUE;
  }

  if (p->x == Child(t,q)->x		/* Knoten schon vorhanden?	     */
   && p->y == Child(t,q)->y)
    return FALSE;

  /*___ Quadrant wiederholt teilen, bis p und q nicht mehr im gleichen Q. ___*/

  u = Child(t,q);			/* Quadrant ist besetzt!	     */

  do
  {
    x  += xf[q] * w;
    y  += yf[q] * h;
    w /= 2.0;
    h /= 2.0;
    LinkChild(t,q, QuadNodeCreate(NULL, x, y));
    t  = Child(t,q);
    q  = QuadNodeCompare(p, x, y);
    qu = QuadNodeCompare(u, x, y);
  } while (q == qu);

  /*___ Beide Knoten einfuegen ____________________________________________*/

  LinkChild(t,q , p);
  LinkChild(t,qu, u);

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadTreeDelete	- Blatt-Knoten aus dem Baum loeschen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : tree	  (i  ) - Baum					     *
 *		p	  (i  ) - Knoten				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 03-11-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		QuadTreeDelete(
PQuadTree	tree,
PQuadNode	p)
{
  float		x, y, w, h;
  TQuadrant	q, qf;
  PQuadNode	r, f, ft, t, temp;
  int		s;

  qf = (TQuadrant)0;

  /*___ Leerer Baum oder ungueltiger Suchknoten? ____________________________*/

  if (tree->root == NULL || p == NULL)
    return;

  r = tree->root;
  x = tree->x;
  y = tree->y;
  w = tree->w;
  h = tree->h;

  /*___ Baum mit genau einem Blatt-Knoten? __________________________________*/

  if (IsLeafNode(r))
  {
    /*___ Ist es der Knoten, der geloescht werden soll?______________________*/

    if (p->x == r->x && p->y == r->y)
      Free(tree->root);

    return;
  }

  /*___ Bestimme den Quadranten, in dem P liegt _____________________________*/

  t = r;
  f = NULL;

  do
  {
    q = QuadNodeCompare(p, x, y);

    if (Child(t,q) != NULL
     && IsTreeNode(Child(t,q))			/* Baum-Knoten mit	     */
     && (Child(t, (q+1) % 4) != NULL		/* mehr als einem Kind?      */
      || Child(t, (q+2) % 4) != NULL
      || Child(t, (q+3) % 4) != NULL))
    {
      f  = t;
      qf = q;
    }

    ft = t;
    t  = Child(t,q);
    x += xf[q] * w;
    y += yf[q] * h;
    w /= 2.0;
    h /= 2.0;
  } while (t != NULL && IsTreeNode(t));

  /*
   * F	hat den naechsten "Ahnen" mit mehr als einem Sohn,
   * QF ist der Ast, an dem P haengt.
   *
   * FT ist der Vater von T.
   */

  /*___ Ist der Knoten im Baum vorhanden? ___________________________________*/

  if (t == NULL || p->x != t->x || p->y != t->y)
    return;

  /*___ Knoten freigeben ____________________________________________________*/

  Free(t);

  Child(ft, q) = NULL;

  /*___ Evtl. Baum "zurueckschneiden", wenn moeglich ________________________*/

  s = 0;				/* Bestimme Anzahl Bruder-Blaetter   */
  for (q=Q_NW ; q<=Q_SE ; q++)
  {
    if (Child(ft,q) != NULL)
    {
      if (IsTreeNode(Child(ft,q)))
	return;
      else
	s++;
    }
  }

  if (s <= 1)				/* Kann Baum "geschnitten" werden?   */
  {
    t = (f == NULL) ? r : Child(f, qf);
    q = Q_NW;

    while (IsTreeNode(t))
    {
      while (Child(t,q) == NULL)	/* Suche das Kind != NULL	     */
	q = (TQuadrant) ((q+1) % 4);

      temp = t;
      t    = Child(t,q);
      Free(temp);
    }

    if (f == NULL)
      tree->root = t, t->parent = NULL;
    else
      LinkChild(f,qf, t);
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadTreeFree	- Freigeben des Speichers		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : tree	  (i  ) - Baum					     *
 *		p	  (i  ) - Baumknoten				     *
 *									     *
 * Return     :								     *
 *									     *
 * Revisions  : 04-12-98	- Peter Ellsiepen			     *
 *									     *
\*---------------------------------------------------------------------------*/

void		QuadTreeFree(
PQuadTree	tree,
PQuadNode	p)
{
  TIndex	i;

  for(i=0; i<4; i++)
  {
    if (p->child[i] != NULL)
    {
      if (IsTreeNode(p->child[i]))
	QuadTreeFree(tree, p->child[i]);
      else
	QuadTreeDelete(tree, p->child[i]);
    }
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadTreePrint	- Ausgeben des Baumes			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : p	  (i  ) - Baumknoten				     *
 *		l	  (i  ) - Einrueckung der Ausgabe		     *
 *									     *
 * Return     :			-					     *
 *									     *
 * Revisions  : 03-11-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		QuadTreePrint(
PQuadNode	p,
TCount		l)
{
  TIndex	i;
  TQuadrant	q;
  PElem		elem;
  char		ausgabe[100];
  char		points[20], daten[20];
  TCount	lmax = 0;

  lmax = MAX(l, lmax);
  strcpy(ausgabe, "");
  strcpy(points, "");
  strcpy(daten, "");

  for (i=0 ; i<l ; i++)
    strcat(ausgabe, "....");

  if (p == NULL)
  {
    strcat(ausgabe, "NIL");
    Message1(("%s", ausgabe));
    strcpy(ausgabe, "");
  }
  else
  {
    sprintf(points, "%f,%f", p->x, p->y);
    strcat(ausgabe, points);
    strcpy(points, "");

    if (p->data != NULL)
    {
      elem = p->data;
      sprintf(daten, "-> data: %d", elem->number);
      strcat(ausgabe, daten);
      strcpy(daten, "");
    }
    Message1(("%s", ausgabe));
    strcpy(ausgabe, "");

    if (p->data == NULL)
      for (q=Q_NW ; q<=Q_SE ; q++)
	QuadTreePrint(Child(p, q), l+1);
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadElemListAdd - ein Element anhaengen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : list	  (i  ) - Kopf der Liste			     *
 *		elem	  (i  ) - Element				     *
 *									     *
 * Return     : PElemList	- Neuer Listenkopf			     *
 *									     *
 * Revisions  : 02-07-98	- written by Martin Ammann		     *
 *		16-02-99	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PElemList	QuadElemListAdd(
PElemList	list,
PElem		elem)
{
  TCount	dummy = 1;

  SL_ADD(TElemList, dummy, list, elem);

  return list;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadElemListCreate - moegliche Elemente in Liste schreiben   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : list	  (i  ) - Kopf der Liste			     *
 *		p	  (i  ) - Baumknoten				     *
 *									     *
 * Return     : PElemList	- Liste der moeglichen Elemente		     *
 *									     *
 * Revisions  : 02-07-98	- written by Martin Ammann		     *
 *		16-02-99	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PElemList	QuadElemListCreate(
PElemList	list,
PQuadNode	p)
{
  int		i;
  PElem		elem;

  for(i=0; i<4; i++)
  {			    /* alle 4 Kinder abchecken, ob Blatt oder Knoten */
    if (p->child[i] != NULL)
    {
      if (p->child[i]->data != NULL)
      {
	 elem = p->child[i]->data;
	 list = QuadElemListAdd(list, elem);
      }
      else
	list = QuadElemListCreate(list, p->child[i]);
    }
  }

  return (list);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : QuadElemListFree - Liste freigeben			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : list	   (i ) - Kopf der Liste			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-07-98	- written by Martin Ammann		     *
 *		16-02-99	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		QuadElemListFree(
PElemList	list)
{
  if (list == NULL) return;

  SL_EACH(TElemList, list->next, TElem, elem)
    Free(_listwalk_);
  SL_NEXT

  list->next = NULL;
  list->data = NULL;
}

/*______________________________ End of File ________________________________*/
