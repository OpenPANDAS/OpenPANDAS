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
 *	Description:	This is the header file for me_qua.c.
 *
 *	File name:	$RCSfile: me_qua.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_qua.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_qua.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.6  1999/02/19 16:58:17  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.5  1999/02/16 20:59:11  ellsiepe
 * - Vereinheitlichung der Namensgebung bei externen Funktionen
 * - Ueberarbeitung einiger Funktionen
 *
 * Revision 3.4  1998/12/07 13:04:48  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.3  1998/12/01 19:27:35  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.2  1998/08/12 08:41:05  ellsiepe
 * Martin Ammann: Adaptivitaet mit Wiedervernetzung - ALPHA RELEASE -
 *
 * Revision 3.1  1997/11/03 11:55:30  ellsiepe
 * Neues Modul QuadTree fuer geometrische "Quadranten-Suchbaeume"
 *
\*---------------------------------------------------------------------------*/

#ifndef ME_QUA_H					/* include only once */
#define ME_QUA_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "mesh.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef enum
{
  Q_NW = 0,				/* Nord-West			     */
  Q_NE = 1,				/* Nord-Ost			     */
  Q_SW = 2,				/* Sued-West			     */
  Q_SE = 3				/* Sued-Ost			     */

} TQuadrant;

typedef struct _QuadNode	*PQuadNode;
typedef struct _QuadNode
{
  PQuadNode	child[4];		/* Kinder des Knotens (max. 4)	     */
  PQuadNode	parent;			/* Vater  des Knotens		     */
  float		x, y;			/* Teilungs- bzw. Datenpunkt	     */
  Pointer	data;			/* Daten  des Knotens		     */

} TQuadNode;

typedef struct _QuadTree	*PQuadTree;
typedef struct _QuadTree
{
  PQuadNode	root;			/* Wurzelknoten des Baums	     */
  float		x, y;			/* Mittelpunkt	des Gebiets	     */
  float		w, h;			/* Breite/Hoehe des Gebiets	     */

} TQuadTree;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( PQuadNode,	QuadNodeCreate,        (Pointer		data,
						float		x,
						float		y));

EXTERN( PQuadTree,	QuadTreeCreate,        (float		x,
						float		y,
						float		w,
						float		h));

EXTERN( PQuadNode,	QuadTreeSearch,        (PQuadTree	tree,
						float		x,
						float		y));

EXTERN( TBool,		QuadTreeInsert,        (PQuadTree	tree,
						PQuadNode	p));

EXTERN( void,		QuadTreeDelete,        (PQuadTree	tree,
						PQuadNode	p));

EXTERN( void,		QuadTreeFree,	       (PQuadTree	tree,
						PQuadNode	p));

EXTERN( void,		QuadTreePrint,	       (PQuadNode	p,
						TCount		l));

EXTERN( PElemList,	QuadElemListAdd,       (PElemList	list,
						PElem		elem));

EXTERN( PElemList,	QuadElemListCreate,    (PElemList	list,
						PQuadNode	p));

EXTERN( void,		QuadElemListFree,      (PElemList	list));

#endif	/* ME_QUA_H */

/*______________________________ End of File ________________________________*/
