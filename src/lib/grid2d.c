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
 *	Module:		Grid2d
 *	Description:	"Mesh generator" for 2d quadrilateral grids
 *
 *	File name:	$RCSfile: grid2d.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/grid2d.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/04/26 07:13:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: grid2d.c,v $
 * Revision 4.1  2000/04/26 07:13:07  ammann
 * Grid-Modul jetzt allgemeiner: die Seiten der Vierecksnetze muessen nicht
 * mehr parallel sein; Eingabe der vier Eckpunkte des zu vernetzenden Gebiets
 * ueber GEOM-File.
 * Zusatz in mesh.c (Zeilen 3687+3690) war noetig, da dort Abfrage gegen
 * MACHEPS zu scharf (mit 1e2 multipliziert)
 *
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:57:57  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/12/07 13:04:46  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.0  1997/08/27 16:51:38  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/27  16:49:24  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.1  1997/06/23  17:13:16  ellsiepe
 * Verwendung von ZERO statt 0.0
 *
 * Revision 2.0  1997/04/09 11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.9  1997/04/01  16:04:48  ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.8  1997/01/20 11:55:43  ellsiepe
 * Aenderung der Funktion ElemAdd: Physik-Typ als 2. Parameter
 *
 * Revision 1.7  1996/11/06  18:40:18  ellsiepe
 * Anpassung an Aenderungen im Modul Mesh
 * Konsequente Verwendung der Macros aus dem Modul Mesh
 *
 * Revision 1.6  1996/08/29  18:09:43  ellsiepe
 * Umstellung von ConstrainDof und LoadDof nach oben wegen c2man-Tool
 *
 * Revision 1.5  1996/08/15  11:53:41  eipper
 * Warnung fuer "DOF an Knoten existiert nicht" geandert bzw. auskommentiert
 *
 * Revision 1.4  1996/07/30  16:09:34  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.3  1996/07/04  15:27:40  eipper
 * Fehlermeldung f"ur falsche Achsenwahl in Grid2dLoad/Constrain ausgeben
 * Modul nur f"ur DIM=2 "ubersetzen
 *
 * Revision 1.2  1996/04/25  07:48:44  ellsiepe
 * Erzeugen von PLATE8-Gittern moeglich
 *
 * Revision 1.1  1996/04/04  08:22:44  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: grid2d.c,v 4.1 2000/04/26 07:13:07 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

#if	(DIM == 2)

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "grid2d.h"			/* prototyping			     */

#include "boundary.h"
#include "error.h"
#include "mesh.h"
#include "text.h"

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TValue	LenX = ZERO;
static	__thread TValue	LenY = ZERO;
static	__thread TCount	NumX = 0;
static	__thread TCount	NumY = 0;
static	__thread TBool	Use8 = FALSE;

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

static	TIndex	Grid2dIndex4   (TIndex		i,
				TIndex		j,
				TIndex		n);

static	TIndex	Grid2dIndex8   (TIndex		i,
				TIndex		j,
				TIndex		n);

static	void	LoadDof        (TIndex		axis,
				TIndex		n,
				TBool		middle,
				TIndex		d,
				TValue		f);

static	void	ConstrainDof   (TIndex		n,
				TIndex		d);

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
static	TIndex	Grid2dIndex4(TIndex i, TIndex j, TIndex n)
{
  TIndex	index;

  switch(n)
  {
    case 1: index = i	+  j   *(NumX+1) + 1;	break;
    case 2: index = i+1 +  j   *(NumX+1) + 1;	break;
    case 3: index = i+1 + (j+1)*(NumX+1) + 1;	break;
    case 4: index = i	+ (j+1)*(NumX+1) + 1;	break;
    default: index = 0;				break;
  }

  return index;
}

/*---------------------------------------------------------------------------*/
static	TIndex	Grid2dIndex8(TIndex i, TIndex j, TIndex n)
{
  TIndex	k0, k1, k2;			/* Anfaenge der Schichten    */
  TIndex	index;

  k0 = 2*i +  j   *(3*NumX+2);
  k1 =	 i +  j   *(3*NumX+2) + 2*NumX + 1;
  k2 = 2*i + (j+1)*(3*NumX+2);

  switch(n)
  {
    case 1:  index = k0  + 1;	break;
    case 2:  index = k0+2 + 1;	break;
    case 3:  index = k2+2 + 1;	break;
    case 4:  index = k2  + 1;	break;
    case 5:  index = k0+1 + 1;	break;
    case 6:  index = k1+1 + 1;	break;
    case 7:  index = k2+1 + 1;	break;
    case 8:  index = k1  + 1;	break;
    default: index = 0;		break;
  }

  return index;
}

/*---------------------------------------------------------------------------*/
static	void	ConstrainDof(
TIndex		n,
TIndex		d)
{
  PNode		node = NodeFromIndex(n);
  PDof		dof;

  if (d >= NodeDofs(node))
  {
    Debug(("Knoten %d hat nur %d DOFs, DOF %d existiert nicht!",
	   n, NodeDofs(node), d+1));
    return;
  }

  dof = NodeDof(node, d);
  DofNumber(dof) = -1;
  DofType(dof)	 = DT_U;
  DofDelta(dof)  = ZERO;
  DofAssign(dof) = ZERO;
}

/*---------------------------------------------------------------------------*/
static	void	LoadDof(
TIndex		axis,
TIndex		n,
TBool		middle,
TIndex		d,
TValue		f)
{
  PNode		node = NodeFromIndex(n);
  PDof		dof;

  if (d >= NodeDofs(node))
  {
    Debug(("Knoten %d hat nur %d DOFs, DOF %d existiert nicht!",
	   n, NodeDofs(node), d+1));
    return;
  }

  dof = NodeDof(node, d);
  DofNumber(dof) = -1;
  DofType(dof)	 = DT_F;

  if (!Use8)					/* 4-Knoten-Elemente	     */
  {
    /*___ Ergebnis der Integration von f ueber den Rand ist 1/2 oder 1 ______*/

    switch (NodeElems(node))
    {
      case  1: DofAssign(dof) = 0.50*f; break;		/* Ecke		     */
      case  2: DofAssign(dof) =      f; break;		/* Kante	     */
      default: Message(("LoadDof: Punkt ist kein Randpunkt!"));
    }
  }
  else						/* 8-Knoten-Elemente	     */
  {
    /*___ Ergebnis der Integration von f ueber den Rand ist 1/6,2/6 oder 4/6_*/

    switch (NodeElems(node))
    {
      case  1:
	if (middle)
	  DofAssign(dof) = 4.0/6.0*f;			/* Mittelknoten      */
	else
	  DofAssign(dof) = 1.0/6.0*f;			/* Ecke		     */
      break;

      case  2:
	  DofAssign(dof) = 2.0/6.0*f;			/* Kante	     */
      break;

      default: Message(("LoadDof: Punkt ist kein Randpunkt!"));
    }
  }

  /*___ Flaecheninhalt der Randflaeche muss auch beruecksichtigt werden _____*/

  switch (axis)
  {
    case  X: DofAssign(dof) *=			 (LenY/NumY); break;
    case  Y: DofAssign(dof) *= (LenX/NumX)		    ; break;
  }

  /*___ DOF-Wert setzen _____________________________________________________*/

  DofDelta(dof) = DofAssign(dof);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Grid2dGenerate	- Erzeuge 2d Gitter fuer einen Quader	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : shape_type(i  ) - Element-Typ				     *
 *		phys_type (i  ) - Physik-Typ				     *
 *		num_x	  (i  ) - Anzahl E. in x-Richtung		     *
 *		num_y	  (i  ) - Anzahl E. in y-Richtung		     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 10-09-95	- written by Peter Ellsiepen		     *
 *		02-02-00	- revised by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		Grid2dGenerate(
TShapeType	shape_type,
TPhysType	phys_type,
TCount		num_x,
TCount		num_y)
{
  TValue	len_x, len_y;
  TValue	an_x, an_y;
  TIndex	i, j, n;
  TCoord	coord;
  PElem		elem;
  TCoord	nod[4], direction_x, direction_y;
  PCoord	leftedge, rightedge;

  /*___ Element-Typ pruefen _________________________________________________*/

  if (shapeDef_[shape_type].nodes != 4
   && shapeDef_[shape_type].nodes != 8)
  {
    Error(("Grid2dGenerate: Falscher Element-Typ %d (%s)\n",
	   shape_type, shapeDef_[shape_type].name));
    return(FALSE);
  }

  Use8 = (shapeDef_[shape_type].nodes == 8);

  /*___ Eckknoten aus GEOM-File (boundary_) holen ___________________________*/

  AssertFatal((boundary_->verts == 4), 
  	      (TXT("number of macro nodes in geom-file must be 4!!")));

  for (j=0; j<4; j++)
  {
    nod[j][X] = boundary_->vx[j];
    nod[j][Y] = boundary_->vy[j];
  }

  /*___ Anzahl Elemente speichern + Kantenpunkte (links+rechts) ermitteln ___*/

  NumX = num_x;
  NumY = num_y;

  if (!Use8)					/* 4-Knoten-Elemente	     */
  {
    an_x = NumX;
    an_y = NumY;
    AllocNew(leftedge, TCoord, NumY+1);  
    AllocNew(rightedge, TCoord, NumY+1);  
  }
  else						/* 8-Knoten-Elemente	     */
  {
    an_x = 2*NumX;
    an_y = 2*NumY;
    AllocNew(leftedge, TCoord, 2*NumY+1);  
    AllocNew(rightedge, TCoord, 2*NumY+1);  
  }

  direction_y[X] = nod[3][X] - nod[0][X];
  direction_y[Y] = nod[3][Y] - nod[0][Y];

  for (j=0; j<=an_y; j++)
  {
    leftedge[j][X] = nod[0][X] + direction_y[X] * (TValue) j / (TValue) an_y;
    leftedge[j][Y] = nod[0][Y] + direction_y[Y] * (TValue) j / (TValue) an_y;
  }

  direction_y[X] = nod[2][X] - nod[1][X];
  direction_y[Y] = nod[2][Y] - nod[1][Y];

  for (j=0; j<=an_y; j++)
  {
    rightedge[j][X] = nod[1][X] + direction_y[X] * (TValue) j / (TValue) an_y;
    rightedge[j][Y] = nod[1][Y] + direction_y[Y] * (TValue) j / (TValue) an_y;
  }
  
  /*___ Knoten generieren ___________________________________________________*/

  NodeInit();

  if (!Use8)					/* 4-Knoten-Elemente	     */
  {
    for (j=0 ; j<=NumY ; j++)
    {
      direction_x[X] = rightedge[j][X] - leftedge[j][X];
      direction_x[Y] = rightedge[j][Y] - leftedge[j][Y];

      for (i=0 ; i<=NumX ; i++)
      {
	coord[X] = leftedge[j][X] + direction_x[X] * 
						(TValue) i / (TValue) NumX;
        coord[Y] = leftedge[j][Y] + direction_x[Y] * 
						(TValue) i / (TValue) NumX;

	(void) NodeAdd(coord);
      }
    }
  }
  else						/* 8-Knoten-Elemente	     */
  {
    for (j=0 ; j<=NumY*2 ; j++)
    {
      direction_x[X] = rightedge[j][X] - leftedge[j][X];
      direction_x[Y] = rightedge[j][Y] - leftedge[j][Y];

      if (j % 2 == 0)
      {
	for (i=0 ; i<=NumX*2 ; i++)
	{
	 coord[X] = leftedge[j][X] + direction_x[X] * 
					(TValue) i / (TValue) NumX / 2.0;
         coord[Y] = leftedge[j][Y] + direction_x[Y] * 
					(TValue) i / (TValue) NumX / 2.0;

	  (void) NodeAdd(coord);
	}
      }
      else
      {
	for (i=0 ; i<=NumX ; i++)
	{
	  coord[X] = leftedge[j][X] + direction_x[X] * 
						  (TValue) i / (TValue) NumX;
          coord[Y] = leftedge[j][Y] + direction_x[Y] * 
						  (TValue) i / (TValue) NumX;

	  (void) NodeAdd(coord);
	}
      }
    }
  }

  /*___ Elemente generieren _________________________________________________*/

  ElemInit();

  if (!Use8)					/* 4-Knoten-Elemente	     */
  {
    for (j=0 ; j<NumY ; j++)
      for (i=0 ; i<NumX ; i++)
      {
	elem = ElemAdd(shape_type, phys_type);

	for (n=1 ; n<=4 ; n++)
	  ElemNodeAdd(elem, NodeFromIndex(Grid2dIndex4(i, j, n)));
      }
  }
  else						/* 8-Knoten-Elemente	     */
  {
    for (j=0 ; j<NumY ; j++)
      for (i=0 ; i<NumX ; i++)
      {
	elem = ElemAdd(shape_type, phys_type);

	for (n=1 ; n<=8 ; n++)
	  ElemNodeAdd(elem, NodeFromIndex(Grid2dIndex8(i, j, n)));
      }
  }

  /*___ Speicher freigeben __________________________________________________*/
  
  Free(leftedge);
  Free(rightedge);

  /*___ Freiheitsgrade initialisieren / Netzintegritaet pruefen _____________*/

  MeshDofsAlloc(mesh_);

  return(TRUE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Grid2dConstrain - Fixiere eine Seite des Rechtecks	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : axis	  (i  ) - Index der Achse (X, Y)		     *
 *		side	  (i  ) - Seite (-1=links, 1=rechts)		     *
 *		dof	  (i  ) - Index des Freiheitsgrades		     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 10-09-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		Grid2dConstrain(
TIndex		axis,
TIndex		side,
TIndex		dof)
{
  TIndex	i,j;
  TBool		ok = TRUE;

  switch (side*(axis+1))
  {
    case -(X+1):
      i = 0;
      if (!Use8)
      {
	for (j=0 ; j<NumY ; j++)
	{
	  ConstrainDof(Grid2dIndex4(i, j, 1), dof);
	  ConstrainDof(Grid2dIndex4(i, j, 4), dof);
	}
      }
      else
      {
	for (j=0 ; j<NumY ; j++)
	{
	  ConstrainDof(Grid2dIndex8(i, j, 1), dof);
	  ConstrainDof(Grid2dIndex8(i, j, 4), dof);
	  ConstrainDof(Grid2dIndex8(i, j, 8), dof);
	}
      }
    break;

    case X+1:
      i = NumX-1;
      if (!Use8)
      {
	for (j=0 ; j<NumY ; j++)
	{
	  ConstrainDof(Grid2dIndex4(i, j, 2), dof);
	  ConstrainDof(Grid2dIndex4(i, j, 3), dof);
	}
      }
      else
      {
	for (j=0 ; j<NumY ; j++)
	{
	  ConstrainDof(Grid2dIndex8(i, j, 2), dof);
	  ConstrainDof(Grid2dIndex8(i, j, 3), dof);
	  ConstrainDof(Grid2dIndex8(i, j, 6), dof);
	}
      }
    break;

    case -(Y+1):
      j = 0;
      if (!Use8)
      {
	for (i=0 ; i<NumX ; i++)
	{
	  ConstrainDof(Grid2dIndex4(i, j, 1), dof);
	  ConstrainDof(Grid2dIndex4(i, j, 2), dof);
	}
      }
      else
      {
	for (i=0 ; i<NumX ; i++)
	{
	  ConstrainDof(Grid2dIndex8(i, j, 1), dof);
	  ConstrainDof(Grid2dIndex8(i, j, 2), dof);
	  ConstrainDof(Grid2dIndex8(i, j, 5), dof);
	}
      }
    break;

    case Y+1:
      j = NumY-1;
      if (!Use8)
      {
	for (i=0 ; i<NumX ; i++)
	{
	  ConstrainDof(Grid2dIndex4(i, j, 3), dof);
	  ConstrainDof(Grid2dIndex4(i, j, 4), dof);
	}
      }
      else
      {
	for (i=0 ; i<NumX ; i++)
	{
	  ConstrainDof(Grid2dIndex8(i, j, 3), dof);
	  ConstrainDof(Grid2dIndex8(i, j, 4), dof);
	  ConstrainDof(Grid2dIndex8(i, j, 7), dof);
	}
      }
    break;

    default:
      Error(("Grid2dConstrain: Falsche Achsen/Seiten Bezeichnung!"));
      ok = FALSE;
    break;
  }

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Grid2dLoad	- Belaste eine Seite des Rechtecks	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : axis	  (i  ) - Index der Achse (X, Y)		     *
 *		side	  (i  ) - Seite (-1=links, 1=rechts)		     *
 *		dof	  (i  ) - Index des Freiheitsgrades		     *
 *		load	  (i  ) - Last					     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 10-09-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		Grid2dLoad(
TIndex		axis,
TIndex		side,
TIndex		dof,
TValue		load)
{
  TIndex	i,j;
  TBool		ok = TRUE;

  switch (side*(axis+1))
  {
    case -(X+1):
      i = 0;
      if (!Use8)
      {
	for (j=0 ; j<NumY ; j++)
	{
	  LoadDof(axis, Grid2dIndex4(i, j, 1), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex4(i, j, 4), FALSE, dof, load);
	}
      }
      else
      {
	for (j=0 ; j<NumY ; j++)
	{
	  LoadDof(axis, Grid2dIndex8(i, j, 1), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex8(i, j, 4), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex8(i, j, 8),	TRUE, dof, load);
	}
      }
    break;

    case X+1:
      i = NumX-1;
      if (!Use8)
      {
	for (j=0 ; j<NumY ; j++)
	{
	  LoadDof(axis, Grid2dIndex4(i, j, 2), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex4(i, j, 3), FALSE, dof, load);
	}
      }
      else
      {
	for (j=0 ; j<NumY ; j++)
	{
	  LoadDof(axis, Grid2dIndex8(i, j, 2), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex8(i, j, 3), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex8(i, j, 6),	TRUE, dof, load);
	}
      }
    break;

    case -(Y+1):
      j = 0;
      if (!Use8)
      {
	for (i=0 ; i<NumX ; i++)
	{
	  LoadDof(axis, Grid2dIndex4(i, j, 1), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex4(i, j, 2), FALSE, dof, load);
	}
      }
      else
      {
	for (i=0 ; i<NumX ; i++)
	{
	  LoadDof(axis, Grid2dIndex8(i, j, 1), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex8(i, j, 2), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex8(i, j, 5),	TRUE, dof, load);
	}
      }
    break;

    case Y+1:
      j = NumY-1;
      if (!Use8)
      {
	for (i=0 ; i<NumX ; i++)
	{
	  LoadDof(axis, Grid2dIndex4(i, j, 3), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex4(i, j, 4), FALSE, dof, load);
	}
      }
      else
      {
	for (i=0 ; i<NumX ; i++)
	{
	  LoadDof(axis, Grid2dIndex8(i, j, 3), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex8(i, j, 4), FALSE, dof, load);
	  LoadDof(axis, Grid2dIndex8(i, j, 7),	TRUE, dof, load);
	}
      }
    break;

    default:
      Error(("Grid2dLoad: Falsche Achsen/Seiten Bezeichnung!"));
      ok = FALSE;
    break;
  }

  return(ok);
}

#endif /* DIM */

/*______________________________ End of File ________________________________*/

