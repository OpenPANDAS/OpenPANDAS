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
 *	Module:		Grid3d
 *	Description:	"Mesh generator" for 3d brick grids
 *
 *	File name:	$RCSfile: grid3d.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/grid3d.c,v $
 *	Author:		Peter Ellsiepen, Gernot Eipper
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: grid3d.c,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 19:14:51  ellsiepe
 * Anpassungen, damit PANDAS 3D wieder laeuft
 *
 * Revision 3.1  1999/02/19 16:57:58  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:39  ellsiepe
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
 * Revision 1.11  1997/04/01  16:04:48	ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.10  1997/01/20 11:55:43  ellsiepe
 * Aenderung der Funktion ElemAdd: Physik-Typ als 2. Parameter
 *
 * Revision 1.9  1996/11/06  18:40:18  ellsiepe
 * Anpassung an Aenderungen im Modul Mesh
 * Konsequente Verwendung der Macros aus dem Modul Mesh
 *
 * Revision 1.8  1996/08/22  13:44:32  eipper
 * Last und DOFs an Teilen der Oberflaeche aufbringen (Grid3dSurfLoad/Constrain)
 * Knotenlasten zu bestehenden Knotenlasten aufaddieren
 *
 * Revision 1.7  1996/08/15  11:53:41  eipper
 * Warnung fuer "DOF an Knoten existiert nicht" geandert bzw. auskommentiert
 *
 * Revision 1.6  1996/07/30  16:09:34  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.5  1996/07/04  15:46:47  eipper
 * Netzgenerierung und Randbedingungen f"ur BRICK20-Elemente implementiert
 * Modul nur f"ur DIM=3 "ubersetzen
 *
 * Revision 1.4  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.3  1996/03/25  19:09:54  ellsiepe
 * "Taufe"
 *
 * Revision 1.2  1996/02/15  21:21:15  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
 * Revision 1.1  1995/10/28  18:42:11  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: grid3d.c,v 4.0 1999/12/22 11:37:04 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

#if	(DIM == 3)

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "grid3d.h"
#include "mesh.h"

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TValue	LenX  = ZERO;
static	__thread TValue	LenY  = ZERO;
static	__thread TValue	LenZ  = ZERO;
static	__thread TCount	NumX  = 0;
static	__thread TCount	NumY  = 0;
static	__thread TCount	NumZ  = 0;
static	__thread TBool	Use20 = FALSE;

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

static	TIndex	Grid3dIndex8   (TIndex		i,
				TIndex		j,
				TIndex		k);

static	TIndex	Grid3dIndex20  (TIndex		i,
				TIndex		j,
				TIndex		k);

static	void	ConstrainDof   (TIndex		n,
				TIndex		d,
				TIndex		fix);

static	void	LoadDof        (TIndex		axis,
				TIndex		n,
				TBool		middle,
				TIndex		d,
				TValue		f,
				TBool		update);

static	void	LoadHalfDof    (TIndex		n,
				TIndex		dof);

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Knotenindex f"ur 8-Knoten-Element                            *
\*---------------------------------------------------------------------------*/
static	TIndex	Grid3dIndex8(
TIndex		i,
TIndex		j,
TIndex		k)
{
  TIndex	index;

  index = k*(NumX+1)*(NumY+1) + j*(NumX+1) + i + 1;

  return index;
}

/*---------------------------------------------------------------------------*\
 *		Knotenindex f"ur 20-Knoten-Element                           *
\*---------------------------------------------------------------------------*/
static	TIndex	Grid3dIndex20(
TIndex		i,
TIndex		j,
TIndex		k)
{
  TIndex	index;
  TIndex	k1, k2, k3, k4;

  k1 = 2*NumX + 1;			/* Knoten in X-Richtung, Rand	     */
  k2 =	 NumX + 1;			/* Knoten in X-Richtung, Mitte	     */
  k3 = (NumY+1)*k1 + NumY*k2;		/* Knoten in XY-Schicht, Rand	     */
  k4 = (NumY+1)*k2;			/* Knoten in XY-Schicht, Mitte	     */

  if ((k % 2 == 0) && (j % 2 == 0))
  {
    /*___ vorderer/hintere Kanten, (oben/unten) _____________________________*/

    index = (k3+k4)*(k/2)      + (k1+k2)*(j/2)	    + i     + 1;
  }
  else if ((k % 2 == 0) && (j % 2 == 1) && (i % 2 == 0))
  {
    /*___ mittlere Seitenknoten (Y-Richtung) ________________________________*/

    index = (k3+k4)*(k/2)      + (k1+k2)*(j/2) + k1 + (i/2) + 1;
  }
  else if ((k % 2 == 1) && (j % 2 == 0) && (i % 2 == 0))
  {
    /*___ mittlere Seitenknoten (Z-Richtung) ________________________________*/

    index = (k3+k4)*(k/2) + k3 + k2*(j/2)	    + (i/2) + 1;
  }
  else
  {
    Error(("Grid3dIndex20: Knoten existiert nicht!"));
    index = 1;
  }

  return index;
}


/*---------------------------------------------------------------------------*\
 *		Freiheitsgrad an Knoten sperren (d=0)			     *
\*---------------------------------------------------------------------------*/
static	void	ConstrainDof(
TIndex		n,					    /* Knoten Index  */
TIndex		d,					    /* Freiheitsgrad */
TIndex		fix)					    /* DOF sperren ? */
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
  DofAssign(dof) = ZERO;
  DofDelta(dof)  = ZERO;

  if (fix == 1)
    DofType(dof) = DT_U;
  else
    DofType(dof) = DT_None;
}

/*---------------------------------------------------------------------------*\
 *		Last an Knoten aufbringen (f=..)			     *
\*---------------------------------------------------------------------------*/
static	void	LoadDof(
TIndex		axis,					    /* Achse	     */
TIndex		n,					    /* Knoten Index  */
TBool		middle,					    /* Mittenknoten ?*/
TIndex		d,					    /* Freiheitsgrad */
TValue		f,					    /* Last	     */
TBool		update)					    /* Wert-Update?  */
{
  PNode		node = NodeFromIndex(n);
  PDof		dof;
  TValue	value;

  if (d >= NodeDofs(node))
  {
    Debug(("Knoten %d hat nur %d DOFs, DOF %d existiert nicht!",
	   n, NodeDofs(node), d+1));
    return;
  }

  dof = NodeDof(node, d);

  DofNumber(dof) = -1;
  DofType(dof)	 = DT_F;

  if (!Use20)						/* 8-Knoten-Elemente */
  {
    /*___ Ergebnis der Integration von f ueber den Rand ist 1/4,1/2 oder 1 __*/

    switch (NodeElems(node))
    {
      case  1: value = 0.25*f; break;			/* Ecke		     */
      case  2: value = 0.50*f; break;			/* Kante	     */
      case  4: value =	    f; break;			/* Flaeche	     */
      default:
        Message(("LoadDof: Punkt ist kein Randpunkt!"));
	return;
    }
  }
  else							/* 20-Knoten-Elemente*/
  {
    /*___ Ergebnis der Integration von f ueber den Rand eines Elements ______*/
    /*___ der Kantenl"ange 1 ist -1/12 (Ecke), +1/3 (Mitte) [Bathe, S.218] __*/

    switch (NodeElems(node))
    {
      case  1:						/* Ecke		     */
	if (middle)
	  value = +1.0/3.0*f;
	else
	  value = -1.0/12.0*f;
      break;

      case  2:						/* Kante	     */
	if (middle)
	  value = +2.0/3.0*f;
	else
	  value = -1.0/6.0*f;
      break;

      case  4:						/* Flaeche	     */
	value =   -1.0/3.0*f;
      break;

      default:
        Warning(("LoadDof: Punkt ist kein Randpunkt!"));
	return;
    }
  }

  /*___ Flaecheninhalt der Randflaeche muss auch beruecksichtigt werden _____*/

  switch (axis)
  {
    case  X: value *=		     (LenY/NumY) * (LenZ/NumZ); break;
    case  Y: value *= (LenX/NumX)		 * (LenZ/NumZ); break;
    case  Z: value *= (LenX/NumX) * (LenY/NumY)		      ; break;
  }

  /*___ DOF-Wert addieren oder setzen _______________________________________*/

  if (update)
  {
    DofAssign(dof) += value;
    DofDelta(dof)   = DofAssign(dof);
  }
  else
    DofDelta(dof)   = value;
}

/*---------------------------------------------------------------------------*\
 *		Last an Knoten halbieren (f=..)				     *
\*---------------------------------------------------------------------------*/
static	void	LoadHalfDof(
TIndex		n,					    /* Knoten Index  */
TIndex		dof)					    /* Freiheitsgrad */
{
  PNode		node = NodeFromIndex(n);

  if (dof < NodeDofs(node))
    NodeDofDelta(node, dof) *= 0.5;
}


/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Grid3dGenerate	- Erzeuge 3d Gitter fuer einen Quader	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : shape_type(i  ) - Element-Typ				     *
 *		phys_type (i  ) - Physik-Typ				     *
 *		min_?	  (i  ) - Intervall in ?-Richtung		     *
 *		max_?	  (i  ) -					     *
 *		num_?	  (i  ) - Anzahl Elemente in ?-Richtung		     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 10-09-95	- written by Peter Ellsiepen		     *
 *	      : 13-06-96	- revised by Gernot Eipper (erw. auf BRICK20)*
 *									     *
\*---------------------------------------------------------------------------*/

TBool		Grid3dGenerate(
TShapeType	shape_type,
TPhysType	phys_type,
TValue		min_x,
TValue		max_x,
TCount		num_x,
TValue		min_y,
TValue		max_y,
TCount		num_y,
TValue		min_z,
TValue		max_z,
TCount		num_z)
{
  TValue	len_x = max_x - min_x;
  TValue	len_y = max_y - min_y;
  TValue	len_z = max_z - min_z;
  TValue	delta_x;
  TValue	delta_y;
  TValue	delta_z;
  TIndex	i,j,k;
  TCoord	coord;
  PElem		elem;

  /*___ Gitter-Groessen speichern ___________________________________________*/

  NumX = num_x; LenX = len_x;
  NumY = num_y; LenY = len_y;
  NumZ = num_z; LenZ = len_z;

  delta_x = len_x / (TValue) NumX;
  delta_y = len_y / (TValue) NumY;
  delta_z = len_z / (TValue) NumZ;

  /*___ Element-Typ pruefen _________________________________________________*/

  if (shapeDef_[shape_type].nodes != 8
   && shapeDef_[shape_type].nodes != 20)
  {
    Error(("Grid3dGenerate: Falscher Element-Typ %d (%s)\n",
	   shape_type, shapeDef_[shape_type].name));
    return(FALSE);
  }

  Use20 = (shapeDef_[shape_type].nodes == 20);

  /*___ Knoten generieren ___________________________________________________*/

  NodeInit();

  if (!Use20)					/* 8-Knoten-Elemente	     */
  {
    for (k=0 ; k<=NumZ ; k++)
    {
      coord[Z] = min_z + delta_z * (TValue) k;

      for (j=0 ; j<=NumY ; j++)
      {
	coord[Y] = min_y + delta_y * (TValue) j;

	for (i=0 ; i<=NumX ; i++)
	{
	  coord[X] = min_x + delta_x * (TValue) i;

	  (void) NodeAdd(coord);
	}
      }
    }
  }
  else						/* 20-Knoten-Elemente	     */
  {
    for (k=0; k<=2*NumZ; k++)
    {
      coord[Z] = min_z + delta_z * (TValue) k / 2.0;

      for (j=0; j<=2*NumY; j++)
      {
	coord[Y] = min_y + delta_y * (TValue) j / 2.0;

	if ((k % 2 == 0) && (j % 2 == 0))	/* k gerade UND  j gerade    */
	{
	  for (i=0; i<=2*NumX; i++)
	  {
	    coord[X] = min_x + delta_x * (TValue) i / 2.0;

	    (void) NodeAdd(coord);
	  }
	}
	else if ((k % 2 == 0) || (j % 2 == 0))	/* k gerade ODER j gerade    */
	{
	  for (i=0; i<=NumX; i++)
	  {
	    coord[X] = min_x + delta_x * (TValue) i;

	    (void) NodeAdd(coord);
	  }
	}
      }
    }
  }

  /*___ Elemente generieren _________________________________________________*/

  ElemInit();

  if (!Use20)					/* 8-Knoten-Elemente	     */
  {
    for (k=0 ; k<NumZ ; k++)
      for (j=0 ; j<NumY ; j++)
	for (i=0 ; i<NumX ; i++)
	{
	  elem = ElemAdd(shape_type, phys_type);

	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex8(i  , j  , k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex8(i+1, j  , k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex8(i+1, j  , k+1)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex8(i  , j  , k+1)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex8(i  , j+1, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex8(i+1, j+1, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex8(i+1, j+1, k+1)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex8(i  , j+1, k+1)));
	}
  }
  else						/* 20-Knoten-Elemente	     */
  {
    for (k=0; k<2*NumZ; k+=2)
    {
      for (j=0; j<2*NumY; j+=2)
      {
	for (i=0; i<2*NumX; i+=2)
	{
	  elem = ElemAdd(shape_type, phys_type);

	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i  , j	, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+2, j	, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+2, j	, k+2)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i  , j	, k+2)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i  , j+2, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+2, j+2, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+2, j+2, k+2)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i  , j+2, k+2)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+1, j	, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+2, j	, k+1)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+1, j	, k+2)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i  , j	, k+1)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+1, j+2, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+2, j+2, k+1)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+1, j+2, k+2)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i  , j+2, k+1)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i  , j+1, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+2, j+1, k  )));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i+2, j+1, k+2)));
	  ElemNodeAdd(elem, NodeFromIndex(Grid3dIndex20(i  , j+1, k+2)));
	}
      }
    }
  }

  /*___ Freiheitsgrade initialisieren / Netzintegritaet pruefen _____________*/

  MeshDofsAlloc(mesh_);

  return(TRUE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Grid3dConstrain - Fixiere eine Seite des Quaders	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : axis	  (i  ) - Index der Achse (X, Y, Z)		     *
 *		side	  (i  ) - Seite (-1=links, 1=rechts)		     *
 *		dof	  (i  ) - Index des Freiheitsgrades		     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 10-09-95	- written by Peter Ellsiepen		     *
 *	      : 14-06-96	- revised by Gernot Eipper (erw. auf BRICK20)*
 *									     *
\*---------------------------------------------------------------------------*/

TBool		Grid3dConstrain(
TIndex		axis,
TIndex		side,
TIndex		dof)
{
  TIndex	i,j,k;
  TBool		ok = TRUE;
  TIndex	fix = 1;			/* Freiheitsgrad sperren     */

  switch (side*(axis+1))
  {
    case -(X+1):
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	i = 0;
	for (j=0 ; j<=NumY ; j++)
	  for (k=0 ; k<=NumZ ; k++)
	    ConstrainDof(Grid3dIndex8(i, j, k), dof, fix);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	i = 0;
	for (j=0 ; j<=2*NumY ; j+=2)
	  for (k=0 ; k<=2*NumZ ; k++)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
	for (j=1 ; j<=2*NumY ; j+=2)
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
      }
    break;

    case X+1:
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	i = NumX;
	for (j=0 ; j<=NumY ; j++)
	  for (k=0 ; k<=NumZ ; k++)
	    ConstrainDof(Grid3dIndex8(i, j, k), dof, fix);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	i = 2*NumX;
	for (j=0 ; j<=2*NumY ; j+=2)
	  for (k=0 ; k<=2*NumZ ; k++)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
	for (j=1 ; j<=2*NumY ; j+=2)
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
      }
    break;

    case -(Y+1):
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	j = 0;
	for (i=0 ; i<=NumX ; i++)
	  for (k=0 ; k<=NumZ ; k++)
	    ConstrainDof(Grid3dIndex8(i, j, k), dof, fix);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	j = 0;
	for (i=0 ; i<=2*NumX ; i+=2)
	  for (k=0 ; k<=2*NumZ ; k++)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
	for (i=1 ; i<=2*NumX ; i+=2)
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
      }
    break;

    case Y+1:
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	j = NumY;
	for (i=0 ; i<=NumX ; i++)
	  for (k=0 ; k<=NumZ ; k++)
	    ConstrainDof(Grid3dIndex8(i, j, k), dof, fix);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	j = 2*NumY;
	for (i=0 ; i<=2*NumX ; i+=2)
	  for (k=0 ; k<=2*NumZ ; k++)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
	for (i=1 ; i<=2*NumX ; i+=2)
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
      }
    break;

    case -(Z+1):
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	k = 0;
	for (i=0 ; i<=NumX ; i++)
	  for (j=0 ; j<=NumY ; j++)
	    ConstrainDof(Grid3dIndex8(i, j, k), dof, fix);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	k = 0;
	for (i=0 ; i<=2*NumX ; i+=2)
	  for (j=0 ; j<=2*NumY ; j++)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
	for (i=1 ; i<=2*NumX ; i+=2)
	  for (j=0 ; j<=2*NumY ; j+=2)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
      }
    break;

    case Z+1:
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	k = NumZ;
	for (i=0 ; i<=NumX ; i++)
	  for (j=0 ; j<=NumY ; j++)
	    ConstrainDof(Grid3dIndex8(i, j, k), dof, fix);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	k = 2*NumZ;
	for (i=0 ; i<=2*NumX ; i+=2)
	  for (j=0 ; j<=2*NumY ; j++)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
	for (i=1 ; i<=2*NumX ; i+=2)
	  for (j=0 ; j<=2*NumY ; j+=2)
	    ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
      }
    break;

    default:
      Error(("Grid3dConstrain: Falsche Achsen/Seiten Bezeichnung!"));
      ok = FALSE;
    break;
  }

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Grid3dLoad	- Belaste eine Seite des Quaders	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : axis	  (i  ) - Index der Achse (X, Y, Z)		     *
 *		side	  (i  ) - Seite (-1=links, 1=rechts)		     *
 *		dof	  (i  ) - Index des Freiheitsgrades		     *
 *		load	  (i  ) - Last					     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 10-09-95	- written by Peter Ellsiepen		     *
 *	      : 14-06-96	- revised by Gernot Eipper (erw. auf BRICK20)*
 *									     *
\*---------------------------------------------------------------------------*/

TBool		Grid3dLoad(
TIndex		axis,
TIndex		side,
TIndex		dof,
TValue		load)
{
  TIndex	i,j,k;
  TBool		ok = TRUE;

  switch (side*(axis+1))
  {
    case -(X+1):
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	i = 0;
	for (j=0 ; j<=NumY ; j++)
	  for (k=0 ; k<=NumZ ; k++)
	    LoadDof(X, Grid3dIndex8(i, j, k), FALSE, dof, load, TRUE);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	i = 0;
	for (j=0 ; j<=2*NumY ; j+=2)
	{
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    LoadDof(X, Grid3dIndex20(i, j, k), FALSE, dof, load, TRUE);
	  for (k=1 ; k<=2*NumZ ; k+=2)
	    LoadDof(X, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
	}
	for (j=1 ; j<=2*NumY ; j+=2)
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    LoadDof(X, Grid3dIndex20(i, j, k),	 TRUE, dof, load, TRUE);
      }
    break;

    case X+1:
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	i = NumX;
	for (j=0 ; j<=NumY ; j++)
	  for (k=0 ; k<=NumZ ; k++)
	    LoadDof(X, Grid3dIndex8(i, j, k), FALSE, dof, load, TRUE);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	i = 2*NumX;
	for (j=0 ; j<=2*NumY ; j+=2)
	{
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    LoadDof(X, Grid3dIndex20(i, j, k), FALSE, dof, load, TRUE);
	  for (k=1 ; k<=2*NumZ ; k+=2)
	    LoadDof(X, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
	}
	for (j=1 ; j<=2*NumY ; j+=2)
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    LoadDof(X, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
      }
    break;

    case -(Y+1):
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	j = 0;
	for (i=0 ; i<=NumX ; i++)
	  for (k=0 ; k<=NumZ ; k++)
	    LoadDof(Y, Grid3dIndex8(i, j, k), FALSE, dof, load, TRUE);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	j = 0;
	for (i=0 ; i<=2*NumX ; i+=2)
	{
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    LoadDof(Y, Grid3dIndex20(i, j, k), FALSE, dof, load, TRUE);
	  for (k=1 ; k<=2*NumZ ; k+=2)
	    LoadDof(Y, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
	}
	for (i=1 ; i<=2*NumX ; i+=2)
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    LoadDof(Y, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
      }
    break;

    case Y+1:
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	j = NumY;
	for (i=0 ; i<=NumX ; i++)
	  for (k=0 ; k<=NumZ ; k++)
	    LoadDof(Y, Grid3dIndex8(i, j, k), FALSE, dof, load, TRUE);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	j = 2*NumY;
	for (i=0 ; i<=2*NumX ; i+=2)
	{
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    LoadDof(Y, Grid3dIndex20(i, j, k), FALSE, dof, load, TRUE);
	  for (k=1 ; k<=2*NumZ ; k+=2)
	    LoadDof(Y, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
	}
	for (i=1 ; i<=2*NumX ; i+=2)
	  for (k=0 ; k<=2*NumZ ; k+=2)
	    LoadDof(Y, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
      }
    break;

    case -(Z+1):
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	k = 0;
	for (i=0 ; i<=NumX ; i++)
	  for (j=0 ; j<=NumY ; j++)
	    LoadDof(Z, Grid3dIndex8(i, j, k), FALSE, dof, load, TRUE);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	k = 0;
	for (i=0 ; i<=2*NumX ; i+=2)
	{
	  for (j=0 ; j<=2*NumY ; j+=2)
	    LoadDof(Z, Grid3dIndex20(i, j, k), FALSE, dof, load, TRUE);
	  for (j=1 ; j<=2*NumY ; j+=2)
	    LoadDof(Z, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
	}
	for (i=1 ; i<=2*NumX ; i+=2)
	  for (j=0 ; j<=2*NumY ; j+=2)
	    LoadDof(Z, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
      }
    break;

    case Z+1:
      if (!Use20)				/* 8-Knoten-Elemente	     */
      {
	k = NumZ;
	for (i=0 ; i<=NumX ; i++)
	  for (j=0 ; j<=NumY ; j++)
	    LoadDof(Z, Grid3dIndex8(i, j, k), FALSE, dof, load, TRUE);
      }
      else					/* 20-Knoten-Elemente	     */
      {
	k = 2*NumZ;
	for (i=0 ; i<=2*NumX ; i+=2)
	{
	  for (j=0 ; j<=2*NumY ; j+=2)
	    LoadDof(Z, Grid3dIndex20(i, j, k), FALSE, dof, load, TRUE);
	  for (j=1 ; j<=2*NumY ; j+=2)
	    LoadDof(Z, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
	}
	for (i=1 ; i<=2*NumX ; i+=2)
	  for (j=0 ; j<=2*NumY ; j+=2)
	    LoadDof(Z, Grid3dIndex20(i, j, k),	TRUE, dof, load, TRUE);
      }
    break;

    default:
      Error(("Grid3dLoad: Falsche Achsen/Seiten Bezeichnung!"));
      ok = FALSE;
    break;
  }

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Grid3dSurfLoad	- Belaste einen Teil der Oberfl"ache	     *
 *				  (Normale in positive Z-Richtung)	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : x1, y1	  (i  ) - Koordinaten einer Ecke		     *
 *		lx, ly	  (i  ) - Kantenlaenge eines Rechtecks, auf dem Last *
 *		dof	  (i  ) - Index des Freiheitsgrades		     *
 *		load	  (i  ) - Last					     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 19-08-96	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		Grid3dSurfLoad(
TValue		pos_x,
TValue		pos_y,
TValue		len_x,
TValue		len_y,
TIndex		dof,
TValue		load)
{
  TValue	delta_x;
  TValue	delta_y;
  TIndex	i,j,k;
  TIndex	i0,j0,i1,j1,tmp;
  PNode		node;
  TBool		ok = TRUE;

  delta_x = LenX / (TValue) NumX;
  delta_y = LenY / (TValue) NumY;

  if ((pos_x > LenX) || (pos_x < 0) || (pos_y > LenY) || (pos_y < 0))
  {
    Error(("Grid3dSurfLoad: falsche Koordinate fuer pos_x / pos_y!"));
    return(FALSE);
  }

  if (Use20)
  {
    /*___ Index des Anfangspunktes festlegen ________________________________*/
    /*___ Element mit den naechst kleineren Koordinaten _____________________*/

    i = 0;
    while (pos_x >= i*delta_x)
      i++;
    i0 = 2*(i-1);

    j = 0;
    while (pos_y >= j*delta_y)
      j++;
    j0 = 2*(j-1);

    /*___ Index des Endpunktes festlegen ____________________________________*/
    /*___ Element mit den naechst kleineren Koordinaten _____________________*/

    i1 = 2*((pos_x+len_x)/delta_x);
    i1 = MIN(i1, 2*NumX);

    j1 = 2*((pos_y+len_y)/delta_y);
    j1 = MIN(j1, 2*NumY);

    /*___ Anfangs- und Endindex in der Reihenfolge sortieren ________________*/

    tmp = MIN(i0,i1);
    i1	= MAX(i0,i1);
    i0	= tmp;

    tmp = MIN(j0,j1);
    j1	= MAX(j0,j1);
    j0	= tmp;

    /*___ Koordinaten, Freiheitsgrad und Last ausgeben ______________________*/

    Message(("sur_forc: (wahre Anf-Pos.) pos_x: %4.2f m, pos_y: %4.2f m",
	     (i0/2)*delta_x, (j0/2)*delta_y));
    Message(("sur_forc: (wahre End-Pos.) pos_x: %4.2f m, pos_y: %4.2f m",
	     (i1/2)*delta_x, (j1/2)*delta_y));
    Message(("sur_forc: Freiheitsgrad: %1d, Belastung: %g N/m^2",
	     dof+1,load));

    /*___ Last auf entsprechende Oberflaeche aufbringen (nur Delta!) ________*/

    k = 2*NumZ;

    for (i=i0; i<=i1 ; i+=2)
    {
      for (j=j0; j<=j1 ; j+=2)
	LoadDof(Z, Grid3dIndex20(i, j, k), FALSE, dof, load, FALSE);
      for (j=j0+1 ; j<=j1 ; j+=2)
	LoadDof(Z, Grid3dIndex20(i, j, k), TRUE,  dof, load, FALSE);
    }
    for (i=i0+1 ; i<=i1 ; i+=2)
      for (j=j0 ; j<=j1 ; j+=2)
	LoadDof(Z, Grid3dIndex20(i, j, k), TRUE,  dof, load, FALSE);

    /*___ Kanten skalieren, die unbelastete Nachbarn haben __________________*/
    /* => Last halbieren, wenn diese nicht am Rand liegen (nur Delta!) ______*/

    if (i0 > 0)
    {
      for (j=j0 ; j<=j1 ; j++)
	LoadHalfDof(Grid3dIndex20(i0, j, k), dof);
    }

    if (i1 < 2*NumX)
    {
      for (j=j0 ; j<=j1 ; j++)
	LoadHalfDof(Grid3dIndex20(i1, j, k), dof);
    }

    if (j0 > 0)
    {
      for (i=i0 ; i<=i1 ; i++)
	LoadHalfDof(Grid3dIndex20(i, j0, k), dof);
    }

    if (j1 < 2*NumY)
    {
      for (i=i0 ; i<=i1 ; i++)
	LoadHalfDof(Grid3dIndex20(i, j1, k), dof);
    }

    /*___ Alle Knotenlasten updaten _________________________________________*/

    for (i=i0; i<=i1; i+=2)
      for (j=j0 ; j<=j1 ; j++)
      {
	node = NodeFromIndex(Grid3dIndex20(i, j, k));
	if (dof < NodeDofs(node))
	{
	  NodeDofAssign(node, dof) += NodeDofDelta( node, dof);
	  NodeDofDelta( node, dof)  = NodeDofAssign(node, dof);
	}
      }

    for (i=i0+1 ; i<=i1 ; i+=2)
      for (j=j0 ; j<=j1 ; j+=2)
      {
	node = NodeFromIndex(Grid3dIndex20(i, j, k));
	if (dof < NodeDofs(node))
	{
	  NodeDofAssign(node, dof) += NodeDofDelta( node, dof);
	  NodeDofDelta( node, dof)  = NodeDofAssign(node, dof);
	}
      }
  }
  else
    Error(("Grid3dSurfLoad: Nur fuer 20-Knoten-Elemente !!"));

  return(ok);
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Grid3dSurfConstrain   - DOF auf Teil der Oberfl"ache sperren *
 *					(Normale in positive Z-Richtung)     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : x1, y1	  (i  ) - Koordinaten einer Ecke		     *
 *		lx, ly	  (i  ) - Kantenlaenge eines Rechtecks, auf dem Last *
 *		dof	  (i  ) - Index des Freiheitsgrades		     *
 *		fix	  (i  ) - DOF fixieren (1) oder freigeben (0)	     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 20-08-96	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		Grid3dSurfConstrain(
TValue		pos_x,
TValue		pos_y,
TValue		len_x,
TValue		len_y,
TIndex		dof,
TIndex		fix)
{
  TValue	delta_x;
  TValue	delta_y;
  TIndex	i,j,k;
  TIndex	i0,j0,i1,j1,tmp;
  PNode		node;
  TBool		ok = TRUE;

  delta_x = LenX / (TValue) NumX;
  delta_y = LenY / (TValue) NumY;


  if ((pos_x > LenX) || (pos_x < 0) || (pos_y > LenY) || (pos_y < 0))
  {
    Error(("Grid3dSurfConstrain: falsche Koordinate fuer pos_x / pos_y!"));
    return(FALSE);
  }

  if (Use20)
  {
    /*___ Index des Anfangspunktes festlegen ________________________________*/
    /*___ Element mit den naechst kleineren Koordinaten _____________________*/

    i = 0;
    while (pos_x >= i*delta_x)
      i++;
    i0 = 2*(i-1);

    j = 0;
    while (pos_y >= j*delta_y)
      j++;
    j0 = 2*(j-1);

    /*___ Index des Endpunktes festlegen ____________________________________*/
    /*___ Element mit den naechst kleineren Koordinaten _____________________*/

    i1 = 2*((pos_x+len_x)/delta_x);
    i1 = MIN(i1, 2*NumX);

    j1 = 2*((pos_y+len_y)/delta_y);
    j1 = MIN(j1, 2*NumY);

    /*___ Anfangs- und Endindex in der Reihenfolge sortieren ________________*/

    tmp = MIN(i0,i1);
    i1	= MAX(i0,i1);
    i0	= tmp;

    tmp = MIN(j0,j1);
    j1	= MAX(j0,j1);
    j0	= tmp;

    /*___ Koordinaten und Freiheitsgrad ausgeben ____________________________*/

    if (fix != 1)
      Warning(("sur_cstr: Achtung, Freiheitsgrad wird entsperrt (n=0) !!"));

    Message(("sur_cstr: (wahre Anf-Pos.) pos_x: %4.2f m, pos_y: %4.2f m",
	     (i0/2)*delta_x, (j0/2)*delta_y));
    Message(("sur_cstr: (wahre End-Pos.) pos_x: %4.2f m, pos_y: %4.2f m",
	     (i1/2)*delta_x, (j1/2)*delta_y));
    Message(("sur_cstr: Freiheitsgrad: %1d", dof+1));

    /*___ Freiheitsgrad auf entsprechender Oberflaeche sperren ______________*/

    k = 2*NumZ;

    for (i=i0; i<=i1; i+=2)
      for (j=j0 ; j<=j1 ; j++)
	ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
    for (i=i0+1 ; i<=i1 ; i+=2)
      for (j=j0 ; j<=j1 ; j+=2)
	ConstrainDof(Grid3dIndex20(i, j, k), dof, fix);
  }
  else
    Error(("Grid3dSurfConstrain: Nur fuer 20-Knoten-Elemente !!"));

  return(ok);
}

#endif /* DIM */

/*______________________________ End of File ________________________________*/
