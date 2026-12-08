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
 *	Module:		Fortran
 *	Description:	FORTRAN callable routines using PANDAS
 *
 *	File name:	$RCSfile: fortran.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/fortran.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: fortran.c,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 16:57:56  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:38  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/27  16:49:23  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.1  1997/08/26  15:55:55  ellsiepe
 * Feldgroesse fuer value/deriv bei Auswertung Formfunktionen korrigiert
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.3  1997/04/01  16:04:48  ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.2  1996/11/12 11:03:25  ellsiepe
 * Neue Funktion dmessage zur Ausgabe von Meldungen von FORTRAN aus
 *
 * Revision 1.1  1996/08/01  09:42:20  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: fortran.c,v 4.0 1999/12/22 11:37:04 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "fortran.h"				/* prototyping		     */
#include "error.h"
#include "phys.h"
#include "util.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define MAX_VALUES	100

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : doutput		- Texte ausgeben		     FORTRAN *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : str	  (i  ) - String mit Zeichenfolge		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 21-02-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		DOUTPUT(
char		*str)
{
  char		*s;

  s = strstr(str, "-0-");			/* Suche Ende-Markierung     */

  Assert((s != NULL), ("Falsche Ende-Markierung in Funktion doutput"));

  *s++ = '\n'; *s = '\0';			/* Setze Ende-Markierung     */

  while ((s = strchr(str, '/')) != NULL)	/* Ersetze '/' durch Newline */
    *s = '\n';

  ErrorOutput(str);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : dmessage	- Texte ausgeben		     FORTRAN *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : str	  (i  ) - String mit Zeichenfolge		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 12-11-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		DMESSAGE(
char		*str)
{
  char		*s;

  s = strstr(str, "-0-");			/* Suche Ende-Markierung     */

  Assert((s != NULL), ("Falsche Ende-Markierung in Funktion dmessage"));

  *s++ = '\n'; *s = '\0';			/* Setze Ende-Markierung     */

  while ((s = strchr(str, '/')) != NULL)	/* Ersetze '/' durch Newline */
    *s = '\n';

  ErrorMessage(str);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : eidx		- Nummer eines Elementes	     FORTRAN *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *									     *
 * Return     : int		- Anzahl				     *
 *									     *
 * Revisions  : 14-03-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

int		EIDX(
PElem		elem)
{
  return ElemNumber(elem);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ecnt		- Anzahl der Elemente		     FORTRAN *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : int		- Anzahl				     *
 *									     *
 * Revisions  : 14-03-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

int		ECNT()
{
  return MeshElems(mesh_);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ncnt		- Anzahl Knoten von einem DOF	     FORTRAN *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		d	  (i  ) - Nummer DOF				     *
 *									     *
 * Return     : int		- Anzahl				     *
 *									     *
 * Revisions  : 19-10-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

int		NCNT(
PElem		elem,
int		*d)
{
  return BasisNodes(ShapeBasis(elem->shape, ShapeDofTrial(elem->shape, *d-1)));
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : dcnt		- Anzahl DOFs von einem Knoten	     FORTRAN *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		n	  (i  ) - Nummer Knoten				     *
 *									     *
 * Return     : int		- Anzahl				     *
 *									     *
 * Revisions  : 19-10-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

int		DCNT(
PElem		elem,
int		*n)
{
  return NodeDofs(ElemNode(elem, *n - 1));
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : gcnt		- Anzahl Gauss-Punkte bestimmen      FORTRAN *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		ordidx	  (i  ) - Nummer Quadratur-Ordnung (1..2)	     *
 *									     *
 * Return     : int		- Anzahl				     *
 *									     *
 * Revisions  : 19-10-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

int		GCNT(
PElem		elem,
int		*ordidx)
{
  return ElemGaussCount(elem, *ordidx - 1);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : gpnt		- Position/Gewicht Gauss-Punkt	     FORTRAN *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		ordidx	  (i  ) - Nummer Quadratur-Ordnung (1..2)	     *
 *		num	  (i  ) - Nummer Quadratur-Knoten		     *
 *		u	  (  o) - Position u lokal			     *
 *		v	  (  o) - Position v lokal			     *
 *		wgt	  (  o) - Gewicht				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 19-10-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		GPNT(
PElem		elem,
int		*ordidx,
int		*num,
double		*u,
double		*v,
double		*wgt)
{
  TCoord	pos;

  ElemGaussPoint(elem, *ordidx - 1, *num - 1, pos, wgt);

  *u = pos[X];
  *v = pos[Y];
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : sfct		- Formfunktionen auswerten	     FORTRAN *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		d	  (i  ) - Nummer DOF				     *
 *		u	  (i  ) - Position u lokal			     *
 *		v	  (i  ) - Position v lokal			     *
 *		x	  (  o) - Position x global			     *
 *		y	  (  o) - Position y global			     *
 *		det	  (  o) - Jacobi-Determinante der Transformation     *
 *		ff	  (  o) - Werte  Formfunktionen			     *
 *		fx	  (  o) - Abl. x Formfunktionen			     *
 *		fy	  (  o) - Abl. y Formfunktionen			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-10-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		SFCT(
PElem		elem,
int		*d,
double		*u,
double		*v,
double		*x,
double		*y,
double		*det,
double		*ff,
double		*fx,
double		*fy)
{
  TCoord	local;
  TCoord	global;
  TValue	value[MAX_VALUES];
  TCoord	deriv[MAX_VALUES];
  TCount	nodes;
  TTrans	inv;
  TIndex	which = ShapeDofTrial(elem->shape, *d-1);
  TIndex	i;

  local[X] = *u;
  local[Y] = *v;

  ShapeTransEval(elem, TRUE, local, global, det, inv, value, deriv);

  if (which != 0)
  ShapeBasisEval(elem, which, local,		 inv, value, deriv);

  *x = global[X];
  *y = global[Y];

  nodes = BasisNodes(ShapeBasis(elem->shape, which));
  for (i=0 ; i<nodes ; i++)
  {
    ff[i] = value[i];
    fx[i] = deriv[i][X];
    fy[i] = deriv[i][Y];
  }

  for (i=nodes ; i<ElemNodes(elem) ; i++)
  {
    ff[i] = 0.0;
    fx[i] = 0.0;
    fy[i] = 0.0;
  }
}

/*______________________________ End of File ________________________________*/
