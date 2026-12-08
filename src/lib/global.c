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
 *	Module:		Globals
 *	Description:	Global type definitions and constants
 *
 *	File name:	$RCSfile: global.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/global.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: global.c,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:57:57  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1999/02/16 20:51:43  ellsiepe
 * Bei Normalisierung von Vektoren nur Fehlermeldung falls Laenge exakt 0
 *
 * Revision 3.0  1997/08/27 16:51:38  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/08/27  16:49:23  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.2  1997/06/23  17:03:50  ellsiepe
 * Funktionen ValueEqual/ValueEqualRelto zum Vergleich von Gleitkommazahlen
 * Konstanten fuer 0 (ZERO) und 1 (ONE) als Gleitkommazahlen
 * Wurzel der Maschinengenauigkeit als Variable smacheps_
 *
 * Revision 2.1  1997/05/10 16:02:31  ellsiepe
 * Globale Variable debug_ ist TIndex statt TBool (Debugging-Level)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.7  1997/04/01  15:06:01  ellsiepe
 * Standard-Funktionen fuer "kleine" Vektoren (Typ TCoord): CoordXXX
 * Funktion ArgMax: Index des groessten Vektor-Elements
 *
 * Revision 1.6  1996/07/30 17:00:05  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.5  1996/04/30  07:50:18  ellsiepe
 * Globales Debugging-Flag (debug_)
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
 * Revision 1.1  1995/06/14  16:33:37  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: global.c,v 4.0 1999/12/22 11:37:04 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"				/* prototyping		     */
#include "error.h"

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread    TIndex  debug_	  = 0;		/* Debugging-Flag		     */
__thread    TValue  smacheps_ = 0.0;	/* Wurzel der Maschinengenauigkeit   */

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Initialisierung						     *
\*---------------------------------------------------------------------------*/
void		GlobalInit()
{
  smacheps_ = SQRT(MACHEPS);
}

/*---------------------------------------------------------------------------*\
 *		Index des groessten von n Werten			     *
\*---------------------------------------------------------------------------*/
TIndex		ArgMax(
TCount		n,
TValue		v[])
{
  TIndex	i = 0;
  TIndex	j;

  for (j=1 ; j<n ; j++)
    if (v[i] < v[j])
      i = j;

  return i;
}

/*---------------------------------------------------------------------------*\
 *		Vergleich von Gleitkommazahlen				     *
\*---------------------------------------------------------------------------*/
TBool		ValueEqualRelto(
TValue		value1,
TValue		value2,
TValue		eps)
{
  TValue	diff, magn, abs1, abs2;

  diff = FABS(value1 - value2);		/* Betrag der Differenz		     */

  abs1 = FABS(value1);
  abs2 = FABS(value2);
  magn = MAX(abs1, abs2);		/* Groessenordnung der Werte	     */

  if (magn == ZERO)
    return TRUE;
  else
    return (diff/magn < eps);		/* Gewichtete Differenz		     */
}

#if	(DIM==2)

/*---------------------------------------------------------------------------*\
 *		Winkel im Dreieck (vgl. Bronstein, S.160)		     *
\*---------------------------------------------------------------------------*/
void		CoordAngles(
TCoord		p1,
TCoord		p2,
TCoord		p3,
TValue		phi[3])
{
  TValue	a, b, c;			/* Seitenlaengen	     */
  TValue	p, r;				/* 1/2 Umfang, Inkreisradius */

  a = CoordDistance(p2, p3);
  b = CoordDistance(p1, p3);
  c = CoordDistance(p1, p2);
  p = 0.5*(a+b+c);
  r = SQRT((p-a)*(p-b)*(p-c)/p);

  phi[0] = 2.0*ATAN(r/(p-a));
  phi[1] = 2.0*ATAN(r/(p-b));
  phi[2] = 2.0*ATAN(r/(p-c));
}

/*---------------------------------------------------------------------------*\
 *		Winkel eines Vektors von der positiven x-Achse aus	     *
\*---------------------------------------------------------------------------*/
TValue		CoordAngleX(
TCoord		v)
{
  TValue	len = CoordLength(v);
  TValue	phi = ZERO;


  /* In case of incoorporation of abaqus the will be a dummy mesh where 
   * all nodal coordinates are equal to zero. Thus, we skip this warning. 
   */
   
  if (len == 0.0)
    Error(("CoordAngleX: Winkel fuer Nullvektor undefiniert"));
  else
  {
    phi = ACOS(v[X]/len);
    if (v[Y] < ZERO)
      phi = 2*PI - phi;
  }


  return phi;
}

/*---------------------------------------------------------------------------*\
 *		Punkt 1 vor Punkt 2? (gegen den Uhrzeigersinn um p0)	     *
\*---------------------------------------------------------------------------*/
TBool		CoordBefore(
TCoord		p0,
TCoord		p1,
TCoord		p2)
{
  TCoord	v1, v2;

  CoordVector(p0, p1, v1);
  CoordVector(p0, p2, v2);

  return (CoordAngleX(v1) < CoordAngleX(v2));
}

#endif	/* DIM==2 */

/*---------------------------------------------------------------------------*\
 *		Abstand zwischen zwei Punkten				     *
\*---------------------------------------------------------------------------*/
TValue		CoordDistance(
TCoord		p1,
TCoord		p2)
{
  TCoord	v;

  CoordVector(p1, p2, v);

  return CoordLength(v);
}

/*---------------------------------------------------------------------------*\
 *		Skalarprodukt zwischen zwei Vektoren			     *
\*---------------------------------------------------------------------------*/
TValue		CoordDot(
TCoord		v1,
TCoord		v2)
{
  TIndex	i;
  TValue	r;

  r = ZERO;
  for (i=0 ; i<DIM ; i++)
    r += v1[i]*v2[i];

  return r;
}

/*---------------------------------------------------------------------------*\
 *		L"ange eines Vektors					     *
\*---------------------------------------------------------------------------*/
TValue		CoordLength(
TCoord		v)
{
  TIndex	i;
  TValue	r;

  r = ZERO;
  for (i=0 ; i<DIM ; i++)
    r += v[i]*v[i];

  return SQRT(r);
}

/*---------------------------------------------------------------------------*\
 *		Mittelpunkt zwischen zwei Punkten			     *
\*---------------------------------------------------------------------------*/
void		CoordMidpoint(
TCoord		p1,
TCoord		p2,
TCoord		pm)
{
  TIndex	i;

  for (i=0 ; i<DIM ; i++)
    pm[i] = 0.5*(p1[i] + p2[i]);
}

/*---------------------------------------------------------------------------*\
 *		Normieren eines Vektors					     *
\*---------------------------------------------------------------------------*/
void		CoordNormalize(
TCoord		v)
{
  TValue	len = CoordLength(v);
  TIndex	i;

  if (len == 0.0)
    Error(("CoordNormalize: Vektor hat Laenge 0"));
  else
    for (i=0 ; i<DIM ; i++)
      v[i] /= len;
}

/*---------------------------------------------------------------------------*\
 *		Vektor von Punkt 1 nach Punkt 2				     *
\*---------------------------------------------------------------------------*/
void		CoordVector(
TCoord		p1,
TCoord		p2,
TCoord		v)
{
  TIndex	i;

  for (i=0 ; i<DIM ; i++)
    v[i] = p2[i] - p1[i];
}

/*______________________________ End of File ________________________________*/
