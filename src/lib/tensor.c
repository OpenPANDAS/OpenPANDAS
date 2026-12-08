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
 *	Module:		Tensor
 *	Description:	Tensor calculus
 *
 *	File name:	$RCSfile: tensor.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/tensor.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: tensor.c,v $
 * Revision 4.0  1999/12/22 11:37:07  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/10/28 11:25:28  ammann
 * 2 neue Funktionen 'TensorMlt2Coss' und 'TensorMlt2Cosb' (Wolfram Volk)
 *
 * Revision 3.2  1999/02/19 16:58:31  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1997/10/06 16:16:11  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:11:52  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Speicherstatistik: Verwendung von MemENTER/MemLEAVE fuer Zuordnung
 *
 * Revision 3.0  1997/08/27 16:51:45  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.4  1997/08/27  16:49:30  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.3  1997/06/23  17:09:01  ellsiepe
 * Verwendung von ZERO statt 0.0
 * Detailliertere Abfrage der Determinante in TensorInvert
 *
 * Revision 2.2  1997/06/15 16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.1  1997/04/22 08:42:13  ellsiepe
 * Bug in TensorMlt1, 2-stufig * 1-stufig in 2d
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.17  1997/04/03  16:31:29	ellsiepe
 * Neue Funktionen TensorMlt42 und -24 (von D. Mahnkopf)
 *
 * Revision 1.16  1997/04/01  15:18:53	ellsiepe
 * 5-stufige Tensoren (W. Volk)
 *
 * Revision 1.15  1996/11/12  11:04:07	ellsiepe
 * Schneller Zugriff auf 3- und 4-stufige Tensoren (wenn nicht -DEBUG)
 *
 * Revision 1.14  1996/09/25  15:43:05	ellsiepe
 * Explizite Typecasts bei allen Mathe-Funktionen aus math.h
 *
 * Revision 1.13  1996/08/21  14:53:22	ellsiepe
 * Bug bei TensorInvert: i und j vertauscht in Macro Tv (gef. von Dirk!)
 *
 * Revision 1.12  1996/08/12  15:27:18	ellsiepe
 * Bug in TensorE3Mlt1, TensorMlt2 neu, TensorTrans/-Output auch 3-/4-stufig
 *
 * Revision 1.11  1996/08/09  21:00:39	ellsiepe
 * Operationen mit E^3: TensorE3Mlt1, TensorE3Mlt2, TensorXXXVal3 (Wolfram)
 *
 * Revision 1.10  1996/08/09  18:57:40	ellsiepe
 * Neue Funktion TensorDevInv zur Berechnung des Deviators + Invarianten
 * Bug in TensorTrans fuer 4-stufige Tensoren korrigiert (Gernot/Dirk)
 * Schneller Zugriff auf 2-stufige Tensoren, wenn ohne -DEBUG
 * Setzen aller Eintrage (3-d) der Fundamentaltensoren (Plastizitaet!)
 *
 * Revision 1.9  1996/07/30  16:05:28  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.8  1996/06/28  20:44:56  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.7  1996/06/11  13:42:43  ellsiepe
 * Neue Funktion TensorInit; Fundamentaltensoren Id_, Id4_, ... global
 *
 * Revision 1.6  1996/06/04  11:29:22  ellsiepe
 * TensorZero: Beim 0 setzen falsche Groesse
 *
 * Revision 1.5  1996/05/15  14:31:51  ellsiepe
 * Neue Funktionen TensorAddMltS1 und TensorAddMltS2
 *
 * Revision 1.4  1996/04/16  12:06:02  ellsiepe
 * Bug in TensorMlt1 behoben (Multiplikation funktionierte nur fuer dim=3)
 *
 * Revision 1.3  1996/04/04  08:41:20  ellsiepe
 * lint cleanup
 *
 * Revision 1.2  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.1  1996/03/25  19:34:43  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: tensor.c,v 4.0 1999/12/22 11:37:07 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "tensor.h"
#include "error.h"

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread PTensor		Id_	= NULL;		/* 2-st. Einheitstensor		     */
__thread PTensor		Id4_	= NULL;		/* 4-st. Einheitstensor: (I x I)^T23 */
__thread PTensor		Id4S_	= NULL;		/* 4-st. Spurbildner   : (I x I)     */
__thread PTensor		Id4T_	= NULL;		/* 4-st. Transponierer : (I x I)^T13 */
__thread PTensor		Id4Sym_ = NULL;		/* 4-st. Symm-Bildner  :.5(Id4S+Id4T)*/
__thread PTensor		Id4Skw_ = NULL;		/* 4-st. Skew-Bildner  :.5(Id4S-Id4T)*/
__thread PTensor		Id4Dev_ = NULL;		/* 4-st. Deviator      : Id4-1/3Id4S)*/

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Index berechnen: n^{s-1}*index[0]+...+n*index[s-2]+index[s-1]*
\*---------------------------------------------------------------------------*/
static	TIndex	TensorGetIndex(
PTensor		T,
TIndex		index[])
{
  TIndex	i;
  TIndex	j = T->s;

  i = 0;
  while (j--)
    i += T->n[j] * (*index++);

  return i;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Tensor-Modul initialisieren: Fundamentaltensoren setzen      *
\*---------------------------------------------------------------------------*/
void		TensorInit()
{
  if (Id_ == NULL)
  {
    Id_     = TensorNew(3, 2);		/* Tensoren erstmal 3-d anlegen ...  */
    Id4_    = TensorNew(3, 4);
    Id4S_   = TensorNew(3, 4);
    Id4T_   = TensorNew(3, 4);
    Id4Sym_ = TensorNew(3, 4);
    Id4Skw_ = TensorNew(3, 4);
    Id4Dev_ = TensorNew(3, 4);


    Id_     = TensorIdent(Id_);		/* ... und Komponenten ausrechnen.   */
    Id4_    = TensorDyadicT23(Id_, Id_, Id4_);
    Id4S_   = TensorDyadic(Id_, Id_, Id4S_);
    Id4T_   = TensorTrans(TensorDyadic(Id_, Id_, Id4T_), 1, 3, Id4T_);
    Id4Sym_ = TensorAddMltS2 (0.5, Id4_,  0.5, Id4T_, Id4Sym_);
    Id4Skw_ = TensorAddMltS2 (0.5, Id4_, -0.5, Id4T_, Id4Skw_);
    Id4Dev_ = TensorAddMltS1 (-1./3., Id4S_, Id4_, Id4Dev_);

    Id_  ->dim = DIM;			/* Dimension erst nachher setzen,    */
    Id4_ ->dim = DIM;			/* dadurch werden alle Komponenten   */
    Id4S_->dim = DIM;			/* der Fundamentaltensoren auch im   */
    Id4T_->dim = DIM;			/* 2-d Fall besetzt (Plastizitaet!)  */
  }
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Modul abschliessen: Fundamentaltensoren freigeben     *
\*---------------------------------------------------------------------------*/
void		TensorDone()
{
  TensorFree(Id_);
  TensorFree(Id4_);
  TensorFree(Id4S_);
  TensorFree(Id4T_);
  TensorFree(Id4Sym_);
  TensorFree(Id4Skw_);
  TensorFree(Id4Dev_);
}

/*---------------------------------------------------------------------------*\
 *		Tensor neu anlegen					     *
\*---------------------------------------------------------------------------*/
PTensor		TensorNew(
TCount		dim,
TCount		s)
{
  PTensor	T;

  AllocNew(T, TTensor, 1);			/* Speicher holen	     */

  T->dim  = dim;				/* Dimension speichern	     */

  T->n[0] = 1;					/* n[i] = n^i vorbelegen     */
  T->n[1] = 3;
  T->n[2] = 3 * T->n[1];
  T->n[3] = 3 * T->n[2];
  T->n[4] = 3 * T->n[3];
  T->n[5] = 3 * T->n[4];

  T->s	  = s;					/* Stufenzahl speichern      */

  AllocNew(T->data, TValue, T->n[s]);		/* Speicher f"ur Werte       */

  return T;
}

#ifdef	EBUG

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte auslesen: 2-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
TValue		TensorGetVal2(
PTensor		T,
TIndex		i,
TIndex		j)
{
  TIndex	index[2];

  Assert((T->s == 2), ("Tensor muss 2-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;

  return T->data[TensorGetIndex(T, index)];
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte setzen: 2-stufiger Tensor			     *
\*---------------------------------------------------------------------------*/
void		TensorSetVal2(
PTensor		T,
TIndex		i,
TIndex		j,
TValue		val)
{
  TIndex	index[2];

  Assert((T->s == 2), ("Tensor muss 2-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;

  T->data[TensorGetIndex(T, index)] = val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte addieren: 2-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
void		TensorAddVal2(
PTensor		T,
TIndex		i,
TIndex		j,
TValue		val)
{
  TIndex	index[2];

  Assert((T->s == 2), ("Tensor muss 2-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;

  T->data[TensorGetIndex(T, index)] += val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte multiplizieren: 2-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
void		TensorMltVal2(
PTensor		T,
TIndex		i,
TIndex		j,
TValue		val)
{
  TIndex	index[2];

  Assert((T->s == 2), ("Tensor muss 2-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;

  T->data[TensorGetIndex(T, index)] *= val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte auslesen: 3-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
TValue		TensorGetVal3(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k)
{
  TIndex	index[3];

  Assert((T->s == 3), ("Tensor muss 3-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;

  return T->data[TensorGetIndex(T, index)];
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte setzen: 3-stufiger Tensor			     *
\*---------------------------------------------------------------------------*/
void		TensorSetVal3(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TValue		val)
{
  TIndex	index[3];

  Assert((T->s == 3), ("Tensor muss 3-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;

  T->data[TensorGetIndex(T, index)] = val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte addieren: 3-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
void		TensorAddVal3(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TValue		val)
{
  TIndex	index[3];

  Assert((T->s == 3), ("Tensor muss 3-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;

  T->data[TensorGetIndex(T, index)] += val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte multiplizieren: 3-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
void		TensorMltVal3(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TValue		val)
{
  TIndex	index[3];

  Assert((T->s == 3), ("Tensor muss 3-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;

  T->data[TensorGetIndex(T, index)] *= val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte auslesen: 4-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
TValue		TensorGetVal4(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TIndex		l)
{
  TIndex	index[4];

  Assert((T->s == 4), ("Tensor muss 4-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;
  index[3] = l-1;

  return T->data[TensorGetIndex(T, index)];
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte setzen: 4-stufiger Tensor			     *
\*---------------------------------------------------------------------------*/
void		TensorSetVal4(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TIndex		l,
TValue		val)
{
  TIndex	index[4];

  Assert((T->s == 4), ("Tensor muss 4-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;
  index[3] = l-1;

  T->data[TensorGetIndex(T, index)] = val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte addieren: 4-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
void		TensorAddVal4(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TIndex		l,
TValue		val)
{
  TIndex	index[4];

  Assert((T->s == 4), ("Tensor muss 4-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;
  index[3] = l-1;

  T->data[TensorGetIndex(T, index)] += val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte multiplizieren: 4-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
void		TensorMltVal4(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TIndex		l,
TValue		val)
{
  TIndex	index[4];

  Assert((T->s == 4), ("Tensor muss 4-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;
  index[3] = l-1;

  T->data[TensorGetIndex(T, index)] *= val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte auslesen: 5-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
TValue		TensorGetVal5(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TIndex		l,
TIndex		m)
{
  TIndex	index[5];

  Assert((T->s == 5), ("Tensor muss 5-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;
  index[3] = l-1;
  index[4] = m-1;

  return T->data[TensorGetIndex(T, index)];
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte setzen: 5-stufiger Tensor			     *
\*---------------------------------------------------------------------------*/
void		TensorSetVal5(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TIndex		l,
TIndex		m,
TValue		val)
{
  TIndex	index[5];

  Assert((T->s == 5), ("Tensor muss 4-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;
  index[3] = l-1;
  index[4] = m-1;

  T->data[TensorGetIndex(T, index)] = val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte addieren: 5-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
void		TensorAddVal5(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TIndex		l,
TIndex		m,
TValue		val)
{
  TIndex	index[5];

  Assert((T->s == 5), ("Tensor muss 5-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;
  index[3] = l-1;
  index[4] = m-1;

  T->data[TensorGetIndex(T, index)] += val;
}

/*---------------------------------------------------------------------------*\
 *		Tensor-Werte multiplizieren: 5-stufiger Tensor		     *
\*---------------------------------------------------------------------------*/
void		TensorMltVal5(
PTensor		T,
TIndex		i,
TIndex		j,
TIndex		k,
TIndex		l,
TIndex		m,
TValue		val)
{
  TIndex	index[5];

  Assert((T->s == 5), ("Tensor muss 5-stufig sein"));

  index[0] = i-1;
  index[1] = j-1;
  index[2] = k-1;
  index[3] = l-1;
  index[4] = m-1;

  T->data[TensorGetIndex(T, index)] *= val;
}

#endif	/* EBUG */

/*---------------------------------------------------------------------------*\
 *		Tensor mit Skalar multiplizieren			     *
\*---------------------------------------------------------------------------*/
PTensor		TensorMltS(
PTensor		T,
TValue		s,
PTensor		R)
{
  PValue	t, r;
  TIndex	i;

  if (R == NULL)
  {
    R = TensorNew(T->dim, T->s);
    Warning(("Lege Tensor neu an ....."));
  }

  if (T->s != R->s)
  {
    Warning(("MltS: Tensor hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(T->dim, T->s);
  }

  R->dim = T->dim;				/* Dimension setzen	     */

  t = T->data;					/* Zeiger auf Daten	     */
  r = R->data;
  i = T->n[T->s];				/* Anzahl Elemente	     */

  if (t == r)					/* Nur ein Tensor?	     */
  {
    while (i--)
      *r++ *= s;				/* Dann einfach multipl. ... */
  }
  else
  {
    while (i--)
      *r++ = (*t++) * s;			/* ... sonst auch kopieren   */
  }

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensoren gleicher Stufe addieren			     *
\*---------------------------------------------------------------------------*/
PTensor		TensorAdd(
PTensor		A,
PTensor		B,
PTensor		R)
{
  PValue	a, b, r;
  TIndex	i;

  Assert((A->s == B->s), ("Add: Tensoren verschiedener Stufe"));

  if (R == NULL)
  {
    R = TensorNew(A->dim, A->s);
    Warning(("Lege Tensor neu an ....."));
  }

  if (A->s != R->s)
  {
    Warning(("Add: Tensor hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(A->dim, A->s);
  }

  R->dim = MAX(A->dim, B->dim);			/* Dimension setzen	     */

  a = A->data;					/* Zeiger auf Daten	     */
  b = B->data;
  r = R->data;
  i = A->n[A->s];				/* Anzahl Elemente	     */

  while (i--)
    *r++ = (*a++) + (*b++);

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensoren gleicher Stufe addieren, dabei einen der beiden     *
 *		Summanden skalar mutliplizieren: R = alpha A + B	     *
\*---------------------------------------------------------------------------*/
PTensor		TensorAddMltS1(
TValue		alpha,
PTensor		A,
PTensor		B,
PTensor		R)
{
  PValue	a, b, r;
  TIndex	i;

  Assert((A->s == B->s), ("Add: Tensoren verschiedener Stufe"));

  if (R == NULL)
  {
    R = TensorNew(A->dim, A->s);
    Warning(("Lege Tensor neu an ....."));
  }

  if (A->s != R->s)
  {
    Warning(("Add: Tensor hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(A->dim, A->s);
  }

  R->dim = MAX(A->dim, B->dim);			/* Dimension setzen	     */

  a = A->data;					/* Zeiger auf Daten	     */
  b = B->data;
  r = R->data;
  i = A->n[A->s];				/* Anzahl Elemente	     */

  while (i--)
    *r++ = alpha * (*a++) + (*b++);

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensoren gleicher Stufe addieren, dabei beide Summanden      *
 *		skalar mutliplizieren: R = alpha A + beta B		     *
\*---------------------------------------------------------------------------*/
PTensor		TensorAddMltS2(
TValue		alpha,
PTensor		A,
TValue		beta,
PTensor		B,
PTensor		R)
{
  PValue	a, b, r;
  TIndex	i;

  Assert((A->s == B->s), ("Add: Tensoren verschiedener Stufe"));

  if (R == NULL)
  {
    R = TensorNew(A->dim, A->s);
    Warning(("Lege Tensor neu an ....."));
  }

  if (A->s != R->s)
  {
    Warning(("Add: Tensor hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(A->dim, A->s);
  }

  R->dim = MAX(A->dim, B->dim);			/* Dimension setzen	     */

  a = A->data;					/* Zeiger auf Daten	     */
  b = B->data;
  r = R->data;
  i = A->n[A->s];				/* Anzahl Elemente	     */

  while (i--)
    *r++ = alpha * (*a++) + beta * (*b++);

  return R;
}

/*---------------------------------------------------------------------------*\
 *	Tensoren gleicher Stufe addieren, dabei alle 5 Summanden mit einem       *
 *	Skalar mutlipl.: R = alpha A + beta B + gamma C + delta D + epsilon E    *
\*---------------------------------------------------------------------------*/
PTensor		TensorAddMltS5(
TValue		alpha,
PTensor		A,
TValue		beta,
PTensor		B,
TValue		gamma,
PTensor		C,
TValue		delta,
PTensor		D,
TValue		epsilon,
PTensor		E,
PTensor		R)
{
  PValue	a, b, c, d, e, r;
  TIndex	i;

  Assert(( (A->s == B->s) && (A->s == C->s) && (A->s == D->s) && (A->s == E->s)), ("Add: Tensoren verschiedener Stufe"));

  if (R == NULL)
    R = TensorNew(A->dim, A->s);

  if (A->s != R->s)
  {
    Warning(("Add: Tensor hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(A->dim, A->s);
  }

  R->dim = MAX(A->dim, MAX(B->dim, MAX(C->dim, MAX(D->dim, E->dim))));/* Dimension setzen	     */

  a = A->data;					/* Zeiger auf Daten	     */
  b = B->data;					/* Zeiger auf Daten	     */
  c = C->data;					/* Zeiger auf Daten	     */
  d = D->data;				    /* Zeiger auf Daten	     */
  e = E->data;					/* Zeiger auf Daten	     */
  r = R->data;
  i = A->n[A->s];				/* Anzahl Elemente	     */

  while (i--)
    *r++ = alpha * (*a++) + beta * (*b++) + gamma * (*c++) + delta * (*d++) + epsilon * (*e++);

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensoren gleicher Stufe subtrahieren			     *
\*---------------------------------------------------------------------------*/
PTensor		TensorSub(
PTensor		A,
PTensor		B,
PTensor		R)
{
  PValue	a, b, r;
  TIndex	i;

  Assert((A->s == B->s), ("Sub: Tensoren verschiedener Stufe"));

  if (R == NULL)
    R = TensorNew(A->dim, A->s);

  if (A->s != R->s)
  {
    Warning(("Sub: Tensor hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(A->dim, A->s);
  }

  R->dim = MAX(A->dim, B->dim);			/* Dimension setzen	     */

  a = A->data;					/* Zeiger auf Daten	     */
  b = B->data;
  r = R->data;
  i = A->n[A->s];				/* Anzahl Elemente	     */

  while (i--)
    *r++ = (*a++) - (*b++);

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensoren einfach verjuengend multiplizieren		     *
\*---------------------------------------------------------------------------*/
PTensor		TensorMlt1(
PTensor		A,
PTensor		B,
PTensor		R)
{
  TIndex	 i, j, k;
  TIndex	sa,sb,sr;
  TIndex	dim;
  TValue	sum;

  Assert((R != A && R != B), ("Mlt1: Ziel kann nicht gleich Quelle sein"));

  dim = MAX(A->dim, B->dim);			/* Dimension setzen	     */

  sa  = A->s;					/* Stufenzahlen		     */
  sb  = B->s;
  sr  = sa + sb - 2;

  Assert((sa >= sb), ("Stufenzahl von A muss >= der von B sein"));

  if (R == NULL)
  {
    Warning(("Lege Tensor neu an ....."));
    R = TensorNew(dim, sr);
  }

  if (R->s != sr)
  {
    Warning(("Mlt1: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, sr);
  }

  R->dim = dim;

  switch (sr)
  {
    /*=======================================================================*\
     * Fall 1: 2-stufig * 1-stufig					     *
    \*=======================================================================*/
    case 1:
      for (i=1 ; i<=dim ; i++)
      {
	sum = ZERO;
	for (k=1 ; k<=dim ; k++)
	  sum += TensorGetVal2(A, i, k) * TensorGetVal1(B, k);

	TensorSetVal1(R, i, sum);
      }
    break;

    /*=======================================================================*\
     * Fall 2: 2-stufig * 2-stufig					     *
    \*=======================================================================*/
    case 2:
      for (i=1 ; i<=dim ; i++)
	for (j=1 ; j<=dim ; j++)
	{
	  sum = ZERO;
	  for (k=1 ; k<=dim ; k++)
	    sum += TensorGetVal2(A, i, k) * TensorGetVal2(B, k, j);

	  TensorSetVal2(R, i, j, sum);
      }
    break;

    default:
      Warning(("Mlt1: Multiplikation nicht implementiert"));
    break;
  }

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensoren zweifach verjuengend multiplizieren		     *
\*---------------------------------------------------------------------------*/
PTensor		TensorMlt2(
PTensor		A,
PTensor		B,
PTensor		R)
{
  TIndex	i, j, k, l, m, n;
  TIndex	sa,sb,sr;
  TIndex	dim;
  TValue	sum;

  Assert((R != A && R != B), ("Mlt2: Ziel kann nicht gleich Quelle sein"));

  dim = MAX(A->dim, B->dim);			/* Dimension setzen	     */

  sa  = A->s;					/* Stufenzahlen		     */
  sb  = B->s;
  sr  = sa + sb - 2*2;

  if (R == NULL)
  {
    R = TensorNew(dim, sr);
    Warning(("Lege Tensor neu an ....."));
  }


  if (R->s != sr)
  {
    Warning(("Mlt2: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, sr);
  }

  R->dim = dim;

  /*=========================================================================*\
   * Fall 1: 4-stufig * 2-stufig					     *
  \*=========================================================================*/
  if (sa == 4 && sb == 2)
  {
    for (i=1 ; i<=dim ; i++)
      for (j=1 ; j<=dim ; j++)
      {
	sum = ZERO;
	for (k=1 ; k<=dim ; k++)
	  for (l=1 ; l<=dim ; l++)
	    sum += TensorGetVal4(A, i, j, k, l) * TensorGetVal2(B, k, l);

	TensorSetVal2(R, i, j, sum);
      }
  }

  /*=========================================================================*\
   * Fall 2: 2-stufig * 4-stufig					     *
  \*=========================================================================*/
  else if (sa == 2 && sb == 4)
  {
    for (k=1 ; k<=dim ; k++)
      for (l=1 ; l<=dim ; l++)
      {
	sum = ZERO;
	for (i=1 ; i<=dim ; i++)
	  for (j=1 ; j<=dim ; j++)
	    sum += TensorGetVal2(A, i, j) * TensorGetVal4(B, i, j, k, l);

	TensorSetVal2(R, k, l, sum);
      }
  }

  /*=========================================================================*\
   * Fall 3: 2-stufig * 3-stufig					     *
  \*=========================================================================*/
  else if (sa == 2 && sb == 3)
  {
    for (k=1 ; k<=dim ; k++)
    {
      sum = ZERO;
      for (i=1 ; i<=dim ; i++)
	for (j=1 ; j<=dim ; j++)
	  sum += TensorGetVal2(A, i, j) * TensorGetVal3(B, i, j, k);

      TensorSetVal1(R, k, sum);
    }
  }

  /*=========================================================================*\
   * Fall 4: 3-stufig * 2-stufig					     *
  \*=========================================================================*/
  else if (sa == 3 && sb == 2)
  {
    for (k=1 ; k<=dim ; k++)
    {
      sum = ZERO;
      for (i=1 ; i<=dim ; i++)
	for (j=1 ; j<=dim ; j++)
	  sum += TensorGetVal3(A, k, i, j) * TensorGetVal2(B, i, j);

      TensorSetVal1(R, k, sum);
    }
  }

  /*=========================================================================*\
   * Fall 5: 4-stufig * 4-stufig					     *
  \*=========================================================================*/
  else if (sa == 4 && sb == 4)
  {
    for (i=1 ; i<=dim ; i++)
      for (j=1 ; j<=dim ; j++)
	for (k=1 ; k<=dim ; k++)
	  for (l=1 ; l<=dim ; l++)
	  {
	    sum = ZERO;

	    for (m=1 ; m<=dim ; m++)
	      for (n=1 ; n<=dim ; n++)
		sum += TensorGetVal4(A, i, j, m, n)
		     * TensorGetVal4(B,       m, n, k, l);

	    TensorSetVal4(R, i, j, k, l, sum);
	  }
  }
  else
    Warning(("Mlt2: Multiplikation nicht implementiert"));

  return R;
}

/*---------------------------------------------------------------------------*\
 *	Tensoren zweifach verjuengend multiplizieren (Eben,mikropolar)	     *
\*---------------------------------------------------------------------------*/
PTensor		TensorMlt2Coss(
PTensor		A,
PTensor		B,
PTensor		R)
{
  TIndex	i, j, k, l, m, n;
  TIndex	sa,sb,sr;
  TIndex	dim;
  TValue	sum;
#ifdef		FAST
  TValue	BT[4];
#endif  

  Assert((R != A && R != B), ("Mlt2: Ziel kann nicht gleich Quelle sein"));

  dim = MAX(A->dim, B->dim);			/* Dimension setzen	     */

  sa  = A->s;					/* Stufenzahlen		     */
  sb  = B->s;
  sr  = sa + sb - 2*2;

  if (R == NULL)
    R = TensorNew(dim, sr);

  if (R->s != sr)
  {
    Warning(("Mlt2: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, sr);
  }

  R->dim = dim;

  /*=========================================================================*\
   * Fall 1: 4-stufig * 2-stufig					     *
  \*=========================================================================*/
  if (sa == 4 && sb == 2)
  {
#ifdef FAST
    TensorZero(R);
    BT[0] = TensorGetVal2(B, 1, 3);
    BT[1] = TensorGetVal2(B, 2, 3);
    BT[2] = TensorGetVal2(B, 3, 1);
    BT[3] = TensorGetVal2(B, 3, 2);

    TensorSetVal2(R, 1, 1,                 TensorGetVal4(A, 1, 1, 1, 3) * BT[0] + 
    TensorGetVal4(A, 1, 1, 2, 3) * BT[1] + TensorGetVal4(A, 1, 1, 3, 1) * BT[2] +
    TensorGetVal4(A, 1, 1, 3, 2) * BT[3]);
    TensorSetVal2(R, 1, 2,                 TensorGetVal4(A, 1, 2, 1, 3) * BT[0] + 
    TensorGetVal4(A, 1, 2, 2, 3) * BT[1] + TensorGetVal4(A, 1, 2, 3, 1) * BT[2] +
    TensorGetVal4(A, 1, 2, 3, 2) * BT[3]);
    TensorSetVal2(R, 2, 1,                 TensorGetVal4(A, 2, 1, 1, 3) * BT[0] + 
    TensorGetVal4(A, 2, 1, 2, 3) * BT[1] + TensorGetVal4(A, 2, 1, 3, 1) * BT[2] +
    TensorGetVal4(A, 2, 1, 3, 2) * BT[3]);
    TensorSetVal2(R, 2, 2,                 TensorGetVal4(A, 2, 2, 1, 3) * BT[0] + 
    TensorGetVal4(A, 2, 2, 2, 3) * BT[1] + TensorGetVal4(A, 2, 1, 3, 1) * BT[2] +
    TensorGetVal4(A, 2, 2, 3, 2) * BT[3]);
    TensorSetVal2(R, 3, 3,                 TensorGetVal4(A, 3, 3, 1, 3) * BT[0] + 
    TensorGetVal4(A, 3, 3, 2, 3) * BT[1] + TensorGetVal4(A, 3, 3, 3, 1) * BT[2] +
    TensorGetVal4(A, 3, 3, 3, 2) * BT[3]);
#else
    for (i=1 ; i<=dim ; i++)
      for (j=1 ; j<=dim ; j++)
      {
	sum = ZERO;
	for (k=1 ; k<=dim ; k++)
	  for (l=1 ; l<=dim ; l++)
	    sum += TensorGetVal4(A, i, j, k, l) * TensorGetVal2(B, k, l);

	TensorSetVal2(R, i, j, sum);
      }
#endif
  }

  /*=========================================================================*\
   * Fall 2: 2-stufig * 4-stufig					     *
  \*=========================================================================*/
  else if (sa == 2 && sb == 4)
  {
#ifdef FAST
    TensorZero(R);
    BT[0] = TensorGetVal2(A, 1, 3);
    BT[1] = TensorGetVal2(A, 2, 3);
    BT[2] = TensorGetVal2(A, 3, 1);
    BT[3] = TensorGetVal2(A, 3, 2);

    TensorSetVal2(R, 1, 1,                 TensorGetVal4(B, 1, 3, 1, 1) * BT[0] +
    TensorGetVal4(B, 2, 3, 1, 1) * BT[1] + TensorGetVal4(B, 3, 1, 1, 1) * BT[2] +
    TensorGetVal4(B, 3, 2, 1, 1) * BT[3]);
    TensorSetVal2(R, 1, 2,                 TensorGetVal4(B, 1, 3, 1, 2) * BT[0] +
    TensorGetVal4(B, 2, 3, 1, 2) * BT[1] + TensorGetVal4(B, 3, 1, 1, 2) * BT[2] +
    TensorGetVal4(B, 3, 2, 1, 2) * BT[3]);
    TensorSetVal2(R, 2, 1,                 TensorGetVal4(B, 1, 3, 2, 1) * BT[0] +
    TensorGetVal4(B, 2, 3, 2, 1) * BT[1] + TensorGetVal4(B, 3, 1, 2, 1) * BT[2] +
    TensorGetVal4(B, 3, 2, 2, 1) * BT[3]);
    TensorSetVal2(R, 2, 2,                 TensorGetVal4(B, 1, 3, 2, 2) * BT[0] +
    TensorGetVal4(B, 2, 3, 2, 2) * BT[1] + TensorGetVal4(B, 3, 1, 2, 2) * BT[2] +
    TensorGetVal4(B, 3, 2, 2, 2) * BT[3]);
    TensorSetVal2(R, 3, 3,                 TensorGetVal4(B, 1, 3, 3, 3) * BT[0] +
    TensorGetVal4(B, 2, 3, 3, 3) * BT[1] + TensorGetVal4(B, 3, 1, 3, 3) * BT[2] +
    TensorGetVal4(B, 3, 2, 3, 3) * BT[3]);
#else

    for (k=1 ; k<=dim ; k++)
      for (l=1 ; l<=dim ; l++)
      {
	sum = ZERO;
	for (i=1 ; i<=dim ; i++)
	  for (j=1 ; j<=dim ; j++)
	    sum += TensorGetVal2(A, i, j) * TensorGetVal4(B, i, j, k, l);

	TensorSetVal2(R, k, l, sum);
      }
#endif
  }

  /*=========================================================================*\
   * Fall 3: 4-stufig * 4-stufig					     *
  \*=========================================================================*/
  else if (sa == 4 && sb == 4)
  {
#ifdef FAST
    TensorZero(R);
    TensorSetVal4(R, 1, 1, 1, 1, 
    TensorGetVal4(A, 1, 1, 1, 3) * TensorGetVal4(B, 1, 3, 1, 1) +
    TensorGetVal4(A, 1, 1, 2, 3) * TensorGetVal4(B, 2, 3, 1, 1) +
    TensorGetVal4(A, 1, 1, 3, 1) * TensorGetVal4(B, 3, 1, 1, 1) +
    TensorGetVal4(A, 1, 1, 3, 2) * TensorGetVal4(B, 3, 2, 1, 1));
    TensorSetVal4(R, 1, 2, 1, 1, 
    TensorGetVal4(A, 1, 2, 1, 3) * TensorGetVal4(B, 1, 3, 1, 1) +
    TensorGetVal4(A, 1, 2, 2, 3) * TensorGetVal4(B, 2, 3, 1, 1) +
    TensorGetVal4(A, 1, 2, 3, 1) * TensorGetVal4(B, 3, 1, 1, 1) +
    TensorGetVal4(A, 1, 2, 3, 2) * TensorGetVal4(B, 3, 2, 1, 1));
    TensorSetVal4(R, 2, 1, 1, 1, 
    TensorGetVal4(A, 2, 1, 1, 3) * TensorGetVal4(B, 1, 3, 1, 1) +
    TensorGetVal4(A, 2, 1, 2, 3) * TensorGetVal4(B, 2, 3, 1, 1) +
    TensorGetVal4(A, 2, 1, 3, 1) * TensorGetVal4(B, 3, 1, 1, 1) +
    TensorGetVal4(A, 2, 1, 3, 2) * TensorGetVal4(B, 3, 2, 1, 1));
    TensorSetVal4(R, 2, 2, 1, 1, 
    TensorGetVal4(A, 2, 2, 1, 3) * TensorGetVal4(B, 1, 3, 1, 1) +
    TensorGetVal4(A, 2, 2, 2, 3) * TensorGetVal4(B, 2, 3, 1, 1) +
    TensorGetVal4(A, 2, 2, 3, 1) * TensorGetVal4(B, 3, 1, 1, 1) +
    TensorGetVal4(A, 2, 2, 3, 2) * TensorGetVal4(B, 3, 2, 1, 1));
    TensorSetVal4(R, 3, 3, 1, 1, 
    TensorGetVal4(A, 3, 3, 1, 3) * TensorGetVal4(B, 1, 3, 1, 1) +
    TensorGetVal4(A, 3, 3, 2, 3) * TensorGetVal4(B, 2, 3, 1, 1) +
    TensorGetVal4(A, 3, 3, 3, 1) * TensorGetVal4(B, 3, 1, 1, 1) +
    TensorGetVal4(A, 3, 3, 3, 2) * TensorGetVal4(B, 3, 2, 1, 1));
    TensorSetVal4(R, 1, 1, 1, 2, 
    TensorGetVal4(A, 1, 1, 1, 3) * TensorGetVal4(B, 1, 3, 1, 2) +
    TensorGetVal4(A, 1, 1, 2, 3) * TensorGetVal4(B, 2, 3, 1, 2) +
    TensorGetVal4(A, 1, 1, 3, 1) * TensorGetVal4(B, 3, 1, 1, 2) +
    TensorGetVal4(A, 1, 1, 3, 2) * TensorGetVal4(B, 3, 2, 1, 2));
    TensorSetVal4(R, 1, 2, 1, 2, 
    TensorGetVal4(A, 1, 2, 1, 3) * TensorGetVal4(B, 1, 3, 1, 2) +
    TensorGetVal4(A, 1, 2, 2, 3) * TensorGetVal4(B, 2, 3, 1, 2) +
    TensorGetVal4(A, 1, 2, 3, 1) * TensorGetVal4(B, 3, 1, 1, 2) +
    TensorGetVal4(A, 1, 2, 3, 2) * TensorGetVal4(B, 3, 2, 1, 2));
    TensorSetVal4(R, 2, 1, 1, 2, 
    TensorGetVal4(A, 2, 1, 1, 3) * TensorGetVal4(B, 1, 1, 1, 2) +
    TensorGetVal4(A, 2, 1, 2, 3) * TensorGetVal4(B, 1, 2, 1, 2) +
    TensorGetVal4(A, 2, 1, 3, 1) * TensorGetVal4(B, 2, 1, 1, 2) +
    TensorGetVal4(A, 2, 1, 3, 2) * TensorGetVal4(B, 3, 3, 1, 2));
    TensorSetVal4(R, 2, 2, 1, 2, 
    TensorGetVal4(A, 2, 2, 1, 3) * TensorGetVal4(B, 1, 3, 1, 2) +
    TensorGetVal4(A, 2, 2, 2, 3) * TensorGetVal4(B, 2, 3, 1, 2) +
    TensorGetVal4(A, 2, 2, 3, 1) * TensorGetVal4(B, 3, 1, 1, 2) +
    TensorGetVal4(A, 2, 2, 3, 2) * TensorGetVal4(B, 3, 2, 1, 2));
    TensorSetVal4(R, 3, 3, 1, 2, 
    TensorGetVal4(A, 3, 3, 1, 3) * TensorGetVal4(B, 1, 3, 1, 2) +
    TensorGetVal4(A, 3, 3, 2, 3) * TensorGetVal4(B, 2, 3, 1, 2) +
    TensorGetVal4(A, 3, 3, 3, 1) * TensorGetVal4(B, 3, 1, 1, 2) +
    TensorGetVal4(A, 3, 3, 3, 2) * TensorGetVal4(B, 3, 2, 1, 2));
    TensorSetVal4(R, 1, 1, 2, 1, 
    TensorGetVal4(A, 1, 1, 1, 3) * TensorGetVal4(B, 1, 3, 2, 1) +
    TensorGetVal4(A, 1, 1, 2, 3) * TensorGetVal4(B, 2, 3, 2, 1) +
    TensorGetVal4(A, 1, 1, 3, 1) * TensorGetVal4(B, 3, 1, 2, 1) +
    TensorGetVal4(A, 1, 1, 3, 2) * TensorGetVal4(B, 3, 2, 2, 1));
    TensorSetVal4(R, 1, 2, 2, 1, 
    TensorGetVal4(A, 1, 2, 1, 3) * TensorGetVal4(B, 1, 3, 2, 1) +
    TensorGetVal4(A, 1, 2, 2, 3) * TensorGetVal4(B, 2, 3, 2, 1) +
    TensorGetVal4(A, 1, 2, 3, 1) * TensorGetVal4(B, 3, 1, 2, 1) +
    TensorGetVal4(A, 1, 2, 3, 2) * TensorGetVal4(B, 3, 2, 2, 1));
    TensorSetVal4(R, 2, 1, 2, 1, 
    TensorGetVal4(A, 2, 1, 1, 3) * TensorGetVal4(B, 1, 3, 2, 1) +
    TensorGetVal4(A, 2, 1, 2, 3) * TensorGetVal4(B, 2, 3, 2, 1) +
    TensorGetVal4(A, 2, 1, 3, 1) * TensorGetVal4(B, 3, 1, 2, 1) +
    TensorGetVal4(A, 2, 1, 3, 2) * TensorGetVal4(B, 3, 2, 2, 1));
    TensorSetVal4(R, 2, 2, 2, 1, 
    TensorGetVal4(A, 2, 2, 1, 3) * TensorGetVal4(B, 1, 3, 2, 1) +
    TensorGetVal4(A, 2, 2, 2, 3) * TensorGetVal4(B, 2, 3, 2, 1) +
    TensorGetVal4(A, 2, 2, 3, 1) * TensorGetVal4(B, 3, 1, 2, 1) +
    TensorGetVal4(A, 2, 2, 3, 2) * TensorGetVal4(B, 3, 2, 2, 1));
    TensorSetVal4(R, 3, 3, 2, 1, 
    TensorGetVal4(A, 3, 3, 1, 3) * TensorGetVal4(B, 1, 3, 2, 1) +
    TensorGetVal4(A, 3, 3, 2, 3) * TensorGetVal4(B, 2, 3, 2, 1) +
    TensorGetVal4(A, 3, 3, 3, 1) * TensorGetVal4(B, 3, 1, 2, 1) +
    TensorGetVal4(A, 3, 3, 3, 2) * TensorGetVal4(B, 3, 2, 2, 1));
    TensorSetVal4(R, 1, 1, 2, 2, 
    TensorGetVal4(A, 1, 1, 1, 3) * TensorGetVal4(B, 1, 3, 2, 2) +
    TensorGetVal4(A, 1, 1, 2, 3) * TensorGetVal4(B, 2, 3, 2, 2) +
    TensorGetVal4(A, 1, 1, 3, 1) * TensorGetVal4(B, 3, 1, 2, 2) +
    TensorGetVal4(A, 1, 1, 3, 2) * TensorGetVal4(B, 3, 2, 2, 2));
    TensorSetVal4(R, 1, 2, 2, 2, 
    TensorGetVal4(A, 1, 2, 1, 3) * TensorGetVal4(B, 1, 3, 2, 2) +
    TensorGetVal4(A, 1, 2, 2, 3) * TensorGetVal4(B, 2, 3, 2, 2) +
    TensorGetVal4(A, 1, 2, 3, 1) * TensorGetVal4(B, 3, 1, 2, 2) +
    TensorGetVal4(A, 1, 2, 3, 2) * TensorGetVal4(B, 3, 2, 2, 2));
    TensorSetVal4(R, 2, 1, 2, 2, 
    TensorGetVal4(A, 2, 1, 1, 3) * TensorGetVal4(B, 1, 3, 2, 2) +
    TensorGetVal4(A, 2, 1, 2, 3) * TensorGetVal4(B, 2, 3, 2, 2) +
    TensorGetVal4(A, 2, 1, 3, 1) * TensorGetVal4(B, 3, 1, 2, 2) +
    TensorGetVal4(A, 2, 1, 3, 2) * TensorGetVal4(B, 3, 2, 2, 2));
    TensorSetVal4(R, 2, 2, 2, 2, 
    TensorGetVal4(A, 2, 2, 1, 3) * TensorGetVal4(B, 1, 3, 2, 2) +
    TensorGetVal4(A, 2, 2, 2, 3) * TensorGetVal4(B, 2, 3, 2, 2) +
    TensorGetVal4(A, 2, 2, 3, 1) * TensorGetVal4(B, 3, 1, 2, 2) +
    TensorGetVal4(A, 2, 2, 3, 2) * TensorGetVal4(B, 3, 2, 2, 2));
    TensorSetVal4(R, 3, 3, 2, 2, 
    TensorGetVal4(A, 3, 3, 1, 3) * TensorGetVal4(B, 1, 3, 2, 2) +
    TensorGetVal4(A, 3, 3, 2, 3) * TensorGetVal4(B, 2, 3, 2, 2) +
    TensorGetVal4(A, 3, 3, 3, 1) * TensorGetVal4(B, 3, 1, 2, 2) +
    TensorGetVal4(A, 3, 3, 3, 2) * TensorGetVal4(B, 3, 2, 2, 2));
    TensorSetVal4(R, 1, 1, 3, 3, 
    TensorGetVal4(A, 1, 1, 1, 3) * TensorGetVal4(B, 1, 3, 3, 3) +
    TensorGetVal4(A, 1, 1, 2, 3) * TensorGetVal4(B, 2, 3, 3, 3) +
    TensorGetVal4(A, 1, 1, 3, 1) * TensorGetVal4(B, 3, 1, 3, 3) +
    TensorGetVal4(A, 1, 1, 3, 2) * TensorGetVal4(B, 3, 2, 3, 3));
    TensorSetVal4(R, 1, 2, 3, 3, 
    TensorGetVal4(A, 1, 2, 1, 1) * TensorGetVal4(B, 1, 3, 3, 3) +
    TensorGetVal4(A, 1, 2, 1, 2) * TensorGetVal4(B, 2, 3, 3, 3) +
    TensorGetVal4(A, 1, 2, 2, 1) * TensorGetVal4(B, 3, 1, 3, 3) +
    TensorGetVal4(A, 1, 2, 3, 3) * TensorGetVal4(B, 3, 2, 3, 3));
    TensorSetVal4(R, 2, 1, 3, 3, 
    TensorGetVal4(A, 2, 1, 1, 3) * TensorGetVal4(B, 1, 3, 3, 3) +
    TensorGetVal4(A, 2, 1, 2, 3) * TensorGetVal4(B, 2, 3, 3, 3) +
    TensorGetVal4(A, 2, 1, 3, 1) * TensorGetVal4(B, 3, 1, 3, 3) +
    TensorGetVal4(A, 2, 1, 3, 2) * TensorGetVal4(B, 3, 2, 3, 3));
    TensorSetVal4(R, 2, 2, 3, 3, 
    TensorGetVal4(A, 2, 2, 1, 3) * TensorGetVal4(B, 1, 3, 3, 3) +
    TensorGetVal4(A, 2, 2, 2, 3) * TensorGetVal4(B, 2, 3, 3, 3) +
    TensorGetVal4(A, 2, 2, 3, 1) * TensorGetVal4(B, 3, 1, 3, 3) +
    TensorGetVal4(A, 2, 2, 3, 2) * TensorGetVal4(B, 3, 2, 3, 3));
    TensorSetVal4(R, 3, 3, 3, 3, 
    TensorGetVal4(A, 3, 3, 1, 3) * TensorGetVal4(B, 1, 3, 3, 3) +
    TensorGetVal4(A, 3, 3, 2, 3) * TensorGetVal4(B, 2, 3, 3, 3) +
    TensorGetVal4(A, 3, 3, 3, 1) * TensorGetVal4(B, 3, 1, 3, 3) +
    TensorGetVal4(A, 3, 3, 3, 2) * TensorGetVal4(B, 3, 2, 3, 3));
#else        
    for (i=1 ; i<=dim ; i++)
      for (j=1 ; j<=dim ; j++)
	for (k=1 ; k<=dim ; k++)
	  for (l=1 ; l<=dim ; l++)
	  {
	    sum = ZERO;

	    for (m=1 ; m<=dim ; m++)
	      for (n=1 ; n<=dim ; n++)
		sum += TensorGetVal4(A, i, j, m, n)
		     * TensorGetVal4(B,       m, n, k, l);

	    TensorSetVal4(R, i, j, k, l, sum);
	  }
#endif
  }
  else
    Warning(("Mlt2: Multiplikation nicht implementiert"));

  return R;
}

/*---------------------------------------------------------------------------*\
 * Tensoren zweifach verjuengend multiplizieren(mikropolar-nicht-polar,eben) *
\*---------------------------------------------------------------------------*/
PTensor		TensorMlt2Cosb(
PTensor		A,
PTensor		B,
PTensor		R)
{
  TIndex	i, j, k, l, m, n;
  TIndex	sa,sb,sr;
  TIndex	dim;
  TValue	sum;
#ifdef		FAST
  TValue	BT[5];
#endif  

  Assert((R != A && R != B), ("Mlt2: Ziel kann nicht gleich Quelle sein"));

  dim = MAX(A->dim, B->dim);			/* Dimension setzen	     */

  sa  = A->s;					/* Stufenzahlen		     */
  sb  = B->s;
  sr  = sa + sb - 2*2;

  if (R == NULL)
    R = TensorNew(dim, sr);

  if (R->s != sr)
  {
    Warning(("Mlt2: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, sr);
  }

  R->dim = dim;
  /*=========================================================================*\
   * Fall 1: 4-stufig * 2-stufig                                             *
  \*=========================================================================*/
  if (sa == 4 && sb == 2)
  {
#ifdef FAST
    TensorZero(R);
    BT[0] = TensorGetVal2(B, 1, 1);
    BT[1] = TensorGetVal2(B, 1, 2);
    BT[2] = TensorGetVal2(B, 2, 1);
    BT[3] = TensorGetVal2(B, 2, 2);
    BT[4] = TensorGetVal2(B, 3, 3);

    TensorSetVal2(R, 1, 3,                 TensorGetVal4(A, 1, 3, 1, 1) * BT[0] +
    TensorGetVal4(A, 1, 3, 1, 2) * BT[1] + TensorGetVal4(A, 1, 3, 2, 1) * BT[2] +
    TensorGetVal4(A, 1, 3, 2, 2) * BT[3] + TensorGetVal4(A, 1, 3, 3, 3) * BT[4]);
    TensorSetVal2(R, 2, 3,                 TensorGetVal4(A, 2, 3, 1, 1) * BT[0] +
    TensorGetVal4(A, 2, 3, 1, 2) * BT[1] + TensorGetVal4(A, 2, 3, 2, 1) * BT[2] +
    TensorGetVal4(A, 2, 3, 2, 2) * BT[3] + TensorGetVal4(A, 2, 3, 3, 3) * BT[4]);
    TensorSetVal2(R, 3, 1,                 TensorGetVal4(A, 3, 1, 1, 1) * BT[0] +
    TensorGetVal4(A, 3, 1, 1, 2) * BT[1] + TensorGetVal4(A, 3, 1, 2, 1) * BT[2] +
    TensorGetVal4(A, 3, 1, 2, 2) * BT[3] + TensorGetVal4(A, 3, 1, 3, 3) * BT[4]);
    TensorSetVal2(R, 3, 2,                 TensorGetVal4(A, 3, 2, 1, 1) * BT[0] +
    TensorGetVal4(A, 3, 2, 1, 2) * BT[1] + TensorGetVal4(A, 3, 2, 2, 1) * BT[2] +
    TensorGetVal4(A, 3, 2, 2, 2) * BT[3] + TensorGetVal4(A, 3, 2, 3, 3) * BT[4]);
#else
    for (i=1 ; i<=dim ; i++)
      for (j=1 ; j<=dim ; j++)
      {
        sum = ZERO;
        for (k=1 ; k<=dim ; k++)
          for (l=1 ; l<=dim ; l++)
            sum += TensorGetVal4(A, i, j, k, l) * TensorGetVal2(B, k, l);

        TensorSetVal2(R, i, j, sum);
      }
#endif
  }


  /*=========================================================================*\
   * Fall 3: 4-stufig * 4-stufig					     *
  \*=========================================================================*/
  else if (sa == 4 && sb == 4)
  {
#ifdef FAST
    TensorZero(R);
    TensorSetVal4(R, 1, 3, 1, 1, 
    TensorGetVal4(A, 1, 3, 1, 1) * TensorGetVal4(B, 1, 1, 1, 1) +
    TensorGetVal4(A, 1, 3, 1, 2) * TensorGetVal4(B, 1, 2, 1, 1) +
    TensorGetVal4(A, 1, 3, 2, 1) * TensorGetVal4(B, 2, 1, 1, 1) +
    TensorGetVal4(A, 1, 3, 2, 2) * TensorGetVal4(B, 2, 2, 1, 1) +
    TensorGetVal4(A, 1, 3, 3, 3) * TensorGetVal4(B, 3, 3, 1, 1));
    TensorSetVal4(R, 2, 3, 1, 1, 
    TensorGetVal4(A, 2, 3, 1, 1) * TensorGetVal4(B, 1, 1, 1, 1) +
    TensorGetVal4(A, 2, 3, 1, 2) * TensorGetVal4(B, 1, 2, 1, 1) +
    TensorGetVal4(A, 2, 3, 2, 1) * TensorGetVal4(B, 2, 1, 1, 1) +
    TensorGetVal4(A, 2, 3, 2, 2) * TensorGetVal4(B, 2, 2, 1, 1) +
    TensorGetVal4(A, 2, 3, 3, 3) * TensorGetVal4(B, 3, 3, 1, 1));
    TensorSetVal4(R, 3, 1, 1, 1, 
    TensorGetVal4(A, 3, 1, 1, 1) * TensorGetVal4(B, 1, 1, 1, 1) +
    TensorGetVal4(A, 3, 1, 1, 2) * TensorGetVal4(B, 1, 2, 1, 1) +
    TensorGetVal4(A, 3, 1, 2, 1) * TensorGetVal4(B, 2, 1, 1, 1) +
    TensorGetVal4(A, 3, 1, 2, 2) * TensorGetVal4(B, 2, 2, 1, 1) +
    TensorGetVal4(A, 3, 1, 3, 3) * TensorGetVal4(B, 3, 3, 1, 1));
    TensorSetVal4(R, 3, 2, 1, 1, 
    TensorGetVal4(A, 3, 2, 1, 1) * TensorGetVal4(B, 1, 1, 1, 1) +
    TensorGetVal4(A, 3, 2, 1, 2) * TensorGetVal4(B, 1, 2, 1, 1) +
    TensorGetVal4(A, 3, 2, 2, 1) * TensorGetVal4(B, 2, 1, 1, 1) +
    TensorGetVal4(A, 3, 2, 2, 2) * TensorGetVal4(B, 2, 2, 1, 1) +
    TensorGetVal4(A, 3, 2, 3, 3) * TensorGetVal4(B, 3, 3, 1, 1));
    TensorSetVal4(R, 1, 3, 1, 2, 
    TensorGetVal4(A, 1, 3, 1, 1) * TensorGetVal4(B, 1, 1, 1, 2) +
    TensorGetVal4(A, 1, 3, 1, 2) * TensorGetVal4(B, 1, 2, 1, 2) +
    TensorGetVal4(A, 1, 3, 2, 1) * TensorGetVal4(B, 2, 1, 1, 2) +
    TensorGetVal4(A, 1, 3, 2, 2) * TensorGetVal4(B, 2, 2, 1, 2) +
    TensorGetVal4(A, 1, 3, 3, 3) * TensorGetVal4(B, 3, 3, 1, 2));
    TensorSetVal4(R, 2, 3, 1, 2, 
    TensorGetVal4(A, 2, 3, 1, 1) * TensorGetVal4(B, 1, 1, 1, 2) +
    TensorGetVal4(A, 2, 3, 1, 2) * TensorGetVal4(B, 1, 2, 1, 2) +
    TensorGetVal4(A, 2, 3, 2, 1) * TensorGetVal4(B, 2, 1, 1, 2) +
    TensorGetVal4(A, 2, 3, 2, 2) * TensorGetVal4(B, 2, 2, 1, 2) +
    TensorGetVal4(A, 2, 3, 3, 3) * TensorGetVal4(B, 3, 3, 1, 2));
    TensorSetVal4(R, 3, 1, 1, 2, 
    TensorGetVal4(A, 3, 1, 1, 1) * TensorGetVal4(B, 1, 1, 1, 2) +
    TensorGetVal4(A, 3, 1, 1, 2) * TensorGetVal4(B, 1, 2, 1, 2) +
    TensorGetVal4(A, 3, 1, 2, 1) * TensorGetVal4(B, 2, 1, 1, 2) +
    TensorGetVal4(A, 3, 1, 2, 2) * TensorGetVal4(B, 2, 2, 1, 2) +
    TensorGetVal4(A, 3, 1, 3, 3) * TensorGetVal4(B, 3, 3, 1, 2));
    TensorSetVal4(R, 3, 2, 1, 2, 
    TensorGetVal4(A, 3, 2, 1, 1) * TensorGetVal4(B, 1, 1, 1, 2) +
    TensorGetVal4(A, 3, 2, 1, 2) * TensorGetVal4(B, 1, 2, 1, 2) +
    TensorGetVal4(A, 3, 2, 2, 1) * TensorGetVal4(B, 2, 1, 1, 2) +
    TensorGetVal4(A, 3, 2, 2, 2) * TensorGetVal4(B, 2, 2, 1, 2) +
    TensorGetVal4(A, 3, 2, 3, 3) * TensorGetVal4(B, 3, 3, 1, 2));
    TensorSetVal4(R, 1, 3, 2, 1, 
    TensorGetVal4(A, 1, 3, 1, 1) * TensorGetVal4(B, 1, 1, 2, 1) +
    TensorGetVal4(A, 1, 3, 1, 2) * TensorGetVal4(B, 1, 2, 2, 1) +
    TensorGetVal4(A, 1, 3, 2, 1) * TensorGetVal4(B, 2, 1, 2, 1) +
    TensorGetVal4(A, 1, 3, 2, 2) * TensorGetVal4(B, 2, 2, 2, 1) +
    TensorGetVal4(A, 1, 3, 3, 3) * TensorGetVal4(B, 3, 3, 2, 1));
    TensorSetVal4(R, 2, 3, 2, 1, 
    TensorGetVal4(A, 2, 3, 1, 1) * TensorGetVal4(B, 1, 1, 2, 1) +
    TensorGetVal4(A, 2, 3, 1, 2) * TensorGetVal4(B, 1, 2, 2, 1) +
    TensorGetVal4(A, 2, 3, 2, 1) * TensorGetVal4(B, 2, 1, 2, 1) +
    TensorGetVal4(A, 2, 3, 2, 2) * TensorGetVal4(B, 2, 2, 2, 1) +
    TensorGetVal4(A, 2, 3, 3, 3) * TensorGetVal4(B, 3, 3, 2, 1));
    TensorSetVal4(R, 3, 1, 2, 1, 
    TensorGetVal4(A, 3, 1, 1, 1) * TensorGetVal4(B, 1, 1, 2, 1) +
    TensorGetVal4(A, 3, 1, 1, 2) * TensorGetVal4(B, 1, 2, 2, 1) +
    TensorGetVal4(A, 3, 1, 2, 1) * TensorGetVal4(B, 2, 1, 2, 1) +
    TensorGetVal4(A, 3, 1, 2, 2) * TensorGetVal4(B, 2, 2, 2, 1) +
    TensorGetVal4(A, 3, 1, 3, 3) * TensorGetVal4(B, 3, 3, 2, 1));
    TensorSetVal4(R, 3, 2, 2, 1, 
    TensorGetVal4(A, 3, 2, 1, 1) * TensorGetVal4(B, 1, 1, 2, 1) +
    TensorGetVal4(A, 3, 2, 1, 2) * TensorGetVal4(B, 1, 2, 2, 1) +
    TensorGetVal4(A, 3, 2, 2, 1) * TensorGetVal4(B, 2, 1, 2, 1) +
    TensorGetVal4(A, 3, 2, 2, 2) * TensorGetVal4(B, 2, 2, 2, 1) +
    TensorGetVal4(A, 3, 2, 3, 3) * TensorGetVal4(B, 3, 3, 2, 1));
    TensorSetVal4(R, 1, 3, 2, 2, 
    TensorGetVal4(A, 1, 3, 1, 1) * TensorGetVal4(B, 1, 1, 2, 2) +
    TensorGetVal4(A, 1, 3, 1, 2) * TensorGetVal4(B, 1, 2, 2, 2) +
    TensorGetVal4(A, 1, 3, 2, 1) * TensorGetVal4(B, 2, 1, 2, 2) +
    TensorGetVal4(A, 1, 3, 2, 2) * TensorGetVal4(B, 2, 2, 2, 2) +
    TensorGetVal4(A, 1, 3, 3, 3) * TensorGetVal4(B, 3, 3, 2, 2));
    TensorSetVal4(R, 2, 3, 2, 2, 
    TensorGetVal4(A, 2, 3, 1, 1) * TensorGetVal4(B, 1, 1, 2, 2) +
    TensorGetVal4(A, 2, 3, 1, 2) * TensorGetVal4(B, 1, 2, 2, 2) +
    TensorGetVal4(A, 2, 3, 2, 1) * TensorGetVal4(B, 2, 1, 2, 2) +
    TensorGetVal4(A, 2, 3, 2, 2) * TensorGetVal4(B, 2, 2, 2, 2) +
    TensorGetVal4(A, 2, 3, 3, 3) * TensorGetVal4(B, 3, 3, 2, 2));
    TensorSetVal4(R, 3, 1, 2, 2, 
    TensorGetVal4(A, 3, 1, 1, 1) * TensorGetVal4(B, 1, 1, 2, 2) +
    TensorGetVal4(A, 3, 1, 1, 2) * TensorGetVal4(B, 1, 2, 2, 2) +
    TensorGetVal4(A, 3, 1, 2, 1) * TensorGetVal4(B, 2, 1, 2, 2) +
    TensorGetVal4(A, 3, 1, 2, 2) * TensorGetVal4(B, 2, 2, 2, 2) +
    TensorGetVal4(A, 3, 1, 3, 3) * TensorGetVal4(B, 3, 3, 2, 2));
    TensorSetVal4(R, 3, 2, 2, 2, 
    TensorGetVal4(A, 3, 2, 1, 1) * TensorGetVal4(B, 1, 1, 2, 2) +
    TensorGetVal4(A, 3, 2, 1, 2) * TensorGetVal4(B, 1, 2, 2, 2) +
    TensorGetVal4(A, 3, 2, 2, 1) * TensorGetVal4(B, 2, 1, 2, 2) +
    TensorGetVal4(A, 3, 2, 2, 2) * TensorGetVal4(B, 2, 2, 2, 2) +
    TensorGetVal4(A, 3, 2, 3, 3) * TensorGetVal4(B, 3, 3, 2, 2));
    TensorSetVal4(R, 1, 3, 3, 3, 
    TensorGetVal4(A, 1, 3, 1, 1) * TensorGetVal4(B, 1, 1, 3, 3) +
    TensorGetVal4(A, 1, 3, 1, 2) * TensorGetVal4(B, 1, 2, 3, 3) +
    TensorGetVal4(A, 1, 3, 2, 1) * TensorGetVal4(B, 2, 1, 3, 3) +
    TensorGetVal4(A, 1, 3, 2, 2) * TensorGetVal4(B, 2, 2, 3, 3) +
    TensorGetVal4(A, 1, 3, 3, 3) * TensorGetVal4(B, 3, 3, 3, 3));
    TensorSetVal4(R, 2, 3, 3, 3, 
    TensorGetVal4(A, 2, 3, 1, 1) * TensorGetVal4(B, 1, 1, 3, 3) +
    TensorGetVal4(A, 2, 3, 1, 2) * TensorGetVal4(B, 1, 2, 3, 3) +
    TensorGetVal4(A, 2, 3, 2, 1) * TensorGetVal4(B, 2, 1, 3, 3) +
    TensorGetVal4(A, 2, 3, 2, 2) * TensorGetVal4(B, 2, 2, 3, 3) +
    TensorGetVal4(A, 2, 3, 3, 3) * TensorGetVal4(B, 3, 3, 3, 3));
    TensorSetVal4(R, 3, 1, 3, 3, 
    TensorGetVal4(A, 3, 1, 1, 1) * TensorGetVal4(B, 1, 1, 3, 3) +
    TensorGetVal4(A, 3, 1, 1, 2) * TensorGetVal4(B, 1, 2, 3, 3) +
    TensorGetVal4(A, 3, 1, 2, 1) * TensorGetVal4(B, 2, 1, 3, 3) +
    TensorGetVal4(A, 3, 1, 2, 2) * TensorGetVal4(B, 2, 2, 3, 3) +
    TensorGetVal4(A, 3, 1, 3, 3) * TensorGetVal4(B, 3, 3, 3, 3));
    TensorSetVal4(R, 3, 2, 3, 3, 
    TensorGetVal4(A, 3, 2, 1, 1) * TensorGetVal4(B, 1, 1, 3, 3) +
    TensorGetVal4(A, 3, 2, 1, 2) * TensorGetVal4(B, 1, 2, 3, 3) +
    TensorGetVal4(A, 3, 2, 2, 1) * TensorGetVal4(B, 2, 1, 3, 3) +
    TensorGetVal4(A, 3, 2, 2, 2) * TensorGetVal4(B, 2, 2, 3, 3) +
    TensorGetVal4(A, 3, 2, 3, 3) * TensorGetVal4(B, 3, 3, 3, 3));
#else        
    for (i=1 ; i<=dim ; i++)
      for (j=1 ; j<=dim ; j++)
	for (k=1 ; k<=dim ; k++)
	  for (l=1 ; l<=dim ; l++)
	  {
	    sum = ZERO;

	    for (m=1 ; m<=dim ; m++)
	      for (n=1 ; n<=dim ; n++)
		sum += TensorGetVal4(A, i, j, m, n)
		     * TensorGetVal4(B,       m, n, k, l);

	    TensorSetVal4(R, i, j, k, l, sum);
	  }
#endif
  }
  else
    Warning(("Mlt2: Multiplikation nicht implementiert"));

  return R;
}

/*---------------------------------------------------------------------------*\
 *		A (4. Stufe) mit B (2. Stufe) einfach verjuengend mult.      *
 *		wobei der a-te Index von A mit dem b-ten Index von B	     *
 *		verjuengt wird						     *
\*---------------------------------------------------------------------------*/
PTensor		TensorMlt42(
PTensor		A,						/* R=A.B     */
TIndex		a,						/* A->s=4    */
PTensor		B,						/* B->s=2    */
TIndex		b,
PTensor		R)
{
  TIndex	dim, i, j, k, l, r;
  PIndex	index[6], indexr[4];

  if (R == NULL)
    R = TensorNew(A->dim, A->s);

  if (R->s != A->s)
  {
    Warning(("Trans: Tensor hat unterschiedliche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(A->dim, A->s);
  }

  Assert((A->s==4) && (B->s==2), ("Mlt42: Falsche Stufenzahl"));
  Assert((R != A && R != B), ("Mlt42: Ziel kann nicht gleich Quelle sein"));

  dim = R->dim = A->dim;

  switch (a)
  {
    case 1:
      index[0]	   = &r;
      index[1]	   = &i;
      index[2]	   = &j;
      index[3]	   = &k;
    break;
    case 2:
      index[0]	   = &i;
      index[1]	   = &r;
      index[2]	   = &j;
      index[3]	   = &k;
    break;
    case 3:
      index[0]	   = &i;
      index[1]	   = &j;
      index[2]	   = &r;
      index[3]	   = &k;
    break;
    case 4:
      index[0]	   = &i;
      index[1]	   = &j;
      index[2]	   = &k;
      index[3]	   = &r;
    break;
    default:
      Fatal(("Mlt42: Index zu gross"));
    break;
  }

  switch (b)
  {
    case 1:
      index[4]	   = &r;
      index[5]	   = &l;
    break;
    case 2:
      index[4]	   = &l;
      index[5]	   = &r;
    break;
    default:
      Fatal(("Mlt42: Index zu gross"));
    break;
  }

  indexr[0] = index[0];				/* Indizes fuer Erg. setzen  */
  indexr[1] = index[1];
  indexr[2] = index[2];
  indexr[3] = index[3];

  if (b==1)
  {
    indexr[a-1] = index[5];
  }
  else
  {
    indexr[a-1] = index[4];
  }

  TensorZero(R);
  for (i=1 ; i<=dim ; i++)
    for (j=1 ; j<=dim ; j++)
      for (k=1 ; k<=dim ; k++)
	for (l=1 ; l<=dim ; l++)
	  for (r=1 ; r<=dim ; r++)
	    TensorAddVal4(R, *indexr[0], *indexr[1], *indexr[2], *indexr[3],
	      TensorGetVal4(A, *index[0], *index[1], *index[2], *index[3])
	     *TensorGetVal2(B, *index[4], *index[5]));
  return R;
}

/*---------------------------------------------------------------------------*\
 *		B (2. Stufe) mit A (4. Stufe) einfach verjuengend mult.      *
 *		wobei der a-te Index von A mit dem b-ten Index von B	     *
 *		verjuengt wird						     *
\*---------------------------------------------------------------------------*/
PTensor		TensorMlt24(
PTensor		B,						/* R=B.A     */
TIndex		b,						/* B->s=2    */
PTensor		A,						/* A->s=4    */
TIndex		a,
PTensor		R)
{
  TIndex	dim, i, j, k, l, r;
  PIndex	index[6], indexr[4];

  if (R == NULL)
    R = TensorNew(A->dim, A->s);

  if (R->s != A->s)
  {
    Warning(("Trans: Tensor hat unterschiedliche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(A->dim, A->s);
  }

  Assert((A->s==4) && (B->s==2), ("Mlt24: Falsche Stufenzahl"));
  Assert((R != A && R != B), ("Mlt24: Ziel kann nicht gleich Quelle sein"));

  dim = R->dim = A->dim;

  switch (b)
  {
    case 1:
      index[0]	   = &r;
      index[1]	   = &i;
    break;
    case 2:
      index[0]	   = &i;
      index[1]	   = &r;
    break;
    default:
      Fatal(("Mlt24: Index zu gross"));
    break;
  }

  switch (a)
  {
    case 1:
      index[2]	   = &r;
      index[3]	   = &j;
      index[4]	   = &k;
      index[5]	   = &l;
    break;
    case 2:
      index[2]	   = &j;
      index[3]	   = &r;
      index[4]	   = &k;
      index[5]	   = &l;
    break;
    case 3:
      index[2]	   = &j;
      index[3]	   = &k;
      index[4]	   = &r;
      index[5]	   = &l;
    break;
    case 4:
      index[2]	   = &j;
      index[3]	   = &k;
      index[4]	   = &l;
      index[5]	   = &r;
    break;
    default:
      Fatal(("Mlt24: Index zu gross"));
    break;
  }

  indexr[0] = index[2];				/* Indizes fuer Erg. setzen  */
  indexr[1] = index[3];
  indexr[2] = index[4];
  indexr[3] = index[5];

  if (b==1)
  {
    indexr[a-1] = index[1];
  }
  else
  {
    indexr[a-1] = index[0];
  }


  TensorZero(R);
  for (i=1 ; i<=dim ; i++)
    for (j=1 ; j<=dim ; j++)
      for (k=1 ; k<=dim ; k++)
	for (l=1 ; l<=dim ; l++)
	  for (r=1 ; r<=dim ; r++)
	    TensorAddVal4(R, *indexr[0], *indexr[1], *indexr[2], *indexr[3],
	      TensorGetVal2(B, *index[0], *index[1])
	     *TensorGetVal4(A, *index[2], *index[3], *index[4], *index[5]));
  return R;
}

/*---------------------------------------------------------------------------*\
 *		E3 einfach verjuengend auf Vektor oder Tensor anwenden	     *
\*---------------------------------------------------------------------------*/
PTensor		TensorE3Mlt1(
PTensor		A,
PTensor		R)
{
  TIndex	sa,sr;
  TIndex	dim;

  Assert((R != A), ("E3Mlt1: Ziel kann nicht gleich Quelle sein"));

  dim = 3;					/* Dimension setzen	     */

  sa  = A->s;					/* Stufenzahlen		     */
  sr  = sa + 3 - 2*1;

  if (R == NULL)
    R = TensorNew(dim, sr);

  if (R->s != sr)
  {
    Warning(("E3Mlt1: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, sr);
  }

  if (R->dim != dim)
  {
    Warning(("E3Mlt1: Ziel muss 3-d sein, 3-d gesetzt"));
    R->dim = dim;
  }

  switch (sa)
  {
    /*=======================================================================*\
     * Fall 1: E3 auf Vektor						     *
    \*=======================================================================*/
    case 1:
      TensorSetVal2(R, 1, 2,  TensorGetVal1(A, 3));
      TensorSetVal2(R, 1, 3, -TensorGetVal1(A, 2));
      TensorSetVal2(R, 2, 3,  TensorGetVal1(A, 1));
      TensorSetVal2(R, 2, 1, -TensorGetVal1(A, 3));
      TensorSetVal2(R, 3, 1,  TensorGetVal1(A, 2));
      TensorSetVal2(R, 3, 2, -TensorGetVal1(A, 1));
    break;

    /*=======================================================================*\
     * Fall 2: E3 auf Tensor (2-stufig)					     *
    \*=======================================================================*/
    case 2:
      TensorSetVal3(R, 1, 2, 1,  TensorGetVal2(A, 3, 1));
      TensorSetVal3(R, 1, 2, 2,  TensorGetVal2(A, 3, 2));
      TensorSetVal3(R, 1, 2, 3,  TensorGetVal2(A, 3, 3));
      TensorSetVal3(R, 1, 3, 1, -TensorGetVal2(A, 2, 1));
      TensorSetVal3(R, 1, 3, 2, -TensorGetVal2(A, 2, 2));
      TensorSetVal3(R, 1, 3, 3, -TensorGetVal2(A, 2, 3));
      TensorSetVal3(R, 2, 1, 1, -TensorGetVal2(A, 3, 1));
      TensorSetVal3(R, 2, 1, 2, -TensorGetVal2(A, 3, 2));
      TensorSetVal3(R, 2, 1, 3, -TensorGetVal2(A, 3, 3));
      TensorSetVal3(R, 2, 3, 1,  TensorGetVal2(A, 1, 1));
      TensorSetVal3(R, 2, 3, 2,  TensorGetVal2(A, 1, 2));
      TensorSetVal3(R, 2, 3, 3,  TensorGetVal2(A, 1, 3));
      TensorSetVal3(R, 3, 1, 1,  TensorGetVal2(A, 2, 1));
      TensorSetVal3(R, 3, 1, 2,  TensorGetVal2(A, 2, 2));
      TensorSetVal3(R, 3, 1, 3,  TensorGetVal2(A, 2, 3));
      TensorSetVal3(R, 3, 2, 1, -TensorGetVal2(A, 1, 1));
      TensorSetVal3(R, 3, 2, 2, -TensorGetVal2(A, 1, 2));
      TensorSetVal3(R, 3, 2, 3, -TensorGetVal2(A, 1, 3));
    break;

    default:
      Warning(("E3Mlt1: Multiplikation nicht implementiert"));
    break;
  }

  return R;
}

/*---------------------------------------------------------------------------*\
 *		E3 zweifach verjuengend auf Tensor (2- oder 3-st.) anwenden  *
\*---------------------------------------------------------------------------*/
PTensor		TensorE3Mlt2(
PTensor		A,
PTensor		R)
{
  TIndex	sa,sr;
  TIndex	dim;
  TIndex	i,j,k;

  Assert((R != A), ("E3Mlt2: Ziel kann nicht gleich Quelle sein"));

  dim = 3;					/* Dimension setzen	     */

  sa  = A->s;					/* Stufenzahlen		     */
  sr  = sa + 3 - 2*2;

  if (R == NULL)
    R = TensorNew(dim, sr);

  if (R->s != sr)
  {
    Warning(("E3Mlt2: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, sr);
  }

  if (R->dim != dim)
  {
    Warning(("E3Mlt2: Ziel muss 3-d sein, 3-d gesetzt"));
    R->dim = dim;
  }

  switch (sa)
  {
    /*=======================================================================*\
     * Fall 1: E3 auf Tensor (2-stufig)					     *
    \*=======================================================================*/
    case 2:
      TensorSetVal1(R, 1, TensorGetVal2(A, 2, 3) - TensorGetVal2(A, 3, 2));
      TensorSetVal1(R, 2, TensorGetVal2(A, 3, 1) - TensorGetVal2(A, 1, 3));
      TensorSetVal1(R, 3, TensorGetVal2(A, 1, 2) - TensorGetVal2(A, 2, 1));
    break;

    /*=======================================================================*\
     * Fall 2: E3 auf Tensor (3-stufig)					     *
    \*=======================================================================*/
    case 3:
      TensorSetVal2(R, 1, 1,  (TensorGetVal3(A, 2, 3, 1)
			     - TensorGetVal3(A, 3, 2, 1)));
      TensorSetVal2(R, 1, 2,  (TensorGetVal3(A, 2, 3, 2)
			     - TensorGetVal3(A, 3, 2, 2)));
      TensorSetVal2(R, 1, 3,  (TensorGetVal3(A, 2, 3, 3)
			     - TensorGetVal3(A, 3, 2, 3)));
      TensorSetVal2(R, 2, 1,  (TensorGetVal3(A, 3, 1, 1)
			     - TensorGetVal3(A, 1, 3, 1)));
      TensorSetVal2(R, 2, 2,  (TensorGetVal3(A, 3, 1, 2)
			     - TensorGetVal3(A, 1, 3, 2)));
      TensorSetVal2(R, 2, 3,  (TensorGetVal3(A, 3, 1, 3)
			     - TensorGetVal3(A, 1, 3, 3)));
      TensorSetVal2(R, 3, 1,  (TensorGetVal3(A, 1, 2, 1)
			     - TensorGetVal3(A, 2, 1, 1)));
      TensorSetVal2(R, 3, 2,  (TensorGetVal3(A, 1, 2, 2)
			     - TensorGetVal3(A, 2, 1, 2)));
      TensorSetVal2(R, 3, 3,  (TensorGetVal3(A, 1, 2, 3)
			     - TensorGetVal3(A, 2, 1, 3)));
    break;

    /*=======================================================================*\
     * Fall 3: E3 auf Tensor (4-stufig)					     *
    \*=======================================================================*/
    case 4:
      for (i=1; i<=3 ; i++)
	for (j=1; j<=3; j++)
	  {
	    TensorSetVal3(R, 1, i, j, TensorGetVal4(A, 2, 3, i, j)
				     -TensorGetVal4(A, 3, 2, i, j));
	    TensorSetVal3(R, 2, i, j, TensorGetVal4(A, 3, 1, i, j)
				     -TensorGetVal4(A, 1, 3, i, j));
	    TensorSetVal3(R, 3, i, j, TensorGetVal4(A, 1, 2, i, j)
				     -TensorGetVal4(A, 2, 1, i, j));
	  }
    break;

    /*=======================================================================*\
     * Fall 4: E3 auf Tensor (5-stufig)					     *
    \*=======================================================================*/
    case 5:
    for (i=1; i<=3; i++)
      for (j=1; j<=3; j++)
	for (k=1; k<=3; k++)
	  {
	    TensorSetVal4(R, 1, i, j, k, TensorGetVal5(A, 2, 3, i, j, k)
					-TensorGetVal5(A, 3, 2, i, j, k));
	    TensorSetVal4(R, 2, i, j, k, TensorGetVal5(A, 3, 1, i, j, k)
					-TensorGetVal5(A, 1, 3, i, j, k));
	    TensorSetVal4(R, 3, i, j, k, TensorGetVal5(A, 1, 2, i, j, k)
					-TensorGetVal5(A, 2, 1, i, j, k));
	  }
    break;

    default:
      Warning(("E3Mlt2: Multiplikation nicht implementiert"));
    break;
  }

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensoren skalar multiplizieren				     *
\*---------------------------------------------------------------------------*/
TValue		TensorSProd(
PTensor		A,
PTensor		B)
{
  PValue	a, b;
  TValue	r;
  TIndex	i;

  Assert((A->s >= B->s), ("Stufenzahl von A muss gleich der von B sein"));

#if (DIM==3)
  if (A->dim == 2)
    Warning(("SProd: Skalarprodukt fuer 2D berechnet"));
#endif	/* DIM */

  a = A->data;
  b = B->data;
  i = A->n[A->s];

  r = ZERO;
  while (i--)
    r += (*a++) * (*b++);

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Tensor transponieren					     *
\*---------------------------------------------------------------------------*/
PTensor		TensorTrans(
PTensor		A,
TIndex		one,
TIndex		two,
PTensor		R)
{
  TIndex	dim, i, j, k, l, m;
  PTensor	temp;
  TValue	help;
  PIndex	index[5];
  PIndex	ihelp;
  PValue	a, t;

  if (R == NULL)
  {
    R = TensorNew(A->dim, A->s);
//    Warning(("Lege Tensor neu an ....."));
  }

  if (R->s != A->s)
  {
    Warning(("Trans: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(A->dim, A->s);
  }

  dim = R->dim = A->dim;

  switch (A->s)
  {
    /*=======================================================================*\
     * Fall 1: 2-stufiger Tensor					     *
    \*=======================================================================*/
    case 2:
      for (i=1 ; i<=dim ; i++)
	for (j=1 ; j<=i ; j++)
	{
	  help = TensorGetVal2(A, i, j);
	  TensorSetVal2(R, i, j, TensorGetVal2(A, j, i));
	  TensorSetVal2(R, j, i, help);
	}
    break;

    /*=======================================================================*\
     * Fall 2: 3-stufiger Tensor					     *
    \*=======================================================================*/
    case 3:
      index[0]	   = &i;
      index[1]	   = &j;
      index[2]	   = &k;
      ihelp	   = index[one-1];
      index[one-1] = index[two-1];
      index[two-1] = ihelp;

      temp = TensorNew(dim, 3);

      t = temp->data;
      a =    A->data;
      i = A->n[A->s];
      while (i--)
	*t++ = *a++;

      for (i=1 ; i<=dim ; i++)
	for (j=1 ; j<=dim ; j++)
	  for (k=1 ; k<=dim ; k++)
	    TensorSetVal3(R, i, j, k,
	    TensorGetVal3(temp, *index[0], *index[1], *index[2]));

      TensorFree(temp);
    break;

    /*=======================================================================*\
     * Fall 3: 4-stufiger Tensor					     *
    \*=======================================================================*/
    case 4:
      index[0]	   = &i;
      index[1]	   = &j;
      index[2]	   = &k;
      index[3]	   = &l;
      ihelp	   = index[one-1];
      index[one-1] = index[two-1];
      index[two-1] = ihelp;

      temp = TensorNew(dim, 4);

      t = temp->data;
      a =    A->data;
      i = A->n[A->s];
      while (i--)
	*t++ = *a++;

      for (i=1 ; i<=dim ; i++)
	for (j=1 ; j<=dim ; j++)
	  for (k=1 ; k<=dim ; k++)
	    for (l=1 ; l<=dim ; l++)
	      TensorSetVal4(R, i, j, k, l,
	      TensorGetVal4(temp, *index[0], *index[1], *index[2], *index[3]));

      TensorFree(temp);
    break;

    /*=======================================================================*\
     * Fall 4: 5-stufiger Tensor					     *
    \*=======================================================================*/
    case 5:
      index[0]	   = &i;
      index[1]	   = &j;
      index[2]	   = &k;
      index[3]	   = &l;
      index[4]	   = &m;
      ihelp	   = index[one-1];
      index[one-1] = index[two-1];
      index[two-1] = ihelp;

      temp = TensorNew(dim, 5);

      t = temp->data;
      a =    A->data;
      i = A->n[A->s];
      while (i--)
	*t++ = *a++;

      for (i=1 ; i<=dim ; i++)
	for (j=1 ; j<=dim ; j++)
	  for (k=1 ; k<=dim ; k++)
	    for (l=1 ; l<=dim ; l++)
	      for (m=1 ; m<=dim ; m++)
	      TensorSetVal5(R, i, j, k, l, m,
	      TensorGetVal5(temp, *index[0], *index[1], *index[2],
				  *index[3], *index[4]));

      TensorFree(temp);
    break;

    default:
      Warning(("Trans: Transposition nicht moeglich"));
    break;
  }

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensor invertieren					     *
\*---------------------------------------------------------------------------*/
PTensor		TensorInvert(
PTensor		T,
PTensor		R)
{
  TValue	det, t33;

  Assert((R != T), ("Invert: Ziel kann nicht gleich Quelle sein"));

  if (R == NULL)
    R = TensorNew(T->dim, 2);

  if (R->s != 2)
  {
    Warning(("Invert: Tensor muss 2-stufig sein"));
    TensorFree(R);
    R = TensorNew(T->dim, 2);
  }

  det = TensorDet(T);
  Return((det != ZERO), ("Invert: Determinante ist 0"), NULL);

  if (FABS(det) < MACHEPS)
    Warning(("Invert: Determinante ist %10.3E (num. singulaer)", det));

  if (T->dim == 2)
  {
    TensorSetVal2(R, 1, 1,  TensorGetVal2(T, 2, 2) / det);
    TensorSetVal2(R, 1, 2, -TensorGetVal2(T, 1, 2) / det);
    TensorSetVal2(R, 2, 1, -TensorGetVal2(T, 2, 1) / det);
    TensorSetVal2(R, 2, 2,  TensorGetVal2(T, 1, 1) / det);

    t33 = TensorGetVal2(T, 3, 3);
    if (t33 != ZERO)
      TensorSetVal2(R, 3, 3, 1.0 / t33);
    else
      TensorSetVal2(R, 3, 3, ZERO);
  }
  else
  {
    PTensor2	Td = (PTensor2)T->data;

#define Tv(i,j)		(*Td)[(i)-1][(j)-1]

    TensorSetVal2(R, 1, 1,  (Tv(2,2) * Tv(3,3) - Tv(2,3) * Tv(3,2)) / det);
    TensorSetVal2(R, 1, 2, -(Tv(1,2) * Tv(3,3) - Tv(1,3) * Tv(3,2)) / det);
    TensorSetVal2(R, 1, 3,  (Tv(1,2) * Tv(2,3) - Tv(1,3) * Tv(2,2)) / det);

    TensorSetVal2(R, 2, 1, -(Tv(2,1) * Tv(3,3) - Tv(2,3) * Tv(3,1)) / det);
    TensorSetVal2(R, 2, 2,  (Tv(1,1) * Tv(3,3) - Tv(1,3) * Tv(3,1)) / det);
    TensorSetVal2(R, 2, 3, -(Tv(1,1) * Tv(2,3) - Tv(1,3) * Tv(2,1)) / det);

    TensorSetVal2(R, 3, 1,  (Tv(2,1) * Tv(3,2) - Tv(2,2) * Tv(3,1)) / det);
    TensorSetVal2(R, 3, 2, -(Tv(1,1) * Tv(3,2) - Tv(1,2) * Tv(3,1)) / det);
    TensorSetVal2(R, 3, 3,  (Tv(1,1) * Tv(2,2) - Tv(1,2) * Tv(2,1)) / det);

#undef	Tv

  }

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensor kopieren						     *
\*---------------------------------------------------------------------------*/
PTensor		TensorCopy(
PTensor		A,
PTensor		R)
{
  if (R == NULL)
  {
    R = TensorNew(A->dim, A->s);
    Warning(("Lege Tensor neu an ....."));
  }

  if (A->s != R->s)
  {
    Warning(("Copy: Tensor hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(A->dim, A->s);
  }

  R->dim = A->dim;
  MemCopy(A->data, R->data, A->n[A->s] * sizeof(TValue));

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensor auf Nulltensor setzen				     *
\*---------------------------------------------------------------------------*/
PTensor		TensorZero(
PTensor		R)
{
  Assert((R != NULL), ("Zero: Tensor undefiniert"));

  MemSet(R->data, 0, R->n[R->s] * sizeof(TValue));

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensor auf Einheitstensor setzen			     *
\*---------------------------------------------------------------------------*/
PTensor		TensorIdent(
PTensor		R)
{
  TIndex	i;

  Assert((R != NULL), ("Ident: Tensor undefiniert"));

  if (R->s != 2)
  {
    Warning(("Ident: Tensor muss 2-stufig sein"));
    TensorFree(R);
    R = TensorNew(R->dim, 2);
  }

  R = TensorZero(R);

  for (i=1 ; i<=3 ; i++)
    TensorSetVal2(R, i, i, 1.0);

  return R;
}

/*---------------------------------------------------------------------------*\
 *              Norm eines Vektors		                             *
\*---------------------------------------------------------------------------*/
TValue          TensorNorm1(
PTensor         T)
{
  TIndex        i;
  TValue        r;

  AssertFatal((T->s == 1), ("Norm1: Tensor muss 1-stufig (Vektor) sein"));

  r = ZERO;
  for (i=1 ; i<=T->dim ; i++)
    r += SQR(TensorGetVal1(T, i));
    
  r = SQRT(r);

  return r;
}

/*---------------------------------------------------------------------------*\
 *		1. Invariante eines Tensors (Spur)			     *
\*---------------------------------------------------------------------------*/
TValue		TensorInv1(
PTensor		T)
{
  TIndex	i;
  TValue	r;

  Assert((T->s == 2), ("Inv1: Tensor muss 2-stufig sein"));

  r = ZERO;
  for (i=1 ; i<=T->dim ; i++)
    r += TensorGetVal2(T, i, i);

  return r;
}

/*---------------------------------------------------------------------------*\
 *		2. Invariante eines Tensors				     *
\*---------------------------------------------------------------------------*/
TValue		TensorInv2(
PTensor		T)
{
  TValue	spur;
  TValue	prod;
  PTensor	TT;

  Assert((T->s == 2), ("Inv2: Tensor muss 2-stufig sein"));

  if (T->dim == 2)
    Warning(("Inv2: 2. Invariante fuer 2D berechnet"));

  TT   = TensorTrans2(T, NULL);

  spur = TensorInv1(T);
  prod = TensorSProd(TT, T);

  TensorFree(TT);

  return 0.5 * (spur*spur - prod);
}

/*---------------------------------------------------------------------------*\
 *		3. Invariante eines Tensors (Determinante)		     *
\*---------------------------------------------------------------------------*/
TValue		TensorInv3(
PTensor		T)
{
  TValue	r;

  Assert((T->s == 2), ("Inv3: Tensor muss 2-stufig sein"));

  if (T->dim == 2)
    r = TensorGetVal2(T, 1, 1) * TensorGetVal2(T, 2, 2)
      - TensorGetVal2(T, 2, 1) * TensorGetVal2(T, 1, 2);
  else
  {
    PTensor2	Td = (PTensor2)T->data;

#define Tv(i,j)		(*Td)[(j)-1][(i)-1]

    r = Tv(1,1) * (Tv(2,2)*Tv(3,3) - Tv(2,3)*Tv(3,2))
      - Tv(2,1) * (Tv(1,2)*Tv(3,3) - Tv(1,3)*Tv(3,2))
      + Tv(3,1) * (Tv(1,2)*Tv(2,3) - Tv(1,3)*Tv(2,2));

#undef	Tv

  }

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Deviator eines Tensors					     *
\*---------------------------------------------------------------------------*/
PTensor		TensorDev(
PTensor		T,
PTensor		R)
{
  TValue	spur;
  PTensor	id;

  Assert((T->s	 == 2), ("Dev: Tensor muss 2-stufig sein"));
  Assert((T->dim == 3), ("Dev: Tensor muss 3-dimensional sein"));

  spur = TensorInv1(T);
  id   = TensorNew(3, 2);
  id   = TensorIdent(id);

  R    = TensorSub(T, TensorSMlt(1.0/3.0*spur, id, id), R);

  TensorFree(id);

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Deviator eines Tensors sowie zugehoerige Invarianten	     *
\*---------------------------------------------------------------------------*/
PTensor		TensorDevInv(
PTensor		T,
PTensor		R,			/* Deviator			     */
TValue	       *inv1,			/* Spur = 1.Invariante		     */
TValue	       *invd2,			/* negat. 2.deviatorische Invariante */
TValue	       *invd3)			/* Det. = 3.deviatorische Invariante */
{
  TValue	tr3;			/* Faktor bei Deviator-Berechnung    */

  Assert((T->s	 == 2), ("DevInv: Tensor muss 2-stufig sein"));
  Assert((T->dim == 3), ("DevInv: Tensor muss 3-dimensional sein"));

  *inv1 = TensorGetVal2(T, 1, 1)	/* Berechnen von tr(T)		     */
	+ TensorGetVal2(T, 2, 2)
	+ TensorGetVal2(T, 3, 3);

  if (T != R)				/* Kopieren von T nach R	     */
    R = TensorCopy(T, R);

  tr3 = -1.0/3.0 * (*inv1);		/* Abziehen von 1/3 * tr(T) * I      */
  TensorAddVal2(R, 1, 1, tr3);
  TensorAddVal2(R, 2, 2, tr3);
  TensorAddVal2(R, 3, 3, tr3);

  *invd2 = TensorSProd(R,R)/2.0;	/* II_D  = 1/2 T^D : T^D	     */
  *invd3 = TensorInv3(R);		/* III_D = det(T^D)		     */

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Dyadisches Produkt					     *
\*---------------------------------------------------------------------------*/
PTensor		TensorDyadic(
PTensor		A,
PTensor		B,
PTensor		R)
{
  TIndex	dim, i, j, k, l, m;
  TIndex	s;

  dim = MAX(A->dim, B->dim);
  s   = A->s + B->s;

  if (R == NULL)
  {
    R = TensorNew(dim, s);
    Warning(("Lege Tensor neu an ....."));
  }


  if (R->s != s)
  {
    Warning(("Dyadic: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, s);
  }

  R->dim = dim;

  switch (s)
  {
    /*=======================================================================*\
     * Fall 1: 1-stufig * 1-stufig					     *
    \*=======================================================================*/
    case 2:
      for (i=1 ; i<=dim ; i++)
	for (j=1 ; j<=dim ; j++)
	  TensorSetVal2(R, i,			 j,
	  TensorGetVal1(A, i) * TensorGetVal1(B, j));
    break;

    /*=======================================================================*\
     * Fall 2: Ergebnis 4-st. Tensor (entweder 2*2, 3*1 oder 1*3)	     *
    \*=======================================================================*/
    case 4:
      if      (A->s == 2)
      {
	for (i=1 ; i<=dim ; i++)
	  for (j=1 ; j<=dim ; j++)
	    for (k=1 ; k<=dim ; k++)
	      for (l=1 ; l<=dim ; l++)
		TensorSetVal4(R, i, j,			  k, l,
		TensorGetVal2(A, i, j) * TensorGetVal2(B, k, l));
      }
      else if (A->s == 3)
      {
	for (i=1 ; i<=dim ; i++)
	  for (j=1 ; j<=dim ; j++)
	    for (k=1 ; k<=dim ; k++)
	      for (l=1 ; l<=dim ; l++)
		TensorSetVal4(R, i, j, k,		     l,
		TensorGetVal3(A, i, j, k) * TensorGetVal1(B, l));
      }
      else if (A->s == 1)
      {
	for (i=1 ; i<=dim ; i++)
	  for (j=1 ; j<=dim ; j++)
	    for (k=1 ; k<=dim ; k++)
	      for (l=1 ; l<=dim ; l++)
		TensorSetVal4(R, i,		       j, k, l,
		TensorGetVal1(A, i) * TensorGetVal3(B, j, k, l));
      }
    break;

    /*=======================================================================*\
     * Fall 3: Ergebnis 5-st. Tensor (entweder 2*3 oder 4*1)		     *
    \*=======================================================================*/
    case 5:
      if      (A->s == 2)
      {
	for (i=1 ; i<=dim ; i++)
	  for (j=1 ; j<=dim ; j++)
	    for (k=1 ; k<=dim ; k++)
	      for (l=1 ; l<=dim ; l++)
		for (m=1 ; m<=dim ; m++)
		  TensorSetVal5(R, i, j,		    k, l, m,
		  TensorGetVal2(A, i, j) * TensorGetVal3(B, k, l, m));
      }
      else if (A->s == 4)
      {
	for (i=1 ; i<=dim ; i++)
	  for (j=1 ; j<=dim ; j++)
	    for (k=1 ; k<=dim ; k++)
	      for (l=1 ; l<=dim ; l++)
		for (m=1 ; m<=dim ; m++)
		  TensorSetVal5(R, i, j, k, l,			  m,
		  TensorGetVal4(A, i, j, k, l) * TensorGetVal1(B, m));
      }
      else
	Warning(("Dyadic: Multiplikation ungueltig (Erg. 5-st.)"));
    break;

    default:
      Warning(("Dyadic: Multiplikation nicht implementiert"));
    break;
  }

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Dyadisches Produkt 2-st. * 2-st. transponiert in 2,3	     *
\*---------------------------------------------------------------------------*/
PTensor		TensorDyadicT23(
PTensor		A,
PTensor		B,
PTensor		R)
{
  TIndex	dim, i, j, k, l;
  TIndex	s;

  Assert((A->s == B->s), ("DyadicT23: unterschiedliche Stufenzahl"));
  Assert((A->s == 2), ("DyadicT23: beide Tensoren muessen 2-stufig sein"));

  dim = MAX(A->dim, B->dim);
  s   = A->s + B->s;

  if (R == NULL)
    R = TensorNew(dim, s);

  if (R->s != s)
  {
    Warning(("DyadicT23: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, s);
  }

  R->dim = dim;

  for (i=1 ; i<=dim ; i++)
    for (j=1 ; j<=dim ; j++)
      for (k=1 ; k<=dim ; k++)
	for (l=1 ; l<=dim ; l++)
	  TensorSetVal4(R, i, j,		    k, l,
	  TensorGetVal2(A, i, k) * TensorGetVal2(B, j, l));

  return R;
}

/*---------------------------------------------------------------------------*\
 *              Dyadisches Produkt 2-st. * 2-st. transponiert in 2,4         *
\*---------------------------------------------------------------------------*/
PTensor         TensorDyadicT24(
PTensor         A,
PTensor         B,
PTensor         R)
{
  TIndex        dim, i, j, k, l;
  TIndex        s;

  AssertFatal((A->s == B->s), ("DyadicT24: unterschiedliche Stufenzahl"));
  AssertFatal((A->s == 2), ("DyadicT24: beide Tensoren muessen 2-stufig sein"));

  dim = MAX(A->dim, B->dim);
  s   = A->s + B->s;

  if (R == NULL)
    R = TensorNew(dim, s);

  if (R->s != s)
  {
    Warning(("DyadicT24: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, s);
  }

  R->dim = dim;

  for (i=1 ; i<=dim ; i++)
    for (j=1 ; j<=dim ; j++)
      for (k=1 ; k<=dim ; k++)
        for (l=1 ; l<=dim ; l++)
          TensorSetVal4(R, i, j,                    k, l,
          TensorGetVal2(A, i, l) * TensorGetVal2(B, k, j));

  return R;
}

/*---------------------------------------------------------------------------*\
 *              Dyadisches Produkt 2-st. * 2-st. transponiert in 1,3         *
\*---------------------------------------------------------------------------*/
PTensor         TensorDyadicT13(
PTensor         A,
PTensor         B,
PTensor         R)
{
  TIndex        dim, i, j, k, l;
  TIndex        s;

  AssertFatal((A->s == B->s), ("DyadicT13: unterschiedliche Stufenzahl"));
  AssertFatal((A->s == 2), ("DyadicT13: beide Tensoren muessen 2-stufig sein"));

  dim = MAX(A->dim, B->dim);
  s   = A->s + B->s;

  if (R == NULL)
    R = TensorNew(dim, s);

  if (R->s != s)
  {
    Warning(("DyadicT13: Ergebnis hat falsche Stufenzahl"));
    TensorFree(R);
    R = TensorNew(dim, s);
  }

  R->dim = dim;

  for (i=1 ; i<=dim ; i++)
    for (j=1 ; j<=dim ; j++)
      for (k=1 ; k<=dim ; k++)
        for (l=1 ; l<=dim ; l++)
          TensorSetVal4(R, i, j,                    k, l,
          TensorGetVal2(A, k, j) * TensorGetVal2(B, i, l));

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Tensor ausgeben						     *
\*---------------------------------------------------------------------------*/
void		TensorOutput(
FILE	       *f,
char	       *s,
PTensor		T)
{
  TIndex	i, j, k, l;

  Assert((T != NULL), ("Print: Tensor undefiniert"));

  fprintf(f, "%s:\tdim=%d, s=%d\n", s, T->dim, T->s);

  switch(T->s)
  {
    /*=======================================================================*\
     * Fall 1: 1-stufig							     *
    \*=======================================================================*/
    case 1:
      fprintf(f, "\t");
      for (i=1 ; i<=T->dim ; i++)
	fprintf(f, "%-16.9G ", TensorGetVal1(T, i));
      fprintf(f, "\n");
    break;

    /*=======================================================================*\
     * Fall 2: 2-stufig							     *
    \*=======================================================================*/
    case 2:
      for (i=1 ; i<=T->dim ; i++)
      {
	fprintf(f, "\t");
	for (j=1 ; j<=T->dim ; j++)
	  fprintf(f, "%-16.9G ", TensorGetVal2(T, i, j));
	fprintf(f, "\n");
      }
    break;

    /*=======================================================================*\
     * Fall 3: 3-stufig							     *
    \*=======================================================================*/
    case 3:
      for (i=1 ; i<=T->dim ; i++)
      {
	for (j=1 ; j<=T->dim ; j++)
	{
	  fprintf(f, "\t");
	  for (k=1 ; k<=T->dim ; k++)
	    fprintf(f, "%-16.9G ", TensorGetVal3(T, i, j, k));
	  fprintf(f, "\n");
	}
	fprintf(f, "\n");
      }
    break;

    /*=======================================================================*\
     * Fall 4: 4-stufig							     *
    \*=======================================================================*/
    case 4:
      for (i=1 ; i<=T->dim ; i++)
	for (j=1 ; j<=T->dim ; j++)
	{
	  for (k=1 ; k<=T->dim ; k++)
	    for (l=1 ; l<=T->dim ; l++)
	    {
	      if (T->dim == 2)
		fprintf(f, "%-12.5G", TensorGetVal4(T, i, j, k, l));
	      else
		fprintf(f, "%-8.1G",  TensorGetVal4(T, i, j, k, l));
	      if (k+l < 2*T->dim)
		fprintf(f, " ");
	    }
	  fprintf(f, "\n");
	}
    break;

    default:
      Warning(("Print: Ausgabefunktion nicht implementiert"));
    break;
  }
}

/*---------------------------------------------------------------------------*\
 *		Tensor invertieren					     *
\*---------------------------------------------------------------------------*/
PTensor		TensorCofactor(
PTensor		T,
PTensor		R)
{
  TValue	t33;

//  Assert((R != T), ("Invert: Ziel kann nicht gleich Quelle sein"));

  if (R == NULL)
    R = TensorNew(T->dim, 2);

  if (R->s != 2)
  {
    Warning(("Invert: Tensor muss 2-stufig sein"));
    TensorFree(R);
    R = TensorNew(T->dim, 2);
  }

  if (T->dim == 2)
  {
    TensorSetVal2(R, 1, 1,  TensorGetVal2(T, 2, 2) );
    TensorSetVal2(R, 1, 2, -TensorGetVal2(T, 1, 2) );
    TensorSetVal2(R, 2, 1, -TensorGetVal2(T, 2, 1) );
    TensorSetVal2(R, 2, 2,  TensorGetVal2(T, 1, 1) );

    t33 = TensorGetVal2(T, 3, 3);
    if (t33 != ZERO)
      TensorSetVal2(R, 3, 3, 1.0 / t33);
    else
      TensorSetVal2(R, 3, 3, ZERO);
  }
  else
  {
    PTensor2	Td = (PTensor2)T->data;

#define Tv(i,j)		(*Td)[(i)-1][(j)-1]

    TensorSetVal2(R, 1, 1,  (Tv(2,2) * Tv(3,3) - Tv(2,3) * Tv(3,2)));
    TensorSetVal2(R, 2, 1, -(Tv(1,2) * Tv(3,3) - Tv(1,3) * Tv(3,2)));
    TensorSetVal2(R, 3, 1,  (Tv(1,2) * Tv(2,3) - Tv(1,3) * Tv(2,2)));

    TensorSetVal2(R, 1, 2, -(Tv(2,1) * Tv(3,3) - Tv(2,3) * Tv(3,1)));
    TensorSetVal2(R, 2, 2,  (Tv(1,1) * Tv(3,3) - Tv(1,3) * Tv(3,1)));
    TensorSetVal2(R, 3, 2, -(Tv(1,1) * Tv(2,3) - Tv(1,3) * Tv(2,1)));

    TensorSetVal2(R, 1, 3,  (Tv(2,1) * Tv(3,2) - Tv(2,2) * Tv(3,1)));
    TensorSetVal2(R, 2, 3, -(Tv(1,1) * Tv(3,2) - Tv(1,2) * Tv(3,1)));
    TensorSetVal2(R, 3, 3,  (Tv(1,1) * Tv(2,2) - Tv(1,2) * Tv(2,1)));

#undef	Tv

  }

  return R;
}

/*______________________________ End of File ________________________________*/
