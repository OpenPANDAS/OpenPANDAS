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
 *	Module:		MatrixBanded
 *	Description:	Matrix methods for banded matrices
 *
 *	File name:	$RCSfile: ma_bnd.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_bnd.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $
 *	Date:		$Date: 2002/04/25 08:02:09 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_bnd.c,v $
 * Revision 4.1  2002/04/25 08:02:09  ammann
 * In Struktur TMatrixDef Name fuer FMaNew von new nach newmat geaendert;
 * sonst Probleme mit C++ Compiler (UG-Schnittstelle)
 *
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/02/19 16:57:58  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/09/14 18:45:56  ellsiepe
 * Bearbeitung von GCC-Warnungen
 *
 * Revision 3.1  1998/06/04 15:10:01  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.0  1997/08/27 16:51:39  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/27  16:49:24  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.1  1997/08/13  11:00:53  ellsiepe
 * Neue Methode AddMltS2 (R = alpha A + beta B)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.7  1997/04/01  15:24:23  ellsiepe
 * Matrix-Normen (1-Norm, Unendlich-Norm): Funktion Norm
 * Schaetzung der Konditionszahl: Funktion EstconLU
 *
 * Revision 1.6  1996/11/26  09:25:04  ellsiepe
 * Methoden FactorXX und SolveXX geben Status zurueck (TBool)
 *
 * Revision 1.5  1996/11/12  18:24:54  ellsiepe
 * Neue Matrix-Methoden MltRow/MltCol (wichtig bei Diagonalskalierung!)
 *
 * Revision 1.4  1996/07/30  16:54:47  ellsiepe
 * Kommentare / TABs
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 *
 * Revision 1.3  1996/06/04  12:39:26  ellsiepe
 * Bug in MltVal: ungueltige Spalte ist erlaubt! (==> keine Multiplikation!)
 *
 * Revision 1.2  1996/04/25  07:47:56  ellsiepe
 * Wenn ungueltige Position bei GetVal, dann 0.0 zurueck geben
 *
 * Revision 1.1  1996/04/17  10:56:52  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: ma_bnd.c,v 4.1 2002/04/25 08:02:09 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "matrix.h"
#include "memory.h"
#include "error.h"

#ifdef	MA_USE_BANDED

#include <lapack.h>
#include <blas.h>

/* !!!! ACHTUNG: symmetrischer Fall muss UEBERALL noch beachtet werden !!!! */

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#ifdef	AIX

#define DGBEQU		dgbequ
#define DLAQGB		dlaqgb
#define DLANGB		dlangb
#define DPBTRF		dpbtrf
#define DPBTRS		dpbtrs
#define DGBTRF		dgbtrf
#define DGBCON		dgbcon
#define DGBTRS		dgbtrs
#define DGBMV		dgbmv
#define DSBMV		dsbmv

#else

#define DGBEQU		dgbequ_
#define DLAQGB		dlaqgb_
#define DLANGB		dlangb_
#define DPBTRF		dpbtrf_
#define DPBTRS		dpbtrs_
#define DGBTRF		dgbtrf_
#define DGBCON		dgbcon_
#define DGBTRS		dgbtrs_
#define DGBMV		dgbmv_
#define DSBMV		dsbmv_

#endif

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*
 * LAPACK-Speicherung der Bandmatrizen:
 *
 * 1.) unsymmetrisch:
 *     AB(kl+ku+1+i-j,j) = A(i,j) for max(1,j-ku)<=i<=min(m,j+kl)
 *
 * 2.) symmetrisch (Speicherung des OBEREN Dreiecks):
 *     AB(   kd+1+i-j,j) = A(i,j) for max(1,j-kd)<=i<=	    j
 *
 * Also: im symmetrischen Fall wird kl := 0 und ku := kd gesetzt,
 *	 dann kann man diesselben Index-Zugriffe benutzen.
 *
 * ACHTUNG ACHTUNG: Nicht alle LAPACK-Routinen verwenden obige Indizierung
 * fuer Bandmatrizen, sondern nur die Faktorisierung/Loesung (dgbtrf/dgbtrs).
 * Alle anderen Band-Routinen lassen die ersten KL Zeilen weg (diese werden
 * nur fuer den Loeser gebraucht) und verwenden die Indizierung:
 *     AB(   ku+1+i-j,j) = A(i,j) for max(1,j-ku)<=i<=min(m,j+kl)
 * ==> An diese Routinen muss man als Start-Adresse fuer das Feld AB
 *     der Wert AB(kl) uebergeben (hier: A.bnd->base + A.bnd->kl)!
 */

/*_____________ Matrix-Zugriffe (1..n), Bandspeicherung _____________________*/

#define ROWVALID(A,i,j) \
	(MAX(1,(j)-(A).bnd->ku)<=(i) && (i)<=MIN((A).bnd->m,(j)+(A).bnd->kl))

#define ROWINDEX(A,i,j) \
	((A).bnd->kl + (A).bnd->ku + (i) - (j) + 1)

#define GETPTR(A,i,j) \
	(&(A).bnd->me[(j)-1][ROWINDEX(A,i,j)-1])

#define GETVAL(A,i,j) \
	( (A).bnd->me[(j)-1][ROWINDEX(A,i,j)-1])

#define SETVAL(A,i,j,val) \
	( (A).bnd->me[(j)-1][ROWINDEX(A,i,j)-1]  = (val))

#define ADDVAL(A,i,j,val) \
	( (A).bnd->me[(j)-1][ROWINDEX(A,i,j)-1] += (val))

#define SUBVAL(A,i,j,val) \
	( (A).bnd->me[(j)-1][ROWINDEX(A,i,j)-1] -= (val))

#define MLTVAL(A,i,j,val) \
	( (A).bnd->me[(j)-1][ROWINDEX(A,i,j)-1] *= (val))

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

STATIC( TBool,		Valid,	(TMatrixData));
STATIC( TMatrixData,	New,	(	      TCount,TCount));
STATIC( void,		Learn,	(TMatrixData, TIndex,TIndex));
STATIC( TMatrixData,	Alloc,	(TMatrixData));
STATIC( TMatrixData,	Resize, (TMatrixData, TCount,TCount, TCount,TCount));
STATIC( void,		DoFree, (TMatrixData));
STATIC( TCount,		Rows,	(TMatrixData));
STATIC( TCount,		Cols,	(TMatrixData));
STATIC( void,		Zero,	(TMatrixData));
STATIC( void,		Ident,	(TMatrixData));
STATIC( void,		Compact,(TMatrixData));
STATIC( PValue,		GetPtr, (TMatrixData, TIndex,TIndex));
STATIC( TValue,		GetVal, (TMatrixData, TIndex,TIndex));
STATIC( void,		SetVal, (TMatrixData, TIndex,TIndex, TValue));
STATIC( void,		AddVal, (TMatrixData, TIndex,TIndex, TValue));
STATIC( void,		MltVal, (TMatrixData, TIndex,TIndex, TValue));
STATIC( void,		MltS,	(TMatrixData,		     TValue));
STATIC( void,		MltRow, (TMatrixData, TIndex,	     TValue));
STATIC( void,		MltCol, (TMatrixData, TIndex,	     TValue));
STATIC( void,		MltD,	(TMatrixData, PVector, TBool));
STATIC( void,		DMlt,	(PVector, TMatrixData, TBool));
STATIC( TBool,		Equil,	(TMatrixData, PVector *, PVector *,
					      TValue *, TValue *, TValue *));
STATIC( void,		Scale,	(TMatrixData, PVector, PVector,
					      TValue, TValue, TValue, char *));
STATIC( TMatrixData,	Copy,	(TMatrixData, TMatrixData));
STATIC( TMatrixData,	Add,	(TMatrixData, TMatrixData, TMatrixData));
STATIC( TMatrixData,	Sub,	(TMatrixData, TMatrixData, TMatrixData));
STATIC( TMatrixData,	Mlt,	(TMatrixData, TMatrixData, TMatrixData));
STATIC( PVector,	MltV,	(TMatrixData, PVector, PVector));
STATIC( PVector,	VMlt,	(PVector, TMatrixData, PVector));
STATIC( TMatrixData,	AddMltS2,(TMatrixData, TValue,
				  TMatrixData, TValue, TMatrixData));
STATIC( TValue,		Norm,	 (TMatrixData, char));
STATIC( TBool,		FactorCH,(TMatrixData));
STATIC( TBool,		SolveCH, (TMatrixData, PVector, PVector *));
STATIC( TBool,		FactorLU,(TMatrixData, PFactorData));
STATIC( TValue,		EstconLU,(TMatrixData, PFactorData, char, TValue));
STATIC( TBool,		SolveLU, (TMatrixData, PFactorData,PVector,PVector *));
STATIC( TBool,		SolveLUM,(TMatrixData, PFactorData, PMatrix));

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Methoden fuer Matrix-Typ MT_Banded			     *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
static
TBool		Valid(
TMatrixData	A)
{
  return (A.bnd && A.bnd->m && A.bnd->n && A.bnd->me);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	New(
TCount		m,
TCount		n)
{
  TMatrixData	A;

  AllocNew(A.bnd, TMatrixBanded, 1);
  A.bnd->m	  = m;
  A.bnd->n	  = n;
  A.bnd->kl	  = 0;
  A.bnd->ku	  = 0;
  A.bnd->sym	  = TRUE;
  A.bnd->ld	  = 1;
  A.bnd->max_size = 0;
  A.bnd->base	  = NULL;
  A.bnd->me	  = NULL;

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		Learn(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  Assert((A.bnd),
	 ("Learn: Matrix ist nicht definiert"));

  Assert((A.bnd->base == NULL),
	 ("Learn: Matrix ist schon definiert"));

  A.bnd->kl = MAX(A.bnd->kl, i-j);
  A.bnd->ku = MAX(A.bnd->ku, j-i);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Alloc(
TMatrixData	A)
{
  TIndex	n, j;

  Assert((A.bnd && A.bnd->m && A.bnd->n && (A.bnd->kl || A.bnd->ku)),
	 ("Alloc: Matrix ungueltig oder Learn nicht ausgefuehrt"));

  Assert((A.bnd->base == NULL),
	 ("Alloc: Vergroessern mit Resize"));

  /*___ Speicher fuer Matrix und Pointer-Feld allokieren ____________________*/

  A.bnd->sym	  = A.bnd->kl == 0;
  A.bnd->ld	  = 2*A.bnd->kl + A.bnd->ku + 1;
  A.bnd->max_size = A.bnd->n*A.bnd->ld;
  AllocNew(A.bnd->base, TValue, A.bnd->max_size);
  AllocNew(A.bnd->me  , PValue, A.bnd->n);

  /*___ Pointer-Feld aufbauen (spaltenorientiert wie FORTRAN!) ______________*/

  n = A.bnd->n;
  for (j=0 ; j<n ; j++)
    A.bnd->me[j] = &(A.bnd->base[j*A.bnd->ld]);

  return A;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Resize(
TMatrixData	A,
TCount		m,
TCount		n,
TCount		kl,
TCount		ku)
{
  TIndex	j;

  /*___ Matrix undefiniert? Dann neu anlegen. _______________________________*/

  if (A.bnd == NULL)
    A = New(m, n);

  /*___ Speicher nicht da? Dann neu anlegen. ________________________________*/

  if (A.bnd->base == NULL)
  {
    A.bnd->m  = m;
    A.bnd->n  = n;
    A.bnd->kl = kl;
    A.bnd->ku = ku;
    A = Alloc(A);
  }

  /*___ Nichts geaendert? Dann raus. ________________________________________*/

  if (m == A.bnd->m && n == A.bnd->n)
    return A;

  /*___ Vergroessern? _______________________________________________________*/

  else if (m > A.bnd->m || n > A.bnd->n)
  {
    A.bnd->m	    = m;
    A.bnd->n	    = n;
    A.bnd->kl	    = kl;
    A.bnd->ku	    = ku;
    A.bnd->sym	    = A.bnd->kl == 0;
    A.bnd->ld	    = 2*A.bnd->kl + A.bnd->ku + 1;
    A.bnd->max_size = A.bnd->n*A.bnd->ld;
    Allocate(A.bnd->base, TValue, A.bnd->max_size);
    Allocate(A.bnd->me	, PValue, A.bnd->n);
  }

  /*___ Pointer-Feld aufbauen (spaltenorientiert wie FORTRAN!) ______________*/

  A.bnd->m = m;
  A.bnd->n = n;

  for (j=0 ; j<n ; j++)
    A.bnd->me[j] = &(A.bnd->base[j*A.bnd->ld]);

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		DoFree(
TMatrixData	A)
{
  if (Valid(A))
  {
    Free(A.bnd->base);
    Free(A.bnd->me  );
    Free(A.bnd);
  }
}

/*---------------------------------------------------------------------------*/
static
TCount		Rows(
TMatrixData	A)
{
  return A.bnd->m;
}

/*---------------------------------------------------------------------------*/
static
TCount		Cols(
TMatrixData	A)
{
  return A.bnd->n;
}

/*---------------------------------------------------------------------------*/
static
void		Zero(
TMatrixData	A)
{
  TCount	ld = A.bnd->ld;
  TCount	n  = A.bnd->n;

  MemSet(A.bnd->base, 0, ld*n*sizeof(TValue));
}

/*---------------------------------------------------------------------------*/
static
void		Ident(
TMatrixData	A)
{
  TCount	n = MIN(A.bnd->m, A.bnd->n);
  TIndex	i;

  Zero(A);
  for (i=1 ; i<=n ; i++)
    SETVAL(A, i, i, 1.0);
}

/*---------------------------------------------------------------------------*/
static
void		Compact(
TMatrixData	A)
{
}

/*---------------------------------------------------------------------------*/
static
PValue		GetPtr(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  Assert((ROWVALID(A,i,j)), ("Ungueltige Position i=%d, j=%d", i, j));

  return GETPTR(A, i, j);
}

/*---------------------------------------------------------------------------*/
static
TValue		GetVal(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  if (!ROWVALID(A,i,j))
    return 0.0;
  else
    return GETVAL(A, i, j);
}

/*---------------------------------------------------------------------------*/
static
void		SetVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  Assert((ROWVALID(A,i,j)), ("Ungueltige Position i=%d, j=%d", i, j));

  SETVAL(A, i, j, val);
}

/*---------------------------------------------------------------------------*/
static
void		AddVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  Assert((ROWVALID(A,i,j)), ("Ungueltige Position i=%d, j=%d", i, j));

  ADDVAL(A, i, j, val);
}

/*---------------------------------------------------------------------------*/
static
void		MltVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  if (ROWVALID(A,i,j))
    MLTVAL(A, i, j, val);
}

/*---------------------------------------------------------------------------*/
static
void		MltS(
TMatrixData	A,
TValue		s)
{
  TIndex	i, j;

  for (j=1 ; j<=A.bnd->n ; j++)
    for (i=1 ; i<=A.bnd->ld ; i++)
      A.bnd->me[j-1][i-1] *= s;
}

/*---------------------------------------------------------------------------*/
static
void		MltRow(
TMatrixData	A,
TIndex		i,
TValue		s)
{
  TIndex	j, js, je;

  js = MAX(1	   , i - A.bnd->kl);
  je = MIN(A.bnd->n, i + A.bnd->ku);
  for (j=js ; j<=je ; j++)
    MLTVAL(A, i, j, s);
}

/*---------------------------------------------------------------------------*/
static
void		MltCol(
TMatrixData	A,
TIndex		j,
TValue		s)
{
  TIndex	i, is, ie;

  is = MAX(1	   , j - A.bnd->ku);
  ie = MIN(A.bnd->m, j + A.bnd->kl);
  for (i=is ; i<=ie ; i++)
    MLTVAL(A, i, j, s);
}

/*---------------------------------------------------------------------------*/
static
TBool		Equil(
TMatrixData	A,
PVector        *Sr,
PVector        *Sc,
TValue	       *rowcnd,
TValue	       *colcnd,
TValue	       *amax)
{
  int		info;

  /*
   * Achtung: Start-Adresse fuer Feld AB ist Basis-Adresse + KL!
   */

  DGBEQU(&A.bnd->m, &A.bnd->n, &A.bnd->kl, &A.bnd->ku,
	  A.bnd->base + A.bnd->kl, &A.bnd->ld,
	 (*Sr)->ve, (*Sc)->ve, rowcnd, colcnd, amax, &info);

  if (info != 0)
    Error(("Fehler in dgbequ: %d", info));

  return (info == 0);
}

/*---------------------------------------------------------------------------*/
static
void		Scale(
TMatrixData	A,
PVector		Sr,
PVector		Sc,
TValue		rowcnd,
TValue		colcnd,
TValue		amax,
char	       *equed)
{
  /*
   * Achtung: Start-Adresse fuer Feld AB ist Basis-Adresse + KL!
   */

  DLAQGB(&A.bnd->m, &A.bnd->n, &A.bnd->kl, &A.bnd->ku,
	  A.bnd->base + A.bnd->kl, &A.bnd->ld,
	 Sr->ve, Sc->ve, &rowcnd, &colcnd, &amax, equed);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Copy(
TMatrixData	A,
TMatrixData	R)
{
  TCount	ld = A.bnd->ld;
  TCount	n  = A.bnd->n;

  if (!Valid(R))
    R = Resize(R, A.bnd->m, A.bnd->n, A.bnd->kl, A.bnd->ku);

  MemCopy(A.bnd->base, R.bnd->base, ld*n*sizeof(TValue));

  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Add(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  TCount	m = A.bnd->m;
  TCount	n = A.bnd->n;
  TCount	kl;
  TCount	ku;
  TIndex	i, j;
  TValue	val;

  kl = MAX(A.bnd->kl, B.bnd->kl);
  ku = MAX(A.bnd->ku, B.bnd->ku);

  R = Resize(R, m, n, kl, ku);

  for (j=1 ; j<=n ; j++)
  {
    for (i=MAX(1,j-ku) ; i<=MIN(m,j+kl) ; i++)
    {
      if (ROWVALID(A, i, j))
	val  = GETVAL(A, i, j);
      else
	val  = 0.0;

      if (ROWVALID(B, i, j))
	val += GETVAL(B, i, j);

      SETVAL(R, i, j, val);
    }
  }

  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Sub(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  TCount	m = A.bnd->m;
  TCount	n = A.bnd->n;
  TCount	kl;
  TCount	ku;
  TIndex	i, j;
  TValue	val;

  kl = MAX(A.bnd->kl, B.bnd->kl);
  ku = MAX(A.bnd->ku, B.bnd->ku);

  R = Resize(R, m, n, kl, ku);

  for (j=1 ; j<=n ; j++)
  {
    for (i=MAX(1,j-ku) ; i<=MIN(m,j+kl) ; i++)
    {
      if (ROWVALID(A, i, j))
	val  = GETVAL(A, i, j);
      else
	val  = 0.0;

      if (ROWVALID(B, i, j))
	val -= GETVAL(B, i, j);

      SETVAL(R, i, j, val);
    }
  }

  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Mlt(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  Warning(("Mlt: nicht implementiert"));
  return R;
}

/*---------------------------------------------------------------------------*/
static
PVector		MltV(
TMatrixData	A,
PVector		x,
PVector		r)
{
  char		uplo  = 'U';
  char		trans = 'N';
  TValue	alpha, beta;
  TIndex	incx , incy;
  doublereal   *ab;

  r = VectorResize(r, A.bnd->m);

  Assert((A.bnd->n == x->n && A.bnd->m == r->n),
	 ("MatrixMltV: Multiplikation nicht moeglich!"));

  /*
   * Achtung: Start-Adresse fuer Feld AB ist Basis-Adresse + KL!
   */

  alpha = 1.0;
  beta	= 0.0;
  incx	= 1;
  incy	= 1;
  ab	= A.bnd->base + A.bnd->kl;
  if (A.bnd->sym)
    DSBMV(&uplo ,	     &A.bnd->n,		    &A.bnd->ku,
	  &alpha, ab, &A.bnd->ld, x->ve, &incx, &beta, r->ve, &incy);
  else
    DGBMV(&trans, &A.bnd->m, &A.bnd->n, &A.bnd->kl, &A.bnd->ku,
	  &alpha, ab, &A.bnd->ld, x->ve, &incx, &beta, r->ve, &incy);

  return r;
}

/*---------------------------------------------------------------------------*/
static
PVector		VMlt(
PVector		x,
TMatrixData	A,
PVector		r)
{
  char		uplo  = 'U';
  char		trans = 'T';
  TValue	alpha, beta;
  TIndex	incx , incy;
  doublereal   *ab;

  r = VectorResize(r, A.bnd->m);

  Assert((A.bnd->n == x->n && A.bnd->m == r->n),
	 ("MatrixMltV: Multiplikation nicht moeglich!"));

  /*
   * Achtung: Start-Adresse fuer Feld AB ist Basis-Adresse + KL!
   */

  alpha = 1.0;
  beta	= 0.0;
  incx	= 1;
  incy	= 1;
  ab	= A.bnd->base + A.bnd->kl;
  if (A.bnd->sym)
    DSBMV(&uplo ,	     &A.bnd->n,		    &A.bnd->ku,
	  &alpha, ab, &A.bnd->ld, x->ve, &incx, &beta, r->ve, &incy);
  else
    DGBMV(&trans, &A.bnd->m, &A.bnd->n, &A.bnd->kl, &A.bnd->ku,
	  &alpha, ab, &A.bnd->ld, x->ve, &incx, &beta, r->ve, &incy);

  return r;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	AddMltS2(
TMatrixData	A,
TValue		alpha,
TMatrixData	B,
TValue		beta,
TMatrixData	R)
{
  TCount	count;
  PValue	a, b, r;
  TIndex	i;

  Assert((A.bnd->kl == B.bnd->kl), ("AddMltS2: A und B haben versch. kl"));
  Assert((A.bnd->ku == B.bnd->ku), ("AddMltS2: A und B haben versch. ku"));
  Assert((A.bnd->kl == R.bnd->kl), ("AddMltS2: A und R haben versch. kl"));
  Assert((A.bnd->ku == R.bnd->ku), ("AddMltS2: A und R haben versch. ku"));

  count = A.bnd->max_size;
  a	= A.bnd->base;
  b	= B.bnd->base;
  r	= R.bnd->base;

  for (i=0 ; i<count ; i++)
    r[i] = alpha * a[i] + beta * b[i];

  return R;
}

/*---------------------------------------------------------------------------*/
static
TValue		Norm(
TMatrixData	A,
char		norm)
{
  doublereal   *work = NULL;
  TValue	result;

  if (norm == 'I' || norm == 'i')
  {
    AllocNew(work, doublereal, A.bnd->n);
  }

  /*
   * Achtung: Start-Adresse fuer Feld AB ist Basis-Adresse + KL!
   */

  result = DLANGB(&norm, &A.bnd->n, &A.bnd->kl, &A.bnd->ku,
		  A.bnd->base + A.bnd->kl, &A.bnd->ld, work);

  Free(work);

  return result;
}

/*---------------------------------------------------------------------------*/
static
TBool		FactorCH(
TMatrixData	A)
{
  integer	info;
  char		uplo = 'U';

  Assert((A.bnd->m == A.bnd->n), ("Matrix muss quadratisch sein"));

  Message(("Cholesky-Faktorisierung (LAPACK) ..."));

  DPBTRF(&uplo, &A.bnd->n, &A.bnd->ku,
	 A.bnd->base+A.bnd->kl, &A.bnd->ld, &info);

  if (info != 0)
    Error(("Fehler in dpbtrf: %d", info));

  return (info == 0);
}

/*---------------------------------------------------------------------------*/
static
TBool		SolveCH(
TMatrixData	A,
PVector		b,
PVector        *x)
{
  integer	info;
  char		uplo = 'U';
  integer	nrhs = 1;

  Assert((A.bnd->m == A.bnd->n), ("Matrix muss quadratisch sein"));

  Message(("Cholesky-Loesung (LAPACK) ..."));

  *x = VectorCopy(b, *x);
  DPBTRS(&uplo, &A.bnd->n, &A.bnd->ku, &nrhs,
	 A.bnd->base+A.bnd->kl, &A.bnd->ld,
	 (*x)->ve, &(*x)->n, &info);

  if (info != 0)
    Error(("Fehler in dpbtrs: %d", info));

  return (info == 0);
}

/*---------------------------------------------------------------------------*/
static
TBool		FactorLU(
TMatrixData	A,
PFactorData	d)
{
  integer	info;

  Message(("LU-Faktorisierung (LAPACK) ..."));

  d->permr = TRUE;
  d->Pr = PermutResize(d->Pr, A.bnd->m);

  if (A.bnd->sym)
    Error(("Symmetrische Matrix: FactorCH benutzen"));
  else
    DGBTRF(&A.bnd->m, &A.bnd->n, &A.bnd->kl, &A.bnd->ku,
	   A.bnd->base, &A.bnd->ld, d->Pr->pe, &info);

  if (info != 0)
    Error(("Fehler in dgbtrf: %d", info));

#ifdef	MA_BANDED_EIGEN
  else
  {
    TValue	now, min, max;
    TCount	n = A.bnd->n;
    TIndex	i;

    min = max = FABS(GetVal(A, 1, 1));
    for (i=1 ; i<=n ; i++)
    {
      now = FABS(GetVal(A, i, i));
      min = MIN(min, now);
      max = MAX(max, now);
    }
    Message(("Min/Max Eigenwerte der Gesamtmatrix:"));
    Message(("min=%15.6E, max=%15.6E", min, max));

#ifdef	EBUG
    Message(("=== Eigenwerte der Gesamtmatrix: ==="));
    for (i=1 ; i<=n ; i++)
      Message(("%4d: %15.6E", i, GetVal(A, i, i)));
#endif	/* EBUG */
  }
#endif	/* MA_BANDED_EIGEN */

  return (info == 0);
}

/*---------------------------------------------------------------------------*/
static
TValue		EstconLU(
TMatrixData	A,
PFactorData	d,
char		norm,
TValue		Anorm)
{
  doublereal	rcond;
  doublereal   *work;
  integer      *iwork;
  integer	info;

  AllocNew(work , doublereal, 3*A.bnd->n);
  AllocNew(iwork, integer   ,	A.bnd->n);
  DGBCON(&norm, &A.bnd->n, &A.bnd->kl, &A.bnd->ku,
	 A.bnd->base, &A.bnd->ld, d->Pr->pe, &Anorm,
	 &rcond, work, iwork, &info);
  Free(work);
  Free(iwork);

  if (info != 0)
    Error(("Fehler in dgbcon: %d", info));

  return rcond;
}

/*---------------------------------------------------------------------------*/
static
TBool		SolveLU(
TMatrixData	A,
PFactorData	d,
PVector		b,
PVector        *x)
{
  integer	info;
  char		trans = 'N';
  integer	nrhs  = 1;

  Assert((A.bnd->m == A.bnd->n), ("Matrix muss quadratisch sein"));

  Message(("LU-Loesung (LAPACK) ..."));

  *x = VectorCopy(b, *x);
  if (A.bnd->sym)
    Error(("Symmetrische Matrix: SolveCH benutzen"));
  else
    DGBTRS(&trans, &A.bnd->n, &A.bnd->kl, &A.bnd->ku, &nrhs,
	   A.bnd->base, &A.bnd->ld, d->Pr->pe, (*x)->ve, &(*x)->n, &info);

  if (info != 0)
    Error(("Fehler in dgbtrs: %d", info));

  return (info == 0);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
void		BandedInit()
{
  TMatrixType	type	    = MT_Banded;

  strcpy(matrixDef_[type].name, "Banded");
  matrixDef_[type].type     = type;

  matrixDef_[type].valid    = Valid;
  matrixDef_[type].newmat   = New;
  matrixDef_[type].learn    = Learn;
  matrixDef_[type].alloc    = Alloc;
  matrixDef_[type].resize   = Resize;
  matrixDef_[type].free     = DoFree;
  matrixDef_[type].rows     = Rows;
  matrixDef_[type].cols     = Cols;
  matrixDef_[type].zero     = Zero;
  matrixDef_[type].ident    = Ident;
  matrixDef_[type].compact  = Compact;

  matrixDef_[type].getPtr   = GetPtr;
  matrixDef_[type].getVal   = GetVal;
  matrixDef_[type].setVal   = SetVal;
  matrixDef_[type].addVal   = AddVal;
  matrixDef_[type].mltVal   = MltVal;

  matrixDef_[type].mltS     = MltS;
  matrixDef_[type].mltRow   = MltRow;
  matrixDef_[type].mltCol   = MltCol;

  matrixDef_[type].equil    = Equil;
  matrixDef_[type].scale    = Scale;

  matrixDef_[type].copy     = Copy;
  matrixDef_[type].add	    = Add;
  matrixDef_[type].sub	    = Sub;
  matrixDef_[type].mlt	    = Mlt;
  matrixDef_[type].mltV     = MltV;
  matrixDef_[type].vMlt     = VMlt;
  matrixDef_[type].addMltS2 = AddMltS2;

  matrixDef_[type].norm     = Norm;
  matrixDef_[type].factorCH = FactorCH;
  matrixDef_[type].solveCH  = SolveCH;
  matrixDef_[type].factorLU = FactorLU;
  matrixDef_[type].estconLU = EstconLU;
  matrixDef_[type].solveLU  = SolveLU;
}

#endif	/* MA_USE_BANDED */

/*______________________________ End of File ________________________________*/
