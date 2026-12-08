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
 *	Module:		MatrixDense
 *	Description:	Matrix methods for dense matrices
 *
 *	File name:	$RCSfile: ma_dns.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_dns.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2002/04/25 08:02:09 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_dns.c,v $
 * Revision 4.1  2002/04/25 08:02:09  ammann
 * In Struktur TMatrixDef Name fuer FMaNew von new nach newmat geaendert;
 * sonst Probleme mit C++ Compiler (UG-Schnittstelle)
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/02/19 16:58:00  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/09/14 18:45:56  ellsiepe
 * Bearbeitung von GCC-Warnungen
 *
 * Revision 3.1  1998/06/04 15:10:02  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.0  1997/08/27 16:51:39  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/08/27  16:49:25  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.2  1997/08/13  11:00:53  ellsiepe
 * Neue Methode AddMltS2 (R = alpha A + beta B)
 *
 * Revision 2.1  1997/05/10  16:34:26  ellsiepe
 * Verfeinertes Debugging mit Debug[1-9] Makros
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.11  1997/04/01  15:24:23	ellsiepe
 * Matrix-Normen (1-Norm, Unendlich-Norm): Funktion Norm
 * Schaetzung der Konditionszahl: Funktion EstconLU
 *
 * Revision 1.10  1997/03/12  22:37:29	ellsiepe
 * Alle Meldungen nur im als Debug-Meldungen (Aufruf von Element-Ebene!)
 *
 * Revision 1.9  1997/01/31  13:11:49  ellsiepe
 * Neue Methode SolveLUM zum Loesen mit mehreren rechten Seiten (nur MT_Dense)
 *
 * Revision 1.8  1996/11/26  09:25:04  ellsiepe
 * Methoden FactorXX und SolveXX geben Status zurueck (TBool)
 *
 * Revision 1.7  1996/11/12  18:24:54  ellsiepe
 * Neue Matrix-Methoden MltRow/MltCol (wichtig bei Diagonalskalierung!)
 *
 * Revision 1.6  1996/11/06  20:44:02  ellsiepe
 * Funktion Alloc muss die Matrixdaten zurueck liefern
 *
 * Revision 1.5  1996/07/30  16:54:47  ellsiepe
 * Kommentare / TABs
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 *
 * Revision 1.4  1996/04/17  10:55:14  ellsiepe
 * Benutzung der LAPACK-Routinen dpotrf/dpotrs, dgetrf/dgetrs zur
 * Faktorisierung und Loesung mit Cholesky bzw. Gauss-LU (FactorXX, SolveXX)
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  19:10:35  ellsiepe
 * "Taufe"
 *
 * Revision 1.1  1996/02/15  21:21:15  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: ma_dns.c,v 4.1 2002/04/25 08:02:09 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "matrix.h"
#include "memory.h"
#include "error.h"

#include <lapack.h>

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#ifdef	AIX

#define DGEEQU		dgeequ
#define DLAQGE		dlaqge
#define DLANGE		dlange
#define DPOTRF		dpotrf
#define DPOTRS		dpotrs
#define DGETRF		dgetrf
#define DGECON		dgecon
#define DGETRS		dgetrs

#else

#define DGEEQU		dgeequ_
#define DLAQGE		dlaqge_
#define DLANGE		dlange_
#define DPOTRF		dpotrf_
#define DPOTRS		dpotrs_
#define DGETRF		dgetrf_
#define DGECON		dgecon_
#define DGETRS		dgetrs_

#endif

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*_____________ Matrix-Zugriffe (1..n), spaltenorientiert ___________________*/

#define GETPTR(A,i,j)		(&(A).dns->me[(j)-1][(i)-1])
#define GETVAL(A,i,j)		( (A).dns->me[(j)-1][(i)-1])
#define SETVAL(A,i,j,val)	( (A).dns->me[(j)-1][(i)-1]  = (val))
#define ADDVAL(A,i,j,val)	( (A).dns->me[(j)-1][(i)-1] += (val))
#define SUBVAL(A,i,j,val)	( (A).dns->me[(j)-1][(i)-1] -= (val))
#define MLTVAL(A,i,j,val)	( (A).dns->me[(j)-1][(i)-1] *= (val))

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
 *		Methoden fuer Matrix-Typ MT_Dense			     *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
static
TBool		Valid(
TMatrixData	A)
{
  return (A.dns && A.dns->m && A.dns->n && A.dns->me);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	New(
TCount		m,
TCount		n)
{
  TMatrixData	A;

  A.dns = NULL;
  return Resize(A, m, n, 0, 0);
}

/*---------------------------------------------------------------------------*/
static
void		Learn(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  Warning(("Aufruf von Learn bei vollbesetzter Matrix"));
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Alloc(
TMatrixData	A)
{
  Warning(("Aufruf von Alloc bei vollbesetzter Matrix"));

  return A;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Resize(
TMatrixData	A,
TCount		m,
TCount		n,
TCount		size1,
TCount		size2)
{
  TIndex	j;

  /*___ Matrix leer? Dann neu anlegen. ______________________________________*/

  if (!Valid(A))
  {
    AllocNew(A.dns, TMatrixDense, 1);
    A.dns->max_m    = m;
    A.dns->max_n    = n;
    A.dns->max_size = m*n;
    AllocNew(A.dns->base, TValue, A.dns->max_size);
    AllocNew(A.dns->me	, PValue, A.dns->max_n);
  }

  /*___ Nichts geaendert? Dann raus. ________________________________________*/

  else if (m == A.dns->m && n == A.dns->n)
    return A;

  /*___ Vergroessern? _______________________________________________________*/

  else if (m > A.dns->max_m || n > A.dns->max_n)
  {
    A.dns->max_m    = m;
    A.dns->max_n    = n;
    A.dns->max_size = m*n;
    Allocate(A.dns->base, TValue, A.dns->max_size);
    Allocate(A.dns->me	, PValue, A.dns->max_n);
  }

  /*___ Pointer-Feld aufbauen (spaltenorientiert wie FORTRAN!) ______________*/

  A.dns->m = m;
  A.dns->n = n;

  for (j=0 ; j<n ; j++)
    A.dns->me[j] = &(A.dns->base[j*m]);

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		DoFree(
TMatrixData	A)
{
  if (Valid(A))
  {
    Free(A.dns->base);
    Free(A.dns->me  );
    Free(A.dns);
  }
}

/*---------------------------------------------------------------------------*/
static
TCount		Rows(
TMatrixData	A)
{
  return A.dns->m;
}

/*---------------------------------------------------------------------------*/
static
TCount		Cols(
TMatrixData	A)
{
  return A.dns->n;
}

/*---------------------------------------------------------------------------*/
static
void		Zero(
TMatrixData	A)
{
  TCount	m = A.dns->m;
  TCount	n = A.dns->n;

  MemSet(A.dns->base, 0, m*n*sizeof(TValue));
}

/*---------------------------------------------------------------------------*/
static
void		Ident(
TMatrixData	A)
{
  TCount	n = MIN(A.dns->m, A.dns->n);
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
  return GETPTR(A, i, j);
}

/*---------------------------------------------------------------------------*/
static
TValue		GetVal(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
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
  MLTVAL(A, i, j, val);
}

/*---------------------------------------------------------------------------*/
static
PVector		GetRow(
TMatrixData	A,
TIndex		i,
PVector		v)
{
  TIndex	j;

  if (!VectorValid(v))
    v = VectorNew(A.dns->n);

  for (j=1 ; j<=A.dns->n ; j++)
    VectorSetVal(v, j, GETVAL(A, i, j));

  return v;
}

/*---------------------------------------------------------------------------*/
static
PVector		GetCol(
TMatrixData	A,
TIndex		j,
PVector		v)
{
  TIndex	i;

  if (!VectorValid(v))
    v = VectorNew(A.dns->m);

  for (i=1 ; i<=A.dns->m ; i++)
    VectorSetVal(v, i, GETVAL(A, i, j));

  return v;
}

/*---------------------------------------------------------------------------*/
static
void		MltS(
TMatrixData	A,
TValue		s)
{
  TIndex	i, j;

  for (i=1 ; i<=A.dns->m ; i++)
    for (j=1 ; j<=A.dns->n ; j++)
      A.dns->me[j-1][i-1] *= s;
}

/*---------------------------------------------------------------------------*/
static
void		MltRow(
TMatrixData	A,
TIndex		i,
TValue		s)
{
  TIndex	j;

  for (j=1 ; j<=A.dns->n ; j++)
    A.dns->me[j-1][i-1] *= s;
}

/*---------------------------------------------------------------------------*/
static
void		MltCol(
TMatrixData	A,
TIndex		j,
TValue		s)
{
  TIndex	i;

  for (i=1 ; i<=A.dns->m ; i++)
    A.dns->me[j-1][i-1] *= s;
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

  DGEEQU(&A.dns->m, &A.dns->n, A.dns->base, &A.dns->max_m,
	 (*Sr)->ve, (*Sc)->ve, rowcnd, colcnd, amax, &info);

  if (info != 0)
    Error(("Fehler in dgeequ: %d", info));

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
  DLAQGE(&A.dns->m, &A.dns->n, A.dns->base, &A.dns->max_m,
	 Sr->ve, Sc->ve, &rowcnd, &colcnd, &amax, equed);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Copy(
TMatrixData	A,
TMatrixData	R)
{
  TCount	m = A.dns->m;
  TCount	n = A.dns->n;

  if (!Valid(R))
    R = New(m, n);

  MemCopy(A.dns->base, R.dns->base, m*n*sizeof(TValue));

  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Add(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  TCount	m = A.dns->m;
  TCount	n = A.dns->n;
  TVector	cA;
  TVector	cB;
  TVector	cR;
  TIndex	j;

  if (!Valid(R))
    R = New(m, n);

  for (j=1 ; j<=n ; j++)
  {
    cA.n = cA.max_n = A.dns->m; cA.ve = GETPTR(A, 1, j);
    cB.n = cB.max_n = B.dns->m; cB.ve = GETPTR(B, 1, j);
    cR.n = cR.max_n = R.dns->m; cR.ve = GETPTR(R, 1, j);
    (void)VectorAdd(&cA, &cB, &cR);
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
  TCount	m = A.dns->m;
  TCount	n = A.dns->n;
  TVector	cA;
  TVector	cB;
  TVector	cR;
  TIndex	j;

  if (!Valid(R))
    R = New(m, n);

  for (j=1 ; j<=n ; j++)
  {
    cA.n = cA.max_n = A.dns->m; cA.ve = GETPTR(A, 1, j);
    cB.n = cB.max_n = B.dns->m; cB.ve = GETPTR(B, 1, j);
    cR.n = cR.max_n = R.dns->m; cR.ve = GETPTR(R, 1, j);
    (void)VectorSub(&cA, &cB, &cR);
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
  TIndex	i, j, k;
  TValue	sum;

  Assert((A.dns != B.dns), ("MatrixMlt: A und B muessen verschieden sein"));

  if (!Valid(R))
    R = New(	  A.dns->m, B.dns->n);
  else if (A.dns != R.dns && B.dns != R.dns)
    R = Resize(R, A.dns->m, B.dns->n, 0, 0);

  Assert((A.dns->n == B.dns->m &&
	  A.dns->m == R.dns->m &&
	  B.dns->n == R.dns->n),
	 ("MatrixMlt: Multiplikation nicht moeglich!"));

  /*___ 1. Fall: Ergebnis ist A _____________________________________________*/

  if (A.dns == R.dns)
  {
    PVector	rA = NULL;

    for (i=1 ; i<=A.dns->m ; i++)
    {
      rA = GetRow(A, i, rA);
      for (j=1 ; j<=B.dns->n ; j++)
      {
	sum = 0.0;
	for (k=1 ; k<=A.dns->n ; k++)
	  sum += VectorGetVal(rA, k) * GETVAL(B, k, j);

	SETVAL(R, i, j, sum);
      }
    }

    VectorFree(rA);
  }

  /*___ 2. Fall: Ergebnis ist B _____________________________________________*/

  else if (B.dns == R.dns)
  {
    PVector	cB = NULL;

    for (j=1 ; j<=B.dns->n ; j++)
    {
      cB = GetCol(B, j, cB);
      for (i=1 ; i<=A.dns->m ; i++)
      {
	sum = 0.0;
	for (k=1 ; k<=A.dns->n ; k++)
	  sum += GETVAL(A, i, k) * VectorGetVal(cB, k);

	SETVAL(R, i, j, sum);
      }
    }

    VectorFree(cB);
  }

  /*___ 3. Fall: Ergebnis ist weder A noch B ________________________________*/

  else
  {
    for (i=1 ; i<=A.dns->m ; i++)
    {
      for (j=1 ; j<=B.dns->n ; j++)
      {
	sum = 0.0;
	for (k=1 ; k<=A.dns->n ; k++)
	  sum += GETVAL(A, i, k) * GETVAL(B, k, j);

	SETVAL(R, i, j, sum);
      }
    }
  }

  return R;
}

/*---------------------------------------------------------------------------*/
static
PVector		MltV(
TMatrixData	A,
PVector		x,
PVector		r)
{
  TIndex	i, j;
  TValue	sum;

  r = VectorResize(r, A.dns->m);

  Assert((A.dns->n == x->n && A.dns->m == r->n),
	 ("MatrixMltV: Multiplikation nicht moeglich!"));

  for (i=1 ; i<=A.dns->m ; i++)
  {
    sum = 0.0;
    for (j=1 ; j<=A.dns->n ; j++)
      sum += GETVAL(A, i, j) * VectorGetVal(x, j);

    VectorSetVal(r, i, sum);
  }

  return r;
}

/*---------------------------------------------------------------------------*/
static
PVector		VMlt(
PVector		x,
TMatrixData	A,
PVector		r)
{
  TIndex	i, j;
  TValue	sum;

  r = VectorResize(r, A.dns->n);

  Assert((A.dns->m == x->n && A.dns->n == r->n),
	 ("MatrixVMlt: Multiplikation nicht moeglich!"));

  for (j=1 ; j<=A.dns->n ; j++)
  {
    sum = 0.0;
    for (i=1 ; i<=A.dns->m ; i++)
      sum += VectorGetVal(x, i) * GETVAL(A, i, j);

    VectorSetVal(r, j, sum);
  }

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

  Assert((A.dns->n  == B.dns->n),
	 ("AddMltS2: A und B haben versch. n"));
  Assert((A.dns->max_size == B.dns->max_size),
	 ("AddMltS2: A und B haben versch. max_size"));

  Assert((A.dns->n  == R.dns->n),
	 ("AddMltS2: A und R haben versch. n"));
  Assert((A.dns->max_size == R.dns->max_size),
	 ("AddMltS2: A und R haben versch. max_size"));

  count = A.dns->max_size;
  a	= A.dns->base;
  b	= B.dns->base;
  r	= R.dns->base;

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
    AllocNew(work, doublereal, A.dns->m);
  }

  result = DLANGE(&norm, &A.dns->m, &A.dns->n, A.dns->base, &A.dns->max_m,
		  work);

  Free(work);

  return result;
}

/*---------------------------------------------------------------------------*/
static
TBool		FactorCH(
TMatrixData	A)
{
  integer	info;
  char		uplo = 'L';

  Assert((A.dns->m == A.dns->n), ("Matrix muss quadratisch sein"));

  Debug3(("Cholesky-Faktorisierung (LAPACK) ..."));

  DPOTRF(&uplo, &A.dns->n, A.dns->base, &A.dns->max_m, &info);

  if (info != 0)
    Error(("Fehler in dpotrf: %d", info));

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
  char		uplo = 'L';
  integer	nrhs = 1;

  Assert((A.dns->m == A.dns->n), ("Matrix muss quadratisch sein"));

  Debug3(("Cholesky-Loesung (LAPACK) ..."));

  *x = VectorCopy(b, *x);
  DPOTRS(&uplo, &A.dns->n, &nrhs, A.dns->base, &A.dns->max_m,
	 (*x)->ve, &(*x)->n, &info);

  if (info != 0)
    Error(("Fehler in dpotrs: %d", info));

  return (info == 0);
}

/*---------------------------------------------------------------------------*/
static
TBool		FactorLU(
TMatrixData	A,
PFactorData	d)
{
  integer	info;

  Debug3(("LU-Faktorisierung (LAPACK) ..."));

  d->permr = TRUE;
  d->Pr = PermutResize(d->Pr, A.dns->m);

  DGETRF(&A.dns->m, &A.dns->n, A.dns->base, &A.dns->max_m, d->Pr->pe, &info);

  if (info != 0)
  {
    if (info > 0)
		Error(("Fehler in dgetrf: Element (%d,%d) in Matrix ist 0.", info,info));
	else
		Error(("Fehler in dgetrf: Element (%d,%d) in Matrix hat unzulaessigen Wert.", info,info));
  }
  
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

  AllocNew(work , doublereal, 4*A.dns->n);
  AllocNew(iwork, integer   ,	A.dns->n);
  DGECON(&norm, &A.dns->n, A.dns->base, &A.dns->max_m, &Anorm,
	 &rcond, work, iwork, &info);
  Free(work);
  Free(iwork);

  if (info != 0)
    Error(("Fehler in dgecon: %d", info));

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

  Assert((A.dns->m == A.dns->n), ("Matrix muss quadratisch sein"));

  Debug3(("LU-Loesung (LAPACK) ..."));

  *x = VectorCopy(b, *x);
  DGETRS(&trans, &A.dns->n, &nrhs, A.dns->base, &A.dns->max_m, d->Pr->pe,
	 (*x)->ve, &(*x)->n, &info);

  if (info != 0)
    Error(("Fehler in dgetrs: %d", info));

  return (info == 0);
}

/*---------------------------------------------------------------------------*/
static
TBool		SolveLUM(
TMatrixData	A,
PFactorData	d,
PMatrix		BX)
{
  integer	info;
  char		trans = 'N';
  integer	nrhs  = MatrixCols(BX);

  Assert((A.dns->m == A.dns->n), ("Matrix muss quadratisch sein"));
  Assert((MatrixType(BX) == MT_Dense), ("Rechte Seite muss vollbesetzt sein"));
  Assert((MatrixRows(BX) == Cols(A)), ("Rechte Seite muss passendes m haben"));

  Debug3(("LU-Loesung (LAPACK) ..."));

  DGETRS(&trans, &A.dns->n, &nrhs, A.dns->base, &A.dns->max_m, d->Pr->pe,
	 BX->data.dns->base, &BX->data.dns->m, &info);

  if (info != 0)
    Error(("Fehler in dgetrs: %d", info));

  return (info == 0);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
void		DenseInit()
{
  TMatrixType	type	    = MT_Dense;

  strcpy(matrixDef_[type].name, "Dense");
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
  matrixDef_[type].solveLUM = SolveLUM;
}

/*______________________________ End of File ________________________________*/
