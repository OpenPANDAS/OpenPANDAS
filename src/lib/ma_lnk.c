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
 *	Module:		MatrixLNK
 *	Description:	Matrix methods for sparse matrices
 *			(LiNKed format of library SPARSKIT2)
 *
 *	File name:	$RCSfile: ma_lnk.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_lnk.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2002/04/25 08:02:09 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_lnk.c,v $
 * Revision 4.1  2002/04/25 08:02:09  ammann
 * In Struktur TMatrixDef Name fuer FMaNew von new nach newmat geaendert;
 * sonst Probleme mit C++ Compiler (UG-Schnittstelle)
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:58:03  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/06/04 15:10:02  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.0  1997/08/27 16:51:40  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/27  16:49:25  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.1  1997/08/13  11:00:53  ellsiepe
 * Neue Methode AddMltS2 (R = alpha A + beta B)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.7  1996/11/26  09:25:04  ellsiepe
 * Methoden FactorXX und SolveXX geben Status zurueck (TBool)
 *
 * Revision 1.6  1996/11/06  18:22:42  ellsiepe
 * Routine Alloc muss den Daten-Zeiger zurueckgeben
 *
 * Revision 1.5  1996/07/30  20:49:53  ellsiepe
 * Bug-Fix: Neuer Aufruf von Insert() nach Resize() notwendig
 *
 * Revision 1.4  1996/07/30  16:54:47  ellsiepe
 * Kommentare / TABs
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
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
static	const char	id[] = "@(#) $Id: ma_lnk.c,v 4.1 2002/04/25 08:02:09 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "matrix.h"
#include "memory.h"
#include "error.h"

#ifdef	MA_USE_SPARSKIT

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*
 * Kurzbeschreibung LNK-Format (siehe auch Anleitung zu SPARSKIT2, S. 8):
 *
 * n		- Anzahl Zeilen bzw. Spalten
 * nz		- Anzahl Elemente != 0
 * max_nz	- Anzahl Elemente != 0,       fuer die Speicher allokiert ist
 * istart[1..n] - Array  mit Zeilenanfaengen (Position in a,jcol und link)
 * jcol[1..nz]	- Array  mit Spaltenindizes
 * link[1..nz]	- Array  mit Zeilen-Links
 * a[1..nz]	- Array  mit Matrix-Elementen
 *
 * Zugriffe auf Arrays und Indizes in Arrays werden so behandelt, dass die
 * FORTRAN-Zaehlung (beginnend bei 1) benutzt wird!
 *
 */

#define GetRowStart(A,i)		(A.lnk->istart[(i)-1])
#define SetRowStart(A,i,start)		(A.lnk->istart[(i)-1] = (start))
#define GetRowNext(A,pos)		(A.lnk->link[(pos)-1])
#define SetRowNext(A,pos,next)		(A.lnk->link[(pos)-1] = (next))
#define GetColIndex(A,pos)		(A.lnk->jcol[(pos)-1])
#define SetColIndex(A,pos,j)		(A.lnk->jcol[(pos)-1] = (j))

#define GetColValue(A,pos)		(A.lnk->a[(pos)-1])
#define SetColValue(A,pos,val)		(A.lnk->a[(pos)-1]  = (val))
#define AddColValue(A,pos,val)		(A.lnk->a[(pos)-1] += (val))
#define MltColValue(A,pos,val)		(A.lnk->a[(pos)-1] *= (val))

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

STATIC( TIndex,		Insert, (TMatrixData, TIndex, TIndex, TBool));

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

/*---------------------------------------------------------------------------*/
static
TIndex		Insert(
TMatrixData	A,
TIndex		i,
TIndex		j,
TBool		insert)
{
  integer      *istart = A.lnk->istart - 1;
  integer      *jcol   = A.lnk->jcol - 1;
  integer      *link   = A.lnk->link - 1;
  doublereal   *a      = A.lnk->a - 1;
  integer	k;
  integer	klast;

  /*___ Lineare Suche nach Index j in der Zeile i ==> k _____________________*/

  klast = 0;
  for (k=istart[i] ; k!=0 ; klast=k, k=link[k])
    if (jcol[k] == j)
      break;

  /*___ Index gefunden oder kein Einfuegen erwuenscht? Dann fertig. _________*/

  if ((k != 0 && jcol[k] == j) || !insert)
    return k;

  /*___ Es muss eingefuegt werden! Ist genug Speicher da? ___________________*/

  if (A.lnk->nz == A.lnk->max_nz)
  {
    A = Resize(A, A.lnk->n, A.lnk->n, 0, 2*A.lnk->max_nz);
    return Insert(A, i, j, insert);
  }

  /*___ Jetzt ist Speicher da. Erhoehe Zaehler der belegten Elemente. _______*/

  A.lnk->nz++;

  /*___ Element hinten an die Zeile anhaengen _______________________________*/

  k = A.lnk->nz;
  link[k] = 0;
  jcol[k] = j;
  a   [k] = 0.0;

  /*___ Links mitfuehren / wenn Zeile leer war, Anfang merken _______________*/

  if (klast != 0)
    link[klast] = k;

  if (istart[i] == 0)
    istart[i] = k;

  return k;
}

/*---------------------------------------------------------------------------*\
 *		Methoden fuer Matrix-Typ MT_LNK				     *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
static
TBool		Valid(
TMatrixData	A)
{
  return (A.lnk && A.lnk->istart);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	New(
TCount		m,
TCount		n)
{
  TMatrixData	A;

  A.lnk = NULL;
  A = Resize(A, m, n, 0, 10*n);

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		Learn(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  TIndex	k;
  k = Insert(A, i, j, TRUE);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Alloc(
TMatrixData	A)
{
  /*___ Die LNK-Matrix lernt die Struktur selbst! ___________________________*/

  return A;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Resize(
TMatrixData	A,
TCount		m,
TCount		n,
TCount		max_rowlen,
TCount		max_elems)
{
  integer      *istart;
  TIndex	i;
  TCount	new_elems;

  Assert((m == n), ("Resize: Matrix muss quadratisch sein"));

  /*___ Lege Groesse sinnvoll fest __________________________________________*/

  max_elems = MAX(max_elems, n*max_rowlen);
  max_elems = MIN(max_elems, n*n);
  max_elems = MAX(max_elems, n);

  if (max_elems*(2*sizeof(integer)+sizeof(doublereal))
      + (n+3)*sizeof(integer) > n*n*sizeof(doublereal))
  {
    Warning(("Resize: LNK-Matrix ist ineffizient"));
  }

  /*-------------------------------------------------------------------------*\
   *	A wird neu angelegt und initialisiert, falls noch nicht definiert    *
  \*-------------------------------------------------------------------------*/
  if (!Valid(A))
  {
    AllocNew(A.lnk, TMatrixLNK, 1);

    A.lnk->n	  = n;
    A.lnk->nz	  = 0;
    A.lnk->max_nz = max_elems;
    AllocNew(A.lnk->istart, integer   , A.lnk->n);
    AllocNew(A.lnk->jcol  , integer   , A.lnk->max_nz);
    AllocNew(A.lnk->link  , integer   , A.lnk->max_nz);
    AllocNew(A.lnk->a	  , doublereal, A.lnk->max_nz);

    Debug(("LNK-Matrix hat Dimension %d und Groesse %d", n, max_elems));
  }

  /*-------------------------------------------------------------------------*\
   *	A wird evtl. vergroessert					     *
  \*-------------------------------------------------------------------------*/
  else
  {
    /*___ Dimension vergroessern? ___________________________________________*/

    if (n > A.lnk->n)
    {
      Allocate(A.lnk->istart, integer, n);

      istart = A.lnk->istart - 1;
      for (i=A.lnk->n+1 ; i<=n ; i++)
	istart[i] = 0;

      A.lnk->n = n;

      Warning(("Resize: LNK-Matrix hat neue Dimension %d", n));
    }

    /*___ Dimension verkleinern? Dann Matrix wegwerfen und neu anlegen! _____*/

    else if (n < A.lnk->n)
    {
      DoFree(A);
      A.lnk = NULL;
      return Resize(A, m, n, max_rowlen, max_elems);
    }

    /*___ Anzahl Elemente erhoehen? _________________________________________*/

    if (max_elems > A.lnk->max_nz)
    {
      new_elems = max_elems - A.lnk->max_nz;

      Allocate(A.lnk->jcol, integer   , max_elems);
      Allocate(A.lnk->link, integer   , max_elems);
      Allocate(A.lnk->a   , doublereal, max_elems);
      A.lnk->max_nz = max_elems;

      Warning(("Resize: LNK-Matrix vergroessert um %d", new_elems));
    }
  }

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		DoFree(
TMatrixData	A)
{
  if (Valid(A))
  {
    Free(A.lnk->istart);
    Free(A.lnk->jcol);
    Free(A.lnk->link);
    Free(A.lnk->a);
    Free(A.lnk);
  }
}

/*---------------------------------------------------------------------------*/
static
TCount		Rows(
TMatrixData	A)
{
  return A.lnk->n;
}

/*---------------------------------------------------------------------------*/
static
TCount		Cols(
TMatrixData	A)
{
  return A.lnk->n;
}

/*---------------------------------------------------------------------------*/
static
void		Zero(
TMatrixData	A)
{
  TIndex	k = A.lnk->max_nz;
  doublereal   *a = A.lnk->a;

  while (k--)
    *a++ = 0.0;
}

/*---------------------------------------------------------------------------*/
static
void		Ident(
TMatrixData	A)
{
  TCount	n = A.lnk->n;
  TIndex	i;

  Zero(A);
  for (i=1 ; i<=n ; i++)
    SetVal(A, i, i, 1.0);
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
  TIndex	k;

  k = Insert(A, i, j, FALSE);
  if (k != 0 && GetColIndex(A,k) == j)
    return &GetColValue(A,k);
  else
    return NULL;
}

/*---------------------------------------------------------------------------*/
static
TValue		GetVal(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  TIndex	k;

  k = Insert(A, i, j, FALSE);
  if (k != 0 && GetColIndex(A,k) == j)
    return GetColValue(A,k);
  else
    return 0.0;
}

/*---------------------------------------------------------------------------*/
static
void		SetVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  TIndex	k;

  k = Insert(A, i, j, TRUE);
  SetColValue(A, k, val);
}

/*---------------------------------------------------------------------------*/
static
void		AddVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  TIndex	k;

  k = Insert(A, i, j, TRUE);
  AddColValue(A, k, val);
}

/*---------------------------------------------------------------------------*/
static
void		MltVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  TIndex	k;

  k = Insert(A, i, j, FALSE);
  if (k != 0 && GetColIndex(A,k) == j)
    MltColValue(A, k, val);
}

/*---------------------------------------------------------------------------*/
static
void		MltS(
TMatrixData	A,
TValue		s)
{
  TIndex	k = A.lnk->max_nz;
  doublereal   *a = A.lnk->a;

  while (k--)
    *a++ *= s;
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

  Warning(("Equil: noch nicht implementiert"));
  info = 0;

  if (info != 0)
    Error(("Fehler in Equil: %d", info));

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
  Warning(("Scale: noch nicht implementiert"));
  *equed = 'N';
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Copy(
TMatrixData	A,
TMatrixData	R)
{
  TIndex	i, k, n, next;

  n = A.lnk->n;
  R = Resize(R, n, n, 0, A.lnk->nz);

  next = 1;
  for (i=1 ; i<=n ; i++)
  {
    if (GetRowStart(A,i) != 0)
    {
      SetRowStart(R, i, next);
      for (k=GetRowStart(A,i) ; k!=0 ; k=GetRowNext(A,k))
      {
	SetColIndex(R, next, GetColIndex(A,k));
	SetColValue(R, next, GetColValue(A,k));
	SetRowNext( R, next, next+1);
	next++;
      }
    }
  }

  Assert((next == A.lnk->nz+1), ("Copy: Interner Fehler"));

  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Add(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  integer	n = A.lnk->n;
  integer	i, k;

  /*___ 1.Fall: R=A _________________________________________________________*/

  if	  (R.lnk == A.lnk)
  {
    for (i=1 ; i<=n ; i++)
      for (k=GetRowStart(B,i) ; k!=0 ; k=GetRowNext(B,k))
	AddVal(R, i, GetColIndex(B,k), GetColValue(B,k));
  }

  /*___ 2.Fall: R=B _________________________________________________________*/

  else if (R.lnk == B.lnk)
  {
    for (i=1 ; i<=n ; i++)
      for (k=GetRowStart(A,i) ; k!=0 ; k=GetRowNext(A,k))
	AddVal(R, i, GetColIndex(A,k), GetColValue(A,k));
  }

  /*___ 3.Fall: R ist weder A noch B ________________________________________*/

  else
  {
    R = Copy(A, R);
    for (i=1 ; i<=n ; i++)
      for (k=GetRowStart(B,i) ; k!=0 ; k=GetRowNext(B,k))
	AddVal(R, i, GetColIndex(B,k), GetColValue(B,k));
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
  integer	n = A.lnk->n;
  integer	i, k;

  /*___ 1.Fall: R=A _________________________________________________________*/

  if	  (R.lnk == A.lnk)
  {
    for (i=1 ; i<=n ; i++)
      for (k=GetRowStart(B,i) ; k!=0 ; k=GetRowNext(B,k))
	AddVal(R, i, GetColIndex(B,k), -1.0*GetColValue(B,k));
  }

  /*___ 2.Fall: R=B _________________________________________________________*/

  else if (R.lnk == B.lnk)
  {
    MltS(B, -1.0);
    for (i=1 ; i<=n ; i++)
      for (k=GetRowStart(A,i) ; k!=0 ; k=GetRowNext(A,k))
	AddVal(R, i, GetColIndex(A,k), GetColValue(A,k));
  }

  /*___ 3.Fall: R ist weder A noch B ________________________________________*/

  else
  {
    R = Copy(A, R);
    for (i=1 ; i<=n ; i++)
      for (k=GetRowStart(B,i) ; k!=0 ; k=GetRowNext(B,k))
	AddVal(R, i, GetColIndex(B,k), -GetColValue(B,k));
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
  Error(("Mlt: Nicht implementiert"));
  return R;
}

/*---------------------------------------------------------------------------*/
static
PVector		MltV(
TMatrixData	A,
PVector		x,
PVector		r)
{
  integer	n = x->n;
  integer	i, k;

  r = VectorResize(r, n);
  for (i=1 ; i<=n ; i++)
  {
    VectorSetVal(r, i, 0.0);
    for (k=GetRowStart(A,i) ; k!=0 ; k=GetRowNext(A,k))
      VectorAddVal(r, i, GetColValue(A,k) * VectorGetVal(x,GetColIndex(A,k)));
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
  integer	n = x->n;
  integer	i, k;

  r = VectorResize(r, n);
  VectorZero(r);

  for (i=1 ; i<=n ; i++)
  {
    for (k=GetRowStart(A,i) ; k!=0 ; k=GetRowNext(A,k))
      VectorAddVal(r, GetColIndex(A,k), GetColValue(A,k) * VectorGetVal(x,i));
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
  doublereal   *a, *b, *r;
  TIndex	i;

  Assert((A.lnk->n  == B.lnk->n ), ("AddMltS2: A und B haben versch. n"));
  Assert((A.lnk->nz == B.lnk->nz), ("AddMltS2: A und B haben versch. nz"));
  Assert((A.lnk->n  == R.lnk->n ), ("AddMltS2: A und R haben versch. n"));
  Assert((A.lnk->nz == R.lnk->nz), ("AddMltS2: A und R haben versch. nz"));

  count = A.lnk->nz;
  a	= A.lnk->a;
  b	= B.lnk->a;
  r	= R.lnk->a;

  for (i=0 ; i<count ; i++)
    r[i] = alpha * a[i] + beta * b[i];

  return R;
}

/*---------------------------------------------------------------------------*/
static
TBool		FactorCH(
TMatrixData	A)
{
  Error(("FactorCH: Nicht implementiert"));
  return FALSE;
}

/*---------------------------------------------------------------------------*/
static
TBool		SolveCH(
TMatrixData	A,
PVector		b,
PVector        *x)
{
  Error(("SolveCH: Nicht implementiert"));
  return FALSE;
}

/*---------------------------------------------------------------------------*/
static
TBool		FactorLU(
TMatrixData	A,
PFactorData	d)
{
  Error(("FactorLU: Nicht implementiert"));
  return FALSE;
}

/*---------------------------------------------------------------------------*/
static
TBool		SolveLU(
TMatrixData	A,
PFactorData	d,
PVector		b,
PVector        *x)
{
  Error(("SolveLU: Nicht implementiert"));
  return FALSE;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
void		SparsLNKInit()
{
  TMatrixType	type	    = MT_LNK;

  strcpy(matrixDef_[type].name, "LNK");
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

  matrixDef_[type].equil    = Equil;
  matrixDef_[type].scale    = Scale;

  matrixDef_[type].copy     = Copy;
  matrixDef_[type].add	    = Add;
  matrixDef_[type].sub	    = Sub;
  matrixDef_[type].mlt	    = Mlt;
  matrixDef_[type].mltV     = MltV;
  matrixDef_[type].vMlt     = VMlt;
  matrixDef_[type].addMltS2 = AddMltS2;

  matrixDef_[type].factorCH = FactorCH;
  matrixDef_[type].solveCH  = SolveCH;
  matrixDef_[type].factorLU = FactorLU;
  matrixDef_[type].solveLU  = SolveLU;
}

#endif	/* MA_USE_SPARSKIT */

/*______________________________ End of File ________________________________*/
