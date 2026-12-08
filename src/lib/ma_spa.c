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
 *	Module:		MatrixSparse
 *	Description:	Methods for sparse matrices
 *			(format of Sparse 1.3 library)
 *
 *	File name:	$RCSfile: ma_spa.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_spa.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2002/04/25 08:02:09 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_spa.c,v $
 * Revision 4.1  2002/04/25 08:02:09  ammann
 * In Struktur TMatrixDef Name fuer FMaNew von new nach newmat geaendert;
 * sonst Probleme mit C++ Compiler (UG-Schnittstelle)
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:58:07  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/06/04 15:10:03  ellsiepe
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
 * Revision 1.5  1996/11/26  09:25:04  ellsiepe
 * Methoden FactorXX und SolveXX geben Status zurueck (TBool)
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
static	const char	id[] = "@(#) $Id: ma_spa.c,v 4.1 2002/04/25 08:02:09 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "matrix.h"
#include "memory.h"
#include "error.h"

#ifdef	MA_USE_SPARSE13

/*===========================================================================*\
 *------------- Prototypes (externals) --------------------------------------*
\*===========================================================================*/

EXTERN(ElementPtr, spcFindElementInCol,(MatrixPtr	Matrix,
					ElementPtr     *LastAddr,
					int		Row,
					int		Col,
					BOOLEAN		CreateIfMissing));

/*
 * Zweck:	Gib Zeiger auf Element an der Stelle (Row,Col) zurueck
 * Optionen:	Wenn "CreateIfMissing" auf YES steht, wird das Element
 *		angelegt, wenn es noch nicht existiert.
 * Aufruf:
 * pElement = (RealNumber*)spcFindElementInCol( Matrix,
 *						&(Matrix->FirstInCol[Col]),
 *						Row, Col, NO );
 *
 */

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*
 * Sparse 1.3 behandelt Indizes auch von 1..n, also ist keine Umsetzung noetig.
 * Allerdings muessen uebergebene Vektoren auch 1-basiert sein, siehe in den
 * Routinen "MltV", "VMlt", "SolveLU" etc.
 */

/*_____________ Matrix-Zugriffe (1..n) ______________________________________*/

#define GETPTR(A,i,j) \
	((RealNumber*)spcFindElementInCol( A.spa, \
					 &(A.spa->FirstInCol[j]), \
					 i, \
					 j, \
					 NO))

#define SETVAL(A,i,j,val) \
	(*spGetElement((char*)A.spa, i, j)  = (val))

#define ADDVAL(A,i,j,val) \
	(*spGetElement((char*)A.spa, i, j) += (val))

#define SUBVAL(A,i,j,val) \
	(*spGetElement((char*)A.spa, i, j) -= (val))

#define MLTVAL(A,i,j,val) \
	(*spGetElement((char*)A.spa, i, j) *= (val))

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
 *		Methoden fuer Matrix-Typ MT_Sparse			   *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
static
TBool		Valid(
TMatrixData	A)
{
  return (A.spa && IS_SPARSE(A.spa));
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	New(
TCount		m,
TCount		n)
{
  TMatrixData	A;
  int		error;

  Assert((m == n), ("New: Matrix muss quadratisch sein"));

  A.spa = (PMatrixSpa13)spCreate(m, 0, &error);

  Assert((error == spOKAY), ("New: Fehler in spCreate error=%d\n", error));

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		Learn(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  /*
   * Sparse aendert die Groesse dynamisch durch die Zugriffe
   */
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Alloc(
TMatrixData	A)
{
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
  /*
   * Sparse aendert die Groesse dynamisch durch die Zugriffe
   */

  if (!Valid(A))
    return New(m, n);
  else
    return A;
}

/*---------------------------------------------------------------------------*/
static
void		DoFree(
TMatrixData	A)
{
  if (Valid(A))
    spDestroy((char *)A.spa);
}

/*---------------------------------------------------------------------------*/
static
TCount		Rows(
TMatrixData	A)
{
  return spGetSize((char*)A.spa, 1);
}

/*---------------------------------------------------------------------------*/
static
TCount		Cols(
TMatrixData	A)
{
  return spGetSize((char*)A.spa, 1);
}

/*---------------------------------------------------------------------------*/
static
void		Zero(
TMatrixData	A)
{
  spClear((char*)A.spa);
}

/*---------------------------------------------------------------------------*/
static
void		Ident(
TMatrixData	A)
{
  TCount	n = Rows(A);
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
  RealNumber   *pe = GETPTR(A, i, j);

  if (pe != NULL)
    return *pe;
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
void		MltS(
TMatrixData	A,
TValue		s)
{
  TCount	n = Rows(A);
  ElementPtr	pe;
  TIndex	i;

  for (i=1 ; i<=n ; i++)
  {
    pe = A.spa->FirstInRow[i];
    while (pe != NULL)
    {
      pe->Real *= s;
      pe = pe->NextInRow;
    }
  }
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
  TCount	n = Rows(A);
  ElementPtr	pe;
  TIndex	i;

  R = Resize(R, n, n, 0, 0);
  Zero(R);
  for (i=1 ; i<=n ; i++)
  {
    pe = A.spa->FirstInRow[i];
    while (pe != NULL)
    {
      SetVal(R, pe->Row, pe->Col, pe->Real);
      pe = pe->NextInRow;
    }
  }

  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Add(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  TCount	n = Rows(A);
  ElementPtr	pe;
  TIndex	i;

  /*___ R = A? Dann B zu R addieren _________________________________________*/

  if (R.spa == A.spa)
  {
    for (i=1 ; i<=n ; i++)
    {
      pe = B.spa->FirstInRow[i];
      while (pe != NULL)
      {
	AddVal(R, pe->Row, pe->Col, pe->Real);
	pe = pe->NextInRow;
      }
    }
  }

  /*___ R = B? Dann A zu R addieren _________________________________________*/

  else if (R.spa == B.spa)
  {
    for (i=1 ; i<=n ; i++)
    {
      pe = A.spa->FirstInRow[i];
      while (pe != NULL)
      {
	AddVal(R, pe->Row, pe->Col, pe->Real);
	pe = pe->NextInRow;
      }
    }
  }

  /*___ Sonst R loeschen und A und B dazu addieren __________________________*/

  else
  {
    R = Resize(R, n, n, 0, 0);
    Zero(R);
    for (i=1 ; i<=n ; i++)
    {
      pe = A.spa->FirstInRow[i];
      while (pe != NULL)
      {
	AddVal(R, pe->Row, pe->Col, pe->Real);
	pe = pe->NextInRow;
      }
      pe = B.spa->FirstInRow[i];
      while (pe != NULL)
      {
	AddVal(R, pe->Row, pe->Col, pe->Real);
	pe = pe->NextInRow;
      }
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
  TCount	n = Rows(A);
  ElementPtr	pe;
  TIndex	i;

  /*___ R = A? Dann B von A abziehen ________________________________________*/

  if (R.spa == A.spa)
  {
    for (i=1 ; i<=n ; i++)
    {
      pe = B.spa->FirstInRow[i];
      while (pe != NULL)
      {
	AddVal(R, pe->Row, pe->Col, -(pe->Real));
	pe = pe->NextInRow;
      }
    }
  }

  /*___ R = B? Dann B invertieren und A dazu addieren _______________________*/

  else if (R.spa == B.spa)
  {
    MltS(B, -1.0);
    for (i=1 ; i<=n ; i++)
    {
      pe = A.spa->FirstInRow[i];
      while (pe != NULL)
      {
	AddVal(R, pe->Row, pe->Col, pe->Real);
	pe = pe->NextInRow;
      }
    }
  }

  /*___ Sonst R loeschen und A kopieren und B abziehen ______________________*/

  else
  {
    R = Resize(R, n, n, 0, 0);
    Zero(R);
    for (i=1 ; i<=n ; i++)
    {
      pe = A.spa->FirstInRow[i];
      while (pe != NULL)
      {
	SetVal(R, pe->Row, pe->Col, pe->Real);
	pe = pe->NextInRow;
      }
      pe = B.spa->FirstInRow[i];
      while (pe != NULL)
      {
	AddVal(R, pe->Row, pe->Col, -(pe->Real));
	pe = pe->NextInRow;
      }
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
  r = VectorResize(r, x->n);

  spMultiply((char*)A.spa, r->ve - 1, x->ve - 1);

  return r;
}

/*---------------------------------------------------------------------------*/
static
PVector		VMlt(
PVector		x,
TMatrixData	A,
PVector		r)
{
  r = VectorResize(r, x->n);

  spMultTransposed((char*)A.spa, r->ve - 1, x->ve - 1);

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
  Error(("AddMltS2 nicht implemtiert"));
  return R;
}

/*---------------------------------------------------------------------------*/
TBool		FactorCH(
TMatrixData	A)
{
  Error(("FactorCH: Nicht implementiert"));
  return FALSE;
}

/*---------------------------------------------------------------------------*/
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
  TBool		ok;

  Message(("LU-Faktorisierung (Sparse) ..."));

  switch (spOrderAndFactor((char*)A.spa, NULL, 0.001, 0.0, YES))
  {
    case spZERO_DIAG:
      Error(("spFactor: Diagonal-Element ist 0"));
      ok = FALSE;
    break;
    case spSINGULAR:
      Error(("spFactor: Matrix ist singulaer"));
      ok = FALSE;
    break;
    case spSMALL_PIVOT:
      Warning(("spFactor: Pivot-Element ist kleiner als Schranke"));
      ok = FALSE;
    break;
    default:
      ok = TRUE;
    break;
  }

  return ok;
}

/*---------------------------------------------------------------------------*/
TBool		SolveLU(
TMatrixData	A,
PFactorData	d,
PVector		b,
PVector        *x)
{
  Message(("LU-Loesung (Sparse) ..."));

  *x = VectorResize(*x, b->n);
  spSolve((char*)A.spa, b->ve - 1, (*x)->ve - 1);

  return TRUE;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
void		Sparse13Init()
{
  TMatrixType	type	    = MT_Sparse13;

  strcpy(matrixDef_[type].name, "Sparse13");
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

#endif	/* MA_USE_SPARSE13 */

/*______________________________ End of File ________________________________*/
