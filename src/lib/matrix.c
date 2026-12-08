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
 *	Module:		Matrix
 *	Description:	Matrix handling, independent of type
 *
 *	File name:	$RCSfile: matrix.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/matrix.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: matrix.c,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.7  1999/11/04 10:13:44  ellsiepe
 * Preconditioner ILUT/ILUTP: Parameter fillin/permtol/droptol als Variablen
 *
 * Revision 3.6  1999/02/19 16:58:12  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.5  1998/09/04 08:13:33  ellsiepe
 * Weniger Meldungen beim iterativen Loeser; bei Abbruch wg. ueberschrittener
 * Schrittzahl im it. L.  mit groesserer Vorkonditionierung wiederholen
 *
 * Revision 3.4  1998/08/12 08:42:04  ellsiepe
 * Regelung der Vorkonditionierung bei iterativen Loesern verbessert
 *
 * Revision 3.3  1998/06/04 15:10:04  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.2  1998/02/17 09:53:39  ellsiepe
 * Heuristik zur Wahl der Vorkonditionierung bei iterativen Loesern; Bug-Fixes
 *
 * Revision 3.1  1997/10/06 16:16:05  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:11:50  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Speicherstatistik: Verwendung von MemENTER/MemLEAVE fuer Zuordnung
 *
 * Revision 3.0  1997/08/27 16:51:41  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.4  1997/08/27  16:49:26  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.3  1997/08/26  15:45:34  ellsiepe
 * Speicherung der Daten fuer die Vorkonditionierung in den CSR-Daten
 * (bisher: statische Variable in Modul Matrix; Fehler bei Adaptivitaet!)
 *
 * Revision 2.2  1997/08/13  10:57:03  ellsiepe
 * Neue Methode MatrixAddMltS2 (R = alpha A + beta B)
 *
 * Revision 2.1  1997/06/23  17:11:55  ellsiepe
 * Verwendung von ZERO statt 0.0
 *
 * Revision 2.0  1997/04/09 11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.12  1997/04/01  15:22:10	ellsiepe
 * Zeilensummen-Norm (Unendlich-Norm) und Spaltensummen-Norm (1-Norm)
 * Schaetzung der Konditionszahl (MatrixEstconLU), nur Typen Dense/Banded
 *
 * Revision 1.11  1996/11/26  09:25:04	ellsiepe
 * Methoden FactorXX und SolveXX geben Status zurueck (TBool)
 *
 * Revision 1.10  1996/11/12  18:24:54	ellsiepe
 * Neue Matrix-Methoden MltRow/MltCol (wichtig bei Diagonalskalierung!)
 *
 * Revision 1.9  1996/09/25  15:43:05  ellsiepe
 * Explizite Typecasts bei allen Mathe-Funktionen aus math.h
 *
 * Revision 1.8  1996/07/30  16:50:02  ellsiepe
 * Kommentare / TABs
 * Neuer Matrix-Typ MT_Profile (FEAP-Loeser)
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 * Macro-Definitionen jetzt im Modul MAIN
 *
 * Revision 1.7  1996/04/17  10:46:55  ellsiepe
 * Neuer Matrix-Typ MT_Banded (Bandmatrizen kompatibel mit LAPACK)
 *
 * Revision 1.6  1996/03/28  20:34:55  ellsiepe
 * IBM mag keine underscores bei externen Funktionen
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  19:30:40  ellsiepe
 * "Taufe"; Namen fuer Iterationsverfahren
 *
 * Revision 1.3  1996/02/15  21:21:15  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: matrix.c,v 4.0 1999/12/22 11:37:05 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "matrix.h"
#include "memory.h"
#include "macro.h"
#include "error.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#ifdef	AIX

#define		CSORT		csort
#define		CSRLNK		csrlnk
#define		LNKCSR		lnkcsr

#else

#define		CSORT		csort_
#define		CSRLNK		csrlnk_
#define		LNKCSR		lnkcsr_

#endif

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread TMatrixDef		matrixDef_[(int) MT_Max];

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TBool		initialized = FALSE;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Modul initialisieren					     *
\*---------------------------------------------------------------------------*/
void		MatrixInit()
{
  if (initialized)
    return;

  MemENTER(MEM_Matrix);

  /*___ Matrix-Definitionen l"oschen ________________________________________*/

  MemSet(matrixDef_, 0, sizeof(matrixDef_));

  /*___ Matrix-Module initialisieren ________________________________________*/

  DenseInit();
#ifdef	MA_USE_BANDED
  BandedInit();
#endif
#ifdef	MA_USE_MESCHACH
  MeschachInit();
#endif
#ifdef	MA_USE_SPARSE13
  Sparse13Init();
#endif
#ifdef	MA_USE_PROFILE
  ProfileInit();
#endif
#ifdef	MA_USE_SUPERLU
  SuperLUInit();
#endif
#ifdef	MA_USE_SPARSKIT
  SparsCSRInit();
  SparsLNKInit();
#endif

  MemLEAVE();

  initialized = TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Speicher freigeben					     *
\*---------------------------------------------------------------------------*/
void		MatrixDone()
{
}

/*---------------------------------------------------------------------------*\
 *		Matrix neu anlegen					     *
\*---------------------------------------------------------------------------*/
PMatrix		MatrixNew(
TMatrixType	type,
TCount		m,
TCount		n)
{
  PMatrix	A;

  MemENTER(MEM_Matrix);

  Assert((type > MT_None && type < MT_Max), ("Ungueltiger Matrix-Typ"));

  AllocNew(A, TMatrix, 1);

  A->def  = &matrixDef_[type];

  Assert((MatrixType(A) == type), ("Matrix-Typ nicht initialisiert"));

  A->data = MatrixNEW(A, m, n);

  MemLEAVE();

  return A;
}

/*---------------------------------------------------------------------------*\
 *		Matrix anlegen/vergroessern				     *
\*---------------------------------------------------------------------------*/
PMatrix		MatrixResize(
PMatrix		A,
TMatrixType	type,
TCount		m,
TCount		n,
TCount		size1,
TCount		size2)
{
  MemENTER(MEM_Matrix);

  if (!MatrixValid(A))
  {
    A = MatrixNew(type, m, n);
    A->data = MatrixRESIZE(A, m, n, size1, size2);
  }
  else
  {
    Assert((MatrixType(A) == type), ("MatrixResize: Falscher Matrix-Typ"));

    A->data = MatrixRESIZE(A, m, n, size1, size2);
  }

  MemLEAVE();

  return A;
}

/*---------------------------------------------------------------------------*\
 *		1-Norm (Spaltensummennorm) einer Matrix berechnen	     *
\*---------------------------------------------------------------------------*/
TValue		MatrixNorm1(
PMatrix		A)
{
  TCount	n;
  TIndex	j;
  TValue	norm, help;

  if (A->def->norm)
    return MatrixNorm(A, '1');
  else
  {
    n	 = MatrixCols(A);
    norm = ZERO;
    for (j=1 ; j<=n ; j++)
    {
      help = MatrixNormCol(A, j);
      norm = MAX(norm, help);
    }
    return norm;
  }
}

/*---------------------------------------------------------------------------*\
 *		Unendlich-Norm (Zeilensummennorm) einer Matrix berechnen     *
\*---------------------------------------------------------------------------*/
TValue		MatrixNormI(
PMatrix		A)
{
  TCount	m = MatrixRows(A);
  TIndex	i;
  TValue	norm, help;

  if (A->def->norm)
    return MatrixNorm(A, 'I');
  else
  {
    m	 = MatrixRows(A);
    norm = ZERO;
    for (i=1 ; i<=m ; i++)
    {
      help = MatrixNormRow(A, i);
      norm = MAX(norm, help);
    }
    return norm;
  }
}

/*---------------------------------------------------------------------------*\
 *		Frobenius-Norm (Quadratsummennorm) einer Matrix berechnen    *
\*---------------------------------------------------------------------------*/
TValue		MatrixNormF(
PMatrix		A)
{
  TCount	m, n;
  TIndex	i, j;
  TValue	norm, help;

  if (A->def->norm)
    return MatrixNorm(A, 'F');
  else
  {
    m	 = MatrixRows(A);
    n	 = MatrixCols(A);
    norm = ZERO;
    for (i=1 ; i<=m ; i++)
      for (j=1 ; j<=n ; j++)
      {
	help  = MatrixGetVal(A, i, j);
	norm += help*help;
      }

    return SQRT(norm);
  }
}

/*---------------------------------------------------------------------------*\
 *		1-Norm einer Matrix-Zeile berechnen			     *
\*---------------------------------------------------------------------------*/
TValue		MatrixNormRow(
PMatrix		A,
TIndex		i)
{
  TCount	n = MatrixCols(A);
  TIndex	j;
  TValue	norm;

  norm = ZERO;
  for (j=1 ; j<=n ; j++)
    norm += FABS(MatrixGetVal(A,i,j));

  return norm;
}

/*---------------------------------------------------------------------------*\
 *		1-Norm einer Matrix-Spalte berechnen			     *
\*---------------------------------------------------------------------------*/
TValue		MatrixNormCol(
PMatrix		A,
TIndex		j)
{
  TCount	m = MatrixRows(A);
  TIndex	i;
  TValue	norm;

  norm = ZERO;
  for (i=1 ; i<=m ; i++)
    norm += FABS(MatrixGetVal(A,i,j));

  return norm;
}

/*---------------------------------------------------------------------------*\
 *		Matrix-Zeile  als Vektor				     *
\*---------------------------------------------------------------------------*/
PVector		MatrixGetRow(
PMatrix		A,
TIndex		i,
PVector		v)
{
  TCount	n = MatrixCols(A);
  TIndex	j;

  if (!VectorValid(v))
    v = VectorNew(n);

  for (j=1 ; j<=n ; j++)
    VectorSetVal(v, j, MatrixGetVal(A, i, j));

  return v;
}

/*---------------------------------------------------------------------------*\
 *		Matrix-Spalte als Vektor				     *
\*---------------------------------------------------------------------------*/
PVector		MatrixGetCol(
PMatrix		A,
TIndex		j,
PVector		v)
{
  TCount	m = MatrixRows(A);
  TIndex	i;

  if (!VectorValid(v))
    v = VectorNew(m);

  for (i=1 ; i<=m ; i++)
    VectorSetVal(v, i, MatrixGetVal(A, i, j));

  return v;
}

/*---------------------------------------------------------------------------*\
 *		Matrix-Zeile  mit Skalar multiplizieren			     *
\*---------------------------------------------------------------------------*/
void		MatrixMltRow(
PMatrix		A,
TIndex		i,
TValue		s)
{
  TCount	n;
  TIndex	j;

  if (A->def->mltRow)
    A->def->mltRow(A->data, i, s);
  else
  {
    n = MatrixCols(A);
    for (j=1 ; j<=n ; j++)
      MatrixMltVal(A, i, j, s);
  }
}

/*---------------------------------------------------------------------------*\
 *		Matrix-Spalte mit Skalar multiplizieren			     *
\*---------------------------------------------------------------------------*/
void		MatrixMltCol(
PMatrix		A,
TIndex		j,
TValue		s)
{
  TCount	m;
  TIndex	i;

  if (A->def->mltCol)
    A->def->mltCol(A->data, j, s);
  else
  {
    m = MatrixRows(A);
    for (i=1 ; i<=m ; i++)
      MatrixMltVal(A, i, j, s);
  }
}

/*---------------------------------------------------------------------------*\
 *		Matrix von rechts mit Diagonalmatrix skalieren (Spaltenskal.)*
\*---------------------------------------------------------------------------*/
void		MatrixMltD(
PMatrix		A,
PVector		D,
TBool		inverse)
{
  TCount	n = MatrixCols(A);
  TIndex	j;

  Assert((D->n == n), ("Dimension muss uebereinstimmen"));

  if (A->def->mltD)
    A->def->mltD(A->data, D, inverse);
  else
  {
    if (!inverse)
      for (j=1 ; j<=n ; j++)
	MatrixMltCol(A, j,	 VectorGetVal(D, j));
    else
      for (j=1 ; j<=n ; j++)
	MatrixMltCol(A, j, 1.0 / VectorGetVal(D, j));
  }
}

/*---------------------------------------------------------------------------*\
 *		Matrix von links mit Diagonalmatrix skalieren (Zeilenskal.)  *
\*---------------------------------------------------------------------------*/
void		MatrixDMlt(
PVector		D,
PMatrix		A,
TBool		inverse)
{
  TCount	m = MatrixRows(A);
  TIndex	i;

  Assert((D->n == m), ("Dimension muss uebereinstimmen"));

  if (A->def->dMlt)
    A->def->dMlt(D, A->data, inverse);
  else
  {
    if (!inverse)
      for (i=1 ; i<=m ; i++)
	MatrixMltRow(A, i,	 VectorGetVal(D, i));
    else
      for (i=1 ; i<=m ; i++)
	MatrixMltRow(A, i, 1.0 / VectorGetVal(D, i));
  }
}

/*---------------------------------------------------------------------------*\
 *		Matrix Equilibrierung berechnen (Zeilen-/Spalten-Skalierung) *
\*---------------------------------------------------------------------------*/
TBool		MatrixEquil(
PMatrix		A,
PVector        *Sr,
PVector        *Sc,
TValue	       *rowcnd,
TValue	       *colcnd,
TValue	       *amax)
{
  /*
   * vgl. LAPACK-Routinen DGEEQU, DGBEQU, DPOEQU
   */

  TCount	m = MatrixRows(A);
  TCount	n = MatrixCols(A);

  *Sr = VectorResize(*Sr, m);
  *Sc = VectorResize(*Sc, n);

  if (A->def->equil == NULL)
  {
    TIndex	i, j;

    Warning(("MatrixEquil: Methode %s.equil fehlt", A->def->name));

    for (i=1 ; i<=m ; i++)
      VectorSetVal(*Sr, i, 1.0);

    for (j=1 ; j<=n ; j++)
      VectorSetVal(*Sc, j, 1.0);

    *rowcnd = *colcnd = *amax = 1.0;

    return TRUE;
  }
  else
    return A->def->equil(A->data, Sr, Sc, rowcnd, colcnd, amax);
}

/*---------------------------------------------------------------------------*\
 *		Matrix Equilibrierung durchfuehren (Zeilen-/Spalten-Skal.)   *
\*---------------------------------------------------------------------------*/
void		MatrixScale(
PMatrix		A,
PVector		Sr,
PVector		Sc,
TValue		rowcnd,
TValue		colcnd,
TValue		amax,
char	       *equed)
{
  /*
   * vgl. LAPACK-Routinen DLAQGE, DLAQGB, DLAQPO
   */

  if (A->def->scale == NULL)
  {
    Warning(("MatrixScale: Methode %s.scale fehlt", A->def->name));
    *equed = 'N';
  }
  else
    A->def->scale(A->data, Sr, Sc, rowcnd, colcnd, amax, equed);
}

/*---------------------------------------------------------------------------*\
 *		Matrix kopieren R=A					     *
\*---------------------------------------------------------------------------*/
PMatrix		MatrixCopy(
PMatrix		A,
PMatrix		R)
{
  Assert((MatrixValid(A)), ("MatrixCopy: A muss definiert sein"));

  MemENTER(MEM_Matrix);

  if (!MatrixValid(R))
  {
    AllocNew(R, TMatrix, 1);
    R->def = A->def;
  }

  Assert((MatrixType(R) == MatrixType(A)),
	 ("MatrixCopy: R muss gleichen Typ haben wie A"));

  R->data = MatrixCOPY(A, R);

  MemLEAVE();

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Matrix-Addition R=A+B					     *
\*---------------------------------------------------------------------------*/
PMatrix		MatrixAdd(
PMatrix		A,
PMatrix		B,
PMatrix		R)
{
  Assert((MatrixValid(A) && MatrixValid(B)),
	 ("MatrixAdd: A und B muessen definiert sein"));

  Assert((MatrixType(A) == MatrixType(B)),
	 ("MatrixAdd: A und B muessen gleichen Typ haben"));

  MemENTER(MEM_Matrix);

  if (!MatrixValid(R))
  {
    AllocNew(R, TMatrix, 1);
    R->def = A->def;
  }

  Assert((MatrixType(R) == MatrixType(B)),
	 ("MatrixAdd: R muss gleichen Typ haben wie A und B"));

  R->data = MatrixADD(A, B, R);

  MemLEAVE();

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Matrix-Subtraktion R=A-B				     *
\*---------------------------------------------------------------------------*/
PMatrix		MatrixSub(
PMatrix		A,
PMatrix		B,
PMatrix		R)
{
  Assert((MatrixValid(A) && MatrixValid(B)),
	 ("MatrixSub: A und B muessen definiert sein"));

  Assert((MatrixType(A) == MatrixType(B)),
	 ("MatrixSub: A und B muessen gleichen Typ haben"));

  MemENTER(MEM_Matrix);

  if (!MatrixValid(R))
  {
    AllocNew(R, TMatrix, 1);
    R->def = A->def;
  }

  Assert((MatrixType(R) == MatrixType(B)),
	 ("MatrixSub: R muss gleichen Typ haben wie A und B"));

  R->data = MatrixSUB(A, B, R);

  MemLEAVE();

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Matrix-Multiplikation R=A*B				     *
\*---------------------------------------------------------------------------*/
PMatrix		MatrixMlt(
PMatrix		A,
PMatrix		B,
PMatrix		R)
{
  Assert((MatrixValid(A) && MatrixValid(B)),
	 ("MatrixMlt: A und B muessen definiert sein"));

  Assert((MatrixType(A) == MatrixType(B)),
	 ("MatrixMlt: A und B muessen gleichen Typ haben"));

  MemENTER(MEM_Matrix);

  if (!MatrixValid(R))
  {
    AllocNew(R, TMatrix, 1);
    R->def = A->def;
  }

  Assert((MatrixType(R) == MatrixType(B)),
	 ("MatrixMlt: R muss gleichen Typ haben wie A und B"));

  R->data = MatrixMLT(A, B, R);

  MemLEAVE();

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Matrix-Addition mit Skalar-Multiplikation R=a*A+b*B	     *
\*---------------------------------------------------------------------------*/
PMatrix		MatrixAddMltS2(
PMatrix		A,
TValue		alpha,
PMatrix		B,
TValue		beta,
PMatrix		R)
{
  Assert((MatrixValid(A) && MatrixValid(B)),
	 ("MatrixAdd: A und B muessen definiert sein"));

  Assert((MatrixType(A) == MatrixType(B)),
	 ("MatrixAdd: A und B muessen gleichen Typ haben"));

  MemENTER(MEM_Matrix);

  if (!MatrixValid(R))
  {
    AllocNew(R, TMatrix, 1);
    R->def = A->def;
  }

  Assert((MatrixType(R) == MatrixType(B)),
	 ("MatrixAdd: R muss gleichen Typ haben wie A und B"));

  if (alpha == 0.0 && beta == 0.0)
    MatrixZero(R);
  else if (alpha == 0.0)
    R = MatrixCopy(B, R);
  else if (beta == 0.0)
    R = MatrixCopy(A, R);
  else
    R->data = MatrixADDMLTS2(A, alpha, B, beta, R);

  MemLEAVE();

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Matrix in anderes Format konvertieren			     *
\*---------------------------------------------------------------------------*/
PMatrix		MatrixConvert(
PMatrix		A,
TMatrixType	to,
PMatrix		R)
{
  TCount	m, n;
  TIndex	i, j;
  TValue	value;

  MemENTER(MEM_Matrix);

  Assert((MatrixValid(A)), ("MatrixConvert: A muss definiert sein"));

  /*___ Zielmatrix anlegen __________________________________________________*/

  if (MatrixValid(R) && MatrixType(R) != to)
    MatrixFree(R);

  /*___ Groesse bestimmen ___________________________________________________*/

  m = MatrixRows(A);
  n = MatrixCols(A);

  /*=========================================================================*\
   *	LNK-Format nach CSR-Format konvertieren?			     *
  \*=========================================================================*/

#ifdef	MA_USE_SPARSKIT

  if	  (MatrixType(A) == MT_LNK && to == MT_CSR)
  {
    logical	values = TRUE;
    integer    *iwork  = NULL;

    R = MatrixResize(R, to, m, n, 0, A->data.lnk->nz);

    /*___ Konvertieren LNK --> CSR (Routine aus SPARSKIT2) __________________*/

    LNKCSR(&A->data.lnk->n,
	    A->data.lnk->a,
	    A->data.lnk->jcol,
	    A->data.lnk->istart,
	    A->data.lnk->link,
	    R->data.csr->a,
	    R->data.csr->ja,
	    R->data.csr->ia);

    /*___ Zeilenenden auch updaten __________________________________________*/

    MemCopy( R->data.csr->ia + 1,
	     R->data.csr->ka,
	     R->data.csr->n  * sizeof(integer));
    R->data.csr->nz = R->data.csr->max_nz;

    /*___ Spalten innerhalb der Zeilen sortieren (SPARSKIT2) ________________*/

    AllocNew(iwork, integer, MAX(n+1, 2*R->data.csr->nz));
    CSORT(&R->data.csr->n,
	   R->data.csr->a,
	   R->data.csr->ja,
	   R->data.csr->ia,
	   iwork,
	   &values);
    Free(iwork);
  }

  /*=========================================================================*\
   *	CSR-Format nach LNK-Format konvertieren?			     *
  \*=========================================================================*/

  else if (MatrixType(A) == MT_CSR && to == MT_LNK)
  {
    R = MatrixResize(R, to, m, n, 0, A->data.csr->nz);

    /*___ Alle Arrays kopieren ______________________________________________*/

    MemCopy(A->data.csr->a,
	    R->data.lnk->a,
	    A->data.csr->nz * sizeof(doublereal));
    MemCopy(A->data.csr->ia,
	    R->data.lnk->istart,
	    A->data.csr->n  * sizeof(integer));
    MemCopy(A->data.csr->ja,
	    R->data.lnk->jcol,
	    A->data.csr->nz * sizeof(integer));

    /*___ Konvertieren CSR --> LNK (Routine aus SPARSKIT2) __________________*/

    CSRLNK(&R->data.lnk->n,
	    R->data.lnk->a,
	    R->data.lnk->jcol,
	    R->data.lnk->istart,
	    R->data.lnk->link);
    R->data.lnk->nz = R->data.lnk->max_nz;
  }

  /*=========================================================================*\
   *	Ansonsten elementweise kopieren					     *
  \*=========================================================================*/
  else

#endif	/* MA_USE_SPARSKIT */

  {
    R = MatrixResize(R, to, m, n, 0, 0);

    MatrixZero(R);
    for (i=1 ; i<=m ; i++)
      for (j=1 ; j<=n ; j++)
	if ((value = MatrixGetVal(A, i, j)) != ZERO)
	  MatrixSetVal(R, i, j, value);

    MatrixCompact(R);
  }

  MemLEAVE();

  return R;
}

/*---------------------------------------------------------------------------*\
 *		Matrix auf Symmetrie ueberpruefen			     *
\*---------------------------------------------------------------------------*/
TBool		MatrixIsSym(
PMatrix		A)
{
  TIndex	i, j, m, n;
  TBool		sym;
  TValue	aij, aji, denom;

  m   = MatrixRows(A);
  n   = MatrixCols(A);
  sym = (m == n);
  for (i=1 ; sym && i<=n ; i++)
    for (j=1 ; sym && j<=n ; j++)
    {
      aij   = MatrixGetVal(A, i, j);
      aji   = MatrixGetVal(A, j, i);
      denom = MAX(aij, MAX(FABS(aji), 1E-15));
      sym   = sym && (FABS(aij - aji) / denom <= 1E-8);
    }

  return sym;
}

/*---------------------------------------------------------------------------*\
 *		Parameter-Defaults setzen				     *
\*---------------------------------------------------------------------------*/
void		MatrixDefaults(
PMatrixParams	param)
{
  Assert((param != NULL), ("Parameter muessen gegeben sein"));

  param->matrix    = MT_Banded;
  param->estcon    = FALSE;
  param->scale	   = TRUE;
#ifdef	MA_USE_SPARSKIT
  param->reltol    = 0.0;
  param->abstol    = 1E-8;
  param->steps_max = 100;
  param->precond   = PC_ILUK2;
  param->solver    = SL_GMRES;
  param->krylov    = 15;
  param->fillin    = 1.5;
  param->droptol   = 1e-4;
  param->permtol   = 1e-2;
  param->preauto   = TRUE;
  param->premin    = 20;
  param->premax    = 50;
#endif	/* MA_USE_SPARSKIT */
}

/*---------------------------------------------------------------------------*\
 *		Matrix faktorisieren bzw. Vorkonditionierung berechnen	     *
\*---------------------------------------------------------------------------*/
TBool		MatrixFactor(
PMatrixParams	param,
PFactorData	data,
PMatrix        *A)
{
  TBool		ok;
  TValue	rowcnd, colcnd, amax;
  char		equed;
  char		norm = '1';
  TValue	Anorm;
  TValue	Acond;

  MemENTER(MEM_Matrix);

  /*=========================================================================*\
   * 1. Skalierung mittels Diagonalmatrizen Sr,Sc (Equilibrierung)	     *
  \*=========================================================================*/

  if (param->scale)
  {
    if (MatrixEquil(*A, &data->Sr, &data->Sc, &rowcnd, &colcnd, &amax))
    {
      MatrixScale(  *A,  data->Sr,  data->Sc,  rowcnd,	colcnd,  amax, &equed);

      /*
       * In 'equed' wird zurueckgegeben, welche Skalierung durchgefuehrt wurde:
       * 'N': keine Skalierung
       * 'R': Zeilen-Skalierung
       * 'C': Spalten-Skalierung
       * 'B': Zeilen- und Spalten-Skalierung
       */

      data->scalr = (equed == 'B' || equed == 'R');	/* Zeilen-Skalierung */
      data->scalc = (equed == 'B' || equed == 'C');	/* Spalten-Skalierung*/
    }
    else
    {
      Error(("MatrixFactor: Fehler in MatrixEquil"));
      data->scalr = data->scalc = FALSE;
    }
  }

  /*=========================================================================*\
   * 2. Iterative Loeser						     *
  \*=========================================================================*/

#ifdef	MA_USE_SPARSKIT

  if (param->matrix >= MT_CSR)
  {
    data->permr = data->permc = FALSE;
    data->Pr	= data->Pc    = NULL;
    ok = MatrixIterPrecond(A, param->precond,
	    		      param->fillin,
			      param->droptol,
			      param->permtol);
  }

  /*=========================================================================*\
   * 3. Direkte Loeser							     *
  \*=========================================================================*/

  else

#endif	/* MA_USE_SPARSKIT */

  {
    if (param->estcon && (*A)->def->estconLU)
    {
      Anorm = MatrixNorm1(*A);
      ok    = MatrixFactorLU(*A, data);
      if (ok)
      {
	Acond = MatrixEstconLU(*A, data, norm, Anorm);
	Message(("Inverse Konditionszahl (1-Norm): %10.3e", Acond));
      }
    }
    else
      ok = MatrixFactorLU(*A, data);

    if (ok)
      data->fact = TRUE;
  }

  MemLEAVE();

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Lineares System loesen (Voraussetzung: MatrixFactor)	     *
\*---------------------------------------------------------------------------*/
TBool		MatrixSolve(
PMatrixParams	param,
PFactorData	data,
PMatrix		A,
PVector		b,
PVector        *x,
TMatrixInfo    *info)
{
  static TBool	change_krylov = FALSE;
  TBool		ok;
  TCount	steps;
  PMatrix	B;

  MemENTER(MEM_Matrix);

  /*=========================================================================*\
   * 1. Skalierung der rechten Seite bei Zeilen-Skalierung		     *
  \*=========================================================================*/

  /*
   * Das skalierte System lautet: Sr*A*Sc*y = Sr*b  mit  y=Sc^-1*x
   */

  if (param->scale && data->scalr)
    VectorScale(data->Sr, b, b);

  /*=========================================================================*\
   * 2. Iterative Loeser						     *
  \*=========================================================================*/

#ifdef	MA_USE_SPARSKIT

  if (param->matrix >= MT_CSR)
  {
    ok = MatrixIterSolve(A, b, x,
			 param->solver, param->krylov,
			 param->reltol, param->abstol,
			 param->steps_max, &steps);

    /*___ Bei preauto: Krylovraum-Dimension bei GMRES/FOM mitregeln _________*/

    if (param->preauto)
      change_krylov = change_krylov
		   && (param->solver == SL_GMRES || param->solver == SL_FOM);

    if (ok)
    {
      *info = MI_Ok;

      /*___ Automatische Regelung der ILUK-Vorkonditionierung (Fill-In) _____*/

      if (param->preauto)
      {
	/*___ Gute Konvergenz _______________________________________________*/

	if (steps <= param->premin)
	{
	  if (!change_krylov && param->krylov > 15)
	  {
	    param->krylov--;
	    Message(("MatrixIterSolve: Gute Konvergenz (steps=%d)",
		      steps));
	    Message(("==> Verringere Krylovraum-Dimension (krylov=%d)",
		      param->krylov));
	    change_krylov = TRUE;
	  }
	  else if (param->precond > PC_ILUK1)
	  {
	    param->precond--;
	    Message(("MatrixIterSolve: Gute Konvergenz (steps=%d)",
		      steps));
	    Message(("==> Verringere Fill-In (precond=%s%d)",
		      precondName_[PC_ILUK0], param->precond - PC_ILUK0));
	    change_krylov = FALSE;
	  }
	}

	/*___ Schlechte Konvergenz __________________________________________*/

	else if (steps >= param->premax)
	{
	  if (change_krylov && param->krylov < 60)
	  {
	    param->krylov++;
	    Message(("MatrixIterSolve: Schlechte Konvergenz (steps=%d)",
		      steps));
	    Message(("==> Erhoehe Krylovraum-Dimension (krylov=%d)",
		      param->krylov));
	    change_krylov = FALSE;
	  }
	  else if (param->precond >= PC_ILUK0 && param->precond < PC_Max-1)
	  {
	    param->precond++;
	    Message(("MatrixIterSolve: Schlechte Konvergenz (steps=%d)",
		      steps));
	    Message(("==> Erhoehe Fill-In (precond=%s%d)",
		      precondName_[PC_ILUK0], param->precond - PC_ILUK0));
	    change_krylov = TRUE;
	  }
	}
      }
    }
    else				/* Fehler im iterativen Loeser	     */
    {
      if (steps >= param->steps_max)
      {
	*info = MI_TooManySteps;

	if (param->preauto)
	{
	  if (change_krylov && param->krylov < 60)
	  {
	    param->krylov++;
	    Message(("MatrixIterSolve: Keine Konvergenz (steps=%d >= %d)",
		      steps, param->steps_max));
	    Message(("==> Erhoehe Krylovraum-Dimension (krylov=%d)",
		      param->krylov));
	    change_krylov = FALSE;
	    ok = TRUE;
	  }
	  else if (param->precond >= PC_ILUK0 && param->precond < PC_Max-1)
	  {
	    param->precond++;
	    Message(("MatrixIterSolve: Keine Konvergenz (steps=%d >= %d)",
		      steps, param->steps_max));
	    Message(("==> Erhoehe Fill-In (precond=%s%d)",
		      precondName_[PC_ILUK0], param->precond - PC_ILUK0));
	    change_krylov = TRUE;
	    B = A;
            ok = MatrixIterPrecond(&B, param->precond,
	    		               param->fillin,
				       param->droptol,
				       param->permtol);
	    if (A != B)
	      Fatal(("INTERNER FEHLER"));
	  }
	}

	/*___ Schrittzahl ueberschritten: Nochmal versuchen! ________________*/

	ok = ok && MatrixIterSolve(A, b, x,
				   param->solver, param->krylov,
				   param->reltol, param->abstol,
				   param->steps_max, &steps);

	if (!ok)
	{
	  if (steps >= param->steps_max)
	    *info = MI_TooManySteps;
	  else
	    *info = MI_Breakdown;
	}
      }
      else
	*info = MI_Breakdown;
    }
  }

  /*=========================================================================*\
   * 3. Direkte Loeser							     *
  \*=========================================================================*/

  else

#endif	/* MA_USE_SPARSKIT */

  {
    ok = MatrixSolveLU(A, data, b, x);
    if (!ok)
      *info = MI_Breakdown;
  }

  /*=========================================================================*\
   * 4. Skalierung der Loesung bei Spalten-Skalierung			     *
  \*=========================================================================*/

  /*
   * Das skalierte System lautet: Sr*A*Sc*y = Sr*b  mit  y=Sc^-1*x
   *
   * Da vom Loeser y ausgerechnet wurde, erhaelt man die Loesung des
   * urspruenglichen Systems A*x=b (bzw. Sr*A*x=Sr*b) zu: x=Sc*y
   */

  if (param->scale && data->scalc)
    VectorScale(data->Sc, *x, *x);

  MemLEAVE();

  return ok;
}

/*______________________________ End of File ________________________________*/
