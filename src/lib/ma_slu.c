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
 *	Module:		MatrixSuperLU
 *	Description:	Matrix methods for sparse matrices
 *			(NC format of library SuperLU)
 *
 *	File name:	$RCSfile: ma_slu.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_slu.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2002/04/25 08:02:09 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_slu.c,v $
 * Revision 4.1  2002/04/25 08:02:09  ammann
 * In Struktur TMatrixDef Name fuer FMaNew von new nach newmat geaendert;
 * sonst Probleme mit C++ Compiler (UG-Schnittstelle)
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:58:06  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/07/03 18:42:42  ellsiepe
 * Neues Modul Matrix/SuperLU zur Verwendung des SuperLU-Loesers (sparse LU)
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: ma_slu.c,v 4.1 2002/04/25 08:02:09 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "matrix.h"
#include "memory.h"
#include "error.h"

#ifdef	MA_USE_SUPERLU

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*
 * Kurzbeschreibung SuperLU/NC-Format
 * (siehe auch Handbuch zu SuperLU, S. 7f. und /usr/local/include/superlu.h):
 *

typedef struct {
	Stype_t Stype;	* Storage type: interprets the storage structure
			  pointed to by *Store. *
	Dtype_t Dtype;	* Data type. *
	Mtype_t Mtype;	* Matrix type: describes the mathematical property of
			  the matrix. *
	int  nrow;	* number of rows *
	int  ncol;	* number of columns *
	void *Store;	* pointer to the actual storage of the matrix *
} SuperMatrix;

 * Stype == NC (Also known as Harwell-Boeing sparse matrix format (CCS)) *
typedef struct {
    int  nnz;	   * number of nonzeros in the matrix *
    void *nzval;   * pointer to array of nonzero values, packed by column *
    int  *rowind;  * pointer to array of row indices of the nonzeros *
    int  *colptr;  * pointer to array of beginning of columns in nzval[]
		     and rowind[]  *
		   * Note:
		     Zero-based indexing is used;
		     colptr[] has ncol+1 entries, the last one pointing
			 beyond the last column, so that colptr[ncol] = nnz. *
} NCformat;

 *
 *
 */

#define InLearn(A)		(A.slu && A.slu->jl)

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

STATIC( void,		FreeSuperMatrix,	(SuperMatrix *));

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
void		FreeSuperMatrix(
SuperMatrix    *A)
{
  if (A->Store != NULL)
  {
    switch (A->Stype)
    {
      case NCP: Destroy_CompCol_Permuted(A); break;
      case NC : Destroy_CompCol_Matrix	(A); break;
      case SC : Destroy_SuperNode_Matrix(A); break;
      case DN : Destroy_Dense_Matrix	(A); break;
      default :
	Fatal(("FreeSuperMatrix: Typ %d unbekannt", A->Stype));
      break;
    }
  }
}

/*===========================================================================*/
/*
 * File name:		sp_ienv.c
 * History:		Modified from lapack routine ILAENV
 */
int
sp_ienv(int ispec)
{
/*
    Purpose
    =======

    sp_ienv() is inquired to choose machine-dependent parameters for the
    local environment. See ISPEC for a description of the parameters.

    This version provides a set of parameters which should give good,
    but not optimal, performance on many of the currently available
    computers.	Users are encouraged to modify this subroutine to set
    the tuning parameters for their particular machine using the option
    and problem size information in the arguments.

    Arguments
    =========

    ISPEC   (input) int
	    Specifies the parameter to be returned as the value of SP_IENV.
	    = 1: the panel size w; a panel consists of w consecutive
		 columns of matrix A in the process of Gaussian elimination.
		 The best value depends on machine's cache characters.
	    = 2: the relaxation parameter relax; if the number of
		 nodes (columns) in a subtree of the elimination tree is less
		 than relax, this subtree is considered as one supernode,
		 regardless of the their row structures.
	    = 3: the maximum size for a supernode;
	    = 4: the minimum row dimension for 2-D blocking to be used;
	    = 5: the minimum column dimension for 2-D blocking to be used;
	    = 6: the estimated fills factor for L and U, compared with A;

   (SP_IENV) (output) int
	    >= 0: the value of the parameter specified by ISPEC
	    < 0:  if SP_IENV = -k, the k-th argument had an illegal value.

    =====================================================================
*/
    int i;

#if	defined(sgi)
    switch (ispec) {
	case 1: return (8);
	case 2: return (5);
	case 3: return (100);
	case 4: return (400);
	case 5: return (50);
	case 6: return (20);
    }
#elif	defined(linux)
    switch (ispec) {
	case 1: return (8);
	case 2: return (5);
	case 3: return (100);
	case 4: return (400);
	case 5: return (40);
	case 6: return (20);
    }
#else
    switch (ispec) {
	case 1: return (8);
	case 2: return (5);
	case 3: return (100);
	case 4: return (200);
	case 5: return (40);
	case 6: return (20);
    }
#endif

    /* Invalid value for ISPEC */
    i = 1;
    xerbla_("sp_ienv", &i);
    return 0;

} /* sp_ienv_ */
/*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Methoden fuer Matrix-Typ MT_SuperLU (vgl. MT_CSR)	     *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
static
TBool		Valid(
TMatrixData	A)
{
  return (A.slu && A.slu->A.Store);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	New(
TCount		m,
TCount		n)
{
  TMatrixData	A;
  NCformat     *Astore;
  TIndex	j;

  AllocNew(A.slu, TMatrixSuperLU, 1);
  A.slu->A.Stype  = NC;			/* Storage type: column-wise NC      */
  A.slu->A.Dtype  = _D;			/* Data type: double		     */
  A.slu->A.Mtype  = GE;			/* Mathematical type: general	     */
  A.slu->A.nrow   = m;
  A.slu->A.ncol   = n;

  AllocNew(Astore, NCformat, 1);
  A.slu->A.Store  = Astore;

  Astore->nnz	  = 0;			/* Matrix A ungueltig		     */
  Astore->nzval   = NULL;
  Astore->rowind  = NULL;
  Astore->colptr  = NULL;

  A.slu->AC.Store = NULL;		/* Matrizen AC, L und U ungueltig    */
  A.slu->L.Store  = NULL;
  A.slu->U.Store  = NULL;

  A.slu->etree	  = NULL;		/* Noch kein  Eliminations-Baum      */

  AllocNew(A.slu->jl, TCount, n);	/* Hilfs-Arrays fuer Learn anlegen   */
  AllocNew(A.slu->il, PIndex, n);

  for (j=0 ; j<n ; j++)
  {
    A.slu->jl[j] = 0;			/* Alle Spalten sind leer	     */
    A.slu->il[j] = NULL;
  }

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		Learn(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  TCount       *jl;
  TIndex      **il;
  TCount	len;
  TIndex	l, m, r;
  TIndex	ipos;

  i--;					/* 0-basierte Indizes!		     */
  j--;

  Assert((A.slu),
	 ("Learn: Matrix ist nicht definiert"));

  Assert((InLearn(A)),
	 ("Learn: Matrix ist schon definiert"));

  jl  = A.slu->jl;
  il  = A.slu->il;
  len = jl[j];

  /*___ Spalte leer? Dann Zeile eintragen. __________________________________*/

  if (len == 0)
  {
    jl[j]++;
    AllocNew(il[j], TIndex, jl[j]);
    il[j][0] = i;
  }
  else
  {
    /*___ Sonst Zeile suchen (binaere Suche) ________________________________*/

    l = 0;
    r = len;
    while (l < r)
    {
      m = (l+r)/2;
      if (il[j][m] < i)
	l = m+1;
      else
	r = m;
    }

    /*___ Zeile nicht gefunden? Dann Zeile eintragen. _______________________*/

    if (l >= len || il[j][l] != i)
    {
      /*___ Speicher fuer Zeilennummer ______________________________________*/

      jl[j]++;
      Allocate(il[j], TIndex, jl[j]);

      /*___ Nummern dahinter nach rechts verschieben ________________________*/

      for (ipos=len ; ipos>l ; ipos--)
	il[j][ipos] = il[j][ipos-1];

      /*___ Neue Zeilennummer eintragen _____________________________________*/

      il[j][l] = i;
    }
  }
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Alloc(
TMatrixData	A)
{
  TCount	m, n;
  TCount       *jl;
  TIndex      **il;
  NCformat     *Astore;
  TCount	nnz;
  double       *nzval;
  int	       *rowind;
  int	       *colptr;
  TIndex	j, ipos;
  TCount	len;

  Assert((A.slu && A.slu->A.Store && !((NCformat *)A.slu->A.Store)->nzval),
	 ("Alloc: Matrix ist schon allokiert"));

  Assert((InLearn(A) && A.slu->il[0]),
	 ("Alloc: Matrix ungueltig oder Learn nicht ausgefuehrt"));

  /*___ Matrix-Elemente zaehlen _____________________________________________*/

  m  = A.slu->A.nrow;
  n  = A.slu->A.ncol;
  jl = A.slu->jl;
  il = A.slu->il;

  nnz = 0;
  for (j=0 ; j<n ; j++)
    nnz += jl[j];

  Message(("Anzahl Matrixelemente insgesamt : %d", nnz));

  /*___ Speicher allokieren und in Datenstruktur NCformat einhaengen ________*/

  AllocNew(nzval , double, nnz);
  AllocNew(rowind, int	 , nnz);
  AllocNew(colptr, int	 , n+1);

  Message(("Speicherplatz der SuperLU-Matrix: %d",
	   nnz * (sizeof(double)+sizeof(int)) + (n+1)*sizeof(int)));

  Debug(("SuperLU-Matrix mit m=%d, n=%d und Groesse %d", m, n, nnz));

  Astore	 = (NCformat *)A.slu->A.Store;
  Astore->nnz	 = nnz;
  Astore->nzval  = nzval;
  Astore->rowind = rowind;
  Astore->colptr = colptr;

  /*___ Struktur initialisieren _____________________________________________*/

  colptr[0] = 0;			/* Spaltenanfaenge setzen	     */
  for (j=1 ; j<n ; j++)
    colptr[j] = colptr[j-1] + jl[j-1];
  colptr[n] = nnz;

  for (j=0 ; j<n ; j++)			/* Zeilennummern kopieren	     */
  {
    len = jl[j];
    for (ipos=0 ; ipos<len ; ipos++)
    {
      Assert((ipos<len-1 ? (il[j][ipos] < il[j][ipos+1]) : TRUE),
	     ("Alloc: Interner Fehler"));
      rowind[colptr[j]+ipos] = il[j][ipos];
    }
  }

  /*___ Hilfs-Arrays il und jl wieder freigeben _____________________________*/

  for (j=0 ; j<n ; j++)
    Free(A.slu->il[j]);

  Free(A.slu->il);
  Free(A.slu->jl);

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
  Fatal(("Resize nicht implementiert"));

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		DoFree(
TMatrixData	A)
{
  NCformat     *Astore;
  TIndex	j;
  TCount	m;
  TCount	n;

  if (InLearn(A))
  {
    m = A.slu->A.nrow;
    n = A.slu->A.ncol;
    for (j=0 ; j<n ; j++)
      Free(A.slu->il[j]);

    Free(A.slu->il);
    Free(A.slu->jl);
    Free(A.slu);
  }
  else if (A.slu != NULL)
  {
    Free(A.slu->etree);

    FreeSuperMatrix(&A.slu->U);
    FreeSuperMatrix(&A.slu->L);
    FreeSuperMatrix(&A.slu->AC);

    Astore = (NCformat *)A.slu->A.Store;

    Free(Astore->colptr);
    Free(Astore->rowind);
    Free(Astore->nzval);
    Free(Astore);
    Free(A.slu);
  }
}

/*---------------------------------------------------------------------------*/
static
TCount		Rows(
TMatrixData	A)
{
  return A.slu->A.nrow;
}

/*---------------------------------------------------------------------------*/
static
TCount		Cols(
TMatrixData	A)
{
  return A.slu->A.ncol;
}

/*---------------------------------------------------------------------------*/
static
void		Zero(
TMatrixData	A)
{
  TIndex	k = ((NCformat *)A.slu->A.Store)->nnz;
  TValue       *a = ((NCformat *)A.slu->A.Store)->nzval;

  while (k--)
    *a++ = 0.0;
}

/*---------------------------------------------------------------------------*/
static
void		Ident(
TMatrixData	A)
{
  TCount	m = A.slu->A.nrow;
  TCount	n = A.slu->A.ncol;
  TIndex	i;

  if (m != n)
  {
    n = MIN(m, n);
    Error(("Ident: Einheitsmatrix muss quadratisch sein!"));
  }

  Zero(A);
  for (i=1 ; i<=n ; i++)
    SetVal(A, i, i, 1.0);
}

/*---------------------------------------------------------------------------*/
static
void		Compact(
TMatrixData	A)
{
  /*
   * Hier ist nichts zu tun!
   */
}

/*---------------------------------------------------------------------------*/
static
PValue		GetPtr(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  NCformat     *Astore = (NCformat *)A.slu->A.Store;
  double       *nzval  = Astore->nzval;
  int	       *rowind = Astore->rowind;
  int	       *colptr = Astore->colptr;
  TIndex	start, end, l, r, m, pos;

  i--;					/* 0-basierte Indizes		     */
  j--;

  start = colptr[j  ];			/* Anfang der Spalte in rowind/nzval */
  end	= colptr[j+1] - 1;		/* Ende   der Spalte in rowind/nzval */

  Assert((start <= end), ("INTERNER FEHLER"));

  /*___ Triviale Faelle sofort behandeln ____________________________________*/

  if (i < rowind[start] || i > rowind[end])
    return NULL;

  /*___ Binaere Suche nach Index i im Bereich rowind[start]..rowind[end] ____*/

  l = start; r = end;
  while (l < r)
  {
    m = (l+r)/2;
    if (rowind[m] < i)
      l = m+1;
    else
      r = m;
  }

  pos = l;

  /*
   * Ergebnis der binaeren Suche:
   * Es gilt die Invariante i<=rowind[pos] oder pos=end,
   * d.h. im Fall, dass der Index i nicht gefunden wurde, zeigt pos auf die
   * Position RECHTS NEBEN der Stelle, an der eingefuegt werden muesste.
   */

  /*___ Index gefunden? Dann Zeiger zurueckgeben, sonst NULL. _______________*/

  if (rowind[pos] == i)
    return &nzval[pos];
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
  PValue	ptr;

  if ((ptr = GetPtr(A, i, j)) == NULL)
    return 0.0;
  else
    return *ptr;
}

/*---------------------------------------------------------------------------*/
static
void		SetVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  PValue	ptr;

  if ((ptr = GetPtr(A, i, j)) == NULL)
    Error(("SetVal: Zugriff auf nicht vorhandene Position (%d,%d)", i, j));
  else
    *ptr = val;
}

/*---------------------------------------------------------------------------*/
static
void		AddVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  PValue	ptr;

  if ((ptr = GetPtr(A, i, j)) == NULL)
    Error(("AddVal: Zugriff auf nicht vorhandene Position (%d,%d)", i, j));
  else
    *ptr += val;
}

/*---------------------------------------------------------------------------*/
static
void		MltVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  PValue	ptr;

  if ((ptr = GetPtr(A, i, j)) == NULL)
    Error(("MltVal: Zugriff auf nicht vorhandene Position (%d,%d)", i, j));
  else
    *ptr *= val;
}

/*---------------------------------------------------------------------------*/
static
void		MltS(
TMatrixData	A,
TValue		s)
{
  TIndex	k = ((NCformat *)A.slu->A.Store)->nnz;
  TValue       *a = ((NCformat *)A.slu->A.Store)->nzval;

  while (k--)
    *a++ *= s;
}

/*---------------------------------------------------------------------------*/
static
void		MltRow(
TMatrixData	A,
TIndex		i,
TValue		s)
{
  TCount	n;
  TIndex	j;
  PValue	ptr;

  n = Cols(A);
  for (j=1 ; j<=n ; j++)
    if ((ptr = GetPtr(A, i, j)) != NULL)
      *ptr *= s;
}

/*---------------------------------------------------------------------------*/
static
void		MltCol(
TMatrixData	A,
TIndex		j,
TValue		s)
{
  double       *nzval  = ((NCformat *)A.slu->A.Store)->nzval;
  int	       *colptr = ((NCformat *)A.slu->A.Store)->colptr;
  TIndex	pos, start, end;

  j--;					/* 0-basierte Indizes		     */

  start = colptr[j  ];
  end	= colptr[j+1] - 1;

  for (pos=start ; pos<=end ; pos++)
    nzval[pos] *= s;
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

  dgsequ(&A.slu->A, (*Sr)->ve, (*Sc)->ve, rowcnd, colcnd, amax, &info);

  if (info != 0)
    Error(("dgsequ: info=%d", info));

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
  dlaqgs(&A.slu->A, Sr->ve, Sc->ve, rowcnd, colcnd, amax, equed);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Copy(
TMatrixData	A,
TMatrixData	R)
{
  TCount	m = A.slu->A.nrow;
  TCount	n = A.slu->A.ncol;
  TCount	nnz;
  TIndex	j;
  NCformat     *Astore;
  NCformat     *Rstore;

  /*___ Matrix R freigeben und gleich neu anlegen ___________________________*/

  if (R.slu != NULL && R.slu->A.Store != NULL)
    DoFree(R);

  R = New(m, n);

  /*___ Hilfs-Arrays il und jl wieder freigeben _____________________________*/

  for (j=0 ; j<n ; j++)
    Free(R.slu->il[j]);

  Free(R.slu->il);
  Free(R.slu->jl);

  /*___ Daten kopieren ______________________________________________________*/

  Astore = (NCformat *)A.slu->A.Store;
  Rstore = (NCformat *)R.slu->A.Store;

  nnz	 = Rstore->nnz = Astore->nnz;

  AllocNew(Rstore->nzval , double, nnz);
  AllocNew(Rstore->rowind, int	 , nnz);
  AllocNew(Rstore->colptr, int	 , n+1);

  MemCopy(Astore->nzval , Rstore->nzval , sizeof(double));
  MemCopy(Astore->rowind, Rstore->rowind, sizeof(int));
  MemCopy(Astore->colptr, Rstore->colptr, sizeof(int));

  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Add(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  Warning(("Add: Nicht implementiert"));
  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Sub(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  Warning(("Sub: Nicht implementiert"));
  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Mlt(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  Warning(("Mlt: Nicht implementiert"));
  return R;
}

/*---------------------------------------------------------------------------*/
static
PVector		MltV(
TMatrixData	A,
PVector		x,
PVector		r)
{
  Warning(("MltV: nicht implementiert"));

  r = VectorResize(r, Rows(A));

  return r;
}

/*---------------------------------------------------------------------------*/
static
PVector		VMlt(
PVector		x,
TMatrixData	A,
PVector		r)
{
  Warning(("VMlt: nicht implementiert"));

  r = VectorResize(r, Cols(A));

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
  SuperMatrix  *Asuper, *Bsuper, *Rsuper;
  NCformat     *Astore, *Bstore, *Rstore;
  TCount	count;
  TValue       *a, *b, *r;
  TIndex	pos;

  Asuper = &A.slu->A;
  Bsuper = &B.slu->A;
  Rsuper = &R.slu->A;
  Astore = (NCformat *)Asuper->Store;
  Bstore = (NCformat *)Bsuper->Store;
  Rstore = (NCformat *)Rsuper->Store;

  Assert((Asuper->nrow==Bsuper->nrow), ("AddMltS2: A und B haben versch. m"));
  Assert((Asuper->ncol==Bsuper->ncol), ("AddMltS2: A und B haben versch. n"));
  Assert((Astore->nnz ==Bstore->nnz ), ("AddMltS2: A und B haben versch. nz"));
  Assert((Asuper->nrow==Rsuper->nrow), ("AddMltS2: A und R haben versch. m"));
  Assert((Asuper->ncol==Rsuper->ncol), ("AddMltS2: A und R haben versch. n"));
  Assert((Astore->nnz ==Rstore->nnz ), ("AddMltS2: A und R haben versch. nz"));

  count = Astore->nnz;
  a	= Astore->nzval;
  b	= Bstore->nzval;
  r	= Rstore->nzval;

  for (pos=0 ; pos<count ; pos++)
    r[pos] = alpha * a[pos] + beta * b[pos];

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
  static char  *permc_name[] = {"Keine", "MMD fuer A'*A", "MMD fuer A'+A" };
  int		permc_spec	  = 1;		/* 0=no, 1=MMD A'*A, 2= A'+A */
  double	diag_pivot_thresh = 1.0;
  double	drop_tol	  = 0.0;
  int		panel_size	  = sp_ienv(1);
  int		relax		  = sp_ienv(2);
  char		refact		  = d->fact ? 'Y' : 'N';
  int		info;
  TCount	n;
  TIndex	j;
  mem_usage_t	mem_usage;

  Message(("LU-Faktorisierung (SuperLU) ..."));

  StatInit(panel_size, relax);			/* wird von dgstrf erwartet! */

  /*___ Erste Faktorisierung? Dann Initialisierungen durchfuehren! __________*/

  if (refact == 'N')
  {
    /*___ Spalten-Permutation berechnen ("Multiple Minimum Degree Ordering") */

    n	     = Cols(A);
    d->perm0 = TRUE;				/* 0-basierte Indizierung    */
    d->permc = TRUE;				/* Spalten-Permutation vorh. */
    d->Pc    = PermutResize(d->Pc, n);

/* !!! Standard-Permutation:
    for (j=0 ; j<n ; j++)
      A.slu->perm_c[j] = j;
!!! */
    /* !!! get_perm_c gibt eine Meldung aus - ABSCHALTEN! */
    Warning(("Berechne Spalten-Permutation: %s", permc_name[permc_spec]));
    get_perm_c(permc_spec, &A.slu->A, d->Pc->pe);

    /*___ Eliminations-Baum berechnen (etree) und Sp.Perm. ausf. --> AC _____*/

    Allocate(A.slu->etree, int, Cols(A));
    sp_preorder(&refact, &A.slu->A, d->Pc->pe, A.slu->etree , &A.slu->AC);
  }

  /*___ Faktorisierung Pr*A*Pc = L*U berechnen ______________________________*/

  d->permr = TRUE;				/* Zeilen-Permutation vorh.  */
  d->Pr    = PermutResize(d->Pr, Rows(A));

  dgstrf(&refact, &A.slu->AC, diag_pivot_thresh,
	 drop_tol, relax, panel_size, A.slu->etree,
	 NULL, 0, d->Pr->pe, d->Pc->pe,
	 &A.slu->L, &A.slu->U, &info);

  if (refact == 'N')
  {
    Message(("Anzahl Matrixelemente in  Matrix A: %d",
	     ((NCformat *)A.slu->A.Store)->nnz));
    Message(("Anzahl Matrixelemente im  Faktor L: %d",
	     ((SCformat *)A.slu->L.Store)->nnz));
    Message(("Anzahl Matrixelemente im  Faktor U: %d",
	     ((NCformat *)A.slu->U.Store)->nnz));
    Message(("Anzahl Matrixelemente der Faktoren: %d",
	     ((SCformat *)A.slu->L.Store)->nnz +
	     ((NCformat *)A.slu->U.Store)->nnz));

    dQuerySpace(&A.slu->L, &A.slu->U, panel_size, &mem_usage);

    Message(("L\\U %.3f MB, %.3f MB gesamt, %d Erweiterungen",
	     mem_usage.for_lu/1048576.0, mem_usage.total_needed/1048576.0,
	     mem_usage.expansions));
  }

  /*___ Ergebnis pruefen ____________________________________________________*/

  if (info < 0)
    Error(("FactorLU: Argument %d von dgstrf ungueltig", -info));

  if (info > 0)
    if (info <= Cols(A))
      Warning(("FactorLU: U ist singulaer, Spalte %d", info));
    else
      Error(("FactorLU: Fehler bei Speicher-Allokierung in dgstrf"));

  StatFree();

  return (info == 0);
}

/*---------------------------------------------------------------------------*/
static
TBool		SolveLU(
TMatrixData	A,
PFactorData	d,
PVector		b,
PVector        *x)
{
  char		trans = 'N';
  int		info;
  SuperMatrix	B;
  DNformat     *Bstore;

  Message(("LU-Loesung (SuperLU) ..."));

  /*___ Rechte Seite in Loesungsvektor kopieren _____________________________*/

  *x = VectorCopy(b, *x);

  /*___ Rechte Seite fuer dgstrs vorbereiten (Matrix B im Format DN) ________*/

  B.Stype = DN;
  B.Dtype = _D;
  B.Mtype = GE;
  B.nrow  = (*x)->n;
  B.ncol  = 1;
  AllocNew(Bstore, DNformat, 1);
  B.Store = Bstore;
  Bstore->lda	= (*x)->n;
  Bstore->nzval = (*x)->ve;

  /*___ System loesen _______________________________________________________*/

  dgstrs(&trans, &A.slu->L, &A.slu->U,
	 d->Pr->pe, d->Pc->pe, &B, &info);

  /*___ Rechte Seite wieder freigeben _______________________________________*/

  Free(Bstore);

  /*___ Ergebnis pruefen ____________________________________________________*/

  if (info < 0)
    Error(("SolveLU: Argument %d von dgstrs ungueltig", -info));

  return (info == 0);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
void		SuperLUInit()
{
  TMatrixType	type	    = MT_SuperLU;

  strcpy(matrixDef_[type].name, "SuperLU");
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

  matrixDef_[type].factorCH = FactorCH;
  matrixDef_[type].solveCH  = SolveCH;
  matrixDef_[type].factorLU = FactorLU;
  matrixDef_[type].solveLU  = SolveLU;
}

#endif	/* MA_USE_SUPERLU */

/*______________________________ End of File ________________________________*/
