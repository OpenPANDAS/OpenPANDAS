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
 *	Module:		MatrixCSR
 *	Description:	Matrix methods for sparse matrices
 *			(Compressed Sparse Row format of library SPARSKIT2)
 *
 *	File name:	$RCSfile: ma_csr.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_csr.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2002/04/25 08:02:09 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_csr.c,v $
 * Revision 4.1  2002/04/25 08:02:09  ammann
 * In Struktur TMatrixDef Name fuer FMaNew von new nach newmat geaendert;
 * sonst Probleme mit C++ Compiler (UG-Schnittstelle)
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/02/19 16:57:59  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/06/04 15:10:01  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.1  1998/02/17 09:53:38  ellsiepe
 * Heuristik zur Wahl der Vorkonditionierung bei iterativen Loesern; Bug-Fixes
 *
 * Revision 3.0  1997/08/27 16:51:39  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/08/27  16:49:24  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.2  1997/08/26  15:45:34  ellsiepe
 * Speicherung der Daten fuer die Vorkonditionierung in den CSR-Daten
 * (bisher: statische Variable in Modul Matrix; Fehler bei Adaptivitaet!)
 *
 * Revision 2.1  1997/08/13  11:00:53  ellsiepe
 * Neue Methode AddMltS2 (R = alpha A + beta B)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.8  1996/11/26  09:25:04  ellsiepe
 * Methoden FactorXX und SolveXX geben Status zurueck (TBool)
 *
 * Revision 1.7  1996/11/12  18:24:54  ellsiepe
 * Neue Matrix-Methoden MltRow/MltCol (wichtig bei Diagonalskalierung!)
 *
 * Revision 1.6  1996/07/30  20:49:53  ellsiepe
 * Bug-Fix: Falsche Indizierung von ka[..] in Alloc()
 *
 * Revision 1.5  1996/07/30  16:54:47  ellsiepe
 * Kommentare / TABs
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 *
 * Revision 1.4  1996/03/28  20:34:55  ellsiepe
 * IBM mag keine underscores bei externen Funktionen
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/05  15:42:09  ellsiepe
 * Index- und Grenzenfehler in der Funktion Insert behoben
 *
 * Revision 1.1  1996/02/15  21:21:15  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: ma_csr.c,v 4.1 2002/04/25 08:02:09 ammann Exp $";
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
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#ifdef	AIX

#define		AMUB		amub
#define		AMUX		amux
#define		ATMUX		atmux
#define		APLSB		aplsb
#define		APLB1		aplb1
#define		DLAMCH		dlamch

#else

#define		AMUB		amub_
#define		AMUX		amux_
#define		ATMUX		atmux_
#define		APLSB		aplsb_
#define		APLB1		aplb1_
#define		DLAMCH		dlamch_

#endif

EXTERN( double, DLAMCH, (char *));

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*
 * Kurzbeschreibung CSR-Format (siehe auch Anleitung zu SPARSKIT2, S. 5):
 *
 * n		- Anzahl Zeilen bzw. Spalten
 * nz		- Anzahl Elemente != 0
 * max_nz	- Anzahl Elemente != 0,       fuer die Speicher allokiert ist
 * ia[1..n+1]	- Array  mit Zeilenanfaengen (Position in ja und a)
 *		  (in ia[n+1] steht der Zeilenanfang fuer eine gedachte
 *		   (n+1)-te Zeile, also das Zeilenende der n-ten Zeile + 1)
 * ja[1..nz]	- Array  mit Spaltenindizes
 *  a[1..nz]	- Array  mit Matrix-Elementen
 *
 * Zugriff auf Matrix-Element (i,j):
 *
 *  row_start = ia[i]
 *  row_end   = ia[i+1] - 1
 *
 *  Suche j in ja[row_start]..ja[row_end] ==> Position k in ja
 *  Falls gefunden (d.h. ja[k] == j):
 *    Matrix-Element ist  a[k]
 *  Sonst
 *    Matrix-Element ist  0
 *
 * Zugriffe auf Arrays und Indizes in Arrays werden so behandelt, dass die
 * FORTRAN-Zaehlung (beginnend bei 1) benutzt wird!
 *
 */

#define GetRowStart(A,i)		(A.csr->ia[(i  )-1])
#define SetRowStart(A,i,start)		(A.csr->ia[(i  )-1] = (start))
#define GetRowMax(A,i)			(A.csr->ka[(i  )-1])
#define GetColIndex(A,pos)		(A.csr->ja[(pos)-1])
#define SetColIndex(A,pos,j)		(A.csr->ja[(pos)-1] = (j))

#define GetColValue(A,pos)		(A.csr->a[(pos)-1])
#define SetColValue(A,pos,val)		(A.csr->a[(pos)-1]  = (val))
#define AddColValue(A,pos,val)		(A.csr->a[(pos)-1] += (val))
#define MltColValue(A,pos,val)		(A.csr->a[(pos)-1] *= (val))

#define InLearn(A)			(A.csr && A.csr->il && !A.csr->a)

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
  integer	n      = A.csr->n;
  integer      *ia     = A.csr->ia - 1;
  integer      *ja     = A.csr->ja - 1;
  integer      *ka     = A.csr->ka - 1;
  doublereal   *a      = A.csr->a  - 1;
  integer	start  = ia[i  ];
  integer	max    = ka[i  ]-1;
  integer	end    = ia[i+1]-1;
  integer	l, m, r;
  integer	di, di_max, ii, k, kk;
  TBool		found;

  /*___ Sonderfall: Bisher kein Element in der Zeile? _______________________*/

  if (max < start)
  {
    k = start;

    Assert((k <= end), ("Insert: interner Fehler"));

    if (!insert)				/* Nicht einf"ugen?          */
      ja[k] = 0;				/* Dann ung"ultig markieren! */
    else
    {						/* Sonst:		     */
      A.csr->nz++;				/*   1 Element mehr in Matrix*/
      ka[i]++;					/*   1 Element mehr in Zeile */
      ja[k] = j;				/*   Index speichern	     */
       a[k] = 0.0;				/*   Element ist 0.0	     */
    }

    return k;
  }

  /*___ Wenn kein Einfuegen erwuenscht, triviale Faelle sofort behandeln ____*/

  if (!insert)
  {
    if (j < ja[start])
      return start;

    if (j > ja[max])
      return max;
  }

  /*___ Binaere Suche nach Index j im Bereich ja[start]..ja[max] ==> k ______*/

  l = start; r = max;
  while (l < r)
  {
    m = (l+r)/2;
    if (ja[m] < j)
      l = m+1;
    else
      r = m;
  }

  k = l;

/*
 * Ergebnis der binaeren Suche: Es gilt die Invariante j<=ja[k] oder k=max,
 * d.h. im Fall, dass der Index j nicht gefunden wurde, zeigt k auf die
 * Position RECHTS NEBEN der Stelle, an der eingefuegt werden muss.
 *
 */

  /*___ Index gefunden oder kein Einfuegen erwuenscht? Dann fertig. _________*/

  if (!insert || ja[k] == j)
    return k;

  /*___ Es muss eingefuegt werden! Ist genug Speicher da? ___________________*/

  if (A.csr->nz == A.csr->max_nz)
  {
    A = Resize(A, A.csr->n, A.csr->n, 0, 2*A.csr->max_nz);
    return Insert(A, i, j, insert);
  }
  else	/* Falls Matrix kompaktifiziert war, letzte Zeile verlaengern! ______*/
  {
    ia[n+1] = A.csr->max_nz+1;
    A.csr->comp = FALSE;
  }

  /*___ Jetzt ist Speicher da. Erhoehe Zaehler der belegten Elemente. _______*/

  A.csr->nz++;

  /*___ Ist noch Platz in der Zeile? Dann in der Zeile einfuegen. ___________*/

  if (max < end)
  {
    /*___ Wenn wir links der Einfuegestelle stehen, eins nach rechts! _______*/
    if (ja[k] < j)
      k++;

    /*___ Verschiebe alle Elemente rechts von k um eins nach rechts _________*/
    for (kk=max+1 ; kk>k ; kk--)
    {
      ja[kk] = ja[kk-1];
       a[kk] =	a[kk-1];
    }

    /*___ Die Zeile hat ein Element mehr belegt. Fertig. ____________________*/
    ka[i]++;
    ja[k] = j;
     a[k] = 0.0;

    return k;
  }

  /*___ Sonst nach unten und oben eine Zeile suchen, die noch Platz hat. ____*/

  di_max = MAX(i-1, n-i);

#ifndef NEW_SPACE_AT_END
  di_max = MIN(di_max, 10);
#endif	/* NEW_SPACE_AT_END */

  found = FALSE;
  for (di=1 ; !found && di<=di_max ; di++)
  {
    /*__ Hat Zeile Nr. 'i-di' noch Platz (d.h. max+1 < end) _________________*/

    if (i-di>=1 && ka[i-di]+1 < ia[i-di+1])
    {
      /*___ Wenn wir rechts der Einfuegestelle stehen, eins nach links! _____*/

      if (j < ja[k])
	k--;

      /*___ Verschiebe alle Elemente links von k um eins nach links _________*/
      for (kk=ia[i-di+1]-1 ; kk<k ; kk++)
      {
	ja[kk] = ja[kk+1];
	 a[kk] =  a[kk+1];
      }

      /*___ Aktualisiere die Zeilenanfaenge/-enden fuer i-di+1..i ___________*/
      for (ii=i-di+1 ; ii<=i ; ii++)
      {
	ia[ii]--;
	ka[ii]--;
      }

      /*___ Die Zeile hat ein Element mehr belegt. Fertig. __________________*/
      ka[i]++;
      ja[k] = j;
       a[k] = 0.0;

      found = TRUE;
    }

    /*__ Hat Zeile Nr. 'i+di' noch Platz (d.h. max+1 < end) _________________*/

    else if (i+di<=n && ka[i+di]+1 < ia[i+di+1])
    {
      /*___ Wenn wir links der Einfuegestelle stehen, eins nach rechts! _____*/
      if (ja[k] < j)
	k++;

      /*___ Verschiebe alle Elemente rechts von k um eins nach rechts _______*/
      for (kk=ka[i+di] ; kk>k ; kk--)
      {
	ja[kk] = ja[kk-1];
	 a[kk] =  a[kk-1];
      }

      /*___ Aktualisiere die Zeilenanfaenge/-enden fuer i+1..i+di ___________*/
      for (ii=i+1 ; ii<=i+di ; ii++)
      {
	ia[ii]++;
	ka[ii]++;
      }

      /*___ Die Zeile hat ein Element mehr belegt. Fertig. __________________*/
      ka[i]++;
      ja[k] = j;
       a[k] = 0.0;

      found = TRUE;
    }
  }

#ifdef	NEW_SPACE_AT_END

  Assert((found == TRUE), ("Insert: Interner Fehler"));

  /*___ Zaehle Anzahl der Einfuegungen ______________________________________*/

  A.csr->n_ins++;

#else	/* NEW_SPACE_AT_END */

  if (found)
  {
    /*___ Zaehle Anzahl der Einfuegungen ____________________________________*/

    A.csr->n_ins++;
  }
  else
  {
    /*___ Wir haben in der Naehe keine Zeile mit freien Elementen ___________*/

    A.csr->nz--;
    A = Resize(A, A.csr->n, A.csr->n, 0, 2*A.csr->max_nz);
    k = Insert(A, i, j, insert);
  }

#endif	/* NEW_SPACE_AT_END */

  return k;
}

/*---------------------------------------------------------------------------*\
 *		Methoden fuer Matrix-Typ MT_CSR				     *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
static
TBool		Valid(
TMatrixData	A)
{
  return (A.csr && A.csr->a);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	New(
TCount		m,
TCount		n)
{
  TMatrixData	A;
  TIndex	i;

  Assert((m == n), ("New: Matrix muss quadratisch sein"));

  AllocNew(A.csr, TMatrixCSR, 1);
  A.csr->n	  = n;
  A.csr->nz	  = 0;
  A.csr->max_nz   = 0;
  A.csr->ia	  = NULL;		/* CSR-Arrays noch nicht anlegen     */
  A.csr->ja	  = NULL;
  A.csr->a	  = NULL;

  A.csr->ka	  = NULL;
  A.csr->n_ins	  = 0;
  A.csr->n_rsz	  = 0;
  A.csr->comp	  = FALSE;

  AllocNew(A.csr->il, TCount, n);	/* Hilfs-Arrays fuer Learn anlegen   */
  AllocNew(A.csr->jl, PIndex, n);

  for (i=0 ; i<n ; i++)
  {
    A.csr->il[i] = 0;			/* Alle Zeilen sind leer	     */
    A.csr->jl[i] = NULL;
  }

  A.csr->pre.alu  = NULL;		/* Vorkonditionierungs-Daten leer    */
  A.csr->pre.jlu  = NULL;
  A.csr->pre.ju   = NULL;
  A.csr->pre.iwk  = 0;
  A.csr->pre.perm = NULL;

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		Learn(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  TCount       *il;
  TIndex      **jl;
  TCount	len;
  TIndex	l, m, r;
  TIndex	jpos;

  Assert((A.csr),
	 ("Learn: Matrix ist nicht definiert"));

  Assert((InLearn(A)),
	 ("Learn: Matrix ist schon definiert"));

  il  = A.csr->il - 1;			/* Arrays sind jetzt 1-basiert	     */
  jl  = A.csr->jl - 1;
  len = il[i];

  /*___ Zeile leer? Dann Spalte eintragen. __________________________________*/

  if (len == 0)
  {
    il[i]++;
    AllocNew(jl[i], TIndex, il[i]);
    jl[i][0] = j;
  }
  else
  {
    /*___ Sonst Spalte suchen (binaere Suche) _______________________________*/

    l = 0;
    r = len;
    while (l < r)
    {
      m = (l+r)/2;
      if (jl[i][m] < j)
	l = m+1;
      else
	r = m;
    }

    /*___ Spalte nicht gefunden? Dann Spalte eintragen. _____________________*/

    if (l >= len || jl[i][l] != j)
    {
      /*___ Speicher fuer Spaltennummer _____________________________________*/

      il[i]++;
      Allocate(jl[i], TIndex, il[i]);

      /*___ Nummern dahinter nach rechts verschieben ________________________*/

      for (jpos=len ; jpos>l ; jpos--)
	jl[i][jpos] = jl[i][jpos-1];

      /*___ Neue Spaltennummer eintragen ____________________________________*/

      jl[i][l] = j;
    }
  }
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Alloc(
TMatrixData	A)
{
  integer      *ia;
  integer      *ja;
  integer      *ka;
  TCount       *il;
  TIndex      **jl;
  integer	n, nz;
  TIndex	i, jpos;
  TCount	len;

  Assert((A.csr && A.csr->a == NULL),
	 ("Alloc: Vergroessern mit Resize"));

  Assert((InLearn(A) && A.csr->jl[0]),
	 ("Alloc: Matrix ungueltig oder Learn nicht ausgefuehrt"));

  /*___ Matrix-Elemente zaehlen _____________________________________________*/

  n  = A.csr->n;
  il = A.csr->il - 1;			/* Arrays sind jetzt 1-basiert	     */
  jl = A.csr->jl - 1;

  nz = 0;
  for (i=1 ; i<=n ; i++)
    nz += il[i];

  /*___ Speicher allokieren _________________________________________________*/

  A.csr->nz	= nz;
  A.csr->max_nz = nz;
  A.csr->n_ins	= 0;
  A.csr->n_rsz	= 0;
  A.csr->comp	= TRUE;

  AllocNew(A.csr->ia, integer	, A.csr->n + 1 );
  AllocNew(A.csr->ja, integer	, A.csr->max_nz);
  AllocNew(A.csr->a,  doublereal, A.csr->max_nz);
  AllocNew(A.csr->ka, integer	, A.csr->n     );

  Debug(("CSR-Matrix hat Dimension %d und Groesse %d", n, nz));

  /*___ Struktur initialisieren _____________________________________________*/

  ia = A.csr->ia - 1;			/* Arrays sind jetzt 1-basiert	     */
  ja = A.csr->ja - 1;
  ka = A.csr->ka - 1;

  ia[1] = 1;				/* Zeilenanfaenge und -enden setzen  */
  for (i=2 ; i<=n ; i++)
    ia[i] = ka[i-1] = ia[i-1] + il[i-1];
  ia[n+1] = ka[n] = nz+1;

  for (i=1 ; i<=n ; i++)		/* Spaltennummern kopieren	     */
  {
    len = il[i];
    for (jpos=0 ; jpos<len ; jpos++)
    {
      Assert((jpos<len-1 ? (jl[i][jpos] < jl[i][jpos+1]) : TRUE),
	     ("Alloc: Interner Fehler"));
      ja[ia[i]+jpos] = jl[i][jpos];
    }
  }

  /*___ Hilfs-Arrays il und jl wieder freigeben _____________________________*/

  for (i=0 ; i<n ; i++)
    Free(A.csr->jl[i]);

  Free(A.csr->jl);
  Free(A.csr->il);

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
  integer      *ia;
  integer      *ja;
  integer      *ka;
  doublereal   *a;
  integer	nz;
  TIndex	i;

  Assert((m == n), ("Resize: Matrix muss quadratisch sein"));

  /*___ Lege Groesse sinnvoll fest __________________________________________*/

  max_elems = MAX(max_elems, n*max_rowlen);
  max_elems = MIN(max_elems, n*n);
  max_elems = MAX(max_elems, n);

  if (max_elems*(sizeof(integer)+sizeof(doublereal))
      + 2*n*sizeof(integer) > n*n*sizeof(doublereal))
  {
    Warning(("Resize: CSR-Matrix ist ineffizient"));
  }

  /*___ Pruefe, ob New/Learn/Alloc benutzt wurde ____________________________*/

  if (InLearn(A))
  {
    Warning(("Resize: Aufruf innerhalb New/Learn/Alloc"));
    DoFree(A);
    A.csr = NULL;
  }

  /*-------------------------------------------------------------------------*\
   *	A wird neu angelegt und initialisiert, falls noch nicht definiert    *
  \*-------------------------------------------------------------------------*/
  if (!Valid(A))
  {
    AllocNew(A.csr, TMatrixCSR, 1);

    A.csr->n	  = n;
    A.csr->max_nz = max_elems;
    AllocNew(A.csr->ia, integer   , A.csr->n + 1 );
    AllocNew(A.csr->ja, integer   , A.csr->max_nz);
    AllocNew(A.csr->a,	doublereal, A.csr->max_nz);

    AllocNew(A.csr->ka, integer   , A.csr->n	 );
    A.csr->n	 = n;
    A.csr->nz	 = 0;
    A.csr->n_ins = 0;
    A.csr->n_rsz = 0;
    A.csr->comp  = FALSE;

    ia = A.csr->ia - 1;
    ja = A.csr->ja - 1;
    ka = A.csr->ka - 1;
    nz = A.csr->max_nz;

    for (i=1 ; i<=n ; i++)
      ia[i] = ka[i] = nz*(i-1) / n + 1;
    ia[n+1] = nz+1;

    A.csr->pre.alu  = NULL;
    A.csr->pre.jlu  = NULL;
    A.csr->pre.ju   = NULL;
    A.csr->pre.iwk  = 0;
    A.csr->pre.perm = NULL;

    Debug(("CSR-Matrix hat Dimension %d und Groesse %d", n, max_elems));
  }

  /*-------------------------------------------------------------------------*\
   *	A wird evtl. vergroessert					     *
  \*-------------------------------------------------------------------------*/
  else
  {
    /*___ Dimension vergroessern? ___________________________________________*/

    if (n > A.csr->n)
    {
      Allocate(A.csr->ia, integer, n+1);
      Allocate(A.csr->ka, integer, n);

      ia = A.csr->ia - 1;
      ka = A.csr->ka - 1;

      for (i=A.csr->n+1 ; i<=n+1 ; i++)
	ia[i] = ka[i] = ia[A.csr->n+1];

      A.csr->n = n;

      Warning(("Resize: CSR-Matrix hat neue Dimension %d", n));
    }

    /*___ Dimension verkleinern? Dann Matrix wegwerfen und neu anlegen! _____*/

    else if (n < A.csr->n)
    {
      DoFree(A);
      A.csr = NULL;
      return Resize(A, m, n, max_rowlen, max_elems);
    }

    /*___ Vorkonditionierung auf jeden Fall freigeben _______________________*/

    Free(A.csr->pre.alu);
    Free(A.csr->pre.jlu);
    Free(A.csr->pre.ju);
    A.csr->pre.iwk = 0;
    PermutFree(A.csr->pre.perm);

    /*___ Arrays a,ja vergroessern? _________________________________________*/

    if (max_elems > A.csr->max_nz)
    {
#ifdef	NEW_SPACE_AT_END

      Allocate(A.csr->ja, integer   , max_elems);
      Allocate(A.csr->a,  doublereal, max_elems);

      /*___ Ordne neuen Platz einfach der letzten Zeile zu __________________*/

      ia[n+1] = max_elems+1;

#else	/* NEW_SPACE_AT_END */

      integer		*ja_new;
      doublereal	* a_new;
      integer		new_elems;
      integer		new_size;
      integer		next;
      integer		k, kk;
      integer		ia_old;
      integer		ka_old;

      AllocNew(ja_new, integer	 , max_elems);	ja_new--;
      AllocNew( a_new, doublereal, max_elems);	 a_new--;

      ia = A.csr->ia - 1;
      ka = A.csr->ka - 1;
      ja = A.csr->ja - 1;
       a = A.csr->a  - 1;

      /*___ Die Anzahl der neuen Elemente steht in new_elems ________________*/

      new_elems = max_elems - A.csr->max_nz;

      /*___ Verteile neuen Platz gleichmaessig auf die Zeilen _______________*/

      next = 1;
      for (i=1 ; i<=n ; i++)
      {
	/*___ Neuen Anfang und neues Ende bestimmen _________________________*/

	new_size = new_elems/n + (ia[i+1] - ia[i]);
	ia_old	 = ia[i];
	ka_old	 = ka[i];
	ia[i]	 = next;

	/*___ Daten umkopieren ______________________________________________*/

	for (k=ia_old, kk=next ; k<ka_old ; k++, kk++)
	{
	  ja_new[kk] = ja[k];
	   a_new[kk] =	a[k];
	}

	/*___ "Zeiger" weiterschalten _______________________________________*/

	ka[i] = kk;
	next += new_size;
      }
      Assert((next <= max_elems+1), ("Resize: Interner Fehler"));
      ia[n+1] = max_elems+1;

      /*___ Alte Felder freigeben und neue benutzen _________________________*/

      Free(A.csr->ja);
      Free(A.csr->a);

      A.csr->ja = ja_new + 1;
      A.csr->a	=  a_new + 1;

#endif	/* NEW_SPACE_AT_END */

      /*___ Neuen Platz merken; A wurde vergroessert! _______________________*/

      A.csr->comp   = FALSE;
      A.csr->max_nz = max_elems;
      A.csr->n_rsz++;

      Warning(("Resize: CSR-Matrix vergroessert um %d", new_elems));
    }
  }

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		DoFree(
TMatrixData	A)
{
  TIndex	i;
  TCount	n;

  if (InLearn(A))
  {
    n = A.csr->n;
    for (i=0 ; i<n ; i++)
      Free(A.csr->jl[i]);

    Free(A.csr->jl);
    Free(A.csr->il);
    Free(A.csr);
  }
  else if (A.csr != NULL)
  {
    Free(A.csr->pre.alu);
    Free(A.csr->pre.jlu);
    Free(A.csr->pre.ju);
    A.csr->pre.iwk = 0;
    PermutFree(A.csr->pre.perm);

    Free(A.csr->ia);
    Free(A.csr->ja);
    Free(A.csr->a);
    Free(A.csr->ka);
    Free(A.csr);
  }
}

/*---------------------------------------------------------------------------*/
static
TCount		Rows(
TMatrixData	A)
{
  return A.csr->n;
}

/*---------------------------------------------------------------------------*/
static
TCount		Cols(
TMatrixData	A)
{
  return A.csr->n;
}

/*---------------------------------------------------------------------------*/
static
void		Zero(
TMatrixData	A)
{
  TIndex	k = A.csr->max_nz;
  doublereal   *a = A.csr->a;

  while (k--)
    *a++ = 0.0;
}

/*---------------------------------------------------------------------------*/
static
void		Ident(
TMatrixData	A)
{
  TCount	n = A.csr->n;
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
  integer	n  = A.csr->n;
  integer      *ia = A.csr->ia - 1;
  integer      *ja = A.csr->ja - 1;
  integer      *ka = A.csr->ka - 1;
  doublereal   *a  = A.csr->a  - 1;
  integer	i, k, next, ia_old;

  if (!A.csr->comp)
  {
    next = 1;
    ia_old = ia[1];
    for (i=1 ; i<=n ; i++)
    {
      for (k=ia_old ; k<ka[i] ; k++)
      {
	ja[next] = ja[k];
	 a[next] =  a[k];
	next++;
      }

      ka[i  ] = ia[i  ] + (ka[i] - ia_old);
      ia_old  = ia[i+1];
      ia[i+1] = next;
    }
  }

  Assert((ia[n+1] == A.csr->nz+1), ("Compact: Interner Fehler"));

  A.csr->comp = TRUE;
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
  if (GetColIndex(A, k) == j)
    return &GetColValue(A, k);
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
  if (GetColIndex(A, k) == j)
    return GetColValue(A, k);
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
  if (GetColIndex(A, k) == j)
    MltColValue(A, k, val);
}

/*---------------------------------------------------------------------------*/
static
void		MltS(
TMatrixData	A,
TValue		s)
{
  TIndex	k = A.csr->max_nz;
  doublereal   *a = A.csr->a;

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
  integer      *ia = A.csr->ia - 1;
  doublereal   *a  = A.csr->a  - 1;
  TIndex	k, rs, re;

  rs = ia[i  ];
  re = ia[i+1] - 1;

  for (k=rs ; k<=re ; k++)
    a[k] *= s;
}

/*---------------------------------------------------------------------------*/
static
void		MltCol(
TMatrixData	A,
TIndex		j,
TValue		s)
{
  TCount	m;
  TIndex	i;

  m = Rows(A);
  for (i=1 ; i<=m ; i++)
    MltVal(A, i, j, s);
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
  integer      *ia = A.csr->ia - 1;
  doublereal   *a  = A.csr->a  - 1;
  integer	n  = A.csr->n;
  TValue	smlnum, bignum;
  TIndex	i, k, rs, re;
  TValue	aij, rmax, rcmin, rcmax, ri;
  int		info;

  /*
   * Zur Implementierung vgl. LAPACK-Routine DGEEQU
   */

  info = 0;

  /*___ Hole Maschinen-Konstanten ___________________________________________*/

  smlnum = DLAMCH( "Safe minimum" );
  bignum = ONE / smlnum;

  /*___ Berechne die Zeilen-Skalierungsfaktoren _____________________________*/

  rcmin = bignum;
  rcmax = 0.0;
  for (i=1 ; i<=n ; i++)
  {
    rs = ia[i  ];
    re = ia[i+1] - 1;

    rmax = 0.0;
    for (k=rs ; k<=re ; k++)
    {
      aij  = FABS(a[k]);
      rmax = MAX(rmax, aij);
    }

    VectorSetVal(*Sr, i, rmax);

    rcmin = MIN(rcmin, rmax);
    rcmax = MAX(rcmax, rmax);
  }
  *amax = rcmax;

  if (rcmin == ZERO)
  {
    info = 1;
    Error(("Matrix ist singulaer (Null-Zeile)"));
  }

  /*___ Invertiere die Zeilen-Skalierungsfaktoren ___________________________*/

  for (i=1 ; i<=n ; i++)
  {
    ri = ONE / MIN( MAX( VectorGetVal(*Sr,i), smlnum ), bignum );
    VectorSetVal(*Sr, i, ri);
  }

  /*___ Berechne die "Zeilen-Kondition" (rowcnd) ____________________________*/

  *rowcnd = MAX(rcmin, smlnum) / MIN(rcmax, bignum);

  /*___ Keine Spaltenskalierung: Setze "Spalten-Kondition" zu 1 _____________*/

  *colcnd = ONE;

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

#define THRESH	0.1

  integer	n = A.csr->n;
  TValue	small, large;
  TIndex	i;

  /*
   * Zur Implementierung vgl. LAPACK-Routine DLAQGE
   */

  /*___ Hole Maschinen-Konstanten ___________________________________________*/

  small = DLAMCH( "Safe minimum" ) / DLAMCH( "Precision" );
  large = ONE / small;

  /*___ Skalierung (hier: nur Zeilenskalierung!) ____________________________*/

  if (rowcnd >= THRESH && amax >= small && amax <= large)
    *equed = 'N';
  else
  {
    for (i=1 ; i<=n ; i++)
      MltRow(A, i, VectorGetVal(Sr, i));

    *equed = 'R';
  }
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Copy(
TMatrixData	A,
TMatrixData	R)
{
  TIndex	i, k, n, max, next;

  n = A.csr->n;
  R = Resize(R, n, n, 0, A.csr->nz);

  next = 1;
  for (i=1 ; i<=n ; i++)
  {
    SetRowStart(R, i, next);
    max = GetRowMax(A, i);
    for (k=GetRowStart(A, i) ; k<max ; k++)
    {
      SetColIndex(R, next, GetColIndex(A, k));
      SetColValue(R, next, GetColValue(A, k));
      next++;
    }
  }

  Assert((next == A.csr->nz+1), ("Copy: Interner Fehler"));

  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Add(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  integer	n = A.csr->n;
  integer	start, max, i, k;
  integer	job = 1;
  integer	ierr;

  /*___ 1.Fall: R=A _________________________________________________________*/

  if	  (R.csr == A.csr)
  {
    for (i=1 ; i<=n ; i++)
    {
      start = GetRowStart(B,i);
      max   = GetRowMax(B,i);
      for (k=start ; k<max ; k++)
	AddVal(R, i, GetColIndex(B,k), GetColValue(B,k));
    }
  }

  /*___ 2.Fall: R=B _________________________________________________________*/

  else if (R.csr == B.csr)
  {
    for (i=1 ; i<=n ; i++)
    {
      start = GetRowStart(A,i);
      max   = GetRowMax(A,i);
      for (k=start ; k<max ; k++)
	AddVal(R, i, GetColIndex(A,k), GetColValue(A,k));
    }
  }

  /*___ 3.Fall: R ist weder A noch B ________________________________________*/

  else
  {
    R = Resize(R, A.csr->n, A.csr->n, 0, A.csr->nz + B.csr->nz);

    Compact(A);
    Compact(B);

    APLB1(&A.csr->n, &A.csr->n, &job,
	  A.csr->a, A.csr->ja, A.csr->ia,
	  B.csr->a, B.csr->ja, B.csr->ia,
	  R.csr->a, R.csr->ja, R.csr->ia,
	  &R.csr->max_nz, &ierr);

    Assert((ierr == 0), ("Add: Fehler in APLB1 ierr=%d", ierr));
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
  integer	n = A.csr->n;
  integer	start, max, i, k;
  doublereal	sigma = -1.0;
  integer	ierr;

  /*___ 1.Fall: R=A _________________________________________________________*/

  if	  (R.csr == A.csr)
  {
    for (i=1 ; i<=n ; i++)
    {
      start = GetRowStart(B,i);
      max   = GetRowMax(B,i);
      for (k=start ; k<max ; k++)
	AddVal(R, i, GetColIndex(B,k), -1.0*GetColValue(B,k));
    }
  }

  /*___ 2.Fall: R=B _________________________________________________________*/

  else if (R.csr == B.csr)
  {
    MltS(B, -1.0);
    for (i=1 ; i<=n ; i++)
    {
      start = GetRowStart(A,i);
      max   = GetRowMax(A,i);
      for (k=start ; k<max ; k++)
	AddVal(R, i, GetColIndex(A,k), GetColValue(A,k));
    }
  }

  /*___ 3.Fall: R ist weder A noch B ________________________________________*/

  else
  {
    R = Resize(R, A.csr->n, A.csr->n, 0, A.csr->nz + B.csr->nz);

    Compact(A);
    Compact(B);

    APLSB(&A.csr->n, &A.csr->n,
	  A.csr->a, A.csr->ja, A.csr->ia, &sigma,
	  B.csr->a, B.csr->ja, B.csr->ia,
	  R.csr->a, R.csr->ja, R.csr->ia,
	  &R.csr->max_nz, &ierr);

    Assert((ierr == 0), ("Sub: Fehler in APLSB ierr=%d", ierr));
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
  integer	job = 1;
  integer	ierr;
  integer      *iw;

  Assert((A.csr != R.csr && B.csr != R.csr),
	 ("Mlt: R darf weder A noch B sein"));

  R = Resize(R, A.csr->n, A.csr->n, 0, A.csr->nz + B.csr->nz);

  Compact(A);
  Compact(B);

  AllocNew(iw, integer, A.csr->n);
  AMUB(&A.csr->n, &A.csr->n, &job,
	A.csr->a, A.csr->ja, A.csr->ia,
	B.csr->a, B.csr->ja, B.csr->ia,
	R.csr->a, R.csr->ja, R.csr->ia,
	&R.csr->max_nz, iw, &ierr);
  Free(iw);

  Assert((ierr == 0), ("Mlt: Fehler in amub_ ierr=%d", ierr));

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

  r = VectorResize(r, n);

  Compact(A);
  AMUX(&n, x->ve, r->ve, A.csr->a, A.csr->ja, A.csr->ia);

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

  r = VectorResize(r, n);

  Compact(A);
  ATMUX(&n, x->ve, r->ve, A.csr->a, A.csr->ja, A.csr->ia);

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

  Assert((A.csr->n  == B.csr->n ), ("AddMltS2: A und B haben versch. n"));
  Assert((A.csr->nz == B.csr->nz), ("AddMltS2: A und B haben versch. nz"));
  Assert((A.csr->n  == R.csr->n ), ("AddMltS2: A und R haben versch. n"));
  Assert((A.csr->nz == R.csr->nz), ("AddMltS2: A und R haben versch. nz"));

  count = A.csr->nz;
  a	= A.csr->a;
  b	= B.csr->a;
  r	= R.csr->a;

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
void		SparsCSRInit()
{
  TMatrixType	type	    = MT_CSR;

  strcpy(matrixDef_[type].name, "CSR");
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

#endif	/* MA_USE_SPARSKIT */

/*______________________________ End of File ________________________________*/
