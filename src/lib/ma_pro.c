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
 *	Module:		MatrixPRO
 *	Description:	FEAP Profile-Loeser (C-Wrapper)
 *
 *	File name:	$RCSfile: ma_pro.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_pro.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2002/04/25 08:02:09 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_pro.c,v $
 * Revision 4.1  2002/04/25 08:02:09  ammann
 * In Struktur TMatrixDef Name fuer FMaNew von new nach newmat geaendert;
 * sonst Probleme mit C++ Compiler (UG-Schnittstelle)
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.6  1999/02/19 16:58:06  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.5  1998/09/22 12:19:28  ellsiepe
 * Abfrage von Benutzer-Abbruch (Ctrl-C) innerhalb von DATRI/DASOL
 *
 * Revision 3.4  1998/09/11 14:47:32  ellsiepe
 * Startknoten bei Knoten-Renumerierung (ProfNodeRenumber) benutzerdefinierb.
 *
 * Revision 3.3  1998/07/10 11:33:51  ellsiepe
 * Ausganspunkt fuer Knoten-Renumerierung ist die globale Numerierung!
 *
 * Revision 3.2  1998/06/04 15:10:03  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.1  1998/02/27 14:16:35  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.0  1997/08/27 16:51:40  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.4  1997/08/27  16:49:25  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.3  1997/08/13  11:00:53  ellsiepe
 * Neue Methode AddMltS2 (R = alpha A + beta B)
 *
 * Revision 2.2  1997/05/09  18:02:17  ellsiepe
 * ProfNodeRenumber: Element-Nummern nicht verwenden (Adaptivitaet!)
 *
 * Revision 2.1  1997/05/09  16:27:12  ellsiepe
 * Flag PRO_DEBUG ersetzt durch EBUG_PRO
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.7  1997/04/01  16:04:48  ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.6  1997/01/16 11:11:58  ellsiepe
 * Debugging-Flag EBUG_PRO; datri/dasol/opnum als Macros (AIX!)
 *
 * Revision 1.5  1996/11/26  09:25:04  ellsiepe
 * Methoden FactorXX und SolveXX geben Status zurueck (TBool)
 *
 * Revision 1.4  1996/11/15  18:11:50  ellsiepe
 * Debug-Informationen kommen nur noch mit -DPRO_DEBUG
 *
 * Revision 1.3  1996/11/12  18:24:54  ellsiepe
 * Neue Matrix-Methoden MltRow/MltCol (wichtig bei Diagonalskalierung!)
 *
 * Revision 1.2  1996/11/06  18:41:20  ellsiepe
 * Anpassung an Aenderungen im Modul Mesh
 * Konsequente Verwendung der Macros aus dem Modul Mesh
 *
 * Revision 1.1  1996/07/31  12:07:04  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: ma_pro.c,v 4.1 2002/04/25 08:02:09 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "matrix.h"
#include "memory.h"
#include "error.h"

#include "ma_prf.h"
#include "util.h"
#include "mesh.h"

#ifdef	MA_USE_PROFILE

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#ifdef	AIX

#define DLAMCH		dlamch
#define DATRI		datri
#define DASOL		dasol
#define OPNUM		opnum

#else

#define DLAMCH		dlamch_
#define DATRI		datri_
#define DASOL		dasol_
#define OPNUM		opnum_

#endif

EXTERN( double, DLAMCH, (char *));

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*
 * FEAP-Speicherung der Profile-Matrizen:
 *
 * Besetzungsstruktur:
 *
 * [   *     *	   0	 *     0   ]
 * [   *     *	   *	 *     0   ]
 * [   0     *	   *	 *     *   ]
 * [   *     *	   *	 *     *   ]
 * [   0     0	   *	 *     *   ]
 *
 * Speicherung in den Arrays AL,AU und AD:
 *
 * [ AD(1) AU(1)   0   AU(3)   0   ]
 * [ AL(1) AD(2) AU(2) AU(4)   0   ]
 * [   0   AL(2) AD(3) AU(5) AU(6) ]
 * [ AL(3) AL(4) AL(5) AD(4) AU(7) ]
 * [   0     0	 AL(6) AL(7) AD(5) ]
 *
 * mit JD = (0, 1, 2, 5, 7)
 *
 * Also: In AD werden die Diagonalelemente gespeichert,
 *	 in AU das obere  Dreieck, jeweils die Spalten von oben nach unten,
 *	 in AL das untere Dreieck, jeweils die Zeilen von links nach rechts,
 *	 in JD stehen die Indizes der jeweils letzten Elemente der Spalten.
 *
 * WICHTIG: Die Besetzungsstruktur MUSS symmetrisch sein, d.h. es stehen
 *	 jeweils gleich viele Elemente in Spalte j wie in Zeile j.
 *
 */

/* !!!!!!	ACHTUNG: Symmetrischer Fall wird NICHT beachtet       !!!!!! */

#define InLearn(A)	(A.pro && A.pro->jd && !A.pro->ad)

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
 *		Methoden fuer Matrix-Typ MT_Profile			     *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
static
TBool		Valid(
TMatrixData	A)
{
  return (A.pro && A.pro->ad);
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	New(
TCount		m,
TCount		n)
{
  TMatrixData	A;
  TIndex       *jd;
  TIndex	i;

  Assert((m == n), ("New: Matrix muss quadratisch sein"));

  AllocNew(A.pro, TMatrixProfile, 1);	/* Speicher fuer Matrix-Daten	     */
  A.pro->n   = n;
  A.pro->al  = NULL;
  A.pro->au  = NULL;
  A.pro->ad  = NULL;
  A.pro->jd  = NULL;
  A.pro->sym = FALSE;

  AllocNew(A.pro->jd, TIndex, n);	/* Speicher fuer Spaltenhoehen	     */

  jd = A.pro->jd - 1;			/* Array ist jetzt 1-basiert	     */
  for (i=1 ; i<=n ; i++)		/* Alle Laengen loeschen	     */
    jd[i] = 0;

  return A;
}

/*---------------------------------------------------------------------------*/
static
void		Learn(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  TIndex       *jd;
  TCount	d;

  Assert((InLearn(A)), ("Learn: Ungueltiger Aufruf"));

  jd = A.pro->jd - 1;			/* Array ist jetzt 1-basiert	     */
  d  = j - i;				/* Abstand von der Diagonalen	     */

  if	  (d > 0)			/* rechtes oberes Dreieck?	     */
  {
    if (jd[j] < d)			/* Dann Spaltenhoehe evtl. updaten   */
      jd[j] = d;
  }
  else if (d < 0)			/* linkes unteres Dreieck?	     */
  {
    if (jd[i] < -d)			/* Dann Zeilenlaenge evtl. updaten   */
      jd[i] = -d;
  }
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Alloc(
TMatrixData	A)
{
  TCount	n, nd;
  TIndex       *jd;
  TIndex	j;

  Assert((InLearn(A)), ("Alloc: Ungueltiger Aufruf"));

  n  = A.pro->n;
  jd = A.pro->jd - 1;			/* Array ist jetzt 1-basiert	     */

  /*___ Matrix-Elemente zaehlen (nur Ausser-Diagonalelemente) _______________*/

  nd = 0;
  for (j=1 ; j<=n ; j++)
    nd += jd[j];

  A.pro->nd = nd;			/* Anzahl Elemente je Dreieck merken */

  Message(("Anzahl Matrixelemente im Profil: %d",   nd	   ));
  Message(("Anzahl Matrixelemente insgesamt: %d", 2*nd+n   ));
  Message(("Durchschnittliche  Spaltenhoehe: %d",  (nd+n)/n));

  /*___ Speicher allokieren _________________________________________________*/

  AllocNew(A.pro->al, TValue, 2*nd+n);
	   A.pro->au = A.pro->al + nd;
	   A.pro->ad = A.pro->au + nd;

  Message(("Speicherplatz der Profil-Matrix: %d",
	  (2*nd+n)*sizeof(TValue) + n*sizeof(TIndex)));

  /*___ Struktur aufbauen (Array JD) ________________________________________*/

  for (j=2 ; j<=n ; j++)
    jd[j] += jd[j-1];			/* Spaltenende ist Hoehe + Anfang    */

  Assert((jd[n] == nd), ("Alloc: Interner Fehler"));

#ifdef	EBUG_PRO
  for (j=1 ; j<=n ; j++)
    ErrorMessage("jd[%5d]=%5d\n", j, jd[j]);
#endif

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
  Warning(("Resize: nicht implementiert"));
  return A;
}

/*---------------------------------------------------------------------------*/
static
void		DoFree(
TMatrixData	A)
{
  if	  (Valid(A))
  {
    Free(A.pro->al);
	 A.pro->au = NULL;
	 A.pro->ad = NULL;
    Free(A.pro->jd);
    Free(A.pro);
  }
  else if (InLearn(A))
  {
    Free(A.pro->jd);
    Free(A.pro);
  }
}

/*---------------------------------------------------------------------------*/
static
TCount		Rows(
TMatrixData	A)
{
  return A.pro->n;
}

/*---------------------------------------------------------------------------*/
static
TCount		Cols(
TMatrixData	A)
{
  return A.pro->n;
}

/*---------------------------------------------------------------------------*/
static
void		Zero(
TMatrixData	A)
{
  TCount	n  = A.pro->n;
  TCount	nd = A.pro->jd[n-1];

  MemSet(A.pro->al, 0, nd*sizeof(TValue));
  MemSet(A.pro->au, 0, nd*sizeof(TValue));
  MemSet(A.pro->ad, 0, n *sizeof(TValue));
}

/*---------------------------------------------------------------------------*/
static
void		Ident(
TMatrixData	A)
{
  TCount	n  = A.pro->n;
  TValue       *ad = A.pro->ad - 1;
  TIndex	i;

  Zero(A);
  for (i=1 ; i<=n ; i++)
    ad[i] = 1.0;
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
  TCount	n  = A.pro->n;
  TValue       *al = A.pro->al - 1;
  TValue       *au = A.pro->au - 1;
  TValue       *ad = A.pro->ad - 1;
  TIndex       *jd = A.pro->jd - 1;

  if	  (i == j)			/* Diagonale?			     */
  {
    return &ad[i];			/* Rueckgabe: Diagonalelement	     */
  }
  else if (i <	j)			/* Oberes  Dreieck?		     */
  {
    TIndex	is, ie, jh, d;

    is = jd[j-1];				/* Spaltenanfang - 1	     */
    ie = jd[j  ];				/* Spaltenende		     */
    jh = ie-is;					/* Spaltenhoehe		     */
    d  = j -i;					/* Entfernung von Diagonale  */

    if (d > jh)					/* Zeilenindex ausserhalb?   */
      return NULL;
    else
      return &au[ie-d+1];		/* Rueckgabe: Element im oberen Dr.  */
  }
  else					/* Unteres Dreieck!		     */
  {
    TIndex	js, je, il, d;

    js = jd[i-1];				/* Zeilenanfang - 1	     */
    je = jd[i  ];				/* Zeilenende		     */
    il = je-js;					/* Zeilenlaenge		     */
    d  = i -j;					/* Entfernung von Diagonale  */

    if (d > il)					/* Spaltenindex ausserhalb?  */
      return NULL;
    else
      return &al[je-d+1];		/* Rueckgabe: Element im unteren Dr. */
  }
}

/*---------------------------------------------------------------------------*/
static
TValue		GetVal(
TMatrixData	A,
TIndex		i,
TIndex		j)
{
  TValue       *aij = GetPtr(A, i, j);

  if (aij == NULL)
    return 0.0;
  else
    return *aij;
}

/*---------------------------------------------------------------------------*/
static
void		SetVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  TValue       *aij = GetPtr(A, i, j);

  Assert((aij != NULL), ("Ungueltige Position i=%d, j=%d", i, j));

  *aij	= val;
}

/*---------------------------------------------------------------------------*/
static
void		AddVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  TValue       *aij = GetPtr(A, i, j);

  Assert((aij != NULL), ("Ungueltige Position i=%d, j=%d", i, j));

  *aij += val;
}

/*---------------------------------------------------------------------------*/
static
void		MltVal(
TMatrixData	A,
TIndex		i,
TIndex		j,
TValue		val)
{
  TValue       *aij = GetPtr(A, i, j);

  if (aij != NULL)
    *aij *= val;
}

/*---------------------------------------------------------------------------*/
static
void		MltS(
TMatrixData	A,
TValue		s)
{
  TCount	n  = A.pro->n;
  TValue       *al = A.pro->al - 1;
  TValue       *au = A.pro->au - 1;
  TValue       *ad = A.pro->ad - 1;
  TIndex       *jd = A.pro->jd - 1;
  TCount	nd = jd[n];
  TIndex	i, j;

  for (i=1 ; i<=n ; i++)		/* Diagonale multiplizieren	     */
    ad[i] *= s;

  for (j=1 ; j<=nd ; j++)		/* Ausserdiagonalelemente mult.      */
  {
    al[j] *= s;
    au[j] *= s;
  }
}

/*---------------------------------------------------------------------------*/
static
void		MltRow(
TMatrixData	A,
TIndex		i,
TValue		s)
{
  TCount	n  = A.pro->n;
  TValue       *al = A.pro->al - 1;
  TValue       *au = A.pro->au - 1;
  TValue       *ad = A.pro->ad - 1;
  TIndex       *jd = A.pro->jd - 1;
  TIndex	ix, is, ie, j, js, je;

  ad[i] *= s;				/* Diagonalelement multiplizieren    */

  if (i > 1)				/* linkes unteres Dreieck	     */
  {
    js = jd[i-1];			/* Zeilenanfang - 1		     */
    je = jd[i  ];			/* Zeilenende			     */

    for (ix=js+1 ; ix<=je ; ix++)	/* links zur Diagonalen mult.	     */
      al[ix] *= s;
  }

  if (i < n)				/* rechtes oberes Dreieck	     */
  {
    for (j=i+1 ; j<=n ; j++)		/* rechts der Diagonalen mult.	     */
    {
      is = jd[j-1];			/* Spaltenanfang - 1		     */
      ie = jd[j  ];			/* Spaltenende			     */
      ix = ie - (j-i) + 1;		/* Index im Array au		     */

      if (ix > is)
	au[ix] *= s;
    }
  }
}

/*---------------------------------------------------------------------------*/
static
void		MltCol(
TMatrixData	A,
TIndex		j,
TValue		s)
{
  TCount	n  = A.pro->n;
  TValue       *al = A.pro->al - 1;
  TValue       *au = A.pro->au - 1;
  TValue       *ad = A.pro->ad - 1;
  TIndex       *jd = A.pro->jd - 1;
  TIndex	ix, i, is, ie, js, je;

  ad[j] *= s;				/* Diagonalelement multiplizieren    */

  if (j > 1)				/* rechtes oberes Dreieck	     */
  {
    is = jd[j-1];			/* Spaltenanfang - 1		     */
    ie = jd[j  ];			/* Spaltenende			     */

    for (ix=is+1 ; ix<=ie ; ix++)	/* oberhalb der Diagonalen mult.     */
      au[ix] *= s;
  }

  if (j < n)				/* linkes unteres Dreieck	     */
  {
    for (i=j+1 ; i<=n ; i++)		/* unterhalb der Diagonalen mult.    */
    {
      js = jd[i-1];			/* Zeilenanfang - 1		     */
      je = jd[i  ];			/* Zeilenende			     */
      ix = je - (i-j) + 1;		/* Index im Array al		     */

      if (ix > js)
	al[ix] *= s;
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
  TCount	n  = A.pro->n;
  TValue       *al = A.pro->al - 1;
  TValue       *au = A.pro->au - 1;
  TValue       *ad = A.pro->ad - 1;
  TIndex       *jd = A.pro->jd - 1;
  TIndex	i, is, ie, j, js, je, k;
  TValue	smlnum, bignum;
  TValue	aij, rcmin, rcmax, ri, cj;
  int		info;

  /*
   * Zur Implementierung vgl. LAPACK-Routine DGEEQU
   */

  info = 0;

  /*___ Hole Maschinen-Konstanten ___________________________________________*/

  smlnum = DLAMCH( "Safe minimum" );
  bignum = ONE / smlnum;

  /*___ Berechne die Zeilen-Skalierungsfaktoren _____________________________*/

  for (i=1 ; i<=n ; i++)		/* Faktoren mit Diagonale init.      */
  {
    aij = FABS(ad[i]);
    VectorSetVal(*Sr, i, aij);
  }

  for (i=2 ; i<=n ; i++)		/* linkes unteres Dreieck	     */
  {
    js = jd[i-1];			/* Zeilenanfang - 1		     */
    je = jd[i  ];			/* Zeilenende			     */

    ri = VectorGetVal(*Sr, i);

    for (j=i-(je-js), k=js+1 ; j<i ; j++, k++)
    {
      aij = FABS(al[k]);

      if (aij > ri) ri = aij;
    }

    VectorSetVal(*Sr, i, ri);
  }

  for (j=2 ; j<=n ; j++)		/* rechtes oberes Dreieck	     */
  {
    is = jd[j-1];			/* Spaltenanfang - 1		     */
    ie = jd[j  ];			/* Spaltenende			     */

    for (i=j-(ie-is), k=is+1 ; i<j ; i++, k++)
    {
      aij = FABS(au[k]);
      ri  = VectorGetVal(*Sr, i);

      if (aij > ri) VectorSetVal(*Sr, i, aij);
    }
  }

  /*___ Berechne Minimum und Maximum je Zeile _______________________________*/

  rcmin = bignum;
  rcmax = 0.0;
  for (i=1 ; i<=n ; i++)
  {
    ri	  = VectorGetVal(*Sr, i);
    rcmax = MAX( rcmax, ri );
    rcmin = MIN( rcmin, ri );
  }
  *amax = rcmax;

  if (rcmin == ZERO)
  {
    for (i=1 ; i<=n ; i++)
      if (VectorGetVal(*Sr, i) == ZERO)
      {
	info = 1;
	Error(("Matrix ist singulaer: Null-Zeile %d", i));
      }
  }

  /*___ Invertiere die Zeilen-Skalierungsfaktoren ___________________________*/

  for (i=1 ; i<=n ; i++)
  {
    ri = ONE / MIN( MAX( VectorGetVal(*Sr,i), smlnum ), bignum );
    VectorSetVal(*Sr, i, ri);
  }

  /*___ Berechne die "Zeilen-Kondition" (rowcnd) ____________________________*/

  *rowcnd = MAX(rcmin, smlnum) / MIN(rcmax, bignum);

  /*___ Berechne die Spalten-Skalierungsfaktoren (beruecksichtige Zeil.s.) __*/

  for (i=1 ; i<=n ; i++)		/* Faktoren mit Diagonale init.      */
  {
    ri	= VectorGetVal(*Sr, i);
    aij = FABS(ad[i] * ri);
    VectorSetVal(*Sc, i, aij);
  }

  for (i=2 ; i<=n ; i++)		/* linkes unteres Dreieck	     */
  {
    js = jd[i-1];			/* Zeilenanfang - 1		     */
    je = jd[i  ];			/* Zeilenende			     */

    ri = VectorGetVal(*Sr, i);

    for (j=i-(je-js), k=js+1 ; j<i ; j++, k++)
    {
      aij = FABS(al[k] * ri);
      cj  = VectorGetVal(*Sc, j);

      if (aij > cj) VectorSetVal(*Sc, j, aij);
    }
  }

  for (j=2 ; j<=n ; j++)		/* rechtes oberes Dreieck	     */
  {
    is = jd[j-1];			/* Spaltenanfang - 1		     */
    ie = jd[j  ];			/* Spaltenende			     */

    cj = VectorGetVal(*Sc, j);

    for (i=j-(ie-is), k=is+1 ; i<j ; i++, k++)
    {
      ri  = VectorGetVal(*Sr, i);
      aij = FABS(au[k] * ri);

      if (aij > cj) cj = aij;
    }

    VectorSetVal(*Sc, j, cj);
  }

  /*___ Berechne Minimum und Maximum je Spalte ______________________________*/

  rcmin = bignum;
  rcmax = 0.0;
  for (j=1 ; j<=n ; j++)
  {
    cj	  = VectorGetVal(*Sc, j);
    rcmax = MAX( rcmax, cj );
    rcmin = MIN( rcmin, cj );
  }

  if (rcmin == ZERO)
  {
    for (j=1 ; j<=n ; j++)
      if (VectorGetVal(*Sc, j) == ZERO)
      {
	info = 1;
	Error(("Matrix ist singulaer: Null-Spalte %d", j));
      }
  }

  /*___ Invertiere die Spalten-Skalierungsfaktoren __________________________*/

  for (j=1 ; j<=n ; j++)
  {
    cj = ONE / MIN( MAX( VectorGetVal(*Sc,j), smlnum ), bignum );
    VectorSetVal(*Sc, j, cj);
  }

  /*___ Berechne die "Spalten-Kondition" (colcnd) ___________________________*/

  *colcnd = MAX(rcmin, smlnum) / MIN(rcmax, bignum);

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

  TCount	n  = A.pro->n;
  TValue       *al = A.pro->al - 1;
  TValue       *au = A.pro->au - 1;
  TValue       *ad = A.pro->ad - 1;
  TIndex       *jd = A.pro->jd - 1;
  TIndex	i, is, ie, j, js, je, k;
  TValue	small, large;
  TBool		dorow, docol;
  TValue	ri, cj;

  /*
   * Zur Implementierung vgl. LAPACK-Routine DLAQGE
   */

  /*___ Hole Maschinen-Konstanten ___________________________________________*/

  small = DLAMCH( "Safe minimum" ) / DLAMCH( "Precision" );
  large = ONE / small;

  /*___ Skalierung festlegen ________________________________________________*/

  if (rowcnd >= THRESH && amax >= small && amax <= large)
  {
    if (colcnd >= THRESH)
      *equed = 'N', dorow = FALSE, docol = FALSE;
    else
      *equed = 'C', dorow = FALSE, docol = TRUE;
  }
  else
  {
    if (colcnd >= THRESH)
      *equed = 'R', dorow = TRUE , docol = FALSE;
    else
      *equed = 'B', dorow = TRUE , docol = TRUE;
  }

  /*___ Skalierung ausfuehren _______________________________________________*/

  if (dorow || docol)
  {
    for (i=1 ; i<=n ; i++)		/* Diagonale			     */
    {
      ri = dorow ? VectorGetVal(Sr, i) : ONE;
      cj = docol ? VectorGetVal(Sc, i) : ONE;
      ad[i] *= ri*cj;
    }

    for (i=2 ; i<=n ; i++)		/* linkes unteres Dreieck	     */
    {
      js = jd[i-1];			/* Zeilenanfang - 1		     */
      je = jd[i  ];			/* Zeilenende			     */

      ri = dorow ? VectorGetVal(Sr, i) : ONE;

      for (j=i-(je-js), k=js+1 ; j<i ; j++, k++)
      {
	cj = docol ? VectorGetVal(Sc, j) : ONE;
	al[k] *= ri*cj;
      }
    }

    for (j=2 ; j<=n ; j++)		/* rechtes oberes Dreieck	     */
    {
      is = jd[j-1];			/* Spaltenanfang - 1		     */
      ie = jd[j  ];			/* Spaltenende			     */

      cj = docol ? VectorGetVal(Sc, j) : ONE;

      for (i=j-(ie-is), k=is+1 ; i<j ; i++, k++)
      {
	ri = dorow ? VectorGetVal(Sr, i) : ONE;
	au[k] *= ri*cj;
      }
    }
  }
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Copy(
TMatrixData	A,
TMatrixData	R)
{
  TCount	n  = A.pro->n;
  TCount	nd = A.pro->jd[n-1];

  if (!Valid(R))
    R = New(n, n);

  Allocate(R.pro->al, TValue, nd);
  Allocate(R.pro->au, TValue, nd);
  Allocate(R.pro->ad, TValue, n );

  MemCopy(A.pro->al, R.pro->al, nd*sizeof(TValue));
  MemCopy(A.pro->au, R.pro->au, nd*sizeof(TValue));
  MemCopy(A.pro->ad, R.pro->ad, n *sizeof(TValue));
  MemCopy(A.pro->jd, R.pro->jd, n *sizeof(TIndex));

  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Add(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  Warning(("Add: nicht implementiert"));
  return R;
}

/*---------------------------------------------------------------------------*/
static
TMatrixData	Sub(
TMatrixData	A,
TMatrixData	B,
TMatrixData	R)
{
  Warning(("Sub: nicht implementiert"));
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
  Warning(("MltV: nicht implementiert"));

  r = VectorResize(r, A.pro->n);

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

  r = VectorResize(r, A.pro->n);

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

  Assert((A.pro->n  == B.pro->n ), ("AddMltS2: A und B haben versch. n"));
  Assert((A.pro->nd == B.pro->nd), ("AddMltS2: A und B haben versch. nd"));
  Assert((A.pro->n  == R.pro->n ), ("AddMltS2: A und R haben versch. n"));
  Assert((A.pro->nd == R.pro->nd), ("AddMltS2: A und R haben versch. nd"));

  count = A.pro->n + 2 * A.pro->nd;
  a	= A.pro->al;
  b	= B.pro->al;
  r	= R.pro->al;

  for (i=0 ; i<count ; i++)
    r[i] = alpha * a[i] + beta * b[i];

  return R;
}

/*---------------------------------------------------------------------------*/
static
TBool		FactorCH(
TMatrixData	A)
{
  Warning(("FactorCH: nicht implementiert"));
  return FALSE;
}

/*---------------------------------------------------------------------------*/
static
TBool		SolveCH(
TMatrixData	A,
PVector		b,
PVector        *x)
{
  Warning(("SolveCH: nicht implementiert"));
  return FALSE;
}

/*---------------------------------------------------------------------------*/
static
TBool		FactorLU(
TMatrixData	A,
PFactorData	d)
{
  integer	info;
  logical	usym;

  Message(("LU-Faktorisierung (DATRI) ..."));

#ifdef	EBUG_PRO
  {
  TIndex i,j,n;

  n = A.pro->n;
  for (i=1 ; i<=n ; i++)
  {
    ErrorMessage("\n\nZeile %4d\n%4d: ", i, 1);
    for (j=1 ; j<=n ; j++)
    {
      ErrorMessage("%14.6E", GetVal(A, i, j));
      if (j % 5 == 0)
	ErrorMessage("\n%4d: ", j+1);
    }
  }
  }
#endif

  usym = !A.pro->sym;
  DATRI(A.pro->al, A.pro->au, A.pro->ad, A.pro->jd, &A.pro->n, &usym,
	&errbrk_, &info);

  if (info != 0)
    Error(("Fehler in datri: %d", info));

#ifdef	EBUG_PRO
  {
    TValue	dmin, dmax, d;
    TIndex	imin, imax, i;

    dmin = dmax = FABS(1.0 / A.pro->ad[0]);
    imin = imax = 0;
    for (i=1 ; i<A.pro->n ; i++)
    {
      d = FABS(1.0 / A.pro->ad[i]);
      if (d < dmin)
	dmin = d, imin = i;

      if (d > dmax)
	dmax = d, imax = i;
    }

    NodeEACH(node)
      NodeDofEACH(node, dof)
	if (DofNumber(dof) == imax+1)
	  Message(("D-max: diag=%10.3E, node=%d, dof_global=%d dof_local=%d",
		    1.0 / A.pro->ad[imax],
		    NodeGlobal(node), DofNumber(dof), _i_));
	if (DofNumber(dof) == imin+1)
	  Message(("D-min: diag=%10.3E, node=%d, dof_global=%d dof_local=%d",
		    1.0 / A.pro->ad[imin],
		    NodeGlobal(node), DofNumber(dof), _i_));
      NodeDofNEXT
    NodeNEXT
  }
#endif	/* EBUG_PRO */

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
  integer	info;
  logical	usym;
  doublereal	energy;

  Message(("LU-Loesung (DASOL) ..."));

  *x = VectorCopy(b, *x);

  usym = !A.pro->sym;
  DASOL(A.pro->al, A.pro->au, A.pro->ad, (*x)->ve, A.pro->jd, &A.pro->n,
	&energy, &errbrk_, &info);

  if (info != 0)
    Error(("Fehler in dasol: %d", info));
  else
    Message(("Energie-Norm: %g", energy));

  return (info == 0);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
void		ProfileInit()
{
  TMatrixType	type	    = MT_Profile;

  strcpy(matrixDef_[type].name, "Profile");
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

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ProfNodeRenumber- Knoten renumerieren (Profil-Struktur!)     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz mit Knoten und Elementen		     *
 *		nstart	  (i  ) - Startknoten fuer Profil-Optimierung	     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 17-07-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		ProfNodeRenumber(
PMesh		mesh,
TIndex		nstart)
{
  TIndex	e, n;
  integer      *ix;
  integer      *nd;
  integer      *ln;
  integer      *ne;
  integer      *ndw;
  integer      *msum;
  integer      *nfrnt;
  integer	numnp;
  integer	numel;
  integer	nen;
  integer	nne;
  logical	prt;

#define IX(n,e)		ix[nen*((e)-1) + (n)-1]

  /*___ Bestimme Anzahl Knoten/Elemente _____________________________________*/

  numnp = MeshNodes(mesh);
  numel = MeshElems(mesh);

  /*___ Bestimme Maximalzahl Knoten je Element ______________________________*/

  nen = 0;
  MeshElemEACH(mesh, elem)
    nen = MAX(nen, ElemNodes(elem));
  MeshElemNEXT

  /*___ Maximalzahl Elemente je Knoten (VORSICHT: heuristisch!) _____________*/

  nne = 30;

  /*___ Allokiere Speicher fuer Arrays ______________________________________*/

  AllocNew(ix	, integer, nen*numel);
  AllocNew(nd	, integer,     numnp);
  AllocNew(ln	, integer,     numnp);
  AllocNew(ne	, integer, nne*numnp);
  AllocNew(ndw	, integer,     numnp);
  AllocNew(msum , integer,     numel);
  AllocNew(nfrnt, integer,     numnp);

  /*___ Erstelle Verbindungsliste Elemente->Knoten __________________________*/

  e = 1;
  MeshElemEACH(mesh, elem)
    n = 1;
    ElemNodeEACH(elem, node)
      IX(n,e) = node->global;
      n++;
    ElemNodeNEXT
    e++;
  MeshElemNEXT

  /*___ Bestimme optimale Numerierung nach PFM-Methode ______________________*/

  prt = 0;
  OPNUM(ix,nd,ln,ne,ndw,msum,nfrnt,&numnp,&numel,&nen,&prt,&nstart);

  /*___ Setze neue Knoten-Nummern ___________________________________________*/

  MeshNodeEACH(mesh, node)
    node->number = nd[node->global - 1];
  MeshNodeNEXT

  /*___ Gib Speicher wieder frei ____________________________________________*/

  Free(ix);
  Free(nd);
  Free(ln);
  Free(ne);
  Free(ndw);
  Free(msum);
  Free(nfrnt);
}

#endif	/* MA_USE_PROFILE */

/*______________________________ End of File ________________________________*/
