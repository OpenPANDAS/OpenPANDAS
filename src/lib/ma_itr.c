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
 *	Module:		MatrixIterate
 *	Description:	Iterative methods for sparse linear systems (CSR/MSR)
 *			(based on FORTRAN routines by Y. Saad)
 *
 *	File name:	$RCSfile: ma_itr.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_itr.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_itr.c,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/11/04 10:13:44  ellsiepe
 * Preconditioner ILUT/ILUTP: Parameter fillin/permtol/droptol als Variablen
 *
 * Revision 3.3  1999/02/19 16:58:02  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/06/04 15:10:02  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.1  1998/02/17 09:53:38  ellsiepe
 * Heuristik zur Wahl der Vorkonditionierung bei iterativen Loesern; Bug-Fixes
 *
 * Revision 3.0  1997/08/27 16:51:40  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/08/27  16:49:25  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.2  1997/08/26  15:45:34  ellsiepe
 * Speicherung der Daten fuer die Vorkonditionierung in den CSR-Daten
 * (bisher: statische Variable in Modul Matrix; Fehler bei Adaptivitaet!)
 *
 * Revision 2.1  1997/05/10  16:34:26  ellsiepe
 * Verfeinertes Debugging mit Debug[1-9] Makros
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.6  1996/11/15  20:25:37  ellsiepe
 * Format-Strings (printf) ueberarbeitet
 *
 * Revision 1.5  1996/07/30  16:54:47  ellsiepe
 * Kommentare / TABs
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 *
 * Revision 1.4  1996/03/28  20:09:38  ellsiepe
 * IBM mag keine underscores bei externen Funktionen
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/05  15:35:47  ellsiepe
 * Korrektur der Permutation bei Vorkonditionierung mit Pivotisierung
 *
 * Revision 1.1  1996/02/15  21:21:15  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: ma_itr.c,v 4.0 1999/12/22 11:37:05 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "matrix.h"
#include "ma_io.h"
#include "memory.h"
#include "error.h"
#include "mesh.h"

#ifdef	MA_USE_SPARSKIT

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread char	       *solverName_[] =
		{"None",
		 "CG",
		 "CGNR",
		 "BCG",
		 "DBCG",
		 "BCGSTAB",
		 "TFQMR",
		 "FOM",
		 "GMRES",
		 "DQGMRES"};

__thread char	       *precondName_[] =
		{"None",
		 "ILUT",
		 "ILUTP",
		 "ILUD",
		 "ILUDP",
		 "ILUK"};

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define		IPAR(index)	ipar[(index)-1]
#define		FPAR(index)	fpar[(index)-1]

#ifdef	AIX

#define		ILUT		ilut
#define		ILUTP		ilutp
#define		ILUD		ilud
#define		ILUDP		iludp
#define		ILUK		iluk
#define		AMUX		amux
#define		ATMUX		atmux
#define		LUSOL		lusol
#define		LUTSOL		lutsol
#define		CSRPLOT		csrplot
#define		MSRPLOT		msrplot
#define		CG		cg
#define		CGNR		cgnr
#define		BCG		bcg
#define		DBCG		dbcg
#define		BCGSTAB		bcgstab
#define		TFQMR		tfqmr
#define		FOM		fom
#define		GMRES		gmres
#define		DQGMRES		dqgmres

#else

#define		ILUT		ilut_
#define		ILUTP		ilutp_
#define		ILUD		ilud_
#define		ILUDP		iludp_
#define		ILUK		iluk_
#define		AMUX		amux_
#define		ATMUX		atmux_
#define		LUSOL		lusol_
#define		LUTSOL		lutsol_
#define		CSRPLOT		csrplot_
#define		MSRPLOT		msrplot_
#define		CG		cg_
#define		CGNR		cgnr_
#define		BCG		bcg_
#define		DBCG		dbcg_
#define		BCGSTAB		bcgstab_
#define		TFQMR		tfqmr_
#define		FOM		fom_
#define		GMRES		gmres_
#define		DQGMRES		dqgmres_

#endif

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef int	(*FSolver)     (integer		*n,
				doublereal	 rhs[],
				doublereal	 sol[],
				integer		 ipar[],
				doublereal	 fpar[],
				doublereal	 w[]);

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
static
integer		RunSolver(
integer        *n,
doublereal	rhs[],
doublereal	sol[],
integer		ipar[],
doublereal	fpar[],
doublereal	w[],
doublereal	a[],
integer		ja[],
integer		ia[],
doublereal	alu[],
integer		jlu[],
integer		ju[],
FSolver		solver)
{
  TCount	its = 0;
  TValue	res = 0.0;
  TValue	err = 0.0;

  Assert((IPAR(2)<=2), ("Entweder Links- oder Rechts-Vorkonditionierung"));

  IPAR(1) = 0;
  do
  {
    solver(n, rhs, sol, ipar, fpar, w);
    if (IPAR(1) > 0)
      switch (IPAR(1))
      {
	case 1: /* Berechne A.x						     */
	  AMUX(n, &w[IPAR(8)-1], &w[IPAR(9)-1], a, ja, ia);
	break;

	case 2: /* Berechne AT.x					     */
	  ATMUX(n, &w[IPAR(8)-1], &w[IPAR(9)-1], a, ja, ia);
	break;

	case 3: /* Berechne Vorkonditionierung Ml^{-1}			     */
	case 5:
	  LUSOL(n, &w[IPAR(8)-1], &w[IPAR(9)-1], alu, jlu, ju);
	break;

	case 4: /* Berechne Vorkonditionierung Ml^{-T}			     */
	case 6:
	  LUTSOL(n, &w[IPAR(8)-1], &w[IPAR(9)-1], alu, jlu, ju);
	break;

	default:
	  Fatal(("RunSolver: Unbekannter Befehl IPAR(1)=%d", IPAR(1)));
	break;
      }

#ifdef	EBUG
    if (IPAR(7) != its)
    {
      if (its > 0)
	Debug3(("Iteration %2d: res=%12.5E", its, res));
      its = IPAR(7);
    }
    res = FPAR(5);
    err = FPAR(6);
#endif	/* EBUG */

  } while (IPAR(1) > 0);

#ifdef	EBUG
  Debug3(("Iteration %2d: res=%12.5E, err=%12.5E", its, res, err));
#endif	/* EBUG */

  switch (IPAR(1))
  {
    case  0:	/* Alles in Ordnung					     */
      Message(("Anzahl Schritte: %d, Konvergenzrate: %f", IPAR(7),FPAR(7)));
    break;

    case -1:	/* Zu viele Iterationen					     */
      Warning(("Maximale Iterationszahl ueberschritten"));
    break;

    case -2:	/* Zu wenig Workspace					     */
      Warning(("Zu wenig Workspace, braucht mind. %d", IPAR(4)));
    break;

    case -3:	/* Breakdown						     */
      Warning(("Breakdown im iterativen Loeser"));
    break;

    case -4:	/* Falsche Eingabewerte					     */
      Warning(("Falsche Eingangswerte in fpar(1) bzw. fpar(2)"));
    break;

    case -9:	/* Abnormal number					     */
    case -10:
      Warning(("Abnormal floating point number"));
    break;
  }

  return IPAR(1);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MatrixIterPrecond- Vorkonditionierung f"ur iterative L"oser  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : A	  (i/o) - Systemmatrix (wird nach CSR konvertiert!)  *
 *		precond   (i  ) - Auswahl des Vorkonditionierers	     *
 *		fillin    (i  ) - Fill-In-Faktor  fuer ILUT/ILUTP            *
 *		droptol   (i  ) - Wegwerf-Toleranz  in ILUT/ILUTP/ILUD/ILUDP *
 *		permtol   (i  ) - Permutations-Toleranz  in ILUTP/     ILUDP *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 24-10-95	- written by Peter Ellsiepen		     *
 *		15-01-96	- Vorkonditionierung/L"osung getrennt        *
 *		23-02-99	- Zusaetzliche Parameter fuer ILUT/ILUD      *
 *									     *
\*---------------------------------------------------------------------------*/

/*
 * Auszug aus /local/src/netlib/sparskit2/ITSOL/ilut.f:
 *
 * lfil    = integer. The fill-in parameter. Each row of L and
 *           each row of U will have a maximum of lfil elements.
 *           WARNING: THE MEANING OF LFIL HAS CHANGED WITH RESPECT TO
 *           EARLIER VERSIONS.
 *           lfil must be .ge. 0.
 *           (ILUT / ILUTP)
 *
 * droptol = tolerance used for dropping elements in L and U.
 *           elements are dropped if they are .lt. norm(row) x droptol
 *           row = row being eliminated
 *           (ILUT / ILUTP /ILUD / ILUDP)
 *
 * permtol = tolerance ratio used for determining whether to permute
 *           two columns.  Two columns are permuted only when
 *           abs(a(i,j))*permtol .gt. abs(a(i,i))
 *           [0 --> never permute; good values 0.1 to 0.01]
 *           (ILUT / ILUTP /ILUD / ILUDP)
 */

TBool		MatrixIterPrecond(
PMatrix        *A,
TPrecond	precond,
doublereal	fillin,
doublereal	droptol,
doublereal	permtol)
{
  static __thread double iwkFactor = 1.0;
  static __thread double iwkChange = 1.0;
  static __thread TValue iwkMemory = 0.0;
  TBool		iwkMemOk;
  PMatrix	Acsr;
  PMatrixCSR	csr;
  PPrecondData	pre;
  doublereal   *w;
  integer      *jw;
  integer      *levs;
  integer	n, nz, i;
  integer	lfil, iwk, ierr;
  doublereal	alpha;

  /*___ Ist die Matrix keine CSR-Matrix? Dann konvertieren! _________________*/

  if (MatrixType(*A) != MT_CSR)
  {
    Acsr = NULL;
    Acsr = MatrixConvert(*A, MT_CSR, Acsr);
    MatrixFree(*A);
    *A	 = Acsr;
  }
  else
    Acsr = *A;

  MatrixCompact(Acsr);

#ifdef	EBUG_MATRIX
  Message(("Ausgabe der Matrix-Struktur in Datei MATRIX.ps ..."));
  CSRPLOT(&Acsr->data.csr->n,
	  &Acsr->data.csr->n,
	   Acsr->data.csr->ja,
	   Acsr->data.csr->ia);
#endif	/* EBUG_MATRIX */

  /*___ Parameter fuer Vorkonditionierung setzen ____________________________*/

  csr	  = Acsr->data.csr;
  pre	  = &csr->pre;
  n	  =  csr->n;
  nz	  =  csr->nz;

  /*___ Schaetzung fuer benoetigte Speichergroesse __________________________*/

  switch (precond)
  {
    case PC_ILUT:
    case PC_ILUTP:
      lfil = (int)((double)nz/(double)n * fillin + 0.5);
      iwk  = (int)(n*(2*lfil+1) * iwkFactor * iwkChange);
    break;

    case PC_ILUD:
    case PC_ILUDP:
      /*
       * N.B.: ILUD/ILUDP haben keinerlei Speicherkontrolle ueber lfil
       *       eingebaut; hier wird einfach mal ein Schaetzwert fuer den
       *       benoetigten Speicher gesetzt, der von einem Faktor 5 an
       *       Fill-In ausgeht. Nicht schoen aber selten ...
       */
      lfil = (int)((double)nz/(double)n * 5.0 + 0.5);
      iwk  = (int)(n*(2*lfil+1) * iwkFactor * iwkChange);
    break;

    default:				/* level-k ILU (PC_ILUK0-PC_ILUK20)  */
      lfil = (int)(precond - PC_ILUK0);
      if (precond == PC_ILUK0)
        iwk = (int)(nz	    * iwkFactor * iwkChange);
      else
        iwk = (int)(nz*lfil * iwkFactor * iwkChange);
    break;
  }

  PermutFree(pre->perm);

  /*___ Schleife: Speicherfehler in Array-Laenge alu/jlu (iwk) abfangen _____*/

  do
  {
#ifdef	EBUG
    Warning(("DEBUG: iwk=%d, iwkFactor=%4.2f, iwkChange=%4.2f",
		     iwk,    iwkFactor,       iwkChange));
#endif

    /*___ Speicher fuer Vorkonditionierungs-Matrix holen ____________________*/

    if (pre->ju  != NULL && n > pre->n)
      Free(pre->ju);

    if (pre->ju  == NULL)
    {
      pre->n = n;
      AllocNew(pre->ju, integer, n+1);		/* Spaltenanfaenge	     */
    }

    if (pre->alu != NULL && iwk > pre->iwk)	/* Matrix da, aber zu klein  */
    {
      Free(pre->alu);
      Free(pre->jlu);
    }

    if (pre->alu == NULL)			/* Matrix nicht da?	     */
    {
      pre->iwk = iwk;
      AllocNew(pre->alu, doublereal, pre->iwk + n);	/* Zur Sicherheit    */
      AllocNew(pre->jlu, integer   , pre->iwk + n);	/* etwas mehr!!      */
      iwkFactor *= iwkChange;
      iwkChange  = 1.0;
      iwkMemory  = (TValue)(pre->iwk + n)
		 * (TValue)(sizeof(doublereal) + sizeof(integer))
		 / (1024.0*1024.0);
    }
    else
      iwk = pre->iwk;

    for (i=0 ; i<iwk ; i++)			/* Muster reinschreiben      */
      pre->jlu[i] = 123456789;

    /*___ Vorkonditionierung berechnen ______________________________________*/

    switch (precond)
    {
      case PC_ILUT:
	Message(("ILUT-Vorkonditionierung mit lfil=%d, tol=%f ...",
		  lfil, droptol));
	AllocNew(w , doublereal, 2*n);
	AllocNew(jw, integer   , 2*n);
	ILUT(&n, csr->a, csr->ja, csr->ia, &lfil, &droptol,
	      pre->alu, pre->jlu, pre->ju, &pre->iwk, w, jw, &ierr);
	Free(jw);
	Free(w);
	iwkMemOk = (ierr != -2 && ierr != -3);
      break;

      case PC_ILUTP:
	Message(("ILUTP-Vorkonditionierung mit lfil=%d, tol=%f ...",
		  lfil, droptol));
	AllocNew(w , doublereal, 2*n);
	AllocNew(jw, integer   , 2*n);
	pre->perm = PermutNew(2*n);
	ILUTP(&n, csr->a, csr->ja, csr->ia, &lfil, &droptol, &permtol,
	       &n, pre->alu, pre->jlu, pre->ju, &pre->iwk, w, jw,
	       pre->perm->pe, &ierr);
	pre->perm = PermutResize(pre->perm, n);
	Free(jw);
	Free(w);
	iwkMemOk = (ierr != -2 && ierr != -3);
      break;

      case PC_ILUD:
	droptol = 0.01;
	alpha	= 1.0;
	Message(("ILUD-Vorkonditionierung mit tol=%f, alpha=%f ...",
		  droptol, alpha));
	AllocNew(w , doublereal,	 n);
	AllocNew(jw, integer   , 2*n);
	ILUD(&n, csr->a, csr->ja, csr->ia, &alpha, &droptol,
	      pre->alu, pre->jlu, pre->ju, &pre->iwk, w, jw, &ierr);
	Free(jw);
	Free(w);
	iwkMemOk = (ierr != -2);
      break;

      case PC_ILUDP:
	droptol = 0.01;
	alpha	= 1.0;
	Message(("ILUDP-Vorkonditionierung mit tol=%f, alpha=%f ...",
		  droptol, alpha));
	AllocNew(w , doublereal, 2*n);
	AllocNew(jw, integer   , 2*n);
	pre->perm = PermutNew(2*n);
	ILUDP(&n, csr->a, csr->ja, csr->ia, &alpha, &droptol, &permtol,
	       &n, pre->alu, pre->jlu, pre->ju, &pre->iwk, w, jw,
	       pre->perm->pe, &ierr);
	pre->perm = PermutResize(pre->perm, n);
	Free(jw);
	Free(w);
	iwkMemOk = (ierr != -2);
      break;

      default:
	if (precond >= PC_ILUK0 && precond < PC_Max)
	{
	  Message(("ILU(k)-Vorkonditionierung mit lfil=%d ...", lfil));
	  AllocNew(w   , doublereal,   n);
	  AllocNew(jw  , integer   , 3*n);
	  AllocNew(levs, integer   , pre->iwk + n);
	  ILUK(&n, csr->a, csr->ja, csr->ia, &lfil,
		pre->alu, pre->jlu, pre->ju, levs, &pre->iwk, w, jw, &ierr);
	  Free(levs);
	  Free(jw);
	  Free(w);
	  iwkMemOk = (ierr != -2 && ierr != -3);
	}
	else
	  Fatal(("Ungueltige Vorkonditionierungs-Art"));
      break;
    }

    if (!iwkMemOk)
    {
      iwk	 = (int)(iwk * 1.2);
      iwkFactor *= 1.2;

      Warning(("IterPrecond: Speicher-Vergroesserung auf iwk=%d", iwk));
    }

  } while (!iwkMemOk);

  /*___ Schaetzung fuer benoetigte Speichergroesse beim naechsten Lauf ______*/

  if (ierr == 0)
  {
    for (i=iwk-1 ; i>=0 ; i--)			/* Mustersuche von hinten    */
      if (pre->jlu[i] != 123456789)
	break;

    iwkChange = (double)i/(double)pre->iwk;	/* Auslastung dieser Lauf    */

#ifdef	EBUG
    Warning(("DEBUG: iwk=%d/%d used (%3.1f%%)", i, pre->iwk, iwkChange*100.0));
#else
    Message(("IterPrecond: Speicher-Auslastung %3.1f%% von %.1f MB",
		iwkChange*100.0, iwkMemory));
#endif

    if (iwkChange > 0.97)			/* Mehr als 97%?	     */
      iwkChange = 1.05;				/* ==> Naechstes Mal mehr!   */
    else if (iwkChange < 0.90)			/* Weniger als 90%?	     */
      iwkChange = MIN(1.0, iwkChange/0.90);	/* ==> Naechstes Mal weniger!*/
    else
      iwkChange = 1.0;				/* Sonst: Gleich lassen!     */
  }

#ifdef	EBUG_MATRIX
  Message(("Ausgabe der Struktur der Vorkonditionierungs-Matrix\n"
	   "\t\t\tin Datei MATRIX_PRECOND.ps ..."));
  MSRPLOT(&Acsr->data.csr->n,
	  &Acsr->data.csr->n,
	   pre->jlu,
	   pre->ju);
#endif	/* EBUG_MATRIX */

  if (ierr < 0)
    Error(("IterPrecond: Fehler bei ILU-Faktorisierung ierr=%d", ierr));

  return (ierr >= 0);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MatrixIterSolve - Iterative Loesung von A.x=b		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : A	  (i  ) - Systemmatrix				     *
 *		b	  (i  ) - rechte Seite				     *
 *		x	  (i/o) - Startvektor/Loesung			     *
 *		slv	  (i  ) - Auswahl des Loesers			     *
 *		krylov	  (i  ) - Dim. Krylovraum (Restart bei GMRES et al.) *
 *		reltol	  (i  ) - relative Toleranz			     *
 *		abstol	  (i  ) - absolute Toleranz			     *
 *		limit	  (i  ) - Maximalzahl Schritte			     *
 *		steps	  (  o) - Gerechnete  Schritte			     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 24-10-95	- written by Peter Ellsiepen		     *
 *		15-01-96	- Vorkonditionierung/L"osung getrennt        *
 *		26-08-10	- H.-U.R. Bugfix			     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		MatrixIterSolve(
PMatrix		A,
PVector		b,
PVector        *x,
TSolver		slv,
TCount		krylov,
TValue		reltol,
TValue		abstol,
TCount		limit,
TCount	       *steps)
{
  doublereal   *w;
  PMatrixCSR	csr;
  PPrecondData	pre;
  integer	n, m, lb, ierr;
  integer	ipar[16] = { 0 };
  doublereal	fpar[16] = { 0 };
  FSolver	solver;
  PVector	sol;

  Assert((MatrixType(A) == MT_CSR), ("Matrix A muss vom Typ CSR sein"));

  /*___ Speicher fuer die Loesung holen; sol ist Startvektor ________________*/

  csr =  A->data.csr;
  pre = &csr->pre;
  n   =  csr->n;
  *x  =  VectorResize(*x, n);
  sol = *x;

  /*___ Falls Vorkonditionierer mit Spaltentausch, Startwert permutieren ____*/

  if (PermutValid(pre->perm))
    sol = PermutVector(pre->perm, sol, NULL);

  /*___ Allgemeine Parameter fuer die Solver setzen _________________________*/

  IPAR(2) = 1;		/* Links-Vorkonditionierung			     */
  IPAR(3) = 1;		/* Konvergenz-Test ||res|| <= rtol * ||res0|| + atol */
  IPAR(6) = limit;	/* Maximale Zahl von Matrix-Vektor-Multiplikationen  */

  FPAR(1) = reltol;				/* relative Toleranz	     */
  FPAR(2) = abstol;				/* absolute Toleranz	     */

  /*___ Spezielle Parameter fuer die einzelnen Solver setzen ________________*/

  switch (slv)
  {
    case SL_CG:
      Message(("CG-Verfahren ..."));
      solver = CG;
      IPAR(4) = 5 * n;				/* Workspace Groesse	     */
    break;

    case SL_CGNR:
      Message(("CGNR-Verfahren ..."));
      solver = CGNR;
      IPAR(4) = 5 * n;				/* Workspace Groesse	     */
    break;

    case SL_BCG:
      Message(("BCG-Verfahren ..."));
      solver = BCG;
      IPAR(4) = 7 * n;				/* Workspace Groesse	     */
    break;

    case SL_DBCG:
      Message(("DBCG-Verfahren ..."));
      solver = DBCG;
      IPAR(4) = 11 * n;				/* Workspace Groesse	     */
    break;

    case SL_BCGSTAB:
      Message(("BCGSTAB-Verfahren ..."));
      solver = BCGSTAB;
      IPAR(4) = 8 * n;				/* Workspace Groesse	     */
    break;

    case SL_TFQMR:
      Message(("TFQMR-Verfahren ..."));
      solver = TFQMR;
      IPAR(4) = 11 * n;				/* Workspace Groesse	     */
    break;

    case SL_FOM:
      m = krylov;
      Message(("FOM(%d)-Verfahren ...", m));
      solver = FOM;
      IPAR(4) = (n+3)*(m+2) + (m+1)*m/2;	/* Workspace Groesse	     */
      IPAR(5) = m;				/* Dim. Krylov-Raum; Restart */
    break;

    case SL_GMRES:
      m = krylov;
      Message(("GMRES(%d)-Verfahren ...", m));
      solver = GMRES;
      IPAR(4) = (n+3)*(m+2) + (m+1)*m/2;	/* Workspace Groesse	     */
      IPAR(5) = m;				/* Dim. Krylov-Raum; Restart */
    break;

    case SL_DQGMRES:
      lb = krylov+1;
      Message(("DQGMRES(%d)-Verfahren ...", lb));
      solver = DQGMRES;
      IPAR(4) = n + lb * (2*n+4);		/* Workspace Groesse	     */
      IPAR(5) = lb - 1;
    break;

    default:
      Fatal(("Ungueltiger Loeser"));
    break;
  }

  /*___ Speicher fuer den Workspace holen ___________________________________*/

  AllocNew(w, doublereal, IPAR(4));

  /*___ Loeser aufrufen _____________________________________________________*/

  ierr = RunSolver(&n, b->ve, sol->ve, ipar, fpar, w,
		   csr->a, csr->ja, csr->ia,
		   pre->alu, pre->jlu, pre->ju, solver);

  /*___ Workspace-Speicher freigeben ________________________________________*/

  Free(w);

  /*___ Falls Vorkonditionierer mit Spaltentausch, Loesung permutieren ______*/

  if (PermutValid(pre->perm))
  {
    *x = PermutVecInv(pre->perm, sol, *x);
    VectorFree(sol);
    PermutFree(pre->perm);
  }
  else
    *x = sol;

  /*___ Anzahl gerechnete Schritte zur"uckgeben _____________________________*/

  *steps = IPAR(7);

  return (ierr == 0);
}

#endif	/* MA_USE_SPARSKIT */

/*______________________________ End of File ________________________________*/
