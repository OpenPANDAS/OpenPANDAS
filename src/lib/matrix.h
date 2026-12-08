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
 *	Description:	This is the header file for matrix.c.
 *
 *	File name:	$RCSfile: matrix.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/matrix.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2002/04/25 08:02:09 $
 *
 *---------------------------------------------------------------------------*
 * $Log: matrix.h,v $
 * Revision 4.1  2002/04/25 08:02:09  ammann
 * In Struktur TMatrixDef Name fuer FMaNew von new nach newmat geaendert;
 * sonst Probleme mit C++ Compiler (UG-Schnittstelle)
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.5  1999/11/04 10:13:44  ellsiepe
 * Preconditioner ILUT/ILUTP: Parameter fillin/permtol/droptol als Variablen
 *
 * Revision 3.4  1999/02/19 16:58:13  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.3  1998/06/04 15:10:04  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.2  1998/02/17 09:53:39  ellsiepe
 * Heuristik zur Wahl der Vorkonditionierung bei iterativen Loesern; Bug-Fixes
 *
 * Revision 3.1  1997/10/06 16:16:06  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:11:50  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Speicherstatistik: Verwendung von MemENTER/MemLEAVE fuer Zuordnung
 *
 * Revision 3.0  1997/08/27 16:51:51  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/13  10:57:03  ellsiepe
 * Neue Methode MatrixAddMltS2 (R = alpha A + beta B)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.11  1997/04/01  15:22:10	ellsiepe
 * Zeilensummen-Norm (Unendlich-Norm) und Spaltensummen-Norm (1-Norm)
 * Schaetzung der Konditionszahl (MatrixEstconLU), nur Typen Dense/Banded
 *
 * Revision 1.10  1997/01/31  13:11:49	ellsiepe
 * Neue Methode SolveLUM zum Loesen mit mehreren rechten Seiten (nur MT_Dense)
 *
 * Revision 1.9  1996/11/26  09:25:04  ellsiepe
 * Methoden FactorXX und SolveXX geben Status zurueck (TBool)
 *
 * Revision 1.8  1996/11/12  18:24:54  ellsiepe
 * Neue Matrix-Methoden MltRow/MltCol (wichtig bei Diagonalskalierung!)
 *
 * Revision 1.7  1996/07/30  16:50:02  ellsiepe
 * Kommentare / TABs
 * Neuer Matrix-Typ MT_Profile (FEAP-Loeser)
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 * Macro-Definitionen jetzt im Modul MAIN
 *
 * Revision 1.6  1996/04/17  10:46:55  ellsiepe
 * Neuer Matrix-Typ MT_Banded (Bandmatrizen kompatibel mit LAPACK)
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  19:02:14  ellsiepe
 * "Taufe"
 *
 * Revision 1.3  1996/02/15  21:32:23  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
\*---------------------------------------------------------------------------*/

#ifndef MATRIX_H					/* include only once */
#define MATRIX_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct _Matrix	*PMatrix;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "vector.h"
#include "memory.h"
#include "ma_dns.h"			/* Vollbesetzt	(LAPACK)	     */
#ifdef	MA_USE_BANDED
#include "ma_bnd.h"			/* Bandmatrizen (LAPACK)	     */
#endif
#ifdef	MA_USE_SPARSE13
#include "ma_spa.h"			/* Duennbesetzt (SPARSE13)	     */
#endif
#ifdef	MA_USE_PROFILE
#include "ma_pro.h"			/* Duennbesetzt (FEAP)		     */
#endif
#ifdef	MA_USE_SUPERLU
#include "ma_slu.h"			/* Duennbesetzt (SuperLU)	     */
#endif
#ifdef	MA_USE_SPARSKIT
#include "ma_csr.h"			/* Duennbesetzt (SPARSKIT)	     */
#include "ma_lnk.h"			/* Duennbesetzt (SPARSKIT)	     */
#include "ma_itr.h"			/* Iter. Loeser (SPARSKIT)	     */
#endif

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Typen von Matrizen __________________________________________*/

typedef enum   _MatrixType
{
  MT_None,				/* Matrix ist leer		     */
  MT_Dense,				/* Matrix ist vollbesetzt	     */
  MT_Banded,				/* Matrix ist Bandmatrix	     */
  MT_Meschach,				/* Matrix ist MESCHACH-Typ	     */
  MT_Sparse13,				/* Matrix ist SPARSE13-Typ	     */
  MT_Profile,				/* Matrix ist Profile Format (FEAP)  */
  MT_SuperLU,				/* Matrix ist SuperLU-Format	     */
  MT_CSR,				/* Matrix ist Compr.Sp.Row	     */
  MT_LNK,				/* Matrix ist LiNKed Format	     */
  MT_Max

} TMatrixType;

/*_____________ Union aus Zeigern zu den verschiedenen Matrix-Typ-Daten _____*/

typedef union  _MatrixData
{
  TMatrixDense		*dns;		/* Daten fuer vollbesetzt	     */
#ifdef	MA_USE_BANDED
  TMatrixBanded		*bnd;		/* Daten fuer Bandmatrix	     */
#endif
#ifdef	MA_USE_MESCHACH
  TMatrixMesch		*mes;		/* Daten fuer MESCHACH-Typ	     */
#endif
#ifdef	MA_USE_SPARSE13
  TMatrixSpa13		*spa;		/* Daten fuer SPARSE13-Typ	     */
#endif
#ifdef	MA_USE_PROFILE
  TMatrixProfile	*pro;		/* Daten fuer Profile Format (FEAP)  */
#endif
#ifdef	MA_USE_SUPERLU
  TMatrixSuperLU	*slu;		/* Daten fuer SuperLU-Format	     */
#endif
#ifdef	MA_USE_SPARSKIT
  TMatrixCSR		*csr;		/* Daten fuer Compr.Sp.Row	     */
  TMatrixLNK		*lnk;		/* Daten fuer LiNKed Format	     */
#endif

} TMatrixData;

/*_____________ Zusatz-Daten fuer MatrixFactor/Solve ________________________*/

typedef struct _FactorData
{
  TBool		fact;			/* Schon mal faktorisiert?	     */

  TBool		scalr;			/* Zeilen-Skalierung?		     */
  PVector	Sr;			/* Zeilen-Skalierung		     */
  TBool		scalc;			/* Spalten-Skalierung?		     */
  PVector	Sc;			/* Spalten-Skalierung		     */

  TBool		perm0;			/* Permutationen 0-basiert?	     */
  TBool		permr;			/* Zeilen-Permutation?		     */
  PPermut	Pr;			/* Zeilen-Permutation		     */
  TBool		permc;			/* Spalten-Permutation?		     */
  PPermut	Pc;			/* Spalten-Permutation		     */

} TFactorData, *PFactorData;

/*_____________ Methoden fuer Matrizen ______________________________________*/

typedef TBool		(*FMaValid)    (TMatrixData	A);
typedef TMatrixData	(*FMaNew)      (TCount		m,
					TCount		n);
typedef void		(*FMaLearn)    (TMatrixData	A,
					TIndex		i,
					TIndex		j);
typedef TMatrixData	(*FMaAlloc)    (TMatrixData	A);
typedef TMatrixData	(*FMaResize)   (TMatrixData	A,
					TCount		m,
					TCount		n,
					TCount		size1,
					TCount		size2);
typedef void		(*FMaFree)     (TMatrixData	A);
typedef TCount		(*FMaRows)     (TMatrixData	A);
typedef TCount		(*FMaCols)     (TMatrixData	A);
typedef void		(*FMaZero)     (TMatrixData	A);
typedef void		(*FMaIdent)    (TMatrixData	A);
typedef void		(*FMaCompact)  (TMatrixData	A);

typedef PValue		(*FMaGetPtr)   (TMatrixData	A,
					TIndex		i,
					TIndex		j);
typedef TValue		(*FMaGetVal)   (TMatrixData	A,
					TIndex		i,
					TIndex		j);
typedef void		(*FMaSetVal)   (TMatrixData	A,
					TIndex		i,
					TIndex		j,
					TValue		val);
typedef void		(*FMaAddVal)   (TMatrixData	A,
					TIndex		i,
					TIndex		j,
					TValue		val);
typedef void		(*FMaMltVal)   (TMatrixData	A,
					TIndex		i,
					TIndex		j,
					TValue		val);

typedef void		(*FMaMltS)     (TMatrixData	A,
					TValue		s);
typedef void		(*FMaMltRow)   (TMatrixData	A,
					TIndex		i,
					TValue		s);
typedef void		(*FMaMltCol)   (TMatrixData	A,
					TIndex		j,
					TValue		s);
typedef void		(*FMaMltD)     (TMatrixData	A,
					PVector		D,
					TBool		inverse);
typedef void		(*FMaDMlt)     (PVector		D,
					TMatrixData	A,
					TBool		inverse);

typedef TBool		(*FMaEquil)    (TMatrixData	A,
					PVector        *Sr,
					PVector        *Sc,
					TValue	       *rowcnd,
					TValue	       *colcnd,
					TValue	       *amax);
typedef void		(*FMaScale)    (TMatrixData	A,
					PVector		Sr,
					PVector		Sc,
					TValue		rowcnd,
					TValue		colcnd,
					TValue		amax,
					char	       *equed);

typedef TMatrixData	(*FMaCopy)     (TMatrixData	A,
					TMatrixData	R);
typedef TMatrixData	(*FMaAdd)      (TMatrixData	A,
					TMatrixData	B,
					TMatrixData	R);
typedef TMatrixData	(*FMaSub)      (TMatrixData	A,
					TMatrixData	B,
					TMatrixData	R);
typedef TMatrixData	(*FMaMlt)      (TMatrixData	A,
					TMatrixData	B,
					TMatrixData	R);
typedef PVector		(*FMaMltV)     (TMatrixData	A,
					PVector		x,
					PVector		r);
typedef PVector		(*FMaVMlt)     (PVector		x,
					TMatrixData	A,
					PVector		r);
typedef TMatrixData	(*FMaAddMltS2) (TMatrixData	A,
					TValue		alpha,
					TMatrixData	B,
					TValue		beta,
					TMatrixData	R);

typedef TValue		(*FMaNorm)     (TMatrixData	A,
					char		which);
typedef TBool		(*FMaFactorCH) (TMatrixData	A);
typedef TBool		(*FMaSolveCH)  (TMatrixData	A,
					PVector		b,
					PVector        *x);
typedef TBool		(*FMaFactorLU) (TMatrixData	A,
					PFactorData	d);
typedef TValue		(*FMaEstconLU) (TMatrixData	A,
					PFactorData	d,
					char		which,
					TValue		Anorm);
typedef TBool		(*FMaSolveLU)  (TMatrixData	A,
					PFactorData	d,
					PVector		b,
					PVector        *x);
typedef TBool		(*FMaSolveLUM) (TMatrixData	A,
					PFactorData	d,
					PMatrix		BX);

/*_____________ Definition eines Matrix-Typs ________________________________*/

typedef struct _MatrixDef
{
  char		name[MAX_IDENTIFIER];	/* Name der Matrix-Definition	     */
  TMatrixType	type;			/* Typ	der Matrix-Definition	     */

  FMaValid	valid;			/* Gueltigkeit pruefen		     */
  FMaNew	newmat;			/* Matrix initialisieren	     */
  FMaLearn	learn;			/* Matrix-Struktur lernen	     */
  FMaAlloc	alloc;			/* Speicher allokieren		     */
  FMaResize	resize;			/* Speicher allokieren		     */
  FMaFree	free;			/* Speicher freigeben		     */
  FMaRows	rows;			/* Anzahl Zeilen		     */
  FMaCols	cols;			/* Anzahl Spalten		     */
  FMaZero	zero;			/* Null-Matrix			     */
  FMaIdent	ident;			/* Einheits-Matrix		     */
  FMaCompact	compact;		/* Matrix kompaktifizieren	     */

  FMaGetPtr	getPtr;			/* Zeiger auf Element		     */
  FMaGetVal	getVal;			/* Wert   von Element holen	     */
  FMaSetVal	setVal;			/* Wert   von Element setzen	     */
  FMaAddVal	addVal;			/* Wert    zu Element addieren	     */
  FMaMltVal	mltVal;			/* Wert   auf Element multiplizieren */

  FMaMltS	mltS;			/* Matrix mit Skalar  multiplizieren */
  FMaMltRow	mltRow;			/* Zeile  mit Skalar  multiplizieren */
  FMaMltCol	mltCol;			/* Spalte mit Skalar  multiplizieren */
  FMaMltD	mltD;			/* Matrix mit Diag.   mult. (A*D)    */
  FMaDMlt	dMlt;			/* Diag.  mit Matrix  mult. (D*A)    */

  FMaEquil	equil;			/* Equilibrierung berechnen	     */
  FMaScale	scale;			/* Equilibrierung ausfuehren	     */

  FMaCopy	copy;			/* Matrix   kopieren		     */
  FMaAdd	add;			/* Matrizen addieren		     */
  FMaSub	sub;			/* Matrizen subtrahieren	     */
  FMaMlt	mlt;			/* Matrizen multiplizieren	     */
  FMaMltV	mltV;			/* Matrix * Vektor (A  *x)	     */
  FMaVMlt	vMlt;			/* Vektor * Matrix (x^T*A)	     */
  FMaAddMltS2	addMltS2;		/* Matrizen gleicher Struktur add.   */

  FMaNorm	norm;			/* Matrix-Norm			     */
  FMaFactorCH	factorCH;		/* Cholesky-Faktorisierung	     */
  FMaSolveCH	solveCH;		/* Cholesky-Loesung		     */
  FMaFactorLU	factorLU;		/* Gauss-LU-Faktorisierung	     */
  FMaEstconLU	estconLU;		/* Gauss-LU Konditionsschaetzung     */
  FMaSolveLU	solveLU;		/* Gauss-LU-Loesung		     */
  FMaSolveLUM	solveLUM;		/* Gauss-LU-Loesung (mehrere r.S.)   */

} TMatrixDef, *PMatrixDef;

/*_____________ Allgemeiner Matrix-Typ ______________________________________*/

typedef struct _Matrix
{
  PMatrixDef	def;			/* Methoden der Matrix		     */
  TMatrixData	data;			/* Daten    der Matrix		     */

} TMatrix;

/*_____________ Globale Parameter des Matrix-Moduls fuer MatrixFactor/Solve _*/

typedef struct _MatrixParams
{
  TMatrixType	matrix;			/* benutzer Matrix-Typ (==> Loeser)  */
  TBool		estcon;			/* Schaetze Konditionszahl ab?	     */
  TBool		scale;			/* Skalierung durch Equilibierung?   */

#ifdef	MA_USE_SPARSKIT
  TValue	reltol;			/* relative Toleranz		     */
  TValue	abstol;			/* absolute Toleranz		     */
  TCount	steps_max;		/* Maximalzahl Schritte		     */
  TPrecond	precond;		/* Vorkonditionierer		     */
  TSolver	solver;			/* Iterativer Loeser		     */
  TCount	krylov;			/* Dimension des Krylov-Raums	     */

  TValue	fillin;			/* ILUT[P]        : Fill-In-Faktor   */
  TValue	droptol;		/* ILUT[P]/ILUD[P]: Wegwerf-Toleranz */
  TValue	permtol;		/* ILUTP  /ILUDP  : Permutations-Tol.*/

  TBool		preauto;		/* Automatische Vorkonditionierung?  */
  TCount	premin;			/* steps<premin ==> Weniger Fill-In  */
  TCount	premax;			/* steps>premax ==> Mehr    Fill-In  */
#endif	/* MA_USE_SPARSKIT */

} TMatrixParams, *PMatrixParams;

/*_____________ Definition der Fehlermeldungen von iterativen L"osern _______*/

typedef enum
{
  MI_Ok,

  MI_TooManySteps,			/* Zu viele gerechnete Schritte      */
  MI_Breakdown,				/* Abbruch			     */

  MI_Max

} TMatrixInfo;

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define MatrixType(A)		((A)->def->type)

#define MatrixValid(A)		(A && (A)->def && (A)->def->valid((A)->data))

#define MatrixNEW(A,m,n)	(A)->def->newmat(m, n)

#ifndef EBUG_MEM

#define MatrixLearn(A,i,j)	(A)->def->learn((A)->data,i,j)

#define MatrixAlloc(A)		(A)->data = (A)->def->alloc((A)->data)

#else	/* EBUG_MEM */

#define MatrixLearn(A,i,j)					\
	MemENTER(MEM_Matrix),					\
	(A)->def->learn((A)->data,i,j),				\
	MemLEAVE()

#define MatrixAlloc(A)						\
	MemENTER(MEM_Matrix),					\
	(A)->data = (A)->def->alloc((A)->data),			\
	MemLEAVE()

#endif	/* EBUG_MEM */

#define MatrixRESIZE(A,m,n,size1,size2) \
	(A)->def->resize((A)->data, m, n, size1, size2)

#define MatrixFree(A) \
	{ if (A) { (A)->def->free((A)->data); Free(A); } }

#define MatrixRows(A)		(A)->def->rows((A)->data)
#define MatrixCols(A)		(A)->def->cols((A)->data)

#define MatrixZero(A)		(A)->def->zero((A)->data)
#define MatrixIdent(A)		(A)->def->ident((A)->data)
#define MatrixIdentity(A)	MatrixIdent(A)

#define MatrixCompact(A)	(A)->def->compact((A)->data)

#define MatrixGetPtr(A,i,j)	(A)->def->getPtr((A)->data,i,j)
#define MatrixGetVal(A,i,j)	(A)->def->getVal((A)->data,i,j)
#define MatrixSetVal(A,i,j,val) (A)->def->setVal((A)->data,i,j,val)
#define MatrixAddVal(A,i,j,val) (A)->def->addVal((A)->data,i,j,val)
#define MatrixMltVal(A,i,j,val) (A)->def->mltVal((A)->data,i,j,val)

#define MatrixMltS(A,s)		(A)->def->mltS((A)->data, s)
#define MatrixSMlt(s,A)		MatrixMltS(A,s)

#define MatrixCOPY(A,R)		(A)->def->copy((A)->data, (R)->data)
#define MatrixADD(A,B,R)	(A)->def->add((A)->data, (B)->data, (R)->data)
#define MatrixSUB(A,B,R)	(A)->def->sub((A)->data, (B)->data, (R)->data)
#define MatrixMLT(A,B,R)	(A)->def->mlt((A)->data, (B)->data, (R)->data)
#define MatrixMltV(A,x,r)	(A)->def->mltV((A)->data, x, r)
#define MatrixVMlt(x,A,r)	(A)->def->vMlt(x, (A)->data, r)
#define MatrixADDMLTS2(A,alpha,B,beta,R) \
				(A)->def->addMltS2((A)->data, alpha, \
						   (B)->data, beta, (R)->data)
#define MatrixAx(A,x,r)		MatrixMltV(A,x,r)
#define MatrixAtx(A,x,r)	MatrixVMlt(x,A,r)

#define MatrixNorm(A,which)	(A)->def->norm((A)->data,which)

#define MatrixFactorCH(A)	(A)->def->factorCH((A)->data)
#define MatrixSolveCH(A,b,x)	(A)->def->solveCH((A)->data, b, x)
#define MatrixCHFactor(A)	MatrixFactorCH(A)
#define MatrixCHSolve(A,b,x)	MatrixSolveCH(A,b,x)

#define MatrixFactorLU(A,d)	(A)->def->factorLU((A)->data,d)
#define MatrixEstconLU(A,d,n,N) (A)->def->estconLU((A)->data,d,n,N)
#define MatrixSolveLU(A,d,b,x)	(A)->def->solveLU((A)->data,d,b,x)
#define MatrixSolveLUM(A,d,x)	(A)->def->solveLUM((A)->data,d,x)
#define MatrixLUFactor(A,d)	MatrixFactorLU(A,d)
#define MatrixLUSolve(A,d,b,x)	MatrixSolveLU(A,d,b,x)

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread TMatrixDef	matrixDef_  [(int) MT_Max];

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		MatrixInit,    (void));
EXTERN( void,		MatrixDone,    (void));

EXTERN( PMatrix,	MatrixNew,     (TMatrixType	type,
					TCount		m,
					TCount		n));

EXTERN( PMatrix,	MatrixResize,  (PMatrix		A,
					TMatrixType	type,
					TCount		m,
					TCount		n,
					TCount		size1,
					TCount		size2));

EXTERN( TValue,		MatrixNorm1,   (PMatrix		A));
EXTERN( TValue,		MatrixNormI,   (PMatrix		A));
EXTERN( TValue,		MatrixNormF,   (PMatrix		A));
EXTERN( TValue,		MatrixNormCol, (PMatrix		A,
					TIndex		j));
EXTERN( TValue,		MatrixNormRow, (PMatrix		A,
					TIndex		i));
EXTERN( PVector,	MatrixGetRow,  (PMatrix		A,
					TIndex		i,
					PVector		v));
EXTERN( PVector,	MatrixGetCol,  (PMatrix		A,
					TIndex		j,
					PVector		v));
EXTERN( void,		MatrixMltRow,  (PMatrix		A,
					TIndex		i,
					TValue		s));
EXTERN( void,		MatrixMltCol,  (PMatrix		A,
					TIndex		j,
					TValue		s));
EXTERN( void,		MatrixMltD,    (PMatrix		A,
					PVector		D,
					TBool		inverse));
EXTERN( void,		MatrixDMlt,    (PVector		D,
					PMatrix		A,
					TBool		inverse));

EXTERN( TBool,		MatrixEquil,   (PMatrix		A,
					PVector        *Sr,
					PVector        *Sc,
					TValue	       *rowcnd,
					TValue	       *colcnd,
					TValue	       *amax));
EXTERN( void,		MatrixScale,   (PMatrix		A,
					PVector		Sr,
					PVector		Sc,
					TValue		rowcnd,
					TValue		colcnd,
					TValue		amax,
					char	       *equed));

EXTERN( PMatrix,	MatrixCopy,    (PMatrix		A,
					PMatrix		R));
EXTERN( PMatrix,	MatrixAdd,     (PMatrix		A,
					PMatrix		B,
					PMatrix		R));
EXTERN( PMatrix,	MatrixSub,     (PMatrix		A,
					PMatrix		B,
					PMatrix		R));
EXTERN( PMatrix,	MatrixMlt,     (PMatrix		A,
					PMatrix		B,
					PMatrix		R));
EXTERN( PMatrix,	MatrixAddMltS2,(PMatrix		A,
					TValue		alpha,
					PMatrix		B,
					TValue		beta,
					PMatrix		R));

EXTERN( PMatrix,	MatrixConvert, (PMatrix		A,
					TMatrixType	to,
					PMatrix		R));

EXTERN( TBool,		MatrixIsSym,   (PMatrix		A));

/*___________________________________________________________________________*/

EXTERN( void,		MatrixDefaults,(PMatrixParams	param));

EXTERN( TBool,		MatrixFactor,  (PMatrixParams	param,
					PFactorData	data,
					PMatrix        *A));

EXTERN( TBool,		MatrixSolve,   (PMatrixParams	param,
					PFactorData	data,
					PMatrix		A,
					PVector		b,
					PVector        *x,
					TMatrixInfo    *info));

#endif	/* MATRIX_H */

/*______________________________ End of File ________________________________*/
