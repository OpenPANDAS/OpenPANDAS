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
 *	Description:	This is the header file for ma_itr.c.
 *
 *	File name:	$RCSfile: ma_itr.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_itr.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_itr.h,v $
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
 * Revision 3.0  1997/08/27 16:51:49  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/26  15:45:34  ellsiepe
 * Speicherung der Daten fuer die Vorkonditionierung in den CSR-Daten
 * (bisher: statische Variable in Modul Matrix; Fehler bei Adaptivitaet!)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.4  1996/07/30  16:54:47  ellsiepe
 * Kommentare / TABs
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  18:59:27  ellsiepe
 * "Taufe"
 *
 * Revision 1.1  1996/02/15  21:31:41  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MA_ITER_H					/* include only once */
#define MA_ITER_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

#ifdef	MA_USE_SPARSKIT

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef enum	_Solver
{
  SL_None,

  SL_CG,				/* Conjugate Gradient		     */
  SL_CGNR,				/* Conjugate Gradient Normal Residual*/
  SL_BCG,				/* Bi-Conjugate Gradient	     */
  SL_DBCG,				/* Bi-Conjugate Gradient part. pivot.*/
  SL_BCGSTAB,				/* Bi-Conjugate Gradient (STABilized)*/
  SL_TFQMR,				/* Transpose Free Quasi Minimal Res. */
  SL_FOM,				/* Full Orthogonalization Method     */
  SL_GMRES,				/* Generalized Minimum RESidual      */
  SL_DQGMRES,				/* Direct version of Quasi GMRES     */

  SL_Max

} TSolver;

typedef enum	_Precond
{
  PC_None,

  PC_ILUT,				/* Incomplete LU fact. w/ Truncation */
  PC_ILUTP,				/* ILUT w/ column pivoting	     */
  PC_ILUD,				/* ILU w/ Diagonal compensation      */
  PC_ILUDP,				/* ILUD w/ column pivoting	     */
  PC_ILUK0,				/* level-k ILU mit lfil=0	     */
  PC_ILUK1,				/* level-k ILU mit lfil=1	     */
  PC_ILUK2,				/* level-k ILU mit lfil=2	     */
  PC_ILUK3,				/* level-k ILU mit lfil=3	     */
  PC_ILUK4,				/* level-k ILU mit lfil=4	     */
  PC_ILUK5,				/* level-k ILU mit lfil=5	     */
  PC_ILUK6,				/* level-k ILU mit lfil=6	     */
  PC_ILUK7,				/* level-k ILU mit lfil=7	     */
  PC_ILUK8,				/* level-k ILU mit lfil=8	     */
  PC_ILUK9,				/* level-k ILU mit lfil=9	     */
  PC_ILUK10,				/* level-k ILU mit lfil=10	     */
  PC_ILUK11,				/* level-k ILU mit lfil=11	     */
  PC_ILUK12,				/* level-k ILU mit lfil=12	     */
  PC_ILUK13,				/* level-k ILU mit lfil=13	     */
  PC_ILUK14,				/* level-k ILU mit lfil=14	     */
  PC_ILUK15,				/* level-k ILU mit lfil=15	     */
  PC_ILUK16,				/* level-k ILU mit lfil=16	     */
  PC_ILUK17,				/* level-k ILU mit lfil=17	     */
  PC_ILUK18,				/* level-k ILU mit lfil=18	     */
  PC_ILUK19,				/* level-k ILU mit lfil=19	     */
  PC_ILUK20,				/* level-k ILU mit lfil=20	     */

  PC_Max

} TPrecond;

typedef struct	_PrecondData
{
  integer	n;			/* Dimension			     */
  doublereal   *alu;			/* Vorkonditionierungsmatrix	     */
  integer      *jlu;			/* faktorisiert, im MSR-Format	     */
  integer      *ju;
  integer	iwk;			/* Gr"osse der Vork.matrix           */
  PPermut	perm;			/* Permutation bei Spaltentausch     */

} TPrecondData, *PPrecondData;

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread char	       *precondName_[(int) SL_Max];
extern	__thread char	       *solverName_ [(int) PC_Max];

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( TBool,		MatrixIterPrecond,     (PMatrix        *A,
						TPrecond	precond,
						doublereal	fillin,
						doublereal	droptol,
						doublereal	permtol));

EXTERN( TBool,		MatrixIterSolve,       (PMatrix		A,
						PVector		b,
						PVector        *x,
						TSolver		slv,
						TCount		krylov,
						TValue		reltol,
						TValue		abstol,
						TCount		limit,
						TCount	       *steps));

#endif	/* MA_USE_SPARSKIT */

#endif	/* MA_ITER_H */

/*______________________________ End of File ________________________________*/
