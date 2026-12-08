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
 *	Module:		Vector
 *	Description:	This is the header file for vector.c.
 *
 *	File name:	$RCSfile: vector.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/vector.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: vector.h,v $
 * Revision 4.0  1999/12/22 11:37:07  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/12/21 12:55:44  ammann
 * Neue Funktionen PermutSave/PermutLoad zum Speichern/Laden von Permutationen
 *
 * Revision 3.2  1999/02/19 16:58:34  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/08/12 08:53:02  ellsiepe
 * Neue Funktion VectorSet zum Setzen aller Komponenten auf einen Wert
 *
 * Revision 3.0  1997/08/27 16:51:57  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.6  1996/07/30  16:05:05  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.5  1996/06/11  13:44:33  ellsiepe
 * Berechnung der gewichteten Normen veraendert; ungew. Normen sind Funktionen
 *
 * Revision 1.4  1996/03/28  18:53:52  ellsiepe
 * Fehlender #include <stdio.h> eingefuegt
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  19:02:14  ellsiepe
 * "Taufe"
 *
 * Revision 1.1  1996/02/15  21:31:41  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef VECTOR_H					/* include only once */
#define VECTOR_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct _Vector		*PVector;
typedef struct _Permut		*PPermut;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "memory.h"
#include <stdio.h>

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Vektor ______________________________________________________*/

typedef struct _Vector
{
  TCount	n;			/* Zahl  der Elemente		     */
  TCount	max_n;			/* Zahl  der Elemente (alloc)	     */
  PValue	ve;			/* Array der Elemente		     */

} TVector;

/*_____________ Permutation _________________________________________________*/

typedef struct _Permut
{
  TCount	n;			/* Zahl  der Elemente		     */
  TCount	max_n;			/* Zahl  der Elemente (alloc)	     */
  PIndex	pe;			/* Array der Elemente		     */

} TPermut;

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*_____________ Vektor-Zugriffe (1..n)_______________________________________*/

#define VectorGetPtr(v,i)	(&(v)->ve[(i)-1])
#define VectorGetVal(v,i)	( (v)->ve[(i)-1])
#define VectorSetVal(v,i,val)	( (v)->ve[(i)-1]  = (val))
#define VectorAddVal(v,i,val)	( (v)->ve[(i)-1] += (val))
#define VectorSubVal(v,i,val)	( (v)->ve[(i)-1] -= (val))
#define VectorMltVal(v,i,val)	( (v)->ve[(i)-1] *= (val))

/*_____________ Permutations-Zugriffe (1..n) ________________________________*/

#define PermutGetVal(p,i)	((p)->pe[(i)-1])
#define PermutSetVal(p,i,val)	((p)->pe[(i)-1] = (val))

/*_____________ Gueltigkeiten _______________________________________________*/

#define VectorValid(v)		(v && v->n && v->ve)
#define PermutValid(p)		(p && p->n && p->pe)

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

/*_____________ Vektor-Operationen __________________________________________*/

EXTERN( PVector,	VectorResize,  (PVector		v,
					TCount		n));
#define			VectorNew(n)	VectorResize(NULL,n)

#define			VectorFree(v)	{ if (v) {Free(v->ve); Free(v);} }

EXTERN( PVector,	VectorCopy,    (PVector		v,
					PVector		r));

EXTERN( void,		VectorSet,     (PVector		v,
					TValue		val));
#define			VectorZero(v)	VectorSet(v, ZERO)
EXTERN( TValue,		VectorDot,     (PVector		v1,
					PVector		v2));

EXTERN( void,       VectorNormalise2,   (PVector    v1));

EXTERN( TValue,		VectorNorm1,   (PVector		v)); /* sum_i |x[i]| */
EXTERN( TValue,		VectorNorm2,   (PVector		v)); /* eukl. Norm   */
EXTERN( TValue,		VectorNormI,   (PVector		v)); /* max_i |x[i]| */

EXTERN( TValue,		VectorNorm1S,  (PVector		v,
					PVector		s,
					TValue		small));
EXTERN( TValue,		VectorNorm2S,  (PVector		v,
					PVector		s,
					TValue		small));
EXTERN( TValue,		VectorNormIS,  (PVector		v,
					PVector		s,
					TValue		small));

EXTERN( PVector,	VectorAdd,     (PVector		v1,
					PVector		v2,
					PVector		r));
EXTERN( PVector,	VectorAddS,    (PVector		v1,
					TValue		s,
					PVector		v2,
					PVector		r));
EXTERN( PVector,	VectorSub,     (PVector		v1,
					PVector		v2,
					PVector		r));
EXTERN( void,		VectorMltS,    (PVector		v,
					TValue		s));
#define			VectorSMlt(s,v) VectorMltS(v,s)
#define			VectorMult(v,s) VectorMltS(v,s)

EXTERN( PVector,	VectorSubMltS2, (TValue      alpha,
                    PVector		v1,
                    TValue      beta,
                    PVector		v2,
                    PVector		r));

EXTERN( PVector,	VectorAddMltS2, (TValue      alpha,
                    PVector		v1,
                    TValue      beta,
                    PVector		v2,
                    PVector		r));

EXTERN( PVector,	VectorScale,   (PVector		diag,
					PVector		v,
					PVector		r));

/*_____________ I/O-Operationen _____________________________________________*/

EXTERN( TBool,		VectorSave,    (FILE	       *f,
					PVector		v,
					char	       *ident,
					TBool		binary));

EXTERN( TBool,		VectorLoad,    (FILE	       *f,
					PVector        *v,
					TBool		binary));

/*_____________ Permutations-Operationen ____________________________________*/

EXTERN( PPermut,	PermutResize,  (PPermut		p,
					TCount		n));

#define			PermutNew(n)	PermutResize(NULL, n)

#define			PermutFree(p)	{ if (p) { Free(p->pe); Free(p); } }

EXTERN( void,		PermutIdent,   (PPermut		p));

#define			PermutIdentity(p)	PermutIdent(p)

EXTERN( PPermut,	PermutCopy,    (PPermut		p,
					PPermut		r));
EXTERN( PPermut,	PermutInvert,  (PPermut		p));

/*_____________ Permutations-Operationen auf Vektoren _______________________*/

EXTERN( PVector,	PermutVector,  (PPermut		p,
					PVector		v,
					PVector		r));

EXTERN( PVector,	PermutVecInv,  (PPermut		p,
					PVector		v,
					PVector		r));

/*_____________ I/O-Operationen _____________________________________________*/

EXTERN( TBool,		PermutSave,    (FILE	       *f,
					PPermut		p,
					char	       *ident,
					TBool		binary));

EXTERN( TBool,		PermutLoad,    (FILE	       *f,
					PPermut        *p,
					TBool		binary));

#endif	/* VECTOR_H */

/*______________________________ End of File ________________________________*/
