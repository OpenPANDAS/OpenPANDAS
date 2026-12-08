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
 *	Module:		Tensor
 *	Description:	This is the header file for tensor.c.
 *
 *	File name:	$RCSfile: tensor.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/tensor.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: tensor.h,v $
 * Revision 4.0  1999/12/22 11:37:07  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/10/28 11:25:28  ammann
 * 2 neue Funktionen 'TensorMlt2Coss' und 'TensorMlt2Cosb' (Wolfram Volk)
 *
 * Revision 3.2  1999/02/19 16:58:32  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1997/10/06 16:16:11  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:11:52  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Speicherstatistik: Verwendung von MemENTER/MemLEAVE fuer Zuordnung
 *
 * Revision 3.0  1997/08/27 16:51:56  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.12  1997/04/03  16:31:29	ellsiepe
 * Neue Funktionen TensorMlt42 und -24 (von D. Mahnkopf)
 *
 * Revision 1.11  1997/04/01  15:18:53	ellsiepe
 * 5-stufige Tensoren (W. Volk)
 *
 * Revision 1.10  1996/11/12  11:04:07	ellsiepe
 * Schneller Zugriff auf 3- und 4-stufige Tensoren (wenn nicht -DEBUG)
 *
 * Revision 1.9  1996/08/29  15:58:06  ellsiepe
 * Ueberschrift ueber der Typ-Definition
 *
 * Revision 1.8  1996/08/21  14:53:22  ellsiepe
 * Bug in den TensorXXXVal2 Macros: i und j vertauscht (gef. von Dirk!)
 *
 * Revision 1.7  1996/08/09  21:00:39  ellsiepe
 * Operationen mit E^3: TensorE3Mlt1, TensorE3Mlt2, TensorXXXVal3 (Wolfram)
 *
 * Revision 1.6  1996/08/09  18:56:12  ellsiepe
 * Neue Funktion TensorDevInv zur Berechnung des Deviators + Invarianten
 * Schneller Zugriff auf 2-stufige Tensoren, wenn ohne -DEBUG
 * Makros aufgeraeumt
 *
 * Revision 1.5  1996/07/30  16:05:28  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.4  1996/06/11  13:42:43  ellsiepe
 * Neue Funktion TensorInit; Fundamentaltensoren Id_, Id4_, ... global
 *
 * Revision 1.3  1996/05/15  14:31:51  ellsiepe
 * Neue Funktionen TensorAddMltS1 und TensorAddMltS2
 *
 * Revision 1.2  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.1  1996/03/25  19:03:52  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef TENSOR_H					/* include only once */
#define TENSOR_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct _Tensor	*PTensor;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "memory.h"
#include <stdio.h>

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*------------- Tensor (beliebige Dimension und Stufenzahl) -----------------*/

typedef struct _Tensor
{
  TIndex	dim;			/* Dimension 2 oder 3		     */
  TIndex	n[6];			/* n[i]=3^i			     */
  TCount	s;			/* Stufenzahl			     */
  PValue	data;			/* Datenfeld			     */

} TTensor;

typedef TValue		TTensor2[3][3];		/* Schneller Zugriff	     */
typedef TTensor2       *PTensor2;		/* auf 2-stufige Tensoren    */

typedef TValue		TTensor3[3][3][3];	/* Schneller Zugriff	     */
typedef TTensor3       *PTensor3;		/* auf 3-stufige Tensoren    */

typedef TValue		TTensor4[3][3][3][3];	/* Schneller Zugriff	     */
typedef TTensor4       *PTensor4;		/* auf 4-stufige Tensoren    */

typedef TValue		TTensor5[3][3][3][3][3];/* Schneller Zugriff	     */
typedef TTensor5       *PTensor5;		/* auf 5-stufige Tensoren    */

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*_____________ Tensoren ____________________________________________________*/

#define TensorNew1(dim)		TensorNew(dim,1)
#define TensorNew2(dim)		TensorNew(dim,2)
#define TensorNew3(dim)		TensorNew(dim,3)
#define TensorNew4(dim)		TensorNew(dim,4)
#define TensorNew5(dim)		TensorNew(dim,5)

#define TensorGetVal1(T,i)	(T)->data[(i)-1]		/* T[i]      */
#define TensorSetVal1(T,i,val)	(T)->data[(i)-1]  = (val)	/* T[i]  = v */
#define TensorAddVal1(T,i,val)	(T)->data[(i)-1] += (val)	/* T[i] += v */
#define TensorMltVal1(T,i,val)	(T)->data[(i)-1] *= (val)	/* T[i] *= v */

#ifndef EBUG			/* Kein DEBUG? Dann schneller Zugriff!!      */

#define TensorData2(T)			(*((PTensor2)(T)->data))
#define TensorGetVal2(T,i,j)		\
	TensorData2(T)[(i)-1][(j)-1]
#define TensorSetVal2(T,i,j,val)	\
	TensorData2(T)[(i)-1][(j)-1]  = (val)
#define TensorAddVal2(T,i,j,val)	\
	TensorData2(T)[(i)-1][(j)-1] += (val)
#define TensorMltVal2(T,i,j,val)	\
	TensorData2(T)[(i)-1][(j)-1] *= (val)

#define TensorData3(T)			(*((PTensor3)(T)->data))
#define TensorGetVal3(T,i,j,k)		\
	TensorData3(T)[(i)-1][(j)-1][(k)-1]
#define TensorSetVal3(T,i,j,k,val)	\
	TensorData3(T)[(i)-1][(j)-1][(k)-1]  = (val)
#define TensorAddVal3(T,i,j,k,val)	\
	TensorData3(T)[(i)-1][(j)-1][(k)-1] += (val)
#define TensorMltVal3(T,i,j,k,val)	\
	TensorData3(T)[(i)-1][(j)-1][(k)-1] *= (val)

#define TensorData4(T)			(*((PTensor4)(T)->data))
#define TensorGetVal4(T,i,j,k,l)		\
	TensorData4(T)[(i)-1][(j)-1][(k)-1][(l)-1]
#define TensorSetVal4(T,i,j,k,l,val)	\
	TensorData4(T)[(i)-1][(j)-1][(k)-1][(l)-1]  = (val)
#define TensorAddVal4(T,i,j,k,l,val)	\
	TensorData4(T)[(i)-1][(j)-1][(k)-1][(l)-1] += (val)
#define TensorMltVal4(T,i,j,k,l,val)	\
	TensorData4(T)[(i)-1][(j)-1][(k)-1][(l)-1] *= (val)

#define TensorData5(T)			(*((PTensor5)(T)->data))
#define TensorGetVal5(T,i,j,k,l,m)		  \
	TensorData5(T)[(i)-1][(j)-1][(k)-1][(l)-1][(m)-1]
#define TensorSetVal5(T,i,j,k,l,m,val)	  \
	TensorData5(T)[(i)-1][(j)-1][(k)-1][(l)-1][(m)-1]  = (val)
#define TensorAddVal5(T,i,j,k,l,m,val)	  \
	TensorData5(T)[(i)-1][(j)-1][(k)-1][(l)-1][(m)-1] += (val)
#define TensorMltVal5(T,i,j,k,l,m,val)	  \
	TensorData5(T)[(i)-1][(j)-1][(k)-1][(l)-1][(m)-1] *= (val)

#endif	/* !EBUG */

#define TensorGetVal(T,i,j)	TensorGetVal2(T,i,j)
#define TensorSetVal(T,i,j,val) TensorSetVal2(T,i,j,val)

#define TensorDot(A,B)		TensorSProd(A,B)
#define TensorNorm(T)		sqrt(TensorDot(T,T))

#define TensorTrans2(T,R)	TensorTrans(T,1,2,R)

#define TensorTrace(T)		TensorInv1(T)
#define TensorDet(T)		TensorInv3(T)

/*_____________ Vektoren = 1-stufige Tensoren _______________________________*/

#define VektorNew(dim)		TensorNew1(dim)
#define VektorGetVal(T,i)	TensorGetVal1(T,i)
#define VektorSetVal(T,i,val)	TensorSetVal1(T,i,val)
#define VektorAddVal(T,i,val)	TensorAddVal1(T,i,val)
#define VektorMltVal(T,i,val)	TensorMltVal1(T,i,val)

#define VektorDot(A,B)		TensorSProd(A,B)

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread PTensor		Id_;		/* 2-st. Einheitstensor		     */
extern	__thread PTensor		Id4_;		/* 4-st. Einheitstensor: (I x I)^T23 */
extern	__thread PTensor		Id4S_;		/* 4-st. Spurbildner   : (I x I)     */
extern	__thread PTensor		Id4T_;		/* 4-st. Transponierer : (I x I)^T13 */
extern	__thread PTensor		Id4Sym_;	/* 4-st. Symm-Bildner  :.5(Id4S+Id4T)*/
extern	__thread PTensor		Id4Skw_;	/* 4-st. Skew-Bildner  :.5(Id4S-Id4T)*/
extern	__thread PTensor		Id4Dev_;	/* 4-st. Devitator     : (Id4_-1/3Id4S)*/

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		TensorInit,    (void));
EXTERN( void,		TensorDone,    (void));

EXTERN( PTensor,	TensorNew,     (TCount		dim,	/* Dimension */
					TCount		s));	/* Stufenzahl*/

#define			TensorFree(T)	{ if (T) {Free(T->data); Free(T);} }

#ifdef	EBUG

EXTERN( TValue,		TensorGetVal2, (PTensor		T,	/* T[i,j]    */
					TIndex		i,
					TIndex		j));

EXTERN( void,		TensorSetVal2, (PTensor		T,	/* T[.]  = v */
					TIndex		i,
					TIndex		j,
					TValue		val));

EXTERN( void,		TensorAddVal2, (PTensor		T,	/* T[.] += v */
					TIndex		i,
					TIndex		j,
					TValue		val));

EXTERN( void,		TensorMltVal2, (PTensor		T,	/* T[.] *= v */
					TIndex		i,
					TIndex		j,
					TValue		val));

EXTERN( TValue,		TensorGetVal3, (PTensor		T,	/* T[i,j,k]  */
					TIndex		i,
					TIndex		j,
					TIndex		k));

EXTERN( void,		TensorSetVal3, (PTensor		T,	/* T[.]  = v */
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TValue		val));

EXTERN( void,		TensorAddVal3, (PTensor		T,	/* T[.] += v */
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TValue		val));

EXTERN( void,		TensorMltVal3, (PTensor		T,	/* T[.] *= v */
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TValue		val));

EXTERN( TValue,		TensorGetVal4, (PTensor		T,	/* T[i,j,k,l]*/
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TIndex		l));

EXTERN( void,		TensorSetVal4, (PTensor		T,	/* T[.]  = v */
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TIndex		l,
					TValue		val));

EXTERN( void,		TensorAddVal4, (PTensor		T,	/* T[.] += v */
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TIndex		l,
					TValue		val));

EXTERN( void,		TensorMltVal4, (PTensor		T,	/* T[.] *= v */
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TIndex		l,
					TValue		val));

EXTERN( TValue,		TensorGetVal5, (PTensor		T,	/* T[i,j,k,l]*/
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TIndex		l,
					TIndex		m));

EXTERN( void,		TensorSetVal5, (PTensor		T,	/* T[.]  = v */
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TIndex		l,
					TIndex		m,
					TValue		val));

EXTERN( void,		TensorAddVal5, (PTensor		T,	/* T[.] += v */
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TIndex		l,
					TIndex		m,
					TValue		val));

EXTERN( void,		TensorMltVal5, (PTensor		T,	/* T[.] *= v */
					TIndex		i,
					TIndex		j,
					TIndex		k,
					TIndex		l,
					TIndex		m,
					TValue		val));

#endif	/* EBUG */

EXTERN( PTensor,	TensorMltS,    (PTensor		T,	/* R=T*s     */
					TValue		s,
					PTensor		R));

#define			TensorSMlt(s,T,R) \
			TensorMltS(T,s,R)			/* R=s*T     */

EXTERN( PTensor,	TensorAdd,     (PTensor		A,	/* R=A+B     */
					PTensor		B,
					PTensor		R));

EXTERN( PTensor,	TensorAddMltS1,(TValue		a,	/* R=aA+B    */
					PTensor		A,
					PTensor		B,
					PTensor		R));

EXTERN( PTensor,	TensorAddMltS2,(TValue		a,	/* R=aA+bB   */
					PTensor		A,
					TValue		b,
					PTensor		B,
					PTensor		R));

EXTERN( PTensor,	TensorAddMltS5,(TValue		a,	/* R=aA+...+eE */
					PTensor		A,
					TValue		b,
					PTensor		B,
					TValue		c,
					PTensor		C,
					TValue		d,
					PTensor		D,
					TValue		e,
					PTensor		E,
					PTensor		R));

EXTERN( PTensor,	TensorSub,     (PTensor		A,	/* R=A-B     */
					PTensor		B,
					PTensor		R));

EXTERN( PTensor,	TensorMlt1,    (PTensor		A,	/* R=A.B     */
					PTensor		B,
					PTensor		R));

EXTERN( PTensor,	TensorMlt2,    (PTensor		A,	/* R=A:B     */
					PTensor		B,
					PTensor		R));

EXTERN( PTensor,	TensorMlt2Coss,(PTensor		A,	/* R=A:B     */
					PTensor		B,
					PTensor		R));

EXTERN( PTensor,	TensorMlt2Cosb,(PTensor		A,	/* R=A:B     */
					PTensor		B,
					PTensor		R));

EXTERN( PTensor,	TensorMlt42,   (PTensor		A,	/* R=A.B     */
					TIndex		a,	/* A->s=4    */
					PTensor		B,	/* B->s=2    */
					TIndex		b,
					PTensor		R));
EXTERN( PTensor,	TensorMlt24,   (PTensor		A,	/* R=A.B     */
					TIndex		a,	/* A->s=4    */
					PTensor		B,	/* B->s=2    */
					TIndex		b,
					PTensor		R));
								/*   3	     */
EXTERN( PTensor,	TensorE3Mlt1,  (PTensor		A,	/* R=E.A     */
					PTensor		R));
								/*   3	     */
EXTERN( PTensor,	TensorE3Mlt2,  (PTensor		A,	/* R=E:A     */
					PTensor		R));

EXTERN( TValue,		TensorSProd,   (PTensor		A,	/* r=A*B     */
					PTensor		B));

EXTERN( PTensor,	TensorTrans,   (PTensor		A,	/* R=A^T     */
					TIndex		one,
					TIndex		two,
					PTensor		R));

EXTERN( PTensor,	TensorInvert,  (PTensor		A,	/* R=A^-1    */
					PTensor		R));

EXTERN( PTensor,	TensorCopy,    (PTensor		A,	/* R=A	     */
					PTensor		R));

EXTERN( PTensor,	TensorZero,    (PTensor		R));	/* R=0	     */

EXTERN( PTensor,	TensorIdent,   (PTensor		R));	/* R=I	     */

EXTERN( TValue,         TensorNorm1,   (PTensor         T));    /* VektorNorm*/

EXTERN( TValue,		TensorInv1,    (PTensor		T));	/* 1.Invar.  */

EXTERN( TValue,		TensorInv2,    (PTensor		T));	/* 2.Invar.  */

EXTERN( TValue,		TensorInv3,    (PTensor		T));	/* 3.Invar.  */

EXTERN( PTensor,	TensorDev,     (PTensor		T,	/* R=dev(T)  */
					PTensor		R));

EXTERN( PTensor,	TensorDevInv,  (PTensor		T,	/* R=dev(T)  */
					PTensor		R,
					TValue	       *inv1,	/* 1. Invar. */
					TValue	       *invd2,	/*-2. dev.I. */
					TValue	       *invd3));/* 3. dev.I. */

EXTERN( PTensor,	TensorDyadic,  (PTensor		A,	/* R=A dyad B*/
					PTensor		B,
					PTensor		R));

EXTERN( PTensor,	TensorDyadicT23,(PTensor	A,	/* R=A dyad B*/
					 PTensor	B,	/* T^23      */
					 PTensor	R));

EXTERN( PTensor,	TensorDyadicT24,(PTensor        A,      /* R=A dyad B*/
                                         PTensor        B,      /* T^24      */
                                         PTensor        R));

EXTERN( PTensor,        TensorDyadicT13,(PTensor        A,      /* R=A dyad B*/
                                         PTensor        B,      /* T^13      */
                                         PTensor        R));

EXTERN( void,		TensorOutput,  (FILE	       *f,
					char	       *s,
					PTensor		T));
					
EXTERN( PTensor,		TensorCofactor,  (PTensor	       A,		/*R=cof A*/
					PTensor		R));
					

#endif	/* TENSOR_H */

/*______________________________ End of File ________________________________*/
