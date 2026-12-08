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
 *	Module:		Eigen
 *	Description:	This is the header file for eigen.c.
 *
 *	File name:	$RCSfile: eigen.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy2/eigen.h,v $
 *	Author:		Gernot Eipper
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:13 $
 *
 *---------------------------------------------------------------------------*
 * $Log: eigen.h,v $
 * Revision 4.0  1999/12/22 11:37:13  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 17:07:47  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:46  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.6  1996/12/10  17:21:34  ellsiepe
 * Includes: Einbindung von global.h und tensor.h
 *
 * Revision 1.5  1996/11/26  13:46:32  eipper
 * Neu: TensorSpec3 (Dimension der Tensoren immer 3, auch fuer DIM=2, Plastiz.)
 *
 * Revision 1.4  1996/08/15  11:37:48  eipper
 * TensOut4 entfernt (nun in tensor.[ch] entspr. Funktion vorhanden)
 *
 * Revision 1.3  1996/07/30  08:21:45  ellsiepe
 * Formatierungen / Kommentare / TABs statt BLANKs
 *
 * Revision 1.2  1996/06/12  09:12:55  eipper
 * Dokumentation
 *
 * Revision 1.1  1996/06/10  13:16:16  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef EIGEN_H						/* include only once */
#define EIGEN_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "tensor.h"
#include "vector.h"
/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*___ Spektrale Zerlegung eines Tensors in Eigenwerte und Eigentensoren _____*/

EXTERN( TBool,	TensorSpec,    (PTensor		B,    /* Deformationstensor B*/
				TValue	       *lam1, /* 1. Eigenwert	von B*/
				TValue	       *lam2, /* 2. Eigenwert	von B*/
				TValue	       *lam3, /* 3. Eigenwert	von B*/
				PTensor        *N1,   /* 1. Eigentensor zu  B*/
				PTensor        *N2,   /* 2. Eigentensor zu  B*/
				PTensor        *N3)); /* 3. Eigentensor zu  B*/

/*___ Vorwaertstransport der Ableitung von M nach C auf die Mom.konf. _______*/

EXTERN( TBool,	TensorDeriv,   (TValue		lam1, /* 1. Eigenwert	von B*/
				TValue		lam2, /* 2. Eigenwert	von B*/
				TValue		lam3, /* 3. Eigenwert	von B*/
				PTensor		N1,   /* 1. Eigentensor zu  B*/
				PTensor		N2,   /* 2. Eigentensor zu  B*/
				PTensor		N3,   /* 3. Eigentensor zu  B*/
				PTensor        *dM1,  /* Abl. von M nach C u.*/
				PTensor        *dM2,  /* Vorw.transp. auf Mk */
				PTensor        *dM3));/* M = Eig.ten.b. zu C */


/*___ Spektrale Zerlegung eines Tensors in Eigenwerte und Eigentensoren _____*/

EXTERN( TBool,	TensorSpec3,   (PTensor		B,    /* Deformationstensor B*/
				TValue	       *lam1, /* 1. Eigenwert	von B*/
				TValue	       *lam2, /* 2. Eigenwert	von B*/
				TValue	       *lam3, /* 3. Eigenwert	von B*/
				PTensor        *N1,   /* 1. Eigentensor zu  B*/
				PTensor        *N2,   /* 2. Eigentensor zu  B*/
				PTensor        *N3)); /* 3. Eigentensor zu  B*/

/*new*/
EXTERN( TBool,	TensorSpec4,    (PTensor		A,   
				PTensor        D,   /* eigenvalue [lam1, lam2, lam3] lam1>lam2>lam3*/
				PTensor        R)); /* corresponding rotation tensor [n1,n2,n3]*/

					

				

#endif	/* EIGEN_H */

/*______________________________ End of File ________________________________*/
