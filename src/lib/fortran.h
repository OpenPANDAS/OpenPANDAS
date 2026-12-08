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
 *	Module:		Fortran
 *	Description:	This is the header file for fortran.c.
 *
 *	File name:	$RCSfile: fortran.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/fortran.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: fortran.h,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 16:57:56  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:47  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.2  1996/11/12  11:03:25  ellsiepe
 * Neue Funktion dmessage zur Ausgabe von Meldungen von FORTRAN aus
 *
 * Revision 1.1  1996/08/01  09:42:20  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef FORTRAN_H					/* include only once */
#define FORTRAN_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "mesh.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#ifdef	AIX

#define		DOUTPUT		doutput
#define		DMESSAGE	dmessage
#define		ECNT		ecnt
#define		EIDX		eidx
#define		NCNT		ncnt
#define		DCNT		dcnt
#define		GCNT		gcnt
#define		GPNT		gpnt
#define		SFCT		sfct

#else

#define		DOUTPUT		doutput_
#define		DMESSAGE	dmessage_
#define		ECNT		ecnt_
#define		EIDX		eidx_
#define		NCNT		ncnt_
#define		DCNT		dcnt_
#define		GCNT		gcnt_
#define		GPNT		gpnt_
#define		SFCT		sfct_

#endif

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*_____________ Externe C-Routinen fuer FORTRAN _____________________________*/

EXTERN( void,	DOUTPUT,       (char		*str)); /* Zeichenfolge     i*/
							/* Ende-Markierung   */
							/* ist String '-0-'!!*/

EXTERN( void,	DMESSAGE,	(char		*str)); /* Zeichenfolge     i*/
							/* Ende-Markierung   */
							/* ist String '-0-'!!*/

EXTERN( int,	ECNT,	       (void));			/* Netz-Elementzahl  */

EXTERN( int,	EIDX,	       (PElem		elem)); /* Element	    i*/

EXTERN( int,	NCNT,	       (PElem		elem,	/* Element	    i*/
				int		*d));	/* Nummer DOF	    i*/

EXTERN( int,	DCNT,	       (PElem		elem,	/* Element	    i*/
				int		*n));	/* Nummer Knoten    i*/

EXTERN( int,	GCNT,	       (PElem		elem,	/* Element	    i*/
				int		*ord)); /* Nummer Quadr.ord i*/

EXTERN( void,	GPNT,	       (PElem		elem,	/* Element	    i*/
				int		*ord,	/* Nummer Quadr.ord i*/
				int		*num,	/* Nummer Gauss-Kn. i*/
				double		*u,	/* Position u lok.  o*/
				double		*v,	/* Position v lok.  o*/
				double		*wgt)); /* Gewicht	    o*/

EXTERN( void,	SFCT,	       (PElem		elem,	/* Element	    i*/
				int		*d,	/* Nummer DOF	    i*/
				double		*u,	/* Position u lok.  i*/
				double		*v,	/* Position v lok.  i*/
				double		*x,	/* Position x glb.  o*/
				double		*y,	/* Position y glb.  o*/
				double		*det,	/* Jacobi-Determ.   o*/
				double		*ff,	/* Werte  Formfkt.  o*/
				double		*fx,	/* Abl. x Formfkt.  o*/
				double		*fy));	/* Abl. y Formfkt.  o*/

#endif	/* FORTRAN_H */

/*______________________________ End of File ________________________________*/
