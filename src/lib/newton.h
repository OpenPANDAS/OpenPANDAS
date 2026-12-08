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
 *	Module:		Newton
 *	Description:	This is the header file for newton.c.
 *
 *	File name:	$RCSfile: newton.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/newton.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: newton.h,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.5  1999/12/21 12:56:24  ammann
 * Neue Funktionen NewtonSave/NewtonLoad zum Speichern aller Newton-Daten
 *
 * Revision 3.4  1999/02/19 16:58:27  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.3  1998/07/21 17:48:44  ellsiepe
 * Neue Methode 'search' im Newton-Verfahren fuer Strahl-Suche (LineSearch)
 *
 * Revision 3.2  1998/06/04 15:10:01  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.1  1997/10/06 16:16:09  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:11:51  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Speicherstatistik: Verwendung von MemENTER/MemLEAVE fuer Zuordnung
 *
 * Revision 3.0  1997/08/27 16:51:52  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/04/15  09:46:14  ellsiepe
 * Korrektur des RCS-Headers (fehlende Schluesselworte)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.8  1997/04/01  16:04:48  ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.7  1996/11/11  19:40:18  ellsiepe
 * Korrektur: Fehler-Abfrage von FCN und JAC direkt nach dem Aufruf
 * Neue Info: NI_FcnBreakdown und NI_JacBreakdown
 *
 * Revision 1.6  1996/07/30  17:06:02  ellsiepe
 * Kommentare / TABs
 * Keine globale PARAM-Variable mehr, sondern formaler Parameter in Newton()
 *
 * Revision 1.5  1996/06/11  13:45:19  ellsiepe
 * Neue Konvergenzkriterien mit Konvergenzrate nach Hairer
 * Komponentenweise gewichtete Normen mit den komponentenweisen Toleranzen
 * Neuer Parameter 'kappa': Toleranzfaktor gg"u. DAE-Solver-Toleranz
 * Skalierte lineare Systeme nun richtig! (Parameter diag)
 *
 * Revision 1.4  1996/05/10  12:33:17  ellsiepe
 * Neues Flag "min1n": soll immer mind. 1 Newton-Schritt ausgefuehrt
 * werden (auch wenn das Startresiduum klein ist)?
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

#ifndef NEWTON_H					/* include only once */
#define NEWTON_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "vector.h"
#include "matrix.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Residuum, d.h. Funktion F(x) des NLGS _______________________*/

typedef TBool		(*FResidual)   (Pointer		user,
					PVector		x,
					PVector        *res);

/*_____________ Jacobi-Matrix, d.h. Ableitung dF/dx(x) = F'(x) ______________*/

typedef TBool		(*FJacobian)   (Pointer		user,
					PVector		x,
					PMatrix        *jac);

/*_____________ Strahl-Suche, d.h. Bestimmung der Schrittweite ______________*/

typedef TBool		(*FLineSearch) (Pointer		user,
					PVector		x,
					PVector		dx,
					TValue	       *alpha);

/*_____________ L"oser f"ur lineare Gleichungssysteme _______________________*/

typedef TBool		(*FLinFactor)  (PMatrixParams	param,
					PFactorData	data,
					PMatrix        *A);

typedef TBool		(*FLinSolve)   (PMatrixParams	param,
					PFactorData	data,
					PMatrix		A,
					PVector		b,
					PVector        *x,
					TMatrixInfo    *info);

/*_____________ Struktur mit Parametern _____________________________________*/

typedef struct	_NewtonData
{
  TMatrixParams linpar;			/* Parameter fuer linearen Loeser  i */
  TFactorData	lindat;			/* Daten     fuer linearen Loeser  o */
  FLinFactor	linfac;			/* Linearer Faktorisierer	   i */
  FLinSolve	linslv;			/* Linearer L"oser          	   i */

  FResidual	fcn;			/* Funktion  F(x)		   i */
  FJacobian	jac;			/* Ableitung F'(x)		   i */
  FLineSearch	search;			/* Strahlsuche			   i */

  TBool     numtan;         /* global numeric tangent? */
  TValue    numtaneps;      /* epsilon for numtan (global)   */

  TBool     numloctan;      /* local numeric tangent? */
  TValue    numloctaneps;   /* epsilon for numtan (local)     */
  
  TValue	reltol;			/* relative Toleranz Resid.	   i */
  TValue	abstol;			/* absolute Toleranz Resid.	   i */
  TValue	kappa;			/* Toleranz-Faktor		   i */
  TValue	jacthresh;		/* Schwellwert f. neues JAC	   i */

  TBool		minonestep;		/* immer mind. ein Schritt?	   i */
  TBool		simplified;		/* Vereinfachtes Newton-V.?	   i */
  TCount	steps_max;		/* Maximalzahl Newton-Schritte	   i */

  TBool		screen;			/* Ausgaben auf den Bildschirm?    i */
  TCount	steps;			/* Anzahl Newton-Schritte	   o */
  TCount	fevs;			/* Anzahl F -Auswertungen	   o */
  TCount	jevs;			/* Anzahl F'-Auswertungen	   o */

  /*		Interne Daten						     */

  PVector	r;			/* Residuum F(x)		     */
  PVector	dx;			/* Update    dx			     */

} TNewtonData, *PNewtonData;

/*_____________ Fehlermeldungen _____________________________________________*/

typedef enum
{
  NI_Ok,

  NI_TooManySteps,
  NI_TooSmallTolerance,
  NI_DivergenceResidual,
  NI_DivergenceUpdate,
  NI_FcnBreakdown,
  NI_JacBreakdown,
  NI_LinTooManySteps,
  NI_LinBreakdown,
  NI_UserBreak,

  NI_Max

} TNewtonInfo;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		NewtonInit,    (PNewtonData	data));
EXTERN( void,		NewtonDone,    (PNewtonData	data));

EXTERN( TBool,		NewtonSolve,   (PNewtonData	data,	/* Parameter */
					Pointer		user,	/* User-Daten*/
					PVector		x,	/* Start/Lsg.*/
					PVector		scal,	/* Skal. Norm*/
					PMatrix        *A,	/* F'(x)     */
					TBool	       *jacok,	/* F'(x) ok? */
					TValue	       *eta,	/* Konv.mass */
					TNewtonInfo    *info)); /* Fehlerinfo*/

EXTERN( void,		NewtonPrint,   (PNewtonData	data,
					TNewtonInfo	info));

EXTERN( TBool,		NewtonSave,    (FILE	       *f,
					PNewtonData	data,
					TBool		binary));
EXTERN( TBool,		NewtonLoad,    (FILE	       *f,
					PNewtonData	data,
					TBool		binary));

#endif	/* NEWTON_H */

/*______________________________ End of File ________________________________*/
