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
 *	Module:		DaeLocal
 *	Description:	This is the header file for daelocal.c.
 *
 *	File name:	$RCSfile: daelocal.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/daelocal.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:03 $
 *
 *---------------------------------------------------------------------------*
 * $Log: daelocal.h,v $
 * Revision 4.0  1999/12/22 11:37:03  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/02/19 16:57:47  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.3  1999/02/02 09:43:15  ammann
 * Namesaenderung: MAX_S -> MAX_STAGES (wegen UG-Schnittstelle)
 *
 * Revision 3.2  1998/02/26 20:41:24  ellsiepe
 * Neuer Funktionszeiger TLocDaeData.fcn.nst fuer Newton-Startwertuebergabe
 *
 * Revision 3.1  1997/10/06 16:16:02  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 14:59:35  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 *
 * Revision 3.0  1997/08/27 16:51:46  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/14  14:00:12  ellsiepe
 * Einbindung von Rosenbrock-Wanner-Verfahren (ROW), Test-Version! Buggy!
 * Abspeichern/Laden des internen Status mit LocDaeSave/Load
 * Daten des lokalen Newton-Verfahrens als static-Variable im Modul
 *
 * Revision 2.1  1997/04/15  20:58:42  ellsiepe
 * Ueberarbeitung der Module Main, DaeSolve und DaeLocal
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.2  1997/04/07  14:22:59  ellsiepe
 * Aufteilung der Initialisierung in zwei Teile:
 * - LocDaeInit1 fuer statische Daten und Macros
 *   (Aufruf bei der Initialisierung der Physik)
 * - LocDaeInit2 fuer dynamische Daten, Speicherallokierung
 *   (Aufruf bei der ersten Auswertung des Physik-Residuums)
 *
 * Revision 1.1  1997/04/01  16:28:19  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef DAELOCAL_H					/* include only once */
#define DAELOCAL_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "daesolve.h"
#include "mesh.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Newton-Startwert von ausserhalb des Loesers setzen __________*/

typedef TBool (*FDaeNST)       (PInfo		info,	/* Zusatz-Info	    i	*/
				TValue		t,						/* Zeit		    i		*/
				PVector		z);						/* Startwert Stufe  o	*/

/*_____________ Funktions-Zeiger ____________________________________________*/

typedef struct _LocalFcnData
{
  FDaeNST	nst;			/* Newton-Startwert setzen	     */
  FDaeFCN	fcn;			/* Funktion F(t,q,q')		     */
  FDaeJAC	jac;			/* Tangente			     */
  FDaeRHS	rhs;			/* Rechte Seite  fuer ROW	     */
  FDaeDFT	dft;			/* Zeitableitung fuer ROW	     */

} TLocalFcnData, *PLocalFcnData;

/*_____________ Vektorielle Daten ___________________________________________*/

typedef struct	_LocalVecData
{
  /*		System-Zustand (t,q,q')					     */

  TCount	n;			/* Dimension des DAE-Systems	     */
  PVector	q;			/* L"osung   q_n                     */
  PVector	qp;			/* Ableitung q_n'		     */

  /*		Stufen-Groessen (NUR "y-Version"!)			     */

  PVector	qs;			/* Stufengroessen     Q_ni, q_{n+1}  */
  PVector	qps[MAX_STAGES];	/* Stufenableitungen  Q_ni'	     */
  PVector	z;			/* Q_ni - y_n			     */
  PVector	g;			/* h * SUM a_ij Q_nj'		     */

  /*		Jacobi-Matrix und Skalierung				     */

  PMatrix	jac;
  PVector	qtol;			/* Toleranz-Skalierung Q-Gleichungen */
  PVector	diag;			/* Diagonal-Skalierung LGS	     */

  PVector	dft;			/* Zeitableitung dF/dt		     */

} TLocalVecData, *PLocalVecData;

/*_____________ Daten fuer den DAE-Solver auf Element-Ebene _________________*/

typedef struct _LocDaeData
{
  PNewtonData	newton;			/* Parameter fuer Newton-Verfahren   */
  PInfo		info;			/* Zusatz-Information fuer FCN/JAC   */
  TDaeMethType	type;			/* Auswahl Methoden-Typ (DIRK/ROW)   */
  PDaeScaData	sca;			/* Skalare Daten / Einstellungen     */
  PDaeRkmData	rkm;			/* Definition des Verfahrens (DIRK)  */
  PDaeRowData	row;			/* Definition des Verfahrens (ROW)   */
  TLocalFcnData fcn;			/* Externe Funktionen (Zeiger)	     */
  TLocalVecData vec;			/* Vektorielle Daten		     */

} TLocDaeData, *PLocDaeData;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*_____________ Initialisierung in zwei Schritten ___________________________*/

EXTERN( void,		LocDaeInit1,	       (PLocDaeData	data,
						TCount		n,
						FDaeFCN		fcn,
						FDaeJAC		jac));

EXTERN( void,		LocDaeInit2,	       (PLocDaeData	data,
						PInfo		info));

EXTERN( void,		LocDaeDone,	       (PLocDaeData	data));

/*_____________ Abspeichern/Laden von Status-Variablen ______________________*/

EXTERN( TBool,		LocDaeSave,	       (FILE	       *f,
						TBool		binary));

EXTERN( TBool,		LocDaeLoad,	       (FILE	       *f,
						TBool		binary));

/*_____________ Element "anketten" und Stufengleichungen loesen _____________*/

EXTERN( void,		LocDaeConnect,	       (PLocDaeData	data,
						PInfo		info,
						PElem		elem,
						TIndex		q));

EXTERN( TBool,		LocDaeStage,	       (PLocDaeData	data));

/*_____________ fuer Abaqus-Schnittstelle __________________________________*/

EXTERN( PNewtonData,	LocNewtonGetData,			(void));

#endif	/* DAELOCAL_H */

/*______________________________ End of File ________________________________*/
