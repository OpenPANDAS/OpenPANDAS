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
 *	Module:		DaeSolve
 *	Description:	This is the header file for daesolve.c.
 *
 *	File name:	$RCSfile: daesolve.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/daesolve.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:03 $
 *
 *---------------------------------------------------------------------------*
 * $Log: daesolve.h,v $
 * Revision 4.0  1999/12/22 11:37:03  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.7  1999/11/04 10:15:41  ellsiepe
 * Nach adaptiver Netzverfeinerung Equilibrierungs-Schritt moeglich (doequil)
 *
 * Revision 3.6  1999/02/19 16:57:50  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.5  1999/02/16 20:50:15  ellsiepe
 * - Neue Zeitintegrationsverfahren
 * - Neue Funktionen DaeCoeff und DaeCheck: Koeffizienten anzeigen / pruefen
 * - Definition von MAX_STAGES in global.h
 *
 * Revision 3.4  1999/02/02 09:43:16  ammann
 * Namesaenderung: MAX_S -> MAX_STAGES (wegen UG-Schnittstelle)
 *
 * Revision 3.3  1998/08/12 08:45:35  ellsiepe
 * Ueberarbeitung Kopplung Zeit-/Ortsadaptivitaet; komponentenweise abs. Tol.
 *
 * Revision 3.2  1998/06/04 15:10:00  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.1  1997/10/06 16:16:03  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/23 14:23:20  ellsiepe
 * Methode FDaeBefore liefert Boolean: Wurde das Netz veraendert?
 *
 * Revision 3.0  1997/08/27 16:51:46  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/08/14  13:53:51  ellsiepe
 * Einbindung von Rosenbrock-Wanner-Verfahren (ROW), z.B. RODAS
 * Zwei neue Benutzer-Funktionen fuer Ortsadaptivitaet (FDaeBefore/FDaeAccept)
 *
 * Revision 2.2  1997/04/21 18:30:31  ellsiepe
 * Aufnahme des Verfahrens Cash 3(2) mit steif genauem Schaetzer (P.Fritzen)
 *
 * Revision 2.1  1997/04/15  20:58:42  ellsiepe
 * Ueberarbeitung der Module Main, DaeSolve und DaeLocal
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.10  1997/04/07  14:19:35	ellsiepe
 * Anzahl lokale FCN-/JAC-Auswertungen: local_fevs/local_jevs
 *
 * Revision 1.9  1997/04/01  16:04:48  ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.8  1996/11/26  20:47:10  ellsiepe
 * Bug-Fixes fuer Abspeichern des Status (DaeSave/DaeLoad)
 *
 * Revision 1.7  1996/11/26  09:35:12  ellsiepe
 * Neue "Schrittweitensteuerung" ueber Newton-Schritte (ncontrol, nstepxxx)
 *
 * Revision 1.6  1996/08/27  10:02:11  ellsiepe
 * Globale RK-Parameter (Stufenzahl, Gewichte etc.) in Struktur TDaeSolParams
 *
 * Revision 1.5  1996/07/30  16:58:44  ellsiepe
 * Kommentare / TABs
 * Globale Parameter beinhalten die Newton-Parameter
 * FCN/JAC-Parameter "flags" umbenannt in "info", jetzt als Struktur-Pointer
 *
 * Revision 1.4  1996/06/11  13:55:53  ellsiepe
 * Stetige Erweiterung mit Funktion DaeGetConti
 * Neue Verfahren von Hairer/Wanner mit gamma=1/4 und gamma=4/15
 * Neues Flag 'richardson' fuer Benutzung der Fehlerschaetzung uber Rich.ext.
 * Flag 'use_y1' umbenannt in 'use_yhat'
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  18:55:02  ellsiepe
 * "Taufe"
 *
 * Revision 1.1  1996/02/15  21:31:41  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef DAESOLVE_H					/* include only once */
#define DAESOLVE_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct _DaeData		*PDaeData;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "vector.h"
#include "matrix.h"
#include "newton.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Initialisierung / Definition innerer Variablen q ____________*/

typedef void  (*FDaeInit)      (PDaeData	data);	/* Aktuelle Daten   i*/

/*_____________ Residuum des DAE-Systems F(t,y,y') = 0 ______________________*/

typedef TBool (*FDaeFCN)       (PInfo		info,	/* Zusatz-Info	    i*/
				TValue		t,	/* Zeit		    i*/
				PVector		y,	/* L"osung          i*/
				PVector		yp,	/* Ableitung	    i*/
				PVector        *r);	/* Residuum	    o*/

/*_____________ Jacobi-Matrix des DAE-Systems _______________________________*/

/*
 * select = 0:			     dF/dyp + factor * dF/dy
 * select = 1:		1.0/factor * dF/dyp +	       dF/dy
 */

typedef TBool (*FDaeJAC)       (PInfo		info,	/* Zusatz-Info	    i*/
				TValue		t,	/* Zeit		    i*/
				PVector		y,	/* L"osung          i*/
				PVector		yp,	/* Ableitung	    i*/
				TValue		factor, /* Faktor vor dF/dy i*/
				TIndex		select, /* Auswahl Version  i*/
				PMatrix        *J);	/* Jacobi-Matrix    o*/

/*_____________ Kombinierte rechte Seite (fuer ROW) _________________________*/

/*
 * DAE-System	fuer ROW: F(t,y,y') = My' - f(t,y) = 0
 * Rechte Seite fuer ROW:	      My' + f(t,y)
 */

typedef TBool (*FDaeRHS)       (PInfo		info,	/* Zusatz-Info	    i*/
				TValue		t,	/* Zeit		    i*/
				PVector		y,	/* L"osung          i*/
				PVector		yp,	/* Ableitung	    i*/
				PVector        *rhs);	/* Rechte Seite     o*/

/*_____________ dF/dt-Vektor des DAE-Systems (fuer ROW) _____________________*/

/*
 * Vektor der partiellen Ableitungen dF/dt = -df/dt
 */

typedef TBool (*FDaeDFT)       (PInfo		info,	/* Zusatz-Info	    i*/
				TValue		t,	/* Zeit		    i*/
				PVector		y,	/* L"osung          i*/
				PVector        *dft);	/* dF/dt-Vektor     o*/

/*_____________ DAE-Index der einzelnen Gleichungen _________________________*/

typedef void  (*FDaeIDX)       (PInfo		info,	/* Zusatz-Info	    i*/
				TBool		qidx,	/* FALSE:Y, TRUE:Q  i*/
				PVector		idx);	/* DAE-Index d. GLn o*/

/*_____________ Absolute Toleranzen der einzelnen Gleichungen _______________*/

typedef void  (*FDaeABSTOL)    (PInfo		info,	/* Zusatz-Info	    i*/
				TBool		qtol,	/* FALSE:Y, TRUE:Q  i*/
				PVector		tol);	/* Abs. Tol. d. GLn o*/

/*_____________ Update auf akzeptierten Zeitschritt _________________________*/

typedef void  (*FDaeUpdate)    (PDaeData	data);	/* Aktuelle Daten   i*/

/*_____________ Ausgabe der aktuellen Daten _________________________________*/

typedef void  (*FDaeOutput)    (PDaeData	data,	/* Aktuelle Daten   i*/
				TValue		t,	/* Zeit		    i*/
				PVector		y,	/* L"osung          i*/
				PVector		yp);	/* Ableitung	    i*/

/*_____________ Funktion fuer Orts-Adaptivitaet (Aufruf VOR  dem Schritt) ___*/

typedef TBool (*FDaeBefore)    (PDaeData	data);	/* Aktuelle Daten   i*/

/*_____________ Funktion fuer Orts-Adaptivitaet (Aufruf NACH dem Schritt) ___*/

typedef TBool (*FDaeAccept)    (PDaeData	data);	/* Aktuelle Daten   i*/

/*_____________ Auswahl des Verfahrens ______________________________________*/

typedef enum
{
  DM_None,

  DM_Euler,				/* Ordnung 1	ohne Kontrolle	     */
  DM_Trapez,				/* Ordnung 2	ohne Kontrolle	     */
  DM_Midpoint,				/* Ordnung 2	ohne Kontrolle	     */
  DM_Alexander2,			/* Ordnung 2	ohne Kontr. (Alex.77)*/
  DM_TrapezEuler,			/* Ordnung 2(1) eingebettet	     */
  DM_MidpointEuler,			/* Ordnung 2(1) eingebettet	     */
  DM_Alex21,				/* Ordnung 2(1) eingebettet (P.E. 99)*/
  DM_Alex21Stiff,			/* Ordnung 2(1) eingebettet (P.E. 99)*/
  DM_Cash32,				/* Ordnung 3(2) eingebettet (Cash 79)*/
  DM_Cash32Stiff,			/* Ordnung 3(2) eingebettet (Fritzen)*/
  DM_Cash43,				/* Ordnung 4(3) eingebettet (Cash 79)*/
  DM_HW1,				/* Ordnung 4(3) eingebettet (Hairer) */
  DM_HW2,				/* Ordnung 4(3) eingebettet (Hairer) */

  DM_RODAS1,				/* Ordnung 4(3) eingebettet (RODAS)  */
  DM_RODAS2,				/* Ordnung 4(3) eingebettet (RODAS)  */
  DM_RODAS3,				/* Ordnung 4(3) eingebettet (RODAS)  */
  DM_DAE34,				/* Ordnung 4(3) eingebettet (DAE34)  */
  DM_TRBDF2,                            /* Ordnung 3(3) eingebettet 2-step 3-stage */
  DM_HHT,                            /* Hilbert-Hughes-Taylor-Verfahren fuer DGL 2. Ordnung in Zeit */
  DM_Max

} TDaeMethod;

typedef enum
{
  TM_None,

  TM_DIRK,				/* Methode ist (S)DIRK		     */
  TM_ROW,				/* Methode ist ROW		     */
  TM_HHT,				/* Methode ist HHT		     */
  
  TM_Max

} TDaeMethType;

/*_____________ Skalare Daten / Einstellungen _______________________________*/

typedef struct	_DaeScaData
{
  /*----------- Statische Daten ---------------------------------------------*/

  TDaeMethod	method;			/* Auswahl des DAE-Solvers	     */
  TValue	t0;			/* Zeitpunkt t_0   (Startzeit)	     */
  TValue	tend;			/* Zeitpunkt t_end (Zielzeit)	     */
  TValue	hout;			/* Ausgabe-Schrittweite		     */

  TValue	reltol;			/* relative Toleranz		     */
  TValue	abstol;			/* absolute Toleranz		     */
  TValue	small;			/* "kleiner" Wert f"ur Norm          */

  TBool		richardson;		/* Richardson-Extrapolation?	     */
  TBool		gustafsson;		/* Gustafsson predivtive controller? */
  TBool		control;		/* Schrittweitensteuerung?	     */
  TBool		use_yhat;		/* benutze die L"osung y^            */
  TBool		accept_hmin;		/* Schritte mit H=HMIN akz.	     */

  TValue	h0;			/* Start    Schrittweite	     */
  TValue	hmin;			/* minimale Schrittweite	     */
  TValue	hmax;			/* maximale Schrittweite	     */
  TValue	hthresh;		/* miminale Vergroesserung	     */
  TValue	hgrowth;		/* maximale Vergroesserung	     */
  TValue	hshrink;		/* maximale Verkleinerung	     */
  TValue	hsafety;		/* Sicherheitsfaktor		     */
  TCount	hkeep;			/* Anz. kleine Schr. nach Ablehnung  */

  TBool		ncontrol;		/* "Schrittweitensteuerung" Newton   */
  TCount	nstepmin;		/* min. Zahl N.-Schr. ==> H vergr.   */
  TCount	nstepmax;		/* max. Zahl N.-Schr. ==> H verkl.   */

  TBool		do_equil;		/* Ortsadaptivitaet: Equilibrierung? */

  /*----------- Dynamische Daten --------------------------------------------*/

  /*		Schrittweitensteuerung / Ausgabe			     */

  TValue	h;			/* aktuelle Schrittweite	     */
  TValue	hnew;			/* naechste Schrittweite	     */
  TValue	hend;			/* Vorschl.-Schrittweite am Ende     */
  TValue	hfactor;		/* Vergroesserungs-/Verkl.-Faktor    */
  TValue	tout;			/* naechste Ausgabe		     */

  /*		System-Zustand (t,y,y')					     */

  TValue	t;			/* Zeitpunkt t_n		     */

  /*		Letzter System-Zustand (stetige Erweiterung)		     */

  TValue	hold;			/* Schrittw. h_{n-1}		     */
  TValue	told;			/* Zeitpunkt t_{n-1}		     */

  /*		Stufen-Groessen (NUR "y-Version"!)			     */

  TIndex	stage;			/* Aktuelle RK-Stufe		     */
  TValue	tch;			/* Stufenzeit	 t + c_i * h	     */
  TValue	dt;			/* Stufenschritt     c_i * h	     */
  TValue	fac;			/* Faktor		   h * a_ii  */
  TValue	facinv;			/* Faktor	      1 / (h * a_ii) */
  TValue	eta[MAX_STAGES];	/* Konvergenzmasse auf den Stufen    */

  /*		Jacobi-Matrix						     */

  TBool		jacok;			/* Jacobi-Matrix ok?		     */

  /*		Schrittweitensteuerung					     */

  TValue	errfac;			/* Vorfaktor Fehler (Richardson!)    */
  TValue	errest_y;		/* Fehlerschaetzung Y		     */
  TValue	errest_q;		/* Fehlerschaetzung Q		     */
  TValue	errest;			/* Fehlerschaetzung gesamt	     */
  TValue	errtol_y;		/* Quotient ERR/TOL Y		     */
  TValue	errtol_q;		/* Quotient ERR/TOL Q		     */
  TValue	errtol;			/* Quotient ERR/TOL gesamt	     */

  TValue	hacc;			/* Letzte  akzeptierte	Schrittweite */
  TValue	erracc;			/* Letztes akzeptiertes Fehlermass   */

  TBool		accepted;		/* Schritt ok?			     */
  TCount	keepstep;		/* Wieviele Schritte gleich?	     */

  /*		Kopplung mit Ortsadaptivitaet (Methoden accept/before)	     */

  TValue	hsave;			/* Schrittweite VOR Netzaenderung    */
  TBool		donebefore;		/* Wurde gerade vergroebert?	     */
  TCount	nobefore;		/* Nach Netzverf. keine Vergroberung */
  TCount	notimectrl;		/* Nach Netzaend. Zeitschr. akzept.  */

  /*		Statistik						     */

  TCount	steps_ok;		/* Anzahl akzeptierte Schr.	     */
  TCount	steps_bad;		/* Anzahl verworfene  Schr.	     */
  TCount	steps_abort;		/* Anzahl Newton-Abbrueche	     */
  TCount	steps;			/* Anzahl Schritte gesamt	     */

  TCount	local_fevs;		/* Anzahl lokale FCN-Auswertungen    */
  TCount	local_jevs;		/* Anzahl lokale JAC-Auswertungen    */

} TDaeScaData, *PDaeScaData;

/*______ Definition des Hilbert-Hughes-Taylor Verfahrens (HHT)________*/

typedef struct	_DaeHhtData
{

  TValue	alpha;	    /* Faktor alpha */
  TValue	beta;       /* Faktor beta */
  TValue	gamma;		/* Faktor gamma */

} TDaeHhtData, *PDaeHhtData;

/*_____________ Definition des diagonalimpliziten RKV (DIRK) ________________*/

typedef struct	_DaeRkmData
{
  TIndex	phat;			/* Ordnung	 p1		     */
  TIndex	p;			/* Ordnung  p1 < p2		     */
  TCount	shat;			/* RK-Stufenzahl p1		     */
  TCount	s;			/* RK-Stufenzahl p2		     */

  TValue	c   [MAX_STAGES];	/* RK-Zwischenstufen		     */
  TValue	a   [MAX_STAGES][MAX_STAGES];	/* innere   Gewichte	     */
  TValue	bhat[MAX_STAGES];		/* aeussere Gew. f. p^	     */
  TValue	b   [MAX_STAGES];		/* aeussere Gew. f. p	     */
  TValue	bcon[MAX_STAGES][MAX_STAGES];	/* innere   Gew. (stet. Erw.)*/

  TBool		euler;			/* Implizites Euler-Verfahren?	     */
  TBool		stag0;			/* Stufe 0 benutzt?		     */
  TBool		sdirk;			/* einfach diagonalimplizit?	     */
  TBool		stiff;			/* steif genaues Verfahren?	     */
  TBool		estif;			/* steif genauer Schaetzer?	     */
  TBool		estim;			/* eingebetter Fehlerschaetzer?      */
  TBool		conti;			/* stetige Erweiterung vorhanden?    */

} TDaeRkmData, *PDaeRkmData;

/*_____________ Definition des Rosenbrock-Wanner-Verfahrens (ROW) ___________*/

typedef struct	_DaeRowData
{
  /*
   * Aus TDaeRkmData werden benutzt:
   * - Ordnungen und Stufenzahlen (phat, p, shat, s)
   * - Flags (stiff, estif, estim, conti)
   */

  /*___________ Diese Gewichte definieren das Verfahren _____________________*/

  TValue	alpha[MAX_STAGES][MAX_STAGES];	/* alpha_ij-Gewichte	     */
  TValue	gamma[MAX_STAGES][MAX_STAGES];	/* gamma_ij-Gewichte	     */
  TValue	bhat [MAX_STAGES];		/* aeussere G.f. p1	     */
  TValue	b    [MAX_STAGES];		/* aeussere G.f. p2	     */

  /*___________ Diese Gewichte werden intern gebracuht ______________________*/

  TValue	Alpha[MAX_STAGES];		/* Alpha_i = sum_j alpha_ij  */
  TValue	Gamma[MAX_STAGES];		/* Gamma_i = sum_j gamma_ij  */

  TValue	a    [MAX_STAGES][MAX_STAGES];	/* transformierte  alpha_ij  */
  TValue	c    [MAX_STAGES][MAX_STAGES];	/* transformierte  gamma_ij  */
  TValue	mhat [MAX_STAGES];		/* transformierte  bhat_i    */
  TValue	m    [MAX_STAGES];		/* transformierte  b_i	     */

} TDaeRowData, *PDaeRowData;

/*_____________ Funktions-Zeiger ____________________________________________*/

typedef struct	_DaeFcnData
{
  FDaeInit	init;			/* Initialisierung		     */
  FDaeFCN	fcn;			/* Funktion F(t,y,y')		     */
  FDaeJAC	jac;			/* Tangente			     */
  FDaeIDX	idx;			/* DAE-Indizes	       der Gln	     */
  FDaeABSTOL	abstol;			/* Absolute Toleranzen der Gln	     */
  FDaeUpdate	update;			/* Update-Funktion		     */
  FDaeOutput	output;			/* Ausgabe-Funktion		     */

  FDaeBefore	before;			/* Aufruf VOR  jedem Zeitschritt     */
  FDaeAccept	accept;			/* Aufruf NACH jedem Zeitschritt     */

  FDaeRHS	rhs;			/* Rechte Seite    fuer ROW	     */
  FDaeDFT	dft;			/* Ableitung dF/dt fuer ROW	     */

} TDaeFcnData, *PDaeFcnData;

/*_____________ Vektorielle Daten ___________________________________________*/

typedef struct	_DaeVecData
{
  /*		System-Zustand (t,y,y')					     */

  PVector	y;			/* L"osung   y_n                     */
  PVector	yp;			/* Ableitung y_n'		     */
  PVector	q;			/* L"osung   q_n		     */
  PVector	qp;			/* L"osung   q_n'		     */
  
#ifdef IMPLICITBC
  PVector	q_edge;			/* Kante Hist. Var. L"osung   q_n    */
  PVector	qp_edge;		/* Kante Hist. Var. L"osung   q_n'   */

  PVector	q_surf;			/* Kante Hist. Var. L"osung   q_n    */
  PVector	qp_surf;		/* Kante Hist. Var. L"osung   q_n'   */
#endif

  /*		Letzter System-Zustand (stetige Erweiterung)		     */

  PVector	yold;			/* Loesung   y_{n-1}		     */
  PVector	qold;			/* Loesung   q_{n-1}		     */

#ifdef IMPLICITBC
  PVector	qold_edge;		/* Kante Loesung   q_{n-1}	     */
  PVector	qold_surf;		/* Kante Loesung   q_{n-1}	     */
#endif

  /*		Stufen-Groessen (NUR "y-Version"!)			     */

  PVector	ys;			/* Stufengroessen     Y_ni, y_{n+1}  */
  PVector	yps[MAX_STAGES];	/* Stufenableitungen  Y_ni'	     */
  PVector	qs;			/* Stufengroessen     Q_ni, q_{n+1}  */
  PVector	qps[MAX_STAGES];	/* Stufenableitungen  Q_ni'	     */
  PVector	z;			/* Y_ni - y_n			     */
  PVector	g;			/* h * SUM a_ij Y_nj'		     */

#ifdef IMPLICITBC
  PVector	qs_edge;		/* Kante Hists Stufengr Q_ni, q_{n+1}*/
  PVector	qps_edge[MAX_STAGES];	/* Kante Hists Stufenabl.  Q_ni'     */
  PVector	qs_surf;		/* Kante Hists Stufengr Q_ni, q_{n+1}*/
  PVector	qps_surf[MAX_STAGES];	/* Kante Hists Stufenabl.  Q_ni'     */
#endif


  /*		Jacobi-Matrix						     */

  PMatrix	jac;			/* Jacobi-Matrix des diskreten Syst. */

  /*		Ableitung dF/dt fuer ROW				     */

  PVector	dft;			/* Partielle Ableitung dF(t,y)/dt    */

  /*		Schrittweitensteuerung					     */

  PVector	yidx;			/* DAE-Index der       Y-Gleichungen */
  PVector	yabstol;		/* Absolute Toleranzen Y-Gleichungen */
  PVector	ytol;			/* Toleranz-Skalierung Y-Gleichungen */
  PVector	yhat;			/* Loesung y_{n+1} mit Ordnung p^    */
  PVector	ydiff;			/* Differenz ys-yhat		     */

  PVector	qidx;			/* DAE-Index der       Q-Gleichungen */
  PVector	qabstol;		/* Absolute Toleranzen Q-Gleichungen */
  PVector	qtol;			/* Toleranz-Skalierung Q-Gleichungen */
  PVector	qhat;			/* Loesung q_{n+1} mit Ordnung p^    */
  PVector	qdiff;			/* Differenz qs-qhat		     */

#ifdef IMPLICITBC
  PVector	qidx_edge;	/* Kante DAE-Index der       Q-Gleichungen   */
  PVector	qabstol_edge;	/* Kante Absolute Toleranzen Q-Gleichungen   */
  PVector	qtol_edge;	/* Kante Toleranz-Skalierung Q-Gleichungen   */
  PVector	qhat_edge;	/* Kante Loesung q_{n+1} mit Ordnung p^      */
  PVector	qdiff_edge;	/* Kante Differenz qs-qhat		     */
  PVector	qidx_surf;	/* Kante DAE-Index der       Q-Gleichungen   */
  PVector	qabstol_surf;	/* Kante Absolute Toleranzen Q-Gleichungen   */
  PVector	qtol_surf;	/* Kante Toleranz-Skalierung Q-Gleichungen   */
  PVector	qhat_surf;	/* Kante Loesung q_{n+1} mit Ordnung p^      */
  PVector	qdiff_surf;	/* Kante Differenz qs-qhat		     */
#endif

} TDaeVecData, *PDaeVecData;


/*___ Typenauflistung Elemente ______________________________________________*/

typedef enum
{
  ET_None,

  ET_Plate3,
  ET_Plate4,
  ET_Plate8,
  ET_Brick8,

  ET_Max

} TEtype;


/*_____________ Daten fuer den DAE-Solver ___________________________________*/

typedef struct	_DaeData
{

  TNewtonData	newton;			/* Parameter fuer Newton-Verfahren   */
  TInfo		info;			/* Zusatz-Information fuer FCN/JAC   */
  TDaeMethType	type;			/* Auswahl Methoden-Typ (DIRK/ROW)   */
  TDaeScaData	sca;			/* Skalare Daten / Einstellungen     */
  TDaeRkmData	rkm;			/* Definition des Verfahrens (DIRK)  */
  TDaeHhtData	hht;			/* Definition des Verfahrens (HHT)   */
  TDaeRowData	row;			/* Definition des Verfahrens (ROW)   */
  TDaeFcnData	fcn;			/* Externe Funktionen (Zeiger)	     */
  TDaeVecData	vec;			/* Vektorielle Daten		     */


} TDaeData;

/*_____________ Fehlermeldungen _____________________________________________*/

typedef enum
{
  DI_Ok,

  DI_EndReached,			/* Berechnungs-Ende erreicht	     */
  DI_NewtonError,			/* Fehler im Newton-Verfahren	     */
  DI_StepTooSmall,			/* Minimale Schrittweite erreicht    */
  DI_UserBreak,				/* Benutzer-Abbruch (Ctrl-C)	     */
  DI_InitialCrackError,			/* Fehler beim Initialriss	     */
  DI_OverStress,			/* Abbruch durch Ueberspannung	     */
  DI_BoundaryCrack,			/* Rissspitze in Randelement	     */

  DI_Max

} TDaeInfo;

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread char	       *methodName_[(int)DM_Max];
extern	__thread char	       *methodNick_[(int)DM_Max];

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		DaeInit,       (PDaeData	data));
EXTERN( void,		DaeDone,       (PDaeData	data));

EXTERN( TBool,		DaeSave,       (FILE	       *f,
					PDaeData	data,
					TBool		binary));
EXTERN( TBool,		DaeLoad,       (FILE	       *f,
					PDaeData	data,
					TBool		binary));

EXTERN( void,		DaeDisplay,    (PDaeData	data));

EXTERN( TBool,		DaeConti,      (PDaeData	data,
					TValue		t,
					PVector        *y,
					PVector        *yp,
					PVector        *q,
					PVector        *qp));

EXTERN( void,		DaeMethod,     (PDaeData	data));
EXTERN( void,		DaeMethodCoeff,(PDaeData	data));
EXTERN( void,		DaeMethodCheck,(PDaeData	data));
EXTERN( void,		DaeStart,      (PDaeData	data));
EXTERN( TBool,		DaeSteps,      (PDaeData	data, TCount		steps, TDaeInfo       *info));
EXTERN( TBool,		DaeSteps_FEM,  (PDaeData	data, TCount		steps, TDaeInfo       *info));

#endif	/* DAESOLVE_H */

/*______________________________ End of File ________________________________*/
