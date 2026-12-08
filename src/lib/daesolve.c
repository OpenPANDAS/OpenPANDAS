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
 *	Description:	Solver for DAE's using Diagonally Implicit Runge Kutta
 *
 *	File name:	$RCSfile: daesolve.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/daesolve.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:03 $
 *
 *---------------------------------------------------------------------------*
 * $Log: daesolve.c,v $
 * Revision  2008/03/19 13:47:17  Heider
 * TRBDF2 Verfahren (TRapezoidal + Backward Differentiation Formula (2nd order))
 * 
 * 
 *
 * $Log: daesolve.c,v $
 * Revision 4.0  1999/12/22 11:37:03  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.19  1999/12/21 12:58:02  ammann
 * Verwendung von NewtonSave/NewtonLoad statt Speicherung als Binaer-Block
 *
 * Revision 3.18  1999/12/02 13:47:17  ellsiepe
 * Leerzeile vor jedem Zeitschritt zum leichteren Suchen im Log-File
 *
 * Revision 3.17  1999/11/04 11:15:55  ellsiepe
 * Meldungen ueberarbeitet; Verwendung von TXT(...) bei Texten
 *
 * Revision 3.16  1999/11/04 10:30:25  ellsiepe
 * Default-Aenderung: gusctrl=FALSE (Gustafsson Controller aus)
 *
 * Revision 3.15  1999/11/04 10:15:35  ellsiepe
 * Nach adaptiver Netzverfeinerung Equilibrierungs-Schritt moeglich (doequil)
 * Default-Aenderung: gusctrl=FALSE (Gustafsson Controller aus)
 *
 * Revision 3.14  1999/02/19 16:57:48  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.13  1999/02/16 21:27:10  ellsiepe
 * Keine Verwendung von HSAFETY bei Ortsadaptivitaet
 *
 * Revision 3.12  1999/02/16 20:50:15  ellsiepe
 * - Neue Zeitintegrationsverfahren
 * - Neue Funktionen DaeCoeff und DaeCheck: Koeffizienten anzeigen / pruefen
 * - Definition von MAX_STAGES in global.h
 *
 * Revision 3.10  1998/12/07 13:04:45  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.9  1998/09/22 13:25:16  ellsiepe
 * Bei T=TEND "geordneter Rueckzug", d.h. Abbruch mit info=DI_EndReached
 *
 * Revision 3.8  1998/09/14 18:45:55  ellsiepe
 * Bearbeitung von GCC-Warnungen
 *
 * Revision 3.7  1998/09/13 13:14:10  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
 * Revision 3.6  1998/09/07 09:45:19  ellsiepe
 * Kopplung Zeit-/Ortsadaptivitaet: Zeitadaptivitaet wird nach einer
 * Netzverfeinerung solange abgeschaltet, bis Kriterium wieder ok
 * (Aequivalent zur Gleichgewichts-Iteration im statischen Fall)
 *
 * Revision 3.5  1998/09/04 08:10:17  ellsiepe
 * Kleine Bugfixes: bei T=T0 Loeser neu starten; bei T=TEND Fehlermeldung
 *
 * Revision 3.4  1998/08/12 08:45:35  ellsiepe
 * Ueberarbeitung Kopplung Zeit-/Ortsadaptivitaet; komponentenweise abs. Tol.
 *
 * Revision 3.3  1998/06/04 15:10:00  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.2  1998/02/17 09:54:15  ellsiepe
 * Auswertung der Anfangsbedingungen NUR am Anfang (T==T0)
 *
 * Revision 3.1  1997/10/06 16:16:02  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.2  1997/09/23 14:22:49  ellsiepe
 * Kopplung Zeit-/Ortsadaptivitaet: Nach Ortsadaptivitaet ist Fehlerschaetzung
 * in der Zeit falsch ==> heuristisch: 2 Zeitschritte unbedingt akzeptieren
 *
 * Revision 3.0.2.1  1997/09/03 15:03:32  ellsiepe
 * Ortsadaptivitaet: Nach Verfeinerung den Zeitschritt unbedingt akzeptieren
 * Speicherhaushalt: Speicherfreigabe korrigiert; MemENTER/MemLEAVE eingebaut
 *
 * Revision 3.0  1997/08/27 16:51:37  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.8  1997/08/27  16:49:22  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.7  1997/08/14  13:53:51  ellsiepe
 * Einbindung von Rosenbrock-Wanner-Verfahren (ROW), z.B. RODAS
 * Zwei neue Benutzer-Funktionen fuer Ortsadaptivitaet (FDaeBefore/FDaeAccept)
 * Ueberarbeitung der Schrittweitensteuerung; Gustafsson-Controller
 *
 * Revision 2.6  1997/06/15 16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.5  1997/05/23 08:57:15  ellsiepe
 * Variable i0 fuer die erste Stufe (STAG0)
 * Fehlermass ist MAX(e_u, e_q) (wie im GAMM-Paper) statt e_u+e_q (bisher)
 *
 * Revision 2.4  1997/05/21  13:37:50  ellsiepe
 * Verbesserte Status-Ausgabe mit OutputNoXY und ErrorFlush
 *
 * Revision 2.3  1997/05/09  15:25:22  ellsiepe
 * DaeDone loescht das Flag JACOK
 *
 * Revision 2.2  1997/04/21  18:30:31  ellsiepe
 * Aufnahme des Verfahrens Cash 3(2) mit steif genauem Schaetzer (P.Fritzen)
 *
 * Revision 2.1  1997/04/15  20:58:42  ellsiepe
 * Ueberarbeitung der Module Main, DaeSolve und DaeLocal
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.15  1997/04/02  17:15:23	ellsiepe
 * Extrapolierter Startwert nur ueber Flag USE_EXTRAPOLATED_START
 *
 * Revision 1.14  1997/04/01  16:04:48	ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.13  1996/11/26  20:54:04	ellsiepe
 * Bug-Fix: Endlosschleife bei TOUT-Weiterschaltung wenn HOUT=0
 *
 * Revision 1.12  1996/11/26  20:47:10	ellsiepe
 * Bug-Fixes fuer Abspeichern des Status (DaeSave/DaeLoad)
 *
 * Revision 1.11  1996/11/26  09:36:09	ellsiepe
 * Neue "Schrittweitensteuerung" ueber Newton-Schritte (ncontrol, nstepxxx)
 * Alle Mathe-Funktionen durch Macros ersetzt (z.B. POW statt pow)
 * Beruecksichtigung lokaler Fehler im Fehlerschaetzer (experimentell!)
 *
 * Revision 1.10  1996/08/29  13:08:01	ellsiepe
 * Kommentare eingefuegt (fuer c2man)
 *
 * Revision 1.9  1996/08/27  10:02:11  ellsiepe
 * Globale RK-Parameter (Stufenzahl, Gewichte etc.) in Struktur TDaeSolParams
 *
 * Revision 1.8  1996/07/30  16:56:33  ellsiepe
 * Kommentare / TABs
 * LCLint-Korrekturen
 * Macro-Definitionen jetzt im Modul MAIN
 * Globale Parameter beinhalten die Newton-Parameter
 *
 * Revision 1.7  1996/06/28  07:49:16  ellsiepe
 * CalcRichardsonStep: "ok used before set"
 * DaeStep: accepted muss static sein
 *
 * Revision 1.6  1996/06/11  14:55:34  ellsiepe
 * Bug-Fix bei der Ausgabe: Startl"osung wurde doppelt ausgegeben
 *
 * Revision 1.5  1996/06/11  13:49:55  ellsiepe
 * Umstellung auf inkrementelle Stufengroessen Z_i = Y_i - y_n
 * Neue Berechnung der gewichteten Normen mit komponentenweisen Toleranzen
 * Stetige Erweiterung mit Funktion DaeGetConti; bei Ausgabe benutzt
 * Neue Verfahren von Hairer/Wanner mit gamma=1/4 und gamma=4/15
 * Stufe 0 in BUTCHER-Arrays ist der letzte Zeitschritt; siehe Flag STAG0
 * Fehlerschaetzer-Groessen heissen nun YHAT, PHAT, SHAT, usf.
 *
 * Revision 1.4  1996/05/10  12:15:14  ellsiepe
 * Ueberpruefung der "order conditions" nach Alexander (Flag -DEBUG_DAE)
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  19:05:09  ellsiepe
 * "Taufe"; Aenderungen fuer main.c
 *
 * Revision 1.1  1996/02/15  21:21:15  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: daesolve.c,v 4.0 1999/12/22 11:37:03 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "daesolve.h"			/* prototyping			     */
#include "daelocal.h"
#include "files.h"
#include "text.h"


#undef	X				/* X,Y,Z werden hier anders verwendet*/
#undef	Y
#undef	Z

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread char		       *methodName_[(int)DM_Max] =
			{"None",
			 "Euler",
			 "Trapez",
			 "Midpoint",
			 "Alexander 2",
			 "Trap./Euler",
			 "Midp./Euler",
			 "Alex 2(1)",
			 "Alex 2(1) S",
			 "Cash 3(2)",
			 "Cash 3(2) S",
			 "Cash 4(3)",
			 "HW1 4(3)",
			 "HW2 4(3)",
			 "RODAS1",
			 "RODAS2",
			 "RODAS3",
			 "DAE34",
			 "TRBDF2",
             "Hilbert-Hughes-Taylor"};

__thread char		       *methodNick_[(int)DM_Max] =
			{"None",
			 "Euler",
			 "Trapez",
			 "Midpnt",
			 "Alex2",
			 "TrapEu",
			 "MidpEu",
			 "Alex21",
			 "Alex21S",
			 "Cash32",
			 "Cash32S",
			 "Cash43",
			 "HW1",
			 "HW2",
			 "RODAS1",
			 "RODAS2",
			 "RODAS3",
			 "DAE34",
			 "TRBDF2",
             "HHT"};

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

/*
 * Extrapolierter Startwert auf Runge-Kutta-Stufe 1 (vgl. Hairer/Wanner)
 * VORSICHT: Bei stark veraenderlichen Randbedingungen NICHT empfehlenswert!
 */
/*
#define USE_EXTRAPOLATED_START
*/

/*_____________ Daten des des diagonalimpliziten RKV (DIRK) _________________*/

#define PHAT		data->rkm.phat
#define P		data->rkm.p
#define SHAT		data->rkm.shat
#define S		data->rkm.s
#define C		data->rkm.c
#define A		data->rkm.a
#define BHAT		data->rkm.bhat
#define B		data->rkm.b
#define BCON		data->rkm.bcon

#define EULER		data->rkm.euler
#define STAG0		data->rkm.stag0
#define SDIRK		data->rkm.sdirk
#define STIFF		data->rkm.stiff
#define ESTIF		data->rkm.estif
#define ESTIM		data->rkm.estim
#define CONTI		data->rkm.conti

/*_____________ Schrittweiten und Zeiten ____________________________________*/

#define H		data->sca.h			/* akt. Schrittweite */
#define HNEW		data->sca.hnew			/* neue Schrittweite */
#define HEND		data->sca.hend			/* Ende-Schrittweite */
#define HFACTOR		data->sca.hfactor		/* Schrittw.-Veraend.*/
#define H0		data->sca.h0			/* Anf.-Schrittweite */
#define HMIN		data->sca.hmin			/* min. Schrittweite */
#define HMAX		data->sca.hmax			/* max. Schrittweite */
#define HTHRESH		data->sca.hthresh		/* Schwellwert Vergr.*/
#define HGROWTH		data->sca.hgrowth		/* max. Vergr.faktor */
#define HSHRINK		data->sca.hshrink		/* min. Verkl.faktor */
#define HSAFETY		data->sca.hsafety		/* Sicherheitsfaktor */
#define HKEEP		data->sca.hkeep			/* Anz. kleine Schr. */

#define T0		data->sca.t0			/* Zeitpunkt t_0     */
#define TEND		data->sca.tend			/* Zeitpunkt t_end   */

/*_____________ Ausgaben ____________________________________________________*/

#define HOUT		data->sca.hout			/* Ausg.s.w. h_out   */
#define TOUT		data->sca.tout			/* Zeitpunkt t_out   */

/*_____________ System-Zustand (t,y,yp,q,qp) ________________________________*/

#define T		data->sca.t			/* Zeitpunkt t_n     */
#define Y		data->vec.y			/* Loesung   y_n     */
#define YP		data->vec.yp			/* Ableitung y_n'    */
#define Q		data->vec.q			/* Loesung   q_n     */
#define QP		data->vec.qp			/* Ableitung q_n'    */

#ifdef IMPLICITBC
/*_____________ Hystory Variablen auf dem Rand _______________________________*/

#define QEdge		data->vec.q_edge     /* Kante Loesung q_n  Hist. V.  */
#define QPEdge		data->vec.qp_edge    /* Kante Ableitung q_n' Hist. V.*/
#define QSurf		data->vec.q_surf     /* Kante Loesung q_n  Hist. V.  */
#define QPSurf		data->vec.qp_surf    /* Kante Ableitung q_n' Hist. V.*/
#endif

/*_____________ Letzter System-Zustand fuer stetige Erweiterung _____________*/

#define HOLD		data->sca.hold			/* Schrittw. h_{n-1} */
#define TOLD		data->sca.told			/* Zeitpunkt t_{n-1} */
#define YOLD		data->vec.yold			/* Loesung   y_{n-1} */
#define QOLD		data->vec.qold			/* Loesung   q_{n-1} */

#ifdef IMPLICITBC
/*_____________ Hystory Variablen auf dem Rand _______________________________*/

#define QOLDEdge	data->vec.qold_edge	/* Kante Loesung   q_{n-1}   */
#define QOLDSurf	data->vec.qold_surf	/* Kante Loesung   q_{n-1}   */
#endif

/*_____________ Zwischenstufen ______________________________________________*/

#define STAGE		data->sca.stage			/* Stufe	     */
#define TCH		data->sca.tch			/* Stufenzeit	     */
#define DT		data->sca.dt			/* Stufenschritt     */
#define FAC		data->sca.fac			/* Vorfaktor	     */
#define FACINV		data->sca.facinv		/* Vorfaktor	     */
#define Ys		data->vec.ys			/* Stufengroesse     */
#define YPs		data->vec.yps			/* Stufenableitungen */
#define Qs		data->vec.qs			/* Stufengroesse     */
#define QPs		data->vec.qps			/* Stufenableitungen */
#define Z		data->vec.z			/* Stufeninkrement   */
#define G		data->vec.g			/* akkum. Ableitung  */
#define ETA		data->sca.eta			/* Konvergenzma"se   */

#ifdef IMPLICITBC
#define QsEdge		data->vec.qs_edge	/* Kante Stufengroesse       */
#define QsSurf		data->vec.qs_surf	/* Kante Stufengroesse       */
#define QPsEdge		data->vec.qps_edge	/* Kante Stufenableitungen   */
#define QPsSurf		data->vec.qps_surf	/* Kante Stufenableitungen   */
#endif

/*_____________ Newton / LGS ________________________________________________*/

#define JACOK		data->sca.jacok			/* Jacobimatrix ok?  */
#define JAC		data->vec.jac			/* Jacobimatrix      */

#define DFT		data->vec.dft			/* Ableitung dF/dt   */

/*_____________ Schrittweitensteuerung ______________________________________*/

#define YIDX		data->vec.yidx			/* DAE-Index d. GLn  */
#define YABSTOL		data->vec.yabstol		/* Abs. Tol. d. GLn  */
#define YTOL		data->vec.ytol			/* Skalierung Normen */
#define YHAT		data->vec.yhat			/* Lsg. y_{n+1}  p^  */
#define YDIFF		data->vec.ydiff			/* Differenz ys-yhat */

#define QIDX		data->vec.qidx			/* DAE-Index d. GLn  */
#define QABSTOL		data->vec.qabstol		/* Abs. Tol. d. GLn  */
#define QTOL		data->vec.qtol			/* Skalierung Normen */
#define QHAT		data->vec.qhat			/* Lsg. q_{n+1}  p^  */
#define QDIFF		data->vec.qdiff			/* Differenz qs-qhat */

#ifdef IMPLICITBC
#define QIDXEdge	data->vec.qidx_edge	  /* Kante DAE-Index d. GLn  */
#define QABSTOLEdge	data->vec.qabstol_edge	  /* Kante Abs. Tol. d. GLn  */
#define QTOLEdge	data->vec.qtol_edge	  /* Kante Skalierung Normen */
#define QHATEdge	data->vec.qhat_edge	  /* Kante Lsg. q_{n+1}  p^  */
#define QDIFFEdge	data->vec.qdiff_edge	  /* Kante Differenz qs-qhat */
#define QIDXSurf	data->vec.qidx_surf	  /* Kante DAE-Index d. GLn  */
#define QABSTOLSurf	data->vec.qabstol_surf	  /* Kante Abs. Tol. d. GLn  */
#define QTOLSurf	data->vec.qtol_surf	  /* Kante Skalierung Normen */
#define QHATSurf	data->vec.qhat_surf	  /* Kante Lsg. q_{n+1}  p^  */
#define QDIFFSurf	data->vec.qdiff_surf	  /* Kante Differenz qs-qhat */
#endif

#define ERRFAC		data->sca.errfac		/* Vorfaktor Fehler  */
#define ERREST_Y	data->sca.errest_y		/* Fehlersch. fuer Y */
#define ERREST_Q	data->sca.errest_q		/* Fehlersch. fuer Q */
#define ERREST		data->sca.errest		/* Fehlersch"atzung  */
#define ERRTOL_Y	data->sca.errtol_y		/* Komp.w. ERR/TOL Y */
#define ERRTOL_Q	data->sca.errtol_q		/* Komp.w. ERR/TOL Q */
#define ERRTOL		data->sca.errtol		/* Komp.w. ERR/TOL   */

#define HACC		data->sca.hacc			/* Akzept. SW	     */
#define ERRACC		data->sca.erracc		/* Akzept. Fehler    */

#define ACCEPTED	data->sca.accepted		/* Schritt ok?	     */
#define KEEPSTEP	data->sca.keepstep		/* Wieviele gleich?  */

#define HSAVE		data->sca.hsave			/* SW vor Netzaend.  */
#define DONEBEFORE	data->sca.donebefore		/* Vergroeberung?    */
#define NOBEFORE	data->sca.nobefore		/* Schr. ohne Vergr. */
#define NOTIMECTRL	data->sca.notimectrl		/* Schr. ohne SWS    */
#define DO_EQUIL	data->sca.do_equil		/* Equilibrierung?   */

#define CONTROL		data->sca.control		/* Schrittw.-Steuer.?*/
#define RICHARDSON	data->sca.richardson		/* Richardson-Extr.? */
#define GUSTAFSSON	data->sca.gustafsson		/* Gustafsson-Contr.?*/
#define USE_YHAT	data->sca.use_yhat		/* Lsg. niedrige O.? */

#define NCONTROL	data->sca.ncontrol		/* Newton-Steuerung? */

/*_____________ Statistik ___________________________________________________*/

#define STEPS		data->sca.steps			/* Schritte gesamt   */
#define STEPS_OK	data->sca.steps_ok		/* Schritte ok	     */
#define STEPS_BAD	data->sca.steps_bad		/* Schritte abgelehnt*/
#define STEPS_ABORT	data->sca.steps_abort		/* Schritte fehlerh. */

/*===========================================================================*\
 *------------- Static Prototypes -------------------------------------------*
\*===========================================================================*/

STATIC( void,		DaeIndexScale, (TValue		h,
					TBool		inv,
					PVector		idx,
					PVector		s));

STATIC( PVector,	ToleranceScale,(PDaeData	data,
					PVector		a,
					PVector		x,
					PVector		s));

STATIC( PVector,	ToleranceScal2,(PDaeData	data,
					PVector		a,
					PVector		x0,
					PVector		x1,
					PVector		s));

STATIC( TBool,		NewtonResidual,(Pointer		user,
					PVector		x,
					PVector        *res));
STATIC( TBool,		NewtonJacobian,(Pointer		user,
					PVector		x,
					PMatrix        *jac));

STATIC( TBool,		RungeKuttaStep,(PDaeData	data,
					TBool		embedded));

STATIC( TBool,		RosenbrockStep,(PDaeData	data,
					TBool		embedded));

STATIC( TBool,		HilbertHugesTaylorStep,(PDaeData	data));

STATIC( TBool,		EmbeddedStep,  (PDaeData	data,
					TBool		embedded));

STATIC( TBool,		RichardsonStep,(PDaeData	data));

STATIC( void,		Update,        (PDaeData	data,
					TBool		updtol));
STATIC( void,		Output,        (PDaeData	data));

STATIC( TBool,		StandardStep,  (PDaeData	data,
					TDaeInfo       *info));

STATIC( TBool,		AdaptiveStep,  (PDaeData	data,
					TBool		accept,
					TDaeInfo       *info));

#define			MethInitC32	MethInitC32Fritzen
#define			MethInitC43	MethInitC43Hairer

STATIC( void,		MethInitE1,    (PDaeData	data));
STATIC( void,		MethInitT2,    (PDaeData	data));
STATIC( void,		MethInitM2,    (PDaeData	data));
STATIC( void,		MethInitA2,    (PDaeData	data));
STATIC( void,		MethInitT21,   (PDaeData	data));
STATIC( void,		MethInitM21,   (PDaeData	data));
STATIC( void,		MethInitA21,   (PDaeData	data));
STATIC( void,		MethInitA21S,  (PDaeData	data));
STATIC( void,		MethInitC32,   (PDaeData	data));
STATIC( void,		MethInitC32S,  (PDaeData	data));
STATIC( void,		MethInitC43,   (PDaeData	data));
STATIC( void,		MethInitHW1,   (PDaeData	data));
STATIC( void,		MethInitHW2,   (PDaeData	data));
STATIC( void,		MethCalcROW,   (PDaeData	data));
STATIC( void,		MethInitRODAS1,(PDaeData	data));
STATIC( void,		MethInitRODAS2,(PDaeData	data));
STATIC( void,		MethInitRODAS3,(PDaeData	data));
STATIC( void,		MethInitDAE34, (PDaeData	data));
STATIC( void,		MethInitTRBDF2,(PDaeData	data));
STATIC( void,		MethInitHHT,(PDaeData	data));

#ifdef	EBUG_DAE
STATIC( void,		MethCheck,     (PDaeData	data));
#endif

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeIndexScale	- Skalierung eines Vektors mit H^i	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : h	  (i  ) - Momentane Schrittweite		     *
 *		inv	  (i  ) - Skalierung mit 1/H^i statt mit H^i?	     *
 *		idx	  (i  ) - DAE-Index der Gleichungen		     *
 *		s	  (i/o) - Skalierung				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 11-03-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	DaeIndexScale(
TValue		h,
TBool		inv,
PVector		idx,
PVector		s)
{
  TCount	n = s->n;
  TIndex	i, j;
  TValue	powh[4];

  Assert((idx), ("DaeIndexScale: Vektor idx muss definiert sein"));

  if (h > 1.0)
    return;

  if (inv)
  {
    powh[0] = 1.0;
    powh[1] = 1.0;
    powh[2] = 1.0 /  h;
    powh[3] = 1.0 / (h*h);
  }
  else
  {
    powh[0] = 1.0;
    powh[1] = 1.0;
    powh[2] = h;
    powh[3] = h*h;
  }

  for (j=1 ; j<=n ; j++)
  {
    i = (TIndex) (VectorGetVal(idx, j) + 0.5);

    if (i<0 || i>3)
      Warning((TXT("DaeIndexScale: invalid DAE index in eq.%d: %d"), j, i));
    else
      VectorMltVal(s, j, powh[i]);
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ToleranceScale	- Berechnung der komponentenweisen Toleranzen*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *		a	  (i  ) - absolute Toleranzen			     *
 *		x	  (i  ) - Loesung				     *
 *		s	  (i/o) - Skalierung				     *
 *									     *
 * Return     : PVector		- Skalierung				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *		23-07-98	- P.E.: absolute Toleranz vektoriell	     *
 *									     *
\*---------------------------------------------------------------------------*/

static	PVector ToleranceScale(
PDaeData	data,
PVector		a,
PVector		x,
PVector		s)
{
  TCount	n = x->n;
  TIndex	i;
  TValue	rel;
  TValue	a_i, x_i, s_i;

  rel = data->sca.reltol;			/* relative Toleranz	     */

  s = VectorResize(s, n);
  for (i=1 ; i<=n ; i++)
  {
    a_i = VectorGetVal(a, i);			/* absolute Toleranz	     */
    x_i = FABS(VectorGetVal(x, i));		/* i-te Komponente von x     */
    x_i = MAX(data->sca.small, x_i);		/* nach unten begrenzen      */

    s_i = a_i + rel * x_i;			/* Toleranz fuer i-te Komp.  */

    VectorSetVal(s, i, s_i);			/* Skalierung setzen	     */
  }

  return s;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ToleranceScal2	- Berechnung der komponentenweisen Toleranzen*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *		a	  (i  ) - absolute Toleranzen			     *
 *		x0	  (i  ) - Loesung alt				     *
 *		x1	  (i  ) - Loesung neu				     *
 *		s	  (i/o) - Skalierung				     *
 *									     *
 * Return     : PVector		- Skalierung				     *
 *									     *
 * Revisions  : 15-07-97	- written by Peter Ellsiepen		     *
 *		23-07-98	- P.E.: absolute Toleranz vektoriell	     *
 *									     *
\*---------------------------------------------------------------------------*/

static	PVector ToleranceScal2(
PDaeData	data,
PVector		a,
PVector		x0,
PVector		x1,
PVector		s)
{
  TCount	n = x0->n;
  TIndex	i;
  TValue	rel;
  TValue	a_i, x0_i, x1_i, s_i;

  rel = data->sca.reltol;			/* relative Toleranz	     */

  s = VectorResize(s, n);
  for (i=1 ; i<=n ; i++)
  {
    a_i  = VectorGetVal(a, i);			/* absolute Toleranz	     */

    x0_i = FABS(VectorGetVal(x0, i));		/* i-te Komponente von x0    */
    x1_i = FABS(VectorGetVal(x1, i));		/* i-te Komponente von x1    */

    s_i  = a_i + rel * MAX(x0_i, x1_i);		/* Toleranz fuer i-te Komp.  */

    VectorSetVal(s, i, s_i);			/* Skalierung setzen	     */
  }

  return s;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NewtonResidual	- Newton-Residuum f"ur Y-Version             *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : user	  (i/o) - Benutzer-Daten			     *
 *		x	  (i  ) - Aktuelles Z_i				     *
 *		res	  (  o) - Residuum  F(T+C_i*H, Y_i, Y_i')	     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

/*
 * x entspricht dem N"aherungswert f"ur Z_i = Y_i - y_n, d.h. dem Inkrement
 * der L"osung auf der Zwischenstufe i=STAGE.
 * Ausgewertet wird daher die Funktion F(t,y,y') mit den Argumenten:
 *
 * R(x) := F(T+C_i*H, y_n + x, 1/(h a_ii) * [x - G_i])
 *
 */

static	TBool	NewtonResidual(
Pointer		user,
PVector		x,
PVector        *res)
{
  PDaeData	data = (PDaeData)user;
  TIndex	i    = STAGE;
  TBool		ok;

  Assert((x == Z), ("NewtonResidual: x muss gleich Z sein!"));

  MemENTER(MEM_Daesolve);

  /*___ Berechne die aktuelle "stage solution" ______________________________*/

  Ys	 = VectorAdd(Y, x, Ys);		/* Y_i	= y_n + Z_i		     */

  /*___ Berechne die aktuelle "stage derivative" ____________________________*/

  YPs[i] = VectorSub(x, G, YPs[i]);	/* Y_i' = 1/(h a_ii) [Z_i-G_i]	     */
  VectorSMlt(FACINV, YPs[i]);

  /*___ Werte Funktion F(t,y,y') auf der Zwischenstufe aus __________________*/

  ok = data->fcn.fcn(&data->info, TCH, Ys, YPs[i], res);

  MemLEAVE();

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NewtonJacobian	- Newton-Jacobi-Matrix f"ur Y-Version        *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : user	  (i/o) - Benutzer-Daten			     *
 *		x	  (i  ) - Aktuelles Z_i				     *
 *		jac	  (  o) - Jacobi-Matrix dF/dZ_i			     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	NewtonJacobian(
Pointer		user,
PVector		x,
PMatrix        *jac)
{
  PDaeData	data = (PDaeData)user;
  TIndex	i    = STAGE;
  TBool		ok;

  Assert((x == Z), ("NewtonJacobian: x muss gleich Z sein!"));

  MemENTER(MEM_Daesolve);

  /*___ Berechne die aktuelle "stage solution" ______________________________*/

  Ys	 = VectorAdd(Y, x, Ys);		/* Y_i	= y_n + Z_i		     */

  /*___ Berechne die aktuelle "stage derivative" ____________________________*/

  YPs[i] = VectorSub(x, G, YPs[i]);	/* Y_i' = 1/(h a_ii) [Z_i-G_i]	     */
  VectorSMlt(FACINV, YPs[i]);

  /*___ Werte Funktion JF(t,y,y') auf der Zwischenstufe aus _________________*/

  ok = data->fcn.jac(&data->info, TCH, Ys, YPs[i], FAC, 1, jac);

  MemLEAVE();

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : RungeKuttaStep	- Schritt des (eingebetteten) RKV berechnen  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *		embedded  (i  ) - Fehlerschaetzung berechnen?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *		10-05-98	- P.E.: Diag.skal. verlagert in Modul Matrix *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	RungeKuttaStep(
PDaeData	data,
TBool		embedded)
{
  TBool		ok;
  TNewtonInfo	info;
  TIndex	i, j, i0;

  ok = TRUE;
  i0 = STAG0 ? 0 : 1;				/* Index der ersten Stufe    */

  /*-------------------------------------------------------------------------*\
   * I. Berechnung aller RK-Zwischenstufen mit (vereinfachtem) Newton	     *
  \*-------------------------------------------------------------------------*/

  /*___ Alle impliziten Stufen durchgehen (Stufe 0 ist letzter Zeitschritt) _*/

  for (i=1 ; ok && i<=S ; i++)
  {
    /*-----------------------------------------------------------------------*\
     * Ia. Initialisierungen / Ausgaben					     *
    \*-----------------------------------------------------------------------*/

    Message((TXT("+++++++++ Runge-Kutta stage no. %d +++++++++"), i));
    if (RICHARDSON)
      OutputXY(X_COUNTS+3, Y_STAGE, ("%8d", i));
    else
      OutputXY(X_COUNTS, Y_STAGE, ("%11d", i));

    /*___ Pruefe Diagonale A := data->rkm.a _________________________________*/

    if (A[i][i] == ZERO)
      Fatal(("Explizite Verfahren sind nicht vorgesehen"));

    /*___ Setze die globalen Variablen ______________________________________*/

    STAGE  = i;					/* setze aktuelle Stufe      */
    JACOK  = JACOK && SDIRK;			/* vereinf. N. nur bei SDIRK */

    FAC    = H * A[i][i];			/* Vorfaktor fuer JAC	     */
    FACINV = 1.0 / FAC;				/* Vorfaktor fuer FCN	     */

    DT	   = C[i] * H;				/* Stufenzeitschritt	     */
    TCH    = T + DT;				/* Stufenzeit		     */

    /*___ Berechne den Wert von G_i (akkummulierte Stufenableitung) _________*/

    VectorZero(G);
    for (j=i0 ; j<i ; j++)			/* G_i := h * SUM a_ij Y_j'  */
      G = VectorAddS(G, H*A[i][j], YPs[j], G);

    /*-----------------------------------------------------------------------*\
     * Ib. Berechne Z_i als unbekanntes Inkrement zur Zwischenstufe	     *
    \*-----------------------------------------------------------------------*/

    /*___ Berechne Startwert f"ur die "stage solution" ______________________*/

    if (i == 1)					/* Stufe 1?		     */
    {
      VectorZero(Z);				/* einfachster Startwert     */

#ifdef	USE_EXTRAPOLATED_START
      if (HOLD > ZERO)
      {
	Z = VectorSub(Y, YOLD, Z);
	VectorSMlt(H*A[i][i]/HOLD, Z);
      }
#endif	/* USE_EXTRAPOLATED_START */

    }
    else
    {
      /*
       * Sonst (i > 1) ist der Startwert das Inkrement Z der letzten Stufe.
       */

      /*___ Evtl. Sonderfall letzte Stufe: Startwert ist y^_{n+1} - y_n _____*/

      if (embedded && ESTIM && (S > SHAT)	/* eingebettetes Verfahren?  */
       && (i == SHAT+1))
      {
	if (ESTIF)
	  YHAT = VectorCopy(Ys, YHAT);		/* steif genauer Schaetzer   */
	else
	{
	  YHAT = VectorCopy(Y, YHAT);		/* berechne Loesung mit p^<p */
	  for (j=i0 ; j<=SHAT ; j++)
	    YHAT = VectorAddS(YHAT, H*BHAT[j], YPs[j], YHAT);
	}

	/*___ Evtl. Loesung der Ordnung p^ fuer innere Variablen berechnen __*/

	if (Q)
	{
	  if (ESTIF)
	    QHAT = VectorCopy(Qs, QHAT);	/* steif genauer Schaetzer   */
	  else
	  {
	    QHAT = VectorCopy(Q, QHAT);		/* berechne Loesung mit p^<p */
	    for (j=i0 ; j<=SHAT ; j++)
	      QHAT = VectorAddS(QHAT, H*BHAT[j], QPs[j], QHAT);
	  }
	}

	ERRFAC = 1.0;				/* Vorfaktor Fehlerschaetzer */

	Z = VectorSub(YHAT, Y, Z);		/* Startwert letzte Stufe    */
      }
    }

    /*___ Berechne das Inkrement Z_i der "stage solution" ___________________*/

    ok = NewtonSolve(&data->newton, data, Z, YTOL,
		     &JAC, &JACOK, &ETA[i], &info);

    /*
     * N.B.: "Nebenbei", d.h. in der Residuumsauswertung, wird jeweils die
     *	     Stufenableitung YPs[i] berechnet. Da nur diese nachher noch
     *	     gebraucht wird (Z_i aber nicht!), wird Z_i nur als Startwert
     *	     fuer die naechste Stufe benutzt; trotzdem ist Z_i aber die
     *	     Unbekannte im Newton-Verfahren!
     */
  }

  /*-------------------------------------------------------------------------*\
   * II. Newton-Verfahren ok? Loesungen der Ordnungen p und p^ bestimmen     *
  \*-------------------------------------------------------------------------*/

  if (!ok)
    NewtonPrint(&data->newton, info);
  else
  {
    /*___ Loesung der Ordnung p^ bisher nicht berechnet? ____________________*/

    if ((S == SHAT) && ESTIM && embedded)
    {
      YHAT = VectorCopy(Y, YHAT);		/* Loesung mit Ordnung p^<p */
      for (j=i0 ; j<=SHAT ; j++)
	YHAT = VectorAddS(YHAT, H*BHAT[j], YPs[j], YHAT);

      /*___ Evtl. L"osung von Ordnung p^ fuer innere Variablen berechnen ____*/

      if (Q)
      {
	QHAT = VectorCopy(Q, QHAT);		/* Loesung mit Ordnung p^<p */
	for (j=i0 ; j<=SHAT ; j++)
	  QHAT = VectorAddS(QHAT, H*BHAT[j], QPs[j], QHAT);
      }

      ERRFAC = 1.0;				/* Vorfaktor Fehlerschaetzer */
    }

    /*___ Steif genaues Verfahren? Dann ist Ys schon die Loesung! ___________*/

    if (!STIFF)
    {
      /*___ Nein? Dann L"osung von Ordnung p berechnen ______________________*/

      Ys = VectorCopy(Y, Ys);
      for (i=i0 ; i<=S ; i++)
	Ys = VectorAddS(Ys, H*B[i], YPs[i], Ys);

      /*___ Evtl. L"osung von Ordnung p fuer innere Variablen berechnen _____*/

      if (Q)
      {
	Qs = VectorCopy(Q, Qs);
	for (i=i0 ; i<=S ; i++)
	  Qs = VectorAddS(Qs, H*B[i], QPs[i], Qs);
      }
    }
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : RosenbrockStep	- Schritt des (eingebetteten) ROW berechnen  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *		embedded  (i  ) - Fehlerschaetzung berechnen?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 10-07-97	- written by Peter Ellsiepen		     *
 *		10-05-98	- P.E.: Diag.skal. verlagert in Modul Matrix *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	RosenbrockStep(
PDaeData	data,
TBool		embedded)
{
  TBool		ok   = TRUE;
  TNewtonInfo	info = NI_Ok;
  TMatrixInfo	lininfo;
  TValue	rnorm;
  TCount	n;
  TIndex	i, j;

  /*-------------------------------------------------------------------------*\
   * 0. Initialisierung: Systemmatrix aufbauen und faktorisieren	     *
  \*-------------------------------------------------------------------------*/

  /*
   * Das DAE-System ist F(t,y,y') = My' - f(t,y).
   *
   * - data->fcn.fcn: Auswertung von F(t,y,y') = My' - f(t,y)
   * - data->fcn.jac: Auswertung von dF/dy + 1/FAC*dF/dy' = 1/FAC*M - J
   *				 mit J=df/dy
   * - data->fcn.dft: Auswertung von dF/dt=-df/dt
   * - data->fcn.rhs: Auswertung von My' + f(t,y) mit geeignetem (t,y,y')
   *
   */

  /*___ Systemmatrix 1/(h*gamma_ii) M - J auswerten _________________________*/

  FAC	 = H * data->row.gamma[1][1];
  FACINV = 1.0 / FAC;				/* Vorfaktor fuer M=dF/dyp   */

  data->newton.jevs++;
  OutputXY(X_COUNTS, Y_JACEVS, ("%11d", data->newton.jevs));
  ok = ok && data->fcn.jac(&data->info, T, Y, YP, FAC, 1, &JAC);

  AssertFatal((JAC != NULL), ("ROW: Jacobimatrix muss definiert sein"));

  /*___ Ableitung dF/dt berechnen ___________________________________________*/

  if (data->fcn.dft)
    ok = ok && data->fcn.dft(&data->info, T, Y, &DFT);	/* Ableitung df/dt   */

  if (!ok)
    return FALSE;

  /*___ Faktorisierung der Matrix bzw. Vorkonditionierung ___________________*/

  ok = ok && data->newton.linfac(&data->newton.linpar, &data->newton.lindat,
				 &JAC);

  /*-------------------------------------------------------------------------*\
   * I. Berechnung aller ROW-Zwischenstufen durch Loesen von LGS	     *
  \*-------------------------------------------------------------------------*/

  /*
   * Die transformierten Zwischenstufenableitungen u_j werden
   * berechnet und in den Vektor-Variablen YPs[j] abgespeichert.
   *
   * Fuer die Stufengleichung siehe Hairer & Wanner (1991), S.121 Mitte.
   */

  /*___ Alle Rosenbrock-Stufen durchgehen ___________________________________*/

  for (i=1 ; ok && i<=S ; i++)
  {
    /*-----------------------------------------------------------------------*\
     * Ia. Initialisierungen / Ausgaben					     *
    \*-----------------------------------------------------------------------*/

    Message((TXT("+++++++++ Rosenbrock stage no. %d ++++++++++"), i));
    OutputXY(X_COUNTS, Y_STAGE, ("%11d", i));

    /*___ Setze die globalen Variablen ______________________________________*/

    STAGE  = i;					/* Stufe		     */
    DT	   = data->row.Alpha[i] * H;		/* Stufenzeitschritt	     */
    TCH    = T + DT;				/* Stufenzeit		     */

    /*-----------------------------------------------------------------------*\
     * Ib. Berechne die kombinierte rechte Seite My' + f(t,y)		     *
    \*-----------------------------------------------------------------------*/

    /*___ Berechne den Wert von Ys (Stufen-Groesse fuer Auswertung RHS) _____*/

    if (i < S || !ESTIF)
    {
      Ys = VectorCopy(Y, Ys);			/* Ys := y_n + SUM a_ij u_j  */
      for (j=1 ; j<i ; j++)
	Ys = VectorAddS(Ys, data->row.a[i][j], YPs[j], Ys);

      if (Q)
      {
	Qs = VectorCopy(Q, Qs);			/* Qs := y_n + SUM a_ij u_j  */
	for (j=1 ; j<i ; j++)
	  Qs = VectorAddS(Qs, data->row.a[i][j], QPs[j], Qs);
      }
    }
    else
    {
      Ys = VectorAddS(YHAT, data->row.a[i][SHAT], YPs[SHAT], Ys);

      if (Q)
	Qs = VectorAddS(QHAT, data->row.a[i][SHAT], QPs[SHAT], Qs);
    }

    /*___ Behalte den Wert von Ys bei steif genauem Schaetzer (RODAS) _______*/

    if (i >= SHAT && ESTIF)
    {
      YHAT = VectorCopy(Ys, YHAT);

      if (Q)
	QHAT = VectorCopy(Qs, QHAT);
    }

    /*___ Berechne den Wert von YPs[i] (Stufen-Ableitung fuer Auswertung RHS)*/

    VectorZero(YPs[i]);				/* YPs[i] := SUM c_ij/h u_j  */
    for (j=1 ; j<i ; j++)
      YPs[i] = VectorAddS(YPs[i], data->row.c[i][j]/H, YPs[j], YPs[i]);

    if (Q)
    {
      VectorZero(QPs[i]);			/* YPs[i] := SUM c_ij/h u_j  */
      for (j=1 ; j<i ; j++)
	QPs[i] = VectorAddS(QPs[i], data->row.c[i][j]/H, QPs[j], QPs[i]);
    }

    /*___ Berechne die kombinierte rechte Seite M.y' + f(t,y) _______________*/

    data->newton.fevs++;
    OutputXY(X_COUNTS, Y_FCNEVS, ("%11d", data->newton.fevs));
    ok = data->fcn.rhs(&data->info, TCH, Ys, YPs[i], &data->newton.r);

    /*-----------------------------------------------------------------------*\
     * Ic. Addiere den Zeitableitungs-Term gamma_i*h*df/dt=-gamma_i*h*dF/dt  *
    \*-----------------------------------------------------------------------*/

    if (DFT != NULL)
    {
      G = VectorCopy(DFT, G);
      VectorSMlt(-data->row.Gamma[i]*H, G);

      data->newton.r = VectorAdd(data->newton.r, G, data->newton.r);
    }

    /*-----------------------------------------------------------------------*\
     * Id. Gleichungssystem loesen: A*u_i=r				     *
    \*-----------------------------------------------------------------------*/

    /*___ LGS loesen: A*u_j=r _______________________________________________*/

    ok = ok && data->newton.linslv(&data->newton.linpar, &data->newton.lindat,
				   JAC, data->newton.r, &YPs[i], &lininfo);

    /*___ Pr"ufe auf Konvergenz im linearen L"oser __________________________*/

    if (!ok)
    {
      if (lininfo == MI_TooManySteps)
	info = NI_LinTooManySteps;		/* Zu viele Schritte!	     */
      else
	info = NI_LinBreakdown;			/* Sonstiger Fehler	     */

      break;
    }
  }

  /*-------------------------------------------------------------------------*\
   * II. Stufen-Loesungen ok? Loesungen der Ordnungen p und p^ bestimmen     *
  \*-------------------------------------------------------------------------*/

  if (!ok)
    NewtonPrint(&data->newton, info);
  else
  {
    /*___ Evtl. Loesung der Ordnung p^<p berechnen __________________________*/

    if (!ESTIF)					/* Nicht steif genau?	     */
    {
      YHAT = VectorCopy(Y, YHAT);
      for (i=1 ; i<=SHAT ; i++)
	YHAT = VectorAddS(YHAT, data->row.mhat[i], YPs[i], YHAT);

      if (Q)
      {
	QHAT = VectorCopy(Q, QHAT);
	for (i=1 ; i<=SHAT ; i++)
	  QHAT = VectorAddS(QHAT, data->row.mhat[i], QPs[i], QHAT);
      }
    }

    ERRFAC = 1.0;				/* Vorfaktor Fehlerschaetzer */

    /*___ Loesung der Ordnung p berechnen ___________________________________*/

    if (!STIFF)					/* Nicht steif genau?	     */
    {
      Ys = VectorCopy(Y, Ys);
      for (i=1 ; i<=S ; i++)
	Ys = VectorAddS(Ys, data->row.m[i], YPs[i], Ys);

      if (Q)
      {
	Qs = VectorCopy(Q, Qs);
	for (i=1 ; i<=S ; i++)
	  Qs = VectorAddS(Qs, data->row.m[i], QPs[i], Qs);
      }
    }
    else
    {
      Ys = VectorAddS(YHAT, data->row.m[S], YPs[S], Ys);

      if (Q)
	Qs = VectorAddS(QHAT, data->row.m[S], QPs[S], Qs);
    }

    /*___ Ableitung YPs[s] = k_s = 1/gamma_ss u_s - SUM c_sj u_s berechnen __*/

    /*
     * In den YPs[i] stehen nicht die echten Stufenableitungen
     * sondern die transformierten (u_j statt k_j).
     * Dies stoert das Verfahren selbst nicht, da die Ableitung
     * vom alten Zeitschritt nie gebraucht wird.
     *
     * Damit die Daten im Speicher konsistent sind (Update(..)
     * kopiert YPs[S] auf das aktuelle YP), wird hier noch die
     * richtige Stufenableitung berechnet.
     */

    i = S;
    VectorMltS(YPs[i], 1.0 / (data->row.gamma[i][i] * H));
    for (j=1 ; j<i ; j++)
      YPs[i] = VectorAddS(YPs[i], -data->row.c[i][j]/H, YPs[j], YPs[i]);

    if (Q)
    {
      VectorMltS(QPs[i], 1.0 / (data->row.gamma[i][i] * H));
      for (j=1 ; j<i ; j++)
	QPs[i] = VectorAddS(QPs[i], -data->row.c[i][j]/H, QPs[j], QPs[i]);
    }

    /*___ Evtl. auch Ableitung YPs[s^] = k_s^ berechnen _____________________*/

    if (USE_YHAT && !RICHARDSON)
    {
      i = SHAT;
      VectorMltS(YPs[i], 1.0 / (data->row.gamma[i][i] * H));
      for (j=1 ; j<i ; j++)
	YPs[i] = VectorAddS(YPs[i], -data->row.c[i][j]/H, YPs[j], YPs[i]);

      if (Q)
      {
	VectorMltS(QPs[i], 1.0 / (data->row.gamma[i][i] * H));
	for (j=1 ; j<i ; j++)
	  QPs[i] = VectorAddS(QPs[i], -data->row.c[i][j]/H, QPs[j], QPs[i]);
      }
    }

    /*___ Residuum des Systems auswerten und anzeigen _______________________*/

    /*
     * Dies ist ueberfluessig, nur als Kontrolle ...
     */

    data->newton.fevs++;
    OutputXY(X_COUNTS, Y_FCNEVS, ("%11d", data->newton.fevs));
    ok = data->fcn.fcn(&data->info, T+H, Ys, YPs[S], &data->newton.r);

    rnorm = VectorNorm2(data->newton.r);
    Message((TXT("Residual norm   ||r||_2 = " PF_V), rnorm));
    OutputXY(X_VALUES, Y_RESIDUAL, ("%15.8E", rnorm));
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name : HilbertHughesTaylorStep	- Schritt nach Newmark- bzw. 
 *                                    Hilbert-Hughes-Taylor-Verfahren berechnen  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 13-06-13	- written by Maik Schenke		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	HilbertHughesTaylorStep(
PDaeData	data)
{
  /* Funktionsdummy wegen Abaqus eingefügt wird aber (noch) nicht von 
   * PANDAS unterstuetzt.
   */
   
  Fatal(("Hier sollte ich nicht sein"));
  return FALSE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : EmbeddedStep	- Schritt des (eingebetteten) DIRK/ROW	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *		embedded  (i  ) - Fehlerschaetzung berechnen?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 10-07-97	- written by Peter Ellsiepen		     *
 *		10-05-98	- P.E.: Diag.skal. verlagert in Modul Matrix *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	EmbeddedStep(
PDaeData	data,
TBool		embedded)
{
  switch (data->type)
  {
    case TM_DIRK: return RungeKuttaStep(data, embedded);
    case TM_ROW:  return RosenbrockStep(data, embedded);
    case TM_HHT:  return HilbertHughesTaylorStep(data);
    default:	  Fatal(("Unbekannter Typ des Zeitintegrations-Verfahrens"));
  }

  return FALSE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : RichardsonStep	- Schritt mit Richardson-Fehlerschaetzung    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *		10-05-98	- P.E.: Diag.skal. verlagert in Modul Matrix *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	RichardsonStep(
PDaeData	data)
{
  TBool		ok = FALSE;
  TValue	t_old;				/* Merker fuer Zustand	     */
  TValue	h_old;
  PVector	y_old  = NULL;
  PVector	yp_old = NULL;
  PVector	q_old  = NULL;
  PVector	qp_old = NULL;

  /*-------------------------------------------------------------------------*\
   * 1. Fall: Benutze nachher die Loesung mit Schrittweite H		     *
  \*-------------------------------------------------------------------------*/
  if (USE_YHAT)
  {
    /*___ Merke den bisherigen Zustand ______________________________________*/

    t_old  = T;
    h_old  = H;
    y_old  = VectorCopy(Y , NULL);
    yp_old = VectorCopy(YP, NULL);

    q_old  = Q	? VectorCopy(Q , NULL) : NULL;
    qp_old = QP ? VectorCopy(QP, NULL) : NULL;

    /*___ Rechne zwei Schritte mit der halben Schrittweite __________________*/

    H	  = H/2.0;
    JACOK = FALSE;

    OutputXY(X_COUNTS+0, Y_STAGE, ("%-11s", "H"));
    ok	  =	  EmbeddedStep(data, FALSE);
    Update(data, FALSE);
    OutputXY(X_COUNTS+1, Y_STAGE, ("%c", 'H'));
    ok	  = ok && EmbeddedStep(data, FALSE);

    /*___ Speichere die Loesung hoeherer Ordnung in YHAT ____________________*/

    YHAT = VectorCopy(Ys, YHAT);		/* Loesung mit Ordnung P+1   */

    if (Q)
      QHAT = VectorCopy(Qs, QHAT);

    /*___ Setze den bisherigen Zustand zurueck ______________________________*/

    T  = t_old;
    H  = h_old;
    Y  = VectorCopy(y_old , Y);
    YP = VectorCopy(yp_old, YP);

    Q  = q_old	? VectorCopy(q_old , Q)  : NULL;
    QP = qp_old ? VectorCopy(qp_old, QP) : NULL;

    /*___ Rechne einen Schritt mit der vollen Schrittweite __________________*/

    /*
     * Danach steht in YHAT/QHAT die Loesung der Ordnung P+1
     *		und in Ys  /Qs	 die Loesung der Ordnung P.
     */

    JACOK = FALSE;

    OutputXY(X_COUNTS+2, Y_STAGE, ("%c", 'F'));
    ok	  = ok && EmbeddedStep(data, FALSE);

    /*___ Setze den Vorfaktor fuer den Fehlerschaetzer ______________________*/

    /*
     * Es gilt (siehe Toernig/Spelucci S. 178):
     *
     *	    2^p
     *	  ------- (Y - YHAT) = h^{p+1} * \phi_1 + O(h^{p+2})
     *	  2^p - 1
     *
     * Die linke Seite kann als Fehlerschaetzer verwendet werden.
     */

    ERRFAC = POW(2.0, P) / (POW(2.0, P) - 1.0);

    /*___ Gib die Zwischenspeicher wieder frei ______________________________*/

    VectorFree(y_old);
    VectorFree(yp_old);
    VectorFree(q_old);
    VectorFree(qp_old);
  }

  /*-------------------------------------------------------------------------*\
   * 2. Fall: Benutze nachher die Loesung mit Schrittweite H/2		     *
  \*-------------------------------------------------------------------------*/
  else
  {
    /*___ Merke den bisherigen Zustand ______________________________________*/

    t_old  = T;
    h_old  = H;
    y_old  = VectorCopy(Y , NULL);
    yp_old = VectorCopy(YP, NULL);

    q_old  = Q	? VectorCopy(Q , NULL) : NULL;
    qp_old = QP ? VectorCopy(QP, NULL) : NULL;

    /*___ Rechne einen Schritt mit der vollen Schrittweite __________________*/

    OutputXY(X_COUNTS+0, Y_STAGE, ("%-11s", "F"));
    ok = EmbeddedStep(data, FALSE);

    /*___ Speichere die Loesung niedrigerer Ordnung in YHAT _________________*/

    YHAT = VectorCopy(Ys, YHAT);		/* Loesung mit Ordnung P     */

    if (Q)
      QHAT = VectorCopy(Qs, QHAT);

    /*___ Rechne zwei Schritte mit der halben Schrittweite __________________*/

    H	  = H/2.0;
    JACOK = FALSE;

    OutputXY(X_COUNTS+1, Y_STAGE, ("%c", 'H'));
    ok	  = ok && EmbeddedStep(data, FALSE);
    Update(data, FALSE);
    OutputXY(X_COUNTS+2, Y_STAGE, ("%c", 'H'));
    ok	  = ok && EmbeddedStep(data, FALSE);

    JACOK = FALSE;

    /*
     * Jetzt steht in YHAT/QHAT die Loesung der Ordnung P
     *	       und in Ys  /Qs	die Loesung der Ordnung P+1.
     */

    /*___ Setze den Vorfaktor fuer den Fehlerschaetzer ______________________*/

    /*
     * Es gilt (siehe Toernig/Spelucci S. 178):
     *
     *	    2^p
     *	  ------- (Y - YHAT) = h^{p+1} * \phi_1 + O(h^{p+2})
     *	  2^p - 1
     *
     * Die linke Seite kann als Fehlerschaetzer verwendet werden.
     */

    ERRFAC = POW(2.0, P) / (POW(2.0, P) - 1.0);

#ifdef	NEVER
    /* Korrigierte Version Richardson-Extrapolation */
    VectorMltS(Ys, POW(2.0, P));
    Ys = VectorSub(Ys, YHAT, Ys);
    VectorMltS(Ys, 1.0 / (POW(2.0, P) - 1.0));
    ERRFAC = 1.0;
#endif

    /*___ Setze den bisherigen Zustand zurueck ______________________________*/

    T  = t_old;
    H  = h_old;
    Y  = VectorCopy(y_old , Y);
    YP = VectorCopy(yp_old, YP);

    Q  = q_old	? VectorCopy(q_old , Q)  : NULL;
    QP = qp_old ? VectorCopy(qp_old, QP) : NULL;

    VectorFree(y_old);
    VectorFree(yp_old);
    VectorFree(q_old);
    VectorFree(qp_old);
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Update		- Neue Loesung aufdatieren		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *		updtol	  (i  ) - Toleranzen aufdatieren?		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		Update(
PDaeData	data,
TBool		updtol)
{
  /*___ Update der stetigen Erweiterung? ____________________________________*/

#ifndef USE_EXTRAPOLATED_START
  if (CONTI)
#endif
  {
    HOLD =	H;
    TOLD =	T;
    YOLD =	VectorCopy(Y, YOLD);
    QOLD = Q  ? VectorCopy(Q, QOLD) : NULL;
  }

  /*___ Update der Loesung __________________________________________________*/

  if (USE_YHAT && !RICHARDSON)
  {
    T	 =	T + H;
    Y	 =	VectorCopy(YHAT     , Y );
    YP	 =	VectorCopy(YPs[SHAT], YP);
    Q	 = Q  ? VectorCopy(QHAT     , Q ) : NULL;
    QP	 = QP ? VectorCopy(QPs[SHAT], QP) : NULL;
#ifdef IMPLICITBC
    QEdge	 = QEdge  ? VectorCopy(QHATEdge     , QEdge ) : NULL; 
    QSurf	 = QSurf  ? VectorCopy(QHATSurf     , QSurf ) : NULL; 
#endif   
  }
  else
  {
    T	 =	T + H;
    Y	 =	VectorCopy(Ys	    , Y );
    YP	 =	VectorCopy(YPs[S   ], YP);
    Q	 = Q  ? VectorCopy(Qs	    , Q ) : NULL;
    QP	 = QP ? VectorCopy(QPs[S   ], QP) : NULL;
#ifdef IMPLICITBC
    QEdge	 = QEdge  ? VectorCopy(QsEdge       , QEdge ) : NULL;
    QSurf	 = QSurf  ? VectorCopy(QsSurf     , QSurf ) : NULL; 
#endif    
  }

  /*___ Update der Toleranzen _______________________________________________*/

  if (updtol)
  {
    YTOL =     ToleranceScale(data, YABSTOL, Y, YTOL);
    QTOL = Q ? ToleranceScale(data, QABSTOL, Q, QTOL) : NULL;
 /*   QTOLEdge = QEdge ? ToleranceScale(data, QABSTOLEdge, QEdge, QTOLEdge) :
 NULL; */
  }

  /*___ Benutzer-Update-Funktion ____________________________________________*/

  if (data->fcn.update)
    data->fcn.update(data);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Output		- Momentane Loesung ausgeben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten des Solvers			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		Output(
PDaeData	data)
{
  data->fcn.output(data, T, Y, YP);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : StandardStep	- Berechne einen Zeitschritt (Standard)      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *		info	  (  o) - Fehlermeldung				     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		StandardStep(
PDaeData	data,
TDaeInfo       *info)
{
  TBool		ok;
  TBool		last;			/* Letzter Schritt, Ende erreicht?   */

  /*-------------------------------------------------------------------------*\
   * 1. Initialisierungen						     *
  \*-------------------------------------------------------------------------*/

  *info = DI_Ok;
  ok	= TRUE;
  last	= FALSE;

  ErrorMessage("\n==========================================="
	       "=======================\n");

  /*-------------------------------------------------------------------------*\
   * 2. Zeitschritt rechnen, bis er akzeptiert wurde			     *
  \*-------------------------------------------------------------------------*/

  do
  {
    /*-----------------------------------------------------------------------*\
     * 2a. Neue Schrittweite setzen und begrenzen in HMIN <= H <= HMAX	     *
    \*-----------------------------------------------------------------------*/

    if (HNEW != H)				/* Neue Schrittweite?	     */
    {
      H     = MIN(HMAX, MAX(HMIN, HNEW));	/* Dann setzen und begrenzen */
      JACOK = FALSE;				/* und neue Jacobi-Matrix!   */
    }

    if (T + H*1.0001 >= TEND)			/* Ende erreicht?	     */
    {
      last  = TRUE;
      HEND  = H;				/* Vorschlag-SW merken,      */
      H     = TEND-T;				/* Ende genau treffen	     */
      JACOK = FALSE;				/* und neue Jacobi-Matrix!   */
    }

    Message((TXT("===== Time t=%10.3E, h=%10.3E ====="), T, H));
    OutputXY(X_VALUES, Y_TIME, ("%15.8G", T));
    OutputXY(X_VALUES, Y_H   , ("%15.8G", H));

    /*-----------------------------------------------------------------------*\
     * 2b. Berechnung der Loesung Ys bei T+H				     *
    \*-----------------------------------------------------------------------*/

    ok = EmbeddedStep(data, FALSE);
    STEPS++;					/* Schritt mitzaehlen	     */

    /*-----------------------------------------------------------------------*\
     * 2c. Fehler bei Newton-Verfahren? Schrittweite halbieren und nochmal!  *
    \*-----------------------------------------------------------------------*/

    if (errbrk_)				/* Benutzer-Abbruch?	     */
      break;

    if (!ok)
    {
      STEPS_ABORT++;				/* Schritt mit Newton-Fehler */
      ACCEPTED = FALSE;				/* Schritt nicht akzeptiert! */
      last     = FALSE;				/* Doch noch nicht am Ende!  */

      if (NCONTROL && H > HMIN)			/* Bei Newton-"SWS" steuern  */
      {
	KEEPSTEP = HKEEP;			/* Schrittweite festhalten   */
	HNEW	 = H/2.0;			/* Schrittweite halbieren    */
	ok	 = TRUE;
	continue;
      }
      else					/* Sonst Fehler und raus!    */
      {
	*info = DI_NewtonError;
	break;
      }
    }

    /*-----------------------------------------------------------------------*\
     * 2d. Schritt ok? Dann bei Newton-"SWS" evtl. neue Schrittweite setzen  *
    \*-----------------------------------------------------------------------*/

    STEPS_OK++;					/* Schritt war ok, zaehlen!  */
    ACCEPTED = TRUE;				/* Schritt wurde akzeptiert! */
    ERRTOL   = 0.0;				/* Keine Fehlerschaetzung!   */

    if (NCONTROL)
    {
      if      (data->newton.steps <= data->sca.nstepmin && H < HMAX)
      {
	if (KEEPSTEP)
	  KEEPSTEP--;
	else
	{
	  HFACTOR = HGROWTH;			/* Schrittweite vergroessern */
	  HNEW	  = H * HFACTOR;
	}
      }
      else if (data->newton.steps >= data->sca.nstepmax && H > HMIN)
      {
	KEEPSTEP = HKEEP;			/* Schrittweite festhalten   */
	HFACTOR  = HSHRINK;			/* Schrittweite verkleinern  */
	HNEW	 = H * HFACTOR;
      }
      else
	HNEW	 = H;
    }

  } while (!errbrk_ && !ACCEPTED && (H > HMIN));

  /*-------------------------------------------------------------------------*\
   * 3. Abschlussarbeiten: Anzeigen und Fehlermeldungen			     *
  \*-------------------------------------------------------------------------*/

  if (errbrk_)
    *info = DI_UserBreak;

  /*___ Anzahl erfolgreiche Schritte anzeigen _______________________________*/

  OutputXY(X_COUNTS, Y_STEPS, ("%11d", STEPS_OK));

  /*___ Fehlermeldung evtl. setzen __________________________________________*/

  if (*info == DI_Ok)
  {
    if (!ACCEPTED)				/* Nicht akzeptiert?	     */
      *info = DI_StepTooSmall;			/* ==> Schrittweite zu klein */
    else if (last)				/* Sonst: Ende erreicht?     */
      *info = DI_EndReached;
  }

  return (*info == DI_Ok || *info == DI_EndReached);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : AdaptiveStep	- Berechne einen gesteuerten Zeitschritt     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *		accept	  (i  ) - Zeitschritt unbedingt akzeptieren?	     *
 *		info	  (  o) - Fehlermeldung				     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		AdaptiveStep(
PDaeData	data,
TBool		accept,
TDaeInfo       *info)
{
  TBool		ok;
  TBool		last;			/* Letzter Schritt, Ende erreicht?   */
  TValue	facgus;			/* Faktor fuer Gustafsson-Controller */

  /*-------------------------------------------------------------------------*\
   * 1. Initialisierungen						     *
  \*-------------------------------------------------------------------------*/

  *info = DI_Ok;
  ok	= TRUE;
  last	= FALSE;

  Message(("\n==========================================="
	   "======================="));

  /*-------------------------------------------------------------------------*\
   * 2. Zeitschritt rechnen, bis er akzeptiert wird			     *
  \*-------------------------------------------------------------------------*/

  do
  {
    /*-----------------------------------------------------------------------*\
     * 2a. Neue Schrittweite setzen und begrenzen in HMIN <= H <= HMAX	     *
    \*-----------------------------------------------------------------------*/

    if (HNEW != H)				/* Neue Schrittweite?	     */
    {
      H     = MIN(HMAX, MAX(HMIN, HNEW));	/* Dann setzen und begrenzen */
      JACOK = FALSE;				/* und neue Jacobi-Matrix!   */
    }

    if (T + H*1.0001 >= TEND)			/* Ende erreicht?	     */
    {
      last  = TRUE;
      HEND  = H;				/* Vorschlag-SW merken,      */
      H     = TEND-T;				/* Ende genau treffen	     */
      JACOK = FALSE;				/* und neue Jacobi-Matrix!   */
    }

    Message((TXT("===== Time t=%10.3E, h=%10.3E ====="), T, H));
    OutputXY(X_VALUES, Y_TIME, ("%15.8G", T));
    OutputXY(X_VALUES, Y_H   , ("%15.8G", H));

    /*-----------------------------------------------------------------------*\
     * 2b. Berechnung der Loesung Ys und Vergleichsloesung YHAT bei T+H      *
    \*-----------------------------------------------------------------------*/

    if (RICHARDSON)
      ok = RichardsonStep(data	    );
    else
      ok = EmbeddedStep  (data, TRUE);

    STEPS++;					/* Schritt mitzaehlen	     */

    /*-----------------------------------------------------------------------*\
     * 2c. Fehler bei Newton-Verfahren? Schrittweite halbieren und nochmal!  *
    \*-----------------------------------------------------------------------*/

    if (errbrk_)				/* Benutzer-Abbruch?	     */
      break;

    if (!ok)
    {
      STEPS_ABORT++;				/* Schritt mit Newton-Fehler */
      ACCEPTED = FALSE;				/* Schritt nicht akzeptiert! */
      last     = FALSE;				/* Doch noch nicht am Ende!  */

      if (H > HMIN)				/* Schrittweite noch ok?     */
      {
	KEEPSTEP = HKEEP;			/* Schrittweite festhalten   */
	HNEW	 = H/2.0;			/* Schrittweite halbieren    */
	ok	 = TRUE;
	continue;
      }
      else					/* Sonst Fehler und raus!    */
      {
	*info = DI_NewtonError;
	break;
      }
    }

    /*-----------------------------------------------------------------------*\
     * 2d. Sch"atzung des lokalen Diskretisierungsfehlers                    *
    \*-----------------------------------------------------------------------*/

    /*
     * Zu den Normen (VectorNorm2S und VektorNormIS):
     *
     * Die aeusseren Variablen (Freiheitsgrade) werden mit einer gewichteten
     * 2-Norm (VectorNorm2S) bewertet. Das Ergebnis ist dann so etwas wie der
     * durchschnittliche relative Fehler. Dies macht Sinn, da die Werte der
     * Freiheitsgrade durch eine schwache Form (Integral) bestimmt werden.
     *
     * Die inneren Variablen (an Gauss-Knoten) werden mit einer gewichteten
     * Maximum-Norm (VectorNormIS) bewertet. Dadurch diktiert diejenige innere
     * Variable mit dem maximalen relativen Fehler das Verhalten. Dies macht
     * Sinn, da die Werte an Gauss-Knoten punktweise ausgewertet werden.
     */

    /*___ Differenz von Ys und YHAT ausrechnen ______________________________*/

    YDIFF = VectorSub(Ys, YHAT, YDIFF);
    DaeIndexScale(H, FALSE, YIDX, YDIFF);

    if (Q)
    {
      QDIFF = VectorSub(Qs, QHAT, QDIFF);
      DaeIndexScale(H, FALSE, QIDX, QDIFF);
    }

    /*___ Fehlersch"atzung ist die gewichtete Norm der Differenz ____________*/

    ERREST_Y = VectorNorm2S(YDIFF, YHAT, data->sca.small);
    Message((TXT("Error est. global var. U: " PF_V), ERREST_Y));

    if (Q)
    {
      ERREST_Q = VectorNormIS(QDIFF, QHAT, data->sca.small);
      Message((TXT("Error est. local  var. Q: " PF_V), ERREST_Q));
    }
    else
      ERREST_Q = ZERO;

    ERREST  = MAX(ERREST_Y, ERREST_Q);
    ERREST *= ERRFAC;

    Message((TXT("Error est.  t=%10.3E: " PF_V " ***"), T, ERREST));

    /*___ Fehlermass ist die mit den Toleranzen gewichtete Differenz ________*/

    if (data->type == TM_ROW)
      YTOL = ToleranceScal2(data, YABSTOL, Y, Ys, YTOL);

    ERRTOL_Y = VectorNorm2S(YDIFF, YTOL, ZERO);
    Message((TXT("Error meas. ERR/TOL in U: " PF_V), ERRTOL_Y));

    if (Q)
    {
      ERRTOL_Q = VectorNormIS(QDIFF, QTOL, ZERO);
      Message((TXT("Error meas. ERR/TOL in Q: " PF_V), ERRTOL_Q));
    }
    else
      ERRTOL_Q = ZERO;

    ERRTOL  = MAX(ERRTOL_Y, ERRTOL_Q);
    ERRTOL *= ERRFAC;

    OutputXY(X_VALUES, Y_ERROR, ("%15.8E", ERRTOL));
    Message((TXT("Error meas. t=%10.3E: " PF_V " ***"), T, ERRTOL));

    /*-----------------------------------------------------------------------*\
     * 2e. Schrittweitensteuerung					     *
    \*-----------------------------------------------------------------------*/

    /*___ ERR/TOL <= 1? (d.h. ERR <= TOL), dann Schritt akzeptieren _________*/

    ACCEPTED = (ERRTOL <= 1.0);

    if (data->sca.accept_hmin)			/* Corriger la fortune?      */
      ACCEPTED = ACCEPTED || (H <= HMIN + MACHEPS);

    ACCEPTED = ACCEPTED || accept;		/* Schritt unbedingt ok?     */

    /*___ Schrittweitenveraenderung berechnen _______________________________*/

    if (RICHARDSON)
      HFACTOR = POW(1.0/ERRTOL, 1.0/ P	      );/* Faktor Richardson ...     */
    else
      HFACTOR = POW(1.0/ERRTOL, 1.0/(PHAT+1.0));/* Faktor eingebettet ...    */

    HFACTOR *= HSAFETY;				/* ... mal Sicherheit <1 ... */

    /*___ Schritt akzeptiert? Dann Schrittweite evtl. vergroessern! _________*/

    if (ACCEPTED)
    {
      HFACTOR = MIN(HFACTOR, HGROWTH);		/* ... nach oben begrenzen   */

      if (accept)				/* Unbedingt akzeptiert?     */
	HFACTOR = 1.0;				/* Schritt NICHT verkleinern!*/

      if (GUSTAFSSON && !RICHARDSON)		/* Gustafsson-Controller?    */
      {
	if (STEPS_OK >= 1 && ERRACC != 0.0)
	{
	  facgus  = 1.0 / ((HACC/H)*POW(ERRTOL*ERRTOL/ERRACC, 1.0/(PHAT+1.0)));
	  facgus  = MAX(HSHRINK, MIN(HGROWTH, HSAFETY*facgus));
	  HFACTOR = MIN(HFACTOR, facgus);
	}
	HACC   = H;
	ERRACC = MAX(1.0E-2, ERRTOL);
      }

      if ((KEEPSTEP > 0)			/* Letzter Schritt abgelehnt */
       || (HFACTOR  < HTHRESH))			/* ... oder Aenderung zu ger.*/
      {
	HNEW  = MIN(H, H*HFACTOR);		/* Dann evtl. verkleinern!   */
	KEEPSTEP--;
      }
      else
	HNEW = H * HFACTOR;			/* Sonst vergroessern!	     */

      STEPS_OK++;				/* Schritt ist o.k.!	     */
    }

    /*___ Schritt verworfen? Dann Schrittweite verkleinern! _______________*/

    else
    {
      Warning((TXT("!!! time step rejected: t=%f, h=%f !!!"), T, H));

      HFACTOR  = MAX(HFACTOR, HSHRINK);		/* ... nach unten begrenzen  */
      HNEW     = H * HFACTOR;			/* Schrittweite verkleinern  */
      KEEPSTEP = HKEEP;				/* Schrittweite festhalten   */

      last     = FALSE;				/* Doch noch nicht am Ende!  */
      STEPS_BAD++;				/* Schritt wird wiederholt!  */
    }

  } while (!errbrk_ && !ACCEPTED && (H > HMIN));

  /*-------------------------------------------------------------------------*\
   * 3. Abschlussarbeiten: Anzeigen und Fehlermeldungen			     *
  \*-------------------------------------------------------------------------*/

  if (errbrk_)
    *info = DI_UserBreak;

  /*___ Anzahl erfolgreiche Schritte anzeigen _______________________________*/

  OutputXY(X_COUNTS, Y_STEPS, ("%11d", STEPS_OK));

  /*___ Fehlermeldung evtl. setzen __________________________________________*/

  if (*info == DI_Ok)
  {
    if (!ACCEPTED)				/* Nicht akzeptiert?	     */
      *info = DI_StepTooSmall;			/* ==> Schrittweite zu klein */
    else if (last)				/* Sonst: Ende erreicht?     */
      *info = DI_EndReached;
  }

  return (*info == DI_Ok || *info == DI_EndReached);
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur implizit Euler 1. Ordnung           *
\*---------------------------------------------------------------------------*/
static	void	MethInitE1(
PDaeData	data)
{
  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 1; PHAT = 1;
  S    = 1; P	 = 1;

  C[1] = 1.0; A[1][1] = 1.0;
	      B   [1] = 1.0;
	      BHAT[1] = 1.0;

  EULER = TRUE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = FALSE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Trapezregel    2. Ordnung           *
\*---------------------------------------------------------------------------*/
static	void	MethInitT2(
PDaeData	data)
{
  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 1; PHAT = 2;
  S    = 1; P	 = 2;

  C[0] = 0.0; A[0][0] = 0.0;
  C[1] = 1.0; A[1][0] = 0.5; A[1][1] = 0.5;
	      B   [0] = 0.5; B	 [1] = 0.5;
	      BHAT[0] = 0.5; BHAT[1] = 0.5;

  EULER = FALSE;
  STAG0 = TRUE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = FALSE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur implizite Mittelpunktregel 2. Ordn. *
\*---------------------------------------------------------------------------*/
static	void	MethInitM2(
PDaeData	data)
{
  MemSet(A, 0, sizeof(A));

  SHAT = 1; PHAT = 2;
  S    = 1; P	 = 2;

  C[1] = 0.5; A[1][1] = 0.5;
	      B   [1] = 1.0;
	      BHAT[1] = 1.0;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = FALSE;
  ESTIF = FALSE;
  ESTIM = FALSE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von ALEXANDER 2. Ordnung      *
\*---------------------------------------------------------------------------*/
static	void	MethInitA2(
PDaeData	data)
{
  TValue	alpha = 1.0 - SQRT(0.5);

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 2; PHAT = 2;
  S    = 2; P	 = 2;

  C[1] = alpha; A[1][1] = alpha;
  C[2] = 1.0;	A[2][1] = 1.0 - alpha;	A[2][2] = alpha;
		B   [1] = 1.0 - alpha;	B   [2] = alpha;
		BHAT[1] = 1.0 - alpha;	BHAT[2] = alpha;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = FALSE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Trapez/Euler   2./1. Ordnung        *
\*---------------------------------------------------------------------------*/
static	void	MethInitT21(
PDaeData	data)
{
  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 1; PHAT = 1;
  S    = 2; P	 = 2;

  C[0] = 0.0; A[0][0] = 0.0;
  C[1] = 1.0; A[1][0] = 0.0; A[1][1] = 1.0;
  C[2] = 1.0; A[2][0] = 0.5; A[2][1] = 0.0; A[2][2] = 0.5;
	      B   [0] = 0.5; B	 [1] = 0.0; B	[2] = 0.5;
	      BHAT[0] = 0.0; BHAT[1] = 1.0;

  BCON[1][0] = 0.5;
  BCON[1][1] = 0.0;
  BCON[1][2] = 0.5;

  EULER = FALSE;
  STAG0 = TRUE;
  SDIRK = FALSE;
  STIFF = TRUE;
  ESTIF = TRUE;
  ESTIM = TRUE;
  CONTI = TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Mittelp./Euler 2./1. Ordnung        *
\*---------------------------------------------------------------------------*/
static	void	MethInitM21(
PDaeData	data)
{
  MemSet(A, 0, sizeof(A));

  SHAT = 1; PHAT = 1;
  S    = 2; P	 = 2;

  C[1] = 1.0; A[1][1] = 1.0;
  C[2] = 0.5; A[2][1] = 0.0; A[2][2] = 0.5;
	      B   [1] = 0.0; B	 [2] = 1.0;
	      BHAT[1] = 1.0; BHAT[2] = 0.0;

  BCON[1][1] = 0.0;
  BCON[1][2] = 1.0;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = FALSE;
  STIFF = FALSE;
  ESTIF = FALSE;
  ESTIM = TRUE;
  CONTI = TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von ALEXANDER 2./1. Ordnung   *
 *		(2 Stufen, Verf. 1. Ordnung A-stabil, P.E. 01/1999)	     *
\*---------------------------------------------------------------------------*/
static	void	MethInitA21(
PDaeData	data)
{
  TValue	alpha = 1.0 - SQRT(0.5);
/*TValue	alhat = 3.0 - SQRT(8.0); untere Stabilit"atsgrenze */
  TValue	alhat = 2.0 - 5.0/4.0*SQRT(2.0);

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 2; PHAT = 1;
  S    = 2; P	 = 2;

  C[1] = alpha; A[1][1] = alpha;
  C[2] = 1.0;	A[2][1] = 1.0 - alpha;	A[2][2] = alpha;
		B   [1] = 1.0 - alpha;	B   [2] = alpha;
		BHAT[1] = 1.0 - alhat;	BHAT[2] = alhat;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = TRUE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von ALEXANDER 2./1. Ordnung   *
 *		(3 Stufen, Verf. 1. Ordnung implizit Euler, P.E. 01/1999)    *
\*---------------------------------------------------------------------------*/
static	void	MethInitA21S(
PDaeData	data)
{
  TValue	alpha = 1.0 - SQRT(0.5);

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 2; PHAT = 1;
  S    = 3; P	 = 2;

  C[1] = alpha; A[1][1] = alpha;
  C[2] = 1.0;	A[2][1] = 0.0;		A[2][2] = 1.0;
  C[3] = 1.0;	A[3][1] = 1.0 - alpha;	A[3][2] = 0.0;	A[3][3] = alpha;
		B   [1] = 1.0 - alpha;	B   [2] = 0.0;	B   [3] = alpha;
		BHAT[1] = 0.0;		BHAT[2] = 1.0;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = FALSE;
  STIFF = TRUE;
  ESTIF = TRUE;
  ESTIM = TRUE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von CASH 3./2. Ordnung        *
 *		(Berechnung der Gewichte wie in der Originalarbeit)	     *
\*---------------------------------------------------------------------------*/
static	void	MethInitC32Original(
PDaeData	data)
{
  TValue	alpha = 0.43586652150845899947;
  TValue	tau2  = (alpha*alpha - 3.0/2.0*alpha + 1.0/3.0)
		      / (alpha*alpha -	   2.0*alpha + 1.0/2.0);
  TValue	b1    = (tau2/2.0 - 1.0/6.0) / ((tau2-alpha)*(1.0-alpha));
  TValue	b2    = (alpha/2.0 - 1.0/6.0) / ((alpha-tau2)*(1.0-tau2));
  TValue	c1    = (tau2 - 0.5) / (tau2 - alpha);
  TValue	c2    = (alpha - 0.5) / (alpha - tau2);

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 2; PHAT = 2;
  S    = 3; P	 = 3;

  C[1] = alpha; A[1][1] = alpha;
  C[2] = tau2;	A[2][1] = tau2 - alpha; A[2][2] = alpha;
  C[3] = 1.0;	A[3][1] = b1;		A[3][2] = b2;	A[3][3] = alpha;
		B   [1] = b1;		B   [2] = b2;	B   [3] = alpha;
		BHAT[1] = c1;		BHAT[2] = c2;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = TRUE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von CASH 3./2. Ordnung        *
 *		(Berechnung der Gewichte wie bei P. Fritzen)		     *
\*---------------------------------------------------------------------------*/
static	void	MethInitC32Fritzen(
PDaeData	data)
{
  TValue	gamma = 0.43586652150845899947;
  TValue	delta = 0.25*(6.0*gamma*gamma - 20.0*gamma + 5.0);
  TValue	alpha = 1.0 - delta - gamma;
  TValue	c2    = (1.0 + gamma) / 2.0;
  TValue	a21   = (1.0 - gamma) / 2.0;
  TValue	b1    =       gamma	  / (1.0 - gamma);
  TValue	b2    = (2.0*gamma - 1.0) / (gamma - 1.0);

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 2; PHAT = 2;
  S    = 3; P	 = 3;

  C[1] = gamma; A[1][1] = gamma;
  C[2] = c2;	A[2][1] = a21;	  A[2][2] = gamma;
  C[3] = 1.0;	A[3][1] = alpha;  A[3][2] = delta;  A[3][3] = gamma;
		B   [1] = alpha;  B   [2] = delta;  B	[3] = gamma;
		BHAT[1] = b1;	  BHAT[2] = b2;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = TRUE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von CASH 3./2. Ordnung        *
 *		(Steif genauer Fehlerschaetzer wie bei P. Fritzen)	     *
\*---------------------------------------------------------------------------*/
static	void	MethInitC32S(
PDaeData	data)
{
  TValue	gamma = 0.43586652150845899947;
  TValue	delta = (6.0*gamma*gamma - 20.0*gamma + 5.0)/4.0;
  TValue	alpha = 1.0 - gamma - delta;
  TValue	beta  = 1.0/(2.0*gamma) - 1.0;

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 3; PHAT = 2;
  S    = 4; P	 = 3;

  C[0]	  = 0.0;
  A[0][0] = 0.0;

  C[1]	  = gamma;
  A[1][0] = 0.0;
  A[1][1] = gamma;

  C[2]	  = (1.0 + gamma) / 2.0;
  A[2][0] =  0.0;
  A[2][1] = (1.0 - gamma) / 2.0;
  A[2][2] = gamma;

  C[3]	  = 1.0;
  A[3][0] = 1.0 -  beta - gamma;
  A[3][1] = beta;
  A[3][2] = 0.0;
  A[3][3] = gamma;

  BHAT[0] = 1.0 -  beta - gamma;
  BHAT[1] = beta;
  BHAT[2] = 0.0;
  BHAT[3] = gamma;

  C[4]	  = 1.0;
  A[4][0] = 0.0;
  A[4][1] = alpha;
  A[4][2] = delta;
  A[4][3] = 0.0;
  A[4][4] = gamma;

  B   [0] = 0.0;
  B   [1] = alpha;
  B   [2] = delta;
  B   [3] = 0.0;
  B   [4] = gamma;

  EULER = FALSE;
  STAG0 = TRUE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = TRUE;
  ESTIM = TRUE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von CASH 4./3. Ordnung        *
 *		(Berechnung der Gewichte wie in der Originalarbeit)	     *
\*---------------------------------------------------------------------------*/
static	void	MethInitC43Original(
PDaeData	data)
{
  TValue	alpha =  0.435866521508;
  TValue	b1    =  0.896869652944;
  TValue	b2    =  0.0182725272734;
  TValue	b3    = -0.0845900310706;
  TValue	b4    = -0.266418670647;
  TValue	c1    =  0.776691932910;
  TValue	c2    =  0.0297472791484;
  TValue	c3    = -0.0267440239074;
  TValue	c4    =  0.220304811849;

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 4; PHAT = 3;
  S    = 5; P	 = 4;

  C[1]	  = alpha;
  C[2]	  = -0.7;
  C[3]	  =  0.8;
  C[4]	  =  0.924556761814;
  C[5]	  =  1.0;

  A[1][1] = alpha;

  A[2][1] = -1.13586652150;
  A[2][2] = alpha;

  A[3][1] =  1.08543330679;
  A[3][2] = -0.721299828287;
  A[3][3] = alpha;

  A[4][1] =  0.416349501547;
  A[4][2] =  0.190984004184;
  A[4][3] = -0.118643265417;
  A[4][4] = alpha;

  A[5][1] = b1;
  A[5][2] = b2;
  A[5][3] = b3;
  A[5][4] = b4;
  A[5][5] = alpha;

  B   [1] = b1;
  B   [2] = b2;
  B   [3] = b3;
  B   [4] = b4;
  B   [5] = alpha;

  BHAT[1] = c1;
  BHAT[2] = c2;
  BHAT[3] = c3;
  BHAT[4] = c4;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = TRUE;
  CONTI = FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von CASH 4./3. Ordnung        *
 *		(Berechnung der Gewichte wie in bei Hairer/Wanner)	     *
\*---------------------------------------------------------------------------*/
static	void	MethInitC43Hairer(
PDaeData	data)
{
  TValue	gamma =  0.435866521508;
  TValue	b1    =  0.8968696529601227;
  TValue	b2    =  0.01827252727375019;
  TValue	b3    = -0.08459003107204903;
  TValue	b4    = -0.2664186706514698;
  TValue	c1    =  0.7766919329240519;
  TValue	c2    =  0.02974727914892440;
  TValue	c3    = -0.02674402390799118;
  TValue	c4    =  0.2203048118533693;

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 4; PHAT = 3;
  S    = 5; P	 = 4;

  C[1]	  = gamma;
  C[2]	  = -0.7;
  C[3]	  =  0.8;
  C[4]	  =  0.9245567618135719;
  C[5]	  =  1.0;

  A[1][1] = gamma;

  A[2][1] = -1.135866521520848;
  A[2][2] = gamma;

  A[3][1] =  1.085433306806816;
  A[3][2] = -0.7212998283001322;
  A[3][3] = gamma;

  A[4][1] =  0.4163495015551462;
  A[4][2] =  0.1909840041868866;
  A[4][3] = -0.1186432654194912;
  A[4][4] = gamma;

  A[5][1] = b1;
  A[5][2] = b2;
  A[5][3] = b3;
  A[5][4] = b4;
  A[5][5] = gamma;

  B   [1] = b1;
  B   [2] = b2;
  B   [3] = b3;
  B   [4] = b4;
  B   [5] = gamma;

  BHAT[1] = c1;
  BHAT[2] = c2;
  BHAT[3] = c3;
  BHAT[4] = c4;

  BCON[1][1] =	2.112082899077473;
  BCON[1][2] =	0.1273639445159853;
  BCON[1][3] = -0.3798654022575443;
  BCON[1][4] = -4.401220121836469;
  BCON[1][5] =	3.541638680500555;

  BCON[2][1] = -0.6865498587287160;
  BCON[2][2] = -0.2807838246653259;
  BCON[2][3] =	0.098264743591661070;
  BCON[2][4] =	4.572779767598850;
  BCON[2][5] = -3.703710827796469;

  BCON[3][1] = -1.375670368000340;
  BCON[3][2] =	0.2525659248763545;
  BCON[3][3] =	0.6047065953073244;
  BCON[3][4] =	2.992426147725389;
  BCON[3][5] = -2.474028299908727;

  BCON[4][1] =	0.8470069805952454;
  BCON[4][2] = -0.080873517453599330;
  BCON[4][3] =	0.4076959677119377;
  BCON[4][4] = -3.430404464134349;
  BCON[4][5] =	3.071966968704641;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = TRUE;
  CONTI = TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von Hairer/Wanner, gamma=1/4  *
\*---------------------------------------------------------------------------*/
static	void	MethInitHW1(
PDaeData	data)
{
  TValue	gamma =   1.0/ 4.0;
  TValue	b1    =  25.0/24.0;
  TValue	b2    = -49.0/48.0;
  TValue	b3    = 125.0/16.0;
  TValue	b4    = -85.0/12.0;
  TValue	c1    =  59.0/48.0;
  TValue	c2    = -17.0/96.0;
  TValue	c3    = 225.0/32.0;
  TValue	c4    = -85.0/12.0;

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 4; PHAT = 3;
  S    = 5; P	 = 4;

  C[1]	  = gamma;
  C[2]	  =    0.75;
  C[3]	  =   11.0/20.0;
  C[4]	  =    0.5;
  C[5]	  =    1.0;

  A[1][1] = gamma;

  A[2][1] =    0.5;
  A[2][2] = gamma;

  A[3][1] =   17.0/50.0;
  A[3][2] =   -1.0/25.0;
  A[3][3] = gamma;

  A[4][1] =  371.0/1360.0;
  A[4][2] = -137.0/2720.0;
  A[4][3] =   15.0/ 544.0;
  A[4][4] = gamma;

  A[5][1] = b1;
  A[5][2] = b2;
  A[5][3] = b3;
  A[5][4] = b4;
  A[5][5] = gamma;

  B   [1] = b1;
  B   [2] = b2;
  B   [3] = b3;
  B   [4] = b4;
  B   [5] = gamma;

  BHAT[1] = c1;
  BHAT[2] = c2;
  BHAT[3] = c3;
  BHAT[4] = c4;

  BCON[1][1] =	  11.0/  3.0;
  BCON[1][2] =	  11.0/  2.0;
  BCON[1][3] =	-125.0/ 18.0;
  BCON[1][4] =	   0.0;
  BCON[1][5] =	 -11.0/  9.0;

  BCON[2][1] =	-463.0/ 72.0;
  BCON[2][2] =	-385.0/ 16.0;
  BCON[2][3] = 20125.0/432.0;
  BCON[2][4] =	 -85.0/  4.0;
  BCON[2][5] =	 557.0/108.0;

  BCON[3][1] =	 217.0/ 36.0;
  BCON[3][2] =	 661.0/ 24.0;
  BCON[3][3] = -8875.0/216.0;
  BCON[3][4] =	  85.0/  6.0;
  BCON[3][5] =	-359.0/ 54.0;

  BCON[4][1] =	 -20.0/  9.0;
  BCON[4][2] =	 -10.0;
  BCON[4][3] =	 250.0/ 27.0;
  BCON[4][4] =	   0.0;
  BCON[4][5] =	  80.0/ 27.0;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = TRUE;
  CONTI = TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von Hairer/Wanner, gamma=4/15 *
\*---------------------------------------------------------------------------*/
static	void	MethInitHW2(
PDaeData	data)
{
  TValue	gamma =  4.0/15.0;
  TValue	b1    =  2.100115700566933;
  TValue	b2    = -0.7677800284445977;
  TValue	b3    =  2.399816361080026;
  TValue	b4    = -2.998818699869028;
  TValue	c1    =  8.056546718279736;
  TValue	c2    = -0.2708067299897391;
  TValue	c3    =  6.090657832685475;
  TValue	c4    = -7.555555555555556;

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 4; PHAT = 3;
  S    = 5; P	 = 4;

  C[1]	  = gamma;
  C[2]	  =   23.0/30.0;
  C[3]	  =   17.0/30.0;
  C[4]	  = 2881.0/28965.0 + gamma;
  C[5]	  =    1.0;

  A[1][1] = gamma;

  A[2][1] =    0.5;
  A[2][2] = gamma;

  A[3][1] =    0.3541539528432732;
  A[3][2] =   -0.05415395284327323;
  A[3][3] = gamma;

  A[4][1] =    0.08515494131138652;
  A[4][2] =   -0.06484332287891555;
  A[4][3] =    0.07915325296404206;
  A[4][4] = gamma;

  A[5][1] = b1;
  A[5][2] = b2;
  A[5][3] = b3;
  A[5][4] = b4;
  A[5][5] = gamma;

  B   [1] = b1;
  B   [2] = b2;
  B   [3] = b3;
  B   [4] = b4;
  B   [5] = gamma;

  BHAT[1] = c1;
  BHAT[2] = c2;
  BHAT[3] = c3;
  BHAT[4] = c4;

  BCON[1][1] =	 24.74416644927758;
  BCON[1][2] =	 -4.325375951824688;
  BCON[1][3] =	 41.39683763286316;
  BCON[1][4] =	-61.04144619901784;
  BCON[1][5] =	 -3.391332232917013;

  BCON[2][1] =	-51.98245719616925;
  BCON[2][2] =	 10.52501981094525;
  BCON[2][3] = -154.2067922191855;
  BCON[2][4] =	214.3082125319825;
  BCON[2][5] =	 14.71166018088679;

  BCON[3][1] =	 33.14347947522142;
  BCON[3][2] =	-19.72986789558523;
  BCON[3][3] =	230.4878502285804;
  BCON[3][4] = -287.6629744338197;
  BCON[3][5] =	-18.99932366302254;

  BCON[4][1] =	 -5.905188728329743;
  BCON[4][2] =	 13.53022403646467;
  BCON[4][3] = -117.6778956422581;
  BCON[4][4] =	134.3962081008550;
  BCON[4][5] =	  8.678995715052762;

  EULER = FALSE;
  STAG0 = FALSE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = TRUE;
  CONTI = TRUE;
}
/*---------------------------------------------------------------------------*\
 *		Setze BUTCHER-Array f"ur Verf. von TRBDF2 Ordnung        *
 *               Heider 20/03/2008
\*---------------------------------------------------------------------------*/
static	void	MethInitTRBDF2(
PDaeData	data)
{
 
   TValue	alpha =  2.0 - SQRT(2);

  TValue	a12    = alpha/2.0;
  TValue	a22    = alpha/2.0;
  TValue	a13    = (3.0*alpha-alpha*alpha-1.0)/(2.0*alpha);
  TValue	a23    = (1.0-alpha)/(2.0*alpha);
  TValue	a33    = alpha/2.0;
  TValue	b1    = (3.0*alpha-alpha*alpha-1.0)/(2.0*alpha);
  TValue	b2    = (1.0-alpha)/(2.0*alpha);
  TValue	b3    = alpha/2.0;
  TValue	bh1    = (3.0*alpha-1.0)/(6.0*alpha);
  TValue	bh2    = 1.0/(6.0*alpha*(1.0-alpha));
  TValue	bh3    = (2.0-3.0*alpha)/(6.0*(1.0-alpha));

  MemSet(C   , 0, sizeof(C   ));
  MemSet(A   , 0, sizeof(A   ));
  MemSet(BHAT, 0, sizeof(BHAT));
  MemSet(B   , 0, sizeof(B   ));
  MemSet(BCON, 0, sizeof(BCON));

  SHAT = 3; PHAT = 3;
  S    = 2; P	 = 2;

  C[0] = 0.0  ; A[0][0] = 0.0;
  C[1] = alpha; A[1][0] = a12; A[1][1] = a22;
  C[2] = 1.0  ; A[2][0] = a13; A[2][1] = a23; A[2][2] = a33;
	        B[0]    = b1 ; B[1]    = b2 ; B[2]    = b3 ;
	        BHAT[0] = bh1; BHAT[1]  = bh2; BHAT[2] = bh3;

  BCON[1][0] = b1;
  BCON[1][1] = b2;
  BCON[1][2] = b3;

  EULER = FALSE;
  STAG0 = TRUE;
  SDIRK = TRUE;
  STIFF = TRUE;
  ESTIF = FALSE;
  ESTIM = FALSE;
  CONTI = FALSE;

}
/*---------------------------------------------------------------------------*\
 *          Setze Koeffizienten des Hilbert-Hughes-Taylor-Verfahrens         *
\*---------------------------------------------------------------------------*/
static	void	MethInitHHT(
PDaeData	data)
{
  data->hht.alpha = 0.0;
  data->hht.beta  = 0.25 * (1 - data->hht.alpha) * (1 - data->hht.alpha);
  data->hht.gamma = 0.5 - data->hht.alpha;
}

/*---------------------------------------------------------------------------*\
 *		Berechne intern benoetigte ROW-Gewichte			     *
\*---------------------------------------------------------------------------*/
static	void	MethCalcROW(
PDaeData	data)
{
  PMatrix	GAMMA1 = NULL;
  PMatrix	GAMMA  = NULL;
  PMatrix	ALPHA  = NULL;
  PMatrix	a      = NULL;
  PMatrix	c      = NULL;
  PVector	bhat   = NULL;
  PVector	b      = NULL;
  PVector	mhat   = NULL;
  PVector	m      = NULL;
  TFactorData	d;
  TIndex	i, j;

  /*
   * vgl. Hairer & Wanner (1991): "Solving ODEs II: Stiff and DAE problems",
   * S. 120 ff.
   */

  /*___________ Matrix GAMMA aufbauen und invertieren -> GAMMA1 _____________*/

  d.Sr = d.Sc = NULL;
  d.Pr = d.Pc = NULL;

  GAMMA = MatrixNew(MT_Dense, S, S);

  for (i=1 ; i<=S ; i++)
    for (j=1 ; j<=S ; j++)
      MatrixSetVal(GAMMA, i, j, data->row.gamma[i][j]);

  GAMMA1 = MatrixNew(MT_Dense, S, S);
  MatrixIdentity(GAMMA1);
  MatrixFactorLU(GAMMA, &d);
  MatrixSolveLUM(GAMMA, &d, GAMMA1);

  /*___________ Matrix ALPHA aufbauen und a_ij berechnen ____________________*/

  /*
   * (a_ij) = (alpha_ij) * GAMMA^-1
   */

  ALPHA = MatrixNew(MT_Dense, S, S);

  for (i=1 ; i<=S ; i++)
    for (j=1 ; j<=S ; j++)
      MatrixSetVal(ALPHA, i, j, data->row.alpha[i][j]);

  a = MatrixMlt(ALPHA, GAMMA1, a);

  /*___________ Matrix C und Vektor m berechnen _____________________________*/

  /*
   * C = diag(gamma_11^-1...gamma_ss^-1) - GAMMA^-1
   */

  c = MatrixNew(MT_Dense, S, S);
  MatrixZero(c);

  for (i=1 ; i<=S ; i++)
  {
    MatrixSetVal(c, i, i, 1.0 / data->row.gamma[i][i]);
    for (j=1 ; j<=i ; j++)
      MatrixAddVal(c, i, j, -MatrixGetVal(GAMMA1, i, j));
  }

  /*
   * m = (b_1, ..., b_s) GAMMA^-1
   */

  bhat = VectorNew(S);
  b    = VectorNew(S);

  for (i=1 ; i<=S ; i++)
  {
    VectorSetVal(bhat, i, data->row.bhat[i]);
    VectorSetVal(b   , i, data->row.b	[i]);
  }

  mhat = MatrixVMlt(bhat, GAMMA1, mhat);
  m    = MatrixVMlt(b	, GAMMA1, m   );

  /*___________ Neue Gewichte eintragen _____________________________________*/

  for (i=1 ; i<=S ; i++)
  {
    data->row.mhat[i] = VectorGetVal(mhat, i);
    data->row.m   [i] = VectorGetVal(m	 , i);

    for (j=1 ; j<=S ; j++)
    {
      data->row.a[i][j] = MatrixGetVal(a, i, j);
      data->row.c[i][j] = MatrixGetVal(c, i, j);
    }
  }

  /*___________ Summen berechnen fuer Alpha[i] und Gamma[i] _________________*/

  for (i=1 ; i<=S ; i++)
  {
    data->row.Alpha[i] = 0.0;
    data->row.Gamma[i] = 0.0;

    for (j=1 ; j<=i ; j++)
    {
      data->row.Alpha[i] += data->row.alpha[i][j];
      data->row.Gamma[i] += data->row.gamma[i][j];
    }
  }

  /*___________ Numerische 0en loeschen _____________________________________*/

  for (i=1 ; i<=S ; i++)
  {
    if (FABS(data->row.Alpha[i]) < 1e-10)
      data->row.Alpha[i] = 0.0;

    if (FABS(data->row.Gamma[i]) < 1e-10)
      data->row.Gamma[i] = 0.0;

    if (FABS(data->row.mhat[i]) < 1e-10)
      data->row.mhat[i] = 0.0;

    if (FABS(data->row.m   [i]) < 1e-10)
      data->row.m   [i] = 0.0;

    for (j=1 ; j<=S ; j++)
    {
      if (FABS(data->row.a[i][j]) < 1e-10)
	data->row.a[i][j] = 0.0;
      if (FABS(data->row.c[i][j]) < 1e-10)
	data->row.c[i][j] = 0.0;
    }
  }

  /*___________ Matrizen und Vektoren freigeben _____________________________*/

  MatrixFree(GAMMA1);
  MatrixFree(GAMMA);
  MatrixFree(ALPHA);
  MatrixFree(a);
  MatrixFree(c);
  VectorFree(bhat);
  VectorFree(b);
  VectorFree(mhat);
  VectorFree(m);
  VectorFree(d.Sr);
  VectorFree(d.Sc);
  PermutFree(d.Pr);
  PermutFree(d.Pc);
}

/*---------------------------------------------------------------------------*\
 *		Setze ROW-Array f"ur Verfahren RODAS1                        *
\*---------------------------------------------------------------------------*/
static	void	MethInitRODAS1(
PDaeData	data)
{
  /*
   * Gewichte aus RODAS.F, Verfahren Nr. 1
   * rueckgerechnet auf nicht transformierte Darstellung
   * (siehe MAPLE-Script "rodas")
   */

  data->type = TM_ROW;

  /*___________ Gewichte fuer RODAS1-Verfahren ______________________________*/

  MemSet(data->row.alpha, 0, sizeof(data->row.alpha));
  MemSet(data->row.gamma, 0, sizeof(data->row.gamma));

  MemSet(data->row.bhat , 0, sizeof(data->row.bhat ));
  MemSet(data->row.b	, 0, sizeof(data->row.b    ));

  SHAT = 5; PHAT = 3;
  S    = 6; P	 = 4;

  STIFF = TRUE;
  ESTIF = TRUE;
  ESTIM = TRUE;
  CONTI = FALSE;

  data->row.bhat    [1] =  0.2428633765466988E1;
  data->row.bhat    [2] = -0.3827487337647846;
  data->row.bhat    [3] = -0.185572033092958E1;
  data->row.bhat    [4] =  0.5598352992273763;
  data->row.bhat    [5] =  0.25;
  data->row.bhat    [6] =  0.0;

  data->row.b	    [1] =  0.3484442712860515;
  data->row.b	    [2] =  0.2130136219118987;
  data->row.b	    [3] = -0.1541025326623185;
  data->row.b	    [4] =  0.4713207793914958;
  data->row.b	    [5] = -0.1286761399271284;
  data->row.b	    [6] =  0.25;

  data->row.alpha[1][1] =  0.0;
  data->row.alpha[1][2] =  0.0;
  data->row.alpha[1][3] =  0.0;
  data->row.alpha[1][4] =  0.0;
  data->row.alpha[1][5] =  0.0;
  data->row.alpha[1][6] =  0.0;
  data->row.alpha[2][1] =  0.386;
  data->row.alpha[2][2] =  0.0;
  data->row.alpha[2][3] =  0.0;
  data->row.alpha[2][4] =  0.0;
  data->row.alpha[2][5] =  0.0;
  data->row.alpha[2][6] =  0.0;
  data->row.alpha[3][1] =  0.146074707525418;
  data->row.alpha[3][2] =  0.639252924745821E-1;
  data->row.alpha[3][3] =  0.0;
  data->row.alpha[3][4] =  0.0;
  data->row.alpha[3][5] =  0.0;
  data->row.alpha[3][6] =  0.0;
  data->row.alpha[4][1] = -0.3308115036677302;
  data->row.alpha[4][2] =  0.7111510251682848;
  data->row.alpha[4][3] =  0.2496604784994454;
  data->row.alpha[4][4] =  0.0;
  data->row.alpha[4][5] =  0.0;
  data->row.alpha[4][6] =  0.0;
  data->row.alpha[5][1] = -0.455255718631803E1;
  data->row.alpha[5][2] =  0.1710181363241332E1;
  data->row.alpha[5][3] =  0.4014347332103173E1;
  data->row.alpha[5][4] = -0.1719715090264738;
  data->row.alpha[5][5] =  0.0;
  data->row.alpha[5][6] =  0.0;
  data->row.alpha[6][1] =  0.2428633765466989E1;
  data->row.alpha[6][2] = -0.382748733764784;
  data->row.alpha[6][3] = -0.185572033092958E1;
  data->row.alpha[6][4] =  0.5598352992273762;
  data->row.alpha[6][5] =  0.25;
  data->row.alpha[6][6] =  0.0;

  data->row.gamma[1][1] =  0.25;
  data->row.gamma[1][2] =  0.0;
  data->row.gamma[1][3] =  0.0;
  data->row.gamma[1][4] =  0.0;
  data->row.gamma[1][5] =  0.0;
  data->row.gamma[1][6] =  0.0;
  data->row.gamma[2][1] = -0.3543;
  data->row.gamma[2][2] =  0.25;
  data->row.gamma[2][3] =  0.0;
  data->row.gamma[2][4] =  0.0;
  data->row.gamma[2][5] =  0.0;
  data->row.gamma[2][6] =  0.0;
  data->row.gamma[3][1] = -0.1336025052681756;
  data->row.gamma[3][2] = -0.1289749473182447E-1;
  data->row.gamma[3][3] =  0.25;
  data->row.gamma[3][4] =  0.0;
  data->row.gamma[3][5] =  0.0;
  data->row.gamma[3][6] =  0.0;
  data->row.gamma[4][1] =  0.1526849173006467E1;
  data->row.gamma[4][2] = -0.5336562887504573;
  data->row.gamma[4][3] = -0.127939288425601E1;
  data->row.gamma[4][4] =  0.25;
  data->row.gamma[4][5] =  0.0;
  data->row.gamma[4][6] =  0.0;
  data->row.gamma[5][1] =  0.6981190951785019E1;
  data->row.gamma[5][2] = -0.2092930097006116E1;
  data->row.gamma[5][3] = -0.5870067663032753E1;
  data->row.gamma[5][4] =  0.73180680825385;
  data->row.gamma[5][5] =  0.25;
  data->row.gamma[5][6] =  0.0;
  data->row.gamma[6][1] = -0.2080189494180936E1;
  data->row.gamma[6][2] =  0.5957623556766829;
  data->row.gamma[6][3] =  0.1701617798267263E1;
  data->row.gamma[6][4] = -0.8851451983588063E-1;
  data->row.gamma[6][5] = -0.3786761399271284;
  data->row.gamma[6][6] =  0.25;

  /*___________ Gewichte fuer interne Implementierung berechnen _____________*/

  MethCalcROW(data);
}

/*---------------------------------------------------------------------------*\
 *		Setze ROW-Array f"ur Verfahren RODAS2                        *
\*---------------------------------------------------------------------------*/
static	void	MethInitRODAS2(
PDaeData	data)
{
  /*
   * Gewichte aus RODAS.F, Verfahren Nr. 2 (default)
   * rueckgerechnet auf nicht transformierte Darstellung
   * (siehe MAPLE-Script "rodas")
   */

  data->type = TM_ROW;

  /*___________ Gewichte fuer RODAS2-Verfahren ______________________________*/

  MemSet(data->row.alpha, 0, sizeof(data->row.alpha));
  MemSet(data->row.gamma, 0, sizeof(data->row.gamma));

  MemSet(data->row.bhat , 0, sizeof(data->row.bhat ));
  MemSet(data->row.b	, 0, sizeof(data->row.b    ));

  SHAT = 5; PHAT = 3;
  S    = 6; P	 = 4;

  STIFF = TRUE;
  ESTIF = TRUE;
  ESTIM = TRUE;
  CONTI = FALSE;

  data->row.bhat    [1] = -0.3447265779602579E1;
  data->row.bhat    [2] = -0.9332423229381398E1;
  data->row.bhat    [3] =  0.1266185929674241E2;
  data->row.bhat    [4] =  0.8678297122415691;
  data->row.bhat    [5] =  0.25;
  data->row.bhat    [6] =  0.0;

  data->row.b	    [1] = -0.1707302081078782E1;
  data->row.b	    [2] = -0.4807930119881654E1;
  data->row.b	    [3] =  0.6459374300415734E1;
  data->row.b	    [4] =  0.1034169007217911E1;
  data->row.b	    [5] = -0.2283111066732114;
  data->row.b	    [6] =  0.25;

  data->row.alpha[1][1] =  0.0;
  data->row.alpha[1][2] =  0.0;
  data->row.alpha[1][3] =  0.0;
  data->row.alpha[1][4] =  0.0;
  data->row.alpha[1][5] =  0.0;
  data->row.alpha[1][6] =  0.0;
  data->row.alpha[2][1] =  0.3507221;
  data->row.alpha[2][2] =  0.0;
  data->row.alpha[2][3] =  0.0;
  data->row.alpha[2][4] =  0.0;
  data->row.alpha[2][5] =  0.0;
  data->row.alpha[2][6] =  0.0;
  data->row.alpha[3][1] =  0.5859381220960753;
  data->row.alpha[3][2] = -0.3302340220960753;
  data->row.alpha[3][3] =  0.0;
  data->row.alpha[3][4] =  0.0;
  data->row.alpha[3][5] =  0.0;
  data->row.alpha[3][6] =  0.0;
  data->row.alpha[4][1] = -0.530802336516998;
  data->row.alpha[4][2] =  0.2602974474144441E1;
  data->row.alpha[4][3] = -0.1390393137627442E1;
  data->row.alpha[4][4] =  0.0;
  data->row.alpha[4][5] =  0.0;
  data->row.alpha[4][6] =  0.0;
  data->row.alpha[5][1] = -0.390940607525601;
  data->row.alpha[5][2] =  0.6737131331331253E1;
  data->row.alpha[5][3] = -0.5528331769635762E1;
  data->row.alpha[5][4] =  0.1821410458300954;
  data->row.alpha[5][5] =  0.0;
  data->row.alpha[5][6] =  0.0;
  data->row.alpha[6][1] = -0.3447265779602588E1;
  data->row.alpha[6][2] = -0.9332423229381407E1;
  data->row.alpha[6][3] =  0.1266185929674241E2;
  data->row.alpha[6][4] =  0.8678297122415692;
  data->row.alpha[6][5] =  0.25;
  data->row.alpha[6][6] =  0.0;

  data->row.gamma[1][1] =  0.25;
  data->row.gamma[1][2] =  0.0;
  data->row.gamma[1][3] =  0.0;
  data->row.gamma[1][4] =  0.0;
  data->row.gamma[1][5] =  0.0;
  data->row.gamma[1][6] =  0.0;
  data->row.gamma[2][1] = -0.3190221;
  data->row.gamma[2][2] =  0.25;
  data->row.gamma[2][3] =  0.0;
  data->row.gamma[2][4] =  0.0;
  data->row.gamma[2][5] =  0.0;
  data->row.gamma[2][6] =  0.0;
  data->row.gamma[3][1] = -0.5034921599813902;
  data->row.gamma[3][2] =  0.2525249599813903;
  data->row.gamma[3][3] =  0.25;
  data->row.gamma[3][4] =  0.0;
  data->row.gamma[3][5] =  0.0;
  data->row.gamma[3][6] =  0.0;
  data->row.gamma[4][1] = -0.4088649618681213;
  data->row.gamma[4][2] = -0.3053563489635621E1;
  data->row.gamma[4][3] =  0.3124449451503743E1;
  data->row.gamma[4][4] =  0.25;
  data->row.gamma[4][5] =  0.0;
  data->row.gamma[4][6] =  0.0;
  data->row.gamma[5][1] = -0.3056325172076987E1;
  data->row.gamma[5][2] = -0.1606955456071266E2;
  data->row.gamma[5][3] =  0.1819019106637817E2;
  data->row.gamma[5][4] =  0.6856886664114738;
  data->row.gamma[5][5] =  0.25;
  data->row.gamma[5][6] =  0.0;
  data->row.gamma[6][1] =  0.1739963698523811E1;
  data->row.gamma[6][2] =  0.4524493109499725E1;
  data->row.gamma[6][3] = -0.6202484996326669E1;
  data->row.gamma[6][4] =  0.1663392949763419;
  data->row.gamma[6][5] = -0.4783111066732114;
  data->row.gamma[6][6] =  0.25;

  /*___________ Gewichte fuer interne Implementierung berechnen _____________*/

  MethCalcROW(data);
}

/*---------------------------------------------------------------------------*\
 *		Setze ROW-Array f"ur Verfahren RODAS3                        *
\*---------------------------------------------------------------------------*/
static	void	MethInitRODAS3(
PDaeData	data)
{
  /*
   * Gewichte aus RODAS.F, Verfahren Nr. 3 (Steinebach)
   * rueckgerechnet auf nicht transformierte Darstellung
   * (siehe MAPLE-Script "rodas")
   */

  data->type = TM_ROW;

  /*___________ Gewichte fuer RODAS3-Verfahren ______________________________*/

  MemSet(data->row.alpha, 0, sizeof(data->row.alpha));
  MemSet(data->row.gamma, 0, sizeof(data->row.gamma));

  MemSet(data->row.bhat , 0, sizeof(data->row.bhat ));
  MemSet(data->row.b	, 0, sizeof(data->row.b    ));

  SHAT = 5; PHAT = 3;
  S    = 6; P	 = 4;

  STIFF = TRUE;
  ESTIF = TRUE;
  ESTIM = TRUE;
  CONTI = FALSE;

  data->row.bhat    [1] = -0.1764437648774487E1;
  data->row.bhat    [2] = -0.4747565572063035;
  data->row.bhat    [3] =  0.2369691846915806E1;
  data->row.bhat    [4] =  0.6195023590649835;
  data->row.bhat    [5] =  0.25;
  data->row.bhat    [6] =  0.0;

  data->row.b	    [1] = -0.8036837078911261E-1;
  data->row.b	    [2] = -0.5649061359244648E-1;
  data->row.b	    [3] =  0.488285630042795;
  data->row.b	    [4] =  0.5057162114816191;
  data->row.b	    [5] = -0.1071428571428573;
  data->row.b	    [6] =  0.25;

  data->row.alpha[1][1] =  0.0;
  data->row.alpha[1][2] =  0.0;
  data->row.alpha[1][3] =  0.0;
  data->row.alpha[1][4] =  0.0;
  data->row.alpha[1][5] =  0.0;
  data->row.alpha[1][6] =  0.0;
  data->row.alpha[2][1] =  0.75;
  data->row.alpha[2][2] =  0.0;
  data->row.alpha[2][3] =  0.0;
  data->row.alpha[2][4] =  0.0;
  data->row.alpha[2][5] =  0.0;
  data->row.alpha[2][6] =  0.0;
  data->row.alpha[3][1] =  0.861204008141552E-1;
  data->row.alpha[3][2] =  0.1238795991858449;
  data->row.alpha[3][3] =  0.0;
  data->row.alpha[3][4] =  0.0;
  data->row.alpha[3][5] =  0.0;
  data->row.alpha[3][6] =  0.0;
  data->row.alpha[4][1] =  0.7749345355073252;
  data->row.alpha[4][2] =  0.1492651549508703;
  data->row.alpha[4][3] = -0.2941996904581955;
  data->row.alpha[4][4] =  0.0;
  data->row.alpha[4][5] =  0.0;
  data->row.alpha[4][6] =  0.0;
  data->row.alpha[5][1] =  0.5308746682646146E1;
  data->row.alpha[5][2] =  0.1330892140037271E1;
  data->row.alpha[5][3] = -0.5374137811655565E1;
  data->row.alpha[5][4] = -0.2655010110278503;
  data->row.alpha[5][5] =  0.0;
  data->row.alpha[5][6] =  0.0;
  data->row.alpha[6][1] = -0.1764437648774492E1;
  data->row.alpha[6][2] = -0.474756557206303;
  data->row.alpha[6][3] =  0.2369691846915804E1;
  data->row.alpha[6][4] =  0.6195023590649835;
  data->row.alpha[6][5] =  0.25;
  data->row.alpha[6][6] =  0.0;

  data->row.gamma[1][1] =  0.25;
  data->row.gamma[1][2] =  0.0;
  data->row.gamma[1][3] =  0.0;
  data->row.gamma[1][4] =  0.0;
  data->row.gamma[1][5] =  0.0;
  data->row.gamma[1][6] =  0.0;
  data->row.gamma[2][1] = -0.75;
  data->row.gamma[2][2] =  0.25;
  data->row.gamma[2][3] =  0.0;
  data->row.gamma[2][4] =  0.0;
  data->row.gamma[2][5] =  0.0;
  data->row.gamma[2][6] =  0.0;
  data->row.gamma[3][1] = -0.135512400814155;
  data->row.gamma[3][2] = -0.1379915991858449;
  data->row.gamma[3][3] =  0.25;
  data->row.gamma[3][4] =  0.0;
  data->row.gamma[3][5] =  0.0;
  data->row.gamma[3][6] =  0.0;
  data->row.gamma[4][1] = -0.1256984004895081E1;
  data->row.gamma[4][2] = -0.2501447105064259;
  data->row.gamma[4][3] =  0.1220928715401506E1;
  data->row.gamma[4][4] =  0.25;
  data->row.gamma[4][5] =  0.0;
  data->row.gamma[4][6] =  0.0;
  data->row.gamma[5][1] = -0.7073184331420638E1;
  data->row.gamma[5][2] = -0.1805648697243574E1;
  data->row.gamma[5][3] =  0.7743829658571369E1;
  data->row.gamma[5][4] =  0.8850033700928338;
  data->row.gamma[5][5] =  0.25;
  data->row.gamma[5][6] =  0.0;
  data->row.gamma[6][1] =  0.1684069277985356E1;
  data->row.gamma[6][2] =  0.4182659436138575;
  data->row.gamma[6][3] = -0.1881406216873009E1;
  data->row.gamma[6][4] = -0.1137861475833644;
  data->row.gamma[6][5] = -0.3571428571428573;
  data->row.gamma[6][6] =  0.25;

  /*___________ Gewichte fuer interne Implementierung berechnen _____________*/

  MethCalcROW(data);
}

/*---------------------------------------------------------------------------*\
 *		Setze ROW-Array f"ur Verfahren DAE34                         *
\*---------------------------------------------------------------------------*/
static	void	MethInitDAE34(
PDaeData	data)
{
  /*
   * Gewichte aus dem Artikel
   * Rentrop/Roche/Steinebach: Numer. Math. 55, 545-563 (1989)
   * Verfahren DAE34
   */

  data->type = TM_ROW;

  /*___________ Gewichte fuer DAE34-Verfahren _______________________________*/

  MemSet(data->row.alpha, 0, sizeof(data->row.alpha));
  MemSet(data->row.gamma, 0, sizeof(data->row.gamma));

  MemSet(data->row.bhat , 0, sizeof(data->row.bhat ));
  MemSet(data->row.b	, 0, sizeof(data->row.b    ));

  SHAT = 4; PHAT = 3;
  S    = 5; P	 = 4;

  STIFF = FALSE;
  ESTIF = FALSE;
  ESTIM = TRUE;
  CONTI = FALSE;

  data->row.bhat    [1] =  0.452314815;
  data->row.bhat    [2] = -0.1560185185;
  data->row.bhat    [3] =  0.0;
  data->row.bhat    [4] =  0.503703704;
  data->row.bhat    [5] =  0.2;

  data->row.b	    [1] =  0.538888889;
  data->row.b	    [2] = -0.1314814815;
  data->row.b	    [3] = -0.2;
  data->row.b	    [4] =  0.592592593;
  data->row.b	    [5] =  0.2;

  data->row.alpha[1][1] =  0.0;
  data->row.alpha[1][2] =  0.0;
  data->row.alpha[1][3] =  0.0;
  data->row.alpha[1][4] =  0.0;
  data->row.alpha[1][5] =  0.0;
  data->row.alpha[2][1] =  0.0;
  data->row.alpha[2][2] =  0.0;
  data->row.alpha[2][3] =  0.0;
  data->row.alpha[2][4] =  0.0;
  data->row.alpha[2][5] =  0.0;
  data->row.alpha[3][1] =  0.25;
  data->row.alpha[3][2] =  0.25;
  data->row.alpha[3][3] =  0.0;
  data->row.alpha[3][4] =  0.0;
  data->row.alpha[3][5] =  0.0;
  data->row.alpha[4][1] =  0.0625;
  data->row.alpha[4][2] =  0.125;
  data->row.alpha[4][3] =  0.5625;
  data->row.alpha[4][4] =  0.0;
  data->row.alpha[4][5] =  0.0;
  data->row.alpha[5][1] =  1.2008101852;
  data->row.alpha[5][2] = -1.9508101852;
  data->row.alpha[5][3] =  0.25;
  data->row.alpha[5][4] =  1.0;
  data->row.alpha[5][5] =  0.0;

  data->row.gamma[1][1] =  0.5;
  data->row.gamma[1][2] =  0.0;
  data->row.gamma[1][3] =  0.0;
  data->row.gamma[1][4] =  0.0;
  data->row.gamma[1][5] =  0.0;
  data->row.gamma[2][1] =  2.0 * 0.5;
  data->row.gamma[2][2] =  0.5;
  data->row.gamma[2][3] =  0.0;
  data->row.gamma[2][4] =  0.0;
  data->row.gamma[2][5] =  0.0;
  data->row.gamma[3][1] =  0.231481481 * 0.5;
  data->row.gamma[3][2] = -0.75 * 0.5;
  data->row.gamma[3][3] =  0.5;
  data->row.gamma[3][4] =  0.0;
  data->row.gamma[3][5] =  0.0;
  data->row.gamma[4][1] =  0.96875 * 0.5;
  data->row.gamma[4][2] = -0.8125 * 0.5;
  data->row.gamma[4][3] = -1.125 * 0.5;
  data->row.gamma[4][4] =  0.5;
  data->row.gamma[4][5] =  0.0;
  data->row.gamma[5][1] = -6.003472222 * 0.5;
  data->row.gamma[5][2] =  3.6516203703 * 0.5;
  data->row.gamma[5][3] =  9.5 * 0.5;
  data->row.gamma[5][4] = -7.925925926 * 0.5;
  data->row.gamma[5][5] =  0.5;

  /*___________ Gewichte fuer interne Implementierung berechnen _____________*/

  MethCalcROW(data);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeInit		- Initialisierung der Parameter		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		DaeInit(
PDaeData	data)
{
  TIndex	i;

  MemENTER(MEM_Daesolve);

  /*___ Alles loeschen (Zahlen=0.0, Zeiger=NULL) ____________________________*/

  MemSet(data, 0, sizeof(TDaeData));

  /*___ Newton-Einstellungen initialisieren _________________________________*/

  NewtonInit(&data->newton);

  /*___ DAE-Einstellungen initialisieren ____________________________________*/

  data->sca.method	 = DM_Euler;
  data->sca.t0		 = 0.0;
  data->sca.tend	 = 1.0;
  data->sca.hout	 = 0.0;

  data->sca.reltol	 = 1E-4;
  data->sca.abstol	 = 1E-4;
  data->sca.small	 = 0.0;

  data->sca.richardson	 = FALSE;
  data->sca.gustafsson	 = FALSE;
  data->sca.control	 = FALSE;
  data->sca.use_yhat	 = FALSE;
  data->sca.accept_hmin  = FALSE;

  data->sca.h0		 = 1E-4;
  data->sca.hmin	 = 1E-6;
  data->sca.hmax	 = 1.0;
  data->sca.hthresh	 = 1.0;
  data->sca.hgrowth	 = 5.0;
  data->sca.hshrink	 = 0.2;
  data->sca.hsafety	 = 0.85;
  data->sca.hkeep	 = 1;

  data->sca.ncontrol	 = FALSE;
  data->sca.nstepmin	 = 5;
  data->sca.nstepmax	 = 10;

  /*___ Funktionen initialisieren ___________________________________________*/

  data->newton.fcn	 = NewtonResidual;
  data->newton.jac	 = NewtonJacobian;

  data->fcn.init	 = NULL;
  data->fcn.fcn		 = NULL;
  data->fcn.jac		 = NULL;
  data->fcn.idx		 = NULL;
  data->fcn.abstol	 = NULL;
  data->fcn.update	 = NULL;
  data->fcn.output	 = NULL;

  data->fcn.before	 = NULL;
  data->fcn.accept	 = NULL;

  data->fcn.rhs		 = NULL;
  data->fcn.dft		 = NULL;

  /*___ Zwischenstufen-Konvergenzmasse initialisieren _______________________*/

  for (i=0 ; i<MAX_STAGES ; i++)
    data->sca.eta[i] = 1.0;

  /*___ Zusatz-Info initialisieren __________________________________________*/

  data->info.data = data;

  /*___ Runge-Kutta-Verfahren (Butcher-Array) initialisieren ________________*/

  DaeMethod(data);

  MemLEAVE();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeDone		- Freigeben der dynamischen Daten	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		DaeDone(
PDaeData	data)
{
  TIndex	i;

  VectorFree(Ys);
  YPs[0] = NULL;
  for (i=1 ; i<MAX_STAGES ; i++)
    VectorFree(YPs[i]);

  VectorFree(Z);
  VectorFree(G);

  MatrixFree(JAC);

  VectorFree(DFT);

  VectorFree(YOLD);
  VectorFree(YABSTOL);
  VectorFree(YIDX);
  VectorFree(YTOL);
  VectorFree(YHAT);
  VectorFree(YDIFF);

  VectorFree(QOLD);
  VectorFree(QABSTOL);
  VectorFree(QIDX);
  VectorFree(QTOL);
  VectorFree(QHAT);
  VectorFree(QDIFF);
  
#ifdef IMPLICITBC
 VectorFree(QOLDEdge);
 VectorFree(QOLDSurf);
/*   VectorFree(QABSTOLEdge);
  VectorFree(QIDXEdge);
  VectorFree(QTOLEdge);
  VectorFree(QHATEdge);
  VectorFree(QDIFFEdge);*/
#endif

  NewtonDone(&data->newton);

  JACOK = FALSE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeDisplay	- Anzeigen der Parameter auf dem Bildschirm  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten des Solvers			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		DaeDisplay(
PDaeData	data)
{
  OutputNoXY(X_COUNTS, Y_METHOD, ("%11s", methodName_[(int)data->sca.method]));
  OutputNoXY(X_COUNTS, Y_STEPS , ("%11d", STEPS_OK));
  OutputNoXY(X_COUNTS, Y_STAGE , ("%11d", STAGE));

  OutputNoXY(X_VALUES, Y_TIME  , ("%15.8G", T	));
  OutputNoXY(X_VALUES, Y_TEND  , ("%15.8G", TEND	));
  OutputNoXY(X_VALUES, Y_HMIN  , ("%15.8G", HMIN	));
  OutputNoXY(X_VALUES, Y_H     , ("%15.8G", H	));
  OutputNoXY(X_VALUES, Y_HMAX  , ("%15.8G", HMAX	));
  OutputNoXY(X_VALUES, Y_ERROR , ("%15.8E", ERRTOL));

#ifdef	EBUG_MEM
  MemReport();
#endif

  ErrorFlush();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeSave		- System-Zustand in Datei sichern	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		data	  (i  ) - Daten des Solvers			     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		DaeSave(
FILE	       *f,
PDaeData	data,
TBool		binary)
{
  TBool		ok;
  TIndex	type;

  type = (TIndex)data->type;
  
  ok = NewtonSave   (f, &data->newton  ,		      binary)
    && FileSaveIndex(f, &type          , 1,		      binary)
    && FileSaveBytes(f, &data->sca     , sizeof(TDaeScaData), binary)
    && FileSaveBytes(f, &data->rkm     , sizeof(TDaeRkmData), binary)
    && FileSaveBytes(f, &data->row     , sizeof(TDaeRowData), binary)
    && VectorSave   (f,  data->vec.yold, "YOLD"		    , binary)
    && VectorSave   (f,  data->vec.qold, "QOLD"		    , binary)
    && LocDaeSave   (f,					      binary);

  /*
   * Zwischenstufen und andere temporaere Daten werden NICHT gespeichert!
   */

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeLoad		- System-Zustand aus Datei laden	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *		data	  (  o) - Daten des Solvers			     *
 *		binary	  (i  ) - Eingabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		DaeLoad(
FILE	       *f,
PDaeData	data,
TBool		binary)
{
  TBool		ok;
  TIndex	type;

  MemENTER(MEM_Daesolve);

  ok = NewtonLoad   (f, &data->newton  ,		      binary)
    && FileLoadIndex(f, &type          , 1,		      binary)
    && FileLoadBytes(f, &data->sca     , sizeof(TDaeScaData), binary)
    && FileLoadBytes(f, &data->rkm     , sizeof(TDaeRkmData), binary)
    && FileLoadBytes(f, &data->row     , sizeof(TDaeRowData), binary)
    && VectorLoad   (f, &data->vec.yold,		      binary)
    && VectorLoad   (f, &data->vec.qold,		      binary)
    && LocDaeLoad   (f,					      binary);

  if (ok)
    data->type = (TDaeMethType)type;

  /*___ Auf jeden Fall neue Jacobi-Matrix! __________________________________*/

  data->sca.jacok	 = FALSE;

  MemLEAVE();

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeConti	- Stetige Erweiterung der RK-Loesung	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten des Solvers			     *
 *		t	  (i  ) - Zeitpunkt (innerhalb [TOLD,TOLD+HOLD])     *
 *		y	  (  o) - Vektor der Unbekannten (interpoliert!)     *
 *		yp	  (  o) - Vektor der Ableitungen (interpoliert!)     *
 *		q	  (  o) - Vektor der Unbekannten (interpoliert!)     *
 *		qp	  (  o) - Vektor der Ableitungen (interpoliert!)     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		DaeConti(
PDaeData	data,
TValue		t,			/* Punkt im Interv. [TOLD,TOLD+HOLD] */
PVector        *y,			/* y (TOLD + theta * HOLD)	     */
PVector        *yp,			/* yp(TOLD + theta * HOLD)	     */
PVector        *q,			/* q (TOLD + theta * HOLD)	     */
PVector        *qp)			/* qp(TOLD + theta * HOLD)	     */
{
  TValue	theta;			/* Interpolationswert theta	     */
  TValue	pthet[MAX_STAGES];	/* Potenzen von theta		     */
  TValue	b    [MAX_STAGES];	/* Stetige Gewichte    b_j (theta)   */
  TValue	bp   [MAX_STAGES];	/* Stetige Ableitungen b_j'(theta)   */
  TIndex	i, j, i0;

  if (!CONTI)	    return FALSE;	/* Stetige Erweiterung vorhanden?    */
  if (HOLD == ZERO) return FALSE;	/* Schon ein Schritt gerechnet?      */

  Assert((*y  != NULL), ("y  muss gegeben sein"));
  Assert((*yp != NULL), ("yp muss gegeben sein"));
  Assert((*q  != NULL), ("q  muss gegeben sein"));
  Assert((*qp != NULL), ("qp muss gegeben sein"));

  MemENTER(MEM_Daesolve);

  theta = (t - TOLD) / HOLD;		/* Interpolationswert theta	     */

  for (i=0 ; i<=S-1 ; i++)		/* Potenzen von theta		     */
    pthet[i] = POW(theta, i);

  i0 = STAG0 ? 0 : 1;			/* Index der ersten Stufe	     */

  if (STAG0)				/* Stufe 0 ber"ucksichtigen          */
  {
    b [0] = BCON[1][0] * theta;
    bp[0] = BCON[1][0];
  }

  for (j=1 ; j<=S ; j++)		/* b_j	= SUM_i   b_ij theta^i	     */
  {					/* b_j' = SUM_i i b_ij theta^i-1     */
    b [j] = ZERO;
    bp[j] = ZERO;
    for (i=1 ; i<=S-1 ; i++)
    {
      b [j] +=		   BCON[i][j] * pthet[i  ];
      bp[j] += (TValue)i * BCON[i][j] * pthet[i-1];
    }
  }

  *y  = VectorCopy(YOLD, *y);		/* y  = y_old + h*SUM_j b_j  k_j     */
  *yp = VectorResize(*yp, Y->n);	/* y' =		h*SUM_j b_j' k_j     */
  VectorZero(*yp);
  for (j=i0 ; j<=S ; j++)
  {
    *y	= VectorAddS(*y , HOLD * b [j], YPs[j], *y );
    *yp = VectorAddS(*yp, HOLD * bp[j], YPs[j], *yp);
  }

  if (Q)				/* interne Variablen vorhanden?      */
  {
    *q	= VectorCopy(QOLD, *q);		/* q  = q_old + h*SUM_j b_j  k_j     */
    *qp = VectorResize(*qp, Q->n);	/* q' =		h*SUM_j b_j' k_j     */
    VectorZero(*qp);
    for (j=i0 ; j<=S ; j++)
    {
      *q  = VectorAddS(*q , HOLD * b [j], QPs[j], *q );
      *qp = VectorAddS(*qp, HOLD * bp[j], QPs[j], *qp);
    }
  }
  else
  {
    *q	= NULL;
    *qp = NULL;
  }

  MemLEAVE();

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeMethod	- Runge-Kutta-Verfahren initialisieren	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 13-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		DaeMethod(
PDaeData	data)
{
  /*___ Initialisiere Butcher-Array fuer RKV (Teil "rkm" in "data") _________*/

  data->type = TM_DIRK;			/* Normalerweise Runge-Kutta	     */

  switch (data->sca.method)
  {
    case DM_Euler	 : MethInitE1	 (data);	break;
    case DM_Trapez	 : MethInitT2	 (data);	break;
    case DM_Midpoint	 : MethInitM2	 (data);	break;
    case DM_Alexander2	 : MethInitA2	 (data);	break;
    case DM_TrapezEuler  : MethInitT21	 (data);	break;
    case DM_MidpointEuler: MethInitM21	 (data);	break;
    case DM_Alex21	 : MethInitA21	 (data);	break;
    case DM_Alex21Stiff  : MethInitA21S  (data);	break;
    case DM_Cash32	 : MethInitC32	 (data);	break;
    case DM_Cash32Stiff  : MethInitC32S  (data);	break;
    case DM_Cash43	 : MethInitC43	 (data);	break;
    case DM_HW1		 : MethInitHW1	 (data);	break;
    case DM_HW2		 : MethInitHW2	 (data);	break;
    case DM_RODAS1	 : MethInitRODAS1(data);	break;
    case DM_RODAS2	 : MethInitRODAS2(data);	break;
    case DM_RODAS3	 : MethInitRODAS3(data);	break;
    case DM_DAE34	 : MethInitDAE34 (data);	break;
    case DM_TRBDF2	 : MethInitTRBDF2 (data);	break;
    case DM_HHT	     : MethInitHHT (data);	break;

    default:
      Error((TXT("Unknown method: %d"), data->sca.method));
    break;
  }

  /*___ Neues Verfahren? Dann Gustafsson-Controller initialisieren __________*/

  HACC   = 0.0;
  ERRACC = 0.0;

#ifdef	EBUG
  DaeMethodCoeff(data);
#endif

#ifdef	EBUG_DAE
  if (data->type == TM_DIRK)
    DaeMethodCheck(data);
#endif
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeMethodCoeff	- Runge-Kutta-Koeffizienten anzeigen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 25-01-99	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		DaeMethodCoeff(
PDaeData	data)
{
  TIndex	width, i, j;
  char		format[20];
  ErrorOutput("\n time-integration scheme (Butcher tableau):\n\n");

  if (data->type == TM_DIRK)
  {
    width = 80 / (S + (STAG0 ? 2 : 1)) - 1;
    width = MIN(16, width);
    sprintf(format, "%%%d.%dE", width, width-7);
    for (i=STAG0 ? 0 : 1 ; i<=S ; i++)
    {
      ErrorOutput(format, C[i]);
      ErrorOutput("|");
      for (j=STAG0 ? 0 : 1 ; j<=i ; j++)
      {
	ErrorOutput(format, A[i][j]);
	ErrorOutput(" ");
      }
      ErrorOutput("\n");
    }
    for (i=1 ; i<=width ; i++)
      ErrorOutput("-");
    ErrorOutput("+");
    for (i=width+2 ; i<=(width+1)*(S+(STAG0 ? 2 : 1)) ; i++)
      ErrorOutput("-");
    ErrorOutput("\n");
    for (i=1 ; i<=width ; i++)
      ErrorOutput(" ");
    ErrorOutput("|");
    for (j=STAG0 ? 0 : 1 ; j<=S ; j++)
    {
      ErrorOutput(format, B[j]);
      ErrorOutput(" ");
    }
    ErrorOutput("\n");
    if (ESTIM)
    {
      for (i=1 ; i<=width ; i++)
	ErrorOutput(" ");
      ErrorOutput("|");
      for (j=STAG0 ? 0 : 1 ; j<=SHAT ; j++)
      {
	ErrorOutput(format, BHAT[j]);
	ErrorOutput(" ");
      }
      ErrorOutput("\n");
    }
    ErrorOutput("\n");
  }
  else if (data->type == TM_ROW)
  {
    width = 80 / (S + 1) - 1;
    width = MIN(16, width);
    sprintf(format, "%%%d.%dE", width, width-7);
    sprintf(format, "%%%dg", width);

    ErrorOutput("%*s| alpha_ij\n", width, "Alpha_i ");
    ErrorOutput("%*s+---------\n", width, "");
    ErrorOutput("%*s| b_j     \n", width, "");
    ErrorOutput("%*s| bhat_j\n\n", width, "");
    for (i=1 ; i<=S ; i++)
    {
      ErrorOutput(format, data->row.Alpha[i]);
      ErrorOutput("|");
      for (j=1 ; j<=i ; j++)
      {
	ErrorOutput(format, data->row.alpha[i][j]);
	ErrorOutput(" ");
      }
      ErrorOutput("\n");
    }
    for (i=1 ; i<=width ; i++)
      ErrorOutput("-");
    ErrorOutput("+");
    for (i=width+2 ; i<=(width+1)*(S+1) ; i++)
      ErrorOutput("-");
    ErrorOutput("\n");
    for (i=1 ; i<=width ; i++)
      ErrorOutput(" ");
    ErrorOutput("|");
    for (j=1 ; j<=S ; j++)
    {
      ErrorOutput(format, data->row.b[j]);
      ErrorOutput(" ");
    }
    ErrorOutput("\n");
    if (ESTIM)
    {
      for (i=1 ; i<=width ; i++)
	ErrorOutput(" ");
      ErrorOutput("|");
      for (j=1 ; j<=SHAT ; j++)
      {
	ErrorOutput(format, data->row.bhat[j]);
	ErrorOutput(" ");
      }
      ErrorOutput("\n");
    }
    ErrorOutput("\n%*s| gamma_ij\n\n", width, "Gamma_i ");
    for (i=1 ; i<=S ; i++)
    {
      ErrorOutput(format, data->row.Gamma[i]);
      ErrorOutput("|");
      for (j=1 ; j<=i ; j++)
      {
	ErrorOutput(format, data->row.gamma[i][j]);
	ErrorOutput(" ");
      }
      ErrorOutput("\n");
    }
    ErrorOutput("\n");

    ErrorOutput("%*s| a_ij    \n", width, "Alpha_i ");
    ErrorOutput("%*s+---------\n", width, "");
    ErrorOutput("%*s| m_j     \n", width, "");
    ErrorOutput("%*s| mhat_j  \n\n", width, "");
    for (i=1 ; i<=S ; i++)
    {
      ErrorOutput(format, data->row.Alpha[i]);
      ErrorOutput("|");
      for (j=1 ; j<=i ; j++)
      {
	ErrorOutput(format, data->row.a[i][j]);
	ErrorOutput(" ");
      }
      ErrorOutput("\n");
    }
    for (i=1 ; i<=width ; i++)
      ErrorOutput("-");
    ErrorOutput("+");
    for (i=width+2 ; i<=(width+1)*(S+1) ; i++)
      ErrorOutput("-");
    ErrorOutput("\n");
    for (i=1 ; i<=width ; i++)
      ErrorOutput(" ");
    ErrorOutput("|");
    for (j=1 ; j<=S ; j++)
    {
      ErrorOutput(format, data->row.m[j]);
      ErrorOutput(" ");
    }
    ErrorOutput("\n");
    if (ESTIM)
    {
      for (i=1 ; i<=width ; i++)
	ErrorOutput(" ");
      ErrorOutput("|");
      for (j=1 ; j<=SHAT ; j++)
      {
	ErrorOutput(format, data->row.mhat[j]);
	ErrorOutput(" ");
      }
      ErrorOutput("\n");
    }
    ErrorOutput("\n%*s| c_ij\n\n", width, "Gamma_i ");
    for (i=1 ; i<=S ; i++)
    {
      ErrorOutput(format, data->row.Gamma[i]);
      ErrorOutput("|");
      for (j=1 ; j<=i ; j++)
      {
	ErrorOutput(format, data->row.c[i][j]);
	ErrorOutput(" ");
      }
      ErrorOutput("\n");
    }
    ErrorOutput("\n");
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeMethodCheck	- Pruefen der "order conditions"	     *
 *				  (siehe Alexander 1977, S.1009)	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 25-01-99	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		DaeMethodCheck(
PDaeData	data)
{
  TValue	result;
  TValue	expect;
  TValue	eps;
  TIndex	i, j, k, i0;
  TValue	be, bT[6], Ae[6], A2e[6], A3e[6], bA[6], Te[6], T2e[6], T3e[6];

  if (data->type != TM_DIRK)
  {
    Error(("Ueberpruefung der \"order conditions\" nur fuer DIRK"));
    return;
  }

  Message(("Ueberpruefung der \"order conditions\" nach Alexander:"));

  eps = SQRT(MACHEPS);
  i0  = STAG0 ? 0 : 1;

  /*___ Berechne haeufig vorkommende Produkte _______________________________*/

  be = ZERO;
  for (i=i0 ; i<=S ; i++)
  {
    be	  += B[i];				/* b^* e		     */
    bT [i] = B[i] * C[i];			/* b^* T		     */
    Te [i] = C[i];				/* T e			     */
    T2e[i] = C[i] * C[i];			/* T^2 e		     */
    T3e[i] = C[i] * C[i] * C[i];		/* T^3 e		     */

    Ae [i] = ZERO;
    for (j=i0 ; j<=S ; j++)
      Ae [i] += A[i][j];			/* A e			     */

    bA [i] = ZERO;
    for (j=i0 ; j<=S ; j++)
      bA [i] +=  B[j] * A[j][i];		/* b A			     */
  }

  for (i=i0 ; i<=S ; i++)
  {
    A2e[i] = ZERO;
    for (j=i0 ; j<=S ; j++)
      A2e[i] += A[i][j] * Ae[j];		/* A^2 e		     */
  }

  for (i=i0 ; i<=S ; i++)
  {
    A3e[i] = ZERO;
    for (j=i0 ; j<=S ; j++)
      A3e[i] += A[i][j] * A2e[j];		/* A^3 e		     */
  }

  /*___ Pruefe Bedingung (2.4.1): b^* e = 1 _________________________________*/

  if (P >= 1)
  {
    expect = 1.0;
    result = be;

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.1 ): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.1 ): ok"));
  }

  /*___ Pruefe Bedingung (2.4.2a): b^* T e = 1/2 ____________________________*/

  if (P >= 2)
  {
    expect = 0.5;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bT[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.2a): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.2a): ok"));
  }

  /*___ Pruefe Bedingung (2.4.2b): b^* A e = 1/2 ____________________________*/

  if (P >= 2)
  {
    expect = 0.5;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += B[i] * Ae[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.2b): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.2b): ok"));
  }

  /*___ Pruefe Bedingung (2.4.3a): b^* T^2 e = 1/3 __________________________*/

  if (P >= 3)
  {
    expect = 1.0 / 3.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += B[i] * T2e[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.3a): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.3a): ok"));
  }

  /*___ Pruefe Bedingung (2.4.3b): b^* T A e = 1/3 __________________________*/

  if (P >= 3)
  {
    expect = 1.0 / 3.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bT[i] * Ae[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.3b): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.3b): ok"));
  }

  /*___ Pruefe Bedingung (2.4.3c): b^* A T e = 1/6 __________________________*/

  if (P >= 3)
  {
    expect = 1.0 / 6.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bA[i] * Te[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.3c): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.3c): ok"));
  }

  /*___ Pruefe Bedingung (2.4.3d): b^* A^2 e = 1/6 __________________________*/

  if (P >= 3)
  {
    expect = 1.0 / 6.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += B[i] * A2e[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.3d): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.3d): ok"));
  }

  /*___ Pruefe Bedingung (2.4.3e): b^* T^3 e = 1/4 __________________________*/

  if (P >= 3)
  {
    expect = 1.0 / 4.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += B[i] * T3e[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.3e): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.3e): ok"));
  }

  /*___ Pruefe Bedingung (2.4.3f): b^* T A T e = 1/8 ________________________*/

  if (P >= 3)
  {
    expect = 1.0 / 8.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      for (j=i0 ; j<=S ; j++)
	result += bT[i] * A[i][j] * Te[j];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.3f): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.3f): ok"));
  }

  /*___ Pruefe Bedingung (2.4.3g): b^* A T^2 e = 1/12 _______________________*/

  if (P >= 3)
  {
    expect = 1.0 / 12.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bA[i] * T2e[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.3g): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.3g): ok"));
  }

  /*___ Pruefe Bedingung (2.4.3h): b^* A^2 T e = 1/24 _______________________*/

  if (P >= 3)
  {
    expect = 1.0 / 24.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      for (j=i0 ; j<=S ; j++)
	result += bA[i] * A[i][j] * Te[j];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.3h): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.3h): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4a): b^* T^2 A e = 1/4 ________________________*/

  if (P >= 4)
  {
    expect = 1.0 / 4.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bT[i] * C[i] * Ae[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4a): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4a): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4b): b^* T A^2 e = 1/8 ________________________*/

  if (P >= 4)
  {
    expect = 1.0 / 8.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bT[i] * A2e[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4b): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4b): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4c): b^* A T A e = 1/12 _______________________*/

  if (P >= 4)
  {
    expect = 1.0 / 12.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bA[i] * C[i] * Ae[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4c): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4c): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4d): b^* A^3 e = 1/24 _________________________*/

  if (P >= 4)
  {
    expect = 1.0 / 24.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bA[i] * A2e[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4d): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4d): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4e): b^* T^4 e = 1/5 __________________________*/

  if (P >= 4)
  {
    expect = 1.0 / 5.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bT[i] * T3e[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4e): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4e): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4f): b^* T A T^2 e = 1/15 _____________________*/

  if (P >= 4)
  {
    expect = 1.0 / 15.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      for (j=i0 ; j<=S ; j++)
	result += bT[i] * A[i][j] * T2e[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4f): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4f): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4g): b^* T A^2 T e = 1/30 _____________________*/

  if (P >= 4)
  {
    expect = 1.0 / 30.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      for (j=i0 ; j<=S ; j++)
	for (k=1 ; k<=S ; k++)
	  result += bT[i] * A[i][j] * A[j][k] * Te[k];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4g): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4g): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4h): b^* A^2 T^2 e = 1/60 _____________________*/

  if (P >= 4)
  {
    expect = 1.0 / 60.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      for (j=i0 ; j<=S ; j++)
	result += bA[i] * A[i][j] * T2e[j];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4h): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4h): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4i): b^* T^3 A e = 1/5 ________________________*/

  if (P >= 4)
  {
    expect = 1.0 / 5.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bT[i] * C[i] * C[i] * Ae[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4i): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4i): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4j): b^* T A T A e = 1/15 _____________________*/

  if (P >= 4)
  {
    expect = 1.0 / 15.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      for (j=i0 ; j<=S ; j++)
	result += bT[i] * A[i][j] * C[j] * Ae[j];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4j): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4j): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4k): b^* T A^3 e = 1/30 _______________________*/

  if (P >= 4)
  {
    expect = 1.0 / 30.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      result += bT[i] * A3e[i];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4k): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4k): ok"));
  }

  /*___ Pruefe Bedingung (2.4.4l): b^* A^2 T A e = 1/60 _____________________*/

  if (P >= 4)
  {
    expect = 1.0 / 60.0;
    result = ZERO;
    for (i=i0 ; i<=S ; i++)
      for (j=i0 ; j<=S ; j++)
	result += bA[i] * A[i][j] * C[j] * Ae[j];

    if (FABS(result - expect) > eps)
      Warning(("Bed. (2.4.4l): Ergebnis ist=%f, soll=%f", result, expect));
    else
      Message(("Bed. (2.4.4l): ok"));
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeStart	- Berechnung starten, Initialisierungen      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		DaeStart(
PDaeData	data)
{
  TCount	n;
  TIndex	i;

  MemENTER(MEM_Daesolve);

  /*___ Vorbedingungen pruefen ______________________________________________*/

  AssertFatal((Y != NULL && YP != NULL),
	      ("Anfangswerte (y,yp) muessen gegeben sein"));
  AssertFatal((!ESTIM || P > PHAT),
	      ("Ordnung p muss groesser als p^ sein"));
  AssertFatal((data->type != TM_DIRK || !ESTIF || C[SHAT] == ONE),
	      ("Letzte Stufe muss T+H sein"));
  AssertFatal((data->type != TM_DIRK || !STIFF || C[S] == ONE),
	      ("Letzte Stufe muss T+H sein"));

  /*___ Speicher fuer Y-bezogene Vektoren allokieren ________________________*/

  n	  = Y->n;
  Ys	  = VectorResize(Ys    , n);

  YPs[0]  = YP;
  for (i=1 ; i<=S ; i++)
     YPs[i]  = VectorResize(YPs[i] , n);

  Z	  = VectorResize(Z	, n);
  G	  = VectorResize(G	, n);
  YOLD	  = VectorResize(YOLD	, n);
  YABSTOL = VectorResize(YABSTOL, n);
  YIDX	  = VectorResize(YIDX	, n);
  YTOL	  = VectorResize(YTOL	, n);
  YHAT	  = VectorResize(YHAT	, n);
  YDIFF   = VectorResize(YDIFF	, n);

  /*___ Speicher fuer Q-bezogene Vektoren allokieren ________________________*/

  if (Q)
  {
    n	    = Q->n;
    QOLD    = VectorResize(QOLD   , n);
    QABSTOL = VectorResize(QABSTOL, n);
    QIDX    = VectorResize(QIDX   , n);
    QTOL    = VectorResize(QTOL   , n);
    QHAT    = VectorResize(QHAT   , n);
    QDIFF   = VectorResize(QDIFF  , n);
  }

#ifdef IMPLICITBC
  if (QEdge)
  {
    n	    = QEdge->n;
/*    QOLDEdge    = VectorResize(QOLDEdge   , n);
    QABSTOLEdge = VectorResize(QABSTOLEdge, n);
     QIDX    = VectorResize(QIDXEdge   , n);
    QTOL    = VectorResize(QTOLEdge   , n);
    QHAT    = VectorResize(QHATEdge   , n);
    QDIFF   = VectorResize(QDIFFEdge  , n);*/
  }

  if (QSurf)
  {
    n	    = QSurf->n;
/*    QOLDEdge    = VectorResize(QOLDEdge   , n);
    QABSTOLEdge = VectorResize(QABSTOLEdge, n);
     QIDX    = VectorResize(QIDXEdge   , n);
    QTOL    = VectorResize(QTOLEdge   , n);
    QHAT    = VectorResize(QHATEdge   , n);
    QDIFF   = VectorResize(QDIFFEdge  , n);*/
  }
#endif

  /*___ Die Jacobi-Matrix ist NICHT ok! _____________________________________*/

  JACOK = FALSE;

  /*___ Anfangs-Initialisierungen ___________________________________________*/

  if (T == T0)
  {
    /*___ Setze erste Ausgabe-Zeit __________________________________________*/

    TOUT = T + HOUT;

    /*___ Initialisiere Schrittweiten _______________________________________*/

    HMIN = MAX(HMIN,  4.0 * MACHEPS * MAX(FABS(T0), FABS(TEND)));
    HMAX = MAX(HMAX, 10.0 * HMIN);
    HNEW = H0;
    H	 = HNEW + MACHEPS;
  }

  /*___ Pruefe Toleranzen ___________________________________________________*/

  if (data->sca.abstol < MACHEPS)
  {
    Warning((TXT("Tolerance error: DAE.atol<MACHEPS, set DAE.atol=MACHEPS")));
    data->sca.abstol = MACHEPS;
  }

  if (data->sca.reltol == ZERO)
    Warning((TXT("Relative tolerance DAE.rtol=0 (really intended?)")));

  if (data->sca.reltol < ZERO)
  {
    Warning((TXT("Tolerance error: DAE.rtol<0, set DAE.rtol=0")));
    data->sca.reltol = ZERO;
  }

  if (data->newton.abstol * data->newton.kappa > data->sca.abstol)
    Warning((TXT("Tolerance problem: NWT.atol * NWT.kappa > DAE.atol")));

  if (data->newton.reltol * data->newton.kappa > data->sca.reltol)
    Warning((TXT("Tolerance problem: NWT.rtol * NWT.kappa > DAE.rtol")));

#ifdef	MA_USE_SPARSKIT

  if (data->newton.linpar.abstol > data->newton.abstol * data->newton.kappa)
    Warning((TXT("Tolerance problem: LIN.atol > NWT.atol * NWT.kappa")));

  if (data->newton.linpar.reltol > data->newton.reltol * data->newton.kappa)
    Warning((TXT("Tolerance problem: LIN.rtol > NWT.rtol * NWT.kappa")));

#endif	/* MA_USE_SPARSKIT */

  /*___ Pruefe Einstellungen ________________________________________________*/

  if (CONTROL && NCONTROL)
  {
    Warning((TXT("Conflict control/ncontrol ==> using control!")));
    NCONTROL = FALSE;
  }

  /*___ Hole DAE-Indizes aller Gleichungen __________________________________*/

  if (data->fcn.idx)
  {
    data->fcn.idx(&data->info, FALSE, YIDX);

    if (Q)
      data->fcn.idx(&data->info, TRUE, QIDX);
  }
  else
  {
    VectorSet(YIDX, ZERO);
    if (Q)
      VectorSet(QIDX, ZERO);
  }

  /*___ Hole absolute Toleranzen der Gleichungen ____________________________*/

  if (data->fcn.abstol)
  {
    data->fcn.abstol(&data->info, FALSE, YABSTOL);

    n = YABSTOL->n;
    for (i=1 ; i<=n ; i++)
      if (VectorGetVal(YABSTOL, i) < MACHEPS)
      {
	Warning((TXT("Tolerance error: yatol[%d]<MACHEPS, "
		     "set to MACHEPS"), i));
	VectorSetVal(YABSTOL, i, MACHEPS);
      }

    if (Q)
    {
      data->fcn.abstol(&data->info, TRUE, QABSTOL);

      n = QABSTOL->n;
      for (i=1 ; i<=n ; i++)
	if (VectorGetVal(QABSTOL, i) < MACHEPS)
	{
//	  Warning((TXT("Tolerance error: qatol[%d]<MACHEPS, "
//		       "set to MACHEPS"), i));
	  VectorSetVal(QABSTOL, i, MACHEPS);
	}
    }
  }
  else
  {
    VectorSet(YABSTOL, data->sca.abstol);
    if (Q)
      VectorSet(QABSTOL, data->sca.abstol);
  }

  /*___ Initialisiere Toleranzen (Skalierung in Fehlernormen) _______________*/

  YTOL =     ToleranceScale(data, YABSTOL, Y, YTOL);
  QTOL = Q ? ToleranceScale(data, QABSTOL, Q, QTOL) : NULL;

  /*___ Zeige Parameter an __________________________________________________*/

  DaeDisplay(data);

  /*___ Benutzer-Initialisierungs-Funktion __________________________________*/

  if (T == T0 && data->fcn.init)
    data->fcn.init(data);

  MemLEAVE();
}


/*---------------------------------------------------------------------------*\
 *                                                                           *
 * Name       : DaeSteps    - Zeitschritt(e) rechnen und evtl. ausgeben      *
 *                                                                           *
 *---------------------------------------------------------------------------*
 *                                                                           *
 * Parameter  : data      (i/o) - Daten des Solvers                          *
 *              steps     (i  ) - Anzahl der Schritte                        *
 *              info      (  o) - Fehlermeldung                              *
 * WSI         SID       (i  ) - Simulations ID                             *
 * WSI          mid       (i  ) - Matrix ID                                  *
 * WSI          stepnr    (i/o) - Berechnungsschritt der Simulation          *
 * WSI          step_width(i  ) - Schrittweite zum zyklischen speichern      *
 * WSI          init      (i/o) - ist Matrix in DB angelegt?                 *
 * WSI          db_state  (i/o) - DB Zustand                                 *
 *                                                                           *
 *                                                                           *
 * Return     : TBool        - Alles ok?                                     *
 *                                                                           *
 * Revisions  : 25-03-96    - written by Peter Ellsiepen                     *
 *                                                                           *
\*---------------------------------------------------------------------------*/

TBool		DaeSteps(
PDaeData	data,
TCount		steps,
TDaeInfo       *info
)
{
  return DaeSteps_FEM(data, steps, info);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DaeSteps_FEM	- Zeitschritt(e) rechnen und evtl. ausgeben  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten des Solvers			     *
 *		steps	  (i  ) - Anzahl der Schritte			     *
 *		info	  (  o) - Fehlermeldung				     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 25-03-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		DaeSteps_FEM(
PDaeData	data,
TCount		steps,
TDaeInfo   *info
)
{
  TBool		ok;
  TBool		adaptive;
  TBool		cont;
  TBool		accepted;

  MemENTER(MEM_Daesolve);

  /*___ Initialisierungen, evtl. Startwert ausgeben _________________________*/

  ok	     = TRUE;
  adaptive   = (CONTROL && (ESTIM || RICHARDSON));
  cont	     = (steps == 0);
  *info      = DI_Ok;

  if (T == T0)
  {
    DaeStart(data);
    Output(data);
  }

  if (FABS(T - TEND) <= MACHEPS)
  {
    Warning((TXT("Final time TEND already reached")));
   *info = DI_EndReached;
    HEND = HNEW;
  }

  /*___ Zeitschritte rechnen und ausgeben ___________________________________*/

  while (ok && !errbrk_ && (*info != DI_EndReached) && (cont || steps))
  {
    /*___ Benutzer-Funktion VOR dem Schritt aufrufen (Ortsadaptivitaet!) ____*/

    HSAVE = HNEW;

    if (data->fcn.before != NULL)
    {
      if (NOBEFORE == 0)			/* Vergroeberung erlaubt?    */
	DONEBEFORE = data->fcn.before(data);	/* => Netz evtl. vergroebern */
      else
	DONEBEFORE = FALSE;

      if (DONEBEFORE)				/* Vergroeberung ausgef.?    */
      {
	NOTIMECTRL = 1;				/* Schritte ohne SW-Kontrolle*/
	NOBEFORE   = 2;				/* Schritte ohne Vergroeb.   */
      }
    }

    /*___ Zeitschritt rechnen _______________________________________________*/

    if (adaptive)
      ok = AdaptiveStep(data, NOTIMECTRL > 0, info);
    else
      ok = StandardStep(data,		      info);

/*___ Benutzer-Abbruch behandeln ________________________________________*/
    if (errbrk_)
    {
      ok = FALSE;				/* Abbruch: nichts mehr tun! */
      NOBEFORE++;				/* 'before' nicht wiederholen*/
    }

    /*___ Benutzer-Funktion NACH dem Schritt aufrufen (Ortsadaptivitaet!) ___*/

    accepted = ok;				/* Ohne Adapt.: akzeptieren  */

    if (ok && NOTIMECTRL == 1)			/* SW-Kontr. nach Vergr. ein */
      NOTIMECTRL = 0;

    if (ok && NOTIMECTRL == 2 && ERRTOL <= 1.0) /* SW-Kontr. nach Verf. aus, */
      NOTIMECTRL = 0;				/* bis Fehler wieder ok ...  */

    if (ok && NOBEFORE > 0)			/* Anzahl Zeitschritte nach  */
      NOBEFORE--;				/* Verfeinerung mitzaehlen   */

    if (ok && data->fcn.accept != NULL)		/* Mit Adaptivitaet?	     */
    {
      if (!DONEBEFORE)				/* Verfeinerung erlaubt?     */
	accepted = data->fcn.accept(data);	/* => Netz evtl. verfeinern  */
      else if (HNEW >= HSAVE)
	HNEW = HSAVE;				/* Schrittweite VOR Vergroeb.*/

      if (!accepted)				/* Verfeinerung ausgef.?     */
      {
        /*___ Zeitschritt mit kleiner Schrittweite rechnen und akzeptieren __*/

	/*
	 * Ein Versuch zur Herstellung eines Gleichgewichtszustands, der
	 * aufgrund des Datentransfers (Interpolationsfehler) verletzt ist.
	 */

       *info  = DI_Ok;				/* Schritt  wiederholen      */
	HNEW  = HSAVE = MIN(HNEW, HSAVE);	/* SW hoechstens kleiner     */
	HNEW *= 0.01;				/* SW fuer Equilibrierung    */

	if (DO_EQUIL)
	{
	  Message1((TXT("Computing equilibration step with h=%f ..."), HNEW));
	  if (adaptive)
	    ok = AdaptiveStep(data, TRUE, info);
	  else
	    ok = StandardStep(data,       info);

	  if (!ok)
	  {
	    if (errbrk_)
	    {
	      Warning((TXT("Break in equilibration step, "
		           "unpredictable results!")));
	      *info = DI_UserBreak;
	    }
	    else
	      Error((TXT("Error in equilibration step: "
			 "THIS SHOULD NOT HAPPEN!")));
	  }
	  else
	  {
	    Update(data, FALSE);		/* Update des Zeitschritts   */
	    Output(data);			/* Daten ausgeben	     */
	    DaeDisplay(data);			/* Daten anzeigen	     */
	  }
	}

        /*___ Der naechste Schritt ist wieder mit Ortsadaptivitaet __________*/

	HNEW	   = HSAVE;			/* Schrittweite beibehalten  */
	NOBEFORE   = 2;				/* Schritte ohne Vergroeb.   */
	NOTIMECTRL = 2;				/* Schritte ohne SW-Kontrolle*/
      }
    }

    /*___ Zeitschritt in Ordnung? ___________________________________________*/

    if (ok && accepted)
    {
      /*___ Zeitschritt zaehlen _____________________________________________*/

      if (!cont)
	steps--;

	// if(stepnr)
	// {
  //     /*--------------------------------------------------------------*\
  //      *   globalen step_counter zählen WSI                              *
  //     \*--------------------------------------------------------------*/
  //     *stepnr = *stepnr + 1;
	// }


      /*___ Update ausfuehren (TOLD <- T, T <- T+H) _________________________*/

      Update(data, TRUE);

      /*___ 1. Fall: Jeder Schritt wird ausgegeben (hout=0) _________________*/

      if (HOUT < HMIN)
	Output(data);

      /*___ 2. Fall: Nur alle hout>0 Schritte wird ausgegeben _______________*/

      else if (TOUT <= T)			/* Ausgabe schon noetig?     */
      {
	/*___ 2a. Normale Ausgabe ___________________________________________*/

	if (!CONTI)
	{
	  Output(data);
	  while (TOUT <= T)
	    TOUT += HOUT;
	}

	/*___ 2b. Stetige Erweiterung _______________________________________*/

	else
	{
	  /*___ Momentanen Status zwischenspeichern _________________________*/

	  TValue	st  =		      T;
	  PVector	sy  =	   VectorCopy(Y , NULL);
	  PVector	syp =	   VectorCopy(YP, NULL);
	  PVector	sq  = Q  ? VectorCopy(Q , NULL) : NULL;
	  PVector	sqp = QP ? VectorCopy(QP, NULL) : NULL;
	  PVector	cy  = NULL;
	  PVector	cyp = NULL;
	  PVector	cq  = NULL;
	  PVector	cqp = NULL;
	  PVector	r;

	  /*___ Solange ausgeben, bis T erreicht wurde ______________________*/

	  while (ok && TOUT <= T)
	  {
	    /*___ Stetige Erweiterung berechnen und in (Y,YP,Q,QP) ablegen __*/

	    Message((TXT("Output with cont. exp.: TOLD=%g, TOUT=%g, T=%g"),
		     TOLD, TOUT, T));

	    if (!(ok = DaeConti(data, TOUT, &cy, &cyp, &cq, &cqp)))
	      Error((TXT("Error in continuous expansion (DaeConti)")));
	    else
	    {
	      T  =		   TOUT;
	      Y  =	VectorCopy(cy , Y );
	      YP =	VectorCopy(cyp, YP);
	      Q  = Q  ? VectorCopy(cq , Q ) : NULL;
	      QP = QP ? VectorCopy(cqp, QP) : NULL;

	      /*___ Residuum ausrechnen (aktuelle innere Variablen!) ________*/

	      ok = data->fcn.fcn(&data->info, T, Y, YP, &r);

	      /*___ Zwischenloesung ausgeben ________________________________*/

	      Output(data);

	      /*___ Status zuruecksetzen, naechsten Ausgabepunkt setzen _____*/

	      T  =		   st;
	      Y  =	VectorCopy(sy , Y );
	      YP =	VectorCopy(syp, YP);
	      Q  = Q  ? VectorCopy(sq , Q ) : NULL;
	      QP = QP ? VectorCopy(sqp, QP) : NULL;

	      TOUT += HOUT;			/* N"achster Ausgabepunkt    */
	    }
	  }

	  /*___ Zwischenspeicher freigeben __________________________________*/

	  VectorFree(sy);
	  VectorFree(syp);
	  VectorFree(sq);
	  VectorFree(sqp);
	  VectorFree(cy);
	  VectorFree(cyp);
	  VectorFree(cq);
	  VectorFree(cqp);
	  VectorFree(r);
	}
      }
    }

    /*___ Anzeige aktualisieren _____________________________________________*/

    DaeDisplay(data);
  }

  if (*info == DI_EndReached)			/* Ende erreicht?	     */
    HNEW = HEND;				/* Vorschlag-SW uebernehmen! */

  MemLEAVE();

  return ok;
}

/*______________________________ End of File ________________________________*/
