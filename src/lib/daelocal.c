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
 *	Description:	Loeser fuer das lokale DAE-System (Plastizitaet)
 *
 *	File name:	$RCSfile: daelocal.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/daelocal.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:03 $
 *
 *---------------------------------------------------------------------------*
 * $Log: daelocal.c,v $
 * Revision 4.0  1999/12/22 11:37:03  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.15  1999/12/21 12:58:02  ammann
 * Verwendung von NewtonSave/NewtonLoad statt Speicherung als Binaer-Block
 *
 * Revision 3.14  1999/11/15 12:44:56  ellsiepe
 * Statt vielen Abfragen in #define's eine Abfrage in LocDaeDone
 *
 * Revision 3.13  1999/11/11 14:02:47  ammann
 * Weitere Probleme in LocDaeDone: Alle Defines (data->rkm) angepasst
 * (NULL-Pointer-Problem)
 *
 * Revision 3.12  1999/11/04 09:30:05  ellsiepe
 * Bug in LocDaeDone bei Abfrage auf Euler-Verfahren (NULL-Pointer data->rkm)
 *
 * Revision 3.11  1999/02/24 10:22:03  ammann
 * Parameter ldiags und lestcon vom NEWTON-Verzeichnis ins LINEAR-Verzeichnis
 * geschoben
 *
 * Revision 3.10  1999/02/19 16:57:47  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.9  1998/12/02 13:02:37  ellsiepe
 * - Vereinheitlichung von Kommando-Namen, z.T. Neuzuordnung
 * - Kommandos "quit" und "exit" funktionieren in jedem Untermenue
 * - Neues Untermenue PANDAS/PHYS> fuer Kommandos in Physik-Modulen
 *
 * Revision 3.8  1998/12/01 19:27:29  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.7  1998/09/13 13:14:10  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
 * Revision 3.6  1998/08/12 08:46:27  ellsiepe
 * Flag fuer Kennzeichnung "Euler", da sonst Verwechslung mit Mittelpunktregel
 *
 * Revision 3.5  1998/06/30 10:27:41  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.4  1998/06/04 15:10:00  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.3  1998/02/26 20:41:23  ellsiepe
 * Neuer Funktionszeiger TLocDaeData.fcn.nst fuer Newton-Startwertuebergabe
 *
 * Revision 3.2  1998/02/20 15:13:16  ellsiepe
 * Kleine Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 3.1  1997/10/06 16:16:01  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 14:59:34  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 *
 * Revision 3.0  1997/08/27 16:51:36  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.7  1997/08/27  16:49:22  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.6  1997/08/14  17:55:43  ellsiepe
 * Fehlende Include-Datei files.h
 *
 * Revision 2.5  1997/08/14  14:00:12  ellsiepe
 * Einbindung von Rosenbrock-Wanner-Verfahren (ROW), Test-Version! Buggy!
 * Abspeichern/Laden des internen Status mit LocDaeSave/Load
 * Daten des lokalen Newton-Verfahrens als static-Variable im Modul
 *
 * Revision 2.4  1997/06/23  17:13:37  ellsiepe
 * Ueberarbeitung Float-Konstanten
 *
 * Revision 2.3  1997/06/15 16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.2  1997/05/23 08:53:35  ellsiepe
 * Startwert fuer Stufen > 1: Z := Q_{i-1} - q_n
 * Variable i0 fuer die erste Stufe (STAG0)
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

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: daelocal.c,v 4.0 1999/12/22 11:37:03 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "daelocal.h"			/* prototyping			     */
#include "files.h"
#include "macro.h"
#include "text.h"

/*===========================================================================*\
 *------------- Static Prototypes -------------------------------------------*
\*===========================================================================*/

STATIC( TBool,		LocNwtResidual,        (Pointer		user,
						PVector		x,
						PVector        *res));

STATIC( TBool,		LocNwtJacobian,        (Pointer		user,
						PVector		x,
						PMatrix        *jac));

STATIC( TBool,		LocRowRHS,	       (const	PInfo	info,
						TValue		t,
						PVector		q,
						PVector		qp,
						PVector        *rhs));

STATIC( TBool,		RungeKuttaStage,       (PLocDaeData	data));

STATIC( TBool,		RosenbrockStage,       (PLocDaeData	data));

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#undef	X
#undef	Y
#undef	Z

/*_____________ Daten des des diagonalimpliziten RKV (DIRK) _________________*/

#define PHAT		data->rkm->phat
#define P		data->rkm->p
#define SHAT		data->rkm->shat
#define S		data->rkm->s
#define C		data->rkm->c
#define A		data->rkm->a
#define BHAT		data->rkm->bhat
#define B		data->rkm->b
#define BCON		data->rkm->bcon

#define EULER		data->rkm->euler
#define STAG0		data->rkm->stag0
#define SDIRK		data->rkm->sdirk
#define STIFF		data->rkm->stiff
#define ESTIM		data->rkm->estim
#define CONTI		data->rkm->conti

/*_____________ Schrittweite und Zeiten _____________________________________*/

#define H		data->sca->h			/* akt. Schrittweite */
#define T0		data->sca->t0			/* Zeitpunkt t_0     */
#define TEND		data->sca->tend			/* Zeitpunkt t_end   */

/*_____________ System-Zustand (t,q,qp) _____________________________________*/

#define T		data->sca->t			/* Zeitpunkt t_n     */
#define Q		data->vec.q			/* Loesung   q_n     */
#define QP		data->vec.qp			/* Ableitung q_n'    */

/*_____________ Zwischenstufen ______________________________________________*/

#define STAGE		data->sca->stage		/* Stufe	     */
#define TCH		data->sca->tch			/* Stufenzeit	     */
#define DT		data->sca->dt			/* Stufenschritt     */
#define FAC		data->sca->fac			/* Vorfaktor	     */
#define FACINV		data->sca->facinv		/* Vorfaktor	     */
#define Qs		data->vec.qs			/* Stufengroesse     */
#define QPs		data->vec.qps			/* Stufenableitungen */
#define Z		data->vec.z			/* Stufeninkrement   */
#define G		data->vec.g			/* akkum. Ableitung  */

/*_____________ Newton / LGS ________________________________________________*/

#define JAC		data->vec.jac			/* Jacobimatrix      */
#define QTOL		data->vec.qtol			/* Skalierung Normen */

#define DFT		data->vec.dft			/* Zeitableitung     */

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TNewtonData	NEWTON;				/* Newton-Daten      */
static	__thread PLocDaeData	DATA = NULL;			/* fuer LocDaeRHS    */

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocNwtResidual	- Newton-Residuum f"ur Q-Version             *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : user	  (i/o) - Benutzer-Daten			     *
 *		x	  (i  ) - Aktuelles Z_i				     *
 *		res	  (  o) - Residuum  F(T+C_i*H, Q_i, Q_i')	     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 12-03-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

/*
 * x entspricht dem N"aherungswert f"ur Z_i = Q_i - y_n, d.h. dem Inkrement
 * der L"osung auf der Zwischenstufe i=STAGE.
 * Ausgewertet wird daher die Funktion F(t,y,y') mit den Argumenten:
 *
 * R(x) := F(T+C_i*H, y_n + x, 1/(h a_ii) * [x - G_i])
 *
 */

static	TBool	LocNwtResidual(
Pointer		user,
PVector		x,
PVector        *res)
{
  PLocDaeData	data = (PLocDaeData)user;
  TIndex	i    = STAGE;
  TBool		ok;

  Assert((x == Z), ("LocNwtResidual: x muss gleich Z sein!"));

  /*___ Berechne die aktuelle "stage solution" ______________________________*/

  VectorAdd(Q, x, Qs);			/* Q_i	= y_n + Z_i		     */

  /*___ Berechne die aktuelle "stage derivative" ____________________________*/

  VectorSub(x, G, QPs[i]);		/* Q_i' = 1/(h a_ii) [Z_i-G_i]	     */
  VectorSMlt(FACINV, QPs[i]);

  /*___ Werte Funktion F(t,y,y') auf der Zwischenstufe aus __________________*/

  ok = data->fcn.fcn(data->info, TCH, Qs, QPs[i], res);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocNwtJacobian	- Newton-Jacobi-Matrix f"ur Q-Version        *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : user	  (i/o) - Benutzer-Daten			     *
 *		x	  (i  ) - Aktuelles Z_i				     *
 *		jac	  (  o) - Jacobi-Matrix dF/dZ_i			     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 11-03-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	LocNwtJacobian(
Pointer		user,
PVector		x,
PMatrix        *jac)
{
  PLocDaeData	data = (PLocDaeData)user;
  TIndex	i    = STAGE;
  TBool		ok;

  Assert((x == Z), ("LocNwtJacobian: x muss gleich Z sein!"));

#ifdef	DIES_WIRD_SCHON_IM_RESIDUUM_BERECHNET

  /*___ Berechne die aktuelle "stage solution" ______________________________*/

  VectorAdd(Q, x, Qs);			/* Q_i	= y_n + Z_i		     */

  /*___ Berechne die aktuelle "stage derivative" ____________________________*/

  VectorSub(x, G, QPs[i]);		/* Q_i' = 1/(h a_ii) [Z_i-G_i]	     */
  VectorSMlt(FACINV, QPs[i]);

#endif

  /*___ Werte Funktion JF(t,y,y') auf der Zwischenstufe aus _________________*/

  ok = data->fcn.jac(data->info, TCH, Qs, QPs[i], FAC, 1, jac);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocRowRHS	- Bestimme rechte Seite fuer Rosenbrock      *
 *				  M.up + f(t,u)				     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		q	  (i  ) - Vektor der Unbekannten		     *
 *		qp	  (i  ) - Vektor der Ableitungen		     *
 *		rhs	  (i/o) - Vektor mit rechter Seite		     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 17-07-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	LocRowRHS(
const	PInfo	info,
TValue		t,
PVector		q,
PVector		qp,
PVector        *rhs)
{
  TBool		ok   = TRUE;
  PVector	zero = NULL;
  PVector	negf = NULL;

  /*___ Ergebnis loeschen ___________________________________________________*/

  if (! (info->flags & IF_NoClear))
    VectorZero(*rhs);

  /*___ Rechte Seite fuer Rosenbrock berechnen ______________________________*/

  /*
   * - DATA->fcn.fcn liefert F(t,q,qp) = M.qp - f(t,q)
   * - gebraucht wird der Ausdruck	 M.qp + f(t,q)
   *
   * 1.) rhs  := F(t,q,qp)
   * 2.) negf := F(t,q,0 ) = -f(t,q)
   * 3.) rhs  := rhs - 2*negf = M.qp - f(t,q) - 2*(-f(t,q)) = M.qp + f(t,q)
   *
   */

  zero = VectorNew(  qp  ->n);
  negf = VectorNew((*rhs)->n);
  VectorZero(zero);

  ok = ok && DATA->fcn.fcn(info, t, q, qp  ,  rhs )
	  && DATA->fcn.fcn(info, t, q, zero, &negf);

  if (ok)
    *rhs = VectorAddS(*rhs, -2.0, negf, *rhs);

  VectorFree(zero);
  VectorFree(negf);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : RungeKuttaStage - Stufe des (eingebetteten) RKV berechnen    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten f. den	lokalen DAE-Loeser	     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 08-03-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	RungeKuttaStage(
PLocDaeData	data)
{
  TBool		ok;
  TNewtonInfo	nwtinfo;
  TBool		jacok = FALSE;
  TValue	eta   = ONE;
  TIndex	i, j, i0;

  /*-------------------------------------------------------------------------*\
   * I. Initialisierungen						     *
  \*-------------------------------------------------------------------------*/

  ok = TRUE;
  i  = STAGE;
  i0 = STAG0 ? 0 : 1;

  /*-------------------------------------------------------------------------*\
   * II. Berechnung einer RK-Zwischenstufe mit (vereinfachtem) Newton	     *
  \*-------------------------------------------------------------------------*/

  /*___ Berechne den Wert von G_i (akkummulierte Stufenableitung) ___________*/

  VectorZero(G);
  for (j = i0 ; j<i ; j++)			/* G_i := h * SUM a_ij Q_j'  */
    VectorAddS(G, H*A[i][j], QPs[j], G);

  /*___ Berechne Startwert f"ur die "stage solution" ________________________*/

  if (data->fcn.nst == NULL)
  {
    VectorZero(Z);				/* einfachster Startwert     */

    if (i > i0)
    {
      for (j = i0 ; j<i ; j++)			/* Startwert Q_{i-1} - q_n   */
	VectorAddS(Z, H*A[i-1][j], QPs[j], Z);
    }
  }
  else
    data->fcn.nst(data->info, TCH, Z);		/* Startwert extern	     */

  /*___ Berechne das Inkrement Z_i der "stage solution" _____________________*/

  ok = NewtonSolve(&NEWTON, data, Z, QTOL,
		   &JAC, &jacok, &eta, &nwtinfo);

  /*
   * N.B.: "Nebenbei", d.h. in der Residuumsauswertung, wird jeweils die
   *	   Stufenableitung QPs[i] berechnet. Da nur diese nachher noch
   *	   gebraucht wird (Z_i aber nicht!), wird Z_i nur als Startwert
   *	   fuer die naechste Stufe benutzt; trotzdem ist Z_i aber die
   *	   Unbekannte im Newton-Verfahren!
   */

  /*___ Anzahl Auswertungen in Daten des globalen Loesers ablegen ___________*/

  data->info->data->sca.local_fevs = NEWTON.fevs;
  data->info->data->sca.local_jevs = NEWTON.jevs;

  /*-------------------------------------------------------------------------*\
   * III. Newton-Verfahren ok?						     *
  \*-------------------------------------------------------------------------*/

  if (!ok)
    NewtonPrint(&NEWTON, nwtinfo);
  else if (debug_)
  {
    Message(("Gesamtzahl lokale FCN-Auswertungen: %d", NEWTON.fevs));
    Message(("Gesamtzahl lokale JAC-Auswertungen: %d", NEWTON.jevs));
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : RosenbrockStage - Stufe des (eingebetteten) ROW berechnen    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten f. den	lokalen DAE-Loeser	     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 16-07-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	RosenbrockStage(
PLocDaeData	data)
{
  TBool		ok;
  TNewtonInfo	nwtinfo = NI_Ok;
  TMatrixInfo	lininfo;
  TIndex	i;
  TCount	n;
  TValue	factor;

  /*-------------------------------------------------------------------------*\
   * I. Initialisierungen						     *
  \*-------------------------------------------------------------------------*/

  ok = TRUE;
  i  = STAGE;

  /*-------------------------------------------------------------------------*\
   * IIa. Berechnung der Systemmatrix und Faktorisierung		     *
  \*-------------------------------------------------------------------------*/

  /*___ Erstmal Residuum auswerten __________________________________________*/

  /*
   * Die Element-Routinen gehen davon aus, dass IMMER zuerst ein
   * Residuum und dann eine Tangent berechnet wird ... ;-)
   */

  NEWTON.r = VectorResize(NEWTON.r, Q->n);

  NEWTON.fevs++;
  ok = ok && data->fcn.fcn(data->info, T, Q, QP, &NEWTON.r);

  /*___ Systemmatrix 1/(h*gamma_ii) M - J auswerten _________________________*/

  NEWTON.jevs++;
  ok = ok && data->fcn.jac(data->info, T, Q, QP, FAC, 1, &JAC);

  AssertFatal((JAC != NULL), ("ROW: Jacobimatrix muss definiert sein"));

  /*___ Ableitung dF/dt berechnen ___________________________________________*/

  if (data->fcn.dft)
    ok = ok && data->fcn.dft(data->info, T, Q, &DFT);	/* Ableitung df/dt   */

  if (!ok)
    return FALSE;

  /*___ Faktorisierung der Matrix bzw. Vorkonditionierung ___________________*/

  ok = ok && NEWTON.linfac(&NEWTON.linpar, &NEWTON.lindat, &JAC);

  /*-------------------------------------------------------------------------*\
   * IIb. Berechnung der rechten Seite M.q' + f(t,q)			     *
  \*-------------------------------------------------------------------------*/

  /*
   * Die transformierten Zwischenstufenableitungen u_j werden
   * berechnet und in den Vektor-Variablen QPs[j] abgespeichert.
   *
   * Fuer die Stufengleichung siehe Hairer & Wanner (1991), S.121 Mitte.
   */

  /*___ Berechne die kombinierte rechte Seite M.q' + f(t,q) _________________*/

  NEWTON.fevs++;
  ok = data->fcn.rhs(data->info, TCH, Qs, QPs[i], &NEWTON.r);

  /*-------------------------------------------------------------------------*\
   * IIc. Addiere den Zeitableitungs-Term gamma_i*h*df/dt=-gamma_i*h*dF/dt   *
  \*-------------------------------------------------------------------------*/

  if (DFT != NULL)
  {
    G = VectorCopy(DFT, G);
    VectorSMlt(-data->row->Gamma[i]*H, G);

    NEWTON.r = VectorAdd(NEWTON.r, G, NEWTON.r);
  }

  /*-------------------------------------------------------------------------*\
   * IId. Gleichungssystem loesen: A*u_i=r				     *
  \*-------------------------------------------------------------------------*/

  /*___ LGS loesen: A*u_j=r _________________________________________________*/

  ok = ok && NEWTON.linslv(&NEWTON.linpar, &NEWTON.lindat,
			   JAC, NEWTON.r, &QPs[i], &lininfo);

  /*___ Pr"ufe auf Konvergenz im linearen L"oser ____________________________*/

  if (!ok)
  {
    if (lininfo == MI_TooManySteps)
      nwtinfo = NI_LinTooManySteps;		/* Zu viele Schritte!	     */
    else
      nwtinfo = NI_LinBreakdown;		/* Sonstiger Fehler	     */
  }

  /*___ Anzahl Auswertungen in Daten des globalen Loesers ablegen ___________*/

  data->info->data->sca.local_fevs = NEWTON.fevs;
  data->info->data->sca.local_jevs = NEWTON.jevs;

  /*-------------------------------------------------------------------------*\
   * III. Loesung des LGS ok?						     *
  \*-------------------------------------------------------------------------*/

  if (!ok)
    NewtonPrint(&NEWTON, nwtinfo);
  else if (debug_)
  {
    Message(("Gesamtzahl lokale FCN-Auswertungen: %d", NEWTON.fevs));
    Message(("Gesamtzahl lokale JAC-Auswertungen: %d", NEWTON.jevs));
  }

  return ok;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocDaeInit1	- Lokale DAE-Daten initialisieren (Teil 1)   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten f.  den lokalen DAE-Loeser	     *
 *		n	  (i  ) - Dimension des lokalen DAE-Systems	     *
 *		fcn	  (i  ) - Residuum  des lokalen DAE-Systems	     *
 *		jac	  (i  ) - Tangente  des lokalen DAE-Systems	     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 07-04-97	- written by Peter Ellsiepen		     *
 *		13-08-97	- changed by Peter Ellsiepen		     *
 *		26-08-10	- H.-U.R. Bugfix (MemSet)		     *
 *									     *
 * Remark     : Initialisierung der statischen Daten (unabh. vom Element)    *
 *									     *
\*---------------------------------------------------------------------------*/

void		LocDaeInit1(
PLocDaeData	data,
TCount		n,
FDaeFCN		fcn,
FDaeJAC		jac)
{
  static __thread TBool	first	= TRUE;

  MemSet(data, 0, sizeof(TLocDaeData));		/* Daten loeschen	     */

  data->newton		= &NEWTON;		/* Referenz zu Newton-Daten  */

  /*___ Newton-Parameter definieren, Defaults setzen ________________________*/

  NewtonInit(&NEWTON);
  NEWTON.linpar.matrix	= MT_Dense;		/* vollbesetzte Matrix	     */
  NEWTON.linpar.scale	= FALSE;		/* Keine Skalierung	     */

  NEWTON.fcn		= LocNwtResidual;	/* Funktion	 F(x)	     */
  NEWTON.jac		= LocNwtJacobian;	/* Jacobi-Matrix dF/dx	     */

  NEWTON.reltol		= 1E-8;			/* Relative Toleranz	     */
  NEWTON.abstol		= 1E-8;			/* Absolute Toleranz	     */
  NEWTON.jacthresh	= 5E-2;			/* Schwellwert neues JAC     */

  NEWTON.simplified	= FALSE;		/* Vereinfachtes Newton-V.   */
  NEWTON.steps_max	= 100;			/* Maximalzahl	 Newton-S.   */
  NEWTON.screen		= FALSE;		/* Keine Ausgaben!	     */

  /*___ Dimesnion des DAE-Systems speichern _________________________________*/

  data->vec.n	= n;

  /*___ DAE-System-Funktionszeiger speichern ________________________________*/

  data->fcn.nst = NULL;
  data->fcn.fcn = fcn;
  data->fcn.jac = jac;

  /*___ ROW-Funktionszeiger sind bisher interne Routinen ____________________*/

  data->fcn.rhs = LocRowRHS;
  data->fcn.dft = NULL;

  /*___ Macros definieren ___________________________________________________*/

  if (first)
  {
    MacroSetMode(MM_Linear);

    MacroDefBool(  "lestcon",
		   TXT("Estimate condition number"),
		   FALSE, &NEWTON.linpar.estcon);

    MacroDefBool(  "ldiags",
		   TXT("Use diagonal scaling to reduce condition number"),
		   FALSE, &NEWTON.linpar.scale);

    MacroSetMode(MM_Newton);

    MacroDefDouble("latol",
		   TXT("Absolute tolerance for Newton (residual)"),
		   FALSE, &NEWTON.abstol);

    MacroDefDouble("lrtol",
		   TXT("Relative tolerance for Newton (residual)"),
		   FALSE, &NEWTON.reltol);

    MacroDefBool("lnumtan",
		   TXT("numerical tangent in local Newton"),
		   FALSE, &NEWTON.numloctan);

    MacroDefDouble("lkappa",
		   TXT("Tolerance factor for Newton (should be <1)"),
		   FALSE, &NEWTON.kappa);

    MacroDefDouble("ljacth",
		   TXT("Contraction threshold for new Jacobian " \
			"(->lsimpn)"),
		   FALSE, &NEWTON.jacthresh);

    MacroDefBool(  "lsimp",
		   TXT("Use simplified Newton"),
		   FALSE, &NEWTON.simplified);

    MacroDefInt(   "liter",
		   TXT("Maximum number of Newton iterations"),
		   FALSE, &NEWTON.steps_max);

    MacroSetMode(MM_Default);
    first = FALSE;
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocDaeInit2	- Lokale DAE-Daten initialisieren (Teil 2)   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten f. den	lokalen DAE-Loeser	     *
 *		info	  (i  ) - Info aus dem globalen DAE-Loeser	     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 12-03-97	- written by Peter Ellsiepen		     *
 *		13-08-97	- changed by Peter Ellsiepen		     *
 *									     *
 * Remark     : Initialisierung der element-abhaengigen Daten		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		LocDaeInit2(
PLocDaeData	data,
PInfo		info)
{
  TCount	n;
  TIndex	j;

  /*___ Daten aus dem globalen Loeser uebernehmen ___________________________*/

  data->info	=  info;
  data->type	=  info->data->type;
  data->sca	= &info->data->sca;
  data->rkm	= &info->data->rkm;
  data->row	= &info->data->row;

  /*___ Q-Vektoren (Unbekannte auf Element-Ebene) allokieren ________________*/

  /*
   * N.B.: Es wird nur die TVector-Datenstruktur benutzt, jedoch NICHT
   *	   die entsprechende Speicher-Verwaltung. Die Daten der Vektoren
   *	   werden jeweils je Element in LocDaeConnect "angehaengt".
   */

  n = data->vec.n;

  AllocNew(Q   , TVector, 1);
  AllocNew(Qs  , TVector, 1);
  AllocNew(QTOL, TVector, 1);

  Q->n	  = Q->max_n	= n;
  Qs->n   = Qs->max_n	= n;
  QTOL->n = QTOL->max_n = n;

  if (EULER)
  {
    QPs[0] = VectorNew(n);
    QPs[1] = VectorNew(n);
  }
  else
  {
    for (j=0 ; j<=S ; j++)
    {
      AllocNew(QPs[j], TVector, 1);
      QPs[j]->n = QPs[j]->max_n = n;
    }
  }

  QP  = QPs[0];

  Z    = VectorNew(n);
  G    = VectorNew(n);
  JAC  = MatrixNew(MT_Dense, n, n);
  DFT  = NULL;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocDaeDone	- Lokale DAE-Daten freigeben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten f.  den lokalen DAE-Loeser	     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 03-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		LocDaeDone(
PLocDaeData	data)
{
  TIndex	j;

  Free(Q);
  Free(Qs);
  Free(QTOL);

  if (data->info)			/* LocDaeInit2 aufgerufen?           */
  {
    if (EULER)
    {
      VectorFree(QPs[0]);
      VectorFree(QPs[1]);
    }
    else
    {
      for (j=0 ; j<=S ; j++)
	Free(QPs[j]);
    }
  }

  QP = NULL;

  VectorFree(Z);
  VectorFree(G);
  MatrixFree(JAC);
  VectorFree(DFT);

  NewtonDone(data->newton);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocDaeSave	- System-Zustand in Datei sichern	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 14-08-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		LocDaeSave(
FILE	       *f,
TBool		binary)
{
  return NewtonSave(f, &NEWTON, binary);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocDaeLoad	- System-Zustand aus Datei laden	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *		binary	  (i  ) - Eingabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 14-08-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		LocDaeLoad(
FILE	       *f,
TBool		binary)
{
  return NewtonLoad(f, &NEWTON, binary);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocDaeConnect	- Element-Daten an lokale DAE-Daten koppeln  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten f. den	lokalen DAE-Loeser	     *
 *		info	  (i  ) - Info aus dem globalen DAE-Loeser	     *
 *		elem	  (i  ) - Element				     *
 *		q	  (i  ) - Gauss-Punkt				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 12-03-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		LocDaeConnect(
PLocDaeData	data,
PInfo		info,
PElem		elem,
TIndex		q)
{
  TIndex	j;

  /*___ Daten aus dem globalen Loeser uebernehmen ___________________________*/

  data->info =	info;
  data->type =	info->data->type;
  data->sca  = &info->data->sca;
  data->rkm  = &info->data->rkm;
  data->row  = &info->data->row;

  /*___ Speicher aus den globalen Vektoren hier sichtbar machen _____________*/

  if (EULER)
  {
    Q->ve    = ElemHistOld(elem, q);
    Qs->ve   = ElemHistNew(elem, q);
  }
  else
  {
    Q->ve    = ElemHistOldQ(elem, q   );
    Qs->ve   = ElemHistNewQ(elem, q, S);
    for (j=0 ; j<=S ; j++)
      QPs[j]->ve = ElemHistStage(elem, q, j);
  }

  QTOL->ve   = info->data->vec.qtol->ve + (Q->ve - info->data->vec.q->ve);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocDaeStage	- Stufe des (eingebetteten) RKV berechnen    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i/o) - Daten f. den	lokalen DAE-Loeser	     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 08-03-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		LocDaeStage(
PLocDaeData	data)
{
  DATA = data;				/* Daten fuer LocDaeRHS (ROW)	     */

  switch (data->type)
  {
    case TM_DIRK: return RungeKuttaStage(data);
    case TM_ROW:  return RosenbrockStage(data);
    default:	  Fatal(("Unbekannter Typ des Zeitintegrations-Verfahrens"));
  }

  return FALSE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LocNewtonGetData	- Referenz auf localen Newtonloeser holen    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : void	   - r	     *
 *									     *
 * Return     : TNewtonData		- Referenz auf localen Newtonloeser				     *
 *									     *
 * Revisions  : 10-08-12	- written by Maik Schenke			     *
 *									     *
\*---------------------------------------------------------------------------*/

PNewtonData		LocNewtonGetData(void)
{
  return &NEWTON;
}

/*______________________________ End of File ________________________________*/
