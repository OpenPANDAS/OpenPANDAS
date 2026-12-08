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
 *	Description:	Newton's method and variants (nonlinear solvers)
 *
 *	File name:	$RCSfile: newton.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/newton.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: newton.c,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.8  1999/12/21 12:56:24  ammann
 * Neue Funktionen NewtonSave/NewtonLoad zum Speichern aller Newton-Daten
 *
 * Revision 3.7  1999/02/19 16:58:27  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.6  1998/12/07 13:04:50  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.5  1998/09/04 08:18:58  ellsiepe
 * Version mit gedaempftem Newton ueber Parabel ist buggy, geloescht!
 * (Dies verursachte Fehler bei der Konvergenz des lokalen Newton!)
 *
 * Revision 3.4  1998/08/12 08:51:49  ellsiepe
 * Ab dem 2. Schritt bei wachsendem Res. einfache Version von gedaempftem Newton
 *
 * Revision 3.3  1998/07/21 17:48:42  ellsiepe
 * Neue Methode 'search' im Newton-Verfahren fuer Strahl-Suche (LineSearch)
 *
 * Revision 3.2  1998/06/04 15:10:00  ellsiepe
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
 * Revision 3.0  1997/08/27 16:51:42  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/08/27  16:49:28  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.2  1997/08/14  13:59:20  ellsiepe
 * Schnellere Erkennung von Divergenz (4 statt 5 mal Konv.rate > 0.95)
 *
 * Revision 2.1  1997/05/12  07:40:17  ellsiepe
 * Zu lange Zeilen (>79 Zeichen) korrigiert
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.18  1997/04/01  16:04:48	ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.17  1996/11/15  20:41:30	ellsiepe
 * Ueberarbeitung der printf/scanf-Formate: Benutze Makros PF_../SF_..
 *
 * Revision 1.16  1996/11/11  19:40:18	ellsiepe
 * Korrektur: Fehler-Abfrage von FCN und JAC direkt nach dem Aufruf
 * Neue Info: NI_FcnBreakdown und NI_JacBreakdown
 *
 * Revision 1.15  1996/11/06  15:25:23	ellsiepe
 * 64 Bit: Zeitangaben muessen long sein statt int
 *
 * Revision 1.14  1996/09/25  15:43:05	ellsiepe
 * Explizite Typecasts bei allen Mathe-Funktionen aus math.h
 *
 * Revision 1.13  1996/08/27  10:04:12	ellsiepe
 * Abfrage "Keine Verbesserung moeglich" durch #ifdef NEVER entfernt
 * Ausgabe der Konvergenzrate im E- statt im G-Format
 *
 * Revision 1.12  1996/07/30  17:04:20	ellsiepe
 * Kommentare / TABs
 * Keine globale PARAM-Variable mehr, sondern formaler Parameter in Newton()
 * Macro-Definitionen jetzt im Modul MAIN
 *
 * Revision 1.11  1996/06/11  14:29:36	ellsiepe
 * Strategien bzgl. Residuums-Divergenz und -Reduktion auskommentiert
 *
 * Revision 1.10  1996/06/11  13:45:19	ellsiepe
 * Neue Konvergenzkriterien mit Konvergenzrate nach Hairer
 * Komponentenweise gewichtete Normen mit den komponentenweisen Toleranzen
 * Neuer Parameter 'kappa': Toleranzfaktor gg"u. DAE-Solver-Toleranz
 * Skalierte lineare Systeme nun richtig! (Parameter diag)
 *
 * Revision 1.9  1996/05/10  12:33:17  ellsiepe
 * Neues Flag "min1n": soll immer mind. 1 Newton-Schritt ausgefuehrt
 * werden (auch wenn das Startresiduum klein ist)?
 *
 * Revision 1.8  1996/04/22  10:41:31  ellsiepe
 * Bug in Newton: Permutation 'p' muss static deklariert sein (vereinf. N.!)
 *
 * Revision 1.7  1996/04/17  11:36:03  ellsiepe
 * Pruefung des Anfangs-Residuums NUR mit der absoluten Toleranz
 * relative Toleranz wieder bezogen auf das Anfangs-Residuum
 *
 * Revision 1.6  1996/04/09  14:25:35  ellsiepe
 * Pruefung des Anfangs-Residuums auf Konvergenz
 * relative Toleranz bezogen auf Startwert (nicht mehr Anfangs-Residuum)
 *
 * Revision 1.5  1996/04/04  08:43:41  ellsiepe
 * lint cleanup
 *
 * Revision 1.4  1996/03/28  18:59:17  ellsiepe
 * IBM braucht #include <time.h> fuer CLK_TCK
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  19:33:14  ellsiepe
 * "Taufe"; Ausgaben auf Bildschirm mit OutputXY
 *
 * Revision 1.1  1996/02/15  21:21:15  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: newton.c,v 4.0 1999/12/22 11:37:06 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif


/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/
#include "newton.h"
#include "error.h"
#include "files.h"
#include "macro.h"


#ifdef	USE_CURSES
#include <unistd.h>
#include <limits.h>
#include <time.h>
#include <sys/types.h>
#include <sys/times.h>
#endif

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/
/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NewtonInit	- Initialisierung der Parameter		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten des Newton-Loesers		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/


void		NewtonInit(
PNewtonData	data)
{
  Assert((data != NULL), ("Parameter muessen gegeben sein"));

  /*___ Parameter auf Default-Werte setzen __________________________________*/

  MemSet(data, 0, sizeof(TNewtonData));

  MatrixDefaults(&data->linpar);

  data->lindat.fact  = FALSE;

  data->lindat.scalr = FALSE;
  data->lindat.Sr    = NULL;
  data->lindat.scalc = FALSE;
  data->lindat.Sc    = NULL;

  data->lindat.perm0 = FALSE;
  data->lindat.permr = FALSE;
  data->lindat.Pr    = NULL;
  data->lindat.permc = FALSE;
  data->lindat.Pc    = NULL;

  data->linfac	     = MatrixFactor;
  data->linslv	     = MatrixSolve;

  data->numtan	     = FALSE;
  data->numtaneps    = SQRT(MACHEPS);
  
  data->numloctan    = FALSE;
  data->numloctaneps = SQRT(MACHEPS);

  data->reltol	     = 0.0;
  data->abstol	     = 1E-4;
  data->kappa	     = 1E-1;
  data->jacthresh    = 1E-2;

  data->minonestep   = TRUE;
  data->simplified   = TRUE;
  data->steps_max    = 10;
  data->screen	     = TRUE;

  data->r	     = NULL;
  data->dx	     = NULL;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NewtonDone	- Freigeben von internem Speicher	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten des Newton-Loesers		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NewtonDone(
PNewtonData	data)
{
  Assert((data != NULL), ("Parameter muessen gegeben sein"));

  VectorFree(data->lindat.Sr);
  VectorFree(data->lindat.Sc);
  PermutFree(data->lindat.Pr);
  PermutFree(data->lindat.Pc);
  VectorFree(data->r);
  VectorFree(data->dx);

  data->lindat.fact  = FALSE;
  data->lindat.scalr = FALSE;
  data->lindat.scalc = FALSE;
  data->lindat.perm0 = FALSE;
  data->lindat.permr = FALSE;
  data->lindat.permc = FALSE;
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NewtonSolve	- Newton-Verfahren durchfuehren		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten des Newton-Loesers		     *
 *		user	  (i  ) - Daten des Benutzers, Weitergabe an FCN/JAC *
 *		x	  (i/o) - Startwert und Loesung			     *
 *		scal	  (i  ) - Skalierung Fehlernormen		     *
 *		A	  (i/o) - Jacobimatrix F'(x) = dF/dx		     *
 *		jacok	  (i/o) - Jacobimatrix ok?			     *
 *		eta	  (i/o) - Konvergenzmass vereinfachter Newton	     *
 *		info	  (  o) - Fehlermeldungen			     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *		10-05-98	- P.E.: Diag.skal. verlagert in Modul Matrix *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		NewtonSolve(
PNewtonData	data,
Pointer		user,
PVector		x,
PVector		scal,
PMatrix        *A,
TBool	       *jacok,
TValue	       *eta,
TNewtonInfo    *info)
{
  TBool		ok;				/* Bisher kein Fehler?	     */
  TBool		jacnew;				/* Neue Jacobimatrix benutzt?*/
  TCount	fullsteps;			/* Mind. so viele volle N.s.!*/
  TBool		converged;			/* Verfahren konvergiert?    */
  TMatrixInfo	lininfo;			/* Fehlermeld. des lin. L"os.*/
  TValue	alpha;				/* Schrittweite LineSearch   */
  TValue	rnorm0;				/* Euklidische Norm Startres.*/
  TValue	rnorm2, rnorm2_last;		/* Euklidische Norm Residuum */
  TValue	xnorm2, dnorm2;			/* Euklidische Norm x, dx    */
  TValue	dnormw, dnormw_last;		/* Gewichtete  Norm    dx    */
  TValue		dnormw_save;		/* vorletzter  Schritt	     */
  TValue	theta;				/* Konvergenzrate (Hairer)   */
  TValue	erreduct;			/* Relative Fehlerreduktion  */
  TCount	divcount;			/* Anzahl "falsche" Schritte */
  TCount	steps_ok;			/* Anzahl gueltige  Schritte */
  TIndex	i;				/* Zaehler...		     */
#ifdef	USE_CURSES
  clock_t	runtime;			/* Laufzeit nach ANSI C	     */
  long		hours, minutes, seconds;	/* Fuer Anzeige der CPU-Zeit */
#endif

  /*___ Initialisierungen ___________________________________________________*/

  rnorm0 = rnorm2 = 0.0;

  Assert((x != NULL), ("Anfangswert muss gegeben sein"));
  Assert((A != NULL), ("Jacobimatrix muss definiert sein"));

  *info = NI_Ok;

  divcount    = 0;
  steps_ok    = 0;
  fullsteps   = 0;
  data->steps = 0;

  data->r     = VectorResize(data->r , x->n);
  data->dx    = VectorResize(data->dx, x->n);

  /*___ Pr"ufen des Toleranzfaktors und der Toleranzen ______________________*/

  data->kappa  = MIN(data->kappa , 1.0);
  data->abstol = MAX(data->abstol, MACHEPS);
  data->reltol = MAX(data->reltol, 0.0);

  /*___ Toleranz-Skalierung fuer Fehlernorm mit Toleranzfaktor kappa ________*/

  VectorSMlt(data->kappa, scal);

  /*___ Setzen der Anfangswerte fuer die Konvergenzma"se ____________________*/

  theta = FABS(data->jacthresh);
   *eta = POW(MAX(*eta, MACHEPS), 0.8);

  /*___ Setzen der Anfangswerte fuer die Update-Normen ______________________*/

  dnormw_last = 0.0;
  dnormw      = 0.0;

  /*___ Berechnung des Start-Residuums F(x_0) _______________________________*/

  if (!data->screen && debug_ > 0)
    Message((":::::: Start lokales Newton-Verfahren :::::"));

  data->fevs++;
  if (data->screen) OutputXY(X_COUNTS, Y_FCNEVS, ("%11d", data->fevs));
  ok = data->fcn(user, x, &data->r);

  if (!ok)
  {
   *info = NI_FcnBreakdown;
    converged = FALSE;
  }
  else
  {
    rnorm0 = rnorm2 = VectorNorm2(data->r);
    if (data->screen)
    {
      Message(("Residuumsnorm   ||r||_2 = " PF_V, rnorm2));
      OutputXY(X_VALUES, Y_RESIDUAL, ("%15.8E", rnorm2));
    }
    else if (debug_ > 0)
      Message(("Residuumsnorm   ||r||_2 = " PF_V, rnorm2));

    /*___ Iteration bis Toleranz oder maximale Schrittzahl erreicht _________*/

    /*
     * Abbruch-Kriterien:
     *
     * a.) maximale Schrittzahl erreicht
     *
     * ODER
     *
     * b.) Residuum erf"ullt Toleranz:
     *	   i.)	Vor der ersten Iteration (falls data->minonestep = FALSE):
     *		||residual|| <= abstol
     *
     *	   ii.) Nach jeder Iteration:
     *		||residual|| <= reltol * ||initial residual|| + abstol
     *
     *	   UND
     *
     *	   Update erf"ullt Abbruchkriterium (nach Hairer, siehe HW, S. 130):
     *
     *		eta * ||\Delta x||_s <= 1.0
     *
     *	   mit der Toleranz-gewichteten Norm ||.||_s
     *
     */

    if (data->minonestep)			/* immer mindestens 1 Schr.? */
      converged = FALSE;
    else
      converged = (rnorm2 <= data->abstol);	/* nein: Startresid. pruefen */
  }

  while (ok && !errbrk_ && !converged && (data->steps < data->steps_max))
  {
    /*___ Beginn eines Schrittes ____________________________________________*/

#ifdef	USE_CURSES				/* Ausgabe der CPU-Zeit      */
    if (data->screen)
    {
      runtime  = clock();
      seconds  = runtime / CLOCKS_PER_SEC;
      hours    = seconds / 3600;
      seconds -= hours	 * 3600;
      minutes  = seconds /   60;
      seconds -= minutes *   60;
      OutputXY(X_STATUS, Y_CPUTIME, ("%02ld:%02ld:%02ld",
				     hours, minutes, seconds));
    }
#endif

    data->steps++;
    if (data->screen)
    {
      Message(("---------- Newton-Schritt Nr. %2d ----------", data->steps));
      OutputXY(X_COUNTS, Y_NEWTON, ("%11d", data->steps));
      ErrorLogFlush();
    }
    else if (debug_ > 0)
      Message(("...... Lokaler Newton-Schritt Nr. %2d ......", data->steps));

    /*___ Berechnung der Ableitung (Jacobi-Matrix F'(x_n)) __________________*/

    jacnew = (!data->simplified || !(*jacok) || *A == NULL || fullsteps);
    if (jacnew)
    {
      /*___ Auswertung von A := F'(x_n) _____________________________________*/

      data->jevs++;
      if (data->screen) OutputXY(X_COUNTS, Y_JACEVS, ("%11d", data->jevs));
      ok     = data->jac(user, x, A);
      *jacok = ok;

      if (!ok)					/* Fehler bei JAC? Abbruch!  */
      {
       *info = NI_JacBreakdown;
        break;
      }


      if (fullsteps)
        fullsteps--;				/* Voller Schritt gerechnet! */

      /*___ Faktorisierung der Matrix bzw. Vorkonditionierung _______________*/
      

        ok = ok && data->linfac(&data->linpar, &data->lindat, A);
    }

    /*___ LGS loesen: A*dx=r ________________________________________________*/

      ok = ok && data->linslv(&data->linpar, &data->lindat,
                              *A,     data->r, &data->dx, &lininfo);

    /*___ Pr"ufe auf Konvergenz im linearen L"oser __________________________*/

    if (!ok)
    {
      if (lininfo == MI_TooManySteps)
        *info = NI_LinTooManySteps;		/* Zu viele Schritte!	     */
      else
        *info = NI_LinBreakdown;		/* Sonstiger Fehler	     */

      break;
    }

    /*___ Pr"ufe, ob der Update gegen"uber der L"osung zu klein ist _________*/

    dnorm2 = VectorNorm2(data->dx);
    xnorm2 = VectorNorm2(x);

#ifdef	NEVER

    if (dnorm2 <= 10.0*MACHEPS * xnorm2)
    {
      *info = NI_TooSmallTolerance;		/* Verbesserung unm"oglich!  */
      break;
    }

#endif

    /*___ Berechnung der gewichteten Norm des Updates dx_n __________________*/

    dnormw_save = dnormw_last;
    dnormw_last = dnormw;
    dnormw = VectorNorm2S(data->dx, scal, 0.0);

    if (data->screen || debug_ > 0)
    {
      Message(("Updatenorm     ||dx||_2 = " PF_V, dnorm2));
      Message(("tol.-gew. Norm ||dx||_w = " PF_V, dnormw));
    }

    /*___ Strahlsuche aufrufen, wenn vorhanden (LineSearch) _________________*/

    if (data->search != NULL)
    {
      ok = data->search(user, x, data->dx, &alpha);
      Message(("Strahlensuche Schrittweite  alpha = ", alpha));
      if (!ok)
      {
       *info = NI_FcnBreakdown;
        break;
      }
    }
    else
      alpha = 1.0;

    /*___ Update der momentanen Iterierten x_{n+1} = x_n - alpha * dx_n _____*/

    x = VectorAddS(x, -alpha, data->dx, x);
    steps_ok++;

    /*___ Berechnung des neuen Residuums F(x_{n+1}) _________________________*/

    data->fevs++;
    if (data->screen) OutputXY(X_COUNTS, Y_FCNEVS, ("%11d", data->fevs));
    ok = data->fcn(user, x, &data->r);

    if (!ok)
    {
     *info = NI_FcnBreakdown;
      break;
    }

    rnorm2_last = rnorm2;
    rnorm2 = VectorNorm2(data->r);
    if (data->screen)
    {
      Message(("Residuumsnorm   ||r||_2 = " PF_V, rnorm2));
      OutputXY(X_VALUES, Y_RESIDUAL, ("%15.8E", rnorm2));
    }
    else if (debug_ > 0)
      Message(("Residuumsnorm   ||r||_2 = " PF_V, rnorm2));

#ifdef	CHECK_RESIDUAL_DIVERGENCE

    /*
     * Dies scheint eine nicht besonders geeignete Strategie zu sein,
     * da dann sehr oft UNNOETIG eine neue Jacobi-Matrix berechnet wird.
     *
     */

    /*___ Pr"ufe, ob Residuum w"achst _______________________________________*/

    if (rnorm2 >= rnorm2_last)
    {
      if (jacnew)				/* Schon neues F' benutzt?   */
      {
        divcount++;
        if (divcount >= 4)			/* Mehr als 4 mal in Folge?  */
        {
          *info = NI_DivergenceResidual;	/* Dann ist alles zu spaet!  */
          break;
        }
      }
      else
      {
        Message(("Residuum waechst ==> berechne neue Jacobimatrix"));
        *jacok = FALSE;				/* Sonst nochmal mit neuem F'*/
        x = VectorAdd(x, data->dx, x);		/* ... und alter Loesung     */
        dnormw	    = dnormw_last;		/* ... und alten Normen,     */
        dnormw_last = dnormw_save;
        steps_ok--;				/* ... Schritt nicht zaehlen */
        fullsteps   = 3;			/* ... mind. 3 echte Schritte*/
        continue;
      }
    }

#endif	/* CHECK_RESIDUAL_DIVERGENCE */

    /*___ Relative Residuumsreduktion berechnen, evtl. neues F'(x) __________*/

    if (rnorm2_last > MACHEPS)
    {
      erreduct = (rnorm2_last - rnorm2) / rnorm2_last;
      if (data->screen || debug_ > 0)
        Message(("Rel. Residuums-Reduktion: " PF_V, erreduct));

#ifdef	CHECK_RESIDUAL_REDUCTION

      /*
       * Dies scheint auch eine nicht besonders geeignete Strategie zu sein,
       * da dann sehr oft UNNOETIG eine neue Jacobi-Matrix berechnet wird.
       *
       */

      if (erreduct < 0.1)			/* Weniger als 10% besser?   */
      {
        *jacok = FALSE;				/* Dann neue Jacobi-Matrix!  */
        Message(("Resid.red. < 10%% ==> berechne neue Jacobimatrix"));
      }

#endif	/* CHECK_RESIDUAL_REDUCTION */

    }
    else
      erreduct = 1.0;

    /*___ Konvergenzrate nach Hairer berechnen ______________________________*/

    if (steps_ok >= 2)				/* mindestens 2 Schritte?    */
    {
      if (data->simplified)
        theta = dnormw / dnormw_last;
      else
      {
        theta = dnormw / (dnormw_last * dnormw_last);
        if (theta > 1.0)
        {
          theta = dnormw / dnormw_last;
          if (data->screen)
            Message(("Konvergenzordnung 2 nicht erreicht"));
        }
      }

      if (data->screen)
      {
        Message(("Laufende  Konvergenzrate: " PF_V, theta));
        OutputXY(X_VALUES, Y_CONVRATE, ("%15.8E", theta));
      }
      else if (debug_ > 0)
        Message(("Laufende  Konvergenzrate: " PF_V, theta));

      theta = dnormw / dnormw_last;		/* Konvergenzrate Ordnung 1  */

      if (theta < 1.0-MACHEPS)			/* Konvergenzrate < 1.0?     */
      {
        if (theta > data->jacthresh)		/* Konvergenzrate > Schwelle?*/
            *jacok = FALSE;			/* Dann neue Jacobimatrix!   */

        *eta = theta / (1.0 - theta);		/* Vorfaktor Fehlermass      */
      }

      if (theta > 0.95)				/* Konvergenzrate schlecht?  */
      {
        if (erreduct < 0.5)			/* Residuumsred. auch mies?  */
        {
          if (jacnew)
          {
            divcount++;
            if (divcount >= 4)			/* Mehr als 4 mal in Folge?  */
            {
              *info = NI_DivergenceUpdate;	/* Abbruch wegen Divergenz   */
              break;
            }
          }
          else
          {
            Message(("Konvergenzrate > 1 ==> berechne neue Jacobimatrix"));
            *jacok = FALSE;			/* Sonst nochmal mit neuem F'*/
            x = VectorAdd(x, data->dx, x);	/* ... und alter Loesung     */
            dnormw	= dnormw_last;		/* ... und alten Normen,     */
            dnormw_last = dnormw_save;
            steps_ok--;				/* ... Schritt nicht zaehlen */
            fullsteps	= 3;			/* ... mind. 3 echte Schritte*/
            continue;
          }
        }
      }
    }

    converged = ((*eta) * dnormw <= 1.0);

    if (data->screen || debug_ > 0)
    {
      Message(("Laufendes Konvergenzmass: " PF_V, *eta));
      Message(("Laufendes Konv.kriterium: %s" , converged ? "ja" : "nein"));
    }

    /*___ Pr"ufe auf Konvergenz im Residuum, evtl. Warnung __________________*/

    if (!converged)
      converged = (rnorm2 <= data->abstol);	/* absolute Toleranz reicht! */

    if (converged)
    {
      converged = (rnorm2 <= data->reltol * rnorm0 + data->abstol);
      if (data->screen)
	Message(("Residuums-Konv.kriterium: %s" , converged ? "ja" : "nein"));
    }
  }

  /*___ Abbruch und Schrittzahl pr"ufen _____________________________________*/

  if (!converged && errbrk_)
    *info = NI_UserBreak;

  if (!converged && (data->steps >= data->steps_max))
    *info = NI_TooManySteps;

  /*___ Toleranz-Skalierung mit kappa rueckgaengig machen ___________________*/

  VectorSMlt(1.0 / data->kappa, scal);

  /*___ Alles klar, falls kein Fehler UND Konvergenz ________________________*/

  if (!data->screen && debug_ > 0)
    Message((":::::: Ende lokales Newton-Verfahren ::::::"));


  return ok && converged;
}



/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NewtonPrint	- Fehlermeldung ausgeben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : data	  (i  ) - Daten des Newton-Loesers		     *
 *		info	  (i  ) - Fehlermeldungen			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 06-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		NewtonPrint(
PNewtonData	data,
TNewtonInfo	info)
{
  //TODO: Rueckgabewerte fuer do-steps


  if (!data->screen)
    return;

  switch(info)
  {
    case NI_TooManySteps:
      Error(("Maximale Schrittzahl %d ueberschritten", data->steps_max));
    break;

    case NI_TooSmallTolerance:
      Error(("Keine Verbesserung moeglich, Toleranz zu klein"));
    break;

    case NI_DivergenceResidual:
      Error(("Residuum waechst ==> Divergenz"));
    break;

    case NI_DivergenceUpdate:
      Error(("Konvergenzrate > 1 ==> Divergenz"));
    break;

    case NI_FcnBreakdown:
      Error(("Fehler in der Residuums-Auswertung"));
    break;

    case NI_JacBreakdown:
      Error(("Fehler in der Tangenten-Auswertung"));
    break;

    case NI_LinTooManySteps:
      Error(("Maximale Iterationszahl im lin. Loeser ueberschritten"));
    break;

    case NI_LinBreakdown:
      Error(("Fataler Fehler im linearen Loeser"));
    break;

    default:
    case NI_Ok:
    break;
  }
}



/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NewtonSave	- System-Zustand in Datei sichern	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		data	  (i  ) - Daten des Newton-Loesers		     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 17-12-99	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		NewtonSave(
FILE	       *f,
PNewtonData	data,
TBool		binary)
{
  TBool		ok;
  TIndex	matrix, precond, solver;

  matrix  = (TIndex)data->linpar.matrix;
  precond = (TIndex)data->linpar.precond;
  solver  = (TIndex)data->linpar.solver;

  ok = FileSaveIndex(f, &matrix,		1,		binary)
    && FileSaveBool (f, &data->linpar.estcon,	1,		binary)
    && FileSaveBool (f, &data->linpar.scale,	1,		binary)

#ifdef	MA_USE_SPARSKIT
    && FileSaveValue(f, &data->linpar.reltol,	1,		binary)
    && FileSaveValue(f, &data->linpar.abstol,	1,		binary)
    && FileSaveCount(f, &data->linpar.steps_max,1,		binary)
    && FileSaveIndex(f, &precond,		1,		binary)
    && FileSaveIndex(f, &solver,		1,		binary)
    && FileSaveCount(f, &data->linpar.krylov,	1,		binary)

    && FileSaveValue(f, &data->linpar.fillin,	1,		binary)
    && FileSaveValue(f, &data->linpar.droptol,	1,		binary)
    && FileSaveValue(f, &data->linpar.permtol,	1,		binary)

    && FileSaveBool (f, &data->linpar.preauto,	1,		binary)
    && FileSaveCount(f, &data->linpar.premin,	1,		binary)
    && FileSaveCount(f, &data->linpar.premax,	1,		binary)
#endif




    /*
     * Die Faktorisierungs-Daten (TFactorData) werden NICHT gespeichert,
     * da diese bei jedem Loesen des LGS neu berechnet werden.
     */

    && FileSaveValue(f, &data->reltol,		1,		binary)
    && FileSaveValue(f, &data->abstol,		1,		binary)
    && FileSaveValue(f, &data->kappa,		1,		binary)
    && FileSaveValue(f, &data->jacthresh,	1,		binary)

    && FileSaveBool (f, &data->minonestep,	1,		binary)
    && FileSaveBool (f, &data->simplified,	1,		binary)
    && FileSaveCount(f, &data->steps_max,	1,		binary)
    && FileSaveBool (f, &data->screen,		1,		binary)

    && FileSaveCount(f, &data->steps,		1,		binary)
    && FileSaveCount(f, &data->fevs,		1,		binary)
    && FileSaveCount(f, &data->jevs,		1,		binary);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : NewtonLoad	- System-Zustand aus Datei laden	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *		data	  (i  ) - Daten des Newton-Loesers		     *
 *		binary	  (i  ) - Eingabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 17-12-99	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		NewtonLoad(
FILE	       *f,
PNewtonData	data,
TBool		binary)
{
  TBool		ok;
  TIndex	matrix, precond, solver;

  ok = FileLoadIndex(f, &matrix,		1,		binary)
    && FileLoadBool (f, &data->linpar.estcon,	1,		binary)
    && FileLoadBool (f, &data->linpar.scale,	1,		binary)

#ifdef	MA_USE_SPARSKIT
    && FileLoadValue(f, &data->linpar.reltol,	1,		binary)
    && FileLoadValue(f, &data->linpar.abstol,	1,		binary)
    && FileLoadCount(f, &data->linpar.steps_max,1,		binary)
    && FileLoadIndex(f, &precond,		1,		binary)
    && FileLoadIndex(f, &solver,		1,		binary)
    && FileLoadCount(f, &data->linpar.krylov,	1,		binary)

    && FileLoadValue(f, &data->linpar.fillin,	1,		binary)
    && FileLoadValue(f, &data->linpar.droptol,	1,		binary)
    && FileLoadValue(f, &data->linpar.permtol,	1,		binary)

    && FileLoadBool (f, &data->linpar.preauto,	1,		binary)
    && FileLoadCount(f, &data->linpar.premin,	1,		binary)
    && FileLoadCount(f, &data->linpar.premax,	1,		binary)
#endif

    && FileLoadValue(f, &data->reltol,		1,		binary)
    && FileLoadValue(f, &data->abstol,		1,		binary)
    && FileLoadValue(f, &data->kappa,		1,		binary)
    && FileLoadValue(f, &data->jacthresh,	1,		binary)

    && FileLoadBool (f, &data->minonestep,	1,		binary)
    && FileLoadBool (f, &data->simplified,	1,		binary)
    && FileLoadCount(f, &data->steps_max,	1,		binary)
    && FileLoadBool (f, &data->screen,		1,		binary)

    && FileLoadCount(f, &data->steps,		1,		binary)
    && FileLoadCount(f, &data->fevs,		1,		binary)
    && FileLoadCount(f, &data->jevs,		1,		binary);

  if (ok)
  {
    data->linpar.matrix  = (TMatrixType)matrix;
    data->linpar.precond = (TPrecond)precond;
    data->linpar.solver  = (TSolver)solver;
  }

  return ok;
}

/*______________________________ End of File ________________________________*/
