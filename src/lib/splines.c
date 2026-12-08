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
 *	Module:		Splines
 *	Description:	Spline curves
 *
 *	File name:	$RCSfile: splines.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/splines.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: splines.c,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.9  1999/10/28 11:26:32  ammann
 * Bug bei 'Status laden' unter Linux behoben
 *
 * Revision 3.8  1999/05/11 08:31:56  ammann
 * Sonderfaelle in CircleCalc3 fuer Kreissegmente bei 3 Makroknoten eingebaut
 * (Anfangs- und Endknoten mit gleichen x- oder y-Koordinaten)
 *
 * Revision 3.7  1999/03/01 21:47:30  ellsiepe
 * Bug bei der Parametrisierung des Kreises (3 Randpunkte) behoben
 *
 * Revision 3.6  1999/02/27 20:27:29  ellsiepe
 * - Ueberarbeitung der Macro-Texte
 * - Durch 3 Randpunkte wird immer ein Kreis gelegt (sin/cos-Darstellung)
 *
 * Revision 3.5  1999/02/19 16:58:30  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.4  1998/12/07 13:04:51  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.3  1998/12/01 19:27:41  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.2  1998/09/14 18:45:57  ellsiepe
 * Bearbeitung von GCC-Warnungen
 *
 * Revision 3.1  1997/10/06 16:16:11  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:15:32  ellsiepe
 * SplineEval: Speicher fuer Parameterwerte nicht dynamisch wg. Performance
 *
 * Revision 3.0  1997/08/27 16:51:45  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/27  16:49:30  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.1  1997/06/15  16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.0  1997/04/09 11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.5  1997/04/01  15:12:30  ellsiepe
 * Groessere Toleranz bei Nullstellensuche (100*FLT_EPSILON)
 * Suche von Startwerten notfalls im ganzen Intervall [0,1] (SplineProject)
 *
 * Revision 1.4  1996/09/25  15:43:05  ellsiepe
 * Explizite Typecasts bei allen Mathe-Funktionen aus math.h
 *
 * Revision 1.3  1996/07/30  16:06:26  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.2  1996/05/13  17:52:01  ellsiepe
 * Bugfixes in Funktion SplineProject, Abfangen der Sonderfaelle
 * neue Funktion SplineDoFree
 *
 * Revision 1.1  1996/05/12  12:30:56  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: splines.c,v 4.0 1999/12/22 11:37:06 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "splines.h"				/* prototyping		     */
#include "error.h"
#include "files.h"
#include "memory.h"
#include "text.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#ifdef	AIX

#define TSPSP	tspsp
#define TSVAL2	tsval2

#else

#define TSPSP	tspsp_
#define TSVAL2	tsval2_

#endif

#define REALEPS 100.0*FLT_EPSILON

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

STATIC(	TValue,	ChkAsinAcos,   (TValue		arg));
STATIC(	TBool,	CircleCalc3,   (PSpline		s));
STATIC(	TBool,	CircleEval3,   (PSpline		s,
				integer		iflag,
				integer		ne,
				real		te[],
				real		xe[],
				real		ye[]));

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		ChkAsinAcos: Argument von arcsin/arccos auf [-1,1] pruefen   *
\*---------------------------------------------------------------------------*/
static	TValue	ChkAsinAcos(
TValue		arg)
{
  if (FABS(arg-1.0) < REALEPS) arg =  1.0;	/* begrenzen auf REAL-Zahlen */
  if (FABS(arg+1.0) < REALEPS) arg = -1.0;

  if (arg < -1.0)				/* pruefen untere Grenze -1  */
  {
    Warning((TXT("ChkAsinAcos: argument of asin/acos < -1, set to -1")));
    arg = -1.0;
  }

  if (arg > 1.0)				/* pruefen obere  Grenze +1  */
  {
    Warning((TXT("ChkAsinAcos: argument of asin/acos > +1, set to +1")));
    arg = 1.0;
  }

  return arg;
}

/*---------------------------------------------------------------------------*\
 *		CircleCalc3: Kreis durch 3 Punkte legen		   	     *
\*---------------------------------------------------------------------------*/
static	TBool	CircleCalc3(
PSpline		s)
{
  TValue	x1, y1, x2, y2, x3, y3, m, n, q, x0, y0, r, a, b, c, d;
  TValue	t1, t2, t4, t5, t6, t7, t8, t9, t11, t12, t14, t15, t17, t19;
  TValue	t20, t27, t30, t33, t34, t41, t55;

  /*___ Berechnung der Kreis-Koeffizienten __________________________________*/

  /*
   * Vgl. Bronstein/Semendjajew S. 175, Teil III, I.A.3 "Der Kreis"
   *
   * Kreisgleichung: x^2 + y^2 + 2mx + 2ny + q = 0
   * Koeffizienten:  m,n,q
   * Bedingung:      q < m^2 + n^2 (sonst: kein Kreis)
   * Radius:         r = sqrt(m^2 + n^2 - q)
   * Mittelpunkt:    x0 = -m, y0 = -n
   */

  x1 = s->x[0]; y1 = s->y[0];
  x2 = s->x[1]; y2 = s->y[1];
  x3 = s->x[2]; y3 = s->y[2];

  /*
   * Etwas ueberarbeiteter Maple-Code, Ergebnis der folgenden Befehle:
   *
   * f  := (x,y) -> x**2 + y**2 + 2*m*x + 2*n*y + q;
   * E1 := f(x1,y1)=0;
   * E2 := f(x2,y2)=0;
   * E3 := f(x3,y3)=0;
   * SOL := solve({E1,E2,E3},{m,n,q});
   * assign(SOL);
   */
  t1 = x3*x3;
  t2 = y1*t1;
  t4 = y2*y2;
  t5 = t4*y1;
  t6 = y1*y1;
  t7 = y2*t6;
  t8 = y3*t6;
  t9 = x2*x2;
  t11 = x1*x1;
  t12 = t11*y2;
  t14 = y3*y3;
  t15 = t14*y1;
  t17 = y1*t9;
  t19 = t2-y2*t1-t5+t7-t8+t9*y3+t12-t11*y3+t15+y3*t4-t17-t14*y2;
  t20 = x1*y3;
  t27 = -t20+x1*y2+y1*x3-y1*x2+x2*y3-y2*x3;
  if (t27 == 0.0)
  {
    Fatal((TXT("CircleCalc3: given points don't lie on a circle")));
  }
  t27 = 1.0/t27;
  t30 = t11*x2;
  t33 = x1*t1;
  t34 = x1*t14;
  t41 = t11*x3-t30+t6*x3-t6*x2-t33-t34+x1*t9+x1*t4-t9*x3-t4*x3+x2*t1+x2*t14;
  t55 = -t30*y3+t12*x3-t33*y2+t2*x2-t34*y2+t15*x2-t8*x2+t20*t9+t20*t4-t17*x3
	-t5*x3+t7*x3;
  m = -t19*t27/2.0;
  n = -t41*t27/2.0;
  q = t55*t27;

  if (q >= SQR(m)+SQR(n))
  {
    Fatal((TXT("CircleCalc3: given points don't lie on a circle")));
  }

  /*___ Berechne die Koeffizienten fuer die Parameter-Darstellung ___________*/

  x0 = -m;					/* x0: Mittelpunkt x	     */
  y0 = -n;					/* y0: Mittelpunkt y	     */
  r  = SQRT(SQR(m)+SQR(n) - q);			/* r : Radius		     */

  if (FABS(x0) < REALEPS) x0 = ZERO;		/* begrenze auf REAL-Zahlen  */
  if (FABS(y0) < REALEPS) y0 = ZERO;
  if (FABS(r ) < REALEPS) r  = ZERO;

  /*
   * Parameter-Darstellung:
   *
   * x(t) = x0 + r*sin(a*t+b)
   * y(t) = y0 + r*cos(c*t+d)
   *
   * Normierung:
   *
   * x(0) = x1  -->  x0+r*sin(  b) = x1  -->  b = arcsin((x1-x0)/r)
   * x(1) = x3  -->  x0+r*sin(a+b) = x3  -->  a = arcsin((x3-x0)/r) - b
   *
   * y(0) = y1  -->  y0+r*cos(  d) = y1  -->  d = arccos((y1-y0)/r)
   * y(1) = y3  -->  y0+r*cos(c+d) = y3  -->  c = arccos((y3-y0)/r) - d
   */

  b = ASIN(ChkAsinAcos((x1-x0)/r));
  a = ASIN(ChkAsinAcos((x3-x0)/r)) - b;
  if (FABS(a) < REALEPS)
  {
    /*
     * a=0? Dann mit dem mittleren Punkt fuer t=1/2 anpassen
     * x(1/2) = x2
     * --> x0+r*sin(1/2*a+b) = x2  -->  a = 2*(arcsin((x2-x0)/r) - b)
     */
     a = 2.0*(ASIN(ChkAsinAcos((x2-x0)/r)) - b);
  }
  
  d = ACOS(ChkAsinAcos((y1-y0)/r));
  c = ACOS(ChkAsinAcos((y3-y0)/r)) - d;
  if (FABS(c) < REALEPS)
  {
    /*
     * c=0? Dann mit dem mittleren Punkt fuer t=1/2 anpassen
     * y(1/2) = y2
     * --> y0+r*sin(1/2*c+d) = y2  -->  c = 2*(arcsin((y2-y0)/r) - d)
     */
     c = 2.0*(ASIN(ChkAsinAcos((y2-y0)/r)) - d);
  }

  if (FABS(a ) < REALEPS) a  = ZERO;		/* begrenze auf REAL-Zahlen  */
  if (FABS(b ) < REALEPS) b  = ZERO;
  if (FABS(c ) < REALEPS) c  = ZERO;
  if (FABS(d ) < REALEPS) d  = ZERO;
  
  if (a == ZERO)
    Warning((TXT("CircleCalc3: a=0 ==> no variation in x direction")));
  if (c == ZERO)
    Warning((TXT("CircleCalc3: c=0 ==> no variation in y direction")));

  /*___ Verwende die Arrays xp/yp/t zur Speicherung der Koeffizienten _______*/

  s->xp[0] = x0;
  s->xp[1] = y0;
  s->xp[2] = r;
  s->yp[0] = a;
  s->yp[1] = b;
  s->yp[2] = c;
  s->t [0] = d;

  Message((TXT("CircleCalc3: x0=%11.4e,y0=%11.4e,r=%11.4e"), x0, y0, r));
  Message((TXT("CircleCalc3: a =%11.4e,b =%11.4e"), a, b));
  Message((TXT("CircleCalc3: c =%11.4e,d =%11.4e"), c, d));

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		CircleEval3: Kreis-Auswertung (t-Werte im Intervall [0,1])   *
\*---------------------------------------------------------------------------*/
static	TBool	CircleEval3(
PSpline		s,
integer		iflag,				/* Auswertung F-Wert/Abl.   i*/
integer		ne,				/* Anzahl Auswertungspunkte i*/
real		te[],				/* Parameterwerte	    i*/
real		xe[],				/* x-Koordinaten	    o*/
real		ye[])				/* y-Koordinaten	    o*/
{
  TBool		ok;
  TIndex	i;
  real		t;
  TValue	x0, y0, r, a, b, c, d;

  x0 = s->xp[0];				/* Hole die Koeffizienten    */
  y0 = s->xp[1];
  r  = s->xp[2];
  a  = s->yp[0];
  b  = s->yp[1];
  c  = s->yp[2];
  d  = s->t [0];

  switch (iflag)
  {
    case 0:					/* Auswertung Kurvenpunkt    */
      for (i=0 ; i<ne ; i++)
      {
	t  = te[i];
	xe[i] = x0 + r * SIN(a*t+b);
	ye[i] = y0 + r * COS(c*t+d);
      }
      ok = TRUE;
    break;

    case 1:					/* Auswertung Ableitung      */
      for (i=0 ; i<ne ; i++)
      {
	t = te[i];
	xe[i] =  a * r * COS(a*t+b);
	ye[i] = -c * r * SIN(c*t+d);
      }
      ok = TRUE;
    break;

    default:
      Error((TXT("CircleEval3: unknown iflag=%d"), iflag));
      ok = FALSE;
    break;
  }

  return ok;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		SplineResize: Spline anlegen/vergroessern		     *
\*---------------------------------------------------------------------------*/
PSpline		SplineResize(
PSpline		s,
integer		n)
{
  if (s == NULL)
  {
    AllocNew(s	       , TSpline, 1);

	     s->n      = n;

    AllocNew(s->x      , real	, n);
    AllocNew(s->y      , real	, n);
    AllocNew(s->t      , real	, n);
    AllocNew(s->xp     , real	, n);
    AllocNew(s->yp     , real	, n);
    AllocNew(s->sigma  , real	, n-1);

	     s->ncd    = 1;
	     s->iendc  = 0;
	     s->per    = FALSE;
	     s->unifrm = TRUE;

	     s->sigma[0] = 1.0;
  }
  else
  {
	     s->n      = n;

    Allocate(s->x      , real	, n);
    Allocate(s->y      , real	, n);
    Allocate(s->t      , real	, n);
    Allocate(s->xp     , real	, n);
    Allocate(s->yp     , real	, n);
    Allocate(s->sigma  , real	, n-1);
  }

  return s;
}

/*---------------------------------------------------------------------------*\
 *		SplineDoFree: Spline freigeben				     *
\*---------------------------------------------------------------------------*/
void		SplineDoFree(
PSpline		s)
{
  if (s != NULL)
  {
    Free(s->x	 );
    Free(s->y	 );
    Free(s->t	 );
    Free(s->xp	 );
    Free(s->yp	 );
    Free(s->sigma);
    Free(s);
  }
}

/*---------------------------------------------------------------------------*\
 *		SplineCalc: Spline berechnen				     *
\*---------------------------------------------------------------------------*/
TBool		SplineCalc(
PSpline		s)
{
  integer	nd = 2;
  integer	lwk;
  real	       *wk;
  integer	ier;

  Assert((s != NULL), (TXT("SplineCalc: spline must be defined")));

  /*___ Spezialfaelle extra behandeln _______________________________________*/

  if (s->n == 3)
    return CircleCalc3(s);	/* Kreisbogen aus 3 Punkten berechnen        */

  /*___ Bestimmung der Groesse des Workspace (siehe TSPSP) __________________*/

  if (s->ncd == 1)
    lwk = 0;
  else if (s->unifrm)
  {
    if (s->per)
      lwk = 2 * s->n - 2;
    else
      lwk =	s->n - 1;
  }
  else
  {
    if (s->per)
      lwk = (nd+2) * (s->n - 1);
    else
      lwk = (nd+1) * (s->n - 1);
  }

  /*___ Speicher fuer den Workspace _________________________________________*/

  if (lwk > 0)
  {
    AllocNew(wk, real, lwk);
  }
  else
  {
    wk = NULL;
  }

  /*___ Aufruf der Spline-Berechnung aus TSPACK _____________________________*/

  TSPSP(&s->n, &nd, s->x, s->y, NULL, &s->ncd, &s->iendc, &s->per, &s->unifrm,
	&lwk, wk, s->t, s->xp, s->yp, NULL, s->sigma, &ier);

  /*___ Freigeben des Workspace _____________________________________________*/

  if (lwk > 0)
    Free(wk);

  /*___ Fehlerabfrage und raus ______________________________________________*/

  if (ier != 0)
  {
    Error((TXT("SplineCalc: error in spline calculation TSPSP: %d"), ier));
    return FALSE;
  }
  else
    return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		SplineEval: Spline auswerten (t-Werte im Intervall [0,1])    *
\*---------------------------------------------------------------------------*/
TBool		SplineEval(
PSpline		s,
integer		iflag,				/* Auswertung F-Wert/Abl.   i*/
integer		ne,				/* Anzahl Auswertungspunkte i*/
real		te[],				/* Parameterwerte	    i*/
real		xe[],				/* x-Koordinaten	    o*/
real		ye[])				/* y-Koordinaten	    o*/
{
  integer	ier;
  real	       *se;
  real		se_mem[20];
  TIndex	i;

  Assert((s != NULL), (TXT("SplineEval: spline must be defined")));

  /*___ Spezialfaelle extra behandeln _______________________________________*/

  if (s->n == 3)
    return CircleEval3(s, iflag, ne, te, xe, ye);

  /*___ Vorskalieren der Parameterwerte von [0,1] -> [t_0,t_{n-1}] __________*/

  if (ne >= 20)
  {
    AllocNew(se, real, ne);
  }
  else
  {
    se = se_mem;
  }

  for (i=0 ; i<ne ; i++)
  {
    if	    (FABS(te[i] - 1.0) < REALEPS)
      se[i] =  s->t[s->n-1];
    else if (FABS(te[i]      ) < REALEPS)
      se[i] =  s->t[0];
    else
      se[i] = (s->t[s->n-1] - s->t[0]) * te[i] + s->t[0];
  }

  /*___ Auswerten des Splines mit TSPACK-Routine TSVAL2 _____________________*/

  TSVAL2(&s->n, s->t, s->x, s->y, s->xp, s->yp, s->sigma, &iflag,
	 &ne, se, xe, ye, &ier);

  /*___ Freigeben der vorskalierten Parameterwerte __________________________*/

  if (ne >= 20)
    Free(se);

  /*___ Fehlerabfrage und raus ______________________________________________*/

  if (ier != 0)
  {
    if (ier < 0)
    {
      Error((TXT("SplineEval: error in spline evaluation TSVAL2: %d"), ier));
      return FALSE;
    }
    else
    {
      Error((TXT("SplineEval: parameter outside [T(1),T(N)] in TSVAL2: %d"),
	     ier));
      return TRUE;
    }
  }
  else
    return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		SplineProject: Punkt (x,y) auf den Spline projizieren	     *
\*---------------------------------------------------------------------------*/
TBool		SplineProject(
PSpline		s,
real	       *x,				/* x-Koordinate		  i/o*/
real	       *y,				/* y-Koordinate		  i/o*/
real	       *t)				/* Parameter in [0,1]	    o*/
{
  TBool		ok;
  real		xe, xpe;			/* moment. x(t), x'(t)	     */
  real		ye, ype;			/* moment. y(t), y'(t)	     */
  real		f;				/* moment. Wert		     */
  TBool		p;				/* moment. positiv/negativ   */
  real		lt;				/* linker  Randparameter     */
  real		lf;				/* linker  Randwert	     */
  TBool		lp;				/* links   positiv/negativ   */
  real		rt;				/* rechter Randparameter     */
  real		rf;				/* rechter Randwert	     */
  TBool		rp;				/* rechts  positiv/negativ   */

  /*
   * Es wird das folgende Abstandsfunktional minimiert:
   *	J(t)  = (x(t) - x)^2 + (y(t) - y)^2
   *
   * Dies geschieht durch Nullstellensuche mit Intervallhalbierung von:
   *	J'(t) = 2 * (x(t) - x) * x'(t) + 2 * (y(t) - y) * y'(t)
   *
   * Die Werte t, lt, rt sind jeweils die Parameterwerte	t .
   * Die Werte f, lf, rf sind jeweils die Funktionswerte von J'(t).
   *
   */

  /*___ Auswertung der Randstartwerte links (t=0.0) und rechts (t=1.0) ______*/

  *t = lt = 0.0;
  ok = SplineEval(s, 0, 1, t, &xe , &ye )	/* Auswertung Kurvenpunkt    */
    && SplineEval(s, 1, 1, t, &xpe, &ype);	/* Auswertung Tangente	     */
  lf = (xe - *x) * xpe + (ye - *y) * ype;	/* Berechnung Funktionalabl. */
  lp = (lf > 0.0);				/* positiv oder negativ?     */

  if (FABS(lf) < REALEPS)			/* Trivialfall linker Rand?  */
  {
    *x = xe; if (FABS(*x) < REALEPS) *x = 0.0;
    *y = ye; if (FABS(*y) < REALEPS) *y = 0.0;
    return TRUE;
  }

  *t = rt = 1.0;
  ok = ok
    && SplineEval(s, 0, 1, t, &xe , &ye )	/* Auswertung Kurvenpunkt    */
    && SplineEval(s, 1, 1, t, &xpe, &ype);	/* Auswertung Tangente	     */
  rf = (xe - *x) * xpe + (ye - *y) * ype;	/* Berechnung Funktionalabl. */
  rp = (rf > 0.0);				/* positiv oder negativ?     */

  if (FABS(rf) < REALEPS)			/* Trivialfall rechter Rand? */
  {
    *x = xe; if (FABS(*x) < REALEPS) *x = 0.0;
    *y = ye; if (FABS(*y) < REALEPS) *y = 0.0;
    return TRUE;
  }

  while (lp == rp && (rt - lt) >= 0.02)		/* Evtl. Startwert suchen    */
  {
    *t = rt = rt - 0.01;			/* Maximal  100 Schritte     */
    ok = ok
      && SplineEval(s, 0, 1, t, &xe , &ye )	/* Auswertung Kurvenpunkt    */
      && SplineEval(s, 1, 1, t, &xpe, &ype);	/* Auswertung Tangente	     */
    rf = (xe - *x) * xpe + (ye - *y) * ype;	/* Berechnung Funktionalabl. */
    rp = (rf > 0.0);				/* positiv oder negativ?     */

    if (lp == rp)
    {
      *t = lt = lt + 0.01;
      ok = SplineEval(s, 0, 1, t, &xe , &ye )	/* Auswertung Kurvenpunkt    */
	&& SplineEval(s, 1, 1, t, &xpe, &ype);	/* Auswertung Tangente	     */
      lf = (xe - *x) * xpe + (ye - *y) * ype;	/* Berechnung Funktionalabl. */
      lp = (lf > 0.0);				/* positiv oder negativ?     */
    }
  }

  Assert((lp != rp),
	 (TXT("SplineProject: boundary values must have different sign")));

  f  = 1.0;					/* Dummy-Startwert wg. while */

  /*___ Intervallhalbierungsverfahren zur Punktsuche ________________________*/

  while (ok && (rt - lt) >= REALEPS && FABS(f) >= REALEPS)
  {
    *t = (rt + lt) / 2.0;			/* Mittelpunkt		     */

    ok = SplineEval(s, 0, 1, t, &xe , &ye )	/* Auswertung Kurvenpunkt    */
      && SplineEval(s, 1, 1, t, &xpe, &ype);	/* Auswertung Tangente	     */
    f  = (xe - *x) * xpe + (ye - *y) * ype;	/* Berechnung Funktionalabl. */
    p  = (f > 0.0);				/* positiv oder negativ?     */

    if (ok)
    {
      if (FABS(f) < REALEPS)			/* Nullstelle gefunden?      */
      {
	lt = rt = *t;
	lf = rf =  f;
      }
      else if ((p && lp) || (!p && !lp))	/* gleiches Vz wie links?    */
      {
	lt = *t;				/* dann linker	Rand neu!    */
	lf = f;
      }
      else if ((p && rp) || (!p && !rp))	/* gleiches Vz wie rechts?   */
      {
	rt = *t;				/* dann rechter Rand neu!    */
	rf = f;
      }
      else					/* sollte NICHT vorkommen!   */
      {
	Error((TXT("SplineProject: functional is non-convex")));
	return FALSE;
      }
    }
  }

  *t = (lt + rt) / 2.0;				/* Benutze die Mitte fuer t  */

  if (FABS(*t) < REALEPS) *t = 0.0;

  ok = ok && (SplineEval(s, 0, 1, t, x, y));	/* Auswertung fuer Koord. x,y*/

  if (FABS(*x) < REALEPS) *x = 0.0;
  if (FABS(*y) < REALEPS) *y = 0.0;

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : SplineSave	- Spline-Darstellung speichern		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		s	  (i  ) - Splinedaten				     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 10-11-98 MA						     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		SplineSave(
FILE	       *f,
PSpline		s,
TBool		binary)
{
  TBool		ok;
  PValue	x, y, t, xp, yp, sigma;
  TIndex	n, i;

  x = y = t = xp = yp = sigma = NULL;

  n = s->n;

  AllocNew(x,	  TValue, n);
  AllocNew(y,	  TValue, n);
  AllocNew(t,	  TValue, n);
  AllocNew(xp,	  TValue, n);
  AllocNew(yp,	  TValue, n);
  AllocNew(sigma, TValue, n-1);

  for (i=0; i<n; i++)
  {
    x[i]     = (TValue)s->x[i];
    y[i]     = (TValue)s->y[i];
    t[i]     = (TValue)s->t[i];
    xp[i]    = (TValue)s->xp[i];
    yp[i]    = (TValue)s->yp[i];
  }

  for (i=0; i<n-1; i++)
  {
    sigma[i] = (TValue)s->sigma[i];
  }

  ok =		FileSaveIndex	(f, &s->n,		1,	binary)
	  &&	FileSaveValue	(f, x,			n,	binary)
	  &&	FileSaveValue	(f, y,			n,	binary)
	  &&	FileSaveValue	(f, t,			n,	binary)
	  &&	FileSaveValue	(f, xp,			n,	binary)
	  &&	FileSaveValue	(f, yp,			n,	binary)
	  &&	FileSaveValue	(f, sigma,		n-1,	binary)
	  &&	FileSaveIndex	(f, &s->ncd,		1,	binary)
	  &&	FileSaveIndex	(f, &s->iendc,		1,	binary)
	  &&	FileSaveBool	(f, &s->per,		1,	binary)
	  &&	FileSaveBool	(f, &s->unifrm,		1,	binary);

  Free(x);
  Free(y);
  Free(t);
  Free(xp);
  Free(yp);
  Free(sigma);

  return ok;
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : SplineLoad	- Spline-Darstellung laden		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		s	  (i  ) - Spline				     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 12-11-98 MA						     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		SplineLoad(
FILE	       *f,
PSpline		s,
TBool		binary)
{
  TBool		ok;
  PValue	x, y, t, xp, yp, sigma;
  TIndex	n, i;

  x = y = t = xp = yp = sigma = NULL;

  ok =		FileLoadIndex	(f, &n,			1,	binary);

  AllocNew(x,	  TValue, n);
  AllocNew(y,	  TValue, n);
  AllocNew(t,	  TValue, n);
  AllocNew(xp,	  TValue, n);
  AllocNew(yp,	  TValue, n);
  AllocNew(sigma, TValue, n-1);

  ok = ok &&	FileLoadValue	(f, x,			n,	binary)
	  &&	FileLoadValue	(f, y,			n,	binary)
	  &&	FileLoadValue	(f, t,			n,	binary)
	  &&	FileLoadValue	(f, xp,			n,	binary)
	  &&	FileLoadValue	(f, yp,			n,	binary)
	  &&	FileLoadValue	(f, sigma,		n-1,	binary)
	  &&	FileLoadIndex	(f, &s->ncd,		1,	binary)
	  &&	FileLoadIndex	(f, &s->iendc,		1,	binary)
	  &&	FileLoadBool	(f, &s->per,		1,	binary)
	  &&	FileLoadBool	(f, &s->unifrm,		1,	binary);

  for (i=0 ; ok && i<n ; i++)
  {
    s->x[i]	= (real) x[i];
    s->y[i]	= (real) y[i];
    s->t[i]	= (real) t[i];
    s->xp[i]	= (real) xp[i];
    s->yp[i]	= (real) yp[i];
  }

  for (i=0 ; ok && i<n-1 ; i++)
  {
    s->sigma[i] = (real) sigma[i];
  }

  Free(x);
  Free(y);
  Free(t);
  Free(xp);
  Free(yp);
  Free(sigma);

  return ok;
}

/*______________________________ End of File ________________________________*/
