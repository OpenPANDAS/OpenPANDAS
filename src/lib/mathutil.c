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
 *	Module:		MathUtil
 *	Description:	Mathematical utilities
 *
 *	File name:	$RCSfile: mathutil.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/mathutil.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: mathutil.c,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.5  1999/02/19 16:58:11  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.4  1999/02/02 09:57:51  ammann
 * - Erweiterung der Elementsuchroutine TransElemFind (nur fuer 2D) auf
 *   Plate4 und Plate8.
 * - Neue Funktionen in mathutil zur Bestimmung der Nullstellen von
 *   (beliebigen) Polynomen.
 *
 * Revision 3.3  1998/12/22 08:38:31  ammann
 * Genauigkeitsproblem bei CutLineCurve2: MACHEPS war zu genau fuer Abfrage, ob lineares Gl. oder nicht -> NULLTOL
 *
 * Revision 3.2  1998/12/01 19:27:33  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.1  1998/02/25 10:32:19  ellsiepe
 * Neues Modul mathutil fuer kleine mathematische Funktionen
 *
\*---------------------------------------------------------------------------*/

#ifndef lint
static const char	id[] = "@(#) $Id: mathutil.c,v 4.0 1999/12/22 11:37:05 ellsiepe Exp $";			/* for what or ident */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "mathutil.h"
#include "error.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define NULLTOL			1E-12
#define MAX_POLY_GRAD		7

/*===========================================================================*\
 *------------- Static Prototypes -------------------------------------------*
\*===========================================================================*/

STATIC( TValue,		     Illinois, (TValue		a,
					TValue		b,
					TValue		tol,
					TIndex		maxf,
					TIndex		grad,
					TValue	       *p,
					TIndex	       *info));

STATIC( void,		   GetKoeffFac,(TIndex		grad,
					TIndex		grad_akt,
					TIndex	       *factor));

STATIC( void,		    BubbleSort,(TValue	       *array,
					TIndex		items));

STATIC( void,		     SwapItems,(TValue	       *x,
					TValue	       *y));

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Illinois	- iteratives Verfahren (Einschachtelunsverf.)*
 *				  zur Berechnung von Nullstellen Polynomen   *
 *				  n-ten Grades				     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : a	  (i  ) - linkes Intervallende			     *
 *		b	  (i  ) - rechtes Intervallende			     *
 *		tol	  (i  ) - Toleranz fuer Funtkionsauswertung	     *
 *		maxf	  (i  ) - Maximalzahl Funktionsauswertungen	     *
 *		grad	  (i  ) - Polynomgrad				     *
 *		p	  (i  ) - Funktionskoeffizienten		     *
 *		info	  (  o) - info == 0 -> alles ok			     *
 *				  info == 1 -> f(a)*f(b) > 0		     *
 *				  info == 2 -> keine Loesung gefunden	     *
 *									     *
 * Return     : TValue		- gefundene Loesung			     *
 *									     *
 * Revisions  : 6/7/98	MA (von Peter Ellsiepen uebernommen)		     *
 *		25/1/99 MA: auf beliebige Polynome erweitert		     *
 *									     *
\*---------------------------------------------------------------------------*/

static TValue	Illinois(
TValue		a,
TValue		b,
TValue		tol,
TIndex		maxf,
TIndex		grad,
TValue	       *p,
TIndex	       *info)
{
  TValue	t, fa, fb, ft;				/* Load Scalars      */
  TValue	am1, bm1, fam1, fbm1;
  TValue	tm1, tm2, tm3, ftm1, ftm2, ftm3;
  TBool		itend;
  TIndex	fevs;
  TValue	wert;

  ftm3 = tm3 = 0.0;

  /*___ Parameter pruefen ___________________________________________________*/

  fa = EvaluateFunction(grad, p, a);
  fb = EvaluateFunction(grad, p, b);

  if (fa * fb > 0.0)
  {
    if (FABS(fa) < tol && FABS(fb) >= tol)
    {
      *info = 0;
      return (a);
    }
    else if (FABS(fb) < tol && FABS(fa) >= tol)
    {
      *info = 0;
      return (b);
    }
    else
    {
      *info = 1;
      return (0.0);
    }
  }

  /*___ triviale Faelle sofort behandeln ____________________________________*/

  if (FABS(fa) < NULLTOL)
  {
    *info = 0;
    return (a);
  }
  if (FABS(fb) < NULLTOL)
  {
    *info = 0;
    return (b);
  }

  /*___ Toleranz tol abhaengig von Ordnung der Funktionswerte _______________*/

  wert = (FABS(fa) + FABS(fb)) / 2;

  if (wert < 1.0)
  {
    tol = 1.0;

    while(wert < 1.0)
    {
      tol = tol/10.0;
      wert *= 10.0;
    }

    /*___ Sicherheitszuschlag _______________________________________________*/

    tol = tol/1000.0;
  }

  /*___ Startwerte fuer zurueckliegene t's setzen ___________________________*/

  tm1  = b;
  tm2  = a;
  ftm1 = fb;
  ftm2 = fa;

  /*___ Start des Verfahrens ________________________________________________*/

  fevs	= 0;
  itend = FALSE;
  while (!itend)
  {

    /*___ Illinois-Verfahren (Einschachtelungsverfahren) ____________________*/

    if (ftm1*ftm2 < 0.0)
    {								   /* Fall 1 */
      t = tm1 - ftm1 * (tm1-tm2) / (ftm1-ftm2);
      if (tm1 < tm2)
      {
	am1  = tm1;
	bm1  = tm2;
	fam1 = ftm1;
	fbm1 = ftm2;
      }
      else
      {
	am1  = tm2;
	bm1  = tm1;
	fam1 = ftm2;
	fbm1 = ftm1;
      }
    }
    else if (ftm1*ftm3 < 0.0)
    {								   /* Fall 2 */
      t = tm1 - ftm1 * (tm1-tm3) / (ftm1-0.5*ftm3);
      if (tm1 < tm3)
      {
	am1  = tm1;
	bm1  = tm3;
	fam1 = ftm1;
	fbm1 = ftm3;
      }
      else
      {
	am1  = tm3;
	bm1  = tm1;
	fam1 = ftm3;
	fbm1 = ftm1;
      }
    }
    else
    {								   /* Fall 3 */
      t = 0.5*(a+b);
      am1  = a;
      bm1  = b;
      fam1 = fa;
      fbm1 = fb;
    }

    /*___ Funktionsauswertung f(t^(k)) ______________________________________*/

    ft = EvaluateFunction(grad, p, t);
    fevs++;

    /*___ Update der zurueckliegenden t's! __________________________________*/

    tm3  = tm2;
    tm2  = tm1;
    tm1  = t;
    ftm3 = ftm2;
    ftm2 = ftm1;
    ftm1 = ft;

    /*___ Schon genau genug? Dann Ende! _____________________________________*/

    if (FABS(ft) < tol)
    {
      *info = 0;
      itend = TRUE;
    }
    else
    {
    /*___ Intervallraender neu setzen _______________________________________*/

      if (fa*ft < 0.0)
      {
	a  = am1;
	fa = fam1;
	b  = t;
	fb = ft;
      }
      else
      {
	a  = t;
	fa = ft;
	b  = bm1;
	fb = fbm1;
      }
    }

    /*___ Maximalzahl Schritte ueberschritten? Dann Ende! ___________________*/

    if (fevs > maxf)
    {
      *info = 2;
      itend = TRUE;
    }
  }
  return (t);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : GetKoeffFac	- Koeffizienten, die bei Ableitung eines     *
 *				  Polynoms entstehen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : grad	  (i  ) - Polynomgrad der gegebenen Fkt		     *
 *		grad_akt  (i  ) - aktueller Polynomgrad			     *
 *		factor	  (  o) - Koeffizienten				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 27/1/98 MA						     *
 *									     *
 * Remarks    : wird z.B. die Funktion a*x^4 + b*x^3 + c*x^2 + d*x + c = 0   *
 *		2x abgeleitet, so ermittelt diese Funktion die jeweiligen    *
 *		Faktoren, die dabei entstehen, also 12, 6, 2, 1, 1	     *
 *		--> 12*a*x^2 + 6*b*x + 2*c + 1*0 + 1*0 = 0		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	GetKoeffFac(
TIndex		grad,
TIndex		grad_akt,
TIndex	       *factor)
{
  TIndex	i=0;
  TIndex	grad_calc, koeff_calc;

  while(i <= grad_akt)		  /* Ermittlung der "wichtigen Koeffizienten */
  {
    grad_calc  = grad-i;
    koeff_calc = 1;

    while(grad_calc > grad_akt-i)
    {
      koeff_calc *= grad_calc;
      grad_calc--;
    }
    factor[i] = koeff_calc;
    i++;
  }

  while(i <= grad)			       /* Rest mit "Einsern" fuellen */
  {
    factor[i] = 1;
    i++;
  }

  return;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : BubbleSort	- (kleine) Arrays aufsteigend sortieren      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : array	  (i/o) - zu sortierendes Array			     *
 *		items	  (i  ) - Anzahl Eintraege			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 27/1/98 MA						     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	BubbleSort(
TValue	       *array,
TIndex		items)
{
  TIndex	i, k;

  for (i=items-1; i!=0; i--)
    for (k=0; k<i; k++)
      if (array[k] > array[k+1])
	SwapItems(&array[k], &array[k+1]);

  return;
}

static	void   SwapItems(
TValue	       *x,
TValue	       *y)
{
  TValue	buffer;

  buffer = *x;
  *x	 = *y;
  *y	 = buffer;

  return;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Curve2Coeff	- Koeffizienten einer quadr. Kurve berechnen *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : p1,p2,p3  (i  ) - Drei Punkte (p3 ist in der Mitte!)	     *
 *		a0,a1,a2  (  o) - Kurvenkoeffizienten			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 24-02-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		Curve2Coeff(
TCoord		p1,
TCoord		p2,
TCoord		p3,
TCoord		a0,
TCoord		a1,
TCoord		a2)
{
  TIndex	d;

  /*
   * Ergebnis ist die Kurve x(t) = a0 + a1*t + a2*t^2 mit der Normierung:
   * t=0  : x(0  ) = p1;
   * t=1/2: x(1/2) = p3;
   * t=1  : x(1  ) = p2;
   */

  for (d=0 ; d<DIM ; d++)
  {
    a0[d] =	 p1[d];
    a1[d] = -3.0*p1[d]-    p2[d]+4.0*p3[d];
    a2[d] =  2.0*p1[d]+2.0*p2[d]-4.0*p3[d];
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Curve2Eval	- Quadr. Kurve auswerten		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : a0,a1,a2  (i  ) - Kurvenkoeffizienten			     *
 *		t	  (i  ) - Kurvenparameter			     *
 *		p	  (  o) - Kurvenpunkt				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 24-02-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		Curve2Eval(
TCoord		a0,
TCoord		a1,
TCoord		a2,
TValue		t,
TCoord		p)
{
  TIndex	d;
  TValue	t2 = t*t;

  for (d=0 ; d<DIM ; d++)
    p[d] = a0[d] + a1[d]*t + a2[d]*t2;
}

#if	(DIM==2)
/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LineHNF		- Hesse-Normal-Form (HNF) einer Geraden      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : a	  (i  ) - Aufpunkt				     *
 *		r	  (i  ) - Richtungsvektor			     *
 *		n	  (  o) - Normalenvektor			     *
 *		d	  (  o) - Abstand vom Ursprung			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 24-02-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		LineHNF(
TCoord		a,
TCoord		r,
TCoord		n,
TValue	       *d)
{
  TValue	norm;

  norm = SQRT(r[X]*r[X] + r[Y]*r[Y]);
  AssertFatal((norm > 0.0), ("LineHNF: Ungueltiger Richtungsvektor"));
  n[X] = -r[Y] / norm;
  n[Y] =  r[X] / norm;
 *d    = (r[X]*a[Y] - r[Y]*a[X]) / norm;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : CutLineCurve2	- Gerade mit quadr. Kurve schneiden	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : n	  (i  ) - Normalenvektor			     *
 *		d	  (i  ) - Abstand vom Ursprung			     *
 *		a0,a1,a2  (i  ) - Kurvenkoeffizienten			     *
 *		t	  (  o) - Schnittpunkt(e), Kurvenparameter	     *
 *		p	  (  o) - Schnittpunkt(e), Kurvenpunkt(e)	     *
 *									     *
 * Return     : TCount		- Anzahl der Schnittpunkte (0,1 oder 2)      *
 *									     *
 * Revisions  : 24-02-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		CutLineCurve2(
TCoord		n,
TValue		d,
TCoord		a0,
TCoord		a1,
TCoord		a2,
TValue		t[2],
TCoord		p[2])
{
  TValue	a, b, c, discr;
  TCount	sol;
  TIndex	i;

  /*___ Aufstellen der quadratischen Gleichung: n.(a0+a1*t+a2*t^2) - d = 0 __*/

  a = n[X] * a2[X] + n[Y] * a2[Y];
  b = n[X] * a1[X] + n[Y] * a1[Y];
  c = n[X] * a0[X] + n[Y] * a0[Y] - d;

  /*___ Loesen der quadratischen Gleichung a*t^2 + b*t + c = 0 ______________*/

  if (FABS(a) < NULLTOL)			/* Lineare Gleichung?	     */
  {
    if (FABS(b) < NULLTOL)
      sol  = 0;
    else
    {
      t[0]  = -c/b;
      sol   = 1;
    }
  }
  else
  {
    discr = b*b - 4.0*a*c;
    if (discr < ZERO)			/* Diskriminante <0? Keine Loesung!  */
      sol   = 0;
    else if (FABS(discr) < MACHEPS)	/* Diskriminante 0? Nur 1 Loesung!   */
    {
      t[0]  = -b / (2.0*a);
      sol   = 1;
    }
    else
    {
      discr = SQRT(discr);		/* 2 Loesungen			     */
      t[0]  = (-b + discr) / (2.0*a);
      t[1]  = (-b - discr) / (2.0*a);
      sol   = 2;
    }
  }

  for (i=0 ; i<sol ; i++)
    Curve2Eval(a0, a1, a2, t[i], p[i]);

  return sol;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : IsSamePoint	- sind die beiden Punkte gleich?	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : point1	  (i  ) - Koordinaten des ersten Punktes	     *
 *		point2	  (i  ) - Koordinaten des zweiten Punktes	     *
 *									     *
 * Return     : TBool		-					     *
 *									     *
 * Revisions  : 7/8/98 MA						     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		IsSamePoint(
TCoord		p1,
TCoord		p2)
{
  if (SQRT((p1[X]-p2[X])*(p1[X]-p2[X]) +
	   (p1[Y]-p2[Y])*(p1[Y]-p2[Y])) < NULLTOL)
    return (TRUE);
  else
    return (FALSE);
}


#endif	/* DIM==2 */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : SolveQuadPoly	- Nullstellenberechnung bei quad. Polynom    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : p	  (i  ) - p[0]*x^2 + p[1]*x + p[2] = 0		     *
 *		s	  (  o) - reelle Nullstellen der Fkt (max 2)	     *
 *									     *
 * Return     : TIndex		- 2 --> 2 Loesungen			     *
 *				  1 --> 1 Loesung			     *
 *				  0 --> keine Loesung			     *
 *									     *
 * Revisions  : 14/9/98 MA						     *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		SolveQuadPoly(
TValue	       *p,
TValue	       *s)
{
  TValue	a, b, c;
  TValue	root, radix;

  a = p[0];
  b = p[1];
  c = p[2];

  radix = b*b - 4.0*a*c;

  if (radix >= 0.0)
    root = SQRT(radix);
  else
    return (0);

  if (FABS(a) > NULLTOL)
  {
    if (root >= NULLTOL)
    {
      s[0] = (-b + root) / (2.0*a);
      s[1] = (-b - root) / (2.0*a);
      return(2);
    }
    else
    {
      s[0] = -b / (2.0*a);
      return(1);
    }
  }
  else if (FABS(b) > NULLTOL)
  {
    s[0] = -c / b;
    return (1);
  }

  return (0);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : SolveKubPoly	- anal. Nullstellenberechnung bei kub. Fkt.  *
 *				  (niedrigere Fkt. werden beruecksichtigt)   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : p	  (i  ) - p[0]*x^3 + p[1]*x^2 + p[2]*x + p[3] = 0    *
 *		s	  (  o) - reelle Nullstellen der Fkt. (max. 3)	     *
 *									     *
 * Return     : TIndex		- 1,2,3: Anzahl reelle Nullstellen	     *
 *				  0    : Nenner==0 oder negative Wurzel, ... *
 *					 --> keine reelle Nullstelle	     *
 *									     *
 * Revisions  : 7/7/98	MA						     *
 *									     *
 * Remarks    : Verfahren aus "Taschenbuch mathematischer Formeln und        *
 *		moderner Verfahren", Hrsg.: Prof.Dr. H. Stoecker, Verlag     *
 *		Harri Deutsch, S.146 (-> Kardanische Formeln)		     *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		SolveKubPoly(
TValue	       *p,
TValue	       *s)
{
  TValue	a, b, c, d, pf, qf;
  TValue	D, rho, phi, u, v;
  TValue	arg, X1, X2, X3;
  TIndex	number;

  a = p[0];
  b = p[1];
  c = p[2];
  d = p[3];

  number = 0;

  if (FABS(a) < NULLTOL && FABS(b) > NULLTOL)		 /* quadratische Fkt */
  {
    number = SolveQuadPoly(&p[1], s);
    return (number);
  }
  else if (FABS(a) < NULLTOL && FABS(b) < NULLTOL)	      /* lineare Fkt */
  {
    if (FABS(c) > NULLTOL)
    {
      s[0] = -d/c;
      number++;
    }
    return (number);
  }
							     /* kubische Fkt */

  /*___ Berechnung von q,p und der Diskriminante D __________________________*/

  pf = c/a - b*b/(3.0*a*a);
  qf = d/a + 2.0*POW(b,3.0)/(27.0*POW(a,3.0)) - c*b/(3.0*a*a);

  D = POW(pf/3.0,3.0) + POW(qf/2.0,2.0);

  /*___ Berechnung der Loesung(en) je nach Fall _____________________________*/

  if (D < 0.0)					     /* 3 reelle Nullstellen */
  {
    rho = SQRT(-POW(pf, 3.0)/27.0);

    arg = -qf/(2.0*rho);

    phi = ACOS(arg);

    arg = 2.0*POW(rho, 1.0/3.0);
    X1	= arg * COS(phi/3.0);
    X2	= arg * COS((phi+2.0*M_PI)/3.0);
    X3	= arg * COS((phi+4.0*M_PI)/3.0);

    arg    = b/(3.0*a);

    s[0] = X1 - arg;
    s[1] = X2 - arg;
    s[2] = X3 - arg;

    return(3);
  }
  else if (D > 0.0)				     /* 1 reelle Nullstelle  */
  {
    if ((-qf/2.0+SQRT(D)) < 0.0)
    {
      u = POW(-(-qf/2.0+SQRT(D)), 1.0/3.0);
      u = -u;
    }
    else
      u = POW((-qf/2.0+SQRT(D)), 1.0/3.0);

    if ((-qf/2.0-SQRT(D)) < 0.0)
    {
      v = POW(-(-qf/2.0-SQRT(D)), 1.0/3.0);
      v = -v;
    }
    else
      v = POW((-qf/2.0-SQRT(D)), 1.0/3.0);

    /* Anmerkung: Problem bei der Funktion POW(x,y); ist x eine negative Zahl */
    /*		  und y keine ganzrationale Zahl (z.B. POW(-20, 1.0/3.0)),    */
    /*		  dann liefert POW ein falsches Ergebnis; dieses Problem wird */
    /*		  durch obige Vorgehensweise umgangen			      */

    X1	   = u + v;
    s[0] = X1 - b/(3.0*a);

    return (1);
  }
  else			 /* D == 0.0 --> 2 reelle Nullstellen (eine doppelt) */
  {
    arg = POW(-qf/2.0, 1.0/3.0);
    X1	= 2.0*arg;
    X2	= -arg;

    arg    = b/(3.0*a);

    s[0] = X1 - arg;
    s[1] = X2 - arg;

    return (2);
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : SolvePolyIter	- ermittelt fuer beliebige Polynome (grad>=4)*
 *				  die Nullstellen in einem geg. Intervall    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : grad	  (i  ) - Polynomgrad der geg. Fkt (>=3)	     *
 *		p	  (i  ) - Koeffizienten des Polynoms		     *
 *		interval  (i  ) - zu untersuchendes Intervall		     *
 *		sol	  (  o) - gefundene Nullstellen			     *
 *									     *
 * Return     : TIndex		- Anzahl der ermittelten Nullstellen	     *
 *									     *
 * Revisions  : 27/1/99  MA						     *
 *									     *
 * Remarks    : p[0]*x^(grad) + p[1]*x^(grad-1) + ..... + p[grad]*x^(0) = 0  *
 *		max. Polynomgrad -> MAX_POLY_GRAD			     *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		SolvePolyIter(
TIndex		grad,
TValue	       *p,
TValue		interval[2],
TValue	       *sol)
{

  /*
   *	Kurze Erlaeuterung der Vorgehensweise:
   *   ----------------------------------------
   *		- Polynom solange Ableiten bis Polynomgrad=3
   *		- somit analytische Nullstellenberechnung moeglich
   *		- ermittelte Nullstellen bedeuten Extrema fuer naechsthoeheres
   *		  Polynom --> Grenzen fuer iteratives Verfahren bekannt
   *		- diese Prozedur bis zum gegebenen Polynomgrad durchfuehren
   *		--> Nullstellen sind ermittelt
   */

  TIndex	factor[MAX_POLY_GRAD+1], items;
  TValue	p_calc[MAX_POLY_GRAD+1], sol_calc[MAX_POLY_GRAD];
  TValue	limits[MAX_POLY_GRAD+3], limits_new[MAX_POLY_GRAD+3];
  TIndex	i, j;
  TIndex	lim_items=0, lim_items_new, maxf, info;
  TValue	poss_sol, tol;

  tol	 = 1e-5;					 /* Abbruchkriterium */
  maxf	 = 100;				/* Maximalzahl Funktionsauswertungen */

  /*___ eventuelle Ausschluesse zuerst ______________________________________*/

  if (grad > MAX_POLY_GRAD)
  {
    Warning(("SolvePolyIter: max. Polynomgrad ueberschritten!!"));
    return(0);
  }

  if (interval[0] > interval[1])
  {
    Warning(("SolvePolyIter: interval[0] > interval[1] ??"));
    return(0);
  }

  /*___ Zuerst Nullstellenberechnung bei Polynom 3. Grades __________________*/

  GetKoeffFac(grad, 3, factor);

  for(i=0; i<4; i++)
    p_calc[i] = (TValue)factor[i] * p[i];

  items = SolveKubPoly(p_calc, sol_calc);

  for(i=0; i<items; i++)		  /* Grenzen fuer iterative Rechnung */
  {
    if (sol_calc[i] > interval[0] && sol_calc[i] < interval[1])
    {
      limits[lim_items] = sol_calc[i];
      lim_items++;
    }
  }

  limits[lim_items] = interval[0];
  lim_items++;
  limits[lim_items] = interval[1];
  lim_items++;

  BubbleSort(limits, lim_items);		    /* aufsteigend sortieren */

  if (FABS(limits[0]	       - interval[0]) > MACHEPS ||
      FABS(limits[lim_items-1] - interval[1]) > MACHEPS)
  {
    Warning(("SolvePolyIter: Interner Fehler !!"));
    return(0);
  }

  if (grad == 3)			   /* ... dann jetzt schon fertig !! */
  {
    if (lim_items > 2)					 /* nur dann Loesung */
    {
      for (j=1; j<lim_items-1; j++)
	sol[j-1] = limits[j];
    }
    return (lim_items-2);
  }

  /*___ Jetzt gehts los !!! _________________________________________________*/

  i = 0;
  while (grad >= i+4)
  {
    lim_items_new = 0;
    GetKoeffFac(grad, i+4, factor);

    for(j=0; j<5+i; j++)
      p_calc[j] = (TValue)factor[j] * p[j];

    for(j=0; j<lim_items-1; j++)
    {
      poss_sol = Illinois(limits[j], limits[j+1], tol,
			  maxf, i+4, p_calc, &info);
      if (info == 0)
      {
	limits_new[lim_items_new] = poss_sol;
	lim_items_new++;
      }
    }

    limits_new[lim_items_new] = interval[0];
    lim_items_new++;
    limits_new[lim_items_new] = interval[1];
    lim_items_new++;

    BubbleSort(limits_new, lim_items_new);	    /* aufsteigend sortieren */

    if (FABS(limits_new[0]		 - interval[0]) > MACHEPS ||
	FABS(limits_new[lim_items_new-1] - interval[1]) > MACHEPS)
    {
      Warning(("SolvePolyIter: Interner Fehler in while-Schleife!!"));
      return(0);
    }

    for(j=0; j<lim_items_new; j++)		      /* neue Grenzen setzen */
      limits[j] = limits_new[j];

    lim_items = lim_items_new;
    i++;
  }

  /*___ Ergebnis auswerten __________________________________________________*/

  if (lim_items > 2)					 /* nur dann Loesung */
  {
    for (j=1; j<lim_items-1; j++)
      sol[j-1] = limits[j];
  }

  return (lim_items-2);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : EvaluateFunction- Berechnen des Fktwertes eines bel. Polynoms*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : grad	  (i  ) - Polynomgrad der Funktion
 *		p	  (i  ) - Funktionskoeffizienten		     *
 *		x	  (i  ) - x-Wert				     *
 *									     *
 * Return     : TValue		- Funktionswert (y-Wert)		     *
 *									     *
 * Revisions  : 6/7/98	MA						     *
 *		25/1/99 MA: auf beliebige Polynome erweitert		     *
 *									     *
\*---------------------------------------------------------------------------*/

TValue		EvaluateFunction(
TIndex		grad,
TValue	       *p,
TValue		x)
{
  /*
   *  Funktionswert = p[0]*x^(grad) + p[1]*x^(grad-1) + ..... + p[grad]*x^(0)
   *
   */

  TValue	value=0.0;
  TIndex	i, j;

  i = grad;
  j = 0;

  while(i >= 0)
  {
    value += p[j]*POW(x,(TValue)i);
    j++;
    i--;
  }
  return (value);
}

/*______________________________ End of File ________________________________*/
