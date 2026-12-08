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
 *	Module:		Plasticity
 *	Description:	Functions for Plasticity
 *
 *	File name:	$RCSfile: plastic.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy3/plastic.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:14 $
 *
 *---------------------------------------------------------------------------*
 * $Log: plastic.c,v $
 * Revision 4.0  1999/12/22 11:37:14  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 17:07:54  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1997/10/20 14:51:42  mahnkopf
 * Zusaetzliche Routinen fuer Plastizitaet mit Verfestigung
 * eingebaut (erkennbar am Namen ...Hard...   Dirk
 *
 * Revision 3.0  1997/08/27 16:51:43  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/27  16:49:28  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.4  1997/04/04  15:31:06  ellsiepe
 * Neue Fliessregel-Formulierung
 * - Formel: Epl' = Lambda * (d*T^D + h*I)
 * - Deviatorischer  Faktor d: PlasticDFlow
 * - Hydrostatischer Faktor h: PlasticHFlow
 *
 * Revision 1.3  1996/12/08  16:28:19  ellsiepe
 * Fehlerabfragen in PlasticYieldCond erweitert
 * Fehlerabfrage  in PlasticFlow (Wurzel < 0)
 *
 * Revision 1.2  1996/11/21  13:40:11  ellsiepe
 * Fehlerabfrage in PlasticYieldCond: Ergebnis TBool, Fliesswert als Parameter
 *
 * Revision 1.1  1996/11/06  20:52:30  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: plastic.c,v 4.0 1999/12/22 11:37:14 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "plastic.h"
#include "error.h"

#include <stdlib.h>	/* !!! muss in error.h !!! */

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define SCALE_YIELDING			/* Skalierung der Fliessbedingung    */
#define SCALE_FACTOR	1.0		/* Skalierungsfaktor		     */

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static __thread	TValue	alpha;			/* Parameter der Fliessbedingung     */
static __thread	TValue	beta;
static __thread	TValue	Gamma;
static __thread	TValue	delta;
static __thread	TValue	eps;
static __thread	TValue	kappa;
static __thread	TValue	m;

static __thread	TValue	c_beta;			/* Paramater fuer die Verfestigung   */
static __thread	TValue	c_delta;		/* s. Doku (-> Dirk )		     */
static __thread	TValue	c_eps;
static __thread	TValue	beta_st;
static __thread	TValue	delta_st;
static __thread	TValue	eps_st;

static __thread	TValue	I02;
static __thread	TValue	Im;
static __thread	TValue	I01;

static __thread	TValue	h1[6];			/* Koeffizienten fuer "Bubble"-Fkt.  */
static __thread	TValue	h2[2];			/* in der Fliessregel		     */
static __thread	TValue	h3[6];
static __thread	TValue	sm;
static __thread	TValue	gm;
static __thread	TValue	s01;
static __thread	TValue	g01;

static __thread	TValue	psi1;
static __thread	TValue	psi2;

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 * "Bubble"-Funktion fuer die Fliessregel, quintisch / linear / quintisch    *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
static	TValue	H1(			/* quintisches Polynom in [0,sm]     */
TValue		s)
{
  return h1[0] + s*(h1[1] + s*(h1[2] + s*(h1[3] + s*(h1[4] + s*h1[5]))));
}

static	TValue	H1S(
TValue		s)
{
  return (h1[1] + s*(2.0*h1[2] + s*(3.0*h1[3] + s*(4.0*h1[4] + s*5.0*h1[5]))));
}

/*---------------------------------------------------------------------------*/
static	TValue	H2(			/* lineare Funktion in [sm,s01]      */
TValue		s)
{
  return h2[0] + s*h2[1];
}

static	TValue	H2S(
TValue		s)
{
  return h2[1];
}

/*---------------------------------------------------------------------------*/
static	TValue	H3(			/* quintisches Polynom in [s01,1]    */
TValue		s)
{
  return h3[0] + s*(h3[1] + s*(h3[2] + s*(h3[3] + s*(h3[4] + s*h3[5]))));
}

static	TValue	H3S(
TValue		s)
{
  return (h3[1] + s*(2.0*h3[2] + s*(3.0*h3[3] + s*(4.0*h3[4] + s*5.0*h3[5]))));
}

/*---------------------------------------------------------------------------*/
static	TValue	H(			/* stueckweise def. Fkt. in [0,1]    */
TValue		s)
{
  if	  (s < 0.0)
    return 0.0;
  else if (s < sm)
    return H1(s);
  else if (s < s01)
    return H2(s);
  else if (s < 1.0)
    return H3(s);
  else
    return 0.0;
}

static	TValue	HS(
TValue		s)
{
  if	  (s < 0.0)
    return 0.0;
  else if (s < sm)
    return H1S(s);
  else if (s < s01)
    return H2S(s);
  else if (s < 1.0)
    return H3S(s);
  else
    return 0.0;
}

/*---------------------------------------------------------------------------*/
static	TValue	S(			/* Transformation [Im,I01] -> [0,1]  */
TValue		Inv1)
{
  return (Inv1 - Im) / (I01 - Im);
}

static	TValue	dS_dInv1(
TValue		Inv1)
{
  return 1.0 / (I01 - Im);
}

/*---------------------------------------------------------------------------*/
static	TValue	Bubble(			/* Dilatanz-Korrektur dg/dI	     */
TValue		Inv1)
{
  return H(S(Inv1));
}

static	TValue	dBubble_dInv1(
TValue		Inv1)
{
  return HS(S(Inv1)) * dS_dInv1(Inv1);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		PlasticSetParam - Materialparameter festlegen / Koeff. ber.  *
\*---------------------------------------------------------------------------*/
void		PlasticSetParam(
TValue		alpha_set,
TValue		beta_set,
TValue		Gamma_set,
TValue		delta_set,
TValue		eps_set,
TValue		kappa_set,
TValue		m_set,
TValue		I02_set,
TValue		Im_set,
TValue		I01_set,
TValue		sm_set,
TValue		gm_set,
TValue		s01_set,
TValue		g01_set)
{
  TValue	t0;

  /*___ Speichern der Materialparameter als globale Variablen _______________*/

  alpha = alpha_set;
  beta	=  beta_set;
  Gamma = Gamma_set;
  delta = delta_set;
  eps	=   eps_set;
  kappa = kappa_set;
  m	=     m_set;

  I02	=   I02_set;
  Im	=    Im_set;
  I01	=   I01_set;

  sm	=    sm_set;
  gm	=    gm_set;
  s01	=   s01_set;
  g01	=   g01_set;

  /*
   * Generated by MapleV ...
   */

      t0 = 0.0;
  h1[0] = t0;
      t0 = 0.0;
  h1[1] = t0;
      t0 = 0.0;
  h1[2] = t0;
      t0 = 2.0*(-5.0*s01*gm+3.0*sm*gm+2.0*sm*g01)/(sm*sm*sm)/(-s01+sm);
  h1[3] = t0;
      t0 = -(-15.0*s01*gm+8.0*sm*gm+7.0*sm*g01)/pow(sm,4.0)/(-s01+sm);
  h1[4] = t0;
      t0 = 3.0*(-2.0*s01*gm+sm*gm+sm*g01)/pow(sm,5.0)/(-s01+sm);
  h1[5] = t0;

      t0 = (sm*g01-s01*gm)/(-s01+sm);
  h2[0] = t0;
      t0 = (gm-g01)/(-s01+sm);
  h2[1] = t0;

      t0 = -(-6.0*s01*s01*s01*g01-4.0*s01*s01*s01*gm+10.0*s01*s01*sm*g01+5.0*
s01*s01*gm-5.0*s01*sm*g01-s01*gm+sm*g01)/(-5.0*sm*pow(s01,4.0)+5.0*sm*s01+10.0*
sm*s01*s01*s01+5.0*pow(s01,5.0)-10.0*pow(s01,4.0)+10.0*s01*s01*s01+sm*pow(s01,
5.0)-10.0*sm*s01*s01-5.0*s01*s01+s01-sm-pow(s01,6.0));
  h3[0] = t0;
      t0 = (5.0*s01*gm-5.0*s01*g01-gm+g01+8.0*s01*s01*gm-8.0*s01*s01*g01-18.0*
s01*s01*s01*g01-12.0*s01*s01*s01*gm+30.0*s01*s01*sm*g01)/(-5.0*sm*pow(s01,4.0)+
5.0*sm*s01+10.0*sm*s01*s01*s01+5.0*pow(s01,5.0)-10.0*pow(s01,4.0)+10.0*s01*s01
*s01+sm*pow(s01,5.0)-10.0*sm*s01*s01-5.0*s01*s01+s01-sm-pow(s01,6.0));
  h3[1] = t0;
      t0 = -6.0*s01*(3.0*gm-3.0*g01-s01*gm-4.0*s01*g01+5.0*sm*g01-3.0*s01*s01*
g01-2.0*s01*s01*gm+5.0*s01*sm*g01)/(-5.0*sm*pow(s01,4.0)+5.0*sm*s01+10.0*sm*
s01*s01*s01+5.0*pow(s01,5.0)-10.0*pow(s01,4.0)+10.0*s01*s01*s01+sm*pow(s01,5.0)
-10.0*sm*s01*s01-5.0*s01*s01+s01-sm-pow(s01,6.0));
  h3[2] = t0;
      t0 = 2.0*(5.0*sm*g01+7.0*s01*gm-12.0*s01*g01+3.0*gm-3.0*g01-8.0*s01*s01*
gm-12.0*s01*s01*g01+20.0*s01*sm*g01-3.0*s01*s01*s01*g01-2.0*s01*s01*s01*gm+5.0*
s01*s01*sm*g01)/(-5.0*sm*pow(s01,4.0)+5.0*sm*s01+10.0*sm*s01*s01*s01+5.0*pow(
s01,5.0)-10.0*pow(s01,4.0)+10.0*s01*s01*s01+sm*pow(s01,5.0)-10.0*sm*s01*s01-5.0
*s01*s01+s01-sm-pow(s01,6.0));
  h3[3] = t0;
      t0 = -(-7.0*s01*s01*gm-8.0*s01*s01*g01-14.0*s01*g01-s01*gm+15.0*s01*sm*
g01+8.0*gm-8.0*g01+15.0*sm*g01)/(-5.0*sm*pow(s01,4.0)+5.0*sm*s01+10.0*sm*
s01*s01*s01+5.0*pow(s01,5.0)-10.0*pow(s01,4.0)+10.0*s01*s01*s01+sm*pow(s01,5.0)
-10.0*sm*s01*s01-5.0*s01*s01+s01-sm-pow(s01,6.0));
  h3[4] = t0;
      t0 = 3.0*(2.0*sm*g01-s01*gm-s01*g01+gm-g01)/(-5.0*sm*pow(s01,4.0)+5.0*sm*
s01+10.0*sm*s01*s01*s01+5.0*pow(s01,5.0)-10.0*pow(s01,4.0)+10.0*s01*s01*s01+sm*
pow(s01,5.0)-10.0*sm*s01*s01-5.0*s01*s01+s01-sm-pow(s01,6.0));
  h3[5] = t0;
}

/* DIRK + Parameter fuer Verfestigung */
/*---------------------------------------------------------------------------*\
 *		PlasticSetParamHard - Materialparameter mit Verfestigung     *
\*---------------------------------------------------------------------------*/
void		PlasticSetParamHard(
TValue		alpha_set,
TValue		beta_set,
TValue		Gamma_set,
TValue		delta_set,
TValue		eps_set,
TValue		kappa_set,
TValue		m_set,
TValue		I02_set,
TValue		Im_set,
TValue		I01_set,
TValue		sm_set,
TValue		gm_set,
TValue		s01_set,
TValue		g01_set,
TValue		c_beta_set,
TValue		c_delta_set,
TValue		c_eps_set,
TValue		beta_st_set,
TValue		delta_st_set,
TValue		eps_st_set)
{
  TValue	t0;

  /*___ Speichern der Materialparameter als globale Variablen _______________*/

  alpha    = alpha_set;
  beta	   =  beta_set;
  Gamma    = Gamma_set;
  delta    = delta_set;
  eps	   =   eps_set;
  kappa    = kappa_set;
  m	   =	 m_set;

  I02	   =   I02_set;
  Im	   =	Im_set;
  I01	   =   I01_set;

  sm	   =	sm_set;
  gm	   =	gm_set;
  s01	   =   s01_set;
  g01	   =   g01_set;

  c_beta   = c_beta_set;			/* Fuer Verfestigung	     */
  c_delta  = c_delta_set;
  c_eps    = c_eps_set;

  beta_st  = beta_st_set;
  delta_st = delta_st_set;
  eps_st   = eps_st_set;

/* DIRK  die Anpassung der Bubbelfunktionen fehlt hier,
	 da fuer Verfetigung rein assoziiertes Fliessen
	 angenommen wird. */

}

/*---------------------------------------------------------------------------*\
 *		PlasticYieldCond- Fliessbedingung in Invarianten	     *
\*---------------------------------------------------------------------------*/
TBool		PlasticYieldCond(
TValue		inv1,
TValue		invd2,
TValue		invd3,
TValue	       *yield)
{
  TValue	inv12, delt2, theta, Phi, term;

#ifdef	SCALE_YIELDING
  inv1	*= SCALE_FACTOR;
  invd2 *= SCALE_FACTOR*SCALE_FACTOR;
  invd3 *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif

  if (fabs(invd2) < MACHEPS)		/* Auf der hydrostatischen Achse?    */
    invd2 = 0.0;

  if (invd2 < 0.0)
  {
    Warning(("PlasticYieldCond: (neg.) 2.Invariante ist < 0.0"));
    return FALSE;
  }

  inv12 = inv1*inv1;
  delt2 = delta*delta;

  if (invd2 < MACHEPS)			/* Auf der hydrostatischen Achse?    */
    theta = 0.0;
  else
    theta = invd3 / pow(invd2, 1.5);

  term = 1.0 + Gamma*theta;

  if (term < 0.0)
  {
    Warning(("PlasticYieldCond: 1+Gamma*theta ist < 0.0"));
    return FALSE;
  }

  Phi = invd2 * pow(term, m)
      +  inv12 * (0.5*alpha + delt2*inv12);

  if (Phi < 0.0)
  {
    Warning(("PlasticYieldCond: Phi ist < 0.0", Phi));
    return FALSE;
  }

 *yield = sqrt(Phi) + beta*inv1 + eps*inv12 - kappa;

  if (*yield > 0.0 || *yield <= 0.0)
    return TRUE;
  else
  {
    Error(("PlasticYieldCond: Seltsamer Fehler ..."
	   "\n\t\tinv1=%g, invd2=%g, invd3=%g", inv1, invd2, invd3));
    return FALSE;
  }
}

/*---------------------------------------------------------------------------*/
TValue		PlasticYieldDerivInv1(
TValue		inv1,
TValue		invd2,
TValue		invd3)
{
  TValue	t1, t5, t7, t10, t11, t14, result;

#ifdef	SCALE_YIELDING
  inv1	*= SCALE_FACTOR;
  invd2 *= SCALE_FACTOR*SCALE_FACTOR;
  invd3 *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif

  /*
   * Generated by MapleV ...
   */

  t1  = pow(invd2,-0.15E1);
  t5  = pow(1.0+Gamma*invd3*t1,m);
  t7  = inv1*inv1;
  t10 = delta*delta;
  t11 = t7*t7;
  t14 = sqrt(invd2*t5+0.5*alpha*t7+t10*t11);
  result = 1/t14*(0.1E1*alpha*inv1+4.0*t10*t7*inv1)/2+beta+2.0*eps*inv1;
#ifdef	SCALE_YIELDING
  result *= SCALE_FACTOR;
#endif
  return result;
}

/*---------------------------------------------------------------------------*/
TValue		PlasticYieldDerivInvd2(
TValue		inv1,
TValue		invd2,
TValue		invd3)
{
  TValue	t1, t4, t5, t7, t10, t11, t14, result;

#ifdef	SCALE_YIELDING
  inv1	*= SCALE_FACTOR;
  invd2 *= SCALE_FACTOR*SCALE_FACTOR;
  invd3 *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif

  /*
   * Generated by MapleV ...
   */

  t1  = pow(invd2,-0.15E1);
  t4  = 1.0+Gamma*invd3*t1;
  t5  = pow(t4,m);
  t7  = inv1*inv1;
  t10 = delta*delta;
  t11 = t7*t7;
  t14 = sqrt(invd2*t5+0.5*alpha*t7+t10*t11);
  result = 1/t14*(t5-0.15E1*t1*t5*m*Gamma*invd3/t4)/2;
#ifdef	SCALE_YIELDING
  result *= SCALE_FACTOR*SCALE_FACTOR;
#endif
  return result;
}

/*---------------------------------------------------------------------------*/
TValue		PlasticYieldDerivInvd3(
TValue		inv1,
TValue		invd2,
TValue		invd3)
{
  TValue	t1, t4, t5, t7, t10, t11, t14, t16, result;

#ifdef	SCALE_YIELDING
  inv1	*= SCALE_FACTOR;
  invd2 *= SCALE_FACTOR*SCALE_FACTOR;
  invd3 *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif

  /*
   * Generated by MapleV ...
   */

  t1  = pow(invd2,-0.15E1);
  t4  = 1.0+Gamma*invd3*t1;
  t5  = pow(t4,m);
  t7  = inv1*inv1;
  t10 = delta*delta;
  t11 = t7*t7;
  t14 = sqrt(invd2*t5+0.5*alpha*t7+t10*t11);
  t16 = pow(invd2,-0.5);
  result = 1/t14*t16*t5*m*Gamma/t4/2;
#ifdef	SCALE_YIELDING
  result *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif
  return result;
}

/*---------------------------------------------------------------------------*\
 *		PlasticFlow	- Vorfaktoren dev./hydr. in der Fliessregel  *
\*---------------------------------------------------------------------------*/
TBool		PlasticFlow(
TValue		inv1,
TValue		invd2,
TValue	       *h)
{
  TValue	term1, term2, inv12, delt2;

  inv12 = inv1*inv1;
  delt2 = delta*delta;

  term1 = invd2 + inv12 * (0.5*alpha + delt2*inv12);

  if (term1 < 0.0)
  {
    Warning(("PlasticFlow: Wurzelterm ist < 0.0"));
    return FALSE;
  }

  term2 = 2.0 * sqrt(term1);

 *h = inv1  * (alpha + 4*delt2*inv12)
    + term2 * (beta + 2*eps*inv1 + Bubble(inv1));

  return TRUE;
}

/*---------------------------------------------------------------------------*/
TValue		PlasticFlowDerivInv1(
TValue		inv1,
TValue		invd2)
{
  TValue	term1, term2, inv12, delt2;

  inv12 = inv1*inv1;
  delt2 = delta*delta;

  term1 = 2.0 * sqrt(invd2 + inv12 * (0.5*alpha + delt2*inv12));
  term2 = inv1 * (alpha + 4*delt2*inv12);

  return (alpha + 12*delt2*inv12)
       + 2.0 / term1 * (beta + 2.0*eps*inv1 + Bubble(inv1)) * term2
       + term1 * (2.0*eps + dBubble_dInv1(inv1));
}

/*---------------------------------------------------------------------------*/
TValue		PlasticFlowDerivInvd2(
TValue		inv1,
TValue		invd2)
{
  TValue	term, inv12, delt2;

  inv12 = inv1*inv1;
  delt2 = delta*delta;

  term	=  sqrt(invd2 + inv12 * (0.5*alpha + delt2*inv12));

  return (beta + 2.0*eps*inv1 + Bubble(inv1)) / term;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PlasticHFlow	- Vorfaktor hydrostatisch in der Fliessregel *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : inv1	  (i  ) - 1. Invariante von T			     *
 *		invd2	  (i  ) - 2. dev. Inv.	von T (negative)	     *
 *		h	  (  o) - Hydrostatischer Faktor h(I,II_D)	     *
 *									     *
 * Return     : TBool		- Berechnung ok?			     *
 *									     *
 * Revisions  : 04-03-97	- written by Peter Ellsiepen, Stefan Diebels *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PlasticHFlow(
TValue		inv1,
TValue		invd2,
TValue	       *h)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0, Phi1;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  if (Phi0 <= 0.0)
  {
    Error(("HFlow: Phi0 ist <= 0.0"));
    return FALSE;
  }

  *h = Phi1/(2.0*SQRT(Phi0)) + beta + 2.0*eps*inv1 + Bubble(inv1);

  return TRUE;
}

/*---------------------------------------------------------------------------*/
TValue		PlasticHFlowDerivInv1(
TValue		inv1,
TValue		invd2)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0, Phi1;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  return (2.0*(alpha + 12.0*delta2*inv12) * Phi0 - SQR(Phi1))
       / (4.0 * Phi0*SQRT(Phi0))
       +  2.0*eps + dBubble_dInv1(inv1);
}

/*---------------------------------------------------------------------------*/
TValue		PlasticHFlowDerivInvd2(
TValue		inv1,
TValue		invd2)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0, Phi1;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  return -Phi1 / (4.0 * Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PlasticDFlow	- Vorfaktor deviatorisch in der Fliessregel  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : inv1	  (i  ) - 1. Invariante von T			     *
 *		invd2	  (i  ) - 2. dev. Inv.	von T (negative)	     *
 *		d	  (  o) - Deviatorischer Faktor d(I,II_D)	     *
 *									     *
 * Return     : TBool		- Berechnung ok?			     *
 *									     *
 * Revisions  : 04-03-97	- written by Peter Ellsiepen, Stefan Diebels *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PlasticDFlow(
TValue		inv1,
TValue		invd2,
TValue	       *d)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;

  if (Phi0 <= 0.0)
  {
    Error(("DFlow: Phi0 ist <= 0.0"));
    return FALSE;
  }

  *d = 1.0 / (2.0*SQRT(Phi0));

  return TRUE;
}

/*---------------------------------------------------------------------------*/
TValue		PlasticDFlowDerivInv1(
TValue		inv1,
TValue		invd2)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0, Phi1;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  return -Phi1 / (4.0 * Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*/
TValue		PlasticDFlowDerivInvd2(
TValue		inv1,
TValue		invd2)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;

  return -1.0 / (4.0 * Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Und nu' kommen die gleichen Routinen MIT Verfestigung		     *
 * Da waeren im einzelnen:						     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * PlasYieldHardCond	    - Fliessflaeche				     *
 *									     *
 * PlasYieldHardDerivInv1   - d Fliessfl. / d Inv1			     *
 *									     *
 * PlasYieldHardDerivInvd2  - d Fliessfl. / d Invd2			     *
 *									     *
 * PlasYieldHardDerivInvd3  - d Fliessfl. / d Invd3			     *
 *									     *
 * PlasYieldHardDerivQ	    - d Fliessfl. / d Parameter (Verfest.)	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * PlasHFlowHard	    - Fliessr. hyd.				     *
 *									     *
 * PlasHFlowHardDerivInv1   - d Fliessr. hydr. / d Inv1			     *
 *									     *
 * PlasHFlowHardDerivInvd2  - d Fliessr. hydr. / d Invd2		     *
 *									     *
 * PlasHFlowHardDerivQ	    - d Fliessr. hydr. / d Parameter (Verfest.)      *
 *									     *
 * PlasDFlowHard	    - Fliessr. dev.				     *
 *									     *
 * PlasDFlowHardDerivInv1   - d Fliessr. dev. / d Inv1			     *
 *									     *
 * PlasDFlowHardDerivInvd2  - d Fliessr. dev. / d Invd2			     *
 *									     *
 * PlasDFlowHardDerivQ	    - d Fliessr. dev. / d Parameter (Verfest.)	     *
 *									     *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
 *		PlasYieldHardCond- Fliessbed. mit Verfest. in Invarianten    *
\*---------------------------------------------------------------------------*/
TBool		PlasYieldHardCond(
TValue		inv1,
TValue		invd2,
TValue		invd3,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps,
TValue	       *yield)
{
  TBool		tmp1;

  beta	+= d_beta;				/* Update der Parameter      */
  delta += d_delta;
  eps	+= d_eps;

  tmp1	= PlasticYieldCond(inv1, invd2, invd3, yield);

  if (!tmp1)
  {
    Warning(("PlasYieldHardCond: Fehler beim Aufruf von PlasticYieldCond"));
  }


  beta	-= d_beta;
  delta -= d_delta;
  eps	-= d_eps;

  return tmp1;
}

/*---------------------------------------------------------------------------*/
TValue		PlasYieldHardDerivInv1(
TValue		inv1,
TValue		invd2,
TValue		invd3,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps)
{
  TValue	tmp1;

  beta	+= d_beta;			       /* Update der Parameter	    */
  delta += d_delta;
  eps	+= d_eps;

  tmp1	= PlasticYieldDerivInv1(inv1, invd2, invd3);

  beta	-= d_beta;
  delta -= d_delta;
  eps	-= d_eps;

  return tmp1;
}

/*---------------------------------------------------------------------------*/
TValue		PlasYieldHardDerivInvd2(
TValue		inv1,
TValue		invd2,
TValue		invd3,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps)
{
  TValue	tmp1;

  beta	+= d_beta;			       /* Update der Parameter	    */
  delta += d_delta;
  eps	+= d_eps;

  tmp1	= PlasticYieldDerivInvd2(inv1, invd2, invd3);

  beta	-= d_beta;
  delta -= d_delta;
  eps	-= d_eps;

  return tmp1;
}


/*---------------------------------------------------------------------------*/
TValue		PlasYieldHardDerivInvd3(
TValue		inv1,
TValue		invd2,
TValue		invd3,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps)
{
  TValue	tmp1;

  beta	+= d_beta;				/* Update der Parameter      */
  delta += d_delta;
  eps	+= d_eps;

  tmp1	= PlasticYieldDerivInvd3(inv1, invd2, invd3);

  beta	-= d_beta;
  delta -= d_delta;
  eps	-= d_eps;

  return tmp1;
}

/*---------------------------------------------------------------------------*/
TBool		PlasYieldHardDerivQ(
TValue		inv1,
TValue		invd2,
TValue		invd3,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps,
TValue		*erg)
{
  TValue	inv12, delt2, theta, Phi, term;

#ifdef	SCALE_YIELDING
  inv1	*= SCALE_FACTOR;
  invd2 *= SCALE_FACTOR*SCALE_FACTOR;
  invd3 *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif
				/*--------------- d F / d beta --------------*/

  erg[0] = inv1;

				/*--------------- d F / d delta -------------*/

  if (fabs(invd2) < MACHEPS)		/* Auf der hydrostatischen Achse?    */
    invd2 = 0.0;

  if (invd2 < 0.0)
  {
    Warning(("PlasYieldHardDerivDelta: (neg.) 2.Invariante ist < 0.0"));
    return FALSE;
  }

  inv12 = inv1*inv1;
  delt2 = (delta+d_delta) * (delta+d_delta);

  if (invd2 < MACHEPS)			/* Auf der hydrostatischen Achse?    */
    theta = 0.0;
  else
    theta = invd3 / pow(invd2, 1.5);

  term = 1.0 + Gamma*theta;

  if (term < 0.0)
  {
    Warning(("PlasYieldHardDerivDelta: 1+Gamma*theta ist < 0.0"));
    return FALSE;
  }

  Phi = invd2 * pow(term, m)
      +  inv12 * (0.5*alpha + delt2*inv12);

  if (Phi < 0.0)
  {
    Warning(("PlasYieldHardDerivDelta: Phi ist < 0.0", Phi));
    return FALSE;
  }

  erg[1] = ((delta+d_delta) * inv12 * inv12 / sqrt(Phi));

				/*--------------- d F / d eps ---------------*/

  erg[2] = (inv1 * inv1);

  return TRUE;

}

/*---------------------------------------------------------------------------*/
TBool		PlasHFlowHard(
TValue		inv1,
TValue		invd2,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps,
TValue	       *h)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = (delta+d_delta)*(delta+d_delta);
  TValue	Phi0, Phi1;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  if (Phi0 <= 0.0)
  {
    Error(("HFlowHard: Phi0 ist <= 0.0"));
    return FALSE;
  }

  *h = Phi1/(2.0*SQRT(Phi0)) + (beta+d_beta) + 2.0*(eps+d_eps)*inv1;

       /* DIRK OHNE die Funktion Bubble, da assoziierte Fliessregel *\
       \*      auch im hydrostat. Bereich angenommen !!!	    */

  return TRUE;
}

/*---------------------------------------------------------------------------*/
TValue		PlasHFlowHardDerivInv1(
TValue		inv1,
TValue		invd2,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = (delta+d_delta)*(delta+d_delta);
  TValue	Phi0, Phi1;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  return (2.0*(alpha + 12.0*delta2*inv12) * Phi0 - SQR(Phi1))
       / (4.0 * Phi0*SQRT(Phi0))
       +  2.0*(eps+d_eps);
}

/*---------------------------------------------------------------------------*/
TValue		PlasHFlowHardDerivInvd2(
TValue		inv1,
TValue		invd2,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = (delta+d_delta)*(delta+d_delta);
  TValue	Phi0, Phi1;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  return -Phi1 / (4.0 * Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*/
TBool		PlasHFlowHardDerivQ(
TValue		inv1,
TValue		invd2,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps,
TValue		*erg)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = (delta+d_delta)*(delta+d_delta);
  TValue	Phi0, Phi1, tmp1;

				/*--------------- d F / d beta --------------*/

  erg[0] = 1.0;

				/*--------------- d F / d delta -------------*/

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  tmp1 = 16.0 * inv13 * (delta+d_delta) * Phi0
       - Phi1 * 2.0 * inv14 * (delta + d_delta);

  erg[1] = tmp1 / (4.0 * Phi0*SQRT(Phi0));

				/*--------------- d F / d eps ---------------*/

  erg[2] = 2.0 * inv1;

  return TRUE;

}

/*---------------------------------------------------------------------------*/
TBool		PlasDFlowHard(
TValue		inv1,
TValue		invd2,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps,
TValue	       *d)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = (delta+d_delta)*(delta+d_delta);
  TValue	Phi0;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;

  if (Phi0 <= 0.0)
  {
    Error(("DFlowHard: Phi0 ist <= 0.0"));
    return FALSE;
  }

  *d = 1.0 / (2.0*SQRT(Phi0));

  return TRUE;
}


/*---------------------------------------------------------------------------*/
TValue		PlasDFlowHardDerivInv1(
TValue		inv1,
TValue		invd2,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = (delta+d_delta) * (delta+d_delta);
  TValue	Phi0, Phi1;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  return -Phi1 / (4.0 * Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*/
TValue		PlasDFlowHardDerivInvd2(
TValue		inv1,
TValue		invd2,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = (delta+d_delta) * (delta+d_delta);
  TValue	Phi0;

  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;

  return -1.0 / (4.0 * Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*/
TBool		PlasDFlowHardDerivQ(
TValue		inv1,
TValue		invd2,
TValue		d_beta,
TValue		d_delta,
TValue		d_eps,
TValue		*erg)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = (delta+d_delta) * (delta+d_delta);
  TValue	Phi0, Phi1;

				/*--------------- d F / d beta --------------*/

  erg[0] = 0.0;

				/*--------------- d F / d delta -------------*/
  Phi0 = invd2 + 0.5*alpha*inv12 + delta2*inv14;

  erg[1] = -1.0 * (delta+d_delta)*inv14 / (2.0 * Phi0*SQRT(Phi0));
				/*--------------- d F / d eps ---------------*/
  erg[2] = 0.0;

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Tobgraf/Ammann 27.11.2003						     *
 *									     *
 * Fliessbedingung nach Mahnkopf ---> 6 weitere Funktionen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Plastisches Potential    - G = (  psi1*II_D + 0.5*alpha*I^2 +             *
 *                                   + delta^2 * I^4)^0.5 + psi2*I + eps*I^2   *
 *									     *
 * PlasticPsiHFlow	    - dG/dI           				     *
 *									     *
 * PlasticPsiHFlowDerivInv1 - d^2G/dI^2           			     *
 *									     *
 * PlasticPsiHFlowDerivInvd2 - d^2G/(dI dII_D)           		     *
 *									     *
 * PlasticPsiDFlow	    - dG/dII_D           			     *
 *									     *
 * PlasticPsiDFlowDerivInv1 - d^2G/dII_D^2           			     *
 *									     *
 * PlasticPsiDFlowDerivInvd2 - d^2G/(dII_D dI)           		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PlasticPsiHFlow(
TValue		inv1,
TValue		invd2,
TValue	       *h)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0, Phi1;

  Phi0 = psi1*invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  if (Phi0 <= 0.0)
  {
    Error(("HFlow: Phi0 ist <= 0.0"));
    return FALSE;
  }

  *h = Phi1/(2.0*SQRT(Phi0)) + psi2 + 2.0*eps*inv1;

  return TRUE;
}

/*---------------------------------------------------------------------------*/
TValue		PlasticPsiHFlowDerivInv1(
TValue		inv1,
TValue		invd2)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0, Phi1, Phi2;

  Phi0 = psi1*invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;
  Phi2 = alpha + 12.0*delta2*inv12;

  return (-SQR(Phi1)/(4.0*Phi0*SQRT(Phi0)) + Phi2/(2.0*SQRT(Phi0))
    	  + 2.0*eps );
}

/*---------------------------------------------------------------------------*/
TValue		PlasticPsiHFlowDerivInvd2(
TValue		inv1,
TValue		invd2)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0, Phi1;

  Phi0 = psi1*invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  return -(Phi1*psi1) / (4.0*Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*/
TBool		PlasticPsiDFlow(
TValue		inv1,
TValue		invd2,
TValue	       *d)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0;

  Phi0 = psi1*invd2 + 0.5*alpha*inv12 + delta2*inv14;

  if (Phi0 <= 0.0)
  {
    Error(("DFlow: Phi0 ist <= 0.0"));
    return FALSE;
  }

  *d = psi1 / (2.0*SQRT(Phi0));

  return TRUE;
}

/*---------------------------------------------------------------------------*/
TValue		PlasticPsiDFlowDerivInv1(
TValue		inv1,
TValue		invd2)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0, Phi1;

  Phi0 = psi1*invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  return -(Phi1*psi1) / (4.0*Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*/
TValue		PlasticPsiDFlowDerivInvd2(
TValue		inv1,
TValue		invd2)
{
  TValue	inv12  = inv1*inv1;
  TValue	inv13  = inv1*inv12;
  TValue	inv14  = inv1*inv13;
  TValue	delta2 = delta*delta;
  TValue	Phi0;

  Phi0 = psi1*invd2 + 0.5*alpha*inv12 + delta2*inv14;

  return -SQR(psi1) / (4.0*Phi0*SQRT(Phi0));
}

/*______________________________ End of File ________________________________*/
