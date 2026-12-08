/*---------------------------------------------------------------------------*\
 *									     *
 *				     PANDAS 				     *
 *									     *
 *	     Porous media Adaptive Nonlinear finite element solver	     *
 *		    based on Differential Algebraic Systems		     *
 *									     *
 *				 Peter Ellsiepen			     *
 *                      Institut fuer Mechanik (Bauwesen)                    *
 *    Universitaet Stuttgart, Pfaffenwaldring 7, 70550 Stuttgart, Germany    *
 *			      Tel: ++49-711-685-6342			     *
 *                e-mail:  ellsiepen@mechbau.uni-stuttgart.de                *
 *									     *
 *                Copyright (c) 1994-1997 by Peter Ellsiepen                 *
 *									     *
 *---------------------------------------------------------------------------*
 *
 *	Module:		Plasticity
 *	Description:	Functions for Plasticity
 *
 *	File name:	$RCSfile: plastic.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/plastic.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: mahnkopf $
 *	Version:	$Revision: 3.1 $ ($State: Exp $)
 *	Date:		$Date: 1997/10/20 14:51:42 $
 *
 *---------------------------------------------------------------------------*
 * $Log: plastic.c,v $
 * Revision 3.1  1997/10/20 14:51:42  mahnkopf
 * Zusaetzliche Routinen fuer Plastizitaet mit Verfestigung
 * eingebaut (erkennbar am Namen ...H...   Heiner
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
static	char	id[] = "@(#) $Id: plastich.c,v 3.1 1997/10/20 14:51:42 mahnkopf Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "plastich.h"
#include "error.h"

#include <stdlib.h>	/* !!! muss in error.h !!! */

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

/*===========================================================================*\
 *------------- Dokumentation  --------------------------------------------*
 *-------------------------------------------------------------------------*
Fliessbedingung:

F = ( (1 + gamma * Invd3 / (Invd2)^3/2)^m * Invd2 + 
       1/2 * alpha * Inv1^2 + delta^2 * Inv1^4)^1/2
       + beta * Inv1 + eps * Inv1^2 - kappa


Plastisches Potential:

G = ( psi1 * Invd2 + psi2 * Inv1^2 + psi3 * Inv1^4)^1/2
       + psi4 * beta * Inv1 + psi5 * Inv1^2 
============================Avci=======================================
-------plastisches Potenial wird bei der Verfestigung mit berücksichtigt-------
---------------------------------------------------------------------------
Plastisches Potential:

G = ( psi1 * Invd2 + 1/2 * alpha * Inv1^2 + delta^2 * Inv1^4)^1/2
       + (1 + psi2) * beta * Inv1 + eps * Inv1^2 
TODO: Plastisches Potential auf diese Form bringen incl. Ableitungen
      mit plasticflow.ms
-----------------------------------------------
\*===========================================================================*/


/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TValue	alpha;			/* Parameter der Fliessbedingung     */
static	__thread TValue	beta;
static	__thread TValue	Gamma;
static	__thread TValue	delta;
static	__thread TValue	eps;
static	__thread TValue	kappa;
static	__thread TValue	m;

static	__thread TValue	psi1;
static	__thread TValue	psi2;
          
static	__thread TValue	c_gamma;
static	__thread TValue	c_beta;
static	__thread TValue	c_delta;
static	__thread TValue	c_eps;
static	__thread TValue	gamma_st;
static	__thread TValue	beta_st;
static	__thread TValue	delta_st;
static	__thread TValue	eps_st;

/* Neudefinition eines Parameters fuer Dirks Potential: */
static  __thread TValue  a2 = 0.0;

/*
 * 
 * Parameter a2 bleibt unbenutzt und verhaelt sich bei 0.0 neutral
 *
 */
 
/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		PlasticSetParamH - Materialparameter mit Verfestigung     *
\*---------------------------------------------------------------------------*/
void		PlasticSetParamh(
TValue		alpha_set,
TValue		beta_set,
TValue		Gamma_set,
TValue		delta_set,
TValue		eps_set,
TValue		kappa_set,
TValue		m_set,
TValue		psi1_set,
TValue		psi2_set)
{
  TValue	t0;

  /*___ Speichern der Materialparameter als globale Variablen _______________*/

  alpha    = alpha_set;
  beta     =  beta_set; 		   /* Startwerte fuer beta,delta,eps */
  Gamma    = Gamma_set;
  delta    = delta_set;
  eps      =   eps_set;
  kappa    = kappa_set;
  m        =     m_set;

  psi1     =    psi1_set;
  psi2     =    psi2_set;

}
/*---------------------------------------------------------------------------*\
 *              PlasYieldCond- Fliessbedingung in Invarianten             *
\*---------------------------------------------------------------------------*/
TBool           PlasYieldCond(
TValue          inv1,
TValue          invd2,
TValue          invd3,
TValue         *yield)
{
  TValue        inv12, delt2, theta, Phi, term;

#ifdef  SCALE_YIELDING
  inv1  *= SCALE_FACTOR;
  invd2 *= SCALE_FACTOR*SCALE_FACTOR;
  invd3 *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif

  if (fabs(invd2) < MACHEPS)            /* Auf der hydrostatischen Achse?    */
    invd2 = 0.0;

  if (invd2 < 0.0)
  {
    Warning(("PlasYieldCond: (neg.) 2.Invariante ist < 0.0"));
    return FALSE;
  }

  inv12 = inv1*inv1;
  delt2 = delta*delta;

  if (invd2 < MACHEPS)                  /* Auf der hydrostatischen Achse?    */
    theta = 0.0;
  else
    theta = invd3 / pow(invd2, 3.0/2.0);

  term = 1.0 + Gamma*theta;

  if (term < 0.0)
  {
    Warning(("PlasYieldCond: 1+Gamma*theta ist < 0.0"));
    term = 0.0;
    return FALSE;
  }

  Phi = invd2 * pow(term, m)
      +  inv12 * (0.5*alpha + delt2*inv12);

  if (Phi < 0.0)
  {
    Warning(("PlasYieldCond: Phi ist < 0.0", Phi));
    return FALSE;
  }

 *yield = sqrt(Phi) + beta*inv1 + eps*inv12 - kappa;

  if (*yield > 0.0 || *yield <= 0.0)
    return TRUE;
  else // tritt dieser Fall ueberhaupt ein?
  {
    Error(("PlasYieldCond: Seltsamer Fehler ..."
           "\n\t\tinv1=%g, invd2=%g, invd3=%g", inv1, invd2, invd3));
    return FALSE;
  }
}

/*---------------------------------------------------------------------------*/
TValue          PlasYieldDerivInv1(
TValue          inv1,
TValue          invd2,
TValue          invd3)
{
  TValue        t1, t5, t7, t10, t11, t14, result;

#ifdef  SCALE_YIELDING
  inv1  *= SCALE_FACTOR;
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
#ifdef  SCALE_YIELDING
  result *= SCALE_FACTOR;
#endif
  return result;
}

/*---------------------------------------------------------------------------*/
TValue          PlasYieldDerivInvd2(
TValue          inv1,
TValue          invd2,
TValue          invd3)
{
  TValue        t1, t4, t5, t7, t10, t11, t14, result;

#ifdef  SCALE_YIELDING
  inv1  *= SCALE_FACTOR;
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
#ifdef  SCALE_YIELDING
  result *= SCALE_FACTOR*SCALE_FACTOR;
#endif
  return result;
}

/*---------------------------------------------------------------------------*/
TValue          PlasYieldDerivInvd3(
TValue          inv1,
TValue          invd2,
TValue          invd3)
{
  TValue        t1, t4, t5, t7, t10, t11, t14, t16, result;

#ifdef  SCALE_YIELDING
  inv1  *= SCALE_FACTOR;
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
#ifdef  SCALE_YIELDING
  result *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif
  return result;
}

/*---------------------------------------------------------------------------*\
 *                                                                           *
 * VERFESTIGUNG                                                              *
 *                                                                           *
 *---------------------------------------------------------------------------*
 *                                                                           *
 * PlasYieldHCond        - Fliessflaeche                                  *
 *                                                                           *
 * PlasYieldHDerivInv1   - d Fliessfl. / d Inv1                           *
 *                                                                           *
 * PlasYieldHDerivInvd2  - d Fliessfl. / d Invd2                          *
 *                                                                           *
 * PlasYieldHDerivInvd3  - d Fliessfl. / d Invd3                          *
 *                                                                           *
 * PlasYieldHDerivQ      - d Fliessfl. / d Parameter (Verfest.)           *
 *                                                                           *
 *---------------------------------------------------------------------------*

 *
 * Generated by MapleV ...
 *
 
 *                                                                           *
 * PlasHFlowH            - Fliessr. hyd.                                  *
 *                                                                           *
 * PlasHFlowHDerivInv1   - d Fliessr. hydr. / d Inv1                      *
 *                                                                           *
 * PlasHFlowHDerivInvd2  - d Fliessr. hydr. / d Invd2                     *
 *                                                                           *
 * PlasHFlowHDerivQ      - d Fliessr. hydr. / d Parameter (Verfest.)      *
 *                                                                           *
 * PlasDFlowH            - Fliessr. dev.                                  *
 *                                                                           *
 * PlasDFlowHDerivInv1   - d Fliessr. dev. / d Inv1                       *
 *                                                                           *
 * PlasDFlowHDerivInvd2  - d Fliessr. dev. / d Invd2                      *
 *                                                                           *
 * PlasDFlowHDerivQ      - d Fliessr. dev. / d Parameter (Verfest.)       *
 *                                                                           *
\*---------------------------------------------------------------------------*/





/*---------------------------------------------------------------------------*\
 *              PlasYieldHCond- Fliessbed. mit Verfest. in Invarianten    *
\*---------------------------------------------------------------------------*/
TBool           PlasYieldHCond(
TValue          inv1,
TValue          invd2,
TValue          invd3,
TValue          d_gamma,
TValue          d_beta,
TValue          d_delta,
TValue          d_eps,
TValue         *yield)
{
  TBool		tmp1;
  TValue	eps_0;


  eps   = d_eps;	                       /* Update der Parameter       */

  delta = d_delta;	                       /* Update der Parameter       */

  beta  = d_beta;	                       /* Update der Parameter       */

  Gamma  = d_gamma;	                       /* Update der Parameter       */

  tmp1  = PlasYieldCond(inv1, invd2, invd3, yield);

  if (!tmp1)
  {
    Warning(("PlasYieldHCond: Fehler beim Aufruf von PlasYieldCond"));
	return FALSE;
  }

  return tmp1;
}

/*---------------------------------------------------------------------------*/
TValue          PlasYieldHDerivGamma(
TValue          inv1,
TValue          invd2,
TValue          invd3,
TValue          d_gamma,
TValue          d_delta)
{
  TValue        t2, t6, t7, t11, t13, t14, t17, result;
#ifdef  SCALE_YIELDING
  inv1  *= SCALE_FACTOR;
  invd2 *= SCALE_FACTOR*SCALE_FACTOR;
  invd3 *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif

  Gamma = d_gamma;
  delta = d_delta;

  t2 = sqrt(invd2);
  t6 = 1.0+Gamma*invd3/t2/invd2;
  t7 = pow(t6,m);
  t11 = inv1*inv1;
  t13 = delta*delta;
  t14 = t11*t11;
  t17 = sqrt(4.0*t7*invd2+2.0*alpha*t11+4.0*t13*t14);

  result = 1/t17*t7*m*invd3/t2/t6;



#ifdef  SCALE_YIELDING
  result *= SCALE_FACTOR*SCALE_FACTOR;
#endif
  return result;
}
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
TValue          PlasYieldHDerivDelta(
TValue          inv1,
TValue          invd2,
TValue          invd3,
TValue          d_gamma,
TValue          d_delta)
{
  TValue        t2,t7,t11,t13,t14,t17,result;
  
#ifdef  SCALE_YIELDING
  inv1  *= SCALE_FACTOR;
  invd2 *= SCALE_FACTOR*SCALE_FACTOR;
  invd3 *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif

  Gamma = d_gamma;
 
  t2 = sqrt(invd2);
  t7 = pow(1.0+Gamma*invd3/t2/invd2,m);
  t11 = inv1*inv1;
  t13 = d_delta*d_delta;
  t14 = t11*t11;
  t17 = sqrt(4.0*t7*invd2+2.0*alpha*t11+4.0*t13*
	t14);
  result = 2.0/t17*d_delta*t14;

  
#ifdef  SCALE_YIELDING
  result *= SCALE_FACTOR*SCALE_FACTOR;
#endif
  return result;
}

/*---------------------------------------------------------------------------*/
TValue          PlasYieldHDerivInv1(
TValue          inv1,
TValue          invd2,
TValue          invd3,
TValue          d_gamma,
TValue          d_beta,
TValue          d_delta,
TValue          d_eps)
{
 TValue         tmp1;


  eps    = d_eps;	                       /* Update der Parameter      */
  delta  = d_delta;	                       /* Update der Parameter      */
  beta   = d_beta;	                       /* Update der Parameter      */
  Gamma  = d_gamma;

  tmp1  = PlasYieldDerivInv1(inv1, invd2, invd3);


  return tmp1;
}

/*---------------------------------------------------------------------------*/
TValue          PlasYieldHDerivInvd2(
TValue          inv1,
TValue          invd2,
TValue          invd3,
TValue          d_gamma,
TValue          d_delta,
TValue          d_eps)
{
  TValue        tmp1;

  eps    = d_eps;	                       /* Update der Parameter      */
  delta  = d_delta;	                       /* Update der Parameter      */
  Gamma  = d_gamma;

  tmp1  = PlasYieldDerivInvd2(inv1, invd2, invd3);

  return tmp1;
}


/*---------------------------------------------------------------------------*/
TValue          PlasYieldHDerivInvd3(
TValue          inv1,
TValue          invd2,
TValue          invd3,
TValue          d_gamma,
TValue          d_delta,
TValue          d_eps)
{
  TValue        tmp1;

  eps   = d_eps;                             /* Update der Parameter      */
  delta = d_delta;	                       /* Update der Parameter      */
  Gamma = d_gamma;
 

  tmp1  = PlasYieldDerivInvd3(inv1, invd2, invd3);

  return tmp1;
}

/*---------------------------------------------------------------------------*/
TBool           PlasYieldHDerivQ(
TValue          inv1,
TValue          invd2,
TValue          invd3,
TValue          d_eps,
TValue          *erg)
{
  TValue        inv12, delt2, theta, Phi, term;

#ifdef  SCALE_YIELDING
  inv1  *= SCALE_FACTOR;
  invd2 *= SCALE_FACTOR*SCALE_FACTOR;
  invd3 *= SCALE_FACTOR*SCALE_FACTOR*SCALE_FACTOR;
#endif

				/*--------------- d F / d eps ---------------*/

  erg[1] = (inv1 * inv1);

  return TRUE;

}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
/*------Ableitungen des pl. Potentials -- Fliessrichtung --------------------*/
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
TBool           PlasHFlowH(
TValue          inv1,
TValue          invd2,
TValue		d_beta,
TValue		d_delta,
TValue          d_eps,
TValue         *h)
{
  TValue        inv12  = inv1*inv1;
  TValue        inv13  = inv1*inv12;
  TValue        inv14  = inv1*inv13;
  TValue        delta2 = d_delta * d_delta;
  TValue        Phi0, Phi1;
  
  Phi0 = invd2*psi1 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

  //if (Phi0 <= ZERO)
  if (Phi0 < MACHEPS)
  {
    Error(("HFlowH: Phi0 <= 0.0 "));
    return FALSE;
  }
     
/* h = dG/dI */

  *h = Phi1/(2.0*SQRT(Phi0)) +  psi2 * d_beta + 2.0*(d_eps)*inv1;
      
   return TRUE;
}

/*---------------------------------------------------------------------------*/
/*---Ableitungen nach psi1 --------------------------------------------------*/
/*---------------------------------------------------------------------------*/
TValue		PlasticHFlowHDerivPSI1(
TValue		inv1,
TValue		invd2,
TValue		d_delta)
{
  TValue	term, term1, inv12, delta2;

  inv12 = inv1*inv1;
  delta2 = d_delta * d_delta;

  term1 = psi1*invd2 + inv12 * (0.5*alpha + delta2*inv12);
  if (term1 < ZERO)
  {
    Error(("PlasticHFlowHDerivPSI1: psi1*invd2 + inv12 * (0.5*alpha + delta2*inv12) < 0.0 "));
    return FALSE;
  }
  term  = 4.0 * sqrt(term1) * term1;

  //if (term <= ZERO)
  if (term < MACHEPS)
  {
    Error(("HFlowH: 4.0 * sqrt(term1) * term1 <= 0.0 "));
    return FALSE;
  }

  return  (- (inv1 * (alpha + 4.*delta2*inv12) / term) * invd2);

}
/*---------------------------------------------------------------------------*/
/*---Ableitungen nach psi2 --------------------------------------------------*/
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
TValue		PlasticHFlowHDerivPSI2(
TValue		inv1,
TValue		invd2,
TValue		d_beta)
{
  
  beta  = d_beta;	                       /* Update der Parameter       */
  return  (beta);

}
/*---------------------------------------------------------------------------*/
TValue          PlasHFlowDerivDelta(
TValue		inv1,
TValue		invd2,
TValue		d_delta)
{
  TValue	term1, term, termb, term2, term3, inv12, delt2;

  inv12 = inv1*inv1;
  delt2 = d_delta*d_delta;

  term1 =  psi1*invd2 + inv12 * (0.5*alpha + delt2*inv12);
  if (term1 < ZERO)
  {
    Error(("PlasHFlowDerivDelta: psi1*invd2 + inv12 * (0.5*alpha + delt2*inv12) < 0.0 "));
    return FALSE;
  }

  term  =  2.0 * sqrt(term1);
  termb =  2.0 * term1 * term;
 
  /* REMARK: If varibale 'term' is valid (not zero), then 'termb' is valid as well.
   *		 Thus, we only need to check 'term' validity. */

  
  if (term < MACHEPS)
  {
    Error(("PlasHFlowDerivDelta: 2.0 * sqrt(term1) <= 0.0 "));
    return FALSE;
  }
    
  term2	=  inv1*(alpha+4.*delt2*inv12)*2.*d_delta*inv12*inv12;
  
  term3 = 8.*d_delta*inv1*inv12;
	   
  return (term3/term - term2/termb);   
}
/*---------------------------------------------------------------------------*/
TValue          PlasHFlowHDerivInv1(
TValue          inv1,
TValue          invd2,
TValue		d_delta,
TValue          d_eps)
{
  TValue        inv12  = inv1*inv1;
  TValue        inv13  = inv1*inv12;
  TValue        inv14  = inv1*inv13;
  TValue        delta2 = d_delta * d_delta;
  TValue        Phi0, Phi1;
  
  Phi0 = invd2*psi1 + 0.5*alpha*inv12 + delta2*inv14;
  
  /* Phi0 is neither to be allowed to be negative nor below machine accuracy 
   * However, "not below machine accuracy" is the stronger constraint.
   */

  //if (Phi0  <= ZERO)
  if (Phi0  < MACHEPS)
  {
    Error(("HFlowHDerivInv1: Phi0 <= 0.0"));
    return FALSE;
  }

  Phi1 = alpha*inv1 + 4.0*delta2*inv13;

/* dh/dI */     

  return (2.0*(alpha + 12.0*delta2*inv12) * Phi0 - SQR(Phi1))
       / (4.0 * Phi0*SQRT(Phi0))
       +  2.0*(d_eps);
}

/*---------------------------------------------------------------------------*/
TValue          PlasHFlowHDerivInvd2(
TValue          inv1,
TValue          invd2,
TValue          d_delta,
TValue          d_eps)
{
  TValue        inv12  = inv1*inv1;
  TValue        inv13  = inv1*inv12;
  TValue        inv14  = inv1*inv13;
  TValue        delta2 = d_delta * d_delta;
  TValue        Phi0, Phi1;

/* dh/dII_D */

  Phi0 = invd2*psi1 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;
  
  /* Phi0 is neither to be allowed to be negative nor below machine accuracy 
   * However, "not below machine accuracy" is the stronger constraint.
   */

  //if (Phi0 <= ZERO)
  if (Phi0 < MACHEPS)
  {
    Error(("HFlowHDerivInvd2: Phi0 <= 0.0"));
    return FALSE;
  }

  return -(Phi1*psi1) / (4.0*Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*/
TBool           PlasHFlowHDerivQ(
TValue          inv1,
TValue          invd2,
TValue		d_delta,
TValue          d_eps,
TValue          *erg)
{
  TValue        inv12  = inv1*inv1;
  TValue        inv13  = inv1*inv12;
  TValue        inv14  = inv1*inv13;
  TValue        delta2 = d_delta * d_delta;
   
/* dh/dbeta */
 
   erg[0] = 0.;
  
/* dh/ddelta */
 
   erg[1] = 0.;
  
  
/* dh/deps */

   erg[2] = 0.;


  return TRUE;
}

/*---------------------------------------------------------------------------*/
TBool           PlasDFlowH(
TValue          inv1,
TValue          invd2,
TValue		d_delta,
TValue          d_eps,
TValue         *d)
{
  TValue        inv12  = inv1*inv1;
  TValue        inv13  = inv1*inv12;
  TValue        inv14  = inv1*inv13;
  TValue        delta2 = d_delta * d_delta;
  TValue        Phi0;

  Phi0 = psi1*invd2 + 0.5*alpha*inv12 + delta2*inv14;
  //if (Phi0 <= ZERO)
  if (Phi0 < MACHEPS)
  {
    Error(("PlasDFlowH: Phi0 ist <= 0.0"));
    return FALSE;
  }

/* d = dG/dy */

  *d = psi1 / (2.0*SQRT(Phi0));
 
    return TRUE;
}
/*---------------------------------------------------------------------------*/
/*---Ableitungen nach psi1 --------------------------------------------------*/
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
TValue		PlasticDFlowHDerivPSI1(
TValue		inv1,
TValue		invd2,
TValue		d_delta)
{
  TValue	term, term1, term2, inv12, delta2;

  inv12 = inv1*inv1;
  delta2 = d_delta * d_delta;

  term1 = psi1 * invd2 + inv12 * (0.5*alpha + delta2*inv12);
  if (term1 < ZERO)
  {
    Error(("PlasticDFlowHDerivPSI1: term1 < 0.0"));
    return FALSE;
  }
  
  term  = 4.0 * sqrt(term1) * term1;
  //if (term == ZERO)
  if (term < MACHEPS)
  {
    Error(("PlasticDFlowHDerivPSI1: term <= 0.0"));
    return FALSE;
  }

  term2 = 2.0 * sqrt(term1);
  
  if (term2 < MACHEPS)
  {
    Error(("PlasticDFlowHDerivPSI1: term2 <= 0.0"));
    return FALSE;
  }
  
  return (1./term2 - psi1*invd2/term);
}

/*---------------------------------------------------------------------------*/
TValue          PlasDFlow2DerivDelta(
TValue		inv1,
TValue		invd2,
TValue		d_delta)
{
  TValue	term1, term, termb, term2, inv12, delt2;

  inv12 = inv1*inv1;
  delt2 = d_delta*d_delta;

  term1 =  psi1*invd2 + inv12 * (0.5*alpha + delt2*inv12);
  if (term1 < MACHEPS)
  {
    Error(("PlasDFlow2DerivDelta: term1 < 0.0"));
    return FALSE;
  }

  term  =  2.0 * sqrt(term1);
  termb =  2.0 * term1 * term;

  term2	= 2. *d_delta *inv12*inv12 * psi1;
  
  if (term2 < MACHEPS)
  {
     return 0.0;
      //Error(("PlasDFlow2DerivDelta: term2 == %g", term2));
  }

  if (termb < MACHEPS)
  {
//    Error(("PlasDFlow2DerivDelta: termb == 0.0"));
    Error(("PlasDFlow2DerivDelta: termb == 0.0 %g [MACHEPS %g] term2 %g",termb,  MACHEPS, term2));
    return FALSE;
  }
  	   
  return (- term2/termb);   
}

/*---------------------------------------------------------------------------*/
TValue          PlasDFlowHDerivInv1(
TValue          inv1,
TValue          invd2,
TValue          d_delta)
{
  TValue        inv12  = inv1*inv1;
  TValue        inv13  = inv1*inv12;
  TValue        inv14  = inv1*inv13;
  TValue        delta2 = d_delta * d_delta;
  TValue        Phi0, Phi1;

  Phi0 = psi1*invd2 + 0.5*alpha*inv12 + delta2*inv14;
  Phi1 = alpha*inv1 + 4.0*delta2*inv13;
  
/* dd/dI */
  //if (Phi0  <= ZERO)
  if (Phi0  < MACHEPS)
  {
    Error(("PlasDFlowHDerivInv1: Phi0 <= 0.0"));
    return FALSE;
  }

  /* dd/dI */

  return -(Phi1*psi1) / (4.0*Phi0*SQRT(Phi0));
}

/*---------------------------------------------------------------------------*/
TValue          PlasDFlowHDerivInvd2(
TValue          inv1,
TValue          invd2,
TValue		d_delta)
{
  TValue        inv12  = inv1*inv1;
  TValue        inv13  = inv1*inv12;
  TValue        inv14  = inv1*inv13;
  TValue        delta2 = d_delta * d_delta;
  TValue        Phi0;

  Phi0 = psi1*invd2 + 0.5*alpha*inv12 + delta2*inv14;
  //if (Phi0  <= ZERO)
  if (Phi0  < MACHEPS)
  {
    Error(("PlasDFlowHDerivInvd2: Phi0 <= 0.0"));
    return FALSE;
  }

/* dd/dII_D */

  return -SQR(psi1) / (4.0*Phi0*SQRT(Phi0));
}
/*---------------------------------------------------------------------------*/
TBool           PlasDFlowHDerivQ(
TValue          inv1,
TValue          invd2,
TValue		d_delta,
TValue          d_eps,
TValue          *erg)
{
  TValue        inv12  = inv1*inv1;
  TValue        inv13  = inv1*inv12;
  TValue        inv14  = inv1*inv13;
  TValue        delta2 = d_delta * d_delta;
  //TValue        Phi0, Phi1;
/*
  if (invd2 <= 0.0)
  {
    Error(("HFlowHDerivQ: invd2 ist <= 0.0"));
    return FALSE;
  }
*/   
/* dd/dbeta */
 
   erg[0] = 0.;
  
/* dd/ddelta */
 
   erg[1] = 0.;
  

/* dd/deps */

  erg[2]  = 0.;


/* dd/dpsi4 */


/* dd/dpsi5 */
      

   return TRUE;
}

/*______________________________ End of File ________________________________*/



