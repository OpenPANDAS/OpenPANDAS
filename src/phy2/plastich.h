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
 *	Description:	This is the header file for plastic.c.
 *
 *	File name:	$RCSfile: plastic.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/plastic.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: mahnkopf $
 *	Version:	$Revision: 3.1 $ ($State: Exp $)
 *	Date:		$Date: 1997/10/20 14:52:16 $
 *
 *---------------------------------------------------------------------------*
 * $Log: plastic.h,v $
 * Revision 3.1  1997/10/20 14:52:16  mahnkopf
 * Zusatzliche Funktionen fuer Plastizitaet mit Verfestigung eingebaut
 * eingebaut (erkennbar am Namen ...H...   Heiner
 *
 * Revision 3.0  1997/08/27 16:51:53  ellsiepe
 * PANDAS RELEASE 3.0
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

#ifndef	PLASTICH_H     					/* include only once */
#define PLASTICH_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN(	void,		PlasticSetParamh,   (TValue		alpha_set,
						TValue		beta_set,
						TValue		Gamma_set,
						TValue		delta_set,
						TValue		eps_set,
						TValue		kappa_set,
						TValue		m_set,
						TValue		psi1_set,
						TValue		psi2_set));



/*_____________ Fliessbedingung _____________________________________________*/

EXTERN( TBool,		PlasYieldCond,      (TValue		inv1,
						TValue		invd2,
						TValue		invd3,
						TValue	       *yield));

EXTERN( TValue,		PlasYieldDerivInv1, (TValue		inv1,
						TValue		invd2,
						TValue		invd3));

EXTERN( TValue,		PlasYieldDerivInvd2,(TValue		inv1,
						TValue		invd2,
						TValue		invd3));

EXTERN( TValue,		PlasYieldDerivInvd3,(TValue		inv1,
						TValue		invd2,
						TValue		invd3));


/*_____________ Fliessregel _________________________________________________*/

EXTERN(	TBool,		PlasHFlow,	    (TValue	     inv1,
			     		     TValue	     invd2,
			     		     TValue	    *h));

EXTERN(	TValue,		PlasHFlowDerivInv1, (TValue	     inv1,
			     		     TValue	     invd2));

EXTERN(	TValue,		PlasHFlowDerivInvd2,(TValue	     inv1,
			     		     TValue	     invd2));

EXTERN(	TBool,		PlasDFlow,	    (TValue	     inv1,
			     		     TValue	     invd2,
			     		     TValue	    *d));

EXTERN(	TValue,		PlasDFlowDerivInv1, (TValue	     inv1,
			     		     TValue	     invd2));

EXTERN(	TValue,		PlasDFlowDerivInvd2,(TValue	     inv1,
						TValue		invd2));

/*_____________ Fliessbedingung mit Verfestigung ____________________________*/

EXTERN( TBool,		PlasYieldHCond,      (TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_gamma,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue	       *yield));

EXTERN( TValue,		PlasYieldHDerivGamma, (TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_gamma,
						 TValue		d_delta));

EXTERN( TValue,		PlasYieldHDerivDelta, (TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_gamma,
						 TValue		d_delta));

EXTERN( TValue,		PlasYieldHDerivInv1, (TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_gamma,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TValue,		PlasYieldHDerivInvd2,(TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_gamma,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TValue,		PlasYieldHDerivInvd3,(TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_gamma,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TBool,		PlasYieldHDerivQ,    (TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_eps,
						 TValue		*erg));


/*_____________ Fliessregel mit Verfestigung ________________________________*/

EXTERN(	TBool,		PlasHFlowH,	        (TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue	       *h));

EXTERN( TValue,	     PlasticHFlowHDerivPSI1, (TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta));
											
EXTERN( TValue,	     PlasticHFlowHDerivPSI2, (TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta));
											
EXTERN( TValue,	     PlasticDFlowHDerivPSI1, (TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta));
											
EXTERN(	TValue,		PlasHFlowDerivDelta, (TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta));

EXTERN(	TValue,		PlasHFlowHDerivInv1, (TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN(	TValue,		PlasHFlowHDerivInvd2,(TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN(	TBool,		PlasHFlowHDerivQ,    (TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue		*erg));

EXTERN(	TBool,		PlasDFlowH,	        (TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue	       *d));

EXTERN(	TValue,		PlasDFlow2DerivDelta, (TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta));

EXTERN(	TValue,		PlasDFlowHDerivInv1, (TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta));

EXTERN(	TValue,		PlasDFlowHDerivInvd2,(TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta));

EXTERN(	TBool,		PlasDFlowHDerivQ,    (TValue		inv1,
						 TValue		invd2,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue		*erg));

#endif  /* PLASTIC_H */
/*______________________________ End of File ________________________________*/
