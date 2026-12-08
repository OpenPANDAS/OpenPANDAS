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
 *	Description:	This is the header file for plastic.c.
 *
 *	File name:	$RCSfile: plastic.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy3/plastic.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:14 $
 *
 *---------------------------------------------------------------------------*
 * $Log: plastic.h,v $
 * Revision 4.0  1999/12/22 11:37:14  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 17:07:54  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1997/10/20 14:52:16  mahnkopf
 * Zusatzliche Funktionen fuer Plastizitaet mit Verfestigung eingebaut
 * eingebaut (erkennbar am Namen ...Hard...   Dirk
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

#ifndef PLASTIC_H					/* include only once */
#define PLASTIC_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		PlasticSetParamHard,   (TValue		alpha_set,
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
						TValue		c_beta,
						TValue		c_delta,
						TValue		c_eps,
						TValue		beta_st,
						TValue		delta_st,
						TValue		eps_st));

EXTERN( void,		PlasticSetParam,       (TValue		alpha_set,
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
						TValue		g01_set));



/*_____________ Fliessbedingung _____________________________________________*/

EXTERN( TBool,		PlasticYieldCond,      (TValue		inv1,
						TValue		invd2,
						TValue		invd3,
						TValue	       *yield));

EXTERN( TValue,		PlasticYieldDerivInv1, (TValue		inv1,
						TValue		invd2,
						TValue		invd3));

EXTERN( TValue,		PlasticYieldDerivInvd2,(TValue		inv1,
						TValue		invd2,
						TValue		invd3));

EXTERN( TValue,		PlasticYieldDerivInvd3,(TValue		inv1,
						TValue		invd2,
						TValue		invd3));

/*_____________ Fliessregel alt (12.3.97) ___________________________________*/

EXTERN( TBool,		PlasticFlow,	       (TValue		inv1,
						TValue		invd2,
						TValue	       *h));

EXTERN( TValue,		PlasticFlowDerivInv1,  (TValue		inv1,
						TValue		invd2));

EXTERN( TValue,		PlasticFlowDerivInvd2, (TValue		inv1,
						TValue		invd2));

/*_____________ Fliessregel neu (4.4.97) ____________________________________*/

EXTERN( TBool,		PlasticHFlow,	       (TValue		inv1,
						TValue		invd2,
						TValue	       *h));

EXTERN( TValue,		PlasticHFlowDerivInv1, (TValue		inv1,
						TValue		invd2));

EXTERN( TValue,		PlasticHFlowDerivInvd2,(TValue		inv1,
						TValue		invd2));

EXTERN( TBool,		PlasticDFlow,	       (TValue		inv1,
						TValue		invd2,
						TValue	       *d));

EXTERN( TValue,		PlasticDFlowDerivInv1, (TValue		inv1,
						TValue		invd2));

EXTERN( TValue,		PlasticDFlowDerivInvd2,(TValue		inv1,
						TValue		invd2));
/* DIRK */
/*_____________ Fliessbedingung mit Verfestigung ____________________________*/

EXTERN( TBool,		PlasYieldHardCond,	(TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue        *yield));

EXTERN( TValue,		PlasYieldHardDerivInv1, (TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TValue,		PlasYieldHardDerivInvd2,(TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TValue,		PlasYieldHardDerivInvd3,(TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TBool,		PlasYieldHardDerivQ,	(TValue		inv1,
						 TValue		invd2,
						 TValue		invd3,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue		*erg));


/*_____________ Fliessregel mit Verfestigung ________________________________*/

EXTERN( TBool,		PlasHFlowHard,		(TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue        *h));

EXTERN( TValue,		PlasHFlowHardDerivInv1, (TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TValue,		PlasHFlowHardDerivInvd2,(TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TBool,		PlasHFlowHardDerivQ,	(TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue		*erg));

EXTERN( TBool,		PlasDFlowHard,		(TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue        *d));

EXTERN( TValue,		PlasDFlowHardDerivInv1, (TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TValue,		PlasDFlowHardDerivInvd2,(TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps));

EXTERN( TBool,		PlasDFlowHardDerivQ,	(TValue		inv1,
						 TValue		invd2,
						 TValue		d_beta,
						 TValue		d_delta,
						 TValue		d_eps,
						 TValue		*erg));

/*_____________ Tobgraf/Ammann (27.11.03) ___________________________________*/
/*_____________ Fliessregel nach Mahnkopf ___________________________________*/

EXTERN( TBool,		PlasticPsiHFlow,       (TValue		inv1,
						TValue		invd2,
						TValue	       *h));

EXTERN( TValue,	      PlasticPsiHFlowDerivInv1,(TValue		inv1,
						TValue		invd2));

EXTERN( TValue,	     PlasticPsiHFlowDerivInvd2,(TValue		inv1,
						TValue		invd2));

EXTERN( TBool,		PlasticPsiDFlow,       (TValue		inv1,
						TValue		invd2,
						TValue	       *d));

EXTERN( TValue,	      PlasticPsiDFlowDerivInv1,(TValue		inv1,
						TValue		invd2));

EXTERN( TValue,	     PlasticPsiDFlowDerivInvd2,(TValue		inv1,
						TValue		invd2));

#endif	/* PLASTIC_H */
/*______________________________ End of File ________________________________*/
