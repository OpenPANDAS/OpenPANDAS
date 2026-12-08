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
 *	Module:		Material
 *	Description:	This is the header file for material.c.
 *
 *	File name:	$RCSfile: material.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy3/material.h,v $
 *	Author:		Gernot Eipper
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:14 $
 *
 *---------------------------------------------------------------------------*
 * $Log: material.h,v $
 * Revision 4.0  1999/12/22 11:37:14  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/11/18 10:30:21  ellsiepe
 * Includes ergaenzt (mesh.h, tensor.h)
 *
 * Revision 3.2  1999/02/19 17:07:49  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/03/11 15:51:13  eipper
 * neuer Materialparameter fuer deformationsabhaengigen Darcy-Parameter
 * in PMatPorElast
 * Reihenfolge der Materialparamter in PMatPorElast geaendert
 *
 * Revision 3.0  1997/08/27 16:51:51  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/04/15  08:35:24  eipper
 * mehrere Materialparametersaetze moeglich
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.5  1996/09/11  11:50:33  eipper
 * Ableitung der Ogden-Verzerrungsenergiefunktion als static functions
 * Poroese Materialgesetze (Kompressionspunkt) lokal
 *
 * Revision 1.4  1996/07/30  08:21:45  ellsiepe
 * Formatierungen / Kommentare / TABs statt BLANKs
 *
 * Revision 1.3  1996/07/04  15:52:48  eipper
 * Neo-Hooke fuer poroese Medien implementiert
 *
 * Revision 1.2  1996/06/12  09:13:28  eipper
 * Neue Namen fuer Spannungen und Elastizitaetstensoren
 *
 * Revision 1.1  1996/06/10  13:16:16  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MATERIAL_H					/* include only once */
#define MATERIAL_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "mesh.h"
#include "tensor.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

/*___ Zeilen-Position der Bilanzen in Steifigkeitsmatrix / Steifigkeitsvektor*/

#if (DIM == 2)

#define IMXpos	  1			/* Impulsbilanz Mischung X	     */
#define IMYpos	  IMXpos + 1		/* Impulsbilanz Mischung Y	     */
#define VOpos	  3			/* Volumenbilanz		     */
#define IFXpos	  4			/* Impulsbilanz Fluid X		     */
#define IFYpos	  IFXpos + 1		/* Impulsbilanz Fluid Y		     */
#define ESpos	  4			/* Energiebilanz Festkoerper	     */
#define EFpos	  5			/* Energiebilanz Fluid		     */


#else /* DIM */

#define IMXpos	  1			/* Impulsbilanz Mischung X	     */
#define IMYpos	  IMXpos + 1		/* Impulsbilanz Mischung Y	     */
#define IMZpos	  IMXpos + 2		/* Impulsbilanz Mischung Z	     */
#define VOpos	  4			/* Volumenbilanz		     */
#define IFXpos	  5			/* Impulsbilanz Fluid X		     */
#define IFYpos	  IFXpos + 1		/* Impulsbilanz Fluid Y		     */
#define IFZpos	  IFXpos + 2		/* Impulsbilanz Fluid Z		     */
#define ESpos	  5			/* Energiebilanz Festkoerper	     */
#define EFpos	  6			/* Energiebilanz Fluid		     */

#endif /*DIM */

/*___ Spalten-Position der Freiheitsgrade in der Steifigkeitsmatrix _________*/

#if (DIM == 2)

#define UXpos	  1			/* Festkoerperverschiebung u_x	     */
#define UYpos	  UXpos + 1		/* Festkoerperverschiebung u_y	     */
#define Ppos	  3			/* Druck p			     */
#define WXpos	  4			/* Sickergeschwindigkeit w_x	     */
#define WYpos	  WXpos + 1		/* Sickergeschwindigkeit w_y	     */
#define TETASpos  4			/* Temperatur Festkoerper TETA_S     */
#define TETAFpos  5			/* Temperatur Fluid TETA_F	     */

#else /* DIM */

#define UXpos	  1			/* Festkoerperverschiebung u_x	     */
#define UYpos	  UXpos + 1		/* Festkoerperverschiebung u_y	     */
#define UZpos	  UXpos + 2		/* Festkoerperverschiebung u_z	     */
#define Ppos	  4			/* Druck p			     */
#define WXpos	  5			/* Sickergeschwindigkeit w_x	     */
#define WYpos	  WXpos + 1		/* Sickergeschwindigkeit w_y	     */
#define WZpos	  WXpos + 2		/* Sickergeschwindigkeit w_z	     */
#define TETASpos  5			/* Temperatur Festkoerper TETA_S     */
#define TETAFpos  6			/* Temperatur Fluid TETA_F	     */

#endif /*DIM */

/*___ Indizes der Freiheitsgrade bei den Testfunktionen _____________________*/

#define IMidx	  IMXpos -1
#define VOidx	  VOpos  -1
#define IFidx	  IFXpos -1
#define ESidx	  ESpos -1
#define EFidx	  EFpos -1

/*___ Indizes der Freiheitsgrade bei den Ansatzfunktionen ___________________*/

#define Uidx	  UXpos  -1
#define Pidx	  Ppos	 -1
#define Widx	  WXpos  -1
#define TETASidx  TETASpos -1
#define TETAFidx  TETAFpos -1

/*___ Index der X-Koordinate ________________________________________________*/

#define Xidx	  X-1

/*___ Materialdaten Elastizitaet (nicht poroes) _____________________________*/

typedef struct
{
  TValue      mu;			/* Lame-Konstanten		     */
  TValue      lambda;
  TValue      mu_s1;			/* Ogden-Konstanten		     */
  TValue      mu_s2;
  TValue      mu_s3;
  TValue      alpha1;
  TValue      alpha2;
  TValue      alpha3;
  TValue      gamma;

} TMaterialElast, *PMaterialElast;

/*___ Materialdaten Elastizitaet (poroes) ___________________________________*/

typedef struct
{
  TValue      mu;			/* Lame-Konstante mu		     */
  TValue      lambda;			/* Lame-Konstante lambda	     */
  TValue      gamma;			/* Ogden gamma			     */
  TValue      nS_0S;			/* Anfangsvolumenanteil Festkoerper  */
  TValue      gam_FR;			/* Reale Wichte des Fluids	     */
  TValue      k_F;			/* Darcy'scher Permeabilitaetsbeiwert*/
  TValue      kappa;			/* deform. Darcy-Parameter: kappa    */
  TValue      mu_s1;			/* Ogden-Konstanten mu_si	     */
  TValue      mu_s2;
  TValue      mu_s3;
  TValue      alpha1;			/* Ogden-Konstanten alpha_i	     */
  TValue      alpha2;
  TValue      alpha3;

} TMatPorElast, *PMatPorElast;

/*___ Materialdaten Elastizitaet (poroes, mit Temperatur) ___________________*/

typedef struct
{
  TValue      mu;			/* Lame-Konstante mu		     */
  TValue      lambda;			/* Lame-Konstante lambda	     */
  TValue      nS_0S;			/* Anfangsvolumenanteil Festkoerper  */
  TValue      K_F;    		        /* Darcy'scher Permeabilitaetsbeiwert*/
  TValue      K_S0X;    		/* intr Permeabilitaet X-Richtung    */
  TValue      K_S0Y;    		/* intr Permeabilitaet Y-Richtung    */
  TValue      K_S0Z;    		/* intr Permeabilitaet Z-Richtung    */
  TValue      mu_FR0;			/* Fluidviskositaet		     */
  TValue      gam_FR;			/* Reale Wichte des Fluids	     */
  TValue      modSGK;                   /* mod. Gaskonstante 	             */
  TValue      rho_FR;			/* Reale Wichte des Fluids	     */
  TValue      rho_SR;			/* Reale Wichte des Fluids	     */
  TValue      SGK;			/* spez. Gaskonstante		     */
  TValue      trans;			/* Abfrage fuer transient		     */
  TValue      k_FX;			/* Darcy'scher Permeabilitaetsbeiwert*/
  TValue      TETAF_0F;                 /* Fluid-Anfangstemperatur 	     */
  TValue      TETAS_0S;                 /* Festkoerper-Anfangstemperatur     */
  TValue      k_FW0X;	                /* Fluid-Waermeleitfaehigkeit        */
  TValue      k_FW0Y;	                /* Fluid-Waermeleitfaehigkeit        */
  TValue      k_FW0Z;	                /* Fluid-Waermeleitfaehigkeit        */
  TValue      k_SW0X;			/* Festkoerper-Waermeleitfaehigkeit  */
  TValue      k_SW0Y;			/* Festkoerper-Waermeleitfaehigkeit  */
  TValue      k_SW0Z;			/* Festkoerper-Waermeleitfaehigkeit  */
  TValue      C_FV0;	                /* spez. Fluid-Waermekapazitaet      */
  TValue      C_SV0;	                /* spez. Festkoerper-Waermekapazitaet*/
  TValue      k_UE;	                /* Waermeuebergangskoeffizient       */
  TValue      alpha_v;	                /* Waerme-Austauschflaeche           */
  TValue      alpha_s;	                /* Waerme-Ausdehnungskoeffizient     */
} TMatPortElast, *PMatPortElast;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*___ Verzerrungstensor (linear) E = 1/2 (Grad u + Grad u^T) ________________*/

EXTERN( PTensor,	ELinVer,       (PElem		elem,
					TCoord		deriv[],
					TIndex		nodes,
					PVector		u,
					PTensor		E));

/*___ Verzerrungstensor allgemeiner (linear) E = 1/2 (Grad u + Grad u^T) ________________*/
EXTERN( PTensor,	LinVer,        (PElem		elem,
						PVector		u,
						TIndex		nodes,
						TValue		value[],
						TCoord		deriv[],
						PTensor		E));
/*___ Symmetrischer Gradient von Dof, noch allgemeiner ________________*/
EXTERN( PTensor,	SymGradDof,        (PElem		elem,
						PVector		u,
						TIndex		nodes,
            TIndex    dof,
						TValue		value[],
						TCoord		deriv[],
						PTensor		SG));


/*___ Deformationsgradient aus F^{-1} = I - grad u  berechnen _______________*/

EXTERN( PTensor,	DefGrad,       (PElem		elem,
					TCoord		deriv[],
					TIndex		nodes,
					PVector		u,
					PTensor		F));

/*___ Deformationsgradient aus F^{-1} = I - grad u  berechnen (mit Rotationssymmetrie)_______________*/
EXTERN( PTensor,	DefGradRotSym,       (
PElem		elem,
TValue 		value[],
TCoord		deriv[],
TIndex		nodes,
PVector		u,
PTensor		F));

EXTERN( TBool,		ComputeGplusGminus,			(PElem elem,PTensor	Eigenvalue,
					PTensor		Eigenvector,
					PTensor		G_plus,
					PTensor		G_minus));

EXTERN( TBool,	TensorEigen,    (
PElem		elem,
PTensor		A,					/* Target tensor*/
PTensor		D)			);   /* eigenvalue [lam1, lam2, lam3] lam1>lam2>lam3*/
				
EXTERN( TBool,	TensorRotation,    (
PElem elem,
PTensor		A,					/* Target tensor*/
PTensor		R));   /* eigenvector [n1, n2, n3] lam1>lam2>lam3*/

/*---------------------------------------------------------------------------*\
 *------------- Simo & Pister -----------------------------------------------*
\*---------------------------------------------------------------------------*/

/*___ Kirchhoff Spannungen fuer Materialgesetz von Simo & Pister ____________*/
/*    Tau = MU*B + (LAM*log(det_F)-MU)*I				     */

EXTERN( PTensor,	TauSolSimpi,   (PMaterialElast	mat,
					PTensor		B,
					TValue		det_F,
					PTensor		Tau));

/*___ Elastizitaetstensor fuer Materialgesetz von Simo & Pister _____________*/
/*    C4 = LAM*(I dyad I) + 2*(MU-LAM*log(det_F))*(I dyad I)^(T23)	     */

EXTERN( PTensor,	ElTenSolSimpi, (PMaterialElast	mat,
					TValue		det_F,
					PTensor		C4));

/*---------------------------------------------------------------------------*\
 *------------- Ogden -------------------------------------------------------*
\*---------------------------------------------------------------------------*/

/*___ Kirchhoff Spannungen fuer Materialgesetz von Ogden ____________________*/

EXTERN( PTensor,	TauSolOgden,   (PMaterialElast	mat,
					TValue		lam1,
					TValue		lam2,
					TValue		lam3,
					PTensor		N1,
					PTensor		N2,
					PTensor		N3,
					TValue		det_F,
					PTensor		Tau));

/*___ Elastizitaetstensor fuer Materialgesetz von Ogden _____________________*/

EXTERN( PTensor,	ElTenSolOgden, (PMaterialElast	mat,
					TValue		lam1,
					TValue		lam2,
					TValue		lam3,
					PTensor		N1,
					PTensor		N2,
					PTensor		N3,
					TValue		det_F,
					PTensor		C4));

#endif	/* MATERIAL_H */

/*______________________________ End of File ________________________________*/
