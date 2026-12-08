
/*---------------------------------------------------------------------------*\
 *									     *
 *				     PANDAS				     *
 *									     *
 *	     Porous media Adaptive Nonlinear finite element solver	     *
 *		    based on Differential Algebraic Systems		     *
 *									     *
 *                       Institut fuer Mechanik (Bauwesen)		     *
 *     Universitaet Stuttgart, Pfaffenwaldring 7, 70569 Stuttgart, Germany   *
 * 			      Tel: ++49-711-685-66346			     *
 *                     http://www.mechbau.uni-stuttgart.de/ls2		     *
 *                            http://www.get-pandas.com			     *
 *									     *
 *            Copyright (c) 2000-2009 by Institut fuer Mechanik (Bauwesen)   *
 *									     *
 *---------------------------------------------------------------------------*
 *
 *	Module:		poqiphas
 *	Description: Linear elastic, incompressible porous material with compressible pore liquid including phase-field fracturing approach.
 *
 *	File name:	poqiphas.h
 *	Author:		Yann Rivas
 *	Last update:	2026/02/14
 *	Version:	0.0.0
 *  Originates: poqiphas.c
 *
\*---------------------------------------------------------------------------*/

#ifndef POQIPHAS_H					/* include only once */
#define POQIPHAS_H
//#define ref_Op
#define ref_MAX
//#define gravitation
/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "mesh.h"
#include "tensor.h"
/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Global Variables ___________________________________________*/

typedef struct _MatPoqiphasVar
{
  /*		Indizes of material parameters				    	  */
  TIndex	mu;				/* Lame-Constant mu		    	  */
  TIndex	lambda;			/* Lame-Constant lambda	      	  */
  TIndex	mu_L;			/* Lame-Konstante mu	(liquid viscosity)	    	  */
  TIndex	nS_0S;			/* Initial volume fraction of solid  */
  TIndex	rho_LR_0;			/* Specific weith of liquid  	  */
  TIndex	k_L;			/* Darcy permeability */
  TIndex	Phase_G;        /* Crack resistance					  */
  TIndex	Phase_M;        /* mobility parameter				  */
  TIndex	Phase_eta;      /* residual stiffness				  */
  TIndex	Phase_eps;      /* smeared interface thickness		  */
  TIndex	H_0;
  TIndex	Grav;			/* Gravitation parameter			  */
  
  /*		Indizes of internal variables			     */

  TIndex	sig11;			
  TIndex	sig22;			
  TIndex	sig33;			
  TIndex	sig12;			
#if (DIM == 3)
  TIndex	sig13;			
  TIndex	sig23;			
#endif /* DIM */

  TIndex	eps11;			
  TIndex	eps22;			
  TIndex	eps33;			
  TIndex	eps12;			
#if (DIM == 3)
  TIndex	eps13;			
  TIndex	eps23;			
#endif /*DIM*/ 


  /* Positive strain */
  TIndex  epspos11;      
  TIndex  epspos22;      
  TIndex  epspos33;     
  TIndex  epspos12;      
#if (DIM == 3)
  TIndex  epspos13;      
  TIndex  epspos23;     
#endif /*DIM*/ 

  /*Negative strain */
  TIndex  epsneg11;     
  TIndex  epsneg22;     
  TIndex  epsneg33;     
  TIndex  epsneg12;     
#if (DIM == 3)
  TIndex  epsneg13;    
  TIndex  epsneg23;     
#endif /*DIM*/ 

  /* Elastic energy */
  TIndex  wspos;       
  TIndex  wsneg;      

  TIndex	tse11;			
  TIndex	tse22;			
  TIndex	tse33;			
  TIndex	tse12;			
#if (DIM == 3)
  TIndex	tse13;			
  TIndex	tse23;			
#endif /*DIM*/ 


TIndex n_1_coeff_1;
TIndex n_1_coeff_2;
TIndex n_1_coeff_3;

TIndex n_2_coeff_1;
TIndex n_2_coeff_2;
TIndex n_2_coeff_3;


  TIndex	max;

  TIndex	time;


} TMatPoqiphasVar, *PMatPoqiphasVar;

/*_____________Data for material parameters __________________*/

typedef struct _MatPoqiphasData
{
  TIndex	mat_now;		/* Actual set of material parameters */
  PValue	mat;			/* Pointer to actual set of material parameters */
  TMatPoqiphasVar var;			/* Global variables		     */

} TMatPoqiphasData, *PMatPoqiphasData;

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

EXTERN( void,		PoqiphasInit,		(void));

#endif	/* POQIPHAS_H */

/*______________________________ End of File ________________________________*/
