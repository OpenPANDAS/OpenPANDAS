
/*--------------------------------------------------------------------*\
 *									     							   *
 *				     PANDAS				 							   *
 *									     							   *
 *	     Porous media Adaptive Nonlinear finite element solver	       *
 *		    based on Differential Algebraic Systems		    		   *
 *									     							   *                             
 *                Institut fuer Mechanik (Bauwesen)				       *
 * Universitaet Stuttgart, Pfaffenwaldring 7, 70569 Stuttgart, Germany *
 * 			      Tel: ++49-711-685-66346			     			   *
 *                http://www.mechbau.uni-stuttgart.de/ls2		  	   *
 *                            http://www.get-pandas.com			       *
 *									     							   *
 *      Copyright (c) 2000-2009 by Institut fuer Mechanik (Bauwesen)   *
 *									     *
 *---------------------------------------------------------------------*
 *
 *	Module:		poqiphas
 *	Description: Quasi-Static, Linear elastic, incompressible porous material with phase-field fracturing approach (Ehlers & Luo 2017).
 *
 *	File name:	poqiphas.c
 *	Author:		Yann Rivas
 *	Last update:	2026/02/14
 *	Version:	0.0.1
 *  Originates: poqiphas.c
 *
\*--------------------------------------------------------------------*/


/*--- BEGIN DOCUMENTATION --------------------------------------------*\

none

\*--- END DOCUMENTATION ----------------------------------------------*/


/*====================================================================*\
 *------------- Includes ---------------------------------------------*
\*====================================================================*/

#include "poqiphas.h"			/* prototyping			     */
#include "error.h"
#include "files.h"
#include "tensor.h"
#include "macro.h"
#include "phys.h"
#include "phynames.h"
#include "eigen.h"
#include "global.h"
#include "material.h"

/*====================================================================*\
 *---------------- Defines -------------------------------------------*
\*====================================================================*/
#define pressure_divergence_term /*Apply div(-pI) (ON) or grad(p)*delta_u in mixture momentum balance* (OFF)/
//#define COI 					 /*Use Crack Opening Indicator*/
#define miehe_split 		/*whether the spectral decomposition is applied to the solid strain tensor*/		
#define SET_H_0         /*Set initial fracture energy for initially fractured domains/notches*/


#if (DIM == 2)
#define MAX_VALUES	32			/* Maximum number of trial/test function values   */
#else	/* DIM */	
#define MAX_VALUES	100			/* Maximum number of trial/test function values   */
#endif	/* DIM */	
	
#define Xidx		X-1			/* Index of the X coordinate	          */

/*___ Position of degrees of freedom in the stiffness matrix __________*/

#if (DIM == 2)
#define UXpos		1			/* Solid displacement u_x		*/
#define UYpos		2			/* Solid displacement u_y		*/
#define VLXpos		3			/* Velocity of the pore fluid v_l_x			*/
#define VLYpos		4			/* Velocity of the pore fluid	v_l_y			*/
#define Ppos		5			/* Pore pressure p							*/
#define PFVpos		6			/* Phase-field variable \phi^S 					*/
#else 							/* DIM = 3 							*/                                                    
#define UXpos		1			/* Solid displacement u_x		*/
#define VLXpos		4			/* Velocity of the pore fluid v_l_x			*/
#define Ppos		7			/* Pore pressure p			 				*/
#define PFVpos		8			/* Phase-field parameter \phi^S					*/
#endif	

/*__Row positions of balances in stiffness matrix/vector___*/

#if (DIM == 2)
#define MoMXpos		1			/* Momentum balance of the Mixture X	*/
//#define MoMYpos		2			/* Momentum balance of the Mixture Y */
#define MoLXpos		3			/* Momentum balance of the Fluid X */
//#define MoLYpos		4			/* Momentum balance of the Fluid Y */
#define MaMpos		5			/* Mass balance of the Mixture	*/
#define PhEvolpos		6			/* Phase-field evolution	*/
#else 							/* DIM 								*/                                                     

#define MoMXpos		1			/* Momentum balance of the Mixture X			*/
// #define MoMYpos		2			/* Momentum balance of the Mixture Y			*/
// #define MoMZpos		3			/* Momentum balance of the Mixture Z			*/
#define MoLXpos		4			/* Momentum balance of the Fluid X				*/
// #define MoLYpos		5			/* Momentum balance of the Fluid Y				*/
// #define MoFZpos		6			/* Momentum balance of the Fluid Z				*/
#define MaMpos		7			/* Mass balance of the Mixture					*/
#define PhEvolpos		8			/* Phase-field evolution			*/
#endif	/* DIM */

/*___ DOF indices for trial functions ____________*/

#define Uidx		UXpos	-1
#define VLidx		VLXpos	-1
#define Pidx		Ppos	-1
#define PFVidx		PFVpos	-1

/*___ DOF indices for test functions ______________*/


#define MoMidx		MoMXpos	-1
#define MoLidx		MoLXpos	-1
#define MaMidx		MaMpos	-1
#define PhEvolidx	PhEvolpos	-1


/*___ Material parameters ______________________________________________*/

#define MAT_mu				DATA.mat[DATA.var.mu]
#define MAT_mu_L			DATA.mat[DATA.var.mu_L]
#define MAT_lambda			DATA.mat[DATA.var.lambda]
#define MAT_nS_0S			DATA.mat[DATA.var.nS_0S]
#define MAT_rho_LR_0			DATA.mat[DATA.var.rho_LR_0]
#define MAT_k_L 			DATA.mat[DATA.var.k_L]
#define MAT_Phase_G			DATA.mat[DATA.var.Phase_G]
#define MAT_Phase_M			DATA.mat[DATA.var.Phase_M]
#define MAT_Phase_eta		DATA.mat[DATA.var.Phase_eta]
#define MAT_Phase_eps		DATA.mat[DATA.var.Phase_eps]
#define MAT_H_0				DATA.mat[DATA.var.H_0]
#define MAT_Grav			DATA.mat[DATA.var.Grav]

/*_____________ Indices of internal variables ________________________*/

#define VAR_EPS11	DATA.var.eps11
#define VAR_EPS22	DATA.var.eps22
#define VAR_EPS33	DATA.var.eps33
#define VAR_EPS12	DATA.var.eps12
#if (DIM == 3)
#define VAR_EPS13	DATA.var.eps13
#define VAR_EPS23	DATA.var.eps23
#endif	/*DIM */

#define VAR_SIG11	DATA.var.sig11
#define VAR_SIG22	DATA.var.sig22
#define VAR_SIG33	DATA.var.sig33
#define VAR_SIG12	DATA.var.sig12
#if (DIM == 3)
#define VAR_SIG13	DATA.var.sig13
#define VAR_SIG23	DATA.var.sig23
#endif	/*DIM */

/* Total strains in tension */

#define VAR_EPSPOS11  DATA.var.epspos11
#define VAR_EPSPOS22  DATA.var.epspos22
#define VAR_EPSPOS33  DATA.var.epspos33
#define VAR_EPSPOS12  DATA.var.epspos12
#if (DIM == 3)
#define VAR_EPSPOS13  DATA.var.epspos13
#define VAR_EPSPOS23  DATA.var.epspos23
#endif  /*DIM */

/* Total strains in compression */

#define VAR_EPSNEG11  DATA.var.epsneg11
#define VAR_EPSNEG22  DATA.var.epsneg22
#define VAR_EPSNEG33  DATA.var.epsneg33
#define VAR_EPSNEG12  DATA.var.epsneg12
#if (DIM == 3)
#define VAR_EPSNEG13  DATA.var.epsneg13
#define VAR_EPSNEG23  DATA.var.epsneg23
#endif  /*DIM */

#define VAR_TSE11	DATA.var.tse11
#define VAR_TSE22	DATA.var.tse22
#define VAR_TSE33	DATA.var.tse33
#define VAR_TSE12	DATA.var.tse12
#if (DIM == 3)
#define VAR_TSE13	DATA.var.tse13
#define VAR_TSE23	DATA.var.tse23
#endif	/*DIM */

/* Elastic energy */

#define VAR_WSPOS   DATA.var.wspos
#define VAR_WSNEG   DATA.var.wsneg

#define VAR_n_1_coeff_1 DATA.var.n_1_coeff_1
#define VAR_n_1_coeff_2 DATA.var.n_1_coeff_2
#define VAR_n_1_coeff_3 DATA.var.n_1_coeff_3

#define VAR_n_2_coeff_1 DATA.var.n_2_coeff_1
#define VAR_n_2_coeff_2 DATA.var.n_2_coeff_2
#define VAR_n_2_coeff_3 DATA.var.n_2_coeff_3

#define VAR_TIME			DATA.var.time

/*______________ historical variable _________________________________*/

#define	VAR_MAX				DATA.var.max

/*====================================================================*\
 *------------- Static Variables -------------------------------------*
\*====================================================================*/

/*_____________ Working data _________________________________________*/

static	TMatPoqiphasData	DATA;

/*_____________ Global tensors _____________________________________*/

static	PTensor		E       = NULL;		/* Strains      */
static	PTensor		T       = NULL;		/* Extra stress		      */
static	PTensor		C4      = NULL;		/* Elasticity tensor   	  */
static	PTensor		C4sym   = NULL;		/* Symmetric tangent			  */
static	PTensor		grad_p  = NULL;		/* Gradient of p		      */


static	PTensor		DL		= NULL;		/*Deformation velocity */ 
static	PTensor		TL		= NULL;		/* Extra stress for fluid     */ 
static	PTensor		D4      = NULL;		/* Elasticity tensor for fluid  */
static	PTensor		D4sym   = NULL;		/* Symmetric tangent			  */

static PTensor		F 		= NULL;		/* Deformation Gradient		  */
static PTensor		grad_PFV = NULL; 	/* gradient of PFV			  */
static PTensor		w_L		= NULL; 	/* seepage velocity			  */

static PTensor		Eigenvalue	= NULL; /*Stores eigenvalaues*/
static PTensor		Eigenvector	= NULL; /*Stores eigenvectors*/

#ifdef miehe_split
static PTensor		G_plus		= NULL; /*Positive mapping tensor*/
static PTensor		G_minus		= NULL; /*Negative mapping tensor*/
static PTensor		E_plus		= NULL; /*Positive entries of strains after spectral split*/
static PTensor		E_minus		= NULL; /*Negative entries of strains after spectral split*/
static PTensor		T_plus	= NULL; /*Positive entries of stresses after spectral split*/
static PTensor		T_minus	= NULL; /*Negative entries of stresses after spectral split*/
#endif



/*_____________ Global variables for all element routines _________*/

  static	TValue	value[MAX_VALUES];/* Shape functions: values	  */
  static	TCoord	deriv[MAX_VALUES];/* Shape functions: derivatives  */
                                        
  static	TCount	nodes_an_u;		 /* Number of nodes, trial u	  */
  static	PValue	val_an_u;		 /* Function values, trial u	  */
  static	PCoord	der_an_u;		 /* Derivatives, trial u	  */

  static	TCount	nodes_an_v_L;	 /* Number of nodes, trial vf  */
  static	PValue	val_an_v_L;		 /* Function values, trial vf  */
  static	PCoord	der_an_v_L;		 /* Derivatives, trial vf  */
  
  static	TCount	nodes_an_p;		 /* Number of nodes, trial p	  */
  static	PValue	val_an_p;		 /* Function values, trial p	  */
  static	PCoord	der_an_p;		 /* Derivatives, trial p	  */

  static	TCount	nodes_an_PFV;	 /* Number of nodes, trial PFV  */
  static	PValue	val_an_PFV;		 /* Function values, trial PFV  */
  static	PCoord	der_an_PFV;		 /* Derivatives, trial PFV  */

  static	TCount	nodes_te_MoM;	 /* Number of nodes, test  IM	  */
  static	PValue	val_te_MoM;		 /* Function values, test  IM	  */
  static	PCoord	der_te_MoM;		 /* Derivatives, test  IM	  */
  
  static	TCount	nodes_te_MoL;	 /* Number of nodes, test  IF	  */
  static	PValue	val_te_MoL;		 /* Function values, test  IF	  */
  static	PCoord	der_te_MoL;		 /* Derivatives, test  IF	  */

  static	TCount	nodes_te_MaM;	 /* Number of nodes, test  VO	  */
  static	PValue	val_te_MaM;		 /* Function values, test  VO	  */
  static	PCoord	der_te_MaM;		 /* Derivatives, test  VO	  */
  
  static	TCount	nodes_te_PhEvol;	 /* Number of nodes, test  DE	  */
  static	PValue	val_te_PhEvol;		 /* Function values, test  DE	  */
  static	PCoord	der_te_PhEvol;		 /* Derivatives, test  DE	  */
  



/*====================================================================*\
 *------------- Static Functions -------------------------------------*
\*====================================================================*/

/*--------------------------------------------------------------------*\
 *		InitDofs	- Initialise DOF assignments and value arrays *
\*--------------------------------------------------------------------*/
static	void	InitDofs(
PElem		elem)
{
  PShapeDef	shape = elem->shape;		/* Trial		     */
  
  /*___ Material parameters setzen _____________________________________*/

  if (DATA.mat_now != elem->mat)
  {
    DATA.mat_now = elem->mat;
    DATA.mat	 = ElemMaterial(elem);
  }

  /*___ Check degrees of freedom (debug) _________________________________*/
  /*For (axisymmetric) u_x = u_r , u_y = u_z*/
//   Assert((NodeDofs(ElemNode(elem, 1)) == 6),
// 	 ("Nur 6 Freiheitsgrade u_x, u_y, p"));
//   Assert((ShapeDofFromId(shape, "u_S_x") == UXpos-1),
// 	 ("Zuordnung DOF u_x falsch"));
//   Assert((ShapeDofFromId(shape, "u_S_y") == UYpos-1),
// 	 ("Zuordnung DOF u_y falsch"));
// 	   Assert((ShapeDofFromId(shape, "v_L_x") == VLXpos-1),
// 	 ("Zuordnung DOF vl_x falsch"));
//   Assert((ShapeDofFromId(shape, "v_L_y") == VLYpos-1),
// 	 ("Zuordnung DOF vl_x falsch"));
//   Assert((ShapeDofFromId(shape, "p")   == Ppos -1),
// 	 ("Zuordnung DOF p   falsch"));
// 	   Assert((ShapeDofFromId(shape, "PFV")   == PFVpos -1),
// 	 ("Zuordnung DOF PFV   falsch"));

/*_ Get node counts and pointers to trial/test functions and derivatives _*/
  
  nodes_an_u  = TrialNodes(shape      , Uidx);	/* Displacement		   		 */
  val_an_u    = TrialValue(elem, value, Uidx);	/* Function values, trial   u */
  der_an_u    = TrialDeriv(elem, deriv, Uidx);	/* Derivatives, trial   u */

  nodes_te_MoM = TestNodes(shape      , MoMidx);	/* Momentum balance of mixture    */
  val_te_MoM   = TestValue(elem, value, MoMidx);	/* Function values, test	  IM */
  der_te_MoM   = TestDeriv(elem, deriv, MoMidx);	/* Derivatives, test	  IM */

  nodes_an_v_L  = TrialNodes(shape      , VLidx);/* fluid velocity	  		 */
  val_an_v_L    = TrialValue(elem, value, VLidx);/* Function values, trial  vf */
  der_an_v_L    = TrialDeriv(elem, deriv, VLidx);/* Derivatives, trial  vf */

  nodes_te_MoL = TestNodes(shape      , MoLidx);	/* Momentum balance of fluid	     */
  val_te_MoL   = TestValue(elem, value, MoLidx);	/* Function values, test	  IF */
  der_te_MoL   = TestDeriv(elem, deriv, MoLidx);	/* Derivatives, test	  IF */
 
  nodes_an_PFV = TrialNodes(shape      , PFVidx);	/* Order Parameter		     */
  val_an_PFV   = TrialValue(elem, value, PFVidx);	/* Function values, trial  PFV */
  der_an_PFV   = TrialDeriv(elem, deriv, PFVidx);	/* Derivatives, trial  PFV */

  nodes_te_PhEvol = TestNodes(shape      , PhEvolidx);	/* Diffusion equation	     */
  val_te_PhEvol   = TestValue(elem, value, PhEvolidx);	/* Function values, test	  DE */
  der_te_PhEvol   = TestDeriv(elem, deriv, PhEvolidx);	/* Derivatives, test	  DE */

  nodes_an_p  = TrialNodes(shape      , Pidx);	/* Pore pressure		     	 */
  val_an_p    = TrialValue(elem, value, Pidx);	/* Function values, trial   p */
  der_an_p    = TrialDeriv(elem, deriv, Pidx);	/* Derivatives, trial   p */

  nodes_te_MaM = TestNodes(shape      , MaMidx);	/* Volume balance	    	 */
  val_te_MaM   = TestValue(elem, value, MaMidx);	/* Function values, test	  VO */
  der_te_MaM   = TestDeriv(elem, deriv, MaMidx);	/* Derivatives, test	  VO */
}

/*--------------------------------------------------------------------*\
 *									     *
 * Name       : Initialize	- Initialise physics			     *
 *									     *
 *--------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *									     *
 * Return     : TBool		- ok?					     *
 *									     *
 * Revisions  : 12-09-95	- written by Peter Ellsiepen		     *
 *		26-08-96	- changed by Peter Ellsiepen		     *
 *		15-01-97	- changed by Peter Ellsiepen (material parameter sets) *
 *		18-06-97	- changed by Peter Ellsiepen (Mat.p. global) *
 *									     *
\*--------------------------------------------------------------------*/

static	TBool	Initialize(
PElem		elem)
{
  TIndex	m;
  TPhysType	type;		/* Physics type			     */
  TBool axial;

  
/*_____ Memory for tensors _______________________________________*/
   axial = (ShapeTrans(elem->shape)->axial);
  

  if (axial)
  {
	E      = TensorNew(3  , 2);                
  T      = TensorNew(3, 2);        
  C4	 = TensorNew(3, 4);
  C4sym  = TensorNew(3, 4);
  grad_p = TensorNew(2, 1); //evtl grad_p = TensorNew(2, 1);

  DL     = TensorNew(3  , 2);                 
  TL     = TensorNew(3, 2);        
  D4	 = TensorNew(3, 4);
  D4sym  = TensorNew(3, 4);

   
  F			= TensorNew(3  , 2);
  grad_PFV	= TensorNew(2, 1);	//evtl grad_p = TensorNew(2, 1);
  w_L		= TensorNew(2, 1);	//evtl grad_p = TensorNew(2, 1);
  
  Eigenvalue	= TensorNew(3  , 1);
  Eigenvector	= TensorNew(3  , 2);

  #ifdef miehe_split
  T_plus	= TensorNew(3  , 2); 
  T_minus	= TensorNew(3  , 2); 
  E_plus	= TensorNew(3  , 2); 
  E_minus	= TensorNew(3  , 2);

  G_plus 	= TensorNew(3, 4);
  G_minus	= TensorNew(3, 4);
#endif
  }
  else
  {
  E      = TensorNew(3  , 2);                
  T      = TensorNew(DIM, 2);        
  C4	 = TensorNew(DIM, 4);
  C4sym  = TensorNew(DIM, 4);
  grad_p = TensorNew(DIM, 1);

  DL     = TensorNew(3  , 2);                 
  TL     = TensorNew(DIM, 2);        
  D4	 = TensorNew(DIM, 4);
  D4sym  = TensorNew(DIM, 4);

  F			= TensorNew(3  , 2);
  grad_PFV	= TensorNew(DIM, 1);
  w_L		= TensorNew(DIM, 1);
 
  Eigenvalue	= TensorNew(DIM  , 1);
  Eigenvector	= TensorNew(3  , 2);

  #ifdef miehe_split
  T_plus	= TensorNew(3  , 2); 
  T_minus	= TensorNew(3  , 2); 
  E_plus	= TensorNew(3  , 2); 
  E_minus	= TensorNew(3  , 2);

  G_plus 	= TensorNew(DIM, 4);
  G_minus	= TensorNew(DIM, 4);
  #endif
  }


/*_ Pointer to physics type to obtain indices of internal variables _*/
  
  type = elem->phys->type;
  
/*___ Obtain indices of internal variables ___________________________*/ 

  VAR_SIG11 = PhysVarIndex(type, "SIG11");
  VAR_SIG22 = PhysVarIndex(type, "SIG22");
  VAR_SIG33 = PhysVarIndex(type, "SIG33");
  VAR_SIG12 = PhysVarIndex(type, "SIG12");
#if (DIM == 3)
  VAR_SIG13 = PhysVarIndex(type, "SIG13");
  VAR_SIG23 = PhysVarIndex(type, "SIG23");
#endif	/* DIM */

  VAR_EPS11 = PhysVarIndex(type, "EPS11");
  VAR_EPS22 = PhysVarIndex(type, "EPS22");
  VAR_EPS33 = PhysVarIndex(type, "EPS33");
  VAR_EPS12 = PhysVarIndex(type, "EPS12");
#if (DIM == 3)
  VAR_EPS13 = PhysVarIndex(type, "EPS13");
  VAR_EPS23 = PhysVarIndex(type, "EPS23");
#endif	/* DIM */  


/* Total strains in tension */

  VAR_EPSPOS11 = PhysVarIndex(type, "EPSPOS11");
  VAR_EPSPOS22 = PhysVarIndex(type, "EPSPOS22");
  VAR_EPSPOS33 = PhysVarIndex(type, "EPSPOS33");
  VAR_EPSPOS12 = PhysVarIndex(type, "EPSPOS12");
#if (DIM == 3)
  VAR_EPSPOS13 = PhysVarIndex(type, "EPSPOS13");
  VAR_EPSPOS23 = PhysVarIndex(type, "EPSPOS23");
#endif  /* DIM */ 

/* Total strains in compression */

  VAR_EPSNEG11 = PhysVarIndex(type, "EPSNEG11");
  VAR_EPSNEG22 = PhysVarIndex(type, "EPSNEG22");
  VAR_EPSNEG33 = PhysVarIndex(type, "EPSNEG33");
  VAR_EPSNEG12 = PhysVarIndex(type, "EPSNEG12");
#if (DIM == 3)
  VAR_EPSNEG13 = PhysVarIndex(type, "EPSNEG13");
  VAR_EPSNEG23 = PhysVarIndex(type, "EPSNEG23");
#endif  /* DIM */ 

/* Elastic energy */

  VAR_WSPOS = PhysVarIndex(type, "WSPOS");
  VAR_WSNEG = PhysVarIndex(type, "WSNEG");

  VAR_TSE11 = PhysVarIndex(type, "TSE11");
  VAR_TSE22 = PhysVarIndex(type, "TSE22");
  VAR_TSE33 = PhysVarIndex(type, "TSE33");
  VAR_TSE12 = PhysVarIndex(type, "TSE12");
#if (DIM == 3)
  VAR_TSE13 = PhysVarIndex(type, "TSE13");
  VAR_TSE23 = PhysVarIndex(type, "TSE23");
#endif	/* DIM */

 VAR_n_1_coeff_1 = PhysVarIndex(type, "N1_COEFF_1");
 VAR_n_1_coeff_2 = PhysVarIndex(type, "N1_COEFF_2");
 VAR_n_1_coeff_3 = PhysVarIndex(type, "N1_COEFF_3");

 VAR_n_2_coeff_1 = PhysVarIndex(type, "N2_COEFF_1");
 VAR_n_2_coeff_2 = PhysVarIndex(type, "N2_COEFF_2");
VAR_n_2_coeff_3  = PhysVarIndex(type, "N2_COEFF_3");


  VAR_MAX		 = PhysVarIndex(type, "MAX");
  VAR_TIME		 = PhysVarIndex(type, "TIME");
  

  for (m=0 ; m<elem->phys->matsets ; m++)
  {
    DATA.mat = PhysMaterial(elem->phys, m);

    Message(("--- Materialparameter Satz %d -----", m+1));

	Message(("Parameter:"));
	Message(("Lame MU              ist %g N/m^2", MAT_mu));
	Message(("Lame LAMBDA          ist %g N/m^2", MAT_lambda));
	Message(("Lame MU_L              ist %g N/m^2", MAT_mu_L));
	Message(("Initial solid volume fractoin nS_0S     is %g", MAT_nS_0S));
	Message(("Liquid density      is %g", MAT_rho_LR_0));
	Message(("Permeability k_L is %g m/s", MAT_k_L));
	Message(("Crack resistance     is %g", MAT_Phase_G));
	Message(("Mobility parameter   is %g", MAT_Phase_M));
	Message(("Residual stiffness   is %g", MAT_Phase_eta));
	Message(("PF length scale parameter is %g", MAT_Phase_eps));
	Message(("Initial fracture energy  is %g N/m^2", MAT_H_0));
	Message(("Gravitation parameter ist %g N/m^3", MAT_Grav));
	
	
	DATA.mat_now = elem->mat;
    DATA.mat	 = ElemMaterial(elem);
  }
  
  return TRUE;
}


/*--------------------------------------------------------------------*\
 *									     *
 * Name       : Cleanup		- Close physics			     *
 *									     *
 *--------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 03-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*--------------------------------------------------------------------*/

static	void	Cleanup(void)
{
  TensorFree(E);
  TensorFree(T);
  TensorFree(C4);
  TensorFree(C4sym);
  TensorFree(grad_p);
  

  TensorFree(DL);
  TensorFree(TL);
  TensorFree(D4);
  TensorFree(D4sym);

  TensorFree(grad_PFV);
  TensorFree(F);
  TensorFree(w_L);

  TensorFree(Eigenvalue);
  TensorFree(Eigenvector);

#ifdef miehe_split
  TensorFree(G_plus);
  TensorFree(G_minus);
  TensorFree(E_plus);
  TensorFree(E_minus);
    TensorFree(T_plus);
  TensorFree(T_minus);
#endif
}


/*--------------------------------------------------------------------*\
 *									     *
 * Name       : Residual	- Determine residual at element level  *
 *									     *
 *---------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Additional information				     *
 *		t	  (i  ) - Time t				     *
 *		u	  (i  ) - Vector of unknowns		     *
 *		up	  (i  ) - Vector of derivatives		     *
 *		res	  (i/o) - Residual vector			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 05-11-08	- written by Hans-Uwe Rempler		     *
 *									     *
\*--------------------------------------------------------------------*/

static	TBool	Residual(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PVector        *res)
{
  
   
  TBool 	axial; 						/* Axisymmetry?	     */		
  TIndex 	nd = DIM;		
  TIndex	count;					/* Number of quadrature points  */
  TIndex	i, j, q, m, n;			/* Loop counters	     */
  TIndex	ipos,jpos;				/* Position counters	     */
  TIndex	order;					/* Integration order index*/
	
  TCoord	local;					/* Quadrature point: local position*/
  TCoord	position;				/* Quadrature point: position */
	
  TValue	factor		=0.0;		/* Node weighting factor  */
  TValue	kres		=0.0;		/* Stiffness vector k      */
  TValue	weight		=0.0;		/* Quadrature point: weight  */
  TValue	jacobian	=0.0;		/* Quadrature point: Jacobian determinant*/

  TValue	n_S			=0.0;		/* solidity 			  */
  TValue	det_F		=0.0;		/*det F*/
  TValue	div_velo_S	=0.0;		/* Divergence of v = (u_S)'_S*/

  TValue	PFV			=0.0;		/* Phase-Field Variable        */
  TValue	dot_PFV		=0.0;		/* time deriv. of PFV	  */
  TValue	Hist_H	=0.0;			/*History of positive strain energy*/
  TValue	Cur_H	=0.0;			/*Current positive strain energy*/
  
  TValue	n_L			= 0.0;		/* porosity				  */
  TValue 	rho_LR      = 0.0;       /*Fluid density*/
  TValue 	gamma_LR	= 0.0;      /*Specific weight of fluid*/
  TValue	mu_L_new	=0.0;		/* current liquid viscosity	     */
  TValue	coef		=0.0;		/* n_l^2*gamma^lr/k_l*/
  TValue	p			=0.0;		/* Porenfluiddruck	     */

  

  PValue	hist_old		;	
  PValue	hist_new		;	

  TCoord	velo_S;
  TCoord	velo_L;


TValue	tr_E = 0.0;		/*Trace of the solid strain tenosr / sum of the Eigenvalues*/

/*___ Clear result ______________________________________________*/

  if (! (info->flags & IF_NoClear))
    VectorZero(*res);

/*___ Initialisation ________________________________________________*/

  Return((elem->phys->init), ("Physik ist nicht initialisiert"), FALSE);
  Return((elem->phys->mat ), ("Material-Parameter fehlen"), FALSE);
  Assert((elem->hist[0]   ), ("History-Variablen sind nicht allokiert"));

   axial = ShapeTrans(elem->shape)->axial;
  
/*_ Assign DOFs and field pointers, initialise material _*/

  InitDofs(elem);

/*___ Integration loop over all Gauss points ___________________*/

	order = 0;							 /* Use standard order  */

	count = ElemGaussCount(elem, order);	 /* Number of quadrature points   */

	for (q=0; q<count; q++)				 /* Iterate over all (integration) */
	{
	
/*___ Evaluate shape functions at Gauss point ________________________*/

	ElemGaussPoint(elem, order, q, local, &weight); /* Quadrature point */

	if (!ShapeEval(elem, TRUE, local, position, &jacobian, value, deriv))
	{
		return FALSE;
	}

	factor = weight * jacobian;			 /* Quadrature weight * area  */

/*____________Global tensors______________________*/

/*Solid strain tensor */

E =SymGradDof(elem,u,nodes_an_u,UXpos, val_an_u, der_an_u, E);

/*Deformation velocity DL of the liquid */

DL= SymGradDof(elem,u,nodes_an_v_L,VLXpos, val_an_v_L, der_an_v_L, DL); 


/* F, det_F*/

F	  = DefGradRotSym(elem,val_an_u ,der_an_u, nodes_an_u, u, F);


det_F = TensorDet(F);

/*Eignenvalue (Eigenvector, E_plus, E_minus)*/
#ifdef miehe_split

TensorEigen(elem, E, Eigenvalue);
TensorRotation(elem, E, Eigenvector);

E_plus = TensorZero(E_plus);

for (m = 1; m <= DIM; m++)
{
    if (TensorGetVal1(Eigenvalue,m) > 0.0)
    {
        for (i = 1; i <= DIM; i++)
        {
            for (j = 1; j <= DIM; j++)
            {
                TensorAddVal2(E_plus, i, j,
                    TensorGetVal1(Eigenvalue,m)
                  * TensorGetVal2(Eigenvector,i,m)
                  * TensorGetVal2(Eigenvector,j,m));
            }
        }
    }
}


if (axial && TensorGetVal1(Eigenvalue,3) > 0.0)
{
    TensorAddVal2(E_plus, 3, 3,
        TensorGetVal1(Eigenvalue,3)
      * TensorGetVal2(Eigenvector,3,3)
      * TensorGetVal2(Eigenvector,3,3));
}

E_minus = TensorSub(E, E_plus, E_minus);
    
#endif

/*Solid velocity velo_S, Liquid velocity velo_L */

for (m=1; m<=DIM; m++)
{
	velo_S[Xidx+m]  = 0.0;

	jpos = 0;
	for (j = 0; j<nodes_an_u; j++)
	{
		velo_S[Xidx+m] += val_an_u[j]*VectorGetVal(up,jpos+Uidx+m);
		jpos += NodeDofs (ElemNode(elem,j));
	}
	
	velo_L[Xidx+m]  = 0.0;

	jpos = 0;
	for (j = 0; j<nodes_an_v_L; j++)
	{
		velo_L[Xidx+m] += val_an_v_L[j]*VectorGetVal(u,jpos+VLidx+m);

		jpos += NodeDofs (ElemNode(elem,j));
	}
}


/*div_velo_S*/

	div_velo_S  = 0.0;

	jpos = 0;

	for (j=0; j<nodes_an_u; j++)
	{
		for (m=1; m<=DIM; m++)

		{
		div_velo_S += der_an_u[j][Xidx+m]*VectorGetVal(up,jpos+Uidx+m);
		}

		if (axial)
		div_velo_S +=  val_an_u[j] * VectorGetVal(up,jpos+Uidx+1) / position[X]; 

	jpos += NodeDofs(ElemNode(elem, j));
	}

/*p, grad_p*/

    p	   = 0.0;
    grad_p = TensorZero(grad_p);
    
    jpos   = 0;
    for (j=0; j<nodes_an_p; j++)
    {
		p += val_an_p[j]*VectorGetVal(u,jpos+Ppos);

		for (m=1; m<=DIM; m++)
		{
			TensorAddVal1(grad_p, m, der_an_p[j][Xidx+m]*VectorGetVal(u,jpos+Ppos)); //#define VectorGetVal(v,i)	( (v)->ve[(i)-1])!!!!
		}
		
		jpos += NodeDofs(ElemNode(elem, j));
		}
/*____________ Compute standard TPM relations______________________*/
	n_S 	= MAT_nS_0S/det_F;
	
	n_L 	= 1-n_S;

  gamma_LR = MAT_rho_LR_0* MAT_Grav;
	
	coef	= n_L * n_L * gamma_LR / MAT_k_L;
	
	mu_L_new= MAT_mu_L*n_L;

/*History of positive strain energy */
tr_E = TensorInv1(E);
#ifdef miehe_split
	
#if (DIM == 2)
if (axial)
{
    nd = 3;
}
#endif

Cur_H = 0.0;

if (tr_E > 0.0)
{
    Cur_H += MAT_lambda * pow(tr_E, 2) / 2.0;
}

for (j = 1; j <= nd; j++)
{
    if (TensorGetVal1(Eigenvalue,j) > 0.0)
    {
        Cur_H += MAT_mu * pow(TensorGetVal1(Eigenvalue,j), 2);
    }
}

#else
	Cur_H = MAT_lambda * pow(TensorInv1(E),2) / 2 + MAT_mu * TensorSProd(E,E);
#endif

/*Set initial value of MAT_H_0 if current energy is lower*/

#ifdef SET_H_0
    if (Cur_H < MAT_H_0)
    Cur_H  = MAT_H_0;
#endif
    hist_old = ElemHistOld(elem, q);
    Hist_H = hist_old[VAR_MAX];
        
    if (Hist_H < Cur_H)
    Hist_H = Cur_H;
       
    hist_new = ElemHistNew(elem, q);
    hist_new[VAR_MAX] = Hist_H;

if (hist_new[VAR_MAX]<hist_old[VAR_MAX])
return FALSE;

/*Phase-filed parameter PFV, its time derivative dot_PFV and its gradient grad_PFV*/

	PFV		= 0.0;

	dot_PFV	= 0.0;

	grad_PFV = TensorZero(grad_PFV);

	jpos   = 0;

	for (j = 0; j<nodes_an_PFV; j++)
	{
		PFV		+= val_an_PFV[j] * VectorGetVal(u,jpos+PFVpos);

		dot_PFV	+= val_an_PFV[j] * VectorGetVal(up,jpos+PFVpos);

		for (m = 1; m<=DIM; m++)
		{
			TensorAddVal1(grad_PFV, m, der_an_PFV[j][Xidx+m]*VectorGetVal(u, jpos+PFVpos));
			}			

		jpos += NodeDofs (ElemNode(elem, j));
		}

	
/*T, (T_plus, T_minus, TL)*/
#ifdef miehe_split
	if (tr_E>0)

	{

    T_plus = TensorAddMltS2(2*MAT_mu, E_plus, MAT_lambda*tr_E, Id_, T_plus);

    T_minus = TensorMltS(E_minus, 2*MAT_mu, T_minus);

	}

else

	{

    T_plus = TensorMltS(E_plus, 2*MAT_mu, T_plus);

	T_minus = TensorAddMltS2(2*MAT_mu, E_minus, MAT_lambda*tr_E,  Id_, T_minus);

	}

    T = TensorAddMltS1((pow(1-PFV,2)+MAT_Phase_eta), T_plus, T_minus, T);

#else
	T = TensorAddMltS2(2 * MAT_mu * (pow(1-PFV,2)+MAT_Phase_eta), E, MAT_lambda * TensorInv1(E) * (pow(1-PFV,2)+MAT_Phase_eta),  Id_, T);
#endif


TL = TensorAddMltS2(2 * mu_L_new * pow(PFV,2), DL, 0,  Id_, TL);

/*Set internal variables*/

 	ElemSetVar(elem, q, VAR_SIG11, TensorGetVal2(T, 1, 1)-p);
	ElemSetVar(elem, q, VAR_SIG12, TensorGetVal2(T, 1, 2));
	ElemSetVar(elem, q, VAR_SIG22, TensorGetVal2(T, 2, 2)-p);
	ElemSetVar(elem, q, VAR_SIG33, TensorGetVal2(T, 3, 3)-p);
#if (DIM == 3)
	ElemSetVar(elem, q, VAR_SIG13, TensorGetVal2(T, 1, 3));
	ElemSetVar(elem, q, VAR_SIG23, TensorGetVal2(T, 2, 3));
#endif /* DIM */   


	ElemSetVar(elem, q, VAR_EPS11, TensorGetVal2(E, 1, 1));
	ElemSetVar(elem, q, VAR_EPS12, TensorGetVal2(E, 1, 2));
	ElemSetVar(elem, q, VAR_EPS22, TensorGetVal2(E, 2, 2));
	ElemSetVar(elem, q, VAR_EPS33, TensorGetVal2(E, 3, 3));
#if (DIM == 3)                                   
	ElemSetVar(elem, q, VAR_EPS13, TensorGetVal2(E, 1, 3));
	ElemSetVar(elem, q, VAR_EPS23, TensorGetVal2(E, 2, 3));
#endif /* DIM */ 

/* Elastic energy */

	#ifdef miehe_split
	ElemSetVar(elem, q, VAR_WSPOS, MAT_lambda * pow(0.5*(tr_E+sqrt(tr_E*tr_E)),2) / 2 + MAT_mu * TensorSProd(E_plus,E_plus));
	ElemSetVar(elem, q, VAR_WSNEG, MAT_lambda * pow(0.5*(tr_E-sqrt(tr_E*tr_E)),2) / 2 + MAT_mu * TensorSProd(E_minus,E_minus));
	#endif


	ElemSetVar(elem, q, VAR_TSE11, TensorGetVal2(T, 1, 1));
	ElemSetVar(elem, q, VAR_TSE12, TensorGetVal2(T, 1, 2));
	ElemSetVar(elem, q, VAR_TSE22, TensorGetVal2(T, 2, 2));
	ElemSetVar(elem, q, VAR_TSE33, TensorGetVal2(T, 3, 3));
#if (DIM == 3)
	ElemSetVar(elem, q, VAR_TSE13, TensorGetVal2(T, 1, 3));
	ElemSetVar(elem, q, VAR_TSE23, TensorGetVal2(T, 2, 3));
#endif /* DIM */


ElemSetVar(elem, q, VAR_TIME, t);

/*_________ Residual of mixture volume balance ______________________*/

    ipos = 0;
    
    for (i=0; i<nodes_te_MaM; i++)
    {

		kres = 0.0;
/*_________ Pressure velocity term ______________________*/		
		   kres += div_velo_S * val_te_MaM[i];

/*_________ Seepage term ______________________*/

		for (m=1; m<=DIM; m++)

		kres -= der_te_MaM[i][Xidx+m] *  n_L * (velo_L[Xidx+m] - velo_S[Xidx+m]);

		VectorAddVal(*res, ipos+MaMpos, kres*factor);
		
		ipos += NodeDofs(ElemNode(elem, i));

	}


/*________ Residual of the mixture momentum balance _________________*/

	ipos = 0.0;

	for (i=0; i<nodes_te_MoM; i++)
	{
		for (m=1; m<=DIM; m++)
		{
			kres = 0.0;
			
			for (n=1; n<=DIM; n++)
			{
/*______________Solid extra stresses ______________________*/
				kres += der_te_MoM[i][Xidx+n] * TensorGetVal2(T,m,n);


/*______________Liquid extra stresses ______________________*/
				kres += der_te_MoM[i][Xidx+n] * TensorGetVal2(TL,m,n);	
			}

/*______________Pressure term __________________*/

#ifdef pressure_divergence_term
			kres -= der_te_MoM[i][Xidx+m] * p;
#else
			kres += val_te_MoM[i] * TensorGetVal1(grad_p,m);
#endif
				if (axial && m ==1)
				{
				
#ifdef pressure_divergence_term

				kres += val_te_MoM[i]/ position[X] * (TensorGetVal2(T,3,3) + TensorGetVal2(TL,3,3)  - p)  ; 

#else
				kres += val_te_MoM[i]/ position[X] * (TensorGetVal2(T,3,3) + TensorGetVal2(TL,3,3) ); 

#endif
				}

		VectorAddVal(*res, ipos+MoMidx+m, kres*factor);
	}

	ipos += NodeDofs(ElemNode(elem, i));
}


/*_______ residual of the momentum balance of liquid __________________*/
    
    ipos = 0;
    
    for (i=0; i<nodes_te_MoL; i++)
    {
		for (m=1; m<=DIM; m++)
		{
			kres = 0.0;

/*______________Liquid extra stresses ______________________*/

	for (n=1; n<=DIM; n++)

		{
			kres += der_te_MoL[i][Xidx+n] * TensorGetVal2(TL,m,n);
		}

		if (axial && m ==1)
		{
			kres += val_te_MoL[i]/ position[X] * TensorGetVal2(TL,3,3);
		}
/*______________pressure term __________________*/		
			kres += val_te_MoL[i] * n_L * TensorGetVal1(grad_p,m);

/*______________Darcy term __________________*/		

#ifdef COI
	if (!(tr_E>0))
		{
/*______________Darcy term for closed fractures __________________*/
			kres += val_te_MoL[i] * coef * (velo_L[Xidx+m] - velo_S[Xidx+m]);
		}

	else

		{
/*______________Darcy term for open fractures __________________*/
			kres += val_te_MoL[i] * (1 - PFV) * (1 - PFV) * coef * (velo_L[Xidx+m] - velo_S[Xidx+m]);
		}
#else
/*______________Darcy term if COI == NULL __________________*/
			kres += val_te_MoL[i] * (1 - PFV) * (1 - PFV) * coef * (velo_L[Xidx+m] - velo_S[Xidx+m]);
#endif

			VectorAddVal(*res, ipos+MoLidx+m, kres*factor);
		}

	ipos += NodeDofs(ElemNode(elem, i));
}
		


/*___ Residual of phase-field evolution equation________________________________*/
    
    ipos = 0;

    for (i = 0; i<nodes_te_PhEvol; i++)
    {
		kres = 0.0;
/*______________Phase-Field velocity term __________________*/
		kres += val_te_PhEvol[i] * MAT_Phase_M * dot_PFV;

/*______________Phase-field history term __________________*/
		kres += val_te_PhEvol[i] * 2 * Hist_H * (PFV-1);

/*______________Phase-field term__________________*/
		kres += val_te_PhEvol[i] * (MAT_Phase_G/MAT_Phase_eps) * PFV;

/*______________Phase-field gradient term__________________*/
		for (m = 1; m<=DIM; m++)
		{
			kres += der_te_PhEvol[i][Xidx+m] * (MAT_Phase_G * MAT_Phase_eps) * TensorGetVal1(grad_PFV,m);
		}
		
		VectorAddVal(*res, ipos+PhEvolpos, kres*factor);
		
		ipos += NodeDofs(ElemNode(elem,i));
		}
	}
  return TRUE;	  
}
	
/*===========================================================================*\
 *------------- TangentU --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TangentU	- Determine tangent at element level	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Additional information				     *
 *		t	  (i  ) - Time t				     *
 *		u	  (i  ) - Vector of unknowns		     *
 *		up	  (i  ) - Vector of derivatives		     *
 *		tan	  (i/o) - Tangent matrix			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *chenyipf.c:742:1: error: unknown type name ‘define’

 * Revisions  : 08-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	TangentU(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PMatrix        *tan)
{

TBool	axial;				/* Axisymmetry?	     */
TIndex	count;				/* Number of quadrature points  */
TIndex	i, j, q;			/* Loop counters	     */
TIndex	k, l, m, n;			/* Loop counters	     */
TIndex	ipos, jpos;			/* Position counters	     */
TIndex	order;				/* Integration order index*/

TValue	weight	=0.0;				/* Quadrature point: weight  */
TValue	jacobian=0.0;				/* Quadrature point: Jacobian determinant*/

TCoord	position;			/* Quadrature point: position */
TCoord	local;				/* Quadrature point: local position*/

TCoord	velo_S;
TCoord	velo_L;


TValue	Kstiff	=0.0;				/* Stiffness matrix K      */
TValue	factor	=0.0;				/* Node weighting factor  */
TValue	det_F	=0.0;				/* determinant of the deformation gradient*/  
TValue div_velo_S = 0.0; 
TValue	n_S		=0.0;				/* porosity		*/
TValue	n_L		=0.0;				/* porosity								  */
TValue 	gamma_LR	= 0.0;      /*Specific weight of fluid*/			 				  
TValue  PFV		=0.0;				/*Order parameter     	 				  */
TValue	Hist_H = 0.0;
TValue	coef	=0.0;
TValue	mu_L_new=0.0;
TValue	p			=0.0;		/* Porenfluiddruck	     */
	

PValue	hist_new;


TValue	tr_E;		

 
#define c4(i,j,k,l)    TensorGetVal4(C4,i,j,k,l)
#define c4sym(i,j,k,l) TensorGetVal4(C4sym,i,j,k,l)

#define e(i)     TensorGetVal1(Eigenvalue,i)
#define r(i,j)   TensorGetVal2(Eigenvector,i,j)


#define d4(i,j,k,l)    TensorGetVal4(D4,i,j,k,l)
#define d4sym(i,j,k,l) TensorGetVal4(D4sym,i,j,k,l)


/*___ Clear result ______________________________________________*/

  if (! (info->flags & IF_NoClear))
  {
	   MatrixZero(*tan);
	   }

  /*___ Initialisation _____________________________________________________*/

  Return((elem->phys->init), ("Physik ist nicht initialisiert"), FALSE);
  Return((elem->phys->mat ), ("Material-Parameter fehlen"), FALSE);
  Assert((elem->hist[0]   ), ("History-Variablen sind nicht allokiert"));

  axial = ShapeTrans(elem->shape)->axial;

/*_ Assign DOFs and field pointers, initialise material */

  InitDofs(elem);
  
/*___ Integration loop over all Gauss points ___________________*/

  order = 0;							 /* Use standard order  */
  
  count = ElemGaussCount(elem, order);	 /* Number of quadrature points   */
  
  for (q=0; q<count; q++)				 /* Iterate over all (integration) */
  {
/*___ Evaluate shape functions at Gauss point ________________________*/

    ElemGaussPoint(elem, order, q, local, &weight); /* Quadrature point*/

    if (!ShapeEval(elem, TRUE, local, position, &jacobian, value, deriv))
    {
		return FALSE;
		}

    factor = weight * jacobian;			/* Quadrature weight * area   */


/*Solid strain tensor */

E = SymGradDof(elem,u,nodes_an_u,UXpos, val_an_u, der_an_u, E);

/*Deformation velocity of the liquid */

DL= SymGradDof(elem,u,nodes_an_v_L,VLXpos, val_an_v_L, der_an_v_L, DL);


/*F, detF*/

F	  = DefGradRotSym(elem,val_an_u ,der_an_u, nodes_an_u, u, F);

det_F = TensorDet(F);

 /*Eignenvalue (Eigenvector, E_plus, E_minus)*/
#ifdef miehe_split

TensorEigen(elem, E, Eigenvalue);
TensorRotation(elem, E, Eigenvector);

E_plus = TensorZero(E_plus);

for (m = 1; m <= DIM; m++)
{
    if (TensorGetVal1(Eigenvalue,m) > 0.0)
    {
        for (i = 1; i <= DIM; i++)
        {
            for (j = 1; j <= DIM; j++)
            {
                TensorAddVal2(E_plus, i, j,
                    TensorGetVal1(Eigenvalue,m)
                  * TensorGetVal2(Eigenvector,i,m)
                  * TensorGetVal2(Eigenvector,j,m));
            }
        }
    }
}


if (axial && TensorGetVal1(Eigenvalue,3) > 0.0)
{
    TensorAddVal2(E_plus, 3, 3,
        TensorGetVal1(Eigenvalue,3)
      * TensorGetVal2(Eigenvector,3,3)
      * TensorGetVal2(Eigenvector,3,3));
}

E_minus = TensorSub(E, E_plus, E_minus);
    
#endif
    
/*Solid velocity velo_S, Liquid velocity velo_L */

for (m=1; m<=DIM; m++)
{
	velo_S[Xidx+m]  = 0.0;

	jpos = 0;
	for (j = 0; j<nodes_an_u; j++)
	{
		velo_S[Xidx+m] += val_an_u[j]*VectorGetVal(up,jpos+Uidx+m);
		jpos += NodeDofs (ElemNode(elem,j));
	}
	
	velo_L[Xidx+m]  = 0.0;

	jpos = 0;
	for (j = 0; j<nodes_an_v_L; j++)
	{
		velo_L[Xidx+m] += val_an_v_L[j]*VectorGetVal(u,jpos+VLidx+m);

		jpos += NodeDofs (ElemNode(elem,j));
	}
}

/*div_velo_S*/

	div_velo_S  = 0.0;

	jpos = 0;

	for (j=0; j<nodes_an_u; j++)
	{
		for (m=1; m<=DIM; m++)

		{
		div_velo_S += der_an_u[j][Xidx+m]*VectorGetVal(up,jpos+Uidx+m);
		}

		if (axial)
		div_velo_S += val_an_u[j] * VectorGetVal(up,jpos+Uidx+1) / position[X]; 

	jpos += NodeDofs(ElemNode(elem, j));
	}

/*p, grad_p*/

    p	   = 0.0; 
    grad_p = TensorZero(grad_p);
    
    jpos   = 0;
    for (j=0; j<nodes_an_p; j++)
    {
		p += val_an_p[j]*VectorGetVal(u,jpos+Ppos);

		for (m=1; m<=DIM; m++)
		{
			TensorAddVal1(grad_p, m, der_an_p[j][Xidx+m]*VectorGetVal(u,jpos+Ppos));
		}
		
		jpos += NodeDofs(ElemNode(elem, j));
	}
/*____________ Compute standard TPM relations______________________*/
	n_S 	= MAT_nS_0S/det_F;

	n_L 	= 1-n_S;

  gamma_LR = MAT_rho_LR_0* MAT_Grav;

	coef	= n_L * n_L * gamma_LR / MAT_k_L;
	mu_L_new= MAT_mu_L*n_L;

/*Hist_H*/

hist_new = ElemHistNew(elem, q);
Hist_H = hist_new[VAR_MAX];

/*Phase-Field variable */

	PFV	= 0.0;
     
    jpos	= 0.0;
    
    for (j = 0; j<nodes_an_PFV; j++)
    {
		PFV += val_an_PFV[j]*VectorGetVal(u,jpos+PFVpos);
		
		jpos += NodeDofs (ElemNode(elem, j));
	}
  
tr_E = TensorInv1(E);	

/*T_plus, T_minus, TL*/
#ifdef miehe_split


	
if (tr_E>0)
	{

   	 	T_plus = TensorAddMltS2(2*MAT_mu, E_plus, MAT_lambda*tr_E,  Id_, T_plus);

    	T_minus = TensorMltS(E_minus, 2*MAT_mu, T_minus);
	}


else

	{

    T_plus = TensorMltS(E_plus, 2*MAT_mu, T_plus);

	T_minus = TensorAddMltS2(2*MAT_mu, E_minus, MAT_lambda*tr_E,  Id_, T_minus);

	}

	T = TensorAddMltS1((pow(1-PFV,2)+MAT_Phase_eta), T_plus, T_minus, T);

#else

	T = TensorAddMltS2(2 * MAT_mu * (pow(1-PFV,2)+MAT_Phase_eta), E, MAT_lambda * TensorInv1(E) * (pow(1-PFV,2)+MAT_Phase_eta),  Id_, T);

#endif


TL = TensorAddMltS2(2 * mu_L_new, DL, 0,  Id_, TL);


/*C4, C4symm, D4, D4symm*/
#ifdef miehe_split

ComputeGplusGminus(elem,Eigenvalue,Eigenvector,G_plus,G_minus);

C4 = TensorAddMltS2((pow(1-PFV,2)+MAT_Phase_eta)*2*MAT_mu,G_plus,2*MAT_mu,G_minus, C4);
	
if (tr_E>0)

C4 = TensorAddMltS1((pow(1-PFV,2)+MAT_Phase_eta)*MAT_lambda, Id4S_,C4, C4);

else

C4 = TensorAddMltS1(MAT_lambda, Id4S_,C4, C4);

#else

C4 = TensorAddMltS2(2*MAT_mu, Id4_, MAT_lambda, Id4S_, C4);

#endif

C4sym = TensorAddMltS2(0.5, C4, 0.5, TensorTrans(C4, 3, 4, C4sym), C4sym);

 
D4 = TensorAddMltS2(2*mu_L_new, Id4_, 0, Id4S_, D4);

D4sym = TensorAddMltS2(0.5, D4, 0.5, TensorTrans(D4, 3, 4, D4sym), D4sym);



/*_______________ Tangent of volume balance of the mixture... _____________*/
	
/*_____________________ ... with respect to v_L __________________________*/

	ipos = 0;
	
	for (i=0; i<nodes_te_MaM; i++)
	{
		
		jpos = 0;
		
		for (j=0; j<nodes_an_v_L; j++)

		{
/*_________ Seepage term ______________________*/
			for (m=1; m<=DIM; m++)

			{
				Kstiff = 0.0;
				
				Kstiff -=  n_L * val_an_v_L[j] * der_te_MaM[i][Xidx+m];
				
				MatrixDenseAddVal(*tan, ipos+MaMpos, jpos+VLidx+m, Kstiff*factor);
			}
			
		jpos += NodeDofs(ElemNode(elem, j));
		}
		
	ipos += NodeDofs(ElemNode(elem, i));

	}


/*_____________ Tangent of the mixture momentum balance...___________________*/

/*___________________...with respect to u_s _____________________________*/
    ipos = 0;

    for (i=0; i<nodes_te_MoM; i++)
    {
		jpos = 0;
		
		for (j=0; j<nodes_an_u; j++)
		{
			for (m=1; m<=DIM; m++)
			{
				
				for (n=1; n<=DIM; n++)
				{
					Kstiff = 0;
					
					for (k=1; k<=DIM; k++)
					for (l=1; l<=DIM; l++)
					{
/*______________Solid extra stresses --> Conti. tangent ______________________*/
#ifdef miehe_split
						Kstiff += der_te_MoM[i][Xidx+k] * der_an_u[j][Xidx+l] * c4sym(m, k, n, l);
#else
						Kstiff += der_te_MoM[i][Xidx+k] * der_an_u[j][Xidx+l] * (pow(1-PFV,2)+MAT_Phase_eta) * c4sym(m, k, n, l);
#endif
					}


/*______________Solid extra stresses, axis symmetric contributions ______________________*/

if (axial)
{
#ifdef miehe_split

    TValue Ni_div_r = val_te_MoM[i] / position[X];
    TValue Nj_div_r = val_an_u[j]   / position[X];

    if (n == 1)
    {
        for (k = 1; k <= DIM; k++)
        {
            Kstiff += der_te_MoM[i][Xidx+k] * c4sym(m,k,3,3) * Nj_div_r;
        }
    }

    
    if (m == 1)
    {
        for (l = 1; l <= DIM; l++)
        {
            Kstiff += Ni_div_r * c4sym(3,3,n,l) * der_an_u[j][Xidx+l];
        }
    }

    if (m == 1 && n == 1)
    {
        Kstiff += Ni_div_r * c4sym(3,3,3,3) * Nj_div_r;
    }

#else

    TValue Ni_div_r = val_te_MoM[i] / position[X];
    TValue Nj_div_r = val_an_u[j]   / position[X];

    if (n == 1)
    {
        for (k = 1; k <= DIM; k++)
        {
            Kstiff += der_te_MoM[i][Xidx+k] * (pow(1.0 - PFV, 2) + MAT_Phase_eta) * c4sym(m,k,3,3) * Nj_div_r;
        }
    }


    if (m == 1)
    {
        for (l = 1; l <= DIM; l++)
        {
            Kstiff += Ni_div_r * (pow(1.0 - PFV, 2) + MAT_Phase_eta) * c4sym(3,3,n,l) * der_an_u[j][Xidx+l];
        }
    }

    if (m == 1 && n == 1)
    {
        Kstiff += Ni_div_r * (pow(1.0 - PFV, 2) + MAT_Phase_eta) * c4sym(3,3,3,3) * Nj_div_r;
    }

#endif
}

					MatrixDenseAddVal(*tan, ipos+MoMidx+m, jpos+Uidx+n, Kstiff*factor);
					}
				}
				
			jpos += NodeDofs(ElemNode(elem, j));
			}
			
		ipos += NodeDofs(ElemNode(elem, i));
		}

/*____________________ ...with respect to v_L ___________________________*/

ipos = 0;

for (i = 0; i < nodes_te_MoM; i++)
{
    jpos = 0;

    for (j = 0; j < nodes_an_v_L; j++)
    {
        for (m = 1; m <= DIM; m++)
        {
            for (n = 1; n <= DIM; n++)
            {
                Kstiff = 0.0;

                for (k = 1; k <= DIM; k++)
                {
                    for (l = 1; l <= DIM; l++)
                    {
                        
                        Kstiff += der_te_MoM[i][Xidx+k] * pow(PFV, 2) * d4sym(m,k,n,l) * der_an_v_L[j][Xidx+l];
                    }
                }
/*______________Liquid extra stresses, axis symmetric contributions ______________________*/

                if (axial)
                {
                    TValue Ni_div_r = val_te_MoM[i] / position[X];
                    TValue Nj_div_r = val_an_v_L[j] / position[X];

                    if (n == 1)
                    {
                        for (k = 1; k <= DIM; k++)
                        {
                            Kstiff += der_te_MoM[i][Xidx+k] * pow(PFV, 2) * d4sym(m,k,3,3) * Nj_div_r;
                        }
                    }

                    if (m == 1)
                    {
                        for (l = 1; l <= DIM; l++)
                        {
                            Kstiff += Ni_div_r * pow(PFV, 2) * d4sym(3,3,n,l) * der_an_v_L[j][Xidx+l];
                        }
                    }

                    if (m == 1 && n == 1)
                    {
                        Kstiff += Ni_div_r * pow(PFV, 2) * d4sym(3,3,3,3) * Nj_div_r;
                    }
                }

                MatrixDenseAddVal(*tan, ipos + MoMidx + m, jpos + VLidx  + n, Kstiff * factor);
            }
        }

        jpos += NodeDofs(ElemNode(elem, j));
    }

    ipos += NodeDofs(ElemNode(elem, i));
}


/*____________________ ...with respect to p _____________________________*/

	ipos = 0;
	
	for (i=0; i<nodes_te_MoM; i++)
	{
		
		jpos = 0;
		
		for (j=0; j<nodes_an_p; j++)
		{
			
			for (m=1; m<=DIM; m++)
			{
				Kstiff = 0.0;
				
/*______________Pressure term __________________*/
  #ifdef pressure_divergence_term

		Kstiff -= der_te_MoM[i][Xidx+m] * val_an_p[j];

		if (axial && m == 1)

		{
   			Kstiff += - val_te_MoM[i] * val_an_p[j] / position[X];
		}

  #else

		Kstiff += val_te_MoM[i] * der_an_p[j][Xidx+m];

  #endif
			
				MatrixDenseAddVal(*tan,ipos+MoMidx+m, jpos+Ppos,Kstiff*factor);
				}
				
			jpos += NodeDofs(ElemNode(elem, j));
			}
			
		ipos += NodeDofs(ElemNode(elem, i));
		}

/*____________________ ...with respect to PFV ___________________________*/
	
	ipos = 0;
	
	for (i=0; i<nodes_te_MoM; i++)
	{
		
		jpos = 0;
		
		for (j=0; j<nodes_an_PFV; j++)
		{
			
			for (m=1; m<=DIM; m++)
			{
				Kstiff = 0.0;
				
				for (n=1; n<=DIM; n++)
					{

#ifdef miehe_split
/*______________Solid extra stresses ______________________*/
					Kstiff += der_te_MoM[i][Xidx+n] * TensorGetVal2(T_plus,m,n) * 2 * (PFV-1) * val_an_PFV[j];
#else
					Kstiff += der_te_MoM[i][Xidx+n] * 2 * (PFV-1) * TensorGetVal2(T,m,n)  * val_an_PFV[j] / (pow(PFV-1,2) + MAT_Phase_eta); //Divided by pow(PFV-1,2) because T includes this factor aslready! 
#endif
					}
					
								
				for (n=1; n<=DIM; n++)

					{
/*______________Liquid extra stresses ______________________*/
					Kstiff += der_te_MoM[i][Xidx+n] * val_an_PFV[j] * TensorGetVal2(TL,m,n) * 2 * PFV;
					}

/*______________Extra stresses, axis symmetric contributions ______________________*/
					if (axial && m == 1)
						{
#ifdef miehe_split
   					 Kstiff += val_te_MoM[i] * val_an_PFV[j] * ( 2.0*(PFV-1.0) * TensorGetVal2(T_plus,3,3) + 2.0*PFV * TensorGetVal2(TL,    3,3) ) / position[X];
#else
             Kstiff += val_te_MoM[i] * val_an_PFV[j] * (( 2.0*(PFV-1.0) * TensorGetVal2(T, 3,3) / (pow(PFV-1,2) + MAT_Phase_eta)) + 2.0*PFV        * TensorGetVal2(TL,3,3) ) / position[X];
#endif
					}
 				MatrixDenseAddVal(*tan,ipos+MoMidx+m, jpos+PFVpos,Kstiff*factor);
				}
				
			jpos += NodeDofs(ElemNode(elem, j));
			}
			
		ipos += NodeDofs(ElemNode(elem, i));
		}

/*______________ Tangent of the liquid momentum balance... ___________________________*/

/*____________________ ...with respect to v_L ___________________________*/

ipos = 0;

for (i = 0; i < nodes_te_MoL; i++)
{
    jpos = 0;

    for (j = 0; j < nodes_an_v_L; j++)
    {
        for (m = 1; m <= DIM; m++)
        {
            for (n = 1; n <= DIM; n++)
            {
                Kstiff = 0.0;

                for (k = 1; k <= DIM; k++)
                {
                    for (l = 1; l <= DIM; l++)
                    {
/*______________Liquid extra stresses ______________________*/
                        Kstiff += der_te_MoL[i][Xidx+k] * pow(PFV, 2) * d4sym(m,k,n,l) * der_an_v_L[j][Xidx+l];
                    }
                }
/*______________Liquid extra stresses, axis symmetric contributions ______________________*/
                if (axial)
                {
                    TValue Ni_div_r = val_te_MoL[i] / position[X];
                    TValue Nj_div_r = val_an_v_L[j] / position[X];


                    if (n == 1)
                    {
                        for (k = 1; k <= DIM; k++)
                        {
                            Kstiff += der_te_MoL[i][Xidx+k] * pow(PFV, 2) * d4sym(m,k,3,3) * Nj_div_r;
                        }
                    }

                    if (m == 1)
                    {
                        for (l = 1; l <= DIM; l++)
                        {
                            Kstiff += Ni_div_r * pow(PFV, 2) * d4sym(3,3,n,l) * der_an_v_L[j][Xidx+l];
                        }
                    }

                    if (m == 1 && n == 1)
                    {
                        Kstiff += Ni_div_r * pow(PFV, 2) * d4sym(3,3,3,3) * Nj_div_r;
                    }
                }

#ifdef COI
                if (!(tr_E > 0))
                {
                    if (m == n)
                    {
                        /* Darcy term for closed fractures */
                        Kstiff += val_te_MoL[i] * coef * val_an_v_L[j];
                    }
                }
                else
                {
                    if (m == n)
                    {
                        /* Darcy term for open fractures */
                        Kstiff += val_te_MoL[i] * (1.0 - PFV) * (1.0 - PFV) * coef * val_an_v_L[j];
                    }
                }
#else
                if (m == n)
                {

                    Kstiff += val_te_MoL[i] * (1.0 - PFV) * (1.0 - PFV) * coef * val_an_v_L[j];
                }
#endif

                MatrixDenseAddVal(*tan, ipos + MoLidx + m, jpos + VLidx  + n,  Kstiff * factor);
            }
        }

        jpos += NodeDofs(ElemNode(elem, j));
    }

    ipos += NodeDofs(ElemNode(elem, i));
}


/*_____________________ ...with respect to p ____________________________*/

	ipos = 0;
		
	for (i=0; i<nodes_te_MoL; i++)
	{
		jpos = 0;
		
		for (j=0; j<nodes_an_p; j++)
		{
			for (m=1; m<=DIM; m++)
			{
				Kstiff = 0.0;
/*______________pressure term __________________*/	
				Kstiff += val_te_MoL[i] * n_L * der_an_p[j][Xidx+m];

				MatrixDenseAddVal(*tan, ipos+MoLidx+m, jpos+Ppos, Kstiff * factor);
			}
			
		jpos += NodeDofs(ElemNode(elem, j));
		}
		
	ipos += NodeDofs(ElemNode(elem, i));
	}
	
/*_____________________ ...with respect to PFV ___________________________*/

	ipos = 0;
	
	for (i=0; i<nodes_te_MoL; i++)
	{
		
		jpos = 0;
		
		for (j=0; j<nodes_an_PFV; j++)
		{
			
			for (m=1; m<=DIM; m++)
			{
				Kstiff = 0.0;

#ifdef COI
				if (!(tr_E>0))
				{
/*______________Darcy term for closed fractures (No dependcy of PFV) __________________*/					
				}
				else
				{
					Kstiff -= val_te_MoL[i] * 2 * (1 - PFV) * coef * (velo_L[Xidx+m] - velo_S[Xidx+m]) * val_an_PFV[j];
				}
#else
				Kstiff -= val_te_MoL[i] * 2 * (1 - PFV) * coef * (velo_L[Xidx+m] - velo_S[Xidx+m]) * val_an_PFV[j];
#endif
									
				for (n=1; n<=DIM; n++)
				{
/*______________Liquid extra stresses __________________*/	
					Kstiff += der_te_MoL[i][Xidx+n] * val_an_PFV[j] * TensorGetVal2(TL,m,n) * 2 * PFV;

				}
/*______________Liquid extra stresses, axis symmetric contributions __________________*/	
				if (axial && m == 1)

				{

				Kstiff += val_te_MoL[i] * val_an_PFV[j] * 2.0*PFV * TensorGetVal2(TL, 3,3)  / position[X];

				}

				MatrixDenseAddVal(*tan, ipos+MoLidx+m, jpos+PFVpos, Kstiff * factor);
			}
			
		jpos += NodeDofs(ElemNode(elem, j));
		}
		
	ipos += NodeDofs(ElemNode(elem, i));
	}

 /*____________________ Tangent of the phase-field evolution equation... ____________________________*/

/*_____________________ ...with respect to PFV ___________________________*/
	ipos=0;
	
	for (i=0; i<nodes_te_PhEvol; i++)
	{
		jpos = 0;
		
		for (j=0; j<nodes_an_PFV; j++)
		{
			Kstiff = 0.0;
/*______________Phase-field history term + G/epsilon term __________________*/			

			Kstiff += val_an_PFV[j] * ( 2 * Hist_H + MAT_Phase_G/MAT_Phase_eps) * val_te_PhEvol[i];

			for (m=1; m<=DIM; m++)
			
/*______________Phase-field term__________________*/		

			Kstiff += der_te_PhEvol[i][Xidx+m] * MAT_Phase_G * MAT_Phase_eps * der_an_PFV[j][Xidx+m];
			
			
			MatrixDenseAddVal(*tan, ipos+PhEvolpos, jpos+PFVpos, Kstiff*factor);
			
			jpos += NodeDofs(ElemNode(elem, j));
		}
		
	ipos += NodeDofs(ElemNode(elem, i));
	}


  }
 return TRUE;  
}

/*===========================================================================*\
 *------------- TangentUP --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TangentUP	- Determine tangent at element level	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Additional information				     *
 *		t	  (i  ) - Time t				     *
 *		u	  (i  ) - Vector of unknowns		     *
 *		up	  (i  ) - Vector of derivatives		     *
 *		tan	  (i/o) - Tangent matrix			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 08-04-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	TangentUP(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PMatrix        *tan)
{

TBool axial;
TIndex	count;						/* Number of quadrature points  */
TIndex	i, j, q, m,n;					/* Loop counters	     */
TIndex	ipos, jpos;					/* Position counters	     */
TIndex	order;						/* Integration order index*/

TCoord	local;						/* Quadrature point: local position*/
TCoord	position;					/* Quadrature point: position */

/*new*/
TValue	factor	=0.0;				/* Node weighting factor  */
TValue	Mmas	=0.0;				/* Mass matrix M	     */
TValue	weight	=0.0;				/* Quadrature point: weight  */
TValue	jacobian=0.0;				/* Quadrature point: Jacobian determinant*/
TValue	PFV		=0.0;				/*Order parameter     	 				  */
TValue	det_F	=0.0;				/* determinant of the defor. gradient */  

TValue	n_S		=0.0;				/* solidity 						  */
TValue	n_L			=0.0;		/* porosity				  */
TValue 	gamma_LR	= 0.0;      /*Specific weight of fluid*/
TValue	mu_L_new	=0.0;		/* current liquid viscosity	     */
TValue	coef		=0.0;		/* n_F^2*gamma^fr/k_f*/
TValue	p			=0.0;		/* Porenfluiddruck	     */



TValue	tr_E = 0.0;		/*Trace of the solid strain tenosr / sum of the Eigenvalues*/


/*___ Clear result ______________________________________________*/

  if (! (info->flags & IF_NoClear))
  {
	  MatrixZero(*tan);
	  }

  /*___ Initialisation _____________________________________________________*/

Return((elem->phys->init), ("Physik ist nicht initialisiert"), FALSE);
Return((elem->phys->mat ), ("Material-Parameter fehlen"), FALSE);
Assert((elem->hist[0]   ), ("History-Variablen sind nicht allokiert"));

axial = ShapeTrans(elem->shape)->axial;
  
/*_ Assign DOFs and field pointers, initialise material */

  InitDofs(elem);

/*___ Integration loop over all Gauss points ___________________*/

order = 0;							 /* Use standard order  */

count = ElemGaussCount(elem, order);	 /* Number of quadrature points   */

for (q=0; q<count; q++)				 /* Iterate over all (integration) */
{
/*___ Evaluate shape functions at Gauss point ________________________*/

	ElemGaussPoint(elem, order, q, local, &weight);/* Quadrature point */

	if (!ShapeEval(elem, TRUE, local, position, &jacobian, value, deriv))
	return FALSE;

    factor = weight * jacobian;			 /* Quadrature weight * area  */

/*___ F, det_F __________________________________________*/

	F	  = DefGradRotSym(elem,val_an_u ,der_an_u, nodes_an_u, u, F);
	det_F = TensorDet(F);

/*___ Solid strain tensor __________________________________________*/

	E = SymGradDof(elem,u,nodes_an_u,UXpos, val_an_u, der_an_u, E);
/*p, grad_p*/

    p	   = 0.0;
    grad_p = TensorZero(grad_p);
    
    jpos   = 0;
    for (j=0; j<nodes_an_p; j++)
    {
		p += val_an_p[j]*VectorGetVal(u,jpos+Ppos);

		for (m=1; m<=DIM; m++)
		{
			TensorAddVal1(grad_p, m, der_an_p[j][Xidx+m]*VectorGetVal(u,jpos+Ppos));
		}
		
		jpos += NodeDofs(ElemNode(elem, j));
		}

/*_ Phase-Field variable ____________________________________*/

	PFV		= 0.0;
	
	jpos	= 0.0;
	
	for (j = 0; j<nodes_an_PFV; j++)
	{
		PFV += val_an_PFV[j]*VectorGetVal(u,jpos+PFVpos);
		
		jpos += NodeDofs (ElemNode(elem, j));
	}
/*____________ Compute standard TPM relations______________________*/
	n_S 	= MAT_nS_0S/det_F;

	n_L 	= 1-n_S;

    gamma_LR = MAT_rho_LR_0* MAT_Grav;
	
	coef	= n_L * n_L * gamma_LR / MAT_k_L;
	
	mu_L_new= MAT_mu_L*n_L;

/*______________ Tangent of mixture mass balance... ___________________________*/

/*_____________________...with respect to (u_S)'_S) __________________________*/

	ipos = 0;
	
	for (i=0; i<nodes_te_MaM; i++)
	{
		jpos = 0;
		
		for (j=0; j<nodes_an_u; j++)
		{
			for (m=1; m<=DIM; m++)
			{
				Mmas = 0.0;
/*_________ Solid velocity divergence term ______________________*/				

				Mmas += der_an_u[j][Xidx+m] * val_te_MaM[i] ;

				if (axial && m == 1)
				{

				  Mmas += val_an_u[j] * val_te_MaM[i] / position[X];
				}
/*_________ Seepage term ______________________*/				

				Mmas += n_L * val_an_u[j] * der_te_MaM[i][Xidx+m];
				
				MatrixDenseAddVal(*tan, ipos+MaMpos, jpos+Uidx+m, Mmas*factor);
				}
				
			jpos += NodeDofs(ElemNode(elem, j));
			}
			
		ipos += NodeDofs(ElemNode(elem, i));
		}


 /*______________ Tangent of the momentum balance of the liquid... ___________________________*/

 /*_____________________... with respect to (u_S)'_S) __________________________*/
	ipos = 0;
	
	for (i=0; i<nodes_te_MoL; i++)
	{
		jpos = 0;
		
		for (j=0; j<nodes_an_u; j++)
		{
			for (m=1; m<=DIM; m++)
			{

				 Mmas = 0.0;
				 
#ifdef COI
						tr_E = TensorInv1(E);
						if (!(tr_E>0))
						{

							
/*______________Darcy term for closed fractures __________________*/
							Mmas -= val_te_MoL[i] * coef * val_an_u[j];
						}
						
							else

							{
/*______________Darcy term for open fractures __________________*/
							Mmas -= val_te_MoL[i] * (1 - PFV) * (1 - PFV) * coef * val_an_u[j];
							}

#else
							

							
/*______________Darcy term if COI == NULL __________________*/
							Mmas -= val_te_MoL[i] * (1 - PFV) * (1 - PFV) * coef * val_an_u[j];
							
							
#endif

					MatrixDenseAddVal(*tan, ipos+MoLidx+m, jpos+Uidx+m, Mmas * factor);
				}
				jpos += NodeDofs(ElemNode(elem, j));
			}
			ipos += NodeDofs(ElemNode(elem, i));
		}
		
				


/*____________________ evolution equation ____________________________*/

/*_____________________ with respect to PFV ___________________________*/

	ipos = 0;
	
	for (i=0; i<nodes_te_PhEvol; i++)
	{
		jpos = 0;
		
		for (j=0; j<nodes_an_PFV; j++)
		{
			 Mmas = 0.0;
			 
			 Mmas += val_te_PhEvol[i] * val_an_PFV[j] * MAT_Phase_M;
			 
			 MatrixDenseAddVal(*tan, ipos+PhEvolpos, jpos+PFVpos, Mmas*factor);
			 
			 jpos += NodeDofs(ElemNode(elem, j));
			}
			
		ipos += NodeDofs(ElemNode(elem, i));
		}   
}
return TRUE;	  
  
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PoqiphasInit	  - Initialise physics functions      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 08-04-97	- written by Peter Ellsiepen		     *
 *		11-01-09	- assimilated by Hans-Uwe Rempler	     *
 *		26-08-10	- H.-U.R. Bugfix (MemSet)		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		PoqiphasInit()
{
  TPhysType	type;				/* Physics type		     */
  
  /*___ Register physics functions ________________________________________*/
  
  type = PhysDefine("poqiphas",			/* Name of physics	     */
		    12,			/* Number of material parameters  */
#if (DIM == 2)
		    100,				/* Number of internal variables  */
#else	/* DIM */
		    100,				/* Number of internal variables  */
#endif	/* DIM */
		    1,				/* Number of history variables  */
		    Initialize,			/* Initialisation	     */
		    Cleanup,			/* Free memory	     */
		    Residual,			/* Residual r = F(t,u,up)    */
		    TangentU,			/* Tangent K = dF/du	     */
		    TangentUP,          /* Tangent C = dF/dup	     */
            NULL);			    /* Tangent M = dF/dupp	     */

  
  /*___ Initialise working data _________________________________________*/
  
  MemSet(&DATA, 0, sizeof(TMatPoqiphasData));
  
  DATA.var.mu	  	= PhysMatDef(type, "mu"    , "Lame Konstante");
  DATA.var.lambda 	= PhysMatDef(type, "lambda", "Lame Konstante");
  DATA.var.mu_L	  	= PhysMatDef(type, "mu_L"    , "Lame Konstante for fluid");
  DATA.var.nS_0S  	= PhysMatDef(type, "nS_0S"  , "Anfangsvolumenanteil Festkoerpe");
  DATA.var.rho_LR_0 = PhysMatDef(type, "rho_LR_0", "Effektive Dichte Liquid");
  DATA.var.k_L    	= PhysMatDef(type, "k_L"  , "Darcy'scher Permeabilitaetsbeiwert");
  DATA.var.Phase_G	= PhysMatDef(type, "Phase_G"  , "Crack resistance");
  DATA.var.Phase_M	= PhysMatDef(type, "Phase_M"  , "mobility parameter");
  DATA.var.Phase_eta= PhysMatDef(type, "Phase_eta"  , "residual stiffness");
  DATA.var.Phase_eps= PhysMatDef(type, "Phase_eps"  , "smeared interface thickness");
  DATA.var.H_0			= PhysMatDef(type,"H_0","initial pseudo elastic potential");
  DATA.var.Grav		= PhysMatDef(type, "Grav"  , "gravitation parameter");

  /*___ Define internal variables _________________________________________*/
 
  VAR_SIG11 = -1;
  VAR_SIG22 = -1;
  VAR_SIG33 = -1;
  VAR_SIG12 = -1;
#if (DIM == 3)
  VAR_SIG13 = -1;
  VAR_SIG23 = -1;
#endif	/* DIM */

  VAR_EPS11 = -1;
  VAR_EPS22 = -1;
  VAR_EPS33 = -1;
  VAR_EPS12 = -1;
#if (DIM == 3)
  VAR_EPS13 = -1;
  VAR_EPS23 = -1;
#endif	/* DIM */


/* Total strains in tension */

  VAR_EPSPOS11 = -1;
  VAR_EPSPOS22 = -1;
  VAR_EPSPOS33 = -1;
  VAR_EPSPOS12 = -1;
#if (DIM == 3)
  VAR_EPSPOS13 = -1;
  VAR_EPSPOS23 = -1;
#endif  /* DIM */

  (void) PhysVarDef (type, VARNAME_EPSPOS11, VARNICK_EPSPOS11);
  (void) PhysVarDef (type, VARNAME_EPSPOS22, VARNICK_EPSPOS22);
  (void) PhysVarDef (type, VARNAME_EPSPOS33, VARNICK_EPSPOS33);
  (void) PhysVarDef (type, VARNAME_EPSPOS12, VARNICK_EPSPOS12);
#if (DIM == 3)        
  (void) PhysVarDef (type, VARNAME_EPSPOS13, VARNICK_EPSPOS13);
  (void) PhysVarDef (type, VARNAME_EPSPOS23, VARNICK_EPSPOS23);
#endif  /* DIM */

/* Total strains in compression*/

  VAR_EPSNEG11 = -1;
  VAR_EPSNEG22 = -1;
  VAR_EPSNEG33 = -1;
  VAR_EPSNEG12 = -1;
#if (DIM == 3)
  VAR_EPSNEG13 = -1;
  VAR_EPSNEG23 = -1;
#endif  /* DIM */

  (void) PhysVarDef (type, VARNAME_EPSNEG11, VARNICK_EPSNEG11);
  (void) PhysVarDef (type, VARNAME_EPSNEG22, VARNICK_EPSNEG22);
  (void) PhysVarDef (type, VARNAME_EPSNEG33, VARNICK_EPSNEG33);
  (void) PhysVarDef (type, VARNAME_EPSNEG12, VARNICK_EPSNEG12);
#if (DIM == 3)        
  (void) PhysVarDef (type, VARNAME_EPSNEG13, VARNICK_EPSNEG13);
  (void) PhysVarDef (type, VARNAME_EPSNEG23, VARNICK_EPSNEG23);
#endif  /* DIM */

/* Elastic energy */

  VAR_WSPOS     = -1;
  VAR_WSNEG     = -1;

  (void) PhysVarDef (type, VARNAME_WSPOS,     VARNICK_WSPOS);
  (void) PhysVarDef (type, VARNAME_WSNEG,     VARNICK_WSNEG);

  VAR_TSE11 = -1;
  VAR_TSE22 = -1;
  VAR_TSE33 = -1;
  VAR_TSE12 = -1;
#if (DIM == 3)
  VAR_TSE13 = -1;
  VAR_TSE23 = -1;
#endif	/* DIM */

/*Eigenvectors of the isotropic strain tensor (currently only for plane strain and axisymmetry for convenience) */

VAR_n_1_coeff_1 = -1 ;
VAR_n_1_coeff_2 = -1 ;
VAR_n_1_coeff_3 = -1 ;

VAR_n_2_coeff_1 = -1 ;
VAR_n_2_coeff_2 = -1 ;
VAR_n_2_coeff_3 = -1 ;

  VAR_TIME	   = -1;
/*new*/  
  
  (void)      PhysVarDef (type, VARNAME_TSE11, VARNICK_TSE11);
  (void)      PhysVarDef (type, VARNAME_TSE22, VARNICK_TSE22);
  (void)      PhysVarDef (type, VARNAME_TSE33, VARNICK_TSE33);
  (void)      PhysVarDef (type, VARNAME_TSE12, VARNICK_TSE12);
#if (DIM == 3)
  (void)      PhysVarDef (type, VARNAME_TSE13, VARNICK_TSE13);
  (void)      PhysVarDef (type, VARNAME_TSE23, VARNICK_TSE23);
#endif	/* DIM */

  (void)      PhysVarDef (type, VARNAME_SIG11, VARNICK_SIG11);
  (void)      PhysVarDef (type, VARNAME_SIG22, VARNICK_SIG22);
  (void)      PhysVarDef (type, VARNAME_SIG33, VARNICK_SIG33);
  (void)      PhysVarDef (type, VARNAME_SIG12, VARNICK_SIG12);
#if (DIM == 3)
  (void)      PhysVarDef (type, VARNAME_SIG13, VARNICK_SIG13);
  (void)      PhysVarDef (type, VARNAME_SIG23, VARNICK_SIG23);
#endif	/* DIM */

  (void)      PhysVarDef (type, VARNAME_EPS11, VARNICK_EPS11);
  (void)      PhysVarDef (type, VARNAME_EPS22, VARNICK_EPS22);
  (void)      PhysVarDef (type, VARNAME_EPS33, VARNICK_EPS33);
  (void)      PhysVarDef (type, VARNAME_EPS12, VARNICK_EPS12);
#if (DIM == 3)        
  (void)      PhysVarDef (type, VARNAME_EPS13, VARNICK_EPS13);
  (void)      PhysVarDef (type, VARNAME_EPS23, VARNICK_EPS23);
#endif	/* DIM */

  (void) PhysVarDef (type, VARNAME_N1_COEFF_1, VARNICK_N1_COEFF_1);
  (void) PhysVarDef (type, VARNAME_N1_COEFF_2, VARNICK_N1_COEFF_2);
  (void) PhysVarDef (type, VARNAME_N1_COEFF_3, VARNICK_N1_COEFF_3);

  (void) PhysVarDef (type, VARNAME_N2_COEFF_1, VARNICK_N2_COEFF_1);
  (void) PhysVarDef (type, VARNAME_N2_COEFF_2, VARNICK_N2_COEFF_2);
  (void) PhysVarDef (type, VARNAME_N2_COEFF_3, VARNICK_N2_COEFF_3);

  (void) PhysVarDef (type, VARNAME_TIME, VARNICK_TIME);
    
  VAR_MAX  =  PhysHistDef(type, VARNAME_MAX, VARNICK_MAX);

}

/*______________________________ End of File ________________________________*/
