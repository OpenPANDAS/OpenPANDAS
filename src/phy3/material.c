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
 *	Description:	Materialgesetze linear/nichtlinear
 *
 *	File name:	$RCSfile: material.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy3/material.c,v $
 *	Author:		Gernot Eipper
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:13 $
 *
 *---------------------------------------------------------------------------*
 * $Log: material.c,v $
 * Revision 4.0  1999/12/22 11:37:13  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/11/18 10:29:27  ellsiepe
 * Entfernung aller statischen Variablen vom Typ PTensor (Speicher-Problem)
 *
 * Revision 3.1  1999/02/19 17:07:48  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:41  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/27  16:49:26  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.7  1996/09/25  15:43:05  ellsiepe
 * Explizite Typecasts bei allen Mathe-Funktionen aus math.h
 *
 * Revision 1.6  1996/09/11  11:50:33  eipper
 * Ableitung der Ogden-Verzerrungsenergiefunktion als static functions
 * Poroese Materialgesetze (Kompressionspunkt) lokal
 *
 * Revision 1.5  1996/07/30  08:21:45  ellsiepe
 * Formatierungen / Kommentare / TABs statt BLANKs
 *
 * Revision 1.4  1996/07/04  15:52:48  eipper
 * Neo-Hooke fuer poroese Medien implementiert
 *
 * Revision 1.3  1996/06/12  09:13:28  eipper
 * Neue Namen fuer Spannungen und Elastizitaetstensoren
 *
 * Revision 1.2  1996/06/11  14:38:23  eipper
 * Speicherzugriff auf Tensoren verbessert; globale Fundamentaltensoren verw.
 *
 * Revision 1.1  1996/06/10  13:16:16  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: material.c,v 4.0 1999/12/22 11:37:13 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include <math.h>
#include "files.h"
#include "error.h"
#include "phys.h"
#include "tensor.h"
#include "material.h"
#include "eigen.h"

/*===========================================================================*\
 *------------- Defines --------------------------------------------------*
\*===========================================================================*/
#define posUX		1		/* Verschiebungen IMMER vorne	     */
#define posUY		2		/* (fuer MatLinplStrain)	     */
/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

/*___ 1. Ableitung der Ogden-Verzerrungsenergiefunktion: dW/dlam ____________*/

static	TValue		dW_dlam		(PMaterialElast  mat,
					 TValue		 lam,
					 TValue		 J);

/*___ 2. Ableitung der Ogden-Verzerrungsenergiefunktion: d2W/dlam^2 _________*/

static	TValue		d2W_dlami2	(PMaterialElast  mat,
					 TValue		 lam,
					 TValue		 J);

/*___ 2. Ableitung der Ogden-Verzerrungsenergiefunktion: d2W/(dlam_i dlam_j) */

static	TValue		d2W_dlamij	(PMaterialElast  mat,
					 TValue		 lam_i,
					 TValue		 lam_j,
					 TValue		 J);

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : dW_dlam		- dW/dlam fuer Ogden (Solid)		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mat	  (i  ) - Material-Parameter			     *
 *		lam	  (i  ) - Eigenwert lambda von B		     *
 *		J	  (i  ) - J = det_F				     *
 *									     *
 * Return     : der		- dW/dlam				     *
 *									     *
 * Revisions  : 18-04-96	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TValue	dW_dlam(
PMaterialElast	mat,
TValue		lam,
TValue		J)
{
  TValue	der;

  der = mat->mu*(
	mat->mu_s1*(POW(lam,(mat->alpha1)/2.0) - 1.0)
      + mat->mu_s2*(POW(lam,(mat->alpha2)/2.0) - 1.0)
      + mat->mu_s3*(POW(lam,(mat->alpha3)/2.0) - 1.0));

  der += (mat->lambda)/(mat->gamma)*(POW(J,mat->gamma) - 1.0);

  der *= 1.0/(2.0*lam);

  return der;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : d2W_dlami2	- d2W/dlam_i^2 fuer Ogden (Solid)	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mat	  (i  ) - Material-Parameter			     *
 *		lam	  (i  ) - Eigenwert lambda von B		     *
 *		J	  (i  ) - J = det_F				     *
 *									     *
 * Return     : der		- d2W/dlam_i^2				     *
 *									     *
 * Revisions  : 18-04-96	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TValue	d2W_dlami2(
PMaterialElast	mat,
TValue		lam,
TValue		J)
{
  TValue	der;

  der = mat->mu*(
	mat->mu_s1*(mat->alpha1-2.0) * POW(lam,(mat->alpha1)/2.0)
      +				      2.0 * mat->mu_s1
      + mat->mu_s2*(mat->alpha2-2.0) * POW(lam,(mat->alpha2)/2.0)
      +				      2.0 * mat->mu_s2
      + mat->mu_s3*(mat->alpha3-2.0) * POW(lam,(mat->alpha3)/2.0)
      +				      2.0 * mat->mu_s3);

  der += (mat->lambda)/(mat->gamma)*(
	 (mat->gamma-2.0)*POW(J,mat->gamma) + 2.0);

  der *= 1.0/(4.0*lam*lam);

  return der;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : d2W_dlamij	- d2W/(dlam_i dlam_j) fuer Ogden (Solid)     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mat	  (i  ) - Material-Parameter			     *
 *		lam_i	  (i  ) - Eigenwert von B			     *
 *		lam_j	  (i  ) - Eigenwert von B			     *
 *		J	  (i  ) - J = det_F				     *
 *									     *
 * Return     : der		- 4 * lam_i*lam_j * d2W/(dlam_i dlam_j)      *
 *									     *
 * Revisions  : 18-04-96	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TValue	d2W_dlamij(
PMaterialElast	mat,
TValue		lam_i,
TValue		lam_j,
TValue		J)
{
  TValue	der;

  der = mat->lambda * POW(J,mat->gamma);

  der *= 1.0/(4.0*lam_i*lam_j);

  return der;
}


/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *------------- Verzerungen / Deformationen ---------------------------------*
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ELinVer		- Verzerrungstensor E (lin) berechnen	     *
 *				- E = 1/2 (Grad u + Grad u^T)		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		deriv	  (i  ) - Ableitungen der Ansatzfunktion	     *
 *		nodes	  (i  ) - Zahl der Knoten			     *
 *		u	  (i  ) - Vektor der Verschiebungen		     *
 *		E	  (  o) - Verzerrungstensor E (lin)		     *
 *									     *
 * Return     : E		- Verzerrungstensor E (lin)		     *
 *									     *
 * Revisions  : 15-04-96	- written by Gernot Eipper		     *
 *		01-08-96	- G.E.: Allgemeine Beschreibung fuer 3D      *
 *		26-02-99	- P.E.: Keine static-Variablen (Typ PTensor) *
 *									     *
\*---------------------------------------------------------------------------*/

PTensor		ELinVer(
PElem		elem,
TCoord		deriv[],
TIndex		nodes,
PVector		u,
PTensor		E)
{
  TValue	Grad_u[DIM][DIM];			/* Versch. Gradient  */
  TIndex	j, m, n;				/* Laufvariablen     */
  TIndex	jpos;					/* Positionszaehler  */

  /*___ 1/2 * Grad_u berechnen ______________________________________________*/

  for (m=0 ; m<DIM ; m++)
    for (n=0 ; n<DIM ; n++)
      Grad_u[m][n] = ZERO;

  jpos = 0;
  for (j=0; j<nodes; j++)
  {
    for (m=0; m<DIM; m++)
      for (n=0; n<DIM; n++)
	Grad_u[m][n] += deriv[j][X+n]*VectorGetVal(u,jpos+UXpos+m);

    jpos += NodeDofs(ElemNode(elem, j));
  }

  /*___ E (lin) = 1/2 *(Grad_u + Grad_u^T) __________________________________*/

  for (m=0 ; m<DIM ; m++)
    for (n=0 ; n<DIM ; n++)
      TensorSetVal2(E, m+1, n+1, 0.5*(Grad_u[m][n] + Grad_u[n][m]));

  return E;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : LinVer	- Verzerrungstensor E (lin) berechnen	     *
 *				- E = 1/2 (Grad u + Grad u^T)		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		u	  (i  ) - Vektor der Verschiebungen		     *
 *		nodes	  (i  ) - Zahl der Knoten			     *
 *		value	  (i  ) - Funktionsw. der Ansatzfunktion	     *
 *		deriv	  (i  ) - Ableitungen der Ansatzfunktion	     *
 *		E	  (i/o) - Verzerrungstensor E (lin)		     *
 *									     *
 * Return     : E		- Verzerrungstensor E (lin)		     *
 *									     *
 * Revisions  : 15-04-96	- written by Gernot Eipper		     *
 *		01-08-96	- changed by Gernot Eipper (allg. fuer 3D)   *
 *		30-01-97	- changed by Peter Ellsiepen (rot.-symm.)    *
 *									     *
\*---------------------------------------------------------------------------*/

PTensor		LinVer(
PElem		elem,
PVector		u,
TIndex		nodes,
TValue		value[],
TCoord		deriv[],
PTensor		E)
{
#if (DIM == 2)
  TIndex	j;				/* Laufvariablen	     */
  TIndex	jpos;				/* Positionszaehler	     */
  PNode		node;				/* Knoten		     */
  TValue	u_j, v_j;			/* Freiwerte an Knoten j     */
  TValue	x_j;				/* x-Koordinate Knoten j     */
  TValue	u_x, u_y;			/* partielle Ableitungen u   */
  TValue	v_x, v_y;			/* partielle Ableitungen v   */
  TValue	uval;				/* Verschiebung		     */
  TValue	xval;				/* x-Koordinate		     */

  /*=========================================================================*\
   * 1. Fall: Rotationssymmetrie (x = r, y = z)			axisymmetric *
   *									     *
   *	 [ u,r 1/2(u,z+v,r) 0  ]					     *
   * E = [	   v,z	    0  ]					     *
   *	 [ symm.	   u/r ]					     *
   *									     *
   *									     *
  \*=========================================================================*/

  if (ShapeTrans(elem->shape)->axial)
  {
    jpos = 0;
    u_x  = 0.0;
    u_y  = 0.0;
    v_x  = 0.0;
    v_y  = 0.0;
    uval = 0.0;
    xval = 0.0;
    for (j=0; j<nodes; j++)
    {
      node  = ElemNode(elem, j);
      u_j   = VectorGetVal(u, jpos+posUX);
      v_j   = VectorGetVal(u, jpos+posUY);
      x_j   = NodeRefX(node);
      u_x  += deriv[j][X] * u_j;
      u_y  += deriv[j][Y] * u_j;
      v_x  += deriv[j][X] * v_j;
      v_y  += deriv[j][Y] * v_j;
      uval += value[j]	  * u_j;
      xval += value[j]	  * x_j;
      jpos += NodeDofs(node);
    }

    TensorSetVal2(E, 1, 1, u_x);
    TensorSetVal2(E, 1, 2, 0.5*(u_y + v_x));
    TensorSetVal2(E, 1, 3, 0.0);
    TensorSetVal2(E, 2, 1, 0.5*(u_y + v_x));
    TensorSetVal2(E, 2, 2, v_y);
    TensorSetVal2(E, 2, 3, 0.0);
    TensorSetVal2(E, 3, 1, 0.0);
    TensorSetVal2(E, 3, 2, 0.0);
    TensorSetVal2(E, 3, 3, uval/xval);
  }

  /*=========================================================================*\
   * 2. Fall: Ebener Verzerrungszustand (EVZ)			plane strain *
   *									     *
   *	 [ u,x 1/2(u,y+v,x) 0 ]						     *
   * E = [	   v,y	    0 ]						     *
   *	 [ symm.	    0 ]						     *
   *									     *
   *									     *
  \*=========================================================================*/

  else
  {
    jpos = 0;
    u_x  = 0.0;
    u_y  = 0.0;
    v_x  = 0.0;
    v_y  = 0.0;
    for (j=0; j<nodes; j++)
    {
      u_j   = VectorGetVal(u, jpos+posUX);
      v_j   = VectorGetVal(u, jpos+posUY);
      u_x  += deriv[j][X] * u_j;
      u_y  += deriv[j][Y] * u_j;
      v_x  += deriv[j][X] * v_j;
      v_y  += deriv[j][Y] * v_j;
      jpos += NodeDofs(ElemNode(elem, j));
    }

    TensorSetVal2(E, 1, 1, u_x);
    TensorSetVal2(E, 1, 2, 0.5*(u_y + v_x));
    TensorSetVal2(E, 1, 3, 0.0);
    TensorSetVal2(E, 2, 1, 0.5*(u_y + v_x));
    TensorSetVal2(E, 2, 2, v_y);
    TensorSetVal2(E, 2, 3, 0.0);
    TensorSetVal2(E, 3, 1, 0.0);
    TensorSetVal2(E, 3, 2, 0.0);
    TensorSetVal2(E, 3, 3, 0.0);
  }
#else /* DIM */

  /*=========================================================================*\
   * 3. Fall: 3-d							     *
   *									     *
   *	 [ u,x  u,y  u,z ]					     	     *
   * E = [	v,y  v,z ]					     	     *
   *	 [ symm.     w,z ]					     	     *
   *									     *
   *									     *
  \*=========================================================================*/

  TValue        Grad_u[DIM][DIM];                       /* Versch. Gradient  */
  TIndex        j, m, n;                                /* Laufvariablen     */
  TIndex        jpos;                                   /* Positionszaehler  */

  /*___ 1/2 * Grad_u berechnen ______________________________________________*/

  for (m=0 ; m<DIM ; m++)
    for (n=0 ; n<DIM ; n++)
      Grad_u[m][n] = ZERO;
 
  jpos = 0;
  for (j=0; j<nodes; j++)
  {
    for (m=0; m<DIM; m++)
      for (n=0; n<DIM; n++)
        Grad_u[m][n] += deriv[j][X+n]*VectorGetVal(u,jpos+posUX+m);

    jpos += NodeDofs(ElemNode(elem, j));
  }

  /*___ E (lin) = 1/2 *(Grad_u + Grad_u^T) __________________________________*/

  for (m=0 ; m<DIM ; m++)
    for (n=0 ; n<DIM ; n++)
      TensorSetVal2(E, m+1, n+1, 0.5*(Grad_u[m][n] + Grad_u[n][m]));
#endif /* DIM */

  return E;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : DefGrad		- Deformationsgradient berechnen	     *
 *				  ueber F^{-1} = I - grad u		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		deriv	  (i  ) - Formfunktion: Ableitung		     *
 *		nodes	  (i  ) - Zahl der Knoten			     *
 *		u	  (i  ) - Vektor der Verschiebungen		     *
 *		F	  (  o) - Deformationsgradient F		     *
 *									     *
 * Return     : F		- Deformationsgradient			     *
 *									     *
 * Revisions  : 15-04-96	- written by Gernot Eipper		     *
 *		14-05-96	- G.E.: Aenderung fuer Freiheitsgrade poroes *
 *		01-08-96	- G.E.: Allgemeine Beschreibung fuer 3D      *
 *		26-02-99	- P.E.: Keine static-Variablen (Typ PTensor) *
 *									     *
\*---------------------------------------------------------------------------*/

PTensor		DefGrad(
PElem		elem,
TCoord		deriv[],
TIndex		nodes,
PVector		u,
PTensor		F)
{
  PTensor	Finv;				/* inverser Deformationsgrad.*/
  TIndex	j,m,n;				/* Laufvariablen	     */
  TIndex	jpos;				/* Positionszaehler	     */

  /*___ Speicher fuer Tensor ________________________________________________*/

  Finv = TensorNew(DIM, 2);

  /*___ Berechne Verschiebungsgradient grad_u _______________________________*/

  Finv = TensorZero(Finv);

  jpos = 0;
  for (j=0; j<nodes; j++)
  {
    for (m=0; m<DIM; m++)
    {
      for (n=0; n<DIM; n++)
      {
	TensorAddVal2(Finv, m+1, n+1,
		      deriv[j][X+n]*VectorGetVal(u,jpos+UXpos+m));
      }
    }
    jpos += NodeDofs(ElemNode(elem, j));
  }

  /*___ Berechne F^{-1} = I - grad u ________________________________________*/

  Finv = TensorSub(Id_, Finv, Finv);

#if (DIM==2)
  TensorSetVal2(Finv, 3, 3, 1.0);
#endif /* DIM */

  /*___ Berechne F __________________________________________________________*/

  F = TensorInvert(Finv, F);

  /*___ Speicher freigeben __________________________________________________*/

  TensorFree(Finv);

  return F;
}


/*---------------------------------------------------------------------------*\
 *------------- Simo & Pister -----------------------------------------------*
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TauSolSimpi	- Kirchhoff  Spannungen aus		     *
 *				  Materialgesetz von Simo & Pister	     *
 *				  Tau = MU*B + (LAM*log(det_F)-MU)*I	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mat	  (i  ) - Material-Parameter			     *
 *		B	  (i  ) - Deformationstensor B = F*F^T		     *
 *		det_F	  (i  ) - Determinante des Deformationsgrad.	     *
 *		Tau	  (  o) - Kirchhoff Spannungen			     *
 *									     *
 * Return     : Tau		- Kirchhoff Spannungen			     *
 *									     *
 * Revisions  : 15-04-96	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

PTensor		TauSolSimpi(
PMaterialElast	mat,
PTensor		B,
TValue		det_F,
PTensor		Tau)
{
  /*___ Tau = MU*B + (LAM*log(det_F)-MU)*I __________________________________*/

  Tau  = TensorAddMltS2(mat->mu,
			B,
			(mat->lambda)*log(det_F)-(mat->mu),
			Id_,
			Tau);

  return Tau;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElTenSolSimpi	- Elastizitaetstensor fuer		     *
 *				  Materialgesetz von Simo & Pister	     *
 *				  C4 = LAM*(I dyad I)			     *
 *				     + 2*(MU-LAM*log(det_F))*(I dyad I)^(T23)*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mat	  (i  ) - Material-Parameter			     *
 *		det_F	  (i  ) - Determinante des Deformationsgrad.	     *
 *		C4	  (  o) - Elastizitaetstensor			     *
 *									     *
 * Return     : C4		- Elastizitaetstensor			     *
 *									     *
 * Revisions  : 16-04-96	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

PTensor		ElTenSolSimpi(
PMaterialElast	mat,
TValue		det_F,
PTensor		C4)
{

  /*___ C4 = LAM*(I dyad I) + 2*(MU-LAM*log(det_F))*(I dyad I)^(T23) ________*/

  C4   = TensorAddMltS2(mat->lambda,
			Id4S_,
			2.0*(mat->mu - mat->lambda*log(det_F)),
			Id4_,
			C4);

  return C4;
}

/*---------------------------------------------------------------------------*\
 *------------- Ogden -------------------------------------------------------*
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TauSolOgden	- Kirchhoff  Spannungen aus		     *
 *				  Materialgesetz von Ogden		     *
 *				  Tau = sum_(i=1)^(3) {2*lam_i * dW/dlam_i}  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mat	  (i  ) - Material-Parameter			     *
 *		lam1-lam3 (i  ) - Eigenwerte von B = F*F^T		     *
 *		N1 - N3   (i  ) - Eigentensoren von B			     *
 *		J	  (i  ) - J = det_F				     *
 *		Tau	  (  o) - Kirchhoff Spannungen			     *
 *									     *
 * Return     : Tau		- Kirchhoff Spannungen			     *
 *									     *
 * Revisions  : 18-04-96	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

PTensor		TauSolOgden(
PMaterialElast	mat,
TValue		lam1,
TValue		lam2,
TValue		lam3,
PTensor		N1,
PTensor		N2,
PTensor		N3,
TValue		J,
PTensor		Tau)
{
  /*___ Tau = sum_(i=1)^(3) {2*lam_i * dW/dlam_i} ___________________________*/

  Tau  = TensorAddMltS2(2.0*lam1*dW_dlam(mat,lam1,J),
			N1,
			2.0*lam2*dW_dlam(mat,lam2,J),
			N2,
			Tau);

  Tau  = TensorAddMltS1(2.0*lam3*dW_dlam(mat,lam3,J),
			N3,
			Tau,
			Tau);

  return Tau;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ElTenSolOgden	- Elastizitaetstensor fuer		     *
 *				  Materialgesetz von Ogden		     *
 *				  C4 = ......				     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mat	  (i  ) - Material-Parameter			     *
 *		lam1-lam3 (i  ) - Eigenwerte von B = F*F^T		     *
 *		N1 - N3   (i  ) - Eigentensoren von B			     *
 *		J	  (i  ) - J = det_F				     *
 *		C4	  (  o) - Elastizitaetstensor			     *
 *									     *
 * Return     : C4		- Elastizitaetstensor			     *
 *									     *
 * Revisions  : 18-04-96	- written by Gernot Eipper		     *
 *		26-02-99	- P.E.: Keine static-Variablen (Typ PTensor) *
 *									     *
\*---------------------------------------------------------------------------*/

PTensor		ElTenSolOgden(
PMaterialElast	mat,
TValue		lam1,
TValue		lam2,
TValue		lam3,
PTensor		N1,
PTensor		N2,
PTensor		N3,
TValue		J,
PTensor		C4)
{
  PTensor	Tmp4;				/* temp. Tensor		     */
  PTensor	dM1;				/* Abl. von M nach C und     */
  PTensor	dM2;				/* Vorwaertstransport auf Mk */
  PTensor	dM3;				/* (M = Eigent.-basis zu C)  */

  /*___ Speicher fuer Tensoren ______________________________________________*/

  Tmp4 = TensorNew(DIM,4);
  dM1  = TensorNew(DIM,4);
  dM2  = TensorNew(DIM,4);
  dM3  = TensorNew(DIM,4);

  TensorDeriv(lam1,lam2,lam3,N1,N2,N3,&dM1,&dM2,&dM3);

#if (DIM==2)

  /*___ 4 * lam1^2 * d2W/dlam1^2 * (N1 dyad N1) _____________________________*/
  /*___ + 4 * lam1 * lam2 * d2W/(dlam1*dlam2) * (N1 dyad N2) ________________*/

  C4   = TensorAddMltS2(4.0*lam1*lam1*d2W_dlami2(mat,lam1,J),
			TensorDyadic(N1,N1,C4),
			4.0*lam1*lam2*d2W_dlamij(mat,lam1,lam2,J),
			TensorDyadic(N1,N2,Tmp4),
			C4);

  /*___ + 4 * lam2 * lam1 * d2W/(dlam2*dlam1) * (N2 dyad N1) ________________*/

  C4 = TensorAddMltS1(4.0*lam2*lam1*d2W_dlamij(mat,lam2,lam1,J),
		      TensorDyadic(N2,N1,Tmp4),
		      C4,
		      C4);

  /*___ + 4 * lam2^2 * d2W/dlam2^2 * (N2 dyad N2) ___________________________*/

  C4 = TensorAddMltS1(4.0*lam2*lam2*d2W_dlami2(mat,lam2,J),
		      TensorDyadic(N2,N2,Tmp4),
		      C4,
		      C4);

  /*___ + 4 * (dW/dlam1 - dW/dlam2) * dM1 ___________________________________*/

  C4 = TensorAddMltS1(4.0*(dW_dlam(mat,lam1,J)-dW_dlam(mat,lam2,J)),
		      dM1,
		      C4,
		      C4);


#else /* DIM */

  Message(("ElTenSolOgden: nicht implementiert"));

#endif /* DIM */

  /*___ Speicher freigeben __________________________________________________*/

  TensorFree(Tmp4);
  TensorFree(dM1);
  TensorFree(dM2);
  TensorFree(dM3);

  return C4;
}


/*______________________________ End of File ________________________________*/