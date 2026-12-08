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
 *	Module:		Eigen
 *	Description:	Eigentensorroutinen
 *
 *	File name:	$RCSfile: eigen.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy2/eigen.c,v $
 *	Author:		Gernot Eipper
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:13 $
 *
 *---------------------------------------------------------------------------*
 * $Log: eigen.c,v $
 * Revision 4.0  1999/12/22 11:37:13  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 17:07:46  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:37  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/27  16:49:22  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.1  1997/06/15  16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.0  1997/04/09 11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.9  1996/12/10  17:21:34  ellsiepe
 * Includes: Einbindung von eigen.h (Prototyping)
 *
 * Revision 1.8  1996/11/26  13:47:21  eipper
 * POW ersetzt durch Produkte
 * Neu: TensorSpec3 (Dimension der Tensoren immer 3, auch fuer DIM=2, Plastiz.)
 *
 * Revision 1.7  1996/09/25  15:43:05  ellsiepe
 * Explizite Typecasts bei allen Mathe-Funktionen aus math.h
 *
 * Revision 1.6  1996/08/15  11:37:48  eipper
 * TensOut4 entfernt (nun in tensor.[ch] entspr. Funktion vorhanden)
 *
 * Revision 1.5  1996/07/30  08:21:45  ellsiepe
 * Formatierungen / Kommentare / TABs statt BLANKs
 *
 * Revision 1.4  1996/06/28  20:55:14  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.3  1996/06/12  09:12:55  eipper
 * Dokumentation
 *
 * Revision 1.2  1996/06/11  14:37:30  eipper
 * Speicherzugriff auf Tensoren verbessert; globale Fundamentaltensoren verw.
 *
 * Revision 1.1  1996/06/10  13:16:16  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	char	id[] = "@(#) $Id: eigen.c,v 4.0 1999/12/22 11:37:13 ellsiepe Exp $";
static	void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*****************************************************************************\
 *									     *
 * Berechnung der Eigenwerte und Eigentensorbasen N von B		     *
 * fuer den allgemeinen 3D - Fall (DIM = 3)				     *
 * sowie fuer den EVZ (DIM = 2)						     *
 *									     *
\*****************************************************************************/

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "eigen.h"			/* prototyping			     */
#include "error.h"


/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TensorSpec	- spektrale Zerlegung eines Tensors in	     *
 *				  Eigenwerte und Eigentensoren		     *
 *				  (gleiche EW werden gestoert)		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : B	  (i  ) - Deformationstensor B = F*F^T		     *
 *		la1 - la3 (  o) - Eigenwerte von B			     *
 *		n1 - n3   (  o) - Eigentensoren von B			     *
 *									     *
 * Return     : TBool		- Alles OK ?				     *
 *									     *
 * Revisions  : 03-04-96	- written by Gernot Eipper		     *
 *		24-05-96		     Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TensorSpec(
PTensor		B,				/* Deformationstensor B  (i )*/
TValue	       *la1,				/* Eigenwert von B	 ( o)*/
TValue	       *la2,				/* Eigenwert von B	 ( o)*/
TValue	       *la3,				/* Eigenwert von B	 ( o)*/
PTensor        *n1,				/* Eigentensorbasis zu B ( o)*/
PTensor        *n2,				/* Eigentensorbasis zu B ( o)*/
PTensor        *n3)				/* Eigentensorbasis zu B ( o)*/
{
#if	(DIM == 3)
  static	PTensor BB  = NULL;		/* B*B			     */
  static	PTensor Tmp = NULL;		/* Tensor-Zwischenspeicher   */
  TValue	inv2;				/* Invarianten von B	     */
  TValue	theta;				/* Variablen fuer EW-Berechn.*/
#endif

  TValue	lam1,lam2,lam3;			/* Eigenwerte von B	     */
  PTensor	N1,N2,N3;			/* Eigentensorbasen zu B     */
  TValue	inv1,inv3;			/* Invarianten von B	     */
  TValue	p;				/* Variablen fuer EW-Berechn.*/
  TValue	tollam;				/* abs. Toleranz fuer gl. EW */
  TValue	delta;				/* Stoerung gleicher EW      */
  TValue	o_plu_d,o_min_d;		/* 1+delta, 1-delta	     */

  /*___ Initialisierungen ___________________________________________________*/

  tollam = 1e-7;
  delta  = 1e-5;

  o_plu_d = 1.0 + delta;			/* one plus delta	     */
  o_min_d = 1.0 - delta;			/* one minus delta	     */

  Assert((B->s == 2), ("TensorSpec: Tensor muss 2-stufig sein"));

  /*___ Lokale Referenzen der Eigenwerte und der Eigentensorbasen ___________*/

  lam1 = *la1;
  lam2 = *la2;
  lam3 = *la3;

  N1 = *n1;
  N2 = *n2;
  N3 = *n3;

#if (DIM == 3)

  /*___ Speicher f"ur Tensoren ______________________________________________*/

  if (BB == NULL)
  {
    BB	= TensorNew(DIM, 2);
    Tmp = TensorNew(DIM, 2);
  }

  /*-------------------------------------------------------------------------*\
   * Eigenwerte berechnen (3D)						     *
  \*-------------------------------------------------------------------------*/

  inv1 = TensorInv1(B);				/* Invarianten (3D)	     */
  inv2 = TensorInv2(B);
  inv3 = TensorInv3(B);

  p = inv1*inv1 - 3.0*inv2;

  /*___ Numerische Probleme wegen Subtraktion der Invarianten abfangen ______*/

  Assert((p > -SQRT(MACHEPS)), ("TensorSpec: B nicht positiv definit"));

  p = SQRT(MAX(0.0,p));

  if (p != 0.0)
    theta = (inv1*inv1*inv1 - 4.5*inv1*inv2 + 13.5*inv3)/(p*p*p);
  else
    theta = 0.0;

  /*___ Numerische Probleme bei acos abfangen =>  (-1 < theta < 1) __________*/

  theta = ACOS(MAX(MIN(theta,1.0),-1.0));

  lam1 = (inv1 + 2.0*p*COS((theta + 2.0*1*PI)/3.0) )/3.0;
  lam2 = (inv1 + 2.0*p*COS((theta + 2.0*2*PI)/3.0) )/3.0;
  lam3 = (inv1 + 2.0*p*COS((theta + 2.0*3*PI)/3.0) )/3.0;

  /*___ Stoerung gleicher Eigenwerte ________________________________________*/

  if (FABS(lam1 - lam2) < tollam)		/* abs. Toleranz	     */
  {
    lam1 = lam1*(o_plu_d);
    lam2 = lam2*(o_min_d);
    lam3 = lam3/(o_plu_d)/(o_min_d);
  }

  if (FABS(lam1 - lam3) < tollam)		/* abs. Toleranz	     */
  {
    lam1 = lam1*(o_plu_d);
    lam3 = lam3*(o_min_d);
    lam2 = lam2/(o_plu_d)/(o_min_d);
  }

  if (FABS(lam2 - lam3) < tollam)		/* abs. Toleranz	     */
  {
    lam2 = lam2*(o_plu_d);
    lam3 = lam3*(o_min_d);
    lam1 = lam1/(o_plu_d)/(o_min_d);
  }

  /*-------------------------------------------------------------------------*\
   * Eigentensorbasen von B berechnen (3D)				     *
  \*-------------------------------------------------------------------------*/

  /*
   * Eigentensorbasis N_i
   * 1) B*B - (I1-lam_i)*B
   * 2) B*B - (I1-lam_i)*B + I3/lam_i*I
   * 3) (...)/(lam_i-lam_j)/(lam_i-lam_k)
   *
   */

  BB = TensorMlt1(B,B,BB);

  N1 = TensorAddMltS2(-(inv1-lam1), B, inv3/lam1, Id_, N1);
  N1 = TensorAdd(BB, N1, N1);
  N1 = TensorSMlt(1.0/((lam1-lam2)*(lam1-lam3)), N1, N1);

  N2 = TensorAddMltS2(-(inv1-lam2), B, inv3/lam2, Id_, N2);
  N2 = TensorAdd(BB, N2, N2);
  N2 = TensorSMlt(1.0/((lam2-lam1)*(lam2-lam3)), N2, N2);

  N3 = TensorAddMltS2(-(inv1-lam3), B, inv3/lam3, Id_, N3);
  N3 = TensorAdd(BB, N3, N3);
  N3 = TensorSMlt(1.0/((lam3-lam1)*(lam3-lam2)), N3, N3);


#else  /* DIM =2, ebener Verzerrungszustand */

  /*-------------------------------------------------------------------------*\
   * Eigenwerte berechnen (EVZ)						     *
  \*-------------------------------------------------------------------------*/

  inv1 = TensorInv1(B);				/* Invarianten (2D)	     */
  inv3 = TensorInv3(B);

  p = (inv1*inv1 - 4.0*inv3);

  /*___ Numerische Probleme wegen Subtraktion der Invarianten abfangen ______*/

  Assert((p > -SQRT(MACHEPS)), ("TensorSpec: B nicht positiv definit"));

  p = SQRT(MAX(0.0,p));

  lam1 = 0.5*(inv1 + p);
  lam2 = 0.5*(inv1 - p);
  lam3 = 1.0;					/* EVZ !		     */

  /*___ Stoerung gleicher Eigenwerte ________________________________________*/

  if (p < tollam)			/* abs. Toleranz, (p = lam1 -lam2)   */
  {
    lam1 = lam1*(o_plu_d);
    lam2 = lam2/(o_plu_d);
  }

  /*-------------------------------------------------------------------------*\
   * Eigentensorbasen von B berechnen (EVZ)				     *
  \*-------------------------------------------------------------------------*/

  /*
   * Eigentensorbasen N_i
   * N_1 = (B - lam_2*I)/(lam_1-lam_2)
   * N_2 = (B - lam_1*I)/(lam_2-lam_1)
   *
   */

  N1 = TensorAddMltS1(-lam2, Id_, B, N1);
  N1 = TensorSMlt(1.0/(lam1-lam2), N1, N1);

  N2 = TensorAddMltS1(-lam1, Id_, B, N2);
  N2 = TensorSMlt(1.0/(lam2-lam1), N2, N2);

  /*___ Falls dritte Dimension doch irgendwann benutzt ______________________*/

  TensorSetVal(N3, 3, 3, 1.0);

#endif /* DIM, EVZ */

  /*___ Pointerzuweisung, lokale Referenz wieder zurueckschreiben ___________*/

  *la1 = lam1;
  *la2 = lam2;
  *la3 = lam3;

  *n1  = N1;
  *n2  = N2;
  *n3  = N3;

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TensorDeriv	- Vorwaertstransport der Abl. von M_i nach C *
 *				  (M_i: Eigentensoren von C = F^T*F)	     *
 *				  auf die Momentankonfiguration		     *
 *				  (Tensor 4. Stufe)			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : lam1-lam3 (i  ) - Eigenwerte von B,C			     *
 *		N1 - N3   (i  ) - Eigentensoren von B			     *
 *		dm1 - dm3 (  o) - Vorwaertstransport von dM_i/dC	     *
 *									     *
 * Return     : TBool		- Alles OK ?				     *
 *									     *
 * Revisions  : 03-04-96	- written by Gernot Eipper		     *
 *		24-05-96		     Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TensorDeriv(
TValue		lam1,			/* Eigenwert von B	      (i )   */
TValue		lam2,			/* Eigenwert von B	      (i )   */
TValue		lam3,			/* Eigenwert von B	      (i )   */
PTensor		N1,			/* Eigentensorbasis zu B      (i )   */
PTensor		N2,			/* Eigentensorbasis zu B      (i )   */
PTensor		N3,			/* Eigentensorbasis zu B      (i )   */
PTensor        *dm1,			/* Abl. von M nach C und      ( o)   */
PTensor        *dm2,			/* Vorwaertstransport auf Mk  ( o)   */
PTensor        *dm3)			/* (M = Eigentensorbasis zu C ( o)   */
{
#if	(DIM == 3)
  static	PTensor Tmp1 = NULL;	/* Tensor-Zwischenspeicher	     */
#endif
  static	PTensor Tmp  = NULL;	/* Tensor-Zwischenspeicher	     */
  PTensor	dM1,dM2,dM3;		/* Eigentensorableitungen	     */

  /*___ Lokale Referenzen der Eigentensorbasen ______________________________*/

  dM1 = *dm1;
  dM2 = *dm2;
  dM3 = *dm3;

#if (DIM == 3)

  /*___ Speicher f"ur Tensoren ______________________________________________*/

  if (Tmp == NULL)
  {
    Tmp  = TensorNew(DIM,4);
    Tmp1 = TensorNew(DIM,4);
  }

  dM1  = TensorAdd(TensorDyadicT23(N1,N2,dM1),
		   TensorDyadicT23(N2,N1,Tmp),
		   dM1);
  dM1  = TensorSMlt(lam1*lam2/(lam1-lam2), dM1, dM1);
  Tmp1 = TensorAdd(TensorDyadicT23(N1,N3,Tmp1),
		   TensorDyadicT23(N3,N1,Tmp),
		   Tmp1);
  Tmp1 = TensorSMlt(lam1*lam3/(lam1-lam3), Tmp1, Tmp1);
  dM1  = TensorAdd(dM1, Tmp1, dM1);


  dM2  = TensorAdd(TensorDyadicT23(N2,N1,dM2),
		   TensorDyadicT23(N1,N2,Tmp),
		   dM2);
  dM2  = TensorSMlt(lam2*lam1/(lam2-lam1), dM2, dM2);
  Tmp1 = TensorAdd(TensorDyadicT23(N2,N3,Tmp1),
		   TensorDyadicT23(N3,N2,Tmp),
		   Tmp1);
  Tmp1 = TensorSMlt(lam2*lam3/(lam2-lam3), Tmp1, Tmp1);
  dM2  = TensorAdd(dM2, Tmp1, dM2);


  dM3  = TensorAdd(TensorDyadicT23(N3,N1,dM3),
		   TensorDyadicT23(N1,N3,Tmp),
		   dM3);
  dM3  = TensorSMlt(lam3*lam1/(lam3-lam1), dM3, dM3);
  Tmp1 = TensorAdd(TensorDyadicT23(N3,N2,Tmp1),
		   TensorDyadicT23(N2,N3,Tmp),
		   Tmp1);
  Tmp1 = TensorSMlt(lam3*lam2/(lam3-lam2), Tmp1,Tmp1);
  dM3  = TensorAdd(dM3, Tmp1, dM3);


#else /* DIM =2, ebener Verzerrungszustand */

  /*___ Speicher f"ur Tensoren ______________________________________________*/

  if (Tmp == NULL)
    Tmp = TensorNew(DIM,4);

  dM1 = TensorAdd(TensorDyadicT23(N1,N2,dM1),
		  TensorDyadicT23(N2,N1,Tmp),
		  dM1);
  dM1 = TensorSMlt(lam1*lam2/(lam1-lam2), dM1, dM1);

  dM2 = TensorSMlt(-1.0, dM1, dM2);

  dM3 = TensorZero(dM3);

#endif /* DIM */

  /*___ Pointerzuweisung, lokale Referenz wieder zurueckschreiben ___________*/

  *dm1 = dM1;
  *dm2 = dM2;
  *dm3 = dM3;

  return TRUE;
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TensorSpec3	- spektrale Zerlegung eines Tensors in	     *
 *				  Eigenwerte und Eigentensoren		     *
 *				  (gleiche EW werden gestoert)		     *
 *									     *
 *				  spezielle Version: Dimension der Tensoren  *
 *				  ist immer 3, auch fuer DIM=2 !	     *
 *				  (fuer Plastizitaet)			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : B	  (i  ) - Deformationstensor B = F*F^T		     *
 *		la1 - la3 (  o) - Eigenwerte von B			     *
 *		n1 - n3   (  o) - Eigentensoren von B			     *
 *									     *
 * Return     : TBool		- Alles OK ?				     *
 *									     *
 * Revisions  : 03-04-96	- written by Gernot Eipper		     *
 *		25-11-96		     Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TensorSpec3(
PTensor		B,				/* Deformationstensor B  (i )*/
TValue	       *la1,				/* Eigenwert von B	 ( o)*/
TValue	       *la2,				/* Eigenwert von B	 ( o)*/
TValue	       *la3,				/* Eigenwert von B	 ( o)*/
PTensor        *n1,				/* Eigentensorbasis zu B ( o)*/
PTensor        *n2,				/* Eigentensorbasis zu B ( o)*/
PTensor        *n3)				/* Eigentensorbasis zu B ( o)*/
{
  static	PTensor BB  = NULL;		/* B*B			     */
  static	PTensor Tmp = NULL;		/* Tensor-Zwischenspeicher   */

  TValue	lam1,lam2,lam3;			/* Eigenwerte von B	     */
  PTensor	N1,N2,N3;			/* Eigentensorbasen zu B     */
  TValue	inv1,inv2,inv3;			/* Invarianten von B	     */
  TValue	p,theta;			/* Variablen fuer EW-Berechn.*/
  TValue	tollam;				/* abs. Toleranz fuer gl. EW */
  TValue	delta;				/* Stoerung gleicher EW      */
  TValue	o_plu_d,o_min_d;		/* 1+delta, 1-delta	     */

  /*___ Initialisierungen ___________________________________________________*/

  tollam = 1e-7;
  delta  = 1e-5;

  o_plu_d = 1.0 + delta;			/* one plus delta	     */
  o_min_d = 1.0 - delta;			/* one minus delta	     */

  Assert((B->s == 2), ("TensorSpec: Tensor muss 2-stufig sein"));

  /*___ Lokale Referenzen der Eigenwerte und der Eigentensorbasen ___________*/

  lam1 = *la1;
  lam2 = *la2;
  lam3 = *la3;

  N1 = *n1;
  N2 = *n2;
  N3 = *n3;

  /*___ Speicher f"ur Tensoren ______________________________________________*/

  if (BB == NULL)
  {
    BB	= TensorNew(3, 2);			   /* Dimension der Tensoren */
    Tmp = TensorNew(3, 2);			   /* explizit auf 3 gesetzt */
  }

  /*-------------------------------------------------------------------------*\
   * Eigenwerte berechnen (3D)						     *
  \*-------------------------------------------------------------------------*/

  inv1 = TensorInv1(B);				/* Invarianten (3D)	     */
  inv2 = TensorInv2(B);
  inv3 = TensorInv3(B);

  p = inv1*inv1 - 3.0*inv2;

  /*___ Numerische Probleme wegen Subtraktion der Invarianten abfangen ______*/

  Assert((p > -SQRT(MACHEPS)), ("TensorSpec: B nicht positiv definit"));

  p = SQRT(MAX(0.0,p));

  if (p != 0.0)
    theta = (inv1*inv1*inv1 - 4.5*inv1*inv2 + 13.5*inv3)/(p*p*p);
  else
    theta = 0.0;

  /*___ Numerische Probleme bei acos abfangen =>  (-1 < theta < 1) __________*/

  theta = ACOS(MAX(MIN(theta,1.0),-1.0));

  lam1 = (inv1 + 2.0*p*COS((theta + 2.0*1*PI)/3.0) )/3.0;
  lam2 = (inv1 + 2.0*p*COS((theta + 2.0*2*PI)/3.0) )/3.0;
  lam3 = (inv1 + 2.0*p*COS((theta + 2.0*3*PI)/3.0) )/3.0;

  /*___ Stoerung gleicher Eigenwerte ________________________________________*/

  if (FABS(lam1 - lam2) < tollam)		/* abs. Toleranz	     */
  {
    lam1 = lam1*(o_plu_d);
    lam2 = lam2*(o_min_d);
    lam3 = lam3/(o_plu_d)/(o_min_d);
  }

  if (FABS(lam1 - lam3) < tollam)		/* abs. Toleranz	     */
  {
    lam1 = lam1*(o_plu_d);
    lam3 = lam3*(o_min_d);
    lam2 = lam2/(o_plu_d)/(o_min_d);
  }

  if (FABS(lam2 - lam3) < tollam)		/* abs. Toleranz	     */
  {
    lam2 = lam2*(o_plu_d);
    lam3 = lam3*(o_min_d);
    lam1 = lam1/(o_plu_d)/(o_min_d);
  }

  /*-------------------------------------------------------------------------*\
   * Eigentensorbasen von B berechnen (3D)				     *
  \*-------------------------------------------------------------------------*/

  /*
   * Eigentensorbasis N_i
   * 1) B*B - (I1-lam_i)*B
   * 2) B*B - (I1-lam_i)*B + I3/lam_i*I
   * 3) (...)/(lam_i-lam_j)/(lam_i-lam_k)
   *
   */

  BB = TensorMlt1(B,B,BB);

  N1 = TensorAddMltS2(-(inv1-lam1), B, inv3/lam1, Id_, N1);
  N1 = TensorAdd(BB, N1, N1);
  N1 = TensorSMlt(1.0/((lam1-lam2)*(lam1-lam3)), N1, N1);

  N2 = TensorAddMltS2(-(inv1-lam2), B, inv3/lam2, Id_, N2);
  N2 = TensorAdd(BB, N2, N2);
  N2 = TensorSMlt(1.0/((lam2-lam1)*(lam2-lam3)), N2, N2);

  N3 = TensorAddMltS2(-(inv1-lam3), B, inv3/lam3, Id_, N3);
  N3 = TensorAdd(BB, N3, N3);
  N3 = TensorSMlt(1.0/((lam3-lam1)*(lam3-lam2)), N3, N3);

  /*___ Pointerzuweisung, lokale Referenz wieder zurueckschreiben ___________*/

  *la1 = lam1;
  *la2 = lam2;
  *la3 = lam3;

  *n1  = N1;
  *n2  = N2;
  *n3  = N3;

  return TRUE;
}

/*new*/


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TensorSpec	- spektrale Zerlegung eines Tensors in	     *
 *				  Eigenwerte und Eigentensoren		     *
 *				  (gleiche EW werden gestoert)		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : B	  (i  ) - Deformationstensor B = F*F^T		     *
 *		la1 - la3 (  o) - Eigenwerte von B			     *
 *		n1 - n3   (  o) - Eigentensoren von B			     *
 *									     *
 * Return     : TBool		- Alles OK ?				     *
 *									     *
 * Revisions  : 03-04-96	- written by Gernot Eipper		     *
 *		24-05-96		     Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TensorSpec4(
PTensor		A,					/* Target tensor*/
PTensor		D,					/* Eigenvalue vector [lam1, lam2, lam3]*/
PTensor		R)					/* Eigenvector tensor [n1, n2 ,n3]*/
{
	TIndex		i,j;
	TValue		delta;
	TValue		lam1,lam2,lam3;

#define a(i,j)		TensorGetVal2(A,i,j)
#define d(i)		TensorGetVal1(D,i)

R=TensorZero(R);
D=TensorZero(D);
#if	(DIM == 2)
if (!(a(3,3) == 0))
{
	Message(("--- not a plane stress state -----"));
	return FALSE;
}
else if (!(a(1,2)==a(2,1)))
{
	Message(("--- not a symmetric tensor -----"));
	return FALSE;
	}
else
{
	if (a(1,2) == 0)
	{
		TensorSetVal2(R,1,1,1);
		TensorSetVal2(R,2,2,1);
		TensorSetVal2(R,3,3,1);
		TensorSetVal1(D,1,a(1,1));
		TensorSetVal1(D,2,a(2,2));
		TensorSetVal1(D,3,a(3,3));
		
		return TRUE;
		}
	
	delta = pow((a(1,1)-a(2,2)),2)+ 4 * pow(a(1,2),2);
	
	lam1 = (a(1,1)+a(2,2)+SQRT(delta))/2;
	
	lam2 = (a(1,1)+a(2,2)-SQRT(delta))/2;
	
	lam3 = 0.0;
	
//	if (lam2 > lam3)
//	{
		TensorSetVal1(D,1,lam1);
		TensorSetVal1(D,2,lam2);
		
		TensorSetVal2(R,1,1, -a(1,2)/SQRT(pow((a(1,1)-lam1),2)+pow(a(1,2),2)));
		TensorSetVal2(R,2,1, (a(1,1)-lam1)/SQRT(pow((a(1,1)-lam1),2)+pow(a(1,2),2)));
		
		TensorSetVal2(R,1,2, -a(1,2)/SQRT(pow((a(1,1)-lam2),2)+pow(a(1,2),2)));
		TensorSetVal2(R,2,2, (a(1,1)-lam2)/SQRT(pow((a(1,1)-lam2),2)+pow(a(1,2),2)));
		
		TensorSetVal2(R,3,3,1.0);
		
		return TRUE;
//		}
//	else if (lam1 > lam3 && lam2< lam3)
//	{
//		TensorSetVal1(D,1,lam1);
//		TensorSetVal1(D,3,lam2);
//		
//		TensorSetVal2(R,1,1, -a(1,2)/SQRT((a(1,1)-lam1)*(a(1,1)-lam1)+a(1,2)*a(1,2)));
//		TensorSetVal2(R,2,1, (a(1,1)-lam1)/SQRT((a(1,1)-lam1)*(a(1,1)-lam1)+a(1,2)*a(1,2)));
//		
//		TensorSetVal2(R,3,2,1.0);
//		
//		TensorSetVal2(R,1,3, -a(1,2)/SQRT((a(1,1)-lam2)*(a(1,1)-lam2)+a(1,2)*a(1,2)));
//		TensorSetVal2(R,2,3, (a(1,1)-lam2)/SQRT((a(1,1)-lam2)*(a(1,1)-lam2)+a(1,2)*a(1,2)));
//		
//		return TRUE;
//		}
//	else if (lam1 < lam3)
//	{
//		TensorSetVal1(D,2,lam1);
//		TensorSetVal1(D,3,lam2);
//		
//		TensorSetVal2(R,3,1,1.0);
//		
//		TensorSetVal2(R,1,2, -a(1,2)/SQRT((a(1,1)-lam1)*(a(1,1)-lam1)+a(1,2)*a(1,2)));
//		TensorSetVal2(R,2,2, (a(1,1)-lam1)/SQRT((a(1,1)-lam1)*(a(1,1)-lam1)+a(1,2)*a(1,2)));
//		
//		TensorSetVal2(R,1,3, -a(1,2)/SQRT((a(1,1)-lam2)*(a(1,1)-lam2)+a(1,2)*a(1,2)));
//		TensorSetVal2(R,2,3, (a(1,1)-lam2)/SQRT((a(1,1)-lam2)*(a(1,1)-lam2)+a(1,2)*a(1,2)));
//		
//		return TRUE;
//		}
//	else
//	{
//		Message(("---      wrong case, check -----"));
//		return FALSE;
//		}

}
#elif (DIM == 3)
	/*-x^3+inv1 * x ^ 2 - inv2 * x + inv3 =0 */
	return FALSE;
#else
{
	Message(("---      Wrong dimension of the problem -----"));
	return FALSE;
	}
#endif /* DIM */

}




/*______________________________ End of File ________________________________*/
