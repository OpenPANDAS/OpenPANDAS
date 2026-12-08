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
 *	Module:		PhyNames
 *	Description:	Definition of names for use in physics functions.
 *
 *	File name:	$RCSfile: phynames.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy3/phynames.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:14 $
 *
 *---------------------------------------------------------------------------*
 * $Log: phynames.h,v $
 * Revision 4.0  1999/12/22 11:37:14  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.10  1999/12/21 20:03:36  markert
 * Neue Namen fuer Physik poroes, linear viskoelastisch
 *
 * Revision 3.9  1999/12/05 15:38:10  blome
 * Variablen fuer Physik posmlevp hinzugefuegt
 *
 * Revision 3.8  1999/11/18 10:28:26  ellsiepe
 * Neue Variablennamen fuer Cosserat und fuer lineare Elastizitaet
 *
 * Revision 3.7  1999/02/19 17:07:53  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.6  1999/01/25 13:48:32  ellsiepe
 * Neue Namen fuer SolMises-Element; Ueberarbeitung einiger Texte
 *
 * Revision 3.5  1998/11/06 16:42:37  ellsiepe
 * Namen fuer Cosserat-Elemente
 *
 * Revision 3.4  1998/08/12 08:57:38  ellsiepe
 * Neue Namen von Physik-Variablen fuer Cosserat
 *
 * Revision 3.3  1998/07/10 11:32:17  ellsiepe
 * Einstellung der Default-Sprache (ENGLISH) in global.h
 *
 * Revision 3.2  1998/06/30 10:30:21  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.1  1998/06/04 15:36:30  ellsiepe
 * Materialparameter werden ueber Namen zugeordnet (mit Funktion PhysMatDef)
 * Datei phynames.h: Standard-Namen fuer interne Variablen und Materialparameter
 *
\*---------------------------------------------------------------------------*/

#ifndef PHYNAMES_H					/* include only once */
#define PHYNAMES_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

/*_____________ Namen von Materialparametern ________________________________*/


/*_____________ poqiphas.c  ________________________________*/

#define MATNAME_mu "mu"  
#define MATNAME_lamda "lamda"  
#define MATNAME_mu_L "mu_L"  
#define MATNAME_ns_0S "ns_0S"
#define MATNAME_rho_LR_0 "rho_LR0"  
#define MATNAME_k_L "k_L"  
#define MATNAME_Phase_G "Phase_G"  
#define MATNAME_Phase_M "Phase_M"
#define MATNAME_Phase_eps "Phase_eps"
#define MATNAME_Phase_eta "Phase_eta"
#define MATNAME_H_0 "H_0"
// #define MATNAME_g1 "body force in the e_1 direction"
// #define MATNAME_g2 "body force in the e_2 direction"
// #define MATNAME_g3 "body force in the e_3 direction"
#define MATNAME_Grav "Grav"  

/*_____________ Erklaerungen von Materialparametern _________________________*/

#ifdef	GERMAN

/*_____________ poqiphas.c ________________________________*/

#define MATNICK_mu "Lame Parameter mu"
#define MATNICK_lambda "Lame parameter lambda"
#define MATNICK_mu_L "Dynamische viskosität des Porenfluids"
#define MATNICK_ns_0S "Anfangs Festkörperanteil"
#define MATNICK_rho_LR_0 "Effektive Dichte Liquid"
#define MATNICK_Phase_G "Rissfestigkeit"  
#define MATNICK_Phase_M "Mobilittsparameter"  
#define MATNICK_Phase_eps "Längenkalenparameter" 
#define MATNICK_Phase_eta "Reststeifigkeit" 
#define MATNICK_H_0 "Initialie Rissenergie"
// #define MATNICK_g1 "Gravitationskonstante in e_1 Richtung"
// #define MATNICK_g2 "Gravitationskonstante in e_2 Richtung"
// #define MATNICK_g3 "Gravitationskonstante in e_2 Richtung"
#define MATNICK_Grav "Gravitationskonstante" 

#endif	/* GERMAN */

#ifdef	ENGLISH

/*_____________ poqiphas.c ________________________________*/

#define MATNICK_mu "Lame parameter mu"
#define MATNICK_lambda "Lame parameter lambda"
#define MATNICK_mu_L "Dynamic viscosity of pore liquid"
#define MATNICK_ns_0S "Initial porosity"
#define MATNICK_rho_LR_0 "Effective density of liquid"
#define MATNICK_Phase_G "Phase_G"  
#define MATNICK_Phase_M "Phase_M"  
#define MATNICK_Phase_eps "Phase_eps" 
#define MATNICK_Phase_eta "Phase_eta" 
#define MATNICK_Phase_Ener "Phase_Ener"
#define MATNICK_Op_0 "initial order parameter"
#define MATNICK_H_0 "initial pseudo elastic potential"
// #define MATNICK_g1 "body force in the e_1 direction"
// #define MATNICK_g2 "body force in the e_2 direction"
// #define MATNICK_g3 "body force in the e_3 direction"
#define MATNICK_Grav "Gravity" 

#endif	/* ENGLISH */

/*_____________ Namen von internen Variablen ________________________________*/

/*_____________ poqiphas.c ________________________________*/

#define VARNAME_EPS11 "EPS11"
#define VARNAME_EPS22 "EPS22"
#define VARNAME_EPS33 "EPS33"
#define VARNAME_EPS12 "EPS12"
 
#define VARNAME_EPSPOS11 "EPSPOS11"
#define VARNAME_EPSPOS22 "EPSPOS22"
#define VARNAME_EPSPOS33 "EPSPOS33"
#define VARNAME_EPSPOS12 "EPSPOS12"

#define VARNAME_EPSNEG11 "EPSNEG11"
#define VARNAME_EPSNEG22  "EPSNEG22"
#define VARNAME_EPSNEG33  "EPSNEG33"
#define VARNAME_EPSNEG12   "EPSNEG12"

#define VARNAME_SIG11 "SIG11"
#define VARNAME_SIG22 "SIG22"
#define VARNAME_SIG33 "SIG33"
#define VARNAME_SIG12 "SIG12"

#define VARNAME_TSE11 "TSE11"
#define VARNAME_TSE22 "TSE22"
#define VARNAME_TSE33 "TSE33"
#define VARNAME_TSE12 "TSE12"

#define VARNAME_WSPOS "WSPOS"
#define VARNAME_WSNEG "WSNEG"

#define VARNAME_WF1	"WF1"
#define VARNAME_WF2	"WF2"
#define VARNAME_WF3	"WF3"
#define VARNAME_NS	"NS"

#define	VARNAME_MAX		"MAX"

/*Eigenvektoren des isotropen Verzerrungstensors für poqhphas.c (erstmal für ebener Verzerrungszustand und Rotationssymmetrie weil faul), Y.R. */
#define VARNAME_N1_COEFF_1 "N1_COEFF_1"
#define VARNAME_N1_COEFF_2 "N1_COEFF_2"
#define VARNAME_N1_COEFF_3 "N1_COEFF_3"

#define VARNAME_N2_COEFF_1 "N2_COEFF_1"
#define VARNAME_N2_COEFF_2 "N2_COEFF_2"
#define VARNAME_N2_COEFF_3 "N2_COEFF_3"
//n_3 bei Rotationssymmetrie ist bekannt n_3 = (0,0,1) e_i und beim ebenen Verzerrungszustand n_3 = (0,0,0) e_i

#define VARNAME_TIME "TIME"

/*Variablen für me_ezz.c*/
#define VARNAME_ESTIM	"ESTIM"
#define VARNAME_SIZEF	"SIZEF"

/*_____________ Erklaerungen von internen Variablen _________________________*/

#ifdef	GERMAN

/*_____________ poqiphas.c ________________________________*/

//n_3 bei Rotationssymmetrie ist bekannt n_3 = (0,0,1) e_i und beim ebenen Verzerrungszustand n_3 = (0,0,0) e_i
#define VARNICK_EPS11	"Verzerrungen 1-1"
#define VARNICK_EPS22	"Verzerrungen 2-2"
#define VARNICK_EPS33	"Verzerrungen 3-3"
#define VARNICK_EPS12	"Verzerrungen 1-2"

#define VARNICK_EPSPOS11	"Positive Verzerrungen 1-1"
#define VARNICK_EPSPOS22	"Positive Verzerrungen 2-2"
#define VARNICK_EPSPOS33	"Positive Verzerrungen 3-3"
#define VARNICK_EPSPOS12	"Positive Verzerrungen 1-2"

#define VARNICK_EPSNEG11	"Negative Verzerrungen 1-1"
#define VARNICK_EPSNEG22	"Negative Verzerrungen 2-2"
#define VARNICK_EPSNEG33	"Negative Verzerrungen 3-3"
#define VARNICK_EPSNEG12	"Negative Verzerrungen 1-2"

#define VARNICK_SIG11	"Gesamtspannung 1-1"
#define VARNICK_SIG22	"Gesamtspannung 2-2"
#define VARNICK_SIG33	"Gesamtspannung 3-3"
#define VARNICK_SIG12	"Gesamtspannung 1-2"


#define VARNICK_TSE11	"Extraspannung 1-1"
#define VARNICK_TSE22	"Extraspannung 2-2"
#define VARNICK_TSE33	"Extraspannung 3-3"
#define VARNICK_TSE12	"Extraspannung 1-2"

#define VARNICK_WSPOS    "Positive elastische Energie"
#define VARNICK_WSNEG    "Negative elastische Energie"

#define VARNICK_WF1       "Filtergeschwindigkeit e_1"
#define VARNICK_WF2       "Filtergeschwindigkeit e_2"
#define VARNICK_WF3       "Filtergeschwindigkeit e_3"

#define VARNICK_MAX		"Maximum der elastischen Energie"

/*Eigenvektoren des isotropen Verzerrungstensors für poqhphas.c (erstmal für ebener Verzerrungszustand und Rotationssymmetrie weil faul), Y.R. */
#define VARNICK_N1_COEFF_1 "Koeffizient 1 von Eigenvektor 1 des Verzerrungstensors"
#define VARNICK_N1_COEFF_2 "Koeffizient 2 von Eigenvektor 1 des Verzerrungstensors"
#define VARNICK_N1_COEFF_3 "Koeffizient 3 von Eigenvektor 1 des Verzerrungstensors"

#define VARNICK_N2_COEFF_1 "Koeffizient 1 von Eigenvektor 2 des Verzerrungstensors"
#define VARNICK_N2_COEFF_2 "Koeffizient 2 von Eigenvektor 2 des Verzerrungstensors"
#define VARNICK_N2_COEFF_3 "Koeffizient 3 von Eigenvektor 2 des Verzerrungstensors"

#define VARNICK_TIME "Akkumulierte DAE-Zeitschritte"

/*Variablen für me_ezz.c*/
#define VARNICK_ESTIM	"Fehlerindikator"
#define VARNICK_SIZEF	"Groessenindikator"

#endif	/* GERMAN */

#ifdef	ENGLISH

/*_____________ poqiphas.c ________________________________*/

#define VARNICK_EPS11	"Strains 1-1"
#define VARNICK_EPS22	"Strains 2-2"
#define VARNICK_EPS33	"Strains 3-3"
#define VARNICK_EPS12	"Strains 1-2"

#define VARNICK_EPSPOS11	"Positive Strains 1-1"
#define VARNICK_EPSPOS22	"Positive Strains 2-2"
#define VARNICK_EPSPOS33	"Positive Strains 3-3"
#define VARNICK_EPSPOS12	"Positive Strains 1-2"

#define VARNICK_EPSNEG11	"Negative Strains 1-1"
#define VARNICK_EPSNEG22	"Negative Strains 2-2"
#define VARNICK_EPSNEG33	"Negative Strains 3-3"
#define VARNICK_EPSNEG12	"Negative Strains 1-2"

#define VARNICK_SIG11	"Total stress 1-1"
#define VARNICK_SIG22	"Total stress 2-2"
#define VARNICK_SIG33	"Total stress 3-3"
#define VARNICK_SIG12	"Total stress 1-2"


#define VARNICK_TSE11	"Extra stress 1-1"
#define VARNICK_TSE22	"Extra stress 2-2"
#define VARNICK_TSE33	"Extra stress 3-3"
#define VARNICK_TSE12	"Extra stress 1-2"

#define VARNICK_WSPOS    "Positive elastic energy"
#define VARNICK_WSNEG    "Negative elastic energy"

#define VARNICK_WF1       "Filtervelocity e_1"
#define VARNICK_WF2       "Filtervlocity e_2"
#define VARNICK_WF3       "Filtervelocity e_3"

#define VARNICK_MAX		"Maximum of elastic energy"

/*Eigenvektoren des isotropen Verzerrungstensors für poqhphas.c (erstmal für ebener Verzerrungszustand und Rotationssymmetrie weil faul), Y.R. */
#define VARNICK_N1_COEFF_1 "Coefficient 1 of eigenvector 1 of strain tensor"
#define VARNICK_N1_COEFF_2 "Coefficient 2 of eigenvector 1 of strain tensor"
#define VARNICK_N1_COEFF_3 "Coefficient 3 of eigenvevtor 1 of strain tensor"

#define VARNICK_N2_COEFF_1 "Coefficient 1 of eigenvector 2 of strain tensor"
#define VARNICK_N2_COEFF_2 "Coefficient 2 of eigenvector 2 of strain tensor"
#define VARNICK_N2_COEFF_3 "Coefficient 3 of eigenvector 2 of strain tensor"

#define VARNICK_TIME "Accumulated DAE-time"

/*Variablen für me_ezz.c*/
#define VARNICK_ESTIM	"Fehlerindikator"
#define VARNICK_SIZEF	"Groessenindikator"


#endif	/* ENGLISH */

#endif	/* PHYNAMES_H */

/*______________________________ End of File ________________________________*/
