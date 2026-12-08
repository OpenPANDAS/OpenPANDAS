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

#define MATNAME_AXIAL   "AXIAL"			/* Axialsymmetrisch?         */
#define	MATNAME_ANISO	"ANISO"			/* Anisotropie?		     */
#define	MATNAME_INHOMO	"INHOMO"		/* Inhomogen?		     */
#define	MATNAME_FIBCOMP	"FIBCOMP"	  	/* Fasern mit Druckspannung? */
#define	MATNAME_VARSTIFF "VARSTIFF"	  	/* Fasern Variable Steifigk.?*/
#define	MATNAME_ANISOPERM "ANISOPERM"	  	/* Anisotrope Permeabilitaet?*/
#define	MATNAME_VARPOR   "VARPOR"	  	/* Variable Porositaet?*/
#define	MATNAME_VARPERM   "VARPERM"	  	/* Variable Permeabilitaet?*/
#define	MATNAME_VARCFIX   "VARCFIX"	  	/* Variable Permeabilitaet?*/
#define	MATNAME_VARLAME   "VARLAME"	  	/* Variable Steifigkeit?*/
#define	MATNAME_INTRAFIBR  "INTRAFIBR"	  	/* Intrafibrillares Porenfluid?*/
#define	MATNAME_VARCFC  "VARCFC"	  	/* Variable cfc Verteilung?  */
#define	MATNAME_SURFCART1   "SURFCART1"
#define	MATNAME_SURFCART2   "SURFCART2"
#define	MATNAME_SURFCART3   "SURFCART3"

#define	MATNAME_INTERACT "INTERACT"

#define MATNAME_DONNAN	"DONNAN"		/* Donnan beruecksichtigen?  */
#define MATNAME_C4_OSM	"C4_OSM"		/* Tangente aus C4_OSM?      */
#define MATNAME_CHEMEXP	"CHEMEXP"		/* chemische Expansion beruecksichtigen?  */
#define MATNAME_INCLUSION	"INCLUSION"		/* Einschluesse beruecksichtigen?  */

#define MATNAME_CFCANISO "CFCANISO"		/* Cfcaniso beruecksichtigen?  */

#define MATNAME_MIXTURE "MIXTURE"		/* Mischphase/id. Gasgesetz? */
#define MATNAME_POREL	"POREL"			/* Elastizitaetsges. poroes? */
#define MATNAME_OPTIM	"OPTIM"			/* Parameter Optimierung     */
#define MATNAME_VISCO	"VISCO"			/* Viskoplastizitaet?	     */
#define MATNAME_VISCO_FIB	"VISCO_FIB"	/* Viskoplastizitaet der Fasern?	*/

#define	MATNAME_VISEL	"VISEL"			/* Viskoelastizitaet?	     */
#define	MATNAME_PSIFL	"PSIFL"			/* Viskoelastizitaet?	     */
#define	MATNAME_IEVOL	"IEVOL"  		/* Evolglg. akt./Zwischkonf.?*/
#define	MATNAME_OGDEQ	"OGDEQ"			/* Elast. Ogden/Neo-Hooke?   */
#define	MATNAME_OGDNEQ	"OGDNEQ"		/* Visel. Ogden/Neo-Hooke?   */
#define	MATNAME_VOLTERM	"VOLTERM"		/* Vol.Erweit. Eipper/Markert*/
#define	MATNAME_FLUID	"FLUID" 		/* inkomp./komp. Porenfluid  */
#define	MATNAME_COMPACT	"COMPACT"		/* el./viskoel. Kompresspkt. */
#define	MATNAME_MAXWELL	"MAXWELL"		/* Anzahl Maxwellkoerper     */

#define MATNAME_NOISE	"NOISE"			/* Verrauschungsfaktor       */
#define MATNAME_PENALTY	"PENALTY"		/* Penaltyparameter          */

#define MATNAME_MU	"MU"			/* Lame-Konstanten	     */
#define MATNAME_LAMBDA	"LAMBDA"
#define MATNAME_ALPHAS	"ALPHAS"
#define MATNAME_MS	"MS"
#define	MATNAME_MU0	"MU0"			/* Lame-Konstanten (visko)   */
#define	MATNAME_LAM0	"LAM0"



#define	MATNAME_MUTILD	"MUTILD"			/* Lame-Konstanten (visko)   */
#define	MATNAME_GAMB	"GAMB"

#define	MATNAME_LAM	"LAM"			
#define	MATNAME_ZETA	"ZETA"			/* Viskositaet Matrix        */

#define MATNAME_NSMAX	"NSMAX"			/* Max Volumenanteil Solid Ref.  */
#define	MATNAME_XIM	"XIM"			/* Viskositaet Fasern        */

#define MATNAME_MUTILD1O	"MUTILD1O"
#define MATNAME_MUTILD2O	"MUTILD2O"
#define MATNAME_MUTILD3O	"MUTILD3O"

#define MATNAME_GAMB1O	"GAMB1O"
#define MATNAME_GAMB2O	"GAMB2O"
#define MATNAME_GAMB3O	"GAMB3O"


#define MATNAME_NF0S	"NF0S"			/* Volumenanteil Fluid Ref.  */
#define MATNAME_NS0S	"NS0S"			/* Volumenanteil Solid Ref.  */
#define MATNAME_KS0S	"KS0S"			/* Darcy-Parameter	     */
#define MATNAME_KS0X	"KS0X"			/* intr. Permeab. X-Richtung */
#define MATNAME_KS0Y	"KS0Y"			/* intr. Permeab. Y-Richtung */
#define MATNAME_KS0Z	"KS0Z"			/* intr. Permeab. Z-Richtung */
#define MATNAME_RHOSR	"RHOSR"     	        /* Reale Dichte Solid	     */
#define MATNAME_RHOSR0S	"RHOSR0S"     	        /* Reale Dichte Solid (t0)   */
#define MATNAME_TS0	"TS0"			/* Festkoerper-Anfangstemperatur */
#define MATNAME_kSW0X 	"kSW0X"			/* Festkoerper-Waermeleitfaehigkeit */
#define MATNAME_kSW0Y 	"kSW0Y"			/* Festkoerper-Waermeleitfaehigkeit */
#define MATNAME_kSW0Z 	"kSW0Z"			/* Festkoerper-Waermeleitfaehigkeit */
#define MATNAME_CSV0 	"CSV0"			/* spez. Festkoerper-Waermekapazitaet */
#define MATNAME_CVS  	"CVS"			/* spez. Waermekap. Solid    */
#define MATNAME_KSTS  	"KSTS"			/* Waermeleitkoef. Soild     */

#define MATNAME_KF	"KF"			/* Darcy-Parameter	     */
#define MATNAME_MUFR0	"MUFR0"			/* Fluidviskositaet	     */
#define MATNAME_KS	"KS"			/* intrinsische Permeabil.   */
#define MATNAME_KF0	"KF0"			/* Darcy-Parameter	     */
#define MATNAME_KS0	"KS0"			/* Darcy-Parameter	     */
#define MATNAME_BS0	"BS0"			/* Forchheimer-Parameter     */
#define MATNAME_BS0G	"BS0G"			/* Forchheimer-Parameter     */
#define MATNAME_GAMFR	"GAMFR"			/* Reale Wichte Fluid	     */
#define MATNAME_GAMFR0	"GAMFR0"		/* Reale Wichte Fluid Ref.   */

#define MATNAME_NL0S 	"NL0S"			/* Volumenanteil Liquid Ref. */
#define MATNAME_NG0S 	"NG0S"			/* Volumenanteil Gas Ref.    */
#define MATNAME_RHOLR 	"RHOLR"			/* Reale Dichte Liquid       */
#define MATNAME_RHOGR0 	"RHOGR0"		/* Reale Dichte Gas Ref.     */

#define MATNAME_MLG 	"MLG"			/* Spez. Param. Mischphase   */

#define MATNAME_CCAT0 	"CCAT0"
#define MATNAME_POSM0 	"POSM0"
#define MATNAME_NI0S 	"NI0S"
#define MATNAME_LAMI 	"LAMI"
#define MATNAME_MUI 	"MUI"
#define MATNAME_KSI	"KSI"

#define MATNAME_KPAR	"KPAR"
#define MATNAME_KSENK	"KSENK"
#define MATNAME_THETAK	"THETAK"

#define MATNAME_A0 	"A0"
#define MATNAME_B0 	"B0"
#define MATNAME_GAM_EXT    "GAM_EXT"
#define MATNAME_GAM_INT    "GAM_INT"
#define MATNAME_PHI_EXT    "PHI_EXT"
#define MATNAME_PHI_INT    "PHI_INT"

#define MATNAME_VOLFAC	"VOLFAC"		/* Faktor vor Volumenterm    */
#define MATNAME_RHOGR0	"RHOGR0"		/* Reale Dichte Gas Ref.     */
#define MATNAME_RHOFR0	"RHOFR0"		/* Reale Dichte Fluid Ref.   */
#define MATNAME_RHOSR	"RHOSR"			/* Reale Dichte Solid	     */
#define MATNAME_RHOFR	"RHOFR"			/* Reale Dichte Fluid	     */
#define MATNAME_MUFR	"MUFR"			/* Reale Viskositaet Fluid   */
#define MATNAME_RHO	"RHO"			/* Dichte einphasig	     */

#define MATNAME_CFC0S   "CFC0S"		        /* Anfangskonzentration cfc  */
#define MATNAME_CFCNP   "CFCNP"		        /* Anfangskonz. cfc im NP    */
#define MATNAME_CFCAF   "CFCAF"		        /* Anfangskonz. cfc im AF    */
#define MATNAME_C0BC    "C0BC"		        /* Anfangskonzentration c0bc */
#define MATNAME_CEBC    "CEBC"		        /* Endkonzentration cEbc     */

#define MATNAME_TF0	"TF0"		        /* Fluid-Anfangstemperatur */
#define MATNAME_kFW0X 	"kFW0X"			/* Fluid-Waermeleitfaehigkeit */
#define MATNAME_kFW0Y 	"kFW0Y"			/* Fluid-Waermeleitfaehigkeit */
#define MATNAME_kFW0Z 	"kFW0Z"			/* Fluid-Waermeleitfaehigkeit */
#define MATNAME_CFV0	"CFV0"			/* spez. Fluid-Waermekapazitaet */

#define MATNAME_MUL	"muL"			/* Darcy-Parameter	     */
#define MATNAME_NL0S 	"NL0S"			/* Volumenanteil Liquid Ref. */
#define MATNAME_RHOLR0 	"RHOLR0"		/* Reale Dichte Liquid       */
#define MATNAME_CVL  	"CVL"			/* spez. Waermekap. Liquid   */
#define MATNAME_KLTL  	"KLTL"			/* Waermeleitkoef. Liquid    */
#define MATNAME_KEPSL  	"KEPSL"			/* Waermeaustauschkoef. (SL) */

#define MATNAME_MUG	"muG"			/* Darcy-Parameter	     */
#define MATNAME_P0      "P0"		        /* Ruhedruck                 */
#define MATNAME_GRAVITY "GRAVITY"		/* Betrag Erdbeschleunigung  */
#define MATNAME_NG0S 	"NG0S"			/* Volumenanteil Gas Ref.    */
#define MATNAME_RHOGR0 	"RHOGR0"		/* Reale Dichte Gas Ref.     */
#define MATNAME_SGK	"SGK"			/* spez. Gaskonstante	     */
#define MATNAME_CVA  	"CVA"			/* spez. Waermekap. Luft     */

#define MATNAME_CVG  	"CVG"			/* spez. Waermekap. Gas     */

#define MATNAME_CVW  	"CVW"			/* spez. Waermekap. Vapour   */
#define MATNAME_KGTG  	"KGTG"			/* Waermeleitkoef. Gas       */
#define MATNAME_KEPSG  	"KEPSG"			/* Waermeaustauschkoef. (SG) */
#define MATNAME_GAMMAL	"GAMMAL"

#define MATNAME_trans	"trans"			/* Abfrage fuer transient     */

#define MATNAME_kUE 	"kUE"			/* Waermeuebergangskoeffizient */
#define MATNAME_alphav 	"alphav"		/* Waerme-Austauschflaeche */
#define MATNAME_alphas 	"alphas"		/* Waerme-Ausdehnungskoeffizient */

#define MATNAME_B1	"B1"			/* Volumenkraft 1-Richtung   */
#define MATNAME_B2	"B2"			/* Volumenkraft 2-Richtung   */
#define MATNAME_B3	"B3"			/* Volumenkraft 3-Richtung   */
#define MATNAME_RHEAT	"RHEAT"			/* Waermequelle              */

#define MATNAME_ALPHA	"ALPHA"			/* Fliessbedingung Ehlers    */
#define MATNAME_BETA	"BETA"
#define MATNAME_GAMMA	"GAMMA"
#define MATNAME_DELTA	"DELTA"
#define MATNAME_EPS	"EPS"
#define MATNAME_KAPPA	"KAPPA"
#define MATNAME_M	"M"
#define MATNAME_GAMO0	"GAMO0"			/* Ogden Elast.-Gesetz       */
#define MATNAME_MU1O0	"MU1O0"
#define MATNAME_MU2O0	"MU2O0"
#define MATNAME_MU3O0	"MU3O0"
#define MATNAME_AL1O0	"AL1O0"
#define MATNAME_AL2O0	"AL2O0"
#define MATNAME_AL3O0	"AL3O0"

#define MATNAME_GAMO	"GAMO"			/* Ogden Viskoelast.-Gesetz  */
#define MATNAME_MU1O	"MU1O"
#define MATNAME_MU2O	"MU2O"
#define MATNAME_MU3O	"MU3O"
#define MATNAME_AL1O	"AL1O"
#define MATNAME_AL2O	"AL2O"
#define MATNAME_AL3O	"AL3O"

#define MATNAME_SM	"SM"			/* Fliessregel Diebels/Ells. */
#define MATNAME_GM	"GM"
#define MATNAME_S01	"S01"
#define MATNAME_G01	"G01"
#define MATNAME_I02	"I02"
#define MATNAME_IM	"IM"
#define MATNAME_I01	"I01"

#define MATNAME_PSI1	"PSI1"
#define MATNAME_PSI2	"PSI2"
#define MATNAME_PSIFL	"PSIFL"

#define MATNAME_ETA	"ETA"			/* Viskoplast./Viskoelast.   */
#define MATNAME_SIG0	"SIG0"
#define MATNAME_R	"R"

#define MATNAME_B	"B"			/* Def.abh. Darcy (MatLinpl) */

#define MATNAME_a	"a"     		/* van Genuchten             */
#define MATNAME_j	"j"     		
#define MATNAME_h	"h"     		
#define MATNAME_g	"g"     		
#define MATNAME_e	"e"     		

#define MATNAME_pi	"pi"     		/* KF-Festkoerperdeformation */

#define MATNAME_sLres	"sLres"     		/* residuale Liquidsaettigung*/
#define MATNAME_sGres	"sGres"     		/* residuale Liquidsaettigung*/
#define MATNAME_SNWRES	"sNWres"     		/* residuale Liquidsaettigung*/
#define MATNAME_SWRES	"sWres"     		/* residuale Liquidsaettigung*/

#define MATNAME_RTHETA	"RTHETA"		/* RTheta                    */
#define MATNAME_RGAS	"RGAS"    		/* Gaskonstante              */
#define MATNAME_AM	"AM"    		/* Molmasse Luft             */
#define MATNAME_WM	"WM"    		/* Molmasse Wasser           */
#define MATNAME_EPSWG0	"EPSWG0"    		/* Innere Ener. Dampf T=273K */
#define MATNAME_EPSAG0	"EPSAG0"    		/* Innere Ener. Dampf T=273K */

#define MATNAME_EPSG0	"EPSG0"    		/* Innere Ener. Gas T=273K */

#define MATNAME_DIFAW0	"DIFAW0"    		/* Innere Ener. Dampf T=273K */
#define MATNAME_PGREF	"PGREF"    		/* Innere Ener. Dampf T=273K */
#define MATNAME_TGREF	"TGREF"    		/* Innere Ener. Dampf T=273K */
#define MATNAME_TGTHETA	"TGTHETA"    		/* Innere Ener. Dampf T=273K */
#define MATNAME_TG0	"TG0"    		/* TG0                       */
#define MATNAME_TL0	"TL0"    		/* TL0                       */
#define MATNAME_CBAR0 	"CBAR0"			/* Anfangskonzentration      */
#define MATNAME_DCBAR 	"DCBAR"			/* Delta \bar c              */
#define MATNAME_TCBAR 	"TCBAR"			/* Delta t                   */
#define MATNAME_CLIQ	"CLIQ"			/* Konzentration des Liquids */
#define MATNAME_CFC0S	"CFC0S"			/* Anfangskonzentration      */
#define MATNAME_DAN 	"DAN"		  	/* Diffusionskoef. Anionen   */
#define MATNAME_DCAT 	"DCAT"		  	/* Diffusionskoef. Kationen  */
#define MATNAME_MUA0	"MUA0"			/* Standardpotential Anionen */
#define MATNAME_MUC0	"MUC0"			/* Standardpotential Kationen*/
#define MATNAME_MANM	"MANM"			/* Molare Masse Anionen      */
#define MATNAME_MCATM	"MCATM"			/* Molare Masse Kationen     */
#define MATNAME_ZAN 	"ZAN"		  	/* Velenz der Anionen        */
#define MATNAME_ZCAT 	"ZCAT"		  	/* Velenz der Kationen       */
#define MATNAME_ZFC 	"ZFC"		  	/* Velenz der geb. Ladungen  */

#define MATNAME_RTHETAO	"RTHETAO"		/* R.Theta (osm. Druck Nils) */

#define MATNAME_RTHETA	"RTHETA"		/* R.Theta                   */
#define MATNAME_FARADAY "FARADAY"		/* Faraday-Konstante	     */
#define MATNAME_PERMITY "PERMITY"		/* Elektrische Permittivitaet*/

#define MATNAME_T1	"T1"			/* Endpunkt steigerung anulus  */
#define MATNAME_T2	"T2"			/* Endpunkt steigerung nucleus */
#define MATNAME_T3	"T3"			/* Startpunkt absenkung am Rand*/
#define MATNAME_T4	"T4"			/* Dauer der absenkung am Rand */

#define MATNAME_MUC	"MUC"			/* Cosserat		     */
#define MATNAME_LC	"LC"
#define MATNAME_K1	"K1"
#define MATNAME_K2	"K2"

#define MATNAME_K0	"K0"			/* isotrope Verf. (v.Mises)  */
#define MATNAME_KINF	"KINF"
#define MATNAME_A	"A"
#define MATNAME_H	"H"

#define MATNAME_K_1	"K_1"           /* Plasti hardening Okan      */
#define MATNAME_K_2	"K_2"

#define MATNAME_AG	"AG"
#define MATNAME_BG	"BG"
#define MATNAME_CG	"CG"

#define MATNAME_CBETSTAR "CBETSTAR"
#define MATNAME_CEPSSTAR "CEPSSTAR"

#define MATNAME_GAMMA0	"GAMMA0"
#define MATNAME_BETA0	"BETA0"
#define MATNAME_DELTA0	"DELTA0"
#define MATNAME_EPS0	"EPS0"

#define MATNAME_CGAMMV	"CGAMMV"
#define MATNAME_CBETAV	"CBETAV"
#define MATNAME_CDELTV	"CDELTV"
#define MATNAME_CEPSV	"CEPSV"
#define MATNAME_CGAMMD	"CGAMMD"
#define MATNAME_CBETAD	"CBETAD"
#define MATNAME_CDELTD	"CDELTD"
#define MATNAME_CEPSD	"CEPSD"

#define MATNAME_GAMMAST	"GAMMAST"
#define MATNAME_BETAST	"BETAST"
#define MATNAME_DELTAST	"DELTAST"
#define MATNAME_EPSST	"EPSST"

#define MATNAME_FIBRE1_1  "FIBRE1_1"		/* Anisotropie Nils          */
#define MATNAME_FIBRE1_2  "FIBRE1_2"
#define MATNAME_FIBRE1_3  "FIBRE1_3"

#define MATNAME_FIBRE2_1  "FIBRE2_1"		/* Anisotropie Nils          */
#define MATNAME_FIBRE2_2  "FIBRE2_2"
#define MATNAME_FIBRE2_3  "FIBRE2_3"


#define MATNAME_PHI_0    "PHI_0"		/* Anisotropie Nils          */
#define MATNAME_ALPHA0  "ALPHA0"
#define MATNAME_ALPHA1  "ALPHA1"
#define MATNAME_ALPHA2  "ALPHA2"
#define MATNAME_ALPHA3  "ALPHA3"
#define MATNAME_ALPHA4  "ALPHA4"
#define MATNAME_ALPHA5  "ALPHA5"
#define MATNAME_ALPHA6  "ALPHA6"
#define MATNAME_ALPHA7  "ALPHA7"
#define MATNAME_ALPHA8  "ALPHA8"
#define MATNAME_ALPHA9  "ALPHA9"
#define MATNAME_ALPHA10 "ALPHA10"

#define MATNAME_nS_0S "nS_0S"  /*initial porosity*/
#define MATNAME_k_F "k_F"  /*dynamic viscosity*/
#define MATNAME_Grav "Grav"  /*gravity*/
#define MATNAME_Phase_G "Phase_G"  /*Phase field Mueller Kuhn*/
#define MATNAME_Phase_M "Phase_M"
#define MATNAME_Phase_eps "Phase_eps"
#define MATNAME_Phase_eta "Phase_eta"
#define MATNAME_Phase_Ener "Phase_Ener"
#define MATNAME_Op_0 "initial order parameter"
#define MATNAME_MAX_0 "initial pseudo elastic potential"
#define MATNAME_g1 "body force in the e_1 direction"
#define MATNAME_g2 "body force in the e_2 direction"
#define MATNAME_g3 "body force in the e_3 direction"
//#define MATNAME_kappa "kappa"
#define MATNAME_rho_FR "Reale density des Fluids"
#define MATNAME_rho_SR "Reale density des solids"
#define MATNAME_MU_F "dynamic viscosity"

#define MATNAME_BETA1_VI  "BETA1_VI"		/* Anisotropie Nils          */
#define MATNAME_BETA1_VO  "BETA1_VO"
#define MATNAME_BETA1_DI  "BETA1_DI"
#define MATNAME_BETA1_DO  "BETA1_DO"

#define MATNAME_BETA2_VI  "BETA2_VI"		/* Anisotropie Nils          */
#define MATNAME_BETA2_VO  "BETA2_VO"
#define MATNAME_BETA2_DI  "BETA2_DI"
#define MATNAME_BETA2_DO  "BETA2_DO"

#define MATNAME_BETA1O1  "BETA1O1"		/* Anisotropie Nils          */
#define MATNAME_BETA1O2  "BETA1O2"
#define MATNAME_BETA1O3  "BETA1O3"

#define MATNAME_BETA2O1  "BETA2O1"		/* Anisotropie Nils          */
#define MATNAME_BETA2O2  "BETA2O2"
#define MATNAME_BETA2O3  "BETA2O3"

#define MATNAME_FIBRE1_1  "FIBRE1_1"		/* Anisotropie Nils          */
#define MATNAME_FIBRE1_2  "FIBRE1_2"
#define MATNAME_FIBRE1_3  "FIBRE1_3"

#define MATNAME_FIBRE2_1  "FIBRE2_1"		/* Anisotropie Nils          */
#define MATNAME_FIBRE2_2  "FIBRE2_2"
#define MATNAME_FIBRE2_3  "FIBRE2_3"

/*___ Namen von Materialparametern, Erweiterungen A.W. dreiphasen ___________*/

#define MATNAME_FRACREL	"FRACREL"  		/* Volumenanteil-Beziehung   */
#define MATNAME_ANISODI	"ANISODI"  		/* Anisotrope Diffusion      */
#define MATNAME_ANISOVS	"ANISOVS"  		/* Anisotrope Blutperfusion  */


#define MATNAME_MUTILD0  "MUTILD0"                 /* Anisotropie Markert */
#define MATNAME_GAMB0    "GAMB0"

#define MATNAME_NB0S 	"NB0S"			/* Volumenanteil Blut 	     */
#define MATNAME_NI0S 	"NI0S"			/* Volumenanteil Inter.Fluid */
#define MATNAME_KB0S 	"KB0S"			/* Permeabilit"at Blut 	     */
#define MATNAME_KI0S 	"KI0S"			/* Permeabilit"at Inter.Fluid*/
#define MATNAME_BS0	    "BS0"			/* Forchheimer-Parameter     */
#define MATNAME_DD 	    "DD"			/* Diffusionskoeff. Drug iso */
#define MATNAME_MUTILD01  "MUTILD01"                 /* Anisotropie Markert */
#define MATNAME_GAMB01    "GAMB01"
#define MATNAME_MUTILD02  "MUTILD02"                 /* Anisotropie Markert */
#define MATNAME_GAMB02    "GAMB02"
#define MATNAME_MUTILD03  "MUTILD03"                 /* Anisotropie Markert */
#define MATNAME_GAMB03    "GAMB03"

#define MATNAME_KBbar 	"KBbar"			/* aniso scale param. blood  */
#define MATNAME_Kbar 	"Kbar"			/* aniso scale parameter     */
#define MATNAME_Dbar 	"Dbar"			/* aniso scale parameter     */

#define MATNAME_DD11 	"DD11"			/* Diffkoeff. aniso diag     */
#define MATNAME_DD22 	"DD22"			/* Diffkoeff. aniso diag     */
#define MATNAME_DD33 	"DD33"			/* Diffkoeff. aniso diag     */

#define MATNAME_DD12 	"DD12"			/* Diffkoeff. aniso nebendiag*/
#define MATNAME_DD13 	"DD13"			/* Diffkoeff. aniso nebendiag*/
#define MATNAME_DD23 	"DD23"			/* Diffkoeff. aniso nebendiag*/

#define MATNAME_RHOBR	"RHOBR"			/* Reale Dichte Blut	     */
#define MATNAME_RHOIR	"RHOIR"			/* Reale Dichte Inter	     */

#define MATNAME_MUBR	"MUBR"			/* Reale Viskositaet Blut    */
#define MATNAME_MUIR	"MUIR"			/* Reale Viskositaet Inter   */

#define MATNAME_DPMAX	"DPMAX"			/* max. Druckdifferenz	     */
#define MATNAME_SBMAX	"SBMAX"			/* max. Saettigung Blut	     */
#define MATNAME_SBMIN	"SBMIN"			/* min. Saettigung Blut	     */

#define MATNAME_MUA		"MUA"			/* Lame-Konstanten aniso     */
#define MATNAME_LAMA	"LAMA"	    	/* Lame-Konstanten aniso     */
#define MATNAME_LAMAA	"LAMAA"		    /* Lame-Konstanten aniso     */
#define MATNAME_ALPHAINT "ALPHAINT"
#define MATNAME_MUINT  "MUINT"

/*___ Namen von Materialparametern, Erweiterungen A.S. drei Phasen ___________*/

#define MATNAME_mu_l  "Dynamische Viskositaet Fluessigkeit"
#define MATNAME_mu_LR  "Dynamische Viskositaet Fluessigkeit"
#define MATNAME_mu_g  "Dynamische Viskositaet Gas"
#define MATNAME_mu_GR  "Dynamische Viskositaet Gas"
#define MATNAME_rho_LR  "Effektive Dichte Fluessigkeit"
#define MATNAME_p_atm  "Atmosphaerendruck"
#define MATNAME_rho_GR_atm  "Dichte Gas (Atmosphaere)"
#define MATNAME_R_G  "Spezifische Gaskonstante"
#define MATNAME_theta  "Temperatur"
#define MATNAME_sres_l  "Rest-Saettigung Fluessigkeit"
#define MATNAME_sL_res  "Rest-Saettigung Fluessigkeit"
#define MATNAME_sres_g  "Rest-Saettigung Gas"
#define MATNAME_sG_res  "Rest-Saettigung Gas"
#define MATNAME_p_d  "Entry pressure"
#define MATNAME_pd  "Entry pressure"
#define MATNAME_lambda_dist  "Pore size distribution factor"
#define MATNAME_ld  "Pore size distribution factor"
#define MATNAME_pcsl_a  "Konstante a"
#define MATNAME_pcsl_b  "Konstante b"
#define MATNAME_pcsl_c  "Konstante c"
#define MATNAME_pcsl_d  "Konstante d"
#define MATNAME_KAP_lim  "Uebergang BC zu vG"
#define MATNAME_KS_0S  "Intrinsischer Permeabilitaetsfaktor"

/*_____________ Erklaerungen von Materialparametern _________________________*/

#ifdef	GERMAN

#define	MATNICK_AXIAL	"Axialsymetrisch?"
#define	MATNICK_ANISO	"Anisotropie?"
#define	MATNICK_INHOMO	"Inhomogen?"
#define	MATNICK_FIBCOMP	"Fasern mit Druckspannung?"
#define	MATNICK_VARSTIFF "Fasern Variable Steifigk.?"
#define	MATNICK_VARCFC  "Variable cfc Verteilung?"

#define	MATNICK_ANISOPERM "Anisotrope Permeabilitaet?"
#define	MATNICK_VARPOR   "Variable Porositaet?"
#define	MATNICK_VARPERM   "Variable Permeabilitaet?"
#define	MATNICK_VARCFIX   "Variable concentrations of fixed charges?"
#define	MATNICK_VARLAME   "Variable Lame constants?"
#define	MATNICK_INTRAFIBR "Intrafibrillares Fluid?"

#define	MATNICK_SURFCART1 "Gelenkflaechenummer1"
#define	MATNICK_SURFCART2 "Gelenkflaechenummer2"
#define	MATNICK_SURFCART3 "Gelenkflaechenummer3"

#define	MATNICK_INTERACT "Interaktion der Fasern?"

#define MATNICK_DONNAN	"Donnan beruecksichtigen?"
#define MATNICK_C4_OSM	"Tangente aus C4_OSM?"
#define MATNICK_CHEMEXP	"Chemische Expansion beruecksichtigen?"
#define MATNICK_INCLUSION	"Einschluesse beruecksichtigen?"

#define MATNICK_MIXTURE "Mischphase/ideales Gasgesetz?"
#define MATNICK_POREL	"Elastizitaetsgesetz poroes?"
#define MATNICK_OPTIM	"Parameter Optimierung?"
#define MATNICK_VISCO	"Viskoplastizitaet?"
#define MATNICK_VISCO_FIB	"Viskoplastizitaet der Fasern?"
#define MATNICK_VISEL	"Viskoelastizitaet?"

#define	MATNICK_PSIFL	"Fliessregel Mahnkopf?"
#define MATNICK_VISEL	"Viskoelast/plastizitaet?"
#define	MATNICK_IEVOL	"Evolglg. akt./Zwischkonf.?"
#define	MATNICK_OGDEQ	"Elast. Ogden/Neo-Hooke?"
#define	MATNICK_OGDNEQ	"Visel. Ogden/Neo-Hooke?"
#define	MATNICK_VOLTERM	"Vol. Erweit. Eipper/Markert"
#define	MATNICK_COMPACT	"el./viskoel. Kompressionspunkt"
#define	MATNICK_FLUID	"inkomp./komp. Porenfluid"
#define	MATNICK_MAXWELL	"Anzahl Maxwell-Koerper"

#define MATNICK_NOISE	"Verrauschungsfaktor"
#define MATNICK_PENALTY	"Penaltyparameter"

#define MATNICK_MUS	"Lame-Konstante mus"
#define MATNICK_MU	"Lame-Konstante mu"
#define MATNICK_LAMBDA	"Lame-Konstante lambda"
#define MATNICK_ALPHAS	"Waermeaustauskoeffizient Solid"
#define MATNICK_MS	""
#define	MATNICK_MU0	"Lame-Konstante mu0 (visko)"
#define	MATNICK_LAM0	"Lame-Konstante lam0 (visko)"
#define MATNICK_LAM	"Lame-Konstante lambda (visko)"
#define	MATNICK_ZETA	"Viskositaet zeta"

#define	MATNICK_MUTILD	"Lame-Konstante mutild (visko)"
#define	MATNICK_GAMB	"Lame-Konstante gamb (visko)"
#define	MATNICK_XIM	"Viskositaet Fasern xi_m"

#define MATNICK_MUTILD1O    "Visko fasern Parameter: MUTILD"                 
#define MATNICK_GAMB1O      "Visko fasern Parameter: GAMB"
#define MATNICK_MUTILD2O    "Visko fasern Parameter: MUTILD"                 
#define MATNICK_GAMB2O      "Visko fasern Parameter: GAMB"
#define MATNICK_MUTILD3O    "Visko fasern Parameter: MUTILD"                 
#define MATNICK_GAMB3O      "Visko fasern Parameter: GAMB"


#define MATNICK_NSMAX	"max Volumenanteil Solid (Ref.)"	
#define MATNICK_NF0S	"Volumenanteil Fluid (Ref.)"
#define MATNICK_NS0S	"Volumenanteil Solid (Ref.)"
#define MATNICK_KF	"Darcy-Permeabilitaet"
#define MATNICK_KS	"intrinsische Permeabilitaet"
#define MATNICK_KF0	"Darcy-Permeabilitaet"
#define MATNICK_KS0	"intrinsische Permeabilitaet"
#define MATNICK_BS0	"Forchheimer Konstante"
#define MATNICK_BS0G	"Forchheimer Konstante"
#define MATNICK_GAMFR	"Reale Wichte Fluid"
#define MATNICK_GAMFR0	"Reale Wichte Fluid (Ref.)"

#define MATNICK_NL0S    "Volumenanteil Liquid (Ref.)"
#define MATNICK_NG0S    "Volumenanteil Gas (Ref.)"
#define MATNICK_RHOLR   "Reale Dichte Liquid" 
#define MATNICK_RHOGR0  "Reale Dichte Gas (Ref.)"
#define MATNICK_MLG     "Spez. Param. Mischphase" 

#define MATNICK_CCAT0 	"CCAT0"
#define MATNICK_POSM0 	"POSM0"
#define MATNICK_NI0S 	"NI0S"
#define MATNICK_LAMI 	"LAMI"
#define MATNICK_MUI 	"MUI"
#define MATNICK_KSI	"intrinsische Permeabilitaet Zellen"

#define MATNICK_A0 	"A0"
#define MATNICK_B0 	"B0"
#define MATNICK_GAM_EXT     "GAM_EXT"
#define MATNICK_GAM_INT     "GAM_INT"
#define MATNICK_PHI_EXT     "PHI_EXT"
#define MATNICK_PHI_INT     "PHI_INT"

#define MATNICK_CCAT0 	"CCAT0"
#define MATNICK_POSM0 	"POSM0"

#define MATNICK_VOLFAC	"Faktor vor Volumenterm"
#define MATNICK_RHOGR0	"Reale Dichte Gas (Ref.)"
#define MATNICK_RHOFR0	"Reale Dichte Fluid (Ref.)"
#define MATNICK_KS0X	"intr Permeabilitaet X-Richtung"
#define MATNICK_KS0Y	"intr Permeabilitaet Y-Richtung"
#define MATNICK_KS0Z	"intr Permeabilitaet Z-Richtung"
#define MATNICK_RHOSR	"Reale Dichte Solid"
#define MATNICK_RHOSR0S	"Reale Dichte Solid (t=0)"
#define MATNICK_TS0     "Festkoerper-Anfangstemperatur"
#define MATNICK_kSW0X	"Festkoerper-Waermeleitfaehigkeit X-Richtung"
#define MATNICK_kSW0Y	"Festkoerper-Waermeleitfaehigkeit Y-Richtung"
#define MATNICK_kSW0Z	"Festkoerper-Waermeleitfaehigkeit Z-Richtung"
#define MATNICK_KS0S	"intrinsic permeability"
#define MATNICK_CSV0    "spez. Festkoerper-Waermekapazitaet"
#define MATNICK_CVS     "spez. Festkoerper-Waermekapazitaet"
#define MATNICK_KSTS    "Waermeleitkoeffizient Solid"

#define MATNICK_KF	"Darcy-Permeabilitaet "
#define MATNICK_MUFR0	"Fluidviskositaet"
#define MATNICK_GAMFR	"Reale Wichte Fluid"
#define MATNICK_RHOFR	"Reale Dichte Fluid"
#define MATNICK_MUFR	"Reale Viskositaet Fluid"
#define MATNICK_RHO	"Dichte"

#define MATNICK_TF0     "Fluid-Anfangstemperatur"
#define MATNICK_kFW0X	"Fluid-Waermeleitfaehigkeit X-Richtung"
#define MATNICK_kFW0Y	"Fluid-Waermeleitfaehigkeit Y-Richtung"
#define MATNICK_kFW0Z	"Fluid-Waermeleitfaehigkeit Z-Richtung"
#define MATNICK_CFV0     "spez. Fluid-Waermekapazitaet"

#define MATNICK_MUL	""
#define MATNICK_NL0S    "Volumenanteil Liquid (Ref.)"
#define MATNICK_RHOLR0   "Reale Dichte Liquid" 
#define MATNICK_CVL     "spez. Liquid-Waermekapazitaet"
#define MATNICK_KLTL    "Waermeleitkoeffizient Liquid"
#define MATNICK_KEPSL   "Waermeaustauchkoeffizient (SL)"
#define MATNICK_GAMMAL	"Waermeaustauskoeffizient Liquid"

#define MATNICK_MUG	""
#define MATNICK_NG0S    "Volumenanteil Gas (Ref.)"
#define MATNICK_RHOGR0  "Reale Dichte Gas (Ref.)"
#define MATNICK_P0      "Inital pressure"
#define MATNICK_SGK	"spez. Gaskonstante"			
#define MATNICK_CVA     "spez. Waermekapazitaet Luft"

#define MATNICK_CVG     "spez. Waermekapazitaet Gas"

#define MATNICK_CVW     "spez. Waermekapazitaet Vapour"
#define MATNICK_KGTG    "Waermeleitkoeffizient Gas"
#define MATNICK_KEPSG   "Waermeaustauchkoeffizient (SG)"

#define MATNICK_trans	"Abfrage fuer transient"			

#define MATNICK_kUE     "Waermeuebergangskoeffizient"
#define MATNICK_alphav  "Waerme-Austauschflaeche"
#define MATNICK_alphas  "Waerme-Ausdehnungskoeffizient"

#define MATNICK_CFC0S   "Anfangskonzentration geb. Lad."
#define MATNICK_CFCNP   "Anfangskonz. cfc im NP"
#define MATNICK_CFCAF   "Anfangskonz. cfc im AF"
#define MATNICK_C0BC    "Anfangskonzentration Loesung"
#define MATNICK_CEBC    "Endkonzentration Loesung"

#define MATNICK_P0      "Ruhedruck"
#define MATNICK_GRAVITY "Betrag Erdbeschleunigung"
#define MATNICK_B1	"Volumenkraft 1-Richtung"
#define MATNICK_B2	"Volumenkraft 2-Richtung"
#define MATNICK_B3	"Volumenkraft 3-Richtung"
#define MATNICK_RHEAT	"Waermequelle"

#define MATNICK_ALPHA	"Fliessbedingung: alpha"
#define MATNICK_BETA	"Fliessbedingung: beta"
#define MATNICK_GAMMA	"Fliessbedingung: gamma"
#define MATNICK_DELTA	"Fliessbedingung: delta"
#define MATNICK_EPS	"Fliessbedingung: epsilon"
#define MATNICK_KAPPA	"Fliessbedingung: kappa"
#define MATNICK_M	"Fliessbedingung: m"

#define MATNICK_KPAR	"k_par"
#define MATNICK_KSENK	"k_senk"
#define MATNICK_THETAK	"theta_k"

#define MATNICK_SM	"Fliessregel (bubble): s_m"
#define MATNICK_GM	"Fliessregel (bubble): g_m"
#define MATNICK_S01	"Fliessregel (bubble): s_01"
#define MATNICK_G01	"Fliessregel (bubble): g_01"
#define MATNICK_I02	"Fliessregel (bubble): I_02"
#define MATNICK_IM	"Fliessregel (bubble): I_m"
#define MATNICK_I01	"Fliessregel (bubble): I_01"

#define MATNICK_GAMO0	"Ogden GAMMAO0"
#define MATNICK_MU1O0	"Ogden MU1O0"
#define MATNICK_MU2O0	"Ogden MU2O0"
#define MATNICK_MU3O0	"Ogden MU3O0"
#define MATNICK_AL1O0	"Ogden ALPHA1O0"
#define MATNICK_AL2O0	"Ogden ALPHA2O0"
#define MATNICK_AL3O0	"Ogden ALPHA3O0"

		/* Dichte Festkörper einphasig bereits def, vgl. Dichte*/
#define MATNICK_CV	"Spezifische Temperatur"
#define MATNICK_k0	"Warmeleitfahigkeit"
#define MATNICK_RA	"Radiation"
#define MATNICK_ALP	"Warmeausdehnungskoeffzient"
#define MATNICK_THETA0	"Anfangstemperatur"
		/* Lame- Konstanten schon def,vgl MU, LAMBDA */	

#define MATNICK_GAMO	"Ogden (NEQ) GAMMAO"
#define MATNICK_MU1O	"Ogden (NEQ) MU1O"
#define MATNICK_MU2O	"Ogden (NEQ) MU2O"
#define MATNICK_MU3O	"Ogden (NEQ) MU3O"
#define MATNICK_AL1O	"Ogden (NEQ) ALPHA1O"
#define MATNICK_AL2O	"Ogden (NEQ) ALPHA2O"
#define MATNICK_AL3O	"Ogden (NEQ) ALPHA3O"

#define MATNICK_ETA	"Viskoplaszizitaet/Viskoelastizitaet: eta"
#define MATNICK_SIG0	"Viskoplaszizitaet: sigma_0"
#define MATNICK_R	"Viskoplaszizitaet: r"

#define MATNICK_PSI1	"Fliessregel Mahnkopf: psi_1"
#define MATNICK_PSI2	"Fliessregel Mahnkopf: psi_2"

#define MATNICK_B	"Def.abh. Darcy (MatLinpl)"

#define MATNICK_RTHETA	"Hybrides Modell: R.Theta"
#define MATNICK_RTHETAO	"R.Theta (osm. Druck Nils)"
#define MATNICK_a	"van Genuchten: alpha"
#define MATNICK_j	"van Genuchten: j"
#define MATNICK_h	"van Genuchten: h"
#define MATNICK_g	"van Genuchten: g"
#define MATNICK_e	"van Genuchten: e"

#define MATNICK_pi	"Eipper: pi"

#define MATNICK_sLres	"Eipper: sLres"
#define MATNICK_sGres	"Eipper: sGres"

#define MATNICK_RTHETA	"R.Theta"
#define MATNICK_RGAS	"RGAS"
#define MATNICK_RGAM	"AM"
#define MATNICK_RGWM	"WM"
#define MATNICK_EPSWG0	"EPSWG0"
#define MATNICK_EPSAG0	"EPSAG0"

#define MATNICK_EPSG0	"EPSG0"

#define MATNICK_DIFAW0	"DIFAW0"
#define MATNICK_PGREF	"PGREF"
#define MATNICK_TGREF	"TGREF"
#define MATNICK_TGTHETA	"TGTHETA"
#define MATNICK_TG0	"TG0"
#define MATNICK_TL0	"TL0"
#define MATNICK_FARADAY "Faraday-Konstante"	
#define MATNICK_PERMITY "Elektrische Permittivitaet"	

#define MATNICK_CBAR0 	"Ext. Anfangskonz. Kationen"	
#define MATNICK_DCBAR 	"Aenderung Ext. Konz. Kationen"	
#define MATNICK_TCBAR 	"Zeit zur Aenderung der ext. Konzentration"	
#define MATNICK_CFC0S	"Anfangskonz. geb. Ladungen"
#define MATNICK_CLIQ	"Konzentration des Liquids"
#define MATNICK_DAN 	"Diffusionskoef. Anionen"
#define MATNICK_DCAT 	"Diffusionskoef. Kationen"
#define MATNICK_MUA0	"Standardpotential Anionen"	
#define MATNICK_MUC0	"Standardpotential Kationen"
#define MATNICK_MANM	"Molare Masse Anionen"
#define MATNICK_MCATM	"Molare Masse Kationen"
#define MATNICK_ZAN 	"Velenz der Anionen"	  
#define MATNICK_ZCAT 	"Velenz der Kationen"	  
#define MATNICK_ZFC 	"Velenz der gebundenen Ladungen"

#define MATNICK_T1	"T1 Endpunkt steigerung anulus  "
#define MATNICK_T2	"T2 Endpunkt steigerung nucleus "
#define MATNICK_T3	"T3 Startpunkt absenkung am Rand"
#define MATNICK_T4	"T4 Dauer der absenkung am Rand "

#define MATNICK_MUC	"Cosserat: Lame-Konstante mu_c"
#define MATNICK_LC	"Cosserat: interne Laenge"
#define MATNICK_K1	"Cosserat: Fliessbedingung"
#define MATNICK_K2	"Cosserat: Fliessbedingung"

#define MATNICK_K0	"Anfangs-Fliessgrenze"
#define MATNICK_KINF	"Isotrope Verfestigung: Saettigung"
#define MATNICK_A	"Isotrope Verfestigung: exponentiell"
#define MATNICK_H	"Isotrope Verfestigung: linear"

#define MATNICK_K_1	"Elast.-Konstante"
#define MATNICK_K_2	"Elast.-Konstante"

#define MATNICK_nS_0S "nS_0S"  /*initial porosity*/
#define MATNICK_k_F "k_F"  /*dynamic viscosity*/
#define MATNICK_Grav "Grav"  /*gravity*/
#define MATNICK_Phase_G "Phase_G"  /*Phase field Mueller Kuhn  Reißfestigkeit*/
#define MATNICK_Phase_M "Phase_M"  /* Beweglichkeit Parameter*/
#define MATNICK_Phase_eps "Phase_eps" /* restlich Festigkeit*/
#define MATNICK_Phase_eta "Phase_eta" /* verschmierte Zwischenstück Dicke */
#define MATNICK_Phase_Ener "Phase_Ener"
#define MATNICK_Op_0 "initial order parameter"
#define MATNICK_MAX_0 "initial pseudo elastic potential"
#define MATNICK_g1 "body force in the e_1 direction"
#define MATNICK_g2 "body force in the e_2 direction"
#define MATNICK_g3 "body force in the e_3 direction"
//#define MATNICK_kappa "kappa" /*bulk modulus*/
#define MATNICK_rho_FR "rho_FR" /*real density of fluid*/
#define MATNICK_rho_SR "rho_SR" /*real density of solid*/
#define MATNICK_MU_F "mu_f" /*dynamic viscosity*/

#define MATNICK_AG	"Verfestigung-VAR_gamma_st"          /* plasti hardening Okan */
#define MATNICK_BG	"Verfestigung-VAR_gamma_st"
#define MATNICK_CG	"Verfestigung-VAR_gamma_st"

#define MATNICK_CBETSTAR	"Konstante fuer Endfliessfaeche"
#define MATNICK_CEPSSTAR	"Konstante fuer Endfliessfaeche"

#define MATNICK_GAMMA0	"Verfestigung"
#define MATNICK_BETA0	"Verfestigung"
#define MATNICK_DELTA0	"Verfestigung"
#define MATNICK_EPS0	"Verfestigung"
#define MATNICK_CGAMMV  "Verfestigung"
#define MATNICK_CBETAV  "Verfestigung"
#define MATNICK_CDELTV  "Verfestigung"
#define MATNICK_CEPSV   "Verfestigung"
#define MATNICK_CGAMMD  "Verfestigung"
#define MATNICK_CBETAD  "Verfestigung"
#define MATNICK_CDELTD  "Verfestigung"
#define MATNICK_CEPSD   "Verfestigung"
#define MATNICK_GAMMAST "Verfestigung"
#define MATNICK_BETAST	"Verfestigung"
#define MATNICK_DELTAST	"Verfestigung"
#define MATNICK_EPSST	"Verfestigung"

#define MATNICK_PHI_0    "Halber Faserwinkel zwischen den Faser Familien: phi_0"
#define MATNICK_ALPHA0  "Anisotropie Parameter: ALPHA0" 
#define MATNICK_ALPHA1  "Anisotropie Parameter: ALPHA1" 
#define MATNICK_ALPHA2  "Anisotropie Parameter: ALPHA2" 
#define MATNICK_ALPHA3  "Anisotropie Parameter: ALPHA3" 
#define MATNICK_ALPHA4  "Anisotropie Parameter: ALPHA4" 
#define MATNICK_ALPHA5  "Anisotropie Parameter: ALPHA5" 
#define MATNICK_ALPHA6  "Anisotropie Parameter: ALPHA6" 
#define MATNICK_ALPHA7  "Anisotropie Parameter: ALPHA7" 
#define MATNICK_ALPHA8  "Anisotropie Parameter: ALPHA8" 
#define MATNICK_ALPHA9  "Anisotropie Parameter: ALPHA9" 
#define MATNICK_ALPHA10 "Anisotropie Parameter: ALPHA10" 

#define MATNICK_BETA1_VI  "Anisotropie Parameter: BETA1_VI"
#define MATNICK_BETA1_VO  "Anisotropie Parameter: BETA1_VO"
#define MATNICK_BETA1_DI  "Anisotropie Parameter: BETA1_DI"
#define MATNICK_BETA1_DO  "Anisotropie Parameter: BETA1_DO"

#define MATNICK_BETA2_VI  "Anisotropie Parameter: BETA2_VI"
#define MATNICK_BETA2_VO  "Anisotropie Parameter: BETA2_VO"
#define MATNICK_BETA2_DI  "Anisotropie Parameter: BETA2_DI"
#define MATNICK_BETA2_DO  "Anisotropie Parameter: BETA2_DO"

#define MATNICK_BETA1O1   "Anisotropie Parameter: BETA1O1"	       
#define MATNICK_BETA1O2   "Anisotropie Parameter: BETA1O2"
#define MATNICK_BETA1O3   "Anisotropie Parameter: BETA1O3"

#define MATNICK_BETA2O1   "Anisotropie Parameter: BETA2O1"	       
#define MATNICK_BETA2O2   "Anisotropie Parameter: BETA2O2"
#define MATNICK_BETA2O3   "Anisotropie Parameter: BETA2O3"

#define MATNICK_FIBRE1_1  "Anisotropie FIBRErichtung: FIBRE1_1" 	    
#define MATNICK_FIBRE1_2  "Anisotropie FIBRErichtung: FIBRE1_2"
#define MATNICK_FIBRE1_3  "Anisotropie FIBRErichtung: FIBRE1_3"

#define MATNICK_FIBRE2_1  "Anisotropie FIBRErichtung: FIBRE2_1" 	    
#define MATNICK_FIBRE2_2  "Anisotropie FIBRErichtung: FIBRE2_2"
#define MATNICK_FIBRE2_3  "Anisotropie FIBRErichtung: FIBRE2_3"

#define MATNICK_MUTILD0    "Anisotropie Parameter: MUTILD"                 
#define MATNICK_GAMB0      "Anisotropie Parameter: GAMB"

#define MATNICK_MUTILD01    "Anisotropie Parameter: MUTILD"                 
#define MATNICK_GAMB01      "Anisotropie Parameter: GAMB"
#define MATNICK_MUTILD02    "Anisotropie Parameter: MUTILD"                 
#define MATNICK_GAMB02      "Anisotropie Parameter: GAMB"
#define MATNICK_MUTILD03    "Anisotropie Parameter: MUTILD"                 
#define MATNICK_GAMB03      "Anisotropie Parameter: GAMB"

#define MATNICK_ALPHAINT  "Anisotropie Parameter: ALPHAINT"
#define MATNICK_MUINT     "Anisotropie Parameter: MUINT"
/*_ Erklaerungen von Materialparametern, deutsch A.W. dreiphasen ___________*/

#define MATNICK_FRACREL	"Volumenanteil-Beziehung"
#define MATNICK_ANISODI	"Anisotrope Diffusion"
#define MATNICK_ANISOVS	"Anisotrope Blutperfusion"

#define MATNICK_NB0S 	"Volumenanteil Blut"
#define MATNICK_NI0S 	"Volumenanteil Inter.Fluid"
#define MATNICK_KB0S 	"Permeabilitaet Inter.Fluid"
#define MATNICK_KI0S 	"Permeabilitaet Inter.Fluid"
#define MATNICK_BS0	"BS0"

#define MATNICK_DD 	"isotrope Difussion Medikament in inter.Fluid"

#define MATNICK_KBbar 	"anisotroper Skalierungsparameter"
#define MATNICK_Kbar 	"anisotroper Skalierungsparameter"
#define MATNICK_Dbar 	"anisotroper Skalierungsparameter"

#define MATNICK_DD11 	"anisotrope Difussion Medikament in inter.Fluid"
#define MATNICK_DD22 	"anisotrope Difussion Medikament in inter.Fluid"
#define MATNICK_DD33 	"anisotrope Difussion Medikament in inter.Fluid"

#define MATNICK_DD12 	"anisotrope Difussion Medikament in inter.Fluid"
#define MATNICK_DD13 	"anisotrope Difussion Medikament in inter.Fluid"
#define MATNICK_DD23 	"anisotrope Difussion Medikament in inter.Fluid"

#define MATNICK_MUBR	"MUBR"			
#define MATNICK_MUIR	"MUIR"			

#define MATNICK_RHOBR	"Reale Dichte Blut"	
#define MATNICK_RHOIR	"Reale Dichte Interstitielle Fluessigkeit"	 

#define MATNICK_DPMAX	"maximale Druckdifferenz"			
#define MATNICK_SBMAX	"maximale Saettigung Blut"			
#define MATNICK_SBMIN	"minimale Saettigung Blut"

#define MATNICK_MUA		"MU_A"			/* Lame-Konstanten aniso     */
#define MATNICK_LAMA	"LAMBDA_A"		/* Lame-Konstanten aniso     */
#define MATNICK_LAMAA	"LAMBDA_AA"		/* Lame-Konstanten aniso     */


/*___ Erklaerungen von Materialparametern, deutsch A.S. drei Phasen ___________*/

#define MATNICK_mu_l  "Dynamische Viskositaet Fluessigkeit"
#define MATNICK_mu_LR  "Dynamische Viskositaet Fluessigkeit"
#define MATNICK_mu_g  "Dynamische Viskositaet Gas"
#define MATNICK_mu_GR  "Dynamische Viskositaet Gas"
#define MATNICK_rho_LR  "Effektive Dichte Fluessigkeit"
#define MATNICK_p_atm  "Atmosphaerendruck"
#define MATNICK_rho_GR_atm  "Dichte Gas (Atmosphaere)"
#define MATNICK_R_G  "Spezifische Gaskonstante"
#define MATNICK_theta  "Temperatur"
#define MATNICK_sres_l  "Rest-Saettigung Fluessigkeit"
#define MATNICK_sL_res  "Rest-Saettigung Fluessigkeit"
#define MATNICK_sres_g  "Rest-Saettigung Gas"
#define MATNICK_sG_res  "Rest-Saettigung Gas"
#define MATNICK_p_d  "Entry pressure"
#define MATNICK_pd  "Entry pressure"
#define MATNICK_lambda_dist  "Pore size distribution factor"
#define MATNICK_ld  "Pore size distribution factor"
#define MATNICK_pcsl_a  "Konstante a"
#define MATNICK_pcsl_b  "Konstante b"
#define MATNICK_pcsl_c  "Konstante c"
#define MATNICK_pcsl_d  "Konstante d"
#define MATNICK_KAP_lim  "Uebergang BC zu vG"
#define MATNICK_KS_0S  "Intrinsischer Permeabilitaetsfaktor"

#endif	/* GERMAN */

#ifdef	ENGLISH

#define	MATNICK_AXIAL	"Axial Symmetry?"
#define	MATNICK_ANISO	"Anisotropy?"
#define	MATNICK_INHOMO	"Inhomogeneous?"
#define	MATNICK_FIBCOMP	"Fibres with comp. Stress?"
#define	MATNICK_VARSTIFF "Fibres with variable Stiffness?"
#define	MATNICK_VARCFC  "Variable cfc distribution?"
#define	MATNICK_ANISOPERM "Anisotropic permeability?"
#define	MATNICK_VARPOR "Matrix with variable porosity?"
#define	MATNICK_VARPERM "Matrix with variable permeability?"
#define	MATNICK_VARCFIX "Matrix with variable concentration of fixed charges?"
#define	MATNICK_VARLAME "Matrix with variable Lame constants?"
#define	MATNICK_INTRAFIBR "Intrafibrillar fluid?"

#define MATNICK_DONNAN	"include Donnan?"
#define MATNICK_C4_OSM	"Tangente aus C4_OSM?"
#define MATNICK_CHEMEXP	"include chemical expansion?"

#define MATNICK_INCLUSION	"include inclusion?"

#define MATNICK_CFCANISO "include Cfcaniso?"

#define	MATNICK_SURFCART1 "Cartilage surface1 no"
#define	MATNICK_SURFCART2 "Cartilage surface2 no"
#define	MATNICK_SURFCART3 "Cartilage surface3 no"

#define	MATNICK_INTERACT "Fibres-Fibres interaction?"

#define MATNICK_MIXTURE "Fluid mixture/id. gas law?"
#define MATNICK_POREL	"Elasticity law for porous media?"
#define MATNICK_OPTIM	"paramter optimization"
#define MATNICK_VISCO	"Viscoplasticity?"
#define MATNICK_VISCO_FIB	"Viscoplasticity of fibres?"

#define	MATNICK_VISEL	"Viscoelasticity?"
#define	MATNICK_PSIFL	"Flow rule Mahnkopf?"
#define	MATNICK_COMPACT	"el./viscoel. point of compaction"
#define	MATNICK_IEVOL	"Evoleq. act./ref.konf.?"
#define	MATNICK_OGDEQ	"Elast. Ogden/Neo-Hooke?"
#define	MATNICK_OGDNEQ	"Visel. Ogden/Neo-Hooke?"
#define	MATNICK_FLUID	"incomp./comp. pore fluid"
#define	MATNICK_VOLTERM	"vol. extension Eipper/Markert"
//#define	MATNICK_COMPACT	"vol. extension Eipper/Markert"
#define	MATNICK_MAXWELL	"Number of Maxwell elements"

#define MATNICK_NOISE	"Noise factor"
#define MATNICK_PENALTY	"Penalty factor"

#define MATNICK_MUS	"Lame constant mus"
#define MATNICK_MU	"Lame constant mu"
#define MATNICK_LAMBDA	"Lame constant lambda"
#define MATNICK_ALPHAS	"thermal expansion coefficient solid"
#define MATNICK_MS	""
#define	MATNICK_MU0	"Lame constant mu0 (visco)"
#define	MATNICK_LAM0	"Lame constant lam0 (visco)"


#define	MATNICK_MUTILD	"Lame constant mutild (visco)"
#define	MATNICK_GAMB	"Lame constant gamb (visco)"

#define	MATNICK_LAM 	"Lame constant lambda (visco)"
#define	MATNICK_ZETA	"Viscosity zeta"

#define	MATNICK_XIM	"Viscosity fibres xi_m"


#define MATNICK_MUTILD1O	" (NEQ) MUTILD1O"
#define MATNICK_MUTILD2O	" (NEQ) MUTILD2O"
#define MATNICK_MUTILD3O	" (NEQ) MUTILD3O"

#define MATNICK_GAMB1O	" (NEQ) GAMB1O"
#define MATNICK_GAMB2O	" (NEQ) GAMB2O"
#define MATNICK_GAMB3O	" (NEQ) GAMB3O"


#define MATNICK_M0	"intrinsic permeability"

#define MATNICK_NSMAX	"max Volume fraction solid (ref.)"
#define MATNICK_NF0S	"Volume fraction fluid (ref.)"
#define MATNICK_NS0S	"Volume fraction solid (ref.)"
#define MATNICK_KF	"Darcy permeability"
#define MATNICK_KS	"intrinsic permeability"
#define MATNICK_KF0	"Darcy permeability"
#define MATNICK_KS0	"intrinsic permeability"
#define MATNICK_BS0	"Forchheimer constant"
#define MATNICK_BS0G	"Forchheimer constant"
#define MATNICK_GAMFR	"Real weight fluid"
#define MATNICK_GAMFR0	"Real weight fluid (ref.)"

#define MATNICK_NL0S    "Volume fraction liquid (ref.)"
#define MATNICK_NG0S    "Volume fraction gas (ref.)"
#define MATNICK_RHOLR   "Real density liquid"
#define MATNICK_RHOGR0  "Real density gas (ref.)"

#define MATNICK_KS0S	"intrinsic permeability"
#define MATNICK_KS0X	"intr Permeabilitaet X-Direction"
#define MATNICK_KS0Y	"intr Permeabilitaet Y-Direction"
#define MATNICK_KS0Z	"intr Permeabilitaet Z-Direction"
#define MATNICK_MLG     "spec. param. mixture phase"

#define MATNICK_CCAT0 	"CCAT0"
#define MATNICK_POSM0 	"POSM0"
#define MATNICK_LAMI 	"LAMI"
#define MATNICK_MUI 	"MUI"
#define MATNICK_KSI	"intrinsic permeability cells"

#define MATNICK_A0 	"A0"
#define MATNICK_B0 	"B0"
#define MATNICK_GAM_EXT 	"GAM_EXT"
#define MATNICK_GAM_INT 	"GAM_INT"
#define MATNICK_PHI_EXT 	"PHI_EXT"
#define MATNICK_PHI_INT 	"PHI_INT"

#define MATNICK_VOLFAC	"Factor of volumetric term"
#define MATNICK_RHOGR0	"Real density gas (ref.)"
#define MATNICK_RHOFR0	"Real density fluid (ref.)"
#define MATNICK_RHOSR	"Real density solid"
#define MATNICK_RHOSR0S	"Real density solid (t0)"
#define MATNICK_TS0     "Festkoerper-Anfangstemperatur"
#define MATNICK_kSW0X	"Festkoerper-Waermeleitfaehigkeit X-Richtung"
#define MATNICK_kSW0Y	"Festkoerper-Waermeleitfaehigkeit Y-Richtung"
#define MATNICK_kSW0Z	"Festkoerper-Waermeleitfaehigkeit Z-Richtung"
#define MATNICK_CSV0    "spez. Festkoerper-Waermekapazitaet"
#define MATNICK_CVS     "spez. Festkoerper-Waermekapazitaet"
#define MATNICK_KSTS    "Waermeleitkoeffizient Solid"

//#define MATNICK_KF	"Darcy permeability X-Direction"
#define MATNICK_MUFR0	"Fluidviscosity"
#define MATNICK_GAMFR	"Real weight fluid"
#define MATNICK_RHOFR	"Real density fluid"
#define MATNICK_MUFR	"Real viscosity fluid"
#define MATNICK_RHO	"Density"

#define MATNICK_TF0     "Fluid-Anfangstemperatur"
#define MATNICK_kFW0X	"Fluid-Heat-Conductivity X-Direction"
#define MATNICK_kFW0Y	"Fluid-Waermeleitfaehigkeit Y-Richtung"
#define MATNICK_kFW0Z	"Fluid-Waermeleitfaehigkeit Z-Richtung"
#define MATNICK_CFV0     "spez. Fluid-Waermekapazitaet"

#define MATNICK_MUL	""
#define MATNICK_NL0S    "Volume fraction liquid (ref.)"
#define MATNICK_RHOLR0   "Real density liquid"
#define MATNICK_CVL     "spez. Liquid-Waermekapazitaet"
#define MATNICK_KLTL    "Waermeleitkoeffizient Liquid"
#define MATNICK_KEPSL   "Waermeaustauchkoeffizient (SL)"
#define MATNICK_GAMMAL	"thermal expansion coefficient liquid"

#define MATNICK_MUG	""
#define MATNICK_NG0S    "Volume fraction gas (ref.)"
#define MATNICK_RHOGR0  "Real density gas (ref.)"
#define MATNICK_CFC0S   "Initial concentration fixed charges"
#define MATNICK_CFCNP   "Initial conc. cfc in NP"
#define MATNICK_CFCAF   "Initial conc. cfc in AF"
#define MATNICK_C0BC    "Initial concentration external solution"
#define MATNICK_CEBC    "Final concentration external solution"

#define MATNICK_P0      "Inital pressure"
#define MATNICK_CVA     "spec. heat capacity Air"

#define MATNICK_CVG     "spec. heat capacity Gas"

#define MATNICK_CVW     "spec. heat capacity Vapour"
#define MATNICK_KGTG    "Waermeleitkoeffizient Gas"
#define MATNICK_KEPSG   "Waermeaustauchkoeffizient (SG)"

#define MATNICK_SGK	"spez. Gaskonstante"			
#define MATNICK_trans	"Abfrage fuer transient"			

#define MATNICK_kUE     "Waermeuebergangskoeffizient"
#define MATNICK_alphav  "Waerme-Austauschflaeche"
#define MATNICK_alphas  "Waerme-Ausdehnungskoeffizient"

#define MATNICK_GRAVITY "Abs. gravity"
#define MATNICK_B1	"Volume force 1-direction"
#define MATNICK_B2	"Volume force 2-direction"
#define MATNICK_B3	"Volume force 3-direction"
#define MATNICK_RHEAT	"Waermequelle"

#define MATNICK_ALPHA	"Yield criterion: alpha"
#define MATNICK_BETA	"Yield criterion: beta"
#define MATNICK_GAMMA	"Yield criterion: gamma"
#define MATNICK_DELTA	"Yield criterion: delta"
#define MATNICK_EPS	"Yield criterion: epsilon"
#define MATNICK_KAPPA	"Yield criterion: kappa"
#define MATNICK_M	"Yield criterion: m"

#define MATNICK_KPAR	"k_par"
#define MATNICK_KSENK	"k_senk"
#define MATNICK_THETAK	"theta_k"

#define MATNICK_SM	"Flow rule (bubble): s_m"
#define MATNICK_GM	"Flow rule (bubble): g_m"
#define MATNICK_S01	"Flow rule (bubble): s_01"
#define MATNICK_G01	"Flow rule (bubble): g_01"
#define MATNICK_I02	"Flow rule (bubble): I_02"
#define MATNICK_IM	"Flow rule (bubble): I_m"
#define MATNICK_I01	"Flow rule (bubble): I_01"

#define MATNICK_GAMO0	"Ogden GAMMAO0"
#define MATNICK_MU1O0	"Ogden MU1O0"
#define MATNICK_MU2O0	"Ogden MU2O0"
#define MATNICK_MU3O0	"Ogden MU3O0"
#define MATNICK_AL1O0	"Ogden ALPHA1O0"
#define MATNICK_AL2O0	"Ogden ALPHA2O0"
#define MATNICK_AL3O0	"Ogden ALPHA3O0"

		/* Dichte Festkörper einphasig bereits def, vgl. Dichte*/
#define MATNICK_CV	"Charakteristische Temperatur"
#define MATNICK_k0	"Warmeleitfahigkeit"
#define MATNICK_RA	"Radiation"
#define MATNICK_ALP	"Warmeausdehnungskoeffzient"
#define MATNICK_THETA0	"Anfangstemperatur"
		/* Lame- Konstanten schon def,vgl MU, LAMBDA */	

#define MATNICK_GAMO	"Ogden (NEQ) GAMMAO"
#define MATNICK_MU1O	"Ogden (NEQ) MU1O"
#define MATNICK_MU2O	"Ogden (NEQ) MU2O"
#define MATNICK_MU3O	"Ogden (NEQ) MU3O"
#define MATNICK_AL1O	"Ogden (NEQ) ALPHA1O"
#define MATNICK_AL2O	"Ogden (NEQ) ALPHA2O"
#define MATNICK_AL3O	"Ogden (NEQ) ALPHA3O"

#define MATNICK_MUTILD1O	" (NEQ) MUTILD1O"
#define MATNICK_MUTILD2O	" (NEQ) MUTILD2O"
#define MATNICK_MUTILD3O	" (NEQ) MUTILD3O"

#define MATNICK_GAMB1O	" (NEQ) GAMB1O"
#define MATNICK_GAMB2O	" (NEQ) GAMB2O"
#define MATNICK_GAMB3O	" (NEQ) GAMB3O"


#define MATNICK_ETA	"Viscoplasticity/viscoelasticity: eta"
#define MATNICK_SIG0	"Viscoplasticity: sigma_0"
#define MATNICK_R	"Viscoplasticity: r"

#define MATNICK_PSI1	"Fliessregel Mahnkopf: psi_1"
#define MATNICK_PSI2	"Fliessregel Mahnkopf: psi_2"

#define MATNICK_B	"Darcy def.dep. (MatLinpl)"

#define MATNICK_RTHETA	"Hybrid model: R.Theta"
#define MATNICK_a	"van Genuchten: alpha"
#define MATNICK_j	"van Genuchten: j"
#define MATNICK_h	"van Genuchten: h"
#define MATNICK_g	"van Genuchten: g"
#define MATNICK_e	"van Genuchten: e"

#define MATNICK_pi	"Eipper: pi"

#define MATNICK_sLres	"Eipper: sLres"
#define MATNICK_sGres	"Eipper: sGres"

//#define MATNICK_RTHETA	"R.Theta"
#define MATNICK_RGAS	"RGAS"
#define MATNICK_AM	"AM"
#define MATNICK_WM	"WM"
#define MATNICK_EPSWG0	"EPSWG0"
#define MATNICK_EPSAG0	"EPSAG0"

#define MATNICK_EPSG0	"EPSG0"

#define MATNICK_DIFAW0	"DIFAW0"
#define MATNICK_PGREF	"PGREF"
#define MATNICK_TGREF	"TGREF"
#define MATNICK_TGTHETA	"TGTHETA"
#define MATNICK_TG0	"TG0"
#define MATNICK_TL0	"TL0"
#define MATNICK_RTHETAO	"R.Theta (osm. press Nils)"
#define MATNICK_FARADAY "Faraday constant"	
#define MATNICK_PERMITY "Electric permitivity"	

#define MATNICK_CBAR0 	"Ext. initial concentration cations"	
#define MATNICK_DCBAR 	"Ext. concentration change cations"	
#define MATNICK_TCBAR 	"Time for changing the external concentration"	
#define MATNICK_CFC0S	"Initial concentration fixed charges"
#define MATNICK_CLIQ	"Concentration of the liquid"
#define MATNICK_DAN 	"Diffusion coef. anions"
#define MATNICK_DCAT 	"Diffusion coef. cations"
#define MATNICK_MUA0	"Standard potential anions"	
#define MATNICK_MUC0	"Standard potential cations"
#define MATNICK_MANM	"Molar mass anions" 
#define MATNICK_MCATM	"Molar mass kations"
#define MATNICK_ZAN 	"Velence of the anions"	  
#define MATNICK_ZCAT 	"Velence of the cations"	  
#define MATNICK_ZFC 	"Velence of the fixed charges"

#define MATNICK_T1	"T1 Endpunkt steigerung anulus  "
#define MATNICK_T2	"T2 Endpunkt steigerung nucleus "
#define MATNICK_T3	"T3 Startpunkt absenkung am Rand"
#define MATNICK_T4	"T4 Dauer der absenkung am Rand "

#define MATNICK_MUC	"Cosserat: Lame constant mu_c"
#define MATNICK_LC	"Cosserat: internal length"
#define MATNICK_K1	"Cosserat: yield criterion"
#define MATNICK_K2	"Cosserat: yield criterion"

#define MATNICK_K0	"Initial yielding"
#define MATNICK_KINF	"Isotropic hardening saturation"
#define MATNICK_A	"Isotropic hardening (exponent)"
#define MATNICK_H	"Isotropic hardening (linear)"
#define MATNICK_K_1	"Elast.-Konstante"                  /* plasti hardening Okan */
#define MATNICK_K_2	"Elast.-Konstante"

#define MATNICK_AG	"Verfestigung-VAR_gamma_st"
#define MATNICK_BG	"Verfestigung-VAR_gamma_st"
#define MATNICK_CG	"Verfestigung-VAR_gamma_st"

#define MATNICK_CBETSTAR	"Konstante fuer Endfliessfaeche"
#define MATNICK_CEPSSTAR	"Konstante fuer Endfliessfaeche"

#define MATNICK_GAMMA0	"Verfestigung"
#define MATNICK_BETA0	"Verfestigung"
#define MATNICK_DELTA0	"Verfestigung"
#define MATNICK_EPS0	"Verfestigung"
#define MATNICK_CGAMMV  "Verfestigung"
#define MATNICK_CBETAV  "Verfestigung"
#define MATNICK_CDELTV  "Verfestigung"
#define MATNICK_CEPSV   "Verfestigung"
#define MATNICK_CGAMMD  "Verfestigung"
#define MATNICK_CBETAD  "Verfestigung"
#define MATNICK_CDELTD  "Verfestigung"
#define MATNICK_CEPSD   "Verfestigung"
#define MATNICK_GAMMAST "Verfestigung"
#define MATNICK_BETAST	"Verfestigung"
#define MATNICK_DELTAST	"Verfestigung"
#define MATNICK_EPSST	"Verfestigung"

#define MATNICK_nS_0S "nS_0S"  /*initial porosity*/
#define MATNICK_k_F "k_F"  /*dynamic viscosity*/
#define MATNICK_Grav "Grav"  /*gravity*/
#define MATNICK_Phase_G "Phase_G"  /*Phase field Mueller Kuhn  crack Resistance */
#define MATNICK_Phase_M "Phase_M"  /* mobility parameter*/
#define MATNICK_Phase_eps "Phase_eps" /* residual stiffness*/
#define MATNICK_Phase_eta "Phase_eta" /* smeared interface thickness */
#define MATNICK_Phase_Ener "Phase_Ener"
#define MATNICK_Op_0 "initial order parameter"
#define MATNICK_MAX_0 "initial pseudo elastic potential"
#define MATNICK_rho_FR "rho_FR"  /*real density of fluid*/
#define MATNICK_rho_SR "rho_SR"  /*real density of solid*/
#define MATNICK_MU_F "mu_f" /*dynamic viscosity*/
#define MATNICK_g1 "body force in the e_1 direction"
#define MATNICK_g2 "body force in the e_2 direction"
#define MATNICK_g3 "body force in the e_3 direction"

#define MATNICK_PHI_0    "Half angle between fiberfamilies: phi_0"
#define MATNICK_ALPHA0  "Anisotropic Parameter: ALPHA0" 
#define MATNICK_ALPHA1  "Anisotropic Parameter: ALPHA1" 
#define MATNICK_ALPHA2  "Anisotropic Parameter: ALPHA2" 
#define MATNICK_ALPHA3  "Anisotropic Parameter: ALPHA3" 
#define MATNICK_ALPHA4  "Anisotropic Parameter: ALPHA4" 
#define MATNICK_ALPHA5  "Anisotropic Parameter: ALPHA5" 
#define MATNICK_ALPHA6  "Anisotropic Parameter: ALPHA6" 
#define MATNICK_ALPHA7  "Anisotropic Parameter: ALPHA7" 
#define MATNICK_ALPHA8  "Anisotropic Parameter: ALPHA8" 
#define MATNICK_ALPHA9  "Anisotropic Parameter: ALPHA9" 
#define MATNICK_ALPHA10 "Anisotropic Parameter: ALPHA10" 

#define MATNICK_BETA1_VI  "Anisotropic Parameter: BETA1_VI"
#define MATNICK_BETA1_VO  "Anisotropic Parameter: BETA1_VO"
#define MATNICK_BETA1_DI  "Anisotropic Parameter: BETA1_DI"
#define MATNICK_BETA1_DO  "Anisotropic Parameter: BETA1_DO"

#define MATNICK_BETA2_VI  "Anisotropic Parameter: BETA2_VI"
#define MATNICK_BETA2_VO  "Anisotropic Parameter: BETA2_VO"
#define MATNICK_BETA2_DI  "Anisotropic Parameter: BETA2_DI"
#define MATNICK_BETA2_DO  "Anisotropic Parameter: BETA2_DO"

#define MATNICK_BETA1O1   "Anisotropic Parameter: BETA1O1"	       
#define MATNICK_BETA1O2   "Anisotropic Parameter: BETA1O2"
#define MATNICK_BETA1O3   "Anisotropic Parameter: BETA1O3"

#define MATNICK_BETA2O1   "Anisotropic Parameter: BETA2O1"	       
#define MATNICK_BETA2O2   "Anisotropic Parameter: BETA2O2"
#define MATNICK_BETA2O3   "Anisotropic Parameter: BETA2O3"

#define MATNICK_FIBRE1_1  "Anisotropic Fibrevector: FIBRE1_1"		    
#define MATNICK_FIBRE1_2  "Anisotropic Fibrevector: FIBRE1_2"
#define MATNICK_FIBRE1_3  "Anisotropic Fibrevector: FIBRE1_3"

#define MATNICK_FIBRE2_1  "Anisotropic Fibrevector: FIBRE2_1"		    
#define MATNICK_FIBRE2_2  "Anisotropic Fibrevector: FIBRE2_2"
#define MATNICK_FIBRE2_3  "Anisotropic Fibrevector: FIBRE2_3"

#define MATNICK_MUTILD0    "Anisotropic Parameter: MUTILD"                 
#define MATNICK_GAMB0      "Anisotropic Parameter: GAMB"

#define MATNICK_MUTILD01    "Anisotropic Parameter: MUTILD"                 
#define MATNICK_GAMB01      "Anisotropic Parameter: GAMB"
#define MATNICK_MUTILD02    "Anisotropic Parameter: MUTILD"                 
#define MATNICK_GAMB02      "Anisotropic Parameter: GAMB"
#define MATNICK_MUTILD03    "Anisotropic Parameter: MUTILD"                 
#define MATNICK_GAMB03      "Anisotropic Parameter: GAMB"
/*_ Erklaerungen von Materialparametern, englisch A.W. dreiphasen ___________*/

#define MATNICK_FRACREL	"fraction-relation"
#define MATNICK_ANISODI	"anisotropic diffusion"
#define MATNICK_ANISOVS	"anisotropic blood perfusion"
#define MATNICK_ALPHAINT  "Anisotropic Parameter: ALPHAINT"
#define MATNICK_MUINT     "Anisotropic Parameter: MUINT"

#define MATNICK_NB0S 	"volume fraction blood"
#define MATNICK_NI0S 	"volume fraction inter.Fluid"
#define MATNICK_KB0S 	"permeability blood"
#define MATNICK_KI0S 	"permeability inter.Fluid"

#define MATNICK_DD 	"isotropic diffusion drug in the inter.Fluid"

#define MATNICK_KBbar 	"anisotropic scale parameter blood"
#define MATNICK_Kbar 	"anisotropic scale parameter"
#define MATNICK_Dbar 	"anisotropic scale parameter"

#define MATNICK_DD11 	"anisotropic diffusion drug in the inter.Fluid"
#define MATNICK_DD22 	"anisotropic diffusion drug in the inter.Fluid"
#define MATNICK_DD33 	"anisotropic diffusion drug in the inter.Fluid"

#define MATNICK_DD12 	"anisotropic diffusion drug in the inter.Fluid"
#define MATNICK_DD13 	"anisotropic diffusion drug in the inter.Fluid"
#define MATNICK_DD23 	"anisotropic diffusion drug in the inter.Fluid"

#define MATNICK_MUBR	"MUBR"			
#define MATNICK_MUIR	"MUIR"	

#define MATNICK_RHOBR	"material density blood"	
#define MATNICK_RHOIR	"material density Interstitiell fluid"	 

#define MATNICK_DPMAX	"max. pressure difference"			
#define MATNICK_SBMAX	"max. saturation blood"			
#define MATNICK_SBMIN	"min. saturation blood"		

#define MATNICK_MUA		"MU_A"			/* Lame-Konstanten aniso     */
#define MATNICK_LAMA	"LAMBDA_A"		/* Lame-Konstanten aniso     */
#define MATNICK_LAMAA	"LAMBDA_AA"		/* Lame-Konstanten aniso     */

/*___ Erklaerungen von Materialparametern, englisch A.S. drei Phasen ___________*/

#define MATNICK_mu_l  "Dynamic viscosity liquid"
#define MATNICK_mu_LR  "Dynamic viscosity liquid"
#define MATNICK_mu_g  "Dynamic viscosity gas"
#define MATNICK_mu_GR  "Dynamic viscosity gas"
#define MATNICK_rho_LR  "Effective density liquid"
#define MATNICK_p_atm  "Atmospheric pressure"
#define MATNICK_rho_GR_atm  "Atmospheric density gas"
#define MATNICK_R_G  "Specific gas constant"
#define MATNICK_theta  "Temperature"
#define MATNICK_sres_l  "Residual saturation liquid"
#define MATNICK_sL_res  "Residual saturation liquid"
#define MATNICK_sres_g  "Residual saturation gas"
#define MATNICK_sG_res  "Residual saturation gas"
#define MATNICK_p_d  "Entry pressure"
#define MATNICK_pd  "Entry pressure"
#define MATNICK_lambda_dist  "Pore size distribution factor"
#define MATNICK_ld  "Pore size distribution factor"
#define MATNICK_pcsl_a  "Constant a"
#define MATNICK_pcsl_b  "Constant b"
#define MATNICK_pcsl_c  "Constant c"
#define MATNICK_pcsl_d  "Constant d"
#define MATNICK_KAP_lim  "limit BC to vG"
#define MATNICK_KS_0S  "Intrinsic Permeability Factor"

#endif	/* ENGLISH */

/*_____________ Namen von internen Variablen ________________________________*/
#define VARNAME_M01_1	"M01_1"		/* \                     	     */
#define VARNAME_M01_2	"M01_2" 	/* Faeserrichtung 1          	     */
#define VARNAME_M01_3	"M01_3" 	/* /			  	     */

#define VARNAME_M02_1	"M02_1"		/* \                     	     */
#define VARNAME_M02_2	"M02_2" 	/* Faeserrichtung 2          	     */
#define VARNAME_M02_3	"M02_3" 	/* /			  	     */

#define VARNAME_TANISO11 "TANISO11"
#define VARNAME_TANISO22 "TANISO22"
#define VARNAME_TANISO33 "TANISO33"
#define VARNAME_TANISO12 "TANISO12"
#define VARNAME_TANISO13 "TANISO13"
#define VARNAME_TANISO21 "TANISO21"
#define VARNAME_TANISO23 "TANISO23"
#define VARNAME_TANISO31 "TANISO31"
#define VARNAME_TANISO32 "TANISO32"

#define VARNAME_TANISOaa "TANISOaa"
#define VARNAME_TANISObb "TANISObb"

#define VARNAME_TAUINT12  "TAUINT12"
#define VARNAME_TAUINT13  "TAUINT13"

#define VARNAME_TAUINTaa "TAUINTaa"
#define VARNAME_TAUINTbb "TAUINTbb"
#define VARNAME_TAUINTcc "TAUINTcc"
#define VARNAME_TAUINTdd "TAUINTdd"

#define VARNAME_TSEaa	"TSEaa"
#define VARNAME_TSEbb	"TSEbb"

#define VARNAME_TSEINTaa "TSEINTaa"
#define VARNAME_TSEINTbb "TSEINTbb"
#define VARNAME_TSEINTcc "TSEINTcc"
#define VARNAME_TSEINTdd "TSEINTdd"

#define VARNAME_LAM_I4   "LAM_I4"
#define VARNAME_LAM_I6   "LAM_I6"

#define VARNAME_BETA11  "BETA11" 
#define VARNAME_BETA12  "BETA12" 
#define VARNAME_BETA13  "BETA13" 
#define VARNAME_BETA14  "BETA14" 
#define VARNAME_BETA15  "BETA15"  

#define VARNAME_BETA21  "BETA21" 
#define VARNAME_BETA22  "BETA22" 
#define VARNAME_BETA23  "BETA23" 

#define VARNAME_FANGLE  "FANGLE" 

#define VARNAME_WF1	"WF1"
#define VARNAME_WF2	"WF2"
#define VARNAME_WF3	"WF3"
#define VARNAME_VF1	"VF1"
#define VARNAME_VF2	"VF2"
#define VARNAME_NI	"NI"
#define VARNAME_TC	"TC"
#define VARNAME_Q1	"Q1"
#define VARNAME_Q2	"Q2"
#define VARNAME_Q3	"Q3"
#define VARNAME_THETA	"THETA"
#define VARNAME_CFC	"CFC"
#define VARNAME_CFC0S	"CFC0S"
#define VARNAME_CCAT	"CCAT"
#define VARNAME_POSM	"POSM"
#define VARNAME_POSM0S	"POSM0S"
#define VARNAME_PTOT	"PTOT"
#define VARNAME_DPIDJS	"DPIDJS"
#define VARNAME_GRADPI1	"GRADPI1"
#define VARNAME_GRADPI2	"GRADPI2"
#define VARNAME_GRADPI3	"GRADPI3"
#define VARNAME_GRADP1  "GRADP1"
#define VARNAME_GRADP2  "GRADP2"
#define VARNAME_GRADP3  "GRADP3"
#define VARNAME_NS	"NS"
#define VARNAME_NF	"NF"
#define VARNAME_KF	"KF"

/*new*/
#define VARNAME_GRAD_OP1 "GRAD_OP1"
#define VARNAME_GRAD_OP2 "GRAD_OP2"
#define VARNAME_GRAD_OP3 "GRAD_OP3"
#define VARNAME_DOT_OP	 "DOT_OP"
#define VARNAME_N_S		 "N_S"
#define	VARNAME_MAX		"MAX"
#define	VARNAME_MAX_OP		"MAX_OP"
#define	VARNAME_MAX_ENER		"MAX_ENER"
/*new*/

#define VARNAME_PC 	"PC"
#define VARNAME_PL 	"PL"
#define VARNAME_PG 	"PG"
#define VARNAME_WAN1	"WAN1"
#define VARNAME_WAN2	"WAN2"
#define VARNAME_WAN3	"WAN3"
#define VARNAME_WCAT1	"WCAT1"
#define VARNAME_WCAT2	"WCAT2"
#define VARNAME_WCAT3	"WCAT3"
#define VARNAME_I1	"I1"
#define VARNAME_I2	"I2"
#define VARNAME_I3	"I3"
#define VARNAME_KS	"KS"
#define VARNAME_BS	"BS"
#define VARNAME_E	"E"

#define VARNAME_CFCNOISE "CFCNOISE"
#define VARNAME_CFC	"CFC"
#define VARNAME_CCAT	"CCAT"
#define VARNAME_CAN	"CAN"

#define VARNAME_XI	"XI"
#define VARNAME_PI	"PI"
#define VARNAME_CALP	"CALP"
#define VARNAME_P	"P"
#define VARNAME_M_0	"M_0"

#define VARNAME_SL	"SL"
#define VARNAME_SG	"SG"
#define VARNAME_RHOGR 	"RHOGR"
#define VARNAME_RHOFR 	"RHOFR"
#define VARNAME_QS1	"QS1"
#define VARNAME_QS2	"QS2"
#if (DIM == 3)
#define VARNAME_QS3	"QS3"
#endif /* DIM */

#define VARNAME_VL1	"VL1"
#define VARNAME_VL2	"VL2"
#if (DIM == 3)
#define VARNAME_VL3	"VL3"
#endif /* DIM */
#define VARNAME_VG1	"VG1"
#define VARNAME_VG2	"VG2"
#if (DIM == 3)
#define VARNAME_VG3	"VG3"
#endif /* DIM */

#define VARNAME_WL1	"WL1"
#define VARNAME_WL2	"WL2"
#if (DIM == 3)
#define VARNAME_WL3	"WL3"
#endif /* DIM */
#define VARNAME_WFL1	"WFL1"
#define VARNAME_WFL2	"WFL2"
#if (DIM == 3)
#define VARNAME_WFL3	"WFL3"
#endif /* DIM */
#define VARNAME_NL	"NL"
#define VARNAME_QL1	"QL1"
#define VARNAME_QL2	"QL2"
#if (DIM == 3)
#define VARNAME_QL3	"QL3"
#endif /* DIM */
#define VARNAME_TERML	"TERML"

#define VARNAME_WG1	"WG1"
#define VARNAME_WG2	"WG2"
#if (DIM == 3)
#define VARNAME_WG3	"WG3"
#endif /* DIM */
#define VARNAME_WFG1	"WFG1"
#define VARNAME_WFG2	"WFG2"
#if (DIM == 3)
#define VARNAME_WFG3	"WFG3"
#endif /* DIM */
#define VARNAME_NG	"NG"
#define VARNAME_QG1	"QG1"
#define VARNAME_QG2	"QG2"
#if (DIM == 3)
#define VARNAME_QG3	"QG3"
#endif /* DIM */
#define VARNAME_TERMG	"TERMG"
#define VARNAME_RHOGR 	"RHOGR"

#define VARNAME_DWG1	"DWG1"
#define VARNAME_DWG2	"DWG2"
#if (DIM == 3)
#define VARNAME_DWG3	"DWG3"
#endif /* DIM */
#define VARNAME_DFWG1	"DFWG1"
#define VARNAME_DFWG2	"DFWG2"
#if (DIM == 3)
#define VARNAME_DFWG3	"DFWG3"
#endif /* DIM */
#define VARNAME_TERMAW	"TERMAW"
#define VARNAME_RHOWG 	"RHOWG"
#define VARNAME_PW 	"PW"
#define VARNAME_NWM 	"NWM"
#define VARNAME_RHOLRHAT "RHOLRHAT"
#define VARNAME_DEPSILON "DEPSILON"

#define VARNAME_DAG1	"DAG1"
#define VARNAME_DAG2	"DAG2"
#if (DIM == 3)
#define VARNAME_DAG3	"DAG3"
#endif /* DIM */
#define VARNAME_DFAG1	"DFAG1"
#define VARNAME_DFAG2	"DFAG2"
#if (DIM == 3)
#define VARNAME_DFAG3	"DFAG3"
#endif /* DIM */
#define VARNAME_RHOAG 	"RHOAG"
#define VARNAME_PA 	"PA"
#define VARNAME_NAM 	"NAM"

#define VARNAME_EP_K1	"EP_K1"
#define VARNAME_EP_K2	"EP_K2"
#define VARNAME_EP_LC	"EP_LC"
#define VARNAME_EP_MC	"EP_MC"
#define VARNAME_ROTG	"ROTG"
#define VARNAME_ROTF	"ROTF"
#define VARNAME_ROTK	"ROTK"

#define VARNAME_EPS_V	"EPS_V"
#define VARNAME_EPL_V	"EPL_V"
#define VARNAME_TSE_V	"TSE_V"
#define VARNAME_SIG_V	"SIG_V"

#define VARNAME_KAP_V	"KAP_V"
#define VARNAME_KPL_V	"KPL_V"
#define VARNAME_MSP_V	"MSP_V"

#define VARNAME_EPS11	"EPS11"
#define VARNAME_EPS22	"EPS22"
#define VARNAME_EPS33	"EPS33"
#define VARNAME_EPS12	"EPS12"
#define VARNAME_EPS13	"EPS13"
#define VARNAME_EPS21	"EPS21"
#define VARNAME_EPS23	"EPS23"
#define VARNAME_EPS31	"EPS31"
#define VARNAME_EPS32	"EPS32"

#define VARNAME_EEL11	"EEL11"
#define VARNAME_EEL22	"EEL22"
#define VARNAME_EEL33	"EEL33"
#define VARNAME_EEL12	"EEL12"
#define VARNAME_EEL13	"EEL13"
#define VARNAME_EEL21	"EEL21"
#define VARNAME_EEL23	"EEL23"
#define VARNAME_EEL31	"EEL31"
#define VARNAME_EEL32	"EEL32"

#define	VARNAME_EIN11	"EIN11"
#define	VARNAME_EIN22	"EIN22"
#define	VARNAME_EIN33	"EIN33"
#define	VARNAME_EIN12	"EIN12"
#define	VARNAME_EIN13	"EIN13"
#define	VARNAME_EIN21	"EIN21"
#define	VARNAME_EIN23	"EIN23"
#define	VARNAME_EIN31	"EIN31"
#define	VARNAME_EIN32	"EIN32"

#define	VARNAME_CI11	"CI11"
#define	VARNAME_CI22	"CI22"
#define	VARNAME_CI33	"CI33"
#define	VARNAME_CI12	"CI12"
#define	VARNAME_CI13	"CI13"
#define	VARNAME_CI21	"CI21"
#define	VARNAME_CI23	"CI23"
#define	VARNAME_CI31	"CI31"
#define	VARNAME_CI32	"CI32"

#define	VARNAME_JI1	    "JI1"
#define	VARNAME_JI2	    "JI2"

#define VARNAME_TSE11	"TSE11"
#define VARNAME_TSE22	"TSE22"
#define VARNAME_TSE33	"TSE33"
#define VARNAME_TSE12	"TSE12"
#define VARNAME_TSE13	"TSE13"
#define VARNAME_TSE21	"TSE21"
#define VARNAME_TSE23	"TSE23"
#define VARNAME_TSE31	"TSE31"
#define VARNAME_TSE32	"TSE32"

#define VARNAME_TEQ11	"TEQ11"
#define VARNAME_TEQ22	"TEQ22"
#define VARNAME_TEQ33	"TEQ33"
#define VARNAME_TEQ12	"TEQ12"
#define VARNAME_TEQ13	"TEQ13"
#define VARNAME_TEQ21	"TEQ21"
#define VARNAME_TEQ23	"TEQ23"
#define VARNAME_TEQ31	"TEQ31"
#define VARNAME_TEQ32	"TEQ32"

#define VARNAME_TNEQ11	"TNEQ11"
#define VARNAME_TNEQ22	"TNEQ22"
#define VARNAME_TNEQ33	"TNEQ33"
#define VARNAME_TNEQ12	"TNEQ12"
#define VARNAME_TNEQ13	"TNEQ13"
#define VARNAME_TNEQ21	"TNEQ21"
#define VARNAME_TNEQ23	"TNEQ23"
#define VARNAME_TNEQ31	"TNEQ31"
#define VARNAME_TNEQ32	"TNEQ32"


#define VARNAME_TNEQFIB11	"TNEQFIB11"
#define VARNAME_TNEQFIB22	"TNEQFIB22"
#define VARNAME_TNEQFIB33	"TNEQFIB33"
#define VARNAME_TNEQFIB12	"TNEQFIB12"
#define VARNAME_TNEQFIB13	"TNEQFIB13"
#define VARNAME_TNEQFIB21	"TNEQFIB21"
#define VARNAME_TNEQFIB23	"TNEQFIB23"
#define VARNAME_TNEQFIB31	"TNEQFIB31"
#define VARNAME_TNEQFIB32	"TNEQFIB32"



#define VARNAME_E11	"E11"
#define VARNAME_E22	"E22"
#define VARNAME_E33	"E33"
#define VARNAME_E12	"E12"
#define VARNAME_E13	"E13"
#define VARNAME_E21	"E21"
#define VARNAME_E23	"E23"
#define VARNAME_E31	"E31"
#define VARNAME_E32	"E32"

#define VARNAME_LAMX	"LAMX"
#define VARNAME_LAMY	"LAMY"
#define VARNAME_LAMZ	"LAMZ"

#define VARNAME_SIG11	"SIG11"
#define VARNAME_SIG22	"SIG22"
#define VARNAME_SIG33	"SIG33"
#define VARNAME_SIGX3	"SIGX3"
#define VARNAME_SIGY3	"SIGY3"
#define VARNAME_SIG12	"SIG12"
#define VARNAME_SIG13	"SIG13"
#define VARNAME_SIG21	"SIG21"
#define VARNAME_SIG23	"SIG23"
#define VARNAME_SIG31	"SIG31"
#define VARNAME_SIG32	"SIG32"

#define VARNAME_SIGRR	"SIGRR"

#define VARNAME_M_T	"M_T"

#define VARNAME_KAP11	"KAP11"
#define VARNAME_KAP22	"KAP22"
#define VARNAME_KAP33	"KAP33"
#define VARNAME_KAP12	"KAP12"
#define VARNAME_KAP13	"KAP13"
#define VARNAME_KAP21	"KAP21"
#define VARNAME_KAP23	"KAP23"
#define VARNAME_KAP31	"KAP31"
#define VARNAME_KAP32	"KAP32"

#define VARNAME_KEL11	"KEL11"
#define VARNAME_KEL22	"KEL22"
#define VARNAME_KEL33	"KEL33"
#define VARNAME_KEL12	"KEL12"
#define VARNAME_KEL13	"KEL13"
#define VARNAME_KEL21	"KEL21"
#define VARNAME_KEL23	"KEL23"
#define VARNAME_KEL31	"KEL31"
#define VARNAME_KEL32	"KEL32"

#define VARNAME_MSP11	"MSP11"
#define VARNAME_MSP22	"MSP22"
#define VARNAME_MSP33	"MSP33"
#define VARNAME_MSP12	"MSP12"
#define VARNAME_MSP13	"MSP13"
#define VARNAME_MSP21	"MSP21"
#define VARNAME_MSP23	"MSP23"
#define VARNAME_MSP31	"MSP31"
#define VARNAME_MSP32	"MSP32"

#define VARNAME_PLAST	"PLAST"

#define VARNAME_BLUB     "BLUB"                          /* plasti hardening Okan */
#define VARNAME_GAMMA_ST "GAMMA_ST"
#define VARNAME_BETA_ST  "BETA_ST"
#define VARNAME_EPSST    "EPSST"

#define VARNAME_EPST	"EPST"
#define VARNAME_DELT	"DELT"
#define VARNAME_BETAT	"BETAT"
#define VARNAME_GAMMAT	"GAMMAT"                           /* END: plasti hardening Okan */

#define VARNAME_ESTIM	"ESTIM"
#define VARNAME_SIZEF	"SIZEF"

#define VARNAME_EPL11	"EPL11"
#define VARNAME_EPL22	"EPL22"
#define VARNAME_EPL33	"EPL33"
#define VARNAME_EPL12	"EPL12"
#define VARNAME_EPL13	"EPL13"
#define VARNAME_EPL21	"EPL21"
#define VARNAME_EPL23	"EPL23"
#define VARNAME_EPL31	"EPL31"
#define VARNAME_EPL32	"EPL32"

#define VARNAME_KPL11	"KPL11"
#define VARNAME_KPL22	"KPL22"
#define VARNAME_KPL33	"KPL33"
#define VARNAME_KPL12	"KPL12"
#define VARNAME_KPL13	"KPL13"
#define VARNAME_KPL21	"KPL21"
#define VARNAME_KPL23	"KPL23"
#define VARNAME_KPL31	"KPL31"
#define VARNAME_KPL32	"KPL32"

#define VARNAME_LAMPL	"LAMPL"

#define VARNAME_EPSH   "EPSH"                        /* plasti hardening Okan */
#define VARNAME_DELTAH "DELTAH"
#define VARNAME_BETAH  "BETAH"
#define VARNAME_GAMMAH "GAMMAH"                           /* END: plasti hardening Okan */


#define VARNAME_SPL	"SPL"
#define VARNAME_DISPL	"DISPL"
#define VARNAME_WRKPL	"WRKPL"

#define VARNAME_WRKEL	"WRKEL"

/*_ interne Variablen, erweiterung A.W. dreiphasen _________________________*/

#define VARNAME_NS	"NS"
#define VARNAME_NB	"NB"
#define VARNAME_SB	"SB"
#define VARNAME_NI	"NI"
#define VARNAME_WB1     "WB1"
#define VARNAME_WB2     "WB2"
#define VARNAME_WB3     "WB3"
#define VARNAME_WFB1	"WFB1"
#define VARNAME_WFB2	"WFB2"
#define VARNAME_WFB3	"WFB3"
#define VARNAME_WI1     "WI1"
#define VARNAME_WI2     "WI2"
#define VARNAME_WI3     "WI3"
#define VARNAME_WFI1	"WFI1"
#define VARNAME_WFI2	"WFI2"
#define VARNAME_WFI3	"WFI3"
#define VARNAME_WD1	"WD1"
#define VARNAME_WD2	"WD2"
#define VARNAME_WD3	"WD3"
#define VARNAME_PD	"PD"

/*_ interne Variablen am GP, erweiterung A.W.  ______________________________*/

#define VARNAME_D11	"D11"	
#define VARNAME_D22	"D22" 	
#define VARNAME_D33	"D33"
#define VARNAME_D12	"D12"
#define VARNAME_D13	"D13" 	
#define VARNAME_D23	"D23"

#define VARNAME_KI11	"KI11"	
#define VARNAME_KI22	"KI22" 	
#define VARNAME_KI33	"KI33"

#define VARNAME_FIB1	"FIB1"
#define VARNAME_FIB2    "FIB2"   
#define VARNAME_FIB3    "FIB3"     
#define VARNAME_DMAX    "DMAX"

#define VARNAME_KB11	"KB11"	
#define VARNAME_KB22	"KB22" 	
#define VARNAME_KB33	"KB33"

#define VARNAME_TFE11	"TFE11"
#define VARNAME_TFE22	"TFE22"
#define VARNAME_TFE33	"TFE33"
#define VARNAME_TFE12	"TFE12"
#define VARNAME_TFE13	"TFE13"
#define VARNAME_TFE21	"TFE21"
#define VARNAME_TFE23	"TFE23"
#define VARNAME_TFE31	"TFE31"
#define VARNAME_TFE32	"TFE32"

/*_ Namen von interne Variablen, Erweiterungen A.S. drei Phasen ______________*/

#define VARNAME_SEFF_L		 "SEFF_L"
#define VARNAME_SL_EFF		 "SL_EFF"
#define VARNAME_SL			 "SL"
#define VARNAME_PC			 "PC"
#define VARNAME_PGR			 "PGR"
#define VARNAME_PLR			 "PLR"
#define VARNAME_PFR			 "PFR"
#define VARNAME_N_L			 "N_L"
#define VARNAME_N_G			 "N_G"
#define VARNAME_DUMMY		 "DUMMY"
#define VARNAME_TIME		 "TIME"
#define VARNAME_MU_S		 "MU_S"
#define VARNAME_LAMBDA_S	 "LAMBDA_S"
#define VARNAME_KM_S	 "KM_S"


/*_____________ Erklaerungen von internen Variablen _________________________*/

#ifdef	GERMAN

#define VARNICK_M01_1	"Faserrichtung 1 - X-Richtung"
#define VARNICK_M01_2	"Faserrichtung 1 - Y-Richtung"
#define VARNICK_M01_3	"Faserrichtung 1 - Z-Richtung"

#define VARNICK_M02_1	"Faserrichtung 2 - X-Richtung"
#define VARNICK_M02_2	"Faserrichtung 2 - Y-Richtung"
#define VARNICK_M02_3	"Faserrichtung 2 - Z-Richtung"

#define VARNICK_TANISO11 "Anisotrope Spannung 1-1"
#define VARNICK_TANISO22 "Anisotrope Spannung 2-2"
#define VARNICK_TANISO33 "Anisotrope Spannung 3-3"
#define VARNICK_TANISO12 "Anisotrope Spannung 1-2"
#define VARNICK_TANISO13 "Anisotrope Spannung 1-3"
#define VARNICK_TANISO21 "Anisotrope Spannung 2-1"
#define VARNICK_TANISO23 "Anisotrope Spannung 2-3"
#define VARNICK_TANISO31 "Anisotrope Spannung 3-1"
#define VARNICK_TANISO32 "Anisotrope Spannung 3-2"

#define VARNICK_TAUINT12  "Anisotrope Spannung Interaktion 1-2"
#define VARNICK_TAUINT13  "Anisotrope Spannung Interaktion 1-3"

#define VARNICK_TANISOaa "Anisotrope Spannung in Faserrichtung 1"
#define VARNICK_TANISObb "Anisotrope Spannung in Faserrichtung 2"

#define VARNICK_TAUINTaa "Anisotrope Interaktionsspannung in Faserrichtung 1"
#define VARNICK_TAUINTbb "Anisotrope Interaktionsspannung in Faserrichtung 2"

#define VARNICK_TSEaa	"Extraspannung in Faserrichtung 1"
#define VARNICK_TSEbb	"Extraspannung in Faserrichtung 2"

#define VARNICK_TSEINTaa "Interaktionextraspannung in Faserrichtung 1"
#define VARNICK_TSEINTbb "Interaktionextraspannung in Faserrichtung 2"
#define VARNICK_TSEINTcc "Interaktionextraspannung in Faserrichtung 1"
#define VARNICK_TSEINTdd "Interaktionextraspannung in Faserrichtung 2"

#define VARNICK_TAUINTaa "Anisotrope Interaktionsspannung in Faserrichtung 1"
#define VARNICK_TAUINTbb "Anisotrope Interaktionsspannung in Faserrichtung 2"
#define VARNICK_TAUINTcc "Anisotrope Interaktionsspannung in Faserrichtung 3"
#define VARNICK_TAUINTdd "Anisotrope Interaktionsspannung in Faserrichtung 4"

#define VARNICK_LAM_I4	"Streckung/Stauchung in Faserichtung 1"
#define VARNICK_LAM_I6	"Streckung/Stauchung in Faserichtung 2"

#define VARNICK_BETA11 "MatParam (beta1o1) fuer unser Gesetz" 
#define VARNICK_BETA12 "MatParam (beta1o2) fuer unser Gesetz" 
#define VARNICK_BETA13 "MatParam (beta1o3) fuer unser Gesetz"
#define VARNICK_BETA14 "MatParam (beta1o2) fuer unser Gesetz" 
#define VARNICK_BETA15 "MatParam (beta1o3) fuer unser Gesetz" 

#define VARNICK_BETA21 "MatParam (beta2o1) fuer unser Gesetz" 
#define VARNICK_BETA22 "MatParam (beta2o2) fuer unser Gesetz" 
#define VARNICK_BETA23 "MatParam (beta2o3) fuer unser Gesetz" 

#define VARNICK_FANGLE "Faserwinkel bei IVD" 

#define VARNICK_WF1	"Sickergeschwindikeit 1"
#define VARNICK_WF2	"Sickergeschwindikeit 2"
#define VARNICK_WF3	"Sickergeschwindikeit 3"
#define VARNICK_VF1	"Fluidgeschwindikeit 1"
#define VARNICK_VF2	"Fluidgeschwindikeit 2"

#define VARNICK_TC	"chemische Expansion"
#define VARNICK_Q1	"Waermeleitung 1"
#define VARNICK_Q2	"Waermeleitung 2"
#define VARNICK_Q3	"Waermeleitung 3"
#define VARNICK_THETA	"Gesamttemperatur"
#define VARNICK_CFC0S	"initial fixed charges concentration"
#define VARNICK_POSM	"colloidosmotic pressure"
#define VARNICK_POSM0S	"initial colloidosmotic pressure"
#define VARNICK_PTOT	"total pressure (hydraulic + osmotic)"
#define VARNICK_DPIDJS	"Derivative dpi/dJ_S"
#define VARNICK_GRADPI1	"Gradient Pi in e_1"
#define VARNICK_GRADPI2	"Gradient Pi in e_2"
#define VARNICK_GRADPI3	"Gradient Pi in e_3"
#define VARNICK_GRADP1  "Gradient P in e_1"
#define VARNICK_GRADP2  "Gradient P in e_2"
#define VARNICK_GRADP3  "Gradient P in e_3"
#define VARNICK_NS	"Soliditaet"
#define VARNICK_NF	"Porositaet"
#define VARNICK_KF	"Darcy-Permeabilitaet"

/*NEW*/
#define VARNICK_GRAD_OP1	"GRADIENT OF ORDER PARAMETER 1"
#define VARNICK_GRAD_OP2	"GRADIENT OF ORDER PARAMETER 2"
#define VARNICK_GRAD_OP3	"GRADIENT OF ORDER PARAMETER 3"
#define VARNICK_DOT_OP		"TIME DERIVATIVE OF ORDER PARAMETER"
#define VARNICK_N_S			"POROSITY"
#define VARNICK_MAX		"MAXIMUM OF ELASCTIC ENERGY"
#define VARNICK_MAX_ENER		"MAXIMUM OF ELASCTIC ENERGY"
#define VARNICK_MAX_OP			"MAXIMUM OF ORDER PARAMETER"

/*NEW*/

#define VARNICK_PC 	"Kapillardruck"
#define VARNICK_PL 	"Fluessigkeitsdruck"
#define VARNICK_PG 	"Gasdruck"
#define VARNICK_WAN1	"Diffusionsgeschw. Anionen 1"
#define VARNICK_WAN2	"Diffusionsgeschw. Anionen 2"
#define VARNICK_WAN3	"Diffusionsgeschw. Anionen 3"
#define VARNICK_WCAT1	"Diffusionsgeschw. Kationen 1"
#define VARNICK_WCAT2	"Diffusionsgeschw. Kationen 2"
#define VARNICK_WCAT3	"Diffusionsgeschw. Kationen 3"
#define VARNICK_I1	"Elektrischer Strom 1"
#define VARNICK_I2	"Elektrischer Strom 2"
#define VARNICK_I3	"Elektrischer Strom 3"

#define VARNICK_CFCNOISE "Verrauschte Konz. geb. Ladungen"
#define VARNICK_CFC	"Konzentration geb. Ladungen"
#define VARNICK_CCAT	"Konzentration Kationen"
#define VARNICK_CAN	"Konzentration Anionen"
#define VARNICK_XI	"Elektisches Potential"
#define VARNICK_PI	"Osmotischer Druck"
#define VARNICK_CALP	"Hydraulischer Druck"
#define VARNICK_P	"Gesamtdruck"
#define VARNICK_KS	"intrinsische Permeabilitaet"
#define VARNICK_BS	"Forchheimer"
#define VARNICK_E	"finite Volumendehnung"

#define VARNICK_SL	"Saettigungsgrad Liquid"
#define VARNICK_SG	"Saettigungsgrad gas"

#define VARNICK_VL1	"Absolutgeschwindigkeit liquid 1"
#define VARNICK_VL2	"Absolutgeschwindigkeit liquid 2"
#if (DIM == 3)
#define VARNICK_VL3	"Absolutgeschwindigkeit liquid 3"
#endif /* DIM */
#define VARNICK_VG1	"Absolutgeschwindigkeit gas 1"
#define VARNICK_VG2	"Absolutgeschwindigkeit gas 2"
#if (DIM == 3)
#define VARNICK_VG3	"Absolutgeschwindigkeit gas 3"
#endif /* DIM */

#define VARNICK_RHOGR 	"Reale Dichte Gas"
#define VARNICK_RHOFR 	"Reale Dichte Fluid"
#define VARNICK_QS1	"Waermefluss Solid 1"
#define VARNICK_QS2	"Waermefluss Solid 2"
#if (DIM == 3)
#define VARNICK_QS3	"Waermefluss Solid 3"
#endif /* DIM */

#define VARNICK_VL1	"Absolutgeschwindigkeit 1"
#define VARNICK_VL2	"Absolutgeschwindigkeit 2"
#if (DIM == 3)
#define VARNICK_VL3	"Absolutgeschwindigkeit 3"
#endif /* DIM */

#define VARNICK_VG1	"Absolutgeschwindigkeit 1"
#define VARNICK_VG2	"Absolutgeschwindigkeit 2"
#if (DIM == 3)
#define VARNICK_VG3	"Absolutgeschwindigkeit 3"
#endif /* DIM */

#define VARNICK_WL1	"Sickergeschwindigkeit 1"
#define VARNICK_WL2	"Sickergeschwindigkeit 2"
#if (DIM == 3)
#define VARNICK_WL3	"Sickergeschwindigkeit 3"
#endif /* DIM */
#define VARNICK_WFL1	"Sickergeschwindigkeit 1"
#define VARNICK_WFL2	"Sickergeschwindigkeit 2"
#if (DIM == 3)
#define VARNICK_WFL3	"Sickergeschwindigkeit 3"
#endif /* DIM */
#define VARNICK_NL	"Porositaet"
#define VARNICK_QL1	"Waermefluss Liquid 1"
#define VARNICK_QL2	"Waermefluss Liquid 2"
#if (DIM == 3)
#define VARNICK_QL3	"Waermefluss Liquid 3"
#endif /* DIM */
#define VARNICK_TERML	""

#define VARNICK_WG1	"Sickergeschwindigkeit 1"
#define VARNICK_WG2	"Sickergeschwindigkeit 2"
#if (DIM == 3)
#define VARNICK_WG3	"Sickergeschwindigkeit 3"
#endif /* DIM */
#define VARNICK_WFG1	"Sickergeschwindigkeit 1"
#define VARNICK_WFG2	"Sickergeschwindigkeit 2"
#if (DIM == 3)
#define VARNICK_WFG3	"Sickergeschwindigkeit 3"
#endif /* DIM */
#define VARNICK_NG	"Porositaet"
#define VARNICK_M_0	"Spannungs-Temperatur-Modul"
#define VARNICK_QG1	"Waermefluss Gas 1"
#define VARNICK_QG2	"Waermefluss Gas 2"
#if (DIM == 3)
#define VARNICK_QG3	"Waermefluss Gas 3"
#endif /* DIM */
#define VARNICK_TERMG	""
#define VARNICK_RHOGR 	"Reale Dichte Gas"

#define VARNICK_DWG1	""
#define VARNICK_DWG2	""
#if (DIM == 3)
#define VARNICK_DWG3	""
#endif /* DIM */
#define VARNICK_DFWG1	""
#define VARNICK_DFWG2	""
#if (DIM == 3)
#define VARNICK_DFWG3	""
#endif /* DIM */
#define VARNICK_TERMAW	""
#define VARNICK_RHOWG 	""
#define VARNICK_PW 	""
#define VARNICK_NWM 	""
#define VARNICK_RHOLRHAT ""
#define VARNICK_DEPSILON ""

#define VARNICK_DAG1	""
#define VARNICK_DAG2	""
#if (DIM == 3)
#define VARNICK_DAG3	""
#endif /* DIM */
#define VARNICK_DFAG1	""
#define VARNICK_DFAG2	""
#if (DIM == 3)
#define VARNICK_DFAG3	""
#endif /* DIM */
#define VARNICK_RHOAG 	""
#define VARNICK_PA 	""
#define VARNICK_NAM 	""

#define VARNICK_EP_K1	"Ableitung plast. Zone nach k1"
#define VARNICK_EP_K2	"Ableitung plast. Zone nach k2"
#define VARNICK_EP_LC	"Ableitung plast. Zone nach lc"
#define VARNICK_EP_MC	"Ableitung plast. Zone nach muc"
#define VARNICK_ROTG	"Gesamtrotation"
#define VARNICK_ROTF	"Freie Rotation"
#define VARNICK_ROTK	"Kontinuumsrotation"

#define VARNICK_EPS_V	"Norm Gesamt-Verzerrung"
#define VARNICK_EPL_V	"Norm plastische Verzerrung"
#define VARNICK_TSE_V	"Norm Festkörper-Spannung"
#define VARNICK_SIG_V	"Norm Gesamt-Spannung"

#define VARNICK_KAP_V	"Norm Gesamt-Kruemmung"
#define VARNICK_KPL_V	"Norm plastische Kruemmung"
#define VARNICK_MSP_V	"Norm Momenten-Spannung"

#define VARNICK_EPS11	"Gesamtverzerrung 1-1"
#define VARNICK_EPS22	"Gesamtverzerrung 2-2"
#define VARNICK_EPS33	"Gesamtverzerrung 3-3"
#define VARNICK_EPS12	"Gesamtverzerrung 1-2"
#define VARNICK_EPS13	"Gesamtverzerrung 1-3"
#define VARNICK_EPS21	"Gesamtverzerrung 2-1"
#define VARNICK_EPS23	"Gesamtverzerrung 2-3"
#define VARNICK_EPS31	"Gesamtverzerrung 3-1"
#define VARNICK_EPS32	"Gesamtverzerrung 3-2"

#define VARNICK_EEL11	"Elast. Verzerrung 1-1"
#define VARNICK_EEL22	"Elast. Verzerrung 2-2"
#define VARNICK_EEL33	"Elast. Verzerrung 3-3"
#define VARNICK_EEL12	"Elast. Verzerrung 1-2"
#define VARNICK_EEL13	"Elast. Verzerrung 1-3"
#define VARNICK_EEL21	"Elast. Verzerrung 2-1"
#define VARNICK_EEL23	"Elast. Verzerrung 2-3"
#define VARNICK_EEL31	"Elast. Verzerrung 3-1"
#define VARNICK_EEL32	"Elast. Verzerrung 3-2"

#define	VARNICK_EIN11	"Inelast. Verzerrung 1-1"
#define	VARNICK_EIN22	"Inelast. Verzerrung 2-2"
#define	VARNICK_EIN33	"Inelast. Verzerrung 3-3"
#define	VARNICK_EIN12	"Inelast. Verzerrung 1-2"
#define	VARNICK_EIN13	"Inelast. Verzerrung 1-3"
#define	VARNICK_EIN21	"Inelast. Verzerrung 2-1"
#define	VARNICK_EIN23	"Inelast. Verzerrung 2-3"
#define	VARNICK_EIN31	"Inelast. Verzerrung 3-1"
#define	VARNICK_EIN32	"Inelast. Verzerrung 3-2"

#define	VARNICK_CI11   	"Inelast. rechter C-G Def.ten. 1-1"
#define	VARNICK_CI22   	"Inelast. rechter C-G Def.ten. 2-2"
#define	VARNICK_CI33   	"Inelast. rechter C-G Def.ten. 3-3"
#define	VARNICK_CI12   	"Inelast. rechter C-G Def.ten. 1-2"
#define	VARNICK_CI13   	"Inelast. rechter C-G Def.ten. 1-3"
#define	VARNICK_CI21   	"Inelast. rechter C-G Def.ten. 2-1"
#define	VARNICK_CI23   	"Inelast. rechter C-G Def.ten. 2-3"
#define	VARNICK_CI31   	"Inelast. rechter C-G Def.ten. 3-1"
#define	VARNICK_CI32   	"Inelast. rechter C-G Def.ten. 3-2"

#define	VARNICK_JI1   	"Inelast. term der fasern 1"
#define	VARNICK_JI2   	"Inelast. term der fasern 2"

#define VARNICK_TSE11	"Extraspannung 1-1"
#define VARNICK_TSE22	"Extraspannung 2-2"
#define VARNICK_TSE33	"Extraspannung 3-3"
#define VARNICK_TSE12	"Extraspannung 1-2"
#define VARNICK_TSE13	"Extraspannung 1-3"
#define VARNICK_TSE21	"Extraspannung 2-1"
#define VARNICK_TSE23	"Extraspannung 2-3"
#define VARNICK_TSE31	"Extraspannung 3-1"
#define VARNICK_TSE32	"Extraspannung 3-2"

#define VARNICK_TEQ11   "Extraspannung Glgw.-Anteil 1-1"
#define VARNICK_TEQ22   "Extraspannung Glgw.-Anteil 2-2"
#define VARNICK_TEQ33   "Extraspannung Glgw.-Anteil 3-3"
#define VARNICK_TEQ12   "Extraspannung Glgw.-Anteil 1-2"
#define VARNICK_TEQ13   "Extraspannung Glgw.-Anteil 1-3"
#define VARNICK_TEQ21   "Extraspannung Glgw.-Anteil 2-1"
#define VARNICK_TEQ23   "Extraspannung Glgw.-Anteil 2-3"
#define VARNICK_TEQ31   "Extraspannung Glgw.-Anteil 3-1"
#define VARNICK_TEQ32   "Extraspannung Glgw.-Anteil 3-2"

#define VARNICK_TNEQ11  "Extraspannung Nichtglgw.-Anteil 1-1"
#define VARNICK_TNEQ22  "Extraspannung Nichtglgw.-Anteil 2-2"
#define VARNICK_TNEQ33  "Extraspannung Nichtglgw.-Anteil 3-3"
#define VARNICK_TNEQ12  "Extraspannung Nichtglgw.-Anteil 1-2"
#define VARNICK_TNEQ13  "Extraspannung Nichtglgw.-Anteil 1-3"
#define VARNICK_TNEQ21  "Extraspannung Nichtglgw.-Anteil 2-1"
#define VARNICK_TNEQ23  "Extraspannung Nichtglgw.-Anteil 2-3"
#define VARNICK_TNEQ31  "Extraspannung Nichtglgw.-Anteil 3-1"
#define VARNICK_TNEQ32  "Extraspannung Nichtglgw.-Anteil 3-2"


#define VARNICK_TNEQFIB11  "Extraspannung Nichtglgw.-Anteil 1-1fib"
#define VARNICK_TNEQFIB22  "Extraspannung Nichtglgw.-Anteil 2-2fib"
#define VARNICK_TNEQFIB33  "Extraspannung Nichtglgw.-Anteil 3-3fib"
#define VARNICK_TNEQFIB12  "Extraspannung Nichtglgw.-Anteil 1-2fib"
#define VARNICK_TNEQFIB13  "Extraspannung Nichtglgw.-Anteil 1-3fib"
#define VARNICK_TNEQFIB21  "Extraspannung Nichtglgw.-Anteil 2-1fib"
#define VARNICK_TNEQFIB23  "Extraspannung Nichtglgw.-Anteil 2-3fib"
#define VARNICK_TNEQFIB31  "Extraspannung Nichtglgw.-Anteil 3-1fib"
#define VARNICK_TNEQFIB32  "Extraspannung Nichtglgw.-Anteil 3-2fib"




#define VARNICK_E11  "Green Lagrange verzerrungsanteil 1-1"
#define VARNICK_E22  "Green Lagrange verzerrungsanteil 2-2"
#define VARNICK_E33  "Green Lagrange verzerrungsanteil 3-3"
#define VARNICK_E12  "Green Lagrange verzerrungsanteil1-2"
#define VARNICK_E13  "Green Lagrange verzerrungsanteil1-3"
#define VARNICK_E21  "Green Lagrange verzerrungsanteil2-1"
#define VARNICK_E23  "Green Lagrange verzerrungsanteil2-3"
#define VARNICK_E31  "Green Lagrange verzerrungsanteil3-1"
#define VARNICK_E32  "Green Lagrange verzerrungsanteil3-2"

#define VARNICK_LAMX  "Hauptstreckung in X - Richtung"
#define VARNICK_LAMY  "Hauptstreckung in Y - Richtung"
#define VARNICK_LAMZ  "Hauptstreckung in Z - Richtung"

#define VARNICK_SIG11	"Gesamtspannung 1-1"
#define VARNICK_SIG22	"Gesamtspannung 2-2"
#define VARNICK_SIG33	"Gesamtspannung 3-3"
#define VARNICK_SIGX3	"Gesamtspannung 3-3 Mal X-Koord."
#define VARNICK_SIGY3	"Gesamtspannung 3-3 Mal Y-Koord."
#define VARNICK_SIG12	"Gesamtspannung 1-2"
#define VARNICK_SIG13	"Gesamtspannung 1-3"
#define VARNICK_SIG21	"Gesamtspannung 2-1"
#define VARNICK_SIG23	"Gesamtspannung 2-3"
#define VARNICK_SIG31	"Gesamtspannung 3-1"
#define VARNICK_SIG32	"Gesamtspannung 3-2"
#define VARNICK_M_T	"Torsionsmoment bei Torsionsversuch"

#define VARNICK_SIGRR	"Gesamtspannung r-r"

#define VARNICK_KAP11	"Gesamtkruemmung 1-1"
#define VARNICK_KAP22	"Gesamtkruemmung 2-2"
#define VARNICK_KAP33	"Gesamtkruemmung 3-3"
#define VARNICK_KAP12	"Gesamtkruemmung 1-2"
#define VARNICK_KAP13	"Gesamtkruemmung 1-3"
#define VARNICK_KAP21	"Gesamtkruemmung 2-1"
#define VARNICK_KAP23	"Gesamtkruemmung 2-3"
#define VARNICK_KAP31	"Gesamtkruemmung 3-1"
#define VARNICK_KAP32	"Gesamtkruemmung 3-2"

#define VARNICK_KEL11	"Elast. Kruemmung 1-1"
#define VARNICK_KEL22	"Elast. Kruemmung 2-2"
#define VARNICK_KEL33	"Elast. Kruemmung 3-3"
#define VARNICK_KEL12	"Elast. Kruemmung 1-2"
#define VARNICK_KEL13	"Elast. Kruemmung 1-3"
#define VARNICK_KEL21	"Elast. Kruemmung 2-1"
#define VARNICK_KEL23	"Elast. Kruemmung 2-3"
#define VARNICK_KEL31	"Elast. Kruemmung 3-1"
#define VARNICK_KEL32	"Elast. Kruemmung 3-2"

#define VARNICK_MSP11	"Momentenspannung 1-1"
#define VARNICK_MSP22	"Momentenspannung 2-2"
#define VARNICK_MSP33	"Momentenspannung 3-3"
#define VARNICK_MSP12	"Momentenspannung 1-2"
#define VARNICK_MSP13	"Momentenspannung 1-3"
#define VARNICK_MSP21	"Momentenspannung 2-1"
#define VARNICK_MSP23	"Momentenspannung 2-3"
#define VARNICK_MSP31	"Momentenspannung 3-1"
#define VARNICK_MSP32	"Momentenspannung 3-2"

#define VARNICK_PLAST	"Momentane plastische Zone"

#define VARNICK_BLUB     "BLUB"                            /* plast hardening Okan */
#define VARNICK_GAMMA_ST "Verfestigungsparameter"
#define VARNICK_BETA_ST  "Verfestigungsparameter"
#define VARNICK_EPSST    "Verfestigungsparameter"

#define VARNICK_EPST	"Verfestigungsparameter"
#define VARNICK_DELT	"Verfestigungsparameter"
#define VARNICK_BETAT	"Verfestigungsparameter"
#define VARNICK_GAMMAT	"Verfestigungsparameter"              /* END: plast hardening Okan */

#define VARNICK_ESTIM	"Fehlerindikator"
#define VARNICK_SIZEF	"Groessenindikator"

#define VARNICK_EPL11	"Plast. Verzerrung 1-1"
#define VARNICK_EPL22	"Plast. Verzerrung 2-2"
#define VARNICK_EPL33	"Plast. Verzerrung 3-3"
#define VARNICK_EPL12	"Plast. Verzerrung 1-2"
#define VARNICK_EPL13	"Plast. Verzerrung 1-3"
#define VARNICK_EPL21	"Plast. Verzerrung 2-1"
#define VARNICK_EPL23	"Plast. Verzerrung 2-3"
#define VARNICK_EPL31	"Plast. Verzerrung 3-1"
#define VARNICK_EPL32	"Plast. Verzerrung 3-2"

#define VARNICK_KPL11	"Plast. Kruemmung 1-1"
#define VARNICK_KPL22	"Plast. Kruemmung 2-2"
#define VARNICK_KPL33	"Plast. Kruemmung 3-3"
#define VARNICK_KPL12	"Plast. Kruemmung 1-2"
#define VARNICK_KPL13	"Plast. Kruemmung 1-3"
#define VARNICK_KPL21	"Plast. Kruemmung 2-1"
#define VARNICK_KPL23	"Plast. Kruemmung 2-3"
#define VARNICK_KPL31	"Plast. Kruemmung 3-1"
#define VARNICK_KPL32	"Plast. Kruemmung 3-2"

#define VARNICK_LAMPL	"Plast. Multiplikator"

#define VARNICK_EPSH     "Isotropic Hardening param."              /* plast hardening Okan */
#define VARNICK_DELTAH   "Isotropic Hardening param."
#define VARNICK_BETAH    "Isotropic Hardening param."
#define VARNICK_GAMMAH   "Isotropic Hardening param."              /* END: plast hardening Okan */

#define VARNICK_SPL	"Plast. Weglaenge"
#define VARNICK_DISPL	"Plast. Dissipation"
#define VARNICK_WRKPL	"Plast. Arbeit"

#define VARNICK_WRKEL	"Elast. Arbeit"

#define VARNICK_TFE11	"Fluid Extraspannung 1-1"
#define VARNICK_TFE22	"Fluid Extraspannung 2-2"
#define VARNICK_TFE33	"Fluid Extraspannung 3-3"
#define VARNICK_TFE12	"Fluid Extraspannung 1-2"
#define VARNICK_TFE13	"Fluid Extraspannung 1-3"
#define VARNICK_TFE21	"Fluid Extraspannung 2-1"
#define VARNICK_TFE23	"Fluid Extraspannung 2-3"
#define VARNICK_TFE31	"Fluid Extraspannung 3-1"
#define VARNICK_TFE32	"Fluid Extraspannung 3-2"

/*_ interne Variablen am GP, erweiterung A.W.  ______________________________*/

#define VARNICK_D11	"Diffusionskoeffizient am GP D11"	
#define VARNICK_D22	"Diffusionskoeffizient am GP D22" 	
#define VARNICK_D33	"Diffusionskoeffizient am GP D33"
#define VARNICK_D12	"Diffusionskoeffizient am GP D12"
#define VARNICK_D13	"Diffusionskoeffizient am GP D13" 	
#define VARNICK_D23	"Diffusionskoeffizient am GP D23"
#define VARNICK_KI11	"Perfusionskoeffizient am GP KI11"	
#define VARNICK_KI22	"Perfusionskoeffizient am GP KI22" 	
#define VARNICK_KI33	"Perfusionskoeffizient am GP KI33"  
#define VARNICK_FIB1	"Faserrichtung am GP 1"
#define VARNICK_FIB2 	"Faserrichtung am GP 2"       
#define VARNICK_FIB3 	"Faserrichtung am GP 3"         
#define VARNICK_DMAX 	"Maximale Durchlaessigkeit" 
#define VARNICK_KB11	"Perfusionskoeffizient am GP KB11"	
#define VARNICK_KB22	"Perfusionskoeffizient am GP KB22" 	
#define VARNICK_KB33	"Perfusionskoeffizient am GP KB33"    

/*_ Erkl"arung interner Variablen, erweiterung A.W. dreiphasen _____________*/

#define VARNICK_NS	"Volumenanteil Solid"
#define VARNICK_NB	"Volumenanteil Blut"
#define VARNICK_SB	"Saettigung Blut"
#define VARNICK_NI	"Volumenanteil Inter"
#define VARNICK_WB1     "Filtergeschwindigkeit Blut 1"
#define VARNICK_WB2     "Filtergeschwindigkeit Blut 2"
#define VARNICK_WB3     "Filtergeschwindigkeit Blut 3"
#define VARNICK_WFB1	"Sickergeschwindikeit Blut 1"
#define VARNICK_WFB2	"Sickergeschwindikeit Blut 2"
#define VARNICK_WFB3	"Sickergeschwindikeit Blut 3"
#define VARNICK_WI1     "Filtergeschwindigkeit Inter 1"
#define VARNICK_WI2     "Filtergeschwindigkeit Inter 2"
#define VARNICK_WI3     "Filtergeschwindigkeit Inter 3"
#define VARNICK_WFI1	"Sickergeschwindikeit Inter 1"
#define VARNICK_WFI2	"Sickergeschwindikeit Inter 2"
#define VARNICK_WFI3	"Sickergeschwindikeit Inter 3"
#define VARNICK_WD1	"Sickergeschwindikeit Drug 1"
#define VARNICK_WD2	"Sickergeschwindikeit Drug 2"
#define VARNICK_WD3	"Sickergeschwindikeit Drug 3"
#define VARNICK_PD	"Differenzdruck der Fluidphasen"


/*_ Erklaerungen von interne Variablen, Erweiterungen A.S. drei Phasen ________*/

#define VARNICK_SEFF_L		 "Effektive Saettigung der Fluessigkeit"
#define VARNICK_SL_EFF		 "Effektive Saettigung der Fluessigkeit"
#define VARNICK_SL			 "Saettigung der Fluessigkeit"
#define VARNICK_PC			 "Kapillardruck"
#define VARNICK_PGR			 "Effektiver Gasdruck"
#define VARNICK_PLR			 "Effektiver Fluessigkeitsdruck"
#define VARNICK_PFR			 "Effektiver Porendruck"
#define VARNICK_N_L			 "Volumenanteil Fluessigkeit"
#define VARNICK_N_G			 "Volumenanteil Gas"
#define VARNICK_DUMMY		 "Dummy Variable"
#define VARNICK_TIME		 "Zeit Variable"
#define VARNICK_MU_S		 "Lame Konstante mu"
#define VARNICK_LAMBDA_S	 "Lame Konstante lambda"
#define VARNICK_KM_S	 "Kompressionsmodul K"


#endif	/* GERMAN */

#ifdef	ENGLISH

#define VARNICK_M01_1	"Fiberfamily 1 - X-Dicrection"
#define VARNICK_M01_2	"Fiberfamily 1 - Y-Dicrection"
#define VARNICK_M01_3	"Fiberfamily 1 - Z-Dicrection"

#define VARNICK_M02_1	"Fiberfamily 2 - X-Dicrection"
#define VARNICK_M02_2	"Fiberfamily 2 - Y-Dicrection"
#define VARNICK_M02_3	"Fiberfamily 2 - Z-Dicrection"

#define VARNICK_TANISO11 "Anisotropic Stress 1-1"
#define VARNICK_TANISO22 "Anisotropic Stress 2-2"
#define VARNICK_TANISO33 "Anisotropic Stress 3-3"
#define VARNICK_TANISO12 "Anisotropic Stress 1-2"
#define VARNICK_TANISO13 "Anisotropic Stress 1-3"
#define VARNICK_TANISO21 "Anisotropic Stress 2-1"
#define VARNICK_TANISO23 "Anisotropic Stress 2-3"
#define VARNICK_TANISO31 "Anisotropic Stress 3-1"
#define VARNICK_TANISO32 "Anisotropic Stress 3-2"
#define VARNICK_TAUINT12 "Anisotropic Stress 1-2"

#define VARNICK_TANISOaa "Anisotropic Stress in fibredirection 1"
#define VARNICK_TANISObb "Anisotropic Stress in fibredirection 2"

#define VARNICK_TAUINTaa "Anisotropic interaction Stress in fibredirection 1"
#define VARNICK_TAUINTbb "Anisotropic interaction Stress in fibredirection 2"
#define VARNICK_TAUINTcc "Anisotropic interaction Stress in fibredirection 1"
#define VARNICK_TAUINTdd "Anisotropic interaction Stress in fibredirection 2"

#define VARNICK_TSEaa	"Extra stress in fibredirection 1"
#define VARNICK_TSEbb	"Extra stress in fibredirection 2"

#define VARNICK_TSEINTaa "Interaction extra stress in fibredirection 1"
#define VARNICK_TSEINTbb "Interaction extra stress in fibredirection 2"
#define VARNICK_TSEINTcc "Interaction extra stress in fibredirection 1"
#define VARNICK_TSEINTdd "Interaction extra stress in fibredirection 2"

#define VARNICK_LAM_I4	"Stretch in Fiberdirection 1"
#define VARNICK_LAM_I6	"Stretch in Fiberdirection 2"

#define VARNICK_BETA11 "MatParam (beta1o1) for our law" 
#define VARNICK_BETA12 "MatParam (beta1o2) for our law" 
#define VARNICK_BETA13 "MatParam (beta1o3) for our law"
#define VARNICK_BETA14 "MatParam (beta1o2) for our law" 
#define VARNICK_BETA15 "MatParam (beta1o3) for our law" 

#define VARNICK_BETA21 "MatParam (beta2o1) for our law" 
#define VARNICK_BETA22 "MatParam (beta2o2) for our law" 
#define VARNICK_BETA23 "MatParam (beta2o3) for our law" 

#define VARNICK_FANGLE "Fibrevector for IVD" 

#define VARNICK_WF1	"Seepage velocity 1"
#define VARNICK_WF2	"Seepage velocity 2"
#define VARNICK_WF3	"Seepage velocity 3"

#define VARNICK_VF1	"Fluid velocity 1"
#define VARNICK_VF2	"Fluid velocity 2"

#define VARNICK_TC	"chemical Expansion"

#define VARNICK_Q1	"Heat conduction 1"
#define VARNICK_Q2	"Heat conduction 2"
#define VARNICK_Q3	"Heat conduction 3"
#define VARNICK_THETA	"Total Temperature"
#define VARNICK_CFC0S	"initial fixed charges concentration"
#define VARNICK_POSM	"colloidosmotic pressure"
#define VARNICK_POSM0S	"initial colloidosmotic pressure"
#define VARNICK_PTOT	"total pressure (hydraulic + osmotic)"
#define VARNICK_DPIDJS	"Derivative dpi/dJ_S"
#define VARNICK_GRADPI1	"Gradient Pi in e_1"
#define VARNICK_GRADPI2	"Gradient Pi in e_2"
#define VARNICK_GRADPI3	"Gradient Pi in e_3"
#define VARNICK_GRADP1  "Gradient P in e_1"
#define VARNICK_GRADP2  "Gradient P in e_2"
#define VARNICK_GRADP3  "Gradient P in e_3"
#define VARNICK_NS	"Solidity"
#define VARNICK_NF	"Porosity"
#define VARNICK_KF	"Darcy permeability"

#define VARNICK_PL 	"liquid pressure"
#define VARNICK_PG 	"gas pressure"
#define VARNICK_PC 	"Capillary pressure"

#define VARNICK_WAN1	"Anion velocity 1"
#define VARNICK_WAN2	"Anion velocity 2"
#define VARNICK_WAN3	"Anion velocity 3"
#define VARNICK_WCAT1	"Cation velocity 1"
#define VARNICK_WCAT2	"Cation velocity 2"
#define VARNICK_WCAT3	"Cation velocity 3"
#define VARNICK_I1	"Electric current 1"
#define VARNICK_I2	"Electric current 2"
#define VARNICK_I3	"Electric current 3"

#define VARNICK_CFCNOISE "Noised conc. of fixed charges"
#define VARNICK_CFC 	"Concentration of fixed charges"
#define VARNICK_CCAT	"Concetration of cations"
#define VARNICK_CAN	"Concetration of anions"
#define VARNICK_XI	"Elecrtical potential"
#define VARNICK_PI	"Osmotic preasure"
#define VARNICK_CALP	"Hydraulic preasure"
#define VARNICK_P	"Overall preasure"
#define VARNICK_KS	"intrinsic permeability"
#define VARNICK_BS	"Forchheimer"
#define VARNICK_E	"finite volumetric strain"

#define VARNICK_SL	"Degree of liquid saturation"
#define VARNICK_SG	"Degree of gas saturation"
#define VARNICK_RHOFR 	"Real density fluid"
#define VARNICK_QS1	"heat flux solid 1"
#define VARNICK_QS2	"heat flux solid 2"
#if (DIM == 3)
#define VARNICK_QS3	"heat flux solid 3"
#endif /* DIM */

#define VARNICK_VL1	"Absolut velocity liquid 1"
#define VARNICK_VL2	"Absolut velocity liquid 2"
#if (DIM == 3)
#define VARNICK_VL3	"Absolut velocity liquid 3"
#endif /* DIM */

#define VARNICK_VG1	"Absolut velocity gas 1"
#define VARNICK_VG2	"Absolut velocity gas 2"
#if (DIM == 3)
#define VARNICK_VG3	"Absolut velocity gas 3"
#endif /* DIM */

#define VARNICK_WL1	"Seepage velocity 1"
#define VARNICK_WL2	"Seepage velocity 2"
#if (DIM == 3)
#define VARNICK_WL3	"Seepage velocity 3"
#endif /* DIM */
#define VARNICK_WFL1	"Seepage velocity 1"
#define VARNICK_WFL2	"Seepage velocity 2"
#if (DIM == 3)
#define VARNICK_WFL3	"Seepage velocity 3"
#endif /* DIM */
#define VARNICK_NL	"Porosity"
#define VARNICK_QL1	"heat flux liquid 1"
#define VARNICK_QL2	"heat flux liquid 2"
#if (DIM == 3)
#define VARNICK_QL3	"heat flux liquid 3"
#endif /* DIM */
#define VARNICK_TERML	""

#define VARNICK_WG1	"Seepage velocity 1"
#define VARNICK_WG2	"Seepage velocity 2"
#if (DIM == 3)
#define VARNICK_WG3	"Seepage velocity 3"
#endif /* DIM */
#define VARNICK_WFG1	"Seepage velocity 1"
#define VARNICK_WFG2	"Seepage velocity 2"
#if (DIM == 3)
#define VARNICK_WFG3	"Seepage velocity 3"
#endif /* DIM */
#define VARNICK_NG	"Porosity"
#define VARNICK_QG1	"heat flux gas 1"
#define VARNICK_QG2	"heat flux gas 2"
#if (DIM == 3)
#define VARNICK_QG3	"heat flux gas 3"
#endif /* DIM */
#define VARNICK_TERMG	""
#define VARNICK_RHOGR 	"Real density gas"

#define VARNICK_DWG1	""
#define VARNICK_DWG2	""
#if (DIM == 3)
#define VARNICK_DWG3	""
#endif /* DIM */
#define VARNICK_DFWG1	""
#define VARNICK_DFWG2	""
#if (DIM == 3)
#define VARNICK_DFWG3	""
#endif /* DIM */
#define VARNICK_TERMAW	""
#define VARNICK_RHOWG 	""
#define VARNICK_PW 	""
#define VARNICK_NWM 	""
#define VARNICK_RHOLRHAT ""
#define VARNICK_DEPSILON ""

#define VARNICK_DAG1	""
#define VARNICK_DAG2	""
#if (DIM == 3)
#define VARNICK_DAG3	""
#endif /* DIM */
#define VARNICK_DFAG1	""
#define VARNICK_DFAG2	""
#if (DIM == 3)
#define VARNICK_DFAG3	""
#endif /* DIM */
#define VARNICK_RHOAG 	""
#define VARNICK_PA 	""
#define VARNICK_NAM 	""
#define VARNICK_M_0	"stress-temperture-modulus"

#define VARNICK_EP_K1	"derivative of plast. zone w. r. to k1"
#define VARNICK_EP_K2	"derivative of plast. zone w. r. to k2"
#define VARNICK_EP_LC	"derivative of plast. zone w. r. to lc"
#define VARNICK_EP_MC	"derivative of plast. zone w. r. to muc"
#define VARNICK_ROTG	"Total rotation"
#define VARNICK_ROTF	"Free rotation"
#define VARNICK_ROTK	"Continuum rotation"

#define VARNICK_EPS_V	"Norm total strains"
#define VARNICK_EPL_V	"Norm plastic strains"
#define VARNICK_TSE_V	"Norm solid stresses"
#define VARNICK_SIG_V	"Norm total stresses"

#define VARNICK_KAP_V	"Norm total curvature"
#define VARNICK_KPL_V	"Norm plastic curvature"
#define VARNICK_MSP_V	"Norm couple stresses"

#define VARNICK_EPS11	"Total strain 1-1"
#define VARNICK_EPS22	"Total strain 2-2"
#define VARNICK_EPS33	"Total strain 3-3"
#define VARNICK_EPS12	"Total strain 1-2"
#define VARNICK_EPS13	"Total strain 1-3"
#define VARNICK_EPS21	"Total strain 2-1"
#define VARNICK_EPS23	"Total strain 2-3"
#define VARNICK_EPS31	"Total strain 3-1"
#define VARNICK_EPS32	"Total strain 3-2"

#define VARNICK_EEL11	"Elast. strain 1-1"
#define VARNICK_EEL22	"Elast. strain 2-2"
#define VARNICK_EEL33	"Elast. strain 3-3"
#define VARNICK_EEL12	"Elast. strain 1-2"
#define VARNICK_EEL13	"Elast. strain 1-3"
#define VARNICK_EEL21	"Elast. strain 2-1"
#define VARNICK_EEL23	"Elast. strain 2-3"
#define VARNICK_EEL31	"Elast. strain 3-1"
#define VARNICK_EEL32	"Elast. strain 3-2"

#define	VARNICK_EIN11	"Inelast. strain 1-1"
#define	VARNICK_EIN22	"Inelast. strain 2-2"
#define	VARNICK_EIN33	"Inelast. strain 3-3"
#define	VARNICK_EIN12	"Inelast. strain 1-2"
#define	VARNICK_EIN13	"Inelast. strain 1-3"
#define	VARNICK_EIN21	"Inelast. strain 2-1"
#define	VARNICK_EIN23	"Inelast. strain 2-3"
#define	VARNICK_EIN31	"Inelast. strain 3-1"
#define	VARNICK_EIN32	"Inelast. strain 3-2"

#define	VARNICK_CI11   "Inelast. right C-G def.ten. 1-1"
#define	VARNICK_CI22   "Inelast. right C-G def.ten. 2-2"
#define	VARNICK_CI33   "Inelast. right C-G def.ten. 3-3"
#define	VARNICK_CI12   "Inelast. right C-G def.ten. 1-2"
#define	VARNICK_CI13   "Inelast. right C-G def.ten. 1-3"
#define	VARNICK_CI21   "Inelast. right C-G def.ten. 2-1"
#define	VARNICK_CI23   "Inelast. right C-G def.ten. 2-3"
#define	VARNICK_CI31   "Inelast. right C-G def.ten. 3-1"
#define	VARNICK_CI32   "Inelast. right C-G def.ten. 3-2"


#define	VARNICK_JI1   "Inelast. part of fibers 1"
#define	VARNICK_JI2   "Inelast. part of fibers 2"

#define VARNICK_TSE11	"Extra stress 1-1"
#define VARNICK_TSE22	"Extra stress 2-2"
#define VARNICK_TSE33	"Extra stress 3-3"
#define VARNICK_TSE12	"Extra stress 1-2"
#define VARNICK_TSE13	"Extra stress 1-3"
#define VARNICK_TSE21	"Extra stress 2-1"
#define VARNICK_TSE23	"Extra stress 2-3"
#define VARNICK_TSE31	"Extra stress 3-1"
#define VARNICK_TSE32	"Extra stress 3-2"

#define VARNICK_TEQ11 	"Extra stress equ. part 1-1"
#define VARNICK_TEQ22 	"Extra stress equ. part 2-2"
#define VARNICK_TEQ33 	"Extra stress equ. part 3-3"
#define VARNICK_TEQ12 	"Extra stress equ. part 1-2"
#define VARNICK_TEQ13 	"Extra stress equ. part 1-3"
#define VARNICK_TEQ21 	"Extra stress equ. part 2-1"
#define VARNICK_TEQ23 	"Extra stress equ. part 2-3"
#define VARNICK_TEQ31 	"Extra stress equ. part 3-1"
#define VARNICK_TEQ32 	"Extra stress equ. part 3-2"

#define VARNICK_TNEQ11	"Extra stress non-equ. part 1-1"
#define VARNICK_TNEQ22	"Extra stress non-equ. part 2-2"
#define VARNICK_TNEQ33	"Extra stress non-equ. part 3-3"
#define VARNICK_TNEQ12	"Extra stress non-equ. part 1-2"
#define VARNICK_TNEQ13	"Extra stress non-equ. part 1-3"
#define VARNICK_TNEQ21	"Extra stress non-equ. part 2-1"
#define VARNICK_TNEQ23	"Extra stress non-equ. part 2-3"
#define VARNICK_TNEQ31	"Extra stress non-equ. part 3-1"
#define VARNICK_TNEQ32	"Extra stress non-equ. part 3-2"


#define VARNICK_TNEQFIB11	"Extra stress non-equ. part 1-1fib"
#define VARNICK_TNEQFIB22	"Extra stress non-equ. part 2-2fib"
#define VARNICK_TNEQFIB33	"Extra stress non-equ. part 3-3fib"
#define VARNICK_TNEQFIB12	"Extra stress non-equ. part 1-2fib"
#define VARNICK_TNEQFIB13	"Extra stress non-equ. part 1-3fib"
#define VARNICK_TNEQFIB21	"Extra stress non-equ. part 2-1fib"
#define VARNICK_TNEQFIB23	"Extra stress non-equ. part 2-3fib"
#define VARNICK_TNEQFIB31	"Extra stress non-equ. part 3-1fib"
#define VARNICK_TNEQFIB32	"Extra stress non-equ. part 3-2fib"



#define VARNICK_E11  "Green Lagrange Strain part 1-1"
#define VARNICK_E22  "Green Lagrange Strain part 2-2"
#define VARNICK_E33  "Green Lagrange Strain part 3-3"
#define VARNICK_E12  "Green Lagrange Strain part 1-2"
#define VARNICK_E13  "Green Lagrange Strain part 1-3"
#define VARNICK_E21  "Green Lagrange Strain part 2-1"
#define VARNICK_E23  "Green Lagrange Strain part 2-3"
#define VARNICK_E31  "Green Lagrange Strain part 3-1"
#define VARNICK_E32  "Green Lagrange Strain part 3-2"

#define VARNICK_LAMX    "Principle stretch in X direction"
#define VARNICK_LAMY    "Principle stretch in X direction"
#define VARNICK_LAMZ    "Principle stretch in X direction"

#define VARNICK_SIG11	"Total stress 1-1"
#define VARNICK_SIG22	"Total stress 2-2"
#define VARNICK_SIG33	"Total stress 3-3"
#define VARNICK_SIGX3	"Total stress 3-3 time X-Coord."
#define VARNICK_SIGY3	"Total stress 3-3 time Y-Coord."
#define VARNICK_SIG12	"Total stress 1-2"
#define VARNICK_SIG13	"Total stress 1-3"
#define VARNICK_SIG21	"Total stress 2-1"
#define VARNICK_SIG23	"Total stress 2-3"
#define VARNICK_SIG31	"Total stress 3-1"
#define VARNICK_SIG32	"Total stress 3-2"
#define VARNICK_M_T	"Torsionmoment for torsion exp."

#define VARNICK_SIGRR	"Total stress r-r"

#define VARNICK_KAP11	"Total curvature 1-1"
#define VARNICK_KAP22	"Total curvature 2-2"
#define VARNICK_KAP33	"Total curvature 3-3"
#define VARNICK_KAP12	"Total curvature 1-2"
#define VARNICK_KAP13	"Total curvature 1-3"
#define VARNICK_KAP21	"Total curvature 2-1"
#define VARNICK_KAP23	"Total curvature 2-3"
#define VARNICK_KAP31	"Total curvature 3-1"
#define VARNICK_KAP32	"Total curvature 3-2"

#define VARNICK_KEL11	"Elast. curvature 1-1"
#define VARNICK_KEL22	"Elast. curvature 2-2"
#define VARNICK_KEL33	"Elast. curvature 3-3"
#define VARNICK_KEL12	"Elast. curvature 1-2"
#define VARNICK_KEL13	"Elast. curvature 1-3"
#define VARNICK_KEL21	"Elast. curvature 2-1"
#define VARNICK_KEL23	"Elast. curvature 2-3"
#define VARNICK_KEL31	"Elast. curvature 3-1"
#define VARNICK_KEL32	"Elast. curvature 3-2"

#define VARNICK_MSP11	"Couple stress 1-1"
#define VARNICK_MSP22	"Couple stress 2-2"
#define VARNICK_MSP33	"Couple stress 3-3"
#define VARNICK_MSP12	"Couple stress 1-2"
#define VARNICK_MSP13	"Couple stress 1-3"
#define VARNICK_MSP21	"Couple stress 2-1"
#define VARNICK_MSP23	"Couple stress 2-3"
#define VARNICK_MSP31	"Couple stress 3-1"
#define VARNICK_MSP32	"Couple stress 3-2"

#define VARNICK_PLAST	"Current plastic zone"

#define VARNICK_BLUB     "BLUB"                              /* plasti hardening Okan */
#define VARNICK_GAMMA_ST "Verfestigungsparameter"
#define VARNICK_BETA_ST  "Verfestigungsparameter"
#define VARNICK_EPSST    "Verfestigungsparameter"

#define VARNICK_EPST	"Verfestigungsparameter"
#define VARNICK_DELT	"Verfestigungsparameter"
#define VARNICK_BETAT	"Verfestigungsparameter"
#define VARNICK_GAMMAT	"Verfestigungsparameter"                  /* END: plasti hardening Okan */

#define VARNICK_ESTIM	"Error indicator"
#define VARNICK_SIZEF	"Size indicator"

#define VARNICK_EPL11	"Plastic strain 1-1"
#define VARNICK_EPL22	"Plastic strain 2-2"
#define VARNICK_EPL33	"Plastic strain 3-3"
#define VARNICK_EPL12	"Plastic strain 1-2"
#define VARNICK_EPL13	"Plastic strain 1-3"
#define VARNICK_EPL21	"Plastic strain 2-1"
#define VARNICK_EPL23	"Plastic strain 2-3"
#define VARNICK_EPL31	"Plastic strain 3-1"
#define VARNICK_EPL32	"Plastic strain 3-2"

#define VARNICK_KPL11	"Plastic curvature 1-1"
#define VARNICK_KPL22	"Plastic curvature 2-2"
#define VARNICK_KPL33	"Plastic curvature 3-3"
#define VARNICK_KPL12	"Plastic curvature 1-2"
#define VARNICK_KPL13	"Plastic curvature 1-3"
#define VARNICK_KPL21	"Plastic curvature 2-1"
#define VARNICK_KPL23	"Plastic curvature 2-3"
#define VARNICK_KPL31	"Plastic curvature 3-1"
#define VARNICK_KPL32	"Plastic curvature 3-2"

#define VARNICK_LAMPL	"Plastic multiplier"

#define VARNICK_EPSH     "Isotropische Verfestigung Param."         /* plasti hardening Okan */
#define VARNICK_DELTAH   "Isotropische Verfestigung Param."
#define VARNICK_BETAH    "Isotropische Verfestigung Param."
#define VARNICK_GAMMAH   "Isotropische Verfestigung Param."         /* END: plasti hardening Okan */


#define VARNICK_SPL	"Plastic arclength"
#define VARNICK_DISPL	"Plastic dissipation"
#define VARNICK_WRKPL	"Plastic work"

#define VARNICK_WRKEL	"Elastic work"

/*NEW*/
#define VARNICK_GRAD_OP1	"GRADIENT OF ORDER PARAMETER 1"
#define VARNICK_GRAD_OP2	"GRADIENT OF ORDER PARAMETER 2"
#define VARNICK_GRAD_OP3	"GRADIENT OF ORDER PARAMETER 3"
#define VARNICK_DOT_OP		"TIME DERIVATIVE OF ORDER PARAMETER"
#define VARNICK_N_S			"POROSITY"
#define VARNICK_MAX			"MAXIMUM OF ELASCTIC ENERGY"
#define VARNICK_MAX_ENER		"MAXIMUM OF ELASCTIC ENERGY"
#define VARNICK_MAX_OP			"MAXIMUM OF ORDER PARAMETER"

/*NEW*/
/*_ Erkl"arung interner Variablen, erweiterung A.W. dreiphasen _____________*/

#define VARNICK_NS	"volume fraction skeleton"
#define VARNICK_NB	"volume fraction blood"
#define VARNICK_SB	"saturation blood"
#define VARNICK_NI	"volume fraction inter"
#define VARNICK_WB1     "filter velocity blood 1"
#define VARNICK_WB2     "filter velocity blood 2"
#define VARNICK_WB3     "filter velocity blood 3"
#define VARNICK_WFB1	"Seepage velocity blood 1"
#define VARNICK_WFB2	"Seepage velocity blood 2"
#define VARNICK_WFB3	"Seepage velocity blood 3"
#define VARNICK_WI1     "filter velocity inter 1"
#define VARNICK_WI2     "filter velocity inter 2"
#define VARNICK_WI3     "filter velocity inter 3"
#define VARNICK_WFI1	"Seepage velocity inter 1"
#define VARNICK_WFI2	"Seepage velocity inter 2"
#define VARNICK_WFI3	"Seepage velocity inter 3"
#define VARNICK_WD1	"Seepage velocity drug 1"
#define VARNICK_WD2	"Seepage velocity drug 2"
#define VARNICK_WD3	"Seepage velocity drug 3"
#define VARNICK_PD	"pressure difference fluid phases"

/*_ interne Variablen am GP, erweiterung A.W.  ______________________________*/

#define VARNICK_D11	"diffusion coefficient at GP D11"	
#define VARNICK_D22	"diffusion coefficient at GP D22"      
#define VARNICK_D33	"diffusion coefficient at GP D33"      

#define VARNICK_D12	"diffusion coefficient at GP D12"
#define VARNICK_D13	"diffusion coefficient at GP D13"      
#define VARNICK_D23	"diffusion coefficient at GP D23"  

#define VARNICK_KI11	"blood perfusions coefficient at GP KI11"	
#define VARNICK_KI22	"blood perfusions coefficient at GP KI22"      
#define VARNICK_KI33	"blood perfusions coefficient at GP KI33"    

#define VARNICK_FIB1	"fibre direction at GP 1"
#define VARNICK_FIB2 	"fibre direction at GP 2"      
#define VARNICK_FIB3 	"fibre direction at GP 3"        
#define VARNICK_DMAX 	"max perfusion capacity"
  
#define VARNICK_KB11	"blood perfusions coefficient at GP KB11"	
#define VARNICK_KB22	"blood perfusions coefficient at GP KB22"      
#define VARNICK_KB33	"blood perfusions coefficient at GP KB33"   

/*_ Erklaerungen von interne Variablen, Erweiterungen A.S. drei Phasen ________*/

#define VARNICK_SEFF_L		 "Effective liquid saturation"
#define VARNICK_SL_EFF		 "Effective liquid saturation"
#define VARNICK_SL			 "Liquid saturation"
#define VARNICK_PC			 "Capillary pressure"
#define VARNICK_PGR			 "Effective gas pressure"
#define VARNICK_PLR			 "Effective liquid pressure"
#define VARNICK_PFR			 "Effective pore pressure"
#define VARNICK_N_L			 "Volume fraction liquid"
#define VARNICK_N_G			 "Volume fraction gas"
#define VARNICK_DUMMY		 "Dummy variable"
#define VARNICK_TIME		 "Time variable"
#define VARNICK_MU_S		 "Lame constant mu"
#define VARNICK_LAMBDA_S	 "Lame constant lambda"
#define VARNICK_KM_S		 "Bulk modulus K"

#endif	/* ENGLISH */

#endif	/* PHYNAMES_H */

/*______________________________ End of File ________________________________*/
