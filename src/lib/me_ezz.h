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
 *	Module:		MeshEstimZZ
 *	Description:	This is the header file for me_ezz.c.
 *
 *	File name:	$RCSfile: me_ezz.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_ezz.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/11/03 14:51:18 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_ezz.h,v $
 * Revision 4.1  2000/11/03 14:51:18  ammann
 * Neue Auswahlmoeglichkeit bei emeth (OMX); nur der maximale Fehler pro Element
 * wird beruecksichtigt
 *
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.10  1999/12/21 20:21:22  markert
 * Erweiterung von MeshVarOrDofAtNodes auf 3-d
 *
 * Revision 3.9  1999/11/04 10:27:02  ellsiepe
 * ZZ-Fehlerindikator (emeth=ZZ) liefert die Energienorm statt der L2-Norm
 *
 * Revision 3.8  1999/02/19 20:16:02  ellsiepe
 * Kleiner xdiff-Kopierfehler (doppelte Kommentar-Anfangszeile)
 *
 * Revision 3.7  1999/02/19 19:14:55  ellsiepe
 * Anpassungen, damit PANDAS 3D wieder laeuft
 *
 * Revision 3.6  1999/02/19 16:58:14  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.5  1999/01/25 13:17:33  ellsiepe
 * Vollstaendige Ueberarbeitung der Dichtefunktion (MeshEstim) und Routinen
 * fuer die Berechnung der Fehlerindikatoren (MeshEstimZZ / MeshEstimSPR)
 *
 * Revision 3.4  1998/12/01 19:27:34  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.3  1998/08/12 08:50:31  ellsiepe
 * Martin Ammann: Adaptivitaet mit Wiedervernetzung - ALPHA RELEASE -
 *
 * Revision 3.2  1998/02/27 14:16:36  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.1  1997/10/06 16:16:06  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/23 14:20:21  ellsiepe
 * Neue Funktion MeshVarOrDofAtNodes: Werte an FEM-Knoten (auch fuer VIS)
 * Neue Funktion MeshEstimTPM: Fehlerindikator T^S_E / w_F / eps_Sp gewichtet
 *
 * Revision 3.0  1997/08/27 16:51:52  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/26  16:08:05  ellsiepe
 * Neue Funktionen NodeCalcSPR und NodeCalcVar
 * Funktion MeshEstim gibt TBool zurueck (ist Adaption noetig?)
 *
 * Revision 2.1  1997/04/15 09:26:55  ellsiepe
 * Korrekturen fuer 3D
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.1  1997/02/28  14:52:08  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef ME_EZZ_H					/* include only once */
#define ME_EZZ_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "mesh.h"

#if	(DIM==2)		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*------------- Methode der Orts-Fehlerschaetzung ---------------------------*/

typedef enum   _EstimMethod
{
  EM_None,

  EM_ZZ,				/* Zienkiewicz & Zhu (SPR mit SIGxx) */
  EM_SPR,				/* Allgemein SPR je nach PhysEstDef  */
  EM_OMX,				/* siehe SPR, nur max. Fehler zaehlt */

  EM_Max

} TEstimMethod;

/*------------- Methode der Verfeinerung (Dichtefunktion) -------------------*/

typedef enum   _RefineMethod
{
  RM_None,

  RM_ZZ,				/* Zienkiewicz & Zhu		     */
  RM_OB,				/* Onate & Bugeda		     */
  RM_GLP,				/* Gallimard/Ladeveze/Pelle	     */
  RM_FF,				/* "Fixed fraction" Strategie	     */

  RM_Max

} TRefineMethod;

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread char	       *estimName_ [(int) EM_Max];
extern	__thread char	       *refineName_[(int) RM_Max];

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

#endif	/* DIM==2 */		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

EXTERN( TBool,		NodeCalcSPR,	       (PNode		node,
						TIndex		mat,
						TCount		vars,
						char	       *varid[],
						TValue		val[],
						TBool		patch[],
						TCount		count[],
						PVector		vnode[]));

EXTERN( TValue,		NodeCalcVar,	       (PNode		node,
						TIndex		mat,
						char	       *varid));

EXTERN( void,		MeshCalcSPR,	       (PMesh		mesh,
						TCount		vars,
						char	       *varid[],
						PVector		vnode[]));

EXTERN( TIndex,		MeshVarOrDofAtNodes,   (PMesh		mesh,
						char	       *varOrDof,
						PVector        *vnode));

#if	(DIM==2)		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

EXTERN( void,		MeshEstimSPR,	       (PMesh		mesh,
						TBool		energy,
						TCount		vars,
						char	       *varid[],
						PVector        *estim,
						TValue	       *vnorm));

EXTERN( void,		MeshEstimZZ,	       (PMesh		mesh,
						PVector        *estim,
						TValue	       *enorm));

EXTERN( void,		MeshEstimTPM,	       (PMesh		mesh,
						PVector        *estim,
						TValue	       *enorm));

EXTERN( void,		MeshEstimComp,	       (PMesh		mesh,
						TBool		maxval,
						PVector        *estim,
						TValue	       *enorm));

EXTERN( TBool,		MeshEstim,	       (PMesh		mesh));

#endif	/* DIM==2 */		/*>>>>>>>>>>>>>>>>> 2D-Code <<<<<<<<<<<<<<<<<*/

#endif	/* ME_EZZ_H */

/*______________________________ End of File ________________________________*/
