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
 *	Module:		MeshNVB
 *	Description:	This is the header file for me_nvb.c.
 *
 *	File name:	$RCSfile: me_nvb.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_nvb.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_nvb.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/02/19 16:58:16  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.3  1998/12/01 19:27:35  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.2  1998/02/27 14:16:37  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.1  1997/10/06 16:16:07  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:29:23  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Ortsadaptivitaet: Speicherloecher entfernt
 * Speicherstatistik: Verwendung von MemENTER/MemLEAVE
 *
 * Revision 3.0  1997/08/27 16:51:52  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/04/22  10:56:17  ellsiepe
 * Gesamte Datei nur bei DIM==2 benutzen
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.2  1997/04/01  15:09:22  ellsiepe
 * Vergroebern: Dreieck richtig ausklinken (Funktion UnsectTriangle)
 *
 * Revision 1.1  1997/02/28  14:52:08  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#if	(DIM==2)

#ifndef ME_NVB_H					/* include only once */
#define ME_NVB_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "mesh.h"

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,		BisectDone,	       (void));

EXTERN( TBool,		BisectSave,	       (FILE	       *f,
						PMesh		mesh,
						TBool		binary));
EXTERN( TBool,		BisectLoad,	       (FILE	       *f,
						PMesh		mesh,
						TBool		binary));

EXTERN( TBool,		ObjectSaveRef,	       (FILE	       *f,
						PObject		object,
						TBool		binary));

EXTERN( TBool,		ObjectLoadRef,	       (FILE	       *f,
						PIndex		objidx,
						TBool		binary));

EXTERN( void,		BisectEdge,	       (PEdge		edge));
EXTERN( void,		UnsectEdge,	       (PEdge		edge));
EXTERN( PElem,		BisectTriangle,        (PElem		elem1));
EXTERN( PElem,		UnsectTriangle,        (PElem		elem11));
EXTERN( TBool,		BisectAdapt,	       (PMesh		mesh));

#endif	/* ME_NVB_H */

#endif	/* DIM==2 */

/*______________________________ End of File ________________________________*/
