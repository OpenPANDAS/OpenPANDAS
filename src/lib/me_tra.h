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
 *	Module:		Transfer Operators
 *	Description:	This is the header file for me_tra.c.
 *
 *	File name:	$RCSfile: me_tra.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_tra.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_tra.h,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.9  1999/02/19 19:14:56  ellsiepe
 * Anpassungen, damit PANDAS 3D wieder laeuft
 *
 * Revision 3.8  1999/02/19 16:58:21  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.7  1999/02/16 20:59:10  ellsiepe
 * - Vereinheitlichung der Namensgebung bei externen Funktionen
 * - Ueberarbeitung einiger Funktionen
 *
 * Revision 3.6  1999/02/02 09:57:52  ammann
 * - Erweiterung der Elementsuchroutine TransElemFind (nur fuer 2D) auf
 *   Plate4 und Plate8.
 * - Neue Funktionen in mathutil zur Bestimmung der Nullstellen von
 *   (beliebigen) Polynomen.
 *
 * Revision 3.5  1998/12/07 13:04:49  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.4  1998/12/01 19:27:37  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.3  1998/09/07 13:19:16  ellsiepe
 * Updates wegen 3-d Kompatibilitaet
 *
 * Revision 3.2  1998/08/12 08:38:42  ellsiepe
 * Martin Ammann: Adaptivitaet mit Wiedervernetzung - ALPHA RELEASE -
 *
 * Revision 3.1  1998/03/24 08:42:21  ellsiepe
 * Funktion TransElemFind auch in 3D (fuer Vis3)
 *
 * Revision 3.0  1997/08/27 16:51:57  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/05/14  16:09:46  ellsiepe
 * Funktionen TransHists[Calc|Eval]LS zum Transfer von History-Variablen
 *
 * Revision 2.2  1997/04/21  20:33:52  ellsiepe
 * Neue Funktionen TransCalcLS/TransEvalLS fuer Least Squares Fitting
 *
 * Revision 2.1  1997/04/15  09:26:55  ellsiepe
 * Korrekturen fuer 3D
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.1  1997/04/03  09:46:38  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef ME_TRA_H					/* include only once */
#define ME_TRA_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "mesh.h"
#if	(DIM==2)
#include "me_qua.h"
#endif

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( TBool,		TransGeomInvert,       (PElem		elem,
						TCoord		global,
						TCoord		local,
						PElem	       *hint));

#if	(DIM==3)
EXTERN( PElem,		TransElemFind,	       (PElem		hint,
						TCoord		global,
						TCoord		local));
#endif	/* DIM==3 */

#if	(DIM==2)

EXTERN( PElem,		TransElemFindOld,      (PElem		hint,
						TCoord		global,
						TCoord		local));

EXTERN( TBool,		TransNearestEdge,      (PMesh		mesh,
						TCoord		point,
						TCoord		edgePoint,
						PElem	       *elem));

EXTERN( TBool,		TransElemCheck,        (PElem		elem,
						TCoord		global,
						TCoord		local));

EXTERN( PElem,		TransElemFind,	       (TCoord		global,
						TBool		cut,
						PQuadTree	tree,
						TCoord		local));

EXTERN( TBool,		TransferNode,	       (PElem	       *hint,
						PNode		node));

EXTERN( TBool,		TransferNodes,	       (PMesh		mesh1,
						PMesh		mesh2));

#endif	/* DIM==2 */

EXTERN( TBool,		TransCalcLS,	       (TCount		points,
						TCoord		point[],
						PMatrix		B,
						TIndex		deg,
						TCoord		min,
						TCoord		max,
						TCount	       *ord));

EXTERN( TBool,		TransPatchCalcLS,      (TCount		elems,
						PElem		elem[],
						TCount		vars,
						char	       *varid[],
						PMatrix        *B,
						TCoord		min,
						TCoord		max,
						TCount	       *ord));

EXTERN( TBool,		TransEvalLS,	       (PMatrix		B,
						TCoord		min,
						TCoord		max,
						TIndex		ord,
						TCoord		pos,
						TValue		val[]));

EXTERN( TBool,		TransHistsCalcLS,      (TCount		elems,
						PElem		elem[],
						PMatrix        *B,
						TCoord		min,
						TCoord		max,
						TCount	       *ord));

EXTERN( TBool,		TransHistsEvalLS,      (PElem		elem,
						PMatrix		B,
						TCoord		min,
						TCoord		max,
						TIndex		ord));

#endif	/* ME_TRA_H */

/*______________________________ End of File ________________________________*/
