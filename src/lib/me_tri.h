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
 *	Module:		TRIANGLE
 *	Description:	This is the header file for me_tri.c.
 *
 *	File name:	$RCSfile: me_tri.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_tri.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_tri.h,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/02/19 16:58:22  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/12/01 19:27:38  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.1  1998/08/12 08:40:42  ellsiepe
 * Martin Ammann: Adaptivitaet mit Wiedervernetzung - ALPHA RELEASE -
 *
 * Revision 3.0  1997/08/27 16:51:57  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 1.1  1997/06/18  08:01:09  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef ME_TRI_H					/* include only once */
#define ME_TRI_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "basis.h"
#include "boundary.h"
#include "mesh.h"
#include "phys.h"

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( TBool,		TrianglePolyFile,      (PBoundary	boundary,
						char	       *filename));

EXTERN( TBool,		TriangleGenerate,      (PBoundary	boundary,
						char	       *basename,
						TIndex		reflevel,
						TShapeType	defshape,
						char	       *options));

EXTERN( TBool,		TriangleReadNodes,     (PBoundary	boundary,
						char	       *basename,
						TIndex		reflevel));

EXTERN( TBool,		TriangleReadElems,     (PBoundary	boundary,
						char	       *basename,
						TIndex		reflevel,
						TShapeType	defshape,
						TPhysType	defphys));

EXTERN( TBool,		TriangleReadEdges,     (PBoundary	boundary,
						char	       *basename,
						TIndex		reflevel));

EXTERN( PMesh,		TriangleMeshGen,       (PBoundary	boundary,
						char	       *basename,
						char	       *options,
						TIndex		reflevel));

#endif	/* ME_TRI_H */

/*______________________________ End of File ________________________________*/
