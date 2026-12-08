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
 *	Module:		MatrixCSR
 *	Description:	This is the header file for ma_csr.c.
 *
 *	File name:	$RCSfile: ma_csr.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_csr.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:05 $
 *
 *---------------------------------------------------------------------------*
 * $Log: ma_csr.h,v $
 * Revision 4.0  1999/12/22 11:37:05  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:58:00  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/06/04 15:10:01  ellsiepe
 * Diagonalskalierung als Methode der Matrix-Typen (Aequilibrierung)
 * Alle Zusatz-Daten zur Gleichungsloesung in Datenstruktur TFactorData
 *
 * Revision 3.0  1997/08/27 16:51:49  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/26  15:45:34  ellsiepe
 * Speicherung der Daten fuer die Vorkonditionierung in den CSR-Daten
 * (bisher: statische Variable in Modul Matrix; Fehler bei Adaptivitaet!)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.4  1996/07/30  16:54:47  ellsiepe
 * Kommentare / TABs
 * Neue Matrix-Methoden New/Learn/Alloc statt New/Resize
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  18:59:27  ellsiepe
 * "Taufe"
 *
 * Revision 1.1  1996/02/15  21:31:41  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef MA_SPARSKITCSR_H				/* include only once */
#define MA_SPARSKITCSR_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct _MatrixCSR	*PMatrixCSR;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"

#ifdef	MA_USE_SPARSKIT

#include "sparskit.h"
#include "ma_itr.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Duennbesetzte Matrix (Compressed Sparse Row Format) _________*/

typedef struct _MatrixCSR
{
  integer	n;			/* Dimension der Matrix		     */
  integer	nz;			/* Anzahl der Elemente != 0	     */
  integer	max_nz;			/* Allokierte Elemente		     */
  integer      *ia;			/* Array mit Zeilenanfaengen	     */
  integer      *ja;			/* Array mit Spaltennummern	     */
  doublereal   *a;			/* Array mit Matrixelementen	     */

  integer      *ka;			/* Array mit "Frei"-Anfaengen	     */
  integer	n_ins;			/* Anzahl der Insert-Oper.	     */
  integer	n_rsz;			/* Anzahl der Resize-Oper.	     */
  TBool		comp;			/* Matrix kompaktifiziert?	     */

  TCount       *il;			/* Array mit Zeilenlaengen   (Learn) */
  TIndex      **jl;			/* Array mit Spaltennummern  (Learn) */

  TPrecondData	pre;			/* Daten fuer Vorkonditionierung     */

} TMatrixCSR;

/*===========================================================================*\
 *------------- Global Functions (internal C routines) ----------------------*
\*===========================================================================*/

EXTERN( void,		SparsCSRInit,	(void));

#endif	/* MA_USE_SPARSKIT */

#endif	/* MA_SPARSKITCSR_H */

/*______________________________ End of File ________________________________*/
