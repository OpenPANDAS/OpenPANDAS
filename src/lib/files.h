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
 *	Module:		Files
 *	Description:	This is the header file for files.c.
 *
 *	File name:	$RCSfile: files.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/files.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.2 $ ($State: Exp $)
 *	Date:		$Date: 2000/11/08 10:19:51 $
 *
 *---------------------------------------------------------------------------*
 * $Log: files.h,v $
 * Revision 4.3  2002/01/12 13:06:22  ammann
 * Neuer Befehl writetec fuer Tecplot-Ausgabe + neue Funktion FileWriteTec
 *
 * Revision 4.2  2000/11/08 10:19:51  ammann
 * Erweiterung des Befehls ugwrite auf 3d
 *
 * Revision 4.1  2000/10/10 14:23:32  ammann
 * Neuer Befehl "ugwrite", der FE-Netz im UG-Format (name.mesh, name.bnd)
 * rausschreibt
 *
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.8  1999/12/21 20:18:52  markert
 * Ausgabe von internen Variablen im ISVAS-Format
 *
 * Revision 3.7  1999/02/19 16:57:55  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.6  1998/09/14 13:51:17  ellsiepe
 * Warnungen von GCC bearbeitet
 *
 * Revision 3.5  1998/07/03 18:57:55  ellsiepe
 * Bug-Fix: Falsche Deklaration von FileReadParamNew
 *
 * Revision 3.4  1998/07/03 18:45:45  ellsiepe
 * Prototypes fuer FileReadParamOld/-New
 *
 * Revision 3.3  1998/02/23 15:47:15  eipper
 * Oberflaechenelemente fuer Randbedingungen in 3d lesen
 *
 * Revision 3.2  1998/02/17 09:47:26  ellsiepe
 * Neue Funktionen FileSaveBool/FileLoadBool fuer effiziente Boolean-Speicherung
 *
 * Revision 3.1  1997/10/06 16:16:04  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/23 14:08:42  ellsiepe
 * Neues Datenformat MTV: Netz-Ausgabe fuer PlotMTV (z.B. 3D-Plots ueber Netz)
 *
 * Revision 3.0  1997/08/27 16:51:47  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/06/19  11:41:02  ellsiepe
 * Umfangreiche Aenderungen von Schreib-/Lese-Operationen
 * (jetzt kann jeder Datei-Typ gelesen und geschrieben werden)
 *
 * Revision 2.1  1997/05/10  16:32:58  ellsiepe
 * FileReadMatSets bekommt die erwartete Anzahl Materialparameter
 * (zu Pruefzwecken gegen "stupid user errors" ...)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.14  1997/04/01  16:04:48	ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.13  1997/02/19  10:13:43	ellsiepe
 * Neue Funktion FileWriteElMat zum schreiben der Element-Material-Zuordnung
 *
 * Revision 1.12  1997/01/21  17:16:10	ellsiepe
 * Neuer Datei-Typ FT_ElemMat (ELEMMAT) zur Element->Material Zuordnung
 *
 * Revision 1.11  1997/01/21  16:23:38	ellsiepe
 * Neue Funktion FileReadMatSets zum Einlesen mehrerer Materialparameter-Saetze
 *
 * Revision 1.10  1996/07/30  17:03:27	ellsiepe
 * Kommentare / TABs
 * Datei-Typ FT_VarDef entfaellt, ersetzt durch FT_VarUse
 *
 * Revision 1.9  1996/06/17  09:52:00  ellsiepe
 * Neue Funktion FileWriteMesh zur Ausgabe eines 2d-Netzes
 * in GNUPLOT- oder XFIG-Format
 *
 * Revision 1.8  1996/05/13  17:54:45  ellsiepe
 * Neuer Datei-Typ GEOMETRY fuer Beschreibung der Randgeometrie
 *
 * Revision 1.7  1996/04/25  07:46:54  ellsiepe
 * Anfuegen an Dateien mit FileOpenAppend
 * Parameter 'append' bei FileWriteScalar und FileWriteVector
 *
 * Revision 1.6  1996/04/09  16:32:11  ellsiepe
 * Neuer Dateityp FT_Material; neue Funktion FileReadMaterial
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/06  13:31:50  ellsiepe
 * Neue Funktionen zum Speichern und Laden von Daten (FileSaveXXX, FileLoadXXX)
 *
 * Revision 1.3  1996/02/15  21:32:23  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
 * Revision 1.2  1995/10/28  18:47:51  ellsiepe
 * erste funktionierende Version
 *
 * Revision 1.1  1995/06/14  16:34:00  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef FILES_H						/* include only once */
#define FILES_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "basis.h"
#include <stdio.h>

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*------------- Kompressionsarten -------------------------------------------*/

typedef enum
{
  FC_None,
  FC_Compress,				/* benutze 'compress'		     */
  FC_Gnuzip,				/* benutze 'gzip'		     */
  FC_Max

} TFileCompress;

/*------------- Typen von Dateien -------------------------------------------*/

typedef enum
{
  FT_None,
  FT_Problem,				/* Problem-Beschreibung		     */
  FT_Shape,				/* Ansatz-Funktionen		     */
  FT_Geometry,				/* Rand-Geometrie		     */
  FT_Node,				/* Knoten			     */
  FT_Element,				/* Elemente			     */
  FT_Edge,				/* Kanten/Randstueck-Nummern	     */
  FT_Surf,				/* Oberflaechen			     */
  FT_Boundary,				/* Knoten-Randwerte		     */
  FT_VarUse,				/* Benutzte interne Variablen	     */
  FT_Material,				/* Materialparameter		     */
  FT_ElemMat,				/* Element->Material Zuordnung	     */
  FT_Max

} TFileType;

/*------------- Fehlercodes -------------------------------------------------*/

typedef enum
{
  FE_None = 0,

  FE_FileNoRead,			/* Datei nicht lesbar		     */
  FE_FileNoOver,			/* Datei existiert schon	     */
  FE_FileNoWrite,			/* Datei nicht schreibbar	     */
  FE_FileNoAppend,			/* Datei nicht erweiterbar	     */

  FE_Max

} TFileError;

/*------------- Ausgabe-Format bei FileWriteMesh ----------------------------*/

typedef enum
{
  FF_None,
  FF_Gnuplot,				/* GNUPLOT-Format		     */
  FF_Xfig,				/* XFig   -Format		     */
  FF_MTV,				/* MTV	  -Format		     */
  FF_Max

} TFileFormat;

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread TFileError	fileErrorCode_;
extern	__thread char	       *fileErrorText_[];
extern	__thread char		fileErrorName_[MAX_FILENAME];
extern	__thread TFileCompress	fileCompress_;
extern	__thread TBool		fileOverwrite_;

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

EXTERN( FILE*,		FileOpenRead,	       (char	       *name,
						TBool	       *pipe));

EXTERN( FILE*,		FileOpenWrite,	       (char	       *name,
						TBool	       *pipe));

EXTERN( FILE*,		FileOpenAppend,        (char	       *name,
						TBool	       *pipe));

EXTERN( void,		FileClose,	       (FILE	       *file,
						TBool		pipe));

EXTERN( TBool,		FileSaveValue,	       (FILE	       *file,
						TValue	       *d,
						TCount		n,
						TBool		binary));

#define			FileSaveCount(file, c, n, binary) \
			FileSaveIndex(file, (PIndex)c, n, binary)

EXTERN( TBool,		FileSaveIndex,	       (FILE	       *file,
						TIndex	       *i,
						TCount		n,
						TBool		binary));

EXTERN( TBool,		FileSaveBytes,	       (FILE	       *file,
						void	       *p,
						TCount		n,
						TBool		binary));

EXTERN( TBool,		FileSaveBool,	       (FILE	       *file,
						TBool	       *b,
						TCount		n,
						TBool		binary));

EXTERN( TBool,		FileSaveString,        (FILE	       *file,
						char	       *s,
						TCount		n,
						TBool		binary));

EXTERN( TBool,		FileLoadValue,	       (FILE	       *file,
						TValue	       *d,
						TCount		n,
						TBool		binary));

#define			FileLoadCount(file, c, n, binary) \
			FileLoadIndex(file, (PIndex)c, n, binary)

EXTERN( TBool,		FileLoadIndex,	       (FILE	       *file,
						TIndex	       *i,
						TCount		n,
						TBool		binary));

EXTERN( TBool,		FileLoadBytes,	       (FILE	       *file,
						void	       *p,
						TCount		n,
						TBool		binary));

EXTERN( TBool,		FileLoadBool,	       (FILE	       *file,
						TBool	       *b,
						TCount		n,
						TBool		binary));

EXTERN( TBool,		FileLoadString,        (FILE	       *file,
						char	       *s,
						TCount		n,
						TBool		binary));

EXTERN( TFileType,	FileType,	       (char	       *name));

EXTERN( TBool,		FileRead,	       (char	       *name,
						TCount		num));

EXTERN( TBool,		FileReadParamOld,      (FILE	       *file,
						char	       *token,
						TCount		expect));
EXTERN( TBool,		FileReadParamNew,      (FILE	       *file,
						char	       *filename,
						char	       *physname));

EXTERN( TCount,		FileWriteProblem,      (char	       *name,
						char	       *nick,
						TValue		time));
EXTERN( TCount,		FileWriteScaNod,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						TIndex		dof));
EXTERN( TCount,		FileWriteVecNod,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						TIndex		dof1,
						TIndex		dof2
#if	(DIM==3)
					       ,TIndex		dof3
#endif
								    ));
EXTERN( TCount,		FileWriteShape,        (char	       *name,
						char	       *nick,
						TValue		time));
EXTERN( TCount,		FileWriteNodes,        (char	       *name,
						char	       *nick,
						TValue		time));
EXTERN( TCount,		FileWriteElems,        (char	       *name,
						char	       *nick,
						TValue		time));
EXTERN( TCount,		FileWriteElMat,        (char	       *name,
						char	       *nick,
						TValue		time));
EXTERN( TCount,		FileWriteBound,        (char	       *name,
						char	       *nick,
						TValue		time));
#if	(DIM==2)
EXTERN( TCount,		FileWriteBGeom,        (char	       *name,
						char	       *nick,
						TValue		time));
EXTERN( TCount,		FileWriteEdges,        (char	       *name,
						char	       *nick,
						TValue		time));
#endif
#if	(DIM==3)
EXTERN( TCount,		FileWriteSurfs,        (char	       *name,
						char	       *nick,
						TValue		time));
#endif
EXTERN( TCount,		FileWriteParam,        (char	       *name,
						char	       *nick,
						TValue		time));
EXTERN( TCount,		FileWriteIvars,        (char	       *name,
						char	       *nick,
						TValue		time));
EXTERN( TCount,		FileWriteScalar,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						TIndex		dof));
#if	(DIM==2)
EXTERN( TCount,		FileWriteVector,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						TIndex		dof1,
						TIndex		dof2));
#elif	(DIM==3)
EXTERN( TCount,		FileWriteVector,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						TIndex		dof1,
						TIndex		dof2,
						TIndex		dof3));
#endif	/* DIM=3 */

EXTERN( TCount,		FileWriteNGSca,        (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						TIndex		dof));
#if	(DIM==2)
EXTERN( TCount,		FileWriteNGVec,        (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						TIndex		dof1,
						TIndex		dof2));
#elif	(DIM==3)
EXTERN( TCount,		FileWriteNGVec,        (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						TIndex		dof1,
						TIndex		dof2,
						TIndex		dof3));
#endif	/* DIM=3 */

EXTERN( TCount,		FileWriteIsvSca,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						char	       *varid));

#if	(DIM==2)
EXTERN( TCount,		FileWriteIsvVec,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						char	       *varid1,
						char	       *varid2));
#elif	(DIM==3)
EXTERN( TCount,		FileWriteIsvVec,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						char	       *varid1,
						char	       *varid2,
						char	       *varid3));
#endif	/* DIM==3 */

EXTERN( TCount,		FileWriteScaVar,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						char	       *varid));

#if	(DIM==2)
EXTERN( TCount,		FileWriteVecVar,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						char	       *varid1,
						char	       *varid2));
#elif	(DIM==3)
EXTERN( TCount,		FileWriteVecVar,       (char	       *name,
						char	       *nick,
						TBool		append,
						TValue		time,
						char	       *varid1,
						char	       *varid2,
						char	       *varid3));
#endif	/* DIM=3 */

#if	(DIM==2)
EXTERN( TCount,		FileWriteMesh,	       (char	       *name,
						char	       *id,
						TFileFormat	format));
#endif	/* DIM=2 */

EXTERN( TBool,		FileWriteUGMesh,       (char	       *name));

EXTERN( TBool,		FileWriteUGBnd,        (char	       *name));

EXTERN( TBool,		FileWriteTec,	       (char	       *name,
						TBool	    	quadtec));

EXTERN( TBool,		FileWriteUvars,	       (char	       *name));

EXTERN( TCount,		FileSkipComment,       (FILE	       *file));

EXTERN( TBool,		FileWritePrincipleStress,(char	       *name,
						TValue		tension));

EXTERN( TBool,		FileReadHeader,        (FILE	       *file,
						TFileType      *type,
						TCount	       *count,
						char	       *name,
						TCount	       *dim,
						TValue	       *time));

EXTERN( TBool,		FileReadOption,        (FILE	       *file,
						char	       *format,
						void	       *option));

						
#endif	/* FILES_H */

/*______________________________ End of File ________________________________*/
