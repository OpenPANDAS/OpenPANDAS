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
 *	Module:		Globals
 *	Description:	This is the header file for global.c.
 *
 *	File name:	$RCSfile: global.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/global.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: global.h,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/02/19 17:26:21  ellsiepe
 * - Compiler-Switches (-D...) werden nicht mehr im app/Makefile
 *   sondern in mak/config2.h (2-d) bzw. mak/config3.h (3-d) gesetzt
 * - Object-Files werden je nach Rechner-Architektur getrennt abgelegt
 *   z.B. unter obj2/linux, obj2/irix, obj3/aix usw.
 *
 * Revision 3.2  1999/02/16 20:50:54  ellsiepe
 * Anzahl Runge-Kutta-Stufen (MAX_STAGES) wird hier definiert
 *
 * Revision 3.1  1998/07/10 11:32:12  ellsiepe
 * Einstellung der Default-Sprache (ENGLISH) in global.h
 *
 * Revision 3.0  1997/08/27 16:51:48  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/06/23  17:03:50  ellsiepe
 * Funktionen ValueEqual/ValueEqualRelto zum Vergleich von Gleitkommazahlen
 * Konstanten fuer 0 (ZERO) und 1 (ONE) als Gleitkommazahlen
 * Wurzel der Maschinengenauigkeit als Variable smacheps_
 *
 * Revision 2.2  1997/05/20 09:23:23  ellsiepe
 * Boole'sche Variablen (TBool) als int (wegen Tcl/Tk-Kompatibilitaet)
 *
 * Revision 2.1  1997/05/10  16:02:31  ellsiepe
 * Globale Variable debug_ ist TIndex statt TBool (Debugging-Level)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.17  1997/04/03  13:26:51	ellsiepe
 * Globale Konstanten BIGENDIAN und LITTLEENDIAN
 *
 * Revision 1.16  1997/04/01  15:33:37	ellsiepe
 * Neues Flag IF_DofsUpdate
 *
 * Revision 1.15  1997/04/01  15:06:01	ellsiepe
 * Standard-Funktionen fuer "kleine" Vektoren (Typ TCoord): CoordXXX
 * Funktion ArgMax: Index des groessten Vektor-Elements
 *
 * Revision 1.14  1997/01/18  15:11:02	ellsiepe
 * Neue Datentypen TByte (8 Bit unsigned) und TWord (16 Bit unsigned)
 *
 * Revision 1.13  1996/11/15  20:41:30	ellsiepe
 * Ueberarbeitung der printf/scanf-Formate: Benutze Makros PF_../SF_..
 *
 * Revision 1.12  1996/11/06  18:21:24	ellsiepe
 * Struktur TInfo enthaelt errind/errcnt fuer lokalen RK-Fehlerindikator
 *
 * Revision 1.11  1996/09/25  15:43:05	ellsiepe
 * Explizite Typecasts bei allen Mathe-Funktionen aus math.h
 *
 * Revision 1.10  1996/08/27  09:50:31	ellsiepe
 * FUNCPROTO muss fuer X-Benutzung unter GNU-C den Wert 6 haben
 * Neues Feld 'h' in der Struktur TInfo
 *
 * Revision 1.9  1996/07/30  17:00:16  ellsiepe
 * Kommentare / TABs
 * Neue Struktur "TInfo" zur Uebergabe an alle FCN/JAC- und Element-Routinen
 *
 * Revision 1.8  1996/06/28  19:13:29  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.7  1996/04/30  07:50:18  ellsiepe
 * Globales Debugging-Flag (debug_)
 *
 * Revision 1.6  1996/04/04  09:33:29  ellsiepe
 * TCount ist identisch mit TIndex (beide C-Typ long int)
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  18:59:27  ellsiepe
 * "Taufe"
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

#ifndef GLOBAL_H					/* include only once */
#define GLOBAL_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#if defined (__STDC__) || defined (__GNUC__) || defined (__MYANSI__)

#include <stdarg.h>
#define VA_START(a,b)		va_start(a,b)
#define FUNCPROTO	6
#define ANSI_C

#else	/* __STDC__ */

#include <varargs.h>
#define VA_START(a,b)		va_start(a)
#undef	FUNCPROTO
#undef	ANSI_C

#endif	/* __STDC__ */

#include <sys/param.h>
#include <limits.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <float.h>

/* !!! Die Dimension DIM wird im Makefile als Compiler-Option angegeben  !!! */
#ifndef DIM
#define DIM		2	/* Raumdimension im gesamten Programm	     */
#endif

#include "../mak/config.h"	/* Globale PANDAS-Benutzer-Konfiguration     */

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

/*------------- Sprache -----------------------------------------------------*/

#ifndef GERMAN
#define ENGLISH					/* Default-Sprache: Englisch */
#endif

/*------------- Standards ---------------------------------------------------*/

#ifndef FALSE
#define FALSE		0L		/* "Falsch"  bei Boolean	     */
#define TRUE		1L		/* "Richtig" bei Boolean	     */
#endif

#ifndef MACHEPS
#define MACHEPS		DBL_EPSILON	/* Maschinengenauigkeit		     */
#endif

#ifndef PI
#define PI		M_PI		/* Kreiszahl Pi			     */
#endif

#ifndef SQRT2
#define SQRT2		M_SQRT2		/* Wurzel aus 2			     */
#endif

/*------------- Globale String-Laengen --------------------------------------*/

#define MAX_FILENAME	MAXPATHLEN	/* Laenge Dateinamen		     */
#define MAX_NICKNAME	512		/* Laenge Kurznamen		     */
#define MAX_IDENTIFIER	32		/* Laenge Bezeichner		     */

/*------------- Globale Konstanten ------------------------------------------*/

#define X		0		/* Kartesische Koordinaten-Indizes   */
#define Y		1
#define Z		2

#define RHO		0		/* Polar-Koordinaten-Indizes	     */
#define PHI		1
#define PSI		2

#define MAX_ORDERS	2		/* Anzahl Integrationsordnungen      */
#define MAX_STAGES	7		/* Anzahl Runge-Kutta-Stufen	     */

#define ZERO		0.0		/* 0 in doppelter Genauigkeit	     */
#define ONE		1.0		/* 1 in doppelter Genauigkeit	     */

/*------------- Globale printf-Formate (passend zu Datentypen, s.u.) --------*/

#ifndef PF_I
#define PF_I	"%4d "			/* TIndex			     */
#define PF_C	"%4d "			/* TCount			     */
#define PF_V	"%+14.7E "		/* TValue			     */
#define PF_B	"%.7G"			/* TValue (BOUNDARY-Datei)	     */
#define PF_G	"%14.7G"		/* TValue (GNUPLOT-Datei)	     */
#endif

/*------------- Globale scanf-Formate (passend zu Datentypen, s.u.) ---------*/

#ifndef SF_I
#define SF_I	"%d"			/* TIndex			     */
#define SF_C	"%d"			/* TCount			     */
#define SF_V	"%lf"			/* TValue			     */
#endif

/*------------- Ordnung der Bytes in einem long: 4321 oder 1234 -------------*/

#ifdef	linux

#define BIGENDIAN
#undef	LITTLEENDIAN

#else	/* !linux */

#undef	BIGENDIAN
#define LITTLEENDIAN

#endif	/* !linux */

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*------------- Typecasts fuer mathematische Funktionen ---------------------*/

#define POW(x,y)	pow((double)(x),(double)(y))
#define EXP(x)		exp((double)(x))
#define LOG(x)		log((double)(x))
#define SQR(x)		((double)(x) * (double)(x))
#define SQRT(x)		sqrt((double)(x))
#define CBRT(x)		cbrt((double)(x))
#define FABS(x)		fabs((double)(x))
#define SIN(x)		sin((double)(x))
#define COS(x)		cos((double)(x))
#define TAN(x)		tan((double)(x))
#define ASIN(x)		asin((double)(x))
#define ACOS(x)		acos((double)(x))
#define ATAN(x)		atan((double)(x))

/*------------- Wert kleiner Maschinengenauigkeit? -> SCREW YOU! ------------*/

#ifdef NITPICK
#define SCREWU(a)	a
#else	/* NITPICK */
#define SCREWU(a)	((FABS(a))<(MACHEPS)?(0.0):(a))
#endif	/* NITPICK */

/*------------- Einfache Operationen ----------------------------------------*/

#ifndef MIN
#define MIN(_a,_b)	(((_a)<(_b))?(_a):(_b))
#endif					/* Minimum der Zahlen _a,_b	     */

#ifndef MAX
#define MAX(_a,_b)	(((_a)<(_b))?(_b):(_a))
#endif					/* Maximum der Zahlen _a,_b	     */

#define SIGN(_a)	((_a)<ZERO?-ONE:ONE)

#define SUM(_X,_I,_FROM,_TO,_ADD)    \
  for (_X=0, _I=_FROM; _I<_TO; _I++) \
    _X += _ADD				/* Summe x=sum_{i=f}^t a_i	     */

/*------------- Prototype-Macros --------------------------------------------*/

#if defined (__STDC__) || defined (__GNUC__) || defined (__MYANSI__)

#define EXTERN(type,func,args)	extern type func args
#define STATIC(type,func,args)	static type func args

#else	/* __STDC__ */

#define EXTERN(type,func,args)	extern type func ()
#define STATIC(type,func,args)	static type func ()

#endif	/* __STDC__ */

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*_____________ Basis-Typen _________________________________________________*/

#ifdef	BOOL_AS_CHAR
  #ifdef  lclint
  typedef char		bool;		/* ANSI-C Typ fuer LCLint	     */
  typedef bool		TBool;		/* Boole'sche Variable		     */
  #else
  typedef char		TBool;		/* Boole'sche Variable		     */
  #endif
#else
  typedef int		TBool;		/* Boole'sche Variable		     */
#endif
typedef unsigned char	TByte;		/* Byte   ( 8 Bit)		     */
typedef unsigned short	TWord;		/* Word   (16 Bit)		     */
typedef int		TIndex;		/* Index  (32 Bit)		     */
typedef int		TCount;		/* Anzahl (32 Bit)		     */
typedef double		TValue;		/* Skalar (64 Bit)		     */
typedef TValue		TCoord[DIM];	/* Koordinate bzw. Vektor	     */

typedef void		*Pointer;	/* Zeiger auf irgend was	     */
typedef char		*PChar;		/* Zeiger auf Zeichen		     */
typedef TBool		*PBool;		/* Zeiger auf Boole'sche Var.	     */
typedef TByte		*PByte;		/* Zeiger auf Byte		     */
typedef TWord		*PWord;		/* Zeiger auf Word		     */
typedef TIndex		*PIndex;	/* Zeiger auf Index		     */
typedef TCount		*PCount;	/* Zeiger auf Anzahl		     */
typedef TValue		*PValue;	/* Zeiger auf Skalar		     */
typedef TCoord		*PCoord;	/* Zeiger auf Koordinate	     */

/*_____________ Zusatz-Info fuer den DAE-Solver _____________________________*/

typedef struct _DaeData *PDaeData_;	/* Redefinition von PDaeData	     */

typedef struct				/* Zusatz-Infomationen fuer Ausw.f.  */
{
  int		flags;			/* Steuerungs-Flags		     */
  PDaeData_	data;			/* Daten des DAE-Solvers	     */

} TInfo, *PInfo;

/*_____________ Steuerungs-Flags (info->flags) ______________________________*/

#define IF_None		0x0000
#define IF_NoClear	0x0001		/* Ziel-Daten vorher NICHT loeschen! */
#define IF_DofsUpdate	0x0002		/* Im Residuum DOFs aufdatieren!     */
#define IF_Mask		0xFFFF

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread TIndex		debug_;		/* Debugging-Flag		     */
extern	__thread TValue		smacheps_;	/* Wurzel aus Maschinengenauigkeit   */

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*_____________ Initialisierung _____________________________________________*/

EXTERN( void,		GlobalInit,    (void));

/*_____________ Funktionen allgemein ________________________________________*/

EXTERN( TIndex,		ArgMax,        (TCount		n,
					TValue		v[]));

/*_____________ Funktionen fuer Gleitkommazahlen ____________________________*/

EXTERN( TBool,	       ValueEqualRelto,(TValue		value1,
					TValue		value2,
					TValue		eps));

#define			ValueEqual(value1, value2) \
			ValueEqualRelto(value1, value2, MACHEPS)

/*_____________ Funktionen fuer Koordinaten/Vektoren (Typ TCoord) ___________*/

#if	(DIM==2)
EXTERN( void,		CoordAngles,   (TCoord		p1,	/* W. im Dr. */
					TCoord		p2,
					TCoord		p3,
					TValue		phi[3]));

EXTERN( TValue,		CoordAngleX,	(TCoord		v));	/* W. ab x-A.*/

EXTERN( TBool,		CoordBefore,   (TCoord		p0,	/* p1 vor p2?*/
					TCoord		p1,
					TCoord		p2));
#endif

EXTERN( TValue,		CoordDistance, (TCoord		p1,	/* |p2-p1|   */
					TCoord		p2));

EXTERN( TValue,		CoordDot,      (TCoord		v1,	/* v1.v2     */
					TCoord		v2));

EXTERN( TValue,		CoordLength,   (TCoord		v));	/* |v|	     */

EXTERN( void,		CoordMidpoint, (TCoord		p1,	/* (p1+p2)/2 */
					TCoord		p2,
					TCoord		pm));

EXTERN( void,		CoordNormalize,(TCoord		v));	/* v/|v|     */

EXTERN( void,		CoordVector,   (TCoord		p1,	/* p2-p1     */
					TCoord		p2,
					TCoord		v));

#endif	/* GLOBAL_H */

/*______________________________ End of File ________________________________*/
