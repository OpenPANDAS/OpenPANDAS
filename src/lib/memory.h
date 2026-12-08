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
 *	Module:		Memory
 *	Description:	This is the header file for memory.c.
 *
 *	File name:	$RCSfile: memory.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/memory.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: memory.h,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/02/19 16:58:23  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.3  1997/12/22 13:04:25  ellsiepe
 * Kleine Schoenheitsreparaturen wegen Warnings von Linux gcc
 *
 * Revision 3.2  1997/12/20 18:37:03  ellsiepe
 * Multi-Threading Unterstuetzung mit Mutexen fuer kritische Bereiche
 *
 * Revision 3.1  1997/10/06 16:16:08  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:26:28  ellsiepe
 * Speicherverwaltung: Flag -DEBUG_MEM fuer detaillierte Kontrolle
 * Speicherstatistik: Flag -DSTAT_MEM fuer einfache Allokierungs-Statistik
 *
 * Revision 3.0  1997/08/27 16:51:52  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.9  1997/04/01  15:10:06  ellsiepe
 * Bei Malloc-Fehlern Groesse ausgeben
 *
 * Revision 1.8  1996/07/30 16:07:39  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.7  1996/07/03  15:03:41  ellsiepe
 * LCLint-Korrekturen (2)
 *
 * Revision 1.6  1996/06/28  19:10:21  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  19:02:14  ellsiepe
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

#ifndef MEMORY_H					/* include only once */
#define MEMORY_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include <sys/types.h>
#include <stdlib.h>
#include <malloc.h>

#include "global.h"
#include "error.h"
#include "threads.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define MEM_ACC_STACK		256		/* Size of accounting stack  */

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*_____________ Multi-Threading _____________________________________________*/

#ifdef	USE_THREADS
#define MemLock()		MutexLock(&memLock_)
#define MemUnlock()		MutexUnlock(&memLock_)
#else
#define MemLock()		/* */
#define MemUnlock()		/* */
#endif	/* USE_THREADS */

/*_____________ Memory manipulation _________________________________________*/

#define MemCopy(from, to, size)		(void) memcpy((to) , (from), (size))
#define MemSet(ptr, what, size)		(void) memset((ptr), (what), (size))

/*_____________ Memory core allocation (default) ____________________________*/

#if	!(defined(EBUG_MEM) || defined(STAT_MEM))

#define MemInit()	/* */
#define MemDone()	/* */

#define Malloc(S)	malloc (S)
#define Calloc(N,S)	calloc (N, S)
#define Realloc(P,S)	realloc(P, S)
#define Mfree(P)	free   (P)

#define MemENTER(A)	/* */
#define MemLEAVE()	/* */
#define MemDISPLAY(T)	/* */

#define MemReport()	/* */

#endif	/* !(EBUG_MEM || STAT_MEM) */

/*_____________ Memory core allocation (-DEBUG_MEM) _________________________*/

#ifdef EBUG_MEM

#define Malloc(S)	MemMalloc (S,	 __FILE__, __LINE__)
#define Calloc(N,S)	MemCalloc (N, S, __FILE__, __LINE__)
#define Realloc(P,S)	MemRealloc(P, S, __FILE__, __LINE__)
#define Mfree(P)	MemFree   (P,	 __FILE__, __LINE__)

#define MemENTER(A)	MemEnter  (A,	 __FILE__, __LINE__)
#define MemLEAVE()	MemLeave  (	 __FILE__, __LINE__)
#define MemDISPLAY(T)	MemDisplay(T,	 __FILE__, __LINE__)

#endif	/* EBUG_MEM */

/*_____________ Memory core allocation (-DSTAT_MEM) _________________________*/

#ifdef STAT_MEM

#define Malloc(S)	MemMalloc (S)
#define Calloc(N,S)	MemCalloc (N, S)
#define Realloc(P,S)	MemRealloc(P, S)
#define Mfree(P)	MemFree   (P)

#ifdef	USE_THREADS							\

#define MemDoENTER(A)							\
	  MemLock(),							\
	  memStack_[memSP_++] = (TMemAccount)memCurrent_,		\
	  memCurrent_ = (A),						\
	  MemUnlock()

#define MemDoLEAVE()							\
	  MemLock(),							\
	  memCurrent_ = (int)memStack_[--memSP_],			\
	  MemUnlock()

#else	/* !USE_THREADS */

#define MemDoENTER(A)							\
	  memStack_[memSP_++] = (TMemAccount)memCurrent_,		\
	  memCurrent_ = (A)

#define MemDoLEAVE()							\
	  memCurrent_ = (int)memStack_[--memSP_]

#endif	/* !USE_THREADS */

#ifdef	EBUG

#define MemENTER(A)							\
	if (memSP_ >= MEM_ACC_STACK)					\
	  ErrorOutput("MEM(%12.12s:%4d) ", __FILE__, __LINE__),		\
	  ErrorOutput("MemEnter: accounting stack exceeded\n"),		\
	  ErrorFlush();							\
	else								\
	  MemDoENTER(A)

#define MemLEAVE()							\
	if (memSP_ == 0)						\
	  ErrorOutput("MEM(%12.12s:%4d) ", __FILE__, __LINE__),		\
	  ErrorOutput("MemEnter: accounting stack empty\n"),		\
	  ErrorFlush();							\
	else								\
	  MemDoLEAVE()

#else	/* !EBUG */

#define MemENTER(A)	MemDoENTER(A)
#define MemLEAVE()	MemDoLEAVE()

#endif	/* !EBUG */

#define MemDISPLAY(T)	/* */

#endif	/* STAT_MEM */

/*_____________ Memory user allocation (typed, default) _____________________*/

#define AllocMem(ptr,type,size)						\
	if (((ptr) = (type *) Malloc(size)) != NULL)			\
	  MemSet(ptr, 0, size);						\
	else								\
	  Error(("malloc() error: size=%d byte(s)", size)),			\
	  MemFatal(__FILE__, __LINE__)

#define AllocNew(ptr,type,number)                       \
    if (number == 0)                                    \
        ptr = NULL;                                     \
    else                                                \
        AllocMem(ptr,type,sizeof(type)*(number))

#define Allocate(ptr,type,number)					\
	if (ptr)							\
	  (ptr) = (type *) Realloc(ptr, sizeof(type) * (number));	\
	else								\
	  AllocNew(ptr, type, number);

#define Free(ptr) \
	{ if (ptr) Mfree((char *) (ptr)), (ptr) = NULL; }

/*_____________ Memory user allocation (typed, -DFAST_MEM) __________________*/

#ifdef	FAST_MEM

#undef	AllocMem
#define AllocMem(ptr,type,size)						\
	(ptr) = (type *) Malloc(size),					\
	MemSet(ptr, 0, size)

#endif	/* !FAST_MEM */

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef enum
{
  MEM_Default,
  MEM_Visual,
  MEM_MeshGeo,
  MEM_MeshAlg,
  MEM_Matrix,
  MEM_Daesolve,
  MEM_Adaptive,
  MEM_Element,
  MEM_Total,
  MEM_Max

} TMemAccount;

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

#if	defined(EBUG_MEM) || defined(STAT_MEM)

extern	__thread TCount		memAccount_[(int)MEM_Max];	/* Memory  accounts  */
extern	__thread TIndex		memCurrent_;			/* Current account   */
extern	__thread TMemAccount	memStack_  [MEM_ACC_STACK];	/* Accounting stack  */
extern	__thread TIndex		memSP_;				/* Pointer in stack  */

extern	__thread char	       *memAccName_[(int)MEM_Max];	/* Account names     */

#ifdef	USE_THREADS
extern	__thread TMutex		memLock_;			/* Lock fuer Speicher*/
#endif

#endif

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

#ifdef	EBUG_MEM
EXTERN( void,		MemInit,	(void));
EXTERN( void,		MemDone,	(void));
EXTERN( void,		MemReport,	(void));

EXTERN( void,	       *MemMalloc,	(size_t,	 char *, int));
EXTERN( void,	       *MemCalloc,	(size_t, size_t, char *, int));
EXTERN( void,	       *MemRealloc,	(void *, size_t, char *, int));
EXTERN( void,		MemFree,	(void *,	 char *, int));

EXTERN( void,		MemAccount,	(TMemAccount,	 char *, int));
EXTERN( void,		MemDisplay,	(char *,	 char *, int));
EXTERN( void,		MemEnter,	(TMemAccount,	 char *, int));
EXTERN( void,		MemLeave,	(		 char *, int));
#endif	/* EBUG_MEM */

#ifdef	STAT_MEM
EXTERN( void,		MemInit,	(void));
EXTERN( void,		MemDone,	(void));
EXTERN( void,		MemReport,	(void));

EXTERN( void,	       *MemMalloc,	(size_t        ));
EXTERN( void,	       *MemCalloc,	(size_t, size_t));
EXTERN( void,	       *MemRealloc,	(void *, size_t));
EXTERN( void,		MemFree,	(void *        ));
#endif	/* STAT_MEM */

EXTERN( void,		MemFatal,	(		 char *, int));

#endif	/* MEMORY_H */

/*______________________________ End of File ________________________________*/
