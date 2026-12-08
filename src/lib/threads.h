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
 *	Module:		Threads
 *	Description:	This is the header file for threads.c.
 *
 *	File name:	$RCSfile: threads.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/threads.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: threads.h,v $
 * Revision 4.0  1999/12/22 11:37:07  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/02/19 16:58:33  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1997/12/22 13:04:25  ellsiepe
 * Kleine Schoenheitsreparaturen wegen Warnings von Linux gcc
 *
 * Revision 3.1  1997/12/20 18:32:16  ellsiepe
 * Unterstuetzung von POSIX Threads (pthreads) in PANDAS
 *
 * Revision 1.1  1997/08/27 15:16:34  ellsiepe
 * Vorbereitungsarbeiten CVS-Nutzung (1)
 *
\*---------------------------------------------------------------------------*/

#ifndef THREADS_H					/* include only once */
#define THREADS_H

#ifndef sgi
#ifdef	USE_THREADS
#undef	USE_THREADS			/* Threads nur auf SGI .... ;-(      */
#endif
#endif

#ifdef	USE_THREADS

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#ifdef	linux
#define _MIT_POSIX_THREADS	1
#endif
#include <pthread.h>

#include "global.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef pthread_t		TThread, *PThread;
typedef void		     *(*FThread)(void *);

typedef pthread_once_t		TThreadOnce, *PThreadOnce;

typedef pthread_mutex_t		TMutex, *PMutex;
typedef pthread_mutexattr_t	TMutexAttr, *PMutexAttr;

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( TBool,		ThreadCreate,	       (TThread        *thread,
						FThread		start,
						void	       *arg));

EXTERN( TBool,		ThreadJoin,	       (TThread		thread,
						void	      **retval));

#define			ThreadExit(retval)	pthread_exit(retval)

#define			ThreadSelf()		pthread_self()
#define			ThreadEqual(t1,t2)	pthread_equal(t1,t2)

#define			ThreadOnce(once,init)	pthread_once(once,init)

#define			MutexInit(mutex,attr)	pthread_mutex_init(mutex,attr)
#define			MutexDestroy(mutex)	pthread_mutex_destroy(mutex)

#define			MutexLock(mutex)	pthread_mutex_lock(mutex)
#define			MutexUnlock(mutex)	pthread_mutex_unlock(mutex)

#endif	/* USE_THREADS */

#endif	/* THREADS_H */

/*______________________________ End of File ________________________________*/
