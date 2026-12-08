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
 *	Description:	Multi-Threading support using POSIX threads
 *
 *	File name:	$RCSfile: threads.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/threads.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: threads.c,v $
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
 * Revision 1.1  1997/08/27 15:16:33  ellsiepe
 * Vorbereitungsarbeiten CVS-Nutzung (1)
 *
\*---------------------------------------------------------------------------*/

#ifndef lint
static const char	id[] = "@(#) $Id: threads.c,v 4.0 1999/12/22 11:37:07 ellsiepe Exp $";			/* for what or ident */
#endif

#ifdef	USE_THREADS

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "threads.h"				/* prototyping		     */
#include "error.h"
#include <errno.h>

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

#ifdef	linux
/*---------------------------------------------------------------------------*\
 * Dummy-Funktionen, die bei Linux fehlen				     *
\*---------------------------------------------------------------------------*/

#include <sys/socket.h>

int machdep_sys_sendmsg(int fd, char *message, int flags)
{
  return sendmsg(fd, (struct msghdr *)message, flags);
}

int machdep_sys_recvmsg(int fd, char *message, int flags)
{
  return recvmsg(fd, (struct msghdr *)message, flags);
}
#endif	/* linux */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ThreadCreate	- Neuen Thread starten			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : thread	  (  o) - Identifikation			     *
 *		start	  (i  ) - Routine, die gestartet wird		     *
 *		arg	  (i  ) - Argument fuer "start"			     *
 *									     *
 * Return     : TBool		- Aufruf erfolgreich?			     *
 *									     *
 * Revisions  : 17-12-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		ThreadCreate(
TThread        *thread,
FThread		start,
void	       *arg)
{
  TBool		 ok;

  pthread_attr_t attr;

  pthread_attr_init(&attr);
  pthread_attr_setdetachstate(&attr, PTHREAD_CREATE_JOINABLE);

  ok = (pthread_create(thread, &attr, start, arg) == 0);

  if (!ok)
    Error(("ThreadCreate: %s", strerror(errno)));

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : ThreadJoin	- Laufenden Thread "einverleiben"	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : thread	  (i  ) - Identifikation			     *
 *		retval	  (i  ) - Rueckgabe-Wert			     *
 *									     *
 * Return     : TBool		- Aufruf erfolgreich?			     *
 *									     *
 * Revisions  : 17-12-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		ThreadJoin(
TThread		thread,
void	      **retval)
{
  TBool		ok;

  ok = (pthread_join(thread, retval) == 0);

  if (!ok)
    Error(("ThreadJoin: %s", strerror(errno)));

  return ok;
}

#endif	/* USE_THREADS */

/*______________________________ End of File ________________________________*/
