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
 *	Module:		Signals
 *	Description:	Signal handling
 *
 *	File name:	$RCSfile: signals.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/signals.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: signals.c,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/02/19 16:58:29  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/08/12 08:43:12  ellsiepe
 * Header auf neuesten Stand gebracht
 *
 * Revision 3.1  1998/02/25 10:58:58  ellsiepe
 * Signale auch unter Linux (SYSTYPE_SVR4) und mit gcc unter Irix
 *
 * Revision 3.0  1997/08/27 16:51:44  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/27  16:49:29  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.1  1997/06/15  16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.0  1997/04/09 11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.5  1996/07/30  16:06:45  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.4  1996/06/28  19:49:59  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.3  1996/03/28  18:39:24  ellsiepe
 * IBM mag nur "struct sigaction", nicht "sigaction_t"
 *
 * Revision 1.2  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.1  1996/03/25  19:35:45  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: signals.c,v 4.0 1999/12/22 11:37:06 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "signals.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef void  (*FBSDSignalHandler) (int);
typedef void  (*FPosixSignalHandler) (int);

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 * Installation eines Signal-Handlers					     *
\*---------------------------------------------------------------------------*/
void		SignalInstall(
int		sig,
FSignalHandler	handler)
{
#if defined BSD || defined BSD_old || defined BSD_new || defined _BSD_SIGNALS

  signal(sig, (FBSDSignalHandler)handler);

#else
#if defined  Posix || defined Aix || defined AIX || defined _POSIX_SOURCE
  struct sigaction	action;
  sigset_t		sigset;

  sigemptyset(&sigset);
  action.sa_handler = (FPosixSignalHandler)handler;
  action.sa_mask    = sigset;
  action.sa_flags   = 0;

  sigaction(sig, &action, (struct sigaction *) NULL);
#else
#if defined _SYSTYPE_SYSV || defined SYSTYPE_SVR4 || defined _SYSTYPE_SVR4

  sigset(sig, handler);

#endif
#endif
#endif
}

/*---------------------------------------------------------------------------*\
 * Signal freigeben							     *
\*---------------------------------------------------------------------------*/
void		SignalEnable(
int		sig)
{
#if defined BSD || defined BSD_old || defined BSD_new || defined _BSD_SIGNALS

  sigblock(0);

#else
#if defined  Posix || defined Aix || defined AIX || defined _POSIX_SOURCE
  sigset_t	sigset;

  sigemptyset(&sigset);
  sigaddset  (&sigset, sig);

  sigprocmask(SIG_UNBLOCK, &sigset, (sigset_t *) NULL);
#else
#if defined _SYSTYPE_SYSV || defined SYSTYPE_SVR4 || defined _SYSTYPE_SVR4

  sigrelse(sig);

#endif
#endif
#endif
}

/*---------------------------------------------------------------------------*\
 * Signal sperren							     *
\*---------------------------------------------------------------------------*/
void		SignalDisable(
int		sig)
{
#if defined BSD || defined BSD_old || defined BSD_new || defined _BSD_SIGNALS

  sigblock(sigmask(sig));

#else
#if defined  Posix || defined Aix || defined AIX || defined _POSIX_SOURCE
  sigset_t	sigset;

  sigemptyset(&sigset);
  sigaddset  (&sigset, sig);

  sigprocmask(SIG_BLOCK, &sigset, (sigset_t *) NULL);
#else
#if defined _SYSTYPE_SYSV || defined SYSTYPE_SVR4 || defined _SYSTYPE_SVR4

  sighold(sig);

#endif
#endif
#endif
}

/*______________________________ End of File ________________________________*/
