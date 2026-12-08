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
 *	Module:		Exceptions
 *	Description:	Exception handling in C via longjmp
 *
 *	File name:	$RCSfile: except.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/except.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: except.c,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/12/03 08:04:20  ellsiepe
 * Exception handling in C (aus iX), bisher in PANDAS noch nicht benutzt
 *
\*---------------------------------------------------------------------------*/

#ifndef lint
static char	id[] = "@(#) $Id: except.c,v 4.0 1999/12/22 11:37:04 ellsiepe Exp $";			/* for what or ident */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "except.h"
#include "error.h"

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread jmp_buf		exception_stack_[MAX_EXCEPTIONS];
__thread unsigned int	exception_stack_pos_ = 0;
__thread TException	    exception_id_	     = EX_None;
__thread char	       *exception_name_[]    = {"none",
					"invalid argument",
					"out of memory",
					"input/output" };

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

void		ExceptionError(
char	       *file,
int		line)
{
  Fatal(("Exception %d (%s) in %s:%d",
	  exception_id_, exception_name_[exception_id_], file, line));
}

/*______________________________ End of File ________________________________*/
