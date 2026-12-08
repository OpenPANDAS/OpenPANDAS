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
 *	Description:	This is the header file for except.c.
 *
 *	File name:	$RCSfile: except.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/except.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:04 $
 *
 *---------------------------------------------------------------------------*
 * $Log: except.h,v $
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/12/03 08:04:21  ellsiepe
 * Exception handling in C (aus iX), bisher in PANDAS noch nicht benutzt
 *
\*---------------------------------------------------------------------------*/

#ifndef EXCEPT_H					/* include only once */
#define EXCEPT_H

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include <setjmp.h>

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#ifndef MAX_EXCEPTIONS
#define MAX_EXCEPTIONS	256
#endif

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef enum
{
  EX_None = 0,

  EX_InvalidArgument,
  EX_OutOfMemory,
  EX_InputOutput,

  EX_Max

} TException;

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define TRY \
	exception_id_ = setjmp(exception_stack_[exception_stack_pos_++]); \
	if (exception_id_ == EX_None)

#define HANDLE(e) \
	else if (exception_id_ == (e))

#define OTHERWISE \
	else

#define PASSTHROUGH() \
	THROW(exception_id_)

#define THROW(e) \
	exception_id_ = e; \
	if (exception_stack_pos_ == 0) \
	  ExceptionError(__FILE__, __LINE__); \
	longjmp(exception_stack_[--exception_stack_pos_], (e))

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread jmp_buf		exception_stack_[MAX_EXCEPTIONS];
extern	__thread unsigned int	exception_stack_pos_;
extern	__thread TException	exception_id_;
extern	__thread char	       *exception_name_[EX_Max];

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN( void,	ExceptionError,        (char	       *file,
					int		line));

#endif	/* EXCEPT_H */

/*______________________________ End of File ________________________________*/
