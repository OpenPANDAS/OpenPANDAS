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
 *	Description:	Memory allocation and deallocation
 *
 *	File name:	$RCSfile: memory.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/memory.c,v $
 *	Author:		Peter Ellsiepen (Kennet Karlsson)
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: memory.c,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/11/08 13:42:02  ellsiepe
 * MemoryReport: Keine Leerzeile am Ende (STAT_MEM, Memory-Statistik)
 *
 * Revision 3.3  1999/02/19 16:58:22  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1997/12/20 18:37:02  ellsiepe
 * Multi-Threading Unterstuetzung mit Mutexen fuer kritische Bereiche
 *
 * Revision 3.1  1997/10/06 16:16:07  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/09/03 15:26:28  ellsiepe
 * Speicherverwaltung: Flag -DEBUG_MEM fuer detaillierte Kontrolle
 * Speicherstatistik: Flag -DSTAT_MEM fuer einfache Allokierungs-Statistik
 *
 * Revision 3.0  1997/08/27 16:51:42  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/27  16:49:27  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.8  1997/04/01  15:10:06  ellsiepe
 * Bei MemFatal coredump verursachen (SIGSEGV) fuer Debugging
 *
 * Revision 1.7  1996/07/30  16:07:39  ellsiepe
 * Kommentare / TABs
 * #ifdef __STDC__ bei Funktionsdefinitionen entfernt
 *
 * Revision 1.6  1996/06/28  19:10:21  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  19:32:44  ellsiepe
 * "Taufe"
 *
 * Revision 1.3  1996/02/15  21:21:15  ellsiepe
 * erste Version, die FEAP ersetzen kann
 *
 * Revision 1.2  1995/10/28  18:42:11  ellsiepe
 * erste funktionierende Version
 *
 * Revision 1.1  1995/06/14  16:33:37  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: memory.c,v 4.0 1999/12/22 11:37:06 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include <stdio.h>
#include <sys/types.h>
#include <signal.h>
#include <unistd.h>
#include "memory.h"

/*===========================================================================*\
 *------------- Definitions -------------------------------------------------*
\*===========================================================================*/

#ifdef	EBUG_MEM

#define NAME_LENGTH	12			/* Length of file name	     */
#define TEST_PATTERN	"ABCDEFGHIJKLMNOP"	/* Test pattern		     */
#define FOOT_PRINT	16			/* Size of foot print area   */
#define SIZE_STACK	256			/* Size of accounting stack  */

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef struct _MemArea *PMemArea;
typedef struct _MemArea
{
  PMemArea	next;			/* Next memory area in the list      */
  TIndex	acc;			/* Added   to this memory account    */
  char	       *ptr;			/* Pointer to caller's area	     */
  size_t	size;			/* Size    of caller's area	     */
  int		line;			/* Line where ..alloc was called     */
  char		file[NAME_LENGTH];	/* File where ..alloc was called     */

} TMemArea;

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define MemCheckPattern(S)				\
	(memcmp((S)->ptr - FOOT_PRINT,			\
		TEST_PATTERN, FOOT_PRINT) ||		\
	 memcmp((S)->ptr + (S)->size,			\
		TEST_PATTERN, FOOT_PRINT))

#define MemSetPattern(S)				\
	(void) memcpy((S)->ptr - FOOT_PRINT,		\
		      TEST_PATTERN, FOOT_PRINT);	\
	(void) memcpy((S)->ptr + (S)->size,		\
		      TEST_PATTERN, FOOT_PRINT)

#define MemStoreFile(S,F)				\
	(void) strcpy((S)->file,			\
		      (strlen(F) < NAME_LENGTH) ?	\
		      (F) : ((F) + strlen(F) + 1 - NAME_LENGTH))

#endif	/* EBUG_MEM */

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

#if	defined(EBUG_MEM) || defined(STAT_MEM)

__thread TCount		memAccount_  [(int)MEM_Max];	/* Memory  accounts	     */
__thread TIndex		memCurrent_ = (int)MEM_Default; /* Current account	     */
__thread TMemAccount	memStack_    [MEM_ACC_STACK];	/* Accounting stack	     */
__thread TIndex		memSP_	    = 0;		/* Pointer in stack	     */

__thread char	       *memAccName_[(int)MEM_Max] =	/* Memory  account names     */
		{ "Default",
		  "Visual",
		  "MeshGeo",
		  "MeshAlg",
		  "Matrix",
		  "Daesolve",
		  "Adaptive",
		  "Element",
		  "Total" };

#ifdef	USE_THREADS
__thread TMutex		memLock_;			/* Lock fuer Speicher-Zugriff*/
#endif

#endif	/* EBUG_MEM || STAT_MEM */

#ifdef	EBUG_MEM

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread PMemArea	list	= NULL;		/* Head of memory area list  */

/*===========================================================================*\
 *------------- Static Prototypes -------------------------------------------*
\*===========================================================================*/

STATIC( void,		MemLinkArea,   (PMemArea	new));
STATIC( PMemArea,	MemUnlinkArea, (void	       *ptr));

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemLinkArea	- Link one memory area into the list	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : new	  (i  ) - Memory area				     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 01-11-93	- written by Kennet Karlsson		     *
 *		02-09-97	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static void	MemLinkArea(
PMemArea	new)
{
  PMemArea	last;

  if (list == NULL)
    list = new;
  else
  {
    for (last = list; last->next != NULL; last = last->next)
      ;
    last->next = new;
  }

  new->acc = memCurrent_;
  memAccount_[	   new->acc ] += new->size;
  memAccount_[(int)MEM_Total] += new->size;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemUnlinkArea	- Find and unlink a memory area in the list  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : ptr	  (i  ) - Caller's pointer			     *
 *									     *
 * Return     : PMemArea	- Found memory area			     *
 *									     *
 * Revisions  : 01-11-93	- written by Kennet Karlsson		     *
 *		02-09-97	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static PMemArea MemUnlinkArea(
void	       *ptr)
{
  PMemArea	s, *l;

  for (l = &list, s = list; s != NULL; l = &(s->next), s = s->next)
    if (s->ptr == (char *) ptr)
    {
      *l = s->next;
      memAccount_[     s->acc	] -= s->size;
      memAccount_[(int)MEM_Total] -= s->size;
      return (s);
    }

  return (NULL);
}

#endif	/* EBUG_MEM */

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

#if	defined(EBUG_MEM) || defined(STAT_MEM)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemInit		- Modul initialisieren			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MemInit()
{
  TMemAccount	m;

  for (m=MEM_Default ; m<MEM_Max ; m++)
    memAccount_[m] = 0;

#ifdef	USE_THREADS
  MutexInit(&memLock_, NULL);
#endif
}

#endif	/* EBUG_MEM || STAT_MEM */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemDone		- Modul schliessen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

#ifdef	EBUG_MEM

void		MemDone()
{
  PMemArea	area, next;

  MemReport();

  if (list != NULL)
  {
    area = list;
    while (area != NULL)
    {
      next = area->next;
      ErrorOutput("MEM(%12.12s:%4d) ", area->file, area->line);
      ErrorOutput("%-8s (%d): %8d bytes, ptr %p not freed\n",
		  memAccName_[area->acc], area->acc,
		  (int)area->size, area->ptr);
      Free(area->ptr);
      area = next;
    }

    MemReport();
  }

#ifdef	USE_THREADS
  MutexDestroy(&memLock_);
#endif
}

#endif	/* EBUG_MEM */

#ifdef	STAT_MEM

void		MemDone()
{
  MemReport();

#ifdef	USE_THREADS
  MutexDestroy(&memLock_);
#endif
}

#endif	/* STAT_MEM */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemReport	- Report error list			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : -							     *
 *									     *
 * Return     : -							     *
 *									     *
 * Revisions  : 01-11-93	- written by Kennet Karlsson		     *
 *		02-09-97	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

#ifdef	EBUG_MEM

void		MemReport(void)
{
  PMemArea	area;
  TMemAccount	m;

  MemLock();

  ErrorMessage("MEM(%12.12s:%4d) ", __FILE__, __LINE__);
  ErrorMessage("Memory allocation report:\n");

  for (m=MEM_Default ; m<MEM_Max ; m++)
  {
    ErrorMessage("MEM(%12.12s:%4d) ", __FILE__, __LINE__);
    ErrorMessage("%-8s (%d): %8d bytes total ******\n",
		  memAccName_[(int)m], (int)m, memAccount_[(int)m]);
  }

  for (area = list; area != NULL; area = area->next)
  {
    if (MemCheckPattern(area))
    {
      ErrorOutput("MEM(%12.12s:%4d) ", area->file, area->line);
      ErrorOutput("ptr %p size %8d corrupted\n", area->ptr, (int)area->size);
    }
  }
  ErrorFlush();

  MemUnlock();
}

#endif	/* EBUG_MEM */

#ifdef	STAT_MEM

void		MemReport()
{
  TMemAccount	m;

  MemLock();

  ErrorOutput("\n\tSpeicher-Statistik:\n");

  for (m=MEM_Default ; m<MEM_Max ; m++)
  {
    ErrorOutput("\t%-8s (%d): %10d bytes\n",
		memAccName_[(int)m], (int)m, memAccount_[(int)m]);
  }
  ErrorFlush();

  MemUnlock();
}

#endif	/* STAT_MEM */

#ifdef	EBUG_MEM

/*===========================================================================*\
 *		Memory core allocation and statistics (-DEBUG_MEM)	     *
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemMalloc	- Debug shell to malloc			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : size	  (i  ) - Size of area to allocate		     *
 *		file,line (i  ) - File and line where MemMalloc was called   *
 *									     *
 * Return     : void *		- Pointer to allocated area		     *
 *									     *
 * Revisions  : 01-11-93	- written by Kennet Karlsson		     *
 *		02-09-97	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void	       *MemMalloc(
size_t		size,
char	       *file,
int		line)
{
  size_t	tot_size;
  PMemArea	new;

  MemLock();

  tot_size = sizeof(TMemArea) + (2 * FOOT_PRINT) + size;
  if ((new = (PMemArea) malloc(tot_size)) == NULL)
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemMalloc: malloc failed: size %d\n", (int)size);
    ErrorFlush();
    return (NULL);
  }

  new->next = NULL;
  new->ptr  = ((char *) new) + sizeof(TMemArea) + FOOT_PRINT;
  new->size = size;
  new->line = line;
  MemStoreFile(new, file);

  MemLinkArea(new);
  MemSetPattern(new);

  ErrorMessage("MEM(%12.12s:%4d) ", file, line);
  ErrorMessage("%-8s (%d): %8d bytes total, (MemMalloc : %+6d)\n",
		memAccName_[new->acc], new->acc,
		memAccount_[new->acc], (int)new->size);

  MemUnlock();

  return (new->ptr);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemCalloc	- Debug shell to calloc			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : items	  (i  ) - Number of items to allocate		     *
 *		size	  (i  ) - Size of each item			     *
 *		file,line (i  ) - File and line where MemCalloc was called   *
 *									     *
 * Return     : void *		- Pointer to allocated area		     *
 *									     *
 * Revisions  : 01-11-93	- written by Kennet Karlsson		     *
 *		02-09-97	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void	       *MemCalloc(
size_t		items,
size_t		size,
char	       *file,
int		line)
{
  size_t	tot_size;
  PMemArea	new;

  MemLock();

  tot_size = sizeof(TMemArea) + (2 * FOOT_PRINT) + (items * size);
  if ((new = (PMemArea) calloc(tot_size, 1)) == NULL)
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemCalloc: calloc failed: size %d\n", (int)size);
    ErrorFlush();
    return (NULL);
  }

  new->next = NULL;
  new->ptr  = ((char *) new) + sizeof(TMemArea) + FOOT_PRINT;
  new->size = items * size;
  new->line = line;
  MemStoreFile(new, file);

  MemLinkArea(new);
  MemSetPattern(new);

  ErrorMessage("MEM(%12.12s:%4d) ", file, line);
  ErrorMessage("%-8s (%d): %8d bytes total, (MemCalloc : %+6d)\n",
		memAccName_[new->acc], new->acc,
		memAccount_[new->acc], (int)new->size);

  MemUnlock();

  return (new->ptr);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemRealloc	- Debug shell to realloc		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : ptr	  (i  ) - Pointer to present area		     *
 *		size	  (i  ) - New size of area			     *
 *		file,line (i  ) - File and line where MemRealloc was called  *
 *									     *
 * Return     : void *		- Pointer to allocated area		     *
 *									     *
 * Revisions  : 01-11-93	- written by Kennet Karlsson		     *
 *		02-09-97	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void	       *MemRealloc(
void	       *ptr,
size_t		size,
char	       *file,
int		line)
{
  PMemArea	old, new;
  size_t	tot_size;
  size_t	old_size;
  TIndex	old_acc;

  MemLock();

  if ((old = MemUnlinkArea(ptr)) == NULL)
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemRealloc: ptr %p not listed\n", ptr);
    ErrorFlush();

    return ((ptr == NULL) ? NULL : realloc(ptr, size));
  }

  if (MemCheckPattern(old))
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemRealloc: ptr %p corrupted"
		"\n\t\t\t(alloc at %s:%d size %d)\n",
		 ptr, old->file, old->line, (int)old->size);
    ErrorFlush();
  }

  old_acc  = old->acc;
  old_size = old->size;
  tot_size = sizeof(TMemArea) + (2 * FOOT_PRINT) + size;
  if ((new = (PMemArea) realloc(old, tot_size)) == NULL)
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemRealloc: realloc failed: size %d", (int)size);
    ErrorFlush();
    MemLinkArea(old);
    return (NULL);
  }

  new->next = NULL;
  new->ptr  = ((char *) new) + sizeof(TMemArea) + FOOT_PRINT;
  new->size = size;
  new->line = line;
  MemStoreFile(new, file);

  MemLinkArea(new);
  MemSetPattern(new);

  if (old_acc == new->acc)
  {
    ErrorMessage("MEM(%12.12s:%4d) ", file, line);
    ErrorMessage("%-8s (%d): %8d bytes total, (MemRealloc: %+6d)\n",
		  memAccName_[new->acc], new->acc,
		  memAccount_[new->acc], (int)new->size - (int)old_size);
  }
  else
  {
    ErrorMessage("MEM(%12.12s:%4d) ", file, line);
    ErrorMessage("%-8s (%d): %8d bytes total, (MemRealloc: %+6d)\n",
		  memAccName_[old_acc], old_acc,
		  memAccount_[old_acc], -(int)old_size);

    ErrorMessage("MEM(%12.12s:%4d) ", file, line);
    ErrorMessage("%-8s (%d): %8d bytes total, (MemRealloc: %+6d)\n",
		  memAccName_[new->acc], new->acc,
		  memAccount_[new->acc], (int)new->size);
  }

  MemUnlock();

  return (new->ptr);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemFree		- Debug shell to free			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : ptr	  (i  ) - Pointer to allocated area		     *
 *		file,line (i  ) - File and line where MemFree was called     *
 *									     *
 * Return     : -							     *
 *									     *
 * Revisions  : 01-11-93	- written by Kennet Karlsson		     *
 *		02-09-97	- revised by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MemFree(
void	       *ptr,
char	       *file,
int		line)
{
  PMemArea	old;

  MemLock();

  if ((old = MemUnlinkArea(ptr)) == NULL)
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemFree: ptr %p not listed\n", ptr);
    ErrorFlush();
    return;
  }

  if (MemCheckPattern(old))
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemFree: ptr %p corrupted"
		"\n\t\t\t(alloc at %s:%d size %d)\n",
		 ptr, old->file, old->line, (int)old->size);
    ErrorFlush();
  }

  ErrorMessage("MEM(%12.12s:%4d) ", file, line);
  ErrorMessage("%-8s (%d): %8d bytes total, (MemFree   : %+6d)\n",
		memAccName_[old->acc], old->acc,
		memAccount_[old->acc], -(int)old->size);

  MemUnlock();

  free(old);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemEnter	- Enter memory accounting area		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : acc	  (i  ) - Number of memory account		     *
 *		file,line (i  ) - File and line where MemEnter was called    *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MemEnter(
TMemAccount	acc,
char	       *file,
int		line)
{
  TMemAccount	last;

  MemLock();

  if (acc != last)
    MemDisplay("ENTER", file, line);

  if (memSP_ >= SIZE_STACK)
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemEnter: accounting stack exceeded\n");
    ErrorFlush();
    return;
  }

  last = (TMemAccount)memCurrent_;
  memStack_[memSP_++] = last;

  MemAccount(acc, file, line);

  MemUnlock();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemLeave	- Leave memory accounting area		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file,line (i  ) - File and line where MemLeave was called    *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MemLeave(
char	       *file,
int		line)
{
  TMemAccount	last, acc;

  MemLock();

  if (memSP_ == 0)
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemLeave: accounting stack empty\n");
    ErrorFlush();
    return;
  }

  last = (TMemAccount)memCurrent_;
  acc  = memStack_[--memSP_];

  if (acc != last)
    MemDisplay("LEAVE", file, line);

  MemAccount(acc, file, line);

  MemUnlock();
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemAccount	- Set current memory account		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : acc	  (i  ) - Number of memory account		     *
 *		file,line (i  ) - File and line where MemAccount was called  *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MemAccount(
TMemAccount	acc,
char	       *file,
int		line)
{
  if (acc >= MEM_Max)
  {
    ErrorOutput("MEM(%12.12s:%4d) ", file, line);
    ErrorOutput("MemAccount: account %d invalid\n", acc);
    ErrorFlush();
  }
  else
    memCurrent_ = (int)acc;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemDisplay	- Show current memory account		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : text	  (i  ) - Text to display as comment		     *
 *		file,line (i  ) - File and line where MemDisplay was called  *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 02-09-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MemDisplay(
char	       *text,
char	       *file,
int		line)
{
  ErrorMessage("MEM(%12.12s:%4d) ", file, line);
  ErrorMessage("%-8s (%d): %8d bytes total (%s) ***\n",
		memAccName_[memCurrent_], memCurrent_,
		memAccount_[memCurrent_], text);
}

#endif	/* EBUG_MEM */

/*===========================================================================*\
 *		Memory core allocation (-DSTAT_MEM)			     *
\*===========================================================================*/

#ifdef	STAT_MEM

/*
 * Speicherung von Groesse (int) und Account-Nummer (int) in den ersten
 * 2*sizeof(int) = 8 Bytes des Speicherblocks;
 * MemENTER und MemLEAVE setzen den aktuellen Account (memCurrent_).
 *
 */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemMalloc	- Statistics shell to malloc		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : size	  (i  ) - Size of area to allocate		     *
 *									     *
 * Return     : void *		- Pointer to allocated area		     *
 *									     *
 * Revisions  : 18-12-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void	       *MemMalloc(
size_t		size)
{
  void	       *ptr;

  if ((ptr = (void *) malloc(2*sizeof(int)+size)) != NULL)
  {
    MemLock();
    *((int *)ptr    ) = size;           /* writing size of block at first */
    *((int *)ptr + 1) = memCurrent_;    /* writing mem. account number in second */
    ptr = (void *) ((int *)ptr + 2);    /* advance point on memory by 8 bytes (=2*sizeof(int)) */
    
    memAccount_[(int)MEM_Total	] += size;  /* add memory size to total account */
    memAccount_[     memCurrent_] += size;  /* add memory size to current account */
    MemUnlock();
  }

  return ptr;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemCalloc	- Statistics shell to calloc		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : items	  (i  ) - Number of items to allocate		     *
 *		size	  (i  ) - Size of each item			     *
 *									     *
 * Return     : void *		- Pointer to allocated area		     *
 *									     *
 * Revisions  : 18-12-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void	       *MemCalloc(
size_t		items,
size_t		size)
{
  return MemMalloc(items*size);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemRealloc	- Statistics shell to realloc		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : ptr	  (i  ) - Pointer to present area		     *
 *		size	  (i  ) - New size of area			     *
 *									     *
 * Return     : void *		- Pointer to allocated area		     *
 *									     *
 * Revisions  : 18-12-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void	       *MemRealloc(
void	       *ptr,
size_t		size)
{
  int		oldsize;

  if (ptr)
  {
    ptr = (void *) ((int *)ptr - 2);
    oldsize = *((int *)ptr);
    MemLock();
    memAccount_[*((int *)ptr + 1)] -= oldsize;
    memAccount_[(int)MEM_Total	 ] -= oldsize;
    ptr = (void *) realloc(ptr, 2*sizeof(int)+(size));
    *((int *)ptr    ) = size;
    *((int *)ptr + 1) = memCurrent_;
    ptr = (void *) ((int *)ptr + 2);
    memAccount_[(int)MEM_Total	] += size;
    memAccount_[     memCurrent_] += size;
    MemUnlock();
  }
  else
    ptr = MemMalloc(size);

  return ptr;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemFree		- Statistics shell to free		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : ptr	  (i  ) - Pointer to allocated area		     *
 *									     *
 * Return     : -							     *
 *									     *
 * Revisions  : 18-12-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MemFree(
void	       *ptr)
{
  int		size;

  if (ptr)
  {
    ptr  = (void *) ((int *)(ptr) - 2);
    size = *((int *)ptr);
    MemLock();
    memAccount_[*((int *)ptr + 1)] -= size;
    memAccount_[(int)MEM_Total	 ] -= size;
    MemUnlock();
    free((char *) (ptr));
  }
}

#endif	/* STAT_MEM */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MemFatal	- Fatal memory allocation error		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file,line (i  ) - File and line where MemFatal was called    *
 *									     *
 * Return     : -							     *
 *									     *
 * Revisions  : 28-06-96	- written by Peter Ellsiepen		     *
 *		07-03-97	- P.E.: coredump verursachen		     *
 *		02-09-97	- P.E.: Position mit ausgeben		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MemFatal(
char	       *file,
int		line)
{
  ErrorOutput("MEM(%12.12s:%4d) ", file, line);
  ErrorOutput("FATAL MEMORY ERROR (Out of memory?). Exiting with core ...\n");
  ErrorFlush();

  kill(getpid(), SIGSEGV);

  exit(EXIT_FAILURE);
}

/*______________________________ End of File ________________________________*/
