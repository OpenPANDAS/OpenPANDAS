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
 *	Module:		Utililies
 *	Description:	List and array handling
 *
 *	File name:	$RCSfile: util.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/util.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: util.c,v $
 * Revision 4.0  1999/12/22 11:37:07  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 16:58:33  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.0  1997/08/27 16:51:45  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.1  1997/08/27  16:49:31  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.8  1996/07/30  16:05:58  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.7  1996/06/28  20:14:09  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.6  1996/04/26  13:48:42  ellsiepe
 * Index-Numerierung bei Listen (ListAt) auch ab 0 (wie bei Arrays)
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  19:34:05  ellsiepe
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
static	const char	id[] = "@(#) $Id: util.c,v 4.0 1999/12/22 11:37:07 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "memory.h"				/* AllocMem, AllocNew	     */
#include "util.h"				/* prototypeing		     */

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

STATIC(int,	ListTestData, (const void *key, const void *data));

static	int	ListTestData(const void *key, const void *data)
{
  if (data == key)
    return 0;
  else
    return 1;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
void		ListNew(list)
PList		list;
{
  if (list != NULL)
  {
    AllocNew(list->head, TListItem, 1);
    list->count = 0;
    list->head->back = list->head;
    list->head->next = list->head;
  }
}

/*---------------------------------------------------------------------------*/
void		ListFree(list)
PList		list;
{
  PListItem	walk, next;

  if (list != NULL)
  {
    walk = list->head->next;
    while (walk != list->head)
    {
      next = walk->next;
      Free(walk);
      walk = next;
    }

    Free(list->head);
    list->count = 0;
  }
}

/*---------------------------------------------------------------------------*/
PListItem	ListItemNew(size)
TCount		size;
{
  PListItem	item;

  AllocMem(item, TListItem, sizeof(TListItem)-sizeof(char) + size);

  return item;
}

/*---------------------------------------------------------------------------*/
void		ListItemFree(list, item)
PList		list;
PListItem	item;
{
  if (list != NULL && item != NULL)
  {
    item->next->back = item->back;
    item->back->next = item->next;
    Free(item);

    list->count--;
  }
}

/*---------------------------------------------------------------------------*/
PItemData	ListItemAddFirst(list, item)
PList		list;
PListItem	item;
{
  if (list != NULL && item != NULL)
  {
    item->next	     = list->head->next;
    item->back	     = list->head;
    item->next->back = item;
    item->back->next = item;
    list->count++;

    return ListItemData(item);
  }
  else
    return NULL;
}

/*---------------------------------------------------------------------------*/
PItemData	ListItemAddLast(list, item)
PList		list;
PListItem	item;
{
  if (list != NULL && item != NULL)
  {
    item->next	     = list->head;
    item->back	     = list->head->back;
    item->next->back = item;
    item->back->next = item;
    list->count++;

    return ListItemData(item);
  }
  else
    return NULL;
}

/*---------------------------------------------------------------------------*/
PListItem	ListItemGet(list, data)
PList		list;
PItemData	data;
{
  return ListSearch(list, data, ListTestData);
}

/*---------------------------------------------------------------------------*/
void		ListItemInsert(list, item, compare)
PList		list;
PListItem	item;
FListCompare	compare;
{
  PListItem	where;

  where = ListSearch(list, ListItemData(item), compare);

  if (where != NULL)
  {
    item->next	     = where;
    item->back	     = where->back;
    item->next->back = item;
    item->back->next = item;
    list->count++;
  }
  else
    (void)ListItemAddLast(list, item);
}

/*---------------------------------------------------------------------------*/
PListItem	ListSearch(list, key, compare)
PList		list;
PItemData	key;
FListCompare	compare;
{
  PListItem	walk;
  PListItem	item  = NULL;
  TBool		found = FALSE;

  if (list != NULL)
  {
    walk = list->head->next;
    while (!found && walk != list->head)
    {
      found = ((*compare)(key, ListItemData(walk)) <= 0);
      walk  = walk->next;
    }

    if (found)
      item = walk->back;
  }

  return item;
}

/*---------------------------------------------------------------------------*/
PListItem	ListAtIndex(list, index)
PList		list;
TIndex		index;
{
  PListItem	item;
  TIndex	now;

  if ((list == NULL) || (index > list->count))
    return NULL;

  if (index < list->count / 2)
  {
    now  = 0;
    item = list->head->next;
    while (now != index)
    {
      item = item->next;
      now++;
    }
  }
  else
  {
    now  = list->count - 1;
    item = list->head->back;
    while (now != index)
    {
      item = item->back;
      now--;
    }
  }

  return item;
}

/*______________________________ End of File ________________________________*/
