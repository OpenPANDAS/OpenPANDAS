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
 *	Module:		Utilities
 *	Description:	This is the header file for util.c.
 *
 *	File name:	$RCSfile: util.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/util.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: util.h,v $
 * Revision 4.0  1999/12/22 11:37:07  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.2  1999/02/19 16:58:33  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.1  1998/06/04 15:13:43  ellsiepe
 * Macros fuer Arrays ueberarbeitet; neues Macro ArrayUSED
 *
 * Revision 3.0  1997/08/27 16:51:57  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.7  1996/07/30  16:05:58  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.6  1996/07/03  14:43:46  ellsiepe
 * ArrayNew nicht mehr mit Komma-Operator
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

#ifndef UTIL_H						/* include only once */
#define UTIL_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef void			*PItemData;
typedef struct _ListItem	*PListItem;
typedef struct _List		*PList;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "error.h"
#include "memory.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*------------- Function Arguments ------------------------------------------*/

typedef void	(*FListAction ) (PItemData);
typedef int	(*FListCompare) (const void *, const void *);

/*------------- ListItem ----------------------------------------------------*/

typedef struct _ListItem
{
  PListItem	back;			/* Zeiger auf Vorgaenger	     */
  PListItem	next;			/* Zeiger auf Nachfolger	     */
  char		data;			/* Beginn der Daten		     */

} TListItem;

/*------------- List -------------------------------------------------------*/

typedef struct _List
{
  TCount	count;			/* Anzahl Listeneintraege	     */
  PListItem	head;			/* Erster Listeneintrag		     */

} TList;

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Array-Macros (1D)
 *---------------------------------------------------------------------------
 *
 * ArrayTypedef(StructName,ElemType,ArrayType)
 *
 * ArrayNew(array,type,size)		- Erzeuge Feld der Groesse size
 * ArrayResize(array,type,size)		- Veraendere Feld-Groesse
 * ArrayFree(array)			- Loesche Feld
 * ArrayUsed(array)			- Zahl der benutzen Eintraege
 * ArraySize(array)			- Groesse Feld
 * ArrayAdd(array,item)			- Haenge einen Eintrag hinten an
 * ArrayAt(array,index)			- Element bei Position index
 * ArrayFor(array,type,walk,i1,i2,doit) - for-Schleife ueber die  Elemente
 *					  im Bereich i1 <= i <= i2
 * ArrayForeach(array,type,walk,doit)	- for-Schleife ueber alle Elemente
 *
 * ArraySort(array,type,compare)	- Fuehre QuickSort auf Feld durch
 * ArraySearch(array,type,key,compare)	- Fuehre BinSearch auf Feld durch
 *
 *---------------------------------------------------------------------------
 *		Array-Macros (2D)
 *---------------------------------------------------------------------------
 *
 * Array2Typedef(StructName,ElemType,ArrayType)
 *
 * Array2New(array,type,rows,cols)	- Erzeuge Feld mit Groesse rows*cols
 * Array2Free(array)			- Loesche Feld
 * Array2At(array,row,col)		- Gib Element bei Position (row,col)
 * Array2Foreach(array,type,walk,doit)	- for-Schleife ueber alle Elemente
 *
\*---------------------------------------------------------------------------*/

#define ArrayTypedef(_StructName,TElemType,TArrayType)	\
typedef struct _StructName			\
{						\
  TCount	used;				\
  TCount	size;				\
  TElemType    *data;				\
} TArrayType

#define ArrayNew(array,type,Size)		\
{						\
  (array).used = 0;				\
  (array).size = Size;				\
  AllocNew((array).data,type,Size);		\
}

#define ArrayResize(array,type,Size)		\
{						\
  (array).size = Size;				\
  Allocate((array).data,type,Size);		\
}

#define ArrayFree(array)			\
{						\
  (array).size = 0;				\
  (array).used = 0;				\
  Free((array).data);				\
}

#define ArrayUsed(array) \
	((array).used)

#define ArraySize(array) \
	((array).size)

#define ArrayAt(array,index) \
	((array).data[index])

#define ArrayAdd(array,item)			\
  if (ArrayUsed(array) < ArraySize(array))	\
  {						\
    ArrayAt(array, ArrayUsed(array)) = item;	\
    ArrayUsed(array)++;				\
  }						\
  else						\
    Warning(("ArrayAdd: Array ist voll!"))

#define ArrayDel(array,index)			\
  if (index <  ArrayUsed(array))	\
  {						\
    int i;              \
    for(i=index; i< ArrayUsed(array); i++)  \
    {                   \
        ArrayAt(array, index) = ArrayAt(array, index+1);	\
    } \
    ArrayUsed(array)--;				\
  }						\
  else						\
    Warning(("ArrayDel: Index out of used range!"))

#define ArrayFor(array,type,walk,i1,i2,doit)	\
{						\
  TIndex	index;				\
  type	       *walk;				\
						\
  walk	= &ArrayAt(array,i1);			\
  for (index=(i1) ; index <= (i2) ; index++)	\
  {						\
    { doit; }					\
    walk++;					\
  }						\
}

#define ArrayForeach(array,type,walk,doit)	\
{						\
  TIndex	count;				\
  type	       *walk;				\
						\
  count =  ArraySize(array);			\
  walk	= &ArrayAt(array,0);			\
  while (count--)				\
  {						\
    { doit; }					\
    walk++;					\
  }						\
}

#define ArrayFOR(array,type,walk,i1,i2)		\
{						\
  TCount	_l_;				\
  TIndex	_i_;				\
  type	       *walk;				\
						\
  _l_  = (i2);					\
  walk = &ArrayAt(array, (i1)-1);		\
  for (_i_=(i1) ; _i_<=_l_ ; _i_++)		\
  {						\
    walk++;					\
    {

#define ArrayUSED(array,type,walk)		\
{						\
  TCount	_n_;				\
  TIndex	_i_;				\
  type	       *walk;				\
						\
  _n_  = ArrayUsed(array);			\
  walk =  &ArrayAt(array, -1);			\
  for (_i_=0 ; _i_<_n_ ; _i_++)			\
  {						\
    walk++;					\
    {

#define ArrayEACH(array,type,walk)		\
{						\
  TCount	_n_;				\
  TIndex	_i_;				\
  type	       *walk;				\
						\
  _n_  = ArraySize(array);			\
  walk =  &ArrayAt(array, -1);			\
  for (_i_=0 ; _i_<_n_ ; _i_++)			\
  {						\
    walk++;					\
    {

#define ArrayBREAK  break;

#define ArrayNEXT				\
    }						\
  }						\
}

#define ArraySort(array,type,compare)		\
	qsort((void *)(array).data, (array).size, sizeof(type), compare)

#define ArraySearch(array,type,key,compare)	\
	(type *) bsearch(&key,		\
	      (void *)(array).data, (array).size, sizeof(type), compare)

#define Array2Typedef(_StructName,TElemType,TArrayType) \
typedef struct _StructName			\
{						\
  TCount	rows;				\
  TCount	cols;				\
  TElemType    *data;				\
  TElemType   **refs;				\
} TArrayType

#define Array2New(array,type,Rows,Cols)		\
{						\
  TIndex	col;				\
  (array).rows = Rows;				\
  (array).cols = Cols;				\
  AllocNew((array).data,type  ,(Rows)*(Cols));	\
  AllocNew((array).refs,type *,       (Cols));	\
  for (col=0 ; col < (Cols) ; col++)		\
    (array).refs[col] = &((array).data[col*(Rows)]); \
}

#define Array2Resize(array,type,Rows,Cols)	\
{						\
  TIndex	col;				\
  (array).rows = Rows;				\
  (array).cols = Cols;				\
  Allocate((array).data,type  ,(Rows)*(Cols));	\
  Allocate((array).refs,type *,       (Cols));	\
  for (col=0 ; col < (Cols) ; col++)		\
    (array).refs[col] = &((array).data[col*(Rows)]); \
}

#define Array2Free(array)			\
  (array).rows = 0,				\
  (array).cols = 0,				\
  Free((array).data)

#define Array2At(array,row,col)			\
	((array).refs[col][row])

#define Array2Foreach(array,type,walk,doit)	\
{						\
  TIndex	count;				\
  type	       *walk;				\
						\
  count = (array).rows * (array).cols;		\
  walk	= &Array2At(array,0,0);			\
  while (count--)				\
  {						\
    { doit; }					\
    walk++;					\
  }						\
}

/*---------------------------------------------------------------------------*\
 *		Listen-Macros
 *---------------------------------------------------------------------------*
 *
 * ListInit(list)			- Erzeuge Liste (list ist Zeiger!)
 *
 * ListSize(list)			- Groesse der Liste
 *
 * ListData(item, type)			- type-Zeiger auf Listeneintrag-Daten
 *
 * ListAddFirst(list,type,count)	- Erzeuge neuen Listeneintrag mit
 *					  count type-Elementen, wird vorn
 *					  angehaengt
 * ListAddLast(list,type,count)		- Erzeuge neuen Listeneintrag mit
 *					  count type-Elementen, wird hinten
 *					  angehaengt
 * ListDel(list,data)			- Loesche Eintrag mit Daten data
 *
 * ListAt(list,type,index)		- Listendaten an Position index
 *
 * ListFor(list,type,walk,cond,doit)	- "For"-Schleife ueber die Liste:
 *					  falls cond erfuellt ist, wird
 *					  doit ausgefuehrt
 * ListForeach(list,type,walk,doit)	- "For"-Schleife ueber gesamte Liste:
 *					  fuer jeden Eintrag wird doit ausgef.
 *
\*---------------------------------------------------------------------------*/

#define ListInit(list)			\
{					\
  AllocNew(list, TList, 1);		\
  ListNew(list);			\
}

#define ListSize(list) \
	((list)->count)

#define ListData(item,type) \
	((type *) &(item->data))

#define ListItemData(item) \
	ListData(item, void)

#define ListAddFirst(list,type,count) \
	((type *) ListItemAddFirst(list, ListItemNew(count*sizeof(type))))

#define ListAddLast(list,type,count) \
	((type *) ListItemAddLast(list, ListItemNew(count*sizeof(type))))

#define ListDel(list,data) \
	ListItemFree(ListItemGet(list, data))

#define ListAt(list,type,index) \
	ListData(ListAtIndex(list, index), type)

#define ListFor(list,type,walk,cond,doit)	\
{						\
  PListItem	item, next;			\
  type	       *walk;				\
						\
  if ((list) != NULL)				\
  {						\
    item = (list)->head->next;			\
    while (item != (list)->head)		\
    {						\
      next = item->next;			\
      walk = ListData(item, type);		\
      if (cond) { doit; }			\
      item = next;				\
    }						\
  }						\
}

#define ListForeach(list,type,walk,doit)	\
{						\
  PListItem	item, next;			\
  type	       *walk;				\
						\
  if ((list) != NULL)				\
  {						\
    item = (list)->head->next;			\
    while (item != (list)->head)		\
    {						\
      next = item->next;			\
      walk = ListData(item, type);		\
      { doit; }					\
      item = next;				\
    }						\
  }						\
}

#define ListFOR(list,type,walk,cond)		\
{						\
  PListItem	_item_, _next_;			\
  type	       *walk;				\
						\
  if ((list) != NULL)				\
  {						\
    _item_ = (list)->head->next;		\
    while (_item_ != (list)->head)		\
    {						\
      _next_ = _item_->next;			\
      walk = ListData(_item_, type);		\
      if (cond)					\
      {

#define ListEACH(list,type,walk)		\
{						\
  PListItem	_item_, _next_;			\
  type	       *walk;				\
						\
  if ((list) != NULL)				\
  {						\
    _item_ = (list)->head->next;		\
    while (_item_ != (list)->head)		\
    {						\
      _next_ = _item_->next;			\
      walk = ListData(_item_, type);		\
      {

#define ListNEXT				\
      }						\
      _item_ = _next_;				\
    }						\
  }						\
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

EXTERN(void,		ListNew,	       (PList		list));
EXTERN(void,		ListFree,	       (PList		list));

EXTERN(PListItem,	ListItemNew,	       (TCount		size));
EXTERN(void,		ListItemFree,	       (PList		list,
						PListItem	item));

EXTERN(PItemData,	ListItemAddFirst,      (PList		list,
						PListItem	item));
EXTERN(PItemData,	ListItemAddLast,       (PList		list,
						PListItem	item));

EXTERN(PListItem,	ListItemGet,	       (PList		list,
						PItemData	data));
EXTERN(void,		ListItemInsert,        (PList		list,
						PListItem	item,
						FListCompare	compare));

EXTERN(PListItem,	ListSearch,	       (PList		list,
						PItemData	key,
						FListCompare	compare));
EXTERN(PListItem,	ListAtIndex,	       (PList		list,
						TIndex		index));

#endif	/* UTIL_H */

/*______________________________ End of File ________________________________*/
