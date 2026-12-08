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
 *	Module:		Mesh
 *	Description:	Finite element mesh: node renumbering
 *
 *	File name:	$RCSfile: me_ren.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_ren.c,v $
 *	Author:		Peter Ellsiepen (FElt)
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_ren.c,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.3  1999/02/19 16:58:19  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/07/10 11:33:51  ellsiepe
 * Ausganspunkt fuer Knoten-Renumerierung ist die globale Numerierung!
 *
 * Revision 3.1  1998/02/27 14:16:37  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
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
 * Revision 1.8  1997/04/01  16:14:09  ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.7  1996/11/06 18:42:02  ellsiepe
 * Anpassung an Aenderungen im Modul Mesh
 *
 * Revision 1.6  1996/07/30  16:12:21  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.5  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.4  1996/03/25  19:32:04  ellsiepe
 * "Taufe"; Anpassung fuer neue Datenstruktur TMesh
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
static	const char	id[] = "@(#) $Id: me_ren.c,v 4.0 1999/12/22 11:37:06 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*
    This file is part of the FElt finite element analysis package.
    Copyright (C) 1993,1994 Jason I. Gobat and Darren C. Atkinson

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program; if not, write to the Free Software
    Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
*/

/************************************************************************
 *
 * File:	renumber.c
 *
 * Description: Contains code to implement the Gibbs-Poole-Stockmeyer and
 *		Gibbs-King node renumbering algorithms for bandwidth/
 *		profile reduction.  Basically the code is taken from
 *		ACM-TOMS algorithms 508 and 509 and translated, by hand,
 *		into C code - thus the reason some of it looks fairly
 *		nasty.	The driver routine sitting on top of the
 *		original algorithms builds the necessary connectivity
 *		table from the node and element arrays.  If the renumbered
 *		graph does not have an improved bandwidth (or profile
 *		depending on the option being used) then no renumbering
 *		is done.
 *
 * History:	C translations, modifications and additions were
 *		initially made for v1.4 of FElt by J.I. Gobat
 *
 ************************************************************************/

# include <stdio.h>
# include <math.h>

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

/* !!! Das war in FElt
# include "fe.h"
!!! */

/* !!! Das war in FElt
# include "allocate.h"
!!! */
#define UnitOffset(ptr)			if (ptr) (ptr)--
#define ZeroOffset(ptr)			if (ptr) (ptr)++

/*------------- Eigene Includes ---------------------------------------------*/
#include "memory.h"
#include "util.h"
#include "mesh.h"

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static __thread TIndex idpth;
static __thread TIndex *nacum;
static __thread TIndex *nhigh;
static __thread TIndex *nlow;

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

#ifdef	__STDC__

void RestoreNodeNumbers (
   PNode	*node,
   TCount	*old_numbers,
   TCount	numnodes);
TCount *RenumberNodes (
   PNode	*node,
   PElem	*element,
   TCount	numnodes,
   TCount	numelts);
TCount *Reduce (
   TCount	**ndstk,
   TCount	*nd_degrees,
   TCount	*old_numbers,
   TCount	numnodes,
   TCount	max_degree,
   TCount	prof);
void ComputeBandwidth (
   TCount	**ndstk,
   TCount	numnodes,
   TCount	*nd_degrees,
   TCount	*old_numbers,
   TIndex	*ibw1,
   TIndex	*ipf1);
TIndex FindDiameter (
   TIndex	*snd1,
   TIndex	*snd2,
   TCount	**ndstk,
   TCount	numnodes,
   TCount	*nd_degrees,
   TIndex	*lvl,
   TIndex	*lvls1,
   TIndex	*lvls2,
   TIndex	*iwk,
   TIndex	*ndlst);
void DropTree (
   TIndex	iroot,
   TCount	**ndstk,
   TIndex	*lvl,
   TCount	*iwk,
   TCount	*nd_degrees,
   TIndex	*lvlwth,
   TIndex	*lvlbot,
   TIndex	*lvln,
   TIndex	*maxlw,
   TIndex	ibort);
void SortByDegree (
   TIndex	*stk1,
   TIndex	*stk2,
   TIndex	*x1,
   TIndex	x2,
   TCount	*nd_degrees);
void SetupLevels (
   TIndex	*lvl,
   TIndex	*lvls1,
   TIndex	*lvls2,
   TCount	numnodes);
TIndex SortBySize (
   TIndex	*size,
   TIndex	*stpt,
   TIndex	xc);
void PickLevel (
   TIndex	*lvls1,
   TIndex	*lvls2,
   TIndex	*ccstor,
   TIndex	idflt,
   TIndex	*isdir,
   TIndex	xc,
   TIndex	*size,
   TIndex	*stpt);
void ProduceNumbering (
   TIndex	snd,
   TIndex	*num,
   TCount	**ndstk,
   TIndex	*lvls2,
   TCount	*nd_degrees,
   TCount	*renum,
   TIndex	*lvlst,
   TIndex	*lstpt,
   TCount	numnodes,
   TIndex	nflg,
   TIndex	*ibw2,
   TIndex	*ipf2,
   TIndex	*ipfa,
   TIndex	isdir,
   TCount	ideg,
   TIndex	*stkd);
void ReduceProfile (
   TCount	numnodes,
   TCount	**ndstk,
   TCount	*new_numbers,
   TCount	*nd_degrees,
   TIndex	*lvls2,
   TIndex	*lvlst,
   TIndex	*lstpt,
   TIndex	*nxtnum,
   TIndex	*conect,
   TIndex	*smlst);
TIndex MinimumConnection (
   TIndex	*x,
   TIndex	xsze,
   TIndex	*y,
   TIndex	ysze,
   TIndex	*conlst,
   TIndex	*consze,
   TCount	**ndstk,
   TCount	*nd_degrees,
   TIndex	*smlst);
void DeleteGraphElement (
   TIndex	*set,
   TIndex	*setsze,
   TIndex	elemnt);
void FormLevel (
   TIndex	*set,
   TIndex	*setsze,
   TIndex	*lvlst,
   TIndex	*lstpt,
   TIndex	level);
void CheckReverse (
   TIndex	*bestbw,
   TIndex	*bestpf,
   TCount	*new_numbers,
   TCount	**ndstk,
   TCount	numnodes,
   TCount	*nd_degrees,
   TCount	*iwk);

#else	/* __STDC__ */

TCount *RenumberNodes ();
void	 RestoreNodeNumbers ();
TCount *Reduce ();
TIndex	 SortBySize ();
TIndex	 FindDiameter ();
void	 PickLevel();
void	 SortByDegree();
void	 SetupLevels ();
void	 ProduceNumbering ();
void	 ReduceProfile ();
TIndex	 MinimumConnection ();
void	 DeleteGraphElement ();
void	 FormLevel ();
void	 CheckReverse ();
void	 ComputeBandwidth ();
void	 DropTree ();

#endif	/* __STDC__ */

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : MeshNodeRenumber- Knoten renumerieren (Bandbreite!)	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : mesh	  (i  ) - Netz mit Knoten und Elementen		     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 01-03-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		MeshNodeRenumber(
PMesh		mesh)
{
  TCount     *old_numbers;
  PNodeArray	nodeArray;
  PElemArray	elemArray;

  Message(("Starte Bandbreitenoptimierung ..."));

  /*___ Knoten- und Element-Feld anlegen ____________________________________*/

  ArrayNew(nodeArray, PNode, MeshNodes(mesh));
  ArrayNew(elemArray, PElem, MeshElems(mesh));

  /*___ Knoten- und Element-Feld mit Zeigern aus den Listen fuellen _________*/

  MeshNodeEACH(mesh, node)
    ArrayAdd(nodeArray, node);
  MeshNodeNEXT

  MeshElemEACH(mesh, elem)
    ArrayAdd(elemArray, elem);
  MeshElemNEXT

  /*___ Numerierung initialisieren __________________________________________*/

  MeshNodeEACH(mesh, node)
    node->number = node->global;
  MeshNodeNEXT

  /*___ Knoten umnumerieren _________________________________________________*/

  UnitOffset(nodeArray.data);
  UnitOffset(elemArray.data);
  old_numbers = RenumberNodes(nodeArray.data, elemArray.data,
			      nodeArray.used, elemArray.used);
  ZeroOffset(nodeArray.data);
  ZeroOffset(elemArray.data);

  ZeroOffset(old_numbers);
  Free(old_numbers);

  /*___ Knoten- und Element-Feld freigeben __________________________________*/

  ArrayFree(nodeArray);
  ArrayFree(elemArray);
}

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
void RestoreNodeNumbers (node, old_numbers, numnodes)
   PNode	*node;
   TCount	*old_numbers;
   TCount	numnodes;
{
   TCount	i;

   if (old_numbers == NULL)
      return;

   for (i = 1 ; i <= numnodes ; i++)
      node [i] -> number = old_numbers [i];

   return;
}

/*---------------------------------------------------------------------------*/
TCount *RenumberNodes (node, element, numnodes, numelts)
   PNode	*node;
   PElem	*element;
   TCount	numnodes;
   TCount	numelts;
{
   TCount	*old_numbers;
   TCount	*new_numbers;
   TCount	**ndstk;
   TCount	*nd_degrees;
   char		*flags;
   char		flag;
   TCount	i,j;
   TCount	size_deg;
   TCount	max_degree;
   TCount	degree;
   TCount	connect;
   TCount	n;
   TCount	number;

   AllocNew (old_numbers, TCount, numnodes);
   UnitOffset (old_numbers);
   for (i = 1 ; i <= numnodes ; i++)
      old_numbers [i] = node [i] -> number;

   AllocNew (flags, char, numnodes);
   UnitOffset (flags);

   AllocNew (nd_degrees, TCount, numnodes);
   UnitOffset (nd_degrees);

   AllocNew (ndstk, TCount *, numnodes);
   UnitOffset (ndstk);
   for (i = 1 ; i <= numnodes ; i++) {
      AllocNew (ndstk [i], TCount, 20);
      UnitOffset (ndstk [i]);
   }

	/*
	 * these need to be dimensioned to the maximum
	 * number of levels - there should never be more than numnodes
	 * levels
	 */

   AllocNew (nacum, TIndex, numnodes); UnitOffset (nacum);
   AllocNew (nhigh, TIndex, numnodes); UnitOffset (nhigh);
   AllocNew (nlow, TIndex, numnodes); UnitOffset (nlow);

	/*
	 * form the connectivity table, ndstk, from the node and
	 * element arrays
	 */

   max_degree = 0;
   for (n = 1 ; n <= numnodes ; n++) {
      degree = 0;
      size_deg = 10;
      number = node[n] -> number;
      for (i = 1; i <= numnodes ; i++)
	 flags [i] = 0;

      for (i = 1 ; i <= numelts ; i++) {
	 flag = 0;
	 for (j = 1 ; j <= element[i] -> shape -> nodes ; j++) {
	    if (element[i] -> node[j-1] -> number == number) {
	       flag = 1;
	       break;
	    }
	 }

	 if (flag) {
	    for (j = 1 ; j <= element[i] -> shape -> nodes ; j++) {
	       connect = element[i] -> node[j-1] -> number;
	       if (flags [connect] || connect == number)
		  continue;

	       degree ++;
	       if (degree > size_deg) {
		  size_deg += 10;
		  ZeroOffset (ndstk [number]);
		  Allocate(ndstk[number],TCount,size_deg);
		  UnitOffset (ndstk [number]);
	       }

	       ndstk [number][degree] = connect;
	       flags [connect] = 1;
	    }
	 }
      }
      if (degree > max_degree)
	 max_degree = degree;

      nd_degrees [number] = degree;
   }

	/*
	 * call the main renumbering routine
	 */

   new_numbers = Reduce (ndstk,nd_degrees,old_numbers,numnodes,max_degree,1);

	/*
	 * Renumber the nodes and free the new_numbers array if we got
	 * something other than our old numbers back.  If we got NULL
	 * for new_numbers then we don't even need to keep the old_numbers
	 * because we're not going to rearrange anything and we'll just
	 * pass NULL back for old_numbers to indicate that nothing
	 * has been done.
	 */

   if (new_numbers != NULL) {
      for (i = 1 ; i <= numnodes ; i++)
	 node[i] -> number = new_numbers [i];
   }
   else {
      ZeroOffset (old_numbers); Free (old_numbers);
      old_numbers = NULL;
   }


	/*
	 * free the memory that we don't need anymore
	 */

   ZeroOffset (new_numbers); Free (new_numbers);
   ZeroOffset (flags); Free (flags);
   ZeroOffset (nd_degrees); Free (nd_degrees);

   for (i = 1 ; i <= numnodes ; i++) {
      ZeroOffset (ndstk [i]);
      Free (ndstk [i]);
   }

   ZeroOffset (ndstk); Free (ndstk);

   ZeroOffset (nacum); Free (nacum);
   ZeroOffset (nhigh); Free (nhigh);
   ZeroOffset (nlow); Free (nlow);

   return old_numbers;
}

/*---------------------------------------------------------------------------*/
TCount *Reduce (ndstk, nd_degrees, old_numbers, numnodes, max_degree, prof)
   TCount	**ndstk;
   TCount	*nd_degrees;
   TCount	*old_numbers;
   TCount	numnodes;
   TCount	max_degree;
   TCount	prof;
{
   TCount	i;
   TCount	*new_numbers;
   TIndex	*lvl,*lvls1,*lvls2;
   TIndex	*ccstor;
   TIndex	*stpt, *size;
   TCount	*iwk;
   TCount	flag;
   TIndex	stnode, rvnode, xc,
		stnum, sbnum;
   TIndex	ibw2, ipf2, ibw1, ipf1;
   TIndex	nflg;
   TIndex	isdir;
   TIndex	num;
   TIndex	lroot;
   TIndex	lvln, lvlwth, lvlbot, maxlw;
   TIndex	idflt,lowdg;
   TIndex	*ccblock;

   AllocNew (new_numbers, TCount, numnodes+1);
   UnitOffset (new_numbers);

   AllocNew (ccstor, TIndex, numnodes);
   UnitOffset (ccstor);

   AllocNew (lvl, TIndex, numnodes);
   AllocNew (lvls1, TIndex, numnodes);
   AllocNew (lvls2, TIndex, numnodes);
   UnitOffset (lvl);
   UnitOffset (lvls1);
   UnitOffset (lvls2);

	/*
	 * these are working arrays that other routines will need
	 */

   AllocNew (iwk, TCount, numnodes);
   UnitOffset (iwk);
   AllocNew (ccblock, TIndex, numnodes);
   UnitOffset (ccblock);

	/*
	 * these need to be as large as the number of connected components;
	 * there shouldn't be more than numnodes components
	 */

   AllocNew (stpt, TIndex, numnodes);
   AllocNew (size, TIndex, numnodes);
   UnitOffset (stpt);
   UnitOffset (size);

   ibw2 = ipf2 = 0;

   for (i = 1 ; i <= numnodes ; i++)
      new_numbers [i] = 0;

   ComputeBandwidth (ndstk, numnodes, nd_degrees, old_numbers, &ibw1, &ipf1);

   sbnum = 1;
   stnum = 1;

   for (i = 1 ; i <= numnodes ; i++) {
      if (nd_degrees [i] == 0) {
	 new_numbers [i] = stnum;
	 stnum--;
      }
   }

   flag = 1;
   while (flag) {
      lowdg = max_degree + 1;
      nflg = 1;
      isdir = 1;
      for (i = 1 ; i <= numnodes ; i++) {
	 if (nd_degrees [i] >= lowdg || new_numbers [i] > 0)
	    continue;

	 lowdg = nd_degrees [i];
	 stnode = i;
      }

      idflt = FindDiameter (&stnode, &rvnode, ndstk, numnodes, nd_degrees,
			    lvl, lvls1, lvls2, ccstor, ccblock);

      if (!prof) {
	 if (nd_degrees [stnode] > nd_degrees [rvnode]) {
	    nflg = -1;
	    stnode = rvnode;
	 }
      }

      SetupLevels (lvl, lvls1, lvls2, numnodes);

      xc = 0;
      lroot = 1;
      lvln = 1;
      for (i = 1 ; i <= numnodes ; i++) {
	 if (lvl [i] != 0)
	    continue;

	 xc++;
	 stpt [xc] = lroot;
	 DropTree (i, ndstk, lvl, (TCount *)ccstor, nd_degrees,
		   &lvlwth, &lvlbot, &lvln, &maxlw, numnodes);

	 size [xc] = lvlbot + lvlwth - lroot;
	 lroot = lvlbot + lvlwth;
	 lvln = lroot;
      }

      if (SortBySize (size, stpt, xc) != 0)
	 PickLevel (lvls1, lvls2, ccstor, idflt, &isdir, xc, size, stpt);

      isdir *= nflg;
      num = sbnum;

      if (prof) {
	 ReduceProfile (numnodes, ndstk, new_numbers, nd_degrees,
			   lvls2, lvls1, lvl, &num, ccblock, ccstor);

	 sbnum = num;

	 if (sbnum <= stnum)
	    continue;

	 CheckReverse (&ibw2, &ipf2, new_numbers, ndstk,
		       numnodes, nd_degrees, iwk);

	 flag = 0;
      }
      else {
	 if (isdir < 0)
	    num = stnum;

	 ProduceNumbering (stnode, &num, ndstk, lvls2, nd_degrees, new_numbers,
			   lvls1,lvl,numnodes,nflg,&ibw2,&ipf2,ccstor,isdir,
			   max_degree,ccblock);

	 if (isdir < 0)
	    stnum = num;
	 else if (isdir > 0)
	    sbnum = num;

	 if (sbnum > stnum)
	    flag = 0;
      }
   }
/*
   fprintf (stderr,"Initial Bandwidth = %d\n",ibw1);
   fprintf (stderr,"Initial Profile   = %d\n",ipf1);
   fprintf (stderr,"Final Bandwidth = %d\n",ibw2);
   fprintf (stderr,"Final Profile   = %d\n",ipf2);
*/
   ZeroOffset (lvl); Free (lvl);
   ZeroOffset (lvls1); Free (lvls1);
   ZeroOffset (lvls2); Free (lvls2);
   ZeroOffset (stpt); Free (stpt);
   ZeroOffset (size); Free (size);
   ZeroOffset (ccstor); Free (ccstor);
   ZeroOffset (iwk); Free (iwk);
   ZeroOffset (ccblock); Free (ccblock);

   if ((!prof && ibw2 < ibw1) || (prof && ipf2 < ipf1))
      return new_numbers;
   else
      return NULL;
}

/*---------------------------------------------------------------------------*/
void ComputeBandwidth (ndstk, numnodes, nd_degrees, old_numbers, ibw1, ipf1)
   TCount	**ndstk;
   TCount	numnodes;
   TCount	*nd_degrees;
   TCount	*old_numbers;
   TIndex	*ibw1, *ipf1;
{
   TCount	i,j;
   TIndex	itst,idif,irw;

   *ibw1 = *ipf1 = 0;

   for (i = 1 ; i <= numnodes ; i++) {

      irw = 0;
      for (j = 1 ; j <= nd_degrees [i] ; j++) {
	 itst = ndstk [i][j];
	 idif = old_numbers[i] - old_numbers[itst];

	 if (irw < idif)
	    irw = idif;
      }

      *ipf1 += irw;
      if (irw > *ibw1)
	 *ibw1 = irw;
   }

   return;
}

/*---------------------------------------------------------------------------*/
TIndex FindDiameter (snd1,snd2,ndstk,numnodes,nd_degrees,lvl,
		  lvls1,lvls2, iwk, ndlst)
   TIndex	*snd1, *snd2;
   TCount	**ndstk;
   TCount	numnodes;
   TCount	*nd_degrees;
   TIndex	*lvl, *lvls1, *lvls2;
   TIndex	*iwk;
   TIndex	*ndlst;
{
   TIndex	idflt;
   TIndex	snd, mtw1, mtw2;
   TIndex	lvln, lvlbot;
   TIndex	lvlwth, maxlw, ndxn, ndxl;
   TCount	i;
   TCount	flag;
   TCount	do_tree;

   ndxn = 0;
   mtw1 = 0;

   mtw2 = numnodes;
   snd = *snd1;

   flag = 0;
   do_tree = 1;
   while (1) {
      if (do_tree) {
	 for (i = 1 ; i <= numnodes ; i++)
	    lvl [i] = 0;

	 lvln = 1;

	 DropTree (snd, ndstk, lvl, (TCount *)iwk, nd_degrees, &lvlwth,
		   &lvlbot, &lvln, &maxlw, mtw2);

      }

      if (flag == 0 || do_tree == 0) {
	 flag = 1;

	 idpth = lvln - 1;
	 mtw1 = maxlw;

	 for (i = 1 ; i <= numnodes ; i++)
	    lvls1 [i] = lvl [i];

	 ndxn = 1;
	 ndxl = 0;
	 mtw2 = numnodes;

	 SortByDegree (ndlst, iwk + lvlbot - 1, &ndxl,
		       lvlwth, nd_degrees);
	 snd = ndlst [1];

	 do_tree = 1;
	 continue;
      }
      else {
	 if (idpth < lvln - 1) {
	    *snd1 = snd;
	    do_tree = 0;
	    continue;
	 }

	 if (maxlw < mtw2) {
	    mtw2 = maxlw;
	    *snd2 = snd;

	    for (i = 1 ; i <= numnodes ; i++)
	       lvls2 [i] = lvl [i];
	 }

	 if (ndxn != ndxl) {
	    ndxn++;
	    snd = ndlst [ndxn];
	    do_tree = 1;
	    continue;
	 }

	 if (mtw2 <= mtw1)
	    idflt = 2;
	 else
	    idflt = 1;

	 break;
      }
   }

   return idflt;
}

/*---------------------------------------------------------------------------*/
void DropTree (iroot, ndstk, lvl, iwk, nd_degrees, lvlwth,
	       lvlbot, lvln, maxlw, ibort)
   TIndex	iroot;
   TCount	**ndstk;
   TIndex	*lvl;
   TCount	*iwk;
   TCount	*nd_degrees;
   TIndex	*lvlwth;
   TIndex	*lvlbot;
   TIndex	*lvln;
   TIndex	*maxlw;
   TIndex	ibort;
{
   TCount	j;
   TIndex	itop;
   TIndex	inow;
   TIndex	itest;
   TIndex	lvltop;
   TIndex	iwknow,ndrow;

   *maxlw = 0;
   itop = *lvln;
   inow = *lvln;
   *lvlbot = *lvln;
   lvltop = *lvln + 1;
   *lvln = 1;

   lvl [iroot] = 1;
   iwk [itop] = iroot;

   while (1) {
      *lvln = *lvln + 1;
      while (1) {
	 iwknow = iwk [inow];
	 ndrow = nd_degrees [iwknow];

	 for (j = 1 ; j <= ndrow ; j++) {
	    itest = ndstk [iwknow][j];
	    if (lvl [itest] == 0) {
	       lvl [itest] = *lvln;
	       itop++;
	       iwk [itop] = itest;
	    }
	 }

	 inow++;
	 if (inow < lvltop)
	    continue;

	 *lvlwth = lvltop - *lvlbot;
	 if (*maxlw < *lvlwth)
	    *maxlw = *lvlwth;

	 if (*maxlw >= ibort || itop < lvltop)
	    return;

	 *lvlbot = inow;
	 lvltop = itop + 1;
	 break;
      }
   }
}

/*---------------------------------------------------------------------------*/
void SortByDegree (stk1, stk2, x1, x2, nd_degrees)
   TIndex	*stk1, *stk2;
   TIndex	*x1, x2;
   TCount	*nd_degrees;
{

   TIndex	ind, istk2, jstk2;
   TIndex	temp;
   TIndex	itest;
   TCount	i,j;

   ind = x2;
   while (1) {
      itest = 0;
      ind--;

      if (ind < 1)
	 break;

      for (i = 1 ; i <= ind ; i++) {
	 j = i+1;
	 istk2 = stk2 [i];
	 jstk2 = stk2 [j];

	 if (nd_degrees [istk2] <= nd_degrees [jstk2])
	    continue;

	 itest = 1;
	 temp = stk2 [i];
	 stk2 [i] = stk2 [j];
	 stk2 [j] = temp;
      }
      if (itest == 1)
	 continue;
      else
	 break;
   }

   for (i = 1 ; i <= x2 ; i++) {
      (*x1) ++;
      stk1 [*x1] = stk2 [i];
   }

   return;
}

/*---------------------------------------------------------------------------*/
void SetupLevels (lvl, lvls1, lvls2, numnodes)
   TIndex	*lvl;
   TIndex	*lvls1;
   TIndex	*lvls2;
   TCount	numnodes;
{
   TCount	i;
   TIndex	itemp;

   for (i = 1 ; i <= idpth ; i++)
      nacum [i] = 0;

   for (i = 1 ; i <= numnodes ; i++) {
      lvl [i] = 1;
      lvls2 [i] = idpth + 1 - lvls2 [i];
      itemp = lvls2 [i];

      if (itemp > idpth)
	 continue;

      if (itemp == lvls1 [i]) {
	 nacum [itemp] = nacum [itemp] + 1;
	 continue;
      }

      lvl [i] = 0;
   }

   return;
}

/*---------------------------------------------------------------------------*/
TIndex SortBySize (size, stpt, xc)
   TIndex	*size;
   TIndex	*stpt;
   TIndex	xc;
{
   TIndex	ind, temp, itest;
   TCount	i,j;

   if (xc == 0)
      return 0;

   ind = xc;
   while (1) {
      itest = 0;
      ind--;
      if (ind < 1)
	 return 1;

      for (i = 1 ; i <= ind ; i++) {
	 j = i + 1;
	 if (size [i] >= size [j])
	    continue;

	 itest = 1;
	 temp = size [i];
	 size [i] = size [j];
	 size [j] = temp;

	 temp = stpt [i];
	 stpt [i] = stpt [j];
	 stpt [j] = temp;
      }

      if (itest == 1)
	 continue;
      else
	 break;
   }

   return 1;
}

/*---------------------------------------------------------------------------*/
void PickLevel (lvls1, lvls2, ccstor, idflt, isdir, xc, size, stpt)
   TIndex	*lvls1, *lvls2;
   TIndex	*ccstor;
   TIndex	idflt;
   TIndex	*isdir;
   TIndex	xc;
   TIndex	*size;
   TIndex	*stpt;
{
   TCount	i,k,j;
   TIndex	end, it;
   TIndex	max1, max2;
   TIndex	inode;
   TIndex	lvlnh, lvlnl;

   for (i = 1 ; i <= xc ; i++) {
      j = stpt [i];
      end = size [i] + j - 1;

      for (k = 1 ; k <= idpth ; k++) {
	 nhigh [k] = nacum [k];
	 nlow [k] = nacum [k];
      }

      for (k = j ; k <= end ; k++) {
	 inode = ccstor [k];

	 lvlnh = lvls1 [inode];
	 nhigh [lvlnh] ++;

	 lvlnl = lvls2 [inode];
	 nlow [lvlnl] ++;
      }
      max1 = max2 = 0;

      for (k = 1 ; k <= idpth ; k++) {
	 if (2*nacum [k] != nlow [k] + nhigh [k]) {
	    if (nhigh [k] > max1)
	       max1 = nhigh [k];

	    if (nlow [k] > max2)
	       max2 = nlow [k];
	 }
      }

      it = 1;
      if (max1 > max2)
	 it = 2;
      else if (max1 == max2)
	 it = idflt;

      if (it != 2) {
	 if (i == 1)
	    *isdir = -1;

	 for (k = j ; k <= end ; k++) {
	    inode = ccstor [k];
	    lvls2 [inode] = lvls1 [inode];
	 }

	 for (k = 1 ; k <= idpth ; k++)
	    nacum [k] = nhigh [k];

	 continue;
      }

      for (k = 1 ; k <= idpth ; k++)
	 nacum [k] = nlow [k];
   }

   return;
}

/*---------------------------------------------------------------------------*/
void ProduceNumbering (snd, num, ndstk, lvls2, nd_degrees, renum, lvlst,
		       lstpt, numnodes, nflg, ibw2, ipf2,ipfa,isdir,ideg,stkd)
   TIndex	snd;
   TIndex	*num;
   TIndex	*lvls2;
   TCount	**ndstk;
   TCount	*nd_degrees;
   TCount	*renum;
   TIndex	*lvlst;
   TIndex	*lstpt;
   TCount	numnodes;
   TIndex	nflg;
   TIndex	*ibw2;
   TIndex	*ipf2;
   TIndex	*ipfa;
   TIndex	isdir;
   TCount	ideg;
   TIndex	*stkd;
{
   TIndex	*stka, *stkb, *stkc;
   TIndex	xa, xb, xc, xd, cx;
   TIndex	end;
   TIndex	test, nstpt, lvln;
   TIndex	inx, nbw;
   TIndex	lst, lnd, ipro;
   TCount	i,j;
   TIndex	max;

   stka = nhigh;
   stkb = nlow;
   stkc = nacum;

   for (i = 1 ; i <= numnodes ; i++)
      ipfa [i] = 0;

   nstpt = 1;
   for (i = 1 ; i <= idpth ; i++) {
      lstpt [i] = nstpt;
      for (j = 1 ; j <= numnodes ; j++) {
	 if (lvls2 [j] == i) {
	    lvlst [nstpt] = j;
	    nstpt++;
	 }
      }
   }

   lstpt [idpth + 1] = nstpt;
   lvln = 0;
   if (nflg < 0)
      lvln = idpth + 1;

   xc = 1;
   stkc [xc] = snd;

   while (1) {

      cx = 1;
      xd = 0;
      lvln += nflg;
      lst = lstpt [lvln];
      lnd = lstpt [lvln + 1] - 1;

      while (1) {
	 ipro = stkc [cx];
	 renum [ipro] = *num;
	 *num += isdir;
	 end = nd_degrees [ipro];
	 xa = xb = 0;
	 for (i = 1 ; i <= end ; i++) {
	    test = ndstk [ipro][i];
	    inx = renum [test];

	    if (inx != 0) {
	       if (inx < 0)
		  continue;

	       nbw = (renum [ipro] - inx) * isdir;
	       if (isdir > 0)
		  inx = renum [ipro];

	       if (ipfa [inx] < nbw)
		  ipfa [inx] = nbw;

	       continue;
	    }

	    renum [test] = -1;
	    if (lvls2 [test] != lvls2 [ipro]) {
	       xb++;
	       stkb [xb] = test;
	       continue;
	    }

	    xa++;
	    stka [xa] = test;
	 }

	 if (xa != 0) {
	    if (xa != 1)
	       SortByDegree (stkc, stka, &xc, xa, nd_degrees);
	    else {
	       xc++;
	       stkc [xc] = stka [xa];
	    }
	 }

	 if (xb != 0) {
	    if (xb != 1)
	       SortByDegree (stkd, stkb, &xd, xb, nd_degrees);
	    else {
	       xd++;
	       stkd [xd] = stkb [xb];
	    }
	 }

	 cx++;
	 if (xc >= cx)
	    continue;

	 max = ideg + 1;
	 snd = numnodes + 1;

	 for (i = lst ; i <= lnd ; i++) {
	    test = lvlst [i];

	    if (renum [test] != 0 || nd_degrees [test] >= max)
	       continue;

	    renum [snd] = 0;
	    renum [test] = -1;
	    max = nd_degrees [test];
	    snd = test;
	 }

	 if (snd != numnodes + 1) {
	    xc++;
	    stkc [xc] = snd;
	    continue;
	 }

	 break;
      }

      if (xd == 0)
	 break;

      for (i = 1 ; i <= xd ; i++)
	 stkc [i] = stkd [i];

      xc = xd;
      continue;
   }

   for (i = 1 ; i <= numnodes ; i++) {
      if (ipfa [i] > *ibw2)
	 *ibw2 = ipfa [i];

      *ipf2 += ipfa [i];
   }

   return;
}

/*---------------------------------------------------------------------------*/
void ReduceProfile (numnodes, ndstk, new_numbers, nd_degrees,
		    lvls2, lvlst, lstpt, nxtnum, conect, smlst)
   TCount	numnodes;
   TCount	**ndstk;
   TCount	*new_numbers;
   TCount	*nd_degrees;
   TIndex	*lvls2;
   TIndex	*lvlst;
   TIndex	*lstpt;
   TIndex	*nxtnum;
   TIndex	*conect;
   TIndex	*smlst;
{
   TIndex	*s2,*s3,*q;
   TIndex	s2sze, s3sze, qptr, consze;
   TIndex	nstpt;
   TCount	i,j;
   TIndex	level;
   TCount	quit_flag;
   TIndex	iq, ns2;
   TIndex	m;

   s2 = nhigh;
   s3 = nlow;
   q = nacum;

   nstpt = 1;
   for (i = 1 ; i <= idpth ; i++) {
      lstpt [i] = nstpt;
      for (j = 1 ; j <= numnodes ; j++) {
	 if (lvls2 [j] == i) {
	    lvlst [nstpt] = j;
	    nstpt++;
	 }
      }
   }

   lstpt [idpth + 1] = nstpt;
   level = 1;

   FormLevel (s2, &s2sze, lstpt, lvlst, level);

   while (1) {
      FormLevel (s3, &s3sze, lstpt, lvlst, level+1);
      qptr = 0;

      while (1) {
	 m = MinimumConnection (s2, s2sze, s3, s3sze, conect, &consze,
				ndstk, nd_degrees, smlst);

	 new_numbers [m] = *nxtnum;
	 (*nxtnum) ++;
	 DeleteGraphElement (s2, &s2sze, m);

	 if (consze > 0) {
	    for (i = 1 ; i <= consze ; i++) {
	       qptr++;
	       q [qptr] = conect [i];
	       DeleteGraphElement (s3, &s3sze, conect [i]);
	    }
	 }

	 if (s2sze > 0) {

	    if (s3sze > 0)
	       continue;

	    for (i = 1 ; i <= s2sze ; i++) {
	       ns2 = s2 [i];
	       new_numbers [ns2] = *nxtnum;
	       (*nxtnum) ++;
	    }
	 }
	 else {
	    if (s3sze > 0) {
	       for (i = 1 ; i <= s3sze ; i++) {
		  qptr++;
		  q [qptr] = s3 [i];
	       }
	    }
	 }

	 level++;
	 if (level >= idpth) {
	    quit_flag = 1;
	    break;
	 }

	 for (i = 1 ; i <= qptr ; i++)
	    s2 [i] = q[i];

	 s2sze = qptr;

	 quit_flag = 0;
	 break;
      }
      if (quit_flag)
	 break;
   }

   for (i = 1 ; i <= qptr ; i++) {
      iq = q [i];
      new_numbers [iq] = *nxtnum;
      (*nxtnum) ++;
   }

   return;
}

/*---------------------------------------------------------------------------*/
TIndex MinimumConnection (x, xsze, y, ysze, conlst, consze,
		       ndstk, nd_degrees, smlst)
   TIndex	*x;
   TIndex	xsze;
   TIndex	*y;
   TIndex	ysze;
   TIndex	*conlst;
   TIndex	*consze;
   TCount	**ndstk;
   TCount	*nd_degrees;
   TIndex	*smlst;
{
   TCount	i,j,k;
   TIndex	ix;
   TIndex	lstsze;
   TIndex	mincon;
   TIndex	irowdg;
   TCount	quit_flag;

   mincon = 0;
   *consze = ysze + 1;
   for (i = 1 ; i <= xsze ; i++) {

      lstsze = 0;
      ix = x [i];
      irowdg = nd_degrees [ix];

      quit_flag = 0;
      for (j = 1 ; j <= ysze ; j++) {
	 for (k = 1 ; k <= irowdg ; k++) {

	    ix = x [i];
	    if (ndstk [ix][k] != y [j])
	       continue;

	    smlst [lstsze + 1] = y [j];
	    lstsze ++;

	    if (lstsze >= *consze) {
	       quit_flag = 1;
	       break;
	    }

	    break;
	 }
	 if (quit_flag)
	    break;
      }

      if (lstsze <= 0) {
	 *consze = 0;
	 return x [i];
      }

      *consze = lstsze;
      for (j = 1 ; j <= lstsze ; j++)
	 conlst [j] = smlst [j];

      mincon = x [i];
   }

   return mincon;
}

/*---------------------------------------------------------------------------*/
void DeleteGraphElement (set, setsze, elemnt)
   TIndex	*set;
   TIndex	*setsze;
   TIndex	elemnt;
{
   TCount	i,j;

   if (*setsze <= 1) {
      *setsze = 0;

      return;
   }

   for (i = 1 ; i <= *setsze ; i++) {
      if (set [i] == elemnt)
	 break;
   }

   (*setsze) --;
   for (j = i ; j <= *setsze ; j++)
      set [j] = set [j+1];

   return;
}

/*---------------------------------------------------------------------------*/
void FormLevel (set, setsze, lstpt, lvlst, level)
   TIndex	*set;
   TIndex	*setsze;
   TIndex	*lvlst;
   TIndex	*lstpt;
   TIndex	level;
{
   TIndex	upper, lower;
   TCount	i;

   lower = lstpt [level];
   upper = lstpt [level + 1] - 1;
   *setsze = 1;

   for (i = lower ; i <= upper ; i++) {
      set [*setsze] = lvlst [i];
      (*setsze) ++;
   }

   (*setsze) --;
   return;
}

/*---------------------------------------------------------------------------*/
void CheckReverse (bestbw, bestpf, new_numbers, ndstk,
		   numnodes, nd_degrees, iwk)
   TIndex	*bestbw;
   TIndex	*bestpf;
   TCount	*new_numbers;
   TCount	**ndstk;
   TCount	numnodes;
   TCount	*nd_degrees;
   TCount	*iwk;
{
   TCount	i;
   TIndex	rev_bw, rev_pf;

   for (i = 1 ; i <= numnodes ; i++)
      iwk [i] = numnodes - new_numbers [i] + 1;

   ComputeBandwidth (ndstk,numnodes,nd_degrees,new_numbers,bestbw,bestpf);
   ComputeBandwidth (ndstk,numnodes,nd_degrees,iwk,&rev_bw,&rev_pf);
/*
   fprintf (stderr,"bestbw = %d, bestpf = %d\n",*bestbw,*bestpf);
   fprintf (stderr,"rev_bw = %d, rev_pf = %d\n",rev_bw, rev_pf);
*/
   if (rev_pf >= *bestpf)
      return;

   for (i = 1 ; i <= numnodes ; i++)
      new_numbers [i] = iwk [i];

   *bestpf = rev_pf;
   *bestbw = rev_bw;

   return;
}

/*______________________________ End of File ________________________________*/
