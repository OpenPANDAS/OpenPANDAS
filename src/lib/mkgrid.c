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
 *	Module:		MkGrid
 *	Description:	2D/3D simple grid generation
 *
 *	File name:	$RCSfile: mkgrid.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/mkgrid.c,v $
 *	Author:		Gernot Eipper
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/04/26 07:13:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: mkgrid.c,v $
 * Revision 4.1  2000/04/26 07:13:07  ammann
 * Grid-Modul jetzt allgemeiner: die Seiten der Vierecksnetze muessen nicht
 * mehr parallel sein; Eingabe der vier Eckpunkte des zu vernetzenden Gebiets
 * ueber GEOM-File.
 * Zusatz in mesh.c (Zeilen 3687+3690) war noetig, da dort Abfrage gegen
 * MACHEPS zu scharf (mit 1e2 multipliziert)
 *
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.9  1999/02/19 19:14:59  ellsiepe
 * Anpassungen, damit PANDAS 3D wieder laeuft
 *
 * Revision 3.8  1999/02/19 16:58:26  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.7  1999/01/25 12:55:07  ellsiepe
 * - Neue Aufrufsyntax fuer die PANDAS/GRID Kommandos: Minimum, Maximum und
 *   Elementzahl je Richtung (x, y, evtl. z)
 * - Saubere Fehlerabfragen bei Eingaben
 * - Ueberarbeitung der Texte
 *
 * Revision 3.6  1998/12/07 15:39:09  ellsiepe
 * Neues Macro "grid mat" zum setzen eines Material-Index in einem Rechteck
 *
 * Revision 3.5  1998/12/01 19:27:40  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.4  1998/09/14 13:51:16  ellsiepe
 * Warnungen von GCC bearbeitet
 *
 * Revision 3.3  1998/09/13 13:14:12  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
 * Revision 3.2  1998/07/03 18:34:15  ellsiepe
 * Gitter-Generator fuer QUAD-Gitter als Submodul (wie Visualisierung)
 *
 * Revision 3.1  1998/06/30 10:36:47  ellsiepe
 * Modul MKGRID in die LIB uebernommen
 *
 * Revision 3.0  1997/08/27 16:52:33  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/27  16:44:06  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 *
 * Revision 2.1  1997/08/27  15:58:08  ellsiepe
 * Erste Version im RCS/CVS.
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: mkgrid.c,v 4.1 2000/04/26 07:13:07 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "mkgrid.h"
#include "macro.h"
#include "main.h"
#include "text.h"


#if	(DIM==2)
#include "grid2d.h"
#endif

#if	(DIM==3)
#include "grid3d.h"
#endif

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "grid"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunGrid(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TCount	length;
  char	       *cmd;
  TIndex	i;

  if (MacroCheck(self, argc, argv, 1, 20))
  {
    if (argc == 1)			/* Keine Argumente ==> Grid-Modus an */
      MacroSetMode(MM_Grid);
    else
    {
      length = strlen(argv[1]) + 1;	/* Sonst: Speicher fuer Kommando ... */
      for (i=2 ; i<argc ; i++)
	length += strlen(argv[i]) + 1;
      AllocNew(cmd, char, length);

      strcpy(cmd, argv[1]);		/* ... Grid-Kommando erstellen ...   */
      for (i=2 ; i<argc ; i++)
      {
	strcat(cmd, " ");
	strcat(cmd, argv[i]);
      }

      MacroRunMode(MM_Grid,		/* ... im Gitter-Generator-Modus     */
		   cmd, FALSE);		/*     ausfuehren ...		     */

      Free(cmd);			/* ... und Speicher freigeben!	     */
    }
  }

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "return"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunReturn(
TIndex		self,
int		argc,
char	       *argv[])
{
  if (MacroCheck(self, argc, argv, 1, 1))
  {
    MacroSetMode(MM_Default);
    return TRUE;
  }

  return FALSE;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "gen"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunGen(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok = FALSE;
  TShapeType	stype = ST_None;
  TPhysType	ptype = PT_None;
  TValue	min_x, max_x;
  TCount	num_x;
  TValue	min_y, max_y;
  TCount	num_y;
#if (DIM ==3)
  TValue	min_z, max_z;
  TCount	num_z;
#endif

  macro = MacroGetByNumber(self);

#if   (DIM == 2)

  if (MacroCheck(self, argc, argv, 5, 5))
  {
    ok = ((stype = ShapeTypeFromId(argv[1])) != ST_None)
      && ((ptype =  PhysTypeFromId(argv[2])) != PT_None)
      && (sscanf(argv[3], SF_C, &num_x) == 1)
      && (sscanf(argv[4], SF_C, &num_y) == 1);

    if (ok)
    {
      Message((TXT("generating quad-mesh with %dx%d-elements ..."),
	       num_x, num_y));

      if (Grid2dGenerate(stype, ptype, num_x, num_y))
	Message((TXT("... ready with mesh generation!")));
      else
        Fatal((TXT("fatal error during mesh generation!")));
    }
    else
    {
      if      (stype == ST_None)
	MacroError(macro->keyword, (TXT("Unknown shape type: %s"), argv[1]));
      else if (ptype == PT_None)
	MacroError(macro->keyword, (TXT("Unknown physics type: %s"), argv[2]));
      else
	MacroError(macro->keyword, (TXT("Error in parameters")));

      MacroError(macro->keyword, (TXT("Error in grid generation")));
    }
  }

#else /* --> DIM == 3*/

  if (MacroCheck(self, argc, argv, 12, 12))
  {
    ok = ((stype = ShapeTypeFromId(argv[1])) != ST_None)
      && ((ptype =  PhysTypeFromId(argv[2])) != PT_None)
      && (sscanf(argv[ 3], SF_V, &min_x) == 1)
      && (sscanf(argv[ 4], SF_V, &max_x) == 1)
      && (sscanf(argv[ 5], SF_C, &num_x) == 1)
      && (sscanf(argv[ 6], SF_V, &min_y) == 1)
      && (sscanf(argv[ 7], SF_V, &max_y) == 1)
      && (sscanf(argv[ 8], SF_C, &num_y) == 1)
      && (sscanf(argv[ 9], SF_V, &min_z) == 1)
      && (sscanf(argv[10], SF_V, &max_z) == 1)
      && (sscanf(argv[11], SF_C, &num_z) == 1);

    if (ok)
    {
      Message((TXT("gen  : X range [%5.2f,%5.2f] with %2d elements"),
	       min_x, max_x, num_x));
      Message((TXT("gen  : Y range [%5.2f,%5.2f] with %2d elements"),
	       min_y, max_y, num_y));
      Message((TXT("gen  : Z range [%5.2f,%5.2f] with %2d elements"),
	       min_z, max_z, num_z));

      ok = Grid3dGenerate(stype, ptype,
			  min_x, max_x, num_x,
			  min_y, max_y, num_y,
			  min_z, max_z, num_z);
    }
    else
    {
      if      (stype == ST_None)
	MacroError(macro->keyword, (TXT("Unknown shape type: %s"), argv[1]));
      else if (ptype == PT_None)
	MacroError(macro->keyword, (TXT("Unknown physics type: %s"), argv[2]));
      else
	MacroError(macro->keyword, (TXT("Error in parameters")));

      MacroError(macro->keyword, (TXT("Error in grid generation")));
    }
  }

#endif /* DIM */

  return ok;
}

#if	(DIM==2)
/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "mat"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunMat(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok = FALSE;
  TCoord	min, max;
  TIndex	mat;
  TBool		first;
  TCount	count;
  TIndex	d;
  TCoord	emin, emax;
  TIndex	emat;

  if (MacroCheck(self, argc, argv, 6, 6))
  {
    ok = (sscanf(argv[1], SF_V, &min[X]) == 1)
      && (sscanf(argv[2], SF_V, &min[Y]) == 1)
      && (sscanf(argv[3], SF_V, &max[X]) == 1)
      && (sscanf(argv[4], SF_V, &max[Y]) == 1)
      && (sscanf(argv[5], SF_C, &mat   ) == 1);

    if (ok)
    {
      min[X] -= MACHEPS; max[X] += MACHEPS;
      min[Y] -= MACHEPS; max[Y] += MACHEPS;

      count = 0;
      ElemEACH(elem)
	first = TRUE;
	ElemNodeEACH(elem, node)
	  if (first)
	  {
	    for (d=0 ; d<DIM ; d++)
	      emin[d] = emax[d] = node->ref[d];
	    first = FALSE;
	  }
	  else
	  {
	    for (d=0 ; d<DIM ; d++)
	    {
	      emin[d] = MIN(emin[d], node->ref[d]);
	      emax[d] = MAX(emax[d], node->ref[d]);
	    }
	  }
	ElemNodeNEXT

	if (min[X] <= emin[X] && emin[X] <= max[X]
	 && min[Y] <= emin[Y] && emin[Y] <= max[Y]
	 && min[X] <= emax[X] && emax[X] <= max[X]
	 && min[Y] <= emax[Y] && emax[Y] <= max[Y])
	{
	  Message((TXT("mat %d: element %d: (%5.2f,%5.2f)-(%5.2f,%5.2f)"),
		    mat, elem->number, emin[X], emin[Y], emax[X], emax[Y]));
	  elem->mat = mat-1;
	  count++;
	}
      ElemNEXT

      Message((TXT("mat %d: %d elements: (%5.2f,%5.2f)-(%5.2f,%5.2f)"),
		    mat, count, min[X], min[Y], max[X], max[Y]));
    }

    if (!ok)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, (TXT("Error setting material")));
    }
  }

  return ok;
}
#endif	/* DIM==2 */

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "cstr"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunCstr(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok = FALSE;

  TIndex	axis;
  TIndex	side;
  TIndex	dof;

  if (MacroCheck(self, argc, argv, 4, 4))
  {
    ok = (sscanf(argv[1], SF_I, &axis) == 1)
      && (sscanf(argv[2], SF_I, &side) == 1)
      && (sscanf(argv[3], SF_I, &dof ) == 1);

    if (ok)
    {
      Message((TXT("cstr : axis: %1d, side: %2d, d.o.f.: %1d"),
	      axis, side, dof));
#if   (DIM == 2)
      ok = Grid2dConstrain(axis-1, side, dof-1);
#else /* DIM */
      ok = Grid3dConstrain(axis-1, side, dof-1);
#endif /* DIM */
    }

    if (!ok)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, (TXT("Error fixing side d.o.f.")));
    }
  }

  return ok;
}


/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "load"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunLoad(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok = FALSE;

  TIndex	axis;
  TIndex	side;
  TIndex	dof;
  TValue	load;

  if (MacroCheck(self, argc, argv, 5, 5))
  {
    ok = (sscanf(argv[1], SF_I, &axis) == 1)
      && (sscanf(argv[2], SF_I, &side) == 1)
      && (sscanf(argv[3], SF_I, &dof ) == 1)
      && (sscanf(argv[4], SF_V, &load) == 1);

    if (ok)
    {
      Message((TXT("load : axis: %1d, side: %2d, d.o.f.: %1d"),
	      axis, side, dof));
      Message((TXT("load : load: %7.2f N/m^2"), load));
#if   (DIM == 2)
      ok = Grid2dLoad(axis-1, side, dof-1, load);
#else /* DIM */
      ok = Grid3dLoad(axis-1, side, dof-1, load);
#endif /* DIM */
    }

    if (!ok)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, (TXT("Error applying side load")));
    }
  }

  return ok;
}


/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "forc"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunForce(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok = FALSE;
  TIndex	arg;
  TValue	x, y;
#if	(DIM==3)
  TValue	z;
#endif
  TIndex	dof;
  TValue	force;
  PDof		posdof;

  if (MacroCheck(self, argc, argv, 3+DIM, 3+DIM))
  {
    arg = 1;
    ok =       sscanf(argv[arg], SF_V, &x);	arg++;
    ok = ok && sscanf(argv[arg], SF_V, &y);	arg++;
#if	(DIM==3)
    ok = ok && sscanf(argv[arg], SF_V, &z);	arg++;
#endif

    ok = ok && sscanf(argv[arg], SF_I, &dof);	arg++;
    ok = ok && sscanf(argv[arg], SF_V, &force); arg++;

    if (ok)
    {
#if	(DIM==2)
      Message((TXT("force: position: (%.2g,%.2g), d.o.f.: %1d"), x, y, dof));
      Message((TXT("force: force: %7.2f N/m"), force));
#else
      Message((TXT("force: position: (%.2g,%.2g,%.2g), d.o.f.: %1d"),
	       x, y, z, dof));
      Message((TXT("force: force: %7.2f N"), force));
#endif

      NodeEACH(node)
	ok =	 (FABS(node->ref[X] - x) < MACHEPS);
	ok = ok && (FABS(node->ref[Y] - y) < MACHEPS);
#if	(DIM==3)
	ok = ok && (FABS(node->ref[Z] - z) < MACHEPS);
#endif
	if (ok)
	{
	  Message((TXT("force: node: %d"), NodeGlobal(node)));
	  posdof = NodeDof(node, dof-1);
	  DofType(posdof) = DT_F;
	  DofAssign(posdof) = DofDelta(posdof) = force;
	  break;
	}
      NodeNEXT
    }

    if (!ok)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, (TXT("No node at given position")));
    }
  }

  return ok;
}


#if   (DIM == 3)
/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "sload"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunSurfLoad(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok = FALSE;

  TValue	pos_x,pos_y;
  TValue	len_x,len_y;
  TIndex	dof;
  TValue	load;

  if (MacroCheck(self, argc, argv, 7, 7))
  {
    ok = (sscanf(argv[1], SF_V, &pos_x) == 1)
      && (sscanf(argv[2], SF_V, &pos_y) == 1)
      && (sscanf(argv[3], SF_V, &len_x) == 1)
      && (sscanf(argv[4], SF_V, &len_y) == 1)
      && (sscanf(argv[5], SF_I, &dof  ) == 1)
      && (sscanf(argv[6], SF_V, &load ) == 1);

    ok = ok && Grid3dSurfLoad(pos_x, pos_y, len_x, len_y, dof-1, load);

    if (!ok)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, (TXT("Error applying surface load")));
    }
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Ausfuehrungs-Funktion fuer das "scstr"-Macro		     *
\*---------------------------------------------------------------------------*/
static	TBool	RunSurfCstr(
TIndex		self,
int		argc,
char	       *argv[])
{
  PMacro	macro;
  TBool		ok = FALSE;

  TValue	pos_x,pos_y;
  TValue	len_x,len_y;
  TIndex	dof;
  TIndex	fix;

  if (MacroCheck(self, argc, argv, 7, 7))
  {
    ok = (sscanf(argv[1], SF_V, &pos_x) == 1)
      && (sscanf(argv[2], SF_V, &pos_y) == 1)
      && (sscanf(argv[3], SF_V, &len_x) == 1)
      && (sscanf(argv[4], SF_V, &len_y) == 1)
      && (sscanf(argv[5], SF_I, &dof  ) == 1)
      && (sscanf(argv[6], SF_I, &fix  ) == 1);

    ok = ok && Grid3dSurfConstrain(pos_x, pos_y, len_x, len_y, dof-1, fix);

    if (!ok)
    {
      macro = MacroGetByNumber(self);
      MacroError(macro->keyword, (TXT("Error fixing/freeing surface d.o.f.")));
    }
  }

  return ok;
}
#endif /* DIM */

/*---------------------------------------------------------------------------*\
 *		Initialisierung der mkgrid-Macros			     *
\*---------------------------------------------------------------------------*/
void		MkGridInit()
{
  /*___ Standard-Macros definieren __________________________________________*/

  MacroDefine("grid", "",
	      "[<command> <args>]",
	      TXT("Enter PANDAS/GRID grid generator or run grid commands"),
	      RunGrid);

  /*___ grid-Macros definieren ______________________________________________*/

  MacroDefPrompt(MM_Grid, "PANDAS/GRID> ");
  MacroSetMode	(MM_Grid);

  MacroDefine("grid", "",
	      "[<command> <args>]",
	      TXT("Duplicate of grid command inside PANDAS/GRID"),
	      RunGrid);

  MacroDefine("return", "r",
	      "",
	      TXT("Leave PANDAS/GRID grid generator"),
	      RunReturn);

  MacroDefine("cstr", "",
	      "<axis> <side> <dof>",
	      TXT("Constrain d.o.f. at mesh side (X=1,...)"),
	      RunCstr);

  MacroDefine("load", "",
	      "<axis> <side> <dof> <load>",
	      TXT("Apply line load at mesh side (X=1,...)"),
	      RunLoad);

  MacroDefine("force", "",
#if	(DIM==2)
	      "<pos_x> <pos_y> <dof> <force>",
#else
	      "<pos_x> <pos_y> <pos_z> <dof> <force>",
#endif
	      TXT("Apply point force at mesh node"),
	      RunForce);

#if	(DIM==2)
  MacroDefine("gen", "",
	      "<shapetype> <phystype> <nel_x> <nel_y>",
	      TXT("Generate simple quad mesh"),
	      RunGen);

  MacroDefine("mat", "",
	      "<min_x> <min_y> <max_x> <max_y> <mat>",
	      TXT("Set material index for the given rectangular region"),
	      RunMat);
#endif	/* DIM==2 */

#if (DIM == 3)
  MacroDefine("gen", "",
	      "<shapetype> <phystype> <min_x> <max_x> <nel_x> ...",
	      TXT("Generate simple quad mesh"),
	      RunGen);

  MacroDefine("sload", "",
	      "<pos_x, pos_Y> <len_x, len_y> <dof> <load>",
	      TXT("Apply surface load at part of surface"),
	      RunSurfLoad);

  MacroDefine("scstr", "",
	      "<pos_x, pos_y> <len_x, len_y> <dof> <fix?>",
	      TXT("Constrain/free a d.o.f. at part of surface"),
	      RunSurfCstr);

#endif /* DIM */

  MacroSetMode(MM_Default);
}

/*______________________________ End of File ________________________________*/
