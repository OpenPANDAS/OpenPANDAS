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
 *	Module:		TRIANGLE
 *	Description:	Interface to mesh generator TRIANGLE
 *
 *	File name:	$RCSfile: me_tri.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/me_tri.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/11/03 15:52:21 $
 *
 *---------------------------------------------------------------------------*
 * $Log: me_tri.c,v $
 * Revision 4.1  2000/11/03 15:52:21  ammann
 * Modifikationen, damit Bubble-Knoten erzeugt werden kann (MINI-Element)
 *
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.8  1999/09/02 15:37:07  ellsiepe
 * Alle Texte mit TXT(..)-Macro fuer gettext
 *
 * Revision 3.7  1999/02/19 16:58:22  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.6  1999/01/25 13:11:17  ellsiepe
 * Neue Datenstruktur fuer alle Daten der Ortsadaptivitaet: TMeshAdaptData
 *
 * Revision 3.5  1998/12/02 11:56:40  ellsiepe
 * Bug beim Schreiben des Polyfile: Punkte haben NIE Attribute oder Marker
 *
 * Revision 3.4  1998/12/01 19:27:37  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.3  1998/08/12 08:40:42  ellsiepe
 * Martin Ammann: Adaptivitaet mit Wiedervernetzung - ALPHA RELEASE -
 *
 * Revision 3.2  1998/02/27 14:16:38  ellsiepe
 * Matrix: Iterative Loeser mit einfacher Steuerung Vorkonditionierung
 * Status: Netz-Hierarchie wird mit abgespeichert
 * Netz: Ueberarbeitung aller Iteratoren (MeshxxxxEACH/NEXT statt xxxxEACH/NEXT)
 * Netz: Wegfall der Macros MeshCurrent/MeshRestore
 * Allgemein: Korrekturen wegen GCC-Warnungen
 *
 * Revision 3.1  1997/10/06 16:16:12  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.1  1997/10/06 15:00:45  ellsiepe
 * Angabe von <shape_type> und <phys_type> bei Macro "meshgen" ist optional
 *
 * Revision 3.0  1997/08/27 16:51:45  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 1.5  1997/08/27  16:49:31  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 1.4  1997/08/14  08:05:00  ellsiepe
 * Fehlermeldung bei Projektionsfehler in BoundPartProject
 *
 * Revision 1.3  1997/08/07  11:38:11  ellsiepe
 * Compiler-Warnungen von GCC (Linux) bereinigt
 *
 * Revision 1.2  1997/06/19 11:36:57  ellsiepe
 * Berechnung der Rand-Splines geschieht beim Laden (Modul FILES)
 *
 * Revision 1.1  1997/06/18  08:01:09  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: me_tri.c,v 4.1 2000/11/03 15:52:21 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

#if	(DIM==2)

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "me_tri.h"			/* prototyping			     */
#include "files.h"
#include "text.h"

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TBool		bubble   = FALSE;		/* Bubble-Function?? */

/*===========================================================================*\
 *------------- Static Prototypes -------------------------------------------*
\*===========================================================================*/

STATIC( TBool,		GenFourthNode,         (char	       *basename,
						TIndex		reflevel));

/*===========================================================================*\
 *------------- Local Functions ---------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : GenFourthNode   - Dreieck mit Bubble-Fkt (4. Knoten) erzeugen*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : basename  (i  ) - Basis-Name fuer Dateien		     *
 *		reflevel  (i  ) - Netz-Nummer (bei Verfeinerung)	     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 11-09-00	- written by Martin Ammann		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		GenFourthNode(
char	       *basename,
TIndex		reflevel)
{
  char		nodename[MAX_FILENAME];
  char		elemname[MAX_FILENAME];
  char		orgname[MAX_FILENAME];
  FILE	       *file;
  TBool		pipe;
  TCount	elems, nodes_elemfile, attrs_elemfile;
  TCount	nodes, dim, attrs, markers, newnodes;
  PIndex	attr, mark;
  TBool		ok = FALSE;
  TCoord       *allnodes;
  PIndex	allelems[5];
  TIndex	i, dummy, newnodeindex;
  TBool		p;

  /*___ Element- und Knotendatei (Ausgabe von TRIANGLE) einlesen ____________*/

  /*___ ab hier: Elementdatei einlesen ... __________________________________*/

  sprintf(elemname, "%s.%d.ele", basename, reflevel+1);
  
  file = FileOpenRead(elemname, &pipe);
  Return((file != NULL),
	 (TXT("error opening element file %s"), elemname), FALSE);

  ok = (fscanf(file, SF_C SF_C SF_C,
		     &elems, &nodes_elemfile, &attrs_elemfile) == 3);

  Return((attrs_elemfile <= 1), 
  	(TXT("only one element attribute allowed")),FALSE);
  Return((nodes_elemfile == 3), 
  	(TXT("only 3-noded triangles for bubble expansion")),FALSE);
   
  for (i=0; i<5; i++) 
    AllocNew(allelems[i], TIndex, elems);
      
  for (i=0 ; ok && i<elems ; i++)
  {
    /*___ Element-Nummer lesen und vergessen ________________________________*/

    ok = (fscanf(file, SF_I, &dummy) == 1);

    Return((i+1 == dummy),
           (TXT("elements must be sorted in ascending order")), FALSE);

    /*___ Element-Knoten lesen ______________________________________________*/

    ok = ok && (fscanf(file, SF_I SF_I SF_I, &allelems[0][i], 
    					     &allelems[1][i],
					     &allelems[2][i]) == 3);
   /*___ Element-Attribut lesen _____________________________________________*/

    if (attrs_elemfile != 0)
      ok = ok && (fscanf(file, SF_I, &allelems[4][i]) == 1);
  }

  FileClose(file, pipe);

  /*___ ab hier: Knotendatei einlesen ... ___________________________________*/
  
  sprintf(nodename, "%s.%d.node", basename, reflevel+1);

  file = FileOpenRead(nodename, &pipe);
  Return((file != NULL),
	 (TXT("error opening node file %s"), nodename), FALSE);

  ok = (fscanf(file, SF_C SF_C SF_C SF_C,
		     &nodes, &dim, &attrs, &markers) == 4);

  Return((dim	  == 2), (TXT("only 2D meshes supported")), FALSE);

  newnodes = elems + nodes;
  AllocNew(allnodes, TCoord, newnodes);
  AllocNew(attr, TIndex, newnodes);
  AllocNew(mark, TIndex, newnodes);

  if (attrs == 0 && markers == 0)
  {
    for (i=0 ; ok && i<nodes ; i++)
    {
      if ((ok = (fscanf(file, SF_I SF_V SF_V,
		      &dummy, &allnodes[i][X], &allnodes[i][Y]) == 3)))
      {
	Return((i+1 == dummy),
	       (TXT("nodes must be sorted in ascending order")), FALSE);
      }
    }
  }
  else if (attrs == 0)
  {
    for (i=0 ; ok && i<nodes ; i++)
    {
      if ((ok = (fscanf(file, SF_I SF_V SF_V SF_I,
		 &dummy, &allnodes[i][X], &allnodes[i][Y], &mark[i]) == 4)))
      {
	Return((i+1 == dummy),
	       (TXT("nodes must be sorted in ascending order")), FALSE);
      }
    }
  }
  else
  {
    for (i=0 ; ok && i<nodes ; i++)
    {
      if ((ok = (fscanf(file, SF_I SF_V SF_V SF_I SF_I,
		 &dummy, &allnodes[i][X], &allnodes[i][Y], 
		 &attr[i], &mark[i]) == 5)))
      {
	Return((i+1 == dummy),
	       (TXT("nodes must be sorted in ascending order")), FALSE);
      }
    }
  }
  FileClose(file, pipe);

  /*___ Original Element-/Knotendateien umbenennen __________________________*/

  sprintf(orgname, "%s.%d.ele.org", basename, reflevel+1);
  rename(elemname, orgname);
  sprintf(orgname, "%s.%d.node.org", basename, reflevel+1);
  rename(nodename, orgname);

  /*___ Neue Knotenpunkte und Elemente generieren ___________________________*/

  newnodeindex = nodes;
  
  for (i=0 ; ok && i<elems ; i++)
  {
    allelems[3][i] = newnodeindex+1;
    
    allnodes[newnodeindex][X] = (allnodes[allelems[0][i]-1][X] +
    				 allnodes[allelems[1][i]-1][X] +
				 allnodes[allelems[2][i]-1][X]) / 3.0;

    allnodes[newnodeindex][Y] = (allnodes[allelems[0][i]-1][Y] +
    				 allnodes[allelems[1][i]-1][Y] +
				 allnodes[allelems[2][i]-1][Y]) / 3.0;
    newnodeindex++;
  }

  /*___ Neue Knoten- und Elementdatei schreiben _____________________________*/

  /*___ ab hier: Elementdatei schreiben ... _________________________________*/
 
  file = FileOpenWrite(elemname, &p);
  fprintf(file, "%-4d %-2d %-2d\n", elems, 4, attrs_elemfile);
  for (i=0; i<elems; i++)
  { 
    fprintf(file, "%4d %4d %4d %4d %4d %4d\n",
	       i+1, allelems[0][i], allelems[1][i], allelems[2][i],
	       allelems[3][i], allelems[4][i]);
  }
  fprintf(file, "# Generated by PANDAS: elements with a bubble node\n");
  FileClose(file, p);

  /*___ ab hier: Knotendatei schreiben ... __________________________________*/

  file = FileOpenWrite(nodename, &p);
  fprintf(file, "%-4d %-2d %-2d %d\n", newnodes, dim, 0, 0);
  for (i=0; i<newnodes; i++)
  { 
    fprintf(file, "%4d    %.17g  %.17g\n",
	       i+1, allnodes[i][X], allnodes[i][Y]);
  }
  fprintf(file, "# Generated by PANDAS: node coordinates with bubble nodes\n");
  FileClose(file, p);


  /*___ Speicher wieder freigeben ___________________________________________*/

  for (i=0; i<5; i++) 
    Free(allelems[i]);

  Free(allnodes);
  Free(attr);
  Free(mark);

  return (ok);
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TrianglePolyFile- Eingabe-Datei fuer TRIANGLE erzeugen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : boundary  (i  ) - Randbeschreibung			     *
 *		filename  (i  ) - Datei-Name				     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 13-05-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TrianglePolyFile(
PBoundary	boundary,
char	       *filename)
{
  TBool		ok    = TRUE;

  TCount	pmax  = 0;
  TCount	polys = 0;
  PIndex	v1    = NULL;
  PIndex	v2    = NULL;
  PIndex	mark  = NULL;

  TIndex	p, v, h, a;
  PBoundaryPart part;

  FILE	       *file;
  TBool		pipe;

  FILE	       *date;
  char		today[40];

  /*___ Gesamtzahl der Randknoten ermitteln _________________________________*/

  for (p=0 ; ok && p<boundary->parts ; p++)
  {
    if ((part = boundary->part[p]) != NULL)
      pmax += part->verts - 1;
  }

  /*___ Speicher allokieren _________________________________________________*/

  AllocNew(v1  , TIndex, pmax);
  AllocNew(v2  , TIndex, pmax);
  AllocNew(mark, TIndex, pmax);

  /*___ Alle Randstuecke in Polygonsegmente zerlegen ________________________*/

  /*
   * N.B.: Bisher werden nur die den Spline beschreibenden Segmente
   *	   (Strecken zwischen je zwei Punkten) in die Eingabedatei
   *	   uebernommen.
   *	   Verbesserungsmoeglichkeit: Je nach Kruemmung des Splines
   *	   Mehr oder weniger Punkte in die Eingabedatei aufnehmen.
   */

  for (p=0 ; ok && p<boundary->parts ; p++)
  {
    if ((part = boundary->part[p]) != NULL)
    {
      for (v=0 ; v<part->verts-1 ; v++)
      {
	v1[polys] = part->vert[v  ] + 1;
	v2[polys] = part->vert[v+1] + 1;
	if (part->bound)
	  mark[polys] = part->mark;
	else
	  mark[polys] = 0;
	polys++;
      }
    }
  }

  /*___ Datei oeffnen _______________________________________________________*/

  if (ok)
  {
    if ((file = FileOpenWrite(filename, &pipe)) == NULL)
    {
      Error((TXT("cannot write file %s"), filename));
      ok = FALSE;
    }
    else
    {
      /*___ Hole aktuelles Datum ____________________________________________*/

      if ((date = popen("date", "r")) == NULL)
	strcpy(today, "(error getting current date)");
      else
      {
	if (fgets(today, sizeof(today)-1, date) == NULL)
	  strcpy(today, "(error getting current date)");

	pclose(date);

	while (today[strlen(today)-1] == '\n')
	  today[strlen(today)-1] = '\0';
      }

      /*___ Kommentar zur Identifikation ____________________________________*/

      fprintf(file, "# TRIANGLE input file, "
		      "automatically generated by PANDAS\n"
		    "# Date:           %s\n"
		    "# Geometry file:  %s\n"
		    "# Identification: %s\n\n",
		    today, boundary->filename, boundary->name);

      /*___ Randpunkte schreiben ____________________________________________*/

      fprintf(file, "# <verts>  <dim>    <attrs>  <markers>\n");
      fprintf(file, "  %-8d %-8d %-8d %-8d\n", boundary->verts, DIM, 0, 0);

      fprintf(file, "# <vert>       <x>      <y>\n");
      for (v=0 ; v<boundary->verts ; v++)
	fprintf(file, "%8d  %8g %8g\n", v+1, boundary->vx[v], boundary->vy[v]);

      /*___ Polygonsegmente schreiben _______________________________________*/

      fprintf(file, "#\n");
      fprintf(file, "# <polys>  <markers>\n");
      fprintf(file, "  %-8d %-8d\n", polys, 1);

      fprintf(file, "# <poly>      <v1>     <v2>  <marker>\n");
      for (p=0 ; p<polys ; p++)
	fprintf(file, "%8d  %8d %8d  %8d\n", p+1, v1[p], v2[p], mark[p]);

      /*___ Loecher schreiben _______________________________________________*/

      fprintf(file, "#\n");
      fprintf(file, "# <holes>\n");
      fprintf(file, "  %-8d\n", boundary->holes);

      fprintf(file, "# <hole>       <x>      <y>\n");
      for (h=0 ; h<boundary->holes ; h++)
	fprintf(file, "%8d  %8g %8g\n", h+1, boundary->hx[h], boundary->hy[h]);

      /*___ Constraints schreiben ___________________________________________*/

      fprintf(file, "#\n");
      fprintf(file, "# <constraints>\n");
      fprintf(file, "  %-8d\n", boundary->areas);

      fprintf(file, "# <constraint> <x>      <y>    <attr>    <area>\n");
      for (a=0 ; a<boundary->areas ; a++)
	fprintf(file, "%8d  %8g %8g  %8d  %8g\n",
		      a+1, boundary->ax[a], boundary->ay[a],
			   boundary->aa[a], boundary->ac[a]);

      /*___ Datei schliessen ________________________________________________*/

      FileClose(file, pipe);
    }
  }

  /*___ Speicher freigeben __________________________________________________*/

  Free(v1);
  Free(v2);
  Free(mark);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TriangleGenerate- Netzgenerator TRIANGLE aufrufen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : boundary  (i  ) - Randbeschreibung			     *
 *		basename  (i  ) - Basis-Name fuer Dateien		     *
 *		reflevel  (i  ) - Netz-Nummer (bei Verfeinerung)	     *
 *		defshape  (i  ) - Default-Ansatz			     *
 *		options   (i  ) - Zusaetzliche Benutzer-Optionen	     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 17-06-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TriangleGenerate(
PBoundary	boundary,
char	       *basename,
TIndex		reflevel,
TShapeType	defshape,
char	       *options)
{
  char		cmd[MAX_FILENAME+256];
  char		opt[256];
  int		status;
  char		logname[MAX_FILENAME];
  TIndex	a;
  TBool		sixnode;

  Message((TXT("Running mesh generator TRIANGLE ...")));

  /*___ Log-Dateiname setzen ________________________________________________*/

  sprintf(logname, "%s.%d.log", basename, reflevel+1);

  /*___ Optionen zusammenstellen ____________________________________________*/

  strcpy(opt, "-p");			/* Option -p: Polygon-File einlesen  */
  strcat(opt, " -e ");			/* Option -e: Kanten-Datei erzeugen  */

  if (reflevel > 0)
  {
    strcat(opt, " -a ");		/* damit area-file verwendet wird    */
    strcat(opt, adapt_.refopt);		/* Optionen fuer remeshing	     */
  }

  if (boundary->areas > 0)
  {
    strcat(opt, " -A");			/* Option -A: Area-Attributes  ben.  */
    strcat(opt, " -a");			/* Option -a: Area-Constraints ben.  */
  }

  sixnode = FALSE;
  if (defshape != ST_None && ShapeNodes(&shapeDef_[defshape]) == 6)
    sixnode = TRUE;

  for (a=0 ; !sixnode && a<boundary->attrs ; a++)
    if (ShapeNodes(&shapeDef_[boundary->as[a]]) == 6)
      sixnode = TRUE;

  if (sixnode)
    strcat(opt, " -o2");		/* Option -o2: 6-Knoten-Dreiecke     */

  if (options != NULL)			/* Benutzer-Optionen?		     */
  {
    strcat(opt, " ");
    strcat(opt, options);
  }

  /*___ Netzgenerator aufrufen ______________________________________________*/

  if (reflevel == 0)
    sprintf(cmd, "triangle %s %s.poly >%s 2>&1",
		  opt, basename, logname);
  else
    sprintf(cmd, "triangle %s %s.%d.poly >%s 2>&1",
		  opt, basename, reflevel, logname);

  status = system(cmd);

  if (status != 0)
    Error((TXT("... error running TRIANGLE: %d"), status));
  else
    Message((TXT("... done (output in log file %s)"), logname));

  return (status == 0);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TriangleReadXXX - TRIANGLE-Ausgabefiles einlesen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : boundary  (i  ) - Randbeschreibung			     *
 *		basename  (i  ) - Basis-Name fuer Dateien		     *
 *		reflevel  (i  ) - Netz-Nummer (bei Verfeinerung)	     *
 *									     *
 * Return     : TBool		- Alles ok?				     *
 *									     *
 * Revisions  : 17-06-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		TriangleReadNodes(
PBoundary	boundary,
char	       *basename,
TIndex		reflevel)
{
  TBool		ok;
  char		filename[MAX_FILENAME];
  FILE	       *file;
  TBool		pipe;
  TCount	nodes, dim, attrs, markers;
  TIndex	dummy, mark, attr, i;
  TCoord	coord;
  PNode		node;

  /*___ Knoten-Datei (Ausgabe von TRIANGLE) oeffnen _________________________*/

  sprintf(filename, "%s.%d.node", basename, reflevel+1);

  file = FileOpenRead(filename, &pipe);
  Return((file != NULL),
	 (TXT("error opening node file %s"), filename), FALSE);

  /*___ Knoten-Datei (Ausgabe von TRIANGLE) einlesen ________________________*/

  NodeInit();

  ok = (fscanf(file, SF_C SF_C SF_C SF_C,
		     &nodes, &dim, &attrs, &markers) == 4);

  Return((dim	  == 2), (TXT("only 2D meshes supported")), FALSE);

  if (attrs == 0 && markers == 0)
  {
    for (i=0 ; ok && i<nodes ; i++)
    {
      if ((ok = (fscanf(file, SF_I SF_V SF_V,
		      &dummy, &coord[X], &coord[Y]) == 3)))
      {
	Return((i+1 == dummy),
	       (TXT("nodes must be sorted in ascending order")), FALSE);

	node = NodeAdd(coord);	      /* Knoten ins Netz einfuegen	   */
      }
    }
  }
  else if (attrs == 0)
  {
    for (i=0 ; ok && i<nodes ; i++)
    {
      if ((ok = (fscanf(file, SF_I SF_V SF_V SF_I,
		      &dummy, &coord[X], &coord[Y], &mark) == 4)))
      {
	Return((i+1 == dummy),
	       (TXT("nodes must be sorted in ascending order")), FALSE);

	node = NodeAdd(coord);	      /* Knoten ins Netz einfuegen	   */
      }
    }
  }
  else
  {
    for (i=0 ; ok && i<nodes ; i++)
    {
      if ((ok = (fscanf(file, SF_I SF_V SF_V SF_I SF_I,
		      &dummy, &coord[X], &coord[Y], &attr, &mark) == 5)))
      {
	Return((i+1 == dummy),
	       (TXT("nodes must be sorted in ascending order")), FALSE);

	node = NodeAdd(coord);	      /* Knoten ins Netz einfuegen	   */
      }
    }
  }
  Message((TXT("%5d nodes        read    (%s)."), i, filename));

  FileClose(file, pipe);

  return TRUE;
}

TBool		TriangleReadElems(
PBoundary	boundary,
char	       *basename,
TIndex		reflevel,
TShapeType	defshape,
TPhysType	defphys)
{
  TBool		ok;
  char		filename[MAX_FILENAME];
  FILE	       *file;
  TBool		pipe;
  TCount	elems, nodes, attrs;
  PShapeDef	shape;
  TIndex	dummy, attr, i, j;
  TIndex	n[6];
  TShapeType	cur_shape;
  TPhysType	cur_phys;
  TIndex	cur_mat;
  PElem		elem;

  /*___ Element-Datei (Ausgabe von TRIANGLE) oeffnen ________________________*/

  sprintf(filename, "%s.%d.ele", basename, reflevel+1);

  file = FileOpenRead(filename, &pipe);
  Return((file != NULL),
	 (TXT("error opening element file %s"), filename), FALSE);

  /*___ Element-Datei (Ausgabe von TRIANGLE) einlesen _______________________*/

  ElemInit();

  ok = (fscanf(file, SF_C SF_C SF_C,
		     &elems, &nodes, &attrs) == 3);

  Return((attrs <= 1), (TXT("only one element attribute allowed")),FALSE);
  Return((nodes == 3 || nodes == 4 || nodes == 6), 
  	 (TXT("only 3-, 4- or 6-noded triangles")),FALSE);

  for (i=0 ; ok && i<elems ; i++)
  {
    /*___ Element-Nummer lesen und vergessen ________________________________*/

    ok = (fscanf(file, SF_I, &dummy) == 1);

    Return((i+1 == dummy),
           (TXT("elements must be sorted in ascending order")), FALSE);

    /*___ Element-Knoten lesen ____________________________________________*/

    if (nodes == 4)
      ok = ok && (fscanf(file, SF_I SF_I SF_I SF_I, 
    			       &n[0], &n[1], &n[2], &n[3]) == 4);
    
    else
    {
      ok = ok && (fscanf(file, SF_I SF_I SF_I, &n[0], &n[1], &n[2]) == 3);

      if (nodes == 6)
	ok = ok && (fscanf(file, SF_I SF_I SF_I, &n[4], &n[5], &n[3]) == 3);
    }

    /*___ Element-Attribut lesen und interpretieren _______________________*/

    cur_shape = defshape;
    cur_phys  = defphys;
    cur_mat   = 0;

    if (attrs != 0)
    {
      ok = ok && (fscanf(file, SF_I, &attr) == 1);

      if (attr < 0 || attr >= boundary->attrs)
      {
	Warning((TXT("invalid attribute in element %d"), i+1));
	ok = FALSE;
      }
      else
      {
	cur_shape = boundary->as[attr];
	cur_phys  = boundary->ap[attr];
	cur_mat   = boundary->am[attr];
      }
    }

    shape = &shapeDef_[cur_shape];

    if (ok && nodes != ShapeNodes(shape))
    {
      Error((TXT("invalid shape def. in element %d:\n\t\t\t"
	         "shape %s has %d nodes, element has %d nodes"),
	     i+1, shape->name, ShapeNodes(shape), nodes));
      ok = FALSE;
    }

    if (ok)
    {
      /*___ Element ins Netz einfuegen ______________________________________*/

      elem = ElemAdd(cur_shape, cur_phys);

      for (j=0 ; j<nodes ; j++)
	ElemNodeAdd(elem, NodeFromIndex(n[j]));

      elem->mat = cur_mat;
    }
  }

  strncpy(mesh_->name, basename, sizeof(mesh_->name));

  Message((TXT("%5d elements     read    (%s)."), i, filename));

  FileClose(file, pipe);

  return TRUE;
}

TBool		TriangleReadEdges(
PBoundary	boundary,
char	       *basename,
TIndex		reflevel)
{
  TBool		ok, found;
  char		filename[MAX_FILENAME];
  FILE	       *file;
  TBool		pipe;
  TCount	edges, markers;
  TIndex	dummy, mark, i, j, e;
  TIndex	n[2];
  PNode		edgeNode[3], node1e, node2e;
  PEdgeDef	edgeDef;
  real		s[3];
  PBoundaryPart part;
  PEdge		edge;

  /*___ Kanten-Datei (Ausgabe von TRIANGLE) oeffnen _________________________*/

  sprintf(filename, "%s.%d.edge", basename, reflevel+1);

  file = FileOpenRead(filename, &pipe);
  Return((file != NULL),
	 (TXT("error opening edge file %s"), filename), FALSE);

  /*___ Kanten-Datei (Ausgabe von TRIANGLE) einlesen ________________________*/

  EdgeInit();

  ok = (fscanf(file, SF_C SF_C, &edges, &markers) == 2);

  Return((markers == 1), (TXT("edge markers must exist")), FALSE);

  for (i=0 ; ok && i<edges ; i++)
  {
    if ((ok = (fscanf(file, SF_I SF_I SF_I SF_I,
			    &dummy, &n[0], &n[1], &mark) == 4)))
    {
      Return((i+1 == dummy),
             (TXT("edges must be sorted in ascending order")), FALSE);

      /*___ Knoten-Zeiger holen _____________________________________________*/

      edgeNode[0] = NodeFromIndex(n[0]);
      edgeNode[1] = NodeFromIndex(n[1]);
      edgeNode[2] = NULL;

      /*___ Mittelknoten bestimmen __________________________________________*/

      found = FALSE;
      NodeElemEACH(edgeNode[0], elem)		/* Alle Nachbar-Elemente     */
	edgeDef = ShapeTrans(elem->shape)->edge;

	if (edgeDef->midnode)			/* Gibt es Mittelknoten?     */
	{
	  for (e=0 ; !found && e<edgeDef->edges ; e++)	/* Alle Elementkanten*/
	  {
	    node1e = ElemNode(elem, edgeDef->edge[e].node[0]-1);
	    node2e = ElemNode(elem, edgeDef->edge[e].node[1]-1);

	    if ((edgeNode[0] == node1e && edgeNode[1] == node2e)
	     || (edgeNode[0] == node2e && edgeNode[1] == node1e))
	    {
	      found	  = TRUE;
	      edgeNode[2] = ElemNode(elem, edgeDef->edge[e].midnode-1);
	    }
	  }
	}

	if (found)				/* Gefunden? Suche abbrechen */
	  break;
      NodeElemNEXT

      /*___ Alle Knoten auf den vorgegebenen Rand ziehen und s ausrechnen ___*/

      s[0] = s[1] = s[2] = 0.0;

      if (mark != 0)				/* Randkante?		     */
      {
	if (mark > boundary->parts)
	  Error((TXT("invalid boundary marker at edge %d: %d"), i+1, mark));
	else
	{
	  part = boundary->part[mark-1];

	  /*___ Knoten auf den Rand projizieren _____________________________*/

	  for (j=0 ; ok && j<3 && edgeNode[j] != NULL ; j++)
	  {
	    ok = BoundPartProject(part, edgeNode[j], &s[j]);
	    if (!ok)
	      Error((TXT("projection error: node %d (s=%6f), boundary %d"),
		      NodeGlobal(edgeNode[j]), s[j], part->mark));
	  }

	  /*___ Knoten nach Parameter s sortieren ___________________________*/

	  if (s[0] > s[1])
	  {
	    real	sh;
	    PNode	nh;

	    sh = s[0];	      s[0]	  = s[1];	 s[1]	     = sh;
	    nh = edgeNode[0]; edgeNode[0] = edgeNode[1]; edgeNode[1] = nh;
	  }

	  if (! (edgeNode[2] == NULL || (s[0] <= s[2] && s[2] <= s[1])))
	  {
	    Error((TXT("error in node order at edge %d"), i+1));
	    ok = FALSE;
	  }

	  /*
	   * N.B.: Die Knoten-Reihenfolge muss sein: Anfang-Ende-Mitte
	   *	   (vgl. Auswertung Basis-Funktion BasisLine3)
	   */
	}
      }

      /*___ Kante ins Netz einfuegen und Randparameter speichern ____________*/

      edge = EdgeAdd(edgeNode[0], edgeNode[1], edgeNode[2]);
      edge->mark = mark;
      edge->s[0] = s[0];
      edge->s[1] = s[1];
      edge->s[2] = s[2];
    }
  }

  Message((TXT("%5d edges        read    (%s)."), i, filename));

  FileClose(file, pipe);

  return TRUE;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TriangleMeshGen - Aufruf des Netzgenerators TRIANGLE		     *
 *				  (THIS IS THE BIG ONE!)		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : boundary  (i  ) - Randbeschreibung			     *
 *		basename  (i  ) - Basis-Name fuer Dateien		     *
 *		options   (i  ) - Optionen fuer den Netzgenerator	     *
 *		reflevel  (i  ) - Netznummer (bei Verfeinerung)		     *
 *									     *
 * Return     : PMesh		- Neues Netz (NULL: Fehler aufgetreten)      *
 *									     *
 * Revisions  : 17-06-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PMesh		TriangleMeshGen(
PBoundary	boundary,
char	       *basename,
char	       *options,
TIndex		reflevel)
{
  static	__thread TBool	first = TRUE;
  TBool		ok;
  TShapeType	defshape;
  TPhysType	defphys;
  PShapeDef	shape;
  PMesh		mesh_old;
  PMesh		new_mesh;
  char		polyname[MAX_FILENAME];

  /*-------------------------------------------------------------------------*\
   * Element-Typ und Physik-Typ bestimmen und pruefen			     *
  \*-------------------------------------------------------------------------*/

  defshape = boundary->as[0];

  Return((defshape != ST_None),
	 (TXT("shape not found !!")), NULL);

  shape = &shapeDef_[defshape];
  Return((ShapeNodes(shape) == 3 || ShapeNodes(shape) == 6 || 
          ShapeNodes(shape) == 4),
	 (TXT("only 3/6-noded triangles or 4-noded tria. "
	      "(blubble fcn)")), NULL);

  bubble = (ShapeNodes(shape) == 4);
  
  defphys  = boundary->ap[0];

  Return((defphys != PT_None),
	 (TXT("physics not found !!")), NULL);


  /*-------------------------------------------------------------------------*\
   * Eingabe-Datei fuer TRIANGLE schreiben				     *
  \*-------------------------------------------------------------------------*/

  if (first)
  {
    sprintf(polyname, "%s.poly", basename);

    ok = TrianglePolyFile(boundary, polyname);
    Return((ok), (TXT("error generating input file")), NULL);

    first = FALSE;
  }

  /*-------------------------------------------------------------------------*\
   * Netzgenerator TRIANGLE aufrufen					     *
  \*-------------------------------------------------------------------------*/

  ok = TriangleGenerate(boundary, basename, reflevel, defshape, options);
  Return((ok), (TXT("error generating mesh")), NULL);

  /*-------------------------------------------------------------------------*\
   * Netz einlesen, dabei Knoten auf die Spline-Raender ziehen		     *
  \*-------------------------------------------------------------------------*/

  /*___ Altes Netz zwischenspeichern, neues Netz anlegen ____________________*/

  mesh_old = mesh_;
  mesh_    = NULL;
  MeshInit();
  new_mesh = mesh_;

  ok = TRUE;

  /*___ Bei "Bubble"-Funktion einen vierten Knoten generieren _______________*/
  
  if (bubble)
    GenFourthNode(basename, reflevel);

  /*___ Knoten-Datei (Ausgabe von TRIANGLE) einlesen ________________________*/

  ok = ok && TriangleReadNodes(boundary, basename, reflevel);

  /*___ Element-Datei (Ausgabe von TRIANGLE) einlesen _______________________*/

  ok = ok && TriangleReadElems(boundary, basename, reflevel,
			       defshape, defphys);

  /*___ Kanten-Datei (Ausgabe von TRIANGLE) einlesen ________________________*/

  ok = ok && TriangleReadEdges(boundary, basename, reflevel);

  /*___ Altes Netz wiederherstellen _________________________________________*/

  mesh_ = mesh_old;

  /*___ Bei Fehlern neues Netz loeschen _____________________________________*/

  if (!ok)
    MeshFree(new_mesh);

  /*___ Neues Netz zurueckgeben _____________________________________________*/

  return new_mesh;
}

#endif	/* DIM==2 */

/*______________________________ End of File ________________________________*/
