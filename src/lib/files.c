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
 *	Module:		FILES
 *	Description:	File input and output
 *
 *	File name:	$RCSfile: files.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/files.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.7 $ ($State: Exp $)
 *	Date:		$Date: 2003/06/24 07:06:59 $
 *
 *---------------------------------------------------------------------------*
 * $Log: files.c,v $
 * Revision 4.7  2003/06/24 07:06:59  ammann
 * Kleine Aenderungen in FileWriteTec ...
 *
 * Revision 4.6  2001/02/22 08:47:17  ammann
 * Neuer Befehl writetec fuer Tecplot-Ausgabe + neue Funktion FileWriteTec
 *
 * Revision 4.5  2000/11/16 13:06:57  ammann
 * Modifikationen in FileWriteUGMesh und FileWriteUGBnd (3d)
 *
 * Revision 4.4  2000/11/08 12:35:22  ammann
 * In FileWriteSurfs: Erweiterung, dass auch Brick-Elemente (3d) mit dem
 * write-Befehl rausgeschrieben werden koennen.
 *
 * Revision 4.3  2000/11/08 10:24:04  ammann
 * Jetzt koennen auch Brick-Elemente (3d) eingelesen werden (FileRead; FT_Surf)
 *
 * Revision 4.2  2000/11/08 10:19:51  ammann
 * Erweiterung des Befehls ugwrite auf 3d
 *
 * Revision 4.1  2000/10/10 14:23:32  ammann
 * Neuer Befehl "ugwrite", der FE-Netz im UG-Format (name.mesh, name.bnd)
 * rausschreibt
 *
 * Revision 4.0  1999/12/22 11:37:04  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.21  1999/12/21 20:18:12  markert
 * - Variable Anzahl von Materialparametern durch "ignore"-Schluesselwort
 * - Ausgabe von internen Variablen im ISVAS-Format
 *
 * Revision 3.20  1999/12/21 12:55:06  ammann
 * Anzahl geltende Ziffern bei FileSaveValue erhoeht (double: 16 Stellen)
 *
 * Revision 3.19  1999/12/02 17:51:02  ellsiepe
 * Unterstuetzung fuer Enhanced Basisfunktionen (mehr Funktionen als Knoten)
 *
 * Revision 3.18  1999/11/04 10:02:57  ellsiepe
 * Buffer overflow Fehler in FileReadHeader ("NAME ..." Zeile) behoben
 *
 * Revision 3.17  1999/11/03 10:51:30  ellsiepe
 * Fehlermeldungen beim Einlesen von ELEMENT-Dateien ueberarbeitet
 *
 * Revision 3.16  1999/10/28 07:56:19  ammann
 * - Linux-Absturz durch Warnung entschaerft (--> zu langer Name im
 *   Header einer Eingabedatei); ev. noch ueberarbeiten
 * - Ausgabe in Funktion 'FileReadError' ueberarbeitet
 *
 * Revision 3.15  1999/09/02 15:36:26  ellsiepe
 * Alle Texte mit TXT(..)-Macro fuer gettext; Bugfix bei Einlese-Reihenfolge
 *
 * Revision 3.14  1999/06/15 13:24:07  ammann
 * 3D: Einlesen der Oberflaechen (SURFACE): 3/6 Knoten unterscheiden!
 *
 * Revision 3.13  1999/02/19 16:57:54  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.12  1999/01/25 13:01:23  ellsiepe
 * - Bug beim Lesen der Shape-Datei: Mitzaehlen der Variable shapeCount_
 *   (fuehrte zu Fehler beim Einlesen von Status-Dateien)
 * - Ueberarbeitung der Ausgaben beim Einlesen von Material-Dateien
 * - XFig-Ausgabe des Netzes: Jede Kante nur EINMAL schreiben
 *
 * Revision 3.11  1998/12/07 13:04:45  ammann
 * - einige gcc-Warnungen beseitigt
 * - bugs bei einfach verketteter Liste beseitigt
 * - keine Warnungen bei cut-Modul ausgeben (me_tra.c)
 *
 * Revision 3.10  1998/12/01 19:27:30  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.9  1998/06/24 15:26:23  ellsiepe
 * Namensgebung sub-/superparametrisch war vertauscht. Richtig ist:
 * superparametrisch: Geometrie hoehere Ansaetze als Funktion
 * subparametrisch: Geometrie niedrigere Ansaetze als Funktion
 *
 * Revision 3.8  1998/06/04 15:15:00  ellsiepe
 * Einlesen von neuen Materialparameter-Dateien (nach Namen, mit includes)
 *
 * Revision 3.7  1998/04/16 12:59:06  ellsiepe
 * Erweiterung aller Datenstrukturen: Neben TETRA- auch BRICK-Elemente moeglich
 *
 * Revision 3.6  1998/02/27 14:04:35  ellsiepe
 * Id des Randansatzes aus der Datenstruktur (keine Speicherung in TSurf mehr)
 *
 * Revision 3.5  1998/02/25 10:57:24  ellsiepe
 * Infinite Elemente; ShapeQuadrature geaendert; neu: TBasisDef.quad/quadb
 *
 * Revision 3.4  1998/02/23 15:47:14  eipper
 * Oberflaechenelemente fuer Randbedingungen in 3d lesen
 *
 * Revision 3.3  1998/02/20 15:13:17  ellsiepe
 * Kleine Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 3.2  1998/02/17 09:47:26  ellsiepe
 * Neue Funktionen FileSaveBool/FileLoadBool fuer effiziente Boolean-Speicherung
 *
 * Revision 3.1  1997/10/06 16:16:03  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.2  1997/09/23 14:08:42  ellsiepe
 * Neues Datenformat MTV: Netz-Ausgabe fuer PlotMTV (z.B. 3D-Plots ueber Netz)
 *
 * Revision 3.0.2.1  1997/09/03 16:33:34  ellsiepe
 * Verwendung von MemENTER/MemLEAVE mit MEM_Element um Aufrufe Physik-Funktionen
 *
 * Revision 3.0  1997/08/27 16:51:38  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.10  1997/08/27  16:49:23	ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.9  1997/08/26  15:47:36  ellsiepe
 * Feldgroesse fuer value/deriv bei Auswertung Formfunktionen korrigiert
 *
 * Revision 2.8  1997/08/14  08:08:45  ellsiepe
 * Fehlermeldung bei Projektionsfehler in BoundPartProject
 *
 * Revision 2.7  1997/08/10  13:50:23  ellsiepe
 * FileWriteNodes: IMMER Referenz-Koordinaten schreiben!
 *
 * Revision 2.6  1997/08/07  11:53:29  ellsiepe
 * Compiler-Warnungen von GCC (Linux) bereinigt
 * Einige Rueckgabewerte korrigiert (FileWriteXXX-Funktionen)
 *
 * Revision 2.5  1997/06/19 11:41:02  ellsiepe
 * Umfangreiche Aenderungen von Schreib-/Lese-Operationen
 * (jetzt kann jeder Datei-Typ gelesen und geschrieben werden)
 *
 * Revision 2.4  1997/06/15  17:15:51  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen (2)
 *
 * Revision 2.3  1997/06/15 16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.2  1997/05/22 16:14:43  ellsiepe
 * printf-Format bei Ausgabe von TIME geaendert (PF_V)
 *
 * Revision 2.1  1997/05/10  16:32:58  ellsiepe
 * FileReadMatSets bekommt die erwartete Anzahl Materialparameter
 * (zu Pruefzwecken gegen "stupid user errors" ...)
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.30  1997/04/01  16:04:48	ellsiepe
 * VIELE Aenderungen in der globalen PANDAS-Struktur (Version nach GAMM97)
 *
 * Revision 1.29  1997/02/19  10:12:45	ellsiepe
 * Beim "areas=..."-Eintrag von FT_Geometry Attribut (Material) lesen
 * Neue Funktion FileWriteElMat zum schreiben der Element-Material-Zuordnung
 *
 * Revision 1.28  1997/01/21  17:16:53	ellsiepe
 * Neuer Datei-Typ FT_ElemMat (ELEMMAT) zur Element->Material Zuordnung
 *
 * Revision 1.27  1997/01/21  16:23:38	ellsiepe
 * Neue Funktion FileReadMatSets zum Einlesen mehrerer Materialparameter-Saetze
 *
 * Revision 1.26  1997/01/20  11:56:34	ellsiepe
 * Funktion FileGetDofValue gestrichen (ersetzt durch NodeGetDofValue)
 * Aenderung der Funktion ElemAdd: Physik-Typ als 2. Parameter
 * Vereinheitlichung von History- und internen Variablen (Zugriff)
 *
 * Revision 1.25  1996/11/22  15:45:45	ellsiepe
 * Noch ein Bug bei DIM=3: ShapeQuadrature fuer den Rand nicht aufrufen
 * Kurzname aus der Geometrie- oder Element-Datei als mesh_->name speichern
 * History-Variablen koennen auch per IVARS-Datei ein-/ausgeschaltet werden
 * Geometrie-Dateien: neue Markierung 0/1 je Segment (0=innen, 1=Rand)
 * Geometrie-Dateien: Teilgebiete (areas=...) lesen fuer Area-Constraints
 * GAUSS-Dateien: Ausgabe der Knoten nur noch %12.5E
 *
 * Revision 1.24  1996/11/15  20:43:08	ellsiepe
 * Quadratur-Formeln speichern auch die Quadraturordnung
 * (Aenderung des Eingabe-Formats der SHAPE-Datei)
 * Ueberarbeitung der printf/scanf-Formate: Benutze Makros PF_../SF_..
 * Flexibleres Eingabe-Format der PROBLEM-Datei
 *
 * Revision 1.23  1996/11/12  13:26:40	ellsiepe
 * Datei-Typ FT_Geometry (Modul Boundary) nur im 2D-Fall
 *
 * Revision 1.22  1996/11/06  18:33:44	ellsiepe
 * Fix von 64-Bit Bugs in printf-Format-Strings
 * Anpassung an Aenderungen im Modul Basis (Quadraturformeln)
 * Konsequente Verwendung der Macros aus dem Modul Mesh
 * Anpassung an neue Speicherung der Kanten
 *
 * Revision 1.21  1996/08/27  10:05:46	ellsiepe
 * Umstellung der History-Variablen fuer RK: Speicherung auf allen Stufen
 *
 * Revision 1.20  1996/08/06  14:29:22	eipper
 * Neue Funktion FileWriteVecVar
 *
 * Revision 1.19  1996/07/30  17:01:53	ellsiepe
 * Kommentare / TABs
 * LCLint-Korrekturen
 * Datei-Typ VARDEF entfaellt, ersetzt durch VARUSE
 * Material-Parameter-Dateien duerfen ueberall Kommentare enthalten
 *
 * Revision 1.18  1996/06/17  09:52:00	ellsiepe
 * Neue Funktion FileWriteMesh zur Ausgabe eines 2d-Netzes
 * in GNUPLOT- oder XFIG-Format
 *
 * Revision 1.17  1996/06/11  16:46:23	ellsiepe
 * Bug-Fix beim lesen von GEOMETRY-Daten: Im Fehlerfall Daten freigeben
 *
 * Revision 1.16  1996/05/17  09:21:56	ellsiepe
 * Bug in FileRead, Typ PROBLEM: Endlosschleife bei Schrott in der Datei
 *
 * Revision 1.15  1996/05/13  17:54:45	ellsiepe
 * Neuer Datei-Typ GEOMETRY fuer Beschreibung der Randgeometrie
 *
 * Revision 1.14  1996/05/09  19:57:56	ellsiepe
 * Fehler in FileGetDofValue: Abfrage muss "dof < NodeDofs" heissen
 *
 * Revision 1.13  1996/04/26  15:58:20	ellsiepe
 * Fehler in FileGetDofValue: Abfrage muss "NodeDofs > dof" heissen
 *
 * Revision 1.12  1996/04/26  13:47:06	ellsiepe
 * Macro ElemNodeDofs nicht mehr vorhanden; geaendert
 *
 * Revision 1.11  1996/04/25  11:11:40	ellsiepe
 * FileWriteScaVar: Zeilenenden eingefuegt
 *
 * Revision 1.10  1996/04/25  07:46:54	ellsiepe
 * Anfuegen an Dateien mit FileOpenAppend
 * Parameter 'append' bei FileWriteScalar und FileWriteVector
 *
 * Revision 1.9  1996/04/16  15:44:41  ellsiepe
 * ShapeTransEval hat neuen Parameter fuer Referenz-/aktuelle Konfiguration
 *
 * Revision 1.8  1996/04/09  16:32:11  ellsiepe
 * Neuer Dateityp "MATERIAL" in FileRead; neue Funktion FileReadMaterial
 *
 * Revision 1.7  1996/04/09  12:07:57  ellsiepe
 * Korrektur beim Einlesen von FEAP-Eingabe-Dateien:
 * - Wenn Physik nicht gefunden wird, automatisch Physik Nr. 1 benutzen
 * - "forc"-Macro: Kraftrandbedingungen auch lesen, wenn nicht in "boun"!
 *
 * Revision 1.6  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.5  1996/03/25  19:09:06  ellsiepe
 * "Taufe"; Verwendung der History-Variablen
 *
 * Revision 1.4  1996/03/06  13:28:34  ellsiepe
 * Umstellung auf neue Basisfunktionen (Trennung Geometrie/Basisfunktionen);
 * Neue Funktionen zum Speichern und Laden von Daten (FileSaveXXX, FileLoadXXX)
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
static	const char	id[] = "@(#) $Id: files.c,v 4.7 2003/06/24 07:06:59 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "files.h"				/* prototyping		     */
#include "basis.h"				/* Shape, Basis, ...	     */
#include "boundary.h"				/* Boundary, Bound...	     */
#include "error.h"				/* Error		     */
#include "mesh.h"				/* Node, Elem, ...	     */
#include "me_ezz.h"				/* MeshVarOrDofAtNodes	     */
#include "phys.h"				/* Phys			     */
#include "text.h"				/* TXT			     */
#include "main.h"
#include <pwd.h>				/* getpwnam		     */
#include <unistd.h>				/* access, F_OK, R_OK	     */



/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#if	(DIM==2)
#define MAX_VALUES	9*7
#endif

#if	(DIM==3)
#define MAX_VALUES	27*10
#endif

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread TFileError	fileErrorCode_;
__thread char	       *fileErrorText_[] =
		{
		  "Kein Fehler",

		  "Datei nicht lesbar",
		  "Datei existiert bereits",
		  "Datei nicht schreibbar",
		  "Datei nicht erweiterbar",

		  "FE_Max"
		};

__thread char		fileErrorName_[MAX_FILENAME];
__thread TFileCompress	fileCompress_	= FC_None;
__thread TBool		fileOverwrite_	= TRUE;
__thread TBasisType id_geom;

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static __thread char    *fileTypeName[] =		/* Namen der Datei-Typen     */
		{
		  "DUMMY",
		  "PROBLEM",
		  "SHAPE",
		  "GEOMETRY",
		  "NODE",
		  "ELEMENT",
		  "EDGE",
		  "SURFACE",
		  "BOUNDARY",
		  "VARUSE",
		  "MATERIAL",
		  "ELEMMAT"
		};

static	__thread TBool	fileRead[] =			/* Dateityp XXX eingelesen?  */
		{
		  FALSE,
		  FALSE,
		  FALSE,
		  FALSE,
		  FALSE,
		  FALSE,
		  FALSE,
		  FALSE,
		  FALSE,
		  FALSE,
		  FALSE,
		  FALSE
		};

static	__thread PNode  *nodelist;

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/
//funktion wird global durch prototyping in files.h 
//static	TCount	FileSkipComment(FILE	       *file);

/*static	TBool	FileReadOption (FILE	       *file,
				char	       *format,
				void	       *option);

static	TBool	FileReadHeader (FILE	       *file,
				TFileType      *type,
				TCount	       *count,
				char	       *name,
				TCount	       *dim,
				TValue	       *time);
*/
static	TBool	FileWriteStamp (FILE	       *file);

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileSkipComment - Kommentarzeilen und Leerraum ueberlesen    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file	  (i  ) - Datei					     *
 *									     *
 * Return     : TCount		- Anzahl der ueberlesenen Zeilen	     *
 *									     *
 * Revisions  : 20-04-1995	- written by Peter Ellsiepen		     *
 *		03-06-1998	- P.E.: Anzahl der Zeilen zurueck geben      *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileSkipComment(
FILE	       *file)
{
  char		line[256], *s;
  long		pos;
  TBool		skip;
  TCount	lines;

  lines   = 0;
  line[0] = '\0';				/* Sicherheitshalber ...     */
  do
  {
    pos = ftell(file);				/* Position merken	     */
    fgets(line, sizeof(line), file);		/* Zeile lesen		     */
    lines++;
    s = line;
    while (*s == ' ' || *s == '\t')		/* Leerzeichen/TABs vorn weg */
      s++;
    skip = (*s == '\0' || *s == '\n' || *s == '#');
  } while (!feof(file) && skip);		/* Solange Kommentar od. Leer*/

  if (!skip)
  {
    fseek(file, pos, SEEK_SET);			/* Zurueckspulen, Zeile ok!  */
    lines--;
  }

  return lines;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileReadOption	- einlesen einer Option			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file	  (i  ) - Datei					     *
 *		format	  (i  ) - fscanf-Format				     *
 *		option	  (  o) - Ergebnis				     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 20-04-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

	TBool	FileReadOption(
FILE	       *file,
char	       *format,
void	       *option)
{
  TBool		ok;
  long		pos;

  FileSkipComment(file);
  pos = ftell(file);
  ok  = (fscanf(file, format, option) == 1);
  if (!ok)
    fseek(file, pos, SEEK_SET);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileReadHeader	- einlesen des Dateikopfes		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file	  (i  ) - Datei					     *
 *		type	  (  o) - Dateityp				     *
 *		count	  (  o) - Anzahl				     *
 *		name	  (  o) - Kurzname				     *
 *		dim	  (  o) - Dimension				     *
 *		time	  (  o) - Zeitpunkt				     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 20-04-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

	TBool	FileReadHeader(
FILE	       *file,
TFileType      *type,
TCount	       *count,
char	       *name,
TCount	       *dim,
TValue	       *time)
{
  char		buf[1024];			/* ein "grosser" Puffer      */
  TBool		ok, found;			/* Ergebnis, "Gefunden"      */
  char		id[20];				/* Datei-Typ Bezeichner      */
  TIndex	i;

  /*___ Pruefen Parameter ___________________________________________________*/

  ok = (file != NULL && type != NULL && count != NULL
     && name != NULL && dim  != NULL && time  != NULL);

  /*___ Einlesen erste Zeile (z.B. "NODE 123") und Typ bestimmen ____________*/

  FileSkipComment(file);
  ok = ok && (fscanf(file, "%s " SF_C "\n", buf, count) == 2);
  strncpy(id, buf, sizeof(id));

  found = FALSE;
  for (i=(int)FT_None+1 ; ok && !found && i<(int)FT_Max ; i++)
    if (strcasecmp(fileTypeName[i], id) == 0)
    {
      *type = (TFileType)i;
      found = TRUE;
    }

  ok = ok && found;

  /*___ Einlesen des Kurznamens _____________________________________________*/

  if (ok)
    ok = FileReadOption(file, "NAME %[^\n]\n", buf);	/* Name ist Pflicht  */

  if (buf[0] == '"')					/* Anf.z. vorn weg   */
    strncpy(name, buf+1, MAX_NICKNAME);
  else
    strncpy(name, buf  , MAX_NICKNAME);

  if (name[strlen(name)-1] == '"')			/* Anf.z. hinten weg */
    name[strlen(name)-1] = '\0';

  /*___ Einlesen der Optionen (Dimension und Zeitpunkt) _____________________*/

  *dim	= DIM;
  *time = 0.0;

  (void) FileReadOption(file, "DIM "  SF_C "\n", dim ); /* Dim. ist optional */
  (void) FileReadOption(file, "TIME " SF_V "\n", time); /* Zeit ist optional */
  (void) FileReadOption(file, "DIM "  SF_C "\n", dim ); /* Dim. ist optional */
  (void) FileReadOption(file, "TIME " SF_V "\n", time); /* Zeit ist optional */

  if (*dim != DIM)
  {
    Error((TXT("Dimension is %d, program is compiled for %dD! Error in .shape file?"), *dim, DIM));
    ok = FALSE;
  }

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteStamp	- Markierungen in die Datei schreiben	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file	  (i  ) - Datei					     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 03-06-1998	- written by Peter Ellsiepen		     *
 *		26-08-10	- H.-U.R. Bugfix				     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FileWriteStamp(
FILE	       *file)
{
  TBool		ok;
  char		hostname[80];
  FILE	       *date;
  char		today[40];
  char	       *username;
 struct passwd *pwd;
  char		userlong[40];

  /*___ Hole Rechnername ____________________________________________________*/

  gethostname(hostname, sizeof(hostname));

  /*___ Hole aktuelles Datum ________________________________________________*/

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

  /*___ Hole Benutzername ___________________________________________________*/

  username = getenv("USER");
  pwd	   = getpwnam(username);

  if (pwd == NULL)
    strcpy(userlong, "(error getting user name)");
  else
    strncpy(userlong, pwd->pw_gecos, sizeof(userlong));

  /*___ Schreibe Markierungen _______________________________________________*/

  ok = (fprintf(file,
		"# File generated by PANDAS at %s\n"
		"# Date: %s\n"
		"# User: %s (%s)\n\n",
		hostname, today, username, userlong) > 0);

  return ok;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileOpenRead	- open	a file for reading		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - name of the file			     *
 *		pipe	  (  o) - file opened with popen?		     *
 *									     *
 * Return     : FILE *		- pointer to FILE struct of opened file      *
 *		NULL		- error opening file			     *
 *									     *
 * Revisions  : 20-04-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

FILE	       *FileOpenRead(
char	       *name,
TBool	       *pipe)
{
  char		cmd[MAX_FILENAME+20];			/* command for popen */
  unsigned long length;					/* length of name    */

  /*____ check the pointer __________________________________________________*/

  if (name == NULL)					/* I need my name!   */
    return(NULL);

  length = strlen(name);				/* get length of name*/

  /*____ "-" stands for stdin _______________________________________________*/

  if (strcmp(name, "-") == 0)				/* file is stdin     */
  {
    *pipe = FALSE;					/* it's not a pipe   */
    return(stdin);					/* use stdin	     */
  }

  /*____ check if I can read the file _______________________________________*/

  if (access(name, R_OK) != 0)				/* can't read file   */
  {
    *pipe = FALSE;					/* it's not a pipe   */
    fileErrorCode_ = FE_FileNoRead;			/* can't read file   */
    strncpy(fileErrorName_, name, MAX_FILENAME);	/* remember filename */
    return(NULL);					/* can't read file   */
  }

  /*____ ".z" stands for packed file ________________________________________*/

  if (	   (length>2)
   && (name[length-2] == '.')
   && (name[length-1] == 'z'))				/* file is packed    */
  {
    *pipe = TRUE;					/* yes, we need popen*/
    (void) sprintf(cmd, "pcat %s", name);		/* use unpack (pcat) */
    return(popen(cmd, "r"));				/* open pipe & file  */
  }

  /*____ ".Z" stands for compressed file ____________________________________*/

  if (	   (length>2)
   && (name[length-2] == '.')
   && (name[length-1] == 'Z'))				/* file is compressed*/
  {
    *pipe = TRUE;					/* yes, we need popen*/
    (void) sprintf(cmd, "zcat %s", name);		/* uncompress (zcat) */
    return(popen(cmd, "r"));				/* open pipe & file  */
  }

  /*____ ".gz" stands for gzip'ed file ______________________________________*/

  if (	   (length>3)
   && (name[length-3] == '.')
   && (name[length-2] == 'g')
   && (name[length-1] == 'z'))				/* file is compressed*/
  {
    *pipe = TRUE;					/* yes, we need popen*/
    (void) sprintf(cmd, "gzip -c -d %s", name);		/* uncompress (gzip) */
    return(popen(cmd, "r"));				/* open pipe & file  */
  }

  /*____ anything else is a normal file _____________________________________*/

  *pipe = FALSE;					/* no, we need fopen */
  return(fopen(name, "r"));				/* return filepointer*/
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileOpenWrite	- open	a file for writing		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - name of the file			     *
 *		pipe	  (  o) - file opened with popen?		     *
 *									     *
 * Return     : FILE *		- pointer to FILE struct of opened file      *
 *		NULL		- error opening file			     *
 *									     *
 * Revisions  : 20-04-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

FILE	       *FileOpenWrite(
char	       *name,
TBool	       *pipe)
{
  char		newname[MAX_FILENAME];			/* new name (.Z!)    */
  char		cmd[MAX_FILENAME+20];			/* command for popen */
  FILE	       *file;					/* file pointer      */

  /*____ check the pointer __________________________________________________*/

  if (name == NULL)					/* I need my name!   */
    return(NULL);

  /*____ "-" stands for stdout ______________________________________________*/

  if (strcmp(name, "-") == 0)				/* file is stdout    */
    return(stdout);					/* use stdout	     */

  /*____ build filename _____________________________________________________*/

  switch (fileCompress_)
  {
    case FC_Compress:
      (void) sprintf(newname, "%s.Z", name);		/* add ".Z" to name  */
    break;

    case FC_Gnuzip:
      (void) sprintf(newname, "%s.gz", name);		/* add ".gz" to name */
    break;

    default:
      (void) sprintf(newname, "%s"  , name);		/* use given name    */
    break;
  }

  /*____ check if file exists _______________________________________________*/

  if (!fileOverwrite_)					/* NO overwrite      */
  {
    if (access(newname, F_OK) == 0)			/* does file exist?  */
    {
      fileErrorCode_ = FE_FileNoOver;			/* NO overwrite!     */
      strncpy(fileErrorName_, newname, MAX_FILENAME);	/* remember filename */
      return(NULL);					/* no file opened    */
    }
  }

  /*____ try to open file for writing _______________________________________*/

  if ((file = fopen(newname, "w")) == NULL)		/* can't write file  */
  {
    fileErrorCode_ = FE_FileNoWrite;			/* can't write file  */
    strncpy(fileErrorName_, newname, MAX_FILENAME);	/* remember filename */
    return(NULL);					/* can't write file  */
  }

  strncpy(fileErrorName_, newname, MAX_FILENAME);	/* remember filename */

  /*____ use compress ? _____________________________________________________*/

  switch (fileCompress_)
  {
    case FC_Compress:
      (void) fclose(file);				/* close file	     */
      (void) sprintf(cmd , "compress -c > %s", newname);/* use compress      */
      file = popen(cmd, "w");				/* open pipe & file  */
     *pipe = TRUE;
    break;

    case FC_Gnuzip:
      (void) fclose(file);				/* close file	     */
      (void) sprintf(cmd , "gzip -c > %s", newname);	/* use gzip	     */
      file = popen(cmd, "w");				/* open pipe & file  */
     *pipe = TRUE;
    break;

    default:
     *pipe = FALSE;
    break;
  }

  /*____ return file pointer ________________________________________________*/

  return(file);						/* return filepointer*/
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileOpenAppend	- open	a file for appending		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - name of the file			     *
 *		pipe	  (  o) - file opened with popen?		     *
 *									     *
 * Return     : FILE *		- pointer to FILE struct of opened file      *
 *		NULL		- error opening file			     *
 *									     *
 * Revisions  : 25-04-1996	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

FILE	       *FileOpenAppend(
char	       *name,
TBool	       *pipe)
{
  FILE	       *file;					/* file pointer      */

  /*____ check the pointer __________________________________________________*/

  if (name == NULL)					/* I need my name!   */
    return(NULL);

  /*____ "-" stands for stdout ______________________________________________*/

  if (strcmp(name, "-") == 0)				/* file is stdout    */
    return(stdout);					/* use stdout	     */

  /*____ we don't use compress, check it ____________________________________*/

  switch (fileCompress_)
  {
    case FC_Compress:
    case FC_Gnuzip:
      Error((TXT("Append to compressed files not supported")));
      fileErrorCode_ = FE_FileNoAppend;			/* NO append!	     */
      strncpy(fileErrorName_, name, MAX_FILENAME);	/* remember filename */
    return(NULL);					/* no file opened    */

    default:
    break;
  }

  /*____ check if file exists _______________________________________________*/

  if (access(name, F_OK) != 0)				/* does file exist?  */
  {
    fileErrorCode_ = FE_FileNoRead;			/* cannot read file! */
    strncpy(fileErrorName_, name, MAX_FILENAME);	/* remember filename */
    return(NULL);					/* no file opened    */
  }

  /*____ try to open file for append ________________________________________*/

  if ((file = fopen(name, "a")) == NULL)		/* can't write file  */
  {
    fileErrorCode_ = FE_FileNoWrite;			/* can't write file  */
    strncpy(fileErrorName_, name, MAX_FILENAME);	/* remember filename */
    return(NULL);					/* can't write file  */
  }

  /*____ we don't use compress, thus no pipe! _______________________________*/

  *pipe = FALSE;

  /*____ return file pointer ________________________________________________*/

  return(file);						/* return filepointer*/
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileClose	- close a file				     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file	(i  )	- the file				     *
 *		pipe	(i  )	- file opened with popen?		     *
 *									     *
 * Return     : void							     *
 *									     *
 * Revisions  : 20-04-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		FileClose(
FILE	       *file,
TBool		pipe)
{
  if (file == NULL  ) return;				/* don't close NULL  */
  if (file == stdin ) return;				/* don't close stdin */
  if (file == stdout) return;				/* don't close stdout*/

  if (pipe)
    (void) pclose(file);				/* close the pipe    */
  else
    (void) fclose(file);				/* close the file    */
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileSaveXXXXX	- Schreibe einen/mehrere Werte bzw.Ganzzahlen*
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file	(i  )	- Datei					     *
 *		d/i	(i  )	- Zeiger auf Wert(e) bzw. Ganzzahl(en)	     *
 *		n	(i  )	- Anzahl der Werte			     *
 *		binary	(i  )	- Bin"ar oder ASCII      		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 23-02-1996	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FileSaveValue(
FILE	       *file,
TValue	       *d,
TCount		n,
TBool		binary)
{
  TBool		ok;

  Assert((file != NULL), (TXT("file must be opened for writing")));

  if (binary)
    ok = (fwrite(d, sizeof(TValue), (unsigned)n, file) == (unsigned)n);
  else
  {
    ok = TRUE;
    while (ok && n--)
      ok = (fprintf(file, "%23.16E\n", *d++) > 0);
  }

  return ok;
}

TBool		FileSaveIndex(
FILE	       *file,
TIndex	       *i,
TCount		n,
TBool		binary)
{
  TBool		ok;

  Assert((file != NULL), (TXT("file must be opened for writing")));

  if (binary)
    ok = (fwrite(i, sizeof(TIndex), (unsigned)n, file) == (unsigned)n);
  else
  {
    ok = TRUE;
    while (ok && n--)
      ok = (fprintf(file, "%d\n", *i++) > 0);
  }

  return ok;
}

TBool		FileSaveBytes(
FILE	       *file,
void	       *p,
TCount		n,
TBool		binary)
{
  TBool		ok;
  TCount	count;
  unsigned char *b;

  Assert((file != NULL), (TXT("file must be opened for writing")));

  if (binary)
    ok = (fwrite(p, (unsigned)n, 1, file) == 1);
  else
  {
    b  = (unsigned char *)p;
    ok = TRUE;
    count = 0;
    while (ok && n--)
    {
      ok = (fprintf(file, "%02X", (unsigned int) *b++) == 2);
      if (++count >= 39)
      {
	ok = ok && (fprintf(file, "\n") == 1);
	count = 0;
      }
    }
    if (count > 0)
      ok = ok && (fprintf(file, "\n") == 1);
  }

  return ok;
}

TBool		FileSaveBool(
FILE	       *file,
TBool	       *b,
TCount		n,
TBool		binary)
{
  TBool		ok;

  if (n == 1)
  {
    TByte	byte;

    if (*b)
      byte = 1;
    else
      byte = 0;

    ok = FileSaveBytes(file, &byte, 1, binary);
  }
  else
  {
    TCount	bytes = (n+7)/8;
    PByte	byte;
    TIndex	i;

    AllocNew(byte, TByte, bytes);

    for (i=0 ; i<n ; i++)
      if (b[i])
	byte[i/8] |= (1 << (i%8));

    ok = FileSaveBytes(file, byte, bytes, binary);

    Free(byte);
  }

  return ok;
}

TBool		FileSaveString(
FILE	       *file,
char	       *s,
TCount		n,
TBool		binary)
{
  TBool		ok;

  Assert((file != NULL), (TXT("file must be opened for writing")));

  if (binary)
    ok = (fwrite(s, (unsigned)n, 1, file) == 1);
  else
    ok = (fprintf(file, "\"%s\"\n", s) == (int)(strlen(s)+3));

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileLoadXXXXX	- Lies einen/mehrere Werte bzw. Ganzzahlen   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file	(i  )	- Datei					     *
 *		d/i	(  o)	- Zeiger auf Wert(e) bzw. Ganzzahl(en)	     *
 *		n	(i  )	- Anzahl der Werte			     *
 *		binary	(i  )	- Bin"ar oder ASCII      		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 23-02-1996	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FileLoadValue(
FILE	       *file,
TValue	       *d,
TCount		n,
TBool		binary)
{
  TBool		ok;

  Assert((file != NULL), (TXT("file must be opened for writing")));

  if (binary)
    ok = (fread(d, sizeof(TValue), (unsigned)n, file) == (unsigned)n);
  else
  {
    ok = TRUE;
    while (ok && n--)
      ok = (fscanf(file, SF_V, d++) == 1);
  }

  return ok;
}

TBool		FileLoadIndex(
FILE	       *file,
TIndex	       *i,
TCount		n,
TBool		binary)
{
  TBool		ok;

  Assert((file != NULL), (TXT("file must be opened for writing")));

  if (binary)
    ok = (fread(i, sizeof(TIndex), (unsigned)n, file) == (unsigned)n);
  else
  {
    ok = TRUE;
    while (ok && n--)
      ok = (fscanf(file, SF_I, i++) == 1);
  }

  return ok;
}

TBool		FileLoadBytes(
FILE	       *file,
void	       *p,
TCount		n,
TBool		binary)
{
  TBool		ok;
  unsigned char *b;
  unsigned int	 u;

  Assert((file != NULL), (TXT("file must be opened for writing")));

  if (binary)
    ok = (fread(p, (unsigned)n, 1, file) == 1);
  else
  {
    b  = (unsigned char *)p;
    ok = TRUE;
    while (ok && n--)
    {
      ok = (fscanf(file, "%2x", &u) == 1);
      *b++ = (unsigned char)u;
    }
  }

  return ok;
}

TBool		FileLoadBool(
FILE	       *file,
TBool	       *b,
TCount		n,
TBool		binary)
{
  TBool		ok;

  if (n == 1)
  {
    TByte	byte;

    ok = FileLoadBytes(file, &byte, 1, binary);

    *b = (byte == 1);
  }
  else
  {
    TCount	bytes;
    PByte	byte;
    TIndex	i;

    bytes = (n+7)/8;
    AllocNew(byte, TByte, bytes);

    ok = FileLoadBytes(file, byte, bytes, binary);

    for (i=0 ; i<n ; i++)
      b[i] = ((byte[i/8] & (1 << (i%8))) != 0);

    Free(byte);
  }

  return ok;
}

TBool		FileLoadString(
FILE	       *file,
char	       *s,
TCount		n,
TBool		binary)
{
  TBool		ok;
  int		c, l;

  Assert((file != NULL), (TXT("file must be opened for writing")));

  if (binary)
    ok = (fread(s, (unsigned)n, 1, file) == 1);
  else
  {
    while ((c = fgetc(file)) == '\n')
      ;
    ungetc(c, file);

    *s = '\0';
    ok = (fscanf(file, "\"%[^\n]", s) >= 1);
    l  = strlen(s);
    if (l > 0 && s[l-1] == '"')
      s[l-1] = '\0';
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileType	- Datei-Typ einer Datei lesen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 18-06-1997	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TFileType	FileType(
char	       *name)
{
  FILE	       *file;
  TBool		pipe;
  TFileType	type;
  TCount	count;
  char		nick[MAX_NICKNAME];
  TCount	dim;
  TValue	time;
  TBool		ok;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenRead(name, &pipe)) == NULL)
  {
    Error((TXT("Error reading %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return FT_None;
  }

  /*___ Header lesen ________________________________________________________*/

  ok = FileReadHeader(file, &type, &count, nick, &dim, &time);

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (!ok)
    return FT_None;
  else
    return type;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileRead	- beliebige Datei einlesen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		num	  (i  ) - Anzahl, die in der Datei stehen sollte     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 20-04-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	FileReadError(void)
{
  Error((TXT(" HELP: choose valid file input sequence from:")));
  Error(("  1. shape, bgeom, nodes, elems, ivars, param [, elmat]"));
  Error(("  2. shape, nodes, elems, bound, ivars, param [, elmat]"));
  Error(("  3. shape, bgeom, { mesh gen }, ivars, param [, elmat]"));
  Error(("  4. shape, nodes, elems, edges, ivars, param [, elmat]"));
  Error(("  5. descr"));
#if	(DIM==3)
  Error(("  6. shape, nodes, elems, surfs, ivars, param [, elmat]"));
#endif
}

TBool		FileRead(
char	       *name,
TCount		num)
{
  FILE	       *file;
  TBool		pipe;
  TFileType	type;
  TCount	count;
  char		nick[MAX_NICKNAME];
  TCount	dim;
  TBool		ok;
  TValue	time;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenRead(name, &pipe)) == NULL)
  {
    Error((TXT("Error reading %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return FALSE;
  }

  /*___ Header lesen ________________________________________________________*/

  ok = FileReadHeader(file, &type, &count, nick, &dim, &time);

  if (!ok)
    Error((TXT("Error reading header of %s"), name));

  /*___ Anzahl pruefen ______________________________________________________*/

  if (ok)
  {
    ok = (type == FT_Problem || num == 0 || num == count);
    if (!ok)
    {
      Warning((TXT(" Count in %-8s file (%d) differs from\n"
	      "\t\t\tcount in %-8s file (%d)!"),
		fileTypeName[FT_Problem], num, fileTypeName[type], count));
      ok  = TRUE;
    }
  }

  /*___ Vorbedingungen pruefen ______________________________________________*/

  if (ok)
    if (type != FT_Material)
      if (!(ok = !fileRead[type]))
	Error((TXT("%-8s: file already read"), fileTypeName[type]));

  if (ok)
  {
    TBool	shapOk = fileRead[FT_Shape];
    TBool	geomOk = fileRead[FT_Geometry];
    TBool	varsOk = fileRead[FT_VarUse];
    TBool	nodeOk = (mesh_ != NULL && mesh_->geo.node != NULL);
    TBool	meshOk = (nodeOk        &&
                          mesh_ != NULL && mesh_->geo.elem != NULL);
    TBool	matsOk = (meshOk        &&
                          MeshFirstElem(mesh_)->phys->mat  != NULL);
    char	message[80];

    switch (type)
    {
      case FT_Geometry:
      case FT_Node:
	if      (!(ok = shapOk))
	  strncpy(message, TXT("read SHAPE file first!"), sizeof(message));
      break;

      case FT_Element:
	if      (!(ok = shapOk))
	  strncpy(message, TXT("read SHAPE file first!"), sizeof(message));
	else if (!(ok = nodeOk))
	  strncpy(message, TXT("read NODE file first!"), sizeof(message));
      break;

      case FT_Boundary:
	if      (!(ok = !geomOk))
	  strncpy(message, TXT("conflict: GEOMETRY file already read!"),
	          sizeof(message));
	else if (!(ok = meshOk))
	  strncpy(message, TXT("read/generate mesh first!"), sizeof(message));
      break;

      case FT_Edge:
	if      (!(ok = !geomOk))
	  strncpy(message, TXT("conflict: GEOMETRY file already read!"), sizeof(message));
	else if (!(ok = meshOk))
	  strncpy(message, TXT("read/generate mesh first!"), sizeof(message));
      break;

      case FT_Surf:
	if      (!(ok = !geomOk))
	  strncpy(message, TXT("conflict: GEOMETRY file already read!"),
	          sizeof(message));
	else if (!(ok = meshOk))
	  strncpy(message, TXT("read/generate mesh first!"), sizeof(message));
      break;

      case FT_VarUse:
        if(!(ok = meshOk))
            strncpy(message, TXT("read/generate mesh first!"), sizeof(message));
      break;

      case FT_Material:
        if (!(ok = varsOk))
            strncpy(message, TXT("read VARUSE file first!"), sizeof(message));
        if (!(ok = meshOk))
            strncpy(message, TXT("read/generate mesh first!"), sizeof(message));
      break;

      case FT_ElemMat:
        if (!(ok = meshOk))
            strncpy(message, TXT("read/generate mesh first!"), sizeof(message));
        else if (!(ok = matsOk))
            strncpy(message, TXT("read MATERIAL file first!"), sizeof(message));
      break;

      default:
      break;
    }
    
    if (!ok)
    {
      Error(("%-8s: %s", fileTypeName[type], message));
      FileReadError();
    }
  }

  /*___ Daten einlesen ______________________________________________________*/

  if (ok)
  {
    switch (type)
    {
      /*=====================================================================*\
       *=== Datei-Typ PROBLEM ===============================================*
      \*=====================================================================*/
      case FT_Problem:
      {
	char	fwhat[6];
	TCount	fcnt;
	char	fname[MAX_FILENAME];
	TCount	shape = -1; char shape_name[MAX_FILENAME];
	TCount	bgeom = -1; char bgeom_name[MAX_FILENAME];
	TCount	nodes = -1; char nodes_name[MAX_FILENAME];
	TCount	elems = -1; char elems_name[MAX_FILENAME];
	TCount	edges = -1; char edges_name[MAX_FILENAME];
	TCount	surfs = -1; char surfs_name[MAX_FILENAME];
	TCount	bound = -1; char bound_name[MAX_FILENAME];
	TCount	ivars = -1; char ivars_name[MAX_FILENAME];
	TCount	param = -1; char param_name[MAX_FILENAME];
	TCount	elmat = -1; char elmat_name[MAX_FILENAME];

	/*___ Alle moeglichen Datei-Typen und -Namen einlesen _______________*/

	while (ok && !feof(file))
	{
	  FileSkipComment(file);
	  ok = (fscanf(file, "%5s=" SF_C " file=%s\n",
			     fwhat, &fcnt, fname) == 3);
	  if (ok)
	  {
	    if	    (strcasecmp(fwhat, "shape") == 0)
	      shape = fcnt, strncpy(shape_name, fname, MAX_FILENAME);
	    else if (strcasecmp(fwhat, "bgeom") == 0)
	      bgeom = fcnt, strncpy(bgeom_name, fname, MAX_FILENAME);
	    else if (strcasecmp(fwhat, "nodes") == 0)
	      nodes = fcnt, strncpy(nodes_name, fname, MAX_FILENAME);
	    else if (strcasecmp(fwhat, "elems") == 0)
	      elems = fcnt, strncpy(elems_name, fname, MAX_FILENAME);
	    else if (strcasecmp(fwhat, "edges") == 0)
	      edges = fcnt, strncpy(edges_name, fname, MAX_FILENAME);
	    else if (strcasecmp(fwhat, "surfs") == 0)
	      surfs = fcnt, strncpy(surfs_name, fname, MAX_FILENAME);
	    else if (strcasecmp(fwhat, "bound") == 0)
	      bound = fcnt, strncpy(bound_name, fname, MAX_FILENAME);
	    else if (strcasecmp(fwhat, "ivars") == 0)
	      ivars = fcnt, strncpy(ivars_name, fname, MAX_FILENAME);
	    else if (strcasecmp(fwhat, "param") == 0)
	      param = fcnt, strncpy(param_name, fname, MAX_FILENAME);
	    else if (strcasecmp(fwhat, "elmat") == 0)
	      elmat = fcnt, strncpy(elmat_name, fname, MAX_FILENAME);
	    else
	      Warning((TXT("%-8s: unknown file type \"%s\" in file %s"),
		       fileTypeName[type], fwhat, name));
	  }
	  else
	    Error((TXT("%-8s: error in problem file %s"),
	           fileTypeName[type], name));
	}

	/*___ Fall 1: Geometrie und ein fertig generiertes Gesetz ___________*/

	if (shape != -1 && bgeom != -1
	 && nodes != -1 && elems != -1 && edges != -1)
	{
	  ok = ok && FileRead(shape_name, shape);
	  ok = ok && FileRead(bgeom_name, bgeom);
	  ok = ok && FileRead(nodes_name, nodes);
	  ok = ok && FileRead(elems_name, elems);
	  ok = ok && FileRead(edges_name, edges);

	  if (ivars != -1)
	  ok = ok && FileRead(ivars_name, ivars);

	  if (param != -1)
	  ok = ok && FileRead(param_name, param);

	  if (elmat != -1)
	  ok = ok && FileRead(elmat_name, elmat);
	}

	/*___ Fall 2: Manuell generiertes Netz mit Randbedingungen __________*/

	else if (shape != -1 && nodes != -1 && elems != -1 && bound != -1)
	{
	  ok = ok && FileRead(shape_name, shape);
	  ok = ok && FileRead(nodes_name, nodes);
	  ok = ok && FileRead(elems_name, elems);
	  ok = ok && FileRead(bound_name, bound);

	  if (ivars != -1)
	  ok = ok && FileRead(ivars_name, ivars);

	  if (param != -1)
	  ok = ok && FileRead(param_name, param);

	  if (elmat != -1)
	  ok = ok && FileRead(elmat_name, elmat);

	  if (surfs != -1)
	  {
	    ok = ok && FileRead(surfs_name, surfs);
	    /*___ Keine Randbedingungen ber., da diese bereits eingelesen ___*/

	    Free(boundary_);
	  }
	}

	/*___ Fall 3: Nur Geometrie; Netz muss noch generiert werden ________*/

	else if (shape != -1 && bgeom != -1)
	{
	  ok = ok && FileRead(shape_name, shape);
	  ok = ok && FileRead(bgeom_name, bgeom);

	  if (ivars != -1 || param != -1 || elmat != -1)
	  {
	    Warning((TXT(" VARUSE, MATERIAL and ELMAT files can\n"
		"\t\t\tonly be read after mesh generation!")));
	  }
	}

#if  (DIM==3)

	/*___ Fall 4: Manuell generiertes Netz mit Oberflaechendatei ________*/

	else if (shape != -1 && nodes != -1 && elems != -1 && surfs != -1)
	{
	  ok = ok && FileRead(shape_name, shape);
	  ok = ok && FileRead(nodes_name, nodes);
	  ok = ok && FileRead(elems_name, elems);
	  ok = ok && FileRead(surfs_name, surfs);

	  if (ivars != -1)
	  ok = ok && FileRead(ivars_name, ivars);

	  if (param != -1)
	  ok = ok && FileRead(param_name, param);

	  if (elmat != -1)
	  ok = ok && FileRead(elmat_name, elmat);
	}
#endif	     /* DIM==3 */

	else
	{
	  Error((TXT("%-8s: error in problem file %s"),
	         fileTypeName[type], name));
          FileReadError();
	  ok = FALSE;
	}
      }
      break;

      /*=====================================================================*\
       *=== Datei-Typ SHAPE =================================================*
      \*=====================================================================*/
      case FT_Shape:
      {
	TIndex		i, d;
	char		nick[MAX_IDENTIFIER];
	TShapeType	type;
	PShapeDef	shape;
	TCount		nodes;
	TCount		funcs;
	TCount		dofs;
	TBasisType	geom;  char  geom_name[MAX_IDENTIFIER];
	TDofDef		dof;   char   dof_name[MAX_NICKNAME];
	TBasisType	basis; char basis_name[MAX_IDENTIFIER];
	TBasisType	test;  char  test_name[MAX_IDENTIFIER];
	int		order1;
	int		order2;
	int		orderb;
	TIndex		index;
	PQuadrature	gauss;

	/*___ Anzahl pruefen ________________________________________________*/

	if (count >= (int)ST_Max)
	  Fatal((TXT("max. %d shape defs supported!"), (int)ST_Max - 1));

	/*___ Ansaetze lesen ________________________________________________*/

	shapeCount_ = 0;
	for (i=0 ; ok && i<count ; i++)
	{
	  type	= (TShapeType)(i+1);
	  shape = &shapeDef_[type];

	  /*___ Typ-Name, Geometrie-Transf., Ordnungen und Anzahl DOFs lesen */

	  FileSkipComment(file);
	  ok = (fscanf(file,
		     "type=%s geom=%s dofs=" SF_C
		     " order1=" SF_I " order2=" SF_I " orderb=" SF_I "\n",
		     nick, geom_name, &dofs, &order1, &order2, &orderb) == 6);
	  
	  id_geom = BasisTypeFromId(geom_name);		// uebergibt der globalen Variable id_geom das "BT-Indize" --> siehe basis.h 
	  
	  if (!ok)
	    Error((TXT("shape def. %d: error in 'type=...' line"), i+1));
	  else
	  {
	    /*___ Feld fuer Freiheitsgrad-Definitionen anlegen ______________*/

	    ArrayNew(shape->dof, TDofDef, dofs);

	    /*___ Feld fuer Basisfunktionen anlegen _________________________*/

	    ArrayNew(shape->basis, PBasisDef, 1);

	    /*___ Geometrie-Transformation aufnehmen ________________________*/

	    if (!(ok = ((geom = BasisTypeFromId(geom_name)) != BT_None)))
	    {
	      Error((TXT("shape def. %d: invalid geometry transf. %s"),
		     i+1, geom_name));
		}
	    else
	    {
	      strncpy(shape->name, nick, sizeof(shape->name));
	      shape->type	  = type;
	      ShapeTrans(shape)   = &basisDef_[geom];
	    }

	    /*___ Daten aller Freiheitsgrade lesen __________________________*/

	    nodes = basisDef_[geom].nodes;
	    funcs = basisDef_[geom].nodes 
		  + basisDef_[geom].ecomps 
		  * basisDef_[geom].emodes;
	    for (d=0 ; ok && d<dofs ; d++)
	    {
	      FileSkipComment(file);
	      ok = (fscanf(file, "dof=%s basis=%s test=%s\n",
				  dof_name, basis_name, test_name) == 3);
	      if (ok)
	      {
		basis = BasisTypeFromId(basis_name);
		test  = BasisTypeFromId( test_name);
		ok    = (basis != BT_None) && (test != BT_None);
	      }
	      if (!ok)
	      {
			Error((TXT("shape def. %d: error in 'dof=...' line of DOF %d"),
		       i+1, d+1));
		  }
	      else
	      {
		/*___ Name des Freiheitsgrades merken _______________________*/

		strncpy(dof.name, dof_name, sizeof(dof.name));
		dof.scale = 1.0;

		/*___ Basisfunktion suchen, evtl. neu aufnehmen _____________*/

		dof.trial = ShapeBasisFromId(shape, basis_name);
		if (dof.trial < 0)
		{
		  index = ArraySize(shape->basis);
		  ArrayResize(shape->basis, PBasisDef, index+1);
		  ShapeBasis(shape, index) = &basisDef_[basis];
		  dof.trial = index;
		}

		/*___ Testfunktion suchen, evtl. neu aufnehmen ______________*/

		dof.test = ShapeBasisFromId(shape, test_name);
		if (dof.test < 0)
		{
		  index = ArraySize(shape->basis);
		  ArrayResize(shape->basis, PBasisDef, index+1);
		  ShapeBasis(shape, index) = &basisDef_[test];
		  dof.test = index;
		}

		ArrayAdd(shapeDef_[type].dof, dof);

		/*___ Max. Knotenzahl der DOF-Definitionen bestimmen ________*/

		nodes = MAX(nodes, basisDef_[basis].nodes);
		nodes = MAX(nodes, basisDef_[test ].nodes);

		/*___ Max. Funktionszahl aller DOF-Definitionen bestimmen ___*/

		funcs = MAX(funcs, basisDef_[basis].nodes 
				 + basisDef_[basis].ecomps 
				 * basisDef_[basis].emodes);
		funcs = MAX(funcs, basisDef_[test ].nodes 
				 + basisDef_[test ].ecomps 
				 * basisDef_[test ].emodes);

		/*___ Ausgabe, ob sub-/iso-/super-parametrischer Ansatz _____*/

		if	(ShapeTrans(shape)->nodes < basisDef_[basis].nodes)
		  Message((TXT("%s:   subparametric (%s) for '%s'"),
			   shape->name, basisDef_[basis].name, dof.name));
		else if (ShapeTrans(shape)->nodes > basisDef_[basis].nodes)
		  Message((TXT("%s: superparametric (%s) for '%s'"),
			   shape->name, basisDef_[basis].name, dof.name));
		else
		  Message((TXT("%s:   isoparametric (%s) for '%s'"),
			   shape->name, basisDef_[basis].name, dof.name));
	      }
	    }

	    /*___ Anzahl der Element-Knoten und -Funktionen speichern _______*/

	    shape->nodes = nodes;
	    shape->funcs = funcs;

	    /*___ Quadraturen im Element / am Rand initialisieren ___________*/

	    ShapeGauss(shape,0) = ShapeQuadrature(DIM,
						  ShapeTrans(shape)->quad,
						  order1);
	    ShapeGauss(shape,1) = ShapeQuadrature(DIM,
						  ShapeTrans(shape)->quad,
						  order2);
	    ShapeBound(shape  ) = ShapeQuadrature(DIM-1,
						  ShapeTrans(shape)->quadb,
						  orderb);

	    Assert((order1 == ShapeGauss(shape,0)->order),
		   (TXT("INTERNAL ERROR in quadrature formulae")));

	    Assert((order2 == ShapeGauss(shape,1)->order),
		   (TXT("INTERNAL ERROR in quadrature formulae")));

	    Assert((orderb == ShapeBound(shape	)->order),
		   (TXT("INTERNAL ERROR in quadrature formulae")));

	    /*___ Quadratur-Formeln anzeigen ________________________________*/

	    gauss = ShapeGauss(shape,0);
	    Message((TXT("%s: %dD domain quad. no.%d "
		         "has order %d with %d point(s)"),
		     shape->name, DIM  , 1, gauss->order, gauss->count));

	    gauss = ShapeGauss(shape,1);
	    Message((TXT("%s: %dD domain quad. no.%d "
		         "has order %d with %d point(s)"),
		     shape->name, DIM  , 2, gauss->order, gauss->count));

	    gauss = ShapeBound(shape);
	    Message((TXT("%s: %dD bound. quadrature "
		         "has order %d with %d point(s)"),
		     shape->name, DIM-1, gauss->order, gauss->count));
	  }

	  shapeCount_++;
	}
	if (!ok)
	  Fatal((TXT("error reading SHAPE file")));
	{
	  Message((TXT("%5d shape defs   read    (%s)."), i, name));
	}
      }
      break;

#if	(DIM==2)

      /*=====================================================================*\
       *=== Datei-Typ GEOMETRY ==============================================*
      \*=====================================================================*/
      case FT_Geometry:
      {
	char	       *error = NULL;
	TCount		verts = 0;
	TCount		parts = 0;
	TCount		holes = 0;
	TCount		attrs = 0;
	TCount		areas = 0;
	PBoundary	bound = NULL;
	PBoundaryPart	part  = NULL;
	TIndex		i, j, v, p, b, h, a;
	TCount		count;
	TCount		inner;
	char		id[MAX_IDENTIFIER];

	/*___ Anzahl der Knoten (vertices) lesen ____________________________*/

	FileSkipComment(file);
	ok = (fscanf(file, "verts=" SF_C, &verts) == 1);

	bound = BoundaryResize(bound, verts, parts, holes, attrs, areas);

	strncpy(bound->filename, name, sizeof(bound->filename));
	strncpy(bound->name    , nick, sizeof(bound->name    ));

	/*___ Knoten (vertices) einlesen ____________________________________*/

	for (i=0 ; ok && i<verts ; i++)
	{
	  FileSkipComment(file);
	  ok = (fscanf(file, SF_I, &v) == 1) && (1 <= v && v <= verts)
	    && (fscanf(file, SF_V SF_V, &bound->vx[v-1],&bound->vy[v-1]) == 2);
	}
	Message((TXT("%5d points       read    (%s)."), i, name));

	if (!ok && !error)
	  error = "verts";

	/*___ Anzahl der Randkurven (parts) lesen ___________________________*/

	FileSkipComment(file);
	ok = ok && (fscanf(file, "parts=" SF_C, &parts) == 1);

	bound = BoundaryResize(bound, verts, parts, holes, attrs, areas);

	/*___ Randkurven (parts) einlesen ___________________________________*/

	inner = 0;
	for (i=0 ; ok && i<parts ; i++)
	{
	  FileSkipComment(file);
	  ok = (fscanf(file, SF_I SF_C SF_I, &p, &count, &b) == 3)
	    && (1 <= p && p <= parts) && (0 <= b && b <= 1);

	  if (ok)
	  {
	    part = BoundaryPartAdd(bound, p, count);
	    part->bound = (TBool)b;
	    if (!part->bound)
	      inner++;
	  }

	  for (j=0 ; ok && j<count ; j++)
	  {
	    ok = (fscanf(file, SF_I, &v) == 1) && (1 <= v && v <= verts);
	    part->vert[j] = v-1;
	  }
	}
	Message((TXT("%5d bound. parts read    (%s), %d internal."),
	         i, name, inner));

	if (!ok && !error)
	  error = "parts";

	/*___ Anzahl der Loecher (holes) lesen ______________________________*/

	FileSkipComment(file);
	ok = ok && (fscanf(file, "holes=" SF_C, &holes) == 1);

	bound = BoundaryResize(bound, verts, parts, holes, attrs, areas);

	/*___ Loecher (holes) einlesen ______________________________________*/

	for (i=0 ; ok && i<holes ; i++)
	{
	  FileSkipComment(file);
	  ok = (fscanf(file, SF_I, &h) == 1) && (1 <= h && h <= holes)
	    && (fscanf(file, SF_V SF_V,
			     &bound->hx[h-1],
			     &bound->hy[h-1]) == 2);
	}
	Message((TXT("%5d holes        read    (%s)."), i, name));

	if (!ok && !error)
	  error = "holes";

	/*___ Anzahl der Attribut-Definitionen (attrs) lesen ________________*/

	FileSkipComment(file);
	ok = ok && (fscanf(file, "attrs=" SF_C, &attrs) == 1);

	bound = BoundaryResize(bound, verts, parts, holes, attrs, areas);

	/*___ Attribut-Definitionen (attrs) einlesen ________________________*/

	for (i=0 ; ok && i<attrs ; i++)
	{
	  FileSkipComment(file);

	  ok = (fscanf(file, SF_I, &a) == 1) && (1 <= a && a <= attrs);

	  ok = ok && (fscanf(file, " %s", id) == 1);	/* Ansatz-ID lesen   */
	  if (ok)
	    bound->as[a-1] = ShapeTypeFromId(id);

	  ok = ok && (fscanf(file, " %s", id) == 1);	/* Physik-ID lesen   */
	  if (ok)
	    bound->ap[a-1] =  PhysTypeFromId(id);

	  ok = ok && (fscanf(file, SF_I,		/* Mat.p.-Satz lesen */
				   &bound->am[a-1]) == 1);

	  if (ok)
	  {
	    if (bound->as[a-1] == ST_None)	/* Ansatz muss def. sein     */
	      ok = FALSE;

	    if (bound->ap[a-1] == PT_None)	/* Physik muss def. sein     */
	      ok = FALSE;

	    if	    (bound->am[a-1] < 0)	/* Index muss >= 0 sein!     */
	      bound->am[a-1] = 0;
	    else if (bound->am[a-1] > 0)	/* Index 1..n -> 0..n-1      */
	      bound->am[a-1]--;
	  }
	}
	Message((TXT("%5d attributes   read    (%s)."), i, name));

	/*___ keine Attribute --> Fehler ____________________________________*/

	if (attrs < 1)
	  Error((TXT("Shape and physics must be defined in GEOM file!!")));

	if (!ok && !error)
	  error = "attrs";

	/*___ Anzahl der Gebiete (areas) lesen ______________________________*/

	FileSkipComment(file);
	ok = ok && (fscanf(file, "areas=" SF_C, &areas) == 1);

	bound = BoundaryResize(bound, verts, parts, holes, attrs, areas);

	/*___ Gebiete (areas) einlesen ______________________________________*/

	for (i=0 ; ok && i<areas ; i++)
	{
	  FileSkipComment(file);
	  ok = (fscanf(file, SF_I, &a) == 1) && (1 <= a && a <= areas)
	    && (fscanf(file, SF_V SF_V SF_I SF_V,
			     &bound->ax[a-1],
			     &bound->ay[a-1],
			     &bound->aa[a-1],
			     &bound->ac[a-1]) == 4);

	  if (ok)
	  {
	    if (bound->aa[a-1] < 1		/* Index muss >= 1 sein!     */
	     || bound->aa[a-1] > attrs)		/* Index muss <= attrs sein! */
	    {
	      Error((TXT("attribute %d in area %d is undefined"),
		     bound->aa[a-1], a));
	      bound->aa[a-1] = 0;
	    }
	    else
	      bound->aa[a-1]--;			/* Index 1..n -> 0..n-1      */
	  }
	}
	Message((TXT("%5d areas        read    (%s)."), i, name));

	if (!ok && !error)
	  error = "areas";

	/*___ keine Gebiete -> file trotzdem bis zum Ende "lesen" ___________*/

	FileSkipComment(file);

	/*___ Wenn alles in Ordnung war, Randbeschreibung speichern _________*/

	if (ok)
	{
	  BoundaryFree(boundary_);
	  boundary_ = bound;

	  /*___ In allen Randstuecken Splines berechnen _____________________*/

	  for (p=0 ; ok && p<bound->parts ; p++)
	  {
	    if ((part = bound->part[p]) != NULL)
	    {
	      for (v=0 ; v<part->verts ; v++)
	      {
		part->spline->x[v] = (real)bound->vx[part->vert[v]];
		part->spline->y[v] = (real)bound->vy[part->vert[v]];
	      }

	      ok = SplineCalc(part->spline);
	    }
	  }

	  /*___ Kurzname in der Netz-Datenstruktur speichern ________________*/

	  strncpy(mesh_->name, nick, sizeof(mesh_->name));
	}
	else
	{
	  BoundaryFree(bound);
	  Error((TXT("%s: error in '%s' section (%s)"),
		 fileTypeName[type], error, name));
	}
      }
      break;

#endif	/* DIM==2 */

      /*=====================================================================*\
       *=== Datei-Typ NODE ==================================================*
      \*=====================================================================*/
      case FT_Node:
      {
	TIndex	i;
	TCoord	coord;

    	AllocNew(nodelist, PNode, count);

	NodeInit();
	for (i=0 ; ok && i<count ; i++)
	{
	  FileSkipComment(file);
#if	(DIM==2)
	  ok = (fscanf(file, SF_V SF_V,
			     &coord[X], &coord[Y]) == 2);
#elif	(DIM==3)
	  ok = (fscanf(file, SF_V SF_V SF_V,
			     &coord[X], &coord[Y], &coord[Z]) == 3);
#endif
	  if (ok)
	    nodelist[i] = NodeAdd(coord);
/*	    (void) NodeAdd(coord);*/
/* Knoten werden jetzt in ein Array gelesen zur schnelleren weiterverarbeit. */
	}
	Message((TXT("%5d nodes        read    (%s)."), i, name));
      }
      break;

      /*=====================================================================*\
       *=== Datei-Typ ELEMENT ===============================================*
      \*=====================================================================*/
      case FT_Element:
      {
	char		shape_id[MAX_IDENTIFIER];
	TShapeType	shape_type = ST_None;
	char		phys_id[MAX_IDENTIFIER];
	TPhysType	phys_type  = PT_None;
	TBool		hybrid;
	TCount		nodes;
	PElem		elem;
	TIndex		i, j, n;

	/*___ Einlesen des Element-Typs _____________________________________*/

	ok = FileReadOption(file, "TYPE %s", shape_id);
	if (!ok)
	  Fatal((TXT("element type not found (TYPE ... line)")));

	/*___ Element-Typ feststellen, falls nicht HYBRID ___________________*/

	if (!(hybrid = (strcasecmp(shape_id, "HYBRID") == 0)))
	{
	  ok = FileReadOption(file, "%s", phys_id);
          if (!ok)
	    Fatal((TXT("physics type not found (TYPE ... line)")));

	  shape_type = ShapeTypeFromId(shape_id);
	   phys_type =	PhysTypeFromId( phys_id);
	  ok = ok && (shape_type != ST_None);
	  ok = ok && ( phys_type != PT_None);

	  if (!ok)
	  {
	    if      (shape_type == ST_None)
	      Fatal((TXT("shape type %s unknown (TYPE ... line)"), shape_id));
	    else if ( phys_type == PT_None)
	      Fatal((TXT("physics type %s unknown (TYPE ... line)"), phys_id));
	    else
	      Fatal((TXT("THIS CAN'T HAPPEN")));
	  }
	}
	
	/*___ Speicher fuer Elemente holen und alle Elemente lesen __________*/

	ElemInit();
	for (i=0 ; ok && i<count ; i++)
	{
	  /*___ Element-Typ lesen, falls HYBRID _____________________________*/

	  FileSkipComment(file);
	  if (hybrid)
	  {
	    ok = (fscanf(file, "%s %s", shape_id, phys_id) == 2);
	    if (!ok)
	      Fatal((TXT("error reading <SHAPE> <PHYS> (element %d)"), i+1));

	    shape_type = ShapeTypeFromId(shape_id);
	     phys_type =  PhysTypeFromId( phys_id);
	    ok = ok && (shape_type != ST_None);
	    ok = ok && ( phys_type != PT_None);

	    if (!ok)
	    {
	      if      (shape_type == ST_None)
		Fatal((TXT("shape type %s unknown (element %d)"),
		       shape_id, i+1));
	      else if ( phys_type == PT_None)
		Fatal((TXT("physics type %s unknown (element %d)"),
		       phys_id, i+1));
	      else
		Fatal((TXT("THIS CAN'T HAPPEN")));
	    }
	  }

	  /*___ Element-Knoten lesen ________________________________________*/

	  elem	= ElemAdd(shape_type, phys_type);
	  nodes = ElemShapeNodes(elem);
	  for (j=0 ; ok && j<nodes ; j++)
	  {
	    ok = (fscanf(file, SF_I, &n) == 1);
	    ElemNodeAdd(elem, nodelist[n-1]);
/*	    ElemNodeAdd(elem, NodeFromIndex(n));*/
	  }
	  
	  if (!ok)
	    Fatal((TXT("error reading nodes (element %d)"), i+1));
	}
	Message((TXT("%5d elements     read    (%s)."), i, name));

	/*___ Kurznamen in der Netz-Datenstruktur speichern _________________*/

	if (ok)
	  strncpy(mesh_->name, nick, sizeof(mesh_->name));
      }
      break;

#if	(DIM==2)

      /*=====================================================================*\
       *=== Datei-Typ EDGE ==================================================*
      \*=====================================================================*/
      case FT_Edge:
      {
	TIndex		mark, i, j;
	TIndex		n[3];
	PNode		edgeNode[3];
//	real		s[3];   //etwas einbauen, damit das 
	PBoundaryPart	part;
	TCount		parts;
	PEdge		edge;
	
	/*___ BT-Indizes______________________________________*/
	
//	Message(("Das BT-Indize (-> id_geom Variable) ist %d", id_geom));
//	0: BT_None,
//	1: BT_Line2,				/* 1D-Linie   mit  2 Knoten (linear) */
//	2: BT_Line3,				/* 1D-Linie   mit  3 Knoten (quadr.) */
//	3: BT_Plate3,				/* 2D-Dreieck mit  3 Knoten (linear) */
//	4: BT_Plat3b,				/*   "      4 Knoten (linear+bubble) */
//	5: BT_Plate6,				/* 2D-Dreieck mit  6 Knoten (quadr.) */
//	6: BT_Plate4,				/* 2D-Viereck mit  4 Knoten (linear) */
//	7: BT_Plate8,				/* 2D-Viereck mit  8 Knoten (quadr.) */
//	8: BT_Plate9,				/* 2D-Viereck mit  9 Knoten (quadr.) */
//	9: BT_ALine2,				/* 1D-Linie   mit  2 Knoten (linear) */
//	10: BT_ALine3,				/* 1D-Linie   mit  3 Knoten (quadr.) */
//	11: BT_Axial3,				/* 2D-Dreieck mit  3 Knoten (linear) */
//	12: BT_Axial6,				/* 2D-Dreieck mit  6 Knoten (quadr.) */
//	13: BT_Axial4,				/* 2D-Viereck mit  4 Knoten (linear) */
//	14: BT_Axial8,				/* 2D-Viereck mit  8 Knoten (quadr.) */
//	15: BT_Axial9,				/* 2D-Viereck mit  9 Knoten (quadr.) */
//	16: BT_MapPl3,				/* 2D-Mapping mit  3 Knoten (quadr.) */
//	17: BT_InfPl1,				/* 2D-Inf.El. mit  1 Knoten (linear) */
//	18: BT_InfPl3,				/* 2D-Inf.El. mit  3 Knoten (quadr.) */
//	19: BT_MapPl4,				/* 2D-Mapping mit  4 Knoten (lin/qu) */
//	20: BT_InfPl2,				/* 2D-Inf.El. mit  2 Knoten (linear) */
//	21: BT_InfPl4,				/* 2D-Inf.El. mit  4 Knoten (lin/qu) */
//	22: BT_MapPl5,				/* 2D-Mapping mit  5 Knoten (quadr.) */
//	23: BT_InfPl5,				/* 2D-Inf.El. mit  5 Knoten (quadr.) */
//	24: BT_MapAx3,				/* 2D-Mapping mit  3 Knoten (quadr.) */
//	25: BT_InfAx1,				/* 2D-Inf.El. mit  1 Knoten (linear) */
//	26: BT_InfAx3,				/* 2D-Inf.El. mit  3 Knoten (quadr.) */
//	27: BT_MapAx4,				/* 2D-Mapping mit  4 Knoten (lin/qu) */
//	28: BT_InfAx2,				/* 2D-Inf.El. mit  2 Knoten (linear) */
//	29: BT_InfAx4,				/* 2D-Inf.El. mit  4 Knoten (lin/qu) */
//	30: BT_MapAx5,				/* 2D-Mapping mit  5 Knoten (quadr.) */
//	31: BT_InfAx5,				/* 2D-Inf.El. mit  5 Knoten (quadr.) */

	
	/*___ Speicher fuer Kanten holen_____________________________________*/
	
	EdgeInit();

	/*___ Kanten und Randstueck-Nummern lesen ___________________________*/

	for (i=0 ; ok && i<count ; i++)
	{
	  FileSkipComment(file);

	/*___ Knoten der Kante und Randmarkierung lesen ___________________*/

		if ((id_geom == 3) || (id_geom == 6))  // --> Abfrage nach BT-Indize
		{
		  ok = (fscanf(file, SF_I SF_I SF_I,
		         &n[0], &n[1], &mark) == 3);
		  // Message(("n[0] %d",n[0]));        
		  // Message(("n[1] %d",n[1]));        
		  // Message(("mark %d",mark));        

		  /*___ Knoten-Zeiger holen _____________________________________*/
	 
		  ok = ok && ((edgeNode[0] = nodelist[n[0]-1]) != NULL)
			 && ((edgeNode[1] = nodelist[n[1]-1]) != NULL);
		  if (n[2] == 0)			/* Mittelknoten vorhanden?   */
			 edgeNode[2] = NULL;
		  else
			 ok = ok && ((edgeNode[2] = nodelist[n[2]-1]) != NULL);
		}
		
		else if ((id_geom == 5) || (id_geom == 7))  // --> Abfrage nach BT-Indize
		{
		  ok = (fscanf(file, SF_I SF_I SF_I SF_I,
			     &n[0], &n[1], &n[2], &mark) == 4);
		  // Message(("n[0] %d",n[0]));
		  // Message(("n[1] %d",n[1]));
		  // Message(("n[2] %d",n[2]));
		  // Message(("mark %d",mark));
		  
		  /*___ Knoten-Zeiger holen _____________________________________*/

		  ok = ok && ((edgeNode[0] = nodelist[n[0]-1]) != NULL)
			 && ((edgeNode[1] = nodelist[n[1]-1]) != NULL);
		  if (n[2] == 0)			/* Mittelknoten vorhanden?   */
			 edgeNode[2] = NULL;
		  else
			 ok = ok && ((edgeNode[2] = nodelist[n[2]-1]) != NULL);
		}
		
		else
		{
		Error((TXT("only edges types PLATE3/4/6 and 8 supported!")));
		ok = FALSE;
		}


	  /*___ Alle Knoten auf den Rand ziehen und s ausrechnen ____________*/

//	  s[0] = s[1] = s[2] = 0.0;

	
	



//	  if (mark != 0)			/* Randkante?		     */
//	  {
	  //  if (mark > boundary_->parts) //boundary_ existiert nicht, da es in geometry erzeugt wird, was ja nicht verwendet wird
	  //    Error((TXT("invalid boundary marker at edge %d: %d"), i+1,mark));
	  //  else
	  //  {
	     // part = boundary_->part[mark-1];
	    

		/*___ boundary_ mit parts besetzen __________________________________*/

	//parts = i;
    //
	//boundary_ = BoundaryResize(boundary_, 0, parts, 0, 0, 0);
    //
	//for (j=1 ; j<=parts ; j++)
	//  part = BoundaryPartAdd(boundary_, j, 0);


//		part = mark-1;
//
//
//	      /*___ Knoten auf den Rand projizieren _________________________*/
//
//	      for (j=0 ; ok && j<3 && edgeNode[j] != NULL ; j++)
//	      {
//		ok = BoundPartProject(part, edgeNode[j], &s[j]);
//		if (!ok)
//		  Error((TXT("projection error: node %d (s=%6f), boundary %d"),
//			 NodeGlobal(edgeNode[j]), s[j], part->mark));
//	      }






//	      /*___ Knoten nach Parameter s sortieren _______________________*/
//
//	      if (s[0] > s[1])
//	      {
//		real	sh;
//		PNode	nh;
//
//		sh = s[0];	  s[0]	      = s[1];	     s[1]	 = sh;
//		nh = edgeNode[0]; edgeNode[0] = edgeNode[1]; edgeNode[1] = nh;
//	      }
//
//	      if (! (edgeNode[2] == NULL || (s[0] <= s[2] && s[2] <= s[1])))
//	      {
//		Error((TXT("error in node order at edge %d"), i+1));
//		ok = FALSE;
//	      }

	      /*
	       * N.B.: Die Knoten-Reihenfolge muss sein: Anfang-Ende-Mitte
	       *       (vgl. Auswertung Basis-Funktion BasisLine3)
	       */
	 //   }
//	  }

	  /*___ Kante ins Netz einfuegen und Randparameter speichern ________*/

	  edge = EdgeAdd(edgeNode[0], edgeNode[1], edgeNode[2]);
	  edge->mark = mark;
	  //edge->s[0] = s[0];
	  //edge->s[1] = s[1];
	  //edge->s[2] = s[2];
	}

	Message((TXT("%5d edges        read    (%s)."), i, name));
	
	
	/*___ boundary_ mit parts besetzen __________________________________*/

	parts = i;

	boundary_ = BoundaryResize(boundary_, 0, parts, 0, 0, 0);

	for (j=1 ; j<=parts ; j++)
	  part = BoundaryPartAdd(boundary_, j, 3);
	
	
      }
      break;

#endif	/* DIM==2 */


#if	(DIM==3)

      /*=====================================================================*\
       *=== Datei-Typ SURF ==================================================*
      \*=====================================================================*/
      case FT_Surf:
      {
	TIndex		mark, i, j;
	char		shape_id[MAX_IDENTIFIER];
	TIndex		n[8];
	TCount		surfNodes;
	PNode		surfNode[8];
	PSurf		surf;
	TCount		parts;
	PBoundaryPart	part  = NULL;

	/*___ Einlesen des Element-Typs _____________________________________*/

	ok = FileReadOption(file, "TYPE %s", shape_id);
	if (!ok)
	  Fatal((TXT("element type not found (TYPE ... line)!")));

	/*___ Speicher fuer Oberflaechen holen ______________________________*/

	SurfInit();

	/*___ alle Knoten der Oberflaechen und Randmarkierung lesen _________*/

	for (i=0 ; ok && i<count ; i++)
	{
	  FileSkipComment(file);

	  surfNodes = 0;
	  if (strcasecmp(shape_id, "PLATE6") == 0)
	  {
	    ok=(fscanf(file, SF_I SF_I SF_I SF_I SF_I SF_I SF_I,
		       &n[0], &n[1], &n[2], &n[3], &n[4], &n[5], &mark) == 7);

	    /*___ Knoten-Zeiger holen _______________________________________*/

	    ok = ok && ((surfNode[0] = nodelist[n[0]-1]) != NULL)
		    && ((surfNode[1] = nodelist[n[1]-1]) != NULL)
		    && ((surfNode[2] = nodelist[n[2]-1]) != NULL)
		    && ((surfNode[3] = nodelist[n[3]-1]) != NULL)
		    && ((surfNode[4] = nodelist[n[4]-1]) != NULL)
		    && ((surfNode[5] = nodelist[n[5]-1]) != NULL);
/*	    ok = ok && ((surfNode[0] = NodeFromIndex(n[0])) != NULL)
		    && ((surfNode[1] = NodeFromIndex(n[1])) != NULL)
		    && ((surfNode[2] = NodeFromIndex(n[2])) != NULL)
		    && ((surfNode[3] = NodeFromIndex(n[3])) != NULL)
		    && ((surfNode[4] = NodeFromIndex(n[4])) != NULL)
		    && ((surfNode[5] = NodeFromIndex(n[5])) != NULL);*/
		    
	    surfNode[6] = NULL;
	    surfNode[7] = NULL;

	    if (ok)
	      surfNodes = 6;
	  }
	  else if (strcasecmp(shape_id, "PLATE3") == 0)
	  {
	    ok=(fscanf(file, SF_I SF_I SF_I SF_I,
		       &n[0], &n[1], &n[2], &mark) == 4);

	    /*___ Knoten-Zeiger holen _______________________________________*/

	    ok = ok && ((surfNode[0] = nodelist[n[0]-1]) != NULL)
		    && ((surfNode[1] = nodelist[n[1]-1]) != NULL)
		    && ((surfNode[2] = nodelist[n[2]-1]) != NULL);
/*	    ok = ok && ((surfNode[0] = NodeFromIndex(n[0])) != NULL)
		    && ((surfNode[1] = NodeFromIndex(n[1])) != NULL)
		    && ((surfNode[2] = NodeFromIndex(n[2])) != NULL);*/

	    surfNode[3] = NULL;
	    surfNode[4] = NULL;
	    surfNode[5] = NULL;
	    surfNode[6] = NULL;
	    surfNode[7] = NULL;

	    if (ok)
	      surfNodes = 3;
	  }
	  else if (strcasecmp(shape_id, "PLATE4") == 0)
	  {
	    ok=(fscanf(file, SF_I SF_I SF_I SF_I SF_I,
		       &n[0], &n[1], &n[2], &n[3], &mark) == 5);

	    /*___ Knoten-Zeiger holen _______________________________________*/

	    ok = ok && ((surfNode[0] = nodelist[n[0]-1]) != NULL)
		    && ((surfNode[1] = nodelist[n[1]-1]) != NULL)
		    && ((surfNode[2] = nodelist[n[2]-1]) != NULL)
		    && ((surfNode[3] = nodelist[n[3]-1]) != NULL);
/*	    ok = ok && ((surfNode[0] = NodeFromIndex(n[0])) != NULL)
		    && ((surfNode[1] = NodeFromIndex(n[1])) != NULL)
		    && ((surfNode[2] = NodeFromIndex(n[2])) != NULL)
		    && ((surfNode[3] = NodeFromIndex(n[3])) != NULL);*/

	    surfNode[4] = NULL;
	    surfNode[5] = NULL;
	    surfNode[6] = NULL;
	    surfNode[7] = NULL;

	    if (ok)
	      surfNodes = 4;
	  }
	  else if (strcasecmp(shape_id, "PLATE8") == 0)
	  {
	    ok=(fscanf(file, SF_I SF_I SF_I SF_I SF_I SF_I SF_I SF_I SF_I,
		       &n[0], &n[1], &n[2], &n[3], &n[4], &n[5], &n[6], 
		       &n[7], &mark) == 9);

	    /*___ Knoten-Zeiger holen _______________________________________*/

	    ok = ok && ((surfNode[0] = nodelist[n[0]-1]) != NULL)
		    && ((surfNode[1] = nodelist[n[1]-1]) != NULL)
		    && ((surfNode[2] = nodelist[n[2]-1]) != NULL)
		    && ((surfNode[3] = nodelist[n[3]-1]) != NULL)
		    && ((surfNode[4] = nodelist[n[4]-1]) != NULL)
		    && ((surfNode[5] = nodelist[n[5]-1]) != NULL)
		    && ((surfNode[6] = nodelist[n[6]-1]) != NULL)
		    && ((surfNode[7] = nodelist[n[7]-1]) != NULL);
/*	    ok = ok && ((surfNode[0] = NodeFromIndex(n[0])) != NULL)
		    && ((surfNode[1] = NodeFromIndex(n[1])) != NULL)
		    && ((surfNode[2] = NodeFromIndex(n[2])) != NULL)
		    && ((surfNode[3] = NodeFromIndex(n[3])) != NULL)
		    && ((surfNode[4] = NodeFromIndex(n[4])) != NULL)
		    && ((surfNode[5] = NodeFromIndex(n[5])) != NULL)
		    && ((surfNode[6] = NodeFromIndex(n[6])) != NULL)
		    && ((surfNode[7] = NodeFromIndex(n[7])) != NULL);*/

	    if (ok)
	      surfNodes = 8;
	  }
	  else
	  {
	    Error((TXT("only surface types PLATE3/4/6 and 8 supported!")));
	    ok = FALSE;
	  }

	  /*___ Flaeche ins Netz einfuegen und Randmarkierung speichern _____*/

	  if (ok)
	  {
	    surf = SurfAdd(surfNodes, surfNode);
	    surf->mark = mark;
	  }
	}

	Message((TXT("%5d surfaces     read    (%s), type %s."),
	         i, name, shape_id));

	/*___ boundary_ mit parts besetzen __________________________________*/

	parts = i;

	boundary_ = BoundaryResize(boundary_, 0, parts, 0, 0, 0);

	for (j=1 ; j<=parts ; j++)
	  part = BoundaryPartAdd(boundary_, j, 0);
      }
      break;

#endif	/* DIM==3 */

      /*=====================================================================*\
       *=== Datei-Typ BOUNDARY ==============================================*
      \*=====================================================================*/
      case FT_Boundary:
      {
	PNode	node;
	TIndex	i, n;
	PDof	dof;
	char	dof_type;
	TIndex	d;

	/*___ Freiheitsgrade initialisieren / Netzintegritaet pruefen _______*/

	MeshDofsAlloc(mesh_);

	/*___ keine Randbedingungen berechnen, da diese Eingelesen werden ___*/

	Free(boundary_);

	/*___ Rand-Bedingungen einlesen _____________________________________*/

	for (i=0 ; ok && i<count ; i++)
	{
	  /*___ Knoten-Nummer lesen _________________________________________*/

	  FileSkipComment(file);
	  fscanf(file, "node=" SF_I, &n);
	  node = NodeFromIndex(n);
	  ok = (node != NULL && NodeGlobal(node) == n);
	  if (!ok)
	    Error((TXT("node %d not found"), n));
	  else
	  {
	    ok = (NodeDofs(node) > 0);
	    if (!ok)
	      Error((TXT("node %d has no d.o.f.'s"), n));
	    else
	    {
	      /*___ Freiheitsgrad-Beschraenkungen lesen _____________________*/

	      for (d=0 ; ok && d<NodeDofs(node) ; d++)
	      {
		dof = NodeDof(node, d);

		ok = (fscanf(file, "%1s=" SF_V, &dof_type, &dof->assign) == 2);
		dof_type = tolower(dof_type);
		ok = ok && (dof_type=='n' || dof_type=='d' ||
			    dof_type=='v' || dof_type=='f');
		if (!ok)
		  Error((TXT("format error, node %d, dof %d"), n, d));
		else
		{
		  if (dof_type == 'n') DofType(dof) = DT_None;
		  if (dof_type == 'd') DofType(dof) = DT_U;
		  if (dof_type == 'v') DofType(dof) = DT_UP;
		  if (dof_type == 'f') DofType(dof) = DT_F;
		  dof->delta = dof->assign;
		  dof->deriv = 0.0;
		}
	      }
	    }
	  }
	}

	Message((TXT("%5d bound. cond. read    (%s)."), i, name));
      }
      break;

      /*=====================================================================*\
       *=== Datei-Typ VARUSE ================================================*
      \*=====================================================================*/
      case FT_VarUse:
      {
        TIndex		i;
        char		id[MAX_IDENTIFIER];
        
        /*____________________ new-style ivars file _________________________*/

        if (count == -1)
        {
          char      physname[64];
          TCount    varuse      = 0;
          TBool     found       =  FALSE;
          TCount    line;
          char      buf[1024], *s;
          TPhysType physType    = PT_None;
          
          Message(("Reading new-style ivars file"));

          while (!feof(file))
          {
            line += FileSkipComment(file);
            if (fgets(buf, sizeof(buf), file) != NULL)
            {
              line++;
              while ((s = strchr(buf, '#')) != NULL)
                *s = '\0';

              /* search for keywords 'phys=' and 'varuse=' */
              
              found = (sscanf(buf, "phys=%s varuse=%d", physname, &varuse) != 0);

              if (found)
              {
                found = FALSE;

                for (i=0 ; ok && i<varuse ; i++)
                {
                    FileSkipComment(file);
                    if ((ok = (fscanf(file, "%s", id) == 1)))	/* Name einlesen     */
                    {
                        physType = PhysTypeFromId(physname);
                        if (physType == PT_None)

                            Error(("Physic %s not found", physname));

                        PhysVarUse(physType, id);	
                    }
                }

                /*___ Allokieren des Speichers fuer die internen Variablen __________*/
             
                if (ok && varuse > 0)
                {
                  Message((TXT("allocating element variables ...")));
                  ElemEACH(elem)
                    if (ElemVars(elem) > 0 && elem->phys->type == physType)
                      ElemVarsAlloc(elem, ElemVars(elem));
                  ElemNEXT
                }
                Message((TXT("%5d var. def.    read    (%s)."), i, name));

              } /*found */

            }
          } /* read-file loop */
        }

        /*____________________ old-style ivars file _________________________*/    

        else
        {
           /*___ Lesen der benutzen Variablen, in Elementen benutzt setzen _____*/

          Message(("Reading old-style ivars file"));
         
           for (i=0 ; ok && i<count ; i++)
           {
             FileSkipComment(file);
             if ((ok = (fscanf(file, "%s", id) == 1)))	/* Name einlesen     */
             {
               ElemEACH(elem)				/* Alle Elemente:    */
                 PhysVarUse(elem->phys->type, id);		/* Benutze Variable! */
               ElemNEXT
             }
           }
         
           /*___ Allokieren des Speichers fuer die internen Variablen __________*/
         
           if (ok && count > 0)
           {
             Message((TXT("allocating element variables ...")));
             ElemEACH(elem)
               if (ElemVars(elem) > 0)
                 ElemVarsAlloc(elem, ElemVars(elem));
             ElemNEXT
           }
         
           Message((TXT("%5d var. def.    read    (%s)."), i, name));
        }

      }
      break;

      /*=====================================================================*\
       *=== Datei-Typ MATERIAL ==============================================*
      \*=====================================================================*/
      case FT_Material:
      {
	TBool	first = (MeshFirstElem(mesh_)->phys->mat == NULL);
	TIndex	done  = 0;

	/*___ Neue Mat.par.? Dann alte freigeben! ___________________________*/

	if (!first)
	{
	  ElemEACH(elem)
	    if (elem->phys != NULL && elem->phys->mat != NULL)
	    {
	      Free(elem->phys->mat);
	      elem->phys->matsets = 0;
	      elem->phys->init	  = FALSE;
	    }
	  ElemNEXT
	  Warning((TXT("%s: all material parameters are overwritten"),
		   fileTypeName[type]));
	}

	/*___ Alle Elemente durchgehen ______________________________________*/

	ElemEACH(elem)

	  /*___ Ist die Physik definiert? ___________________________________*/

	  if (elem->phys == NULL)
	  {
	    Error((TXT("physics of element %d undefined"), ElemNumber(elem)));
	    ok = FALSE;
	  }
	  else
	  {
	    /*___ Muessen die Materialparameter noch gelesen werden? ________*/

	    if (elem->phys->mat == NULL)
	    {
	      if (ArraySize(elem->phys->matdef) == 0)
		ok = FileReadParamOld(file,	  elem->phys->name,
						  elem->phys->mats);
	      else
		ok = FileReadParamNew(file, name, elem->phys->name);
	      done++;
	    }

	    /*___ Muss die Physik noch initialisiert werden? ________________*/

	    if (ok && !elem->phys->init && elem->phys->initialize)
	    {
	      MemENTER(MEM_Element);
	      ok = elem->phys->initialize(elem);
	      MemLEAVE();
	      elem->phys->init = ok;
	    }
	  }
	ElemNEXT

	/*___ Neue Mat.par.? Dann Element-Materialien pruefen _______________*/

	if (ok && !first)
	{
	  ElemEACH(elem)
	    if (elem->mat < 0 || elem->mat >= elem->phys->matsets)
	    {
	      Error((TXT(" element %8d: material parameter set : %d,\n"
		    "\t\t\tphysics %-8s: material parameter sets: %d"),
		     elem->number, elem->mat+1,
		     elem->phys->name, elem->phys->matsets));
	    }
	  ElemNEXT
	}
	Message((TXT("%4dx mat. par.    read    (%s)."), done, name));

        Free(nodelist);
      }
      break;

      /*=====================================================================*\
       *=== Datei-Typ ELEMMAT ===============================================*
      \*=====================================================================*/
      case FT_ElemMat:
      {
	PElem	elem = NULL;
	TIndex	i, n;
	TIndex	mat;

	/*___ Element->Material Zuordnungen lesen ___________________________*/

	for (i=0 ; ok && i<count ; i++)
	{
	  /*___ Element-Nummer lesen ________________________________________*/

	  FileSkipComment(file);
	  ok = (fscanf(file, "elem=" SF_I, &n) == 1)
	    && ((elem = ElemFromIndex(n)     ) != NULL)
	    && (ElemNumber(elem)	       == n);
	  if (!ok)
	    Error((TXT("element %4d: not found"), n));
	  else
	  {
	    ok = (fscanf(file, " mat=%d", &mat) == 1);
	    if (!ok)
	      Error((TXT(" element %4d: format error\n"
		    "\t\t\t(format must be \"elem=<e> mat=<m>\")"), n));
	    else
	    {
	      ok = (mat>=1 && mat<=elem->phys->matsets);
	      if (!ok)
		Error((TXT("element %4d: material set no. %d (%s) invalid!!"),
		       n, mat, elem->phys->name));
	      else
	      {
		Debug3((TXT("element %4d: material set no. %d (%s)"),
			n, mat, elem->phys->name));
		elem->mat = mat-1;
	      }
	    }
	  }
	}

	Message((TXT("%5d element mat. read    (%s)."), i, name));
      }
      break;

      default:
	Error((TXT("FileRead: unknown file type %d"), type));
      break;
    }

    /*___ Datei-Typ wurde eingelesen (Flag) _________________________________*/

    if (ok)
      fileRead[type] = TRUE;
  }

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileReadParamOld - Material-Parameter einlesen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file	  (i  ) - offene Datei				     *
 *		physname  (i  ) - Identifikation der Physik		     *
 *		expect	  (i  ) - Erwartete Anzahl der Mat.-Parameter	     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 21-01-1997	- written by Peter Ellsiepen		     *
 *		21-12-1999	- B.M.: Mat.par.ueberpruefung in Physik      *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FileReadParamOld(
FILE	       *file,
char	       *physname,
TCount		expect)
{
  TBool		ok;
  long		pos;
  TPhysType	type;
  PPhysDef	phys;
  TBool		found;
  char		line[256];
  char	       *s;
  char		format[80];
  TCount	matsets;
  TCount	mats;
  TIndex	i;

  /*___ Pruefen, ob die Datei offen ist _____________________________________*/

  if (file == NULL)
  {
    Error((TXT("FileReadParam: file must be opened")));
    return FALSE;
  }

  /*___ Momentane Position in der Datei merken ______________________________*/

  pos = ftell(file);

  /*___ Physik bestimmen ____________________________________________________*/

  type = PhysTypeFromId(physname);

  if (type == PT_None)
  {
    Error((TXT("FileReadParam: physics \"%s\" is undefined"), physname));
    fseek(file, pos, SEEK_SET);
    return FALSE;
  }

  phys = &physDef_[type];

  /*___ Token (Physik-Name) in der Datei suchen _____________________________*/

  sprintf(format, "phys=%s", physname);

  found = FALSE;
  while (!feof(file) && !found)
  {
    FileSkipComment(file);
    if (fgets(line, sizeof(line), file) != NULL)
    {
      while ((s = strchr(line, '#')) != NULL)
        *s = '\0';

      found = (strcasecmp(line, format) != 0);
    }
  }

  if (!found)
  {

    Error((TXT("material parameters for physics %s not found"), physname));
    fseek(file, pos, SEEK_SET);
    return FALSE;

  }

  /*___ Anzahl der Materialparameter aus Datei lesen ________________________*/

  sprintf(format, "phys=%s matsets=%s mats=%s", physname, SF_C, SF_C);
  if (sscanf(line, format, &matsets, &mats) != 2)
  {

    Error((TXT("error reading \"phys=...\" line (physics %s)"), physname));
    fseek(file, pos, SEEK_SET);
    return FALSE;

  }

  /*___ Pruefen der Anzahl Materialparameter ________________________________*/

  if (expect == -1)
  {
    Warning((TXT("verification of mat.par. in the physics!"))); 
  }
  else
  {
    if (mats != expect)
    {

      Error((TXT("physics %s: wrong number of material parameters:\n"
            "\t\t\texpected: %d, file: %d"), phys->name, expect, mats));
      fseek(file, pos, SEEK_SET);
      return FALSE;

    }
  }

  /*___ Feld   der Materialparameter allokieren _____________________________*/

  if (phys->mat != NULL)
  {
    Warning((TXT("material parameters in physics %s are overwritten"),
             physname));
    Free(phys->mat);
  }

  PhysMatAlloc(type, matsets, mats);

  /*___ Werte  der Materialparameter aus Datei lesen ________________________*/

  ok = TRUE;
  for (i=0 ; ok && i<matsets*mats ; i++)
  {
    FileSkipComment(file);
    ok = (fscanf(file, SF_V, &phys->mat[i]) == 1);
  }
  Message((TXT("%2d*%2d mat. par.    read    (%s)."), i/mats, mats, physname));

  /*___ Anfangs-Position in der Datei zuruecksetzen _________________________*/

  fseek(file, pos, SEEK_SET);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileReadParamNew - Material-Parameter einlesen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : file	  (i  ) - offene Datei				     *
 *		filename  (i  ) - Dateiname				     *
 *		physname  (i  ) - Identifikation der Physik		     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 03-06-1998	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
 *		FileReadParamData: Parameter-Daten lesen		     *
\*---------------------------------------------------------------------------*/
static	TBool	FileReadParamData(
FILE	       *file,
char	       *name,
TCount		line,
TCount		level,
PPhysDef	phys,
TCount		matsets,
TCount		matset,
TBool		valid[],
TBool	       *ignore,
TIndex	       *realmats)
{
  TBool		ok;
  char		indent[32], buf[256], *s, *lval, *rval;
  FILE	       *incfile;
  TBool		incpipe;
  TIndex	index, i;

  sprintf(indent, "%*s", 2*level, "");

  Message((TXT("%sreading material parameters from file\n"
	   "\t\t       %s\"%s\" ..."), indent, indent, name));

  /* ignore defaultmaessig auf FALSE, nur wenn 'ignore' in *.param-File
   * steht, dann wird diese Variable auf TRUE gesetzt 
   * --> Ueberpruefung der Materialparameter erfolgt im Element(Physik)
   *
   * realmats gibt die Anzahl der wirklich eingelesenen Materialparameter
   * an.
   */

  *ignore   = FALSE;
  *realmats = 0;

  /*___ Datei abarbeiten ____________________________________________________*/

  ok = TRUE;
  while (ok && !feof(file))
  {
    /*___ Kommentar ueberlesen ______________________________________________*/

    line += FileSkipComment(file);

    /*___ Zeile einlesen ____________________________________________________*/

    if (fgets(buf, sizeof(buf), file) == NULL)
      continue;

    line++;

    /*___ Kommentar und Leerraum am Zeilenende loeschen _____________________*/

    while ((s = strchr(buf, '#')) != NULL)
      *s = '\0';

    s = &buf[strlen(buf)-1];
    while (s >= buf && (*s == ' ' || *s == '\t' || *s == '\n'))
      *s-- = '\0';

    if (strlen(buf) == 0)
      continue;

    /*___ Wertepaar "lval=rval" identifizieren ______________________________*/

    if (!(ok = (s = strchr(buf, '=')) != NULL))
    {
      Error((TXT("%s\"%s\":%d - <lval>=<rval> expected"), indent, name, line));
      break;
    }

    *s	 = '\0';
    lval = buf;
    rval = s+1;

    while (*lval == ' ' || *lval == '\t')
      lval++;

    s = &lval[strlen(lval)-1];
    while (s >= lval && (*s == ' ' || *s == '\t' || *s == '\n'))
      *s-- = '\0';

    if (!(ok = (strlen(lval) != 0)))
    {
      Error((TXT("%s\"%s\":%d (\'%s\') - <lval> is empty"), indent, name, line, lval));
      break;
    }

    while (*rval == ' ' || *rval == '\t')
      rval++;

    if (!(ok = (strlen(rval) != 0)))
    {
      Error((TXT("%s\"%s\":%d ('%s') - <rval> is empty"), indent, name, line, lval));
      break;
    }

    /*___ Token "phys" am Anfang? Dann Einlesen beenden! ____________________*/

    if (strcasecmp(lval, "phys") == 0)
      break;

    /*___ Token "include" am Anfang? Dann Datei einlesen! ___________________*/

    else if (strcasecmp(lval, "include") == 0)
    {
      ok = (incfile = FileOpenRead(rval, &incpipe)) != NULL;
      if (!ok)
      {
	Error((TXT("%s\"%s\":%d - cannot open include file \"%s\""),
	       indent, name, line, rval));
      }
      else
      {
	Message((TXT("%s\"%s\":%d - include file"), indent, name, line));
	ok = FileReadParamData(incfile, rval, 0, level+1,
			       phys, matsets, matset, valid, 
			       ignore, realmats);
	FileClose(incfile, incpipe);
      }
    }

    /*___ Token "matset" am Anfang? Dann neuer Materialparameter-Satz! ______*/

    else if (strcasecmp(lval, "matset") == 0)
    {
      ok = (sscanf(rval, SF_C, &matset) == 1);
      if (!ok)
	Error((TXT("%s\"%s\":%d - bad value %s"),
	       indent, name, line, rval));
      else
      {
	ok = (matset >= 1 && matset <= matsets);
	if (!ok)
	  Error((TXT("%s\"%s\":%d - invalid mat.par. set %d"),
		 indent, name, line, matset));
	matset--;
      }
    }

    /* Token "ignore" am Anfang? Dann Einlesen beenden! 
     *
     *  --> fuer Physik Posilvel eingebaut (MAXWELL-Koerper)
     */

    else if (strcasecmp(lval, "ignore") == 0)
      *ignore = TRUE;

    /*___ Sonstiges Token ist Materialparameter-Name ________________________*/

    else
    {
      index = PhysMatIndex(phys->type, lval);

      if (index < 0)
	Message((TXT("%s\"%s\":%d - unknown mat.par. \"%s\" ignored"),
		 indent, name, line, lval));
      else if (index >= phys->mats)
	Error((TXT("%s\"%s\":%d - invalid mat.par. index %d"),
	       indent, name, line, index));
      else
      {
	index += matset * phys->mats;
	if (sscanf(rval, SF_V, &phys->mat[index]) != 1)
	  Error((TXT("%s\"%s\":%d - bad value %s"),
		 indent, name, line, rval));
	else
	{  
	  valid[index] = TRUE;
	  *realmats = *realmats + 1;
	}  
      }
    }
  }

  return ok;
}

TBool		FileReadParamNew(
FILE	       *file,
char	       *filename,
char	       *physname)
{
  TBool		ok;
  long		pos;
  TPhysType	type;
  PPhysDef	phys;
  TBool		found;
  TCount	line;
  char		buf[256], *s;
  char		format[80];
  TCount	matsets;
  TIndex	matset;
  TCount	mats;
  TBool        *valid;
  FILE	       *incfile;
  FILE	       *incpipe;
  TIndex	i, realmats;
  TBool		ignore;

  /*___ Pruefen, ob die Datei offen ist _____________________________________*/

  if (file == NULL)
  {
    Error((TXT("FileReadParam: file must be opened")));
    return FALSE;
  }

  /*___ Momentane Position in der Datei merken ______________________________*/

  pos = ftell(file);

  /*___ Zeilennummer bestimmen ______________________________________________*/

  line = 0;
  rewind(file);
  while (ftell(file) < pos)
    if (fgetc(file) == '\n')
      line++;

  /*___ Physik bestimmen ____________________________________________________*/

  type = PhysTypeFromId(physname);

  if (type == PT_None)
  {
    Error((TXT("FileReadParam: physics \"%s\" is undefined"), physname));
    fseek(file, pos, SEEK_SET);
    return FALSE;
  }

  phys = &physDef_[type];

  /*___ Token (Physik-Name) in der Datei suchen _____________________________*/

  sprintf(format, "phys=%s", physname);

  found = FALSE;
  while (!feof(file) && !found)
  {
    line += FileSkipComment(file);
    if (fgets(buf, sizeof(buf), file) != NULL)
    {
      line++;
      while ((s = strchr(buf, '#')) != NULL)
	*s = '\0';
      found = (strstr(buf, format) != NULL);
    }
  }

  if (!found)
  {
    Error((TXT("material parameters for physics %s not found"), physname));
    fseek(file, pos, SEEK_SET);
    return FALSE;
  }

  /*___ Anzahl der Materialparameter aus Datei lesen ________________________*/

  sprintf(format, "phys=%s matsets=%s", physname, SF_C);
  if (sscanf(buf, format, &matsets) != 1)
  {
    Error((TXT("error reading \"phys=...\" line (physics %s)"), physname));
    fseek(file, pos, SEEK_SET);
    return FALSE;
  }

  matset = 0;
  mats	 = phys->mats;

  /*___ Feld   der Materialparameter allokieren _____________________________*/

  if (phys->mat != NULL)
  {
    Warning((TXT("material parameters in physics %s are overwritten"),
             physname));
    Free(phys->mat);
  }

  PhysMatAlloc(type, matsets, mats);

  /*___ Alle Materialparameter ungueltig markieren __________________________*/

  AllocNew(valid, TBool, matsets*mats);
  for (i=0 ; i<matsets*mats ; i++)
    valid[i] = FALSE;

  /*___ Daten einlesen ______________________________________________________*/

  ok = FileReadParamData(file, filename, line, 0,
			 phys, matsets, matset, valid, &ignore, &realmats);

  /*___ Daten pruefen _______________________________________________________*/

  if (ok && !ignore)
  {
    for (i=0 ; i<matsets*mats ; i++)
      if (!valid[i])
      {


	Error((TXT("physics %-8s: mat.par. %s (set %d) undefined!"),
		physname, ArrayAt(phys->matdef, i%mats).name, i/mats+1));
	ok = FALSE;


      }
  }

  if (ignore)
  {  
    Warning((TXT("no verification of mat. par. after reading param-file!")));
    Message((TXT("%2d mat. par. read (%s)."), realmats, physname));
  }

  if (ok && !ignore)
    Message((TXT("%2d*%2d mat. par.    read    (%s)."),
             matsets, mats, physname));

  /*___ Anfangs-Position in der Datei zuruecksetzen _________________________*/

  fseek(file, pos, SEEK_SET);

  /*___ Speicher freigeben __________________________________________________*/

  Free(valid);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteShape	- Ansatz-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Ansaetze			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteShape(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TShapeType	type;
  PShapeDef	shape;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Zahl der Ansatz-Definitionen bestimmen ______________________________*/

  count = 0;
  for (type=(TShapeType)(ST_None+1); type<ST_Max; type++)
    if (strcmp(shapeDef_[type].name, "NONE") != 0)	/* Name nicht "NONE"?*/
      count++;

  /*___ Header schreiben ____________________________________________________*/

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "SHAPE\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "DIM\t%d\n", DIM) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  for (type=(TShapeType)(ST_None+1); type<ST_Max; type++)
    if (strcmp(shapeDef_[type].name, "NONE") != 0)	/* Name nicht "NONE"?*/
    {
      shape = &shapeDef_[type];

      ok = ok && (fprintf(file, "type=%s geom=%s dofs=%d "
				"order1=%d order2=%d orderb=%d\n",
				shape->name,
				ShapeTrans(shape)->name,
				ShapeDofs( shape),
				ShapeGauss(shape,0)->order,
				ShapeGauss(shape,1)->order,
				ShapeBound(shape  )->order) > 0);

      /*___ Alle Freiheitsgrad-Definitionen schreiben _______________________*/

      ArrayEACH(shape->dof, TDofDef, dofDef)
	ok = ok && (fprintf(file, "dof=%s\tbasis=%s\ttest=%s\n",
				    dofDef->name,
		  ShapeBasis(shape, dofDef->trial)->name,
		  ShapeBasis(shape, dofDef->test )->name) > 0);
      ArrayNEXT
    }

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d shape defs   written (%s)."), count, name));
  
  if (ok)
    return count;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteNodes	- Knoten-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Knoten			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteNodes(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	number;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Header schreiben ____________________________________________________*/

  count = MeshNodes(mesh_);

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "NODE\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "DIM\t%d\n", DIM) > 0);
  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  number = 1;
  NodeEACH(node)

    /*___ Nummer pruefen ____________________________________________________*/

    if (NodeGlobal(node) != number)
    {
      Warning((TXT("error writing node %d: internal number is %d.\n"),
	       number, NodeGlobal(node)));
    }

    /*___ Koordinaten schreiben _____________________________________________*/

    ok = ok && (fprintf(file, PF_V, NodeRefX(node)) > 0);
    ok = ok && (fprintf(file, PF_V, NodeRefY(node)) > 0);
#if	(DIM==3)
    ok = ok && (fprintf(file, PF_V, NodeRefZ(node)) > 0);
#endif
    ok = ok && (fprintf(file, "\n") > 0);

    number++;
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d nodes        written (%s)."), count, name));

  if (ok)
    return count;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteUGMesh	- "*.mesh-Datei" in UG Format rausschreiben  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 10-10-2000	- written by Christian Wieners		     *
 *		08-11-2000	- Martin Ammann (erweitert auf 3d)	     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FileWriteUGMesh(
char	       *name)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TIndex	number, bnumber, nmax;
  TIndex       *Id;
  TIndex	i;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Diverse Anzahlen ermitteln __________________________________________*/

  bnumber = number = nmax = 0;
  NodeEACH(node)
#if (DIM == 2)
    if (node->edges != 1) 
    {
      PEdgeList	pe = node->edge;

      number++;
      for (i=0; i<node->edges; i++, pe = pe->next)
#elif (DIM == 3)
    if (node->dofs > 3 || node->dofs == 2)	// aus lib3/files.c (UR: 12.10.10)
    {
      PSurfList	pe = node->surf;

      number++;
      for (i=0; i<node->surfs; i++, pe = pe->next)
#endif
      {
	if (pe->data->mark != 0)
	{
	  bnumber++;
	  break;
	}
      }
      nmax = MAX(nmax,node->global) + 1;
    }
  NodeNEXT

  /*___ "*.mesh-file" schreiben (zuerst Knoten auf "au"seren Kanten) ________*/

/*  Id = (TIndex *)malloc(sizeof(TIndex)*nmax);*/
  AllocNew(Id, TIndex, nmax);

  ok = (fprintf(file, "POINTS: %d\n",number) > 0);

  number = 0;
  NodeEACH(node)
#if (DIM == 2)
    if (node->edges != 1) 
    {
      PEdgeList	pe = node->edge;

      for (i=0; i<node->edges; i++, pe = pe->next)
      {
	if (pe->data->mark != 0)
	{
	  ok = ok && (fprintf(file,"%20.12e %20.12e\n",
			      node->ref[0],node->ref[1]) > 0);
	  Id[node->global] = number++;
	  break;
	}
      }
#elif (DIM == 3)
    if (node->dofs > 3 || node->dofs == 2)	// aus lib3/files.c (UR: 12.10.10)
    {
      PSurfList	pe = node->surf;

      for (i=0; i<node->surfs; i++, pe = pe->next)
      {
	if (pe->data->mark != 0)
	{
	  ok = ok && (fprintf(file,"%20.12e %20.12e %20.12e\n",
			      node->ref[0],node->ref[1],node->ref[2]) > 0);
	  Id[node->global] = number++;
	  break;
	}
      }
#endif
    }
  NodeNEXT

  /*___ "*.mesh-file" schreiben (dann Knoten im Gebiet ) ____________________*/

  NodeEACH(node)
#if (DIM == 2)
    if (node->edges != 1) 
    {
      PEdgeList	pe = node->edge;

      for (i=0; i<node->edges; i++, pe = pe->next)
#elif (DIM == 3)
    if (node->dofs > 3 || node->dofs == 2)	// aus lib3/files.c (UR: 12.10.10)
    {
      PSurfList	pe = node->surf;

      for (i=0; i<node->surfs; i++, pe = pe->next)
#endif
      {
	if (pe->data->mark != 0)
	  break;
      }
#if (DIM == 2)
      if (i == node->edges)
      {
	ok = ok && (fprintf(file,"%20.12e %20.12e\n",
			    node->ref[0],node->ref[1]) > 0);
#elif (DIM == 3)
      if (i == node->surfs)
      {
	ok = ok && (fprintf(file,"%20.12e %20.12e %20.12e\n",
			    node->ref[0],node->ref[1],node->ref[2]) > 0);
#endif
	Id[node->global] = number++;
      }
    }
  NodeNEXT

  /*___ "*.mesh-file" schreiben (...  Elemente ) ____________________________*/

  ok = ok && (fprintf(file, "CELLS: %d\n",MeshElems(mesh_)) > 0);

  ElemEACH(elem)
#if (DIM == 2)
    ok = ok && (fprintf(file,"%d %d",elem->nodes/2, elem->mat) > 0);
    for (i=0; i<elem->nodes/2; i++)
      ok = ok && (fprintf(file," %d",Id[elem->node[i]->global]) > 0);
#elif (DIM == 3)
    if (elem->nodes == 8)
    {
      ok = ok && (fprintf(file,"%d %d",elem->nodes, elem->mat) > 0);
      for (i=0; i<elem->nodes; i++)
        ok = ok && (fprintf(file," %d",Id[elem->node[i]->global]) > 0);
    }
    else
    {
      ok = ok && (fprintf(file,"%d %d",elem->nodes/5*2, elem->mat) > 0);
      for (i=0; i<elem->nodes/5*2; i++)
        ok = ok && (fprintf(file," %d",Id[elem->node[i]->global]) > 0);
    }
#endif
    ok = ok && (fprintf(file,"\n") > 0);
  ElemNEXT
  
  /*___ Abschlussarbeiten ___________________________________________________*/

  Free(Id);

  FileClose(file, pipe);

  Message((TXT("UG-MESH-File written (%s)."), name));

  return (ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteUGBnd	- "*.bnd-Datei" in UG Format rausschreiben   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 10-10-2000	- written by Christian Wieners		     *
 *		08-11-2000	- Martin Ammann (erweitert auf 3d)	     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteUGBnd(
char	       *name)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TIndex	bnumber, nmax, segm;
  TIndex       *Id;
  TIndex	i;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  bnumber = nmax = segm = 0;
#if (DIM == 2)
  NodeEACH(node)
    if (node->edges != 1) 
    {
      PEdgeList	pe = node->edge;

      for (i=0; i<node->edges; i++, pe = pe->next)
      {
	if (pe->data->mark != 0)
	{
	  segm = MAX(pe->data->mark,segm);
	  bnumber++;
	  break;
	}
      }
      nmax = MAX(nmax,node->global) + 1;
    }
  NodeNEXT
#elif (DIM == 3)
  NodeEACH(node)
    if (node->dofs > 3 || node->dofs == 2)	// aus lib3/files.c (UR: 12.10.10)
    {
      if (node->surfs > 0)
        bnumber++;
      nmax = MAX(nmax,node->global) + 1;
    }
  NodeNEXT

  SurfEACH(surf)
    if (surf->mark != 0)
    {
      segm = MAX(surf->mark,segm);
    }
  SurfNEXT
#endif

  /*Id = (TIndex *)malloc(sizeof(TIndex)*nmax);*/
  AllocNew(Id, TIndex, nmax);

  /*___ "*.bnd-file" schreiben (zuerst Knoten auf "au"seren Kanten) _________*/

  ok = (fprintf(file, "POINTS: %d\n",bnumber) > 0);
  bnumber = 0;
  NodeEACH(node)
#if (DIM == 2)
    if (node->edges != 1) 
    {
      PEdgeList	pe = node->edge;

      for (i=0; i<node->edges; i++, pe = pe->next)
#elif (DIM == 3)
    if (node->dofs > 3 || node->dofs == 2)	// aus lib3/files.c (UR: 12.10.10)
    {
      PSurfList	pe = node->surf;

      for (i=0; i<node->surfs; i++, pe = pe->next)
#endif
      {
	if (pe->data->mark != 0)
	{
#if (DIM == 2)
	  ok = ok && (fprintf(file,"%20.12e %20.12e\n",
			      node->ref[0],node->ref[1]) > 0);
#elif (DIM == 3)
	  ok = ok && (fprintf(file,"%20.12e %20.12e %20.12e\n",
			      node->ref[0],node->ref[1],node->ref[2]) > 0);
#endif
	  Id[node->global] = bnumber++;
	  break;
	}
      }	
    }
  NodeNEXT

  /*___ "*.bnd-file" schreiben (dann Segmente ) ____________________________*/

  ok = ok && (fprintf(file, "SEGMENTS: %d\n",segm) > 0);
  for (i=0; i<segm; i++)
    ok = ok && (fprintf(file, "1 0\n") > 0);

  /*___ "*.bnd-file" schreiben: einzelne Kanten/Oberflaechen spezifizieren _*/

#if (DIM == 3)
  bnumber = 0;
  SurfEACH(surf)
    if (surf->mark !=0)
      bnumber++;
  SurfNEXT
#endif
  ok = ok && (fprintf(file, "FACES: %d\n",bnumber) > 0);
#if (DIM == 2)
  EdgeEACH(edge)
    if (edge->mark !=0)
      ok = ok && (fprintf(file,"2 %d %d %d\n",
			  edge->mark,
			  Id[edge->node[0]->global],
			  Id[edge->node[1]->global]) > 0);
  EdgeNEXT
#elif (DIM == 3)
  SurfEACH(surf)
    if (surf->mark !=0)
    {
      if (surf->node[3]->dofs == 3)			       /* Tetraeder */
	ok = ok && (fprintf(file,"3 %d %d %d %d\n",
			    surf->mark,
			    Id[surf->node[0]->global],
			    Id[surf->node[1]->global],
			    Id[surf->node[2]->global]) > 0);
      else						       	   /* Brick */
	ok = ok && (fprintf(file,"4 %d %d %d %d %d\n",
			    surf->mark,
			    Id[surf->node[0]->global],
			    Id[surf->node[1]->global],
			    Id[surf->node[2]->global],
			    Id[surf->node[3]->global]) > 0);
    }
  SurfNEXT
#endif

  /*___ Abschlussarbeiten ___________________________________________________*/

  Free(Id);

  FileClose(file, pipe);

  Message((TXT("UG-BND-File written (%s)."), name));

  return (ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWritePrincipleStress- ...				     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 20-08-2010	- written by Hans-Uwe Rempler		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FileWritePrincipleStress(
char	       *name,
TValue		tension)
{
  FILE	       *file;
  TBool		pipe, ok, first;
  PElem		elem;
  TIndex	col;
  TIndex	i, j, k, q;
  TValue	t, value;
  char		uvarname[32];
  
  t		= mainDaeData_.sca.t;
  first		= TRUE;
  
  /*___ Datei oeffnen _______________________________________________________*/
  
  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
           fileErrorName_, fileErrorText_[fileErrorCode_]));
    return (FALSE);
  }
  
  /*___ Header schreiben ____________________________________________________*/
  
  ok = FileWriteStamp(file);
  
  ok = ok && (fprintf(file, "%f", tension  ) > 0);
  
  ok = ok && (fprintf(file, "\n") > 0);
  
  if (!ok)
  {
    Warning(("Fehler beim Schreiben der Daten!!"));
    return (FALSE);
  }
  
  /*___ Datei schliessen __________________________________________________*/
  
  FileClose(file, pipe);
  
  return (TRUE);
  
}

// /*---------------------------------------------------------------------------*\
//  *									     *
//  * Name       : FileWriteUvars	- Ausgabedatei fuer Element Benutzerfelder   *
//  *									     *
//  *---------------------------------------------------------------------------*
//  *									     *
//  * Parameter  : name	  (i  ) - Dateiname				     *
//  *									     *
//  * Return     : TBool		- alles ok?				     *
//  *									     *
//  * Revisions  : 20-08-2010	- written by Hans-Uwe Rempler		     *
//  *									     *
// \*---------------------------------------------------------------------------*/

// TBool		FileWriteUvars(
// char	       *name)
// {
//   FILE	       *file;
//   TBool		pipe, ok, first;
//   PElem		elem;
//   TIndex	col;
//   TIndex	i, j, k, q;
//   TValue	t, value;
//   char		uvarname[32];
  
//   t		= mainDaeData_.sca.t;
//   first		= TRUE;
  
//   /*___ Datei oeffnen _______________________________________________________*/
  
//   if ((file = FileOpenWrite(name, &pipe)) == NULL)
//   {
//     Error((TXT("error writing file %s: %s"),
//            fileErrorName_, fileErrorText_[fileErrorCode_]));
//     return (FALSE);
//   }
  
//   /*___ Header schreiben ____________________________________________________*/
  
//   ok = FileWriteStamp(file);
  
//   /*___ alle Elemente _______________________________________________________*/
  
//   ElemEACH(elem)
    
//     /*___ Variablenlegende (einmalig) schreiben _____________________________*/
    
//     if (first)
//     {
//       col = 1;
//       ok  = ok && (fprintf(file,
//                    "#\n"
//                    "# %02d:%-12s ", col,"elem_num") > 0);		col++;
//       ok  = ok && (fprintf(file,
//                      "%02d:%-13s ", col,"quad_num") > 0);		col++;
      
//       for (i=0; i<UV_LEN; i++)
//       {
//         switch (UV_TYPE(i))
//         {
//           case UV_Index:	{ /*-----------------------------------------*/
//                 ok  = ok && (fprintf(file,
//                      "%02d:%-13s ", col, UV_NAME(i)) > 0);		col++;
//             break;		}
//           case UV_Value:	{ /*-----------------------------------------*/
//                 ok  = ok && (fprintf(file,
//                      "%02d:%-13s ", col, UV_NAME(i)) > 0);		col++;
//             break;		}
//           case UV_Vector:	{ /*-----------------------------------------*/
//             for (j=0; j<DIM; j++) {
//               sprintf(uvarname, "%s[%02d]", UV_NAME(i), j+1);
//               ok = ok && (fprintf(file,
//                      "%02d:%-13s ", col, uvarname  ) > 0);		col++;}
//             break;		}
//           case UV_Tensor1:	{ /*-----------------------------------------*/
//             for (j=0; j<DIM; j++)   {
//                 sprintf(uvarname, "%s[%d]", UV_NAME(i), j+1);
//                 ok = ok && (fprintf(file,
//                      "%02d:%-13s ", col, uvarname  ) > 0);		col++;}
//             break;		}
//           case UV_Tensor2:	{ /*-----------------------------------------*/
//             for (j=0; j<DIM; j++)
//               for (k=0; k<DIM; k++) {
//                 sprintf(uvarname, "%s[%d%d]", UV_NAME(i), j+1, k+1);
//                 ok = ok && (fprintf(file,
//                      "%02d:%-13s ", col, uvarname  ) > 0);		col++;}
//             break;		}
//           case UV_Tensor21:	{ /*-----------------------------------------*/
//             for (j=0; j<2; j++)   {
//                 sprintf(uvarname, "%s[%d]", UV_NAME(i), j+1);
//                 ok = ok && (fprintf(file,
//                      "%02d:%-13s ", col, uvarname  ) > 0);		col++;}
//             break;		}
//           case UV_Tensor22:	{ /*-----------------------------------------*/
//             for (j=0; j<2; j++)
//               for (k=0; k<2; k++) {
//                 sprintf(uvarname, "%s[%d%d]", UV_NAME(i), j+1, k+1);
//                 ok = ok && (fprintf(file,
//                      "%02d:%-13s ", col, uvarname  ) > 0);		col++;}
//             break;		}
//           case UV_Tensor31:	{ /*-----------------------------------------*/
//             for (j=0; j<3; j++)   {
//                 sprintf(uvarname, "%s[%d]", UV_NAME(i), j+1);
//                 ok = ok && (fprintf(file,
//                      "%02d:%-13s ", col, uvarname  ) > 0);		col++;}
//             break;		}
//           case UV_Tensor32:	{ /*-----------------------------------------*/
//             for (j=0; j<3; j++)
//               for (k=0; k<3; k++) {
//                 sprintf(uvarname, "%s[%d%d]", UV_NAME(i), j+1, k+1);
//                 ok = ok && (fprintf(file,
//                      "%02d:%-13s ", col, uvarname  ) > 0);		col++;}
//             break;		}
//           default: return FALSE;
//         }
//       }
//     }
    
//     ok = ok && (fprintf(file, "\n") > 0);
    
//     /*___ alle Elementgausspunkte ___________________________________________*/
    
//     for (q=0; q<UV_GPS; q++)
//     {
//       ok = ok && (fprintf(file,
//                         "  %-16d%-16d", elem->number, q+1) > 0);
      
//       for (i=0; i<UV_LEN; i++)
//       {
//         switch (UV_TYPE(i))
//         {
//           case UV_Index:	{ /*-----------------------------------------*/
//              value = UV_INDEX(q,i);
//              ok    = ok && (fprintf(file, 
//                         "%16.9e ", value)               > 0);
//             break;		}
//           case UV_Value:	{ /*-----------------------------------------*/
//              value = UV_VALUE(q,i);
//              ok    = ok && (fprintf(file, 
//                         "%16.9e ", value)               > 0);
//             break;		}
//           case UV_Vector:	{ /*-----------------------------------------*/
//             for (j=0; j<DIM; j++) {
//               value = VectorGetVal(UV_VECTOR(q,i), j+1);
//               ok    = ok && (fprintf(file, 
//                         "%16.9e ", value)               > 0);		      }
//             break;		}
//           case UV_Tensor1:	{ /*-----------------------------------------*/
//             for (j=0; j<DIM; j++)   {
//                 value = TensorGetVal1(UV_TENSOR(q,i), j+1);
//                 ok    = ok && (fprintf(file, 
//                         "%16.9e ", value)               > 0);		      }
//             break;		}
//           case UV_Tensor2:	{ /*-----------------------------------------*/
//             for (j=0; j<DIM; j++)
//               for (k=0; k<DIM; k++) {
//                 value = TensorGetVal2(UV_TENSOR(q,i), j+1, k+1);
//                 ok    = ok && (fprintf(file, 
//                         "%16.9e ", value)               > 0);		      }
//             break;		}
//           case UV_Tensor21:	{ /*-----------------------------------------*/
//             for (j=0; j<2; j++)   {
//                 value = TensorGetVal1(UV_TENSOR(q,i), j+1);
//                 ok    = ok && (fprintf(file, 
//                         "%16.9e ", value)               > 0);		      }
//             break;		}
//           case UV_Tensor22:	{ /*-----------------------------------------*/
//             for (j=0; j<2; j++)
//               for (k=0; k<2; k++) {
//                 value = TensorGetVal2(UV_TENSOR(q,i), j+1, k+1);
//                 ok    = ok && (fprintf(file, 
//                         "%16.9e ", value)               > 0);		      }
//             break;		}
//           case UV_Tensor31:	{ /*-----------------------------------------*/
//             for (j=0; j<3; j++)   {
//                 value = TensorGetVal1(UV_TENSOR(q,i), j+1);
//                 ok    = ok && (fprintf(file, 
//                         "%16.9e ", value)               > 0);		      }
//             break;		}
//           case UV_Tensor32:	{ /*-----------------------------------------*/
//             for (j=0; j<3; j++)
//               for (k=0; k<3; k++) {
//                 value = TensorGetVal2(UV_TENSOR(q,i), j+1, k+1);
//                 ok    = ok && (fprintf(file, 
//                         "%16.9e ", value)               > 0);		      }
//             break;		}
//           default: return FALSE;
//         }
//       }
    
//     ok = ok && (fprintf(file, "\n") > 0);
    
//     }
    
//     first = FALSE;
    
//   ElemNEXT
  
//   ok = ok && (fprintf(file, "\n") > 0);
  
//   if (!ok)
//   {
//     Warning(("Fehler beim Schreiben der Daten!!"));
//     return (FALSE);
//   }
  
//   /*___ Datei schliessen __________________________________________________*/
  
//   FileClose(file, pipe);
  
//   return (TRUE);
  
// }

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteTec	- Ausgabedatei fuer Tecplot schreiben        *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *              quadtec	  (i  ) - Ausgabe von quadratischen Ansaetzen?	     *
 *									     *
 * Return     : TBool		- alles ok?				     *
 *									     *
 * Revisions  : 21-02-2001	- written by Martin Ammann    		     *
 *		11-12-2007	- Hans-Uwe Rempler - Erweiterung: Quad. Elem.*
 *									     *
\*---------------------------------------------------------------------------*/

TBool		FileWriteTec(
char	       *name,
TBool	    	quadtec)
{
  TIndex	j;
  FILE	       *file;
  TBool		pipe, ok;
  TCount	nodes, elems, node_max, max_dofs;
  PElem		elem;
  TValue	t;
  TVarDefArray	vararr;			/* Feld interne Variablen	     */
  PVarDef	vardef;			/* Definition interne Variable	     */
  TBool		disconti;
  
  elem  = MeshFirstElem(mesh_);
  elems = MeshElems(mesh_);
  t	= mainDaeData_.sca.t;

  /*___ Anzahl Knoten pauschal zunaechst auf lin. Elemente setzen __ -> [x] _*/

#if (DIM==2)
  if (elem->nodes == 4 || elem->nodes == 8)
    node_max = 4;
  else if (elem->nodes == 3 || elem->nodes == 6)
    node_max = 3;
  else
    Warning(("Unbekannte Knotenzahl: %d", elem->nodes));
#elif (DIM==3)
  if (elem->nodes == 8 || elem->nodes == 20)
    node_max = 8;
  else if (elem->nodes == 4 || elem->nodes == 5 || elem->nodes == 10)
    node_max = 4;			/* Fuer MINI-Element		     */
  else
    Warning(("Unbekannte Knotenzahl: %d", elem->nodes));
#endif

  /*___ Annahme: max. Anzahl der Freiheitsgrade am ersten Knoten ____________*/

  max_dofs = elem->node[0]->dofs;	/* Anzahl Freiheitsgrade	     */
  nodes = MeshNodes(mesh_);		/* Anzahl Knoten		     */

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return (FALSE);
  }

  /*___ Header schreiben ____________________________________________________*/

  ok = (fprintf(file, "TITLE\t\t= \"%s\"\n", "tecplotausgabe") > 0);
  ok = ok && (fprintf(file, "VARIABLES\t= \"X\"\n") > 0);
  ok = ok && (fprintf(file, "\"Y\"\n") > 0);
#if (DIM==3)
  ok = ok && (fprintf(file, "\"Z\"\n") > 0);
#endif

  /*___ Namen der Freiheitsgrade schreiben (-> .shape) ______________________*/

  for (j=0 ; j<max_dofs ; j++)
  {
    ok = ok && (fprintf(file, "\"%s\"\n", 
			      ShapeDof(elem->shape, j).name) > 0);
  }

  /*___ Namen der int. Variablen schreiben (-> .ivars) ______________________*/

  vararr = elem->phys->var;
  for (j=0 ; j<ArrayUsed(vararr) ; j++)
  {
    vardef = &ArrayAt(vararr, j);

    if (vardef->useit)
    {
      ok = ok && (fprintf(file, "\"%s\"\n", vardef->name) > 0);
    }
  }
  ok = ok && (fprintf(file, "\n") > 0);

  ok = ok && (fprintf(file, "ZONE T\t=\"%+14.7E\"\n", t) > 0); 
  ok = ok && (fprintf(file, "N=%4d, ", nodes) > 0);
  ok = ok && (fprintf(file, "E=%4d, ", elems) > 0);
  ok = ok && (fprintf(file, "F=FEPOINT, ") > 0);

  /*___ Elementtyp abhaengig von quad. Ausgabe schreiben ____________________*/

#if (DIM==2)
  if (elem->nodes == 4)
    ok = ok && (fprintf(file, "ET=Quadrilateral\n") > 0);
  else if (elem->nodes == 8 && !quadtec)
    ok = ok && (fprintf(file, "ET=Quadrilateral\n") > 0);
  else if (elem->nodes == 8 && quadtec)
    ok = ok && (fprintf(file, "ET=Quadrilateralquad\n") > 0);
  else if (elem->nodes == 3)
    ok = ok && (fprintf(file, "ET=Triangle\n") > 0);
  else if (elem->nodes == 6 && !quadtec)
    ok = ok && (fprintf(file, "ET=Triangle\n") > 0);
  else if (elem->nodes == 6 && quadtec)
    ok = ok && (fprintf(file, "ET=Trianglequad\n") > 0);
  else
    Warning(("Unbekannte Knotenzahl: %d", elem->nodes));
#elif (DIM==3)
  if (elem->nodes == 8)
    ok = ok && (fprintf(file, "ET=Brick\n") > 0);
  else if (elem->nodes == 20 && quadtec)
    ok = ok && (fprintf(file, "ET=Brickquad\n") > 0);
  else if (elem->nodes == 20 && !quadtec)
    ok = ok && (fprintf(file, "ET=Brick\n") > 0);
  else if (elem->nodes == 4)
    ok = ok && (fprintf(file, "ET=Tetrahedron\n") > 0);
  else if (elem->nodes == 10 && quadtec)
    ok = ok && (fprintf(file, "ET=Tetrahedronquad\n") > 0);
  else if (elem->nodes == 10 && !quadtec)
    ok = ok && (fprintf(file, "ET=Tetrahedron\n") > 0);
  else
    Warning(("Unbekannte Knotenzahl: %d", elem->nodes));
#endif

  /*___ Daten schreiben, pro Zeile ein Knoten mit Koord + Knotenwerten ______*/

  NodeEACH(node)
    {
      ok = ok && (fprintf(file, "%+14.7E ", NodeRefX(node)) > 0);
      ok = ok && (fprintf(file, "%+14.7E ", NodeRefY(node)) > 0);
#if  (DIM==3)
      ok = ok && (fprintf(file, "%+14.7E ", NodeRefZ(node)) > 0);
#endif

for (j=0 ; j<max_dofs ; j++)
      {
	ok = ok && (fprintf(file, "%+14.7E ", NodeGetDofValue(node,j)) > 0);
      }

      vararr = elem->phys->var;
      for (j=0 ; j<ArrayUsed(vararr) ; j++)
      {
	vardef = &ArrayAt(vararr, j);

	if (vardef->useit)
	{
    	  ok = ok && (fprintf(file, "%+14.7E ", 
	  			     NodeCalcVar(node, -1, vardef->name)) > 0);
	}
      }
      ok = ok && (fprintf(file, "\n") > 0);
    }
  NodeNEXT

  ok = ok && (fprintf(file, "\n") > 0);

  if (!ok)
  {
    Warning(("Fehler beim Schreiben der Daten!!"));
    return (FALSE);
  }

  /*___ Zusammenhaenge Element mit Knoten schreiben (Connectivity-List) _____*/

  ElemEACH(elem)
    /*___ Wenn Ausgabe quadratisch erfolgen soll, dann tatsaechliche Anzahl
          der Elementnnoten nehmen _________________________________ <- [x] _*/
    if (quadtec)  node_max = elem->nodes;
    j=0;
    ElemNodeEACH(elem, node)
      if (j < node_max)
	ok = ok && (fprintf(file, "%4d ", NodeGlobal(node)) > 0);
      j++;
    ElemNodeNEXT
    ok = ok && (fprintf(file, "\n") > 0);
  ElemNEXT

  /*___ Datei schliessen __________________________________________________*/

  FileClose(file, pipe);

  return (TRUE);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteElems	- Element-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Elemente			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteElems(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TBool		hybrid;
  TShapeType	shape_type;
  TPhysType	phys_type;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Element-Typ/Physik-Typ bestimmen ____________________________________*/

  shape_type  = MeshFirstElem(mesh_)->shape->type;
   phys_type  = MeshFirstElem(mesh_)->phys ->type;
  hybrid = FALSE;
  ElemEACH(elem)
    if (elem->shape->type != shape_type || elem->phys->type != phys_type)
      hybrid = TRUE;
  ElemNEXT

  /*___ Header schreiben ____________________________________________________*/

  count = MeshElems(mesh_);

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "ELEMENT\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);

  if (hybrid)
    ok = ok && (fprintf(file, "TYPE\tHYBRID\n") > 0);
  else
    ok = ok && (fprintf(file, "TYPE\t%s\t%s\n",
			      shapeDef_[shape_type].name,
			       physDef_[ phys_type].name) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  ElemEACH(elem)

    /*___ Element-Typ/Physik-Typ schreiben __________________________________*/

    if (hybrid)
      ok = ok && (fprintf(file, "%s %s ",
				shapeDef_[elem->shape->type].name,
				 physDef_[elem->phys ->type].name) > 0);

    /*___ Knoten-Liste schreiben ____________________________________________*/

    ElemNodeEACH(elem, node)
      ok = ok && (fprintf(file, PF_I, NodeGlobal(node)) > 0);
    ElemNodeNEXT

    ok = ok && (fprintf(file, "\n") > 0);
  ElemNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d elements     written (%s)."), count, name));

  if (ok)
    return count;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteElMat	- Element-Material-Datei schreiben	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Elemente			     *
 *									     *
 * Revisions  : 19-02-1997	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteElMat(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	e;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Header schreiben ____________________________________________________*/

  count = MeshElems(mesh_);

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "ELEMMAT\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  e = 1;
  ElemEACH(elem)
    ok = ok && (fprintf(file, "elem=" PF_I " mat=" PF_I "\n",
			e, elem->mat+1) > 0);
    e++;
  ElemNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d element mat. written (%s)."), count, name));

  if (ok)
    return count;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteBound	- Boundary-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Randbedingungen		     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteBound(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TBool		bound;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Zahl der Knoten mit Randbedingungen bestimmen _______________________*/

  count = 0;
  NodeEACH(node)
    bound = FALSE;
    NodeDofEACH(node, dof)
if (DofType(dof) != DT_None)
    bound = TRUE;
    NodeDofNEXT
    if (bound)
      count++;
  NodeNEXT

  /*___ Header schreiben ____________________________________________________*/

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "BOUNDARY\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  NodeEACH(node)

    /*___ Pruefen ob Randknoten _____________________________________________*/

    bound = FALSE;
    NodeDofEACH(node, dof)
      if ((DofType(dof) != DT_None))
	bound = TRUE;
    NodeDofNEXT

    /*___ Falls Randknoten, Randbedingungen schreiben _______________________*/

    if (bound)
    {
      ok = ok && (fprintf(file, "node=" PF_I , NodeGlobal(node)) > 0);
      NodeDofEACH(node, dof)
	switch (DofType(dof))
	{
	  case DT_None:
	    ok = ok && (fprintf(file, " n=" PF_B, 0.0) > 0);
	  break;
	  case DT_U:
	    ok = ok && (fprintf(file, " d=" PF_B, DofDelta(dof)) > 0);
	  break;
	  case DT_UP:
	    ok = ok && (fprintf(file, " v=" PF_B, DofDelta(dof)) > 0);
	  break;
	  case DT_F:
	    ok = ok && (fprintf(file, " f=" PF_B, DofDelta(dof)) > 0);
	  break;
	  default:
	    Error((TXT("FileWriteBound: unknown DOF type: %d"), DofType(dof)));
	  break;
	}
      NodeDofNEXT
      ok = ok && (fprintf(file, "\n") > 0);
    }
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d bound. cond. written (%s)."), count, name));

  if (ok)
    return count;
  else
    return -1;
}

#if	(DIM==2)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteBGeom	- Geometrie-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Geometrien			     *
 *									     *
 * Revisions  : 18-06-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteBGeom(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  PBoundaryPart part;
  TIndex	i, j;

  /*___ Ist die Geometrie vorhanden? ________________________________________*/

  if (boundary_ == NULL)
  {
    Error((TXT("geometry description is missing")));
    return -1;
  }

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Header schreiben ____________________________________________________*/

  count = 1;

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "GEOMETRY\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "DIM\t%d\n", DIM) > 0);

  /*___ Punkte schreiben ____________________________________________________*/

  ok = ok && (fprintf(file, "\n#------------------------------"
			     "------------------------------\n") > 0);
  ok = ok && (fprintf(file, "verts=%d\n", boundary_->verts) > 0);
  for (i=0 ; ok && i<boundary_->verts ; i++)
  {
    ok = (fprintf(file, "%d\t" PF_V PF_V "\n",
			i+1, boundary_->vx[i], boundary_->vy[i]) > 0);
  }

  /*___ Randstuecke schreiben _______________________________________________*/

  ok = ok && (fprintf(file, "\n#------------------------------"
			     "------------------------------\n") > 0);
  ok = ok && (fprintf(file, "parts=%d\n", boundary_->parts) > 0);
  for (i=0 ; ok && i<boundary_->parts ; i++)
  {
    part = boundary_->part[i];
    ok = (fprintf(file, "%-2d %-2d %d\t", i+1, part->verts, part->bound) > 0);

    for (j=0 ; ok && j<part->verts ; j++)
      ok = (fprintf(file, PF_I, part->vert[j]+1) > 0);

    ok = ok && (fprintf(file, "\n") > 0);
  }

  /*___ Loecher schreiben ___________________________________________________*/

  ok = ok && (fprintf(file, "\n#------------------------------"
			     "------------------------------\n") > 0);
  ok = ok && (fprintf(file, "holes=%d\n", boundary_->holes) > 0);
  for (i=0 ; ok && i<boundary_->holes ; i++)
  {
    ok = (fprintf(file, "%d\t" PF_V PF_V "\n",
			i+1, boundary_->hx[i], boundary_->hy[i]) > 0);
  }

  /*___ Attribut-Definitionen schreiben _____________________________________*/

  ok = ok && (fprintf(file, "\n#------------------------------"
			     "------------------------------\n") > 0);
  ok = ok && (fprintf(file, "attrs=%d\n", boundary_->attrs) > 0);
  for (i=0 ; ok && i<boundary_->attrs ; i++)
  {
    ok = (fprintf(file, "%d\t%s\t%s\t%d\n",
			i+1,
			shapeDef_[boundary_->as[i]].name,
			physDef_ [boundary_->ap[i]].name,
			boundary_->am[i]+1) > 0);
  }

  /*___ Gebiete schreiben ___________________________________________________*/

  ok = ok && (fprintf(file, "\n#------------------------------"
			     "------------------------------\n") > 0);
  ok = ok && (fprintf(file, "areas=%d\n", boundary_->areas) > 0);
  for (i=0 ; ok && i<boundary_->areas ; i++)
  {
    ok = (fprintf(file, "%d\t" PF_V PF_V "%-2d" PF_V "\n",
			i+1,
			boundary_->ax[i],
			boundary_->ay[i],
			boundary_->aa[i]+1,
			boundary_->ac[i]) > 0);
  }

  ok = ok && (fprintf(file, "\n#------------------------------"
			     "------------------------------\n") > 0);

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d geom. descr. written (%s)."), count, name));

  if (ok)
    return count;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteEdges	- Kanten-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Kanten			     *
 *									     *
 * Revisions  : 18-06-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteEdges(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Header schreiben ____________________________________________________*/

  count = MeshEdges(mesh_);

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "EDGE\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  EdgeEACH(edge)

    /*___ Eckknoten und evtl. Mittelknoten schreiben ________________________*/

    ok = ok && (fprintf(file, PF_I, NodeGlobal(edge->node[0])) > 0);
    ok = ok && (fprintf(file, PF_I, NodeGlobal(edge->node[1])) > 0);

    if (edge->node[2] == 0)
      ok = ok && (fprintf(file, PF_I, 0) > 0);
    else
      ok = ok && (fprintf(file, PF_I, NodeGlobal(edge->node[2])) > 0);

    /*___ Nummer des Randstuecks schreiben __________________________________*/

    ok = ok && (fprintf(file, PF_I "\n", edge->mark) > 0);

  EdgeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d edges        written (%s)."), count, name));

  if (ok)
    return count;
  else
    return -1;
}

#endif	/* DIM==2 */

#if	(DIM==3)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteSurfs	- Oberflaechen-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Flaechen			     *
 *									     *
 * Revisions  : 23-01-98	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteSurfs(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TCount	nodesb;
  char		shape_id[MAX_IDENTIFIER];
  TIndex	i;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Header schreiben ____________________________________________________*/

  nodesb = BoundNodes(ShapeTrans(MeshFirstElem(mesh_)->shape));
  sprintf(shape_id, "PLATE%d", nodesb);

  count  = MeshSurfs(mesh_);

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "SURFACE\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);
  ok = ok && (fprintf(file, "TYPE\t%s\n", shape_id) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  SurfEACH(surf)

    /*___ Eckknoten und evtl. Mittelknoten schreiben ________________________*/

    switch (nodesb)
    {
      case 3:
      case 4:
      case 6:
      case 8:
	for (i=0; i<nodesb; i++)
	  ok = ok && (fprintf(file, PF_I, NodeGlobal(surf->node[i])) > 0);
      break;

      default:
        Error((TXT("only surface types PLATE3/4/6 and 8 supported!")));
        ok = FALSE;
      break;
    }

    /*___ Nummer des Randstuecks schreiben __________________________________*/

    ok = ok && (fprintf(file, PF_I "\n", surf->mark) > 0);

  SurfNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d surfaces     written (%s)."), count, name));

  if (ok)
    return count;
  else
    return -1;
}

#endif	/* DIM==3 */

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteIvars	- VarUse-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Variablen			     *
 *									     *
 * Revisions  : 18-06-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteIvars(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  PElem		elem;
  TVarDefArray	vardef;
  PVarDef	var;
  TIndex	j;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Zahl der benutzten Variablen bestimmen ______________________________*/

  /*
   * N.B.: Hier wird davon ausgegangen, dass im GESAMTEN Netz die gleichen
   *	   internen Variablen benutzt werden, daher wird nur das erste
   *	   Element angeschaut.
   */

  count  = 0;
  elem	 = MeshFirstElem(mesh_);
  vardef = elem->phys->var;

  for (j=0 ; j<ArrayUsed(vardef) ; j++)
  {
    var = &ArrayAt(vardef, j);

    if ((!var->hist && var->index != -1)
     || ( var->hist && var->useit))
    {
      count++;
    }
  }

  /*___ Header schreiben ____________________________________________________*/

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "VARUSE\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  for (j=0 ; j<ArrayUsed(vardef) ; j++)
  {
    var = &ArrayAt(vardef, j);

    if ((!var->hist && var->index != -1)
     || ( var->hist && var->useit))
    {
      fprintf(file, "%s\n", var->name);
    }
  }

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d var. def.    written (%s)."), count, name));

  if (ok)
    return count;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteParam	- Material-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Physiken mit Materialparametern   *
 *									     *
 * Revisions  : 18-06-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteParam(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TBool		new;
  TCount	matsets;
  TCount	mats;
  PValue	mat;
  TIndex	i, j;

  /*___ Voraussetzungen pruefen _____________________________________________*/

  ElemEACH(elem)
    if (elem->phys == NULL || elem->phys->mat == NULL || !elem->phys->init)
    {
      Error((TXT("FileWriteParam: missing material paramteres")));
      return -1;
    }
  ElemNEXT

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Anzahl der beteiligten Physik-Typen bestimmen _______________________*/

  ElemEACH(elem)
    elem->phys->init = FALSE;
  ElemNEXT

  count = 0;
  ElemEACH(elem)
    if (!elem->phys->init)
    {
      elem->phys->init = TRUE;
      count++;
    }
  ElemNEXT

  /*___ Header schreiben ____________________________________________________*/

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "MATERIAL\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  ElemEACH(elem)
    elem->phys->init = FALSE;		/* Merker, ob Physik schon behandelt */
  ElemNEXT

  ElemEACH(elem)
    if (!elem->phys->init)
    {
      elem->phys->init = TRUE;		/* Diese Physik wurde behandelt!     */

      new     = ArraySize(elem->phys->matdef) > 0;

      matsets = elem->phys->matsets;
      mats    = elem->phys->mats;

      ok = ok && (fprintf(file, "\n#=============================="
				 "==============================\n") > 0);
      ok = ok && (fprintf(file, "# Materialparameter fuer %s\n\n",
				elem->phys->name) > 0);
      if (new)
	ok = ok && (fprintf(file, "phys=%s matsets=%d\n",
				  elem->phys->name, matsets) > 0);
      else
	ok = ok && (fprintf(file, "phys=%s matsets=%d mats=%d\n",
				  elem->phys->name, matsets, mats) > 0);
      for (i=0 ; ok && i<matsets ; i++)
      {
	ok  = (fprintf(file, "\n#--- %s, Satz %2d ---\n",
			     elem->phys->name, i+1) > 0);
	if (new)
	  ok = ok && (fprintf(file, "matset   = %d\n\n", i+1) > 0);
	mat = PhysMaterial(elem->phys, i);
	for (j=0 ; ok && j<mats ; j++)
	{
	  if (new)
	    ok = (fprintf(file, "%-8s = %16.9e\t# %s\n",
			  ArrayAt(elem->phys->matdef,j).name,
			  mat[j],
			  ArrayAt(elem->phys->matdef,j).nick) > 0);
	  else
	    ok = (fprintf(file, "%g\n", mat[j]) > 0);
	}
      }
    }
  ElemNEXT

  ok = ok && (fprintf(file, "\n#=============================="
			    "==============================\n") > 0);

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%4dx mat. par.    written (%s)."), count, name));

  if (ok)
    return count;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteProblem- Problem schreiben (6 Dateien)		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *									     *
 * Return     : TCount		- Zahl der Probleme			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteProblem(
char	       *name,
char	       *nick,
TValue		time)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TBool		geom;
  TCount	count;
  char	       *s;
  char		probl_name[MAX_FILENAME];
  TCount	shape = 0;
  char		shape_name[MAX_FILENAME];
  TCount	bgeom = 0;
  char		bgeom_name[MAX_FILENAME];
  TCount	nodes = 0;
  char		nodes_name[MAX_FILENAME];
  TCount	elems = 0;
  char		elems_name[MAX_FILENAME];
  TCount	edges = 0;
  char		edges_name[MAX_FILENAME];
  TCount	surfs = 0;
  char		surfs_name[MAX_FILENAME];
  TCount	bound = 0;
  char		bound_name[MAX_FILENAME];
  TCount	ivars = 0;
  char		ivars_name[MAX_FILENAME];
  TCount	param = 0;
  char		param_name[MAX_FILENAME];
  TCount	elmat = 0;
  char		elmat_name[MAX_FILENAME];

  /*___ Problem-Namen extrahieren ___________________________________________*/

  if ((s = strstr(name, ".descr")) != NULL)
  {
    *s = '\0';
    strcpy(probl_name, name);
    *s = '.';
  }
  else
    strcpy(probl_name, name);

  ok = TRUE;

#if	(DIM==2)
  geom = (boundary_ != NULL);
#endif

  /*___ Ansatz-/Knoten-/Element- und Rand-Dateien schreiben _________________*/

  sprintf(shape_name, "%s.shape", probl_name);
  sprintf(bgeom_name, "%s.geom" , probl_name);
  sprintf(nodes_name, "%s.nodes", probl_name);
  sprintf(elems_name, "%s.elems", probl_name);
  sprintf(edges_name, "%s.edges", probl_name);
  sprintf(surfs_name, "%s.surfs", probl_name);
  sprintf(bound_name, "%s.bound", probl_name);
  sprintf(ivars_name, "%s.ivars", probl_name);
  sprintf(param_name, "%s.param", probl_name);
  sprintf(elmat_name, "%s.elmat", probl_name);

  ok = ok && ((shape = FileWriteShape(shape_name, nick, time)) > 0);

#if	(DIM==2)
  if (geom)
  ok = ok && ((bgeom = FileWriteBGeom(bgeom_name, nick, time)) > 0);
#endif

  ok = ok && ((nodes = FileWriteNodes(nodes_name, nick, time)) > 0);

  ok = ok && ((elems = FileWriteElems(elems_name, nick, time)) > 0);

#if	(DIM==2)
  if (geom)
  ok = ok && ((edges = FileWriteEdges(edges_name, nick, time)) > 0);
#endif

#if	(DIM==3)
  ok = ok && ((surfs = FileWriteSurfs(surfs_name, nick, time)) >= 0);
#endif

  ok = ok && ((bound = FileWriteBound(bound_name, nick, time)) > 0);

  ok = ok && ((elmat = FileWriteElMat(elmat_name, nick, time)) > 0);

  ok = ok && ((ivars = FileWriteIvars(ivars_name, nick, time)) >= 0);

  ok = ok && ((param = FileWriteParam(param_name, nick, time)) > 0);

  if (!ok)
    return -1;

  /*___ Datei oeffnen _______________________________________________________*/

  if (strstr(name, ".descr") == NULL)
    sprintf(probl_name, "%s.descr", name);
  else
    strcpy(probl_name, name);

  if ((file = FileOpenWrite(probl_name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Header und Daten schreiben __________________________________________*/

  count = 1;

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "PROBLEM\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "DIM\t%d\n", DIM) > 0);

#if	(DIM==2)
  if (geom)
  {
    ok = ok && (fprintf(file, "shape=%-5d\tfile=%s\n", shape, shape_name) > 0);
    ok = ok && (fprintf(file, "bgeom=%-5d\tfile=%s\n", bgeom, bgeom_name) > 0);
    ok = ok && (fprintf(file, "nodes=%-5d\tfile=%s\n", nodes, nodes_name) > 0);
    ok = ok && (fprintf(file, "elems=%-5d\tfile=%s\n", elems, elems_name) > 0);
    ok = ok && (fprintf(file, "edges=%-5d\tfile=%s\n", edges, edges_name) > 0);
    ok = ok && (fprintf(file, "ivars=%-5d\tfile=%s\n", ivars, ivars_name) > 0);
    ok = ok && (fprintf(file, "param=%-5d\tfile=%s\n", param, param_name) > 0);
    ok = ok && (fprintf(file, "elmat=%-5d\tfile=%s\n", elmat, elmat_name) > 0);
  }
  else
#endif
  {
    ok = ok && (fprintf(file, "shape=%-5d\tfile=%s\n", shape, shape_name) > 0);
    ok = ok && (fprintf(file, "nodes=%-5d\tfile=%s\n", nodes, nodes_name) > 0);
    ok = ok && (fprintf(file, "elems=%-5d\tfile=%s\n", elems, elems_name) > 0);
    ok = ok && (fprintf(file, "surfs=%-5d\tfile=%s\n", surfs, surfs_name) > 0);
    ok = ok && (fprintf(file, "bound=%-5d\tfile=%s\n", bound, bound_name) > 0);
    ok = ok && (fprintf(file, "ivars=%-5d\tfile=%s\n", ivars, ivars_name) > 0);
    ok = ok && (fprintf(file, "param=%-5d\tfile=%s\n", param, param_name) > 0);
    ok = ok && (fprintf(file, "elmat=%-5d\tfile=%s\n", elmat, elmat_name) > 0);
  }

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  Message((TXT("%5d problems     written (%s)."), count, probl_name));

  if (ok)
    return count;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\ *									     *
 * Name       : FileWriteScaNod - solution scalarnode -> NETGEN		     *
 *									     *
 *---------------------------------------------------------------------------* 
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		dof	  (i  ) - Freiheitsgrad Nr.			     *
 *									     *
 * Return     : TCount		- Zahl der Werte			     *
 *									     *
 * Revisions  : 14-02-2003	- written by Bernd Markert		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteScaNod(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
TIndex		dof)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	number;

  if (append)
  {
    /*___ Bestehende Datei oeffnen __________________________________________*/

    if ((file = FileOpenAppend(name, &pipe)) == NULL)
    {
      Error((TXT("error appending to file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    ok = TRUE;
  }
  else
  {
    /*___ Neue Datei oeffnen ________________________________________________*/

    if ((file = FileOpenWrite(name, &pipe)) == NULL)
    {
      Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    /*___ Header schreiben __________________________________________________*/

    ok = FileWriteStamp(file);
  }

  /*___ Daten schreiben _____________________________________________________*/

  count = MeshNodes(mesh_);

  ok = ok && (fprintf(file, "solution  %s_t= " PF_V " -size=%d  -components=1 \
 -type=nodal  -order=2\n", nick, time, count) > 0);

  number = 1;
  NodeEACH(node)
    /*___ Nummer pruefen ____________________________________________________*/

    if (NodeGlobal(node) != number)
    {
      Warning((TXT("error writing node %d: internal number is %d.\n"),
	       number, NodeGlobal(node)));
    }

    /*___ Wert schreiben ____________________________________________________*/

    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof)) > 0);
    ok = ok && (fprintf(file, "\n") > 0);

    number++;
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\ *									     *
 * Name       : FileWriteVecNod - solution vectornode -> NETGEN		     *
 *									     *
 *---------------------------------------------------------------------------* 									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		dof	  (i  ) - Freiheitsgrad Nr.			     *
 *									     *
 * Return     : TCount		- Zahl der Werte			     *
 *									     *
 * Revisions  : 14-02-2003	- written by Bernd Markert		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteVecNod(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
TIndex		dof1,
TIndex		dof2
#if	(DIM==3)
,TIndex		dof3
#endif
)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	number;

  if (append)
  {
    /*___ Bestehende Datei oeffnen __________________________________________*/

    if ((file = FileOpenAppend(name, &pipe)) == NULL)
    {
      Error((TXT("error appending to file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    ok = TRUE;
  }
  else
  {
    /*___ Neue Datei oeffnen ________________________________________________*/

    if ((file = FileOpenWrite(name, &pipe)) == NULL)
    {
      Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    /*___ Header schreiben __________________________________________________*/

    ok = FileWriteStamp(file);
  }

  /*___ Daten schreiben _____________________________________________________*/

  count = MeshNodes(mesh_);

#if	(DIM==2)
  ok = ok && (fprintf(file, "solution  %s_t=" PF_V " -size=%d  -components=2 \
       -type=nodal  -order=2\n", nick, time, count) > 0); 
#elif	(DIM==3)
  ok = ok && (fprintf(file, "solution  %s_t=" PF_V " -size=%d  -components=3 \
       -type=nodal  -order=2\n", nick, time, count) > 0); 
#endif	/* DIM */

  number = 1;
  NodeEACH(node)
    /*___ Nummer pruefen ____________________________________________________*/

    if (NodeGlobal(node) != number)
    {
      Warning((TXT("error writing node %d: internal number is %d.\n"),
	       number, NodeGlobal(node)));
    }

    /*___ Wert schreiben ____________________________________________________*/

    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof1)) > 0);
    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof2)) > 0);
#if	(DIM==3)
    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof3)) > 0);
#endif

    ok = ok && (fprintf(file, "\n") > 0);

    number++;
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}



/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteScalar - Skalar-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		dof	  (i  ) - Freiheitsgrad Nr.			     *
 *									     *
 * Return     : TCount		- Zahl der Werte			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteScalar(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
TIndex		dof)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	number;

  if (append)
  {
    /*___ Bestehende Datei oeffnen __________________________________________*/

    if ((file = FileOpenAppend(name, &pipe)) == NULL)
    {
      Error((TXT("error appending to file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    ok = TRUE;
  }
  else
  {
    /*___ Neue Datei oeffnen ________________________________________________*/

    if ((file = FileOpenWrite(name, &pipe)) == NULL)
    {
      Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    /*___ Header schreiben __________________________________________________*/

    count = MeshNodes(mesh_);

    ok = FileWriteStamp(file);

    ok = ok && (fprintf(file, "SCALAR\t%d\n", count) > 0);
    ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  }

  /*___ Zeitpunkt schreiben _________________________________________________*/

  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  number = 1;
  NodeEACH(node)
    /*___ Nummer pruefen ____________________________________________________*/

    if (NodeGlobal(node) != number)
    {
      Warning((TXT("error writing node %d: internal number is %d.\n"),
	       number, NodeGlobal(node)));
    }

    /*___ Wert schreiben ____________________________________________________*/

    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof)) > 0);
    ok = ok && (fprintf(file, "\n") > 0);

    number++;
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteVector - Vektor-Datei schreiben		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		dof1	  (i  ) - Freiheitsgrad Nr. fuer 1. Komponente	     *
 *		dof2	  (i  ) - Freiheitsgrad Nr. fuer 2. Komponente	     *
 *		dof3	  (i  ) - Freiheitsgrad Nr. fuer 3. Komponente(DIM=3)*
 *									     *
 * Return     : TCount		- Zahl der Vektoren			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteVector(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
TIndex		dof1,
TIndex		dof2
#if	(DIM==3)
,TIndex		dof3
#endif
)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	number;

  if (append)
  {
    /*___ Bestehende Datei oeffnen __________________________________________*/

    if ((file = FileOpenAppend(name, &pipe)) == NULL)
    {
      Error((TXT("error appending to file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    ok = TRUE;
  }
  else
  {
    /*___ Neue Datei oeffnen ________________________________________________*/

    if ((file = FileOpenWrite(name, &pipe)) == NULL)
    {
      Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    /*___ Header schreiben __________________________________________________*/

    count = MeshNodes(mesh_);

    ok = FileWriteStamp(file);

    ok = ok && (fprintf(file, "VECTOR\t%d\n", count) > 0);
    ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
    ok = ok && (fprintf(file, "DIM\t%d\n", DIM) > 0);
  }

  /*___ Zeitpunkt schreiben _________________________________________________*/

  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  number = 1;
  NodeEACH(node)
    /*___ Nummer pruefen ____________________________________________________*/

    if (NodeGlobal(node) != number)
    {
      Warning((TXT("error writing node %d: internal number is %d.\n"),
	       number, NodeGlobal(node)));
    }

    /*___ Werte schreiben, falls zulaessig __________________________________*/

    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof1)) > 0);
    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof2)) > 0);
#if	(DIM==3)
    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof3)) > 0);
#endif

    ok = ok && (fprintf(file, "\n") > 0);

    number++;
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteScaVar - Skalar-Variable an Gauss-Punkten schreiben *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		varid	  (i  ) - Name der Variablen			     *
 *									     *
 * Return     : TCount		- Zahl der Werte			     *
 *									     *
 * Revisions  : 26-03-1996	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteScaVar(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
char	       *varid)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	number;
  TCount	count;				/* Anzahl Gauss-Punkte	     */
  TIndex	q;				/* Nummer Gauss-Punkt	     */
  char	       *varnick;			/* Erkl.  der Variablen      */
  PVarDef	vardef;				/* Def.   der Variablen      */
  TValue	varval;				/* Wert   der Variablen      */

  TCoord	local;				/* Formfunktionsauswertung   */
  TValue	weight;
  TCoord	global;
  TValue	det;
  TTrans	inv;
  TValue	value[MAX_VALUES];
  TCoord	deriv[MAX_VALUES];

  if (append)
  {
    /*___ Bestehende Datei oeffnen __________________________________________*/

    if ((file = FileOpenAppend(name, &pipe)) == NULL)
    {
      Error((TXT("error appending to file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    ok = TRUE;
  }
  else
  {
    /*___ Neue Datei oeffnen ________________________________________________*/

    if ((file = FileOpenWrite(name, &pipe)) == NULL)
    {
      Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    /*___ Anzahl der Gauss-Knoten bestimmen _________________________________*/

    count = 0;
    ElemEACH(elem)
      count += ElemGaussCount(elem, 0);
    ElemNEXT

    varnick = PhysVarNick(MeshFirstElem(mesh_)->phys->type, varid);
    if (varnick == NULL)
      varnick = "Unbekannte interne Variable";

    /*___ Header schreiben __________________________________________________*/

    ok = FileWriteStamp(file);

    ok = ok && (fprintf(file, "GAUSS\t%d\n", count) > 0);
    ok = ok && (fprintf(file, "NAME\t\"%s (%s: %s)\"\n",
			      nick, varid, varnick) > 0);
    ok = ok && (fprintf(file, "DIM\t%d\n", DIM) > 0);
    ok = ok && (fprintf(file, "TYPE\tSCALAR\n") > 0);
  }

  /*___ Zeitpunkt schreiben _________________________________________________*/

  ok = ok && (fprintf(file, "\nTIME\t" PF_V "\n", time) > 0);

  /*___ Informationszeile schreiben _________________________________________*/

#if	(DIM == 2)
  ok = ok && (fprintf(file, "# EL GP %-12s %-12s VALUE\n",
					"X",  "Y") > 0);
#else	/* DIM == 3 */
  ok = ok && (fprintf(file, "# EL GP %-12s %-12s %-12s VALUE\n",
					"X",  "Y",  "Z") > 0);
#endif

  /*___ Daten schreiben: alle Elemente durchgehen ___________________________*/

  number = 1;
  ElemEACH(elem)

    if (ok)
    {
      /*___ Definition der Variablen holen __________________________________*/

      vardef = PhysVarFromId(elem->phys->type, varid);

      if (vardef == NULL || vardef->index == -1)
      {
	Warning((TXT("unknown int. var. %s in physics %s (el. %d)"),
		 varid, elem->phys->name, ElemNumber(elem)));
	fprintf(file, TXT("# int. var. %s in element %d is unknown\n"),
		      varid, ElemNumber(elem));

	ElemSKIP				/* dieses Element auslassen  */
      }

      /*___ Alle Gauss-Punkte durchgehen ____________________________________*/

      count = ElemGaussCount(elem, 0);
      for (q=0 ; ok && q<count ; q++)
      {
	/*___ Bestimme Wert der Variablen am Gauss-Punkt ____________________*/

	varval = ElemGetVarValue(elem, q, vardef);

	/*___ Auswertung der Geometrie-Transformation: globale Position _____*/

	ElemGaussPoint(elem, 0, q,  local, &weight);
	ShapeTransEval(elem, FALSE, local, global, &det, inv, value, deriv);

	/*___ Ausgabe des Wertes am Gauss-Punkt _____________________________*/

#if	(DIM == 2)
	ok = ok && (fprintf(file, "%4d %2d %12.5E %12.5E " PF_V "\n",
				  ElemNumber(elem), q,
				  global[X], global[Y],
				  varval) > 0);
#else	/* DIM == 3 */
	ok = ok && (fprintf(file, "%4d %2d %12.5E %12.5E %12.5E " PF_V "\n",
				  ElemNumber(elem), q,
				  global[X], global[Y], global[Z],
				  varval) > 0);
#endif
	number++;
      }
    }

  ElemNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteNGSca - Vektor-Datei schreiben 		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		dof	  (i  ) - Freiheitsgrad 1. Komponente	             *
 *									     *
 * Return     : TCount		- Zahl der Vektoren			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 * 	      : 09-01-2003	- revised by Nils Karajan		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteNGSca(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
TIndex		dof
)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	number;

  /*___ Neue Datei oeffnen ________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
  	 fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Header schreiben __________________________________________________*/

  count = MeshNodes(mesh_);

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "solution\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "-size=\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "-components=\t%d\n", DIM) > 0);
//  ok = ok && (fprintf(file, "-type=\t%s\n", element) > 0);  	   /* TERES */

  /*___ Zeitpunkt schreiben _________________________________________________*/

  ok = ok && (fprintf(file, "-time=\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  number = 1;
  NodeEACH(node)
    /*___ Nummer pruefen ____________________________________________________*/

    if (NodeGlobal(node) != number)
    {
      Warning((TXT("error writing node %d: internal number is %d.\n"),
	       number, NodeGlobal(node)));
    }

    /*___ Werte schreiben, falls zulaessig __________________________________*/

    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof)) > 0);

    ok = ok && (fprintf(file, "\n") > 0);

    number++;
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteNGVec - Vektor-Datei schreiben 		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		dof1	  (i  ) - Freiheitsgrad Nr. fuer 1. Komponente	     *
 *		dof2	  (i  ) - Freiheitsgrad Nr. fuer 2. Komponente	     *
 *		dof3	  (i  ) - Freiheitsgrad Nr. fuer 3. Komponente(DIM=3)*
 *									     *
 * Return     : TCount		- Zahl der Vektoren			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 * 	      : 26-02-2002	- revised by Nils Karajan		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteNGVec(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
TIndex		dof1,
TIndex		dof2
#if	(DIM==3)
,TIndex		dof3
#endif
)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	number;

  /*___ Neue Datei oeffnen ________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
  	 fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  /*___ Header schreiben __________________________________________________*/

  count = MeshNodes(mesh_);

  ok = FileWriteStamp(file);

  ok = ok && (fprintf(file, "solution\t\"%s\"\n", nick) > 0);
  ok = ok && (fprintf(file, "-size=\t%d\n", count) > 0);
  ok = ok && (fprintf(file, "-components=\t%d\n", DIM) > 0);
//  ok = ok && (fprintf(file, "-type=\t%s\n", element) > 0);  	   /* TERES */

  /*___ Zeitpunkt schreiben _________________________________________________*/

  ok = ok && (fprintf(file, "-time=\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  number = 1;
  NodeEACH(node)
    /*___ Nummer pruefen ____________________________________________________*/

    if (NodeGlobal(node) != number)
    {
      Warning((TXT("error writing node %d: internal number is %d.\n"),
	       number, NodeGlobal(node)));
    }

    /*___ Werte schreiben, falls zulaessig __________________________________*/

    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof1)) > 0);
    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof2)) > 0);
#if	(DIM==3)
    ok = ok && (fprintf(file, PF_V, NodeGetDofValue(node, dof3)) > 0);
#endif

    ok = ok && (fprintf(file, "\n") > 0);

    number++;
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteIsvSca - Skalar-Datei schreiben		     *
 *				  Ausgabe von internen Var. im Isvas-Format  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		varid  	  (i  ) - Name der internen Variablen		     *
 *									     *
 * Return     : TCount		- Zahl der Werte			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 *		11-09-1998	- revised by Bernd Markert (Int. Var. Isvas) *
 *		04-11-1999	- finally installed by Bernd Markert (+ MA)  *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteIsvSca(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
char           *varid)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	number;
  TIndex        mat;                    /* Material-Index                    */
  
  if (append)
  {
    /*___ Bestehende Datei oeffnen __________________________________________*/

    if ((file = FileOpenAppend(name, &pipe)) == NULL)
    {
      Error((TXT("error appending to file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    ok = TRUE;
  }
  else
  {
    /*___ Neue Datei oeffnen ________________________________________________*/

    if ((file = FileOpenWrite(name, &pipe)) == NULL)
    {
      Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    /*___ Header schreiben __________________________________________________*/

    count = MeshNodes(mesh_);

    ok = FileWriteStamp(file);

    ok = ok && (fprintf(file, "SCALAR\t%d\n", count) > 0);
    ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
  }

  /*___ Zeitpunkt schreiben _________________________________________________*/

  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

  mat = 0;

  number = 1;
  NodeEACH(node)
    /*___ Nummer pruefen ____________________________________________________*/

    if (NodeGlobal(node) != number)
    {
      Warning((TXT("Error writing at node %d: internal number is %d.\n"),
	       number, NodeGlobal(node)));
    }

    /*___ Wert schreiben ____________________________________________________*/
    
    ok  = ok && (fprintf(file, PF_V, NodeCalcVar(node, mat, varid)) > 0);
    ok  = ok && (fprintf(file, "\n") > 0);

    number++;
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteIsvVec - Vektor-Datei schreiben		     *
 *				  Ausgabe von internen Var. im Isvas-Format  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		varid1 	  (i  ) - Name der 1. internen Variablen	     *
 *		varid2 	  (i  ) - Name der 2. internen Variablen	     *
 *		varid3 	  (i  ) - Name der 3. internen Variablen (DIM=3)     *
 *									     *
 * Return     : TCount		- Zahl der Vektoren			     *
 *									     *
 * Revisions  : 10-09-1995	- written by Peter Ellsiepen		     *
 *		11-09-1998	- revised by Bernd Markert (Int. Var. Isvas) *
 *		04-11-1999	- finally installed by Bernd Markert (+ MA)  *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteIsvVec(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
char		*varid1,
char		*varid2
#if	(DIM==3)
,char		*varid3
#endif
)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	count;
  TIndex	number;
  TIndex        mat;                    /* Material-Index                    */

  if (append)
  {
    /*___ Bestehende Datei oeffnen __________________________________________*/

    if ((file = FileOpenAppend(name, &pipe)) == NULL)
    {
      Error((TXT("error appending to file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    ok = TRUE;
  }
  else
  {
    /*___ Neue Datei oeffnen ________________________________________________*/

    if ((file = FileOpenWrite(name, &pipe)) == NULL)
    {
      Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    /*___ Header schreiben __________________________________________________*/

    count = MeshNodes(mesh_);

    ok = FileWriteStamp(file);

    ok = ok && (fprintf(file, "VECTOR\t%d\n", count) > 0);
    ok = ok && (fprintf(file, "NAME\t\"%s\"\n", nick) > 0);
    ok = ok && (fprintf(file, "DIM\t%d\n", DIM) > 0);
  }

  /*___ Zeitpunkt schreiben _________________________________________________*/

  ok = ok && (fprintf(file, "TIME\t" PF_V "\n", time) > 0);

  /*___ Daten schreiben _____________________________________________________*/

#if (DIM==2)
  mat = 0;
#elif (DIM==3)
  mat = -1;   /* HACK */
#endif	/* DIM */
  number = 1;
  NodeEACH(node)
    /*___ Nummer pruefen ____________________________________________________*/

    if (NodeGlobal(node) != number)
    {
      Warning((TXT("Error writing at node %d: internal number is %d.\n"),
	       number, NodeGlobal(node)));
    }

    /*___ Werte schreiben, falls zulaessig __________________________________*/

    ok = ok && (fprintf(file, PF_V, NodeCalcVar(node, mat, varid1)) > 0);
    ok = ok && (fprintf(file, PF_V, NodeCalcVar(node, mat, varid2)) > 0);
#if	(DIM==3)
    ok = ok && (fprintf(file, PF_V, NodeCalcVar(node, mat, varid3)) > 0);
#endif

    ok = ok && (fprintf(file, "\n") > 0);

    number++;
  NodeNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteVecVar - Vektor-Variable an Gauss-Punkten schreiben *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		nick	  (i  ) - Bezeichnung				     *
 *		append	  (i  ) - Daten anhaengen?			     *
 *		time	  (i  ) - Zeitpunkt t				     *
 *		varid1	  (i  ) - Name der ersten Vektorkomponente	     *
 *		varid2	  (i  ) - Name der zweiten Vektorkomponente	     *
 *		varid3	  (i  ) - Name der dritten Vektorkomponente (DIM=3)  *
 *									     *
 * Return     : TCount		- Zahl der Werte			     *
 *									     *
 * Revisions  : 06-08-1996	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteVecVar(
char	       *name,
char	       *nick,
TBool		append,
TValue		time,
char	       *varid1,
char	       *varid2
#if	(DIM==3)
,char	       *varid3
#endif
)
{
  FILE	       *file;
  TBool		pipe;
  TBool		ok;
  TCount	number;
  TCount	count;				/* Anzahl Gauss-Punkte	     */
  TIndex	q;				/* Nummer Gauss-Punkt	     */
  PElem		elem1;				/* Element Nummer 1 im Netz  */
  char	       *varnick1, *varnick2;		/* Erkl.  der Variablen      */
  PVarDef	vardef1 ,  vardef2;		/* Def.   der Variablen      */
  TValue	varval1 ,  varval2;		/* Werte  der Variablen      */
#if	(DIM==3)
  char	       *varnick3;			/* Erkl.  der Variablen (3D) */
  PVarDef	vardef3;			/* Def.   der Variablen (3D) */
  TValue	varval3;			/* Werte  der Variablen (3D) */
#endif

  TCoord	local;				/* Formfunktionsauswertung   */
  TValue	weight;
  TCoord	global;
  TValue	det;
  TTrans	inv;
  TValue	value[MAX_VALUES];
  TCoord	deriv[MAX_VALUES];

  if (append)
  {
    /*___ Bestehende Datei oeffnen __________________________________________*/

    if ((file = FileOpenAppend(name, &pipe)) == NULL)
    {
      Error((TXT("error appending to file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    ok = TRUE;
  }
  else
  {
    /*___ Neue Datei oeffnen ________________________________________________*/

    if ((file = FileOpenWrite(name, &pipe)) == NULL)
    {
      Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
      return -1;
    }

    /*___ Anzahl der Gauss-Knoten bestimmen _________________________________*/

    count = 0;
    ElemEACH(elem)
      count += ElemGaussCount(elem, 0);
    ElemNEXT

    /*___ Variablen-Namen bestimmen _________________________________________*/

    elem1 = MeshFirstElem(mesh_);

    if ((varnick1 = PhysVarNick(elem1->phys->type, varid1)) == NULL)
      varnick1 = "Unbekannte interne Variable";

    if ((varnick2 = PhysVarNick(elem1->phys->type, varid2)) == NULL)
      varnick2 = "Unbekannte interne Variable";

#if (DIM==3)
    if ((varnick3 = PhysVarNick(elem1->phys->type, varid3)) == NULL)
      varnick3 = "Unbekannte interne Variable";
#endif

    /*___ Header schreiben __________________________________________________*/

    ok = FileWriteStamp(file);

    ok = ok && (fprintf(file, "GAUSS\t%d\n", count) > 0);
#if (DIM==2)
    ok = ok && (fprintf(file, "NAME\t\"%s (%s: %s) (%s: %s)\"\n",
			nick,
			varid1, varnick1,
			varid2, varnick2)>0);
#else /* DIM == 3*/
    ok = ok && (fprintf(file, "NAME\t\"%s (%s: %s) (%s: %s) (%s: %s)\"\n",
			nick,
			varid1, varnick1,
			varid2, varnick2,
			varid3, varnick3)>0);
#endif /* DIM */
    ok = ok && (fprintf(file, "DIM\t%d\n", DIM) > 0);
    ok = ok && (fprintf(file, "TYPE\tVECTOR\n") > 0);
  }

  /*___ Zeitpunkt schreiben _________________________________________________*/

  ok = ok && (fprintf(file, "\nTIME\t" PF_V "\n", time) > 0);

  /*___ Informationszeile schreiben _________________________________________*/

#if	(DIM == 2)
  ok = ok && (fprintf(file, "# EL GP %-12s %-12s %-16s %-16s \n",
				     "X",  "Y",
				     "VALUE X", "VALUE Y") > 0);
#else	/* DIM == 3 */
  ok = ok && (fprintf(file, "# EL GP %-12s %-12s %-12s %-16s %-16s %-16s \n",
				     "X",  "Y",  "Z",
				     "VALUE X", "VALUE Y", "VALUE Z") > 0);
#endif

  /*___ Daten schreiben: alle Elemente durchgehen ___________________________*/

  number = 1;
  ElemEACH(elem)

    if (ok)
    {
      /*___ Definition der Variablen holen __________________________________*/

      vardef1 = PhysVarFromId(elem->phys->type, varid1);

      if (vardef1 == NULL || vardef1->index == -1)
      {
	Warning((TXT("unknown int. var. %s in physics %s (el. %d)"),
		 varid1, elem->phys->name, ElemNumber(elem)));
	fprintf(file, TXT("# int. var. %s in element %d is unknown\n"),
		      varid1, ElemNumber(elem));

	ElemSKIP				/* dieses Element auslassen  */
      }

      vardef2 = PhysVarFromId(elem->phys->type, varid2);

      if (vardef2 == NULL || vardef2->index == -1)
      {
	Warning((TXT("unknown int. var. %s in physics %s (el. %d)"),
		 varid2, elem->phys->name, ElemNumber(elem)));
	fprintf(file, TXT("# int. var. %s in element %d is unknown\n"),
		      varid2, ElemNumber(elem));

	ElemSKIP				/* dieses Element auslassen  */
      }

#if (DIM==3)
      vardef3 = PhysVarFromId(elem->phys->type, varid3);

      if (vardef3 == NULL || vardef3->index == -1)
      {
	Warning((TXT("unknown int. var. %s in physics %s (el. %d)"),
		 varid3, elem->phys->name, ElemNumber(elem)));
	fprintf(file, TXT("# int. var. %s in element %d is unknown\n"),
		      varid3, ElemNumber(elem));

	ElemSKIP				/* dieses Element auslassen  */
      }
#endif

      /*___ Alle Gauss-Punkte durchgehen ____________________________________*/

      count = ElemGaussCount(elem, 0);
      for (q=0 ; ok && q<count ; q++)
      {
	/*___ Bestimme Wert der Variablen am Gauss-Punkt ____________________*/

	varval1 = ElemGetVarValue(elem, q, vardef1);	/* erste  Variable   */
	varval2 = ElemGetVarValue(elem, q, vardef2);	/* zweite Variable   */
#if (DIM==3)
	varval3 = ElemGetVarValue(elem, q, vardef3);	/* dritte Variable   */
#endif

	/*___ Auswertung der Geometrie-Transformation: globale Position _____*/

	ElemGaussPoint(elem, 0, q,  local, &weight);
	ShapeTransEval(elem, FALSE, local, global, &det, inv, value, deriv);

	/*___ Ausgabe des Wertes am Gauss-Punkt _____________________________*/

#if	(DIM == 2)
	ok = ok && (fprintf(file, "%4d %2d %12.5E %12.5E " PF_V PF_V "\n",
				  ElemNumber(elem), q,
				  global[X], global[Y],
				  varval1,   varval2) > 0);
#else	/* DIM == 3 */
	ok = ok && (fprintf(file, "%4d %2d %12.5E %12.5E %12.5E"
				  PF_V PF_V PF_V "\n",
				  ElemNumber(elem), q,
				  global[X], global[Y], global[Z],
				  varval1,   varval2,	varval3) > 0);
#endif
	number++;
      }
    }

  ElemNEXT

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return number-1;
  else
    return -1;
}

#if	(DIM==2)

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : FileWriteMesh	- 2D-Netz ausgeben			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Dateiname				     *
 *		id	  (i  ) - Bezeichnung/Bezeichner		     *
 *		format	  (i  ) - Ausgabe-Format			     *
 *									     *
 * Return     : TCount		- Zahl der Punkte			     *
 *									     *
 * Revisions  : 17-06-1996	- written by Peter Ellsiepen		     *
 *		15-09-1997	- P.E.: Erweiterung auf MTV-Format	     *
 *									     *
\*---------------------------------------------------------------------------*/

TCount		FileWriteMesh(
char	       *name,
char	       *id,
TFileFormat	format)
{
  TBool		ok;
  FILE	       *file;
  TBool		pipe;
  TCount	count = 0;
  PEdgeDef	edgeDef;
  TBool		midnode;
  TCount	edges;
  TEdgeLocal   *edge;
  PNode		node1;
  PNode		node2;
  TIndex	e;

  /*___ Datei oeffnen _______________________________________________________*/

  if ((file = FileOpenWrite(name, &pipe)) == NULL)
  {
    Error((TXT("error writing file %s: %s"),
	   fileErrorName_, fileErrorText_[fileErrorCode_]));
    return -1;
  }

  ok = TRUE;

  switch (format)
  {
    /*-----------------------------------------------------------------------*/
    case FF_Gnuplot:	/* GNUPLOT-Ausgabe				     */
    /*-----------------------------------------------------------------------*/

      /*___ Header schreiben ________________________________________________*/

      FileWriteStamp(file);

      fprintf(file, "# PANDAS-Netz \"%s\"\n", id);
      fprintf(file, "# (GNUPLOT-Format)\n#\n");
      fprintf(file, "# 1. Spalte: x-Koordinaten\n");
      fprintf(file, "# 2. Spalte: y-Koordinaten\n");
      fprintf(file, "# Leerzeile: neues Element\n\n");

      /*___ Daten schreiben _________________________________________________*/

      count = 0;
      ElemEACH(elem)
	edgeDef = ShapeTrans(elem->shape)->edge;
	midnode = edgeDef->midnode;
	edges	= edgeDef->edges;
	edge	= edgeDef->edge;
	node2	= NULL;

	for (e=0 ; ok && e<edges ; e++)
	{
	  if (midnode)
	  {
	    node1 = ElemNode(elem, edge[e].node[0]-1);
	    node2 = ElemNode(elem, edge[e].midnode-1);
	    ok = ok && (fprintf(file, PF_G " " PF_G "\n",
				      NodePosX(node1), NodePosY(node1)) > 0);
	    count++;

	    node1 = ElemNode(elem, edge[e].midnode-1);
	    node2 = ElemNode(elem, edge[e].node[1]-1);
	    ok = ok && (fprintf(file, PF_G " " PF_G "\n",
				      NodePosX(node1), NodePosY(node1)) > 0);
	    count++;
	  }
	  else
	  {
	    node1 = ElemNode(elem, edge[e].node[0]-1);
	    node2 = ElemNode(elem, edge[e].node[1]-1);
	    ok = ok && (fprintf(file, PF_G " " PF_G "\n",
				      NodePosX(node1), NodePosY(node1)) > 0);
	    count++;
	  }
	}

	if (node2)
	{
	  ok = ok && (fprintf(file, PF_G " " PF_G "\n",
				    NodePosX(node2), NodePosY(node2)) > 0);
	  ok = ok && (fprintf(file, "\n") > 0);
	  count++;
	}
      ElemNEXT
    break;

    /*-----------------------------------------------------------------------*/
    case FF_Xfig:	/* XFIG-Ausgabe					     */
    /*-----------------------------------------------------------------------*/
    {
      TCoord	min, max;
      TCoord	scale;
      TCoord	shift;
      TIndex	coord[DIM];

      /*___ Header schreiben ________________________________________________*/

      fprintf(file, "#FIG 3.1\n");
      fprintf(file, "Landscape\nCenter\nMetric\n1200 2\n");

      /*___ Minimale und maximale Koordinaten bestimmen _____________________*/

      min[X] = NodePosX(MeshFirstNode(mesh_));
      min[Y] = NodePosY(MeshFirstNode(mesh_));
      max[X] = min[X];
      max[Y] = min[Y];
      NodeEACH(node)
	min[X] = MIN(min[X], NodePosX(node));
	min[Y] = MIN(min[Y], NodePosY(node));
	max[X] = MAX(max[X], NodePosX(node));
	max[Y] = MAX(max[Y], NodePosY(node));
      NodeNEXT

      /*___ Skalierung / Shift auf 5000 ganzzahlige Koordinatenwerte ________*/

      scale[X] = 4999.0 / (max[X] - min[X]);
      scale[Y] = 4999.0 / (max[Y] - min[Y]);
      shift[X] =		  - min[X] ;
      shift[Y] =		  - min[Y] ;

      scale[X] = MIN(scale[X], scale[Y]);
      scale[Y] = scale[X];

      /*___ Daten schreiben _________________________________________________*/

      count = 0;
      EdgeEACH(edge)
	ok = ok && (fprintf(file, "2 1 0 1 -1 7 0 0 -1 0.000 0 0 -1 0 0 %d\n",
				  edge->node[2] == NULL ? 2 : 3) > 0);
	ok = ok && (fprintf(file, "         ") > 0);

	node1 = edge->node[0];
	coord[X] =  500 + (int) ((NodePosX(node1) + shift[X]) * scale[X]);
	coord[Y] = 5499 - (int) ((NodePosY(node1) + shift[Y]) * scale[Y]);
	ok = ok && (fprintf(file, "%4d %4d ", coord[X], coord[Y]) > 0);
	count++;

	if (edge->node[2] != NULL)
	{
	  node1 = edge->node[2];
	  coord[X] =  500 + (int) ((NodePosX(node1) + shift[X]) * scale[X]);
	  coord[Y] = 5499 - (int) ((NodePosY(node1) + shift[Y]) * scale[Y]);
	  ok = ok && (fprintf(file, "%4d %4d ", coord[X], coord[Y]) > 0);
	  count++;
	}

	node1 = edge->node[1];
	coord[X] =  500 + (int) ((NodePosX(node1) + shift[X]) * scale[X]);
	coord[Y] = 5499 - (int) ((NodePosY(node1) + shift[Y]) * scale[Y]);
	ok = ok && (fprintf(file, "%4d %4d\n", coord[X], coord[Y]) > 0);
	count++;
      EdgeNEXT
    }
    break;

    /*-----------------------------------------------------------------------*/
    case FF_MTV:	/* PlotMTV-Ausgabe				     */
    /*-----------------------------------------------------------------------*/
    {
      PVector	vnode = NULL;
      char	title[256];
      PElem	elem;
      PVarDef	vardef;

      /*___ Variablen-/DOF-Werte an den Netz-Knoten berechnen _______________*/

      switch (MeshVarOrDofAtNodes(mesh_, id, &vnode))
      {
	case 1:
	  sprintf(title, "Freiheitsgrad: %s", id);
	break;

	case 2:
	  elem	 = MeshFirstElem(mesh_);
	  vardef = PhysVarFromId(elem->phys->type, id);
	  if (vardef)
	    sprintf(title, "Variable: %s", vardef->nick);
	  else
	    sprintf(title, "Variable: (Unbekannt)");
	break;

	default:
	  sprintf(title, "Variable/DOF: (Unbekannt)");
	  fprintf(file, "# Fehler: Variable/DOF %s existiert nicht\n", id);
	  count = 0;
	  ok	= FALSE;
	break;
      }

      if (vnode != NULL)
      {
	/*___ Header schreiben ______________________________________________*/

	FileWriteStamp(file);

	fprintf(file, "$ DATA = CURVE3D\n\n");
	fprintf(file, "# PANDAS-Netz, %s\n", title);
	fprintf(file, "# (PlotMTV-Format)\n#\n");
	fprintf(file, "# 1. Spalte: Knoten-Koordinate x\n");
	fprintf(file, "# 2. Spalte: Knoten-Koordinate y\n");
	fprintf(file, "# 3. Spalte: Knoten-Wert\n");
	fprintf(file, "# Leerzeile: neues Element\n\n");

	fprintf(file, "%% toplabel = \"Problem: %s\"\n", mesh_->name);
	fprintf(file, "%% subtitle = \"(%s)\"\n", title);
	fprintf(file, "%% zlabel = \"%s\"\n", id);

	/*___ Daten schreiben _______________________________________________*/

	count = 0;
	ElemEACH(elem)
	  edgeDef = ShapeTrans(elem->shape)->edge;
	  midnode = edgeDef->midnode;
	  edges   = edgeDef->edges;
	  edge	  = edgeDef->edge;
	  node2   = NULL;

	  for (e=0 ; ok && e<edges ; e++)
	  {
	    if (midnode)
	    {
	      node1 = ElemNode(elem, edge[e].node[0]-1);
	      node2 = ElemNode(elem, edge[e].midnode-1);
	      ok = ok && (fprintf(file, PF_G " " PF_G " " PF_G "\n",
				  NodePosX(node1), NodePosY(node1),
				  VectorGetVal(vnode, NodeGlobal(node1))) > 0);
	      count++;

	      node1 = ElemNode(elem, edge[e].midnode-1);
	      node2 = ElemNode(elem, edge[e].node[1]-1);
	      ok = ok && (fprintf(file, PF_G " " PF_G " " PF_G "\n",
				  NodePosX(node1), NodePosY(node1),
				  VectorGetVal(vnode, NodeGlobal(node1))) > 0);
	      count++;
	    }
	    else
	    {
	      node1 = ElemNode(elem, edge[e].node[0]-1);
	      node2 = ElemNode(elem, edge[e].node[1]-1);
	      ok = ok && (fprintf(file, PF_G " " PF_G " " PF_G "\n",
				  NodePosX(node1), NodePosY(node1),
				  VectorGetVal(vnode, NodeGlobal(node1))) > 0);
	      count++;
	    }
	  }

	  if (node2)
	  {
	    ok = ok && (fprintf(file, PF_G " " PF_G " " PF_G "\n",
				NodePosX(node2), NodePosY(node2),
				VectorGetVal(vnode, NodeGlobal(node2))) > 0);
	    ok = ok && (fprintf(file, "\n") > 0);
	    count++;
	  }
	ElemNEXT

	/*___ Footer schreiben ______________________________________________*/

	fprintf(file, "\n$ END\n");

	/*___ Knoten-Werte freigeben ________________________________________*/

	VectorFree(vnode);
      }
    }
    break;

    default:
      Warning((TXT("INTERNAL ERROR: unknown output format")));
      count = 0;
    break;
  }

  /*___ Datei schliessen ____________________________________________________*/

  FileClose(file, pipe);

  if (ok)
    return count;
  else
    return -1;
}

#endif	/* DIM==2 */

/*______________________________ End of File ________________________________*/
