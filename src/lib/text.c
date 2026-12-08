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
 *	Module:		Text
 *	Description:	Text handling in PANDAS using GNU gettext
 *
 *	File name:	$RCSfile: text.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/text.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: text.c,v $
 * Revision 4.0  1999/12/22 11:37:07  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/11/08 11:34:28  ellsiepe
 * Suchpfad fuer "locale"-Verzeichnis vorne erweitert um
 *  1.) <Verzeichnis der PANDAS-Quellen>/locale
 *  2.) /home/ls2/pandas/locale
 *
 * Revision 3.3  1999/02/19 16:58:32  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/12/01 19:27:43  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.1  1998/09/13 13:09:48  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
\*---------------------------------------------------------------------------*/

#ifndef lint
static const char	id[] = "@(#) $Id: text.c,v 4.0 1999/12/22 11:37:07 ellsiepe Exp $";			/* for what or ident */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "text.h"

#include <stdlib.h>
#include <stdio.h>			/* C-Bibliotheks-Funktionen	     */
#include <fcntl.h>
#include <unistd.h>

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TextInit	- Initialisierung des Moduls		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 11-09-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		TextInit()
{
  static __thread char	textDomain[MAX_FILENAME] = "";
  char		textPath[][MAX_FILENAME] = {"",		/* wird noch gesetzt */
      					    "locale",
      					    "../locale",
      					    "../../locale",
      					    "../../../locale",
      					    "../../../../locale",
      					    ""};
  char		source[] = __FILE__;			/* Lage der Quellen  */
  char	       *s;
  TBool		found;
  TIndex	i;

  /*___ Basis-Verzeichnis der Quellen bestimmen _____________________________*/

  s = &(source[strlen(source)-1]);
  while (s > source && *s != '/')
    s--;
  if (*s == '/')				/* loeschen ab "/text.c"     */
    s--;
  while (s > source && *s != '/')
    s--;
  if (*s == '/')				/* loeschen ab "/lib"       */
   *s = '\0';

  /*___ Such-Pfad fuer Texte (unter locale/<LANG>/pandas.po) ________________*/

  sprintf(textPath[0], "%s/locale", source);
  //sprintf(textPath[1], "/home/ls2/pandas/locale");

  /*___ locale-Verzeichnis suchen (in allen "textPath"-Pfaden) ______________*/

  found = FALSE;
  for (i=0,s=textPath[i] ; !found && textPath[i][0]!='\0' ; i++,s=textPath[i])
  {
    sprintf(textDomain, "%s", s);
#ifdef	EBUG
    fprintf(stderr,
	    "MSG(%12.12s:%4d) TextInit: checking %s\n",
	    "text.c", __LINE__, textDomain);
#endif	/* EBUG */
    found = (access(textDomain, X_OK | R_OK) == 0);
  }

  if (!found)
  {
    fprintf(stderr,
	    "FAT(%12.12s:%4d) TextInit: no valid text domain found\n",
	    "text.c", __LINE__);
    exit(1);
  }
#ifdef	EBUG
  else
  {
    fprintf(stderr,
	    "MSG(%12.12s:%4d) TextInit: binding  %s\n",
	    "text.c", __LINE__, textDomain);
  }
#endif	/* EBUG */

  /*___ GNU gettext initialisieren __________________________________________*/

  //setlocale(LC_ALL, "");
  setlocale(LC_NUMERIC, "C"); // dezimal trenner ist "." nicht ",", export LC_NUMERIC=C ueberfluessig 
  bindtextdomain("pandas", textDomain);
  textdomain("pandas");
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TextDone	- Schliessen des Moduls			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 11-09-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		TextDone()
{
}

/*______________________________ End of File ________________________________*/
