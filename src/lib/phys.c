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
 *	Module:		Physics
 *	Description:	Physics related functions
 *
 *	File name:	$RCSfile: phys.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/phys.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: phys.c,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.11  1999/02/19 16:58:28  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.10  1999/02/04 10:32:28  ellsiepe
 * Neue Funktion PhysTangent fuer zeitdiskrete Tangente auf Elementebene
 *
 * Revision 3.9  1998/12/02 13:02:37  ellsiepe
 * - Vereinheitlichung von Kommando-Namen, z.T. Neuzuordnung
 * - Kommandos "quit" und "exit" funktionieren in jedem Untermenue
 * - Neues Untermenue PANDAS/PHYS> fuer Kommandos in Physik-Modulen
 *
 * Revision 3.8  1998/12/01 19:27:40  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.7  1998/09/13 13:14:12  ellsiepe
 * Text-Internationalisierung mit Hilfe von GNU gettext
 * --> Verwenden von TXT("...") bei allen uebersetzbaren Texten!
 *
 * Revision 3.6  1998/06/30 10:27:43  ellsiepe
 * Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
 *
 * Revision 3.5  1998/06/04 15:12:44  ellsiepe
 * Neue Funktionen PhysMatXXX zur Verwaltung von Materialparametern ueber Namen
 * Neue Funktion PhysEstDef zur Definition von Variablen zur Fehlerschaetzung
 *
 * Revision 3.4  1998/03/09 15:47:09  ellsiepe
 * Bug in numerischer Tangente: Update aktuelle Konfiguration (geom. nichtlin.)
 *
 * Revision 3.3  1998/02/17 08:37:55  ellsiepe
 * Bugs in numerischer Tangente:
 * - Gestoertes Residuum f_eps muss vorher auf 0 gesetzt werden
 * - Nach Auswertung ein Residuumsaufruf fuer korrekte History-Variablen
 *
 * Revision 3.2  1998/02/16 13:06:20  ellsiepe
 * Numerische Tangente wieder allgemein verfuegbar (Macros numtan/numeps)
 *
 * Revision 3.1  1997/10/06 16:16:09  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.2  1997/09/03 16:34:07  ellsiepe
 * Verwendung von MemENTER/MemLEAVE mit MEM_Element um Aufrufe Physik-Funktionen
 * Funktion PhysDefine2 entfaellt; PhysDefine angepasst an aktuelle Struktur
 *
 * Revision 3.0.2.1  1997/09/03 15:30:12  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Elementmethode FCleanup zum Freigeben von Speicher im Element
 *
 * Revision 3.0  1997/08/27 16:51:43  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.5  1997/08/27  16:49:28  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.4  1997/08/14  08:01:49  ellsiepe
 * Neue Methode FPhysRowRHS und Funktion PhysRowRHS fuer Rosenbrock (ROW)
 *
 * Revision 2.3  1997/06/23  17:09:49  ellsiepe
 * Verwendung von ZERO statt 0.0
 *
 * Revision 2.2  1997/06/19 11:37:56  ellsiepe
 * Materialparameter werden jetzt global eingelesen
 * ==> Methode FReadParams ersetzt durch FInitialize
 *
 * Revision 2.1  1997/06/15  16:44:03  ellsiepe
 * Korrekturen aufgrund von GCC-Warnungen
 *
 * Revision 2.0  1997/04/09 11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.14  1997/04/01  15:11:30	ellsiepe
 * Physik-Flags (PF_...) umbenannt in InfoFlags (IF_...)
 *
 * Revision 1.13  1997/01/20  11:51:26	ellsiepe
 * Vereinheitlichung von History- und internen Variablen
 * Neue Funktion PhysDefine2 fuer komplettes Residuum/Tangenten
 * Speicherung von mehreren Saetzen Materialparametern je Physik
 * Neue Funktion PhysMatAlloc zur Speicherallokierung der Mat.p.
 *
 * Revision 1.12  1996/11/25  20:27:21	ellsiepe
 * Neue Funktionen PhysSave/PhysLoad fuer Status
 * Markierung von History-Variablen fuer die Ausgabe (useit)
 *
 * Revision 1.11  1996/11/06  15:22:48	ellsiepe
 * Ersatz der Mathe-Funktionen durch Makros (z.B. FABS statt fabs)
 * Typecasts bei enum/int Typmischung
 *
 * Revision 1.10  1996/08/30  07:29:45	ellsiepe
 * Kommentare verbessert (fuer c2man)
 *
 * Revision 1.9  1996/07/30  21:04:24  ellsiepe
 * Kommentare / TABs
 * Neues Konzept fuer interne Variablen: jetzt je Physik-Definition
 * Ersatz von "flags" durch "info" in allen Physik-Funktionen
 *
 * Revision 1.8  1996/05/10  13:25:40  ellsiepe
 * Numerische Tangente: Auch Spalten mit Verschiebungsvorgaben berechnen!
 *
 * Revision 1.7  1996/05/06  18:02:03  ellsiepe
 * Bestimmung relatives Epsilon bei numerischer Tangente geaendert:
 * Wenn u_j sehr klein ist, wird direkt die Vorgabe numeps verwendet
 *
 * Revision 1.6  1996/04/01  16:35:55  ellsiepe
 * Massentangente muss in den Teil der analytischen Tangente (PhysTangentU)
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
static	const char	id[] = "@(#) $Id: phys.c,v 4.0 1999/12/22 11:37:06 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "phys.h"				/* prototyping		     */
#include "fem.h"				/* actconf_		     */
#include "files.h"
#include "macro.h"
#include "text.h"
#include "daesolve.h"

//#define USE_GRAF

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

__thread TPhysDef	physDef_[PT_Max];
__thread TCount		physCount_;

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/
#ifdef NEVER
static	__thread TBool	numTangent = FALSE;		/* Numerische Tangente?      */
static	__thread TValue	numEpsilon = SQRT(MACHEPS);		/* Differenzenquotient	     */
#endif

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysInit	- Initialisiere alle Physik-Definitionen     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 01-05-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		PhysInit(void)
{
  TPhysType	type;

  /*___ Physik-Funktionen initialisieren ____________________________________*/

  for (type=PT_None; type<PT_Max; type++)
  {
    MemSet(&physDef_[type], 0, sizeof(TPhysDef));

    strncpy(physDef_[type].name, "NONE", sizeof(physDef_[type].name));
    physDef_[type].type		= type;
    physDef_[type].init		= FALSE;
    physDef_[type].old		= FALSE;
    physDef_[type].initialize	= NULL;
    physDef_[type].massMatrix	= NULL;
    physDef_[type].stiffVector	= NULL;
    physDef_[type].forceVector	= NULL;
    physDef_[type].massTangent	= NULL;
    physDef_[type].dampTangent = NULL;
    physDef_[type].stiffTangent = NULL;
  }

  physCount_ = 0;

  /*___ Macros definieren ___________________________________________________*/

  MacroSetMode	(MM_Newton);

  MacroDefBool	("numtan",
		 TXT("Compute tangent (Jacobian) numerically"),
		 //FALSE, numTangent);
         FALSE, &mainDaeData_.newton.numtan);

  MacroDefDouble("numeps",
		 TXT("Relative stepsize in numerical differentiation"),
		 FALSE, &mainDaeData_.newton.numtaneps);

  MacroSetMode	(MM_Default);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysDone	- Modul schliessen			     *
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

void		PhysDone(void)
{
  TPhysType	type;
  PPhysDef	phys;
  TIndex	v;

  for (type=PT_None; type<PT_Max; type++)
  {
    phys = &physDef_[type];

    /*___ Definitionen von Fehlerschaetzungs-Variablen freigeben ____________*/

    ArrayEACH(phys->est, TEstDef, est)
      for (v=0 ; v<est->vars ; v++)
	Free(est->varid[v]);
      Free(est->varid);
    ArrayNEXT

    ArrayFree(phys->est);

    /*___ Definitionen int. Var. und Materialparameter freigeben ____________*/

    ArrayFree(phys->var);
    ArrayFree(phys->matdef);
    Free     (phys->mat);

    /*___ Physik evtl. aufraeumen ___________________________________________*/

    if (phys->init && phys->cleanup)
      phys->cleanup();
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysDefine	- Definiere eine Physik-Definition	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : name	  (i  ) - Bezeichner				     *
 *		mats	  (i  ) - Zahl der Material-Parameter		     *
 *		ivars	  (i  ) - Zahl der internen Variablen		     *
 *		hists	  (i  ) - Zahl der  History-Variablen		     *
 *		xxxx	  (i  ) - Zeiger auf entsprechende Teilfunktionen    *
 *									     *
 * Return     : TPhysType	- Identifikation des Physik-Typs	     *
 *									     *
 * Revisions  : 01-05-95	- written by Peter Ellsiepen		     *
 *		30-12-96	- P.E.: Vereinheitlichung interne/History-V.            *
 *		18-06-97	- P.E.: Materialparameter global einlesen               *
 *		03-09-97	- P.E.: Umstellung auf Residuum/Tangenten               *
 *		19-06-13	- M.S.: Zeiger auf "echte" Massenmatrix als Argument    *
 *                                                                          *
\*--------------------------------------------------------------------------*/
#ifdef NEVER // durch neue Version ersetzt
TPhysType	PhysDefine(
char	       *name,
TCount		mats,
TCount		ivars,
TCount		hists,
FInitialize	initialize,
FCleanup	cleanup,
FPhysResid	residual,
FPhysTangU	tangentU,
FPhysTangUP	tangentUP)
{
  TPhysType	type;

  if (physCount_ == (int)PT_Max - 1)
    Fatal((TXT("Max. number of physics definitions is %d!"), (int)PT_Max - 1));
  else
  {
    physCount_++;
    type = (TPhysType)physCount_;
    strncpy(physDef_[type].name, name, sizeof(physDef_[type].name));
    physDef_[type].type		= type;
    physDef_[type].init		= FALSE;

    physDef_[type].matsets	= 0;
    physDef_[type].mats		= mats;
    physDef_[type].mat		= NULL;

    physDef_[type].ivars	= 0;
    physDef_[type].hists	= 0;
    if (ivars+hists > 0)
      ArrayNew(physDef_[type].var, TVarDef, ivars+hists);

    physDef_[type].est.size	= 0;
    physDef_[type].est.used	= 0;
    physDef_[type].est.data	= NULL;

    physDef_[type].initialize	= initialize;
    physDef_[type].cleanup	= cleanup;

    physDef_[type].residual	= residual;
    physDef_[type].tangentU	= tangentU;
    physDef_[type].tangentUP	= tangentUP;

    physDef_[type].rowrhs	= PhysRowRHS;

    if (residual  == PhysResidual
     || tangentU  == PhysTangentU
     || tangentUP == PhysTangentUP)
    {
      AssertFatal((   residual	== PhysResidual
		   && tangentU	== PhysTangentU
		   && tangentUP == PhysTangentUP),
		  (TXT("Physics %-8s: inconsistent element functions"), name));

      physDef_[type].old = TRUE;
      Message((TXT("Physics %-8s: Using old element evaluation!!!"), name));
    }
    else
      Message((TXT("Physics %-8s: Using new element evaluation"), name));
  }

  return(type);
}
#endif

TPhysType   PhysDefine(
char           *name,
TCount          mats,
TCount          ivars,
TCount          hists,
FInitialize     initialize,
FCleanup        cleanup,
FPhysResid      residual,
FPhysTangU      tangentU,
FPhysTangUP     tangentUP,
FPhysTangUPP    tangentUPP)
{
  TPhysType	type;

  if (physCount_ == (int)PT_Max - 1)
    Fatal((TXT("Max. number of physics definitions is %d!"), (int)PT_Max - 1));
  else
  {
    physCount_++;
    type = (TPhysType)physCount_;
    strncpy(physDef_[type].name, name, sizeof(physDef_[type].name));
    physDef_[type].type		= type;
    physDef_[type].init		= FALSE;

    physDef_[type].matsets	= 0;
    physDef_[type].mats		= mats;
    physDef_[type].mat		= NULL;

    physDef_[type].ivars	= 0;
    physDef_[type].hists	= 0;
    if (ivars+hists > 0)
      ArrayNew(physDef_[type].var, TVarDef, ivars+hists);

    physDef_[type].est.size	= 0;
    physDef_[type].est.used	= 0;
    physDef_[type].est.data	= NULL;

    physDef_[type].initialize	= initialize;
    physDef_[type].cleanup	= cleanup;

    physDef_[type].residual	= residual;
    physDef_[type].tangentU	= tangentU;
    physDef_[type].tangentUP    = tangentUP;
    physDef_[type].tangentUPP   = tangentUPP;
    
    physDef_[type].rowrhs	= PhysRowRHS;

    if (residual  == PhysResidual
     || tangentU  == PhysTangentU
     || tangentUP == PhysTangentUP
     || tangentUPP == PhysTangentUPP)
    {
      AssertFatal((   residual	== PhysResidual
		   && tangentU	== PhysTangentU
		   && tangentUP == PhysTangentUP
           && tangentUPP == PhysTangentUPP),
		  (TXT("Physics %-8s: inconsistent element functions"), name));

      physDef_[type].old = TRUE;
      Message((TXT("Physics %-8s: Using old element evaluation!!!"), name));
    }
    else
      Message((TXT("Physics %-8s: Using new element evaluation"), name));
  }

  return(type);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysTypeFromId	- Suche Physik-Typ anhand von String	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : id	  (i  ) - String mit Id				     *
 *									     *
 * Return     : TPhysType	- Physik-Typ				     *
 *									     *
 * Revisions  : 26-06-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TPhysType	PhysTypeFromId(
char	       *id)
{
  TPhysType	type;

  if (id == NULL)				/* 'id' muss definiert sein! */
    return(PT_None);

  for (type=(TPhysType)(PT_None+1) ; type<PT_Max ; type++)
    if (strcasecmp(id, physDef_[(int)type].name) == 0)
      return(type);

  return(PT_None);				/* 'id' nicht gefunden!      */
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysMatFromId	- Definition eines Materialparam. erfragen   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname des Materialparameters *
 *									     *
 * Return     : PMatDef		- Definition des Materialparameters	     *
 *									     *
 * Revisions  : 03-06-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PMatDef		PhysMatFromId(
TPhysType	type,
char	       *name)
{
  PMatDef	mat = NULL;

  ArrayUSED(physDef_[type].matdef, TMatDef, matdef)
    if (strcasecmp(matdef->name, name) == 0)
    {
      mat = matdef;
      break;
    }
  ArrayNEXT

  return mat;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysMatIndex	- Index eines Materialparameters erfragen    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname des Materialparameters *
 *									     *
 * Return     : TIndex		- Index des Mat.par. (-1 = nicht gefunden)   *
 *									     *
 * Revisions  : 03-06-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		PhysMatIndex(
TPhysType	type,
char	       *name)
{
  PMatDef	mat;

  if ((mat = PhysMatFromId(type, name)) != NULL)
    return mat->index;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysMatNick	- Erklaerung eines Materialparam. erfragen   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname des Materialparameters *
 *									     *
 * Return     : char *		- Erklaerung des Mat.par.		     *
 *									     *
 * Revisions  : 03-06-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

char	       *PhysMatNick(
TPhysType	type,
char	       *name)
{
  PMatDef	mat;

  if ((mat = PhysMatFromId(type, name)) != NULL)
    return mat->nick;
  else
    return NULL;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysMatDef	- Definiere einen Materialparameter	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname des Materialparameters *
 *		nick	  (i  ) - String mit Erklaerung			     *
 *									     *
 * Return     : TIndex		- Index des Materialparameters		     *
 *									     *
 * Revisions  : 03-06-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		PhysMatDef(
TPhysType	type,
char	       *name,
char	       *nick)
{
  TIndex	index = -1;
  PPhysDef	phys;
  PMatDef	mat;
  TMatDef	new;

  phys = &physDef_[type];

  if ((mat = PhysMatFromId(type, name)) != NULL)
  {
    Warning((TXT("Physics %-8s: material parameter %-5s already defined"),
	     phys->name, mat->name));
  }
  else
  {
    if (ArrayUsed(phys->matdef) == ArraySize(phys->matdef))
      ArrayResize(phys->matdef, TMatDef, ArraySize(phys->matdef) + 1);

    strncpy(new.name, name, sizeof(new.name));
    strncpy(new.nick, nick, sizeof(new.nick));
    index = new.index = ArrayUsed(phys->matdef);

    ArrayAdd(phys->matdef, new);

    phys->mats = ArrayUsed(phys->matdef);
  }

  return index;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysMatAlloc	- Allokiere Feld fuer Materialparameter      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		matsets   (i  ) - Anzahl Materialparameter-Saetze	     *
 *		mats	  (i  ) - Anzahl Materialparameter je Satz	     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 18-01-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		PhysMatAlloc(
TPhysType	type,
TCount		matsets,
TCount		mats)
{
  PPhysDef	phys;

  phys = &physDef_[type];

  phys->matsets = matsets;
  phys->mats	= mats;
  Allocate(phys->mat, TValue, mats*matsets);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysVarDef	- Definiere eine interne Variable	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname der Variablen	     *
 *		nick	  (i  ) - String mit Erklaerung			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 30-07-96	- written by Peter Ellsiepen		     *
 *		30-12-96	- P.E.: Vereinheitlichung interne/History-V. *
 *									     *
\*---------------------------------------------------------------------------*/

void		PhysVarDef(
TPhysType	type,
char	       *name,
char	       *nick)
{
  PVarDef	var;
  TVarDef	new;

  if ((var = PhysVarFromId(type, name)) != NULL)
  {
    if (var->hist)
      Warning((TXT("Physics %-8s: history variable %-5s already defined"),
	       physDef_[type].name, var->name));
    else
      Warning((TXT("Physics %-8s: element variable %-5s already defined"),
	       physDef_[type].name, var->name));
  }
  else
  {
    strncpy(new.name, name, sizeof(new.name));
    strncpy(new.nick, nick, sizeof(new.nick));
    new.hist  = FALSE;
    new.index = -1;
    new.useit = FALSE;
    new.scale = 1.0;
    ArrayAdd(physDef_[type].var, new);
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysHistDef	- Definiere eine History-Variable	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname der Variablen	     *
 *		nick	  (i  ) - String mit Erklaerung			     *
 *									     *
 * Return     : TIndex		- Index der History-Variablen		     *
 *									     *
 * Revisions  : 30-07-96	- written by Peter Ellsiepen		     *
 *		30-12-96	- P.E.: Vereinheitlichung interne/History-V. *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		PhysHistDef(
TPhysType	type,
char	       *name,
char	       *nick)
{
  TIndex	index = -1;
  PVarDef	var;
  TVarDef	new;

  if ((var = PhysVarFromId(type, name)) != NULL)
  {
    if (var->hist)
      Warning((TXT("Physics %-8s: history variable %-5s already defined"),
	       physDef_[type].name, var->name));
    else
      Warning((TXT("Physics %-8s: element variable %-5s already defined"),
	       physDef_[type].name, var->name));
  }
  else
  {
    strncpy(new.name, name, sizeof(new.name));
    strncpy(new.nick, nick, sizeof(new.nick));
    new.hist  = TRUE;
    new.index = physDef_[type].hists++;
    new.useit = FALSE;
    new.scale = 1.0;
    ArrayAdd(physDef_[type].var, new);
    index = new.index;
  }

  return index;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysEstDef	- Definiere einen Variablen-Satz fuer die    *
 *				  Fehlerschaetzung mit SPR		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		vars	  (i  ) - Anzahl der Variablen			     *
 *		varid	  (i  ) - Namen  der Variablen			     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 17-05-98	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		PhysEstDef(
TPhysType	type,
TCount		vars,
char	       *varid[])
{
  TCount	size;
  TCount	len, len_all;
  TEstDef	est;
  TIndex	v;
  PVarDef	var;
  char	       *msg, *s;

  /*___ Alle Variablen eintragen und Indizes vergeben _______________________*/

  len_all  = 0;
  size	   = ArraySize(physDef_[type].est);
  est.vars = vars;
  AllocNew(est.varid, char *, vars);
  for (v=0 ; v<vars ; v++)
  {
    len = strlen(varid[v]);
    if ((var = PhysVarFromId(type, varid[v])) == NULL)
    {
      Error((TXT("Physics %-8s: element variable %-5s is undefined"),
	     physDef_[type].name, varid[v]));
      est.varid[v] = NULL;
    }
    else
    {
      AllocNew(est.varid[v], char, len + 1);
      strcpy  (est.varid[v], varid[v]);

      if (!var->hist && var->index == -1)
	var->index = physDef_[type].ivars++;
    }
    len_all += len;
  }

  /*___ Neuen Satz Fehlerschaetzer-Variablen eintragen ______________________*/

  ArrayResize(physDef_[type].est, TEstDef, size+1);
  ArrayAdd   (physDef_[type].est, est);

  /*___ Eintragung melden ___________________________________________________*/

  AllocNew(msg, char, len_all + 2*vars);
  s = msg;
  for (v=0 ; v<est.vars-1 ; v++)
    s += sprintf(s, "%s, ", est.varid[v]);
  s += sprintf(s, "%s", est.varid[est.vars-1]);
  Message((TXT("Error ind. no. %d: %s"), size+1, msg));
  Free(msg);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysVarFromId	- Definition einer int. Variablen erfragen   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname der Variablen	     *
 *									     *
 * Return     : PVarDef		- Definition der Variablen		     *
 *									     *
 * Revisions  : 30-07-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

PVarDef		PhysVarFromId(
TPhysType	type,
char	       *name)
{
  PVarDef	var  = NULL;

  ArrayUSED(physDef_[type].var, TVarDef, vardef)
    if (strcasecmp(vardef->name, name) == 0)
    {
      var = vardef;
      break;
    }
  ArrayNEXT

  return var;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysVarIndex	- Index einer int. Variablen erfragen	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname der Variablen	     *
 *									     *
 * Return     : TIndex		- Index der Variablen (-1 = nicht gefunden)  *
 *									     *
 * Revisions  : 30-07-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TIndex		PhysVarIndex(
TPhysType	type,
char	       *name)
{
  PVarDef	var;

  if ((var = PhysVarFromId(type, name)) != NULL)
    return var->index;
  else
    return -1;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysVarNick	- Erklaerung einer int. Variablen erfragen   *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname der Variablen	     *
 *									     *
 * Return     : char *		- Erklaerung der Variablen		     *
 *									     *
 * Revisions  : 30-07-96	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

char	       *PhysVarNick(
TPhysType	type,
char	       *name)
{
  PVarDef	var;

  if ((var = PhysVarFromId(type, name)) != NULL)
    return var->nick;
  else
    return NULL;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysVarUse	- Benutzung interne Variable		     *
 *				       oder History-Variable markieren	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : type	  (i  ) - Physik-Typ				     *
 *		name	  (i  ) - String mit Kurzname der Variablen	     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 30-07-96	- written by Peter Ellsiepen		     *
 *		20-11-96	- P.E.: Benutzung von Hist.-Var. (useit)     *
 *		30-12-96	- P.E.: Vereinheitlichung interne/History-V. *
 *									     *
\*---------------------------------------------------------------------------*/

void		PhysVarUse(
TPhysType	type,
char	       *name)
{
  PVarDef	var;

  if ((var = PhysVarFromId(type, name)) != NULL)
  {
    if (!var->hist && var->index == -1)
    {
      var->index = physDef_[type].ivars++;
      Message((TXT("Physics %-8s: index of element variable %-5s: %d"),
      physDef_[type].name, var->name, var->index));
    }

    if (!var->useit)
    {
      var->useit = TRUE;
      if (!var->hist)
        Message((TXT("Physics %-8s: output:  element variable %-5s (%d)"),
            physDef_[type].name, var->name, var->index));
      else
        Message((TXT("Physics %-8s: output:  history variable %-5s"),
            physDef_[type].name, var->name));
    }
  }
  else
  {
    Error((TXT("Physics %-8s: element variable %-5s is undefined"),
	   physDef_[type].name, name));
  }
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysOldResid	- Bestimme Residuum auf Element-Ebene	     *
 *				  F(t,u,up) = M(t,u)up + K(t,u) - f(t)	     *
 *				  (alte Version, nur fuer Kompatibilitaet!)  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		res	  (i/o) - Vektor mit Residuum			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 01-05-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysOldResid(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PVector        *res)
{
  TBool		ok   = TRUE;
  PMatrix	mass = NULL;
  PPhysDef	phys;
  TCount	dofs;

  Assert((elem != NULL && elem->phys != NULL),
	 (TXT("element must be defined")));

  /*___ Ergebnis loeschen ___________________________________________________*/

  phys = elem->phys;				/* Zeiger auf Physik-Def.    */
  dofs = ElemDofs(elem);			/* Anzahl der Freiheitsgrade */

  if (! (info->flags & IF_NoClear))
    VectorZero(*res);

  /*___ Physik evtl. initialisieren _________________________________________*/

  if (!phys->init && phys->initialize)
    ok = phys->init = phys->initialize(elem);

  /*___ Massenmatrix M(t,u) auswerten und Term M(t,u).up ausrechnen _________*/

  if (phys->massMatrix)
  {
    mass = MatrixNew(MT_Dense, dofs, dofs);
    MatrixZero(mass);
    if ((ok = ok && phys->massMatrix(elem, info, t, u, &mass)))
      MatrixMltV(mass, up, *res);
    MatrixFree(mass);
  }

  /*___ Steifigkeitsvektor K(t,u) auswerten und dazu addieren _______________*/

  if (phys->stiffVector)
    ok = ok && phys->stiffVector(elem, info, t, u, res);

  /*___ Kraftvektor f(t) auswerten und dazu addieren ________________________*/

  if (phys->forceVector)
    ok = ok && phys->forceVector(elem, info, t, res);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysOldTangU	- Bestimme Tangente auf Element-Ebene	     *
 *				  dF/du(t,u,up) = dM/du.up + dK/du	     *
 *				  (alte Version, nur fuer Kompatibilitaet!)  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		upp	  (i  ) - Vektor der 2. Ableitungen		     *
 *		tan	  (i/o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 01-05-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysOldTangU(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PMatrix        *tan)
{
  TBool		ok = TRUE;
  PPhysDef	phys;
  TBool     numTangent = mainDaeData_.newton.numtan;
  TValue    numEpsilon = mainDaeData_.newton.numtaneps;

  Assert((elem != NULL && elem->phys != NULL),
	 (TXT("element must be defined")));

  /*___ Ergebnis loeschen ___________________________________________________*/

  phys = elem->phys;				/* Zeiger auf Physik-Def.    */

  if (! (info->flags & IF_NoClear))
    MatrixZero(*tan);

  /*___ Physik evtl. initialisieren _________________________________________*/

  if (!phys->init && phys->initialize)
    ok = phys->init = phys->initialize(elem);

  /*=========================================================================*\
   * 1. Fall: Analytische Gesamttangente dF/du				     *
  \*=========================================================================*/

  if (!numTangent)
  {
    /*___ Steifigkeitstangente dK/du auswerten ______________________________*/

    if (phys->stiffTangent)
      ok = ok && phys->stiffTangent(elem, info, t, u, tan);

    /*___ Massentangente dM/du.up auswerten und dazu addieren _______________*/

    if (phys->massTangent)
      ok = ok && phys->massTangent(elem, info, t, u, up, tan);
  }

  /*=========================================================================*\
   * 2. Fall: Numerische Gesamttangente dF/du				     *
  \*=========================================================================*/

  else
  {
    PVector	f     = VectorNew(ElemDofs(elem));
    PVector	f_eps = VectorNew(ElemDofs(elem));
    TIndex	i, j;
    TValue	old_uj, Kij;
    TValue	macheps, eps, epsinv;

    /*___ Ueberpruefe numEpsilon ____________________________________________*/

    macheps = SQRT(MACHEPS);

    if (numEpsilon < macheps)
    {
      Warning((TXT("Value of 'numeps' (=%g) is too small, using sqrt(MACHEPS)=%g)"), numEpsilon, macheps));
      numEpsilon = macheps;
    }

    /*___ Werte Funktion f(u) aus ___________________________________________*/

    ok = ok && PhysOldResid(elem, info, t, u, up, upp, &f);

    j = 1;
    ElemDofEACH(elem, d_j)

      /*___ Merke altes u_j _______________________________________________*/

      old_uj = VectorGetVal(u, j);

      /*___ Berechne relatives Epsilon ____________________________________*/

      if (FABS(old_uj) < macheps)
	eps  = numEpsilon;
      else
	eps  = MAX(macheps, old_uj * numEpsilon);

      epsinv = 1.0 / eps;

      /*___ Addiere relatives Epsilon auf die Komponente u_j ______________*/

      VectorAddVal(u, j, eps);

      /*___ Werte Funktion f(u + eps*e_j) aus _____________________________*/

      VectorZero(f_eps);
      ok = ok && PhysOldResid(elem, info, t, u, up, upp, &f_eps);

      if (ok)
      {
	/*___ Berechne Differenzenquotient (f_eps - f) / eps ______________*/

	VectorSMlt(epsinv, VectorSub(f_eps, f, f_eps));

	/*___ Setze Differenzenquotien in Elementtangente ein _____________*/

	i = 1;
	ElemDofEACH(elem, d_i)
	  if ((Kij = VectorGetVal(f_eps, i)) != ZERO)
	    MatrixAddVal(*tan, i, j, Kij);
	  i++;
	ElemDofNEXT
      }

      /*___ Setze altes u_j wieder ein ____________________________________*/

      VectorSetVal(u, j, old_uj);

      j++;
    ElemDofNEXT

    /*___ Residuumsauswertung fuer korrekte History-Variablen! ______________*/

    ok = ok && PhysOldResid(elem, info, t, u, up, upp, &f);

    /*___ Gib Speicher der Vektoren wieder frei _____________________________*/

    VectorFree(f);
    VectorFree(f_eps);
  }

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysOldTangUP	- Bestimme Tangente auf Element-Ebene	     *
 *				  dF/dup(t,u,up) = M(t,u)		     *
 *				  (alte Version, nur fuer Kompatibilitaet!)  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		upp	  (i  ) - Vektor der 2. Ableitungen		     *
 *		tan	  (i/o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 19-12-95	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysOldTangUP(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PMatrix        *tan)
{
  TBool		ok = TRUE;
  PPhysDef	phys;

  Assert((elem != NULL && elem->phys != NULL),
	 (TXT("element must be defined")));

  /*___ Ergebnis loeschen ___________________________________________________*/

  phys = elem->phys;				/* Zeiger auf Physik-Def.    */

  if (! (info->flags & IF_NoClear))
    MatrixZero(*tan);

  /*___ Physik evtl. initialisieren _________________________________________*/

  if (!phys->init && phys->initialize)
    ok = phys->init = phys->initialize(elem);

  /*___ Massenmatrix auswerten ______________________________________________*/

  if (phys->massMatrix)
    ok = ok && phys->massMatrix(elem, info, t, u, tan);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysResidual	- Bestimme Residuum F auf Element-Ebene      *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		res	  (i/o) - Vektor mit Residuum			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 16-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysResidual(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PVector        *res)
{
  TBool		ok;
  PPhysDef	phys;

  Assert((elem != NULL && elem->phys != NULL),
	 (TXT("element must be defined")));

  phys = elem->phys;				/* Zeiger auf Physik-Def.    */

  /*=========================================================================*\
   * 1. Fall: Alte Version mit F(t,u,up) = M(t,u).up + k(t,u) - f(t)	     *
  \*=========================================================================*/

  if (phys->old)
    ok = PhysOldResid(elem, info, t, u, up, upp, res);

  /*=========================================================================*\
   * 2. Fall: Neue Version mit Gesamtresiduum F(t,u,up, upp) in der Physik	     *
  \*=========================================================================*/

  else
    ok = phys->residual(elem, info, t, u, up, upp, res);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysTangentU	- Bestimme Tangente dF/du auf Element-Ebene  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		upp	  (i  ) - Vektor der 2. Ableitungen		     *
 *		tan	  (i/o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 16-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysTangentU(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PMatrix        *tan)
{
  TBool		ok;
  PPhysDef	phys;

  TBool     numTangent = mainDaeData_.newton.numtan;
  TValue    numEpsilon = mainDaeData_.newton.numtaneps;
  
  Assert((elem != NULL && elem->phys != NULL),
	 (TXT("element must be defined")));

  phys = elem->phys;				/* Zeiger auf Physik-Def.    */

  /*=========================================================================*\
   * 1. Fall: Alte Version mit F(t,u,up) = M(t,u).up + k(t,u) - f(t)	     *
  \*=========================================================================*/

  if (phys->old)
    ok = PhysOldTangU(elem, info, t, u, up, upp, tan);

  /*=========================================================================*\
   * 2. Fall: Analytische Gesamttangente dF/du				     *
  \*=========================================================================*/

  else if (!numTangent)
    ok = phys->tangentU(elem, info, t, u, up, upp, tan);

  /*=========================================================================*\
   * 3. Fall: Numerische Gesamttangente dF/du				     *
  \*=========================================================================*/

  else
  {
    PVector	f     = VectorNew(ElemDofs(elem));
    PVector	f_eps = VectorNew(ElemDofs(elem));
#ifdef	USE_ZDIFF
    PVector	f_eps2 = VectorNew(ElemDofs(elem));
#endif	/* USE_ZDIFF */
    TIndex	i, j, d;
    TValue	old_uj, Kij;
    TValue	macheps, eps, epsinv;
    PDofDef	dofdef;
    
    /*___ Ergebnis loeschen _________________________________________________*/

    if (! (info->flags & IF_NoClear))
    {
      MatrixZero(*tan);
	}

    /*___ Ueberpruefe numEpsilon ____________________________________________*/

    macheps = SQRT(MACHEPS);

    if (numEpsilon < macheps)
    {
      Warning((TXT("Value of 'numeps' (=%g) is too small, using sqrt(MACHEPS)=%g)"), numEpsilon, macheps));
      numEpsilon = macheps;
    }

    /*___ Werte Funktion f(u) aus ___________________________________________*/

    ok = phys->residual(elem, info, t, u, up, upp, &f);

    /*___ Stoere jeden Freiheitsgrad einzeln (Spalten der Matrix!) __________*/

    j = 1;				/* j zaehlt DOFs im Element	     */
    ElemNodeEACH(elem, node)
      d = 0;				/* d zaehlt DOFs am Knoten	     */
      NodeDofEACH(node, d_j)

      /*___ Merke altes u_j _________________________________________________*/

      old_uj = VectorGetVal(u, j);

      /*___ Berechne relatives Epsilon ______________________________________*/

      if (FABS(old_uj) < macheps)
	eps  = numEpsilon;
      else
#ifdef USE_GRAF
      /*___ Stoert numerische Tangente 'n bissele anders ____________________*/
      {
        if (FABS(old_uj * numEpsilon) > macheps)
          eps = old_uj * numEpsilon;
        else
          eps = macheps;
      }
#endif /* USE_GRAF */

      /*___ Original PANDAS _________________________________________________*/

#ifndef USE_GRAF
      if (FABS(old_uj) < macheps)
	eps  = numEpsilon;
      else
	eps  = MAX(macheps, old_uj * numEpsilon);
#endif /* USE_GRAF */
      
      epsinv = 1.0 / eps;

      /*___ Addiere relatives Epsilon auf die Komponente u_j ________________*/

      VectorAddVal(u, j, eps);

      if (actconf_ && d<DIM)		/* Aktuelle Konfiguration updaten!   */
      {
	dofdef = &ArrayAt(elem->shape->dof, d);
	node->act[d] = node->ref[d] + VectorGetVal(u, j) * dofdef->scale;
      }

      /*___ Werte Funktion f(u + eps*u_j) aus _______________________________*/

      VectorZero(f_eps);
      ok = ok && phys->residual(elem, info, t, u, up, upp, &f_eps);

#ifdef	USE_ZDIFF
      /*___ Subtrahiere relatives Epsilon von der Komponente u_j ____________*/

      VectorSubVal(u, j, 2.0*eps);

      if (actconf_ && d<DIM)		/* Aktuelle Konfiguration updaten!   */
      {
	dofdef = &ArrayAt(elem->shape->dof, d);
	node->act[d] = node->ref[d] + VectorGetVal(u, j) * dofdef->scale;
      }

      /*___ Werte Funktion f(u - eps*u_j) aus _______________________________*/

      VectorZero(f_eps2);
      ok = ok && phys->residual(elem, info, t, u, up, upp, &f_eps2);
#endif	/* USE_ZDIFF */

      if (ok)
      {
#ifdef	USE_ZDIFF
	/*___ Berechne zentralen Differenzenquotient (f_eps-f_eps2)/(2*eps) _*/

	VectorSMlt(0.5*epsinv, VectorSub(f_eps, f_eps2, f_eps));

#else	/* !USE_ZDIFF */
	/*___ Berechne Differenzenquotient (f_eps - f) / eps ________________*/

	VectorSMlt(epsinv, VectorSub(f_eps, f, f_eps));
#endif	/* USE_ZDIFF */

	/*___ Setze Differenzenquotient in Elementtangente ein ______________*/

	i = 1;
	ElemDofEACH(elem, d_i)
	  if ((Kij = VectorGetVal(f_eps, i)) != ZERO)
	    MatrixAddVal(*tan, i, j, Kij);
	  i++;
	ElemDofNEXT
      }

      /*___ Setze altes u_j wieder ein ______________________________________*/

      VectorSetVal(u, j, old_uj);

      if (actconf_ && d<DIM)		/* Aktuelle Konfiguration updaten!   */
      {
	dofdef = &ArrayAt(elem->shape->dof, d);
	node->act[d] = node->ref[d] + VectorGetVal(u, j) * dofdef->scale;
      }

      d++;
      j++;
      NodeDofNEXT
    ElemNodeNEXT

    /*___ Residuumsauswertung fuer korrekte History-Variablen! ______________*/

    ok = phys->residual(elem, info, t, u, up, upp, &f);

    /*___ Gib Speicher der Vektoren wieder frei _____________________________*/

    VectorFree(f);
    VectorFree(f_eps);
#ifdef	USE_ZDIFF
    VectorFree(f_eps2);
#endif	/* USE_ZDIFF */
  }

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysTangentUP	- Bestimme Tangente dF/dup auf Element-Ebene *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		upp	  (i  ) - Vektor der 2. Ableitungen		     *
 *		tan	  (i/o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 16-02-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysTangentUP(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PMatrix        *tan)
{
  TBool		ok;
  PPhysDef	phys;

  TBool     numTangent = mainDaeData_.newton.numtan;
  TValue    numEpsilon = mainDaeData_.newton.numtaneps;

  Assert((elem != NULL && elem->phys != NULL),
	 (TXT("element must be defined")));

  phys = elem->phys;				/* Zeiger auf Physik-Def.    */

  /*=========================================================================*\
   * 1. Fall: Alte Version mit F(t,u,up) = M(t,u).up + k(t,u) - f(t)	     *
  \*=========================================================================*/

  if (phys->old)
    ok = PhysOldTangUP(elem, info, t, u, up, upp, tan);

  /*=========================================================================*\
   * 2. Fall: Analytische Gesamttangente dF/dup				     *
  \*=========================================================================*/

  else if (!numTangent)
    ok = phys->tangentUP(elem, info, t, u, up, upp, tan);

  /*=========================================================================*\
   * 3. Fall: Numerische Gesamttangente dF/dup				     *
  \*=========================================================================*/

  else
  {
    PVector	f     = VectorNew(ElemDofs(elem));
    PVector	f_eps = VectorNew(ElemDofs(elem));
#ifdef	USE_ZDIFF
    PVector	f_eps2 = VectorNew(ElemDofs(elem));
#endif	/* USE_ZDIFF */
    TIndex	i, j, d;
    TValue	old_upj, Mij;
    TValue	macheps, eps, epsinv;
    PDofDef	dofdef;
    
    /*___ Ergebnis loeschen _________________________________________________*/

    if (! (info->flags & IF_NoClear))
      MatrixZero(*tan);

    /*___ Ueberpruefe numEpsilon ____________________________________________*/

    macheps = SQRT(MACHEPS);

    if (numEpsilon < macheps)
    {
      Warning((TXT("Value of 'numeps' is too small, using sqrt(MACHEPS)=%g)"), macheps));
      numEpsilon = macheps;
    }

    /*___ Werte Funktion f(up) aus __________________________________________*/

    ok = phys->residual(elem, info, t, u, up, upp, &f);

    /*___ Stoere jeden Freiheitsgrad einzeln (Spalten der Matrix!) __________*/

    j = 1;				/* j zaehlt DOFs im Element	     */
    ElemNodeEACH(elem, node)
      d = 0;				/* d zaehlt DOFs am Knoten	     */
      NodeDofEACH(node, d_j)

      /*___ Merke altes up_j ________________________________________________*/

      old_upj = VectorGetVal(up, j);

      /*___ Berechne relatives Epsilon ______________________________________*/

      if (FABS(old_upj) < macheps)
	eps  = numEpsilon;
      else
#ifdef USE_GRAF
      {
        if (FABS(old_upj * numEpsilon) > macheps)
          eps = old_upj * numEpsilon;
        else
          eps = macheps;
      }
#endif /* USE_GRAF */

      /*___ Original PANDAS _________________________________________________*/

#ifndef USE_GRAF
      if (FABS(old_upj) < macheps)
	eps  = numEpsilon;
      else
	eps  = MAX(macheps, old_upj * numEpsilon);
#endif /* USE_GRAF */

      epsinv = 1.0 / eps;

      /*___ Addiere relatives Epsilon auf die Komponente up_j _______________*/

      VectorAddVal(up, j, eps);

      if (actconf_ && d<DIM)		/* Aktuelle Konfiguration updaten!   */
      {
	dofdef = &ArrayAt(elem->shape->dof, d);
	node->act[d] = node->ref[d] + VectorGetVal(u, j) * dofdef->scale;
      }

      /*___ Werte Funktion f(up + eps*u_j) aus ______________________________*/

      VectorZero(f_eps);
      ok = ok && phys->residual(elem, info, t, u, up, upp, &f_eps);

#ifdef	USE_ZDIFF
      /*___ Subtrahiere relatives Epsilon von der Komponente up_j ___________*/

      VectorSubVal(up, j, 2.0*eps);

      if (actconf_ && d<DIM)		/* Aktuelle Konfiguration updaten!   */
      {
	dofdef = &ArrayAt(elem->shape->dof, d);
	node->act[d] = node->ref[d] + VectorGetVal(u, j) * dofdef->scale;
      }

      /*___ Werte Funktion f(up - eps*u_j) aus ______________________________*/

      VectorZero(f_eps2);
      ok = ok && phys->residual(elem, info, t, u, up, upp, &f_eps2);
#endif	/* USE_ZDIFF */

      if (ok)
      {
#ifdef	USE_ZDIFF
	/*___ Berechne zentralen Differenzenquotient (f_eps-f_eps2)/(2*eps) _*/

	VectorSMlt(0.5*epsinv, VectorSub(f_eps, f_eps2, f_eps));

#else	/* !USE_ZDIFF */
	/*___ Berechne Differenzenquotient (f_eps - f) / eps ________________*/

	VectorSMlt(epsinv, VectorSub(f_eps, f, f_eps));
#endif	/* USE_ZDIFF */

	/*___ Setze Differenzenquotient in Elementtangente ein ______________*/

	i = 1;
	ElemDofEACH(elem, d_i)
	  if ((Mij = VectorGetVal(f_eps, i)) != ZERO)
	    MatrixAddVal(*tan, i, j, Mij);
	  i++;
	ElemDofNEXT
      }

      /*___ Setze altes up_j wieder ein _____________________________________*/

      VectorSetVal(up, j, old_upj);

      if (actconf_ && d<DIM)		/* Aktuelle Konfiguration updaten!   */
      {
	dofdef = &ArrayAt(elem->shape->dof, d);
	node->act[d] = node->ref[d] + VectorGetVal(u, j) * dofdef->scale;
      }

      d++;
      j++;
      NodeDofNEXT
    ElemNodeNEXT

    /*___ Residuumsauswertung fuer korrekte History-Variablen! ______________*/

    ok = phys->residual(elem, info, t, u, up, upp, &f);

    /*___ Gib Speicher der Vektoren wieder frei _____________________________*/

    VectorFree(f);
    VectorFree(f_eps);
#ifdef	USE_ZDIFF
    VectorFree(f_eps2);
#endif	/* USE_ZDIFF */
  }

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysTangentUPP	- Bestimme Tangente dF/dupp auf Element-Ebene  *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		upp	  (i  ) - Vektor der Ableitungen		     *
 *		tan	  (i/o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 18-06-13	- written by Maik Schenke		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysTangentUPP(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PMatrix        *tan)
{
  TBool		ok = TRUE;
  PPhysDef	phys;

  TBool     numTangent = mainDaeData_.newton.numtan;
  TValue    numEpsilon = mainDaeData_.newton.numtaneps;

  Assert((elem != NULL && elem->phys != NULL),
	 (TXT("element must be defined")));

  phys = elem->phys;				/* Zeiger auf Physik-Def.    */

  /*=========================================================================*\
   * 1. Fall: Alte Version mit F(t,u,up) = M(t,u).up + k(t,u) - f(t)	     *
  \*=========================================================================*/

  if (phys->old)
    Error(("PhysTangentUPP is not supported for old-style physics"));
    //ok = PhysOldTangU(elem, info, t, u, up, upp, tan);

  /*=========================================================================*\
   * 2. Fall: Analytische Gesamttangente dF/dupp				     *
  \*=========================================================================*/

  else if (!numTangent)
  {
    if (elem->phys->tangentUPP == NULL)
    {
        Error(("Matrix M = dF/dupp is not definied in physic %s", elem->phys->name));
    }
    else
        ok = phys->tangentUPP(elem, info, t, u, up, upp, tan);
  }

  /*=========================================================================*\
   * 3. Fall: Numerische Gesamttangente dF/dupp				     *
  \*=========================================================================*/

  else
  {
//    Error(("PhysTangentUPP: numeric mass-tangent computation not yet supported."));

    PVector	f     = VectorNew(ElemDofs(elem));
    PVector	f_eps = VectorNew(ElemDofs(elem));
#ifdef	USE_ZDIFF
    PVector	f_eps2 = VectorNew(ElemDofs(elem));
#endif	/* USE_ZDIFF */
    TIndex	i, j, d;
    TValue	old_uppj, Mij;
    TValue	macheps, eps, epsinv;
    PDofDef	dofdef;
    
    /*___ Ergebnis loeschen _________________________________________________*/

    if (! (info->flags & IF_NoClear))
      MatrixZero(*tan);

    /*___ Ueberpruefe numEpsilon ____________________________________________*/

    macheps = SQRT(MACHEPS);

    if (numEpsilon < macheps)
    {
      Warning((TXT("Value of 'numeps' is too small, using sqrt(MACHEPS)=%g)"), macheps));
      numEpsilon = macheps;
    }

    /*___ Werte Funktion f(up) aus __________________________________________*/

    ok = phys->residual(elem, info, t, u, up, upp, &f);

    /*___ Stoere jeden Freiheitsgrad einzeln (Spalten der Matrix!) __________*/

    j = 1;				/* j zaehlt DOFs im Element	     */
    ElemNodeEACH(elem, node)
      d = 0;				/* d zaehlt DOFs am Knoten	     */
      NodeDofEACH(node, d_j)

      /*___ Merke altes up_j ________________________________________________*/

      old_uppj = VectorGetVal(upp, j);

      /*___ Berechne relatives Epsilon ______________________________________*/

      if (FABS(old_uppj) < macheps)
        eps  = numEpsilon;
      else
        eps  = MAX(macheps, old_uppj * numEpsilon);

      epsinv = 1.0 / eps;

      /*___ Addiere relatives Epsilon auf die Komponente up_j _______________*/

      VectorAddVal(upp, j, eps);

      if (actconf_ && d<DIM)		/* Aktuelle Konfiguration updaten!   */
      {
        dofdef = &ArrayAt(elem->shape->dof, d);
        node->act[d] = node->ref[d] + VectorGetVal(u, j) * dofdef->scale;
      }

      /*___ Werte Funktion f(up + eps*u_j) aus ______________________________*/

      VectorZero(f_eps);
      ok = ok && phys->residual(elem, info, t, u, up, upp, &f_eps);

#ifdef	USE_ZDIFF
      /*___ Subtrahiere relatives Epsilon von der Komponente up_j ___________*/

      VectorSubVal(upp, j, 2.0*eps);

      if (actconf_ && d<DIM)		/* Aktuelle Konfiguration updaten!   */
      {
        dofdef = &ArrayAt(elem->shape->dof, d);
        node->act[d] = node->ref[d] + VectorGetVal(u, j) * dofdef->scale;
      }

      /*___ Werte Funktion f(up - eps*u_j) aus ______________________________*/

      VectorZero(f_eps2);
      ok = ok && phys->residual(elem, info, t, u, up, upp, &f_eps2);
#endif	/* USE_ZDIFF */

      if (ok)
      {
#ifdef	USE_ZDIFF
        /*___ Berechne zentralen Differenzenquotient (f_eps-f_eps2)/(2*eps) _*/

        VectorSMlt(0.5*epsinv, VectorSub(f_eps, f_eps2, f_eps));

#else	/* !USE_ZDIFF */
        /*___ Berechne Differenzenquotient (f_eps - f) / eps ________________*/

        VectorSMlt(epsinv, VectorSub(f_eps, f, f_eps));
#endif	/* USE_ZDIFF */

        /*___ Setze Differenzenquotient in Elementtangente ein ______________*/

        i = 1;
        ElemDofEACH(elem, d_i)
            if ((Mij = VectorGetVal(f_eps, i)) != ZERO)
                MatrixAddVal(*tan, i, j, Mij);
            i++;
        ElemDofNEXT
      }

      /*___ Setze altes up_j wieder ein _____________________________________*/

      VectorSetVal(upp, j, old_uppj);

      if (actconf_ && d<DIM)		/* Aktuelle Konfiguration updaten!   */
      {
        dofdef = &ArrayAt(elem->shape->dof, d);
        node->act[d] = node->ref[d] + VectorGetVal(u, j) * dofdef->scale;
      }

      d++;
      j++;
      NodeDofNEXT
    ElemNodeNEXT

    /*___ Residuumsauswertung fuer korrekte History-Variablen! ______________*/

    ok = phys->residual(elem, info, t, u, up, upp, &f);

    /*___ Gib Speicher der Vektoren wieder frei _____________________________*/

    VectorFree(f);
    VectorFree(f_eps);
#ifdef	USE_ZDIFF
    VectorFree(f_eps2);
#endif	/* USE_ZDIFF */
  }

  return(ok);
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysTangent	- Bestimme Tangente a*dF/du + b*dF/dup	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		upp	  (i  ) - Vektor der 2. Ableitungen		     *
 *		fac_tanu  (i  ) - Vorfaktor TangentU			     *
 *		fac_tanup (i  ) - Vorfaktor TangentUP			     *
 *		tan	  (i/o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 04-02-99	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysTangent(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
TValue		fac_tanu,
TValue		fac_tanup,
PMatrix        *tan)
{
  TBool		ok = TRUE;
  int		flagsave;
  TValue    fac_M = 0.0;
  TValue    fac_C = 0.0;
  TValue    fac_K = 0.0;

  PMatrix M = NULL;  /* mass matrix */
  PMatrix C = NULL;  /* damping matrix */
  PMatrix K = NULL;  /* stiffness matrix */

  PDaeData	data = &mainDaeData_; /* get DAE data */

  /*___ Loesche die Matrix, setze "Nicht-Loeschen"-Flag fuer Physik-Rout. ___*/

  flagsave = info->flags;
  if (! (info->flags & IF_NoClear))
  {
    MatrixZero(*tan);
    info->flags |= IF_NoClear;
  }
    
  /*___ Berechne die zusammengesetzte Element-Tangente ______________________*/
  
  if (data->sca.method != DM_HHT) 
  {

    /* time-integration scheme is Runge-Kutta or similar */ 

    /*                     
     *    J = a * M + b * K
     */

    if  (fac_tanup == 1.0)
    {
        ok = ok && PhysTangentU (elem, info, t, u, up, upp, tan);
        MatrixMltS(*tan, fac_tanu);
        ok = ok && PhysTangentUP(elem, info, t, u, up, upp, tan);
    }
    else if (fac_tanu  == 1.0)
    {
        ok = ok && PhysTangentUP(elem, info, t, u, up, upp, tan);
        MatrixMltS(*tan, fac_tanup);
        ok = ok && PhysTangentU (elem, info, t, u, up, upp, tan);
    }
    else
    {
        PMatrix	M = NULL;

        Warning(("PhysTangent: strange linear combination of M and K"));

        M = MatrixNew(MT_Dense, MatrixRows(*tan), MatrixCols(*tan));

        ok = ok && PhysTangentU (elem, info, t, u, up, upp, tan);
        MatrixMltS(*tan, fac_tanu);
        ok = ok && PhysTangentUP(elem, info, t, u, up, upp, &M);
        MatrixMltS(   M, fac_tanup);
        MatrixAdd (*tan, M, *tan);

        MatrixFree(M);
    }
  }
  else
  {
    
    /* time-integration scheme is Hilbert-Hughes-Taylor (HHT) */
    
    /*             1                        /    gamma         \
     *    J = ----------- M + (1 + alpha) * |  --------- C + K |
     *        beta * dt^2                   \  beta * dt       /
     */

    M = MatrixNew(MT_Dense,ElemDofs(elem),ElemDofs(elem));
    C = MatrixNew(MT_Dense,ElemDofs(elem),ElemDofs(elem));
    K = MatrixNew(MT_Dense,ElemDofs(elem),ElemDofs(elem));

    MatrixZero(M);
    MatrixZero(C);
    MatrixZero(K);
            
    /* compute prefactors for M = dF/dupp, C = dF/dup  and K = dF/du */

    fac_M = 1./(data->hht.beta * (data->sca.h) * (data->sca.h));
    fac_C = data->hht.gamma/(data->hht.beta * (data->sca.h)) * (1 + data->hht.alpha);
    fac_K = 1 + data->hht.alpha;

    /* compute mass matrix M */

    ok = ok && PhysTangentUPP(elem, info, t, u, up, upp, &M);
    MatrixMltS(M, fac_M);

    /* compute damping matrix C */

    ok = ok && PhysTangentUP(elem, info, t, u, up, upp, &C);
    MatrixMltS(C, fac_C);

    /* compute stiffness matrix K */

    ok = ok && PhysTangentU(elem, info, t, u, up, upp, &K);
    MatrixMltS(K, fac_K);
    
    /* assemble complete jacobian matrix */

    *tan = MatrixAdd(M, C, *tan);
    *tan = MatrixAdd(*tan, K, *tan);

    MatrixFree(M);
    MatrixFree(C);
    MatrixFree(K);
  }

  info->flags = flagsave;

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysRowRHS	- Bestimme rechte Seite fuer Rosenbrock      *
 *				  M.up + f(t,u)				     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeitpunkt t				     *
 *		u	  (i  ) - Vektor der Unbekannten		     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		res	  (i/o) - Vektor mit Residuum			     *
 *									     *
 * Return     : TBool		- Ok?					     *
 *									     *
 * Revisions  : 14-07-97	- written by Peter Ellsiepen		     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysRowRHS(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PVector        *rhs)
{
  TBool		ok   = TRUE;
  PVector	zero = NULL;
  PVector	negf = NULL;
  PPhysDef	phys;

  Assert((elem != NULL && elem->phys != NULL),
	 (TXT("element must be defined")));

  /*___ Ergebnis loeschen ___________________________________________________*/

  phys = elem->phys;				/* Zeiger auf Physik-Def.    */

  if (! (info->flags & IF_NoClear))
    VectorZero(*rhs);

  /*___ Physik evtl. initialisieren _________________________________________*/

  if (!phys->init && phys->initialize)
    ok = phys->init = phys->initialize(elem);

  /*___ Rechte Seite fuer Rosenbrock berechnen ______________________________*/

  /*
   * - phys->residual liefert F(t,u,up) = M.up - f(t,u)
   * - gebraucht wird der Ausdruck	  M.up + f(t,u)
   *
   * 1.) rhs  := F(t,u,up)
   * 2.) negf := F(t,u,0 ) = -f(t,u)
   * 3.) rhs  := rhs - 2*negf = M.up - f(t,u) - 2*(-f(t,u)) = M.up + f(t,u)
   *
   */

  zero = VectorNew(  up  ->n);
  negf = VectorNew((*rhs)->n);
  VectorZero(zero);

  ok = ok && phys->residual(elem, info, t, u, zero, zero, &negf)
	  && phys->residual(elem, info, t, u, up  , zero, rhs );

  if (ok)
    *rhs = VectorAddS(*rhs, -2.0, negf, *rhs);

  VectorFree(zero);
  VectorFree(negf);

  return(ok);
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysSave	- Ivars+Parameter speichern		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Ausgabe-Datei				     *
 *		binary	  (i  ) - Ausgabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 09-11-98 MA						     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysSave(
FILE	       *f,
TBool		binary)
{
  TBool		ok;
  TIndex	i;
  PPhysDef	p;
  TIndex	size;

  ok =		FileSaveCount (f,  &physCount_,      1,		binary);

  for (i=1; i<=physCount_; i++)
  {
    p = &physDef_[i];

    ok = ok &&	FileSaveString	(f, p->name,		MAX_IDENTIFIER, binary);

    size = p->matsets*p->mats;

    ok = ok &&	FileSaveIndex	(f, (PIndex)&p->matsets,1,		binary)
	    &&	FileSaveIndex	(f, (PIndex)&p->mats,	1,		binary)
	    &&	FileSaveValue	(f, p->mat,		size,		binary)
	    &&	FileSaveIndex	(f, (PIndex)&p->ivars,	1,		binary)
	    &&	FileSaveIndex	(f, (PIndex)&p->hists,	1,		binary);

    /*___ Speichern: Feld der Variablen-Definitionen ________________________*/

    ok = ok &&	FileSaveIndex	(f, &ArraySize(p->var), 1,		binary);

    ArrayEACH(p->var, TVarDef, v)
    ok = ok &&	FileSaveIndex	(f, &v->index,		1,		binary)
	    &&	FileSaveBool	(f, &v->useit,		1,		binary)
	    &&	FileSaveValue	(f, &v->scale,		1,		binary);
    ArrayNEXT
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysLoad	- Ivars+Parameter laden			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : f	  (i  ) - Eingabe-Datei				     *
 *		binary	  (i  ) - Eingabe binaer oder ASCII?		     *
 *									     *
 * Return     : TBool		- Alles klar?				     *
 *									     *
 * Revisions  : 16-11-98 MA						     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool		PhysLoad(
FILE	       *f,
TBool		binary)
{
  TBool		ok;
  PPhysDef	phys;
  TIndex	matsets, mats, size;
  TIndex	ivars, hists, vars, i, c;
  TVarDef	var;
  TCount	physcount;
  TPhysType	type;
  char		physname[MAX_IDENTIFIER];

  ok =		FileLoadCount	(f, &physcount,		1,		binary);

  for (c=0; c<physcount; c++)
  {
    ok = ok &&	FileLoadString	(f, physname,		MAX_IDENTIFIER, binary);

    type = PhysTypeFromId(physname);
    phys = &physDef_[type];

    if (type == PT_None)
      Warning(("Status: gespeicherte Physik (%s) nicht eingebunden!!",
		physname));

    ok = ok &&	FileLoadIndex	(f, &matsets,		1,		binary)
	    &&	FileLoadIndex	(f, &mats,		1,		binary);

    PhysMatAlloc(phys->type, matsets, mats);

    phys->matsets = (TCount) matsets;
    phys->mats	  = (TCount) mats;
    size	  = matsets*mats;

    ok = ok &&	FileLoadValue	(f, phys->mat,		size,		binary)
	    &&	FileLoadIndex	(f, &ivars,		1,		binary)
	    &&	FileLoadIndex	(f, &hists,		1,		binary);

    phys->ivars    = (TCount) ivars;
    phys->hists    = (TCount) hists;

    /*___ Laden: Feld der Variablen-Definitionen ____________________________*/

    ok = ok &&	FileLoadIndex	(f, &vars,		1,		binary);

    for (i=0; i<vars; i++)
    {
      ok = ok &&	FileLoadIndex	(f, &var.index,		1,	binary)
	      &&	FileLoadBool	(f, &var.useit,		1,	binary)
	      &&	FileLoadValue	(f, &var.scale,		1,	binary);

      phys->var.data[i].index = var.index;
      phys->var.data[i].useit = var.useit;
      phys->var.data[i].scale = var.scale;
    }
  }

  /*___ Allokieren des Speichers fuer die internen Variablen ________________*/

  if (ok)
  {
    Message(("Allokiere interne Variablen ..."));
    ElemEACH(elem)
      if (ElemVars(elem) > 0)
	ElemVarsAlloc(elem, ElemVars(elem));
    ElemNEXT
  }

  /*___ Alle Elemente durchgehen ____________________________________________*/

  ElemEACH(elem)

    /*___ Ist die Physik definiert? _________________________________________*/

    if (elem->phys == NULL)
    {
      Error(("Physik von Element %d nicht definiert", ElemNumber(elem)));
      ok = FALSE;
    }
    else
    {
      if (elem->phys->mat == NULL)
	Warning(("PhysLoad: Materialparameter fehlern !!"));

      /*___ Muss die Physik noch initialisiert werden? ______________________*/

      if (ok && !elem->phys->init && elem->phys->initialize)
      {
	MemENTER(MEM_Element);
	ok = elem->phys->initialize(elem);
	MemLEAVE();
	elem->phys->init = ok;
      }
    }
  ElemNEXT

  return ok;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysGetNumtan	- Referenz auf Numtan-Selektor holen    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : void	   - r	     *
 *									     *
 * Return     : *TBool		- 	Referenz auf Numtanvariable				     *
 *									     *
 * Revisions  : 9-10-12	- written by Maik Schenke			     *
 *									     *
\*---------------------------------------------------------------------------*/

TBool*		PhysGetNumtan(void)
{
  return &mainDaeData_.newton.numtan;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PhysGetNumEps	- Referenz auf Numtan-Epsilon holen    *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : void	   - r	     *
 *									     *
 * Return     : *TBool		- 	Referenz auf Numtan-Epsilon 			     *
 *									     *
 * Revisions  : 9-10-12	- written by Maik Schenke			     *
 *									     *
\*---------------------------------------------------------------------------*/

TValue*		PhysGetNumEps(void)
{
  return &mainDaeData_.newton.numtaneps;
}
/*______________________________ End of File ________________________________*/
