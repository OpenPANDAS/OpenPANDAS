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
 *	Description:	This is the header file for phys.c.
 *
 *	File name:	$RCSfile: phys.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/phys.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:06 $
 *
 *---------------------------------------------------------------------------*
 * $Log: phys.h,v $
 * Revision 4.0  1999/12/22 11:37:06  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.7  1999/10/28 11:28:47  ammann
 * Macro 'PhysMaterial' liefert nun NULL zurueck, wenn phys->mat schon NULL ist
 * (sonst Absturz unter Linux).
 *
 * Revision 3.6  1999/02/19 16:58:29  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.5  1999/02/04 10:32:27  ellsiepe
 * Neue Funktion PhysTangent fuer zeitdiskrete Tangente auf Elementebene
 *
 * Revision 3.4  1998/12/01 19:27:40  ammann
 * - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
 * - Einbindung Ortsadaptivitaet mit Remeshing
 * - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
 *
 * Revision 3.3  1998/06/04 15:12:45  ellsiepe
 * Neue Funktionen PhysMatXXX zur Verwaltung von Materialparametern ueber Namen
 * Neue Funktion PhysEstDef zur Definition von Variablen zur Fehlerschaetzung
 *
 * Revision 3.2  1998/02/16 13:06:20  ellsiepe
 * Numerische Tangente wieder allgemein verfuegbar (Macros numtan/numeps)
 *
 * Revision 3.1  1997/10/06 16:16:10  ellsiepe
 * CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
 *
 * Revision 3.0.2.2  1997/09/03 16:34:08  ellsiepe
 * Verwendung von MemENTER/MemLEAVE mit MEM_Element um Aufrufe Physik-Funktionen
 * Funktion PhysDefine2 entfaellt; PhysDefine angepasst an aktuelle Struktur
 *
 * Revision 3.0.2.1  1997/09/03 15:30:13  ellsiepe
 * Speicherhaushalt: Konsequent xxxxDone-Funktionen je Modul eingefuehrt
 * Elementmethode FCleanup zum Freigeben von Speicher im Element
 *
 * Revision 3.0  1997/08/27 16:51:53  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.3  1997/08/14  08:01:49  ellsiepe
 * Neue Methode FPhysRowRHS und Funktion PhysRowRHS fuer Rosenbrock (ROW)
 *
 * Revision 2.2  1997/06/19  11:37:56  ellsiepe
 * Materialparameter werden jetzt global eingelesen
 * ==> Methode FReadParams ersetzt durch FInitialize
 *
 * Revision 2.1  1997/06/17  17:25:04  ellsiepe
 * Zeiger auf PhysType deklariert
 *
 * Revision 2.0  1997/04/09  11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.9  1997/04/01  15:11:30  ellsiepe
 * Physik-Flags (PF_...) umbenannt in InfoFlags (IF_...)
 *
 * Revision 1.8  1997/01/20  11:51:26  ellsiepe
 * Vereinheitlichung von History- und internen Variablen
 * Neue Funktion PhysDefine2 fuer komplettes Residuum/Tangenten
 * Speicherung von mehreren Saetzen Materialparametern je Physik
 * Neue Funktion PhysMatAlloc zur Speicherallokierung der Mat.p.
 *
 * Revision 1.7  1996/11/25  20:27:21  ellsiepe
 * Neue Funktionen PhysSave/PhysLoad fuer Status
 * Markierung von History-Variablen fuer die Ausgabe (useit)
 *
 * Revision 1.6  1996/07/30  21:05:14  ellsiepe
 * Kommentare / TABs
 * Neues Konzept fuer interne Variablen: jetzt je Physik-Definition
 * Ersatz von "flags" durch "info" in allen Physik-Funktionen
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

#ifndef PHYS_H						/* include only once */
#define PHYS_H

/*===========================================================================*\
 *------------- Pointers ----------------------------------------------------*
\*===========================================================================*/

typedef struct _MatDef		*PMatDef;
typedef struct _VarDef		*PVarDef;
typedef struct _EstDef		*PEstDef;
typedef struct _PhysDef		*PPhysDef;

/*------------- Typen von Physik-Definitionen -------------------------------*/

typedef enum
{
  PT_None,
  PT_Phys1,				/* benutzerdefinierbar		     */
  PT_Phys2,				/* benutzerdefinierbar		     */
  PT_Phys3,				/* benutzerdefinierbar		     */
  PT_Phys4,				/* benutzerdefinierbar		     */
  PT_Phys5,				/* benutzerdefinierbar		     */
  PT_Phys6,				/* benutzerdefinierbar		     */
  PT_Phys7,				/* benutzerdefinierbar		     */
  PT_Phys8,				/* benutzerdefinierbar		     */
  PT_Phys9,				/* benutzerdefinierbar		     */
  PT_Phys10,				/* benutzerdefinierbar		     */
  PT_Phys11,				/* benutzerdefinierbar		     */
  PT_Phys12,				/* benutzerdefinierbar		     */
  PT_Phys13,				/* benutzerdefinierbar		     */
  PT_Phys14,				/* benutzerdefinierbar		     */
  PT_Phys15,				/* benutzerdefinierbar		     */
  PT_Phys16,				/* benutzerdefinierbar		     */
  PT_Phys17,				/* benutzerdefinierbar		     */
  PT_Phys18,				/* benutzerdefinierbar		     */
  PT_Phys19,				/* benutzerdefinierbar		     */
  PT_Phys20,				/* benutzerdefinierbar		     */
  PT_Phys21,				/* benutzerdefinierbar		     */
  PT_Phys22,				/* benutzerdefinierbar		     */
  PT_Phys23,				/* benutzerdefinierbar		     */
  PT_Phys24,				/* benutzerdefinierbar		     */
  PT_Phys25,				/* benutzerdefinierbar		     */
  PT_Phys26,				/* benutzerdefinierbar		     */
  PT_Phys27,				/* benutzerdefinierbar		     */
  PT_Phys28,				/* benutzerdefinierbar		     */
  PT_Phys29,				/* benutzerdefinierbar		     */
  PT_Phys30,				/* benutzerdefinierbar		     */
  PT_Phys31,				/* benutzerdefinierbar		     */
  PT_Phys32,				/* benutzerdefinierbar		     */
  PT_Phys33,				/* benutzerdefinierbar		     */
  PT_Phys34,				/* benutzerdefinierbar		     */
  PT_Phys35,				/* benutzerdefinierbar		     */
  PT_Phys36,				/* benutzerdefinierbar		     */
  PT_Phys37,				/* benutzerdefinierbar		     */
  PT_Phys38,				/* benutzerdefinierbar		     */
  PT_Phys39,				/* benutzerdefinierbar		     */
  PT_Phys40,				/* benutzerdefinierbar		     */
  PT_Phys41,				/* benutzerdefinierbar		     */
  PT_Phys42,				/* benutzerdefinierbar		     */
  PT_Phys43,				/* benutzerdefinierbar		     */
  PT_Phys44,				/* benutzerdefinierbar		     */
  PT_Phys45,				/* benutzerdefinierbar		     */
  PT_Phys46,				/* benutzerdefinierbar		     */
  PT_Phys47,				/* benutzerdefinierbar		     */
  PT_Phys48,				/* benutzerdefinierbar		     */
  PT_Phys49,				/* benutzerdefinierbar		     */
  PT_Phys50,				/* benutzerdefinierbar		     */
  PT_Max

} TPhysType, *PPhysType;

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "global.h"
#include "util.h"
#include "matrix.h"
#include "mesh.h"

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *------------- Initialisierung / Schliessen der Physik ---------------------*
\*---------------------------------------------------------------------------*/

typedef TBool		(*FInitialize)	(PElem		elem);	/* Element   */
typedef void		(*FCleanup)	(void);

/*---------------------------------------------------------------------------*\
 *------------- Auswertung auf Element-Ebene (Einzelteile) ------------------*
 *------- Wichtig: Jede Funktion ADDIERT Werte zum gegebenen Ergebnis! ------*
\*---------------------------------------------------------------------------*/

/*------------- Massenmatrix		M(t,u)				     */
typedef TBool		(*FMassMatrix) (PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PMatrix        *mass);	/* Ergebnis  */

/*------------- Steifigkeitsvektor	K(t,u)				     */
typedef TBool		(*FStiffVector)(PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PVector        *stiff); /* Ergebnis  */

/*------------- Verallg. Kraftvektor	f(t)				     */
typedef TBool		(*FForceVector)(PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector        *force); /* Ergebnis  */

/*------------- u-Ableitung Massenmatr. [dM/du(t,u)] up			     */
typedef TBool		(*FMassTangent)(PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PVector		up,	/* V.Abl. up */
					PMatrix        *mtan);	/* Ergebnis  */

/*------------- u-Ableitung Massenmatr. [dM/du(t,u)] up			     */
typedef TBool		(*FDampTangent)(PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PVector		up,	/* V.Abl. up */
					PMatrix        *mtan);	/* Ergebnis  */

/*------------- u-Ableitung Steifigkeit dK/du(t,u)			     */
typedef TBool		(*FStiffTangent)(PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PMatrix        *stan);	/* Ergebnis  */

/*---------------------------------------------------------------------------*\
 *------------- Auswertung auf Element-Ebene (Gesamt) -----------------------*
\*---------------------------------------------------------------------------*/

/*		Gleichungssystem: F(t,u,up) = M(t,u)up + K(t,u) - f(t) = 0   */

/*------------- Residuum des Gleichungssystems: F(t,u,up)		     */
typedef TBool		(*FPhysResid)  (PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PVector		up,	/* V.Abl. up */
					PVector		upp,	/* V.Abl. upp */
					PVector        *res);	/* Ergebnis  */

/*------------- u-Ableitung des Gleichungssystems: dF/du		     */
typedef TBool		(*FPhysTangU)  (PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PVector		up,	/* V.Abl. up */
					PVector		upp,	/* V.Abl. upp */
					PMatrix        *tan);	/* Ergebnis  */

/*------------- up-Ableitung des Gleichungssystems: dF/dup		     */
typedef TBool		(*FPhysTangUP) (PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PVector		up,	/* V.Abl. up */
					PVector		upp,	/* V.Abl. upp */
					PMatrix        *tan);	/* Ergebnis  */

/*------------- upp-Ableitung des Gleichungssystems: dF/dupp		     */
typedef TBool		(*FPhysTangUPP) (PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PVector		up,	/* V.Abl. up */
					PVector		upp,	/* V.Abl. up */
					PMatrix        *tan);	/* Ergebnis  */


/*------------- Rechte Seite M.up + f(t,u) fuer Rosenbrock		     */
typedef TBool		(*FPhysRowRHS) (PElem		elem,	/* Element   */
					const PInfo	info,	/* Zusatzinfo*/
					TValue		t,	/* Zeit    t */
					PVector		u,	/* Versch. u */
					PVector		up,	/* V.Abl. up */
					PVector		upp,	/* V.Abl. up */
					PVector        *rhs);	/* Ergebnis  */

/*---------------------------------------------------------------------------*\
 *------------- Definition der Physik fuer ein Element ----------------------*
\*---------------------------------------------------------------------------*/

/*------------- Definition von Materialparametern ---------------------------*/

typedef struct _MatDef
{
  char		name[MAX_IDENTIFIER];	/* Kurzname / Identifikation	     */
  char		nick[MAX_NICKNAME];	/* Langname / Erklaerung	     */
  TIndex	index;			/* Index in elem->phys->mat	     */

} TMatDef;

ArrayTypedef(_MatDefArray, TMatDef, TMatDefArray);

/*------------- Definition von History- und internen Variablen --------------*/

typedef struct _VarDef
{
  char		name[MAX_IDENTIFIER];	/* Kurzname / Identifikation	     */
  char		nick[MAX_NICKNAME];	/* Langname / Erklaerung	     */
  TBool		hist;			/* Ist es eine History-Variable?     */
  TIndex	index;			/* Index in elem->var bzw. elem->hist*/
  TBool		useit;			/* Ausgabe dieser Variablen?	     */
  TValue	scale;			/* Skalierung (dimensionslose GLn)   */

} TVarDef;

ArrayTypedef(_VarDefArray, TVarDef, TVarDefArray);

/*------------- Definition von Variablen zur Fehlerschaetzung ---------------*/

typedef struct _EstDef
{
  TCount	vars;			/* Anzahl der Variablen		     */
  char	      **varid;			/* Namen  der Variablen		     */

} TEstDef;

ArrayTypedef(_EstDefArray, TEstDef, TEstDefArray);

/*------------- Definition der Physik eines Elements ------------------------*/

typedef struct	_PhysDef
{
  /*___________ Variablen ___________________________________________________*/

  char		name[MAX_IDENTIFIER];	/* Name der Physik-Definition	     */
  TPhysType	type;			/* Typ	der Physik-Definition	     */
  TBool		init;			/* Ist	die Physik initialisiert?    */
  TBool		old;			/* Alte Version mit Residuum d. Form */
					/* F(t,u,up) = M(t,u).up+k(t,u)-f(t)?*/

  TMatDefArray	matdef;			/* Feld der Materialparameter-Namen  */
  TCount	matsets;		/* Zahl der Materialparameter-Saetze */
  TCount	mats;			/* Zahl der Materialparameter	     */
  PValue	mat;			/* Feld der Materialparameter	     */

  TCount	ivars;			/* Zahl der internen Variablen	     */
  TCount	hists;			/* Zahl der  History-Variablen	     */
  TVarDefArray	var;			/* Feld der Variablen-Definitionen   */
  TEstDefArray	est;			/* Feld der Variablen zur Fehlersch. */

  /*___________ Methoden ____________________________________________________*/

  FInitialize	initialize;		/* Initialisierung		     */
  FCleanup	cleanup;		/* Aufraeumen			     */

  FMassMatrix	massMatrix;		/* M(t,u)			     */
  FStiffVector	stiffVector;		/* K(t,u)			     */
  FForceVector	forceVector;		/* f(t)				     */
  FMassTangent	massTangent;		/* [dM/du(t,u)] up		     */
  FDampTangent  dampTangent;		/* dC/du(t,u)			     */
  FStiffTangent stiffTangent;		/* dK/du(t,u)			     */

  FPhysResid	residual;		/* Residuum F(t,u,up) komplett	     */
  FPhysTangU	tangentU;		/* Tangente dF/du     komplett	     */
  FPhysTangUP	tangentUP;		/* Tangente dF/dup    komplett	     */
  FPhysTangUPP	tangentUPP;		/* Tangente dF/dup    komplett	     */

  FPhysRowRHS	rowrhs;			/* Rechte Seite fuer Rosenbrock      */

} TPhysDef;

/*===========================================================================*\
 *------------- Macros ------------------------------------------------------*
\*===========================================================================*/

#define PhysMaterial(phys, set)		((phys)->mat == NULL ? \
					 NULL : \
					 &((phys)->mat[(set) * (phys)->mats]))

/*===========================================================================*\
 *------------- Global Variables --------------------------------------------*
\*===========================================================================*/

extern	__thread TPhysDef	physDef_[PT_Max];
extern	__thread TCount		physCount_;

/*===========================================================================*\
 *------------- Prototypes --------------------------------------------------*
\*===========================================================================*/

EXTERN( void,		PhysInit,      (void));
EXTERN( void,		PhysDone,      (void));
#ifdef NEVER // durch neue Version ersetzt
EXTERN( TPhysType,	PhysDefine,    (char	       *name,
					TCount		mats,
					TCount		ivars,
					TCount		hists,
					FInitialize	initialize,
					FCleanup	cleanup,
					FPhysResid	residual,
					FPhysTangU	tangentU,
					FPhysTangUP	tangentUP));
#endif

EXTERN( TPhysType,	PhysDefine,    (char	       *name,
					TCount		mats,
					TCount		ivars,
					TCount		hists,
					FInitialize	initialize,
					FCleanup	cleanup,
					FPhysResid	residual,
					FPhysTangU	tangentU,
					FPhysTangUP	tangentUP,
                    FPhysTangUPP	tangentUPP));

                    
EXTERN( TPhysType,	PhysTypeFromId,(char	       *name));

EXTERN( PMatDef,	PhysMatFromId, (TPhysType	type,
					char	       *name));
EXTERN( TIndex,		PhysMatIndex,  (TPhysType	type,
					char	       *name));
EXTERN( char *,		PhysMatNick,   (TPhysType	type,
					char	       *name));
EXTERN( TIndex,		PhysMatDef,    (TPhysType	type,
					char	       *name,
					char	       *nick));
EXTERN( void,		PhysMatAlloc,  (TPhysType	type,
					TCount		matsets,
					TCount		mats));

EXTERN( void,		PhysVarDef,    (TPhysType	type,
					char	       *name,
					char	       *nick));
EXTERN( TIndex,		PhysHistDef,   (TPhysType	type,
					char	       *name,
					char	       *nick));
EXTERN( void,		PhysEstDef,    (TPhysType	type,
					TCount		vars,
					char	       *varid[]));

EXTERN( PVarDef,	PhysVarFromId, (TPhysType	type,
					char	       *name));
EXTERN( TIndex,		PhysVarIndex,  (TPhysType	type,
					char	       *name));
EXTERN( char *,		PhysVarNick,   (TPhysType	type,
					char	       *name));
EXTERN( void,		PhysVarUse,    (TPhysType	type,
					char	       *name));

EXTERN( TBool,		PhysOldResid,  (PElem		elem,
					const PInfo	info,
					TValue		t,
					PVector		u,
					PVector		up,
					PVector		upp,
                    PVector        *res));

EXTERN( TBool,		PhysOldTangU,  (PElem		elem,
					const PInfo	info,
					TValue		t,
					PVector		u,
					PVector		up,
					PVector		upp,
                    PMatrix        *tan));

EXTERN( TBool,		PhysOldTangUP, (PElem		elem,
					const PInfo	info,
					TValue		t,
					PVector		u,
					PVector		up,
					PVector		upp,
                    PMatrix        *tan));

EXTERN( TBool,		PhysResidual,  (PElem		elem,
					const PInfo	info,
					TValue		t,
					PVector		u,
					PVector		up,
                    PVector		upp,
					PVector        *res));

EXTERN( TBool,		PhysTangentU,  (PElem		elem,
					const PInfo	info,
					TValue		t,
					PVector		u,
					PVector		up,
                    PVector		upp,
					PMatrix        *tan));

EXTERN( TBool,		PhysTangentUP, (PElem		elem,
					const PInfo	info,
					TValue		t,
					PVector		u,
					PVector		up,
                    PVector		upp,
					PMatrix        *tan));

EXTERN( TBool,		PhysTangentUPP, (PElem		elem,
					const PInfo	info,
					TValue		t,
					PVector		u,
					PVector		up,
					PVector		upp,
                    PMatrix        *tan));

EXTERN( TBool,		PhysTangent,   (PElem		elem,
					const PInfo	info,
					TValue		t,
					PVector		u,
					PVector		up,
                    PVector		upp,
					TValue		fac_tanu,
					TValue		fac_tanup,
					PMatrix        *tan));

EXTERN( TBool,		PhysRowRHS,    (PElem		elem,
					const PInfo	info,
					TValue		t,
					PVector		u,
					PVector		up,
					PVector		upp,
					PVector        *rhs));

/*_____________ Status speichern + laden ____________________________________*/

EXTERN( TBool,		PhysSave,	       (FILE	       *f,
						TBool		binary));

EXTERN( TBool,		PhysLoad,	       (FILE	       *f,
						TBool		binary));

/*_____________ fuer Abaqus-Schnittstelle __________________________________*/

EXTERN( TBool*,		PhysGetNumtan,		(void));

EXTERN( TValue*,		PhysGetNumEps,		(void));

#endif	/* PHYS_H */

/*______________________________ End of File ________________________________*/
