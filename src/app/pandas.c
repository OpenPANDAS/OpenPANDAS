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
 *	Module:		Pandas
 *	Description:	Hauptprogramm fuer FEM
 *
 *	File name:	$RCSfile: pandas.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/app/pandas.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ammann $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2001/02/22 08:44:41 $
 *
 *---------------------------------------------------------------------------*
 * $Log: pandas.c,v $
 * Revision 4.1  2001/02/22 08:44:41  ammann
 * Variable outsvar mit dummy-Wert belegt (sonst Problem bei Status speichern)
 * Neue Variable tecout (Boolesche Variable) eingefuehrt fuer Tecplot-Ausgabe
 *
 * Revision 4.0  1999/12/22 11:36:54  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.12  1999/12/21 20:07:48  markert
 * - Physik Posilvel in 3-d immer dabei
 * - Oberflaechenintegration in 3-d (Schalter outsurf, outsvar, outsneg)
 * - Ausgabe in ISVAS-Format (Schalter outisv)
 *
 * Revision 3.11  1999/12/09 13:47:25  ellsiepe
 * Bei teilweise definierten AB je Knoten (z.B. Druck def., Versch. undef.)
 * gibt es eine entsprechende Hinweis-Meldung
 *
 * Revision 3.10  1999/12/03 10:31:30  ammann
 * Ausgabe Residuum und Jacobimatrix modifiziert (Leerzeilen raus, ...)
 *
 * Revision 3.9  1999/12/02 13:46:45  ellsiepe
 * Vereinheitlichung der Texte
 *
 * Revision 3.8  1999/12/02 13:07:10  ellsiepe
 * Umbenennung AppInitials() in AppEvalICs()
 *
 * Revision 3.7  1999/12/02 12:52:07  ellsiepe
 * - Ersatz von cbound/cforce/cdispl durch neue Variable bc mit den Werten
 *   "Boundary" (-> *.bc Datei), "ForceScale", "DisplScale"
 * - Bei bc=Boundary automatische Pruefung, ob GEOMETRY-Datei geladen wurde
 * - Texte ins Englische uebersetzt, Verwendung von TXT() fuer gettext
 *
 * Revision 3.6  1999/11/24 09:38:53  ellsiepe
 * Fehlermeldung bei Anfangsbedingungen entdramatisiert
 *
 * Revision 3.5  1999/11/24 09:06:16  ellsiepe
 * - Funktion AppOutput() geloescht (steht jeweils in pandas.bc)
 * - Neue Variablen outres/outjac zur Ausgabe von Residuum/Jacobimatrix
 * - Funktionen fuer ROW (Rosenbrock-Wanner) standardmaessig nicht vorhanden
 *   (Alpha-Status, nicht getestet, Compiler-Schalter USE_ROW)
 *
 * Revision 3.4  1999/09/02 15:34:54  ellsiepe
 * Return-Typ von InitialCondEval geaendert (genauere Fehlermeldung moeglich!)
 *
 * Revision 3.3  1999/02/19 19:21:26  ellsiepe
 * Modul me_nvb in 3D nicht verfuegbar
 *
 * Revision 3.2  1999/02/19 19:16:12  ellsiepe
 * Anpassungen, damit PANDAS 3D wieder laeuft
 *
 * Revision 3.1  1999/02/19 17:27:53  ellsiepe
 * Aktualisiertes Hauptprogramm mit neuem AppOutput und IntegrateVarOrDof
 *
 * Revision 3.0  1997/08/27 16:52:33  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 1.9  1997/08/27  16:44:06  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 *
 * Revision 1.8  1997/08/27  15:58:08  ellsiepe
 * Erste Version im RCS/CVS.
 *
 * Revision 1.7  1997/05/22  07:17:21  ellsiepe
 * Bugfix bei -DDONT_USE_TCLTK (Definition von Tcl_Interp und TCL_OK)
 *
 * Revision 1.6  1997/05/21  17:20:38  ellsiepe
 * - Neue Variablen (und Macros) cbound/cdispl/cforce statt der
 *   Compiler-Defines BOUND_CONTROL/DISPL_CONTROL/FORCE_CONTROL
 * - Anpassung an Benutzung von Tcl/Tk GUI
 *
 * Revision 1.5  1996/11/06  20:32:30  ellsiepe
 * Anpassung an Aenderungen im Modul Mesh
 *
 * Revision 1.4  1996/07/31  18:14:49  ellsiepe
 * Output(): Ueberschriten automatisch, interne Variablen ausgeben
 * Standard-Lastpfade aus Modul FEM
 * Pruefen von "outnode" mit Fehlermeldung
 * Neues Verfahren bei neuer Jacobi-Matrix: FemLearn()
 * Kommentare / TABs
 *
 * Revision 1.3  1996/05/16  12:46:43  ellsiepe
 * Beispiele fuer Verschiebungssteuerung, versch. Kraftwege,
 * verbesserte Ausgabe-Routine ueber Namen der Freiheitsgrade,
 * weniger globale Compiler-Flags
 *
 * Revision 1.3  1996/05/16  12:19:10  ellsiepe
 * Verschiebungssteuerung, verschiedene Beispiel-Kraftpfade,
 * verbesserte Ausgabe, weniger Compiler-Flags, Bandmatrix-Benutzung
 *
 * Revision 1.3  1996/05/16  12:00:03  ellsiepe
 * Verschiebungssteuerung, verschiedene Kraftpfad-Beispiele, etc.
 *
 * Revision 1.2  1996/03/28  17:25:34  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.1  1996/03/25  18:52:24  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: pandas.c,v 4.1 2001/02/22 08:44:41 ammann Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define MAX_VALUES	50

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include <stdio.h>			/* C-Bibliotheks-Funktionen	     */
#include <stdlib.h>
#include <unistd.h>
#include <pwd.h>

#include "daesolve.h"			/* PANDAS-Bibliotheks-Funktionen     */
#include "boundary.h"
#include "error.h"
#include "fem.h"
#include "files.h"
#include "macro.h"
#include "main.h"
#include "matrix.h"
#include "mesh.h"
#if	(DIM==2)
#include "me_nvb.h"
#endif  /* DIM==2 */
#include "me_ezz.h"
#include "tcltk.h"
#include "text.h"
#include "vector.h"

/* _________________________________________________________________________ */
/* alle einzubindenden Physik-Dateien zwischen hier...			     */
/* DO NOT DELETE THIS LINE BEGIN INCLUDE - mk-/debuglib depends on it	     */

#include "posihook.h"

#if	(DIM==2)
#include "poqiphas.h"
#include "posihook.h"
#elif	(DIM==3)
#include "posihook.h"
#endif  /* DIM */

/* DO NOT DELETE THIS LINE END INCLUDE - mk-/debuglib depends on it	     */
/* ...und hier einfuegen -> fuer mk-/debuglib (Abaqus) verfuegbar	     */
/* _________________________________________________________________________ */

/*===========================================================================*\
 *------------- Typedefs ----------------------------------------------------*
\*===========================================================================*/

typedef	enum
{
  BC_None,
  BC_Boundary,
  BC_ForceScale,
  BC_DisplScale,
  BC_Max

} TBCType;

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

static	__thread TBCType	bctype	= BC_Boundary;	/* Auswahl Randbedingungs-Auswertung?*/
static	__thread char   *bcname[]= { "None", "Boundary", "ForceScale", "DisplScale" };

					/* Ausgabe-Datei		     */
static	__thread TIndex	outnode = 0;		/* Ausgabe-Knoten fuer gnuplot	     */

#if	(DIM==2)
static	__thread TIndex	outedge = 0;		/* Ausgabe-Kante  fuer gnuplot	     */
static	__thread char   *outevar = NULL;		/* Ausgabe-Variable an Kante	     */
static	__thread TBool	outeneg = FALSE;	/* Ausgabe des negierten Wertes?     */
#elif	(DIM==3)
static  __thread TIndex  outsurf = 0;            /* Ausgabe-Oberflaeche fuer gnuplot  */
static  __thread TIndex  outsall = 0;        	/* Ausgabe-Oberflaeche fuer gnuplot  */
static  __thread char   *outsvar = NULL;         /* Ausgabe-Variable an Oberflaeche   */
static  __thread char   *outsvar2 = NULL;        /* Ausgabe-Variable an Oberflaeche   */
static  __thread char   *outsvar3 = NULL;        /* Ausgabe-Variable an Oberflaeche   */
static  __thread char   *outsvar4 = NULL;        /* Ausgabe-Variable an Oberflaeche   */
static  __thread TBool   outsneg = FALSE;        /* Ausgabe des negierten Wertes?     */
#endif	/* DIM */

static	__thread TBool	outvars = FALSE;	/* Ausgabe von internen Variablen?   */
static	__thread TIndex	outsave = 0;		/* Ausgabe Status alle n Schritte    */
static __thread TBool	outisv	= FALSE;        /* Ausgabe im ISVAS-Format?          */

static	__thread TBool	outres  = FALSE;	/* Ausgabe Residuum?		     */
static	__thread TBool	outjac  = FALSE;	/* Ausgabe Jacobimatrix?	     */

static	__thread TValue	atol_epl = 1e-4;	/* Absolute Toleranz Eps_pl	     */
static	__thread TValue	atol_lam = 1e-2;	/* Absolute Toleranz Lambda	     */
static	__thread TValue	atol_ci  = 2e-2;	/* Absolute Toleranz Eps_pl	     */
static	__thread TValue	atol_u	 = 1e-4;	/* Absolute Toleranz u		     */
static	__thread TValue	atol_p	 = 10.0;	/* Absolute Toleranz p		     */

static	__thread TBool	outuvars = FALSE;	/* Element Benutzerfelder-Ausgabe    */

static	__thread TBool	tecout	 = FALSE;	/* TecPlot-Ausgabe		     */
static	__thread TValue	tecsave	 = 0.0;		/* Tecplot alle n Schritte	     */

/*___ Parameter fuer Dynamen-Randbedingungen ________________________________*/
static  __thread TIndex  outdyname = 0;        	/* Oberflaeche der Spannungsintegrat.*/
static  __thread TValue  dynpoint1 = 0.;        	/* Bezugspunkt der Dyname   	     */
static  __thread TValue  dynpoint2 = 0.;        	/* Bezugspunkt der Dyname   	     */
static  __thread TValue  dynpoint3 = 0.;        	/* Bezugspunkt der Dyname   	     */

/*===========================================================================*\
 *------------- Static Prototypes -------------------------------------------*
\*===========================================================================*/

STATIC(	void,	StringToLower,	       (char	       *from,
					char	       *to));
STATIC(	void,	StringToUpper,	       (char	       *from,
					char	       *to));

#if	(DIM==2)
STATIC(	TValue,	IntegrateVarOrDof,     (char	       *varOrDof,
					TIndex		edgeMark));
#elif	(DIM==3)
STATIC(	TValue,	IntegrateVarOrDof,     (char	       *varOrDof,
					TIndex		surfMark));
STATIC(	TValue,	IntegrateWeightedVarOrDof, (char       *varOrDof,
					    TValue	refVal,
					    TIndex	XYZ,
					    TIndex	surfMark));
STATIC( void,	ComputeDynameAtDynpoint,   (TValue      dynpoint1,
					    TValue      dynpoint2,   
					    TValue      dynpoint3,   
					    TIndex      surfMark,
					    PVector	dyname));     
#endif	/* DIM */

STATIC(	TValue,	ForceScale,	       (TValue		t,
					TBool		apply));
STATIC(	TValue,	DisplScale,	       (TValue		t,
					TBool		apply));

STATIC(	void,	AppOutputStamp,	       (void));
STATIC(	void,	AppOutput,	       (PDaeData	data,
					TValue		t,
					PVector		y,
					PVector		yp));

STATIC(	void,	AppEvalBCs,	       (TValue		t));
STATIC(	void,	AppEvalICs,	       (PDaeData	data));
STATIC(	TBool,	AppResidual,	       (PInfo		info,
					TValue		t,
					PVector		y,
					PVector		yp,
					PVector        *r));
STATIC(	TBool,	AppJacobian,	       (PInfo		info,
					TValue		t,
					PVector		y,
					PVector		yp,
					TValue		factor,
					TIndex		select,
					PMatrix        *J));

STATIC(	void,	AppDaeIndex,	       (PInfo		info,
					TBool		qidx,
					PVector		idx));
STATIC(	void,	AppDaeAbstol,	       (PInfo		info,
					TBool		qtol,
					PVector		tol));

#ifdef	USE_ROW
/*============= Beginn Rosenbrock-Wanner-Verfahren (ROW): ALPHA-Status ======*/
STATIC(	TBool,	AppRowRHS,	       (PInfo		info,
					TValue		t,
					PVector		y,
					PVector		yp,
					PVector        *r));
STATIC(	TBool,	AppRowRHS2,	       (PInfo		info,
					TValue		t,
					PVector		y,
					PVector		yp,
					PVector        *r));
STATIC(	TBool,	AppRowDFT,	       (PInfo		info,
					TValue		t,
					PVector		y,
					PVector        *dft));
/*============= Ende Rosenbrock-Wanner-Verfahren (ROW): ALPHA-Status ========*/
#endif	/* USE_ROW */

STATIC(	int,	AppInitialize,	       (Tcl_Interp     *interp));

/*===========================================================================*\
 *------------- Boundary Conditions -----------------------------------------*
\*===========================================================================*/

#include "pandas.bc"			/* Randbedinungs-Code: BCInit()      */

/*===========================================================================*\
 *------------- Macro Definitions -------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*/
static	TBool	SetBound(char *arg, TMacroSetType type, Pointer data)
{
  TBool		ok = TRUE;
  int		i;

  Assert((type == MS_Bound), ("Falscher Typ"));

  /*	Erstmal versuchen, als Zahl zu lesen				     */

  ok = ((sscanf(arg, "%d" , &i) == 1)
     && (i > (int)BC_None) && (i < (int)BC_Max));

  /*	Sonst als String mit den vordefinierten Namen (bcname) vergleichen   */

  if (!ok)
    for (i=(int)BC_None + 1 ; i<(int)BC_Max ; i++)
      if ((ok = (strncasecmp(arg, bcname[i], strlen(arg)) == 0)))
	break;

  if (ok)
   *((TBCType *) data) = (TBCType)i;

  return ok;
}

static	void	ShowBound(char *out, TMacroSetType type, Pointer data)
{
  TBCType	bctype;

  Assert((type == MS_Bound), ("Falscher Typ"));

  bctype = *((TBCType *) data);
  sprintf(out, "%16s", bcname[(int)bctype]);
}

static	TBool	SaveBound(FILE *f, Pointer data, TBool binary)
{
  TIndex	i = (TIndex) *((TBCType *) data);
  return FileSaveIndex(f, &i, 1, binary);
}

static	TBool	LoadBound(FILE *f, Pointer data, TBool binary)
{
  TBool		ok;
  TIndex	i;

  ok = FileLoadIndex(f, &i, 1, binary);

  if (ok && (*((TBCType *)data) != (TBCType)i))
   *((TBCType *) data) = (TBCType)i;

  return ok;
}

static	TMacroSetClient BoundSetClient =
	{MS_Bound, SetBound, ShowBound, SaveBound, LoadBound};

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		String in Kleinbuchstaben umwandeln			     *
\*---------------------------------------------------------------------------*/
static	void	StringToLower(
char	       *from,
char	       *to)
{
  int		c;

  while ((c = *from++))
    *to++ = tolower(c);

  *to = '\0';
}

/*---------------------------------------------------------------------------*\
 *		String in Grossbuchstaben umwandeln			     *
\*---------------------------------------------------------------------------*/
static	void	StringToUpper(
char	       *from,
char	       *to)
{
  int		c;

  while ((c = *from++))
    *to++ = toupper(c);

  *to = '\0';
}

#if	(DIM==2)
/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : IntegrateVarOrDof					     *
 * 				- Element-Variable bzw. Freiheitsgrad	     *
 *				  am Rand integrieren			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : varOrDof  (i  ) - Ausgabe Variable bzw. Freiheitsgrad	     *
 *		edgeMark  (i  )	- Randmarkierung			     *
 *									     *
 * Return     : TValue		- Randintegralwert			     *
 *									     *
 * Revisions  : xx-xx-xx	- P.E.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TValue	IntegrateVarOrDof(
char	       *varOrDof,
TIndex		edgeMark)
{
  PVector	vnode = NULL;
  TBool		ok    = TRUE;
  TValue	boundVal, result;
  PElem		elem;
  PQuadrature	gauss;			/* Randquadraturformel		     */
  TCoord	global;			/* Globale Position des Gauss-Punkts */
  TCount	nodes;			/* Rand-Knotenzahl		     */
  TValue	value[MAX_VALUES];	/* Rand-Basisfunktionswerte	     */
  TCoord	deriv[MAX_VALUES];	/* Rand-Ableitungswerte (dummy)      */
  TValue	norm;			/* Norm in Substitution ||d(x,y)/du||*/
  TCount	bound_nodes;
  PValue	bound_value;
  TIndex	i, j, q;		/* Schleifenzaehler		     */

  result = ZERO;

  switch (MeshVarOrDofAtNodes(mesh_, varOrDof, &vnode))
  {
    case 1:
    case 2:
    {
      MeshEdgeEACH(mesh_, edge)
	if (edge->mark == edgeMark)
	{
	  elem = edge->elem[0];

	  /*___ Hole Rand-Quadraturformel ___________________________________*/

	  gauss = ShapeBound(elem->shape);	/* Rand-Quadraturformel      */

	  /*___ Fuehre Quadratur ueber alle Gauss-Punkte aus ________________*/

	  for (q=0 ; ok && q<gauss->count ; q++)
	  {
	    /*___ Werte Rand-Basisfunktionen am Gauss-Punkt aus _____________*/

	    ok = BoundEval(elem, !actconf_, edge->node,
			   gauss->point[q].local,
			   global, &norm, &nodes, value, deriv);

	    /*___ Berechne den Wert von DOF/VAR am Gauss-Punkt ______________*/

	    bound_nodes = BoundTrialNodes(elem->shape, 0);
	    bound_value = BoundTrialValue(elem, value, 0);

	    boundVal = ZERO;
	      for (j=0 ; j<bound_nodes ; j++)
		boundVal += bound_value[j]
			 * VectorGetVal(vnode, NodeGlobal(edge->node[j]));

	    /*___ Berechne das Randintegral _________________________________*/

	    result += boundVal * norm * gauss->point[q].weight;
	  }
	}
      MeshEdgeNEXT
    }
    break;

    default:
      Error((TXT("IntegrateVarOrDof: error in MeshVarOrDofAtNodes")));
    break;
  }
  
  VectorFree(vnode);

  return result;
}
#elif 	(DIM==3)
/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : IntegrateVarOrDof					     *
 * 				- Element-Variable bzw. Freiheitsgrad	     *
 *				  auf Randflaeche integrieren			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : varOrDof  (i  ) - Ausgabe Variable bzw. Freiheitsgrad	     *
 *		surfMark  (i  )	- Randflaechenmarkierung		     *
 *									     *
 * Return     : TValue		- Randintegralwert			     *
 *									     *
 * Revisions  : 21-12-99	- B.M.: erstellt auf Basis der 2-d Funktion  *
 *									     *
\*---------------------------------------------------------------------------*/

static  TValue  IntegrateVarOrDof(
char           *varOrDof,
TIndex          surfMark)
{
  PVector       vnode = NULL;
  TBool         ok    = TRUE;
  TValue        boundVal, result;
  PElem         elem;
  PQuadrature   gauss;                  /* Randquadraturformel               */
  TCoord        global;                 /* Globale Position des Gauss-Punkts */
  TCount        nodes;                  /* Rand-Knotenzahl                   */
  TValue        value[MAX_VALUES];      /* Rand-Basisfunktionswerte          */
  TCoord        deriv[MAX_VALUES];      /* Rand-Ableitungswerte (dummy)      */
  TValue        det;                    /* Jacobi-Determinante		     */
  TCount        bound_nodes;
  PValue        bound_value;
  TIndex        i, j, q;                /* Schleifenzaehler                  */  

#ifdef	TEST_AREA			/* Berechne Oberflaeche als Test     */
  TValue	area;

  area   = ZERO;
#endif	/* TEST_AREA */

  result = ZERO;

  switch (MeshVarOrDofAtNodes(mesh_, varOrDof, &vnode))
  {
    case 1:
    case 2:
    {
      MeshSurfEACH(mesh_, surf)
        if (surf->mark == surfMark)
        {
          elem = surf->elem[0];

          /*___ Hole Rand-Quadraturformel ___________________________________*/

          gauss = ShapeBound(elem->shape);      /* Rand-Quadraturformel      */

          /*___ Fuehre Quadratur ueber alle Gauss-Punkte aus ________________*/

          for (q=0 ; ok && q<gauss->count ; q++)
          {
            /*___ Werte Rand-Basisfunktionen am Gauss-Punkt aus _____________*/

            ok = BoundEval(elem, !actconf_, surf->node,
                           gauss->point[q].local,
                           global, &det, &nodes, value, deriv);

            /*___ Berechne den Wert von DOF/VAR am Gauss-Punkt ______________*/

            bound_nodes = BoundTrialNodes(elem->shape, 0);
            bound_value = BoundTrialValue(elem, value, 0);

            boundVal = ZERO;
              for (j=0 ; j<bound_nodes ; j++)
                boundVal += bound_value[j]
                         * VectorGetVal(vnode, NodeGlobal(surf->node[j]));

            /*___ Berechne das Randintegral _________________________________*/

            result += boundVal * det * gauss->point[q].weight;

#ifdef	TEST_AREA
            /*___ Berechne die Oberflaeche als Test _________________________*/

	    area += det * gauss->point[q].weight;	  
#endif	/* TEST_AREA */
          }
        }
      MeshSurfNEXT

#ifdef	TEST_AREA
      Message((">>>> Oberflaeche %d hat %g m^2", surfMark, area));
#endif	/* TEST_AREA */
    }
    break;

    default:
      Error(("IntegrateVarOrDof: Fehler in MeshVarOrDofAtNodes"));
    break;
  }

  VectorFree(vnode);
  
  return result;
}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : IntegrateWeightedVarOrDof				     *
 * 				- Element-Variable bzw. Freiheitsgrad	     *
 *				  gewichtet am Rand integrieren		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : varOrDof  (i  ) - Ausgabe Variable bzw. Freiheitsgrad	     *
 * 		refVal    (i  ) - Bezugspunkt fuer VarOrDof		     *
 * 		XYZ       (i  ) - Gewichtung von VarOrDof mit global[X,Y,Z]  *
 *		surfMark  (i  )	- Randmarkierung			     *
 *									     *
 * Return     : TValue		- Randintegralwert			     *
 *									     *
 * Revisions  : 15-02-10	- N.K.: erstellt			     *
 *									     *
\*---------------------------------------------------------------------------*/

static  TValue  IntegrateWeightedVarOrDof(
char           *varOrDof,
TValue		refVal,
TIndex		XYZ,
TIndex          surfMark)
{
  PVector       vnode = NULL;
  TBool         ok    = TRUE;
  TValue        boundVal, result;
  PElem         elem;
  PQuadrature   gauss;                  /* Randquadraturformel               */
  TCoord        global;                 /* Globale Position des Gauss-Punkts */
  TCount        nodes;                  /* Rand-Knotenzahl                   */
  TValue        value[MAX_VALUES];      /* Rand-Basisfunktionswerte          */
  TCoord        deriv[MAX_VALUES];      /* Rand-Ableitungswerte (dummy)      */
  TValue        det;                    /* Jacobi-Determinante		     */
  TCount        bound_nodes;
  PValue        bound_value;
  TIndex        i, j, q;                /* Schleifenzaehler                  */  
  TIndex	knotennummer;
  TValue	area;

  area   = ZERO;
  result = ZERO;

  switch (MeshVarOrDofAtNodes(mesh_, varOrDof, &vnode))
  {
    case 1:
    case 2:
    {
      /*___ BERECHNE die Oberfläche von surfMark ____________________________*/
      MeshSurfEACH(mesh_, surf)
        if (surf->mark == surfMark)
        {
          elem = surf->elem[0];

          /*___ Hole Rand-Quadraturformel ___________________________________*/

          gauss = ShapeBound(elem->shape);      /* Rand-Quadraturformel      */

          /*___ Fuehre Quadratur ueber alle Gauss-Punkte aus ________________*/

          for (q=0 ; ok && q<gauss->count ; q++)
          {
            /*___ Werte Rand-Basisfunktionen am Gauss-Punkt aus _____________*/

            ok = BoundEval(elem, !actconf_, surf->node,
                           gauss->point[q].local,
                           global, &det, &nodes, value, deriv);

            /*___ Berechne die Oberflaeche als Test _________________________*/

	    area += det * gauss->point[q].weight;	  

          }
        }
      MeshSurfNEXT

      /*___ BERECHNE das eigentliche Integral _______________________________*/
      MeshSurfEACH(mesh_, surf)
        if (surf->mark == surfMark)
        {
          elem = surf->elem[0];

          /*___ Hole Rand-Quadraturformel ___________________________________*/

          gauss = ShapeBound(elem->shape);      /* Rand-Quadraturformel      */

          /*___ Fuehre Quadratur ueber alle Gauss-Punkte aus ________________*/

          for (q=0 ; ok && q<gauss->count ; q++)
          {
            /*___ Werte Rand-Basisfunktionen am Gauss-Punkt aus _____________*/

            ok = BoundEval(elem, !actconf_, surf->node,
                           gauss->point[q].local,
                           global, &det, &nodes, value, deriv);

            /*___ Berechne den Wert von DOF/VAR am Gauss-Punkt ______________*/

            bound_nodes  = BoundTrialNodes(elem->shape, 0);
            bound_value  = BoundTrialValue(elem, value, 0);
	    
            boundVal = ZERO;
            
	    for (j=0 ; j<bound_nodes ; j++)
	    {
	      knotennummer = NodeGlobal(surf->node[j]);
              boundVal += bound_value[j]*VectorGetVal(vnode, knotennummer);
            }

            /*___ Ziehe den Referenzwert vom Integrand ab ___________________*/

	    boundVal = boundVal - refVal/area;

            /*___ Berechne das Randintegral _________________________________*/

            result += global[XYZ] * boundVal * det * gauss->point[q].weight;

          }
        }
      MeshSurfNEXT

    }
    break;

    default:
      Error(("IntegrateWeightedVarOrDof: Fehler in MeshVarOrDofAtNodes"));
    break;
  }

  VectorFree(vnode);
  
  return result;
}

// /*---------------------------------------------------------------------------*\
//  *									     *
//  * Name       : ComputeDynameAtDynpoint				             *
//  * 			- Integriert den Spannungsvektor einer 	             *
//  *			  Oberflaeche und gibt die Dyname (R,M) zurueck	     *
//  *									     *
//  *---------------------------------------------------------------------------*
//  *									     *
//  * Parameter  : dynpoint1 (i  ) - Bezugspunkt in 1-Richtung fuer VarOrDof    *
//  * 		dynpoint2 (i  ) - Bezugspunkt in 2-Richtung fuer VarOrDof    *
//  * 		dynpoint3 (i  ) - Bezugspunkt in 3-Richtung fuer VarOrDof    *
//  *		surfMark  (i  )	- Randmarkierung			     *
//  *		dyname    (  o)	- Res. Kraft, Moment: [R1,R2,R3,M1,M2,M3]    *
//  *									     *
//  * Return     : void							     *
//  *									     *
//  * Revisions  : 24-02-10	- N.K.: erstellt			     *
//  *									     *
// \*---------------------------------------------------------------------------*/

// static  void  ComputeDynameAtDynpoint(
// TValue          dynpoint1,
// TValue          dynpoint2,
// TValue          dynpoint3,
// TIndex          surfMark,
// PVector		dyname)
// {
//   PTensor	cauchy_stress;
//   PTensor	surf_normal;
//   PTensor	surf_stress;
//   PTensor	lever_arm;
//   PTensor	tmp_stress;
//   PTensor	tmp_moment;
//   PTensor	tmp_tensor;
//   TCoord	n;
//   TBool		ok = TRUE;
//   PElem         elem;
//   PQuadrature   gauss;                  /* Randquadraturformel               */
//   TCoord        global;                 /* Globale Position des Gauss-Punkts */
//   TCount        nodes;                  /* Rand-Knotenzahl                   */
//   TValue        value[MAX_VALUES];      /* Rand-Basisfunktionswerte          */
//   TCoord        deriv[MAX_VALUES];      /* Rand-Ableitungswerte (dummy)      */
//   TValue        det;                    /* Jacobi-Determinante		     */
//   TCount        bound_nodes;
//   PValue        bound_value;
//   TIndex        j, q;                	/* Schleifenzaehler                  */  

//   /*___ Allokiere Speicher für diverses Zeugs _______________________________*/
  
//   cauchy_stress	= TensorNew(DIM, 2);   	/* Cauchy Stress		     */
//   surf_normal 	= TensorNew(DIM, 1);	/* Oberflächennormalenvektor         */
//   surf_stress 	= TensorNew(DIM, 1);	/* Oberfläcenspannungsvektor         */
//   lever_arm 	= TensorNew(DIM, 1);	/* Hebelarm vom dynpoint zum GP      */
//   tmp_stress    = TensorNew(DIM, 1);    /* Temporärer Spannungsvek. am GP    */
//   tmp_moment    = TensorNew(DIM, 1);    /* Temporärer Momentensp.-Vek. am GP */
//   tmp_tensor    = TensorNew(DIM, 2);    /* Hilfsgrösse			     */

// //  VectorZero(dyname);

//   MeshSurfEACH(mesh_, surf)
//     if (surf->mark == surfMark)
//     {
//       elem = surf->elem[0];

//       /* Hole Rand-Quadraturformel 					     */
//       gauss = ShapeBound(elem->shape);

//       /* Berechne den Normalenvektor auf Oberfläche surfMark		     */
//       if (!BoundCalcNormal(surf, n))
//       {
// 	n[X] = 0.0;
// 	n[Y] = 0.0;
// 	n[Z] = 1.0;
// 	Error(("ComputeDynameAtDynpoint: Fehler beim Normalenvektor"));
// 	Error((" >> Standardwert von n = [0,0,1] wurde gesetzt"));
//       }

//       TensorSetVal1(surf_normal, 1, n[X]);
//       TensorSetVal1(surf_normal, 2, n[Y]);
//       TensorSetVal1(surf_normal, 3, n[Z]);

//       /*___ Fuehre Quadratur ueber alle Gauss-Punkte aus ____________________*/

//       for (q=0 ; ok && q<gauss->count ; q++)
//       {
//         /* Werte Rand-Basisfunktionen am Gauss-Punkt aus 		     */
//         ok = BoundEval(elem, !actconf_, surf->node,
//                        gauss->point[q].local,
//                        global, &det, &nodes, value, deriv);

//         bound_nodes  = BoundTrialNodes(elem->shape, 0);	/* Wieviele Knoten?  */
//         bound_value  = BoundTrialValue(elem, value, 0);	/* Testfunktionen    */

//         /*___ Berechne Spannungsvektor am Gauss-Punkt der Fläche surfMark ___*/

// 	TensorZero(surf_stress);
// 	for (j=0 ; j<bound_nodes ; j++)
// 	{
// 	  /* Setze den Cauchy-Spynnungstensor am Knoten */
// 	  TensorSetVal2(cauchy_stress,1,1, 
// 	  		NodeCalcVar(surf->node[j], -1, "SIG11"));
// 	  TensorSetVal2(cauchy_stress,2,2, 
// 	  		NodeCalcVar(surf->node[j], -1, "SIG22"));
// 	  TensorSetVal2(cauchy_stress,3,3, 
// 	  		NodeCalcVar(surf->node[j], -1, "SIG33"));
// 	  TensorSetVal2(cauchy_stress,1,2, 
// 	  		NodeCalcVar(surf->node[j], -1, "SIG12"));
// 	  TensorSetVal2(cauchy_stress,1,3, 
// 	  		NodeCalcVar(surf->node[j], -1, "SIG13"));
// 	  TensorSetVal2(cauchy_stress,2,3, 
// 	  		NodeCalcVar(surf->node[j], -1, "SIG23"));
// 	  TensorSetVal2(cauchy_stress,2,1,TensorGetVal2(cauchy_stress, 1, 2));
// 	  TensorSetVal2(cauchy_stress,3,1,TensorGetVal2(cauchy_stress, 1, 3));
// 	  TensorSetVal2(cauchy_stress,3,2,TensorGetVal2(cauchy_stress, 2, 3));
	  
// 	  /* Berechne Spannungsvektor am Knoten				     */
// 	  TensorMlt1(cauchy_stress, surf_normal, tmp_stress);
	  
// 	  /* FEM-mäßge Berechnung des Spannungsvektors über Summe(phi_i*t_i) */
// 	  TensorAddMltS1(bound_value[j], tmp_stress, surf_stress, surf_stress);
//         }

// 	/* Berechne Hebelarm vom Reduktionspunkt dynpoint zum GP	     */
// 	TensorSetVal1(lever_arm, 1, global[X] - dynpoint1);
// 	TensorSetVal1(lever_arm, 2, global[Y] - dynpoint2);
// 	TensorSetVal1(lever_arm, 3, global[Z] - dynpoint3);
	
// 	/* Berechen Kreuzprodukt: r x t = E3(r dyadisch t)      	     */
// 	TensorDyadic(lever_arm, surf_stress, tmp_tensor);
// 	TensorE3Mlt2(tmp_tensor, tmp_moment);

//         /* Berechne das Randintegral durch Quadratur			     */
// 	TensorMltS(surf_stress, det * gauss->point[q].weight, surf_stress);
// 	TensorMltS(tmp_moment,  det * gauss->point[q].weight, tmp_moment);

// 	VectorAddVal(dyname, 1, TensorGetVal1(surf_stress, 1));
// 	VectorAddVal(dyname, 2, TensorGetVal1(surf_stress, 2));
// 	VectorAddVal(dyname, 3, TensorGetVal1(surf_stress, 3));

// 	VectorAddVal(dyname, 4, TensorGetVal1(tmp_moment, 1));
// 	VectorAddVal(dyname, 5, TensorGetVal1(tmp_moment, 2));
// 	VectorAddVal(dyname, 6, TensorGetVal1(tmp_moment, 3));
//       }
//     }
//   MeshSurfNEXT

//   /* Speicher wieder Freigeben						     */
//   TensorFree(cauchy_stress);
//   TensorFree(surf_normal);  
//   TensorFree(surf_stress);  
//   TensorFree(lever_arm);    
//   TensorFree(tmp_stress);   
//   TensorFree(tmp_moment);   
//   TensorFree(tmp_tensor);   

// }
#endif	/* DIM */

#define T0	fpathparam[0]		/* Symbolische Abkuerzungen	     */
#define S0	fpathparam[1]
#define T1	fpathparam[2]
#define S1	fpathparam[3]
#define A	fpathparam[4]
#define B	fpathparam[5]

/*---------------------------------------------------------------------------*\
 *		Auessere Kraft je nach Zeit skalieren: f(t)		     *
\*---------------------------------------------------------------------------*/
static	TValue	ForceScale(
TValue		t,
TBool		apply)
{
  TValue	s, dsdt;
  TIndex	fpathselect;
  TValue	fpathparam[6];

  /*___ Eingestellten Lastpfad und -parameter holen _________________________*/

  FemForceGetParams(&fpathselect, fpathparam);

  /*___ Benutzerdefinierter Lastpfad? Dann selbst machen! ___________________*/

  if (fpathselect == 0)			/* benutzerdefiniert?		     */
  {
    /*
     * Hier muss der eigene Lastpfad programmiert werden!
     * (es koennen die Parameter T0,S0,T1,S1,A,B verwendet werden!)
     */

/*
    if (t < T0)
      s = S0 / T0 * t, dsdt = S0 / T0;
    else
      s = 0.0,	       dsdt = 0.0;
*/

    /*___ Beispiel fuer Kraftsteuerung: Balken ______________________________*/

    if (t <= T1)			/* von 0 bis 6s Verschiebung steuern */
    {
      if (t < T0)
      {
	s    =	6.0/pow(T0,5) * pow(t,5)
	     - 15.0/pow(T0,4) * pow(t,4)
	     + 10.0/pow(T0,3) * pow(t,3);

	dsdt = 30.0/pow(T0,5) * pow(t,4)
	     - 60.0/pow(T0,4) * pow(t,3)
	     + 30.0/pow(T0,3) * pow(t,2);
      }
      else
      {
	s    = 1.0;
	dsdt = 0.0;
      }

      s    *= S0;
      dsdt *= S0;
    }
    else				/* ab 6s Versch.vorgaben wegnehmen   */
    {
      s    = 0.0;
      dsdt = 0.0;

      if (apply)
      {
	DofEACH(dof)
	  if (DofType(dof) == DT_F && DofAssign(dof) != 0.0)
	    DofType(dof) = DT_None;
	DofNEXT
      }
    }
  }
  else
  {
    s = FemForceScale(t, FALSE);	/* Standard-Lastpfade		     */

    if (mainDaeData_.type == TM_ROW)
      Warning((TXT("ForceScale: time derivative of b.c. missing (ROW)!")));

    dsdt = 0.0;
  }

  if (apply)				/* Skalierung wirklich anwenden?     */
  {
    Message(("ForceScale: t=%f, s=%f", t, s));
    OutputXY(X_COUNTS, Y_LOAD, ("%11.4G", s));

    DofEACH(dof)
      if (DofType(dof) == DT_F)
      {
	DofDelta(dof) = s    * DofAssign(dof);
	DofDeriv(dof) = dsdt * DofAssign(dof);
      }
    DofNEXT
  }

  return s;
}

/*---------------------------------------------------------------------------*\
 *		Verschiebung je nach Zeit t setzen: u(t)		     *
\*---------------------------------------------------------------------------*/
static	TValue	DisplScale(
TValue		t,
TBool		apply)
{
  TValue	s, dsdt;
  TIndex	fpathselect;
  TValue	fpathparam[6];

  /*___ Eingestellten Verschiebungspfad und -parameter holen ________________*/

  FemForceGetParams(&fpathselect, fpathparam);

  /*___ Benutzerdefinierter Verschiebungspfad? Dann selbst machen! __________*/

  if (fpathselect == 0)			/* benutzerdefiniert?		     */
  {
    /*
     * Hier muss der eigene Verschiebungspfad programmiert werden!
     * (es koennen die Parameter T0,S0,T1,S1,A,B verwendet werden!)
     */

/* Alt:
    if	    (t < 5.0)
      s = 2.0*t;
    else if (t < 10.0)
      s = 10.0;
    else if (t < 15.0)
      s = 2.0*(t-10.0) + 10.0;
    else if (t < 20.0)
      s = 20.0;
    else if (t < 25.0)
      s = 2.0*(t-20.0) + 20.0;
    else if (t < 30.0)
      s = 30.0;
    else if (t < 40.0)
      s =-3.0*(t-30.0) + 30.0;
    else
      s = 0.0;
*/

/*
    if	    (t <  40.0)
      s =	 0.5*t;
    else if (t < 100.0)
      s = 20.0;
    else if (t < 110.0)
      s = 20.0 + 0.5*(t-100.0);
    else if (t < 140.0)
      s = 25.0;
    else if (t < 150.0)
      s = 25.0 + 0.5*(t-140.0);
    else
      s = 30.0;
*/

    /*___ Beispiel fuer Verschiebungssteuerung: Balken ______________________*/

    if (t <= T1)			/* von 0 bis 6s Verschiebung steuern */
    {
      if (t < T0)
      {
	s    =	6.0/pow(T0,5) * pow(t,5)
	     - 15.0/pow(T0,4) * pow(t,4)
	     + 10.0/pow(T0,3) * pow(t,3);

	dsdt = 30.0/pow(T0,5) * pow(t,4)
	     - 60.0/pow(T0,4) * pow(t,3)
	     + 30.0/pow(T0,3) * pow(t,2);
      }
      else
      {
	s    = 1.0;
	dsdt = 0.0;
      }
    }
    else				/* ab 6s Versch.vorgaben wegnehmen   */
    {
      s    = 0.0;
      dsdt = 0.0;

      if (apply)
      {
	DofEACH(dof)
	  if (DofType(dof) == DT_U && DofAssign(dof) != 0.0)
	    DofType(dof) = DT_None;
	DofNEXT
      }
    }
  }
  else
  {
    s = FemForceScale(t, FALSE);	/* Standard-Lastpfade		     */

    if (mainDaeData_.type == TM_ROW)
      Warning((TXT("DisplScale: time derivative of b.c. missing (ROW)!")));

    dsdt = 0.0;
  }

  if (apply)				/* Skalierung wirklich anwenden?     */
  {
    Message(("DisplScale: t=%f, s=%f", t, s));
    OutputXY(X_COUNTS, Y_LOAD, ("%11.4G", s));

    DofEACH(dof)
      if (DofType(dof) == DT_U)
      {
	DofDelta(dof) = s    * DofAssign(dof);
	DofDeriv(dof) = dsdt * DofAssign(dof);
      }
    DofNEXT
  }

  return s;
}

#undef	T0				/* Abkuerzungen nicht mehr gebraucht */
#undef	S0
#undef	T1
#undef	S1
#undef	A
#undef	B

/*---------------------------------------------------------------------------*\
 *		AppOutputStamp	- "Stempel" in die Ausgabe-Datei schreiben   *
\*---------------------------------------------------------------------------*/
static	void	AppOutputStamp(void)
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

  /*___ Schreibe "Stempel" __________________________________________________*/

  MainOutput("# File generated by PANDAS at %s\n"
	     "# Date   : %s\n"
	     "# User   : %s (%s)\n#\n"
	     "# Problem: %s\n",
	     hostname, today, username, userlong, mesh_->name);
}

/*---------------------------------------------------------------------------*\
 *------------- Ausgabefunktion AppOutput() ist in pandas.bc ----------------*
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
 *		Auswertung der Randbedingungen zur Zeit t		     *
\*---------------------------------------------------------------------------*/
static	void	AppEvalBCs(
TValue		t)
{
  static __thread TValue t_last = -1.0;

  Message((TXT("Evaluation of boundary conditions (b.c.)")));

  /*___ Auswertung der Randbedingungen je nach Variable "bctype" ____________*/

#ifdef NEVER
#if	(DIM==3)
  if (bctype == BC_Boundary)
  {
    Error((TXT("3D: bc=Boundary not implemented\n" \
               "\t\t\t ==> using bc=ForceScale, see \"fpath\":")));
    MacroRunMode(MM_Default, "fpath", FALSE);
    bctype = BC_ForceScale;
  }
#endif	/* DIM==3 */
#endif	/* NEVER */

  if (bctype == BC_Boundary && boundary_ == NULL)
  {
    Error((TXT("AppEvalBCs: bc=Boundary impossible (no GEOMETRY file)\n" \
               "\t\t\t ==> using bc=ForceScale, see \"fpath\":")));
    MacroRunMode(MM_Default, "fpath", FALSE);
    bctype = BC_ForceScale;
  }

  switch (bctype)
  {
    case BC_Boundary:
      if (t_last != t)
      {
	NodeEACH(node)
	  BoundaryCondEval(node, t);
	NodeNEXT

	t_last = t;
      }
    break;
    
    case BC_ForceScale:
      (void) ForceScale(t, TRUE);
    break;
    
    case BC_DisplScale:
      (void) DisplScale(t, TRUE);
    break;

    default:
      Fatal((TXT("INTERNAL ERROR: bc=%d unknown"), (int)bctype));
    break;
  }
}

/*---------------------------------------------------------------------------*\
 *		Anfangsbedingungen fuer den DAE-L"oser (+ DOF Markierungen)  *
\*---------------------------------------------------------------------------*/
static	void	AppEvalICs(
PDaeData	data)
{
  int		result, r;
  TCount	error_nodes = 0;
  TCount	padef_nodes = 0;
  TCount	undef_nodes = 0;

  Message1((TXT("Evaluation of initial conditions (i.c.)")));

  result = IC_Ok;
  NodeEACH(node)
    r = InitialCondEval(node);
    if (r != IC_Ok)
    {
      result |= r;
      if (r & IC_EvalError       ) error_nodes++;
      if (r & IC_PartiallyDefined) padef_nodes++;
      if (r & IC_NotDefined      ) undef_nodes++;
    }
  NodeNEXT

  if (result == IC_Ok)
    Message1((TXT(" defined i.c. at all nodes!")));
  else
  {
    if (result & IC_EvalError)
      Message1((TXT(" error evaluating i.c. at %d nodes!"),
		error_nodes));
    if (result & IC_PartiallyDefined)
      Message1((TXT(" partially defined i.c. at %d nodes!"),
		padef_nodes));
    if (result & IC_NotDefined)
      Message1((TXT(" undefined i.c. at %d nodes ==> zero i.c.! (lin./quad. ansatz?)"),
		undef_nodes));
  }

  /*___ Neu: Freiheitsgrade markieren  ______________________*/

  Message1((TXT("Evaluation of DOF marks")));

  NodeEACH(node)
    if(!BoundaryCondMarkEval(node))
      Error((TXT("AppEvalICs: error evaluating DOF marks at node %d"),
                 node->number));
  NodeNEXT
}

/*---------------------------------------------------------------------------*\
 *		Residuum fuer den DAE-L"oser                                 *
\*---------------------------------------------------------------------------*/
static	TBool	AppResidual(
PInfo		info,
TValue		t,
PVector		y,
PVector		yp,
PVector        *r)
{
  TBool		ok;

  /*___ Auswertung der Randbedingungen zur Zeit t ___________________________*/

  AppEvalBCs(t);

  /*___ Auswertung des Residuums (ortsdiskrete schwache Formulierung) _______*/

  //info->flags |= IF_DofsUpdate;
  ok = FemResidual(info, t, y, yp, r);

  /*___ Ausgabe des Residuums falls gewuenscht ______________________________*/

  if (outres && ok)
  {
    TIndex	d;
    Message(("*******************************************"));
    Message((TXT("AppResidual: residual at time t=%10.3f"), t));
    NodeEACH(node)
      d = 1;
      NodeDofEACH(node, dof)
	Message(("EQ %4d, ND %4d, T: %x, DOF %d: %g",
		 dof->number, node->global, DofType(dof),
		 d, VectorGetVal(*r, dof->number)));
	d++;
      NodeDofNEXT
    NodeNEXT
    Message(("*******************************************"));
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Tangente fuer den DAE-L"oser                                 *
\*---------------------------------------------------------------------------*/
static	TBool	AppJacobian(
PInfo		info,
TValue		t,
PVector		y,
PVector		yp,
TValue		factor,
TIndex		select,
PMatrix        *J)
{
  TBool		ok = TRUE;

  /*___ Evtl. Matrix neu anlegen und Besetzungsstruktur "lernen" ____________*/

  if (!MatrixValid(*J))
    ok = FemLearn(info, t, y, yp, info->data->newton.linpar.matrix, J);

  /*___ Auswertung der Jacobimatrix (Linearisierung ortsdiskr. schw. F.) ____*/

  ok = ok && FemTangent(info, t, y, yp, factor, select, J);

  /*___ Ausgabe der Jacobimatrix falls gewuenscht ___________________________*/

  if (outjac && ok)
  {
    int		i, j, n;
    double	val;
    n = MatrixCols(*J);
    Message(("*************************************************"));
    Message((TXT("AppJacobian: jacobian matrix at time t=%10.3f"), t));
    for (i=1 ; i<=n ; i++)
    {
      Message((TXT("================ row i=%d ================="), i));
      for (j=1 ; j<=n ; j++)
      {
        val = MatrixGetVal(*J, i, j);
	if (val != 0.0)
	  Message((TXT("column j=%4d: %16.9E"), j, val));
      }
    }
    Message(("*************************************************"));
  }

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Indizes der GLn fuer den DAE-L"oser                          *
\*---------------------------------------------------------------------------*/
static	void	AppDaeIndex(
PInfo		info,
TBool		qidx,
PVector		idx)
{
  PVarDef	vardef;
  PVarDef	vardef2;
  TCount	count;
  TIndex	q;
  TIndex	i;
  TIndex	d;
  PValue	mat;
  PMatDef	matdef;
  TBool		visco;

  if (qidx)				/* Fall 1: Interne Variablen Q	     */
  {
    Message((TXT("AppDaeIndex: set DAE index of history variables:\n\t\t\t"
	         "elastoplasticity: index 2 in Lambda equation\n\t\t\t"
	         " viscoplasticity: index 1 in Lambda equation\n\t\t\t"
		 " viscoelasticity: index 0 in evolution equations")));

    /*___ Gehe alle Elemente durch __________________________________________*/

    ElemEACH(elem)
      /*___ Suche die History-Variable CI11_1 ("inelast. Def.ten.") _________*/

      vardef2 = PhysVarFromId(elem->phys->type, "CI11_1");
      if (vardef2 != NULL && vardef2->hist)
      {
	mat = ElemMaterial(elem);

	if (mat != NULL)
	{
	  /*___ Pruefe, ob Viskoelastizitaet eingeschaltet ist ______________*/

	  visco  = TRUE;

	  /*	Materialparameter "visel": neue Elemente (Poshfivl ...)      */
	  matdef = PhysMatFromId(elem->phys->type, "visel");
	  if (matdef != NULL && FABS(mat[matdef->index]) < MACHEPS)
	    visco = FALSE;

	  /*___ Trage an allen Gauss-Punkten den DAE-Index ein ______________*/

	  count  = ElemGaussCount(elem, 0);
	  for (q=0 ; q<count ; q++)
	  {
	    i = (ElemHistOld(elem,q) - info->data->vec.q->ve)
	      + vardef2->index+1;
	    if (visco)
	    {
	      VectorSetVal(idx, i, 0.0);	/*  viskoelastisch: Index 0  */
	      Debug(("Gleichung fuer Q[%4d] hat DAE-Index 0", i));
	    }
	  }
	}
      }

      /*___ Suche die History-Variable LAMPL ("lambda plastisch") ___________*/

      vardef = PhysVarFromId(elem->phys->type, "LAMPL");
      if (vardef != NULL && vardef->hist)
      {
	mat = ElemMaterial(elem);

	if (mat != NULL)
	{
	  /*___ Pruefe, ob Viskoplastizitaet eingeschaltet ist ______________*/

	  visco  = TRUE;

	  /*	Materialparameter "visco": alte Elemente (Po??levp ...)      */
	  matdef = PhysMatFromId(elem->phys->type, "visco");
	  if (matdef != NULL && FABS(mat[matdef->index]) < MACHEPS)
	  {
	    visco = FALSE;
	  }
	  else
	  {
	    /*	  Materialparameter "eta": neue Elemente (SolMises ...)      */
	    matdef = PhysMatFromId(elem->phys->type, "eta");
	    if (matdef != NULL && FABS(mat[matdef->index]) < MACHEPS)
	    {
	      visco = FALSE;
	    }
	  }

	  /*___ Trage an allen Gauss-Punkten den DAE-Index ein ______________*/

	  count  = ElemGaussCount(elem, 0);
	  for (q=0 ; q<count ; q++)
	  {
	    i = (ElemHistOld(elem,q) - info->data->vec.q->ve)
	      + vardef->index+1;
	    if (visco)
	    {
	      VectorSetVal(idx, i, 1.0);	/*  viskoplastisch: Index 1  */
	      Debug(("Gleichung fuer Q[%4d] hat DAE-Index 1", i));
	    }
	    else
	    {
	      VectorSetVal(idx, i, 2.0);	/* elastoplastisch: Index 2  */
	      Debug(("Gleichung fuer Q[%4d] hat DAE-Index 2", i));
	    }
	  }
	}
      }
    ElemNEXT
  }
  else					/* Fall 2: Freiheitsgrade U	     */
  {
    Message((TXT("AppDaeIndex: set DAE index of d.o.f.'s:\n\t\t\t"
	         "pore-pressure: index 1, seepage velocity: index 1")));

    /*___ Gehe alle Knoten durch ____________________________________________*/

    NodeEACH(node)
      /*___ Suche den Freiheitsgrad P (Porenfluiddruck) _____________________*/

      d = ShapeDofFromId(node->elem->data->shape, "P");
      if (d >= 0 && d < NodeDofs(node))
      {
	if ((i = NodeDofNumber(node, d)) > 0)
	{
	  VectorSetVal(idx, i, 1.0);
	  Debug(("Gleichung fuer U[%4d] hat DAE-Index 1", i));
	}
      }

      /*___ Suche den Freiheitsgrad W_X (Sickergeschwindigkeit) _____________*/

      d = ShapeDofFromId(node->elem->data->shape, "W_X");
      if (d >= 0 && d < NodeDofs(node))
      {
	if ((i = NodeDofNumber(node, d)) > 0)
	{
	  VectorSetVal(idx, i, 1.0);
	  Debug(("Gleichung fuer U[%4d] hat DAE-Index 1", i));
	}
      }

      /*___ Suche den Freiheitsgrad W_Y (Sickergeschwindigkeit) _____________*/

      d = ShapeDofFromId(node->elem->data->shape, "W_Y");
      if (d >= 0 && d < NodeDofs(node))
      {
	if ((i = NodeDofNumber(node, d)) > 0)
	{
	  VectorSetVal(idx, i, 1.0);
	  Debug(("Gleichung fuer U[%4d] hat DAE-Index 1", i));
	}
      }

#if	(DIM == 3)
      /*___ Suche den Freiheitsgrad W_Z (Sickergeschwindigkeit) _____________*/

      d = ShapeDofFromId(node->elem->data->shape, "W_Z");
      if (d >= 0 && d < NodeDofs(node))
      {
	if ((i = NodeDofNumber(node, d)) > 0)
	{
	  VectorSetVal(idx, i, 1.0);
	  Debug(("Gleichung fuer U[%4d] hat DAE-Index 1", i));
	}
      }
#endif	/* DIM == 3 */      
    NodeNEXT
  }
}

/*---------------------------------------------------------------------------*\
 *		Absolute Toleranzen der GLn fuer den DAE-L"oser              *
\*---------------------------------------------------------------------------*/
static	void	AppDaeAbstol(
PInfo		info,
TBool		qtol,
PVector		tol)
{
  TCount	n;
  TIndex	i, j;			/* Schleifenzaehler		     */
  TVarDefArray	vararr;			/* Feld       interne Variablen      */
  PVarDef	vardef;			/* Definition interne Variable	     */
  TIndex	d, dof_p;		/* Lokale Freiheitsgrad-Nummern      */
  TCount	count;
  TIndex	q;

  if (qtol)				/* Fall 1: Interne Variablen Q	     */
  {
    Message((TXT("AppDaeAbstol: set abs. tol. for history variables:\n\t\t\t"
	         "plastic strain: %g,\n\t\t\t"
		 "plastic Lambda: %g,\n\t\t\t"
		 "inel. def. C_I: %g"),
	     atol_epl, atol_lam, atol_ci));

    /*___ Gehe alle Elemente durch __________________________________________*/

    ElemEACH(elem)

      /*___ Gehe alle Variablen durch _______________________________________*/

      vararr = elem->phys->var;
      for (j=0 ; j<ArrayUsed(vararr) ; j++)
      {
	vardef = &ArrayAt(vararr, j);

	if (vardef != NULL && vardef->hist)
	{
	  /*___ Trage an allen Gauss-Punkten die abs. Tol. ein ______________*/

	  count = ElemGaussCount(elem, 0);
	  for (q=0 ; q<count ; q++)
	  {
	    i = (ElemHistOld(elem,q) - info->data->vec.q->ve)
	      + vardef->index+1;
	    if (strcasecmp(vardef->name, "LAMPL") == 0)
	    {
	      VectorSetVal(tol, i, atol_lam);
	      Debug(("Gleichung fuer Q[%4d] hat abs. Tol. %g", i, atol_lam));
	    }
	    else if (strcasecmp(vardef->name, "CI11_1") == 0)
	    {
	      VectorSetVal(tol, i, atol_ci);
	      Debug(("Gleichung fuer Q[%4d] hat abs. Tol. %g", i, atol_ci));
	    }
	    else
	    {
	      VectorSetVal(tol, i, atol_epl);
	      Debug(("Gleichung fuer Q[%4d] hat abs. Tol. %g", i, atol_epl));
	    }
	  }
	}
      }
    ElemNEXT
  }
  else					/* Fall 2: Freiheitsgrade U	     */
  {
    Message((TXT("AppDaeAbstol: set abs. tol. for d.o.f.'s:\n\t\t\t"
	         "displacements: %g, pore-pressure: %g"),
	     atol_u, atol_p));

    /*___ Gehe alle Knoten durch ____________________________________________*/

    NodeEACH(node)
      /*___ Suche den Freiheitsgrad P (Porenfluiddruck) _____________________*/

      dof_p = ShapeDofFromId(node->elem->data->shape, "P");

      /*___ Gehe alle Freiheitsgrade durch __________________________________*/

      d = 0;
      NodeDofEACH(node, dof)
	if ((i = DofNumber(dof)) > 0)
	{
	  if (d == dof_p)
	  {
	    VectorSetVal(tol, i, atol_p);
	    Debug(("Gleichung fuer U[%4d] hat abs. Tol. %g",
		   i, atol_p));
	  }
	  else
	  {
	    VectorSetVal(tol, i, atol_u);
	    Debug(("Gleichung fuer U[%4d] hat abs. Tol. %g",
		   i, atol_u));
	  }
	}
	d++;
      NodeDofNEXT
    NodeNEXT
  }
}

#ifdef	USE_ROW		/*===== ACHTUNG, ALPHA-CODE, NICHT GETESTET!!! ======*/

/*---------------------------------------------------------------------------*\
 *		Rechte Seite fuer den ROW-DAE-L"oser                         *
\*---------------------------------------------------------------------------*/
static	TBool	AppRowRHS(
PInfo		info,
TValue		t,
PVector		y,
PVector		yp,
PVector        *r)
{
  /*___ Auswertung der Randbedingungen zur Zeit t ___________________________*/

  AppEvalBCs(t);

  /*___ Auswertung der rechten Seite bei ROW-Verfahren ______________________*/

  info->flags |= IF_DofsUpdate;

  return FemRowRHS(info, t, y, yp, r);
}

/*---------------------------------------------------------------------------*\
 *		Rechte Seite fuer den ROW-DAE-L"oser                         *
\*---------------------------------------------------------------------------*/
static	TBool	AppRowRHS2(
PInfo		info,
TValue		t,
PVector		y,
PVector		yp,
PVector        *r)
{
 static __thread PVector zero = NULL;
 static __thread PVector negf = NULL;
  TBool		ok;

  if (zero == NULL)
  {
    zero = VectorNew(y->n);
    VectorZero(zero);
  }

  ok = AppResidual(info, t, y, yp  ,  r   )
    && AppResidual(info, t, y, zero, &negf);

  if (ok)
    *r = VectorAddS(*r, -2.0, negf, *r);

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Zeitableitung der RB fuer den ROW-DAE-L"oser                 *
\*---------------------------------------------------------------------------*/
static	TBool	AppRowDFT(
PInfo		info,
TValue		t,
PVector		y,
PVector        *dft)
{
  TBool		ok;

#define EVER
#ifdef	EVER
  /*___ Auswertung der Randbedingungen zur Zeit t ___________________________*/

  AppEvalBCs(t);

  /*___ Berechnen der Zeitableitung der Randbedingungen _____________________*/

  *dft = VectorResize(*dft, y->n);

  NodeEACH(node)
    NodeDofEACH(node, dof)
      switch (DofType(dof))
      {
	case DT_F: VectorSetVal(*dft, dof->number, -DofDeriv(dof)); break;
	case DT_U: VectorSetVal(*dft, dof->number, -DofDeriv(dof)); break;
	default:   VectorSetVal(*dft, dof->number, 0.0		 ); break;
      }
    NodeDofNEXT
  NodeNEXT

  ok = TRUE;
#endif	/* EVER */

#ifdef	NEVER
 static __thread PVector zero = NULL;
 static __thread PVector res  = NULL;
  TValue	eps  = 1e-6;

  if (zero == NULL)
  {
    zero = VectorNew(y->n);
    res  = VectorNew(y->n);
    VectorZero(zero);
  }

  info->flags |= IF_DofsUpdate;

  ok = AppResidual(info, t    , zero, zero,  dft)
    && AppResidual(info, t+eps, zero, zero, &res);

  *dft = VectorSub(res, *dft, *dft);
  VectorSMlt(1.0/eps, *dft);
#endif	/* NEVER */

  return ok;
}
#endif	/* USE_ROW */	/*===== ACHTUNG, ALPHA-CODE, NICHT GETESTET!!! ======*/

/*---------------------------------------------------------------------------*\
 *		Benutzer-Initialisierung des PANDAS-Systems		     *
\*---------------------------------------------------------------------------*/
static	int	AppInitialize(
Tcl_Interp     *interp)
{
  /*___ Initialisierung des Systems _________________________________________*/

  MainInit();

  /*___ Initialisierung der verwendeten Physik-Routinen _____________________*/

/* _________________________________________________________________________ */
/* alle zu initialisierenden Physik-Dateien zwischen hier...		     */
/* DO NOT DELETE THIS LINE BEGIN INIT - mk-/debuglib depends on it	     */


  

#if	(DIM==2)
  PosihookInit();
  PoqiphasInit();
#elif	(DIM==3)
PosihookInit();
#endif	/* DIM */

 // LEInit(); ?

/* DO NOT DELETE THIS LINE END INIT - mk-/debuglib depends on it	     */
/* ...und hier einfuegen -> fuer mk-/debuglib (Abaqus) verfuegbar	     */
/* _________________________________________________________________________ */

  /*___ Funktionszeiger einhaengen __________________________________________*/

  mainDaeData_.fcn.output = AppOutput;	/* Ausgabe-Routine		     */
  mainDaeData_.fcn.init   = AppEvalICs;	/* DAE-Anf.bed.: y(t_0) = y_0	     */
  mainDaeData_.fcn.fcn	  = AppResidual;/* DAE-Residuum: F(t,y,yp)=0	     */
  mainDaeData_.fcn.jac	  = AppJacobian;/* DAE-Tangente: a*dF/dup + b*dF/du  */
  mainDaeData_.fcn.idx	  = AppDaeIndex;/* DAE-Indizes der einzelnen GLn     */
  mainDaeData_.fcn.abstol = AppDaeAbstol; /* abs. Tol. der einzelnen GLn     */

#ifdef	USE_ROW
  mainDaeData_.fcn.rhs	  = AppRowRHS;	/* DAE r. Seite: My' + f(t,y)	     */
  mainDaeData_.fcn.dft	  = AppRowDFT;	/* DAE Zeitabl.: df/dy = -dF/dy      */
#endif	/* USE_ROW */

#if	(DIM==2)
  mainDaeData_.fcn.before = MeshBefore; /* Adaptivitaet: VOR  dem Zeitschritt*/
  mainDaeData_.fcn.accept = MeshAccept; /* Adaptivitaet: NACH dem Zeitschritt*/
#endif	/* DIM==2 */

  /*___ Randbedingungen initialisieren ______________________________________*/

  BCInit();

  /*___ Parameter anzeigen __________________________________________________*/

  MainDisplay();

  /*___ Eigene Macros definieren ____________________________________________*/

  MacroDefSub(SET_MACRO,
	      "bc", "<int>|<string>",
	      TXT("APP: select type of boundary condition evaluation\n\t\t   "
		  "(1=Boundary (-> *.bc file), 2=ForceScale, 3=DisplScale)"),
	      FALSE, &BoundSetClient, &bctype);

  MacroDefInt("outnode",
	      TXT("APP: node number for data output (GNUPLOT)"),
	      FALSE, &outnode);

#if	(DIM==2)
  MacroDefInt("outedge",
	      TXT("APP: edge number for integral output (GNUPLOT)"),
	      FALSE, &outedge);

  AllocNew(outevar, char, 6);
  strcpy  (outevar, "SIG22");

  MacroDefString("outevar",
		 TXT("APP: VAR/DOF name for integral output  (->outedge)"),
		 FALSE, &outevar);

  MacroDefBool("outeneg",
	      TXT("APP: multiply integral value by -1?    (->outevar)"),
	      FALSE, &outeneg);
#elif	(DIM==3)
  MacroDefInt("outsurf",
	      TXT("APP: surf number for integral output (GNUPLOT)"),
	      FALSE, &outsurf);

  MacroDefInt("outsall",
	      TXT("APP: surf number for integral output (GNUPLOT)"),
	      FALSE, &outsall);

  MacroDefString("outsvar",
		 TXT("APP: VAR/DOF name for integral output  (->outsurf)"),
		 FALSE, &outsvar);

  MacroDefString("outsvar2",
		 TXT("APP: VAR/DOF name for integral output  (->outsurf)"),
		 FALSE, &outsvar2);

  MacroDefString("outsvar3",
		 TXT("APP: VAR/DOF name for integral output  (->outsurf)"),
		 FALSE, &outsvar3);

  MacroDefString("outsvar4",
		 TXT("APP: VAR/DOF name for integral output  (->outsurf)"),
		 FALSE, &outsvar4);

  MacroDefBool("outsneg",
	      TXT("APP: multiply integral value by -1?    (->outsvar)"),
	      FALSE, &outsneg);

  AllocNew(outsvar,  char, 6);
  strcpy  (outsvar,  "SIG22");

  AllocNew(outsvar2, char, 6);
  strcpy  (outsvar2, "SIG22");

  AllocNew(outsvar3, char, 6);
  strcpy  (outsvar3, "SIG22");

  AllocNew(outsvar4, char, 6);
  strcpy  (outsvar4, "SIG22");

  MacroDefInt("outdyname",
	      TXT("APP: compute the wrench at dynpoint[x,y,z] (GNUPLOT)"),
	      FALSE, &outdyname);

  MacroDefDouble("dynpoint1",
	      TXT("APP: point of reference for the wrench computation"),
	      FALSE, &dynpoint1);

  MacroDefDouble("dynpoint2",
	      TXT("APP: point of reference for the wrench computation"),
	      FALSE, &dynpoint2);

  MacroDefDouble("dynpoint3",
	      TXT("APP: point of reference for the wrench computation"),
	      FALSE, &dynpoint3);

#endif	/* DIM */

  MacroDefBool("outvars",
	      TXT("APP: output internal variables to separate files?"),
	      FALSE, &outvars);

  MacroDefInt("outsave",
	      TXT("APP: save status every n-th time step (n=0: off)"),
	      FALSE, &outsave);

  MacroDefBool("outisv",
                 TXT("APP: output for visualization with ISVAS?"),
                 FALSE, &outisv);

  MacroDefBool("outres",
	      TXT("APP: output residual after each time step?"),
	      FALSE, &outres);

  MacroDefBool("outjac",
	      TXT("APP: output jacobian after each time step?"),
	      FALSE, &outjac);

  MacroDefDouble("atol_epl",
	      TXT("APP: physics poxxx: absolute tolerance for plastic strain"),
	      FALSE, &atol_epl);

  MacroDefDouble("atol_lam",
	      TXT("APP: physics poxxx: absolute tolerance for pl. multiplier"),
	      FALSE, &atol_lam);

  MacroDefDouble("atol_ci",
	      TXT("APP: physics poshfivl: abs. tol. for inelast. def. ten."),
	      FALSE, &atol_ci);

  MacroDefDouble("atol_u",
	      TXT("APP: physics poxxx: absolute tolerance for displacement"),
	      FALSE, &atol_u);

  MacroDefDouble("atol_p",
	      TXT("APP: physics poxxx: absolute tolerance for pore-pressure"),
	      FALSE, &atol_p);

  MacroDefBool("tecout",
	      TXT("APP: Tecplot-Output?"),
	      FALSE, &tecout);

  MacroDefBool("outuvars",
	      TXT("APP: UVARS-Output?"),
	      FALSE, &outuvars);

  MacroDefDouble("tecsave",
	      TXT("Tecplot: save data every n-th time step"),
	      FALSE, &tecsave);

  return TCL_OK;
}

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Hauptprogramm						     *
\*---------------------------------------------------------------------------*/
int		main(
int		argc,
char	       *argv[])
{
  /*___ PANDAS starten ______________________________________________________*/

  MainMain(AppInitialize, argc, argv);

  /*___ DIES KANN NICHT VORKOMMEN ___________________________________________*/
  
  exit(EXIT_FAILURE);
}

/*______________________________ End of File ________________________________*/

