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
 *	Module:		Posihook
 *	Description:	Physik poroes, linear elastisch, 3-d
 *
 *	File name:	$RCSfile: posihook.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy3/posihook.c,v $
 *	Author:		Gernot Eipper
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:15 $
 *
 *---------------------------------------------------------------------------*
 * $Log: posihook.c,v $
 * Revision 4.0  1999/12/22 11:37:15  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.10  1999/12/10 09:33:27  blome
 * Einbindung von matlinpl.h nur fuer DIM == 2 erforderlich
 *
 * Revision 3.9  1999/12/06 09:19:53  ammann
 * Pandas-Doku der neuen Form angepasst, Neue Physik in Doku: Poselevp, keine
 * Gravitation in Posihook
 *
 * Revision 3.8  1999/12/04 13:38:39  blome
 * Erweiterung auf Rotationssymmetrie
 *
 * Revision 3.7  1999/11/24 10:47:35  ammann
 * Name der Initialisierungsfunktion PosiHookInit nach PosihookInit geaendert
 *
 * Revision 3.6  1999/11/11 15:11:21  ammann
 * Name der Physik geaendert (alt: PosiHook; neu: Posihook) und
 * Ortsadaptivitaet an richtiger Stelle eingebaut (sonst core-dump unter linux)
 *
 * Revision 3.5  1999/11/03 10:51:37  ammann
 * Aenderung in PosiHookInit (fuer 3D): Anzahl der internen Variablen
 *
 * Revision 3.4  1999/11/02 15:05:57  ammann
 * Dokumentationen im Kopf der jeweiligen Physiken erstellt bzw. verbessert
 *
 * Revision 3.3  1999/02/19 17:08:00  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1999/02/01 07:45:26  ammann
 * Speicherloch beseitigt (TensorNew nicht in Funktion PosiHookInit sondern in
 * Initialize)
 *
 * Revision 3.1  1998/06/25 09:45:08  ellsiepe
 * Elemente von G. Eipper: Module darcy, elast, posihook, posineok, posiogdk
 *
\*---------------------------------------------------------------------------*/

#ifndef lint
static const char	id[] = "@(#) $Id: posihook.c,v 4.0 1999/12/22 11:37:15 ellsiepe Exp $";			/* for what or ident */
#endif

/*--- BEGIN DOCUMENTATION ---------------------------------------------------*\

\Subsubsection{Beschreibung}{}
	Das Modul implementiert die Physik-Funktionen f"ur
	ein \Such{Poroses Zweiphasen-Material}{por\"oses Zweiphasen-Material} 
	bestehend aus einem inkompressiblen elastischen Festk"orperskelett und
	einem inkompressiblen viskosen Porenfluid.

	Es wird von
	geometrisch linearem Materialverhalten (kleine Verzerrungen)
	und
	quasi-statischen Prozessen (kleine Beschleunigungen)
	ausgegangen.
	Au"serdem werden die Extraspannungen des Fluids vernachl"assigt
	($\TT^F_E \approx \mbox{\small$0$}$).

\Subsubsection{\sf\em Abh"angigkeiten}{}
	Modul \texttt{Material}:
	Auswertung des linear-elastischen Materialgesetzes
	\such{Linear-elastisches Material}{linear-elastisches Material}

\Subsubsection{\sf\em Querverweis}{}
	Modul \texttt{Linelast}:
	Basis ist ebenfalls das Modul \texttt{Material}

\Subsubsection{Schwache Formulierung}{}
	\such{Schwache Formulierung Posihook}
	{Schwache Formulierung ({\tt Posihook})}
	Die schwache Formulierung der Bilanzgleichungen lautet:
	$$
	  \begin{array}{rclcl}
	    & &
	    \displaystyle
	    \Int_\Omega
	    \grad\delta\Tu_S
	    \cdot
	    (\TT^S_E - p \, \TI) \; \dv
	    &=&
%	    \displaystyle
%	    \Int_\Omega
%	    \delta\Tu_S
%	    \cdot
%	    (\rho^S + \rho^F) \, \Tb \; \dv \\
%	    & &
%	    &+&
	    \displaystyle
	    \Int_{\Gamma_\mathrm{t}}
	    \delta\Tu_S \cdot \bar{\Tt} \; \da
	    \\
	    \displaystyle
	    \Int_\Omega \delta p
	    \;
	    \div (\Tu_S)'_S \; \dv
	    &+&
	    \displaystyle
	    \Int_\Omega
	    \grad\delta p
	    \cdot
	    \frac{k^F}{\gamma^{FR}} \, \grad p \; \dv
	    &=&
%	    \displaystyle
%	    \Int_\Omega
%	    \grad\delta p
%	    \cdot
%	    \frac{k^F}{\gamma^{FR}} \, \rho^{FR} \, \Tb \; \dv \\
%	    & &
%	    &-&
	    \displaystyle - \;
	    \Int_{\Gamma_v} \delta p \, \bar{v} \; \da
	  \end{array}
	$$
	Die erste Gleichung ist die
	schwache Formulierung der Impulsbilanz der Mischung (IM),
	die zweite Gleichung die
	schwache Formulierung der Impulsbilanz des Fluids (IF).
	Darin sind:

	\begin{center}
	\renewcommand{\arraystretch}{1.2}
	\begin{tabular}{ll}
	  $\bar{\Tt} = (\TT^S_E - p\,\TI) \Tn$ & \hspace{1em}
	  Spannungsvektor, der auf die gesamte Mischung wirkt, \\
	  $\bar{v} = n^F \Tw_F \cdot \Tn$ & \hspace{1em}
	  Volumenstrom (Zuflu"s) des Fluids "uber die Oberfl"ache.
	\end{tabular}
	\end{center}

\Subsubsection{Materialgesetze}{}
	\such{Hooksches Gesetz}{\Name{Hooke}sches Gesetz}
	F"ur den Festk"orper wird das \Name{Hooke}sche Gesetz verwendet:
	\[
	\TT_S^E = 2\mu^S \,\Teps_{Se} + \lambda^S\,(\Teps_{Se}\cdot\TI)\;\TI,
	\]
	mit den \Such{Lame-Konstante}{\Name{Lam\'e}-Konstante}n $\mu^S$ und 
	$\lambda^S$.
	Die Viskosit"at des Porenfluids wird implizit im
	\Such{Darcy-Parameter}{\Name{Darcy}-Parameter} $k^F$ modelliert.

\Subsubsection{Literatur und Referenzen}{}
	\begin{list}{}{%
	  \settowidth  {\labelwidth}{[10]}%
	  \setlength   {\leftmargin}{\labelwidth}%
	  \addtolength {\leftmargin}{\labelsep}}
	  \renewcommand{\makelabel}[1]{[#1]}
	\item[1]
	  \Name{G.~Eipper}. 
	  \newblock Theorie und Numerik finiter elastischer Deformationen in
	  fluidges"attigten por"osen Festk"orpern. 
	  \newblock Dissertation, {\it Bericht Nr.\ II-1 aus dem 
           Institut f\"ur Mechanik (Bauwesen)}, Universit\"at Stuttgart 1998.
	\end{list}

\Subsubsection{Implementierung}{}

\Subsubsection{\sf\em Freiheitsgrade}{}
	\begin{longtable}{|lll|}
	  \hline
	  Abk"urzung & Bezeichnung & Symbol \\
	  \hline %\endhead
	  \verb|u_x| & Festk"orperverschiebung 1-Richtung & $\mathrm{u}_1$ \\
	  \verb|u_y| & Festk"orperverschiebung 2-Richtung & $\mathrm{u}_2$ \\
	  \verb|u_z| & Festk"orperverschiebung 3-Richtung (3D) & $\mathrm{u}_3$ \\
	  \verb|p|   & Effektiver Porenfluiddruck	  & $	     p	 $ \\
	  \hline
	\end{longtable}

\Subsubsection{\sf\em Ansatzfunktionen}{}
	Es wird von einem gemischten Ansatz mit quadratischm Ansatz
	f"ur die Verschiebung und linearem Ansatz f"ur den Druck
	ausgegangen.

	Es sind kartesische Koordinaten zu verwenden.

	\begin{itemize}
	\item
	Beispiel einer Shape-Datei f"ur ein 2D-Randwertproblem:

{\footnotesize
\begin{verbatim}
SHAPE   2
NAME    3-DOF-Ansatz
DIM     2

type=T2P1 geom=plate6 dofs=3 order1=2 order2=1 orderb=3
dof=u_x basis=plate6 test=plate6
dof=u_y basis=plate6 test=plate6
dof=p   basis=plate3 test=plate3

type=Q2P1 geom=plate8 dofs=3 order1=2 order2=1 orderb=3
dof=u_x basis=plate8 test=plate8
dof=u_y basis=plate8 test=plate8
dof=p   basis=plate4 test=plate4
\end{verbatim}
}
\such{T2P1}{T2P1} \such{Q2P1}{Q2P1}

        \item
        Beispiel einer Shape-Datei f"ur Rotationssymmetrie:

{\footnotesize
\begin{verbatim}
SHAPE   2
NAME    3-DOF-Ansatz
DIM     2

type=TA2P1 geom=axial6 dofs=3 order1=2 order2=1 orderb=3
dof=u_r basis=axial6 test=axial6
dof=u_z basis=axial6 test=axial6
dof=p   basis=axial3 test=axial3

type=QA2P1 geom=axial8 dofs=3 order1=3 order2=3 orderb=3
dof=u_r basis=axial8 test=axial8
dof=u_z basis=axial8 test=axial8
dof=p   basis=axial4 test=axial4
\end{verbatim}
}
\such{TA2P1}{TA2P1} \such{QA2P1}{QA2P1}

	\item
	Beispiel einer Shape-Datei f"ur ein 3D-Randwertproblem:

{\footnotesize
\begin{verbatim}
SHAPE   2
NAME    3-DOF-Ansatz
DIM     3

type=T10P1 geom=tetra10 dofs=2 order1=2 order2=1 orderb=3
dof=u_x basis=tetra10 test=tetra10
dof=u_y basis=tetra10 test=tetra10
dof=u_z basis=tetra10 test=tetra10
dof=p   basis=tetra4  test=tetra4

type=B20P1 geom=brick20 dofs=4 order1=2 order2=1 orderb=3
dof=u_x basis=brick20 test=brick20
dof=u_y basis=brick20 test=brick20
dof=u_z basis=brick20 test=brick20
dof=p   basis=brick8  test=brick8
\end{verbatim}
}
\such{T10P1}{T10P1} \such{B20P1}{B20P1}

	\end{itemize}

\Subsubsection{\sf\em Innere Variablen}{}
	\begin{longtable}{|llll|}
	  \hline
	  Abk"urzung & Bezeichnung & Symbol & History? \\
	  \hline %\endhead
	  \verb|WF1  | & Sickergeschwindigkeit 1   & $\Tw_F$   & nein \\
	  \verb|WF2  | & Sickergeschwindigkeit 2   &	       & nein \\
	  \verb|WF3  | & Sickergeschwindigkeit 3 (3D)&	       & nein \\

	  \verb|TSE11| & Extraspannung 1-1	   & $\TTSE$   & nein \\
	  \verb|TSE22| & Extraspannung 2-2	   &	       & nein \\
	  \verb|TSE33| & Extraspannung 3-3	   &	       & nein \\
	  \verb|TSE12| & Extraspannung 1-2	   &	       & nein \\
	  \verb|TSE13| & Extraspannung 1-3 (3D)	   &	       & nein \\
	  \verb|TSE23| & Extraspannung 2-3 (3D)	   &	       & nein \\

	  \verb|SIG11| & Gesamtspannung 1-1	   & $\TT$     & nein \\
	  \verb|SIG22| & Gesamtspannung 2-2	   &	       & nein \\
	  \verb|SIG33| & Gesamtspannung 3-3	   &	       & nein \\
	  \verb|SIG12| & Gesamtspannung 1-2	   &	       & nein \\
	  \verb|SIG13| & Gesamtspannung 1-3 (3D)   &	       & nein \\
	  \verb|SIG23| & Gesamtspannung 2-3 (3D)   &	       & nein \\
	  \hline
	\end{longtable}

\Subsubsection{\sf\em Materialparameter}{}
	\begin{longtable}{|llll|}
	  \hline
	  Abk"urzung    & Bezeichnung                  & Symbol        & Einheit \\
	  \hline %\endhead
	  \verb|MU|	& \Lame-Konstante	       & $\mu^S$	       & N/m${}^2$ \\
	  \verb|LAMBDA| & \Lame-Konstante	       & $\lambda^S$     & N/m${}^2$ \\
	  \verb|NS_0S|	& Anfangsvolumenanteil Festk"orper    & $n^S_{0S}$    & \\
	  \verb|GAM_FR| & Effektive Fluid-Wichte       & $\gamma^{FR}$ & N/m${}^3$ \\
	  \verb|KF|	& \Name{Darcy}-Permeabilit"at  & $k^F$         & m/s \\
	  \hline
	\end{longtable}

\Subsubsection{\sf\em Anfangsbedingungen}{}
	Keine (entspricht Null f"ur alle Freiheitsgrade und innere Variablen)

\Subsubsection{\sf\em Randbedingungen (2D)}{}
	\begin{longtable}{|lll|}
	  \hline
	  Bezeichnung & Index & Typ \\
	  \hline %\endhead
	  Verschiebung in 1-Richtung & 0 & \Name{Dirichlet} \\
	  Verschiebung in 2-Richtung & 1 & \Name{Dirichlet} \\
	  Porenfluiddruck	     & 2 & \Name{Dirichlet} \\
	  \hline
	  Kraftvektor auf Mischung in 1-Richtung & 0 & \Name{Neumann} \\
	  Kraftvektor auf Mischung in 2-Richtung & 1 & \Name{Neumann} \\
	  Volumenstrom Porenfluid (Zuflu"s)      & 2 & \Name{Neumann} \\
	  \hline
	\end{longtable}

\Subsubsection{\sf\em Randbedingungen (3D)}{}
	\begin{longtable}{|lll|}
	  \hline
	  Bezeichnung & Index & Typ \\
	  \hline %\endhead
	  Verschiebung in 1-Richtung & 0 & \Name{Dirichlet} \\
	  Verschiebung in 2-Richtung & 1 & \Name{Dirichlet} \\
	  Verschiebung in 3-Richtung & 2 & \Name{Dirichlet} \\
	  Porenfluiddruck	     & 3 & \Name{Dirichlet} \\
	  \hline
	  Kraftvektor auf Mischung in 1-Richtung & 0 & \Name{Neumann} \\
	  Kraftvektor auf Mischung in 2-Richtung & 1 & \Name{Neumann} \\
	  Kraftvektor auf Mischung in 3-Richtung & 2 & \Name{Neumann} \\
	  Volumenstrom Porenfluid (Zuflu"s)      & 3 & \Name{Neumann} \\
	  \hline
	\end{longtable}

\Subsubsection{\sf\em Indikatoren f"ur Fehlersch"atzung bei Ortsadaptivit"at}{}
	\begin{enumerate}
	\item Extraspannung $\TTSE$
	\item Sickergeschwindigkeit $\Tw_F$
	\end{enumerate}

\Subsubsection{Einschr"ankungen und Besonderheiten}{}
	\begin{itemize}
	\item Modul ist sowohl f"ur 2D-Probleme (EVZ und rotationssymmetrisch)
              als auch f"ur 3D-Probleme anwendbar.
	\end{itemize}

\Subsubsection{Probleme und Bugs}{}
	\begin{itemize}
	\item Die Verwendung des symmetrischen Anteils der Kontinuumstangente 
              sym $\stackrel{4}{\bf C}$ (C4sym) zur Auswertung des
              {\it Hooke}\/schen Elastizit"atsgesetzes ist noch 
              nicht realisiert.
        \item Es existiert ein Bug in der analytischen Tangente bei Verwendung 
              infiniter Elemente (PE).
	      Vorl"aufig numerische Tangente 
              (\verb|numtan = TRUE|) verwenden.	
        \end{itemize}

\Subsubsection{"Anderungen}{}
	\begin{longtable}{llp{12cm}}
	  Datum    & Wer? & Was? \\
	  \hline %\endhead
	  16-08-99 & am   & Dokumentation erstellt \\
	  29-10-99 & am   & Verbesserungen (PE) eingebaut \\
	  04-12-99 & blo  & Erweiterung auf Rotationssymmetrie \\
	\end{longtable}

\*--- END DOCUMENTATION -----------------------------------------------------*/

/*---------------------------------------------------------------------------*\
 * Linear elastisch, poroes, allgemeine 3d-Formulierung
 * Gernot Eipper
\*---------------------------------------------------------------------------*/

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "files.h"
#include "fem.h"
#include "error.h"
#include "phys.h"
#include "tensor.h"
#include "material.h"
#include "posihook.h"
#include "phynames.h"


          

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define MAX_VALUES	50		/* Maximalzahl Ansatz-/Test-F-Werte  */

#define Xidx		X-1		/* Index der X-Koordinate	     */

/*===========================================================================*\
 *------------- Static Variables --------------------------------------------*
\*===========================================================================*/

/*
 * Bezeichnungen der Freiheitsgrade:
 *
 * U: Verschiebung
 * P: Porenfluiddruck
 *
 *
 * Bezeichnungen der Bilanzgleichungen:
 *
 * IM: Impulsbilanz Mischung
 * VO: Volumenbilanz
 *
 */

static __thread	TValue	value[MAX_VALUES];	/* Formfunktionen: F-Werte	     */
static __thread	TCoord	deriv[MAX_VALUES];	/* Formfunktionen: Ableitungen	     */

static __thread	TCount	nodes_an_u;		/* Anzahl der Knoten, Ansatz u	     */
static __thread	PValue	val_an_u;		/* Funktionswerte   , Ansatz u	     */
static __thread	TCount	nodes_an_p;		/* Anzahl der Knoten, Ansatz p	     */
static __thread	PValue	val_an_p;		/* Funktionswerte   , Ansatz p	     */
static __thread	PCoord	der_an_u;		/* Ableitungen	    , Ansatz u	     */
static __thread	PCoord	der_an_p;		/* Ableitungen	    , Ansatz p	     */
static __thread	TCount	nodes_te_IM;		/* Anzahl der Knoten, Test  IM	     */
static __thread	TCount	nodes_te_VO;		/* Anzahl der Knoten, Test  VO	     */
static __thread	PValue	val_te_IM;		/* Funktionswerte   , Test  IM	     */
static __thread	PValue	val_te_VO;		/* Funktionswerte   , Test  VO	     */
static __thread	PCoord	der_te_IM;		/* Ableitungen	    , Test  IM	     */
static __thread	PCoord	der_te_VO;		/* Ableitungen	    , Test  VO	     */

/*---------------------------------------------------------------------------*/

static __thread	TPhysType	type;		/* Physik-Typ			     */
static __thread	PMatPorElast	mat;		/* Materialparameter		     */

/*---------------------------------------------------------------------------*/

static __thread	PTensor		E     = NULL;	/* Gesamt-Verzerrung		     */
static __thread	PTensor		T     = NULL;	/* Extra-Spannung		     */
static __thread	PTensor		C4    = NULL;	/* Elastizit"atstensor   	     */
static __thread	PTensor		C4sym = NULL;	/* sym. Tangente		     */
static __thread	PTensor		grad_p = NULL;	/* Gradient von p		     */

/*---------------------------------------------------------------------------*/

static __thread	TIndex		sig11 = -1;	/* Index der int. Var. T(1,1)	*/
static __thread	TIndex		sig12 = -1;	/* Index der int. Var. T(1,2)	*/
static __thread	TIndex		sig22 = -1;	/* Index der int. Var. T(2,2)	*/
static __thread	TIndex		sig33 = -1;	/* Index der int. Var. T(3,3)	*/

static __thread	TIndex		tse11 = -1;	/* Index der int. Var. T^S_E(1,1)   */
static __thread	TIndex		tse12 = -1;	/* Index der int. Var. T^S_E(1,2)   */
static __thread	TIndex		tse22 = -1;	/* Index der int. Var. T^S_E(2,2)   */
static __thread	TIndex		tse33 = -1;	/* Index der int. Var. T^S_E(3,3)   */

static __thread	TIndex		eps11 = -1;	/* Index der int. Var. E(1,1)	*/
static __thread	TIndex		eps12 = -1;	/* Index der int. Var. E(1,2)	*/
static __thread	TIndex		eps22 = -1;	/* Index der int. Var. E(2,2)	*/
static __thread	TIndex		eps33 = -1;	/* Index der int. Var. E(3,3)	*/


static __thread	TIndex		wf1   = -1;	/* Index der int. Var. w_F[X]	    */
static __thread	TIndex		wf2   = -1;	/* Index der int. Var. w_F[Y]	    */
#if (DIM == 3)
  static __thread	TIndex		wf3   = -1;	/* Index der int. Var. w_F[Z]	    */
#endif

static __thread	TIndex		pind   = -1;	/* Index der int. Var. p	    */


#if (DIM == 3)
 static __thread	TIndex		sig13 = -1;	/* Index der int. Var. T(1,3)	*/
 static __thread	TIndex		sig23 = -1;	/* Index der int. Var. T(2,3)	*/
 static __thread	TIndex		tse13 = -1;	/* Index der int. Var. T^S_E(1,3)   */
 static __thread	TIndex		tse23 = -1;	/* Index der int. Var. E(2,3)   */
 static __thread	TIndex		eps13 = -1;	/* Index der int. Var. E(1,3)   */
 static __thread	TIndex		eps23 = -1;	/* Index der int. Var. E(2,3)   */
#
#endif /* DIM */

/*===========================================================================*\
 *------------- Static Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		InitDofs	- Initialisiere DOF-Zuordnungen, Wertefelder *
\*---------------------------------------------------------------------------*/
static	void	InitDofs(
PElem		elem)
{
  PShapeDef	shape = elem->shape;		/* Ansatz		     */

  /*___ Materialparameter setzen ____________________________________________*/

  mat = (PMatPorElast) (ElemMaterial(elem));

  /*___ Hole Knotenzahlen und Zeiger auf benutzte Ansatz-/Testfkt./-abl. ____*/

  nodes_an_u  = TrialNodes(shape      , Uidx);	/* Verschiebung		     */
  val_an_u    = TrialValue(elem, value, Uidx);	/* Funktionswerte Ansatz   u */
  der_an_u    = TrialDeriv(elem, deriv, Uidx);	/* Ableitungen	  Ansatz   u */

  nodes_te_IM = TestNodes(shape      , IMidx);	/* Implulsbilanz Mischung    */
  val_te_IM   = TestValue(elem, value, IMidx);	/* Funktionswerte Test	  IM */
  der_te_IM   = TestDeriv(elem, deriv, IMidx);	/* Ableitungen	  Test	  IM */

  nodes_an_p  = TrialNodes(shape      , Pidx);	/* Porendruck		     */
  val_an_p    = TrialValue(elem, value, Pidx);	/* Funktionswerte Ansatz   p */
  der_an_p    = TrialDeriv(elem, deriv, Pidx);	/* Ableitungen	  Ansatz   p */

  nodes_te_VO = TestNodes(shape      , VOidx);	/* Volumenbilanz	     */
  val_te_VO   = TestValue(elem, value, VOidx);	/* Funktionswerte Test	  VO */
  der_te_VO   = TestDeriv(elem, deriv, VOidx);	/* Ableitungen	  Test	  VO */

}

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Initialize	- Physik initialisieren			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *									     *
 * Return     : TBool		- ok?					     *
 *									     *
 * Revisions  : 12-09-95	- written by Peter Ellsiepen		     *
 *		13-05-96	- revised by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	Initialize(
PElem		elem)
{
  Message(("Poroes, Lineare Elastizitaet"));

  /*___ Speicher fuer Tensoren ______________________________________________*/

  E      = TensorNew(3  , 2);                 /* 3-d wegen rotsym.           */
  T      = TensorNew(DIM, 2);        
  C4	 = TensorNew(DIM, 4);
  C4sym  = TensorNew(DIM, 4);
  grad_p = TensorNew(DIM, 1);

  /*___ Materialparameter anzeigen __________________________________________*/

  mat = (PMatPorElast) (ElemMaterial(elem));

#if (DIM == 2)      
  if (ShapeTrans(elem->shape)->axial)
      Message(("      Geometrie:    rotations-symmetrisch (AXIAL)"));
  else
      Message(("      Geometrie:    ebener Verzerrungszustand (EVZ)"));
#endif /* DIM */

  Message(("Parameter:"));
  Message(("Lame MU              ist %g N/m^2", mat->mu));
  Message(("Lame LAMBDA          ist %g N/m^2", mat->lambda));

  Message(("Porositaet nS_0S     ist %g", mat->nS_0S));
  Message(("Durchlaessigkeit k_F ist %g m/s", mat->k_F));
  Message(("Wichte gam_FR        ist %g N/m^3", mat->gam_FR));

  /*___ Indizes der internen Variablen ______________________________________*/

  type	= elem->phys->type;

  sig11 = PhysVarIndex(type, "SIG11");
  sig12 = PhysVarIndex(type, "SIG12");
  sig22 = PhysVarIndex(type, "SIG22");
  sig33 = PhysVarIndex(type, "SIG33");

  tse11 = PhysVarIndex(type, "TSE11");
  tse12 = PhysVarIndex(type, "TSE12");
  tse22 = PhysVarIndex(type, "TSE22");
  tse33 = PhysVarIndex(type, "TSE33");

  eps11 = PhysVarIndex(type, "EPS11");
  eps12 = PhysVarIndex(type, "EPS12");
  eps22 = PhysVarIndex(type, "EPS22");
  eps33 = PhysVarIndex(type, "EPS33");

  wf1	= PhysVarIndex(type, "WF1");
  wf2	= PhysVarIndex(type, "WF2");

  pind		= PhysVarIndex(type, "P");

#if (DIM == 3)

  sig13 = PhysVarIndex(type, "SIG13");
  sig23 = PhysVarIndex(type, "SIG23");

  tse13 = PhysVarIndex(type, "TSE13");
  tse23 = PhysVarIndex(type, "TSE23");

  eps13 = PhysVarIndex(type, "EPS13");
  eps23 = PhysVarIndex(type, "EPS23");

  wf3	= PhysVarIndex(type, "WF3");

#endif /* DIM */

  return TRUE;
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Cleanup		- Physik schliessen			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 03-09-97	- written by Peter Ellsiepen		     *
 *		15-10-97	- revised by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	void	Cleanup(void)
{
  TensorFree(E);
  TensorFree(T);
  TensorFree(C4);
  TensorFree(C4sym);
  TensorFree(grad_p);
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : Residual	- Bestimme Residuum auf Element-Ebene	     *
 *				  M(u,t) up + k(u,t) - f(t)		     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeit t				     *
 *		u	  (i  ) - Verschiebung u			     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		res	  (  o) - Vektor mit Residuum			     *
 *									     *
 * Return     : TBool		- ok?					     *
 *									     *
 * Revisions  : 13-05-96	- written by Gernot Eipper		     *
 *		11-09-96	- revised by Gernot Eipper (3D-Beschreibung) *
 *		02-05-97	- changed by G. E. (ges. Residuumsauswertung)*
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	Residual(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PVector        *res)
{
#if (DIM == 2)
  TBool         axial;                          /* Rotationssymmetrie?       */
#endif /* DIM */
  TIndex	count;				/* Zahl der Quadraturknoten  */
  TValue	factor;				/* Gewichtungsfaktor Knoten  */
  TIndex	i, j, q, m, n;			/* Schleifenzaehler	     */
  TIndex	ipos,jpos;			/* Positionszaehler	     */
  TValue	kres;				/* Steifigkeitsvektor k      */
  TCoord	local;				/* Quadraturknoten: Lok. Pos.*/
  TValue	weight;				/* Quadraturknoten: Gewicht  */
  TValue	jacobian;			/* Quadraturknoten: Jacobi-D.*/
  TCoord	position;			/* Quadraturknoten: Position */
  TIndex	order;				/* Index der Integrationsord.*/
  TValue	p;				/* Porenfluiddruck	     */
  TValue	div_v;				/* Divergenz von v = (u_S)'_S*/
  TValue	w_fac;				/* Faktor fuer w_F Ausgabe   */

  /*___ Ergebnis loeschen ___________________________________________________*/

  if (! (info->flags & IF_NoClear))
    VectorZero(*res);

  /*___ Initialisierung _____________________________________________________*/

  Return((elem->phys->init), ("Physik ist nicht initialisiert"), FALSE);
  Return((elem->phys->mat ), ("Material-Parameter fehlen"), FALSE);

  /*___ Speicher f"ur Tensoren ______________________________________________*/

#if (DIM == 2) 
  axial = ShapeTrans(elem->shape)->axial;
#endif /* DIM */


  /*___ Zuordnung der DOFs und Zeiger auf Felder, Materialinitialisierung ___*/

  InitDofs(elem);

  /*___ Integrationsschleife ueber alle Gauss-Punkte ________________________*/

  order = 0;					/* Verwende normale Ordnung  */
  count = ElemGaussCount(elem, order);		/* Anzahl Quadratur-Knoten   */
  for (q=0; q<count; q++)			/* Alle durchgehen (Integr.) */
  {
    /*___ Werte Formfunktionen am Gauss-Punkt aus ___________________________*/

    ElemGaussPoint(elem, order, q, local, &weight);  /* Quadraturknoten      */

    if (!ShapeEval(elem, TRUE, local, position, &jacobian, value, deriv))
      return FALSE;

    factor = weight * jacobian;			/* Quadraturgewicht*Flaeche  */

    /*___ linearen Verzerrungstensor berechen _______________________________*/

      E = LinVer(elem, u, nodes_an_u, val_an_u, der_an_u, E);


    /*___ Berechne den Porenfluiddruck p sowie den Gradienten von p _________*/

    p	   = 0.0;
    grad_p = TensorZero(grad_p);

    jpos  = 0;
    for (j=0; j<nodes_an_p; j++)
    {
      p += val_an_p[j]*VectorGetVal(u,jpos+Ppos);

      for (m=1; m<=DIM; m++)
	TensorAddVal1(grad_p, m,
		      der_an_p[j][Xidx+m]*VectorGetVal(u,jpos+Ppos));

      jpos += NodeDofs(ElemNode(elem, j));
    }

    /*___ Berechne die Divergenz von v = (u_S)'_S ___________________________*/

    div_v  = 0.0;

    jpos = 0;
    for (j=0; j<nodes_an_u; j++)
    {
      for (m=1; m<=DIM; m++)
	div_v += der_an_u[j][Xidx+m]*VectorGetVal(up,jpos+Uidx+m);

#if (DIM == 2)      
        /*    Rotationssymmetrie? Neuer Term in r-Richtung: u/r              */

        if (axial)
           div_v +=  val_an_u[j] * VectorGetVal(up, jpos+UXpos) / position[X];
#endif /* DIM */

      jpos += NodeDofs(ElemNode(elem, j));
    }

    /*___ Berechne die Extra-Spannung (elastisch) ___________________________*/

    T = TensorAddMltS2(2*mat->mu, E, mat->lambda*TensorInv1(E),  Id_, T);

    /*___ Setzen der internen Variablen _____________________________________*/

    ElemSetVar(elem, q, sig11, TensorGetVal2(T, 1, 1)-p);
    ElemSetVar(elem, q, sig12, TensorGetVal2(T, 1, 2));
    ElemSetVar(elem, q, sig22, TensorGetVal2(T, 2, 2)-p);
    ElemSetVar(elem, q, sig33, TensorGetVal2(T, 3, 3)-p);

    ElemSetVar(elem, q, tse11, TensorGetVal2(T, 1, 1));
    ElemSetVar(elem, q, tse12, TensorGetVal2(T, 1, 2));
    ElemSetVar(elem, q, tse22, TensorGetVal2(T, 2, 2));
    ElemSetVar(elem, q, tse33, TensorGetVal2(T, 3, 3));

    ElemSetVar(elem, q, eps11, TensorGetVal2(E, 1, 1));
    ElemSetVar(elem, q, eps12, TensorGetVal2(E, 1, 2));
    ElemSetVar(elem, q, eps22, TensorGetVal2(E, 2, 2));
    ElemSetVar(elem, q, eps33, TensorGetVal2(E, 3, 3));

    ElemSetVar(elem, q, pind, p);
    
    w_fac = -1.0/(1.0-mat->nS_0S)*mat->k_F/mat->gam_FR;

    ElemSetVar(elem, q, wf1, w_fac*TensorGetVal1(grad_p, 1));
    ElemSetVar(elem, q, wf2, w_fac*TensorGetVal1(grad_p, 2));

#if (DIM == 3)
    ElemSetVar(elem, q, sig13, TensorGetVal2(T, 1, 3));
    ElemSetVar(elem, q, sig23, TensorGetVal2(T, 2, 3));

    ElemSetVar(elem, q, tse13, TensorGetVal2(T, 1, 3));
    ElemSetVar(elem, q, tse23, TensorGetVal2(T, 2, 3));

    ElemSetVar(elem, q, eps13, TensorGetVal2(E, 1, 3));
    ElemSetVar(elem, q, eps23, TensorGetVal2(E, 2, 3));

    ElemSetVar(elem, q, wf3, w_fac*TensorGetVal1(grad_p, 3));
#endif /* DIM */

    /*___ Residuum aus Impulsbilanz der Mischung: ___________________________*/
    /*___ (T^S_E - p I) : grad eta_u ________________________________________*/

    ipos = 0;
    for (i=0; i<nodes_te_IM; i++)
    {
      for (m=1; m<=DIM; m++)
      {
	kres = 0.0;

	for (n=1; n<=DIM; n++)
	  kres += TensorGetVal2(T,m,n)*der_te_IM[i][Xidx+n];    /* Extraspg. */

	kres += -p*der_te_IM[i][Xidx+m];		        /* Druckterm */

#if (DIM == 2)      
        /*    Rotationssymmetrie? Neuer Term in r-Richtung: T33*Ni/r	     */

        if (axial && m==1)
          kres += val_te_IM[i]/position[X]*(TensorGetVal2(T,3,3)-p);
#endif /* DIM */

	VectorAddVal(*res, ipos+IMidx+m, kres*factor);
      }
      ipos += NodeDofs(ElemNode(elem, i));
    }

    /*___ Residuum aus Volumenbilanz: _______________________________________*/
    /*___ k^F/gamma^FR * (grad p : grad eta_p) + div(u_S)'_S : grad eta_p ___*/

    ipos = 0;
    for (i=0; i<nodes_te_VO; i++)
    {
      kres = 0.0;

      for (m=1; m<=DIM; m++)
	kres += der_te_VO[i][Xidx+m]*TensorGetVal1(grad_p, m);

      kres *= mat->k_F/mat->gam_FR;

      kres += val_te_VO[i] * div_v;

      VectorAddVal(*res, ipos+VOpos, kres*factor);

      ipos += NodeDofs(ElemNode(elem, i));
    }

  }

  return TRUE;
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TangentU	- Bestimme Tangente auf Element-Ebene	     *
 *				  dM/du up + dk/du			     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeit t				     *
 *		u	  (i  ) - Verschiebung u			     *
 *		up	  (i  ) - Vektor der Ableitungen		     *
 *		tan	  (  o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- ok?					     *
 *									     *
 * Revisions  : 13.05.96	- written by Gernot Eipper		     *
 *		11-09-96	- revised by Gernot Eipper (3D-Beschreibung) *
 *		02-05-97	- changed by G. E. (TangentU)		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	TangentU(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PMatrix        *tan)
{
#if (DIM == 2) 
  TBool         axial;                          /* Rotationssymmetrie?       */
#endif /* DIM */
  TIndex	count;				/* Zahl der Quadraturknoten  */
  TValue	factor;				/* Gewichtungsfaktor Knoten  */
  TIndex	i, j, q;			/* Schleifenzaehler	     */
  TIndex	k, l, m, n;			/* Schleifenzaehler	     */
  TIndex	ipos, jpos;			/* Positionszaehler	     */
  TValue	Kstiff;				/* Steifigkeitsmatrix K      */
  TCoord	local;				/* Quadraturknoten: Lok. Pos.*/
  TValue	weight;				/* Quadraturknoten: Gewicht  */
  TValue	jacobian;			/* Quadraturknoten: Jacobi-D.*/
  TCoord	position;			/* Quadraturknoten: Position */
  TIndex	order;				/* Index der Integrationsord.*/

#define c4(i,j,k,l)    TensorGetVal4(C4,i,j,k,l)
#define c4sym(i,j,k,l) TensorGetVal4(C4sym,i,j,k,l)

  /*___ Ergebnis loeschen ___________________________________________________*/

  if (! (info->flags & IF_NoClear))
    MatrixZero(*tan);

  /*___ Zuordnung der DOFs und Zeiger auf Felder, Materialinitialisierung ___*/

  InitDofs(elem);

#if (DIM == 2)
  axial = ShapeTrans(elem->shape)->axial;

  /*
   * P.E.  Wed Oct 28 18:50:28 MES 1998
   * Im Zusammenhang mit infiniten Elementen gab es Probleme mit der
   * analytischen Tangente (trotz linearer Theorie keine Loesung im
   * Newton-Verfahren!), sobald man rotationssymmetrisch rechnet.
   * Mit "numtan=TRUE" funktioniert es praechtig.
   * Der Bug muss noch gefunden werden!!!!
   */

  if (axial)
    Warning(("Rot.symm.: ACHTUNG, BUG IN DER TANGENTE! -> numtan"));
#endif /* DIM */

  /*___ Integrationsschleife ueber alle Gauss-Punkte ________________________*/

  order = 0;					/* Verwende normale Ordnung  */
  count = ElemGaussCount(elem, order);		/* Anzahl Quadratur-Knoten   */
  for (q=0; q<count; q++)			/* Alle durchgehen (Integr.) */
  {
    /*___ Werte Formfunktionen am Gauss-Punkt aus ___________________________*/

    ElemGaussPoint(elem, order, q, local, &weight);  /* Quadraturknoten      */

    if (!ShapeEval(elem, TRUE, local, position, &jacobian, value, deriv))
      return FALSE;

    factor = weight * jacobian;

    /*___ Berechne die Materialtangente (elastisch) _________________________*/

    C4 = TensorAddMltS2(2*mat->mu, Id4_, mat->lambda, Id4S_, C4);

    /*___ zur effiz. Berechnung von Kstiff, C4sym = 1/2 (C4 + C4^T34) _______*/

    C4sym = TensorAddMltS2(0.5, C4,
			   0.5, TensorTrans(C4, 3, 4, C4sym),
			   C4sym);

    /*___ Impulsbilanz Mischung, Extraspannungen ____________________________*/

    ipos = 0;
    for (i=0; i<nodes_te_IM; i++)
    {
      jpos = 0;
      for (j=0; j<nodes_an_u; j++)
      {
	/*___ K = C4*(grad u + grad^T u) : grad eta_u _______________________*/

	for (m=1; m<=DIM; m++)
	  for (n=1; n<=DIM; n++)
	  {
	    Kstiff = 0.0;

	    for (k=1; k<=DIM; k++)
	      for (l=1; l<=DIM; l++)
		Kstiff += der_te_IM[i][Xidx+k] * der_an_u[j][Xidx+l]
			  * c4sym(m, k, n, l);

#if (DIM == 2)   
           /*    Rotationssymmetrie? Neue Terme wegen T33*Ni/r in r-Richtung */
                                                               
           if (axial)                                             
           {                                                      
             TValue        Nj_div_r = val_an_u [j]/position[X];   
             TValue        Ni_div_r = val_te_IM[i]/position[X];   
          
             if (m ==1 && n==1)
             {                                            
               Kstiff += der_te_IM[i][X] *( c4(1,1,3,3)*Nj_div_r)       
                      +  der_te_IM[i][Y] *( c4(1,2,3,3)*Nj_div_r)       
                      +  Ni_div_r        *( c4(3,3,1,1)*der_an_u[j][X]  
                                          + c4(3,3,1,2)*der_an_u[j][Y]/2.0
                                          + c4(3,3,2,1)*der_an_u[j][Y]/2.0
                                          + c4(3,3,3,3)*Nj_div_r);      
             }   

             else if (m==1 && n==2)
             {                                                 
               Kstiff += Ni_div_r       *( c4(3,3,1,2)*der_an_u[j][X]/2.0
                                         + c4(3,3,2,1)*der_an_u[j][X]/2.0
                                         + c4(3,3,2,2)*der_an_u[j][Y]);
             }   

             else if (m==2 && n==1)
             {
               Kstiff += der_te_IM[i][X]*( c4(2,1,3,3)*Nj_div_r)
                      +  der_te_IM[i][Y]*( c4(2,2,3,3)*Nj_div_r);
             }
           }
#endif /* DIM */

	    MatrixDenseAddVal(*tan, ipos+IMidx+m, jpos+Uidx+n,
			      Kstiff*factor);
	  }

	jpos += NodeDofs(ElemNode(elem, j));
      }
      ipos += NodeDofs(ElemNode(elem, i));
    }

    /*___ Impulsbilanz Mischung, Druckterm: - p I : grad eta_u ______________*/

    ipos = 0;
    for (i=0; i<nodes_te_IM; i++)
    {
      jpos = 0;
      for (j=0; j<nodes_an_p; j++)
      {
	for (m=1; m<=DIM; m++)
	{
	  Kstiff = - der_te_IM[i][Xidx+m]*val_an_p[j];

#if (DIM == 2)   
          /*    Rotationssymmetrie? Neuer Term wegen -p*Ni/r in r-Richtung   */

          if (axial && m==1)
            Kstiff += -val_an_p[j]*val_te_IM[i]/position[X];        
#endif /* DIM */
                                                               
	  MatrixAddVal(*tan, ipos+IMidx+m, jpos+Ppos, Kstiff*factor);
	}
	jpos += NodeDofs(ElemNode(elem, j));
      }
      ipos += NodeDofs(ElemNode(elem, i));
    }

    /*___ Volumenbilanz, Druckterm: k^F/gamma^FR * (grad p : grad eta_p) ____*/

    ipos = 0;
    for (i=0; i<nodes_te_VO; i++)
    {
      jpos = 0;
      for (j=0; j<nodes_an_p; j++)
      {
	Kstiff = 0.0;
	for (m=1; m<=DIM; m++)
	  Kstiff += der_te_VO[i][Xidx+m]*der_an_p[j][Xidx+m];

	Kstiff *= mat->k_F/mat->gam_FR;

	MatrixAddVal(*tan, ipos+VOpos, jpos+Ppos, Kstiff*factor);

	jpos += NodeDofs(ElemNode(elem, j));
      }
      ipos += NodeDofs(ElemNode(elem, i));
    }

  }

  return TRUE;
}


/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : TangentUP	- Bestimme Tangente auf Element-Ebene M(u,t) *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  : elem	  (i  ) - Element				     *
 *		info	  (i  ) - Zusatz-Info				     *
 *		t	  (i  ) - Zeit t				     *
 *		u	  (i  ) - Verschiebung u			     *
 *		tan	  (  o) - Matrix mit Tangente			     *
 *									     *
 * Return     : TBool		- ok?					     *
 *									     *
 * Revisions  : 13-05-96	- written by Gernot Eipper		     *
 *		11-09-96	- revised by Gernot Eipper (3D-Beschreibung) *
 *		02-05-97	- changed by G. E. (TangentUP)		     *
 *									     *
\*---------------------------------------------------------------------------*/

static	TBool	TangentUP(
PElem		elem,
const	PInfo	info,
TValue		t,
PVector		u,
PVector		up,
PVector		upp,
PMatrix        *tan)
{
#if (DIM == 2) 
  TBool         axial;                          /* Rotationssymmetrie?       */
#endif /* DIM */
  TIndex	count;				/* Zahl der Quadraturknoten  */
  TValue	factor;				/* Gewichtungsfaktor Knoten  */
  TIndex	i, j, q, m;			/* Schleifenzaehler	     */
  TIndex	ipos, jpos;			/* Positionszaehler	     */
  TValue	Mmas;				/* Massenmatrix M	     */
  TCoord	local;				/* Quadraturknoten: Lok. Pos.*/
  TValue	weight;				/* Quadraturknoten: Gewicht  */
  TValue	jacobian;			/* Quadraturknoten: Jacobi-D.*/
  TCoord	position;			/* Quadraturknoten: Position */
  TIndex	order;				/* Index der Integrationsord.*/

  /*___ Ergebnis loeschen ___________________________________________________*/

  if (! (info->flags & IF_NoClear))
    MatrixZero(*tan);
  
  /*___ Zuordnung der DOFs und Zeiger auf Felder, Materialinitialisierung ___*/

  InitDofs(elem);

#if (DIM == 2)   
  axial = ShapeTrans(elem->shape)->axial;                      
#endif
                                                               
  /*___ Integrationsschleife ueber alle Gauss-Punkte ________________________*/

  order = 0;					/* Verwende normale Ordnung  */
  count = ElemGaussCount(elem, order);		/* Anzahl Quadratur-Knoten   */
  for (q=0; q<count; q++)			/* Alle durchgehen (Integr.) */
  {
    /*___ Werte Formfunktionen am Gauss-Punkt aus ___________________________*/

    ElemGaussPoint(elem, order, q, local, &weight);	 /* Quadraturknoten  */

    if (!ShapeEval(elem, TRUE, local, position, &jacobian, value, deriv))
      return FALSE;

    factor = weight * jacobian;			/* Quadraturgewicht*Flaeche  */

    /*___ Volumenbilanz, Geschwindigkeiten: div(u_S)'_S : eta_p _____________*/

    ipos = 0;
    for (i=0; i<nodes_te_VO; i++)
    {
      jpos = 0;
      for (j=0; j<nodes_an_u; j++)
      {
	for (m=1; m<=DIM; m++)
	{
	  Mmas = val_te_VO[i]*der_an_u[j][Xidx+m];

#if (DIM == 2)   
          /*    Rotationssymmetrie? Neuer Term in r-Richtung: u/r            */
                                                               
          if (axial && m==1)                                             
            Mmas += val_an_u[j]/position[X]*val_te_VO[i];          
#endif /* DIM */

          MatrixDenseAddVal(*tan, ipos+VOpos, jpos+Uidx+m, Mmas*factor);
	}
	jpos += NodeDofs(ElemNode(elem, j));
      }
      ipos += NodeDofs(ElemNode(elem, i));
    }
  }

  return TRUE;

}


/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *									     *
 * Name       : PosihookInit	- Initialisiere lineare Elastiziteat	     *
 *									     *
 *---------------------------------------------------------------------------*
 *									     *
 * Parameter  :			-					     *
 *									     *
 * Return     : void		-					     *
 *									     *
 * Revisions  : 13-05-96	- written by Gernot Eipper		     *
 *									     *
\*---------------------------------------------------------------------------*/

void		PosihookInit()
{

  static __thread TCount tse_vars    = 4;
  static __thread char  *tse_varid[] = { VARNAME_TSE11, VARNAME_TSE12,
				VARNAME_TSE22, VARNAME_TSE33 };
  static __thread TCount wf_vars     = 2;
  static __thread char  *wf_varid[]  = { VARNAME_WF1  , VARNAME_WF2   };

  type = PhysDefine("Posihook",			/* Name der Physik	     */
		    6,				/* Anzahl Materialparameter  */
#if   (DIM == 2)
		    15,				/* Anzahl interne Variablen  */
#elif (DIM == 3)
		    22,				/* Anzahl interne Variablen  */
#endif
		    0,				/* Anzahl History-Variablen  */
		    Initialize,			/* Initialisierung	     */
		    Cleanup,			/* Speicherfreigabe	     */
		    Residual,			/* Residuum r = F(t,u,up)    */
		    TangentU,			/* Tangente K = dF/du	     */
		    TangentUP,          /* Tangente C = dF/dup	     */
            NULL);			    /* Tangente M = dF/dupp	     */

  PhysVarDef (type, "SIG11", "Totale Spannung 1-1");
  PhysVarDef (type, "SIG12", "Totale Spannung 1-2 bzw. 2-1");
  PhysVarDef (type, "SIG22", "Totale Spannung 2-2");
  PhysVarDef (type, "SIG33", "Totale Spannung 3-3");

  PhysVarDef (type, "TSE11", "Extra-Spannung 1-1");
  PhysVarDef (type, "TSE12", "Extra-Spannung 1-2 bzw. 2-1");
  PhysVarDef (type, "TSE22", "Extra-Spannung 2-2");
  PhysVarDef (type, "TSE33", "Extra-Spannung 3-3");

  PhysVarDef (type, "EPS11", "Dehnung 1-1");
  PhysVarDef (type, "EPS12", "Dehnung 1-2 bzw. 2-1");
  PhysVarDef (type, "EPS22", "Dehnung 2-2");
  PhysVarDef (type, "EPS33", "Dehnung 3-3");

  PhysVarDef (type, "P"  , "Poredruck");

  PhysVarDef (type, "WF1"  , "Sickergeschwindigkeit 1");
  PhysVarDef (type, "WF2"  , "Sickergeschwindigkeit 2");


#if (DIM == 3)

  PhysVarDef (type, "SIG13", "Totale Spannung 1-3 bzw. 3-1");
  PhysVarDef (type, "SIG23", "Totale Spannung 2-3 bzw. 3-2");

  PhysVarDef (type, "TSE13", "Extra-Spannung 1-3 bzw. 3-1");
  PhysVarDef (type, "TSE23", "Extra-Spannung 2-3 bzw. 3-2");

  PhysVarDef (type, "EPS13", "Dehnung 1-3 bzw. 3-1");
  PhysVarDef (type, "EPS23", "Dehnung 2-3 bzw. 3-2");

  PhysVarDef (type, "WF3"  , "Sickergeschwindigkeit 3");

#endif /* DIM */

  /*___ Variablen fuer Fehlerschaetzung definieren __________________________*/

  PhysEstDef(type, tse_vars, tse_varid);
  PhysEstDef(type,  wf_vars,  wf_varid);
}

/*______________________________ End of File ________________________________*/

