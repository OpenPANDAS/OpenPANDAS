/*---------------------------------------------------------------------------*\
 *
 *	Module:		config.h
 *	Description:	User configuration file
 *
 *	File name:	$RCSfile: config2.h,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/mak/config2.h,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: blome $
 *	Version:	$Revision: 4.1 $ ($State: Exp $)
 *	Date:		$Date: 2000/12/03 15:37:18 $
 *
 *---------------------------------------------------------------------------*
 * $Log: config2.h,v $
 * Revision 4.1  2000/12/03 15:37:18  blome
 * Schalter fuer MATLINPL_SLOWCODE
 *
 * Revision 4.0  1999/12/22 11:37:12  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.1  1999/02/19 17:28:15  ellsiepe
 * - Compiler-Switches (-D...) werden nicht mehr im app/Makefile                     sondern in mak/config2.h (2-d) bzw. mak/config3.h (3-d) gesetzt
 * - Object-Files werden je nach Rechner-Architektur getrennt abgelegt
 *   z.B. unter obj2/linux, obj2/irix, obj3/aix usw.
 *
\*---------------------------------------------------------------------------*/

#ifndef	CONFIG_H     					/* include only once */
#define CONFIG_H

/*---------------------------------------------------------------------------*/
/* Global: Sprache einstellen (ENGLISH / GERMAN)                             */
#define	ENGLISH
#undef	GERMAN

/*---------------------------------------------------------------------------*\
 * Matrix: Einschalten von linearen Loesern
 *	   MA_USE_BANDED	- Bandloeser aus LAPACK
 *	   MA_USE_SPARSKIT	- Iterative Loeser aus SparsKit2
 *	   MA_USE_PROFILE	- Direkter Profil-Loeser aus FEAP
 *	   MA_USE_SPARSE13	- Direkter Sparse-Loeser aus SPARSE 1.3
 *	   MA_USE_MESCHACH	- Direkter Sparse-Loeser aus MESCHACH
 *	   MA_USE_SUPERLU	- Direkter Sparse-Loeser aus SuperLU
 *
 *         WICHTIG: in mak/general.mak die entsprechenden Libs dazubinden!
 */
#define	MA_USE_BANDED
#define	MA_USE_SPARSKIT
#define	MA_USE_PROFILE
#undef	MA_USE_SPARSE13
#undef	MA_USE_MESCHACH
#undef	MA_USE_SUPERLU



/*---------------------------------------------------------------------------*/
/* Main: Lizenz nicht ueberpruefen                                           */
#define	DONT_CHECK_LICENSE

/*---------------------------------------------------------------------------*/
/* Memory: Speicherstatistik mitfuehren und anzeigen, Kommando 'mem'         */
#define	STAT_MEM

/*---------------------------------------------------------------------------*/
/* Threads-Unterstuetzung (NICHT STABIL, ALPHA!)                             */
#undef	USE_THREADS

/*---------------------------------------------------------------------------*/
/* Pos?levp: Filtergeschwindigkeit n^F w_F                                   */
/* statt Sickergeschwindigkeit     w_F      in WF1/WF2(/WF3)                       */
#undef	USE_FILTER

/*---------------------------------------------------------------------------*/
/* MatLinpl: Glockenkurve als Stoerung fuer Scherbandbildung	             */
#define	MATLINPL_BELL

/*---------------------------------------------------------------------------*/
/* MatLinpl: Verrauschung von Lambda                                         */
#define MATLINPL_RANDOM

/*---------------------------------------------------------------------------*/
/* MatLinpl: Inkrementelles Verfahren, falls keine Konvergenz im lok. Newton */
/* ACHTUNG: NICHT von Hand umstellen - wird automatisch (Makefile) geaendert */
#define MATLINPL_INCR

/*---------------------------------------------------------------------------*/
/* MatLinpl: Inkrementelle Spannungsberechnung bei Plastitzitaet 	         */
#define	MATLIPHS_INCR

/*---------------------------------------------------------------------------*/
/* MatLinpl: Anzeige des maximalen Fliesswerts bei Viskoplastizitaet         */
#define	MATLINPL_MAXVISCO

/*---------------------------------------------------------------------------*/
/* MatLinpl: Verwende langsameren (und lesbaren) Code                        */
#undef MATLINPL_SLOWCODE

#undef DREIPHASEN                        /* Schalter fuer statische Gasphase */
#undef MATCONPL_INCR

/*---------------------------------------------------------------------------*/
/* TCL/TK: kein TCL/TK verwenden !!                                          */
#define	DONT_USE_TCLTK
#undef	USE_TCLTK

/*---------------------------------------------------------------------------*/
/* GRAF: Erweiterungen ("Dirty Hacks") von Tobias Graf                       */
/* ACHTUNG: NICHT von Hand umstellen - wird automatisch (Makefile) geaendert */
#undef USE_GRAF

/*---------------------------------------------------------------------------*/
/* Zentraler Differenzenquotient fuer numerische Tangente (bessere Konv.)    */
/* ACHTUNG: NICHT von Hand umstellen - wird automatisch (Makefile) geaendert */
#undef USE_ZDIFF

/*---------------------------------------------------------------------------*/
/* Werte < Maschinengenauigkeit zu Null (wenn angegeben "SCREWU(x)")         */
/* ACHTUNG: NICHT von Hand umstellen - wird automatisch (Makefile) geaendert */
#undef NITPICK

/*---------------------------------------------------------------------------*/
/* Benutze History Variablen auf dem Rand um implizite Randbedingungen zu    */
/* berechenen								     */
/* ACHTUNG: NICHT von Hand umstellen - wird automatisch (Makefile) geaendert */
#undef IMPLICITBC

/*---------------------------------------------------------------------------*/
/* Quadraturformel f�r Tetraeder nach Stroud 1971 (default ist Zienkiewicz)  */
/* ACHTUNG: NICHT von Hand umstellen - wird automatisch (Makefile) geaendert */
#undef USE_QUADSTR

#endif	/* CONFIG_H */

/*______________________________ End of File ________________________________*/
