#------------------------------------------------------------------------------
#
#				     PANDAS (Deutsch)
#
#	     Porous media Adaptive Nonlinear finite element solver
#		    based on Differential Algebraic Systems
#
#                       Institut fuer Mechanik (Bauwesen)
#     Universitaet Stuttgart, Pfaffenwaldring 7, 70569 Stuttgart, Germany
# 			      Tel: ++49-711-685-66346
#                     http://www.mechbau.uni-stuttgart.de/ls2
#                            http://www.get-pandas.com
#
#            Copyright (c) 2000-2009 by Institut fuer Mechanik (Bauwesen)
#
#------------------------------------------------------------------------------

SCHNELLSTART:
=============

1.) Notwendige Betriebssystempakete:
------------------------------------
make
gcc
gfortran
libc6-dev
libg2c-dev (nur fuer Ubuntu 8.04: universe repository)
libx11-dev


2.) Verzeichnis zum kompilieren von Randwertproblemen (RWPen):
--------------------------------------------------------------
cd src/app


3.) Auflisten der geg. RWPe:
-----------------------------
ls -l apps


4.a) Optimiertes Uebersetzen:
-----------------------------
./mkprob <RWP>


4.b) Debugfaehiges Uebersetzen:
-------------------------------
./debug <RWP>

4.c) Optimiertes Uebersetzen als Bibliothek fuer Abaqus:
--------------------------------------------------------
./mkabaqus <RWP>


4.d) Debugfaehiges Uebersetzen als Bibliothek fuer Abaqus:
----------------------------------------------------------
./debugabaqus <RWP>


5.a) PANDAS-Rechnung starten:
---------------------
cd apps/<RWP>
./pandas
run cmd

5.b) Abaqus-Rechnung starten:
---------------------
cd apps/<RWP>
abaqus -j <jobname> -user uel int

6) Benutzerhandbuch:
---------------------
Eine detailreiche Anleitung findet sich in dem Benutzerhandbuch pandas.pdf


VERSIONSHISTORIE:
=================

#______________________________________________________________________________
#
#	Version:	5.X
#	Date:		2010/10/10
#
#==============================================================================
#
# * Zusammenlegung der 2-d und 3-d PANDAS Bibliotheken
#
# * XFEM als Modul hinzugefuegt (ersetzt XFEM-Flag aus general.mak)
#
# * "neue" mkprob/debug Versionen
#
# * "neues" Verzeichnis src/extern (gab's schon ab PANDAS v4.3.XX)
#   (Inhalt: externe Bibliotheken; NICHT in Release-/Distri-Version enthalten)
#
#______________________________________________________________________________
#
#	Version:	4.4
#	Date:		2010/08/27
#
#==============================================================================
#
# * Kompatibilitaet zu neueren Ubuntu Versionen (>8.04) hergestellt:
#   - neue netlibs-/syslibs32 Bibliotheken
#   - VIELE Bugfixes (Update der vorherigen Versionen dringend empfohlen!)
#
# * PANDAS/ABAQUS-Schnittstelle inkl. Anpassung Benutzerhandbuch
#
# * PANDAS Hilfsprogramm verbessert:
#   - src/tools/visPandasMesh : Wechsel der Visualisierungsbibliothek (VTK)
#
# * PANDAS Hilfsprogramme erweitert:
#   - src/tools/exo2pandas -> mesh2pandas: Uebersetzen von CUBIT EXODUS II und
#     GMSH ASCII Dateien in PANDAS Netze
#
# * Benutzerhandbuch inhaltlich aktualisiert (PDF-Links)
#
# * Neue Beispiel-Applikation "2d_crack": Extended Finite Element Method (XFEM)
#   !!! noch nicht fertiggestellt !!!!
#
# * Neue Beispiel-Applikation "2d_wave": Time-Discontinuous Galerkin Method (DGT)
#   !!! noch nicht fertiggestellt !!!
#
#______________________________________________________________________________
#
#	Version:	4.3
#	Date:		2009/01/16
#
#==============================================================================
#
# * Neuer Verzeichnisbaum dev fuer Entwicklerwerkzeuge und -info
#   (NICHT in Release-/Distri-Version enthalten)
#
# * Neue Dokumentationsmodule:
#   - Referencecard (doc/ref)
#   - Specifications (doc/spec)
#
# * Benutzerhandbuch inhaltlich/optisch aktualisiert
#
# * Neue Beispiel-Applikation "{2|3}d_liner"
#   - Modul Poshhoth (2D/3D) inkl. Dokumentation
#
# * Neue Beispiel-Applikation "{2|3}d_liner_plast"
#   - Modul Poshevpt (2D/3D) inkl. Dokumentation
#
# * Neue Beispiel-Applikation "2d_swellingmu"
#   - Modul Posichmu (2D) inkl. Dokumentation
#
# * Bugfix in lokaler Tangente (Modul Matlinpl)
#
# * PANDAS Hilfsprogramme hinzugefuegt:
#   - src/tools/changeMesh : Links zu PANDAS Netzdateien erstellen
#   - src/tools/clean      : PANDAS Ausgabedateien in Verzeichnis verschieben
#   - src/tools/exo2pandas : Uebersetzen von EXODUS II Dateien in PANDAS Netze
#   - src/tools/getNodeNum : Knotenermittlung um gegebenen Punkt
#   - src/tools/getTecData : Auslesen von Tecplot-Dateien
#
# * Option: zentraler Differenzenquotient fuer numerische Tangente fuehrt
#           zu besserer Konvergenz - muss in mak{32|64}/general.mak
#           "ZDIFF = {TRUE|FALSE}" aktiviert werden!
#
# * Automatische Umschaltung zwischen 2D und 3D durch Prefix 2d_/3d_
#
# * XFEM Funktionen in Bibliothek xfem.c/h (lib2) ausgelagert
#
# * XFEM implementiert:
#   - Erweiterung der FE muss in mak{32|64}/general.mak
#     "XFEM = {TRUE|FALSE}" aktiviert werden!
#______________________________________________________________________________
#
#	Version:	4.2.6/.7/.8
#	Date:		2008/07/31
#
#==============================================================================
#
# * 64bit Bibliotheken/-Header aktualisiert
#______________________________________________________________________________
#
#	Version:	4.2.5
#	Date:		2008/07/30
#
#==============================================================================
#
# * Fortran Compiler g77 (wird nicht mehr weiterentwickelt) durch gfortran
#   ersetzt -> Achtung: neue Abhaengigkeit in den Betriebssystempaketen
#
# * 64bit ncurses-Bibliothek/-Header aktualisiert
#______________________________________________________________________________
#
#	Version:	4.2.4
#	Date:		2008/07/17
#
#==============================================================================
#
# * 64bit X11-Bibliothek/-Header Suchpfad auf Cluster leonardo angepasst
#______________________________________________________________________________
#
#	Version:	4.2.3
#	Date:		2008/03/10
#
#==============================================================================
#
# * Bugfix...
#______________________________________________________________________________
#
#	Version:	4.2.2
#	Date:		2008/03/10
#
#==============================================================================
#
# * mkprob/debug-Skript Optimierung (pandas.exe -> pandas.bin)
#
# * X11-Bibliothek/-Header aus PANDAS Struktur entfernt - X11 somit wieder
#   notwendiges Betriebssystempaket
#_____________________________________________________________________________
#
#	Version:	4.2.1
#	Date:		2007/12/11
#
#==============================================================================
#
# * CPU-Zeitmessung auf ANSI C Standard umgestellt
#   (CLK_TCK/CLOCKS_PER_SEC Fehler behoben)
#
# * Tecplot-Ausgabe (inkl. quadratischer Elemente) optimiert
#
# * wanne-/cube_tetra-Beispiele um Tecplot-Ausgabe erweitert
#______________________________________________________________________________
#
#	Version:	4.2
#	Date:		2007/10/09
#
#==============================================================================
#
# * 64bit-Prozessor Unterstuetzung
#
# * Automatisches Unterscheiden der Prozessorarchitektur (32/64bit)
#
# * Tecplot-Export von quadratischen Elementen (fuer PANPost)
#
# * Umstellung der PANDAS Struktur:
#   - nunmehr unabhaengig von Standard Mechbau-Installation
#   - "out of the box" lauffaehig auf neueren Linux Versionen wie z.B.
#     Ubuntu (z.Zt. v7.10)
#   - Netlib-, Standardbibliotheken und Triangle Netzgenerator in PANDAS
#     Verzeichnisstruktur eingebunden
#   - keine Unterscheidung mehr zwischen Unix-Derivaten (Standard: Linux)
#
# * Tcl/Tk-Abhaengigkeiten weitestgehend entfernt (Bibliotheken werden nicht
#   mehr vorausgesetzt, Codereste sind aber immer noch vorhanden)
#
# * CVS Versionsmanagement auf Subversion umgestellt
#
#------------------------------------------------------------------------------
#
#                               PANDAS (english)
#             Translated by ChatGPT (GPT-6), December 2026
#       Porous media Adaptive Nonlinear finite element solver
#                  based on Differential Algebraic Systems
#
#                       Institute of Applied Mechanics
#            University of Stuttgart, Pfaffenwaldring 7
#                  70569 Stuttgart, Germany
#                  Tel: ++49-711-685-66346
#                http://www.mechbau.uni-stuttgart.de/ls2
#                     http://www.get-pandas.com
#
#           Copyright (c) 2000-2009 by Institute of Applied Mechanics
#
#------------------------------------------------------------------------------

QUICK START:
============

1.) Required operating system packages:
----------------------------------------
make
gcc
gfortran
libc6-dev
libg2c-dev (Ubuntu 8.04 only: universe repository)
libx11-dev


2.) Directory for compiling boundary value problems (BVPs):
------------------------------------------------------------
cd src/app


3.) List of available boundary value problems:
-----------------------------------------------
ls -l apps


4.a) Optimised compilation:
---------------------------
./mkprob <BVP>


4.b) Debug compilation:
-----------------------
./debug <BVP>


4.c) Optimised compilation as a library for Abaqus:
----------------------------------------------------
./mkabaqus <BVP>


4.d) Debug compilation as a library for Abaqus:
------------------------------------------------
./debugabaqus <BVP>


5.a) Run a PANDAS simulation:
-----------------------------
cd apps/<BVP>
./pandas
run cmd


5.b) Run an Abaqus simulation:
------------------------------
cd apps/<BVP>
abaqus -j <jobname> -user uel int


6.) User manual:
----------------
Detailed instructions can be found in the user manual pandas.pdf.


VERSION HISTORY:
================

#______________________________________________________________________________
#
#   Version:    5.X
#   Date:       2010/10/10
#
#==============================================================================
#
# * Merging of the 2D and 3D PANDAS libraries
#
# * XFEM added as a module (replacing the XFEM flag in general.mak)
#
# * Introduction of the "new" mkprob/debug versions
#
# * New directory src/extern (already present since PANDAS v4.3.XX)
#   (Contents: external libraries; NOT included in release/distribution
#   versions)
#
#______________________________________________________________________________
#
#   Version:    4.4
#   Date:       2010/08/27
#
#==============================================================================
#
# * Compatibility with newer Ubuntu versions (>8.04) established:
#   - New netlibs-/syslibs32 libraries
#   - Numerous bug fixes (updating previous versions is strongly recommended!)
#
# * PANDAS/Abaqus interface, including corresponding updates to the user manual
#
# * PANDAS utility improved:
#   - src/tools/visPandasMesh: switched visualisation library (VTK)
#
# * PANDAS utilities extended:
#   - exo2pandas -> mesh2pandas: conversion of CUBIT EXODUS II and
#     GMSH ASCII files into PANDAS meshes
#
# * User manual updated in terms of content (PDF links)
#
# * New example application "2d_crack": Extended Finite Element Method (XFEM)
#   !!! not yet completed !!!
#
# * New example application "2d_wave": Time-Discontinuous Galerkin Method (DGT)
#   !!! not yet completed !!!
#
#______________________________________________________________________________
#
#   Version:    4.3
#   Date:       2009/01/16
#
#==============================================================================
#
# * New directory tree dev for developer tools and documentation
#   (NOT included in release/distribution versions)
#
# * New documentation modules:
#   - Reference card (doc/ref)
#   - Specifications (doc/spec)
#
# * User manual updated in terms of content and layout
#
# * New example applications "{2|3}d_liner"
#   - Poshhoth module (2D/3D), including documentation
#
# * New example applications "{2|3}d_liner_plast"
#   - Poshevpt module (2D/3D), including documentation
#
# * New example application "2d_swellingmu"
#   - Posichmu module (2D), including documentation
#
# * Bug fix in the local tangent (Matlinpl module)
#
# * PANDAS utilities added:
#   - src/tools/changeMesh: create links to PANDAS mesh files
#   - src/tools/clean: move PANDAS output files into a separate directory
#   - src/tools/exo2pandas: convert EXODUS II files into PANDAS meshes
#   - src/tools/getNodeNum: identify nodes around a given point
#   - src/tools/getTecData: read Tecplot files
#
# * Option: central difference quotient for the numerical tangent provides
#   improved convergence. Must be enabled in mak{32|64}/general.mak using
#   "ZDIFF = {TRUE|FALSE}"!
#
# * Automatic switching between 2D and 3D based on the prefix 2d_/3d_
#
# * XFEM functions moved to the library xfem.c/h (lib2)
#
# * XFEM implemented:
#   - The FE must be extended by setting "XFEM = {TRUE|FALSE}" in
#     mak{32|64}/general.mak!
#
#______________________________________________________________________________
#
#   Version:    4.2.6/.7/.8
#   Date:       2008/07/31
#
#==============================================================================
#
# * Updated 64-bit libraries and header files
#
#______________________________________________________________________________
#
#   Version:    4.2.5
#   Date:       2008/07/30
#
#==============================================================================
#
# * Replaced the Fortran compiler g77 (no longer maintained) with gfortran
#   -> Note: this introduces a new dependency in the operating system packages
#
# * Updated 64-bit ncurses library and header files
#
#______________________________________________________________________________
#
#   Version:    4.2.4
#   Date:       2008/07/17
#
#==============================================================================
#
# * Adjusted the 64-bit X11 library/header search path for the Leonardo cluster
#
#______________________________________________________________________________
#
#   Version:    4.2.3
#   Date:       2008/03/10
#
#==============================================================================
#
# * Bug fix...
#
#______________________________________________________________________________
#
#   Version:    4.2.2
#   Date:       2008/03/10
#
#==============================================================================
#
# * Optimisation of the mkprob/debug scripts (pandas.exe -> pandas.bin)
#
# * Removed the X11 library and header files from the PANDAS directory
#   structure; X11 is therefore once again a required operating system package
#
#______________________________________________________________________________
#
#   Version:    4.2.1
#   Date:       2007/12/11
#
#==============================================================================
#
# * CPU time measurement converted to the ANSI C standard
#   (CLK_TCK/CLOCKS_PER_SEC error fixed)
#
# * Optimised Tecplot output (including quadratic elements)
#
# * Added Tecplot output to the wanne/cube_tetra examples
#
#______________________________________________________________________________
#
#   Version:    4.2
#   Date:       2007/10/09
#
#==============================================================================
#
# * Support for 64-bit processors
#
# * Automatic detection of processor architecture (32/64-bit)
#
# * Tecplot export of quadratic elements (for PANPost)
#
# * Restructuring of the PANDAS directory structure:
#   - No longer dependent on the standard Mechbau installation
#   - Ready to run "out of the box" on newer Linux versions, such as Ubuntu
#     (currently v7.10)
#   - Netlib, standard libraries and the Triangle mesh generator integrated
#     into the PANDAS directory structure
#   - No longer any distinction between Unix derivatives (Linux by default)
#
# * Tcl/Tk dependencies largely removed (libraries are no longer required,
#   although some legacy code remains)
#
# * CVS version control system replaced by Subversion
#
#______________________________________________________________________________