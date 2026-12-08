#------------------------------------------------------------------------------
#
#				     PANDAS
#
#	     Porous media Adaptive Nonlinear finite element solver
#		    based on Differential Algebraic Systems
#
#				 Peter Ellsiepen
#			Institut fuer Mechanik (Bauwesen)
#     Universitaet Stuttgart, Pfaffenwaldring 7, 70550 Stuttgart, Germany
#			      Tel: ++49-711-685-6341
#		  e-mail:  ellsiepen@mechbau.uni-stuttgart.de
#
#		  Copyright (c) 1994-1999 by Peter Ellsiepen
#
#------------------------------------------------------------------------------
#
#	File:		Makefile Include
#	Description:	Allgemeine Einstellungen
#
#	File name:	$RCSfile: general.mak,v $
#	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/mak/general.mak,v $
#	Author:		Peter Ellsiepen
#	Last update:	$Author: ellsiepe $
#	Version:	$Revision: 4.0 $
#	Date:		$Date: 1999/12/22 11:37:12 $
#
#------------------------------------------------------------------------------
# $Log: general.mak,v $
# Revision 4.0  1999/12/22 11:37:12  ellsiepe
# PANDAS Release 4.0
#
# Revision 3.18  1999/11/17 16:35:42  ellsiepe
# Umstellung aller *.mak Files und Config-Files auf beliebiges "/usr/local"
#
# Revision 3.17  1999/11/15 16:51:05  ellsiepe
# Einbindung der GNU readline Bibliothek fuer die Kommandozeile
#
# Revision 3.16  1999/02/19 20:17:02  ellsiepe
# Standard Make-Regeln fuer C- und FORTRAN-Uebersetzung in general.mak
#
# Revision 3.15  1999/02/19 17:28:15  ellsiepe
# - Compiler-Switches (-D...) werden nicht mehr im app/Makefile
#   sondern in mak/config2.h (2-d) bzw. mak/config3.h (3-d) gesetzt
# - Object-Files werden je nach Rechner-Architektur getrennt abgelegt
#   z.B. unter obj2/linux, obj2/irix, obj3/aix usw.
#
# Revision 3.14  1998/12/02 13:13:13  ellsiepe
# Neue Variable LINK zur Festlegung des Linkers
#
# Revision 3.13  1998/09/14 18:32:24  ellsiepe
# Ueberarbeitung mak-Files fuer Multiplatform-/Multicompiler-Funktionalitaet
#
# Revision 3.12  1998/09/13 15:41:34  ellsiepe
# Include-Pfad ohne Standard-Includes (DEPPATH) fuer makedepend
#
# Revision 3.11  1998/09/11 21:14:06  ellsiepe
# Einbindung der neuen Version Tcl/Tk 8.0.3 mit [incr Widgets] 3.0
# Internationalisierung der Texte mit GNU gettext (libintl)
#
# Revision 3.10  1998/08/10 21:07:38  ellsiepe
# Leider funktioniert die ncurses lib nicht: das Fenster wird zerschossen :-(
# ... vorwaerts Leute, wir muessen zurueck: wieder alte curses lib
#
# Revision 3.9	1998/08/10 18:35:40  ellsiepe
# Suchpfad fuer Includes (INCPATH) so, dass /usr/local/include zuerst kommt
#
# Revision 3.8	1998/08/10 17:39:43  ellsiepe
# Verwendung von -lncurses statt -lcurses auf allen Plattformen (Terminal)
#
# Revision 3.7	1998/07/03 20:14:18  ellsiepe
# Reihenfolge in INCPATH veraendert: System-Includes HINTEN
#
# Revision 3.6	1998/07/03 20:01:00  ellsiepe
# Verzeichnis /usr/include im INCPATH (AIX sucht dort sonst NICHT zuerst!)
#
# Revision 3.5	1998/06/04 14:48:49  ellsiepe
# Compiler-Flags MATFLAGS (Matrix-Typen) und VISFLAGS (Grafik-Treiber)
# sind nun in general.mak und werden in allen Makefiles verwendet
#
# Revision 3.4	1998/04/02 10:15:57  ellsiepe
# Auslagerung aller Physik-Funktionen in Verzeichnis phy2 bzw. phy3
#
# Revision 3.3	1998/01/13 21:36:51  ellsiepe
# Richtige Bibliotheken fuer [incr Tcl] und [incr Tk]
#
# Revision 3.2	1997/09/26 11:26:58  ellsiepe
# Umstellung auf Trennung 2D/3D-Version in verschiedenen Verzeichnissen
#
# Revision 3.1	1997/08/29 15:05:23  ellsiepe
# Variable CVSDIR entfernt (das CVS-Verzeichnis kann in Makefiles nicht
# abgefragt werden, da man es nicht lesen kann!)
#
# Revision 3.0	1997/08/27 17:01:57  ellsiepe
# PANDAS RELEASE 3.0
#
# Revision 2.1	1997/05/21  13:42:10  ellsiepe
# Einbindung von Tcl/Tk: Symbol TCLLIBS fuer Verwendung im APP-Makefile
#
# Revision 2.0	1997/04/15  09:54:13  ellsiepe
# PANDAS RELEASE 2.0
#
# Revision 1.1	1996/11/06  19:19:51  ellsiepe
# Initial revision
#
#------------------------------------------------------------------------------

ABQBASE=/opt/apps/abaqus/6.14-1

#----- Dimension --------------------------------------------------------------

DIM=3

#----- Shell ------------------------------------------------------------------

SHELL	= /bin/sh

#----- Betriebssystem ( app/Makefile: include ../mak/$(OSTYPE).mak ) ----------

OSTYPE	= linux

#----- matlinpl_inc -

MATLINPL_INCR = TRUE

#----- Zentraler Differenzenquotient fuer numerische Tangente (bessere Konv.) -

ZDIFF	= FALSE

#----- Werte < Maschinengenauigkeit zu Null (wenn angegeben "SCREWU(x)") ------

NITPICK	= FALSE

#----- IMPLICITBC Erweiterung aktivieren --------------------------------------

IMPLBC	= FALSE

#----- Quadraturformel f�r Tetraeder nach Stroud 1971 (default ist Zienkiewicz)

QUADSTR	= FALSE

#----- Verwende Soap-Server

SOAP    = TRUE

#----- Directories ------------------------------------------------------------

LIBDIR	= ../lib
PHYDIR	= ../phy$(DIM)
SYSDIR	= ../syslibs
NETDIR	= ../netlibs

#----- Compiler flags ---------------------------------------------------------

#FC	= f77
#CC	= cc
#F77	= f77
#LINK	= cc

# DEPPATH: Pfad zu den Include-Dateien fuer die Abhaengigkeiten
#	   (OHNE Standard-Includes, damit Makefiles plattformunabhaengig sind!)
# INCPATH: Pfad zu den Include-Dateien fuer die Uebersetzung
# INCLUDE: Kopie von INCPATH zur Verwendung in $(OSTYPE).mak
#	   (falls man INCPATH erweitern moechte; rekursive Definition verboten)

DEPPATH = -I$(PHYDIR) -I$(LIBDIR)

INCPATH =  $(DEPPATH) -I$(LOCDIR)/include -I$(SYSDIR)/include -I$(NETDIR)/include -I$(ABQBASE)/code/bin/SMAExternal/pmpi-9.1.2/include/ -I$(ABQBASE)/code/include
#INCPATH =  $(DEPPATH) -I$(LOCDIR)/include -I$(SYSDIR)/include -I$(NETDIR)/include -I/opt/apps/abaqus/6.13-1/code/bin/SMAExternal/pmpi-8.3/include -I/opt/apps/abaqus/6.13-1/code/include/
INCLUDE =  $(DEPPATH) -I$(LOCDIR)/include -I$(SYSDIR)/include -I$(NETDIR)/include

# OPTIM: fuer Optimierungs- bzw. Debug-Flags
# CARCH: fuer zusaetzliche Defines sowie Spezialitaeten je nach Architektur
# FARCH: das gleiche fuer FORTRAN
# LARCH: das gleiche beim Linken

#OPTIM	= -g
CARCH	= -DEBUG
FARCH	=
LARCH	=

# ARFLAGS: Flags fuer den Bibliotheksverwalter (ar)

ARFLAGS = rc

#----- Libraries / Linker flags -----------------------------------------------

# Libraries fuer Tcl/Tk
#TCLLIBS = -litk3.0 -litcl3.0 -ltk8.0 -ltcl8.0
#TCLLIBS =



# Libraries fuer schwach besetzte Matrizen / lineare Loeser
MATLIBS = -lskit
#MATLIBS = -lsparse13  -lsuperlu

# Libraries fuer NetLib Pakete
#NETLIBS = -lminpack -ltspack -llapack -lblas
NETLIBS = -ltspack -llapack -lblas 


# Libraries fuer Terminal-Steuerung (ncurses)
#	    und Internationalisierung mit GNU gettext (intl)
#	    und Eingaben (readline)
#SYSLIBS = -lreadline -lhistory -lncurses -lintl
SYSLIBS = -lreadline -lhistory -lncurses

# Standard libraries (math. Funktionen / C / Debugging)
STDLIBS = -lm -lc

# Libraries fuer PANDAS (mehrfach angegeben wegen "dummer" Linker)
#PANLIBS =  -lpanphy$(DIM) -lpandas$(DIM) \
#	   -lpanphy$(DIM) -lpandas$(DIM)

PANLIBS = -lpandas -lpanphy$(DIM) 

# Library Suchpfad
#LIBPATH = -L$(LOCDIR)/lib

#----- Dateien ----------------------------------------------------------------

TXTFILE	= ../locale/pandas.pot
#OBJDIR	= ../obj/$(OSTYPE)
OBJDIR = ../obj/$(DIM)/$(OSTYPE)

#----- Standard-Targets -------------------------------------------------------

.c.o:
	$(CC) $(CFLAGS) -c $*.c

.f.o:
	$(FC) $(FFLAGS) -c $*.f

pre_compile:
	for f in $(OFILES) $(LIB); do \
	  if test -f $(OBJDIR)/$$f; then mv $(OBJDIR)/$$f .; fi; \
	done

post_compile:
	test -d $(OBJDIR) || mkdir -p $(OBJDIR)
	for f in $(OFILES) $(LIB); do \
	  if test -f $$f; then mv $$f $(OBJDIR); fi; \
	done

#----- End of File ------------------------------------------------------------
