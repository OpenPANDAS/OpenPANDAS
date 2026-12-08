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
#	Description:	Spezielle Einstellungen:
#			PC/iX86 unter Linux 1.3 (ELF) oder Linux 2.0 (ELF)
#
#	File name:	$RCSfile: linux.mak,v $
#	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/mak/linux.mak,v $
#	Author:		Peter Ellsiepen
#	Last update:	$Author: ammann $
#	Version:	$Revision: 4.1 $
#	Date:		$Date: 2000/02/17 08:46:06 $
#
#------------------------------------------------------------------------------
# $Log: linux.mak,v $
# Revision 4.1  2000/02/17 08:46:06  ammann
# Option -w bei OPTIM eingefuegt --> keine Warnungen mehr
#
# Revision 4.0  1999/12/22 11:37:12  ellsiepe
# PANDAS Release 4.0
#
# Revision 3.10  1999/11/17 16:35:43  ellsiepe
# Umstellung aller *.mak Files und Config-Files auf beliebiges "/usr/local"
#
# Revision 3.9  1999/11/15 16:51:05  ellsiepe
# Einbindung der GNU readline Bibliothek fuer die Kommandozeile
#
# Revision 3.8  1999/02/19 17:28:16  ellsiepe
# - Compiler-Switches (-D...) werden nicht mehr im app/Makefile
#   sondern in mak/config2.h (2-d) bzw. mak/config3.h (3-d) gesetzt
# - Object-Files werden je nach Rechner-Architektur getrennt abgelegt
#   z.B. unter obj2/linux, obj2/irix, obj3/aix usw.
#
# Revision 3.7	1998/12/21 15:49:53  ellsiepe
# Wegen g77 wird -lg2c gebraucht ... das muss man nicht verstehen
#
# Revision 3.6	1998/12/02 13:11:57  ellsiepe
# Neue Anpassung fuer Uebersetzung mit GCC
#
# Revision 3.5	1998/09/14 18:32:25  ellsiepe
# Ueberarbeitung mak-Files fuer Multiplatform-/Multicompiler-Funktionalitaet
#
# Revision 3.4	1998/08/10 17:39:43  ellsiepe
# Verwendung von -lncurses statt -lcurses auf allen Plattformen (Terminal)
#
# Revision 3.3	1998/02/20 13:50:47  ellsiepe
# Aenderungen fuer Uebersetzung mit GNU C auf SGI/IRIX 6.2 (fuer gdb-Benutzung)
#
# Revision 3.2	1998/02/19 09:36:04  ellsiepe
# Ohne POSIX Thread-Library (-lpthreads), da sonst Fehlermeldung,
# wenn ohne -DUSE_THREADS uebersetzt wird ...
#
# Revision 3.1	1998/01/14 08:14:12  ellsiepe
# Bibliotheken fuer Multi-Threading mit POSIX Threads (pthreads)
#
# Revision 3.0	1997/08/27 17:01:58  ellsiepe
# PANDAS RELEASE 3.0
#
# Revision 2.0	1997/04/15  09:54:13  ellsiepe
# PANDAS RELEASE 2.0
#
# Revision 1.2	1996/12/10  17:01:54  ellsiepe
# SOURCES-Regel fuer RCS-Abhaengigkeiten
#
# Revision 1.1	1996/11/06  19:34:03  ellsiepe
# Initial revision
#
#------------------------------------------------------------------------------

#
# GCC sucht zunaechst unter den mit -I angegebenen Verzeichnissen nach
# Include-Dateien, dann im eigenen Bereich und ZUM SCHLUSS unter /usr/include.
# Daher kann der INCPATH bleiben wie in general.mak gesetzt!
#
 
#
# Choose compilers
#
# use intel compiler suite on 'LEAD' cluster
#ifeq ($(HOSTNAME),lead)
#  CC	= icc
#  FC	= ifort
#  F77	= ifort
#  LINK	= ifort
#else
#  CC	= gcc
#  FC	= gfortran
#  F77	= gfortran
#  LINK	= gfortran
#endif

CC	= gcc
FC	= gfortran
F77	= gfortran
LINK	= gfortran
CXX=gcc
#
# Optimierungs-Einstellungen
# (Spezielle Optimierung fuer i486)
#
# -w --> keine Warnungen mehr !!!

  OPTIM	= -no-pie -O3 -funroll-loops -fomit-frame-pointer -ffast-math


#LINARCH = -m486
LINARCH	= -no-pie
DEBUG	=

#
# Debugging-Einstellungen fuer gdb/ddd Debugger
#
# -DEBUG nur, wenn auch Zusatz-Meldungen von PANDAS gewuenscht sind
#
#OPTIM	= -g3
#LINARCH	= -m486
#DEBUG	=
##DEBUG = -DEBUG

#
# Compiler-Flags fuer C:
#
CARCH	= $(LINARCH) -DCPU=586 $(DEBUG) \
	  -Wmissing-prototypes -Wmissing-declarations -Wall \
	  -Wpointer-arith -Winline -Wcast-align -Wno-implicit-int -Wno-unused

#
# Compiler-Flags fuer FORTRAN:
#
FARCH	= $(LINARCH)

#
# Linker-Flags
#
LARCH	= $(LINARCH)

#
# Verwendung der PentiumPro-BLAS aus dem ASCI-Red Projekt
#
#NETLIBS = -lminpack -ltspack -llapack -lblas_ppro

#
# Standard libraries (math. Funktionen / C / Debugging)
#
#STDLIBS = -lXt -lSM -lICE -ldl -lg2c -lc -lm
# ACHTUNG: NICHT von Hand umstellen - wird automatisch (Makefile) geaendert
STDLIBS = -ldl -lgfortran -lc -lm
#
# Library Suchpfad (lib_fpic: mit -fPIC flag compilierter code)
#
  LIBPATH = -L$(LOCDIR)/lib \
	  -L$(NETDIR)/lib \
	  -Wl,"-rpath" -Wl,"../../../netlibs/lib"


#----- End of File ------------------------------------------------------------
