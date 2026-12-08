#------------------------------------------------------------------------------
# 									 
# 				     PANDAS 				 
# 									 
# 	     Porous media Adaptive Nonlinear finite element solver	 
# 		    based on Differential Algebraic Systems		 
# 									 
# 				 Peter Ellsiepen			 
#                       Institut fuer Mechanik (Bauwesen)                
#     Universitaet Stuttgart, Pfaffenwaldring 7, 70550 Stuttgart, Germany
# 			      Tel: ++49-711-685-6342			 
#                 e-mail:  ellsiepen@mechbau.uni-stuttgart.de            
# 									 
#                 Copyright (c) 1994-1999 by Peter Ellsiepen             
# 									 
#------------------------------------------------------------------------------
# 
#       File:		Application Makefile
#       Description:	Makefile fuer Anwendungen mit Benutzung von PANDAS
# 
#       File name:      $RCSfile: Makefile,v $
#       Source:         $Source: /home/ls2/pandas/cvs/data/pandas/src/app/Makefile,v $
#       Author:         Peter Ellsiepen
#       Last update:    $Author: ellsiepe $
#       Version:        $Revision: 4.0 $ ($State: Exp $)
#       Date:           $Date: 1999/12/22 11:36:54 $
# 
#------------------------------------------------------------------------------ 
# $Log: Makefile,v $
# Revision 4.0  1999/12/22 11:36:54  ellsiepe
# PANDAS Release 4.0
#
# Revision 3.16  1999/12/03 09:54:46  ellsiepe
# Abhaengigkeiten aktualisiert (make depend)
#
# Revision 3.15  1999/06/14 19:36:36  ellsiepe
# Beim Ziel "realclean" den Link auf das Objekt-Verzeichnis erhalten
#
# Revision 3.14  1999/02/19 17:27:25  ellsiepe
# - Compiler-Switches (-D...) werden nicht mehr im app/Makefile
#   sondern in mak/config2.h (2-d) bzw. mak/config3.h (3-d) gesetzt
# - Object-Files werden je nach Rechner-Architektur getrennt abgelegt
#   z.B. unter obj2/linux, obj2/irix, obj3/aix usw.
#
# Revision 3.13  1998/09/13 15:41:40  ellsiepe
# Include-Pfad ohne Standard-Includes (DEPPATH) fuer makedepend
#
# Revision 3.12  1998/07/03 19:57:13  ellsiepe
# Falsche Abhaengigkeiten korrigiert
#
# Revision 3.11  1998/06/30 10:39:39  ellsiepe
# Modul MKGRID in die LIB uebernommen
#
# Revision 3.10  1998/06/04 15:40:07  ellsiepe
# Compiler-Flags MATFLAGS aus general.mak als Teil von CFLAGS
#
# Revision 3.9  1998/04/15 14:50:47  ellsiepe
# Physik-Verzeichnis auch in "allclean" und "realclean" Zielen
#
# Revision 3.8  1998/04/02 10:14:03  ellsiepe
# Auslagerung aller Physik-Funktionen in Verzeichnis phy2 bzw. phy3
#
# Revision 3.7  1998/02/20 13:51:15  ellsiepe
# Aenderungen fuer Uebersetzung mit GNU C auf SGI/IRIX 6.2 (fuer gdb-Benutzung)
#
# Revision 3.6  1997/10/06 16:15:22  ellsiepe
# CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
#
# Revision 3.5  1997/10/06 14:53:50  ellsiepe
# Kommentare fuer Compiler-Flags in der Variablen MYFLAG
#
# Revision 3.4  1997/09/26 11:27:27  ellsiepe
# Umstellung auf Trennung 2D/3D-Version in verschiedenen Verzeichnissen
#
# Revision 3.3  1997/08/29 15:06:30  ellsiepe
# Ziel fuer automatisches Update vom Makefile entfernt (das CVS-Verzeichnis
# kann in Makefiles nicht abgefragt werden, da man es nicht lesen kann!)
#
# Revision 3.2  1997/08/27 17:13:54  ellsiepe
# Log-Message fuer Release 3.0 korrigiert
#
# Revision 3.1  1997/08/27 17:08:49  ellsiepe
# Geaenderte Abhaengigkeiten
#
# Revision 3.0  1997/08/27 17:06:21  ellsiepe
# PANDAS RELEASE 3.0
#
# Revision 2.2  1997/05/22  07:10:39  ellsiepe
# Abhaengigkeiten korrigiert
#
# Revision 2.1  1997/05/21  13:45:27  ellsiepe
# Verwendung der Tcl/Tk-Libs (Erweiterung von LFILES um TCLLIBS)
#
# Revision 2.0  1997/04/15  10:05:45  ellsiepe
# PANDAS RELEASE 2.0
#
# Revision 1.12  1996/12/11  10:31:07  ellsiepe
# Dummy-SOURCES im app-Makefile, da Anwender-Files nicht immer im RCS
#
# Revision 1.11  1996/12/10  17:15:22  ellsiepe
# Default-Target muss ganz oben eingetragen sein
#
# Revision 1.10  1996/12/10 17:08:47  ellsiepe
# Include-Dateien NACH den Datei-Listen: SOURCES-Regel in *.mak Dateien
#
# Revision 1.9  1996/11/11 19:54:48  ellsiepe
# Target "sources" und RCS-Abhaengigkeiten gestrichen
#
# Revision 1.8  1996/11/06  20:24:55  ellsiepe
# Target "sources" eingefuegt
#
# Revision 1.7  1996/11/06  20:20:01  ellsiepe
# Umstellung auf Makefile-Includes
#
# Revision 1.6  1996/08/04  13:55:28  ellsiepe
# Flexiblere Handhabung von benutzten Libraries
# Flexiblere Handhabung von eigenen Physik-Funktionen
# Anpassungen fuer IBM RS/6000 (AIX) als Kommentare enthalten
#
# Revision 1.5  1996/06/05  13:43:26  ellsiepe
# Unterscheidung 2D/3D im Namen der Bibliothek (libpandas{2,3}.a)
#
# Revision 1.4  1996/04/04  09:31:07  ellsiepe
# Lapack wird dazu gebunden
#
# Revision 1.3  1996/03/29  10:20:12  ellsiepe
# chgrp und chmod verfolgen Links; ersetzt durch find ... | xargs ...
#
# Revision 1.2  1996/03/28  17:43:00  ellsiepe
# ERSTE VERSION FUER ALLE
#
# Revision 1.1  1996/03/28  17:35:26  ellsiepe
# Initial revision
#
#------------------------------------------------------------------------------

#----- Default-Target ---------------------------------------------------------

default: pandas_ostype

#----- Benutzer-Definitionen --------------------------------------------------

BIT := $(shell uname -m)
UBU := $(shell cat /etc/lsb-release 2> /dev/null | grep DISTRIB_RELEASE | cut -d= -f2)
RHL := $(shell cat /etc/redhat-release 2> /dev/null | sed -n 's/.*release \([0-9]\+\.[0-9]\+\) .*/\1/p')
DEB := $(shell cat /etc/debian_version 2> /dev/null | cut -d. -f1-2)

#----- Definition von CMAIN --------------------------

CMAIN = pandas.c

#----- 32- oder 64-bit System? ------------------------------------------------
ifeq ($(BIT),x86_64)
  $(info --------------------------------------------------------------------------------)
  $(info INFO: 64-bit System erkannt.)
  $(info )
  $(shell rm -f ../bin)
  $(shell ln -sf bin64 ../bin)
  $(shell rm -f ../netlibs)
  $(shell ln -sf netlibs64 ../netlibs)
else
  $(info --------------------------------------------------------------------------------)
  $(info INFO: 32-bit System erkannt.)
  $(info )
  $(shell rm -f ../bin)
  $(shell ln -sf bin32 ../bin)
  $(shell rm -f ../netlibs)
  $(shell ln -sf netlibs32 ../netlibs)
endif

#----- Generelles / Flags -----------------------------------------------------

include ../mak/general.mak
include ../mak/$(OSTYPE).mak

LIBLIB	= $(OBJDIR)/libpandas.a
PHYLIB	= $(OBJDIR)/libpanphy$(DIM).a


 LFILES	= $(PANLIBS) $(MATLIBS) $(NETLIBS) $(SYSLIBS) \
	  $(TCLLIBS) $(OGLLIBS) $(STDLIBS)
 CFLAGS= $(OPTIM) $(CARCH) -DDIM=$(DIM) $(INCPATH)


DFLAGS	= $(OPTIM) $(CARCH) -DDIM=$(DIM)
FFLAGS	= $(OPTIM) $(FARCH)
LDFLAGS	= $(OPTIM) $(LARCH) -L$(OBJDIR) $(LIBPATH)

MYMAKE	= $(MAKE) OSTYPE=$(OSTYPE)

#----- ZDIFF aktivieren --------------------------------------------------------

#--- 2-d:
STATUS42 := $(shell cat ../mak/config.h|grep USE_ZDIFF|cut -c2-6)
ifeq ($(STATUS42),defin)
  ifeq ($(ZDIFF),FALSE)
    $(shell sed -i 's/#define USE_ZDIFF/#undef USE_ZDIFF/' ../mak/config.h)
  endif
else
  ifeq ($(ZDIFF),TRUE)
    $(shell sed -i 's/#undef USE_ZDIFF/#define USE_ZDIFF/' ../mak/config.h)
  endif
endif

#--- 3-d:
STATUS43 := $(shell cat ../mak/config.h|grep USE_ZDIFF|cut -c2-6)
ifeq ($(STATUS43),defin)
  ifeq ($(ZDIFF),FALSE)
    $(shell sed -i 's/#define USE_ZDIFF/#undef USE_ZDIFF/' ../mak/config.h)
  endif
else
  ifeq ($(ZDIFF),TRUE)
    $(shell sed -i 's/#undef USE_ZDIFF/#define USE_ZDIFF/' ../mak/config.h)
  endif
endif

#----- NITPICK aktivieren -----------------------------------------------------

#--- 2-d:
STATUS52 := $(shell cat ../mak/config.h|grep NITPICK|cut -c2-6)
ifeq ($(STATUS52),defin)
  ifeq ($(NITPICK),FALSE)
    $(shell sed -i 's/#define NITPICK/#undef NITPICK/' ../mak/config.h)
  endif
else
  ifeq ($(NITPICK),TRUE)
    $(shell sed -i 's/#undef NITPICK/#define NITPICK/' ../mak/config.h)
  endif
endif

#--- 3-d:
STATUS53 := $(shell cat ../mak/config.h|grep NITPICK|cut -c2-6)
ifeq ($(STATUS53),defin)
  ifeq ($(NITPICK),FALSE)
    $(shell sed -i 's/#define NITPICK/#undef NITPICK/' ../mak/config.h)
  endif
else
  ifeq ($(NITPICK),TRUE)
    $(shell sed -i 's/#undef NITPICK/#define NITPICK/' ../mak/config.h)
  endif
endif

#----- IMPLICITBC aktivieren -----------------------------------------------------

#--- 2-d:
STATUS62 := $(shell cat ../mak/config.h|grep IMPLICITBC|cut -c2-6)
ifeq ($(STATUS62),defin)
  ifeq ($(IMPLBC),FALSE)
    $(shell sed -i 's/#define IMPLICITBC/#undef IMPLICITBC/' ../mak/config.h)
  endif
else
  ifeq ($(IMPLBC),TRUE)
    $(shell sed -i 's/#undef IMPLICITBC/#define IMPLICITBC/' ../mak/config.h)
  endif
endif

#--- 3-d:
STATUS63 := $(shell cat ../mak/config.h|grep IMPLICITBC|cut -c2-6)
ifeq ($(STATUS63),defin)
  ifeq ($(IMPLBC),FALSE)
    $(shell sed -i 's/#define IMPLICITBC/#undef IMPLICITBC/' ../mak/config.h)
  endif
else
  ifeq ($(IMPLBC),TRUE)
    $(shell sed -i 's/#undef IMPLICITBC/#define IMPLICITBC/' ../mak/config.h)
  endif
endif

#----- QUADSTR aktivieren -----------------------------------------------------

#--- 3-d:
STATUS73 := $(shell cat ../mak/config.h|grep USE_QUADSTR|cut -c2-6)
ifeq ($(STATUS73),defin)
  ifeq ($(QUADSTR),FALSE)
    $(shell sed -i 's/#define USE_QUADSTR/#undef USE_QUADSTR/' ../mak/config.h)
  endif
else
  ifeq ($(QUADSTR),TRUE)
    $(shell sed -i 's/#undef USE_QUADSTR/#define USE_QUADSTR/' ../mak/config.h)
  endif
endif

#----- Dateien ----------------------------------------------------------------

#CMAIN	= pandas.c

CFILES	= $(CMAIN) $(CUSER)
HFILES	=          ${CUSER:.c=.h}
FFILES	= 
OFILES	= ${CFILES:.c=.o}

SOURCES	= $(CFILES) $(HFILES) $(FFILES)

CONFIG	= ../mak/config.h

#----- Targets ----------------------------------------------------------------

pandas_ostype:	pre_compile pandas post_compile

pandas:	$(OFILES)  $(PHYLIB) $(LIBLIB) 

	$(LINK) -o $@ $(OFILES) $(LDFLAGS) $(LFILES)


$(PHYLIB): $(CONFIG) $(PHYDIR)/*.c $(PHYDIR)/*.h $(LIBDIR)/*.h
	(cd $(PHYDIR); $(MYMAKE) CFLAGS="$(CFLAGS)" FFLAGS="$(FFLAGS)")

$(LIBLIB): $(CONFIG) $(LIBDIR)/*.c $(LIBDIR)/*.h $(LIBDIR)/*.f
	(cd $(LIBDIR); $(MYMAKE) CFLAGS="$(CFLAGS)" FFLAGS="$(FFLAGS)")

clean:		pre_compile
	-rm -f pandas $(OFILES) wrapper.o a.out core a.t b.t c.t

allclean:	clean
	(cd $(PHYDIR); $(MYMAKE) clean)
	(cd $(LIBDIR); $(MYMAKE) clean)

#realclean:	allclean
#	(cd $(PHYDIR); $(MYMAKE) realclean)
#	(cd $(LIBDIR); $(MYMAKE) realclean)
#	if test -d $(OBJDIR); then rmdir $(OBJDIR); fi

realclean: allclean
	(cd $(PHYDIR); $(MYMAKE) realclean)
	(cd $(LIBDIR); $(MYMAKE) realclean)
	rm -rf ../obj/2/$(OSTYPE) ../obj/3/$(OSTYPE)

depend:
	makedepend -Y $(DEPPATH) -- $(DFLAGS) -- $(CFILES)
	cp Makefile Makefile.new
	echo >> Makefile.new
	echo '# End of Makefile ---------------------' >> Makefile.new
	mv Makefile.new Makefile

sources:
	@echo "Use \"cvs update\" or \"cvs checkout\" to get current sources."

#----- Special rules for *.F files (using C preprocessor) ---------------------

# for IRIX/Linux:
#elmt09.o:	elmt09.F
#	${FC} ${FFLAGS} -c elmt09.F

# for AIX:
#elmt09.o:	elmt09.F
#	${CC} -P elmt09.F
#	mv elmt09.i elmt09.f
#	${FC} ${FFLAGS} -c elmt09.f

#----- File dependencies ------------------------------------------------------

# DO NOT DELETE THIS LINE - make depend depends on it

pandas.o: ../lib/daesolve.h ../lib/global.h ../mak/config.h ../lib/vector.h
pandas.o: ../lib/memory.h ../lib/error.h ../lib/tcltk.h ../lib/threads.h
pandas.o: ../lib/matrix.h ../lib/ma_dns.h ../lib/ma_bnd.h ../lib/ma_pro.h
pandas.o: ../lib/mesh.h ../lib/util.h ../lib/basis.h ../lib/phys.h
pandas.o: ../lib/ma_csr.h ../lib/ma_itr.h ../lib/ma_lnk.h ../lib/newton.h
pandas.o:  ../lib/boundary.h ../lib/splines.h ../lib/fem.h
pandas.o: ../lib/files.h ../lib/macro.h ../lib/main.h ../lib/me_nvb.h
pandas.o: ../lib/me_ezz.h ../lib/text.h  
pandas.o: ../phy2/posihook.h 

# End of Makefile ---------------------
