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
#	File:		Library Makefile
#	Description:	Makefile fuer die PANDAS-Physik-Funktionen
#
#	File name:	$RCSfile: Makefile,v $
#	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/phy3/Makefile,v $
#	Author:		Peter Ellsiepen
#	Last update:	$Author: ammann $
#	Version:	$Revision: 4.1 $ ($State: Exp $)
#	Date:		$Date: 2000/12/07 13:37:49 $
#
#------------------------------------------------------------------------------
# $Log: Makefile,v $
# Revision 4.1  2000/12/07 13:37:49  ammann
# posilevp.c und matlinpl.c eingefuegt
#
# Revision 4.0  1999/12/22 11:37:18  ellsiepe
# PANDAS Release 4.0
#
# Revision 3.6  1999/12/21 20:22:31  markert
# Neue Files fuer Physik poroes, linear viskoelastisch
#
# Revision 3.5  1999/11/18 15:16:26  ammann
# Physik Posihook mit aufgenommen
#
# Revision 3.4  1999/02/19 19:14:08  ellsiepe
# - Compiler-Switches (-D...) werden nicht mehr im app/Makefile
#   sondern in mak/config2.h (2-d) bzw. mak/config3.h (3-d) gesetzt
# - Object-Files werden je nach Rechner-Architektur getrennt abgelegt
#   z.B. unter obj2/linux, obj2/irix, obj3/aix usw.
#
# Revision 3.3	1998/09/13 15:41:54  ellsiepe
# Include-Pfad ohne Standard-Includes (DEPPATH) fuer makedepend
#
# Revision 3.2	1998/09/13 14:36:32  ellsiepe
# Neue Version von Tcl/Tk (8.0) --> Abhaengigkeiten angepasst
# Neues Ziel "texts" zum Extrahieren der Texte TXT("...") zur Uebersetzung
#
# Revision 3.1	1998/04/02 09:55:06  ellsiepe
# Neues Makefile fuer Verzeichnis phy3 (3-d Physik-Module)
#
#------------------------------------------------------------------------------

#----- Default-Target ---------------------------------------------------------

default: lib

#----- Generelles / Flags -----------------------------------------------------

include ../mak/general.mak
include ../mak/$(OSTYPE).mak

CFLAGS	= $(OPTIM) $(CARCH) -DDIM=$(DIM) $(INCPATH)
DFLAGS	= $(OPTIM) $(CARCH) -DDIM=$(DIM)
FFLAGS	= $(OPTIM) $(FARCH)

#----- Dateien ----------------------------------------------------------------

CMISC	= material.c eigen.c plastic.c plastich.c
HMISC	= $(CMISC:.c=.h)
FMISC	=
CPHYS	=  posihook.c 
 
HPHYS	= $(CPHYS:.c=.h)
FPHYS	=
CFILES	= $(CMISC) $(CPHYS)
HFILES	= $(HMISC) $(HPHYS)
FFILES	= $(FMISC) $(FPHYS)
OFILES	= $(CFILES:.c=.o) $(FFILES:.f=.o)
SOURCES = $(CFILES) $(HFILES) $(FFILES)
LIB	= libpanphy$(DIM).a

#----- Targets ----------------------------------------------------------------

lib:	pre_compile $(LIB) post_compile

$(LIB): $(OFILES)
	$(AR) $(ARFLAGS) $@ $(OFILES)

clean:	pre_compile
	-rm -f $(OFILES) a.out core a.t b.t c.t

realclean:
	-rm -f $(LIB) $(OBJDIR)/$(LIB)

depend:
	makedepend -Y $(DEPPATH) -- $(DFLAGS) -- $(CFILES)
	cp Makefile Makefile.new
	echo >> Makefile.new
	echo '# End of Makefile ---------------------' >> Makefile.new
	mv Makefile.new Makefile

sources:
	@echo "Use \"cvs update\" or \"cvs checkout\" to get current sources."

texts:
	-grep -l 'text\.h' $(CFILES) > xgettext.in
	test -f $(TXTFILE) || touch $(TXTFILE)
	xgettext --files-from=xgettext.in \
		 --output=$(TXTFILE) \
		 --join-existing \
		 --keyword=TXT \
		 --language=C \
		 --foreign-user \
		 --add-location
	rm xgettext.in

#----- Abhaengigkeiten --------------------------------------------------------

# DO NOT DELETE THIS LINE - make depend depends on it

material.o: ../lib/files.h ../lib/global.h ../mak/config.h ../lib/basis.h
material.o: ../lib/util.h ../lib/error.h ../lib/tcltk.h ../lib/threads.h
material.o: ../lib/memory.h ../lib/phys.h ../lib/matrix.h ../lib/vector.h
material.o: ../lib/ma_dns.h ../lib/ma_bnd.h ../lib/ma_pro.h ../lib/mesh.h
material.o: ../lib/ma_csr.h ../lib/ma_itr.h ../lib/ma_lnk.h ../lib/tensor.h
material.o: material.h eigen.h
eigen.o: eigen.h ../lib/global.h ../mak/config.h ../lib/tensor.h
eigen.o: ../lib/memory.h ../lib/error.h ../lib/tcltk.h ../lib/threads.h
plastic.o: plastic.h ../lib/global.h ../mak/config.h ../lib/error.h
plastic.o: ../lib/tcltk.h ../lib/threads.h
plastich.o: plastich.h ../lib/global.h ../mak/config.h ../lib/error.h
plastich.o: ../lib/tcltk.h ../lib/threads.h
posihook.o: ../lib/files.h ../lib/global.h ../mak/config.h ../lib/basis.h
posihook.o: ../lib/util.h ../lib/error.h ../lib/tcltk.h ../lib/threads.h
posihook.o: ../lib/memory.h ../lib/fem.h ../lib/matrix.h ../lib/vector.h
posihook.o: ../lib/ma_dns.h ../lib/ma_bnd.h ../lib/ma_pro.h ../lib/mesh.h
posihook.o: ../lib/phys.h ../lib/ma_csr.h ../lib/ma_itr.h ../lib/ma_lnk.h
posihook.o: ../lib/tensor.h material.h posihook.h phynames.h
# matlinpl.o: matlinpl.h ../lib/global.h ../mak/config.h ../lib/daelocal.h
# matlinpl.o: ../lib/daesolve.h ../lib/vector.h ../lib/memory.h ../lib/error.h
# matlinpl.o: ../lib/tcltk.h ../lib/threads.h ../lib/matrix.h ../lib/ma_dns.h
# matlinpl.o: ../lib/ma_bnd.h ../lib/ma_pro.h ../lib/mesh.h ../lib/util.h
# matlinpl.o: ../lib/basis.h ../lib/phys.h ../lib/ma_csr.h ../lib/ma_itr.h
# matlinpl.o: ../lib/ma_lnk.h ../lib/newton.h  ../lib/tensor.h
# matlinpl.o: ../lib/macro.h ../lib/main.h phynames.h plastic.h ../lib/text.h

# End of Makefile ---------------------
