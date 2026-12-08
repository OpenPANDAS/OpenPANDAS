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
#	Description:	Makefile fuer die PANDAS-Bibliothek
#
#	File name:	$RCSfile: Makefile,v $
#	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/Makefile,v $
#	Author:		Peter Ellsiepen
#	Last update:	$Author: ellsiepe $
#	Version:	$Revision: 4.0 $ ($State: Exp $)
#	Date:		$Date: 1999/12/22 11:37:02 $
#
#------------------------------------------------------------------------------
# $Log: Makefile,v $
# Revision 4.0  1999/12/22 11:37:02  ellsiepe
# PANDAS Release 4.0
#
# Revision 3.16  1999/11/08 11:34:27  ellsiepe
# Suchpfad fuer "locale"-Verzeichnis vorne erweitert um
#  1.) <Verzeichnis der PANDAS-Quellen>/locale
#  2.) /home/ls2/pandas/locale
#
# Revision 3.15  1999/02/19 17:26:22  ellsiepe
# - Compiler-Switches (-D...) werden nicht mehr im app/Makefile
#   sondern in mak/config2.h (2-d) bzw. mak/config3.h (3-d) gesetzt
# - Object-Files werden je nach Rechner-Architektur getrennt abgelegt
#   z.B. unter obj2/linux, obj2/irix, obj3/aix usw.
#
# Revision 3.14  1998/12/01 19:27:26  ammann
# - Neue Aufteilung der Macros (DAE/NEWTON/LINEAR)
# - Einbindung Ortsadaptivitaet mit Remeshing
# - Status speichern und laden OHNE Notwendigkeit von Initialisierungen
#
# Revision 3.13  1998/09/13 15:41:46  ellsiepe
# Include-Pfad ohne Standard-Includes (DEPPATH) fuer makedepend
#
# Revision 3.12  1998/09/13 13:16:55  ellsiepe
# Neue Version von Tcl/Tk (8.0) --> Abhaengigkeiten angepasst
# Neues Ziel "texts" zum Extrahieren der Texte TXT("...") zur Uebersetzung
#
# Revision 3.11  1998/08/12 08:54:14  ellsiepe
# Einbindung von Adaptivitaet mit Wiedervernetzung (Martin Ammann) -ALPHA-
#
# Revision 3.10  1998/06/30 10:36:46  ellsiepe
# Modul MKGRID in die LIB uebernommen
#
# Revision 3.9	1998/06/30 10:27:40  ellsiepe
# Hilfe-Texte in Macros und einige Meldungen wahlweise ENGLISH oder GERMAN
#
# Revision 3.8	1998/06/04 15:17:13  ellsiepe
# Compiler-Flags MATFLAGS verlagert in general.mak
#
# Revision 3.7	1998/04/02 10:27:50  ellsiepe
# Auslagerung aller Physik-Funktionen in Verzeichnis phy2
#
# Revision 3.6	1998/02/25 10:32:20  ellsiepe
# Neues Modul mathutil fuer kleine mathematische Funktionen
#
# Revision 3.5	1998/02/23 15:57:37  eipper
# programmierbare Randbedingungen in 3d
#
# Revision 3.4	1997/12/20 18:37:31  ellsiepe
# Neue Module QuadTree und Threads
#
# Revision 3.3	1997/10/06 16:15:59  ellsiepe
# CVS-Branch herrenalb-hacks mit dem Hauptast zusammengefuehrt
#
# Revision 3.2	1997/09/26 11:27:50  ellsiepe
# Umstellung auf Trennung 2D/3D-Version in verschiedenen Verzeichnissen
#
# Revision 3.1	1997/08/29 15:06:40  ellsiepe
# Ziel fuer automatisches Update vom Makefile entfernt (das CVS-Verzeichnis
# kann in Makefiles nicht abgefragt werden, da man es nicht lesen kann!)
#
# Revision 3.0	1997/08/27 17:10:10  ellsiepe
# PANDAS RELEASE 3.0
#
# Revision 2.3	1997/06/19  11:42:48  ellsiepe
# Neues Modul TRIANGLE; veraenderte Abhaengigkeiten
#
# Revision 2.2	1997/05/21  13:39:12  ellsiepe
# Neues Modul TCLTK fuer Verwendung des Tcl/Tk-GUI
#
# Revision 2.1	1997/04/15  09:47:48  ellsiepe
# RCS-Dateien immer mit Schluesselworten rausholen (ohne "-kv")
#
# Revision 2.0	1997/04/09  12:01:09  ellsiepe
# PANDAS RELEASE 2.0
#
# Revision 1.17  1997/04/01  16:29:21  ellsiepe
# Neues Modul DAELOCAL: lokaler DAE-Loeser
#
# Revision 1.16  1997/04/01  16:22:44  ellsiepe
# Aktuelle Abhaengigkeiten
#
# Revision 1.15  1997/04/01  16:06:27  ellsiepe
# Neue Module me_nvb und me_ezz; Wegfall von Modul feap
# Ziel depend geaendert (benutzt nun makedepend)
#
# Revision 1.14  1996/12/10  17:13:58  ellsiepe
# Default-Target muss ganz oben eingetragen sein
#
# Revision 1.13  1996/12/10  16:57:11  ellsiepe
# Include-Dateien NACH den Datei-Listen: SOURCES-Regel in *.mak Dateien
#
# Revision 1.12  1996/11/19 14:23:41  ellsiepe
# Library wird mit make clean nicht geloescht
# Neues Ziel realclean zum loeschen der Library
#
# Revision 1.11  1996/11/19  10:15:10  ellsiepe
# Modul PLASTIC in die Lib aufgenommen
#
# Revision 1.10  1996/11/11  20:07:24  ellsiepe
# Matrix-Flags ergaenzt um MA_USE_PROFILE
# Matrix-Flags auch bei Uebersetzung von main.c
#
# Revision 1.9	1996/11/06  19:53:54  ellsiepe
# Umstellung auf Make-Includes aus dem Verzeichnis ../mak
# Benutze runde statt geschweiften Klammern bei Variablen
#
# Revision 1.8	1996/08/01  09:44:56  ellsiepe
# Neues Modul fortran
#
# Revision 1.7	1996/07/31  18:05:12  ellsiepe
# Neue Module ma_pro und ma_prf
#
# Revision 1.6	1996/06/11  13:57:25  ellsiepe
# Neue Module material, eigen, po3hooke, po5hooke
#
# Revision 1.5	1996/06/05  13:34:54  ellsiepe
# Unterscheidung 2D/3D im Namen der Bibliothek (libpandas{2,3}.a)
#
# Revision 1.4	1996/05/13  18:01:59  ellsiepe
# Neue Module splines und boundary
#
# Revision 1.3	1996/04/17  11:12:24  ellsiepe
# Neues Modul ma_bnd (Bandmatrizen); neues Ziel fuer "Makefile"
#
# Revision 1.2	1996/03/28  17:38:26  ellsiepe
# ERSTE VERSION FUER ALLE
#
# Revision 1.1	1996/03/28  17:25:05  ellsiepe
# Initial revision
#
#------------------------------------------------------------------------------

#----- Default-Target ---------------------------------------------------------

default: lib

#----- Generelles / Flags -----------------------------------------------------

include ../mak/general.mak
include ../mak/$(OSTYPE).mak

CXXFLAGS= $(OPTIM) $(CXXARCH) -DDIM=$(DIM) $(INCPATH)
CFLAGS	= $(OPTIM) $(CARCH) -DDIM=$(DIM) $(INCPATH)

DFLAGS	= $(OPTIM) $(CARCH) -DDIM=$(DIM)
FFLAGS	= $(OPTIM) $(FARCH)

#----- Dateien (2-d/3-d) ------------------------------------------------------

CUTIL	= signals.c threads.c error.c global.c memory.c util.c text.c \
	  macro.c main.c tcltk.c getopt.c \
	  mathutil.c tensor.c splines.c boundary.c fortran.c 
HUTIL	= $(CUTIL:.c=.h)
CMATRIX = matrix.c \
	  ma_dns.c ma_bnd.c  ma_spa.c \
	  ma_csr.c ma_lnk.c ma_itr.c ma_pro.c ma_slu.c
FMATRIX = ma_io.f  ma_prf.f
CSOLVER = daesolve.c daelocal.c newton.c
CCORE	= $(CSOLVER) $(CMATRIX) basis.c fem.c files.c mesh.c phys.c vector.c
FCORE	=	     $(FMATRIX)
HCORE	= $(CCORE:.c=.h) $(FCORE:.f=.h)
CMESH2D	= mkgrid.c grid3d.c grid2d.c me_tra.c me_ezz.c me_rem.c \
	  me_nvb.c me_qua.c me_tri.c
CMESH3D	= mkgrid.c grid3d.c grid2d.c me_tra.c me_ezz.c me_rem.c
ifeq ($(DIM),2)
  CMESH	= $(CMESH2D)
else
  CMESH	= $(CMESH3D)
endif
HMESH	= $(CMESH:.c=.h)
#wrapper.c wird immer mit compiliert, damit es geloescht werden kann.

  CFILES	= $(CUTIL) $(CCORE) $(CMESH) $(DB) me_ren.c



  HFILES	= $(HUTIL) $(HCORE) $(HMESH) $(DB)

FFILES	= $(FUTIL) $(FCORE) $(FMESH)
OFILES	= $(CFILES:.c=.o) $(FFILES:.f=.o) #cxxwrapper.o
SOURCES = $(CFILES) $(HFILES) $(FFILES)
LIB	= libpandas.a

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
	xgettext --output=$(TXTFILE) \
		 --join-existing \
		 --keyword=_ \
		 --language=C \
		 --foreign-user \
		 --add-location \
		 getopt.c
	rm xgettext.in

text.o:	text.c
	$(CC) $(CFLAGS) -c `pwd`/text.c

#----- Abhaengigkeiten --------------------------------------------------------

# DO NOT DELETE THIS LINE - make depend depends on it

signals.o: signals.h global.h ../mak/config.h
error.o: error.h tcltk.h global.h ../mak/config.h threads.h main.h daesolve.h
error.o: vector.h memory.h matrix.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h
error.o: basis.h phys.h ma_csr.h ma_itr.h ma_lnk.h newton.h  signals.h
error.o: text.h
global.o: global.h ../mak/config.h error.h tcltk.h threads.h
memory.o: memory.h global.h ../mak/config.h error.h tcltk.h threads.h
util.o: memory.h global.h ../mak/config.h error.h tcltk.h threads.h util.h
text.o: text.h global.h ../mak/config.h
macro.o: macro.h global.h ../mak/config.h error.h tcltk.h threads.h util.h
macro.o: memory.h main.h daesolve.h vector.h matrix.h ma_dns.h ma_bnd.h
macro.o: ma_pro.h mesh.h basis.h phys.h ma_csr.h ma_itr.h ma_lnk.h newton.h
macro.o:  files.h text.h 
main.o: main.h global.h ../mak/config.h daesolve.h vector.h memory.h error.h
main.o: tcltk.h threads.h matrix.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h
main.o: basis.h phys.h ma_csr.h ma_itr.h ma_lnk.h newton.h  boundary.h
main.o: splines.h fem.h files.h getopt.h macro.h me_rem.h mkgrid.h tensor.h
main.o: text.h  
tcltk.o: tcltk.h macro.h global.h ../mak/config.h error.h threads.h util.h
tcltk.o: memory.h main.h daesolve.h vector.h matrix.h ma_dns.h ma_bnd.h
tcltk.o: ma_pro.h mesh.h basis.h phys.h ma_csr.h ma_itr.h ma_lnk.h newton.h
tcltk.o: 
getopt.o: getopt.h text.h global.h ../mak/config.h
mathutil.o: mathutil.h global.h ../mak/config.h error.h tcltk.h threads.h
tensor.o: tensor.h global.h ../mak/config.h memory.h error.h tcltk.h
tensor.o: threads.h
splines.o: splines.h global.h ../mak/config.h error.h tcltk.h threads.h
splines.o: files.h basis.h util.h memory.h text.h
boundary.o: boundary.h global.h ../mak/config.h basis.h util.h error.h
boundary.o: tcltk.h threads.h memory.h mesh.h phys.h matrix.h vector.h
boundary.o: ma_dns.h ma_bnd.h ma_pro.h ma_csr.h ma_itr.h ma_lnk.h splines.h
boundary.o: files.h fem.h macro.h main.h daesolve.h newton.h 
fortran.o: fortran.h global.h ../mak/config.h mesh.h util.h error.h tcltk.h
fortran.o: threads.h memory.h basis.h phys.h matrix.h vector.h ma_dns.h
fortran.o: ma_bnd.h ma_pro.h ma_csr.h ma_itr.h ma_lnk.h
db.o:  global.h ../mak/config.h daesolve.h vector.h memory.h error.h
db.o: tcltk.h threads.h matrix.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h
db.o: basis.h phys.h ma_csr.h ma_itr.h ma_lnk.h newton.h text.h files.h
db.o: me_nvb.h
daesolve.o: daesolve.h global.h ../mak/config.h vector.h memory.h error.h
daesolve.o: tcltk.h threads.h matrix.h ma_dns.h ma_bnd.h ma_pro.h mesh.h
daesolve.o: util.h basis.h phys.h ma_csr.h ma_itr.h ma_lnk.h newton.h 
daesolve.o: daelocal.h files.h text.h main.h tensor.h
daelocal.o: daelocal.h daesolve.h global.h ../mak/config.h vector.h memory.h
daelocal.o: error.h tcltk.h threads.h matrix.h ma_dns.h ma_bnd.h ma_pro.h
daelocal.o: mesh.h util.h basis.h phys.h ma_csr.h ma_itr.h ma_lnk.h newton.h
daelocal.o:  files.h macro.h main.h text.h
newton.o: newton.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
newton.o: threads.h matrix.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h
newton.o: phys.h ma_csr.h ma_itr.h ma_lnk.h files.h macro.h main.h daesolve.h
newton.o: tensor.h text.h
matrix.o: matrix.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
matrix.o: threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h phys.h
matrix.o: ma_csr.h ma_itr.h ma_lnk.h macro.h main.h daesolve.h newton.h 
ma_dns.o: matrix.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
ma_dns.o: threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h phys.h
ma_dns.o: ma_csr.h ma_itr.h ma_lnk.h
ma_bnd.o: matrix.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
ma_bnd.o: threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h phys.h
ma_bnd.o: ma_csr.h ma_itr.h ma_lnk.h
ma_spa.o: matrix.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
ma_spa.o: threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h phys.h
ma_spa.o: ma_csr.h ma_itr.h ma_lnk.h
ma_csr.o: matrix.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
ma_csr.o: threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h phys.h
ma_csr.o: ma_csr.h ma_itr.h ma_lnk.h
ma_lnk.o: matrix.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
ma_lnk.o: threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h phys.h
ma_lnk.o: ma_csr.h ma_itr.h ma_lnk.h
ma_itr.o: matrix.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
ma_itr.o: threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h phys.h
ma_itr.o: ma_csr.h ma_itr.h ma_lnk.h ma_io.h
ma_pro.o: matrix.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
ma_pro.o: threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h phys.h
ma_pro.o: ma_csr.h ma_itr.h ma_lnk.h ma_prf.h
ma_slu.o: matrix.h global.h ../mak/config.h vector.h memory.h error.h tcltk.h
ma_slu.o: threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h phys.h
ma_slu.o: ma_csr.h ma_itr.h ma_lnk.h
basis.o: basis.h global.h ../mak/config.h util.h error.h tcltk.h threads.h
basis.o: memory.h files.h mesh.h phys.h matrix.h vector.h ma_dns.h ma_bnd.h
basis.o: ma_pro.h ma_csr.h ma_itr.h ma_lnk.h text.h 
fem.o: fem.h global.h ../mak/config.h matrix.h vector.h memory.h error.h
fem.o: tcltk.h threads.h ma_dns.h ma_bnd.h ma_pro.h mesh.h util.h basis.h
fem.o: phys.h ma_csr.h ma_itr.h ma_lnk.h files.h macro.h main.h daesolve.h
fem.o: newton.h  text.h
files.o: files.h global.h ../mak/config.h basis.h util.h error.h tcltk.h
files.o: threads.h memory.h boundary.h mesh.h phys.h matrix.h vector.h
files.o: ma_dns.h ma_bnd.h ma_pro.h ma_csr.h ma_itr.h ma_lnk.h splines.h
files.o: me_ezz.h text.h main.h daesolve.h newton.h tensor.h
mesh.o: mesh.h global.h ../mak/config.h util.h error.h tcltk.h threads.h
mesh.o: memory.h basis.h phys.h matrix.h vector.h ma_dns.h ma_bnd.h ma_pro.h
mesh.o: ma_csr.h ma_itr.h ma_lnk.h boundary.h splines.h files.h me_ezz.h
mesh.o: me_rem.h me_tra.h daesolve.h newton.h  macro.h main.h text.h
phys.o: phys.h global.h ../mak/config.h util.h error.h tcltk.h threads.h
phys.o: memory.h matrix.h vector.h ma_dns.h ma_bnd.h ma_pro.h mesh.h basis.h
phys.o: ma_csr.h ma_itr.h ma_lnk.h fem.h files.h macro.h main.h daesolve.h
phys.o: newton.h  text.h
vector.o: vector.h global.h ../mak/config.h memory.h error.h tcltk.h
vector.o: threads.h files.h basis.h util.h
mkgrid.o: mkgrid.h global.h ../mak/config.h macro.h error.h tcltk.h threads.h
mkgrid.o: util.h memory.h main.h daesolve.h vector.h matrix.h ma_dns.h
mkgrid.o: ma_bnd.h ma_pro.h mesh.h basis.h phys.h ma_csr.h ma_itr.h ma_lnk.h
mkgrid.o: newton.h  text.h grid3d.h
grid3d.o: grid3d.h global.h ../mak/config.h basis.h util.h error.h tcltk.h
grid3d.o: threads.h memory.h phys.h matrix.h vector.h ma_dns.h ma_bnd.h
grid3d.o: ma_pro.h mesh.h ma_csr.h ma_itr.h ma_lnk.h
me_tra.o: me_tra.h mesh.h global.h ../mak/config.h util.h error.h tcltk.h
me_tra.o: threads.h memory.h basis.h phys.h matrix.h vector.h ma_dns.h
me_tra.o: ma_bnd.h ma_pro.h ma_csr.h ma_itr.h ma_lnk.h mathutil.h text.h
me_ezz.o: me_ezz.h mesh.h global.h ../mak/config.h util.h error.h tcltk.h
me_ezz.o: threads.h memory.h basis.h phys.h matrix.h vector.h ma_dns.h
me_ezz.o: ma_bnd.h ma_pro.h ma_csr.h ma_itr.h ma_lnk.h files.h macro.h main.h
me_ezz.o: daesolve.h newton.h  ../phy3/phynames.h text.h me_tra.h
me_ren.o: memory.h global.h ../mak/config.h error.h tcltk.h threads.h util.h
me_ren.o: mesh.h basis.h phys.h matrix.h vector.h ma_dns.h ma_bnd.h ma_pro.h
me_ren.o: ma_csr.h ma_itr.h ma_lnk.h

# End of Makefile ---------------------
