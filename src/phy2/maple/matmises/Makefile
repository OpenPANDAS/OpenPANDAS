#
# Dateinamen
#

# Maple V.4 Script
MAPLEIN=matmises.in

# Maple Ausgaben
MAPLEOUT=matmises.out

# Maple-Code fuer LocDaeResidual (Residuum des lokalen DAE-Systems)
MAPLERES=Res.c

# Maple-Code fuer LocDaeTangentQ (partielle Ableitung nach inn. Var. Q)
MAPLETANQ=TanQ.c

# Maple-Code fuer LocDaeTangentE (partielle Ableitung nach Verzerrung E)
MAPLETANE=TanE.c

# Endgueltiger Maple-Code, mit Variablen-Deklarationen versehen
RESIDUAL=matmises_residual.c
TANGENTQ=matmises_tangentq.c
TANGENTE=matmises_tangente.c

#
# Ziele
#

all: ${RESIDUAL} ${TANGENTQ} ${TANGENTE}

${MAPLERES} ${MAPLETANQ} ${MAPLETANE}:	${MAPLEIN}
	@echo "*** Generiere ${MAPLERES}, ${MAPLETANQ} und ${MAPLETANE} mit Maple V.4 aus Datei ${MAPLEIN} ..."
	-rm -f ${MAPLERES} ${MAPLETANQ} ${MAPLETANE}
	echo "  /*" > ${MAPLERES}
	echo "   * Nachfolgender Code wurde mit Maple V.4 generiert von" >> ${MAPLERES}
	echo "   * ${USER}@`hostname -s` (`date`) aus Datei" >> ${MAPLERES}
	echo "   * `pwd`/${MAPLEIN}:" >> ${MAPLERES}
	echo "   *" >> ${MAPLERES}
	cat ${MAPLEIN} | sed -e 's/^/   \*   /' >> ${MAPLERES}
	echo "   */" >> ${MAPLERES}
	cp ${MAPLERES} ${MAPLETANQ}
	cp ${MAPLERES} ${MAPLETANE}
	maple < ${MAPLEIN} > ${MAPLEOUT}

${RESIDUAL}:	${MAPLERES}
	mkvardecl ${MAPLERES} ${RESIDUAL}
	rm ${MAPLERES}

${TANGENTQ}:	${MAPLETANQ}
	mkvardecl ${MAPLETANQ} ${TANGENTQ}
	rm ${MAPLETANQ}

${TANGENTE}:	${MAPLETANE}
	mkvardecl ${MAPLETANE} ${TANGENTE}
	rm ${MAPLETANE}

clean:
	-rm -f *~ ${MAPLEOUT} ${MAPLERES} ${MAPLETANQ} ${MAPLETANE} \
			      ${RESIDUAL} ${TANGENTQ}  ${TANGENTE}
