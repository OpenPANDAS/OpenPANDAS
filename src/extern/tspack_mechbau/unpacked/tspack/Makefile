SRC =	ARCL2D.f \
	ARCL3D.f \
	B2TRI.f \
	B2TRIP.f \
	ENDSLP.f \
	HPPVAL.f \
	HPVAL.f \
	HVAL.f \
	INTRVL.f \
	SIG0.f \
	SIG1.f \
	SIG2.f \
	SIGBI.f \
	SIGBP.f \
	SIGS.f \
	SMCRV.f \
	SNHCSH.f \
	STORE.f \
	TSINTL.f \
	TSPBI.f \
	TSPBP.f \
	TSPSI.f \
	TSPSP.f \
	TSPSS.f \
	TSVAL1.f \
	TSVAL2.f \
	TSVAL3.f \
	YPC1.f \
	YPC1P.f \
	YPC2.f \
	YPC2P.f \
	YPCOEF.f

OBJ = ${SRC:.f=.o}

FFLAGS = -O
#FFLAGS=-IPA -LNO -O3 -OPT:Olimit=0:roundoff=3:div_split=ON:alias=typed \
	-64 -mips4 -r10000 -TARG:platform=ip25

lib: ${OBJ}
	ar rlc libtspack.a ${OBJ}

clean:
	-rm -f ${OBJ}
