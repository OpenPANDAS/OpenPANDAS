      PARAMETER (N=33, NM1=N-1, LWK=10*N)
      LOGICAL PERIOD
      INTEGER ICFLG(NM1)
      REAL    A(N), X(N), XP(N), Y(N), YP(N), XS(N), YS(N),
     .        SIGMA(NM1), W(N), WK(LWK), YPTRUE(N), B(5,N),
     .        BL(NM1), BU(NM1)
C
C Print a heading.
C
      WRITE (*,100)
  100 FORMAT (///,17X,'TSPT1 (TSPACK TEST PROGRAM)'///
     .        2X,'THE NAME OF EACH TESTED MODULE IS ',
     .        'FOLLOWED BY THE MAXIMUM'/
     .        2X,'ABSOLUTE ERROR.  THIS SHOULD BE A ',
     .        'SMALL MULTIPLE OF THE'/
     .        2X,'MACHINE PRECISION EXCEPT IN THE ',
     .        'CASE OF YPC1P, YPC2P AND SMCRV.'///)
C
C Compute the machine precision EPS.
C
      EPS = 1.
    1 EPS = EPS/2.
        EPSP1 = STORE(EPS+1.)
        IF (EPSP1 .GT. 1.) GO TO 1
      EPS = 2.*EPS
C
C Compute abscissae X uniformly distributed in [0,1],
C   ordinates Y from Y(I) = f(X(I)), for f(x) = x**2,
C   true derivative values YPTRUE from f'(x) = 2*x,
C   zero tension factors SIGMA, bounds B for SIGBI, and
C   uniform weights W for SMCRV.
C
      H = 1./FLOAT(NM1)
      DO 2 I = 1,N
        XI = FLOAT(I-1)*H
        X(I) = XI
        Y(I) = XI*XI
        YPTRUE(I) = 2.*XI
        IF (I .LT. N) THEN
          SIGMA(I) = 0.
          B(1,I) = 1.
          B(2,I) = Y(I)
          B(3,I) = 2.
          B(4,I) = YPTRUE(I)
          B(5,I) = 1.
        ENDIF
        W(I) = 1./(EPS*EPS)
    2   CONTINUE
C
C Test YPC1 (ISL=-1) and YPC2 with all four types of end
C   conditions.  The knot-derivative estimates should agree
C   with YPTRUE in all four cases.
C
      BV1 = 0.
      BVN = 2.
      DO 4 ISL = -1,3
        IF (ISL .LT. 0) THEN
C
C * YPC1 test:
C
          CALL YPC1 (N,X,Y, YP,IER)
        ELSE
          IF (ISL .EQ. 2) BV1 = 2.
C
C * YPC2 test:
C
          CALL YPC2 (N,X,Y,SIGMA,ISL,ISL,BV1,BVN,WK, YP,IER)
        ENDIF
        IF (IER .NE. 0) GO TO 31
        ERR = 0.
        DO 3 I = 1,N
          ERR = AMAX1( ERR, ABS(YP(I)-YPTRUE(I)) )
    3     CONTINUE
        IF (ISL .LT. 0) THEN
          WRITE (*,110) ERR
  110     FORMAT (15X,'YPC1',18X,E8.2)
        ELSE
          WRITE (*,120) ISL, ERR
  120     FORMAT (15X,'YPC2, ISL1=ISL2=',I1,5X,E8.2)
        ENDIF
    4   CONTINUE
C
C Test SIGBI, SIGS, SIG0, SIG1, and SIG2 with bounds
C   which are satisfied by the cubic (zero tension).
C
      TOL = 0.
C
C * SIGBI test:
C
      I = N
      BMAX = 3.
      CALL SIGBI (N,X,Y,YPTRUE,TOL,B,BMAX, SIGMA, ICFLG,
     .            DSMAX,IER)
      IF (IER .LT. 0) GO TO 32
      DO 20 I = 1,NM1
        IF (ICFLG(I) .NE. 0) GO TO 32
   20   CONTINUE
      WRITE (*,130) DSMAX
  130 FORMAT (15X,'SIGBI',17X,E8.2)
C
C * SIGS test:
C
      I = 0
      CALL SIGS (N,X,Y,YPTRUE,TOL, SIGMA, DSMAX,IER)
      IF (IER .LT. 0) GO TO 32
      WRITE (*,135) DSMAX
  135 FORMAT (15X,'SIGS',18X,E8.2)
C
C * SIG0 test:
C
      IFL = -1
      ERR = 0.
      DO 5 I = 1,NM1
        IP1 = I+1
        BND = B(2,I)
        SIG = SIG0 (X(I),X(IP1),Y(I),Y(IP1),YPTRUE(I),
     .              YPTRUE(IP1),IFL,BND,TOL, IER)
        IF (IER .NE. 0) GO TO 33
        ERR = AMAX1(ERR,SIG)
    5   CONTINUE
      WRITE (*,140) ERR
  140 FORMAT (15X,'SIG0',18X,E8.2)
C
C * SIG1 test:
C
      ERR = 0.
      DO 6 I = 1,NM1
        IP1 = I+1
        BND = B(4,I)
        SIG = SIG1 (X(I),X(IP1),Y(I),Y(IP1),YPTRUE(I),
     .              YPTRUE(IP1),IFL,BND,TOL, IER)
        IF (IER .NE. 0) GO TO 34
        ERR = AMAX1(ERR,SIG)
    6   CONTINUE
      WRITE (*,150) ERR
  150 FORMAT (15X,'SIG1',18X,E8.2)
C
C * SIG2 test:
C
      ERR = 0.
      IFL = 1
      DO 7 I = 1,NM1
        IP1 = I+1
        SIG = SIG2 (X(I),X(IP1),Y(I),Y(IP1),YPTRUE(I),
     .              YPTRUE(IP1),IFL,TOL, IER)
        IF (IER .NE. 0) GO TO 35
        ERR = AMAX1(ERR,SIG)
    7   CONTINUE
      WRITE (*,160) ERR
  160 FORMAT (15X,'SIG2',18X,E8.2)
C
C Test the evaluation routines HVAL, HPVAL, HPPVAL, and
C   TSINTL with SIGMA = 0.
C
      DO 8 I = 1,NM1
        SIGMA(I) = 0.
    8   CONTINUE
C
C   The number of evaluation points NPTS is taken to be
C     three per subinterval uniformly distributed in [0,1].
C
      ERR0 = 0.
      ERR1 = 0.
      ERR2 = 0.
      ERRI = 0.
      NPTS = 3*NM1 + 1
      DT = 1./FLOAT(NPTS-1)
      DO 9 K = 1,NPTS
        T = FLOAT(K-1)*DT
C
C * HVAL test:
C
        H = HVAL (T,N,X,Y,YPTRUE,SIGMA, IER)
        IF (IER .LT. 0) GO TO 36
        HT = T*T
        ERR0 = AMAX1(ERR0,ABS(HT-H))
C
C * HPVAL test:
C
        HP = HPVAL (T,N,X,Y,YPTRUE,SIGMA, IER)
        IF (IER .LT. 0) GO TO 37
        HPT = 2.*T
        ERR1 = AMAX1(ERR1,ABS(HPT-HP))
C
C * HPPVAL test:
C
        HPP = HPPVAL (T,N,X,Y,YPTRUE,SIGMA, IER)
        IF (IER .LT. 0) GO TO 38
        HPPT = 2.
        ERR2 = AMAX1(ERR2,ABS(HPPT-HPP))
C
C * TSINTL test:
C
        HI = TSINTL (0.,T,N,X,Y,YPTRUE,SIGMA, IERI1)
        IF (IER .LT. 0) GO TO 39
        HIT = T**3/3.
        ERRI = AMAX1(ERRI,ABS(HIT-HI))
C
    9   CONTINUE
      WRITE (*,170) ERR0
  170 FORMAT (15X,'HVAL',18X,E8.2)
      WRITE (*,180) ERR1
  180 FORMAT (15X,'HPVAL',17X,E8.2)
      WRITE (*,190) ERR2
  190 FORMAT (15X,'HPPVAL',16X,E8.2)
      WRITE (*,200) ERRI
  200 FORMAT (15X,'TSINTL',16X,E8.2)
C
C Test YPC1P, YPC2P, SIGBP, and SMCRV (with both periodic
C   and natural end conditions) by approximating a circle
C   with parametric tension splines.
C
C   Compute N points on the unit circle along with upper and
C     lower bounds B for SIGBP.  Parameter values are angles
C     A uniformly distributed in [0,2*PI].  In each interval
C     the upper bound (distance toward the center) is EPS,
C     and the lower bound is the orthogonal distance from
C     the midpoint of the line segment to the circle.
C
      TWOPI = 8.*ATAN(1.)
      DA = TWOPI/FLOAT(NM1)
      DO 10 I = 1,N
        AI = FLOAT(I-1)*DA
        A(I) = AI
        X(I) = COS(AI)
        Y(I) = SIN(AI)
        IF (I .EQ. 1) GO TO 10
C
        IM1 = I - 1
        T = (A(IM1)+AI)/2.
        BU(IM1) = EPS
        BL(IM1) = -SQRT( (COS(T)-(X(IM1)+X(I))/2.)**2 +
     .                   (SIN(T)-(Y(IM1)+Y(I))/2.)**2 )
   10   CONTINUE
C
C * YPC1P, YPC2P, SIGBP test:
C
      DO 12 IC = 1,2
        IF (IC .EQ. 1) THEN
          CALL YPC1P (N,A,X, XP,IER)
          IF (IER .NE. 0) GO TO 40
          CALL YPC1P (N,A,Y, YP,IER)
          IF (IER .NE. 0) GO TO 40
        ELSE
          CALL YPC2P (N,A,X,SIGMA,WK, XP,IER)
          IF (IER .NE. 0) GO TO 40
          CALL YPC2P (N,A,Y,SIGMA,WK, YP,IER)
          IF (IER .NE. 0) GO TO 40
        ENDIF
C
C   Compute bounds-constrained tension factors SIGMA.
C     Note that, in the case of YPC2P, XP and YP are
C     not recomputed following the change in SIGMA,
C     and the splines are therefore not C-2.
C
        BMAX = 1.
        CALL SIGBP (N,X,Y,XP,YP,TOL,BL,BU,
     .              BMAX, SIGMA, DSMAX,IER)
        I = -1
        IF (IER .LT. 0) GO TO 32
C
        ERR = 0
        NPTS = 3*NM1 + 1
        DT = TWOPI/FLOAT(NPTS-1)
        DO 11 K = 1,NPTS
          T = FLOAT(K-1)*DT
          XT = HVAL (T,N,A,X,XP,SIGMA, IER)
          IF (IER .LT. 0) GO TO 36
          YT = HVAL (T,N,A,Y,YP,SIGMA, IER)
          IF (IER .LT. 0) GO TO 36
          ERRT = SQRT( (COS(T)-XT)**2 + (SIN(T)-YT)**2 )
          ERR = AMAX1(ERR,ERRT)
   11     CONTINUE
        IF (IC .EQ. 1) THEN
          WRITE (*,210) ERR
  210     FORMAT (15X,'YPC1P',17X,E8.2)
        ELSE
          WRITE (*,220) ERR
  220     FORMAT (15X,'YPC2P',17X,E8.2)
        ENDIF
   12   CONTINUE
C
C * SMCRV test:
C
      SM = FLOAT(N)
      SMTOL = SQRT(2./FLOAT(N))
      PERIOD = .TRUE.
      CALL SMCRV (N,A,X,SIGMA,PERIOD,W,SM,SMTOL,WK, XS,
     .            XP,IER)
      IF (IER .NE. 0) GO TO 41
      PERIOD = .FALSE.
      CALL SMCRV (N,A,Y,SIGMA,PERIOD,W,SM,SMTOL,WK, YS,
     .            YP,IER)
      IF (IER .NE. 0) GO TO 41
      ERR = 0
      DO 13 K = 1,NPTS
        T = FLOAT(K-1)*DT
        XT = HVAL (T,N,A,XS,XP,SIGMA, IER)
        IF (IER .LT. 0) GO TO 36
        YT = HVAL (T,N,A,YS,YP,SIGMA, IER)
        IF (IER .LT. 0) GO TO 36
        ERRT = SQRT( (COS(T)-XT)**2 + (SIN(T)-YT)**2 )
        ERR = AMAX1(ERR,ERRT)
   13   CONTINUE
      WRITE (*,230) ERR
  230 FORMAT (15X,'SMCRV',17X,E8.2)
C
C Test ARCL2D and ARCL3D by computing the differences
C   between cumulative arc lengths for the data sets
C   (X,Y) and (X,Y,W), where W(I) = 1 for all I.
C
      DO 14 I = 1,N
        W(I) = 1.
   14   CONTINUE
C
C * ARCL2D/ARCL3D test:
C
      CALL ARCL2D (N,X,Y, A,IER)
      IF (IER .NE. 0) GO TO 42
      CALL ARCL3D (N,X,Y,W, WK,IER)
      IF (IER .NE. 0) GO TO 43
      ERR = 0.
      DO 15 I = 1,N
        ERR = AMAX1( ERR, ABS(A(I)-WK(I)) )
   15   CONTINUE
      WRITE (*,250) ERR
  250 FORMAT (15X,'ARCL2D/ARCL3D',9X,E8.2)
      STOP
C
C Error in YPC1 or YPC2.
C
   31 IF (ISL .LT. 0) THEN
        WRITE (*,310) IER
  310   FORMAT (///10X,'*** ERROR IN YPC1.  IER = ',I2)
      ELSE
        WRITE (*,315) ISL, IER
  315   FORMAT (///10X,'*** ERROR IN YPC2 WITH ISL1 = ',
     .          'ISLN = ',I1,'.  IER = ',I2)
      ENDIF
      STOP
C
C Error in SIGBP (I=-1), SIGBI (I>0), or SIGS (I=0).
C
   32 IF (I .EQ. N) THEN
        WRITE (*,320) IER
  320   FORMAT (///10X,'*** ERROR IN SIGBI.  IER = ',I3)
      ELSEIF (I .GT. 0) THEN
        WRITE (*,322) ICFLG(I), I
  322   FORMAT (///10X,'*** ERROR IN SIGBI.  CONSTRAINT ',I1,
     .          ' IN INTERVAL ',I2,' IS INVALID.')
      ELSEIF (I .EQ. 0) THEN
        WRITE (*,324) IER
  324   FORMAT (///10X,'*** ERROR IN SIGS.  IER = ',I3)
      ELSE
        WRITE (*,326) IER
  326   FORMAT (///10X,'*** ERROR IN SIGBP.  IER = ',I3)
      ENDIF
      STOP
C
C Error in SIG0.
C
   33 WRITE (*,330) I, IER
  330 FORMAT (///10X,'*** ERROR IN SIG0, INTERVAL ',I2,
     .        '.  IER = ',I2)
      STOP
C
C Error in SIG1.
C
   34 WRITE (*,340) I, IER
  340 FORMAT (///10X,'*** ERROR IN SIG1, INTERVAL ',I2,
     .        '.  IER = ',I2)
      STOP
C
C Error in SIG2.
C
   35 WRITE (*,350) I, IER
  350 FORMAT (///10X,'*** ERROR IN SIG2, INTERVAL ',I2,
     .        '.  IER = ',I2)
      STOP
C
C Error in HVAL.
C
   36 WRITE (*,360) T, IER
  360 FORMAT (///10X,'*** ERROR IN HVAL AT T = ',E9.3,
     .        '.  IER = ',I2)
      STOP
C
C Error in HPVAL.
C
   37 WRITE (*,370) T, IER
  370 FORMAT (///10X,'*** ERROR IN HPVAL AT T = ',E9.3,
     .        '.  IER = ',I2)
      STOP
C
C Error in HPPVAL.
C
   38 WRITE (*,380) T, IER
  380 FORMAT (///10X,'*** ERROR IN HPPVAL AT T = ',E9.3,
     .        '.  IER = ',I2)
      STOP
C
C Error in TSINTL.
C
   39 WRITE (*,390) T, IER
  390 FORMAT (///10X,'*** ERROR IN TSINTL (0,T), T = ',E9.3,
     .        '.  IER = ',I2)
      STOP
C
C Error in YPC1P or YPC2P.
C
   40 IF (IC .EQ. 1) THEN
        WRITE (*,400) T, IER
  400   FORMAT (///10X,'*** ERROR IN YPC1P.  IER = ',I2)
      ELSE
        WRITE (*,405) T, IER
  405   FORMAT (///10X,'*** ERROR IN YPC2P.  IER = ',I2)
      ENDIF
      STOP
C
C Error in SMCRV.
C
   41 WRITE (*,410) IER
  410 FORMAT (///10X,'*** ERROR IN SMCRV.  IER = ',I3)
      STOP
C
C Error in ARCL2D.
C
   42 WRITE (*,420) IER
  420 FORMAT (///10X,'*** ERROR IN ARCL2D.  IER = ',I2)
      STOP
C
C Error in ARCL3D.
C
   43 WRITE (*,430) IER
  430 FORMAT (///10X,'*** ERROR IN ARCL3D.  IER = ',I2)
      STOP
      END
