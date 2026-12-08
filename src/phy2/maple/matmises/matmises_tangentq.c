  /*
   * Temporaere Variablen des nachfolgenden Maple-Quellcodes
   */
  TValue	t1, t2, t4, t6, t8, t11, t13, t15, t21, t22,
		t29, t31, t33, t35, t37, t39, t41, t42, t43, t46,
		t48, t50, t52, t53, t54, t55, t58, t60, t62, t66,
		t71, t75, t88, t101, t102, t115, t117, t121, t124, t125,
		t127;

  /*
   * Nachfolgender Code wurde mit Maple V.4 generiert von
   * ellsiepe@davinci (Wed Jan 13 23:15:46 MEZ 1999) aus Datei
   * /home/ls2/ellsiepen/src/PANDAS/maple/mises/matmises.in:
   *
   *   #----------------------------------------------------------------
   *   # File:         matmises.in
   *   # Purpose:      von-Mises-Plastizitaet mit isotroper Verfestigung
   *   #               LocDaeResidual/LocDaeTangentQ/LocDaeTangentE
   *   # Author:       Peter Ellsiepen
   *   # Date:         Sun Jan 10 14:11:48 MET 1999
   *   # Remark:       Variablen in q = (Epl, s, Lambda)
   *   #               Lokale Residuumsfunktion als F(t,q,qp;E),
   *   #               wobei E=E(u) die Gesamtverzerrung ist
   *   #----------------------------------------------------------------
   *   
   *   #
   *   # Darstellung der 2D-Tensoren als Vektoren
   *   #
   *   # T = [t11, t22, t33, t21, t12]^T
   *   #
   *   
   *   read(tensor2d);
   *   
   *   # Tensoren mit Eintraegen fuellen
   *   # Eps  = Gesamtverzerrung
   *   # Epl  = plastische Verzerrung
   *   # EplP = plastische Verzerrungsgeschwindigkeit
   *   # N.B.: die Eintraege muessen VOR dem spaeter generierten
   *   #       C-Code deklariert und mit Werten besetzt werden
   *   Eps  := array(1..5, [Eps11 , Eps22 , Eps33 , Eps12 , Eps12 ]);
   *   Epl  := array(1..5, [Epl11 , Epl22 , Epl33 , Epl12 , Epl12 ]);
   *   EplP := array(1..5, [EplP11, EplP22, EplP33, EplP12, EplP12]);
   *   
   *   # Zusammenhaenge definieren (T=Spannung, TD=Deviator, N=Normale)
   *   T      := (Eps,Epl)   -> evalm(  VAR_el_a*     evalm(Eps-Epl) 
   *                                  + VAR_el_b*Inv1(evalm(Eps-Epl))*Id);
   *   TD     := (Eps,Epl)   -> evalm(Dev(T(Eps,Epl)));
   *   TDnorm := (Eps,Epl)   -> FrobNorm(TD(Eps,Epl));
   *   N      := (Eps,Epl)   -> TD(Eps,Epl) / TDnorm(Eps,Epl);
   *   
   *   # Fliessbedingung
   *   Yield  := (Eps,Epl,s) -> TDnorm(Eps,Epl) - SQRT_2_3 * k(s);
   *   
   *   # Lineare und exponentielle isotrope Verfestigung
   *   k      := s -> MAT_h*s 
   *                + MAT_kinf + (MAT_k0-MAT_kinf)*exp(-MAT_a*s);
   *   
   *   # Residuumsfunktionen definieren
   *   # s, sp  = plastische Weglaenge und Zeitableitung
   *   # Lambda = plastischer Multiplikator
   *   # R1     = Fliessregel
   *   # r2     = akkumulierte plast. Verz.
   *   # r3     = Fliessbedingung Viskoplastizitaet (eta=0 ==> Elastopl.)
   *   R1 := (Epl,EplP,s,sp,Lambda, Eps) -> evalm(EplP - Lambda * N(Eps,Epl));
   *   r2 := (Epl,EplP,s,sp,Lambda, Eps) ->         sp - Lambda * SQRT_2_3;
   *   r3 := (Epl,EplP,s,sp,Lambda, Eps) -> - Lambda*MAT_eta
   *                                        + (Yield(Eps,Epl,s)/MAT_sigma0)^MAT_r;
   *   
   *   # Residuum auswerten
   *   Res1 := R1(Epl,EplP,s,sp,Lambda, Eps);
   *   res2 := r2(Epl,EplP,s,sp,Lambda, Eps);
   *   res3 := r3(Epl,EplP,s,sp,Lambda, Eps);
   *   
   *   # Umsortieren in Residuum F(t,q,qp;E)
   *   # N.B.: Eintrag 5 in R1+Tensoren wird ignoriert (*12 = *21 !)
   *   #       ==> Residuum hat 6 Eintraege (4 aus R1  +  r2 und r3)
   *   sidx := 5;      # Index Gleichung/Variable s
   *   lidx := 6;      # Index Gleichung/Variable Lambda
   *   locDaeResidual := array(1..6);
   *   for i from 1 to 4 do
   *     locDaeResidual[i] := Res1[i];
   *   od;
   *   locDaeResidual[sidx] := res2;
   *   locDaeResidual[lidx] := res3;
   *   
   *   # Matrizen fuer Ableitungen deklarieren
   *   # (5 Komponenten wie die 2-d-Tensoren oben)
   *   dR1_dEpl := array(1..5,1..5);
   *   dR1_ds   := array(1..5);
   *   dR1_dlam := array(1..5);
   *   dr2_dEpl := array(1..5);
   *   dr3_dEpl := array(1..5);
   *   
   *   dR1_dEps := array(1..5,1..5);
   *   dr2_dEps := array(1..5);
   *   dr3_dEps := array(1..5);
   *   
   *   # Ableitungen berechnen
   *   dR1_dEpl := MyDiff(Res1, Epl);
   *   dR1_ds   := MyDiff(Res1, s);
   *   dR1_dlam := MyDiff(Res1, Lambda);
   *   
   *   dr2_dEpl := MyDiff(res2, Epl);
   *   dr2_ds   := MyDiff(res2, s);
   *   dr2_dlam := MyDiff(res2, Lambda);
   *   
   *   dr3_dEpl := MyDiff(res3, Epl);
   *   dr3_ds   := MyDiff(res3, s);
   *   dr3_dlam := MyDiff(res3, Lambda);
   *   
   *   dR1_dEps := MyDiff(Res1, Eps);
   *   dr2_dEps := MyDiff(res2, Eps);
   *   dr3_dEps := MyDiff(res3, Eps);
   *   
   *   # Umsortieren der Ableitungen in Tangente \partial F / \partial q
   *   # N.B.: siehe Bemerkung beim Residuum bzgl. der Eintraege
   *   locDaeTangentQ := array(1..6,1..6);
   *   for i from 1 to 4 do
   *     for j from 1 to 4 do
   *       locDaeTangentQ[i,j] := dR1_dEpl[i,j];
   *     od;
   *     locDaeTangentQ[i,sidx] := dR1_ds[i];
   *     locDaeTangentQ[i,lidx] := dR1_dlam[i];
   *   od;
   *   for j from 1 to 4 do
   *     locDaeTangentQ[sidx,j] := dr2_dEpl[j];
   *     locDaeTangentQ[lidx,j] := dr3_dEpl[j];
   *   od;
   *   locDaeTangentQ[sidx,sidx] := dr2_ds;
   *   locDaeTangentQ[sidx,lidx] := dr2_dlam;
   *   locDaeTangentQ[lidx,sidx] := dr3_ds;
   *   locDaeTangentQ[lidx,lidx] := dr3_dlam;
   *   
   *   # Umsortieren der Ableitungen in Tangente \partial F / \partial E
   *   # (Abl. nach Gesamtverzerrung, wird fuer globale Ableitung gebraucht)
   *   locDaeTangentE := array(1..6,1..4);
   *   for j from 1 to 4 do
   *     for i from 1 to 4 do
   *       locDaeTangentE[i,j] := dR1_dEps[i,j];
   *     od;
   *     locDaeTangentE[sidx,j] := dr2_dEps[j];
   *     locDaeTangentE[lidx,j] := dr3_dEps[j];
   *   od;
   *   
   *   # Ausgaben in C-Quellcode
   *   readlib(C);
   *   C(locDaeResidual,filename=`Res.c`,ansi,precision=double,optimized);
   *   C(locDaeTangentQ,filename=`TanQ.c`,ansi,precision=double,optimized);
   *   C(locDaeTangentE,filename=`TanE.c`,ansi,precision=double,optimized);
   *   
   *   # Das war's
   *   quit
   *   
   */
  t1 = VAR_el_a*VAR_el_a;
  t2 = Eps12*Eps12;
  t4 = Epl12*Epl12;
  t6 = t1*Eps22;
  t8 = t1*Epl22;
  t11 = t1*Eps33;
  t13 = t1*Eps12;
  t15 = t1*Eps11;
  t21 = 18.0*t1*t2+18.0*t1*t4+6.0*t6*Epl33+6.0*t8*Eps33-6.0*t8*Epl33-12.0*
t11*Epl33-36.0*t13*Epl12-12.0*t15*Epl11-6.0*t15*Eps22+6.0*t15*Epl22-6.0*t15*
Eps33+6.0*t15*Epl33;
  t22 = t1*Epl11;
  t29 = Eps11*Eps11;
  t31 = Epl11*Epl11;
  t33 = Eps22*Eps22;
  t35 = Epl22*Epl22;
  t37 = Eps33*Eps33;
  t39 = Epl33*Epl33;
  t41 = 6.0*t22*Eps22-6.0*t22*Epl22+6.0*t22*Eps33-6.0*t22*Epl33-12.0*t6*
Epl22-6.0*t6*Eps33+6.0*t1*t29+6.0*t1*t31+6.0*t1*t33+6.0*t1*t35+6.0*t1*t37+6.0*
t1*t39;
  t42 = t21+t41;
  t43 = sqrt(t42);
  t46 = Lambda/t43/t42;
  t48 = VAR_el_a*(Eps11-Epl11);
  t50 = VAR_el_a*(Eps22-Epl22);
  t52 = VAR_el_a*(Eps33-Epl33);
  t53 = 2.0/3.0*t48-t50/3-t52/3;
  t54 = t1*Epl33;
  t55 = -12.0*t15+6.0*t6-6.0*t8+6.0*t11-6.0*t54+12.0*t22;
  t58 = 1/t43;
  t60 = Lambda*t58*VAR_el_a;
  t62 = 6.0*t11-6.0*t54+6.0*t15-6.0*t22-12.0*t6+12.0*t8;
  t66 = 6.0*t6-6.0*t8-12.0*t11+6.0*t15-6.0*t22+12.0*t54;
  t71 = 36.0*t1*Epl12-36.0*t13;
  t75 = 2.0/3.0*t50-t48/3-t52/3;
  t88 = 2.0/3.0*t52-t48/3-t50/3;
  t101 = Eps12-Epl12;
  t102 = VAR_el_a*t101;
  t115 = MAT_k0-MAT_kinf;
  t117 = exp(-MAT_a*s);
  t121 = t43/3-SQRT_2_3*(MAT_h*s+MAT_kinf+t115*t117);
  t124 = pow(t121/MAT_sigma0,MAT_r);
  t125 = t124*MAT_r;
  t127 = 1/t121;
  locDaeTangentQ[0][0] = 3.0/2.0*t46*t53*t55+2.0*t60;
  locDaeTangentQ[0][1] = 3.0/2.0*t46*t53*t62-t60;
  locDaeTangentQ[0][2] = 3.0/2.0*t46*t53*t66-t60;
  locDaeTangentQ[0][3] = 3.0/2.0*t46*t53*t71;
  locDaeTangentQ[0][4] = 0.0;
  locDaeTangentQ[0][5] = -3.0*t58*t53;
  locDaeTangentQ[1][0] = 3.0/2.0*t46*t75*t55-t60;
  locDaeTangentQ[1][1] = 3.0/2.0*t46*t75*t62+2.0*t60;
  locDaeTangentQ[1][2] = 3.0/2.0*t46*t75*t66-t60;
  locDaeTangentQ[1][3] = 3.0/2.0*t46*t75*t71;
  locDaeTangentQ[1][4] = 0.0;
  locDaeTangentQ[1][5] = -3.0*t58*t75;
  locDaeTangentQ[2][0] = 3.0/2.0*t46*t88*t55-t60;
  locDaeTangentQ[2][1] = 3.0/2.0*t46*t88*t62-t60;
  locDaeTangentQ[2][2] = 3.0/2.0*t46*t88*t66+2.0*t60;
  locDaeTangentQ[2][3] = 3.0/2.0*t46*t88*t71;
  locDaeTangentQ[2][4] = 0.0;
  locDaeTangentQ[2][5] = -3.0*t58*t88;
  locDaeTangentQ[3][0] = 3.0/2.0*t46*t102*t55;
  locDaeTangentQ[3][1] = 3.0/2.0*t46*t102*t62;
  locDaeTangentQ[3][2] = 3.0/2.0*t46*t102*t66;
  locDaeTangentQ[3][3] = 3.0/2.0*t46*t102*t71+3.0*t60;
  locDaeTangentQ[3][4] = 0.0;
  locDaeTangentQ[3][5] = -3.0*t58*VAR_el_a*t101;
  locDaeTangentQ[4][0] = 0.0;
  locDaeTangentQ[4][1] = 0.0;
  locDaeTangentQ[4][2] = 0.0;
  locDaeTangentQ[4][3] = 0.0;
  locDaeTangentQ[4][4] = 0.0;
  locDaeTangentQ[4][5] = -SQRT_2_3;
  locDaeTangentQ[5][0] = t125*t58*t55*t127/6;
  locDaeTangentQ[5][1] = t125*t58*t62*t127/6;
  locDaeTangentQ[5][2] = t125*t58*t66*t127/6;
  locDaeTangentQ[5][3] = t125*t58*t71*t127/6;
  locDaeTangentQ[5][4] = -t125*SQRT_2_3*(MAT_h-t115*MAT_a*t117)*t127;
  locDaeTangentQ[5][5] = -MAT_eta;
