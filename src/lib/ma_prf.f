c*---------------------------------------------------------------------------*
c*									     *
c*				     PANDAS				     *
c*									     *
c*	     Porous media Adaptive Nonlinear finite element solver	     *
c*		    based on Differential Algebraic Systems		     *
c*									     *
c*				 Peter Ellsiepen			     *
c*			Institut fuer Mechanik (Bauwesen)		     *
c*    Universitaet Stuttgart, Pfaffenwaldring 7, 70550 Stuttgart, Germany    *
c*			      Tel: ++49-711-685-6341			     *
c*		  e-mail:  ellsiepen@mechbau.uni-stuttgart.de		     *
c*									     *
c*		  Copyright (c) 1994-1999 by Peter Ellsiepen		     *
c*									     *
c*---------------------------------------------------------------------------*
c*
c*	Module:		MatrixPRF
c*	Description:	FEAP Profile-Loeser (FORTRAN)
c*
c*	File name:	$RCSfile: ma_prf.f,v $
c*	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_prf.f,v $
c*	Author:		Peter Ellsiepen
c*	Last update:	$Author: ellsiepe $
c*	Version:	$Revision: 4.0 $ ($State: Exp $)
c*	Date:		$Date: 1999/12/22 11:37:05 $
c*
c*---------------------------------------------------------------------------*
c* $Log: ma_prf.f,v $
c* Revision 4.0  1999/12/22 11:37:05  ellsiepe
c* PANDAS Release 4.0
c*
c* Revision 3.3  1999/02/19 16:58:05  ellsiepe
c* Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
c*
c* Revision 3.2  1998/09/22 12:19:27  ellsiepe
c* Abfrage von Benutzer-Abbruch (Ctrl-C) innerhalb von DATRI/DASOL
c*
c* Revision 3.1  1998/09/11 14:47:28  ellsiepe
c* Startknoten bei Knoten-Renumerierung (ProfNodeRenumber) benutzerdefinierb.
c*
c* Revision 3.0  1997/08/27 16:51:58  ellsiepe
c* PANDAS RELEASE 3.0
c*
c* Revision 2.0  1997/04/09  11:51:17  ellsiepe
c* PANDAS RELEASE 2.0
c*
c* Revision 1.4  1997/03/14  13:16:56  ellsiepe
c* DATRI-Warning "sign of diagonal changed ..." nur als Message
c*
c* Revision 1.3  1996/12/10  16:48:09  ellsiepe
c* Meldung "sign of diagonal changed ..." ist nicht fatal, nur Warnung
c*
c* Revision 1.2  1996/11/12  11:04:58  ellsiepe
c* Bug in dadot: Ergebnis muss zurueckgegeben werden (Danke, f90!)
c* Ersatz von einigen doutput-Aufrufen durch dmessage
c*
c* Revision 1.1  1996/07/31  12:08:08  ellsiepe
c* Initial revision
c*
c*---------------------------------------------------------------------------*

c*===========================================================================*
c*------------- Global Functions --------------------------------------------*
c*===========================================================================*

c-----------------------------------------------------------------------
c
c  Name       : datri		- LU decomposition of a profile matrix
c
c-----------------------------------------------------------------------
c
c  Parameter  : al	  (i/o) - lower triangular part of matrix
c		au	  (i/o) - upper triangular part of matrix
c		ad	  (i/o) - diagonals		of matrix
c		jp	  (i  ) - pointers to bottom of columns (al,au)
c		neq	  (i  ) - number of equations
c		flg	  (i  ) - unsymmetric matrix? (==> al is used)
c		brk	  (i  ) - pointer to variable "errbrk_" (Ctrl-C)
c		info	  (  o) - info=0: ok, info>0: first bad line
c
c  Revisions  : 09-07-1996	- adopted for PANDAS by Peter Ellsiepen
c		17-07-1996	- added result flag info
c
c  Dimensions : al(jp(neq))	- on output: lower tr. factor of matrix
c		au(jp(neq))	- on output: upper tr. factor of matrix
c		ad(neq)		- on output: inverse of diagonal matrix
c		jp(neq)			     in triangular factor
c
c  Externals  : doutput		- output errors
c		dmessage	- output messages
c  Internals  : dadot,datest,dredu
c
c-----------------------------------------------------------------------
      subroutine datri(al,au,ad,jp,neq,flg,brk,info)
      implicit double precision (a-h,o-z)
c
c.... triangular decomposition of a matrix stored in profile form
c
      logical flg
      logical brk
      dimension al(1),au(1),ad(1),jp(1)
      character*256 outstr
c.... N.B.  tol should be set to approximate half-word precision.
      data zero,one/0.0d0,1.0d0/, tol/0.5d-07/
      info = 0
c.... set initial values for conditioning check
      dimx = zero
      dimn = zero
      do 50 j = 1,neq
      dimn = max(dimn,dabs(ad(j)))
50    continue
      dfig = zero
c.... loop through the columns to perform the triangular decomposition
      jd = 1
      do 200 j = 1,neq
	if (brk) goto 300
	jr = jd + 1
	jd = jp(j)
	jh = jd - jr
	if(jh.gt.0) then
	  is = j - jh
	  ie = j - 1
c.... if diagonal is zero compute a norm for singularity test
	  if(ad(j).eq.zero) call datest(au(jr),jh,daval)
	  do 100 i = is,ie
	    jr = jr + 1
	    id = jp(i)
	    ih = min0(id-jp(i-1),i-is+1)
	    if(ih.gt.0) then
	      jrh = jr - ih
	      idh = id - ih + 1
	      au(jr) = au(jr) - dadot(au(jrh),al(idh),ih)
	      if(flg) al(jr) = al(jr) - dadot(al(jrh),au(idh),ih)
	    endif
100	  continue
	endif
c.... reduce the diagonal
	if (brk) goto 300
	dd = ad(j)
	if(jh.ge.0) then
	  jr = jd - jh
	  jrh = j - jh - 1
	  call dredu(al(jr),au(jr),ad(jrh),jh+1,flg  ,ad(j))
c.... check for possible errors and print warnings
	  if(dabs(ad(j)).lt.tol*dabs(dd))  then
	    write(outstr,2000) j
	    call doutput(outstr)
	    if (info.eq.0) info = j
	  endif
	  if(dd.lt.zero.and.ad(j).gt.zero) then
	    write(outstr,2001) j
	    call dmessage(outstr)
c	    P.E.  Tue Dec 10 17:47:14 MEZ 1996:
c	    Meldung "sign of diagonal changed ..." ist nicht fatal
c	    if (info.eq.0) info = j
	  endif
	  if(dd.gt.zero.and.ad(j).lt.zero) then
	    write(outstr,2001) j
	    call dmessage(outstr)
c	    P.E.  Tue Dec 10 17:47:14 MEZ 1996:
c	    Meldung "sign of diagonal changed ..." ist nicht fatal
c	    if (info.eq.0) info = j
	  endif
	  if(ad(j) .eq.  zero)		   then
	    write(outstr,2002) j
	    call doutput(outstr)
	    if (info.eq.0) info = j
	  endif
c.... complete rank test for a zero diagonal case
	  if(dd.eq.zero.and.jh.gt.0) then
	    if(dabs(ad(j)).lt.tol*daval)   then
	      write(outstr,2003) j
	      call doutput(outstr)
	      if (info.eq.0) info = j
	    endif
	  endif
	endif
c.... store reciprocal of diagonal
	if(ad(j).ne.zero) then
	  dimx	= dmax1(dimx,dabs(ad(j)))
	  dimn	= dmin1(dimn,dabs(ad(j)))
	  dfig	= dmax1(dfig,dd/dabs(ad(j)))
	  ad(j) = one/ad(j)
	endif
200   continue
c.... print conditioning information
      dd = zero
      if(dimn.ne.zero) dd = dimx/dimn
      ifig = dlog10(dfig) + 0.6d0
      write(outstr,2004) dimx,dimn,dd,ifig
      call dmessage(outstr)
      return
300   info = -1
      write(outstr,2005)
      call doutput(outstr)
      return
c.... formats
2000  format(' ***DATRI Warning 1*** loss of at least 7 digits in',
     1 ' reducing diagonal of equation',i5,'-0-')
2001  format(' ***DATRI Warning 2*** sign of diagonal changed when',
     1 ' reducing equation',i5,'-0-')
2002  format(' ***DATRI Warning 3*** reduced diagonal is zero for',
     1 ' equation',i5,'-0-')
2003  format(' ***DATRI Warning 4*** rank failure for zero unreduced',
     1 ' diagonal in equation',i5,'-0-')
2004  format(' Condition check: D-max',e11.4,'; D-min',e11.4,
     1 '; Ratio',e11.4,'/ Maximum no. diagonal digits lost:',i3,'-0-')
2005  format(' ***DATRI Warning 5*** user break received-0-')
      end

c-----------------------------------------------------------------------
c
c  Name       : datest		- column sum of absolute values
c
c-----------------------------------------------------------------------
c
c  Parameter  : au	  (i  ) - start of column
c		jh	  (i  ) - number of elements in column
c		daval	  (  o) - sum of absolute values
c
c  Revisions  : 09-07-1996	- commented by Peter Ellsiepen
c
c-----------------------------------------------------------------------
      subroutine datest(au,jh,daval)
      implicit double precision (a-h,o-z)
      dimension au(jh)
c
c.... test for rank
c
      daval = 0.0d0
      do 100 j = 1,jh
	 daval = daval + dabs(au(j))
100   continue
      return
      end

c-----------------------------------------------------------------------
c
c  Name       : dredu		- reduction of a diagonal element
c
c-----------------------------------------------------------------------
c
c  Parameter  : al	  (i/o) - row	 of lower triangular part of m.
c		au	  (i/o) - column of upper triangular part of m.
c		ad	  (i/o) - reciprocal of diagonals in tr. factor
c		jh	  (i  ) - number of terms in vectors
c		flg	  (i  ) - unsymmetric?
c		dj	  (i/o) - diagonal in matrix to be factored
c
c  Revisions  : 09-07-1996	- adopted for PANDAS by Peter Ellsiepen
c
c-----------------------------------------------------------------------
      subroutine dredu(al,au,ad,jh,flg,dj)
      implicit double precision (a-h,o-z)
c
c.... reduce diagonal element in triangular decomposition
c
      logical flg
      dimension al(jh),au(jh),ad(jh)
      if(.not.flg) then
c.... computation for symmetric matrices
	do 100 j = 1,jh
	  ud	= au(j)*ad(j)
	  dj	= dj - au(j)*ud
	  au(j) = ud
100	continue
c.... computation for unsymmetric matrices
      else
	do 200 j = 1,jh
	  ud	= au(j)*ad(j)
	  dj	= dj - al(j)*ud
	  au(j) = ud
	  al(j) = al(j)*ad(j)
200	continue
      endif
      return
      end

c-----------------------------------------------------------------------
c
c  Name       : dasol		- solution of a l.s. with profile matrix
c
c-----------------------------------------------------------------------
c
c  Parameter  : al	  (i  ) - lower triangular factor of matrix
c		au	  (i  ) - upper triangular factor of matrix
c		ad	  (i  ) - reciprocal of diagonals of factor
c		b	  (i/o) - right hand side / solution
c		jp	  (i  ) - pointers to bottom of columns (al,au)
c		neq	  (i  ) - number of equations
c		energy	  (  o) - energy norm for equations (rhs * sol)
c		brk	  (i  ) - pointer to variable "errbrk_" (Ctrl-C)
c		info	  (  o) - info=0: ok, info=1: zero rhs vector
c
c  Revisions  : 09-07-1996	- adopted for PANDAS by Peter Ellsiepen
c		17-07-1996	- added result flag info
c
c  Externals  : doutput		- output errors
c  Internals  : colred,dadot
c
c-----------------------------------------------------------------------
      subroutine dasol(al,au,ad,b,jp,neq,energy,brk,info)
      implicit double precision (a-h,o-z)
c
c.... solution of symmetric equations stored in profile form
c.... coefficient matrix must be decomposed into its triangular
c.... factors using datri before using dasol.
c
      dimension al(1),au(1),ad(1),b(1),jp(1)
      logical brk
      character*256 outstr
      data zero/0.0d0/
      info = 0
c.... find the first non-zero entry in the right hand side
      do 100 is = 1,neq
	if(b(is).ne.0.0d0) go to 200
100   continue
      write(outstr,2000)
      call doutput(outstr)
      info = 1
      return
c.... reduce the right hand side
200   do 300 j = is+1,neq
	jr = jp(j-1)
	jh = jp(j) - jr
	if(jh.gt.0) then
	  b(j) = b(j) - dadot(al(jr+1),b(j-jh),jh)
	endif
	if (brk) goto 600
300   continue
c.... multiply by inverse of diagonal elements
      energy = zero
      do 400 j = is,neq
	bd = b(j)
	b(j) = b(j)*ad(j)
	energy = energy + bd*b(j)
	if (brk) goto 600
400   continue
c.... backsubstitution
      do 500 j = neq,2,-1
	jr = jp(j-1)
	jh = jp(j) - jr
	if(jh.gt.0) then
	  call colred(au(jr+1),b(j),jh, b(j-jh))
	endif
	if (brk) goto 600
500   continue
      return
600   info = -1
      write(outstr,2001)
      call doutput(outstr)
      return
2000  format(' ***DASOL warning*** zero right-hand-side vector-0-')
2001  format(' ***DASOL warning*** user break received-0-')
      end

c-----------------------------------------------------------------------
c
c  Name       : colred		- columnwise reduction for backsubstit.
c
c-----------------------------------------------------------------------
c
c  Parameter  : au	  (i  ) - column of upper triangular factor
c		xj	  (i  ) - solution of j-th equation
c		nn	  (i  ) - number of terms in current column
c		b	  (i/o) - vector being modified to solution v.
c
c  Revisions  : 09-07-1996	- commented by Peter Ellsiepen
c
c-----------------------------------------------------------------------
      subroutine colred(au,xj,nn,b)
      implicit double precision (a-h,o-z)
c
c.... columnwise reduction for backsubstitution
c
      dimension au(1),b(1)
      do 100 n = 1,nn
	b(n) = b(n) - au(n)*xj
100   continue
      return
      end

c-----------------------------------------------------------------------
c
c  Name       : dadot		- vector dot product
c
c-----------------------------------------------------------------------
c
c  Parameter  : a	  (i  ) - 1st vector
c		b	  (i  ) - 2nd vector
c		n	  (i  ) - length of vectors
c
c  Result     : double		- dot product
c
c  Revisions  : 09-07-1996	- commented by Peter Ellsiepen
c
c-----------------------------------------------------------------------
      double precision function dadot(a,b,n)
      implicit double precision (a-h,o-z)
c
c.... vector dot product
c
      dimension a(n),b(n)
      dot = 0.0
      do i = 1,n
	dot = dot + a(i)*b(i)
      end do
      dadot = dot
c
c Auch moeglich, jedoch auf SGI/Challenge langsamer:
c BLAS-Level1-Routine ddot
c
c      dadot = ddot(n,a,1,b,1)
      return
      end

c-----------------------------------------------------------------------
c
c  Name       : opnum		- optimal node numbering (PFM)
c
c-----------------------------------------------------------------------
c
c  Parameter  : ix	  (i  ) - element -> node connectivity
c		nd	  (  o) - final node numbering
c		ln	  (  o) - pointers for ne array
c		ne	  (  o) - stacked list of el. conn. to each node
c		ndw	  (  o) - global nodal weights
c		msum	  (  o) - global element weights
c		nfrnt	  (  o) - nodes in the front
c		numnp	  (i  ) - number of nodal points
c		numel	  (i  ) - number of elements
c		nen	  (i  ) - max. number of nodes per element
c		prt	  (i  ) - output information?
c		nfirst	  (i  ) - start node given by user
c
c  Revisions  : 17-07-1996	- adopted for PANDAS by Peter Ellsiepen
c		10-09-1998	- P.E.: user specified start node
c
c  Dimensions : ix(nen,numel)
c		nd(numnp)
c		ln(numnp)
c		ne(numnp)
c		ndw(numnp)
c		msum(numel)
c		nfrnt(numnp)
c
c  Externals  : dmessage	- output messages
c  Internals  : front,nodel,nodew
c
c-----------------------------------------------------------------------
      subroutine opnum(ix,nd,ln,ne,ndw,msum,nfrnt,numnp,numel,nen,prt,
     +		       nfirst)
c-----------------------------------------------opnum
c   Calculation of the best order to number equations
c
c   Ref: M. Hoit and E.L. Wilson, 'An Equation
c	 Numbering Algorithm Based on a Minimum
c	 Front Criteria,' Computers & Structures,
c	 v 16, No. 1-4, pp225-239, 1983.
c
c---- Number equations for minimum front width ------
c 1.) Input values
c
c     "numnp" - number of nodes
c     "numel" - number of elements and constraints
c     "ix"    - node numbers connected to elements
c     "nen"   - maximum number of nodes/element
c	      = first dimension of "ix" array
c----------------------------------------------------
c 2.) Scratch arrays computed during calculations
c
c     "ln"    - pointer array for the element number
c		array "ne" connected to nodes
c     "ne"    - elements numbers connected to nodes
c     "ndw"   - node weights
c     "msum"  - element weights
c     "nfrnt" - nodes currently on front
c----------------------------------------------------
c 3.) Output values
c
c     nfrnt(i) = original node for new number i
c     msum(i)  = new element number for element i
c
c----------------------------------------------------
c
c..... type declaration for variables
      logical prt
      integer ie, l, m,minw,ml,mm,mh, n,nf,nn,nsum,
     1	      numnp,numel,nen,node,nume,nstart,numb,nfirst
c..... type declaration for arrays
      integer ix(nen,numel),nd(numnp),ln(numnp),ne(*),ndw(numnp),
     1	      msum(numel),nfrnt(numnp)
      character*256 outstr
c..... intrinsic declaration
      intrinsic abs
c
c---- initialization --------------------------------
      if (prt) then
	write (outstr,2000)
	call dmessage(outstr)
      endif

      node = 0
      nume = 0
c
c---- set the start lists
      call nodel(ix,nd,ln,ne,numnp,numel,nsum,nen)
      do 100 m=1,numel
	msum(m) = 1
  100 continue
c---- locate starting node --------------------------
  200 nstart  = 0
      call nodew(ndw,msum,ix,nen,numnp,numel,nstart)
      if (nstart.ne.0) then
	if (prt) then
	  write (outstr,2004) nstart
	  call dmessage(outstr)
	endif
	if (nfirst.ne.0) then
	  nstart = nfirst
	endif
	nfrnt(1) = nstart
	numb = 1
c---- find next element to be added to front -------
  350	ie = 0
	minw = 32000
c---- (a) loop over existing nodes on front --------
	do 400 nn=1,numb
	  nf = nfrnt(nn)
	  mh = ln(nf)
	  ml = 1
	  if(nf.ne.1) ml = ln(nf-1) + 1
c---- (b) for each node on front check elements ---
	  do 380 mm=ml,mh
c
	    m = ne(mm)
	    if(msum(m).gt.0) then
c---- (c) evaluate increase or decrease in front --
	      nsum = 0
	      do 370 l= 1,nen
		n = abs(ix(l,m))
		if(n.gt.0) then
		  if(ndw(n).eq.msum(m)) nsum = nsum - 1
		  if(nd(n).ge.0)	nsum = nsum + 1
		endif
  370	      continue
c---- (d) compare with previous minimum -----------
	      if(nsum.lt.minw) then
		minw = nsum
		ie   = m
	      endif
	    endif
  380	  continue
c
  400	continue
c---- substract element sums from nodal values -----
	m = ie
	if (prt) then
	  write (outstr,2001) m
	  call dmessage(outstr)
	endif
c
	do 450 l=1,nen
c---- (a) reduce node sums by element weights ------
	  n = abs(ix(l,m))
	  if(n.gt.0) then
	    ndw(n) = ndw(n) - msum(m)
	    call front(nfrnt,nd,n,numb,1)
c---- (b) check if equation is to be numbered ------
	    if(ndw(n).eq.0) then
	      node = node + 1
	      nd(n) = node
	      call front(nfrnt,nd,n,numb,2)
	      if (prt) then
		write (outstr,2002) n
		call dmessage(outstr)
	      endif
	    endif
c
	  endif
  450	continue
c---- (b) remove element from system --------------
	nume = nume + 1
	msum(m) = - nume
c---- check if front has been reduced to zero -----
	if(numb.eq.0) go to 200
	go to 350
      endif
c---- put in final order - add inactive nodes -----
      do 500 n=1,numnp
c
      if(nd(n).eq.0) then
	node = node + 1
	nfrnt(node) = n
	if (prt) then
	  write (outstr,2003) n
	  call dmessage(outstr)
	endif
      else
	nn = nd(n)
	nfrnt(nn) = n
      endif
c
  500 continue
c
      do 600 n = 1,numel
	ne(n) = abs(msum(n))
  600 continue
      do 700 n = 1,numel
	m	= ne(n)
	msum(m) = n
  700 continue
c--------------------------------------------------
 2000 format('/ Calculation of Minimum Front/-0-')
 2001 format(5x,'Next element on front=',i6,'-0-')
 2002 format(5x,'Next node numbered =',i6,'-0-')
 2003 format(5x,'Node with no element attached =',i7,'-0-')
 2004 format(5x,'Starting node number =',i7,'/-0-')
      end

c-----------------------------------------------------------------------
c
c  Name       : nodel		- optimal node numbering (PFM) aux.rout.
c
c-----------------------------------------------------------------------
      subroutine nodel(ix,nd,ln,ne,numnp,numel,nsum,nen)
c..... type declaration for variables
      integer l, m, n,nn,nen,numnp,numel,nsum
c..... type declaration for arrays
      integer nd(numnp),ix(nen,numel),ln(numnp),ne(*)
c..... intrinsic declarations
      intrinsic abs
c---- formation of "nd" and "ln" arrays -------------
      call pzeroi(nd,numnp)
c---- count elements or constraints attached to nodes
      do 200 m=1,numel
c
	do 150 l=1,nen
	  n = abs(ix(l,m))
	  if(n.gt.0) then
	    nd(n) = nd(n) + 1
	  endif
  150	continue
c
  200 continue
c---- form location array ----------------------------
      nsum = 0
      do 300 n=1,numnp
	nsum  = nsum + nd(n)
	ln(n) = nsum
  300 continue
c---- form nodel-element array -----------------------
      do 400 m=1,numel
c
	do 350 l=1,nen
	  n  = abs(ix(l,m))
	  if(n.gt.0) then
	    nd(n)  = nd(n) - 1
	    nn	   = ln(n) - nd(n)
	    ne(nn) = m
	  endif
  350	continue
c
  400 continue
c
      end

c-----------------------------------------------------------------------
c
c  Name       : nodew		- optimal node numbering (PFM) aux.rout.
c
c-----------------------------------------------------------------------
      subroutine nodew(ndw,msum,ix,nen,numnp,numel,nstart)
c..... type declaration for variables
      integer k, l, m,minw, n,nel,nen,numnp,numel,nstart,
     1	      nsum
c..... type declaration for arrays
      integer ndw(numnp),msum(numel),ix(nen,numel)
c..... intrinsic declaration
      intrinsic abs, min
c---- evaluation of node weights -----------------------
      do 100 n=1,numnp
	ndw(n) = 1
  100 continue
      minw = 1
c---- loop five times to evaluate node weights ----------
      do 600 k=1,5
c---- (a) normalize node weights ------------------------
	do 150 n=1,numnp
	  ndw(n) = ndw(n) / minw
  150	continue
c---- (b) compute element weights -----------------------
	do 200 m=1,numel
	  if(msum(m).gt.0) then
c
	    nsum = 0
	    nel  = 0
	    do 180 l=1,nen
	      n = abs(ix(l,m))
	      if(n.gt.0) then
		nel  = nel + 1
		nsum = nsum + ndw(n)
	      endif
  180	    continue
c
	    nsum     = min(nsum,numnp)
	    msum(m)  = nsum / nel
	  endif
c
  200	continue
c---- (c) compute node weights --------------------------
	call pzeroi(ndw, numnp)
c
	do 400 m=1,numel
	  if (msum(m).gt.0) then
	    nsum = 0
c
	    do 380 l=1,nen
	      n = abs(ix(l,m))
	      if(n.gt.0) then
		ndw(n) = ndw(n) + msum(m)
	      endif
  380	    continue
	  endif
c
  400	continue
c---- (d) find minimum value ---------------------------
	minw = 32000
	do 500 n=1,numnp
	  if (ndw(n).gt.0 .and. ndw(n).le.minw) then
	    minw   = ndw(n)
	    nstart = n
	  endif
  500	continue
c
  600 continue
c
      end

c-----------------------------------------------------------------------
c
c  Name       : front		- optimal node numbering (PFM) aux.rout.
c
c-----------------------------------------------------------------------
      subroutine front(nfrnt,nd,n,numb,ntag)
c..... type declaration for variables
      integer l, m, n,numb,ntag
c..... type declaration for arrays
      integer nfrnt(1),nd(1)
c
c---- subroutine to update nodes on front ------------
c
      if(ntag.eq.1) then
c---- add node to front if new node ------------------
	do 100 m=1,numb
	  if(n.eq.nfrnt(m)) return
  100	continue
	numb = numb + 1
	nfrnt(numb) = n
	nd(n) = -1
      else
c---- remove node from front --------------------------
	do 200 m=1,numb
	  if(n.eq.nfrnt(m)) go to 220
  200	continue
c
  220	numb = numb - 1
	if(m.le.numb) then
c
	  do 600 l=m,numb
	    nfrnt(l) = nfrnt(l+1)
  600	  continue
	endif
      endif
c
      end

c-----------------------------------------------------------------------
c
c  Name       : pzeroi		- optimal node numbering (PFM) aux.rout.
c
c-----------------------------------------------------------------------
      subroutine pzeroi(ii,nn)
      integer ii(nn)
c
c ----zero integer array-------------------------------------pzeroi
c
      do 100 n = 1,nn
	ii(n) = 0
100   continue
      return
      end

c______________________________ End of File _________________________________
