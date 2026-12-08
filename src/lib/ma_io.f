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
c*	Module:		MatrixCSR
c*	Description:	Ein- und Ausgabe-Funktionen fuer CSR- und MSR-Matrizen
c*
c*	File name:	$RCSfile: ma_io.f,v $
c*	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/ma_io.f,v $
c*	Author:		Peter Ellsiepen
c*	Last update:	$Author: ellsiepe $
c*	Version:	$Revision: 4.0 $ ($State: Exp $)
c*	Date:		$Date: 1999/12/22 11:37:05 $
c*
c*---------------------------------------------------------------------------*
c* $Log: ma_io.f,v $
c* Revision 4.0  1999/12/22 11:37:05  ellsiepe
c* PANDAS Release 4.0
c*
c* Revision 3.1  1999/02/19 16:58:01  ellsiepe
c* Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
c*
c* Revision 3.0  1997/08/27 16:51:57  ellsiepe
c* PANDAS RELEASE 3.0
c*
c* Revision 2.0  1997/04/09  11:51:17  ellsiepe
c* PANDAS RELEASE 2.0
c*
c* Revision 1.3  1996/03/28  19:15:06  ellsiepe
c* IBM-FORTRAN mag "status='read'" nicht, geaendert in "old"
c*
c* Revision 1.2  1996/03/28  17:22:07  ellsiepe
c* ERSTE VERSION FUER ALLE
c*
c* Revision 1.1  1996/02/15  21:22:08  ellsiepe
c* erste Version, die FEAP ersetzen kann
c*
c*---------------------------------------------------------------------------*

c==============================================================================
      subroutine csrwrite(n,a,ja,ia,rhs,guess)
c
c.....Argumente
c
      integer n,ia(n+1),ja(*)
      real*8 a(*),rhs(n)
      logical guess
c
c.....lokale Variablen
c
      character*72 title
      character*8 key
      character*3 type
      character*2 guesol
c
c.....Anweisungen
c
      if (guess) then
	guesol = 'GN'
      else
	guesol = 'NN'
      endif
      title='FEM Steifigkeits-Matrix'
      key='SPARSKIT'
      type='rua'
      open (unit=10,file='MATRIX.HB',status='unknown')
      call prtmt(n,n,a,ja,ia,rhs,guesol,title,key,type,16,3,10)
      close (10)
      return
      end

c==============================================================================
      subroutine csrread(nmax,nzmax,a,ja,ia,rhs,guess,ierr)
c
c.....Argumente
c
      integer nmax,nzmax,ierr,ia(nmax+1),ja(*)
      real*8 a(*),rhs(nmax)
      logical guess
c
c.....lokale Variablen
c
      integer nrhs,nrow,ncol,nnz
      character*72 title
      character*8 key
      character*3 type
      character*2 guesol
c
c.....Anweisungen
c
      if (guess) then
	nrhs=nmax*2
      else
	nrhs=nmax
      endif
      open (unit=10,file='MATRIX.HB',status='old')
      call readmt(nmax,nzmax,3,10,a,ja,ia,rhs,nrhs,
     +		  guesol,nrow,ncol,nnz,title,key,type,ierr)
      close (10)
      return
      end

c==============================================================================
      subroutine csrplot(nrow,ncol,ja,ia)
c
c.....Argumente
c
      integer nrow,ncol,ia(nrow+1),ja(*)
c
c.....lokale Variablen
c
      integer idummy(1), ptitle
      real size
      character title*72, munt*2
      data iout/10/, size/18.0/, nlines/0/, ptitle/0/,mode/0/
      data munt/'cm'/
c
c.....Anweisungen
c
      title='FEM Steifigkeits-Matrix'
      open (unit=10,file='MATRIX.ps',status='unknown')
      call pspltm(nrow,ncol,mode,ja,ia,title,ptitle,size,munt,
     +	   nlines,idummy,iout)
      close (10)
      return
      end

c==============================================================================
      subroutine msrplot(nrow,ncol,ja,ia)
c
c.....Argumente
c
      integer nrow,ncol,ia(nrow+1),ja(*)
c
c.....lokale Variablen
c
      integer idummy(1), ptitle
      real size
      character title*72, munt*2
      data iout/10/, size/18.0/, nlines/0/, ptitle/0/,mode/2/
      data munt/'cm'/
c
c.....Anweisungen
c
      title='FEM Vorkonditionierungs-Matrix'
      open (unit=10,file='MATRIX_PRECOND.ps',status='unknown')
      call pspltm(nrow,ncol,mode,ja,ia,title,ptitle,size,munt,
     +	   nlines,idummy,iout)
      close (10)
      return
      end

c*______________________________ End of File ________________________________*
