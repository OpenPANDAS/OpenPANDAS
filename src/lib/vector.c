/*---------------------------------------------------------------------------*\
 *									     *
 *				     PANDAS				     *
 *									     *
 *	     Porous media Adaptive Nonlinear finite element solver	     *
 *		    based on Differential Algebraic Systems		     *
 *									     *
 *				 Peter Ellsiepen			     *
 *			Institut fuer Mechanik (Bauwesen)		     *
 *    Universitaet Stuttgart, Pfaffenwaldring 7, 70550 Stuttgart, Germany    *
 *			      Tel: ++49-711-685-6341			     *
 *		  e-mail:  ellsiepen@mechbau.uni-stuttgart.de		     *
 *									     *
 *		  Copyright (c) 1994-1999 by Peter Ellsiepen		     *
 *									     *
 *---------------------------------------------------------------------------*
 *
 *	Module:		Vector
 *	Description:	Vector handling
 *
 *	File name:	$RCSfile: vector.c,v $
 *	Source:		$Source: /home/ls2/pandas/cvs/data/pandas/src/lib2/vector.c,v $
 *	Author:		Peter Ellsiepen
 *	Last update:	$Author: ellsiepe $
 *	Version:	$Revision: 4.0 $ ($State: Exp $)
 *	Date:		$Date: 1999/12/22 11:37:07 $
 *
 *---------------------------------------------------------------------------*
 * $Log: vector.c,v $
 * Revision 4.0  1999/12/22 11:37:07  ellsiepe
 * PANDAS Release 4.0
 *
 * Revision 3.4  1999/12/21 12:55:43  ammann
 * Neue Funktionen PermutSave/PermutLoad zum Speichern/Laden von Permutationen
 *
 * Revision 3.3  1999/02/19 16:58:34  ellsiepe
 * Update der Dateikoepfe (Jahr 1999); BLANKs in TABs umgewandelt
 *
 * Revision 3.2  1998/09/14 18:45:57  ellsiepe
 * Bearbeitung von GCC-Warnungen
 *
 * Revision 3.1  1998/08/12 08:53:01  ellsiepe
 * Neue Funktion VectorSet zum Setzen aller Komponenten auf einen Wert
 *
 * Revision 3.0  1997/08/27 16:51:46  ellsiepe
 * PANDAS RELEASE 3.0
 *
 * Revision 2.2  1997/08/27  16:49:31  ellsiepe
 * Identifikations-String fuer what (SCCS) und ident (RCS)
 * Erste Version im RCS/CVS
 *
 * Revision 2.1  1997/06/23  17:05:22  ellsiepe
 * Verwendung von ZERO statt 0.0
 *
 * Revision 2.0  1997/04/09 11:42:05  ellsiepe
 * PANDAS RELEASE 2.0
 *
 * Revision 1.7  1996/09/25  15:43:05  ellsiepe
 * Explizite Typecasts bei allen Mathe-Funktionen aus math.h
 *
 * Revision 1.6  1996/07/30  16:05:05  ellsiepe
 * Kommentare / TABs
 *
 * Revision 1.5  1996/06/28  20:31:42  ellsiepe
 * LCLint-Korrekturen
 *
 * Revision 1.4  1996/06/11  13:44:33  ellsiepe
 * Berechnung der gewichteten Normen veraendert; ungew. Normen sind Funktionen
 *
 * Revision 1.3  1996/03/28  17:22:07  ellsiepe
 * ERSTE VERSION FUER ALLE
 *
 * Revision 1.2  1996/03/25  19:34:05  ellsiepe
 * "Taufe"; Funktionen zum Laden/Speichern
 *
 * Revision 1.1  1996/02/15  21:21:15  ellsiepe
 * Initial revision
 *
\*---------------------------------------------------------------------------*/

#ifndef lint						/* for what or ident */
static	const char	id[] = "@(#) $Id: vector.c,v 4.0 1999/12/22 11:37:07 ellsiepe Exp $";
static	__thread void   *id_p = (void *) &id;			/* don't optimize id */
#endif

/*===========================================================================*\
 *------------- Includes ----------------------------------------------------*
\*===========================================================================*/

#include "vector.h"
#include "memory.h"
#include "error.h"
#include "files.h"

/*===========================================================================*\
 *------------- Defines -----------------------------------------------------*
\*===========================================================================*/

#define SMALL	MACHEPS

/*===========================================================================*\
 *------------- Global Functions --------------------------------------------*
\*===========================================================================*/

/*---------------------------------------------------------------------------*\
 *		Vektor anlegen/vergroessern				     *
\*---------------------------------------------------------------------------*/
PVector		VectorResize(
PVector		v,
TCount		n)
{
  if (v == NULL)
  {
    AllocNew(v, TVector, 1);
  }

  if (VectorValid(v) && n<=v->max_n)
    v->n = n;
  else
  {
    v->n = v->max_n = n;
    Allocate(v->ve, TValue, n);
  }

  return v;
}

/*---------------------------------------------------------------------------*\
 *		Vektor kopieren						     *
\*---------------------------------------------------------------------------*/
PVector		VectorCopy(
PVector		v,
PVector		r)
{
  TCount	n  = v->n;
  PValue	ve = v->ve;
  PValue	re;

  if (!VectorValid(r))
    r = VectorNew(n);

  re = r->ve;
  while (n--)
    *re++ = *ve++;

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Vektor auf einen Wert setzen				     *
\*---------------------------------------------------------------------------*/
void		VectorSet(
PVector		v,
TValue		val)
{
  TCount	n  = v->n;
  PValue	ve = v->ve;

  while (n--)
    *ve++ = val;
}

/*---------------------------------------------------------------------------*\
 *		Skalarprodukt r = sum_i v1_i * v2_i			     *
\*---------------------------------------------------------------------------*/
TValue		VectorDot(
PVector		v1,
PVector		v2)
{
  TCount	n   = v1->n;
  PValue	ve1 = v1->ve;
  PValue	ve2 = v2->ve;
  TValue	r   = ZERO;

  while (n--)
    r += (*ve1++) * (*ve2++);

  return r;
}

/*---------------------------------------------------------------------------*\
 *		normlisiertere Vektor (Norm2)                                        *
\*---------------------------------------------------------------------------*/
void		VectorNormalise2(
PVector		v1)
{
  TValue	norm;
  
  norm =  VectorNorm2(v1);
  VectorMltS(v1, norm);
}

/*---------------------------------------------------------------------------*\
 *		1-Norm (Summennorm): r = sum_i |v_i|			     *
\*---------------------------------------------------------------------------*/
TValue		VectorNorm1(
PVector		v)
{
  TValue	norm = ZERO;
  TCount	n    = v->n;
  PValue	ve   = v->ve;

  while (n--)
    norm += FABS(*ve++);

  return norm;
}

/*---------------------------------------------------------------------------*\
 *		2-Norm (euklidische Norm): r = sqrt(sum v_i^2)		     *
\*---------------------------------------------------------------------------*/
TValue		VectorNorm2(
PVector		v)
{
  TValue	norm = ZERO;
  TCount	n    = v->n;
  PValue	ve   = v->ve;
  TValue	h;

  while (n--)
  {
    h = (*ve++);
    norm += h*h;
  }

  return SQRT(norm);
}

/*---------------------------------------------------------------------------*\
 *		Unendlich-Norm (Maximumnorm): r = max_i |v_i|		     *
\*---------------------------------------------------------------------------*/
TValue		VectorNormI(
PVector		v)
{
  TValue	norm = ZERO;
  TCount	n    = v->n;
  PValue	ve   = v->ve;
  TValue	h;

  while (n--)
  {
    h	 = FABS(*ve++);
    norm = MAX(norm, h);
  }

  return norm;
}

/*---------------------------------------------------------------------------*\
 *		Skalierte 1-Norm r = 1/n * sum_i |v_i / s_i|		     *
\*---------------------------------------------------------------------------*/
TValue		VectorNorm1S(
PVector		v,
PVector		s,
TValue		small)
{
  TValue	norm = ZERO;
  TCount	n    = v->n;
  PValue	ve   = v->ve;
  TValue	ninv = 1.0 / (double)n;
  PValue	se;
  TValue	h;

  Assert((VectorValid(s)), ("Skalierungsvektor ist ungueltig"));

  se = s->ve;
  while (n--)
  {
    h	  = FABS(*se++);
    h	  = MAX(h, SMALL);
    h	  = MAX(h, small);
    norm += FABS(*ve++ / h);
  }

  norm *= ninv;

  return norm;
}

/*---------------------------------------------------------------------------*\
 *		Skalierte 2-Norm r = sqrt(1/n * sum_i (v_i / s_i)^2)	     *
\*---------------------------------------------------------------------------*/
TValue		VectorNorm2S(
PVector		v,
PVector		s,
TValue		small)
{
  TValue	norm = ZERO;
  TCount	n    = v->n;
  PValue	ve   = v->ve;
  TValue	ninv = 1.0 / (double)n;
  PValue	se;
  TValue	h;

  Assert((VectorValid(s)), ("Skalierungsvektor ist ungueltig"));

  se = s->ve;
  while (n--)
  {
    h	  = FABS(*se++);
    h	  = MAX(h, SMALL);
    h	  = MAX(h, small);
    h	  = (*ve++) / h;
    norm += h*h;
  }

  norm *= ninv;

  return SQRT(norm);
}

/*---------------------------------------------------------------------------*\
 *		Skalierte Unendlich-Norm r = max_i |v_i / s_i|		     *
\*---------------------------------------------------------------------------*/
TValue		VectorNormIS(
PVector		v,
PVector		s,
TValue		small)
{
  TValue	norm = ZERO;
  TCount	n    = v->n;
  PValue	ve   = v->ve;
  PValue	se;
  TValue	h;

  Assert((VectorValid(s)), ("Skalierungsvektor ist ungueltig"));

  se = s->ve;
  while (n--)
  {
    h	 = FABS(*se++);
    h	 = MAX(h, SMALL);
    h	 = MAX(h, small);
    h	 = FABS(*ve++ / h);
    norm = MAX(norm, h);
  }

  return norm;
}

/*---------------------------------------------------------------------------*\
 *		Vektor-Addition						     *
\*---------------------------------------------------------------------------*/
PVector		VectorAdd(
PVector		v1,
PVector		v2,
PVector		r)
{
  TCount	n   = v1->n;
  PValue	ve1 = v1->ve;
  PValue	ve2 = v2->ve;
  PValue	re;

  if (!VectorValid(r))
    r = VectorNew(n);

  Assert((v1->n == v2->n && v2->n == r->n), ("Groessen muessen stimmen"));

  re = r->ve;
  while (n--)
    *re++ = (*ve1++) + (*ve2++);

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Vektor-Addition inkl. Skalar-Multiplikation v1+s*v2	     *
\*---------------------------------------------------------------------------*/
PVector		VectorAddS(
PVector		v1,
TValue		s,
PVector		v2,
PVector		r)
{
  TCount	n   = v1->n;
  PValue	ve1 = v1->ve;
  PValue	ve2 = v2->ve;
  PValue	re;

  if (!VectorValid(r))
    r = VectorNew(n);

  Assert((v1->n == v2->n && v2->n == r->n), ("Groessen muessen stimmen"));

  re = r->ve;
  while (n--)
    *re++ = (*ve1++) + s * (*ve2++);

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Vektor-Subtraktion					     *
\*---------------------------------------------------------------------------*/
PVector		VectorSub(
PVector		v1,
PVector		v2,
PVector		r)
{
  TCount	n   = v1->n;
  PValue	ve1 = v1->ve;
  PValue	ve2 = v2->ve;
  PValue	re;

  if (!VectorValid(r))
    r = VectorNew(n);

  Assert((v1->n == v2->n && v2->n == r->n), ("Groessen muessen stimmen"));

  re = r->ve;
  while (n--)
    *re++ = (*ve1++) - (*ve2++);

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Vektor mit Skalar multiplizieren			     *
\*---------------------------------------------------------------------------*/
void		VectorMltS(
PVector		v,
TValue		s)
{
  TCount	n  = v->n;
  PValue	ve = v->ve;

  while (n--)
    *ve++ *= s;
}

/*---------------------------------------------------------------------------*\
 *		Vektoren subtrahieren und dabei beide     *
 *		Summanden skalar mutliplizieren: r = alpha * v1 - beta * v2	     *
\*---------------------------------------------------------------------------*/
PVector		VectorSubMltS2(
TValue      alpha,
PVector		v1,
TValue      beta,
PVector		v2,
PVector		r)
{
  TCount	n   = v1->n;
  PValue	ve1 = v1->ve;
  PValue	ve2 = v2->ve;
  PValue	re;

  if (!VectorValid(r))
    r = VectorNew(n);

  Assert((v1->n == v2->n && v2->n == r->n), ("Groessen muessen stimmen"));

  re = r->ve;
  while (n--)
    *re++ = alpha * (*ve1++) - beta * (*ve2++);

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Vektoren addieren und dabei beide     *
 *		Summanden skalar mutliplizieren: r = alpha * v1 + beta * v2	     *
\*---------------------------------------------------------------------------*/
PVector		VectorAddMltS2(
TValue      alpha,
PVector		v1,
TValue      beta,
PVector		v2,
PVector		r)
{
  TCount	n   = v1->n;
  PValue	ve1 = v1->ve;
  PValue	ve2 = v2->ve;
  PValue	re;

  if (!VectorValid(r))
    r = VectorNew(n);

  Assert((v1->n == v2->n && v2->n == r->n), ("Groessen muessen stimmen"));

  re = r->ve;
  while (n--)
    *re++ = alpha * (*ve1++) + beta * (*ve2++);

  return r;
}
/*---------------------------------------------------------------------------*\
 *		Vektor mit Diagonalmatrix skalieren			     *
\*---------------------------------------------------------------------------*/
PVector		VectorScale(
PVector		diag,
PVector		v,
PVector		r)
{
  TCount	n  = diag->n;
  PValue	de = diag->ve;
  PValue	ve = v->ve;
  PValue	re;

  if (!VectorValid(r))
    r = VectorNew(n);

  Assert((diag->n == v->n && v->n == r->n), ("Groessen muessen stimmen"));

  re = r->ve;
  while (n--)
    *re++ = (*de++) * (*ve++);

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Vektor in Datei abspeichern				     *
\*---------------------------------------------------------------------------*/
TBool		VectorSave(
FILE	       *f,
PVector		v,
char	       *ident,
TBool		binary)
{
  TBool		ok;
  TBool		def;
  TIndex	n;
  PValue	ve;

  Assert((f != NULL), ("Datei muss offen sein zum schreiben"));

  ok = TRUE;

  if (!binary)
  {
    if (strlen(ident) > 16)				/* Laenge Name > 16? */
      ident[16] = '\0';					/* dann festlegen    */

    ok = ok
      && (fprintf(f, "VECTOR_START\n") > 0)		/* Kopf   schreiben  */
      && (fprintf(f, "%-16s\n", ident) > 0);		/* Name   schreiben  */
  }

  def = (v != NULL);					/* Flag   "gueltig?" */
  ok  = ok && FileSaveBytes(f, &def, sizeof(TBool), binary);

  if (ok && def)					/* Vektor gueltig?   */
  {
    n  = v->n;
    ve = v->ve;

    ok = ok && FileSaveIndex(f, &n, 1, binary)		/* Laenge schreiben  */
	    && FileSaveValue(f, ve, n, binary);		/* Vektor schreiben  */
  }

  if (!binary)
    ok = ok && (fprintf(f, "VECTOR_END\n") > 0);	/* Ende   schreiben  */

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Vektor aus Datei laden					     *
\*---------------------------------------------------------------------------*/
TBool		VectorLoad(
FILE	       *f,
PVector        *v,
TBool		binary)
{
  TBool		ok;
  TBool		def;
  TIndex	n;
  PValue	ve;
  char		dummy[16+1];
  int		c;

  Assert((f != NULL), ("Datei muss offen sein zum lesen"));
  Assert((v != NULL), ("Vektor muss definiert sein"));

  ok = TRUE;

  if (!binary)
  {
    while (fscanf(f, "#%*[^\n]%[\n]", dummy) == 1)	/* Kommentare  lesen */
      ;
    while ((c = fgetc(f)) == '\n')			/* Leerz. ueberlesen */
      ;
    ungetc(c, f);
    ok = (fscanf(f, "VECTOR_START%[\n]", dummy) == 1)	/* Kopf        lesen */
      && (fread(dummy, (size_t)(16+1), 1, f) == 1);	/* Name   ueberlesen */
  }

  ok = ok
    && FileLoadBytes(f, &def, sizeof(TBool), binary);	/* Flag   lesen      */

  if (ok && def)					/* Vektor gueltig?   */
  {
    if ((ok = FileLoadIndex(f, &n, 1, binary)))		/* Laenge lesen      */
    {
      *v = VectorResize(*v, n);				/* Speicher holen    */
      ve = (*v)->ve;

      ok = FileLoadValue(f, ve, n, binary);		/* Vektor lesen      */
    }
  }

  if (!binary)
    ok = ok && (fscanf(f, "%*[\n]VECTOR_END%[\n]",
					dummy) == 1);	/* Ende   lesen      */

  if (!ok || !def)					/* Fehler od. ung.?  */
    VectorFree((*v));					/* Vektor wegwerfen  */

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Permutation anlegen/vergroessern			     *
\*---------------------------------------------------------------------------*/
PPermut		PermutResize(
PPermut		p,
TCount		n)
{
  if (p == NULL)
  {
    AllocNew(p, TPermut, 1);
  }

  if (PermutValid(p) && n<=p->max_n)
    p->n = n;
  else
  {
    Allocate(p->pe, TIndex, n);
    p->n     = n;
    p->max_n = n;
  }

  return p;
}

/*---------------------------------------------------------------------------*\
 *		Permutation kopieren					     *
\*---------------------------------------------------------------------------*/
PPermut		PermutCopy(
PPermut		p,
PPermut		r)
{
  TCount	n  = p->n;
  PIndex	pe = p->pe;
  PIndex	re;

  r = PermutResize(r, n);

  re = r->pe;
  while (n--)
    *re++ = *pe++;

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Identische Permutation					     *
\*---------------------------------------------------------------------------*/
void		PermutIdent(
PPermut		p)
{
  TCount	n = p->n;
  PIndex	e = p->pe;
  TIndex	i = 1;

  while (n--)
    *e++ = i++;
}

/*---------------------------------------------------------------------------*\
 *		Permutation invertieren					     *
\*---------------------------------------------------------------------------*/
PPermut		PermutInvert(
PPermut		p)
{
  TCount	n = p->n;
  TIndex	i;
  PPermut	q;

  q = PermutNew(n);

  for (i=1 ; i<=n ; i++)
    PermutSetVal(q, PermutGetVal(p, i), i);

  PermutCopy(q, p);
  PermutFree(q);

  return p;
}

/*---------------------------------------------------------------------------*\
 *		Vektor permutieren					     *
\*---------------------------------------------------------------------------*/
PVector		PermutVector(
PPermut		p,
PVector		v,
PVector		r)
{
  TCount	n = v->n;
  TIndex	i;

  Assert((p->n == v->n), ("Permutation und Vektor muessen gleich gross sein"));
  Assert((v != r), ("Vektor-Permutation funktioniert nicht in-situ"));

  r = VectorResize(r, n);

  for (i=1 ; i<=n ; i++)
    VectorSetVal(r, i, VectorGetVal(v, PermutGetVal(p, i)));

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Vektor permutieren mit inverser Permutation		     *
\*---------------------------------------------------------------------------*/
PVector		PermutVecInv(
PPermut		p,
PVector		v,
PVector		r)
{
  TCount	n = v->n;
  TIndex	i;

  Assert((p->n == v->n), ("Permutation und Vektor muessen gleich gross sein"));
  Assert((v != r), ("Vektor-Permutation funktioniert nicht in-situ"));

  r = VectorResize(r, n);

  for (i=1 ; i<=n ; i++)
    VectorSetVal(r, PermutGetVal(p, i), VectorGetVal(v, i));

  return r;
}

/*---------------------------------------------------------------------------*\
 *		Permutatuion in Datei abspeichern			     *
\*---------------------------------------------------------------------------*/
TBool		PermutSave(
FILE	       *f,
PPermut		p,
char	       *ident,
TBool		binary)
{
  TBool		ok;
  TBool		def;
  TIndex	n;
  PIndex	pe;

  Assert((f != NULL), ("Datei muss offen sein zum schreiben"));

  ok = TRUE;

  if (!binary)
  {
    if (strlen(ident) > 16)				/* Laenge Name > 16? */
      ident[16] = '\0';					/* dann festlegen    */

    ok = ok
      && (fprintf(f, "PERMUT_START\n") > 0)		/* Kopf   schreiben  */
      && (fprintf(f, "%-16s\n", ident) > 0);		/* Name   schreiben  */
  }

  def = (p != NULL);					/* Flag   "gueltig?" */
  ok  = ok && FileSaveBytes(f, &def, sizeof(TBool), binary);

  if (ok && def)					/* Permut. gueltig?  */
  {
    n  = p->n;
    pe = p->pe;

    ok = ok && FileSaveIndex(f, &n, 1, binary)		/* Laenge schreiben  */
	    && FileSaveIndex(f, pe, n, binary);		/* Permut. schreiben */
  }

  if (!binary)
    ok = ok && (fprintf(f, "PERMUT_END\n") > 0);	/* Ende   schreiben  */

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Permutatuion aus Datei laden				     *
\*---------------------------------------------------------------------------*/
TBool		PermutLoad(
FILE	       *f,
PPermut        *p,
TBool		binary)
{
  TBool		ok;
  TBool		def;
  TIndex	n;
  PIndex	pe;
  char		dummy[16+1];
  int		c;

  Assert((f != NULL), ("Datei muss offen sein zum lesen"));
  Assert((p != NULL), ("Permutation muss definiert sein"));

  ok = TRUE;

  if (!binary)
  {
    while (fscanf(f, "#%*[^\n]%[\n]", dummy) == 1)	/* Kommentare  lesen */
      ;
    while ((c = fgetc(f)) == '\n')			/* Leerz. ueberlesen */
      ;
    ungetc(c, f);
    ok = (fscanf(f, "PERMUT_START%[\n]", dummy) == 1)	/* Kopf        lesen */
      && (fread(dummy, (size_t)(16+1), 1, f) == 1);	/* Name   ueberlesen */
  }

  ok = ok
    && FileLoadBytes(f, &def, sizeof(TBool), binary);	/* Flag   lesen      */

  if (ok && def)					/* Permut. gueltig?  */
  {
    if ((ok = FileLoadIndex(f, &n, 1, binary)))		/* Laenge lesen      */
    {
      *p = PermutResize(*p, n);				/* Speicher holen    */
      pe = (*p)->pe;

      ok = FileLoadIndex(f, pe, n, binary);		/* Permut. lesen     */
    }
  }

  if (!binary)
    ok = ok && (fscanf(f, "%*[\n]PERMUT_END%[\n]",
					dummy) == 1);	/* Ende   lesen      */

  if (!ok || !def)					/* Fehler od. ung.?  */
    PermutFree((*p));					/* Permut. wegwerfen */

  return ok;
}

/*---------------------------------------------------------------------------*\
 *		Vector cross production					     *
\*---------------------------------------------------------------------------*/
PVector		VectorCross(
PVector		v1,
PVector		v2,
PVector		r)
{
  TCount	n   = v1->n;
  PValue	ve1 = v1->ve;
  PValue	ve2 = v2->ve;
  PValue	re;

  if (!VectorValid(r))
    r = VectorNew(n);

  Assert((v1->n == 3 && v2->n == 3 && r->n==3), ("Groessen muessen 3 sein"));

  VectorSetVal(r,1,VectorGetVal(v1,2)*VectorGetVal(v2,3)-VectorGetVal(v1,3)*VectorGetVal(v2,2));
  VectorSetVal(r,2,VectorGetVal(v1,3)*VectorGetVal(v2,1)-VectorGetVal(v1,1)*VectorGetVal(v2,3));
  VectorSetVal(r,3,VectorGetVal(v1,1)*VectorGetVal(v2,2)-VectorGetVal(v1,2)*VectorGetVal(v2,1));
  
  return r;
}
/*---------------------------------------------------------------------------*\
 *		Vector normalise					     *
\*---------------------------------------------------------------------------*/
PVector		VectorNormalise(
PVector		v1,
PVector		v2)
{
	TValue	n;
	
	n=VectorNorm2(v1);
	
	VectorSetVal(v2,1,VectorGetVal(v1,1)/n);
	VectorSetVal(v2,2,VectorGetVal(v1,2)/n);
	VectorSetVal(v2,3,VectorGetVal(v1,3)/n);
	
	return v2;
	}

TBool	VectorParallel(
PVector		A,					/* Target tensor*/
PVector		B)					/* Eigenvalue vector [lam1, lam2, lam3]*/
{
TIndex	i;
#define a(i)    TensorGetVal1(A,i)
#define b(i)    TensorGetVal1(B,i)
PVector C=VectorNew(3);

C=VectorCross(A,B,C);
if (VectorNorm2(C)==0)
{
	VectorFree(C);
	return TRUE;
	}
else
{
	VectorFree(C);
	return FALSE;
	}
}

/*______________________________ End of File ________________________________*/
