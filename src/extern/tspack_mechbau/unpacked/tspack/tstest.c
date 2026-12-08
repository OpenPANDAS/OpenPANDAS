#include <stdio.h>
#include "tspack.h"

#define	N	10

#define	TRUE	1
#define	FALSE	0

main()
{
  integer	n = N;
  integer	nd = 2;
  real		x[N];
  real		y[N];
  integer	ncd = 1;
  integer	iendc = 0;
  logical	per = FALSE;
  logical	unifrm = FALSE;
  integer	lwk = (nd+2)*(n-1);
  real	       *wk;
  real		t[N];
  real		xp[N];
  real		yp[N];
  real		sigma[N];
  integer	ier;

  integer	iflag = 0;
  integer	ne = 1;
  real		te;
  real		vx;
  real		vy;

  float		s, ds;

  x[0] = 0.0;	y[0] = -5.0;
  x[1] = 3.0;	y[1] = -4.0;
  x[2] = 4.0;	y[2] = -3.0;
  x[3] = 5.0;	y[3] =  0.0;
  x[4] = 4.0;	y[4] =  3.0;
  x[5] = 3.0;	y[5] =  4.0;
  x[6] = 0.0;	y[6] =  5.0;
  n = 7;

/* !!! */
  sigma[0] = 10.0;
  unifrm   = TRUE;
/* !!! */

  tspsp_(&n, &nd, x, y, NULL, &ncd, &iendc, &per, &unifrm,
	 &lwk, wk, t, xp, yp, NULL, sigma, &ier);

  if (ier != 0)
    fprintf(stderr, "Fehler bei TSPSP: ier=%d\n", ier);

  ds = t[n-1] / 20.0;
  for (s=0.0 ; s<=t[n-1]+ds/2.0 ; s+=ds)
  {
    if (s >= t[n-1])
      s = t[n-1];

    te = s;
    tsval2_(&n, t, x, y, xp, yp, sigma, &iflag, &ne, &te, &vx, &vy, &ier);

    if (ier != 0)
      fprintf(stderr, "Fehler bei TSVAL2: ier=%d\n", ier);

    printf("%f %f %f\n", te, vx, vy);
  }
}
