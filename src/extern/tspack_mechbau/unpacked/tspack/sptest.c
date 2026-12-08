#include <stdio.h>
#include "splines.h"

main()
{
  PSpline	s;
  real		t, dt, x, y;

  s = SplineNew(7);

  s->x[0] = 0.0;	s->y[0] = -5.0;
  s->x[1] = 3.0;	s->y[1] = -4.0;
  s->x[2] = 4.0;	s->y[2] = -3.0;
  s->x[3] = 5.0;	s->y[3] =  0.0;
  s->x[4] = 4.0;	s->y[4] =  3.0;
  s->x[5] = 3.0;	s->y[5] =  4.0;
  s->x[6] = 0.0;	s->y[6] =  5.0;

/* !!! */
  s->sigma[0] = 1.0;
  s->unifrm   = TRUE;
/* !!! */

  SplineCalc(s);

  dt = 0.05;
  for (t=0.0 ; t<=1.0+dt/2.0 ; t+=dt)
  {
    if (t >= 1.0)
      t = 1.0;

    if (SplineEval(s, 0, 1, &t, &x, &y))
      printf("%f %f %f\n", t, x, y);
  }

  x =  2.0;
  y =  4.0;
  if (SplineProject(s, &x, &y, &t))
    printf("Projektion: %f %f %f\n", t, x, y);
}
