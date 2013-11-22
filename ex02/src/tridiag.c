#include "tridiag.h"

int tridiag_solve_thomas(int n, double *a, double *b, double *c, double *d, double *x)
{
  int i;

  if (n <= 0) return 0;
  if (b[0] == 0.0) return 0;

  c[0] = c[0] / b[0];
  d[0] = d[0] / b[0];

  for (i = 1; i < n; ++i) {
    double denom = b[i] - a[i] * c[i - 1];
    if (denom == 0.0) return 0;
    c[i] = c[i] / denom;
    d[i] = (d[i] - a[i] * d[i - 1]) / denom;
  }

  x[n - 1] = d[n - 1];
  for (i = n - 2; i >= 0; --i) {
    x[i] = d[i] - c[i] * x[i + 1];
  }

  return 1;
}
