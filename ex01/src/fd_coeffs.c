#include "fd_coeffs.h"

#include "dense_linalg.h"

#include <math.h>
#include <stdlib.h>

static double factorial_int(int n)
{
  int i;
  double f = 1.0;
  for (i = 2; i <= n; ++i) f *= (double)i;
  return f;
}

int fd_compute_coeffs_centered(int m, int p, int q, double *coeffs_out, int *order_out)
{
  int k;
  int n_points = p + q + 1;
  int n_eq = n_points;

  if (m < 0) return 0;
  if (n_points <= m) return 0;

  {
    double *A = (double *)calloc((size_t)n_eq * (size_t)n_eq, sizeof(double));
    double *b = (double *)calloc((size_t)n_eq, sizeof(double));
    double *x = (double *)calloc((size_t)n_eq, sizeof(double));

    if (!A || !b || !x) {
      free(A);
      free(b);
      free(x);
      return 0;
    }

    for (k = -p; k <= q; ++k) {
      int col = k + p;
      int j;
      double powk = 1.0;
      for (j = 0; j < n_eq; ++j) {
        A[j * n_eq + col] = powk;
        powk *= (double)k;
      }
    }

    for (k = 0; k < n_eq; ++k) b[k] = 0.0;
    if (m < n_eq) b[m] = factorial_int(m);

    if (!solve_linear_system_gauss(n_eq, A, b, x)) {
      free(A);
      free(b);
      free(x);
      return 0;
    }

    for (k = 0; k < n_eq; ++k) coeffs_out[k] = x[k];

    if (order_out) {
      int j;
      int r = 0;
      for (j = m + 1; j < 50; ++j) {
        double moment = 0.0;
        int kk;
        for (kk = -p; kk <= q; ++kk) {
          int idx = kk + p;
          moment += coeffs_out[idx] * pow((double)kk, (double)j);
        }
        if (fabs(moment) > 1e-10) {
          r = j - m;
          break;
        }
      }
      *order_out = r;
    }

    free(A);
    free(b);
    free(x);
  }

  return 1;
}
