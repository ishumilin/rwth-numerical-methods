#include "dense_linalg.h"

#include <math.h>
#include <stddef.h>

static void swap_rows(int n, double *A, double *b, int r1, int r2)
{
  int j;
  double tmp;
  if (r1 == r2) return;
  for (j = 0; j < n; ++j) {
    tmp = A[r1 * n + j];
    A[r1 * n + j] = A[r2 * n + j];
    A[r2 * n + j] = tmp;
  }
  tmp = b[r1];
  b[r1] = b[r2];
  b[r2] = tmp;
}

int solve_linear_system_gauss(int n, double *A, double *b, double *x)
{
  int i, j, k;

  for (k = 0; k < n; ++k) {
    int piv = k;
    double maxv = fabs(A[k * n + k]);

    for (i = k + 1; i < n; ++i) {
      double v = fabs(A[i * n + k]);
      if (v > maxv) {
        maxv = v;
        piv = i;
      }
    }

    if (maxv == 0.0) return 0;
    swap_rows(n, A, b, k, piv);

    for (i = k + 1; i < n; ++i) {
      double factor = A[i * n + k] / A[k * n + k];
      A[i * n + k] = 0.0;
      for (j = k + 1; j < n; ++j) {
        A[i * n + j] -= factor * A[k * n + j];
      }
      b[i] -= factor * b[k];
    }
  }

  for (i = n - 1; i >= 0; --i) {
    double sum = b[i];
    for (j = i + 1; j < n; ++j) {
      sum -= A[i * n + j] * x[j];
    }
    if (A[i * n + i] == 0.0) return 0;
    x[i] = sum / A[i * n + i];
  }

  return 1;
}
