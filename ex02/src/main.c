#include "io.h"
#include "tridiag.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static double exact_u(double x, double t)
{
  return sin(M_PI * x) * exp(-M_PI * M_PI * t);
}

static int run_case(int N, double T, double *err_out)
{
  int i;
  int n_steps;
  double h = 1.0 / (double)N;
  double tau = h;
  double lambda = tau / (h * h);

  int n_unknowns = N - 1;

  double *u = (double *)malloc((size_t)(N + 1) * sizeof(double));
  double *u_new = (double *)malloc((size_t)(N + 1) * sizeof(double));

  double *a = (double *)malloc((size_t)n_unknowns * sizeof(double));
  double *b = (double *)malloc((size_t)n_unknowns * sizeof(double));
  double *c = (double *)malloc((size_t)n_unknowns * sizeof(double));
  double *d = (double *)malloc((size_t)n_unknowns * sizeof(double));
  double *x = (double *)malloc((size_t)n_unknowns * sizeof(double));

  if (!u || !u_new || !a || !b || !c || !d || !x) {
    free(u);
    free(u_new);
    free(a);
    free(b);
    free(c);
    free(d);
    free(x);
    return 0;
  }

  for (i = 0; i <= N; ++i) {
    double xx = (double)i * h;
    u[i] = sin(M_PI * xx);
  }
  u[0] = 0.0;
  u[N] = 0.0;

  n_steps = (int)(T / tau + 0.5);

  for (i = 0; i < n_unknowns; ++i) {
    a[i] = -0.5 * lambda;
    b[i] = 1.0 + lambda;
    c[i] = -0.5 * lambda;
  }
  a[0] = 0.0;
  c[n_unknowns - 1] = 0.0;

  {
    int n;
    for (n = 0; n < n_steps; ++n) {
      int k;
      for (k = 1; k <= N - 1; ++k) {
        double rhs = u[k]
                     + 0.5 * lambda * (u[k - 1] - 2.0 * u[k] + u[k + 1]);
        d[k - 1] = rhs;
      }

      {
        double *a_work = (double *)malloc((size_t)n_unknowns * sizeof(double));
        double *b_work = (double *)malloc((size_t)n_unknowns * sizeof(double));
        double *c_work = (double *)malloc((size_t)n_unknowns * sizeof(double));
        double *d_work = (double *)malloc((size_t)n_unknowns * sizeof(double));
        if (!a_work || !b_work || !c_work || !d_work) {
          free(a_work);
          free(b_work);
          free(c_work);
          free(d_work);
          free(u);
          free(u_new);
          free(a);
          free(b);
          free(c);
          free(d);
          free(x);
          return 0;
        }
        for (k = 0; k < n_unknowns; ++k) {
          a_work[k] = a[k];
          b_work[k] = b[k];
          c_work[k] = c[k];
          d_work[k] = d[k];
        }
        if (!tridiag_solve_thomas(n_unknowns, a_work, b_work, c_work, d_work, x)) {
          free(a_work);
          free(b_work);
          free(c_work);
          free(d_work);
          free(u);
          free(u_new);
          free(a);
          free(b);
          free(c);
          free(d);
          free(x);
          return 0;
        }
        free(a_work);
        free(b_work);
        free(c_work);
        free(d_work);
      }

      u_new[0] = 0.0;
      u_new[N] = 0.0;
      for (k = 1; k <= N - 1; ++k) {
        u_new[k] = x[k - 1];
      }

      for (k = 0; k <= N; ++k) u[k] = u_new[k];
    }
  }

  {
    double max_err = 0.0;
    for (i = 0; i <= N; ++i) {
      double xx = (double)i * h;
      double ue = exact_u(xx, T);
      double e = fabs(u[i] - ue);
      if (e > max_err) max_err = e;
    }
    *err_out = max_err;
  }

  {
    char csv_path[512];
    double *xx = (double *)malloc((size_t)(N + 1) * sizeof(double));
    double *ue = (double *)malloc((size_t)(N + 1) * sizeof(double));
    if (xx && ue) {
      for (i = 0; i <= N; ++i) {
        double xxi = (double)i * h;
        xx[i] = xxi;
        ue[i] = exact_u(xxi, T);
      }
      sprintf(csv_path, "output/solution_N%d.csv", N);
      io_write_csv3(csv_path, N + 1, xx, u, ue);
    }
    free(xx);
    free(ue);
  }

  free(u);
  free(u_new);
  free(a);
  free(b);
  free(c);
  free(d);
  free(x);

  return 1;
}

int main(void)
{
  double err20 = 0.0;
  double err200 = 0.0;
  char buf[1024];

  io_ensure_dir("Numerical Methods for PDEs/ex02/output");

  if (!run_case(20, 0.2, &err20)) {
    fprintf(stderr, "Failed to run N=20\n");
    return 1;
  }
  if (!run_case(200, 0.2, &err200)) {
    fprintf(stderr, "Failed to run N=200\n");
    return 1;
  }

  sprintf(buf,
          "Crank-Nicolson heat equation, T=0.2, tau=h=1/N\n"
          "Error (N=20):  %.10g\n"
          "Error (N=200): %.10g\n",
          err20, err200);

  printf("%s", buf);
  io_write_text_file("output/results.txt", buf);

  return 0;
}
