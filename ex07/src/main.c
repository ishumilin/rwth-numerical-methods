#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static double u_exact(double x)
{
  return sin(M_PI * x);
}

static double f_rhs(double x)
{
  return (M_PI * M_PI) * sin(M_PI * x);
}

static void build_grid(int N, double alpha, double *x)
{
  int i;
  double denom = exp(alpha) - 1.0;
  for (i = 0; i <= N; ++i) {
    double xi = exp(alpha * (double)i / (double)N) - 1.0;
    x[i] = xi / denom;
  }
  x[0] = 0.0;
  x[N] = 1.0;
}

static int tridiag_solve(int n, double *a, double *b, double *c, double *d, double *x)
{
  int i;
  if (n <= 0) return 0;
  if (b[0] == 0.0) return 0;
  c[0] /= b[0];
  d[0] /= b[0];
  for (i = 1; i < n; ++i) {
    double denom = b[i] - a[i] * c[i - 1];
    if (denom == 0.0) return 0;
    c[i] /= denom;
    d[i] = (d[i] - a[i] * d[i - 1]) / denom;
  }
  x[n - 1] = d[n - 1];
  for (i = n - 2; i >= 0; --i) x[i] = d[i] - c[i] * x[i + 1];
  return 1;
}

static double compute_L2_error(int N, const double *x, const double *uh_interior)
{
  int i;
  double err2 = 0.0;

  for (i = 1; i <= N; ++i) {
    double xl = x[i - 1];
    double xr = x[i];
    double h = xr - xl;
    double xm = 0.5 * (xl + xr);

    /* midpoint rule for integral of (uh-u)^2: need uh(xm) */
    {
      double uh_xm;
      if (i == 1) {
        /* element between node 0 and 1, u0=0, u1=uh(1) */
        double u1 = uh_interior[0];
        uh_xm = 0.5 * u1;
      } else if (i == N) {
        /* element between node N-1 and N, uN=0 */
        double uNm1 = uh_interior[N - 2];
        uh_xm = 0.5 * uNm1;
      } else {
        double ui = uh_interior[i - 1];
        double uim1 = uh_interior[i - 2];
        uh_xm = 0.5 * (uim1 + ui);
      }

      {
        double diff = uh_xm - u_exact(xm);
        err2 += h * diff * diff;
      }
    }
  }

  return sqrt(err2);
}

static int run_case(int N, double alpha, double *h_out, double *err_out)
{
  int i;
  int n = N - 1;
  double hmax = 0.0;

  double *x = (double *)malloc((size_t)(N + 1) * sizeof(double));
  double *a = (double *)malloc((size_t)n * sizeof(double));
  double *b = (double *)malloc((size_t)n * sizeof(double));
  double *c = (double *)malloc((size_t)n * sizeof(double));
  double *rhs = (double *)malloc((size_t)n * sizeof(double));
  double *uh = (double *)malloc((size_t)n * sizeof(double));
  if (!x || !a || !b || !c || !rhs || !uh) {
    free(x);
    free(a);
    free(b);
    free(c);
    free(rhs);
    free(uh);
    return 0;
  }

  build_grid(N, alpha, x);
  for (i = 1; i <= N; ++i) {
    double hi = x[i] - x[i - 1];
    if (hi > hmax) hmax = hi;
  }

  /* assemble stiffness matrix (tridiagonal) and rhs using midpoint rule */
  for (i = 1; i <= N - 1; ++i) {
    double hL = x[i] - x[i - 1];
    double hR = x[i + 1] - x[i];
    double xiL = 0.5 * (x[i - 1] + x[i]);
    double xiR = 0.5 * (x[i] + x[i + 1]);

    double diag = 1.0 / hL + 1.0 / hR;
    double offL = -1.0 / hL;
    double offR = -1.0 / hR;

    double bi = hL * 0.5 * f_rhs(xiL) + hR * 0.5 * f_rhs(xiR);

    a[i - 1] = (i == 1) ? 0.0 : offL;
    b[i - 1] = diag;
    c[i - 1] = (i == N - 1) ? 0.0 : offR;
    rhs[i - 1] = bi;
  }

  if (!tridiag_solve(n, a, b, c, rhs, uh)) {
    free(x);
    free(a);
    free(b);
    free(c);
    free(rhs);
    free(uh);
    return 0;
  }

  *h_out = hmax;
  *err_out = compute_L2_error(N, x, uh);

  free(x);
  free(a);
  free(b);
  free(c);
  free(rhs);
  free(uh);
  return 1;
}

int main(void)
{
  double alpha = 10.0;
  double h100, e100;
  double h1000, e1000;
  FILE *f;

  system("mkdir -p output > /dev/null 2>&1");

  if (!run_case(100, alpha, &h100, &e100)) {
    fprintf(stderr, "ex07 failed for N=100\n");
    return 1;
  }
  if (!run_case(1000, alpha, &h1000, &e1000)) {
    fprintf(stderr, "ex07 failed for N=1000\n");
    return 1;
  }

  f = fopen("output/errors.csv", "w");
  if (!f) return 1;
  fprintf(f, "N,h,error_L2\n");
  fprintf(f, "100,%.17g,%.17g\n", h100, e100);
  fprintf(f, "1000,%.17g,%.17g\n", h1000, e1000);
  fclose(f);

  printf("ex07 finished. See output/errors.csv and run make plot.\n");
  return 0;
}
