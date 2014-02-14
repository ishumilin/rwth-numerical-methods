#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static double u_exact(double x, double eps)
{
  double denom = 1.0 - exp(1.0 / eps);
  return x + (exp(x / eps) - 1.0) / denom;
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

static double compute_L2_error(int N, double h, const double *uh_interior, double eps)
{
  int e;
  double err2 = 0.0;

  for (e = 1; e <= N; ++e) {
    double xl = (double)(e - 1) * h;
    double xr = (double)e * h;
    double xm = 0.5 * (xl + xr);

    /* uh(xm) */
    double uh_xm;
    if (e == 1) {
      uh_xm = 0.5 * uh_interior[0];
    } else if (e == N) {
      uh_xm = 0.5 * uh_interior[N - 2];
    } else {
      uh_xm = 0.5 * (uh_interior[e - 2] + uh_interior[e - 1]);
    }

    {
      double diff = uh_xm - u_exact(xm, eps);
      err2 += h * diff * diff;
    }
  }

  return sqrt(err2);
}

static int write_solution_csv(const char *path, int N, double h, const double *uh_interior, double eps)
{
  int i;
  FILE *f = fopen(path, "w");
  if (!f) return 0;
  fprintf(f, "x,u_num,u_exact\n");
  for (i = 0; i <= N; ++i) {
    double x = (double)i * h;
    double u_num;
    if (i == 0 || i == N) {
      u_num = 0.0;
    } else {
      u_num = uh_interior[i - 1];
    }
    fprintf(f, "%.17g,%.17g,%.17g\n", x, u_num, u_exact(x, eps));
  }
  fclose(f);
  return 1;
}

static int solve_cd(int N, double eps, int streamline, double cprime, double *err_out, double *h_out, double *uh_out)
{
  int i;
  int n = N - 1;
  double h = 1.0 / (double)N;
  double delta = 0.0;

  if (streamline) {
    delta = 0.5 * cprime * h;
  }

  /* Allocate tridiagonal system for interior dofs */
  double *a = (double *)malloc((size_t)n * sizeof(double));
  double *b = (double *)malloc((size_t)n * sizeof(double));
  double *c = (double *)malloc((size_t)n * sizeof(double));
  double *rhs = (double *)malloc((size_t)n * sizeof(double));
  double *uh = (double *)malloc((size_t)n * sizeof(double));
  if (!a || !b || !c || !rhs || !uh) {
    free(a);
    free(b);
    free(c);
    free(rhs);
    free(uh);
    return 0;
  }

  /* Assemble matrix for bilinear form:
   *   eps * ∫ u' v' + ∫ u' v
   * plus streamline diffusion term (for Pe=5 only): delta * ∫ u' v'
   * and RHS: ∫ 1 * v
   * with midpoint rule on each element.
   */
  for (i = 1; i <= N - 1; ++i) {
    /* local contributions on left and right elements */
    double diag = 0.0;
    double offL = 0.0;
    double offR = 0.0;
    double bi = 0.0;

    /* element [x_{i-1}, x_i] */
    {
      double xl = (double)(i - 1) * h;
      double xr = (double)i * h;
      double xm = 0.5 * (xl + xr);

      /* derivatives of basis: phi_i' on left elem = 1/h, phi_{i-1}' = -1/h */
      double dphi_i = 1.0 / h;
      double dphi_im1 = -1.0 / h;

      /* diffusion-like term coefficient */
      double kappa = eps + delta;

      /* ∫ kappa u' v' dx: kappa * (dphi_i*dphi_i)*h */
      diag += kappa * dphi_i * dphi_i * h;
      offL += kappa * dphi_i * dphi_im1 * h;

      /* convection term ∫ u' v dx with v=phi_i on left elem: phi_i(xm)=0.5 */
      diag += dphi_i * 0.5 * h;
      offL += dphi_im1 * 0.5 * h;

      /* RHS ∫ 1*phi_i dx ~ h*phi_i(xm) */
      bi += h * 0.5;

      (void)xm;
    }

    /* element [x_i, x_{i+1}] */
    {
      double xl = (double)i * h;
      double xr = (double)(i + 1) * h;
      double xm = 0.5 * (xl + xr);

      /* on right elem, phi_i' = -1/h, phi_{i+1}' = 1/h */
      double dphi_i = -1.0 / h;
      double dphi_ip1 = 1.0 / h;
      double kappa = eps + delta;

      diag += kappa * dphi_i * dphi_i * h;
      offR += kappa * dphi_i * dphi_ip1 * h;

      /* convection term with v=phi_i on right elem: phi_i(xm)=0.5 */
      diag += dphi_i * 0.5 * h;
      offR += dphi_ip1 * 0.5 * h;

      bi += h * 0.5;

      (void)xm;
    }

    a[i - 1] = (i == 1) ? 0.0 : offL;
    b[i - 1] = diag;
    c[i - 1] = (i == N - 1) ? 0.0 : offR;
    rhs[i - 1] = bi;
  }

  if (!tridiag_solve(n, a, b, c, rhs, uh)) {
    free(a);
    free(b);
    free(c);
    free(rhs);
    free(uh);
    return 0;
  }

  *h_out = h;
  *err_out = compute_L2_error(N, h, uh, eps);
  if (uh_out) {
    for (i = 0; i < n; ++i) uh_out[i] = uh[i];
  }

  free(a);
  free(b);
  free(c);
  free(rhs);
  free(uh);
  return 1;
}

int main(void)
{
  double eps = 0.01;
  double Pes[5] = {5.0, 1.0, 0.1, 0.01, 0.001};
  int i;
  FILE *f;

  system("mkdir -p output > /dev/null 2>&1");

  f = fopen("output/errors.csv", "w");
  if (!f) return 1;
  fprintf(f, "Pe,N,h,error_L2\n");

  for (i = 0; i < 5; ++i) {
    double Pe = Pes[i];
    /* Peclet number for 1D: Pe = h/(2*eps) -> h = 2*eps*Pe */
    double h_target = 2.0 * eps * Pe;
    int N = (int)(1.0 / h_target + 0.5);
    if (N < 2) N = 2;
    {
      double err, h;
      if (!solve_cd(N, eps, 0, 0.0, &err, &h, NULL)) {
        fclose(f);
        return 1;
      }
      fprintf(f, "%.17g,%d,%.17g,%.17g\n", Pe, N, h, err);
    }
  }

  fclose(f);

  /* Pe=5 comparison */
  {
    double Pe = 5.0;
    double h_target = 2.0 * eps * Pe;
    int N = (int)(1.0 / h_target + 0.5);
    int n = N - 1;
    double err_std, h_std;
    double err_sd, h_sd;
    double *uh_std = (double *)malloc((size_t)n * sizeof(double));
    double *uh_sd = (double *)malloc((size_t)n * sizeof(double));
    if (!uh_std || !uh_sd) {
      free(uh_std);
      free(uh_sd);
      return 1;
    }
    if (!solve_cd(N, eps, 0, 0.0, &err_std, &h_std, uh_std)) {
      free(uh_std);
      free(uh_sd);
      return 1;
    }
    if (!solve_cd(N, eps, 1, 1.0, &err_sd, &h_sd, uh_sd)) {
      free(uh_std);
      free(uh_sd);
      return 1;
    }
    write_solution_csv("output/solution_Pe5_standard.csv", N, h_std, uh_std, eps);
    write_solution_csv("output/solution_Pe5_streamline.csv", N, h_sd, uh_sd, eps);
    free(uh_std);
    free(uh_sd);
    (void)Pe;
  }

  printf("ex08 finished. See output/errors.csv and run make plot.\n");
  return 0;
}
