#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static double phi_sine(double x)
{
  return sin(2.0 * M_PI * x);
}

static double phi_step(double x)
{
  if (x < 0.5) return 1.0;
  return 0.0;
}

static double exact_shift(double (*phi)(double), double x, double t, double a)
{
  double y = x - a * t;
  /* periodic wrap into [0,1) */
  y = y - floor(y);
  return phi(y);
}

static int idx_wrap(int i, int N)
{
  while (i < 0) i += N;
  while (i >= N) i -= N;
  return i;
}

static void step_scheme(int N, double a, double nu, double s, double *u)
{
  int i;
  double *u_new = (double *)malloc((size_t)N * sizeof(double));
  if (!u_new) return;

  for (i = 0; i < N; ++i) {
    int ip = idx_wrap(i + 1, N);
    int im = idx_wrap(i - 1, N);
    u_new[i] = u[i]
               - (nu / 2.0) * (u[ip] - u[im])
               + (s / 2.0) * (u[ip] - 2.0 * u[i] + u[im]);
  }

  for (i = 0; i < N; ++i) u[i] = u_new[i];
  free(u_new);
}

static double err_l2_discrete(int N, const double *u_num, const double *u_ex)
{
  int i;
  double sum = 0.0;
  for (i = 0; i < N; ++i) {
    double d = u_num[i] - u_ex[i];
    sum += d * d;
  }
  return sqrt(sum / (double)N);
}

static int write_csv_test2(const char *path, int N, const double *u, const double *u_ex)
{
  FILE *f = fopen(path, "w");
  int i;
  if (!f) return 0;
  fprintf(f, "x,u_num,u_exact\n");
  for (i = 0; i < N; ++i) {
    double x = (double)i / (double)N;
    fprintf(f, "%.17g,%.17g,%.17g\n", x, u[i], u_ex[i]);
  }
  fclose(f);
  return 1;
}

int main(void)
{
  double a = 1.0;
  double nu = 0.9;

  /* Test 1 */
  {
    int Ns[3] = {10, 100, 1000};
    int k;
    FILE *f = fopen("output/test1_errors.csv", "w");
    if (!f) {
      fprintf(stderr, "Cannot open output/test1_errors.csv\n");
      return 1;
    }
    fprintf(f, "N,err_LF,err_LW\n");

    for (k = 0; k < 3; ++k) {
      int N = Ns[k];
      double h = 1.0 / (double)N;
      double tau = nu * h / a;
      int M = (int)((double)N / nu);
      double T = (double)M * tau;

      double *u_lf = (double *)malloc((size_t)N * sizeof(double));
      double *u_lw = (double *)malloc((size_t)N * sizeof(double));
      double *u_ex = (double *)malloc((size_t)N * sizeof(double));
      int n;
      if (!u_lf || !u_lw || !u_ex) {
        free(u_lf);
        free(u_lw);
        free(u_ex);
        fclose(f);
        return 1;
      }

      for (n = 0; n < N; ++n) {
        double x = (double)n / (double)N;
        u_lf[n] = phi_sine(x);
        u_lw[n] = u_lf[n];
      }

      for (n = 0; n < M; ++n) {
        step_scheme(N, a, nu, 1.0, u_lf);      /* LF: s=1 */
        step_scheme(N, a, nu, nu * nu, u_lw); /* LW: s=nu^2 */
      }

      for (n = 0; n < N; ++n) {
        double x = (double)n / (double)N;
        u_ex[n] = exact_shift(phi_sine, x, T, a);
      }

      fprintf(f, "%d,%.17g,%.17g\n", N, err_l2_discrete(N, u_lf, u_ex), err_l2_discrete(N, u_lw, u_ex));

      free(u_lf);
      free(u_lw);
      free(u_ex);
    }

    fclose(f);
  }

  /* Test 2: discontinuous step, N=1000 */
  {
    int N = 1000;
    double h = 1.0 / (double)N;
    double tau = nu * h / a;
    int M = (int)((double)N / nu);
    double T = (double)M * tau;
    int n;

    double *u_lf = (double *)malloc((size_t)N * sizeof(double));
    double *u_lw = (double *)malloc((size_t)N * sizeof(double));
    double *u_ex = (double *)malloc((size_t)N * sizeof(double));
    if (!u_lf || !u_lw || !u_ex) {
      free(u_lf);
      free(u_lw);
      free(u_ex);
      return 1;
    }

    for (n = 0; n < N; ++n) {
      double x = (double)n / (double)N;
      u_lf[n] = phi_step(x);
      u_lw[n] = u_lf[n];
    }

    for (n = 0; n < M; ++n) {
      step_scheme(N, a, nu, 1.0, u_lf);
      step_scheme(N, a, nu, nu * nu, u_lw);
    }

    for (n = 0; n < N; ++n) {
      double x = (double)n / (double)N;
      u_ex[n] = exact_shift(phi_step, x, T, a);
    }

    write_csv_test2("output/test2_step_LF.csv", N, u_lf, u_ex);
    write_csv_test2("output/test2_step_LW.csv", N, u_lw, u_ex);

    free(u_lf);
    free(u_lw);
    free(u_ex);
  }

  printf("ex04 finished. See output/*.csv and run make plot.\n");
  return 0;
}
