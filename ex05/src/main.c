#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static double f(double u)
{
  return 0.5 * u * u;
}

static double fp(double u)
{
  return u;
}

static double phi1(double x)
{
  return 1.0 + 0.5 * sin(2.0 * M_PI * x);
}

static double phi2(double x)
{
  if (x <= 0.1) return 0.0;
  if (x < 0.3) return 1.0;
  return 0.0;
}

static int idx_wrap(int i, int N)
{
  while (i < 0) i += N;
  while (i >= N) i -= N;
  return i;
}

static double a_half(double ui, double uip1)
{
  double du = uip1 - ui;
  if (fabs(du) < 1e-12) return fp(ui);
  return (f(uip1) - f(ui)) / du;
}

static int write_csv_final(const char *path, int N, const double *u)
{
  FILE *fpout = fopen(path, "w");
  int i;
  if (!fpout) return 0;
  fprintf(fpout, "x,u\n");
  for (i = 0; i < N; ++i) {
    double x = (double)i / (double)N;
    fprintf(fpout, "%.17g,%.17g\n", x, u[i]);
  }
  fclose(fpout);
  return 1;
}

static void compute_c_coeffs(int N, const double *u, int alpha_factor, double *c_im1, double *c_ip1)
{
  int i;
  for (i = 0; i < N; ++i) {
    int ip = idx_wrap(i + 1, N);
    int im = idx_wrap(i - 1, N);

    double a_iphalf = a_half(u[i], u[ip]);
    double a_imhalf = a_half(u[im], u[i]);

    double alpha_iphalf = (double)alpha_factor * fabs(a_iphalf);
    double alpha_imhalf = (double)alpha_factor * fabs(a_imhalf);

    c_ip1[i] = 0.5 * (alpha_iphalf - a_iphalf);
    c_im1[i] = 0.5 * (alpha_imhalf + a_imhalf);
  }
}

static double compute_tau(int N, double h, const double *c_im1, const double *c_ip1)
{
  int i;
  double tau_min = 1e300;
  for (i = 0; i < N; ++i) {
    double denom = c_im1[i] + c_ip1[i];
    if (denom <= 0.0) continue;
    {
      double tau_i = h / denom;
      if (tau_i < tau_min) tau_min = tau_i;
    }
  }
  if (tau_min == 1e300) tau_min = 0.0;
  return tau_min;
}

static void step_forward_euler(int N, double h, double tau, const double *u, const double *c_im1, const double *c_ip1, double *u_new)
{
  int i;
  for (i = 0; i < N; ++i) {
    int ip = idx_wrap(i + 1, N);
    int im = idx_wrap(i - 1, N);
    double ci_ip1 = c_ip1[i];
    double ci_im1 = c_im1[i];
    double factor = tau / h;

    u_new[i] = (1.0 - factor * (ci_ip1 + ci_im1)) * u[i]
               + factor * (ci_ip1 * u[ip] + ci_im1 * u[im]);
  }
}

static int run_problem(int N, int alpha_factor, double (*phi)(double), const char *tag)
{
  int i;
  double h = 1.0 / (double)N;
  double T = 1.0;
  double t = 0.0;

  double *u = (double *)malloc((size_t)N * sizeof(double));
  double *u_new = (double *)malloc((size_t)N * sizeof(double));
  double *c_im1 = (double *)malloc((size_t)N * sizeof(double));
  double *c_ip1 = (double *)malloc((size_t)N * sizeof(double));

  if (!u || !u_new || !c_im1 || !c_ip1) {
    free(u);
    free(u_new);
    free(c_im1);
    free(c_ip1);
    return 0;
  }

  for (i = 0; i < N; ++i) {
    double x = (double)i / (double)N;
    u[i] = phi(x);
  }

  while (t < T) {
    double tau;
    compute_c_coeffs(N, u, alpha_factor, c_im1, c_ip1);
    tau = compute_tau(N, h, c_im1, c_ip1);
    if (tau <= 0.0) break;
    if (t + tau > T) tau = T - t;
    step_forward_euler(N, h, tau, u, c_im1, c_ip1, u_new);

    for (i = 0; i < N; ++i) u[i] = u_new[i];
    t += tau;
  }

  {
    char path[512];
    sprintf(path, "output/final_%s_N%d_alpha%d.csv", tag, N, alpha_factor);
    write_csv_final(path, N, u);
  }

  free(u);
  free(u_new);
  free(c_im1);
  free(c_ip1);
  return 1;
}

int main(void)
{
  int ok = 1;
  system("mkdir -p output > /dev/null 2>&1");

  /* Problem 1 */
  ok = ok && run_problem(100, 1, phi1, "phi1");
  ok = ok && run_problem(100, 2, phi1, "phi1");
  ok = ok && run_problem(1000, 1, phi1, "phi1");
  ok = ok && run_problem(1000, 2, phi1, "phi1");

  /* Problem 2 */
  ok = ok && run_problem(100, 1, phi2, "phi2");
  ok = ok && run_problem(100, 2, phi2, "phi2");
  ok = ok && run_problem(1000, 1, phi2, "phi2");
  ok = ok && run_problem(1000, 2, phi2, "phi2");

  if (!ok) {
    fprintf(stderr, "ex05 failed\n");
    return 1;
  }

  printf("ex05 finished. See output/final_*.csv and run make plot.\n");
  return 0;
}
