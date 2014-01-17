#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static const double GAMMA_GAS = 1.4;

typedef struct {
  double rho;
  double rhou;
  double E;
} Conserved;

static Conserved cons_add(Conserved a, Conserved b)
{
  Conserved r;
  r.rho = a.rho + b.rho;
  r.rhou = a.rhou + b.rhou;
  r.E = a.E + b.E;
  return r;
}

static Conserved cons_sub(Conserved a, Conserved b)
{
  Conserved r;
  r.rho = a.rho - b.rho;
  r.rhou = a.rhou - b.rhou;
  r.E = a.E - b.E;
  return r;
}

static Conserved cons_scale(double s, Conserved a)
{
  Conserved r;
  r.rho = s * a.rho;
  r.rhou = s * a.rhou;
  r.E = s * a.E;
  return r;
}

static double pressure_from_cons(Conserved w)
{
  double rho = w.rho;
  double u = w.rhou / rho;
  return (GAMMA_GAS - 1.0) * (w.E - 0.5 * rho * u * u);
}

static double sound_speed(Conserved w)
{
  double p = pressure_from_cons(w);
  return sqrt(GAMMA_GAS * p / w.rho);
}

static Conserved flux_f(Conserved w)
{
  double rho = w.rho;
  double u = w.rhou / rho;
  double p = pressure_from_cons(w);
  Conserved f;
  f.rho = w.rhou;
  f.rhou = rho * u * u + p;
  f.E = u * (w.E + p);
  return f;
}

static Conserved roe_absA_times_dW(Conserved WL, Conserved WR)
{
  /* Implement |A_Roe| (WR-WL) using R|Lambda|R^{-1}.
   * Based on sheet formulas (R, R^{-1}).
   */
  double rhoL = WL.rho;
  double uL = WL.rhou / rhoL;
  double pL = pressure_from_cons(WL);
  double hL = (WL.E + pL) / rhoL;

  double rhoR = WR.rho;
  double uR = WR.rhou / rhoR;
  double pR = pressure_from_cons(WR);
  double hR = (WR.E + pR) / rhoR;

  double sqL = sqrt(rhoL);
  double sqR = sqrt(rhoR);
  double denom = sqL + sqR;
  double uhat = (sqL * uL + sqR * uR) / denom;
  double hhat = (sqL * hL + sqR * hR) / denom;

  double chat = sqrt((GAMMA_GAS - 1.0) * (hhat - 0.5 * uhat * uhat));
  double Gamma = (GAMMA_GAS - 1.0) / (chat * chat);

  double lam1 = uhat - chat;
  double lam2 = uhat;
  double lam3 = uhat + chat;

  /* entropy fix */
  {
    double A = chat; /* A_lambda = 1 */
    double lams[3];
    lams[0] = lam1;
    lams[1] = lam2;
    lams[2] = lam3;
    {
      int i;
      for (i = 0; i < 3; ++i) {
        double x = lams[i];
        if (fabs(x) < A) {
          double val = 0.5 * (A + (x * x) / A);
          lams[i] = (x >= 0.0) ? val : -val;
        }
      }
    }
    lam1 = lams[0];
    lam2 = lams[1];
    lam3 = lams[2];
  }

  /* Build R^{-1} * dW */
  Conserved dW = cons_sub(WR, WL);

  /* R^{-1} as in sheet */
  {
    double inv2 = 0.5;
    double invc = 1.0 / chat;
    double halfGamma = 0.5 * Gamma;

    double r11 = inv2 * (1.0 + Gamma * (uhat * uhat - hhat) + uhat * invc);
    double r12 = -inv2 * (Gamma * uhat + invc);
    double r13 = halfGamma;

    double r21 = -Gamma * (uhat * uhat - hhat);
    double r22 = Gamma * uhat;
    double r23 = -Gamma;

    double r31 = inv2 * (1.0 + Gamma * (uhat * uhat - hhat) - uhat * invc);
    double r32 = -inv2 * (Gamma * uhat - invc);
    double r33 = halfGamma;

    double a1 = r11 * dW.rho + r12 * dW.rhou + r13 * dW.E;
    double a2 = r21 * dW.rho + r22 * dW.rhou + r23 * dW.E;
    double a3 = r31 * dW.rho + r32 * dW.rhou + r33 * dW.E;

    /* |Lambda| * (R^{-1} dW) */
    a1 = fabs(lam1) * a1;
    a2 = fabs(lam2) * a2;
    a3 = fabs(lam3) * a3;

    /* R * ... */
    {
      Conserved y;
      y.rho = a1 + a2 + a3;
      y.rhou = (uhat - chat) * a1 + uhat * a2 + (uhat + chat) * a3;
      y.E = (hhat - uhat * chat) * a1 + 0.5 * uhat * uhat * a2 + (hhat + uhat * chat) * a3;
      return y;
    }
  }
}

static Conserved flux_llf(Conserved WL, Conserved WR, double C)
{
  Conserved FL = flux_f(WL);
  Conserved FR = flux_f(WR);
  double uL = WL.rhou / WL.rho;
  double uR = WR.rhou / WR.rho;
  double cL = sound_speed(WL);
  double cR = sound_speed(WR);
  double alpha = C * fmax(fabs(uL) + cL, fabs(uR) + cR);
  return cons_sub(cons_scale(0.5, cons_add(FL, FR)), cons_scale(0.5 * alpha, cons_sub(WR, WL)));
}

static Conserved flux_roe(Conserved WL, Conserved WR, double Croe)
{
  Conserved FL = flux_f(WL);
  Conserved FR = flux_f(WR);
  Conserved diff = roe_absA_times_dW(WL, WR);
  return cons_sub(cons_scale(0.5, cons_add(FL, FR)), cons_scale(0.5 * Croe, diff));
}

static void init_shocktube(int N, Conserved *w)
{
  int i;
  for (i = 0; i < N; ++i) {
    double x = ((double)i + 0.5) / (double)N;
    if (x < 0.5) {
      w[i].rho = 1.0;
      w[i].rhou = 0.0;
      w[i].E = 2.5;
    } else {
      w[i].rho = 0.125;
      w[i].rhou = 0.0;
      w[i].E = 0.25;
    }
  }
}

static void write_csv(const char *path, int N, const Conserved *w)
{
  int i;
  FILE *f = fopen(path, "w");
  if (!f) return;
  fprintf(f, "x,rho,u,p\n");
  for (i = 0; i < N; ++i) {
    double x = ((double)i + 0.5) / (double)N;
    double rho = w[i].rho;
    double u = w[i].rhou / rho;
    double p = pressure_from_cons(w[i]);
    fprintf(f, "%.17g,%.17g,%.17g,%.17g\n", x, rho, u, p);
  }
  fclose(f);
}

static int run_case(int N, const char *flux_name)
{
  double dx = 1.0 / (double)N;
  double t = 0.0;
  double T = 0.2;
  double CFL = 0.5;
  double C = 1.0;
  double Croe = 1.0;

  Conserved *w = (Conserved *)malloc((size_t)N * sizeof(Conserved));
  Conserved *w_new = (Conserved *)malloc((size_t)N * sizeof(Conserved));
  Conserved *F = (Conserved *)malloc((size_t)(N + 1) * sizeof(Conserved));
  if (!w || !w_new || !F) {
    free(w);
    free(w_new);
    free(F);
    return 0;
  }

  init_shocktube(N, w);

  while (t < T) {
    int i;
    double lam_max = 0.0;
    double dt;

    for (i = 0; i < N; ++i) {
      double u = w[i].rhou / w[i].rho;
      double c = sound_speed(w[i]);
      double val = fabs(u) + c;
      if (val > lam_max) lam_max = val;
    }
    dt = CFL * dx / lam_max;
    if (t + dt > T) dt = T - t;

    /* boundary fluxes: freeze to constant initial values (use f(w(0))) */
    {
      Conserved WL, WR;
      if (0.5 / (double)N < 0.5) {
        WL.rho = 1.0;
        WL.rhou = 0.0;
        WL.E = 2.5;
      } else {
        WL.rho = 0.125;
        WL.rhou = 0.0;
        WL.E = 0.25;
      }
      WR = WL;
      (void)WR;
      F[0] = flux_f(WL);
      F[N] = flux_f(WL);
    }

    for (i = 0; i < N - 1; ++i) {
      Conserved WL = w[i];
      Conserved WR = w[i + 1];
      if (flux_name[0] == 'l') {
        F[i + 1] = flux_llf(WL, WR, C);
      } else {
        F[i + 1] = flux_roe(WL, WR, Croe);
      }
    }

    for (i = 0; i < N; ++i) {
      Conserved dF = cons_sub(F[i + 1], F[i]);
      w_new[i] = cons_sub(w[i], cons_scale(dt / dx, dF));
    }

    for (i = 0; i < N; ++i) w[i] = w_new[i];
    t += dt;
  }

  {
    char path[256];
    sprintf(path, "output/final_%s_N%d.csv", flux_name, N);
    write_csv(path, N, w);
  }

  free(w);
  free(w_new);
  free(F);
  return 1;
}

int main(void)
{
  int ok = 1;
  system("mkdir -p output > /dev/null 2>&1");

  ok = ok && run_case(100, "llf");
  ok = ok && run_case(1000, "llf");
  ok = ok && run_case(100, "roe");
  ok = ok && run_case(1000, "roe");

  if (!ok) {
    fprintf(stderr, "ex06 failed\n");
    return 1;
  }

  printf("ex06 finished. See output/final_*.csv and run make plot.\n");
  return 0;
}
