#include "fd_coeffs.h"
#include "io.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void print_usage(const char *argv0)
{
  printf("Usage: %s --demo\n", argv0);
}

int main(int argc, char **argv)
{
  int i;
  int demo = 0;

  for (i = 1; i < argc; ++i) {
    if (strcmp(argv[i], "--demo") == 0) demo = 1;
  }

  if (!demo) {
    print_usage(argv[0]);
    return 2;
  }

  {
    int m = 2;
    int p = 2;
    int q = 2;
    double coeffs[5];
    int order = 0;
    int ok = fd_compute_coeffs_centered(m, p, q, coeffs, &order);
    char buf[2048];

    if (!ok) {
      fprintf(stderr, "Failed to compute coefficients\n");
      return 1;
    }

    io_ensure_dir("Numerical Methods for PDEs/ex01/output");

    sprintf(buf,
            "5-point 2nd-derivative stencil (p=q=2)\n"
            "Coefficients for (a u_{i-2} + b u_{i-1} + c u_i + d u_{i+1} + e u_{i+2}) / h^2\n\n"
            "a = %.15g\n"
            "b = %.15g\n"
            "c = %.15g\n"
            "d = %.15g\n"
            "e = %.15g\n\n"
            "Estimated order r = %d\n",
            coeffs[0], coeffs[1], coeffs[2], coeffs[3], coeffs[4], order);

    printf("%s", buf);
    io_write_text_file("Numerical Methods for PDEs/ex01/output/results.txt", buf);
  }

  return 0;
}
