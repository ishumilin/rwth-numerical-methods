#include "io.h"

#include <stdio.h>
#include <sys/stat.h>

int io_ensure_dir(const char *path)
{
  (void)mkdir(path, 0755);
  return 1;
}

int io_write_text_file(const char *path, const char *text)
{
  FILE *f = fopen(path, "w");
  if (!f) return 0;
  fputs(text, f);
  fclose(f);
  return 1;
}

int io_write_csv3(const char *path, int n, const double *x, const double *y1, const double *y2)
{
  int i;
  FILE *f = fopen(path, "w");
  if (!f) return 0;
  fprintf(f, "x,y_num,y_exact\n");
  for (i = 0; i < n; ++i) {
    fprintf(f, "%.17g,%.17g,%.17g\n", x[i], y1[i], y2[i]);
  }
  fclose(f);
  return 1;
}
