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
