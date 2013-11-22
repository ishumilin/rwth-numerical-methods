#ifndef IO_H
#define IO_H

int io_ensure_dir(const char *path);
int io_write_text_file(const char *path, const char *text);
int io_write_csv3(const char *path, int n, const double *x, const double *y1, const double *y2);

#endif
