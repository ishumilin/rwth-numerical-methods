#ifndef IO_H
#define IO_H

int io_ensure_dir(const char *path);
int io_write_text_file(const char *path, const char *text);

#endif
