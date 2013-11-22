#ifndef TRIDIAG_H
#define TRIDIAG_H

/* Solve tridiagonal system:
 *   a[i] x[i-1] + b[i] x[i] + c[i] x[i+1] = d[i]
 * for i=0..n-1, where a[0] and c[n-1] are ignored.
 *
 * This overwrites c and d.
 */
int tridiag_solve_thomas(int n, double *a, double *b, double *c, double *d, double *x);

#endif
