/* Gibbs sampler for polling place tables with fixed margins.
 *
 * Each booth has a table of counts y[k, p] (SA1 k, party p) whose rows are
 * independent multinomials with probabilities theta[k, ], conditioned on the
 * observed column totals. The conditional distribution is
 *
 *     P(y) proportional to  prod_{k,p} theta[k,p]^y[k,p] / y[k,p]!
 *
 * on the set of non-negative integer tables with the given margins.
 *
 * One update picks two rows and two columns and redraws the 2 x 2 subtable from
 * its exact conditional given its own margins (Fisher's noncentral hypergeometric),
 * which leaves every row and column total unchanged. A "sweep" is rows x columns
 * such updates for a booth.
 *
 * y        integer N x P matrix, cells stacked booth by booth
 * logtheta double  N x P matrix of log cell probabilities
 * start    integer vector of length J + 1: 0-based row offsets of each booth
 * nsweep   number of sweeps
 *
 * Build: R CMD SHLIB table_swap.c
 */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

SEXP table_swap_sweeps(SEXP y_, SEXP lt_, SEXP start_, SEXP nsweep_) {
  int N = nrows(y_), P = ncols(y_);
  int J = length(start_) - 1;
  int nsweep = asInteger(nsweep_);
  if (nrows(lt_) != N || ncols(lt_) != P) error("y and logtheta differ in shape");

  SEXP out = PROTECT(duplicate(y_));
  int *y = INTEGER(out);
  double *lt = REAL(lt_);
  int *start = INTEGER(start_);

  /* the support of a 2 x 2 update cannot exceed the largest booth total */
  long maxn = 0;
  for (int j = 0; j < J; j++) {
    long tot = 0;
    for (int r = start[j]; r < start[j + 1]; r++)
      for (int p = 0; p < P; p++) tot += y[r + (long) N * p];
    if (tot > maxn) maxn = tot;
  }
  double *w = (double *) R_alloc(maxn + 2, sizeof(double));

  GetRNGstate();
  for (int j = 0; j < J; j++) {
    int s = start[j], R = start[j + 1] - s;
    if (R < 2 || P < 2) continue;
    long nit = (long) nsweep * R * P;
    for (long it = 0; it < nit; it++) {
      int r1 = (int) (unif_rand() * R);       if (r1 >= R) r1 = R - 1;
      int r2 = (int) (unif_rand() * (R - 1)); if (r2 >= R - 1) r2 = R - 2;
      if (r2 >= r1) r2++;
      int p1 = (int) (unif_rand() * P);       if (p1 >= P) p1 = P - 1;
      int p2 = (int) (unif_rand() * (P - 1)); if (p2 >= P - 1) p2 = P - 2;
      if (p2 >= p1) p2++;

      long i11 = s + r1 + (long) N * p1, i12 = s + r1 + (long) N * p2;
      long i21 = s + r2 + (long) N * p1, i22 = s + r2 + (long) N * p2;
      int a = y[i11], b = y[i12], c = y[i21], e = y[i22];

      /* move d: (a + d, b - d; c - d, e + d) */
      int lo = -(a < e ? a : e), hi = (b < c ? b : c);
      if (hi == lo) continue;
      double lpsi = lt[i11] + lt[i22] - lt[i12] - lt[i21];

      int n = hi - lo + 1;
      double maxw = 0.0;
      w[0] = 0.0;
      for (int i = 0; i < n - 1; i++) {
        int d = lo + i;
        w[i + 1] = w[i] + log((double) (b - d)) + log((double) (c - d))
                 - log((double) (a + d + 1)) - log((double) (e + d + 1)) + lpsi;
        if (w[i + 1] > maxw) maxw = w[i + 1];
      }
      double tot = 0.0;
      for (int i = 0; i < n; i++) { w[i] = exp(w[i] - maxw); tot += w[i]; }
      double u = unif_rand() * tot, acc = 0.0;
      int i = 0;
      for (; i < n; i++) { acc += w[i]; if (u <= acc) break; }
      if (i >= n) i = n - 1;
      int d = lo + i;
      y[i11] = a + d; y[i12] = b - d; y[i21] = c - d; y[i22] = e + d;
    }
  }
  PutRNGstate();
  UNPROTECT(1);
  return out;
}
