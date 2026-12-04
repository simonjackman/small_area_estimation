#include <R.h>
#include <Rmath.h>
#include <Rinternals.h>
#include <R_ext/Random.h>
#include <string.h>
#include <stdlib.h>

/* ------------------------------------------------------------------ */
/* random_cycles: stick-breaking decomposition of S_n                  */
/* fills cycles[] with cycle lengths, returns number of cycles         */
/* ------------------------------------------------------------------ */
static int random_cycles(int n, int *cycles) {
  int k = n, nc = 0;
  while (k > 0) {
    int l    = 1 + (int)(unif_rand() * k);   /* uniform on {1,...,k} */
    cycles[nc++] = l;
    k -= l;
  }
  return nc;
}

/* ------------------------------------------------------------------ */
/* sample_fisher_yates: exact multivariate hypergeometric              */
/* r[0..I-1], c[0..J-1] are row/col sums (modified in place)          */
/* out[i*J + j] = T[i,j] (row-major for locality in inner loop)       */
/* ------------------------------------------------------------------ */
static void sample_fisher_yates(int *r, int *c, int I, int J, int *out) {
  memset(out, 0, I * J * sizeof(int));
  if (I == 0 || J == 0) return;

  for (int i = 0; i < I - 1; i++) {
    for (int j = 0; j < J - 1; j++) {
      /* sum of c[j+1..J-1] = remaining column mass */
      int n_fail = 0;
      for (int jj = j + 1; jj < J; jj++) n_fail += c[jj];
      int x       = (int)rhyper((double)c[j], (double)n_fail, (double)r[i]);
      out[i*J + j] = x;
      r[i] -= x;
      c[j] -= x;
    }
    /* last column determined by row residual */
    out[i*J + J-1] = r[i];
    c[J-1] -= r[i];
    r[i] = 0;
  }
  /* last row determined by column residuals */
  for (int j = 0; j < J; j++) out[(I-1)*J + j] = c[j];
}

/* ------------------------------------------------------------------ */
/* lumped_burnside_step_c                                              */
/*                                                                     */
/* One step of the lumped Burnside chain on an I x J integer table.   */
/* T_in:  INTEGER SEXP, dim c(I,J), column-major                       */
/* Returns new I x J integer table                                     */
/* ------------------------------------------------------------------ */
SEXP lumped_burnside_step_c(SEXP T_in) {

  SEXP  dim = getAttrib(T_in, R_DimSymbol);
  int   I   = INTEGER(dim)[0];
  int   J   = INTEGER(dim)[1];
  int  *Tv  = INTEGER(T_in);
  int   n   = 0;
  for (int i = 0; i < I*J; i++) n += Tv[i];

  /* max possible cycles per cell = cell value (all 1-cycles)         */
  /* max total cycles = n (total votes)                                */
  int max_l = n;   /* cycle lengths run 1..n                          */

  /* r_by_l[l-1][i] = row sum for cycle length l, row i               */
  /* c_by_l[l-1][j] = col sum for cycle length l, col j               */
  /* active[]: which cycle lengths appeared; n_active: count           */
  int *r_by_l  = (int *) R_alloc((R_xlen_t)max_l * I, sizeof(int));
  int *c_by_l  = (int *) R_alloc((R_xlen_t)max_l * J, sizeof(int));
  int *active  = (int *) R_alloc(max_l, sizeof(int));
  int *seen    = (int *) R_alloc(max_l, sizeof(int));  /* 0/1 flag   */
  int *cycles  = (int *) R_alloc(n + 1, sizeof(int));  /* workspace  */

  memset(r_by_l, 0, (R_xlen_t)max_l * I * sizeof(int));
  memset(c_by_l, 0, (R_xlen_t)max_l * J * sizeof(int));
  memset(seen,   0, max_l * sizeof(int));
  int n_active = 0;

  /* Stage 1: decompose each cell into cycles, accumulate marginals   */
  /* T_in is column-major: T[i,j] = Tv[i + I*j]                      */
  for (int j = 0; j < J; j++) {
    for (int i = 0; i < I; i++) {
      int cell = Tv[i + I*j];
      if (cell <= 0) continue;
      int nc = random_cycles(cell, cycles);
      for (int ci = 0; ci < nc; ci++) {
        int l   = cycles[ci];
        int li  = l - 1;           /* 0-based index                   */
        r_by_l[li*I + i]++;
        c_by_l[li*J + j]++;
        if (!seen[li]) { seen[li] = 1; active[n_active++] = l; }
      }
    }
  }

  /* Stage 2: for each active cycle length, sample Fisher-Yates table */
  /* and accumulate l * X into output                                  */
  SEXP T_out = PROTECT(allocVector(INTSXP, I * J));
  int *Tout  = INTEGER(T_out);
  memset(Tout, 0, I * J * sizeof(int));

  /* workspace for sample_fisher_yates (row-major within function)     */
  int *fy_out = (int *) R_alloc(I * J, sizeof(int));
  int *r_tmp  = (int *) R_alloc(I, sizeof(int));
  int *c_tmp  = (int *) R_alloc(J, sizeof(int));

  for (int ai = 0; ai < n_active; ai++) {
    int l  = active[ai];
    int li = l - 1;

    /* copy marginals for this cycle length (FY modifies them)         */
    memcpy(r_tmp, r_by_l + li*I, I * sizeof(int));
    memcpy(c_tmp, c_by_l + li*J, J * sizeof(int));

    sample_fisher_yates(r_tmp, c_tmp, I, J, fy_out);

    /* accumulate l * X into output (row-major fy_out -> col-major Tout) */
    for (int i = 0; i < I; i++)
      for (int j = 0; j < J; j++)
        Tout[i + I*j] += l * fy_out[i*J + j];
  }

  /* copy dim attribute from input */
  setAttrib(T_out, R_DimSymbol, dim);
  UNPROTECT(1);
  return T_out;
}

/* ------------------------------------------------------------------ */
/* lumped_burnside_c                                                   */
/*                                                                     */
/* Run the full chain: reps steps, keep every thin-th after burnin.   */
/* Returns integer array dim c(n_store, I, J)                         */
/* ------------------------------------------------------------------ */
SEXP lumped_burnside_c(SEXP T0_in, SEXP reps_in, SEXP thin_in,
                        SEXP burnin_in) {

  SEXP  dim    = getAttrib(T0_in, R_DimSymbol);
  int   I      = INTEGER(dim)[0];
  int   J      = INTEGER(dim)[1];
  int   reps   = asInteger(reps_in);
  int   thin   = asInteger(thin_in);
  int   burnin = asInteger(burnin_in);
  int   n_store = (reps - burnin) / thin;

  /* working table: column-major, copied from T0_in                   */
  int *T_curr = (int *) malloc(I * J * sizeof(int));
  memcpy(T_curr, INTEGER(T0_in), I * J * sizeof(int));

  /* output: n_store x I x J, stored as out[s + n_store*i + n_store*I*j] */
  SEXP out    = PROTECT(allocVector(INTSXP, (R_xlen_t)n_store * I * J));
  int *out_ptr = INTEGER(out);
  memset(out_ptr, 0, (R_xlen_t)n_store * I * J * sizeof(int));

  int n = 0;
  for (int ii = 0; ii < I*J; ii++) n += T_curr[ii];

  int max_l  = n;
  // int *r_by_l = (int *) R_alloc((R_xlen_t)max_l * I, sizeof(int));
  // int *c_by_l = (int *) R_alloc((R_xlen_t)max_l * J, sizeof(int));
  int *active = (int *) R_alloc(max_l, sizeof(int));
  // int *seen   = (int *) R_alloc(max_l, sizeof(int));
  // int *cycles = (int *) R_alloc(n + 1, sizeof(int));
  // int *fy_out = (int *) R_alloc(I * J, sizeof(int));
  // int *r_tmp  = (int *) R_alloc(I, sizeof(int));
  // int *c_tmp  = (int *) R_alloc(J, sizeof(int));
  // int *T_new  = (int *) R_alloc(I * J, sizeof(int));


  int *r_by_l = (int *) calloc((size_t)max_l * I, sizeof(int));
  int *c_by_l = (int *) calloc((size_t)max_l * J, sizeof(int));
  int *seen   = (int *) calloc(max_l, sizeof(int));
  int *cycles = (int *) calloc(n + 1, sizeof(int));
  int *fy_out = (int *) calloc(I * J, sizeof(int));
  int *r_tmp  = (int *) calloc(I, sizeof(int));
  int *c_tmp  = (int *) calloc(J, sizeof(int));
  int *T_new  = (int *) calloc(I * J, sizeof(int));

  GetRNGstate();

  int s = 0;
  for (int step = 1; step <= reps; step++) {

    /* --- Stage 1 -------------------------------------------------- */
    memset(r_by_l, 0, (R_xlen_t)max_l * I * sizeof(int));
    memset(c_by_l, 0, (R_xlen_t)max_l * J * sizeof(int));
    memset(seen,   0, max_l * sizeof(int));
    int n_active = 0;

    for (int j = 0; j < J; j++) {
      for (int i = 0; i < I; i++) {
        int cell = T_curr[i + I*j];
        if (cell <= 0) continue;
        int nc = random_cycles(cell, cycles);
        for (int ci = 0; ci < nc; ci++) {
          int l  = cycles[ci], li = l - 1;
          r_by_l[li*I + i]++;
          c_by_l[li*J + j]++;
          if (!seen[li]) { seen[li] = 1; active[n_active++] = l; }
        }
      }
    }

    /* --- Stage 2 -------------------------------------------------- */
    memset(T_new, 0, I * J * sizeof(int));
    for (int ai = 0; ai < n_active; ai++) {
      int l = active[ai], li = l - 1;
      memcpy(r_tmp, r_by_l + li*I, I * sizeof(int));
      memcpy(c_tmp, c_by_l + li*J, J * sizeof(int));
      sample_fisher_yates(r_tmp, c_tmp, I, J, fy_out);
      for (int i = 0; i < I; i++)
        for (int j = 0; j < J; j++)
          T_new[i + I*j] += l * fy_out[i*J + j];
    }
    memcpy(T_curr, T_new, I * J * sizeof(int));

    /* --- store ---------------------------------------------------- */
    if (step > burnin && (step - burnin) % thin == 0 && s < n_store) {
      for (int i = 0; i < I; i++)
        for (int j = 0; j < J; j++)
          out_ptr[s + (R_xlen_t)n_store*i + (R_xlen_t)n_store*I*j]
            = T_curr[i + I*j];
      s++;
    }
  }

  PutRNGstate();
  free(T_curr);

  SEXP outdim = PROTECT(allocVector(INTSXP, 3));
  INTEGER(outdim)[0] = n_store;
  INTEGER(outdim)[1] = I;
  INTEGER(outdim)[2] = J;
  setAttrib(out, R_DimSymbol, outdim);

  UNPROTECT(2);
  free(r_by_l); free(c_by_l); free(seen); free(cycles);
  free(fy_out); free(r_tmp); free(c_tmp); free(T_new);
  return out;
}

/* R-callable wrapper for sample_fisher_yates */
SEXP r_sample_smh(SEXP r_in, SEXP c_in, SEXP I_in, SEXP J_in) {
  int  I = asInteger(I_in);
  int  J = asInteger(J_in);
  int *r = (int *) R_alloc(I, sizeof(int));
  int *c = (int *) R_alloc(J, sizeof(int));
  memcpy(r, INTEGER(r_in), I * sizeof(int));
  memcpy(c, INTEGER(c_in), J * sizeof(int));

  SEXP out    = PROTECT(allocVector(INTSXP, I * J));
  int *fy_out = INTEGER(out);

  sample_fisher_yates(r, c, I, J, fy_out);

  /* set dim: I x J, row-major inside but return as R matrix (col-major) */
  /* transpose: fy_out is row-major [i*J+j], R matrix is col-major [i+I*j] */
  SEXP result = PROTECT(allocMatrix(INTSXP, I, J));
  int *res    = INTEGER(result);
  for (int i = 0; i < I; i++)
    for (int j = 0; j < J; j++)
      res[i + I*j] = fy_out[i*J + j];

  UNPROTECT(2);
  return result;
}
