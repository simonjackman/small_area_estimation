#include <stdlib.h>
#include <stdio.h>
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <time.h>
#include <string.h>

static int    Min2(int x1, int x2) { return x1 <= x2 ? x1 : x2; }
static int    Max2(int x1, int x2) { return x1 >= x2 ? x1 : x2; }
static int    Sum1(int row[], int m, int i) {
  int S = 0;
  for (int a = i+1; a < m; a++) S += row[a];
  return S;
}

/* Fisher-Yates shuffle using R's RNG (must be called between GetRNGstate/PutRNGstate) */

static void shuffle(int arr[], int n) {

  for (int i = n - 1; i > 0; i--) {

    int j = (int)(unif_rand() * (i + 1));

    int tmp = arr[i]; arr[i] = arr[j]; arr[j] = tmp;

  }

}

static int RandomInteger(int low, int high) {
  if (low == high) return low;
  double d = (double)rand() / ((double)RAND_MAX + 1.0);
  return low + (int)(d * (high - low + 1));
}

/* ------------------------------------------------------------------ */
/*  sample_theta_jk                                                     */
/*                                                                      */
/*  Sample B realisations of the full J x K x P cell-level vote        */
/*  share array Theta_{jkp}, subject to:                                */
/*    (1) Y_{jp} = sum_k A_{jk} theta_{jkp}  for all j, p             */
/*        (additivity at each polling place)                            */
/*    (2) sum_p theta_{jkp} = 1, theta_{jkp} >= 0  for all j, k       */
/*        (simplex for each cell)                                       */
/*  NO constraint linking theta_{jkp} across j for same k.             */
/*                                                                      */
/*  The J polling-place subproblems are independent: for each j,        */
/*  sample a |K_j| x P table of vote counts N_{jkp} with:              */
/*    row sums = A_raw[j,k]  (SA1 turnout at PP j)                     */
/*    col sums = V[j,p]      (party vote counts at PP j)               */
/*  using the Chen et al. SIS algorithm, then theta_{jkp} = N_{jkp}/A_raw[j,k] */
/*                                                                      */
/*  Arguments:                                                          */
/*    A_in   : J x K integer allocation matrix (col-major)             */
/*    V_in   : J x P integer vote count matrix (col-major)             */
/*    J_in   : scalar int J                                             */
/*    K_in   : scalar int K                                             */
/*    P_in   : scalar int P                                             */
/*    B_in   : scalar int number of samples                             */
/*                                                                      */
/*  Returns: list of B arrays, each J x K x P stored as               */
/*           list of J matrices (each |K_j| x P)                       */
/*           Actually returns list of B, each a J*K*P real vector       */
/* ------------------------------------------------------------------ */
SEXP sample_theta_jk(SEXP A_in, SEXP V_in,
                      SEXP J_in, SEXP K_in,
                      SEXP P_in, SEXP B_in) {

  srand((unsigned)time(NULL)); rand();

  GetRNGstate();

  int J = INTEGER(J_in)[0];
  int K = INTEGER(K_in)[0];
  int P = INTEGER(P_in)[0];
  int B = INTEGER(B_in)[0];

  int *A_raw = INTEGER(A_in);   /* A_raw[j + J*k] */
  int *V     = INTEGER(V_in);   /* V[j + J*p]     */

  /* Precompute row sums n_j and column sums n_k */
  int n_j[J], n_k[K];
  for (int j = 0; j < J; j++) {
    n_j[j] = 0;
    for (int k = 0; k < K; k++) n_j[j] += A_raw[j + J*k];
  }
  for (int k = 0; k < K; k++) {
    n_k[k] = 0;
    for (int j = 0; j < J; j++) n_k[k] += A_raw[j + J*k];
  }

  /* Output: B x J x K x P integer array of raw counts               */
  /* acc[b + B*j + B*J*k + B*J*K*p] = N_{jkp}                       */
  SEXP N_jkp_out = PROTECT(allocVector(INTSXP, B * J * K * P));
  int *acc       = INTEGER(N_jkp_out);
  memset(acc, 0, B * J * K * P * sizeof(int));


  for (int b = 0; b < B; b++) {
    /* ---- Process each polling place j independently --------------- */
    for (int j = 0; j < J; j++) {
      /* Active SA1s at polling place j */
      int active_k[K], n_active = 0;
      for (int k = 0; k < K; k++) {
        if (A_raw[j + J*k] > 0) active_k[n_active++] = k;
      }

      if (n_active == 0) continue;
      /* Shuffle SA1 order each sample to remove systematic allocation bias */
      shuffle(active_k, n_active);

      /* Row marginals: A_raw[j, active_k] = turnout from each SA1 at j */
      int row[n_active];

      for (int i = 0; i < n_active; i++) {
        row[i] = A_raw[j + J * active_k[i]];
      }

      /* Col marginals: V[j, p] = vote counts at polling place j       */
      int col[P];
      for (int p = 0; p < P; p++) col[p] = V[j + J*p];
      /* Working copies */

      int row_w[n_active], col_w[P];
      for (int i = 0; i < n_active; i++) row_w[i] = row[i];
      for (int p = 0; p < P; p++)        col_w[p]  = col[p];

      /* N_{jkp}: vote count table for polling place j                 */
      /* n_active x P, stored row-major locally                        */
      int N_jkp[n_active * P];
      memset(N_jkp, 0, n_active * P * sizeof(int));

      /* ---- Chen et al. SIS: fill column by column, last col fixed   */
      for (int p = 0; p < P - 1; p++) {
        for (int i = 0; i < n_active; i++) {
          /* Bounds */
          int l = Max2(0, col_w[p] - Sum1(row_w, n_active, i));
          int u = Min2(col_w[p], row_w[i]);
          if (l > u) {
            /* Should not happen if marginals are compatible            */
            printf("PP %d: infeasible at i=%d p=%d l=%d u=%d\n",
                   j, i, p, l, u);
            l = u;
          }
          int n_ip = RandomInteger(l, u);
          N_jkp[i + n_active * p] = n_ip;
          row_w[i]  -= n_ip;
          col_w[p]  -= n_ip;
        }
      }

      /* Last party P-1: determined by row sums */
      for (int i = 0; i < n_active; i++) {
        N_jkp[i + n_active * (P-1)] = row_w[i];
        col_w[P-1] -= row_w[i];
        row_w[i]    = 0;
      }

      /* Verify col sum for last party */
      if (col_w[P-1] != 0) {
        printf("PP %d: last party col residual %d\n", j, col_w[P-1]);
      }

      /* check that we've got the polling place vote totals correctly recovered */
      for (int p = 0; p < P; p++) {
        int col_sum = 0;
        for (int i = 0; i < n_active; i++) {
          col_sum += N_jkp[i + n_active * p];
        }
        if (col_sum != col[p]) {
          printf("PP %d: column sum mismatch for party %d: expected %d, got %d\n",
                 j, p, col[p], col_sum);
        }
      }

      /* also check that we're got the row sums correctly recovered */
      for (int i = 0; i < n_active; i++) {
        int row_sum = 0;
        for (int p = 0; p < P; p++) {
          row_sum += N_jkp[i + n_active * p];
        }
        if (row_sum != row[i]) {
          printf("PP %d: row sum mismatch for SA1 %d: expected %d, got %d\n",
                 j, active_k[i], row[i], row_sum);
        }
      }

      /* Store N_{jkp} directly into B x J x K x P output             */
      for (int i = 0; i < n_active; i++) {
        int k = active_k[i];
        for (int p = 0; p < P; p++) {
          acc[b + B*j + B*J*k + B*J*K*p] = N_jkp[i + n_active*p];
        }
      }

    } /* end polling place loop */


  } /* end sample loop */

  PutRNGstate();

  UNPROTECT(1);
  return N_jkp_out;
}

