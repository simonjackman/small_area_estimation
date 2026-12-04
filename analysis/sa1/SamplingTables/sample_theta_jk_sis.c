#include <stdlib.h>
#include <stdio.h>
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <time.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* Helper functions                                                     */
/* ------------------------------------------------------------------ */

static int Min2(int x1, int x2) { return x1 <= x2 ? x1 : x2; }
static int Max2(int x1, int x2) { return x1 >= x2 ? x1 : x2; }

static int Sum1(int row[], int m, int i) {
  int S = 0;
  for (int a = i+1; a < m; a++) S += row[a];
  return S;
}

/* Fisher-Yates shuffle using R's RNG                                   */
static void shuffle(int arr[], int n) {
  for (int i = n - 1; i > 0; i--) {
    int j = (int)(unif_rand() * (i + 1));
    if (j > i) j = i;  /* guard against rounding to i+1              */
    int tmp = arr[i]; arr[i] = arr[j]; arr[j] = tmp;
  }
}

/* Random integer in [low, high] using R's RNG                         */
static int RandInt(int low, int high) {
  if (low == high) return low;
  int r = low + (int)(unif_rand() * (high - low + 1));
  if (r > high) r = high;  /* guard */
  return r;
}

/* Systematic resampling: O(B), lower variance than multinomial        */
/* w_norm: normalised weights (length B, sum to 1)                     */
/* idx:    output resampled indices (length B)                          */
static void systematic_resample(double *w_norm, int B, int *idx) {
  double u0  = unif_rand() / (double)B;
  double cdf = w_norm[0];
  int    j   = 0;
  for (int i = 0; i < B; i++) {
    double target = u0 + (double)i / (double)B;
    while (j < B - 1 && cdf < target) {
      j++;
      cdf += w_norm[j];
    }
    idx[i] = j;
  }
}

/* ------------------------------------------------------------------ */
/*  sample_theta_jk                                                     */
/*                                                                      */
/*  Sequential Monte Carlo (SMC) / SIR sampler for SA1-level vote      */
/*  count tables under the additivity constraint.                       */
/*                                                                      */
/*  Model:                                                              */
/*    N_{jkp} ~ sequential allocation at polling place j               */
/*    theta_{kp} = sum_j N_{jkp} / n_k   (SA1-level share)            */
/*                                                                      */
/*  Constraints satisfied by construction:                              */
/*    sum_k N_{jkp} = V[j,p]    for all j, p  (additivity)            */
/*    sum_p N_{jkp} = A_raw[j,k] for all j, k  (SA1 turnout at j)     */
/*                                                                      */
/*  SMC structure:                                                      */
/*    - Outer loop over polling places j = 0..J-1                      */
/*    - Inner loop over particles b = 0..B-1                           */
/*    - After each polling place: compute ESS from importance weights   */
/*    - If ESS < resamp_thresh * B: systematic resample + reset weights */
/*                                                                      */
/*  This avoids weight degeneracy from accumulating weights across      */
/*  all J polling places simultaneously.                                */
/*                                                                      */
/*  Arguments:                                                          */
/*    A_in          : J x K integer allocation matrix (col-major)      */
/*    V_in          : J x P integer vote count matrix (col-major)      */
/*    J_in          : scalar int J (polling places)                    */
/*    K_in          : scalar int K (SA1s)                              */
/*    P_in          : scalar int P (parties)                           */
/*    B_in          : scalar int B (particles)                         */
/*    resamp_in     : scalar double resampling threshold (e.g. 0.5)    */
/*                    resample when ESS < resamp_thresh * B            */
/*                                                                      */
/*  Returns named list:                                                 */
/*    $N_kp    : integer array B x K x P, N_kp[b + B*k + B*K*p]      */
/*               accumulated vote counts for particle b, SA1 k, party p*/
/*    $log_w   : double vector length B, final log importance weights  */
/*               (reset to 0 after each resample step)                 */
/*    $ess     : double vector length J, ESS after each polling place  */
/*    $n_resamp: integer scalar, number of resampling steps taken      */
/* ------------------------------------------------------------------ */

SEXP sample_theta_jk(SEXP A_in, SEXP V_in,
                      SEXP J_in, SEXP K_in,
                      SEXP P_in, SEXP B_in,
                      SEXP resamp_in) {

  GetRNGstate();

  int    J            = INTEGER(J_in)[0];
  int    K            = INTEGER(K_in)[0];
  int    P            = INTEGER(P_in)[0];
  int    B            = INTEGER(B_in)[0];
  double resamp_thresh = REAL(resamp_in)[0];   /* e.g. 0.5            */

  int *A_raw = INTEGER(A_in);   /* A_raw[j + J*k]                     */
  int *V     = INTEGER(V_in);   /* V[j + J*p]                         */

  /* ---- Precompute n_k (SA1 turnout totals) ------------------------ */
  int *n_k = (int*) calloc(K, sizeof(int));
  for (int k = 0; k < K; k++)
    for (int j = 0; j < J; j++)
      n_k[k] += A_raw[j + J*k];

  /* ---- Allocate particle storage ---------------------------------- */
  /* acc[b + B*k + B*K*p]: accumulated N_{kp} for particle b          */
  int *acc = (int*) calloc(B * K * P, sizeof(int));

  /* log_w[b]: current log importance weight for particle b            */
  double *log_w = (double*) calloc(B, sizeof(double));

  /* Temporary buffers for resampling                                  */
  int    *tmp_acc = (int*)    calloc(B * K * P, sizeof(int));
  double *w_norm  = (double*) calloc(B, sizeof(double));
  int    *idx     = (int*)    calloc(B, sizeof(int));

  /* ---- Diagnostic storage ---------------------------------------- */
  double *ess_by_pp = (double*) calloc(J, sizeof(double));
  int    n_resamp   = 0;

  /* ================================================================ */
  /* Main SMC loop: outer over polling places, inner over particles   */
  /* ================================================================ */
  for (int j = 0; j < J; j++) {

    /* -- Identify active SA1s at polling place j ------------------- */
    int active_k_base[K];
    int n_active = 0;
    for (int k = 0; k < K; k++) {
      if (A_raw[j + J*k] > 0) active_k_base[n_active++] = k;
    }

    if (n_active == 0) {
      ess_by_pp[j] = (double)B;   /* no information, ESS unchanged    */
      continue;
    }

    /* Col marginals at this polling place (fixed across particles)   */
    int col_base[P];
    for (int p = 0; p < P; p++) col_base[p] = V[j + J*p];

    /* -- For each particle: sample a table at polling place j ------- */
    for (int b = 0; b < B; b++) {

      /* Working copies of active SA1 order, row and col budgets      */
      int active_k[n_active];
      for (int i = 0; i < n_active; i++) active_k[i] = active_k_base[i];

      /* Shuffle SA1 order to remove systematic allocation bias       */
      shuffle(active_k, n_active);

      int row_w[n_active], col_w[P];
      for (int i = 0; i < n_active; i++)
        row_w[i] = A_raw[j + J * active_k[i]];
      for (int p = 0; p < P; p++)
        col_w[p] = col_base[p];

      /* Local table: n_active x P, row-major                         */
      int N_jkp[n_active * P];
      memset(N_jkp, 0, n_active * P * sizeof(int));

      double log_w_j = 0.0;   /* weight contribution from PP j       */

      /* ---- Sequential filling: parties 0..P-2 -------------------- */
      for (int p = 0; p < P - 1; p++) {
        for (int i = 0; i < n_active; i++) {

          int l = Max2(0, col_w[p] - Sum1(row_w, n_active, i));
          int u = Min2(col_w[p], row_w[i]);

          if (l > u) {
            /* Marginal incompatibility: clamp (should not occur      */
            /* with compatible A_raw and V_counts)                    */
            printf("PP %d particle %d: infeasible i=%d p=%d l=%d u=%d\n",
                   j, b, i, p, l, u);
            l = u;
          }

          int n_ip = RandInt(l, u);
          N_jkp[i + n_active * p] = n_ip;
          row_w[i] -= n_ip;
          col_w[p] -= n_ip;

          /* Importance weight contribution: log of interval width    */
          if (u > l) log_w_j += log((double)(u - l + 1));
        }
      }

      /* ---- Last party determined by row sum constraint ------------ */
      for (int i = 0; i < n_active; i++) {
        N_jkp[i + n_active * (P-1)] = row_w[i];
        col_w[P-1] -= row_w[i];
      }

      if (col_w[P-1] != 0) {
        printf("PP %d particle %d: last party residual %d\n",
               j, b, col_w[P-1]);
      }

      /* ---- Accumulate into B x K x P output ---------------------- */
      for (int i = 0; i < n_active; i++) {
        int k = active_k[i];
        for (int p = 0; p < P; p++) {
          acc[b + B*k + B*K*p] += N_jkp[i + n_active*p];
        }
      }

      /* ---- Accumulate log importance weight ----------------------- */
      log_w[b] += log_w_j;

    } /* end particle loop */

    /* -- Compute ESS from current weights -------------------------- */
    /* Log-sum-exp for numerical stability                             */
    double max_lw = log_w[0];
    for (int b = 1; b < B; b++)
      if (log_w[b] > max_lw) max_lw = log_w[b];

    double sum_w = 0.0;
    for (int b = 0; b < B; b++) {
      w_norm[b] = exp(log_w[b] - max_lw);
      sum_w    += w_norm[b];
    }
    double sum_w2 = 0.0;
    for (int b = 0; b < B; b++) {
      w_norm[b] /= sum_w;
      sum_w2    += w_norm[b] * w_norm[b];
    }
    double ess = (sum_w2 > 0.0) ? 1.0 / sum_w2 : 0.0;
    ess_by_pp[j] = ess;

    /* -- Systematic resample if ESS below threshold ---------------- */
    if (ess < resamp_thresh * (double)B) {

      systematic_resample(w_norm, B, idx);

      /* Copy resampled particles into tmp_acc                        */
      for (int b = 0; b < B; b++) {
        int src = idx[b];
        for (int k = 0; k < K; k++) {
          for (int p = 0; p < P; p++) {
            tmp_acc[b + B*k + B*K*p] = acc[src + B*k + B*K*p];
          }
        }
      }

      /* Swap tmp_acc -> acc                                          */
      memcpy(acc, tmp_acc, B * K * P * sizeof(int));

      /* Reset log weights after resampling                           */
      for (int b = 0; b < B; b++) log_w[b] = 0.0;

      n_resamp++;

      if (j % 10 == 0 || n_resamp <= 5) {
        printf("PP %d: ESS=%.1f/%.0f (%.0f%%) -> RESAMPLE (#%d)\n",
               j, ess, (double)B, 100.0*ess/B, n_resamp);
      }
    } else {
      if (j % 10 == 0) {
        printf("PP %d: ESS=%.1f/%.0f (%.0f%%)\n",
               j, ess, (double)B, 100.0*ess/B);
      }
    }

  } /* end polling place loop */

  PutRNGstate();

  /* ---- Pack results into R objects -------------------------------- */
  SEXP N_kp_out    = PROTECT(allocVector(INTSXP,  B * K * P));
  SEXP log_w_out   = PROTECT(allocVector(REALSXP, B));
  SEXP ess_out     = PROTECT(allocVector(REALSXP, J));
  SEXP nresamp_out = PROTECT(allocVector(INTSXP,  1));

  memcpy(INTEGER(N_kp_out), acc, B * K * P * sizeof(int));
  memcpy(REAL(log_w_out),  log_w, B * sizeof(double));
  memcpy(REAL(ess_out), ess_by_pp, J * sizeof(double));
  INTEGER(nresamp_out)[0] = n_resamp;

  /* Final ESS summary                                                 */
  double min_ess = ess_by_pp[0], mean_ess = 0.0;
  for (int j = 0; j < J; j++) {
    if (ess_by_pp[j] < min_ess) min_ess = ess_by_pp[j];
    mean_ess += ess_by_pp[j];
  }
  mean_ess /= J;
  printf("\nSMC complete: %d resampling steps, min ESS=%.1f, mean ESS=%.1f\n",
         n_resamp, min_ess, mean_ess);

  /* Free working memory                                               */
  free(n_k); free(acc); free(log_w);
  free(tmp_acc); free(w_norm); free(idx); free(ess_by_pp);

  /* Build named return list                                           */
  SEXP ans   = PROTECT(allocVector(VECSXP, 4));
  SEXP nms   = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, mkChar("N_kp"));
  SET_STRING_ELT(nms, 1, mkChar("log_w"));
  SET_STRING_ELT(nms, 2, mkChar("ess"));
  SET_STRING_ELT(nms, 3, mkChar("n_resamp"));
  SET_VECTOR_ELT(ans, 0, N_kp_out);
  SET_VECTOR_ELT(ans, 1, log_w_out);
  SET_VECTOR_ELT(ans, 2, ess_out);
  SET_VECTOR_ELT(ans, 3, nresamp_out);
  setAttrib(ans, R_NamesSymbol, nms);

  UNPROTECT(6);
  return ans;
}
