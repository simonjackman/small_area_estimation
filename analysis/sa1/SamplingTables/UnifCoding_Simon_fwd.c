#include <stdlib.h>
#include <stdio.h>
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <time.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* Forward declarations                                                 */
/* ------------------------------------------------------------------ */
static int    Min2(int x1, int x2);
static int    Max2(int x1, int x2);
static int    Sum1(int row[], int m, int i);
static int    RandomInteger(int low, int high);
static int    SumRange(int *A, int J, int j, int K, int k_start);
double        MeanDouble(double vector[], int n);
double        SDDouble(double vector[], int n);
double        CV2Double(double vector[], int n);
int           SumInt(int vector[], int n);

/* ------------------------------------------------------------------ */
/*  sis_u  --  original marginals-only SIS (unchanged)                 */
/* ------------------------------------------------------------------ */
SEXP sis_u(SEXP row_s, SEXP col_s, SEXP B_in)
{
    srand((unsigned)time(NULL));
    rand();

    int m = XLENGTH(row_s);
    int n = XLENGTH(col_s);
    int B = INTEGER(B_in)[0];

    int row[m], col[n];
    int l, u;

    double *w = (double*)calloc(B, sizeof(double));
    int results[m][n];
    SEXP ans = PROTECT(allocVector(VECSXP, B));
    int counter = 0;

    for (int b = 0; b < B; b++) {
        SEXP tmp = PROTECT(allocMatrix(INTSXP, m, n));
        int *tmp_ptr = INTEGER(tmp);
        memset(tmp_ptr, 0, m * n * sizeof(int));
        double wv = 1.0;
        for (int i = 0; i < m; i++) { row[i] = INTEGER(row_s)[i]; }
        for (int j = 0; j < n; j++) { col[j] = INTEGER(col_s)[j]; }
        counter = 0;
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                l = Max2(0, col[j] - Sum1(row, m, i));
                u = Min2(col[j], row[i]);
                if (l > u) { printf("Error!\n"); }
                results[i][j] = RandomInteger(l, u);
                tmp_ptr[counter++] = results[i][j];
                row[i] -= results[i][j];
                col[j] -= results[i][j];
                wv *= (double)(u - l + 1);
            }
        }
        SET_VECTOR_ELT(ans, b, tmp);
        UNPROTECT(1);
        w[b] = wv;
        for (int i = 0; i < m; i++) {
            if (row[i] != 0) { printf("ERROR: BAD TABLE ROW: %d\n", i); return(0); }
        }
        for (int j = 0; j < n; j++) {
            if (col[j] != 0) { printf("ERROR: BAD TABLE COL: %d\n", j); return(0); }
        }
    }
    UNPROTECT(1);
    return ans;
}

/* ------------------------------------------------------------------ */
/*  sis_fwd  --  SIS with forward-equation constraints + SIR           */
/*                                                                      */
/*  Arguments (from R):                                                 */
/*    row_s    : integer vector length K  -- SA1 turnout n_k            */
/*    col_s    : integer vector length P  -- division party totals      */
/*    A_in     : integer matrix J x K    -- raw allocation A_tilde      */
/*               column-major: A_in[j + J*k] = A_{jk}                  */
/*    V_in     : integer matrix J x P    -- polling place vote counts   */
/*               column-major: V_in[j + J*p] = v_{jp}                  */
/*    J_in     : scalar integer          -- number of polling places    */
/*    B_in     : scalar integer          -- number of particles         */
/*    resamp_in: scalar integer          -- resample every R SA1s       */
/*                                          (0 = no resampling)         */
/*                                                                      */
/*  Returns list of length 3:                                           */
/*    [[1]]  list of B integer K x P matrices (vote count tables)       */
/*    [[2]]  numeric vector length B (normalised importance weights)    */
/*    [[3]]  numeric scalar ESS                                         */
/*                                                                      */
/*  Key design:                                                          */
/*    - Parties 0..P-2 are sampled freely within bounds                 */
/*    - Party P-1 is DETERMINED by the row sum constraint:              */
/*      N_{k,P-1} = n_k - sum_{p=0}^{P-2} N_{kp}                      */
/*      This guarantees rowSums(table[k,]) == n_k exactly.             */
/*    - The determined value is checked for feasibility;                */
/*      infeasible particles are killed (weight -> 0).                  */
/* ------------------------------------------------------------------ */
SEXP sis_fwd(SEXP row_s, SEXP col_s,
             SEXP A_in,  SEXP V_in,
             SEXP J_in,  SEXP B_in,
             SEXP resamp_in)
{
    srand((unsigned)time(NULL));
    rand();

    int K = XLENGTH(row_s);        /* SA1s           */
    int P = XLENGTH(col_s);        /* parties        */
    int J = INTEGER(J_in)[0];      /* polling places */
    int B = INTEGER(B_in)[0];      /* particles      */
    int R = INTEGER(resamp_in)[0]; /* resample every R SA1s (0=off) */

    int *A_tilde = INTEGER(A_in);  /* A_tilde[j + J*k] */
    int *V       = INTEGER(V_in);  /* V[j + J*p]       */

    /* SA1 turnout and division party totals */
    int n_k[K], col0[P];
    for (int k = 0; k < K; k++) { n_k[k]  = INTEGER(row_s)[k]; }
    for (int p = 0; p < P; p++) { col0[p] = INTEGER(col_s)[p];  }

    /* ---- Allocate particle storage --------------------------------- */
    int    **tables = (int**)    calloc(B, sizeof(int*));
    double  *log_w  = (double*)  calloc(B, sizeof(double));
    int    **row_p  = (int**)    calloc(B, sizeof(int*));
    int    **col_p  = (int**)    calloc(B, sizeof(int*));
    int    **res_p  = (int**)    calloc(B, sizeof(int*));

    for (int b = 0; b < B; b++) {
        tables[b] = (int*) calloc(K * P, sizeof(int));
        row_p[b]  = (int*) calloc(K,     sizeof(int));
        col_p[b]  = (int*) calloc(P,     sizeof(int));
        res_p[b]  = (int*) calloc(J * P, sizeof(int));
        log_w[b]  = 0.0;
        for (int k = 0; k < K; k++) { row_p[b][k] = n_k[k];  }
        for (int p = 0; p < P; p++) { col_p[b][p] = col0[p]; }
        for (int j = 0; j < J; j++) {
            for (int p = 0; p < P; p++) {
                res_p[b][j + J*p] = V[j + J*p];
            }
        }
    }

    /* ---- Sequential allocation: one SA1 at a time ----------------- */
    for (int k = 0; k < K; k++) {

        /* -- Precompute sum of A_{jk'} for k' > k ------------------- */
        int remain_a[J];
        for (int j = 0; j < J; j++) {
            remain_a[j] = SumRange(A_tilde, J, j, K, k + 1);
        }

        /* -- Optional SIR resampling before processing SA1 k -------- */
        if (R > 0 && k > 0 && (k % R) == 0) {

            /* Normalise weights using log-sum-exp trick */
            double max_lw = log_w[0];
            for (int b = 1; b < B; b++) {
                if (log_w[b] > max_lw) max_lw = log_w[b];
            }
            double sum_w = 0.0;
            double w_norm[B];
            for (int b = 0; b < B; b++) {
                w_norm[b] = (log_w[b] > -1e200) ?
                            exp(log_w[b] - max_lw) : 0.0;
                sum_w += w_norm[b];
            }
            if (sum_w <= 0.0) {
                printf("All particles dead at SA1 k=%d\n", k);
                goto cleanup;
            }
            for (int b = 0; b < B; b++) { w_norm[b] /= sum_w; }

            /* Systematic resampling */
            int idx[B];
            double u0 = (double)rand() /
                        ((double)RAND_MAX + 1.0) / (double)B;
            int    j2 = 0;
            double cdf = w_norm[0];
            for (int b = 0; b < B; b++) {
                double target = u0 + (double)b / (double)B;
                while (j2 < B - 1 && target > cdf) {
                    j2++;
                    cdf += w_norm[j2];
                }
                idx[b] = j2;
            }

            /* Copy resampled particles */
            int **nt = (int**) calloc(B, sizeof(int*));
            int **nr = (int**) calloc(B, sizeof(int*));
            int **nc = (int**) calloc(B, sizeof(int*));
            int **ns = (int**) calloc(B, sizeof(int*));
            for (int b = 0; b < B; b++) {
                int src = idx[b];
                nt[b] = (int*) calloc(K * P, sizeof(int));
                nr[b] = (int*) calloc(K,     sizeof(int));
                nc[b] = (int*) calloc(P,     sizeof(int));
                ns[b] = (int*) calloc(J * P, sizeof(int));
                memcpy(nt[b], tables[src], K * P * sizeof(int));
                memcpy(nr[b], row_p[src],  K     * sizeof(int));
                memcpy(nc[b], col_p[src],  P     * sizeof(int));
                memcpy(ns[b], res_p[src],  J * P * sizeof(int));
                log_w[b] = 0.0;
            }
            for (int b = 0; b < B; b++) {
                free(tables[b]); free(row_p[b]);
                free(col_p[b]);  free(res_p[b]);
                tables[b] = nt[b]; row_p[b] = nr[b];
                col_p[b]  = nc[b]; res_p[b] = ns[b];
            }
            free(nt); free(nr); free(nc); free(ns);
        }

        /* -- Process each particle ----------------------------------- */
        for (int b = 0; b < B; b++) {

            if (log_w[b] <= -1e200) continue; /* dead particle */

            /* -------------------------------------------------------- */
            /* Sample parties p = 0 .. P-2 freely within bounds         */
            /* -------------------------------------------------------- */
            for (int p = 0; p < P - 1; p++) {

                /* Base bounds from marginals.
                 * Upper: can't exceed remaining row or column budget.
                 * Lower: remaining column must be achievable by rows
                 *        still to be filled (standard Chen et al.)     */
                int remaining_rows = Sum1(row_p[b], K, k);
                int l = Max2(0, col_p[b][p] - remaining_rows);
                int u = Min2(col_p[b][p], row_p[b][k]);

                /* Also ensure we leave enough row budget for parties
                 * p+1 .. P-1 (each must be >= 0):
                 * row_p[b][k] - N_{kp} >= 0
                 * => N_{kp} <= row_p[b][k]  (already captured above) */

                /* Tighten using forward equation residuals            */
                for (int j = 0; j < J; j++) {
                    int a_jk = A_tilde[j + J * k];
                    if (a_jk <= 0) continue;

                    int r_jp = res_p[b][j + J * p];

                    /* Upper: N_{kp} * a_jk / n_k <= r_jp             */
                    int u_fwd = (int)((double)r_jp * n_k[k] / a_jk);
                    u = Min2(u, u_fwd);

                    /* Lower: remaining SA1s can cover at most
                     * remain_a[j] units at PP j; if residual exceeds
                     * that, SA1 k must cover the shortfall            */
                    int shortfall = r_jp - remain_a[j];
                    if (shortfall > 0) {
                        int l_fwd = (int)ceil(
                            (double)shortfall * n_k[k] / a_jk);
                        l = Max2(l, l_fwd);
                    }
                }

                if (l > u) {
                    log_w[b] = -1e300; /* kill particle */
                    break;
                }

                int N_kp = RandomInteger(l, u);
                tables[b][k + K * p] = N_kp;
                row_p[b][k]  -= N_kp;
                col_p[b][p]  -= N_kp;

                /* Update forward equation residuals (floor division)  */
                for (int j = 0; j < J; j++) {
                    int a_jk = A_tilde[j + J * k];
                    if (a_jk <= 0) continue;
                    int contrib = (a_jk * N_kp) / n_k[k];
                    res_p[b][j + J * p] -= contrib;
                    if (res_p[b][j + J * p] < 0) {
                        log_w[b] = -1e300;
                        break;
                    }
                }
                if (log_w[b] <= -1e200) break;

                /* Accumulate log importance weight                    */
                log_w[b] += log((double)(u - l + 1));

            } /* end party loop p = 0..P-2 */

            if (log_w[b] <= -1e200) continue;

            /* -------------------------------------------------------- */
            /* Party P-1 is DETERMINED by the row sum constraint:        */
            /*   N_{k,P-1} = n_k - sum_{p=0}^{P-2} N_{kp}              */
            /*             = row_p[b][k]  (what remains in row budget)   */
            /* This guarantees rowSums == n_k exactly.                   */
            /* We verify feasibility; infeasible => kill particle.       */
            /* -------------------------------------------------------- */
            {
                int N_last = row_p[b][k];
                int p_last = P - 1;

                /* Non-negativity */
                if (N_last < 0) {
                    log_w[b] = -1e300;
                    continue;
                }

                /* Column marginal */
                if (N_last > col_p[b][p_last]) {
                    log_w[b] = -1e300;
                    continue;
                }

                /* Forward equation bounds for last party */
                for (int j = 0; j < J; j++) {
                    int a_jk = A_tilde[j + J * k];
                    if (a_jk <= 0) continue;

                    int r_jp = res_p[b][j + J * p_last];

                    /* Upper bound */
                    int u_fwd = (int)((double)r_jp * n_k[k] / a_jk);
                    if (N_last > u_fwd) { log_w[b] = -1e300; break; }
                }
                if (log_w[b] <= -1e200) continue;

                /* Accept: store, update marginals and residuals       */
                tables[b][k + K * p_last] = N_last;
                row_p[b][k]       = 0;          /* row sum now exact  */
                col_p[b][p_last] -= N_last;

                for (int j = 0; j < J; j++) {
                    int a_jk = A_tilde[j + J * k];
                    if (a_jk <= 0) continue;
                    int contrib = (a_jk * N_last) / n_k[k];
                    res_p[b][j + J * p_last] -= contrib;
                    if (res_p[b][j + J * p_last] < 0) {
                        log_w[b] = -1e300;
                        break;
                    }
                }
                /* No weight contribution: N_last is determined,
                 * interval width = 1, log(1) = 0                     */
            }

        } /* end particle loop */

    } /* end SA1 loop */

    /* ---- Final checks --------------------------------------------- */
    for (int b = 0; b < B; b++) {
        if (log_w[b] <= -1e200) continue;

        /* Column marginals */
        for (int p = 0; p < P; p++) {
            if (col_p[b][p] != 0) {
                printf("Particle %d: column %d residual %d\n",
                       b, p, col_p[b][p]);
                log_w[b] = -1e300;
                break;
            }
        }
        if (log_w[b] <= -1e200) continue;

        /* Row sums (should be 0 by construction) */
        for (int k = 0; k < K; k++) {
            if (row_p[b][k] != 0) {
                printf("Particle %d: SA1 %d row residual %d\n",
                       b, k, row_p[b][k]);
                log_w[b] = -1e300;
                break;
            }
        }
        if (log_w[b] <= -1e200) continue;

        /* Forward equation residuals (small rounding allowed) */
        for (int j = 0; j < J; j++) {
            for (int p = 0; p < P; p++) {
                int resid = res_p[b][j + J * p];
                if (abs(resid) > 2) {
                    log_w[b] = -1e300;
                    break;
                }
            }
            if (log_w[b] <= -1e200) break;
        }
    }

    /* ---- Normalise weights and compute ESS ------------------------ */
    cleanup: ;
    double max_lw = -1e300;
    for (int b = 0; b < B; b++) {
        if (log_w[b] > max_lw) max_lw = log_w[b];
    }

    double sum_w = 0.0;
    for (int b = 0; b < B; b++) {
        if (log_w[b] > -1e200) sum_w += exp(log_w[b] - max_lw);
    }

    double w_final[B];
    double ess = 0.0;
    int n_alive = 0;

    if (sum_w > 0.0) {
        for (int b = 0; b < B; b++) {
            w_final[b] = (log_w[b] > -1e200) ?
                         exp(log_w[b] - max_lw) / sum_w : 0.0;
            ess += w_final[b] * w_final[b];
            if (w_final[b] > 0.0) n_alive++;
        }
        ess = (ess > 0.0) ? 1.0 / ess : 0.0;
    } else {
        for (int b = 0; b < B; b++) { w_final[b] = 0.0; }
        printf("WARNING: all particles dead\n");
    }

    printf("SIS complete: %d/%d live particles, ESS=%.1f\n",
           n_alive, B, ess);

    /* ---- Pack results into R objects ------------------------------ */
    SEXP tables_r = PROTECT(allocVector(VECSXP, B));
    for (int b = 0; b < B; b++) {
        SEXP tmp = PROTECT(allocMatrix(INTSXP, K, P));
        memcpy(INTEGER(tmp), tables[b], K * P * sizeof(int));
        SET_VECTOR_ELT(tables_r, b, tmp);
        UNPROTECT(1);
    }

    SEXP weights_r = PROTECT(allocVector(REALSXP, B));
    for (int b = 0; b < B; b++) { REAL(weights_r)[b] = w_final[b]; }

    SEXP ess_r = PROTECT(allocVector(REALSXP, 1));
    REAL(ess_r)[0] = ess;

    SEXP result = PROTECT(allocVector(VECSXP, 3));
    SET_VECTOR_ELT(result, 0, tables_r);
    SET_VECTOR_ELT(result, 1, weights_r);
    SET_VECTOR_ELT(result, 2, ess_r);

    /* Free working memory */
    for (int b = 0; b < B; b++) {
        free(tables[b]); free(row_p[b]);
        free(col_p[b]);  free(res_p[b]);
    }
    free(tables); free(row_p); free(col_p);
    free(res_p);  free(log_w);

    UNPROTECT(4);
    return result;
}

/* ------------------------------------------------------------------ */
/*  Helper: sum A_tilde[j + J*k'] for k' in [k_start, K)              */
/* ------------------------------------------------------------------ */
static int SumRange(int *A, int J, int j, int K, int k_start)
{
    int S = 0;
    for (int k = k_start; k < K; k++) { S += A[j + J * k]; }
    return S;
}

/* ------------------------------------------------------------------ */
/*  Original helper functions (unchanged)                               */
/* ------------------------------------------------------------------ */
static int Min2(int x1, int x2) { return (x1 <= x2) ? x1 : x2; }
static int Max2(int x1, int x2) { return (x1 >= x2) ? x1 : x2; }

static int Sum1(int row[], int m, int i)
{
    int S = 0;
    for (int a = i + 1; a < m; a++) { S += row[a]; }
    return S;
}

static int RandomInteger(int low, int high)
{
    if (low == high) { return low; }
    if (low > high) {
        printf("Error: RandomInteger l=%d > u=%d\n", low, high);
        return low;
    }
    double d = (double)rand() / ((double)RAND_MAX + 1.0);
    return low + (int)(d * (high - low + 1));
}

double MeanDouble(double vector[], int n)
{
    double S = 0.0;
    for (int i = 0; i < n; i++) { S += vector[i]; }
    return S / n;
}

double SDDouble(double vector[], int n)
{
    double mean = MeanDouble(vector, n);
    double S    = 0.0;
    for (int i = 0; i < n; i++) { S += pow(vector[i] - mean, 2); }
    return sqrt(S / n);
}

double CV2Double(double vector[], int n)
{
    return pow(SDDouble(vector, n), 2) /
           pow(MeanDouble(vector, n), 2);
}

int SumInt(int vector[], int n)
{
    int S = 0;
    for (int i = 0; i < n; i++) { S += vector[i]; }
    return S;
}
