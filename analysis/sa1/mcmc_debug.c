
#include <R.h>
#include <Rinternals.h>
#include <stdlib.h>
#include <stdio.h>

static inline int rand_int(int n) { return (int)(unif_rand() * n); }

SEXP mcmc_table_debug(SEXP tab_in, SEXP n_iter_in, SEXP thin_in) {
    SEXP dim = getAttrib(tab_in, R_DimSymbol);
    int nr = INTEGER(dim)[0];
    int nc = INTEGER(dim)[1];
    int n_iter = asInteger(n_iter_in);
    int thin   = asInteger(thin_in);
    int n_samp = n_iter / thin;

    Rprintf("nr=%d nc=%d n_iter=%d thin=%d n_samp=%d\n", nr, nc, n_iter, thin, n_samp);
    Rprintf("output size = %lld\n", (long long)n_samp * nr * nc);

    int *tab = (int*) malloc(nr * nc * sizeof(int));
    for (int i = 0; i < nr * nc; i++) tab[i] = INTEGER(tab_in)[i];

    SEXP out = PROTECT(allocVector(INTSXP, (R_xlen_t)n_samp * nr * nc));
    int *out_ptr = INTEGER(out);

    GetRNGstate();
    int s = 0;
    for (int iter = 1; iter <= n_iter; iter++) {
        int r1 = rand_int(nr); int r2 = rand_int(nr-1); if (r2>=r1) r2++;
        int c1 = rand_int(nc); int c2 = rand_int(nc-1); if (c2>=c1) c2++;
        int delta = (unif_rand() < 0.5) ? 1 : -1;
        int i11=r1+nr*c1, i12=r1+nr*c2, i21=r2+nr*c1, i22=r2+nr*c2;
        int v11=tab[i11]+delta, v12=tab[i12]-delta, v21=tab[i21]-delta, v22=tab[i22]+delta;
        if (v11>=0 && v12>=0 && v21>=0 && v22>=0) {
            tab[i11]=v11; tab[i12]=v12; tab[i21]=v21; tab[i22]=v22;
        }
        if (iter % thin == 0) {
            R_xlen_t base = (R_xlen_t)s;
            if (s < 3) Rprintf("  saving s=%d base=%lld\n", s, (long long)base);
            for (int cc = 0; cc < nc; cc++)
                for (int rr = 0; rr < nr; rr++)
                    out_ptr[base + (R_xlen_t)n_samp*rr + (R_xlen_t)n_samp*(R_xlen_t)nr*cc] = tab[rr + nr*cc];
            s++;
        }
    }
    PutRNGstate();
    free(tab);

    SEXP outdim = PROTECT(allocVector(INTSXP, 3));
    INTEGER(outdim)[0] = n_samp;
    INTEGER(outdim)[1] = nr;
    INTEGER(outdim)[2] = nc;
    setAttrib(out, R_DimSymbol, outdim);
    UNPROTECT(2);
    return out;
}

