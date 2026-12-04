with open('claude_sampler.c', 'r') as f:
    src = f.read()

# ── Block 1: Replace VECSXP output allocation with flat INTSXP B*K*P ──────────
old1 = (
    '  /* Output: B samples, each a J x K x P array stored col-major       */\n'
    '  /* theta[j + J*k + J*K*p] = theta_{jkp}                             */\n'
    '  SEXP ans = PROTECT(allocVector(VECSXP, B));'
)
new1 = (
    '  /* Output: flat B x K x P integer array out[b + B*k + B*K*p]        */\n'
    '  /* Marginalised over j: n_kp[k,p] = sum_j N_{jkp}                   */\n'
    '  SEXP ans = PROTECT(allocVector(INTSXP, B * K * P));\n'
    '  int *out  = INTEGER(ans);\n'
    '  memset(out, 0, B * K * P * sizeof(int));'
)
assert old1 in src, "BLOCK 1 NOT FOUND:\n" + repr(src[src.find('Output:'):src.find('Output:')+300])
src = src.replace(old1, new1, 1)

# ── Block 2: Replace theta_b / th allocation with n_kp accumulator ────────────
old2 = (
    '    SEXP theta_b = PROTECT(allocVector(INTSXP, J * K * P));\n'
    '    int *th      = INTEGER(theta_b);\n'
    '    /* Initialise to 0 -- inactive cells (A_raw[j,k]=0) stay 0        */\n'
    '    memset(th, 0, J * K * P * sizeof(int));'
)
new2 = (
    '    /* Per-sample accumulator: n_kp[k + K*p] = sum_j N_{jkp}          */\n'
    '    int n_kp[K * P];\n'
    '    memset(n_kp, 0, K * P * sizeof(int));'
)
assert old2 in src, "BLOCK 2 NOT FOUND:\n" + repr(src[src.find('theta_b'):src.find('theta_b')+200])
src = src.replace(old2, new2, 1)

# ── Block 3: Replace write-back (th[j+J*k+...]) with accumulate into n_kp ─────
old3 = (
    '      /* Convert N_{jkp} to theta_{jkp} = N_{jkp} / A_raw[j,k]       */\n'
    '      /* and store in output array                                       */\n'
    '      for (int i = 0; i < n_active; i++) {\n'
    '        int k   = active_k[i];\n'
    '        int a_jk = A_raw[j + J*k];\n'
    '        for (int p = 0; p < P; p++) {\n'
    '          th[j + J*k + J*K*p] = (a_jk > 0) ?\n'
    '            N_jkp[i + n_active*p] : 0;\n'
    '        }\n'
    '      }'
)
new3 = (
    '      /* Accumulate N_{jkp} into n_kp (marginalise over j)             */\n'
    '      for (int i = 0; i < n_active; i++) {\n'
    '        int k = active_k[i];\n'
    '        for (int p = 0; p < P; p++) {\n'
    '          n_kp[k + K*p] += N_jkp[i + n_active*p];\n'
    '        }\n'
    '      }'
)
assert old3 in src, "BLOCK 3 NOT FOUND:\n" + repr(src[src.find('Convert'):src.find('Convert')+400])
src = src.replace(old3, new3, 1)

# ── Block 4: Replace marginalise stub + SET_VECTOR_ELT with write-out loop ────
old4 = (
    '    } /* end polling place loop */\n'
    '\n'
    '\n'
    '    \n'
    '\n'
    '    log_w_all[b] = log_w;\n'
    '    SET_VECTOR_ELT(ans, b, theta_b);\n'
    '    UNPROTECT(1);'
)
new4 = (
    '    } /* end polling place loop */\n'
    '\n'
    '    /* Write this sample\'s n_kp into flat output array                 */\n'
    '    for (int k = 0; k < K; k++) {\n'
    '      for (int p = 0; p < P; p++) {\n'
    '        out[b + B*k + B*K*p] = n_kp[k + K*p];\n'
    '      }\n'
    '    }\n'
    '    log_w_all[b] = log_w;'
)
assert old4 in src, "BLOCK 4 NOT FOUND:\n" + repr(src[src.find('end polling'):src.find('end polling')+300])
src = src.replace(old4, new4, 1)

with open('claude_sampler.c', 'w') as f:
    f.write(src)

print("All 4 blocks patched successfully.")
