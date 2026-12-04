with open('claude_sampler.c', 'r') as f:
    src = f.read()

# 1. Replace VECSXP allocation with flat INTSXP B*K*P
old1 = '  /* Output: B samples, each a J x K x P array stored col-major       */\n\n  /* theta[j + J*k + J*K*p] = theta_{jkp}                             */\n\n  SEXP ans = PROTECT(allocVector(VECSXP, B));'
new1 = '  /* Output: B x K x P integer array, stored as out[b + B*k + B*K*p]  */\n\n  /* Marginalised over j: n_kp[k,p] = sum_j N_{jkp}                   */\n\n  SEXP ans = PROTECT(allocVector(INTSXP, B * K * P));\n\n  int *out  = INTEGER(ans);\n\n  memset(out, 0, B * K * P * sizeof(int));'

assert old1 in src, "BLOCK 1 NOT FOUND: " + repr(src[src.find("Output"):src.find("Output")+200])
src = src.replace(old1, new1, 1)

# 2. Replace theta_b/th with n_kp accumulator
old2 = '    SEXP theta_b = PROTECT(allocVector(INTSXP, J * K * P));\n\n    int *th      = INTEGER(theta_b);\n\n    /* Initialise to 0 -- inactive cells (A_raw[j,k]=0) stay 0        */\n\n    memset(th, 0, J * K * P * sizeof(int));'
new2 = '    /* Per-sample accumulator: n_kp[k + K*p] = sum_j N_{jkp}          */\n\n    int n_kp[K * P];\n\n    memset(n_kp, 0, K * P * sizeof(int));'

assert old2 in src, "BLOCK 2 NOT FOUND"
src = src.replace(old2, new2, 1)

# 3. Replace write-back loop with accumulate loop
old3 = '      /* Convert N_{jkp} to theta_{jkp} = N_{jkp} / A_raw[j,k]       */\n\n      /* and store in output array                                       */\n\n      for (int i = 0; i < n_active; i++) {\n\n        int k   = active_k[i];\n\n        int a_jk = A_raw[j + J*k];\n\n        for (int p = 0; p < P; p++) {\n\n          th[j + J*k + J*K*p] = (a_jk > 0) ?\n\n            N_jkp[i + n_active*p] : 0;\n\n        }\n\n      }'
new3 = '      /* Accumulate N_{jkp} into n_kp (marginalise over j)             */\n\n      for (int i = 0; i < n_active; i++) {\n\n        int k = active_k[i];\n\n        for (int p = 0; p < P; p++) {\n\n          n_kp[k + K*p] += N_jkp[i + n_active*p];\n\n        }\n\n      }'

assert old3 in src, "BLOCK 3 NOT FOUND"
src = src.replace(old3, new3, 1)

# 4. Replace the marginalise stub + SET_VECTOR_ELT with write-out loop
old4 = '    /* marginalise over j to get n_kp = sum_j N_jkp */\n\n    \n\n\n\n\n\n    log_w_all[b] = log_w;\n\n    SET_VECTOR_ELT(ans, b, theta_b);\n\n    UNPROTECT(1);'
new4 = "    /* Write this sample's n_kp into flat output array                 */\n\n    for (int k = 0; k < K; k++) {\n\n      for (int p = 0; p < P; p++) {\n\n        out[b + B*k + B*K*p] = n_kp[k + K*p];\n\n      }\n\n    }\n\n    log_w_all[b] = log_w;"

assert old4 in src, "BLOCK 4 NOT FOUND"
src = src.replace(old4, new4, 1)

with open('claude_sampler.c', 'w') as f:
    f.write(src)

print("All 4 blocks patched successfully")
