# Small Area Estimation — Wentworth Division

## Project overview

SA1-level vote share estimation for the Wentworth federal electorate (NSW, Australia).
The current model is a Bayesian hierarchical multinomial model with hard polling place
margins and polling place effects, fitted by a purpose-built Gibbs sampler
(`analysis/sa1/mcem/gibbs_sa1.R`); see "Current model" below.

The earlier approaches documented further down (the MCEM with a multivariate random forest
M-step, SAEM, DEM, joint MAP, and the Stan models) are **superseded**. They are kept for
reference. `mcem_fit.RData` is a point estimate only: its variance components and intervals
are not valid (see the 4 December notes).

---

## Current model (as of 5 December 2026)

```
SA1 level:    eta_k  ~ N(Gamma' b(x_k), Sigma)
Cell level:   eta_jk = eta_k + delta_{v(j)} + beta_j + xi_jk
              beta_j ~ N(0, Tau)     polling place effect; fixed at 0 for postal and absent
              xi_jk  ~ N(0, Omega)
Counts:       Z_jk   ~ Multinomial(A_jk, softmax([eta_jk, 0]))
              sum_k Z_jkp = V_jp     exact (tables live on the transportation polytope)
```

- **Reference category is Teal** (parties reordered so Teal is last), not informal.
- **Priors:** flat on Gamma and delta; inverse-Wishart with P+1 d.f. on Sigma, Omega
  (prior mean 0.5^2 I) and Tau (prior mean 0.3^2 I).
- **Venue types:** 51 ordinary, 10 PPVC, 1 postal, 1 absent. Postal and absent are single
  division-wide tables, so each of those offsets rests on one table.
- **Reported quantity:** the realised SA1 share (sum of sampled table counts over polling
  places / n_k), not `softmax(eta_k)`.
- In `sa1.qmd` the notation is Gamma, beta_j, T; in the code it is `B`, `b`, `Tau`.

**Code.**

| File | Purpose |
|------|---------|
| `analysis/sa1/mcem/gibbs_sa1.R` | Sampler: `gs_data()`, `gibbs_sa1(dat, booth_effect = TRUE)` |
| `analysis/sa1/mcem/table_swap.c` (`.so`) | Exact 2x2 conditional table updates; build with `R CMD SHLIB` |
| `analysis/sa1/mcem/run_gibbs_real.R` | One chain per process: `Rscript run_gibbs_real.R surface chain [n_iter] [n_warmup] [thin] [tag]`; surface is `linear`, `spline` or `linspatial`, with suffix `_booth` to add polling place effects |
| `analysis/sa1/mcem/check_gibbs_recovery.R` | Simulation recovery check, no polling place effects |
| `analysis/sa1/mcem/check_gibbs_booth.R`, `check_gibbs_booth_recovery.R` | Simulation checks with polling place effects |
| `analysis/sa1/mcem/check_em_map.R` | How informative the booth totals are about Sigma and Omega |

**Fit reported in the paper** (`linear_booth`): 4 chains x 60,000 sweeps, 10,000 warm-up,
thin 20, linear surface in the 4 standardised covariates. Chains in
`mcem/gibbs_real/booth60k/`; summaries read by `sa1.qmd` are
`mcem/gibbs_real_booth60k_params.rds` and `mcem/gibbs_real_booth60k_summary.rds`. The
no-polling-place-effect comparison is `mcem/gibbs_real_summary.rds` (chains in
`mcem/gibbs_real/run20k/`, linear and spline). The script that builds these summary files
has not been identified; check before regenerating.

**Results (from the paper's results section and the summary files).**

- RMS posterior SD on the log-odds scale: Sigma 0.32 (95% 0.21 to 0.50), Omega 0.31
  (0.22 to 0.43), Tau 0.31 (0.26 to 0.38). Rhat for the RMS summaries 1.06, 1.09, 1.00;
  individual Omega elements reach about 1.3, so Sigma and Omega are not fully mixed.
- Venue offsets relative to Teal: postal LP +0.54; absent ALP +0.84, GRN +0.81.
- Median 95% interval width for realised SA1 shares (percentage points; uniform sampler ->
  model without polling place effects -> model with them): Teal 38 -> 53 -> 25,
  Liberal 37 -> 48 -> 32, Labor 18 -> 41 -> 20, Greens 14 -> 21 -> 14. With polling place
  effects the model is narrower than uniform in 98% of SA1s for Teal, 78% Liberal,
  46% Labor, 57% Greens.
- **Polling place effects are essential.** Without them Omega and Sigma inflate to RMS SDs
  of about 1.4 and 1.1 and every party's intervals are wider than uniform sampling.
- So the supportable claim is: narrower intervals than uniform sampling for Teal and
  Liberal, not for Labor or the Greens. The abstract and summary now say this.

**Caveats.** Sigma and Omega are weakly identified and prior-sensitive; residuals at polling
places are spatially clustered (more for Teal than Liberal). `linspatial_booth` chains
(60,000 sweeps; adds a thin-plate spline in SA1 centroid coordinates) were running on the
night of 4 December and had not been summarised.

**Why not the Burnside process for the table step.** It targets the uniform distribution on
feasible tables; the Gibbs step needs the multinomial-given-margins distribution, which is
far more concentrated. The 2x2 update redraws each sub-table from its exact conditional
(Fisher's noncentral hypergeometric), so it can move many votes and leave zeros, unlike the
+/-1 swap chain.

---

## State of the paper (5 December 2026)

- Sections added on 4 December: "Relation to the ecological inference problem" (`#sec-ei`,
  with `#sec-ei-analogues` on mixing problems in other fields and `#sec-ei-hierarchical` on
  the King / Rosen / Wakefield / Greiner-Quinn lineage); the hierarchical model section
  (`#sec-hierarchical`: Model, Quantities of interest, Relation to sampling from the
  feasible set, Sources of information, Computation, Results for Wentworth); and Appendix D
  on IPF (`#sec-ipf`). There is still no conclusion.
- The covariate list in the paper now has the four model covariates; no-religion and
  language are described as considered and set aside.
- **PDF render:** `PATH="/Library/TeX/texbin:$PATH" quarto render sa1.qmd --to pdf` from
  `analysis/sa1`; about 2 minutes, 45 pages, no warnings. Each render deletes the tracked
  `sa1.tex` and rewrites the tracked PDFs under `sa1_files/figure-pdf/`.
- **Appendices in PDF** are lettered by a raw `\appendix` block before Appendix A; the
  literal "Appendix X:" in each heading is HTML-only. Refer to appendices as
  `[Appendix @sec-...]`.
- **OJS chunks and non-HTML output.** Pandoc pre-scans the knitted file without recognising
  `{ojs}` fences; a long OJS chunk with blank lines then triggers spurious "Div ... unclosed"
  warnings. Each such chunk is followed by an empty raw-HTML block to prevent this. Add one
  after any new long OJS chunk.
- **HTML render** works and the Leaflet maps render (checked 5 December by serving
  `docs/` over HTTP in headless Chrome; OJS does not run from `file://`). The front matter
  lists `js/appendix-toc.html` under `include-after-body`, which does not exist, so Quarto
  reports an error about it although the HTML is still written.
- In kable tables with `escape = FALSE`, a bare `%` in a header breaks the LaTeX build.

---

## Model architecture (original form, before polling place effects)

Three-level hierarchical multinomial in log-odds / softmax parameterisation:

```
Level 1 (SA1 regression):
  eta_k   = g(X_k) + epsilon_k,   epsilon_k ~ N(0, Sigma)
  theta_k = softmax([eta_k, 0])

Level 2 (cell-level, polling place within SA1):
  eta_jk   = eta_k + delta_{v(j)} + xi_jk,  xi_jk ~ N(0, Omega)
  theta_jk = softmax([eta_jk, 0])

Level 3 (counts + additivity constraint):
  y_jk ~ Multinomial(theta_jk, n_jk)
  sum_k y_jkp = V_jp   (hard column margin — observed party totals per booth)
  sum_p y_jkp = n_jk   (hard row margin — observed SA1 turnout per booth)
```

**Index notation:** k = SA1s (433), j = booths/polling places (63), p = parties (7)

**Parties (P=7):** IND, GRN, ON, LP, ALP, Teal, + informal/spoiled (reference category)
Log-odds are P-1 = 6 dimensional, defined relative to informal.

**Parameters:**
- `g(X_k)` — MRF (or GAM) fitted mean at SA1 level
- `Sigma` — (P-1)×(P-1) SA1-level residual covariance
- `Delta` — (P-1)×n_venue_types venue-type offsets (ordinary = reference, zero)
- `Omega` — (P-1)×(P-1) cell-level (within-booth) noise covariance

**Venue types (4):** ordinary=1 (reference), ppvc=2, postal=3, absent=4

---

## Key data files

| Object | File | Description |
|--------|------|-------------|
| `A_raw` | `data/t_wentworth_mat_adjusted.RData` | 63×433 PRAE allocation matrix (booth × SA1); dense — median 128 active SA1s per booth; postal/pre-poll/absent cover 420–430 SA1s; 10,012 active (j,k) pairs of 27,279 total |
| `V_counts` | same RData | 63×7 observed vote counts by booth × party |
| `covars` | `common_data/Census/2021/SA1/sa1_all_covariates.fst` | Full SA1 covariate table (61849 rows, 51 cols) |
| `sa1_covariates` | `common_data/Census/2021/SA1/sa1_covariates_imputed.RData` | Imputed covariates for jewish/professional/noreligion |
| `sa1_indigenous_cov` | `common_data/Census/2021/SA1/SA1_INGP.csv` | SA1 indigenous population share (skip=10, slice(-1)) |
| `sa1_sf` | (in session) | sf object, 433 rows, SA1 code column is `SA1` (not `SA1_CODE21`) |

---

## Selected covariates

**4-predictor reduced model** (dropped sa1_no_religion, sa1_lanp):

```r
Z_with_intercept <- cbind(1,
  scale(tmp[, c("sa1_jewish", "sa1_professional",
                "Median_age_persons_G02", "sa1_indigenous")]))
```

Rationale:
- `sa1_jewish` + `sa1_no_religion` form a suppressor pair (r = −0.792); dropping `sa1_no_religion` improves generalisation
- `sa1_lanp` near-zero importance across all parties
- Reduced model CV WMSE = 0.04318 vs full model 0.04335
- `X_cov <- Z_with_intercept[, -1]` for Stan models (drop intercept column)

---

## Key R scripts

| File | Purpose |
|------|---------|
| `analysis/sa1/sa1.qmd` | Main analysis Quarto document |
| `analysis/sa1/mcem/mcem_sa1.R` | Main MCEM loop, E-step, M-step, `mcem_uncertainty()` |
| `analysis/sa1/mcem/fit_rf_mstep.R` | MRF M-step: `fit_rf_mstep()` — Multivar() joint fit across P-1 log-odds, k-fold CV grid search |
| `analysis/sa1/mcem/saem_sa1.R` | SAEM variant (decaying step-size SAEM) |
| `analysis/sa1/SamplingTables/burnside_contingency.R` | Burnside constrained table sampler (compiled .so) |
| `analysis/sa1/sa1_model_mrf.stan` | Full multivariate Stan model — sparse active-pair indexing, MRF empirical Bayes prior, non-centred Eta_k, direct multinomial likelihood |
| `analysis/sa1/sa1_model_mrf.R` | Data prep and fitting for sa1_model_mrf.stan |
| `analysis/sa1/teal_model.stan` | Scalar Stan model for Teal only — logit-normal Level 1/2, Binomial Level 3 |
| `analysis/sa1/teal_model.R` | Data prep, fitting, init, extract, and `plot_pp_check()` for teal models |
| `analysis/sa1/teal_model_gp.stan` | Teal model with additive HSGP prediction surface (4 × M=10 basis functions) |
| `analysis/sa1/mv_model.stan` | Multivariate Stan model (linear surface) — generalises teal_model.stan to all P parties |
| `analysis/sa1/mv_model_gp.stan` | Multivariate Stan model (additive HSGP surface) — shared rho_gp[D] across parties |
| `analysis/sa1/mv_model.R` | Data prep, init helpers, fit/diagnostics/extract/pp_check for mv_model.stan and mv_model_gp.stan |
| `analysis/sa1/mv_model_nocov.stan` | Multivariate Stan model with no SA1 covariates — global intercept `mu` only, SA1 random effects |
| `analysis/sa1/mv_model_fe.stan` | Multivariate Stan model with η_k as fixed effects — no cross-SA1 shrinkage, no Sigma |
| `analysis/sa1/map_sa1.R` | Joint MAP optimisation over η_k, η_{jk}, δ (~62,700 params, L-BFGS-B, analytical gradients) |
| `analysis/sa1/dem_sa1.R` | Deterministic EM: closed-form η_k update, booth-parallel MAP for η_{jk}, closed-form M-step |

---

## Compiled shared library (initialisation only)

```r
so_path <- here("analysis/sa1/SamplingTables/burnside_contingency.so")
dyn.load(so_path)
```

Must be loaded on every worker in a socket cluster:
```r
parallel::clusterExport(cl, "so_path")
parallel::clusterEvalQ(cl, dyn.load(so_path))
```

The Burnside constrained table sampler is used **only during initialisation** of the MCEM
(to get starting values for η_k from the data). The body of the MCEM E-step uses IPF,
not Burnside draws.

---

## MRF hyperparameters (calibrated on test data)

| Parameter | Value | Notes |
|-----------|-------|-------|
| `mtry` | 2 | CV-optimal; low due to small Q=4 |
| `nodesize` | 20 | Interior optimum; prevents overfitting at K=433 |
| `nsplit` | 0 | Exhaustive splits always win for K=433; fixed, not searched |
| `ntree` | 500 | Final fit; 200 for CV folds |
| `k_folds` | 5 | |

`nsplit=0` (exhaustive splits) is optimal at K=433 — random split approximations only help for large N.
Grid search is now `mtry × nodesize` only (nsplit fixed at 0 in `fit_rf_mstep.R` defaults).

---

## Parallelisation

```r
# E-step cluster (Burnside sampler)
cl <- parallel::makeCluster(24L)

# MRF M-step cluster (randomForestSRC)
cl_rf <- parallel::makeCluster(24L)
parallel::clusterEvalQ(cl_rf, library(randomForestSRC))
```

- macOS CRAN rfsrc lacks OpenMP; nthread is silently ignored — socket cluster is the effective parallel path
- Grid search: one config per worker, `nthread=1` per worker to avoid OpenMP contention
- Sequential fallback (no cl): `nthread = n_cores` per rfsrc call

---

## Running MCEM with MRF M-step

```r
fit <- mcem_sa1(
  A_raw         = A_raw,
  V_counts      = V_counts,
  Z             = Z_with_intercept,
  venue_type    = venue_type,
  n_venue_types = length(unique(venue_type)),
  M_schedule    = c(rep(5L, 200), rep(20L, 300), rep(100L, 400), rep(200L, 500)),
  n_cores       = 24L,
  use_mrf       = TRUE,
  rf_cl         = cl_rf,
  rf_params     = list(mtry_vals     = 2L,
                       nodesize_vals = 20L,
                       nsplit_vals   = 0L,
                       ntree         = 500L),
  plot          = TRUE
)
```

---

## MCEM uncertainty quantification

**Three uncertainty sources for θ_k** (in decreasing typical magnitude):

1. **SA1-level shrinkage** — how well demographics + data pin down SA1 k's mean; η_k ~ N(η̂_k, Σ)
2. **Parameter estimation** — uncertainty in the fitted surface, Δ, and covariance components
3. **Constraint / imputation** — spread of feasible tables given booth margins (Burnside)

**Two implementations in `mcem_uncertainty()`** (unified entry point, `level` arg):

```r
# Option A: sources (1)+(3) — cheap, fixes the main bug
unc <- mcem_uncertainty(fit, A_raw, V_counts, Z, venue_type, n_venue_types,
                        level = "shrinkage", n_rep = 200L, cl = cl, so_path = so_path)

# Option B: sources (1)+(2)+(3) — gold standard, expensive
unc <- mcem_uncertainty(fit, A_raw, V_counts, Z, venue_type, n_venue_types,
                        level = "bootstrap", n_rep = 200L,
                        mcem_args = list(M_schedule = c(rep(10L,10), rep(50L,10), rep(200L,15)),
                                         n_cores = 24L))
```

**Key design decisions:**
- `mcem_uncertainty_shrinkage()`: each replicate draws η_k ~ N(η̂_k, Σ) (source 1) then runs ONE E-step (M=1) to re-impute latent tables (source 3). M=1 is deliberate — averaging M draws would shrink the imputation variability by √M.
- `mcem_uncertainty_bootstrap()`: simulates a complete synthetic dataset via `simulate_dataset()` (draw η_k, η_{jk}, then multinomial counts) then refits the full MCEM. Embarrassingly parallel across replicates.
- **The bug fixed**: naive MI held parameters fixed and varied only E-step draws — missing source (1), the dominant term for poorly-identified SA1s (those covered only by large postal/absent booths).
- Output: `list(draws, theta_mean, theta_sd, theta_lo, theta_hi)` via `pool_ci()`, using 2.5%/97.5% quantiles.

---

## Stan models

### sa1_model_mrf.stan (full multivariate — MRF empirical Bayes prior)

- **Prior:** MRF fitted values `fit$Eta_k` passed as `Eta_prior` (fixed data — empirical Bayes prior mean)
- **Parameterisation:** Non-centred `z_k ~ N(0,I)`, `Eta_k = Eta_prior + L_full * z_k`
- **Likelihood:** Direct multinomial — `pi_j = sum_k w_{jk} * softmax(Eta_k + delta_v)`, `V_j ~ multinomial(pi_j)`. No outer products.
- **Sparse indexing:** 10,012 active (j,k) pairs only; `w_jk`, `v_n` precomputed in `transformed data`
- **Warm start:** `make_mrf_stan_init()` decomposes `fit$sigma` into L_Sigma + sigma_tau; z_k = 0

### teal_model.stan (scalar Teal only — linear surface)

Non-centred Level 1/2, Binomial Level 3. ~10,450 parameters.

**Fitted results (teal_fit in session):**
- omega ≈ 1.57 logit (large — absorbs within-booth heterogeneity)
- Venue offsets: PPVC ≈ 0, postal −0.35, absent −0.85 logit
- y_rep SD ≈ 6 votes, 100% coverage

### teal_model_gp.stan (scalar Teal — additive HSGP)

Additive GP: `intercept + f1(x1) + ... + f4(x4)`. Matern 3/2, M=10 basis per covariate.
Warm-start: `make_teal_gp_stan_init(stan_data_gp, teal_fit_linear = teal_fit)`.

### mv_model.stan (multivariate linear — all parties)

~62,766 parameters. Level 1: `Eta_k ~ multi_normal(X * Beta, Sigma)`.

```r
stan_data <- prepare_mv_stan_data(A_raw, V_counts, Z_with_intercept, venue_type)
init_fn   <- make_mv_stan_init(stan_data, mcem_fit = fit)
mv_fit    <- fit_mv_linear(stan_data, init = init_fn)
```

### mv_model_gp.stan (multivariate additive HSGP)

Shared length-scales `rho_gp[D]` across parties; party-specific amplitudes `alpha_gp[D, P-1]`.

```r
stan_data_gp <- prepare_mv_gp_stan_data(A_raw, V_counts, X_cov, venue_type)
mv_gp_fit    <- fit_mv_gp(stan_data_gp, init = make_mv_gp_stan_init(stan_data_gp, mv_linear_fit = mv_fit))
```

### mv_model_nocov.stan (multivariate — no covariates)

Drops `X`, `Beta`; replaces with global intercept `mu` (P-1 vector). SA1 random effects (Sigma) still present.
Data: remove `X`, `Q`, `sigma_beta`, `sigma_Sigma`; add `sigma_mu = 2.0`.

### mv_model_fe.stan (multivariate — fixed effects)

Drops the entire Level 1 random-effects structure (mu, z_k, L_Sigma, sigma_tau). `Eta_k` declared directly as K×(P-1) free parameters with `to_vector(Eta_k) ~ normal(0, sigma_eta)`.

**Identification geometry finding (from fitting fe_fit):**
- Median 90% CI width on Teal = 73.8 pp — nearly the full range. Fixed effects posterior is essentially the σ_eta=2.0 prior for most SA1s.
- Best-identified SA1s (max booth weight ~15–25%): CI width still ~50 pp.
- **Conclusion:** cross-SA1 shrinkage (Sigma) does essentially all identification work. Raw booth-allocation data cannot meaningfully distinguish individual SA1 vote shares without pooling.

Data:
```r
stan_data_fe <- stan_data_mv[c("J","K","P","N_active","n_venue_types",
                                "active_j","active_k","A_jk","V","n_j",
                                "venue_type","n_k","sigma_Omega","sigma_delta")]
stan_data_fe$sigma_eta <- 2.0
```

---

## Joint MAP optimisation (`map_sa1.R`)

Treats η_k, η_{jk}, δ as ~62,700 free parameters with Gaussian regularisation; Σ and Ω fixed from MCEM.
Objective: multinomial log-lik + Level 2 Gaussian prior + Level 1 Gaussian prior (MRF prior mean).
All gradients vectorised via `rowsum()`. Caching closure so fn/gr share one evaluation per L-BFGS step.

```r
map_data <- prepare_map_data(A_raw, V_counts, fit$Eta_k, venue_type)
map_fit  <- fit_map_sa1(map_data, Sigma = fit$sigma, Omega = fit$omega, Delta_init = fit$Delta)
est      <- extract_map_estimates(map_fit)
```

Gradient verification: `check_map_gradient(map_data, fit$sigma, fit$omega)` — max abs error should be < 1e-4.

---

## Deterministic EM (`dem_sa1.R`)

Replaces stochastic Burnside E-step with two analytical updates. Faster than MCEM; no sampler; loses hard margin constraint.

**E-step (1) — closed-form η_k update:**
$$\hat\eta_k = (\Sigma^{-1} + n_k^\text{act}\,\Omega^{-1})^{-1}[\Sigma^{-1} g(X_k) + \Omega^{-1} S_k]$$
where $S_k = \sum_{n: k(n)=k}(\eta_{jk}^{(n)} - \delta_{v(n)})$. Precision matrices precomputed per unique $n_k^\text{act}$.

**E-step (2) — booth-parallel MAP for η_{jk}:** Booths are independent given fixed η_k. J=63 small L-BFGS-B problems, optionally dispatched via `parLapply`.

**M-step (closed form):** Δ_v = column mean of (η_{jk} − η_k[k(n)]) per venue; Ω = `crossprod(resid_n)/N_active`; Σ = `cov.wt(η_k − g(X_k), wt=n_k, method="ML")$cov`. Optional MRF re-fit via `update_mrf = TRUE`.

```r
dem_data <- prepare_dem_data(A_raw, V_counts, fit$Eta_k, venue_type)
dem_fit  <- dem_sa1(dem_data, Sigma_init = fit$sigma, Omega_init = fit$omega,
                    Delta_init = fit$Delta, max_iter = 50L)
est      <- extract_dem_estimates(dem_fit)
plot_dem_history(dem_fit)
```

---

## IPF E-step justification (now Appendix D of sa1.qmd, `#sec-ipf`)

**Correction (4 December 2026).** The claim below that the IPF table *coincides with* the
conditional expectation of the cell counts is wrong; it is a large-sample approximation.
Counterexample: rows of 3 and 2 voters with support probabilities 0.8 and 0.3 and 3 votes
observed give 2.4 by IPF against an exact conditional mean of 2.58. Appendix D states the
corrected result and explains why a single fitted table cannot support estimation of Sigma
and Omega.

**Proposition (Ireland & Kullback 1968):** Fix booth j. The table M* minimising the
I-divergence from the seed π_{kp} = n_{jk}·θ_{jkp} subject to the observed margins
(row sums n_{jk}, column sums V_{jp}) is unique, obtained by IPF, and coincides with the
conditional expectation E[y_{jk} | θ_{jk}, V_{j·}, n_{j·}].

Key points:
- **I-projection ≠ Euclidean projection.** Cell counts are multinomial, so the correct
  projection is the I-divergence minimiser — not the squared-distance minimiser
  (which would be the Gaussian conditional mean). IPF computes the right one.
- **Csiszár (1975):** the I-projection onto a convex constraint set satisfies a
  Pythagorean identity w.r.t. KL divergence, analogous to Euclidean projection.
- **BAN property:** the IPF estimates are best asymptotically normal.
- **Implication for MCEM vs DEM:** both use IPF to compute the conditional mean as the
  E-step sufficient statistic. The Burnside sampler is used only in initialisation, not
  in the EM body. The DEM differs from MCEM in its η_k and η_{jk} update equations,
  not in how the cell-count conditional expectation is computed.

References: Deming & Stephan (1940) — IPF algorithm; Ireland & Kullback (1968) —
I-projection, existence, uniqueness, convergence, BAN; Csiszár (1975) — geometric theory.

---

## Key model decisions and findings

- **Dense PRAE allocation** makes Stan HMC prohibitive in the naive formulation; MCEM is the right approach for the full multivariate model
- **MRF advantages over GAM:** trees plateau at leaf means (no boundary extrapolation); emergent smoothness from ensemble averaging; cleaner Sigma estimates
- **PRAE flat baseline:** `B_mat %*% Y` where `B_mat = t(sweep(A_raw, 2, n_k, "/"))` — maximum-entropy ecological inference baseline
- **Diaconis-Howes tight-smooth result:** g(θ_{kp}|X_k) is identified entirely by between-booth variation; covariate estimates are robust despite within-booth allocation uncertainty
- **Three-way identification tension:** Sigma, Delta, and g(X_k) GOF all compete for the same variation
- **Fixed effects identification geometry:** 90% CI widths average 73.8 pp (Teal) without shrinkage — Sigma does essentially all the identification work; raw booth-allocation data barely constrains individual SA1s
- **initialiseEta** accumulates raw Burnside cell counts across booths before converting to log-odds (avoids nonlinear averaging error)
- **Venue effects (Teal scalar model):** absent −0.85 logit, postal −0.35, PPVC ≈ 0
- **MRF vs Stan/GP scatter:** divergence is likelihood-driven (full multinomial vs scalar Binomial), not model-structure driven; linear vs GP Stan scatter is tight on the diagonal
- **sa1_model_mrf.stan double-use-of-data:** MCEM fitting used V_counts, V_counts re-enters as likelihood — CIs slightly too tight; impact modest given diffuse per-SA1 signal

---

## Session notes, 4 December 2026 (conference PDF push)

**State of the paper.** `analysis/sa1/sa1.qmd` renders to PDF (`docs/analysis/sa1/sa1.pdf`).
Render with `PATH="/Library/TeX/texbin:$PATH" quarto render sa1.qmd --to pdf` from `analysis/sa1`.
OJS chunks are wrapped in `content-visible when-format="html"`; PDF gets `kable` tables and
static `ggplot`/`sf` maps. (As at the afternoon of 4 December the hierarchical-model section
was a stub; it has since been written. See "State of the paper" near the top.)

**Machines.** The laptop (M1 Max, 10 cores) has no `cmdstanr` for R 4.7 and no CmdStan 2.38;
the compiled Stan binaries in `analysis/sa1/` were built elsewhere. Stan fits saved in June were
never written to disk.

**Shared inputs.** `analysis/sa1/prep_model_data.R` builds `model_data_bundle.rds`
(A_raw, V_counts in original column order, Z_with_intercept, venue_type).

**Column order of the current MCEM fit.** `mcem_fit.RData` was fitted with Teal as the last
(reference) column: IND, GRN, ON, LP, ALP, INF, Teal. `fit$Theta_k` has no column names.
`fit$Eta_k` is the random-forest fitted surface (OOB predictions), so `Theta_k` is a pure
covariate prediction, and `fit$sigma` is small (diagonal about 0.007 to 0.017).

**`mcem_uncertainty_shrinkage()` discards its E-step.** It returns only
`softmax(Eta_k + N(0, Sigma))`. Regenerated draws: `mcem/regen_uncertainty_shrinkage.R` ->
`mcem/mcem_uncertainty_shrinkage.RData` (also keeps the margin-constrained imputed shares).

**Interval widths for Teal (median 95% width across SA1s, percentage points).**
MCEM shrinkage draw 6, MCEM constrained imputation 8, uniform (Burnside) sampler 37,
Stan scalar Teal model 66 (realised share) / 70 (`inv_logit(alpha_k)`).
The MCEM intervals exclude parameter uncertainty. The Stan Teal model is *wider* than the
uniform sampler, so it does not support the abstract's "tighter credible bounds" claim.

**Stan Teal model, refit 4 Dec.** 4 chains x (1000 + 1000), adapt_delta 0.95, CmdStan 2.38:
4.3 to 6.5 minutes per chain on the laptop, no divergences, max rhat 1.005.
sigma 0.83 (95% 0.06 to 1.81), omega 1.56, venue offsets PPVC -0.09, postal -0.35, absent -0.85.
`theta_k = inv_logit(alpha_k)` is a latent ordinary-venue share: its turnout-weighted mean is
0.333 against an observed 0.355. The realised SA1 share is the turnout-weighted mean of
`theta_jk` (reproduces 0.355). Outputs in `analysis/sa1/stan_output/`; rerun with
`analysis/sa1/run_teal_stan.R` (needs cmdstanr).

**The IPF-based MCEM does not estimate Sigma or Omega (found 4 Dec).** `estep()` in
`mcem_sa1.R` never uses Sigma, and averaging M IPF tables removes the cell noise, so both
"variance components" only measure how far IPF moves the surface to hit the margins.
In simulation (`mcem/check_sigma_recovery.R`) estimated Sigma SD stays near 0.1 whether the
truth is 0.11 or 1.1, and the shrinkage intervals cover the true SA1 share 14-22% of the time.
Treat `mcem_fit.RData` as a point estimate only; do not report its intervals or the bootstrap.

**Replacement: `mcem/gibbs_sa1.R` (+ `mcem/table_swap.c`, build with `R CMD SHLIB`).**
Full Gibbs sampler with hard booth margins: integer tables updated by exact 2x2 conditional
moves in C, cell effects by elliptical slice sampling, SA1 effects by conjugate draw plus a
non-centred slice move, and B (linear surface), Sigma, Omega, delta sampled with
inverse-Wishart / flat priors plus rescaling Metropolis moves. About 0.07 s per sweep.
Recovery check (`mcem/check_gibbs_recovery.R`, 6000 sweeps, one dataset per scenario):
95% intervals for realised SA1 shares cover the truth 91-98% of the time; posterior Sigma and
Omega track the truth but are pulled toward the prior (SD 0.5) and the chains are not fully
mixed at 6000 sweeps. A single-draw SAEM wrapper around the same sampler collapsed (Sigma
drifts to zero), because the booth totals move the EM update only 2-10% per step
(`mcem/check_em_map.R`). On the real data, with the old RF surface held fixed, that EM map
points to an SA1-level SD of roughly 1 or more, not 0.1. Since run on the real data, with
polling place effects added; see "Current model" near the top.

**Where the old MCEM spends its time.** At M = 200 the E-step is about 22 s sequential
against about 1 s for the M-step; IPF (`weighted_table_sample`) is about two thirds of the
E-step and `softmax_rows` about a fifth.

**Burnside coverage of MCEM point estimates.** 93% of SA1-party cells overall; LP 81%, GRN 86%,
ALP 88%, Teal 98%.

---

## Output

```r
save(fit, file = here("analysis/sa1/mcem/mcem_fit.RData"))
```

`fit` contains: `Theta_k` (433×7), `Eta_k` (433×6), `Delta` (6×4), `sigma` (6×6), `omega` (6×6), `y_kp`, `history`
