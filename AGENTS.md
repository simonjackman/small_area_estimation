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

**Working from another machine:** see `HANDOFF.md` (inputs that are not in git, software and
fonts, syncing through iCloud and GitHub, and the render-and-publish checklist).

---

## Reported model changed on 6 December 2026: renter share replaces Indigenous share

**This section supersedes the covariate list, file names and numbers further down wherever they conflict.**

- **Covariates of the reported fit:** Jewish share, professional share, median age, **renter share**
  (`sa1_rent`), standardised. Indigenous share is dropped (zero in the median SA1, above 3% in 17 SA1s;
  no coefficient excludes zero once renter share is in).
- **Chains:** `mcem/gibbs_real/overnight/swap_chain*.rds` (4 x 60,000, prior SD 0.5), written by
  `mcem/run_gibbs_variant.R` (args: tag chain surface booth prior_sd covset; covset `swap`).
  Prior grid `swap_psd{0.125,0.25,1.0,2.0}_chain*` (3 chains each); no polling place effects
  `swap_nobooth_chain*`. `run_gibbs_real.R` and `model_data_bundle.rds` still describe the OLD
  (Indigenous) model; the earlier fit is `gibbs_real/booth60k/`.
- **Summaries read by `sa1.qmd` and the slides** are all built by
  `Rscript analysis/sa1/mcem/build_reported_summaries.R` (about 2 minutes): `mcem/reported_params.rds`,
  `reported_summary.rds`, `reported_nobooth.rds`, `reported_prior_profile.rds`,
  `reported_prior_sensitivity.rds`, `reported_surface_decomp.rds`,
  `reported_covariate_sensitivity.rds`, and `analysis/sa1/model_data_bundle_reported.rds` (design matrix).
- **Results (prior SD 0.5):** RMS SDs Sigma 0.37, Omega 0.33, Tau 0.28 (Rhat about 1.2 for Sigma, Omega).
  Median widths Teal 27, LP 29, ALP 22, GRN 14 (uniform 38, 37, 18, 14); narrower than uniform in
  99 / 90 / 37 / 57% of SA1s. Without polling place effects: 46, 47, 35, 21 (not converged).
- **Prior dependence (the main caveat).** Sigma and Omega track their prior over SD 0.125 to 2
  (Sigma 0.11 -> 0.96). Median Teal width 16, 20, 27, 36, 54; LP 16, 23, 29, 42, 57. At prior SD 1
  only Teal is still narrower than uniform (70% of SA1s); at 2, no party. "Narrower than uniform"
  holds for the adopted prior, not for the data.
- **Point estimates do not depend on the prior** (SD across SA1s Teal about 11, LP 19 at every
  setting; correlations >= 0.97 with the reported fit) because they follow the covariate surface:
  the surface alone explains 94% or more of the variance of the posterior means.
- **But they depend on the covariates.** Against the old Indigenous-share fit: correlations Teal 0.97,
  LP 0.93, ALP 0.90, GRN 0.72; 45% of SA1s move by more than 5 points for LP. Five covariates
  (both) is close to the reported fit; ten covariates overfit (correlations 0.65 to 0.88).
- **Rerun under the new covariates (evening of 6 December; `mcem/reported_checks.rds`, chains
  `overnight/swap_{ppvconly,spatialpen,b}_chain*`):** PPVC-only effects (`GS_BFREE=ppvc`): Sigma 0.87,
  Omega 1.26 (not converged), widths Teal 55, LP 49, ALP 36, GRN 21. Penalised spatial + effects:
  Sigma 0.26, Omega 0.29, Tau 0.23, widths 22 / 24 / 18 / 13 (narrower for every party; still not
  adopted, see caveat three). Effect vs mean SA1 residual correlation: election day 0.59 to 0.82;
  9 PPVCs 0.09 to 0.86 with very wide intervals (the old "PPVC about zero" no longer holds).
  `swap_b` repeats the reported fit keeping polling place effect means (widths 26 / 29 / 21 / 15).
- **Spatial recovery simulation under the new covariates (night of 6 December;
  `mcem/check_spatial_recovery_reported.R`, `summarise_spatial_recovery_reported.R` ->
  `mcem/reported_spatial_recovery.rds`; 4 replicates x 2 scenarios x 2 fits x 2 chains of 40,000).**
  Truth with spatial structure: adding the penalised surface is better on every count (widths 5 to 11
  points narrower, coverage >= 96%, lower RMSE in 15 of 16). Truth without: it still narrows by 2 to 5
  points, no accuracy gain, Sigma understated (0.25 vs 0.39), coverage about 3 points lower (ALP 90%,
  Teal 92%). Real-data narrowing (1 to 5 points) looks more like the no-structure case. Decision:
  spatial surface NOT adopted; caveat three, the conclusion and the Caveats slide say why.
- **Still not rerun:** unpenalised spatial fit, postal-prior and pre-poll checks, booth recovery
  simulations.
- **Slides are published** at https://jackman-asqps2026.netlify.app (record in
  `analysis/sa1/slides/_publish.yml`). Republish with
  `quarto publish netlify analysis/sa1/slides/sa1_slides.qmd --no-prompt --no-browser`.
- Spatial terms: unpenalised did not help; penalised narrowed LP only, and a recovery simulation
  showed narrowing without better accuracy. Spatial surface without polling place effects leaves
  Omega near 2. Not adopted.
- Paper additions on 6 December: "Sensitivity to the prior" (fig-hm-prior-profile), tbl-hm-decomp,
  "Sensitivity to the covariates" (tbl-hm-covsens); Table of widths has prior SD 0.25 / 0.5 / 1 columns.
- Two assistant sessions edited `sa1.qmd` concurrently on 4 to 6 December; check `git log` before
  assuming a change is absent.

---

## Session notes, 6 to 7 December 2026 (slides, HTML paper, publishing)

- **Both documents read the `reported_*.rds` summaries** (renter-share model). `reported_nobooth.rds`
  is written by `build_reported_summaries.R` only when `swap_nobooth_chain*.rds` exist (they do,
  since 18:28 on 6 December); without it neither document renders.
- **HTML paper is published** at https://jackman-sa1.netlify.app (record in `analysis/sa1/_publish.yml`).
  Republish from `analysis/sa1` with
  `PATH="/Library/TeX/texbin:$PATH" quarto publish netlify sa1.qmd --no-prompt --no-browser`
  (re-renders HTML and PDF, about 2 minutes; `--no-prompt` fails without the publish record).
  The slides' address is `.netlify.app`; `.netlify.com` returns 404.
- **Interactive figures in the HTML paper** (`#sec-hm-results`): `fig-hm-widths`, `fig-hm-map`,
  `fig-hm-vs-prae` are OJS plots with a party selector and rollovers; the static ggplot versions
  sit in `content-visible when-format="pdf"` blocks with `eval: !expr knitr::is_latex_output()`.
  Data come from chunk `hm-ojs-data` (`ojs_define(hm_geojson, hm_est)`); helpers are prefixed
  `hm` (`hmScatter`, `hmMap`, `hmWithTip`) to avoid clashing with the paper's other OJS names.
  HTML shows one party at a time; SA1s with turnout of 20 or fewer are grey on the HTML maps.
  `fig-hm-prior-profile` is still static. Rollovers not checked by hovering; Safari not checked.
- **Maths in kable tables with `escape = FALSE`** is raw HTML, which Pandoc does not scan for
  `$...$`. `hm_math()` (chunk `tbl-hm-variance`) emits `<span class="math inline">` for HTML.
- **KaTeX accents** in the HTML paper are drawn with the body font (Source Serif Pro), so hats
  printed inside the letter in every browser, not only Safari. `analysis/sa1/accent-hack-hats.html`
  (replaces the shared `js/accent-hack.js`, which only matched hats over x-height letters) raises
  hats by 0.404em, lowers tildes by 0.03em and moves tildes over upright bold left by 0.16em;
  constants at the top of the file. Checked in Chrome only.
- **Checking a figure in the long HTML paper:** headless Chrome screenshots do not follow an
  anchor or a scroll; inject a script into a copy that pins the element (`position: fixed; top: 0`)
  on a `setTimeout`, and read diagnostics back with `--dump-dom`.
- **Paper additions:** paragraph in `#sec-hm-vs-sampling` stating SMH as the restriction zero
  covariate slopes and Sigma = Omega = 0, with delta, beta_j and T unrestricted (they cancel from
  the table distribution), on the boundary of the parameter space; the uniform distribution is
  not nested. Paragraph and chunk `smh-dispersion` in `#sec-sampler-assumptions`: turnout-weighted
  SD of formal-vote share across polling places against the PRAE across SA1s (Teal 6.6 vs 3.5,
  Liberal 12.4 vs 8.1, Labor 4.9 vs 3.3, Greens 4.5 vs 2.7); the PRAE there is rebuilt from the
  allocation matrix, not read from `plotData_smh.RData`. Feller is cited as ch. II, sec. 5
  (section confirmed from an online copy, not the printed book).
  `chatterjeeFluctuations2014` is in the bib but cited only on the slides.
- **Slides (now 19 counted slides plus backups).** Deck CSS additions in the header style block:
  `.reveal-viewport` painted navy (scroll view, R key or window under 435px, and print view
  showed the dark theme's #191919); `.cards` on a `.columns` block and `.card` on a single
  `.column` outline columns as cards. Content added: SMH / uniform slide rewritten around
  deals vs tables and exchangeability, with a toy example (two SA1s of 10 voters, 10 Teal
  ballots: 5 / 5 split 34% under SMH, 9% uniform; 10 / 0 split 0.0005% and 9%; hard-coded);
  model slide has the realised-share formula, "two-way model" label, partial pooling and the SMH
  restriction; selection rationale for polling place effects; polytope gloss; Laplace / Keynes
  bullet on the PRAE slide (Keynes attribution from memory); particles row and references on the
  Maxwell-Boltzmann / Bose-Einstein backup slide (fermions follow Fermi-Dirac, a third rule).
- **Published deck checked 7 December** in headless Chrome with a fresh profile: maps and plots
  are inline SVG (no tiles); Source Sans Pro is embedded, and loads when the installed copy is
  blocked; IBM Plex Sans (Google Fonts) and MathJax (jsDelivr) need the network. Not tested:
  Windows, Safari, Internet Explorer (will not work), rollovers.
- `quarto publish` uses the file on disk; unsaved editor changes are not included.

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

**Postal prior sensitivity check (run 5 December; chains finished 14:37).**

- Result, N(0.15, 0.10^2): postal LP offset 0.47 (0.38 to 0.55) against 0.54 flat; Sigma,
  Omega, Tau RMS SDs 0.33, 0.30, 0.32 (unchanged); median widths Teal 24.8, LP 30.5,
  ALP 19.8, GRN 14.8 against 24.7, 32.1, 20.2, 14.5. No material change; the LP difference
  (5%) is within the spread across chains (per-chain LP medians 28 to 32).
- Result, N(0.15, 0.02^2): offset forced to 0.18, but **the four chains did not converge**
  (Rhat: Sigma 2.5, Omega 1.9, Tau 1.4). Per-chain second-half RMS SDs: Sigma 0.30, 0.29,
  0.32, 0.80; Omega 0.64, 1.33, 0.33, 0.69. Per-chain median Teal width 25 to 46. Pooled
  widths (Teal 38, LP 37, ALP 30, GRN 15) are a mixture of chains that disagree and should
  not be quoted. Qualitatively: no chain is narrower than the flat fit, and three of four
  inflate Sigma or Omega, consistent with the postal total having to be absorbed elsewhere.
- Conclusion: a prior on the postal offset does not sharpen SA1 inference.

- Question: would an informative prior on the postal offset (literature: postal favours
  the Liberals by 3 to 4 points of first-preference share) change SA1 inference?
- Raw shares of all votes by venue type, LP / Teal: ordinary 31.1 / 37.6, PPVC 37.7 / 35.5,
  postal 46.3 / 30.0, absent 24.1 / 25.5 (division 35.4 / 35.5). Vote shares by type:
  ordinary 44%, PPVC 41%, postal 11.5%, absent 3%. So the Wentworth postal gap is about
  11 points over the division figure, far above the literature's 3 to 4.
- Flat-prior postal LP offset: 0.54 (95% 0.45 to 0.64), log-odds relative to Teal. A
  3.5-point LP gain with other parties shrinking proportionally is about +0.15.
- Offsets constant within a polling place's table (delta, beta_j) cancel from the table
  distribution given both margins; they affect SA1 inference only through the margin
  likelihood. Derived algebraically and checked numerically on 5 December (enumeration of
  a 3x3 example: pmf unchanged to 4e-16; `table_swap_sweeps` on the Wentworth tables with
  a common seed: identical output with and without a random offset per polling place).
- `gibbs_sa1()` accepts optional `prior$delta_mean`, `prior$delta_sd` ((P-1) x n_venue
  matrices; `Inf` = flat). With neither supplied the original code path runs unchanged.
  `run_gibbs_real.R` takes a 7th argument `"mean,sd"` for the postal LP-vs-Teal offset.
- `mcem/run_postal_prior.sh` waits for running `check_gibbs_spatial_recovery.R` jobs, then
  runs 4 x 60,000 sweeps (10,000 warm-up, thin 20) of `linear_booth` under N(0.15, 0.10^2)
  (tag `_postal10`) and N(0.15, 0.02^2) (tag `_postal02`), then
  `mcem/compare_postal_prior.R`. Chains: `mcem/gibbs_real/linear_booth_postal{10,02}_chain*.rds`;
  logs and `comparison.txt` in `mcem/gibbs_real/postal_prior_logs/`; summary in
  `mcem/gibbs_real_postal_prior_summary.rds`.
- `compare_postal_prior.R` computes widths from the chains (formal-vote shares, turnout
  > 20) and reproduces the paper's medians on the `booth60k` chains (25, 32, 20, 14).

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
- Changes on 5 December: Appendix B (`#sec-frechet-bounds`) rewritten around a closed form
  for the Fréchet bounds (see "Fréchet bounds" below); new subsection "What the samplers
  assume" (`#sec-sampler-assumptions`) at the end of the Monte Carlo section, pointing
  forward to "Relation to sampling from the feasible set" (now `#sec-hm-vs-sampling`).
  The generative model behind each sampler is stated in the former; the latter keeps the
  special cases of `@eq-hm-tables` and the argument about errors cancelling across polling
  places.
- **Restructured on 5 December** following `analysis/sa1/restructure_plan.md` (which lists
  what is still open; text removed is in `analysis/sa1/cut_material.md`). Section order is
  now: introduction; polling places and SA1s; Wentworth; notation (`#sec-notation`);
  ill-posed problem (`#sec-ill-posed`, with forward model, PRAE `#sec-naive`, summary); EI
  (`#sec-ei`, analogues condensed); bounds; Monte Carlo; feasible estimates (ranks and
  terciles now a subsection, `#sec-consequences-uncertainty`); hierarchical model
  (`#sec-hierarchical`, now a top-level section with `#sec-covariates`,
  `#sec-ei-hierarchical`, Model, ..., Computation); model estimates for Wentworth
  (`#sec-hm-results`, top-level); conclusion (`#sec-conclusion`). Still missing: ranks and
  terciles under the model.
- **Added later on 5 December:** "Point estimates" paragraph with `fig-hm-map` (model
  posterior mean beside PRAE, Teal and Liberal) and `fig-hm-vs-prae`; a drafted conclusion;
  a notation and typo pass (shares `Y_{jp}`, cell counts `Z_{jkp}`, `\mathcal{J}_k` defined
  in the Monte Carlo section, British spelling, "we" not "I").
- **Appendix E (`#sec-gibbs`), added 5 December:** full conditionals and Metropolis
  acceptance ratios for the Gibbs sampler, written from `mcem/gibbs_sa1.R` and
  `mcem/table_swap.c` and checked against them algebraically (not numerically). Notation:
  `\mathbf{W}` is the K x Q design matrix, `\mathbf{H}` the matrix of SA1 log-odds. It
  covers the reported fit only (no penalised spatial coefficients). Keep it in step with
  the code if the sampler changes.
- **Model point estimates vs PRAE** (SA1s with turnout > 20): SD across SA1s of the Teal
  share is 11.3 points under the model, 3.4 for the PRAE and 5.6 for uniform-sampler
  means; Liberal 19.4, 8.1, 9.4; Labor 8.7, 3.4, 4.2; Greens 8.0, 2.8, 3.4 (model / PRAE
  ratio 3.3, 2.4, 2.6, 2.9). Correlation of model means with PRAE 0.62 to 0.78 by
  party; PRAE inside the model's 95% interval in 75% to 88% of SA1s. PRAE comes from the
  `prae` column of `data/2025/wentworth/plotData_smh.RData` (formal-vote shares).
- **Corrections made on 5 December** (do not reintroduce the old versions):
  - Free dimensions under the accounting identity are (a - J)(P - 1) = 59,694 (a = 10,012
    active cells), not (a - JP)(P - 1); the forward model's solution set has dimension
    (K - J)(P - 1) = 2,220.
  - The forward model is infeasible for Wentworth: at least 1,535 votes (1.4% of turnout)
    cannot be reconciled, at 26 of 63 polling places
    (`analysis/sa1/check_forward_feasibility.R`, `highs`).
  - Wentworth has 63 polling places (the text said 64). About 55% of 2025 national turnout
    was postal or pre-poll (PPVCs identified by name; hard-coded in the text).
  - The Diaconis-Sturmfels swap chain is connected on two-way tables; its drawback is slow
    mixing, not getting stuck at zeros.
  - Appendix C now describes the Burnside process as: draw g uniformly from the stabiliser
    of the current state, then draw uniformly from the fixed points of g. **Checked
    6 December** against Diaconis and Howes (2025; arXiv 2503.02818v2, sections 2, 3.1 to
    3.4): the two steps, the stabiliser as a product of symmetric groups over cells, and
    Stages 1 and 2 all match their Algorithm 1. `SamplingTables/burnside_contingency.c`
    (`lumped_burnside_c`) implements Algorithm 1 line for line (stick-breaking cycle
    lengths per cell; one Fisher-Yates table per active cycle length; T' = sum of l X^(l)).
    Numerical check in the console (not saved): 3x3 table with 155 feasible tables,
    200,000 draws at thin 10, frequencies 0.0060 to 0.0070 against 1/155 = 0.0065
    (chi-squared 180 on 154 d.f., draws autocorrelated); Fisher-Yates probabilities for the
    same tables range from 1e-5 to 0.06. Two implementation notes: the code zeroes
    n x (I + J) counters every step, so its cost is linear in n, not the polylog cost
    Diaconis and Howes report; and `lumped_burnside_step_c` (used only in the test at the
    foot of `burnside_contingency.R`) never calls `GetRNGstate()` / `PutRNGstate()`.
  - **Indifference paragraph (6 December)** in `#sec-sampler-assumptions`, before "Two
    consequences follow": SMH = equal weight on ballot-to-voter assignments (Maxwell-
    Boltzmann analogue), uniform = equal weight on tables (Bose-Einstein analogue). The
    double-coset correspondence and Fisher-Yates as the image of a uniform permutation
    are in Diaconis and Howes (Props 4, 5) and Diaconis and Simper (2022, section 5,
    `@diaconisStatisticalEnumeration2022`, added to the bib); **the Maxwell-Boltzmann /
    Bose-Einstein labelling of the two table measures is ours**, and the text says so.
    Their own Bose-Einstein example is a different action (S_n on n-tuples, one margin).
    `@feller1968, ch. II` is cited for the physics labels from memory; chapter not
    checked against the book. PDF rendered 6 December (57 pages, no warnings); the
    paragraph is on page 23 and both citations resolve. The slides' "two measures" slide
    (`#/8`) carries the same contrast (first bullet of each column, plus the takeaway
    line); checked by screenshot, no overflow.
  - Checking PDF text: `pdftotext`, `pdftools` and `pypdf` are not installed; a short
    Swift script using PDFKit (`PDFDocument(url:)`, `page.string`) works. Port 8765 is in
    use on this machine; serve the slides on another port.
  - Appendix A: the row adjustment in `minimalist_adjustment_to_A.R` has a constant
    objective, so it picks an arbitrary feasible integer adjustment, not an even one.
  - The uniform sampler is described as a reference measure, not as neutral or preferred;
    the SMH sampler's departure from uniformity is not called a bias.
  - Most probable tercile has probability above one half in 36% (Teal) to 64% (Liberal) of
    SA1s under the uniform sampler; the `fig-terciles` caption now says so.
- The covariate list in the paper now has the four model covariates; no-religion and
  language are described as considered and set aside.
- **Sampler comparison, evening of 5 December** (do not reintroduce the old framing):
  - The model does not shrink the feasible set; it concentrates probability within it. The
    ill-posed summary no longer speaks of "true uncertainty" or a "smaller" feasible set.
  - SMH is centred on polling place averages (not the "division-wide mean"); differences
    from uniform are attributed to the measure, not to a defect in either sampler.
  - **SMH intervals are stated to be implausibly narrow** wherever they appear
    (`#sec-sampler-assumptions`, the feasible-estimates text, `tbl-hm-widths` and its
    paragraph, the conclusion): they follow from the backward assumption, which we do not
    find credible. The polling place data cannot reject that assumption (it reproduces them
    by construction); the case is substantive, plus model-based: it is the special case of
    zero covariate slopes and Sigma = Omega = 0, and the Jewish and professional
    coefficients for LP and ALP have 95% intervals excluding zero.
  - `#sec-sampler-assumptions` ends with a paragraph on why uniform sampling is the
    reference (does not assume the answer; parameter-free yardstick, citing Diaconis and
    Efron 1985; has none of the model's links). "Narrower than uniform" is a comparison of
    two models, not a measure of information extracted from the data.
  - `tbl-hm-widths` now has Fréchet bounds and SMH columns (built in chunk
    `hm-widths-data`). Median widths, SA1s with turnout > 20: bounds 100 for all four
    parties; SMH Teal 12, Liberal 11, Labor 8, Greens 7. Bounds are shares of all votes,
    intervals shares of the formal vote. The bounds file's SA1 column is `sa1`.
  - `tbl-frechet-summary` prose and caption now say the mean width is turnout-weighted.
- **Consistency pass, night of 5 December.** Intro, Summary box and abstract brought into
  line with the "measure, not data" framing; notation tidied (`Z_{jkp}` defined in the
  notation section, `\tilde{\theta}_{kp}` removed, Appendix A uses `\epsilon_j` and
  `\mathcal{K}_j`, "absent" not "absentee"). Checks behind new text:
  - PRAE pushed back through A misallocates 9,047 votes (8.0% of turnout); at 43 of 63
    polling places some party's share is off by more than 5 points (hard-coded in intro).
  - Uniform/SMH median width ratio: Teal 3.3, LP 3.2, ALP 2.1, GRN 1.9; it rises with SA1
    turnout for Teal and LP only (Spearman 0.63), not with number of polling places used.
  - **Venue types:** declaration "Pre-Poll" (5,462 votes), "Provisional", hospital teams
    and the mobile team are coded as type 1 (ordinary) in `model_data_bundle.rds`. The
    paper now says so. Whether declaration pre-poll should be its own type is open.
  - **`tbl-hm-regression`** (new, "Demographic correlates" paragraph in `#sec-hm-results`):
    OLS of PRAE log-odds vs Teal on the 4 covariates against the model's Gamma. Signs agree
    11 of 12; PRAE slope is 13% of Gamma at the median (3% to 51%) for the 10 coefficients
    with |Gamma| > 0.25; 8 of 12 outside the model's 95% interval. Uniform-sampler means
    are attenuated similarly. Gamma is not treated as truth (ecological-regression caveat).
  - Resolved later that night: SA1 size is "about 260" throughout (median adult citizen
    count 263 across 60,321 SA1s); "polling place 56" is "EAV Wentworth PPVC" (19 votes, but
    one voter from each of 21 SA1s in the allocation file; two entries zeroed arbitrarily),
    now named in Appendix A; prose uses Liberal / Labor / Greens / Teal incumbent, with the
    data codes (LP, ALP, GRN, ON, IND, INF) defined once in the Wentworth section. Sampler
    figures still facet by code. What "IND" covers was not verified against the AEC data.
  - Later still: sampler figures and `tbl-frechet-summary` now show Liberal / Labor /
    Greens etc. via `party_labs` (defined in the setup chunk beside `sa1_counts`); the
    HTML-only OJS widgets still use the codes.
- **Declaration pre-poll as its own type (queued 5 December, about 16:45).**
  `mcem/run_prepoll_type.sh` waits for the `_priorsd025` / `_priorsd10` chains (launched
  outside the assistant session), then runs 4 x 60,000 sweeps of `mcem/run_gibbs_prepoll.R`
  (linear_booth with "Pre-Poll" recoded to type 5: offset, no polling place effect), then
  `mcem/compare_prepoll_type.R`. Chains: `mcem/gibbs_real/linear_booth_prepoll_chain*.rds`;
  logs and `comparison.txt` in `mcem/gibbs_real/prepoll_logs/`; summary in
  `mcem/gibbs_real_prepoll_summary.rds`. A 40-sweep smoke test ran; **results not yet
  seen, and the comparison script has not been run end to end.** A separate script is used
  because R reads a script as it executes, so `run_gibbs_real.R` must not be edited while
  chains started from it are running.
- **Pre-poll result (chains finished 18:40, 5 December).** Declaration pre-poll offset vs
  Teal: GRN +0.34, ALP +0.44, INF -0.51 (intervals exclude zero), LP 0.00. Median widths
  Teal 27.6, LP 31.7, ALP 23.1, GRN 14.4 against 24.7, 32.1, 20.2, 14.5; RMS SDs Sigma 0.36,
  Omega 0.33, Tau 0.31. The Teal and ALP increases are driven by one chain (per-chain Teal
  24.7 to 32.8) and are within between-chain spread. No material change; not in the paper.
- **Doubts about the polling place effect (6 December).** beta_j is the residual of the
  ecological regression of polling place results on SA1 composition. It is well determined
  (Tau Rhat 1.00) but (i) 61 x 6 = 366 effects against 378 data points, regularised only by
  Tau; (ii) whether it is selection at the polling place or unmodelled SA1 variation is not
  identified; (iii) with zero slopes and Sigma = Omega = 0 it is the backward (PRAE/SMH)
  assumption, so the narrowing it buys is partly a move toward SMH; (iv) it cancels from the
  table distribution, so it narrows intervals by keeping Omega and Sigma small. Rewriting
  the paper on this point is **parked** pending further fits.
  - Diagnostic run in the console (not saved as a script), reported fit, free polling places
    with turnout > 100: SD across polling places of posterior mean effect LP 0.18, ALP 0.34,
    GRN 0.26 (mean posterior SD 0.12, 0.18, 0.15). Moran's I among 49 election-day polling
    places (4 nearest neighbours, located at the turnout-weighted centroid of their voters'
    SA1s since `data/2025/pp_geo.RData` is missing): -0.08, 0.06, 0.04, permutation p 0.74,
    0.18, 0.24. Correlation with the turnout-weighted mean SA1 residual (approximate: from
    `latent$mean` and `g_mean`): election day 0.33, 0.63, 0.47; PPVC about zero. That mean
    residual has SD about 0.045, so most of the polling place residual goes to beta_j.
    PPVC effects are large for ALP and GRN (Haymarket, Ultimo about +0.5; Paddington,
    Rose Bay about -0.4).
  - SD across SA1s of posterior mean shares is the same with and without polling place
    effects (Teal 11.3 vs 11.9, LP 19.4 vs 19.5); the effect changes widths, not the spread
    of point estimates.
  - **PPVC-only variant queued** (6 December, about 00:35): `mcem/run_ppvconly.sh` holds
    2.5 hours, waits for `run_gibbs_real.R` chains to finish and load < 6, then runs
    4 x 60,000 sweeps of `mcem/run_gibbs_ppvconly.R` and `mcem/compare_booth_variants.R`
    (none / all / ppvconly; tested on the first two, reproduces 25, 32, 20, 14). Output:
    `mcem/gibbs_real/linear_booth_ppvconly_chain*.rds`, `mcem/gibbs_real/ppvconly_logs/`,
    `mcem/gibbs_real_booth_variants_summary.rds`. Tau there rests on 10 PPVCs and will be
    prior-dominated.
  - **PPVC-only result (chains finished 05:20, 6 December).** It behaves like the model
    with no polling place effects. RMS SDs: Sigma 0.91 (Rhat 1.86, not converged), Omega
    1.55 (Rhat 1.26), Tau 0.32. Median widths Teal 54.3, LP 54.7, ALP 37.5, GRN 23.1
    (none: 53.1, 47.6, 41.2, 21.3; all: 24.7, 32.1, 20.2, 14.5); per-chain Teal 44 to 62,
    against 23 to 27 for the reported fit, so the qualitative result survives the poor
    mixing. Wider than uniform sampling for every party. Point estimates barely move
    (correlation with reported fit 0.97 to 0.99; SD across SA1s 11.6, 19.4, 8.4, 7.7).
    So the narrowing comes from the effects at the 51 election-day polling places, not
    the PPVCs. Now the fourth caveat in the `_Caveats._` paragraph of `#sec-hm-results`
    (drafted 6 December, numbers hard-coded, not yet rendered).
  - **Diagnostic now a script:** `mcem/check_booth_effect_diagnostic.R` ->
    `mcem/booth_effect_diagnostic.rds` (supersedes the console figures above). Polling
    place locations are in `data/2025/wentworth/pp_wentworth.json` (`pp_nm` matches 48 of
    63 names; 7 election-day places with "(Wentworth)" in the name and 9 PPVCs have no
    usable location). Of the 51 "ordinary" tallies, 45 are election-day polling places.
    Median election-day polling place: 111 SA1s, half its votes from 8 of them, top 5
    SA1s 36%, 83% of votes from SA1s within 1 km (38 located places; range 46% to 97%).
    Correlation of posterior mean effect with turnout-weighted mean SA1 residual, 44
    election-day places with > 100 votes: IND 0.49, GRN 0.47, ON 0.51, LP 0.43, ALP 0.62,
    INF 0.37 (Fisher 95% intervals all exclude zero); 9 PPVCs: -0.16 to 0.15, intervals
    about -0.7 to 0.7. SD of the mean residual is 0.01 to 0.05 against 0.15 to 0.33 for
    the effects. The SA1 residual is still approximate (chains do not keep eta_k draws).
    The caveat in the paper cites these (hard-coded).
- **Abstract and closing message (rewritten 5 to 6 December).** The abstract is 276 words
  (was 329) and ends: SA1 estimates are necessarily imprecise and sensitive to modelling
  choices; point estimates that ignore the indeterminacy are naïve; a model that states its
  assumptions, uses covariates and reports the remaining uncertainty is probably the best
  one can do. The Summary box (two new final bullets), the conclusion (new final paragraph)
  and the slides' Conclusions slide carry the same message.
  - All four also say the model's point estimates vary "two to three times" as much across
    SA1s as the PRAE's. **This is hard-coded in the abstract, Summary box, conclusion and
    slides**; update by hand if the fit changes.
  - The extra dispersion is attributed to the covariates and SA1-level effects, **not** to
    the polling place effects (which leave the spread of point estimates unchanged; see
    the 6 December doubts above). Do not credit the polling place effects with it.
  - Cut from the abstract: the sentence that SMH/PRAE intervals are narrow by assumption,
    the explicit "not for Labor or the Greens", and the Diaconis / operations research
    name-checks.
  - Spelling is "naïve" in prose throughout the paper and slides; `naive` survives only in
    code and in the label `#sec-naive`.
- **Pooling at PPVCs and the postal tally (6 December).** `#sec-sa1-file` was retitled
  ("Voters from a given SA1 use many polling places, and most are pooled at a few large
  ones") and now opens with the pooling, ahead of the sparsity tables. Chunk `sa1-routes`
  computes everything inline from `s90b_public` and `pp` (tallies typed as election day /
  PPVC by name / the four division-wide declaration tallies with `polling_place_id == 0`;
  hospital and mobile teams count as election day).
  - National, 2025: election day 41% of turnout (7,630 polling places), PPVCs 39% (1,282),
    postal 13%, other declaration votes 7%. Median division: 45 election-day polling
    places, 8 PPVCs, half of turnout in its 6 largest tallies. Median tally: election day
    836 votes from 77 SA1s, PPVC 2,648 from 206, postal 13,701 from about 400.
  - Median SA1 (turnout > 20): 37% to PPVCs, 12% postal, 41% election day; in 74% of SA1s
    fewer than half the voters use an election-day polling place; the most-used
    election-day polling place takes 26%; the largest destination is a PPVC for 53%.
  - Largest single-SA1 share of a tally (tallies > 100 votes), median: PPVC 3.5%, postal
    1%, election day 14%. Not universal: 8.5% of PPVCs have an SA1 above 10% (max 69%).
  - New figure `fig-sa1-routes` (histograms of SA1 turnout share by route). The text under
    `tbl-pp-spread` now says the division-wide tallies are omitted from that table (the
    chunk filters `polling_place_id != 0`; the old text said they were included).
  - Coalition (LP, LNP, NP, CLP) share of formal first preferences less its election-day
    share in the same division: postal median +6.7 points (higher in 148 of 150
    divisions), PPVC +5.2 (149), absent -3.7 (higher in 31), declaration pre-poll +1.1.
    National shares: election day 28.6, PPVC 34.6, postal 36.3, absent 24.2; the gain is
    mostly at the Greens' expense (14.1 on election day, about 10 early). In the text with
    a caveat that these are raw gaps, and a forward reference to `tbl-hm-offsets`.
  - Citations for the postal lean: `@mcallister2018` (added by the author) and
    `@green2023votetype` (Antony Green blog post, October 2023). Only the claim that early
    voters are older was confirmed for McAllister and Muller; whether that paper supports
    the Coalition lean was not checked.
  - **`tbl-hm-offsets`** (new, in `#sec-hm-results` after the "Covariates and types of
    polling place" paragraph; data in chunk `hm-offsets-data`): raw log-odds differences
    vs Teal by venue type beside the model's offsets. Raw / offset: postal LP 0.62 / 0.54,
    PPVC LP 0.25 / 0.19, absent LP 0.13 / 0.27, absent ALP 0.87 / 0.84, absent GRN
    0.86 / 0.81. Raw inside the 95% interval in 8 of 9; the exception (absent Liberal) is
    **hard-coded in the text**. So composition explains little of the venue-type gaps,
    partly because tallies drawing on nearly every SA1 have about the division's mix.
    The venue labels in `hm$delta` are `PPVC`, `postal`, `absent`.
  - The slides' polling places slide carries the national 41 / 39 / 13 split and the 74%
    figure, hard-coded.
- **Console tool.** On 6 December `executeCode` calls repeatedly returned "Execution
  canceled by user" until the R session was restarted; bash was unaffected.
- **PDF render:** `PATH="/Library/TeX/texbin:$PATH" quarto render sa1.qmd --to pdf` from
  `analysis/sa1`; about 2 minutes, 50 pages, no warnings. Each render deletes the tracked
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

## Conference slides (built 5 December 2026)

- Source `analysis/sa1/slides/sa1_slides.qmd` (reveal.js, 13 to 15 minute talk); output
  `docs/analysis/sa1/slides/sa1_slides.html`. Render from the project root with
  `quarto render analysis/sa1/slides/sa1_slides.qmd` (about 30 seconds).
- Title slide, 17 content slides, 3 backup slides (under a level-1 "Additional material"
  heading, so their URLs are `#/18/1` to `#/18/3`). The third (added 6 December) is the
  Maxwell-Boltzmann / Bose-Einstein analogy for the SMH and uniform measures: a markdown
  table plus two bullets, with a footer saying the labels are our analogy. Order: wall map, observed vs wanted,
  polling places, PRAE, ill-posed problem, EI, bounds, two measures, interval comparison,
  model, width table, intervals with model, paired maps, model vs PRAE scatter, regression
  attenuation, caveats, conclusions. 17 slides is tight for the time; candidates to cut
  are slide 3 and one of slides 14 and 15.
- The Conclusions slide (`#/17`) was revised on 6 December to match the paper's closing
  message: PRAE "homogeneous by construction", the model's "two to three times" dispersion
  (hard-coded), and a final bold line on imprecision and sensitivity to modelling choices.
  The tercile figure (36%) was dropped from that slide to make room; it fills the slide at
  1280 x 760 with no overflow.
- Numbers are computed in the setup chunk from the same summary files as the paper; a few
  are hard-coded as in the paper (9,047 votes, 43 of 63, 1,535 votes, 55% national).
- **Styling.** Theme is `[dark, ../css/custom_reveal.scss]`; `analysis/sa1/css` is a symlink
  to the shared `~/.R/css`, so do not edit that scss for this deck. Overrides live in the
  deck's `include-in-header` style block. Headings: IBM Plex Sans 600 (Google Fonts; Space
  Grotesk was tried and rejected). Body, plots, legends, inputs, tooltips: Source Sans Pro
  via a local-first `"Deck Sans"` `@font-face`, falling back to the copy reveal.js embeds.
- **Text sizes.** Every slide is `.smaller` (19.2px body). Running text is lifted 25% by
  wrapping it in `::: {.big}` (class defined in the deck header; tables inside `.big` are
  0.85em of that), or on columns by `font-size: 1.25em` in the column's style. Slide 2's
  right column uses 1.3em. Plot text is 16px (`plotStyle`), legend swatches 18px, map
  titles 20px, tooltips 16px; plot margins were widened to fit. The header also overrides
  the scss's shrinking of Observable inputs (party radio buttons) and sets slide numbers
  in the body font. The example table on slide 3 and the two backup tables are at their
  column's limit and were left at their original size.
- **Column width trap.** On a `.column`, `width="48%"` is silently dropped when a `style=`
  is also given (the columns then default to 50% and stack if the content is wider). Put
  the width inside the style: `{.column style="width: 48%; font-size: 1.25em;"}`.
- **Title slide.** Subtitle is flush left in the heading font (weight 500) directly under
  the title; the scss's 100px padding under the title is overridden in the header. Email
  and affiliation are both forced to 18px (the theme sets the email smaller).
- **Maths uses MathJax, not KaTeX.** With `html-math-method: katex` nothing rendered: the
  KaTeX loader collides with the AMD loader on the page (`window.katex` undefined).
  MathJax and IBM Plex Sans load from CDNs, so the deck needs a network connection.
- **Table chunk labels must not start with `tbl-`** (they use `kbl-`): the project sets
  `crossref: tbl-title`, which adds a stray "Table N" caption under each table.
- **Rollovers.** OJS plots use `Plot.pointer` plus one shared external tooltip div
  (`withTip()` in chunk `ojs-helpers`), the approach of
  `sa_2026/slides/plot-replacement-safari-bug.js`. Not yet confirmed by hovering in a real
  browser; nothing has been checked in Safari.
- **Checking a render.** Serve `docs/analysis/sa1/slides` over HTTP and screenshot with
  headless Chrome (`--headless=new --virtual-time-budget=12000 --screenshot=... URL#/N`);
  add a changing query string, or Chrome reuses a cached copy.
- **Author metadata.** `_quarto.yml` now has name "Simon Jackman", affiliations Canberra
  School of Government and University of Canberra, email simon.jackman@canberra.edu.au
  (was Honorary Professor, University of Sydney, icloud address). Quarto concatenates a
  document's `author` with the project's, so the deck defines "Professor Simon Jackman,
  FASSA" itself and hides the inherited project author on the title slide with CSS. The
  paper's PDF title block prints name, affiliations and email through the template partial
  `analysis/sa1/tex/title.tex` (Quarto's default prints the name only).
- **Paper fonts.** Headings are IBM Plex Sans (was Space Grotesk), loaded by file name from
  TeX Live's `plex` package in the PDF `include-in-header` (`\setsansfont`, semibold as
  bold); it is not installed as a system font, so a `sansfont:` YAML entry by name may not
  resolve. Re-rendered 18:04 on 5 December, 54 pages, no warnings.
- **Paper layout.** `classoption: numbers=noendperiod` stops KOMA-Script adding a full stop
  after every section number (its default once lettered appendices exist); the table of
  contents has a page to itself (`\clearpage` hooks before and after `\tableofcontents`)
  and lists top-level sections only (`toc-depth: 1` under `format: pdf`). The appendix
  entries use a fixed `numwidth=6em`; `dynnumwidth` made the "Appendix X" labels overprint
  their titles once the depth was reduced.

---

## Fréchet bounds (checked 5 December 2026)

- The bounds on an SA1 share, with cell shares free to differ across polling places, are
  the B-weighted sums over polling places of the single-cell limits
  `max(0, (Y_jp - (1 - A_jk)) / A_jk)` and `min(1, Y_jp / A_jk)` (A row-normalised).
  Intersecting the per-polling-place intervals (max of lower, min of upper) instead gives
  the bounds under the forward assumption (same share at every polling place); it is much
  narrower for small parties (turnout-weighted mean width IND 0.26 against 0.73).
- The cross-party simplex constraint does not narrow single-cell bounds: the closed form
  matches the linear-programming bounds to about 1e-15, so the LPs are unnecessary.
- `data/2025/wentworth/frechet_bounds_additivity.rds` (read by `sa1.qmd`) is written by
  `analysis/sa1/Frechet_bounds_simplex_additivity.R` (one LP per polling place, `highs`).
  `analysis/sa1/frechet_bounds.R` computed the intersection form until 5 December; it now
  computes the weighted-sum closed form and reproduces the saved file.
- Samplers: SMH is the table distribution under the backward assumption (common shares
  within a polling place); uniform corresponds to independent flat Dirichlet shares for
  every SA1-by-polling-place cell. Neither is the forward assumption. Only the bounds are
  assumption-free; sampler interval widths come from the choice of measure.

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
