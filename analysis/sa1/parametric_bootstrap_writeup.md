# Parametric bootstrap for uncertainty assessment

## Motivation

The MCEM algorithm returns point estimates of the model parameters --- the
multivariate random forest mapping SA1-level covariates to log-odds vote
shares, the venue offsets $\boldsymbol{\delta}_v$, and the two residual
covariance matrices $\boldsymbol{\Sigma}_\epsilon$ (SA1 level) and
$\boldsymbol{\Sigma}_\xi$ (cell level). These are a stationary point of the
(penalised) marginal likelihood. Like any EM-type procedure, MCEM does not
return standard errors as a by-product, and the flexible random-forest M-step
precludes the analytic observed-information approach (Louis's method), which
requires a differentiable parametric form for the conditional mean. We
therefore quantify uncertainty by parametric bootstrap.

## The estimand and its uncertainty sources

The quantities of interest are the SA1-level vote shares
$\boldsymbol{\theta}_k$, $k = 1,\ldots,K$. Their uncertainty has three
components, which the bootstrap captures jointly:

1. **SA1-level residual variation.** The fitted covariate surface predicts an
   SA1's vote shares only up to a residual with covariance
   $\boldsymbol{\Sigma}_\epsilon$ --- the variation across SA1s not captured
   by the covariates. This component dominates for SA1s weakly identified by the
   polling-place data --- those routing most of their voters to large,
   demographically heterogeneous pre-poll voting centres.

2. **Parameter estimation.** The fitted surface itself, the venue offsets, and
   the covariance components are estimated from finite data and are uncertain.

3. **Constraint-induced.** Given the observed polling-place margins, a range of
   internal cell configurations is consistent with the data; this combinatorial
   uncertainty propagates to the SA1 aggregates.

## The procedure

Let $\widehat{\boldsymbol{\Psi}} = (\widehat{f}, \widehat{\boldsymbol{\delta}},
\widehat{\boldsymbol{\Sigma}}_\epsilon, \widehat{\boldsymbol{\Sigma}}_\xi)$
denote the fitted model, where $\widehat{f}$ is the fitted multivariate random
forest. For each bootstrap replicate $b = 1,\ldots,B$:

**Step 1 --- Simulate a complete synthetic election.** Generate a full set of
internal cell counts from the fitted generative model:

- Draw SA1-level log-odds as the fitted covariate prediction plus an
  SA1-level residual,
  $\boldsymbol{\eta}_k^{(b)} = \widehat{f}(\mathbf{x}_k) +
  \boldsymbol{\varepsilon}_k^{(b)}$, with
  $\boldsymbol{\varepsilon}_k^{(b)} \sim
  N(\mathbf{0}, \widehat{\boldsymbol{\Sigma}}_\epsilon)$. The residual
  covariance $\widehat{\boldsymbol{\Sigma}}_\epsilon$ captures variation in
  SA1 vote shares beyond what the covariates predict.
- For each polling place $j$ and active SA1 $k$, draw cell-level log-odds
  $\boldsymbol{\eta}_{jk}^{(b)} = \boldsymbol{\eta}_k^{(b)} +
  \widehat{\boldsymbol{\delta}}_{v(j)} + \boldsymbol{\xi}_{jk}^{(b)}$, with
  $\boldsymbol{\xi}_{jk}^{(b)} \sim N(\mathbf{0},
  \widehat{\boldsymbol{\Sigma}}_\xi)$, and form
  $\boldsymbol{\theta}_{jk}^{(b)} = \mathrm{softmax}
  (\boldsymbol{\eta}_{jk}^{(b)})$.
- Draw cell counts
  $\mathbf{y}_{jk}^{(b)} \sim
  \mathrm{Multinomial}(\boldsymbol{\theta}_{jk}^{(b)}, n_{jk})$, holding the
  observed routing totals $n_{jk} = \tilde{A}_{jk}$ fixed.
- Aggregate to synthetic polling-place party totals
  $V_{jp}^{(b)} = \sum_k y_{jkp}^{(b)}$.

The synthetic data $(\tilde{\mathbf{A}}, \mathbf{V}^{(b)})$ share the observed
allocation structure but carry vote totals generated under the fitted model.

**Step 2 --- Refit.** Run the full MCEM algorithm on the synthetic data,
yielding refitted SA1 vote shares $\boldsymbol{\theta}_k^{(b)}$.

**Step 3 --- Collect.** Store $\boldsymbol{\theta}_k^{(b)}$ for all $k$.

After $B$ replicates, the empirical distribution of
$\{\boldsymbol{\theta}_k^{(b)}\}_{b=1}^{B}$ approximates the sampling
distribution of the estimator. We report the bootstrap mean as the point
estimate and the $2.5$th and $97.5$th percentiles as a $95\%$ interval, for
each SA1 and party.

## Why the parametric bootstrap is the appropriate choice here

The bootstrap is **parametric** --- synthetic data are generated from the
fitted model rather than by resampling observations --- because the natural
sampling units (individual ballots with known SA1 origin and party choice) are
exactly the unobserved quantities; there is nothing to resample
nonparametrically. Simulating from the fitted generative model is the only
route that respects the routing structure and the latent cell-level mechanism.

Refitting the entire MCEM on each replicate, rather than perturbing the
estimates around a fixed fit, is essential: it is what propagates the
parameter-estimation uncertainty (component 2) and the constraint-induced
uncertainty (component 3) into the intervals. A cheaper scheme that re-imputes
cell tables around the fixed fitted parameters captures only the cell-level
scatter and yields intervals that are substantially too narrow, most severely
for the weakly identified SA1s where the SA1-level residual and
parameter-estimation components dominate.

The procedure is embarrassingly parallel across replicates. Because each
replicate is a complete MCEM fit, the computational cost is $B$ times that of
the original estimation; we use $B = $ [number] replicates distributed across
[cores] cores. Convergence of each replicate's MCEM is assessed by the same
criterion used for the primary fit.

## Remarks

The bootstrap intervals are calibrated under the assumption that the fitted
model is correct --- they quantify sampling uncertainty given the model, not
uncertainty about the model's structural assumptions (the smoothness implied by
the random forest, the log-normal cell-level scatter, the venue-offset form).
Model-structural uncertainty is addressed separately through the comparison of
alternative M-step specifications (Section [ref]) and through the
feasible-set analysis (Section [ref]), which bounds what any model can
identify from the margins alone.

A natural validation is to compare the parametric-bootstrap interval widths
against those from the cheaper residual-only approximation on a sample of
SA1s. Where the two agree, the parameter-estimation contribution is
second-order; where the bootstrap intervals are materially wider, that gap is
precisely the estimation uncertainty that only the full refit captures.
