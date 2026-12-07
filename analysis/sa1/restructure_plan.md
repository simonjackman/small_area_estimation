# Restructuring plan for sa1.qmd (drafted 5 December 2026)

Sections are referred to by label because line numbers move.

**Status (5 December 2026).** The text-only moves in the table are applied, with these
exceptions, which are still open: commented-out blocks and the two figures whose discussion
is commented out (row 2) are untouched; notation (row 4) is not harmonised; Appendix D is
unchanged; there is no conclusion (row 12). Of the threads, forward-model infeasibility is
closed (`check_forward_feasibility.R`); the spline surface and the indigenous covariate are
still open. None of the new material for the results section exists yet. Text removed in the
moves is in `cut_material.md`.

**Update, later on 5 December.** Added to the results section: a map of model posterior
means beside the PRAE (`fig-hm-map`), a scatter of the two (`fig-hm-vs-prae`) and a
"Point estimates" paragraph. A conclusion (`#sec-conclusion`) is drafted from the outline
below. A notation and typo pass is done (shares are `Y`, cell counts `Z`, the set of polling
places used by SA1 k is defined, British spelling, "we" throughout). Still open: ranks and
terciles under the model; the commented-out blocks and two possibly orphaned figures;
Appendix D; the spline surface and the indigenous covariate; revising the abstract, summary
and introduction to match the conclusion.

## Proposed order

| # | Section | Source | Change |
|---|---------|--------|--------|
| 1 | Introduction | "Small area estimates of vote shares" | Keep. The roadmap paragraph should name the sections in the order below. |
| 2 | Polling places and SA1s | `#sec-polling-places`, `#sec-geography`, `#sec-sa1-file` | Keep. Decide whether the Gini-Simpson and concentration figures stay (their discussion is commented out); delete the commented-out blocks. |
| 3 | Wentworth | `#sec-wentworth` | Keep. Drop the final paragraph on the naïve estimator, which anticipates `#sec-naive` before the definitions. |
| 4 | Notation and the accounting identity | "Definitions: allocating SA1s to polling places" | Retitle. Settle on `Y` or `y` for shares, and define the set of polling places used by SA1 k. |
| 5 | An ill-posed problem | `#sec-ill-posed` | Retitle and reorder: 5.1 counting unknowns (once); 5.2 forward assumption and forward model; 5.3 backward assumption and the PRAE (`#sec-naive`); 5.4 summary and roadmap. |
| 6 | Relation to ecological inference | `#sec-ei` | Keep the correspondence and the list of differences. Cut `#sec-ei-analogues` to one paragraph (network tomography and isotope mixing are the closest). Move `#sec-ei-hierarchical` to section 10. |
| 7 | Bounds | `#sec-bounds` | Keep. Change "We begin by" (it is no longer the start). Shorten the "if the bounds are wide / narrow" paragraph. |
| 8 | Monte Carlo exploration of the feasible set | `#sec-mc-sampling` | Keep, ending with `#sec-sampler-assumptions`. |
| 9 | Feasible estimates for Wentworth | current section + `#sec-consequences-uncertainty` | Merge the three near-identical "SMH is more homogeneous" paragraphs into one. Fold ranks and terciles in as 9.1; write the missing discussion of the terciles figure. |
| 10 | A hierarchical model | `#sec-hierarchical`, promoted to a top-level section | 10.1 Covariates (current "Introducing SA1-level covariates", with the opening paragraph tightened); 10.2 Antecedents in ecological inference (moved `#sec-ei-hierarchical`, updated to mention polling place effects); 10.3 Model; 10.4 Quantities of interest; 10.5 Relation to sampling from the feasible set; 10.6 Sources of information; 10.7 Computation. |
| 11 | Results for Wentworth | `#sec-hm-results`, promoted | Existing material, plus the additions listed below. |
| 12 | Conclusion | new | Outline below. |
| A–D | Appendices | | A: keep. B: keep. C: keep. D (IPF): reduce to a footnote or a short paragraph in 10.7, unless the record of the abandoned approach is wanted. |

## Threads to close

- **Forward-model infeasibility.** `#sec-ill-posed` says "as we show below" and the EI section says only the PRAE is "even computable". Either restore a two-sentence result from the commented-out diagnostic in Appendix A (run on the adjusted allocation matrix), or remove both claims.
- **Demographic correlates.** The introduction and `#sec-consequences-uncertainty` say uncertainty threatens conclusions about socio-demographic correlates. The model's coefficients now address this directly; say so in section 11 and drop the promise from section 9.
- **Spline surface and the indigenous covariate.** Report them or remove their mentions.

## New material needed for section 11

These need computation, not just text.

1. A map of the model's posterior mean SA1 shares (Teal and Liberal), on the scale of the existing sampler maps.
2. Model posterior means against the PRAE and against uniform-sampler means, to show whether the model's estimates are more or less dispersed across SA1s.
3. Ranks and terciles under the model, alongside the uniform-sampler versions from section 9. This needs the retained draws of realised SA1 shares from the chains in `mcem/gibbs_real/booth60k/`.

## Outline of a conclusion

1. **What the data alone say.** The bounds are close to the unit interval for the major parties. Any point estimate or interval comes from a probability measure or a model, including the "uniform" one.
2. **What the PRAE is.** The mean under the assumption of common vote shares within polling places; homogenising by construction.
3. **What the model adds, and what it does not.** Narrower intervals than uniform sampling for the two leading candidates, not for Labor or the Greens, and only with polling place effects. The variance components that drive interval width are weakly identified and prior-sensitive.
4. **Advice for practitioners.** Report intervals with SA1 estimates; prefer coarse groupings (terciles) to ranks; treat regressions of PRAE estimates on demographics with caution.
5. **Limits and next steps.** One division and one election; residual spatial structure; no external validation (SA1-level truth is never observed); extension to other divisions and to pooling across elections.

## Suggested order of work

1. Text-only moves (sections 4–10), then render and fix cross-references.
2. Close the three threads above.
3. New figures for section 11.
4. Conclusion, then revise the abstract, summary and introduction to match.
5. Notation and typo pass.
