# Text cut from sa1.qmd in the restructuring of 5 December 2026

Kept so that nothing is lost; delete once the restructured paper is settled.

## Wentworth section, final paragraph on the naïve estimator

The commonly used naïve estimator ---  assigning each polling place's vote shares proportionally back to its constituent SA1s (see @sec-naive) --- treats the mixed signal from each polling place as if it were uniform across all contributing SA1s. The effect is not merely imprecision but a systematic bias toward homogeneity: SA1-level variation in party support is compressed, genuine geographic heterogeneity in voting behaviour is understated, and uncertainty over SA1-level vote shares is ignored by the production of a spuriously precise point estimate.

## Analogous problems in other fields: original paragraph and bullets

Ecological inference is one member of a larger family of problems in which observations are _mixtures_, formed by combining the contributions of a set of sources, and the task is to work backwards from the mixtures to the sources.  In the simplest version the mixing is linear, as in @eq-forward: $\bfY = \bfA \bfTheta$, with each row of $\bfY$ a mixture, each row of $\bfTheta$ the "signature" of a source, and $\bfA$ holding the proportions in which the sources contribute to each mixture, its rows constrained to the simplex.  Fields differ in which of $\bfA$ and $\bfTheta$ is known, and thus in what "unmixing" means.

- _Traffic and communication networks._  In _network tomography_, origin-destination traffic flows are inferred from counts on network links via a known routing matrix [@vardi1996; @tebaldi1998].  This is the closest analogue in structure and in dimension: the unknowns far outnumber the linear constraints on them, the unknowns are counts, and inference rests on sampling the lattice points of a polytope under a prior or a model for the flows.  Our Monte Carlo exploration of the feasible set (@sec-mc-sampling) is in this spirit.

- _Atmospheric science._  Emissions or surface fluxes of trace gases are inferred from concentrations measured at a sparse network of monitoring sites, with an atmospheric transport model playing the role of the routing matrix [@enting2002].  As here, the mixing operator is treated as known, the sources vastly outnumber the observations, and estimates are obtained only by combining the data with prior information about the sources.  A second strand of work, _receptor modelling_ or _source apportionment_, takes the chemical composition of pollution sampled at a monitoring site as a mixture of the characteristic chemical profiles of sources such as traffic, industry, biomass burning and sea salt.  With profiles known, the contributions of the sources to each sample are estimated by regression (the "chemical mass balance" method); with profiles unknown, both the contributions and the profiles are estimated, by non-negative factorisation of the samples-by-chemical-species data matrix [@hopke2016].

- _Ecology._  The isotopic composition of an animal's tissues is a mixture of the isotopic compositions of the foods it has eaten, and _stable isotope mixing models_ infer the proportions of the diet from each food source.  With more candidate sources than can be distinguished by the available isotopes there is no unique solution, and @phillips2003 proposed reporting the range of diet proportions consistent with the data, the same strategy we pursue in @sec-bounds and @sec-mc-sampling.  Subsequent work replaces the feasible set with a posterior density, using priors, hierarchical structure and covariates to narrow it [@parnell2013; @stock2018], the route we take in @sec-hierarchical.

- _Population genetics._  In _mixed-stock analysis_, the proportions in which breeding populations contribute to a mixed sample (e.g., a fishery catch) are inferred from the genotypes in the sample and the allele frequencies of the candidate populations [@pella2001]; admixture models estimate both the allele frequencies of ancestral populations and the proportions of each individual's ancestry derived from each [@pritchard2000].

- _Remote sensing and genomics._  The spectrum recorded for a pixel of a hyperspectral image is modelled as a mixture of the spectra of the materials present in the pixel [@bioucas2012], and gene expression measured in a tissue sample as a mixture of the expression profiles of the cell types in the sample [@avilacobos2018].

## Feasible estimates (HTML-only block): duplicate paragraph

As a consequence, the SMH algorithm produces estimates of SA1-level vote shares that are more homogeneous across SA1s than those produced by uniform sampling, which assigns greater weight to more heterogenous SA1-by-polling-place vote distributions and hence more heterogeneous SA1-level vote shares (@fig-smh-vs-uniform-means).  The difference in homogeneity is particularly pronounced for larger parties, and in more populous SA1s that route turnout to more polling places.  In these cases the more homogenous SA1-by-polling place vote distributions produced by the SMH algorithm generates homogeneity at the SA1 level, or an under-sampling of lop-sided distributions of voter support at the SA1 level relative to the uniform sampling algorithm.

## Feasible estimates: duplicate closing sentence of the interval-width paragraph

In these cases the more homogenous SA1-by-polling place vote distributions produced by the SMH algorithm result in under-sampling more lop-sided distributions of voter support at the SA1 level.

## Opening of the former 'Introducing SA1-level covariates' section

# Introducing SA1-level covariates

Thus far, the analysis has relied only on (a) vote tallies from polling places annd (b) the allocation matrix $\tilde{\bfA}$ to estimate SA1-level vote shares $\theta_{kp}$.  However, we also have access to a rich set of SA1-level covariates from the 2021 Census.  We choose covariates that are likely to to be correlated with the vote shares in the context of Wentworth.   To the extent that these covariates are correlated with the SA1-level vote shares, they can be used to improve the precision of our estimates of $\theta_{kp}$, and --- at the same time --- to help us understand ethe relationship between SA1-level support for a given party and socio-demographic characteristics of SA1s.   If a covariate is strongly correlated with SA1-level support for a given party, then the covariate can be used to "borrow strength" across SA1s, improving the precision of our estimates of $\theta_{kp}$ by effectively pooling information across SA1s with similar values of the covariate.  Even if a covariate is not strongly correlated with SA1-level support for a given party, it can still be used to explore the relationship between SA1-level support and socio-demographic characteristics of SA1s, albeit without improving the precision of our estimates of $\theta_{kp}$.
