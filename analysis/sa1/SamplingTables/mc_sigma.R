# monte carlo, method of composition for sigma from a GAM 
# SA1 theta regressed on SA1 covariates, with a smoothed error distribution (GAM with Gaussian family)
library(here)
library(tidyverse)
library(mgcv)

library(fst)

chunks <- list.files(here("data/2025/wentworth/theta_chunks/uniform"),
                     pattern = "\\.fst$", full.names = TRUE)

covars <- read_fst(here("common_data/Census/2021/SA1/sa1_all_covariates.fst"))

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)

set.seed(42)

J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
n_j <- rowSums(A_raw); n_k <- colSums(A_raw)
tmp <- tibble(SA1 = colnames(A_raw), n_k = as.vector(n_k)) 

getSigma <- function(m,n_draws=1L){
  # 2. Extract the estimated residual variance (scale parameter)
  # This represents the point estimate (mode/mean) of sigma^2
  sigma2_hat <- m$sig2 

  # 3. Extract the residual degrees of freedom
  # This accounts for the effective degrees of freedom (EDF) used by the smooths
  df_residual <- df.residual(m)

  # 4. Calculate the scaled Posterior Sum of Squares (SSQ)
  # Because sigma2_hat = SSQ / df_residual, we can reconstruct the SSQ
  posterior_ssq <- sigma2_hat * df_residual

  # 5. Specify the number of posterior draws you want
  #n_draws <- 1

  # 6. Draw from the marginal posterior density of sigma^2
  # Using the Chi-Squared relationship: sigma^2 ~ SSQ / Chi-Sq(df)
  posterior_sigma2_draws <- posterior_ssq / rchisq(n_draws, df = df_residual)

  # 7. Convert to Standard Deviation (sigma) if needed
  posterior_sigma_draws <- sqrt(posterior_sigma2_draws)

  return(posterior_sigma_draws)
}

getSigmaWrapper <- function(df){
  require(mgcv)
  m <- list()
  m[[1]] <- gam(theta ~ s(sa1_jewish), data = df, weights = n_k)
  m[[2]] <- gam(theta ~ s(sa1_no_religion), data = df, weights = n_k)
  m[[3]] <- gam(theta ~ s(sa1_professional), data = df, weights = n_k)

  out <- tibble(sigma =  map_dbl(m, getSigma)) |> 
    bind_cols(
      tibble(
        covar = c("jewish","no_religion","professional")
      )
    )
  return(out)
}

cl <- parallel::makeCluster(24L)
on.exit(parallel::stopCluster(cl), add = TRUE)

parallel::clusterEvalQ(cl, {
  library(tidyverse)
  library(mgcv)
  library(fst)
})

parallel::clusterExport(cl, varlist = c("getSigma", "getSigmaWrapper", "covars", "tmp"))

sigma_draws <- parallel::parLapplyLB(cl, chunks, function(f) {
  df <- fst::read_fst(f) |>
    filter(party == "Teal") |>
    left_join(
      covars |>
        select(SA1, sa1_jewish, sa1_no_religion, sa1_professional),
      by = "SA1"
    ) |>
    left_join(tmp, by = "SA1")

  out <- df |>
    group_nest(chain, iter) |>
    mutate(sigma = map(data, getSigmaWrapper)) |>
    ungroup() |>
    unnest(sigma) |>
    select(-data)

  message(sprintf("done: %s", basename(f)))
  out
})

sigma_draws <- bind_rows(sigma_draws, .id = "batch")

## and if we just use the posterior means of theta
load(here("data/2025/wentworth/theta_k_burnside.RData"), verbose = TRUE)
plotData <- as_tibble(result$mean, rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "mean") |> 
  left_join(
    as_tibble(result$lo, rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "lo"),
    by = c("SA1","party")
  ) |> 
  left_join(
    as_tibble(result$hi, rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "hi"),
    by = c("SA1","party")
  )

d <- plotData |>
  filter(party == "Teal") |>
  left_join(covars, by = c("SA1" = "SA1")) |>
  left_join(tmp, by = c("SA1" = "SA1"))

m <- list()
m[[1]] <- gam(mean ~ s(sa1_jewish), data = d, weights = n_k)
m[[2]] <- gam(mean ~ s(sa1_no_religion), data = d, weights = n_k)
m[[3]] <- gam(mean ~ s(sa1_professional), data = d, weights = n_k)

out <- lapply(m,getSigma,n_draws=50E3) 
out <- lapply(out,function(x){tibble(sigma=x)}) |> bind_rows(,.id="covar")
out <- out |> 
  mutate(
    covar = case_when(
      covar == "1" ~ "jewish",
      covar == "2" ~ "no_religion",
    covar == "3" ~ "professional"
  )
)

plotData <- bind_rows(
  sigma_draws |> mutate(type = "full posterior draws"),
  out |> mutate(type = "posterior draws from mean model")
)

save(plotData, file = here("data/2025/wentworth/sigma_draws.RData"))

q()

ggplot(plotData, aes(x = sigma, fill = type, group = type)) +
  geom_density(alpha = 0.5) +
  labs(title = "Posterior Draws of Sigma", x = "Sigma", fill = "Type") +
  theme_minimal()
