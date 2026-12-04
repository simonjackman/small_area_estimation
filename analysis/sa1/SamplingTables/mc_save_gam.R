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

sample_f <- function(m, n_draws = 1) {
  x_seq  <- seq(min(m$model[[2]]), max(m$model[[2]]), length.out = 100)
  newdat <- setNames(data.frame(x_seq), names(m$model)[2])

  Xp      <- predict(m, newdata = newdat, type = "lpmatrix")   # 100 x p
  beta_draws <- MASS::mvrnorm(n_draws, coef(m), m$Vp)          # n_draws x p
  f_draws    <- Xp %*% beta_draws                              # 100 x n_draws

  tibble(x = x_seq, y = f_draws)   # each column of f is one draw of f-hat
}

getFit <- function(m){
  ## over domain of x, create grid of x values, predict fitted values, and get residuals
  x_seq <- seq(min(m$model[[2]]), max(m$model[[2]]), length.out = 100)
  pred <- predict(m, newdata = setNames(data.frame(x_seq), names(m$model)[2]), se.fit = FALSE)
  out <- tibble(x=x_seq,y=pred)
  return(out)
}

getFitWrapper <- function(df){
  require(mgcv)
  m <- list()
  m[[1]] <- gam(theta ~ s(sa1_jewish), data = df, weights = n_k)
  m[[2]] <- gam(theta ~ s(sa1_no_religion), data = df, weights = n_k)
  m[[3]] <- gam(theta ~ s(sa1_professional), data = df, weights = n_k)

  out <- tibble(out =  map(m, sample_f)) |> 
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

parallel::clusterExport(cl, varlist = c("getFit", "getFitWrapper", "sample_f", "covars", "tmp"))

yhat_draws <- parallel::parLapplyLB(cl, chunks, function(f) {
  df <- fst::read_fst(f) |>
    filter(party == "Teal")

  selection <- df |> distinct(chain,iter) |> slice_sample(n=10L)

  df <- df |> 
    semi_join(selection, by = c("chain", "iter")) |>  # keep only the selected draws
    left_join(
      covars |>
        select(SA1, sa1_jewish, sa1_no_religion, sa1_professional),
      by = "SA1"
    ) |>
    left_join(tmp, by = "SA1") 

  out <- df |>
    group_nest(chain, iter) |>
    mutate(out = map(data, getFitWrapper)) |>
    ungroup() |>
    unnest(out) |>
    select(-data) |> 
    unnest(out)

  message(sprintf("done: %s", basename(f)))
  out
})

yhat_draws <- bind_rows(yhat_draws, .id = "batch")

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

out <- lapply(m,getFit) 
out <- bind_rows(out, .id="covar")
out <- out |> 
  mutate(
    covar = case_when(
      covar == "1" ~ "jewish",
      covar == "2" ~ "no_religion",
    covar == "3" ~ "professional"
  )
)

yhat_at_mean <- out

save(yhat_at_mean, yhat_draws, d, file = here("data/2025/wentworth/yhat_covariate_draws.RData"))

q()

ggplot(plotData, aes(x = sigma, fill = type, group = type)) +
  geom_density(alpha = 0.5) +
  labs(title = "Posterior Draws of Sigma", x = "Sigma", fill = "Type") +
  theme_minimal()
