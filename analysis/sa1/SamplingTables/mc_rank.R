# monte carlo, method of composition for sigma from a GAM 
# SA1 theta regressed on SA1 covariates, with a smoothed error distribution (GAM with Gaussian family)
library(here)
library(tidyverse)
library(mgcv)

library(fst)

chunks <- list.files(here("data/2025/wentworth/theta_chunks/uniform"),
                     pattern = "\\.fst$", full.names = TRUE)

cl <- parallel::makeCluster(24L)
on.exit(parallel::stopCluster(cl), add = TRUE)

parallel::clusterEvalQ(cl, {
  library(tidyverse)
  library(fst)
})

make_rank <- parallel::parLapplyLB(cl, chunks, function(f) {
  require(data.table)
  df <- fst::read_fst(f)
    group_by(chain,iter,party) |> 
    mutate(r = frank(theta)) |> 
    ungroup()

  ## decile computations
  #df <- df |>
  #  group_by(chain, iter, party) |>
  #  mutate(decile = ntile(theta, 10)) |>
  #  ungroup()

  ## aggregate to counts of SA1s in each rank for each party, by chain and iteration
  df_r <- df |>
    select(chain,iter,SA1,party,r) |
    count(SA1,party,r)

  #df_d <- df |>
  #  select(chain,iter,SA1,party,decile) |> 
  #  count(SA1,party,decile)

  message(sprintf("done: %s", basename(f)))
  df_r
})

ranks <- bind_rows(make_rank, .id = "batch") |> 
  summarise(n = sum(n), .by = c(SA1, party, r))

## round ranks down
ranks <- ranks |> 
  mutate(r = as.integer(floor(r))) |> 
  summarise(n = sum(n), .by = c(SA1, party, r))

## convert counts of ranks to counts of deciles
ranks_deciles <- ranks |> 
  select(-any_of(c("p_rank","p_sa1"))) |>
  mutate(decile = ntile(r, 10), .by = c(SA1, party)) |>
  summarise(n_decile = sum(n), .by = c(SA1, party, decile)) |> 
  mutate(p_decile = n_decile / sum(n_decile), .by = c(SA1, party)) 

ranks_quintiles <- ranks |> 
  select(-any_of(c("p_rank","p_sa1"))) |>
  mutate(quintile = ntile(r, 5), .by = c(SA1, party)) |>
  summarise(n_quintile = sum(n), .by = c(SA1, party, quintile)) |> 
  mutate(p_quintile = n_quintile / sum(n_quintile), .by = c(SA1, party))

ranks_terciles <- ranks |> 
  select(-any_of(c("p_rank","p_sa1"))) |>
  mutate(tercile = ntile(r, 3), .by = c(SA1, party)) |>
  summarise(n_tercile = sum(n), .by = c(SA1, party, tercile)) |> 
  mutate(p_tercile = n_tercile / sum(n_tercile), .by = c(SA1, party))

## compute SA1's probability of occupying each rank for each party
ranks <- ranks |> 
  group_by(party, r) |> 
  mutate(p_rank = n / sum(n)) |>

  ungroup() |> 
  group_by(SA1, party) |>
  mutate(p_sa1 = n/sum(n)) |>
  ungroup()

save(ranks, ranks_deciles, ranks_quintiles, ranks_terciles, file = here("data/2025/wentworth/mc_ranks.RData"))

q()


