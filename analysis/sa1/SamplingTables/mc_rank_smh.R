# Compute rank/decile/quintile/tercile distributions from SMH theta chunks.
# Mirrors mc_rank.R but reads from theta_chunks/smh (no "chain" column).

library(here)
library(tidyverse)
library(fst)

chunks <- list.files(here("data/2025/wentworth/theta_chunks/smh"),
                     pattern = "\\.fst$", full.names = TRUE)

cl <- parallel::makeCluster(24L)
on.exit(parallel::stopCluster(cl), add = TRUE)

parallel::clusterEvalQ(cl, {
  library(tidyverse)
  library(fst)
})

make_rank <- parallel::parLapplyLB(cl, chunks, function(f) {
  df <- fst::read_fst(f) |>          # columns: iter, SA1, party, theta
    group_by(iter, party) |>
    mutate(r = rank(theta, ties.method = "average")) |>
    ungroup()

  df_r <- df |>
    select(iter, SA1, party, r) |>
    count(SA1, party, r)

  message(sprintf("done: %s", basename(f)))
  df_r
})

ranks <- bind_rows(make_rank, .id = "batch") |>
  summarise(n = sum(n), .by = c(SA1, party, r))

## round to integer ranks
ranks <- ranks |>
  mutate(r = as.integer(floor(r))) |>
  summarise(n = sum(n), .by = c(SA1, party, r))

## decile, quintile, tercile distributions
## Note: ntile(r, g) divides the *observed rank values* for each SA1 into g
## equal-count buckets, approximating the global n-tile when ranks span 1:K.
ranks_deciles <- ranks |>
  mutate(decile   = ntile(r, 10), .by = c(SA1, party)) |>
  summarise(n_decile = sum(n), .by = c(SA1, party, decile)) |>
  mutate(p_decile = n_decile / sum(n_decile), .by = c(SA1, party))

ranks_quintiles <- ranks |>
  mutate(quintile = ntile(r, 5), .by = c(SA1, party)) |>
  summarise(n_quintile = sum(n), .by = c(SA1, party, quintile)) |>
  mutate(p_quintile = n_quintile / sum(n_quintile), .by = c(SA1, party))

ranks_terciles <- ranks |>
  mutate(tercile  = ntile(r, 3), .by = c(SA1, party)) |>
  summarise(n_tercile = sum(n), .by = c(SA1, party, tercile)) |>
  mutate(p_tercile = n_tercile / sum(n_tercile), .by = c(SA1, party))

## SA1-level rank probabilities
ranks <- ranks |>
  mutate(p_rank = n / sum(n), .by = c(party, r)) |>
  mutate(p_sa1  = n / sum(n), .by = c(SA1, party))

save(ranks, ranks_deciles, ranks_quintiles, ranks_terciles,
     file = here("data/2025/wentworth/mc_ranks_smh.RData"))

q()
