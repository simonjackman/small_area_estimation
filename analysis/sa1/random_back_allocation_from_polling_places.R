# random allocation from polling places back to SA1s, given A
library(tidyverse)
library(here)

library(extraDistr)
library(parallel)

my_sample <- function(s, A_int, V_counts, seed = 42L) {
  set.seed(seed + s)
  P <- ncol(V_counts); K <- ncol(A_int); J <- nrow(A_int)

  votes_sa1 <- matrix(0L, K, P)

  # loop over polling places
  for (j in seq_len(J)) {
    cat(sprintf("Processing polling place %d/%d...\n", j, J))
    ## turn each V_counts row matrix into a vector of length n_j
    voters <- rep(1:P, times = V_counts[j, ]) 
    ## randomly shuffle voters and assign to SA1s according to A_int
    voters <- sample(voters)  # random shuffle
    active <- which(A_int[j, ] > 0)  # SA1s with voters at pp j
    if (length(active) == 0L) next  # skip if no active SA
    #ord <- active[sample.int(length(active))]  # random order of active SA1s
    ord <- active
    start <- 1L
    for (idx in seq_len(length(active) - 1L)) {
      k <- ord[idx]
      n_k <- A_int[j, k]
      if (n_k == 0L) next
      draw <- sample.int(length(voters),size=n_k,replace=FALSE)
      votes_sa1[k, ] <- votes_sa1[k, ] + tabulate(voters[draw], nbins = P)
      voters <- voters[-draw]  # remove drawn voters
      start <- start + n_k
    }

    # Last SA1 gets remainder exactly — ensures exact column margins
    k <- ord[length(active)]
    n_k <- A_int[j, k]
    if (n_k > 0L) {
      cat("we have", length(voters), "voters left for last SA1\n")
      cat("and we're expecting to draw", n_k, "voters for last SA1\n")
      draw <- sample.int(length(voters), size = n_k, replace = FALSE)
      votes_sa1[k, ] <- votes_sa1[k, ] + tabulate(voters[draw], nbins = P)
    }
  }

  return(votes_sa1)
}


sample_theta <- function(
  A_int, 
  V_counts, n_samples = 50000L, n_cores = parallel::detectCores(logical = FALSE) - 1L, seed = 42L) {

  J <- nrow(A_int); K <- ncol(A_int); P <- ncol(V_counts)

  # Row-normalise A_int to probability weights (rows already sum to n_j_V,
  # but we need integer draws so keep as integers via rounding)
  n_j <- rowSums(A_int)
  n_k <- colSums(A_int)

  # Pre-shuffle SA1 order per polling place to remove last-SA1 determinism
  # Fixed per call (reproducible), varied per sample inside worker
  sa1_orders <- lapply(seq_len(J), function(j) which(A_int[j, ] > 0))

  # Single-sample worker — returns a K x P integer vote matrix
  one_sample <- function(s) {
    set.seed(seed + s)
    votes_sa1 <- matrix(0L, K, P)

    for (j in seq_len(J)) {
      active   <- sa1_orders[[j]]          # SA1s with voters at pp j
      n_active <- length(active)
      if (n_active == 0L) next

      # Randomise SA1 order each sample
      ord      <- active[sample.int(n_active)]
      remaining <- as.integer(V_counts[j, ])

      for (idx in seq_len(n_active - 1L)) {
        k     <- ord[idx]
        n_k   <- A_int[j, k]
        if (n_k == 0L) next
        draw  <- extraDistr::rmvhyper(nn = 1L, n = remaining, k = n_k)[1L, ]
        votes_sa1[k, ] <- votes_sa1[k, ] + draw
        remaining      <- remaining - draw
      }
      # Last SA1 gets remainder exactly — ensures exact column margins
      votes_sa1[ord[n_active], ] <- votes_sa1[ord[n_active], ] + remaining
    }

    # Row-normalise to Theta
    totals <- rowSums(votes_sa1)
    totals[totals == 0L] <- NA_real_
    votes_sa1 / totals   # K x P
  }

  # Parallel over samples
  cat(sprintf("Sampling %d replicates across %d cores...\n", n_samples, n_cores))
  t0 <- proc.time()

  cl <- parallel::makeCluster(n_cores)
  parallel::clusterExport(cl, varlist = c("sa1_orders", "A_int", "V_counts", "K", "P", "seed"), envir = environment())
  parallel::clusterEvalQ(cl, library(extraDistr))

  results <- parallel::parLapply(cl, seq_len(n_samples), one_sample)

  parallel::stopCluster(cl)

  elapsed <- (proc.time() - t0)[["elapsed"]]
  cat(sprintf("Done in %.1fs (%.1f samples/sec)\n", elapsed, n_samples / elapsed))

  # Stack into n_samples x K x P array
  out <- array(
    unlist(results, use.names = FALSE),
    dim      = c(K, P, n_samples),
    dimnames = list(colnames(A_int), colnames(V_counts), NULL)
  )

  # Return as n_samples x K x P (conventional ordering)
  aperm(out, c(3L, 1L, 2L))
}

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)

seed <- 42
theta <- my_sample(42,A_raw, V_counts, seed = seed)

all(rowSums(theta) == colSums(A_raw))

theta <- sample_theta(A_raw, V_counts, n_samples = 25000L, n_cores = 24L, seed = 123L)

getCIs <- function(theta_k,A_raw) {
  n_k <- colSums(A_raw) |> as_tibble(rownames = "SA1") |> rename(n_k = value)
  m <- apply(theta_k, c(2,3), mean) |> as_tibble(rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "mean")
  cis <- apply(theta_k, c(2,3), function(x) quantile(x, c(0.025, 0.975)))
  lo <- cis[1,,] |> as_tibble(rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "lo")
  hi <- cis[2,,] |> as_tibble(rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "hi")
  return(
    left_join(m, lo, by = c("SA1","party")) |> 
      left_join(hi, by = c("SA1","party")) |> 
      left_join(n_k, by = "SA1")
  )
}

plotData <- getCIs(theta, A_raw)

plotData |> 
  filter(party=="Teal") |> 
  arrange(desc(mean))

## compute PRAE
n_j <- rowSums(A_raw)
n_k <- colSums(A_raw)
Y   <- sweep(V_counts, 1, n_j, "/")   # vote shares J x P
B_mat <- t(sweep(A_raw, 2, n_k, "/"))   # K x J
theta_prae <- array(NA_real_, c(dim(A_raw)[2], dim(Y)[2]))  # K x P
for (p in seq_len(dim(Y)[2])) {
  for (k in seq_len(dim(A_raw)[2])) {
    theta_prae[k,p] <- sum(B_mat[k,] * Y[,p])
  }
}

table(abs(rowSums(theta_prae) - 1)>.Machine$double.eps)
theta_prae <- sweep(theta_prae, 1, rowSums(theta_prae), "/")  # renormalise to sum to 1
table(abs(rowSums(theta_prae) - 1)>.Machine$double.eps)
dimnames(theta_prae) <- list(colnames(A_raw), colnames(V_counts))
theta_prae <- as_tibble(theta_prae, rownames = "SA1") |>
  pivot_longer(-SA1, names_to = "party", values_to = "prae")

plotData <- left_join(
  plotData, 
  theta_prae, by = c("SA1", "party")
  )  |> 
  mutate(delta = mean - prae)

save("plotData", file = here("data/2025/Wentworth/plotData_smh.RData"))


