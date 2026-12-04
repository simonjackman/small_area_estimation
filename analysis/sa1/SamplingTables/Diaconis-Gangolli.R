# Diaconis-Gangolli sampler for sampling from the set of contingency tables with fixed margins.

library(here)
library(tidyverse)

system("R CMD SHLIB analysis/sa1/mcmc_table.c")
# -------------------------------------------------------
# Check and load compiled shared library
# -------------------------------------------------------
load_mcmc_table <- function(so_path = here("analysis/sa1/mcmc_table.so")) {
  if (!file.exists(so_path)) {
    stop("Shared library not found. Compile with:\n",
         "  R CMD SHLIB analysis/sa1/mcmc_table.c")
  }
  if (is.loaded("mcmc_table_c")) {
    dyn.unload(so_path)
  } 
  dyn.load(so_path)
  cat("Loaded:", so_path, "\n")
}

load_mcmc_table()

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)

set.seed(42)

J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
n_j <- rowSums(A_raw); n_k <- colSums(A_raw)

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

mcmc_table <- function(tab, n_iter = 1e6, thin = 1000) {
  # tab is n_active x P integer matrix with fixed row and col sums
  nr <- nrow(tab); nc <- ncol(tab)
  samples <- vector("list", n_iter %/% thin)
  s <- 0L
  for (iter in seq_len(n_iter)) {
    # print progress every 100k iterations
    if (iter %% 100000 == 0) cat(sprintf("Iteration %d / %d\n", iter, n_iter))
    # pick random 2x2 submatrix
    r <- sample.int(nr, 2); cc <- sample.int(nc, 2)
    delta <- if (runif(1) < 0.5) 1L else -1L
    # checkerboard move: +d, -d, -d, +d
    new_vals <- tab[r, cc] + delta * matrix(c(1L,-1L,-1L,1L), 2, 2)
    if (all(new_vals >= 0L)) tab[r, cc] <- new_vals
    if (iter %% thin == 0) { s <- s + 1L; samples[[s]] <- tab }
  }
  samples
}

mcmc_table_c <- function(tab, n_iter = 10e6, thin = 5000) {
  storage.mode(tab) <- "integer"
  .Call("mcmc_table_c", tab, as.integer(n_iter), as.integer(thin))
}

accumulate_chains_c <- function(N_kp_out, chains_j, active_k, n_samp, K) {
  .Call("accumulate_chains_c",
        N_kp_out,
        chains_j,
        as.integer(active_k),
        as.integer(n_samp),
        as.integer(K))
  invisible(N_kp_out)   # modified in place
}

## get a starting table for each j
library(lpSolve)

feasible_table <- function(j, A_raw, V_counts) {
  active_k <- which(A_raw[j,] > 0)
  a_j      <- as.integer(A_raw[j, active_k])   # row sums (SA1 totals)
  v_j      <- as.integer(V_counts[j, ])         # col sums (party totals)
  K_j      <- length(active_k)
  P        <- length(v_j)

  # lp.transport minimises cost subject to supply (rows) and demand (cols)
  # Use zero cost — we just want any feasible integer solution
  res <- lp.transport(
    cost.mat  = matrix(0L, K_j, P),
    row.signs = rep("=", K_j),
    row.rhs   = a_j,
    col.signs = rep("=", P),
    col.rhs   = v_j,
    integers  = seq_len(K_j * P)
  )

  if (res$status != 0) stop(sprintf("PP %d: no feasible solution (status %d)", j, res$status))

  matrix(as.integer(res$solution), K_j, P,
         dimnames = list(names(active_k), names(v_j)))
}

tab_init <- feasible_table(1, A_raw, V_counts)
colSums(tab_init) - V_counts[1,]
rowSums(tab_init) - A_raw[1,which(A_raw[1,]>0)] 

## multiple starts --------------------------------
feasible_table_random <- function(j, A_raw, V_counts, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  active_k <- which(A_raw[j,] > 0)
  a_j      <- as.integer(A_raw[j, active_k])
  v_j      <- as.integer(V_counts[j, ])
  K_j      <- length(active_k)
  P        <- length(v_j)

  res <- lp.transport(
    cost.mat  = matrix(runif(K_j * P), K_j, P),  # random costs -> different vertex
    row.signs = rep("=", K_j),
    row.rhs   = a_j,
    col.signs = rep("=", P),
    col.rhs   = v_j,
    integers  = seq_len(K_j * P)
  )
  matrix(as.integer(res$solution), K_j, P,
         dimnames = list(names(active_k), names(v_j)))
}

j <- 1
n_starts <- 24   # one per core
starts <- replicate(n_starts, 
  feasible_table_random(j, A_raw, V_counts), 
  simplify = FALSE
)

# check diversity: L1 distances between all pairs of starts
start_mats <- sapply(starts, as.vector)
pairwise_l1 <- dist(t(start_mats), method = "manhattan")
summary(as.vector(pairwise_l1))

library(parallel)

cl <- makeCluster(24)
clusterEvalQ(cl, library(coda))
clusterEvalQ(cl, dyn.load(here::here("analysis/sa1/mcmc_table.so")))
clusterExport(cl, c("mcmc_table_c", "starts"))

chains <- parLapply(cl, starts, function(tab0) {
  samps <- mcmc_table_c(tab0, n_iter = 10e6, thin = 5000)
  as.mcmc(samps[,34, 4])
})

stopCluster(cl)

gelman.diag(chains)

# production run
# over all J polling places
run_dg_sampler <- function(A_raw, V_counts,
                            n_chains   = 8,
                            n_iter     = 10e6,
                            thin       = 5000,
                            n_cores    = 24) {

  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_k    <- colSums(A_raw)
  n_samp <- as.integer(n_iter / thin)

  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterEvalQ(cl, {
    dyn.load(here::here("analysis/sa1/mcmc_table.so"))
  })
  clusterExport(cl, c("mcmc_table_c", "feasible_table_random",
                      "A_raw", "V_counts", "n_iter", "thin"),
                envir = environment())

  # Output: (n_chains * n_samp) x K x P
  # Row (ch-1)*n_samp + b is the b-th draw from chain ch,
  # accumulated consistently over all J polling places.
  # Every row should sum to n_k -- this is the key invariant.
  N_kp_samples <- array(0L, c(n_chains * n_samp, K, P))

  cat(sprintf("Running DG sampler: J=%d PPs, %d chains x %d samples\n",
              J, n_chains, n_samp))

  for (j in seq_len(J)) {

    active_k <- which(A_raw[j, ] > 0)
    if (length(active_k) == 0) next
    n_active <- length(active_k)

    cat(sprintf("  PP %2d/%d: n_active=%d ... ", j, J, n_active))
    t0 <- proc.time()["elapsed"]

    starts_j <- replicate(n_chains,
                  feasible_table_random(j, A_raw, V_counts),
                  simplify = FALSE)
    cat(sprintf("\n     starts acquired (%.1fs), sampling ... ", proc.time()["elapsed"] - t0))

    # each worker returns n_samp x n_active x P integer array
    raw_chains_j <- parLapply(cl, starts_j, function(tab0) {
      mcmc_table_c(tab0, n_iter = n_iter, thin = thin)
    })
    cat(sprintf("\n     sampling done (%.1fs), accumulating chains ... ", proc.time()["elapsed"] - t0))

    # accumulate in C: avoids n_chains x n_active R slice assignments
    accumulate_chains_c(N_kp_samples, raw_chains_j, active_k, n_samp, K)

    elapsed <- proc.time()["elapsed"] - t0
    cat(sprintf("\n     done (%.1fs)\n", elapsed,"\n"))
  }

  # sanity check: max deviation of row sums from n_k
  rs           <- rowSums(N_kp_samples, dims = 2)   # (n_chains*n_samp) x K
  discrepancy  <- max(abs(sweep(rs, 2, n_k, "-")))
  cat(sprintf("\nMax row-sum discrepancy from n_k: %g\n", discrepancy))

  theta_k <- sweep(N_kp_samples, 2, n_k, "/")
  theta_k[is.nan(theta_k)] <- 0
  dimnames(theta_k) <- list(NULL, colnames(A_raw), colnames(V_counts))

  list(theta_k  = theta_k,
       N_kp     = N_kp_samples,
       n_samp   = n_samp,
       n_chains = n_chains)
}


result <- run_dg_sampler(A_raw, V_counts, n_chains = 20, n_iter = 50E6, thin = 50E6/5E3, n_cores = 20)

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

plotData <- getCIs(result$theta_k, A_raw)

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

plotData |> 
  filter(party=="Teal") |> 
  arrange(desc(abs(delta)))

ggplot(
  plotData,
  aes(x=prae,y=mean)
  ) +
  geom_abline() + 
  geom_errorbar(aes(ymin=lo,ymax=hi), linewidth=0.2, colour = gray(.95)) +
  geom_point(shape=1) +
  facet_wrap(~party) +
  theme_minimal()

