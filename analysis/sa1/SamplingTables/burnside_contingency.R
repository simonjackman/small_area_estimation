# -------------------------------------------------------
# sample_theta_burnside
#
# Uses lumped_burnside_c (C implementation) via a socket
# cluster for reliable cross-platform parallelism.
#
# Each polling place j runs `n_chains` independent chains
# from different feasible starting tables (via lp.transport
# with random costs). Chain ch at polling place j contributes
# its n_samp samples to output rows (ch-1)*n_samp + 1:ch*n_samp,
# accumulating integer counts N_kp[b,k,p] = sum_j N_{jkp}(b).
# -------------------------------------------------------

library(here)
library(tidyverse)

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)

set.seed(42)

J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
n_j <- rowSums(A_raw); n_k <- colSums(A_raw)

dyn.load(here("analysis/sa1/SamplingTables/burnside_contingency.so"))

lumped_burnside_step_c <- function(T0) {
  storage.mode(T0) <- "integer"
  .Call("lumped_burnside_step_c", T0)
}

lumped_burnside_c <- function(T0, reps = 10000L, thin = 1L, burnin = 0L) {
  storage.mode(T0) <- "integer"
  .Call("lumped_burnside_c", T0,
        as.integer(reps), as.integer(thin), as.integer(burnin))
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

feasible_table_prae <- function(j, A_raw, V_counts) {
  active_k <- which(A_raw[j,] > 0)
  a_j      <- as.integer(A_raw[j, active_k])
  v_j      <- as.integer(V_counts[j,])
  K_j      <- length(active_k)
  P        <- length(v_j)
  n_j      <- sum(a_j)

  # PRAE: maximum entropy interior point
  T0 <- matrix(0L, K_j, P)
  for (p in seq_len(P)) {
    raw     <- a_j * v_j[p] / n_j
    T0[,p]  <- as.integer(round(raw))
  }

  res <- lp.transport(
    cost.mat  = matrix(as.numeric(T0), nrow(T0), ncol(T0)),
    row.signs = rep("=", length(a_j)),
    row.rhs   = as.integer(a_j),
    col.signs = rep("=", length(v_j)),
    col.rhs   = as.integer(v_j),
    integers  = seq_len(length(a_j) * length(v_j))
)

  T0 <- matrix(as.integer(res$solution), length(a_j), length(v_j))

  dimnames(T0) <- list(names(active_k), names(v_j))

  # Verify
  stopifnot(all(rowSums(T0) == a_j), all(colSums(T0) == v_j))
  T0
}

sample_theta_burnside <- function(A_raw, V_counts,
                                   n_chains    = 4L,
                                   pp_batch    = 6L,
                                   reps        = 10000L,
                                   thin        = 10L,
                                   burnin      = 1000L,
                                   n_cores     = 24L,
                                   seed        = NULL,   # integer seed for clusterSetRNGStream
                                   tab0_list   = NULL,   # list[[j]][[ch]] of starting tables; NULL -> feasible_table_prae
                                   so_path     = here::here("analysis/sa1/SamplingTables/burnside_contingency.so")) {

  J      <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_k    <- colSums(A_raw)
  n_samp  <- as.integer((reps - burnin) / thin)
  stopifnot(n_chains * pp_batch <= n_cores)

  cat(sprintf(
    "Burnside sampler: J=%d PPs, %d chains x %d samples\n  %d PPs/batch x %d chains = %d jobs/batch on %d cores\n",
    J, n_chains, n_samp, pp_batch, n_chains, pp_batch * n_chains, n_cores
  ))

  # Socket cluster
  cl <- parallel::makeCluster(n_cores)
  parallel::clusterSetRNGStream(cl, iseed = seed)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  parallel::clusterExport(
    cl,
    varlist = c("so_path", "feasible_table_random","feasible_table_prae",
                "A_raw", "V_counts",
                "reps", "thin", "burnin"),
    envir = environment()
  )
  parallel::clusterEvalQ(cl, {
    library(lpSolve)
    dyn.load(so_path)
    lumped_burnside_c <- function(T0, reps, thin, burnin) {
      storage.mode(T0) <- "integer"
      .Call("lumped_burnside_c", T0,
            as.integer(reps), as.integer(thin), as.integer(burnin))
    }
  })

  # Per-chain accumulator: list of n_chains integer arrays, each n_samp x K x P
  # Chain ch, sample b, SA1 k, party p: N_kp_chains[[ch]][b, k, p]
  # After accumulating over all J polling places, row b sums to n_k[k]
  N_kp_chains <- replicate(n_chains,
                   array(0L, c(n_samp, K, P)),
                   simplify = FALSE)

  # Final table state per (j, chain): used to resume chain in next batch
  final_tabs <- vector("list", J)
  for (j in seq_len(J)) final_tabs[[j]] <- vector("list", n_chains)

  # Process PPs in batches of pp_batch
  pp_active <- which(rowSums(A_raw) > 0)
  batches   <- split(pp_active, ceiling(seq_along(pp_active) / pp_batch))

  for (bi in seq_along(batches)) {

    batch <- batches[[bi]]
    t0    <- proc.time()["elapsed"]
    cat(sprintf("  Batch %d/%d: PPs %s ... ",
                bi, length(batches), paste(batch, collapse = ",")))

    # Flat job list: one entry per (j, chain) pair
    jobs <- vector("list", length(batch) * n_chains)
    ji   <- 1L
    for (j in batch) {
      for (ch in seq_len(n_chains)) {
        tab0 <- if (is.null(tab0_list)) {
          feasible_table_prae(j, A_raw, V_counts)
        } else {
          tab0_list[[j]][[ch]]
        }
        jobs[[ji]] <- list(j = j, ch = ch, tab0 = tab0)
        ji <- ji + 1L
      }
    }

    # Dispatch all pp_batch * n_chains jobs simultaneously -- all cores used
    results <- parallel::parLapply(cl, jobs, function(job) {
      arr <- lumped_burnside_c(job$tab0, reps = reps, thin = thin, burnin = burnin)
      list(j = job$j, ch = job$ch, arr = arr)
    })

    # Accumulate into per-chain arrays; capture final table state per (j, ch)
    for (res in results) {
      j        <- res$j
      ch       <- res$ch
      samp_arr <- res$arr                     # n_samp x n_active x P
      active_k <- which(A_raw[j, ] > 0)
      for (ii in seq_along(active_k)) {
        k <- active_k[ii]
        N_kp_chains[[ch]][, k, ] <- N_kp_chains[[ch]][, k, ] +
                                     samp_arr[, ii, ]
      }
      # last thinned table -> valid resume state for next batch
      final_tabs[[j]][[ch]] <- samp_arr[dim(samp_arr)[1], , ]
    }

    elapsed <- proc.time()["elapsed"] - t0
    cat(sprintf("done (%.1fs)\n", elapsed))
  }

  # Verify: every row of every chain should sum to n_k
  discrepancies <- sapply(seq_len(n_chains), function(ch) {
    rs <- rowSums(N_kp_chains[[ch]], dims = 2)    # n_samp x K
    max(abs(sweep(rs, 2, n_k, "-")))
  })
  cat(sprintf("\nMax row-sum discrepancy by chain: %s\n",
              paste(round(discrepancies, 4), collapse = ", ")))

  # Normalise each chain to vote shares: theta_chains[[ch]][b, k, p]
  theta_chains <- lapply(N_kp_chains, function(N) {
    th <- sweep(N, 2, n_k, "/")
    th[is.nan(th)] <- 0
    dimnames(th) <- list(NULL, colnames(A_raw), colnames(V_counts))
    th
  })

  # Pooled theta_k: rbind all chains along sample dimension [n_chains*n_samp, K, P]
  theta_k <- do.call(function(...) abind::abind(..., along = 1), theta_chains)

  list(
    theta_k      = theta_k,          # pooled: (n_chains*n_samp) x K x P
    theta_chains = theta_chains,     # per-chain list for Gelman-Rubin
    N_kp_chains  = N_kp_chains,      # raw integer counts per chain
    final_tabs   = final_tabs,       # list[[j]][[ch]]: last table, for chain resumption
    n_samp       = n_samp,
    n_chains     = n_chains
  )
}

# -------------------------------------------------------
# Batching wrapper for sample_theta_burnside
# Runs the Burnside chain in sequential batches, resuming chain state between
# batches, and accumulates per-cell histograms so the full theta array never
# needs to exist beyond one batch at a time.
# -------------------------------------------------------

sample_burnside_batched <- function(
    A_raw, V_counts,
    n_batches       = 10L,
    n_samp_per_batch = 1000L,  # thinned samples kept per batch
    thin            = 10L,
    burnin          = 1000L,   # applied to first batch only
    n_chains        = 4L,
    pp_batch        = 6L,
    n_bins          = 1000L,
    master_seed     = 1234L,
    n_cores         = 24L,
    so_path         = here::here("analysis/sa1/SamplingTables/burnside_contingency.so"),
    out_dir         = NULL,          # if set, write one fst chunk per batch
    save_parties    = NULL           # character vector of party names to save; NULL = all
) {
  K <- ncol(A_raw); P <- ncol(V_counts)

  # seeds: one per batch
  set.seed(master_seed)
  batch_seeds <- sample.int(.Machine$integer.max, n_batches)

  # histogram accumulators — O(n_bins * K * P), fixed regardless of n_batches
  breaks   <- seq(0, 1, length.out = n_bins + 1L)
  hist_acc <- array(0L,  dim = c(n_bins, K, P))
  sum_acc  <- array(0.0, dim = c(K, P))
  n_done   <- 0L

  # fst chunk output setup
  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    p_save <- if (is.null(save_parties)) colnames(V_counts) else save_parties
    p_idx  <- match(p_save, colnames(V_counts))
  }

  # normalisation index (exclude INF category, normalise non-INF vote shares)
  inf_idx <- which(colnames(V_counts) == "INF")
  non_inf <- seq_len(P)
  if (length(inf_idx)) non_inf <- non_inf[-inf_idx]

  tab0_list <- NULL   # NULL -> feasible_table_prae on first batch

  for (b in seq_len(n_batches)) {
    cat(sprintf("\n=== Outer batch %d / %d ===\n", b, n_batches))

    reps_b   <- if (b == 1L) burnin + n_samp_per_batch * thin else n_samp_per_batch * thin
    burnin_b <- if (b == 1L) burnin else 0L

    res <- sample_theta_burnside(
      A_raw, V_counts,
      n_chains  = n_chains,
      pp_batch  = pp_batch,
      reps      = reps_b,
      thin      = thin,
      burnin    = burnin_b,
      n_cores   = n_cores,
      seed      = batch_seeds[b],
      tab0_list = tab0_list,
      so_path   = so_path
    )

    theta <- res$theta_k   # (n_chains * n_samp_per_batch) x K x P

    # normalise vote shares (exclude INF, re-scale non-INF to sum to 1)
    rs <- rowSums(theta[, , non_inf, drop = FALSE], dims = 2)   # samples x K
    theta[, , non_inf] <- theta[, , non_inf] /
      array(rs, dim = c(dim(theta)[1:2], length(non_inf)))
    theta[is.nan(theta)] <- 0

    # accumulate
    sum_acc <- sum_acc + apply(theta, c(2L, 3L), sum)
    for (p in seq_len(P))
      for (k in seq_len(K))
        hist_acc[, k, p] <- hist_acc[, k, p] +
          tabulate(findInterval(theta[, k, p], breaks,
                                rightmost.closed = TRUE),
                   nbins = n_bins)

    n_done    <- n_done + dim(theta)[1]
    tab0_list <- res$final_tabs   # resume from last thinned table

    # write raw theta draws to fst chunk (long format: one row per draw x SA1 x party)
    if (!is.null(out_dir)) {
      theta_sub <- theta[, , p_idx, drop = FALSE]   # n_draws x K x n_p
      n_draws   <- dim(theta_sub)[1]                # n_chains * n_samp_per_batch
      n_p       <- length(p_idx)
      # cumulative per-chain iteration numbers (n_done already incremented)
      per_chain_done <- n_done / n_chains
      local_iter     <- rep(seq_len(n_samp_per_batch), times = n_chains)
      global_iter    <- per_chain_done - n_samp_per_batch + local_iter
      # as.vector() reads column-major: draw varies fastest, then k, then p
      chunk_df <- data.frame(
        chain = rep(rep(seq_len(n_chains), each = n_samp_per_batch), times = K * n_p),
        iter  = rep(global_iter,                                      times = K * n_p),
        SA1   = rep(rep(colnames(A_raw),   each = n_draws),           times = n_p),
        party = rep(p_save,                each = n_draws * K),
        theta = as.vector(theta_sub)
      )
      fst::write_fst(chunk_df,
                     file.path(out_dir, sprintf("theta_uniform_%04d.fst", b)),
                     compress = 50)
      rm(chunk_df, theta_sub)
    }

    rm(res, theta); gc()

    ## save to tmp as we go, so we have intermediate results even if we don't finish all batches
    mean_arr <- sum_acc / n_done
    #save(mean_arr, hist_acc, sum_acc, n_done, file = here("data/2025/wentworth/theta_k_burnside_tmp.RData"))
  }

  # recover quantiles from cumulative histograms
  quant_from_hist <- function(counts, probs = c(0.025, 0.975)) {
    cdf <- cumsum(counts); n <- cdf[n_bins]
    vapply(probs, \(p) breaks[min(findInterval(p * n, cdf) + 1L, n_bins)],
           numeric(1))
  }

  mean_arr <- sum_acc / n_done
  lo_arr   <- array(NA_real_, c(K, P))
  hi_arr   <- array(NA_real_, c(K, P))
  for (p in seq_len(P))
    for (k in seq_len(K)) {
      q <- quant_from_hist(hist_acc[, k, p])
      lo_arr[k, p] <- q[1]; hi_arr[k, p] <- q[2]
  }

  dn <- list(colnames(A_raw), colnames(V_counts))
  dimnames(mean_arr) <- dimnames(lo_arr) <- dimnames(hi_arr) <- dn

  list(mean = mean_arr, lo = lo_arr, hi = hi_arr,
       n_total = n_done, hist = hist_acc)
}

# -------------------------------------------------------

  # Small test table
  T0 <- matrix(c(10L, 5L, 3L,
                  2L,  8L, 6L,
                  4L,  1L, 9L),
               nrow = 3, ncol = 3, byrow = TRUE)

  cat("Starting table:\n"); print(T0)
  cat("Row sums:", rowSums(T0), "\n")
  cat("Col sums:", colSums(T0), "\n\n")

  # One step
  T1 <- lumped_burnside_step_c(T0)
  cat("After one step:\n"); print(T1)
  cat("Row sums:", rowSums(T1), "-- should equal", rowSums(T0), "\n")
  cat("Col sums:", colSums(T1), "-- should equal", colSums(T0), "\n\n")

  T1 <- lumped_burnside_c(T0, reps = 1000L, thin = 10L, burnin = 100L)
  cat("Row sums:", rowSums(T1[dim(T1)[1],,]), "-- should equal", rowSums(T0), "\n")
  cat("Col sums:", colSums(T1[dim(T1)[1],,]), "-- should equal", colSums(T0), "\n\n")


# nchains <- 4
# thin <- 2
# total <- 10E3
# burnin <- 500
# reps <- burnin + (total*thin)/nchains
# result <- sample_theta_burnside(A_raw, V_counts,n_cores=24L,
#   n_chains = as.integer(nchains),
#   pp_batch = 6L,
#   reps = as.integer(reps),
#   thin = as.integer(thin),
#   burnin = as.integer(burnin))

result <- sample_burnside_batched(
    A_raw, V_counts,
    n_batches        = 100L,
    n_samp_per_batch = 2500L,  # thinned samples kept per batch (x4 chains = 10,000/chunk)
    thin             = 10L,
    burnin           = 1000L,  # applied to first batch only
    n_chains         = 4L,
    pp_batch         = 6L,
    n_bins           = 1000L,
    master_seed      = 1234L,
    n_cores          = 24L,
    so_path          = here::here("analysis/sa1/SamplingTables/burnside_contingency.so"),
    out_dir          = here::here("data/2025/wentworth/theta_chunks/uniform"),
    save_parties     = c("Teal", "LP", "ALP", "GRN")  # omit INF/ON/IND to save space
) 
  
#save(result,file=here("data/2025/wentworth/theta_k_burnside.RData"))

q()

# load tmp results and assemble while long job continues to run -------------------------------------------------------
load(here("data/2025/wentworth/theta_k_burnside_tmp.RData"),verbose = TRUE)
n_bins <- 1000L
breaks   <- seq(0, 1, length.out = n_bins + 1L)
lo_arr   <- array(NA_real_, c(K, P))
hi_arr   <- array(NA_real_, c(K, P))
for (p in seq_len(P))
  for (k in seq_len(K)) {
    q <- quant_from_hist(hist_acc[, k, p])
    lo_arr[k, p] <- q[1]; hi_arr[k, p] <- q[2]
}

dn <- list(colnames(A_raw), colnames(V_counts))
dimnames(mean_arr) <- dimnames(lo_arr) <- dimnames(hi_arr) <- dn

plotData <- as_tibble(mean_arr, rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "mean") |> 
  left_join(
    as_tibble(lo_arr, rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "lo"),
    by = c("SA1","party")
  ) |> 
  left_join(
    as_tibble(hi_arr, rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "hi"),
    by = c("SA1","party")
  )

plotData |> 
  filter(party=="Teal") |> 
  arrange(desc(mean))

plotData |> 
  filter(party=="LP") |> 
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

## also normalise prae estimates to exclude INF category, per SA1
inf_idx  <- which(dimnames(theta_prae)[[2]] == "INF")
non_inf  <- seq_len(dim(theta_prae)[2])[-inf_idx]

row_sums <- rowSums(theta_prae[,non_inf], dims = 1)  # 25000 x 433, faster than apply

# replicate row_sums across the 6 non-INF parties and divide
theta_prae[,non_inf] <- theta_prae[,non_inf] / array(row_sums, dim = c(dim(theta_prae)[1], length(non_inf)))
theta_prae[is.nan(theta_prae)] <- 0
#result$theta_prae <- theta_prae

theta_prae <- as_tibble(theta_prae, rownames = "SA1") |>
  pivot_longer(-SA1, names_to = "party", values_to = "prae")

plotData <- left_join(
  plotData, 
  theta_prae, by = c("SA1", "party")
  ) |> 
  mutate(delta = mean - prae)

save(plotData, file = here("data/2025/wentworth/plotdata_burnside_tmp.RData"))

# make histogram data
n_bins <- 1000L
breaks   <- seq(0, 1, length.out = n_bins + 1L)
dimnames(hist_acc) <- list(theta=breaks[-1], SA1=colnames(A_raw), party=colnames(V_counts))
plotData_hist <- as.data.frame.table(
  hist_acc, 
  responseName = "count") |>
  as_tibble() |> 
  mutate(theta = as.numeric(as.character(theta))) |> 
  group_by(SA1, party, bin = cut(theta, breaks = seq(0, 1, length.out = 51))) |>
  summarise(theta = mean(theta), count = sum(count), .groups = "drop") |>
  ungroup() |> 
  group_by(SA1, party) |>
  mutate(density = count / sum(count)) |>
  ungroup()

save(plotData_hist, file = here("data/2025/wentworth/plotData_hist_burnside.RData"))

## test it
k_sel <- "11703133305"; p_sel <- "Teal"
ggplot(
  plotData_hist %>% 
    filter(SA1 == k_sel, party == p_sel), 
  aes(x = theta, y = density)
  ) +
  geom_bar(stat = "identity", fill = "steelblue") +
  labs(title = sprintf("Histogram of theta[%s, %s]", k_sel, p_sel),
       x = "Theta value", y = "Density") +
  theme_minimal()

k_sel <- "11801134625"; p_sel <- "Teal"
ggplot(
  plotData_hist %>% 
    filter(SA1 == k_sel, party == p_sel), 
  aes(x = theta, y = density)
  ) +
  geom_bar(stat = "identity", fill = "steelblue") +
  labs(title = sprintf("Histogram of theta[%s, %s]", k_sel, p_sel),
       x = "Theta value", y = "Density") +
  theme_minimal()


# when long job is done ---------------------------------------------------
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

## also normalise prae estimates to exclude INF category, per SA1
inf_idx  <- which(dimnames(theta_prae)[[2]] == "INF")
non_inf  <- seq_len(dim(theta_prae)[2])[-inf_idx]

row_sums <- rowSums(theta_prae[,non_inf], dims = 1)  # 25000 x 433, faster than apply

# replicate row_sums across the 6 non-INF parties and divide
theta_prae[,non_inf] <- theta_prae[,non_inf] / array(row_sums, dim = c(dim(theta_prae)[1], length(non_inf)))
theta_prae[is.nan(theta_prae)] <- 0
result$theta_prae <- theta_prae

theta_prae <- as_tibble(theta_prae, rownames = "SA1") |>
  pivot_longer(-SA1, names_to = "party", values_to = "prae")

plotData <- left_join(
  plotData, 
  theta_prae, by = c("SA1", "party")
  ) |> 
  mutate(delta = mean - prae)


# Gelman-Rubin and ESS across all K x P cells
# theta_chains: list of n_chains arrays, each n_samp x K x P
gr_all <- function(theta_chains, autoburnin = FALSE) {
  K  <- dim(theta_chains[[1]])[2]
  P  <- dim(theta_chains[[1]])[3]
  kp <- expand.grid(k = seq_len(K), p = seq_len(P))

  results <- lapply(seq_len(nrow(kp)), function(i) {
    k  <- kp$k[i]; p <- kp$p[i]
    ml <- coda::as.mcmc.list(
      lapply(theta_chains, function(ch) coda::as.mcmc(ch[, k, p]))
    )
    list(
      rhat = coda::gelman.diag(ml, autoburnin = autoburnin)$psrf[1],
      ess  = sum(coda::effectiveSize(ml))
    )
  })

  rhat <- matrix(sapply(results, `[[`, "rhat"), K, P,
                 dimnames = list(colnames(A_raw), colnames(V_counts)))
  ess  <- matrix(sapply(results, `[[`, "ess"),  K, P,
                 dimnames = list(colnames(A_raw), colnames(V_counts)))

  list(rhat = rhat, ess = ess)
}

diag <- gr_all(result$theta_chains)

# R-hat summary: want all < 1.05
summary(as.vector(diag$rhat))

# ESS summary: want >> 100
summary(as.vector(diag$ess))

# worst cells
worst_rhat <- which(diag$rhat > 1.05, arr.ind = TRUE)

## trace plot for selected theta k, p
k_sel <- "11703133305"; p_sel <- "Teal"
theta_chains_sel <- lapply(result$theta_chains, function(ch) ch[, k_sel, p_sel])
coda::traceplot(coda::as.mcmc.list(lapply(theta_chains_sel, coda::as.mcmc)))


load(here("data/2025/wentworth/theta_k_burnside.RData"), verbose = TRUE)


result$theta_k <- theta_k

getCIs <- function(theta_k,A_raw) {
  n_k <- colSums(A_raw) |> as_tibble(rownames = "SA1") |> rename(n_k = value)
  m <- apply(theta_k, c(2,3), mean) |> as_tibble(rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "mean")
  cis <- apply(theta_k, c(2,3), function(x) quantile(x, c(0.025, 0.975),na.rm=TRUE))
  sd <- apply(theta_k, c(2,3), sd) |> as_tibble(rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "sd")
  lo <- cis[1,,] |> as_tibble(rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "lo")
  hi <- cis[2,,] |> as_tibble(rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "hi")
  return(
    left_join(m, lo, by = c("SA1","party")) |> 
      left_join(hi, by = c("SA1","party")) |> 
      left_join(sd, by = c("SA1","party")) |>
      left_join(n_k, by = "SA1")
  )
}

plotData <- getCIs(result$theta_k, A_raw)

plotData |> 
  filter(party=="Teal") |> 
  arrange(desc(mean))

plotData |> 
  filter(party=="LP") |> 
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

## also normalise prae estimates to exclude INF category, per SA1
inf_idx  <- which(dimnames(theta_prae)[[2]] == "INF")
non_inf  <- seq_len(dim(theta_prae)[2])[-inf_idx]

row_sums <- rowSums(theta_prae[,non_inf], dims = 1)  # 25000 x 433, faster than apply

# replicate row_sums across the 6 non-INF parties and divide
theta_prae[,non_inf] <- theta_prae[,non_inf] / array(row_sums, dim = c(dim(theta_prae)[1], length(non_inf)))
theta_prae[is.nan(theta_prae)] <- 0
result$theta_prae <- theta_prae

theta_prae <- as_tibble(theta_prae, rownames = "SA1") |>
  pivot_longer(-SA1, names_to = "party", values_to = "prae")

plotData <- left_join(
  plotData, 
  theta_prae, by = c("SA1", "party")
  ) |> 
  mutate(delta = mean - prae)

save(plotData, file=here("data/2025/wentworth/plotData_burnside.RData"))

plotData |> 
  filter(party=="Teal") |> 
  arrange(desc(abs(delta)))

plotData |> 
  filter(party=="LP") |> 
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

q()


## testing
k_id <- "11703133305"
k    <- which(rownames(t(A_raw)) == k_id)  # or however indexed

# Which polling places does this SA1 route to?
active_j  <- which(A_raw[, k] > 0)
n_k_val   <- sum(A_raw[, k])
n_j       <- rowSums(A_raw)
B_k       <- A_raw[active_j, k] / n_k_val

# Teal vote share at each active polling place
teal_p    <- which(colnames(V_counts) == "Teal")
Y_teal    <- V_counts[, teal_p] / n_j

## for each of the active_j, do some Burnside sampling for 50K iterations, save the one after that 
pp_tables <- list()
for(j in active_j) {
  tab0 <- feasible_table_prae(j, A_raw, V_counts)
  burnin <- 503L
  samps <- burnin + 1
  tmp <- lumped_burnside_c(tab0, reps = samps, thin = 1, burnin = burnin)
  pp_tables[[as.character(j)]] <- tmp[1,,]
}

for (jj in seq_along(active_j)) {
  j       <- active_j[jj]
  ak_j    <- which(A_raw[j,] > 0)
  pos_k   <- which(ak_j == k)   # position of SA1 k in this PP's table

  cat(sprintf("PP: %-40s A_jk=%3d  pos_k=%d  N_jkp=%3d  theta_jkp=%.4f\n",
              rownames(A_raw)[j],
              A_raw[j,k],
              pos_k,
              pp_tables[[jj]][pos_k, p_teal],  # count
              pp_tables[[jj]][pos_k, p_teal] / A_raw[j,k]))  # share
}

# What should N_{kp} be?
N_kp_check <- sum(sapply(seq_along(active_j), function(jj) {
  j    <- active_j[jj]
  ak_j <- which(A_raw[j,] > 0)
  pos  <- which(ak_j == k)
  pp_tables[[jj]][pos, p_teal]
}))
cat(sprintf("\nN_{kp} = %d / n_k = %d -> theta_{kp} = %.4f\n",
            N_kp_check, n_k_val, N_kp_check/n_k_val))
cat(sprintf("PRAE = %.4f\n", theta_prae |> filter(SA1==k_id, party=="Teal") |> pull(prae)))





# mapping --------------------------------
## load Wentworth SA1 shape file
library(sf)
library(geojson)
sa1_shp <- geojsonio::geojson_read(here("data/2025/wentworth/sa1_wentworth_shp.json"))


library(shiny)
library(leaflet)
library(sf)
library(dplyr)
library(geojsonio)

sa1_sf <- sa1_shp |>
  jsonlite::toJSON(auto_unbox = TRUE) |>
  sf::st_read(quiet = TRUE)


parties <- sort(unique(plotData$party))


# --- pre-build per-SA1 tooltip HTML (once) ---
sa1_labels <- plotData |>
  arrange(SA1, party) |>
  summarise(
    label_html = paste0(
      "<b>SA1 ", SA1[1], "</b><br>", 
      "n = ", n_k[1], " voters<br>",
      "<table style='font-size:11px;border-collapse:collapse'>",
      paste0(
        "<tr><td style='padding-right:6px'>", party, "</td>",
        "<td>", round(mean * 100, 1), "%",
        " <span style='color:#888'>(", round(lo * 100, 1), "–", round(hi * 100, 1), "%)</span>",
        "</td></tr>",
        collapse = ""
      ),
      "</table>"
    ),
    .by = SA1
  )

sa1_sf_labelled <- sa1_sf |>
  left_join(sa1_labels, by = "SA1")

# Per-party empirical domains

# Build a palette function per party


# --- UI ---
ui <- fluidPage(
  titlePanel("SA1 Vote Share — Wentworth"),
  sidebarLayout(
    sidebarPanel(
      selectInput("party", "Party", choices = parties, selected = parties[1]),
      width = 2
    ),
    mainPanel(
      leafletOutput("map", height = "85vh"),
      width = 10
    )
  )
)

# --- Server ---
server <- function(input, output, session) {

  map_data <- reactive({
    pd <- plotData |> filter(party == input$party) |> select(SA1, mean)
    sa1_sf_labelled |> left_join(pd, by = "SA1")
  })

# Party colour palettes: low → high
party_colours <- list(
  ALP  = c("#ffd6d6", "#c0001a"),   # light pink → Labor red
  GRN  = c("#d6f0d6", "#007a00"),   # light green → Greens green
  IND  = c("#fffbd6", "#b8860b"),   # light yellow → dark gold
  INF  = c("#f0f0f0", "#444444"),   # light grey → dark grey
  LP   = c("#d6e8ff", "#00409a"),   # light blue → Liberal blue
  ON   = c("#fff0d6", "#e07000"),   # light orange → ON orange
  Teal = c("#d6f5f5", "#007070")    # light teal → teal
)

party_domains <- plotData |>
  summarise(lo = min(mean), hi = max(mean), .by = party) |>
  (\(d) setNames(
    Map(\(lo, hi) c(lo, hi), d$lo, d$hi),
    d$party
  ))()


party_pals <- setNames(
  lapply(parties, \(p)
    colorNumeric(party_colours[[p]], domain = party_domains[[p]])
  ),
  parties
)

  output$map <- renderLeaflet({
    leaflet() |>
      addProviderTiles(providers$CartoDB.Positron) |>
      setView(lng = 151.23, lat = -33.87, zoom = 12)
  })

  observe({
    df   <- map_data()
    cols <- party_pals[[input$party]]   # party-specific palette

    leafletProxy("map") |>
      clearShapes() |>
      clearControls() |>
      addPolygons(
        data             = df,
        fillColor        = ~cols(mean),
        fillOpacity      = 0.7,
        color            = "#444",
        weight           = 0.5,
        label            = ~lapply(label_html, htmltools::HTML),
        labelOptions     = labelOptions(style = list("max-width" = "220px")),
        highlightOptions = highlightOptions(
          weight       = 2,
          color        = "#fff",
          fillOpacity  = 0.9,
          bringToFront = TRUE
        )
      ) |>
      addLegend(
        position  = "bottomright",
        pal       = cols,
        values    = df$mean,
        title     = paste(input$party, "vote share"),
        labFormat = labelFormat(suffix = "%", transform = \(x) x * 100)
      )
  })
}
shinyApp(ui, server)




