# burnside C wrapper
library(here)
library(tidyverse)
library(parallel)

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)
set.seed(42)
J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
n_j <- rowSums(A_raw); n_k <- colSums(A_raw)
B_mat <- t(sweep(A_raw, 2, n_k, "/"))   # K x J

system("R CMD SHLIB -o analysis/sa1/SamplingTables/burnside_contingency.so analysis/sa1/SamplingTables/burnside_contingency.c")  # compile the C code into a shared library
if(is.loaded("r_sample_smh")) {
  dyn.unload(here("analysis/sa1/SamplingTables/burnside_contingency.so"))
}
dyn.load(here("analysis/sa1/SamplingTables/burnside_contingency.so"))  # load the shared library

# -------------------------------------------------------
# Application to your problem:
# Sample tables at each polling place j and aggregate
# to SA1-level theta_{kp}
# -------------------------------------------------------
sample_smh_j <- function(r_sums,c_sums, n_samples) {
  # row sums and col sums must be consistent: sum(r) == sum(c)
  K <- length(r_sums); P <- length(c_sums)
  if (sum(r_sums) != sum(c_sums)) stop("Inconsistent marginals")

  out <- array(dim = c(n_samples,K,P))
  for (i in seq_len(n_samples)) {
    out[i,,] <- .Call("r_sample_smh",
             r_sums, c_sums,
             K, P)

  # verify marginals
  stopifnot(all(rowSums(out[i,,]) == r_sums))
  stopifnot(all(colSums(out[i,,]) == c_sums))
  }
  return(out)
}

test_sample_smh_j <- function(j){
  active_k <- which(A_raw[j, ] > 0)
  r_sums <- as.integer(A_raw[j,active_k ])
  c_sums <- as.integer(V_counts[j, ])
  tables <- sample_smh_j(r_sums, c_sums, n_samples = 10L)
  print(apply(tables, c(1,2), sum))  # row sums
  print(apply(tables, c(1,3), sum))  # col sums
  return(invisible(NULL))
}

test_sample_smh_j(1)

sample_smh_all <- function(
  A_raw,
  V_counts,
  n_samples = 5000L,
  n_cores   = 4L,
  seed = NULL,
  so_path   = here::here("analysis/sa1/SamplingTables/burnside_contingency.so")) {

  J   <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_k <- colSums(A_raw)
  B_mat_loc <- t(sweep(A_raw, 2, n_k, "/"))  # K x J, local copy for export

  # Socket cluster
  cl <- parallel::makeCluster(n_cores)
  parallel::clusterSetRNGStream(cl, iseed = seed)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  parallel::clusterExport(
    cl,
    varlist = c("so_path", "sample_smh_j",
                "A_raw", "V_counts", "B_mat_loc",
                "n_samples"),
    envir = environment()
  )
  parallel::clusterEvalQ(cl, {
    library(here); dyn.load(so_path)
  })

  # Each worker returns a [n_samples x K x P] contribution for its polling place j.
  # Tables are sampled and immediately contracted into theta contributions,
  # so no full table array is retained after aggregation within the worker.
  pp_results <- parallel::parLapplyLB(
    cl, seq_len(J),
    function(j) {
      active_k <- which(A_raw[j, ] > 0)
      r_sums   <- as.integer(A_raw[j, active_k])
      c_sums   <- as.integer(V_counts[j, ])
      K_all    <- ncol(A_raw)
      P_loc    <- length(c_sums)

      # accumulate contribution to theta_k [n_samples x K_all x P] for this j
      contrib <- array(0, c(n_samples, K_all, P_loc))

      for (b in seq_len(n_samples)) {
        tbl <- .Call("r_sample_smh", r_sums, c_sums,
                     length(r_sums), P_loc)  # K_active x P matrix
        for (ii in seq_along(active_k)) {
          k    <- active_k[ii]
          a_jk <- A_raw[j, k]
          if (a_jk == 0) next
          contrib[b, k, ] <- contrib[b, k, ] +
            B_mat_loc[k, j] * tbl[ii, ] / a_jk
        }
      }
      contrib
    }
  )

  cat("sampling done, aggregating to SA1s...\n")

  # Sum contributions across polling places — each element is [n_samples x K x P]
  theta_k <- Reduce("+", pp_results)
  rm(pp_results); gc()

  dimnames(theta_k) <- list(NULL, colnames(A_raw), colnames(V_counts))
  theta_k
}

sample_smh_batched <- function(
    A_raw, V_counts,
    n_total   = 1e6L,
    batch_size = 2000L,
    n_bins    = 1000L,
    n_cores   = 4L,
    master_seed = 1234L,
    so_path   = here::here("analysis/sa1/SamplingTables/burnside_contingency.so"),
    out_dir      = NULL,     # if set, write one fst chunk per batch
    save_parties = NULL      # character vector of party names to save; NULL = all
) {
  K <- ncol(A_raw); P <- ncol(V_counts)
  breaks <- seq(0, 1, length.out = n_bins + 1L)

  # persistent accumulators — O(n_bins * K * P) ~ 24 MB for n_bins=1000
  hist_acc <- array(0L,  dim = c(n_bins, K, P))
  sum_acc  <- array(0.0, dim = c(K, P))
  n_done   <- 0L

  # fst chunk output setup
  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    p_save <- if (is.null(save_parties)) colnames(V_counts) else save_parties
    p_idx  <- match(p_save, colnames(V_counts))
  }

  n_batches <- ceiling(n_total / batch_size)

  set.seed(master_seed)
  batch_seeds <- sample.int(.Machine$integer.max, n_batches)

  for (b in seq_len(n_batches)) {
    this_n <- min(batch_size, n_total - n_done)

    theta <- sample_smh_all(A_raw, V_counts,
                            n_samples = this_n,
                            seed = batch_seeds[b],
                            n_cores   = n_cores,
                            so_path   = so_path)
    # theta: [this_n x K x P]

    ## normalise vote shares exclusing INF category, keep it separate, per SA1/iteration
    cat("normalising formal vote shares...")
    inf_idx  <- which(dimnames(theta)[[3]] == "INF")
    non_inf  <- seq_len(dim(theta)[3])[-inf_idx]

    row_sums <- rowSums(theta[,,non_inf], dims = 2)  # 25000 x 433, faster than apply

    # replicate row_sums across the 6 non-INF parties and divide
    theta[,,non_inf] <- theta[,,non_inf] / array(row_sums, dim = c(dim(theta)[1:2], length(non_inf)))
    theta[is.nan(theta)] <- 0  # handle any zero-row-sum cases
    cat("done...!\n")

    cat("accumulating results...")
    sum_acc <- sum_acc + apply(theta, c(2L, 3L), sum)

    # accumulate histograms — vectorise over cells
    for (p in seq_len(P))
      for (k in seq_len(K))
        hist_acc[, k, p] <- hist_acc[, k, p] +
          tabulate(findInterval(theta[, k, p], breaks,
                                rightmost.closed = TRUE),
                   nbins = n_bins)

    n_done <- n_done + this_n

    # write raw theta draws to fst chunk (long format: one row per draw x SA1 x party)
    if (!is.null(out_dir)) {
      theta_sub   <- theta[, , p_idx, drop = FALSE]   # n_draws x K x n_p
      n_draws     <- dim(theta_sub)[1]
      n_p         <- length(p_idx)
      # global iteration numbers (n_done already incremented)
      global_iter <- seq(n_done - n_draws + 1L, n_done)
      chunk_df <- data.frame(
        iter  = rep(global_iter,                         times = K * n_p),
        SA1   = rep(rep(colnames(A_raw), each = n_draws), times = n_p),
        party = rep(p_save,              each = n_draws * K),
        theta = as.vector(theta_sub)
      )
      fst::write_fst(chunk_df,
                     file.path(out_dir, sprintf("theta_smh_%04d.fst", b)),
                     compress = 50)
      rm(chunk_df, theta_sub)
    }

    cat("done!\n")
    rm(theta); gc()
    message(sprintf("batch %d/%d  (%s iterations total)", b, n_batches,
                    format(n_done, big.mark = ",")))
  }

  # recover quantiles from cumulative histogram
  quant_from_hist <- function(counts, probs = c(0.025, 0.975)) {
    cdf <- cumsum(counts)
    n   <- cdf[n_bins]
    vapply(probs, \(p) {
      i <- findInterval(p * n, cdf) + 1L
      breaks[min(i, n_bins)]
    }, numeric(1))
  }

  mean_arr <- sum_acc / n_done
  lo_arr   <- array(NA_real_, c(K, P))
  hi_arr   <- array(NA_real_, c(K, P))

  for (p in seq_len(P))
    for (k in seq_len(K)) {
      q <- quant_from_hist(hist_acc[, k, p])
      lo_arr[k, p] <- q[1]; hi_arr[k, p] <- q[2]
    }

  dimnames(mean_arr) <- dimnames(lo_arr) <- dimnames(hi_arr) <-
    list(colnames(A_raw), colnames(V_counts))

  list(mean = mean_arr, lo = lo_arr, hi = hi_arr, hist = hist_acc)
}

result <- sample_smh_batched(A_raw, V_counts,
                              n_total      = 1e6L,
                              batch_size   = 2500L,
                              n_cores      = 24L,
                              out_dir      = here::here("data/2025/wentworth/theta_chunks/smh"),
                              save_parties = c("Teal", "LP", "ALP", "GRN"))


save(result, file = here("data/2025/Wentworth/theta_k_smh.RData"))

q()

# work with the results -------------------------------------------------------
load(here("data/2025/Wentworth/theta_k_smh.RData"))

# histogram data, reduce to 21 quantiles for plotting
n_bins <- dim(result$hist)[1]
probs <- seq(0, 1, length.out = 21)
dimnames(result$hist) <- list(
  theta = seq(0, 1, length.out = n_bins + 1L)[-1L],
  SA1   = colnames(A_raw),
  party = colnames(V_counts)
  )

plotData_hist <- as_tibble(result$hist, rownames = "theta") |> 
  pivot_longer(-theta, names_to = c("SA1","party"), names_sep = c("\\."), values_to = "count") |> 
  mutate(theta = as.numeric(theta)) |>
  group_by(SA1, party, bin = cut(theta, breaks = seq(0, 1, length.out = 101))) %>%
  summarise(theta = mean(theta), count = sum(count), .groups = "drop") |> 
  ungroup() |> 
  group_by(SA1, party) |>
  mutate(density = count / sum(count)) |>
  ungroup()

save(plotData_hist, file = here("data/2025/Wentworth/plotData_smh_hist.RData"))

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

k_sel <- "11801134625"; p_sel <- "LP"
ggplot(
  plotData_hist %>% 
    filter(SA1 == k_sel, party == p_sel), 
  aes(x = theta, y = density)
  ) +
  geom_bar(stat = "identity", fill = "steelblue") +
  labs(title = sprintf("Histogram of theta[%s, %s]", k_sel, p_sel),
       x = "Theta value", y = "Density") +
  theme_minimal()


getCIs <- function(result,A_raw) {
  n_k <- colSums(A_raw) |> as_tibble(rownames = "SA1") |> rename(n_k = value)
  m <- as_tibble(result$mean, rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "mean")
  lo <- as_tibble(result$lo, rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "lo")
  hi <- as_tibble(result$hi, rownames = "SA1") |> pivot_longer(-SA1, names_to = "party", values_to = "hi")
  return(
    left_join(m, lo, by = c("SA1","party")) |> 
      left_join(hi, by = c("SA1","party")) |> 
      left_join(n_k, by = "SA1")
  )
}

plotData <- getCIs(result, A_raw)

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

## also normalise prae estimates to exclude INF category, per SA1
inf_idx  <- which(dimnames(theta_prae)[[2]] == "INF")
non_inf  <- seq_len(dim(theta_prae)[2])[-inf_idx]

row_sums <- rowSums(theta_prae[,non_inf], dims = 1)  # 25000 x 433, faster than apply

# replicate row_sums across the 6 non-INF parties and divide
theta_prae[,non_inf] <- theta_prae[,non_inf] / array(row_sums, dim = c(dim(theta_prae)[1], length(non_inf)))
theta_prae[is.nan(theta_prae)] <- 0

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

save(plotData, file=here("data/2025/wentworth/plotData_smh.RData"))
