# fit_rf_mstep.R
#
# Multivariate random forest M-step fitter using randomForestSRC.
# Fits all P-1 log-odds outcomes jointly via Multivar(), with
# hyperparameter selection by k-fold cross-validation over a grid of
# mtry, nodesize, and nsplit.  The grid search runs in parallel over a
# socket cluster: pass an existing cluster via `cl`, or let the function
# spin one up (and tear it down) internally.
#
# Usage (standalone / debug):
#
#   source(here::here("analysis/sa1/mcem/fit_rf_mstep.R"))
#   logodds <- Eta_k                        # K x (P-1) log-odds matrix
#   X       <- Z_with_intercept[, -1]      # K x Q feature matrix (no intercept)
#   wt      <- n_k
#   out     <- fit_rf_mstep(logodds, X, wt, verbose = TRUE)
#   cat("Best params:\n"); print(out$best_params)
#   cat("CV WMSE:", round(out$best_cv_wmse, 4), "\n")
#
# Return value mirrors fit_xgboost_party():
#   eta_hat     K x (P-1) matrix of OOB-corrected fitted log-odds
#   sigma       (P-1)-vector of weighted residual SDs (one per party)
#   model       fitted rfsrc object
#   best_params data frame: best mtry / nodesize / nsplit
#   cv_grid     full grid with per-configuration CV WMSE
#   best_cv_wmse scalar CV WMSE at best configuration
# ─────────────────────────────────────────────────────────────────────────────

fit_rf_mstep <- function(
    logodds,                        # K x (P-1) matrix of log-odds responses
    X,                              # K x Q numeric feature matrix (no intercept)
    n_k,                            # K-vector of case weights
    ntree         = 500L,           # trees for the final fit
    ntree_cv      = 200L,           # trees used during CV (rough ranking only)
    k_folds       = 5L,             # number of CV folds
    mtry_vals     = c(2L, 3L, 4L, 5L, 6L, 7L),           # mtry candidates; default: floor(Q/3), floor(Q/2), Q
    nodesize_vals = c(10L, 20L, 25L, 30L, 40L),
    nsplit_vals   = 0L,                      # 0 = exhaustive splits (optimal for small K)
    seed          = NULL,
    verbose       = FALSE,
    cl            = NULL,           # existing SOCKcluster for parallel grid search
    n_cores       = parallel::detectCores() - 1L
) {
  require(randomForestSRC)

  # ── OpenMP availability check ─────────────────────────────────────────────────
  # On macOS CRAN builds, rfsrc ships without OpenMP; nthread is silently ignored.
  # Socket cluster parallelism (cl) is the effective parallel path on such systems.
  if (!is.null(getOption("rf.cores")) && getOption("rf.cores") > 1L) {
    omp_available <- TRUE
  } else {
    omp_available <- FALSE
    if (verbose)
      message("randomForestSRC: OpenMP not detected (likely macOS CRAN build). ",
              "nthread will have no effect. Pass a socket cluster via `cl` for ",
              "parallelism over the CV grid.")
  }

  K   <- nrow(logodds)
  Pm1 <- ncol(logodds)
  Q   <- ncol(X)

  stopifnot(nrow(X) == K, length(n_k) == K)
    
  # ── Column names ─────────────────────────────────────────────────────────────
  resp_nms <- paste0("y", seq_len(Pm1))
  feat_nms <- if (!is.null(colnames(X))) colnames(X) else paste0("Z", seq_len(Q))

  df <- as.data.frame(cbind(logodds, X))
  names(df) <- c(resp_nms, feat_nms)

  # ── Multivariate formula ──────────────────────────────────────────────────────
  f <- as.formula(paste0(
    "Multivar(", paste(resp_nms, collapse = ", "), ") ~ ",
    paste(feat_nms, collapse = " + ")
  ))

  # ── Hyperparameter grid ───────────────────────────────────────────────────────
  if (is.null(mtry_vals))
    mtry_vals <- unique(c(max(1L, floor(Q / 3)),
                          max(1L, floor(Q / 2)),
                          Q))
  cat("using mtry values:", paste(mtry_vals, collapse = ", "), "\n")

  grid <- expand.grid(
    mtry     = as.integer(mtry_vals),
    nodesize = as.integer(nodesize_vals),
    nsplit   = as.integer(nsplit_vals),
    stringsAsFactors = FALSE
  )

  # ── Fold assignment ───────────────────────────────────────────────────────────
  if (!is.null(seed)) set.seed(seed)
  fold_id <- sample(rep(seq_len(k_folds), length.out = K))

  # ── Grid search: parallel if cluster supplied, sequential otherwise ───────────
  # With K=433, each rfsrc call is fast (~50-100ms). Socket overhead dominates
  # when no cluster is pre-existing, so the fallback runs sequentially but gives
  # all cores to each rfsrc call via nthread. When a cluster IS supplied, each
  # worker uses nthread=1 to avoid OpenMP contention across socket processes.
  use_cl  <- !is.null(cl)
  nthread_cv    <- if (use_cl) 1L else max(1L, as.integer(n_cores))

  if (use_cl) {
    parallel::clusterEvalQ(cl, library(randomForestSRC))
    parallel::clusterExport(cl,
      varlist = c("df", "n_k", "logodds", "f", "ntree_cv",
                  "k_folds", "fold_id", "resp_nms", "grid", "nthread_cv", "seed"),
      envir = environment())
  }

  # wmse_fold is inlined to avoid export-chain issues with nested closures.
  cv_one_config <- function(g) {
    mt  <- grid$mtry[g]
    ns  <- grid$nodesize[g]
    nsp <- grid$nsplit[g]

    fold_err <- vapply(seq_len(k_folds), function(fold) {
      train_idx <- which(fold_id != fold)
      test_idx  <- which(fold_id == fold)

      tryCatch({
        fit_cv <- rfsrc(
          f,
          data       = df[train_idx, , drop = FALSE],
          case.wt    = n_k[train_idx],
          ntree      = ntree_cv,
          mtry       = mt,
          nodesize   = ns,
          nsplit     = nsp,
          importance = "none",
          nthread    = nthread_cv,
          seed       = if (!is.null(seed)) seed + g * k_folds + fold else NULL,
          verbose    = FALSE
        )
        pred_cv <- predict(fit_cv,
                           newdata = df[test_idx, , drop = FALSE],
                           verbose = FALSE)

        wt <- n_k[test_idx] / sum(n_k[test_idx])
        mean(vapply(seq_len(Pm1), function(p) {
          p_hat <- pred_cv$regrOutput[[resp_nms[p]]]$predicted
          obs   <- logodds[test_idx, p]
          sum(wt * (p_hat - obs)^2)
        }, numeric(1L)))
      }, error = function(e) NA_real_)
    }, numeric(1L))

    mean(fold_err, na.rm = TRUE)
  }

  if (verbose)
    cat(sprintf("Grid search: %d configs x %d folds (%s)\n",
                nrow(grid), k_folds,
                if (use_cl) sprintf("%d socket workers, nthread=1", length(cl))
                else        sprintf("sequential, nthread=%d", nthread_cv)))

  cv_wmse <- if (use_cl)
    unlist(parallel::parLapply(cl, seq_len(nrow(grid)), cv_one_config))
  else
    vapply(seq_len(nrow(grid)), cv_one_config, numeric(1L))

  # ── Best configuration ────────────────────────────────────────────────────────
  best_idx <- which.min(cv_wmse)
  if (length(best_idx) == 0L) {
    warning("All CV configurations returned NA WMSE (likely numerical issues in ",
            "bootstrap data); falling back to first grid configuration.")
    best_idx <- 1L
  }
  best_params <- grid[best_idx, , drop = FALSE]
  rownames(best_params) <- NULL

  if (verbose)
    cat(sprintf("Best: mtry=%d nodesize=%d nsplit=%d  CV WMSE=%.5f\n",
                best_params$mtry, best_params$nodesize, best_params$nsplit,
                cv_wmse[best_idx]))

  # ── Refit on full data with best hyperparameters ──────────────────────────────
  fit_final <- rfsrc(
    f,
    data       = df,
    case.wt    = n_k,
    ntree      = ntree,
    mtry       = best_params$mtry,
    nodesize   = best_params$nodesize,
    nsplit     = best_params$nsplit,
    importance = "permute",
    nthread    = max(1L, n_cores),
    seed       = if (!is.null(seed)) seed else NULL,
    verbose    = FALSE
  )

  # ── K x (P-1) fitted values (OOB where available) ────────────────────────────
  eta_hat <- matrix(NA_real_, K, Pm1, dimnames = list(NULL, resp_nms))
  for (nm in resp_nms) {
    oob <- fit_final$regrOutput[[nm]]$predicted.oob
    eta_hat[, nm] <- if (!is.null(oob) && all(is.finite(oob))) oob else
                       fit_final$regrOutput[[nm]]$predicted
  }

  # ── Weighted residual SD per party — mirrors GAM's sqrt(m$sig2) ───────────────
  sigma <- vapply(seq_len(Pm1), function(p) {
    r <- logodds[, p] - eta_hat[, p]
    sqrt(sum(n_k * r^2) / sum(n_k))
  }, numeric(1L))

  # ── Variable importance: Q x (P-1) matrix ────────────────────────────────────
  # For Multivar(), rfsrc stores importance per outcome inside regrOutput,
  # not at the top level (which is NULL). Extract and stack into a matrix.
  imp_list <- lapply(resp_nms, function(nm)
    fit_final$regrOutput[[nm]]$importance)

  importance <- if (!is.null(imp_list[[1]])) {
    imp_mat <- do.call(cbind, imp_list)
    colnames(imp_mat) <- resp_nms
    imp_mat                    # Q x (P-1): rows = predictors, cols = party log-odds
  } else {
    NULL
  }

  list(
    eta_hat      = eta_hat,
    sigma        = sigma,
    importance   = importance,
    model        = fit_final,
    best_params  = best_params,
    cv_grid      = data.frame(grid, cv_wmse = cv_wmse),
    best_cv_wmse = cv_wmse[best_idx]
  )
  }

cat("fit_rf_mstep defined (randomForestSRC multivariate, k-fold CV, parallel grid search)\n")
