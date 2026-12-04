# fit_xgboost.R
#
# Tidymodels-based XGBoost M-step fitter for one party's log-odds.
# Called optionally from mstep_saem() when use_xgboost = TRUE.
#
# Hyperparameter search uses Gaussian Process Bayesian Optimisation via
# finetune::tune_bayes() over six structural parameters, with k-fold CV
# (vfold_cv) as the objective.  Observation weights (n_k) are passed
# through the workflow via hardhat::importance_weights().
#
# Usage (standalone / debug):
#
#   source(here::here("analysis/sa1/mcem/fit_xgboost.R"))
#   X   <- Z_with_intercept[ok_cv, -1]     # drop intercept col
#   y   <- logodds_saem[ok_cv, 6]          # Teal log-odds
#   wt  <- n_k[ok_cv]
#   out <- fit_xgboost_party(X, y, wt, verbose = TRUE)
#   plot(y, out$eta_hat); abline(0, 1, col = "red")
#   cat("Best CV RMSE:", round(out$best_cv_rmse, 4), "\n")
#   print(out$best_params)
#
# ─────────────────────────────────────────────────────────────────────────────

fit_xgboost_party <- function(
    X,                   # K × C numeric matrix of covariates (no intercept)
    y,                   # K-length log-odds response for one party
    wt,                  # K-length n_k weights
    n_folds      = 5L,   # CV folds
    n_bayes_iter = 20L,  # BO iterations after initial design
    n_init       = 10L,  # initial random design points before BO
    verbose      = FALSE
) {
  require(tidymodels)
  require(finetune)

  # ── Data ────────────────────────────────────────────────────────────────
  # Column names must be stable strings for predict() to work later
  col_nms <- paste0("Z", seq_len(ncol(X)))
  df <- as.data.frame(X) |>
    setNames(col_nms) |>
    mutate(
      .outcome = y,
      .case_wt = hardhat::importance_weights(wt)
    )

  # ── Model spec ──────────────────────────────────────────────────────────
  xgb_spec <- boost_tree(
    trees       = tune(),   # nrounds
    tree_depth  = tune(),   # max_depth
    learn_rate  = tune(),   # eta
    sample_size = tune(),   # subsample (proportion)
    mtry        = tune(),   # colsample_bytree
    min_n       = tune()    # min_child_weight
  ) |>
    set_mode("regression") |>
    set_engine("xgboost")

  # ── Workflow with case weights ───────────────────────────────────────────
  wf <- workflow() |>
    add_formula(.outcome ~ .) |>
    add_model(xgb_spec) |>
    add_case_weights(.case_wt)

  # ── Parameter set ───────────────────────────────────────────────────────
  # mtry range must be set explicitly given we only have ncol(X) covariates
  param_set <- extract_parameter_set_dials(wf) |>
    update(mtry = mtry(range = c(1L, ncol(X))))

  # ── CV folds ────────────────────────────────────────────────────────────
  folds <- vfold_cv(df, v = n_folds)

  # ── Bayesian Optimisation ───────────────────────────────────────────────
  tune_res <- tune_bayes(
    wf,
    resamples  = folds,
    param_info = param_set,
    iter       = n_bayes_iter,
    initial    = n_init,        # random points before GP kicks in
    metrics    = metric_set(rmse),
    control    = control_bayes(
      verbose    = verbose,
      no_improve = Inf          # run all iterations; caller controls budget
    )
  )

  # ── Finalise and fit on all data ─────────────────────────────────────────
  best_params <- select_best(tune_res, metric = "rmse")
  final_wf    <- finalize_workflow(wf, best_params)
  final_fit   <- fit(final_wf, data = df)

  eta_hat <- predict(final_fit, new_data = df)$.pred
  eta_hat[!is.finite(eta_hat)] <- mean(eta_hat, na.rm = TRUE)

  # Weighted residual SD — mirrors GAM's sqrt(m$sig2)
  sigma <- sqrt(sum(wt * (y - eta_hat)^2) / sum(wt))

  list(
    eta_hat      = eta_hat,
    sigma        = sigma,
    model        = final_fit,     # fitted workflow; use predict(model, new_data)
    best_params  = best_params,
    tune_res     = tune_res,
    best_cv_rmse = show_best(tune_res, metric = "rmse", n = 1)$mean
  )
}

cat("fit_xgboost_party defined (tidymodels/finetune)\n")
