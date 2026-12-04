# seriation of SA1s by number of polling places in Wentworth

library(tidyverse)
library(here)
library(reticulate)
library(seriation)

load(here("data/t_wentworth_mat.RData"))

opt <- grid::gpar(fontsize=7)

bertinplot(z,panel=panel.tiles,flip=FALSE,gp_labels=opt)

library(doParallel)
registerDoParallel(cores = 24L)

results <- foreach(i = seq_len(1024)) %dopar% {
  seriation::seriate(z, method = "BEA_TSP", control = list(rep = 1L, two_opt = TRUE))
}

# pick the best by criterion value
crit_vals <- foreach(i=1:length(results)) %dopar% {
  seriation::criterion(z, results[[i]])
}
crit_vals <- do.call(rbind, crit_vals)
ok <- which.min(crit_vals[, "ME"])
o <- results[[ok]]
bertinplot(z,o,panel=panel.tiles,flip=FALSE,gp_labels=opt)

## call python code via reticulate?

run_seriation_python <- function(
  z,
  profile = "strict",
  n_starts = 8L,
  n_jobs = NULL,
  base_seed = 42L,
  verbose = TRUE,
  py_file = here::here("analysis", "sa1", "seriation.py")
) {
  stopifnot(is.matrix(z))
  stopifnot(profile %in% c("fast", "balanced", "strict"))

  n_starts <- as.integer(n_starts)
  base_seed <- as.integer(base_seed)
  n_jobs_py <- if (is.null(n_jobs)) "None" else as.character(as.integer(n_jobs))
  verbose_py <- if (isTRUE(verbose)) "True" else "False"

  main <- reticulate::import_main(convert = FALSE)
  main$M <- z
  main$RUN_SERIATION_DEMO <- FALSE

  reticulate::py_run_file(
    py_file,
    local = FALSE,
    convert = TRUE
  )

  cmd <- sprintf(
    paste0(
      "M_svd, ro_svd, co_svd = spectral_seriation(M)\n",
      "M_hcl, ro_hcl, co_hcl = hclust_seriation(M)\n",
      "M_sa, ro_sa, co_sa = sa_seriation_multistart(",
      "M, row_order=ro_svd, col_order=co_svd, ",
      "profile='%s', n_starts=%d, n_jobs=%s, base_seed=%d, verbose=%s",
      ")"
    ),
    profile,
    n_starts,
    n_jobs_py,
    base_seed,
    verbose_py
  )

  reticulate::py_run_string(cmd, local = FALSE, convert = TRUE)

  z_svd <- reticulate::py_to_r(main$M_svd)
  z_hcl <- reticulate::py_to_r(main$M_hcl)
  z_sa <- reticulate::py_to_r(main$M_sa)

  row_order_svd <- as.integer(reticulate::py_to_r(main$ro_svd)) + 1L
  col_order_svd <- as.integer(reticulate::py_to_r(main$co_svd)) + 1L
  row_order_hcl <- as.integer(reticulate::py_to_r(main$ro_hcl)) + 1L
  col_order_hcl <- as.integer(reticulate::py_to_r(main$co_hcl)) + 1L
  row_order_sa <- as.integer(reticulate::py_to_r(main$ro_sa)) + 1L
  col_order_sa <- as.integer(reticulate::py_to_r(main$co_sa)) + 1L

  dimnames(z_svd) <- list(rownames(z)[row_order_svd], colnames(z)[col_order_svd])
  dimnames(z_hcl) <- list(rownames(z)[row_order_hcl], colnames(z)[col_order_hcl])
  dimnames(z_sa) <- list(rownames(z)[row_order_sa], colnames(z)[col_order_sa])

  list(
    matrices = list(
      svd = z_svd,
      hcl = z_hcl,
      sa = z_sa
    ),
    orders = list(
      svd = list(row = row_order_svd, col = col_order_svd),
      hcl = list(row = row_order_hcl, col = col_order_hcl),
      sa = list(row = row_order_sa, col = col_order_sa)
    ),
    scores = tibble::tibble(
      method = c("SVD", "HClust+OLO", "SA"),
      contiguity = c(
        sum(z_svd[, -1] == z_svd[, -ncol(z_svd)]) + sum(z_svd[-1, ] == z_svd[-nrow(z_svd), ]),
        sum(z_hcl[, -1] == z_hcl[, -ncol(z_hcl)]) + sum(z_hcl[-1, ] == z_hcl[-nrow(z_hcl), ]),
        sum(z_sa[, -1] == z_sa[, -ncol(z_sa)]) + sum(z_sa[-1, ] == z_sa[-nrow(z_sa), ])
      )
    )
  )
}

seriation_res <- run_seriation_python(
  z,
  profile = "strict",
  n_starts = 96,
  n_jobs = 24,
  base_seed = 42,
  verbose = TRUE
)

z_svd <- seriation_res$matrices$svd
z_hcl <- seriation_res$matrices$hcl
z_sa <- seriation_res$matrices$sa

# ...existing code...
plot_seriation_results <- function(res, source_matrix = NULL, gp_labels = grid::gpar(fontsize = 7)) {
  if (!is.null(source_matrix)) {
    row_labs <- rownames(source_matrix)
    col_labs <- colnames(source_matrix)

    if (!is.null(row_labs) && !is.null(col_labs)) {
      dimnames(res$matrices$svd) <- list(
        row_labs[res$orders$svd$row],
        col_labs[res$orders$svd$col]
      )
      dimnames(res$matrices$hcl) <- list(
        row_labs[res$orders$hcl$row],
        col_labs[res$orders$hcl$col]
      )
      dimnames(res$matrices$sa) <- list(
        row_labs[res$orders$sa$row],
        col_labs[res$orders$sa$col]
      )
    }
  }

  plot_bertin <- function(mat, ttl) {
    seriation::bertinplot(
      mat,
      panel = seriation::panel.tiles,
      flip = FALSE,
      gp_labels = gp_labels
    )
    grid::grid.text(
      ttl,
      x = grid::unit(0.5, "npc"),
      y = grid::unit(0.99, "npc"),
      just = c("center", "top"),
      gp = grid::gpar(fontface = "bold")
    )
  }

  plot_bertin(res$matrices$svd, "SVD")
  plot_bertin(res$matrices$hcl, "HClust + OLO")
  plot_bertin(res$matrices$sa, "SA (multistart)")

  p_scores <- res$scores |>
    dplyr::mutate(method = forcats::fct_reorder(method, contiguity)) |>
    ggplot2::ggplot(ggplot2::aes(x = method, y = contiguity, fill = method)) +
    ggplot2::geom_col(width = 0.7, show.legend = FALSE) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = "Contiguity score by method",
      x = NULL,
      y = "Contiguity"
    )

  p_scores
}
# ...existing code...

score_plot <- plot_seriation_results(seriation_res, source_matrix = z, gp_labels = opt)
score_plot

## save HCL
z_hcl <- seriation_res$matrices$hcl
row_labs <- rownames(z)
col_labs <- colnames(z)
dimnames(z_hcl) <- list(
        row_labs[seriation_res$orders$hcl$row],
        col_labs[seriation_res$orders$hcl$col]
      )

save(
  "z_hcl",
  file = here("data/sa1_wentworth_hcl.RData")
)
