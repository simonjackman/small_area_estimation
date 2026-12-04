# Build the inputs shared by the MCEM and Stan models and save them as one bundle,
# so model runs (here or on another machine) need only this file.
#
# Covariate construction follows the example block in mcem_sa1.R / teal_model.R:
# 4-predictor reduced model (jewish, professional, median age, indigenous),
# standardised, with an intercept column.
#
# Usage: source(here("analysis/sa1/prep_model_data.R")); bundle <- build_sa1_model_bundle()

library(here)
library(dplyr)

build_sa1_model_bundle <- function(save_to = here("analysis/sa1/model_data_bundle.rds")) {
  d <- new.env()
  load(here("data/t_wentworth_mat_adjusted.RData"), envir = d)
  A_raw <- d$A_raw; V_counts <- d$V_counts
  sa1_ids <- colnames(A_raw)

  covars <- fst::read_fst(here("common_data/Census/2021/SA1/sa1_all_covariates.fst"))
  tmp <- covars |>
    select(SA1, sa1_jewish, sa1_professional, sa1_no_religion,
           Median_age_persons_G02, sa1_lanp) |>
    filter(SA1 %in% sa1_ids)

  sa1_indigenous_cov <- readr::read_csv(
    here("common_data/Census/2021/SA1/SA1_INGP.csv"), skip = 10, show_col_types = FALSE
  ) |>
    rename(SA1 = 1) |>
    slice(-1) |>
    filter(SA1 != "Total") |>
    mutate(sa1_indigenous = if_else(
      Total == 0, NA_real_,
      (Aboriginal + `Torres Strait Islander` +
         `Both Aboriginal and Torres Strait Islander`) / Total)) |>
    filter(SA1 %in% sa1_ids) |>
    select(SA1, sa1_indigenous)

  load(here("common_data", "Census", "2021", "SA1", "sa1_covariates_imputed.RData"), envir = d)
  tmp <- tibble::tibble(SA1 = sa1_ids) |>
    left_join(tmp, by = "SA1") |>
    left_join(
      d$sa1_covariates |>
        select(SA1, sa1_jewish_imputed = jewish, sa1_professional_imputed = professional,
               sa1_no_religion_imputed = noreligion),
      by = "SA1") |>
    mutate(
      sa1_jewish       = coalesce(sa1_jewish, sa1_jewish_imputed),
      sa1_professional = coalesce(sa1_professional, sa1_professional_imputed),
      sa1_no_religion  = coalesce(sa1_no_religion, sa1_no_religion_imputed)
    ) |>
    left_join(sa1_indigenous_cov, by = "SA1") |>
    select(sa1_jewish, sa1_professional, sa1_no_religion,
           Median_age_persons_G02, sa1_lanp, sa1_indigenous) |>
    as.matrix()
  rownames(tmp) <- sa1_ids

  # Median age == 0 is a Census artefact (non-residential SA1)
  tmp[which(tmp[, "Median_age_persons_G02"] == 0), "Median_age_persons_G02"] <- NA
  n_missing_raw <- colSums(is.na(tmp))

  if (anyNA(tmp)) {
    tmp_df <- as.data.frame(tmp)
    for (col_nm in colnames(tmp_df)) {
      na_idx <- is.na(tmp_df[[col_nm]])
      if (!any(na_idx)) next
      pred_cols <- setdiff(colnames(tmp_df), col_nm)
      ok <- complete.cases(tmp_df[, c(col_nm, pred_cols)])
      form <- as.formula(paste(col_nm, "~", paste(sprintf("s(%s)", pred_cols), collapse = " + ")))
      m_imp <- mgcv::gam(form, data = tmp_df[ok, ], family = gaussian())
      tmp_df[na_idx, col_nm] <- predict(m_imp, newdata = tmp_df[na_idx, , drop = FALSE])
    }
    tmp <- as.matrix(tmp_df)
  }
  # SA1s with no Census data at all get the average profile
  for (j in seq_len(ncol(tmp))) {
    still_na <- is.na(tmp[, j])
    tmp[still_na, j] <- mean(tmp[, j], na.rm = TRUE)
  }

  model_covs <- c("sa1_jewish", "sa1_professional", "Median_age_persons_G02", "sa1_indigenous")
  Z_with_intercept <- cbind(intercept = 1, scale(tmp[, model_covs]))

  venue_map <- c(ordinary = 1L, ppvc = 2L, postal = 3L, absent = 4L,
                 `pre-poll` = 1L, provisional = 1L, other = 1L)
  pp <- rownames(A_raw)
  vt <- rep("ordinary", length(pp))
  vt[grepl("PPVC", pp, ignore.case = TRUE)] <- "ppvc"
  vt[grepl("Postal", pp, ignore.case = TRUE)] <- "postal"
  vt[grepl("Pre.?Poll", pp, ignore.case = TRUE)] <- "pre-poll"
  vt[grepl("Absent", pp, ignore.case = TRUE)] <- "absent"
  vt[grepl("Provisional", pp, ignore.case = TRUE)] <- "provisional"
  vt[grepl("Hospital|Mobile|Team", pp, ignore.case = TRUE)] <- "other"
  venue_type <- unname(venue_map[vt])

  bundle <- list(
    A_raw = A_raw, V_counts = V_counts, Z_with_intercept = Z_with_intercept,
    covariates_raw = tmp, n_missing_raw = n_missing_raw,
    venue_type = venue_type, venue_label = vt, sa1_ids = sa1_ids
  )
  if (!is.null(save_to)) saveRDS(bundle, save_to)
  bundle
}
