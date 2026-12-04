# seriation_simple

library(tidyverse)
library(here)
library(reticulate)
library(seriation)

load(here("data/t_wentworth_mat.RData"))

run_full_pipeline <- function(
  M,
  py_file = here::here("analysis", "sa1", "seriation.py")
) {
  stopifnot(is.matrix(M))

  main <- reticulate::import_main(convert = FALSE)
  main$M <- M
  reticulate::py_run_file(py_file)

  z_py <- reticulate::py_eval("full_pipeline(M)", convert = FALSE)

  # Convert each result to a named list: matrix + integer orders
  lapply(reticulate::py_to_r(z_py), function(tup) {
    list(
      matrix    = reticulate::py_to_r(tup[[1]]),
      row_order = as.integer(reticulate::py_to_r(tup[[2]])) + 1L,  # 0→1 indexed
      col_order = as.integer(reticulate::py_to_r(tup[[3]])) + 1L
    )
  })
}

z <- run_full_pipeline(t_wentworth_mat)