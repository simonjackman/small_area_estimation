# minimalist adjustment to A such that rowSums equal rowSums of V_counts
# solution must be integer valued

# adjust bad rows of A only

library(tidyverse)
library(here)
library(lpSolve)

load(here("data/t_wentworth_mat.RData"), verbose = TRUE)

A_votes <- sa1_wentworth |> 
  select(SA1,pp_nm,votes) |> 
  pivot_wider(names_from = SA1, values_from = votes, values_fill = 0) |>
  select(-pp_nm) |> 
  as.matrix()

A_raw <- A_votes 
rownames(A_raw) <- A_dat$pp_nm

V_counts <- y |>
  select(IND,GRN,ON,LP,ALP,Teal,INF) |> 
  as.matrix()
rownames(V_counts) <- y$pp_nm

rownames(A_raw) == rownames(V_counts)

n_j <- rowSums(V_counts)

Y   <- sweep(V_counts, 1, rowSums(V_counts), "/")  # shares, J x P

delta <- n_j - rowSums(A_raw)
bad_rows <- which(abs(delta) > 0)

# For each bad row, solve an integer program to adjust A.
# don't change zero entries, they're probably right
# don't set any entry negative, so adjustments must be <= A_raw[i,]
# don't set any positive entry to zero, so adjustments must be <= A_raw[i,] - 1 (if A_raw[i,j] > 0)
# don't concentrate all adjustments in one column, so minimize sum of squared relative adjustments

# r

# R
# Wrapper: target_sum is the desired new row sum (e.g. n_j[row_i])
# Calls adjust_counts_lp which expects delta = sum(A_row) - target_sum
adjust_row_to_target <- function(A_row, target_sum, min_value = 0, ...) {
  stopifnot(is.numeric(A_row), length(A_row) >= 1)
  current_sum <- sum(A_row)
  delta_needed <- current_sum - as.integer(target_sum)   # >0 => reduce, <0 => increase
  # feasibility checks
  if (delta_needed > (current_sum - length(A_row) * min_value)) {
    stop("Cannot reduce that much: would violate min_value constraint.")
  }
  # call solver
  out <- adjust_counts_lp(A_row = A_row, delta = delta_needed,  ...)
  out
}

# Example: for row i
# desired target = n_j[i]
# res <- adjust_row_to_target(A_raw[i, ], target_sum = n_j[i])
# res$A_new  # adjusted integer row

# R
# coerce bounds into extra constraint rows instead of using lower= / upper=
adjust_counts_lp <- function(A_row, delta) {
  idx <- which(A_row != 0)
  if (length(idx) == 0) return(list(succ = FALSE, message = "no adjustable entries"))
  m <- length(idx)

  # Decision variables: how much to subtract from each non-zero entry
  # delta > 0 => reduce total; delta < 0 => increase total
  # We solve for d[j] >= 0, with sum(d) == delta (allow negative delta by flipping sign)

  if (delta >= 0) {
    # Reduce: d[j] in [0, A_row[idx] - 1] (don't zero out entries), sum(d) == delta
    objective <- rep(1, m)
    const.mat  <- rbind(rep(1, m),   # sum == delta (split into <= and >=)
                        rep(1, m),
                        diag(m),     # d[j] <= A_row[idx] - 1
                        -diag(m))    # d[j] >= 0
    const.dir  <- c("<=", ">=", rep("<=", m), rep("<=", m))
    const.rhs  <- c(delta, delta, A_row[idx] - 1, rep(0, m))
  } else {
    # Increase: d[j] >= 0, sum(d) == -delta
    abs_delta <- -delta
    objective <- rep(1, m)
    const.mat  <- rbind(rep(1, m),
                        rep(1, m),
                        -diag(m))    # d[j] >= 0
    const.dir  <- c("<=", ">=", rep("<=", m))
    const.rhs  <- c(abs_delta, abs_delta, rep(0, m))
  }

  out <- lpSolve::lp(
    direction  = "min",
    objective.in = objective,
    const.mat  = const.mat,
    const.dir  = const.dir,
    const.rhs  = const.rhs,
    int.vec    = seq_len(m)
  )

  if (out$status != 0) return(list(succ = FALSE, status = out$status))

  adjustments <- round(out$solution)

  # Apply adjustments to original row
  A_new <- A_row
  if (delta >= 0) {
    A_new[idx] <- A_row[idx] - adjustments
  } else {
    A_new[idx] <- A_row[idx] + adjustments
  }

  list(succ = TRUE, A_new = A_new)
}

# Example usage:
# A_row <- c(10, 5, 0, 3)
# delta  <- 4   # want newsum = oldsum - 4
# out <- adjust_counts_lp(A_row, delta)
# if (out$success) out$A_new

# R
for (i in bad_rows) {
  cat("Adjusting row", i, "with delta =", delta[i], "\n")
  out <- adjust_row_to_target(A_row = A_raw[i, ], target_sum = n_j[i], min_value = 0)
  if (is.list(out) && isTRUE(out$succ)) {
    A_raw[i, ] <- out$A_new          # <-- was out$solution
    cat("Adjusted row", i, "new sum =", sum(A_raw[i, ]), "\n")
  } else {
    warning(paste("No integer solution found for row", i, "with delta =", delta[i]))
  }
}

## manual adjustments for row 56
A_raw[56,"11801165021"] <- 0
A_raw[56,"11703133305"] <- 0


delta <- n_j - rowSums(A_raw)
bad_rows <- which(abs(delta) > 0)
print(bad_rows)  # should be empty now

save(A_raw, V_counts, file = here("data/t_wentworth_mat_adjusted.RData"))
