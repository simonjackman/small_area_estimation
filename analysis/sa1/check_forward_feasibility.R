# check_forward_feasibility.R
#
# Is the forward model Y = A Theta (same SA1 vote shares at every polling
# place, rows of Theta on the simplex) feasible for Wentworth 2025, using
# the adjusted allocation matrix?
#
# Solves a phase-1 linear program: slack variables absorb violations of the
# forward equation, weighted by polling place turnout so the objective is in
# votes.  Each misassigned vote appears twice (one party over, one under), so
# the number of votes that cannot be reconciled is half the objective.
#
# Result quoted in sa1.qmd (#sec-ill-posed), run 5 December 2026:
#   objective 3,070 -> 1,535 votes (1.4% of turnout), 26 of 63 polling places.

library(here)
library(Matrix)
library(highs)

load(here("data/t_wentworth_mat_adjusted.RData"))
J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
n_j <- rowSums(A_raw)
stopifnot(all(n_j == rowSums(V_counts)))

A <- Matrix(sweep(A_raw, 1, n_j, "/"), sparse = TRUE)
Y <- sweep(V_counts, 1, n_j, "/")

# Variables: vec(Theta) (K*P), s_plus (J*P), s_minus (J*P)
fwd  <- kronecker(Diagonal(P), A)
simp <- kronecker(Matrix(1, 1, P, sparse = TRUE), Diagonal(K))
Icon <- Diagonal(J * P)
A_con <- rbind(
  cbind(fwd, Icon, -Icon),
  cbind(simp, Matrix(0, K, 2 * J * P, sparse = TRUE))
)
rhs <- c(as.vector(Y), rep(1, K))
w <- rep(n_j, P)

res <- highs_solve(
  L = c(rep(0, K * P), w, w),
  lower = 0,
  upper = c(rep(1, K * P), rep(Inf, 2 * J * P)),
  A = A_con, lhs = rhs, rhs = rhs
)

slack <- res$primal_solution[K * P + seq_len(J * P)] +
  res$primal_solution[K * P + J * P + seq_len(J * P)]
S <- matrix(slack, J, P, dimnames = dimnames(V_counts))
votes_by_pp <- rowSums(S * n_j) / 2

cat("status:", res$status_message, "\n")
cat("votes that cannot be reconciled:", round(res$objective_value / 2), "\n")
cat("share of turnout (%):", round(100 * res$objective_value / 2 / sum(n_j), 2), "\n")
cat("polling places with a discrepancy:", sum(votes_by_pp > 1e-9), "of", J, "\n")
print(round(head(sort(votes_by_pp, decreasing = TRUE), 6), 1))
