## test compatability of A matrix with counts

library(tidyverse)
library(here)
library(lpSolve)

load(here("data/t_wentworth_mat.RData"))

A_votes <- sa1_wentworth |> 
  select(SA1,pp_nm,votes) |> 
  pivot_wider(names_from = SA1, values_from = votes, values_fill = 0) |>
  select(-pp_nm) |> 
  as.matrix()

A_raw <- sa1_wentworth |> 
  select(SA1,pp_nm,votes_adjusted) |> 
  pivot_wider(names_from = SA1, values_from = votes_adjusted, values_fill = 0) |>
  select(-pp_nm) |> 
  as.matrix()

V_counts <- y |>
  select(IND,GRN,ON,LP,ALP,Teal,INF) |> 
  as.matrix()
n_j_V <- rowSums(V_counts)

Y   <- sweep(V_counts, 1, rowSums(V_counts), "/")  # shares, J x P

## adjust rows of A_raw so rowsums match rowsums of V_counts (should be close already)
all(abs(rowSums(A_raw) - n_j_V) < 1E-6)
A_raw <- sweep(A_raw, 1, rowSums(V_counts) / rowSums(A_raw), "*")
all(abs(rowSums(A_raw) - n_j_V) < 1E-6)
rownames(A_raw) <- A_dat$pp_nm

round_row_constrained <- function(x_row, target_sum) {
  floors    <- floor(x_row)
  remainder <- x_row - floors
  deficit   <- target_sum - sum(floors)
  # Allocate deficit to entries with largest remainders
  idx <- order(remainder, decreasing = TRUE)[seq_len(deficit)]
  floors[idx] <- floors[idx] + 1
  floors
}

A_raw_int <- t(mapply(
  round_row_constrained,
  asplit(A_raw, 1),       # list of rows
  as.list(n_j_V)          # target row sums
))

# Verify
all(rowSums(A_raw_int) == n_j_V)

## party-by-party feasibility check --------------------------------
A_int <- sweep(A_raw_int, 1, n_j_V, "/")

find_feasible_solution <- function(A_raw, V_counts, tol = 1e-6) {
  
  require(highs)
  
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- rowSums(A_raw)
  
  # Variables: vec(Theta) of length KP
  # theta[(p-1)*K + k] = Theta[k,p]
  KP <- K * P
  
  # Forward model: (I_P kron A_raw) vec(Theta) = vec(V_counts)
  # JP equality constraints
  fwd <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_raw, sparse = TRUE))   # JP x KP
  
  # Simplex: (1_P' kron I_K) vec(Theta) = 1_K
  # K equality constraints  
  simplex <- Matrix::kronecker(
    Matrix::Matrix(t(rep(1, P)), sparse = TRUE),
    Matrix::Diagonal(K))                    # K x KP
  
  # Stack all equality constraints
  A_con <- rbind(fwd, simplex)
  lhs   <- c(as.vector(V_counts), rep(1, K))
  rhs   <- lhs  # equalities
  
  # Variable bounds: 0 <= theta_kp <= 1
  lower <- rep(0, KP)
  upper <- rep(1, KP)
  
  # Objective: zero (pure feasibility)
  obj <- rep(0, KP)
  
  cat("Solving feasibility LP...\n")
  cat("  Variables:", KP, "\n")
  cat("  Constraints:", nrow(A_con), "\n")
  
 res <- highs_solve(
  L     = obj,
  A     = A_con,
  lhs   = lhs,
  rhs   = rhs,
  lower = lower,
  upper = upper
  )

  cat("  Status:", res$status_message, "\n")

if (res$status_message == "Optimal") {
  
    Theta <- matrix(res$primal_solution, nrow = K, ncol = P)
    
    # Diagnostics
    fwd_resid   <- V_counts - A_raw %*% Theta
    simplex_err <- rowSums(Theta) - 1
    
    cat("\nSolution diagnostics:\n")
    cat("  Max forward model residual:", 
        round(max(abs(fwd_resid)), 8), "\n")
    cat("  Max simplex violation:     ", 
        round(max(abs(simplex_err)), 8), "\n")
    cat("  Any negative values:       ", 
        any(Theta < -tol), "\n")
    cat("  Range of theta values:     ", 
        round(range(Theta), 6), "\n")
    
    return(list(
      Theta     = Theta,
      fwd_resid = fwd_resid,
      status    = "feasible"
    ))
    
  } else {
    cat("\nNo feasible solution exists under current A and V_counts.\n")
    cat("The system is fundamentally inconsistent.\n")
    return(list(
      Theta  = NULL,
      status = "infeasible"
    ))
  }
}

find_feasible_solution(A_votes, V_counts)
find_feasible_solution(A_raw, V_counts)
find_feasible_solution(A_raw_int, V_counts)

library(igraph)

network_flow_diagnostic <- function(A_raw, V_counts, p_idx) {
  J <- nrow(A_raw); K <- ncol(A_raw)
  v_p <- V_counts[, p_idx]
  n_k <- colSums(A_raw)
  
  # Build bipartite graph:
  # Node 1: source
  # Nodes 2:(K+1): SA1s
  # Nodes (K+2):(K+J+1): polling places  
  # Node (K+J+2): sink
  
  source_node <- 1
  sa1_nodes   <- 2:(K+1)
  pp_nodes    <- (K+2):(K+J+1)
  sink_node   <- K+J+2
  n_nodes     <- K+J+2
  
  # Edges and capacities
  edges <- c()
  caps  <- c()
  
  # Source -> SA1s: capacity = SA1 share of party p votes
  # (proportional to turnout as starting estimate)
  sa1_supply <- n_k / sum(n_k) * sum(v_p)
  for (k in 1:K) {
    edges <- c(edges, source_node, sa1_nodes[k])
    caps  <- c(caps, sa1_supply[k])
  }
  
  # SA1s -> polling places: capacity = A_raw[j,k]
  for (j in 1:J) {
    for (k in which(A_raw[j,] > 0)) {
      edges <- c(edges, sa1_nodes[k], pp_nodes[j])
      caps  <- c(caps, A_raw[j,k])
    }
  }
  
  # Polling places -> sink: capacity = observed vote count
  for (j in 1:J) {
    edges <- c(edges, pp_nodes[j], sink_node)
    caps  <- c(caps, v_p[j])
  }
  
  g <- igraph::make_directed_graph(edges, n = n_nodes)
  igraph::E(g)$capacity <- caps
  
  mf <- igraph::max_flow(g, source = source_node, target = sink_node)
  
  cat("Party", p_idx, "\n")
  cat("  Max flow:        ", mf$value, "\n")
  cat("  Required flow:   ", sum(v_p), "\n")
  cat("  Feasible:        ", abs(mf$value - sum(v_p)) < 1, "\n")
  cat("  Flow deficit:    ", sum(v_p) - mf$value, "\n")
  
  mf
}

mf <- list()
for(i in 1:ncol(V_counts)) {
  mf[[i]] <- network_flow_diagnostic(A_raw, V_counts, p_idx = i)
}

# party by party feasibility --------------------------------------
check_party_feasibility_pure <- function(A_raw, V_counts) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  
  for (p in 1:P) {
    res <- highs_solve(
      L     = rep(0, K),
      A     = A_raw,
      lhs   = V_counts[, p],
      rhs   = V_counts[, p],
      lower = rep(0, K),
      upper = rep(1, K)
    )
    cat("Party", p, ":", res$info$primal_solution_status, "\n")
  }
}

check_party_feasibility_pure(A_raw, V_counts)

## quantify incompatibility
quantify_incompatibility <- function(A_raw, V_counts) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- rowSums(A_raw)
  
  results <- data.frame(
    party           = 1:P,
    total_slack     = NA_real_,
    max_pp_slack    = NA_real_,
    slack_as_pct_nj = NA_real_,
    worst_pp        = NA_integer_
  )
  
  for (p in 1:P) {
    v_p    <- V_counts[, p]
    n_vars <- K + 2*J
    
    res <- highs_solve(
      L     = c(rep(0, K), rep(1, J), rep(1, J)),
      A     = cbind(A_raw, diag(J), -diag(J)),
      lhs   = v_p,
      rhs   = v_p,
      lower = rep(0, n_vars),
      upper = c(rep(1, K), rep(Inf, 2*J))
    )
    
    s_pos <- res$primal_solution[(K+1):(K+J)]
    s_neg <- res$primal_solution[(K+J+1):(K+2*J)]
    slack <- s_pos + s_neg
    
    results$total_slack[p]     <- sum(slack)
    results$max_pp_slack[p]    <- max(slack)
    results$slack_as_pct_nj[p] <- 100 * sum(slack) / sum(v_p)
    results$worst_pp[p]        <- which.max(slack)
  }
  
  print(results)
  
  # Polling place breakdown for worst party
  worst_p <- which.max(results$total_slack)
  cat("\nPolling place slack breakdown for worst party (", 
      worst_p, "):\n")
  
  v_p    <- V_counts[, worst_p]
  n_vars <- K + 2*J
  
  res <- highs_solve(
    L     = c(rep(0, K), rep(1, J), rep(1, J)),
    A     = cbind(A_raw, diag(J), -diag(J)),
    lhs   = v_p,
    rhs   = v_p,
    lower = rep(0, n_vars),
    upper = c(rep(1, K), rep(Inf, 2*J))
  )
  
  s_pos <- res$primal_solution[(K+1):(K+J)]
  s_neg <- res$primal_solution[(K+J+1):(K+2*J)]
  slack <- s_pos + s_neg
  
  pp_breakdown <- data.frame(
    polling_place = rownames(A_raw),
    n_j           = n_j,
    v_p           = v_p,
    share_p       = round(v_p / n_j, 4),
    slack         = round(slack, 4),
    slack_pct     = round(100 * slack / pmax(v_p, 1), 2)
  ) |> 
    arrange(desc(slack_pct))
  
  print(pp_breakdown)
  
  invisible(results)
}

quantify_incompatibility(A_raw, V_counts)



## relax simplex constraint  
# Joint feasibility WITHOUT simplex constraint
find_feasible_nosimplex <- function(A_raw, V_counts, tol = 1e-6) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  KP <- K * P
  
  # Forward model only: (I_P kron A) vec(Theta) = vec(V)
  fwd <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_raw, sparse = TRUE))
  
  res <- highs_solve(
    L     = rep(0, KP),
    A     = fwd,
    lhs   = as.vector(V_counts),
    rhs   = as.vector(V_counts),
    lower = rep(0, KP),
    upper = rep(1, KP)
  )
  
  cat("Joint feasibility WITHOUT simplex:", 
      res$info$primal_solution_status, "\n")
  res
}

# Joint feasibility WITH simplex constraint
find_feasible_withsimplex <- function(A_raw, V_counts, tol = 1e-6) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  KP <- K * P
  
  fwd <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_raw, sparse = TRUE))
  
  simplex <- Matrix::kronecker(
    Matrix::Matrix(t(rep(1, P)), sparse = TRUE),
    Matrix::Diagonal(K))
  
  A_con <- rbind(fwd, simplex)
  lhs   <- c(as.vector(V_counts), rep(1, K))
  rhs   <- lhs
  
  res <- highs_lp(
    L     = rep(0, KP),
    A     = A_con,
    lhs   = lhs,
    rhs   = rhs,
    lower = rep(0, KP),
    upper = rep(1, KP)
  )
  
  cat("Joint feasibility WITH simplex:   ", 
      res$info$primal_solution_status, "\n")
  res
}

res <- find_feasible_nosimplex(A_raw,V_counts)


  