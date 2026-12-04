
alternating_adjust_v2 <- function(A_raw, V_counts,
                                   lambda   = 1.0,
                                   mu       = 10.0,
                                   max_iter = 50,
                                   tol      = 1e-6) {

  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- rowSims(A_raw)
  Y   <- sweep(V_counts, 1, n_j, "/")

  # Naive Theta from initial A_raw -- frozen reference
  n_k         <- colSums(A_raw)
  B_init      <- t(sweep(A_raw, 2, n_k, "/"))
  Theta_naive <- B_init %*% Y
  Theta_naive <- t(apply(Theta_naive, 1,
                         function(x) pmax(x, 0) / sum(pmax(x, 0))))

  cat("Initial naive estimate fixed as reference.\n\n")

  Theta     <- Theta_naive
  A_current <- A_raw
  KP        <- K * P

  obj_history <- numeric(max_iter)

  joint_obj <- function(A_c, Theta) {
    E <- A_c - A_raw
    norm(E, "F")^2 + lambda * norm(Theta - Theta_naive, "F")^2
  }

  for (iter in 1:max_iter) {

    # --- Step A: fix Theta, update E row-by-row via QP
    # min  ||e_j||^2 + mu * ||v_j - (A_raw[j,] + e_j) Theta||^2
    # s.t. 1'e_j = 0,  e_j >= -A_raw[j,]
    #
    # Expand the fit term:  r0_j = V_counts[j,] - A_raw[j,] %*% Theta
    # Objective = e'(I + mu*Theta Theta')e - 2*mu*(Theta r0_j)'e + const
    # Note: TtT = Theta %*% t(Theta) is P x P; we need t(Theta) %*% Theta (K x K)

    TtT <- Matrix::Matrix(t(Theta) %*% Theta, sparse = TRUE)  # K x K -- FIXED

    E_new <- matrix(0, J, K)

    for (j in 1:J) {
      # residual at A_raw (not A_current) so step is well-posed
      r0_j <- as.vector(V_counts[j, ] - A_raw[j, ] %*% Theta)

      if (sum(abs(r0_j)) < tol) next

      Pmat_j <- 2 * (Matrix::Diagonal(K) + mu * TtT)
      qvec_j <- -2 * mu * as.vector(Theta %*% r0_j)

      C <- rbind(
        Matrix::Matrix(rep(1, K), nrow = 1, sparse = TRUE),
        Matrix::Diagonal(K)
      )
      l <- c(0,           -A_raw[j, ])
      u <- c(0, rep(Inf,  K))

      prob <- osqp::osqp(
        P    = Pmat_j,
        q    = qvec_j,
        A    = C,
        l    = l,
        u    = u,
        pars = osqp::osqpSettings(
          verbose  = FALSE,
          eps_abs  = 1e-8,
          eps_rel  = 1e-8,
          max_iter = 10000,
          polishing = TRUE
        )
      )

      res <- prob@Solve()

      if (res$info$status %in% c("solved", "solved_inaccurate")) {
        E_new[j, ] <- res$x
      } else {
        cat("  Row", j, "E-step:", res$info$status, "\n")
      }
    }

    A_current <- A_raw + E_new

    # --- Step B: fix A_current, update Theta
    # min  lambda*||theta - theta_naive||^2 + ||D^{1/2}(A_current theta - y)||^2
    # s.t. theta >= 0, row-sums = 1
    # Vectorised column-major: vec(Theta) length KP

    A_wtd <- sweep(A_current, 1, sqrt(n_j), "*")   # J x K, weighted

    # Kronecker for column-major vec(Theta): (JP x KP)
    fwd <- Matrix::kronecker(
      Matrix::Diagonal(P),
      Matrix::Matrix(A_wtd, sparse = TRUE)
    )

    Y_wtd_vec       <- as.vector(sweep(Y, 1, sqrt(n_j), "*"))
    theta_naive_vec <- as.vector(Theta_naive)

    Pmat_th <- 2 * (lambda * Matrix::Diagonal(KP) +
                    Matrix::t(fwd) %*% fwd)
    qvec_th <- -2 * (lambda * theta_naive_vec +
                     as.vector(Matrix::t(fwd) %*% Y_wtd_vec))

    # Simplex rows: row k of Theta spans indices k, k+K, k+2K, ..., k+(P-1)*K
    simplex_i <- rep(1:K, each = P)
    simplex_j <- unlist(lapply(1:K, function(k) k + (0:(P - 1)) * K))
    simplex   <- Matrix::sparseMatrix(i = simplex_i, j = simplex_j,
                                      x = 1, dims = c(K, KP))

    A_con <- rbind(simplex, Matrix::Diagonal(KP))
    l_con <- c(rep(1, K), rep(0, KP))
    u_con <- c(rep(1, K), rep(1, KP))

    prob_theta <- osqp::osqp(
      P    = Pmat_th,
      q    = qvec_th,
      A    = A_con,
      l    = l_con,
      u    = u_con,
      pars = osqp::osqpSettings(
        verbose   = FALSE,
        eps_abs   = 1e-8,
        eps_rel   = 1e-8,
        max_iter  = 10000,
        polishing = TRUE
      )
    )

    res_theta <- prob_theta@Solve()
    Theta     <- matrix(res_theta$x, nrow = K, ncol = P)

    # --- Diagnostics ---
    obj               <- joint_obj(A_current, Theta)
    obj_history[iter] <- obj
    fwd_resid_norm    <- norm(V_counts - A_current %*% Theta, "F")

    cat(sprintf(
      "Iter %2d | obj: %12.4f | ||E||_F: %9.4f | ||dTheta||_F: %8.6f | fwd resid: %9.4f\n",
      iter, obj, norm(E_new, "F"),
      norm(Theta - Theta_naive, "F"), fwd_resid_norm
    ))

    if (iter > 1) {
      delta <- obj_history[iter - 1] - obj_history[iter]
      if (delta < -tol)
        cat(sprintf("  WARNING: objective increased by %.6f\n", -delta))
      if (abs(delta) < tol) {
        cat("Converged at iteration", iter, "\n")
        break
      }
    }
  }

  list(
    A_adj        = A_current,
    E            = E_new,
    Theta        = Theta,
    Theta_naive  = Theta_naive,
    fwd_resid    = V_counts - A_current %*% Theta,
    obj_history  = obj_history[seq_len(iter)],
    norm_E       = norm(E_new, "F"),
    norm_resid   = fwd_resid_norm
  )
}
