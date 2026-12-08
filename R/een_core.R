# een_core.R - shared code for the EEN simulation and the corn application.
# Sourced by een_simulation.R and een_corn.R.
# Needs: Matrix, glmnet, genlasso.

suppressPackageStartupMessages({
  library(Matrix)
  library(glmnet)
  library(genlasso)
})

# --- path constants ----------------------------------------------------------
# EEN and SFL both run a 20-point L1 path from l1_max down to 1e-4 * l1_max.
# Kept separate so one can be tuned without moving the other.
EEN_N_L1        <- 20
SFL_N_L1        <- 20

# EEN_L1_RATIO was 1e-3 during a pilot. The wider floor cost L2 without
# fixing the outlier it was meant to address, so it went back to 1e-4.
EEN_L1_RATIO    <- 1e-4
SFL_L1_RATIO    <- 1e-4

# --- constants ---------------------------------------------------------------
EPS_WEIGHT      <- 1e-6
GAMMA           <- 1
RIDGE_GRID      <- 10^seq(-2, 5, length.out = 29)
ENET_ALPHAS     <- seq(0.1, 0.9, by = 0.1)
CD_TOL          <- 1e-7
KKT_TOL         <- 1e-6
POLISH_MAX      <- 400
INTERP_TOL      <- 1e-4

EEN_MAXIT_CV    <- 1000
EEN_MAXIT_FINAL <- 2000
GLASSO_N_LAMBDA <- 50
GLASSO_MAXSTEPS <- 20000
INNER_NFOLDS    <- 5
PLS_MAX_NCOMP   <- 20

# ADMM rho
SFL_RHO         <- 1
SFL_RHO_MIN     <- 1e-3
SFL_RHO_MAX     <- 1e4
SFL_ADAPT_MU    <- 10
SFL_ADAPT_TAU   <- 2
SFL_MAXIT       <- 2000
SFL_TOL         <- 1e-5

NON_SELECTING_METHODS <- c("Fused LASSO", "Trend Filtering")

ALL_METHODS <- c("EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO",
                 "Adaptive LASSO", "Sparse Fused LASSO",
                 "LASSO", "Elastic Net", NON_SELECTING_METHODS)

SELECTING_METHODS <- setdiff(ALL_METHODS, NON_SELECTING_METHODS)

METHOD_COLORS <- c(
  "EEN-D2"             = "#377eb8",
  "EEN-D1"             = "#9ecae1",
  "EN-D2"              = "#b3de69",
  "Smooth-LASSO"       = "#4daf4a",
  "Adaptive LASSO"     = "#e41a1c",
  "Fused LASSO"        = "#ff7f00",
  "Sparse Fused LASSO" = "#66c2a5",
  "Trend Filtering"    = "#a65628",
  "LASSO"              = "#984ea3",
  "Elastic Net"        = "#f781bf",
  "PLS"                = "#333333"
)

# Hash the core plus the driver. Errors if a file is missing so a wrong
# working directory fails loudly.
code_version <- function(owner) {
  files <- c("een_core.R", owner)
  missing <- files[!file.exists(files)]
  if (length(missing))
    stop("code_version: missing source file(s): ",
         paste(missing, collapse = ", "))
  paste(substr(unname(tools::md5sum(files)), 1, 6), collapse = "-")
}

data_hash <- function(x) {
  tf <- tempfile(); on.exit(unlink(tf))
  saveRDS(x, tf)
  substr(unname(tools::md5sum(tf)), 1, 10)
}

# --- penalty matrices --------------------------------------------------------
create_D1 <- function(p) {
  Matrix::bandSparse(n = p - 1, m = p, k = c(0, 1),
                     diagonals = list(rep(-1, p - 1), rep(1, p - 1)))
}

create_D2 <- function(p) {
  Matrix::bandSparse(n = p - 2, m = p, k = c(0, 1, 2),
                     diagonals = list(rep(1, p - 2),
                                      rep(-2, p - 2),
                                      rep(1, p - 2)))
}

create_omega <- function(p) {
  if (p >= 3) Matrix::crossprod(create_D2(p)) else Matrix::Diagonal(p)
}

# Precompute (row, value) neighbours of Omega so the CD inner loop is
# O(1) per coordinate.
build_omega_neighbors <- function(Omega) {
  Omega <- methods::as(methods::as(Omega, "generalMatrix"), "CsparseMatrix")
  p     <- ncol(Omega)
  omega_diag <- as.numeric(Matrix::diag(Omega))
  nbr_idx <- vector("list", p)
  nbr_val <- vector("list", p)
  cptr <- Omega@p; irow <- Omega@i; xval <- Omega@x
  for (j in seq_len(p)) {
    if (cptr[j + 1] <= cptr[j]) {
      nbr_idx[[j]] <- integer(0); nbr_val[[j]] <- numeric(0); next
    }
    rng  <- (cptr[j] + 1):cptr[j + 1]
    rows <- irow[rng] + 1L
    vals <- xval[rng]
    keep <- rows != j
    nbr_idx[[j]] <- rows[keep]
    nbr_val[[j]] <- vals[keep]
  }
  list(diag = omega_diag, idx = nbr_idx, val = nbr_val)
}

make_ctx <- function(p, l2_grid) {
  Omega  <- create_omega(p)
  Omega1 <- Matrix::crossprod(create_D1(p))
  list(Omega       = Omega,
       omega_nbrs  = build_omega_neighbors(Omega),
       Omega1      = Omega1,
       omega_nbrs1 = build_omega_neighbors(Omega1),
       D1_dense    = as.matrix(create_D1(p)),
       D2_dense    = as.matrix(create_D2(p)),
       l2_grid     = l2_grid)
}

make_foldid <- function(n, k) sample(rep(seq_len(k), length.out = n))

total_variation <- function(beta, D1_dense) {
  if (anyNA(beta)) return(NA_real_)
  sum(abs(as.vector(D1_dense %*% beta)))
}

# --- ridge init --------------------------------------------------------------
# Dual form, LOO-tuned. Grid scaled by top eigenvalue of XX' so the same
# numbers work for standardised and centred-only designs.
ridge_init <- function(X, y, lambda_grid = RIDGE_GRID) {
  X  <- unclass(X)
  ed <- eigen(tcrossprod(X), symmetric = TRUE)
  U  <- ed$vectors
  d  <- pmax(ed$values, 0)
  d_max <- max(d, 1)
  lambda_grid <- lambda_grid * d_max
  uty <- as.vector(crossprod(U, y))
  U2  <- U^2
  loo <- vapply(lambda_grid, function(lam) {
    h      <- d / (d + lam)
    fitted <- as.vector(U %*% (h * uty))
    hii    <- as.vector(U2 %*% h)
    mean(((y - fitted) / (1 - hii))^2)
  }, numeric(1))
  lam <- lambda_grid[which.min(loo)]
  alpha <- as.vector(U %*% (uty / (d + lam)))
  list(beta = as.vector(crossprod(X, alpha)), lambda = lam,
       at_edge = (lam == lambda_grid[1] ||
                    lam == lambda_grid[length(lambda_grid)]))
}

# Normalised to mean 1.
adaptive_weights <- function(X, y, gamma = GAMMA) {
  b0 <- ridge_init(X, y)$beta
  w  <- 1 / (abs(b0)^gamma + EPS_WEIGHT)
  w / mean(w)
}

# --- coordinate descent ------------------------------------------------------
cd_pass <- function(set, X, beta, r, n, col_ss, lambda1, lambda2, weights,
                    nb_idx, nb_val, om_d) {
  max_change <- 0
  for (j in set) {
    xj     <- X[, j]
    bj_old <- beta[j]
    zj     <- sum(xj * r) / n + col_ss[j] * bj_old
    idx    <- nb_idx[[j]]
    cj     <- if (length(idx)) sum(nb_val[[j]] * beta[idx]) else 0
    adj    <- zj - lambda2 * cj
    soft   <- sign(adj) * max(abs(adj) - lambda1 * weights[j], 0)
    bj_new <- soft / (col_ss[j] + lambda2 * om_d[j])
    if (bj_new != bj_old) {
      r       <- r - xj * (bj_new - bj_old)
      beta[j] <- bj_new
      max_change <- max(max_change, col_ss[j] * (bj_new - bj_old)^2)
    }
  }
  list(beta = beta, r = r, max_change = max_change)
}

een_objective <- function(X, y, beta, lambda1, lambda2, weights, Omega) {
  0.5 * mean((y - X %*% beta)^2) + lambda1 * sum(weights * abs(beta)) +
    0.5 * lambda2 * sum(beta * as.vector(Omega %*% beta))
}

# Exact solve on the active set with signs fixed. Only accepted if it
# lowers the objective. Accelerator, not the arbiter of convergence.
polish_active <- function(act, X, y, beta, lambda1, lambda2, weights, Omega, n) {
  s   <- sign(beta[act])
  XA  <- X[, act, drop = FALSE]
  K   <- crossprod(XA) / n + lambda2 * as.matrix(Omega[act, act, drop = FALSE])
  rhs <- crossprod(XA, y) / n - lambda1 * weights[act] * s
  sol <- tryCatch(as.vector(solve(K, rhs)), error = function(e) NULL)
  if (is.null(sol) || anyNA(sol) || any(!is.finite(sol))) return(NULL)
  sol[sign(sol) != s] <- 0
  new <- numeric(length(beta)); new[act] <- sol
  if (een_objective(X, y, new, lambda1, lambda2, weights, Omega) <
      een_objective(X, y, beta, lambda1, lambda2, weights, Omega)) new else NULL
}

kkt_violation <- function(X, y, beta, lambda1, lambda2, weights, Omega, n) {
  g   <- -as.vector(crossprod(X, y - X %*% beta)) / n +
    lambda2 * as.vector(Omega %*% beta)
  act <- beta != 0
  v_a <- if (any(act))  max(abs(g[act] + lambda1 * weights[act] * sign(beta[act]))) else 0
  v_i <- if (any(!act)) max(pmax(abs(g[!act]) - lambda1 * weights[!act], 0)) else 0
  max(v_a, v_i)
}

# Full CD sweep, then cheap passes on the nonzero set, then polish, then
# check KKT. Small coefficient change does not imply convergence here
# because Gauss-Seidel on D2'D2 contracts very slowly.
een <- function(X, y, lambda1, lambda2, Omega, weights,
                beta_init = NULL, maxit = EEN_MAXIT_FINAL, tol = CD_TOL,
                omega_nbrs = NULL) {
  n <- nrow(X); p <- ncol(X)
  if (is.null(omega_nbrs)) omega_nbrs <- build_omega_neighbors(Omega)
  beta   <- if (is.null(beta_init)) rep(0, p) else beta_init
  r      <- as.vector(y - X %*% beta)
  col_ss <- colSums(X^2) / n
  nb_idx <- omega_nbrs$idx; nb_val <- omega_nbrs$val; om_d <- omega_nbrs$diag
  all_j  <- seq_len(p)
  thr    <- tol * sum(y^2) / n
  eps    <- KKT_TOL * sqrt(sum(y^2) / n)
  
  converged <- FALSE
  passes <- 0L
  repeat {
    st <- cd_pass(all_j, X, beta, r, n, col_ss, lambda1, lambda2, weights,
                  nb_idx, nb_val, om_d)
    beta <- st$beta; r <- st$r; passes <- passes + 1L
    act <- which(beta != 0)
    if (st$max_change >= thr) {
      while (length(act) && passes < maxit) {
        st <- cd_pass(act, X, beta, r, n, col_ss, lambda1, lambda2, weights,
                      nb_idx, nb_val, om_d)
        beta <- st$beta; r <- st$r; passes <- passes + 1L
        if (st$max_change < thr) break
      }
    }
    if (length(act) && length(act) <= POLISH_MAX) {
      pol <- polish_active(act, X, y, beta, lambda1, lambda2, weights, Omega, n)
      if (!is.null(pol)) { beta <- pol; r <- as.vector(y - X %*% beta) }
    }
    if (kkt_violation(X, y, beta, lambda1, lambda2, weights, Omega, n) <= eps) {
      converged <- TRUE; break
    }
    if (passes >= maxit) break
  }
  list(beta = beta, converged = converged, iter = passes)
}

# Same solution via glmnet on augmented rows. Assumes mean-1 weights.
een_via_glmnet <- function(X, y, lambda1, lambda2, weights, Omega) {
  X <- unclass(X); n <- nrow(X)
  if (lambda2 <= 0) {
    Xa <- X; ya <- y; n_aug <- n
  } else {
    e <- eigen(as.matrix(Omega), symmetric = TRUE)
    keep <- e$values > 1e-10
    if (!any(keep)) return(NULL)
    D <- diag(sqrt(e$values[keep]), nrow = sum(keep)) %*%
      t(e$vectors[, keep, drop = FALSE])
    Xa <- rbind(X, sqrt(n * lambda2) * D)
    ya <- c(y, rep(0, nrow(D)))
    n_aug <- nrow(Xa)
  }
  fit <- glmnet::glmnet(Xa, ya, alpha = 1, lambda = lambda1 * n / n_aug,
                        penalty.factor = weights, standardize = FALSE,
                        intercept = FALSE, thresh = 1e-12)
  as.vector(coef(fit)[-1])
}

validate_een_solver <- function(n_prob = 3, tol = 1e-5, seed = 42) {
  set.seed(seed)
  for (k in seq_len(n_prob)) {
    n <- 60; p <- 40
    X <- scale(matrix(rnorm(n * p), n, p))
    b <- c(rep(2, 4), rep(0, p - 4))
    y <- as.vector(X %*% b + rnorm(n)); y <- y - mean(y)
    w <- adaptive_weights(X, y)
    ctx <- make_ctx(p, 0.5)
    fit <- een(X, y, 0.05, 0.5, ctx$Omega, w, omega_nbrs = ctx$omega_nbrs)
    alt <- een_via_glmnet(X, y, 0.05, 0.5, w, ctx$Omega)
    if (is.null(alt)) stop("validate_een_solver: glmnet returned NULL")
    o1 <- een_objective(X, y, fit$beta, 0.05, 0.5, w, ctx$Omega)
    o2 <- een_objective(X, y, alt,      0.05, 0.5, w, ctx$Omega)
    if (!is.finite(o1) || !is.finite(o2) || abs(o1 - o2) > tol)
      stop(sprintf("validate_een_solver: mismatch %.6g vs %.6g", o1, o2))
  }
  message("validate_een_solver: OK")
  invisible(TRUE)
}

# --- sparse fused LASSO via ADMM ---------------------------------------------
soft_threshold <- function(v, kappa) {
  sign(v) * pmax(abs(v) - kappa, 0)
}

# rho adapts on the residual balance. Fixed point is unchanged by rho.
sfl_admm_single <- function(XtX_over_n, Xty_over_n, D, Dt,
                            lambda1, lambda2,
                            rho_init = SFL_RHO,
                            b0 = NULL, z1_0 = NULL, z2_0 = NULL,
                            u1_0 = NULL, u2_0 = NULL,
                            maxit = SFL_MAXIT, tol = SFL_TOL,
                            adapt_rho = TRUE,
                            mu = SFL_ADAPT_MU, tau = SFL_ADAPT_TAU,
                            rho_min = SFL_RHO_MIN, rho_max = SFL_RHO_MAX) {
  p    <- ncol(XtX_over_n)
  n_D  <- nrow(D)
  DtD  <- as.matrix(Matrix::crossprod(D))
  
  build_chol <- function(rho) chol(XtX_over_n + rho * diag(p) + rho * DtD)
  
  rho    <- rho_init
  K_chol <- build_chol(rho)
  n_rho_changes <- 0L
  
  b  <- if (is.null(b0))    numeric(p)   else b0
  z1 <- if (is.null(z1_0))  b            else z1_0
  z2 <- if (is.null(z2_0))  as.vector(D %*% b) else z2_0
  u1 <- if (is.null(u1_0))  numeric(p)   else u1_0
  u2 <- if (is.null(u2_0))  numeric(n_D) else u2_0
  
  for (it in seq_len(maxit)) {
    rhs   <- Xty_over_n + rho * (z1 - u1) + rho * as.vector(Dt %*% (z2 - u2))
    b_new <- backsolve(K_chol, forwardsolve(t(K_chol), rhs))
    Db    <- as.vector(D %*% b_new)
    
    z1_old <- z1; z2_old <- z2
    z1 <- soft_threshold(b_new + u1, lambda1 / rho)
    z2 <- soft_threshold(Db    + u2, lambda2 / rho)
    
    u1 <- u1 + b_new - z1
    u2 <- u2 + Db    - z2
    b  <- b_new
    
    r_pri  <- sqrt(sum((b - z1)^2) + sum((Db - z2)^2))
    r_dual <- rho * sqrt(sum((z1 - z1_old)^2) + sum((z2 - z2_old)^2))
    
    if (r_pri < tol && r_dual < tol)
      return(list(beta = b, z1 = z1, z2 = z2, u1 = u1, u2 = u2,
                  rho = rho, converged = TRUE, iter = it,
                  n_rho_changes = n_rho_changes))
    
    if (adapt_rho) {
      if (r_pri > mu * r_dual && rho < rho_max) {
        rho <- rho * tau; u1 <- u1 / tau; u2 <- u2 / tau
        K_chol <- build_chol(rho); n_rho_changes <- n_rho_changes + 1L
      } else if (r_dual > mu * r_pri && rho > rho_min) {
        rho <- rho / tau; u1 <- u1 * tau; u2 <- u2 * tau
        K_chol <- build_chol(rho); n_rho_changes <- n_rho_changes + 1L
      }
    }
  }
  list(beta = b, z1 = z1, z2 = z2, u1 = u1, u2 = u2,
       rho = rho, converged = FALSE, iter = maxit,
       n_rho_changes = n_rho_changes)
}

# Warm-started along the lambda path.
fit_sparse_fused <- function(X, y, foldid,
                             n_l1 = SFL_N_L1, ratio = SFL_L1_RATIO,
                             rho_init = SFL_RHO,
                             maxit = SFL_MAXIT, tol = SFL_TOL) {
  X <- unclass(X)
  n <- nrow(X); p <- ncol(X)
  nfolds <- max(foldid)
  
  D  <- create_D1(p)
  Dt <- Matrix::t(D)
  
  l1_max  <- max(abs(crossprod(X, y))) / n
  l1_grid <- exp(seq(log(l1_max), log(l1_max * ratio), length.out = n_l1))
  
  cv_sse        <- numeric(n_l1)
  n_fit         <- 0L
  n_nonconv     <- 0L
  rho_changes_tot <- 0L
  
  for (k in seq_len(nfolds)) {
    tr  <- foldid != k
    Xtr <- X[tr, , drop = FALSE]; ytr <- y[tr]
    Xva <- X[!tr, , drop = FALSE]; yva <- y[!tr]
    
    XtX_over_n <- crossprod(Xtr) / nrow(Xtr)
    Xty_over_n <- as.vector(crossprod(Xtr, ytr)) / nrow(Xtr)
    
    state <- list(b0 = NULL, z1_0 = NULL, z2_0 = NULL, u1_0 = NULL, u2_0 = NULL,
                  rho = rho_init)
    for (i in seq_len(n_l1)) {
      f <- sfl_admm_single(XtX_over_n, Xty_over_n, D, Dt,
                           l1_grid[i], l1_grid[i],
                           rho_init = state$rho,
                           b0 = state$b0, z1_0 = state$z1_0,
                           z2_0 = state$z2_0, u1_0 = state$u1_0,
                           u2_0 = state$u2_0,
                           maxit = maxit, tol = tol)
      state <- list(b0 = f$beta, z1_0 = f$z1, z2_0 = f$z2,
                    u1_0 = f$u1, u2_0 = f$u2, rho = f$rho)
      cv_sse[i]       <- cv_sse[i] + sum((yva - Xva %*% f$beta)^2)
      n_fit           <- n_fit + 1L
      if (!f$converged) n_nonconv <- n_nonconv + 1L
      rho_changes_tot <- rho_changes_tot + f$n_rho_changes
    }
  }
  cv_err <- cv_sse / n
  best   <- which.min(cv_err)
  lambda_best <- l1_grid[best]
  
  XtX_over_n <- crossprod(X) / n
  Xty_over_n <- as.vector(crossprod(X, y)) / n
  
  state <- list(b0 = NULL, z1_0 = NULL, z2_0 = NULL, u1_0 = NULL, u2_0 = NULL,
                rho = rho_init)
  final_fit <- NULL
  for (i in seq_len(best)) {
    f <- sfl_admm_single(XtX_over_n, Xty_over_n, D, Dt,
                         l1_grid[i], l1_grid[i],
                         rho_init = state$rho,
                         b0 = state$b0, z1_0 = state$z1_0,
                         z2_0 = state$z2_0, u1_0 = state$u1_0,
                         u2_0 = state$u2_0,
                         maxit = maxit, tol = tol)
    state <- list(b0 = f$beta, z1_0 = f$z1, z2_0 = f$z2,
                  u1_0 = f$u1, u2_0 = f$u2, rho = f$rho)
    if (i == best) final_fit <- f
  }
  
  list(beta = final_fit$beta, failed = FALSE,
       lambda1 = lambda_best, lambda2 = lambda_best,
       gamma_sfl = 1,
       converged = final_fit$converged,
       nonconv_frac = n_nonconv / n_fit,
       n_rho_changes = rho_changes_tot / n_fit,
       final_rho = final_fit$rho,
       at_boundary = (best == 1 || best == n_l1),
       l1_edge = if (best == 1) 1 else if (best == n_l1) -1 else 0,
       l2_edge = 0)
}

# Cross-check ADMM against genlasso on a small problem where genlasso's path
# is complete. Adaptive rho off so the two solvers see the same problem.
validate_sfl_solver <- function(tol = 1e-3, seed = 7) {
  set.seed(seed)
  n <- 80; p <- 40
  X <- scale(matrix(rnorm(n * p), n, p))
  b_true <- numeric(p); b_true[c(5, 6, 20, 21)] <- c(2, -1.5, 1.5, -2)
  y <- as.vector(X %*% b_true + rnorm(n)); y <- y - mean(y)
  
  D1 <- create_D1(p)
  D_aug <- rbind(as.matrix(D1), diag(p))
  
  lambda_admm <- 0.05
  lambda_gen  <- n * lambda_admm
  
  fit_g <- tryCatch(genlasso::genlasso(y, X = X, D = D_aug, maxsteps = 5000),
                    error = function(e) NULL)
  if (is.null(fit_g) || length(fit_g$lambda) == 0 ||
      lambda_gen > max(fit_g$lambda) || lambda_gen < min(fit_g$lambda)) {
    message("validate_sfl_solver: genlasso path does not cover test lambda, skipping")
    return(invisible(NA))
  }
  beta_g <- as.vector(suppressWarnings(coef(fit_g, lambda = lambda_gen)$beta))
  
  XtX_over_n <- crossprod(X) / n
  Xty_over_n <- as.vector(crossprod(X, y)) / n
  fit_a <- sfl_admm_single(XtX_over_n, Xty_over_n, D1, Matrix::t(D1),
                           lambda_admm, lambda_admm,
                           rho_init = 1,
                           maxit = 20000, tol = 1e-9,
                           adapt_rho = FALSE)
  
  obj_admm <- 0.5 * sum((y - X %*% fit_a$beta)^2) +
    n * lambda_admm * (sum(abs(fit_a$beta)) +
                         sum(abs(as.vector(D1 %*% fit_a$beta))))
  obj_gen  <- 0.5 * sum((y - X %*% beta_g)^2) +
    lambda_gen * sum(abs(D_aug %*% beta_g))
  
  diff <- abs(obj_admm - obj_gen)
  if (!is.finite(diff) || diff > tol)
    stop(sprintf("validate_sfl_solver: mismatch %.4g vs %.4g", obj_admm, obj_gen))
  message("validate_sfl_solver: OK (diff ", format(diff, digits = 3), ")")
  invisible(TRUE)
}

# --- EEN / ablations / Smooth-LASSO ------------------------------------------
# adaptive = TRUE,  Omega = D2'D2 -> EEN-D2
# adaptive = TRUE,  Omega = D1'D1 -> EEN-D1
# adaptive = FALSE, Omega = D2'D2 -> EN-D2
# adaptive = FALSE, Omega = D1'D1 -> Smooth-LASSO
fit_een <- function(X, y, Omega, omega_nbrs, foldid, l2_grid,
                    adaptive = TRUE, gamma = GAMMA,
                    n_l1 = EEN_N_L1, l1_ratio = EEN_L1_RATIO,
                    maxit_cv = EEN_MAXIT_CV, maxit_final = EEN_MAXIT_FINAL) {
  X <- unclass(X)
  n <- nrow(X); p <- ncol(X)
  nfolds <- max(foldid)
  n_l2   <- length(l2_grid)
  
  # Scale lambda2 to column energy so the grid works for standardised and
  # centred-only designs.
  col_scale <- mean(colSums(X^2)) / n
  l2_grid   <- l2_grid * col_scale
  
  w_full  <- if (adaptive) adaptive_weights(X, y, gamma) else rep(1, p)
  l1_max  <- max(abs(crossprod(X, y)) / n / w_full)
  l1_grid <- exp(seq(log(l1_max), log(l1_max * l1_ratio), length.out = n_l1))
  
  cv_sse  <- matrix(0, n_l1, n_l2)
  n_fit <- 0L; n_nonconv <- 0L; n_interp <- 0L
  n_cells <- nfolds * n_l2
  for (k in seq_len(nfolds)) {
    tr   <- foldid != k
    Xtr  <- X[tr, , drop = FALSE];  ytr <- y[tr]
    Xva  <- X[!tr, , drop = FALSE]; yva <- y[!tr]
    w_k  <- if (adaptive) adaptive_weights(Xtr, ytr, gamma) else rep(1, p)
    for (j in seq_len(n_l2)) {
      b <- NULL
      for (i in seq_len(n_l1)) {
        f <- een(Xtr, ytr, l1_grid[i], l2_grid[j], Omega, w_k,
                 beta_init = b, maxit = maxit_cv, omega_nbrs = omega_nbrs)
        b <- f$beta
        cv_sse[i, j] <- cv_sse[i, j] + sum((yva - Xva %*% b)^2)
        n_fit <- n_fit + 1L
        if (!f$converged) n_nonconv <- n_nonconv + 1L
        if (sum((ytr - Xtr %*% b)^2) < INTERP_TOL * sum(ytr^2)) {
          if (i < n_l1) {
            cv_sse[(i + 1):n_l1, j] <- Inf
            n_interp <- n_interp + 1L
          }
          break
        }
      }
    }
  }
  cv_err <- cv_sse / n
  if (all(!is.finite(cv_err))) stop("EEN CV produced no finite errors")
  
  # Ties: prefer smaller lambda2, then larger lambda1. l1_grid is
  # decreasing so row 1 is the largest lambda1.
  min_err <- min(cv_err[is.finite(cv_err)])
  hits <- which(cv_err == min_err, arr.ind = TRUE)
  hits <- hits[order(hits[, 2], hits[, 1]), , drop = FALSE]
  best <- hits[1, ]
  l1 <- l1_grid[best[1]]; l2 <- l2_grid[best[2]]
  
  fin <- een(X, y, l1, l2, Omega, w_full, maxit = maxit_final,
             omega_nbrs = omega_nbrs)
  
  # Boundary flags. -1 = low edge, +1 = high edge, 0 = interior. Picking
  # lambda2 = 0 is a decision, not a boundary hit, so the low-edge flag
  # only fires when the smallest grid value is positive.
  l1_low  <- (best[1] == n_l1)
  l1_high <- (best[1] == 1)
  l2_low  <- (best[2] == 1) && (l2 > 0)
  l2_high <- (best[2] == n_l2)
  
  at_boundary <- l1_low || l1_high || l2_low || l2_high
  l1_edge <- if (l1_low) -1 else if (l1_high) 1 else 0
  l2_edge <- if (l2_low) -1 else if (l2_high) 1 else 0
  
  list(beta = fin$beta, failed = FALSE,
       lambda1 = l1, lambda2 = l2,
       converged = fin$converged,
       nonconv_frac = n_nonconv / n_fit,
       interp_frac  = n_interp  / n_cells,
       at_boundary = at_boundary,
       l1_edge = l1_edge,
       l2_edge = l2_edge,
       cv_errors = cv_err)
}

# --- glmnet baselines --------------------------------------------------------
fit_lasso <- function(X, y, foldid) {
  cv <- cv.glmnet(X, y, alpha = 1, intercept = FALSE,
                  standardize = FALSE, foldid = foldid)
  list(beta = as.vector(coef(cv, s = "lambda.min"))[-1], failed = FALSE)
}

fit_enet <- function(X, y, foldid, alpha_seq = ENET_ALPHAS) {
  best_cvm <- Inf; best_fit <- NULL
  for (a in alpha_seq) {
    f <- cv.glmnet(X, y, alpha = a, intercept = FALSE,
                   standardize = FALSE, foldid = foldid)
    if (min(f$cvm) < best_cvm) { best_cvm <- min(f$cvm); best_fit <- f }
  }
  list(beta = as.vector(coef(best_fit, s = "lambda.min"))[-1], failed = FALSE)
}

# Per-fold weights so validation rows do not influence the weights.
fit_alasso <- function(X, y, foldid, gamma = GAMMA) {
  X <- unclass(X); n <- nrow(X); p <- ncol(X)
  nfolds <- max(foldid)
  
  w_full <- adaptive_weights(X, y, gamma)
  ref <- glmnet::glmnet(X, y, alpha = 1, penalty.factor = w_full,
                        intercept = FALSE, standardize = FALSE)
  lambda_seq <- ref$lambda
  
  cv_sse <- numeric(length(lambda_seq))
  n_va   <- 0L
  for (k in seq_len(nfolds)) {
    tr <- foldid != k
    w_k <- adaptive_weights(X[tr, , drop = FALSE], y[tr], gamma)
    fit_k <- glmnet::glmnet(X[tr, , drop = FALSE], y[tr], alpha = 1,
                            lambda = lambda_seq, penalty.factor = w_k,
                            intercept = FALSE, standardize = FALSE)
    pred <- predict(fit_k, newx = X[!tr, , drop = FALSE])
    cv_sse <- cv_sse + colSums((pred - y[!tr])^2)
    n_va <- n_va + sum(!tr)
  }
  cv_err <- cv_sse / n_va
  lam_best <- lambda_seq[which.min(cv_err)]
  
  final <- glmnet::glmnet(X, y, alpha = 1, lambda = lam_best,
                          penalty.factor = w_full,
                          intercept = FALSE, standardize = FALSE)
  list(beta = as.vector(coef(final)[-1]), failed = FALSE, lambda1 = lam_best)
}

# --- genlasso baselines ------------------------------------------------------
get_beta_matrix <- function(fit, lambda) {
  cf <- suppressWarnings(coef(fit, lambda = lambda))
  B  <- if (is.list(cf)) cf$beta else cf
  as.matrix(B)
}

# genlasso uses unnormalised RSS, so the selected lambda is rescaled by
# n / n_train before the full-sample fit.
fit_genlasso <- function(X, y, D_dense, foldid, n_lambda = GLASSO_N_LAMBDA,
                         maxsteps = GLASSO_MAXSTEPS, ratio = 1e-6) {
  X <- unclass(X)
  n <- nrow(X); p <- ncol(X)
  nfolds <- max(foldid)
  
  fit_full <- tryCatch(genlasso::genlasso(y, X = X, D = D_dense, maxsteps = maxsteps),
                       error = function(e) e)
  if (inherits(fit_full, "error"))
    stop("genlasso path failed: ", conditionMessage(fit_full))
  lam_full <- fit_full$lambda
  if (length(lam_full) == 0 || max(lam_full) <= 0)
    stop("genlasso returned an empty lambda path")
  lam_hi   <- max(lam_full)
  lam_grid <- exp(seq(log(lam_hi), log(lam_hi * ratio), length.out = n_lambda))
  path_end <- min(lam_full)
  
  cv_sse <- matrix(NA_real_, nfolds, n_lambda)
  n_va   <- integer(nfolds)
  n_tr   <- integer(nfolds)
  for (k in seq_len(nfolds)) {
    tr <- foldid != k
    n_va[k] <- sum(!tr); n_tr[k] <- sum(tr)
    fit_k <- tryCatch(
      genlasso::genlasso(y[tr], X = X[tr, , drop = FALSE], D = D_dense,
                         maxsteps = maxsteps),
      error = function(e) NULL)
    if (is.null(fit_k) || length(fit_k$lambda) == 0) next
    path_end <- max(path_end, min(fit_k$lambda))
    B <- tryCatch(get_beta_matrix(fit_k, lam_grid), error = function(e) NULL)
    rm(fit_k)
    if (is.null(B) || ncol(B) != n_lambda || anyNA(B)) next
    res <- y[!tr] - X[!tr, , drop = FALSE] %*% B
    cv_sse[k, ] <- colSums(res^2)
  }
  ok <- rowSums(is.na(cv_sse)) == 0
  if (!any(ok)) stop("genlasso CV failed in every fold")
  
  usable   <- lam_grid >= path_end
  n_usable <- sum(usable)
  if (n_usable < 2) stop("genlasso paths end too early: fewer than 2 usable lambdas")
  mean_err <- colSums(cv_sse[ok, , drop = FALSE]) / sum(n_va[ok])
  mean_err[!usable] <- Inf
  best <- which.min(mean_err)
  
  n_train <- mean(n_tr)
  lam_final <- lam_grid[best] * n / n_train
  beta <- as.vector(get_beta_matrix(fit_full, lam_final)[, 1])
  
  list(beta = beta, failed = FALSE, lambda1 = lam_final,
       lambda_grid_used = lam_grid[best],
       cv_min = mean_err[best],
       at_boundary    = (best == 1 || best == n_usable),
       at_lambda_min  = (best == n_usable),
       path_truncated = (n_usable < n_lambda),
       hit_maxsteps   = (length(lam_full) >= maxsteps),
       cv_fold_failures = sum(!ok))
}

# --- PLS ---------------------------------------------------------------------
fit_pls <- function(X, y, foldid, max_ncomp = PLS_MAX_NCOMP) {
  if (!requireNamespace("pls", quietly = TRUE))
    stop("package 'pls' is required for PLS")
  X <- unclass(X); n <- nrow(X)
  nc <- min(max_ncomp, n - ceiling(n / max(foldid)) - 2, ncol(X))
  df <- data.frame(y = y); df$X <- X
  fit <- pls::plsr(y ~ X, ncomp = nc, data = df, scale = FALSE,
                   validation = "CV", segment.type = "custom",
                   segments = split(seq_len(n), foldid))
  rm_arr  <- pls::RMSEP(fit, estimate = "CV", intercept = FALSE)$val
  cv_rmse <- as.numeric(rm_arr)
  if (length(cv_rmse) != nc)
    stop("RMSEP returned ", length(cv_rmse), " values for ", nc, " components")
  k <- which.min(cv_rmse)
  list(beta = as.vector(coef(fit, ncomp = k)), failed = FALSE, ncomp = k)
}

# --- dispatcher --------------------------------------------------------------
fit_method <- function(method, X, y, foldid, ctx) {
  out <- tryCatch(
    switch(method,
           "EEN-D2"          = fit_een(X, y, ctx$Omega, ctx$omega_nbrs, foldid,
                                       ctx$l2_grid, adaptive = TRUE),
           "EEN-D1"          = fit_een(X, y, ctx$Omega1, ctx$omega_nbrs1, foldid,
                                       ctx$l2_grid, adaptive = TRUE),
           "EN-D2"           = fit_een(X, y, ctx$Omega, ctx$omega_nbrs, foldid,
                                       ctx$l2_grid, adaptive = FALSE),
           "Smooth-LASSO"    = fit_een(X, y, ctx$Omega1, ctx$omega_nbrs1, foldid,
                                       ctx$l2_grid, adaptive = FALSE),
           "Adaptive LASSO"  = fit_alasso(X, y, foldid),
           "Fused LASSO"     = fit_genlasso(X, y, ctx$D1_dense, foldid),
           "Sparse Fused LASSO" = fit_sparse_fused(X, y, foldid),
           "Trend Filtering" = fit_genlasso(X, y, ctx$D2_dense, foldid),
           "LASSO"           = fit_lasso(X, y, foldid),
           "Elastic Net"     = fit_enet(X, y, foldid),
           "PLS"             = fit_pls(X, y, foldid),
           stop("unknown method: ", method)),
    error = function(e) list(beta = rep(NA_real_, ncol(X)), failed = TRUE,
                             error = conditionMessage(e)))
  out$failed <- isTRUE(out$failed)
  out
}

fit_diag <- function(fit) {
  num <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
  data.frame(
    Failed          = fit$failed,
    Error           = if (is.null(fit$error)) NA_character_ else fit$error,
    lambda1         = num(fit$lambda1),
    lambda2         = num(fit$lambda2),
    gamma_sfl       = num(fit$gamma_sfl),
    ncomp           = num(fit$ncomp),
    at_boundary     = num(fit$at_boundary),
    l1_edge         = num(fit$l1_edge),
    l2_edge         = num(fit$l2_edge),
    at_lambda_min   = num(fit$at_lambda_min),
    path_truncated  = num(fit$path_truncated),
    hit_maxsteps    = num(fit$hit_maxsteps),
    nonconv_frac    = num(fit$nonconv_frac),
    n_rho_changes   = num(fit$n_rho_changes),
    final_rho       = num(fit$final_rho),
    interp_frac     = num(fit$interp_frac),
    final_converged = num(fit$converged),
    stringsAsFactors = FALSE
  )
}

# --- parallel ----------------------------------------------------------------
export_globals <- function(cl) {
  nms  <- ls(globalenv())
  keep <- nms[vapply(nms, function(nm) {
    is.function(get(nm, envir = globalenv())) ||
      grepl("^[A-Z][A-Z0-9_]{1,}$", nm)
  }, logical(1))]
  parallel::clusterExport(cl, keep, envir = globalenv())
  invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages({
    library(Matrix); library(glmnet); library(genlasso)
  })))
  invisible(keep)
}

# --- inference ---------------------------------------------------------------
nadeau_bengio <- function(d, k_folds) {
  d <- d[is.finite(d)]
  J <- length(d)
  if (J < 3) return(c(mean = NA, lower = NA, upper = NA, t = NA, p = NA, J = J))
  se  <- sqrt((1 / J + 1 / (k_folds - 1)) * var(d))
  t   <- mean(d) / se
  ci  <- mean(d) + c(-1, 1) * qt(0.975, J - 1) * se
  c(mean = mean(d), lower = ci[1], upper = ci[2], t = t,
    p = 2 * pt(-abs(t), df = J - 1), J = J)
}

mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
sd_or_na   <- function(x) if (sum(!is.na(x)) < 2) NA_real_ else sd(x, na.rm = TRUE)

config_hash <- function(cfg) {
  tf <- tempfile(); on.exit(unlink(tf))
  writeLines(paste(deparse(cfg), collapse = "\n"), tf)
  substr(unname(tools::md5sum(tf)), 1, 10)
}