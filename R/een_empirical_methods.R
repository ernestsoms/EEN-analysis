# een_empirical_methods.R - solvers and fitting wrappers used by the
# empirical study. Sourced after een_core.R; nothing in een_core.R is
# changed.
#
# Solvers used here:
#  1. EEN family. The coordinate-descent solver in een_core.R stalls when CV
#     selects very small penalties at n << p (on the corn spectra it
#     failed the KKT certificate in most full-sample fits). The estimator is
#     defined by its objective, not by the algorithm, so the CV paths are
#     computed with glmnet on the augmented design [X; sqrt(n*lambda2) D]
#     (exactly the EEN objective, see een_via_glmnet in een_core.R), and the
#     final fit is refined by ADMM and passed through een(), so the same KKT
#     certificate as in the simulation is checked and recorded.
#  2. Fused LASSO and Trend Filtering are solved with the ADMM routine
#     sfl_admm_single() from een_core.R with the sparsity penalty set to
#     zero, along a warm-started lambda path (the simulation used genlasso).
#     All solvers are cross-checked against CVXPY in
#     validate_solvers_cvxpy.py.

# glmnet stops a path early when the deviance ratio exceeds 0.999 or the
# fractional change falls below 1e-5; on collinear spectra this truncates the
# path long before the requested floor. Both rules are switched off, and all
# glmnet calls (EEN paths and baselines) use the same tolerance.
glmnet::glmnet.control(fdev = 0, devmax = 1)
GLM_THRESH <- 1e-8
GLM_MAXIT  <- 1e5

# --- preprocessing -----------------------------------------------------------
# Centre X and y on the training rows; optionally scale X columns.
prep_split <- function(X, y, tr, scale_x = FALSE) {
  mu  <- colMeans(X[tr, , drop = FALSE])
  sdv <- if (scale_x) apply(X[tr, , drop = FALSE], 2, sd) else rep(1, ncol(X))
  sdv[sdv < 1e-12] <- 1
  Xs  <- sweep(sweep(X, 2, mu, "-"), 2, sdv, "/")
  ym  <- mean(y[tr])
  list(Xtr = Xs[tr, , drop = FALSE], ytr = y[tr] - ym,
       Xte = Xs[-tr, , drop = FALSE], yte = y[-tr], ymean = ym)
}

# --- EEN family via augmented glmnet path ------------------------------------
een_path_glmnet <- function(X, y, weights, l1_grid, l2, Dm) {
  n <- nrow(X)
  if (l2 > 0) {
    Xa <- rbind(X, sqrt(n * l2) * Dm)
    ya <- c(y, rep(0, nrow(Dm)))
  } else { Xa <- X; ya <- y }
  na  <- nrow(Xa)
  fit <- suppressWarnings(
    glmnet::glmnet(Xa, ya, alpha = 1, lambda = l1_grid * n / na,
                   penalty.factor = weights, standardize = FALSE,
                   intercept = FALSE, thresh = GLM_THRESH, maxit = GLM_MAXIT))
  B <- as.matrix(fit$beta)
  if (ncol(B) < length(l1_grid))              # glmnet can stop early
    B <- cbind(B, B[, rep(ncol(B), length(l1_grid) - ncol(B))])
  B
}

EMP_L2_GRID <- c(0, 10^seq(-6, 4, length.out = 11))   # wider than simulation

# ADMM for a single (lambda1, lambda2) pair of the EEN objective.
#   min (1/2n)||y - X b||^2 + (lambda2/2) b' Omega b + lambda1 sum w|z|, b = z
# The b-update solves (X'X/n + lambda2 Omega + rho I) b = X'y/n + rho (z - u)
# by a cached Cholesky factor, so ill-conditioning of X'X slows it far less
# than coordinate descent. Returns z (exactly sparse).
een_admm <- function(X, y, l1, l2, Omega, w, b_init = NULL,
                     maxit = 20000, tol_abs = 1e-9, tol_rel = 1e-7) {
  n <- nrow(X); p <- ncol(X)
  G <- crossprod(X) / n + l2 * as.matrix(Omega); q <- as.vector(crossprod(X, y)) / n
  rho <- max(1e-8, mean(diag(G)))
  R <- chol(G + rho * diag(p))
  z <- if (is.null(b_init)) numeric(p) else b_init; u <- numeric(p)
  for (it in seq_len(maxit)) {
    b  <- backsolve(R, forwardsolve(t(R), q + rho * (z - u)))
    zo <- z
    z  <- soft_threshold(b + u, l1 * w / rho)
    u  <- u + b - z
    r  <- sqrt(sum((b - z)^2)); s <- rho * sqrt(sum((z - zo)^2))
    ep <- sqrt(p) * tol_abs + tol_rel * max(sqrt(sum(b^2)), sqrt(sum(z^2)))
    ed <- sqrt(p) * tol_abs + tol_rel * rho * sqrt(sum(u^2))
    if (r < ep && s < ed) break
    if (r > 10 * s)      { rho <- rho * 2; u <- u / 2; R <- chol(G + rho * diag(p)) }
    else if (s > 10 * r) { rho <- rho / 2; u <- u * 2; R <- chol(G + rho * diag(p)) }
  }
  list(beta = z, iter = it)
}

EMP_N_L1     <- 20      # lambda1 path length (as in the simulation)
EMP_L1_RATIO <- 1e-4    # lambda1 floor / lambda1_max (as in the simulation). A floor of
# 1e-6 was tried first: at that depth no l1 solver (glmnet, ADMM,
# CD) reached the KKT tolerance on the spectra and results moved
# with solver settings, so it was abandoned before any comparison.

fit_een_emp <- function(X, y, foldid, Dm, Omega, omega_nbrs,
                        adaptive = TRUE, l2_base = EMP_L2_GRID,
                        n_l1 = EMP_N_L1, l1_ratio = EMP_L1_RATIO) {
  n <- nrow(X); p <- ncol(X); K <- max(foldid)
  col_scale <- mean(colSums(X^2)) / n
  l2_grid   <- l2_base * col_scale
  w_full    <- if (adaptive) adaptive_weights(X, y) else rep(1, p)
  l1_max    <- max(abs(crossprod(X, y)) / n / w_full)
  l1_grid   <- exp(seq(log(l1_max), log(l1_max * l1_ratio), length.out = n_l1))
  cv_sse    <- matrix(0, n_l1, length(l2_grid))
  for (k in seq_len(K)) {
    tr  <- foldid != k
    w_k <- if (adaptive) adaptive_weights(X[tr, , drop = FALSE], y[tr]) else rep(1, p)
    for (j in seq_along(l2_grid)) {
      B <- een_path_glmnet(X[tr, , drop = FALSE], y[tr], w_k, l1_grid,
                           l2_grid[j], Dm)
      cv_sse[, j] <- cv_sse[, j] + colSums((y[!tr] - X[!tr, , drop = FALSE] %*% B)^2)
    }
  }
  cv_err <- cv_sse / n
  hits <- which(cv_err == min(cv_err), arr.ind = TRUE)
  hits <- hits[order(hits[, 2], hits[, 1]), , drop = FALSE]
  best <- hits[1, ]
  l1 <- l1_grid[best[1]]; l2 <- l2_grid[best[2]]
  b0 <- een_path_glmnet(X, y, w_full, l1_grid[seq_len(best[1])], l2, Dm)
  b0 <- b0[, ncol(b0)]
  # Final fit: glmnet start -> ADMM refinement -> CD sweeps with the same
  # KKT certificate as the simulation. The candidate with the lowest
  # objective is kept and its KKT violation is recorded.
  ad  <- een_admm(X, y, l1, l2, Omega, w_full, b_init = b0)
  fin <- een(X, y, l1, l2, Omega, w_full, beta_init = ad$beta,
             maxit = 200, omega_nbrs = omega_nbrs)
  cand <- list(b0, ad$beta, fin$beta)
  objs <- vapply(cand, function(b) een_objective(X, y, b, l1, l2, w_full, Omega), 0)
  beta <- cand[[which.min(objs)]]
  eps  <- KKT_TOL * sqrt(sum(y^2) / n)
  kkt  <- kkt_violation(X, y, beta, l1, l2, w_full, Omega, n)
  list(beta = beta, lambda1 = l1, lambda2 = l2,
       l1_idx = best[1], l2_idx = best[2],
       l1_edge = if (best[1] == n_l1) -1 else if (best[1] == 1) 1 else 0,
       l2_edge = if (best[2] == length(l2_grid)) 1 else
         if (best[2] == 2 && l2 > 0) -1 else 0,
       kkt_rel = kkt / eps, converged = (kkt <= eps))
}

# --- Fused LASSO / Trend filtering via ADMM ----------------------------------
# Smallest lambda at which the fit is the least-squares fit in null(D).
genlasso_lambda_max <- function(X, y, Dm) {
  p <- ncol(X); n <- nrow(X)
  N <- MASS::Null(t(Dm))                       # basis of null(D), p x k
  XN <- X %*% N
  g0 <- qr.solve(XN, y)
  r  <- y - XN %*% g0
  g  <- as.vector(crossprod(X, r)) / n         # orthogonal to null(D)
  u  <- solve(tcrossprod(Dm), Dm %*% g)        # D'u = g
  max(abs(u))
}

admm_path <- function(XtX, Xty, Dm, Dt, lam_seq, maxit = SFL_MAXIT, tol = SFL_TOL) {
  st <- list(b0 = NULL, z1_0 = NULL, z2_0 = NULL, u1_0 = NULL, u2_0 = NULL,
             rho = SFL_RHO)
  B <- matrix(NA_real_, ncol(XtX), length(lam_seq)); conv <- logical(length(lam_seq))
  for (i in seq_along(lam_seq)) {
    f <- sfl_admm_single(XtX, Xty, Dm, Dt, 0, lam_seq[i], rho_init = st$rho,
                         b0 = st$b0, z1_0 = st$z1_0, z2_0 = st$z2_0,
                         u1_0 = st$u1_0, u2_0 = st$u2_0, maxit = maxit, tol = tol)
    st <- list(b0 = f$beta, z1_0 = f$z1, z2_0 = f$z2, u1_0 = f$u1,
               u2_0 = f$u2, rho = f$rho)
    B[, i] <- f$beta; conv[i] <- f$converged
  }
  list(B = B, conv = conv)
}

# ADMM iteration budgets for the fused/trend-filtering/sparse-fused paths:
# 500 per lambda along the tuning paths, 2000 for the final full-sample path
# (core default SFL_MAXIT). Non-convergence is recorded, not hidden.
EMP_ADMM_MAXIT_CV <- 500

fit_genlasso_admm <- function(X, y, foldid, Dm, n_lam = EMP_N_L1, ratio = EMP_L1_RATIO) {
  n <- nrow(X); K <- max(foldid)
  Dsp <- methods::as(Dm, "CsparseMatrix"); Dt <- Matrix::t(Dsp)
  lam_hi  <- genlasso_lambda_max(X, y, Dm)
  lam_seq <- exp(seq(log(lam_hi), log(lam_hi * ratio), length.out = n_lam))
  cv_sse <- numeric(n_lam); nconv <- 0; nfit <- 0
  for (k in seq_len(K)) {
    tr <- foldid != k; ntr <- sum(tr)
    pa <- admm_path(crossprod(X[tr, , drop = FALSE]) / ntr,
                    as.vector(crossprod(X[tr, , drop = FALSE], y[tr])) / ntr,
                    Dsp, Dt, lam_seq, maxit = EMP_ADMM_MAXIT_CV)
    cv_sse <- cv_sse + colSums((y[!tr] - X[!tr, , drop = FALSE] %*% pa$B)^2)
    nconv <- nconv + sum(!pa$conv); nfit <- nfit + n_lam
  }
  best <- which.min(cv_sse)
  pa <- admm_path(crossprod(X) / n, as.vector(crossprod(X, y)) / n, Dsp, Dt,
                  lam_seq[seq_len(best)])
  list(beta = pa$B[, best], lambda1 = lam_seq[best],
       converged = pa$conv[best], nonconv_frac = nconv / nfit,
       l1_edge = if (best == n_lam) -1 else if (best == 1) 1 else 0)
}

# --- glmnet baselines with the empirical lambda floor -----------------------
# Same estimators as fit_lasso / fit_enet / fit_alasso in een_core.R, but the
# lambda path runs to EMP_L1_RATIO * lambda_max so that no method is held
# back by a shallower path than the EEN family. An edge flag is returned.
# Final fits of every l1-type method are refined with the same ADMM solver
# (een_admm) used for the EEN family, so that differences at very small
# lambda reflect the estimators and not the accuracy of glmnet's path.
refine_l1 <- function(X, y, b0, l1, l2, Omega, w) {
  ad <- een_admm(X, y, l1, l2, Omega, w, b_init = b0)
  o0 <- een_objective(X, y, b0, l1, l2, w, Omega)
  o1 <- een_objective(X, y, ad$beta, l1, l2, w, Omega)
  b  <- if (o1 <= o0) ad$beta else b0
  eps <- KKT_TOL * sqrt(sum(y^2) / nrow(X))
  attr(b, "kkt_rel") <- kkt_violation(X, y, b, l1, l2, w, Omega, nrow(X)) / eps
  b
}
kkt_of <- function(b) { k <- attr(b, "kkt_rel"); list(kkt_rel = k, converged = k <= 1) }
glm_edge <- function(lam, best) if (best == lam[length(lam)]) -1 else if (best == lam[1]) 1 else 0

fit_lasso_emp <- function(X, y, foldid) {
  cv <- cv.glmnet(X, y, alpha = 1, intercept = FALSE, standardize = FALSE,
                  foldid = foldid, lambda.min.ratio = EMP_L1_RATIO, nlambda = 100,
                  thresh = GLM_THRESH, maxit = GLM_MAXIT)
  b0 <- as.vector(coef(cv, s = "lambda.min"))[-1]
  p <- ncol(X)
  b  <- refine_l1(X, y, b0, cv$lambda.min, 0, Matrix::Diagonal(p), rep(1, p))
  c(list(beta = as.vector(b), lambda1 = cv$lambda.min,
         l1_edge = glm_edge(cv$lambda, cv$lambda.min)), kkt_of(b))
}
fit_enet_emp <- function(X, y, foldid, alpha_seq = ENET_ALPHAS) {
  best <- NULL
  for (a in alpha_seq) {
    f <- cv.glmnet(X, y, alpha = a, intercept = FALSE, standardize = FALSE,
                   foldid = foldid, lambda.min.ratio = EMP_L1_RATIO, nlambda = 100,
                   thresh = GLM_THRESH, maxit = GLM_MAXIT)
    if (is.null(best) || min(f$cvm) < min(best$cvm)) { best <- f; best$alpha <- a }
  }
  b0 <- as.vector(coef(best, s = "lambda.min"))[-1]
  p <- ncol(X); lam <- best$lambda.min; a <- best$alpha
  # glmnet EN: lam * (a |b|_1 + (1-a)/2 |b|_2^2)  ->  l1 = lam a, l2 = lam (1-a), Omega = I
  b <- refine_l1(X, y, b0, lam * a, lam * (1 - a), Matrix::Diagonal(p), rep(1, p))
  c(list(beta = as.vector(b), lambda1 = lam, lambda2 = a,
         l1_edge = glm_edge(best$lambda, best$lambda.min)), kkt_of(b))
}
fit_alasso_emp <- function(X, y, foldid, gamma = GAMMA) {
  n <- nrow(X); K <- max(foldid)
  w_full <- adaptive_weights(X, y, gamma)
  lmax <- max(abs(crossprod(X, y)) / n / w_full)
  lam  <- exp(seq(log(lmax), log(lmax * EMP_L1_RATIO), length.out = 100))
  cv_sse <- numeric(length(lam))
  for (k in seq_len(K)) {
    tr <- foldid != k
    w_k <- adaptive_weights(X[tr, , drop = FALSE], y[tr], gamma)
    fk <- glmnet::glmnet(X[tr, , drop = FALSE], y[tr], alpha = 1, lambda = lam,
                         penalty.factor = w_k, intercept = FALSE, standardize = FALSE,
                         thresh = GLM_THRESH, maxit = GLM_MAXIT)
    B <- as.matrix(fk$beta)
    if (ncol(B) < length(lam)) B <- cbind(B, B[, rep(ncol(B), length(lam) - ncol(B))])
    cv_sse <- cv_sse + colSums((y[!tr] - X[!tr, , drop = FALSE] %*% B)^2)
  }
  b <- which.min(cv_sse)
  fin <- glmnet::glmnet(X, y, alpha = 1, lambda = lam[seq_len(b)], penalty.factor = w_full,
                        intercept = FALSE, standardize = FALSE,
                        thresh = GLM_THRESH, maxit = GLM_MAXIT)
  b0 <- as.vector(fin$beta[, ncol(fin$beta)])
  bb <- refine_l1(X, y, b0, lam[b], 0, Matrix::Diagonal(ncol(X)), w_full)
  c(list(beta = as.vector(bb), lambda1 = lam[b], l1_edge = glm_edge(lam, lam[b])), kkt_of(bb))
}

# --- dispatcher --------------------------------------------------------------
# Fused LASSO is implemented (fit_emp_method) but left out of the empirical
# comparison for computational reasons: its ADMM path costs about a minute
# per fit at p = 350, and its target structure (piecewise-constant
# coefficients) is the least plausible one for smooth spectra.
EMP_METHODS <- c("EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO", "Adaptive LASSO",
                 "LASSO", "Elastic Net", "Sparse Fused LASSO",
                 "Trend Filtering", "PLS")

make_emp_ctx <- function(p) {
  D2 <- as.matrix(create_D2(p)); D1 <- as.matrix(create_D1(p))
  ctx <- make_ctx(p, EMP_L2_GRID)
  c(ctx, list(D1m = D1, D2m = D2))
}

fit_emp_method <- function(m, X, y, foldid, ctx) {
  t0 <- proc.time()[["elapsed"]]
  out <- tryCatch(switch(m,
                         "EEN-D2"       = fit_een_emp(X, y, foldid, ctx$D2m, ctx$Omega,  ctx$omega_nbrs,  TRUE),
                         "EEN-D1"       = fit_een_emp(X, y, foldid, ctx$D1m, ctx$Omega1, ctx$omega_nbrs1, TRUE),
                         "EN-D2"        = fit_een_emp(X, y, foldid, ctx$D2m, ctx$Omega,  ctx$omega_nbrs,  FALSE),
                         "Smooth-LASSO" = fit_een_emp(X, y, foldid, ctx$D1m, ctx$Omega1, ctx$omega_nbrs1, FALSE),
                         "Adaptive LASSO"     = fit_alasso_emp(X, y, foldid),
                         "LASSO"              = fit_lasso_emp(X, y, foldid),
                         "Elastic Net"        = fit_enet_emp(X, y, foldid),
                         "Sparse Fused LASSO" = fit_sparse_fused(X, y, foldid, n_l1 = EMP_N_L1,
                                                                 ratio = EMP_L1_RATIO,
                                                                 maxit = EMP_ADMM_MAXIT_CV),
                         "Fused LASSO"        = fit_genlasso_admm(X, y, foldid, ctx$D1m),
                         "Trend Filtering"    = fit_genlasso_admm(X, y, foldid, ctx$D2m),
                         "PLS"                = fit_pls(X, y, foldid),
                         stop("unknown method ", m)),
                  error = function(e) list(beta = rep(NA_real_, ncol(X)), error = conditionMessage(e)))
  out$seconds <- proc.time()[["elapsed"]] - t0
  out
}
