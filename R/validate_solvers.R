# validate_solvers.R - write small test problems and the R solutions to disk
# so that validate_solvers_cvxpy.py can solve the same problems with CVXPY
# (an independent interior-point/conic solver) and compare objectives.
#
# Checked: (a) EEN objective via the augmented-glmnet path + CD certificate
# (fit used in the empirical study); (b) Fused LASSO and (c) Trend Filtering
# via ADMM with the sparsity penalty switched off; (d) Sparse Fused LASSO.
# Problems use real spectra (Tecator, 60 rows x 100 channels) so that the
# conditioning matches the application.
source("source_core.R"); source_core(); source("een_empirical_methods.R")
out <- "../outputs/solver_validation"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
d <- readRDS("../data/tecator_fat.rds")
set.seed(11); rows <- sample(nrow(d$X), 60)
s <- prep_split(d$X, d$y, rows)                      # centre on these rows
X <- s$Xtr; y <- s$ytr; n <- nrow(X); p <- ncol(X)
ctx <- make_emp_ctx(p)
w <- adaptive_weights(X, y)
res <- list()
for (cfg in list(c(l1 = 1e-3, l2 = 1e-2), c(l1 = 1e-2, l2 = 1), c(l1 = 1e-4, l2 = 1e-4))) {
  l1 <- cfg[["l1"]]; l2 <- cfg[["l2"]]
  l1max <- max(abs(crossprod(X, y)) / n / w)
  g  <- exp(seq(log(l1max), log(l1), length.out = 20))
  b0 <- een_path_glmnet(X, y, w, g, l2, ctx$D2m)[, 20]
  ad <- een_admm(X, y, l1, l2, ctx$Omega, w, b_init = b0)
  f  <- een(X, y, l1, l2, ctx$Omega, w, beta_init = ad$beta, maxit = 200,
            omega_nbrs = ctx$omega_nbrs)
  eps <- KKT_TOL * sqrt(sum(y^2) / n)
  res[[length(res) + 1]] <- data.frame(problem = "EEN-D2", l1 = l1, l2 = l2,
                                       obj_R = een_objective(X, y, f$beta, l1, l2, w, ctx$Omega),
                                       kkt_converged = kkt_violation(X, y, f$beta, l1, l2, w, ctx$Omega, n) <= eps)
}
XtX <- crossprod(X) / n; Xty <- as.vector(crossprod(X, y)) / n
for (nm in c("Fused LASSO", "Trend Filtering")) {
  Dm <- if (nm == "Fused LASSO") ctx$D1m else ctx$D2m
  Dsp <- methods::as(Dm, "CsparseMatrix")
  for (fr in c(0.1, 0.01)) {
    lam <- fr * genlasso_lambda_max(X, y, Dm)
    f <- sfl_admm_single(XtX, Xty, Dsp, Matrix::t(Dsp), 0, lam, maxit = 50000, tol = 1e-8)
    res[[length(res) + 1]] <- data.frame(problem = nm, l1 = 0, l2 = lam,
                                         obj_R = 0.5 * mean((y - X %*% f$beta)^2) + lam * sum(abs(Dm %*% f$beta)),
                                         kkt_converged = f$converged)
  }
}
lam <- 0.01 * max(abs(Xty))
Dsp <- methods::as(ctx$D1m, "CsparseMatrix")
f <- sfl_admm_single(XtX, Xty, Dsp, Matrix::t(Dsp), lam, lam, maxit = 50000, tol = 1e-8)
res[[length(res) + 1]] <- data.frame(problem = "Sparse Fused LASSO", l1 = lam, l2 = lam,
                                     obj_R = 0.5 * mean((y - X %*% f$beta)^2) + lam * (sum(abs(f$beta)) + sum(abs(ctx$D1m %*% f$beta))),
                                     kkt_converged = f$converged)
res <- do.call(rbind, res)
write.csv(res, file.path(out, "r_objectives.csv"), row.names = FALSE)
write.csv(X, file.path(out, "X.csv"), row.names = FALSE)
write.csv(data.frame(y = y), file.path(out, "y.csv"), row.names = FALSE)
write.csv(data.frame(w = w), file.path(out, "w.csv"), row.names = FALSE)
print(res)
