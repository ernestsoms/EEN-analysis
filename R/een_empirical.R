# een_empirical.R - nested repeated cross-validation on the real data sets.
#
# Design (fixed before any result was seen):
#   * outer loop: OUTER_REPEATS x OUTER_FOLDS cross-validation (5-fold x 2),
#     the same outer partitions for every method;
#   * inner loop: 5-fold CV on the outer-training rows only, one inner
#     partition per outer split shared by every method;
#   * preprocessing on outer-training rows only: centre y, centre and scale
#     each channel (the column-standardised setting of the simulation);
#   * spectra with 700 channels at 2 nm are thinned to every second channel
#     (4 nm, 350 channels) for computational reasons; all methods see the
#     same thinned matrix;
#   * criterion: held-out MSE (reported as RMSE).
# Each outer split is checkpointed to outputs/empirical/<data>/split_XX.rds.
#
# Usage: Rscript een_empirical.R <dataset> [<dataset> ...]
#        (dataset = file stem in ../data, e.g. corn_moisture)

source("source_core.R"); suppressWarnings(source_core())
source("een_empirical_methods.R")
suppressPackageStartupMessages(library(pls))   # fit_pls() calls pls::RMSEP, which needs pls attached

DETECT_TOL    <- 1e-4       # as in een_simulation.R
OUTER_FOLDS   <- 5
OUTER_REPEATS <- 2
INNER_FOLDS   <- 5
THIN_P        <- 700        # thin to every 2nd channel when p equals this
EMP_SEED      <- 20261207
FULL_FIT_METHODS <- c("EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO",
                      "Adaptive LASSO", "LASSO", "Sparse Fused LASSO",
                      "Trend Filtering")

load_dataset <- function(stem) {
  d <- readRDS(file.path("..", "data", paste0(stem, ".rds")))
  if (ncol(d$X) == THIN_P) {
    keep <- seq(1, ncol(d$X), by = 2)
    d$X <- d$X[, keep]; d$grid <- d$grid[keep]; d$thinned <- TRUE
  } else d$thinned <- FALSE
  d
}

outer_splits <- function(n, seed) {
  set.seed(seed)
  sp <- list()
  for (r in seq_len(OUTER_REPEATS)) {
    f <- sample(rep(seq_len(OUTER_FOLDS), length.out = n))
    for (k in seq_len(OUTER_FOLDS)) sp[[length(sp) + 1]] <- list(r = r, k = k, test = which(f == k))
  }
  sp
}

num <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else as.numeric(x)[1]

run_split <- function(d, sp, idx, ctx) {
  n  <- nrow(d$X); tr <- setdiff(seq_len(n), sp$test)
  s  <- prep_split(d$X, d$y, tr, scale_x = TRUE)
  set.seed(EMP_SEED + idx)
  fid <- make_foldid(length(tr), INNER_FOLDS)
  rows <- lapply(EMP_METHODS, function(m) {
    f <- fit_emp_method(m, s$Xtr, s$ytr, fid, ctx)
    pred <- s$ymean + as.vector(s$Xte %*% f$beta)
    data.frame(dataset = d$name, split = idx, repeat_id = sp$r, fold = sp$k,
               method = m, mse = mean((s$yte - pred)^2),
               n_test = length(sp$test), n_train = length(tr),
               n_selected = sum(abs(f$beta) > DETECT_TOL),
               tv = sum(abs(diff(f$beta))),
               lambda1 = num(f$lambda1), lambda2 = num(f$lambda2),
               l1_edge = num(f$l1_edge), l2_edge = num(f$l2_edge),
               converged = num(f$converged), kkt_rel = num(f$kkt_rel),
               ncomp = num(f$ncomp), seconds = f$seconds,
               error = if (is.null(f$error)) NA_character_ else f$error,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

run_dataset <- function(stem) {
  d   <- load_dataset(stem)
  out <- file.path("..", "outputs", "empirical", stem)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ctx <- make_emp_ctx(ncol(d$X))
  sps <- outer_splits(nrow(d$X), EMP_SEED + sum(utf8ToInt(stem)))
  for (i in seq_along(sps)) {
    f <- file.path(out, sprintf("split_%02d.rds", i))
    lock <- paste0(f, ".lock")             # lets several processes share a data set
    if (file.exists(f) || !dir.create(lock, showWarnings = FALSE)) next
    t0 <- proc.time()[3]
    res <- run_split(d, sps[[i]], i, ctx)
    saveRDS(res, f); unlink(lock, recursive = TRUE)
    cat(sprintf("[%s] %s split %d/%d done in %.0fs\n", format(Sys.time(), "%H:%M"),
                stem, i, length(sps), proc.time()[3] - t0))
  }
  # full-data fits for coefficient profiles (tuning by 5-fold CV on all rows)
  f <- file.path(out, "full_fit.rds")
  lock <- paste0(f, ".lock")
  if (!file.exists(f) && dir.create(lock, showWarnings = FALSE)) {
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)
    s <- prep_split(d$X, d$y, seq_len(nrow(d$X)), scale_x = TRUE)
    set.seed(EMP_SEED)
    fid <- make_foldid(nrow(d$X), INNER_FOLDS)
    sdv <- apply(d$X, 2, sd)
    fits <- lapply(FULL_FIT_METHODS, function(m) {
      ft <- fit_emp_method(m, s$Xtr, s$ytr, fid, ctx)
      data.frame(dataset = stem, method = m, grid = d$grid,
                 beta_std = ft$beta, beta_raw = ft$beta / sdv,
                 lambda1 = num(ft$lambda1), lambda2 = num(ft$lambda2),
                 converged = num(ft$converged))
    })
    saveRDS(do.call(rbind, fits), f)
    cat(sprintf("[%s] %s full-data fit done\n", format(Sys.time(), "%H:%M"), stem))
  }
}

if (sys.nframe() == 0) {
  for (stem in commandArgs(trailingOnly = TRUE)) run_dataset(stem)
}
