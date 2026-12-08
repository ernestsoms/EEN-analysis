# een_semisynthetic.R - semi-synthetic study on a real spectral design.
#
# Purpose: the real-data study cannot say whether the conditions under which
# EEN-D2 helps in the simulation (a smooth, localised coefficient profile)
# carry over to the far stronger collinearity of real spectra, because the
# true coefficient profile of a real response is unknown. Here the design
# matrix is a real NIR spectrum set and only the coefficient vector and the
# noise are synthetic, so the truth is known while the correlation structure
# is real. Fixed before any semi-synthetic result was seen:
#   * X        : corn spectra (pcv::corn, 80 x 700, SNV), thinned to 350
#                channels (4 nm) as in the empirical study, standardised;
#   * beta*    : two Gaussian absorption bands of opposite sign, centres
#                drawn uniformly in channels 60-290, at least 4 widths
#                apart, heights U(1, 2) on the standardised scale;
#                width sigma_b = 2 channels ("narrow", 8 nm) or 6 channels
#                ("wide", 24 nm);
#   * noise    : Gaussian, variance set so that var(X beta*) / sigma^2 = 4;
#   * split    : 60 training rows, 20 test rows, redrawn each replication;
#   * reps     : 15 per width (planned 20; reduced for run time before any
#                result was inspected); seed 3030 + rep;
#   * methods  : EEN factorial arms, adaptive LASSO, LASSO, elastic net,
#                PLS, trend filtering (sparse fused LASSO omitted to save
#                time; it was dominated on smooth designs in the simulation);
#   * metrics  : L2 error, test prediction error (excess), as in the
#                simulation; paired log-ratio t-tests vs EEN-D2.
# Usage: Rscript een_semisynthetic.R narrow|wide

source("source_core.R"); suppressWarnings(source_core())
source("een_empirical_methods.R")
suppressPackageStartupMessages(library(pls))

SS_METHODS <- c("EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO", "Adaptive LASSO",
                "LASSO", "Elastic Net", "PLS", "Trend Filtering")
SS_REPS <- 15; SS_SNR <- 4; SS_NTR <- 60   # reps reduced from 20 to 15 for run time,
                                           # decided before any result was inspected

make_beta <- function(p, width) {
  repeat {
    cen <- sort(runif(2, 60, 290))
    if (diff(cen) >= 4 * width) break
  }
  amp <- c(1, -1) * runif(2, 1, 2)
  idx <- seq_len(p)
  rowSums(sapply(1:2, function(k) amp[k] * exp(-0.5 * ((idx - cen[k]) / width)^2)))
}

run_ss <- function(width_name) {
  width <- c(narrow = 2, wide = 6)[[width_name]]
  d <- readRDS("../data/corn_moisture.rds")
  X0 <- d$X[, seq(1, ncol(d$X), by = 2)]
  out <- file.path("..", "outputs", "semisynthetic", width_name)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ctx <- make_emp_ctx(ncol(X0))
  for (r in seq_len(SS_REPS)) {
    f <- file.path(out, sprintf("rep_%02d.rds", r))
    if (file.exists(f)) next
    set.seed(3030 + r)
    tr <- sort(sample(nrow(X0), SS_NTR))
    mu <- colMeans(X0[tr, ]); sdv <- apply(X0[tr, ], 2, sd)
    Xs <- sweep(sweep(X0, 2, mu, "-"), 2, sdv, "/")
    beta <- make_beta(ncol(X0), width)
    sig  <- Xs %*% beta
    sigma <- sqrt(var(as.vector(sig[tr])) / SS_SNR)
    y <- as.vector(sig + rnorm(nrow(X0), sd = sigma))
    Xtr <- Xs[tr, ]; ytr <- y[tr] - mean(y[tr]); Xte <- Xs[-tr, ]
    fid <- make_foldid(SS_NTR, 5)
    t0 <- proc.time()[3]
    rows <- lapply(SS_METHODS, function(m) {
      ft <- fit_emp_method(m, Xtr, ytr, fid, ctx)
      data.frame(width = width_name, rep = r, method = m,
                 L2 = sqrt(sum((ft$beta - beta)^2)),
                 PE = mean((Xte %*% (ft$beta - beta))^2) / sigma^2,
                 n_selected = sum(abs(ft$beta) > 1e-4),
                 n_active = sum(abs(beta) > 0.05),
                 lambda2 = if (is.null(ft$lambda2)) NA else ft$lambda2,
                 converged = if (is.null(ft$converged)) NA else as.numeric(ft$converged),
                 seconds = ft$seconds)
    })
    saveRDS(do.call(rbind, rows), f)
    cat(sprintf("[%s] %s rep %d done in %.0fs\n", format(Sys.time(), "%H:%M"),
                width_name, r, proc.time()[3] - t0))
  }
}

if (sys.nframe() == 0) for (w in commandArgs(trailingOnly = TRUE)) run_ss(w)
