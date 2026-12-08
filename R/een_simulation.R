# een_simulation.R - simulation study for EEN-D2 and its ablations.
# Five scenarios x ten methods. Requires een_core.R.
#
# Sensitivity: bump width only, sigma_bump in {2, 3, 5}, 500 reps each.
# Gated by RUN_SENS. Noise sensitivity is deferred to the follow-up paper.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(parallel)
})
source("een_core.R")

ACTIVE_TOL      <- 0.05
DETECT_TOL      <- 1e-4
SIM_L2_GRID     <- c(0, 10^seq(-4, 3, length.out = 10))
SEED_OFFSET     <- 2026

SCENARIOS <- c("smooth_two_bump", "smooth_linear_tent", "piecewise_constant",
               "sparse_nonsmooth", "mixed")

# --- coefficient generators --------------------------------------------------
beta_smooth_two_bump <- function(idx, p, sigma_bump, margin, jitter, bump_gap) {
  separation <- 5 * (sigma_bump / 1.05) + bump_gap
  pad        <- ceiling(separation / 2 + 3 * sigma_bump)
  block_mid  <- p / 2 + runif(1, -jitter, jitter)
  block_mid  <- pmax(margin + pad, pmin(p - margin - pad, block_mid))
  centres <- floor(block_mid + c(-1, 1) * separation / 2) + 0.5
  amps    <- c(+1, -1) * runif(2, 2.0, 3.0)
  beta    <- rep(0, p)
  for (k in 1:2)
    beta <- beta + amps[k] * exp(-0.5 * ((idx - centres[k]) / sigma_bump)^2)
  beta
}

beta_piecewise_constant <- function(idx, p, margin, jitter) {
  beta   <- rep(0, p)
  widths <- c(8L, 12L, 6L)
  gaps   <- c(15L, 20L)
  total  <- sum(widths) + sum(gaps)
  start  <- floor(p / 2 - total / 2 + runif(1, -jitter, jitter))
  start  <- max(margin + 1, min(p - margin - total, start))
  amps   <- sample(c(-2.5, -1.5, 1.5, 2.5), 3)
  cur    <- start
  for (k in 1:3) {
    a <- cur + 1; b <- cur + widths[k]
    if (a >= 1 && b <= p) beta[a:b] <- amps[k]
    cur <- b + gaps[k]
  }
  beta
}

beta_sparse_nonsmooth <- function(idx, p, margin, jitter) {
  beta <- rep(0, p)
  positions <- sample((margin + 1):(p - margin), 10)
  beta[positions] <- sample(c(-1, 1), 10, replace = TRUE) * runif(10, 1.5, 3.0)
  beta
}

beta_smooth_linear_tent <- function(idx, p, margin, jitter) {
  half <- sample(15:25, 1)
  mid  <- sample((margin + half + 1):(p - margin - half), 1)
  amp  <- runif(1, 2, 3)
  amp * pmax(0, 1 - abs(idx - mid) / half)
}

# Fixed sigma for the mixed scenario. 1.05 (the smooth_two_bump value) made
# the bump too narrow for the D2 penalty to have anything to work on; the
# tuner set lambda2 to 0 in every replication. 2.5 gives roughly 15 active
# positions so the scenario is actually a hybrid.
MIXED_SIGMA_BUMP <- 2.5

beta_mixed <- function(idx, p, sigma_bump, margin, jitter) {
  # sigma_bump accepted for signature compatibility, ignored here
  sigma_bump <- MIXED_SIGMA_BUMP
  beta   <- rep(0, p)
  centre <- sample((p %/% 4):(3 * (p %/% 4)), 1)
  beta   <- beta + 2.5 * exp(-0.5 * ((idx - centre) / sigma_bump)^2)
  forbidden  <- max(margin + 1, centre - 15):min(p - margin, centre + 15)
  candidates <- setdiff((margin + 1):(p - margin), forbidden)
  if (length(candidates) < 5) candidates <- setdiff(seq_len(p), forbidden)
  spikes <- sample(candidates, 5)
  beta[spikes] <- sample(c(-1, 1), 5, replace = TRUE) * runif(5, 1.5, 2.5)
  beta
}

# --- data generation ---------------------------------------------------------
ar1_design <- function(n, p, rho) {
  Z <- matrix(rnorm(n * p), n, p)
  X <- Z
  s <- sqrt(1 - rho^2)
  for (j in 2:p) X[, j] <- rho * X[, j - 1] + s * Z[, j]
  X
}

generate_data <- function(scenario, n, p, n_test, sigma_bump, margin, jitter,
                          bump_gap, rho, sigma, seed) {
  scenario <- match.arg(scenario, SCENARIOS)
  set.seed(seed)
  idx <- seq_len(p)
  beta.true <- switch(scenario,
                      smooth_two_bump    = beta_smooth_two_bump(idx, p, sigma_bump, margin, jitter, bump_gap),
                      piecewise_constant = beta_piecewise_constant(idx, p, margin, jitter),
                      sparse_nonsmooth   = beta_sparse_nonsmooth(idx, p, margin, jitter),
                      smooth_linear_tent = beta_smooth_linear_tent(idx, p, margin, jitter),
                      mixed              = beta_mixed(idx, p, sigma_bump, margin, jitter))
  active <- which(abs(beta.true) > ACTIVE_TOL)
  
  X_all <- ar1_design(n + n_test, p, rho)
  tr    <- seq_len(n)
  ctr   <- colMeans(X_all[tr, , drop = FALSE])
  scl   <- apply(X_all[tr, , drop = FALSE], 2, sd)
  X_all <- sweep(sweep(X_all, 2, ctr, "-"), 2, scl, "/")
  X      <- X_all[tr, , drop = FALSE]
  X_test <- X_all[-tr, , drop = FALSE]
  y <- as.vector(X %*% beta.true + rnorm(n, sd = sigma))
  y <- y - mean(y)
  
  signal <- as.vector(X %*% beta.true)
  snr    <- var(signal) / sigma^2
  
  list(X = X, y = y, X_test = X_test, beta.true = beta.true,
       active = active, snr = snr)
}

# --- metrics -----------------------------------------------------------------
compute_metrics <- function(beta_hat, beta_true, X_test, method) {
  if (anyNA(beta_hat)) {
    return(c(L2 = NA_real_, PE = NA_real_, TPR = NA_real_, FDR = NA_real_,
             MCC = NA_real_, n_selected = NA_real_))
  }
  L2 <- sqrt(sum((beta_hat - beta_true)^2))
  PE <- mean((X_test %*% (beta_hat - beta_true))^2)
  
  detected <- abs(beta_hat) > DETECT_TOL
  truth    <- abs(beta_true) > ACTIVE_TOL
  tp <- as.numeric(sum(detected & truth))
  fp <- as.numeric(sum(detected & !truth))
  fn <- as.numeric(sum(!detected & truth))
  tn <- as.numeric(sum(!detected & !truth))
  n_sel <- tp + fp
  
  TPR <- FDR <- MCC <- NA_real_
  if (method %in% SELECTING_METHODS) {
    TPR   <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
    FDR   <- if (n_sel > 0) fp / n_sel else NA_real_
    denom <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    MCC   <- if (denom > 0) (tp * tn - fp * fn) / denom else 0
  }
  c(L2 = L2, PE = PE, TPR = TPR, FDR = FDR, MCC = MCC, n_selected = n_sel)
}

# --- config ------------------------------------------------------------------
make_cfg <- function(scenario, n = 150, p = 500, n_test = 500,
                     sigma_bump = 1.05, margin = 20L, jitter = 30L,
                     bump_gap = 0, rho = 0.7, sigma = 1,
                     methods = ALL_METHODS, l2_grid = SIM_L2_GRID) {
  list(scenario = scenario, n = n, p = p, n_test = n_test,
       sigma_bump = sigma_bump, margin = margin, jitter = jitter,
       bump_gap = bump_gap, rho = rho, sigma = sigma,
       methods = methods, l2_grid = l2_grid,
       tuning = list(EEN_N_L1, EEN_L1_RATIO, EEN_MAXIT_CV, EEN_MAXIT_FINAL,
                     GLASSO_N_LAMBDA, INNER_NFOLDS, ENET_ALPHAS, RIDGE_GRID,
                     ACTIVE_TOL, DETECT_TOL, GLASSO_MAXSTEPS,
                     GAMMA, EPS_WEIGHT, CD_TOL, KKT_TOL, POLISH_MAX,
                     INTERP_TOL, SFL_N_L1, SFL_L1_RATIO, SFL_RHO, SFL_TOL,
                     code_version("een_simulation.R")))
}

run_replication <- function(seed, cfg) {
  d <- generate_data(cfg$scenario, cfg$n, cfg$p, cfg$n_test, cfg$sigma_bump,
                     cfg$margin, cfg$jitter, cfg$bump_gap, cfg$rho, cfg$sigma,
                     seed)
  ctx    <- make_ctx(cfg$p, cfg$l2_grid)
  foldid <- make_foldid(cfg$n, INNER_NFOLDS)
  
  rows <- lapply(cfg$methods, function(m) {
    fit <- fit_method(m, d$X, d$y, foldid, ctx)
    mt  <- compute_metrics(fit$beta, d$beta.true, d$X_test, m)
    tv  <- total_variation(fit$beta, ctx$D1_dense)
    cbind(data.frame(Method = m, t(mt), tv = tv, stringsAsFactors = FALSE),
          fit_diag(fit))
  })
  out <- do.call(rbind, rows)
  out$n_active <- length(d$active)
  out$snr      <- d$snr
  out$scenario <- cfg$scenario
  out
}

run_one_rep <- function(rep_id, cfg) {
  rr <- tryCatch(run_replication(SEED_OFFSET + rep_id, cfg), error = function(e) {
    message("replication ", rep_id, " failed: ", conditionMessage(e)); NULL
  })
  if (!is.null(rr)) rr$Replication <- rep_id
  rr
}

# --- checkpointing -----------------------------------------------------------
checkpoint_dir <- "./checkpoints"
if (!dir.exists(checkpoint_dir)) dir.create(checkpoint_dir, recursive = TRUE)

run_simulation <- function(cfg, n_replications = 500, use_parallel = TRUE,
                           n_cores = NULL, checkpoint = TRUE,
                           chunk_size = 20, verbose = TRUE) {
  cp_file <- file.path(checkpoint_dir,
                       sprintf("sim_%s_%s.rds", cfg$scenario, config_hash(cfg)))
  results <- NULL; completed <- integer(0)
  if (checkpoint && file.exists(cp_file)) {
    cp <- readRDS(cp_file)
    results <- cp$results; completed <- cp$completed_reps
    if (verbose) cat("  checkpoint loaded:", length(completed), "reps\n")
  }
  need <- setdiff(seq_len(n_replications), completed)
  
  cl <- NULL
  if (length(need) > 0 && use_parallel && length(need) > 1) {
    if (is.null(n_cores)) n_cores <- max(1, detectCores() - 1)
    cl <- makeCluster(n_cores)
    on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
    export_globals(cl)
  }
  
  chunks <- if (length(need)) split(need, ceiling(seq_along(need) / chunk_size)) else list()
  for (ci in seq_along(chunks)) {
    reps <- chunks[[ci]]
    if (verbose) cat("  chunk", ci, "/", length(chunks),
                     ": reps", min(reps), "-", max(reps), "\n")
    out <- if (!is.null(cl)) parLapplyLB(cl, reps, run_one_rep, cfg = cfg)
    else lapply(reps, run_one_rep, cfg = cfg)
    new <- do.call(rbind, out)
    if (is.null(new)) next
    results   <- rbind(results, new)
    completed <- c(completed, unique(new$Replication))
    if (checkpoint) saveRDS(list(results = results, completed_reps = completed),
                            cp_file)
  }
  
  results <- results[results$Replication %in% seq_len(n_replications), ]
  stopifnot(!anyDuplicated(results[c("Method", "Replication")]))
  if (length(setdiff(seq_len(n_replications), unique(results$Replication))))
    warning("Some replications failed entirely; rerun to retry them.")
  rownames(results) <- NULL
  results
}

# --- summaries ---------------------------------------------------------------
summarize_results <- function(results) {
  results %>%
    group_by(Method) %>%
    summarise(
      n_reps        = n(),
      n_failed      = sum(Failed),
      L2_mean       = mean_or_na(L2),  L2_sd  = sd_or_na(L2),
      L2_median     = median(L2, na.rm = TRUE),
      PE_mean       = mean_or_na(PE),  PE_sd  = sd_or_na(PE),
      PE_median     = median(PE, na.rm = TRUE),
      TPR_mean      = mean_or_na(TPR), TPR_sd = sd_or_na(TPR),
      FDR_mean      = mean_or_na(FDR), FDR_sd = sd_or_na(FDR),
      MCC_mean      = mean_or_na(MCC), MCC_sd = sd_or_na(MCC),
      n_selected    = mean_or_na(n_selected),
      tv_mean       = mean_or_na(tv),
      empty_model   = if (Method[1] %in% SELECTING_METHODS)
        mean(n_selected == 0, na.rm = TRUE) else NA_real_,
      at_boundary   = mean_or_na(at_boundary),
      l1_edge_mean  = mean_or_na(l1_edge),
      l2_edge_mean  = mean_or_na(l2_edge),
      path_truncated = mean_or_na(path_truncated),
      nonconv_frac  = mean_or_na(nonconv_frac),
      n_rho_changes = mean_or_na(n_rho_changes),
      final_rho     = mean_or_na(final_rho),
      interp_frac   = mean_or_na(interp_frac),
      final_nonconv = mean_or_na(1 - final_converged),
      n_active_mean = mean_or_na(n_active),
      snr_mean      = mean_or_na(snr),
      .groups = "drop"
    ) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))
}

# --- significance ------------------------------------------------------------
# log transform for positive multiplicative metrics (L2, PE), identity for
# bounded metrics (TPR, FDR, MCC). Degenerate cases (all differences equal)
# reported as the constant value with NA for the inferential columns.
test_significance <- function(results, metric, baseline = "EEN-D2",
                              transform = c("log", "identity")) {
  transform <- match.arg(transform)
  base <- results[results$Method == baseline, c("Replication", metric)]
  names(base)[2] <- "base"
  out <- do.call(rbind, lapply(setdiff(unique(results$Method), baseline), function(m) {
    oth <- results[results$Method == m, c("Replication", metric)]
    names(oth)[2] <- "oth"
    pr <- merge(base, oth, by = "Replication")
    n_before <- nrow(pr)
    if (transform == "log") {
      pr <- pr[complete.cases(pr) & pr$base > 0 & pr$oth > 0, ]
    } else {
      pr <- pr[complete.cases(pr), ]
    }
    if (nrow(pr) < 3) return(NULL)
    
    if (transform == "log") {
      x    <- log(pr$oth) - log(pr$base)
      degenerate <- all(x == x[1])
      if (degenerate) {
        est  <- exp(x[1]); ci <- c(NA_real_, NA_real_); p_t <- NA_real_
      } else {
        tt   <- t.test(x)
        est  <- exp(unname(tt$estimate)); ci <- exp(tt$conf.int); p_t <- tt$p.value
      }
      scale_label <- "ratio"
    } else {
      x    <- pr$oth - pr$base
      degenerate <- all(x == x[1])
      if (degenerate) {
        est  <- x[1]; ci <- c(NA_real_, NA_real_); p_t <- NA_real_
      } else {
        tt   <- t.test(x)
        est  <- unname(tt$estimate); ci <- tt$conf.int; p_t <- tt$p.value
      }
      scale_label <- "diff"
    }
    wt <- if (degenerate) NA_real_
    else tryCatch(wilcox.test(x, mu = 0, exact = FALSE)$p.value,
                  error = function(e) NA_real_)
    data.frame(Metric = metric, Comparison = paste(m, "vs", baseline),
               n_pairs = nrow(pr), n_dropped = n_before - nrow(pr),
               Scale = scale_label,
               Estimate = est,
               CI_lower = ci[1], CI_upper = ci[2],
               P_t = p_t, P_wilcoxon = wt,
               Degenerate = degenerate,
               stringsAsFactors = FALSE)
  }))
  out
}

# Holm per metric. Degenerate rows excluded from the adjustment.
test_scenario <- function(res, baseline = "EEN-D2") {
  spec <- list(
    L2  = "log",
    PE  = "log",
    TPR = "identity",
    FDR = "identity",
    MCC = "identity"
  )
  parts <- lapply(names(spec), function(m) {
    test_significance(res, m, baseline = baseline, transform = spec[[m]])
  })
  out <- do.call(rbind, parts)
  if (is.null(out) || nrow(out) == 0) return(out)
  
  higher_is_better <- c("TPR", "MCC")
  out <- out %>%
    group_by(Metric) %>%
    mutate(P_t_holm        = ifelse(Degenerate, NA_real_,
                                    p.adjust(P_t, "holm")),
           P_wilcoxon_holm = ifelse(Degenerate, NA_real_,
                                    p.adjust(P_wilcoxon, "holm"))) %>%
    ungroup() %>%
    mutate(
      comp_bigger   = ifelse(Scale == "ratio", Estimate > 1, Estimate > 0),
      higher_better = Metric %in% higher_is_better,
      EEN_favoured  = ifelse(higher_better, !comp_bigger, comp_bigger),
      Comp_favoured = ifelse(higher_better, comp_bigger, !comp_bigger),
      EEN_better_sig = !Degenerate & EEN_favoured  & P_t_holm < 0.05,
      EEN_worse_sig  = !Degenerate & Comp_favoured & P_t_holm < 0.05
    )
  out
}

# --- plots -------------------------------------------------------------------
plot_metric_comparison <- function(results, metric, label,
                                   direction = c("lower", "higher"),
                                   hline = NULL) {
  direction <- match.arg(direction)
  df <- results[!is.na(results[[metric]]), ]
  if (nrow(df) == 0) return(NULL)
  summ <- df %>%
    group_by(Method) %>%
    summarise(mean_val = mean(.data[[metric]]),
              sd_val   = sd(.data[[metric]]), .groups = "drop") %>%
    mutate(ymin = mean_val - sd_val, ymax = mean_val + sd_val)
  ord <- if (direction == "lower") order(summ$mean_val) else order(-summ$mean_val)
  summ$Method <- factor(summ$Method, levels = summ$Method[ord])
  df$Method   <- factor(df$Method, levels = levels(summ$Method))
  
  p <- ggplot(df, aes(x = Method, y = .data[[metric]], fill = Method)) +
    geom_violin(alpha = 0.5, trim = TRUE, colour = NA)
  if (!is.null(hline)) {
    p <- p + geom_hline(yintercept = hline, linetype = "dashed",
                        colour = "red", alpha = 0.5)
  }
  p +
    geom_pointrange(data = summ,
                    aes(x = Method, y = mean_val, ymin = ymin, ymax = ymax),
                    inherit.aes = FALSE, colour = "black") +
    geom_text(data = summ, aes(x = Method, y = ymax, label = round(mean_val, 3)),
              inherit.aes = FALSE, vjust = -0.8, size = 3) +
    theme_minimal(base_size = 11) +
    labs(x = NULL, y = paste0(label, " (mean \u00b1 1 SD)")) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1)) +
    scale_fill_manual(values = METHOD_COLORS)
}

plot_tradeoff <- function(results) {
  df <- results[results$Method %in% SELECTING_METHODS &
                  !is.na(results$FDR) & !is.na(results$L2), ]
  if (nrow(df) == 0) return(NULL)
  mm <- aggregate(cbind(L2, FDR) ~ Method, data = df, FUN = mean)
  ggplot(mm, aes(x = FDR, y = L2, colour = Method, label = Method)) +
    geom_point(size = 4) +
    geom_text(vjust = -1, hjust = 0.5, size = 3.5) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 11) +
    labs(x = "Mean FDR (selecting methods only)", y = "Mean L2 error") +
    scale_colour_manual(values = METHOD_COLORS) +
    theme(legend.position = "none",
          plot.margin = margin(t = 20, r = 10, b = 10, l = 10))
}

plot_l2_vs_tv <- function(results) {
  keep <- c("EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO",
            "Trend Filtering", "Fused LASSO", "Adaptive LASSO",
            "Sparse Fused LASSO")
  df <- results[results$Method %in% keep & !is.na(results$tv) & !is.na(results$L2), ]
  if (nrow(df) == 0) return(NULL)
  mm <- aggregate(cbind(L2, tv) ~ Method, data = df, FUN = mean)
  ggplot(mm, aes(x = tv, y = L2, colour = Method, label = Method)) +
    geom_point(size = 4) +
    geom_text(vjust = -1, hjust = 0.5, size = 3.5) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 11) +
    labs(x = "Mean total variation  || D1 beta ||_1", y = "Mean L2 error") +
    scale_colour_manual(values = METHOD_COLORS) +
    theme(legend.position = "none",
          plot.margin = margin(t = 20, r = 10, b = 10, l = 10))
}

plot_coefficients <- function(cfg, label, rep_id = 1) {
  d <- generate_data(cfg$scenario, cfg$n, cfg$p, cfg$n_test, cfg$sigma_bump,
                     cfg$margin, cfg$jitter, cfg$bump_gap, cfg$rho, cfg$sigma,
                     SEED_OFFSET + rep_id)
  ctx    <- make_ctx(cfg$p, cfg$l2_grid)
  foldid <- make_foldid(cfg$n, INNER_NFOLDS)
  fits <- setNames(lapply(cfg$methods, function(m)
    fit_method(m, d$X, d$y, foldid, ctx)), cfg$methods)
  est <- do.call(rbind, lapply(cfg$methods, function(m) {
    data.frame(j = seq_len(cfg$p), beta = fits[[m]]$beta, Method = m,
               stringsAsFactors = FALSE)
  }))
  win <- range(d$active) + c(-15, 15)
  win <- c(max(1, win[1]), min(cfg$p, win[2]))
  est <- est[!is.na(est$beta) & est$j >= win[1] & est$j <= win[2], ]
  est$Method <- factor(est$Method, levels = cfg$methods)
  tru <- data.frame(j = seq_len(cfg$p), beta = d$beta.true)
  tru <- tru[tru$j >= win[1] & tru$j <= win[2], ]
  
  ggplot(est, aes(x = j, y = beta, colour = Method)) +
    geom_line(data = tru, aes(x = j, y = beta), inherit.aes = FALSE,
              colour = "black", linetype = "dashed", linewidth = 0.5) +
    geom_line(linewidth = 0.5) +
    facet_wrap(~Method, ncol = 2) +
    theme_bw(base_size = 11) +
    labs(x = "Coefficient index j", y = expression(hat(beta)[j])) +
    theme(legend.position = "none") +
    scale_colour_manual(values = METHOD_COLORS)
}

save_results <- function(df, filename, dir = "simulation_results") {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  path <- file.path(dir, filename)
  write.csv(df, path, row.names = FALSE)
  cat("Saved:", path, "\n")
}

analyse_scenario <- function(cfg, label, n_reps, make_plots = TRUE, ...) {
  res <- run_simulation(cfg, n_replications = n_reps, ...)
  sm  <- summarize_results(res); sm$Scenario <- label
  
  sig <- test_scenario(res)
  if (!is.null(sig)) sig$Scenario <- label
  
  save_results(res, paste0("scenario_", label, "_results.csv"))
  save_results(sm,  paste0("scenario_", label, "_summary.csv"))
  if (!is.null(sig))
    save_results(as.data.frame(sig), paste0("scenario_", label, "_significance.csv"))
  
  if (make_plots) {
    plots <- list(
      l2    = plot_metric_comparison(res, "L2",  "L2 error", "lower"),
      pe    = plot_metric_comparison(res, "PE",  "Prediction error", "lower"),
      fdr   = plot_metric_comparison(res, "FDR", "FDR", "lower", hline = 0.5),
      tpr   = plot_metric_comparison(res, "TPR", "TPR", "higher"),
      mcc   = plot_metric_comparison(res, "MCC", "MCC", "higher"),
      trade = plot_tradeoff(res),
      l2tv  = plot_l2_vs_tv(res))
    for (nm in names(plots)) {
      if (is.null(plots[[nm]])) next
      ggsave(paste0("simulation_results/scenario_", label, "_", nm, ".pdf"),
             plots[[nm]], width = 8, height = 5)
    }
    tryCatch(
      ggsave(paste0("simulation_results/scenario_", label, "_coefficients.pdf"),
             plot_coefficients(cfg, label),
             width = 10, height = 12),
      error = function(e)
        warning("coefficient plot failed for ", label, ": ", conditionMessage(e)))
  }
  cat("\n", label, " summary:\n", sep = ""); print(as.data.frame(sm))
  if (!is.null(sig)) {
    cat("\n", label, " significance:\n", sep = "")
    print(as.data.frame(sig)[, c("Metric", "Comparison", "n_pairs",
                                 "Estimate", "CI_lower", "CI_upper",
                                 "P_t_holm", "Degenerate",
                                 "EEN_better_sig", "EEN_worse_sig")])
  }
  list(summary = sm, sig = sig)
}

# --- main --------------------------------------------------------------------
N_REPS          <- 500
SIGMA_BUMP      <- 1.05
RUN_SENS        <- TRUE
SENS_SIGMAS     <- c(2, 3, 5)
N_REPS_SENS     <- 500
N_CORES         <- max(1, detectCores() - 1)
VALIDATE_SOLVER <- TRUE

if (sys.nframe() == 0) {
  cat("Detected", detectCores(), "cores; using", N_CORES, "\n")
  cat("code_version =", code_version("een_simulation.R"), "\n")
  if (VALIDATE_SOLVER) {
    validate_een_solver()
    validate_sfl_solver()
  }
  if (!dir.exists("simulation_results")) dir.create("simulation_results")
  writeLines(capture.output(sessionInfo()), "simulation_results/sessionInfo.txt")
  
  all_sum <- list(); all_sig <- list()
  
  for (sc in SCENARIOS) {
    cat("\n==================================================\n")
    cat("Scenario:", sc, "\n")
    cat("==================================================\n")
    cfg <- make_cfg(sc, sigma_bump = SIGMA_BUMP)
    out <- analyse_scenario(cfg, sc, N_REPS, n_cores = N_CORES)
    all_sum[[sc]] <- out$summary; all_sig[[sc]] <- out$sig
  }
  
  if (RUN_SENS) {
    for (s in SENS_SIGMAS) {
      lab <- paste0("smooth_two_bump_sigma", s)
      cat("\nSensitivity (bump width):", lab, "\n")
      cfg <- make_cfg("smooth_two_bump", sigma_bump = s)
      out <- analyse_scenario(cfg, lab, N_REPS_SENS, make_plots = FALSE,
                              n_cores = N_CORES)
      all_sum[[lab]] <- out$summary; all_sig[[lab]] <- out$sig
    }
  }
  
  summ_df <- do.call(rbind, all_sum)
  sig_df  <- do.call(rbind, all_sig)
  
  if (!is.null(sig_df)) {
    sig_df <- sig_df %>%
      mutate(Comparison = as.character(Comparison),
             Metric     = as.character(Metric))
  }
  
  save_results(summ_df, "all_scenarios_summary.csv")
  if (!is.null(sig_df))
    save_results(as.data.frame(sig_df), "all_scenarios_significance.csv")
  cat("\nSimulation complete. code_version =",
      code_version("een_simulation.R"), "\n")
}