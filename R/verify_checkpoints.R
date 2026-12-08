# verify_checkpoints.R - check that stored simulation results were produced
# by the current code.
#
# Why this is needed: the final run (code_version 218255-94308a) loaded
# complete checkpoints for the five main scenarios and sigma_b = 2, and
# partial checkpoints (180 and 100 replications) for sigma_b = 3 and 5.
# rename_checkpoints.R renames older checkpoint files to the current hash
# whenever een_core.R is unchanged, so rows produced by an earlier version of
# een_simulation.R could have been carried into the reported results. Every
# replication is deterministic (seed = 2026 + r, folds drawn after the data),
# so re-running a replication with the current code must reproduce its row.
#
# Run from the project directory that contains een_core.R, een_simulation.R
# and simulation_results/. Takes roughly (n_check x configurations) single
# replications; with the defaults about 40 replications.
#
# Usage: Rscript verify_checkpoints.R [n_check_per_config]

source("een_simulation.R")          # main block is skipped when sourced
args    <- commandArgs(trailingOnly = TRUE)
n_check <- if (length(args)) as.integer(args[1]) else 5
set.seed(99)

configs <- c(lapply(SCENARIOS, function(sc)
                list(label = sc, cfg = make_cfg(sc, sigma_bump = SIGMA_BUMP))),
             lapply(SENS_SIGMAS, function(s)
                list(label = paste0("smooth_two_bump_sigma", s),
                     cfg = make_cfg("smooth_two_bump", sigma_bump = s))))

out <- list()
for (cf in configs) {
  f <- file.path("simulation_results", paste0("scenario_", cf$label, "_results.csv"))
  if (!file.exists(f)) { message("missing ", f); next }
  stored <- read.csv(f, stringsAsFactors = FALSE)
  # sample from both early and late replications so that a checkpoint
  # boundary (180 for sigma 3, 100 for sigma 5) is always straddled
  reps <- sort(unique(c(sample(1:100, ceiling(n_check / 2)),
                        sample(181:500, floor(n_check / 2)))))
  for (r in reps) {
    new <- run_replication(SEED_OFFSET + r, cf$cfg)
    old <- stored[stored$Replication == r, ]
    m <- merge(old[, c("Method", "L2", "PE", "n_selected")],
               new[, c("Method", "L2", "PE", "n_selected")],
               by = "Method", suffixes = c("_stored", "_rerun"))
    m$config <- cf$label; m$rep <- r
    m$max_rel_diff <- pmax(abs(m$L2_stored - m$L2_rerun) / m$L2_rerun,
                           abs(m$PE_stored - m$PE_rerun) / m$PE_rerun)
    out[[length(out) + 1]] <- m
    cat(sprintf("%-26s rep %3d  max rel. diff %.2e\n", cf$label, r, max(m$max_rel_diff)))
  }
}
res <- do.call(rbind, out)
write.csv(res, "simulation_results/checkpoint_verification.csv", row.names = FALSE)
bad <- res[res$max_rel_diff > 1e-6, ]
if (nrow(bad)) {
  cat("\nMISMATCHES (stored rows not reproduced by current code):\n")
  print(bad[, c("config", "rep", "Method", "L2_stored", "L2_rerun", "max_rel_diff")])
} else cat("\nAll checked replications reproduced to 1e-6 relative accuracy.\n")
