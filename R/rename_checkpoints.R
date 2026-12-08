# rename_checkpoints.R
# Renames old checkpoints to match the current code_version hash.
# Use only when een_core.R is unchanged; verify by comparing the first
# code_version component before running.

source("een_core.R")
source("een_simulation.R")   # main block skipped: sys.nframe() > 0 when sourced

dry_run <- TRUE               # default changed to TRUE (was FALSE, contradicting
                              # this comment); set FALSE to apply

# ---- 1. Target filenames from the current code ------------------------------
targets <- list()
for (sc in SCENARIOS) {
  cfg <- make_cfg(sc, sigma_bump = SIGMA_BUMP)
  targets[[length(targets) + 1]] <- list(
    scenario   = sc,
    sigma_bump = SIGMA_BUMP,
    n_reps     = N_REPS,
    new_name   = sprintf("sim_%s_%s.rds", sc, config_hash(cfg)))
}
if (RUN_SENS) {
  for (s in SENS_SIGMAS) {
    cfg <- make_cfg("smooth_two_bump", sigma_bump = s)
    targets[[length(targets) + 1]] <- list(
      scenario   = "smooth_two_bump",
      sigma_bump = s,
      n_reps     = N_REPS_SENS,
      new_name   = sprintf("sim_%s_%s.rds", "smooth_two_bump", config_hash(cfg)))
  }
}

cat("\nTargets (new filenames):\n")
for (t in targets)
  cat(sprintf("  %-20s sigma_bump=%-5.2f n_reps=%-4d -> %s\n",
              t$scenario, t$sigma_bump, t$n_reps, t$new_name))

# ---- 2. Reference SNR for replication 1, per sigma_bump ---------------------
cat("\nReference SNR (replication 1):\n")
sigma_grid <- c(SIGMA_BUMP, if (RUN_SENS) SENS_SIGMAS)
ref_snr <- vapply(sigma_grid, function(s) {
  d <- generate_data("smooth_two_bump", 150, 500, 500, s, 20, 30, 0, 0.7, 1,
                     SEED_OFFSET + 1)
  d$snr
}, numeric(1))
names(ref_snr) <- sigma_grid
print(round(ref_snr, 3))

# ---- 3. Classify each existing checkpoint -----------------------------------
old_files <- list.files("checkpoints", "^sim_.*\\.rds$", full.names = TRUE)
cat("\nExisting checkpoints:\n")

plan <- list()
for (f in old_files) {
  cp <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(cp)) {
    cat("  (unreadable):", basename(f), "\n"); next
  }
  scen          <- unique(cp$results$scenario)
  n_reps_actual <- length(unique(cp$completed_reps))
  snr_first     <- cp$results$snr[cp$results$Replication == 1][1]
  
  sigma_match <- if (scen == "smooth_two_bump") {
    as.numeric(names(ref_snr)[which.min(abs(ref_snr - snr_first))])
  } else NA_real_
  
  hit <- which(vapply(targets, function(t)
    t$scenario == scen &&
      (is.na(sigma_match) || abs(t$sigma_bump - sigma_match) < 1e-6),
    logical(1)))
  
  if (length(hit) == 0) {
    cat(sprintf("  %-45s | %-20s | sigma~%.2f | no match\n",
                basename(f), scen, sigma_match))
    next
  }
  t <- targets[[hit[1]]]
  cat(sprintf("  %-45s | %-20s | sigma_bump~%.2f | reps=%d -> %s\n",
              basename(f), scen, sigma_match, n_reps_actual, t$new_name))
  plan[[length(plan) + 1]] <- list(old = f,
                                   new = file.path("checkpoints", t$new_name))
}

# ---- 4. Apply ---------------------------------------------------------------
cat("\n")
if (!dry_run) {
  for (p in plan) {
    if (file.exists(p$new)) {
      cat("  skip (target exists):", basename(p$new), "\n"); next
    }
    ok <- file.rename(p$old, p$new)
    cat(sprintf("  %-7s %s\n", if (ok) "renamed" else "FAILED",
                basename(p$new)))
  }
} else {
  cat("Dry run. Set dry_run <- FALSE to apply.\n")
}