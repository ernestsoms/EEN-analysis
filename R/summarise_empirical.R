# summarise_empirical.R - collect the per-split results written by
# een_empirical.R, compute RMSE summaries, Nadeau-Bengio corrected paired
# tests of every method against EEN-D2 (Holm-adjusted within data set), and
# draw the coefficient-profile figure.
# Usage: Rscript summarise_empirical.R   (run from R/)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
source("source_core.R"); suppressWarnings(source_core())   # nadeau_bengio()

base <- "../outputs/empirical"
sets <- list.dirs(base, recursive = FALSE, full.names = FALSE)
res <- do.call(rbind, lapply(sets, function(s) {
  f <- list.files(file.path(base, s), "^split_\\d+\\.rds$", full.names = TRUE)
  if (length(f)) do.call(rbind, lapply(f, readRDS))
}))
write.csv(res, file.path(base, "empirical_all_splits.csv"), row.names = FALSE)
K <- 5   # outer folds; Nadeau-Bengio correction uses n_test/n_train = 1/(K-1)

summ <- res %>% group_by(dataset, method) %>%
  summarise(n_splits = n(), rmse = sqrt(mean(mse)), rmse_sd_split = sd(sqrt(mse)),
            n_selected = mean(n_selected), lambda2_zero = mean(lambda2 == 0, na.rm = TRUE),
            l1_floor = mean(l1_edge == -1, na.rm = TRUE),
            converged = mean(converged, na.rm = TRUE), failed = sum(is.na(mse)),
            .groups = "drop") %>%
  group_by(dataset) %>% mutate(rank = rank(rmse), rel_to_een = rmse / rmse[method == "EEN-D2"]) %>%
  ungroup()
write.csv(summ, file.path(base, "empirical_summary.csv"), row.names = FALSE)

tests <- res %>% group_by(dataset) %>% group_modify(function(d, key) {
  b <- d %>% filter(method == "EEN-D2") %>% select(split, base = mse)
  out <- lapply(setdiff(unique(d$method), "EEN-D2"), function(m) {
    o <- d %>% filter(method == m) %>% select(split, oth = mse) %>% inner_join(b, by = "split")
    nb <- nadeau_bengio(o$oth - o$base, K)
    data.frame(method = m, mean_diff_mse = nb[["mean"]], lower = nb[["lower"]],
               upper = nb[["upper"]], p = nb[["p"]], J = nb[["J"]],
               wins_een = sum(o$base < o$oth))
  })
  out <- do.call(rbind, out); out$p_holm <- p.adjust(out$p, "holm"); out
}) %>% ungroup()
write.csv(tests, file.path(base, "empirical_tests.csv"), row.names = FALSE)

print(as.data.frame(summ %>% select(dataset, method, rmse, rank, rel_to_een, n_selected,
                                     lambda2_zero, l1_floor, converged)), digits = 4)
print(as.data.frame(tests), digits = 3)

# coefficient profiles from the full-data fits
ff <- list.files(base, "full_fit.rds", recursive = TRUE, full.names = TRUE)
if (length(ff)) {
  cf <- do.call(rbind, lapply(ff, readRDS))
  write.csv(cf, file.path(base, "empirical_full_fit_coefficients.csv"), row.names = FALSE)
}
cat("written:", file.path(base, c("empirical_summary.csv", "empirical_tests.csv")), "\n")
