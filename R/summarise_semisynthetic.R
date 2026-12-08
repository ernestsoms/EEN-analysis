# summarise_semisynthetic.R - summaries and paired tests for the
# semi-synthetic study (same inference as the simulation: paired t-test on
# log error ratios vs EEN-D2, Holm within width x metric).
suppressPackageStartupMessages(library(dplyr))
base <- "../outputs/semisynthetic"
f <- list.files(base, "^rep_\\d+\\.rds$", recursive = TRUE, full.names = TRUE)
res <- do.call(rbind, lapply(f, readRDS))
write.csv(res, file.path(base, "semisynthetic_all_reps.csv"), row.names = FALSE)
summ <- res %>% group_by(width, method) %>%
  summarise(reps = n(), L2_mean = mean(L2), L2_sd = sd(L2), PE_mean = mean(PE),
            PE_sd = sd(PE), n_selected = mean(n_selected), n_active = mean(n_active),
            lambda2_zero = mean(lambda2 == 0, na.rm = TRUE),
            converged = mean(converged, na.rm = TRUE), .groups = "drop")
write.csv(summ, file.path(base, "semisynthetic_summary.csv"), row.names = FALSE)
tests <- do.call(rbind, lapply(unique(res$width), function(w) {
  do.call(rbind, lapply(c("L2", "PE"), function(metric) {
    d <- res[res$width == w, ]
    b <- d[d$method == "EEN-D2", c("rep", metric)]; names(b)[2] <- "base"
    out <- do.call(rbind, lapply(setdiff(unique(d$method), "EEN-D2"), function(m) {
      o <- d[d$method == m, c("rep", metric)]; names(o)[2] <- "oth"
      pr <- merge(b, o, by = "rep"); x <- log(pr$oth) - log(pr$base)
      tt <- t.test(x)
      data.frame(width = w, metric = metric, method = m, n = nrow(pr),
                 ratio = exp(mean(x)), lower = exp(tt$conf.int[1]),
                 upper = exp(tt$conf.int[2]), p = tt$p.value)
    }))
    out$p_holm <- p.adjust(out$p, "holm"); out
  }))
}))
write.csv(tests, file.path(base, "semisynthetic_tests.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3); print(tests, digits = 3)

# size of the true coefficient vector, recomputed from the same seeds
source("source_core.R"); suppressWarnings(source_core())
make_beta <- function(p, width) {
  repeat { cen <- sort(runif(2, 60, 290)); if (diff(cen) >= 4 * width) break }
  amp <- c(1, -1) * runif(2, 1, 2); idx <- seq_len(p)
  rowSums(sapply(1:2, function(k) amp[k] * exp(-0.5 * ((idx - cen[k]) / width)^2)))
}
nb <- do.call(rbind, lapply(c(narrow = 2, wide = 6), function(w) {
  sapply(1:15, function(r) { set.seed(3030 + r); sample(80, 60); sqrt(sum(make_beta(350, w)^2)) })
}))
bn <- data.frame(width = c("narrow", "wide"), beta_norm_mean = rowMeans(nb))
write.csv(bn, file.path(base, "semisynthetic_beta_norm.csv"), row.names = FALSE); print(bn)
