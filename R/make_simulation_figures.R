# make_simulation_figures.R - manuscript figures and tables built from the
# summary and significance tables printed by the final simulation run
# (parsed into CSV by parse_simulation_log.py).
# Usage: Rscript make_simulation_figures.R  (run from R/)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
inp <- "../outputs/simulation_tables"
fig <- "../outputs/figures"; dir.create(fig, showWarnings = FALSE, recursive = TRUE)
sm  <- read.csv(file.path(inp, "parsed_summary.csv"), stringsAsFactors = FALSE)
sg  <- read.csv(file.path(inp, "parsed_significance.csv"), stringsAsFactors = FALSE)

# Okabe-Ito subset, validated for CVD separation; shapes give a second cue.
pal <- c("EEN-D2" = "#0072B2", "EEN-D1" = "#56B4E9", "EN-D2" = "#009E73",
         "Smooth-LASSO" = "#E69F00", "Adaptive LASSO" = "#D55E00",
         "Trend Filtering" = "#CC79A7")
shp <- c("EEN-D2" = 16, "EEN-D1" = 1, "EN-D2" = 17, "Smooth-LASSO" = 2,
         "Adaptive LASSO" = 15, "Trend Filtering" = 4)
theme_paper <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey95", colour = NA))

# ---- Figure: bump-width sensitivity ----------------------------------------
sig_of <- function(cfg) ifelse(cfg == "smooth_two_bump", 1.05,
                               as.numeric(sub(".*sigma", "", cfg)))
bw <- sm %>% filter(grepl("^smooth_two_bump", Config), Method %in% names(pal)) %>%
  mutate(sigma = sig_of(Config))
long <- rbind(data.frame(bw[, c("Method", "sigma")], metric = "L2 error", value = bw$L2_mean),
              data.frame(bw[, c("Method", "sigma")], metric = "Prediction error", value = bw$PE_mean))
long$Method <- factor(long$Method, levels = names(pal))
lty <- c("EEN-D2" = "solid", "EEN-D1" = "dashed", "EN-D2" = "dotdash",
         "Smooth-LASSO" = "dotted", "Adaptive LASSO" = "longdash", "Trend Filtering" = "twodash")
p1 <- ggplot(long, aes(sigma, value, colour = Method, shape = Method, linetype = Method, group = Method)) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  facet_wrap(~metric, scales = "free_y") +
  scale_y_log10() + scale_x_continuous(breaks = c(1.05, 2, 3, 5), labels = c("1.05", "2", "3", "5")) +
  scale_colour_manual(values = pal) + scale_shape_manual(values = shp) +
  scale_linetype_manual(values = lty) +
  labs(x = expression(paste("Bump width ", sigma[b])), y = "Mean over 500 replications (log scale)",
       colour = NULL, shape = NULL, linetype = NULL) + theme_paper
ggsave(file.path(fig, "fig_bump_width.pdf"), p1, width = 7, height = 3.6)

# ---- Figure: factorial main effects ----------------------------------------
cfg_lab <- c(smooth_two_bump = "two-bump (1.05)", smooth_two_bump_sigma2 = "two-bump (2)",
             smooth_two_bump_sigma3 = "two-bump (3)", smooth_two_bump_sigma5 = "two-bump (5)",
             smooth_linear_tent = "tent", piecewise_constant = "piecewise", sparse_nonsmooth = "sparse",
             mixed = "mixed")
fx <- sg %>% filter(Metric %in% c("L2", "PE"),
                    Comparison %in% c("EN-D2 vs EEN-D2", "EEN-D1 vs EEN-D2")) %>%
  mutate(effect = ifelse(Comparison == "EN-D2 vs EEN-D2",
                         "Adaptive weights (EN-D2 / EEN-D2)", "D2 penalty (EEN-D1 / EEN-D2)"),
         config = factor(cfg_lab[Config], levels = rev(cfg_lab)))
p2 <- ggplot(fx, aes(Estimate, config, xmin = CI_lower, xmax = CI_upper)) +
  geom_vline(xintercept = 1, colour = "grey50", linetype = "dashed") +
  geom_pointrange(size = 0.25, colour = "#0072B2") +
  facet_grid(Metric ~ effect) + scale_x_log10() +
  labs(x = "Geometric-mean error ratio with 95% CI (>1: component helps EEN-D2)", y = NULL) +
  theme_paper
ggsave(file.path(fig, "fig_factorial_effects.pdf"), p2, width = 7, height = 5)

# ---- journal figure files (EPS and 300-dpi TIFF; legible in greyscale) ------
for (ext in c("eps", "tiff")) {
  args <- if (ext == "tiff") list(dpi = 300, compression = "lzw") else list(device = "eps")
  do.call(ggsave, c(list(file.path(fig, paste0("fig1_factorial_effects.", ext)), p2,
                         width = 7, height = 5), args))
  do.call(ggsave, c(list(file.path(fig, paste0("fig2_bump_width.", ext)), p1,
                         width = 7, height = 3.6), args))
}

# ---- Table CSVs used in the manuscript --------------------------------------
write.csv(sm, file.path(inp, "table_all_summaries.csv"), row.names = FALSE)
fact <- sg %>% filter(Metric %in% c("L2", "PE")) %>%
  group_by(Config, Metric) %>%
  summarise(w_at_D2 = log(Estimate[Comparison == "EN-D2 vs EEN-D2"]),
            D2_at_adaptive = log(Estimate[Comparison == "EEN-D1 vs EEN-D2"]),
            neither = log(Estimate[Comparison == "Smooth-LASSO vs EEN-D2"]),
            .groups = "drop") %>%
  mutate(w_at_D1 = neither - D2_at_adaptive, D2_at_uniform = neither - w_at_D2,
         interaction = neither - w_at_D2 - D2_at_adaptive)
write.csv(fact, file.path(inp, "table_factorial_log_effects.csv"), row.names = FALSE)
cat("figures and tables written\n")
