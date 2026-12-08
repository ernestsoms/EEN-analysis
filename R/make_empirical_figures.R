# make_empirical_figures.R - coefficient profiles from the full-data fits and
# relative-RMSE dot plot for the real-data study.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
base <- "../outputs/empirical"; fig <- "../outputs/figures"
cf <- read.csv(file.path(base, "empirical_full_fit_coefficients.csv"), stringsAsFactors = FALSE)
lab <- c(tecator_fat = "Tecator fat", tecator_water = "Tecator water",
         tecator_protein = "Tecator protein", gasoline_octane = "Gasoline octane",
         corn_moisture = "Corn moisture", cookie_fat = "Cookie fat",
         weather_logprec = "Weather (log precipitation)")
pal <- c("EEN-D2" = "#0072B2", "EN-D2" = "#009E73", "LASSO" = "#D55E00",
         "Trend Filtering" = "#CC79A7")
d <- cf %>% filter(method %in% names(pal), dataset %in% names(lab)) %>%
  mutate(dataset = factor(lab[dataset], levels = lab),
         method = factor(method, levels = names(pal)))
p <- ggplot(d, aes(grid, beta_std, colour = method, linetype = method)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.45) +
  facet_wrap(~dataset, scales = "free", ncol = 2) +
  scale_colour_manual(values = pal) +
  scale_linetype_manual(values = c("solid", "dashed", "solid", "dotted")) +
  labs(x = "Wavelength (nm) or day", y = "Coefficient (standardised predictors)",
       colour = NULL, linetype = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA))
ggsave(file.path(fig, "fig_empirical_coefficients.pdf"), p, width = 7, height = 8)

es <- read.csv(file.path(base, "empirical_summary.csv"), stringsAsFactors = FALSE)
es$dataset <- factor(lab[es$dataset], levels = rev(lab))
ord <- c("EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO", "Adaptive LASSO", "LASSO",
         "Elastic Net", "Sparse Fused LASSO", "Trend Filtering", "PLS")
es$method <- factor(es$method, levels = ord)
p2 <- ggplot(es %>% filter(method != "EEN-D2"), aes(rel_to_een, dataset)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_point(colour = "#0072B2", size = 1.6) +
  facet_wrap(~method, ncol = 3) + scale_x_log10() +
  labs(x = "Cross-validated RMSE relative to EEN-D2 (log scale; < 1 favours the method)", y = NULL) +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(),
                                  strip.background = element_rect(fill = "grey95", colour = NA))
ggsave(file.path(fig, "fig_empirical_relrmse.pdf"), p2, width = 7, height = 6)
cat("empirical figures written\n")
