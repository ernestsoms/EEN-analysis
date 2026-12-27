# design_collinearity.R - effective dimension of each design, to compare the
# collinearity of the real spectra with the simulation's AR(1) design.
# Reported per data set (standardised columns, all rows; spectra thinned as in
# the empirical study): number of principal components needed for 99% and
# 99.9% of the variance, and the log10 ratio of the 1st to the 20th
# singular value.
source("source_core.R"); suppressWarnings(source_core())
eff <- function(X, name) {
  X <- scale(X); d <- svd(X, nu = 0, nv = 0)$d; v <- cumsum(d^2) / sum(d^2)
  data.frame(design = name, n = nrow(X), p = ncol(X),
             pc99 = which(v >= 0.99)[1], pc999 = which(v >= 0.999)[1],
             log10_sv1_sv20 = log10(d[1] / d[20]))
}
out <- list()
for (s in c("tecator_fat", "gasoline_octane", "corn_moisture", "cookie_fat", "weather_logprec")) {
  d <- readRDS(file.path("../data", paste0(s, ".rds")))
  X <- if (ncol(d$X) == 700) d$X[, seq(1, 700, 2)] else d$X
  out[[s]] <- eff(X, sub("_.*", "", s))
}
set.seed(2027)
for (k in 1:3) {     # simulation design: AR(1), rho = 0.7, n = 150, p = 500
  Z <- matrix(rnorm(150 * 500), 150); X <- Z
  for (j in 2:500) X[, j] <- 0.7 * X[, j - 1] + sqrt(1 - 0.49) * Z[, j]
  out[[paste0("ar", k)]] <- eff(X, paste0("AR(1) rho=0.7, draw ", k))
}
res <- do.call(rbind, out); rownames(res) <- NULL
write.csv(res, "../outputs/empirical/design_collinearity.csv", row.names = FALSE)
print(res, digits = 3)
