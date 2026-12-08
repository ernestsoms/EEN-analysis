# prepare_data.R - assemble the real-data sets used in the empirical study.
#
# Sources (all public, redistributed with R packages):
#   corn      : pcv package (Kucheryavskiy), 80 corn samples, 700 NIR channels
#               (1100-2498 nm), SNV-corrected as distributed; response moisture.
#   tecator   : caret package (Borggaard & Thodberg 1992), 215 meat samples,
#               100 channels (850-1050 nm), absorbance; responses fat, water,
#               protein.
#   gasoline  : pls package (Kalivas 1997), 60 samples, 401 channels
#               (900-1700 nm); response octane.
#   cookie    : ppls package (Osborne et al. 1984), 72 dough samples, 700
#               channels (1100-2498 nm); responses fat, sucrose, flour, water.
#   nirsoil   : prospectr package, 825 soil samples, 700 channels
#               (1100-2498 nm); response total nitrogen Nt.
#   weather   : fda package (Ramsay & Silverman 2005), 35 Canadian stations,
#               365 daily mean temperatures; response log10 annual
#               precipitation.
# Each data set is taken from its installed package when available; if not,
# from the raw .rda files in <raw_dir>, which get_rawdata.sh downloads from
# the CRAN GitHub mirror (github.com/cran/<pkg>). Both routes give identical
# objects. No observation is removed and no
# spectral preprocessing beyond what the distributors applied is performed.
#
# Usage: Rscript prepare_data.R <raw_dir> <out_dir>

args    <- commandArgs(trailingOnly = TRUE)
raw_dir <- if (length(args) >= 1) args[1] else "rawdata"
out_dir <- if (length(args) >= 2) args[2] else "data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

load_rda <- function(f, pkg = NULL, obj = NULL) {
  e <- new.env()
  if (!is.null(pkg) && requireNamespace(pkg, quietly = TRUE)) {
    data(list = obj, package = pkg, envir = e)
    if (exists(obj, envir = e, inherits = FALSE)) return(e)
  }
  path <- file.path(raw_dir, f)
  if (!file.exists(path)) stop("install package '", pkg, "' or run get_rawdata.sh (missing ", path, ")")
  load(path, e); e
}

save_set <- function(name, X, y, grid, unit, source) {
  stopifnot(nrow(X) == length(y), !anyNA(X), !anyNA(y))
  X <- unname(as.matrix(X)); storage.mode(X) <- "double"
  obj <- list(name = name, X = X, y = as.numeric(y), grid = grid,
              unit = unit, source = source)
  saveRDS(obj, file.path(out_dir, paste0(name, ".rds")))
  cat(sprintf("%-18s n = %4d  p = %4d  y mean %.3f sd %.3f\n",
              name, nrow(X), ncol(X), mean(y), sd(y)))
}

# corn
e <- load_rda("pcv_master_data_corn.RData", "pcv", "corn")
save_set("corn_moisture", e$corn$spectra, e$corn$moisture[, 1],
         attr(e$corn$spectra, "xaxis.values"), "nm", "pcv::corn")

# tecator
data(tecator, package = "caret", envir = environment())
for (k in 1:3) {
  nm <- c("water", "fat", "protein")[k]   # caret: endpoints = moisture, fat, protein
  save_set(paste0("tecator_", nm), absorp, endpoints[, k],
           seq(850, 1050, length.out = 100), "nm", "caret::tecator")
}

# gasoline
data(gasoline, package = "pls", envir = environment())
save_set("gasoline_octane", unclass(gasoline$NIR), gasoline$octane,
         seq(900, 1700, by = 2), "nm", "pls::gasoline")

# cookie
e <- load_rda("ppls_master_data_cookie.rda", "ppls", "cookie")
cn <- names(e$cookie$constituents)
for (v in cn)
  save_set(paste0("cookie_", tolower(v)), as.matrix(e$cookie$NIR),
           e$cookie$constituents[[v]], seq(1100, 2498, by = 2), "nm",
           "ppls::cookie")

# nirsoil (rows with observed Nt only)
e <- load_rda("prospectr_master_data_NIRsoil.RData", "prospectr", "NIRsoil")
ok <- !is.na(e$NIRsoil$Nt)
save_set("nirsoil_nt", e$NIRsoil$spc[ok, ], e$NIRsoil$Nt[ok],
         as.numeric(colnames(e$NIRsoil$spc)), "nm", "prospectr::NIRsoil")

# Canadian weather: annual log10 precipitation on daily temperature
e <- load_rda("fda_master_data_CanadianWeather.rda", "fda", "CanadianWeather")
temp   <- t(e$CanadianWeather$dailyAv[, , "Temperature.C"])
precip <- t(e$CanadianWeather$dailyAv[, , "Precipitation.mm"])
save_set("weather_logprec", temp, log10(rowSums(precip)), 1:365, "day",
         "fda::CanadianWeather")
