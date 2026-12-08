# Run after capturing and checking both datasets. Each cell is a fresh process.
dir <- "benchmarks/tsne-kernel-cache"
out <- file.path(dir, "cache")
datasets <- c("mnist", "fashion")
variants <- c("parseval", "rounded64")
libs <- Sys.getenv(c("PARSEVAL_LIB", "CACHE_LIB"))
stopifnot(all(dir.exists(libs)), length(unique(normalizePath(libs))) == 2L)
Sys.setenv(
  VECLIB_MAXIMUM_THREADS = 1,
  OPENBLAS_NUM_THREADS = 1,
  OMP_NUM_THREADS = 1
)
fit <- function(dataset, variant, pair) {
  lib <- if (variant == "parseval") libs[1] else libs[2]
  Sys.setenv(
    R_LIBS = paste(unique(c(lib, .libPaths())), collapse = .Platform$path.sep)
  )
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c(
      "--vanilla",
      "benchmarks/tsne-parseval/fit.R",
      dataset,
      variant,
      pair,
      out
    )
  )
  if (status != 0L) stop("Fit failed for ", dataset, " / ", variant)
}
for (dataset in datasets) {
  stopifnot(file.exists(file.path(out, dataset, "accuracy.csv")))
  fit(dataset, "exact", 1L)
}
for (pair in 1:4) {
  for (dataset in if (pair %% 2L) datasets else rev(datasets)) {
    first_baseline <- (pair %% 2L == 1L) == (dataset == "mnist")
    for (variant in if (first_baseline) variants else rev(variants)) {
      fit(dataset, variant, pair)
    }
  }
}
for (dataset in datasets) {
  coords <- function(variant) {
    readRDS(file.path(out, dataset, paste0(variant, "-final.rds")))
  }
  stopifnot(identical(coords("exact"), coords("parseval")))
}
collect <- function(pattern, file) {
  paths <- list.files(out, pattern, recursive = TRUE, full.names = TRUE)
  result <- do.call(rbind, lapply(paths, read.csv))
  write.csv(result, file.path(dir, file), row.names = FALSE)
}
collect("^(exact|parseval|rounded64)-[1-4]\\.csv$", "timings.csv")
collect("-counts\\.csv$", "hits.csv")
collect("^accuracy\\.csv$", "accuracy.csv")
