# Each fresh process selects a public normalizer on the same grid policy.
rounded <- "--rounded" %in% commandArgs(TRUE)
dir <- "benchmarks/tsne-three-field"
if (rounded) {
  dir <- file.path(dir, "rounded-cache")
}
out <- file.path(dir, "cache")
datasets <- c("mnist", "fashion")
variants <- if (rounded) {
  c("rounded64", "rounded_three_field")
} else {
  c("parseval", "three_field")
}
stopifnot(file.exists(file.path(dir, "accuracy.csv")))
Sys.setenv(
  R_LIBS = paste(
    unique(c(dirname(find.package("smallvis")), .libPaths())),
    collapse = .Platform$path.sep
  ),
  VECLIB_MAXIMUM_THREADS = 1,
  OPENBLAS_NUM_THREADS = 1,
  OMP_NUM_THREADS = 1
)
for (dataset in datasets) {
  path <- file.path(out, dataset)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(
    file.path("benchmarks/tsne-kernel-cache/cache", dataset, "graph-hash.txt"),
    path,
    overwrite = TRUE
  ))
}
times <- list()
for (pair in 1:4) {
  for (dataset in if (pair %% 2L) datasets else rev(datasets)) {
    first_baseline <- (pair %% 2L == 1L) == (dataset == "mnist")
    for (variant in if (first_baseline) variants else rev(variants)) {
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
      if (status != 0L) {
        stop("Fit failed for ", dataset, " / ", variant)
      }
      file <- file.path(out, dataset, paste0(variant, "-", pair, ".csv"))
      times[[length(times) + 1L]] <- read.csv(file)
    }
  }
}
write.csv(
  do.call(rbind, times),
  file.path(dir, "timings.csv"),
  row.names = FALSE
)
if (rounded) {
  paths <- list.files(
    out,
    "-counts[.]csv$",
    full.names = TRUE,
    recursive = TRUE
  )
  write.csv(
    do.call(rbind, lapply(paths, read.csv)),
    file.path(dir, "hits.csv"),
    row.names = FALSE
  )
}
