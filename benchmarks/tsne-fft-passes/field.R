# Timings on the frozen final grids, warmed with the same working state as a fit.
args <- commandArgs(TRUE)
build <- match.arg(args[1], c("baseline", "fused", "spectral"))
experiment <- match.arg(args[2], c("fused", "spectral"))
pair <- as.integer(args[3])
stopifnot(requireNamespace("zufft", quietly = TRUE))
rows <- list()
for (dataset in c("mnist", "fashion")) {
  Y <- readRDS(file.path(
    "benchmarks/tsne-kernel-cache/cache",
    dataset,
    "coords-1000.rds"
  ))
  # Compare the gradient path under default Parseval; also check the rounded grid.
  # Compare the three-field score with and without kernel spectrum reuse.
  score <- experiment == "spectral"
  for (levels in c(-1L, 64L)) {
    sums <- smallvis:::zufft_tsne_sums(
      1,
      4L,
      TRUE,
      kernel_levels = levels,
      three_field = score
    )
    invisible(sums(Y))
    ref <- sums(Y, score)
    invisible(gc())
    t0 <- proc.time()[["elapsed"]]
    for (i in seq_len(16L)) {
      value <- sums(Y, score)
    }
    ms <- (proc.time()[["elapsed"]] - t0) * 1000 / 16L
    stopifnot(identical(ref, value))
    rows[[length(rows) + 1L]] <- data.frame(
      build,
      experiment,
      pair,
      dataset,
      levels,
      ms
    )
  }
}
write.csv(
  do.call(rbind, rows),
  file.path(
    "benchmarks/tsne-fft-passes/cache",
    paste(experiment, build, pair, "field.csv", sep = "-")
  ),
  row.names = FALSE
)
