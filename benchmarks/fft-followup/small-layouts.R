stopifnot(requireNamespace("zufft", quietly = TRUE))
args <- commandArgs(TRUE)
build <- match.arg(args[1], c("baseline", "stencil", "production"))
boundary <- "--boundary" %in% args
sizes <- if (boundary) {
  c(16384L, 24576L, 32768L, 49152L, 70000L)
} else {
  c(1024L, 8192L, 32768L, 70000L)
}
rows <- list()
for (n in sizes) {
  set.seed(n)
  Y <- matrix(runif(2 * n, -5, 5), ncol = 2)
  for (w in if (boundary) c(2L, 4L, 8L) else c(1L, 4L)) {
    sums <- smallvis:::zufft_tsne_sums(1.25, w, TRUE, kernel_levels = 64L)
    ref <- sums(Y)
    if (boundary) {
      file <- file.path(
        "benchmarks/fft-followup/cache",
        paste0("boundary-", n, ".rds")
      )
      if (build == "baseline" && w == 2L) {
        saveRDS(ref, file)
      }
      stopifnot(identical(ref, readRDS(file)))
    }
    for (i in 1:4) {
      invisible(gc())
      seconds <- system.time(
        for (j in 1:24) {
          value <- sums(Y)
        }
      )[["elapsed"]]
      stopifnot(identical(ref, value))
      rows[[length(rows) + 1L]] <- data.frame(
        n,
        workers = w,
        batch = i,
        ms = 1000 * seconds / 24
      )
    }
  }
}
write.csv(
  do.call(rbind, rows),
  file.path(
    "benchmarks/fft-followup",
    paste0(if (boundary) "boundary-" else "small-", build, ".csv")
  ),
  row.names = FALSE
)
