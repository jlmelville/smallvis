# Time the warm, native repulsive field and score-only call on the same final grids.
args <- commandArgs(TRUE)
variant <- match.arg(
  args[1],
  c("parseval", "three_field", "rounded64", "rounded_three_field")
)
rounded <- variant %in% c("rounded64", "rounded_three_field")
moments <- variant %in% c("three_field", "rounded_three_field")
pair <- as.integer(args[2])
stopifnot(requireNamespace("zufft", quietly = TRUE))
rows <- list()
for (dataset in c("mnist", "fashion")) {
  Y <- readRDS(file.path(
    "benchmarks/tsne-kernel-cache/cache",
    dataset,
    "coords-1000.rds"
  ))
  sums <- smallvis:::zufft_tsne_sums(
    1,
    4L,
    TRUE,
    kernel_levels = if (rounded) 64L else -1L,
    three_field = moments
  )
  for (score in c(FALSE, TRUE)) {
    ref <- sums(Y, mass_only = score)
    invisible(gc())
    start <- proc.time()
    for (i in seq_len(10L)) {
      value <- sums(Y, mass_only = score)
    }
    elapsed <- (proc.time() - start)[["elapsed"]]
    stopifnot(identical(value, ref))
    rows[[length(rows) + 1L]] <- data.frame(
      dataset,
      variant,
      pair,
      operation = if (score) "score" else "field",
      ms = 100 * elapsed
    )
  }
}
dir <- if (rounded) {
  "benchmarks/tsne-three-field/rounded-cache/cache"
} else {
  "benchmarks/tsne-three-field/cache"
}
write.csv(
  do.call(rbind, rows),
  file.path(dir, paste0("field-", variant, "-", pair, ".csv")),
  row.names = FALSE
)
