stopifnot(requireNamespace("zufft", quietly = TRUE))
dir <- "benchmarks/fft-followup"
rows <- list()
for (d in c("mnist", "fashion")) {
  path <- file.path("benchmarks/tsne-kernel-cache/cache", d)
  P <- readRDS(file.path(path, "P.rds"))
  for (i in c(0L, 100L, 300L, 1000L)) {
    Y <- readRDS(file.path(path, paste0("coords-", i, ".rds")))
    ref <- readRDS(file.path(path, paste0("reference-", i, ".rds")))
    for (h in c(1, 1.25)) {
      for (rounded in c(FALSE, TRUE)) {
        sums <- smallvis:::zufft_tsne_sums(
          h,
          4L,
          TRUE,
          kernel_levels = if (rounded) 64L else -1L
        )(Y)
        G <- smallvis:::cauchy_tsne_gradient(
          list(P = if (i == 0L) 12 * P else P),
          Y,
          sums,
          .Machine$double.eps,
          4L
        )$G
        if (!rounded && h == 1) {
          stopifnot(identical(G, ref$G), identical(sums, ref$plain))
        }
        rows[[length(rows) + 1L]] <- data.frame(
          dataset = d,
          iter = i,
          interval = h,
          rounded,
          gradient_error = sqrt(
            sum((G - ref$direct_G)^2) / sum(ref$direct_G^2)
          ),
          Z_error = sums$Z / ref$direct_Z - 1
        )
      }
    }
  }
}
write.csv(
  do.call(rbind, rows),
  file.path(dir, "accuracy.csv"),
  row.names = FALSE
)
