stopifnot(requireNamespace("zufft", quietly = TRUE))
# Run from separate installed libraries; the baseline and prototype use identical arithmetic.
build <- match.arg(commandArgs(TRUE)[1], c("baseline", "stencil"))
dir <- "benchmarks/fft-followup"
rows <- list()
for (d in c("mnist", "fashion")) {
  path <- file.path("benchmarks/tsne-kernel-cache/cache", d)
  P <- readRDS(file.path(path, "P.rds"))
  for (iter in c(100L, 1000L)) {
    Y <- readRDS(file.path(path, paste0("coords-", iter, ".rds")))
    for (levels in c(-1L, 64L)) {
      name <- file.path(
        dir,
        "cache",
        paste0("field-", d, "-", iter, "-", levels, ".rds")
      )
      for (round in 1:3) {
        counts <- list(
          c(1L, 2L, 4L, 8L),
          c(8L, 4L, 2L, 1L),
          c(4L, 1L, 8L, 2L)
        )[[round]]
        for (w in counts) {
          sums <- smallvis:::zufft_tsne_sums(
            1.25,
            w,
            TRUE,
            kernel_levels = levels
          )
          one <- function() {
            smallvis:::cauchy_tsne_gradient(
              list(P = P),
              Y,
              sums(Y),
              .Machine$double.eps,
              w
            )$G
          }
          ref <- one()
          if (build == "baseline" && round == 1 && w == 1L) {
            saveRDS(ref, name)
          }
          stopifnot(identical(ref, readRDS(name)))
          invisible(gc())
          seconds <- system.time(
            for (i in 1:6) {
              g <- one()
            }
          )[["elapsed"]]
          stopifnot(identical(ref, g))
          rows[[length(rows) + 1L]] <- data.frame(
            dataset = d,
            iter,
            levels,
            workers = w,
            round,
            ms = 1000 * seconds / 6
          )
        }
      }
    }
  }
}
write.csv(
  do.call(rbind, rows),
  file.path(dir, paste0("tsne-", build, ".csv")),
  row.names = FALSE
)
