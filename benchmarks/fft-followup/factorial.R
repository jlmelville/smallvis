# Cross grid interval and rounding on three shared starts using fresh R processes.
dir <- "benchmarks/fft-followup"
methods <- c("parseval", "rounded64", "grid-1.25", "rounded-grid-1.25")
rscript <- file.path(R.home("bin"), "Rscript")
starts <- c("pca", "72", "73")
datasets <- c("mnist", "fashion")
results <- scores <- list()
for (i in seq_along(starts)) {
  start <- starts[i]
  study <- file.path(dir, "cache", start)
  out <- file.path(study, "cache")
  for (j in seq_along(datasets)) {
    d <- datasets[if (i %% 2L) j else 3L - j]
    dest <- file.path(out, d)
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(
      file.path("benchmarks/tsne-kernel-cache/cache", d, "graph-hash.txt"),
      dest,
      overwrite = TRUE
    ))
    # Rotate the first arm and reverse the order on the other dataset.
    order <- ((0:3 + i - 1L) %% 4L) + 1L
    for (k in if (j == 1L) order else rev(order)) {
      arm <- methods[k]
      rounded <- k %% 2L == 0L
      interval <- if (k <= 2L) "default" else "1.25"
      variant <- if (rounded) "rounded64" else "parseval"
      args <- c(
        "--vanilla",
        "benchmarks/tsne-parseval/fit.R",
        d,
        variant,
        1L,
        out,
        100L,
        interval,
        start
      )
      stopifnot(system2(rscript, args) == 0L)
      fit <- read.csv(file.path(dest, paste0(arm, "-1.csv")))
      hit_rate <- if (rounded) {
        hits <- read.csv(file.path(dest, paste0(arm, "-1-counts.csv")))
        (hits$mass_hits + hits$squared_hits) /
          (hits$mass_requests + hits$squared_requests)
      } else {
        NA_real_
      }
      results[[length(results) + 1L]] <- data.frame(
        dataset = d,
        start,
        arm,
        seconds = fit$seconds,
        hit_rate
      )
      write.csv(
        do.call(rbind, results),
        file.path(dir, "fits.csv"),
        row.names = FALSE
      )
    }
  }
  status <- system2(
    rscript,
    c(
      "--vanilla",
      "benchmarks/tsne-kernel-cache/quality.R",
      study,
      methods[c(2, 1, 3, 4)]
    )
  )
  stopifnot(status == 0L)
  scores[[i]] <- transform(
    read.csv(file.path(study, "quality.csv")),
    start = start
  )
  write.csv(
    do.call(rbind, scores),
    file.path(dir, "quality.csv"),
    row.names = FALSE
  )
}
