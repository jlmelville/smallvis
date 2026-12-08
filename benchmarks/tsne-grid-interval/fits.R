# Use the public fit runner with an omitted interval for the default arm.
dir <- "benchmarks/tsne-grid-interval"
cache <- file.path(dir, "cache")
replay <- read.csv(file.path(dir, "replay.csv"))
late <- subset(replay, iter == 1000)
control <- subset(late, interval == 1)
coarse <- merge(
  subset(late, interval > 1),
  control[c("dataset", "ms")],
  by = "dataset",
  suffixes = c("", "_default")
)
eligible <- Filter(
  function(x) all(x$ms < x$ms_default),
  split(coarse, coarse$interval)
)
stopifnot(length(eligible) > 0)
chosen <- eligible[[which.min(vapply(
  eligible,
  function(x) max(x$gradient_error),
  numeric(1)
))]]$interval[1]
message("Selected grid_interval = ", chosen)
datasets <- c("mnist", "fashion")
for (d in datasets) {
  dest <- file.path(cache, d)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(
    file.path("benchmarks/tsne-kernel-cache/cache", d, "graph-hash.txt"),
    dest,
    overwrite = TRUE
  ))
}
rows <- list()
for (pair in 1:4) {
  for (d in if (pair %% 2L == 1L) datasets else rev(datasets)) {
    settings <- c(1, chosen)
    if ((pair %% 2L == 1L) != (d == "mnist")) {
      settings <- rev(settings)
    }
    for (interval in settings) {
      args <- c(
        "--vanilla",
        "benchmarks/tsne-parseval/fit.R",
        d,
        "parseval",
        pair,
        cache
      )
      if (interval != 1) {
        args <- c(args, 100, interval)
      }
      stopifnot(system2(file.path(R.home("bin"), "Rscript"), args) == 0L)
      arm <- if (interval == 1) "parseval" else paste0("grid-", interval)
      file <- file.path(cache, d, paste0(arm, "-", pair, ".csv"))
      rows[[length(rows) + 1L]] <- transform(
        read.csv(file),
        interval = interval
      )
      write.csv(
        do.call(rbind, rows),
        file.path(dir, "timings.csv"),
        row.names = FALSE
      )
    }
  }
}
