dir <- "benchmarks/fft-followup"
rows <- list()
for (d in c("mnist", "fashion")) {
  data <- file.path("benchmarks/ibumap/cache", paste0(d, "-grid"))
  input <- readRDS(file.path(data, "inputs.rds"))
  ref <- readRDS(file.path(data, "final-coordinates.rds"))
  for (round in 1:3) {
    counts <- list(c(1L, 2L, 4L, 8L), c(8L, 4L, 2L, 1L), c(4L, 1L, 8L, 2L))[[
      round
    ]]
    for (w in counts) {
      for (bil in if (round %% 2L) c(FALSE, TRUE) else c(TRUE, FALSE)) {
        backend <- if (bil) "zufft-bilinear" else "zufft"
        expected <- ref[[if (bil) "bilinear-81" else "single-162"]]
        invisible(gc())
        seconds <- system.time(
          Y <- smallvis::ibumap(
            input$graph,
            input$init,
            fft_backend = backend,
            n_threads = w
          )
        )[["elapsed"]]
        stopifnot(identical(Y, expected))
        rows[[length(rows) + 1L]] <- data.frame(
          dataset = d,
          backend,
          workers = w,
          round,
          seconds
        )
        write.csv(
          do.call(rbind, rows),
          file.path(dir, "ibumap-threads.csv"),
          row.names = FALSE
        )
      }
    }
  }
}
