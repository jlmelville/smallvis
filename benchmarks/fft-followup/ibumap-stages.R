stopifnot(requireNamespace("zufft", quietly = TRUE))
# Time attraction on the epoch-100 calendar and both cached FFT fields on that epoch's layout.
dir <- "benchmarks/fft-followup"
rows <- list()
a <- 1.57694346046584
b <- 0.8950608779639974
for (d in c("mnist", "fashion")) {
  path <- file.path("benchmarks/ibumap/cache", paste0(d, "-grid"))
  graph <- readRDS(file.path(path, "inputs.rds"))$graph
  Y <- readRDS(file.path(path, "trajectory.rds"))[["100"]]
  stopifnot(identical(dim(Y), c(70000L, 2L)))
  state <- smallvis:::ibumap_graph(graph, 200L)
  calendar <- state$due
  for (ep in 0:99) {
    active <- calendar <= ep
    calendar[active] <- calendar[active] + state$period[active]
  }
  for (stage in c("attraction", "single", "bilinear")) {
    ref <- NULL
    for (round in 1:3) {
      for (w in if (round %% 2L) c(1L, 4L) else c(4L, 1L)) {
        ws <- smallvis:::ibumap_zufft_workspace_cpp(a, b, 1, w)
        eval <- if (stage == "attraction") {
          function() {
            smallvis:::ibumap_attraction_cpp(
              state$p,
              state$tails,
              Y,
              state$period,
              calendar + 0,
              100L,
              0.505,
              a,
              b,
              w
            )
          }
        } else {
          function() {
            smallvis:::ibumap_fft(Y, a, b, 1, NULL, ws, stage == "bilinear")
          }
        }
        value <- eval()
        if (is.null(ref)) {
          ref <- value
        }
        stopifnot(identical(value, ref))
        invisible(gc())
        seconds <- system.time(
          for (i in 1:12) {
            value <- eval()
          }
        )[["elapsed"]]
        stopifnot(identical(value, ref))
        rows[[length(rows) + 1L]] <- data.frame(
          dataset = d,
          stage,
          workers = w,
          round,
          ms = 1000 * seconds / 12
        )
      }
    }
  }
}
write.csv(
  do.call(rbind, rows),
  file.path(dir, "ibumap-stages.csv"),
  row.names = FALSE
)
