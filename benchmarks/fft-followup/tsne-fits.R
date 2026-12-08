# Compare the existing and prototype point loops at four workers, then time scaling.
args <- commandArgs(TRUE)
confirm <- "--confirm" %in% args
shipping <- "--shipping" %in% args
stopifnot(length(args) == 2L + confirm + shipping, !(confirm && shipping))
dir <- "benchmarks/fft-followup"
out <- file.path(dir, "cache", "thread-fits")
common <- Sys.getenv("R_LIBS")
rscript <- file.path(R.home("bin"), "Rscript")
rows <- list()
run <- function(d, build, w, pair, ordinary = FALSE) {
  dest <- file.path(out, d)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(
    file.path("benchmarks/tsne-kernel-cache/cache", d, "graph-hash.txt"),
    dest,
    overwrite = TRUE
  ))
  lib <- args[if (build == "baseline") 1L else 2L]
  env <- paste0("R_LIBS=", lib, .Platform$path.sep, common)
  argv <- c(
    "--vanilla",
    "benchmarks/tsne-parseval/fit.R",
    d,
    if (ordinary) "parseval" else "rounded64",
    1L,
    out,
    100L,
    if (ordinary) "default" else "1.25",
    "pca",
    w
  )
  stopifnot(system2(rscript, argv, env = env) == 0L)
  arm <- if (ordinary) "parseval" else "rounded-grid-1.25"
  saved <- paste0(arm, "-final.rds")
  ref <- file.path(dir, "cache", "pca", "cache", d, saved)
  stopifnot(identical(readRDS(file.path(dest, saved)), readRDS(ref)))
  fit <- read.csv(file.path(dest, paste0(arm, "-1.csv")))
  data.frame(dataset = d, build, workers = w, pair, seconds = fit$seconds)
}
if (confirm || shipping) {
  pairs <- if (shipping) 5:6 else 3:4
  result <- if (shipping) "tsne-shipping.csv" else "tsne-confirm.csv"
  for (pair in pairs) {
    for (d in if (pair == pairs[1]) {
      c("mnist", "fashion")
    } else {
      c("fashion", "mnist")
    }) {
      for (ordinary in if (d == "mnist") c(TRUE, FALSE) else c(FALSE, TRUE)) {
        if (shipping && pair == 6L && !ordinary) {
          next
        }
        builds <- c("baseline", if (shipping) "production" else "stencil")
        if ((pair == pairs[1]) != (d == "mnist")) {
          builds <- rev(builds)
        }
        if (ordinary) {
          builds <- rev(builds)
        }
        for (build in builds) {
          rows[[length(rows) + 1L]] <- transform(
            run(d, build, 4L, pair, ordinary),
            ordinary = ordinary
          )
          write.csv(
            do.call(rbind, rows),
            file.path(dir, result),
            row.names = FALSE
          )
        }
      }
    }
  }
  quit()
}
for (pair in 1:2) {
  for (d in if (pair == 1L) c("mnist", "fashion") else c("fashion", "mnist")) {
    builds <- c("baseline", "stencil")
    if ((pair == 1L) != (d == "mnist")) {
      builds <- rev(builds)
    }
    for (build in builds) {
      rows[[length(rows) + 1L]] <- run(d, build, 4L, pair)
      write.csv(
        do.call(rbind, rows),
        file.path(dir, "tsne-thread-fits.csv"),
        row.names = FALSE
      )
    }
  }
}
for (w in c(2L, 8L, 1L)) {
  rows[[length(rows) + 1L]] <- run("mnist", "baseline", w, 1L)
  write.csv(
    do.call(rbind, rows),
    file.path(dir, "tsne-thread-fits.csv"),
    row.names = FALSE
  )
}
