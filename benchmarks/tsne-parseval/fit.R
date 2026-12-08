# Run with the selected package library first on R_LIBS.
args <- commandArgs(TRUE)
dataset <- match.arg(args[1], c("mnist", "fashion"))
variant <- match.arg(
  args[2],
  c(
    "gather",
    "parseval",
    "exact",
    "rounded64",
    "three_field",
    "rounded_three_field"
  )
)
run <- args[3]
capture <- identical(run, "capture")
library(smallvis)
stopifnot(
  normalizePath(dirname(find.package("smallvis"))) ==
    normalizePath(strsplit(Sys.getenv("R_LIBS"), .Platform$path.sep)[[1]][1])
)
input_dir <- file.path("benchmarks/tsne-parseval/cache", dataset)
out <- if (length(args) >= 4L) file.path(args[4], dataset) else input_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
input <- readRDS(file.path(input_dir, "inputs.rds"))
if (length(args) >= 7L && args[7] != "pca") {
  set.seed(as.integer(args[7]))
  input$init <- matrix(rnorm(length(input$init), sd = 1e-4), ncol = 2L)
}
method <- list("tsne", repulsion = "fft", fft_backend = "zufft")
rounded <- variant %in% c("rounded64", "rounded_three_field")
three_field <- variant %in% c("three_field", "rounded_three_field")
if (rounded) {
  method$fft_kernel_cache <- TRUE
}
if (three_field) {
  method$fft_normalization <- "three-field"
}
if (length(args) >= 6L && args[6] != "default") {
  stopifnot(variant %in% c("parseval", "rounded64"))
  method$grid_interval <- as.numeric(args[6])
  variant <- paste0(if (rounded) "rounded-", "grid-", method$grid_interval)
}
# Retain the fit's workspace to read counters after timing. Only the exact-width
# control overrides the public grid policy.
if (variant == "exact" || rounded) {
  factory <- smallvis:::zufft_workspace_cpp
  workspace <- NULL
  assignInNamespace(
    "zufft_workspace_cpp",
    function(kernel_levels, ...) {
      expected <- if (variant == "exact") -1L else 64L
      stopifnot(is.null(workspace), identical(kernel_levels, expected))
      workspace <<- factory(if (variant == "exact") 0L else kernel_levels, ...)
      workspace
    },
    "smallvis"
  )
}
callback <- function(Y, iter) {
  if (iter %in% c(0L, 100L, 300L, 1000L)) {
    saveRDS(
      Y,
      file.path(out, paste0("coords-", iter, ".rds")),
      compress = FALSE
    )
  }
}
invisible(gc())
start <- proc.time()
fit <- smallvis(
  X = input$init,
  neighbors = input$neighbors,
  Y_init = input$init,
  scale = FALSE,
  method = method,
  perplexity = 15,
  n_threads = if (length(args) >= 8L) as.integer(args[8]) else 4L,
  eta = "openTSNE",
  exaggeration_factor = 12,
  stop_lying_iter = 100L,
  mom_switch_iter = 100L,
  max_iter = 1000L,
  epoch = if (length(args) >= 5L) as.integer(args[5]) else 100L,
  min_cost = -Inf,
  tol = 0,
  epoch_callback = if (capture) callback else FALSE,
  ret_extra = c("P", "termination_reason"),
  verbose = FALSE
)
elapsed <- unname((proc.time() - start)["elapsed"])
stopifnot(
  fit$iter == 1000L,
  fit$termination_reason == "max_iter",
  all(is.finite(fit$Y)),
  abs(sum(fit$P@x) - 1) < 1e-10
)
graph_hash <- digest::digest(list(fit$P@p, fit$P@i, fit$P@x), algo = "xxhash64")
if (capture) {
  saveRDS(fit$P, file.path(out, "P.rds"), compress = FALSE)
  writeLines(graph_hash, file.path(out, "graph-hash.txt"))
} else {
  stopifnot(identical(graph_hash, readLines(file.path(out, "graph-hash.txt"))))
  if (run == "1") {
    saveRDS(fit$Y, file.path(out, paste0(variant, "-final.rds")))
  }
  result <- data.frame(dataset, variant, run, seconds = elapsed, kl = fit$costs)
  write.csv(
    result,
    file.path(out, paste0(variant, "-", run, ".csv")),
    row.names = FALSE
  )
  print(result)
  if (variant == "exact" || rounded) {
    counts <- smallvis:::zufft_kernel_cache_stats_cpp(workspace)
    write.csv(
      data.frame(dataset, variant, run, as.list(counts)),
      file.path(out, paste0(variant, "-", run, "-counts.csv")),
      row.names = FALSE
    )
  }
}
