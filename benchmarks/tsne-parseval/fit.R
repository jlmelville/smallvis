# Run with the selected package library first on R_LIBS.
args <- commandArgs(TRUE)
dataset <- match.arg(args[1], c("mnist", "fashion"))
variant <- match.arg(args[2], c("gather", "parseval"))
run <- args[3]
capture <- identical(run, "capture")
library(smallvis)
stopifnot(
  normalizePath(dirname(find.package("smallvis"))) ==
    normalizePath(strsplit(Sys.getenv("R_LIBS"), .Platform$path.sep)[[1]][1])
)
out <- file.path("benchmarks/tsne-parseval/cache", dataset)
input <- readRDS(file.path(out, "inputs.rds"))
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
  method = list("tsne", repulsion = "fft", fft_backend = "zufft"),
  perplexity = 15,
  n_threads = 4L,
  eta = "openTSNE",
  exaggeration_factor = 12,
  stop_lying_iter = 100L,
  mom_switch_iter = 100L,
  max_iter = 1000L,
  epoch = 100L,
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
}
