# Replay both installed builds, in separate R sessions, on the gather trajectory.
args <- commandArgs(TRUE)
dataset <- match.arg(args[1], c("mnist", "fashion"))
variant <- match.arg(args[2], c("gather", "parseval"))
out <- file.path("benchmarks/tsne-parseval/cache", dataset)
library(smallvis)
stopifnot(requireNamespace("zufft", quietly = TRUE))
stopifnot(
  normalizePath(dirname(find.package("smallvis"))) ==
    normalizePath(strsplit(Sys.getenv("R_LIBS"), .Platform$path.sep)[[1]][1])
)
P <- readRDS(file.path(out, "P.rds"))
sums <- smallvis:::zufft_tsne_sums(1, 4L, TRUE)
results <- lapply(c(0L, 100L, 300L, 1000L), function(iter) {
  Y <- readRDS(file.path(out, paste0("coords-", iter, ".rds")))
  full <- sums(Y)
  score_Z <- sums(Y, mass_only = TRUE)$Z
  stopifnot(identical(score_Z, full$Z))
  # Compare the entire gradient, including sparse attraction and normalization.
  cost <- list(P = if (iter == 0L) 12 * P else P)
  G <- smallvis:::cauchy_tsne_gradient(cost, Y, full, .Machine$double.eps, 4L)$G
  file <- file.path(out, paste0("reference-", iter, ".rds"))
  if (variant == "gather") {
    saveRDS(list(Z = full$Z, G = G, force = full$force), file, compress = FALSE)
    return(NULL)
  }
  ref <- readRDS(file)
  err <- G - ref$G
  # Changing the denominator perturbs the repulsive gradient by |dZ| / Z.
  # Near convergence, attraction cancels most of that repulsion.
  repulsive_norm <- 4 * sqrt(sum(ref$force^2)) / ref$Z
  data.frame(
    dataset,
    iter,
    Z_gather = ref$Z,
    Z_parseval = full$Z,
    Z_abs = abs(full$Z - ref$Z),
    Z_rel = abs(full$Z - ref$Z) / ref$Z,
    gradient_rel = sqrt(sum(err^2) / sum(ref$G^2)),
    error_over_repulsion = sqrt(sum(err^2)) / repulsive_norm,
    gradient_max_abs = max(abs(err)),
    force_identical = identical(full$force, ref$force)
  )
})
if (variant == "parseval") {
  tab <- do.call(rbind, results)
  print(tab)
  write.csv(tab, file.path(out, "agreement.csv"), row.names = FALSE)
  stopifnot(
    all(tab$force_identical),
    max(tab$Z_rel) < 1e-13,
    all(tab$error_over_repulsion <= tab$Z_rel + 4 * .Machine$double.eps)
  )
}
