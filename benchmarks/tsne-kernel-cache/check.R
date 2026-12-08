# Replay the published Parseval trajectory in separate installed builds.
args <- commandArgs(TRUE)
dataset <- match.arg(args[1], c("mnist", "fashion"))
variant <- match.arg(args[2], c("parseval", "cached"))
dir <- file.path("benchmarks/tsne-kernel-cache/cache", dataset)
library(smallvis)
stopifnot(requireNamespace("zufft", quietly = TRUE))
P <- readRDS(file.path(dir, "P.rds"))
evaluate <- function(ws, Y, score = FALSE) {
  smallvis:::zufft_tsne_sums_cpp(
    ws,
    Y,
    1,
    smallvis:::fft_fast_boxes,
    4L,
    score,
    TRUE
  )
}
if (variant == "cached") {
  exact_width <- smallvis:::zufft_workspace_cpp(0L)
  rounded <- smallvis:::zufft_workspace_cpp(64L)
} else {
  baseline <- smallvis:::zufft_workspace_cpp()
}
relative <- function(value, ref) sqrt(sum((value - ref)^2) / sum(ref^2))
rows <- lapply(c(0L, 100L, 300L, 1000L), function(iter) {
  Y <- readRDS(file.path(dir, paste0("coords-", iter, ".rds")))
  cost <- list(P = if (iter == 0L) 12 * P else P)
  gradient <- function(sums) {
    smallvis:::cauchy_tsne_gradient(cost, Y, sums, .Machine$double.eps, 4L)$G
  }
  ref_file <- file.path(dir, paste0("reference-", iter, ".rds"))
  if (variant == "parseval") {
    plain <- evaluate(baseline, Y)
    # With theta zero, every unordered pair is summed directly for Z and force.
    direct <- smallvis:::mutual_cauchy_cpp(Y, 0, FALSE, 4L)
    saveRDS(
      list(
        plain = plain,
        G = gradient(plain),
        direct_Z = direct$Z,
        direct_G = gradient(direct)
      ),
      ref_file,
      compress = FALSE
    )
    return(NULL)
  }
  ref <- readRDS(ref_file)
  same <- evaluate(exact_width, Y)
  stopifnot(
    identical(same, ref$plain),
    identical(evaluate(exact_width, Y), same)
  )
  cached <- evaluate(rounded, Y)
  stopifnot(
    identical(cached, evaluate(rounded, Y)),
    identical(evaluate(rounded, Y, TRUE)$Z, cached$Z)
  )
  G <- gradient(cached)
  # Attraction is shared. Recover the exact normalized repulsive gradient
  # from the direct total gradient and the baseline's two known terms.
  direct_repulsion <- 4 * ref$plain$force / ref$plain$Z + (ref$G - ref$direct_G)
  gradient_to_repulsion <- sqrt(sum(ref$direct_G^2) / sum(direct_repulsion^2))
  data.frame(
    dataset,
    iter,
    gradient_change = relative(G, ref$G),
    max_abs_gradient_change = max(abs(G - ref$G)),
    baseline_gradient_error = relative(ref$G, ref$direct_G),
    cached_gradient_error = relative(G, ref$direct_G),
    baseline_repulsion_error = relative(ref$G, ref$direct_G) *
      gradient_to_repulsion,
    cached_repulsion_error = relative(G, ref$direct_G) * gradient_to_repulsion,
    Z_change = abs(cached$Z / ref$plain$Z - 1),
    baseline_Z_error = abs(ref$plain$Z / ref$direct_Z - 1),
    cached_Z_error = abs(cached$Z / ref$direct_Z - 1)
  )
})
if (variant == "cached") {
  tab <- do.call(rbind, rows)
  stopifnot(all(is.finite(as.matrix(tab[, -1]))))
  write.csv(tab, file.path(dir, "accuracy.csv"), row.names = FALSE)
  print(tab)
}
