library(smallvis)
stopifnot(requireNamespace("zufft", quietly = TRUE))
dir <- "benchmarks/tsne-three-field"
inputs <- "benchmarks/tsne-kernel-cache/cache"
rounded <- "--rounded" %in% commandArgs(TRUE)
if (rounded) {
  dir <- file.path(dir, "rounded-cache")
}
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
levels <- if (rounded) 64L else -1L
baseline <- smallvis:::zufft_tsne_sums(1, 4L, TRUE, kernel_levels = levels)
sums <- smallvis:::zufft_tsne_sums(
  1,
  4L,
  TRUE,
  kernel_levels = levels,
  three_field = TRUE
)
relative <- function(x, ref) sqrt(sum((x - ref)^2) / sum(ref^2))

# The reference grid builder uses unrounded widths.
if (!rounded) {
  i <- 0:30
  Y <- cbind(36.5 * i / 30, 50 * ((7 * i) %% 31) / 30)
  for (points in list(Y, Y[, 2:1], Y + 1e5)) {
    grid <- smallvis:::fft_sne_grid(points, 1)
    used <- sort(unique(grid$S@i))
    xy <- cbind(used %% grid$nodes[1], used %/% grid$nodes[1]) *
      (grid$width / 3)
    W <- as.matrix(grid$S[used + 1L, , drop = FALSE])
    K <- crossprod(W, (1 + as.matrix(dist(xy))^2)^(-2) %*% W)
    Z <- sum(K * (1 + as.matrix(dist(points))^2)) - nrow(points)
    stopifnot(abs(sums(points)$Z / Z - 1) < 1e-10)
  }
}

rows <- list()
for (dataset in c("mnist", "fashion")) {
  path <- file.path(inputs, dataset)
  P <- readRDS(file.path(path, "P.rds"))
  for (iter in c(0L, 100L, 300L, 1000L)) {
    Y <- readRDS(file.path(path, paste0("coords-", iter, ".rds")))
    ref <- readRDS(file.path(path, paste0("reference-", iter, ".rds")))
    plain <- baseline(Y)
    res <- sums(Y)
    stopifnot(
      identical(res$force, plain$force),
      identical(sums(Y, TRUE)$Z, res$Z)
    )
    cost <- list(P = if (iter == 0L) 12 * P else P)
    plain_G <- smallvis:::cauchy_tsne_gradient(
      cost,
      Y,
      plain,
      .Machine$double.eps,
      4L
    )$G
    if (!rounded) {
      stopifnot(identical(plain, ref$plain), identical(plain_G, ref$G))
    }
    G <- smallvis:::cauchy_tsne_gradient(
      cost,
      Y,
      res,
      .Machine$double.eps,
      4L
    )$G
    rows[[length(rows) + 1L]] <- data.frame(
      dataset,
      iter,
      parseval_Z_error = plain$Z / ref$direct_Z - 1,
      three_field_Z_error = res$Z / ref$direct_Z - 1,
      parseval_gradient_error = relative(plain_G, ref$direct_G),
      three_field_gradient_error = relative(G, ref$direct_G),
      gradient_change = relative(G, plain_G)
    )
  }
}
accuracy <- do.call(rbind, rows)
stopifnot(all(is.finite(as.matrix(accuracy[, -1]))))
write.csv(accuracy, file.path(dir, "accuracy.csv"), row.names = FALSE)
print(accuracy)
