# Rotate interval order on the same frozen layout and direct reference.
stopifnot(requireNamespace("zufft", quietly = TRUE))
dir <- "benchmarks/tsne-grid-interval"
intervals <- c(1, 1.25, 1.5)
sums <- lapply(intervals, function(h) smallvis:::zufft_tsne_sums(h, 4L, TRUE))
relative <- function(x, ref) sqrt(sum((x - ref)^2) / sum(ref^2))
padded_side <- function(Y, interval) {
  extent <- apply(Y, 2, function(x) diff(range(x)))
  span <- max(extent)
  fast <- smallvis:::fft_fast_boxes
  boxes <- max(fast[1], floor(span / interval))
  if (boxes <= max(fast)) {
    boxes <- min(fast[fast >= boxes])
  }
  nodes <- 3 * (1 + pmin(floor(extent / span * boxes), boxes - 1))
  vapply(2 * nodes, zufft::fft_next_len, numeric(1), real = TRUE)
}
orders <- list(
  c(1, 2, 3),
  c(3, 2, 1),
  c(2, 3, 1),
  c(1, 3, 2),
  c(3, 1, 2),
  c(2, 1, 3)
)
smoke <- "--smoke" %in% commandArgs(TRUE)
rows <- batches <- list()
for (dataset in if (smoke) "mnist" else c("mnist", "fashion")) {
  path <- file.path("benchmarks/tsne-kernel-cache/cache", dataset)
  P <- readRDS(file.path(path, "P.rds"))
  for (iter in if (smoke) 300L else c(0L, 100L, 300L, 1000L)) {
    Y <- readRDS(file.path(path, paste0("coords-", iter, ".rds")))
    ref <- readRDS(file.path(path, paste0("reference-", iter, ".rds")))
    cost <- list(P = if (iter == 0L) 12 * P else P)
    grad <- function(s) {
      smallvis:::cauchy_tsne_gradient(cost, Y, s, .Machine$double.eps, 4L)$G
    }
    direct_rep <- 4 * ref$plain$force / ref$plain$Z + (ref$G - ref$direct_G)
    expected <- vector("list", 3)
    for (j in seq_along(intervals)) {
      s <- sums[[j]](Y)
      expected[[j]] <- grad(s)
      if (j == 1) {
        stopifnot(identical(s, ref$plain), identical(expected[[j]], ref$G))
      }
      side <- padded_side(Y, intervals[j])
      rows[[length(rows) + 1L]] <- data.frame(
        dataset,
        iter,
        interval = intervals[j],
        nx = side[1],
        ny = side[2],
        gradient_error = relative(expected[[j]], ref$direct_G),
        repulsion_error = relative(4 * s$force / s$Z, direct_rep),
        Z_error = s$Z / ref$direct_Z - 1
      )
    }
    for (r in seq_len(if (smoke) 1L else length(orders))) {
      for (j in orders[[r]]) {
        invisible(gc())
        n <- if (smoke) 1L else 6L
        start <- proc.time()[["elapsed"]]
        for (k in seq_len(n)) {
          G <- grad(sums[[j]](Y))
        }
        ms <- (proc.time()[["elapsed"]] - start) * 1000 / n
        stopifnot(identical(G, expected[[j]]))
        batches[[length(batches) + 1L]] <- data.frame(
          dataset,
          iter,
          interval = intervals[j],
          batch = r,
          ms
        )
      }
    }
  }
}
times <- do.call(rbind, batches)
result <- merge(
  do.call(rbind, rows),
  aggregate(ms ~ dataset + iter + interval, times, median)
)
stopifnot(all(is.finite(as.matrix(result[, -1]))))
print(result)
if (!smoke) {
  write.csv(times, file.path(dir, "batches.csv"), row.names = FALSE)
  write.csv(result, file.path(dir, "replay.csv"), row.names = FALSE)
}
