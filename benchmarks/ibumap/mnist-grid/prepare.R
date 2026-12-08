# Run from the repository root.
out <- "benchmarks/ibumap/cache/mnist-grid"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
data_dir <- Sys.getenv("MNIST_DATA_DIR", "~/dev/datasets")
source_file <- file.path(data_dir, "r/mnist-snedata-0.0.0.9004.rds")
mnist <- readRDS(source_file)
pixels <- mnist$payload$data
meta <- mnist$payload$meta
n <- nrow(pixels)
target <- read.csv(file.path(data_dir, "data/mnist-target.csv"))
stopifnot(
  identical(dim(pixels), c(70000L, 784L)),
  nrow(meta) == n,
  identical(target$index, seq_len(n) - 1L),
  identical(as.character(meta$label), as.character(target$class))
)
read_nn <- function(kind) {
  file <- paste0("mnist.16.euclidean.exact.torchknn.", kind, ".csv")
  as.matrix(data.table::fread(file.path(data_dir, "nn", file), header = FALSE))
}
idx <- read_nn("idx") + 1L
dist <- read_nn("dist")
stopifnot(
  identical(dim(idx), c(n, 16L)),
  identical(dim(dist), dim(idx)),
  all(idx == floor(idx) & idx >= 1 & idx <= n),
  all(idx[, 1] == seq_len(n)),
  all(is.finite(dist)),
  all(dist[, -1] >= dist[, -16])
)
storage.mode(idx) <- "integer"
dist[, 1] <- 0
set.seed(42)
audit <- sample.int(n, 128)
for (j in c(2, 9, 15, 16)) {
  actual <- sqrt(rowSums((pixels[audit, ] - pixels[idx[audit, j], ])^2))
  stopifnot(max(abs(actual - dist[audit, j])) < 0.01)
}
graph_start <- uwot::umap(
  NULL,
  nn_method = list(idx = idx[, 1:15], dist = dist[, 1:15] / 255),
  n_neighbors = 15L,
  n_epochs = 0L,
  init = "spectral",
  seed = 42L,
  n_threads = 1L,
  ret_extra = "fgraph",
  verbose = FALSE
)
set.seed(42)
targets <- sample.int(n, 256)
pairs <- cbind(
  sample.int(n, 100000, replace = TRUE),
  sample.int(n - 1L, 100000, replace = TRUE)
)
pairs[, 2] <- pairs[, 2] + (pairs[, 2] >= pairs[, 1])
pixel_distance <- numeric(nrow(pairs))
for (first in seq(1, nrow(pairs), by = 1000)) {
  at <- first:min(first + 999, nrow(pairs))
  pixel_distance[at] <- sqrt(rowSums(
    (pixels[pairs[at, 1], ] - pixels[pairs[at, 2], ])^2
  ))
}
saveRDS(
  list(
    graph = graph_start$fgraph,
    init = graph_start$embedding,
    meta = meta,
    neighbors = idx[, -1],
    targets = targets,
    pairs = pairs,
    pixel_distance = pixel_distance,
    source_digest = mnist$data_digest
  ),
  file.path(out, "inputs.rds")
)
