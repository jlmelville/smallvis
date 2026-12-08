# Run from the repository root.
fashion <- "--fashion" %in% commandArgs(TRUE)
dataset <- if (fashion) "fashion" else "mnist"
out <- file.path("benchmarks/ibumap/cache", paste0(dataset, "-grid"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
data_dir <- Sys.getenv("MNIST_DATA_DIR", "~/dev/datasets")
source_name <- if (fashion) "fashion-mnist" else "mnist"
source_file <- file.path(
  data_dir,
  "r",
  paste0(source_name, "-snedata-0.0.0.9004.rds")
)
cache <- readRDS(source_file)
payload <- if (fashion) cache$fashion else cache$payload
pixels <- payload$data
meta <- payload$meta
n <- nrow(pixels)
target <- read.csv(file.path(data_dir, "data", paste0(dataset, "-target.csv")))
stopifnot(
  identical(dim(pixels), c(70000L, 784L)),
  nrow(meta) == n,
  identical(target$index, seq_len(n) - 1L),
  identical(as.character(meta$label), as.character(target$class))
)
read_nn <- function(kind) {
  file <- paste0(dataset, ".16.euclidean.exact.torchknn.", kind, ".csv")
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
self_corrected <- sum(dist[, 1] != 0)
dist[, 1] <- 0
set.seed(42)
audit <- sample.int(n, 128)
for (j in c(2, 9, 15, 16)) {
  actual <- sqrt(rowSums((pixels[audit, ] - pixels[idx[audit, j], ])^2))
  # The cached float32 distances can lose precision on close Fashion-MNIST neighbors.
  tolerance <- if (fashion) 0.01 + 2e-5 * actual else 0.01
  stopifnot(all(abs(actual - dist[audit, j]) < tolerance))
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
    source_digest = cache$data_digest,
    self_corrected = self_corrected
  ),
  file.path(out, "inputs.rds")
)
