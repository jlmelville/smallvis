# Run once per dataset from the repository root.
dataset <- match.arg(commandArgs(TRUE)[1], c("mnist", "fashion"))
data_dir <- Sys.getenv("MNIST_DATA_DIR", "~/dev/datasets")
out <- file.path("benchmarks/tsne-parseval/cache", dataset)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
name <- if (dataset == "mnist") "mnist" else "fashion-mnist"
file <- file.path(data_dir, "r", paste0(name, "-snedata-0.0.0.9004.rds"))
payload <- readRDS(file)
pixels <- if (dataset == "mnist") payload$payload$data else payload$fashion$data
stopifnot(identical(dim(pixels), c(70000L, 784L)))
set.seed(71)
pca <- prcomp(pixels[sample.int(nrow(pixels), 5000L), ], rank. = 2L)
init <- sweep(pixels %*% pca$rotation, 2L, drop(pca$center %*% pca$rotation))
init <- unname(init * (1e-4 / sd(init[, 1])))
read_nn <- function(kind) {
  file <- paste0(dataset, ".51.euclidean.exact.torchknn.", kind, ".csv")
  as.matrix(data.table::fread(
    file.path(data_dir, "nn", file),
    header = FALSE,
    select = 1:46,
    nThread = 1L
  ))
}
idx <- read_nn("idx") + 1L
stopifnot(all(idx[, 1] == seq_len(nrow(init))), all(idx == floor(idx)))
storage.mode(idx) <- "integer"
neighbors <- list(idx = idx[, -1], dist = read_nn("dist")[, -1] / 255)
saveRDS(
  list(init = init, neighbors = neighbors),
  file.path(out, "inputs.rds"),
  compress = FALSE
)
