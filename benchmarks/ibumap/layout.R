args <- commandArgs(trailingOnly = TRUE)
cache <- args[1L]
bridge <- args[2L]
schedule <- args[3L]
.libPaths(c(file.path(cache, "rlib"), .libPaths()))
library(smallvis)
library(Matrix)
n <- 70000L
read_array <- function(name, what, count, size = 4L) {
  readBin(file.path(bridge, name), what, count, size = size, endian = "little")
}
# The Python bridge writes CSR rows. With symmetric weights these are also
# CSC columns, already in the sorted order used by the optimizer.
p <- read_array("p", "integer", n + 1L)
nnz <- p[n + 1L]
g <- methods::new(
  "dgCMatrix",
  Dim = c(n, n),
  p = p,
  i = read_array("indices", "integer", nnz),
  x = read_array("weight", "numeric", nnz)
)
Y <- matrix(read_array("init", "numeric", 2L * n), n, 2L)
a <- as.numeric(args[4L])
b <- as.numeric(args[5L])
gc()
elapsed <- system.time(
  result <- smallvis(
    g,
    inp_kernel = "precomputed",
    Y_init = Y,
    max_iter = 200L,
    method = list(
      "ibumap",
      repulsion_schedule = schedule,
      fft_backend = args[6L],
      a = a,
      b = b
    ),
    epoch_callback = FALSE,
    verbose = FALSE
  )
)[["elapsed"]]
stopifnot(all(is.finite(result)), identical(dim(result), c(n, 2L)))
writeBin(
  as.double(result),
  file.path(bridge, "result"),
  size = 8L,
  endian = "little"
)
writeLines(as.character(elapsed), file.path(bridge, "seconds"))
writeLines(capture.output(sessionInfo()), file.path(bridge, "R-session.txt"))
