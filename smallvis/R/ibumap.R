#' CPU ibUMAP layout from a fixed fuzzy graph and starting coordinates
#'
#' Each epoch evaluates scheduled attraction and dense repulsion at the same
#' coordinates. Directed edge weights set sampling frequencies. The optimizer
#' dampens attraction above the 99th percentile of weighted degree and limits
#' each point's aggregate repulsive displacement to four learning-rate units.
#'
#' @param graph Symmetric sparse `Matrix` of fuzzy memberships between zero and
#'   one, with zero diagonal. Edges below the maximum weight divided by
#'   `n_epochs` are pruned. For at most ten epochs the divisor is 500 for
#'   up to 10,000 points and 200 otherwise, as in the reference optimizer.
#'   The 99th percentile of the resulting weighted degrees must be positive.
#'   An already pruned optimizer graph can be supplied directly.
#' @param init Finite numeric matrix with two columns, in graph row order.
#'   Its coordinate scale and origin are used as supplied.
#' @param n_epochs Number of complete synchronous updates.
#' @param repulsion_schedule `"constant"` uses the weighted degree of each
#'   head (ibUMAP v0.1.0). `"event"` uses its count of positive entries due
#'   this epoch (v0.2.0). Epoch 0 is purely repulsive for the constant
#'   schedule and idle for event.
#' @param repulsion `"fft"` evaluates the repulsive field on an adaptive mesh.
#'   `"direct"` sums the same capped scalar kernel over all points, taking
#'   quadratic time and linear working memory. Intended for small examples.
#' @param a,b Positive UMAP curve parameters. Defaults correspond to
#'   `min_dist = 0.1` and `spread = 1`.
#' @param learning_rate Initial learning rate.
#' @param repulsion_strength Nonnegative repulsive kernel strength (gamma).
#' @param negative_sample_rate Nonnegative repulsive weight multiplier.
#' @param fft_backend Evaluator used with `repulsion = "fft"`. The default
#'   `"stats"`, `"fftwtools"`, and `"zufft"` assign each point to a single bin.
#'   `"zufft-bilinear"` uses half the adaptive number of boxes per axis (rounded
#'   down) at each epoch. It spreads and gathers with the same bilinear weights
#'   on the four surrounding bin centers, clamping at the outer centers.
#'   `"fftwtools"` requires the fftwtools package. Both zufft modes require
#'   the zufft package and reuse their workspace and kernel spectra across epochs.
#' @param n_threads Number of workers for scheduled attraction and zufft
#'   transforms. The default is one worker. Zero also selects one worker.
#' @return An N-by-2 matrix of final coordinates in input observation order.
#' @references Chen et al. (2026), *ibUMAP: Coherent and Scalable Field
#'   Evaluation for UMAP Optimization*. <https://arxiv.org/abs/2610.01445v1>.
#' @examples
#' g <- Matrix::sparseMatrix(i = c(1, 2), j = c(2, 3), x = c(1, 0.5),
#'                           dims = c(3, 3), symmetric = TRUE)
#' ibumap(g, cbind(c(0, 0.2, 1), c(0, 1, 0)), n_epochs = 5)
#' @md
#' @export
ibumap <- function(
  graph,
  init,
  n_epochs = 200L,
  repulsion_schedule = c("constant", "event"),
  repulsion = c("fft", "direct"),
  a = 1.57694346046584,
  b = 0.8950608779639974,
  learning_rate = 1,
  repulsion_strength = 1,
  negative_sample_rate = 5,
  fft_backend = "stats",
  n_threads = 1L
) {
  schedule <- match.arg(repulsion_schedule)
  repulsion <- match.arg(repulsion)
  if (
    !is.numeric(n_threads) ||
      length(n_threads) != 1L ||
      !is.finite(n_threads) ||
      n_threads < 0 ||
      n_threads != trunc(n_threads) ||
      n_threads > .Machine$integer.max
  ) {
    stop("n_threads must be a nonnegative integer")
  }
  workers <- max(1L, as.integer(n_threads))
  for (param in c(
    "n_epochs",
    "a",
    "b",
    "learning_rate",
    "repulsion_strength",
    "negative_sample_rate"
  )) {
    v <- get(param)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0) {
      stop(param, " must be a finite nonnegative number")
    }
  }
  if (a == 0 || b == 0 || learning_rate == 0) {
    stop("a, b and learning_rate must be positive")
  }
  if (
    n_epochs < 1 ||
      n_epochs != floor(n_epochs) ||
      n_epochs > .Machine$integer.max
  ) {
    stop("n_epochs must be a positive integer")
  }
  n <- nrow(init)
  if (
    !is.matrix(init) ||
      !is.numeric(init) ||
      n < 1L ||
      ncol(init) != 2L ||
      any(!is.finite(init))
  ) {
    stop("init must be a finite numeric N-by-2 matrix")
  }
  if (!methods::is(graph, "sparseMatrix") || !all(dim(graph) == n)) {
    stop("graph must be a sparse N-by-N Matrix matching init")
  }
  state <- ibumap_graph(graph, n_epochs)
  field <- if (repulsion == "fft") {
    modes <- c("stats", "fftwtools", "zufft", "zufft-bilinear")
    if (
      !is.character(fft_backend) ||
        length(fft_backend) != 1L ||
        !fft_backend %in% modes
    ) {
      stop("fft_backend must be one of ", paste(modes, collapse = ", "))
    }
    bilinear <- fft_backend == "zufft-bilinear"
    if (bilinear) {
      fft_backend <- "zufft"
    }
    transform <- fft_settings(fft_backend, 1, workers)$transform
    workspace <- if (fft_backend == "zufft") {
      ibumap_zufft_workspace_cpp(a, b, repulsion_strength, workers)
    }
    function(Y) {
      ibumap_fft(Y, a, b, repulsion_strength, transform, workspace, bilinear)
    }
  } else {
    function(Y) ibumap_direct(Y, a, b, repulsion_strength)
  }
  Y <- init
  alpha <- learning_rate
  for (epoch in seq_len(n_epochs) - 1L) {
    attraction <- ibumap_attraction_cpp(
      state$p,
      state$tails,
      Y,
      state$period,
      state$due,
      epoch,
      alpha,
      a,
      b,
      workers
    )
    degree <- if (schedule == "constant") state$degree else attraction$active
    weight <- negative_sample_rate * degree / (2 * n)
    repel <- field(Y) * (alpha * weight)
    scale <- pmin(1, (4 * alpha) / (sqrt(rowSums(repel^2)) + 1e-12))
    Y <- Y + (attraction$displacement * state$damping + repel * scale)
    alpha <- learning_rate * (1 - epoch / n_epochs)
  }
  Y
}

ibumap_graph <- function(graph, n_epochs) {
  graph <- methods::as(
    methods::as(methods::as(graph, "dMatrix"), "generalMatrix"),
    "CsparseMatrix"
  )
  if (
    any(!is.finite(graph@x) | graph@x < 0 | graph@x > 1) ||
      any(Matrix::diag(graph) != 0) ||
      !Matrix::isSymmetric(graph, tol = 0, checkDN = FALSE)
  ) {
    stop("graph must be symmetric with zero diagonal and weights in [0, 1]")
  }
  # The production CPU calendar stores double due times, but computes the
  # expected number of draws from float32 fuzzy memberships.
  f32 <- function(x) {
    readBin(
      writeBin(as.double(x), raw(), size = 4L),
      "numeric",
      length(x),
      size = 4L
    )
  }
  divisor <- n_epochs
  if (n_epochs <= 10) {
    divisor <- if (nrow(graph) <= 10000L) 500 else 200
  }
  weight <- f32(graph@x)
  peak <- max(c(0, weight))
  weight[weight < f32(peak / divisor)] <- 0
  graph@x <- weight
  graph <- Matrix::drop0(graph)
  period <- n_epochs / f32(n_epochs * f32(graph@x / max(peak, 1e-12)))
  degree <- Matrix::colSums(graph)
  ref <- unname(stats::quantile(degree, 0.99))
  if (ref <= 0) {
    stop("the 99th percentile of weighted degree must be positive")
  }
  damping <- ifelse(degree > 0, pmin(1, sqrt(ref / pmax(degree, 1e-12))), 1)
  list(
    p = graph@p,
    tails = graph@i,
    period = period,
    due = period + 0,
    degree = degree,
    damping = damping
  )
}

ibumap_kernel <- function(s, a, b, gamma) {
  pmin(2 * gamma * b / ((0.001 + s) * (1 + a * s^b)), 4)
}

ibumap_direct <- function(Y, a, b, gamma) {
  field <- matrix(0, nrow(Y), 2L)
  for (i in seq_len(nrow(Y))) {
    dx <- Y[i, 1L] - Y[, 1L]
    dy <- Y[i, 2L] - Y[, 2L]
    k <- ibumap_kernel(dx^2 + dy^2, a, b, gamma)
    field[i, ] <- c(sum(k * dx), sum(k * dy))
  }
  field
}

ibumap_fft <- function(
  Y,
  a,
  b,
  gamma,
  transform,
  workspace = NULL,
  bilinear = FALSE
) {
  n <- nrow(Y)
  limits <- range(Y)
  span <- diff(limits)
  if (n == 1L || span == 0) {
    return(matrix(0, n, 2L))
  }
  allowed <- c(
    50,
    54,
    64,
    72,
    81,
    96,
    108,
    128,
    144,
    162,
    192,
    216,
    243,
    256,
    288,
    324,
    384,
    432,
    576,
    648,
    768,
    864,
    972,
    1152,
    1296,
    1536,
    1728,
    1944,
    2304,
    2592,
    3072,
    3456,
    3888,
    4608,
    5184,
    6144,
    6912
  )
  estimate <- floor(min(sqrt(16 * n), max(sqrt(4 * n / log(n)), 100, span)))
  boxes <- allowed[min(findInterval(estimate, allowed) + 1L, length(allowed))]
  if (bilinear) {
    boxes <- boxes %/% 2L
  }
  width <- 2^(ceiling(64 * log2(span / boxes)) / 64)
  if (!is.null(workspace)) {
    return(ibumap_zufft_field_cpp(
      workspace,
      Y,
      boxes,
      width,
      limits[1L],
      bilinear
    ))
  }
  cell <- pmin(floor((Y - limits[1L]) / width), boxes - 1L)
  # One unit charge per point, at the same bin for scatter and gather.
  S <- methods::new(
    "dgCMatrix",
    i = as.integer(cell[, 1L] + boxes * cell[, 2L]),
    p = 0:n,
    x = rep(1, n),
    Dim = as.integer(c(boxes^2, n))
  )
  grid <- list(XY = Y, S = S, nodes = rep(boxes, 2L), side = rep(2 * boxes, 2L))
  offsets <- c(0:(boxes - 1), boxes, (boxes - 1):1) * width
  kernel <- ibumap_kernel(outer(offsets^2, offsets^2, "+"), a, b, gamma)
  # The middle row and column are the unused padding at lag +/-boxes.
  kernel[boxes + 1L, ] <- kernel[, boxes + 1L] <- 0
  convolve <- fft_grid_convolver(grid, transform, mass_only = FALSE)
  fft_grid_force(grid, convolve(kernel, 1:3))
}
