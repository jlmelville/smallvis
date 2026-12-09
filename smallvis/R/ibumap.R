# Synchronous layout from a sparse UMAP graph. The edge calendar and FFT
# workspace belong to a single optimization, including in repeated fits.
ibumap <- function(
  perplexity,
  inp_kernel = "skd",
  nn = "approximate",
  repulsion = c("fft", "exact"),
  repulsion_schedule = c("constant", "event"),
  fft_backend = "stats",
  a = 1.57694346046584,
  b = 0.8950608779639974,
  repulsion_strength = 1,
  negative_sample_rate = 5,
  n_threads = 0,
  kernel = c("umap", "cauchy-odds")
) {
  kernel <- match.arg(kernel)
  cauchy_odds <- kernel == "cauchy-odds"
  if (cauchy_odds && missing(negative_sample_rate)) {
    negative_sample_rate <- 20
  }
  repulsion <- match.arg(repulsion)
  schedule <- match.arg(repulsion_schedule)
  for (v in list(a, b, negative_sample_rate, repulsion_strength)) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0) {
      stop(
        "ibUMAP curve parameters and weights must be finite nonnegative scalars"
      )
    }
  }
  if (a == 0 || b == 0) {
    stop("a and b must be positive")
  }
  init <- bh_sparse_init(
    perplexity,
    inp_kernel,
    "umap",
    FALSE,
    n_threads,
    nn,
    row_normalize = FALSE,
    kernels = "skd"
  )
  workers <- max(1L, as.integer(n_threads))
  bilinear <- identical(fft_backend, "zufft-bilinear")
  if (bilinear) {
    fft_backend <- "zufft"
  }
  if (repulsion == "fft") {
    transform <- fft_settings(fft_backend, 1, workers)$transform
  }
  step <- function(opt, cost_fn, Y, iter) {
    if (iter == 1L) {
      opt$state <- ibumap_graph(cost_fn$P, cost_fn$budget)
      if (repulsion == "fft" && fft_backend == "zufft") {
        opt$workspace <- ibumap_zufft_workspace_cpp(
          a,
          b,
          repulsion_strength,
          workers,
          cauchy_odds
        )
      }
      if (opt$use_momentum) opt$zero <- matrix(0, nrow(Y), 2L)
    }
    state <- opt$state
    alpha <- opt$eta * (1 - max(0, iter - 2L) / cost_fn$budget)
    attraction <- ibumap_attraction_cpp(
      state$p,
      state$tails,
      Y,
      state$period,
      state$due,
      iter - 1L,
      alpha,
      a,
      b,
      workers,
      cauchy_odds
    )
    field <- if (repulsion == "fft") {
      ibumap_fft(
        Y,
        a,
        b,
        repulsion_strength,
        transform,
        opt$workspace,
        bilinear,
        cauchy_odds
      )
    } else {
      ibumap_direct(Y, a, b, repulsion_strength, cauchy_odds)
    }
    degree <- if (schedule == "constant") state$degree else attraction$active
    update <- ibumap_update_cpp(
      if (opt$use_momentum) opt$zero else Y,
      attraction$displacement,
      field,
      degree,
      state$damping,
      alpha,
      negative_sample_rate
    )
    if (opt$use_momentum) {
      # The scheduled displacement already includes the learning rate.
      eta <- opt$eta
      opt$eta <- 1
      opt <- opt$upd(opt, cost_fn, Y, iter, -update)
      opt$eta <- eta
      update <- Y + opt$uY
    }
    list(opt = opt, cost_fn = cost_fn, Y = update)
  }
  list(
    ndim = 2,
    gradient_only = TRUE,
    step = step,
    export = cost_export,
    init = function(cost, X, max_iter, verbose, ret_extra) {
      cost <- init(cost, X, max_iter, verbose, ret_extra)
      cost$budget <- max_iter
      cost
    }
  )
}

ibumap_graph <- function(graph, n_epochs) {
  graph <- fuzzy_graph(graph)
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

ibumap_kernel <- function(s, a, b, gamma, cauchy_odds = FALSE) {
  if (cauchy_odds) {
    return(2 * gamma / ((1 + s) * (2 + s)))
  }
  pmin(2 * gamma * b / ((0.001 + s) * (1 + a * s^b)), 4)
}

ibumap_direct <- function(Y, a, b, gamma, cauchy_odds = FALSE) {
  field <- matrix(0, nrow(Y), 2L)
  for (i in seq_len(nrow(Y))) {
    dx <- Y[i, 1L] - Y[, 1L]
    dy <- Y[i, 2L] - Y[, 2L]
    k <- ibumap_kernel(dx^2 + dy^2, a, b, gamma, cauchy_odds)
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
  bilinear = FALSE,
  cauchy_odds = FALSE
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
  kernel <- ibumap_kernel(
    outer(offsets^2, offsets^2, "+"),
    a,
    b,
    gamma,
    cauchy_odds
  )
  # The middle row and column are the unused padding at lag +/-boxes.
  kernel[boxes + 1L, ] <- kernel[, boxes + 1L] <- 0
  convolve <- fft_grid_convolver(grid, transform, mass_only = FALSE)
  fft_grid_force(grid, convolve(kernel, 1:3))
}


# create_cost also accepts an unambiguous prefix of a method name.
is_ibumap_method <- function(method) {
  if (is.function(method) || !length(method)) {
    return(FALSE)
  }
  name <- method[[1L]]
  is.character(name) &&
    length(name) == 1L &&
    !is.na(name) &&
    nzchar(name) &&
    startsWith("ibumap", tolower(name))
}
