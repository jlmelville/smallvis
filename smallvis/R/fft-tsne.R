# Piecewise interpolation of the Cauchy kernel and its square, as in
# Linderman et al. (2019), doi:10.1038/s41592-018-0308-4.
fft_tsne <- function(
  perplexity,
  inp_kernel = "nngaussian",
  nn = "approximate",
  eps = .Machine$double.eps,
  n_threads = 0,
  fft_backend = "stats",
  grid_interval = 1,
  fft_reuse = NULL,
  fft_kernel_cache = FALSE,
  fft_normalization = "parseval"
) {
  check_fft_kernel_cache(fft_kernel_cache)
  three_field <- tsne_three_field(fft_normalization)
  if (!missing(fft_normalization) && !identical(fft_backend, "zufft")) {
    stop("fft_normalization requires fft_backend = 'zufft'")
  }
  if (fft_kernel_cache && !identical(fft_backend, "zufft")) {
    stop("fft_kernel_cache = TRUE requires fft_backend = 'zufft'")
  }
  engine <- fft_settings(fft_backend, grid_interval, n_threads, fft_reuse)
  if (fft_backend == "zufft") {
    engine$sums <- zufft_tsne_sums(
      grid_interval,
      n_threads,
      fft_reuse,
      fft_kernel_cache = fft_kernel_cache,
      three_field = three_field
    )
  }
  cauchy_tsne_cost(
    perplexity,
    inp_kernel,
    nn,
    eps,
    n_threads,
    engine
  )
}

hybrid_tsne <- function(
  perplexity,
  inp_kernel = "nngaussian",
  nn = "approximate",
  eps = .Machine$double.eps,
  n_threads = 0,
  theta = 0.35,
  grid_interval = 1,
  fft_reuse = NULL,
  fft_kernel_cache = FALSE,
  fft_normalization = "parseval",
  rebuild_interval = 1L,
  repulsion_reuse = FALSE
) {
  if (
    !is.logical(repulsion_reuse) ||
      length(repulsion_reuse) != 1L ||
      is.na(repulsion_reuse)
  ) {
    stop("repulsion_reuse must be TRUE or FALSE")
  }
  check_mutual_count(rebuild_interval, "rebuild_interval", 1L)
  check_fft_kernel_cache(fft_kernel_cache)
  three_field <- tsne_three_field(fft_normalization)
  check_fft_grid_options(grid_interval, fft_reuse)
  tree <- mutual_settings(theta, n_threads)
  fft <- NULL
  if (requireNamespace("zufft", quietly = TRUE)) {
    fft <- zufft_tsne_sums(
      grid_interval,
      n_threads,
      fft_reuse,
      tree$sums,
      fft_kernel_cache,
      three_field
    )
  }
  sums <- if (is.null(fft)) tree$sums else fft
  cost <- cauchy_tsne_cost(
    perplexity,
    inp_kernel,
    nn,
    eps,
    n_threads,
    list(repulsion = "hybrid", label = "Hybrid", sums = sums)
  )
  cost <- with_mutual_refits(cost, rebuild_interval, theta, n_threads, eps, fft)
  if (repulsion_reuse) with_tsne_reuse(cost, n_threads) else cost
}

# Wrap the chosen full gradient so only refreshes advance the hybrid solver
# and its tree cycle. The cost list is private to each optimization run.
with_tsne_reuse <- function(cost, n_threads) {
  full_gradient <- cost$gr
  exaggerate <- cost$exaggerate
  cost$tsne_reuse <- list(updates = 0L, period = 3L, left = 0L)
  cost$exaggerate <- function(cost, exaggeration_factor) {
    cost <- exaggerate(cost, exaggeration_factor)
    updates <- cost$tsne_reuse$updates
    # Only the initial exaggeration starts before the first gradient.
    period <- if (updates == 0L) 2L else 3L
    cost$tsne_reuse <- list(updates = updates, period = period, left = 0L)
    cost
  }
  cost$gr <- function(cost, Y) {
    state <- cost$tsne_reuse
    state$updates <- state$updates + 1L
    if (state$left == 0L) {
      if (state$updates > 20L) {
        state$left <- state$period - 1L
      }
      cost$tsne_reuse <- state
      return(full_gradient(cost, Y))
    }
    P <- cost$P
    edges <- tsne_graph_forces_cpp(P@i, P@p, P@x, Y, n_threads, state$inverse_z)
    cost$G <- 4 * (edges$combined - state$remainder)
    state$left <- state$left - 1L
    cost$tsne_reuse <- state
    cost
  }
  cost
}

tsne_three_field <- function(fft_normalization) {
  if (
    !is.character(fft_normalization) ||
      length(fft_normalization) != 1L ||
      !fft_normalization %in% c("parseval", "three-field")
  ) {
    stop("fft_normalization must be 'parseval' or 'three-field'")
  }
  fft_normalization == "three-field"
}

check_fft_kernel_cache <- function(fft_kernel_cache) {
  if (
    !is.logical(fft_kernel_cache) ||
      length(fft_kernel_cache) != 1L ||
      is.na(fft_kernel_cache)
  ) {
    stop("fft_kernel_cache must be TRUE or FALSE")
  }
}

# Each fit owns its buffers and optional kernel spectra.
zufft_tsne_sums <- function(
  grid_interval,
  n_threads,
  fft_reuse,
  mutual = NULL,
  fft_kernel_cache = FALSE,
  three_field = FALSE
) {
  workspace <- zufft_workspace_cpp(fft_kernel_cache, three_field)
  workers <- max(1L, n_threads)
  reuse <- is.null(fft_reuse) || isTRUE(fft_reuse)
  hybrid <- !is.null(mutual)
  function(Y, mass_only = FALSE, use_fallback = TRUE) {
    result <- zufft_tsne_sums_cpp(
      workspace,
      Y,
      grid_interval,
      fft_fast_boxes,
      workers,
      mass_only,
      reuse,
      hybrid
    )
    if (is.null(result) && use_fallback) mutual(Y, mass_only) else result
  }
}

cauchy_tsne_cost <- function(
  perplexity,
  inp_kernel,
  nn,
  eps,
  n_threads,
  engine
) {
  label <- engine$label
  if (
    !is.character(inp_kernel) ||
      length(inp_kernel) != 1L ||
      !inp_kernel %in% c("nngaussian", "knn")
  ) {
    stop(label, " t-SNE requires inp_kernel = 'nngaussian' or 'knn'")
  }
  nn <- match.arg(nn, c("approximate", "exact"))
  if (
    !is.numeric(n_threads) ||
      length(n_threads) != 1L ||
      !is.finite(n_threads) ||
      n_threads < 0 ||
      n_threads > .Machine$integer.max ||
      n_threads != trunc(n_threads)
  ) {
    stop("n_threads must be a nonnegative integer")
  }
  if (
    !is.numeric(eps) ||
      is.complex(eps) ||
      length(eps) != 1L ||
      !is.finite(eps) ||
      eps < 0
  ) {
    stop(label, " t-SNE requires finite nonnegative eps")
  }
  cost <- sparse_tsne_cost(
    perplexity,
    inp_kernel,
    nn,
    n_threads,
    eps,
    pfn = function(cost, Y) {
      Z <- engine$sums(Y, mass_only = TRUE)$Z
      P <- cost$P
      cost$pcost <- cost$plogp +
        cauchy_edge_loss_cpp(P@i, P@p, P@x, Y, log(Z + eps), n_threads)
      cost
    },
    gr = function(cost, Y) {
      sums <- engine$sums(Y)
      cauchy_tsne_gradient(cost, Y, sums, eps, n_threads)
    }
  )
  use_repulsion_cost(cost, engine)
}

cauchy_tsne_gradient <- function(cost, Y, repulsion, eps, n_threads) {
  P <- cost$P
  denom <- repulsion$Z + eps
  if (!is.null(cost$tsne_reuse) && cost$tsne_reuse$left > 0L) {
    # Keep the full solver's gradient on refresh. On intervening updates
    # replace just the graph contribution at the same normalization.
    edges <- tsne_graph_forces_cpp(P@i, P@p, P@x, Y, n_threads)
    cost$tsne_reuse$inverse_z <- 1 / denom
    cost$tsne_reuse$remainder <- (repulsion$force - edges$repulsion) / denom
    attraction <- edges$attraction
  } else {
    attraction <- sne_sparse_attraction_cpp(P@i, P@p, P@x, Y, n_threads)
  }
  cost$G <- 4 * (attraction - repulsion$force / denom)
  cost
}
