check_mutual_theta <- function(theta) {
  if (
    !is.numeric(theta) ||
      is.complex(theta) ||
      length(theta) != 1L ||
      !is.finite(theta) ||
      theta < 0
  ) {
    stop("Mutual tree theta must be finite and nonnegative")
  }
}

check_mutual_count <- function(value, name, minimum) {
  if (
    !is.numeric(value) ||
      length(value) != 1L ||
      !is.finite(value) ||
      value < minimum ||
      value > .Machine$integer.max ||
      value != trunc(value)
  ) {
    range <- if (minimum == 0L) "nonnegative" else "positive"
    stop(name, " must be a ", range, " integer")
  }
}

mutual_settings <- function(theta, n_threads) {
  check_mutual_theta(theta)
  list(
    repulsion = "mutual",
    label = "Mutual tree",
    sums = function(Y, mass_only = FALSE) {
      mutual_cauchy_cpp(Y, theta, mass_only, n_threads)
    }
  )
}

mutual_tsne <- function(
  perplexity,
  inp_kernel = "nngaussian",
  nn = "approximate",
  eps = .Machine$double.eps,
  n_threads = 0,
  theta = 0.35,
  rebuild_interval = 1L
) {
  check_mutual_count(rebuild_interval, "rebuild_interval", 1L)
  cost <- cauchy_tsne_cost(
    perplexity,
    inp_kernel,
    nn,
    eps,
    n_threads,
    mutual_settings(theta, n_threads)
  )
  with_mutual_refits(cost, rebuild_interval, theta, n_threads, eps)
}

with_mutual_refits <- function(
  cost,
  rebuild_interval,
  theta,
  n_threads,
  eps,
  fft = NULL
) {
  if (rebuild_interval == 1L) {
    return(cost)
  }
  cost$gradient_only <- TRUE
  cost$gr <- function(cost, Y) {
    sums <- if (!is.null(fft)) fft(Y, use_fallback = FALSE)
    if (is.null(sums)) {
      # Prepared input can be shared by multiple starts. Each fit gets its
      # own tree on its first gradient, after input preparation.
      if (is.null(cost$mutual_workspace)) {
        cost$mutual_workspace <- mutual_workspace_cpp(rebuild_interval)
      }
      sums <- mutual_cauchy_cpp(
        Y,
        theta,
        FALSE,
        n_threads,
        cost$mutual_workspace
      )
    } else {
      # Start a fresh tree cycle if a later gradient switches back.
      cost$mutual_workspace <- NULL
    }
    cauchy_tsne_gradient(cost, Y, sums, eps, n_threads)
  }
  cost
}

mutual_tee <- function(
  perplexity,
  inp_kernel = "nngaussian",
  symmetrize = "symmetric",
  lambda = 0.01,
  eps = .Machine$double.eps,
  n_threads = 0,
  nn = "approximate",
  theta = 0.35
) {
  cauchy_tee_cost(
    perplexity,
    inp_kernel,
    symmetrize,
    lambda,
    eps,
    n_threads,
    nn,
    mutual_settings(theta, n_threads)
  )
}

mutual_jssne <- function(
  perplexity,
  inp_kernel = "nngaussian",
  symmetrize = "symmetric",
  eps = .Machine$double.eps,
  n_threads = 0,
  nn = "approximate",
  theta = 0.35
) {
  sparse_divergence_cost(
    "jssne",
    perplexity,
    inp_kernel,
    symmetrize,
    n_threads,
    nn,
    eps = eps,
    engine = mutual_settings(theta, n_threads)
  )
}

mutual_hlsne <- function(
  perplexity,
  inp_kernel = "nngaussian",
  n_threads = 0,
  nn = "approximate",
  theta = 0.35
) {
  sparse_divergence_cost(
    "hlsne",
    perplexity,
    inp_kernel,
    "symmetric",
    n_threads,
    nn,
    engine = mutual_settings(theta, n_threads)
  )
}

mutual_chsne <- function(
  perplexity,
  inp_kernel = "nngaussian",
  symmetrize = "symmetric",
  n_threads = 0,
  nn = "approximate",
  theta = 0.35
) {
  sparse_divergence_cost(
    "chsne",
    perplexity,
    inp_kernel,
    symmetrize,
    n_threads,
    nn,
    engine = mutual_settings(theta, n_threads)
  )
}

mutual_umap <- function(
  perplexity,
  inp_kernel = "skd",
  symmetrize = "umap",
  spread = 1,
  min_dist = 0.001,
  gr_eps = 0.1,
  eps = 1e-9,
  row_weight = NULL,
  n_threads = 0,
  theta = 0.5,
  nn = "approximate",
  negative_sample_rate = NULL,
  rebuild_interval = 1L,
  refit_after = 100L
) {
  check_mutual_theta(theta)
  check_mutual_count(rebuild_interval, "rebuild_interval", 1L)
  check_mutual_count(refit_after, "refit_after", 0L)
  cost <- bhumap(
    perplexity,
    inp_kernel,
    symmetrize,
    spread,
    min_dist,
    gr_eps,
    eps,
    row_weight,
    n_threads,
    theta,
    nn,
    negative_sample_rate
  )
  sampled <- !is.null(negative_sample_rate)
  method <- if (sampled) "sampled_umap" else "umap"
  stabilization <- if (sampled) 0.001 else eps + gr_eps
  evaluate <- function(cost, Y, gradient) {
    if (gradient && rebuild_interval > 1L && is.null(cost$mutual_workspace)) {
      cost$mutual_workspace <- mutual_workspace_cpp(
        rebuild_interval,
        umap = TRUE,
        refit_after = refit_after
      )
    }
    field <- mutual_umap_field_cpp(
      Y,
      theta,
      n_threads,
      cost$a,
      cost$b,
      stabilization,
      eps,
      gradient,
      cost$mutual_workspace
    )
    bernoulli_finish(
      cost,
      Y,
      if (gradient) field else NULL,
      if (gradient) 0 else field,
      method,
      eps,
      gr_eps,
      cost$a,
      cost$b,
      1,
      0,
      n_threads
    )
  }
  cost$gr <- function(cost, Y) evaluate(cost, Y, TRUE)
  if (!sampled) {
    cost$pfn <- function(cost, Y) evaluate(cost, Y, FALSE)
  }
  cost$repulsion <- "mutual"
  cost$gradient_only <- cost$gradient_only || theta > 0 || rebuild_interval > 1L
  cost
}
