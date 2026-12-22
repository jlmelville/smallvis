fft_largevis <- function(
  perplexity,
  inp_kernel = "nngaussian",
  symmetrize = "symmetric",
  gamma = 1,
  gr_eps = 0.1,
  normalize = TRUE,
  eps = .Machine$double.eps,
  row_weight = NULL,
  n_threads = 0,
  nn = "approximate",
  fft_backend = "stats",
  grid_interval = 1,
  fft_reuse = NULL
) {
  fft <- fft_settings(fft_backend, grid_interval, n_threads, fft_reuse)
  cost <- bhlargevis(
    perplexity,
    inp_kernel,
    symmetrize,
    gamma,
    gr_eps,
    normalize,
    eps,
    row_weight,
    n_threads,
    theta = 0,
    nn = nn
  )
  fft_bernoulli_cost(cost, fft, "largevis", eps, gr_eps, gamma, n_threads)
}

fft_tumap <- function(
  perplexity,
  inp_kernel = "nngaussian",
  symmetrize = "umap",
  gr_eps = 0.1,
  eps = .Machine$double.eps,
  row_weight = NULL,
  n_threads = 0,
  nn = "approximate",
  fft_backend = "stats",
  grid_interval = 1,
  fft_reuse = NULL
) {
  fft <- fft_settings(fft_backend, grid_interval, n_threads, fft_reuse)
  cost <- bhtumap(
    perplexity,
    inp_kernel,
    symmetrize,
    gr_eps,
    eps,
    row_weight,
    n_threads,
    theta = 0,
    nn = nn
  )
  fft_bernoulli_cost(cost, fft, "tumap", eps, gr_eps, 1, n_threads)
}

fft_umap <- function(
  perplexity,
  inp_kernel = "skd",
  symmetrize = "umap",
  spread = 1,
  min_dist = 0.001,
  gr_eps = 0.1,
  eps = .Machine$double.eps,
  row_weight = NULL,
  n_threads = 0,
  nn = "approximate",
  fft_backend = "stats",
  grid_interval = 1,
  fft_reuse = NULL,
  negative_sample_rate = NULL
) {
  fft <- fft_settings(fft_backend, grid_interval, n_threads, fft_reuse)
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
    theta = 0,
    nn = nn,
    negative_sample_rate = negative_sample_rate
  )
  method <- if (is.null(negative_sample_rate)) "umap" else "sampled_umap"
  fft_bernoulli_cost(cost, fft, method, eps, gr_eps, 1, n_threads)
}

fft_bernoulli_cost <- function(
  cost,
  fft,
  method,
  eps,
  gr_eps,
  gamma,
  n_threads
) {
  exact_score <- cost$pfn
  exact_gradient <- cost$gr
  is_umap <- method %in% c("umap", "sampled_umap")
  workspace <- if (is_umap && fft$backend == "zufft") zufft_workspace_cpp()
  stabilization <- switch(
    method,
    largevis = gr_eps,
    sampled_umap = 0.001,
    gr_eps + eps
  )
  evaluate <- function(cost, Y, gradient) {
    a <- if (is_umap) cost$a else 1
    b <- if (is_umap) cost$b else 1
    # On a fine grid the stabilized force is already smooth at grid scale.
    fine_width <- 0.1 * min(sqrt(stabilization), a^(-0.5 / b))
    native <- gradient && !is.null(workspace)
    grid <- if (native) {
      zufft_umap_field_cpp(
        workspace,
        Y,
        fft$grid_interval,
        fft_fast_boxes,
        a,
        b,
        stabilization,
        fine_width,
        max(1L, n_threads)
      )
    } else {
      fft_sne_grid(Y, fft$grid_interval)
    }
    if (is.null(grid)) {
      fn <- if (gradient) exact_gradient else exact_score
      return(fn(cost, Y))
    }
    if (native) {
      force <- grid$force
      radius <- grid$radius
      mass <- 0
    } else {
      # The log-complement objective is sharper than the stabilized force.
      radius <- (if (gradient) 1.5 else 2) * grid$width
      if (gradient && grid$width <= fine_width) {
        radius <- 0
      }
      kernel <- fft_bernoulli_grid_cpp(
        grid$d2,
        method,
        eps,
        gr_eps,
        a,
        b,
        radius,
        gradient,
        n_threads
      )
      convolve <- fft_grid_convolver(grid, fft$transform, mass_only = !gradient)
      fields <- convolve(kernel, if (gradient) 1:3 else 1L)
      force <- if (gradient) fft_grid_force(grid, fields) else NULL
      mass <- if (gradient) {
        0
      } else {
        sum(fields[, 1L] - fft_self_mass(grid, kernel))
      }
    }
    bernoulli_finish(
      cost,
      Y,
      force,
      mass,
      method,
      eps,
      gr_eps,
      a,
      b,
      gamma,
      radius,
      n_threads
    )
  }
  if (!is.null(exact_score)) {
    cost$pfn <- function(cost, Y) evaluate(cost, Y, gradient = FALSE)
  }
  cost$gr <- function(cost, Y) evaluate(cost, Y, gradient = TRUE)
  use_repulsion_cost(cost, fft)
}


# Combine the all-pairs field or score with exact sparse-edge contributions.
bernoulli_finish <- function(
  cost,
  Y,
  force,
  mass,
  method,
  eps,
  gr_eps,
  a,
  b,
  gamma,
  radius,
  n_threads
) {
  P <- cost$P
  result <- bernoulli_finish_cpp(
    P@i,
    P@p,
    P@x,
    Y,
    force,
    mass,
    method,
    eps,
    gr_eps,
    a,
    b,
    gamma,
    radius,
    n_threads,
    cost$head_weight
  )
  if (!is.null(force)) {
    cost$G <- 4 * result
  } else {
    cost$pcost <- if (method == "largevis") -result else cost$Cp - result
  }
  cost
}
