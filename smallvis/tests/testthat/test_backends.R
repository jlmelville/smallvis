test_that("ordinary, repeated and stepped fits default to serial native calibration", {
  native <- find_beta_cpp
  threads <- numeric()
  local_mocked_bindings(find_beta_cpp = function(..., n_threads) {
    threads <<- c(threads, n_threads)
    native(..., n_threads = n_threads)
  })
  fit <- function(fun, ...) {
    threads <<- numeric()
    set.seed(34)
    fun(
      X = iris10,
      perplexity = 3,
      max_iter = 6,
      opt = list("adam", eta = 0.01),
      epoch_callback = FALSE,
      verbose = FALSE,
      ...
    )
  }
  for (fun in list(
    smallvis,
    function(...) smallvis_rep(nrep = 2, ...),
    function(...) smallvis_perpstep(step_iter = 2, ...)
  )) {
    default <- fit(fun)
    expect_gt(length(threads), 0)
    expect_true(all(threads == 0))
    expect_identical(fit(fun, use_cpp = TRUE, n_threads = 0), default)
    reference <- fit(fun, use_cpp = FALSE)
    expect_length(threads, 0)
    expect_true(all(is.finite(reference)))
  }
})

test_that("R and native backends agree on short dense optimizations", {
  X <- matrix(sin(seq_len(144)^2), 24, 6)
  Y <- cbind(sin(1:24), cos(1:24))
  run <- function(method, use_cpp) {
    smallvis(
      X,
      method = method,
      perplexity = 4,
      scale = FALSE,
      Y_init = Y,
      opt = list("adam", eta = 0.01),
      max_iter = 6,
      tol = 0,
      epoch_callback = FALSE,
      verbose = FALSE,
      use_cpp = use_cpp,
      ret_extra = c("P", "perplexity_fallback_rows")
    )
  }
  for (method in c("tsne", "ssne", "mmds", "ee", "umap", "jssne")) {
    r <- run(method, FALSE)
    cpp <- run(method, TRUE)
    expect_equal(cpp$iter, 6, info = method)
    expect_equal(r$iter, cpp$iter, info = method)
    expect_identical(cpp$perplexity_fallback_rows, r$perplexity_fallback_rows)
    expect_equal(cpp$P, r$P, tolerance = 1e-4, info = method)
    expect_equal(cpp$Y, r$Y, tolerance = 1e-4, info = method)
    expect_equal(cpp$costs, r$costs, tolerance = 1e-4, info = method)
  }
})
