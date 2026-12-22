test_that("squared self-distances are exactly zero", {
  # Matrix multiplication can leave a small positive diagonal on some BLAS
  # implementations. Self-distances are structurally zero, not approximate.
  Y <- iris10_Y
  Y[2, 1] <- Y[2, 1] + .Machine$double.eps^(1 / 3)

  expect_equal(diag(safe_dist2(Y)), rep(0, nrow(Y)), tolerance = 0)
})

test_that("repeat and step messages follow the fit's verbosity", {
  args <- list(X = iris10, perplexity = 3, max_iter = 2, epoch_callback = FALSE)
  repeats <- function(...) smallvis_rep(nrep = 1, ...)
  steps <- function(...) smallvis_perpstep(step_iter = 1, ...)
  expect_silent(do.call(repeats, c(args, list(verbose = FALSE))))
  expect_silent(do.call(steps, c(args, list(verbose = FALSE))))
  for (settings in list(args, c(args, list(verbose = TRUE)))) {
    starts <- capture.output(
      invisible(do.call(repeats, settings)),
      type = "message"
    )
    expect_true(any(grepl("Starting embedding # 1 of 1", starts)))
    expect_true(any(grepl("Initializing from random Gaussian", starts)))
    perps <- capture.output(
      invisible(do.call(steps, settings)),
      type = "message"
    )
    expect_true(any(grepl("Optimizing at step perplexity 4", perps)))
    expect_true(any(grepl("Optimizing at target perplexity 3", perps)))
  }
})
