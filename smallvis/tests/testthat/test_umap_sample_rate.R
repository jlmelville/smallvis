test_that("expected UMAP updates use the anchor degree and Python kernels", {
  Y <- rbind(c(0, 0), c(.001, .004), c(.1, .2), c(.1, .2), c(.25, -.1))
  g <- Matrix::sparseMatrix(
    i = c(1, 1, 2, 3),
    j = c(2, 3, 4, 4),
    x = c(.3, .8, .9, .1),
    dims = c(5, 5),
    symmetric = TRUE
  )
  P <- as.matrix(g)
  ab <- find_ab_params(spread = 1, min_dist = .1)
  diff <- lapply(seq_len(ncol(Y)), function(k) outer(Y[, k], Y[, k], "-"))
  s <- Reduce("+", lapply(diff, `^`, 2))
  u <- ab[1] * s^ab[2]
  A <- ab[2] * u / ((1 + u) * s)
  A[s == 0] <- 0
  R <- ab[2] / ((s + .001) * (1 + u))
  for (rate in c(0, 5)) {
    F <- 4 * (P * A - (rate * rowSums(P) / (2 * nrow(P))) * R)
    next_y <- Y -
      .1 * vapply(diff, function(d) rowSums(d * F), numeric(nrow(Y)))
    ref <- sweep(next_y, 2, colMeans(next_y))
    for (backend in c("exact", "bh", "fft", "mutual")) {
      method <- list(
        "umap",
        min_dist = .1,
        negative_sample_rate = rate,
        repulsion = backend
      )
      if (backend %in% c("bh", "mutual")) {
        method$theta <- 0
      }
      if (backend == "fft") {
        method$grid_interval <- .006
      }
      res <- smallvis(
        g,
        method = method,
        inp_kernel = "precomputed",
        Y_init = Y,
        opt = list("steepd", eta = .1),
        max_iter = 1,
        ret_extra = TRUE,
        epoch_callback = FALSE,
        verbose = FALSE
      )
      expect_null(res$costs)
      expect_equal(
        res$Y,
        ref,
        tolerance = if (backend == "fft") 1e-3 else 1e-13
      )
    }
  }
  expect_error(umap(15, negative_sample_rate = -1), "negative_sample_rate")
})

test_that("cost-free progress reports the gradient norm when available", {
  graph <- Matrix::sparseMatrix(i = 1:4, j = 2:5, x = 1, symmetric = TRUE)
  run <- function(method, opt, verbose = TRUE, g2tol = NULL) {
    smallvis(
      graph,
      method = method,
      inp_kernel = "precomputed",
      Y_init = cbind(1:5, sin(1:5)),
      opt = opt,
      epoch = 2,
      max_iter = 3,
      epoch_callback = FALSE,
      ret_extra = "termination_reason",
      g2tol = g2tol,
      verbose = verbose
    )
  }
  method <- list("umap", repulsion = "fft", negative_sample_rate = 5)
  opt <- list("adam", eta = 0.1, scale_grad = 0.01)
  log <- capture.output(fit <- run(method, opt), type = "message")
  reports <- sub("^.*Iteration #", "", grep("Iteration #", log, value = TRUE))
  expect_length(reports, 2)
  expect_match(reports[1], "2 ||G||2 = ", fixed = TRUE)
  expect_identical(reports[2], paste0("3 ||G||2 = ", formatC(fit$G2norm)))

  expect_silent(quiet <- run(method, opt, verbose = FALSE, g2tol = Inf))
  expect_equal(quiet$iter, 2)
  expect_identical(quiet$termination_reason, "g2tol")

  log <- capture.output(
    fit <- run("ibumap", "steepd", g2tol = Inf),
    type = "message"
  )
  expect_null(fit$G2norm)
  expect_identical(fit$termination_reason, "max_iter")
  reports <- sub("^.*Iteration #", "", grep("Iteration #", log, value = TRUE))
  expect_identical(reports, c("2", "3"))
})
