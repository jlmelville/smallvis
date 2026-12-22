test_that("gmmds retains long paths even when a direct distance is shorter", {
  X <- rbind(c(0, 0), c(3, 0), c(3, 3.1))
  fit <- smallvis(
    stats::dist(X * 1e9),
    method = list("gmmds", k = 1),
    scale = FALSE,
    Y_init = X,
    max_iter = 0,
    epoch_callback = FALSE,
    verbose = FALSE,
    ret_extra = "geo"
  )
  expect_equal(fit$geo[1, 3], 6.1e9)
})

test_that("zero edges connect duplicates and only disconnected pairs are filled", {
  X <- rbind(c(0, 0), c(0, 0), c(2, 0), c(2, 3), c(90, 7), c(91, 7))
  expected <- as.matrix(stats::dist(X))
  expected[1:2, 4] <- expected[4, 1:2] <- 5
  for (input in list(X, stats::dist(X))) {
    paths <- geodesic(input, k = 1, fill = FALSE)
    expect_true(all(is.infinite(paths[1:4, 5:6])))
    expect_equal(paths[1:2, 3], c(2, 2))
    filled <- geodesic(input, k = 1)
    expect_equal(filled, expected, ignore_attr = TRUE)
    expect_identical(geodesic(input, k = 1, n_threads = 3), filled)
  }
})

test_that("a shorter indirect route replaces an existing edge", {
  D <- stats::as.dist(matrix(c(0, 2, 9, 2, 0, 3, 9, 3, 0), 3))
  expect_equal(geodesic(D, k = 2)[1, 3], 5)
  D[1] <- -1
  expect_error(geodesic(D, k = 2), "nonnegative")
})

test_that("ballmmds selects the rounded distance rank including ties and endpoints", {
  X <- cbind(c(0, 1, 2, 5, 9), 0)
  distances <- sort(as.numeric(stats::dist(X)))
  for (f in c(0, 0.25, 0.5, 1)) {
    radius <- NULL
    smallvis(
      X,
      method = list("ballmmds", f = f),
      scale = FALSE,
      Y_init = X,
      max_iter = 0,
      verbose = FALSE,
      epoch_callback = function(Y, iter, cost, model) radius <<- model$rmax
    )
    expect_equal(radius, distances[max(1, round(f * length(distances)))])
  }
})
