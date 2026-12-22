test_that("the default callback plots with the public vizier interface", {
  plot_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(plot_file)
  on.exit(
    {
      grDevices::dev.off()
      unlink(plot_file)
    },
    add = TRUE
  )

  for (X in list(iris[1:10, ], iris10, stats::dist(iris10))) {
    res <- smallvis(
      X,
      Y_init = iris10_Y,
      perplexity = 5,
      max_iter = 2,
      epoch = 1,
      n_threads = 1,
      verbose = FALSE
    )

    expect_equal(dim(res), c(10L, 2L), info = class(X)[1])
  }
})

test_that("epoch callbacks receive the requested prefix at initialization", {
  initial <- function(cb, compute = FALSE) {
    smallvis(
      iris10,
      Y_init = iris10_Y,
      perplexity = 5,
      max_iter = 0,
      verbose = FALSE,
      epoch_callback = cb,
      iter0_cost = compute,
      ret_extra = compute
    )
  }
  seen <- NULL
  initial(function(Y) seen <<- Y)
  expect_equal(seen, iris10_Y)
  initial(function(Y, iter) seen <<- iter)
  expect_equal(seen, 0)
  initial(function(Y, iter, cost) seen <<- cost)
  expect_true(is.na(seen))
  initial(function(Y, iter, cost, model) seen <<- list(cost, model), TRUE)
  expect_true(is.finite(seen[[1]]))
  expect_true(is.list(seen[[2]]))
  initial(function(Y, iter, cost, model, opt) seen <<- opt)
  expect_true(is.function(seen$upd))
  initial(function(Y, ...) seen <<- list(...))
  expect_equal(seen, list(0))

  for (bad in list(
    NA,
    c(FALSE, TRUE),
    "plot",
    function() NULL,
    function(a, b, c, d, e, f) NULL
  )) {
    expect_error(initial(bad), "epoch_callback")
  }
})

test_that("invalid initial coordinates give a concise runner error", {
  err <- expect_error(
    smallvis(
      iris10,
      Y_init = iris10_Y[-1, ],
      perplexity = 5,
      verbose = FALSE,
      epoch_callback = FALSE
    ),
    "Y_init matrix"
  )
  expect_null(conditionCall(err))
})
