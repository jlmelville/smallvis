ib_graph_fit <- function(
  graph,
  init,
  n_epochs = 200L,
  repulsion_schedule = "constant",
  ...,
  n_threads = 1L,
  repulsion = "fft"
) {
  smallvis(
    graph,
    Y_init = init,
    max_iter = n_epochs,
    inp_kernel = "precomputed",
    method = list(
      "ibumap",
      repulsion_schedule = repulsion_schedule,
      repulsion = repulsion,
      ...
    ),
    n_threads = n_threads,
    epoch_callback = FALSE,
    verbose = FALSE
  )
}

ib_fixture <- function(schedule) {
  path <- test_path("fixtures", "ibumap")
  edges <- utils::read.csv(file.path(path, "edges.csv"))
  list(
    graph = Matrix::sparseMatrix(
      i = edges$head,
      j = edges$tail,
      x = edges$weight,
      symmetric = TRUE
    ),
    trace = utils::read.csv(file.path(path, paste0(schedule, ".csv")))
  )
}

test_that("ibUMAP fields, head weights and attraction match upstream snapshots", {
  a <- 1.57694346046584
  b <- 0.8950608779639974
  fft <- fft_settings("stats", 1, 1)$transform
  for (schedule in c("constant", "event")) {
    f <- ib_fixture(schedule)
    state <- ibumap_graph(f$graph, 6)
    for (epoch in 0:5) {
      r <- f$trace[f$trace$epoch == epoch, ]
      Y <- as.matrix(r[, c("x", "y")])
      direct <- ibumap_direct(Y, a, b, 1)
      field <- ibumap_fft(Y, a, b, 1, fft)
      expect_lt(
        max(abs(direct - as.matrix(r[, c("direct_x", "direct_y")]))),
        2e-14
      )
      expect_lt(max(abs(field - as.matrix(r[, c("fft_x", "fft_y")]))), 1e-5)
      alpha <- 1 - max(0, epoch - 1) / 6
      attr <- ibumap_attraction_cpp(
        state$p,
        state$tails,
        Y,
        state$period,
        state$due,
        epoch,
        alpha,
        a,
        b
      )
      expect_equal(attr$active, r$active)
      expect_lt(
        max(abs(attr$displacement - as.matrix(r[, c("attr_x", "attr_y")]))),
        3e-7
      )
      degree <- if (schedule == "event") attr$active else state$degree
      expect_lt(max(abs(16 * degree / 12 - r$weight)), 5e-7)
      weight <- 16 * degree / (2 * nrow(Y))
      repel <- field * (alpha * weight)
      scale <- pmin(1, 4 * alpha / (sqrt(rowSums(repel^2)) + 1e-12))
      expect_identical(
        ibumap_update_cpp(
          Y,
          attr$displacement,
          field,
          degree,
          state$damping,
          alpha,
          16
        ),
        Y + (attr$displacement * state$damping + repel * scale)
      )
    }
  }
})

test_that("zufft fields match production snapshots as the mesh changes", {
  skip_if_not_installed("zufft")
  a <- 1.57694346046584
  b <- 0.8950608779639974
  fft <- fft_settings("stats", 1, 1)$transform
  workspace <- ibumap_zufft_workspace_cpp(a, b, 1)
  for (schedule in c("constant", "event")) {
    trace <- ib_fixture(schedule)$trace
    for (epoch in 0:5) {
      r <- trace[trace$epoch == epoch, ]
      Y <- as.matrix(r[, c("x", "y")])
      field <- ibumap_fft(Y, a, b, 1, fft, workspace)
      expect_lt(max(abs(field - as.matrix(r[, c("fft_x", "fft_y")]))), 1e-5)
    }
  }
  # Width 1 on both a 50-box and a 64-box mesh. Reuse a width after
  # changing only the points, then after changing the shape and changing back.
  cloud <- function(n, span) {
    cbind(seq(0, span, length.out = n), sin(seq_len(n))^2)
  }
  small <- cloud(6, 50)
  for (Y in list(small, small + 1, cloud(192, 64), small)) {
    ref <- ibumap_fft(Y, a, b, 1, fft)
    expect_lt(max(abs(ibumap_fft(Y, a, b, 1, fft, workspace) - ref)), 1e-11)
  }
})

test_that("zufft-bilinear halves the adaptive grid before computing its width", {
  skip_if_not_installed("zufft")
  n <- 3000L
  g <- Matrix::sparseMatrix(
    i = seq_len(n - 1L),
    j = 2:n,
    x = 1,
    symmetric = TRUE
  )
  weight <- 0.02 * Matrix::colSums(g) / (2 * n)
  workspace <- ibumap_zufft_workspace_cpp(
    1.57694346046584,
    0.8950608779639974,
    1
  )
  # With the same points at two scales, the adaptive counts are 108 and 243.
  for (span in c(8, 240)) {
    Y <- cbind(seq(0, span, length.out = n), sin(seq_len(n))^2)
    boxes <- if (span == 8) 54L else 121L
    width <- 2^(ceiling(64 * log2(span / boxes)) / 64)
    field <- ibumap_zufft_field_cpp(workspace, Y, boxes, width, 0, TRUE)
    # The constant schedule's first update is repulsion only.
    displacement <- field * weight
    expect_lt(max(sqrt(rowSums(displacement^2))), 4)
    result <- ib_graph_fit(
      g,
      Y,
      n_epochs = 1,
      negative_sample_rate = 0.02,
      fft_backend = "zufft-bilinear"
    )
    expect_equal(result, Y + displacement, tolerance = 1e-13)
  }
})

for (backend in c("stats", "zufft")) {
  test_that(
    paste(backend, "reproduces all six updates under both ibUMAP schedules"),
    {
      if (backend == "zufft") {
        skip_if_not_installed("zufft")
        local_mocked_bindings(fft_grid_convolver = function(...) {
          stop("generic spread ran")
        })
      }
      # Capture the public trajectory with its six-epoch learning-rate schedule.
      observed <- list()
      fft <- ibumap_fft
      local_mocked_bindings(ibumap_fft = function(Y, ...) {
        observed[[length(observed) + 1L]] <<- Y
        fft(Y, ...)
      })
      for (schedule in c("constant", "event")) {
        f <- ib_fixture(schedule)
        r <- f$trace
        init <- as.matrix(r[r$epoch == 0, c("x", "y")])
        observed <- list()
        result <- ib_graph_fit(
          f$graph,
          init,
          6,
          schedule,
          negative_sample_rate = 16,
          fft_backend = backend
        )
        got <- do.call(rbind, c(observed[-1L], list(result)))
        expect_lt(max(abs(got - as.matrix(r[, c("next_x", "next_y")]))), 1e-4)
        if (schedule == "event") {
          expect_equal(observed[[2L]], init, ignore_attr = TRUE)
        } else {
          step <- observed[[2L]] - init
          expect_equal(max(sqrt(rowSums(step^2))), 4, tolerance = 1e-10)
        }
      }
    }
  )
}

test_that("Cauchy odds uses matched forces and a configurable negative rate", {
  graph <- Matrix::sparseMatrix(i = 1, j = 2, x = 1, symmetric = TRUE)
  # Unit separation, also one bin apart on the 50-box single-bin mesh.
  Y <- rbind(c(0, 50), c(1, 50))
  outward <- rbind(c(-1, 0), c(1, 0))
  fit <- function(epochs, ...) {
    ib_graph_fit(graph, Y, epochs, kernel = "cauchy-odds", ...)
  }
  # At s = 1 the repulsive coefficient is 1/3 and the head weight is rate/4.
  expect_equal(fit(1, repulsion = "exact"), Y + (20 / 12) * outward)
  expect_equal(fit(1, fft_backend = "stats"), Y + (20 / 12) * outward)
  expect_equal(
    fit(1, repulsion = "exact", negative_sample_rate = 10),
    Y + (10 / 12) * outward
  )
  # With repulsion disabled, the edge first attracts on the second update.
  expect_equal(
    fit(2, repulsion = "exact", negative_sample_rate = 0),
    Y - (2 / 3) * outward
  )
})

test_that("ibUMAP applies RMS scaling before the scheduled rate and momentum", {
  graph <- Matrix::sparseMatrix(i = 1, j = 2, x = 1, symmetric = TRUE)
  Y <- rbind(c(0, 0), c(4, 0))
  inward <- rbind(c(1, 0), c(-1, 0))
  for (mu in c(0, 0.4)) {
    opt <- if (mu == 0) list("steepd") else list("nag", mu = mu)
    opt$eta <- 0.5
    opt$scale_grad <- 0.1
    observed <- list()
    fit <- smallvis(
      graph,
      method = list(
        "ibumap",
        kernel = "cauchy-odds",
        repulsion = "exact",
        negative_sample_rate = 0
      ),
      inp_kernel = "precomputed",
      Y_init = Y,
      opt = opt,
      max_iter = 5,
      epoch = 1,
      epoch_callback = function(y, iter, cost) {
        if (iter > 0) observed[[iter]] <<- y
      },
      verbose = FALSE
    )
    # The first update has no active edge. Later the two x components
    # point inward, so an RMS of 0.1 gives each magnitude sqrt(2) * 0.1.
    expected <- Y
    gap <- 0
    for (i in 1:5) {
      eta <- opt$eta * (1 - max(0, i - 2) / 5)
      step <- if (i == 1) 0 else eta * opt$scale_grad * sqrt(2)
      gap <- mu * (gap + step)
      expected <- expected + (step + gap) * inward
      expect_equal(observed[[i]], expected)
    }
    expect_equal(fit, expected)
  }
})

test_that("ibUMAP prunes before degree weighting and clips attraction by axis", {
  g <- Matrix::sparseMatrix(
    i = c(1, 1, 2),
    j = c(2, 3, 3),
    x = c(1, 0.125, 0.01),
    symmetric = TRUE
  )
  expect_equal(ibumap_graph(g, 16)$degree, c(1.125, 1, .125))
  state <- ibumap_graph(g, 2)
  expect_equal(state$degree, c(1.125, 1.01, 0.135), tolerance = 1e-8)
  Y <- rbind(c(0, 0), c(.01, .001), c(1, 2))
  attr <- ibumap_attraction_cpp(
    state$p,
    state$tails,
    Y,
    state$period,
    state$due,
    1L,
    .5,
    1000,
    1
  )
  expect_equal(attr$displacement[1L, ], c(2, 1 / 1.101))
  expect_equal(attr$displacement[2L, ], -attr$displacement[1L, ])
  # Direct summation also runs through the public epoch update.
  direct <- ib_graph_fit(g, Y, 1, repulsion = "exact", negative_sample_rate = 1)
  rep <- ibumap_direct(Y, 1.57694346046584, 0.8950608779639974, 1)
  expect_equal(direct, Y + rep * (state$degree / 6), tolerance = 1e-12)
  expect_error(ib_graph_fit(as.matrix(g), Y), "sparse")
  expect_error(ib_graph_fit(Matrix::triu(g), Y), "symmetric")
  expect_error(ib_graph_fit(g, Y[, 1L, drop = FALSE]), "Y_init matrix")
})

test_that("ibUMAP worker counts preserve zufft fits and the event calendar", {
  skip_if_not_installed("zufft")
  f <- ib_fixture("event")
  Y <- as.matrix(f$trace[f$trace$epoch == 0, c("x", "y")])
  for (mode in c("zufft", "zufft-bilinear")) {
    fit <- function(workers) {
      ib_graph_fit(
        f$graph,
        Y,
        6L,
        "event",
        fft_backend = mode,
        n_threads = workers
      )
    }
    expect_identical(fit(2L), fit(1L))
  }
  expect_error(ib_graph_fit(f$graph, Y, n_threads = 1.5), "n_threads")
})

test_that("ibUMAP recognizes both built-in updates regardless of case", {
  run <- function(name) {
    smallvis(
      iris10,
      method = list("ibumap", repulsion = "exact"),
      Y_init = iris10_Y,
      perplexity = 4,
      max_iter = 5,
      opt = list(name, eta = 0.1),
      epoch_callback = FALSE,
      verbose = FALSE
    )
  }
  for (name in c("NAG", "SteepD")) {
    expect_identical(run(name), run(tolower(name)))
  }
  expect_error(run("Adam"), "ibUMAP uses steepd or nag")
})

test_that("ibUMAP builds reusable fuzzy graphs through smallvis", {
  X <- as.matrix(iris[1:30, 1:4])
  Y <- X[, 1:2]
  args <- list(
    method = list("ibumap", repulsion = "exact"),
    Y_init = Y,
    max_iter = 5,
    epoch_callback = FALSE,
    verbose = FALSE
  )
  graph_fit <- do.call(
    smallvis,
    c(list(X = X, perplexity = 6, nn = "exact", ret_extra = "P"), args)
  )
  replay <- do.call(
    smallvis,
    c(list(X = graph_fit$P, inp_kernel = "precomputed"), args)
  )
  expect_identical(replay, graph_fit$Y)
  expect_null(graph_fit$costs)
  expect_false("ibumap" %in% getNamespaceExports("smallvis"))
})
