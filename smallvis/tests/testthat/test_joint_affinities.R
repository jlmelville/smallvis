joint_affinity_fixture <- function() {
  set.seed(33)
  n <- 63L
  X <- cbind(sin(1:n), cos(1:n))
  idx <- t(vapply(
    1:n,
    function(i) {
      ids <- sample(setdiff(1:n, i), 11)
      c(ids[1:2], i, ids[3:11])
    },
    integer(12)
  ))
  d <- t(apply(matrix(runif(n * 11), n), 1, sort))
  # Force one uniform fallback and include weights that underflow to zero.
  d[1, ] <- 0
  d[2, ] <- c(0, 1, 2, 3, 4, 5, 40, 41, 42, 43, 44)
  list(
    X = X,
    neighbors = list(idx = idx, dist = cbind(d[, 1:2], 100, d[, 3:11])),
    scale = FALSE,
    method = list("tsne", repulsion = "hybrid"),
    perplexity = 3,
    Y_init = X,
    n_threads = 3L,
    max_iter = 12,
    epoch = 3,
    exaggeration_factor = 12,
    stop_lying_iter = 4,
    late_exaggeration_factor = 1.7,
    start_late_lying_iter = 9,
    ret_extra = c("P", "perplexity_fallback_rows"),
    epoch_callback = FALSE,
    verbose = FALSE
  )
}

test_that("hybrid affinities match ordinary calibration through both exaggerations", {
  args <- joint_affinity_fixture()
  # The same one-based indices stored as doubles use the ordinary path.
  ordinary <- args$neighbors
  storage.mode(ordinary$idx) <- "double"
  run <- function(neighbors) {
    args$neighbors <- neighbors
    set.seed(42)
    expect_warning(
      fit <- do.call(smallvis, args),
      "^1 perplexity calibrations failed$"
    )
    fit$time_secs <- NULL
    list(fit = fit, seed = .Random.seed)
  }

  for (solver in c("bisection", "newton")) {
    args$calibration <- solver
    for (workers in c(0L, 3L)) {
      args$n_threads <- workers
      reference <- run(ordinary)
      actual <- run(args$neighbors)
      expect_identical(actual$fit$perplexity_fallback_rows, 1L)
      expect_s4_class(actual$fit$P, "dgCMatrix")
      expect_true(all(actual$fit$P@x > 0))
      expect_true(identical(actual, reference, num.eq = FALSE))
    }
  }
})

test_that("compact calibration gets the supplied rows without stripping copies", {
  args <- joint_affinity_fixture()
  # Equality alone cannot catch a return to allocating two full kNN matrices.
  # Row one has no self, the others have self after two non-self entries.
  ids <- seq_len(nrow(args$X))
  args$neighbors$idx[1, 3] <- setdiff(ids, args$neighbors$idx[1, ])[1]
  args$neighbors$dist[1, 3] <- 0
  calibrate <- find_beta_knn_cpp
  local_mocked_bindings(
    find_beta_knn_cpp = function(knn_distances, knn_indices, ..., compact_k) {
      expect_identical(knn_indices, args$neighbors$idx)
      expect_identical(knn_distances, args$neighbors$dist)
      expect_equal(compact_k, 9)
      calibrate(knn_distances, knn_indices, ..., compact_k = compact_k)
    }
  )
  expect_warning(
    fit <- do.call(smallvis, args),
    "1 perplexity calibrations failed"
  )
  expect_true(all(Matrix::diag(fit$P) == 0))
})

test_that("compact validation checks unused slots in the original error order", {
  args <- joint_affinity_fixture()
  check <- function(nn) {
    args$neighbors <- nn
    do.call(smallvis, args)
  }
  x <- args$neighbors
  x$idx[1, 12] <- x$idx[1, 4]
  expect_error(check(x), "duplicate indices in row 1")
  x$dist[2, 12] <- Inf
  expect_error(check(x), "finite nonnegative distances")
  x$idx[3, 12] <- NA_integer_
  expect_error(check(x), "one-based integer indices")

  x <- args$neighbors
  x$dist[2, 12] <- 0
  expect_error(check(x), "not sorted by distance in row 2")
  short <- lapply(args$neighbors, function(m) m[, 1:9])
  expect_error(check(short), "at least 8 non-self neighbors.*requires 9")
})
