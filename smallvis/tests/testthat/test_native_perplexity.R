test_that("Gaussian perplexity is bounded by the non-self neighbor count", {
  X <- as.matrix(iris[1:12, 1:4])
  run <- function(perplexity = 30, use_cpp = TRUE) {
    smallvis(
      X,
      perplexity = perplexity,
      use_cpp = use_cpp,
      max_iter = 0,
      epoch_callback = FALSE,
      verbose = FALSE
    )
  }
  expect_error(run(), "Perplexity.*n - 1")
  expect_error(run(12), "Perplexity.*n - 1")
  expect_true(all(is.finite(run(11))))
  expect_error(run(c(rep(5, 11), 12), FALSE), "Perplexity.*n - 1")
  expect_error(run(list("multiscale", c(5, 12)), FALSE), "Perplexity.*n - 1")
  expect_error(run(list("idp", c(5, 12)), FALSE), "Perplexity.*n - 1")
  for (p in c(NA_real_, Inf, 0)) {
    expect_error(run(p), "Perplexity.*finite")
  }
  expect_true(all(is.finite(run(5))))

  # Registered calibrators must bound selection even without the R validator.
  expect_error(find_beta_cpp(X, 30), "Perplexity")
  expect_error(
    find_beta_knn_cpp(matrix(1, 12, 4), matrix(1L, 12, 4), 5),
    "Perplexity"
  )
})

test_that("native calibration failures retain finite non-self affinities", {
  X <- diag(24)
  dense <- find_beta_cpp(X, perplexity = 4)
  expect_equal(dense$bad_perp, 24L)
  expect_equal(diag(dense$W), rep(0, 24))
  expect_equal(rowSums(dense$W > 0), rep(4, 24))
  expect_true(all(is.finite(dense$W)))
  expect_equal(find_beta_cpp(X, 4, n_threads = 2), dense)

  # Tie-breaking must exclude self even when every input observation is equal.
  duplicates <- matrix(0, 24, 2)
  zero <- find_beta_cpp(duplicates, 4)
  expect_equal(zero$bad_perp, 24L)
  expect_equal(diag(zero$W), rep(0, 24))
  expect_equal(rowSums(zero$W > 0), rep(4, 24))
  expect_true(all(is.finite(zero$W)))

  indices <- t(vapply(
    seq_len(24),
    function(i) {
      as.integer(setdiff(seq_len(24), i)[seq_len(12)])
    },
    integer(12)
  ))
  for (distance in c(0, sqrt(2))) {
    knn <- find_beta_knn_cpp(matrix(distance, 24, 12), indices, 4)
    expect_equal(knn$bad_perp, 24L)
    expect_equal(
      knn,
      find_beta_knn_cpp(
        matrix(distance, 24, 12),
        indices,
        4,
        n_threads = 2
      )
    )
    expect_true(all(is.finite(knn$P)))
    expect_equal(diag(knn$P), rep(0, 24))
    expect_equal(rowSums(knn$P), rep(1, 24))
  }
})

test_that("calibration failures warn once and retain valid public affinities", {
  routes <- list(
    list("tsne", inp_kernel = "gaussian", use_cpp = FALSE),
    list("tsne", inp_kernel = "gaussian", use_cpp = TRUE),
    list("tsne", inp_kernel = "nngaussian", use_cpp = TRUE)
  )
  for (X in list(diag(24), matrix(0, 24, 4))) {
    for (perplexity in c(1, 4)) {
      for (method in routes) {
        warnings <- character()
        res <- withCallingHandlers(
          smallvis(
            X,
            Y_init = matrix(sin(seq_len(48)), 24),
            scale = FALSE,
            perplexity = perplexity,
            max_iter = 0,
            method = method,
            n_threads = 2,
            ret_extra = c("P", "V"),
            epoch_callback = FALSE,
            verbose = FALSE
          ),
          warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        )
        expect_equal(warnings, "24 perplexity calibrations failed")
        expect_equal(diag(res$P), rep(0, 24))
        expect_true(all(is.finite(res$P)))
        expect_true(all(rowSums(res$P) > 0))
        expect_equal(sum(res$P), 1)
        expect_true(all(is.finite(res$V)))
        expect_equal(diag(res$V), rep(0, 24))
        neighbors <- if (method$inp_kernel == "nngaussian") {
          3 * perplexity
        } else {
          perplexity
        }
        expect_equal(rowSums(res$V > 0), rep(neighbors, 24))
      }
    }
  }
})

test_that("perplexity diagnostics identify the input rows that fell back", {
  # Only the zero rows have three tied nearest neighbors at perplexity two.
  X <- matrix(c(20, 0, 21, 0, 23, 0, 27, 0, 35, 51, 83, 147), ncol = 1)
  expected <- c(2L, 4L, 6L, 8L)
  Y <- cbind(sin(seq_len(nrow(X))), cos(seq_len(nrow(X))))
  field <- "perplexity_fallback_rows"
  run <- function(perplexity = 2, ret_extra = field, ...) {
    smallvis(
      X,
      perplexity = perplexity,
      Y_init = Y,
      scale = FALSE,
      max_iter = 0,
      n_threads = 2,
      ret_extra = ret_extra,
      epoch_callback = FALSE,
      verbose = FALSE,
      ...
    )
  }
  for (use_cpp in c(FALSE, TRUE)) {
    expect_warning(
      fit <- run(use_cpp = use_cpp, ret_extra = c(field, "V", "dint")),
      "^4 perplexity calibrations failed$"
    )
    expect_identical(fit[[field]], expected)
    expect_equal(rowSums(fit$V)[expected], rep(1, 4))
    expect_equal(fit$dint[expected], rep(0, 4))
    expect_warning(
      fit <- run(use_cpp = use_cpp, calibration = "newton"),
      "^4 perplexity calibrations failed$"
    )
    expect_identical(fit[[field]], expected)
    expect_warning(fit <- run(4, use_cpp = use_cpp), NA)
    expect_identical(fit[[field]], integer())
    expect_warning(
      fit <- run(list("multiscale", c(2, 4)), use_cpp = use_cpp),
      "^4 perplexity calibrations failed$"
    )
    expect_identical(fit[[field]], expected)
    expect_warning(
      fit <- run(list("idp", c(4, 2)), use_cpp = use_cpp),
      "^4 perplexity calibrations failed$"
    )
    expect_equal(fit$perplexity, 4)
    expect_identical(fit[[field]], integer())
  }

  graph <- get_nn(stats::dist(X), k = 7L)
  for (bh in c(FALSE, TRUE)) {
    expect_warning(
      fit <- run(
        inp_kernel = "nngaussian",
        bh = bh,
        neighbors = graph,
        ret_extra = c("P", field)
      ),
      "^4 perplexity calibrations failed$"
    )
    expect_identical(fit[[field]], expected)
  }
  expect_s4_class(fit$P, "dgCMatrix")

  expect_false(field %in% names(run(4, ret_extra = TRUE)))
  expect_false(field %in% names(run(inp_kernel = "knn")))
})

test_that("dense Gaussian diagnostics retain calibrated precisions", {
  X <- matrix(sin(seq_len(96)), 24, 4)
  for (use_cpp in c(FALSE, TRUE)) {
    expect_warning(
      res <- smallvis(
        X,
        scale = FALSE,
        perplexity = 4,
        use_cpp = use_cpp,
        max_iter = 0,
        ret_extra = c("beta", "V"),
        epoch_callback = FALSE,
        verbose = FALSE
      ),
      NA
    )
    expect_length(res$beta, 24)
    expect_true(all(is.finite(res$beta)))
    D2 <- as.matrix(stats::dist(X))^2
    dimnames(D2) <- NULL
    W <- exp(-D2 * res$beta)
    diag(W) <- 0
    expect_equal(res$V, W, tolerance = 1e-12)
    expect_equal(perpp(W), rep(4, 24), tolerance = 1e-4)
  }
})

test_that("Newton calibration reaches the perplexity target on each backend", {
  X <- cbind(sin(1:40), cos(1:40), (1:40) / 40)
  fit <- function(solver, kernel, native, p = 5) {
    smallvis(
      X,
      perplexity = p,
      inp_kernel = kernel,
      use_cpp = native,
      calibration = solver,
      scale = FALSE,
      Y_init = X[, 1:2],
      max_iter = 0,
      epoch_callback = FALSE,
      verbose = FALSE,
      ret_extra = c("V", "perplexity_fallback_rows")
    )
  }
  for (kernel in c("gaussian", "exp", "nngaussian")) {
    for (native in if (kernel == "gaussian") c(FALSE, TRUE) else FALSE) {
      # The R path also accepts a separate entropy target for each row.
      p <- if (kernel == "exp") rep(c(3, 6), 20) else 5
      old <- fit("bisection", kernel, native, p)
      new <- fit("newton", kernel, native, p)
      expect_identical(new$perplexity_fallback_rows, integer())
      expect_false(identical(new$V, old$V))
      expect_lt(max(abs(shannonpr(new$V) - log(p))), 1e-5)
    }
  }
  expect_error(fit("unknown", "gaussian", FALSE), "bisection.*newton")
})

test_that("Gaussian calibration preserves probabilities when raw weights underflow", {
  n <- 24L
  X <- diag(sqrt(1 + 1e-4 * (0:(n - 1L))))
  D <- unname(as.matrix(stats::dist(X)))
  neighbors <- get_nn(stats::dist(X), k = 13L)
  Y <- matrix(sin(seq_len(2L * n)), n)

  reference <- function(indices) {
    P <- matrix(0, n, n)
    for (i in seq_len(n)) {
      j <- setdiff(indices[i, ], i)
      d2 <- D[i, j]^2
      delta <- d2 - min(d2)
      weights <- function(beta) {
        w <- exp(-beta * delta)
        w / sum(w)
      }
      beta <- stats::uniroot(
        function(beta) {
          p <- weights(beta)
          -sum(p * log(p)) - log(4)
        },
        c(0, 1e5)
      )$root
      P[i, j] <- weights(beta)
    }
    (P + t(P)) / (2 * n)
  }
  dense_P <- reference(matrix(seq_len(n), n, n, byrow = TRUE))
  knn_P <- reference(neighbors$idx)
  run <- function(
    use_cpp = FALSE,
    kernel = "gaussian",
    graph = NULL,
    bh = FALSE,
    calibration = "bisection"
  ) {
    smallvis(
      X,
      method = "tsne",
      inp_kernel = kernel,
      perplexity = 4,
      use_cpp = use_cpp,
      calibration = calibration,
      neighbors = graph,
      bh = bh,
      Y_init = Y,
      scale = FALSE,
      max_iter = 0,
      ret_extra = c("P", "V", "adegin", "adegout", "dint"),
      epoch_callback = FALSE,
      verbose = FALSE
    )
  }
  for (native in c(FALSE, TRUE)) {
    expect_warning(res <- run(use_cpp = native), NA)
    expect_lt(max(abs(res$P - dense_P)), 2e-7)
    expect_equal(res$V, matrix(0, n, n))
    expect_true(all(is.finite(res$dint) & res$dint > 0))
    expect_equal(res$adegin, rep(0, n))
    expect_equal(res$adegout, rep(0, n))
    expect_warning(res <- run(use_cpp = native, calibration = "newton"), NA)
    expect_lt(max(abs(res$P - dense_P)), 2e-7)
  }
  for (bh in c(FALSE, TRUE)) {
    expect_warning(res <- run(TRUE, "nngaussian", neighbors, bh), NA)
    expect_lt(max(abs(as.matrix(res$P) - knn_P)), 2e-7)
  }
  for (method in c("tsneu", "pstsne")) {
    expect_warning(
      res <- smallvis(
        X,
        method = method,
        perplexity = 4,
        Y_init = Y,
        scale = FALSE,
        max_iter = 1,
        eta = 0.1,
        ret_extra = c("P", "V"),
        epoch_callback = FALSE,
        verbose = FALSE
      ),
      NA
    )
    expect_true(all(is.finite(res$Y)))
    expect_lt(max(abs(res$V / n - dense_P)), 2e-7)
  }
})

test_that("Gaussian row shifts preserve intentionally raw input weighting", {
  X <- matrix(sin(seq_len(96)), 24, 4)
  D2 <- unname(as.matrix(stats::dist(X)))^2
  for (native in c(FALSE, TRUE)) {
    res <- smallvis(
      X,
      method = list("tsne", row_normalize = FALSE),
      perplexity = 4,
      use_cpp = native,
      scale = FALSE,
      max_iter = 0,
      ret_extra = c("P", "V", "beta"),
      epoch_callback = FALSE,
      verbose = FALSE
    )
    raw <- exp(-D2 * res$beta)
    diag(raw) <- 0
    expect_equal(res$V, raw, tolerance = 1e-12)
    expect_equal(res$P, (raw + t(raw)) / (2 * sum(raw)), tolerance = 1e-12)
  }
})

test_that("native kNN output checks the matrix shape and write indices", {
  # These checks protect the native scatter into an n-by-n affinity matrix.
  expect_error(
    find_beta_knn_cpp(matrix(1, 12, 4), matrix(1L, 12, 3), 3),
    "same dimensions"
  )
  for (index in c(0L, NA_integer_, 13L)) {
    expect_error(
      find_beta_knn_cpp(matrix(1, 12, 4), matrix(index, 12, 4), 3),
      "out of range"
    )
  }
})

test_that("fixed bandwidths retain their own parameter domain", {
  res <- smallvis(
    iris10,
    method = list("tsne", inp_kernel = "sigma"),
    perplexity = 100,
    use_cpp = TRUE,
    max_iter = 0,
    ret_extra = "P",
    epoch_callback = FALSE,
    verbose = FALSE
  )
  expect_true(all(is.finite(res$P)))
  expect_equal(sum(res$P), 1)
})

test_that("native Gaussian dimensions use the calibrated distribution", {
  X <- matrix(sin(seq_len(144)^2), 24, 6)
  run <- function(extra, ...) {
    smallvis(
      X,
      scale = FALSE,
      perplexity = 5,
      Y_init = matrix(0, 24, 2),
      max_iter = 0,
      epoch_callback = FALSE,
      verbose = FALSE,
      ret_extra = extra,
      ...
    )
  }
  dims <- run("dint", use_cpp = TRUE)$dint
  expect_length(dims, nrow(X))
  expect_equal(dims, run("dint")$dint, tolerance = 1e-4)
  for (normalize in c(TRUE, FALSE)) {
    args <- list("tsne", row_normalize = normalize)
    plain <- run(c("P", "V"), method = args, use_cpp = TRUE)
    fit <- run(
      c("P", "V", "dint"),
      method = args,
      use_cpp = TRUE,
      n_threads = 2
    )
    expect_identical(fit$P, plain$P)
    expect_identical(fit$V, plain$V)
    expect_identical(fit$dint, dims)
    # For Gaussian affinities, the dimension is twice Var(log p).
    p <- fit$V / rowSums(fit$V)
    logp <- log(p + .Machine$double.eps)
    expected <- 2 * rowSums(p * (logp - rowSums(p * logp))^2)
    expect_equal(fit$dint, expected, tolerance = 1e-10)
  }
})

test_that("native multiscale averages each calibrated matrix in order", {
  X <- matrix(sin(seq_len(144)^2), 24, 6)
  for (solver in c("bisection", "newton")) {
    run <- function(p, native = TRUE) {
      smallvis(
        X,
        perplexity = p,
        scale = FALSE,
        calibration = solver,
        use_cpp = native,
        n_threads = 2,
        Y_init = matrix(0, 24, 2),
        max_iter = 0,
        epoch_callback = FALSE,
        verbose = FALSE,
        ret_extra = c("P", "dint")
      )
    }
    one <- run(4)$P
    expect_identical(run(list("multiscale", 4))$P, one)
    mixture <- list("multiscale", c(4, 7))
    fit <- run(mixture)
    expect_identical(fit$P, (one + run(7)$P) / 2)
    expect_equal(fit$P, run(mixture, FALSE)$P, tolerance = 1e-4)
    expect_null(fit$dint)
  }
})

test_that("native IDP returns the winning calibration and stops on a tie", {
  X <- matrix(sin(seq_len(144)^2), 24, 6)
  run <- function(p, native = TRUE, solver = "newton") {
    smallvis(
      X,
      perplexity = p,
      calibration = solver,
      use_cpp = native,
      n_threads = 2,
      scale = FALSE,
      Y_init = matrix(0, 24, 2),
      max_iter = 0,
      epoch_callback = FALSE,
      verbose = FALSE,
      ret_extra = c("P", "beta", "dint")
    )
  }
  candidates <- list("idp", c(3, 3, 6))
  winner <- run(3)
  expect_gt(mean(run(6)$dint), mean(winner$dint))
  fit <- run(candidates)
  expect_equal(fit$perplexity, 3)
  expect_identical(fit$P, winner$P)
  expect_identical(fit$dint, winner$dint)
  expect_identical(fit$beta, winner$beta)
  search <- list("idp", c(3, 6, 12, 20))
  native <- run(search)
  reference <- run(search, FALSE)
  expect_equal(native$perplexity, reference$perplexity)
  expect_equal(native$dint, reference$dint, tolerance = 1e-4)

  # Independent starting precisions reverse this close bisection comparison.
  close <- list("idp", c(6, 6.00001, 12))
  expect_identical(
    run(close, solver = "bisection")$perplexity,
    run(close, FALSE, "bisection")$perplexity
  )
})

test_that("unshifted multiscale preserves raw weights near underflow", {
  # Row 5 has four equally near points. The R warm start takes one more
  # doubling than the independent native search and the raw weights vanish.
  X <- matrix(c(0, 0, 0, 0, 1, 2.014, 4, 8, 16, 32), ncol = 1)
  run <- function(native) {
    msp(X, c(2, 4), row_normalize = FALSE, use_cpp = native, n_threads = 2)
  }
  reference <- suppressWarnings(run(FALSE))
  native <- suppressWarnings(run(TRUE))
  expect_true(5L %in% reference$fallback_rows)
  expect_identical(native$fallback_rows, reference$fallback_rows)
  expect_equal(native$P, reference$P, tolerance = 1e-4)
})
