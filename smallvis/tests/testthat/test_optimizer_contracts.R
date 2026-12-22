test_that("AdaMax retains an elementwise recurrence and safeguards zero gradients", {
  # Arbitrary gradient sequences isolate the optimizer arithmetic from a cost.
  eta <- 0.3
  beta1 <- 0.8
  beta2 <- 0.7
  eps <- 0.01
  opt <- opt_init(adamax(eta, beta1, beta2, eps), 2, 2)
  m <- u <- matrix(0, 2, 2)
  gradients <- list(matrix(c(1, 0, 4, -2), 2), matrix(c(-3, 0, 2, -1), 2))
  for (step in seq_along(gradients)) {
    G <- gradients[[step]]
    expected <- matrix(0, 2, 2)
    for (i in 1:2) {
      for (j in 1:2) {
        m[i, j] <- beta1 * m[i, j] + (1 - beta1) * G[i, j]
        u[i, j] <- max(beta2 * u[i, j], abs(G[i, j]))
        expected[i, j] <- -eta * m[i, j] / ((1 - beta1^step) * (u[i, j] + eps))
      }
    }
    opt <- opt$upd(opt, NULL, matrix(0, 2, 2), step, G)
    expect_equal(opt$u, u)
    expect_equal(opt$uY, expected)
    expect_true(all(is.finite(opt$uY)))
  }
})

test_that("gradient RMS is set before optimizer updates and diagnostics stay raw", {
  Y <- matrix(0, 2, 2)
  G <- matrix(c(-1, 0, 2, 4), 2)
  cost <- list(gr = function(cost, Y) {
    cost$G <- G
    cost
  })
  for (target in list(FALSE, TRUE, 0.01)) {
    expected <- if (identical(target, FALSE)) {
      G
    } else {
      target * G / sqrt(mean(G^2))
    }
    step <- opt_step(
      opt_create(list("dbd", eta = 1, scale_grad = target)),
      cost,
      Y,
      1
    )
    expect_equal(step$Y, -step$opt$gains * expected)
    expect_identical(step$G, G)

    for (name in c("adam", "nadam")) {
      opt <- opt_create(list(
        name,
        scale_grad = target,
        beta1 = 0.8,
        beta2 = 0.9
      ))
      step <- opt_step(opt, cost, Y, 1)
      expect_equal(step$opt$m, 0.2 * expected)
      expect_equal(step$opt$v, 0.1 * expected^2)
    }
  }

  zero <- Y
  opt <- opt_create(list("ndbd", scale_grad = TRUE, beta = 0, momentum = 0.5))
  G <- zero
  step <- opt_step(opt, cost, Y, 1)
  expect_equal(step$Y, zero)
  G <- matrix(1:4, 2)
  step <- opt_step(step$opt, cost, step$Y, 2)
  prev <- step$opt$uY
  G <- zero
  step <- opt_step(step$opt, cost, step$Y, 3)
  expect_equal(step$opt$uY, 0.5 * prev)
  expect_gt(max(abs(prev)), 0)

  for (invalid in list(0, -1, NA, Inf, c(1, 2), "0.01")) {
    expect_error(opt_create(list("adam", scale_grad = invalid)), "scale_grad")
  }
  expect_error(opt_create(list("l-bfgs", scale_grad = TRUE)), "gradient-only")
  expect_error(opt_create(list("adadelta", eta = "openTSNE")), "no eta")
})

test_that("iteration budgets and active stage boundaries are whole counts", {
  run <- function(...) {
    smallvis(
      iris10,
      perplexity = 4,
      Y_init = iris10_Y,
      epoch_callback = function(Y) stop("Started fitting"),
      verbose = FALSE,
      ...
    )
  }
  for (bad in list(-1, 2.5, NA, Inf, 2^31, c(1, 2), "3")) {
    expect_error(run(max_iter = bad), "max_iter must be a nonnegative integer")
  }
  expect_error(
    run(exaggeration_factor = 4, stop_lying_iter = 1.5),
    "stop_lying_iter must be a positive integer"
  )
  expect_error(
    run(late_exaggeration_factor = 2, start_late_lying_iter = 1.5),
    "start_late_lying_iter must be a positive integer"
  )
  expect_error(
    smallvis_perpstep(
      step_iter = 4,
      X = iris,
      perplexity = 10,
      max_iter = 8.5,
      epoch_callback = function(Y) stop("Started fitting"),
      verbose = FALSE
    ),
    "max_iter must be a nonnegative integer"
  )
})

test_that("unsupported exaggeration cannot change stopping or reported stages", {
  run <- function(method, ...) {
    smallvis(
      iris10,
      method = method,
      perplexity = 4,
      Y_init = iris10_Y,
      eta = 1e-4,
      epoch = 1,
      min_cost = Inf,
      max_iter = 10,
      stop_lying_iter = 4,
      ret_extra = "termination_reason",
      # A missing late-stage transition used to extend the budget forever.
      epoch_callback = function(Y, iter) {
        if (iter > 1) stop("Unexpected second update")
      },
      verbose = FALSE,
      ...
    )
  }
  for (method in c("mmds", "ee")) {
    plain <- run(method, exaggeration_factor = 1, late_exaggeration_factor = 1)
    expect_equal(plain$iter, 1)
    expect_identical(plain$termination_reason, "min_cost")
    expect_null(plain$exaggeration_factor)
    expect_null(plain$late_exaggeration_factor)
    expect_error(
      run(method, exaggeration_factor = 12),
      "does not support exaggeration"
    )
    expect_error(
      run(method, late_exaggeration_factor = 2),
      "does not support exaggeration"
    )
  }
  expect_error(
    run(list("umap", negative_sample_rate = 5), exaggeration_factor = 2),
    "Exaggeration is unavailable for this UMAP update"
  )
})

test_that("late exaggeration follows the method hook and reports only reached stages", {
  # Custom methods can exaggerate other quantities than a matrix named P.
  method <- function() {
    cost <- mmds()
    cost$exaggerate <- function(cost, factor) {
      cost$R <- cost$R * factor
      cost
    }
    cost
  }
  fit <- function(start, factor) {
    smallvis(
      iris10,
      method = method,
      scale = FALSE,
      Y_init = iris10_Y,
      eta = 1e-4,
      max_iter = 3,
      late_exaggeration_factor = factor,
      start_late_lying_iter = start,
      ret_extra = "DX",
      epoch_callback = FALSE,
      verbose = FALSE
    )
  }
  plain <- fit(1, 1)
  late <- fit(1, 2)
  expect_equal(late$late_exaggeration_factor, 2)
  expect_equal(late$start_late_lying_iter, 1)
  expect_false(isTRUE(all.equal(late$Y, plain$Y)))
  expect_equal(late$DX, plain$DX)
  missed <- fit(4, 2)
  expect_null(missed$late_exaggeration_factor)
  expect_null(missed$start_late_lying_iter)
  expect_equal(missed$Y, plain$Y)
})

test_that("openTSNE follows the active exaggeration while preserving momentum", {
  X <- cbind(sin(1:8), cos(1:8))
  Y <- matrix(sin(1:16), 8)
  get_fit <- function(opt, eta = 500, early = 4, late = 2) {
    smallvis(
      X,
      Y_init = Y,
      perplexity = 4,
      scale = FALSE,
      max_iter = 5,
      exaggeration_factor = early,
      stop_lying_iter = 2,
      late_exaggeration_factor = late,
      start_late_lying_iter = 3,
      opt = opt,
      eta = eta,
      ret_extra = "P",
      min_cost = -Inf,
      tol = 0,
      epoch_callback = FALSE,
      verbose = FALSE
    )
  }
  fit <- get_fit(list("mom", mu = 0.6, eta = "openTSNE"))
  scheduled <- get_fit(list(
    "mom",
    mu = 0.6,
    eta = function(i) nrow(X) / (4 * c(4, 4, 1, 2, 2)[i])
  ))
  expect_equal(scheduled$Y, fit$Y)

  current <- Y
  velocity <- 0
  for (alpha in c(4, 4, 1, 2, 2)) {
    W <- 1 / (1 + unname(as.matrix(stats::dist(current)))^2)
    diag(W) <- 0
    force <- 4 * W * (alpha * fit$P - W / sum(W))
    G <- current * rowSums(force) - force %*% current
    velocity <- 0.6 * velocity - nrow(X) / (4 * alpha) * G
    current <- current + velocity
    current <- sweep(current, 2, colMeans(current))
  }
  expect_equal(fit$Y, current, tolerance = 1e-12)
  expect_equal(
    get_fit(list("dbd", eta = "openTSNE"), early = 1, late = 1)$Y,
    get_fit(list("dbd", eta = nrow(X) / 4), early = 1, late = 1)$Y
  )
  expect_equal(
    get_fit(list("dbd", eta = "optsne"))$Y,
    get_fit(list("dbd", eta = nrow(X) / 4))$Y
  )
  expect_equal(get_fit("mom", eta = "openTSNE")$Y, get_fit("mom")$Y)
  expect_error(get_fit(list("nag", eta = function(i) NA_real_)), "eta schedule")
})

test_that("optimizer case preserves the solver, rate schedule and phase changes", {
  run <- function(opt, ...) {
    smallvis(
      iris10,
      Y_init = iris10_Y,
      perplexity = 4,
      max_iter = 5,
      opt = opt,
      min_cost = -Inf,
      tol = 0,
      ret_extra = TRUE,
      epoch_callback = FALSE,
      verbose = FALSE,
      ...
    )
  }
  rate <- function(i) 0.1 / i
  expect_identical(
    run(list("Adam", eta = rate))$Y,
    run(list("adam", eta = rate))$Y
  )
  for (method in c("DBD", "nDbD")) {
    for (eta in c("optsne", "openTSNE")) {
      fit <- function(name) {
        run(list(name, eta = eta), exaggeration_factor = 4, stop_lying_iter = 2)
      }
      expect_identical(fit(method)$Y, fit(tolower(method))$Y)
    }
  }
  expect_error(run(list("AdaDelta", eta = "openTSNE")), "no eta")
  mize_fit <- run("L-BFGS")
  expect_identical(mize_fit$Y, run("l-bfgs")$Y)
  expect_gt(mize_fit$opt$counts$fn, 0)
  expect_identical(mize_fit$opt[[1]], "L-BFGS")
})

test_that("only built-in t-SNE defaults to the phase-dependent DBD rate", {
  fit <- function(method = "tsne", ..., fun = smallvis) {
    set.seed(42)
    fun(
      X = iris10,
      method = method,
      perplexity = 3,
      exaggeration_factor = 4,
      stop_lying_iter = 2,
      late_exaggeration_factor = 2,
      start_late_lying_iter = 5,
      max_iter = 7,
      epoch = 1,
      tol = 0,
      min_cost = -Inf,
      epoch_callback = FALSE,
      verbose = FALSE,
      ...
    )
  }

  # Updates 1 and 2 use early exaggeration. Late exaggeration starts
  # after update 5. Check the trajectory without using the phase-rate code.
  rate <- function(i) nrow(iris10) / (4 * c(4, 4, 1, 1, 1, 2, 2)[i])
  for (method in list("tsne", list("TsNe", repulsion = "bh", nn = "exact"))) {
    expect_equal(fit(method), fit(method, eta = rate))
    expect_identical(fit(method, ret_extra = TRUE)$opt$eta, "openTSNE")
  }
  for (fun in list(
    function(...) smallvis_rep(nrep = 2, ...),
    function(...) smallvis_perpstep(step_iter = 2, ...)
  )) {
    expect_equal(fit(fun = fun), fit(eta = "openTSNE", fun = fun))
  }
  for (method in list("ssne", list("tsneu"), function(perplexity) {
    tsne(perplexity)
  })) {
    expect_equal(fit(method), fit(method, eta = 500))
  }
  expect_equal(fit(opt = "dbd"), fit(eta = 500))
  expect_equal(fit(opt = list("dbd", eta = "openTSNE")), fit())
})

test_that("top-level DBD settings apply only when opt is omitted", {
  base <- list(
    X = iris10,
    Y_init = matrix(sin(1:20), 10),
    perplexity = 4,
    max_iter = 4,
    epoch_callback = FALSE,
    verbose = FALSE
  )
  settings <- list(
    eta = 0.1,
    momentum = 0.1,
    final_momentum = 0.3,
    mom_switch_iter = 1L,
    min_gain = 2
  )
  run <- function(args) do.call(smallvis, c(base, args))
  expect_equal(run(settings), run(list(opt = c(list("dbd"), settings))))
  for (name in c("dbd", "ndbd")) {
    default <- run(list(opt = name))
    expect_equal(run(c(list(opt = name), settings)), default)
    expect_false(isTRUE(all.equal(
      run(list(opt = c(list(name), settings))),
      default
    )))
  }
})

test_that("an early end to exaggeration respects an explicit momentum switch", {
  switches <- function(...) {
    observed <- integer()
    smallvis(
      iris10,
      Y_init = matrix(sin(1:20), 10),
      perplexity = 4,
      eta = 0.1,
      max_iter = 8,
      epoch = 1,
      g2tol = Inf,
      exaggeration_factor = 4,
      stop_lying_iter = 5,
      mom_switch_iter = 7,
      verbose = FALSE,
      ...,
      epoch_callback = function(Y, iter, cost, cost_fn, opt) {
        if (iter == 2) observed <<- opt$mom_switch_iter
      }
    )
    observed
  }
  expect_equal(switches(), 4)
  expect_equal(switches(opt = list("dbd", eta = 0.1, mom_switch_iter = 7)), 7)
  expect_null(switches(opt = list("nag", eta = 0.1)))
})

test_that("current-gradient NAG matches lookahead at each gradient evaluation", {
  Y <- matrix(c(1, -2, 0.3, 0.6), 2)
  gradient <- function(Y) Y^3 + Y
  cost <- list(gr = function(cost, Y) {
    cost$G <- gradient(Y)
    cost
  })
  mu <- 0.995
  default <- opt_step(opt_create(list("nag", mu = mu)), cost, Y, 1)
  expect_equal(default$Y, Y - (1 + mu) * gradient(Y))
  for (first in c("long", "short")) {
    opt <- opt_create(list(
      "nag",
      first_step = first,
      mu = mu,
      scale_grad = 0.01
    ))
    current <- position <- Y
    velocity <- 0
    for (i in 1:5) {
      lookahead <- position +
        if (first == "short" && i == 2) 0 else mu * velocity
      expect_equal(current, lookahead, tolerance = 1e-13)
      G <- gradient(lookahead)
      # A short start skips the extrapolation following the first gradient.
      velocity <- lookahead - position - 0.01 * G / sqrt(mean(G^2))
      position <- position + velocity
      step <- opt_step(opt, cost, current, i)
      opt <- step$opt
      current <- step$Y
    }
  }
})

test_that("NAG changes the extrapolation coefficient without resetting its gap", {
  schedule <- function(i) if (i <= 2L) 0.5 else 0.9
  rate <- function(i) if (i <= 2L) 0.1 else 0.2
  opt <- opt_create(list("nag", eta = rate, mu = schedule))
  current <- position <- matrix(c(-1, 2), ncol = 1)
  cost <- list(gr = function(cost, Y) {
    cost$G <- Y
    cost
  })
  for (i in 1:4) {
    after_gradient <- current - rate(i) * current
    velocity <- after_gradient - position
    position <- after_gradient
    step <- opt_step(opt, cost, current, i)
    expect_equal(step$Y, position + schedule(i) * velocity)
    current <- step$Y
    opt <- step$opt
  }
  bad <- opt_create(list("nag", mu = function(i) c(0.5, 0.9)))
  expect_error(opt_step(bad, cost, current, 1L), "one finite number")
})

test_that("line searches reject unmatched forces before input calibration", {
  local_mocked_bindings(sne_init = function(...) stop("input calibration ran"))
  for (method in list(
    "umap",
    "tumap",
    "largevis",
    "usne",
    "pstsne",
    "dhssne",
    list("tsne", normalize = FALSE)
  )) {
    expect_error(
      smallvis(
        iris10,
        method = method,
        perplexity = 4,
        opt = list("l-bfgs"),
        max_iter = 2,
        epoch_callback = FALSE,
        verbose = FALSE
      ),
      "requires a matching objective and gradient.*gradient-only optimizer"
    )
  }
  expect_error(
    smallvis(
      iris10,
      method = "largevis",
      bh = TRUE,
      perplexity = 4,
      opt = list("l-bfgs"),
      max_iter = 2,
      epoch_callback = FALSE,
      verbose = FALSE
    ),
    "requires a matching objective and gradient.*gradient-only optimizer"
  )
})

test_that("t-SNE preserves normalized line searches and unnormalized forces", {
  X <- cbind(sin(1:8), cos(1:8))
  Y <- matrix(sin(1:16), 8)
  run <- function(normalize, opt) {
    smallvis(
      X,
      method = list("tsne", normalize = normalize),
      opt = opt,
      scale = FALSE,
      Y_init = Y,
      perplexity = 4,
      max_iter = 1,
      ret_extra = "P",
      epoch_callback = FALSE,
      verbose = FALSE
    )
  }
  normalized <- run(TRUE, list("l-bfgs"))
  expect_equal(sum(normalized$P), 1)
  expect_true(all(is.finite(normalized$Y)))

  raw <- run(FALSE, list("steepd", eta = 0.1))
  expect_equal(sum(raw$P), nrow(X))
  W <- 1 / (1 + unname(as.matrix(stats::dist(Y)))^2)
  diag(W) <- 0
  force <- 4 * W * (raw$P - W / sum(W))
  updated <- Y - 0.1 * (Y * rowSums(force) - force %*% Y)
  expect_equal(raw$Y, sweep(updated, 2, colMeans(updated)), tolerance = 1e-12)
})

test_that("unstabilized USNE matches its independent scalar derivative", {
  set.seed(42)
  X <- matrix(rnorm(24 * 4), 24)
  Y <- matrix(rnorm(48), 24)
  direction <- Y / sqrt(sum(Y * Y))
  for (min_dist in c(0.001, -0.5)) {
    cost <- cost_init(
      usne(perplexity = 4, gr_eps = 0, min_dist = min_dist),
      X,
      max_iter = 2
    )
    scalar <- function(Y) {
      W <- 1 / (1 + cost$a * as.matrix(stats::dist(Y))^(2 * cost$b))
      diag(W) <- 0
      Q <- W / sum(W)
      used <- cost$P > 0
      sum(cost$P[used] * log(cost$P[used] / Q[used]))
    }
    G <- cost_grad(cost_clear(cost), Y)$G
    expect_true(all(is.finite(G)))
    expect_equal(sum(cost_point(cost_clear(cost), Y)$pcost), scalar(Y))
    for (h in c(1e-3, 1e-4, 1e-5, 1e-6)) {
      numeric <- (scalar(Y + h * direction) - scalar(Y - h * direction)) /
        (2 * h)
      expect_equal(sum(G * direction), numeric, tolerance = 1e-5)
    }
    fit <- smallvis(
      X,
      method = list("usne", gr_eps = 0, min_dist = min_dist),
      scale = FALSE,
      perplexity = 4,
      Y_init = Y,
      opt = list("l-bfgs"),
      max_iter = 2,
      ret_extra = TRUE,
      epoch_callback = FALSE,
      verbose = FALSE
    )
    expect_true(all(is.finite(fit$Y)))
    expect_true(all(is.finite(fit$costs)))
  }
})

test_that("USNE handles coincident pairs only where its kernel is differentiable", {
  X <- matrix(sin(seq_len(96)^2), 24, 4)
  Y <- cbind(sin(1:24), cos(1:24))
  Y[1:2, ] <- 0
  cost <- cost_init(usne(perplexity = 4, gr_eps = 0), X, max_iter = 2)
  expect_gt(unname(cost$b), 0.5)
  G <- cost_grad(cost_clear(cost), Y)$G
  expect_true(all(is.finite(G)))
  direction <- matrix(sin(seq_len(48)), 24)
  direction <- direction / sqrt(sum(direction^2))
  scalar <- function(Y) sum(cost_point(cost_clear(cost), Y)$pcost)
  for (h in c(1e-4, 1e-5, 1e-6)) {
    numeric <- (scalar(Y + h * direction) - scalar(Y - h * direction)) /
      (2 * h)
    expect_equal(sum(G * direction), numeric, tolerance = 1e-5)
  }
  run <- function(gr_eps, min_dist = 0.001) {
    smallvis(
      X,
      method = list("usne", gr_eps = gr_eps, min_dist = min_dist),
      scale = FALSE,
      perplexity = 4,
      Y_init = Y,
      opt = list("adam", eta = 0.001),
      max_iter = 2,
      epoch_callback = FALSE,
      verbose = FALSE
    )
  }
  expect_true(all(is.finite(run(0))))
  expect_error(run(0, -0.5), "not differentiable at coincident coordinates")
  expect_true(all(is.finite(run(0.1, -0.5))))
})

test_that("USNE and pseudo-separable t-SNE retain gradient-only optimization", {
  X <- matrix(sin(seq_len(96)^2), 24, 4)
  Y <- cbind(sin(1:24), cos(1:24))
  for (method in c("usne", "pstsne")) {
    fit <- smallvis(
      X,
      method = method,
      scale = FALSE,
      perplexity = 4,
      Y_init = Y,
      opt = list("adam", eta = 0.001),
      max_iter = 3,
      epoch = 1,
      tol = 0,
      min_cost = -Inf,
      ret_extra = TRUE,
      epoch_callback = FALSE,
      verbose = FALSE
    )
    expect_equal(fit$iter, 3)
    expect_true(all(is.finite(fit$Y)))
    expect_true(all(is.finite(fit$costs)))
  }
})

test_that("unstabilized forces match directional derivatives at several step sizes", {
  X <- matrix(sin(seq_len(96)^2), 24, 4)
  Y <- cbind(sin(1:24), cos(1:24))
  direction <- cbind(cos(2 * (1:24)), sin(3 * (1:24)))
  direction <- direction / sqrt(sum(direction^2))
  for (method in c("umap", "tumap", "largevis")) {
    cost <- do.call(get(method), list(perplexity = 4, gr_eps = 0))
    cost <- cost_init(cost, X, max_iter = 2)
    analytic <- sum(cost_grad(cost_clear(cost), Y)$G * direction)
    scalar <- function(Y) sum(cost_point(cost_clear(cost), Y)$pcost)
    for (h in c(1e-4, 1e-5, 1e-6)) {
      numeric <- (scalar(Y + h * direction) - scalar(Y - h * direction)) /
        (2 * h)
      expect_equal(analytic, numeric, tolerance = 1e-5, info = method)
    }
    res <- smallvis(
      X,
      method = list(method, gr_eps = 0),
      Y_init = Y,
      perplexity = 4,
      opt = list("l-bfgs"),
      max_iter = 2,
      epoch_callback = FALSE,
      verbose = FALSE
    )
    expect_true(all(is.finite(res)))
    stabilized <- smallvis(
      X,
      method = method,
      Y_init = Y,
      perplexity = 4,
      max_iter = 1,
      epoch_callback = FALSE,
      verbose = FALSE
    )
    expect_true(all(is.finite(stabilized)))
  }
  # This normalized variant replaces the stabilized force it inherits.
  expect_no_error(smallvis(
    X,
    method = "ntumap",
    perplexity = 4,
    Y_init = Y,
    opt = list("l-bfgs"),
    max_iter = 1,
    epoch_callback = FALSE,
    verbose = FALSE
  ))
})

test_that("t-EE exaggeration scales the attractive force and restores P", {
  X <- matrix(sin(seq_len(96)^2), 24, 4)
  Y <- cbind(sin(1:24), cos(1:24))
  lambda <- 0.1
  cost <- cost_init(tee(perplexity = 4, lambda = lambda), X, max_iter = 3)
  P <- cost$P
  D2 <- as.matrix(stats::dist(Y))^2
  W <- 1 / (1 + D2)
  diag(W) <- 0
  for (factor in c(1, 12)) {
    exaggerated <- start_exaggerating(cost, factor)
    actual <- cost_grad(cost_clear(exaggerated), Y)$G
    expected <- matrix(0, 24, 2)
    for (i in 1:24) {
      for (j in 1:24) {
        expected[i, ] <- expected[i, ] +
          4 /
            sum(P) *
            W[i, j] *
            (factor * P[i, j] - lambda * W[i, j]) *
            (Y[i, ] - Y[j, ])
      }
    }
    expect_equal(actual, expected, tolerance = 1e-10)
    restored <- stop_exaggerating(exaggerated, factor)
    expect_equal(restored$P, P)
    expect_equal(
      cost_grad(cost_clear(restored), Y)$G,
      cost_grad(cost_clear(cost), Y)$G
    )
  }
  run <- function(factor) {
    smallvis(
      X,
      method = "tee",
      perplexity = 4,
      Y_init = Y,
      max_iter = 2,
      exaggeration_factor = factor,
      stop_lying_iter = 2,
      opt = list("steepd", eta = 0.1),
      epoch_callback = FALSE,
      verbose = FALSE
    )
  }
  expect_gt(max(abs(run(12) - run(1))), 1e-3)
})
