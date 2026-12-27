# Perplexity Calibration --------------------------------------------------

# kernels:
# knn
# skd
# sigma
# gaussian: standard gaussian kernel with perplexity over all observations
# nngaussian: gaussian kernel with perplexity over nearest neighbors
sne_init <- function(
  cost,
  X,
  perplexity,
  kernel = "gaussian",
  symmetrize = "symmetric",
  row_normalize = TRUE,
  normalize = TRUE,
  n_threads = 0,
  use_cpp = FALSE,
  sparse = FALSE,
  nn = "exact",
  verbose = FALSE,
  ret_extra = c()
) {
  if (isTRUE(cost$precomputed_graph)) {
    cost$P <- if (sparse) X else as.matrix(X)
    return(cost)
  }
  kernel <- match.arg(
    tolower(kernel),
    c(
      "gaussian",
      "nngaussian",
      "knn",
      "skd",
      "sigma",
      "exp"
    )
  )
  shift_rows <- shift_affinity_rows(row_normalize, symmetrize)
  newton <- isTRUE(cost[["newton_calibration"]])
  return_fallback_rows <- "perplexity_fallback_rows" %in% tolower(ret_extra)
  neighbors <- cost[["neighbors"]]
  if (!is.null(neighbors)) {
    neighbors <- check_saved_neighbors(
      neighbors,
      n = if (methods::is(X, "dist")) attr(X, "Size") else nrow(X),
      kernel = kernel,
      perplexity = perplexity,
      step_perplexities = cost[["neighbor_perplexities"]],
      compact = sparse &&
        identical(cost[["repulsion"]], "hybrid") &&
        kernel == "nngaussian" &&
        isTRUE(row_normalize) &&
        isTRUE(normalize) &&
        identical(symmetrize, "symmetric")
    )
    cost$neighbors <- NULL
    cost$neighbor_perplexities <- NULL
    cost$neighbors_used <- TRUE
  }
  if (kernel == "knn") {
    if (is.character(perplexity) || is.list(perplexity)) {
      stop("Can't use intrinsic dimensionality with knn kernel")
    }
    if (length(perplexity) > 1) {
      stop("Can't use multiple perplexities with knn kernel")
    }
    tsmessage(verbose, "Using knn kernel with k = ", formatC(perplexity))
    P <- knn_graph(
      X,
      k = perplexity,
      n_threads = n_threads,
      ret_sparse = sparse,
      exact = nn == "exact",
      verbose = verbose,
      neighbors = neighbors
    )
    x2ares <- list(W = P)
  } else if (kernel == "skd") {
    P <- smooth_knn_distances(
      X,
      k = perplexity,
      tol = 1e-5,
      n_threads = n_threads,
      verbose = verbose,
      neighbors = neighbors,
      sparse = sparse,
      newton = newton,
      exact = sparse && nn == "exact"
    )$P
    row_normalize <- FALSE
    x2ares <- list(W = P)
  } else if (perp_method(perplexity) == "idp") {
    perplexities <- NULL
    if (is.list(perplexity) && length(perplexity) == 2) {
      perplexities <- perplexity[[2]]
    }

    x2ares <- idp(
      X,
      perplexities = perplexities,
      tol = 1e-5,
      verbose = verbose,
      newton = newton,
      shift_rows = shift_rows,
      use_cpp = use_cpp,
      n_threads = n_threads
    )
    P <- x2ares$W
    ret_extra <- unique(c(ret_extra, "idp"))
  } else if (perp_method(perplexity) == "multiscale") {
    perplexities <- NULL
    if (is.list(perplexity) && length(perplexity) == 2) {
      perplexities <- perplexity[[2]]
    }

    mspres <- msp(
      X,
      perplexities = perplexities,
      tol = 1e-5,
      symmetrize = symmetrize,
      row_normalize = row_normalize,
      normalize = normalize,
      newton = newton,
      verbose = verbose,
      use_cpp = use_cpp,
      n_threads = n_threads
    )
    cost$P <- mspres$P
    if (return_fallback_rows) {
      cost$perplexity_fallback_rows <- mspres$fallback_rows
    }
    if ("pdeg" %in% tolower(ret_extra)) {
      cost$pdeg <- colSums(cost$P)
    }
    return(cost)
  } else if (tolower(kernel) == "sigma") {
    tsmessage(verbose, "Using fixed sigma = ", formatC(perplexity))
    x2ares <- x2aff_sigma(
      X,
      sigma = perplexity,
      n_threads = n_threads,
      use_cpp = use_cpp,
      verbose = verbose
    )
    P <- x2ares$W
  } else {
    if (!is.numeric(perplexity)) {
      stop("Unknown perplexity method, '", perplexity[[1]], "'")
    }

    validate_perplexity(
      perplexity,
      if (methods::is(X, "dist")) attr(X, "Size") else nrow(X)
    )

    if (kernel == "nngaussian") {
      if (length(perplexity) != 1) {
        stop(
          "Nearest-neighbor Gaussian calibration requires a scalar perplexity"
        )
      }
      n <- if (methods::is(X, "dist")) attr(X, "Size") else nrow(X)
      k <- floor(3 * perplexity)
      if (k > n - 1) {
        warning(
          "Perplexity probably too high for number of points,",
          " result may not be meaningful"
        )
        k <- n - 1
      }
      knn <- neighbors
      if (is.null(knn)) {
        knn <- get_nn(
          X,
          k = k + 1,
          exact = nn == "exact",
          n_threads = n_threads,
          verbose = verbose
        )
      }
      compact <- isTRUE(neighbors[["compact"]])
      if (compact) {
        knn_dist <- knn$dist
        knn_idx <- knn$idx
      } else {
        knn_dist <- matrix(0, n, k)
        knn_idx <- matrix(0L, n, k)
        for (i in seq_len(n)) {
          # Tied distances can place self anywhere in the neighbor row.
          keep <- utils::head(which(knn$idx[i, ] != i), k)
          knn_dist[i, ] <- knn$dist[i, keep]
          knn_idx[i, ] <- knn$idx[i, keep]
        }
      }

      tsmessage(
        verbose,
        "Commencing calibration for perplexity = ",
        format_perps(perplexity),
        " n_threads = ",
        n_threads
      )
      x2ares <- find_beta_knn_cpp(
        knn_dist,
        knn_idx,
        perplexity = perplexity,
        n_threads = n_threads,
        ret_sparse = sparse,
        newton = newton,
        shift_rows = shift_rows,
        compact_k = if (compact) k else 0L
      )
      warn_calibration_failures(x2ares$bad_perp, verbose)
      if (compact) {
        if (return_fallback_rows) {
          cost$perplexity_fallback_rows <- x2ares$fallback_rows
        }
        P <- methods::new(
          "dgCMatrix",
          Dim = rep.int(nrow(knn_idx), 2L),
          p = x2ares$p,
          i = x2ares$i,
          x = x2ares$x
        )
        x2ares <- NULL
        # Each column is one source. Symmetrizing the transpose gives the
        # same joint matrix. Undo the native factor of two before expanding.
        P <- Matrix::symmpart(P)
        P@x <- 0.5 * P@x
        P <- methods::as(P, "generalMatrix")
        cost$P <- P / sum(P)
        return(cost)
      }
      P <- x2ares$P
      x2ares$W <- P
      if (sparse) {
        P <- Matrix::sparseMatrix(
          i = rep(1:n, each = k),
          j = as.vector(t(knn_idx)),
          x = P,
          dims = c(n, n),
          repr = "C"
        )
      }
    } else {
      x2ares <- x2aff(
        X,
        perplexity,
        kernel = kernel,
        verbose = verbose,
        newton = newton,
        shift_rows = shift_rows,
        use_cpp = use_cpp,
        n_threads = n_threads,
        return_dint = "dint" %in% tolower(ret_extra)
      )
      P <- x2ares$W
    }
  }

  if (return_fallback_rows) {
    cost$perplexity_fallback_rows <- x2ares$fallback_rows
  }

  P <- scale_affinities(
    P,
    symmetrize = symmetrize,
    row_normalize = row_normalize,
    normalize = normalize
  )
  cost$P <- P

  if (!methods::is(P, "sparseMatrix")) {
    if (is.logical(row_normalize)) {
      tsmessage(
        verbose,
        "Effective perplexity of P approx = ",
        formatC(stats::median(perpp(P)))
      )
    }

    optionals <- unique(tolower(ret_extra))
    W <- x2ares$W
    if (
      length(x2ares$row_scale) > 0L &&
        any(optionals %in% c("v", "adegc", "adegin", "adegout"))
    ) {
      W <- W * x2ares$row_scale
    }
    for (r in optionals) {
      switch(
        r,
        v = {
          cost$V <- W
        },
        dint = {
          if (!is.null(x2ares$dint)) {
            cost$dint <- x2ares$dint
          }
        },
        beta = {
          if (!is.null(x2ares$beta)) {
            cost$beta <- x2ares$beta
          }
        },
        adegc = {
          cost$adegc <- 0.5 * (rowSums(W) + colSums(W))
        },
        adegin = {
          cost$adegin <- colSums(W)
        },
        adegout = {
          cost$adegout <- rowSums(W)
        },
        pdeg = {
          cost$pdeg <- colSums(P)
        },
        idp = {
          if (!is.null(x2ares$idp)) {
            cost$idp <- x2ares$idp
          }
        }
      )
    }
  }
  cost
}


# Calculates the input affinities from X, such that each normalized row of the
# affinity matrix has the specified perplexity (within the supplied tolerance).
# Returns affinities, precisions, optional dimensions and fallback rows.
# NB set default kernel to "exp" to get results closer to the tsne package.
# This differs from the procedure in the t-SNE paper by exponentially weighting
# the distances, rather than the squared distances.
x2aff <- function(
  X,
  perplexity = 15,
  tol = 1e-5,
  kernel = "gauss",
  verbose = FALSE,
  guesses = NULL,
  shift_rows = FALSE,
  newton = FALSE,
  use_cpp = FALSE,
  n_threads = 0,
  return_dint = TRUE
) {
  kernel <- match.arg(tolower(kernel), c("gaussian", "exp"))
  native <- use_cpp &&
    kernel == "gaussian" &&
    length(perplexity) == 1 &&
    is.null(guesses) &&
    !methods::is(X, "dist")
  tsmessage(
    verbose,
    "Commencing calibration for perplexity = ",
    format_perps(perplexity),
    if (native) paste0(" n_threads = ", n_threads)
  )
  if (native) {
    res <- find_beta_cpp(
      X,
      perplexity,
      tol = tol,
      n_threads = n_threads,
      newton = newton,
      shift_rows = shift_rows,
      return_dint = return_dint
    )
  }
  # When the initial precision can change which raw rows underflow, use
  # the original sequence of starting values before reporting fallbacks.
  if (!native || isTRUE(res$raw_underflow)) {
    res <- x2aff_r(X, perplexity, tol, kernel, guesses, shift_rows, newton)
  }
  warn_calibration_failures(length(res$fallback_rows), verbose)
  if (verbose) {
    summarize(sqrt(1 / res$beta), "sigma summary", verbose = verbose)
    if (!is.null(res$dint)) {
      summarize(res$dint, "Dint", verbose = verbose)
    }
  }
  res
}

warn_calibration_failures <- function(count, verbose) {
  if (count > 0) {
    tsmessage(verbose, "Warning: ", count, " perplexity calibrations failed!")
    warning(count, " perplexity calibrations failed")
  }
}

x2aff_r <- function(X, perplexity, tol, kernel, guesses, shift_rows, newton) {
  x_is_dist <- methods::is(X, "dist")
  if (x_is_dist) {
    D <- X
    n <- attr(D, "Size")

    D <- as.matrix(D)
    if (kernel == "gaussian") {
      D <- D * D
    }
  } else {
    XX <- rowSums(X * X)
    n <- nrow(X)
  }

  validate_perplexity(perplexity, n)

  nperps <- length(perplexity)
  if (nperps > 1 && nperps != n) {
    stop("Must provide one perplexity per point")
  }

  if (!is.null(guesses) && length(guesses) != n) {
    stop("Initial guess vector must match number of observations in X")
  }

  W <- matrix(0, n, n)
  row_scale <- if (shift_rows) rep(1, n)
  intd <- rep(0, n)
  if (!is.null(guesses)) {
    beta <- guesses
  } else {
    beta <- rep(1, n)
  }
  if (nperps == 1) {
    logU <- log(perplexity)
  } else {
    perps <- perplexity
  }
  used_fallback <- logical(n)

  for (i in 1:n) {
    if (nperps > 1) {
      perplexity <- perps[i]
      logU <- log(perplexity)
    }
    betamin <- 0
    betamax <- Inf

    if (x_is_dist) {
      Di <- D[i, -i]
    } else {
      Di <- (XX[i] + XX - 2 * colSums(tcrossprod(X[i, ], X)))[-i]
      Di[Di < 0] <- 0
      if (kernel == "exp") {
        Di <- sqrt(Di)
      }
    }

    # If we haven't been provided with guesses, then try the initialization used
    # for all points in ELKI according to Schubert & Gertz in "Intrinsic
    # t-Stochastic Neighbor Embedding for Visualization and Outlier Detection: A
    # Remedy Against the Curse of Dimensionality?" Using the last optimized beta
    # seems to be better most of the time based on my testing though, so we'll
    # only use it for the first point.
    if (is.null(guesses) && i == 1) {
      mean_distance <- mean(Di)
      beta[1] <- if (mean_distance == 0) 0 else 0.5 * perplexity / mean_distance
    }

    min_distance <- min(Di)
    offset <- Di - min_distance
    for (tries in 0:50) {
      sres <- shannon(offset, beta[i], newton)
      Hdiff <- sres$H - logU
      if (!is.finite(Hdiff) || abs(Hdiff) <= tol || tries == 50) {
        break
      }
      if (Hdiff > 0) {
        betamin <- beta[i]
      } else {
        betamax <- beta[i]
      }
      # dH/d(log beta) = -Var(log W). Limit Newton steps to a
      # factor of two so a nearly flat entropy cannot launch beta far away.
      if (newton && sres$variance > 0) {
        step <- Hdiff / sres$variance
        if (abs(step) <= log(2)) {
          candidate <- beta[i] * exp(step)
          if (candidate > betamin && candidate < betamax) {
            beta[i] <- candidate
            next
          }
        }
      }
      beta[i] <- if (is.infinite(betamax)) {
        2 * beta[i]
      } else {
        (betamin + betamax) / 2
      }
    }
    Wi <- sres$W
    raw_scale <- exp(-min_distance * beta[i])
    if (
      !is.finite(Hdiff) || abs(Hdiff) > tol || (!shift_rows && raw_scale == 0)
    ) {
      # Put a weight of 1/perplexity on the perplexity-nearest neighbors
      used_fallback[i] <- TRUE
      knn_idx <- order(Di, decreasing = FALSE)[1:max(floor(perplexity), 1)]
      knn_idx[knn_idx >= i] <- knn_idx[knn_idx >= i] + 1
      Wi <- rep(0, n)
      Wi[knn_idx] <- 1 / floor(perplexity)

      intd[i] <- 0
      W[i, ] <- Wi
    } else {
      # if we didn't supply estimates for beta manually, then initialize guess for
      # next point with optimized beta for this point: doesn't save many
      # iterations, but why not?
      if (is.null(guesses) && i < n) {
        beta[i + 1] <- beta[i]
      }
      intd[i] <- intd_x2aff(offset, beta[i], Wi, sres$Z, sres$H)
      if (shift_rows) {
        row_scale[i] <- raw_scale
        W[i, -i] <- Wi
      } else {
        W[i, -i] <- exp(-Di * beta[i])
      }
    }
  }
  list(
    W = W,
    beta = beta,
    dint = intd,
    row_scale = row_scale,
    fallback_rows = which(used_fallback)
  )
}

# Offsets are measured from the nearest non-self neighbor, so at least one
# weight is 1 even when the original weights would all underflow.
shannon <- function(offset, beta, newton = FALSE) {
  logW <- -beta * offset
  W <- exp(logW)
  Z <- sum(W)

  variance <- 0
  if (!is.finite(Z) || Z <= 0) {
    # No probability distribution exists; zero entropy would imply success at 1.
    H <- NA_real_
  } else {
    positive <- W > 0
    logw <- logW[positive]
    weighted <- logw * W[positive]
    mean_logw <- sum(weighted) / Z
    H <- log(Z) - mean_logw
    if (newton) {
      variance <- sum(weighted * logw) / Z - mean_logw^2
    }
  }
  list(W = W, Z = Z, H = H, variance = variance)
}

x2aff_sigma <- function(
  X,
  sigma = 1e-3,
  verbose = FALSE,
  use_cpp = FALSE,
  n_threads = 1
) {
  x_is_dist <- methods::is(X, "dist")
  if (x_is_dist) {
    D <- X

    D <- as.matrix(D)
    D <- D * D
  } else {
    D <- calc_d2(X, use_cpp = use_cpp, n_threads = n_threads)
  }
  beta <- 1 / (sigma * sigma)
  W <- exp(-D * beta)
  diag(W) <- 0

  list(W = W, beta = beta)
}

# Create a symmetrized distance matrix based on the k-nearest neighbors
# Non-neighbor distances are set to Inf
knn_dist <- function(X, k, n_threads, verbose) {
  n <- if (methods::is(X, "dist")) attr(X, "Size") else nrow(X)
  if (length(k) != 1 || !is.finite(k) || k < 1 || k > n - 1 || k != floor(k)) {
    stop("k must be a whole number between 1 and n - 1")
  }
  knn <- get_nn(
    X,
    k = k + 1,
    exact = TRUE,
    n_threads = n_threads,
    verbose = verbose
  )
  D <- matrix(Inf, nrow = n, ncol = n)
  diag(D) <- 0
  for (i in seq_len(n)) {
    keep <- utils::head(which(knn$idx[i, ] != i), k)
    D[i, knn$idx[i, keep]] <- knn$dist[i, keep]
  }

  # symmetrize
  pmin(D, t(D))
}

# Create the knn graph: D[i, j] = 1 if j is one of i's k-nearest neighbors.
# i is NOT considered a neighbor of itself.
# No symmetrization is carried out.
# Used by knnmmds and knn kernel for SNE
knn_graph <- function(
  X,
  k,
  exact = TRUE,
  ret_sparse = FALSE,
  n_threads = 0,
  verbose = FALSE,
  neighbors = NULL
) {
  n <- if (methods::is(X, "dist")) attr(X, "Size") else nrow(X)
  if (length(k) != 1 || !is.finite(k) || k < 1 || k > n - 1 || k != floor(k)) {
    stop("k must be a whole number between 1 and n - 1")
  }
  if (is.null(neighbors)) {
    neighbors <- get_nn(
      X,
      k = k + 1,
      exact = exact,
      n_threads = n_threads,
      verbose = verbose
    )
  }
  idx <- matrix(0L, n, k)
  for (i in seq_len(n)) {
    keep <- utils::head(which(neighbors$idx[i, ] != i), k)
    idx[i, ] <- neighbors$idx[i, keep]
  }
  rows <- rep(seq_len(n), each = k)
  columns <- as.vector(t(idx))
  if (ret_sparse) {
    Matrix::sparseMatrix(i = rows, j = columns, x = 1, dims = c(n, n))
  } else {
    D <- matrix(0, n, n)
    D[cbind(rows, columns)] <- 1
    D
  }
}

saved_width <- function(idx, dist, n) {
  if (
    !is.numeric(idx) ||
      any(!is.finite(idx)) ||
      any(idx < 1 | idx > n | idx != floor(idx))
  ) {
    stop("neighbors$idx must contain one-based integer indices into X")
  }
  if (!is.numeric(dist) || any(!is.finite(dist)) || any(dist < 0)) {
    stop("neighbors$dist must contain finite nonnegative distances")
  }
  available <- ncol(idx)
  for (i in seq_len(n)) {
    ids <- idx[i, ]
    if (anyDuplicated(ids)) {
      stop("neighbors$idx has duplicate indices in row ", i)
    }
    nonself <- ids != i
    if (is.unsorted(dist[i, nonself])) {
      stop("neighbors$dist is not sorted by distance in row ", i)
    }
    available <- min(available, sum(nonself))
  }
  available
}

check_saved_neighbors <- function(
  neighbors,
  n,
  kernel,
  perplexity,
  step_perplexities = numeric(),
  compact = FALSE
) {
  if (!kernel %in% c("knn", "nngaussian", "skd")) {
    stop(
      "neighbors requires inp_kernel = 'knn', 'nngaussian', or 'skd'. ",
      "The selected kernel is '",
      kernel,
      "'."
    )
  }
  if (!is.numeric(perplexity) || length(perplexity) != 1L) {
    stop("neighbors requires a single numeric perplexity")
  }
  schedule <- c(step_perplexities, perplexity)
  if (kernel == "skd") {
    validate_skd_k(min(schedule), n)
    validate_skd_k(max(schedule), n)
  } else {
    validate_perplexity(schedule, n)
  }
  if (kernel == "knn" && any(schedule != floor(schedule))) {
    stop("The knn kernel requires whole-number perplexities")
  }
  if (!is.list(neighbors)) {
    stop("neighbors must be a list with idx and dist matrices")
  }
  idx <- neighbors[["idx"]]
  dist <- neighbors[["dist"]]
  if (
    !is.matrix(idx) ||
      !is.matrix(dist) ||
      !identical(dim(idx), dim(dist)) ||
      nrow(idx) != n ||
      ncol(idx) < 1L
  ) {
    stop(
      "neighbors$idx and neighbors$dist must have matching dimensions ",
      "and one row per observation"
    )
  }
  # Check storage before coercing indices. Classed inputs keep R subsetting.
  compact <- compact &&
    !is.object(neighbors) &&
    is.integer(idx) &&
    !is.object(idx) &&
    is.double(dist) &&
    !is.object(dist)
  # Keep the original diagnostic order even for several invalid entries.
  available <- if (compact) saved_width_cpp(idx, dist) else -1L
  if (available < 0L) {
    available <- saved_width(idx, dist, n)
  }
  p <- max(schedule)
  required <- switch(
    kernel,
    knn = p,
    nngaussian = min(n - 1, floor(3 * p)),
    skd = floor(p) - 1L
  )
  if (available < required) {
    stop(
      "neighbors supplies at least ",
      available,
      " non-self neighbors per row. Perplexity ",
      p,
      " with the ",
      kernel,
      " kernel requires ",
      required
    )
  }
  if (!is.integer(idx)) {
    storage.mode(idx) <- "integer"
  }
  list(idx = idx, dist = dist, compact = compact)
}

get_nn <- function(X, k, exact = FALSE, n_threads = 0, verbose = FALSE) {
  if (methods::is(X, "dist")) {
    tsmessage(
      verbose,
      "Finding exact nearest neighbors from precomputed distances"
    )
    D <- as.matrix(X)
    n <- nrow(D)
    if (length(k) != 1 || !is.finite(k) || k < 1 || k > n || k != floor(k)) {
      stop("k must be a whole number between 1 and n")
    }
    idx <- matrix(0L, n, k)
    distances <- matrix(0, n, k)
    for (i in seq_len(n)) {
      others <- seq_len(n)[-i]
      selected <- c(i, others[order(D[i, others], others)][seq_len(k - 1)])
      idx[i, ] <- selected
      distances[i, ] <- D[i, selected]
    }
    return(list(idx = idx, dist = distances))
  }
  if (exact) {
    tsmessage(
      verbose,
      "Finding exact nearest neighbors with k = ",
      k,
      " n_threads = ",
      n_threads
    )
    rnndescent::brute_force_knn(X, k = k, n_threads = n_threads)
  } else {
    tsmessage(
      verbose,
      "Finding approximate nearest neighbors with k = ",
      k,
      " n_threads = ",
      n_threads
    )
    rnndescent::rnnd_knn(X, k = k, n_threads = n_threads)
  }
}


# Multiscale perplexities: P is an average over the results of multiple
# perplexities
# as described by de Bodt et al in
# Perplexity-free t-SNE and twice Student tt-SNE (2018)
msp <- function(
  X,
  perplexities = NULL,
  tol = 1e-5,
  symmetrize = "symmetric",
  row_normalize = TRUE,
  normalize = TRUE,
  verbose = FALSE,
  guesses = NULL,
  newton = FALSE,
  use_cpp = FALSE,
  n_threads = 0
) {
  if (methods::is(X, "dist")) {
    n <- attr(X, "Size")
  } else {
    n <- nrow(X)
  }

  if (is.null(perplexities)) {
    perplexities <- idp_perps(n)
  }
  validate_perplexity(perplexities, n)
  tsmessage(
    verbose,
    "Calculating multi-scale P with perplexities from ",
    formatC(perplexities[1]),
    " to ",
    formatC(last(perplexities))
  )

  res <- NULL
  used_fallback <- logical(n)
  shift_rows <- shift_affinity_rows(row_normalize, symmetrize)
  for (perplexity in perplexities) {
    x2a_res <- x2aff(
      X = X,
      perplexity = perplexity,
      tol = tol,
      verbose = verbose,
      guesses = guesses,
      newton = newton,
      shift_rows = shift_rows,
      use_cpp = use_cpp,
      n_threads = n_threads,
      return_dint = verbose
    )
    used_fallback[x2a_res$fallback_rows] <- TRUE
    P <- x2a_res$W
    Q <- scale_affinities(
      P,
      symmetrize = symmetrize,
      row_normalize = row_normalize,
      normalize = normalize
    )
    if (is.null(res)) {
      res$P <- Q
    } else {
      res$P <- res$P + Q
    }
  }

  if (length(perplexities) > 1) {
    res$P <- res$P / length(perplexities)
  }

  if (is.logical(row_normalize)) {
    tsmessage(
      verbose,
      "Effective perplexity of multiscale P approx = ",
      formatC(stats::median(perpp(res$P)))
    )
  }

  res$fallback_rows <- which(used_fallback)
  res
}

# Use the Intrinsic Dimensionality Perplexity (IDP)
# Scan through the provided perplexities and use the result which maximizes
# the mean correlation dimension (which is an estimate for the intrinsic
# dimensionality). Stops at the first maxmimum found.
idp <- function(
  X,
  perplexities = NULL,
  tol = 1e-5,
  verbose = FALSE,
  guesses = NULL,
  shift_rows = FALSE,
  newton = FALSE,
  use_cpp = FALSE,
  n_threads = 0
) {
  if (methods::is(X, "dist")) {
    n <- attr(X, "Size")
  } else {
    n <- nrow(X)
  }

  if (is.null(perplexities)) {
    perplexities <- idp_perps(n)
  }
  validate_perplexity(perplexities, n)
  tsmessage(
    verbose,
    "Searching for intrinsic dimensionality with perplexities from ",
    formatC(perplexities[1]),
    " to ",
    formatC(last(perplexities))
  )

  corr_dim_max <- -Inf
  idp <- 0
  idp_res <- NULL
  for (perplexity in perplexities) {
    x2a_res <- x2aff(
      X = X,
      perplexity = perplexity,
      tol = tol,
      verbose = verbose,
      guesses = guesses,
      newton = newton,
      shift_rows = shift_rows,
      use_cpp = use_cpp,
      n_threads = n_threads,
      return_dint = TRUE
    )
    corr_dim <- mean(x2a_res$dint)
    improved <- corr_dim > corr_dim_max
    # Independent starting precisions can reverse a close comparison.
    # Resolve just that pair with the R search, without repeating warnings.
    if (use_cpp && perplexity != idp && abs(corr_dim - corr_dim_max) <= tol) {
      score <- function(p) {
        mean(x2aff_r(X, p, tol, "gaussian", guesses, shift_rows, newton)$dint)
      }
      improved <- score(idp) < score(perplexity)
    }
    if (!improved) {
      break
    }
    corr_dim_max <- corr_dim
    idp <- perplexity
    idp_res <- x2a_res
  }
  if (idp <= 0) {
    stop("Unable to find an IDP: all correlation dimensions were -ve")
  }
  tsmessage(
    verbose,
    "Found IDP at perplexity = ",
    formatC(idp),
    " intrinsic dimensionality = ",
    formatC(corr_dim_max)
  )

  idp_res$idp <- idp
  idp_res
}

# Come up with a set of candidate perplexities for finding the Intrinsic
# Dimensionality Perplexity. Use powers of 2 up to around half the data set
# size, or a perplexity of 128, whichever is smaller. Tries to provide a balance
# of coverage of useful perplexities vs time consumption.
idp_perps <- function(n) {
  max_u <- min(128, max(2, ceiling(n / 2)))
  max_uexp <- floor(log2(max_u))
  min_uexp <- min(2, max_uexp)
  2^(min_uexp:max_uexp)
}

# Is the perplexity argument a string or a list with the first element is a
# string?
perp_method <- function(perplexity) {
  method <- ""
  if (is.character(perplexity) || is.list(perplexity)) {
    if (is.list(perplexity)) {
      method <- perplexity[[1]]
    } else {
      method <- perplexity
    }
  }
  tolower(method)
}

# Some symmetrization options mean "actually, no symmetrization please". This
# function returns the ones that will actually produce a symmetric matrix,
# necessary for symmetric methods (e.g. tsne vs asne).
true_symmetrize_options <- function() {
  c("symmetric", "average", "mutual", "umap", "fuzzy")
}

# Row shifts cancel only if each row is normalized before combining rows.
shift_affinity_rows <- function(row_normalize, symmetrize) {
  is.numeric(row_normalize) || (nnat(row_normalize) && symmetrize != "rowsymm")
}

scale_affinities <- function(
  P,
  symmetrize = "symmetric",
  row_normalize = TRUE,
  normalize = TRUE
) {
  # row normalization before anything else
  if (nnat(row_normalize)) {
    if (symmetrize == "rowsymm") {
      P <- 0.5 * (P + Matrix::t(P))
      symmetrize <- "none"
    }
    P <- P / Matrix::rowSums(P)
  } else if (is.numeric(row_normalize)) {
    P <- row_normalize * P / Matrix::rowSums(P)
  }
  # Symmetrize
  P <- switch(
    symmetrize,
    none = P,
    symmetric = 0.5 * (P + Matrix::t(P)),
    average = 0.5 * (P + Matrix::t(P)),
    mutual = sqrt(P * Matrix::t(P)),
    umap = fuzzy_set_union(P),
    fuzzy = fuzzy_set_union(P),
    stop("unknown symmetrization: ", symmetrize)
  )
  # Normalize
  if (normalize) {
    P <- P / sum(P)
  }
  P
}

# The intrinsic dimensionality associated with a gaussian affinity vector
# Convenient only from in x2aff, where all these values are available
intd_x2aff <- function(D2, beta, W, Z, H, eps = .Machine$double.eps) {
  P <- W / Z
  -2 * beta * sum(D2 * P * (log(P + eps) + H))
}

shannonpr <- function(P, eps = .Machine$double.eps) {
  P <- P / rowSums(P)
  rowSums(-P * log(P + eps))
}

perpp <- function(P) {
  exp(shannonpr(P))
}

# Calibration uses only non-self neighbors, whose entropy is at most log(n - 1).
validate_perplexity <- function(perplexity, n) {
  if (
    !is.numeric(perplexity) ||
      length(perplexity) == 0 ||
      any(!is.finite(perplexity)) ||
      any(perplexity < 1 | perplexity > n - 1)
  ) {
    stop("Perplexity must be finite and between 1 and n - 1 (", n - 1, ")")
  }
}

# Validate and canonicalize an already symmetrized fuzzy graph.
fuzzy_graph <- function(graph) {
  if (!methods::is(graph, "sparseMatrix") || nrow(graph) != ncol(graph)) {
    stop("A precomputed fuzzy graph must be a square sparse Matrix")
  }
  graph <- methods::as(
    methods::as(methods::as(graph, "dMatrix"), "generalMatrix"),
    "CsparseMatrix"
  )
  if (
    any(!is.finite(graph@x) | graph@x < 0 | graph@x > 1) ||
      any(Matrix::diag(graph) != 0) ||
      !Matrix::isSymmetric(graph, tol = 0, checkDN = FALSE)
  ) {
    stop("graph must be symmetric with zero diagonal and weights in [0, 1]")
  }
  graph
}
