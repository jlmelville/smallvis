# Each row gives the base constructor and any alternative repulsion engines.
# A single constructor handles its own options, including ibUMAP's repulsion.
method_constructors <- function() {
  list(
    tsne = list(
      exact = tsne,
      bh = bhtsne,
      fft = fft_tsne,
      mutual = mutual_tsne,
      hybrid = hybrid_tsne
    ),
    largevis = list(exact = largevis, bh = bhlargevis, fft = fft_largevis),
    umap = list(
      exact = umap,
      bh = bhumap,
      fft = fft_umap,
      mutual = mutual_umap
    ),
    ibumap = list(exact = ibumap),
    tumap = list(exact = tumap, bh = bhtumap, fft = fft_tumap),
    ntumap = list(exact = ntumap),
    mmds = list(exact = mmds),
    gmmds = list(exact = gmmds),
    asne = list(exact = asne),
    ssne = list(exact = ssne, bh = bh_ssne, fft = fft_ssne),
    wtsne = list(exact = wtsne),
    wssne = list(exact = wssne),
    hssne = list(exact = hssne, bh = bhhssne, fft = fft_hssne),
    ee = list(exact = ee),
    nerv = list(exact = nerv),
    snerv = list(exact = snerv, bh = bhsnerv, fft = fft_snerv),
    jse = list(exact = jse),
    sjse = list(exact = sjse),
    smmds = list(exact = smmds),
    sammon = list(exact = sammon),
    tasne = list(exact = tasne),
    trmsne = list(exact = trmsne),
    trsrsne = list(exact = trsrsne),
    tmsne = list(exact = tmsne),
    arsrsne = list(exact = arsrsne),
    rsrjse = list(exact = rsrjse),
    rsrnerv = list(exact = rsrnerv),
    btsne = list(exact = btsne),
    bssne = list(exact = bssne),
    basne = list(exact = basne),
    btasne = list(exact = btasne),
    bnerv = list(exact = bnerv),
    ballmmds = list(exact = ballmmds),
    knnmmds = list(exact = knnmmds),
    dhssne = list(exact = dhssne, bh = bhdhssne, fft = fft_dhssne),
    pstsne = list(exact = pstsne),
    tsneu = list(exact = tsneu),
    skdtsne = list(exact = skdtsne),
    usne = list(exact = usne),
    cetsne = list(exact = cetsne),
    tee = list(exact = tee, bh = bhtee, fft = fft_tee, mutual = mutual_tee),
    absne = list(exact = absne),
    chsne = list(
      exact = chsne,
      bh = bhchsne,
      fft = fft_chsne,
      mutual = mutual_chsne
    ),
    hlsne = list(
      exact = hlsne,
      bh = bhhlsne,
      fft = fft_hlsne,
      mutual = mutual_hlsne
    ),
    rklsne = list(exact = rklsne, bh = bhrklsne, fft = fft_rklsne),
    jssne = list(
      exact = jssne,
      bh = bhjssne,
      fft = fft_jssne,
      mutual = mutual_jssne
    ),
    gsne = list(exact = gsne),
    abssne = list(exact = abssne),
    bhssne = list(exact = bhssne)
  )
}

repulsion_label <- function(repulsion, is_ibumap = FALSE) {
  if (is_ibumap) {
    return("ibUMAP")
  }
  if (is.null(repulsion)) {
    repulsion <- "bh"
  }
  switch(
    repulsion,
    fft = "FFT",
    hybrid = "Hybrid",
    mutual = "Mutual tree",
    "Barnes-Hut"
  )
}

unsupported_repulsion <- function(constructors, repulsion) {
  supported <- names(Filter(
    function(row) !is.null(row[[repulsion]]),
    constructors
  ))
  label <- repulsion_label(repulsion)
  if (repulsion == "bh") {
    quoted <- sprintf("'%s'", supported)
    stop(
      label,
      " is only supported for ",
      paste(utils::head(quoted, -1), collapse = ", "),
      ", and ",
      utils::tail(quoted, 1)
    )
  }
  if (length(supported) == 1L) {
    name <- if (supported == "tsne") "t-SNE" else supported
    stop(label, " repulsion supports only ", name)
  }
  stop(
    label,
    " repulsion supports ",
    paste(utils::head(supported, -1), collapse = ", "),
    " and ",
    utils::tail(supported, 1)
  )
}

create_cost <- function(
  method,
  perplexity,
  eps,
  n_threads,
  use_cpp,
  theta,
  inp_kernel,
  nn,
  bh,
  supplied = character(),
  warn_unused = TRUE
) {
  methodlist <- list()
  custom <- is.function(method)
  if (custom) {
    fn <- method
  } else {
    if (is.list(method)) {
      if (
        length(method) == 0 ||
          !is.character(method[[1]]) ||
          length(method[[1]]) != 1 ||
          is.na(method[[1]])
      ) {
        stop("Method list must start with one method name")
      }
      methodlist <- method
      method <- methodlist[[1]]
      methodlist[[1]] <- NULL
      if (
        length(methodlist) &&
          (is.null(names(methodlist)) ||
            anyNA(names(methodlist)) ||
            any(names(methodlist) == "") ||
            anyDuplicated(names(methodlist)))
      ) {
        stop("Method options must have unique names")
      }
    }
    constructors <- method_constructors()
    method <- match.arg(tolower(method), names(constructors))
    routes <- constructors[[method]]
    if (length(routes) > 1L && "repulsion" %in% names(methodlist)) {
      repulsion <- methodlist$repulsion
      if (
        !is.character(repulsion) ||
          length(repulsion) != 1L ||
          !repulsion %in% c("exact", "bh", "fft", "mutual", "hybrid")
      ) {
        stop("repulsion must be 'exact', 'bh', 'fft', 'mutual', or 'hybrid'")
      }
      if (!is.logical(bh) || length(bh) != 1L || is.na(bh)) {
        stop("bh must be TRUE or FALSE")
      }
      if (bh && repulsion != "bh") {
        stop("bh = TRUE conflicts with repulsion = '", repulsion, "'")
      }
      if (
        !repulsion %in% c("bh", "mutual", "hybrid") &&
          (!is.null(methodlist$theta) ||
            ("theta" %in% supplied && !is.null(theta)))
      ) {
        stop("theta applies only to repulsion = 'bh', 'mutual', or 'hybrid'")
      }
      methodlist$repulsion <- NULL
      # Let the mutual and hybrid constructors supply their opening thresholds.
      if (repulsion %in% c("mutual", "hybrid") && !"theta" %in% supplied) {
        theta <- NULL
      }
    } else {
      repulsion <- if (bh) "bh" else "exact"
    }
    fn <- routes[[repulsion]]
    if (is.null(fn)) {
      unsupported_repulsion(constructors, repulsion)
    }
  }

  param_names <- names(formals(fn))
  unknown <- setdiff(names(methodlist), param_names)
  if (length(unknown)) {
    stop("Unknown method option: ", paste(unknown, collapse = ", "))
  }
  shared <- list(
    perplexity = perplexity,
    k = perplexity,
    eps = eps,
    n_threads = n_threads,
    use_cpp = use_cpp,
    theta = theta,
    inp_kernel = inp_kernel,
    nn = nn
  )
  if (custom) {
    shared <- shared[intersect(names(shared), c("perplexity", "k", supplied))]
  }
  unused <- character()
  if (!custom && warn_unused) {
    explicit <- intersect(c("inp_kernel", "nn", "theta"), supplied)
    unused <- setdiff(names(remove_nulls(shared[explicit])), param_names)
  }
  # NULL input controls leave the constructor's own kernel and NN defaults.
  shared <- remove_nulls(shared[intersect(names(shared), param_names)])
  methodlist <- lmerge(methodlist, shared)
  precomputed <- !custom &&
    method %in% c("umap", "ibumap") &&
    identical(methodlist$inp_kernel, "precomputed")
  if (precomputed) {
    methodlist$inp_kernel <- "skd"
  }
  cost <- do.call(fn, methodlist)
  if (length(unused)) {
    warning(
      "Method '",
      method,
      "' ignores ",
      paste(unused, collapse = ", "),
      call. = FALSE
    )
  }
  if (precomputed) {
    cost$precomputed_graph <- TRUE
  }
  cost$smallvis_controls <- methodlist[intersect(
    names(methodlist),
    c("perplexity", "use_cpp", "n_threads")
  )]
  if (!custom) {
    cost$smallvis_controls$method <- method
  }
  if (is.null(cost$smallvis_controls$perplexity)) {
    cost$smallvis_controls$perplexity <- methodlist$k
  }
  invisible(cost)
}
