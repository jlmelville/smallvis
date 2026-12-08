# Compare raw forces, Z and the downstream gradient across separate builds.
args <- commandArgs(TRUE)
build <- match.arg(args[1], c("baseline", "fused", "spectral"))
dir <- "benchmarks/tsne-fft-passes"
cache <- file.path(dir, "cache")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
stopifnot(requireNamespace("zufft", quietly = TRUE))
small <- identical(args[2], "smoke")
i <- 0:30
# Before width rounding, the real grid is 225 by 300.
Y0 <- cbind(36.5 * i / 30, 50 * ((7 * i) %% 31) / 30)
layouts <- list(rect = Y0, swapped = Y0[, 2:1], shifted = Y0 + 1e5)
if (!small) {
  for (d in c("mnist", "fashion")) {
    for (iter in c(0, 100, 300, 1000)) {
      layouts[[paste(d, iter, sep = "-")]] <- readRDS(file.path(
        "benchmarks/tsne-kernel-cache/cache",
        d,
        paste0("coords-", iter, ".rds")
      ))
    }
  }
}
relative <- function(a, b) {
  sqrt(sum((a - b)^2) / max(sum(b^2), .Machine$double.xmin))
}
results <- list()
for (levels in c(-1L, 64L)) {
  for (moments in c(FALSE, TRUE)) {
    sums <- smallvis:::zufft_tsne_sums(
      1,
      4L,
      TRUE,
      kernel_levels = levels,
      three_field = moments
    )
    for (name in names(layouts)) {
      Y <- layouts[[name]]
      full <- sums(Y)
      score <- sums(Y, TRUE)$Z
      file <- file.path(cache, paste0(name, "-", levels, "-", moments, ".rds"))
      real <- grepl("^(mnist|fashion)-", name)
      if (real) {
        parts <- strsplit(name, "-", fixed = TRUE)[[1]]
        P <- readRDS(file.path(
          "benchmarks/tsne-kernel-cache/cache",
          parts[1],
          "P.rds"
        ))
        G <- smallvis:::cauchy_tsne_gradient(
          list(P = if (parts[2] == "0") 12 * P else P),
          Y,
          full,
          .Machine$double.eps,
          4L
        )$G
      } else {
        G <- NULL
      }
      if (build == "baseline") {
        saveRDS(list(full = full, score = score, G = G), file, compress = FALSE)
      } else {
        ref <- readRDS(file)
        stopifnot(identical(full, ref$full), identical(G, ref$G))
        if (build == "fused" || !moments) {
          stopifnot(identical(score, ref$score))
        }
        results[[length(results) + 1L]] <- data.frame(
          build,
          layout = name,
          levels,
          moments,
          force = relative(full$force, ref$full$force),
          gradient = if (real) relative(G, ref$G) else NA_real_,
          full_Z = abs(full$Z / ref$full$Z - 1),
          score_Z = abs(score / ref$score - 1),
          score_vs_full = abs(score / full$Z - 1)
        )
      }
    }
  }
}
if (build != "baseline") {
  d <- do.call(rbind, results)
  print(sapply(d[5:9], function(x) {
    if (any(is.finite(x))) max(x, na.rm = TRUE) else NA_real_
  }))
  stopifnot(
    max(
      d$force,
      d$full_Z,
      d$score_Z,
      d$score_vs_full,
      d$gradient,
      na.rm = TRUE
    ) <
      1e-10
  )
  if (!small) {
    write.csv(
      d,
      file.path(dir, paste0(build, "-agreement.csv")),
      row.names = FALSE
    )
  }
}
