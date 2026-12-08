# Score independently after the timed public fits.
args <- commandArgs(TRUE)
dir <- if (length(args)) args[1] else "benchmarks/tsne-kernel-cache"
other <- if (length(args) >= 2L) args[2] else "rounded64"
baseline <- if (length(args) >= 3L) args[3] else "parseval"
quality <- list()
for (dataset in c("mnist", "fashion")) {
  out <- file.path(dir, "cache", dataset)
  input <- readRDS(file.path(
    "benchmarks/tsne-parseval/cache",
    dataset,
    "inputs.rds"
  ))
  P <- readRDS(file.path(
    "benchmarks/tsne-kernel-cache/cache",
    dataset,
    "P.rds"
  ))
  target <- input$neighbors$idx[, 1:15]
  variants <- c(baseline, other, if (length(args) > 3L) args[-(1:3)])
  for (variant in variants) {
    Y <- readRDS(file.path(out, paste0(variant, "-final.rds")))
    Z <- smallvis:::mutual_cauchy_cpp(Y, 0, TRUE, 4L)$Z
    kl <- sum(P@x * log(P@x)) +
      smallvis:::cauchy_edge_loss_cpp(P@i, P@p, P@x, Y, log(Z), 4L)
    neighbors <- RANN::nn2(Y, k = 16, eps = 0)$nn.idx
    overlap <- vapply(
      seq_len(nrow(Y)),
      function(i) {
        ids <- head(neighbors[i, neighbors[i, ] != i], 15)
        mean(ids %in% target[i, ])
      },
      numeric(1)
    )
    quality[[length(quality) + 1L]] <- data.frame(
      dataset,
      variant,
      direct_kl = kl,
      overlap15 = mean(overlap)
    )
  }
}
result <- do.call(rbind, quality)
print(result)
write.csv(result, file.path(dir, "quality.csv"), row.names = FALSE)
