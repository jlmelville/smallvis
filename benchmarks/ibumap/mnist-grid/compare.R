# Run from the repository root with the experimental build on R_LIBS.
library(smallvis)
stopifnot(requireNamespace("zufft", quietly = TRUE))
fashion <- "--fashion" %in% commandArgs(TRUE)
dataset <- if (fashion) "fashion" else "mnist"
out <- file.path("benchmarks/ibumap/cache", paste0(dataset, "-grid"))
curve_a <- 1.57694346046584
curve_b <- 0.8950608779639974
new_workspace <- function() {
  smallvis:::ibumap_zufft_workspace_cpp(curve_a, curve_b, 1)
}
mesh_width <- function(span, boxes) 2^(ceiling(64 * log2(span / boxes)) / 64)
clip <- function(repel, alpha) {
  repel * pmin(1, 4 * alpha / (sqrt(rowSums(repel^2)) + 1e-12))
}
rel_error <- function(estimate, truth) {
  sqrt(sum((estimate - truth)^2) / sum(truth^2))
}
fit_graph <- function(backend) {
  smallvis(
    input$graph,
    inp_kernel = "precomputed",
    Y_init = input$init,
    method = list("ibumap", fft_backend = backend),
    epoch_callback = FALSE,
    verbose = FALSE
  )
}
with_field <- function(field, backend) {
  testthat::with_mocked_bindings(
    fit_graph(backend),
    ibumap_fft = field,
    .package = "smallvis"
  )
}
native <- smallvis:::ibumap_zufft_field_cpp

# Compute the grid quadratic form directly on a tiny mesh to check both
# interpolation conventions, including the lower/upper clamped boundaries.
smoke <- function() {
  Y <- rbind(c(0, 0), c(0.5, 2.7), c(1.8, 0.6), c(3.2, 0.9), c(3.8, 3.9))
  centers <- as.matrix(expand.grid(x = 0.5:3.5, y = 0.5:3.5))
  Ds <- as.matrix(dist(centers))^2
  K <- smallvis:::ibumap_kernel(Ds, curve_a, curve_b, 1)
  for (bilinear in c(FALSE, TRUE)) {
    S <- matrix(0, nrow(Y), nrow(centers))
    for (i in seq_len(nrow(Y))) {
      if (bilinear) {
        pos <- pmax(0.5, pmin(3.5, Y[i, ]))
        S[i, ] <- pmax(0, 1 - abs(pos[1] - centers[, 1])) *
          pmax(0, 1 - abs(pos[2] - centers[, 2]))
      } else {
        S[i, 1 + floor(Y[i, 1]) + 4 * floor(Y[i, 2])] <- 1
      }
    }
    A <- S %*% K %*% t(S)
    ref <- rowSums(A) * Y - A %*% Y
    field <- native(new_workspace(), Y, 4L, 1, 0, bilinear)
    stopifnot(max(abs(field - ref)) < 1e-12, all(abs(rowSums(S) - 1) < 1e-14))
  }
}
smoke()
if ("--smoke" %in% commandArgs(TRUE)) {
  quit()
}
input <- readRDS(file.path(out, "inputs.rds"))

capture_trajectory <- function() {
  frames <- vector("list", 201)
  records <- vector("list", 200)
  mesh <- NULL
  # Observe the grid and width chosen by the shipped R FFT evaluator.
  observed_fft <- smallvis:::ibumap_fft
  observe_grid <- function(grid, ...) {
    mesh <<- c(boxes = grid$nodes[1], width = parent.frame()$width)
    smallvis:::fft_grid_convolver(grid, ...)
  }
  observe_native <- function(workspace, Y, boxes, width, origin, bilinear) {
    mesh <<- c(boxes = boxes, width = width)
    native(workspace, Y, boxes, width, origin, bilinear)
  }
  environment(observed_fft) <- list2env(
    list(
      fft_grid_convolver = observe_grid,
      ibumap_zufft_field_cpp = observe_native
    ),
    parent = environment(observed_fft)
  )
  weight <- 5 *
    smallvis:::ibumap_graph(input$graph, 200L)$degree /
    (2 * nrow(input$init))
  epoch <- -1L
  capture <- function(Y, ...) {
    epoch <<- epoch + 1L
    alpha <- 1 - max(0, epoch - 1L) / 200
    frames[[epoch + 1L]] <<- Y
    raw <- observed_fft(Y, ...)
    norm <- sqrt(rowSums((raw * (alpha * weight))^2))
    records[[epoch + 1L]] <<- data.frame(
      epoch = epoch,
      alpha = alpha,
      boxes = unname(mesh["boxes"]),
      width = unname(mesh["width"]),
      span = diff(range(Y)),
      clip_fraction = mean(norm + 1e-12 > 4 * alpha)
    )
    raw
  }
  backend <- if (fashion) "zufft" else "stats"
  result <- with_field(capture, backend)
  frames[[201]] <- result
  saved <- "benchmarks/ibumap/cache/local-mnist/embedding.rds"
  if (!fashion && file.exists(saved)) {
    previous <- as.matrix(readRDS(saved)[c("x", "y")])
    stopifnot(max(abs(previous - result)) == 0)
    message(
      "Captured stats trajectory reproduces the saved final MNIST coordinates exactly."
    )
  }
  names(frames) <- 0:200
  saveRDS(frames, file.path(out, "trajectory.rds"), compress = FALSE)
  log <- do.call(rbind, records)
  stopifnot(all(log$boxes == 162), all(is.finite(log$clip_fraction)))
  write.csv(log, file.path(out, "epochs.csv"), row.names = FALSE)
  frames
}
replay_only <- "--replay" %in% commandArgs(TRUE)
frames <- if (replay_only) {
  readRDS(file.path(out, "trajectory.rds"))
} else {
  capture_trajectory()
}
# Epoch 0 exercises the displacement clip at the spectral start.
stages <- c(0L, 10L, 100L, 199L) # completed updates before the next force evaluation
design <- data.frame(
  method = c("single", "bilinear", "single", "bilinear"),
  boxes = c(162L, 162L, 81L, 81L)
)
design$id <- paste(design$method, design$boxes, sep = "-")
if (fashion) {
  design <- design[design$id %in% c("single-162", "bilinear-81"), ]
}
targets <- input$targets
wt <- 5 *
  smallvis:::ibumap_graph(input$graph, 200L)$degree[targets] /
  (2 * nrow(input$init))
direct_rows <- function(Y) {
  t(vapply(
    targets,
    function(i) {
      dx <- Y[i, 1] - Y[, 1]
      dy <- Y[i, 2] - Y[, 2]
      k <- smallvis:::ibumap_kernel(dx^2 + dy^2, curve_a, curve_b, 1)
      c(sum(k * dx), sum(k * dy))
    },
    numeric(2)
  ))
}
evaluate <- function(Y, variant, workspace) {
  lim <- range(Y)
  native(
    workspace,
    Y,
    variant$boxes,
    mesh_width(diff(lim), variant$boxes),
    lim[1L],
    variant$method == "bilinear"
  )
}
errors <- timings <- list()
for (epoch in stages) {
  Y <- frames[[as.character(epoch)]]
  ref <- direct_rows(Y)
  alpha <- 1 - max(epoch - 1L, 0L) / 200
  disp <- clip(ref * (alpha * wt), alpha)
  workspaces <- lapply(design$id, function(id) new_workspace())
  for (v in seq_len(nrow(design))) {
    variant <- design[v, ]
    raw <- evaluate(Y, variant, workspaces[[v]])[targets, ]
    err <- rel_error(clip(raw * (alpha * wt), alpha), disp)
    errors[[length(errors) + 1L]] <- data.frame(
      epoch,
      id = variant$id,
      raw_error = rel_error(raw, ref),
      displacement_error = err
    )
  }
  # Rotate timing positions and reverse the order halfway through.
  for (block in 1:8) {
    order <- ((seq_len(nrow(design)) + block - 2L) %% nrow(design)) + 1L
    if (block > 4L) {
      order <- rev(order)
    }
    for (v in order) {
      variant <- design[v, ]
      ws <- workspaces[[v]]
      elapsed <- system.time(
        for (i in 1:12) {
          evaluate(Y, variant, ws)
        }
      )[["elapsed"]]
      timings[[length(timings) + 1L]] <- data.frame(
        epoch,
        block,
        id = variant$id,
        field_ms = 1000 * elapsed / 12
      )
    }
  }
}
errors <- do.call(rbind, errors)
timings <- do.call(rbind, timings)
write.csv(errors, file.path(out, "field-errors.csv"), row.names = FALSE)
write.csv(timings, file.path(out, "field-times.csv"), row.names = FALSE)
benchmark <- merge(errors, aggregate(field_ms ~ epoch + id, timings, median))
print(benchmark)
if (fashion) {
  fit_ids <- design$id
} else {
  control <- benchmark[benchmark$id == "single-162", ]
  qualified <- vapply(
    design$id,
    function(id) {
      v <- benchmark[benchmark$id == id, ]
      all(
        v$displacement_error <=
          control$displacement_error[match(v$epoch, control$epoch)]
      )
    },
    logical(1)
  )
  medians <- tapply(timings$field_ms, timings$id, median)
  pass <- names(qualified)[qualified]
  winner <- pass[which.min(medians[pass])]
  message("Selected ", winner, " for paired full fits.")
  if (!replay_only) {
    writeLines(winner, file.path(out, "winner.txt"))
  }
  fit_ids <- unique(c("single-162", winner))
}
if (replay_only) {
  quit()
}

fit_variant <- function(id) {
  if (id %in% c("single-162", "bilinear-81")) {
    backend <- if (id == "single-162") "zufft" else "zufft-bilinear"
    return(fit_graph(backend))
  }
  variant <- design[match(id, design$id), ]
  fixed_field <- function(Y, a, b, gamma, transform, workspace, ...) {
    evaluate(Y, variant, workspace)
  }
  with_field(fixed_field, "zufft")
}
# Warm the evaluator and keep trajectory capture, scoring, and plots outside fit timing.
plain <- fit_graph("zufft")
if (fashion) {
  stopifnot(identical(plain, frames[["200"]]))
  invisible(fit_variant("bilinear-81"))
}
fits <- list()
results <- list()
blocks <- if (fashion) 8L else 4L
for (block in seq_len(blocks)) {
  ids <- fit_ids
  if (block %% 2L == 0L) {
    ids <- rev(ids)
  }
  for (id in ids) {
    elapsed <- system.time(Y <- fit_variant(id))[["elapsed"]]
    stopifnot(identical(dim(Y), dim(input$init)), all(is.finite(Y)))
    if (id == "single-162") {
      stopifnot(identical(Y, plain))
    }
    if (!is.null(fits[[id]])) {
      stopifnot(identical(Y, fits[[id]]))
    }
    fits[[id]] <- Y
    results[[length(results) + 1L]] <- data.frame(block, id, seconds = elapsed)
    message(sprintf("Pair %d  %s  %.3f s", block, id, elapsed))
  }
}
write.csv(
  do.call(rbind, results),
  file.path(out, "fit-times.csv"),
  row.names = FALSE
)
saveRDS(fits, file.path(out, "final-coordinates.rds"))
quality <- lapply(names(fits), function(id) {
  Y <- fits[[id]]
  low <- FNN::get.knn(Y, k = 15L, algorithm = "kd_tree")$nn.index
  stopifnot(all(low != seq_len(nrow(Y))), !anyDuplicated(as.data.frame(Y)))
  # The saved exact search supplies 15 non-self neighbors for every image.
  overlap <- vapply(
    1:15,
    function(j) sum(input$neighbors == low[, j]),
    numeric(1)
  )
  pairs <- input$pairs
  layout_distance <- sqrt(rowSums((Y[pairs[, 1], ] - Y[pairs[, 2], ])^2))
  data.frame(
    id,
    overlap15 = sum(overlap) / length(low),
    distance_spearman = cor(
      input$pixel_distance,
      layout_distance,
      method = "spearman"
    )
  )
})
quality <- do.call(rbind, quality)
print(quality)
write.csv(quality, file.path(out, "quality.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
