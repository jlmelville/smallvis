stopifnot(requireNamespace("zufft", quietly = TRUE))
# Stretch a single source along x on an otherwise fixed final layout.
a <- 1.57694346046584
b <- 0.8950608779639974
cap <- uniroot(
  function(r) 2 * b / ((0.001 + r^2) * (1 + a * r^(2 * b))) - 4,
  c(0, 2),
  tol = 1e-12
)$root
rel <- function(x, y) sqrt(sum((x - y)^2) / sum(y^2))
clip <- function(x) x * pmin(1, 4 / (sqrt(rowSums(x^2)) + 1e-12))
rows <- list()
for (d in c("mnist", "fashion")) {
  path <- file.path("benchmarks/ibumap/cache", paste0(d, "-grid"))
  input <- readRDS(file.path(path, "inputs.rds"))
  original <- readRDS(file.path(path, "final-coordinates.rds"))[["single-162"]]
  outlier <- which.max(original[, 1])
  idx <- input$targets
  wt <- 5 *
    smallvis:::ibumap_graph(input$graph, 200L)$degree[idx] /
    (2 * nrow(original))
  for (factor in c(1, 4, 16)) {
    Y <- original
    if (factor > 1) {
      Y[outlier, 1] <- min(Y) + factor * diff(range(Y))
    }
    ref <- t(vapply(
      idx,
      function(i) {
        dx <- Y[i, 1] - Y[, 1]
        dy <- Y[i, 2] - Y[, 2]
        k <- smallvis:::ibumap_kernel(dx^2 + dy^2, a, b, 1)
        c(sum(k * dx), sum(k * dy))
      },
      numeric(2)
    ))
    for (mode in c("single", "half-bilinear", "full-bilinear", "split-one")) {
      field <- smallvis:::ibumap_fft
      observe <- function(workspace, Y, boxes, width, origin, bilinear) {
        mesh <<- c(boxes, width)
        smallvis:::ibumap_zufft_field_cpp(
          workspace,
          Y,
          boxes,
          width,
          origin,
          mode != "single"
        )
      }
      environment(field) <- list2env(
        list(ibumap_zufft_field_cpp = observe),
        parent = environment(field)
      )
      ws <- smallvis:::ibumap_zufft_workspace_cpp(a, b, 1)
      evaluate <- function() {
        if (mode != "split-one") {
          return(field(Y, a, b, 1, NULL, ws, mode == "half-bilinear"))
        }
        # Diagnostic with the moved point known. Keep all its interactions exact.
        core <- Y[-outlier, , drop = FALSE]
        dx <- core[, 1] - Y[outlier, 1]
        dy <- core[, 2] - Y[outlier, 2]
        k <- smallvis:::ibumap_kernel(dx^2 + dy^2, a, b, 1)
        cross <- cbind(k * dx, k * dy)
        res <- matrix(0, nrow(Y), 2L)
        res[-outlier, ] <- field(core, a, b, 1, NULL, ws, TRUE) + cross
        res[outlier, ] <- -colSums(cross)
        res
      }
      value <- evaluate()[idx, , drop = FALSE]
      elapsed <- system.time(
        for (i in 1:12) {
          repeat_value <- evaluate()
        }
      )[["elapsed"]]
      stopifnot(identical(value, repeat_value[idx, , drop = FALSE]))
      rows[[length(rows) + 1L]] <- data.frame(
        dataset = d,
        factor,
        mode,
        warm_ms = 1000 * elapsed / 12,
        boxes = mesh[1],
        width = mesh[2],
        width_over_cap = mesh[2] / cap,
        raw_error = rel(value, ref),
        displacement_error = rel(clip(wt * value), clip(wt * ref))
      )
    }
  }
}
write.csv(
  do.call(rbind, rows),
  "benchmarks/fft-followup/ibumap-stretch.csv",
  row.names = FALSE
)
