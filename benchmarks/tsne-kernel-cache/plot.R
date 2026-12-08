library(ggplot2)
data_dir <- Sys.getenv("MNIST_DATA_DIR", "~/dev/datasets")
three_field <- "--three-field" %in% commandArgs(TRUE)
rounded <- "--rounded" %in% commandArgs(TRUE)
study <- if (three_field) "tsne-three-field" else "tsne-kernel-cache"
variant <- if (three_field) "three_field" else "rounded64"
baseline <- "parseval"
modes <- c(
  "Parseval alone",
  if (three_field) "Three-field normalization" else "Rounded kernel cache"
)
if (rounded) {
  stopifnot(three_field)
  study <- file.path(study, "rounded-cache")
  baseline <- "rounded64"
  variant <- "rounded_three_field"
  modes <- c("Cached Parseval", "Cached three-field normalization")
}
passes <- "--passes" %in% commandArgs(TRUE)
if (passes) {
  study <- "tsne-fft-passes"
  modes <- c(
    "Parseval with fused interpolation",
    "Cached three-field with spectral scoring"
  )
}
args <- commandArgs(TRUE)
custom <- length(args) > 0 && args[1] == "--compare"
if (custom) {
  stopifnot(length(args) == 6L)
  study <- args[2]
  baseline <- args[3]
  variant <- args[4]
  modes <- args[5:6]
}
cols <- c(
  "#2673B4",
  "#E7851B",
  "#318D5A",
  "#CD4B50",
  "#9065AA",
  "#936343",
  "#CC6094",
  "#566575",
  "#A19A2F",
  "#238F9F"
)
names(cols) <- 0:9
for (id in c("mnist", "fashion")) {
  out <- file.path("benchmarks", study, "cache", id)
  load_fit <- function(name) readRDS(file.path(out, paste0(name, "-final.rds")))
  if (passes) {
    matched_fit <- function(build, method) {
      path <- file.path("benchmarks", study, "cache", build)
      file <- paste0(method, "-final.rds")
      coords <- readRDS(file.path(path, build, id, file))
      stopifnot(identical(
        coords,
        readRDS(file.path(path, "baseline", id, file))
      ))
      coords
    }
    plain <- matched_fit("fused", "parseval")
    candidate <- matched_fit("spectral", "rounded_three_field")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
  } else {
    plain <- load_fit(baseline)
    candidate <- load_fit(variant)
    if (!three_field && !custom) stopifnot(identical(plain, load_fit("exact")))
  }
  target <- read.csv(file.path(data_dir, "data", paste0(id, "-target.csv")))
  n <- nrow(plain)
  stopifnot(
    identical(dim(plain), c(70000L, 2L)),
    identical(dim(plain), dim(candidate)),
    identical(target$index, 0:(n - 1L)),
    all(target$class %in% 0:9)
  )
  set.seed(42)
  order <- sample.int(n)
  pts <- function(y, variant) {
    data.frame(
      x = y[order, 1],
      y = y[order, 2],
      class = factor(target$class[order], levels = 0:9),
      variant = factor(variant, levels = modes)
    )
  }
  data <- rbind(pts(plain, modes[1]), pts(candidate, modes[2]))
  labels <- if (id == "mnist") {
    as.character(0:9)
  } else {
    target$description[match(0:9, target$class)]
  }
  title <- if (id == "mnist") "MNIST" else "Fashion-MNIST"
  limits <- range(plain, candidate)
  g <- ggplot(data, aes(x, y, colour = class)) +
    geom_point(size = 0.32, stroke = 0, alpha = 0.68) +
    facet_wrap(vars(variant), nrow = 1) +
    coord_fixed(xlim = limits, ylim = limits, expand = FALSE) +
    scale_colour_manual(values = cols, labels = labels) +
    labs(title = title, colour = NULL) +
    guides(
      colour = guide_legend(
        nrow = if (id == "mnist") 1 else 2,
        byrow = TRUE,
        override.aes = list(alpha = 1, size = 2.9)
      )
    ) +
    theme_void(base_family = "Helvetica") +
    theme(
      plot.title = element_text(
        size = 18,
        face = "bold",
        colour = "#202930",
        margin = margin(0, 0, 7, 0)
      ),
      strip.text = element_text(
        size = 12,
        face = "bold",
        colour = "#384451",
        margin = margin(0, 0, 5, 0)
      ),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      legend.margin = margin(4, 0, 0, 0),
      panel.spacing = grid::unit(10, "pt"),
      plot.margin = margin(12, 14, 6, 14)
    )
  ggsave(
    file.path(out, "final-comparison.png"),
    g,
    device = ragg::agg_png,
    width = 10.2,
    height = if (id == "mnist") 5.8 else 6.05,
    dpi = 155,
    bg = "white"
  )
}
