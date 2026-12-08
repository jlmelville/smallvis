library(ggplot2)
data_dir <- Sys.getenv("MNIST_DATA_DIR", "~/dev/datasets")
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
  out <- file.path("benchmarks/tsne-kernel-cache/cache", id)
  load_fit <- function(name) readRDS(file.path(out, paste0(name, "-final.rds")))
  plain <- load_fit("parseval")
  rounded <- load_fit("rounded64")
  stopifnot(identical(plain, load_fit("exact")))
  target <- read.csv(file.path(data_dir, "data", paste0(id, "-target.csv")))
  n <- nrow(plain)
  stopifnot(
    identical(dim(plain), c(70000L, 2L)),
    identical(dim(plain), dim(rounded)),
    identical(target$index, 0:(n - 1L)),
    all(target$class %in% 0:9)
  )
  set.seed(42)
  order <- sample.int(n)
  modes <- c("Parseval alone", "Rounded kernel cache")
  pts <- function(y, variant) {
    data.frame(
      x = y[order, 1],
      y = y[order, 2],
      class = factor(target$class[order], levels = 0:9),
      variant = factor(variant, levels = modes)
    )
  }
  data <- rbind(pts(plain, modes[1]), pts(rounded, modes[2]))
  labels <- if (id == "mnist") {
    as.character(0:9)
  } else {
    target$description[match(0:9, target$class)]
  }
  title <- if (id == "mnist") "MNIST" else "Fashion-MNIST"
  limits <- range(plain, rounded)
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
