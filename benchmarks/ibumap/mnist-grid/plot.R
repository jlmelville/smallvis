library(ggplot2)
out <- "benchmarks/ibumap/cache/mnist-grid"
input <- readRDS(file.path(out, "inputs.rds"))
digit <- factor(input$meta$label, levels = 0:9)
colours <- c(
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
set.seed(42)
draw_order <- sample.int(length(digit))

maps <- function(
  coords,
  title,
  subtitle,
  filename,
  width,
  height,
  point_size,
  mark_digits
) {
  data <- do.call(
    rbind,
    lapply(names(coords), function(panel) {
      Y <- coords[[panel]]
      data.frame(
        x = Y[, 1],
        y = Y[, 2],
        digit = digit,
        panel = factor(panel, levels = names(coords))
      )[draw_order, ]
    })
  )
  g <- ggplot(data, aes(x, y)) +
    geom_point(
      aes(colour = digit),
      size = point_size,
      alpha = 0.52,
      stroke = 0
    ) +
    scale_colour_manual(values = colours) +
    facet_wrap(vars(panel), nrow = 1) +
    coord_equal() +
    labs(title = title, subtitle = subtitle, colour = "Digit") +
    theme_void(base_family = "Helvetica") +
    theme(
      plot.title = element_text(size = 20, face = "bold", colour = "#202930"),
      plot.subtitle = element_text(
        size = 11,
        colour = "#53616B",
        margin = margin(4, 0, 10, 0)
      ),
      strip.text = element_text(
        size = 11,
        face = "bold",
        margin = margin(4, 0, 5, 0)
      ),
      plot.title.position = "plot",
      plot.margin = margin(14, 16, 8, 16),
      panel.spacing = grid::unit(0.6, "lines"),
      legend.position = "bottom"
    ) +
    guides(
      colour = guide_legend(
        nrow = 1,
        override.aes = list(size = 2.4, alpha = 1)
      )
    )
  if (mark_digits) {
    centers <- do.call(
      rbind,
      lapply(split(data, list(data$panel, data$digit)), function(part) {
        near <- (part$x - median(part$x))^2 + (part$y - median(part$y))^2
        part[which.min(near), ]
      })
    )
    g <- g +
      geom_point(
        data = centers,
        shape = 21,
        fill = "white",
        colour = "#454F59",
        size = 4.3,
        stroke = 0.3
      ) +
      geom_text(
        data = centers,
        aes(label = digit),
        colour = "#1C252D",
        fontface = "bold",
        size = 2.6
      ) +
      guides(colour = "none")
  }
  ggsave(
    file.path(out, filename),
    g,
    device = ragg::agg_png,
    width = width,
    height = height,
    dpi = 155,
    bg = "white"
  )
}
trajectory <- readRDS(file.path(out, "trajectory.rds"))[c(
  "0",
  "10",
  "100",
  "200"
)]
names(trajectory) <- c(
  "Spectral start",
  "10 epochs",
  "100 epochs",
  "200 epochs"
)
maps(
  trajectory,
  "How the MNIST embedding develops",
  "Single-bin FFT  ·  162 boxes per axis  ·  70,000 images in each panel",
  "trajectory.png",
  12,
  4.45,
  0.26,
  FALSE
)
fits <- readRDS(file.path(out, "final-coordinates.rds"))
display <- function(id) {
  parts <- strsplit(id, "-", fixed = TRUE)[[1]]
  sprintf(
    "%s  ·  %s × %s",
    if (parts[1] == "single") "Single-bin" else "Bilinear",
    parts[2],
    parts[2]
  )
}
names(fits) <- vapply(names(fits), display, "")
maps(
  fits,
  "MNIST after 200 ibUMAP epochs",
  "Native zufft  ·  Same graph, start, digit colors and coordinate scale",
  "full-fits.png",
  10,
  5.85,
  0.34,
  TRUE
)
