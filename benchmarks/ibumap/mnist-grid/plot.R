library(ggplot2)
fashion <- "--fashion" %in% commandArgs(TRUE)
dataset <- if (fashion) "fashion" else "mnist"
title_name <- if (fashion) "Fashion-MNIST" else "MNIST"
out <- file.path("benchmarks/ibumap/cache", paste0(dataset, "-grid"))
input <- readRDS(file.path(out, "inputs.rds"))
class_id <- factor(input$meta$label, levels = 0:9)
class_labels <- levels(class_id)
if (fashion) {
  descriptions <- input$meta$description[match(
    class_labels,
    as.character(input$meta$label)
  )]
  stopifnot(!anyNA(descriptions))
  class_labels <- paste(class_labels, descriptions)
}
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
draw_order <- sample.int(length(class_id))

maps <- function(
  coords,
  title,
  subtitle,
  filename,
  width,
  height,
  point_size,
  mark_classes
) {
  data <- do.call(
    rbind,
    lapply(names(coords), function(panel) {
      Y <- coords[[panel]]
      data.frame(
        x = Y[, 1],
        y = Y[, 2],
        class_id = class_id,
        panel = factor(panel, levels = names(coords))
      )[draw_order, ]
    })
  )
  g <- ggplot(data, aes(x, y)) +
    geom_point(
      aes(colour = class_id),
      size = point_size,
      alpha = 0.52,
      stroke = 0
    ) +
    scale_colour_manual(values = colours, labels = class_labels) +
    facet_wrap(vars(panel), nrow = 1) +
    coord_equal() +
    labs(
      title = title,
      subtitle = subtitle,
      colour = if (fashion) NULL else "Digit"
    ) +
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
        nrow = if (fashion) 2 else 1,
        byrow = TRUE,
        override.aes = list(size = 2.4, alpha = 1)
      )
    )
  if (mark_classes) {
    centers <- do.call(
      rbind,
      lapply(split(data, list(data$panel, data$class_id)), function(part) {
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
        aes(label = class_id),
        colour = "#1C252D",
        fontface = "bold",
        size = 2.6
      )
    if (!fashion) g <- g + guides(colour = "none")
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
  paste("How the", title_name, "embedding develops"),
  "Single-bin FFT  ·  162 boxes per axis  ·  70,000 images in each panel",
  "trajectory.png",
  12,
  if (fashion) 4.85 else 4.45,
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
  paste(title_name, "after 200 ibUMAP epochs"),
  "Native zufft  ·  Same graph, start, colors and coordinate scale",
  "full-fits.png",
  10,
  if (fashion) 6.65 else 5.85,
  0.34,
  TRUE
)
