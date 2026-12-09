# Ring label boxes as drawn on a `width` x `height` inch page, in inches from
# the panel's lower left corner, with the panel's side length as an attribute.
# Text is measured here with grid, independently of the package's own sizing.
ring_label_boxes <- function(p, width, height) {
  grDevices::pdf(NULL, width = width, height = height)
  on.exit(grDevices::dev.off())
  b <- ggplot2::ggplot_build(p)
  g <- ggplot2::ggplot_gtable(b)
  panel_in <- min(
    width - sum(grid::convertWidth(g$widths, "in", valueOnly = TRUE)),
    height - sum(grid::convertHeight(g$heights, "in", valueOnly = TRUE))
  )
  range_x <- b$layout$panel_params[[1]]$x.range
  range_y <- b$layout$panel_params[[1]]$y.range
  per_in <- diff(range_x) / panel_in
  ring_labels <- function(l, d) inherits(l$geom, "GeomLabel") && nrow(d) > 0 && !all(grepl("^[0-9]+$", d$label))
  keep <- mapply(ring_labels, b$plot$layers, b$data)
  d <- do.call(rbind, lapply(b$data[keep], function(x) x[c("x", "y", "label", "hjust", "vjust", "size")]))
  inches <- function(convert, extent) {
    mapply(function(label, size) {
      gp <- grid::gpar(fontsize = size * ggplot2::.pt, fontface = "bold", lineheight = 0.85)
      convert(extent(grid::textGrob(label, gp = gp)), "in", valueOnly = TRUE) + 4 / 72
    }, as.character(d$label), d$size)
  }
  w <- inches(grid::convertWidth, grid::grobWidth)
  h <- inches(grid::convertHeight, grid::grobHeight)
  x <- (d$x - range_x[1]) / per_in
  y <- (d$y - range_y[1]) / per_in
  boxes <- data.frame(
    x0 = x - d$hjust * w, x1 = x + (1 - d$hjust) * w,
    y0 = y - d$vjust * h, y1 = y + (1 - d$vjust) * h
  )
  structure(boxes, panel_in = panel_in)
}

# How far, in inches, the worst ring label box leaves the panel. At most 0
# when every label fits.
ring_label_overflow <- function(p, width, height) {
  b <- ring_label_boxes(p, width, height)
  side <- attr(b, "panel_in")
  max(-b$x0, b$x1 - side, -b$y0, b$y1 - side)
}

# Whether any two ring label boxes overlap on that page.
ring_labels_clash <- function(p, width, height) {
  b <- ring_label_boxes(p, width, height)
  pairs <- utils::combn(nrow(b), 2)
  i <- pairs[1, ]
  j <- pairs[2, ]
  any(b$x0[i] < b$x1[j] & b$x0[j] < b$x1[i] & b$y0[i] < b$y1[j] & b$y0[j] < b$y1[i])
}
