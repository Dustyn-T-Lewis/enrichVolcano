# Volcano-in-ring composite: a single Cartesian ggplot with the volcano at the
# centre and enrichment pathways wrapped around it as an outer ring. Arcs are
# drawn with ggforce::geom_arc_bar() in a coord_fixed() panel.

ev_ring_r_inner <- 4.4
ev_ring_r_outer <- 4.8

#' @keywords internal
#' @noRd
ev_ring_geometry <- function(enrich_df, term_col, padj_col, nes_col,
                             magnitude_col, genes_list,
                             gap_intra = 3, gap_split = 8,
                             arc_r0 = ev_ring_r_outer,
                             min_height = 0.05, max_height = 1.6,
                             labels = NULL, arc_span = "split") {
  if (nrow(enrich_df) == 0) {
    return(enrich_df)
  }

  ring <- enrich_df
  ring[[padj_col]][is.na(ring[[padj_col]])] <- 1
  ring[[nes_col]][is.na(ring[[nes_col]])] <- 0
  ring$.ev_clean_label <- display_labels(ring[[term_col]], labels, 15)
  ring$.ev_genes <- genes_list
  ring$.ev_is_up <- ring[[nes_col]] > 0
  ring$.ev_magnitude <- magnitude_col

  up <- ring[ring$.ev_is_up, , drop = FALSE]
  dn <- ring[!ring$.ev_is_up, , drop = FALSE]
  up <- up[order(up[[padj_col]]), , drop = FALSE]
  dn <- dn[order(dn[[padj_col]]), , drop = FALSE]
  n_up <- nrow(up)
  n_dn <- nrow(dn)

  scale_h <- function(df) {
    if (nrow(df) == 1) {
      return(arc_r0 + (min_height + max_height) / 2)
    }
    mag <- df$.ev_magnitude
    rng <- range(mag)
    if (diff(rng) <= 0) {
      return(rep(arc_r0 + (min_height + max_height) / 2, nrow(df)))
    }
    scaled <- (mag - rng[1]) / diff(rng)
    arc_r0 + min_height + (max_height - min_height) * sqrt(scaled)
  }
  if (n_up > 0) up$arc_r1_var <- scale_h(up)
  if (n_dn > 0) dn$arc_r1_var <- scale_h(dn)

  # Up terms sit in the right half and down terms in the left, both ordered from
  # the top. With arc_span = "auto", a ring whose terms all go one way uses the
  # whole circle instead, clockwise from the top. Arcs share one width, capped
  # at the width in a full ring of 12.
  n_all <- n_up + n_dn
  both <- n_up > 0 && n_dn > 0
  whole <- !both && arc_span == "auto"
  free <- if (both) 360 - 2 * gap_split else if (whole) 360 - gap_split else 180 - gap_split
  arc_w <- min(
    (free - (n_all - if (both) 2 else 1) * gap_intra) / n_all,
    (360 - 2 * gap_split - 10 * gap_intra) / 12
  )
  place <- function(df, centre, from_top) {
    n <- nrow(df)
    if (n == 0) {
      return(df)
    }
    slot <- if (from_top) seq_len(n) - 1 else n - seq_len(n)
    df$start_deg <- centre - (n * arc_w + (n - 1) * gap_intra) / 2 + slot * (arc_w + gap_intra)
    df$end_deg <- df$start_deg + arc_w
    df
  }
  up <- place(up, if (whole) 180 else 90, from_top = TRUE)
  dn <- place(dn, if (whole) 180 else 270, from_top = !both && whole)

  ring <- rbind(up, dn)
  ring$.ev_mid_deg <- (ring$start_deg + ring$end_deg) / 2
  ring$.ev_start_rad <- ring$start_deg * pi / 180
  ring$.ev_end_rad <- ring$end_deg * pi / 180
  ring$.ev_mid_rad <- ring$.ev_mid_deg * pi / 180
  ring$.ev_term_idx <- seq_len(nrow(ring))
  ring
}

# Panel width, in inches, that label room is solved for: the panel of the
# 7 x 7.5 in page that write_plot() gives each figure.
ring_panel_in <- 6.5

# Drawn width and height of each label in inches, padding included.
label_inches <- function(label, label_size, family) {
  if (grDevices::dev.cur() == 1) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
  }
  gp <- grid::gpar(fontsize = label_size * ggplot2::.pt, fontface = "bold", fontfamily = family, lineheight = 0.85)
  pad <- 4 / 72
  measure <- function(convert, extent) {
    vapply(label, function(l) convert(extent(grid::textGrob(l, gp = gp)), "in", valueOnly = TRUE),
      numeric(1),
      USE.NAMES = FALSE
    ) + pad
  }
  data.frame(w = measure(grid::convertWidth, grid::grobWidth), h = measure(grid::convertHeight, grid::grobHeight))
}

# Label boxes in plot units, growing outward from their anchors, on a panel
# with `per_in` plot units to the inch.
label_boxes <- function(x, y, hjust, vjust, size_in, per_in) {
  w <- size_in$w * per_in
  h <- size_in$h * per_in
  data.frame(x0 = x - hjust * w, x1 = x + (1 - hjust) * w, y0 = y - vjust * h, y1 = y + (1 - vjust) * h)
}

# Walks the labels by angle and pushes each outward, one box height at a time
# and at most four times, while it comes within a tenth of its size of a label
# placed before it.
stagger_labels <- function(angle, r, hjust, vjust, size_in, per_in) {
  box <- function(i) {
    label_boxes(r[i] * sin(angle[i]), r[i] * cos(angle[i]), hjust[i], vjust[i], size_in[i, ], per_in)
  }
  overlaps <- function(a, b) a$x0 < b$x1 & b$x0 < a$x1 & a$y0 < b$y1 & b$y0 < a$y1
  placed <- integer(0)
  for (i in order(angle)) {
    for (step in 1:4) {
      if (!any(overlaps(box(i), box(placed)))) break
      r[i] <- r[i] + with(box(i), y1 - y0)
    }
    placed <- c(placed, i)
  }
  r
}

# Label radii and the panel half-width, in plot units, that hold every label
# box on a panel `ring_panel_in` wide. A label's size in plot units grows with
# the limits it sets, so the half-width is iterated until it stops growing.
# `fits` is FALSE when it never does: the labels are too wide for the panel.
fit_ring_labels <- function(angle, r, hjust, vjust, size_in, floor_r) {
  half <- floor_r
  fits <- FALSE
  for (i in 1:50) {
    per_in <- 2 * half / ring_panel_in
    placed <- stagger_labels(angle, r, hjust, vjust, size_in * 1.1, per_in)
    box <- label_boxes(placed * sin(angle), placed * cos(angle), hjust, vjust, size_in, per_in)
    need <- max(floor_r, abs(unlist(box))) * 1.02
    fits <- need <= half * 1.001
    if (fits) break
    half <- need
  }
  list(r = placed, half = half, fits = fits)
}

#' @keywords internal
#' @noRd
ev_tick_data <- function(ring_data, da, gene_col, logfc_col,
                         tick_r0 = ev_ring_r_inner, tick_r1 = ev_ring_r_outer) {
  if (nrow(ring_data) == 0) {
    return(data.frame())
  }
  gene_lfc <- da[!is.na(da[[logfc_col]]),
    c(gene_col, logfc_col),
    drop = FALSE
  ]
  names(gene_lfc) <- c("gene", "logFC")
  gene_lfc <- gene_lfc[!duplicated(gene_lfc$gene), , drop = FALSE]
  pad <- 0.5 * pi / 180

  out <- lapply(seq_len(nrow(ring_data)), function(i) {
    row <- ring_data[i, ]
    genes <- intersect(row$.ev_genes[[1]], gene_lfc$gene)
    if (length(genes) == 0) {
      return(NULL)
    }
    a0 <- row$.ev_start_rad + pad
    a1 <- row$.ev_end_rad - pad
    if (a1 <= a0) a1 <- a0 + pad
    ang <- seq(a0, a1, length.out = length(genes))
    lfc <- gene_lfc$logFC[match(genes, gene_lfc$gene)]
    data.frame(
      gene = genes,
      logFC = lfc,
      direction = ifelse(lfc > 0, "up", "down"),
      x0 = tick_r0 * sin(ang), y0 = tick_r0 * cos(ang),
      x1 = tick_r1 * sin(ang), y1 = tick_r1 * cos(ang),
      stringsAsFactors = FALSE
    )
  })
  rows <- Filter(Negate(is.null), out)
  if (length(rows) == 0) {
    return(data.frame())
  }
  do.call(rbind, rows)
}


#' Volcano-in-ring composite for one contrast
#'
#' Draws a differential-abundance volcano embedded in a ring of enrichment
#' terms. Score-coloured arcs sit around the volcano; tick lines drop from the
#' arcs to each term's leading-edge genes inside the volcano.
#'
#' @section Which terms ring the volcano:
#' From the chosen contrast, terms in `databases` are kept, redundant ones are
#' hidden when `collapse = TRUE` (see [dedup_terms()]), and the `n_terms` terms with
#' the smallest `padj` below `term_threshold` are drawn, whatever their
#' direction, so the up and down halves need not match. A term found in two
#' collections is drawn once. `terms` overrides all of this with a hand-picked
#' set.
#'
#' @section Fixed layout:
#' Arcs are ordered by `padj` within each half, and arc height shows
#' `-log10(padj)` for NES and set size for other scores. Add a subtitle or a
#' panel tag with `+ ggplot2::labs()`, and set the fill limits with
#' `plot_theme(score_limits = )`.
#'
#' @section Long term names:
#' The ring is drawn smaller until every label fits the page, so long names
#' shrink the figure, and a message names any label past three lines. Give
#' those terms shorter names with `labels`; see "Make a figure fit" in
#' `vignette("enrichVolcano")`.
#'
#' @param da DA results from [as_da()]; the rows for `contrast` are drawn.
#'   Points are called significant on `padj`, or on `p` when `padj` is empty.
#'   To colour by another statistic, such as a pi-value, pass it to [as_da()]
#'   as `padj`.
#' @param enrichment An enrichment object from [as_enrichment()] or [run_enrichment()].
#' @param contrast Which contrast of `enrichment` to draw. Needed only when it
#'   holds more than one.
#' @param databases Collections to draw from, matched against the `database`
#'   column, e.g. `c("Hallmark", "GO Slim")`. `NULL` (default) draws from all.
#'   Skipped, with a note, when the object has no database labels.
#' @param collapse Hide terms flagged `"redundant"` by [dedup_terms()].
#' @param term_threshold Terms need `padj` below this to be drawn.
#' @param n_terms Most unique terms drawn, counted across both directions.
#' @param terms Optional character vector of exact term names to draw instead.
#' @param labels Term labels. `"short"` (default) or `"clean"` picks a style
#'   from the label table shipped with the package: `"short"` fits two ring
#'   lines, `"clean"` spells every word out. Your own names replace it for
#'   the terms they name, as a character vector named by term, such as
#'   `c(HALLMARK_OXIDATIVE_PHOSPHORYLATION = "Mito respiration")`, or as a data
#'   frame with `term` and `label` columns. A function takes the term names and
#'   returns one label each. A label with a line break (`\n`, typed or
#'   written as the two characters in a CSV) is not wrapped again.
#' @param p_threshold Significance cutoff for volcano points.
#' @param logfc_threshold Effect-size cutoff; a point is called up/down only
#'   when `abs(logFC) >= logfc_threshold` as well as significant.
#' @param title Plot title.
#' @param label_genes Gene symbols or accessions to label on the volcano.
#'   `NULL` (default) labels none.
#' @param volcano_radius Radius of the volcano in plot units.
#' @param ring_radius Inner radius of the enrichment ring (default 4.8), where
#'   the leading-edge tick band begins. Raise it to widen the central breathing
#'   gap around the volcano, lower it to close it. Keep it above
#'   `volcano_radius * 0.92` so the point cloud clears the ring.
#' @param ring_thickness Radial width of the tick band between `ring_radius` and
#'   the foot of the coloured arcs (default 0.55). This is the length of the
#'   leading-edge ticks; widen it to make ticks easier to read.
#' @param arc_span How a ring whose terms all go one way is laid out:
#'   `"split"` (default) keeps them in their half, up on the right and down on
#'   the left; `"auto"` spreads them over the whole circle, clockwise from the
#'   top. A ring with terms in both directions is split either way.
#' @param arc_height_range Length-2 numeric `c(min, max)` for the shortest
#'   and tallest arc; widen it to exaggerate the magnitude encoding.
#' @param label_size Text size of the term labels and the point labels.
#' @param theme Output of [plot_theme()].
#' @return A ggplot.
#' @export
#' @examples
#' da <- read_example("yvo")$da
#' ex <- as_enrichment(read.csv(system.file("extdata", "examples", "yvo_fgsea.csv.gz",
#'   package = "enrichVolcano"
#' )))
#'
#' plot_volcano_ring(da, ex, contrast = "Training_Young", title = "Training_Young")
plot_volcano_ring <- function(da, enrichment,
                              contrast = NULL,
                              databases = NULL,
                              collapse = TRUE,
                              term_threshold = 0.05,
                              n_terms = 12,
                              terms = NULL,
                              labels = "short",
                              p_threshold = 0.05,
                              logfc_threshold = 0,
                              title = NULL,
                              label_genes = NULL,
                              volcano_radius = 4.0,
                              ring_radius = 4.8,
                              ring_thickness = 0.55,
                              arc_height_range = c(0.4, 1.6),
                              arc_span = c("split", "auto"),
                              label_size = 2.8,
                              theme = plot_theme()) {
  arc_span <- rlang::arg_match(arc_span)
  validate_ring_geometry(ring_radius, volcano_radius, arc_height_range)
  tick_width <- 0.3
  label_gap <- 0.6
  point_size <- 1.1
  point_alpha <- 0.85
  count_size <- 2.4
  axis_size <- 2.2
  subtitle <- NULL

  if (!inherits(da, "enrichVolcano_da")) {
    ev_abort(
      "{.arg da} must be {.fn as_da} output, not {.cls {class(da)[1]}}.",
      class = "enrichVolcano_input_error"
    )
  }
  check_enrichment(enrichment)
  check_labels(labels)
  require_columns(da, c("gene", "logFC", "p", "padj"))
  validate_da(da)
  da <- contrast_rows(da, contrast)
  if (all(is.na(da$p)) && all(is.na(da$padj))) {
    ev_abort("The DA results have no p-values to draw a volcano from.", class = "enrichVolcano_data_error")
  }
  pval_col <- if (all(is.na(da$p))) "padj" else "p"
  score_type <- enrichment@metadata$score_type
  enrich_df <- contrast_rows(enrichment@results, contrast)
  if (is.null(terms)) enrich_df <- filter_view(enrich_df, databases, collapse)
  enrich_df <- ring_terms(enrich_df, term_threshold, n_terms, terms)
  magnitude <- default_magnitude(score_type, enrich_df$size)
  if (nrow(enrich_df) == 0) {
    ev_inform("No terms pass the selection, so the ring is empty.", class = "enrichVolcano_empty_ring")
    subtitle <- "No terms pass the selection"
  }
  has_padj <- !all(is.na(da$padj))

  pal <- theme$palette
  score_limits <- theme$score_limits %||% default_score_limits(score_type, enrichment@results, term_threshold)
  vr <- volcano_radius * 0.92
  ring_r0 <- ring_radius
  ring_r1 <- ring_radius + ring_thickness

  v <- da[!is.na(da$logFC) & !is.na(da[[pval_col]]), ,
    drop = FALSE
  ]
  v$.ev_neg_log10p <- -log10(v[[pval_col]])
  v <- v[is.finite(v$.ev_neg_log10p), , drop = FALSE]

  sig <- (if (has_padj) v$padj else v[[pval_col]]) < p_threshold
  lfc <- v$logFC
  v$.ev_direction <- ifelse(sig & lfc >= logfc_threshold, "up",
    ifelse(sig & lfc <= -logfc_threshold, "down", "ns")
  )
  n_up <- sum(v$.ev_direction == "up")
  n_down <- sum(v$.ev_direction == "down")

  x_max <- max(abs(lfc), na.rm = TRUE)
  y_max <- max(v$.ev_neg_log10p, na.rm = TRUE)
  if (!is.finite(x_max) || x_max == 0) x_max <- 1
  if (!is.finite(y_max) || y_max == 0) y_max <- 1
  v$.ev_x_plot <- lfc / x_max * vr
  v$.ev_y_plot <- v$.ev_neg_log10p / y_max * 2 * vr - vr
  v_ns <- v[v$.ev_direction == "ns", , drop = FALSE]
  v_sig <- v[v$.ev_direction != "ns", , drop = FALSE]

  v_labels <- v
  v_labels$x_plot <- v$.ev_x_plot
  v_labels$y_plot <- v$.ev_y_plot
  lab_pts <- gene_labels(v_labels, label_genes)

  mag_vec <- switch(magnitude,
    neg_log_padj = -log10(pmax(enrich_df$padj, .Machine$double.xmin)),
    size         = enrich_df$size
  )
  ring <- ev_ring_geometry(enrich_df,
    term_col = "term", padj_col = "padj",
    nes_col = "score", magnitude_col = mag_vec,
    genes_list = enrich_df$leading_edge, arc_r0 = ring_r1,
    min_height = arc_height_range[1], max_height = arc_height_range[2],
    labels = labels, arc_span = arc_span
  )
  ticks <- ev_tick_data(ring, v,
    gene_col = "gene", logfc_col = "logFC",
    tick_r0 = ring_r0, tick_r1 = ring_r1
  )

  p <- ggplot2::ggplot()

  if (nrow(ring) > 0) {
    p <- p + ggforce::geom_arc_bar(
      data = ring,
      ggplot2::aes(
        x0 = 0, y0 = 0, r0 = ring_r0, r = ring_r1,
        start = .data$.ev_start_rad, end = .data$.ev_end_rad
      ),
      fill = "grey93", colour = "grey78", linewidth = 0.15,
      inherit.aes = FALSE
    )
  }

  p <- p +
    ggplot2::geom_point(
      data = v_ns, ggplot2::aes(.data$.ev_x_plot, .data$.ev_y_plot),
      colour = pal$ns, size = point_size * 0.7, alpha = point_alpha * 0.4
    ) +
    ggplot2::geom_point(
      data = v_sig,
      ggplot2::aes(.data$.ev_x_plot, .data$.ev_y_plot, colour = .data$.ev_direction),
      size = point_size, alpha = point_alpha
    ) +
    ggplot2::scale_colour_manual(
      values = c(up = pal$up, down = pal$down), guide = "none"
    ) +
    ggplot2::annotate("segment",
      x = 0, xend = 0, y = -vr, yend = vr * 0.96,
      linewidth = 0.3, linetype = "dashed", colour = "grey50",
      arrow = ggplot2::arrow(
        length = ggplot2::unit(1.2, "mm"),
        type = "closed"
      )
    ) +
    ggplot2::annotate("segment",
      x = -vr * 0.42, xend = vr * 0.42,
      y = -vr, yend = -vr, linewidth = 0.3,
      linetype = "dashed", colour = "grey50",
      arrow = ggplot2::arrow(
        ends = "both",
        length = ggplot2::unit(1.2, "mm"),
        type = "closed"
      )
    ) +
    ggplot2::annotate("text",
      x = 0, y = vr * 1.05,
      label = "-log10 p", size = axis_size, colour = "grey40",
      parse = FALSE
    ) +
    ggplot2::annotate("text",
      x = vr * 0.45, y = -vr, label = "up",
      size = axis_size, colour = pal$up,
      fontface = "bold.italic", hjust = 0
    ) +
    ggplot2::annotate("text",
      x = -vr * 0.45, y = -vr, label = "down",
      size = axis_size, colour = pal$down,
      fontface = "bold.italic", hjust = 1
    ) +
    ggplot2::annotate("text",
      x = 0, y = -vr - 0.35, label = "log2 FC",
      size = axis_size, colour = "grey40", fontface = "bold.italic"
    )

  count_badge <- function(p, x, fill) {
    p +
      ggplot2::annotate("label",
        x = x, y = vr * 0.7, label = if (x > 0) n_up else n_down,
        size = count_size, colour = "grey20", fill = fill, fontface = "bold",
        linewidth = 0.3, label.r = ggplot2::unit(2, "pt"),
        label.padding = ggplot2::unit(2, "pt")
      ) +
      ggplot2::annotate("text",
        x = x, y = vr * 0.7, label = if (x > 0) n_up else n_down,
        size = count_size, colour = "white", fontface = "bold"
      )
  }
  p <- p |>
    count_badge(vr * 0.7, pal$up) |>
    count_badge(-vr * 0.7, pal$down)

  # An empty ring keeps the room a 15-character label would take, so its
  # volcano draws at the scale of the others.
  floor_r <- ring_r1 + arc_height_range[2] + label_gap
  if (nrow(ring) == 0) {
    placeholder <- label_inches(strrep("x", 15), label_size, theme$base_family)
    half <- fit_ring_labels(pi / 2, floor_r, 0, 0.5, placeholder, floor_r)$half
  }
  if (nrow(ring) > 0) {
    if (nrow(ticks) > 0) {
      p <- p + ggplot2::geom_segment(
        data = ticks,
        ggplot2::aes(
          x = .data$x0, y = .data$y0, xend = .data$x1,
          yend = .data$y1, colour = .data$direction
        ),
        linewidth = tick_width, alpha = 0.8, inherit.aes = FALSE
      )
    }
    p <- p +
      ggforce::geom_arc_bar(
        data = ring,
        ggplot2::aes(
          x0 = 0, y0 = 0, r0 = ring_r1, r = .data$arc_r1_var,
          start = .data$.ev_start_rad, end = .data$.ev_end_rad,
          fill = .data$score
        ),
        colour = "grey40", linewidth = 0.2, inherit.aes = FALSE
      ) +
      ggplot2::scale_fill_gradientn(
        colours = pal$nes_scale,
        values = scales::rescale(pal$nes_values),
        limits = score_limits, oob = scales::squish, name = score_type
      )
  }
  if (nrow(ring) > 0) {
    lbl <- ring
    lbl$.ev_hjust <- (1 - sin(lbl$.ev_mid_rad)) / 2
    lbl$.ev_vjust <- (1 - cos(lbl$.ev_mid_rad)) / 2
    fit <- fit_ring_labels(
      lbl$.ev_mid_rad, lbl$arc_r1_var + label_gap, lbl$.ev_hjust, lbl$.ev_vjust,
      label_inches(lbl$.ev_clean_label, label_size, theme$base_family), floor_r
    )
    long <- lbl$term[lengths(strsplit(lbl$.ev_clean_label, "\n", fixed = TRUE)) > 3]
    if (length(long) > 0) {
      ev_inform(
        c(
          "{length(long)} term label{?s} run{?s/} past three lines, so the ring draws smaller to fit: {.val {long}}.",
          i = "Shorter names go in {.arg labels}, such as {.code labels = c(TERM = \"Short name\")}.",
          i = "{.fn list_labels} shows every term and the label it gets."
        ),
        class = "enrichVolcano_long_labels"
      )
    }
    if (!fit$fits) {
      cli::cli_warn(
        c(
          "The term labels are too wide to fit a 7 in page at {.code label_size = {label_size}}.",
          i = "Shorten them or add line breaks with {.arg labels}, or lower {.arg label_size}."
        ),
        class = c("enrichVolcano_label_warning", "enrichVolcano_warning")
      )
    }
    lbl$.ev_label_r <- fit$r
    half <- fit$half
    lbl$.ev_lbl_x <- lbl$.ev_label_r * sin(lbl$.ev_mid_rad)
    lbl$.ev_lbl_y <- lbl$.ev_label_r * cos(lbl$.ev_mid_rad)
    lbl$.ev_lead_x <- (lbl$arc_r1_var + 0.1) * sin(lbl$.ev_mid_rad)
    lbl$.ev_lead_y <- (lbl$arc_r1_var + 0.1) * cos(lbl$.ev_mid_rad)
    lbl$.ev_lead_ex <- (lbl$.ev_label_r - 0.05) * sin(lbl$.ev_mid_rad)
    lbl$.ev_lead_ey <- (lbl$.ev_label_r - 0.05) * cos(lbl$.ev_mid_rad)
    lbl$.ev_lab_fill <- ifelse(lbl$.ev_is_up, pal$up, pal$down)

    p <- p +
      ggplot2::geom_segment(
        data = lbl,
        ggplot2::aes(
          x = .data$.ev_lead_x, y = .data$.ev_lead_y,
          xend = .data$.ev_lead_ex, yend = .data$.ev_lead_ey
        ),
        linewidth = 0.4, colour = "grey35", inherit.aes = FALSE
      ) +
      ggplot2::geom_label(
        data = lbl,
        ggplot2::aes(
          x = .data$.ev_lbl_x, y = .data$.ev_lbl_y,
          label = .data$.ev_clean_label, fill = NULL
        ),
        hjust = lbl$.ev_hjust, vjust = lbl$.ev_vjust,
        fill = lbl$.ev_lab_fill, colour = "white", fontface = "bold",
        size = label_size, label.padding = ggplot2::unit(2, "pt"),
        label.r = ggplot2::unit(1.5, "pt"), lineheight = 0.85,
        inherit.aes = FALSE
      )
  }

  if (nrow(lab_pts) > 0) {
    p <- p + ggrepel::geom_text_repel(
      data = lab_pts,
      ggplot2::aes(.data$x_plot, .data$y_plot, label = .data$label_text),
      size = label_size, max.overlaps = 50, force = 4, seed = 42,
      inherit.aes = FALSE
    )
  }

  p +
    ggplot2::labs(
      title = title %||% "",
      subtitle = subtitle
    ) +
    ggplot2::coord_fixed(
      xlim = c(-1, 1) * half, ylim = c(-1, 1) * half, clip = "off"
    ) +
    ggplot2::theme_void(
      base_size = theme$base_size, base_family = theme$base_family
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 0)
      ),
      plot.subtitle = ggplot2::element_text(
        face = "bold.italic", hjust = 0.5,
        colour = "grey30",
        size = ggplot2::rel(0.65),
        margin = ggplot2::margin(t = 0, b = 0)
      ),
      plot.tag = ggplot2::element_text(face = "bold"),
      plot.tag.position = c(0.02, 0.99),
      plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"),
      legend.position = "right",
      legend.key.height = ggplot2::unit(8, "mm"),
      legend.key.width = ggplot2::unit(2, "mm")
    ) +
    ggplot2::guides(fill = ggplot2::guide_colorbar(direction = "vertical"))
}

# Catches a mistuned ring_radius or arc_height_range before it draws an
# inverted or collapsed ring.
validate_ring_geometry <- function(ring_radius, volcano_radius, arc_height_range) {
  if (!is.numeric(ring_radius) || length(ring_radius) != 1L ||
    !is.finite(ring_radius) || ring_radius <= 0) {
    ev_abort(
      "{.arg ring_radius} must be a single positive number; got {.val {ring_radius}}.",
      class = "enrichVolcano_param_error"
    )
  }
  if (!is.numeric(arc_height_range) || length(arc_height_range) != 2L ||
    any(!is.finite(arc_height_range))) {
    ev_abort(
      "{.arg arc_height_range} must be a length-2 numeric {.code c(min, max)}.",
      class = "enrichVolcano_param_error"
    )
  }
  if (arc_height_range[1] < 0 || arc_height_range[2] < arc_height_range[1]) {
    ev_abort(
      c("{.arg arc_height_range} must be {.code c(min, max)} with `0 <= min <= max`.",
        "i" = "Got {.val {arc_height_range}}."
      ),
      class = "enrichVolcano_param_error"
    )
  }
  if (ring_radius < volcano_radius) {
    cli::cli_warn(
      c(
        paste(
          "{.arg ring_radius} ({ring_radius}) is below {.arg volcano_radius}",
          "({volcano_radius}); the volcano will spill over the ring."
        ),
        "i" = "Raise {.arg ring_radius} or lower {.arg volcano_radius}."
      ),
      class = c("enrichVolcano_param_warning", "enrichVolcano_warning")
    )
  }
  invisible(TRUE)
}
