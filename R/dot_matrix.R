#' Dot matrix of enrichment terms across contrasts
#'
#' One row per term and one column per contrast, so a set of contrasts can be
#' read at once: which terms move, in which direction, and where they are
#' significant.
#'
#' @section Reading it:
#' Fill is the score, on the same scale as the ring. Dot area is
#' \eqn{-\log_{10}} of the adjusted p-value, capped at 4 so one extreme term
#' does not shrink the rest. A black ring marks the cells below
#' `term_threshold`; read significance from the ring, not from dot size,
#' because area is judged less accurately than position (Cleveland and McGill
#' 1984). The layout follows `clusterProfiler::dotplot()` for
#' `compareCluster()` results (Wu et al. 2021).
#'
#' @section Which terms are drawn:
#' Contrasts are taken in column order. Each contributes its `n_terms` most
#' significant terms in each direction that an earlier contrast has not
#' already taken, so every term appears once. Rows are grouped by the contrast
#' that chose them, and a box marks that contrast's column within its group.
#' With `terms`, exactly those terms are drawn, each grouped under the contrast
#' where it is most significant. Terms flagged redundant by [dedup_terms()]
#' are not chosen while `collapse = TRUE`.
#'
#' @section Strips:
#' `leading_edge = TRUE` adds a bar per row: the share of the set's genes in
#' the leading edge, in the contrast that chose the row. It needs results that
#' carry leading edges (fgsea), and takes the group's colour. `counts = TRUE`
#' adds bars under the grid: the number of significant terms per contrast, up
#' above zero and down below, stacked by database. The score and FDR keys then
#' sit to the left of the bars and the database key to their right; set its
#' colours with `plot_theme(database_colours = )`.
#'
#' @section Groups and dot size:
#' Each contrast has a colour: its name under the grid, the box naming its
#' group on the left, the tint behind its rows and its leading-edge bars. Set
#' them with `plot_theme(contrast_colours = )`. Names run up the side when every group is tall enough for its name on
#' the 7.5 in page [write_plot()] gives, and across otherwise. Dots shrink as
#' rows are added so that they never touch on that page.
#'
#' @section Many rows:
#' Past about 30 rows the default page is crowded. Give [write_plot()] a
#' taller one, about 0.18 in per row plus 2 in; see "Make a figure fit" in
#' `vignette("enrichVolcano")`.
#'
#' @param contrasts Contrasts to draw, in column order. `NULL` draws all.
#' @param databases Databases to draw. `NULL` draws all.
#' @param collapse Leave out terms [dedup_terms()] flagged redundant.
#' @param term_threshold Adjusted p-value below which a term is significant.
#' @param n_terms Terms each contrast contributes in each direction.
#' @param terms Terms to draw instead of the automatic selection.
#' @param labels As in [plot_volcano_ring()]. Each label is drawn on one line
#'   and cut at 50 characters.
#' @param leading_edge,counts Add the strips described above.
#' @inheritParams plot_volcano_ring
#'
#' @return A ggplot, or a patchwork when a strip is added. A long matrix needs
#'   a taller page: set `height` in [write_plot()].
#' @references
#' Cleveland WS, McGill R (1984). Graphical perception: theory,
#' experimentation, and application to the development of graphical methods.
#' Journal of the American Statistical Association 79(387):531-554.
#' \doi{10.1080/01621459.1984.10478080}
#'
#' Wu T, Hu E, Xu S, et al. (2021). clusterProfiler 4.0: a universal
#' enrichment tool for interpreting omics data. The Innovation 2(3):100141.
#' \doi{10.1016/j.xinn.2021.100141}
#' @family plots
#' @export
#' @examples
#' ex <- as_enrichment(read.csv(system.file("extdata", "examples", "yvo_fgsea.csv.gz",
#'   package = "enrichVolcano"
#' )))
#' plot_dot_matrix(ex, n_terms = 3)
plot_dot_matrix <- function(enrichment, contrasts = NULL, databases = NULL, collapse = TRUE,
                            term_threshold = 0.05, n_terms = 5, terms = NULL, labels = "short",
                            leading_edge = FALSE, counts = FALSE, title = NULL, theme = plot_theme()) {
  check_enrichment(enrichment)
  check_labels(labels)
  score_type <- enrichment@metadata$score_type
  shown <- filter_view(enrichment@results, databases, collapse = FALSE)
  available <- unique(shown$contrast)
  contrasts <- contrasts %||% available
  if (!all(contrasts %in% available)) {
    ev_abort(
      "No contrast {.val {setdiff(contrasts, available)}} in {.arg enrichment}; it holds {.val {available}}.",
      class = "enrichVolcano_input_error"
    )
  }
  shown <- shown[shown$contrast %in% contrasts & !is.na(shown$padj), , drop = FALSE]
  view <- filter_view(shown, NULL, collapse)
  rows <- matrix_terms(view, contrasts, term_threshold, n_terms, terms)

  cells <- shown[shown$term %in% rows$term, , drop = FALSE]
  cells$contrast <- factor(cells$contrast, contrasts)
  cells$block <- rows$block[match(cells$term, rows$term)]
  cells$term <- factor(cells$term, rev(rows$term))
  cells$neg_log_fdr <- pmin(-log10(cells$padj), 4)
  cells$significant <- cells$padj < term_threshold
  fdr_keys <- c(0.25, 0.01, 1e-4)
  boxes <- as.data.frame(table(block = rows$block), responseName = "n")
  boxes <- boxes[boxes$n > 0, , drop = FALSE]
  boxes$x <- match(boxes$block, contrasts)

  pal <- theme$palette
  limits <- theme$score_limits %||% default_score_limits(score_type, shown, term_threshold)
  # A row label gets one line, and a long one would take the grid's width.
  one_line <- gsub("\n", " ", display_labels(rows$term, labels, 200), fixed = TRUE)
  one_line <- stringr::str_trunc(one_line, 50, ellipsis = "...")
  row_labels <- stats::setNames(one_line, rows$term)
  group_colours <- pick_colours(contrasts, contrast_palette, theme$contrast_colours)
  shown_groups <- group_colours[levels(droplevels(rows$block))]
  contrast_axis <- ggplot2::scale_x_discrete(drop = FALSE, labels = coloured_names(group_colours))
  # Rows fill about 5 in of the 7.5 in page write_plot() gives, 6 in without count bars.
  rows_in <- if (counts) 5 else 6
  group_names <- group_labels(rows, contrasts, rows_in, theme)
  facet <- function(strip) {
    ggh4x::facet_grid2(block ~ .,
      scales = "free_y", space = "free_y", switch = "y",
      labeller = ggplot2::as_labeller(group_names$label), strip = strip
    )
  }
  blocks <- facet(ggh4x::strip_themed(
    background_y = ggh4x::elem_list_rect(fill = shown_groups, colour = shown_groups),
    text_y = ggh4x::elem_list_text(colour = "white")
  ))
  base <- ggplot2::theme_bw(base_size = theme$base_size, base_family = theme$base_family) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = "grey10"),
      strip.background = ggplot2::element_rect(fill = NA, colour = "grey20", linewidth = 0.4),
      strip.placement = "outside",
      strip.text.y.left = ggplot2::element_text(
        angle = if (group_names$vertical) 90 else 0, hjust = if (group_names$vertical) 0.5 else 0, face = "bold"
      ),
      panel.spacing = ggplot2::unit(2, "pt"),
      plot.title = ggplot2::element_text(face = "bold")
    )
  slanted <- ggtext::element_markdown(angle = 45, hjust = 1, vjust = 1, face = "bold")
  # Each group's rows sit on a tint of its colour, as bands across the grid.
  bands <- lapply(levels(droplevels(rows$block)), function(b) {
    ggplot2::geom_tile(
      data = data.frame(block = factor(b, levels(rows$block)), term = rows$term[rows$block == b]),
      ggplot2::aes(x = (length(contrasts) + 1) / 2, y = .data$term),
      width = length(contrasts) - 0.1, height = 0.86, inherit.aes = FALSE,
      fill = grDevices::adjustcolor(group_colours[[b]], alpha.f = 0.14)
    )
  })
  # Dots shrink as rows are added, so they stay apart on that page.
  max_dot <- min(4.5, 0.85 * rows_in * 25.4 / nrow(rows))

  grid <- ggplot2::ggplot(cells, ggplot2::aes(.data$contrast, .data$term)) +
    bands +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data$score, size = .data$neg_log_fdr),
      shape = 21, colour = "grey55", stroke = 0.2
    ) +
    ggplot2::geom_point(
      data = cells[cells$significant, , drop = FALSE],
      ggplot2::aes(size = .data$neg_log_fdr),
      shape = 21, fill = NA, colour = "black", stroke = 0.6, show.legend = FALSE
    ) +
    ggplot2::geom_rect(
      data = boxes,
      ggplot2::aes(xmin = .data$x - 0.45, xmax = .data$x + 0.45, ymin = 0.5, ymax = .data$n + 0.5),
      inherit.aes = FALSE, fill = NA, colour = "black", linewidth = 0.4
    ) +
    blocks +
    contrast_axis +
    ggplot2::scale_y_discrete(labels = row_labels) +
    ggplot2::scale_fill_gradientn(
      colours = pal$score_colours, values = scales::rescale(pal$score_stops),
      limits = limits, oob = scales::squish, name = score_type
    ) +
    ggplot2::scale_size_area(
      max_size = max_dot, limits = c(0, 4), breaks = -log10(fdr_keys),
      labels = c("0.25", "0.01", "1e-4 or less"), name = paste0("FDR\n(ringed < ", term_threshold, ")")
    ) +
    ggplot2::guides(
      fill = ggplot2::guide_colourbar(order = 1),
      size = ggplot2::guide_legend(order = 2, override.aes = list(
        fill = "grey65", colour = ifelse(fdr_keys < term_threshold, "black", "grey55"),
        stroke = ifelse(fdr_keys < term_threshold, 0.6, 0.2)
      ))
    ) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    base +
    ggplot2::theme(axis.text.x = slanted)
  if (!leading_edge && !counts) {
    return(grid)
  }

  panels <- list(grid)
  if (leading_edge) {
    # Coloured strip text would refill the blanked names, so this strip takes plain ones.
    panels$edge <- edge_strip(cells, rows, enrichment@metadata$enrichment_test, group_colours) +
      facet(ggh4x::strip_vanilla()) + base +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(), strip.text.y.left = ggplot2::element_blank())
  }
  if (counts) {
    # The score and FDR keys move to the space left of the count bars, beside their axis.
    keys <- legend_grob(grid + ggplot2::theme(legend.box = "horizontal", legend.key.size = ggplot2::unit(0.8, "lines")))
    panels[[1]] <- panels[[1]] +
      ggplot2::theme(axis.text.x = ggplot2::element_blank(), plot.margin = flush("b"), legend.position = "none")
    bars <- count_strip(view, contrasts, term_threshold, theme$database_colours) + contrast_axis + base +
      ggplot2::theme(axis.text.x = slanted, plot.margin = flush("t"))
    gap <- ggplot2::unit(0, "npc") - ggplot2::unit(0.9, "in")
    panels$counts <- patchwork::free(
      bars + patchwork::inset_element(keys,
        left = gap - attr(keys, "width_in"), right = gap, bottom = 0, top = 1, align_to = "panel", clip = FALSE
      ),
      type = "label", side = "l"
    )
    if (leading_edge) panels$guides <- patchwork::guide_area()
  }
  design <- if (leading_edge && counts) "AB\nCD" else if (leading_edge) "AB" else "A\nC"
  patchwork::wrap_plots(panels, design = design, guides = "collect") +
    patchwork::plot_layout(
      widths = if (leading_edge) c(4, 1.2) else 1,
      heights = if (counts) c(5, 1) else 1
    )
}

# Group names run up the side, wrapped at underscores, when every group is tall
# enough for its name; otherwise they read across.
group_labels <- function(rows, contrasts, rows_in, theme) {
  wrapped <- stats::setNames(stringr::str_wrap(gsub("_", " ", contrasts), 10), contrasts)
  n <- table(rows$block)
  n <- n[n > 0]
  text_in <- label_inches(wrapped[names(n)], theme$base_size * 0.8 / ggplot2::.pt, theme$base_family)$w
  vertical <- all(as.numeric(n) * rows_in / nrow(rows) >= text_in + 0.1)
  list(label = if (vertical) wrapped else stats::setNames(contrasts, contrasts), vertical = vertical)
}

# A plot's legends as one grob, with its width in inches.
legend_grob <- function(plot) {
  if (grDevices::dev.cur() == 1) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
  }
  g <- ggplot2::ggplotGrob(plot)
  box <- g$grobs[[which(g$layout$name == "guide-box-right")]]
  structure(box, width_in = grid::convertWidth(sum(box$widths), "in"))
}

# The rows of the matrix: each contrast's top terms each way, in column order,
# skipping terms an earlier contrast took. `block` is the contrast that chose
# the row.
matrix_terms <- function(view, contrasts, term_threshold, n_terms, terms, call = rlang::caller_env()) {
  view <- view[order(view$padj), , drop = FALSE]
  if (!is.null(terms)) {
    missing <- setdiff(terms, view$term)
    if (length(missing) > 0) {
      ev_abort("{.arg terms} not found in these contrasts: {.val {missing}}.",
        class = "enrichVolcano_input_error", call = call
      )
    }
    best <- view[view$term %in% terms, , drop = FALSE]
    best <- best[!duplicated(best$term), , drop = FALSE]
    best <- best[order(match(best$contrast, contrasts)), , drop = FALSE]
    return(data.frame(term = best$term, block = factor(best$contrast, contrasts)))
  }
  taken <- character(0)
  picked <- lapply(contrasts, function(contrast) {
    sig <- view[view$contrast == contrast & view$padj < term_threshold & !view$term %in% taken, , drop = FALSE]
    sig <- sig[!duplicated(sig$term), , drop = FALSE]
    own <- unlist(lapply(c("up", "down"), function(way) utils::head(sig$term[sig$direction == way], n_terms)))
    taken <<- c(taken, own)
    data.frame(term = own, block = rep(contrast, length(own)))
  })
  rows <- do.call(rbind, picked)
  if (nrow(rows) == 0) {
    ev_abort(
      c(
        "No term is below {.arg term_threshold} = {term_threshold} in these contrasts.",
        i = "Raise {.arg term_threshold}, or name the rows with {.arg terms}."
      ),
      class = "enrichVolcano_input_error",
      call = call
    )
  }
  rows$block <- factor(rows$block, contrasts)
  rows
}

flush <- function(side) {
  m <- ggplot2::margin(5.5, 5.5, 5.5, 5.5)
  m[match(side, c("t", "r", "b", "l"))] <- ggplot2::unit(0, "pt")
  m
}

edge_strip <- function(cells, rows, enrichment_test, group_colours, call = rlang::caller_env()) {
  own <- cells[as.character(cells$contrast) == as.character(cells$block), , drop = FALSE]
  own$share <- lengths(own$leading_edge) / own$size
  if (!any(lengths(own$leading_edge) > 0)) {
    ev_abort(
      "{.arg leading_edge} needs leading-edge genes, which these {.val {enrichment_test}} results do not carry.",
      class = "enrichVolcano_input_error",
      call = call
    )
  }
  ggplot2::ggplot(own, ggplot2::aes(.data$share, .data$term, fill = .data$block)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::scale_fill_manual(values = group_colours, guide = "none") +
    ggplot2::scale_x_continuous(
      limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0), position = "top"
    ) +
    ggplot2::labs(x = "Leading edge\n(share of set)", y = NULL)
}

count_strip <- function(view, contrasts, term_threshold, database_colours = NULL) {
  sig <- view[view$padj < term_threshold, , drop = FALSE]
  sig$database[is.na(sig$database)] <- "Terms"
  sig$contrast <- factor(sig$contrast, contrasts)
  n <- as.data.frame(table(contrast = sig$contrast, database = sig$database, direction = sig$direction),
    responseName = "n", stringsAsFactors = FALSE
  )
  n$contrast <- factor(n$contrast, contrasts)
  n$n <- ifelse(n$direction == "down", -n$n, n$n)
  n <- n[n$n != 0, , drop = FALSE]
  databases <- unique(n$database)
  fills <- pick_colours(databases, database_palette, database_colours)
  ggplot2::ggplot(n, ggplot2::aes(.data$contrast, .data$n, fill = .data$database)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) +
    ggplot2::scale_y_continuous(labels = abs) +
    ggplot2::scale_fill_manual(values = fills, name = "Database") +
    ggplot2::labs(x = NULL, y = paste0("Terms at\nFDR < ", term_threshold))
}

# Contrast names as markdown spans in their colours, for ggtext::element_markdown().
coloured_names <- function(colours) {
  text <- gsub("_", "&#95;", names(colours), fixed = TRUE)
  stats::setNames(sprintf("<span style='color:%s'>%s</span>", colours, text), names(colours))
}
