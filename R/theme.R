#' Fonts and colours for the plots
#'
#' Sets the font and the colours that [plot_volcano_ring()], [plot_scatter()]
#' and [plot_dot_matrix()] use: the up, down and non-significant point colours,
#' the colour of terms significant in both scatter contrasts, the diverging
#' ramp that fills arcs and dots by score, and the dot matrix's collection
#' colours.
#'
#' @param base_size Base font size.
#' @param base_family Base font family. `""` uses the ggplot2 default.
#' @param palette `"default"` (red and blue), `"viridis"` (purple, teal and yellow) or
#'   `"okabe"` (Okabe-Ito, safe for colour-blind readers). `up`, `down`, `ns`,
#'   `both` and `score_colours` override single parts of it.
#' @param up,down,ns Colours of up-regulated, down-regulated and
#'   non-significant points. On the scatter, `up` and `down` also mark terms
#'   significant only in `x` or only in `y`, and tint the same-direction and
#'   opposite-direction quadrants.
#' @param both Scatter colour of terms significant in both contrasts.
#' @param score_colours Colours of the score ramp, low to high. Without
#'   `score_stops` they spread evenly across `score_limits`, or `c(-3, 3)`.
#' @param score_limits Length-2 limits of the score scale. `NULL` lets each
#'   plot choose from its own scores.
#' @param score_stops Score values at which each ramp colour sits, one per
#'   colour.
#' @param database_colours Fill of each collection in the dot matrix's count
#'   bars, as a named vector such as `c(Hallmark = "#1B9E77", "GO Slim" =
#'   "#7570B3")`. Collections not named keep the package's earth tones.
#' @return A list with `base_size`, `base_family`, `palette`, `score_limits`
#'   and `database_colours`, passed to the plots as `theme`.
#' @family plots
#' @export
#' @examples
#' th <- plot_theme(base_size = 11)
#' th$palette$up
#'
#' th <- plot_theme(up = "#B2182B", down = "#2166AC", ns = "grey80")
plot_theme <- function(base_size = 11,
                       base_family = "",
                       palette = c("default", "viridis", "okabe"),
                       up = NULL,
                       down = NULL,
                       ns = NULL,
                       both = NULL,
                       score_colours = NULL,
                       score_limits = NULL,
                       score_stops = NULL,
                       database_colours = NULL) {
  palette <- rlang::arg_match(palette)
  overrides <- Filter(Negate(is.null), list(up = up, down = down, ns = ns, both = both))
  for (arg in names(overrides)) ev_assert_colour(overrides[[arg]], arg)
  if (!is.null(database_colours)) {
    named <- is.character(database_colours) && !is.null(names(database_colours)) && all(nzchar(names(database_colours)))
    if (!named) {
      ev_abort("{.arg database_colours} must be colours named by collection.", class = "enrichVolcano_param_error")
    }
    for (col in database_colours) ev_assert_colour(col, "database_colours")
  }
  palettes <- list(
    default = list(
      up = "#D6604D", down = "#4393C3", ns = "grey70", both = "#2E7D32",
      score_colours = c("#08306B", "#4393C3", "white", "#D6604D", "#67000D"),
      score_stops = c(-3, -1.5, 0, 1.5, 3)
    ),
    viridis = list(
      up = "#21908C", down = "#440154", ns = "grey70", both = "#5DC863",
      score_colours = c("#440154", "#3B528B", "#21908C", "#5DC863", "#FDE725"),
      score_stops = c(-3, -1.5, 0, 1.5, 3)
    ),
    okabe = list(
      up = "#D55E00", down = "#0072B2", ns = "grey70", both = "#009E73",
      score_colours = c("#0072B2", "#56B4E9", "white", "#E69F00", "#D55E00"),
      score_stops = c(-3, -1.5, 0, 1.5, 3)
    )
  )
  pal <- utils::modifyList(palettes[[palette]], overrides)
  if (!is.null(score_colours)) {
    pal$score_colours <- score_colours
    span <- score_limits %||% c(-3, 3)
    pal$score_stops <- seq(span[1], span[2], length.out = length(score_colours))
  }
  if (!is.null(score_stops)) {
    if (length(score_stops) != length(pal$score_colours)) {
      ev_abort(
        c("`score_stops` length must match the palette ramp.",
          "i" = "Expected {length(pal$score_colours)} stops, got {length(score_stops)}."
        ),
        class = "enrichVolcano_param_error"
      )
    }
    pal$score_stops <- score_stops
  }
  list(
    base_size = base_size,
    base_family = base_family,
    palette = pal,
    score_limits = score_limits,
    database_colours = database_colours
  )
}

# Dot-matrix group colours, muted to stay clear of the red and blue score scale.
contrast_palette <- c(
  "#3E8E7E", "#8A63A8", "#C08A1E", "#6B8E23", "#B5577E", "#8C7355", "#4A9A9A", "#9A7AA0", "#5E7A3A"
)

# Earth tones for the dot matrix's collections, apart from the group colours.
database_palette <- c("#A67C52", "#DCC49E", "#6E5644", "#C2A27A", "#EBDDC5", "#8B6E55", "#4F3D2E")
