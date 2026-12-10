# Fonts and colours for the plots

Sets the font and the colours that
[`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md)
and
[`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md)
use: the up, down and non-significant point colours, the colour of terms
significant in both scatter contrasts, and the diverging ramp that fills
arcs by score.

## Usage

``` r
plot_theme(
  base_size = 11,
  base_family = "",
  palette = c("default", "viridis", "okabe"),
  up = NULL,
  down = NULL,
  ns = NULL,
  both = NULL,
  score_colours = NULL,
  score_limits = NULL,
  score_stops = NULL,
  database_colours = NULL
)
```

## Arguments

- base_size:

  Base font size.

- base_family:

  Base font family. `""` uses the ggplot2 default.

- palette:

  `"default"` (red and blue), `"viridis"` (purple, teal and yellow) or
  `"okabe"` (Okabe-Ito, safe for colour-blind readers). `up`, `down`,
  `ns`, `both` and `score_colours` override single parts of it.

- up, down, ns:

  Colours of up-regulated, down-regulated and non-significant points. On
  the scatter, `up` and `down` also mark terms significant only in `x`
  or only in `y`, and tint the same-direction and opposite-direction
  quadrants.

- both:

  Scatter colour of terms significant in both contrasts.

- score_colours:

  Colours of the score ramp, low to high. Without `score_stops` they
  spread evenly across `score_limits`, or `c(-3, 3)`.

- score_limits:

  Length-2 limits of the score scale. `NULL` lets each plot choose from
  its own scores.

- score_stops:

  Score values at which each ramp colour sits, one per colour.

- database_colours:

  Fill of each collection in the dot matrix's count bars, as a named
  vector such as `c(Hallmark = "#1B9E77", "GO Slim" = "#7570B3")`.
  Collections not named take the Okabe-Ito colours.

## Value

A list with `base_size`, `base_family`, `palette` and `score_limits`,
passed to the plots as `theme`.

## Examples

``` r
th <- plot_theme(base_size = 11)
th$palette$up
#> [1] "#D6604D"

th <- plot_theme(up = "#B2182B", down = "#2166AC", ns = "grey80")
```
