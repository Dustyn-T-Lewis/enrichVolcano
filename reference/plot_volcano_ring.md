# Volcano-in-ring composite for one contrast

Draws a differential-abundance volcano embedded in a ring of enrichment
terms. Score-coloured arcs sit around the volcano; tick lines drop from
the arcs to each term's leading-edge genes inside the volcano.

## Usage

``` r
plot_volcano_ring(
  da,
  enrichment,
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
  volcano_radius = 4,
  ring_radius = 4.8,
  ring_thickness = 0.55,
  arc_height_range = c(0.4, 1.6),
  arc_span = c("split", "auto"),
  label_size = 2.8,
  theme = plot_theme()
)
```

## Arguments

- da:

  DA results from
  [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md);
  the rows for `contrast` are drawn. Points are called significant on
  `padj`, or on `p` when `padj` is empty. To colour by another
  statistic, such as a pi-value, pass it to
  [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
  as `padj`.

- enrichment:

  An enrichment object from
  [`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
  or
  [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md).

- contrast:

  Which contrast of `enrichment` to draw. Needed only when it holds more
  than one.

- databases:

  Collections to draw from, matched against the `database` column, e.g.
  `c("Hallmark", "GO Slim")`. `NULL` (default) draws from all. Skipped,
  with a note, when the object has no database labels.

- collapse:

  Hide terms flagged `"redundant"` by
  [`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md).

- term_threshold:

  Terms need `padj` below this to be drawn.

- n_terms:

  Most unique terms drawn, counted across both directions.

- terms:

  Optional character vector of exact term names to draw instead.

- labels:

  Term labels. `"short"` (default) or `"clean"` picks a style from the
  label table shipped with the package: `"short"` fits two ring lines,
  `"clean"` spells every word out. Your own names replace it for the
  terms they name, as a character vector named by term, such as
  `c(HALLMARK_OXIDATIVE_PHOSPHORYLATION = "Mito respiration")`, or as a
  data frame with `term` and `label` columns. A function takes the term
  names and returns one label each. A label with a line break (`\n`,
  typed or written as the two characters in a CSV) is not wrapped again.

- p_threshold:

  Significance cutoff for volcano points.

- logfc_threshold:

  Effect-size cutoff; a point is called up/down only when
  `abs(logFC) >= logfc_threshold` as well as significant.

- title:

  Plot title.

- label_genes:

  Gene symbols or accessions to label on the volcano. `NULL` (default)
  labels none.

- volcano_radius:

  Radius of the volcano in plot units.

- ring_radius:

  Inner radius of the enrichment ring (default 4.8), where the
  leading-edge tick band begins. Raise it to widen the central breathing
  gap around the volcano, lower it to close it. Keep it above
  `volcano_radius * 0.92` so the point cloud clears the ring.

- ring_thickness:

  Radial width of the tick band between `ring_radius` and the foot of
  the coloured arcs (default 0.55). This is the length of the
  leading-edge ticks; widen it to make ticks easier to read.

- arc_height_range:

  Length-2 numeric `c(min, max)` for the shortest and tallest arc; widen
  it to exaggerate the magnitude encoding.

- arc_span:

  How a ring whose terms all go one way is laid out: `"split"` (default)
  keeps them in their half, up on the right and down on the left;
  `"auto"` spreads them over the whole circle, clockwise from the top. A
  ring with terms in both directions is split either way.

- label_size:

  Text size of the term labels and the point labels.

- theme:

  Output of
  [`plot_theme()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_theme.md).

## Value

A ggplot.

## Which terms ring the volcano

From the chosen contrast, terms in `databases` are kept, redundant ones
are hidden when `collapse = TRUE` (see
[`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md)),
and the `n_terms` terms with the smallest `padj` below `term_threshold`
are drawn, whatever their direction, so the up and down halves need not
match. A term found in two collections is drawn once. `terms` overrides
all of this with a hand-picked set.

## Fixed layout

Arcs are ordered by `padj` within each half, and arc height shows
`-log10(padj)` for NES and set size for other scores. Add a subtitle or
a panel tag with `+ ggplot2::labs()`, and set the fill limits with
`plot_theme(score_limits = )`.

## Long term names

The ring is drawn smaller until every label fits the page, so long names
shrink the figure, and a message names any label past three lines. Give
those terms shorter names with `labels`; see "Make a figure fit" in
[`vignette("enrichVolcano")`](https://Dustyn-T-Lewis.github.io/enrichVolcano/articles/enrichVolcano.md).

## See also

Other plots:
[`list_labels()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/list_labels.md),
[`plot_dot_matrix()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_dot_matrix.md),
[`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md),
[`plot_theme()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_theme.md),
[`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)

## Examples

``` r
da <- read_example("yvo")$da
#> 2103 of 2106 accessions mapped to Homo sapiens symbols.
#> 2106 of 2106 matrix proteins have DA results.
ex <- as_enrichment(read.csv(system.file("extdata", "examples", "yvo_fgsea.csv.gz",
  package = "enrichVolcano"
)))
#> Reading "fgsea" results.

plot_volcano_ring(da, ex, contrast = "Training_Young", title = "Training_Young")
#> 3 term labels run past three lines, so the ring draws smaller to fit:
#> "KEGG_MEDICUS_REFERENCE_ELECTRON_TRANSFER_IN_COMPLEX_I",
#> "GOBP_ATP_SYNTHESIS_COUPLED_ELECTRON_TRANSPORT", and
#> "KEGG_MEDICUS_REFERENCE_MITOCHONDRIAL_COMPLEX_UCP1_IN_THERMOGENESIS".
#> ℹ Shorter names go in `labels`, such as `labels = c(TERM = "Short name")`.
#> ℹ `list_labels()` shows every term and the label it gets.
```
