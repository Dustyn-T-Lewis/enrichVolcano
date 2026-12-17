# Dot matrix of enrichment terms across contrasts

One row per term and one column per contrast, so a set of contrasts can
be read at once: which terms move, in which direction, and where they
are significant.

## Usage

``` r
plot_dot_matrix(
  enrichment,
  contrasts = NULL,
  databases = NULL,
  collapse = TRUE,
  term_threshold = 0.05,
  n_terms = 5,
  terms = NULL,
  labels = "short",
  leading_edge = FALSE,
  counts = FALSE,
  title = NULL,
  theme = plot_theme()
)
```

## Arguments

- enrichment:

  An enrichment object from
  [`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
  or
  [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md).

- contrasts:

  Contrasts to draw, in column order. `NULL` draws all.

- databases:

  Databases to draw. `NULL` draws all.

- collapse:

  Leave out terms
  [`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md)
  flagged redundant.

- term_threshold:

  Adjusted p-value below which a term is significant.

- n_terms:

  Terms each contrast contributes in each direction.

- terms:

  Terms to draw instead of the automatic selection.

- labels:

  As in
  [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md).
  Each label is drawn on one line and cut at 50 characters.

- leading_edge, counts:

  Add the strips described above.

- title:

  Plot title.

- theme:

  Output of
  [`plot_theme()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_theme.md).

## Value

A ggplot, or a patchwork when a strip is added. A long matrix needs a
taller page: set `height` in
[`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md).

## Reading it

Fill is the score, on the same scale as the ring. Dot area is
\\-\log\_{10}\\ of the adjusted p-value, capped at 4 so one extreme term
does not shrink the rest. A black ring marks the cells below
`term_threshold`; read significance from the ring, not from dot size,
because area is judged less accurately than position (Cleveland and
McGill 1984). The layout follows `clusterProfiler::dotplot()` for
`compareCluster()` results (Wu et al. 2021).

## Which terms are drawn

Contrasts are taken in column order. Each contributes its `n_terms` most
significant terms in each direction that an earlier contrast has not
already taken, so every term appears once. Rows are grouped by the
contrast that chose them, and a box marks that contrast's column within
its group. With `terms`, exactly those terms are drawn, each grouped
under the contrast where it is most significant. Terms flagged redundant
by
[`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md)
are not chosen while `collapse = TRUE`.

## Strips

`leading_edge = TRUE` adds a bar per row: the share of the set's genes
in the leading edge, in the contrast that chose the row. It needs
results that carry leading edges (fgsea), and takes the group's colour.
`counts = TRUE` adds bars under the grid: the number of significant
terms per contrast, up above zero and down below, stacked by database.
The score and FDR keys then sit to the left of the bars and the database
key to their right; set its colours with
`plot_theme(database_colours = )`.

## Groups and dot size

Each contrast has a colour: its name under the grid, the box naming its
group on the left, the tint behind its rows and its leading-edge bars.
Set them with `plot_theme(contrast_colours = )`. Names run up the side
when every group is tall enough for its name on the 7.5 in page
[`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)
gives, and across otherwise. Dots shrink as rows are added so that they
never touch on that page.

## Many rows

Past about 30 rows the default page is crowded. Give
[`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)
a taller one, about 0.18 in per row plus 2 in; see "Make a figure fit"
in
[`vignette("enrichVolcano")`](https://Dustyn-T-Lewis.github.io/enrichVolcano/articles/enrichVolcano.md).

## References

Cleveland WS, McGill R (1984). Graphical perception: theory,
experimentation, and application to the development of graphical
methods. Journal of the American Statistical Association
79(387):531-554.
[doi:10.1080/01621459.1984.10478080](https://doi.org/10.1080/01621459.1984.10478080)

Wu T, Hu E, Xu S, et al. (2021). clusterProfiler 4.0: a universal
enrichment tool for interpreting omics data. The Innovation 2(3):100141.
[doi:10.1016/j.xinn.2021.100141](https://doi.org/10.1016/j.xinn.2021.100141)

## See also

Other plots:
[`list_labels()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/list_labels.md),
[`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md),
[`plot_theme()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_theme.md),
[`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md),
[`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)

## Examples

``` r
ex <- as_enrichment(read.csv(system.file("extdata", "examples", "yvo_fgsea.csv.gz",
  package = "enrichVolcano"
)))
#> Reading "fgsea" results.
plot_dot_matrix(ex, n_terms = 3)
```
