# Write panels to one PDF

Page 1 lays every panel out as a composite lettered A, B, C in list
order. Each later page holds one panel at full size, headed by its
letter and name.
[`grDevices::cairo_pdf()`](https://rdrr.io/r/grDevices/cairo.html)
embeds the fonts, so the file looks the same on any machine. On macOS,
R's cairo needs XQuartz (<https://www.xquartz.org>).

## Usage

``` r
write_plot(
  panels,
  file,
  ncol = NULL,
  nrow = NULL,
  design = NULL,
  caption = NULL,
  width = NULL,
  height = NULL
)
```

## Arguments

- panels:

  A named list of ggplots, such as the output of
  [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md)
  and
  [`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md).
  Names head the single-panel pages.

- file:

  Path of the PDF to write.

- ncol, nrow:

  Grid of the composite, passed to
  [`patchwork::wrap_plots()`](https://patchwork.data-imaginist.com/reference/wrap_plots.html).

- design:

  A patchwork layout such as `"AB\nCC"`, used instead of `ncol` and
  `nrow`.

- caption:

  Text under the composite. `NULL` draws none.

- width, height:

  Page size in inches. `NULL` gives each composite cell 7 by 7.5 inches,
  the size the panels are drawn for, and widens the page to at least
  landscape proportions. Every page has this size.

## Value

`file`, invisibly.

## See also

Other plots:
[`list_labels()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/list_labels.md),
[`plot_dot_matrix()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_dot_matrix.md),
[`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md),
[`plot_theme()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_theme.md),
[`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md)

## Examples

``` r
da <- read_example("yvo")$da
#> 2103 of 2106 accessions mapped to Homo sapiens symbols.
#> 2106 of 2106 matrix proteins have DA results.
ex <- as_enrichment(read.csv(system.file("extdata", "examples", "yvo_fgsea.csv.gz",
  package = "enrichVolcano"
)))
#> Reading "fgsea" results.
panels <- list(
  "Young, trained" = plot_volcano_ring(da, ex, contrast = "Training_Young"),
  "Old, trained" = plot_volcano_ring(da, ex, contrast = "Training_Old")
)
#> 3 term labels run past three lines, so the ring draws smaller to fit:
#> "KEGG_MEDICUS_REFERENCE_ELECTRON_TRANSFER_IN_COMPLEX_I",
#> "GOBP_ATP_SYNTHESIS_COUPLED_ELECTRON_TRANSPORT", and
#> "KEGG_MEDICUS_REFERENCE_MITOCHONDRIAL_COMPLEX_UCP1_IN_THERMOGENESIS".
#> ℹ Shorter names go in `labels`, such as `labels = c(TERM = "Short name")`.
#> ℹ `list_labels()` shows every term and the label it gets.
#> 3 term labels run past three lines, so the ring draws smaller to fit:
#> "REACTOME_ACTIVATION_OF_THE_MRNA_UPON_BINDING_OF_THE_CAP_BINDING_COMPLEX_AND_EIFS_AND_SUBSEQUENT_BINDING_TO_43S",
#> "REACTOME_RIBOSOME_QUALITY_CONTROL_RQC_COMPLEX_EXTRACTS_AND_DEGRADES_NASCENT_PEPTIDE",
#> and "GOBP_REGULATION_OF_SYNCYTIUM_FORMATION_BY_PLASMA_MEMBRANE_FUSION".
#> ℹ Shorter names go in `labels`, such as `labels = c(TERM = "Short name")`.
#> ℹ `list_labels()` shows every term and the label it gets.
file <- tempfile(fileext = ".pdf")
try(write_plot(panels, file, ncol = 2))
```
