# Changelog

## enrichVolcano 3.2.0

### New features

- `plot_theme(contrast_colours = )` sets the colour of each contrast in
  the dot matrix. Contrasts you do not name keep the defaults.

### Changes to `plot_dot_matrix()`

- Each contrast’s name under the grid and its group’s box on the left
  take the colour of the rows it chose. One of the two teals is now
  slate, so no two groups share a hue.
- The FDR key shows 0.25, 0.01 and 1e-4, which differ visibly in size on
  a long matrix; 0.1 and 0.05 did not.

### Other changes

- Errors name the function you called, such as
  [`plot_dot_matrix()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_dot_matrix.md),
  instead of the internal check that caught the problem, and say which
  input is at fault (`da` or `enrichment`). `plot_theme(up = "nope")`
  names `up`, and a missing fold-change column in
  [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
  points to the `logfc` argument.
- [`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md)
  always shows the 95% interval for Spearman’s rho. It is computed in
  the package with the same Fieller formula, so the correlation package
  is no longer needed and the reminder to install it is gone.
- The score ramp in `plot_theme()$palette` is now `score_colours` and
  `score_stops`, the names of the arguments that set it (formerly
  `nes_scale` and `nes_values`).
- `ggh4x` and `ggtext` are new imports, for the coloured group boxes and
  contrast names.

## enrichVolcano 3.1.0

### New features

- `plot_theme(database_colours = )` sets the colour of each collection
  in the dot matrix’s count bars. Collections you do not name keep the
  defaults.

### Changes to `plot_dot_matrix()`

- Each group of rows sits on a light tint of its own colour, and its
  leading-edge bars take that colour. The group colours avoid the red
  and blue of the score scale.
- Group names sit in a box on the left, running up the side when every
  group has room for its name and across when one does not.
- Dots shrink as rows are added, so they never touch on the page
  [`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)
  gives.
- The count bars sit flush under the grid with their axis title beside
  the axis. The score and FDR keys move to the space left of the bars,
  and the collection key to their right. Collections take earth tones.
- The FDR key shows which dot sizes are ringed, replacing the separate
  ring key.

## enrichVolcano 3.0.2

- [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md)
  says which term labels run past three lines. Long labels make the ring
  draw smaller, and the message shows how to rename them. No figure
  changes.
- The vignette has a new section, “Make a figure fit”, with code to copy
  for long ring labels and for dot matrices with many rows.

## enrichVolcano 3.0.1

### Bug fixes

- [`plot_dot_matrix()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_dot_matrix.md)
  cuts a row label at 50 characters. A long Reactome or GO name used to
  take the whole width and leave no room for the grid.

## enrichVolcano 3.0.0

3.0.0 is a smaller package. The last release with everything listed
below is 2.3.1.

### Breaking changes

- `plot_bias_ring()`, `write_table()` and `write_labels()` are gone, and
  `clean_label()` is no longer exported. Write a results table with
  `utils::write.csv(x@results)`, and labels with
  `utils::write.csv(list_labels(x))`.
- [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md)
  takes 20 arguments, down from 41. Dimensions stay: `volcano_radius`,
  `ring_radius`, `ring_thickness`, `arc_height_range`, `arc_span` and
  `label_size`. Fine positioning is fixed at the 2.3.1 defaults.
  `label_genes` alone chooses the proteins to label. Set a subtitle or
  tag with `+ ggplot2::labs()`, and fill limits with
  `plot_theme(score_limits = )`.
- [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
  recognises limma, limpa, proteoDA and MSstats tables. Tables from
  other tools are read by naming their columns.
- Two example studies ship, `yvo` and `mito`. The other five are in
  2.3.1.

### Moving from 2.x

| 2.x | 3.0 |
|----|----|
| `plot_bias_ring()` | Removed |
| `write_table(x, file)` | [`utils::write.csv()`](https://rdrr.io/r/utils/write.table.html) on `x@results`, after pasting `leading_edge` |
| `write_labels(x, file)` | `utils::write.csv(list_labels(x), file)` |
| `clean_label()` | Internal; [`list_labels()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/list_labels.md) shows the labels |
| `subtitle`, `tag` | `+ ggplot2::labs(subtitle = , tag = )` |
| `score_limits` | `plot_theme(score_limits = )` |
| `label_mode`, `label_n`, `label_rank_by` | `label_genes` |
| `label_headroom` | Not needed; label room is measured |
| `x_scale`, `y_scale`, `tick_width`, `disc_colour`, `magnitude`, `arc_order`, `show_counts`, `point_size`, `point_alpha`, `label_gap`, `count_size`, `count_x_mult`, `count_y_mult`, `axis_size` | Fixed at the 2.3.1 defaults |

### New features

- [`plot_dot_matrix()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_dot_matrix.md)
  draws terms by contrasts: fill is the score, dot area is the adjusted
  p-value and a black ring marks significance. Each contrast contributes
  its top terms, grouped and boxed. `leading_edge = TRUE` and
  `counts = TRUE` add a bar strip beside and under the grid.
- Trait contrasts. A `trait` column in the contrast sheet names a
  numeric column of the sample sheet; that row then contrasts the
  groups’ slopes on the trait instead of their means. camera and fry fit
  `~ 0 + group + group:trait`, one model per trait, so group contrasts
  are unaffected.
- The `yvo` example carries two traits, as z-scores, and two trait
  contrasts, `Training_x_VL` and `Training_x_fCSA`.
- [`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md)
  takes the list
  [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
  returns and the collections
  [`load_gene_sets()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/load_gene_sets.md)
  returns.
- [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
  reports each contrast’s share of proteins at FDR \< 0.05 when fry
  runs. fry is self-contained and flags most sets where that share is
  high.

### Changes

- Ring labels are measured at their drawn font and the panel is sized to
  hold them on the 7 by 7.5 inch page
  [`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)
  gives, and on larger pages. The ring draws about 8% larger as a
  result. Labels too wide for that page give a warning. `label_headroom`
  is gone.

### Bug fixes

- [`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md)
  no longer warns when no term is significant.

## enrichVolcano 2.3.1

### Bug fixes

- [`load_gene_sets()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/load_gene_sets.md)
  needs msigdbr 26.1.1 or later. Earlier msigdbr kept the mouse or rat
  orthologs of the first collection loaded in a session and reused them
  for every later one, so
  `load_gene_sets(c("Hallmark", "Reactome"), species = "Mus musculus")`
  returned Reactome sets cut down to Hallmark genes (msigdbr issue
  [\#62](https://github.com/Dustyn-T-Lewis/enrichVolcano/issues/62)).

## enrichVolcano 2.3.0

### New features

- [`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md)
  follows Figure 4D of the young-versus-old study. Quadrants are tinted
  red where both contrasts move the same way and blue where they move
  apart, corner labels take the same colours, and term labels are plain
  text on a white halo with the ten most significant in bold. Labels
  keep clear of every significant point.
- The scatter takes its colours from
  [`plot_theme()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_theme.md),
  which gains `both`, the colour of terms significant in both contrasts.

### Changes

- [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md)
  gains `arc_span`. With `"auto"`, a ring whose terms all go one way
  spreads them over the whole circle rather than one half; `"split"`,
  the default, keeps the halves as before.
- No ring arc is wider than an arc in a full ring of 12, so a ring with
  one or two terms per side no longer spreads each term over half the
  circle.
- A ring with no terms keeps the volcano at its usual size and says so
  in the subtitle.
- Ring labels that would overlap, as on a ring whose terms all go one
  way, step outward until they clear. The room reserved for labels now
  matches their drawn size, so side labels are no longer cut off in
  smaller panels.
- On the scatter, the term counts move from the subtitle to the caption,
  so the subtitle fits a panel in a composite.
- The viridis palette marks up in teal instead of yellow, so white label
  text stays readable. Its `both` colour is green.
- [`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
  and the `enrichment` class refuse missing or empty terms and
  contrasts. Such a row used to crash
  [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md).
- Numbers are unchanged: the correlation, the counts and the shares
  match 2.2.0.

## enrichVolcano 2.2.0

### New features

- Hallmark and GO slim terms take their labels from a table written for
  the package, in two styles: `labels = "short"` (the default) fits two
  ring lines, and `labels = "clean"` spells every word out.
- [`list_labels()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/list_labels.md)
  lists the terms a figure will draw, with both labels, and
  `write_labels()` saves the list to CSV. Edit its `label` column and
  pass the table back through `labels`.
- `labels` also takes a function that names every term.

### Changes

- Terms outside the table lose their prefix and underscores and are
  title-cased, with common acronyms restored. The phrase shortening and
  hand-set line breaks of 2.1.0 are gone, so some Reactome, KEGG and
  <GO:BP> labels are longer. Shorten them with `write_labels()` or a
  function.
- MitoCarta names keep only their last level.

## enrichVolcano 2.1.0

### Breaking changes

- [`load_gene_sets()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/load_gene_sets.md)
  no longer takes `min_size` or `max_size` and keeps every set. Sets
  were filtered twice: on genome size here, then on the genes in the
  data in
  [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md).
  The genome filter removed about half the GO slim terms, such as
  signalling and programmed cell death, that proteomics data measure
  well below 500 genes. GO slim results now test more terms.

### New features

- [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md)
  and
  [`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md)
  take `labels`, a character vector named by term, to replace the
  automatic names of chosen terms.

### Bug fixes

- fgsea seeds each contrast and collection separately from your
  [`set.seed()`](https://rdrr.io/r/base/Random.html). A collection’s
  results no longer shift when other collections run alongside it. fgsea
  p-values differ from 2.0.0 by permutation noise.
- A ring whose terms all go one way keeps them in its own half: down on
  the left, up on the right.
- The ring panel widens to fit labels at its sides, so they are no
  longer clipped or drawn under the legend.
- An empty size window in
  [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
  fails before the tied-rank note.
- A scatter correlation that rounds to zero prints as 0.00, not -0.00.
- [`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md)
  draws contrasts with no significant terms instead of failing, and
  `clean_label(character(0))` returns `character(0)`.
- `clean_label()` keeps every word of a MitoCarta name that has no
  hierarchy, and writes complex numerals upper case: `Complex IV`, not
  `Complex Iv`.
- `plot_bias_ring()` refuses an unnamed extra argument instead of
  ignoring it.
- [`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)
  sizes its pages from the layout, about 7 by 7.5 inches per composite
  cell, so a composite of full-size panels stays readable. `width` and
  `height` still set the page.
- A protein group such as `P31040;Q9UBK2` is mapped to its gene symbol
  through its first accession.
- A blank gene symbol counts as missing.
- The annotation packages no longer print an empty line when loaded.
- A wide table without a contrast column gets the wide-table message.
- The `mito` example study ships the Mito pipeline’s gene symbols. The
  rat annotation package lacked 447 of its 4,806 proteins, which fgsea
  dropped.

### Documentation

- The vignette cites the paper behind each method and ends with a
  reference list. `citation("enrichVolcano")` gives the package
  citation. The README shows the workflow as a figure.

## enrichVolcano 2.0.0

2.0.0 renames the exports to one rule, verb then noun, and gives
arguments that mean the same thing one name. Old names are gone, with no
aliases. To stay on the old API, install 1.1.0:
`remotes::install_github("Dustyn-T-Lewis/enrichVolcano@v1.1.0")`.

### Migration

| 1.1.0 | 2.0.0 |
|----|----|
| `example_study(name)` | `read_example(name)` |
| `dedup(x, gene_sets)` | `dedup_terms(enrichment, gene_sets)` |
| `dedup(p_threshold = )` | `dedup_terms(term_threshold = )` |
| `volcano_ring(volc_df, enrichment)` | `plot_volcano_ring(da, enrichment)` |
| `volcano_ring(gene_col, logfc_col, pval_col, padj_col)` | removed; pass [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md) output |
| `volcano_ring(volc_sig_col = "pi")` | `as_da(x, padj = "pi")`, then [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md) |
| `volcano_ring(disc_color = )` | `plot_volcano_ring(disc_colour = )` |
| `volcano_ring(nes_limits = )` | `plot_volcano_ring(score_limits = )` |
| `volcano_ring(arc_order = "nes")` | `plot_volcano_ring(arc_order = "score")` |
| `volcano_ring_grid(volc_dfs, enrichment, contrasts)` | [`lapply()`](https://rdrr.io/r/base/lapply.html) over contrasts, then [`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md) or [`patchwork::wrap_plots()`](https://patchwork.data-imaginist.com/reference/wrap_plots.html) |
| `nes_scatter(enrichment, x, y)` | `plot_scatter(enrichment, x, y)` |
| `nes_scatter(p_threshold = )` | `plot_scatter(term_threshold = )` |
| `nes_scatter(color_by = )` | `plot_scatter(colour_by = )` |
| `nes_scatter(max_labels = )` | `plot_scatter(label_n = )` |
| `volcano_ring_theme()` | [`plot_theme()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_theme.md) |
| `volcano_ring_theme(nes_colors = )` | `plot_theme(score_colours = )` |
| `volcano_ring_theme(nes_limits = )` | `plot_theme(score_limits = )` |
| `volcano_ring_theme(nes_stops = )` | `plot_theme(score_stops = )` |
| `ev_clean_label(name)` | `clean_label(name)` |
| `load_gene_sets(collections = )` | `load_gene_sets(databases = )` |
| `enrichment(results, metadata)` | [`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md); the constructor is internal |

### New features

- `plot_bias_ring()` draws every significant term of one contrast,
  without names, with fill and arc height scaled to the strongest term.
  It shows at a glance whether a contrast leans up or down.
- The ring draws the twelve most significant unique terms by default. A
  term found in two collections counts once.
- [`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)
  writes a named list of plots to one PDF: a lettered composite on page
  1, then one panel per page. Fonts are embedded.
- `write_table()` writes one enrichment object, or the list from
  [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md),
  to one CSV that
  [`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
  reads back.

### Other changes

- Plot functions refuse plain volcano tables. Pass
  [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
  output.
- Points without a gene symbol are labelled with their accession.
- An invalid colour raises `enrichVolcano_param_error`.
- [`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md)
  records its cutoff as `term_threshold` in `metadata$dedup`.
- `CITATION` and `REFERENCES.bib` are gone. `citation("enrichVolcano")`
  reads DESCRIPTION, and each method’s paper is on the help page of the
  function that runs it.

## enrichVolcano 1.1.0

### New features

- [`read_study()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_study.md)
  reads a study from one Excel workbook or a folder of CSV files:
  `da_results`, plus optionally `matrix`, `samples`, `contrasts` and
  `weights`. Every link between sheets is checked by name.
- [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
  gives DA results from limma, limpa, proteoDA, MSstats, proDA, msqrob2,
  prolfQua and ProtRank one set of column names, ranks proteins by the
  moderated t (else the signed -log10 p-value) and looks up current gene
  symbols for UniProt accessions in `org.Hs.eg.db`, `org.Mm.eg.db` or
  `org.Rn.eg.db`.
- [`load_gene_sets()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/load_gene_sets.md)
  loads Hallmark, Reactome, KEGG MEDICUS and <GO:BP> from msigdbr, and
  the GO Consortium generic slim (pinned, release 2026-07-26), for
  human, mouse or rat, and records the versions used.
- [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
  runs fgsea, camera and fry on a study and returns one `enrichment`
  object per test. camera and fry refit limma from the sample sheet and
  contrasts, with subjects blocked or fixed, optional covariates and
  precision weights; a blocked camera runs as `cameraPR()`.
  `inter_gene_cor` sets camera’s inter-gene correlation or estimates it.
- `example_study()` loads seven example studies; three include the full
  sample-level data.

### Deprecated

- `volcano_ring()` and `volcano_ring_grid()` take
  [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
  output. Plain tables and the `gene_col`, `logfc_col`, `pval_col` and
  `padj_col` arguments still work with a warning and will be removed in
  2.0.0.

### Other changes

- `yvo_da.csv.gz` is replaced by `example_study("yvo")`, a full study
  (matrix, weights, samples, contrasts and DA results) quantified with
  limpa.
- GO slim sets are biological-process terms only and are named like
  `GOSLIM_PROTEIN_FOLDING`.
- The example data are licensed CC BY 4.0
  (`inst/extdata/studies/LICENSE.md`); the code stays MIT.

## enrichVolcano 1.0.0

### Breaking changes

- Plots read an `enrichment` object built by
  [`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
  instead of a data frame described by column-name arguments.
  `volcano_ring()` loses `term_col`, `nes_col`, `size_col`, `genes_col`
  and `genes_sep`, and gains `contrast`; `volcano_ring_grid()` takes one
  `enrichment` for all contrasts.
- `volcano_ring()` now chooses its terms: the `n_terms` (12) most
  significant below `term_threshold`, in either direction, from
  `databases` (all by default), with redundant terms hidden
  (`collapse`). `terms` hand-picks instead.
- `magnitude` defaults to `"neg_log_padj"` for NES and `"size"` for
  other scores; the legend is titled with the score type.
- The three vignettes are merged into one,
  [`vignette("enrichVolcano")`](https://Dustyn-T-Lewis.github.io/enrichVolcano/articles/enrichVolcano.md).
- Example data: `yvo_fgsea.csv.gz` (fgsea output for four contrasts
  across MSigDB Hallmark, KEGG MEDICUS, Reactome and <GO:BP> from
  msigdbr 26.1.0, and the GO Consortium generic GO slim, release
  2026-07-26) and `yvo_da.csv.gz` replace `yvo_enrichment.csv` and
  `yvo_da.csv`. The unused mito and cvh examples are removed.

### New features

- [`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
  converts fgsea, clusterProfiler `gseaResult`, limma `fry`, `mroast`,
  `camera` and `cameraPR`, over-representation tables with a direction
  column, and custom tables into one validated `enrichment` (an S7
  class). The producing test is recognised from the columns and
  recorded; camera and cameraPR, whose columns are identical, must be
  named with `enrichment_test`. Tests without an effect size are scored
  as signed -log10(FDR). clusterProfiler results are also read when
  exported as a data frame; a long table of limma results needs a `term`
  column, because row names do not survive stacking; `dedup_status`
  flags carried in the input are kept and recorded as `precomputed`.
- `dedup()` flags redundant terms for display without dropping rows or
  changing p-values: `method = "enrichmentmap"` (EnrichmentMap combined
  coefficient at 0.375 by default, or Jaccard at 0.5) or
  `method = "collapse_pathways"`
  ([`fgsea::collapsePathways()`](https://rdrr.io/pkg/fgsea/man/collapsePathways.html)).
- `nes_scatter()` plots two contrasts term by term, as concordance or,
  with `comparison = "reversal"`, as reversal, with quadrant counts,
  Spearman’s rho and the share of concordant or reversed terms.
  `color_by` and `shape_by` map any per-term column.
- `ev_clean_label()` gains `width`.
- For scores other than NES, the ring’s fill scale spans the object’s
  largest significant score rather than squishing at 3.

### Dependencies

- Imports S7. Suggests correlation, data.table, fgsea and withr.

### Also in this release

- `volcano_ring_theme()` takes direct colour overrides: `up`, `down`,
  `ns` for the points and `nes_colors` for the arc ramp, so custom
  palettes no longer need editing the returned list by hand.
- `volcano_ring()` gains three layout controls: `arc_order` (`"padj"` or
  `"nes"`) sets the angular order of arcs within each half,
  `arc_height_range` sets the shortest and tallest arc, and
  `show_counts` toggles the up/down count badges.
- `volcano_ring_grid()` exposes the composite-layout knobs:
  `panel_spacing`, `panel_margin`, `label_headroom`, `legend_position`
  (`"bottom"`, `"right"`, `"none"`), and `legend_width`. The shared NES
  legend now collects along the bottom by default.
- `volcano_ring()` gains `ring_thickness` and `tick_width` for the
  leading-edge tick band, `label_gap` for the gap between each arc and
  its label, and `count_size` / `axis_size` for the badge and
  axis-annotation text. Pathway labels now sit a fixed distance above
  their own arc, so every leader line is the same short length.

### Internal

- Pathway-name cleaning (`ev_clean_label()` and helpers) moved from
  `volcano_ring.R` to `labels.R`; `volcano_ring_theme()` no longer
  returns an unused theme element and now honours `base_family`. No
  behaviour change.

## enrichVolcano 0.3.0

### Breaking changes

- enrichVolcano is now a plotting-only package. Enrichment computation
  has been removed. Compute your enrichment with
  [`fgsea::fgseaMultilevel()`](https://rdrr.io/pkg/fgsea/man/fgseaMultilevel.html),
  `clusterProfiler::gseGO()`, `enrichR::enrichr()`, or any tool you
  like, and pass the resulting tidy table to `volcano_ring()`.

### Removed (use v0.2.0 to recover)

- Enrichment engine: `ev_enrich()`, `ev_collapse()`, `list_databases()`,
  `database_info()`, `load_go_slim()`, `apply_gate()`.
- Scoring + adjustment: `pi_score()`, `adjust_p()`.
- Input layer: `ev_read_contrasts()`, `ev_validate()`,
  `ev_idmap_report()`.
- Hero wrapper: `enrich_volcano()`.
- Shiny app: `ev_app()` (relocated to the sibling `enrichVolcanoApp`
  repo).

### Renamed

- `ev_volcano_ring()` -\> `volcano_ring()`
- `ev_compose()` -\> `volcano_ring_grid()` (signature changed; now takes
  paired lists of tidy DA + enrichment frames keyed by contrast, and
  returns an S3 `volcano_ring_grid` object carrying `$plot` and
  `$data`).
- `ev_theme()` -\> `volcano_ring_theme()` (new args: `base_family`,
  `nes_limits`, `nes_stops`; palettes: `"default"`, `"viridis"`,
  `"okabe"`).
- `print.enrichVolcano()` -\> `print.volcano_ring_grid()`.
- `ev_volcano()` and `ring_plot()` removed. The composite is the plot.

### New

- Column-naming arguments on `volcano_ring()`: `gene_col`, `logfc_col`,
  `pval_col`, `padj_col`, `term_col`, `nes_col`, `size_col`,
  `genes_col`, `genes_sep`. Defaults assume limma + fgsea conventional
  names.
- Tick-line column auto-detect: `leading_edge` (`;`-string),
  `leadingEdge` (list-col), `core_enrichment` (`/`-string), and `Genes`
  (`;`-string) all work out of the box. Override via `genes_col`.
- Structured error classes: `enrichVolcano_input_error`,
  `enrichVolcano_column_error`, `enrichVolcano_data_error`,
  `enrichVolcano_param_error`, all under the parent
  `enrichVolcano_error`.
- `magnitude = c("neg_log_padj", "size")` controls the arc-thickness
  encoding on the ring.

### Dependencies

- Imports trimmed from 18 to 8 (kept: cli, ggforce, ggplot2, ggrepel,
  patchwork, rlang, scales, stringr).
- Suggests trimmed from 15 to 6 (kept: covr, knitr, pkgdown, rmarkdown,
  testthat, vdiffr).

## enrichVolcano 0.2.0

### Breaking changes

- The default fgsea ranking statistic (`rank_by`) is now `"t"`, the
  limma / proteoDA moderated t-statistic, instead of `"signed_p"`. This
  is the recommended signed GSEA statistic for moderated linear models
  (Subramanian 2005 PNAS; Reimand 2019 Nat Protoc) and matches the
  hand-written source pipelines. Inputs without a `t` column
  (e.g. edgeR) fall back to `"signed_p"` automatically, so only
  limma-family results change. Pass `rank_by = "signed_p"` to restore
  the previous behaviour.

### Bug fixes

- `ev_enrich(nperm = ...)` now takes effect. It is passed to
  [`fgsea::fgseaMultilevel()`](https://rdrr.io/pkg/fgsea/man/fgseaMultilevel.html)
  as `nPermSimple` (previously a no-op).
- `ev_collapse(keep_by = "NES")` now ranks representatives by \|NES\|,
  so a strongly down-regulated pathway is no longer dropped in favour of
  a weakly up-regulated one.
- `ev_collapse()` no longer collapses an up- and a down-regulated
  pathway that share leading-edge genes. Dedup is now within-direction.
- `adjust_p(method = "qvalue")` falls back to BH (with a warning)
  instead of erroring when a contrast has too few p-values to estimate
  pi0.
- `ev_validate()` guards MaxQuant ratios `<= 0` (set to `NA` with a
  warning) instead of producing `-Inf`/`NaN` log2 values.
- `ev_read_contrasts()` no longer creates a duplicate `adj.P.Val` column
  when `padj` collides with an existing one.
- `ev_compose()` matches volcano/ring lists by name (order-insensitive)
  rather than requiring identical name order.

### New features

- `ev_collapse(scope = ...)` accepts a vector of stages run in order,
  e.g. `c("within_db", "cross_db")`: each stage collapses only the
  survivors of the previous, so redundancy can be cleaned within each
  database first and then merged across databases. `cutoff` may be one
  value per stage. (Within/across database redundancy control follows
  Vivar 2013 ReCiPa, PMID 23758478.)
- `ev_volcano_ring()` and `enrich_volcano()` gain `nes_limits` (default
  `c(-3, 3)`) to widen the NES colour scale when enrichment exceeds
  \|NES\| = 3.
- `ev_collapse()` gains a `similarity` argument selecting the
  gene-overlap metric for the Jaccard-family steps: `"jaccard"`
  (default), `"overlap"` (, catches a small set contained in a larger
  one), or `"combined"` (the Cytoscape EnrichmentMap coefficient ;
  Merico 2010, PMID 21085593), with `combined_weight` (default 0.5).
  Forwarded through `enrich_volcano(dedup = ...)`. Default behaviour is
  unchanged (`similarity = "jaccard"`).
- `ev_collapse()` default method is now `"collapse_then_jaccard"`,
  matching the source pipeline that generated the YvO 2025 figures. The
  previous default `"jaccard"` remains available; the alias `"both"` is
  deprecated and will be removed in a future release.
- `ev_collapse()` gains `sig_threshold` (default 0.05) so
  non-significant pathways are no longer affected by dedup. Pass `NA` to
  restore the previous dedup-all-rows behavior.
- `ev_enrich()` gains `include_terms` and
  `filter_mode = c("before","display")` for pre-test and post-hoc
  pathway-name filtering. See `vignette("pathway-dedup")` for when to
  use which.
- `ev_enrich()` output now carries an `ev_filter` attribute recording
  the filter inputs and per-database pathway counts before and after
  filtering.

### Bug fixes

- `enrich_volcano()` no longer pins `method = "jaccard"` in its `dedup`
  default; the hero function now inherits whatever default
  `ev_collapse()` ships, so users calling the wrapper with defaults get
  the documented `"collapse_then_jaccard"` behavior.
- `ev_collapse_fgsea()` now looks up pathway gene sets by
  `(database, pathway)` rather than by name alone. The previous flatten
  preserved duplicate pathway names across databases, so a user
  combining (for example) a custom GMT and an MSigDB collection that
  shared a pathway name would get the first database’s gene set for both
  rows.
- `ev_collapse_fgsea()` now partitions its input by contrast and runs
  [`fgsea::collapsePathways`](https://rdrr.io/pkg/fgsea/man/collapsePathways.html)
  once per contrast against the matching gene-level rank vector.
  Previously, under `scope = "global"` with multiple contrasts, every
  pathway was silently scored against the first contrast’s ranks.
- `ev_collapse(method = "jaccard_then_collapse")` (and the deprecated
  `"both"` alias) now passes only the Jaccard survivors to the collapse
  step and writes back positionally, mirroring
  `"collapse_then_jaccard"`. The previous AND-merge could drop both
  members of a redundant cluster when `collapsePathways` and Jaccard’s
  `keep_by` tie-breaker disagreed on which row represented the cluster.
- `ev_enrich()` `ev_filter$n_pathways_after` is now structurally
  parallel to `n_pathways_before` even when every contrast is empty
  (previously `integer(0)` instead of a named integer keyed by
  database).
