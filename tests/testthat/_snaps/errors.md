# errors name the function the user called and say what to change

    Code
      plot_theme(up = "not_a_colour")
    Condition
      Error in `plot_theme()`:
      ! `up` must be a single colour name or hex code; got "not_a_colour".
    Code
      plot_theme(score_stops = c(-1, 1))
    Condition
      Error in `plot_theme()`:
      ! `score_stops` length must match the palette ramp.
      i Expected 5 stops, got 2.
    Code
      plot_volcano_ring(list(), ring_ex)
    Condition
      Error in `plot_volcano_ring()`:
      ! `da` must be `as_da()` output, not <list>.
    Code
      plot_volcano_ring(da, ring_ex)
    Condition
      Error in `plot_volcano_ring()`:
      ! `da` holds 2 contrasts; choose one with `contrast`: "A" and "B".
    Code
      plot_volcano_ring(da, ring_ex, contrast = "A", ring_radius = -1)
    Condition
      Error in `plot_volcano_ring()`:
      ! `ring_radius` must be a single positive number; got -1.
    Code
      plot_volcano_ring(da, ring_ex, contrast = "A", terms = "NOPE")
    Condition
      Error in `plot_volcano_ring()`:
      ! `terms` not found in this contrast: "NOPE".
    Code
      plot_volcano_ring(make_toy_da(), ring_ex, contrast = "A")
    Condition
      Error in `plot_volcano_ring()`:
      ! No contrast "A" in `da`; it holds "toy".
    Code
      plot_dot_matrix(data.frame())
    Condition
      Error in `plot_dot_matrix()`:
      ! `enrichment` must be an <enrichment>, not <data.frame>.
      i Build one with `as_enrichment()`.
    Code
      plot_dot_matrix(ex, contrasts = "C")
    Condition
      Error in `plot_dot_matrix()`:
      ! No contrast "C" in `enrichment`; it holds "A" and "B".
    Code
      plot_dot_matrix(ex, labels = 3)
    Condition
      Error in `plot_dot_matrix()`:
      ! `labels` must be "short", "clean", a character vector named by term,
        a data frame with term and label columns, or a function.
    Code
      plot_scatter(ex, "A", "A")
    Condition
      Error in `plot_scatter()`:
      ! `x` and `y` must be different contrasts.
    Code
      plot_scatter(ex, "A", "B", colour_by = "nope")
    Condition
      Error in `plot_scatter()`:
      ! Column "nope" not found in `enrichment`.
      i Available columns: "database", "term", "size", "score_x", "score_y", "p_x", "p_y", "padj_x", "padj_y", "dedup_status_x", "dedup_status_y", "sig_x", "sig_y", and "significance".
      i Numeric columns: "size", "score_x", "score_y", "p_x", "p_y", "padj_x", "padj_y", "sig_x", and "sig_y".
      i Pass `colour_by = "<name>"` or rename your column.
    Code
      list_labels(ex, contrast = "C")
    Condition
      Error in `list_labels()`:
      ! No contrast "C" in `enrichment`; it holds "A" and "B".
    Code
      as_enrichment(data.frame(term = "a"))
    Condition
      Error in `as_enrichment()`:
      ! Name the contrast these results belong to.
      i Pass a named list, e.g. `as_enrichment(list(Aging = res))`, or a table with a contrast column.
    Code
      as_enrichment(list(A = data.frame(foo = 1)))
    Condition
      Error in `as_enrichment()`:
      ! Can't tell which test produced this table.
      i Set `enrichment_test`; use "custom" with the column arguments for anything else.
    Code
      as_da(no_logfc, contrast = "A", species = NULL)
    Condition
      Error in `as_da()`:
      ! Column "logFC" not found in `x`.
      i Available columns: "gene", "P.Value", "padj", and "pi_eq2".
      i Numeric columns: "P.Value", "padj", and "pi_eq2".
      i Pass `logfc = "<name>"` or rename your column.
    Code
      run_enrichment(data.frame(), list())
    Condition
      Error in `run_enrichment()`:
      ! `study` must come from `read_study()` or `as_da()`, not <data.frame>.
    Code
      write_plot(list(1), "out.pdf")
    Condition
      Error in `write_plot()`:
      ! `panels` must be a named list of 1 to 26 ggplots.
    Code
      load_gene_sets(species = "Martian")
    Condition
      Error in `load_gene_sets()`:
      ! `species` must be one of "Homo sapiens", "Mus musculus", and "Rattus norvegicus".
    Code
      read_example("nope")
    Condition
      Error in `read_example()`:
      ! No example study "nope"; see `read_example()`.

