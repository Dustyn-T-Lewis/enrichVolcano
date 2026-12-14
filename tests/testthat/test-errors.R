test_that("input error class fires for non-data.frame da", {
  expect_error(
    plot_volcano_ring(list(), make_toy_ring_enrichment()),
    class = "enrichVolcano_input_error"
  )
})

test_that("ring_radius must be a single positive number", {
  for (bad in list(0, -3, c(1, 2), "4", NA_real_)) {
    expect_error(
      plot_volcano_ring(make_toy_da(), make_toy_ring_enrichment(), ring_radius = bad),
      class = "enrichVolcano_param_error"
    )
  }
})

test_that("arc_height_range must be c(min, max) with 0 <= min <= max", {
  for (bad in list(1.6, c(1.6, 0.05), c(-1, 1), c(0.1, NA))) {
    expect_error(
      plot_volcano_ring(make_toy_da(), make_toy_ring_enrichment(), arc_height_range = bad),
      class = "enrichVolcano_param_error"
    )
  }
})

test_that("ring_radius below volcano_radius warns about overflow", {
  expect_warning(
    suppressMessages(plot_volcano_ring(make_toy_da(), make_toy_ring_enrichment(),
      ring_radius = 2, volcano_radius = 3.5
    )),
    class = "enrichVolcano_param_warning"
  )
})

test_that("column error class fires for a missing volc column", {
  v <- make_toy_da()
  v$logFC <- NULL
  expect_error(
    plot_volcano_ring(v, make_toy_ring_enrichment()),
    class = "enrichVolcano_column_error"
  )
})

test_that("data error class fires for impossible padj", {
  v <- make_toy_da()
  v$p[1] <- 2
  expect_error(
    plot_volcano_ring(v, make_toy_ring_enrichment()),
    class = "enrichVolcano_data_error"
  )
})

test_that("param error class fires for a bad score_stops length", {
  expect_error(
    plot_theme(score_stops = c(-1, 1)),
    class = "enrichVolcano_param_error"
  )
})

test_that("invalid colour fires its own classed error", {
  expect_error(
    plot_theme(up = "not_a_real_colour"),
    class = "enrichVolcano_param_error"
  )
})

test_that("every classed error inherits enrichVolcano_error", {
  err <- tryCatch(
    plot_volcano_ring(list(), make_toy_ring_enrichment()),
    error = function(e) e
  )
  expect_s3_class(err, "enrichVolcano_error")
})

test_that("errors name the function the user called and say what to change", {
  da <- make_toy_da(c("A", "B"))
  ring_ex <- make_toy_ring_enrichment(c("A", "B"))
  ex <- make_toy_scatter_enrichment()
  no_logfc <- make_toy_volc()
  no_logfc$logFC <- NULL
  expect_snapshot(error = TRUE, {
    plot_theme(up = "not_a_colour")
    plot_theme(score_stops = c(-1, 1))
    plot_volcano_ring(list(), ring_ex)
    plot_volcano_ring(da, ring_ex)
    plot_volcano_ring(da, ring_ex, contrast = "A", ring_radius = -1)
    plot_volcano_ring(da, ring_ex, contrast = "A", terms = "NOPE")
    plot_volcano_ring(make_toy_da(), ring_ex, contrast = "A")
    plot_dot_matrix(data.frame())
    plot_dot_matrix(ex, contrasts = "C")
    plot_dot_matrix(ex, labels = 3)
    plot_scatter(ex, "A", "A")
    plot_scatter(ex, "A", "B", colour_by = "nope")
    list_labels(ex, contrast = "C")
    as_enrichment(data.frame(term = "a"))
    as_enrichment(list(A = data.frame(foo = 1)))
    as_da(no_logfc, contrast = "A", species = NULL)
    run_enrichment(data.frame(), list())
    write_plot(list(1), "out.pdf")
    load_gene_sets(species = "Martian")
    read_example("nope")
  })
})

test_that("warnings carry the package's warning class", {
  expect_warning(
    suppressMessages(plot_volcano_ring(make_toy_da(), make_toy_ring_enrichment(),
      ring_radius = 2, volcano_radius = 3.5
    )),
    class = "enrichVolcano_warning"
  )
})

test_that("each note has its own class, so it can be silenced alone", {
  ex <- make_toy_scatter_enrichment()
  res <- ex@results
  ex@results <- res[!(res$contrast == "B" & res$term == "T06"), ]
  expect_message(plot_scatter(ex, "A", "B"), class = "enrichVolcano_unpaired_terms")

  ex@results <- transform(res, padj = NA_real_, p = 0.01)
  expect_message(plot_scatter(ex, "A", "B"), class = "enrichVolcano_nominal_p")

  tbl <- data.frame(contrast = "A", term = c("a", "b"), score = c(1, NA), padj = 0.01)
  expect_message(as_enrichment(tbl, enrichment_test = "custom"), class = "enrichVolcano_dropped_rows")

  sets <- make_toy_gene_sets()
  sets$SET_A <- NULL
  expect_message(dedup_terms(make_toy_dedup_enrichment(), sets), class = "enrichVolcano_dedup_missing_sets")
})
