# Cross-platform font metrics make exact-pixel diffs flaky on CI. Pin these
# to the local development environment via skip_on_ci(); reviewers can run
# them locally with `testthat::snapshot_review()`.

toy_ring <- function(...) {
  suppressMessages(plot_volcano_ring(make_toy_da(), make_toy_ring_enrichment(),
    databases = NULL, term_threshold = 1, n_terms = Inf, ...
  ))
}

snapshots <- list(
  "toy-default" = list(title = "toy default"),
  "toy-viridis" = list(title = "toy viridis", theme = plot_theme(palette = "viridis")),
  "toy-okabe" = list(title = "toy okabe", theme = plot_theme(palette = "okabe"))
)

for (name in names(snapshots)) {
  test_that(paste(name, "snapshot is stable"), {
    skip_on_ci()
    skip_if_not_installed("vdiffr")
    vdiffr::expect_doppelganger(name, do.call(toy_ring, snapshots[[name]]))
  })
}

test_that("dot matrix snapshots are stable", {
  skip_on_ci()
  skip_if_not_installed("vdiffr")
  x <- make_toy_scatter_enrichment()
  x@results$leading_edge <- lapply(seq_len(nrow(x@results)), function(i) paste0("G", seq_len(5)))
  vdiffr::expect_doppelganger("dot-matrix-grid", plot_dot_matrix(x, n_terms = 2, title = "toy matrix"))
  vdiffr::expect_doppelganger(
    "dot-matrix-strips",
    plot_dot_matrix(x, n_terms = 2, leading_edge = TRUE, counts = TRUE, title = "toy matrix")
  )
})
