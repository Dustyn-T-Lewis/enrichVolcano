# Extracted from test-write-plot.R:76

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "enrichVolcano", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
toy_panels <- function() {
  list(
    Ring = suppressMessages(plot_volcano_ring(make_toy_da(), make_toy_ring_enrichment(),
      databases = NULL, term_threshold = 1, n_terms = Inf
    )),
    Scatter = suppressMessages(plot_scatter(make_toy_scatter_enrichment(), "A", "B"))
  )
}
cairo_works <- function() {
  before <- grDevices::dev.cur()
  suppressWarnings(grDevices::cairo_pdf(withr::local_tempfile(fileext = ".pdf")))
  opened <- !identical(grDevices::dev.cur(), before)
  if (opened) grDevices::dev.off()
  opened
}
pdf_pages <- function(file) pdftools::pdf_info(file)$pages

# test -------------------------------------------------------------------------
skip_on_ci()
skip_if_not_installed("vdiffr")
vdiffr::expect_doppelganger("composite-two-panels", compose_panels(toy_panels(), ncol = 2))
