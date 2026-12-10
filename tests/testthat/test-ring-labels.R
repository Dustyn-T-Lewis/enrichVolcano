long_ring <- function(n = 12, one_way = FALSE, labels = "short", ...) {
  tbl <- term_labels()
  d <- data.frame(
    pathway = tbl$term[order(-nchar(tbl$short))][seq_len(n)],
    NES = if (one_way) rep(2, n) else rep(c(2, -2), length.out = n),
    padj = seq(0.001, 0.04, length.out = n), size = 30
  )
  x <- suppressMessages(as_enrichment(list(toy = d),
    enrichment_test = "custom", term = "pathway", score = "NES", score_type = "NES"
  ))
  if (is.function(labels)) labels <- labels(d$pathway)
  suppressMessages(plot_volcano_ring(make_toy_da(), x, labels = labels, ...))
}

own_labels <- function(terms) {
  stats::setNames(rep("Respiratory electron\ntransport and ATP synthesis", length(terms)), terms)
}

too_wide <- function(terms) {
  stats::setNames(rep(paste0(strrep("Respiratory electron transport ", 3), "\nand heat"), length(terms)), terms)
}

pages <- list(c(7, 7.5), c(10, 8))

test_that("label_inches measures wider text as wider and two lines as taller", {
  open_before <- grDevices::dev.list()
  s <- label_inches(c("i", "WWWW", "one\ntwo"), 2.8, "")
  expect_lt(s$w[1], s$w[2])
  expect_gt(s$h[3], s$h[1])
  expect_identical(grDevices::dev.list(), open_before)
})

test_that("the longest shipped labels stay inside the panel on write_plot's page and a larger one", {
  for (page in pages) {
    expect_lte(ring_label_overflow(long_ring(), page[1], page[2]), 0)
    expect_lte(ring_label_overflow(long_ring(2), page[1], page[2]), 0)
  }
})

test_that("one-way rings fit, in their half or over the whole circle", {
  for (page in pages) {
    expect_lte(ring_label_overflow(long_ring(one_way = TRUE), page[1], page[2]), 0)
    expect_lte(ring_label_overflow(long_ring(one_way = TRUE, arc_span = "auto"), page[1], page[2]), 0)
  }
})

test_that("long hand-written labels and larger text still fit", {
  for (page in pages) {
    expect_lte(ring_label_overflow(long_ring(label_size = 3.6), page[1], page[2]), 0)
    expect_lte(ring_label_overflow(long_ring(labels = own_labels), page[1], page[2]), 0)
    expect_lte(ring_label_overflow(long_ring(labels = own_labels, label_size = 3.6), page[1], page[2]), 0)
  }
})

test_that("labels no page can hold are reported, not clipped in silence", {
  expect_warning(long_ring(labels = too_wide), "too wide", class = "enrichVolcano_label_warning")
  expect_no_warning(long_ring(labels = own_labels))
})

test_that("an empty ring keeps room beyond the tallest arc", {
  empty <- suppressMessages(plot_volcano_ring(make_toy_da(), make_toy_ring_enrichment(), term_threshold = 1e-12))
  half <- ggplot2::ggplot_build(empty)$layout$panel_params[[1]]$x.range[2]
  expect_gt(half, 4.8 + 0.55 + 1.6 + 0.6)
})

toy_ring <- function(labels) {
  plot_volcano_ring(
    make_toy_da(), make_toy_ring_enrichment(),
    databases = NULL, term_threshold = 1, n_terms = Inf, labels = labels
  )
}

first_long <- function(terms) {
  c("Mitochondrial\nelectron\ntransport\nNADH to ubiquinone", rep("one\ntwo\nthree", length(terms) - 1))
}

test_that("labels past three lines get a message that names the term and the fix", {
  expect_message(toy_ring(first_long), class = "enrichVolcano_long_labels")
  msg <- tryCatch(toy_ring(first_long), enrichVolcano_long_labels = function(m) cli::ansi_strip(conditionMessage(m)))
  expect_match(msg, "1 term label", fixed = TRUE)
  expect_match(msg, make_toy_ring_enrichment()@results$term[1], fixed = TRUE)
  expect_match(msg, "labels", fixed = TRUE)
  expect_match(msg, "list_labels", fixed = TRUE)
})

test_that("labels of three lines or fewer stay quiet", {
  three <- function(terms) rep("one\ntwo\nthree", length(terms))
  expect_no_message(toy_ring(three), class = "enrichVolcano_long_labels")
  expect_no_message(toy_ring("short"), class = "enrichVolcano_long_labels")
})
