# In make_toy_scatter_enrichment(), by padj: A has up T12 T01 T09 T02 and down
# T03 T04 T10; B has up T12 T01 T05 T04 and down T03 T10 T11.
toy_rows <- function(...) {
  x <- make_toy_scatter_enrichment()
  matrix_terms(x@results, c("A", "B"), term_threshold = 0.05, ...)
}

built <- function(p) ggplot2::ggplot_build(p)

test_that("each contrast gives its most significant terms each way, up first", {
  rows <- toy_rows(n_terms = 2, terms = NULL)
  expect_identical(rows$term[rows$block == "A"], c("T12", "T01", "T03", "T04"))
})

test_that("a term an earlier contrast took is skipped, not repeated", {
  rows <- toy_rows(n_terms = 2, terms = NULL)
  expect_identical(rows$term[rows$block == "B"], c("T05", "T10", "T11"))
  expect_false(anyDuplicated(rows$term) > 0)
})

test_that("contrast order decides which contrast claims a shared term", {
  x <- make_toy_scatter_enrichment()
  rows <- matrix_terms(x@results, c("B", "A"), term_threshold = 0.05, n_terms = 2, terms = NULL)
  expect_identical(rows$term[rows$block == "B"], c("T12", "T01", "T03", "T10"))
  expect_identical(rows$term[rows$block == "A"], c("T09", "T02", "T04"))
})

test_that("terms overrides the selection and groups each under its most significant contrast", {
  rows <- toy_rows(n_terms = 2, terms = c("T05", "T02", "T06"))
  expect_identical(rows$term, c("T02", "T06", "T05"))
  expect_identical(as.character(rows$block), c("A", "A", "B"))
  expect_error(toy_rows(n_terms = 2, terms = "T99"), "T99", class = "enrichVolcano_input_error")
})

test_that("the matrix has one column per contrast and one row per chosen term", {
  p <- plot_dot_matrix(make_toy_scatter_enrichment(), n_terms = 2)
  expect_s3_class(p, "ggplot")
  dots <- p$data
  expect_identical(levels(dots$contrast), c("A", "B"))
  expect_setequal(dots$term, c("T12", "T01", "T03", "T04", "T05", "T10", "T11"))
  expect_identical(nrow(dots), 14L)
})

test_that("dot size is -log10 FDR capped at 4 and the ring marks significance", {
  x <- make_toy_scatter_enrichment()
  x@results$padj[x@results$term == "T12" & x@results$contrast == "A"] <- 1e-9
  d <- plot_dot_matrix(x, n_terms = 2)$data
  expect_identical(d$neg_log_fdr[d$term == "T12" & d$contrast == "A"], 4)
  expect_equal(d$neg_log_fdr[d$term == "T01" & d$contrast == "A"], 3)
  expect_identical(d$significant, d$padj < 0.05)
  ring <- built(plot_dot_matrix(x, n_terms = 2))$data[[2]]
  expect_identical(nrow(ring), sum(d$significant))
})

test_that("a box marks each group's own column", {
  boxes <- built(plot_dot_matrix(make_toy_scatter_enrichment(), n_terms = 2))$data[[3]]
  expect_equal(boxes$xmin, c(0.55, 1.55))
  expect_equal(boxes$ymax - boxes$ymin, c(4, 3))
})

test_that("contrasts picks and orders the columns", {
  x <- make_toy_scatter_enrichment()
  expect_identical(levels(plot_dot_matrix(x, contrasts = c("B", "A"))$data$contrast), c("B", "A"))
  expect_identical(levels(plot_dot_matrix(x, contrasts = "B")$data$contrast), "B")
  expect_error(plot_dot_matrix(x, contrasts = c("A", "Z")), "Z", class = "enrichVolcano_input_error")
})

test_that("databases narrows the terms and redundant terms are not chosen", {
  x <- make_toy_scatter_enrichment()
  expect_setequal(plot_dot_matrix(x, databases = "GO Slim")$data$term, c("T09", "T10", "T12", "T11"))
  x@results$dedup_status <- ifelse(x@results$term == "T12", "redundant", "kept")
  expect_false("T12" %in% plot_dot_matrix(x)$data$term)
  expect_true("T12" %in% plot_dot_matrix(x, collapse = FALSE)$data$term)
})

test_that("labels are the shared display labels", {
  p <- plot_dot_matrix(make_toy_scatter_enrichment(), labels = c(T01 = "First term"))
  drawn <- unlist(lapply(built(p)$layout$panel_params, function(pp) pp$y$get_labels()))
  expect_true("First term" %in% drawn)
})

test_that("with nothing significant the matrix says how to get one", {
  x <- make_toy_scatter_enrichment()
  x@results$padj <- 0.5
  expect_error(plot_dot_matrix(x), "term_threshold", class = "enrichVolcano_input_error")
})

# The count bars sit inside a nested, freed layout so their key and axis title can move.
bar_data <- function(part) part[[1]][[1]]$data

toy_with_edges <- function() {
  x <- make_toy_scatter_enrichment()
  x@results$leading_edge <- lapply(seq_len(nrow(x@results)), function(i) paste0("G", seq_len(5)))
  x
}

test_that("leading_edge adds each row's share of the set in its own contrast", {
  p <- plot_dot_matrix(toy_with_edges(), n_terms = 2, leading_edge = TRUE)
  expect_s3_class(p, "patchwork")
  edge <- p[[2]]$data
  expect_equal(edge$share[edge$term == "T01"], 5 / 20)
  expect_equal(edge$share[edge$term == "T12"], 5 / 10)
  expect_identical(nrow(edge), 7L)
})

test_that("leading_edge is refused for results without leading edges", {
  expect_error(
    plot_dot_matrix(make_toy_scatter_enrichment(), leading_edge = TRUE),
    "leading",
    class = "enrichVolcano_input_error"
  )
})

test_that("counts adds significant terms per contrast, up above zero, by database", {
  p <- plot_dot_matrix(make_toy_scatter_enrichment(), counts = TRUE)
  expect_s3_class(p, "patchwork")
  n <- bar_data(p[[2]])
  total <- function(contrast, sign) sum(n$n[n$contrast == contrast & sign(n$n) == sign])
  expect_identical(c(total("A", 1), total("A", -1)), c(4L, -3L))
  expect_identical(c(total("B", 1), total("B", -1)), c(4L, -3L))
  expect_identical(n$n[n$contrast == "A" & n$database == "GO Slim" & n$n > 0], 2L)
})

test_that("both strips sit beside and under the grid, with the keys in the corner", {
  p <- plot_dot_matrix(toy_with_edges(), leading_edge = TRUE, counts = TRUE, title = "Toy")
  expect_identical(length(p$patches$plots) + 1L, 4L)
  expect_identical(p[[1]]$labels$title, "Toy")
  expect_s3_class(p[[4]], "guide_area")
  expect_identical(bar_data(p[[3]])$n, bar_data(plot_dot_matrix(toy_with_edges(), counts = TRUE)[[2]])$n)
})

test_that("contrast names sit on the left, written across", {
  p <- plot_dot_matrix(make_toy_scatter_enrichment())
  expect_identical(p$facet$params$switch, "y")
  expect_identical(p$theme$strip.text.y.left$angle, 0)
})

test_that("leading-edge bars take the up and down colours", {
  th <- plot_theme(up = "#111111", down = "#222222")
  p <- plot_dot_matrix(toy_with_edges(), leading_edge = TRUE, theme = th)
  fills <- unique(ggplot2::layer_data(p[[2]])$fill)
  expect_setequal(fills, c("#111111", "#222222"))
})

test_that("database_colours sets the count bars; unnamed collections keep the defaults", {
  th <- plot_theme(database_colours = c(Hallmark = "#123456"))
  p <- plot_dot_matrix(make_toy_scatter_enrichment(), counts = TRUE, theme = th)
  fill <- ggplot2::ggplot_build(p[[2]][[1]][[1]])$plot$scales$get_scales("fill")
  expect_identical(unname(fill$map(c("Hallmark", "GO Slim"))), c("#123456", unname(grDevices::palette.colors(8)[2])))
})

test_that("the FDR key explains the rings", {
  p <- plot_dot_matrix(make_toy_scatter_enrichment(), term_threshold = 0.01)
  size <- p$scales$get_scales("size")
  expect_match(size$name, "ringed < 0.01", fixed = TRUE)
  expect_null(p$scales$get_scales("shape"))
})

test_that("the matrix and its strips draw without warnings", {
  pdf(NULL)
  on.exit(dev.off())
  expect_no_warning(print(plot_dot_matrix(make_toy_scatter_enrichment())))
  expect_no_warning(print(plot_dot_matrix(toy_with_edges(), leading_edge = TRUE, counts = TRUE)))
})

test_that("write_plot takes a dot matrix with strips", {
  skip_if_not(cairo_works(), "cairo cannot start here")
  file <- withr::local_tempfile(fileext = ".pdf")
  p <- plot_dot_matrix(toy_with_edges(), leading_edge = TRUE, counts = TRUE)
  expect_identical(write_plot(list(Matrix = p), file), file)
  expect_gt(file.size(file), 0)
})

test_that("plot_dot_matrix refuses what is not an enrichment object", {
  expect_error(plot_dot_matrix(data.frame()), class = "enrichVolcano_input_error")
})

test_that("a long term name is cut short so it cannot squeeze out the grid", {
  long <- strrep("Variant Mutation Caused Aberrant Something ", 3)
  name_terms <- function(terms) ifelse(terms == "T12", long, terms)
  p <- plot_dot_matrix(make_toy_scatter_enrichment(), n_terms = 2, labels = name_terms)
  shown <- p$scales$get_scales("y")$labels
  expect_identical(shown[["T12"]], paste0(substr(long, 1, 47), "..."))
  expect_identical(shown[["T01"]], "T01")
  expect_lte(max(nchar(shown)), 50)
})
