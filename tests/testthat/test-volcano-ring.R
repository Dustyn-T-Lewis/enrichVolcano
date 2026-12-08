# Every toy term on the ring, no database filter: the pre-1.0 behaviour.
ring <- function(v = make_toy_da(), x = make_toy_ring_enrichment(), ...) {
  suppressMessages(plot_volcano_ring(v, x, databases = NULL, term_threshold = 1, n_terms = Inf, ...))
}

fill_title <- function(p) p$scales$get_scales("fill")$name

test_that("plot_volcano_ring returns a ggplot from an enrichment", {
  expect_s3_class(ring(), "ggplot")
})

test_that("plot_volcano_ring builds without leading edges (no ticks)", {
  x <- make_toy_ring_enrichment()
  r <- x@results
  r$leading_edge <- rep(list(character(0)), nrow(r))
  x@results <- r
  expect_s3_class(ring(x = x), "ggplot")
})

test_that("plot_volcano_ring works with the okabe palette", {
  expect_s3_class(ring(theme = plot_theme(palette = "okabe")), "ggplot")
})

test_that("plot_volcano_ring runs on the bundled YvO example with default selection", {
  skip_if_not_installed("org.Hs.eg.db")
  da <- suppressMessages(read_example("yvo"))$da
  ex <- suppressMessages(as_enrichment(read.csv(
    system.file("extdata", "examples", "yvo_fgsea.csv.gz", package = "enrichVolcano")
  )))
  expect_no_warning(p <- suppressMessages(plot_volcano_ring(da, ex, contrast = "Training_Young")))
  expect_s3_class(p, "ggplot")
  expect_identical(fill_title(p), "NES")
})

test_that("the legend is titled with the score type", {
  v <- make_toy_da()
  fry <- utils::read.csv(test_path("fixtures", "limma_fry.csv"), row.names = 1)
  x <- suppressMessages(as_enrichment(list(toy = fry)))
  p <- ring(v, x)
  expect_identical(fill_title(p), "signed -log10(FDR)")
})

test_that("a multi-contrast object needs a contrast, and a real one", {
  x <- make_toy_ring_enrichment(c("A", "B"))
  v <- make_toy_da(c("A", "B"))
  expect_error(plot_volcano_ring(v, x), class = "enrichVolcano_input_error")
  expect_error(plot_volcano_ring(v, x, contrast = "C"), "C", class = "enrichVolcano_input_error")
  expect_s3_class(ring(v, x, contrast = "B"), "ggplot")
})

test_that("plot_volcano_ring refuses a plain enrichment table", {
  expect_error(
    plot_volcano_ring(make_toy_da(), make_toy_enrich()),
    "as_enrichment",
    class = "enrichVolcano_input_error"
  )
})

test_that("default selection drops non-significant terms from the ring", {
  labels_in <- function(p) {
    unlist(lapply(ggplot2::ggplot_build(p)$data, function(d) {
      if ("label" %in% names(d)) as.character(d$label) else character(0)
    }))
  }
  all_terms <- labels_in(ring())
  selected <- labels_in(suppressMessages(
    plot_volcano_ring(make_toy_da(), make_toy_ring_enrichment(), databases = NULL)
  ))
  expect_true(any(grepl("Toy E", all_terms)))
  expect_false(any(grepl("Toy E", selected)))
})

test_that("a ring with no terms left keeps the volcano's scale and says why", {
  expect_message(
    p <- plot_volcano_ring(make_toy_da(), make_toy_ring_enrichment(), databases = NULL, term_threshold = 1e-9),
    class = "enrichVolcano_empty_ring"
  )
  expect_match(p$labels$subtitle, "No terms pass the selection")
  skip_if_not_installed("org.Hs.eg.db")
  da <- suppressMessages(read_example("yvo"))$da
  ex <- suppressMessages(as_enrichment(read.csv(
    system.file("extdata", "examples", "yvo_fgsea.csv.gz", package = "enrichVolcano")
  )))
  half <- function(...) {
    p <- suppressMessages(plot_volcano_ring(da, ex, contrast = "Training_Young", ...))
    ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x.range[2]
  }
  expect_equal(half(term_threshold = 0), half(), tolerance = 0.15)
})

test_that("arc_height_range sets the shortest and tallest arc extent", {
  e <- make_toy_ring_enrichment()@results
  mag <- -log10(pmax(e$padj, 1e-300))
  wide <- ev_ring_geometry(e, "term", "padj", "score", mag, e$leading_edge,
    min_height = 0.1, max_height = 3
  )
  heights <- wide$arc_r1_var - ev_ring_r_outer
  expect_lte(max(heights), 3)
  expect_gte(min(heights), 0.1 - 1e-8)
})

test_that("a fry ring's fill scale spans its scores instead of squishing at 3", {
  fry <- utils::read.csv(test_path("fixtures", "limma_fry.csv"), row.names = 1)
  x <- suppressMessages(as_enrichment(list(toy = fry)))
  p <- ring(x = x)
  limits <- p$scales$get_scales("fill")$limits
  expect_equal(max(limits), max(abs(x@results$score[x@results$padj < 0.05])))
})

test_that("the ring holds at most n_terms terms in total", {
  arcs <- function(p) {
    geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
    length(unique(ggplot2::layer_data(p, which(geoms == "GeomArcBar")[1])$group))
  }
  x <- make_toy_ring_enrichment()
  expect_identical(arcs(suppressMessages(plot_volcano_ring(make_toy_da(), x, databases = NULL, n_terms = 3))), 3L)
  expect_identical(formals(plot_volcano_ring)$n_terms, 12)
})

test_that("results without set sizes draw arcs by padj instead of failing", {
  ora <- data.frame(term = c("S1", "S2", "S3"), padj = c(0.001, 0.01, 0.02), direction = c("up", "down", "up"))
  x <- as_enrichment(list(toy = ora), enrichment_test = "ora")
  expect_s3_class(suppressMessages(plot_volcano_ring(make_toy_da(), x)), "ggplot")
})

test_that("the default draws from every database", {
  expect_null(formals(plot_volcano_ring)$databases)
  x <- make_toy_ring_enrichment()
  r <- x@results
  r$database <- "KEGG"
  x@results <- r
  expect_s3_class(suppressMessages(plot_volcano_ring(make_toy_da(), x)), "ggplot")
})

test_that("the panel widens to fit long labels at the sides", {
  x <- make_toy_ring_enrichment()
  r <- x@results
  r$term[r$term == "HALLMARK_TOY_B"] <- "HALLMARK_A_VERY_LONG_PATHWAY_NAME_THAT_SITS_AT_THE_SIDE"
  x@results <- r
  ranges <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]][c("x.range", "y.range")]
  short <- ranges(ring())
  long <- ranges(ring(x = x))
  expect_gt(diff(long$x.range), diff(short$x.range))
  expect_equal(sum(long$x.range), 0)
})

test_that("a ring whose terms all go one way keeps them in that half", {
  e <- data.frame(term = paste0("T", 1:4), padj = c(0.01, 0.02, 0.03, 0.04), score = c(-2, -1.5, -1.2, -1))
  down <- ev_ring_geometry(e, "term", "padj", "score", rep(1, 4), rep(list(character(0)), 4))
  expect_true(all(down$start_deg > 180 & down$end_deg < 360))
  e$score <- -e$score
  up <- ev_ring_geometry(e, "term", "padj", "score", rep(1, 4), rep(list(character(0)), 4))
  expect_true(all(up$start_deg > 0 & up$end_deg < 180))
  expect_identical(up$term[order(up$start_deg)], paste0("T", 1:4))
})

test_that("arc_span = \"auto\" spreads a one-way ring over the whole circle", {
  e <- data.frame(term = paste0("T", 1:12), padj = seq(0.01, 0.12, 0.01), score = -seq(2, 0.9, length.out = 12))
  geometry <- function(span) {
    ev_ring_geometry(e, "term", "padj", "score", rep(1, 12), rep(list(character(0)), 12), arc_span = span)
  }
  split <- geometry("split")
  full <- geometry("auto")
  expect_true(all(split$start_deg > 180 & split$end_deg < 360))
  expect_gt(max(full$end_deg) - min(full$start_deg), 300)
  expect_true(all(full$end_deg - full$start_deg > split$end_deg - split$start_deg))
  expect_identical(full$term[order(full$start_deg)], paste0("T", 1:12))
})

test_that("arc_span = \"auto\" leaves a ring with both directions as it was", {
  e <- data.frame(term = paste0("T", 1:4), padj = 1:4 / 100, score = c(2, -1.5, 1.2, -1))
  geometry <- function(span) {
    ev_ring_geometry(e, "term", "padj", "score", rep(1, 4), rep(list(character(0)), 4), arc_span = span)
  }
  expect_identical(geometry("auto"), geometry("split"))
})

test_that("plot_volcano_ring() checks arc_span", {
  expect_s3_class(ring(arc_span = "auto"), "ggplot")
  expect_error(ring(arc_span = "round"), "split.*auto")
})

test_that("each drawing argument changes the ring", {
  build <- function(p) {
    b <- ggplot2::ggplot_build(p)
    list(b$data, b$layout$panel_params[[1]][c("x.range", "y.range")], b$plot$labels)
  }
  base <- build(ring())
  changes <- list(
    ring_thickness = 0.9, label_size = 4, arc_height_range = c(0.2, 2), volcano_radius = 3,
    ring_radius = 5, logfc_threshold = 2, p_threshold = 0.01, label_genes = "G1"
  )
  for (arg in names(changes)) {
    expect_false(identical(build(do.call(ring, changes[arg])), base), info = arg)
  }
})

test_that("labels on a crowded one-sided ring do not overlap", {
  words <- c(
    "CHOLESTEROL_HOMEOSTASIS", "PEROXISOME", "LIPID_METABOLISM", "AMINO_ACID_METABOLISM",
    "DETOXIFICATION", "MODIFIED_AMINO_ACID_METABOLISM", "FATTY_ACID_METABOLISM", "BILE_ACID_METABOLISM",
    "ADIPOGENESIS", "PROTEIN_MATURATION", "SULFUR_COMPOUND_METABOLISM", "ESTROGEN_RESPONSE_LATE"
  )
  up <- data.frame(term = paste0("SET_", words), score = seq(3, 1.5, length.out = 12), padj = 0.001 * 1:12, size = 50)
  x <- suppressMessages(as_enrichment(list(toy = up), enrichment_test = "custom", score_type = "NES"))
  p <- suppressMessages(plot_volcano_ring(make_toy_da(), x))
  arc_labels <- function(d) "label" %in% names(d) && any(grepl("Peroxisome", d$label))
  d <- Filter(arc_labels, ggplot2::ggplot_build(p)$data)[[1]]
  b <- label_boxes(d$x, d$y, d$hjust, d$vjust, d$label, d$size[1])
  pairs <- utils::combn(nrow(b), 2)
  clash <- b$x0[pairs[1, ]] < b$x1[pairs[2, ]] & b$x0[pairs[2, ]] < b$x1[pairs[1, ]] &
    b$y0[pairs[1, ]] < b$y1[pairs[2, ]] & b$y0[pairs[2, ]] < b$y1[pairs[1, ]]
  expect_false(any(clash))
})

test_that("no arc is wider than in a full ring of 12", {
  width <- function(score) {
    e <- data.frame(term = paste0("T", seq_along(score)), padj = 0.01, score = score)
    g <- ev_ring_geometry(e, "term", "padj", "score", rep(1, nrow(e)), rep(list(character(0)), nrow(e)))
    g$end_deg - g$start_deg
  }
  full <- width(rep(c(2, -2), 6))
  expect_equal(max(full), min(full))
  for (score in list(2, -2, c(2, -2), c(2, -1, -2), c(2, 1))) {
    expect_lte(max(width(score)), full[1] + 1e-9)
  }
  expect_equal(width(c(2, -1, -2)), rep(full[1], 3))
})

test_that("the default ring takes the n_terms most significant unique terms, whatever their direction", {
  r <- make_toy_ring_enrichment()@results
  twin <- r[r$term == "HALLMARK_TOY_A", ]
  twin$database <- "Other"
  twin$padj <- 0.0001
  picked <- ring_terms(rbind(r, twin), 0.05, 3, NULL)
  expect_identical(picked$term, c("HALLMARK_TOY_A", "HALLMARK_TOY_D", "HALLMARK_TOY_C"))
  expect_identical(picked$padj[1], 0.0001)
  expect_identical(sum(picked$score > 0), 1L)
})

test_that("a hand-picked term found in two databases is drawn once", {
  x <- make_toy_ring_enrichment()
  r <- x@results
  twin <- r[1, ]
  twin$database <- "Other"
  twin$padj <- 0.3
  x@results <- rbind(r, twin)
  picked <- ring_terms(x@results, 0.05, 12, terms = r$term[1])
  expect_identical(nrow(picked), 1L)
  expect_identical(picked$padj, r$padj[1])
})

toy_da <- function(contrasts = c("A", "B")) {
  v <- lapply(contrasts, function(ctr) transform(make_toy_volc(), contrast = ctr))
  as_da(do.call(rbind, v), species = NULL)
}

test_that("plot_volcano_ring reads as_da output for the chosen contrast, without warning", {
  expect_no_warning(p <- suppressMessages(plot_volcano_ring(
    toy_da(), make_toy_ring_enrichment(c("A", "B")),
    contrast = "B", databases = NULL
  )))
  expect_s3_class(p, "ggplot")
})

test_that("a plain volcano table is refused", {
  expect_error(
    plot_volcano_ring(as.data.frame(make_toy_volc()), make_toy_ring_enrichment()),
    "as_da",
    class = "enrichVolcano_input_error"
  )
})

test_that("results with no p-values draw the volcano from padj", {
  d <- toy_da("A")
  d$p <- NA_real_
  expect_s3_class(suppressMessages(plot_volcano_ring(d, make_toy_ring_enrichment("A"), databases = NULL)), "ggplot")
})

test_that("results without adjusted p-values colour the volcano by nominal p", {
  d <- toy_da("A")
  d$padj <- NA_real_
  p <- suppressMessages(plot_volcano_ring(d, make_toy_ring_enrichment("A"), databases = NULL))
  labels <- unlist(lapply(ggplot2::ggplot_build(p)$data, function(l) if ("label" %in% names(l)) l$label))
  expect_false(anyNA(labels))
  expect_true(as.character(sum(d$p < 0.05 & d$logFC > 0)) %in% labels)
})

test_that("results with neither p nor padj are refused", {
  d <- toy_da("A")
  d$p <- NA_real_
  d$padj <- NA_real_
  expect_error(
    plot_volcano_ring(d, make_toy_ring_enrichment("A"), databases = NULL),
    class = "enrichVolcano_data_error"
  )
})

test_that("a volcano with no fold changes and no signal still draws inside the ring", {
  flat <- make_toy_da()
  flat$logFC <- 0
  flat$p <- 1
  flat$padj <- 1
  p <- suppressMessages(plot_volcano_ring(flat, make_toy_ring_enrichment(), databases = NULL, term_threshold = 1))
  pts <- ggplot2::layer_data(p, which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))[1])
  expect_true(all(is.finite(pts$x)) && all(is.finite(pts$y)))
  expect_true(all(pts$x == 0))
})

test_that("ticks on an arc narrower than their padding still fan out inside it", {
  ring <- data.frame(.ev_start_rad = 1, .ev_end_rad = 1.001)
  ring$.ev_genes <- list(c("G1", "G2"))
  da <- data.frame(gene = c("G1", "G2"), logFC = c(1, -1))
  ticks <- ev_tick_data(ring, da, gene_col = "gene", logfc_col = "logFC", tick_r0 = 1, tick_r1 = 2)
  expect_identical(ticks$gene, c("G1", "G2"))
  expect_true(all(is.finite(c(ticks$x0, ticks$y0, ticks$x1, ticks$y1))))
  expect_gt(ticks$x0[2], ticks$x0[1])
})

test_that("plot_volcano_ring takes the twenty arguments of 3.0.0", {
  expect_identical(names(formals(plot_volcano_ring)), c(
    "da", "enrichment", "contrast", "databases", "collapse", "term_threshold", "n_terms", "terms", "labels",
    "p_threshold", "logfc_threshold", "title", "label_genes", "volcano_radius", "ring_radius", "ring_thickness",
    "arc_height_range", "arc_span", "label_size", "theme"
  ))
})

test_that("label_genes labels the named proteins by symbol or accession and no others", {
  text_of <- function(p) {
    b <- ggplot2::ggplot_build(p)
    repel <- vapply(b$plot$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1))
    unlist(lapply(b$data[repel], `[[`, "label"))
  }
  expect_null(text_of(ring()))
  expect_setequal(text_of(ring(label_genes = c("G1", "G15"))), c("G1", "G15"))
})
