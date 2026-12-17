# Which rows of an enrichment a plot draws. Shared by plot_volcano_ring() and
# plot_scatter() so both read the same view of one object.

check_enrichment <- function(x, arg = "enrichment", call = rlang::caller_env()) {
  if (!S7::S7_inherits(x, enrichment)) {
    ev_abort(
      c(
        "{.arg {arg}} must be an {.cls enrichment}, not {.cls {class(x)[1]}}.",
        i = "Build one with {.fn as_enrichment}."
      ),
      class = "enrichVolcano_input_error",
      call = call
    )
  }
}

is_enrichment_list <- function(x) {
  is.list(x) && length(x) > 0 && all(vapply(x, S7::S7_inherits, logical(1), class = enrichment))
}

contrast_rows <- function(results, contrast, arg = "enrichment", call = rlang::caller_env()) {
  available <- unique(results$contrast)
  if (is.null(contrast)) {
    if (length(available) > 1) {
      ev_abort(
        "{.arg {arg}} holds {length(available)} contrasts; choose one with {.arg contrast}: {.val {available}}.",
        class = "enrichVolcano_input_error",
        call = call
      )
    }
    contrast <- available
  }
  if (!isTRUE(contrast %in% available)) {
    ev_abort(
      "No contrast {.val {contrast}} in {.arg {arg}}; it holds {.val {available}}.",
      class = "enrichVolcano_input_error",
      call = call
    )
  }
  results[results$contrast == contrast, , drop = FALSE]
}

filter_view <- function(results, databases, collapse, call = rlang::caller_env()) {
  if (!is.null(databases)) {
    present <- unique(results$database[!is.na(results$database)])
    if (length(present) == 0) {
      ev_inform(
        "These results carry no database labels, so {.arg databases} was not applied.",
        class = "enrichVolcano_databases_skipped"
      )
    } else if (!any(databases %in% present)) {
      ev_abort(
        c("None of {.val {databases}} is in these results.", i = "Available: {.val {present}}."),
        class = "enrichVolcano_input_error",
        call = call
      )
    } else {
      results <- results[results$database %in% databases, , drop = FALSE]
    }
  }
  if (collapse && "dedup_status" %in% names(results)) {
    results <- results[is.na(results$dedup_status) | results$dedup_status != "redundant", , drop = FALSE]
  }
  results
}

ring_terms <- function(results, term_threshold, n_terms, terms, call = rlang::caller_env()) {
  if (!is.null(terms)) {
    missing <- setdiff(terms, results$term)
    if (length(missing) > 0) {
      ev_abort("{.arg terms} not found in this contrast: {.val {missing}}.",
        class = "enrichVolcano_input_error",
        call = call
      )
    }
    picked <- results[results$term %in% terms, , drop = FALSE]
    picked <- picked[order(picked$padj), , drop = FALSE]
    return(picked[!duplicated(picked$term), , drop = FALSE])
  }
  sig <- results[!is.na(results$padj) & results$padj < term_threshold, , drop = FALSE]
  sig <- sig[order(sig$padj), , drop = FALSE]
  utils::head(sig[!duplicated(sig$term), , drop = FALSE], n_terms)
}

# Arc height: -log10(padj) for NES, set size for other scores when every term has one.
arc_magnitude <- function(score_type, padj, size) {
  if (identical(score_type, "NES") || anyNA(size)) -log10(pmax(padj, .Machine$double.xmin)) else size
}

default_score_limits <- function(score_type, results, term_threshold) {
  if (identical(score_type, "NES")) {
    return(c(-3, 3))
  }
  sig <- results$score[!is.na(results$padj) & results$padj < term_threshold]
  m <- max(abs(if (length(sig) > 0) sig else results$score), 0, na.rm = TRUE)
  if (m == 0) m <- 1
  c(-m, m)
}
