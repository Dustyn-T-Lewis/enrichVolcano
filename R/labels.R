# The volcano points to label: rows whose symbol or accession is in `genes`,
# with `label_text` holding the symbol, or the accession when there is none.
gene_labels <- function(df, genes) {
  df$label_text <- ifelse(is.na(df$gene) | !nzchar(df$gene), df$protein, df$gene)
  df[df$gene %in% genes | df$protein %in% genes, , drop = FALSE]
}

# Display label for each term name, wrapped at `width` characters unless it
# already holds a line break. Hallmark and GO Slim terms take their label from
# the hand-written table inst/extdata/term_labels.csv: "short" fits two ring
# lines, "clean" spells every word out. Other names lose their database prefix
# and any `>` or `__` levels above the last, and are title-cased with common
# acronyms restored.
clean_label <- function(name, width = 15, style = c("short", "clean")) {
  style <- rlang::arg_match(style)
  out <- plain_label(name)
  tbl <- term_labels()
  hit <- match(name, tbl$term)
  out[!is.na(hit)] <- tbl[[style]][hit[!is.na(hit)]]
  wrap <- !is.na(out) & !grepl("\n", out, fixed = TRUE)
  out[wrap] <- stringr::str_wrap(out[wrap], width = width)
  out
}

term_labels <- function() {
  tbl <- utils::read.csv(system.file("extdata", "term_labels.csv", package = "enrichVolcano"))
  tbl$clean <- gsub("\\n", "\n", tbl$clean, fixed = TRUE)
  tbl$short <- gsub("\\n", "\n", tbl$short, fixed = TRUE)
  tbl
}

plain_label <- function(name) {
  prefix <- "^(HALLMARK|REACTOME|GOSLIM|KEGG_MEDICUS|KEGG_LEGACY|KEGG|GOBP|GOCC|GOMF|WP|CORUM|MITOCARTA)_"
  out <- sub(".*(>|__)", "", sub(prefix, "", name))
  expand_acronyms(stringr::str_to_title(tolower(gsub("_", " ", out))))
}

expand_acronyms <- function(x) {
  reps <- c(
    "\\bTca\\b" = "TCA", "\\bMapk(\\d?)\\b" = "MAPK\\1",
    "\\bPtk(\\d?)\\b" = "PTK\\1", "\\bRhoa\\b" = "RhoA",
    "\\bRhob\\b" = "RhoB", "\\bRhoc\\b" = "RhoC",
    "\\bGtpase\\b" = "GTPase", "\\bGtp\\b" = "GTP", "\\bGdp\\b" = "GDP",
    "\\bMrna\\b" = "mRNA", "\\bRna\\b" = "RNA", "\\bDna\\b" = "DNA",
    "\\bAtp\\b" = "ATP", "\\bNadh\\b" = "NADH", "\\bFadh\\b" = "FADH",
    "\\bRos\\b" = "ROS", "\\bIfn\\b" = "IFN", "\\bIl-?(\\d+)\\b" = "IL\\1",
    "\\bPi3k\\b" = "PI3K", "\\bAkt\\b" = "AKT", "\\bMtor\\b" = "mTOR",
    "\\bMtorc1\\b" = "MTORC1", "\\bE2f\\b" = "E2F", "\\bMyc\\b" = "MYC",
    "\\bKras\\b" = "KRAS", "\\bTnfa\\b" = "TNFA", "\\bNfkb\\b" = "NF-kB",
    "\\bG2m\\b" = "G2M", "\\bUv\\b" = "UV", "\\bWnt\\b" = "WNT",
    "\\bStat(\\d)\\b" = "STAT\\1", "\\bJak\\b" = "JAK", "\\bTgf\\b" = "TGF",
    "\\bPirnas?\\b" = "piRNAs", "\\bDgc\\b" = "DGC", "\\bMpc\\b" = "MPC",
    "\\bP53\\b" = "p53", "\\bSlc25a\\b" = "SLC25A",
    "\\bRrna\\b" = "rRNA", "\\bTrna\\b" = "tRNA", "\\bSnrna\\b" = "snRNA",
    "\\bEcm\\b" = "ECM", "\\bUch\\b" = "UCH", "\\bHmox(\\d)\\b" = "HMOX\\1",
    "\\bPcp Ce\\b" = "PCP/CE", "\\bPd L1\\b" = "PD-L1",
    "\\bCd(\\d+)\\b" = "CD\\1", "\\bOxphos\\b" = "OXPHOS",
    "\\bComplex ([IiVv]+)\\b" = "Complex \\U\\1",
    "Trna " = "tRNA "
  )
  for (pat in names(reps)) x <- gsub(pat, reps[[pat]], x, perl = TRUE)
  x
}

# Display names for terms: a shipped style, the user's own table or vector over
# the short style, or the user's function for every term.
display_labels <- function(terms, labels, width, call = rlang::caller_env()) {
  wrap <- function(x) {
    x <- gsub("\\n", "\n", x, fixed = TRUE)
    ifelse(is.na(x) | grepl("\n", x, fixed = TRUE), x, stringr::str_wrap(x, width))
  }
  if (is.function(labels)) {
    out <- labels(terms)
    if (!is.character(out) || length(out) != length(terms)) {
      ev_abort("A {.arg labels} function must return one character label per term.",
        class = "enrichVolcano_param_error",
        call = call
      )
    }
    return(wrap(out))
  }
  style <- if (is.character(labels) && is.null(names(labels))) labels else "short"
  out <- clean_label(terms, width = width, style = style)
  if (is.data.frame(labels)) labels <- stats::setNames(labels$label, labels$term)
  own <- if (is.null(names(labels))) rep(NA_character_, length(terms)) else unname(labels[terms])
  hit <- !is.na(own)
  out[hit] <- wrap(own[hit])
  out
}

check_labels <- function(labels, call = rlang::caller_env()) {
  ok <- is.null(labels) || is.function(labels) ||
    (is.character(labels) && is.null(names(labels)) && length(labels) == 1 && labels %in% c("short", "clean")) ||
    (is.character(labels) && !is.null(names(labels)) && all(nzchar(names(labels)))) ||
    (is.data.frame(labels) && all(c("term", "label") %in% names(labels)))
  if (!ok) {
    ev_abort(
      c(
        "{.arg labels} must be {.val short}, {.val clean}, a character vector named by term,",
        " " = "a data frame with {.field term} and {.field label} columns, or a function."
      ),
      class = "enrichVolcano_param_error",
      call = call
    )
  }
}
