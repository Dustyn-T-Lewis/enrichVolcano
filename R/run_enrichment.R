#' Run gene-set enrichment on a study
#'
#' Tests each contrast of a study against gene-set collections and returns one
#' enrichment object per test, the same object [as_enrichment()] builds.
#'
#' @section fgsea:
#' Proteins are ranked by the study's `rank` column (see [as_da()]). Where
#' several proteins share a gene symbol, the most abundant one represents the
#' gene (the table's average abundance, else the matrix row mean); without any
#' abundance, the first accession alphabetically. The choice never looks at
#' the results. Each collection is tested and corrected separately. fgsea
#' permutes, so call [set.seed()] first for reproducible p-values. Each
#' contrast and collection draws its own seed from it, so adding or removing a
#' collection leaves the others' results unchanged.
#'
#' @section camera and fry:
#' Both refit limma on the study's matrix, which must have no missing values
#' (use an imputed or limpa-quantified matrix), reduced to one protein per gene
#' by the same rule. The design is `~ 0 + group`, plus any `covariates`, plus
#' `subject` when `subject_effect = "fixed"`; contrasts come from the
#' `contrasts` sheet. With `subject_effect = "block"` and a `subject` column,
#' samples from one subject are treated as correlated
#' (`limma::duplicateCorrelation()`). fry uses that blocking directly. camera
#' cannot block, so for a blocked design the package runs
#' `limma::cameraPR()` on the moderated t of the blocked fit instead, and the
#' result records `cameraPR` as its test. Precision weights are used when the
#' study has them. camera assumes genes within a set correlate at
#' `inter_gene_cor` (limma's default, 0.01); `NA` estimates it from the data,
#' which can change results substantially and needs an unblocked design.
#'
#' fry is self-contained: it asks whether a set's proteins change at all, not
#' whether they change more than the rest. Where many proteins change it flags
#' most sets (Goeman and Buhlmann 2007; Geistlinger et al. 2021), so
#' `run_enrichment()` reports each contrast's share of proteins at FDR < 0.05
#' when fry runs.
#'
#' @section Trait contrasts:
#' A contrast with a `trait` (see [read_study()]) asks how abundance tracks a
#' numeric sample column instead of how group means differ. The design becomes
#' `~ 0 + group + group:trait`, with the trait centred, and the contrast's
#' arithmetic is applied to the per-group slopes: `Post - Pre` with a trait is
#' the Post slope minus the Pre slope. Each trait is fitted in its own model,
#' so group contrasts are unaffected. Samples without a trait value are left
#' out of that trait's contrasts. camera and ROAST, which fry approximates,
#' test any contrast of a linear model (Wu and Smyth 2012; Wu et al. 2010).
#' fgsea ranks on the trait contrast's rows of the DA table, as for any other
#' contrast. With few subjects one or two can set a slope, so plot the trait
#' against the proteins of interest before reading a trait result.
#'
#' @param study Output of [read_study()], or of [as_da()] for fgsea alone.
#' @param gene_sets Output of [load_gene_sets()], a named list of collections
#'   of gene-symbol vectors, or one named list of sets.
#' @param tests Any of `"fgsea"`, `"camera"`, `"fry"`. A study without a
#'   matrix runs fgsea only.
#' @param subject_effect `"block"` or `"fixed"`: how a `subject` column enters
#'   the camera and fry model.
#' @param covariates Sample columns added to the camera and fry design.
#' @param inter_gene_cor camera's inter-gene correlation: a number, or `NA` to
#'   estimate it (unblocked designs only).
#' @param min_size,max_size Test sets with at least `min_size` and at most
#'   `max_size` genes present in the data.
#' @return A named list with one enrichment object per test. Its metadata
#'   records the ranking statistic and the gene-set versions.
#' @references
#' Geistlinger L, Csaba G, Santarelli M, et al. (2021). Toward a gold standard
#' for benchmarking gene set enrichment analysis. Briefings in Bioinformatics
#' 22(1):545-556. \doi{10.1093/bib/bbz158}
#'
#' Goeman JJ, Buhlmann P (2007). Analyzing gene expression data in terms of
#' gene sets: methodological issues. Bioinformatics 23(8):980-987.
#' \doi{10.1093/bioinformatics/btm051}
#'
#' Subramanian A, Tamayo P, Mootha VK, et al. (2005). Gene set enrichment
#' analysis: a knowledge-based approach for interpreting genome-wide expression
#' profiles. PNAS 102(43):15545-15550. \doi{10.1073/pnas.0506580102}
#'
#' Korotkevich G, Sukhov V, Sergushichev A (2019). Fast gene set enrichment
#' analysis. bioRxiv. \doi{10.1101/060012}
#'
#' Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting for
#' inter-gene correlation. Nucleic Acids Research 40(17):e133.
#' \doi{10.1093/nar/gks461}
#'
#' Wu D, Lim E, Vaillant F, et al. (2010). ROAST: rotation gene set tests for
#' complex microarray experiments. Bioinformatics 26(17):2176-2182.
#' \doi{10.1093/bioinformatics/btq401}
#'
#' Smyth GK, Michaud J, Scott HS (2005). Use of within-array replicate spots
#' for assessing differential expression in microarray experiments.
#' Bioinformatics 21(9):2067-2075. \doi{10.1093/bioinformatics/bti270}
#'
#' Ritchie ME, Phipson B, Wu D, et al. (2015). limma powers differential
#' expression analyses for RNA-sequencing and microarray studies. Nucleic
#' Acids Research 43(7):e47. \doi{10.1093/nar/gkv007}
#' @family enrichment
#' @export
#' @examplesIf rlang::is_installed(c("fgsea", "org.Hs.eg.db"))
#' \donttest{
#' yvo <- read_example("yvo")
#' sets <- load_gene_sets("GO Slim")
#' set.seed(1)
#' res <- run_enrichment(yvo, sets, tests = "fgsea")
#' res$fgsea
#' }
run_enrichment <- function(study, gene_sets, tests = c("fgsea", "camera", "fry"),
                           subject_effect = c("block", "fixed"), covariates = NULL,
                           inter_gene_cor = 0.01, min_size = 15, max_size = 500) {
  study <- as_study(study)
  tests_given <- !missing(tests)
  tests <- rlang::arg_match(tests, c("fgsea", "camera", "fry"), multiple = TRUE)
  subject_effect <- rlang::arg_match(subject_effect)
  collections <- as_collections(gene_sets)
  limma_tests <- intersect(c("camera", "fry"), tests)
  if (is.null(study$matrix) && length(limma_tests) > 0) {
    if (tests_given) {
      ev_abort(
        "camera and fry need a matrix, samples and contrasts; see {.fn read_study}.",
        class = "enrichVolcano_input_error"
      )
    }
    ev_inform("This study has no matrix, so only fgsea runs.", class = "enrichVolcano_fgsea_only")
    limma_tests <- character(0)
  }
  out <- list()
  if ("fgsea" %in% tests) out$fgsea <- run_fgsea(study, collections, min_size, max_size)
  if (length(limma_tests) > 0) {
    models <- limma_models(study, subject_effect, covariates)
    if ("camera" %in% limma_tests && is.na(inter_gene_cor) && !is.null(models[[1]]$block)) {
      ev_abort(
        c(
          "A blocked design runs camera as {.fn limma::cameraPR}, which cannot estimate {.arg inter_gene_cor}.",
          i = "Give a number, or use {.code subject_effect = \"fixed\"}."
        ),
        class = "enrichVolcano_param_error"
      )
    }
    if ("fry" %in% limma_tests) inform_da_share(study$da)
    for (test in limma_tests) {
      out[[test]] <- run_limma_test(test, models, collections, inter_gene_cor, min_size, max_size)
    }
  }
  out
}

inform_da_share <- function(da) {
  share <- vapply(split(da$padj, factor(da$contrast, unique(da$contrast))), function(q) {
    mean(q < 0.05, na.rm = TRUE)
  }, numeric(1))
  share <- share[!is.na(share)]
  if (length(share) == 0) {
    return(invisible())
  }
  listed <- paste0(names(share), " ", round(100 * share), "%")
  ev_inform(
    c(
      "Proteins at FDR < 0.05: {listed}.",
      i = "fry flags most sets where that share is high."
    ),
    class = "enrichVolcano_da_share"
  )
}

as_study <- function(x, call = rlang::caller_env()) {
  if (inherits(x, "enrichVolcano_study")) {
    return(x)
  }
  if (inherits(x, "enrichVolcano_da")) {
    return(structure(list(da = x), class = c("enrichVolcano_study", "list")))
  }
  ev_abort(
    "{.arg study} must come from {.fn read_study} or {.fn as_da}, not {.cls {class(x)[1]}}.",
    class = "enrichVolcano_input_error",
    call = call
  )
}

as_collections <- function(gene_sets, call = rlang::caller_env()) {
  is_set_list <- function(x) {
    is.list(x) && length(x) > 0 && !is.null(names(x)) && all(vapply(x, is.character, logical(1)))
  }
  if (is_set_list(gene_sets)) {
    return(structure(list(`gene sets` = gene_sets), versions = attr(gene_sets, "versions")))
  }
  if (is.list(gene_sets) && !is.null(names(gene_sets)) && all(vapply(gene_sets, is_set_list, logical(1)))) {
    return(gene_sets)
  }
  ev_abort(
    "{.arg gene_sets} must be a named list of gene-symbol vectors, or a named list of such collections.",
    class = "enrichVolcano_input_error",
    call = call
  )
}

run_fgsea <- function(study, collections, min_size, max_size, call = rlang::caller_env()) {
  rlang::check_installed("fgsea", reason = "to run fgsea.")
  da <- fill_abundance(study$da, study$matrix)
  da <- da[!is.na(da$gene) & !is.na(da$rank), , drop = FALSE]
  ties <- 0
  base <- sample.int(1e6, 1)
  per_contrast <- lapply(split(da, factor(da$contrast, unique(da$contrast))), function(d) {
    d <- one_per_gene(d)
    ranks <- stats::setNames(d$rank, d$gene)
    tied <- duplicated(ranks) | duplicated(ranks, fromLast = TRUE)
    if (sum(tied) > ties) ties <<- sum(tied)
    do.call(rbind, lapply(names(collections), function(db) {
      set.seed(fgsea_seed(base, d$contrast[1], db))
      res <- withCallingHandlers(
        as.data.frame(fgsea::fgsea(collections[[db]], ranks, minSize = min_size, maxSize = max_size)),
        warning = function(w) {
          if (grepl("ties in the preranked stats", conditionMessage(w))) invokeRestart("muffleWarning")
        }
      )
      res$database <- rep(db, nrow(res))
      res
    }))
  })
  if (sum(vapply(per_contrast, nrow, integer(1))) == 0) {
    ev_abort(
      "There is no gene set with {min_size} to {max_size} genes present in the data.",
      class = "enrichVolcano_input_error",
      call = call
    )
  }
  if (ties > 0) {
    ev_inform(
      "Up to {ties} of {length(unique(da$gene))} ranked genes tie; fgsea orders tied genes arbitrarily.",
      class = "enrichVolcano_rank_ties"
    )
  }
  x <- suppressMessages(as_enrichment(per_contrast, enrichment_test = "fgsea"))
  x@metadata$ranking <- unique(da$rank_stat)
  x@metadata$gene_sets <- attr(collections, "versions")
  x
}

# fgsea permutes. Seeding each contrast and collection from one draw of the
# caller's seed keeps a collection's result independent of the others run.
fgsea_seed <- function(base, contrast, db) {
  code <- utf8ToInt(paste(contrast, db, sep = "\r"))
  (base + sum(code * seq_along(code))) %% .Machine$integer.max
}

one_per_gene <- function(d) {
  d <- d[order(d$gene, -d$abundance, d$protein, na.last = TRUE), , drop = FALSE]
  d[!duplicated(d$gene), , drop = FALSE]
}

fill_abundance <- function(da, matrix) {
  if (is.null(matrix)) {
    return(da)
  }
  means <- rowMeans(matrix, na.rm = TRUE)
  missing <- is.na(da$abundance) & da$protein %in% names(means)
  da$abundance[missing] <- means[da$protein[missing]]
  da
}

limma_models <- function(study, subject_effect, covariates, call = rlang::caller_env()) {
  rlang::check_installed("limma", reason = "to run camera and fry.")
  n_missing <- sum(is.na(study$matrix))
  if (n_missing > 0) {
    ev_abort(
      c(
        "The matrix has {n_missing} missing value{?s}.",
        i = "camera and fry need a complete matrix: use an imputed or limpa-quantified one."
      ),
      class = "enrichVolcano_data_error",
      call = call
    )
  }
  genes <- fill_abundance(study$da, study$matrix)
  genes <- genes[!duplicated(genes$protein) & !is.na(genes$gene) & genes$protein %in% rownames(study$matrix), ]
  genes <- one_per_gene(genes)
  m <- study$matrix[genes$protein, , drop = FALSE]
  rownames(m) <- genes$gene
  w <- study$weights
  if (!is.null(w)) {
    w <- w[genes$protein, , drop = FALSE]
    rownames(w) <- genes$gene
  }
  if (subject_effect == "block" && is.null(study$samples$subject)) {
    ev_inform("No {.field subject} column, so samples are treated as independent.",
      class = "enrichVolcano_no_blocking"
    )
  }
  trait <- study$contrasts$trait %||% rep(NA_character_, nrow(study$contrasts))
  models <- lapply(unique(trait), function(one) {
    limma_model(m, w, study$samples, study$contrasts[trait %in% one, , drop = FALSE], one, subject_effect, covariates,
      call = call
    )
  })
  structure(models, contrasts = study$contrasts$name)
}

# One fitted design: the group contrasts, or the contrasts on one trait.
limma_model <- function(m, w, samples, contrasts, trait, subject_effect, covariates, call = rlang::caller_env()) {
  if (!is.na(trait)) {
    keep <- !is.na(samples[[trait]])
    if (!all(keep)) {
      ev_inform(
        "{sum(!keep)} sample{?s} without {.field {trait}} left out of {.val {contrasts$name}}.",
        class = "enrichVolcano_trait_dropped"
      )
    }
    samples <- samples[keep, , drop = FALSE]
    m <- m[, keep, drop = FALSE]
    w <- w[, keep, drop = FALSE]
    used <- unique(unlist(lapply(contrasts$expression, function(e) all.vars(str2lang(e)))))
    empty <- setdiff(used, samples$group)
    if (length(empty) > 0) {
      ev_abort(
        "No sample with {.field {trait}} in {.val {empty}}, which {.val {contrasts$name}} needs.",
        class = "enrichVolcano_data_error",
        call = call
      )
    }
  }
  design <- design_matrix(samples, subject_effect, covariates, trait, call = call)
  cm <- contrast_matrix(contrasts, design, samples$group, trait)

  model <- list(m = m, w = w, design = design, cm = cm, block = NULL, correlation = NULL)
  if (subject_effect == "block" && !is.null(samples$subject)) {
    model$block <- samples$subject
    dupcor <- limma::duplicateCorrelation(m, design, block = model$block, weights = w)
    model$correlation <- dupcor$consensus.correlation
    fit <- limma::lmFit(m, design, block = model$block, correlation = model$correlation, weights = w)
    model$t <- limma::eBayes(limma::contrasts.fit(fit, cm))$t
  }
  model
}

design_matrix <- function(samples, subject_effect, covariates, trait = NA_character_, call = rlang::caller_env()) {
  require_columns(samples, covariates, "samples", call = call)
  if (subject_effect == "fixed") require_columns(samples, "subject", "samples", call = call)
  group <- factor(samples$group)
  data <- data.frame(group = group, samples[covariates], check.names = FALSE)
  terms <- c("0", "group", covariates)
  if (subject_effect == "fixed") {
    data$subject <- factor(samples$subject)
    terms <- c(terms, "subject")
  }
  if (!is.na(trait)) {
    data$.trait <- samples[[trait]] - mean(samples[[trait]])
    terms <- c(terms, "group:.trait")
  }
  design <- stats::model.matrix(stats::reformulate(terms), data)
  colnames(design)[seq_len(nlevels(group))] <- levels(group)
  if (!is.na(trait) && qr(design)$rank < ncol(design)) {
    ev_abort(
      c(
        "The per-group slopes on {.field {trait}} cannot be estimated with this design.",
        i = "A trait that is constant within a subject needs {.code subject_effect = \"block\"}.",
        i = "Each group also needs at least two different trait values."
      ),
      class = "enrichVolcano_data_error",
      call = call
    )
  }
  design
}

# Contrast expressions are arithmetic on group names. Without a trait they
# weight the group means; with one, the same weights go on the group slopes.
contrast_matrix <- function(contrasts, design, group, trait) {
  if (is.na(trait)) {
    cm <- limma::makeContrasts(contrasts = contrasts$expression, levels = design)
    colnames(cm) <- contrasts$name
    return(cm)
  }
  slopes <- limma::makeContrasts(contrasts = contrasts$expression, levels = levels(factor(group)))
  cm <- matrix(0, ncol(design), nrow(contrasts), dimnames = list(colnames(design), contrasts$name))
  cm[grep(":.trait", colnames(design), fixed = TRUE), ] <- slopes
  cm
}

run_limma_test <- function(test, models, collections, inter_gene_cor, min_size, max_size, call = rlang::caller_env()) {
  blocked_camera <- test == "camera" && !is.null(models[[1]]$block)
  one_contrast <- function(model, contrast) {
    do.call(rbind, lapply(names(collections), function(db) {
      index <- limma::ids2indices(collections[[db]], rownames(model$m))
      index <- index[lengths(index) >= min_size & lengths(index) <= max_size]
      if (length(index) == 0) {
        return(NULL)
      }
      res <- if (test == "fry") {
        limma::fry(model$m, index, model$design, model$cm[, contrast],
          block = model$block, correlation = model$correlation, weights = model$w, sort = "none"
        )
      } else if (blocked_camera) {
        limma::cameraPR(model$t[, contrast], index, inter.gene.cor = inter_gene_cor, sort = FALSE)
      } else {
        limma::camera(model$m, index, model$design, model$cm[, contrast],
          weights = model$w, inter.gene.cor = inter_gene_cor, sort = FALSE
        )
      }
      res$term <- rownames(res)
      res$database <- db
      rownames(res) <- NULL
      res
    }))
  }
  per_contrast <- list()
  for (model in models) {
    for (contrast in colnames(model$cm)) per_contrast[contrast] <- list(one_contrast(model, contrast))
  }
  per_contrast <- per_contrast[attr(models, "contrasts")]
  if (all(vapply(per_contrast, is.null, logical(1)))) {
    ev_abort(
      "There is no gene set with {min_size} to {max_size} genes present in the data.",
      class = "enrichVolcano_input_error",
      call = call
    )
  }
  name <- if (blocked_camera) "cameraPR" else test
  x <- as_enrichment(per_contrast, enrichment_test = name)
  x@metadata$gene_sets <- attr(collections, "versions")
  if (test == "camera") x@metadata$inter_gene_cor <- inter_gene_cor
  x@metadata$design <- list(
    columns = colnames(models[[1]]$design), blocked = !is.null(models[[1]]$block),
    correlation = models[[1]]$correlation, weighted = !is.null(models[[1]]$w)
  )
  x
}
