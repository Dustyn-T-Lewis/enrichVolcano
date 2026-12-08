toy_dir <- function() test_path("fixtures", "toy_study")

# A temporary copy of the toy study with one sheet edited.
edited_study <- function(sheet = NULL, edit = identity, drop = character(0), env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  file.copy(list.files(toy_dir(), full.names = TRUE), dir)
  unlink(file.path(dir, paste0(drop, ".csv")))
  if (!is.null(sheet)) {
    path <- file.path(dir, paste0(sheet, ".csv"))
    utils::write.csv(edit(utils::read.csv(path, check.names = FALSE)), path, row.names = FALSE)
  }
  dir
}

quietly <- function(expr) suppressMessages(expr)

test_that("a CSV study reads into validated parts", {
  s <- quietly(read_study(toy_dir()))
  expect_s3_class(s, "enrichVolcano_study")
  expect_s3_class(s$da, "enrichVolcano_da")
  expect_true(is.matrix(s$matrix) && is.numeric(s$matrix))
  expect_identical(dim(s$matrix), c(20L, 8L))
  expect_identical(colnames(s$matrix), s$samples$sample)
  expect_identical(dim(s$weights), dim(s$matrix))
  expect_identical(s$contrasts$name, "Training")
})

test_that("the Excel workbook reads the same as the CSV folder", {
  skip_if_not_installed("readxl")
  a <- quietly(read_study(toy_dir()))
  b <- quietly(read_study(test_path("fixtures", "toy_study.xlsx")))
  expect_equal(b$matrix, a$matrix)
  expect_equal(b$da, a$da)
  expect_equal(as.data.frame(b$samples), a$samples)
})

test_that("gzipped CSVs are read", {
  dir <- edited_study()
  for (f in list.files(dir, full.names = TRUE)) {
    writeLines(readLines(f), gz <- gzfile(paste0(f, ".gz"), "w"))
    close(gz)
    unlink(f)
  }
  expect_identical(dim(quietly(read_study(dir))$matrix), c(20L, 8L))
})

test_that("da_results alone is a study for fgsea and figures", {
  s <- quietly(read_study(edited_study(drop = c("matrix", "samples", "contrasts", "weights"))))
  expect_null(s$matrix)
  expect_identical(nrow(s$da), 20L)
})

test_that("the protein overlap is reported", {
  expect_message(read_study(toy_dir()), "20 of 20", class = "enrichVolcano_study_overlap")
})

test_that("a partial design is refused", {
  expect_error(
    read_study(edited_study(drop = "contrasts")),
    "contrasts",
    class = "enrichVolcano_input_error"
  )
  expect_error(
    read_study(edited_study(drop = c("matrix", "samples", "contrasts"))),
    "weights",
    class = "enrichVolcano_input_error"
  )
})

test_that("matrix columns and samples must name the same samples", {
  dir <- edited_study("samples", function(d) {
    d$sample[1] <- "S99"
    d
  })
  expect_error(read_study(dir), "S99", class = "enrichVolcano_input_error")
})

test_that("group names must be usable in contrast arithmetic", {
  dir <- edited_study("samples", function(d) {
    d$group[d$group == "Post"] <- "Post-train"
    d
  })
  expect_error(quietly(read_study(dir)), "Post-train", class = "enrichVolcano_input_error")
})

test_that("contrasts may only use existing groups", {
  dir <- edited_study("contrasts", function(d) {
    d$expression <- "Post - Baseline"
    d
  })
  expect_error(quietly(read_study(dir)), "Baseline", class = "enrichVolcano_input_error")
})

test_that("DA contrasts must match the contrasts sheet", {
  dir <- edited_study("da_results", function(d) {
    d$contrast <- "Train"
    d
  })
  expect_error(quietly(read_study(dir)), "Train", class = "enrichVolcano_input_error")
})

test_that("weights must match the matrix", {
  dir <- edited_study("weights", function(d) d[-1, ])
  expect_error(quietly(read_study(dir)), "weights", class = "enrichVolcano_input_error")
})

test_that("a matrix with duplicate or non-numeric rows is refused", {
  dup <- edited_study("matrix", function(d) rbind(d, d[1, ]))
  expect_error(quietly(read_study(dup)), "duplicate", class = "enrichVolcano_data_error")
  text <- edited_study("matrix", function(d) {
    d$S01 <- "high"
    d
  })
  expect_error(quietly(read_study(text)), "numeric", class = "enrichVolcano_data_error")
})

test_that("required columns and files are named when missing", {
  expect_error(
    quietly(read_study(edited_study("samples", function(d) d[c("sample", "subject")]))),
    "group",
    class = "enrichVolcano_column_error"
  )
  expect_error(
    quietly(read_study(edited_study("contrasts", function(d) d["name"]))),
    "expression",
    class = "enrichVolcano_column_error"
  )
  expect_error(read_study(edited_study(drop = "da_results")), "da_results", class = "enrichVolcano_input_error")
  expect_error(read_study(file.path(tempdir(), "no_such_study")), class = "enrichVolcano_input_error")
})

test_that("read_example() lists the two shipped studies", {
  idx <- read_example()
  expect_identical(idx$name, c("yvo", "mito"))
  expect_true(all(c("species", "description") %in% names(idx)))
})

test_that("the YvO study ships its limpa matrix, weights and design", {
  skip_if_not_installed("org.Hs.eg.db")
  s <- quietly(read_example("yvo"))
  expect_identical(dim(s$matrix), c(2106L, 62L))
  expect_identical(dim(s$weights), dim(s$matrix))
  expect_identical(length(unique(s$samples$subject)), 32L)
  expect_identical(
    s$contrasts$name,
    c("Training_Young", "Training_Old", "Aging", "Interaction", "Training_x_VL", "Training_x_fCSA")
  )
  expect_identical(s$info$species, "Homo sapiens")
})

test_that("the YvO study ships two traits, one of them with gaps, and no other participant data", {
  skip_if_not_installed("org.Hs.eg.db")
  s <- quietly(read_example("yvo"))
  expect_named(s$samples, c("sample", "group", "subject", "vl_thickness_change", "type2_fcsa_change"))
  expect_identical(s$contrasts$trait, c(rep(NA, 4), "vl_thickness_change", "type2_fcsa_change"))
  expect_false(anyNA(s$samples$vl_thickness_change))
  expect_identical(sum(is.na(s$samples$type2_fcsa_change)), 18L)
  per_subject <- tapply(s$samples$vl_thickness_change, s$samples$subject, function(x) length(unique(x)))
  expect_true(all(per_subject == 1))
  expect_identical(as.integer(table(s$da$contrast)), rep(2106L, 6))
})

test_that("the rat study is a DA table alone", {
  skip_if_not_installed("org.Rn.eg.db")
  s <- quietly(read_example("mito"))
  expect_null(s$matrix)
  expect_null(s$samples)
  expect_identical(s$info$species, "Rattus norvegicus")
  expect_false(anyDuplicated(s$da[c("contrast", "protein")]) > 0)
})

test_that("the rat study keeps its pipeline's symbols where the annotation package has none", {
  skip_if_not_installed("org.Rn.eg.db")
  d <- quietly(read_example("mito"))$da
  expect_lt(mean(is.na(unique(d[c("protein", "gene")])$gene)), 0.01)
})

test_that("an unknown example study is refused", {
  expect_error(read_example("nope"), "nope", class = "enrichVolcano_param_error")
})

test_that("numeric sample IDs select matrix columns by name, not position", {
  base <- quietly(read_study(toy_dir()))
  dir <- edited_study("samples", function(s) transform(s, sample = rev(seq_along(sample))), drop = "weights")
  m <- utils::read.csv(file.path(dir, "matrix.csv"), check.names = FALSE)
  names(m)[-1] <- rev(seq_len(ncol(m) - 1))
  utils::write.csv(m, file.path(dir, "matrix.csv"), row.names = FALSE)
  s <- quietly(read_study(dir))
  expect_identical(colnames(s$matrix), as.character(rev(seq_len(ncol(m) - 1))))
  expect_equal(unname(s$matrix), unname(base$matrix))
})

test_that("a sample listed twice is refused", {
  dir <- edited_study("samples", function(s) rbind(s, s[1, ]), drop = "weights")
  expect_error(quietly(read_study(dir)), "twice", class = "enrichVolcano_input_error")
})

trait_files <- function(trait, strength = c(1, 2, 4, 7, 1, 2, 4, 7), env = parent.frame()) {
  dir <- edited_study("samples", function(x) cbind(x, strength = strength), env = env)
  path <- file.path(dir, "contrasts.csv")
  utils::write.csv(cbind(utils::read.csv(path), trait = trait), path, row.names = FALSE)
  dir
}

test_that("a contrast may name a numeric sample column as its trait", {
  s <- quietly(read_study(trait_files("strength")))
  expect_identical(s$contrasts$trait, "strength")
  expect_equal(s$samples$strength, c(1, 2, 4, 7, 1, 2, 4, 7))
})

test_that("a blank trait is a group contrast", {
  expect_identical(quietly(read_study(trait_files("")))$contrasts$trait, NA_character_)
  expect_identical(quietly(read_study(trait_files(NA)))$contrasts$trait, NA_character_)
})

test_that("a trait must be a numeric column of the sample sheet", {
  expect_error(read_study(trait_files("grip")), "grip", class = "enrichVolcano_input_error")
  expect_error(
    read_study(trait_files("strength", strength = rep(c("low", "high"), 4))),
    "strength",
    class = "enrichVolcano_data_error"
  )
})
