# Integration of the second correction round of the broad audit of 59f8bb0 (verification of 2026-11-17, ids g): the
# changes the main session made itself between the correctors' files. Every block fails on verif/tree_work
# (fix2/run_test_tree.R pre) and passes on the working copy. The blocks that read the sources of R/ skip on an
# installed package (gH-03).
skip_on_cran()

.i2_root <- function() getNamespaceInfo(asNamespace("metaConvert"), "path")
# the text of every roxygen @param block named `arg` in R/, one string per block
.i2_param_blocks <- function(arg) {
  d <- file.path(.i2_root(), "R")
  f <- if (dir.exists(d)) list.files(d, pattern = "[.]R$", full.names = TRUE) else character(0)
  if (!length(f)) skip("no R sources in an installed package")
  out <- character(0)
  for (p in f) {
    x <- readLines(p, warn = FALSE)
    for (s in grep(paste0("^#' @param ", arg, "\\b"), x)) {
      e <- s + 1L
      # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zC-29): a @param can have
      # several paragraphs, so the block runs to the next tag, as roxygen reads it
      while (e <= length(x) && grepl("^#'", x[e]) && !grepl("^#'\\s*@", x[e])) e <- e + 1L
      out <- c(out, paste(trimws(sub("^#'", "", x[s:(e - 1L)])), collapse = " "))
    }
  }
  out
}

test_that("gF-04: the shared text of smd_var ties its figures to the SD that standardizes the difference", {
  b <- .i2_param_blocks("smd_var")
  shared <- b[grepl("Formula of the sampling variance of a standardized mean difference", b, fixed = TRUE)]
  expect_gte(length(shared), 63L)
  expect_false(any(grepl("by about 10% with 10 participants", shared, fixed = TRUE)))
  expect_true(all(grepl("when the SD that standardizes the difference comes from 10 participants", shared, fixed = TRUE)))
  expect_true(all(grepl("not that of the correlations", shared, fixed = TRUE)))
  # the pages that carry smd_denom say that the option does nothing under glass_robust
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zC-27, zC-28): the sentence moved
  # from smd_var to the "glass_robust" item of smd_denom
  den <- .i2_param_blocks("smd_denom")
  den <- den[grepl("glass_robust", den, fixed = TRUE)]
  expect_gte(length(den), 4L)
  expect_true(all(grepl("`smd_var` has no effect then", den, fixed = TRUE)))
  # what the text says, on the routes the old figures were false for (unequal groups, Glass's delta, two-group
  # pre/post): the ratio of the two SEs of d follows the size of the SD that standardizes the difference
  ratio <- function(f) f("hedges_olkin")$d_se / f("borenstein")$d_se
  glass <- function(nc) function(sv) es_from_means_sd(12, 3, 10, 2.2, n_exp = 38, n_nexp = nc, smd_denom = "glass",
                                                      smd_var = sv)
  expect_gt(ratio(glass(10)) - 1, 0.05)   # a control group of 10 participants: about 10%
  expect_lt(ratio(glass(50)) - 1, 0.02)   # of 50: less than 2%
  # under glass_robust the option has no effect
  rob <- function(sv) es_from_means_sd(12, 3, 10, 2.2, n_exp = 38, n_nexp = 20, smd_denom = "glass_robust",
                                       smd_var = sv)
  expect_equal(ratio(rob), 1, tolerance = 1e-12)
  # two groups of 50 on a pre/post route standardized per group (morris_dz): less than 2%
  pp <- function(sv) es_from_mean_change_sd(mean_change_exp = 4, mean_change_sd_exp = 5, mean_change_nexp = 1,
                                            mean_change_sd_nexp = 4.5, n_exp = 50, n_nexp = 50,
                                            pre_post_to_smd = "morris_dz", smd_var = sv)
  expect_lt(ratio(pp) - 1, 0.02)
})

test_that("gD-06 (integration): a 2x2 table with an empty cell, entered three ways, carries one note", {
  # the cells, the cases beside the group sizes and the proportions of one table (as df.haza rows 51 and 75): the
  # record of the rows without an estimate has a line per route, and the flags one note per row. The table of the fiche
  # gD-06, 0/107 against 84/101: no estimate under r (its tetrachoric variance cannot be estimated) nor under z
  d <- data.frame(study_id = "t", n_cases_exp = 0, n_controls_exp = 107, n_cases_nexp = 84, n_controls_nexp = 101,
                  n_exp = 107, n_nexp = 185, prop_cases_exp = 0, prop_cases_nexp = 84 / 185)
  for (m in c("r", "z")) {
    res <- suppressWarnings(suppressMessages(convert_df(d, measure = m, verbose = FALSE)))
    s <- suppressWarnings(suppressMessages(summary(res, flags = TRUE, guidance = TRUE)))
    expect_true(is.na(s$es_crude))
    f <- strsplit(s$flags_crude, "; ", fixed = TRUE)[[1]]
    expect_identical(sum(grepl("2x2 table with an empty cell", f, fixed = TRUE)), 1L, info = m)
    expect_gte(sum(attr(res, "no_estimate")$cause == "empty_cell_tetrachoric"), 2L)
  }
})

test_that("gE-03: the default of reliability_type is one value, so the usage line runs as printed", {
  expect_identical(formals(es_from_sd_reliability)$reliability_type, "icc")
  a <- es_from_sd_reliability(scale_sd = 10, reliability = 0.8, n_sample = 100, k = 2)
  b <- es_from_sd_reliability(scale_sd = 10, reliability = 0.8, n_sample = 100, k = 2, reliability_type = "icc")
  expect_equal(a$sem, b$sem, tolerance = 1e-12)
  expect_equal(a$sem_natural, 10 * sqrt(0.2), tolerance = 1e-12)
  # the refusal of decision gE-03 = A stays: a vector is not read as its first value
  expect_error(es_from_sd_reliability(scale_sd = 10, reliability = 0.8, n_sample = 100, k = 2,
                                      reliability_type = c("icc", "alpha", "omega")), "reliability_type")
})
