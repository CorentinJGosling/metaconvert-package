# Fourth correction round of the broad audit of 59f8bb0 (fix4, corrector N3): the empty cell of the
# 2x2 table a phi or chi-square route rebuilds (eF-05, the writing of interface I-G1).
#
# es_from_phi(), es_from_chisq() and es_from_chisq_pval() rebuild the 2x2 table of their statistic
# from its margins, and es_from_2x2() adds 0.5 to every cell of a table with a cell of 0. summary()'s
# checks could not see whether that table had an empty cell, so they granted the correction gap of
# B5, the threshold of 3 of E10 and the skip of F4 to every phi or chi-square row, full tables
# included (eF-05, eF-06). The three routes now record it, attr(, "table_empty_cell"): TRUE or FALSE
# for the table they rebuilt, NA where they rebuilt none (no statistic, the phi read as a Pearson r
# for want of margins, refused margins, a statistic the margins cannot attain). convert_df() copies
# it onto the rows of the data, attr(<metaConvert>, "table_empty_cell"), a data frame with the
# columns phi, chisq and chisq_pval. On the tree before this round the attribute does not exist, so
# every block fails there.
#
# Values: the tables are 30/90 against 11/69 (full) and 0/121 against 7/45 (empty, the table of
# eF-06), with 2/14 against 9/6 (full, the table of eF-05) and 0/20 against 10/10 (empty) for the
# Yates correction. Their statistics come from the cells (stats::chisq.test()), printed as a study
# prints them; the standard error of the log odds ratio is sqrt(sum(1/cells)), on the cells plus 0.5
# where a cell is 0.
skip_on_cran()

.n3_stat <- function(a, b, c, d, correct = FALSE) {
  m <- matrix(c(a, b, c, d), 2, byrow = TRUE)
  x2 <- unname(suppressWarnings(stats::chisq.test(m, correct = correct)$statistic))
  phi <- (a * d - b * c) / sqrt((a + b) * (c + d) * (a + c) * (b + d))
  list(phi = round(phi, 4), chisq = round(x2, 3),
       pval = signif(stats::pchisq(x2, 1, lower.tail = FALSE), 3),
       n_exp = a + b, n_nexp = c + d, n_cases = a + c, n_controls = b + d, n_sample = sum(m))
}
.n3_full <- .n3_stat(30, 90, 11, 69)
.n3_empty <- .n3_stat(0, 121, 7, 45)
.n3_se_full <- sqrt(1 / 30 + 1 / 90 + 1 / 11 + 1 / 69)
.n3_se_empty <- sqrt(1 / 0.5 + 1 / 121.5 + 1 / 7.5 + 1 / 45.5)
# the routes warn (a margin of 0) and note (the phi read as a Pearson r) on some rows below
.n3_quiet <- function(x) suppressWarnings(suppressMessages(x))

test_that("eF-05 (I-G1): es_from_phi() records the empty cell of the table it rebuilds", {
  # rows: the full table, the empty table, a phi without margins (read as a Pearson r), no phi,
  # an outcome margin of 0 (refused), a phi its margins cannot attain
  e <- .n3_quiet(es_from_phi(
    phi = c(.n3_full$phi, .n3_empty$phi, 0.25, NA, 0.2, 0.9),
    n_exp = c(120, 121, NA, 120, 120, 10), n_cases = c(41, 7, NA, 41, 0, 50),
    n_sample = c(200, 173, 100, 200, 200, 100)))
  expect_identical(attr(e, "table_empty_cell"), c(FALSE, TRUE, NA, NA, NA, NA))
  # the record is that of the table the route used: the SE of the cells, and of the corrected cells
  expect_equal(e$logor_se[1:2], c(.n3_se_full, .n3_se_empty), tolerance = 1e-10)
  # the phi read as a Pearson r rebuilt no table
  expect_equal(e$r[3], 0.25)
  expect_true(all(is.na(e$logor[3:6])))
  # the same table written by n_nexp and n_controls (the rule of the margins) gives the same record
  e2 <- .n3_quiet(es_from_phi(phi = .n3_empty$phi, n_nexp = 52, n_controls = 166,
                                     n_sample = 173))
  expect_identical(attr(e2, "table_empty_cell"), TRUE)
  # one length for a phi recycled beside vector margins
  e3 <- .n3_quiet(es_from_phi(phi = .n3_full$phi, n_exp = c(120, 120),
                                     n_cases = c(41, 41), n_sample = c(200, NA)))
  expect_identical(attr(e3, "table_empty_cell"), c(FALSE, NA))
})

test_that("eF-05 (I-G1): es_from_chisq() records the empty cell of the table it rebuilds, Yates included", {
  y_full <- .n3_stat(2, 14, 9, 6, correct = TRUE)
  y_empty <- .n3_stat(0, 20, 10, 10, correct = TRUE)
  e <- .n3_quiet(es_from_chisq(
    chisq = c(.n3_full$chisq, .n3_empty$chisq, 4, NA, y_full$chisq, y_empty$chisq),
    reverse_chisq = c(FALSE, TRUE, FALSE, FALSE, TRUE, TRUE),
    yates_chisq = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE),
    n_exp = c(120, 121, NA, 120, 16, 20), n_cases = c(41, 7, NA, 41, 11, 10),
    n_sample = c(200, 173, 100, 200, 31, 40)))
  expect_identical(attr(e, "table_empty_cell"), c(FALSE, TRUE, NA, NA, FALSE, TRUE))
  expect_equal(e$logor_se[1:2], c(.n3_se_full, .n3_se_empty), tolerance = 1e-10)
  expect_equal(e$logor_se[5:6], c(sqrt(1 / 2 + 1 / 14 + 1 / 9 + 1 / 6),
                                  sqrt(1 / 0.5 + 1 / 20.5 + 1 / 10.5 + 1 / 10.5)), tolerance = 1e-10)
  # the chi-square without margins is read as a Pearson r, phi = sqrt(chisq / n)
  expect_equal(e$r[3], sqrt(4 / 100))
})

test_that("eF-05 (I-G1): es_from_chisq_pval() keeps the record of the table its chi-square rebuilds", {
  e <- .n3_quiet(es_from_chisq_pval(
    chisq_pval = c(.n3_full$pval, .n3_empty$pval, 0.045, NA),
    reverse_chisq_pval = c(FALSE, TRUE, FALSE, FALSE),
    n_exp = c(120, 121, NA, 120), n_cases = c(41, 7, NA, 41), n_sample = c(200, 173, 100, 200)))
  expect_identical(attr(e, "table_empty_cell"), c(FALSE, TRUE, NA, NA))
  expect_identical(unique(e$info_used), "chisq_pval")
  expect_equal(e$logor_se[1:2], c(.n3_se_full, .n3_se_empty), tolerance = 1e-10)
  expect_equal(e$r[3], sqrt(stats::qchisq(0.045, 1, lower.tail = FALSE) / 100))
})

test_that("eF-05 (I-G1): convert_df() copies the record onto the rows of the data, after discard", {
  # row 1 is discarded, so the record of row k of the object is that of row k + 1 of the sheet
  d <- data.frame(
    study_id = c("gone", "chisq empty", "phi full", "pval full", "phi alone", "means"),
    chisq = c(.n3_full$chisq, .n3_empty$chisq, NA, NA, NA, NA),
    reverse_chisq = c(FALSE, TRUE, NA, NA, NA, NA),
    phi = c(NA, NA, .n3_full$phi, NA, 0.25, NA),
    chisq_pval = c(NA, NA, NA, .n3_full$pval, NA, NA),
    n_exp = c(120, 121, 120, 120, NA, 20), n_nexp = c(80, 52, 80, 80, NA, 20),
    n_cases = c(41, 7, 41, 41, NA, NA), n_controls = c(159, 166, 159, 159, NA, NA),
    n_sample = c(NA, NA, NA, NA, 100, NA),
    mean_exp = c(NA, NA, NA, NA, NA, 10), mean_sd_exp = c(NA, NA, NA, NA, NA, 2),
    mean_nexp = c(NA, NA, NA, NA, NA, 9), mean_sd_nexp = c(NA, NA, NA, NA, NA, 2),
    # ordered categories (2026-12-29): nobody improved in one group of the last row
    n_cat1_exp = c(NA, NA, 5, NA, NA, 5), n_cat2_exp = c(NA, NA, 15, NA, NA, 15),
    n_cat1_nexp = c(NA, NA, 4, NA, NA, 0), n_cat2_nexp = c(NA, NA, 16, NA, NA, 20),
    n_cat_improved = c(NA, NA, 1, NA, NA, 1),
    discard = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  want <- data.frame(phi = c(NA, FALSE, NA, NA, NA), chisq = c(TRUE, NA, NA, NA, NA),
                     chisq_pval = c(NA, NA, FALSE, NA, NA), ordinal_counts = c(NA, FALSE, NA, NA, TRUE))
  for (m in c("or", "g", "r")) {
    res <- suppressWarnings(suppressMessages(convert_df(d, measure = m, verbose = FALSE)))
    tec <- attr(res, "table_empty_cell")
    expect_s3_class(tec, "data.frame")
    expect_identical(names(tec), c("phi", "chisq", "chisq_pval", "ordinal_counts"))
    expect_identical(nrow(tec), 5L)
    expect_identical(tec, want, info = m)
    # aligned with the rows of summary(): the route each row ends with is the column it fills
    # (under or the phi read as a Pearson r gives no odds ratio, so its row ends with no route;
    # under r the routes of a rebuilt table give a tetrachoric correlation, which needs mvtnorm,
    # so the routes are not read there)
    if (m == "r") next
    s <- suppressWarnings(suppressMessages(summary(res, flags = FALSE, guidance = FALSE)))
    expect_identical(s$info_used_crude[1:4],
                     c("chisq", "phi", "chisq_pval", if (m == "or") NA_character_ else "phi"),
                     info = m)
    # the log odds ratio of the empty table through the pipeline has the SE of the corrected cells
    if (m == "or") expect_equal(s$se_crude[1:3], c(.n3_se_empty, .n3_se_full, .n3_se_full),
                                tolerance = 1e-10)
  }
})
