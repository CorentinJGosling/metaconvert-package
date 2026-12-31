## Corrections of C3 for the audit of the diff 0e78fae..0222fd2 (audit/2026-11-15-diff-audit/fix/C3):
## the sizes .check_data() derives and the input checks that set them to missing (interface I-4),
## the checks of the 2x2 margins and totals (QJ4, QJ5, QJ24), V30 (QJ12), V53, non-finite cells and
## intervals, and see_input_data(). Every block fails on tree_0222fd2 (fix/run_test_tree.R pre) and
## passes on the corrected tree. The expected values are computed by hand (the 2x2 table a phi and
## its margins give, the root of the odds ratio equation, the SE of r) or are those of the same row
## without the value at fault.

skip_on_cran()

.c3q <- function(e) suppressWarnings(suppressMessages(e))
.c3run <- function(d, measure, ...) .c3q(convert_df(d, measure = measure, verbose = FALSE, ...))
.c3sum <- function(res) {
  out <- NULL
  invisible(capture.output(out <- .c3q(summary(res))))
  out
}
.c3iv <- function(res, i = 1) paste(attr(res, "input_validation")[[i]], collapse = " | ")

test_that("jC-01: a total derived from a group size the input checks set to missing goes with it, and the message says so", {
  # the exposed group entered as two zero cells beside n_exp = 30, an odds ratio: a g at N = 60 on 0222fd2
  A <- data.frame(study_id = "a", n_cases_exp = 0, n_controls_exp = 0, n_cases_nexp = 8, n_controls_nexp = 22,
                  n_exp = 30, or = 2, logor_se = 0.3)
  rA <- .c3run(A, "g")
  expect_true(is.na(.c3sum(rA)$es_crude))
  expect_match(.c3iv(rA), paste0("[INVALID] 2x2 inconsistency: n_cases_exp + n_controls_exp != n_exp (sum=0, total=30), ",
                                 "all three set to missing, as is n_sample (derived from n_exp + n_nexp)"), fixed = TRUE)
  # a Pearson r beside cells 10 / 15 that contradict n_exp = 300: the SE of n = 330 on 0222fd2
  B <- data.frame(study_id = "b", n_cases_exp = 10, n_controls_exp = 15, n_exp = 300, n_nexp = 30, pearson_r = 0.3)
  expect_true(is.na(.c3sum(.c3run(B, "r"))$es_crude))
  # a Cohen's d, whose SE comes from the total alone
  C <- data.frame(study_id = "c", n_cases_exp = 0, n_controls_exp = 0, n_cases_nexp = 8, n_controls_nexp = 22,
                  n_exp = 30, cohen_d = 0.5)
  expect_true(is.na(.c3sum(.c3run(C, "g"))$es_crude))
  # a total the user entered stays: (1 - r^2) / sqrt(n - 1) at n = 330
  sB <- .c3sum(.c3run(transform(B, n_sample = 330), "r"))
  expect_equal(sB$es_crude, 0.3)
  expect_equal(sB$se_crude, (1 - 0.3^2) / sqrt(329), tolerance = 1e-8)
  # .check_data() says what it derived, and from what
  dz <- attr(.c3q(.check_data(A)), "derived_sizes")
  expect_identical(dz$n_sample, "arms")
  expect_identical(dz$n_nexp, "cells")
  expect_identical(dz$n_exp, "")
  # under correct_inputs = FALSE nothing is set to missing
  expect_false(grepl("as is 'n_sample'", .c3iv(.c3run(A, "g", correct_inputs = FALSE)), fixed = TRUE))
})

test_that("jB-01 (QJ24): where the margins and the two arms agree, the n_sample entered is set aside and the total of the arms used, so the phi and chi-square routes keep their estimate", {
  # the whole table phi 0.3 gives at margins 60 / 40 and 50 / 50:
  # a = 60 x 50 / 100 + 0.3 sqrt(60 x 40 x 50 x 50) / 100 = 37.35, so 37 / 23 / 13 / 27
  or_h <- 37 * 27 / (23 * 13)
  se_h <- sqrt(1 / 37 + 1 / 23 + 1 / 13 + 1 / 27)
  base <- data.frame(study_id = "s1", n_exp = 60, n_nexp = 40, n_cases = 50, n_controls = 50)
  # 55 below an arm, 45 below a margin too, 0, and 150 (the total of a three-arm trial)
  for (ns in c(55, 45, 0, 150)) for (inp in c("phi", "chisq", "chisq_pval")) {
    d <- transform(base, n_sample = ns)
    if (inp == "phi") d$phi <- 0.3
    if (inp == "chisq") d$chisq <- 0.3^2 * 100
    if (inp == "chisq_pval") d$chisq_pval <- stats::pchisq(0.3^2 * 100, 1, lower.tail = FALSE)
    r <- .c3run(d, "or")
    s <- .c3sum(r)
    expect_equal(s$es_crude, or_h, tolerance = 1e-6, info = paste(inp, ns))
    expect_equal(s$se_crude, se_h, tolerance = 1e-6, info = paste(inp, ns))
    expect_match(.c3iv(r), sprintf(paste0("[INVALID] Inconsistent input: 'n_sample' = %g, but 'n_cases' + 'n_controls' = ",
                                          "100 = 'n_exp' + 'n_nexp'. The margins and the two arms agree, so the 'n_sample' ",
                                          "entered is set aside and the total of the arms is used"), ns), fixed = TRUE)
  }
  # correct_inputs = FALSE keeps the value entered, and the route reads the table by the margin
  # rule (I-1 of the broad audit of 59f8bb0, re-pinned by K2 for hF-01: convert_df() now passes
  # n_nexp and n_controls to the phi route, and the sum of the two arms is the total of the table,
  # n_sample not read): the table above, not "no estimate"
  rf <- .c3run(transform(base, n_sample = 55, phi = 0.3), "or", correct_inputs = FALSE)
  expect_equal(.c3sum(rf)$es_crude, or_h, tolerance = 1e-6)
  expect_equal(.c3sum(rf)$se_crude, se_h, tolerance = 1e-6)
  expect_false(grepl("set aside", .c3iv(rf), fixed = TRUE))
})

test_that("jB-12 (QJ5): margins equal to the two arms keep their risk ratio beside an n_sample larger than the arms", {
  d <- data.frame(study_id = "s1", or = 2, logor_se = 0.3, n_exp = 60, n_nexp = 40, n_cases = 50, n_controls = 50,
                  n_sample = 150)
  r <- .c3run(d, "rr")
  s <- .c3sum(r)
  # the same row without the n_sample at odds with the arms and the margins
  s0 <- .c3sum(.c3run(transform(d, n_sample = NA), "rr"))
  expect_false(is.na(s0$es_crude))
  expect_equal(s$es_crude, s0$es_crude, tolerance = 1e-10)
  expect_equal(s$se_crude, s0$se_crude, tolerance = 1e-10)
  expect_match(.c3iv(r), "'n_sample' = 150, but 'n_cases' + 'n_controls' = 100 = 'n_exp' + 'n_nexp'", fixed = TRUE)
  expect_false(grepl("all three set to missing", .c3iv(r), fixed = TRUE))
  # margins that do not add up to the arms: the three values of the triple still go (Q4)
  r2 <- .c3run(transform(d, n_cases = 40), "rr")
  expect_match(.c3iv(r2), "n_cases + n_controls != n_sample (sum=90, total=150), all three set to missing", fixed = TRUE)
})

test_that("Q-C3-2 / H-C4-3: margins that disagree with the two groups, beside no n_sample, are set to missing and the groups kept, and the message and the guidance say so", {
  # margins 30 / 50 (80) beside groups 60 / 40 (100): the total 100 is the sum .check_data()
  # derived from the groups, which the user never entered
  d <- data.frame(study_id = "b", phi = 0.3, n_exp = 60, n_nexp = 40, n_cases = 30, n_controls = 50)
  r <- .c3run(d, "or")
  iv <- .c3iv(r)
  expect_match(iv, paste0("[INVALID] 2x2 inconsistency: n_cases + n_controls != n_exp + n_nexp (sum=80, total=100), ",
                          "n_cases and n_controls set to missing and the two groups kept"), fixed = TRUE)
  expect_false(grepl("all three set to missing", iv, fixed = TRUE))
  g <- NULL
  invisible(capture.output(g <- .c3q(summary(r, guidance = TRUE))$es_guidance_crude))
  expect_match(g, "Entered, but set to missing by the input checks (see the flags): 'n_cases'", fixed = TRUE)
  expect_false(grepl("'n_sample'", g, fixed = TRUE))
  # the groups are kept: an odds ratio beside such margins keeps its g at N = 60 (d of OR 2 x J(58))
  J58 <- exp(lgamma(58 / 2) - log(sqrt(58 / 2)) - lgamma(57 / 2))
  s2 <- .c3sum(.c3run(data.frame(study_id = "a", or = 2, logor_se = 0.3, n_exp = 30, n_nexp = 30, n_cases = 8,
                                 n_controls = 22), "g"))
  expect_equal(s2$es_crude, log(2) * sqrt(3) / pi * J58, tolerance = 1e-8)
  # an n_sample the user entered keeps the triple of three
  expect_match(.c3iv(.c3run(transform(d, n_sample = 100), "or")),
               "n_cases + n_controls != n_sample (sum=80, total=100), all three set to missing", fixed = TRUE)
})

test_that("jB-02 (QJ4): margins beside a negative cell are kept when they equal the two group sizes entered", {
  d <- data.frame(study_id = "s1", or = 0.5, logor_se = 0.4, n_cases_exp = -12, n_controls_exp = 20,
                  n_cases_nexp = 8, n_controls_nexp = 42, n_exp = 32, n_nexp = 50, n_cases = 20, n_controls = 62)
  r <- .c3run(d, "rr")
  # the table of margins 32 / 50 and 20 / 62 whose OR is 0.5: a (50 - 20 + a) = 0.5 (32 - a)(20 - a),
  # i.e. a^2 + 112 a - 640 = 0
  a <- (-112 + sqrt(112^2 + 4 * 640)) / 2
  expect_equal(.c3sum(r)$es_crude, (a / 32) / ((20 - a) / 50), tolerance = 1e-6)
  expect_false(grepl("'n_cases' and 'n_controls' set to missing", .c3iv(r), fixed = TRUE))
  expect_match(.c3iv(r), "[INVALID] Negative input: 'n_cases_exp' set to missing", fixed = TRUE)
  # without the two group sizes (the row of kA-08) the margins still go
  r2 <- .c3run(transform(d, n_exp = NA, n_nexp = NA), "rr")
  expect_true(is.na(.c3sum(r2)$es_crude))
  expect_match(.c3iv(r2), "[INVALID] 'n_cases' and 'n_controls' set to missing", fixed = TRUE)
  # nor beside group sizes the margins do not add up to
  expect_match(.c3iv(.c3run(transform(d, n_nexp = 51), "rr")), "[INVALID] 'n_cases' and 'n_controls' set to missing",
               fixed = TRUE)
})

test_that("jB-04: a 2x2 cell above the margin it belongs to is set to missing with that margin and the sizes derived from them", {
  d <- data.frame(study_id = "s1", or = 0.5, logor_se = 0.4, n_cases_nexp = 10, n_controls_nexp = 40,
                  n_cases = 8, n_controls = 70)
  for (m in c("rr", "g")) {
    r <- .c3run(d, m)
    expect_true(is.na(.c3sum(r)$es_crude), info = m)
    expect_match(.c3iv(r), paste0("[INVALID] Inconsistent input: 'n_cases_nexp' > 'n_cases', both set to missing, as are ",
                                  "n_nexp (derived from n_cases_nexp + n_controls_nexp) and n_sample (derived from ",
                                  "n_cases + n_controls)"), fixed = TRUE)
  }
  expect_match(.c3iv(.c3run(transform(d, n_cases_nexp = 5, n_controls_exp = 75), "rr")),
               "'n_controls_exp' > 'n_controls', both set to missing", fixed = TRUE)
  # a person-time design counts events, and the events of one arm never exceed those of both
  p <- data.frame(study_id = "p", n_cases_exp = 30, n_cases_nexp = 12, n_cases = 25, time_exp = 100, time_nexp = 120)
  expect_match(.c3iv(.c3run(p, "irr")), "'n_cases_exp' > 'n_cases', both set to missing", fixed = TRUE)
  # correct_inputs = FALSE names it and keeps the values
  expect_match(.c3iv(.c3run(d, "rr", correct_inputs = FALSE)),
               "[INVALID] Inconsistent input: 'n_cases_nexp' = 10 > 'n_cases' = 8", fixed = TRUE)
})

test_that("jB-05: no margin is drawn from a table with a negative cell, so the check of the margins names only margins the user entered", {
  d <- data.frame(study_id = "s1", or = 0.5, logor_se = 0.4, n_cases_exp = -2, n_controls_exp = 30,
                  n_cases_nexp = 10, n_controls_nexp = 40)
  cd <- .c3q(.check_data(d))
  expect_true(is.na(cd$n_controls))
  expect_true(is.na(cd$n_cases))
  expect_equal(cd$n_nexp, 50)
  expect_identical(.c3iv(.c3run(d, "or")), "[INVALID] Negative input: 'n_cases_exp' set to missing")
  # margins the user entered beside such cells are still set to missing (Q-F2-1)
  expect_match(.c3iv(.c3run(transform(d, n_cases = 8, n_controls = 70), "or")),
               "[INVALID] 'n_cases' and 'n_controls' set to missing", fixed = TRUE)
})

test_that("jC-05: a 2x2 cell or a group size that is not a finite number gives no derived size, and margins beside such a cell are set to missing", {
  cd <- .c3q(.check_data(data.frame(study_id = "a", n_cases_exp = Inf, n_controls_exp = 30, n_cases_nexp = 10,
                                    n_controls_nexp = 40)))
  for (cc in c("n_exp", "n_cases", "n_controls", "n_sample")) expect_true(is.na(cd[[cc]]), info = cc)
  expect_equal(cd$n_nexp, 50)
  expect_true(is.na(.c3q(.check_data(data.frame(study_id = "a", n_exp = Inf, n_nexp = 40)))$n_sample))
  d <- data.frame(study_id = "a", n_cases_exp = Inf, n_controls_exp = 30, n_cases_nexp = 10, n_controls_nexp = 40,
                  n_cases = 8, n_controls = 70, or = 2, logor_se = 0.3)
  r <- .c3run(d, "g")
  iv <- .c3iv(r)
  expect_true(is.na(.c3sum(r)$es_crude))
  expect_match(iv, "[INVALID] Non-finite input: 'n_cases_exp' = Inf, set to missing", fixed = TRUE)
  expect_false(grepl("Non-finite input: 'n_(exp|sample|cases)' =", iv))
  expect_match(iv, "the 2x2 cells of this row show a count that is not a finite number ('n_cases_exp' = Inf)", fixed = TRUE)
})

test_that("jC-09: under correct_inputs = FALSE an infinite estimate or interval bound no longer stops convert_df()", {
  d <- data.frame(study_id = c("a", "b"), md = c(2, 1.5), md_ci_lo = c(0.8, 0.2), md_ci_up = c(Inf, 2.8),
                  n_exp = 40, n_nexp = 60)
  r <- .c3run(d, "g", correct_inputs = FALSE)
  expect_s3_class(r, "metaConvert")
  expect_match(.c3iv(r, 1), "[INVALID] Non-finite input: 'md_ci_up' = Inf", fixed = TRUE)
  # the other row keeps the estimate it has alone
  expect_equal(.c3sum(r)$es_crude[2], .c3sum(.c3run(d[2, ], "g", correct_inputs = FALSE))$es_crude)
  # every interval of the package: its estimate, its lower and its upper bound in turn infinite,
  # one row per interval, beside a valid row
  tr <- .ci_triplets()
  for (cell in c("val", "lo", "up")) {
    x <- data.frame(study_id = c(paste0("t", seq_along(tr)), "ok"), n_exp = 40, n_nexp = 60, n_sample = 100,
                    md = c(rep(NA, length(tr)), 2), md_se = c(rep(NA, length(tr)), 0.5))
    for (k in seq_along(tr)) {
      t <- tr[[k]]
      for (cc in c(t$val, t$lo, t$up)) if (!cc %in% names(x)) x[[cc]] <- NA_real_
      x[[t$val]][k] <- 0.5; x[[t$lo]][k] <- 0.3; x[[t$up]][k] <- 0.7
      if (grepl("^user_", t$val)) {
        mc <- sub("user_es_", "user_es_original_measure_", t$val)
        if (!mc %in% names(x)) x[[mc]] <- NA_character_
        x[[mc]][k] <- "d"
      }
      x[[t[[cell]]]][k] <- if (cell == "lo") -Inf else Inf
    }
    rr <- tryCatch(.c3run(x, "g", correct_inputs = FALSE), error = function(e) conditionMessage(e))
    expect_s3_class(rr, "metaConvert")
  }
})

test_that("jA-10: the residual-df check of an ANCOVA reads n_sample as the adjusted Cohen's d does", {
  d <- data.frame(study_id = "a", cohen_d_adj = 0.5, n_sample = 6, n_cov_ancova = 4, cov_outcome_r = 0.5)
  r <- .c3run(d, "d")
  expect_true(is.na(.c3sum(r)$es_adjusted))
  # df = 6 - 2 - 4 = 0
  expect_match(.c3iv(r), "[INVALID] ANCOVA residual df <= 0: 'n_cov_ancova' = 4 with n_sample - 2 = 4", fixed = TRUE)
  # n_sample with one group: the other is n_sample - n_exp
  expect_match(.c3iv(.c3run(transform(d, n_exp = 2), "d")), "'n_cov_ancova' = 4 with n_sample - 2 = 4", fixed = TRUE)
  # the two groups entered keep their wording
  expect_match(.c3iv(.c3run(transform(d, n_sample = NA, n_exp = 3, n_nexp = 3), "d")),
               "'n_cov_ancova' = 4 with n_exp + n_nexp - 2 = 4", fixed = TRUE)
  # one covariate fewer leaves one df: no message, and the adjusted d is given
  r4 <- .c3run(transform(d, n_cov_ancova = 3), "d")
  expect_false(grepl("ANCOVA residual df", .c3iv(r4), fixed = TRUE))
  expect_equal(.c3sum(r4)$es_adjusted, 0.5)
})

.c3_v30 <- function(rows) {
  r <- .c3run(rows, "md", flag_options = list(enable_cross_row = FALSE))
  vapply(attr(r, "input_validation"), function(z) {
    m <- grep("Baseline SD (copied|repeated)", z, value = TRUE)
    if (length(m) == 0) "none" else sub("^\\[([A-Z]+)\\].*", "\\1", m[1])
  }, "")
}
.c3_mk <- function(id, pe, se, me, pn, sn_pre, mn, sn_post, n = 30) data.frame(
  study_id = id, n_exp = n, n_nexp = n, mean_pre_exp = pe, mean_pre_sd_exp = se, mean_exp = me, mean_sd_exp = se,
  mean_pre_nexp = pn, mean_pre_sd_nexp = sn_pre, mean_nexp = mn, mean_sd_nexp = sn_post)

test_that("jB-06 (QJ12): a repeated mean strengthens a tie of SDs only when the SD of its arm is 100 printing units of it or more", {
  rows <- rbind(
    # a temperature of 36.8 (SD 0.4) printed to one decimal: 4 units of 0.1 per SD, a note
    .c3_mk("temperature", 36.8, 0.4, 36.8, 36.9, 0.4, 36.9, 0.4, n = 50),
    # a pH of 7.38 (SD 0.05): 5 units of 0.01, a note
    .c3_mk("pH", 7.38, 0.05, 7.38, 7.41, 0.05, 7.41, 0.05, n = 50),
    # a weight of 82.43 (SD 14.2): 1420 units of 0.01, an alarm
    .c3_mk("weight", 82.43, 14.2, 82.43, 81.97, 13.8, 81.97, 13.8, n = 50))
  expect_identical(unname(.c3_v30(rows)), c("INFO", "INFO", "UNUSUAL"))
})

test_that("jB-07: a tied SD is read at the precision of its row, so an SD printed 5.10 (stored 5.1) has three significant digits", {
  rows <- rbind(
    .c3_mk("A", 12.34, 5.11, 10.21, 12.57, 4.31, 12.13, 4.31),
    .c3_mk("B", 12.34, 5.10, 10.21, 12.57, 4.30, 12.13, 4.30),
    .c3_mk("C", 12.34, 12.31, 10.21, 12.57, 4.37, 12.13, 4.82, n = 10),
    .c3_mk("D", 12.34, 12.30, 10.21, 12.57, 4.37, 12.13, 4.82, n = 10),
    # one arm tied at 0.85 and its mean repeated: 85 units of 0.01, under 100 (QJ12), a note
    .c3_mk("E", 5.11, 0.85, 5.11, 5.23, 0.91, 5.07, 0.88),
    .c3_mk("F", 5.10, 0.85, 5.10, 5.23, 0.91, 5.07, 0.88))
  # Rows C and D tie one arm, which needs 4 significant digits (the maintainer's QH3 = A of 2026-11-22,
  # broad audit of 59f8bb0, hC-06): 12.31, and 12.30 stored 12.3 but read at the precision of its row
  # (two decimals, four digits, the alarm; 12.3 read alone would have three, a note). Re-pinned from
  # 5.11 / 5.10 in the third correction round (fH-01): at three digits both readings gave a note, so
  # the block no longer told the row's precision from the value's own on one arm. Rows A and B, both
  # arms tied, keep reading 5.10 at the row's precision (three digits, the alarm; 5.1 alone a note).
  # Rows C and D at 10 per arm since lot 2 of 2.0.3 (uE-03, the maintainer's G = b of 2026-12-08): at 30 per arm a tie
  # of one arm's SD of 12.31 printed to two decimals happens by chance on more than 0.5% of correct rows at a pre-post
  # correlation of 0.95, and is a note whatever its digits.
  expect_identical(unname(.c3_v30(rows)), c("UNUSUAL", "UNUSUAL", "UNUSUAL", "UNUSUAL", "INFO", "INFO"))
})

test_that("jH-07 (QJ10, handoff of C5): the message of an unreadable omega_estimator and the sheet offer the two new levels", {
  d <- data.frame(study_id = "a", omega = 0.85, omega_se = 0.02, n_sample = 200, omega_estimator = "qwerty")
  iv <- .c3iv(.c3run(d, "omega"))
  expect_match(iv, "[UNUSUAL] Unrecognised 'omega_estimator' value 'qwerty'", fixed = TRUE)
  expect_match(iv, "'cfa_bifactor', 'cfa_1factor', 'cfa_correlated', 'cfa_higher_order', 'efa_schmid_leiman'",
               fixed = TRUE)
  sh <- .c3q(data_extraction_sheet(measure = "omega"))
  expect_match(as.character(sh$omega_estimator[1]), "'cfa_correlated', 'cfa_higher_order'", fixed = TRUE)
})

test_that("jC-06 (handoff of C5): one reading of a numeric column, .read_numeric_cells(), which .check_data() calls", {
  w <- character(0)
  v <- withCallingHandlers(.read_numeric_cells(c("1,5", "n/a", "NaN", "Inf", "7", NA), "x", prefix = "f(): "),
                           warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  expect_identical(v, c(1.5, NA, NA, Inf, 7, NA))
  expect_identical(w, "f(): A ',' has been converted to a '.' in column 'x' (row(s) 1).")
  expect_error(.read_numeric_cells(c("2", "abc"), "x"),
               "Non-numeric characters ('abc') in the numeric column 'x' (row(s) 2).", fixed = TRUE)
  expect_error(.read_numeric_cells(c("1.2,3", "2"), "x"),
               "Column 'x' contains both '.' and ',' (row(s) 1): use a single decimal separator.", fixed = TRUE)
  # .check_data() reads a factor column of sizes by its labels, through the same reader
  cd <- .c3q(.check_data(data.frame(study_id = c("a", "b"), n_exp = factor(c("20", "n/a")), mean_exp = c("1,5", "2"))))
  expect_identical(cd$n_exp, c(20, NA))
  expect_identical(cd$mean_exp, c(1.5, 2))
})

test_that("jC-07 (handoff of C5): the bounds of the input checks are a function, .bounded_columns(), that pool_arms() can read", {
  bc <- .bounded_columns()
  pc <- Filter(function(e) e$col == "prop_cases_exp", bc)[[1]]
  expect_identical(c(pc$lo, pc$up), c(0, 1))
  expect_true(isTRUE(Filter(function(e) e$col == "or", bc)[[1]]$open_lo))
  # the check itself is unchanged: a proportion of 1.2 is set to missing
  iv <- .c3iv(.c3run(data.frame(study_id = "a", prop = 1.2, n_sample = 50), "prop"))
  expect_match(iv, "'prop'", fixed = TRUE)
  expect_match(iv, "set to missing", fixed = TRUE)
})

test_that("jD-10: see_input_data() lists every method of convert_df() under measure = 'all'", {
  res <- .c3run(df.short, "d")
  meth <- unique(unlist(lapply(res, function(x) unique(as.character(x$info_used)))))
  # 104 methods since the adjusted means at both times, 102 since the routes of a slope, 98 since the eta squared of an interaction (2026-12-31), 97 since the ordered categories, 96 since the adjusted results with unadjusted SDs
  # (2026-12-29),
  # 93 since the d, the md and the U and p of a Mann-Whitney test of the changes (2026-12-01),
  # 86 since the four routes of a Mann-Whitney test (2026-11-29), 82 since the four routes of a
  # t or F comparing the changes of two groups (2026-11-28), 78 before
  expect_identical(length(meth), 104L)
  for (tm in c("natural", "natural+converted")) {
    s <- .c3q(see_input_data(type_of_measure = tm, verbose = FALSE))
    expect_identical(nrow(s), 104L, info = tm)
    expect_setequal(s$hierarch_name, meth)
  }
})
