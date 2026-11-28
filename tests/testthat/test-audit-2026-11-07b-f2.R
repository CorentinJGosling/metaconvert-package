# Fixes of the audit of the diff 079b3b0..0e78fae (2026-11-07b), corrector F2: the counts and
# margins of a 2x2 table, the totals derived from them, pool_arms() and the icc_type labels.
# Every block fails on 0e78fae (audit/2026-11-07b-diff-audit/tree_0e78fae) and passes on the
# corrected tree. Expected values are computed here by hand (the Cox d of an odds ratio, the
# binomial SE, Hedges' J from the gamma function, the Fisher transform of an ICC), not by the
# function under test.
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))
J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
d_or2 <- log(2) * sqrt(3) / pi          # the Cox d of OR = 2: 0.3821521

# summary() of convert_df(), without the console output
run_s <- function(df, measure, ...) {
  r <- q(convert_df(df, measure = measure, verbose = FALSE, ...))
  s <- NULL
  invisible(capture.output(s <- q(summary(r))))
  list(res = r, s = s, iv = attr(r, "input_validation"))
}
warnings_of <- function(expr) {
  w <- character(0)
  withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  })
  w
}

test_that("kA-02: an infinite margin is a missing count, so no OR or RR route stops on it", {
  # by hand: the OR as entered, d = log(2) sqrt(3) / pi, and g at the total of the two arms
  # (50 + 50), exactly as with no case margin
  es <- q(es_from_or_se(or = 2, logor_se = 0.3, n_cases = Inf, n_controls = 50,
                        n_exp = 50, n_nexp = 50))
  expect_equal(es$logor, log(2), tolerance = 1e-12)
  expect_equal(es$logor_se, 0.3, tolerance = 1e-12)
  expect_equal(es$d, d_or2, tolerance = 1e-9)
  expect_equal(es$g, d_or2 * J(98), tolerance = 1e-9)
  # the other routes that read the margins
  expect_equal(q(es_from_or(or = 2, n_cases = Inf, n_controls = 50, n_exp = 50, n_nexp = 50))$logor,
               log(2), tolerance = 1e-12)
  expect_equal(q(es_from_or_ci(or = 2, or_ci_lo = 1.11, or_ci_up = 3.6, n_cases = Inf,
                               n_controls = 50, n_exp = 50, n_nexp = 50))$logor, log(2), tolerance = 1e-12)
  expect_equal(q(es_from_or_pval(or = 2, or_pval = 0.02, n_cases = Inf, n_controls = 50,
                                 n_exp = 50, n_nexp = 50))$logor, log(2), tolerance = 1e-12)
  expect_equal(q(es_from_rr_se(rr = 2, logrr_se = 0.3, n_cases = Inf, n_controls = 50,
                               n_exp = 50, n_nexp = 50))$logrr, log(2), tolerance = 1e-12)
  expect_equal(q(es_from_rr_se(rr = 2, logrr_se = 0.3, n_cases = 10, n_controls = -Inf,
                               n_exp = 50, n_nexp = 50))$logrr, log(2), tolerance = 1e-12)
  # convert_df(correct_inputs = FALSE): the run goes through and both rows keep their g
  o <- run_s(data.frame(or = 2, logor_se = 0.3, n_cases = c(Inf, 40), n_controls = 50,
                        n_exp = 50, n_nexp = 50), "g", correct_inputs = FALSE)
  expect_equal(o$s$es_crude, rep(d_or2 * J(98), 2), tolerance = 1e-9)
})

test_that("kC-01: margins that leave a group empty give no total and no table, on the routes as in .check_data()", {
  # cells 0 / 0 (exposed) and 8 / 22 (non-exposed): no exposed participant, so no 2x2 table and
  # no total (the rule of mA-05); the OR keeps its own value, the conversions that need a table
  # or a total are not computed (the same rows without the empty arm give none either)
  d_or <- data.frame(study_id = "s", or = 2, logor_se = 0.3, n_cases_exp = 0, n_controls_exp = 0,
                     n_cases_nexp = 8, n_controls_nexp = 22)
  expect_true(is.na(run_s(d_or, "rr")$s$es_crude))
  expect_true(is.na(run_s(d_or, "g")$s$es_crude))
  o <- run_s(d_or, "or")
  expect_equal(o$s$es_crude, 2, tolerance = 1e-12)
  expect_equal(o$s$se_crude, 0.3, tolerance = 1e-12)
  expect_true(any(grepl("Empty group", unlist(o$iv[[1]]), fixed = TRUE)))
  d_rr <- data.frame(study_id = "s", rr = 1.5, logrr_se = 0.25, n_cases_exp = 0, n_controls_exp = 0,
                     n_cases_nexp = 8, n_controls_nexp = 22)
  expect_true(is.na(run_s(d_rr, "or")$s$es_crude))
  expect_equal(run_s(d_rr, "rr")$s$es_crude, 1.5, tolerance = 1e-12)
  # .check_data() derives no margin and no total from such a table
  chk <- q(.check_data(d_or))
  expect_true(is.na(chk$n_cases) && is.na(chk$n_controls) && is.na(chk$n_sample))

  # entered margins 10 / 40 beside n_nexp = 50 leave the exposed group empty too (kA-08, merged
  # here): no total in .check_data() nor on the route, and the route names the row
  d_arm0 <- data.frame(study_id = "a", or = 2, logor_se = 0.3, n_exp = 0, n_nexp = 50,
                       n_cases = 10, n_controls = 40)
  expect_true(is.na(q(.check_data(d_arm0))$n_sample))
  expect_true(is.na(run_s(d_arm0, "g")$s$es_crude))
  w <- warnings_of(es <- es_from_or_se(or = 2, logor_se = 0.3, n_cases = 8, n_controls = 22,
                                       n_nexp = 30))
  expect_true(any(grepl("On row(s) 1, 'n_cases' + 'n_controls' is not larger than the size of one group",
                        w, fixed = TRUE)))
  expect_equal(es$d, d_or2, tolerance = 1e-9)        # d needs no size
  expect_true(is.na(es$g) && is.na(es$logrr))        # g needs a total, the RR a table
  w <- warnings_of(es <- es_from_rr_se(rr = 1.5, logrr_se = 0.25, n_cases = 8, n_controls = 22,
                                       n_nexp = 30))
  expect_true(any(grepl("is not larger than the size of one group", w, fixed = TRUE)))
  expect_true(is.na(es$logor))
  expect_equal(es$logrr, log(1.5), tolerance = 1e-12)
  w <- warnings_of(es <- es_from_or(or = 2, n_cases = 8, n_controls = 22, n_nexp = 30))
  expect_true(is.na(es$logor_se) && is.na(es$logrr))
  # the margins of the cells beside an arm entered as 0 are not drawn (QD: the arm clause holds
  # for margins drawn from the cells), so the OR route does not rebuild the total .check_data()
  # refuses: no g from it (the 2x2 route still reads the cells themselves)
  d_cells0 <- data.frame(study_id = "c", or = 2, logor_se = 0.3, n_exp = 0, n_cases_exp = 5,
                         n_controls_exp = 45, n_cases_nexp = 10, n_controls_nexp = 40)
  chk <- q(.check_data(d_cells0))
  expect_true(is.na(chk$n_cases) && is.na(chk$n_sample))
  r <- run_s(d_cells0, "g")$res
  or_se <- Filter(function(e) identical(e$info_used[1], "or_se"), r)[[1]]
  expect_equal(or_se$d, d_or2, tolerance = 1e-9)
  expect_true(is.na(or_se$g))
  # a table whose groups both have participants is untouched: g at N = 100
  d_ok <- data.frame(study_id = "s", or = 2, logor_se = 0.3, n_cases_exp = 5, n_controls_exp = 45,
                     n_cases_nexp = 10, n_controls_nexp = 40)
  expect_equal(run_s(d_ok, "g")$s$es_crude, d_or2 * J(98), tolerance = 1e-9)
})

test_that("kC-02 (QD = B): two margins the user entered give their total beside an arm size entered as 0 or fewer", {
  # by hand: p = 31 / 100, SE sqrt(p (1 - p) / 100)
  for (ne in c(0, -41)) {
    d <- data.frame(study_id = "s", n_cases = 31, n_controls = 69, n_exp = ne, n_nexp = 60)
    expect_equal(q(.check_data(d))$n_sample, 100)
    o <- run_s(d, "prop")
    expect_equal(o$s$es_crude, 0.31, tolerance = 1e-12, info = ne)
    expect_equal(o$s$se_crude, sqrt(0.31 * 0.69 / 100), tolerance = 1e-9, info = ne)
  }
  # the OR route reads the same total: the arm is 100 - 60 = 40, g at N = 100
  o <- run_s(data.frame(study_id = "s", or = 2, logor_se = 0.3, n_cases = 31, n_controls = 69,
                        n_exp = 0, n_nexp = 60), "g")
  expect_equal(o$s$es_crude, d_or2 * J(98), tolerance = 1e-9)
  # a chi-square of 2.5 beside the same margins: since the broad audit of 59f8bb0 (hF-01) the chi-square
  # route reads the rule of the margins too, so the arm is 100 - 60 = 40 and the table is rebuilt (it was read
  # as a Pearson r without margins, sqrt(2.5 / 100)): the tetrachoric r of metafor on that table
  skip_if_not_installed("mvtnorm")
  tab <- metafor::conv.2x2(x2i = 2.5, ni = 100, n1i = 40, n2i = 31, correct = FALSE)
  rt <- metafor::escalc("RTET", ai = tab$ai, bi = tab$bi, ci = tab$ci, di = tab$di)
  o <- run_s(data.frame(study_id = "s", chisq = 2.5, n_cases = 31, n_controls = 69, n_exp = 0,
                        n_nexp = 60), "r")
  expect_equal(o$s$es_crude, as.numeric(rt$yi), tolerance = 1e-9)
  expect_equal(o$s$se_crude, sqrt(as.numeric(rt$vi)), tolerance = 1e-6)
})

test_that("kC-03: pool_arms() reads a group size of 0 or fewer as missing, every arm or nothing, and names it", {
  x <- data.frame(study_id = "a", pool_side = "exp", n_exp = c(-10, 25), n_nexp = 30,
                  mean_exp = c(12, 14), mean_sd_exp = c(2, 2.5), mean_nexp = 9, mean_sd_nexp = 2.5)
  w <- warnings_of(p <- pool_arms(x, "study_id", "pool_side", method = "pool"))
  expect_true(any(grepl("'n_exp' = -10 (row 1)", w, fixed = TRUE)))
  expect_true(is.na(p$n_exp) && is.na(p$mean_exp) && is.na(p$mean_sd_exp))
  expect_equal(p$n_nexp, 30)
  expect_true(is.na(run_s(q(p), "md")$s$es_crude))
  # an arm of 0 is not dropped in silence either
  x0 <- x; x0$n_exp <- c(0, 25)
  w <- warnings_of(p0 <- pool_arms(x0, "study_id", "pool_side", method = "pool"))
  expect_true(any(grepl("'n_exp' = 0 (row 1)", w, fixed = TRUE)))
  expect_true(is.na(p0$mean_exp))
  # two valid arms are pooled as before: (15 x 12 + 25 x 14) / 40
  x1 <- x; x1$n_exp <- c(15, 25)
  p1 <- q(pool_arms(x1, "study_id", "pool_side", method = "pool"))
  expect_equal(p1$mean_exp, (15 * 12 + 25 * 14) / 40, tolerance = 1e-12)

  # split: a shared arm of 0 is not divided, and gives no total; the correlations then have no
  # SE, as the same rows entered directly
  xs <- data.frame(study_id = "a", pool_side = "exp", n_exp = c(20, 25), n_nexp = 0,
                   n_sample = c(20, 25), pearson_r = c(0.3, 0.4))
  w <- warnings_of(ps <- pool_arms(xs, "study_id", "pool_side", method = "split"))
  expect_true(any(grepl("'n_nexp' = 0 (row 1)", w, fixed = TRUE)))
  expect_true(all(is.na(ps$n_nexp)) && all(is.na(ps$n_sample)))
  expect_true(all(is.na(run_s(ps, "r")$s$se_crude)))
  # a shared arm of 1 divided across two comparisons leaves the second with no participant
  xs1 <- xs; xs1$n_nexp <- 1
  w <- warnings_of(ps1 <- pool_arms(xs1, "study_id", "pool_side", method = "split"))
  expect_true(any(grepl("is smaller than the number of comparisons (2)", w, fixed = TRUE)))
  expect_equal(ps1$n_nexp, c(1, NA))
  expect_equal(ps1$n_sample, c(21, NA))
  # a negative shared n is not divided into -5 / -5
  xsn <- xs; xsn$n_nexp <- -10
  w <- warnings_of(psn <- pool_arms(xsn, "study_id", "pool_side", method = "split"))
  expect_true(any(grepl("'n_nexp' = -10 (row 1)", w, fixed = TRUE)))
  expect_true(all(is.na(psn$n_nexp)))
})

test_that("kC-04 (QE = B): a code without parentheses followed by a number of raters is not rewritten, so the label is unread", {
  for (lab in c("ICC 2, 3 raters", "ICC2, 3 raters", "ICC2,3 raters", "ICC 2,3 judges",
                "ICC 2; 3 occasions")) {
    expect_true(is.na(.icc_type_resolve(lab)), info = lab)
    expect_true(.icc_type_unrecognised(lab), info = lab)
  }
  # the codes themselves stay read: the mean of 3 ratings, k = 3
  for (lab in c("ICC2,3", "ICC 2,3", "ICC(2;3)", "ICC(2,3)")) {
    pr <- .icc_type_parse(lab)
    expect_identical(pr$out, "agreement_average", info = lab)
    expect_equal(pr$k, 3, info = lab)
  }
  # through convert_df(): the 0.90 is read as the default single-measures ICC, not stepped down to
  # 0.9 / (3 - 2 x 0.9) = 0.75, and V49 names the cell
  o <- run_s(data.frame(study_id = "s", icc = 0.9, n_sample = 40, n_measurements = 3,
                        icc_type = "ICC 2, 3 raters"), "icc", icc_to_es = "raw")
  expect_equal(o$s$es_crude, 0.9, tolerance = 1e-12)
  expect_true(any(grepl("Unrecognised 'icc_type' value 'ICC 2, 3 raters'", unlist(o$iv[[1]]), fixed = TRUE)))
})

test_that("kC-05 (QF = A): a cell naming the one-way model and a two-way model is unread", {
  for (lab in c("ICC(k), two-way mixed", "ICC(1,k), two-way mixed", "ICC(1,1), ICC(2,1)",
                "one-way random, two-way mixed, average measures", "two-way random - ICC(1)")) {
    expect_true(is.na(.icc_type_resolve(lab)), info = lab)
    expect_true(.icc_type_unrecognised(lab), info = lab)
  }
  # each model alone keeps its reading
  expect_identical(.icc_type_resolve("ICC(k)"), "agreement_average")
  expect_identical(.icc_type_resolve("one-way random"), "agreement")
  expect_identical(.icc_type_resolve("two-way mixed, average"), "consistency_average")
  # through convert_df() under the Fisher transform, icc 0.90, n 10, k 3: the default single-
  # measures agreement ICC, z = ln((1 + 2 x 0.9) / 0.1) / 2 = ln(28) / 2 with the agreement SE
  # sqrt((1/9 + 1/20) / 2), where the one-way code's agreement_average stepped it down to 0.75
  # (z = ln(10) / 2) in silence
  o <- run_s(data.frame(study_id = "s", icc = 0.9, n_sample = 10, n_measurements = 3,
                        icc_type = "ICC(k), two-way mixed"), "icc", icc_to_es = "fisher_tf")
  expect_equal(o$s$es_crude, log(28) / 2, tolerance = 1e-9)
  expect_equal(o$s$se_crude, sqrt((1 / 9 + 1 / 20) / 2), tolerance = 1e-9)
  expect_true(any(grepl("Unrecognised 'icc_type' value 'ICC(k), two-way mixed'", unlist(o$iv[[1]]),
                        fixed = TRUE)))
})
