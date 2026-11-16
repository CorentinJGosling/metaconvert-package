# Audit of the diff d2d8d14..8b318e1 (2026-11-06), corrector P1 (orchestration): pool_arms(),
# .check_data(), convert_df(), es_formulas(), data_extraction_sheet(). Every block FAILs or
# ERRORs on 8b318e1 and PASSes on the corrected tree (fix/run_test_tree.R pre|new).
skip_on_cran()

.p1_quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.p1_summ <- function(d, measure = "md", ...) {
  .p1_quiet(summary(convert_df(d, measure = measure, verbose = FALSE, ...)))
}
# Luo et al. (2018), mean from the median and the quartiles: w = 0.7 + 0.39 / n
.p1_luo <- function(q1, m, q3, n) {
  w <- 0.7 + 0.39 / n
  w * (q1 + q3) / 2 + (1 - w) * m
}

test_that("nA-21: pool_arms() keeps the direction reverse_med asks for on the arms it converts from quantiles", {
  d <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(30, 30), n_nexp = 40,
                  q1_exp = c(12, 13), med_exp = c(15, 16), q3_exp = c(19, 20),
                  q1_nexp = 8, med_nexp = 10, q3_nexp = 13, reverse_med = TRUE)
  # by hand: each arm's mean at its own (undivided) n, then md = -(exp - control)
  me1 <- .p1_luo(12, 15, 19, 30); me2 <- .p1_luo(13, 16, 20, 30); mc <- .p1_luo(8, 10, 13, 40)
  sp <- .p1_quiet(pool_arms(d, "study_id", "pool_side", method = "split"))
  expect_equal(.p1_summ(sp)$es_crude, c(-(me1 - mc), -(me2 - mc)), tolerance = 1e-6)
  expect_equal(.p1_summ(sp)$es_crude, c(-5.001625, -6.001625), tolerance = 1e-6)
  po <- .p1_quiet(pool_arms(d, "study_id", "pool_side", method = "pool"))
  expect_equal(.p1_summ(po)$es_crude, -((me1 + me2) / 2 - mc), tolerance = 1e-6)
  expect_equal(.p1_summ(po)$es_crude, -5.501625, tolerance = 1e-6)
  # on the converted rows the direction is carried by reverse_means, and reverse_med is
  # no longer set (no method of the row reads it)
  expect_true(all(sp$reverse_means %in% TRUE))
  expect_true(all(sp$reverse_med %in% FALSE))
  # the same holds under g: the reversed rows are the mirror image of the unreversed ones
  d0 <- d; d0$reverse_med <- FALSE
  g1 <- .p1_summ(sp, "g")$es_crude
  g0 <- .p1_summ(.p1_quiet(pool_arms(d0, "study_id", "pool_side", method = "split")), "g")$es_crude
  expect_true(all(g0 > 0))
  expect_equal(g1, -g0, tolerance = 1e-10)
  gp1 <- .p1_summ(po, "g")$es_crude
  gp0 <- .p1_summ(.p1_quiet(pool_arms(d0, "study_id", "pool_side", method = "pool")), "g")$es_crude
  expect_equal(gp1, -gp0, tolerance = 1e-10)
  # a row with a mean + SD arm marked reverse_means = FALSE beside a quantile arm marked
  # reverse_med = TRUE: the converted row follows reverse_med and the conflict is named
  dm <- data.frame(study_id = "M", pool_side = "exp", n_exp = c(30, 30), n_nexp = 40,
                   mean_exp = c(15, 16), mean_sd_exp = c(5, 5), q1_nexp = 8, med_nexp = 10,
                   q3_nexp = 13, reverse_med = TRUE, reverse_means = FALSE)
  expect_warning(pool_arms(dm, "study_id", "pool_side", method = "split"),
                 "'reverse_med' and 'reverse_means' disagree on row\\(s\\) 1, 2")
  spm <- .p1_quiet(pool_arms(dm, "study_id", "pool_side", method = "split"))
  expect_equal(.p1_summ(spm)$es_crude, -(c(15, 16) - mc), tolerance = 1e-6)
})

test_that("nA-13: pool_arms() leaves the rows marked in discard out of the pooling and of the split", {
  d <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 30, 25),
                  mean_exp = c(12, 30, 13), mean_sd_exp = c(2, 2, 2.5),
                  n_nexp = 40, mean_nexp = 10, mean_sd_nexp = 2, discard = c(FALSE, TRUE, FALSE))
  expect_warning(pool_arms(d, "study_id", "pool_side", method = "pool"),
                 "Row\\(s\\) 2 of 'x' .*'discard'")
  p <- .p1_quiet(pool_arms(d, "study_id", "pool_side", method = "pool"))
  comp <- p[!p$discard %in% TRUE, ]
  # Cochrane Handbook table 6.5.a on arms 1 and 3, by hand
  n <- 45; m <- (20 * 12 + 25 * 13) / 45
  sdp <- sqrt((19 * 2^2 + 24 * 2.5^2 + 20 * 25 / 45 * (12 - 13)^2) / 44)
  expect_equal(comp$n_exp, n)
  expect_equal(comp$mean_exp, m, tolerance = 1e-10)
  expect_equal(comp$mean_sd_exp, sdp, tolerance = 1e-10)
  s <- .p1_summ(p)
  expect_equal(nrow(s), 1L)
  expect_equal(s$es_crude, m - 10, tolerance = 1e-8)
  expect_equal(s$se_crude, sqrt(sdp^2 / 45 + 4 / 40), tolerance = 1e-8)
  # a marked FIRST row no longer passes its mark to the composite arm (the comparison
  # was removed whole); every spelling .check_data() reads as TRUE is read here too
  for (code in c("TRUE", "yes", "Y", "1", "remove", "Removed")) {
    d1 <- d; d1$discard <- c(code, NA, "no")
    s1 <- .p1_summ(.p1_quiet(pool_arms(d1, "study_id", "pool_side", method = "pool")))
    expect_equal(nrow(s1), 1L, info = code)
    expect_equal(s1$es_crude, (30 * 30 + 25 * 13) / 55 - 10, tolerance = 1e-8, info = code)
  }
  # split: the shared arm of 40 is divided between the two comparisons kept, not three
  sp <- .p1_quiet(pool_arms(d, "study_id", "pool_side", method = "split"))
  expect_equal(sp$n_nexp[!sp$discard %in% TRUE], c(20, 20))
  ss <- .p1_summ(sp)
  expect_equal(ss$es_crude, c(2, 3), tolerance = 1e-10)
  expect_equal(ss$se_crude, c(sqrt(4 / 20 + 4 / 20), sqrt(6.25 / 25 + 4 / 20)), tolerance = 1e-8)
  # a shared arm entered only on the marked row: the arms kept have none of it, said so
  d2 <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 30, 25),
                   mean_exp = c(12, 30, 13), mean_sd_exp = c(2, 2, 2.5),
                   n_nexp = c(40, NA, NA), mean_nexp = c(10, NA, NA), mean_sd_nexp = c(2, NA, NA),
                   discard = c(TRUE, FALSE, FALSE))
  expect_warning(pool_arms(d2, "study_id", "pool_side", method = "pool"),
                 "shared arm's 'n_nexp', 'mean_nexp', 'mean_sd_nexp' are given only on the row\\(s\\) marked")
  expect_true(all(is.na(.p1_summ(.p1_quiet(pool_arms(d2, "study_id", "pool_side",
                                                     method = "pool")))$es_crude)))
})

test_that("nD-10: .check_data() derives no arm size or margin from a negative cell, nor an arm from two empty cells", {
  cd <- .p1_quiet(.check_data(data.frame(n_cases_exp = -5, n_controls_exp = 45, n_nexp = 50)))
  expect_true(is.na(cd$n_exp))
  expect_true(is.na(cd$n_sample))
  cd2 <- .p1_quiet(.check_data(data.frame(n_cases_exp = -5, n_controls_exp = 45,
                                          n_cases_nexp = 10, n_controls_nexp = 40)))
  expect_true(is.na(cd2$n_cases))
  # re-pinned on 2026-11-16 (audit of the diff 0e78fae..0222fd2, jB-05): no margin is drawn from a
  # table with a negative cell, the other margin included (85 was derived, and the input check of
  # the margins beside such cells then named it as entered)
  expect_true(is.na(cd2$n_controls))
  expect_equal(cd2$n_nexp, 50)
  # an arm of no participant is not an arm: 0 + 0 gives no n_exp (V52 named a 0 never entered)
  cd0 <- .p1_quiet(.check_data(data.frame(n_cases_exp = 0, n_controls_exp = 0, n_nexp = 50)))
  expect_true(is.na(cd0$n_exp))
  # a cell of 0 is a valid cell, and a double-zero table keeps its margin of 0
  cdz <- .p1_quiet(.check_data(data.frame(n_cases_exp = 0, n_controls_exp = 45,
                                          n_cases_nexp = 0, n_controls_nexp = 40)))
  expect_equal(cdz$n_exp, 45); expect_equal(cdz$n_cases, 0); expect_equal(cdz$n_sample, 85)
  # through convert_df(): no estimate is built on the derived arm, and the part-total check
  # no longer names an n_exp the user never entered
  d <- data.frame(study = "typo", n_cases_exp = -5, n_controls_exp = 45, n_nexp = 50,
                  or = 2, logor_se = 0.4)
  res <- .p1_quiet(convert_df(d, measure = "g", verbose = FALSE))
  expect_true(is.na(.p1_quiet(summary(res))$es_crude))
  iv <- attr(res, "input_validation")
  expect_match(iv, "Negative input: 'n_cases_exp'")
  expect_false(grepl("'n_controls_exp' > 'n_exp'", iv))
  d3 <- data.frame(study = "typo", n_cases_exp = -5, n_controls_exp = 45, n_cases_nexp = 10,
                   n_controls_nexp = 40, or = 2, logor_se = 0.4)
  expect_true(is.na(.p1_summ(d3, "rr")$es_crude))
  # the same rule in pool_arms(), which recovers a missing arm size from its cells, and a
  # negative cell no longer disappears into the composite cell (-5 + 5 = 0)
  dp <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, NA),
                   n_cases_exp = c(5, -5), n_controls_exp = c(15, 45),
                   n_nexp = 40, n_cases_nexp = 10, n_controls_nexp = 30)
  expect_warning(pool_arms(dp, "study_id", "pool_side", method = "pool"),
                 "cannot be pooled and were set to NA: n_exp, n_cases_exp")
  pp <- .p1_quiet(pool_arms(dp, "study_id", "pool_side", method = "pool"))
  expect_true(is.na(pp$n_exp))
  expect_true(is.na(pp$n_cases_exp))
  expect_equal(pp$n_controls_exp, 60)
})

test_that("nC-01: convert_df() keeps a two-way model label whose unit is read, and V49 still names it", {
  d <- data.frame(study_id = "a", icc = 0.9, n_sample = 100, n_measurements = 3,
                  icc_type = "Two-Way Random, Average Measures")
  res <- .p1_quiet(convert_df(d, measure = "icc", verbose = FALSE))
  s <- .p1_quiet(summary(res))
  es <- if ("es_crude" %in% names(s)) s$es_crude else s$es
  # Spearman-Brown step-down, the same under both definitions: 0.9 / (3 - 2 * 0.9) = 0.75
  expect_equal(es, log(1 - 0.9 / (3 - 2 * 0.9)), tolerance = 1e-10)
  expect_equal(attr(res, "raw_data")$icc_type, "agreement_average")
  expect_match(attr(res, "input_validation"), "'icc_type' value 'Two-Way Random, Average Measures'")
  expect_match(attr(res, "input_validation"), "not the definition")
})

test_that("nA-18: es_formulas() gives no effect and no active formula to a row whose method cell is unreadable", {
  obj <- .p1_quiet(convert_df(data.frame(pearson_r = c(.3, .4), n_sample = c(50, 60),
                                         n_exp = c(25, 30), n_nexp = c(25, 30),
                                         cor_to_smd = c("cooper", "Cooperr")),
                              measure = "d", verbose = FALSE))
  expect_true(is.na(.p1_quiet(summary(obj))$es_crude[2]))
  f <- .p1_quiet(es_formulas(obj, verbose = FALSE))
  expect_true(all(is.na(f$es[f$row_id == 2])))
  expect_false(any(f$is_active[f$row_id == 2]))
  # the readable row is untouched: Cooper's d = 2 r / sqrt(1 - r^2), and it is the active one
  r1 <- f[f$row_id == 1 & f$parameter == "cor_to_smd", ]
  expect_equal(r1$es[r1$formula == "cooper"], round(2 * .3 / sqrt(1 - .09), 3))
  expect_true(r1$is_active[r1$formula == "cooper"])
  # summary(formulas = TRUE) attaches no [FORMULA] note to the unreadable row
  sf <- .p1_quiet(summary(obj, formulas = TRUE))
  expect_false(grepl("[FORMULA]", sf$flags_crude[2], fixed = TRUE))
  expect_match(sf$flags_crude[1], "[FORMULA]", fixed = TRUE)
  # every variant of every parameter, on a means row whose smd_var cell is misspelt
  obj2 <- .p1_quiet(convert_df(data.frame(n_exp = c(20, 25), n_nexp = c(20, 25),
                                          mean_exp = c(12, 13), mean_sd_exp = c(2, 2.5),
                                          mean_nexp = c(10, 9), mean_sd_nexp = c(2, 2.4),
                                          smd_var = c("borenstein", "borensten")),
                               measure = "g", verbose = FALSE))
  f2 <- .p1_quiet(es_formulas(obj2, verbose = FALSE))
  expect_true(all(is.na(f2$es[f2$row_id == 2])))
  expect_false(any(f2$is_active[f2$row_id == 2]))
  expect_true(any(f2$row_id == 1))
})

test_that("nD-06: the V6 note names only the arms read with r, and an r set to missing for what happened to it", {
  base <- data.frame(study = "a", n_exp = 30, mean_pre_exp = 10, mean_exp = 12,
                     mean_pre_sd_exp = 4, mean_sd_exp = 4)
  # an r of 1 entered and set to missing (V64): not "not provided by user"
  iv1 <- attr(convert_df(transform(base, r_pre_post_exp = 1), measure = "dw", verbose = FALSE),
              "input_validation")
  expect_match(iv1, "Perfect correlation: 'r_pre_post_exp' = 1")
  expect_false(grepl("not provided by user", iv1))
  expect_match(iv1, "in place of the 'r_pre_post_exp' entered and set to missing", fixed = TRUE)
  # a single-group row with no r: the absent group's r_pre_post_nexp is not named
  iv2 <- attr(convert_df(base, measure = "dw", verbose = FALSE), "input_validation")
  expect_match(iv2, "('r_pre_post_exp' not provided by user)", fixed = TRUE)
  expect_false(grepl("r_pre_post_nexp", iv2))
  # two groups, one r out of range (V11) and the other blank: each arm named for its case
  two <- data.frame(study = "a", n_exp = 30, n_nexp = 30, mean_pre_exp = 10, mean_exp = 12,
                    mean_pre_sd_exp = 4, mean_sd_exp = 4.5, mean_pre_nexp = 10, mean_nexp = 11,
                    mean_pre_sd_nexp = 4, mean_sd_nexp = 4.2, r_pre_post_exp = 1.2)
  iv3 <- attr(convert_df(two, measure = "d", verbose = FALSE), "input_validation")
  expect_match(iv3, paste0("('r_pre_post_nexp' not provided by user, and in place of the ",
                           "'r_pre_post_exp' entered and set to missing)"), fixed = TRUE)
})

test_that("nA-14: the converted sheets of or, logor, r and z offer the possible range of the score", {
  for (m in c("or", "logor", "r", "z")) {
    nm <- names(data_extraction_sheet(m, "natural+converted", verbose = FALSE))
    expect_true(all(c("score_min_possible", "score_max_possible") %in% nm), info = m)
    # beside the endpoint means, as on the d / md sheets
    expect_equal(match("score_max_possible", nm) - match("score_min_possible", nm), 1L, info = m)
    expect_true(match("score_min_possible", nm) > match("mean_ci_up_nexp", nm), info = m)
    # the instrument is read only by the SD comparison of an SMD pool
    expect_false("instrument" %in% nm, info = m)
    # the natural sheets offer no means, and no range
    expect_false("score_min_possible" %in% names(data_extraction_sheet(m, "natural", verbose = FALSE)),
                 info = m)
  }
  # the variability ratio sheets keep the mean and its dispersion only
  for (m in c("logvr", "logcvr")) {
    expect_false("score_min_possible" %in%
                   names(data_extraction_sheet(m, "natural+converted", verbose = FALSE)), info = m)
  }
})
