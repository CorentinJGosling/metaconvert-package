# The integration edits of the main session after the fix round of the audit of 2026-11-07
# (audit/2026-11-07-diff-audit/fix/): each block fails on 079b3b0 and passes after the round.

test_that("mA-05 (F1 question 2): an arm with a negative cell gives no total from the margins", {
  dat <- data.frame(study_id = "a", n_cases_exp = -5, n_controls_exp = 45,
                    n_cases_nexp = 15, n_controls_nexp = 40, n_cases = 10, n_controls = 85)
  chk <- suppressWarnings(.check_data(dat))
  # n_cases + n_controls = 95 is the total of a table with an invalid arm (S12: no total
  # from an invalid group); an entered total is kept
  expect_true(is.na(chk$n_sample[1]))
  dat$n_sample <- 95
  expect_equal(suppressWarnings(.check_data(dat))$n_sample[1], 95)
})

test_that("mC-03 (F3 question 2): the ICC routes read a flag set by convert_df() (in .icc_notices), restored on exit", {
  expect_false(isTRUE(get0("in_convert_df", envir = .icc_notices, ifnotfound = FALSE)))
  # a direct call names the missing k of an average-measures ICC
  expect_warning(es_from_icc(icc = .9, n_sample = 40, icc_type = "ICC(2,k)"), "n_measurements")
  # inside convert_df() Tier 1 names it, so the route stays quiet whatever the measure
  dat <- data.frame(study_id = "a", icc = .9, n_sample = 40, icc_type = "ICC(2,k)",
                    cohen_d = .5, n_exp = 20, n_nexp = 20)
  w <- character(0)
  withCallingHandlers(convert_df(dat, measure = "d", verbose = FALSE),
                      warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("n_measurements", w)))
  # the flag is restored after the run, and after a run that stops
  expect_false(isTRUE(get0("in_convert_df", envir = .icc_notices, ifnotfound = FALSE)))
  expect_error(convert_df(dat, measure = "not_a_measure", verbose = FALSE))
  expect_false(isTRUE(get0("in_convert_df", envir = .icc_notices, ifnotfound = FALSE)))
})

test_that("mM-04: a correlation refused for being beyond 1 carries no Fisher-z standard error either", {
  e <- es_from_pearson_r(pearson_r = 1.2, n_sample = 100)
  expect_true(is.na(e$r) && is.na(e$z) && is.na(e$z_se) && is.na(e$z_ci_lo))
  ok <- es_from_pearson_r(pearson_r = 0.3, n_sample = 100)
  expect_equal(ok$z_se, 1 / sqrt(97))
})

test_that("mB-01 (Q6 = C, F2 handoff 8): convert_df() gives an adjusted user d without SE the cohen_d_adj SE", {
  dat <- data.frame(study_id = "a", user_es_original_measure_adj = "d", user_es_adj = 0.5,
                    n_exp = 40, n_nexp = 60, cov_outcome_r = 0.5, n_cov_ancova = 1)
  s <- suppressWarnings(suppressMessages(summary(convert_df(dat, measure = "d", verbose = FALSE))))
  # Borenstein (2009) eq. 12.26: (1/n1 + 1/n2)(1 - R^2) + d^2 / (2N)
  expect_equal(s$se_adjusted[1], sqrt((1 / 40 + 1 / 60) * (1 - 0.5^2) + 0.5^2 / (2 * 100)), tolerance = 1e-6)
  expect_equal(s$es_adjusted[1], 0.5)
  # the same value without cov_outcome_r gives no estimate (as the cohen_d_adj column)
  dat$cov_outcome_r <- NULL
  s2 <- suppressWarnings(suppressMessages(summary(convert_df(dat, measure = "d", verbose = FALSE))))
  expect_true(is.na(s2$es_adjusted[1]))
})
