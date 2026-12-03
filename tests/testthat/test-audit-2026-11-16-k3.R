## Corrections of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/RAPPORT.md), corrector K3:
## the input checks of convert_df() (Tier 1), .check_data() and the two extraction sheets. Every block
## fails on audit/2026-11-16-audit-large/tree_59f8bb0 and passes on the working tree
## (audit/2026-11-16-audit-large/fix/K3/proof_pre.txt, proof_new.txt). Expected values are computed
## here by hand (the table behind an odds ratio, Hedges' J from the gamma function), never by the
## function corrected.

skip_on_cran()

.k3_sum <- function(d, measure, ..., flag_options = list()) {
  suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE,
                                                       flag_options = flag_options, ...),
                                            flags = TRUE, guidance = TRUE)))
}
.k3_iv <- function(d, measure, ...) {
  attr(suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...))),
       "input_validation")
}
.k3_warn <- function(expr) {
  w <- character(0)
  withCallingHandlers(suppressMessages(expr),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  w
}
# Hedges' J, exact
.k3_J <- function(df) gamma(df / 2) / (sqrt(df / 2) * gamma((df - 1) / 2))
# the d of an odds ratio (Cox), as g at N - 2 degrees of freedom
.k3_g_or <- function(or, N) log(or) * sqrt(3) / pi * .k3_J(N - 2)

test_that("hB-05: a user value that is not finite is set to missing with its interval, so no estimate is read from the bounds", {
  d <- data.frame(study_id = "a", user_es_crude = Inf, user_ci_lo_crude = 0.1, user_ci_up_crude = 0.9,
                  user_es_original_measure_crude = "d", n_exp = 40, n_nexp = 45)
  s <- .k3_sum(d, "d")
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "[INVALID] Non-finite input: 'user_es_crude' = Inf, set to missing with its interval",
               fixed = TRUE)
  # an OR given as Inf with its interval: the same
  d2 <- transform(d, user_ci_lo_crude = 1.1, user_ci_up_crude = 2.9, user_es_original_measure_crude = "or")
  expect_true(is.na(.k3_sum(d2, "d")$es_crude))
  # under correct_inputs = FALSE the value is kept and named, as before
  ivf <- .k3_iv(d, "d", correct_inputs = FALSE)
  expect_match(ivf, "Non-finite input: 'user_es_crude' = Inf", fixed = TRUE)
  expect_false(grepl("set to missing", ivf, fixed = TRUE))
})

test_that("hB-08: the bound of a user r outside -1 to 1 is named only where the r gives the measure requested", {
  d <- data.frame(study_id = "a", user_es_crude = 0.8, user_ci_lo_crude = 0.55, user_ci_up_crude = 1.05,
                  user_es_original_measure_crude = "r", n_exp = 30, n_nexp = 30)
  # an r gives no dw and no gw (the table of the user routes): no estimate, no message
  for (m in c("dw", "gw")) {
    expect_false(grepl("Reported CI bound outside", .k3_iv(d, m)), info = m)
    expect_true(is.na(.k3_sum(d, m)$es_crude), info = m)
  }
  # it gives r, z, d, g and the log OR: the message stays
  for (m in c("r", "z", "d", "or")) expect_match(.k3_iv(d, m), "Reported CI bound outside the valid range of a correlation",
                                                fixed = TRUE, info = m)
})

test_that("hC-01: under correct_inputs = FALSE an infinite size beside a proportion or a score range no longer stops convert_df()", {
  d1 <- data.frame(study_id = c("a", "b"), prop = c(0.25, NA), n_sample = c(Inf, 80), cohen_d = c(NA, 0.5),
                   n_exp = c(NA, 40), n_nexp = c(NA, 40))
  s1 <- .k3_sum(d1, "g", correct_inputs = FALSE)
  expect_true(is.na(s1$es_crude[1]))
  expect_match(s1$flags_crude[1], "Non-finite input: 'n_sample' = Inf", fixed = TRUE)
  expect_equal(s1$es_crude[2], 0.5 * .k3_J(78), tolerance = 1e-6)
  d2 <- data.frame(study_id = "a", mean_exp = 10, mean_sd_exp = 2, mean_nexp = 9, mean_sd_nexp = 2.2,
                   score_min_possible = 0, score_max_possible = 40, n_exp = Inf, n_nexp = 50)
  expect_s3_class(suppressWarnings(convert_df(d2, measure = "g", verbose = FALSE, correct_inputs = FALSE)),
                  "metaConvert")
  d3 <- data.frame(study_id = "a", prop = 0.25, n_sample = Inf)
  expect_s3_class(suppressWarnings(convert_df(d3, measure = "prop", correct_inputs = FALSE, verbose = FALSE)),
                  "metaConvert")
})

test_that("hC-02: a group of two zero cells beside a group size the margins confirm keeps that size, and the message says so", {
  d <- data.frame(study_id = "zero", or = 2, logor_se = 0.4, n_cases_exp = 0, n_controls_exp = 0, n_cases_nexp = 8,
                  n_controls_nexp = 42, n_exp = 30, n_nexp = 50, n_cases = 8, n_controls = 72)
  s <- .k3_sum(d, "rr")
  expect_equal(s$n_exp, 30)
  expect_equal(s$n_sample, 80)
  expect_false(grepl("all three set to missing", s$flags_crude, fixed = TRUE))
  expect_match(s$flags_crude, "the two cells are set to missing and n_exp is kept", fixed = TRUE)
  # the table of OR 2 at groups 30 / 50 and 8 cases: a (42 + a) = 2 (30 - a)(8 - a)
  a <- (118 - sqrt(118^2 - 4 * 480)) / 2
  expect_equal(s$es_crude, (a / 30) / ((8 - a) / 50), tolerance = 1e-4)
  expect_equal(.k3_sum(d, "g")$es_crude, .k3_g_or(2, 80), tolerance = 1e-6)
  # the guidance lists the two cells as set to missing, not the group size
  expect_false(grepl("'n_exp'", s$es_guidance_crude, fixed = TRUE))
})

test_that("hC-03: a total that .check_data() derived is named without quotes, and the message says what is set to missing", {
  # total from the margins (20 + 20) below the group of 50
  dB <- data.frame(study_id = "B", or = 2, logor_se = 0.4, n_exp = 50, n_cases = 20, n_controls = 20)
  sB <- .k3_sum(dB, "g")
  expect_false(grepl("'n_sample'", sB$flags_crude, fixed = TRUE))
  expect_match(sB$flags_crude, "'n_exp' = 50 exceeds 'n_cases' + 'n_controls' = 40", fixed = TRUE)
  expect_false(grepl("Entered, but set to missing[^:]*: [^.]*'n_sample'", sB$es_guidance_crude))
  # total from the groups (40 + 40) below a margin of 200: the margin alone goes, the total stays
  dA <- data.frame(study_id = "A", or = 2, logor_se = 0.4, n_exp = 40, n_nexp = 40, n_controls = 200)
  sA <- .k3_sum(dA, "g")
  expect_false(grepl("'n_sample'", sA$flags_crude, fixed = TRUE))
  expect_match(sA$flags_crude, "'n_controls' is set to missing and the two groups are kept", fixed = TRUE)
  expect_equal(sA$n_sample, 80)
  expect_equal(sA$es_crude, .k3_g_or(2, 80), tolerance = 1e-6)
})

test_that("hC-08: a phi or a chi-square beside an empty margin is impossible, set to missing, and the row gives no estimate", {
  for (cfg in list(list(phi = 0.3), list(phi = -0.3), list(chisq = 9), list(chisq_pval = 0.003))) {
    for (mg in list(c(0, 100), c(100, 0))) {
      d <- data.frame(study_id = "a", n_exp = 60, n_nexp = 40, n_cases = mg[1], n_controls = mg[2])
      d[[names(cfg)]] <- cfg[[1]]
      s <- .k3_sum(d, "or")
      lab <- paste(names(cfg), cfg[[1]], mg[1])
      expect_true(is.na(s$es_crude), info = lab)
      expect_match(s$flags_crude, "beside an empty margin of the 2x2 table", fixed = TRUE, info = lab)
      expect_match(s$flags_crude, "phi is not defined", fixed = TRUE, info = lab)
      expect_match(s$flags_crude, "set to missing", fixed = TRUE, info = lab)
    }
  }
  # the margins of the table the route rebuilds (the rule of the margins): n_controls = 0 written
  # without n_cases is the same empty margin
  dc <- data.frame(study_id = "a", phi = 0.3, n_exp = 60, n_nexp = 40, n_controls = 0)
  expect_match(.k3_iv(dc, "or"), "[INVALID] 'phi' = 0.3 beside an empty margin", fixed = TRUE)
  # and a total of a trial with more groups (150) beside groups of 60 and 40: the bound is that of the
  # table of 100, sqrt(0.31 x 0.4 / (0.69 x 0.6)) = 0.547, not that of 150 (0.625)
  d3 <- data.frame(study_id = "a", phi = 0.58, n_exp = 60, n_nexp = 40, n_cases = 31, n_sample = 150)
  expect_match(.k3_iv(d3, "or"), "max phi = 0.547 at n_exp = 60, n_cases = 31, a table of 100", fixed = TRUE)
  # a phi of 0 (or a chi-square of 0) beside an empty margin is what such a table gives: no message
  d0 <- data.frame(study_id = "a", n_exp = 60, n_nexp = 40, n_cases = 0, n_controls = 100, phi = 0)
  expect_false(grepl("empty margin", .k3_iv(d0, "or"), fixed = TRUE))
  # under correct_inputs = FALSE the value is named and kept
  d <- data.frame(study_id = "a", phi = 0.3, n_exp = 60, n_nexp = 40, n_cases = 0, n_controls = 100)
  iv <- .k3_iv(d, "or", correct_inputs = FALSE)
  expect_match(iv, "beside an empty margin", fixed = TRUE)
  expect_false(grepl("set to missing", iv, fixed = TRUE))
})

test_that("hE-09: the message on a group of one says what the endpoint row becomes", {
  d <- data.frame(study_id = "a", n_exp = 1, n_nexp = 20, mean_exp = 10, mean_nexp = 8, mean_sd_nexp = 2.5)
  iv <- .k3_iv(d, "g")
  # (second correction round, gC-03: the message names the input only, what the row becomes
  # depends on the route and was false on the pooled-SD and Glass routes; lot 3 of 2.0.2, yG-04 and
  # the maintainer's answer A of 2026-12-02: the SD sentence only beside a dispersion or a paired
  # statistic of the group, so a mean alone gives the note on a group of one participant)
  expect_match(iv, "[UNUSUAL] n_exp = 1: a group of a single participant - verify the group size", fixed = TRUE)
  expect_false(grepl("has no standard error", iv, fixed = TRUE))
  # the SMD of such a row (an SD typed for the single participant has weight n - 1 = 0): (10 - 8) / 2.5
  d$mean_sd_exp <- 7
  expect_equal(.k3_sum(d, "d")$es_crude, 0.8, tolerance = 1e-10)
  # that SD typed for the group of one brings the SD sentence
  expect_match(.k3_iv(d, "g"), "[INVALID] n_exp = 1: the SD of a single participant is undefined (df = 0) - verify the group size",
               fixed = TRUE)
})

test_that("hE-09 (K6 handoff 3): with two groups of one participant the message says that no SMD can be computed", {
  d2 <- data.frame(study_id = "a", n_exp = 1, n_nexp = 1, mean_exp = 10, mean_nexp = 8, mean_sd_exp = 2,
                   mean_sd_nexp = 2.5)
  for (m in c("d", "g", "md")) {
    s <- .k3_sum(d2, m)
    expect_true(is.na(s$es_crude), info = m)
    # (gC-03: the message names the input only, on both groups)
    expect_match(s$flags_crude, "n_exp = 1: the SD of a single participant is undefined (df = 0) - verify the group size",
                 fixed = TRUE, info = m)
    expect_match(s$flags_crude, "n_nexp = 1: the SD of a single participant is undefined (df = 0) - verify the group size",
                 fixed = TRUE, info = m)
    expect_false(grepl("standardized by the SD of the other group alone", s$flags_crude, fixed = TRUE), info = m)
  }
  # one group of one participant, its SD cell blank: the SMD is (10 - 8) / 2.5
  d1 <- data.frame(study_id = "a", n_exp = 1, n_nexp = 20, mean_exp = 10, mean_nexp = 8, mean_sd_nexp = 2.5)
  s1 <- .k3_sum(d1, "d")
  expect_equal(s1$es_crude, 0.8, tolerance = 1e-10)
  # (lot 3 of 2.0.2, answer A: no dispersion of the group of one on the row, so the note on its size)
  expect_match(s1$flags_crude, "[UNUSUAL] n_exp = 1: a group of a single participant", fixed = TRUE)
})

test_that("hG-05: a reliability coefficient of 1 entered with its standard error has only the message on the value 1", {
  d <- data.frame(study_id = c("a", "b"), omega = c(1, 0.9), omega_se = c(0.01, 0.02), n_sample = 100, n_items = 10)
  f <- .k3_sum(d, "omega")$flags_crude[1]
  expect_match(f, "'omega' = 1 exactly", fixed = TRUE)
  expect_false(grepl("keeps its estimate", f, fixed = TRUE))
  expect_false(grepl("omega_se_source = 'closed_form'", f, fixed = TRUE))
  da <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(1, 0.9), cronbach_alpha_se = c(0.01, 0.02),
                   n_sample = 100, n_items = 10)
  fa <- .k3_sum(da, "alpha", alpha_se_source = "reported")$flags_crude[1]
  expect_false(grepl("keeps its estimate", fa, fixed = TRUE))
  di <- data.frame(study_id = c("a", "b"), icc = c(1, 0.9), icc_se = c(0.01, 0.02), n_measurements = 2)
  fi <- .k3_sum(di, "icc")$flags_crude[1]
  expect_false(grepl("keeps its estimate", fi, fixed = TRUE))
  # the note stays on a bare coefficient below 1
  db <- data.frame(study_id = c("a", "b"), omega = c(0.9, 0.85), n_sample = 100, n_items = 10)
  expect_match(.k3_sum(db, "omega")$flags_crude[1], "keeps its estimate", fixed = TRUE)
})

test_that("hG-06: the size checks of a reliability interval read only an interval the route uses", {
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(0.90, 0.85), cronbach_alpha_ci_lo = c(0.80, NA),
                  cronbach_alpha_ci_up = c(1.00, NA), n_sample = 100, n_items = 10)
  s <- .k3_sum(d, "alpha")
  expect_identical(s$se_source_crude[1], "closed_form")
  expect_false(grepl("Kept and delta-mapped", s$flags_crude[1], fixed = TRUE))
  d2 <- transform(d, cronbach_alpha_ci_lo = c(0.901, NA), cronbach_alpha_ci_up = c(0.902, NA))
  expect_false(grepl("sets the row's weight", .k3_sum(d2, "alpha")$flags_crude[1], fixed = TRUE))
  # an interval the route uses is still read: 0.9 [0.5, 0.99] at n = 100, narrower half-width
  # 0.09 / 1.96 = 0.046 against 3 (1 - 0.9) / sqrt(98) = 0.030
  d3 <- transform(d, cronbach_alpha_ci_lo = c(0.5, NA), cronbach_alpha_ci_up = c(0.99, NA))
  s3 <- .k3_sum(d3, "alpha")
  expect_identical(s3$se_source_crude[1], "reported_ci")
  expect_match(s3$flags_crude[1], "Kept and delta-mapped", fixed = TRUE)
})

test_that("hG-08: under measure = 'sem' a SEM without a standard error is named with what it lacks", {
  run1 <- function(d, ...) .k3_sum(d, "sem", ...)$flags_crude[1]
  expect_match(run1(data.frame(study_id = c("a", "b"), sem = c(2.1, 2.0), n_sample = c(NA, 100))),
               "'sem' gives a SEM without a standard error: 'n_sample' is missing", fixed = TRUE)
  expect_match(run1(data.frame(study_id = c("a", "b"), sem = c(2.1, 2.0), n_sample = 100, n_measurements = c(1, 2)),
                    sem_df = "nk"),
               "'n_measurements' = 1 leaves no degree of freedom under sem_df = 'nk'", fixed = TRUE)
  expect_match(run1(data.frame(study_id = "a", sd_diff = 4, n_sample = 1)),
               "'sd_diff' gives a SEM without a standard error: 'n_sample' = 1 leaves no degree of freedom", fixed = TRUE)
  expect_match(run1(data.frame(study_id = "a", sdc = 8, sdc_level = 95, n_sample = 1)),
               "'sdc' gives a SEM without a standard error", fixed = TRUE)
  expect_match(run1(data.frame(study_id = "a", loa_lo = -4, loa_up = 6, n_sample = 1)),
               "'loa_lo' gives a SEM without a standard error", fixed = TRUE)
  expect_match(run1(data.frame(study_id = "a", scale_sd = 10, icc = 0.8)),
               "'scale_sd' gives a SEM without a standard error: 'n_sample' is missing", fixed = TRUE)
  # an interval the SEM route does not read (one bound), replaced by the degrees of freedom
  s <- .k3_sum(data.frame(study_id = "a", sem = 2.1, sem_ci_lo = 1.8, n_sample = 100), "sem")
  expect_identical(s$se_source_crude, "df")
  expect_match(s$flags_crude, "'sem' reported with one confidence bound only", fixed = TRUE)
  # a SEM with its sample size: no note
  expect_identical(run1(data.frame(study_id = "a", sem = 2.1, n_sample = 100)), "")
})

test_that("hG-09: a reliability entered as a user value on the raw scale is read by the reliability checks", {
  base <- data.frame(study_id = c("a", "b", "c"), user_es_original_measure_crude = "alpha", n_sample = 100, n_items = 10)
  f <- function(es, se) .k3_sum(transform(base, user_es_crude = es, user_se_crude = se), "alpha",
                                alpha_to_es = "raw")$flags_crude[1]
  expect_match(f(c(-0.3, 0.85, 0.80), c(0.05, 0.02, 0.025)), "Negative alpha: 'user_es_crude' = -0.3", fixed = TRUE)
  # SE 0.001 at alpha 0.9, n 100, k 10: the closed form (1 - 0.9) sqrt(20 / (9 x 98)) = 0.01506
  expect_match(f(c(0.90, 0.85, 0.80), c(0.001, 0.02, 0.025)), "'user_se_crude' gives a standard error 0.066 times",
               fixed = TRUE)
  # SE 0.5 above the ceiling 3 (1 - 0.9) / sqrt(98) = 0.0303
  expect_match(f(c(0.90, 0.85, 0.80), c(0.5, 0.02, 0.025)), "'user_se_crude' = 0.5 is above the ceiling", fixed = TRUE)
  # the same coefficient to 3 decimals in two studies
  expect_match(f(c(0.873, 0.873, 0.80), c(0.02, 0.02, 0.025)), "Same 'user_es_crude' (0.873)", fixed = TRUE)
  # the native column gives the same message on the same numbers
  dn <- data.frame(study_id = c("a", "b", "c"), cronbach_alpha = c(-0.3, 0.85, 0.80),
                   cronbach_alpha_se = c(0.05, 0.02, 0.025), n_sample = 100, n_items = 10)
  expect_match(.k3_sum(dn, "alpha", alpha_to_es = "raw")$flags_crude[1], "Negative alpha: 'cronbach_alpha' = -0.3",
               fixed = TRUE)
  # on the Bonett scale the user value is refused, and no reliability check reads it
  sb <- .k3_sum(transform(base, user_es_crude = c(-0.3, 0.85, 0.80), user_se_crude = c(0.05, 0.02, 0.025)), "alpha")
  expect_false(grepl("Negative alpha", sb$flags_crude[1], fixed = TRUE))
})

test_that("hH-05, hX-04: flag_options without names or with a negative threshold is said, and the default is used", {
  dd <- data.frame(study_id = c("a", "b"), cohen_d = c(0.5, 4), n_exp = 20, n_nexp = 20)
  for (fo in list(7, "x", list(5), c(3, 4))) {
    expect_true(any(grepl("flag_options takes named options", .k3_warn(convert_df(dd, measure = "g", verbose = FALSE,
                                                                                  flag_options = fo)))),
                info = deparse(fo))
  }
  obj <- suppressWarnings(convert_df(dd, measure = "g", verbose = FALSE))
  expect_true(any(grepl("flag_options takes named options", .k3_warn(summary(obj, flag_options = 7)))))
  w <- .k3_warn(o2 <- convert_df(dd, measure = "g", verbose = FALSE, flag_options = list(smd_max = -1)))
  expect_true(any(grepl("flag_options threshold(s) below 0: 'smd_max' = -1", w, fixed = TRUE)))
  # the default smd_max of 3 is used: the d of 0.5 is not called large, the g of about 3.9 is
  f <- suppressWarnings(summary(o2))$flags_crude
  expect_false(grepl("Large SMD", f[1], fixed = TRUE))
  expect_match(f[2], "Large SMD", fixed = TRUE)
  expect_true(any(grepl("below 0", .k3_warn(summary(obj, flag_options = list(n_min = -5))), fixed = TRUE)))
})

test_that("hX-11: flag_group naming a column absent from the data is said once", {
  set.seed(1)
  dat <- data.frame(study_id = paste0("s", 1:16), pool = rep(c("p", "q"), each = 8),
                    cohen_d = c(stats::rnorm(8, 1, .05), stats::rnorm(8, -1, .05)), n_exp = 50, n_nexp = 50)
  for (fg in c("Pool", "zzz")) {
    w <- .k3_warn(summary(convert_df(dat, measure = "d", verbose = FALSE, flag_options = list(flag_group = fg))))
    expect_identical(sum(grepl("flag_group names column(s) absent from the data", w, fixed = TRUE)), 1L, info = fg)
    expect_true(any(grepl(paste0("'", fg, "'"), w, fixed = TRUE)), info = fg)
  }
  w <- .k3_warn(convert_df(dat, measure = "d", verbose = FALSE, flag_options = list(flag_group = "pool")))
  expect_false(any(grepl("flag_group", w, fixed = TRUE)))
  w <- .k3_warn(convert_df(dat, measure = "d", verbose = FALSE, flag_options = list(flag_group = c("pool", "zzz"))))
  expect_true(any(grepl("built from the other column(s) only", w, fixed = TRUE)))
})

test_that("hX-03, hX-04: the options of the two extraction sheets fold case and spaces, read a factor by its label, and refuse NA, a vector or a number", {
  ds <- function(...) suppressMessages(data_extraction_sheet(..., verbose = FALSE))
  si <- function(...) suppressMessages(see_input_data(..., verbose = FALSE))
  expect_identical(ds(measure = "OR"), ds(measure = "or"))
  expect_identical(ds(measure = " Alpha "), ds(measure = "alpha"))
  expect_identical(ncol(ds(measure = factor("alpha"))), ncol(ds(measure = "alpha")))
  expect_identical(ds(measure = "or", type_of_measure = "Natural+Converted"),
                   ds(measure = "or", type_of_measure = "natural+converted"))
  expect_identical(ds(measure = "md", extension = "Data.Frame"), ds(measure = "md"))
  expect_error(ds(measure = 3), "unsupported 'measure' value", fixed = TRUE)
  expect_error(ds(measure = NA), "'measure' argument", fixed = TRUE)
  expect_error(ds(measure = c("d", "g")), "'measure' argument must be a single value", fixed = TRUE)
  expect_error(ds(measure = "d", extension = NA), "'extension' argument", fixed = TRUE)
  expect_error(ds(measure = "d", extension = "xlsx"), "'extension' argument", fixed = TRUE)
  expect_error(ds(measure = "d", type_of_measure = NA), "'type_of_measure' argument", fixed = TRUE)
  expect_identical(si(measure = " All "), si(measure = "all"))
  expect_identical(si(measure = factor("md")), si(measure = "md"))
  expect_identical(si(measure = "Z", type_of_measure = "NATURAL"), si(measure = "z"))
  expect_error(si(extension = NA), "'extension' argument", fixed = TRUE)
  expect_error(si(measure = 2), "unsupported 'measure' value", fixed = TRUE)
  expect_error(see_input_data(verbose = "yes"), "'verbose' argument", fixed = TRUE)
})

test_that("hC-10: an adjusted input with exactly one residual degree of freedom is named under measure = 'g'", {
  d <- data.frame(study_id = "a", cohen_d_adj = 0.5, n_exp = 4, n_nexp = 3, n_cov_ancova = 4, cov_outcome_r = 0.5)
  s <- .k3_sum(d, "g")
  expect_true(is.na(s$es_adjusted))
  expect_match(s$flags_adjusted, "[INFO] ANCOVA residual df = 1: 'n_cov_ancova' = 4", fixed = TRUE)
  # under d the row keeps its d and gets no note
  sd <- .k3_sum(d, "d")
  expect_equal(sd$es_adjusted, 0.5)
  expect_false(grepl("residual df = 1", sd$flags_adjusted, fixed = TRUE))
  d2 <- data.frame(study_id = "a", ancova_t = 2.1, n_exp = 4, n_nexp = 3, n_cov_ancova = 4, cov_outcome_r = 0.5)
  expect_match(.k3_sum(d2, "g")$flags_adjusted, "residual df = 1", fixed = TRUE)
})

test_that("hE-11, hX-06: a group of 2 under a within-group g is named, where the row loses its estimate", {
  dp <- data.frame(study_id = "a", n_exp = 2, mean_pre_exp = 10, mean_exp = 12, mean_pre_sd_exp = 2,
                   mean_sd_exp = 2.2, r_pre_post_exp = 0.6)
  s <- .k3_sum(dp, "gw")
  expect_true(is.na(s$es_crude))
  # (second correction round, interface I-N: the note is written after the routes and opens on the
  # columns of the route, so that it routes to the crude scope)
  expect_match(s$flags_crude, "with 'n_exp' = 2 under measure = 'gw'", fixed = TRUE)
  sdw <- .k3_sum(dp, "dw")
  expect_false(is.na(sdw$es_crude))
  expect_false(grepl("'n_exp' = 2", sdw$flags_crude, fixed = TRUE))
  for (cc in list(list(mean_change_exp = 2, mean_change_sd_exp = 1.6), list(paired_t_exp = 2.5))) {
    d <- data.frame(study_id = "a", n_exp = 2, cc)
    expect_match(.k3_sum(d, "gw")$flags_crude, "'n_exp' = 2 under measure = 'gw'", fixed = TRUE)
  }
  # a within-group g of a group of 2 gives no d and no g, under every measure of its routes
  dg <- data.frame(study_id = "a", paired_g_exp = .66, n_exp = 2, paired_d_type = "change_score")
  for (m in c("dw", "gw")) {
    s <- .k3_sum(dg, m)
    expect_true(is.na(s$es_crude), info = m)
    expect_match(s$flags_crude, "'paired_g_exp' = 0.66 with 'n_exp' = 2", fixed = TRUE, info = m)
  }
  dg2 <- data.frame(study_id = "a", paired_g_exp = .66, paired_g_nexp = .15, n_exp = 60, n_nexp = 2,
                    paired_d_type = "change_score")
  expect_match(.k3_sum(dg2, "d")$flags_crude, "'paired_g_nexp' = 0.15 with 'n_nexp' = 2", fixed = TRUE)
  # the exposed group of 60 gives its dw: no note there
  expect_false(grepl("= 2:", .k3_sum(dg2, "dw")$flags_crude, fixed = TRUE))
})

test_that("hX-06 (K4 handoff): the mean changes and paired statistics of two groups with a group of 2 are named under measure = 'g'", {
  ch <- data.frame(study_id = "a", n_exp = 2, n_nexp = 60, mean_change_exp = 2, mean_change_nexp = .5,
                   mean_change_sd_exp = 3, mean_change_sd_nexp = 3)
  s <- .k3_sum(ch, "g")
  expect_true(is.na(s$es_crude))
  # (second correction round, gC-02: the note opens on the columns of the route and promises no g
  # under pool_sd = TRUE, which the paired statistics do not give)
  expect_match(s$flags_crude, "with 'n_exp' = 2 under measure = 'g': each group is corrected by Hedges' J(n - 1)",
               fixed = TRUE)
  # under d the row keeps its d (each group standardized by its own change SD, then d_rm at the
  # default r of 0.8): (2 / 3 - 0.5 / 3) x sqrt(2 (1 - 0.8)), no note
  sd <- .k3_sum(ch, "d")
  expect_equal(sd$es_crude, (2 / 3 - 0.5 / 3) * sqrt(2 * (1 - 0.8)), tolerance = 1e-10)
  expect_false(grepl("'n_exp' = 2 under", sd$flags_crude, fixed = TRUE))
  # the other group, and the paired statistics
  for (cc in list(list(paired_t_exp = 4.2, paired_t_nexp = 1.1), list(paired_f_exp = 17.6, paired_f_nexp = 1.2),
                  list(paired_d_exp = .67, paired_d_nexp = .15, paired_d_type = "change_score"))) {
    d <- data.frame(study_id = "a", n_exp = 40, n_nexp = 2, cc)
    s <- .k3_sum(d, "g")
    expect_true(is.na(s$es_crude), info = names(cc)[1])
    expect_match(s$flags_crude, "with 'n_nexp' = 2 under measure = 'g'", fixed = TRUE, info = names(cc)[1])
  }
  # groups of 3: a g, no note
  expect_false(grepl("= 2 under", .k3_sum(transform(ch, n_exp = 3), "g")$flags_crude, fixed = TRUE))
})

test_that("hF-07: a 2x2 table with an empty cell is named under measure = 'z', and only there", {
  # under r the three tables keep a tetrachoric correlation (third round of the broad audit, fH-03)
  skip_if_not_installed("mvtnorm")
  forms <- list(cells = data.frame(study_id = "a", n_cases_exp = 0, n_controls_exp = 20, n_cases_nexp = 10, n_controls_nexp = 10),
                sums = data.frame(study_id = "a", n_cases_exp = 0, n_exp = 20, n_cases_nexp = 10, n_nexp = 20),
                props = data.frame(study_id = "a", prop_cases_exp = 0, n_exp = 20, prop_cases_nexp = 0.5, n_nexp = 20))
  for (nm in names(forms)) {
    s <- .k3_sum(forms[[nm]], "z")
    expect_true(is.na(s$es_crude), info = nm)
    expect_match(s$flags_crude, "2x2 table with an empty cell", fixed = TRUE, info = nm)
    # these tables keep r = -1 with a standard error under r: no note there (the note is written
    # under r on the tables that lose their estimate, second correction round, gD-06)
    expect_false(is.na(.k3_sum(forms[[nm]], "r")$es_crude), info = nm)
    expect_false(grepl("empty cell", .k3_sum(forms[[nm]], "r")$flags_crude, fixed = TRUE), info = nm)
  }
  # a table without an empty cell: no note
  d <- data.frame(study_id = "a", n_cases_exp = 5, n_controls_exp = 15, n_cases_nexp = 10, n_controls_nexp = 10)
  expect_false(grepl("empty cell", .k3_sum(d, "z")$flags_crude, fixed = TRUE))
})

test_that("hX-06: the proportion of events of a group that no integer count gives is named (the sister of V33b)", {
  d <- data.frame(study_id = "a", prop_cases_exp = .4, prop_cases_nexp = .25, n_exp = 40, n_nexp = 2)
  for (m in c("r", "z", "or")) {
    expect_match(.k3_sum(d, m)$flags_crude, "Proportion not achievable for any integer count: 'prop_cases_nexp' = 0.25",
                 fixed = TRUE, info = m)
  }
  # proportions an integer count gives, printed to two decimals: no message
  ok <- data.frame(study_id = c("a", "b", "c"), prop_cases_exp = c(round(7 / 30, 2), 0.5, round(1 / 3, 2)),
                   prop_cases_nexp = c(round(13 / 31, 2), 0.25, round(2 / 7, 2)), n_exp = c(30, 2, 3), n_nexp = c(31, 4, 7))
  expect_false(any(grepl("Proportion not achievable", .k3_iv(ok, "or"), fixed = TRUE)))
})
