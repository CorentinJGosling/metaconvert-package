# AUDIT-2026-09-07: the mechanical minors. Every assertion below fails on the
# pre-fix tree.

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.smry <- function(df, measure, ..., flag_options = NULL) {
  as.data.frame(.quiet(summary(.quiet(convert_df(df, measure = measure, verbose = FALSE, ...)),
                               flags = TRUE, flag_options = flag_options)))
}

test_that("negative F statistics and covariate counts are flagged", {
  d <- data.frame(study_id = "S", n_exp = 30, n_nexp = 30, ancova_f = -4, cov_outcome_r = 0.5, n_cov_ancova = 1)
  expect_true(grepl("Negative input: 'ancova_f'", .smry(d, "d")$flags_adjusted, fixed = TRUE))
  d2 <- data.frame(study_id = "S", linreg_t = 2.5, n_sample = 80, n_covariates = -3)
  s2 <- .smry(d2, "rp")
  expect_true(grepl("Negative input: 'n_covariates'", paste(s2$flags_crude, s2$flags_adjusted), fixed = TRUE))
  expect_true(is.na(es_from_md_sd(md = 4, md_sd = Inf, n_exp = 50, n_nexp = 50)$d))
})

test_that("E4 honours enable_cross_row and D2b words its message from the normalised ratio", {
  d <- data.frame(study_id = paste0("S", 1:6),
                  n_cases_exp = c(20, 25, 30, NA, NA, NA), n_controls_exp = c(80, 75, 70, NA, NA, NA),
                  n_cases_nexp = c(30, 35, 40, 15, 12, 20), n_controls_nexp = c(70, 65, 60, NA, NA, NA),
                  time_exp = c(NA, NA, NA, 500, 600, 700), time_nexp = c(NA, NA, NA, 500, 600, 700),
                  n_exp = c(100, 100, 100, NA, NA, NA), n_nexp = c(100, 100, 100, NA, NA, NA))
  d$n_cases_exp[4:6] <- c(10, 12, 14)
  on <- .smry(d, "nnt")
  off <- .smry(d, "nnt", flag_options = list(enable_cross_row = FALSE))
  expect_true(any(grepl("Mixed NNT types", on$flags_crude)))
  expect_false(any(grepl("Mixed NNT types", off$flags_crude)))
  # D2b: 10 rows at N = 100 with SE 0.40 and one at N = 40000 with SE 0.30 (15x too wide for its N)
  d2 <- data.frame(study_id = paste0("S", 1:11), md = 1, md_se = c(rep(0.40, 10), 0.30),
                   n_exp = c(rep(50, 10), 20000), n_nexp = c(rep(50, 10), 20000))
  f <- .smry(d2, "md")$flags_crude[11]
  expect_true(grepl("SE outlier", f))
  expect_true(grepl("wider than the cohort median once normalised", f))
  expect_false(grepl("tighter", f))
})

test_that("B6b is [UNUSUAL], F3 leaves recurrent-event IRRs alone, and a wide d/g SE fires", {
  perfect <- data.frame(study_id = "S", n_cases_exp = 25, n_controls_exp = 0, n_cases_nexp = 0, n_controls_nexp = 25)
  f <- .smry(perfect, "rd")$flags_crude
  expect_true(grepl("[UNUSUAL] RD CI bound outside", f, fixed = TRUE))
  expect_false(grepl("[INVALID] RD CI bound", f, fixed = TRUE))
  irr <- data.frame(study_id = "S", user_es_original_measure_crude = "irr", user_es_crude = 0.75,
                    user_se_crude = sqrt(1 / 300 + 1 / 400), n_exp = 100, n_nexp = 100)
  expect_false(grepl("SE below theoretical minimum", .smry(irr, "irr")$flags_crude))
  wide <- data.frame(study_id = "s", n_exp = 20, n_nexp = 20, user_es_crude = 0.5, user_se_crude = 1.0,
                     user_es_original_measure_crude = "g")
  expect_true(grepl("Implausibly large SE", .smry(wide, "g")$flags_crude))
})

test_that("an absent point estimate does not shrink the rounding pad, and V22 names a supplied bad value", {
  d <- data.frame(study_id = c("a", "b"), mean_exp = c(3.0, NA), mean_ci_lo_exp = 3.2, mean_ci_up_exp = 3.1,
                  mean_nexp = 2, mean_sd_nexp = 1, n_exp = 20, n_nexp = 20)
  v <- .validate_input_data(d, verbose = FALSE)
  expect_false(grepl("Inverted CI", v$issues[2]))
  expect_equal(.triplet_precision(NA_real_, 3.2, 3.1), 1L)
  a <- data.frame(study_id = "S", ancova_mean_sd_pooled = 5, cov_outcome_r = 1.2, n_exp = 20, n_nexp = 20)
  expect_true(grepl("outside \\(-1, 1\\) and cannot be used", .smry(a, "d")$flags_adjusted))
})

test_that("the reliability-pool checks are scoped to the measure analysed", {
  sheet <- data.frame(study_id = c("a", "b", "c", "d"),
                      cronbach_alpha = c(.81, .84, .79, .88), alpha_type = c("raw", "std", "raw", "raw"),
                      n_items = c(10, 10, 10, 8), n_sample = c(100, 110, 120, 130),
                      omega = c(.85, .86, .87, .88), omega_type = c("total", "hierarchical", "total", "total"),
                      omega_estimator = c("cfa_bifactor", "first_pc", "cfa_bifactor", "cfa_bifactor"),
                      icc = c(.7, .72, .74, .76), n_measurements = 2, icc_type = "consistency")
  f_icc <- paste(.smry(sheet, "icc")$flags_crude, collapse = " ")
  expect_false(grepl("omega estimand|omega estimator|alpha types|Item count", f_icc))
  f_alpha <- paste(.smry(sheet, "alpha")$flags_crude, collapse = " ")
  expect_false(grepl("omega estimand|omega estimator", f_alpha))
  expect_true(grepl("alpha types", f_alpha))
  # and the V45 / step-down notes route to the crude scope only
  s <- .smry(sheet, "alpha")
  expect_false(any(grepl("alpha types", s$flags_adjusted)))
})

test_that("md_se / mdw_se refuse an impossible pre-post correlation", {
  r <- .quiet(es_from_means_sd_pre_post(10, 14, 4, 5, 11, 12, 6, 5.5, 25, 40, 1.5, .45))
  expect_true(is.na(r$md_se))
  expect_no_warning(w <- es_from_means_sd_pre_post_single_group(50, 55, 10, 12, 20, r_pre_post_exp = 1.5))
  expect_true(is.na(w$mdw_se))
  ok <- es_from_means_sd_pre_post_single_group(50, 55, 10, 12, 20, r_pre_post_exp = 0.5)
  expect_false(is.na(ok$mdw_se))
})

test_that("variability routes honour the interval / dispersion guards", {
  a <- es_variab_from_means_ci(mean_exp = 10, mean_nexp = 8, mean_ci_lo_exp = 9, mean_ci_up_exp = 11,
                               mean_ci_lo_nexp = 7, mean_ci_up_nexp = 9, n_exp = 50, n_nexp = 60)
  b <- es_variab_from_means_ci(mean_exp = 10, mean_nexp = 8, mean_ci_lo_exp = 11, mean_ci_up_exp = 9,
                               mean_ci_lo_nexp = 7, mean_ci_up_nexp = 9, n_exp = 50, n_nexp = 60)
  expect_equal(a$logvr, b$logvr); expect_equal(a$logcvr, b$logcvr)
  z <- es_variab_from_means_sd(mean_exp = 10, mean_nexp = 8, mean_sd_exp = 0, mean_sd_nexp = 2, n_exp = 50, n_nexp = 60)
  expect_true(is.na(z$logvr))
})

test_that("an OR without a sample size still gets a d interval; a negative chi-square is refused", {
  r <- .quiet(es_from_or_se(or = 2.5, logor_se = 0.3))
  expect_false(is.na(r$d_ci_lo))
  expect_equal(r$d_ci_up - r$d_ci_lo, 2 * qnorm(.975) * r$d_se, tolerance = 1e-10)
  c1 <- .quiet(es_from_chisq(chisq = c(9.52, -9.52), n_sample = 200, n_cases = 60, n_exp = 100))
  expect_false(is.na(c1$d[1])); expect_true(is.na(c1$d[2]))
})

test_that("a blank user type with es + CI keeps its SE; a user NNT CI is not called asymmetric", {
  r <- .quiet(es_from_user_crude(user_es_original_measure_crude = NA_character_, user_es_crude = 0.5,
                                 user_ci_lo_crude = 0.1, user_ci_up_crude = 0.9,
                                 user_es_target_measure_crude = "g"))
  expect_equal(r$g_se, 0.8 / (2 * qnorm(.975)), tolerance = 1e-10)
  d <- data.frame(study_id = "S", user_es_original_measure_crude = "nnt", user_es_crude = 10,
                  user_ci_lo_crude = 6, user_ci_up_crude = 30)
  expect_false(grepl("Asymmetric CI", .smry(d, "nnt")$flags_crude))
})

test_that("omega has a raw-scale CI-escape flag, and V46 explains a closed-form row with no counts", {
  d <- data.frame(study_id = "S", omega = 0.97, omega_se = 0.02, n_sample = 20)
  f <- .smry(d, "omega", omega_to_es = "raw")$flags_crude
  expect_true(grepl("Raw-scale omega CI upper bound exceeds 1", f))
  d2 <- data.frame(study_id = c("A", "B"), omega = c(0.9, 0.85), n_sample = 200, n_items = c(NA, 10))
  s <- .smry(d2, "omega", omega_se_source = "closed_form")
  expect_true(grepl("cannot compute one for this row because 'n_items'", s$flags_crude[1], fixed = TRUE))
  expect_equal(s$flags_crude[2], "")
})

test_that("a missing n_cov_ancova on an adjusted row is read as q = 0 and said so", {
  d <- data.frame(study_id = c("A", "B"), n_exp = c(60, 40), n_nexp = c(60, 50),
                  cov_outcome_r = c(0.5, 0.6), ancova_t = c(3.5, 1.0))
  s <- .smry(d, "g")
  expect_false(anyNA(s$es_adjusted))
  expect_false(anyNA(s$es_ci_lo_adjusted))
  expect_true(all(grepl("'n_cov_ancova' not provided", s$flags_adjusted, fixed = TRUE)))
  ref <- .quiet(es_from_ancova_t(ancova_t = 3.5, cov_outcome_r = 0.5, n_cov_ancova = 0, n_exp = 60, n_nexp = 60))
  expect_equal(s$es_adjusted[1], ref$g, tolerance = 1e-10)
})

test_that("or_to_rr = 'dipietrantonj' uses a supplied case margin to pick the candidate", {
  skip_if_not_installed("estimraw")
  a <- 180; b <- 20; cc <- 140; d <- 60
  or <- (a * d) / (b * cc); se <- sqrt(1 / a + 1 / b + 1 / cc + 1 / d)
  r <- .quiet(es_from_or_ci(or = or, or_ci_lo = exp(log(or) - 1.96 * se), or_ci_up = exp(log(or) + 1.96 * se),
                            n_exp = a + b, n_nexp = cc + d, n_cases = a + cc, n_controls = b + d,
                            n_sample = a + b + cc + d, or_to_rr = "dipietrantonj"))
  expect_equal(r$logrr, log((a / (a + b)) / (cc / (cc + d))), tolerance = 0.05)
})

test_that("aggregate_df() returns the documented shape without duplicates, and survives a bad time cluster", {
  d2 <- data.frame(ID = c("S1", "S2", "S3"), value = c(.5, 1, .3), se = c(.2, .1, .4), n = c(50, 80, 20), mod = c("a", "c", "d"))
  r <- suppressWarnings(aggregate_df(d2, dependence = "outcomes", cor_unit = .6, agg_fact = "ID", es = "value",
                                     se = "se", col_sum = "n", col_fact = "mod"))
  expect_false(any(duplicated(names(r))))
  expect_true(all(c("row_index", "ID", "es", "se", "n", "mod") %in% names(r)))
  d <- data.frame(ID = c("S1", "S1", "S2", "S2"), value = c(.5, .7, 1.0, 1.4), se = c(.20, 0.0, .10, .15),
                  time_agg = c(1, 2, 1, 2))
  expect_no_error(t <- suppressWarnings(aggregate_df(d, dependence = "times", cor_unit = 0.6, agg_fact = "ID",
                                                     es = "value", se = "se")))
  expect_equal(nrow(t), 2)
  expect_false(is.na(t$es[t$ID == "S2"]))
})

test_that("cross-row flags stay out of a scope that holds no estimate, and the smd_denom note obeys verbose", {
  d <- data.frame(study_id = c("A", "A", "B"), n_exp = 30, n_nexp = 30, mean_exp = c(5, 6, 7), mean_nexp = 4,
                  mean_sd_exp = 1, mean_sd_nexp = 1)
  s <- .smry(d, "g")
  expect_true(any(grepl("Duplicate study_id", s$flags_crude)))
  expect_false(any(grepl("Duplicate study_id", s$flags_adjusted)))
  expect_no_message(convert_df(d, measure = "g", smd_denom = "glass", verbose = FALSE))
})
