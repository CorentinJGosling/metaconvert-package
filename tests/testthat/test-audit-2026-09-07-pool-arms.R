# AUDIT-2026-09-07 blocker 2.
#
# pool_arms(method = "pool") starts from the first row of a multi-arm group and
# overwrites the arm-suffixed families only. Every un-suffixed comparison-level
# statistic (student_t, md, or, cohen_d, chisq, pearson_r, ...) survived from arm 1
# beside the pooled n_exp, so convert_df() combined a statistic from one comparison
# with the sample size of another: g = 0.951 where the composite arm implies 1.292,
# with no warning, and a false [DISCORDANT] when the pooled means/SDs sat beside the
# stale t. The overall n_cases / n_controls margins likewise kept the first row's value
# and tripped V7 on the pooled row. Every assertion below fails on the pre-fix tree.

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.pool <- function(d, method = "pool", verbose = FALSE) {
  pool_arms(d, study_id = "study_id", pool_side = "pool_side", method = method,
            verbose = verbose)
}

set.seed(7)
a <- rnorm(30, 12.5, 3.1); b <- rnorm(25, 14.2, 2.8); ctl <- rnorm(28, 10.1, 3.0)
t1 <- as.numeric(t.test(a, ctl, var.equal = TRUE)$statistic)
t2 <- as.numeric(t.test(b, ctl, var.equal = TRUE)$statistic)

test_that("a comparison-level statistic does not survive the pooling of its arms", {
  d <- data.frame(study_id = c("S1", "S1"), pool_side = c("exp", "exp"),
                  n_exp = c(30, 25), n_nexp = c(28, 28), student_t = c(t1, t2))
  expect_warning(p <- .pool(d, verbose = TRUE), "student_t")
  expect_equal(p$n_exp, 55)
  expect_true(is.na(p$student_t))
  # nothing left to estimate: the row is empty, not wrong
  s <- .quiet(summary(convert_df(p, measure = "g", verbose = FALSE)))
  expect_true(is.na(s$es_crude))

  # ratio inputs, same shape
  d2 <- data.frame(study_id = c("S1", "S1"), pool_side = c("exp", "exp"),
                   n_exp = c(30, 25), n_nexp = c(28, 28),
                   or = c(2, 4), or_se = c(0.4, 0.4), logor_se = c(0.4, 0.4))
  p2 <- .pool(d2)
  expect_true(is.na(p2$or))
  expect_true(is.na(p2$logor_se))
  expect_equal(p2$n_exp, 55)
})

test_that("pooled means/SDs beside a stale t no longer raise a false [DISCORDANT]", {
  d <- data.frame(study_id = c("S1", "S1"), pool_side = c("exp", "exp"),
                  n_exp = c(30, 25), n_nexp = c(28, 28),
                  mean_exp = c(mean(a), mean(b)), mean_sd_exp = c(sd(a), sd(b)),
                  mean_nexp = mean(ctl), mean_sd_nexp = sd(ctl),
                  student_t = c(t1, t2))
  p <- .pool(d)
  s <- .quiet(summary(convert_df(p, measure = "g", verbose = FALSE), flags = TRUE))
  expect_equal(as.character(s$info_used_crude), "means_sd")
  expect_equal(s$n_estimations_crude, 1)
  expect_false(grepl("DISCORDANT", s$flags_crude))
  # and the estimate is the composite arm's own
  comp <- .quiet(summary(convert_df(
    data.frame(n_exp = 55, n_nexp = 28, mean_exp = mean(c(a, b)), mean_sd_exp = sd(c(a, b)),
               mean_nexp = mean(ctl), mean_sd_nexp = sd(ctl)), measure = "g", verbose = FALSE)))
  expect_equal(s$es_crude, comp$es_crude, tolerance = 1e-6)
})

test_that("the overall 2x2 margins follow the pooled cells (pool) and the divided cells (split)", {
  d <- data.frame(study_id = c("S1", "S1"), pool_side = c("exp", "exp"),
                  n_exp = c(100, 120), n_nexp = c(200, 200),
                  n_cases_exp = c(20, 25), n_controls_exp = c(80, 95),
                  n_cases_nexp = c(40, 40), n_controls_nexp = c(160, 160),
                  n_cases = c(60, 65), n_controls = c(240, 255), n_sample = c(300, 320))
  p <- .pool(d)
  expect_equal(p$n_cases, 85)
  expect_equal(p$n_controls, 335)
  expect_equal(p$n_sample, 420)
  s <- .quiet(summary(convert_df(p, measure = "or", verbose = FALSE), flags = TRUE))
  expect_false(grepl("2x2 inconsistency", s$flags_crude))
  expect_false(is.na(s$es_crude))

  sp <- .pool(d, method = "split")
  expect_equal(sp$n_cases, sp$n_cases_exp + sp$n_cases_nexp)
  expect_equal(sp$n_controls, sp$n_controls_exp + sp$n_controls_nexp)
  expect_equal(sp$n_cases, c(40, 45))
})

test_that("baseline_risk is kept when the experimental arms are pooled and recomputed when the control arms are", {
  d <- data.frame(study_id = c("S1", "S1"), pool_side = c("exp", "exp"),
                  n_exp = c(100, 120), n_nexp = c(200, 200),
                  n_cases_exp = c(20, 25), n_cases_nexp = c(40, 40), baseline_risk = 0.2)
  expect_equal(.pool(d)$baseline_risk, 0.2)
  d2 <- data.frame(study_id = c("S1", "S1"), pool_side = c("nexp", "nexp"),
                   n_exp = c(100, 100), n_nexp = c(200, 100),
                   n_cases_exp = c(20, 20), n_cases_nexp = c(40, 30), baseline_risk = 0.2)
  expect_equal(.pool(d2)$baseline_risk, 70 / 300)
})

test_that("identifiers, moderators, settings and arm-level data are untouched; pass-through rows too", {
  d <- data.frame(study_id = c("S1", "S1", "S2"), author = "A", year = 2020,
                  outcome = "o", pool_side = c("exp", "exp", NA),
                  n_exp = c(30, 25, 40), n_nexp = c(28, 28, 35),
                  mean_exp = c(12, 14, 10), mean_sd_exp = c(3, 2.8, 4),
                  mean_nexp = c(10, 10, 9.5), mean_sd_nexp = c(3, 3, 3.8),
                  reverse_means = c(TRUE, TRUE, FALSE), smd_var = "hedges_olkin",
                  student_t = c(3.1, 5.2, 0.7), cohen_d = c(0.5, 0.9, 0.1))
  p <- .pool(d)
  s1 <- p[p$study_id == "S1", ]
  s2 <- p[p$study_id == "S2", ]
  expect_equal(s1$author, "A"); expect_equal(s1$year, 2020); expect_equal(s1$outcome, "o")
  expect_true(s1$reverse_means); expect_equal(s1$smd_var, "hedges_olkin")
  expect_equal(s1$mean_nexp, 10)
  expect_true(is.na(s1$student_t)); expect_true(is.na(s1$cohen_d))
  # untouched pass-through row
  expect_equal(s2$student_t, 0.7); expect_equal(s2$cohen_d, 0.1); expect_equal(s2$n_exp, 40)
})

test_that("every registered un-suffixed input is either recomputed, a setting, or on the comparison list", {
  # The scanner: a comparison-level column added to .check_data() later must land on
  # .pool_comparison_cols() (or be excluded here on purpose), or it will silently
  # survive from arm 1 again.
  x <- data.frame(study_id = "A", n_exp = 10, n_nexp = 10)
  registered <- colnames(.quiet(.check_data(x)))
  arm <- grepl("_(exp|nexp)$", registered)
  recomputed <- c("n_sample", "n_cases", "n_controls", "baseline_risk", "baseline_rate",
                  "mean_sd_pooled", "ancova_mean_sd_pooled")
  identifiers <- c("row_id", "study_id", "author", "year", "predictor", "outcome",
                   "info_expected", "discard", "pool_side")
  settings <- c("user_es_original_measure_crude", "user_es_target_measure_crude",
                "user_es_original_measure_adj", "user_es_target_measure_adj",
                "sd_dv", "n_covariates", "sd_iv", "unit_increase_iv", "unit_type",
                "cov_outcome_r", "n_cov_ancova", "small_margin_prop", "yates_chisq",
                # whether a Mann-Whitney p-value is exact (2026-11-29): it describes the p-value,
                # a statistic of the comparison that pool_arms() sets to NA, as yates_chisq does
                "mann_whitney_pval_exact",
                # the same for a Mann-Whitney p-value of the changes (2026-12-01)
                "mann_whitney_pval_change_exact",
                # how the within-group d or g of the row was standardized: it describes
                # the arm-level values (paired_d_*, paired_g_*), which are handled by arm
                "paired_d_type",
                # how the d or g of the changes of the two groups was standardized: it describes
                # that statistic of the comparison, which pool_arms() sets to NA (2026-12-01)
                "cohen_d_change_type",
                # how many ordered categories count as improved, in both groups (2026-12-29)
                "n_cat_improved",
                # the level of the row's confidence intervals (2026-12-31)
                "ci_level",
                # the length of the period of a slope, the same for both arms (2026-12-31)
                "slope_duration",
                # the instrument and the possible range of its score (2026-11-03): the
                # same for both arms, read by the checks only
                "instrument", "score_min_possible", "score_max_possible")
  # single-sample quantities no arm pooling touches
  single_sample <- c("prop", "cronbach_alpha", "cronbach_alpha_se", "cronbach_alpha_ci_lo",
                     "cronbach_alpha_ci_up", "n_items", "n_response_categories",
                     "scale_mean", "item_min", "item_max", "omega", "omega_se", "omega_ci_lo",
                     "omega_ci_up", "omega_type", "omega_estimator", "omega_matrix", "icc", "icc_se",
                     "icc_ci_lo", "icc_ci_up", "n_measurements", "icc_type", "alpha_type",
                     # standard error of measurement (measure = "sem")
                     "sem", "sem_se", "sem_ci_lo", "sem_ci_up", "sem_basis", "sdc",
                     "sdc_level", "sdc_ci_lo", "sdc_ci_up", "sd_diff", "loa_lo", "loa_up",
                     "scale_sd",
                     # lot 3 (2026-09-28): the metric of scale_mean (V44), the n behind
                     # scale_sd (V62) and the mean retest difference of an agreement SEM
                     "scale_metric", "scale_sd_n", "retest_mean_diff")
  # summary() bookkeeping columns that .check_data() pre-allocates
  bookkeeping <- registered[grepl("^(all_info|measure|info_measure|n_estimations|es_selected|info_used|es|se|es_ci_lo|es_ci_up|min_info|min_es_value|min_es_se|min_es_ci_lo|min_es_ci_up|max_info|max_es_value|max_es_se|max_es_ci_lo|max_es_ci_up|diff_min_max|overlap_min_max|dispersion_es|adjusted_input)(_crude|_adjusted)?$", registered)]
  unsuffixed <- registered[!arm & !grepl("^reverse_", registered)]
  remaining <- setdiff(unsuffixed, c(recomputed, identifiers, settings, single_sample, bookkeeping))
  expect_setequal(remaining, .pool_comparison_cols())
})
