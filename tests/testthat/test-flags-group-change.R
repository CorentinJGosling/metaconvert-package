# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## The change of one group against its own pre/post means and SDs, in an analysis of two groups
## (.flag_group_row_r()). Under dw, gw and mdw the check of one group reads the exposed group; under the
## measures of two groups a statistic of the change of each group (a paired t or F, their p-values, the SD,
## SE, interval or p-value of a mean change, a within-group d or g) was read by no check, and its presence
## in both groups switched off the check of the two groups together (.flag_two_group_row_r()).

.gc_flags <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE), ...)))
  f <- if ("flags_crude" %in% names(s)) s$flags_crude else s$flags
  lapply(strsplit(f, "; ", fixed = TRUE), function(x) x[!is.na(x)])
}
.gc_has <- function(fl, pattern) any(grepl(pattern, fl))

# study 1: 60 and 60; the t of the exposed group needs a correlation of -3.00
.gc_s1 <- data.frame(study_id = "study 1", n_exp = 60, n_nexp = 60,
                     mean_exp = 4.9, mean_sd_exp = 0.75, mean_nexp = 2.03, mean_sd_nexp = 0.63,
                     mean_pre_exp = 1.82, mean_pre_sd_exp = 0.61, mean_pre_nexp = 1.8, mean_pre_sd_nexp = 0.58)

test_that("a paired t that no correlation gives is named with its group under g, d and md", {
  for (m in c("g", "d", "md")) {
    f <- .gc_flags(transform(.gc_s1, paired_t_exp = 12.43, paired_t_nexp = 1.21), m)[[1]]
    expect_true(.gc_has(f, paste0("^\\[DISCORDANT\\] Change statistic not compatible with the pre/post SDs of the ",
                                  "exposed group: the paired t gives an SD of the change of 1\\.92, .*allow 0\\.14 to ",
                                  "1\\.36 .*\\(implied correlation -3\\.00\\)")), label = m)
    # the rounding of the other group (1.8) leaves a correlation of -1 possible
    expect_true(.gc_has(f, "^\\[UNUSUAL\\] Pre-post correlation of -1 \\(reached only within .* in the non-exposed group"), label = m)
  }
})

test_that("one group with a statistic is enough, and each kind of statistic is read", {
  one <- list(paired_t_nexp = 0.9, paired_f_nexp = 0.81, mean_change_sd_nexp = 1.9, mean_change_se_nexp = 0.25,
              paired_t_pval_nexp = 0.37, paired_f_pval_nexp = 0.37)
  for (k in names(one)) {
    d <- .gc_s1
    d[[k]] <- one[[k]]
    if (grepl("mean_change", k)) d$mean_change_nexp <- 0.23
    f <- .gc_flags(d)[[1]]
    expect_true(.gc_has(f, "not compatible with the pre/post SDs of the non-exposed group"), label = k)
    expect_false(.gc_has(f, "of the exposed group"), label = k)
  }
  d <- transform(.gc_s1, mean_change_nexp = 0.23, mean_change_ci_lo_nexp = -0.27, mean_change_ci_up_nexp = 0.73)
  expect_true(.gc_has(.gc_flags(d)[[1]], "SDs of the non-exposed group: the confidence interval of the change"))
})

test_that("the statistics of each group no longer switch off the check of the two groups", {
  d <- transform(.gc_s1, anova_f_change = 64.21)
  two <- "pre/post SDs of the two groups: 'anova_f_change' .*\\(implied correlation -3\\.60\\)"
  expect_true(.gc_has(.gc_flags(d)[[1]], two))
  expect_true(.gc_has(.gc_flags(transform(d, paired_t_exp = 12.43, paired_t_nexp = 1.21))[[1]], two))
  # and a correct t in each group does not hide a wrong F
  ok <- transform(d, paired_t_exp = 30.0, paired_t_nexp = 3.5)
  f <- .gc_flags(ok)[[1]]
  expect_true(.gc_has(f, two))
  expect_false(.gc_has(f, "not compatible with the pre/post SDs of the (non-)?exposed group"))
})

test_that("the check stays silent on statistics the means and SDs give back", {
  # SD of the change at r = 0.60 and 0.70, the t it gives, and its SE
  sc <- function(a, b, r) sqrt(a^2 + b^2 - 2 * r * a * b)
  s_e <- sc(0.61, 0.75, 0.6); s_n <- sc(0.58, 0.63, 0.7)
  rows <- list(
    transform(.gc_s1, paired_t_exp = round(3.08 * sqrt(60) / s_e, 2), paired_t_nexp = round(0.23 * sqrt(60) / s_n, 2)),
    transform(.gc_s1, mean_change_exp = 3.08, mean_change_nexp = 0.23, mean_change_sd_exp = round(s_e, 2),
              mean_change_sd_nexp = round(s_n, 2)),
    transform(.gc_s1, mean_change_exp = 3.08, mean_change_nexp = 0.23, mean_change_se_exp = round(s_e / sqrt(60), 3),
              mean_change_se_nexp = round(s_n / sqrt(60), 3)))
  for (d in rows) {
    f <- .gc_flags(d)[[1]]
    expect_false(.gc_has(f, "(non-)?exposed group: |in the (non-)?exposed group, from its own data"))
  }
})

test_that("the SE of a change adjusted for the baseline is not read as an impossible one", {
  # the SE of a least-squares mean change is that of a residual SD, s1 sqrt(1 - r^2), below the smallest SD of
  # the change these SDs allow (|4 - 8| = 4 here)
  d <- data.frame(study_id = "study 2", n_exp = 25, n_nexp = 25, mean_pre_exp = 20, mean_pre_sd_exp = 4,
                  mean_exp = 26, mean_sd_exp = 8, mean_pre_nexp = 20.1, mean_pre_sd_nexp = 4.1, mean_nexp = 22.3,
                  mean_sd_nexp = 8.2, mean_change_exp = 6, mean_change_nexp = 2.2)
  res <- 8 * sqrt(1 - 0.9^2) / 5                       # 0.70, an SD of the change of 3.49
  f <- .gc_flags(transform(d, mean_change_se_exp = round(res, 2), mean_change_se_nexp = round(res, 2)))[[1]]
  expect_false(.gc_has(f, "exposed group: |exposed group, from its own data"))
  # an SE far below any residual SD is still named
  f <- .gc_flags(transform(d, mean_change_se_exp = 0.05, mean_change_se_nexp = 0.7))[[1]]
  expect_true(.gc_has(f, "not compatible with the pre/post SDs of the exposed group: the standard error of the change"))
})

test_that("a correlation at the upper end of r_row_range is noted, and flagged beyond what the sample allows", {
  # study 3: 27.87 (9.03) to 27.37 (8.58), n = 30, p = .016: a correlation of 0.99
  s3 <- data.frame(study_id = "study 3", n_exp = 30, n_nexp = 30, mean_pre_exp = 27.87, mean_pre_sd_exp = 9.03,
                   mean_exp = 27.37, mean_sd_exp = 8.58, paired_t_pval_exp = 0.016, mean_pre_nexp = 27.1,
                   mean_pre_sd_nexp = 8.9, mean_nexp = 26.2, mean_sd_nexp = 8.7)
  note <- "^\\[INFO\\] Pre-post correlation of 0\\.99 in the exposed group, from its own data \\(pre/post SDs and the p-value of the paired t\\)"
  expect_true(.gc_has(.gc_flags(s3)[[1]], note))
  # the correlation entered by the user is the row's own: nothing to say
  expect_false(.gc_has(.gc_flags(transform(s3, r_pre_post_exp = 0.99))[[1]], "in the exposed group, from its own data"))
  # a lower upper limit makes it unusual
  f <- .gc_flags(s3, flag_options = list(r_row_range = c(0, 0.90)))[[1]]
  expect_true(.gc_has(f, "^\\[UNUSUAL\\] Pre-post correlation of 0\\.99 in the exposed group.* above what a sample of 30 gives for a true correlation of 0\\.9 or less"))
  # an ordinary correlation raises nothing
  expect_false(.gc_has(.gc_flags(transform(s3, paired_t_pval_exp = 0.45))[[1]], "in the exposed group, from its own data"))
})

test_that("the estimates do not depend on the check, and the adjusted scope does not carry it", {
  d <- transform(.gc_s1, paired_t_exp = 12.43, paired_t_nexp = 1.21, ancova_f = 12, cov_outcome_r = 0.5, n_cov_ancova = 1)
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = "g", verbose = FALSE))))
  expect_equal(s$es_crude, 4.117, tolerance = 1e-3)
  expect_false(grepl("exposed group: the paired t", s$flags_adjusted))
  l <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = "g", verbose = FALSE, format_adjusted = "long"))))
  expect_identical(grepl("exposed group: the paired t", l$flags), !(l$adjusted_input %in% TRUE))
})
