# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

# AUDIT-2026-09-07, fix plan item 8: diagnostics that fired on correct data, and two
# summary() guards. Every assertion below fails on the pre-fix tree.
#
# - A6 took its t df from n_sample, so a legitimate multi-arm total (V15) made the
#   package flag its own d/g interval as inconsistent; its small-n gates were one
#   step tighter than the routes' own (n_exp = 2, N = 4, an arm of 2 in the md band).
# - format_adjusted = "long" ran every cross-row check on ONE pool mixing crude and
#   adjusted estimates: Category H fired on 100% of rows, D1 outliers were masked.
# - .validate_flag_options() rejected a numeric outlier_min_deviation (default NULL)
#   and every infinite threshold, incl. the documented direction_conflict_lone_pct = Inf.
# - A typo in `hierarchy` was silently ignored (a different route selected) and a
#   repeated token crashed summary() with "subscript out of bounds".

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.smry <- function(df, measure, ..., flag_options = NULL, format_adjusted = "wide") {
  as.data.frame(.quiet(summary(.quiet(convert_df(df, measure = measure, verbose = FALSE,
                                                 format_adjusted = format_adjusted, ...)),
                               flags = TRUE, flag_options = flag_options)))
}

# ---- A6 ----------------------------------------------------------------------------
test_that("A6 expects the arm-size df, not n_sample's, and accepts the routes' smallest n", {
  base <- data.frame(study_id = "S", n_exp = 5, n_nexp = 5, mean_exp = 5, mean_nexp = 3,
                     mean_sd_exp = 2, mean_sd_nexp = 2)
  for (m in c("g", "d")) {
    s0 <- .smry(base, m)
    s1 <- .smry(cbind(base, n_sample = 100), m)
    expect_equal(s1$es_ci_up_crude - s1$es_ci_lo_crude, s0$es_ci_up_crude - s0$es_ci_lo_crude)
    expect_false(grepl("CI width inconsistent", s0$flags_crude), info = m)
    expect_false(grepl("CI width inconsistent", s1$flags_crude), info = m)
    expect_true(grepl("Sample size mismatch", s1$flags_crude), info = m)   # V15 still there
  }
  # N = 4: the route builds qt(.975, 2); A6 must not compare against qnorm
  tiny <- data.frame(study_id = "S", n_exp = 2, n_nexp = 2, mean_exp = 10, mean_sd_exp = 1,
                     mean_nexp = 12, mean_sd_nexp = 1)
  expect_false(grepl("CI width inconsistent", .smry(tiny, "g")$flags_crude))
  # md with an arm of 2 is inside the documented Welch band
  md2 <- data.frame(study_id = "S", n_exp = 80, n_nexp = 2, mean_exp = 10, mean_sd_exp = 3,
                    mean_nexp = 12, mean_sd_nexp = 3)
  expect_false(grepl("CI width inconsistent", .smry(md2, "md")$flags_crude))
  # within-subject at n_exp = 2: qt(.975, 1)
  w2 <- data.frame(study_id = "S", n_exp = 2, mean_pre_exp = 50, mean_exp = 55,
                   mean_pre_sd_exp = 10, mean_sd_exp = 12, r_pre_post_exp = 0.5)
  expect_false(grepl("CI width inconsistent", .smry(w2, "dw")$flags_crude))
  expect_false(grepl("CI width inconsistent", .smry(w2, "mdw")$flags_crude))
  # and a genuinely wrong user CI is still caught
  bad <- data.frame(study_id = "S", user_es_original_measure_crude = "d", user_es_crude = 0.5,
                    user_se_crude = 0.2, user_ci_lo_crude = 0.3, user_ci_up_crude = 0.7,
                    n_exp = 50, n_nexp = 50)
  expect_true(grepl("CI width inconsistent", .smry(bad, "d")$flags_crude))
})

# ---- long format ---------------------------------------------------------------------
test_that("format_adjusted = 'long' runs the cross-row checks within each estimation scope", {
  d <- data.frame(study_id = c("A", "B", "C"), n_exp = c(30, 40, 50), n_nexp = c(30, 40, 50),
                  mean_exp = c(5, 6, 7), mean_nexp = c(4, 5, 6), mean_sd_exp = 1, mean_sd_nexp = 1,
                  cohen_d_adj = c(0.9, 0.8, 0.7), n_cov_ancova = 2, cov_outcome_r = 0.5)
  wide <- .smry(d, "g")
  long <- .smry(d, "g", format_adjusted = "long")
  expect_equal(nrow(long), 6)
  expect_false(any(grepl("Duplicate study_id", wide$flags_crude)))
  expect_false(any(grepl("Duplicate study_id", long$flags)))

  # a genuine crude outlier is reported in both formats
  k <- 8
  d2 <- data.frame(study_id = paste0("S", 1:k), n_exp = 40, n_nexp = 40,
                   mean_exp = c(1.789, seq(0.199, 0.248, length.out = k - 1)), mean_nexp = 0,
                   mean_sd_exp = 1, mean_sd_nexp = 1,
                   cohen_d_adj = 2 + seq(0, 0.05, length.out = k), n_cov_ancova = 2, cov_outcome_r = 0.5)
  w2 <- .smry(d2, "g"); l2 <- .smry(d2, "g", format_adjusted = "long")
  expect_true(grepl("ES outlier", w2$flags_crude[1]))
  l2_crude_s1 <- l2[l2$study_id == "S1" & l2$adjusted_input %in% FALSE, ]
  expect_true(grepl("ES outlier", l2_crude_s1$flags))
  # a genuine duplicate is still reported
  d3 <- rbind(d, d[1, ]); d3$study_id[4] <- "A"
  l3 <- .smry(d3, "g", format_adjusted = "long")
  expect_true(any(grepl("Duplicate study_id 'A'", l3$flags)))
  # main_es = FALSE with split_adjusted = TRUE is the same shape
  m <- as.data.frame(.quiet(summary(.quiet(convert_df(d, measure = "g", verbose = FALSE,
                                                       main_es = FALSE)), flags = TRUE)))
  expect_false(any(grepl("Duplicate study_id", m$flags)))
})

# ---- flag_options validator ------------------------------------------------------------
test_that("outlier_min_deviation and infinite thresholds reach the checks", {
  set.seed(3)
  g <- c(rnorm(19, 0.5, 0.03), 1.2)
  d <- data.frame(study_id = paste0("S", 1:20), user_es_original_measure_crude = "g",
                  user_es_crude = g, user_se_crude = 0.14, n_exp = 50, n_nexp = 50)
  expect_no_warning(v <- .validate_flag_options(list(outlier_min_deviation = 0.3)))
  expect_length(v, 0)
  expect_warning(.validate_flag_options(list(outlier_min_deviation = "nonsense")), "wrong type")
  s_def <- .smry(d, "g")
  expect_false(grepl("ES outlier", s_def$flags_crude[20]))
  s_low <- .smry(d, "g", flag_options = list(outlier_min_deviation = 0.3))
  expect_true(grepl("ES outlier", s_low$flags_crude[20]))
  # the same option through convert_df()
  s_cv <- as.data.frame(.quiet(summary(.quiet(convert_df(d, measure = "g", verbose = FALSE,
                                                          flag_options = list(outlier_min_deviation = 0.3))),
                                       flags = TRUE)))
  expect_true(grepl("ES outlier", s_cv$flags_crude[20]))

  # direction_conflict_lone_pct = Inf disables the lone tier, as documented
  d3 <- data.frame(study_id = c("pos", "neg", "null"), user_es_original_measure_crude = "g",
                   user_es_crude = c(0.99, -0.99, 0), user_se_crude = c(0.24, 0.24, 0.225),
                   n_exp = 40, n_nexp = 40)
  expect_no_warning(.validate_flag_options(list(direction_conflict_lone_pct = Inf)))
  s3 <- .smry(d3, "g")
  expect_true(any(grepl("Direction conflict", s3$flags_crude)))
  s3i <- .smry(d3, "g", flag_options = list(direction_conflict_lone_pct = Inf))
  expect_false(any(grepl("Direction conflict", s3i$flags_crude)))
})

# ---- hierarchy guard ------------------------------------------------------------------
test_that("a typo in `hierarchy` errors, and a repeated token is de-duplicated", {
  d <- data.frame(study_id = c("A", "B"), n_exp = c(30, 40), n_nexp = c(30, 40),
                  mean_exp = c(5, 6), mean_nexp = c(4, 5), mean_sd_exp = 1, mean_sd_nexp = 1,
                  student_t = c(3.9, 4.5))
  ok <- .smry(d, "g", es_selected = "hierarchy", hierarchy = "student_t > means_sd")
  expect_equal(as.character(ok$info_used_crude), c("student_t", "student_t"))
  expect_error(.quiet(summary(convert_df(d, measure = "g", verbose = FALSE,
                                         es_selected = "hierarchy", hierarchy = "studnt_t > means_sd"))),
               "studnt_t")
  expect_error(.quiet(summary(convert_df(d, measure = "g", verbose = FALSE,
                                         es_selected = "hierarchy", hierarchy = "banana > apple"))),
               "banana \\+ apple")
  expect_no_error(dup <- .smry(d, "g", es_selected = "hierarchy",
                               hierarchy = "means_sd > means_sd > student_t"))
  expect_equal(as.character(dup$info_used_crude), c("means_sd", "means_sd"))
  expect_no_error(dup2 <- .smry(d, "g", es_selected = "hierarchy", hierarchy = "student_t>student_t"))
  expect_equal(as.character(dup2$info_used_crude), c("student_t", "student_t"))
})
