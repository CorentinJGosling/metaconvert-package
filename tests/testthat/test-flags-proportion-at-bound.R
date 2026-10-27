## A proportion with no event, or with events only, entered beside its counts.
## The counts route applies the continuity correction, (0 + 0.5) / (30 + 1) = 0.016, where
## the published value is 0 with an exact interval: the two intervals overlap by half
## (52% at 0 of 30) for that reason alone, and the row was reported as discordant. The
## overlap is not read when the entered proportion is itself at the bound, events / n
## within its printed precision. An entered value that is not at the bound is another
## number than the counts give, and stays compared.

.pb_summary <- function(d) {
  obj <- suppressWarnings(suppressMessages(convert_df(d, measure = "prop", verbose = FALSE)))
  suppressWarnings(suppressMessages(as.data.frame(summary(obj, flags = TRUE))))
}
.pb_low <- "[DISCORDANT] Low CI overlap between min/max estimates"

test_that("an entered proportion at 0 or 1 is not compared with the corrected counts", {
  up0 <- 1 - 0.025^(1 / 30)            # Clopper-Pearson upper limit at 0 of 30: 0.116
  p <- data.frame(
    study_id = c("0 of 30", "30 of 30", "0 of 30, 0.05 entered", "0 of 30, 0.004 entered"),
    n_cases = c(0, 30, 0, 0), n_sample = 30, user_es_original_measure_crude = "prop",
    user_es_crude = c(0, 1, 0.05, 0.004),
    user_ci_lo_crude = c(0, round(1 - up0, 3), 0.01, 0),
    user_ci_up_crude = c(round(up0, 3), 1, 0.18, round(up0, 3)), stringsAsFactors = FALSE)
  s <- .pb_summary(p)
  expect_true(all(s$n_estimations_crude == 2))
  # the two intervals are as far apart as before: the check is what changed
  expect_equal(as.numeric(s$overlap_min_max_crude[1:2]), c(0.5213, 0.5213), tolerance = 1e-3)
  expect_false(any(grepl(.pb_low, s$flags_crude[1:2], fixed = TRUE)))
  # 0.05 where the counts say 0 of 30, and 0.004 printed to three decimals: not the bound
  expect_true(all(grepl(.pb_low, s$flags_crude[3:4], fixed = TRUE)))
  # the proportion entered in its own column beside the counts
  q <- data.frame(study_id = c("0", "1"), prop = c(0, 1), n_cases = c(0, 30), n_sample = 30)
  expect_false(any(grepl("CI overlap", .pb_summary(q)$flags_crude)))
})

test_that("the check itself: read only when the flag for a proportion at the bound is not set", {
  f <- function(same) metaConvert:::.flag_internal_consistency(
    n_estimations = 2, dispersion = 0.008, overlap = 0.52, diff_mm = 0.016,
    opts = metaConvert:::.default_flag_options(), measure = "prop",
    min_info = "user_input_crude", max_info = "prop_single_group_counts",
    min_es = 0, max_es = 0.016, min_se = 0.03, max_se = 0.023, prop_edge = TRUE,
    prop_edge_same = same)[[1]]
  expect_true(any(grepl(.pb_low, f(FALSE), fixed = TRUE)))
  expect_true(any(grepl(.pb_low, f(NULL), fixed = TRUE)))
  expect_length(f(TRUE), 0)
})
