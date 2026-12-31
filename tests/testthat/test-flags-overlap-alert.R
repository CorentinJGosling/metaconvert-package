# A low overlap between two SMDs of one row: an alert from a difference of 0.2, or when the intervals
# share less than half of their width, a note otherwise. Invented numbers.
oa_flags <- function(md, n = 30, lo_up = 0.4, measure = "g", ...) {
  # the means give d = 0.60; the value entered is 0.60 + md, with an interval of +/- lo_up
  d <- data.frame(study_id = "A", n_exp = n, n_nexp = n, mean_exp = 16, mean_sd_exp = 10, mean_nexp = 10, mean_sd_nexp = 10,
                  user_es_crude = 0.6 + md, user_ci_lo_crude = 0.6 + md - lo_up, user_ci_up_crude = 0.6 + md + lo_up,
                  user_es_original_measure_crude = measure)
  # the check of an entered SMD against its means names a difference of 0.25 first (test-flags-row-values.R)
  s <- summary(convert_df(d, measure = measure, verbose = FALSE, flag_options = list(entered_smd_gap = Inf)), flag_options = list(...))
  m <- strsplit(s$flags_crude, "; ")[[1]]
  m[grepl("CI overlap", m)]
}

test_that("a small difference is a note that gives it, a larger one an alert", {
  a <- oa_flags(0.15, lo_up = 0.5, measure = "d")
  expect_match(a, "^\\[INFO\\] Low CI overlap between min/max estimates: .* - min: means_sd, max: user_input_crude, which differ by 0.15 only$")
  b <- oa_flags(0.25, lo_up = 0.5, measure = "d")
  expect_match(b, "^\\[DISCORDANT\\] Low CI overlap")
  expect_no_match(b, "which differ by")
})

test_that("intervals that share less than half of their width are an alert whatever the difference", {
  # 400 participants in each group: an SE of 0.07, and a difference of 0.15
  a <- oa_flags(0.15, n = 400, lo_up = 0.142, measure = "d")
  expect_match(a, "^\\[DISCORDANT\\] Low CI overlap")
})

test_that("overlap_alert_diff_smd sets the difference, and 0 makes every low overlap an alert", {
  expect_match(oa_flags(0.15, lo_up = 0.5, measure = "d", overlap_alert_diff_smd = 0), "^\\[DISCORDANT\\]")
  expect_match(oa_flags(0.25, lo_up = 0.5, measure = "d", overlap_alert_diff_smd = 0.3), "^\\[INFO\\]")
  expect_length(oa_flags(0.05, lo_up = 0.5, measure = "d"), 0)
})
