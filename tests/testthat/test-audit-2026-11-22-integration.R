# The main session's own changes in the third correction round of the broad audit of 59f8bb0 (verification of
# 2026-11-22, findings f; audit/2026-11-16-audit-large/fix3/integration/CHANGES_main.md). Every block fails on
# the tree before the round (audit/2026-11-16-audit-large/verif2/tree_qh) and passes on the working copy; the
# expected values come from the native median route, not from the function corrected.
skip_on_cran()

.int_cv <- function(...) suppressWarnings(suppressMessages(convert_df(..., verbose = FALSE)))
.int_sm <- function(res) {
  out <- NULL
  invisible(utils::capture.output(out <- suppressWarnings(summary(res, flags = TRUE))))
  out
}

test_that("Q-M3-3: a group without spread has its entered mean at its value, or its SD of 0 is refused", {
  # exposed: mean 3, SD 0, quartiles 0 / 0 / 0; control 1.2 (1.5), quartiles 0 / 1 / 2, range 0 to 6; 50 / 50.
  # All the values of a group without spread are equal, its mean too: a mean of 3 beside quartiles of 0 says
  # the group has spread, so the SD of 0 is refused and the row is read by the median route.
  row <- function(m) data.frame(study_id = "S", n_exp = 50, n_nexp = 50, mean_exp = m, mean_sd_exp = 0,
                                q1_exp = 0, med_exp = 0, q3_exp = 0, mean_nexp = 1.2, mean_sd_nexp = 1.5,
                                q1_nexp = 0, med_nexp = 1, q3_nexp = 2, min_nexp = 0, max_nexp = 6)
  g_med <- suppressWarnings(es_from_med_quarts(q1_exp = 0, med_exp = 0, q3_exp = 0, n_exp = 50,
                                               q1_nexp = 0, med_nexp = 1, q3_nexp = 2, n_nexp = 50))$g
  s3 <- .int_sm(.int_cv(row(3), measure = "g"))
  expect_match(s3$flags_crude, "[INVALID] Zero SD: 'mean_sd_exp' = 0", fixed = TRUE)
  expect_false(grepl("a group without spread", s3$flags_crude, fixed = TRUE))
  expect_equal(s3$es_crude, g_med, tolerance = 1e-8)
  expect_identical(s3$info_used_crude, "med_quarts")
  # a mean printed 0.04 is not 0 either (half a unit of its last decimal is 0.005)
  expect_match(.int_sm(.int_cv(row(0.04), measure = "g"))$flags_crude, "[INVALID] Zero SD", fixed = TRUE)
  # a true group without spread (mean 0) keeps its SD of 0 with the note (Q-L2-1, gE-07)
  s0 <- .int_sm(.int_cv(row(0), measure = "g"))
  expect_match(s0$flags_crude, "'mean_sd_exp' = 0 beside equal quartiles", fixed = TRUE)
  # pool_arms() reads the same rule: under split the SD of 0 of the first arm is read as missing and named
  d <- function(m) data.frame(study_id = "S", ps = "exp", n_exp = c(50, 40), mean_exp = c(m, 2),
                              mean_sd_exp = c(0, 1.4), q1_exp = c(0, NA), med_exp = c(0, NA), q3_exp = c(0, NA),
                              n_nexp = 50, mean_nexp = 1.2, mean_sd_nexp = 1.5)
  w <- character(0)
  p3 <- withCallingHandlers(pool_arms(d(3), "study_id", "ps", method = "split"),
                            warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_true(is.na(p3$mean_sd_exp[1]))
  expect_true(any(grepl("'mean_sd_exp' = 0 (row 1)", w, fixed = TRUE)))
  p0 <- suppressWarnings(pool_arms(d(0), "study_id", "ps", method = "split"))
  expect_equal(p0$mean_sd_exp[1], 0)
})
