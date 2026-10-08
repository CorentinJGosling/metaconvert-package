## summary() names where each reliability or SEM standard error came from (audit
## 2026-09-27, A-2): se_source is the *_se_source of the route the row ended with
## (closed_form or df, reported_se, reported_ci, user_input). A COSMIN review has to
## say which rows carry a closed-form SE and which a reported one; the column existed
## only inside the convert_df() object before. Other measures get no such column.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.alpha3 <- function() {
  data.frame(study_id = c("a", "b", "c", "d"), cronbach_alpha = c(0.80, 0.82, 0.85, 0.84),
             n_sample = c(100, 100, 100, NA), n_items = 10,
             cronbach_alpha_se = c(NA, 0.02, NA, NA),
             cronbach_alpha_ci_lo = c(NA, NA, 0.80, NA), cronbach_alpha_ci_up = c(NA, NA, 0.90, NA))
}

test_that("se_source follows the route's SE provenance, in the wide and long formats", {
  s <- .q(summary(.q(convert_df(.alpha3(), measure = "alpha", verbose = FALSE))))
  expect_equal(s$se_source_crude, c("closed_form", "reported_se", "reported_ci", NA))
  expect_true(all(is.na(s$se_source_adjusted)))
  # placed beside info_used
  expect_equal(which(names(s) == "se_source_crude"), which(names(s) == "info_used_crude") + 1L)
  l <- .q(summary(.q(convert_df(.alpha3(), measure = "alpha", verbose = FALSE,
                                format_adjusted = "long"))))
  expect_equal(l$se_source, c("closed_form", "reported_se", "reported_ci", NA))
  u <- .q(summary(.q(convert_df(.alpha3(), measure = "alpha", verbose = FALSE,
                                split_adjusted = FALSE))))
  expect_equal(u$se_source, c("closed_form", "reported_se", "reported_ci", NA))
})

test_that("se_source is read per route under main_es = FALSE, and after a minimum selection", {
  d <- data.frame(study_id = c("a", "b"), sem = c(2, 1.9), n_sample = 100, scale_sd = c(NA, 5),
                  cronbach_alpha = c(NA, 0.8), n_items = 10, sem_se = c(NA, 0.1))
  r <- .q(summary(.q(convert_df(d, measure = "sem", verbose = FALSE, main_es = FALSE,
                                split_adjusted = FALSE))))
  expect_equal(r$info_used, c("sem", "sem", "sd_alpha"))
  expect_equal(r$se_source, c("df", "reported_se", "df"))
  m <- .q(summary(.q(convert_df(d, measure = "sem", verbose = FALSE, es_selected = "maximum",
                                hierarchy = "sem > sd_alpha", split_adjusted = FALSE))))
  expect_equal(m$info_used, c("sem", "sd_alpha"))
  expect_equal(m$se_source, c("df", "df"))
})

test_that("a user-input row is labelled user_input, and non-reliability measures have no column", {
  d <- data.frame(study_id = c("a", "b"), omega = c(0.85, NA), omega_se = c(0.02, NA),
                  user_es_crude = c(NA, 0.88), user_se_crude = c(NA, 0.03),
                  user_es_original_measure_crude = c(NA, "omega"), n_sample = 100, n_items = 10)
  s <- .q(summary(.q(convert_df(d, measure = "omega", verbose = FALSE, omega_to_es = "raw",
                                split_adjusted = FALSE))))
  expect_equal(s$info_used, c("omega", "user_input_crude"))
  expect_equal(s$se_source, c("reported_se", "user_input"))
  g <- .q(summary(.q(convert_df(data.frame(study_id = "x", cohen_d = 0.5, n_exp = 20, n_nexp = 20),
                                measure = "d", verbose = FALSE))))
  expect_false(any(grepl("se_source", names(g))))
})
