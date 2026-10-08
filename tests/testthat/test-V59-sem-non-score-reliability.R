## V59: SD x sqrt(1 - rho) is the SEM of the observed score only when rho is that score's
## reliability. An ordinal (polychoric) alpha or omega, omega_hierarchical,
## omega_hierarchical_subscale and the asymptotic omega give no SEM, and the row says
## why (COLIVE audit 2026-09-27, C-1: 34 RCADS rows produced an SEM with nothing but the
## generic C11 note).

.q <- function(expr) suppressMessages(suppressWarnings(expr))

test_that("V59: no SEM from a latent-response or non-score reliability, and the row says why", {
  d <- data.frame(study_id = LETTERS[1:6], n_sample = c(300, 400, 500, 350, 280, 260),
                  scale_sd = c(3.5, 3.5, 5.1, 5.1, 5.1, 5.1),
                  cronbach_alpha = c(.80, .88, NA, NA, NA, NA),
                  alpha_type = c("covariance", "ordinal", NA, NA, NA, NA),
                  omega = c(NA, NA, .90, .70, .15, .91),
                  omega_type = c(NA, NA, "total", "hierarchical", "hierarchical_subscale", "total"),
                  omega_matrix = c(NA, NA, "pearson", NA, NA, "polychoric"), n_items = 7)
  s <- .q(summary(.q(convert_df(d, measure = "sem", verbose = FALSE, split_adjusted = FALSE)),
                  flags = TRUE))
  expect_equal(s$es[1], log(3.5 * sqrt(.2)) + 1 / (2 * 299), tolerance = 1e-12)
  expect_equal(s$es[3], log(5.1 * sqrt(.1)) + 1 / (2 * 499), tolerance = 1e-12)
  expect_true(all(is.na(s$es[c(2, 4, 5, 6)])))
  expect_match(s$flags[2], "[INFO] 'cronbach_alpha' is an ordinal (polychoric) alpha", fixed = TRUE)
  expect_match(s$flags[4], "omega_hierarchical, which counts the group factors as error", fixed = TRUE)
  expect_match(s$flags[5], "omega_hierarchical_subscale, the specific factor's share", fixed = TRUE)
  expect_match(s$flags[6], "an ordinal (polychoric) omega", fixed = TRUE)
  expect_false(any(grepl("latent item responses|counts the group factors", s$flags[c(1, 3)])))
  # scoped to measure = "sem": the same rows analysed as omega raise no V59
  o <- .q(summary(.q(convert_df(d[3:6, ], measure = "omega", verbose = FALSE, split_adjusted = FALSE)),
                  flags = TRUE))
  expect_false(any(grepl("is not that score's SEM", o$flags)))
})

test_that("es_from_sd_reliability(): the estimand arguments are optional and neutral for observed-score coefficients", {
  base <- es_from_sd_reliability(3.5, .80, 300, 7, "alpha")
  expect_identical(es_from_sd_reliability(3.5, .80, 300, 7, "alpha", alpha_type = "raw"), base)
  expect_identical(es_from_sd_reliability(3.5, .80, 300, 7, "alpha", alpha_type = "std.alpha"), base)
  expect_true(is.na(es_from_sd_reliability(3.5, .88, 300, 7, "alpha", alpha_type = "ordinal")$sem))
  om <- es_from_sd_reliability(5, .9, 300, 7, "omega")
  expect_identical(es_from_sd_reliability(5, .9, 300, 7, "omega", omega_type = "subscale",
                                          omega_matrix = "categorical"), om)
  expect_true(is.na(es_from_sd_reliability(5, .9, 300, 7, "omega", omega_type = "asymptotic")$sem))
  expect_true(is.na(es_from_sd_reliability(5, .9, 300, 7, "omega", omega_matrix = "polychorique")$sem))
  # the ICC route does not read them
  ic <- es_from_sd_reliability(5, .8, 214, 2, "icc", icc_type = "consistency")
  expect_identical(es_from_sd_reliability(5, .8, 214, 2, "icc", icc_type = "consistency",
                                          alpha_type = "ordinal"), ic)
  # recycled like every other per-row argument
  v <- es_from_sd_reliability(3.5, c(.80, .88), 300, 7, "alpha", alpha_type = c("raw", "ordinal"))
  expect_equal(is.na(v$sem), c(FALSE, TRUE))
})
