# AUDIT-2026-09-07, fix plan item 11 and the three bounded-column majors. Every
# assertion below fails on the pre-fix tree.
#
# - pt_bis_r was the one correlation column missing from V11: |r| > 1 dropped the row
#   with an empty flag and a bare NaN warning (pearson_r in the same place is flagged).
# - or / rr and their CI bounds were not positivity-checked: a non-positive ratio
#   dropped the row with an empty flag and a guidance line calling it complete.
# - omega_ci_* and cronbach_alpha_ci_* were unbounded (icc_ci_* was not): a typo'd
#   bound went straight into the SE cascade (5.3x SE) or NA'd the row silently.
# - A user NNT interval was read as additive: NNT 10 [6, 30] gave se 6.12 where the
#   RD-scale reading the package itself uses gives 3.40; CI-only returned 18, not 10.
# - Under measure = "or", an unrecognised or blank user_es_original_measure_* copied
#   2.5 unconverted into the log column and summary() reported OR = 12.18.
# - n_items = 1, n_measurements = 1 and n_sample <= 2 on a reliability row gave
#   es = NA with an empty flag string and guidance calling the input complete.

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.smry <- function(df, measure, ...) {
  as.data.frame(.quiet(summary(.quiet(convert_df(df, measure = measure, verbose = FALSE, ...)),
                               flags = TRUE, guidance = TRUE)))
}

test_that("pt_bis_r is bounded like every other correlation, in the pipeline and at the route", {
  d <- data.frame(study_id = c("A", "B", "C"), pt_bis_r = c(1.2, -1.5, 0.3), n_exp = 30, n_nexp = 30)
  s <- .smry(d, "d")
  expect_true(grepl("[INVALID] Out-of-range correlation: 'pt_bis_r' = 1.2", s$flags_crude[1], fixed = TRUE))
  expect_true(grepl("'pt_bis_r' = -1.5", s$flags_crude[2], fixed = TRUE))
  expect_true(is.na(s$es_crude[1])); expect_true(is.na(s$es_crude[2]))
  expect_equal(s$es_crude[3], 0.618, tolerance = 1e-3)
  s2 <- .smry(d, "d", correct_inputs = FALSE)
  expect_true(grepl("'pt_bis_r' = 1.2", s2$flags_crude[1], fixed = TRUE))
  expect_no_warning(r <- es_from_pt_bis_r(pt_bis_r = c(1.2, 1, 0.3), n_exp = 30, n_nexp = 30))
  expect_true(is.na(r$d[1])); expect_true(is.na(r$d[2])); expect_false(is.na(r$d[3]))
})

test_that("a non-positive or / rr, or CI bound, is flagged [INVALID] rather than dropped in silence", {
  d <- data.frame(study_id = c("ok", "neg", "zero"), or = c(2, -2, 0), logor_se = 0.2,
                  n_exp = 100, n_nexp = 100)
  s <- .smry(d, "or")
  expect_equal(s$es_crude[1], 2)
  expect_true(grepl("[INVALID] Out-of-range odds ratio: 'or' = -2 (valid: > 0)", s$flags_crude[2], fixed = TRUE))
  expect_true(grepl("'or' = 0", s$flags_crude[3], fixed = TRUE))
  expect_false(grepl("complete input", s$es_guidance_crude[2]))
  r <- data.frame(study_id = c("ok", "neg"), rr = c(1.5, -2), logrr_se = 0.2, n_exp = 100, n_nexp = 100)
  expect_true(grepl("'rr' = -2", .smry(r, "rr")$flags_crude[2], fixed = TRUE))
  ci <- data.frame(study_id = c("ok", "neg"), or = 2, or_ci_lo = c(1.2, -1), or_ci_up = 3.3,
                   n_exp = 100, n_nexp = 100)
  expect_no_warning(sc <- suppressMessages(summary(convert_df(ci, measure = "or", verbose = FALSE), flags = TRUE)))
  expect_true(grepl("'or_ci_lo' = -1", sc$flags_crude[2], fixed = TRUE))
})

test_that("alpha and omega CI bounds are range-checked like the ICC ones", {
  d <- data.frame(study_id = c("good", "bad"), omega = 0.85, n_sample = 100, n_items = 10,
                  omega_ci_lo = c(0.80, -3), omega_ci_up = 0.90)
  s <- .smry(d, "omega")
  expect_true(grepl("[INVALID] Out-of-range omega CI bound: 'omega_ci_lo' = -3", s$flags_crude[2], fixed = TRUE))
  # the impossible bound no longer reaches the interval or the weight
  expect_false(isTRUE(s$se_crude[2] > 0.5))
  d2 <- data.frame(study_id = c("good", "bad"), omega = 0.85, n_sample = 100, n_items = 10,
                   omega_ci_lo = 0.80, omega_ci_up = c(0.90, 1.5))
  expect_true(grepl("'omega_ci_up' = 1.5", .smry(d2, "omega")$flags_crude[2], fixed = TRUE))
  # alpha is bounded above only (a negative alpha is possible), so the catchable typo
  # is an upper bound above 1
  a <- data.frame(study_id = c("good", "bad"), cronbach_alpha = c(0.85, 0.78), n_sample = c(100, 120),
                  n_items = 10, cronbach_alpha_ci_lo = c(0.80, 0.70), cronbach_alpha_ci_up = c(0.90, 1.5))
  sa <- .smry(a, "alpha")
  expect_true(grepl("[INVALID] Out-of-range alpha CI bound: 'cronbach_alpha_ci_up' = 1.5", sa$flags_crude[2], fixed = TRUE))
  # the row falls back to the (n, k) closed form
  expect_equal(sa$se_crude[2], sqrt(2 * 10 / (9 * 118)), tolerance = 1e-10)
  expect_false(grepl("INVALID", sa$flags_crude[1]))
})

test_that("a user NNT interval is read on the risk-difference scale", {
  r <- .quiet(es_from_user_crude(user_es_original_measure_crude = "nnt", user_es_crude = 10,
                                 user_ci_lo_crude = 6, user_ci_up_crude = 30,
                                 user_es_target_measure_crude = "nnt"))
  ref <- es_from_rd_se(rd = 0.1, rd_se = (1 / 6 - 1 / 30) / (2 * qnorm(.975)))
  expect_equal(r$nnt, 10)
  expect_equal(r$nnt_se, ref$nnt_se, tolerance = 1e-10)
  expect_equal(r$rd_se, ref$rd_se, tolerance = 1e-10)
  expect_equal(c(r$nnt_ci_lo, r$nnt_ci_up), c(6, 30), tolerance = 1e-10)
  co <- .quiet(es_from_user_crude(user_es_original_measure_crude = "nnt",
                                  user_ci_lo_crude = 6, user_ci_up_crude = 30,
                                  user_es_target_measure_crude = "nnt"))
  expect_equal(co$nnt, 10, tolerance = 1e-10)
  expect_equal(co$nnt_se, ref$nnt_se, tolerance = 1e-10)
  ad <- .quiet(es_from_user_adj(user_es_original_measure_adj = "nnt", user_es_adj = 10,
                                user_ci_lo_adj = 6, user_ci_up_adj = 30,
                                user_es_target_measure_adj = "nnt"))
  expect_equal(ad$nnt_se, ref$nnt_se, tolerance = 1e-10)
  # a reported SE still wins
  se <- .quiet(es_from_user_crude(user_es_original_measure_crude = "nnt", user_es_crude = 10,
                                  user_se_crude = 2, user_ci_lo_crude = 6, user_ci_up_crude = 30,
                                  user_es_target_measure_crude = "nnt"))
  expect_equal(se$nnt_se, 2)
  d <- data.frame(study_id = c("es_ci", "ci_only"), user_es_original_measure_crude = "nnt",
                  user_es_crude = c(10, NA), user_ci_lo_crude = 6, user_ci_up_crude = 30)
  s <- .smry(d, "nnt")
  expect_equal(s$es_crude, c(10, 10), tolerance = 1e-10)
  expect_equal(s$se_crude, rep(ref$nnt_se, 2), tolerance = 1e-10)
})

test_that("an unrecognised or blank user type under a ratio measure is refused, not written into the log column", {
  d <- data.frame(study_id = c("a", "b", "c"), user_es_original_measure_crude = c("ror", NA, NA),
                  user_es_crude = 2.5, user_ci_lo_crude = c(1.2, 1.2, NA), user_ci_up_crude = c(5.2, 5.2, NA),
                  user_se_crude = c(NA, NA, 0.3))
  expect_warning(x <- suppressMessages(convert_df(d, measure = "or", verbose = FALSE)), "NOT passed through")
  s <- as.data.frame(suppressWarnings(summary(x, flags = TRUE)))
  expect_true(all(is.na(s$es_crude)))
  # the blank-type passthrough on an additive measure is unchanged (pinned elsewhere)
  g <- data.frame(user_es_original_measure_crude = NA_character_, user_es_crude = 0.5, user_se_crude = 0.1)
  expect_equal(.smry(g, "g")$es_crude, 0.5)
})

test_that("k = 1 and n <= 2 reliability rows say why they leave the pool", {
  ic <- data.frame(study_id = c("k1", "k2"), icc = 0.8, n_sample = 50, n_measurements = c(1, 2),
                   icc_type = "consistency")
  s <- .smry(ic, "icc")
  expect_true(is.na(s$es_crude[1]))
  expect_true(grepl("[INVALID] 'n_measurements' = 1", s$flags_crude[1], fixed = TRUE))
  expect_false(grepl("n_measurements' = ", s$flags_crude[2], fixed = TRUE))
  al <- data.frame(study_id = c("k1", "n2", "ok"), cronbach_alpha = 0.8, n_sample = c(50, 2, 50),
                   n_items = c(1, 5, 5))
  sa <- .smry(al, "alpha")
  expect_true(grepl("[INVALID] 'n_items' = 1", sa$flags_crude[1], fixed = TRUE))
  expect_true(grepl("[UNUSUAL] 'n_sample' = 2", sa$flags_crude[2], fixed = TRUE))
  expect_equal(sa$flags_crude[3], "")
  # a study-reported SE rescues the small-n row, so it is left alone
  al2 <- al; al2$cronbach_alpha_se <- c(NA, 0.05, NA)
  expect_false(grepl("'n_sample' = 2", .smry(al2, "alpha")$flags_crude[2], fixed = TRUE))
  # scoped to the measure analysed: an alpha sheet run for the ICC says nothing about n_items
  both <- data.frame(study_id = "x", cronbach_alpha = 0.8, n_items = 1, icc = 0.7,
                     n_sample = 50, n_measurements = 2)
  expect_false(grepl("n_items", .smry(both, "icc")$flags_crude, fixed = TRUE))
})
