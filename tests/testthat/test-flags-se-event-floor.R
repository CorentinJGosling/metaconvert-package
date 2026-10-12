## The smallest standard error a two-group comparison allows for a log OR or a log HR
## (audit of 47 published meta-analyses, 2026-10-09). Var(log OR) = 1/a + 1/b + 1/c + 1/d,
## so SE >= 2/sqrt(E) with E events in all (1/a + 1/c >= 4/E), 2/sqrt(N - E) with the
## non-events, 2 sqrt(1/n_exp + 1/n_nexp) with the arms and 4/sqrt(N) with the total; a
## log HR has SE ~ sqrt(1/E1 + 1/E2) >= 2/sqrt(E) >= 2/sqrt(N). A row is flagged below
## se_event_floor_margin (0.75) times the largest floor its inputs allow. The rows are the
## audit's, the SE read off each interval on the log scale.

.ef_summary <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
}
.ef_msg <- "SE below the minimum possible for a two-group comparison"
.ef_se <- function(lo, up) (log(up) - log(lo)) / (2 * stats::qnorm(.975))

test_that("odds ratios below the event floor are flagged, with the floor's basis", {
  d <- data.frame(
    study_id = c("Iqbal 2020", "Iqbal 2020 bis", "Tao 2017", "Cheng 2022", "Di 2020", "Guo 2020"),
    user_es_crude = c(9.45, 14.23, 2.65, 3.24, 2.08, 6.12),
    user_ci_lo_crude = c(7.89, 12.28, 1.87, 2.18, 1.04, 1.16),
    user_ci_up_crude = c(11.32, 16.49, 3.76, 4.82, 4.16, 32.22),
    n_sample = c(4269, 4269, 402, 525, 42, 162), n_cases = c(48, 48, 22, 14, 14, 54),
    user_es_original_measure_crude = "or")
  s <- .ef_summary(d, "or")
  se <- .ef_se(d$user_ci_lo_crude, d$user_ci_up_crude)
  expect_equal(s$se_crude, se, tolerance = 1e-12)
  floor <- c(2 / sqrt(48), 2 / sqrt(48), 2 / sqrt(22), 2 / sqrt(14), 4 / sqrt(42), 4 / sqrt(162))
  basis <- c("48 events", "48 events", "22 events", "14 events", "N = 42", "N = 162")
  for (i in 1:5) {
    expect_identical(s$flags_crude[i], sprintf(paste0(
      "[UNUSUAL] SE below the minimum possible for a two-group comparison: SE = %.3f, ",
      "floor = %.3f (%s). Likely a per-unit (continuous-exposure) estimate pooled with ",
      "group contrasts, a wrong number of events or participants, or an interval that ",
      "does not belong to this estimate (from user_input_crude)"), se[i], floor[i], basis[i]),
      info = d$study_id[i])
  }
  expect_match(s$flags_crude[1], "SE = 0.092, floor = 0.289 (48 events)", fixed = TRUE)
  # Di 2020: the total binds (4/sqrt(42) = 0.617 above 2/sqrt(14) = 0.535), ratio 0.57
  expect_equal(se[5] / floor[5], 0.573, tolerance = 1e-3)
  # Guo 2020: 0.848 against 0.314
  expect_false(grepl(.ef_msg, s$flags_crude[6]))
  # the estimates themselves are unchanged
  expect_equal(s$es_crude, d$user_es_crude)
})

test_that("hazard ratios use 2/sqrt(E), else 2/sqrt(N) when the arms are unknown", {
  d <- data.frame(study_id = c("Shen 2022", "Song 2021", "Zhu 2026", "Hosoya 2025"),
                  user_es_crude = c(1.23, 1.08, 1.22, 2.70),
                  user_ci_lo_crude = c(1.04, 1.05, 1.07, 1.52),
                  user_ci_up_crude = c(1.45, 1.12, 1.38, 4.80),
                  n_sample = c(56, 504, 80, 36), user_es_original_measure_crude = "hr")
  s <- .ef_summary(d, "hr")
  se <- .ef_se(d$user_ci_lo_crude, d$user_ci_up_crude)
  expect_match(s$flags_crude[1], "SE = 0.085, floor = 0.267 (N = 56)", fixed = TRUE)
  expect_match(s$flags_crude[2], "SE = 0.016, floor = 0.089 (N = 504)", fixed = TRUE)
  expect_match(s$flags_crude[2], "per-unit (continuous-exposure) estimate", fixed = TRUE)
  expect_match(s$flags_crude[3], "SE = 0.065, floor = 0.224 (N = 80)", fixed = TRUE)
  # Hosoya 2025: 0.293 against 2/sqrt(36) = 0.333, a ratio of 0.88
  expect_equal(se[4] / (2 / sqrt(36)), 0.88, tolerance = 5e-3)
  expect_false(grepl(.ef_msg, s$flags_crude[4]))

  # with the events, 2/sqrt(E) binds, also beside the arms when F3 is silent: SE 0.18
  # clears sqrt(1/100 + 1/100) = 0.141 but not 0.75 x 2/sqrt(40) = 0.237
  e <- data.frame(study_id = c("events", "arms only"), user_es_crude = 1.5,
                  user_ci_lo_crude = exp(log(1.5) - 1.96 * 0.18),
                  user_ci_up_crude = exp(log(1.5) + 1.96 * 0.18),
                  n_exp = 100, n_nexp = 100, n_cases = c(40, NA),
                  user_es_original_measure_crude = "hr")
  s <- .ef_summary(e, "hr")
  expect_match(s$flags_crude[1], "floor = 0.316 (40 events)", fixed = TRUE)
  # a log HR with both arms and no event count is F3's, which is silent here
  expect_false(grepl(.ef_msg, s$flags_crude[2]))
  expect_false(grepl("SE below theoretical minimum", s$flags_crude[2]))
})

test_that("one small-SE message per row: not after F1 or F3", {
  # F3 fires (0.10 < sqrt(1/100 + 1/100)): F4 stays silent although 2/sqrt(40) binds too
  d <- data.frame(study_id = "f3", user_es_crude = 1.5,
                  user_ci_lo_crude = exp(log(1.5) - 1.96 * 0.10),
                  user_ci_up_crude = exp(log(1.5) + 1.96 * 0.10),
                  n_exp = 100, n_nexp = 100, n_cases = 40, user_es_original_measure_crude = "hr")
  f <- .ef_summary(d, "hr")$flags_crude
  expect_match(f, "SE below theoretical minimum given group sizes", fixed = TRUE)
  expect_false(grepl(.ef_msg, f))
  # F1 fires (SE below 0.1/sqrt(N)): F4 stays silent
  d1 <- data.frame(study_id = "f1", user_es_crude = 2,
                   user_ci_lo_crude = exp(log(2) - 1.96 * 0.0005),
                   user_ci_up_crude = exp(log(2) + 1.96 * 0.0005),
                   n_sample = 10000, n_cases = 3000, user_es_original_measure_crude = "or")
  f1 <- .ef_summary(d1, "or")$flags_crude
  expect_match(f1, "Implausibly small SE", fixed = TRUE)
  expect_false(grepl(.ef_msg, f1))
})

test_that("2x2 tables: an empty cell or too few events or participants are left alone", {
  d <- data.frame(study_id = c("Henderson 2024", "Orlicky 2015", "common", "rare events"),
                  n_cases_exp = c(0, 1, 30, 5), n_exp = c(50, 2, 100, 1000),
                  n_cases_nexp = c(1, 0, 30, 10), n_nexp = c(49, 1, 100, 1000))
  s <- .ef_summary(d, "or")
  expect_false(any(grepl(.ef_msg, s$flags_crude)))
  # the two ordinary tables sit above their floors: 0.309 against 2 sqrt(1/100 + 1/100)
  # = 0.283, and 0.550 against 2/sqrt(15) = 0.516
  expect_equal(s$se_crude[3], sqrt(1 / 30 + 1 / 70 + 1 / 30 + 1 / 70), tolerance = 1e-10)
  expect_equal(s$se_crude[4], sqrt(1 / 5 + 1 / 995 + 1 / 10 + 1 / 990), tolerance = 1e-10)
  # a table of 30/100 vs 30/100 does have its floor at the balanced bound
  expect_gt(s$se_crude[3], 2 * sqrt(1 / 100 + 1 / 100))
})

test_that("never a log RR, and never a log OR converted from a continuous outcome", {
  rr <- data.frame(study_id = c("precise", "ordinary"), user_es_crude = c(1.08, 2),
                   user_ci_lo_crude = c(1.07, 1.2), user_ci_up_crude = c(1.09, 3.3),
                   n_sample = 100, n_cases = 30, user_es_original_measure_crude = "rr")
  expect_false(any(grepl(.ef_msg, .ef_summary(rr, "rr")$flags_crude)))
  # an ANCOVA-adjusted SMD converted to a log OR has pi/sqrt(3) x sqrt(1 - R^2) times the
  # SMD's SE, below the 2x2 bound on correct data
  an <- data.frame(study_id = "ancova", ancova_mean_exp = 12, ancova_mean_nexp = 10,
                   ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3, n_exp = 20, n_nexp = 20,
                   cov_outcome_r = 0.9, n_cov_ancova = 1)
  s <- .ef_summary(an, "or")
  expect_false(is.na(s$se_adjusted[1]))
  expect_lt(s$se_adjusted[1], 0.75 * 2 * sqrt(1 / 20 + 1 / 20))
  expect_false(grepl(.ef_msg, s$flags_adjusted[1]))
  # a user d converted to an OR is not a two-group binary comparison either
  ud <- data.frame(study_id = "user d", user_es_crude = 0.5, user_ci_lo_crude = 0.3,
                   user_ci_up_crude = 0.7, n_exp = 100, n_nexp = 100,
                   user_es_original_measure_crude = "d")
  expect_false(grepl(.ef_msg, .ef_summary(ud, "or")$flags_crude[1]))
})

test_that("the adjusted scope is checked, and the options switch and tune the check", {
  d <- data.frame(study_id = c("Song 2021 adj", "ok"), user_es_adj = c(1.08, 2.7),
                  user_ci_lo_adj = c(1.05, 1.52), user_ci_up_adj = c(1.12, 4.80),
                  n_sample = c(504, 36), user_es_original_measure_adj = "hr")
  s <- .ef_summary(d, "hr")
  expect_match(s$flags_adjusted[1], "floor = 0.089 (N = 504)", fixed = TRUE)
  expect_false(grepl(.ef_msg, s$flags_crude[1]))
  # off
  s0 <- .ef_summary(d, "hr", flag_options = list(se_event_floor = FALSE))
  expect_false(any(grepl(.ef_msg, s0$flags_adjusted)))
  # a tighter margin: Hosoya's ratio of 0.88 is flagged at 0.9, and from summary() too
  h <- data.frame(study_id = "Hosoya 2025", user_es_crude = 2.70, user_ci_lo_crude = 1.52,
                  user_ci_up_crude = 4.80, n_sample = 36, user_es_original_measure_crude = "hr")
  expect_match(.ef_summary(h, "hr", flag_options = list(se_event_floor_margin = 0.9))$flags_crude,
               .ef_msg, fixed = TRUE)
  obj <- suppressMessages(convert_df(h, measure = "hr", verbose = FALSE))
  s9 <- suppressWarnings(suppressMessages(summary(obj, flags = TRUE,
                                                   flag_options = list(se_event_floor_margin = 0.9))))
  expect_match(s9$flags_crude, .ef_msg, fixed = TRUE)
  # the minima: 14 events no longer count from 15, and N = 42 no longer counts from 50
  di <- data.frame(study_id = "Di 2020", user_es_crude = 2.08, user_ci_lo_crude = 1.04,
                   user_ci_up_crude = 4.16, n_sample = 42, n_cases = 14,
                   user_es_original_measure_crude = "or")
  s_min <- .ef_summary(di, "or", flag_options = list(se_event_floor_min_events = 15,
                                                      se_event_floor_min_n = 50))
  expect_false(grepl(.ef_msg, s_min$flags_crude))
})
