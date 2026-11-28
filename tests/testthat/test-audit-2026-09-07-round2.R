# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

## =============================================================================
## 2026-09-07 audit, round 2: the MINOR findings left open after the first fix
## round, re-verified on the committed tree with their repro scripts on 2026-09-08.
## Every block fails on the tree before its fix.
## =============================================================================

## ---- item 1: an arm with no participants is refused, not turned into a null ----

test_that("es_from_2x2 refuses an arm with zero participants", {
  r <- suppressWarnings(es_from_2x2(n_cases_exp = 0, n_cases_nexp = 10,
                                    n_controls_exp = 0, n_controls_nexp = 10))
  for (col in c("logor", "logor_se", "logrr", "logrr_se", "rd", "rd_se", "d", "d_se", "g"))
    expect_true(is.na(r[[col]]), info = col)
  # the empty arm on the other side, and vectorised beside a good table
  r2 <- suppressWarnings(es_from_2x2(n_cases_exp = c(5, 5), n_cases_nexp = c(0, 4),
                                     n_controls_exp = c(15, 15), n_controls_nexp = c(0, 16)))
  expect_true(is.na(r2$logor[1]))
  expect_false(is.na(r2$logor[2]))
  # a zero CELL in a populated arm is still the ordinary +0.5 case
  r3 <- suppressWarnings(es_from_2x2(n_cases_exp = 0, n_cases_nexp = 10,
                                     n_controls_exp = 20, n_controls_nexp = 10))
  expect_true(is.finite(r3$logor))
})

test_that("Tier-1 flags a sample size of exactly zero as [INVALID]", {
  df <- data.frame(study_id = c("empty_arm", "ok"),
                   n_cases_exp = c(0, 5), n_exp = c(0, 20),
                   n_cases_nexp = c(10, 4), n_nexp = c(20, 20))
  for (m in c("or", "d")) {
    s <- suppressMessages(summary(suppressWarnings(
      convert_df(df, measure = m, verbose = FALSE)), flags = TRUE))
    expect_true(is.na(s$es_crude[1]), info = m)
    expect_match(s$flags_crude[1], "\\[INVALID\\] Zero sample size: 'n_exp' = 0", info = m)
    expect_false(is.na(s$es_crude[2]), info = m)
  }
  # correct_inputs = FALSE keeps the value and still names it
  r <- suppressWarnings(convert_df(df, measure = "d", verbose = FALSE, correct_inputs = FALSE))
  expect_match(attr(r, "input_validation")[1], "Zero sample size: 'n_exp' = 0$")
  # a zero EVENT count is not a zero sample size
  df2 <- data.frame(study_id = "dz", n_cases_exp = 0, n_exp = 20, n_cases_nexp = 0, n_nexp = 20)
  r2 <- suppressWarnings(convert_df(df2, measure = "rd", verbose = FALSE))
  expect_false(grepl("Zero sample size", attr(r2, "input_validation")[1]))
})

## ---- item 2: Hedges' J and the t df read the study's real arms, not N + 2 ----

test_that("a zero-cell 2x2 gives the same g and CI as the same table entered as an OR", {
  J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
  tabs <- list(c(0, 5, 3, 2), c(0, 10, 5, 5), c(0, 20, 10, 10))
  for (tb in tabs) {
    a <- tb[1]; b <- tb[2]; c_ <- tb[3]; d_ <- tb[4]
    n1 <- a + b; n2 <- c_ + d_
    r <- suppressWarnings(es_from_2x2(n_cases_exp = a, n_controls_exp = b,
                                      n_cases_nexp = c_, n_controls_nexp = d_))
    # the same corrected OR/SE with the study's real arm sizes
    ac <- a + .5; bc <- b + .5; cc <- c_ + .5; dc <- d_ + .5
    ref <- suppressWarnings(es_from_or_se(or = (ac * dc) / (bc * cc),
                                          logor_se = sqrt(1/ac + 1/bc + 1/cc + 1/dc),
                                          n_exp = n1, n_nexp = n2))
    expect_equal(r$g, r$d * J(n1 + n2 - 2), tolerance = 1e-10)
    expect_equal(r$g, ref$g, tolerance = 1e-10)
    expect_equal(r$g_se, ref$g_se, tolerance = 1e-10)
    expect_equal(r$d_ci_lo, ref$d_ci_lo, tolerance = 1e-10)
    expect_equal(r$d_ci_up, ref$d_ci_up, tolerance = 1e-10)
    # the OR/RR arithmetic still runs on the corrected table
    expect_equal(r$logor, log((ac * dc) / (bc * cc)), tolerance = 1e-12)
  }
})

## ---- items 3 and 4: one viechtbauer inversion for every way of entering the arms ----

test_that("es_from_linreg_t hands supplied arm sizes to the viechtbauer inversion", {
  r0 <- 0.4; n <- 100
  t0 <- r0 * sqrt(n - 2) / sqrt(1 - r0^2)          # partial r = 0.4 exactly at q = 0
  lin <- es_from_linreg_t(linreg_t = t0, n_sample = n, n_covariates = 0,
                          n_exp = 20, n_nexp = 80)
  expect_equal(lin$rp, r0, tolerance = 1e-12)
  expect_equal(lin$g, metafor::transf.rtod(r0, n1i = 20, n2i = 80), tolerance = 1e-10)
  pr <- es_from_pearson_r(pearson_r = r0, n_sample = n, n_exp = 20, n_nexp = 80)
  expect_equal(lin$d, pr$d, tolerance = 1e-10)
  # n_sample with one arm determines the other, so the same design entered three ways
  # gives one d
  one <- es_from_linreg_t(linreg_t = t0, n_sample = n, n_covariates = 0, n_exp = 20)
  expect_equal(one$d, lin$d, tolerance = 1e-12)
  # the linreg_b routes inherit it
  b <- es_from_linreg_b_se(linreg_b = 2, linreg_b_se = 0.5, n_sample = n, n_covariates = 0,
                           sd_iv = 1.5, n_exp = 20, n_nexp = 80)
  expect_equal(b$g, metafor::transf.rtod(b$rp, n1i = 20, n2i = 80), tolerance = 1e-10)
})

test_that("a balanced design gives one d/g whether entered as n_sample or as equal arms", {
  for (N in c(10, 20, 50, 100)) {
    r <- 0.3
    alone <- es_from_pearson_r(pearson_r = r, n_sample = N)
    arms  <- es_from_pearson_r(pearson_r = r, n_exp = N / 2, n_nexp = N / 2)
    both  <- es_from_pearson_r(pearson_r = r, n_sample = N, n_exp = N / 2, n_nexp = N / 2)
    for (col in c("d", "d_se", "g", "g_se", "d_ci_lo", "d_ci_up")) {
      expect_equal(alone[[col]], arms[[col]], tolerance = 1e-12, info = paste(col, N))
      expect_equal(alone[[col]], both[[col]], tolerance = 1e-12, info = paste(col, N))
    }
    expect_equal(alone$g, metafor::transf.rtod(r, N / 2, N / 2), tolerance = 1e-12)
  }
  # the same through convert_df at measure = "g"
  df <- data.frame(study_id = c("arms", "nsample"), pearson_r = 0.3,
                   n_exp = c(10, NA), n_nexp = c(10, NA), n_sample = c(NA, 20))
  s <- suppressMessages(summary(suppressWarnings(convert_df(df, measure = "g", verbose = FALSE))))
  expect_equal(s$es_crude[1], s$es_crude[2], tolerance = 1e-12)
  expect_equal(s$se_crude[1], s$se_crude[2], tolerance = 1e-12)
  # and on a user-entered correlation
  u <- suppressWarnings(es_from_user_crude(
    user_es_original_measure_crude = c("r", "r"), user_es_crude = c(0.3, 0.3),
    user_se_crude = c(0.1, 0.1), user_es_target_measure_crude = c("g", "g"), measure = "g",
    n_sample = c(20, NA), n_exp = c(NA, 10), n_nexp = c(NA, 10)))
  expect_equal(u$g[1], u$g[2], tolerance = 1e-12)
  # the per-row and vectorised kernels agree on the rule
  sc <- .cor_to_smd(r = 0.3, r_se = 0.1, unit_increase_iv = 1, sd_iv = 1, unit_type = "sd",
                    n_sample = 20, cor_to_smd = "viechtbauer")
  vc <- .cor_to_smd_vec(r = 0.3, r_se = 0.1, unit_increase_iv = 1, sd_iv = 1, unit_type = "sd",
                        n_sample = 20, cor_to_smd = "viechtbauer")
  expect_equal(as.numeric(sc), as.numeric(vc), tolerance = 1e-12)
})

## ---- item 5: F1's floor shrinks with (1 - R^2) on ANCOVA-adjusted rows ----

test_that("F1 does not fire on a correct ANCOVA-adjusted SE at a high covariate correlation", {
  f <- function(se, R = NULL, info = "ancova_means_sd")
    .flag_se_sample_size(es = 0.4, se = se, measure = "d", n_total = 100,
                         info_used = info, cov_outcome_r = R)[[1]]
  se_true <- sqrt(0.04 * (1 - 0.97^2))              # Cooper 12.26 at 50/50, R = 0.97
  expect_lt(se_true, 0.05)                           # below the flat floor 0.5/sqrt(100)
  expect_true(any(grepl("Implausibly small SE", f(se_true))))          # flat floor: fires
  expect_false(any(grepl("Implausibly small SE", f(se_true, 0.97))))   # scaled floor: silent
  # a genuinely impossible adjusted SE still fires against the scaled floor
  expect_true(any(grepl("Implausibly small SE", f(0.005, 0.97))))
  # a crude route is not scaled
  expect_true(any(grepl("Implausibly small SE", f(se_true, 0.97, info = "means_sd"))))
  # through the pipeline
  df <- data.frame(study_id = "a", n_exp = 50, n_nexp = 50,
                   ancova_mean_exp = 12, ancova_mean_nexp = 10, ancova_mean_sd_pooled = 5,
                   cov_outcome_r = 0.97, n_cov_ancova = 1)
  for (m in c("d", "g")) {
    s <- suppressMessages(summary(suppressWarnings(convert_df(df, measure = m, verbose = FALSE)),
                                  flags = TRUE))
    expect_false(is.na(s$es_adjusted[1]), info = m)
    expect_false(grepl("Implausibly small SE", s$flags_adjusted[1]), info = m)
  }
})

## ---- item 6: the ANCOVA covariate count is validated ----

test_that("Tier-1 names an ANCOVA covariate count that leaves no residual df", {
  df <- data.frame(study_id = c("bad", "ok"), n_exp = 10, n_nexp = 10,
                   ancova_t = 2.5, cov_outcome_r = 0.5, n_cov_ancova = c(18, 5))
  r <- suppressWarnings(convert_df(df, measure = "d", verbose = FALSE))
  v <- attr(r, "input_validation")
  expect_match(v[1], "\\[INVALID\\] ANCOVA residual df <= 0: 'n_cov_ancova' = 18 with n_exp \\+ n_nexp - 2 = 18")
  expect_false(grepl("ANCOVA residual df", v[2]))
  s <- suppressMessages(summary(r, flags = TRUE))
  expect_true(is.na(s$es_adjusted[1]))
  expect_match(s$flags_adjusted[1], "ANCOVA residual df <= 0")
  expect_false(is.na(s$es_adjusted[2]))
})

test_that("a negative covariate count is refused on a direct call", {
  ok <- es_from_ancova_t(ancova_t = 2, cov_outcome_r = 0.2, n_cov_ancova = 2, n_exp = 20, n_nexp = 20)
  bad <- es_from_ancova_t(ancova_t = 2, cov_outcome_r = 0.2, n_cov_ancova = -3, n_exp = 20, n_nexp = 20)
  expect_false(is.na(ok$d_ci_lo))
  expect_true(is.na(bad$d_ci_lo))
  expect_true(is.na(bad$g))
  m <- es_from_ancova_md_sd(ancova_md = 2, ancova_md_sd = 4, cov_outcome_r = 0.3,
                            n_cov_ancova = -1, n_exp = 20, n_nexp = 20)
  expect_true(is.na(m$md_ci_lo))
  expect_warning(l <- es_from_linreg_t(linreg_t = 2.5, n_sample = 100, n_covariates = -3),
                 "negative n_covariates")
  expect_true(is.na(l$rp))
  l0 <- es_from_linreg_t(linreg_t = 2.5, n_sample = 100, n_covariates = 0)
  expect_false(is.na(l0$rp))
})

## ---- item 7: V47 on agreement ICCs, and through a reported interval ----

test_that("V47 leaves a correct agreement-ICC SE alone and keeps the ceiling for consistency", {
  base <- function(...) data.frame(study_id = "s", icc = 0.80, n_sample = 200,
                                   n_measurements = 2, icc_se = 0.0546, ...)
  run <- function(d) {
    s <- suppressMessages(summary(suppressWarnings(convert_df(d, measure = "icc", verbose = FALSE)),
                                  flags = TRUE))
    s$flags_crude[1]
  }
  # the closed form gives 0.0255 (gate 0.0426); a two-way ICC(2,1) with 25% rater
  # variance has an empirical SD of 0.0546, which the study reported
  expect_false(grepl("above the ceiling", run(base())))                          # default = agreement
  expect_false(grepl("above the ceiling", run(base(icc_type = "agreement"))))
  expect_false(grepl("above the ceiling", run(base(icc_type = "ICC(2,1)"))))
  expect_match(run(base(icc_type = "consistency")), "above the ceiling.*3 \\(1 - ICC\\)/sqrt")
  # the assumption-free bound still applies to an agreement ICC
  d <- base(); d$icc_se <- 0.3
  expect_match(run(d), "above the ceiling.*1 - ICC = 0.2, the assumption-free bound")
  # alpha keeps both tiers
  a <- data.frame(study_id = "s", cronbach_alpha = 0.9, n_sample = 500, n_items = 10,
                  cronbach_alpha_se = 0.2)
  s <- suppressMessages(summary(suppressWarnings(convert_df(a, measure = "alpha", verbose = FALSE)),
                                flags = TRUE))
  expect_match(s$flags_crude[1], "'cronbach_alpha_se' = 0.2 is above the ceiling")
})

test_that("V47 reads a reported interval through the same gate as a reported SE", {
  ci <- data.frame(study_id = "s", cronbach_alpha = 0.9, n_sample = 500, n_items = 10,
                   cronbach_alpha_ci_lo = 0.5, cronbach_alpha_ci_up = 0.99)
  s <- suppressMessages(summary(suppressWarnings(convert_df(ci, measure = "alpha", verbose = FALSE)),
                                flags = TRUE))
  # re-pinned on 2026-10-08 (flag calibration P3): the interval is read on its narrower
  # side; re-pinned on 2026-11-17 (broad audit of 59f8bb0, hG-06): only an interval the route
  # reads, so the upper bound of 1.0, which the Bonett scale cannot read, became 0.99:
  # min(0.9 - 0.5, 0.99 - 0.9) / 1.96 = 0.0459, still far above the ceiling of 0.0134
  expect_match(s$flags_crude[1],
               "'cronbach_alpha_ci_lo' / 'cronbach_alpha_ci_up' \\(narrower half-width / 1.96\\) = 0.0459 is above")
  # the interval [0.5, 1.0] is not used (its standard error is the closed form): not read
  ci$cronbach_alpha_ci_up <- 1.0
  s <- suppressMessages(summary(suppressWarnings(convert_df(ci, measure = "alpha", verbose = FALSE)),
                                flags = TRUE))
  expect_false(grepl("above the ceiling", s$flags_crude[1]))
  # a plausible interval is silent
  ci$cronbach_alpha_ci_lo <- 0.88; ci$cronbach_alpha_ci_up <- 0.92
  s <- suppressMessages(summary(suppressWarnings(convert_df(ci, measure = "alpha", verbose = FALSE)),
                                flags = TRUE))
  expect_false(grepl("above the ceiling", s$flags_crude[1]))
  # with an SE column present the interval is not second-guessed (the route uses the SE)
  ci$cronbach_alpha_ci_lo <- 0.5; ci$cronbach_alpha_ci_up <- 1.0; ci$cronbach_alpha_se <- 0.01
  s <- suppressMessages(summary(suppressWarnings(convert_df(ci, measure = "alpha", verbose = FALSE)),
                                flags = TRUE))
  expect_false(grepl("half-width", s$flags_crude[1]))
})

## ---- item 8: the plot routes resolve the error bar per arm ----

test_that("es_from_plot_means accepts an SD bar on one arm and an SE or CI bar on the other", {
  ref <- es_from_means_sd(mean_exp = 89, mean_sd_exp = 20, n_exp = 20,
                          mean_nexp = 104, mean_sd_nexp = 21, n_nexp = 25)
  mixed <- es_from_plot_means(n_exp = 20, n_nexp = 25, plot_mean_exp = 89, plot_mean_nexp = 104,
                              plot_mean_sd_up_exp = 109,
                              plot_mean_se_lo_nexp = 104 - 21 / sqrt(25))
  expect_equal(mixed$d, ref$d, tolerance = 1e-12)
  expect_equal(mixed$d_se, ref$d_se, tolerance = 1e-12)
  expect_equal(mixed$md, ref$md, tolerance = 1e-12)
  # SD bar on one arm, CI bar on the other
  half <- qt(.975, 24) * 21 / sqrt(25)
  mixed2 <- es_from_plot_means(n_exp = 20, n_nexp = 25, plot_mean_exp = 89, plot_mean_nexp = 104,
                               plot_mean_sd_lo_exp = 69,
                               plot_mean_ci_lo_nexp = 104 - half, plot_mean_ci_up_nexp = 104 + half)
  expect_equal(mixed2$d, ref$d, tolerance = 1e-10)
  expect_equal(mixed2$g_se, ref$g_se, tolerance = 1e-10)
  # same-type rows are unchanged: SE row and CI row reproduce the SD reference
  se_row <- es_from_plot_means(n_exp = 20, n_nexp = 25, plot_mean_exp = 89, plot_mean_nexp = 104,
                               plot_mean_se_up_exp = 89 + 20 / sqrt(20),
                               plot_mean_se_lo_nexp = 104 - 21 / sqrt(25))
  expect_equal(se_row$d, ref$d, tolerance = 1e-12)
  # and a row with no usable bar at all is still NA
  none <- es_from_plot_means(n_exp = 20, n_nexp = 25, plot_mean_exp = 89, plot_mean_nexp = 104,
                             plot_mean_sd_up_exp = 109)
  expect_true(is.na(none$d))
  # the ANCOVA twin
  aref <- es_from_ancova_means_sd(ancova_mean_exp = 89, ancova_mean_sd_exp = 20,
                                  ancova_mean_nexp = 104, ancova_mean_sd_nexp = 21,
                                  cov_outcome_r = 0.4, n_cov_ancova = 1, n_exp = 20, n_nexp = 25)
  amix <- es_from_plot_ancova_means(n_exp = 20, n_nexp = 25,
                                    plot_ancova_mean_exp = 89, plot_ancova_mean_nexp = 104,
                                    plot_ancova_mean_sd_up_exp = 109,
                                    plot_ancova_mean_se_lo_nexp = 104 - 21 / sqrt(25),
                                    cov_outcome_r = 0.4, n_cov_ancova = 1)
  expect_equal(amix$d, aref$d, tolerance = 1e-12)
  expect_equal(amix$d_se, aref$d_se, tolerance = 1e-12)
})

## ---- item 9: the plot guidance names an error-bar column ----

test_that("guidance for means_plot asks for an error bar, and following it yields an estimate", {
  df <- data.frame(study_id = "a", n_exp = 20, n_nexp = 25, plot_mean_exp = 89, plot_mean_nexp = 104)
  s <- suppressMessages(summary(suppressWarnings(convert_df(df, measure = "g", verbose = FALSE)),
                                guidance = TRUE))
  expect_match(s$es_guidance_crude[1], "plot_mean_sd_up_exp")
  expect_match(s$es_guidance_crude[1], "plot_mean_sd_up_nexp")
  df$plot_mean_sd_up_exp <- 109; df$plot_mean_sd_up_nexp <- 125
  s2 <- suppressMessages(summary(suppressWarnings(convert_df(df, measure = "g", verbose = FALSE))))
  expect_false(is.na(s2$es_crude[1]))
  # one arm with an SE bar instead is not asked for an SD bar
  df3 <- data.frame(study_id = "a", n_exp = 20, n_nexp = 25, plot_mean_exp = 89, plot_mean_nexp = 104,
                    plot_mean_se_lo_exp = 85)
  s3 <- suppressMessages(summary(suppressWarnings(convert_df(df3, measure = "g", verbose = FALSE)),
                                 guidance = TRUE))
  expect_false(grepl("plot_mean_sd_up_exp", s3$es_guidance_crude[1]))
  expect_match(s3$es_guidance_crude[1], "plot_mean_sd_up_nexp")
})

## ---- item 10: an impossible reliability CI bound is refused on a direct call ----

test_that("alpha and omega refuse a CI bound above 1 as the ICC route does", {
  a <- es_from_cronbach_alpha(0.95, 100, 10, cronbach_alpha_ci_lo = 0.90,
                              cronbach_alpha_ci_up = 1.02, alpha_to_es = "raw")
  expect_equal(a$alpha_se_source, "closed_form")
  expect_true(a$alpha_ci_up <= 1)
  o <- es_from_omega(0.95, omega_ci_lo = 0.90, omega_ci_up = 1.02, omega_to_es = "raw")
  expect_true(is.na(o$omega_se))
  o2 <- es_from_omega(0.95, omega_ci_lo = -0.1, omega_ci_up = 0.99, omega_to_es = "raw")
  expect_true(is.na(o2$omega_se))
  # a valid interval is still read
  a2 <- es_from_cronbach_alpha(0.95, 100, 10, cronbach_alpha_ci_lo = 0.90,
                               cronbach_alpha_ci_up = 0.98, alpha_to_es = "raw")
  expect_equal(a2$alpha_se_source, "reported_ci")
})

## ---- item 11: one boundary convention for alpha and omega ----

test_that("a coefficient of exactly 1 leaves with es = 1 and se = NA on raw and hakstian_whalen, on both routes", {
  for (sc in c("raw", "hakstian_whalen")) {
    a <- es_from_cronbach_alpha(1, 100, 10, alpha_to_es = sc)
    o <- es_from_omega(1, n_sample = 100, n_items = 10, omega_to_es = sc,
                       omega_se_source = "closed_form")
    expect_equal(a$alpha, 1, info = sc)
    expect_equal(o$omega, 1, info = sc)
    expect_true(is.na(a$alpha_se), info = sc)
    expect_true(is.na(o$omega_se), info = sc)
    # a reported SE at the boundary is refused on the transformed scale, kept on raw
    a_se <- es_from_cronbach_alpha(1, 100, 10, cronbach_alpha_se = 0.02, alpha_to_es = sc)
    o_se <- es_from_omega(1, omega_se = 0.02, omega_to_es = sc)
    expect_equal(is.na(a_se$alpha_se), is.na(o_se$omega_se), info = sc)
  }
  # and the pipeline no longer flags a raw alpha = 1 as an invalid zero SE
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(1, 0.9), n_sample = 100, n_items = 10)
  s <- suppressMessages(summary(suppressWarnings(
    convert_df(d, measure = "alpha", alpha_to_es = "raw", verbose = FALSE)), flags = TRUE))
  expect_true(is.na(s$es_crude[1]))
  expect_false(grepl("SE is zero", s$flags_crude[1]))
  expect_match(s$flags_crude[1], "= 1 exactly")
  expect_false(grepl("alpha_to_es to raw", s$flags_crude[1]))
})

## ---- item 12: es_from_cases_time refuses impossible person-time and counts ----

test_that("es_from_cases_time returns NA, not Inf or NaN, on impossible inputs", {
  ok <- es_from_cases_time(n_cases_exp = 5, n_cases_nexp = 10, time_exp = 100, time_nexp = 100)
  expect_true(is.finite(ok$logirr))
  bad <- list(
    es_from_cases_time(5, 10, time_exp = 0, time_nexp = 100),
    es_from_cases_time(5, 10, time_exp = -10, time_nexp = 100),
    es_from_cases_time(-1, 10, time_exp = 100, time_nexp = 100),
    es_from_cases_time(5, -2, time_exp = 100, time_nexp = 100))
  for (b in bad) for (col in c("logirr", "logirr_se", "rd", "rd_se", "nnt"))
    expect_true(is.na(b[[col]]), info = col)
  expect_silent(es_from_cases_time(-1, 10, time_exp = 100, time_nexp = 100))
  # a non-positive baseline rate falls back to the sample rate
  br <- es_from_cases_time(5, 10, time_exp = 100, time_nexp = 100, baseline_rate = -0.1)
  expect_equal(br$rd, ok$rd, tolerance = 1e-12)
})

## ---- item 13: a recurrent-event design is not "inconsistent" ----

test_that("events exceeding participants on a person-time row pass Tier-1 and compute an IRR", {
  d <- data.frame(study_id = "s1", n_exp = 100, n_nexp = 100,
                  n_cases_exp = 300, time_exp = 200, n_cases_nexp = 400, time_nexp = 200)
  s <- suppressMessages(summary(suppressWarnings(convert_df(d, measure = "irr", verbose = FALSE)),
                                flags = TRUE))
  expect_equal(s$es_crude[1], 0.75, tolerance = 1e-10)
  expect_equal(s$se_crude[1], sqrt(1/300 + 1/400), tolerance = 1e-10)
  expect_false(grepl("Inconsistent input", s$flags_crude[1]))
  expect_false(grepl("Implausibly small SE", s$flags_crude[1]))
  # without a person-time the same counts are still inconsistent
  d2 <- data.frame(study_id = "s1", n_exp = 100, n_nexp = 100, n_cases_exp = 300, n_cases_nexp = 400)
  r2 <- suppressWarnings(convert_df(d2, measure = "or", verbose = FALSE))
  expect_match(attr(r2, "input_validation")[1], "Inconsistent input: 'n_cases_exp' > 'n_exp'")
})
