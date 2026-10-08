# Regression tests for the 2026-09-19 formula review (audit/2026-09-19-review/REPORT.md).
# Every expected value below is the review's independent reference (a hand derivation,
# psych::ICC(), or an invariance), not the package's own output; each block fails on the
# pre-fix tree.

# ---- F1: pooled morris_dav variance ------------------------------------------------------

test_that("F1: pooled morris_dav leading term is each arm's own change variance over its own n", {
  x <- es_from_means_sd_pre_post(
    mean_pre_exp = 0, mean_exp = 0, mean_pre_sd_exp = 1, mean_sd_exp = 1,
    mean_pre_nexp = 0, mean_nexp = 0, mean_pre_sd_nexp = 1, mean_sd_nexp = 1,
    n_exp = 20, n_nexp = 80, r_pre_post_exp = .1, r_pre_post_nexp = .9,
    pre_post_to_smd = "morris_dav", pool_sd = TRUE, smd_var = "borenstein")
  expected <- 2 * (1 - .1) / 20 + 2 * (1 - .9) / 80       # 1.8/20 + 0.2/80 = .0925
  expect_equal(x$d, 0)
  expect_equal(x$d_se^2, expected, tolerance = 1e-12)
  expect_equal(x$md_se^2, expected, tolerance = 1e-12)     # the raw MD already had it right
  # hedges_olkin: same leading term (d = 0 removes the d^2 term entirely)
  y <- es_from_means_sd_pre_post(
    mean_pre_exp = 0, mean_exp = 0, mean_pre_sd_exp = 1, mean_sd_exp = 1,
    mean_pre_nexp = 0, mean_nexp = 0, mean_pre_sd_nexp = 1, mean_sd_nexp = 1,
    n_exp = 20, n_nexp = 80, r_pre_post_exp = .1, r_pre_post_nexp = .9,
    pre_post_to_smd = "morris_dav", pool_sd = TRUE, smd_var = "hedges_olkin")
  expect_equal(y$g_se^2, expected, tolerance = 1e-12)
})

test_that("F1: the d^2 coefficient uses the df-weighted standardizer, (1 + rho^2)/(4 m) at equal SDs", {
  n1 <- 5; n2 <- 95; rho <- .5
  x <- es_from_means_sd_pre_post(
    mean_pre_exp = 0, mean_exp = 2, mean_pre_sd_exp = 1, mean_sd_exp = 1,
    mean_pre_nexp = 0, mean_nexp = 0, mean_pre_sd_nexp = 1, mean_sd_nexp = 1,
    n_exp = n1, n_nexp = n2, r_pre_post_exp = rho, r_pre_post_nexp = rho,
    pre_post_to_smd = "morris_dav", pool_sd = TRUE, smd_var = "borenstein")
  leading <- 1 / n1 + 1 / n2
  expected_C <- (1 + rho^2) / (4 * (n1 + n2 - 2))
  expect_equal(x$d, 2)
  expect_equal((x$d_se^2 - leading) / x$d^2, expected_C, tolerance = 1e-10)
  # equal arms: the old equal-weight expression and the new one coincide, so a
  # balanced design is unchanged by the fix
  z <- es_from_means_sd_pre_post(
    mean_pre_exp = 0, mean_exp = 2, mean_pre_sd_exp = 1, mean_sd_exp = 1,
    mean_pre_nexp = 0, mean_nexp = 0, mean_pre_sd_nexp = 1, mean_sd_nexp = 1,
    n_exp = 50, n_nexp = 50, r_pre_post_exp = rho, r_pre_post_nexp = rho,
    pre_post_to_smd = "morris_dav", pool_sd = TRUE, smd_var = "borenstein")
  expect_equal((z$d_se^2 - 2 / 50) / 4, (1 + rho^2) / (4 * 98), tolerance = 1e-10)
})

# ---- F2: split preserves the shared arm's SD through its SE / CI; n-dependent stats refused --

test_that("F2: splitting rescales the shared arm's SE so its implied SD is preserved", {
  dat_sd <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 20), n_nexp = 40,
                       mean_exp = c(12, 14), mean_nexp = 10, mean_sd_exp = 2, mean_sd_nexp = 2)
  dat_se <- dat_sd
  dat_se$mean_se_exp <- 2 / sqrt(dat_se$n_exp)
  dat_se$mean_se_nexp <- 2 / sqrt(40)
  dat_se$mean_sd_exp <- dat_se$mean_sd_nexp <- NULL
  sp <- function(dat, measure) {
    s <- suppressWarnings(pool_arms(dat, study_id = "study_id", pool_side = "pool_side", method = "split"))
    suppressMessages(summary(convert_df(s, measure = measure, verbose = FALSE)))
  }
  expect_equal(sp(dat_sd, "d")$es_crude, c(1, 2), tolerance = 1e-10)
  expect_equal(sp(dat_se, "d")$es_crude, c(1, 2), tolerance = 1e-10)
  expect_equal(sp(dat_se, "md")$se_crude, rep(sqrt(4 / 20 + 4 / 20), 2), tolerance = 1e-10)
  split_se <- suppressWarnings(pool_arms(dat_se, study_id = "study_id", pool_side = "pool_side", method = "split"))
  expect_equal(split_se$mean_se_nexp * sqrt(split_se$n_nexp), rep(2, 2), tolerance = 1e-12)
  # a mean +/- CI on the shared arm is rescaled about its mean so that it still implies
  # SD = 2 on the df its route reads it with, qt(.975, n - 1) at the DIVIDED n. This
  # assertion used to expect qt(.975, 39) * 2 / sqrt(20) -- the old quantile at the new n,
  # which implies SD = 2 * qt(.975, 39) / qt(.975, 19) = 1.94 (audit 2026-09-23 #2).
  dat_ci <- dat_sd
  dat_ci$mean_sd_nexp <- NULL
  dat_ci$mean_ci_lo_nexp <- 10 - qt(.975, 39) * 2 / sqrt(40)
  dat_ci$mean_ci_up_nexp <- 10 + qt(.975, 39) * 2 / sqrt(40)
  split_ci <- suppressWarnings(pool_arms(dat_ci, study_id = "study_id", pool_side = "pool_side", method = "split"))
  expect_equal(split_ci$mean_ci_up_nexp - 10, rep(qt(.975, 19) * 2 / sqrt(20), 2), tolerance = 1e-10)
  # and the pipeline reads the same study from the SD, the SE and the CI representations
  dat_ci$mean_sd_exp <- NULL
  dat_ci$mean_ci_lo_exp <- dat_ci$mean_exp - qt(.975, 19) * 2 / sqrt(20)
  dat_ci$mean_ci_up_exp <- dat_ci$mean_exp + qt(.975, 19) * 2 / sqrt(20)
  expect_equal(sp(dat_ci, "d")$es_crude, c(1, 2), tolerance = 1e-10)
  expect_equal(sp(dat_ci, "md")$se_crude, rep(sqrt(4 / 20 + 4 / 20), 2), tolerance = 1e-10)
})

test_that("F2: a comparison statistic built on the original shared n is refused after a split", {
  dat_t <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 20), n_nexp = 40,
                      student_t = c(12 - 10, 14 - 10) / (2 * sqrt(1 / 20 + 1 / 40)))
  expect_warning(s <- pool_arms(dat_t, study_id = "study_id", pool_side = "pool_side", method = "split"),
                 "student_t")
  expect_true(all(is.na(s$student_t)))
  # n-free point estimates survive the split
  dat_d <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 20), n_nexp = 40,
                      cohen_d = c(1, 2))
  s2 <- pool_arms(dat_d, study_id = "study_id", pool_side = "pool_side", method = "split")
  expect_equal(s2$cohen_d, c(1, 2))
  expect_equal(s2$n_nexp, c(20, 20))
})

# ---- F3: pooling requires every arm's input ------------------------------------------------

test_that("F3: an arm with an unknown event count is not pooled as zero events", {
  binary <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 80), n_nexp = 100,
                       n_cases_exp = c(10, NA), n_cases_nexp = 20)
  expect_warning(p <- pool_arms(binary, study_id = "study_id", pool_side = "pool_side", method = "pool"),
                 "n_cases_exp")
  expect_equal(p$n_exp, 100)
  expect_true(is.na(p$n_cases_exp))
  rr <- suppressMessages(summary(convert_df(p, measure = "rr", verbose = FALSE)))
  expect_true(is.na(rr$es_crude))
})

test_that("F3: one arm's SD is not assigned to the full pooled n", {
  continuous <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 80), n_nexp = 40,
                           mean_exp = c(12, 14), mean_nexp = 10, mean_sd_exp = c(2, NA), mean_sd_nexp = 2)
  expect_warning(p <- pool_arms(continuous, study_id = "study_id", pool_side = "pool_side", method = "pool"),
                 "mean_sd_exp")
  expect_equal(p$n_exp, 100); expect_equal(p$mean_exp, 13.6)
  expect_true(is.na(p$mean_sd_exp))
  d <- suppressMessages(summary(convert_df(p, measure = "d", verbose = FALSE)))
  expect_true(is.na(d$es_crude))
  # complete arms still pool (Cochrane)
  complete <- continuous; complete$mean_sd_exp <- c(2, 3)
  p2 <- pool_arms(complete, study_id = "study_id", pool_side = "pool_side", method = "pool")
  expect_equal(p2$mean_sd_exp,
               sqrt((19 * 4 + 79 * 9 + 20 * 80 / 100 * (12 - 14)^2) / 99), tolerance = 1e-12)
})

# ---- F4: Spearman Fisher-z SE at the actual correlation ---------------------------------------

test_that("F4: the Spearman z SE uses the derivative at the actual converted r", {
  x <- 1:100; y <- x; y[1:2] <- y[2:1]
  rs <- cor(x, y, method = "spearman")
  a <- suppressMessages(es_from_spearman_rho(rs, n_sample = 100))
  rp <- 2 * sin(pi * rs / 6)
  se_rs <- sqrt((1 + rs^2 / 2) * (1 - rs^2)^2 / 99)
  se_rp <- (pi / 3) * cos(pi * rs / 6) * se_rs
  expect_equal(a$r_se, se_rp, tolerance = 1e-12)
  # z on n - 3 (Bonett & Wright 2000), the r scale on n - 1 (audit 2026-10-07)
  bw <- sqrt(99 / 97)
  expect_equal(a$z_se, se_rp / (1 - rp^2) * bw, tolerance = 1e-10)
  expect_equal(a$z_ci_up, atanh(rp) + qnorm(.975) * se_rp / (1 - rp^2) * bw, tolerance = 1e-10)
  # an ordinary correlation is unchanged
  b <- suppressMessages(es_from_spearman_rho(0.5, n_sample = 100))
  rp2 <- 2 * sin(pi * 0.5 / 6)
  se2 <- (pi / 3) * cos(pi * 0.5 / 6) * sqrt((1 + 0.25 / 2) * (1 - 0.25)^2 / 99)
  expect_equal(b$z_se, se2 / (1 - rp2^2) * sqrt(99 / 97), tolerance = 1e-12)
})

# ---- F5: coherent binary split ----------------------------------------------------------------

test_that("F5: split 2x2 cells add to each row's n and preserve the column totals", {
  dat <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 20), n_nexp = 20,
                    n_cases_exp = c(5, 7), n_controls_exp = c(15, 13),
                    n_cases_nexp = 9, n_controls_nexp = 11)
  s <- pool_arms(dat, study_id = "study_id", pool_side = "pool_side", method = "split")
  expect_equal(s$n_cases_nexp + s$n_controls_nexp, s$n_nexp)
  expect_equal(sum(s$n_nexp), 20); expect_equal(sum(s$n_cases_nexp), 9); expect_equal(sum(s$n_controls_nexp), 11)
  res <- suppressMessages(summary(convert_df(s, measure = "or", verbose = FALSE), flags = TRUE))
  expect_false(any(grepl("2x2 inconsistency", res$flags_crude)))
  expect_equal(res$es_crude, with(s, n_cases_exp * n_controls_nexp / (n_controls_exp * n_cases_nexp)),
               tolerance = 1e-10)
  # three-way split with a remainder on every count
  dat3 <- data.frame(study_id = "S", pool_side = "exp", n_exp = 10, n_nexp = 31,
                     n_cases_exp = 3, n_controls_exp = 7, n_cases_nexp = 14, n_controls_nexp = 17)[c(1, 1, 1), ]
  s3 <- pool_arms(dat3, study_id = "study_id", pool_side = "pool_side", method = "split")
  expect_equal(s3$n_cases_nexp + s3$n_controls_nexp, s3$n_nexp)
  expect_equal(sum(s3$n_nexp), 31); expect_equal(sum(s3$n_cases_nexp), 14)
})

# ---- F6: agreement-ICC floor ------------------------------------------------------------------

test_that("F6: a valid negative absolute-agreement ICC(2,1) with reported CI is kept", {
  skip_if_not_installed("psych")
  n <- 10L; k <- 3L
  d <- as.numeric(scale(1:10)); s <- as.numeric(scale(((1:10) - 5.5)^2)) * sqrt(13 / 930)
  ratings <- 5 + cbind(s + d, s - d, s)
  ref <- psych::ICC(ratings, lmer = FALSE)$results
  ref <- ref[ref$type == "ICC2", ]
  expect_equal(ref$ICC, -0.55, tolerance = 1e-8)
  input <- data.frame(study_id = "x", icc = ref$ICC, n_sample = n, n_measurements = k,
                      icc_type = "ICC(2,1)", icc_ci_lo = ref[["lower bound"]], icc_ci_up = ref[["upper bound"]])
  cur <- suppressMessages(summary(convert_df(input, measure = "icc", icc_to_es = "raw",
                                             split_adjusted = FALSE, verbose = FALSE), flags = TRUE))
  expect_equal(cur$es, -0.55, tolerance = 1e-8)
  expect_equal(cur$se, (input$icc_ci_up - input$icc_ci_lo) / (2 * qnorm(.975)), tolerance = 1e-10)
  expect_false(grepl("Impossible ICC", cur$flags))
  # the consistency estimator keeps the -1/(k-1) floor
  input_c <- input; input_c$icc_type <- "consistency"
  cur_c <- suppressMessages(summary(convert_df(input_c, measure = "icc", icc_to_es = "raw",
                                               split_adjusted = FALSE, verbose = FALSE), flags = TRUE))
  expect_true(grepl("Impossible ICC", cur_c$flags))
  # and an agreement ICC below its own floor -1/(k-1-k/n) is still refused
  input_b <- input; input_b$icc <- -0.7; input_b$icc_ci_lo <- -0.8; input_b$icc_ci_up <- -0.6
  cur_b <- suppressMessages(summary(convert_df(input_b, measure = "icc", icc_to_es = "raw",
                                               split_adjusted = FALSE, verbose = FALSE), flags = TRUE))
  expect_true(grepl("Impossible ICC", cur_b$flags))
})

# ---- F7: RR routes recycle a scalar rr ---------------------------------------------------------

test_that("F7: es_from_rr_se / _ci / _pval recycle a scalar rr before the row-wise arithmetic", {
  rr <- .5; se <- c(.1, .3); br <- c(.2, .4)
  a <- es_from_rr_se(rr = rr, logrr_se = se, baseline_risk = br, rr_to_or = "grant")
  rd2 <- br[2] * (1 - rr); pt2 <- br[2] * rr
  expect_equal(a$rd[2], rd2); expect_equal(a$nnt[2], 1 / rd2)
  expect_equal(a$logrr_ci_lo[2], log(rr) - qnorm(.975) * se[2], tolerance = 1e-12)
  expect_equal(a$logor[2], log((pt2 / (1 - pt2)) / (br[2] / (1 - br[2]))), tolerance = 1e-12)
  ci <- es_from_rr_ci(rr = rr, rr_ci_lo = exp(log(rr) - qnorm(.975) * se),
                      rr_ci_up = exp(log(rr) + qnorm(.975) * se), baseline_risk = br, rr_to_or = "grant")
  pv <- es_from_rr_pval(rr = rr, rr_pval = 2 * pnorm(-abs(log(rr) / se)), baseline_risk = br, rr_to_or = "grant")
  expect_equal(ci$rd[2], rd2, tolerance = 1e-10); expect_equal(pv$rd[2], rd2, tolerance = 1e-10)
  expect_error(es_from_rr_se(rr = c(.5, .6), logrr_se = c(.1, .2, .3)), "es_from_rr_se")
})

# ---- F8: es_disattenuate recycles r ------------------------------------------------------------

test_that("F8: a scalar r beside a vector n_sample keeps every row's SE", {
  cur <- es_disattenuate(r = .4, reliability_x = .8, reliability_y = .8, n_sample = c(100, 200))
  expect_equal(cur$r_corrected, c(.5, .5))
  expect_equal(cur$r_corrected_se, (1 - .16) / sqrt(c(100, 200) - 1) / .8, tolerance = 1e-12)
  expect_false(anyNA(cur$z_corrected_se))
  expect_error(es_disattenuate(r = c(.4, .5), reliability_x = .8, reliability_y = .8, n_sample = c(100, 200, 300)),
               "es_disattenuate")
})

# ---- F9: slope-only model refused ----------------------------------------------------------------

test_that("F9: reliability_backtransform() refuses a regression through the origin", {
  skip_if_not_installed("metafor")
  mod <- 1:4; yi <- -.7 * mod; vi <- rep(.01, 4)
  fit <- metafor::rma(yi = yi, vi = vi, mods = ~ mod - 1, method = "FE")
  expect_error(reliability_backtransform(fit), "intercept-only")
  # predictions at a moderator value are unit-invariant and accepted
  fit10 <- metafor::rma(yi = yi, vi = vi, mods = ~ I(10 * mod) - 1, method = "FE")
  p1 <- reliability_backtransform(predict(fit, newmods = 2))
  p2 <- reliability_backtransform(predict(fit10, newmods = 20))
  expect_equal(p1$reliability, 1 - exp(-.7 * 2), tolerance = 1e-10)
  expect_equal(p2$reliability, p1$reliability, tolerance = 1e-10)
  # an intercept-only model is still accepted
  fit0 <- metafor::rma(yi = yi, vi = vi, method = "FE")
  expect_equal(reliability_backtransform(fit0)$reliability, 1 - exp(as.numeric(fit0$beta)), tolerance = 1e-12)
})

# ---- LOW: Cochrane SD pooling is location-invariant ------------------------------------------------

test_that("LOW: adding a common offset to every mean leaves the pooled SD and d unchanged", {
  dat <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 20), n_nexp = 40,
                    mean_exp = c(12, 14), mean_nexp = 10, mean_sd_exp = 2, mean_sd_nexp = 2)
  expected_SD <- sqrt((19 * 4 + 19 * 4 + 20 * 20 / 40 * (12 - 14)^2) / 39)
  out <- lapply(c(0, 1e9), function(off) {
    sh <- dat; sh$mean_exp <- sh$mean_exp + off; sh$mean_nexp <- sh$mean_nexp + off
    p <- pool_arms(sh, study_id = "study_id", pool_side = "pool_side", method = "pool")
    c(sd = p$mean_sd_exp, d = suppressMessages(summary(convert_df(p, measure = "d", verbose = FALSE)))$es_crude)
  })
  expect_equal(out[[1]][["sd"]], expected_SD, tolerance = 1e-10)
  expect_equal(out[[2]][["sd"]], expected_SD, tolerance = 1e-6)
  expect_equal(out[[2]][["d"]], out[[1]][["d"]], tolerance = 1e-6)
})
