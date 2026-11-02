# Independent checks for the continuous-method findings in the September audit.

test_that("pooled Bonett uncertainty uses the independent arm mean-change variances", {
  for (nn in list(c(20, 80), c(80, 20))) {
    for (rr in list(c(.5, .5), c(.1, .9))) {
      for (post_sd in list(c(4, 1), c(1, 1))) {
        for (convention in c("borenstein", "hedges_olkin")) {
          x <- es_from_means_sd_pre_post(
            mean_pre_exp = 0, mean_exp = 0, mean_pre_sd_exp = 1, mean_sd_exp = post_sd[1],
            mean_pre_nexp = 0, mean_nexp = 0, mean_pre_sd_nexp = 1, mean_sd_nexp = post_sd[2],
            n_exp = nn[1], n_nexp = nn[2], r_pre_post_exp = rr[1], r_pre_post_nexp = rr[2],
            pool_sd = TRUE, pre_post_to_smd = "bonett", smd_var = convention)
          # Baseline standardizer is exactly 1 and the contrast is zero. Thus no
          # squared-effect term contributes; the oracle is Var(mean A - mean B).
          v_change <- 1 + post_sd^2 - 2 * rr * post_sd
          v_mean <- sum(v_change / nn)
          df <- sum(nn) - 2
          J <- exp(lgamma(df / 2) - log(df / 2) / 2 - lgamma((df - 1) / 2))
          expected_g_var <- if (convention == "borenstein") J^2 * v_mean else v_mean
          expect_equal(x$md_se^2, v_mean, tolerance = 1e-12)
          expect_equal(x$g_se^2, expected_g_var, tolerance = 1e-12)
          expect_equal(x$d_se^2, expected_g_var / J^2, tolerance = 1e-12)
          expect_equal(x$d, 0)
          expect_equal(x$g, 0)
        }
      }
    }
  }
})

test_that("pooled Bonett retains the homogeneous variance and point estimator", {
  n1 <- 20; n2 <- 80; N <- n1 + n2
  for (convention in c("borenstein", "hedges_olkin")) {
    x <- es_from_means_sd_pre_post(
      mean_pre_exp = 0, mean_exp = .5, mean_pre_sd_exp = 1, mean_sd_exp = 1,
      mean_pre_nexp = 0, mean_nexp = 0, mean_pre_sd_nexp = 1, mean_sd_nexp = 1,
      n_exp = n1, n_nexp = n2, r_pre_post_exp = .5, r_pre_post_nexp = .5,
      pool_sd = TRUE, pre_post_to_smd = "bonett", smd_var = convention)
    J <- exp(lgamma((N - 2) / 2) - log((N - 2) / 2) / 2 - lgamma((N - 3) / 2))
    expected_g_var <- if (convention == "borenstein") {
      J^2 * (1 / n1 + 1 / n2 + .5^2 / (2 * N))
    } else {
      1 / n1 + 1 / n2 + (.5 * J)^2 / (2 * N)
    }
    expect_equal(x$d, .5)
    expect_equal(x$g, .5 * J, tolerance = 1e-12)
    expect_equal(x$g_se^2, expected_g_var, tolerance = 1e-12)
  }
})

test_that("Mathur null correlations retain the continuous SE limit and contrast scale", {
  for (unit in c("raw_scale", "sd")) {
    for (contrast in c(.5, 1, 4)) {
      sx <- 2
      unit_sd <- if (unit == "sd") contrast else contrast / sx
      expected_se <- unit_sd / sqrt(97)
      args <- list(n_sample = 100, sd_iv = sx, unit_increase_iv = contrast,
                   unit_type = unit, cor_to_smd = "mathur")
      pearson <- do.call(es_from_pearson_r, c(list(pearson_r = c(0, -1e-8, 1e-8)), args))
      expect_equal(pearson$d_se, rep(expected_se, 3), tolerance = 1e-12)
      expect_equal(pearson$d[1], 0)
      for (entry in list(
        list(es_from_fisher_z, list(fisher_z = 0)),
        list(es_from_spearman_rho, list(spearman_r = 0)),
        list(es_from_linreg_t, list(linreg_t = 0, n_covariates = 0)),
        list(es_from_linreg_b_se, list(linreg_b = 0, linreg_b_se = 1, n_covariates = 0)))) {
        x <- do.call(entry[[1]], c(entry[[2]], args))
        expect_equal(x$d, 0)
        # Since 2026-11-02 a Spearman rho carries its own z variance under Mathur: at
        # r_s = 0 that is (pi/3)^2 / (n - 3), the Pearson 1/(n - 3) divided by the
        # efficiency 9/pi^2 of the rho under normality.
        mult <- if (identical(entry[[1]], es_from_spearman_rho)) pi / 3 else 1
        expect_equal(x$d_se, expected_se * mult, tolerance = 1e-12)
      }
      scalar <- metaConvert:::.cor_to_smd(
        r = 0, r_se = 1 / sqrt(99), unit_increase_iv = contrast, sd_iv = sx,
        unit_type = unit, n_sample = 100, cor_to_smd = "mathur")
      expect_equal(as.numeric(scalar[1, 2]), expected_se, tolerance = 1e-12)
    }
  }
})

test_that("Mathur null SE reaches the dataframe output without a default substitution", {
  dat <- data.frame(pearson_r = 0, n_sample = 100, sd_iv = 2,
                    unit_increase_iv = c(.5, 1, 4))
  x <- summary(convert_df(dat, measure = "d", cor_to_smd = "mathur", verbose = FALSE,
                           split_adjusted = FALSE))
  expect_equal(x$es, rep(0, 3))
  expect_equal(x$se, dat$unit_increase_iv / 2 / sqrt(97), tolerance = 1e-12)
})

test_that("partial-r intervals agree with independently transformed ZPCOR intervals", {
  tval <- c(-4, -2, 0, 2, 4)
  N <- 12; k <- 2
  x <- es_from_linreg_t(linreg_t = tval, n_sample = N, n_covariates = k)
  z <- metafor::escalc(measure = "ZPCOR", ti = tval,
                       ni = rep(N, length(tval)), mi = rep(k + 1, length(tval)))
  ref <- summary(z, transf = metafor::transf.ztor)
  expect_equal(x$rp_ci_lo, as.numeric(ref$ci.lb), tolerance = 1e-12)
  expect_equal(x$rp_ci_up, as.numeric(ref$ci.ub), tolerance = 1e-12)
  expect_true(all(x$rp_ci_lo >= -1 & x$rp_ci_up <= 1))
  expect_equal(x$rp, tval / sqrt(tval^2 + N - k - 2), tolerance = 1e-12)
  expect_equal(x$rp_se^2, (1 - x$rp^2)^2 / (N - k - 2), tolerance = 1e-12)
  # t=2 with residual df=8 has p=.0805, so the repaired CI should include zero.
  expect_lt(x$rp_ci_lo[4], 0)
  rev <- es_from_linreg_t(tval, N, k, reverse_linreg_t = TRUE)
  expect_equal(rev$rp_ci_lo, -x$rp_ci_up, tolerance = 1e-12)
  expect_equal(rev$rp_ci_up, -x$rp_ci_lo, tolerance = 1e-12)
})

test_that("partial-r coefficient wrappers and dataframe summaries retain bounded intervals", {
  N <- 12; k <- 2; df <- N - k - 2
  ref <- es_from_linreg_t(2, N, k)
  calls <- list(
    es_from_linreg_b_se(2, 1, N, k),
    es_from_linreg_b_ci(2, 2 - qt(.975, df), 2 + qt(.975, df), N, k),
    es_from_linreg_b_pval(2, 2 * pt(-2, df), N, k))
  for (x in calls) {
    expect_equal(c(x$rp_ci_lo, x$rp_ci_up), tanh(c(ref$zp_ci_lo, ref$zp_ci_up)),
                 tolerance = 1e-12)
  }
  x <- summary(convert_df(data.frame(linreg_t = 2, n_sample = N, n_covariates = k),
                           measure = "rp", verbose = FALSE, split_adjusted = FALSE))
  expect_equal(c(x$es_ci_lo, x$es_ci_up), tanh(c(ref$zp_ci_lo, ref$zp_ci_up)), tolerance = 1e-12)
})

test_that("A6 accepts independent Fisher partial-r intervals and detects width or SE errors", {
  N <- c(8, 15, 40); k <- c(1, 10, 30); tv <- c(-2.5, 2.5, 0)
  df <- N - k - 2
  ref <- summary(metafor::escalc(measure = "ZPCOR", ti = tv, ni = N, mi = k + 1),
                   transf = metafor::transf.ztor)
  rp <- tv / sqrt(tv^2 + df)
  rp_se <- (1 - rp^2) / sqrt(df)
  check <- function(lo, up, se = rp_se) {
    flags <- .flag_numeric_integrity(rp, se, lo, up,
      info_used = rep("linreg_t", 3), measure = "rp", n_total = N, n_covariates = k)
    vapply(flags, function(x) any(grepl("CI width inconsistent", x)), logical(1))
  }
  expect_false(any(check(ref$ci.lb, ref$ci.ub)))
  mid <- (ref$ci.lb + ref$ci.ub) / 2
  expect_true(all(check(mid + .4 * (ref$ci.lb - mid), mid + .4 * (ref$ci.ub - mid))))
  expect_true(all(check(ref$ci.lb, ref$ci.ub, se = 2 * rp_se)))
})
