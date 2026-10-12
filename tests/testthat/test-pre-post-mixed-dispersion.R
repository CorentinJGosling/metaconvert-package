# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

## Pre/post rows whose time points report different kinds of dispersion. A primary study
## often gives an SD at baseline (the table of sample characteristics) and an SE or a 95% CI
## at follow-up (the table of results). Each pre/post means route reads one kind at every
## time point, so such a row had no estimate ("None available"). Every time point is now read
## with the first it reports of the SD, the SE (x sqrt(n)) and the CI (width / (2 qt), x
## sqrt(n)), and the row is reported under the least direct kind it used.

.mx_summary <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
}

test_that("one group: every mix of SD, SE and CI gives the value of the SDs", {
  # Brouwer 2017: 56.9 (SD 20.4) at baseline, 11.1 (SE 3.5) at follow-up, n = 55
  n <- 55; se_post <- 3.5; sd_post <- se_post * sqrt(n); tq <- stats::qt(.975, n - 1)
  base <- data.frame(study_id = "Brouwer 2017", n_exp = n, mean_pre_exp = 56.9, mean_exp = 11.1)
  sds <- cbind(base, mean_pre_sd_exp = 20.4, mean_sd_exp = sd_post)
  ref <- list()
  for (m in c("dw", "gw", "mdw")) ref[[m]] <- .mx_summary(sds, m)
  expect_equal(ref$dw$es_crude, -2.245, tolerance = 1e-3)
  expect_identical(ref$dw$info_used_crude, "means_sd_pre_post_single_group")
  ci_post <- c(11.1 - tq * se_post, 11.1 + tq * se_post)
  ci_pre <- c(56.9 - tq * 20.4 / sqrt(n), 56.9 + tq * 20.4 / sqrt(n))
  mixes <- list(
    sd_se = list(d = cbind(base, mean_pre_sd_exp = 20.4, mean_se_exp = se_post), kind = "se"),
    se_sd = list(d = cbind(base, mean_pre_se_exp = 20.4 / sqrt(n), mean_sd_exp = sd_post), kind = "se"),
    sd_ci = list(d = cbind(base, mean_pre_sd_exp = 20.4, mean_ci_lo_exp = ci_post[1],
                           mean_ci_up_exp = ci_post[2]), kind = "ci"),
    ci_sd = list(d = cbind(base, mean_pre_ci_lo_exp = ci_pre[1], mean_pre_ci_up_exp = ci_pre[2],
                           mean_sd_exp = sd_post), kind = "ci"),
    se_ci = list(d = cbind(base, mean_pre_se_exp = 20.4 / sqrt(n), mean_ci_lo_exp = ci_post[1],
                           mean_ci_up_exp = ci_post[2]), kind = "ci"))
  for (nm in names(mixes)) {
    for (m in c("dw", "gw", "mdw")) {
      s <- .mx_summary(mixes[[nm]]$d, m)
      lab <- paste(nm, m)
      expect_equal(s$es_crude, ref[[m]]$es_crude, tolerance = 1e-12, info = lab)
      expect_equal(s$se_crude, ref[[m]]$se_crude, tolerance = 1e-12, info = lab)
      expect_equal(s$es_ci_lo_crude, ref[[m]]$es_ci_lo_crude, tolerance = 1e-12, info = lab)
      expect_equal(s$es_ci_up_crude, ref[[m]]$es_ci_up_crude, tolerance = 1e-12, info = lab)
      # reported under the least direct kind used, one estimate
      expect_identical(s$info_used_crude,
                       paste0("means_", mixes[[nm]]$kind, "_pre_post_single_group"), info = lab)
      expect_identical(as.numeric(s$n_estimations_crude), 1, info = lab)
    }
  }
})

test_that("two groups: mixed between time points, and between arms", {
  b <- data.frame(study_id = "trial", n_exp = 40, n_nexp = 38, mean_pre_exp = 20, mean_exp = 14,
                  mean_pre_nexp = 21, mean_nexp = 19)
  tq <- function(n) stats::qt(.975, n - 1)
  sds <- cbind(b, mean_pre_sd_exp = 5, mean_sd_exp = 6, mean_pre_sd_nexp = 5.5, mean_sd_nexp = 6.2)
  # the endpoint means route would be selected first: ask for the pre/post one
  pp <- function(d, m, h) .mx_summary(d, m, es_selected = "hierarchy", hierarchy = h)
  for (m in c("d", "g", "md")) {
    ref <- pp(sds, m, "means_sd_pre_post")
    expect_identical(ref$info_used_crude, "means_sd_pre_post")
    # SDs at baseline, SEs at follow-up
    t1 <- cbind(b, mean_pre_sd_exp = 5, mean_se_exp = 6 / sqrt(40),
                mean_pre_sd_nexp = 5.5, mean_se_nexp = 6.2 / sqrt(38))
    # SDs in one arm, SEs in the other
    t2 <- cbind(b, mean_pre_sd_exp = 5, mean_sd_exp = 6,
                mean_pre_se_nexp = 5.5 / sqrt(38), mean_se_nexp = 6.2 / sqrt(38))
    # one cell only as a 95% CI
    t3 <- cbind(b, mean_pre_sd_exp = 5, mean_sd_exp = 6, mean_pre_sd_nexp = 5.5,
                mean_ci_lo_nexp = 19 - tq(38) * 6.2 / sqrt(38),
                mean_ci_up_nexp = 19 + tq(38) * 6.2 / sqrt(38))
    for (case in list(list(d = t1, r = "means_se_pre_post"), list(d = t2, r = "means_se_pre_post"),
                      list(d = t3, r = "means_ci_pre_post"))) {
      s <- pp(case$d, m, case$r)
      expect_identical(s$info_used_crude, case$r, info = paste(m, case$r))
      expect_equal(s$es_crude, ref$es_crude, tolerance = 1e-12)
      expect_equal(s$se_crude, ref$se_crude, tolerance = 1e-12)
    }
  }
  # pool_sd and the standardizer are those of the call
  t1 <- cbind(b, mean_pre_sd_exp = 5, mean_se_exp = 6 / sqrt(40),
              mean_pre_sd_nexp = 5.5, mean_se_nexp = 6.2 / sqrt(38))
  for (pm in c("bonett", "morris_dz", "morris_drm", "morris_dav")) {
    a <- .mx_summary(sds, "g", es_selected = "hierarchy", hierarchy = "means_sd_pre_post",
                     pre_post_to_smd = pm, pool_sd = TRUE)
    z <- .mx_summary(t1, "g", es_selected = "hierarchy", hierarchy = "means_se_pre_post",
                     pre_post_to_smd = pm, pool_sd = TRUE)
    expect_equal(z$es_crude, a$es_crude, tolerance = 1e-12, info = pm)
    expect_equal(z$se_crude, a$se_crude, tolerance = 1e-12, info = pm)
  }
})

test_that("a row one route can already read is left to that route", {
  n <- 30
  base <- data.frame(study_id = "s", n_exp = n, mean_pre_exp = 10, mean_exp = 7)
  # SDs at both time points, an SE at follow-up besides: the SD route, alone
  d1 <- cbind(base, mean_pre_sd_exp = 3, mean_sd_exp = 3.2, mean_se_exp = 3.2 / sqrt(n))
  s1 <- .mx_summary(d1, "dw")
  expect_identical(s1$info_used_crude, "means_sd_pre_post_single_group")
  expect_identical(as.numeric(s1$n_estimations_crude), 1)
  # SDs and SEs at both: the two routes, as before
  d2 <- cbind(d1, mean_pre_se_exp = 3 / sqrt(n))
  s2 <- .mx_summary(d2, "dw")
  expect_identical(as.numeric(s2$n_estimations_crude), 2)
  expect_identical(s2$all_info_crude,
                   "means_sd_pre_post_single_group + means_se_pre_post_single_group")
  # SEs only: the SE route, with the SE route's value
  d3 <- cbind(base, mean_pre_se_exp = 3 / sqrt(n), mean_se_exp = 3.2 / sqrt(n))
  s3 <- .mx_summary(d3, "dw")
  expect_identical(s3$info_used_crude, "means_se_pre_post_single_group")
  expect_equal(s3$es_crude, s1$es_crude, tolerance = 1e-12)
  # nothing at follow-up: still no estimate, and the guidance names what is missing
  d4 <- cbind(base, mean_pre_sd_exp = 3)
  s4 <- .mx_summary(d4, "dw")
  expect_true(is.na(s4$es_crude))
  expect_match(s4$es_guidance_crude, "mean_sd_exp", fixed = TRUE)
  # the datasets of the package are untouched: no row of df.haza is mixed
  x <- metaConvert:::.check_data(df.haza, split_adjusted = TRUE, main_es = TRUE, format = "wide")
  expect_false(any(metaConvert:::.pre_post_mixed_dispersion(x, "exp")$mixed))
  expect_false(any(metaConvert:::.pre_post_mixed_dispersion(x, c("exp", "nexp"))$mixed))
})

test_that("an unusable dispersion at one time point gives no estimate", {
  base <- data.frame(study_id = c("zero SE", "negative SE", "n of 1"), n_exp = c(30, 30, 1),
                     mean_pre_exp = 10, mean_exp = 7, mean_pre_sd_exp = 3,
                     mean_se_exp = c(0, -0.5, 0.6))
  for (ci in c(TRUE, FALSE)) {
    s <- .mx_summary(base, "dw", correct_inputs = ci)
    expect_true(all(is.na(s$es_crude)), info = paste("correct_inputs =", ci))
  }
  # the helper itself: a non-positive SE or width is not a dispersion
  tp <- metaConvert:::.time_point_sd(sd = c(NA, NA, NA, 4), se = c(0.5, 0, NA, 9),
                                     ci_lo = c(NA, NA, 2, NA), ci_up = c(NA, NA, 2, NA), n = 25)
  expect_equal(tp$value, c(2.5, NA, NA, 4))
  expect_identical(tp$kind, c(2L, NA, NA, 1L))
})

## The same for two groups compared at one time point, or on their mean change: an SD in
## one group and an SE or a 95% CI in the other.

test_that("endpoint means: an SD in one group and an SE or a CI in the other", {
  n1 <- 30; n2 <- 28; sd1 <- 4; sd2 <- 5
  tq1 <- stats::qt(.975, n1 - 1); tq2 <- stats::qt(.975, n2 - 1)
  base <- data.frame(study_id = "s", n_exp = n1, n_nexp = n2, mean_exp = 12, mean_nexp = 15)
  sds <- cbind(base, mean_sd_exp = sd1, mean_sd_nexp = sd2)
  mixes <- list(
    sd_se = list(d = cbind(base, mean_sd_exp = sd1, mean_se_nexp = sd2 / sqrt(n2)), kind = "se"),
    se_sd = list(d = cbind(base, mean_se_exp = sd1 / sqrt(n1), mean_sd_nexp = sd2), kind = "se"),
    sd_ci = list(d = cbind(base, mean_sd_exp = sd1, mean_ci_lo_nexp = 15 - tq2 * sd2 / sqrt(n2),
                           mean_ci_up_nexp = 15 + tq2 * sd2 / sqrt(n2)), kind = "ci"),
    se_ci = list(d = cbind(base, mean_se_exp = sd1 / sqrt(n1), mean_ci_lo_nexp = 15 - tq2 * sd2 / sqrt(n2),
                           mean_ci_up_nexp = 15 + tq2 * sd2 / sqrt(n2)), kind = "ci"),
    ci_sd = list(d = cbind(base, mean_ci_lo_exp = 12 - tq1 * sd1 / sqrt(n1),
                           mean_ci_up_exp = 12 + tq1 * sd1 / sqrt(n1), mean_sd_nexp = sd2), kind = "ci"))
  for (m in c("g", "d", "md")) {
    ref <- .mx_summary(sds, m)
    expect_identical(ref$info_used_crude, "means_sd")
    for (nm in names(mixes)) {
      s <- .mx_summary(mixes[[nm]]$d, m)
      lab <- paste(nm, m)
      expect_equal(s$es_crude, ref$es_crude, tolerance = 1e-12, info = lab)
      expect_equal(s$se_crude, ref$se_crude, tolerance = 1e-12, info = lab)
      expect_equal(s$es_ci_lo_crude, ref$es_ci_lo_crude, tolerance = 1e-12, info = lab)
      expect_equal(s$es_ci_up_crude, ref$es_ci_up_crude, tolerance = 1e-12, info = lab)
      # reported under the least direct kind used, one estimate
      expect_identical(s$info_used_crude, paste0("means_", mixes[[nm]]$kind), info = lab)
      expect_identical(s$n_estimations_crude, 1, info = lab)
    }
  }
  # the standardizer of the control group is read from the resolved SD too
  glass_ref <- .mx_summary(sds, "g", smd_denom = "control")
  glass_mix <- .mx_summary(mixes$sd_se$d, "g", smd_denom = "control")
  expect_equal(glass_mix$es_crude, glass_ref$es_crude, tolerance = 1e-12)
  expect_equal(glass_mix$se_crude, glass_ref$se_crude, tolerance = 1e-12)
  # a row one route can already read is left to it: an SE in both groups, with or without
  # an SD beside one of them
  se_both <- cbind(base, mean_se_exp = sd1 / sqrt(n1), mean_se_nexp = sd2 / sqrt(n2))
  expect_identical(.mx_summary(se_both, "g")$info_used_crude, "means_se")
  sd_both_se_one <- cbind(sds, mean_se_nexp = 3)
  s <- .mx_summary(sd_both_se_one, "g")
  expect_identical(s$info_used_crude, "means_sd")
  expect_identical(s$n_estimations_crude, 1)
  # an unusable dispersion in one group gives no estimate
  none <- cbind(base, mean_sd_exp = sd1, mean_se_nexp = 0)
  expect_true(is.na(.mx_summary(none, "g")$es_crude))
  one_arm <- cbind(base, mean_sd_exp = sd1)
  expect_true(is.na(.mx_summary(one_arm, "g")$es_crude))
})

test_that("mean changes: an SD in one group and an SE or a CI in the other", {
  n1 <- 30; n2 <- 28; sd1 <- 4; sd2 <- 5
  tq2 <- stats::qt(.975, n2 - 1)
  base <- data.frame(study_id = "s", n_exp = n1, n_nexp = n2, mean_change_exp = -3, mean_change_nexp = -1)
  sds <- cbind(base, mean_change_sd_exp = sd1, mean_change_sd_nexp = sd2)
  mixes <- list(
    sd_se = list(d = cbind(base, mean_change_sd_exp = sd1, mean_change_se_nexp = sd2 / sqrt(n2)), kind = "se"),
    se_sd = list(d = cbind(base, mean_change_se_exp = sd1 / sqrt(n1), mean_change_sd_nexp = sd2), kind = "se"),
    sd_ci = list(d = cbind(base, mean_change_sd_exp = sd1,
                           mean_change_ci_lo_nexp = -1 - tq2 * sd2 / sqrt(n2),
                           mean_change_ci_up_nexp = -1 + tq2 * sd2 / sqrt(n2)), kind = "ci"))
  for (m in c("g", "d", "md")) {
    for (std in c("bonett", "morris_dz")) {
      ref <- .mx_summary(sds, m, pre_post_to_smd = std)
      expect_identical(ref$info_used_crude, "mean_change_sd")
      for (nm in names(mixes)) {
        s <- .mx_summary(mixes[[nm]]$d, m, pre_post_to_smd = std)
        lab <- paste(nm, m, std)
        expect_equal(s$es_crude, ref$es_crude, tolerance = 1e-12, info = lab)
        expect_equal(s$se_crude, ref$se_crude, tolerance = 1e-12, info = lab)
        expect_identical(s$info_used_crude, paste0("mean_change_", mixes[[nm]]$kind), info = lab)
        expect_identical(s$n_estimations_crude, 1, info = lab)
      }
    }
  }
  # left alone when one route reads the row already
  se_both <- cbind(base, mean_change_se_exp = sd1 / sqrt(n1), mean_change_se_nexp = sd2 / sqrt(n2))
  expect_identical(.mx_summary(se_both, "g")$info_used_crude, "mean_change_se")
})
