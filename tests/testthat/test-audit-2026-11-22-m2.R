# Third correction round of the broad audit of 59f8bb0 (verification of 2026-11-22, findings with
# an "f"), corrector M2: the guidance and the records (attr "no_estimate", "user_no_se"). Every
# block fails on the tree the round started from (audit/2026-11-16-audit-large/verif2/tree_qh) and
# passes on the corrected one. The expected values are computed by hand beside each block.
skip_on_cran()

.m2_q <- function(e) suppressWarnings(suppressMessages(e))
.m2_run <- function(x, measure, ...) {
  x$study_id <- paste0("s", seq_len(nrow(x)))
  res <- .m2_q(convert_df(x, measure = measure, verbose = FALSE, ...))
  list(res = res, s = .m2_q(summary(res, flags = TRUE, guidance = TRUE)))
}
.m2_cause <- function(res, i) {
  ne <- attr(res, "no_estimate")
  as.character(ne$cause[ne$row == i])
}

test_that("fA-02: a native risk ratio that rr_to_or = 'grant' cannot convert is named, as the user value", {
  z <- qnorm(.975)
  # by hand: RR 3 (SE 0.3) at 0.2, point 0.6 and upper bound 3 exp(1.96 x 0.3) x 0.2 = 1.080; RR 4 at
  # 0.3, point 1.2; RR 2 (SE 0.2) at 0.2, upper bound 2 exp(0.392) 0.2 = 0.592, so Grant's odds ratio
  # 2 (1 - 0.2) / (1 - 2 x 0.2) = 2.6667
  expect_gt(3 * exp(z * .3) * .2, 1)
  x <- data.frame(rr = c(3, 3, 3, 4, 2, NA, NA), logrr_se = c(.3, NA, NA, .2, .2, NA, NA),
                  rr_ci_lo = c(NA, round(3 * exp(-z * .3), 3), NA, NA, NA, NA, NA),
                  rr_ci_up = c(NA, round(3 * exp(z * .3), 3), NA, NA, NA, NA, NA),
                  rr_pval = c(NA, NA, .01, NA, NA, NA, NA),
                  user_es_crude = c(NA, NA, NA, NA, NA, 3, 4), user_se_crude = c(NA, NA, NA, NA, NA, .3, .2),
                  user_es_original_measure_crude = c(NA, NA, NA, NA, NA, "rr", "rr"),
                  baseline_risk = c(.2, .2, .2, .3, .2, .2, .3))
  o <- .m2_run(x, "or", rr_to_or = "grant")
  for (i in 1:3) expect_identical(.m2_cause(o$res, i), "exposed_risk_bound_out_of_range", info = paste("row", i))
  expect_identical(.m2_cause(o$res, 4), "exposed_risk_out_of_range")
  expect_equal(o$s$es_crude[5], 2 * 0.8 / (1 - 0.4), tolerance = 1e-6)
  # one text with the user value of the same values (rows 6 and 7)
  u <- attr(o$res, "user_no_se")
  expect_identical(u$reason[u$row == 6], "exposed_risk_bound_out_of_range")
  tail_of <- function(f) sub("^.*?: ", "", f)
  expect_identical(tail_of(o$s$flags_crude[1]), tail_of(o$s$flags_crude[6]))
  expect_match(o$s$flags_crude[1], "the upper bound of its interval gives a risk of the event in the exposed group of 1 or more",
               fixed = TRUE)
  for (i in 1:4) {
    expect_false(grepl("for a reason the input checks do not name", o$s$es_guidance_crude[i], fixed = TRUE),
                 info = paste("row", i))
    expect_match(o$s$es_guidance_crude[i], "rr_to_or = 'grant'|outside 0 to 1", info = paste("row", i))
  }
  # the statistic of a model read on the risk ratio, the sister route
  o2 <- .m2_run(data.frame(rr = c(3, 4), logreg_t = c(3.66, 5), baseline_risk = c(.2, .3)), "or", rr_to_or = "grant")
  expect_identical(.m2_cause(o2$res, 1), "exposed_risk_bound_out_of_range")
  expect_identical(.m2_cause(o2$res, 2), "exposed_risk_out_of_range")
})

test_that("fA-03: a baseline risk of 1 is said read as missing, not an exposed risk outside 0 to 1", {
  # by hand: rr 1 x 1 = 1 and 1 - rd 0 = 1 are exposed risks of 1 (the ratio is defined): the cause is
  # the baseline risk, which every conversion reads only below 1
  x <- data.frame(rr = c(1, .5, NA, NA, NA), logrr_se = c(.2, .2, NA, NA, NA), or = c(NA, NA, 2, NA, NA),
                  logor_se = c(NA, NA, .3, NA, NA), rd = c(NA, NA, NA, 0, .2), rd_se = c(NA, NA, NA, .06, .06),
                  n_exp = 100, n_nexp = 100, baseline_risk = 1)
  o <- .m2_run(x[1:3, ], "rd")
  for (i in 1:3) {
    expect_identical(.m2_cause(o$res, i), "baseline_risk_out_of_range", info = paste("row", i))
    expect_match(o$s$flags_crude[i], "'baseline_risk' = 1 is read as missing", fixed = TRUE, info = paste("row", i))
    expect_false(grepl("outside 0 to 1", o$s$flags_crude[i], fixed = TRUE), info = paste("row", i))
  }
  o_rr <- .m2_run(x[4:5, ], "rr")
  for (i in 1:2) expect_identical(.m2_cause(o_rr$res, i), "baseline_risk_out_of_range", info = paste("row", i))
  # kept under correct_inputs = FALSE, a baseline risk of 1.2 is read as missing too
  o_f <- .m2_run(data.frame(rr = .5, logrr_se = .2, n_exp = 100, n_nexp = 100, baseline_risk = 1.2), "rd",
                 correct_inputs = FALSE)
  expect_identical(.m2_cause(o_f$res, 1), "baseline_risk_out_of_range")
  # the control: a baseline risk of 0.5 gives rd = 0.5 (1 - 0.5) = 0.25
  o_ok <- .m2_run(data.frame(rr = .5, logrr_se = .2, n_exp = 100, n_nexp = 100, baseline_risk = .5), "rd")
  expect_equal(o_ok$s$es_crude, 0.25, tolerance = 1e-8)
  # the user value: the reason names the baseline risk, and the guidance asks for no column the row has
  ou <- .m2_run(data.frame(user_es_crude = .5, user_se_crude = .2, user_es_original_measure_crude = "rr",
                           baseline_risk = 1), "nnt")
  u <- attr(ou$res, "user_no_se")
  expect_identical(u$reason, "baseline_risk_out_of_range")
  expect_true(is.na(u$needs))
  expect_false(grepl("add 'baseline_risk'", ou$s$es_guidance_crude, fixed = TRUE))
  expect_match(ou$s$es_guidance_crude, "'baseline_risk' = 1 is read as missing", fixed = TRUE)
  # a partial row: no advice of the routes of the risk ratio, which, followed, give nothing
  op <- .m2_run(data.frame(rr = .5, baseline_risk = 1, n_exp = 100, n_nexp = 100), "rd")
  expect_match(op$s$es_guidance_crude, "'baseline_risk' = 1 is read as missing", fixed = TRUE)
  expect_false(grepl("logrr_se|rr_pval|logreg_t", op$s$es_guidance_crude))
  op2 <- .m2_run(data.frame(rr = .5, logrr_se = .2, baseline_risk = 1, n_exp = 100, n_nexp = 100), "rd")
  expect_true(is.na(op2$s$es_crude))
})

test_that("fA-04: a user odds ratio under or_to_cor = 'lipsey_cooper' without a size asks for n_sample", {
  # by hand: d = log(2.83) sqrt(3) / pi = 0.5735, r = d / sqrt(d^2 + 4) = 0.2757 (two groups of 150)
  d <- log(2.83) * sqrt(3) / pi
  r_hand <- d / sqrt(d^2 + 4)
  for (m in c("r", "z")) {
    x <- data.frame(user_es_crude = 2.83, user_se_crude = 0.4004, user_es_original_measure_crude = "or")
    o <- .m2_run(x, m, or_to_cor = "lipsey_cooper")
    u <- attr(o$res, "user_no_se")
    expect_identical(u$reason, "no_sizes", info = m)
    expect_identical(u$needs, "n_sample", info = m)
    expect_match(o$s$es_guidance_crude, "add 'n_sample'", fixed = TRUE, info = m)
    expect_false(grepl("do not name", o$s$es_guidance_crude, fixed = TRUE), info = m)
    # the advice followed gives the correlation
    x$n_sample <- 300
    o2 <- .m2_run(x, m, or_to_cor = "lipsey_cooper")
    expect_equal(o2$s$es_crude, if (m == "r") r_hand else atanh(r_hand), tolerance = 1e-4, info = m)
  }
  # the other formulas read no size: the estimate without one
  o3 <- .m2_run(data.frame(user_es_crude = 2.83, user_se_crude = 0.4004, user_es_original_measure_crude = "or"), "r")
  expect_true(is.finite(o3$s$es_crude))
})

test_that("fA-05: the detail of a refusal reaches the guidance of a user value, as the warning", {
  x <- data.frame(user_es_crude = 10.358, user_ci_lo_crude = 8.602, user_ci_up_crude = 12.503,
                  user_es_original_measure_crude = "or", n_exp = 2109, n_nexp = 7745)
  o <- .m2_run(x, "rr", or_to_rr = "metaumbrella_exp")
  fr <- attr(o$res, "or_rr_fit_refused")
  expect_identical(fr$detail[fr$route == "user_input_crude"], "read")
  expect_match(o$s$es_guidance_crude, "cannot be ruled out", fixed = TRUE)
  expect_false(grepl("too large to be searched", o$s$es_guidance_crude, fixed = TRUE))
})

test_that("fA-06: a risk ratio or a user value whose exposed risk is outside 0 to 1 is not asked for a standard error", {
  # by hand: 4 x 0.3 = 1.2 and 0.3 - 0.4 = -0.1
  for (m in c("rd", "nnt")) {
    o <- .m2_run(data.frame(rr = 4, baseline_risk = .3, n_exp = 100, n_nexp = 100), m)
    expect_match(o$s$es_guidance_crude, "(rr x baseline_risk) of 1.2", fixed = TRUE, info = m)
    expect_false(grepl("logrr_se|rr_pval|logreg_t", o$s$es_guidance_crude), info = m)
    # the advice withdrawn gave nothing
    o2 <- .m2_run(data.frame(rr = 4, logrr_se = .2, baseline_risk = .3, n_exp = 100, n_nexp = 100), m)
    expect_true(is.na(o2$s$es_crude), info = m)
  }
  # under or with rr_to_or = "grant", the point outside 0 to 1
  og <- .m2_run(data.frame(rr = 4, baseline_risk = .3, n_exp = 100, n_nexp = 100), "or", rr_to_or = "grant")
  expect_match(og$s$es_guidance_crude, "rr_to_or = 'grant' gives no odds ratio", fixed = TRUE)
  expect_false(grepl("logrr_se", og$s$es_guidance_crude, fixed = TRUE))
  # the control: rr 2 at 0.3 is asked for its standard error, which gives rd = 0.3 (1 - 2) = -0.3
  oc <- .m2_run(data.frame(rr = 2, baseline_risk = .3, n_exp = 100, n_nexp = 100), "rd")
  expect_match(oc$s$es_guidance_crude, "logrr_se", fixed = TRUE)
  oc2 <- .m2_run(data.frame(rr = 2, logrr_se = .2, baseline_risk = .3, n_exp = 100, n_nexp = 100), "rd")
  expect_equal(oc2$s$es_crude, -0.3, tolerance = 1e-8)
  # the user values without a standard error
  cases <- list(list(v = .4, t = "rd", m = c("or", "rr")), list(v = 4, t = "rr", m = c("rd", "nnt")))
  for (cs in cases) for (m in cs$m) {
    ou <- .m2_run(data.frame(user_es_crude = cs$v, user_es_original_measure_crude = cs$t, baseline_risk = .3,
                             n_exp = 100, n_nexp = 100), m)
    u <- attr(ou$res, "user_no_se")
    expect_identical(u$reason, "exposed_risk_out_of_range", info = paste(cs$t, m))
    expect_false(grepl("user_se_crude", ou$s$es_guidance_crude, fixed = TRUE), info = paste(cs$t, m))
  }
  # a user risk ratio of 2 at 0.3 without an SE is asked for it, and with it gives rd = -0.3
  ou <- .m2_run(data.frame(user_es_crude = 2, user_es_original_measure_crude = "rr", baseline_risk = .3), "rd")
  expect_identical(attr(ou$res, "user_no_se")$reason, "no_se")
  ou2 <- .m2_run(data.frame(user_es_crude = 2, user_se_crude = .2, user_es_original_measure_crude = "rr",
                            baseline_risk = .3), "rd")
  expect_equal(ou2$s$es_crude, -0.3, tolerance = 1e-8)
})

test_that("fC-03: the sisters of a cause carried by a shared column are not offered when they share it", {
  # the row of the finding: an ANCOVA model with one residual degree of freedom (3 + 3 - 2 - 3 = 1)
  # under g, where J(1) does not exist for any adjusted route
  b <- data.frame(ancova_mean_exp = 10, ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3.2,
                  cov_outcome_r = .3, n_cov_ancova = 3, n_exp = 3, n_nexp = 3)
  o <- .m2_run(b, "g")
  g <- o$s$es_guidance_adjusted
  expect_match(g, "ANCOVA residual df = 1", fixed = TRUE)
  expect_false(grepl("add '", g, fixed = TRUE))
  # the advice withdrawn gave nothing
  o2 <- .m2_run(cbind(b, ancova_mean_se_exp = 1.7, ancova_mean_se_nexp = 1.8), "g")
  expect_true(is.na(o2$s$es_adjusted))
  a <- data.frame(ancova_md = 2, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2, cov_outcome_r = .3,
                  n_cov_ancova = 97, n_exp = 40, n_nexp = 60)
  ga <- .m2_run(a, "g")$s$es_guidance_adjusted
  expect_false(grepl("ancova_md_sd|ancova_md_se|ancova_md_pval", ga))
  # a group of 2 under g: the change routes of two groups are not offered beside a complete paired t
  # (each group corrected by J(1)), the endpoint means are (J of the two groups together)
  p <- data.frame(paired_t_exp = 4.2, paired_t_nexp = 1.1, n_exp = 2, n_nexp = 60, mean_change_exp = 2,
                  mean_change_nexp = .5, mean_exp = 10, mean_nexp = 8, r_pre_post_exp = .6, r_pre_post_nexp = .6)
  gp <- .m2_run(p, "g")$s$es_guidance_crude
  expect_false(grepl("Mean change + SDs of two groups", gp, fixed = TRUE))
  expect_match(gp, "Means + SDs of two groups", fixed = TRUE)
  op <- .m2_run(cbind(p, mean_sd_exp = 3, mean_sd_nexp = 3.2), "g")
  expect_true(is.finite(op$s$es_crude))
  oc <- .m2_run(cbind(p, mean_change_sd_exp = 3, mean_change_sd_nexp = 3), "g")
  expect_true(is.na(oc$s$es_crude))
  # under z the advices stay: the cause there is the value (a biserial correlation above 1), and the
  # standard errors of a group of 2, coherent with its size, give a z (SD 3: SE 3 / sqrt(2))
  cz <- data.frame(mean_change_exp = 2, mean_change_ci_lo_exp = 1.05, mean_change_ci_up_exp = 2.95,
                   mean_change_nexp = .5, mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27,
                   n_exp = 2, n_nexp = 60, r_pre_post_exp = .6, r_pre_post_nexp = .6)
  gz <- .m2_run(cz, "z")$s$es_guidance_crude
  expect_match(gz, "add 'mean_change_se_exp' + 'mean_change_se_nexp'", fixed = TRUE)
  oz <- .m2_run(data.frame(mean_change_exp = 2, mean_change_se_exp = 3 / sqrt(2), mean_change_nexp = .5,
                           mean_change_se_nexp = .39, n_exp = 2, n_nexp = 60, r_pre_post_exp = .6,
                           r_pre_post_nexp = .6), "z")
  expect_true(is.finite(oz$s$es_crude))
})

test_that("fC-04: the statistic of a model read on a risk ratio is neither offered nor silent under d, g, r, z", {
  x <- data.frame(rr = 1.6, rr_ci_lo = .896, rr_ci_up = 2.86, baseline_risk = .25, n_exp = 40, n_nexp = 60,
                  n_cases = 31, n_controls = 69)
  for (m in c("d", "g", "r", "z")) {
    o <- .m2_run(x, m)
    expect_false(grepl("logreg_t", o$s$es_guidance_crude, fixed = TRUE), info = m)
    oc <- .m2_run(transform(x, logreg_t = 1.589), m)
    expect_true(is.na(oc$s$es_crude), info = m)
    expect_identical(.m2_cause(oc$res, 1), "logreg_rr_no_smd", info = m)
    expect_false(grepl("for a reason the input checks do not name", oc$s$es_guidance_crude, fixed = TRUE), info = m)
    expect_match(oc$s$flags_crude, "'logreg_t' = 1.589", fixed = TRUE, info = m)
  }
  # the same row gives its risk ratio under rr (the note says so)
  orr <- .m2_run(transform(x, logreg_t = 1.589), "rr")
  expect_equal(orr$s$es_crude, 1.6, tolerance = 1e-8)
  # the replay of the advice keeps it on an odds ratio, which gives d = log(2) sqrt(3) / pi = 0.3822,
  # and on a risk ratio under rr
  replay <- metaConvert:::.guidance_replay_gives
  expect_true(replay("logreg_t", list(or = 2, n_exp = 40, n_nexp = 60), "logreg_t", "d"))
  expect_false(replay("logreg_t", list(rr = 1.6, n_exp = 40, n_nexp = 60), "logreg_t", "d"))
  expect_true(replay("logreg_t", list(rr = 1.6, n_exp = 40, n_nexp = 60), "logreg_t", "logrr"))
  oo2 <- .m2_run(data.frame(or = 2, logreg_t = 1.577, n_exp = 40, n_nexp = 60), "d")
  expect_equal(oo2$s$es_crude, log(2) * sqrt(3) / pi, tolerance = 1e-8)
})

test_that("fE-03: a negative n_covariates kept under correct_inputs = FALSE is named by the guidance", {
  for (m in c("rp", "zp")) {
    o <- .m2_run(data.frame(n_sample = 40, linreg_t = 2.5, n_covariates = -1), m, correct_inputs = FALSE)
    expect_true(is.na(o$s$es_crude), info = m)
    expect_match(o$s$es_guidance_crude, "Linear regression t-value [complete input] gives no effect size. Negative input: 'n_covariates' = -1",
                 fixed = TRUE, info = m)
  }
  # a blank n_covariates is 0 and is never asked for
  o2 <- .m2_run(data.frame(linreg_t = 2.5), "rp")
  expect_match(o2$s$es_guidance_crude, "only add 'n_sample'", fixed = TRUE)
  expect_false(grepl("n_covariates", o2$s$es_guidance_crude, fixed = TRUE))
})
