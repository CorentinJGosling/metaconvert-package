# AUDIT-2026-09-07, fix plan items 9 and 10. Every assertion below fails on the
# pre-fix tree.
#
# 9.  The Glass standardisers (smd_denom = "glass" / "glass_robust") DIVIDE by the
#     control SD; a negative control SD / SE or a transposed control CI sign-flipped
#     d, g, r, z and logOR beside a correct positive SE. The pooled branch squares its
#     SDs, so the guard sweep (default smd_denom only) never saw it.
# 10. Length-1 per-row arguments were subset by row index or fed to ifelse() (whose
#     length follows its test): a scalar n beside a vector of means blanked d/g from
#     row 2 on, a scalar first argument collapsed every row onto row 1, a scalar
#     reverse flag or baseline_rate did the same. Direct-call only; the package's own
#     convention is to recycle length-1 arguments and error on any other mismatch.

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.same <- function(a, b, cols, info = "") {
  for (k in cols) expect_equal(a[[k]], b[[k]], tolerance = 1e-12, info = paste(info, k))
}
smd_cols <- c("d", "d_se", "d_ci_lo", "d_ci_up", "g", "g_se", "r", "z", "logor")

# ---- item 10: the endpoint family -----------------------------------------------------
test_that("a length-1 n or arm SD beside a vector of means gives every row on the means family", {
  m1 <- c(5, 2.2, -1); s1 <- c(2, 1.1, 0.8); m2 <- c(4, 2.6, -1.4); s2 <- c(2.4, 1.3, 0.9)
  ref <- .quiet(es_from_means_sd(m1, s1, m2, s2, n_exp = rep(40, 3), n_nexp = rep(40, 3)))
  one <- .quiet(es_from_means_sd(m1, s1, m2, s2, n_exp = 40, n_nexp = 40))
  .same(one, ref, c(smd_cols, "md", "md_se"), "scalar n")
  expect_false(anyNA(one$d))
  sd1 <- .quiet(es_from_means_sd(m1, s1, m2, mean_sd_nexp = 2, n_exp = rep(40, 3), n_nexp = rep(40, 3)))
  sd1_ref <- .quiet(es_from_means_sd(m1, s1, m2, rep(2, 3), n_exp = rep(40, 3), n_nexp = rep(40, 3)))
  .same(sd1, sd1_ref, smd_cols, "scalar SD")
  skip_if_not_installed("metafor")
  expect_equal(one$g, as.numeric(metafor::escalc(measure = "SMD", m1i = m1, sd1i = s1, n1i = rep(40, 3),
                                                  m2i = m2, sd2i = s2, n2i = rep(40, 3))$yi), tolerance = 1e-10)
  # the delegating routes inherit it
  se <- .quiet(es_from_means_se(mean_exp = c(2.3, 2.5), mean_se_exp = .3, mean_nexp = 1.9,
                                mean_se_nexp = .2, n_exp = 20, n_nexp = 25))
  se_ref <- .quiet(es_from_means_se(mean_exp = c(2.3, 2.5), mean_se_exp = c(.3, .3),
                                    mean_nexp = c(1.9, 1.9), mean_se_nexp = c(.2, .2),
                                    n_exp = c(20, 20), n_nexp = c(25, 25)))
  .same(se, se_ref, smd_cols, "means_se")
  ci <- .quiet(es_from_means_ci(mean_exp = c(2.3, 2.5), mean_ci_lo_exp = c(1.7, 1.9),
                                mean_ci_up_exp = c(2.9, 3.1), mean_nexp = 1.9,
                                mean_ci_lo_nexp = 1.5, mean_ci_up_nexp = 2.3, n_exp = 20, n_nexp = 25))
  expect_false(anyNA(ci$d)); expect_length(ci$d, 2)
  pm <- .quiet(es_from_plot_means(n_exp = 20, n_nexp = 25, plot_mean_exp = c(89, 90),
                                  plot_mean_nexp = 104, plot_mean_sd_lo_exp = c(69, 70),
                                  plot_mean_sd_up_exp = c(109, 110), plot_mean_sd_lo_nexp = 83,
                                  plot_mean_sd_up_nexp = 125))
  expect_false(anyNA(pm$d)); expect_false(anyNA(pm$md)); expect_length(pm$d, 2)
  mq <- .quiet(es_from_med_quarts(q1_exp = c(2, 3), med_exp = c(4, 5), q3_exp = c(6, 7), n_exp = 30,
                                  q1_nexp = 1, med_nexp = 3, q3_nexp = 5, n_nexp = 30))
  expect_false(anyNA(mq$d)); expect_length(mq$d, 2)
  # a genuinely incompatible length is an error, never a silent NA
  expect_error(es_from_means_sd(m1, s1, m2, s2, n_exp = c(40, 40), n_nexp = 40), "n_exp")
})

test_that("a length-1 n_sample gives every row a proportion SE", {
  p <- .quiet(es_from_prop_single_group(prop = c(.2, .3, .4), n_sample = 200))
  ref <- .quiet(es_from_prop_single_group(prop = c(.2, .3, .4), n_sample = rep(200, 3)))
  expect_equal(p$prop_se, ref$prop_se); expect_false(anyNA(p$prop_se))
  pc <- .quiet(es_from_prop_single_group_counts(n_cases = c(20, 30), n_sample = 100))
  expect_false(anyNA(pc$prop_se))
})

# ---- item 10: the pre/post family -----------------------------------------------------
test_that("a length-1 first argument no longer collapses the pre/post and paired routes onto row 1", {
  ref <- .quiet(es_from_means_sd_pre_post(c(10, 10), c(12, 13), c(5, 5), c(6, 6), c(10, 10), c(11, 11),
                                          c(5, 5), c(5, 5), c(40, 40), c(35, 35), c(.5, .5), c(.4, .4)))
  one <- .quiet(es_from_means_sd_pre_post(10, c(12, 13), 5, 6, c(10, 10), c(11, 11), 5, 5, 40, 35, .5, .4))
  .same(one, ref, c("d", "d_se", "g", "g_se", "md", "md_se"), "pre_post")
  expect_true(one$d[1] != one$d[2])
  mc <- .quiet(es_from_mean_change_sd(2, 5, c(1, 1.5), 5, .5, .4, 40, 35))
  mc_ref <- .quiet(es_from_mean_change_sd(c(2, 2), c(5, 5), c(1, 1.5), c(5, 5), c(.5, .5), c(.4, .4),
                                          c(40, 40), c(35, 35)))
  .same(mc, mc_ref, c("d", "d_se", "g", "md"), "mean_change")
  se <- .quiet(es_from_means_se_pre_post(10, c(12, 13), 1, 1.2, c(10, 10), c(11, 11), 1, 1, 40, 35, .5, .4))
  expect_true(se$d[1] != se$d[2])
  pt <- .quiet(es_from_paired_t(2.5, c(1.1, 1.5), 40, 35, .5, .4))
  pt_ref <- .quiet(es_from_paired_t(c(2.5, 2.5), c(1.1, 1.5), c(40, 40), c(35, 35), c(.5, .5), c(.4, .4)))
  .same(pt, pt_ref, c("d", "d_se", "g", "g_se"), "paired_t")
  ptp <- .quiet(es_from_paired_t_pval(.01, c(.3, .05), 40, 35, .5, .4))
  ptp_ref <- .quiet(es_from_paired_t_pval(c(.01, .01), c(.3, .05), c(40, 40), c(35, 35), c(.5, .5), c(.4, .4)))
  expect_equal(nrow(ptp), 2)
  .same(ptp, ptp_ref, c("d", "d_se", "g"), "paired_t_pval")
  pfp <- .quiet(es_from_paired_f_pval(.01, c(.3, .05), 40, 35, .5, .4))
  expect_equal(nrow(pfp), 2)
  .same(pfp, ptp_ref, c("d", "d_se", "g"), "paired_f_pval")
  pf <- .quiet(es_from_paired_f(6.25, c(1.21, 2.25), 40, 35, .5, .4))
  expect_equal(nrow(pf), 2)
  .same(pf, pt_ref, c("d", "d_se", "g"), "paired_f")
})

test_that("a scalar reverse_paired_t on the single-group route equals omitting it", {
  a <- .quiet(es_from_paired_t_single_group(paired_t_exp = c(1.5, -5.314891862, 2.2),
                                            n_exp = c(50, 135, 80),
                                            r_pre_post_exp = c(.30, .7198391935, .50)))
  b <- .quiet(es_from_paired_t_single_group(paired_t_exp = c(1.5, -5.314891862, 2.2),
                                            n_exp = c(50, 135, 80),
                                            r_pre_post_exp = c(.30, .7198391935, .50),
                                            reverse_paired_t = FALSE))
  .same(b, a, c("d", "d_se", "d_ci_lo", "d_ci_up", "g", "g_se", "g_ci_lo", "g_ci_up"), "rev scalar")
  expect_equal(a$d, c(1.5, -5.314891862, 2.2) * sqrt(2 * (1 - c(.30, .7198391935, .50)) / c(50, 135, 80)),
               tolerance = 1e-8)
  c2 <- .quiet(es_from_paired_t_single_group(paired_t_exp = c(1.5, -5.314891862, 2.2),
                                             n_exp = c(50, 135, 80),
                                             r_pre_post_exp = c(.30, .7198391935, .50),
                                             reverse_paired_t = TRUE))
  expect_equal(c2$d, -a$d)
})

# ---- item 10: user routes and cases_time --------------------------------------------------
test_that("scalar companions are recycled on the user routes and on es_from_cases_time()", {
  u <- .quiet(es_from_user_crude(user_es_original_measure_crude = c("d", "d", "d"),
                                 user_es_crude = c(.2, .4, .6), user_se_crude = 0.15,
                                 user_es_target_measure_crude = "g", n_exp = 30, n_nexp = 30))
  u_ref <- .quiet(es_from_user_crude(user_es_original_measure_crude = c("d", "d", "d"),
                                     user_es_crude = c(.2, .4, .6), user_se_crude = rep(0.15, 3),
                                     user_es_target_measure_crude = "g", n_exp = rep(30, 3), n_nexp = rep(30, 3)))
  .same(u, u_ref, c("g", "g_se"), "user d")
  expect_false(anyNA(u$g))
  # a scalar type beside a vector of estimates
  u2 <- .quiet(es_from_user_crude(user_es_original_measure_crude = "d", user_es_crude = c(.2, .4, .6),
                                  user_se_crude = 0.15, user_es_target_measure_crude = "g",
                                  n_exp = 30, n_nexp = 30))
  .same(u2, u_ref, c("g", "g_se"), "scalar type")
  uo <- .quiet(es_from_user_crude(user_es_original_measure_crude = c("or", "or"), user_es_crude = c(.5, 2),
                                  user_se_crude = 0.2, user_es_target_measure_crude = "nnt",
                                  baseline_risk = 0.2))
  expect_false(anyNA(uo$nnt))
  ua <- .quiet(es_from_user_adj(user_es_original_measure_adj = c("d", "d"), user_es_adj = c(.2, .4),
                                user_se_adj = 0.15, user_es_target_measure_adj = "g", n_exp = 30, n_nexp = 30))
  expect_false(anyNA(ua$g))

  ct <- .quiet(es_from_cases_time(n_cases_exp = c(20, 10, 30), n_cases_nexp = c(40, 40, 40),
                                  time_exp = 100, time_nexp = 100, baseline_rate = 0.4))
  ct_ref <- .quiet(es_from_cases_time(n_cases_exp = c(20, 10, 30), n_cases_nexp = c(40, 40, 40),
                                      time_exp = rep(100, 3), time_nexp = rep(100, 3), baseline_rate = rep(0.4, 3)))
  .same(ct, ct_ref, c("logirr", "logirr_se", "rd", "rd_se", "nnt", "nnt_se"), "cases_time")
  expect_equal(ct$rd, 0.4 * (1 - exp(ct$logirr)), tolerance = 1e-10)
  expect_equal(ct$nnt, c(5, 10 / 3, 10), tolerance = 1e-10)
})

# ---- item 9: Glass guards --------------------------------------------------------------
test_that("the Glass standardisers neutralise an impossible control dispersion instead of flipping the sign", {
  ref <- .quiet(es_from_means_sd(2.3, 1.2, 1.9, 0.9, 18, 31, smd_denom = "glass"))
  expect_gt(ref$d, 0)
  skip_if_not_installed("metafor")
  expect_equal(ref$g, as.numeric(metafor::escalc(measure = "SMD1", m1i = 2.3, sd1i = 1.2, n1i = 18,
                                                  m2i = 1.9, sd2i = 0.9, n2i = 31)$yi), tolerance = 1e-10)
  for (dn in c("glass", "glass_robust")) {
    neg_sd <- .quiet(es_from_means_sd(2.3, 1.2, 1.9, -0.9, 18, 31, smd_denom = dn))
    expect_true(is.na(neg_sd$d), info = dn); expect_true(is.na(neg_sd$g), info = dn)
    neg_se <- .quiet(es_from_means_se(2.3, 1.2 / sqrt(18), 1.9, -0.9 / sqrt(31), 18, 31, smd_denom = dn))
    expect_true(is.na(neg_se$d), info = dn)
    # a transposed control CI is the same interval
    cil1 <- 2.3 - qt(.975, 17) * 1.2 / sqrt(18); ciu1 <- 2.3 + qt(.975, 17) * 1.2 / sqrt(18)
    cil2 <- 1.9 - qt(.975, 30) * 0.9 / sqrt(31); ciu2 <- 1.9 + qt(.975, 30) * 0.9 / sqrt(31)
    ok <- .quiet(es_from_means_ci(2.3, cil1, ciu1, 1.9, cil2, ciu2, 18, 31, smd_denom = dn))
    tr <- .quiet(es_from_means_ci(2.3, cil1, ciu1, 1.9, ciu2, cil2, 18, 31, smd_denom = dn))
    .same(tr, ok, c("d", "g", "g_se", "g_ci_lo", "g_ci_up", "r", "z", "logor", "md"), dn)
    expect_gt(tr$d, 0, label = dn)
  }
  # through convert_df(correct_inputs = FALSE), the mode that preserves the raw value
  d <- data.frame(study_id = c("ok", "neg_sd"), mean_exp = 2.3, mean_sd_exp = 1.2, mean_nexp = 1.9,
                  mean_sd_nexp = c(0.9, -0.9), n_exp = 18, n_nexp = 31)
  s <- as.data.frame(.quiet(summary(.quiet(convert_df(d, measure = "g", smd_denom = "glass",
                                                       correct_inputs = FALSE, verbose = FALSE)), flags = TRUE)))
  expect_gt(s$es_crude[1], 0)
  expect_true(is.na(s$es_crude[2]))
})
