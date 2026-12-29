# Fixes of the continuous routes, audit of 2026-11-02 (second pass, corrector FX1):
# A-01 .. A-08 (Q1), MAIN-01, MAIN-02. Every block fails on d2d8d14. Expected values are
# computed by hand, by metafor or by meta, never by the corrected function.

# ---------------------------------------------------------------------------------------
test_that("A-08 / Q1: the median routes recreate the means of Luo et al. (2018) by default, as meta::metacont()", {
  skip_if_not_installed("meta")
  # quartiles (S2)
  m1 <- suppressWarnings(meta::metacont(n.e = 30, median.e = 5, q1.e = 3, q3.e = 8,
                                        n.c = 25, median.c = 4, q1.c = 2, q3.c = 7,
                                        method.mean = "Luo", sm = "MD"))
  r1 <- es_from_med_quarts(q1_exp = 3, med_exp = 5, q3_exp = 8, n_exp = 30,
                           q1_nexp = 2, med_nexp = 4, q3_nexp = 7, n_nexp = 25)
  expect_equal(r1$md, m1$TE, tolerance = 1e-10)
  expect_equal(r1$md_se, m1$seTE, tolerance = 1e-10)
  # range (S1)
  m2 <- suppressWarnings(meta::metacont(n.e = 40, median.e = 5, min.e = 1, max.e = 20,
                                        n.c = 60, median.c = 4, min.c = 0, max.c = 15,
                                        method.mean = "Luo", sm = "MD"))
  r2 <- es_from_med_min_max(min_exp = 1, med_exp = 5, max_exp = 20, n_exp = 40,
                            min_nexp = 0, med_nexp = 4, max_nexp = 15, n_nexp = 60)
  expect_equal(r2$md, m2$TE, tolerance = 1e-10)
  expect_equal(r2$md_se, m2$seTE, tolerance = 1e-10)
  # five numbers (S3); the package keeps the SD of Wan et al. (2014), meta's default is Shi's
  m3 <- suppressWarnings(meta::metacont(n.e = 40, median.e = 5, q1.e = 3, q3.e = 9, min.e = 1, max.e = 20,
                                        n.c = 60, median.c = 4, q1.c = 2, q3.c = 7, min.c = 0, max.c = 15,
                                        method.mean = "Luo", method.sd = "Wan", sm = "MD"))
  r3 <- es_from_med_min_max_quarts(q1_exp = 3, med_exp = 5, q3_exp = 9, min_exp = 1, max_exp = 20, n_exp = 40,
                                   q1_nexp = 2, med_nexp = 4, q3_nexp = 7, min_nexp = 0, max_nexp = 15, n_nexp = 60)
  expect_equal(r3$md, m3$TE, tolerance = 1e-10)
  expect_equal(r3$md_se, m3$seTE, tolerance = 1e-10)
  # the weights of Luo et al. written out by hand, per arm
  w <- 4 / (4 + 40^0.75)
  expect_equal(metaConvert:::.mean_sd_from_range(1, 5, 20, 40)$mean, w * 21 / 2 + (1 - w) * 5)
  w <- 0.7 + 0.39 / 30
  expect_equal(metaConvert:::.mean_sd_from_quarts(3, 5, 8, 30)$mean, w * 11 / 2 + (1 - w) * 5)
  w1 <- 2.2 / (2.2 + 40^0.75); w2 <- 0.7 - 0.72 / 40^0.55
  expect_equal(metaConvert:::.mean_sd_from_five(1, 3, 5, 9, 20, 40)$mean,
               w1 * 21 / 2 + w2 * 12 / 2 + (1 - w1 - w2) * 5)
  # pool_arms() reads the same helper
  q <- metaConvert:::.mean_sd_from_quantiles(min = 1, q1 = NA, med = 5, q3 = NA, max = 20, n = 40)
  expect_equal(q$mean, 4 / (4 + 40^0.75) * 21 / 2 + (1 - 4 / (4 + 40^0.75)) * 5)
  expect_identical(q$method, "med_min_max")
})

test_that("A-08 / Q1: med_to_mean = 'wan' keeps the formulas of Wan et al. (2014) / Hozo et al. (2005); case and spaces folded, other values refused", {
  hozo <- function(a, m, b, n) (a + 2 * m + b) / 4 + (a - 2 * m + b) / (4 * n)
  r1 <- es_from_med_quarts(3, 5, 8, 30, 2, 4, 7, 25, med_to_mean = " Wan")
  expect_equal(r1$md, (3 + 5 + 8) / 3 - (2 + 4 + 7) / 3)
  r2 <- es_from_med_min_max(1, 5, 20, 40, 0, 4, 15, 60, med_to_mean = "wan")
  expect_equal(r2$md, hozo(1, 5, 20, 40) - hozo(0, 4, 15, 60))
  r3 <- es_from_med_min_max_quarts(3, 5, 9, 1, 20, 40, 2, 4, 7, 0, 15, 60, med_to_mean = "WAN")
  expect_equal(r3$md, (1 + 6 + 10 + 18 + 20) / 8 - (0 + 4 + 8 + 14 + 15) / 8)
  # the standard deviations do not depend on the mean estimator
  expect_equal(es_from_med_quarts(3, 5, 8, 30, 2, 4, 7, 25, med_to_mean = "luo")$md_se, r1$md_se)
  expect_equal(es_from_med_min_max(1, 5, 20, 40, 0, 4, 15, 60, med_to_mean = "luo")$md_se, r2$md_se)
  # one value per row
  rr <- es_from_med_min_max(c(1, 1), 5, 20, 40, 0, 4, 15, 60, med_to_mean = c("wan", "luo"))
  expect_equal(rr$md[1], r2$md)
  expect_equal(rr$md[2], es_from_med_min_max(1, 5, 20, 40, 0, 4, 15, 60)$md)
  # the validator FX5 reuses for convert_df() and pool_arms()
  expect_identical(metaConvert:::.validate_med_to_mean(c(" LUO ", "wan")), c("luo", "wan"))
  expect_error(es_from_med_quarts(3, 5, 8, 30, 2, 4, 7, 25, med_to_mean = "hozo"),
               "'med_to_mean' must be \"luo\" or \"wan\", not 'hozo'.", fixed = TRUE)
  expect_error(metaConvert:::.validate_med_to_mean(NA, "pool_mean"), "'pool_mean' must be", fixed = TRUE)
  q <- metaConvert:::.mean_sd_from_quantiles(min = 1, q1 = NA, med = 5, q3 = NA, max = 20, n = 40,
                                             method = "wan")
  expect_equal(q$mean, hozo(1, 5, 20, 40))
})

# ---------------------------------------------------------------------------------------
test_that("A-06: a transposed q1/q3 or min/max gives no effect size, as the help page says", {
  r <- es_from_med_min_max_quarts(q1_exp = 1.3, med_exp = 0.5, q3_exp = -0.2, min_exp = -1.6, max_exp = 3.2,
                                  n_exp = 30, q1_nexp = -0.7, med_nexp = 0, q3_nexp = 0.7,
                                  min_nexp = -2, max_nexp = 2.1, n_nexp = 30)
  expect_true(is.na(r$d))
  expect_true(is.na(r$g))
  expect_true(is.na(r$md_se))
  expect_true(is.na(metaConvert:::.mean_sd_from_five(-1.6, 1.3, 0.5, -0.2, 3.2, 30)$sd))
  expect_true(is.na(metaConvert:::.mean_sd_from_quarts(1.3, 0.5, -0.2, 30)$sd))
  expect_true(is.na(metaConvert:::.mean_sd_from_range(3.2, 0.5, -1.6, 30)$sd))
  # the same summary in the right order is used
  ok <- es_from_med_min_max_quarts(-0.2, 0.5, 1.3, -1.6, 3.2, 30, -0.7, 0, 0.7, -2, 2.1, 30)
  expect_false(is.na(ok$d))
})

# ---------------------------------------------------------------------------------------
test_that("A-01: an ANCOVA without residual df (or with a negative covariate count) gives no mean difference either", {
  chk <- function(es, label) {
    expect_true(all(is.na(c(es$md, es$md_se, es$md_ci_lo, es$md_ci_up))), info = label)
    expect_true(is.na(es$d), info = label)
  }
  q <- 18   # N - 2 with N = 20
  suppressWarnings({
    chk(es_from_ancova_md_sd(2, 3, cov_outcome_r = .5, n_cov_ancova = q, n_exp = 10, n_nexp = 10), "md_sd")
    chk(es_from_ancova_md_sd_pooled_crude(2, 3, cov_outcome_r = .5, n_cov_ancova = q, n_exp = 10, n_nexp = 10), "md_sd_pooled")
    chk(es_from_ancova_md_sd_crude(2, 3, 3, cov_outcome_r = .5, n_cov_ancova = q, n_exp = 10, n_nexp = 10), "md_sd_crude")
    chk(es_from_ancova_means_sd_crude(10, 10, 12, 10, 3, 3, cov_outcome_r = .5, n_cov_ancova = q), "means_sd_crude")
    chk(es_from_ancova_md_se(2, 1.3, cov_outcome_r = .5, n_cov_ancova = q, n_exp = 10, n_nexp = 10), "md_se")
    chk(es_from_ancova_means_sd(10, 10, 12, 10, 3, 3, cov_outcome_r = .5, n_cov_ancova = q), "means_sd")
    chk(es_from_ancova_means_se(10, 10, 12, 10, .9, .9, cov_outcome_r = .5, n_cov_ancova = q), "means_se")
    chk(es_from_ancova_means_sd_pooled_adj(12, 10, 3, .5, q, 10, 10), "pooled_adj")
    chk(es_from_ancova_means_sd_pooled_crude(12, 10, 3, .5, q, 10, 10), "pooled_crude")
    chk(es_from_plot_ancova_means(n_exp = 10, n_nexp = 10, plot_ancova_mean_exp = 12, plot_ancova_mean_nexp = 10,
                                  plot_ancova_mean_sd_lo_exp = 9, plot_ancova_mean_sd_lo_nexp = 7,
                                  plot_ancova_mean_sd_up_exp = 15, plot_ancova_mean_sd_up_nexp = 13,
                                  cov_outcome_r = .5, n_cov_ancova = q), "plot_ancova_means")
    # a negative count, the other half of .es_from_d()'s rule
    chk(es_from_ancova_md_sd(2, 3, .5, -1, 10, 10), "md_sd q < 0")
    chk(es_from_ancova_means_sd_pooled_adj(12, 10, 3, .5, -1, 10, 10), "pooled_adj q < 0")
    chk(es_from_ancova_means_sd(10, 10, 12, 10, 3, 3, .5, -1), "means_sd q < 0")
  })
  # one residual df left: md and its t(1) interval stay
  e <- suppressWarnings(es_from_ancova_md_sd(2, 3, .5, 17, 10, 10))
  expect_equal(e$md_se, 3 * sqrt(1 / 10 + 1 / 10))
  expect_equal(e$md_ci_up, 2 + qt(.975, 1) * 3 * sqrt(.2))
  # through convert_df(): the row is no longer pooled under measure = "md"
  s <- suppressWarnings(summary(convert_df(data.frame(n_exp = 10, n_nexp = 10, ancova_md = 2, ancova_md_sd = 3,
                                                      cov_outcome_r = .5, n_cov_ancova = 18),
                                           measure = "md", verbose = FALSE)))
  expect_true(is.na(s$es_adjusted))
})

# ---------------------------------------------------------------------------------------
test_that("A-02: a pre/post or change arm of one participant gives a mean difference without a standard error", {
  e1 <- suppressWarnings(es_from_means_sd_pre_post_single_group(10, 12, 3, 3, n_exp = 1, r_pre_post_exp = .5))
  expect_equal(e1$mdw, 2)
  expect_true(is.na(e1$mdw_se))
  expect_true(is.na(e1$mdw_ci_lo))
  expect_true(is.na(e1$d))
  e2 <- suppressWarnings(es_from_mean_change_sd(1.5, 3, 0, 3, .5, .5, n_exp = 1, n_nexp = 20))
  expect_equal(e2$md, 1.5)
  expect_true(is.na(e2$md_se))
  expect_true(is.na(e2$md_ci_up))
  e3 <- suppressWarnings(es_from_means_sd_pre_post(10, 12, 3, 3, 10, 11, 3, 3, n_exp = 20, n_nexp = 1,
                                                   r_pre_post_exp = .5, r_pre_post_nexp = .5))
  expect_true(is.na(e3$md_se))
  # two participants is the smallest group with a variance: kept (by hand)
  e4 <- es_from_means_sd_pre_post_single_group(10, 12, 3, 3, n_exp = 2, r_pre_post_exp = .5)
  expect_equal(e4$mdw_se, sqrt((9 + 9 - 2 * .5 * 9) / 2))
  expect_equal(e4$mdw_ci_up, 2 + qt(.975, 1) * sqrt(4.5))
  # the endpoint route keeps d at n_exp = 1 (standardized by the other group's SD) and, since
  # the broad audit of 59f8bb0 (hE-05, interface I-4), gives md no standard error there too
  e5 <- es_from_means_sd(14, 0, 10, 3, 1, 20)
  expect_equal(e5$d, (14 - 10) / 3)
  expect_equal(e5$md, 4)
  expect_true(is.na(e5$md_se))
  # through convert_df(): the mdw row is not pooled
  s <- suppressWarnings(summary(convert_df(data.frame(n_exp = 1, mean_pre_exp = 10, mean_exp = 12,
                                                      mean_pre_sd_exp = 3, mean_sd_exp = 3,
                                                      r_pre_post_exp = .5),
                                           measure = "mdw", verbose = FALSE)))
  expect_true(is.na(s$es_crude))
})

# ---------------------------------------------------------------------------------------
test_that("A-03: a variability arm with fewer than two participants gives no logVR / logCVR", {
  for (n0 in c(0, 1, -1)) {
    e <- suppressWarnings(es_variab_from_means_sd(10, 8, 3, 2, n_exp = n0, n_nexp = 20))
    expect_true(all(is.na(c(e$logvr, e$logvr_se, e$logcvr, e$logcvr_se))), info = paste("n_exp =", n0))
  }
  e_se <- suppressWarnings(es_variab_from_means_se(10, 8, 0.5, 0.4, n_exp = 0, n_nexp = 20))
  expect_true(is.na(e_se$logvr_se))
  e_ci <- suppressWarnings(es_variab_from_means_ci(10, 8, 9, 11, 7, 9, n_exp = 1, n_nexp = 20))
  expect_true(is.na(e_ci$logvr))
  # two participants per arm: the log variability ratio of metafor
  e2 <- es_variab_from_means_sd(10, 8, 3, 2, n_exp = 2, n_nexp = 20)
  m <- metafor::escalc("VR", sd1i = 3, sd2i = 2, n1i = 2, n2i = 20)
  expect_equal(e2$logvr, as.numeric(m$yi))
})

# ---------------------------------------------------------------------------------------
test_that("A-04 / E-14: the adjusted mean difference from a pooled residual SD does not need cov_outcome_r", {
  e <- es_from_ancova_means_sd_pooled_adj(ancova_mean_exp = 12, ancova_mean_nexp = 10, ancova_mean_sd_pooled = 4,
                                          cov_outcome_r = NA, n_cov_ancova = 1, n_exp = 30, n_nexp = 30)
  expect_equal(e$md, 2)
  expect_equal(e$md_se, 4 * sqrt(1 / 30 + 1 / 30))
  expect_equal(e$md_ci_lo, 2 - qt(.975, 57) * 4 * sqrt(2 / 30))
  expect_true(is.na(e$d))   # the standardized estimate does need it
  e6 <- es_from_ancova_means_sd_pooled_adj(12, 10, 4, .6, 1, 30, 30)
  expect_equal(e6$md_se, 4 * sqrt(2 / 30))
  s <- suppressWarnings(summary(convert_df(data.frame(n_exp = 40, n_nexp = 40, ancova_mean_exp = 12,
                                                      ancova_mean_nexp = 10, ancova_mean_sd_pooled = 4),
                                           measure = "md", verbose = FALSE)))
  expect_equal(s$es_adjusted, 2)
  expect_equal(s$se_adjusted, 4 * sqrt(2 / 40))
})

# ---------------------------------------------------------------------------------------
test_that("A-05: a per-row method argument of a length other than 1 or the row count is refused", {
  expect_error(es_from_paired_t_single_group(c(2, 2, 2), c(20, 20, 20), c(.6, .6, .6),
                                             pre_post_to_smd = c("morris_dz", "cooper")),
               "the length of the 'pre_post_to_smd' argument (2)", fixed = TRUE)
  expect_error(es_from_paired_t(c(2, 2, 2), c(1, 1, 1), 20, 20, .6, .6, pre_post_to_smd = c("morris_dz", "cooper")),
               "the length of the 'pre_post_to_smd' argument (2)", fixed = TRUE)
  expect_error(es_from_means_sd(rep(10, 3), rep(2, 3), rep(9, 3), rep(2, 3), rep(5, 3), rep(5, 3),
                                smd_var = c("hedges_olkin", "hedges_olkin")),
               "the length of the 'smd_var' argument (2)", fixed = TRUE)
  # data.frame() recycled a divisor of the row count silently on the pre/post routes
  expect_error(es_from_means_sd_pre_post_single_group(rep(10, 4), rep(12, 4), 3, 3, 20, .5,
                                                      pre_post_to_smd = c("bonett", "morris_dz")),
               "the length of the 'pre_post_to_smd' argument (2)", fixed = TRUE)
  expect_error(es_from_means_sd_pre_post(rep(10, 4), 12, 3, 3, 10, 11, 3, 3, 20, 20, .5, .5,
                                         smd_var = c("borenstein", "hedges_olkin")),
               "the length of the 'smd_var' argument (2)", fixed = TRUE)
  # the kernel's own backstop
  expect_error(metaConvert:::.paired_t_to_smd(c(2, 2, 2), 20, .6, c("morris_dz", "morris_drm")),
               "the length of the 'pre_post_to_smd' argument (2)", fixed = TRUE)
  # one method per row still works: d_z = t / sqrt(n), d_rm = t sqrt(2 (1 - r) / n)
  d <- es_from_paired_t_single_group(c(2, 2, 2), 20, .6, pre_post_to_smd = c("morris_dz", "cooper", "cooper"))$d
  expect_equal(d, c(2 / sqrt(20), 2 * sqrt(2 * .4 / 20), 2 * sqrt(2 * .4 / 20)))
})

# ---------------------------------------------------------------------------------------
test_that("A-07: the J-correction warning names the df of the standardizer, not the two-group df", {
  seen <- character(0)
  withCallingHandlers(es_from_means_sd(10, 2, 8, 2, n_exp = 30, n_nexp = 2, smd_denom = "glass"),
                      warning = function(cnd) { seen <<- c(seen, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("Hedges' J correction is undefined", seen, fixed = TRUE)))
  expect_false(any(grepl("n_exp + n_nexp - 2 <= 1", seen, fixed = TRUE)))
  expect_true(any(grepl("n - 1 for a single group or for the control group of Glass's delta", seen, fixed = TRUE)))
})

# ---------------------------------------------------------------------------------------
test_that("C-11 (FX2 handoff): smd_to_cor is read whatever its case and surrounding spaces in .es_from_d()", {
  ref <- es_from_cohen_d(0.5, 20, 20)
  expect_equal(es_from_cohen_d(0.5, 20, 20, smd_to_cor = "Viechtbauer"), ref)
  ref_lc <- es_from_means_sd(12, 4, 10, 4, 30, 30, smd_to_cor = "lipsey_cooper")
  expect_equal(es_from_means_sd(12, 4, 10, 4, 30, 30, smd_to_cor = " Lipsey_Cooper "), ref_lc)
  # Fisher's z of the point-biserial r, by hand
  p <- 0.5; d <- 0.5
  expect_equal(ref_lc$z, atanh(d / sqrt(d^2 + 1 / (p * (1 - p)))))
  # an unreadable value is still refused, and the message quotes it as typed
  expect_error(es_from_cohen_d(0.5, 20, 20, smd_to_cor = "Pearson"), "'Pearson' not in tolerated values",
               fixed = TRUE)
})

# ---------------------------------------------------------------------------------------
test_that("MAIN-01: a p-value of length 2 over 3 rows is refused on every p-value route, before qt() recycles it", {
  n3 <- c(20, 30, 40)
  p2 <- c(.01, .20)
  err <- function(expr, arg) expect_error(expr, sprintf("the length of the '%s' argument (2)", arg), fixed = TRUE)
  err(es_from_md_pval(md = c(2, 3, 4), md_pval = p2, n_exp = n3, n_nexp = n3), "md_pval")
  err(es_from_student_t_pval(student_t_pval = p2, n_exp = n3, n_nexp = n3), "student_t_pval")
  err(es_from_student_t_pval(student_t_pval = p2, n_exp = n3, n_nexp = n3,
                             reverse_student_t_pval = c(FALSE, FALSE, FALSE)), "student_t_pval")
  err(es_from_anova_pval(anova_f_pval = p2, n_exp = n3, n_nexp = n3), "anova_f_pval")
  err(es_from_ancova_t_pval(ancova_t_pval = p2, cov_outcome_r = .4, n_cov_ancova = 1, n_exp = n3, n_nexp = n3),
      "ancova_t_pval")
  err(es_from_ancova_f_pval(ancova_f_pval = p2, cov_outcome_r = .4, n_cov_ancova = 1, n_exp = n3, n_nexp = n3),
      "ancova_f_pval")
  err(es_from_ancova_md_pval(ancova_md = c(2, 3, 4), ancova_md_pval = p2, cov_outcome_r = .4, n_cov_ancova = 1,
                             n_exp = n3, n_nexp = n3), "ancova_md_pval")
  err(es_from_mean_change_pval(mean_change_exp = c(2, 3, 4), mean_change_pval_exp = p2,
                               mean_change_nexp = c(1, 1, 1), mean_change_pval_nexp = c(.3, .3, .3),
                               n_exp = n3, n_nexp = n3), "mean_change_pval_exp")
  err(es_from_mean_change_pval_single_group(mean_change_exp = c(2, 3, 4), mean_change_pval_exp = p2, n_exp = n3),
      "mean_change_pval_exp")
})

# ---------------------------------------------------------------------------------------
test_that("MAIN-02: every continuous route recycles a length-1 argument (the reverse flags included) and refuses any other mismatch", {
  base <- list(n_exp = 30, n_nexp = 30)
  anc <- list(cov_outcome_r = .4, n_cov_ancova = 1)
  r2 <- list(r_pre_post_exp = .5, r_pre_post_nexp = .5)
  cases <- list(
    list("es_from_ancova_md_sd", c(list(ancova_md = 2, ancova_md_sd = 4), anc, base), "reverse_ancova_md"),
    list("es_from_ancova_md_sd_pooled_crude", c(list(ancova_md = 2, mean_sd_pooled = 4), anc, base), "reverse_ancova_md"),
    list("es_from_ancova_md_sd_crude", c(list(ancova_md = 2, mean_sd_exp = 4, mean_sd_nexp = 5), anc, base), "reverse_ancova_md"),
    list("es_from_ancova_means_sd_crude", c(base, list(ancova_mean_exp = 12, ancova_mean_nexp = 10, mean_sd_exp = 4,
                                                       mean_sd_nexp = 5), anc), "reverse_ancova_means"),
    list("es_from_ancova_md_se", c(list(ancova_md = 2, ancova_md_se = 1), anc, base), "reverse_ancova_md"),
    list("es_from_ancova_md_ci", c(list(ancova_md = 2, ancova_md_ci_lo = 0, ancova_md_ci_up = 4), anc, base), "reverse_ancova_md"),
    list("es_from_ancova_md_pval", c(list(ancova_md = 2, ancova_md_pval = .05), anc, base), "reverse_ancova_md"),
    list("es_from_ancova_means_sd", c(base, list(ancova_mean_exp = 12, ancova_mean_nexp = 10, ancova_mean_sd_exp = 4,
                                                 ancova_mean_sd_nexp = 4), anc), "reverse_ancova_means"),
    list("es_from_ancova_means_se", c(base, list(ancova_mean_exp = 12, ancova_mean_nexp = 10, ancova_mean_se_exp = .7,
                                                 ancova_mean_se_nexp = .7), anc), "reverse_ancova_means"),
    list("es_from_ancova_means_ci", c(base, list(ancova_mean_exp = 12, ancova_mean_ci_lo_exp = 10.5, ancova_mean_ci_up_exp = 13.5,
                                                 ancova_mean_nexp = 10, ancova_mean_ci_lo_nexp = 8.5,
                                                 ancova_mean_ci_up_nexp = 11.5), anc), "reverse_ancova_means"),
    list("es_from_ancova_means_sd_pooled_adj", c(list(ancova_mean_exp = 12, ancova_mean_nexp = 10, ancova_mean_sd_pooled = 4),
                                                 anc, base), "reverse_ancova_means"),
    list("es_from_ancova_means_sd_pooled_crude", c(list(ancova_mean_exp = 12, ancova_mean_nexp = 10, mean_sd_pooled = 4),
                                                   anc, base), "reverse_ancova_means"),
    list("es_from_ancova_t", c(list(ancova_t = 2), anc, base), "reverse_ancova_t"),
    list("es_from_ancova_f", c(list(ancova_f = 4), anc, base), "reverse_ancova_f"),
    list("es_from_ancova_t_pval", c(list(ancova_t_pval = .03), anc, base), "reverse_ancova_t_pval"),
    list("es_from_ancova_f_pval", c(list(ancova_f_pval = .03), anc, base), "reverse_ancova_f_pval"),
    list("es_from_means_sd", c(list(mean_exp = 12, mean_sd_exp = 4, mean_nexp = 10, mean_sd_nexp = 4), base), "reverse_means"),
    list("es_from_means_se", c(list(mean_exp = 12, mean_se_exp = .7, mean_nexp = 10, mean_se_nexp = .7), base), "reverse_means"),
    list("es_from_means_sd_pooled", c(list(mean_exp = 12, mean_nexp = 10, mean_sd_pooled = 4), base), "reverse_means"),
    list("es_from_means_ci", c(list(mean_exp = 12, mean_ci_lo_exp = 10.5, mean_ci_up_exp = 13.5, mean_nexp = 10,
                                    mean_ci_lo_nexp = 8.5, mean_ci_up_nexp = 11.5), base), "reverse_means"),
    list("es_from_student_t", c(list(student_t = 2), base), "reverse_student_t"),
    list("es_from_student_t_pval", c(list(student_t_pval = .03), base), "reverse_student_t_pval"),
    list("es_from_anova_f", c(list(anova_f = 4), base), "reverse_anova_f"),
    list("es_from_anova_pval", c(list(anova_f_pval = .03), base), "reverse_anova_f_pval"),
    list("es_from_med_quarts", list(q1_exp = 3, med_exp = 5, q3_exp = 8, n_exp = 30, q1_nexp = 2, med_nexp = 4,
                                    q3_nexp = 7, n_nexp = 30), "reverse_med"),
    list("es_from_med_min_max_quarts", list(q1_exp = 3, med_exp = 5, q3_exp = 8, min_exp = 1, max_exp = 12, n_exp = 30,
                                            q1_nexp = 2, med_nexp = 4, q3_nexp = 7, min_nexp = 0, max_nexp = 11,
                                            n_nexp = 30), "reverse_med"),
    list("es_from_med_min_max", list(min_exp = 1, med_exp = 5, max_exp = 12, n_exp = 30, min_nexp = 0, med_nexp = 4,
                                     max_nexp = 11, n_nexp = 30), "reverse_med"),
    list("es_from_etasq", c(list(etasq = .1), base), "reverse_etasq"),
    list("es_from_etasq_adj", c(list(etasq_adj = .1), base, anc), "reverse_etasq"),
    list("es_from_md_sd", c(list(md = 2, md_sd = 4), base), "reverse_md"),
    list("es_from_md_se", c(list(md = 2, md_se = 1), base), "reverse_md"),
    list("es_from_md_ci", c(list(md = 2, md_ci_lo = 0, md_ci_up = 4), base), "reverse_md"),
    list("es_from_md_pval", c(list(md = 2, md_pval = .05), base), "reverse_md"),
    list("es_from_cohen_d", c(list(cohen_d = .5), base), "reverse_d"),
    list("es_from_cohen_d_adj", c(list(cohen_d_adj = .5), anc, base), "reverse_d"),
    list("es_from_hedges_g", c(list(hedges_g = .5), base), "reverse_g"),
    list("es_from_means_sd_pre_post", c(list(mean_pre_exp = 10, mean_exp = 12, mean_pre_sd_exp = 3, mean_sd_exp = 3,
                                             mean_pre_nexp = 10, mean_nexp = 11, mean_pre_sd_nexp = 3,
                                             mean_sd_nexp = 3), base, r2), "reverse_means_pre_post"),
    list("es_from_means_se_pre_post", c(list(mean_pre_exp = 10, mean_exp = 12, mean_pre_se_exp = .55, mean_se_exp = .55,
                                             mean_pre_nexp = 10, mean_nexp = 11, mean_pre_se_nexp = .55,
                                             mean_se_nexp = .55), base, r2), "reverse_means_pre_post"),
    list("es_from_means_ci_pre_post", c(list(mean_pre_exp = 10, mean_exp = 12, mean_pre_ci_lo_exp = 8.9,
                                             mean_pre_ci_up_exp = 11.1, mean_ci_lo_exp = 10.9, mean_ci_up_exp = 13.1,
                                             mean_pre_nexp = 10, mean_nexp = 11, mean_pre_ci_lo_nexp = 8.9,
                                             mean_pre_ci_up_nexp = 11.1, mean_ci_lo_nexp = 9.9,
                                             mean_ci_up_nexp = 12.1), base, r2), "reverse_means_pre_post"),
    list("es_from_mean_change_sd", c(list(mean_change_exp = 2, mean_change_sd_exp = 3, mean_change_nexp = 1,
                                          mean_change_sd_nexp = 3), r2, base), "reverse_mean_change"),
    list("es_from_mean_change_se", c(list(mean_change_exp = 2, mean_change_se_exp = .55, mean_change_nexp = 1,
                                          mean_change_se_nexp = .55), r2, base), "reverse_mean_change"),
    list("es_from_mean_change_ci", c(list(mean_change_exp = 2, mean_change_ci_lo_exp = .9, mean_change_ci_up_exp = 3.1,
                                          mean_change_nexp = 1, mean_change_ci_lo_nexp = -.1,
                                          mean_change_ci_up_nexp = 2.1), r2, base), "reverse_mean_change"),
    list("es_from_mean_change_pval", c(list(mean_change_exp = 2, mean_change_pval_exp = .01, mean_change_nexp = 1,
                                            mean_change_pval_nexp = .1), r2, base), "reverse_mean_change"),
    list("es_from_paired_t", c(list(paired_t_exp = 3, paired_t_nexp = 1), base, r2), "reverse_paired_t"),
    list("es_from_paired_t_pval", c(list(paired_t_pval_exp = .01, paired_t_pval_nexp = .2), base, r2),
         "reverse_paired_t_pval_exp"),
    list("es_from_paired_f", c(list(paired_f_exp = 9, paired_f_nexp = 1), base, r2), "reverse_paired_f_exp"),
    list("es_from_paired_f_pval", c(list(paired_f_pval_exp = .01, paired_f_pval_nexp = .2), base, r2),
         "reverse_paired_f_pval_exp"),
    list("es_from_means_sd_pre_post_single_group", list(mean_pre_exp = 10, mean_exp = 12, mean_pre_sd_exp = 3,
                                                        mean_sd_exp = 3, n_exp = 30, r_pre_post_exp = .5),
         "reverse_means_pre_post"),
    list("es_from_means_se_pre_post_single_group", list(mean_pre_exp = 10, mean_exp = 12, mean_pre_se_exp = .55,
                                                        mean_se_exp = .55, n_exp = 30, r_pre_post_exp = .5),
         "reverse_means_pre_post"),
    list("es_from_means_ci_pre_post_single_group", list(mean_pre_exp = 10, mean_exp = 12, mean_pre_ci_lo_exp = 8.9,
                                                        mean_pre_ci_up_exp = 11.1, mean_ci_lo_exp = 10.9,
                                                        mean_ci_up_exp = 13.1, n_exp = 30, r_pre_post_exp = .5),
         "reverse_means_pre_post"),
    list("es_from_mean_change_sd_single_group", list(mean_change_exp = 2, mean_change_sd_exp = 3, n_exp = 30,
                                                     r_pre_post_exp = .5), "reverse_mean_change"),
    list("es_from_mean_change_se_single_group", list(mean_change_exp = 2, mean_change_se_exp = .55, n_exp = 30,
                                                     r_pre_post_exp = .5), "reverse_mean_change"),
    list("es_from_mean_change_ci_single_group", list(mean_change_exp = 2, mean_change_ci_lo_exp = .9,
                                                     mean_change_ci_up_exp = 3.1, n_exp = 30, r_pre_post_exp = .5),
         "reverse_mean_change"),
    list("es_from_mean_change_pval_single_group", list(mean_change_exp = 2, mean_change_pval_exp = .01, n_exp = 30,
                                                       r_pre_post_exp = .5), "reverse_mean_change"),
    list("es_from_paired_t_single_group", list(paired_t_exp = 3, n_exp = 30, r_pre_post_exp = .5), "reverse_paired_t"),
    list("es_from_paired_d_single_group", list(paired_d_exp = .5, n_exp = 30, paired_d_type = "change_score",
                                               r_pre_post_exp = .5), "reverse_paired_d"),
    list("es_from_paired_g_single_group", list(paired_g_exp = .5, n_exp = 30, paired_d_type = "change_score",
                                               r_pre_post_exp = .5), "reverse_paired_g"),
    list("es_from_paired_d", c(list(paired_d_exp = .5, paired_d_nexp = .2), base,
                               list(paired_d_type = "change_score"), r2), "reverse_paired_d"),
    list("es_from_paired_g", c(list(paired_g_exp = .5, paired_g_nexp = .2), base,
                               list(paired_d_type = "change_score"), r2), "reverse_paired_g"),
    list("es_from_plot_means", c(base, list(plot_mean_exp = 12, plot_mean_nexp = 10, plot_mean_sd_lo_exp = 8,
                                            plot_mean_sd_lo_nexp = 6, plot_mean_sd_up_exp = 16,
                                            plot_mean_sd_up_nexp = 14)), "reverse_plot_means"),
    list("es_from_plot_ancova_means", c(base, list(plot_ancova_mean_exp = 12, plot_ancova_mean_nexp = 10,
                                                   plot_ancova_mean_sd_lo_exp = 8, plot_ancova_mean_sd_lo_nexp = 6,
                                                   plot_ancova_mean_sd_up_exp = 16,
                                                   plot_ancova_mean_sd_up_nexp = 14), anc),
         "reverse_plot_ancova_means"),
    list("es_variab_from_means_sd", c(list(mean_exp = 12, mean_nexp = 10, mean_sd_exp = 4, mean_sd_nexp = 3), base),
         "reverse_means_variability"),
    list("es_variab_from_means_se", c(list(mean_exp = 12, mean_nexp = 10, mean_se_exp = .7, mean_se_nexp = .5), base),
         "reverse_means_variability"),
    list("es_variab_from_means_ci", c(list(mean_exp = 12, mean_nexp = 10, mean_ci_lo_exp = 10.5, mean_ci_up_exp = 13.5,
                                           mean_ci_lo_nexp = 9, mean_ci_up_nexp = 11), base),
         "reverse_means_variability")
  )
  call_quiet <- function(fn, a) tryCatch(suppressWarnings(do.call(fn, a)), error = function(e) e)
  same_row <- function(v, i, s) {
    num <- names(s)[vapply(s, is.numeric, logical(1))]
    isTRUE(all.equal(unlist(v[i, num]), unlist(s[1, num]), check.attributes = FALSE))
  }
  for (cs in cases) {
    fn <- get(cs[[1]], envir = asNamespace("metaConvert")); a <- cs[[2]]; rv <- cs[[3]]
    # T2: the reverse flag alone is a vector -> three rows, each that of a one-row call
    a2 <- a; a2[[rv]] <- c(FALSE, TRUE, FALSE)
    v <- call_quiet(fn, a2)
    expect_false(inherits(v, "error"), info = paste(cs[[1]], "T2:", if (inherits(v, "error")) conditionMessage(v)))
    if (!inherits(v, "error")) {
      a1 <- a; a1[[rv]] <- TRUE
      expect_true(same_row(v, 2, call_quiet(fn, a1)), info = paste(cs[[1]], "T2 row 2"))
      a0 <- a; a0[[rv]] <- FALSE
      expect_true(same_row(v, 3, call_quiet(fn, a0)), info = paste(cs[[1]], "T2 row 3"))
    }
    # T4: one per-row argument of length 2 beside length-3 vectors -> the package's error naming it
    a3 <- lapply(a, function(x) rep(x, 3)); a3[[rv]] <- c(FALSE, FALSE, FALSE)
    for (X in c(names(a), rv)) {
      a4 <- a3; a4[[X]] <- a3[[X]][1:2]
      r4 <- call_quiet(fn, a4)
      expect_true(inherits(r4, "error") &&
                    grepl(sprintf("the length of the '%s' argument (2)", X), conditionMessage(r4), fixed = TRUE),
                  info = paste(cs[[1]], "T4", X))
    }
  }
})
