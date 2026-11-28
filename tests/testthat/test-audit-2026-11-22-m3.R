# Third correction round of the broad audit of 59f8bb0, corrector M3 (routes, convert_df() and the
# input checks): the findings f of the verification of 2026-11-22
# (audit/2026-11-16-audit-large/verif2/RAPPORT.md, section 6), one block per finding, named with the
# f id. Every block fails on the tree before the round (audit/2026-11-16-audit-large/verif2/tree_qh)
# and passes on the working copy; the expected values are computed by hand or from a native route
# with the same inputs, not by the function corrected.
skip_on_cran()

.m3_sm <- function(res, ...) {
  out <- NULL
  invisible(utils::capture.output(out <- suppressWarnings(summary(res, ...))))
  out
}
.m3_cv <- function(...) suppressWarnings(suppressMessages(convert_df(..., verbose = FALSE)))
.m3_j <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))

test_that("fB-01 (I-F1): equal quartiles beside a range above 0 are not a group without spread", {
  row <- data.frame(study_id = "S", n_exp = 50, n_nexp = 50, mean_exp = 0, mean_sd_exp = 0,
                    q1_exp = 0, med_exp = 0, q3_exp = 0, min_exp = 0, max_exp = 12,
                    mean_nexp = 1.2, mean_sd_nexp = 1.5, q1_nexp = 0, med_nexp = 1, q3_nexp = 2,
                    min_nexp = 0, max_nexp = 6)
  s <- .m3_sm(.m3_cv(row, measure = "g"))
  expect_match(s$flags_crude, "[INVALID] Zero SD: 'mean_sd_exp' = 0", fixed = TRUE)
  expect_false(grepl("a group without spread", s$flags_crude, fixed = TRUE))
  # the row is read by its five numbers (Luo 2018 means, Wan 2014 SDs): -0.41717 by hand in the
  # finding
  expect_equal(s$es_crude, -0.41717, tolerance = 1e-4)
  expect_equal(s$info_used_crude, "med_min_max_quarts")
  # equal quartiles out of order beside a larger minimum: refused, and no contradictory pair of
  # messages (kept beside quantiles the same row refuses)
  row2 <- row; row2$min_exp <- 1
  f2 <- .m3_sm(.m3_cv(row2, measure = "g"))$flags_crude
  expect_match(f2, "[INVALID] Zero SD: 'mean_sd_exp' = 0", fixed = TRUE)
  expect_match(f2, "Non-monotonic quantile summary for 'exp'", fixed = TRUE)
  expect_false(grepl("a group without spread", f2, fixed = TRUE))
  # a true group without spread keeps the rule of Q-L2-1 (gE-07): the SD of 0 is kept with its note
  # and the row is read by its means and SDs, g = -1.2 / sqrt(39 x 1.5^2 / 78) x J(78)
  flat <- data.frame(study_id = "S", n_exp = 40, n_nexp = 40, mean_exp = 0, mean_sd_exp = 0,
                     q1_exp = 0, med_exp = 0, q3_exp = 0, min_exp = 0, max_exp = 0,
                     mean_nexp = 1.2, mean_sd_nexp = 1.5)
  s3 <- .m3_sm(.m3_cv(flat, measure = "g"))
  expect_match(s3$flags_crude, "'mean_sd_exp' = 0 beside equal quartiles", fixed = TRUE)
  expect_equal(s3$es_crude, -1.2 / sqrt(39 * 1.5^2 / 78) * .m3_j(78), tolerance = 1e-6)
  # the rule itself, each value given read: a range alone equal, a median elsewhere, an infinite end
  fl <- metaConvert:::.flat_arm(q1 = c(0, 0, NA, 0, 3), q3 = c(0, 0, NA, 0, 4),
                                med = c(0, 0, 5, Inf, NA), lo = c(0, NA, 5, 0, 3),
                                hi = c(12, 0, 5, 0, 3))
  expect_identical(fl$by_q, c(FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(fl$by_r, c(FALSE, FALSE, TRUE, FALSE, FALSE))
})

test_that("fC-01 (I-F7): n_sample equal to the group entered, or to it plus 1, completes no group of 0 or 1, and the md keeps the SE the study reports", {
  inp <- list(
    md_se = list(md = 2, md_se = 0.5),
    means_se = list(mean_exp = 12, mean_nexp = 10, mean_se_exp = 0.4, mean_se_nexp = 0.3),
    ancova_md_se = list(ancova_md = 2, ancova_md_se = 0.5, cov_outcome_r = 0.5, n_cov_ancova = 1),
    ancova_means_se = list(ancova_mean_exp = 12, ancova_mean_nexp = 10, ancova_mean_se_exp = 0.4,
                           ancova_mean_se_nexp = 0.3, cov_outcome_r = 0.5, n_cov_ancova = 1),
    mean_change_se = list(mean_change_exp = 3, mean_change_nexp = 1, mean_change_se_exp = 0.4,
                          mean_change_se_nexp = 0.3),
    means_se_pre_post = list(mean_pre_exp = 10, mean_exp = 13, mean_pre_nexp = 10, mean_nexp = 11,
                             mean_pre_se_exp = 0.4, mean_se_exp = 0.45, mean_pre_se_nexp = 0.3,
                             mean_se_nexp = 0.35),
    plot_means = list(plot_mean_exp = 12, plot_mean_nexp = 10, plot_mean_se_lo_exp = 11.6,
                      plot_mean_se_up_exp = 12.4, plot_mean_se_lo_nexp = 9.7, plot_mean_se_up_nexp = 10.3))
  for (nm in names(inp)) {
    # the reference: the same row without n_sample, which no completion reaches (an md whose SE
    # is reported needs no group size, hE-03): md 2 and the SE of the two SEs
    ref <- .m3_sm(.m3_cv(data.frame(c(list(study_id = "r", n_exp = 30), inp[[nm]])), measure = "md"))
    for (ns in c(30, 31)) {
      s <- .m3_sm(.m3_cv(data.frame(c(list(study_id = "r", n_exp = 30, n_sample = ns), inp[[nm]])),
                         measure = "md"))
      expect_equal(ifelse(is.na(s$es_crude), s$es_adjusted, s$es_crude), 2, info = paste(nm, ns))
      ses <- ifelse(is.na(s$se_crude), s$se_adjusted, s$se_crude)
      ref_se <- ifelse(is.na(ref$se_crude), ref$se_adjusted, ref$se_crude)
      expect_true(is.finite(ses), info = paste(nm, ns))
      expect_equal(ses, ref_se, tolerance = 1e-10, info = paste(nm, ns))
    }
  }
  # the direct call, the reported SE on the normal quantile (the group of 0 is read as absent)
  e <- es_from_md_se(md = 2, md_se = 0.5, n_exp = 30, n_nexp = NA, n_sample = 30)
  expect_equal(c(e$md, e$md_se, e$md_ci_lo, e$md_ci_up),
               c(2, 0.5, 2 - stats::qnorm(.975) * 0.5, 2 + stats::qnorm(.975) * 0.5))
  e1 <- es_from_md_se(md = 2, md_se = 0.5, n_exp = NA, n_nexp = 30, n_sample = 31)
  expect_equal(c(e1$md, e1$md_se), c(2, 0.5))
  expect_true(is.na(e1$d))
  # the user md follows the same rule (it reads the same completion): md 2, SE 0.5, Wald interval
  u <- .m3_sm(.m3_cv(data.frame(study_id = "u", user_es_crude = 2, user_se_crude = 0.5,
                                user_es_original_measure_crude = "md", n_exp = 30, n_sample = 31),
                     measure = "md"))
  expect_equal(c(u$es_crude, u$se_crude), c(2, 0.5))
  # under d the group of 1 gives no d from the user md, as from the md_se column
  ud <- .m3_sm(.m3_cv(data.frame(study_id = "u", user_es_crude = 2, user_se_crude = 0.5,
                                 user_es_original_measure_crude = "md", n_exp = 30, n_sample = 31),
                      measure = "d"))
  expect_true(is.na(ud$es_crude))
  # eH-04 (the boundary of the rule): with two participants left the group is completed. md 2, SE
  # 0.5, n_exp 30, n_sample 32: d = 2 / (0.5 / sqrt(1/30 + 1/2)) = 2.92119, SE sqrt(1/30 + 1/2 +
  # d^2 / 64) = 0.81650 (Borenstein 2009, by hand), the md interval on t(30)
  d2 <- 2 / (0.5 / sqrt(1 / 30 + 1 / 2))
  e2 <- es_from_md_se(md = 2, md_se = 0.5, n_exp = 30, n_sample = 32)
  expect_equal(e2$d, d2, tolerance = 1e-8)
  expect_equal(e2$d_se, sqrt(1 / 30 + 1 / 2 + d2^2 / 64), tolerance = 1e-8)
  expect_equal(c(e2$md_ci_lo, e2$md_ci_up), 2 + c(-1, 1) * stats::qt(.975, 30) * 0.5, tolerance = 1e-8)
  s2 <- .m3_sm(.m3_cv(data.frame(study_id = "m", md = 2, md_se = 0.5, n_exp = 30, n_sample = 32), measure = "d"))
  expect_equal(c(s2$es_crude, s2$se_crude), c(d2, sqrt(1 / 30 + 1 / 2 + d2^2 / 64)), tolerance = 1e-8)
  s2m <- .m3_sm(.m3_cv(data.frame(study_id = "m", md = 2, md_se = 0.5, n_exp = 30, n_sample = 32), measure = "md"))
  expect_equal(c(s2m$es_ci_lo_crude, s2m$es_ci_up_crude), 2 + c(-1, 1) * stats::qt(.975, 30) * 0.5,
               tolerance = 1e-8)
  # .fill_arms() keeps its unguarded completion (Cohen's d, correlations, regressions): the old
  # rule written out, n_sample with one group gives the other whatever is left
  g <- expand.grid(n_exp = c(NA, 0, 1, 2, 30, 31), n_nexp = c(NA, 1, 30), n_sample = c(NA, 1, 30, 31, 60))
  fa <- metaConvert:::.fill_arms(g$n_exp, g$n_nexp, g$n_sample)
  ne <- ifelse(is.na(g$n_nexp) & !is.na(g$n_sample) & !is.na(g$n_exp), g$n_sample - g$n_exp, g$n_nexp)
  ee <- ifelse(is.na(g$n_exp) & !is.na(g$n_sample) & !is.na(ne), g$n_sample - ne, g$n_exp)
  ns <- ifelse(!is.na(g$n_sample), g$n_sample,
               ifelse(!is.na(ee) & !is.na(ne) & ee > 0 & ne > 0, ee + ne, NA_real_))
  expect_identical(fa$n_exp, ifelse(!is.na(ee), ee, ns / 2))
  expect_identical(fa$n_nexp, ifelse(!is.na(ne), ne, ns / 2))
  expect_identical(fa$n_sample, ns)
  # and the cohen_d column with n_exp 30 and n_sample 31 keeps the d of a group of 1
  expect_equal(es_from_cohen_d(cohen_d = 0.5, n_exp = 30, n_sample = 31)$d_se,
               sqrt(1 / 30 + 1 / 1 + 0.5^2 / (2 * 31)), tolerance = 1e-10)
})

test_that("fC-02: the eight routes of an md whose SE is reported read an omitted group size as missing", {
  lo4 <- 2 - stats::qt(.975, 4) * 0.5; up4 <- 2 + stats::qt(.975, 4) * 0.5
  e <- es_from_md_se(md = 2, md_se = 0.5, n_exp = 3, n_sample = 6)
  expect_equal(c(e$md, e$md_se, e$md_ci_lo, e$md_ci_up), c(2, 0.5, lo4, up4))
  e2 <- es_from_md_se(md = 2, md_se = 0.5, n_nexp = 3, n_sample = 6)
  expect_equal(c(e2$md_ci_lo, e2$md_ci_up), c(lo4, up4))
  # n_sample alone is not split: the reported SE on the normal quantile
  e3 <- es_from_md_se(md = 2, md_se = 0.5, n_sample = 6)
  expect_equal(c(e3$md, e3$md_se, e3$md_ci_lo), c(2, 0.5, 2 - stats::qnorm(.975) * 0.5))
  # each route gives with one size omitted what it gives with that size written NA
  calls <- list(
    function(...) es_from_means_se(mean_exp = 12, mean_nexp = 10, mean_se_exp = 0.4, mean_se_nexp = 0.3, ...),
    function(...) es_from_ancova_md_se(ancova_md = 2, ancova_md_se = 0.5, cov_outcome_r = 0.5, n_cov_ancova = 1, ...),
    function(...) es_from_ancova_means_se(ancova_mean_exp = 12, ancova_mean_nexp = 10, ancova_mean_se_exp = 0.4,
                                          ancova_mean_se_nexp = 0.3, cov_outcome_r = 0.5, n_cov_ancova = 1, ...),
    function(...) es_from_mean_change_se(mean_change_exp = 3, mean_change_nexp = 1, mean_change_se_exp = 0.4,
                                         mean_change_se_nexp = 0.3, ...),
    function(...) es_from_means_se_pre_post(mean_pre_exp = 10, mean_exp = 13, mean_pre_nexp = 10, mean_nexp = 11,
                                            mean_pre_se_exp = 0.4, mean_se_exp = 0.45, mean_pre_se_nexp = 0.3,
                                            mean_se_nexp = 0.35, ...),
    function(...) es_from_plot_means(plot_mean_exp = 12, plot_mean_nexp = 10, plot_mean_se_lo_exp = 11.6,
                                     plot_mean_se_up_exp = 12.4, plot_mean_se_lo_nexp = 9.7,
                                     plot_mean_se_up_nexp = 10.3, ...),
    function(...) es_from_plot_ancova_means(plot_ancova_mean_exp = 12, plot_ancova_mean_nexp = 10,
                                            plot_ancova_mean_se_lo_exp = 11.6, plot_ancova_mean_se_up_exp = 12.4,
                                            plot_ancova_mean_se_lo_nexp = 9.7, plot_ancova_mean_se_up_nexp = 10.3,
                                            cov_outcome_r = 0.5, n_cov_ancova = 1, ...))
  for (k in seq_along(calls)) {
    a <- suppressWarnings(calls[[k]](n_exp = 3, n_sample = 6))
    b <- suppressWarnings(calls[[k]](n_exp = 3, n_nexp = NA, n_sample = 6))
    expect_equal(a, b, info = k)
    a2 <- suppressWarnings(calls[[k]](n_nexp = 3, n_sample = 6))
    b2 <- suppressWarnings(calls[[k]](n_exp = NA, n_nexp = 3, n_sample = 6))
    expect_equal(a2, b2, info = k)
    expect_true(is.finite(a$md), info = k)
  }
})

test_that("fE-02 (I-F6): the mean changes come before the paired statistics only on rows that also give the pre/post means", {
  ex <- data.frame(n_exp = 30, n_nexp = 30, paired_t_exp = -2.31, paired_t_nexp = 0.12,
                   mean_change_exp = -5, mean_change_nexp = 0.26, mean_change_pval_exp = 0.028,
                   mean_change_pval_nexp = 0.91)
  res <- .m3_cv(ex, measure = "d", pre_post_to_smd = "morris_dz")
  s <- .m3_sm(res)
  # d_z = t / sqrt(n) per arm (Morris & DeShon 2002), the paired t route
  expect_equal(s$info_used_crude, "paired_t")
  expect_equal(s$es_crude, -2.31 / sqrt(30) - 0.12 / sqrt(30), tolerance = 1e-6)
  expect_false(attr(res, "prefer_change")$rows)
  # a change p-value printed 0.001 beside a paired t of -6.57: the t is read, not the bound
  ex2 <- transform(ex, paired_t_exp = -6.57, mean_change_pval_exp = 0.001)
  s2 <- .m3_sm(.m3_cv(ex2, measure = "d", pre_post_to_smd = "morris_dz"))
  expect_equal(s2$es_crude, -6.57 / sqrt(30) - 0.12 / sqrt(30), tolerance = 1e-6)
  # the study's paired d of the change-score type, the same
  ex3 <- data.frame(n_exp = 30, n_nexp = 30, paired_d_exp = -0.42, paired_d_nexp = 0.02,
                    paired_d_type = "change_score", mean_change_exp = -5, mean_change_nexp = 0.26,
                    mean_change_pval_exp = 0.028, mean_change_pval_nexp = 0.91)
  s3 <- .m3_sm(.m3_cv(ex3, measure = "d", pre_post_to_smd = "morris_dz"))
  expect_equal(s3$info_used_crude, "paired_d")
  expect_equal(s3$es_crude, -0.42 - 0.02, tolerance = 1e-6)
  # the rows QH6 is about keep the change route: pre/post means and mean changes under md
  row <- data.frame(study_id = "s1", n_exp = 40, n_nexp = 40,
                    mean_pre_exp = 30, mean_pre_sd_exp = 6, mean_exp = 36, mean_sd_exp = 6,
                    mean_pre_nexp = 30, mean_pre_sd_nexp = 6, mean_nexp = 30, mean_sd_nexp = 6,
                    mean_change_exp = 6, mean_change_sd_exp = 4, mean_change_nexp = 0, mean_change_sd_nexp = 5)
  r4 <- .m3_cv(row, measure = "md", selection_auto = "paired")
  s4 <- .m3_sm(r4)
  expect_true(attr(r4, "prefer_change")$rows)
  expect_equal(s4$se_crude, sqrt(4^2 / 40 + 5^2 / 40), tolerance = 1e-10)
  # and under d with morris_dz, a row with the paired t, the pre/post means and the mean changes
  r5 <- .m3_cv(transform(row, paired_t_exp = 9.49, paired_t_nexp = 0), measure = "d",
               pre_post_to_smd = "morris_dz", selection_auto = "paired")
  expect_true(attr(r5, "prefer_change")$rows)
  expect_match(.m3_sm(r5)$info_used_crude, "^mean_change")
  # a mixed data set: only the row that also gives the pre/post means is marked
  pp <- data.frame(mean_pre_exp = c(NA, 30), mean_pre_sd_exp = c(NA, 6), mean_exp = c(NA, 25),
                   mean_sd_exp = c(NA, 6), mean_pre_nexp = c(NA, 30), mean_pre_sd_nexp = c(NA, 6),
                   mean_nexp = c(NA, 30.26), mean_sd_nexp = c(NA, 6))
  r6 <- .m3_cv(cbind(ex[c(1, 1), ], pp), measure = "d", pre_post_to_smd = "morris_dz")
  expect_identical(attr(r6, "prefer_change")$rows, c(FALSE, TRUE))
  expect_identical(.m3_sm(r6)$info_used_crude[1], "paired_t")
})

test_that("fB-03: a bar whose one end is at the plotted mean and the other is not is named, and kept", {
  b <- data.frame(study_id = "S", n_exp = 30, n_nexp = 30, plot_mean_exp = 12, plot_mean_sd_lo_exp = 12,
                  plot_mean_sd_up_exp = 14, plot_mean_nexp = 10, plot_mean_sd_lo_nexp = 8,
                  plot_mean_sd_up_nexp = 12)
  s <- .m3_sm(.m3_cv(b, measure = "g"), flags = TRUE)
  expect_match(s$flags_crude, paste0("[UNUSUAL] 'plot_mean_sd_lo_exp' = 12 equals the plotted mean while ",
                                     "'plot_mean_sd_up_exp' = 14 does not: if only the upper end is shown, ",
                                     "leave the lower end blank"), fixed = TRUE)
  # no number moves: the bar is the mean of its two half-widths, SD 1 against 2, g by hand
  sp <- sqrt((29 * 1^2 + 29 * 2^2) / 58)
  expect_equal(s$es_crude, (12 - 10) / sp * .m3_j(58), tolerance = 1e-6)
  # following the advice, the upper half-width alone: SD 2
  s2 <- .m3_sm(.m3_cv(transform(b, plot_mean_sd_lo_exp = NA), measure = "g"), flags = TRUE)
  expect_equal(s2$es_crude, (12 - 10) / 2 * .m3_j(58), tolerance = 1e-6)
  expect_false(grepl("equals the plotted mean", s2$flags_crude, fixed = TRUE))
  # the upper end at the mean, on the other group too, and the SE and ANCOVA bars (adjusted scope)
  b3 <- transform(b, plot_mean_sd_lo_exp = 10, plot_mean_sd_up_exp = 12, plot_mean_sd_lo_nexp = 8,
                  plot_mean_sd_up_nexp = 10)
  f3 <- .m3_sm(.m3_cv(b3, measure = "g"), flags = TRUE)$flags_crude
  expect_match(f3, "'plot_mean_sd_up_exp' = 12 equals the plotted mean while 'plot_mean_sd_lo_exp' = 10 does not: if only the lower end is shown, leave the upper end blank", fixed = TRUE)
  expect_match(f3, "'plot_mean_sd_up_nexp' = 10 equals the plotted mean", fixed = TRUE)
  bse <- data.frame(study_id = "S", n_exp = 30, n_nexp = 30, plot_mean_exp = 12, plot_mean_se_lo_exp = 11.5,
                    plot_mean_se_up_exp = 12, plot_mean_nexp = 10, plot_mean_se_lo_nexp = 9.5,
                    plot_mean_se_up_nexp = 10.5)
  expect_match(.m3_sm(.m3_cv(bse, measure = "g"), flags = TRUE)$flags_crude,
               "'plot_mean_se_up_exp' = 12 equals the plotted mean", fixed = TRUE)
  ba <- data.frame(study_id = "S", n_exp = 30, n_nexp = 30, plot_ancova_mean_exp = 12,
                   plot_ancova_mean_se_lo_exp = 12, plot_ancova_mean_se_up_exp = 12.5,
                   plot_ancova_mean_nexp = 10, plot_ancova_mean_se_lo_nexp = 9.5,
                   plot_ancova_mean_se_up_nexp = 10.5, cov_outcome_r = 0.5, n_cov_ancova = 1)
  sa <- .m3_sm(.m3_cv(ba, measure = "g"), flags = TRUE)
  expect_match(sa$flags_adjusted, "'plot_ancova_mean_se_lo_exp' = 12 equals the plotted mean", fixed = TRUE)
  expect_false(grepl("equals the plotted mean", sa$flags_crude, fixed = TRUE))
  expect_true(is.finite(sa$es_adjusted))
  # the rounding of the printed values can put one end of a correct bar at the mean: a bar of
  # half-width 0.06 around 12.34, printed to one decimal, reads 12.3 / 12.3 / 12.4 and is not named;
  # a half-width shown of two printed units cannot come from rounding (12.3 / 12.3 / 12.5)
  rb <- data.frame(study_id = "S", n_exp = 30, n_nexp = 30, plot_mean_exp = 12.3, plot_mean_se_lo_exp = 12.3,
                   plot_mean_se_up_exp = 12.4, plot_mean_nexp = 10.3, plot_mean_se_lo_nexp = 10.2,
                   plot_mean_se_up_nexp = 10.4)
  expect_false(grepl("equals the plotted mean while", .m3_sm(.m3_cv(rb, measure = "md"), flags = TRUE)$flags_crude,
                     fixed = TRUE))
  expect_match(.m3_sm(.m3_cv(transform(rb, plot_mean_se_up_exp = 12.5), measure = "md"), flags = TRUE)$flags_crude,
               "'plot_mean_se_lo_exp' = 12.3 equals the plotted mean while 'plot_mean_se_up_exp' = 12.5", fixed = TRUE)
  # a symmetric bar and a bar with both ends at the mean (the zero-width check) are not named so
  ok <- transform(b, plot_mean_sd_lo_exp = 11)
  expect_false(grepl("equals the plotted mean while", .m3_sm(.m3_cv(ok, measure = "g"), flags = TRUE)$flags_crude,
                     fixed = TRUE))
  zw <- transform(b, plot_mean_sd_up_exp = 12)
  fz <- .m3_sm(.m3_cv(zw, measure = "g"), flags = TRUE)$flags_crude
  expect_match(fz, "Zero-width SD bar", fixed = TRUE)
  expect_false(grepl("equals the plotted mean while", fz, fixed = TRUE))
})

test_that("fE-04: an infinite covariate count kept under correct_inputs = FALSE is not said to leave no adjusted estimate", {
  x <- data.frame(study_id = "A", n_exp = 20, n_nexp = 20, ancova_t = 2.5, n_cov_ancova = Inf,
                  cov_outcome_r = 0.5)
  s <- .m3_sm(.m3_cv(x, measure = "d", correct_inputs = FALSE), flags = TRUE)
  expect_false(grepl("no adjusted estimate can be computed", s$flags_adjusted, fixed = TRUE))
  expect_match(s$flags_adjusted, "Non-finite input: 'n_cov_ancova' = Inf", fixed = TRUE)
  # the row is read with q = 0: d = t sqrt(1/n1 + 1/n2) sqrt(1 - R^2) (Borenstein 2009, 12.24 / 12.26)
  expect_equal(s$es_adjusted, 2.5 * sqrt(1 / 20 + 1 / 20) * sqrt(1 - 0.5^2), tolerance = 1e-6)
  # a finite count that leaves no df is still named
  s2 <- .m3_sm(.m3_cv(transform(x, n_cov_ancova = 40), measure = "d", correct_inputs = FALSE), flags = TRUE)
  expect_match(s2$flags_adjusted, "ANCOVA residual df <= 0: 'n_cov_ancova' = 40", fixed = TRUE)
})

test_that("fE-05: the notes of a covariate count read as 0 are written only where a route of the hierarchy reads it", {
  reg <- data.frame(study_id = "A", n_sample = 40, linreg_t = 2.5)
  for (m in c("g", "d", "r", "md", "or")) {
    f <- .m3_sm(.m3_cv(reg, measure = m), flags = TRUE)$flags_crude
    expect_false(grepl("'n_covariates' not provided", f, fixed = TRUE), info = m)
  }
  # under rp and zp the note and the estimate are unchanged: rp = t / sqrt(t^2 + 38), SE (1 - rp^2) / sqrt(38)
  s <- .m3_sm(.m3_cv(reg, measure = "rp"), flags = TRUE)
  expect_match(s$flags_crude, "'n_covariates' not provided", fixed = TRUE)
  rp <- 2.5 / sqrt(2.5^2 + 38)
  expect_equal(c(s$es_crude, s$se_crude), c(rp, (1 - rp^2) / sqrt(38)), tolerance = 1e-6)
  expect_match(.m3_sm(.m3_cv(reg, measure = "zp"), flags = TRUE)$flags_crude, "'n_covariates' not provided",
               fixed = TRUE)
  # the record of a partial correlation without df under zp still reads the count as 0
  f3 <- .m3_sm(.m3_cv(transform(reg, n_sample = 3), measure = "zp"), flags = TRUE)$flags_crude
  expect_match(f3, "'n_covariates' = 0 under measure = 'zp'", fixed = TRUE)
  # the fill is in the data only where the note is written
  expect_true(is.na(attr(.m3_cv(reg, measure = "g"), "raw_data")$n_covariates))
  expect_identical(attr(.m3_cv(reg, measure = "rp"), "raw_data")$n_covariates, 0)
  # the ANCOVA sister: the note only where an adjusted route gives the measure (an adjusted t gives
  # d, g, r, z and a log OR, no md, risk ratio or rp)
  anc <- data.frame(study_id = "A", n_exp = 20, n_nexp = 20, ancova_t = 2.5, cov_outcome_r = 0.5)
  for (m in c("d", "g", "r", "z", "or")) {
    expect_match(.m3_sm(.m3_cv(anc, measure = m), flags = TRUE)$flags_adjusted,
                 "'n_cov_ancova' not provided", fixed = TRUE, info = m)
  }
  for (m in c("md", "rr", "rd", "nnt", "logvr", "rp")) {
    s <- .m3_sm(.m3_cv(anc, measure = m), flags = TRUE)
    f <- paste(s$flags_adjusted, s$flags_crude, s$flags)
    expect_false(grepl("'n_cov_ancova' not provided", f, fixed = TRUE), info = m)
  }
  # an adjusted mean difference with its SE gives the md under md: the note is there
  amd <- data.frame(study_id = "A", n_exp = 20, n_nexp = 20, ancova_md = 2, ancova_md_se = 0.8)
  expect_match(.m3_sm(.m3_cv(amd, measure = "md"), flags = TRUE)$flags_adjusted,
               "'n_cov_ancova' not provided", fixed = TRUE)
  # the adjusted estimate itself does not move (q = 0 is filled as before)
  expect_equal(.m3_sm(.m3_cv(anc, measure = "d"))$es_adjusted,
               2.5 * sqrt(1 / 20 + 1 / 20) * sqrt(1 - 0.5^2), tolerance = 1e-6)
})

test_that("fF-02: a user alpha, omega, ICC or SEM interval is not checked for asymmetry, as in its own column", {
  for (lab in c("alpha", NA)) {
    s <- .m3_sm(.m3_cv(data.frame(study_id = 1, n_sample = 20, user_es_crude = 0.6, user_ci_lo_crude = 0.17,
                                  user_ci_up_crude = 0.81, user_es_original_measure_crude = lab),
                       measure = "alpha", alpha_to_es = "raw"), flags = TRUE)
    expect_false(grepl("Asymmetric CI", s$flags_crude, fixed = TRUE), info = lab)
    expect_equal(s$es_crude, 0.6)
  }
  # the same values in the column carry no note either (QH12)
  sc <- .m3_sm(.m3_cv(data.frame(study_id = 1, n_sample = 20, n_items = 5, cronbach_alpha = 0.6,
                                 cronbach_alpha_ci_lo = 0.17, cronbach_alpha_ci_up = 0.81),
                      measure = "alpha", alpha_to_es = "raw"), flags = TRUE)
  expect_false(grepl("Asymmetric CI", sc$flags_crude, fixed = TRUE))
  # omega and an ICC typed as such, under the default scale too (the row gives no estimate there)
  so <- .m3_sm(.m3_cv(data.frame(study_id = 1, n_sample = 20, user_es_crude = 0.6, user_ci_lo_crude = 0.17,
                                 user_ci_up_crude = 0.81, user_es_original_measure_crude = "omega"),
                      measure = "omega"), flags = TRUE)
  expect_false(grepl("Asymmetric CI", so$flags_crude, fixed = TRUE))
  si <- .m3_sm(.m3_cv(data.frame(study_id = 1, n_sample = 10, user_es_crude = 0.6, user_ci_lo_crude = 0.02,
                                 user_ci_up_crude = 0.88, user_es_original_measure_crude = "icc"),
                      measure = "icc", icc_to_es = "raw"), flags = TRUE)
  expect_false(grepl("Asymmetric CI", si$flags_crude, fixed = TRUE))
  # an asymmetric d interval entered as a user value keeps its note
  sd <- .m3_sm(.m3_cv(data.frame(study_id = 1, n_sample = 20, user_es_crude = 0.6, user_ci_lo_crude = 0.17,
                                 user_ci_up_crude = 0.81, user_es_original_measure_crude = "d"),
                      measure = "d"), flags = TRUE)
  expect_match(sd$flags_crude, "Asymmetric CI for 'user_es_crude'", fixed = TRUE)
})

test_that("fG-04: the warnings on degrees of freedom of the regression routes name only rows that carry a statistic", {
  expect_no_warning(es_from_linreg_t(linreg_t = c(2.5, NA), n_sample = c(50, 2)))
  expect_no_warning(es_from_linreg_t(linreg_t = c(2.5, NA), n_sample = 50, n_covariates = c(1, -2)))
  expect_warning(es_from_linreg_t(linreg_t = c(2.5, 2), n_sample = c(50, 2)),
                 "1 row(s) had a non-positive residual df", fixed = TRUE)
  expect_warning(es_from_linreg_t(linreg_t = 2.5, n_sample = 50, n_covariates = -2),
                 "1 row(s) had a negative n_covariates", fixed = TRUE)
  # the coefficient with its interval or its p-value at a df of 0 still has its warning
  catch <- function(e) { w <- character(0)
    withCallingHandlers(e, warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    w }
  expect_true(any(grepl("non-positive residual df", catch(es_from_linreg_b_ci(linreg_b = 1, linreg_b_ci_lo = 0.2,
                  linreg_b_ci_up = 1.8, n_sample = 2)), fixed = TRUE)))
  expect_true(any(grepl("non-positive residual df", catch(es_from_linreg_b_pval(linreg_b = 1, linreg_b_pval = 0.03,
                  n_sample = 2)), fixed = TRUE)))
  expect_true(any(grepl("negative n_covariates", catch(es_from_linreg_b_ci(linreg_b = 1, linreg_b_ci_lo = 0.2,
                  linreg_b_ci_up = 1.8, n_sample = 50, n_covariates = -1)), fixed = TRUE)))
  # through convert_df(): a pilot of two participants with no regression column, no warning
  ws <- catch(convert_df(data.frame(study_id = c("pilot", "trial"), n_exp = c(2, 30), n_sample = c(2, 30),
                                    mean_pre_exp = 20, mean_pre_sd_exp = 5, mean_exp = c(24, 23), mean_sd_exp = 5),
                         measure = "mdw", verbose = FALSE))
  expect_false(any(grepl("es_from_linreg_t", ws, fixed = TRUE)))
})

test_that("fF-01 (I-F2, the writing side): es_from_logreg_t() and convert_df() record the ratio each row reads", {
  e <- suppressWarnings(suppressMessages(es_from_logreg_t(
    or = c(2, NA, NA, 0), rr = c(NA, 1.5, NA, 1.5), logreg_t = c(2, 2, 2, 2),
    n_exp = 100, n_nexp = 100)))
  # an OR of 0 is no ratio, so the fourth row reads its RR (and its flag reverse_rr)
  expect_identical(attr(e, "ratio_read"), c("or", "rr", NA, "rr"))
  e1 <- suppressWarnings(suppressMessages(es_from_logreg_t(or = 2, logreg_t = 2, n_cases = 40,
                                                           n_controls = 160)))
  expect_identical(attr(e1, "ratio_read"), "or")
  e2 <- suppressWarnings(suppressMessages(es_from_logreg_t(rr = 2, logreg_t = 2, n_exp = 100,
                                                           n_nexp = 100, n_cases = 40)))
  expect_identical(attr(e2, "ratio_read"), "rr")
  # through convert_df(), aligned on the rows of the data: the finding's row (or = 0 beside rr,
  # correct_inputs = FALSE) reads its RR
  o <- .m3_cv(data.frame(n_exp = 100, n_nexp = 100, baseline_risk = 0.1, rr = 3, logreg_t = 2.5,
                         reverse_rr = TRUE, or = 0), measure = "nnt", correct_inputs = FALSE)
  expect_identical(attr(o, "logreg_ratio_read"), "rr")
  o2 <- .m3_cv(data.frame(n_exp = 100, n_nexp = 100, rr = c(1.5, NA, NA), or = c(NA, 2, NA),
                          logreg_t = c(1.62, 2, NA), pearson_r = c(NA, NA, 0.3), n_sample = 200),
               measure = "logor")
  expect_identical(attr(o2, "logreg_ratio_read"), c("rr", "or", NA))
})

test_that("fC-05: es_from_logreg_t() keeps the quantiles of the intervals of d and g when rows read an OR and others an RR", {
  x <- data.frame(or = c(3.5, NA), rr = c(NA, 1.6), logreg_t = c(1.4, 1.59),
                  n_exp = c(NA, 40), n_nexp = c(NA, 60), n_cases = c(4, 31), n_controls = c(6, 69),
                  baseline_risk = c(.3, .25))
  res <- .m3_cv(x, measure = "d")
  fr <- res[[which(vapply(res, function(f) "logreg_t" %in% f$info_used, logical(1)))[1]]]
  # the quantile of es_from_or_se() on the row of the OR, t on N - 2 with N = 4 + 6
  expect_equal(metaConvert:::.ci_crit_get(fr, "d")[1], stats::qt(.975, 8))
  expect_equal(metaConvert:::.ci_crit_get(fr, "g")[1], stats::qt(.975, 8))
  # and the width of the interval of d is 2 x that quantile x its SE
  expect_equal(fr$d_ci_up[1] - fr$d_ci_lo[1], 2 * stats::qt(.975, 8) * fr$d_se[1], tolerance = 1e-8)
  # the direct call, the same
  e <- suppressWarnings(suppressMessages(es_from_logreg_t(
    or = c(3.5, NA), rr = c(NA, 1.6), logreg_t = c(1.4, 1.59), n_exp = c(NA, 40),
    n_nexp = c(NA, 60), n_cases = c(4, 31), n_controls = c(6, 69), baseline_risk = c(.3, .25))))
  expect_equal(metaConvert:::.ci_crit_get(e, "d"), c(stats::qt(.975, 8), NA))
})
