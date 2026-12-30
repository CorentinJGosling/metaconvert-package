# The maintainer's answers to the 18 questions QH1-QH18 of the broad audit of 59f8bb0
# (audit/2026-11-16-audit-large/DECISIONS.md, 2026-11-22), one block per question applied, named with
# the QH id and the id of its finding. Every block fails on the tree before them
# (audit/2026-11-16-audit-large/fix2/tree_fix2) and passes on the working copy; the expected values are
# computed by hand, without the function corrected.
skip_on_cran()

# (these blocks pin how the gap is read, at the thresholds of 2.0.3: the defaults rose after it, test-flags-gap-thresholds.R)
.qh_gap <- list(estimand_gap_z = 3.29, estimand_gap_z_small = 2.58)
.qh_sm <- function(res, ...) {
  out <- NULL
  invisible(utils::capture.output(out <- suppressWarnings(summary(res, ...))))
  out
}
.qh_cv <- function(...) suppressWarnings(suppressMessages(convert_df(..., verbose = FALSE)))
.qh_flags <- function(res, scope = "crude") .qh_sm(res, flags = TRUE, flag_options = .qh_gap)[[paste0("flags_", scope)]]

test_that("QH1 (hB-06): a user d with its SE read with n_sample alone carries the note of the cohen_d column under r and z", {
  d1 <- data.frame(user_es_crude = 0.5, user_se_crude = 0.2, user_es_original_measure_crude = "d",
                   n_sample = 100)
  for (m in c("r", "z")) {
    s <- .qh_sm(.qh_cv(d1, measure = m), flags = TRUE)
    expect_match(s$flags_crude, "'user_es_crude' is read with 'n_sample' alone: the correlation converted from it assumes two groups of n_sample / 2",
                 fixed = TRUE)
  }
  # the estimate does not move: the biserial correlation of d at two groups of 50 (metafor RBIS)
  s <- .qh_sm(.qh_cv(d1, measure = "r"))
  h <- 98 / 50 + 98 / 50
  expect_equal(s$es_crude, 0.5 / sqrt(0.25 + h) * 0.5 / stats::dnorm(0), tolerance = 1e-6)
  # nothing is assumed under d, nor with the two groups entered
  expect_false(grepl("read with 'n_sample' alone", .qh_flags(.qh_cv(d1, measure = "d")), fixed = TRUE))
  d2 <- transform(d1, n_exp = 20, n_nexp = 80)
  expect_false(grepl("read with 'n_sample' alone", .qh_flags(.qh_cv(d2, measure = "r")), fixed = TRUE))
})

test_that("QH2 (hB-09): an adjusted r or z with its SE and no residual df gives no estimate", {
  d <- data.frame(user_es_adj = 0.3, user_se_adj = 0.1, user_es_original_measure_adj = "r",
                  n_sample = 20, n_cov_ancova = 18)
  for (m in c("r", "z", "d", "g")) {
    res <- .qh_cv(d, measure = m)
    s <- .qh_sm(res, flags = TRUE)
    expect_true(is.na(s$es_adjusted), info = m)
    expect_match(s$flags_adjusted, "leaves no residual degrees of freedom (n_sample - 2 - n_cov_ancova = 0)",
                 fixed = TRUE, info = m)
  }
  z <- transform(d, user_es_adj = atanh(0.3), user_es_original_measure_adj = "z")
  expect_true(is.na(.qh_sm(.qh_cv(z, measure = "z"))$es_adjusted))
  # one residual df left (q = 17): the r is kept with its SE
  s <- .qh_sm(.qh_cv(transform(d, n_cov_ancova = 17), measure = "r"))
  expect_equal(s$es_adjusted, 0.3)
  expect_equal(s$se_adjusted, 0.1)
  # direct call
  e <- suppressWarnings(es_from_user_adj(user_es_original_measure_adj = "r", user_es_adj = 0.3, user_se_adj = 0.1,
                                         n_sample = 20, n_cov_ancova = 18, user_es_target_measure_adj = "r"))
  expect_true(is.na(e$r))
})

test_that("QH3 (hC-06): an SD repeated on one arm needs four significant digits for the alarm", {
  base <- data.frame(n_exp = 100, n_nexp = 100, mean_pre_exp = 3.41, mean_exp = 3.38,
                     mean_pre_sd_exp = 1.23, mean_sd_exp = 1.23, mean_pre_nexp = 3.44, mean_nexp = 3.39,
                     mean_pre_sd_nexp = 1.19, mean_sd_nexp = 1.21)
  f <- .qh_flags(.qh_cv(base, measure = "g"))
  expect_match(f, "[INFO] Baseline SD repeated in the endpoint slot ('mean_sd_exp' = 'mean_pre_sd_exp' = 1.23). An SD printed with fewer than 4 significant digits",
               fixed = TRUE)
  expect_false(grepl("[UNUSUAL] Baseline SD copied", f, fixed = TRUE))
  # four significant digits on the row's precision: the alarm, at 20 per arm. At 100 per arm (lot 2 of 2.0.3, uE-03,
  # the maintainer's G = b of 2026-12-08) such a tie happens by chance on more than 0.5% of correct rows at a pre-post
  # correlation of 0.95, and is a note
  four <- transform(base, mean_pre_sd_exp = 1.234, mean_sd_exp = 1.234, mean_exp = 3.381)
  expect_match(.qh_flags(.qh_cv(four, measure = "g")), "[INFO] Baseline SD repeated in the endpoint slot ('mean_sd_exp' = 'mean_pre_sd_exp' = 1.234). In a group of 100",
               fixed = TRUE)
  four <- transform(four, n_exp = 20, n_nexp = 20)
  expect_match(.qh_flags(.qh_cv(four, measure = "g")), "[UNUSUAL] Baseline SD copied", fixed = TRUE)
  # both arms tied at three significant digits keep the alarm (the rule of both arms is unchanged)
  both <- transform(base, mean_pre_sd_nexp = 1.21)
  expect_match(.qh_flags(.qh_cv(both, measure = "g")), "[UNUSUAL] Baseline SD copied", fixed = TRUE)
})

test_that("QH4 (hD-04): es_from_fisher_z() takes the order of arguments of its two sister routes", {
  expect_identical(names(formals(es_from_fisher_z))[-c(1, 9)], names(formals(es_from_spearman_rho))[-c(1, 9)])
  expect_identical(names(formals(es_from_fisher_z))[-c(1, 9)], names(formals(es_from_pearson_r))[-c(1, 9)])
  pos <- es_from_fisher_z(0.31, 100, 40, 60)
  nam <- es_from_fisher_z(fisher_z = 0.31, n_sample = 100, n_exp = 40, n_nexp = 60)
  expect_equal(pos$d, nam$d)
  expect_equal(pos$d, es_from_pearson_r(pearson_r = tanh(0.31), n_sample = 100, n_exp = 40, n_nexp = 60)$d)
})

test_that("QH5 (hD-05): an omitted cov_outcome_r reads as NA in es_from_ancova_means_sd_pooled_crude()", {
  e <- es_from_ancova_means_sd_pooled_crude(ancova_mean_exp = 10, ancova_mean_nexp = 8, mean_sd_pooled = 3.1,
                                            n_cov_ancova = 1, n_exp = 40, n_nexp = 60)
  expect_equal(e$d, 2 / 3.1)
  expect_equal(e$md, 2)
  expect_true(is.na(e$d_se))
  expect_true(is.na(e$md_se))
})

test_that("QH6 (hE-04): the mean change with its SD comes before the pre/post means, under auto and in the fallback of a hierarchy", {
  d6 <- data.frame(study_id = "a", n_exp = 20, mean_pre_exp = 10, mean_exp = 12, mean_pre_sd_exp = 2,
                   mean_sd_exp = 2.2, mean_change_exp = 2, mean_change_sd_exp = 2.49)
  s <- .qh_sm(.qh_cv(d6, measure = "mdw"))
  expect_equal(s$se_crude, 2.49 / sqrt(20))
  expect_equal(s$info_used_crude, "mean_change_sd_single_group")
  # with an r entered too, which the SDs of the row do not give (b of the maintainer's answer)
  s <- .qh_sm(.qh_cv(transform(d6, r_pre_post_exp = 0.8), measure = "mdw"))
  expect_equal(s$se_crude, 2.49 / sqrt(20))
  # dw under the default standardizer keeps the pre/post means (the baseline SD, r only in its variance)
  s <- .qh_sm(.qh_cv(d6, measure = "dw"))
  expect_equal(s$info_used_crude, "means_sd_pre_post_single_group")
  expect_equal(s$es_crude, 1)
  # dw under morris_dz: the change, d = 2 / 2.49
  s <- .qh_sm(.qh_cv(d6, measure = "dw", pre_post_to_smd = "morris_dz"))
  expect_equal(s$info_used_crude, "mean_change_sd_single_group")
  expect_equal(s$es_crude, 2 / 2.49, tolerance = 1e-8)
  # a hierarchy the user writes is followed as written; the methods it does not name take the new order
  s <- .qh_sm(.qh_cv(d6, measure = "mdw", es_selected = "hierarchy",
                     hierarchy = "means_sd_pre_post_single_group"))
  expect_equal(s$info_used_crude, "means_sd_pre_post_single_group")
  s <- .qh_sm(.qh_cv(d6, measure = "mdw", es_selected = "hierarchy", hierarchy = "paired_t_single_group"))
  expect_equal(s$info_used_crude, "mean_change_sd_single_group")
  # two groups under md, selection_auto = "paired": the SE of the difference of the two changes
  d2 <- data.frame(study_id = "a", n_exp = 20, n_nexp = 20,
                   mean_pre_exp = 10, mean_exp = 12, mean_pre_sd_exp = 2, mean_sd_exp = 2.2,
                   mean_pre_nexp = 10, mean_nexp = 10.5, mean_pre_sd_nexp = 2, mean_sd_nexp = 2.1,
                   mean_change_exp = 2, mean_change_sd_exp = 2.49, mean_change_nexp = 0.5, mean_change_sd_nexp = 2.4)
  s <- .qh_sm(.qh_cv(d2, measure = "md", selection_auto = "paired"))
  expect_equal(s$se_crude, sqrt(2.49^2 / 20 + 2.4^2 / 20))
  expect_equal(s$info_used_crude, "mean_change_sd")
})

test_that("QH7 (hE-06): a blank number of covariates of a regression is 0, with a note", {
  s <- .qh_sm(.qh_cv(data.frame(study_id = "a", linreg_t = 2.5, n_sample = 100), measure = "rp"), flags = TRUE)
  expect_equal(s$es_crude, 2.5 / sqrt(2.5^2 + 98))
  expect_match(s$flags_crude, "[INFO] 'n_covariates' not provided", fixed = TRUE)
  # direct calls: an omitted or NA count is 0
  expect_equal(es_from_linreg_t(linreg_t = 2.5, n_sample = 100)$rp, 2.5 / sqrt(2.5^2 + 98))
  expect_equal(es_from_linreg_t(linreg_t = 2.5, n_sample = 100, n_covariates = NA)$rp, 2.5 / sqrt(2.5^2 + 98))
  expect_equal(es_from_linreg_b_se(linreg_b = 1, linreg_b_se = 0.4, n_sample = 100)$rp, 2.5 / sqrt(2.5^2 + 98))
  # an entered count is read as entered
  expect_equal(es_from_linreg_t(linreg_t = 2.5, n_sample = 100, n_covariates = 3)$rp, 2.5 / sqrt(2.5^2 + 95))
})

test_that("QH8 (hE-07): the five numbers come before the quartiles and the range", {
  d8 <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, min_exp = 2, q1_exp = 8, med_exp = 10, q3_exp = 12.5,
                   max_exp = 19, min_nexp = 1, q1_nexp = 6, med_nexp = 8, q3_nexp = 10, max_nexp = 15)
  s <- .qh_sm(.qh_cv(d8, measure = "g"))
  expect_equal(s$info_used_crude, "med_min_max_quarts")
  # the g of the five-number route itself (unchanged), not that of the quartiles alone
  g5 <- es_from_med_min_max_quarts(min_exp = 2, q1_exp = 8, med_exp = 10, q3_exp = 12.5, max_exp = 19, n_exp = 30,
                                   min_nexp = 1, q1_nexp = 6, med_nexp = 8, q3_nexp = 10, max_nexp = 15, n_nexp = 30)$g
  g4 <- es_from_med_quarts(q1_exp = 8, med_exp = 10, q3_exp = 12.5, n_exp = 30,
                           q1_nexp = 6, med_nexp = 8, q3_nexp = 10, n_nexp = 30)$g
  expect_equal(s$es_crude, g5)
  expect_false(isTRUE(all.equal(g5, g4)))
  # pool_arms() reads the quantiles of an arm in the same order: Luo et al. (2018) five-number mean
  q <- .mean_sd_from_quantiles(2, 8, 10, 12.5, 19, 30)
  expect_identical(q$method, "med_min_max_quarts")
  w1 <- 2.2 / (2.2 + 30^0.75); w2 <- 0.7 - 0.72 / 30^0.55
  expect_equal(q$mean, w1 * (2 + 19) / 2 + w2 * (8 + 12.5) / 2 + (1 - w1 - w2) * 10, tolerance = 1e-10)
})

test_that("QH9 (hF-04): the p-value and Wald routes read the flag of their estimate column, and the old flags are named", {
  d9 <- data.frame(study_id = c("ci", "pval", "wald"), or = 2, or_ci_lo = c(1.1, NA, NA), or_ci_up = c(3.64, NA, NA),
                   or_pval = c(NA, 0.023, NA), logreg_t = c(NA, NA, 2.27), n_exp = 50, n_nexp = 60, reverse_or = TRUE)
  s <- .qh_sm(.qh_cv(d9, measure = "or"))
  expect_equal(s$es_crude, c(0.5, 0.5, 0.5))
  rr <- data.frame(study_id = c("p", "w"), rr = 1.6, rr_pval = c(0.03, NA), logreg_t = c(NA, 2.27),
                   n_exp = 50, n_nexp = 60, reverse_rr = TRUE)
  expect_equal(.qh_sm(.qh_cv(rr, measure = "rr"))$es_crude, c(1 / 1.6, 1 / 1.6))
  rd <- data.frame(study_id = "p", rd = 0.1, rd_pval = 0.03, n_exp = 50, n_nexp = 60, reverse_rd = TRUE)
  expect_equal(.qh_sm(.qh_cv(rd, measure = "rd"))$es_crude, -0.1)
  lb <- data.frame(study_id = "p", linreg_b = 1.5, linreg_b_pval = 0.02, n_sample = 100, reverse_linreg_b = TRUE)
  expect_lt(.qh_sm(.qh_cv(lb, measure = "rp"))$es_crude, 0)
  for (fn in c("es_from_or_pval", "es_from_logreg_t", "es_from_rr_pval", "es_from_rd_pval", "es_from_linreg_b_pval")) {
    expect_false(any(c("reverse_or_pval", "reverse_logreg_t", "reverse_rr_pval", "reverse_rd_pval",
                       "reverse_linreg_b_pval") %in% names(formals(get(fn)))), info = fn)
  }
  old <- data.frame(study_id = "a", or = 2, or_pval = 0.023, n_exp = 50, n_nexp = 60, reverse_or_pval = TRUE)
  expect_warning(convert_df(old, measure = "or", verbose = FALSE),
                 "Column 'reverse_or_pval' is not read: the direction of an estimate is set by its own column ('reverse_or')",
                 fixed = TRUE)
  expect_false("reverse_or_pval" %in% names(data_extraction_sheet(measure = "or", verbose = FALSE)))
})

test_that("QH10 (hF-05): ?es_from_cohen_d says the point-biserial formulas are of large samples", {
  # the sources of the package loaded (pkgload::load_all() sets its path), not of the test's tree
  f <- file.path(getNamespaceInfo(asNamespace("metaConvert"), "path"), "R", "es_from_stand_SMD.R")
  skip_if_not(file.exists(f), "no R sources in an installed package")
  src <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_match(src, "These are large-sample formulas. A point-biserial correlation entered in `pt_bis_r`",
               fixed = TRUE)
})

test_that("QH11 (hG-07): an sdc_level below 50% is no confidence level", {
  s <- .qh_sm(.qh_cv(data.frame(study_id = "a", sdc = 10, sdc_level = 1.96, n_sample = 50), measure = "sem"),
              flags = TRUE)
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "[INVALID] 'sdc_level' = 1.96 is not a confidence level (below 50%", fixed = TRUE)
  expect_true(is.na(suppressWarnings(es_from_sdc(sdc = 10, sdc_level = 1.96, n_sample = 50))$sem))
  expect_true(is.na(suppressWarnings(es_from_sdc(sdc = 10, sdc_level = 0.3, n_sample = 50))$sem))
  expect_error(compute_sdc(sem = 2, level = 0.3), "at least 0.5", fixed = TRUE)
  # 95% is unchanged: ln(10 / (1.96 sqrt(2))) + 1 / (2 (n - 1))
  s <- .qh_sm(.qh_cv(data.frame(study_id = "a", sdc = 10, sdc_level = 95, n_sample = 50), measure = "sem"))
  expect_equal(s$es_crude, log(10 / (stats::qnorm(0.975) * sqrt(2))) + 1 / 98, tolerance = 1e-8)
})

test_that("QH12 (hG-10): no asymmetry note on the interval of an alpha or an omega", {
  a <- data.frame(study_id = "a", cronbach_alpha = 0.85, cronbach_alpha_ci_lo = 0.70, cronbach_alpha_ci_up = 0.92,
                  n_sample = 20, n_items = 10)
  expect_false(grepl("Asymmetric CI", .qh_flags(.qh_cv(a, measure = "alpha")), fixed = TRUE))
  o <- data.frame(study_id = "a", omega = 0.85, omega_ci_lo = 0.70, omega_ci_up = 0.92, n_sample = 20)
  expect_false(grepl("Asymmetric CI", .qh_flags(.qh_cv(o, measure = "omega")), fixed = TRUE))
  # another interval keeps the note
  m <- data.frame(study_id = "a", md = 2, md_ci_lo = 1.9, md_ci_up = 5, n_exp = 20, n_nexp = 20)
  expect_match(.qh_flags(.qh_cv(m, measure = "md")), "Asymmetric CI for 'md'", fixed = TRUE)
})

test_that("QH13 (hH-02): under md the near-null guard of the direction check is read in SDs, and so is a large mean difference", {
  # an endpoint and a change estimate are opposed beyond chance only (yF-03, lot 2 of 2.0.2): the baseline gap is
  # 1.4 SD (14 points) here, where 6 points (144) stayed within what chance gives between the two estimands
  cm <- data.frame(study_id = "a", n_exp = 40, n_nexp = 40, mean_exp = 153, mean_nexp = 150, mean_sd_exp = 10.3,
                   mean_sd_nexp = 10.4, mean_pre_exp = 150, mean_pre_nexp = 136, mean_pre_sd_exp = 10.1,
                   mean_pre_sd_nexp = 10.2, r_pre_post_exp = 0.7, r_pre_post_nexp = 0.7)
  m <- cm
  for (v in c("mean_exp", "mean_nexp", "mean_sd_exp", "mean_sd_nexp", "mean_pre_exp", "mean_pre_nexp",
              "mean_pre_sd_exp", "mean_pre_sd_nexp")) m[[v]] <- m[[v]] / 100
  f_cm <- .qh_flags(.qh_cv(cm, measure = "md"))
  f_m <- .qh_flags(.qh_cv(m, measure = "md"))
  expect_match(f_cm, "Direction disagreement", fixed = TRUE)
  expect_match(f_m, "Direction disagreement", fixed = TRUE)
  # the maintainer's addition: md 10 with SE 0.5 at 20 / 20 is 10 / (0.5 / sqrt(1/20 + 1/20)) SDs
  md <- data.frame(study_id = "a", md = 10, md_se = 0.5, n_exp = 20, n_nexp = 20)
  f <- .qh_flags(.qh_cv(md, measure = "md"))
  expect_match(f, sprintf("[UNUSUAL] Large mean difference: |md| = 10 is %s standard deviations",
                          round(10 / (0.5 / sqrt(0.1)), 2)), fixed = TRUE)
  expect_false(grepl("Large mean difference", .qh_flags(.qh_cv(transform(md, md_se = 3), measure = "md")), fixed = TRUE))
  # Asymmetric cases (fH-02 of the verification of 2026-11-22, third correction round). An md whose SE
  # implies the SD of two unequal groups and that has no d beside it (an ANCOVA md without
  # cov_outcome_r): SE / sqrt(1/10 + 1/90) = 1.5, so 3.33 SDs (read as two groups of 50 it would be
  # 0.5 x sqrt(100) / 2 = 2.5, 2 SDs, under the threshold)
  am <- data.frame(study_id = "a", ancova_md = 5, ancova_md_se = 0.5, n_exp = 10, n_nexp = 90)
  expect_match(.qh_flags(.qh_cv(am, measure = "md"), "adjusted"),
               sprintf("|md| = 5 is %s standard deviations (SD = %s from its standard error and the group sizes)",
                       round(5 / (0.5 / sqrt(1 / 10 + 1 / 90)), 2), signif(0.5 / sqrt(1 / 10 + 1 / 90), 3)),
               fixed = TRUE)
  # either side of the threshold of 3 SDs (smd_max): 50 / 50, SE 0.2, SD 0.2 / sqrt(1/50 + 1/50) = 1
  f31 <- .qh_flags(.qh_cv(data.frame(study_id = "a", md = 3.1, md_se = 0.2, n_exp = 50, n_nexp = 50), measure = "md"))
  # re-pinned in the fourth round (integration): an md entered with its SE names the SD its SE and the
  # group sizes give, as the page says (it read "(SD = 1, the SD of the scores pooled ...")
  expect_match(f31, "|md| = 3.1 is 3.1 standard deviations (SD = 1 from its standard error and the group sizes)", fixed = TRUE)
  f29 <- .qh_flags(.qh_cv(data.frame(study_id = "a", md = 2.9, md_se = 0.2, n_exp = 50, n_nexp = 50), measure = "md"))
  expect_false(grepl("Large mean difference", f29, fixed = TRUE))
})

test_that("QH14 and QH16 (hH-04, hH-08): an endpoint against a change estimate, or a mean against a median one, is one message beyond chance", {
  four <- c("High dispersion", "Large min-max difference", "Low CI overlap", "Zero CI overlap")
  # endpoint d 1.0, change d -0.3 (baseline 12.61 against 10.01, SD 2), 20 / 20. Since 2.0.3 E14 reads the pair on its
  # mean differences (eB3, decided by the maintainer on 2026-12-07): 2 and -0.6, the baseline difference 2.6, 2.59
  # beyond the rounding of the two printed baseline means (1a), 2.59 / sqrt(4/20 + 4/20) = 4.1 SEs (a Welch t,
  # normal equivalent 3.7). Re-pinned: the row had the integer means 12 and 10, whose rounding now takes 0.5 off each
  d <- data.frame(study_id = "a", n_exp = 20, n_nexp = 20, mean_exp = 12.01, mean_nexp = 10.01, mean_sd_exp = 2,
                  mean_sd_nexp = 2, mean_pre_exp = 12.61, mean_pre_nexp = 10.01, mean_pre_sd_exp = 2,
                  mean_pre_sd_nexp = 2, r_pre_post_exp = 0.7, r_pre_post_nexp = 0.7)
  f <- .qh_flags(.qh_cv(d, measure = "d"))
  expect_match(f, sprintf("[DISCORDANT] Endpoint and change estimates differ beyond chance: d = -0.3 (means_sd_pre_post) and 1 (means_sd), md = -0.6 and 2, a difference of 2.6 (2.59 beyond the rounding of the printed values), %s times",
                          round(2.59 / sqrt(0.4), 1)), fixed = TRUE)
  for (w in four) expect_false(grepl(w, f, fixed = TRUE), info = w)
  # within chance (baseline 11.01 against 10.01: 0.99 / 0.632 = 1.6 SEs): no message of the five
  f2 <- .qh_flags(.qh_cv(transform(d, mean_pre_exp = 11.01), measure = "d"))
  for (w in c(four, "differ beyond chance")) expect_false(grepl(w, f2, fixed = TRUE), info = w)
  # means against medians, 30 / 30: md 2 against 0. The chance SD of the gap is that of the Luo mean
  # of the quartiles, 0.375 per sigma / sqrt(n) at n = 30, times the SE of the means route
  # sqrt(9 / 30 + 9 / 30) (fD-01 of the verification of 2026-11-22, re-pinned: it was 0.76, the SD
  # of the raw median, sqrt(pi / 2 - 1))
  mm <- data.frame(study_id = "m", n_exp = 30, n_nexp = 30, mean_exp = 12, mean_nexp = 10, mean_sd_exp = 3,
                   mean_sd_nexp = 3, q1_exp = 8, med_exp = 10, q3_exp = 12, q1_nexp = 8, med_nexp = 10, q3_nexp = 12)
  f3 <- .qh_flags(.qh_cv(mm, measure = "md"))
  expect_match(f3, "[DISCORDANT] Estimates from the means and from the medians differ beyond chance: md = 0 (med_quarts) and 2 (means_sd)",
               fixed = TRUE)
  expect_match(f3, sprintf("%s times", round(2 / (0.375 * sqrt(9 / 30 + 9 / 30)), 1)), fixed = TRUE)
  for (w in four) expect_false(grepl(w, f3, fixed = TRUE), info = w)
  # a correct row with means and medians close: nothing
  mm2 <- transform(mm, q1_exp = 10, med_exp = 12, q3_exp = 14)
  f4 <- .qh_flags(.qh_cv(mm2, measure = "g"))
  for (w in c(four, "differ beyond chance")) expect_false(grepl(w, f4, fixed = TRUE), info = w)
  # the threshold measured with the maintainer (3.29): a gap of 3 chance SEs is not reported
  expect_equal(.default_flag_options()$estimand_gap_z, 3.89)
  # (baseline 11.92: the gap beyond the rounding, 11.92 - 10.01 - 0.01 = 1.9, is 1.9 / 0.632 = 3.0 SEs of a baseline
  # difference, a Welch t whose normal equivalent 2.8 is below 3.29; re-pinned from the baseline 12.0 beside the
  # integer 10)
  f5 <- .qh_flags(.qh_cv(transform(d, mean_pre_exp = 11.92), measure = "d"))
  expect_lt(qnorm(pt(1.9 / sqrt(0.4), 38, lower.tail = FALSE), lower.tail = FALSE), 3.29)
  expect_false(grepl("differ beyond chance", f5, fixed = TRUE))
  # a value the user entered is of no known design: a pair with it keeps the four checks
  u <- data.frame(study_id = "u", n_exp = 20, n_nexp = 20, mean_change_exp = 0.5, mean_change_sd_exp = 2,
                  mean_change_nexp = 0, mean_change_sd_nexp = 2, user_es_crude = 2.5, user_se_crude = 0.4,
                  user_es_original_measure_crude = "d", r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  fu <- .qh_flags(.qh_cv(u, measure = "d"))
  expect_false(grepl("differ beyond chance", fu, fixed = TRUE))
  # since 2.0.3 a value of no plan on a row whose routes are read by group (eA2) is read against each route and
  # named with its nearest pair (Q-M1-7); re-pinned from "Large min-max difference"
  expect_match(fu, "Large difference between the entered value and a change estimate", fixed = TRUE)
  # A pair of both kinds (fH-02 of the verification of 2026-11-22, third correction round): an endpoint
  # from medians (quartiles 13 / 15 / 17 against 8 / 10 / 12) against changes of 2 (SD 4) in both
  # groups, 30 / 30, under d. The chance SD adds in quadrature the baseline difference,
  # sqrt(1/30 + 1/30), and the gap of the mean and of the SD rebuilt from the quartiles, from the
  # package's table at n = 30 under Luo (0.375 and 0.901 per sigma), the SD gap times the d of the
  # median route: c^2/30 x 2 + d^2 x (0.5^2 x 0.901^2/30 x 2)
  expect_equal(unlist(.e14_med_chance("med_quarts", "luo", 30)[c("c", "s")]), c(c = 0.375, s = 0.901))
  pc <- data.frame(study_id = "p", n_exp = 30, n_nexp = 30, q1_exp = 13, med_exp = 15, q3_exp = 17,
                   q1_nexp = 8, med_nexp = 10, q3_nexp = 12, mean_change_exp = 2, mean_change_sd_exp = 4,
                   mean_change_nexp = 2, mean_change_sd_nexp = 4, r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  rpc <- .qh_cv(pc, measure = "d")
  d_med <- rpc[[which(vapply(rpc, function(fr) identical(as.character(fr$info_used[1]), "med_quarts"), logical(1)))]]$d
  chance <- sqrt(2 / 30 + 2 * 0.375^2 / 30 + d_med^2 * 2 * 0.5^2 * 0.901^2 / 30)
  fpc <- .qh_flags(rpc)
  expect_match(fpc, sprintf("[DISCORDANT] An endpoint estimate from medians and a change estimate differ beyond chance: d = 0 (mean_change_sd) and %s (med_quarts), a difference of %s, %s times",
                            signif(d_med, 4), signif(d_med, 3), round(d_med / chance, 1)), fixed = TRUE)
  expect_match(fpc, sprintf("give by chance (%s)", signif(chance, 3)), fixed = TRUE)
})

test_that("QH15 (hH-06): a column named like one of the sheet up to case or punctuation is named", {
  d <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_exp = 12, mean_nexp = 10, Mean_SD_exp = 4,
                  mean_sd_nexp = 4, student_t = 1.94)
  expect_warning(convert_df(d, measure = "g", verbose = FALSE), "'Mean_SD_exp' -> 'mean_sd_exp'", fixed = TRUE)
  d2 <- data.frame(study_id = "a", N_exp = 30, n_nexp = 30, mean.exp = 12)
  w <- character(0)
  withCallingHandlers(invisible(convert_df(d2, measure = "g", verbose = FALSE)),
                      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
                      message = function(x) invokeRestart("muffleMessage"))
  expect_true(any(grepl("'N_exp' -> 'n_exp', 'mean.exp' -> 'mean_exp'", w, fixed = TRUE)))
})

test_that("QH17 (hJ-05): the note on a biserial correlation outside -1 to 1 prints under r and z only", {
  key <- "viechtbauer_biserial_out_of_range"
  run <- function(m) {
    if (exists(key, envir = .mcv_notices, inherits = FALSE)) rm(list = key, envir = .mcv_notices)
    msg <- character(0)
    withCallingHandlers(invisible(convert_df(df.haza, measure = m)),
                        message = function(x) { msg <<- c(msg, conditionMessage(x)); invokeRestart("muffleMessage") },
                        warning = function(x) invokeRestart("muffleWarning"))
    any(grepl("biserial correlation that falls outside", msg, fixed = TRUE))
  }
  expect_false(run("g"))
  expect_true(run("r"))
})

test_that("QH18 (hX-05): under correct_inputs = FALSE an infinite input gives no infinite estimate", {
  d <- data.frame(study_id = "a", mean_exp = Inf, mean_sd_exp = 3, mean_nexp = 8, mean_sd_nexp = 3.2, n_exp = 40,
                  n_nexp = 60)
  res <- suppressWarnings(suppressMessages(convert_df(d, measure = "md", correct_inputs = FALSE, verbose = FALSE)))
  s <- .qh_sm(res, flags = TRUE)
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "[INVALID] Non-finite input: 'mean_exp' = Inf, kept in the data but not read", fixed = TRUE)
  expect_identical(attr(res, "raw_data")$mean_exp, Inf)
  a <- data.frame(study_id = "a", cronbach_alpha = -Inf, n_sample = 100, n_items = 10)
  s <- .qh_sm(suppressWarnings(suppressMessages(convert_df(a, measure = "alpha", correct_inputs = FALSE,
                                                           verbose = FALSE))), flags = TRUE)
  expect_true(is.na(s$es_crude))
  expect_false(grepl("Mathematically possible", s$flags_crude, fixed = TRUE))
})
