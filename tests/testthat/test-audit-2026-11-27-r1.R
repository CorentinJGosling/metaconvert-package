# Seventh fix round of the broad audit of 59f8bb0 (verification of 2026-11-27, findings b), corrector R1: the checks
# after the computation and E14. One block per finding (or per group of one cause); every block fails on
# verif6/tree_fix6 (the tree before the round) and passes on the working tree, except the guard pins of question 6
# (bH-03 to bH-06), which pass on both and fail on their mutation. Expected values are computed by hand in the
# comments.
skip_on_cran()

.r1_q <- function(e) suppressWarnings(suppressMessages(e))
# (these blocks pin how the gap is read, at the thresholds of 2.0.3: the defaults rose after it, test-flags-gap-thresholds.R)
.r1_gap <- list(estimand_gap_z = 3.29, estimand_gap_z_small = 2.58)
.r1_o <- function(df, measure, ...) .r1_q(convert_df(df, measure = measure, verbose = FALSE, ...))
.r1_s <- function(df, measure, ..., fo = .r1_gap) .r1_q(summary(.r1_o(df, measure, ...), flags = TRUE, flag_options = fo))
.r1_f <- function(df, measure, scope = "crude", ...) {
  s <- .r1_s(df, measure, ...)
  f <- s[[paste0("flags_", scope)]]
  if (is.null(f)) f <- s$flags
  f[is.na(f)] <- ""
  as.character(f)
}
.r1_msgs <- function(f) trimws(strsplit(f, "; ", fixed = TRUE)[[1]])

test_that("bF-02: F2 and C10 read the group sizes the route read, a group completed from n_sample included", {
  # the card of F/08: 30 / 30, pre/post means, the baseline SD 5 and the follow-up SD 30 (read from SEs), r 0.5, the
  # control size given by n_sample = 60. Ceiling by hand: L = (v_chg / 30 + v_chg / 30) / S^2 / (2 / 30) with
  # v_chg = 25 + 900 - 2 x 0.5 x 5 x 30 = 775, S^2 = 25: L = 31, 2.5 sqrt(31 x 2 / 30 + 1.6^2 / 120) = 3.61 > 1.486
  mk <- function(mixed, nexp) {
    data.frame(study_id = "f2", n_exp = 30, n_nexp = nexp, n_sample = 60, mean_pre_exp = 50, mean_exp = 40,
               mean_pre_nexp = 50, mean_nexp = 48, mean_pre_sd_exp = if (mixed) 5 else NA,
               mean_pre_se_exp = if (mixed) NA else 5 / sqrt(30), mean_se_exp = 30 / sqrt(30),
               mean_pre_se_nexp = 5 / sqrt(30), mean_se_nexp = 30 / sqrt(30), r_pre_post_exp = 0.5,
               r_pre_post_nexp = 0.5)
  }
  L <- (775 / 30 + 775 / 30) / 25 / (2 / 30)
  expect_equal(L, 31)
  expect_gt(2.5 * sqrt(L * 2 / 30 + 1.6^2 / 120), 3.6)
  for (mixed in c(TRUE, FALSE)) {
    for (nexp in c(NA, 30)) {
      s <- .r1_s(mk(mixed, nexp), "d", es_selected = "hierarchy", hierarchy = "means_se_pre_post > means_se")
      expect_identical(as.character(s$info_used_crude), "means_se_pre_post")
      expect_equal(s$se_crude, 1.4865, tolerance = 1e-4)
      expect_false(grepl("Implausibly large SE", s$flags_crude, fixed = TRUE), info = paste(mixed, nexp))
    }
  }
  # C10 reads the sizes the route read: an md and its SE with n_exp 10 beside n_sample 250, the md_se route reading
  # the control as 240 (ratio 24, beyond 20), as the same row with n_nexp = 240 entered
  e <- data.frame(study_id = c("c10a", "c10b"), n_exp = 10, n_nexp = c(NA, 240), n_sample = 250, md = 2, md_se = 0.5)
  fe <- .r1_f(e, "d")
  for (k in 1:2) {
    expect_match(fe[k], "[INFO] Extreme group size imbalance: 10 vs 240 (ratio: 24.0, threshold: 20)", fixed = TRUE,
                 info = paste(k))
  }
})

test_that("bF-03: E10 reads the sizes the plotted means and the adjusted means routes read", {
  # SDs 20 (n 10) and 5 (n 90 = 100 - 10): Welch SE sqrt(400 / 10 + 25 / 90) = 6.3465, pooled-SD SE
  # sqrt((9 x 400 + 89 x 25) / 98) sqrt(1 / 10 + 1 / 90) = 2.5699, ratio 2.470. Against an entered md with an SE of 2.6:
  # 6.3465 / 2.470 / 2.6 = 0.99, no message; against 1.0: 2.57, reported
  welch <- sqrt(400 / 10 + 25 / 90); pooled <- sqrt((9 * 400 + 89 * 25) / 98) * sqrt(1 / 10 + 1 / 90)
  expect_equal(welch / pooled, 2.470, tolerance = 1e-3)
  se_e <- 20 / sqrt(10); se_n <- 5 / sqrt(90)
  base <- data.frame(n_exp = 10, n_nexp = c(NA, 90), n_sample = 100)
  cases <- list(
    plot = cbind(base, study_id = "plot", plot_mean_exp = 50, plot_mean_nexp = 40,
                 plot_mean_se_lo_exp = 50 - se_e, plot_mean_se_up_exp = 50 + se_e,
                 plot_mean_se_lo_nexp = 40 - se_n, plot_mean_se_up_nexp = 40 + se_n, md = 10),
    ancova_se = cbind(base, study_id = "anc", ancova_mean_exp = 50, ancova_mean_nexp = 40,
                      ancova_mean_se_exp = se_e, ancova_mean_se_nexp = se_n, ancova_md = 10,
                      cov_outcome_r = 0.5, n_cov_ancova = 1),
    ancova_plot = cbind(base, study_id = "ancp", plot_ancova_mean_exp = 50, plot_ancova_mean_nexp = 40,
                        plot_ancova_mean_se_lo_exp = 50 - se_e, plot_ancova_mean_se_up_exp = 50 + se_e,
                        plot_ancova_mean_se_lo_nexp = 40 - se_n, plot_ancova_mean_se_up_nexp = 40 + se_n,
                        ancova_md = 10, cov_outcome_r = 0.5, n_cov_ancova = 1))
  for (nm in names(cases)) {
    se_col <- if (nm == "plot") "md_se" else "ancova_md_se"
    ok <- cases[[nm]]; ok[[se_col]] <- 2.6
    f <- .r1_s(ok, "md")
    fl <- paste(f$flags_crude, f$flags_adjusted)
    for (k in 1:2) expect_false(grepl("Precision disagreement", fl[k], fixed = TRUE), info = paste(nm, k))
    # an SE 2.57 times narrower than the pooled one is still reported, whether n_nexp is entered or completed
    bad <- cases[[nm]]; bad[[se_col]] <- 1
    g <- .r1_s(bad, "md")
    gl <- paste(g$flags_crude, g$flags_adjusted)
    for (k in 1:2) expect_match(gl[k], "Precision disagreement between estimates", fixed = TRUE, info = paste(nm, k))
  }
})

test_that("bF-04: the chance gap of E14 reads the group sizes the routes of the pair read", {
  # the card of F/15: an endpoint d of 1.5 (means 65 / 50, SD 10) against a change d of 0.601, 30 / 30, the control
  # size given by n_sample = 60: sqrt(1 / 30 + 1 / 30) = 0.2582, (1.5 - 0.6008) / 0.2582 = 3.48 times, beyond 3.29
  mk <- function(mixed, ent) {
    data.frame(study_id = "e14", n_exp = 30, n_nexp = if (ent) 30 else NA, n_sample = 60, mean_exp = 65,
               mean_nexp = 50, mean_sd_exp = if (mixed) 10 else NA, mean_se_exp = if (mixed) NA else 10 / sqrt(30),
               mean_se_nexp = 10 / sqrt(30), mean_change_exp = 7.5, mean_change_nexp = -2,
               mean_change_se_exp = 10 / sqrt(30), mean_change_se_nexp = 10 / sqrt(30))
  }
  expect_equal(round(sqrt(2 / 30), 3), 0.258)
  for (mixed in c(TRUE, FALSE)) for (ent in c(TRUE, FALSE)) {
    f <- .r1_f(mk(mixed, ent), "d")
    expect_match(f, "[DISCORDANT] Endpoint and change estimates differ beyond chance", fixed = TRUE, info = paste(mixed, ent))
    expect_match(f, "by chance (0.258)", fixed = TRUE, info = paste(mixed, ent))
  }
  # a gap inside the chance band stays silent (the change 9.9: d of the change about 1.33)
  expect_false(grepl("differ beyond chance", .r1_f(transform(mk(TRUE, FALSE), mean_change_exp = 9.9), "d"), fixed = TRUE))
})

test_that("bF-07: under morris_dz a group's own correlation is read with the size the change route read", {
  # the card of F/19: the control's SD of the change 6.3 (an SE times sqrt(40), the change SE route completing n_nexp
  # = 80 - 40), its SDs 10 and 11: own r (100 + 121 - 6.3^2) / (2 x 10 x 11) = 0.8241. Read with that size the pair
  # endpoint / change is compared, as with r_pre_post_nexp = 0.8241 entered
  d <- data.frame(study_id = "dz", n_exp = 40, n_nexp = NA, n_sample = 80, mean_pre_exp = 50, mean_exp = 44,
                  mean_pre_nexp = 58, mean_nexp = 49, mean_pre_sd_exp = 10, mean_sd_exp = 11, mean_pre_sd_nexp = 10,
                  mean_sd_nexp = 11, mean_change_exp = -6, mean_change_nexp = -9,
                  mean_change_se_exp = 6.3 / sqrt(40), mean_change_se_nexp = 6.3 / sqrt(40), md = -5,
                  md_se = 10 * sqrt(2 / 40))
  expect_equal(round((100 + 121 - 6.3^2) / 220, 4), 0.8241)
  f <- .r1_f(d, "d", pre_post_to_smd = "morris_dz")
  m <- grep("Endpoint and change estimates differ beyond chance", .r1_msgs(f), value = TRUE)
  expect_length(m, 1L)
  expect_match(m, "[DISCORDANT] Endpoint and change estimates differ beyond chance: d = -0.5 (md_se) and 0.4762 (mean_change_se)",
               fixed = TRUE)
  expect_match(m, "with the pre-post correlation of the row (0.8241)", fixed = TRUE)
  # the same row with the control's correlation entered: the same pair
  fr <- .r1_f(transform(d, r_pre_post_nexp = 0.8241), "d", pre_post_to_smd = "morris_dz")
  expect_match(fr, "d = -0.5 (md_se) and 0.4762 (mean_change_se)", fixed = TRUE)
})

test_that("bD-01 (sister): a reader of the SDs of one route reads that route's kind of dispersion", {
  # four SDs and four SEs at the pre/post means (the SEs those of other SDs: 5 -> 30 read as SE x sqrt(30), 30 -> 5 as
  # SDs), 30 / 30 entered: the SE route is selected. Its leading term reads the SE SDs (L = 31, ceiling 3.61); read on
  # the SDs (v_chg 775, S^2 900, L 0.86 -> 1, ceiling 2.5 sqrt(2 / 30 + 1.6^2 / 120) = 0.74) a correct SE of 1.486 was
  # "Implausibly large"
  d <- data.frame(study_id = "f2", n_exp = 30, n_nexp = 30, mean_pre_exp = 50, mean_exp = 40, mean_pre_nexp = 50,
                  mean_nexp = 48, mean_pre_sd_exp = 30, mean_sd_exp = 5, mean_pre_sd_nexp = 30, mean_sd_nexp = 5,
                  mean_pre_se_exp = 5 / sqrt(30), mean_se_exp = 30 / sqrt(30), mean_pre_se_nexp = 5 / sqrt(30),
                  mean_se_nexp = 30 / sqrt(30), r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  expect_equal(round(2.5 * sqrt(2 / 30 + 1.6^2 / 120), 2), 0.74)
  s <- .r1_s(d, "d", es_selected = "hierarchy", hierarchy = "means_se_pre_post > means_sd_pre_post")
  expect_identical(as.character(s$info_used_crude), "means_se_pre_post")
  expect_false(grepl("Implausibly large SE", s$flags_crude, fixed = TRUE))
  # the single-group route under dw: the SE route reads 5 -> 30, its leading term (bonett) (25 + 900 - 150) / 25
  # x 30 / 29 = 32.07, ceiling 2.5 sqrt(32.07 / 30 + 4 / 60) = 2.66 > 1.067; read on the SDs 30 -> 5 it was 0.79
  e <- data.frame(study_id = "dw", n_exp = 30, mean_pre_exp = 50, mean_exp = 40, mean_pre_sd_exp = 30, mean_sd_exp = 5,
                  mean_pre_se_exp = 5 / sqrt(30), mean_se_exp = 30 / sqrt(30), r_pre_post_exp = 0.5)
  se <- .r1_s(e, "dw", es_selected = "hierarchy",
              hierarchy = "means_se_pre_post_single_group > means_sd_pre_post_single_group")
  expect_identical(as.character(se$info_used_crude), "means_se_pre_post_single_group")
  expect_gt(2.5 * sqrt((775 / 25 * 30 / 29) / 30 + 4 / 60), se$se_crude)
  expect_false(grepl("Implausibly large SE", se$flags_crude, fixed = TRUE))
})

test_that("I-J1 (handoff of R2): a route called again on a mixed row reads the sizes of its own route, not the record's", {
  # endpoint means SD + SE (the SE route completes n_exp = 32 - 30 = 2) beside mean changes SD (exposed) + CI (control):
  # the CI route completes nothing, received no n_exp and gave no d. The record keeps one size per row (2, from the
  # endpoint family); called again with it, the change route gave d = 0.395
  d <- data.frame(study_id = "tf", n_nexp = 30, n_sample = 32, mean_exp = 55, mean_nexp = 50, mean_sd_exp = 10,
                  mean_se_nexp = 10 / sqrt(30), mean_change_exp = 6, mean_change_nexp = 1, mean_change_sd_exp = 8,
                  mean_change_ci_lo_nexp = 1 - qt(0.975, 29) * 8 / sqrt(30),
                  mean_change_ci_up_nexp = 1 + qt(0.975, 29) * 8 / sqrt(30))
  o <- .r1_o(d, "d")
  mx <- attr(o, "mixed_dispersion")
  expect_true(isTRUE(mx$rows$mean_change_ci[1]) && isTRUE(mx$rows$means_se[1]))
  expect_equal(mx$n$n_exp[1], 2)
  rr <- .r1_q(.route_reread("mean_change_ci", attr(o, "raw_data"), 1L, override = list(), measure = "d", mixed = mx))
  expect_true(is.na(rr$d))
  # the SE route of the same row is called again with its completed size: d (55 - 50) / sp of SDs 10 and 10, n 2 / 30
  re <- .r1_q(.route_reread("means_se", attr(o, "raw_data"), 1L, override = list(), measure = "d", mixed = mx))
  expect_equal(re$d, 0.5, tolerance = 1e-6)
})

test_that("bA-01: a value takes the plan of a route of its own data type only", {
  # rows 65 and 100 of the grid of replay_c/A/07 (seed 2001): the change g printed by the review (0.53 and 0.10) falls on
  # the g of the endpoint 2x2 table within its rounding (0.5334, 0.0977) and on no continuous route (means_sd 0.6086,
  # means_sd_pre_post 0.4619 on row 65): it is of no plan of its type, and no pair of one plan names it
  d <- data.frame(n_exp = c(112L, 158L), n_nexp = c(171L, 288L), n_cases_exp = c(56L, 42L), n_controls_exp = c(56L, 116L),
                  n_cases_nexp = c(47L, 67L), n_controls_nexp = c(124L, 221L), mean_exp = c(55.99, 49.14),
                  mean_nexp = c(49.95, 49.7), mean_sd_exp = c(11.02, 9.05), mean_sd_nexp = c(9.09, 9.7),
                  mean_pre_exp = c(50.13, 48.55), mean_pre_nexp = c(49.33, 50.03), mean_pre_sd_exp = c(10.95, 9.32),
                  mean_pre_sd_nexp = c(8.87, 9.98), r_pre_post_exp = c(0.84, 0.75), r_pre_post_nexp = c(0.74, 0.8),
                  user_es_crude = c(0.53, 0.1), user_ci_lo_crude = c(0.37, -0.03), user_ci_up_crude = c(0.7, 0.22),
                  user_es_original_measure_crude = "g", study_id = c("s065", "s100"))
  skip_if_not_installed("mvtnorm")
  for (m in c("r", "z")) {
    f <- .r1_f(d, m)
    for (k in 1:2) expect_false(grepl("two endpoint estimates", f[k], fixed = TRUE), info = paste(m, k))
  }
  # on row 100 the change g 0.10 [-0.03, 0.22] is given back by the pre/post means route too, its point and its
  # precision: that continuous route is its twin (the 2x2 table, 0.0977, was), and the row is silent under g and d
  # (with the 2x2 as twin the value was compared with means_sd, "Low CI overlap 34.92%")
  for (m in c("g", "d")) {
    expect_false(grepl("CI overlap", .r1_f(d[2, ], m), fixed = TRUE), info = m)
  }
})

test_that("bA-03: a value printed with the Welch interval of a small trial is still represented by its twin", {
  # 5 / 3, endpoints 64.8 (7.5) / 58.3 (10.0): the md 6.5 of means_sd with the interval of t.test() on Welch's 3.40 df,
  # [-13.4, 26.3]: SE (26.3 + 13.4) / 3.92 = 10.13 against sqrt(7.5^2 / 5 + 10^2 / 3) = 6.677, a ratio of 1.517; the
  # band reaches max(1.25, qt(.975, 2) / qnorm(.975)) = 2.195 at min(5, 3) - 1 = 2 df (re-pinned in the eighth round,
  # aM-01: the larger of the two tolerances, the product gave 2.74)
  welch <- sqrt(7.5^2 / 5 + 10^2 / 3)
  ratio <- ((26.3 + 13.4) / (2 * qnorm(0.975))) / welch
  expect_gt(ratio, 1.25)
  expect_lt(ratio, max(1.25, qt(0.975, 2) / qnorm(0.975)))
  d <- data.frame(study_id = "s16", n_exp = 5, n_nexp = 3, mean_exp = 64.8, mean_nexp = 58.3, mean_sd_exp = 7.5,
                  mean_sd_nexp = 10, mean_pre_exp = 52.7, mean_pre_nexp = 59, mean_pre_sd_exp = 3.4, mean_pre_sd_nexp = 4.7,
                  user_es_crude = 6.5, user_ci_lo_crude = -13.4, user_ci_up_crude = 26.3, user_es_original_measure_crude = "md")
  for (m in c("g", "d")) expect_false(grepl("two endpoint estimates", .r1_f(d, m), fixed = TRUE), info = m)
  # at 200 / 200 the band stays 0.8 to max(1.25, qt(.975, 199) / qnorm(.975)) = 1.25 (1.26 under the product of the
  # seventh round): an interval built with the SDs (the SE of an SD entered as SE x 1.5) is not represented, and the
  # value is compared with means_sd
  e <- data.frame(study_id = "s2", n_exp = 200, n_nexp = 200, mean_exp = 55, mean_nexp = 50, mean_sd_exp = 10,
                  mean_sd_nexp = 10, mean_pre_exp = 50, mean_pre_nexp = 50, mean_pre_sd_exp = 10, mean_pre_sd_nexp = 10,
                  user_es_crude = 5, user_ci_lo_crude = round(5 - 1.96 * 1.5 * 1, 2),
                  user_ci_up_crude = round(5 + 1.96 * 1.5 * 1, 2), user_es_original_measure_crude = "md")
  expect_gt(1.5, max(1.25, qt(0.975, 199) / qnorm(0.975)))
  # (re-pinned by eA2 of 2.0.3: the row holds routes of two plans, read in two plans, so the message names the plan)
  expect_match(.r1_f(e, "g"), "[DISCORDANT] Low CI overlap between two endpoint estimates: 40.92% (threshold: 85%) - user_input_crude and means_sd",
               fixed = TRUE)
})

test_that("bA-04: under morris_dz the r note leaves the pairs of two change routes, which read no correlation", {
  # mean changes 6 (SD 10) and 1 (SD 10), 80 / 80, and a paired t of another outcome (1.7 times): two change routes,
  # d_z = change / SD of the change and its SE free of r under morris_dz
  d <- data.frame(study_id = "c", n_exp = 80, n_nexp = 80, mean_change_exp = 6, mean_change_sd_exp = 10,
                  mean_change_nexp = 1, mean_change_sd_nexp = 10, paired_t_exp = 1.7 * 6 / 10 * sqrt(80),
                  paired_t_nexp = 1 / 10 * sqrt(80))
  f <- .r1_f(d, "g", pre_post_to_smd = "morris_dz")
  m <- grep("CI overlap", .r1_msgs(f), value = TRUE)
  expect_gt(length(m), 0L)
  expect_false(any(grepl("r-sensitive", m, fixed = TRUE)))
  # under bonett the change routes are brought back with r (d_rm): the note stays
  fb <- .r1_f(d, "g")
  mb <- grep("CI overlap", .r1_msgs(fb), value = TRUE)
  expect_gt(length(mb), 0L)
  expect_true(all(grepl("r-sensitive", mb, fixed = TRUE)))
})

test_that("bD-02: E14 names the change statistic no correlation gives, and gives the SD advice to an SD only", {
  # 120 / 120, the exposed group 50 -> 56 with SDs 9.8 / 12.1 and a paired t of 100: the SD of the change it implies is
  # 6 sqrt(120) / 100 = 0.6573, below |9.8 - 12.1| = 2.3, on a row without any SD of the change. Re-pinned by eB3 of
  # 2.0.3: beside the endpoint means E14 reads the md of the pair and no correlation, so the changes 6 and 0.5 are
  # entered and the endpoint enters as its Cohen's d, 5.5 / 11.19 = 0.49
  expect_equal(round(6 * sqrt(120) / 100, 3), 0.657)
  d <- data.frame(n_exp = 120, n_nexp = 120, pre_post_to_smd = "morris_dz", mean_pre_sd_exp = 9.8, mean_sd_exp = 12.1,
                  mean_pre_sd_nexp = 9.9, mean_sd_nexp = 10.2, cohen_d = 0.49, mean_change_exp = 6, mean_change_nexp = 0.5,
                  paired_t_exp = 100, paired_t_nexp = 0.9)
  for (m in c("d", "g")) {
    f <- .r1_f(d, m)
    expect_match(f, "no pre-post correlation gives the paired t of the exposed group (an SD of the change of 0.657, below |9.8 - 12.1| = 2.3), so that group is compared as it stands. Check the paired t",
                 fixed = TRUE, info = m)
    expect_false(grepl("check the SD of the change", f, fixed = TRUE), info = m)
  }
  # a within-group d of the change-score type: 6 / 9.13 = 0.657
  e <- transform(d[, setdiff(names(d), c("paired_t_exp", "paired_t_nexp"))], paired_d_exp = 9.13, paired_d_nexp = 0.08,
                 paired_d_type = "change_score")
  fe <- .r1_f(e, "d")
  expect_match(fe, "no pre-post correlation gives the within-group d of the change-score type of the exposed group (an SD of the change of 0.657",
               fixed = TRUE)
  expect_match(fe, "Check the within-group d of the change-score type", fixed = TRUE)
  # the SD of the change keeps its text (cD-04)
  s <- transform(d[, setdiff(names(d), c("paired_t_exp", "paired_t_nexp"))], mean_change_exp = 6, mean_change_sd_exp = 0.63,
                 mean_change_nexp = 0.5, mean_change_sd_nexp = 6.1)
  expect_match(.r1_f(s, "d"), "no pre-post correlation gives the SD of the change of the exposed group (0.63, below |9.8 - 12.1| = 2.3), so that group is compared as it stands. The SE of the change entered as its SD gives such a value: check the SD of the change",
               fixed = TRUE)
})

test_that("bD-03: the two correlations printed beside a scaled value give back the value as printed", {
  # far_ent_039 of D/05: two groups of 120 / 250, r entered 0.512 / 0.413, the pre/post means route brought to the SD of
  # the scores with them: d_rm = D_j sqrt(2 (1 - x)) / sqrt(s0^2 + s1^2 - 2 x s0 s1) per group. Re-pinned by eB3 of
  # 2.0.3: beside endpoint means E14 reads the md of the pair and no correlation, so the endpoint enters as its Cohen's
  # d, 32.14 / 13.575 = 2.37, and the mean-change route is the one brought back (its SDs of the change, 14.017 and
  # 13.571, are the ones the pre/post SDs give at 0.512 and 0.413, so the scaled value is the same)
  d <- data.frame(n_exp = 120, n_nexp = 250, pre_post_to_smd = "morris_dz", mean_pre_sd_exp = 13.26,
                  cohen_d = 2.37, mean_sd_exp = 14.96, mean_pre_sd_nexp = 12.17,
                  mean_sd_nexp = 12.86, mean_change_exp = 12.16, mean_change_sd_exp = 14.017, mean_change_nexp = -0.87,
                  mean_change_sd_nexp = 13.571, r_pre_post_exp = 0.512, r_pre_post_nexp = 0.413)
  # the mean-change route: d_z of each group times sqrt(2 (1 - x)), its SD of the change as entered
  v_at <- function(xe, xn) 12.16 / 14.017 * sqrt(2 * (1 - xe)) - (-0.87) / 13.571 * sqrt(2 * (1 - xn))
  f <- .r1_f(d, "d")
  m <- regmatches(f, regexpr("of the row \\(([0-9.]+) and ([0-9.]+) in the two groups\\): ([-0-9.]+) and ([-0-9.]+)", f))
  expect_length(m, 1L)
  xs <- as.numeric(regmatches(m, gregexpr("-?[0-9]+\\.[0-9]+", m))[[1]])
  # the printed value is the scaled one at 4 significant digits, and the printed correlations give it back
  expect_true(signif(v_at(0.512, 0.413), 4) %in% xs[3:4])
  expect_true(signif(v_at(xs[1], xs[2]), 4) %in% xs[3:4])
})

test_that("bD-04: a mean change is read at the rounding of its own last decimal", {
  # 100 / 100 under morris_dz, the control 49.97 -> 50.34 (0.37) with its change printed 0.4 beside an SD printed 8.55:
  # |0.4 - 0.37| = 0.03 within 0.05 (half a unit of one decimal) + 0.01 (a unit of the means)
  d <- data.frame(n_exp = 100, n_nexp = 100, pre_post_to_smd = "morris_dz", mean_pre_exp = 50.02, mean_pre_sd_exp = 10.21,
                  mean_exp = 55.52, mean_sd_exp = 10.43, mean_pre_nexp = 49.97, mean_pre_sd_nexp = 10.12, mean_nexp = 50.34,
                  mean_sd_nexp = 10.38, mean_change_exp = 5.5, mean_change_sd_exp = 8.55, mean_change_nexp = 0.4,
                  mean_change_sd_nexp = 8.55)
  for (m in c("d", "g", "r")) expect_false(grepl("Mean change differs", .r1_f(d, m), fixed = TRUE), info = m)
  expect_false(grepl("Mean change differs", .r1_f(transform(d, mean_change_sd_exp = NA, mean_change_sd_nexp = NA,
                                                                mean_change_se_exp = 0.855, mean_change_se_nexp = 0.855), "d"),
                     fixed = TRUE))
  # beyond the rounding (0.5 against 0.37: 0.13 > 0.06): still named
  expect_match(.r1_f(transform(d, mean_change_nexp = 0.5), "d"), "Mean change differs from the pre/post means: 0.5 against 0.37 (non-exposed group)",
               fixed = TRUE)
  # the sister under mdw (E11): the within-group change 0.4 [-1.27, 2.07] beside 49.97 -> 50.34
  e <- data.frame(study_id = "w", n_exp = 100, mean_pre_exp = 49.97, mean_pre_sd_exp = 10.12, mean_exp = 50.34,
                  mean_sd_exp = 10.38, user_es_crude = 0.4, user_ci_lo_crude = -1.27, user_ci_up_crude = 2.07,
                  user_es_original_measure_crude = "mdw")
  expect_false(grepl("Mean change differs", .r1_f(e, "mdw"), fixed = TRUE))
  expect_match(.r1_f(transform(e, user_es_crude = 0.5), "mdw"), "Mean change differs from the pre/post means: 0.5 against 0.37",
               fixed = TRUE)
})

test_that("bD-05: a mean change off its means within twice the SE of the baseline mean is [INFO], [DISCORDANT] beyond", {
  # the control 50.3 -> 52.1 (1.8) beside a change of 1.5 of its 80 completers: |1.5 - 1.8| = 0.3 under
  # 2 x 10.1 / sqrt(80) = 2.258, and the 1.6 of a change of 3.4 is too (a note since the version after 2.0.3)
  d <- data.frame(n_exp = 80, n_nexp = 80, pre_post_to_smd = "morris_dz", mean_pre_exp = 50, mean_pre_sd_exp = 10.2,
                  mean_exp = 58, mean_sd_exp = 10.6, mean_pre_nexp = 50.3, mean_pre_sd_nexp = 10.1, mean_nexp = 52.1,
                  mean_sd_nexp = 10.4, mean_change_exp = 8, mean_change_sd_exp = 6.4, mean_change_nexp = 1.5,
                  mean_change_sd_nexp = 6.5)
  expect_lt(0.3, 2 * 10.1 / sqrt(80))
  for (m in c("d", "or")) {
    f <- .r1_f(d, m)
    expect_match(f, "[INFO] Mean change differs from the pre/post means: 1.5 against 1.8 (non-exposed group)", fixed = TRUE, info = m)
    f <- .r1_f(transform(d, mean_change_nexp = 3.4), m)
    expect_match(f, "[INFO] Mean change differs from the pre/post means: 3.4 against 1.8 (non-exposed group) - a change of the completers beside the baseline mean of all participants assessed at baseline, or a change estimated by a model (least-squares mean), gives such a gap",
                 fixed = TRUE, info = m)
    expect_false(grepl("[DISCORDANT] Mean change differs", f, fixed = TRUE), info = m)
  }
  # the card of cD-02 (16 against 8, 120 / 120): 8 beyond 2 x 10.2 / sqrt(120) = 1.86, [DISCORDANT]
  e <- data.frame(n_exp = 120, n_nexp = 120, pre_post_to_smd = "morris_dz", mean_pre_exp = 50, mean_pre_sd_exp = 10.2,
                  mean_exp = 58, mean_sd_exp = 10.6, mean_pre_nexp = 50.3, mean_pre_sd_nexp = 10.1, mean_nexp = 52.1,
                  mean_sd_nexp = 10.4, mean_change_exp = 16, mean_change_sd_exp = 6.4, mean_change_nexp = 1.8,
                  mean_change_sd_nexp = 6.5)
  fe <- .r1_f(e, "d")
  expect_match(fe, "[DISCORDANT] Mean change differs from the pre/post means: 16 against 8 (exposed group)", fixed = TRUE)
  expect_false(grepl("completers", fe, fixed = TRUE))
  # one rule with E11 under mdw: the within-group change 3.4 [1.97, 4.83] of 80 beside 50.3 -> 52.1 is
  # [INFO], as 1.5 is, and 16 is [DISCORDANT]
  w <- data.frame(study_id = "w", n_exp = 80, mean_pre_exp = 50.3, mean_pre_sd_exp = 10.1, mean_exp = 52.1, mean_sd_exp = 10.4,
                  user_es_crude = 1.5, user_ci_lo_crude = 0.07, user_ci_up_crude = 2.93, user_es_original_measure_crude = "mdw")
  expect_match(.r1_f(w, "mdw"), "[INFO] Mean change differs from the pre/post means: 1.5 against 1.8 - a change of the completers",
               fixed = TRUE)
  expect_match(.r1_f(transform(w, user_es_crude = 3.4, user_ci_lo_crude = 1.97, user_ci_up_crude = 4.83), "mdw"),
               "[INFO] Mean change differs from the pre/post means: 3.4 against 1.8 - a change of the completers", fixed = TRUE)
  expect_match(.r1_f(transform(w, user_es_crude = 16, user_ci_lo_crude = 14.57, user_ci_up_crude = 17.43), "mdw"),
               "[DISCORDANT] Mean change differs from the pre/post means: 16 against 1.8", fixed = TRUE)
  # the direct text keeps [DISCORDANT] without the SE of the baseline mean
  expect_identical(.change_off_means_msg(16, 8), "[DISCORDANT] Mean change differs from the pre/post means: 16 against 8")
})

test_that("bD-06: the r note of an E14 pair is read on its verdict, under cooper as under morris_dz", {
  # pre/post means only, 100 / 100, r by default (0.8). Endpoint d (62 - 50) / 11 = 1.0909 against the pre/post d_rm
  # 2 sqrt(0.4) / sqrt(100 + 121 - 2 x 0.8 x 110) = 0.1886: (1.0909 - 0.1886) / sqrt(2 / 100) = 6.38 times; at r 0.5 and
  # 0.99 d_rm is 0.1898 and 0.1580, 6.37 and 6.60 times: the verdict does not move, no note
  drm <- function(D, s0, s1, r) D * sqrt(2 * (1 - r)) / sqrt(s0^2 + s1^2 - 2 * r * s0 * s1)
  ch <- sqrt(2 / 100)
  for (r in c(0.5, 0.8, 0.99)) expect_gt((12 / 11 - drm(2, 10, 11, r)) / ch, 3.29)
  a <- data.frame(study_id = "a", n_exp = 100, n_nexp = 100, mean_pre_exp = 60, mean_pre_sd_exp = 10, mean_exp = 62,
                  mean_sd_exp = 11, mean_pre_nexp = 50, mean_pre_sd_nexp = 10, mean_nexp = 50, mean_sd_nexp = 11)
  for (st in c("cooper", "morris_dz")) {
    m <- grep("Endpoint and change estimates differ", .r1_msgs(.r1_f(a, "d", pre_post_to_smd = st)), value = TRUE)
    expect_length(m, 1L)
    expect_false(grepl("r-sensitive", m, fixed = TRUE), info = st)
  }
  # follow-up SDs of 20 (baseline 10): the endpoint d (64 - 48) / 20 = 0.8 against the pre/post d_rm of changes 4 and -2,
  # 6 x 0.6325 / sqrt(100 + 400 - 320) = 0.2828: (0.8 - 0.2828) / sqrt(2 / 100) = 3.66 times; at r 0.5 the d_rm is
  # 6 / sqrt(300) = 0.3464, 3.21 times, under 3.29: the verdict moves with r, the note stays
  b <- data.frame(study_id = "b", n_exp = 100, n_nexp = 100, mean_pre_exp = 60, mean_pre_sd_exp = 10, mean_exp = 64,
                  mean_sd_exp = 20, mean_pre_nexp = 50, mean_pre_sd_nexp = 10, mean_nexp = 48, mean_sd_nexp = 20)
  d_end <- (64 - 48) / 20
  dr <- function(r) drm(4, 10, 20, r) - drm(-2, 10, 20, r)
  expect_gt((d_end - dr(0.8)) / ch, 3.29)
  expect_lt((d_end - dr(0.5)) / ch, 3.29)
  # (re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the md of the pair, 6 against 16, a gap of 10 = the
  # baseline difference, which reads no correlation: no note under either standardizer)
  for (st in c("cooper", "morris_dz")) {
    m <- grep("Endpoint and change estimates differ", .r1_msgs(.r1_f(b, "d", pre_post_to_smd = st)), value = TRUE)
    expect_length(m, 1L)
    expect_match(m, "md = 6 and 16, a difference of 10 (9 beyond the rounding of the printed values), 6.4 times",
                 fixed = TRUE, info = st)
    expect_false(grepl("r-sensitive", m, fixed = TRUE), info = st)
  }
  # the rule of the note is read where the endpoint gives no md, a Cohen's d beside mean changes under cooper (the d_rm
  # of the changes at the default 0.8): 1.09 against changes 2 and 0 with an SD of the change of 6.708 (the one SDs of
  # 10 and 11 give at 0.8), 0.1886, 6.4 times, 5.6 at r 0.5 and 7.4 at 0.99: no note; 0.8 against changes 4 and -2 with
  # an SD of the change of 13.42 (SDs of 10 and 20 at 0.8), 0.2828, 3.7 times, 2.5 at r 0.5: the note
  for (r in c(0.5, 0.8, 0.99)) expect_gt((1.09 - 2 / 6.708 * sqrt(2 * (1 - r))) / ch, 3.29)
  expect_lt((0.8 - 6 / 13.42 * sqrt(2 * (1 - 0.5))) / ch, 3.29)
  a2 <- data.frame(study_id = "a2", n_exp = 100, n_nexp = 100, cohen_d = 1.09, mean_change_exp = 2, mean_change_sd_exp = 6.708,
                   mean_change_nexp = 0, mean_change_sd_nexp = 6.708)
  ma <- grep("Endpoint and change estimates differ", .r1_msgs(.r1_f(a2, "d", pre_post_to_smd = "cooper")), value = TRUE)
  expect_length(ma, 1L)
  expect_false(grepl("r-sensitive", ma, fixed = TRUE))
  b2 <- data.frame(study_id = "b2", n_exp = 100, n_nexp = 100, cohen_d = 0.8, mean_change_exp = 4, mean_change_sd_exp = 13.42,
                   mean_change_nexp = -2, mean_change_sd_nexp = 13.42)
  mb <- grep("Endpoint and change estimates differ", .r1_msgs(.r1_f(b2, "d", pre_post_to_smd = "cooper")), value = TRUE)
  expect_length(mb, 1L)
  expect_match(mb, "(r-sensitive: depends on the default r_pre_post - re-check with the true pre-post correlation)",
               fixed = TRUE)
})

test_that("bA-02: a represented value whose estimate of the measure analysed is far from its twin's is named", {
  # 17 / 147, endpoints 59.1 (7.4) / 50.0 (10.2): the md 9.1 [5.2, 13.0] of RevMan, SE 1.990 against the Welch SE of
  # means_sd sqrt(7.4^2 / 17 + 10.2^2 / 147) = 1.982 (represented). Its g reads the SD its interval implies as if the
  # variances were equal, 1.990 / sqrt(1 / 17 + 1 / 147) = 7.807, where the pooled SD of the means is 9.959
  sp <- sqrt((16 * 7.4^2 + 146 * 10.2^2) / 162)
  J <- exp(lgamma(162 / 2) - log(sqrt(162 / 2)) - lgamma(161 / 2))
  g_tw <- J * 9.1 / sp
  g_val <- J * 9.1 / (((13 - 5.2) / (2 * qnorm(0.975))) / sqrt(1 / 17 + 1 / 147))
  expect_gt(abs(g_val / g_tw - 1), 0.10)
  d <- data.frame(study_id = "a15", n_exp = 17, n_nexp = 147, mean_exp = 59.1, mean_nexp = 50, mean_sd_exp = 7.4,
                  mean_sd_nexp = 10.2, mean_pre_exp = 50.7, mean_pre_nexp = 51.5, mean_pre_sd_exp = 9, mean_pre_sd_nexp = 10.5,
                  user_es_crude = 9.1, user_ci_lo_crude = 5.2, user_ci_up_crude = 13, user_es_original_measure_crude = "md")
  s <- .r1_s(d, "g")
  expect_equal(s$es_crude, g_val, tolerance = 1e-3)
  m <- grep("Entered value converted to g", .r1_msgs(s$flags_crude), value = TRUE)
  expect_length(m, 1L)
  expect_match(m, "^\\[INFO\\] ")
  expect_match(m, sprintf("g = %s, where means_sd gives %s for the same mean difference", format(signif(s$es_crude, 4)),
                          format(signif(g_tw, 4))), fixed = TRUE)
  expect_false(grepl("[DISCORDANT]", s$flags_crude, fixed = TRUE))
  # equal arms and SDs: the two g agree, no note (the md 5 of 60 / 60 with SDs 10, RevMan's interval [1.42, 8.58])
  e <- data.frame(study_id = "e", n_exp = 60, n_nexp = 60, mean_exp = 55, mean_nexp = 50, mean_sd_exp = 10, mean_sd_nexp = 10,
                  mean_pre_exp = 50, mean_pre_nexp = 50, mean_pre_sd_exp = 10, mean_pre_sd_nexp = 10, user_es_crude = 5,
                  user_ci_lo_crude = 1.42, user_ci_up_crude = 8.58, user_es_original_measure_crude = "md")
  expect_false(grepl("Entered value converted", .r1_f(e, "g"), fixed = TRUE))
  # the gap must also exceed the rounding of the value as printed, carried to the measure analysed (the bench of the
  # integration of 2026-11-27, Bieleninik 2021 in Gao 2025: a g of -0.01 that means_sd gives back at -0.01176). Here
  # a g of -0.01 [-0.29, 0.27] typed g, beside means 49.88 / 50 (SDs 10, 100 / 100): means_sd gives J x -0.012 =
  # -0.01195, 16% from -0.01 but within its pad of 0.005 (50% of 0.01). A value typed as the measure analysed never
  # has the note
  g1 <- data.frame(study_id = "g1", n_exp = 100, n_nexp = 100, mean_exp = 49.88, mean_nexp = 50, mean_sd_exp = 10,
                   mean_sd_nexp = 10, user_es_crude = -0.01, user_ci_lo_crude = -0.29, user_ci_up_crude = 0.27,
                   user_es_original_measure_crude = "g")
  J198 <- exp(lgamma(198 / 2) - log(sqrt(198 / 2)) - lgamma(197 / 2))
  expect_gt(abs(-0.01 / (J198 * -0.012) - 1), 0.10)
  s1 <- .r1_s(g1, "g")
  expect_identical(as.character(s1$info_used_crude), "user_input_crude")
  expect_false(grepl("Entered value converted", s1$flags_crude, fixed = TRUE))
  # an md near 0: 0.1 [-2.7, 2.9] typed md, means 50.06 / 50. Its g, 0.00986, is 65% from the g of means_sd (0.00598),
  # by the rounding of 0.1 alone (0.05, 50% of the value, carried to its g: 0.00493 > 0.00388)
  m1 <- g1; m1$mean_exp <- 50.06; m1$user_es_crude <- 0.1; m1$user_ci_lo_crude <- -2.7; m1$user_ci_up_crude <- 2.9
  m1$user_es_original_measure_crude <- "md"
  s2 <- .r1_s(m1, "g")
  expect_identical(as.character(s2$info_used_crude), "user_input_crude")
  expect_gt(abs(s2$es_crude - J198 * 0.006) / abs(J198 * 0.006), 0.10)
  expect_lt(abs(s2$es_crude - J198 * 0.006), abs(s2$es_crude) * 0.05 / 0.1)
  expect_false(grepl("Entered value converted", s2$flags_crude, fixed = TRUE))
})

test_that("bH-03 (guard): cD-02 holds under r, z and the log odds ratio, and with the correlation entered", {
  d <- data.frame(study_id = "c", n_exp = 120, n_nexp = 120, pre_post_to_smd = "morris_dz", mean_pre_exp = 50,
                  mean_pre_sd_exp = 10.2, mean_exp = 58, mean_sd_exp = 10.6, mean_pre_nexp = 50.3, mean_pre_sd_nexp = 10.1,
                  mean_nexp = 52.1, mean_sd_nexp = 10.4, mean_change_exp = 16, mean_change_sd_exp = 6.4,
                  mean_change_nexp = 1.8, mean_change_sd_nexp = 6.5)
  # 16 - (58 - 50) = 8, beyond 5%, the rounding and twice the SE of the baseline mean (1.86)
  for (m in c("r", "z", "or")) {
    expect_match(.r1_f(d, m), "[DISCORDANT] Mean change differs from the pre/post means: 16 against 8 (exposed group)",
                 fixed = TRUE, info = m)
  }
  expect_match(.r1_f(transform(d, r_pre_post_exp = 0.6, r_pre_post_nexp = 0.6), "d"),
               "Mean change differs from the pre/post means: 16 against 8", fixed = TRUE)
})

test_that("bH-04 (guard): under or the minimum difference of two continuous estimates is that of their d", {
  # 2000 / 2000: the endpoint means give d 0.30, a t of another analysis d 0.377: 0.077 on d, under 0.1; on the log odds
  # ratio 0.077 pi / sqrt(3) = 0.140, between 0.1 and 0.1 pi / sqrt(3) = 0.181
  expect_true(0.077 * pi / sqrt(3) > 0.1 && 0.077 * pi / sqrt(3) < 0.1 * pi / sqrt(3))
  a <- data.frame(study_id = "a5", n_exp = 2000, n_nexp = 2000, mean_exp = 53, mean_sd_exp = 10, mean_nexp = 50,
                  mean_sd_nexp = 10, student_t = 0.377 / sqrt(2 / 2000))
  for (m in c("or", "g", "d")) expect_false(grepl("CI overlap", .r1_f(a, m), fixed = TRUE), info = m)
})

test_that("bH-05 (guard): E5 reads a value given back by a median route as that route", {
  # the five numbers of 20 / 20 (med_quarts -0.302, med_min_max 0.116 under g) and the g of med_min_max printed by the
  # review, 0.12 [-0.85, 1.09]: |0.12 - 0.116| = 0.004 within half a unit of its last decimal
  d <- data.frame(study_id = "c01_022", n_exp = 20, n_nexp = 20, min_exp = 5.6, q1_exp = 11.4, med_exp = 16.4,
                  q3_exp = 24.6, max_exp = 53, min_nexp = 9.4, q1_nexp = 15.5, med_nexp = 17.3, q3_nexp = 28.8,
                  max_nexp = 36.7, user_es_crude = 0.12, user_ci_lo_crude = -0.85, user_ci_up_crude = 1.09,
                  user_es_original_measure_crude = "g")
  expect_false(grepl("Direction disagreement", .r1_f(d, "g"), fixed = TRUE))
})

test_that("bH-06 (guard): the r note of the dispersion and of the range on the ends read without a represented value", {
  # changes 5.9 / 0 (SD 10) and a paired t of another outcome (40 / 0), r by default: d_rm 0.59 sqrt(0.4) = 0.3731 and
  # 4 sqrt(0.4) = 2.530; the d 0.37 [0.19, 0.56] entered is given back by mean_change_sd with its precision
  d <- data.frame(study_id = "c9", n_exp = 100, n_nexp = 100, mean_change_exp = 5.9, mean_change_sd_exp = 10,
                  mean_change_nexp = 0, mean_change_sd_nexp = 10, paired_t_exp = 40, paired_t_nexp = 0,
                  user_es_crude = 0.37, user_ci_lo_crude = 0.19, user_ci_up_crude = 0.56, user_es_original_measure_crude = "d")
  m <- grep("High dispersion|Large min-max difference", .r1_msgs(.r1_f(d, "d")), value = TRUE)
  expect_length(m, 2L)
  expect_true(all(grepl("r-sensitive", m, fixed = TRUE)))
})
