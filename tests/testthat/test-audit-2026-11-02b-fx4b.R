## Audit of 2026-11-02 (second round), Tier-2 flags, summary() and the guidance
## (corrector FX4b): B-02, B-05 (+ F-08), B-06, B-07, C-14, C-15, F-01 to F-07, F-09 to
## F-16, G-01, G-04, G-15, H-16, and the guidance of an unreadable formula option (Q3).
## Every block fails on d2d8d14 (audit/2026-11-02-audit/fix/FX4b/proof_pre.txt). The
## expected values are computed here from the formulas (Welch and pooled SEs, Woolf and
## Katz, the leading terms of the pre/post variances, Cooper eq. 12.26), not by the
## functions under test.

skip_on_cran()

.q4 <- function(expr) suppressMessages(suppressWarnings(expr))
.run4 <- function(dat, ..., fo = list()) {
  .q4(summary(.q4(convert_df(dat, verbose = FALSE, ...)), flag_options = fo))
}
.fl4 <- function(s) {
  cols <- grep("^flags", names(s), value = TRUE)
  apply(s[, cols, drop = FALSE], 1, function(z) paste(z[!is.na(z) & nzchar(z)], collapse = " || "))
}
.has4 <- function(s, pat) any(grepl(pat, .fl4(s), fixed = TRUE))

# the sources of the package actually loaded (the audited tree on a "pre" run), for the
# documentation blocks; NULL in an installed package
.fx4b_src <- function(file) {
  r <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  f <- file.path(r, "R", file)
  if (length(r) == 1L && nzchar(r) && file.exists(f)) readLines(f, warn = FALSE) else NULL
}

# ---------------------------------------------------------------------------------------
test_that("F-01: E10 divides out the Welch / pooled ratio on every route that builds a Welch md", {
  n1 <- 30; n2 <- 500; s1 <- 2.5; s2 <- 1; m1 <- 11; m2 <- 10
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))
  se_pool <- sp * sqrt(1 / n1 + 1 / n2)
  se_welch <- sqrt(s1^2 / n1 + s2^2 / n2)
  expect_gt(se_welch / se_pool, 2)              # past the threshold before the division
  q <- qt(.975, n1 + n2 - 2)
  base <- data.frame(study_id = "S1", n_exp = n1, n_nexp = n2, md = 1,
                     md_ci_lo = round(1 - q * se_pool, 3), md_ci_up = round(1 + q * se_pool, 3))
  plot_cols <- data.frame(plot_mean_exp = m1, plot_mean_nexp = m2,
                          plot_mean_sd_lo_exp = m1 - s1, plot_mean_sd_up_exp = m1 + s1,
                          plot_mean_sd_lo_nexp = m2 - s2, plot_mean_sd_up_nexp = m2 + s2)
  qz <- qnorm(.75)
  med_cols <- data.frame(med_exp = m1, med_nexp = m2, q1_exp = m1 - qz * s1, q3_exp = m1 + qz * s1,
                         q1_nexp = m2 - qz * s2, q3_nexp = m2 + qz * s2)
  anc <- data.frame(study_id = "S1", n_exp = n1, n_nexp = n2, cov_outcome_r = 0.5,
                    ancova_mean_exp = m1, ancova_mean_nexp = m2, ancova_mean_sd_exp = s1,
                    ancova_mean_sd_nexp = s2, ancova_md = 1, ancova_md_sd = round(sp, 4))
  s_plot <- .run4(cbind(base, plot_cols), measure = "md")
  s_med <- .run4(cbind(base, med_cols), measure = "md")
  s_anc <- .run4(anc, measure = "md")
  # the pair is compared: the two routes are the row's smallest and largest estimate
  expect_setequal(c(s_plot$min_info_crude, s_plot$max_info_crude), c("means_plot", "md_ci"))
  expect_false(.has4(s_plot, "Precision disagreement"))
  expect_false(.has4(s_med, "Precision disagreement"))
  expect_false(.has4(s_anc, "Precision disagreement"))
  # still reported when the pooled interval is four times too narrow for the plot's SDs
  bad <- base
  bad$md_ci_lo <- round(1 - q * se_pool / 4, 3); bad$md_ci_up <- round(1 + q * se_pool / 4, 3)
  expect_true(.has4(.run4(cbind(bad, plot_cols), measure = "md"), "Precision disagreement"))
})

test_that("F-02: F2's ceiling for a two-group pre/post SMD takes the leading term of its standardizer", {
  dat <- data.frame(study_id = "S1", n_exp = 30, n_nexp = 30, mean_pre_exp = 20, mean_pre_nexp = 20,
                    mean_pre_sd_exp = 4, mean_pre_sd_nexp = 4, mean_exp = 23, mean_nexp = 20,
                    mean_sd_exp = 16, mean_sd_nexp = 16)
  s <- .run4(dat, measure = "g", selection_auto = "paired")
  expect_identical(s$info_used_crude, "means_sd_pre_post")
  # pooled bonett: (v_chg / n_e + v_chg / n_n) / S_pre^2, v_chg at the default r = 0.8
  v_chg <- 4^2 + 16^2 - 2 * 0.8 * 4 * 16
  se_lead <- sqrt(v_chg / 16 * (1 / 30 + 1 / 30) + s$es_crude^2 / (2 * 60))
  expect_equal(s$se_crude, se_lead, tolerance = 0.03)
  # the endpoint ceiling 2.5 sqrt(1/n1 + 1/n2 + d^2/2N) is below this correct SE
  expect_gt(s$se_crude, 2.5 * sqrt(2 / 30 + s$es_crude^2 / 120))
  expect_false(.has4(s, "Implausibly large SE"))
})

test_that("F-03: F1's floor for a two-group pre/post SMD is scaled by sqrt(2 (1 - r))", {
  dat <- data.frame(study_id = "S1", n_exp = 30, n_nexp = 30, mean_pre_exp = 80, mean_pre_nexp = 80,
                    mean_pre_sd_exp = 12, mean_pre_sd_nexp = 12, mean_exp = 80.5, mean_nexp = 80,
                    mean_sd_exp = 12.3, mean_sd_nexp = 12.3, r_pre_post_exp = 0.98, r_pre_post_nexp = 0.98)
  s <- .run4(dat, measure = "g", selection_auto = "paired")
  expect_identical(s$info_used_crude, "means_sd_pre_post")
  lead <- (12^2 + 12.3^2 - 2 * 0.98 * 12 * 12.3) / 12^2
  expect_equal(s$se_crude, sqrt(lead * (2 / 30) + s$es_crude^2 / 120), tolerance = 0.03)
  expect_lt(s$se_crude, 0.5 / sqrt(60))                     # below the unscaled floor
  expect_false(.has4(s, "Implausibly small SE"))
})

test_that("F-04: under measure = 'hr' an entry typed 'loghr' is labelled 'hr', as 'logor' is 'or'", {
  dat <- data.frame(study_id = "a", user_es_crude = log(0.8), user_ci_lo_crude = log(0.65),
                    user_ci_up_crude = log(0.98), user_es_original_measure_crude = "loghr")
  s <- .run4(dat, measure = "hr")
  expect_equal(s$es_crude, 0.8, tolerance = 1e-10)
  expect_identical(s$measure_crude, "hr")
  dat$user_es_original_measure_crude <- "logor"
  expect_identical(.run4(dat, measure = "or")$measure_crude, "or")
})

test_that("F-05: the measure column follows the final route under minimum / maximum and per route", {
  dat <- data.frame(study_id = "a", n_exp = 40, n_nexp = 40, mean_exp = 12, mean_nexp = 10,
                    mean_sd_exp = 4, mean_sd_nexp = 4, user_es_crude = 2.5, user_ci_lo_crude = 1.1,
                    user_ci_up_crude = 5.7, user_es_original_measure_crude = "or")
  # d of the OR (Cox) is log(2.5) sqrt(3) / pi = 0.505 > 0.5, the d of the means
  expect_gt(log(2.5) * sqrt(3) / pi, 0.5)
  s_max <- .run4(dat, measure = "d", es_selected = "maximum")
  s_min <- .run4(dat, measure = "d", es_selected = "minimum")
  expect_identical(s_max$info_used_crude, "user_input_crude")
  expect_identical(s_max$measure_crude, "or")
  expect_identical(s_min$info_used_crude, "means_sd")
  expect_identical(s_min$measure_crude, "d")
  # one row per route: each row carries its own route's label
  v <- .run4(dat, measure = "d", main_es = FALSE)
  expect_identical(v$measure[v$info_used == "means_sd"], "d")
  expect_identical(v$measure[v$info_used == "user_input_crude"], "or")
})

test_that("F-06: in the long layout a duplicate study_id cites the input row, as the other messages do", {
  dat <- data.frame(study_id = c("A", "B", "B"), n_exp = 40, n_nexp = 40, mean_exp = c(12, 11, 13),
                    mean_nexp = 10, mean_sd_exp = 4, mean_sd_nexp = 4,
                    ancova_mean_exp = c(12, 11, 13), ancova_mean_nexp = 10, ancova_mean_sd_exp = 3,
                    ancova_mean_sd_nexp = 3, cov_outcome_r = 0.5, n_cov_ancova = 1)
  l <- .run4(dat, measure = "g", format_adjusted = "long")
  expect_identical(nrow(l), 6L)
  for (i in which(l$row_id %in% c(2, 3))) {
    other <- setdiff(c(2, 3), l$row_id[i])
    expect_true(grepl(sprintf("B (row %d)", other), l$flags[i], fixed = TRUE), info = as.character(i))
  }
  # the wide layout, where a position is the input row, is unchanged
  w <- .run4(dat, measure = "g")
  expect_true(grepl("B (row 3)", w$flags_crude[2], fixed = TRUE))
})

test_that("F-07: a user alpha, ICC or omega refused by the analysis scale gets the reason and the way out", {
  for (m in c("alpha", "icc", "omega")) {
    d <- data.frame(study_id = "a", user_es_crude = 0.85, user_se_crude = 0.02,
                    user_es_original_measure_crude = m)
    s <- .run4(d, measure = m)
    expect_true(is.na(s$es_crude), info = m)
    g <- s$es_guidance_crude
    expect_false(grepl("cannot be converted", g, fixed = TRUE), info = m)
    expect_true(grepl(paste0(m, "_to_es = 'raw'"), g, fixed = TRUE), info = m)
    expect_true(grepl(switch(m, alpha = "'cronbach_alpha'", icc = "'icc'", omega = "'omega'"), g,
                      fixed = TRUE), info = m)
  }
  # the route accepts it on the raw scale, which is what the guidance offers
  d <- data.frame(study_id = "a", user_es_crude = 0.85, user_se_crude = 0.02,
                  user_es_original_measure_crude = "alpha")
  expect_equal(.run4(d, measure = "alpha", alpha_to_es = "raw")$es_crude, 0.85)
})

test_that("B-05 / F-08: guidance names what a conversion between binary families needs", {
  g_of <- function(dat, ...) .run4(dat, ...)$es_guidance_crude
  # RR + SE under 'or' (rr_to_or = 'metaumbrella'): the margins
  g <- g_of(data.frame(rr = 2, logrr_se = 0.3), measure = "or")
  expect_true(grepl("Risk ratio + standard error [complete input]: only add 'n_cases' + 'n_controls'",
                    g, fixed = TRUE))
  # following it: the RR and Katz SE of 40/60 against 20/80 (60 cases, 140 controls). Re-pinned
  # 2026-11-15: an RR of 2 with an SE of 0.3 is given back by tables of these margins whose odds
  # ratios disagree, so it now gives no OR (R/internal_or_rr_fit.R)
  expect_false(is.na(.run4(data.frame(rr = 2, logrr_se = sqrt(1 / 40 - 1 / 100 + 1 / 20 - 1 / 100),
                                      n_cases = 60, n_controls = 140),
                           measure = "or")$es_crude))
  # RD + SE under 'or' and 'rr': baseline_risk
  for (m in c("or", "rr")) {
    g <- g_of(data.frame(rd = 0.1, rd_se = 0.03), measure = m)
    expect_true(grepl("Risk difference + standard error [complete input]: only add 'baseline_risk'",
                      g, fixed = TRUE), info = m)
    expect_false(is.na(.run4(data.frame(rd = 0.1, rd_se = 0.03, baseline_risk = 0.3),
                             measure = m)$es_crude), info = m)
  }
  # OR + SE under 'rr' with or_to_rr = 'grant': baseline_risk, not the margins
  g <- g_of(data.frame(or = 2, logor_se = 0.3), measure = "rr", or_to_rr = "grant")
  expect_true(grepl("Odds ratio + standard error [complete input]: only add 'baseline_risk'", g,
                    fixed = TRUE))
  expect_false(is.na(.run4(data.frame(or = 2, logor_se = 0.3, baseline_risk = 0.2), measure = "rr",
                           or_to_rr = "grant")$es_crude))
  # the logistic-regression route under 'nnt' asks for baseline_risk
  g <- g_of(data.frame(or = 2, logreg_t = 2.1), measure = "nnt")
  expect_true(grepl("Logistic regression t-value [complete input]: only add 'baseline_risk'", g,
                    fixed = TRUE))
  expect_false(is.na(.run4(data.frame(or = 2, logreg_t = 2.1, baseline_risk = 0.3),
                           measure = "nnt")$es_crude))
})

test_that("C-14: guidance under cor_to_smd = 'mathur' names unit_increase_iv and sd_iv", {
  g1 <- .run4(data.frame(pearson_r = 0.3, n_sample = 100, sd_iv = 2), measure = "d",
              cor_to_smd = "mathur")$es_guidance_crude
  expect_true(grepl("'unit_increase_iv'", g1, fixed = TRUE))
  g2 <- .run4(data.frame(pearson_r = 0.3, n_sample = 100, unit_increase_iv = 1), measure = "d",
              cor_to_smd = "mathur")$es_guidance_crude
  expect_true(grepl("'sd_iv'", g2, fixed = TRUE))
  # in SDs of the predictor sd_iv cancels and is not asked for
  g3 <- .run4(data.frame(pearson_r = 0.3, n_sample = 100), measure = "d", cor_to_smd = "mathur",
              unit_type = "sd")$es_guidance_crude
  expect_true(grepl("'unit_increase_iv'", g3, fixed = TRUE))
  expect_false(grepl("sd_iv", g3, fixed = TRUE))
  # following the guidance gives the d
  expect_false(is.na(.run4(data.frame(pearson_r = 0.3, n_sample = 100, sd_iv = 2, unit_increase_iv = 1),
                           measure = "d", cor_to_smd = "mathur")$es_crude))
})

test_that("G-15: guidance under alpha_se_source = 'reported' and icc_agreement_se = 'drop'", {
  s <- .run4(data.frame(study_id = "al", cronbach_alpha = 0.85, n_sample = 200, n_items = 10),
             measure = "alpha", alpha_se_source = "reported")
  expect_true(is.na(s$es_crude))
  expect_true(grepl("'cronbach_alpha_se'", s$es_guidance_crude, fixed = TRUE))
  s <- .run4(data.frame(study_id = "ic", icc = 0.8, n_sample = 50, n_measurements = 2),
             measure = "icc", icc_agreement_se = "drop")
  expect_true(is.na(s$es_crude))
  expect_true(grepl("'icc_se'", s$es_guidance_crude, fixed = TRUE))
})

test_that("G-01: guidance lists the routes the hierarchies run under or, r and z", {
  # an ANCOVA row without its SDs: an adjusted OR, r and z once they are added
  anc <- data.frame(study_id = "a", n_exp = 20, n_nexp = 22, ancova_mean_exp = 12,
                    ancova_mean_nexp = 10, cov_outcome_r = 0.5, n_cov_ancova = 1)
  for (m in c("or", "r", "z")) {
    g <- .run4(anc, measure = m)$es_guidance_adjusted
    expect_true(grepl("ANCOVA adjusted means", g, fixed = TRUE), info = m)
    anc_sd <- cbind(anc, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3)
    expect_false(is.na(.run4(anc_sd, measure = m)$es_adjusted), info = m)
  }
  # a row of mean changes without their SDs, under 'or'
  chg <- data.frame(study_id = "c", n_exp = 20, n_nexp = 22, mean_change_exp = 2,
                    mean_change_nexp = 0.5, r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  expect_true(grepl("Mean change + SDs of two groups", .run4(chg, measure = "or")$es_guidance_crude,
                    fixed = TRUE))
})

test_that("G-04: the standardized regression coefficient does not ask for sd_dv", {
  s <- .run4(data.frame(study_id = "b", beta_std = 0.3), measure = "d")
  expect_false(grepl("sd_dv", s$es_guidance_crude, fixed = TRUE))
  expect_true(grepl("Standardized regression coefficient", s$es_guidance_crude, fixed = TRUE))
})

test_that("Q3: guidance of a row whose formula-option cell cannot be read", {
  dat <- data.frame(study_id = c("a", "b"), pearson_r = c(0.3, 0.3), n_sample = 100,
                    cor_to_smd = c("Cooperr", NA))
  s <- .run4(dat, measure = "d")
  expect_true(is.na(s$es_crude[1]))
  expect_true(grepl("'cor_to_smd' = 'Cooperr' cannot be read", s$es_guidance_crude[1], fixed = TRUE))
  expect_false(is.na(s$es_crude[2]))
})

test_that("C-02 / C-03: guidance names a user label that names no measure", {
  d <- data.frame(study_id = "a", user_es_crude = 0.4, user_se_crude = 0.1,
                  user_es_original_measure_crude = "smd", n_exp = 30, n_nexp = 30)
  g <- .run4(d, measure = "d")$es_guidance_crude
  expect_true(grepl("type 'd' or 'g'", g, fixed = TRUE))
  expect_false(grepl("cannot be converted", g, fixed = TRUE))
})

test_that("F-09: n_covariates is routed to the crude scope, mean_sd_pooled to both", {
  s <- .run4(data.frame(n_sample = c(120, 80), linreg_t = c(2.4, 1.9), n_covariates = c(-2, 3)),
             measure = "rp")
  expect_true(grepl("'n_covariates'", s$flags_crude[1], fixed = TRUE))
  expect_false(grepl("n_covariates", s$flags_adjusted[1], fixed = TRUE))
  d <- data.frame(n_exp = 40, n_nexp = 40, ancova_mean_exp = 12, ancova_mean_nexp = 10,
                  mean_sd_pooled = -4, cov_outcome_r = 0.5, n_cov_ancova = 1)
  s <- .run4(d, measure = "d")
  expect_true(grepl("'mean_sd_pooled'", s$flags_adjusted[1], fixed = TRUE))
})

test_that("F-10: D2 normalises a proportion's SE by the SE its estimate implies", {
  p <- c(0.009, 0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.25, 0.28, 0.30, 0.33, 0.36, 0.40)
  n <- c(316, 450, 200, 380, 250, 300, 500, 160, 420, 260, 350, 240, 180, 400, 220)
  dat <- data.frame(study_id = paste0("s", 1:15), n_sample = n, n_cases = round(p * n))
  # on the logit scale se sqrt(n) is 1 / sqrt(p (1 - p)): 4 times larger at 1% than at 20%
  ph <- dat$n_cases / n
  expect_gt(max(1 / sqrt(ph * (1 - ph))) / median(1 / sqrt(ph * (1 - ph))), 3)
  for (sc in c("logit", "raw")) {
    s <- .run4(dat, measure = "prop", prop_to_es = sc)
    expect_false(.has4(s, "SE outlier"), info = sc)
  }
  # an SE ten times too small is still found
  bad <- rbind(cbind(dat, user_es_crude = NA, user_se_crude = NA, user_es_original_measure_crude = NA),
               data.frame(study_id = "x", n_sample = 400, n_cases = NA, user_es_crude = 0.2,
                          user_se_crude = sqrt(0.2 * 0.8 / 400) / 10,
                          user_es_original_measure_crude = "prop"))
  s <- .run4(bad, measure = "prop", prop_to_es = "raw")
  expect_true(grepl("SE outlier", s$flags_crude[16], fixed = TRUE))
})

test_that("F-11: no group-size imbalance flag on a within-group SMD", {
  dat <- data.frame(n_exp = 240, n_nexp = 20, mean_pre_exp = 20, mean_pre_sd_exp = 5,
                    mean_exp = 23, mean_sd_exp = 5.4)
  expect_false(.has4(.run4(dat, measure = "dw"), "group size imbalance"))
  expect_false(.has4(.run4(dat, measure = "gw"), "group size imbalance"))
  two <- data.frame(n_exp = 480, n_nexp = 20, mean_exp = 23, mean_nexp = 20, mean_sd_exp = 5,
                    mean_sd_nexp = 5)
  expect_true(.has4(.run4(two, measure = "d"), "group size imbalance"))
})

test_that("F-12: in the long layout an input message is printed on the row of its scope", {
  dat <- data.frame(study_id = "A", n_exp = 40, n_nexp = 40, mean_exp = 12, mean_nexp = 10,
                    mean_sd_exp = 4, mean_sd_nexp = 4, mean_pre_sd_exp = 4, mean_pre_sd_nexp = 4,
                    ancova_mean_exp = 12, ancova_mean_nexp = 10, ancova_mean_sd_exp = 3,
                    ancova_mean_sd_nexp = 3, cov_outcome_r = 0.5, n_cov_ancova = 1)
  # the SDs 4 / 4 tied on both arms are a V30 [INFO] since QI = A (audit 2026-11-07b, kM-11,
  # re-pinned: "Baseline SD copied" was the [UNUSUAL]); the block is about the scope
  w <- .run4(dat, measure = "g")
  expect_true(grepl("Baseline SD repeated", w$flags_crude, fixed = TRUE))
  expect_false(grepl("Baseline SD repeated", w$flags_adjusted, fixed = TRUE))
  l <- .run4(dat, measure = "g", format_adjusted = "long")
  expect_true(grepl("Baseline SD repeated", l$flags[!l$adjusted_input], fixed = TRUE))
  expect_false(grepl("Baseline SD repeated", l$flags[l$adjusted_input], fixed = TRUE))
  # a comparison without an adjusted row keeps its adjusted-scope message on its crude row
  # (the crude means come with their SEs: with the unadjusted SDs of the two groups the adjusted
  # means give an effect size since 2026-12-29, and the message is then on the adjusted row)
  d2 <- dat; d2$ancova_mean_sd_exp <- -3; d2$ancova_mean_sd_nexp <- NA
  d3 <- d2; d3$mean_sd_exp <- d3$mean_sd_nexp <- NA; d3$mean_se_exp <- d3$mean_se_nexp <- 4 / sqrt(40)
  l2 <- .run4(d3, measure = "g", format_adjusted = "long")
  expect_identical(nrow(l2), 1L)
  expect_true(grepl("'ancova_mean_sd_exp'", l2$flags, fixed = TRUE))
  l3 <- .run4(d2, measure = "g", format_adjusted = "long")
  expect_identical(as.character(l3$info_used[l3$adjusted_input]), "ancova_means_sd_crude")
  expect_true(grepl("'ancova_mean_sd_exp'", l3$flags[l3$adjusted_input], fixed = TRUE))
  expect_false(grepl("'ancova_mean_sd_exp'", l3$flags[!l3$adjusted_input], fixed = TRUE))
})

test_that("F-13: the help page lists the pairs of methods whose standard errors are not compared", {
  src <- .fx4b_src("functions_summary.R")
  skip_if(is.null(src))
  txt <- paste(src, collapse = " ")
  par <- regmatches(txt, regexpr("#### Standard errors of two methods.*?#### Within-group effects", txt))
  expect_length(par, 1L)
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the sentence on
  # the Welch and pooled-SD standard errors was cut, the message gives that reason
  for (w in c("binary data", "fixed baseline risk", "grant", "no event", "sizes of the two",
              "cov_outcome_r")) {
    expect_true(grepl(w, par, fixed = TRUE), info = w)
  }
})

test_that("F-14: E10 divides the adjusted SE by sqrt(1 - R^2) before comparing it with a crude one", {
  for (R in c(0.9, 0.95)) {
    dat <- data.frame(n_exp = 50, n_nexp = 50, mean_exp = 12, mean_nexp = 10, mean_sd_exp = 4,
                      mean_sd_nexp = 4, ancova_mean_exp = 12, ancova_mean_nexp = 10,
                      ancova_mean_sd_exp = 4 * sqrt(1 - R^2), ancova_mean_sd_nexp = 4 * sqrt(1 - R^2),
                      cov_outcome_r = R, n_cov_ancova = 1)
    s <- .run4(dat, measure = "g", split_adjusted = FALSE)
    expect_gt(as.numeric(s$max_es_se) / as.numeric(s$min_es_se), 2)    # the raw ratio
    expect_false(.has4(s, "Precision disagreement"), info = as.character(R))
  }
})

test_that("F-15: in the long layout the estimation scope is not printed as a group", {
  dat <- data.frame(study_id = c("A", "B", "B"), n_exp = 40, n_nexp = 40, mean_exp = c(12, 11, 13),
                    mean_nexp = 10, mean_sd_exp = 4, mean_sd_nexp = 4,
                    ancova_mean_exp = c(12, 11, 13), ancova_mean_nexp = 10, ancova_mean_sd_exp = 3,
                    ancova_mean_sd_nexp = 3, cov_outcome_r = 0.5, n_cov_ancova = 1)
  l <- .run4(dat, measure = "g", format_adjusted = "long")
  expect_true(any(grepl("Duplicate study_id", l$flags, fixed = TRUE)))
  expect_false(any(grepl("within group 'crude'", l$flags, fixed = TRUE)))
  expect_false(any(grepl("within group 'adjusted'", l$flags, fixed = TRUE)))
  # with a flag_group the user's group is named, not the scope
  dat$outcome <- c("o1", "o1", "o2")
  dat$study_id <- c("A", "A", "B")
  l <- .run4(dat, measure = "g", format_adjusted = "long", flag_options = list(flag_group = "outcome"))
  expect_true(any(grepl("within group 'o1'", l$flags, fixed = TRUE)))
  expect_false(any(grepl("crude'", l$flags, fixed = TRUE)))
})

test_that("F-16: E12's unusual correlation is printed with the decimals the row allows", {
  dat <- data.frame(n_exp = 100, mean_pre_exp = 50, mean_pre_sd_exp = 10.0, mean_exp = 53,
                    mean_sd_exp = 10.2, mean_change_exp = 3, mean_change_sd_exp = 0.9)
  r <- (10^2 + 10.2^2 - 0.9^2) / (2 * 10 * 10.2)
  expect_equal(round(r, 3), 0.996)
  s <- .run4(dat, measure = "dw")
  expect_true(grepl("[UNUSUAL] Pre-post correlation of 0.996 ", s$flags_crude, fixed = TRUE))
  expect_false(grepl("correlation of 1.00 ", s$flags_crude, fixed = TRUE))
})

test_that("H-16: the help page does not say es_summary holds the method", {
  src <- .fx4b_src("functions_summary.R")
  skip_if(is.null(src))
  txt <- paste(src, collapse = " ")
  expect_false(grepl("its interval and the method it came from", txt, fixed = TRUE))
  # and the string indeed holds the estimate and its interval only
  s <- .run4(data.frame(n_exp = 20, n_nexp = 20, mean_exp = 1.123456, mean_nexp = 0,
                        mean_sd_exp = 1.3, mean_sd_nexp = 1.1, student_t = 2.5), measure = "d")
  expect_false(grepl("means_sd", s$es_summary_crude, fixed = TRUE))
})

test_that("B-02: B5 reads the side of the NNT bound before the route's reversal", {
  a <- 60; b <- 40; c_ <- 10; d_ <- 90
  OR <- a * d_ / (b * c_); se <- sqrt(1 / a + 1 / b + 1 / c_ + 1 / d_)
  br <- c_ / (c_ + d_)                                 # 0.10
  nnt <- 1 / (br - a / (a + b))                        # -2: an NNH, valid (>= 1 / (1 - BR))
  expect_equal(nnt, -2)
  dat <- data.frame(or = c(OR, OR, NA, NA), logor_se = c(se, se, NA, NA),
                    n_cases_exp = c(NA, NA, a, a), n_controls_exp = c(NA, NA, b, b),
                    n_cases_nexp = c(NA, NA, c_, c_), n_controls_nexp = c(NA, NA, d_, d_),
                    baseline_risk = br, reverse_or = c(FALSE, TRUE, NA, NA),
                    reverse_2x2 = c(NA, NA, FALSE, TRUE))
  s <- .run4(dat, measure = "nnt")
  expect_equal(s$es_crude, c(-2, 2, -2, 2), tolerance = 1e-8)
  expect_false(any(grepl("Minimum possible NNT", s$flags_crude, fixed = TRUE)))
  # an impossible RD (0.5 above a baseline risk of 0.1) is caught with or without reversal
  s2 <- .run4(data.frame(rd = c(0.5, 0.5), rd_se = 0.05, baseline_risk = 0.1,
                         reverse_rd = c(FALSE, TRUE)), measure = "nnt")
  expect_true(all(grepl("Minimum possible NNT = 10", s2$flags_crude, fixed = TRUE)))
  # person-time: 60 / 100 against 20 / 100 person-years, an NNH of 2.5, reversed
  s3 <- .run4(data.frame(n_cases_exp = 60, n_cases_nexp = 20, time_exp = 100, time_nexp = 100,
                         reverse_irr = c(FALSE, TRUE)), measure = "nnt")
  expect_false(any(grepl("Minimum possible person-time NNT", s3$flags_crude, fixed = TRUE)))
})

test_that("B-06: D2 rebuilds the table of a reversed OR from the OR as entered", {
  mk <- function(a, n1, c_, n2) {
    b <- n1 - a; d <- n2 - c_; or <- a * d / (b * c_); se <- sqrt(1 / a + 1 / b + 1 / c_ + 1 / d)
    data.frame(or = round(or, 2), or_ci_lo = round(exp(log(or) - 1.96 * se), 2),
               or_ci_up = round(exp(log(or) + 1.96 * se), 2), n_exp = n1, n_nexp = n2,
               n_cases = a + c_)
  }
  dat <- rbind(mk(4, 100, 50, 100), mk(6, 150, 70, 160), mk(3, 80, 40, 90),
               mk(7, 200, 100, 210), mk(5, 120, 55, 110), mk(6, 170, 85, 180),
               mk(62, 80, 40, 500))
  dat$reverse_or <- c(rep(FALSE, 6), TRUE)
  dat$study_id <- paste0("s", 1:7)
  s <- .run4(dat, measure = "or")
  # the reported SE is the Woolf SE of the study's table
  woolf <- sqrt(1 / 62 + 1 / 18 + 1 / 40 + 1 / 460)
  expect_equal(s$se_crude[7], woolf, tolerance = 0.03)
  expect_false(grepl("SE outlier", s$flags_crude[7], fixed = TRUE))
})

test_that("B-07: E10 does not compare an OR / RR converted at a fixed baseline risk with the table", {
  a <- 50; b <- 50; c_ <- 95; d_ <- 5
  row <- data.frame(n_cases_exp = a, n_controls_exp = b, n_cases_nexp = c_, n_controls_nexp = d_,
                    or = a * d_ / (b * c_), logor_se = sqrt(1 / a + 1 / b + 1 / c_ + 1 / d_),
                    rr = (a / 100) / (c_ / 100), logrr_se = sqrt(1 / a - 1 / 100 + 1 / c_ - 1 / 100),
                    baseline_risk = 0.95)
  # Zhang & Yu at p0 fixed: SE(log RR) = (1 - p1) SE(log OR), 2.4 times the Katz SE
  expect_gt((1 - 0.5) * row$logor_se / row$logrr_se, 2)
  s1 <- .run4(row[, c(1:6, 9)], measure = "rr", or_to_rr = "grant")
  s2 <- .run4(row[, c(1:4, 7:9)], measure = "or", rr_to_or = "grant")
  expect_false(.has4(s1, "Precision disagreement"))
  expect_false(.has4(s2, "Precision disagreement"))
  # 'transpose' is not such a conversion: its estimate is 10 times off here, and it stays read
  s3 <- .run4(row[, c(1:4, 7:8)], measure = "or", rr_to_or = "transpose")
  expect_true(.has4(s3, "Precision disagreement"))
})

test_that("C-15 / C-10: z is Fisher's z on every row, and no pool is reported as mixing transforms", {
  # two pools, each of one transform before C-10 (user d + means_sd, user r + pearson_r)
  B <- data.frame(study_id = c("B1", "B2", "B3", "B4"), outcome = c("o1", "o1", "o2", "o2"),
                  user_es_original_measure_crude = c("d", NA, "r", NA),
                  user_es_crude = c(0.5, NA, 0.3, NA), user_se_crude = c(0.2, NA, 0.09, NA),
                  mean_exp = c(NA, 10, NA, NA), mean_nexp = c(NA, 8, NA, NA),
                  mean_sd_exp = c(NA, 4, NA, NA), mean_sd_nexp = c(NA, 4, NA, NA),
                  pearson_r = c(NA, NA, NA, 0.25),
                  n_exp = c(50, 40, NA, NA), n_nexp = c(50, 40, NA, NA), n_sample = c(100, 80, 100, 120))
  res <- .q4(convert_df(B, measure = "z", verbose = FALSE))
  s <- .q4(summary(res, flag_options = list(flag_group = "outcome")))
  expect_false(any(grepl("Mixed z transforms", s$flags_crude, fixed = TRUE)))
  # every route of the object is classified as Fisher's z
  expect_true(all(attr(res, "z_transform") == "fisher"))
})
