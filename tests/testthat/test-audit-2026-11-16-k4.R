# Broad audit of 59f8bb0 (audit/2026-11-16-audit-large), corrections of K4: Tier 2, summary() and
# the guidance. Every block fails on tree_59f8bb0 (fix/K4/proof_pre.txt) except the guard pins
# said so in their name.
skip_on_cran()

.k4_q <- function(e) suppressWarnings(suppressMessages(e))
.k4_s <- function(d, m, ...) .k4_q(summary(.k4_q(convert_df(d, measure = m, verbose = FALSE, ...))))
.k4_generic <- function(g) is.na(g) || !nzchar(g) || startsWith(g, "No partial input data found")

test_that("hX-06: a row with the complete input of a route and no estimate is told why", {
  # a within-group g of a group of 2 (no J at one degree of freedom), under gw and dw
  for (m in c("gw", "dw")) {
    g <- .k4_s(data.frame(study_id = "a", paired_g_exp = .66, n_exp = 2, paired_d_type = "change_score"), m)$es_guidance_crude
    expect_false(.k4_generic(g), info = m)
    expect_match(g, "[complete input]", fixed = TRUE)
    expect_match(g, "Hedges' correction J(n - 1) does not exist", fixed = TRUE)
  }
  # an SD of the differences or an SDC at n_sample = 1 under sem (no degree of freedom)
  for (d in list(data.frame(study_id = "a", sd_diff = 4, n_sample = 1),
                 data.frame(study_id = "a", sdc = 8, sdc_level = 95, n_sample = 1))) {
    g <- .k4_s(d, "sem")$es_guidance_crude
    expect_false(.k4_generic(g))
    expect_match(g, "'n_sample' = 1 leaves no degree of freedom", fixed = TRUE)
  }
  # a proportion that a group of 2 cannot give, under r
  g <- .k4_s(data.frame(study_id = "a", prop_cases_exp = .4, prop_cases_nexp = .25, n_exp = 40, n_nexp = 2), "r")$es_guidance_crude
  expect_false(.k4_generic(g))
  expect_match(g, "Proportion not achievable", fixed = TRUE)
})

test_that("hC-10: an adjusted d with one residual degree of freedom under g says why", {
  d <- data.frame(study_id = "a", cohen_d_adj = 0.5, n_exp = 4, n_nexp = 3, n_cov_ancova = 4, cov_outcome_r = 0.5)
  s <- .k4_s(d, "g")
  expect_true(is.na(s$es_adjusted))
  expect_false(.k4_generic(s$es_guidance_adjusted))
  expect_match(s$es_guidance_adjusted, "one degree of freedom", fixed = TRUE)
})

test_that("hE-11: under gw a group of 2 is told that g does not exist, not asked for columns", {
  rows <- list(
    data.frame(study_id = "a", n_exp = 2, mean_pre_exp = 10, mean_exp = 12, mean_pre_sd_exp = 2, mean_sd_exp = 2.2,
               r_pre_post_exp = 0.6),
    data.frame(study_id = "a", n_exp = 2, mean_change_exp = 2, mean_change_sd_exp = 1.5),
    data.frame(study_id = "a", n_exp = 2, paired_t_exp = 3))
  for (d in rows) {
    g <- .k4_s(d, "gw")$es_guidance_crude
    expect_match(g, "degree", fixed = TRUE)
    expect_false(grepl("add '", g, fixed = TRUE), info = g)
    # the same row gives a dw (the cause is the J of a g, not the input)
    expect_true(is.finite(.k4_s(d, "dw")$es_crude))
  }
})

test_that("hF-07: a 2x2 table with an empty cell under z says why, and asks for no column", {
  for (d in list(data.frame(study_id = "a", n_cases_exp = 0, n_controls_exp = 20, n_cases_nexp = 10, n_controls_nexp = 10),
                 data.frame(study_id = "a", n_cases_exp = 0, n_exp = 20, n_cases_nexp = 10, n_nexp = 20))) {
    g <- .k4_s(d, "z")$es_guidance_crude
    expect_false(.k4_generic(g))
    expect_match(g, "empty cell", fixed = TRUE)
    expect_false(grepl("n_controls_exp' +", g, fixed = TRUE))
  }
})

test_that("hG-08: under sem a count of 1 under sem_df = 'nk' is said in the guidance", {
  d <- data.frame(study_id = c("a", "b"), sem = c(2.1, 2.0), n_sample = c(50, 100), n_measurements = c(1, 2))
  g <- .k4_s(d, "sem", sem_df = "nk")$es_guidance_crude[1]
  expect_false(.k4_generic(g))
  expect_match(g, "'n_measurements' = 1", fixed = TRUE)
})

test_that("hB-01: an adjusted d or g without residual degrees of freedom is not offered the study's SE", {
  for (tp in c("d", "g")) {
    d <- data.frame(study_id = "a", user_es_adj = 0.5, user_es_original_measure_adj = tp, n_exp = 10, n_nexp = 10,
                    n_cov_ancova = 18, cov_outcome_r = 0.4)
    g <- .k4_s(d, tp)$es_guidance_adjusted
    expect_false(grepl("user_se_adj", g, fixed = TRUE), info = g)
    expect_match(g, "Check 'n_cov_ancova' and the group sizes", fixed = TRUE)
    # the advice it gave does nothing: the same row with the SE has no estimate either
    d$user_se_adj <- 0.2
    expect_true(is.na(.k4_s(d, tp)$es_adjusted))
  }
})

test_that("hB-02: a user value given by its two bounds is read on the record", {
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "md", user_ci_lo_crude = 0.432,
                  user_ci_up_crude = 3.568, n_sample = 85)
  g <- .k4_s(d, "d")$es_guidance_crude
  # beside n_sample one group gives the other (lot 1 of 2.0.2, aG-03; re-pinned from "add n_exp + n_nexp")
  expect_match(g, "add 'n_exp'", fixed = TRUE)
  expect_false(grepl("'n_exp' + 'n_nexp'", g, fixed = TRUE))
})

test_that("hB-04: under correct_inputs = FALSE the guidance says the reason of the record", {
  # a z of 20, whose correlation is 1 in double precision (reason cor_edge)
  for (d in list(data.frame(study_id = "a", user_es_crude = 20, user_es_original_measure_crude = "z", n_exp = 40, n_nexp = 45),
                 data.frame(study_id = "a", user_es_crude = 20, user_se_crude = 0.1, user_es_original_measure_crude = "z",
                            n_sample = 50))) {
    for (m in c("or", "r")) {
      g <- .k4_s(d, m, correct_inputs = FALSE)$es_guidance_crude
      expect_match(g, "perfect correlation", fixed = TRUE)
      expect_false(grepl("only add", g, fixed = TRUE))
    }
  }
  # a d under dw with a zero-width interval (reason within_measure): the SE is asked
  d <- data.frame(study_id = "a", user_es_crude = 0.5, user_ci_lo_crude = 0.5, user_ci_up_crude = 0.5,
                  user_es_original_measure_crude = "d", n_exp = 30)
  g <- .k4_s(d, "dw", correct_inputs = FALSE)$es_guidance_crude
  expect_false(.k4_generic(g))
  expect_match(g, "'user_se_crude'", fixed = TRUE)
  d$user_se_crude <- 0.15
  expect_equal(.k4_s(d, "dw", correct_inputs = FALSE)$es_crude, 0.5)
})

test_that("hB-03 (I-6): the reasons of a lost binary conversion have their guidance, 'other' never the generic text", {
  g1 <- .k4_s(data.frame(study_id = "a", user_es_crude = 0, user_ci_lo_crude = -0.08, user_ci_up_crude = 0.08,
                         user_es_original_measure_crude = "rd"), "nnt")$es_guidance_crude
  expect_match(g1, "number needed to treat is infinite", fixed = TRUE)
  g2 <- .k4_s(data.frame(study_id = "a", user_es_crude = 0.4, user_se_crude = 0.05,
                         user_es_original_measure_crude = "rd", baseline_risk = 0.3), "or")$es_guidance_crude
  expect_match(g2, "risk of the event in the exposed group outside 0 to 1", fixed = TRUE)
  expect_match(g2, "'baseline_risk' = 0.3", fixed = TRUE)
  g3 <- .k4_s(data.frame(study_id = "a", user_es_crude = 30, user_se_crude = 0.3, user_es_original_measure_crude = "or",
                         n_exp = 20, n_nexp = 20), "rr", or_to_rr = "dipietrantonj")$es_guidance_crude
  expect_match(g3, "no real solution", fixed = TRUE)
  expect_match(g3, "'or_to_rr'", fixed = TRUE)
  # a baseline risk of 0 stays 'other' (Q-K2-2, open): its guidance is not the generic text
  r4 <- .k4_q(convert_df(data.frame(study_id = "a", user_es_crude = 2, user_se_crude = 0.3,
                                    user_es_original_measure_crude = "or", baseline_risk = 0), measure = "nnt",
                         verbose = FALSE))
  expect_true("other" %in% attr(r4, "user_no_se")$reason)
  g4 <- .k4_q(summary(r4))$es_guidance_crude
  expect_false(.k4_generic(g4))
  expect_match(g4, "is read but gives no", fixed = TRUE)
})

test_that("hB-10 (I-6): an adjusted md with its SE and no cov_outcome_r is told what the SE gives", {
  d <- data.frame(study_id = "a", user_es_adj = 2, user_se_adj = 0.8, user_es_original_measure_adj = "md",
                  n_exp = 30, n_nexp = 30, n_cov_ancova = 1)
  g <- .k4_s(d, "d")$es_guidance_adjusted
  expect_match(g, "add 'cov_outcome_r'", fixed = TRUE)
  expect_false(grepl("neither a usable standard error", g, fixed = TRUE))
  expect_false(grepl("cohen_d_adj", g, fixed = TRUE))
  # following it gives the estimate of ancova_md + ancova_md_se: 2 / (0.8 / sqrt(2/30) / sqrt(1 - 0.36))
  d$cov_outcome_r <- 0.6
  expect_equal(.k4_s(d, "d")$es_adjusted, 2 / (0.8 / sqrt(2 / 30) / sqrt(1 - 0.36)), tolerance = 1e-6)
})

test_that("hE-08: quantiles set to missing for being out of order are said so, not asked again", {
  d <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, q1_exp = 11, med_exp = 10, q3_exp = 12,
                  q1_nexp = 6, med_nexp = 8, q3_nexp = 10)
  g <- .k4_s(d, "g")$es_guidance_crude
  expect_match(g, "set to missing by the input checks", fixed = TRUE)
  expect_false(grepl("add 'q1_exp'", g, fixed = TRUE))
  d$q1_nexp <- 9
  expect_match(.k4_s(d, "g")$es_guidance_crude, "exposed and the non-exposed groups were set to missing", fixed = TRUE)
})

test_that("hE-09 (I-4): the SD of a group of one is not asked, and under md the guidance says why", {
  d <- data.frame(study_id = "a", n_exp = 1, n_nexp = 20, mean_exp = 10, mean_nexp = 8, mean_sd_nexp = 2.5)
  g <- .k4_s(d, "md")$es_guidance_crude
  expect_false(grepl("'mean_sd_exp'", g, fixed = TRUE))
  # no route reads the SE or the interval of the group of one; the pooled SD, which gives md with
  # its SE, is offered (second correction round, gD-07: the filter withdrew it with the cause)
  expect_false(grepl("mean_se_exp|mean_ci_lo_exp", g))
  expect_match(g, "add 'mean_sd_pooled'", fixed = TRUE)
  s2 <- .k4_s(transform(d, mean_sd_pooled = 2.5), "md")
  expect_equal(s2$se_crude, 2.5 * sqrt(1 / 1 + 1 / 20), tolerance = 1e-10)
  # (second correction round, gC-03: the input check names the property of the input only, which
  # the guidance gives as the cause; lot 3 of 2.0.2, answer A: a mean alone of the group of one
  # gives the note on its size, which the guidance reads as a cause, yE-01)
  expect_match(g, "n_exp = 1: a group of a single participant - verify the group size", fixed = TRUE)
})

test_that("hE-03 (I-7): under md a route with standard errors is not asked for the group sizes", {
  d <- data.frame(study_id = "a", mean_exp = 12, mean_se_exp = 0.4, mean_nexp = 10)
  g <- .k4_s(d, "md")$es_guidance_crude
  expect_match(g, "Means + SEs of two groups: add 'mean_se_nexp'", fixed = TRUE)
  expect_false(grepl("mean_se_nexp' + 'n_exp", g, fixed = TRUE))
  # following it gives md 2 with the SE of the two SEs, sqrt(0.4^2 + 0.3^2)
  d$mean_se_nexp <- 0.3
  s <- .k4_s(d, "md")
  expect_equal(c(s$es_crude, s$se_crude), c(2, 0.5), tolerance = 1e-9)
  # a CI route still needs them (the df of its interval)
  g2 <- .k4_s(data.frame(study_id = "a", md = 2, md_ci_lo = 1, md_ci_up = 3), "md")$es_guidance_crude
  expect_match(g2, "n_exp", fixed = TRUE)
})

test_that("hF-03: a risk difference its baseline risk cannot give is flagged under rd and said under or / rr", {
  # the group sizes bound the gap a correction of 0.5 can open (0.5 / 51 here, gD-10 = A of the
  # second round): beyond it the value is [INVALID]; without the sizes it is [UNUSUAL]
  d <- data.frame(study_id = "a", rd = .4, rd_se = .05, baseline_risk = .3, n_exp = 50, n_nexp = 50)
  f <- .k4_q(summary(.k4_q(convert_df(d, measure = "rd", verbose = FALSE)), flags = TRUE))$flags_crude
  expect_match(f, "[INVALID] Risk difference beyond what the baseline risk allows", fixed = TRUE)
  expect_match(f, "baseline_risk - rd) of -0.1", fixed = TRUE)
  f0 <- .k4_q(summary(.k4_q(convert_df(d[, c("study_id", "rd", "rd_se", "baseline_risk")], measure = "rd",
                                       verbose = FALSE)), flags = TRUE))$flags_crude
  expect_match(f0, "[UNUSUAL] Risk difference beyond what the baseline risk allows", fixed = TRUE)
  for (m in c("or", "rr")) {
    g <- .k4_s(d, m)$es_guidance_crude
    expect_false(grepl("rd_pval", g, fixed = TRUE), info = m)
    expect_match(g, "risk of the event in the exposed group (baseline_risk - rd) of -0.1", fixed = TRUE)
  }
  # the other side: rd = -0.8 gives an exposed risk of 1.1
  f2 <- .k4_q(summary(.k4_q(convert_df(transform(d, rd = -0.8), measure = "rd", verbose = FALSE))))$flags_crude
  expect_match(f2, "of 1.1, outside 0 to 1", fixed = TRUE)
  # a correct risk difference at its bound, printed rounded, is not flagged: 0.25 (0.245 to 0.255)
  # beside 0.2461 leaves an exposed risk of 0 or more within the rounding
  d3 <- data.frame(study_id = "a", user_es_crude = 0.25, user_se_crude = 0.05, user_es_original_measure_crude = "rd",
                   baseline_risk = 0.2461)
  f3 <- .k4_q(summary(.k4_q(convert_df(d3, measure = "rd", verbose = FALSE))))$flags_crude
  expect_false(grepl("baseline risk allows", f3, fixed = TRUE))
})

test_that("hG-01: an n_measurements never entered is not said to be set to missing", {
  for (ci in c(TRUE, FALSE)) {
    g <- .k4_s(data.frame(study_id = "a", icc = 0.90, n_sample = 50, n_measurements = NA, icc_type = "ICC(2,k)"),
               "icc", correct_inputs = ci)$es_guidance_crude
    expect_false(grepl("Entered, but set to missing", g, fixed = TRUE))
    expect_match(g, "only add 'n_measurements'", fixed = TRUE)
  }
})

test_that("hG-03: a reliability on its threshold is not near-perfect, on every scale", {
  f <- function(d, m, ...) .k4_q(summary(.k4_q(convert_df(d, measure = m, verbose = FALSE, ...))))$flags_crude[1]
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(0.99, 0.85), n_sample = 100, n_items = 9)
  expect_false(grepl("Near-perfect", f(d, "alpha", alpha_to_es = "hakstian_whalen"), fixed = TRUE))
  w <- data.frame(study_id = c("a", "b"), omega = c(0.99, 0.85), omega_se = 0.01)
  expect_false(grepl("Near-perfect", f(w, "omega", omega_to_es = "hakstian_whalen"), fixed = TRUE))
  # above it, it is
  d$cronbach_alpha[1] <- 0.991
  expect_match(f(d, "alpha", alpha_to_es = "hakstian_whalen"), "Near-perfect alpha: 0.991", fixed = TRUE)
})

test_that("hH-01: an endpoint and a pre/post estimate are not read as a low overlap under r, z and or", {
  row <- data.frame(study_id = "a", n_exp = 60, n_nexp = 60, mean_exp = 52, mean_sd_exp = 10, mean_nexp = 48,
                    mean_sd_nexp = 10, mean_pre_exp = 51, mean_pre_sd_exp = 10, mean_pre_nexp = 49,
                    mean_pre_sd_nexp = 10, r_pre_post_exp = 0.6, r_pre_post_nexp = 0.6)
  for (m in c("d", "r", "z", "or")) {
    f <- .k4_q(summary(.k4_q(convert_df(row, measure = m, verbose = FALSE))))$flags_crude
    expect_false(grepl("Low CI overlap", f, fixed = TRUE), info = m)
  }
})

test_that("hH-03: a point-estimate disagreement with a change route at an assumed r carries the r note", {
  row <- data.frame(study_id = "a", n_exp = 50, n_nexp = 50, mean_exp = 75, mean_nexp = 50, mean_sd_exp = 10,
                    mean_sd_nexp = 10, mean_change_exp = 25, mean_change_nexp = 0, mean_change_sd_exp = 10.95,
                    mean_change_sd_nexp = 10.95)
  f <- .k4_q(summary(.k4_q(convert_df(row, measure = "d", verbose = FALSE))))$flags_crude
  fl <- strsplit(f, "; ", fixed = TRUE)[[1]]
  # an endpoint and a change route are two estimands: one message replaces E1 and E3 since QH14 of the
  # broad audit of 59f8bb0 (2026-11-22, re-pinned; a gap of 1.056 against a baseline difference of SE
  # sqrt(1/50 + 1/50) = 0.2, 5.3 times), and it carries the r note as they did
  e13 <- grep("High dispersion|Large min-max|differ beyond chance", fl, value = TRUE)
  expect_length(e13, 1)
  expect_match(e13, "Endpoint and change estimates differ beyond chance", fixed = TRUE)
  expect_true(all(grepl("r-sensitive", e13, fixed = TRUE)))
  # the d of the change route at r = 0.8 is 25 / 10.95 x sqrt(2 (1 - 0.8)) = 1.444, at the true
  # r = 0.4 it is 2.501, beside the endpoint d of 2.5: with r supplied nothing is flagged
  f2 <- .k4_q(summary(.k4_q(convert_df(transform(row, r_pre_post_exp = 0.4, r_pre_post_nexp = 0.4),
                                         measure = "d", verbose = FALSE))))$flags_crude
  expect_false(grepl("High dispersion|Large min-max|differ beyond chance", f2))
})

test_that("hH-07: the text columns print no NA for an interval missing by construction", {
  tab <- data.frame(study_id = "a", n_cases_exp = 12, n_controls_exp = 38, n_cases_nexp = 10, n_controls_nexp = 40)
  s <- .k4_s(tab, "nnt")
  expect_equal(s$es_crude, -25)
  expect_false(grepl("NA", s$es_summary_crude, fixed = TRUE))
  expect_false(grepl("NA", s$es_consistency_crude, fixed = TRUE))
  # a biserial correlation above 1 under r: three routes with an estimate and an SE
  r7 <- data.frame(study_id = "a", cohen_d = 3.33, n_exp = 30, n_nexp = 31, student_t = 3.33 / sqrt(1 / 30 + 1 / 31),
                   mean_exp = 13.33, mean_nexp = 10, mean_sd_exp = 1, mean_sd_nexp = 1)
  s <- .k4_s(r7, "r")
  expect_equal(s$n_estimations_crude, 3)
  expect_false(grepl("NA", s$es_summary_crude, fixed = TRUE))
  expect_false(grepl("NA", s$es_consistency_crude, fixed = TRUE))
  rv <- .k4_q(summary(.k4_q(convert_df(r7, measure = "r", verbose = FALSE, main_es = FALSE))))
  expect_equal(nrow(rv), 3)
})

test_that("hJ-06, hJ-07: two cells of the table of options say what the code does", {
  f <- file.path(getNamespaceInfo("metaConvert", "path"), "R", "functions_summary.R")
  # an installed package has no R sources (gH-03 of the verification of 2026-11-17)
  skip_if_not(file.exists(f), "no R sources in an installed package")
  src <- paste(readLines(f), collapse = " ")
  expect_match(src, "Largest ratio of the larger group to the smaller one, for d, g, or, rr, nnt and rd", fixed = TRUE)
  expect_match(src, "when a rate is below 0.10 or above 0.90", fixed = TRUE)
})

test_that("hX-04: the arguments of summary() are checked under their own name", {
  obj <- .k4_q(convert_df(data.frame(cohen_d = .5, n_exp = 20, n_nexp = 20), measure = "d", verbose = FALSE))
  expect_error(summary(obj, flags = NA), "'flags' argument", fixed = TRUE)
  expect_error(summary(obj, flags = "yes"), "'flags' argument", fixed = TRUE)
  expect_error(summary(obj, guidance = c(TRUE, FALSE)), "'guidance' argument", fixed = TRUE)
  expect_error(summary(obj, include_raw = "zzz"), "'include_raw' argument", fixed = TRUE)
  expect_error(summary(obj, formulas = NA), "'formulas' argument", fixed = TRUE)
  for (dg in list("a", NA, -1, 2.5, c(2, 3))) expect_error(summary(obj, digits = dg), "'digits' argument", fixed = TRUE)
  # a valid value still works, a whole number given as a double included
  expect_match(.k4_q(summary(obj, digits = 2))$es_summary_crude, "^d = 0[.]5 \\[-?[0-9]+[.][0-9]{1,2}, ")
})

test_that("hX-07: under logvr the guidance does not ask for the means", {
  g <- .k4_s(data.frame(study_id = "a", mean_sd_exp = 3, n_exp = 40, n_nexp = 60), "logvr")$es_guidance_crude
  expect_match(g, "add 'mean_sd_nexp'", fixed = TRUE)
  expect_false(grepl("'mean_exp'", g, fixed = TRUE))
  # following it gives log(3 / 3.2) + 1/(2 (40 - 1)) - 1/(2 (60 - 1)) (Senior et al. 2020)
  s <- .k4_s(data.frame(study_id = "a", mean_sd_exp = 3, mean_sd_nexp = 3.2, n_exp = 40, n_nexp = 60), "logvr")
  expect_equal(s$es_crude, log(3 / 3.2) + 1 / 78 - 1 / 118, tolerance = 1e-9)
})

test_that("hX-11: a flag_group given to summary() that names an absent column is said once", {
  dat <- data.frame(study_id = paste0("s", 1:6), pool = rep(c("A", "B"), each = 3), cohen_d = c(1, 1.1, 0.9, -1, -1.1, -0.9),
                    n_exp = 40, n_nexp = 40)
  o <- .k4_q(convert_df(dat, measure = "d", verbose = FALSE))
  w <- character()
  withCallingHandlers(suppressMessages(summary(o, flag_options = list(flag_group = "Pool"))),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("names column(s) absent from the data: 'Pool'", w, fixed = TRUE)), 1)
  w <- character()
  withCallingHandlers(suppressMessages(summary(o, flag_options = list(flag_group = "pool"))),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("absent from the data", w, fixed = TRUE)))
})

test_that("I-1: the guidance reads the margins the rule completes and does not ask for them", {
  # rr without its SE beside n_exp, n_cases and n_sample: the rule gives the table (n_nexp 100,
  # n_controls 155), so only the SE is asked
  d <- data.frame(study_id = "a", rr = 2, n_exp = 100, n_cases = 45, n_sample = 200)
  g <- .k4_s(d, "or")$es_guidance_crude
  expect_match(g, "Risk ratio + standard error: add 'logrr_se'", fixed = TRUE)
  expect_false(grepl("n_controls", g, fixed = TRUE))
  # without n_sample the rule cannot complete the table, and a margin is asked
  g2 <- .k4_s(d[, setdiff(names(d), "n_sample")], "or")$es_guidance_crude
  expect_match(g2, "n_controls", fixed = TRUE)
})
