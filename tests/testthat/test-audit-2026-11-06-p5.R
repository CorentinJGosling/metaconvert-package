# Audit of the diff d2d8d14..8b318e1 (2026-11-06), corrector P5: Tier 2, summary(),
# guidance. Every block fails on 8b318e1 (audit/2026-11-06-diff-audit/tree_8b318e1).
skip_on_cran()

.p5_q <- function(e) suppressWarnings(suppressMessages(e))
.p5_sum <- function(d, ..., flags = TRUE, guidance = FALSE, sargs = list()) {
  obj <- .p5_q(convert_df(d, verbose = FALSE, ...))
  .p5_q(do.call(summary, c(list(obj, flags = flags, guidance = guidance), sargs)))
}

test_that("nE-03 / nE-04: a user value with an empty label keeps its row in the route view and the long layout", {
  # route view (main_es = FALSE): one row per route, the user route of the blank label too
  d3 <- data.frame(study_id = c("blank", "typed"), n_exp = 30, n_nexp = 30,
                   user_es_crude = 0.4, user_se_crude = 0.2,
                   user_es_original_measure_crude = c(NA, "g"),
                   mean_exp = 10, mean_sd_exp = 2, mean_nexp = 9, mean_sd_nexp = 2)
  s3 <- .p5_sum(d3, measure = "g", main_es = FALSE, flags = FALSE)
  expect_equal(nrow(s3), 4)
  b_u <- s3[s3$study_id == "blank" & s3$info_used == "user_input_crude", ]
  expect_equal(nrow(b_u), 1)
  expect_equal(b_u$es, 0.4)
  expect_equal(b_u$se, 0.2)
  expect_identical(as.character(b_u$measure), "g")
  # the means route beside it: d = 0.5, J(58) = 1 - 3 / (4 * 58 - 1) to 1e-4
  b_m <- s3[s3$study_id == "blank" & s3$info_used == "means_sd", ]
  expect_equal(b_m$es, 0.5 * exp(lgamma(29) - log(sqrt(29)) - lgamma(28.5)), tolerance = 1e-3)
  # long layout: the crude row of the blank label is kept beside its adjusted row
  d4 <- data.frame(study_id = c("blank", "typed"), n_exp = 30, n_nexp = 30,
                   user_es_crude = 0.4, user_se_crude = 0.2,
                   user_es_original_measure_crude = c(NA, "g"),
                   ancova_mean_exp = 10, ancova_mean_sd_exp = 2, ancova_mean_nexp = 9,
                   ancova_mean_sd_nexp = 2, cov_outcome_r = 0.5)
  s4 <- .p5_sum(d4, measure = "g", format_adjusted = "long", flags = FALSE)
  expect_equal(nrow(s4), 4)
  b_c <- s4[s4$study_id == "blank" & !s4$adjusted_input, ]
  expect_equal(nrow(b_c), 1)
  expect_identical(as.character(b_c$info_used), "user_input_crude")
  expect_equal(b_c$es, 0.4)
  expect_identical(as.character(b_c$measure), "g")
  # the wide layout labels it with the requested measure too (it was NA)
  w4 <- .p5_sum(d4, measure = "g", flags = FALSE)
  expect_identical(as.character(w4$measure_crude), c("g", "g"))
  # the route view of the long layout (split_adjusted = TRUE, main_es = FALSE) too
  s5 <- .p5_sum(d3, measure = "g", main_es = FALSE, format_adjusted = "long", flags = FALSE)
  expect_equal(sum(s5$study_id == "blank" & s5$info_used == "user_input_crude"), 1)
})

test_that("nB-08: under exp = TRUE a log ratio typed 'log OR' or 'lnOR' is named by its ratio", {
  d8 <- data.frame(study_id = paste0("s", 1:4),
                   user_es_original_measure_crude = c("logor", "log OR", "lnOR", "log odds ratio"),
                   user_es_crude = log(2.46), user_se_crude = .3, n_exp = 50, n_nexp = 50)
  s8 <- .p5_sum(d8, measure = "or", flags = FALSE)
  expect_equal(s8$es_crude, rep(2.46, 4), tolerance = 1e-8)
  expect_identical(as.character(s8$measure_crude), rep("or", 4))
  dr <- data.frame(study_id = paste0("s", 1:3),
                   user_es_original_measure_crude = c("log RR", "lnRR", "log risk ratio"),
                   user_es_crude = log(1.8), user_se_crude = .2, n_exp = 50, n_nexp = 50)
  sr <- .p5_sum(dr, measure = "rr", flags = FALSE)
  expect_identical(as.character(sr$measure_crude), rep("rr", 3))
  dh <- data.frame(study_id = paste0("s", 1:2),
                   user_es_original_measure_crude = c("log HR", "ln HR"),
                   user_es_crude = log(0.7), user_se_crude = .2)
  sh <- .p5_sum(dh, measure = "hr", flags = FALSE)
  expect_identical(as.character(sh$measure_crude), rep("hr", 2))
})

test_that("nE-01: E10 classes the logistic-regression t by the ratio it carries", {
  # table 50/100 against 95/100: RR 0.5263, Katz SE 0.1026, Woolf SE 0.5005; at the fixed
  # baseline risk 0.95 the RR's log OR has SE 0.1026 / (1 - RR * 0.95) = 0.2052
  a <- 50; b <- 50; cc <- 95; dd <- 5; n1 <- 100; n2 <- 100
  rr <- (a / n1) / (cc / n2)
  se_katz <- sqrt(1 / a - 1 / n1 + 1 / cc - 1 / n2)
  expect_equal(se_katz, 0.10259, tolerance = 1e-4)
  expect_equal(sqrt(1 / a + 1 / b + 1 / cc + 1 / dd) / (se_katz / (1 - rr * 0.95)), 2.44, tolerance = 1e-2)
  base <- data.frame(study_id = "A", n_cases_exp = a, n_controls_exp = b, n_cases_nexp = cc,
                     n_controls_nexp = dd, n_exp = n1, n_nexp = n2, rr = rr, baseline_risk = 0.95)
  # a correct t carrying the RR, converted to an OR at a fixed baseline risk: not compared
  lr <- base; lr$logreg_t <- log(rr) / se_katz
  s1 <- .p5_sum(lr, measure = "or", rr_to_or = "grant")
  expect_false(grepl("Precision disagreement", s1$flags_crude))
  # the same RR entered with its SE is not compared either (the rule of the routes rr_*)
  se_row <- base; se_row$logrr_se <- se_katz
  expect_false(grepl("Precision disagreement", .p5_sum(se_row, measure = "or", rr_to_or = "grant")$flags_crude))
  # under rr + grant the t carries a native RR: a t three times too large is reported
  bad <- base; bad$logreg_t <- 3 * log(rr) / se_katz
  s2 <- .p5_sum(bad, measure = "rr", or_to_rr = "grant")
  expect_true(grepl("Precision disagreement", s2$flags_crude))
  expect_match(s2$flags_crude, "logreg_t", fixed = TRUE)
})

test_that("nE-07: E10 brings an adjusted SMD's SE back to the crude scale on the leading term only", {
  # correct ANCOVA data: SD 1 in both arms, residual SD sqrt(1 - R^2), same mean difference
  mk7 <- function(n, md, R) data.frame(study_id = "A", n_exp = n, n_nexp = n,
    mean_exp = md, mean_sd_exp = 1, mean_nexp = 0, mean_sd_nexp = 1,
    ancova_mean_exp = md, ancova_mean_sd_exp = sqrt(1 - R^2), ancova_mean_nexp = 0,
    ancova_mean_sd_nexp = sqrt(1 - R^2), cov_outcome_r = R)
  # n 100 per arm, d 2, R 0.95: Borenstein (2009) eq. 12.26
  se_crude <- sqrt(2 / 100 + 4 / 400)
  se_adj <- sqrt(2 / 100 * (1 - 0.95^2) + 4 / 400)
  expect_equal(se_adj / sqrt(1 - 0.95^2) / se_crude, 2.02, tolerance = 1e-2)  # the old ratio
  s <- .p5_sum(mk7(100, 2, 0.95), measure = "d", split_adjusted = FALSE)
  # (the diagnostic columns are printed to three decimals)
  expect_equal(sort(c(s$min_es_se, s$max_es_se)), round(sort(c(se_adj, se_crude)), 3))
  expect_false(grepl("Precision disagreement", s$flags))
  expect_false(grepl("Precision disagreement",
                     .p5_sum(mk7(20, 2, 0.98), measure = "d", split_adjusted = FALSE)$flags))
  expect_false(grepl("Precision disagreement",
                     .p5_sum(mk7(100, 2, 0.95), measure = "g", split_adjusted = FALSE)$flags))
  # the back-conversion gives the crude SE exactly: no flag even at a threshold of 1 + 1e-9
  opts <- .default_flag_options(); opts$se_route_ratio_max <- 1 + 1e-9
  f <- .flag_internal_consistency(2, 0, 1, 0, opts, "d", "ancova_means_sd", "means_sd",
                                  min_es = 2, max_es = 2, min_se = se_adj, max_se = se_crude,
                                  cov_r = 0.95, n_two = 200)
  expect_false(any(grepl("Precision disagreement", f[[1]])))
  # an adjusted SE three times too small is still reported (d 0.5, R 0.5: ratio 3.1)
  se_c5 <- sqrt(2 / 100 + 0.25 / 400)
  se_a5 <- sqrt(2 / 100 * 0.75 + 0.25 / 400)
  f3 <- .flag_internal_consistency(2, 0, 1, 0, .default_flag_options(), "d", "ancova_means_sd", "means_sd",
                                   min_es = 0.5, max_es = 0.5, min_se = se_a5 / 3, max_se = se_c5,
                                   cov_r = 0.5, n_two = 200)
  expect_true(any(grepl("Precision disagreement", f3[[1]])))
  expect_match(f3[[1]][1], "ratio 3.", fixed = TRUE)
})

test_that("nE-02: under format_adjusted = 'long' the crude-scope rules stay on the crude rows", {
  d <- data.frame(study_id = c("King", "B", "C", "D", "E"), n_exp = 40, n_nexp = 40,
                  mean_change_exp = c(3.2, NA, NA, NA, NA), mean_change_sd_exp = c(6.5, NA, NA, NA, NA),
                  mean_change_nexp = c(2.9, NA, NA, NA, NA), mean_change_sd_nexp = c(5.0, NA, NA, NA, NA),
                  mean_exp = c(NA, 20, 21, 19, 20), mean_sd_exp = c(NA, 5, 5.5, 4.8, 0.5),
                  mean_nexp = c(NA, 18, 19, 18, 18), mean_sd_nexp = c(NA, 5, 5.2, 5.1, 0.45),
                  ancova_mean_exp = c(3.3, 20.5, 21, 19, 20), ancova_mean_sd_exp = 5,
                  ancova_mean_nexp = c(2.8, 18, 19, 18, 18), ancova_mean_sd_nexp = 5,
                  cov_outcome_r = 0.5)
  w <- .p5_sum(d, measure = "g")
  l <- .p5_sum(d, measure = "g", format_adjusted = "long")
  # wide: E13 on row 1, the SD outlier on row 5, in flags_crude only
  expect_true(grepl("Standardizations disagree", w$flags_crude[1]))
  expect_true(grepl("SD outlier", w$flags_crude[5]))
  expect_false(any(grepl("Standardizations disagree|SD outlier", w$flags_adjusted)))
  # long: the same, on the crude rows only
  expect_true(grepl("Standardizations disagree", l$flags[l$row_id == 1 & !l$adjusted_input]))
  expect_true(grepl("SD outlier", l$flags[l$row_id == 5 & !l$adjusted_input]))
  expect_false(any(l$adjusted_input & grepl("Standardizations disagree|SD outlier", l$flags)))
  # under md the adjusted rows read their residual SDs (5 on every row), as in the wide layout
  lm2 <- .p5_sum(d, measure = "md", format_adjusted = "long")
  wm <- .p5_sum(d, measure = "md")
  expect_false(any(grepl("SD outlier", wm$flags_adjusted)))
  expect_false(any(lm2$adjusted_input & grepl("SD outlier", lm2$flags)))
  # D2: an adjusted odds ratio is treated alike in both layouts. Re-pinned on 2026-11-07
  # (decision Q4 = A of the audit of that day, mE-11): it is now normalised by its 2x2 table
  # in both, so the rare-event row 1, whose SE is 1.1 times its table's like row 2, is no
  # longer an SE outlier (the six normalised SEs are 1.1, 1.1, 1.15, 1.05, 1.12, 1.08). It
  # was flagged in both layouts by the sqrt(N) normalisation, blind to the event rate.
  ce <- c(2, 40, 42, 38, 45, 41); cn <- c(4, 50, 52, 49, 55, 50)
  se22 <- sqrt(1 / ce + 1 / (100 - ce) + 1 / cn + 1 / (100 - cn))
  or22 <- (ce * (100 - cn)) / ((100 - ce) * cn)
  sea <- se22 * c(1.1, 1.1, 1.15, 1.05, 1.12, 1.08)
  dlo <- data.frame(study_id = paste0("S", 1:6), n_exp = 100, n_nexp = 100, n_cases_exp = ce,
                    n_controls_exp = 100 - ce, n_cases_nexp = cn, n_controls_nexp = 100 - cn,
                    user_es_adj = or22, user_ci_lo_adj = exp(log(or22) - 1.96 * sea),
                    user_ci_up_adj = exp(log(or22) + 1.96 * sea), user_es_original_measure_adj = "or")
  wo <- .p5_sum(dlo, measure = "or")
  lo <- .p5_sum(dlo, measure = "or", format_adjusted = "long")
  w_adj <- which(grepl("SE outlier", wo$flags_adjusted))
  l_adj <- lo$row_id[lo$adjusted_input & grepl("SE outlier", lo$flags)]
  expect_identical(as.integer(w_adj), integer(0))
  expect_identical(as.integer(l_adj), as.integer(w_adj))
})

test_that("nE-05: the guidance of a user r under Mathur's conversion names the sample size", {
  u <- data.frame(study_id = "A", user_es_crude = 0.3, user_se_crude = 0.09,
                  user_es_original_measure_crude = "r")
  g0 <- .p5_sum(u, measure = "d", cor_to_smd = "mathur", flags = FALSE, guidance = TRUE)$es_guidance_crude
  expect_match(g0, "'n_sample'", fixed = TRUE)
  expect_match(g0, "'unit_increase_iv'", fixed = TRUE)
  u1 <- u; u1$unit_increase_iv <- 1; u1$sd_iv <- 2
  s1 <- .p5_sum(u1, measure = "d", cor_to_smd = "mathur", flags = FALSE, guidance = TRUE)
  expect_true(is.na(s1$es_crude))
  expect_false(grepl("cannot be converted", s1$es_guidance_crude, fixed = TRUE))
  # re-pinned on the record of the user route (audit 2026-11-15, jA-01): the reason and the
  # column it needs, read from attr(, "user_no_se") (was "only add 'n_sample'", the search)
  expect_match(s1$es_guidance_crude, "with the sample size, which the row does not give: add 'n_sample'",
               fixed = TRUE)
  # with it the row gives Mathur's d (unit_type raw, sd_iv 2, one unit): 0.3 / (2 sqrt(0.91))
  u2 <- u1; u2$n_sample <- 100
  s2 <- .p5_sum(u2, measure = "d", cor_to_smd = "mathur", flags = FALSE)
  expect_equal(s2$es_crude, 0.3 / (2 * sqrt(1 - 0.09)), tolerance = 1e-6)
})

test_that("nE-06: the guidance names each missing column once", {
  o <- data.frame(study_id = "A", or = 0.6, logor_se = 0.3)
  g <- .p5_sum(o, measure = "rr", flags = FALSE, guidance = TRUE)$es_guidance_crude
  expect_match(g, "Odds ratio (direct input) [complete input]: only add 'n_cases' + 'n_controls'", fixed = TRUE)
  expect_false(grepl("'n_cases' + 'n_controls' + 'n_cases'", g, fixed = TRUE))
})

test_that("nB-03 (guidance): a user value outside the range of its type is said to be so", {
  rd <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "rd",
                   user_es_crude = c(15, .1), user_se_crude = c(5, .05))
  g <- .p5_sum(rd, measure = "rd", flags = FALSE, guidance = TRUE)$es_guidance_crude[1]
  expect_false(grepl("cannot be converted", g, fixed = TRUE))
  expect_false(grepl("No partial input data found", g, fixed = TRUE))
  expect_match(g, "outside the range", fixed = TRUE)
  g0 <- .p5_sum(rd, measure = "rd", correct_inputs = FALSE, flags = FALSE, guidance = TRUE)$es_guidance_crude[1]
  expect_match(g0, "range of a risk difference ([-1, 1])", fixed = TRUE)
  r <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "r",
                  user_es_crude = c(1.2, .3), user_se_crude = .1, n_sample = 50)
  for (ci in c(TRUE, FALSE)) {
    g <- .p5_sum(r, measure = "r", correct_inputs = ci, flags = FALSE, guidance = TRUE)$es_guidance_crude[1]
    expect_false(grepl("cannot be converted|No partial input data found", g))
    expect_match(g, "outside the range", fixed = TRUE)
  }
  rp <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "rp",
                   user_es_crude = c(1.2, .3), user_se_crude = .1)
  g <- .p5_sum(rp, measure = "zp", flags = FALSE, guidance = TRUE)$es_guidance_crude[1]
  expect_false(grepl("cannot be converted", g, fixed = TRUE))
  expect_match(g, "outside the range", fixed = TRUE)
  # a user r of exactly 1, set to missing by the input checks: not an empty row
  r1 <- r; r1$user_es_crude <- c(1, .3)
  g1 <- .p5_sum(r1, measure = "r", flags = FALSE, guidance = TRUE)$es_guidance_crude[1]
  expect_false(grepl("No partial input data found", g1, fixed = TRUE))
  expect_match(g1, "'user_es_crude' was set to missing by the input checks", fixed = TRUE)
  g2 <- .p5_sum(r1, measure = "r", correct_inputs = FALSE, flags = FALSE, guidance = TRUE)$es_guidance_crude[1]
  expect_false(grepl("cannot be converted", g2, fixed = TRUE))
  expect_match(g2, "perfect correlation", fixed = TRUE)
})

test_that("nD-11 (guidance): a reliability the SEM routes refuse is named, no other coefficient is asked for", {
  d <- data.frame(study_id = c("alpha_neg", "icc_neg", "alpha_ok"), scale_sd = 10, n_sample = 50,
                  cronbach_alpha = c(-0.2, NA, 0.8), n_items = c(10, NA, 10),
                  icc = c(NA, -0.2, NA), n_measurements = c(NA, 2, NA))
  s <- .p5_sum(d, measure = "sem", flags = FALSE, guidance = TRUE)
  expect_true(all(is.na(s$es_crude[1:2])))
  # the SEM of the valid row: SD sqrt(1 - alpha) on the log scale, ln(10 sqrt(0.2)) + 1 / (2 x 49)
  expect_equal(s$es_crude[3], log(10 * sqrt(0.2)) + 1 / 98, tolerance = 1e-6)
  g <- s$es_guidance_crude
  expect_false(any(grepl("add 'cronbach_alpha'|add 'omega'|add 'icc'", g[1:2])))
  expect_match(g[1], "'cronbach_alpha' = -0.2", fixed = TRUE)
  expect_match(g[2], "'icc' = -0.2", fixed = TRUE)
  expect_true(all(grepl("outside [0, 1)", g[1:2], fixed = TRUE)))
})

test_that("nE-07 (log OR): an odds ratio converted from an adjusted SMD is brought back on its leading term", {
  mk7 <- function(n, md, R) data.frame(study_id = "A", n_exp = n, n_nexp = n,
    mean_exp = md, mean_sd_exp = 1, mean_nexp = 0, mean_sd_nexp = 1,
    ancova_mean_exp = md, ancova_mean_sd_exp = sqrt(1 - R^2), ancova_mean_nexp = 0,
    ancova_mean_sd_nexp = sqrt(1 - R^2), cov_outcome_r = R)
  k <- pi / sqrt(3)
  # n 100 per arm, d 2, R 0.95: log OR = k d, its variance k^2 times that of d (Hasselblad
  # and Hedges), so the d^2 / (2N) term is logor^2 / (2N) on the log OR scale
  lo <- k * 2
  se_crude <- k * sqrt(2 / 100 + 4 / 400)
  se_adj <- k * sqrt(2 / 100 * (1 - 0.95^2) + 4 / 400)
  expect_equal(se_adj^2 - lo^2 / (2 * 200), k^2 * 2 / 100 * (1 - 0.95^2), tolerance = 1e-12)
  s <- .p5_sum(mk7(100, 2, 0.95), measure = "or", split_adjusted = FALSE)
  expect_equal(sort(c(s$min_es_se, s$max_es_se)), round(sort(c(se_adj, se_crude)), 3))
  expect_false(grepl("Precision disagreement", s$flags))
  # the exact return, on the natural scale the summary works on (exp = TRUE)
  opts <- .default_flag_options(); opts$se_route_ratio_max <- 1 + 1e-9
  f <- .flag_internal_consistency(2, 0, 1, 0, opts, "logor", "ancova_means_sd", "means_sd",
                                  min_es = exp(lo), max_es = exp(lo), exp = TRUE,
                                  min_se = se_adj, max_se = se_crude, cov_r = 0.95, n_two = 200)
  expect_false(any(grepl("Precision disagreement", f[[1]])))
  # an adjusted SE three times too small is still reported (d 0.5, R 0.5)
  lo5 <- k * 0.5
  f3 <- .flag_internal_consistency(2, 0, 1, 0, .default_flag_options(), "logor", "ancova_means_sd",
                                   "means_sd", min_es = exp(lo5), max_es = exp(lo5), exp = TRUE,
                                   min_se = k * sqrt(2 / 100 * 0.75 + 0.25 / 400) / 3,
                                   max_se = k * sqrt(2 / 100 + 0.25 / 400), cov_r = 0.5, n_two = 200)
  expect_true(any(grepl("Precision disagreement", f3[[1]])))
  # an odds ratio entered as such in the adjusted scope (a logistic model) keeps the
  # division of the whole SE: ratio 2.02 there, reported at the threshold of 2
  fu <- .flag_internal_consistency(2, 0, 1, 0, .default_flag_options(), "logor", "user_input_adj",
                                   "2x2", min_es = exp(lo), max_es = exp(lo), exp = TRUE,
                                   min_se = se_adj, max_se = se_crude, cov_r = 0.95, n_two = 200,
                                   user_measure = list(crude = NA_character_, adj = "or"))
  expect_true(any(grepl("Precision disagreement", fu[[1]])))
  # a user d entered in the adjusted scope and converted to a log OR is an SMD: brought back
  fd <- .flag_internal_consistency(2, 0, 1, 0, opts, "logor", "user_input_adj",
                                   "means_sd", min_es = exp(lo), max_es = exp(lo), exp = TRUE,
                                   min_se = se_adj, max_se = se_crude, cov_r = 0.95, n_two = 200,
                                   user_measure = list(crude = NA_character_, adj = "d"))
  expect_false(any(grepl("Precision disagreement", fd[[1]])))
})

test_that("nD-03 (guidance): an interval the analysis scale cannot read, without n_sample, is said so", {
  # alpha 0.95 [0.89, 1.00]: ln(1 - 1) has no value, so the Bonett scale cannot read the
  # interval, and without n_sample the closed form cannot be computed either
  da <- data.frame(study = "a", cronbach_alpha = 0.95, cronbach_alpha_ci_lo = 0.89,
                   cronbach_alpha_ci_up = 1, n_items = 5)
  sa <- .p5_sum(da, measure = "alpha", flags = FALSE, guidance = TRUE)
  expect_true(is.na(sa$es_crude))
  ga <- sa$es_guidance_crude
  expect_false(grepl("No partial input data found", ga, fixed = TRUE))
  expect_match(ga, "'n_sample' is missing", fixed = TRUE)
  expect_match(ga, "'cronbach_alpha' reported with a confidence interval", fixed = TRUE)
  di <- data.frame(study = "a", icc = 0.95, icc_ci_lo = 0.89, icc_ci_up = 1, n_measurements = 2)
  gi <- .p5_sum(di, measure = "icc", flags = FALSE, guidance = TRUE)$es_guidance_crude
  expect_false(grepl("No partial input data found", gi, fixed = TRUE))
  expect_match(gi, "'n_sample' is missing", fixed = TRUE)
  # with n_sample the closed form gives the estimate, and there is no guidance
  da$n_sample <- 200
  expect_true(is.finite(.p5_sum(da, measure = "alpha", flags = FALSE)$es_crude))
})

test_that("nB-06 (guidance): a user r refused by Mathur's conversion at n_sample <= 3 says why", {
  d <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "r",
                  user_es_crude = 0.3, user_se_crude = 0.2, n_sample = c(2, 80),
                  sd_iv = 2, unit_increase_iv = 1)
  s <- .p5_sum(d, measure = "d", cor_to_smd = "mathur", flags = FALSE, guidance = TRUE)
  expect_true(is.na(s$es_crude[1]))
  # the other row: Mathur's d, r / sqrt(1 - r^2) / sd_iv per unit (unit_type raw)
  expect_equal(s$es_crude[2], 0.3 / (2 * sqrt(1 - 0.09)), tolerance = 1e-6)
  g <- s$es_guidance_crude[1]
  expect_false(grepl("cannot be converted", g, fixed = TRUE))
  expect_match(g, "'n_sample' = 2 is too small for cor_to_smd = 'mathur'", fixed = TRUE)
})
