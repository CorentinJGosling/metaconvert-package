# Corrections of K2 (broad audit of 59f8bb0, 2026-11-16): the user routes and convert_df(). Each
# block names its finding (hB-10 ...). Expected values are computed independently (formulas by
# hand, the native column with the same inputs). Every block fails on 59f8bb0 except the guard
# pins named as such in proof_pre.txt.
skip_on_cran()

.k2_q <- function(e) suppressWarnings(suppressMessages(e))
.k2_conv <- function(d, m, ...) .k2_q(convert_df(d, measure = m, verbose = FALSE, ...))
.k2_summ <- function(d, m, ..., sum_args = list()) .k2_q(do.call(summary, c(list(.k2_conv(d, m, ...)), sum_args)))
# the warnings of an expression, its value aside
.k2_warn <- function(e) {
  w <- character(0)
  withCallingHandlers(suppressMessages(e), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  w
}
# the roxygen of a file of the package loaded, one string
.k2_rox <- function(file) {
  path <- system.file("R", file, package = "metaConvert")
  if (!nzchar(path)) return(NA_character_)
  src <- readLines(path, warn = FALSE)
  gsub("\\s+", " ", paste(sub("^#' ?", "", src[grepl("^#'", src)]), collapse = " "))
}
.k2_J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))

test_that("hB-10: an adjusted md entered by the user is standardized by the SD of the outcome (eq. 12.24)", {
  n1 <- 30; n2 <- 30; md <- 2; se <- 0.8; q <- 1
  # by hand: the residual SD from the SE, divided by sqrt(1 - R^2) (Borenstein 2009, eq. 12.24),
  # and the variance of eq. 12.26
  hand <- function(R) {
    s_res <- se / sqrt(1 / n1 + 1 / n2)
    d <- md / (s_res / sqrt(1 - R^2))
    c(d = d, se = sqrt((n1 + n2) * (1 - R^2) / (n1 * n2) + d^2 / (2 * (n1 + n2))))
  }
  for (R in c(0.4, 0.6, 0.8)) {
    h <- hand(R)
    # direct call
    u <- .k2_q(es_from_user_adj("md", md, se, user_es_target_measure_adj = "d", n_exp = n1, n_nexp = n2,
                                n_cov_ancova = q, cov_outcome_r = R))
    expect_equal(u$d, h[["d"]], tolerance = 1e-9, info = paste("R", R))
    expect_equal(u$d_se, h[["se"]], tolerance = 1e-9, info = paste("R", R))
    # the md itself is the one entered
    expect_equal(c(u$md, u$md_se), c(md, se), tolerance = 1e-12)
    # convert_df() + summary(), beside the native columns ancova_md + ancova_md_se
    d <- data.frame(study_id = c("user", "native"), user_es_adj = c(md, NA), user_se_adj = c(se, NA),
                    user_es_original_measure_adj = c("md", NA), ancova_md = c(NA, md), ancova_md_se = c(NA, se),
                    n_exp = n1, n_nexp = n2, n_cov_ancova = q, cov_outcome_r = R)
    s <- .k2_summ(d, "d")
    expect_equal(s$es_adjusted[1], h[["d"]], tolerance = 1e-9, info = paste("R", R))
    expect_equal(s$se_adjusted[1], h[["se"]], tolerance = 1e-9, info = paste("R", R))
    expect_identical(s$info_used_adjusted[1], "user_input_adj")
    # and the g, r, z and OR of the native columns under the other measures
    for (m in c("g", "r", "z", "or")) {
      sm <- .k2_summ(d, m)
      expect_equal(sm$es_adjusted[1], sm$es_adjusted[2], tolerance = 1e-9, info = paste(m, R))
      expect_equal(sm$se_adjusted[1], sm$se_adjusted[2], tolerance = 1e-9, info = paste(m, R))
    }
  }
  expect_equal(unname(hand(0.4)["d"]), 0.5916, tolerance = 1e-4)
  expect_equal(unname(hand(0.6)["d"]), 0.5164, tolerance = 1e-4)
  expect_equal(unname(hand(0.8)["d"]), 0.3873, tolerance = 1e-4)
  # a crude md does not change: the residual SD is the SD of the outcome there
  dc <- data.frame(study_id = "c", user_es_crude = md, user_se_crude = se, user_es_original_measure_crude = "md",
                   n_exp = n1, n_nexp = n2, cov_outcome_r = 0.6, n_cov_ancova = q)
  expect_equal(.k2_summ(dc, "d")$es_crude, md / (se / sqrt(1 / n1 + 1 / n2)), tolerance = 1e-9)
})

test_that("hB-10: without cov_outcome_r an adjusted md is kept, gives no d, and says why (I-6)", {
  d <- data.frame(study_id = "a", user_es_adj = 2, user_se_adj = 0.8, user_es_original_measure_adj = "md",
                  n_exp = 30, n_nexp = 30, n_cov_ancova = 1)
  # the route warns, and its record names the cause and the column that lifts it
  w <- .k2_warn(u <- es_from_user_adj("md", 2, 0.8, user_es_target_measure_adj = "d", n_exp = 30, n_nexp = 30,
                                      n_cov_ancova = 1))
  expect_true(is.na(u$d) && is.na(u$g) && is.na(u$r) && is.na(u$logor))
  expect_equal(c(u$md, u$md_se), c(2, 0.8))
  expect_true(any(grepl("adjusted mean difference(s) give no standardized mean difference", w, fixed = TRUE)))
  o <- .k2_conv(d, "d")
  rec <- attr(o, "user_no_se")
  rec <- rec[rec$scope == "adjusted", ]
  expect_identical(rec$reason, "no_cov_outcome_r")
  expect_identical(rec$needs, "cov_outcome_r")
  s <- .k2_q(summary(o, flags = TRUE))
  expect_true(is.na(s$es_adjusted))
  expect_match(s$flags_adjusted, "'user_es_adj' entered as 'md' has a usable standard error or interval but gives no effect size: the d of an adjusted mean difference needs 'cov_outcome_r'", fixed = TRUE)
  # under md the md is the estimate, without a note
  smd <- .k2_q(summary(.k2_conv(d, "md"), flags = TRUE))
  expect_equal(c(smd$es_adjusted, smd$se_adjusted), c(2, 0.8))
  # following the advice gives the estimate
  d$cov_outcome_r <- 0.6
  expect_equal(.k2_summ(d, "d")$es_adjusted, 2 / ((0.8 / sqrt(2 / 30)) / sqrt(1 - 0.36)), tolerance = 1e-9)
  # a covariate count that leaves no residual df gives no d either (the md stays: QH2 is open)
  d$n_cov_ancova <- 58
  o <- .k2_conv(d, "d")
  rec <- attr(o, "user_no_se")
  expect_identical(rec$reason[rec$scope == "adjusted"], "no_residual_df")
  expect_true(is.na(.k2_q(summary(o))$es_adjusted))
})

test_that("hA-01: the Wald statistic of a logistic regression ranks above the OR alone and its imputed SE", {
  d <- data.frame(study_id = "s1", or = 2.09, logreg_t = 1.91, n_cases = 41, n_controls = 159)
  se_wald <- log(2.09) / 1.91
  s <- .k2_summ(d, "or")
  expect_identical(s$info_used_crude, "logreg_t")
  expect_equal(s$se_crude, se_wald, tolerance = 1e-9)
  expect_equal(s$es_crude, 2.09, tolerance = 1e-12)
  # every measure reads the OR routes through the same list: the d of the statistic (Cox)
  sd <- .k2_summ(d, "d")
  expect_identical(sd$info_used_crude, "logreg_t")
  expect_equal(sd$es_crude, log(2.09) * sqrt(3) / pi, tolerance = 1e-9)
  expect_equal(sd$se_crude, se_wald * sqrt(3) / pi, tolerance = 1e-9)
  # with the p-value instead, as before
  dp <- data.frame(study_id = "s1", or = 2.09, or_pval = 0.057, n_cases = 41, n_controls = 159)
  expect_identical(.k2_summ(dp, "or")$info_used_crude, "or_pval")
  # the OR alone keeps its imputed SE where the row reports nothing else
  d0 <- data.frame(study_id = "s1", or = 2.09, n_cases = 41, n_controls = 159)
  expect_identical(.k2_summ(d0, "or")$info_used_crude, "or")
})

test_that("hB-03: a lost binary conversion names its cause in the record, never 'other' (I-6)", {
  cases <- list(
    list("rr", "dipietrantonj_no_solution",
         data.frame(study_id = "a", user_es_crude = 1.8, user_ci_lo_crude = 1.103, user_ci_up_crude = 2.938,
                    user_es_original_measure_crude = "or", n_exp = 40, n_nexp = 45, or_to_rr = "dipietrantonj")),
    list("nnt", "null_effect_nnt",
         data.frame(study_id = "a", user_es_crude = 0, user_ci_lo_crude = -0.08, user_ci_up_crude = 0.08,
                    user_es_original_measure_crude = "rd")),
    list("nnt", "null_effect_nnt",
         data.frame(study_id = "a", user_es_crude = 1, user_ci_lo_crude = 0.6, user_ci_up_crude = 1.67,
                    user_es_original_measure_crude = "or", baseline_risk = 0.2)),
    list("nnt", "null_effect_nnt",
         data.frame(study_id = "a", user_es_crude = 1, user_se_crude = 0.2,
                    user_es_original_measure_crude = "rr", baseline_risk = 0.2)),
    # rd = 1 with a baseline risk of 0.2: the risk of the exposed group, 0.2 - 1, is below 0
    list("or", "exposed_risk_out_of_range",
         data.frame(study_id = "a", user_es_crude = 1, user_se_crude = 0.05,
                    user_es_original_measure_crude = "rd", baseline_risk = 0.2)),
    # RR 3 with a baseline risk of 0.4: the risk of the exposed group, 1.2, is above 1
    list("rd", "exposed_risk_out_of_range",
         data.frame(study_id = "a", user_es_crude = 3, user_se_crude = 0.3,
                    user_es_original_measure_crude = "rr", baseline_risk = 0.4)),
    list("or", "exposed_risk_out_of_range",
         data.frame(study_id = "a", user_es_crude = 3, user_se_crude = 0.3, rr_to_or = "grant",
                    user_es_original_measure_crude = "rr", baseline_risk = 0.4)))
  for (cs in cases) {
    o <- .k2_conv(cs[[3]], cs[[1]])
    rec <- attr(o, "user_no_se")
    expect_identical(rec$reason, cs[[2]], info = cs[[2]])
    expect_true(is.na(rec$needs), info = cs[[2]])
    s <- .k2_q(summary(o, flags = TRUE))
    expect_true(is.na(s$es_crude), info = cs[[2]])
    # the note says the value gives no effect size, on the quoted column
    expect_match(s$flags_crude, "[INFO] 'user_es_crude' entered as", fixed = TRUE, info = cs[[2]])
    expect_match(s$flags_crude, "gives no effect size", fixed = TRUE, info = cs[[2]])
    expect_false(grepl("; ", sub("; \\[.*$", "", s$flags_crude)), info = cs[[2]])
  }
  # the record of a direct call says it too
  u <- .k2_q(es_from_user_crude("rd", 0, 0.04, user_es_target_measure_crude = "nnt"))
  expect_identical(attr(u, "user_no_se")$reason, "null_effect_nnt")
})

test_that("hB-11: the note of a d without SE prints the formula of the row's smd_var only", {
  d <- data.frame(study_id = "a", user_es_crude = 0.5, user_es_original_measure_crude = "d", n_exp = 10, n_nexp = 10)
  sh <- .k2_summ(d, "d", smd_var = "hedges_olkin", sum_args = list(flags = TRUE))
  # the SE given under hedges_olkin, by hand: sqrt(1/n1 + 1/n2 + g^2/(2N)) / J
  J <- .k2_J(18); g <- 0.5 * J
  expect_equal(sh$se_crude, sqrt(0.2 + g^2 / 40) / J, tolerance = 1e-9)
  expect_false(grepl("d^2/(2N)", sh$flags_crude, fixed = TRUE))
  expect_match(sh$flags_crude, "assuming two independent groups, as for 'cohen_d'", fixed = TRUE)
  # a per-row column says the same
  d2 <- rbind(d, d); d2$study_id <- c("a", "b"); d2$smd_var <- c("borenstein", "hedges_olkin")
  s2 <- .k2_summ(d2, "d", sum_args = list(flags = TRUE))
  expect_match(s2$flags_crude[1], "(sqrt(1/n_exp + 1/n_nexp + d^2/(2N)), as for 'cohen_d')", fixed = TRUE)
  expect_false(grepl("d^2/(2N)", s2$flags_crude[2], fixed = TRUE))
  # the adjusted note (cohen_d_adj) too
  da <- data.frame(study_id = "a", user_es_adj = 0.5, user_es_original_measure_adj = "d", n_exp = 10, n_nexp = 10,
                   cov_outcome_r = 0.5, n_cov_ancova = 1)
  sa <- .k2_summ(da, "d", smd_var = "hedges_olkin", sum_args = list(flags = TRUE))
  expect_false(grepl("(1 - R^2)", sa$flags_adjusted, fixed = TRUE))
  expect_match(sa$flags_adjusted, "as for 'cohen_d_adj'", fixed = TRUE)
})

test_that("hD-01: a covariate count set to missing by the input checks is not called 'not provided'", {
  base <- data.frame(study_id = "neg", n_exp = 40, n_nexp = 60, ancova_md = 2, ancova_md_ci_lo = .8,
                     ancova_md_ci_up = 3.2, cov_outcome_r = .3)
  # the estimate of q = 0, as the native route gives it
  ref <- .k2_q(es_from_ancova_md_ci(ancova_md = 2, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2, cov_outcome_r = .3,
                                    n_cov_ancova = 0, n_exp = 40, n_nexp = 60))
  for (q in c(-1, Inf)) {
    d <- base; d$n_cov_ancova <- q
    s <- .k2_summ(d, "g", sum_args = list(flags = TRUE))
    expect_false(grepl("'n_cov_ancova' not provided", s$flags_adjusted, fixed = TRUE), info = paste("q", q))
    expect_match(s$flags_adjusted, "[INFO] 'n_cov_ancova' entered and set to missing: the adjusted degrees of freedom are computed with q = 0", fixed = TRUE, info = paste("q", q))
    expect_equal(s$es_adjusted, ref$g, tolerance = 1e-9, info = paste("q", q))
  }
  # a blank count keeps its note
  d <- base; d$n_cov_ancova <- NA
  expect_match(.k2_summ(d, "g", sum_args = list(flags = TRUE))$flags_adjusted, "'n_cov_ancova' not provided", fixed = TRUE)
})

test_that("hD-02: convert_df() relays no asymmetry warning of the four CI routes, the input check reads it", {
  rows <- list(
    dw = data.frame(study_id = "a", n_exp = 36, mean_change_exp = 2, mean_change_ci_lo_exp = 1, mean_change_ci_up_exp = 4),
    d = data.frame(study_id = "a", n_exp = 36, n_nexp = 30, mean_change_exp = 2, mean_change_ci_lo_exp = 1,
                   mean_change_ci_up_exp = 4, mean_change_nexp = 1, mean_change_ci_lo_nexp = 0, mean_change_ci_up_nexp = 2),
    dw = data.frame(study_id = "a", n_exp = 36, mean_pre_exp = 22, mean_pre_ci_lo_exp = 20, mean_pre_ci_up_exp = 26,
                    mean_exp = 25, mean_ci_lo_exp = 23, mean_ci_up_exp = 27),
    d = data.frame(study_id = "a", n_exp = 36, n_nexp = 30, mean_pre_exp = 22, mean_pre_ci_lo_exp = 20,
                   mean_pre_ci_up_exp = 26, mean_exp = 25, mean_ci_lo_exp = 23, mean_ci_up_exp = 27,
                   mean_pre_nexp = 22, mean_pre_ci_lo_nexp = 20, mean_pre_ci_up_nexp = 24, mean_nexp = 23,
                   mean_ci_lo_nexp = 21, mean_ci_up_nexp = 25))
  for (k in seq_along(rows)) {
    w <- .k2_warn(convert_df(rows[[k]], measure = names(rows)[k], verbose = FALSE))
    expect_false(any(grepl("Asymmetric CI detected", w, fixed = TRUE)), info = paste(names(rows)[k], k))
  }
  # the routes themselves still warn in a direct call
  w <- .k2_warn(es_from_mean_change_ci_single_group(mean_change_exp = 2, mean_change_ci_lo_exp = 1,
                                                    mean_change_ci_up_exp = 4, n_exp = 36))
  expect_true(any(grepl("Asymmetric CI detected", w, fixed = TRUE)))
})

test_that("hF-06: four cells entered alone count as one method, not as 2x2 and 2x2_sum", {
  d <- data.frame(study_id = "s1", n_cases_exp = 10, n_controls_exp = 40, n_cases_nexp = 20, n_controls_nexp = 30)
  for (m in c("or", "rr", "d", "nnt")) {
    s <- .k2_summ(d, m)
    expect_equal(s$n_estimations_crude, 1, info = m)
    expect_identical(s$all_info_crude, "2x2", info = m)
    expect_identical(s$min_info_crude, "< 2 types of input data available", info = m)
  }
  # the OR of the table, by hand
  expect_equal(.k2_summ(d, "or")$es_crude, (10 / 40) / (20 / 30), tolerance = 1e-12)
  # the group sizes entered keep the second route (it reads them against the cells)
  d2 <- d; d2$n_exp <- 50; d2$n_nexp <- 50
  expect_equal(.k2_summ(d2, "or")$n_estimations_crude, 2)
  # and a hierarchy that names the route gets it
  sh <- .k2_summ(d, "or", es_selected = "hierarchy", hierarchy = "2x2_sum")
  expect_identical(sh$info_used_crude, "2x2_sum")
})

test_that("hG-02: no warning on Hedges' g in a run without any d or g", {
  dd <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(0.8, 0.85), icc = c(0.7, 0.8), n_sample = c(3, 120),
                   n_items = 10, n_measurements = 2, prop = c(0.3, 0.4), scale_sd = 5)
  for (m in c("alpha", "icc", "sem", "prop")) {
    w <- .k2_warn(convert_df(dd, measure = m, verbose = FALSE))
    expect_false(any(grepl("Hedges' J correction is undefined", w, fixed = TRUE)), info = m)
  }
  expect_no_warning(es_from_hedges_g(hedges_g = c(NA, 0.5), n_sample = c(3, 100)))
  # a g entered with too few participants is still named
  expect_warning(es_from_hedges_g(hedges_g = 0.5, n_sample = 3), "Hedges' J correction is undefined")
})

test_that("hH-05: 'hierarchy' is checked under its own name", {
  x <- data.frame(study_id = "a", cohen_d = 0.5, n_exp = 20, n_nexp = 20)
  for (h in list(3, NA, NULL, c("cohen_d", "hedges_g"), "")) {
    expect_error(convert_df(x, measure = "g", hierarchy = h, verbose = FALSE), "'hierarchy' argument", fixed = TRUE)
    expect_error(convert_df(x, measure = "g", es_selected = "hierarchy", hierarchy = h, verbose = FALSE),
                 "'hierarchy' argument", fixed = TRUE)
  }
  # a factor is read by its label
  s <- .k2_summ(x, "g", es_selected = "hierarchy", hierarchy = factor("cohen_d"))
  expect_identical(s$info_used_crude, "cohen_d")
})

test_that("hX-04: measure and table_2x2_to_cor of convert_df() are checked under their own name", {
  x <- data.frame(study_id = "a", cohen_d = 0.5, n_exp = 20, n_nexp = 20)
  for (m in list(NULL, NA, c("d", "g"), character(0))) {
    expect_error(convert_df(x, measure = m, verbose = FALSE), "'measure' argument", fixed = TRUE)
  }
  expect_error(convert_df(x, measure = "dd", verbose = FALSE),
               "'dd' not in tolerated values for the 'measure' argument", fixed = TRUE)
  expect_error(convert_df(x, measure = "r", table_2x2_to_cor = c("tetrachoric", "tetrachoric"), verbose = FALSE),
               "'table_2x2_to_cor' argument", fixed = TRUE)
  # case and spaces are folded, as for the other options
  expect_equal(.k2_summ(x, " G ")$es_crude, 0.5 * .k2_J(38), tolerance = 1e-9)
  # an omitted measure is d
  expect_identical(attr(.k2_q(convert_df(x, verbose = FALSE)), "measure"), "d")
})

test_that("hJ-02, hJ-03: ?es_from_user_crude says when an empty type is refused, and names rp with r and rd", {
  rox <- .k2_rox("es_from_USER.R")
  # an installed package has no R sources (gH-03 of the verification of 2026-11-17)
  skip_if(is.na(rox), "no R sources in an installed package")
  expect_match(rox, "Under alpha, omega, icc and prop it is refused unless the analysis scale is `\"raw\"`", fixed = TRUE)
  expect_match(rox, "| rd, r, rp | Below -1 or above 1 |", fixed = TRUE)
  # what the page says: an empty type under alpha (bonett) is refused, under raw passed through
  w <- .k2_warn(u <- es_from_user_crude("", 0.8, 0.02, user_es_target_measure_crude = "alpha"))
  expect_true(is.na(u$alpha))
  u2 <- .k2_q(es_from_user_crude("", 0.8, 0.02, user_es_target_measure_crude = "alpha", alpha_to_es = "raw"))
  expect_equal(u2$alpha, 0.8)
  expect_true(is.na(.k2_q(es_from_user_crude("rp", 1.3, 0.1, user_es_target_measure_crude = "rp", n_sample = 100))$rp))
})

test_that("hJ-08: ?convert_df gives the built-in order of the methods of sem, rp / zp and prop", {
  rox <- .k2_rox("main_convert_df.R")
  skip_if(is.na(rox), "no R sources in an installed package")
  expect_match(rox, "#### Standard error of measurement (\\code{measure=c(\"sem\")}) 1. SEM value 2. SDC value, converted into an SEM 3. SD of the differences between two measurements, or limits of agreement 4. SD of the scores and ICC 5. SD of the scores and Cronbach's alpha 6. SD of the scores and McDonald's omega", fixed = TRUE)
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the items name the column
  expect_match(rox, "#### Partial correlation (\\code{measure=c(\"rp\", \"zp\")}) 1. Effect size entered in `user_es_crude` 2. t-value of a regression coefficient 3. Regression coefficient with its standard error 4. Regression coefficient with its 95% CI 5. Regression coefficient with its p-value", fixed = TRUE)
  expect_match(rox, "#### Proportion (\\code{measure=c(\"prop\")}) 1. Effect size entered in `user_es_crude` 2. Proportion 3. Number of cases", fixed = TRUE)
  expect_match(rox, "Under alpha, omega and icc, the value entered in `user_es_crude` comes before the coefficient", fixed = TRUE)
  # the order the page gives is the order of the routes convert_df() returns
  rp <- data.frame(study_id = "a", n_sample = 100)
  routes <- function(m) unname(vapply(unclass(.k2_conv(rp, m)), function(fr) fr$info_used[1], character(1)))
  expect_identical(routes("rp"), c("user_input_crude", "linreg_t", "linreg_b_se", "linreg_b_ci", "linreg_b_pval"))
  expect_identical(routes("sem"), c("sem", "sdc", "sd_diff", "sd_icc", "sd_alpha", "sd_omega"))
  expect_identical(routes("prop"), c("user_input_crude", "prop_single_group", "prop_single_group_counts"))
})

# (wave 2: the margin rule of K1, I-1, reached through convert_df())
.k2_s1 <- function(d, m) {
  s <- .k2_q(summary(.k2_conv(d, m), flags = FALSE, guidance = FALSE))
  c(es = s$es_crude[1], se = s$se_crude[1])
}

test_that("hM-01: convert_df() passes n_sample to the three RR routes, which complete the margins", {
  # RR 2 (SE 0.2828427), n_exp 100, n_cases 45, n_sample 200: the table 30 / 100 against 15 / 100
  # (30 = 2 x 15, 30 + 15 = 45), OR 30 x 85 / (70 x 15), Woolf SE, by hand
  or_h <- 30 * 85 / (70 * 15)
  se_h <- sqrt(1 / 30 + 1 / 70 + 1 / 15 + 1 / 85)
  expect_equal(sqrt(1 / 30 - 1 / 100 + 1 / 15 - 1 / 100), 0.2828427, tolerance = 1e-7)
  d <- data.frame(study_id = "s", rr = 2, logrr_se = 0.2828427, n_exp = 100, n_cases = 45, n_sample = 200)
  expect_equal(unname(.k2_s1(d, "or")), c(or_h, se_h), tolerance = 1e-5)
  expect_equal(c(or_h, se_h), c(2.4286, 0.3550), tolerance = 1e-4)
  # the same table through the RR interval and the RR p-value routes
  di <- data.frame(study_id = "s", rr = 2, rr_ci_lo = exp(log(2) - qnorm(.975) * 0.2828427),
                   rr_ci_up = exp(log(2) + qnorm(.975) * 0.2828427), n_exp = 100, n_cases = 45, n_sample = 200)
  expect_equal(.k2_s1(di, "or")[["es"]], or_h, tolerance = 1e-5)
  dp <- data.frame(study_id = "s", rr = 2, rr_pval = 2 * pnorm(-log(2) / 0.2828427), n_exp = 100,
                   n_cases = 45, n_sample = 200)
  expect_equal(.k2_s1(dp, "or")[["es"]], or_h, tolerance = 1e-5)
  # a user RR with the same sizes reads the same table
  du <- data.frame(study_id = "s", user_es_crude = 2, user_se_crude = 0.2828427, user_es_original_measure_crude = "rr",
                   n_exp = 100, n_cases = 45, n_sample = 200)
  expect_equal(unname(.k2_s1(du, "or")), c(or_h, se_h), tolerance = 1e-5)
})

test_that("hF-01 / I-1: convert_df() passes the five sizes to phi and the chi-square, one table in every writing", {
  # exposed 30 of 120, non-exposed 11 of 80: RR and Katz SE, OR and Woolf SE, phi, by hand
  a <- 30; b <- 90; c <- 11; dd <- 69
  rr_h <- (a / 120) / (c / 80); katz <- sqrt(1 / a - 1 / 120 + 1 / c - 1 / 80)
  or_h <- a * dd / (b * c); woolf <- sqrt(1 / a + 1 / b + 1 / c + 1 / dd)
  phi <- (a * dd - b * c) / sqrt(120 * 80 * 41 * 159)
  chisq <- 200 * phi^2
  expect_equal(c(rr_h, katz), c(1.8182, 0.3216), tolerance = 1e-4)
  # n_sample absent, the total, a larger trial, an analysis subset: the two arms are the total
  for (ns in c(NA, 200, 500, 180)) {
    base <- data.frame(study_id = "s", n_exp = 120, n_nexp = 80, n_controls = 159, n_sample = ns)
    info <- paste("n_sample", ns)
    expect_equal(unname(.k2_s1(cbind(base, phi = phi), "rr")), c(rr_h, katz), tolerance = 1e-6, info = info)
    expect_equal(unname(.k2_s1(cbind(base, chisq = chisq), "rr")), c(rr_h, katz), tolerance = 1e-6, info = info)
    expect_equal(unname(.k2_s1(cbind(base, chisq_pval = pchisq(chisq, 1, lower.tail = FALSE)), "rr")),
                 c(rr_h, katz), tolerance = 1e-6, info = info)
    # the risk ratio itself gives the table's OR (rr_to_or = "metaumbrella", the four margins)
    expect_equal(unname(.k2_s1(cbind(base, rr = rr_h, logrr_se = katz), "or")), c(or_h, woolf),
                 tolerance = 1e-6, info = info)
    # and a user RR with the same five sizes
    du <- cbind(base, user_es_crude = rr_h, user_se_crude = katz, user_es_original_measure_crude = "rr")
    expect_equal(unname(.k2_s1(du, "or")), c(or_h, woolf), tolerance = 1e-6, info = info)
  }
  # the table 28 / 22 against 12 / 38 of hF-01, written by n_exp + n_cases + n_sample and by
  # n_nexp + n_controls + n_sample: OR 4.0303 (Woolf SE) and its g, by hand (Cox, then J(98))
  phi2 <- (28 * 38 - 22 * 12) / sqrt(50 * 50 * 40 * 60)
  or2 <- 28 * 38 / (22 * 12); w2 <- sqrt(1 / 28 + 1 / 22 + 1 / 12 + 1 / 38)
  J <- .k2_J(98)
  g2 <- log(or2) * sqrt(3) / pi * J; g2se <- w2 * sqrt(3) / pi * J
  expect_equal(c(or2, g2, g2se), c(4.0303, 0.7626, 0.2390), tolerance = 1e-4)
  for (w in list(list(n_exp = 50, n_cases = 40), list(n_nexp = 50, n_controls = 60))) {
    for (st in c("phi", "chisq")) {
      d <- cbind(data.frame(study_id = "s", n_sample = 100), as.data.frame(w))
      d[[st]] <- if (st == "phi") phi2 else 100 * phi2^2
      info <- paste(st, paste(names(w), collapse = " + "))
      expect_equal(unname(.k2_s1(d, "or")), c(or2, w2), tolerance = 1e-6, info = info)
      expect_equal(unname(.k2_s1(d, "g")), c(g2, g2se), tolerance = 1e-6, info = info)
    }
  }
})

test_that("hX-09 (I-7): the user routes re-signal on the rows of the data every note that names rows", {
  # the or_to_cor fallback note of es_from_or_se(), called on the rows typed 'or' (rows 2 and 3)
  d <- data.frame(user_es_original_measure_crude = c("d", "or", "or"), user_es_crude = c(0.5, 2, 3),
                  user_se_crude = c(0.2, 0.3, 0.3), n_exp = 20, n_nexp = 20)
  m <- character(0)
  withCallingHandlers(.k2_q_w <- suppressWarnings(es_from_user_crude(
    d$user_es_original_measure_crude, d$user_es_crude, d$user_se_crude, user_es_target_measure_crude = "r",
    n_exp = d$n_exp, n_nexp = d$n_nexp)),
    message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") })
  hit <- grep("or_to_cor", m, value = TRUE)
  expect_true(length(hit) >= 1)
  expect_true(all(grepl("row(s) 2, 3", hit, fixed = TRUE)))
})

test_that("hB-04 (d): the note of a d without SE says how the route read the group sizes", {
  # n_exp = 0 and n_sample = 85 under correct_inputs = FALSE: a group of 0 is missing for the route,
  # which reads n_sample alone as two groups of 42.5; the SE of that split, by hand
  d <- data.frame(study_id = "a", user_es_crude = 0.5, user_es_original_measure_crude = "d", n_exp = 0,
                  n_sample = 85)
  s <- .k2_summ(d, "d", correct_inputs = FALSE, sum_args = list(flags = TRUE, guidance = FALSE))
  expect_equal(s$se_crude, sqrt(2 / 42.5 + 0.25 / (2 * 85)), tolerance = 1e-9)
  expect_equal(s$se_crude, 0.220294, tolerance = 1e-6)
  expect_match(s$flags_crude, "read from n_sample as two groups of n_sample / 2", fixed = TRUE)
  expect_false(grepl("the missing group taken as n_sample minus the other", s$flags_crude, fixed = TRUE))
  # one group entered above 0 beside n_sample is still the other one by difference
  d1 <- transform(d, n_exp = 40)
  s1 <- .k2_summ(d1, "d", correct_inputs = FALSE, sum_args = list(flags = TRUE, guidance = FALSE))
  expect_equal(s1$se_crude, sqrt(1 / 40 + 1 / 45 + 0.25 / (2 * 85)), tolerance = 1e-9)
  expect_match(s1$flags_crude, "the missing group taken as n_sample minus the other", fixed = TRUE)
})
