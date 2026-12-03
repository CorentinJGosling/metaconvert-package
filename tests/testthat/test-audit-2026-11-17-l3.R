## Second correction round of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/verif/RAPPORT.md,
## section 6), corrector L3: the record of the complete inputs that give no estimate (interface I-N) and its
## notes, the quantile of the intervals of the user values (interface I-A6), and the input checks gB-01,
## gC-03, gC-04, gC-05. Every block fails on audit/2026-11-16-audit-large/verif/tree_work and passes on the
## working tree (fix2/L3/proof_pre.txt, proof_new.txt). Expected values are computed here by hand (Hedges' J
## from the gamma function, quantiles of t), never by the function corrected.

skip_on_cran()

.l3_cv <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)))
}
.l3_sum <- function(res, ...) {
  suppressWarnings(suppressMessages(summary(res, flags = TRUE, guidance = TRUE, ...)))
}
.l3_J <- function(df) gamma(df / 2) / (sqrt(df / 2) * gamma((df - 1) / 2))
# the record of the inputs without an estimate (a missing attribute is no line)
.l3_ne <- function(res) {
  ne <- attr(res, "no_estimate")
  if (is.null(ne)) data.frame(row = integer(0), scope = character(0), method = character(0),
                              cause = character(0), cols = character(0), note = character(0)) else ne
}
# every flag string of a summary, whatever the layout
.l3_flags <- function(s) {
  fc <- grep("^flags", names(s), value = TRUE)
  apply(as.data.frame(s[fc]), 1, function(v) paste(v, collapse = " | "))
}

test_that("I-N: convert_df() records the complete inputs that give no estimate, in the form of the brief", {
  res <- .l3_cv(data.frame(study_id = c("a", "b"), n_exp = c(2, 20), n_nexp = c(40, 20),
                           paired_t_exp = c(2.5, 2.5), paired_t_nexp = c(0.8, 0.8)), "g")
  ne <- attr(res, "no_estimate")
  expect_true(is.data.frame(ne))
  expect_identical(names(ne), c("row", "scope", "method", "cause", "cols", "note"))
  expect_true(is.integer(ne$row))
  expect_identical(ne$row, 1L)
  expect_identical(ne$scope, "crude")
  expect_identical(ne$method, "paired_t")
  expect_identical(ne$cause, "j_one_df")
  expect_identical(ne$cols, "paired_t_exp + paired_t_nexp + n_exp")
  expect_true(startsWith(ne$note, "[INFO] 'paired_t_exp' = 2.5"))
  # the note is also an input-check message of the row
  expect_true(grepl(ne$note, attr(res, "input_validation")[1], fixed = TRUE))
  # no line: an empty frame with the six columns
  e <- attr(.l3_cv(data.frame(study_id = "a", cohen_d = 0.5, n_exp = 10, n_nexp = 10), "d"), "no_estimate")
  expect_identical(nrow(e), 0L)
  expect_identical(names(e), c("row", "scope", "method", "cause", "cols", "note"))
})

test_that("gC-01: no group-of-2 note under gw on a pre/post row that keeps its g (morris_dav)", {
  d <- data.frame(study_id = "s1", n_exp = 2, mean_pre_exp = 10, mean_pre_sd_exp = 2, mean_exp = 12,
                  mean_sd_exp = 2.5)
  res <- .l3_cv(d, "gw", pre_post_to_smd = "morris_dav")
  s <- .l3_sum(res)
  # d_av = 2 / sqrt((4 + 6.25) / 2), J on the effective df 2 (n - 1) / (1 + r^2) at r = 0.8
  expect_equal(s$es_crude, 2 / sqrt((4 + 6.25) / 2) * .l3_J(2 / (1 + 0.8^2)), tolerance = 1e-6)
  expect_false(grepl("under measure = 'gw'", .l3_flags(s), fixed = TRUE))
  expect_identical(nrow(.l3_ne(res)), 0L)
  # under the default standardizer J(n - 1) = J(1) does not exist: no g, and the note
  res_b <- .l3_cv(d, "gw")
  sb <- .l3_sum(res_b)
  expect_true(is.na(sb$es_crude))
  expect_match(sb$flags_crude, "with 'n_exp' = 2 under measure = 'gw': Hedges' correction J(n - 1) does not exist",
               fixed = TRUE)
  expect_match(sb$flags_crude, "(they give a within-group d under measure = 'dw')", fixed = TRUE)
  # the note is that of the route, in the crude scope only
  expect_false(grepl("under measure = 'gw'", sb$flags_adjusted, fixed = TRUE))
  expect_identical(.l3_ne(res_b)$method, "means_sd_pre_post_single_group")
  # the dw it promises
  expect_false(is.na(.l3_sum(.l3_cv(d, "dw"))$es_crude))
})

test_that("gC-02: the paired statistics of a group of 2 are named under pool_sd = TRUE too, and nothing is promised under it", {
  d <- data.frame(study_id = "s1", n_exp = 2, n_nexp = 40, paired_t_exp = 2.5, paired_t_nexp = 0.8)
  for (ps in c(FALSE, TRUE)) {
    res <- .l3_cv(d, "g", pool_sd = ps)
    s <- .l3_sum(res)
    expect_true(is.na(s$es_crude), info = ps)
    expect_match(s$flags_crude, "'paired_t_exp' = 2.5 and 'paired_t_nexp' = 0.8 with 'n_exp' = 2 under measure = 'g'",
                 fixed = TRUE, info = ps)
    expect_false(grepl("pool_sd = TRUE", s$flags_crude, fixed = TRUE), info = ps)
    ne <- .l3_ne(res)
    expect_identical(ne$method, "paired_t", info = ps)
    expect_identical(ne$cause, "j_one_df", info = ps)
  }
  # the d it promises under measure = "d"
  expect_false(is.na(.l3_sum(.l3_cv(d, "d"))$es_crude))
  # mean changes with their SDs give a g under pool_sd = TRUE: no note there
  ch <- data.frame(study_id = "s1", n_exp = 2, n_nexp = 40, mean_change_exp = 2, mean_change_sd_exp = 1.5,
                   mean_change_nexp = 0.5, mean_change_sd_nexp = 1.4)
  sT <- .l3_sum(.l3_cv(ch, "g", pool_sd = TRUE))
  expect_false(is.na(sT$es_crude))
  expect_false(grepl("'n_exp' = 2", sT$flags_crude, fixed = TRUE))
  expect_match(.l3_sum(.l3_cv(ch, "g"))$flags_crude, "'mean_change_exp' = 2", fixed = TRUE)
})

test_that("gC-06: no note under gw on paired statistics that no within-group route reads", {
  for (cc in list(list(paired_f_exp = 6.25), list(paired_t_pval_exp = 0.04), list(paired_f_pval_exp = 0.04))) {
    d <- data.frame(study_id = "s1", n_exp = 2, cc)
    res <- .l3_cv(d, "gw")
    s <- .l3_sum(res)
    expect_false(grepl("under measure = 'dw'", s$flags_crude, fixed = TRUE), info = names(cc))
    expect_false(grepl("'n_exp' = 2", s$flags_crude, fixed = TRUE), info = names(cc))
    expect_identical(nrow(.l3_ne(res)), 0L, info = names(cc))
  }
  # the paired t of a group of 2, read by its within-group route, keeps the note
  s <- .l3_sum(.l3_cv(data.frame(study_id = "s1", n_exp = 2, paired_t_exp = 2.5), "gw"))
  expect_match(s$flags_crude, "'paired_t_exp' = 2.5 with 'n_exp' = 2 under measure = 'gw'", fixed = TRUE)
})

test_that("gG-02: no empty-cell note on a row that keeps its z from another route", {
  d <- data.frame(study_id = "s1", n_cases_exp = 6, n_controls_exp = 34, n_cases_nexp = 0, n_controls_nexp = 40,
                  or = 15.26, or_ci_lo = 0.86, or_ci_up = 271.09)
  res <- .l3_cv(d, "z")
  s <- .l3_sum(res)
  # the z of the odds ratio: log OR read as a d (Cox), then the biserial correlation
  expect_false(is.na(s$es_crude))
  expect_false(grepl("empty cell", .l3_flags(s), fixed = TRUE))
  expect_identical(nrow(.l3_ne(res)), 0L)
  # the table alone has no z, and the note says why, in the crude scope only
  d0 <- d[, c("study_id", "n_cases_exp", "n_controls_exp", "n_cases_nexp", "n_controls_nexp")]
  s0 <- .l3_sum(.l3_cv(d0, "z"))
  expect_true(is.na(s0$es_crude))
  expect_match(s0$flags_crude, "[INFO] 2x2 table with an empty cell under measure = 'z' ('n_cases_nexp' = 0)", fixed = TRUE)
  expect_false(grepl("empty cell", s0$flags_adjusted, fixed = TRUE))
})

test_that("gD-06: under r a 2x2 table with an empty cell and no estimate is named, and one that keeps r = -1 is not", {
  # the r = -1 of the second table is a tetrachoric correlation (third round of the broad audit, fH-03)
  skip_if_not_installed("mvtnorm")
  d <- data.frame(study_id = "t", n_cases_exp = 0, n_controls_exp = 107, n_cases_nexp = 84, n_controls_nexp = 101)
  res <- .l3_cv(d, "r")
  s <- .l3_sum(res)
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "[INFO] 2x2 table with an empty cell under measure = 'r' ('n_cases_exp' = 0)", fixed = TRUE)
  expect_match(s$flags_crude, "Pool such a table by its odds ratio, risk ratio or risk difference instead", fixed = TRUE)
  ne <- .l3_ne(res)
  expect_true(all(ne$cause == "empty_cell_tetrachoric"))
  # the four cells are entered: both 2x2 routes read that table
  expect_setequal(ne$method, c("2x2", "2x2_sum"))
  expect_true(all(ne$cols == "n_cases_exp"))
  # the odds ratio it recommends: the table gives one
  expect_false(is.na(.l3_sum(.l3_cv(d, "or"))$es_crude))
  # a table whose tetrachoric correlation keeps a standard error under r: no note
  s2 <- .l3_sum(.l3_cv(data.frame(study_id = "a", n_cases_exp = 0, n_controls_exp = 20, n_cases_nexp = 10,
                                  n_controls_nexp = 10), "r"))
  expect_equal(s2$es_crude, -1)
  expect_false(grepl("empty cell", s2$flags_crude, fixed = TRUE))
  # the same under split_adjusted = FALSE and format_adjusted = "long"
  for (lay in list(list(split_adjusted = FALSE), list(format_adjusted = "long"))) {
    sl <- .l3_sum(do.call(.l3_cv, c(list(d, "r"), lay)))
    expect_match(paste(.l3_flags(sl), collapse = " "), "2x2 table with an empty cell under measure = 'r'",
                 fixed = TRUE, info = names(lay))
  }
})

test_that("gG-04: under zp a regression with n_sample - 3 - n_covariates = 0 is named", {
  for (d in list(data.frame(study_id = "a", linreg_t = 2.5, n_covariates = 2, n_sample = 5),
                 data.frame(study_id = "a", linreg_b = 0.8, linreg_b_se = 0.3, n_covariates = 1, n_sample = 4))) {
    res <- .l3_cv(d, "zp")
    s <- .l3_sum(res)
    expect_true(is.na(s$es_crude))
    expect_match(s$flags_crude, "under measure = 'zp': the Fisher's z of a partial correlation has the variance",
                 fixed = TRUE)
    expect_match(s$flags_crude, "(it gives a partial correlation under measure = 'rp')", fixed = TRUE)
    expect_identical(.l3_ne(res)$cause, "zp_no_df")
  }
  # the rp it promises: t / sqrt(t^2 + n - q - 2)
  sr <- .l3_sum(.l3_cv(data.frame(study_id = "a", linreg_t = 2.5, n_covariates = 2, n_sample = 5), "rp"))
  expect_equal(sr$es_crude, 2.5 / sqrt(2.5^2 + 1), tolerance = 1e-6)
  # one degree of freedom more: a zp, no note
  s6 <- .l3_sum(.l3_cv(data.frame(study_id = "a", linreg_t = 2.5, n_covariates = 2, n_sample = 6), "zp"))
  expect_false(is.na(s6$es_crude))
  expect_false(grepl("Fisher's z of a partial", s6$flags_crude, fixed = TRUE))
})

test_that("gG-06: under nnt a null effect of a native route is named with the text of the user value", {
  cases <- list(
    rd_se = data.frame(study_id = "a", rd = 0, rd_se = 0.137, n_exp = 20, n_nexp = 20),
    `2x2` = data.frame(study_id = "a", n_cases_exp = 5, n_controls_exp = 15, n_cases_nexp = 5, n_controls_nexp = 15),
    rr_se = data.frame(study_id = "a", rr = 1, logrr_se = 0.548, baseline_risk = 0.25),
    or_ci = data.frame(study_id = "a", or = 1, or_ci_lo = 0.24, or_ci_up = 4.16, baseline_risk = 0.25))
  tail_txt <- "has no finite number needed to treat - pool the risk differences, odds ratios or risk ratios instead"
  for (nm in names(cases)) {
    res <- .l3_cv(cases[[nm]], "nnt")
    s <- .l3_sum(res)
    expect_true(is.na(s$es_crude), info = nm)
    expect_match(s$flags_crude, paste0("the risk difference is 0, which ", tail_txt), fixed = TRUE, info = nm)
    ne <- .l3_ne(res)
    expect_true(nm %in% ne$method, info = nm)
    expect_true(all(ne$cause == "null_effect_nnt"), info = nm)
  }
  # one note per row: the routes that do not read the row's precision say nothing
  expect_identical(length(strsplit(.l3_sum(.l3_cv(cases$rd_se, "nnt"))$flags_crude, "; ", fixed = TRUE)[[1]]), 1L)
  # the same text as the user value
  du <- data.frame(study_id = "a", user_es_crude = 0, user_se_crude = 0.137, user_es_original_measure_crude = "rd")
  su <- .l3_sum(.l3_cv(du, "nnt"))
  # (re-pinned in the sixth correction round, cB-02: the null effect sets no condition on the
  # baseline risk, a ratio of 1 gives a risk difference of 0 whatever it is)
  expect_match(su$flags_crude, paste0("a risk difference of 0, or an odds ratio or a risk ratio of 1, whatever the ",
                                      "baseline risk, ", tail_txt), fixed = TRUE)
})

test_that("gD-02: a native risk ratio whose exposed risk RR x baseline_risk is above 1 is recorded under rd and nnt", {
  base <- data.frame(study_id = "a", rr = 4, baseline_risk = 0.3, n_exp = 50, n_nexp = 50)
  forms <- list(rr_se = cbind(base, logrr_se = 0.2), rr_ci = cbind(base, rr_ci_lo = 2.7, rr_ci_up = 5.9),
                rr_pval = cbind(base, rr_pval = 0.001))
  for (m in c("rd", "nnt")) for (nm in names(forms)) {
    res <- .l3_cv(forms[[nm]], m)
    s <- .l3_sum(res)
    expect_true(is.na(s$es_crude), info = paste(m, nm))
    ne <- .l3_ne(res)
    expect_identical(ne$method, nm, info = paste(m, nm))
    expect_identical(ne$cause, "exposed_risk_out_of_range", info = paste(m, nm))
    expect_identical(ne$cols, "rr + baseline_risk", info = paste(m, nm))
    expect_match(s$flags_crude, sprintf(paste0("[INFO] 'rr' = 4 under measure = '%s': with 'baseline_risk' = 0.3 the value ",
                                               "gives a risk of the event in the exposed group outside 0 to 1"), m),
                 fixed = TRUE, info = paste(m, nm))
  }
  # RR 2 at 0.3: an exposed risk of 0.6, the risk difference 0.3 - 0.6
  s2 <- .l3_sum(.l3_cv(transform(forms$rr_se, rr = 2), "rd"))
  expect_equal(s2$es_crude, 0.3 - 0.6, tolerance = 1e-10)
  expect_false(grepl("exposed group", s2$flags_crude, fixed = TRUE))
})

test_that("I-A6: the record of the user values gives the quantile of each interval the route built", {
  crit <- function(d, m) attr(.l3_cv(d, m), "user_no_se")$ci_crit
  # gB-02: an adjusted md, its d on the model's residual df, N - 2 - q = 5
  dB2 <- data.frame(study_id = "a", user_es_adj = 1.5, user_se_adj = 1.0119, user_es_original_measure_adj = "md",
                    n_exp = 5, n_nexp = 5, n_cov_ancova = 3, cov_outcome_r = 0.6)
  expect_equal(crit(dB2, "d"), qt(.975, 5), tolerance = 1e-10)
  # gB-03: an adjusted d with its SE, its g on the same df; under d the Wald interval of the SE
  dB3 <- data.frame(study_id = "a", user_es_adj = 0.6, user_se_adj = 0.5458, user_es_original_measure_adj = "d",
                    n_exp = 5, n_nexp = 5, n_cov_ancova = 3, cov_outcome_r = 0.6)
  expect_equal(crit(dB3, "g"), qt(.975, 5), tolerance = 1e-10)
  expect_equal(crit(dB3, "d"), qnorm(.975), tolerance = 1e-10)
  # an interval the study printed is handed back: no quantile
  dci <- data.frame(study_id = "a", user_es_crude = 0.5, user_ci_lo_crude = 0.1, user_ci_up_crude = 0.9,
                    user_es_original_measure_crude = "d", n_exp = 20, n_nexp = 20)
  expect_true(is.na(crit(dci, "d")))
  # a d without a standard error read as the cohen_d column: the t quantile of that column, N - 2
  dq6 <- data.frame(study_id = "a", user_es_crude = 0.4, user_es_original_measure_crude = "d", n_exp = 20, n_nexp = 20)
  expect_equal(crit(dq6, "d"), qt(.975, 38), tolerance = 1e-10)
  # a correlation's back-transformed interval is no multiple of its SE, and a line without an
  # estimate has no quantile
  expect_true(is.na(crit(transform(dci, user_ci_lo_crude = NA, user_ci_up_crude = NA, user_se_crude = 0.2), "r")))
  expect_true(is.na(crit(transform(dB2, cov_outcome_r = NA), "d")))
  expect_true("ci_crit" %in% names(metaConvert:::.user_no_se_empty()))
})

test_that("gF-01 (sister, user route): an md entered beside one group size and n_sample is read as the native md columns read it", {
  # L4's gF-01: n_sample and one group give the other group on the md routes of reported SEs;
  # the md of the user route takes the same sizes (sweep q6-native, adjusted md block)
  du <- data.frame(study_id = "a", user_es_adj = 2, user_se_adj = 0.8, user_es_original_measure_adj = "md",
                   n_exp = 40, n_sample = 100, n_cov_ancova = 2, cov_outcome_r = 0.5)
  s <- .l3_sum(.l3_cv(du, "d"))
  # the SD of the residuals 0.8 / sqrt(1/40 + 1/60), over sqrt(1 - 0.25) (Borenstein 2009, eq. 12.24)
  expect_equal(s$es_adjusted, 2 / (0.8 / sqrt(1 / 40 + 1 / 60) / sqrt(1 - 0.5^2)), tolerance = 1e-8)
  dn <- data.frame(study_id = "a", ancova_md = 2, ancova_md_se = 0.8, n_exp = 40, n_sample = 100,
                   n_cov_ancova = 2, cov_outcome_r = 0.5)
  expect_equal(s$es_adjusted, .l3_sum(.l3_cv(dn, "d"))$es_adjusted, tolerance = 1e-10)
  # crude: the md column
  dc <- data.frame(study_id = "a", user_es_crude = 2, user_se_crude = 0.8, user_es_original_measure_crude = "md",
                   n_exp = 40, n_sample = 100)
  dcn <- data.frame(study_id = "a", md = 2, md_se = 0.8, n_exp = 40, n_sample = 100)
  expect_equal(.l3_sum(.l3_cv(dc, "d"))$es_crude, .l3_sum(.l3_cv(dcn, "d"))$es_crude, tolerance = 1e-10)
  expect_false(is.na(.l3_sum(.l3_cv(dc, "d"))$es_crude))
  # n_sample alone is not split: no d, as on the native columns
  expect_true(is.na(.l3_sum(.l3_cv(transform(dc, n_exp = NA), "d"))$es_crude))
})

test_that("gB-01: the reason exposed_risk_out_of_range is set only where the exposed risk of the point is outside 0 to 1", {
  d <- data.frame(study_id = "a", user_es_crude = 3, user_se_crude = 0.3, user_es_original_measure_crude = "rr",
                  baseline_risk = 0.2)
  res <- .l3_cv(d, "or", rr_to_or = "grant")
  rec <- attr(res, "user_no_se")
  # RR 3 x 0.2 = 0.6, inside 0 to 1; the upper bound exp(log 3 + 1.96 x 0.3) x 0.2 = 1.08 is not
  expect_lt(3 * 0.2, 1)
  expect_gt(exp(log(3) + qnorm(.975) * 0.3) * 0.2, 1)
  expect_false(rec$reason %in% "exposed_risk_out_of_range")
  expect_identical(rec$reason, "exposed_risk_bound_out_of_range")
  s <- .l3_sum(res)
  expect_match(s$flags_crude, "the upper bound of its interval gives a risk of the event in the exposed group of 1 or more",
               fixed = TRUE)
  expect_false(grepl("outside 0 to 1", s$flags_crude, fixed = TRUE))
  # RR 6 x 0.2 = 1.2: the point itself
  r6 <- attr(.l3_cv(transform(d, user_es_crude = 6), "or", rr_to_or = "grant"), "user_no_se")
  expect_identical(r6$reason, "exposed_risk_out_of_range")
  # a risk difference of 0.4 beside 0.3: an exposed risk of -0.1
  rd <- data.frame(study_id = "a", user_es_crude = 0.4, user_se_crude = 0.05, user_es_original_measure_crude = "rd",
                   baseline_risk = 0.3)
  expect_identical(attr(.l3_cv(rd, "or"), "user_no_se")$reason, "exposed_risk_out_of_range")
  # a risk difference of 0.1 beside 0.3 gives its odds ratio
  expect_true(attr(.l3_cv(transform(rd, user_es_crude = 0.1), "or"), "user_no_se")$estimate)
})

test_that("gC-03: the message on a group of one names the input only, true on every route", {
  d1 <- data.frame(study_id = "s1", mean_exp = 12, mean_nexp = 10, mean_sd_pooled = 2, n_exp = 1, n_nexp = 25)
  sm <- .l3_sum(.l3_cv(d1, "md"))
  # the pooled SD gives the mean difference its standard error, 2 sqrt(1/1 + 1/25)
  expect_equal(sm$se_crude, 2 * sqrt(1 + 1 / 25), tolerance = 1e-6)
  # (lot 3 of 2.0.2, answer A: the pooled SD is no dispersion of the group of one, and the route reads
  # it whole, so the note on the size of the group)
  expect_match(sm$flags_crude, "[UNUSUAL] n_exp = 1: a group of a single participant - verify the group size", fixed = TRUE)
  expect_false(grepl("has no standard error", sm$flags_crude, fixed = TRUE))
  expect_false(grepl("standardized by the SD of the other group", .l3_sum(.l3_cv(d1, "d"))$flags_crude, fixed = TRUE))
  # 1 / 1 beside a pooled SD: d = 2 / 2, no "no SMD" claimed
  s11 <- .l3_sum(.l3_cv(transform(d1, n_nexp = 1), "d"))
  expect_equal(s11$es_crude, 1, tolerance = 1e-10)
  expect_false(grepl("no SMD", s11$flags_crude, fixed = TRUE))
  # Glass's delta with a control group of one: no SMD, and no claim of one
  dg <- data.frame(study_id = "s1", mean_exp = 12, mean_sd_exp = 2.5, mean_nexp = 10, mean_sd_nexp = 2,
                   n_exp = 25, n_nexp = 1)
  sg <- .l3_sum(.l3_cv(dg, "d", smd_denom = "control"))
  expect_true(is.na(sg$es_crude))
  expect_false(grepl("standardized by the SD of the other group", sg$flags_crude, fixed = TRUE))
  expect_match(sg$flags_crude, "[INVALID] n_nexp = 1: ", fixed = TRUE)
})

test_that("gC-04: a user ICC below its bound under correct_inputs = FALSE does not also get 'Mathematically possible'", {
  du <- data.frame(study_id = "s1", n_sample = 100, n_measurements = 3, icc_type = "consistency",
                   user_es_crude = -0.8, user_se_crude = 0.1, user_es_original_measure_crude = "icc")
  v <- attr(.l3_cv(du, "icc", icc_to_es = "raw", correct_inputs = FALSE), "input_validation")
  expect_match(v[1], "Out-of-range ICC", fixed = TRUE)
  expect_false(grepl("Mathematically possible", v[1], fixed = TRUE))
  # an ICC of -0.3, above -1/(k - 1) = -0.5, keeps the note on a negative coefficient
  v2 <- attr(.l3_cv(transform(du, user_es_crude = -0.3), "icc", icc_to_es = "raw", correct_inputs = FALSE),
             "input_validation")
  expect_match(v2[1], "[UNUSUAL] Negative ICC: 'user_es_crude' = -0.3", fixed = TRUE)
  expect_false(grepl("Out-of-range", v2[1], fixed = TRUE))
})

test_that("gC-05: under sem_df = 'nk' the SEM note names a missing n_sample beside a count of 1", {
  d <- data.frame(study_id = "s1", sem = 2.1, n_measurements = 1)
  s <- .l3_sum(.l3_cv(d, "sem", sem_df = "nk"))
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "'n_sample' is missing, and 'n_measurements' = 1 leaves no degree of freedom under sem_df = 'nk'",
               fixed = TRUE)
  expect_match(s$flags_crude, "Add 'n_sample', and check 'n_measurements' or use the default sem_df = 'n'", fixed = TRUE)
  # the advice, followed: n_sample 40 under the default sem_df = "n" gives the SE sqrt(1 / (2 x 39))
  s2 <- .l3_sum(.l3_cv(transform(d, n_sample = 40), "sem"))
  expect_equal(s2$se_crude, sqrt(1 / (2 * 39)), tolerance = 1e-8)
  # with n_sample and a count of 1, the note names the count only
  s3 <- .l3_sum(.l3_cv(transform(d, n_sample = 40), "sem", sem_df = "nk"))
  expect_match(s3$flags_crude, "'n_measurements' = 1 leaves no degree of freedom", fixed = TRUE)
  expect_false(grepl("'n_sample' is missing", s3$flags_crude, fixed = TRUE))
})

test_that("Q-L2-1 (gE-07): an SD of 0 beside equal quartiles or an equal range of its group is kept, with a note", {
  # a floor effect in the exposed group (median 0, quartiles 0 to 0), as pool_arms() converts it
  z <- data.frame(study_id = c("q", "r", "none", "uneq"), n_exp = 20, n_nexp = 30, mean_exp = 0, mean_nexp = 5,
                  mean_sd_exp = 0, mean_sd_nexp = 2.5, med_exp = c(0, 0, NA, 0),
                  q1_exp = c(0, NA, NA, 0), q3_exp = c(0, NA, NA, 2), min_exp = c(NA, 0, NA, NA),
                  max_exp = c(NA, 0, NA, NA))
  s <- .l3_sum(.l3_cv(z, "g"))
  # the means + SDs route with the SD of 0 kept: J(48) (0 - 5) / sqrt((19 x 0 + 29 x 2.5^2) / 48)
  g_hand <- .l3_J(48) * (0 - 5) / sqrt((19 * 0 + 29 * 2.5^2) / 48)
  expect_equal(s$es_crude[1:2], rep(g_hand, 2), tolerance = 1e-8)
  expect_identical(s$info_used_crude[1:2], rep("means_sd", 2))
  expect_match(s$flags_crude[1], paste0("[INFO] 'mean_sd_exp' = 0 beside equal quartiles ('q1_exp' = 'q3_exp' = 0): ",
                                        "a group without spread, kept as the median methods keep it"), fixed = TRUE)
  expect_match(s$flags_crude[2], "beside an equal minimum and maximum ('min_exp' = 'max_exp' = 0)", fixed = TRUE)
  expect_false(any(grepl("Zero SD", s$flags_crude[1:2], fixed = TRUE)))
  # without them, or beside quartiles that differ, the SD of 0 stays refused
  expect_true(all(is.na(s$es_crude[3:4])))
  expect_true(all(grepl("[INVALID] Zero SD: 'mean_sd_exp' = 0", s$flags_crude[3:4], fixed = TRUE)))
  # another SD column of 0 stays refused too, quartiles or not
  ch <- data.frame(study_id = "c", n_exp = 20, n_nexp = 30, mean_change_exp = 2, mean_change_sd_exp = 0,
                   mean_change_nexp = 1, mean_change_sd_nexp = 1.5, q1_exp = 0, q3_exp = 0)
  expect_match(.l3_sum(.l3_cv(ch, "g"))$flags_crude, "[INVALID] Zero SD: 'mean_change_sd_exp' = 0", fixed = TRUE)
  # (the row of gE-07 itself, the group converted by pool_arms(split), is pinned by L2's file)
})

test_that("V63 (L2's handoff, point 2): a plotted bar given by one end equal to the mean, or inverted, is named", {
  base <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, plot_mean_exp = 10, plot_mean_nexp = 8,
                     plot_mean_sd_lo_nexp = 5, plot_mean_sd_up_nexp = 11)
  one <- .l3_sum(.l3_cv(transform(base, plot_mean_sd_up_exp = 10), "d"))
  expect_true(is.na(one$es_crude))
  expect_match(one$flags_crude, paste0("[INVALID] Zero-width SD bar for 'plot_mean_exp': the only end given, ",
                                       "'plot_mean_sd_up_exp' = 10, equals the plotted mean, which implies SD = 0, ",
                                       "set to missing"), fixed = TRUE)
  inv <- .l3_sum(.l3_cv(transform(base, plot_mean_sd_lo_exp = 13, plot_mean_sd_up_exp = 7), "d"))
  expect_true(is.na(inv$es_crude))
  expect_match(inv$flags_crude, paste0("[INVALID] Inverted SD bar for 'plot_mean_exp': 'plot_mean_sd_lo_exp' = 13 ",
                                       "lies above 'plot_mean_sd_up_exp' = 7, a negative half-width"), fixed = TRUE)
  wrong <- .l3_sum(.l3_cv(transform(base, plot_mean_sd_up_exp = 8), "d"))
  expect_match(wrong$flags_crude, "the only end given, 'plot_mean_sd_up_exp' = 8, lies on the wrong side of the plotted mean 10",
               fixed = TRUE)
  # the SE and ANCOVA bars, and the other group
  se <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, plot_mean_exp = 10, plot_mean_nexp = 8,
                   plot_mean_se_lo_exp = 9, plot_mean_se_up_exp = 11, plot_mean_se_lo_nexp = 8)
  expect_match(.l3_sum(.l3_cv(se, "d"))$flags_crude, "Zero-width SE bar for 'plot_mean_nexp'", fixed = TRUE)
  an <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, n_cov_ancova = 1, cov_outcome_r = 0.5,
                   plot_ancova_mean_exp = 10, plot_ancova_mean_nexp = 8,
                   plot_ancova_mean_sd_lo_exp = 7, plot_ancova_mean_sd_up_exp = 13,
                   plot_ancova_mean_sd_lo_nexp = 9, plot_ancova_mean_sd_up_nexp = 7)
  sa <- .l3_sum(.l3_cv(an, "d"))
  expect_match(sa$flags_adjusted, "Inverted SD bar for 'plot_ancova_mean_nexp'", fixed = TRUE)
  expect_false(grepl("bar for", sa$flags_crude, fixed = TRUE))
  # a correct bar, by one end or two: d = 2 / 3 (the SD 3 of the bar of the exposed group, pooled with 3)
  for (b in list(list(plot_mean_sd_up_exp = 13), list(plot_mean_sd_lo_exp = 7, plot_mean_sd_up_exp = 13))) {
    s <- .l3_sum(.l3_cv(cbind(base, as.data.frame(b)), "d"))
    expect_equal(s$es_crude, 2 / 3, tolerance = 1e-8)
    expect_false(grepl("bar for", s$flags_crude, fixed = TRUE))
  }
})

