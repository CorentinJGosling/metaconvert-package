# Corrections of C2 (audit of the diff 0e78fae..0222fd2, 2026-11-15): the user routes, convert_df()
# and the SMD columns. Each block names its finding (jA-04 ...) or interface (I-1, I-2, I-3).
# Expected values are computed independently (formulas by hand, the native column with the same
# inputs). Every block fails on 0222fd2 except the guard pins named as such in proof_pre.txt.
skip_on_cran()

.c2_q <- function(e) suppressWarnings(suppressMessages(e))
.c2_conv <- function(d, m, ...) .c2_q(convert_df(d, measure = m, verbose = FALSE, ...))
.c2_summ <- function(d, m, ...) .c2_q(summary(.c2_conv(d, m, ...)))
.c2_J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
# the warnings of an expression, its value aside
.c2_warn <- function(e) {
  w <- character(0)
  withCallingHandlers(suppressMessages(e), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  w
}
# the roxygen of a file of the package loaded, one string
.c2_rox <- function(file) {
  path <- system.file("R", file, package = "metaConvert")
  if (!nzchar(path)) return(NA_character_)
  src <- readLines(path, warn = FALSE)
  gsub("\\s+", " ", paste(sub("^#' ?", "", src[grepl("^#'", src)]), collapse = " "))
}

test_that("jA-04: an adjusted d with its SE and no residual df is named by the route, the record and a note", {
  d <- data.frame(study_id = c("a", "b"), user_es_adj = 0.5, user_se_adj = 0.2,
                  user_es_original_measure_adj = c("d", "g"), n_exp = 10, n_nexp = 10,
                  n_cov_ancova = 18, cov_outcome_r = 0.4)
  # the route warns for the d (it warned for the g only)
  w <- .c2_warn(es_from_user_adj("d", 0.5, 0.2, user_es_target_measure_adj = "d",
                                 n_exp = 10, n_nexp = 10, n_cov_ancova = 18))
  expect_true(any(grepl("adjusted d value(s) give no effect size: 'n_cov_ancova'", w, fixed = TRUE)))
  o <- .c2_conv(d, "d")
  rec <- attr(o, "user_no_se")
  rec <- rec[rec$scope == "adjusted", ]
  # N - 2 - q = 10 + 10 - 2 - 18 = 0
  expect_identical(rec$reason, c("no_residual_df", "no_residual_df"))
  expect_identical(rec$has_var, c(TRUE, TRUE))
  expect_identical(rec$df, c(0, 0))
  s <- .c2_q(summary(o))
  expect_true(all(is.na(s$es_adjusted)))
  expect_match(s$flags_adjusted[1], paste0(
    "[INFO] 'user_es_adj' entered as 'd' has a usable standard error or interval but gives no ",
    "effect size: 'n_cov_ancova' = 18 leaves no residual degrees of freedom (n_exp + n_nexp - 2 - ",
    "n_cov_ancova = 0)"), fixed = TRUE)
})

test_that("jA-07 (QJ1 = A): a partial correlation entered without an SE takes on the r scale the SE of the native rp column", {
  # N = 20, q = 2: r_se = (1 - 0.3^2)/sqrt(20 - 2 - 2) = 0.2275 (van Aert & Goos 2023, eq. 5),
  # its Fisher z 1/sqrt(20 - 3 - 2)
  d <- data.frame(study_id = "a", user_es_adj = 0.3, user_es_original_measure_adj = "r",
                  n_sample = 20, n_cov_ancova = 2)
  s <- .c2_summ(d, "r")
  expect_equal(s$se_adjusted, 0.91 / sqrt(16), tolerance = 1e-9)
  # the native column of a partial correlation with the same N and q
  native <- .c2_q(es_from_linreg_t(linreg_t = 0.3 * sqrt(16) / sqrt(0.91), n_sample = 20, n_covariates = 2))
  expect_equal(s$se_adjusted, native$rp_se, tolerance = 1e-9)
  # the interval stays the back-transformed z interval, the z keeps its SE
  expect_equal(c(s$es_ci_lo_adjusted, s$es_ci_up_adjusted),
               tanh(atanh(0.3) + c(-1, 1) * qnorm(.975) / sqrt(15)), tolerance = 1e-9)
  expect_equal(.c2_summ(d, "z")$se_adjusted, 1 / sqrt(15), tolerance = 1e-9)
  # a z entered gives the r of tanh(z)
  dz <- d; dz$user_es_original_measure_adj <- "z"; dz$user_es_adj <- atanh(0.3)
  expect_equal(.c2_summ(dz, "r")$se_adjusted, 0.91 / sqrt(16), tolerance = 1e-9)
  # the d is the native route's, which reads that SE: es_from_linreg_t() at 10 / 10
  d2 <- data.frame(study_id = "a", user_es_adj = 0.3, user_es_original_measure_adj = "r",
                   n_exp = 10, n_nexp = 10, n_cov_ancova = 2)
  n2 <- .c2_q(es_from_linreg_t(linreg_t = 0.3 * sqrt(16) / sqrt(0.91), n_exp = 10, n_nexp = 10,
                               n_covariates = 2))
  s2 <- .c2_summ(d2, "d")
  expect_equal(c(s2$es_adjusted, s2$se_adjusted), c(n2$d, n2$d_se), tolerance = 1e-9)
  # the note gives the two forms
  expect_match(s$flags_adjusted, "(1 - r^2)/sqrt(n - 2 - n_cov_ancova) for r", fixed = TRUE)
})

test_that("jA-09 (guard pins): the values a d / g without SE gets under smd_to_cor and Mathur's d of an r without SE", {
  # the point-biserial r of d = 0.5 at 40 / 60: d / sqrt(d^2 + 1/(p q))
  d <- data.frame(study_id = "a", user_es_crude = 0.5, user_es_original_measure_crude = "d",
                  n_exp = 40, n_nexp = 60)
  expect_equal(.c2_summ(d, "r", smd_to_cor = "lipsey_cooper")$es_crude,
               0.5 / sqrt(0.25 + 1 / (0.4 * 0.6)), tolerance = 1e-6)
  # Mathur's d of r = 0.3 with a unit of 1 and an SD of 2: 0.3 / (2 sqrt(1 - 0.09))
  dr <- data.frame(study_id = "a", user_es_crude = 0.3, user_es_original_measure_crude = "r",
                   n_sample = 100, unit_increase_iv = 1, sd_iv = 2)
  expect_equal(.c2_summ(dr, "d", cor_to_smd = "mathur")$es_crude, 0.3 / (2 * sqrt(0.91)),
               tolerance = 1e-6)
})

test_that("jA-11 (QJ11): a cohen_d, hedges_g or cohen_d_adj row read from n_sample alone says so", {
  d <- data.frame(study_id = c("a", "b", "c", "d"), cohen_d = c(0.5, NA, NA, 0.5),
                  hedges_g = c(NA, 0.5, NA, NA), cohen_d_adj = c(NA, NA, 0.5, NA),
                  cov_outcome_r = c(NA, NA, 0.4, NA), n_cov_ancova = c(NA, NA, 1, NA),
                  n_sample = c(100, 100, 100, NA), n_exp = c(NA, NA, NA, 40), n_nexp = c(NA, NA, NA, 60))
  s <- .c2_summ(d, "d")
  # the value is that of two groups of 50, as decided (QA): sqrt(1/50 + 1/50 + 0.25/200)
  expect_equal(s$se_crude[1], sqrt(0.04 + 0.25 / 200), tolerance = 1e-6)
  note <- "is read with 'n_sample' alone: its standard error assumes two groups of n_sample / 2"
  expect_match(s$flags_crude[1], paste0("[INFO] 'cohen_d' ", note), fixed = TRUE)
  expect_match(s$flags_crude[2], paste0("[INFO] 'hedges_g' ", note), fixed = TRUE)
  expect_match(s$flags_adjusted[3], paste0("[INFO] 'cohen_d_adj' ", note), fixed = TRUE)
  # two groups entered: no note
  expect_false(grepl("is read with 'n_sample' alone", s$flags_crude[4], fixed = TRUE))
  # under r the correlation itself depends on the split
  sr <- .c2_summ(d, "r")
  expect_match(sr$flags_crude[1], "its standard error and the correlation converted from it assume",
               fixed = TRUE)
})

test_that("jC-04: a warning of a user route names the row of the data, not its rank among the rows of its type", {
  d <- data.frame(study_id = c("a", "b", "c"), user_es_crude = c(0.5, 0.4, 2),
                  user_se_crude = c(0.2, 0.2, 0.3), user_es_original_measure_crude = c("d", "d", "or"),
                  n_exp = c(30, 30, NA), n_nexp = c(30, 30, 50), n_cases = c(NA, NA, 10),
                  n_controls = c(NA, NA, 40))
  w <- .c2_warn(convert_df(d, measure = "g", verbose = FALSE))
  void <- grep("is not larger than the size of one group", w, value = TRUE)
  expect_length(void, 1)
  expect_match(void, "^On row\\(s\\) 3, ")
  # a direct call names its own rows the same way
  w <- .c2_warn(es_from_user_crude(c("d", "d", "or"), c(0.5, 0.4, 2), c(0.2, 0.2, 0.3),
                                   user_es_target_measure_crude = "g", n_exp = c(30, 30, NA),
                                   n_nexp = c(30, 30, 50), n_cases = c(NA, NA, 10),
                                   n_controls = c(NA, NA, 40)))
  expect_match(grep("is not larger than the size of one group", w, value = TRUE), "^On row\\(s\\) 3, ")
})

test_that("jD-01: ?convert_df says that the ratio names give the natural scale and the SE of the log", {
  rox <- .c2_rox("main_convert_df.R")
  skip_if(is.na(rox), "no R sources in an installed package")
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): one sentence of its own
  expect_match(rox, "they are on the log scale. The standard error is that of the log under both names", fixed = TRUE)
  # and so it is: OR 2.4286 from the table 30/70 against 15/85, SE of its log 0.3550
  d <- data.frame(study_id = "a", n_cases_exp = 30, n_controls_exp = 70, n_cases_nexp = 15,
                  n_controls_nexp = 85)
  s_or <- .c2_summ(d, "or"); s_log <- .c2_summ(d, "logor")
  expect_equal(s_or$es_crude, 30 * 85 / (70 * 15), tolerance = 1e-4)
  expect_equal(s_log$es_crude, log(30 * 85 / (70 * 15)), tolerance = 1e-4)
  expect_equal(c(s_or$se_crude, s_log$se_crude), rep(sqrt(1 / 30 + 1 / 70 + 1 / 15 + 1 / 85), 2),
               tolerance = 1e-4)
})

test_that("jD-03, jD-04: the help of the user routes gives the sizes each conversion needs and the measures convert_df() does not read", {
  rox <- .c2_rox("es_from_USER.R")
  skip_if(is.na(rox), "no R sources in an installed package")
  expect_match(rox, "| d | d, dw and logor. Also g, r and z when `n_sample` or `n_exp` and `n_nexp` are given |",
               fixed = TRUE)
  expect_match(rox, "| r, z | r and z. Also d, g and logor when `n_sample` or `n_exp` and `n_nexp` are given |",
               fixed = TRUE)
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06): "does not use"
  expect_match(rox, "Under `measure = \"sem\"`, [convert_df()] does not use `user_es_crude`", fixed = TRUE)
  expect_match(rox, "It does not use it under dw, gw, mdw, rp, zp, prop, alpha, omega, icc and sem",
               fixed = TRUE)
  # what the pages say: a d without sizes gives no g, a value under sem is not read
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "d", user_es_crude = 0.5,
                  user_se_crude = 0.2)
  expect_true(is.na(.c2_summ(d, "g")$es_crude))
  o <- .c2_conv(data.frame(study_id = "a", user_es_original_measure_crude = "sem", user_es_crude = 2,
                           user_se_crude = 0.2, n_sample = 50, user_es_original_measure_adj = "d",
                           user_es_adj = 0.3, user_se_adj = 0.1), "sem")
  expect_identical(attr(o, "user_no_se")$reason, c("no_user_route", "no_user_route"))
  o <- .c2_conv(data.frame(study_id = "a", user_es_original_measure_adj = "d", user_es_adj = 0.3,
                           user_se_adj = 0.1), "dw")
  expect_identical(attr(o, "user_no_se")$reason, "scope_not_read")
})

test_that("jD-05: in a direct call, the target of a user route is folded, a natural ratio read by its log, an unknown one refused", {
  w <- .c2_warn(x <- es_from_user_crude(NA, 1.5, 0.2, user_es_target_measure_crude = "or"))
  expect_true(any(grepl("ratio measure", w, fixed = TRUE)))
  expect_true(all(is.na(unlist(x[, -1]))))
  expect_false("or" %in% names(x))
  # the same with the log name, and 'OR ' folded
  expect_identical(names(.c2_q(es_from_user_crude(NA, 1.5, 0.2, user_es_target_measure_crude = "OR "))),
                   names(.c2_q(es_from_user_crude(NA, 1.5, 0.2, user_es_target_measure_crude = "logor"))))
  # a typed OR under the natural name fills the log columns: log(1.5), SE 0.2
  x <- .c2_q(es_from_user_crude("or", 1.5, 0.2, user_es_target_measure_crude = "or"))
  expect_equal(c(x$logor, x$logor_se), c(log(1.5), 0.2), tolerance = 1e-12)
  expect_error(es_from_user_crude(NA, 1.5, 0.2, user_es_target_measure_crude = "xyz"),
               "not in tolerated values for the 'user_es_target_measure_crude' argument")
  expect_error(es_from_user_adj(NA, 1.5, 0.2, user_es_target_measure_adj = "xyz"),
               "not in tolerated values for the 'user_es_target_measure_adj' argument")
})

test_that("jD-12 (QJ3 = A): a g entered without any sample size gives no d, and the record asks for the sizes", {
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "g", user_es_crude = 0.5,
                  user_ci_lo_crude = 0.1, user_ci_up_crude = 0.9)
  o <- .c2_conv(d, "d")
  expect_true(is.na(.c2_q(summary(o))$es_crude))
  rec <- attr(o, "user_no_se")
  expect_identical(c(rec$reason, rec$needs), c("no_sizes", "n_sample"))
  # the route says so
  w <- .c2_warn(es_from_user_crude("g", 0.5, 0.2, user_es_target_measure_crude = "d"))
  expect_true(any(grepl("removing Hedges' correction needs the group sizes", w, fixed = TRUE)))
  # with the sizes: d = g / J(N - 2)
  d$n_sample <- 20
  expect_equal(.c2_summ(d, "d")$es_crude, 0.5 / .c2_J(18), tolerance = 1e-9)
  # under g the g is kept, and the siblings dw -> gw and gw -> dw follow the rule
  expect_equal(.c2_summ(d[, 1:5], "g")$es_crude, 0.5)
  x <- .c2_q(es_from_user_crude("dw", 0.5, 0.2, user_es_target_measure_crude = "gw"))
  expect_true(is.na(x$gw))
  x <- .c2_q(es_from_user_crude("dw", 0.5, 0.2, user_es_target_measure_crude = "gw", n_exp = 10))
  expect_equal(x$gw, 0.5 * .c2_J(9), tolerance = 1e-9)
})

test_that("jE-01, jE-03: ?es_from_cohen_d_adj says what a missing cov_outcome_r and n_cov_ancova give", {
  rox <- .c2_rox("es_from_stand_SMD.R")
  skip_if(is.na(rox), "no R sources in an installed package")
  expect_match(rox, "No check can detect a wrong value, and a row without `cov_outcome_r` gives no effect size",
               fixed = TRUE)
  expect_false(grepl("warns when `cov_outcome_r` is missing", rox, fixed = TRUE))
  expect_match(rox, "@param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing",
               fixed = TRUE)
  # and so it is
  d <- data.frame(study_id = "a", cohen_d_adj = 0.5, n_exp = 20, n_nexp = 22, n_cov_ancova = 2)
  expect_true(is.na(.c2_summ(d, "d")$es_adjusted))
  expect_equal(es_from_cohen_d_adj(0.5, cov_outcome_r = 0.3, n_exp = 20, n_nexp = 22)$g,
               es_from_cohen_d_adj(0.5, n_cov_ancova = 0, cov_outcome_r = 0.3, n_exp = 20, n_nexp = 22)$g)
})

test_that("jE-10: ?convert_df says how the asymmetry of an interval is measured", {
  rox <- .c2_rox("main_convert_df.R")
  skip_if(is.na(rox), "no R sources in an installed package")
  expect_match(rox, "the difference between its two half-widths in percent of their mean", fixed = TRUE)
  # 25.13 [23.11, 27.95]: half-widths 2.02 and 2.82, |2.82 - 2.02| / 2.42 = 33.1%: flagged at 30
  d <- data.frame(study_id = "a", mean_exp = 25.13, mean_ci_lo_exp = 23.11, mean_ci_up_exp = 27.95,
                  mean_nexp = 20, mean_ci_lo_nexp = 18, mean_ci_up_nexp = 22, n_exp = 55, n_nexp = 55)
  # (the note alone: the alert of a mean has its own limit, 'ci_asymmetry_max')
  note <- function(m, a = Inf) attr(.c2_conv(d, "d", max_asymmetry = m, flag_options = list(ci_asymmetry_max = a)),
                                    "input_validation")
  expect_match(note(30), "[INFO] Asymmetric CI for 'mean_exp'", fixed = TRUE)
  expect_false(grepl("Asymmetric CI for 'mean_exp'", note(34), fixed = TRUE))
  # the alert is measured the same way, and a higher 'max_asymmetry' does not raise its limit
  expect_match(note(50, 33), "[UNUSUAL] Asymmetric CI for 'mean_exp'", fixed = TRUE)
  expect_false(grepl("Asymmetric CI for 'mean_exp'", note(50, 34), fixed = TRUE))
  expect_false(grepl("Asymmetric CI for 'mean_exp'", note(Inf, 20), fixed = TRUE))
})

test_that("I-1 (Q-F4b-2): the record says what the route made of every value, with its SE or without", {
  # (ci_crit: the quantile of the interval the route built, second correction round of the broad
  # audit, interface I-A6)
  cols <- c("row", "scope", "type", "blank", "estimate", "source", "reason", "needs", "has_var", "df",
            "ci_crit")
  # under rr: an OR without margins (or_to_rr = "metaumbrella_cases", the default), an OR with
  # baseline_risk under or_to_rr = "grant", an md, an RR given by its interval, an unread label,
  # a proportion, an empty label, a d without SE (Q6), an OR without SE nor interval
  d <- data.frame(study_id = letters[1:9],
                  user_es_original_measure_crude = c("or", "or", "md", "rr", "xyz", "prop", NA, "d", "or"),
                  user_es_crude = c(2, 2, 2, NA, 1, 0.3, 0.5, 0.5, 2),
                  user_se_crude = c(0.3, 0.3, 0.8, NA, 0.1, 0.05, 0.2, NA, NA),
                  user_ci_lo_crude = c(NA, NA, NA, 1.1, NA, NA, NA, NA, NA),
                  user_ci_up_crude = c(NA, NA, NA, 2.0, NA, NA, NA, NA, NA),
                  n_exp = c(40, 40, NA, 40, NA, NA, NA, 40, 40), n_nexp = c(45, 45, NA, 45, NA, NA, NA, 45, 45),
                  n_sample = c(NA, NA, 85, NA, NA, NA, NA, NA, NA),
                  baseline_risk = c(NA, 0.2, NA, NA, NA, NA, NA, NA, NA),
                  or_to_rr = c(NA, "grant", NA, NA, NA, NA, NA, NA, NA))
  rec <- attr(.c2_conv(d, "rr"), "user_no_se")
  expect_identical(names(rec), cols)
  expect_identical(rec$row, 1:9)
  expect_identical(rec$has_var, c(rep(TRUE, 7), FALSE, FALSE))
  expect_identical(rec$estimate, c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(rec$source, c(NA, "entered_se", NA, "entered_ci", NA, NA, NA, NA, NA))
  expect_identical(rec$reason, c("no_margins", NA, "unreachable", NA, "label_unknown", "other_measure",
                                 "label_blank_refused", "unreachable", "no_se"))
  # (the OR without SE nor interval needs its margins too, as row 1 with its SE does: eB-02 of the
  # verification of 2026-11-23)
  expect_identical(rec$needs, c("n_cases + n_controls", NA, NA, NA, NA, NA,
                                "user_es_original_measure_crude", NA, "user_se_crude + n_cases + n_controls"))
  # under d: the degrees of freedom read, and the notes of a value with its SE that gives nothing
  d <- data.frame(study_id = letters[1:4], user_es_original_measure_crude = c("g", "md", "r", "r"),
                  user_es_crude = c(0.5, 2, 0.3, 0.3), user_se_crude = c(0.2, 0.8, 0.1, 0.1),
                  n_exp = c(1, NA, NA, NA), n_nexp = c(2, NA, NA, NA), n_sample = c(NA, 85, 3, NA))
  o <- .c2_conv(d, "d")
  rec <- attr(o, "user_no_se")
  expect_identical(rec$reason, c("df_le_1", "no_arms", "small_n", "no_sizes"))
  # beside n_sample one group gives the other (lot 1 of 2.0.2, aG-03; re-pinned from "n_exp + n_nexp")
  expect_identical(rec$needs, c(NA, "n_exp", NA, "n_sample"))
  expect_identical(rec$df[1], 1)
  iv <- attr(o, "input_validation")
  expect_match(iv[1], paste0("[INFO] 'user_es_crude' entered as 'g' has a usable standard error or interval ",
                             "but gives no effect size: Hedges' correction is undefined when its degrees ",
                             "of freedom are 1 or less (here 1)"), fixed = TRUE)
  expect_match(iv[3], "the conversion of a correlation needs n_sample above 3 (here 3)", fixed = TRUE)
  # no note where a column the guidance names is all that is missing
  expect_false(grepl("has a usable standard error", iv[2], fixed = TRUE))
})

test_that("I-2, jC-04 (jI-01): the refusals of the 2x2 table are said once by convert_df(), on the rows of the data without an estimate", {
  # user values d, or, d, or, or (the case of jI-01), then a printed OR beside a printed RR
  # (row 6); under rr. Row 2 is Shea 2004 (4/40 against 1/39, RR 3.9), row 4 an OR two tables
  # at 40 / 39 give back with RRs 10% apart, row 5 an OR no table with 30 cases and 55
  # controls gives back, row 6 the same OR in the or columns, whose RR is the printed 1.5
  d <- data.frame(study_id = letters[1:6],
                  user_es_original_measure_crude = c("d", "or", "d", "or", "or", NA),
                  user_es_crude = c(0.5, 4.22, 0.4, 0.0455, 2, NA),
                  user_se_crude = c(0.2, NA, 0.2, NA, NA, NA),
                  user_ci_lo_crude = c(NA, 0.45, NA, 0.0142, 1.1, NA),
                  user_ci_up_crude = c(NA, 39.59, NA, 0.146, 3.6, NA),
                  or = c(NA, NA, NA, NA, NA, 2), or_ci_lo = c(NA, NA, NA, NA, NA, 1.1),
                  or_ci_up = c(NA, NA, NA, NA, NA, 3.6),
                  rr = c(NA, NA, NA, NA, NA, 1.5), logrr_se = c(NA, NA, NA, NA, NA, 0.2),
                  n_exp = c(30, 40, 30, 40, NA, NA), n_nexp = c(30, 39, 30, 39, NA, NA),
                  n_cases = c(NA, 5, NA, NA, 30, 30), n_controls = c(NA, 74, NA, NA, 55, 55),
                  or_to_rr = c(NA, NA, NA, "metaumbrella_exp", NA, NA))
  w <- character(0)
  o <- withCallingHandlers(convert_df(d, measure = "rr", verbose = FALSE),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  fit_w <- grep("2x2 table", w, value = TRUE)
  # one warning per formula and cause, each naming the row of the data and its route
  expect_length(fit_w, 2)
  expect_match(fit_w[grepl("metaumbrella_exp", fit_w)], "for row 4, several 2x2 tables", fixed = TRUE)
  expect_match(fit_w[grepl("metaumbrella_exp", fit_w)], "Route: 'user_input_crude' (row 4).", fixed = TRUE)
  expect_match(fit_w[grepl("metaumbrella_cases", fit_w)], "for row 5, no 2x2 table", fixed = TRUE)
  # row 6 has its risk ratio from the rr columns: not warned, but recorded
  s <- .c2_q(summary(o))
  expect_equal(s$es_crude[6], 1.5, tolerance = 1e-9)
  expect_false(any(grepl("row 6", fit_w, fixed = TRUE)))
  ref <- attr(o, "or_rr_fit_refused")
  # (detail: second correction round of the broad audit, gA-01, a table read by its exact interval
  # beside tables that cannot be ruled out)
  expect_identical(names(ref), c("row", "scope", "route", "direction", "method", "cause", "detail"))
  expect_setequal(ref$row, c(4L, 5L, 6L))
  expect_identical(ref$route[ref$row == 6], "or_ci")
  expect_identical(ref$cause[ref$row == 4], "ambiguous")
  # Shea's table is kept: RR (4/40)/(1/39) = 3.9
  expect_equal(s$es_crude[2], 3.9, tolerance = 1e-6)
  # the record and the notes of the user rows
  rec <- attr(o, "user_no_se")
  expect_identical(rec$reason[rec$row %in% c(4, 5)], c("table_ambiguous", "table_none"))
  expect_identical(rec$needs[rec$row %in% c(4, 5)], c("n_cases", NA))
  iv <- attr(o, "input_validation")
  expect_match(iv[4], "several 2x2 tables with these group sizes give back the odds ratio", fixed = TRUE)
  expect_match(iv[5], "no 2x2 table with these numbers of cases and controls gives back the odds ratio",
               fixed = TRUE)
  # I-3: under d the table is not rebuilt, nothing is refused, and the flags are restored
  w <- .c2_warn(o_d <- convert_df(d, measure = "d", verbose = FALSE))
  expect_false(any(grepl("2x2 table", w, fixed = TRUE)))
  expect_identical(nrow(attr(o_d, "or_rr_fit_refused")), 0L)
  expect_false(isTRUE(get0("skip_or_to_rr", envir = metaConvert:::.mcv_notices)))
  expect_false(isTRUE(get0("skip_rr_to_or", envir = metaConvert:::.mcv_notices)))
})

test_that("H-C4-1: under dw, gw and mdw a value without SE whose type never gives the measure is unreachable, as with its SE", {
  # under dw: a d (gives dw), a g, an r and a z (give no dw), without SE then with
  d <- data.frame(study_id = letters[1:4], user_es_original_measure_crude = c("d", "g", "r", "z"),
                  user_es_crude = c(0.5, 0.5, 0.3, 0.31), n_exp = 40, n_nexp = 45)
  rec <- attr(.c2_conv(d, "dw"), "user_no_se")
  expect_identical(rec$reason, c("within_measure", "unreachable", "unreachable", "unreachable"))
  expect_identical(rec$needs, c("user_se_crude", NA, NA, NA))
  d$user_se_crude <- 0.2
  rec_se <- attr(.c2_conv(d, "dw"), "user_no_se")
  # the same reasons with the standard error, and the SE gives the d its dw (0.5, SE 0.2)
  expect_identical(rec_se$reason, c(NA, "unreachable", "unreachable", "unreachable"))
  expect_equal(.c2_summ(d, "dw")$es_crude[1], 0.5)
  # under mdw no d, g, r or z gives the measure; under gw a g does
  rec <- attr(.c2_conv(d[, setdiff(names(d), "user_se_crude")], "mdw"), "user_no_se")
  expect_identical(rec$reason, rep("unreachable", 4))
  rec <- attr(.c2_conv(d[, setdiff(names(d), "user_se_crude")], "gw"), "user_no_se")
  expect_identical(rec$reason, c("unreachable", "within_measure", "unreachable", "unreachable"))
})

test_that("jH-08 (H-C6-4): the user routes say that sd_iv and unit_increase_iv are not read under another formula than mathur", {
  # a user r under d with sd_iv and the default formula: warned, the d unchanged
  w <- .c2_warn(x <- es_from_user_crude("r", 0.3, 0.09, user_es_target_measure_crude = "d",
                                         n_sample = 100, sd_iv = 3))
  expect_true(any(grepl("'sd_iv' is read only under cor_to_smd = \"mathur\"", w, fixed = TRUE)))
  x0 <- .c2_q(es_from_user_crude("r", 0.3, 0.09, user_es_target_measure_crude = "d", n_sample = 100))
  expect_equal(x[, c("d", "d_se")], x0[, c("d", "d_se")])
  # the same on the adjusted route, for unit_increase_iv, and for a z
  w <- .c2_warn(es_from_user_adj("z", 0.31, 0.1, user_es_target_measure_adj = "d", n_sample = 100,
                                 unit_increase_iv = 1))
  expect_true(any(grepl("'unit_increase_iv' is read only under cor_to_smd = \"mathur\"", w, fixed = TRUE)))
  # under mathur no such warning
  w <- .c2_warn(es_from_user_crude("r", 0.3, 0.09, user_es_target_measure_crude = "d", n_sample = 100,
                                   sd_iv = 3, unit_increase_iv = 1, cor_to_smd = "mathur"))
  expect_false(any(grepl("read only under cor_to_smd", w, fixed = TRUE)))
  # through convert_df(): only the row whose value is read as a correlation, named as a row of the
  # data; a d, a row without a value and a z under mathur say nothing
  d <- data.frame(study_id = letters[1:4], user_es_original_measure_crude = c("d", "r", NA, "z"),
                  user_es_crude = c(0.5, 0.3, NA, 0.31), user_se_crude = c(0.2, 0.09, NA, 0.1),
                  n_sample = 100, sd_iv = 3, cor_to_smd = c(NA, NA, NA, "mathur"), unit_increase_iv = c(NA, NA, NA, 1))
  w <- .c2_warn(convert_df(d, measure = "d", verbose = FALSE))
  hit <- grep("read only under cor_to_smd", w, value = TRUE, fixed = TRUE)
  expect_length(hit, 1)
  expect_match(hit, "the value given on row 2 is not used", fixed = TRUE)
})

test_that("Q-C2-5 / Q-C6-1: es_from_cohen_d_adj() reads an omitted n_cov_ancova as 0, as the ANCOVA routes do", {
  # the call without the count and the call with 0 give the same g and interval
  a <- es_from_cohen_d_adj(0.5, cov_outcome_r = 0.3, n_exp = 20, n_nexp = 22)
  b <- es_from_cohen_d_adj(0.5, n_cov_ancova = 0, cov_outcome_r = 0.3, n_exp = 20, n_nexp = 22)
  expect_equal(a[, c("d", "d_se", "g", "g_se", "g_ci_lo", "g_ci_up")],
               b[, c("d", "d_se", "g", "g_se", "g_ci_lo", "g_ci_up")])
  # the sister route of C6 reads it so too: J(20 + 22 - 2) = J(40)
  expect_equal(a$g, 0.5 * .c2_J(40), tolerance = 1e-9)
})
