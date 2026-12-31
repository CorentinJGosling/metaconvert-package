# Decisions of the maintainer of 2026-11-16 on the questions the correction round of the audit of the
# diff 0e78fae..0222fd2 left open (Q-C2-1, Q-C3-1, Q-C1-4, Q-C6-1, Q-C6-2). Expected values are computed
# independently (by hand, or the same row entered the other way). Every block fails on the tree before
# these decisions.
skip_on_cran()

.dec_q <- function(e) suppressWarnings(suppressMessages(e))
.dec_summ <- function(d, m, ...) {
  s <- NULL
  invisible(capture.output(
    s <- .dec_q(summary(.dec_q(convert_df(d, measure = m, verbose = FALSE, ...)), flags = TRUE))))
  s
}
.dec_warn <- function(e) {
  w <- character(0)
  withCallingHandlers(suppressMessages(e), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  w
}

test_that("Q-C2-1: an adjusted g with its SE and no residual df gives no estimate under g, like the adjusted d under d", {
  d <- data.frame(study_id = c("a", "b"), user_es_adj = 0.5, user_se_adj = 0.2,
                  user_es_original_measure_adj = c("d", "g"), n_exp = 10, n_nexp = 10,
                  n_cov_ancova = 18, cov_outcome_r = 0.4)
  # N - 2 - q = 10 + 10 - 2 - 18 = 0: neither value can come from such a model
  o <- .dec_q(convert_df(d, measure = "g", verbose = FALSE))
  s <- NULL
  invisible(capture.output(s <- .dec_q(summary(o, flags = TRUE))))
  expect_true(all(is.na(s$es_adjusted)))
  expect_match(s$flags_adjusted[2], paste0(
    "[INFO] 'user_es_adj' entered as 'g' has a usable standard error or interval but gives no ",
    "effect size: 'n_cov_ancova' = 18 leaves no residual degrees of freedom (n_exp + n_nexp - 2 - ",
    "n_cov_ancova = 0)"), fixed = TRUE)
  rec <- attr(o, "user_no_se")
  rec <- rec[rec$scope == "adjusted" & rec$row == 2, ]
  expect_identical(rec$reason, "no_residual_df")
  expect_false(rec$estimate)
  # the route says it once, and no longer speaks of a d nobody asked for
  w <- .dec_warn(u <- es_from_user_adj("g", 0.5, 0.2, user_es_target_measure_adj = "g",
                                       n_exp = 10, n_nexp = 10, n_cov_ancova = 18))
  expect_true(is.na(u$g))
  expect_true(any(grepl("adjusted g value(s) give no effect size: 'n_cov_ancova'", w, fixed = TRUE)))
  expect_false(any(grepl("Hedges' correction is undefined", w, fixed = TRUE)))
  # a negative covariate count is no count either
  expect_true(is.na(.dec_q(es_from_user_adj("g", 0.5, 0.2, user_es_target_measure_adj = "g",
                                            n_exp = 10, n_nexp = 10, n_cov_ancova = -2))$g))
  # one residual df left (q = 17): the g of the study is kept with its SE
  s1 <- .dec_summ(transform(d, n_cov_ancova = 17), "g")
  expect_equal(c(s1$es_adjusted[2], s1$se_adjusted[2]), c(0.5, 0.2), tolerance = 1e-12)
})

test_that("Q-C3-1: an arm drawn from its two valid cells confirms the margins like an arm entered", {
  # cells -12 / 20 (exposed) and 8 / 42 (non-exposed), n_exp = 32 entered, n_nexp blank (8 + 42 = 50),
  # margins 20 / 62 entered: 20 + 62 = 32 + 50
  d <- data.frame(study_id = "s1", or = 0.5, logor_se = 0.4, n_cases_exp = -12, n_controls_exp = 20,
                  n_cases_nexp = 8, n_controls_nexp = 42, n_exp = 32, n_cases = 20, n_controls = 62)
  s <- .dec_summ(d, "rr")
  typed <- .dec_summ(transform(d, n_nexp = 50), "rr")
  expect_false(is.na(typed$es_crude))
  expect_equal(c(s$es_crude, s$se_crude), c(typed$es_crude, typed$se_crude), tolerance = 1e-12)
  expect_false(grepl("'n_cases' and 'n_controls' set to missing", s$flags_crude, fixed = TRUE))
  # margins that the two arms do not confirm are still set to missing (20 + 70 against 32 + 50)
  s3 <- .dec_summ(transform(d, n_controls = 70), "rr")
  expect_true(is.na(s3$es_crude))
  expect_match(s3$flags_crude, "'n_cases' and 'n_controls' set to missing", fixed = TRUE)
})

test_that("Q-C1-4: an odds ratio alone reads the missing margin from n_sample for its imputed standard error", {
  both <- .dec_q(es_from_or(or = 2, n_cases = 60, n_controls = 104))
  expect_true(is.finite(both$logor_se))
  # 164 - 60 = 104 controls, 164 - 104 = 60 cases: the same row entered three ways
  expect_equal(.dec_q(es_from_or(or = 2, n_sample = 164, n_cases = 60))$logor_se, both$logor_se, tolerance = 1e-12)
  expect_equal(.dec_q(es_from_or(or = 2, n_sample = 164, n_controls = 104))$logor_se, both$logor_se, tolerance = 1e-12)
  # with one group size too the table is identified: its Woolf standard error, solved by hand
  # (a exposed cases of 100, 60 - a non-exposed cases of 64, odds ratio 2)
  f <- function(a) (a / (100 - a)) / ((60 - a) / (4 + a)) - 2
  a11 <- uniroot(f, c(1, 59), tol = 1e-13)$root
  woolf <- sqrt(1 / a11 + 1 / (100 - a11) + 1 / (60 - a11) + 1 / (4 + a11))
  expect_equal(.dec_q(es_from_or(or = 2, n_sample = 164, n_exp = 100, n_cases = 60))$logor_se, woolf, tolerance = 1e-6)
  # through convert_df() the row had no estimate
  s <- .dec_summ(data.frame(study_id = "a", or = 2, n_sample = 164, n_cases = 60), "or")
  expect_equal(c(s$es_crude, s$se_crude), c(2, both$logor_se), tolerance = 1e-9)
  # a total that leaves no control gives no margin
  expect_true(is.na(.dec_q(es_from_or(or = 2, n_sample = 60, n_cases = 60))$logor_se))
})

test_that("Q-C6-1: a covariate count passed as NA reads as 0, like an omitted one, on every route that takes it", {
  ns <- asNamespace("metaConvert")
  fns <- Filter(function(f) {
    fn <- get(f, envir = ns)
    is.function(fn) && "n_cov_ancova" %in% names(formals(fn))
  }, sort(getNamespaceExports("metaConvert")))
  fns <- setdiff(fns, c("es_from_user_adj", "convert_df"))
  expect_gte(length(fns), 16)
  pool <- list(
    ancova_t = 2, ancova_f = 4, ancova_t_pval = 0.05, ancova_f_pval = 0.05, etasq_adj = 0.1,
    ancova_md = 4, ancova_md_sd = 2, ancova_md_se = 0.6, ancova_md_ci_lo = 2.8, ancova_md_ci_up = 5.2,
    ancova_md_pval = 0.001, ancova_mean_exp = 25, ancova_mean_nexp = 21, ancova_mean_sd_exp = 5,
    ancova_mean_sd_nexp = 6, ancova_mean_se_exp = 1.1, ancova_mean_se_nexp = 1.3,
    ancova_mean_ci_lo_exp = 22.7, ancova_mean_ci_up_exp = 27.3, ancova_mean_ci_lo_nexp = 18.3,
    ancova_mean_ci_up_nexp = 23.7, ancova_mean_pre_exp = 20, ancova_mean_pre_nexp = 20,
    ancova_mean_pre_ci_lo_exp = 17.7, ancova_mean_pre_ci_up_exp = 22.3, ancova_mean_pre_ci_lo_nexp = 17.3,
    ancova_mean_pre_ci_up_nexp = 22.7, ancova_mean_sd_pooled = 5.5, mean_sd_pooled = 6, mean_sd_exp = 6,
    mean_sd_nexp = 6.5, cohen_d_adj = 0.5,
    plot_ancova_mean_exp = 25, plot_ancova_mean_nexp = 21, plot_ancova_mean_sd_lo_exp = 20,
    plot_ancova_mean_sd_lo_nexp = 15, cov_outcome_r = 0.4, n_exp = 20, n_nexp = 22)
  for (f in fns) {
    fn <- get(f, envir = ns)
    args <- pool[intersect(names(formals(fn)), names(pool))]
    omitted <- .dec_q(do.call(fn, args))
    expect_true(is.finite(omitted$g), info = f)
    expect_equal(.dec_q(do.call(fn, c(args, list(n_cov_ancova = NA)))), omitted, info = f)
    expect_equal(.dec_q(do.call(fn, c(args, list(n_cov_ancova = 0)))), omitted, info = f)
  }
  # in a vector, the NA element alone reads as 0
  v <- .dec_q(es_from_ancova_t(ancova_t = c(2, 2), cov_outcome_r = 0.2, n_cov_ancova = c(NA, 3),
                               n_exp = 20, n_nexp = 20))
  expect_equal(v$g[1], .dec_q(es_from_ancova_t(ancova_t = 2, cov_outcome_r = 0.2, n_cov_ancova = 0,
                                              n_exp = 20, n_nexp = 20))$g, tolerance = 1e-12)
  expect_equal(v$g[2], .dec_q(es_from_ancova_t(ancova_t = 2, cov_outcome_r = 0.2, n_cov_ancova = 3,
                                              n_exp = 20, n_nexp = 20))$g, tolerance = 1e-12)
})

test_that("Q-C6-2: the four adjusted mean-difference routes give the mean difference without cov_outcome_r", {
  base <- list(ancova_md = 4, n_cov_ancova = 2, n_exp = 20, n_nexp = 22)
  calls <- list(
    list(fn = es_from_ancova_md_sd, extra = list(ancova_md_sd = 2), se = 2 * sqrt(1 / 20 + 1 / 22)),
    list(fn = es_from_ancova_md_se, extra = list(ancova_md_se = 0.6), se = 0.6),
    # residual df 20 + 22 - 2 - 2 = 38
    list(fn = es_from_ancova_md_ci, extra = list(ancova_md_ci_lo = 2.8, ancova_md_ci_up = 5.2),
         se = 2.4 / (2 * qt(0.975, 38))),
    list(fn = es_from_ancova_md_pval, extra = list(ancova_md_pval = 0.001),
         se = 4 / qt(0.0005, 38, lower.tail = FALSE)))
  for (k in calls) {
    args <- c(base, k$extra)
    omitted <- .dec_q(do.call(k$fn, args))
    expect_equal(omitted$md, 4)
    expect_equal(omitted$md_se, k$se, tolerance = 1e-9)
    # the correlation serves the d only, which stays missing without it
    expect_true(is.na(omitted$d))
    expect_equal(omitted, .dec_q(do.call(k$fn, c(args, list(cov_outcome_r = NA)))))
  }
})
