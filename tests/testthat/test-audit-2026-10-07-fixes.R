# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

## Pre-release audit of 2026-10-07: one block per defect fixed. Every expected value is
## independent of the code under test (a separate call on one row, metafor, a hand
## formula, or the same study entered another way). Each block fails on the tree as it
## stood before the audit.

# --- recycling: a scalar effect beside vector sample sizes --------------------------------
.same_rows <- function(vec_call, one_call, cols) {
  for (v in intersect(cols, intersect(names(vec_call), names(one_call)))) {
    expect_equal(vec_call[[v]], one_call[[v]], tolerance = 1e-12, info = v)
  }
}
.smd_cols <- c("d", "d_se", "d_ci_lo", "d_ci_up", "g", "g_se", "r", "r_se", "z", "z_se",
               "logor", "logor_se", "md", "md_se")

test_that("a scalar effect beside vector sample sizes is recycled, not paired with row 1's SE", {
  n1 <- c(10, 20); n2 <- c(12, 24)
  two <- function(f) do.call(rbind, lapply(1:2, f))
  .same_rows(es_from_md_sd(2, 2, n_exp = n1, n_nexp = n2),
             two(function(i) es_from_md_sd(2, 2, n_exp = n1[i], n_nexp = n2[i])), .smd_cols)
  .same_rows(es_from_means_sd_pooled(12, 10, 2, n_exp = n1, n_nexp = n2),
             two(function(i) es_from_means_sd_pooled(12, 10, 2, n_exp = n1[i], n_nexp = n2[i])),
             .smd_cols)
  .same_rows(es_from_ancova_md_sd(2, 2, 0.5, 1, n_exp = n1, n_nexp = n2),
             two(function(i) es_from_ancova_md_sd(2, 2, 0.5, 1, n_exp = n1[i], n_nexp = n2[i])),
             .smd_cols)
  .same_rows(es_from_ancova_means_sd_pooled_adj(12, 10, 2, 0.5, 1, n_exp = n1, n_nexp = n2),
             two(function(i) es_from_ancova_means_sd_pooled_adj(12, 10, 2, 0.5, 1,
                                                                 n_exp = n1[i], n_nexp = n2[i])),
             .smd_cols)
  .same_rows(es_from_pt_bis_r(0.3, n_exp = n1, n_nexp = n2),
             two(function(i) es_from_pt_bis_r(0.3, n_exp = n1[i], n_nexp = n2[i])), .smd_cols)
  .same_rows(es_from_linreg_t(2.5, n_sample = n1 + n2, n_covariates = 1, n_exp = n1, n_nexp = n2),
             two(function(i) es_from_linreg_t(2.5, n_sample = n1[i] + n2[i], n_covariates = 1,
                                              n_exp = n1[i], n_nexp = n2[i])), .smd_cols)
  # these three used to stop with an error naming an argument the user never passed
  .same_rows(es_from_cohen_d(0.5, n_exp = n1, n_nexp = n2),
             two(function(i) es_from_cohen_d(0.5, n_exp = n1[i], n_nexp = n2[i])), .smd_cols)
  .same_rows(es_from_hedges_g(0.5, n_exp = n1, n_nexp = n2),
             two(function(i) es_from_hedges_g(0.5, n_exp = n1[i], n_nexp = n2[i])), .smd_cols)
  .same_rows(es_from_cohen_d_adj(0.5, n_cov_ancova = 1, cov_outcome_r = 0.4, n_exp = n1, n_nexp = n2),
             two(function(i) es_from_cohen_d_adj(0.5, n_cov_ancova = 1, cov_outcome_r = 0.4,
                                                 n_exp = n1[i], n_nexp = n2[i])), .smd_cols)
  .same_rows(es_from_2x2_sum(5, n1, 3, n2),
             two(function(i) es_from_2x2_sum(5, n1[i], 3, n2[i])),
             c("logor", "logor_se", "logrr", "logrr_se", "rd", "rd_se"))
  # vector means beside one SD used to stop with a data.frame error
  .same_rows(es_variab_from_means_sd(c(10, 20), c(12, 25), 2, 3, 20, 20),
             two(function(i) es_variab_from_means_sd(c(10, 20)[i], c(12, 25)[i], 2, 3, 20, 20)),
             c("logvr", "logvr_se", "logcvr", "logcvr_se"))
})

# --- pre/post: a d without variance must not lend r, z and logOR the two-group SE -----------
test_that("|r_pre_post| = 1 leaves r, z and logOR without a standard error", {
  x <- es_from_means_sd_pre_post(10, 14, 4, 4.5, 10.5, 11, 4, 4.2, 30, 30,
                                 r_pre_post_exp = 1, r_pre_post_nexp = 1,
                                 pre_post_to_smd = "bonett")
  expect_false(is.na(x$d))
  expect_true(is.na(x$d_se))
  expect_true(all(is.na(c(x$r_se, x$z_se, x$logor_se, x$r_ci_lo, x$logor_ci_up))))
  dat <- data.frame(study_id = "s1", n_exp = 30, n_nexp = 30, mean_pre_exp = 10, mean_exp = 14,
                    mean_pre_sd_exp = 4, mean_sd_exp = 4.5, mean_pre_nexp = 10.5, mean_nexp = 11,
                    mean_pre_sd_nexp = 4, mean_sd_nexp = 4.2, r_pre_post_exp = 1, r_pre_post_nexp = 1)
  s <- suppressWarnings(suppressMessages(summary(
    convert_df(dat, measure = "r", verbose = FALSE), flags = FALSE)))
  # the pre/post route has no SE to offer, so the endpoint means are selected, as for g
  expect_identical(s$info_used_crude, "means_sd")
})

# --- bounded statistics on a direct call ----------------------------------------------------
test_that("|cov_outcome_r| >= 1, a negative F and eta-squared >= 1 give NA, not 0, Inf or NaN", {
  a <- es_from_ancova_t(ancova_t = 2, cov_outcome_r = 1, n_cov_ancova = 1, n_exp = 20, n_nexp = 20)
  expect_true(is.na(a$d) && is.na(a$d_se))
  b <- es_from_ancova_md_sd(2, 2, cov_outcome_r = -1, n_cov_ancova = 1, n_exp = 20, n_nexp = 20)
  expect_true(is.na(b$d_se))
  expect_true(is.na(es_from_cohen_d_adj(0.5, 1, cov_outcome_r = 1.2, n_exp = 20, n_nexp = 20)$d_se))
  expect_true(is.na(suppressWarnings(es_from_anova_f(-2, 20, 20))$d))
  expect_true(is.na(suppressWarnings(es_from_ancova_f(-2, 0.3, 1, 20, 20))$d))
  expect_true(is.na(es_from_etasq(1, 20, 20)$d))
  expect_true(is.na(es_from_etasq(1.3, 20, 20)$d))
  expect_true(is.na(es_from_etasq_adj(1, 20, 20, 1, 0.3)$d))
  # under correct_inputs = FALSE the value used to reach the routes: d = 0 with SE = 0
  dat <- data.frame(study_id = "a", ancova_t = 2, cov_outcome_r = 1, n_cov_ancova = 1,
                    n_exp = 20, n_nexp = 20)
  s <- suppressWarnings(suppressMessages(summary(
    convert_df(dat, measure = "d", correct_inputs = FALSE, verbose = FALSE), flags = FALSE)))
  expect_true(is.na(s$se_adjusted) || s$se_adjusted > 0)
})

test_that("the ANCOVA means routes refuse a negative SD or SE and read a transposed CI", {
  base <- es_from_ancova_means_sd(20, 20, 12, 10, 3, 3, cov_outcome_r = 0.5, n_cov_ancova = 1)
  neg <- es_from_ancova_means_sd(20, 20, 12, 10, -3, 3, cov_outcome_r = 0.5, n_cov_ancova = 1)
  expect_false(is.na(base$d))
  expect_true(is.na(neg$d))
  se_neg <- es_from_ancova_means_se(n_exp = 20, n_nexp = 20, ancova_mean_exp = 12,
                                    ancova_mean_nexp = 10, ancova_mean_se_exp = -0.6,
                                    ancova_mean_se_nexp = 0.6, cov_outcome_r = 0.5,
                                    n_cov_ancova = 1)
  expect_true(is.na(se_neg$d))
  ok <- es_from_ancova_means_ci(20, 20, 12, 10.7, 13.3, 10, 8.7, 11.3,
                                cov_outcome_r = 0.5, n_cov_ancova = 1)
  swapped <- es_from_ancova_means_ci(20, 20, 12, 13.3, 10.7, 10, 11.3, 8.7,
                                     cov_outcome_r = 0.5, n_cov_ancova = 1)
  expect_equal(swapped$d_se, ok$d_se, tolerance = 1e-12)
})

# --- lnCVR needs positive means -------------------------------------------------------------
test_that("lnCVR is NA for non-positive means, as metafor's CVR", {
  x <- es_variab_from_means_sd(mean_exp = c(2, -2, 0, -2), mean_nexp = c(3, 3, 3, -3),
                               mean_sd_exp = 1, mean_sd_nexp = 1.5, n_exp = 20, n_nexp = 22)
  ref <- suppressWarnings(metafor::escalc("CVR", m1i = c(2, -2, 0, -2), m2i = c(3, 3, 3, -3),
                                          sd1i = rep(1, 4), sd2i = rep(1.5, 4),
                                          n1i = rep(20, 4), n2i = rep(22, 4)))
  expect_identical(is.na(x$logcvr), is.na(as.numeric(ref$yi)))
  expect_true(is.finite(x$logcvr[1]))
  expect_true(all(is.na(x$logcvr[2:4])))
  expect_true(all(is.na(x$logcvr_se[2:4])))
  expect_false(any(is.na(x$logvr)))
})

# --- correlations at the boundary and with n_sample <= 3 --------------------------------------
test_that("a correlation of +-1, or one from 3 participants or fewer, has no standard error", {
  p <- es_from_pearson_r(pearson_r = c(1, -1, 0.4), n_sample = c(50, 50, 3))
  expect_equal(p$r, c(1, -1, 0.4))
  expect_true(all(is.na(p$r_se)))
  expect_true(all(is.na(p$z_se)))
  expect_true(all(is.na(p$z[1:2])))
  expect_true(all(is.na(p$d_se)))
  s <- es_from_spearman_rho(spearman_r = 1, n_sample = 50)
  expect_equal(s$r, 1)
  expect_true(is.na(s$r_se) && is.na(s$z_se))
  z <- es_from_fisher_z(fisher_z = atanh(0.5), n_sample = 2)
  expect_true(is.na(z$r_se) && is.na(z$z_se))
})

# --- es_from_or(): three margins identify the table ------------------------------------------
test_that("es_from_or() uses the Woolf SE when n_cases, n_controls and one arm are known", {
  four <- es_from_or(or = 2, n_cases = 60, n_controls = 140, n_exp = 100, n_nexp = 100)
  three <- es_from_or(or = 2, n_cases = 60, n_controls = 140, n_exp = 100)
  expect_equal(three$logor_se, four$logor_se, tolerance = 1e-10)
})

# --- or_to_rr = "dipietrantonj": NA, not NaN --------------------------------------------------
test_that("an unreconstructable dipietrantonj table returns NA, not NaN", {
  x <- suppressWarnings(suppressMessages(es_from_or_ci(
    or = 2.5, or_ci_lo = 1.4, or_ci_up = 4.46, n_exp = 40, n_nexp = 60, n_cases = 30,
    n_controls = 70, n_sample = 100, baseline_risk = 0.25, or_to_rr = "dipietrantonj")))
  expect_true(is.na(x$logrr))
  expect_false(any(is.nan(c(x$logrr, x$logrr_se))))
})

# --- small_margin_prop outside (0, 0.5] ------------------------------------------------------
test_that("an out-of-range small_margin_prop is treated as missing", {
  derived <- es_from_or_se(or = 2, logor_se = 0.3, n_exp = 50, n_nexp = 50, n_cases = 30,
                           n_controls = 70, n_sample = 100, or_to_cor = "bonett")
  bad <- es_from_or_se(or = 2, logor_se = 0.3, n_exp = 50, n_nexp = 50, n_cases = 30,
                       n_controls = 70, n_sample = 100, small_margin_prop = 0.7,
                       or_to_cor = "bonett")
  expect_equal(bad$r, derived$r, tolerance = 1e-12)
})

# --- SDC levels -------------------------------------------------------------------------------
test_that("compute_sdc() and es_from_sdc() read the MDC67 and labelled levels alike", {
  expect_equal(compute_sdc(sem = 2, level = 0.67)$sdc, 2 * sqrt(2), tolerance = 1e-12)
  ref <- es_from_sdc(sdc = 6, sdc_level = 90, n_sample = 100)
  lab <- es_from_sdc(sdc = 6, sdc_level = "MDC90", n_sample = 100)
  pct <- es_from_sdc(sdc = 6, sdc_level = "90%", n_sample = 100)
  expect_equal(lab$sem, ref$sem, tolerance = 1e-12)
  expect_equal(pct$sem, ref$sem, tolerance = 1e-12)
  expect_warning(bad <- es_from_sdc(sdc = 6, sdc_level = "unknown", n_sample = 100), "sdc_level")
  expect_true(is.na(bad$sem))
})

# --- reliability_caliper(): values without a cluster id --------------------------------------
test_that("reliability_caliper() treats a value without a cluster id as its own cluster", {
  set.seed(4)
  x <- round(runif(60, 0.62, 0.98), 2)
  cl <- rep(c(paste0("p", 1:20), NA), length.out = 60)
  r <- suppressWarnings(reliability_caliper(x, cutoffs = 0.80, cluster = cl, n_boot = 50))
  expect_equal(r$n_clusters, 20 + sum(is.na(cl)))
})

# --- summary(): the default hierarchy is not checked against the measure's routes ----------
test_that("es_selected = 'minimum'/'maximum' works for measures without SMD routes", {
  for (sel in c("minimum", "maximum")) {
    res <- suppressWarnings(suppressMessages(
      convert_df(df.psychom, measure = "alpha", es_selected = sel, verbose = FALSE)))
    expect_no_error(suppressWarnings(suppressMessages(summary(res))))
  }
  res <- suppressWarnings(suppressMessages(
    convert_df(df.psychom, measure = "alpha", es_selected = "hierarchy", verbose = FALSE)))
  expect_no_error(suppressWarnings(suppressMessages(summary(res))))
  # a hierarchy the user wrote is still checked
  res <- suppressWarnings(suppressMessages(
    convert_df(df.psychom, measure = "alpha", es_selected = "hierarchy",
               hierarchy = "cronbach_alpha > nonexistent_route", verbose = FALSE)))
  expect_error(suppressWarnings(suppressMessages(summary(res))), "nonexistent_route")
})

# --- convert_df(): q = 0 is filled before the cohen_d_adj route runs -------------------------
test_that("a missing n_cov_ancova reaches es_from_cohen_d_adj() as q = 0", {
  dat <- data.frame(study_id = "s", cohen_d_adj = 0.45, cov_outcome_r = 0.5,
                    n_exp = 40, n_nexp = 38)
  ref <- dat; ref$n_cov_ancova <- 0
  dat$n_cov_ancova <- NA_real_
  s <- suppressWarnings(suppressMessages(summary(convert_df(dat, measure = "g", verbose = FALSE))))
  s0 <- suppressWarnings(suppressMessages(summary(convert_df(ref, measure = "g", verbose = FALSE))))
  expect_false(is.na(s$es_adjusted))
  expect_equal(s$es_adjusted, s0$es_adjusted, tolerance = 1e-12)
  expect_equal(s$es_ci_lo_adjusted, s0$es_ci_lo_adjusted, tolerance = 1e-12)
})

# --- pool_arms() --------------------------------------------------------------------------------
test_that("pool_arms(method = 'pool') pools arms given as proportions", {
  dat <- data.frame(study_id = c("s", "s"), pool_side = c("exp", "exp"),
                    prop_cases_exp = c(0.2, 1 / 3), n_exp = c(50, 60),
                    prop_cases_nexp = c(0.1, 0.1), n_nexp = c(40, 40))
  p <- suppressWarnings(pool_arms(dat, study_id = "study_id", pool_side = "pool_side", method = "pool"))
  expect_equal(p$prop_cases_exp, (0.2 * 50 + 60 / 3) / 110, tolerance = 1e-12)
  expect_equal(p$n_exp, 110)
})

test_that("pool_arms(method = 'pool') names a dropped pooled SD in its warning", {
  dat <- data.frame(study_id = c("s", "s"), pool_side = c("exp", "exp"),
                    mean_exp = c(10, 12), mean_nexp = c(8, 8), mean_sd_pooled = c(3, 3.2),
                    n_exp = c(20, 25), n_nexp = c(30, 30))
  expect_warning(pool_arms(dat, study_id = "study_id", pool_side = "pool_side", method = "pool"), "mean_sd_pooled")
})

test_that("pool_arms(method = 'split') drops statistics whose conversion reads the group sizes", {
  dat <- data.frame(study_id = c("s", "s"), pool_side = c("exp", "exp"),
                    pt_bis_r = c(0.3, 0.35), etasq = c(0.08, 0.1), n_exp = c(30, 25),
                    n_nexp = c(28, 28))
  expect_warning(sp <- pool_arms(dat, study_id = "study_id", pool_side = "pool_side", method = "split"), "pt_bis_r")
  expect_true(all(is.na(sp$pt_bis_r)))
  expect_true(all(is.na(sp$etasq)))
})

# --- convert_df(verbose = FALSE) silences the routes' own notes ------------------------------
test_that("verbose = FALSE silences the bonett-to-digby note", {
  dat <- data.frame(study_id = "s", or = 2, or_ci_lo = 1.1, or_ci_up = 3.6)
  msgs <- character(0)
  invisible(withCallingHandlers(
    suppressWarnings(convert_df(dat, measure = "r", verbose = FALSE)),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }))
  expect_false(any(grepl("digby", msgs)))
  # a direct call still says it
  expect_message(es_from_or_se(or = 2, logor_se = 0.2, n_exp = 50, n_nexp = 50,
                               or_to_cor = "bonett"), "digby")
})

# --- aggregate_df() -----------------------------------------------------------------------------
test_that("aggregate_df() drops a row with a missing es or se whatever na.rm, with one warning", {
  dat <- data.frame(id = c("A", "A", "B", "B"), es = c(NA, 0.5, 0.2, 0.4),
                    se = c(0.1, 0.2, 0.15, 0.15))
  for (narm in c(TRUE, FALSE)) {
    expect_warning(a <- aggregate_df(dat, dependence = "subgroups", agg_fact = "id",
                                     na.rm = narm), "missing")
    expect_equal(a$es[a$id == "A"], 0.5)
    expect_equal(a$se[a$id == "A"], 0.2)
  }
})

test_that("aggregate_df() keeps a numeric cluster id numeric", {
  dat <- data.frame(study_id = c(10, 10, 2, 3, 3), es = c(.2, .4, .1, .5, .3),
                    se = c(.1, .2, .15, .1, .12))
  a <- aggregate_df(dat, agg_fact = "study_id")
  expect_true(is.numeric(a$study_id))
  expect_setequal(a$study_id, c(10, 2, 3))
})

# --- text the code shows users ------------------------------------------------------------------
test_that("the odds-ratio and user-input columns of the extraction sheet are described correctly", {
  sh <- suppressMessages(data_extraction_sheet(measure = "or", extension = "data.frame"))
  expect_match(sh$or_ci_lo[1], "odds ratio")
  expect_match(sh$or_ci_up[1], "odds ratio")
  expect_match(sh$logor_ci_up[1], "log odds ratio")
  # reverse_or_pval is gone (QH9 of the broad audit of 59f8bb0, 2026-11-22): the p-value of the OR names
  # the flag of the odds ratio, and nothing in it mentions a d
  expect_false("reverse_or_pval" %in% names(sh))
  expect_match(sh$or_pval[1], "'reverse_or'", fixed = TRUE)
  expect_false(grepl("cohen_d", sh$or_pval[1]))
  hr <- suppressMessages(data_extraction_sheet(measure = "hr", extension = "data.frame"))
  expect_match(hr$user_se_crude[1], "logarithm")
  expect_match(hr$user_es_crude[1], "control risk minus exposed risk")
})

test_that("print() takes a digits argument", {
  res <- suppressWarnings(suppressMessages(convert_df(df.short, measure = "g", verbose = FALSE)))
  expect_no_error(capture.output(suppressMessages(print(res, digits = 2))))
})

test_that("es_formulas() varies sem_df and sem_to_es for an SEM object", {
  d <- data.frame(study_id = c("a", "b"), scale_sd = c(10, 12), cronbach_alpha = c(.85, .9),
                  n_items = 10, n_sample = c(120, 80), sem_basis = "internal_consistency")
  res <- suppressWarnings(suppressMessages(convert_df(d, measure = "sem", verbose = FALSE)))
  f <- es_formulas(res, verbose = FALSE)
  expect_true(all(c("sem_df", "sem_to_es") %in% f$parameter))
})

test_that("see_input_data() describes every row and matches measure codes exactly", {
  all <- see_input_data(measure = "all", type_of_measure = "natural+converted")
  expect_false(anyNA(all$name_input_data))
  rr <- see_input_data(measure = "rr", type_of_measure = "natural+converted")
  expect_false(any(c("cases_time", "pearson_r") %in% rr$hierarch_name))
  nnt <- see_input_data(measure = "nnt", type_of_measure = "natural+converted")
  expect_true(all(c("chisq", "chisq_pval", "phi", "cases_time") %in% nnt$hierarch_name))
})

test_that("guidance names one complete set of variance inputs, and only routes that give the measure", {
  a <- data.frame(study_id = "a", cronbach_alpha = 0.85, n_sample = 120)
  s <- suppressWarnings(suppressMessages(summary(convert_df(a, measure = "alpha", verbose = FALSE),
                                                 guidance = TRUE)))
  g <- s$es_guidance_crude
  expect_match(g, "only add 'n_items'$")
  t_only <- data.frame(study_id = "t", student_t = 2.1, n_exp = 20, n_nexp = 22)
  s <- suppressWarnings(suppressMessages(summary(convert_df(t_only, measure = "md", verbose = FALSE),
                                                 guidance = TRUE)))
  expect_false(grepl("Student", s$es_guidance_crude))
})

test_that("the summary banner names the ratio, not its log, when exp = TRUE", {
  d <- data.frame(study_id = "s", or = 2, logor_se = 0.3)
  res <- suppressWarnings(suppressMessages(convert_df(d, measure = "or", verbose = FALSE)))
  msgs <- character(0)
  invisible(withCallingHandlers(summary(res),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }))
  banner <- paste(msgs, collapse = "\n")
  expect_match(banner, "Measure: Odds ratio")
  expect_false(grepl("log(OR)", banner, fixed = TRUE))
})

test_that("the direction warning covers unsigned inputs only", {
  tp <- data.frame(study_id = "s", student_t_pval = 0.03, n_exp = 20, n_nexp = 22)
  expect_warning(convert_df(tp, measure = "d"), "reverse_")
  op <- data.frame(study_id = "s", or = 2, or_pval = 0.03, n_exp = 50, n_nexp = 50)
  w <- character(0)
  invisible(withCallingHandlers(suppressMessages(convert_df(op, measure = "or")),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }))
  expect_false(any(grepl("reverse_", w)))
})

# --- quality checks ------------------------------------------------------------------------------
.flags_of <- function(d, ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, verbose = FALSE, ...), flags = TRUE)))
  s
}

test_that("the minimum-NNT check does not call a continuity-corrected zero-cell table invalid", {
  d <- data.frame(study_id = "z", n_cases_exp = 0, n_exp = 1000, n_cases_nexp = 2, n_nexp = 20,
                  baseline_risk = 0.1)
  s <- .flags_of(d, measure = "nnt")
  expect_false(grepl("Minimum possible NNT", s$flags_crude))
  pt <- data.frame(study_id = "p", n_cases_exp = 0, time_exp = 200, n_cases_nexp = 10,
                   time_nexp = 100)
  s <- .flags_of(pt, measure = "nnt")
  expect_false(grepl("Minimum possible", s$flags_crude))
})

test_that("an alpha of exactly 1 with a reported SE on the raw scale is said to be pooled", {
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(1, 0.85),
                  cronbach_alpha_se = c(0.002, 0.02), n_sample = 200, n_items = 10)
  s <- .flags_of(d, measure = "alpha", alpha_to_es = "raw")
  f <- s$flags_crude[s$study_id == "a"]
  expect_match(f, "enters the pool")
  expect_false(grepl("drops out of the pool", f, fixed = TRUE))
})

test_that("the range/SD bound allows for the rounding of the printed values", {
  d <- data.frame(study_id = "r", mean_exp = 3.5, mean_sd_exp = 0.71, min_exp = 3, max_exp = 4,
                  n_exp = 2, mean_nexp = 3, mean_sd_nexp = 1, n_nexp = 10)
  s <- .flags_of(d, measure = "md")
  expect_false(grepl("arithmetically impossible", paste(s$flags_crude), fixed = TRUE))
})

test_that("flag messages carry no internal check codes", {
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(0.8, 0.85), n_sample = 100,
                  n_items = 10, alpha_type = c("weird label", "covariance"))
  s <- .flags_of(d, measure = "alpha")
  expect_true(any(grepl("Unrecognised 'alpha_type'", s$flags_crude, fixed = TRUE)))
  expect_false(any(grepl("\\((V|E|C)[0-9]+[a-z]?\\)", s$flags_crude)))
})

test_that("overlap_min outside [0, 1] is refused with a warning", {
  res <- suppressWarnings(suppressMessages(convert_df(df.short, measure = "g", verbose = FALSE)))
  expect_warning(suppressMessages(summary(res, flag_options = list(overlap_min = 50))),
                 "overlap_min")
})

test_that("the tetrachoric event-rate note stays in the crude scope", {
  d <- data.frame(study_id = c("a", "b", "c"), n_cases_exp = c(1, 30, 45),
                  n_controls_exp = c(99, 70, 5), n_cases_nexp = c(2, 20, 40),
                  n_controls_nexp = c(98, 80, 10))
  s <- .flags_of(d, measure = "r")
  expect_true(any(grepl("Event rates across", s$flags_crude)))
  expect_false(any(grepl("Event rates across", s$flags_adjusted)))
})

test_that("the q = 0 note is not attached to an adjusted ratio entered by the user", {
  d <- data.frame(study_id = "o", user_es_adj = 1.8, user_ci_lo_adj = 1.2, user_ci_up_adj = 2.7,
                  user_es_original_measure_adj = "or")
  res <- suppressWarnings(suppressMessages(convert_df(d, measure = "or", verbose = FALSE)))
  expect_false(any(grepl("n_cov_ancova", attr(res, "input_validation"))))
})

# --- arguments of convert_df() ----------------------------------------------------------------------
test_that("convert_df() validates r_pre_post and reads measure and flag_options leniently", {
  expect_error(convert_df(df.short, measure = "g", r_pre_post = 1.2, verbose = FALSE),
               "r_pre_post")
  expect_error(convert_df(df.short, measure = "g", r_pre_post = NA, verbose = FALSE),
               "r_pre_post")
  expect_no_error(suppressWarnings(suppressMessages(
    convert_df(df.short, measure = "g", flag_options = c(smd_max = 0.3), verbose = FALSE))))
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(0.8, 0.85), n_sample = 100,
                  n_items = c(1, 10))
  lo <- suppressWarnings(suppressMessages(convert_df(d, measure = "alpha", verbose = FALSE)))
  up <- suppressWarnings(suppressMessages(convert_df(d, measure = "ALPHA", verbose = FALSE)))
  expect_identical(attr(up, "input_validation"), attr(lo, "input_validation"))
  expect_true(any(nzchar(attr(lo, "input_validation"))))
})

# --- infinite or zero standard errors on edge inputs -----------------------------------------------
test_that("edge inputs give NA, not a zero or infinite standard error", {
  lr <- suppressWarnings(es_from_linreg_t(linreg_t = 2, n_sample = 4, n_covariates = 1))
  expect_true(is.na(lr$zp_se) || is.finite(lr$zp_se))
  m <- es_from_means_sd(mean_exp = 0, mean_sd_exp = 0, mean_nexp = 1, mean_sd_nexp = 0,
                        n_exp = 20, n_nexp = 20)
  expect_true(is.na(m$md_se))
  u <- suppressWarnings(es_from_user_crude(user_es_crude = 0.4, user_ci_lo_crude = 0.4,
                                           user_ci_up_crude = 0.4,
                                           user_es_original_measure_crude = "d",
                                           user_es_target_measure_crude = "d",
                                           n_exp = 20, n_nexp = 20))
  expect_true(is.na(u$d_se) || u$d_se > 0)
})

# --- Spearman rho: Fisher z on n - 3 (Bonett & Wright 2000), r on n - 1 ----------------------------
test_that("the Fisher z standard error of a Spearman rho uses n - 3 and the r scale n - 1", {
  rs <- 0.6; n <- 25
  rp <- 2 * sin(pi / 6 * rs)
  slope <- (pi / 3) * cos(pi / 6 * rs)
  sp <- es_from_spearman_rho(spearman_r = rs, n_sample = n)
  expect_equal(sp$r_se, slope * sqrt((1 + rs^2 / 2) * (1 - rs^2)^2 / (n - 1)), tolerance = 1e-12)
  expect_equal(sp$z_se, slope * (1 - rs^2) / (1 - rp^2) * sqrt((1 + rs^2 / 2) / (n - 3)),
               tolerance = 1e-12)
  expect_equal(sp$r_ci_lo, tanh(sp$z - qnorm(.975) * sp$z_se), tolerance = 1e-12)
  # a rank correlation is less precise than a Pearson correlation of the same size
  pe <- es_from_pearson_r(pearson_r = rp, n_sample = n)
  expect_gt(sp$z_se, pe$z_se)
  sp0 <- es_from_spearman_rho(spearman_r = 0, n_sample = 10)
  expect_equal(sp0$z_se, (pi / 3) / sqrt(7), tolerance = 1e-12)
})

# --- smd_var reaches a mean difference entered by the user ------------------------------------------
test_that("a user-entered mean difference converted to g follows smd_var", {
  d <- data.frame(study_id = "m", user_es_crude = 4, user_se_crude = 1.5,
                  user_es_original_measure_crude = "md", n_exp = 12, n_nexp = 10)
  ref_b <- es_from_md_se(md = 4, md_se = 1.5, n_exp = 12, n_nexp = 10)
  ref_h <- es_from_md_se(md = 4, md_se = 1.5, n_exp = 12, n_nexp = 10, smd_var = "hedges_olkin")
  b <- suppressMessages(summary(convert_df(d, measure = "g", verbose = FALSE)))
  h <- suppressMessages(summary(convert_df(d, measure = "g", smd_var = "hedges_olkin",
                                           verbose = FALSE)))
  expect_equal(b$se_crude, ref_b$g_se, tolerance = 1e-12)
  expect_equal(h$se_crude, ref_h$g_se, tolerance = 1e-12)
  expect_equal(h$es_crude, b$es_crude)
  expect_gt(h$se_crude, b$se_crude)
  # a per-row value on a direct call
  u <- es_from_user_crude(user_es_original_measure_crude = "md", user_es_crude = c(4, 4),
                          user_se_crude = c(1.5, 1.5), user_es_target_measure_crude = "g",
                          n_exp = c(12, 12), n_nexp = c(10, 10),
                          smd_var = c("borenstein", "hedges_olkin"))
  expect_equal(u$g_se, c(ref_b$g_se, ref_h$g_se), tolerance = 1e-12)
})

# --- a ratio CI lower bound printed as 0.00 ---------------------------------------------------------
test_that("a lower ratio bound of 0 is read as rounded: the SE comes from the upper bound", {
  se_up <- (log(25.1) - log(3.5)) / qnorm(.975)
  expect_equal(suppressMessages(es_from_or_ci(or = 3.5, or_ci_lo = 0, or_ci_up = 25.1))$logor_se,
               se_up, tolerance = 1e-12)
  expect_equal(es_from_rr_ci(rr = 0.2, rr_ci_lo = 0, rr_ci_up = 0.9)$logrr_se,
               (log(0.9) - log(0.2)) / qnorm(.975), tolerance = 1e-12)
  d <- data.frame(study_id = c("col", "user", "noest"),
                  or = c(3.5, NA, NA), or_ci_lo = c(0, NA, 0), or_ci_up = c(25.1, NA, 25.1),
                  user_es_crude = c(NA, 3.5, NA), user_ci_lo_crude = c(NA, 0, NA),
                  user_ci_up_crude = c(NA, 25.1, NA),
                  user_es_original_measure_crude = c(NA, "or", NA),
                  n_cases = 40, n_controls = 60)
  res <- suppressWarnings(convert_df(d, measure = "or", verbose = FALSE))
  s <- suppressMessages(summary(res))
  expect_equal(s$se_crude[1:2], rep(se_up, 2), tolerance = 1e-12)
  expect_equal(s$es_ci_up_crude[1:2], rep(25.1, 2), tolerance = 1e-10)
  expect_true(startsWith(s$flags_crude[1], "[INFO] 'or_ci_lo' = 0 is read as a lower bound rounded"))
  expect_true(startsWith(s$flags_crude[2], "[INFO] 'user_ci_lo_crude' = 0 is read"))
  # without the estimate there is nothing to centre the interval on: still invalid
  expect_true(is.na(s$es_crude[3]))
  expect_match(s$flags_crude[3], "INVALID")
})

# --- NNT: one bare estimate is one estimate --------------------------------------------------------
test_that("routes without their own statistic do not repeat the bare NNT", {
  d <- data.frame(study_id = c("or_only", "rr_only", "or_ci", "rd_only"),
                  or = c(2, NA, 2, NA), or_ci_lo = c(NA, NA, 1.2, NA), or_ci_up = c(NA, NA, 3.33, NA),
                  rr = c(NA, 1.6, NA, NA), rd = c(NA, NA, NA, 0.1), baseline_risk = 0.2)
  s <- suppressMessages(summary(suppressWarnings(convert_df(d, measure = "nnt", verbose = FALSE))))
  expect_equal(s$n_estimations_crude, c(1, 1, 1, 1))
  expect_equal(s$info_used_crude, c("or_se", "rr_se", "or_ci", "rd_se"))
  expect_true(is.na(suppressMessages(es_from_or_ci(or = 2, baseline_risk = 0.2))$nnt))
  expect_false(is.na(es_from_or_se(or = 2, logor_se = NA, baseline_risk = 0.2)$nnt))
})

# --- extraction sheets offer only what a route can read ----------------------------------------------
test_that("sheets without an adjusted scope carry no user_*_adj columns, and the RR sheet offers logreg_t", {
  for (m in c("dw", "gw", "mdw", "prop", "alpha", "omega", "icc", "rp", "zp")) {
    for (tm in c("natural", "natural+converted")) {
      sh <- suppressMessages(data_extraction_sheet(measure = m, type_of_measure = tm,
                                                   extension = "data.frame", verbose = FALSE))
      expect_false(any(grepl("_adj$", names(sh)) & grepl("^user_", names(sh))), info = paste(m, tm))
    }
  }
  dw <- suppressMessages(data_extraction_sheet(measure = "dw", type_of_measure = "natural+converted",
                                               extension = "data.frame", verbose = FALSE))
  expect_false(any(c("md", "anova_f", "ancova_mean_exp", "med_exp") %in% names(dw)))
  rr <- suppressMessages(data_extraction_sheet(measure = "rr", type_of_measure = "natural",
                                               extension = "data.frame", verbose = FALSE))
  # (reverse_logreg_t is gone, QH9 of the broad audit of 59f8bb0: the RR sheet's reverse_rr reverses it)
  expect_true("logreg_t" %in% names(rr))
  expect_false("reverse_logreg_t" %in% names(rr))
  expect_match(rr[["logreg_t"]], "log-binomial", fixed = TRUE)
})

# --- the tetrachoric correlation only where it is read ------------------------------------------------
test_that("a 2x2 table gets its tetrachoric r under measure r only, and the r-pool note reads events + arm sizes", {
  d <- data.frame(study_id = 1:4, n_cases_exp = c(1, 10, 50, 90), n_exp = 100,
                  n_cases_nexp = c(1, 8, 40, 85), n_nexp = 100)
  r <- suppressMessages(summary(convert_df(d, measure = "r", verbose = FALSE)))
  expect_true(all(grepl("Event rates across the 2x2 rows", r$flags_crude, fixed = TRUE)))
  res_or <- convert_df(d, measure = "or", verbose = FALSE, main_es = FALSE)
  expect_true(all(is.na(res_or$es_2x2_sum$r)))
  res_r <- convert_df(d, measure = "r", verbose = FALSE, main_es = FALSE)
  expect_false(anyNA(res_r$es_2x2_sum$r))
  expect_false(isTRUE(get0("skip_tetrachoric", envir = metaConvert:::.mcv_notices,
                           ifnotfound = FALSE)))
})

# --- no flood of base-R warnings on a tiny but legal row -----------------------------------------------
test_that("a row with n = 2 or arms of one participant raises no 'NaNs produced' warning", {
  w <- character(0)
  d <- data.frame(study_id = "x", n_cases_exp = 1, n_controls_exp = 0, n_cases_nexp = 0,
                  n_controls_nexp = 1)
  withCallingHandlers(suppressMessages(convert_df(d, measure = "logor", verbose = FALSE)),
                      warning = function(z) {
                        w <<- c(w, conditionMessage(z)); invokeRestart("muffleWarning")
                      })
  expect_false(any(w %in% c("NaNs produced", gettext("NaNs produced", domain = "R"))))
  expect_equal(anyDuplicated(w), 0L)
})

# --- an NNT interval through infinity -------------------------------------------------------------------
test_that("an NNT entered with Altman's disjoint interval is read on the RD scale", {
  u <- es_from_user_crude(user_es_original_measure_crude = "nnt", user_es_crude = 8,
                          user_ci_lo_crude = -31.45, user_ci_up_crude = 3.55,
                          user_es_target_measure_crude = "rd")
  expect_equal(u$rd_se, (1 / 3.55 + 1 / 31.45) / (2 * qnorm(.975)), tolerance = 1e-12)
  d <- data.frame(study_id = "a", user_es_crude = 8, user_ci_lo_crude = -31.45,
                  user_ci_up_crude = 3.55, user_es_original_measure_crude = "nnt")
  s <- suppressMessages(summary(convert_df(d, measure = "rd", verbose = FALSE)))
  expect_equal(s$se_crude, u$rd_se, tolerance = 1e-12)
  expect_false(grepl("outside CI", s$flags_crude, fixed = TRUE))
})

# --- guidance that works when followed --------------------------------------------------------------
test_that("guidance asks for the sample size Hedges' J needs, accepts a CI for user input, and names an unconvertible measure", {
  d <- data.frame(study_id = c("or_g", "user_rr", "or_pval"),
                  or = c(2.5, NA, 2.5), logor_se = c(0.45, NA, NA), or_pval = c(NA, NA, 0.03),
                  user_es_crude = c(NA, 1.5, NA), user_se_crude = c(NA, 0.2, NA),
                  user_es_original_measure_crude = c(NA, "rr", NA))
  g <- suppressWarnings(suppressMessages(
    summary(convert_df(d, measure = "g", verbose = FALSE), guidance = TRUE)))$es_guidance_crude
  expect_true(grepl("n_sample", g[1], fixed = TRUE))
  expect_true(grepl("'rr' cannot be converted to 'g'", g[2], fixed = TRUE))
  # following the advice gives an estimate
  d2 <- d[1, ]; d2$n_sample <- 100
  expect_false(is.na(suppressMessages(summary(convert_df(d2, measure = "g", verbose = FALSE)))$es_crude))
  # under or, the p-value route needs no sample size
  o <- suppressWarnings(suppressMessages(summary(convert_df(d[3, ], measure = "or", verbose = FALSE),
                                                 guidance = TRUE)))
  expect_equal(o$es_crude, 2.5)
  # a user row with a CI and no SE is told one complete set, not both
  u <- data.frame(study_id = "u", user_es_crude = 0.4, user_ci_lo_crude = 0.1,
                  user_es_original_measure_crude = "d")
  gu <- suppressWarnings(suppressMessages(
    summary(convert_df(u, measure = "d", verbose = FALSE), guidance = TRUE)))$es_guidance_crude
  expect_false(grepl("user_se_crude' + 'user_ci", gu, fixed = TRUE))
})

# --- the paired-t single-group route names its mean-difference columns mdw ----------------------------
test_that("es_from_paired_t_single_group() returns mdw columns, like its sibling routes", {
  b <- es_from_paired_t_single_group(paired_t_exp = 3, n_exp = 30)
  expect_true(all(c("mdw", "mdw_se", "mdw_ci_lo", "mdw_ci_up") %in% names(b)))
  expect_false(any(c("md", "md_se") %in% names(b)))
  expect_true(is.na(b$mdw))
})

# --- guidance names a column that was entered but rejected -------------------------------------------
test_that("guidance says when a column it asks for was entered and set to missing by the input checks", {
  d <- data.frame(study_id = "neg", mean_exp = 10, mean_nexp = 8, mean_sd_exp = -2,
                  mean_sd_nexp = 2.1, n_exp = 20, n_nexp = 20)
  g <- suppressWarnings(suppressMessages(
    summary(convert_df(d, measure = "g", verbose = FALSE), guidance = TRUE)))$es_guidance_crude
  expect_true(grepl("set to missing by the input checks (see the flags): 'mean_sd_exp'", g,
                    fixed = TRUE))
  # a column that is simply absent gets no such note
  d$mean_sd_exp <- NULL
  g2 <- suppressWarnings(suppressMessages(
    summary(convert_df(d, measure = "g", verbose = FALSE), guidance = TRUE)))$es_guidance_crude
  expect_false(grepl("set to missing by the input checks", g2, fixed = TRUE))
})

# === Flag calibration P1-P8 (decided by the maintainer on 2026-10-08) ==================================
# Each block fails on the tree before the calibration (commit e6ec1cb) and passes after it. The
# measurements behind the rules: audit/2026-10-07-pre-release/RAPPORT.md, section 5.
.cal_flags <- function(d, m) {
  suppressWarnings(suppressMessages(summary(convert_df(d, measure = m, verbose = FALSE))))
}
.cal_input <- function(d, m) {
  attr(suppressWarnings(suppressMessages(convert_df(d, measure = m, verbose = FALSE))),
       "input_validation")
}

test_that("P1: a low CI overlap is not reported between an endpoint and a pre-post estimate", {
  d <- data.frame(study_id = "p1", n_exp = 30, n_nexp = 30,
                  mean_pre_exp = 48, mean_pre_nexp = 50, mean_pre_sd_exp = 11, mean_pre_sd_nexp = 9,
                  mean_exp = 55, mean_nexp = 50, mean_sd_exp = 10, mean_sd_nexp = 10.5,
                  r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8)
  s <- .cal_flags(d, "g")
  expect_true(s$overlap_min_max_crude < 0.85)
  expect_false(grepl("Low CI overlap", s$flags_crude, fixed = TRUE))
  # two single-group routes that should agree, and do not, are still reported
  w <- data.frame(study_id = "p1b", n_exp = 30, mean_pre_exp = 100, mean_exp = 110,
                  mean_pre_sd_exp = 20, mean_sd_exp = 20, r_pre_post_exp = 0.5,
                  mean_change_exp = 2.25, mean_change_sd_exp = 20)
  expect_true(grepl("Low CI overlap", .cal_flags(w, "mdw")$flags_crude, fixed = TRUE))
})

test_that("P2: the cross-row outlier checks are not run on the NNT", {
  d <- data.frame(study_id = paste0("t", 1:8), n_exp = 100, n_nexp = 100,
                  n_cases_exp = c(28, 26, 24, 20, 15, 10, 5, 29), n_cases_nexp = 30)
  expect_false(any(grepl("outlier", .cal_flags(d, "nnt")$flags_crude, fixed = TRUE)))
})

test_that("P3 and P4: exact ICC intervals raise neither the SE-ceiling nor the asymmetry note", {
  d <- data.frame(study_id = c("a", "b"), icc = c(0.79, 0.95), icc_ci_lo = c(0.06, 0.94),
                  icc_ci_up = c(0.93, 0.96), n_sample = c(159, 1153), n_measurements = 2,
                  icc_type = c("agreement", "consistency"))
  v <- .cal_input(d, "icc")
  expect_false(any(grepl("above the ceiling", v, fixed = TRUE)))
  expect_false(any(grepl("Asymmetric CI for 'icc'", v, fixed = TRUE)))
  # a reported SE above the ceiling is still reported
  e <- data.frame(study_id = "c", icc = 0.9, icc_se = 0.2, n_sample = 100, n_measurements = 2)
  expect_true(grepl("above the ceiling", .cal_input(e, "icc"), fixed = TRUE))
})

test_that("P5: the CI-width check allows for the rounding of a printed SE and interval", {
  d <- data.frame(study_id = "u", user_es_crude = 0.26, user_se_crude = 0.06,
                  user_ci_lo_crude = 0.14, user_ci_up_crude = 0.39,
                  user_es_original_measure_crude = "g", n_exp = 493, n_nexp = 493)
  expect_false(grepl("CI width inconsistent", .cal_flags(d, "g")$flags_crude, fixed = TRUE))
  d$user_se_crude <- 0.6
  expect_true(grepl("CI width inconsistent", .cal_flags(d, "g")$flags_crude, fixed = TRUE))
})

test_that("P6: the smallest plausible SE of a within-group SMD allows for the pre-post correlation", {
  d <- data.frame(study_id = "w", n_exp = 81, n_sample = 81, mean_pre_exp = 50, mean_exp = 53.3,
                  mean_pre_sd_exp = 10, mean_sd_exp = 10, r_pre_post_exp = 0.97)
  expect_false(grepl("Implausibly small SE", .cal_flags(d, "gw")$flags_crude, fixed = TRUE))
})

test_that("P7: a within-group row sized by n_exp alone gets the SE-versus-N checks", {
  d <- data.frame(study_id = c("x", "y", "z"), user_es_crude = 0.3,
                  user_se_crude = c(0.03, 2, 0.2), user_es_original_measure_crude = "gw",
                  n_exp = 30)
  f <- .cal_flags(d, "gw")$flags_crude
  expect_true(grepl("Implausibly small SE for N=30", f[1], fixed = TRUE))
  expect_true(grepl("Implausibly large SE for N=30", f[2], fixed = TRUE))
  expect_false(grepl("Implausibly", f[3], fixed = TRUE))
})

test_that("P8: the lower range/SD limit is capped at 3", {
  d <- data.frame(study_id = "s", n_exp = 2000, n_nexp = 2000, mean_exp = 50, mean_nexp = 48,
                  mean_sd_exp = 29.75, mean_sd_nexp = 29.75, min_exp = 0, max_exp = 100,
                  min_nexp = 0, max_nexp = 100)
  expect_false(any(grepl("Range/SD ratio implausible", .cal_input(d, "g"), fixed = TRUE)))
  # a ratio of 2.5 is still reported
  d$mean_sd_exp <- 40
  expect_true(any(grepl("Range/SD ratio implausible for 'exp'", .cal_input(d, "g"), fixed = TRUE)))
})
