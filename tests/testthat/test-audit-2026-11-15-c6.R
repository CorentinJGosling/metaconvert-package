# Audit of the diff 0e78fae..0222fd2 (2026-11-15), corrector C6: continuous routes, ANCOVA,
# pre/post and paired pages, compare_df(), aggregate_df(), es_formulas() and the package page.
# Every block fails on audit/2026-11-15-diff-audit/tree_0222fd2 and passes on the corrected tree
# (audit/2026-11-15-diff-audit/fix/C6/proof_pre.txt, proof_new.txt).

skip_on_cran()   # about 15 s

# The roxygen block that documents a function (or the package page), read from the R/ sources of
# the package loaded; an installed package has no R/ sources, and the blocks that read them skip.
.c6_block <- function(file, anchor) {
  path <- system.file("R", file, package = "metaConvert")
  if (!nzchar(path)) return(NULL)
  x <- readLines(path, warn = FALSE)
  i <- grep(anchor, x)[1]
  j <- i - 1
  while (j > 0 && grepl("^#'", x[j])) j <- j - 1
  gsub("[[:space:]]+", " ", paste(sub("^#' ?", "", x[(j + 1):(i - 1)]), collapse = " "))
}
.c6_fun <- function(file, fun) .c6_block(file, paste0("^", fun, " *<- *function"))
.c6_summ <- function(dat, ...) {
  out <- NULL
  utils::capture.output(out <- suppressWarnings(suppressMessages(
    summary(convert_df(dat, verbose = FALSE, ...)))))
  out
}

test_that("jE-01: the crude pooled ANCOVA page says a row without cov_outcome_r gives no effect size, as convert_df() does", {
  rox <- .c6_fun("es_from_ANCOVA_means.R", "es_from_ancova_means_sd_pooled_crude")
  skip_if(is.null(rox), "no R sources in an installed package")
  expect_false(grepl("warns when", rox, fixed = TRUE))
  expect_true(grepl("No check can detect a wrong value, and a row without `cov_outcome_r` gives no effect size",
                    rox, fixed = TRUE))
  # what the page says, on the output of convert_df(): no warning names cov_outcome_r, and the
  # row gives no effect size under d nor under md
  dat <- data.frame(study_id = 1, ancova_mean_exp = 29, ancova_mean_nexp = 34, mean_sd_pooled = 7,
                    n_exp = 20, n_nexp = 20, n_cov_ancova = 3)
  for (m in c("d", "md")) {
    s <- .c6_summ(dat, measure = m)
    expect_true(is.na(s$es_adjusted[1]), info = m)
  }
})

test_that("jE-02: the single-group pre/post page says under which smd_var the standard error is that of metafor", {
  rox <- .c6_fun("es_from_PAIRED_SINGLE_GROUP.R", "es_from_means_sd_pre_post_single_group")
  skip_if(is.null(rox), "no R sources in an installed package")
  expect_true(grepl("metafor[^.]*hedges_olkin", rox))
  expect_true(grepl("default `\"borenstein\"` gives a smaller one", rox, fixed = TRUE))
  # what the sentence says: the g is metafor's yi, and its variance metafor's vi under
  # hedges_olkin only
  skip_if_not_installed("metafor")
  for (m in c("bonett", "morris_dz", "morris_dav")) {
    mf <- c(bonett = "SMCRH", morris_dz = "SMCC", morris_dav = "SMCRPH")[[m]]
    # metafor standardizes SMCRH by sd1i, the baseline SD here
    ref <- metafor::escalc(mf, m1i = 24, m2i = 20, sd1i = 5, sd2i = 6, ni = 10, ri = 0.6)
    ho <- es_from_means_sd_pre_post_single_group(mean_pre_exp = 20, mean_exp = 24,
      mean_pre_sd_exp = 5, mean_sd_exp = 6, n_exp = 10, r_pre_post_exp = 0.6,
      pre_post_to_smd = m, smd_var = "hedges_olkin")
    bo <- es_from_means_sd_pre_post_single_group(mean_pre_exp = 20, mean_exp = 24,
      mean_pre_sd_exp = 5, mean_sd_exp = 6, n_exp = 10, r_pre_post_exp = 0.6,
      pre_post_to_smd = m)
    expect_equal(ho$g, as.numeric(ref$yi), tolerance = 1e-8, info = m)
    expect_equal(ho$g_se^2, as.numeric(ref$vi), tolerance = 1e-8, info = m)
    expect_lt(bo$g_se, ho$g_se)
  }
})

test_that("jE-03: an omitted n_cov_ancova is 0 on the ANCOVA routes, and an omitted cov_outcome_r leaves the md of the adjusted pooled SD", {
  r <- 0.2; n1 <- 20; n2 <- 20
  calls <- list(
    es_from_ancova_means_sd = list(n_exp = n1, n_nexp = n2, ancova_mean_exp = 2.3, ancova_mean_sd_exp = 1.2,
                                   ancova_mean_nexp = 1.9, ancova_mean_sd_nexp = 0.9, cov_outcome_r = r),
    es_from_ancova_means_se = list(n_exp = n1, n_nexp = n2, ancova_mean_exp = 2.3, ancova_mean_se_exp = 0.27,
                                   ancova_mean_nexp = 1.9, ancova_mean_se_nexp = 0.2, cov_outcome_r = r),
    es_from_ancova_means_ci = list(n_exp = n1, n_nexp = n2, cov_outcome_r = r, ancova_mean_exp = 25,
                                   ancova_mean_ci_lo_exp = 15, ancova_mean_ci_up_exp = 35, ancova_mean_nexp = 18,
                                   ancova_mean_ci_lo_nexp = 12, ancova_mean_ci_up_nexp = 24),
    es_from_ancova_means_sd_pooled_adj = list(ancova_mean_exp = 98, ancova_mean_nexp = 87,
                                              ancova_mean_sd_pooled = 17, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_means_sd_pooled_crude = list(ancova_mean_exp = 29, ancova_mean_nexp = 34, mean_sd_pooled = 7,
                                                cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_md_sd = list(ancova_md = 4, ancova_md_sd = 6, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_md_sd_pooled_crude = list(ancova_md = 4, mean_sd_pooled = 7, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_md_sd_crude = list(ancova_md = 4, mean_sd_exp = 7, mean_sd_nexp = 6, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_means_sd_crude = list(n_exp = n1, n_nexp = n2, ancova_mean_exp = 29, ancova_mean_nexp = 34,
                                         mean_sd_exp = 7, mean_sd_nexp = 6, cov_outcome_r = r),
    es_from_ancova_md_se = list(ancova_md = 4, ancova_md_se = 2, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_md_ci = list(ancova_md = 4, ancova_md_ci_lo = 2, ancova_md_ci_up = 6, cov_outcome_r = r,
                                n_exp = n1, n_nexp = n2),
    es_from_ancova_md_pval = list(ancova_md = 4, ancova_md_pval = 0.04, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_t = list(ancova_t = 2, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_t_pval = list(ancova_t_pval = 0.05, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_f = list(ancova_f = 4, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_ancova_f_pval = list(ancova_f_pval = 0.05, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_etasq_adj = list(etasq_adj = 0.1, cov_outcome_r = r, n_exp = n1, n_nexp = n2),
    es_from_plot_ancova_means = list(n_exp = n1, n_nexp = n2, plot_ancova_mean_exp = 30, plot_ancova_mean_nexp = 45,
                                     plot_ancova_mean_sd_lo_exp = 20, plot_ancova_mean_sd_lo_nexp = 35,
                                     cov_outcome_r = r)
  )
  num <- function(x) x[vapply(x, is.numeric, logical(1))]
  for (fn in names(calls)) {
    omitted <- do.call(fn, calls[[fn]])
    zero <- do.call(fn, c(calls[[fn]], n_cov_ancova = 0))
    expect_equal(num(omitted), num(zero), info = fn)
    expect_true(is.finite(zero$d), info = fn)
  }
  # the md of the adjusted pooled SD does not need the correlation (its page): residual SD
  # times sqrt(1/n1 + 1/n2), with or without the argument
  res <- es_from_ancova_means_sd_pooled_adj(ancova_mean_exp = 98, ancova_mean_nexp = 87,
                                            ancova_mean_sd_pooled = 17, n_cov_ancova = 3, n_exp = 20, n_nexp = 20)
  expect_equal(res$md, 11)
  expect_equal(res$md_se, 17 * sqrt(1 / 20 + 1 / 20), tolerance = 1e-12)
  expect_true(is.na(res$d))
  expect_equal(res$md_ci_up, 11 + 17 * sqrt(0.1) * qt(0.975, 20 + 20 - 2 - 3), tolerance = 1e-12)
  # the pages say so
  pages <- list(es_from_ANCOVA_MD.R = c("es_from_ancova_md_sd", "es_from_ancova_md_se", "es_from_ancova_md_ci",
                                        "es_from_ancova_md_pval", "es_from_ancova_md_sd_pooled_crude",
                                        "es_from_ancova_md_sd_crude"),
                es_from_ANCOVA_means.R = c("es_from_ancova_means_sd", "es_from_ancova_means_se",
                                           "es_from_ancova_means_ci", "es_from_ancova_means_sd_pooled_adj",
                                           "es_from_ancova_means_sd_pooled_crude", "es_from_ancova_means_sd_crude"),
                es_from_ANCOVA_statistics.R = c("es_from_ancova_t", "es_from_ancova_f", "es_from_ancova_t_pval",
                                                "es_from_ancova_f_pval"),
                es_from_ETASQ.R = "es_from_etasq_adj", es_from_PLOTS.R = "es_from_plot_ancova_means")
  for (f in names(pages)) for (fn in pages[[f]]) {
    rox <- .c6_fun(f, fn)
    if (is.null(rox)) next
    expect_true(grepl("@param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing", rox,
                      fixed = TRUE), info = fn)
  }
})

test_that("jE-04: the pages name d_ppc1 and d_ppc2 only for the baseline-SD standardizer", {
  rox_mc <- .c6_fun("es_from_PAIRED_MC.R", "es_from_mean_change_sd")
  skip_if(is.null(rox_mc), "no R sources in an installed package")
  expect_false(grepl("ppc", rox_mc))
  expect_false(grepl("Morris, S. B. (2008)", rox_mc, fixed = TRUE))   # no longer cited there
  for (fn in c("es_from_means_se_pre_post", "es_from_means_ci_pre_post")) {
    rox <- .c6_fun("es_from_PAIRED_MEANS.R", fn)
    expect_true(grepl("Under the default `\"bonett\"`, `pool_sd = FALSE` gives the \\eqn{d_{ppc1}}", rox,
                      fixed = TRUE), info = fn)
  }
  rox <- .c6_fun("es_from_PAIRED_MEANS.R", "es_from_means_sd_pre_post")
  expect_true(grepl("With `\"bonett\"`, `pool_sd = FALSE` gives the \\eqn{d_{ppc1}}", rox, fixed = TRUE))
  expect_true(grepl("With `\"bonett\"`, `pool_sd = TRUE` gives the \\eqn{d_{ppc2}}", rox, fixed = TRUE))
  # what the pages claim: under bonett the route gives d_ppc1 (each arm's change over its own
  # baseline SD, corrected by J(n - 1)) and d_ppc2 (Morris 2008, eq. 8-9)
  J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
  a <- list(mean_pre_exp = 50, mean_exp = 58, mean_pre_sd_exp = 10, mean_sd_exp = 14,
            mean_pre_nexp = 50, mean_nexp = 52, mean_pre_sd_nexp = 11, mean_sd_nexp = 11,
            n_exp = 25, n_nexp = 25, r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  p1 <- do.call(es_from_means_sd_pre_post, a)
  expect_equal(p1$g, J(24) * 8 / 10 - J(24) * 2 / 11, tolerance = 1e-10)
  p2 <- do.call(es_from_means_sd_pre_post, c(a, pool_sd = TRUE))
  expect_equal(p2$g, J(48) * (8 - 2) / sqrt((24 * 100 + 24 * 121) / 48), tolerance = 1e-10)
})

test_that("jE-05: smd_var changes the d and g standard errors of the pre/post, change and paired routes, not those of r and z", {
  routes <- list(
    function(sv) es_from_means_sd_pre_post(mean_pre_exp = c(20, 20), mean_exp = c(24, 26), mean_pre_sd_exp = 5,
      mean_sd_exp = 6, mean_pre_nexp = 20, mean_nexp = 21, mean_pre_sd_nexp = 5, mean_sd_nexp = 5.5,
      n_exp = 10, n_nexp = 10, r_pre_post_exp = 0.6, r_pre_post_nexp = 0.6, smd_var = sv),
    function(sv) es_from_means_sd_pre_post(mean_pre_exp = 20, mean_exp = 24, mean_pre_sd_exp = 5, mean_sd_exp = 6,
      mean_pre_nexp = 20, mean_nexp = 21, mean_pre_sd_nexp = 5, mean_sd_nexp = 5.5, n_exp = 10, n_nexp = 12,
      r_pre_post_exp = 0.6, r_pre_post_nexp = 0.5, pool_sd = TRUE, pre_post_to_smd = "morris_dav", smd_var = sv),
    function(sv) es_from_mean_change_ci(mean_change_exp = c(4, 3), mean_change_ci_lo_exp = c(0.5, 0),
      mean_change_ci_up_exp = c(7.5, 6), mean_change_nexp = 1, mean_change_ci_lo_nexp = -2,
      mean_change_ci_up_nexp = 4, n_exp = 10, n_nexp = 10, smd_var = sv),
    function(sv) es_from_means_sd_pre_post_single_group(mean_pre_exp = 20, mean_exp = 24, mean_pre_sd_exp = 5,
      mean_sd_exp = 6, n_exp = 10, r_pre_post_exp = 0.6, smd_var = sv),
    function(sv) es_from_mean_change_pval_single_group(mean_change_exp = 4, mean_change_pval_exp = 0.03,
      n_exp = 10, smd_var = sv),
    function(sv) es_from_paired_t(paired_t_exp = c(2.1, 3), paired_t_nexp = 1.2, n_exp = 10, n_nexp = 12,
      smd_var = sv),
    function(sv) es_from_paired_f_pval(paired_f_pval_exp = 0.04, paired_f_pval_nexp = 0.3, n_exp = 10,
      n_nexp = 12, smd_var = sv),
    function(sv) es_from_paired_t_single_group(paired_t_exp = c(2.1, 2.5), n_exp = c(10, 15), smd_var = sv),
    function(sv) es_from_paired_d(paired_d_exp = 0.6, paired_d_nexp = 0.2, paired_d_type = "change_score",
      n_exp = 10, n_nexp = 12, smd_var = sv),
    function(sv) es_from_paired_g_single_group(paired_g_exp = 0.6, paired_d_type = "raw_score", n_exp = 10,
      smd_var = sv),
    # Glass's delta is an endpoint route that builds its own d_se too
    function(sv) es_from_means_sd(mean_exp = 24, mean_sd_exp = 6, mean_nexp = 21, mean_sd_nexp = 5,
      n_exp = 10, n_nexp = 10, smd_denom = "glass", smd_var = sv)
  )
  for (k in seq_along(routes)) {
    bo <- suppressWarnings(routes[[k]]("borenstein"))
    ho <- suppressWarnings(routes[[k]]("hedges_olkin"))
    lab <- paste("route", k)
    expect_equal(ho$z_se, bo$z_se, tolerance = 1e-12, info = lab)
    expect_equal(ho$r_se, bo$r_se, tolerance = 1e-12, info = lab)
    expect_equal(ho$z, bo$z, tolerance = 1e-12, info = lab)
    expect_true(all(ho$d_se > bo$d_se * 1.01), info = lab)   # d and g still follow smd_var
  }
  # the row of the finding through convert_df(): z keeps the default SE, 0.2807
  dat <- data.frame(study_id = 1, mean_change_exp = 4, mean_change_sd_exp = 5, mean_change_nexp = 1,
                    mean_change_sd_nexp = 4.5, n_exp = 10, n_nexp = 10, r_pre_post_exp = 0.6,
                    r_pre_post_nexp = 0.6)
  bo <- .c6_summ(dat, measure = "z", smd_var = "borenstein")
  ho <- .c6_summ(dat, measure = "z", smd_var = "hedges_olkin")
  expect_equal(ho$se_crude, bo$se_crude, tolerance = 1e-12)
  expect_equal(round(bo$se_crude, 4), 0.2807)
})

test_that("jE-06: the asymmetry warning of the mean-change CI routes names the argument the caller typed", {
  w <- character(0)
  withCallingHandlers(es_from_mean_change_ci_single_group(mean_change_exp = 8.4, mean_change_ci_lo_exp = 7.4,
                                                          mean_change_ci_up_exp = 10.4, n_exp = 36),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("Asymmetric CI detected for 'mean_change_exp'", w, fixed = TRUE)))
  expect_false(any(grepl("'mean_exp'", w, fixed = TRUE)))
  w <- character(0)
  withCallingHandlers(es_from_mean_change_ci(mean_change_exp = 8.4, mean_change_ci_lo_exp = 7.4,
                                             mean_change_ci_up_exp = 10.4, mean_change_nexp = 2.43,
                                             mean_change_ci_lo_nexp = 0.43, mean_change_ci_up_nexp = 3.43,
                                             n_exp = 36, n_nexp = 35),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("'mean_change_exp'", w, fixed = TRUE)))
  expect_true(any(grepl("'mean_change_nexp'", w, fixed = TRUE)))
  expect_false(any(grepl("'mean_exp'|'mean_nexp'", w)))
})

test_that("jE-07: the median and quartiles page lists its measures and its input card", {
  rox <- .c6_fun("es_from_ANOVA_med_range_quart.R", "es_from_med_quarts")
  skip_if(is.null(rox), "no R sources in an installed package")
  expect_true(grepl("\\tabular{ll}", rox, fixed = TRUE))
  expect_true(grepl("\\tab MD + D + G", rox, fixed = TRUE))
  expect_true(grepl("See 'Median, range and/or IQR'", rox, fixed = TRUE))
  # the measures listed are those the route returns, with their four columns
  res <- es_from_med_quarts(q1_exp = 1335, med_exp = 1400, q3_exp = 1765, n_exp = 40,
                            q1_nexp = 1481, med_nexp = 1625, q3_nexp = 1800, n_nexp = 40)
  for (m in c("md", "d", "g", "logor", "r", "z")) {
    expect_true(all(paste0(m, c("", "_se", "_ci_lo", "_ci_up")) %in% names(res)), info = m)
    expect_true(is.finite(res[[m]]), info = m)
  }
})

test_that("jE-08: every reference of the pages of the paired, regression and variability routes is cited in their text", {
  pages <- list(
    es_from_PAIRED_STATISTICS.R = c("es_from_paired_t_pval", "es_from_paired_f", "es_from_paired_f_pval"),
    es_from_PAIRED_D.R = c("es_from_paired_d", "es_from_paired_g", "es_from_paired_d_single_group",
                           "es_from_paired_g_single_group"),
    es_from_REGRESSION.R = c("es_from_linreg_b_se", "es_from_linreg_b_ci", "es_from_linreg_b_pval",
                             "es_from_linreg_t"),
    es_variability_from_dispersion.R = c("es_variab_from_means_se", "es_variab_from_means_ci"))
  checked <- 0
  for (f in names(pages)) for (fn in pages[[f]]) {
    rox <- .c6_fun(f, fn)
    if (is.null(rox)) next
    parts <- strsplit(rox, "@references", fixed = TRUE)[[1]]
    body <- parts[1]
    refs <- if (length(parts) > 1) sub("@(return|export|md|examples).*$", "", parts[2]) else ""
    # each entry starts with a surname followed by its initials
    ents <- regmatches(refs, gregexpr("(van )?[A-Z][A-Za-z'-]+, [A-Z]\\.[^()]*\\((19|20)[0-9]{2}\\)", refs))[[1]]
    for (en in ents) {
      sur <- sub("^((van )?[A-Za-z'-]+),.*$", "\\1", en)
      yr <- sub("^.*\\(((19|20)[0-9]{2})\\)$", "\\1", en)
      expect_true(grepl(paste0(sur, ".{0,60}", yr), body), info = paste(fn, sur, yr))
      checked <- checked + 1
    }
    expect_false(grepl("Cooper, H., Hedges, L.V., & Valentine", rox, fixed = TRUE), info = fn)
  }
  if (checked) expect_gte(checked, 13)
})

test_that("jE-09: the examples of es_from_means_se() and es_from_med_min_max() show a non-null effect and one row per group", {
  path <- system.file("R", "es_from_ANOVA_means.R", package = "metaConvert")
  skip_if(!nzchar(path), "no R sources in an installed package")
  ex_of <- function(file, fn) {
    x <- readLines(system.file("R", file, package = "metaConvert"), warn = FALSE)
    i <- grep(paste0("^", fn, " *<- *function"), x)[1]
    e <- grep("^#' @examples", x[1:i])
    e <- e[length(e)]
    sub("^#' ?", "", x[(e + 1):(i - 1)])
  }
  ex <- ex_of("es_from_ANOVA_means.R", "es_from_means_se")
  res <- eval(parse(text = ex))
  expect_true(abs(res$d) > 0.1)
  # the SEs are those of means of SDs about 18 and 15: d = 6 / pooled SD
  sd1 <- 2.8 * sqrt(43); sd2 <- 2.5 * sqrt(34)
  expect_equal(res$d, 6 / sqrt((42 * sd1^2 + 33 * sd2^2) / 75), tolerance = 1e-10)
  ex <- ex_of("es_from_ANOVA_med_range_quart.R", "es_from_med_min_max")
  exp_line <- ex[grepl("\\bn_exp = ", ex, perl = TRUE)]
  nexp_line <- ex[grepl("\\bn_nexp = ", ex, perl = TRUE)]
  expect_true(grepl("max_exp = ", exp_line) && !grepl("_nexp", exp_line))
  expect_true(grepl("max_nexp = ", nexp_line) && !grepl("max_exp", nexp_line))
})

test_that("jE-10: the four CI routes measure the asymmetry as convert_df() does, against the mean half-width", {
  # 25.13 [23.11, 27.95]: half-widths 2.02 and 2.82, a difference of 33.06% of their mean
  # (28.4% of the larger one)
  pct <- abs(2.82 - 2.02) / ((2.82 + 2.02) / 2) * 100
  warns <- function(expr) {
    w <- character(0)
    withCallingHandlers(expr, warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    any(grepl("Asymmetric CI", w))
  }
  for (tol in c(floor(pct), ceiling(pct))) {
    expect_identical(warns(es_from_means_ci_pre_post_single_group(mean_pre_exp = 22, mean_pre_ci_lo_exp = 20,
      mean_pre_ci_up_exp = 24, mean_exp = 25.13, mean_ci_lo_exp = 23.11, mean_ci_up_exp = 27.95, n_exp = 55,
      max_asymmetry = tol)), tol < pct, info = paste("tolerance", tol))
    expect_identical(warns(es_from_means_ci_pre_post(mean_pre_exp = 22, mean_pre_ci_lo_exp = 20,
      mean_pre_ci_up_exp = 24, mean_exp = 25.13, mean_ci_lo_exp = 23.11, mean_ci_up_exp = 27.95,
      mean_pre_nexp = 22, mean_pre_ci_lo_nexp = 20, mean_pre_ci_up_nexp = 24, mean_nexp = 23,
      mean_ci_lo_nexp = 21, mean_ci_up_nexp = 25, n_exp = 55, n_nexp = 55, max_asymmetry = tol)),
      tol < pct, info = paste("tolerance", tol))
    expect_identical(warns(es_from_mean_change_ci_single_group(mean_change_exp = 25.13,
      mean_change_ci_lo_exp = 23.11, mean_change_ci_up_exp = 27.95, n_exp = 55, max_asymmetry = tol)),
      tol < pct, info = paste("tolerance", tol))
    expect_identical(warns(es_from_mean_change_ci(mean_change_exp = 25.13, mean_change_ci_lo_exp = 23.11,
      mean_change_ci_up_exp = 27.95, mean_change_nexp = 23, mean_change_ci_lo_nexp = 21,
      mean_change_ci_up_nexp = 25, n_exp = 55, n_nexp = 55, max_asymmetry = tol)), tol < pct,
      info = paste("tolerance", tol))
  }
  # convert_df() flags the same interval at the same tolerances (its rounding margin, about
  # 1% for values printed to two decimals, is far below these)
  dat <- data.frame(study_id = 1, mean_pre_exp = 22, mean_pre_ci_lo_exp = 20, mean_pre_ci_up_exp = 24,
                    mean_exp = 25.13, mean_ci_lo_exp = 23.11, mean_ci_up_exp = 27.95, n_exp = 55)
  # the alert of V4 on a mean (above 20%, whatever max_asymmetry) is switched off to read the note alone
  for (tol in c(floor(pct), ceiling(pct))) {
    s <- NULL
    utils::capture.output(s <- suppressWarnings(suppressMessages(summary(
      convert_df(dat, measure = "dw", max_asymmetry = tol, verbose = FALSE,
                 flag_options = list(ci_asymmetry_max = 100)), flags = TRUE))))
    flagged <- grepl("Asymmetric CI for 'mean_exp'", paste(unlist(s[grepl("^flags", names(s))]), collapse = " "),
                     fixed = TRUE)
    expect_identical(flagged, tol < pct, info = paste("tolerance", tol))
  }
  rox <- .c6_fun("es_from_PAIRED_MC.R", "es_from_mean_change_ci")
  skip_if(is.null(rox), "no R sources in an installed package")
  for (f in list(c("es_from_PAIRED_MEANS.R", "es_from_means_ci_pre_post"),
                 c("es_from_PAIRED_SINGLE_GROUP.R", "es_from_means_ci_pre_post_single_group"),
                 c("es_from_PAIRED_SINGLE_GROUP.R", "es_from_mean_change_ci_single_group"),
                 c("es_from_PAIRED_MC.R", "es_from_mean_change_ci"))) {
    # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zC-31): same definition, reworded
    expect_true(grepl("in percent (default 10)", .c6_fun(f[1], f[2]), fixed = TRUE), info = f[2])
    expect_true(grepl("the difference between the two half-widths, in percent of their mean",
                      .c6_fun(f[1], f[2]), fixed = TRUE), info = f[2])
  }
})

test_that("jD-06: compare_df() refuses a missing value in any of several ordering columns", {
  d1 <- df.compare1
  d1$author[1] <- NA
  expect_error(compare_df(d1, df.compare1, ordering_columns = c("author", "year"), output = "wide"),
               "must not contain missing values")
  expect_error(compare_df(df.compare1, d1, ordering_columns = c("author", "year"), output = "wide"),
               "must not contain missing values")
  # one column, as before
  expect_error(compare_df(d1, df.compare1, ordering_columns = "author", output = "wide"),
               "must not contain missing values")
})

test_that("jD-08: the package page describes what data_extraction_sheet() returns with its defaults", {
  rox <- .c6_block("metaConvert.R", "^\"_PACKAGE\"")
  skip_if(is.null(rox), "no R sources in an installed package")
  expect_false(grepl("file with every available column", rox, fixed = TRUE))
  expect_false(grepl("lists every column the package recognises", rox, fixed = TRUE))
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zA-07): the package page is written
  # in markdown, so the code is in backticks and the sentence is read on the joined lines
  expect_true(grepl("With `measure = \"all\"` it gives every column",
                    gsub("\\s+", " ", gsub("\n#'\\s?", " ", rox)), fixed = TRUE))
  # what the page says: the default is a data frame of the columns of one measure, and
  # measure = "all" gives more columns
  d <- data_extraction_sheet()
  a <- data_extraction_sheet(measure = "all")
  expect_true(is.data.frame(d))
  expect_gt(ncol(a), ncol(d))
})

test_that("jD-09: the example of es_formulas() gives the true reasons of a formula without estimate", {
  rox <- .c6_fun("es_formulas.R", "es_formulas")
  skip_if(is.null(rox), "no R sources in an installed package")
  expect_false(grepl("required by two of the five formulas", rox, fixed = TRUE))
  expect_true(grepl("\"dipietrantonj\" gives no risk ratio here because the outcome is not rare", rox, fixed = TRUE))
  expect_true(grepl("or cannot be computed from them", rox, fixed = TRUE))
  # the example's comparison: dipietrantonj gives no RR with every input supplied, and of the
  # other formulas only metaumbrella_cases needs the margins and only grant the baseline risk
  rr <- function(m, ...) suppressWarnings(suppressMessages(exp(es_from_or_ci(or = 2.5, or_ci_lo = 1.6,
    or_ci_up = 3.9, n_exp = 100, n_nexp = 100, or_to_rr = m, ...)$logrr)))
  expect_true(is.na(rr("dipietrantonj", n_cases = 60, n_controls = 140, baseline_risk = 0.2)))
  expect_true(is.na(rr("metaumbrella_cases", baseline_risk = 0.2)))
  expect_true(is.finite(rr("metaumbrella_cases", n_cases = 60, n_controls = 140)))
  expect_true(is.na(rr("grant", n_cases = 60, n_controls = 140)))
  expect_true(is.finite(rr("grant", baseline_risk = 0.2)))
  expect_true(is.finite(rr("metaumbrella_exp", baseline_risk = 0.2)))
})

test_that("jD-11: aggregate_df() cites Borenstein et al. (2009) for the outcomes and subgroups formulas", {
  rox <- .c6_fun("main_aggregate_df.R", "aggregate_df")
  pkg <- .c6_block("metaConvert.R", "^\"_PACKAGE\"")
  skip_if(is.null(rox), "no R sources in an installed package")
  expect_true(grepl("the formulas of Borenstein et al. (2009)", rox, fixed = TRUE))
  expect_true(grepl("@references Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R. (2009)",
                    rox, fixed = TRUE))
  expect_true(grepl("the formulas of Borenstein et al. (2009)", pkg, fixed = TRUE))
  expect_true(grepl("@references Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R. (2009)",
                    pkg, fixed = TRUE))
  # the formulas: the mean of correlated outcomes with Var = (sum V + r sum_{i != j} sqrt(Vi Vj)) / m^2,
  # and the inverse-variance mean of independent subgroups
  x <- data.frame(id = 1, es = c(0.2, 0.4, 0.9), se = c(0.10, 0.15, 0.20))
  v <- x$se^2
  o <- suppressWarnings(aggregate_df(x, dependence = "outcomes", cor_unit = 0.6, agg_fact = "id"))
  cross <- sum(outer(sqrt(v), sqrt(v))) - sum(v)
  expect_equal(o$es, mean(x$es), tolerance = 1e-12)
  expect_equal(o$se, sqrt((sum(v) + 0.6 * cross) / 9), tolerance = 1e-12)
  s <- suppressWarnings(aggregate_df(x, dependence = "subgroups", agg_fact = "id"))
  expect_equal(s$es, sum(x$es / v) / sum(1 / v), tolerance = 1e-12)
  expect_equal(s$se, sqrt(1 / sum(1 / v)), tolerance = 1e-12)
})

# Handed over by C1 (fix/C1/handoff.md): the rotation gate of .or_to_rr() and the memory of the
# metaumbrella search and of the imputed SE of es_from_or().
.c6_warnings <- function(expr) {
  ws <- list()
  v <- withCallingHandlers(expr, warning = function(w) {
    ws[[length(ws) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  list(value = v, warnings = ws)
}

test_that("jI-07: the rotation refusal of or_to_rr is a row warning with its record, which convert_df() collects", {
  for (m in c("metaumbrella_exp", "metaumbrella_cases")) {
    r <- if (m == "metaumbrella_exp") {
      .c6_warnings(es_from_or_ci(or = 4.22, or_ci_lo = 0.45, or_ci_up = 39.59, n_exp = 40, n_nexp = 40,
                                 or_to_rr = m))
    } else {
      .c6_warnings(es_from_or_ci(or = 4.22, or_ci_lo = 0.45, or_ci_up = 39.59, n_cases = 5, n_controls = 5,
                                 or_to_rr = m))
    }
    expect_true(is.na(r$value$logrr), info = m)
    rot <- Filter(function(w) inherits(w, "mcv_row_warning") && !is.null(w$record) &&
                    identical(as.character(w$record$cause), "rotation"), r$warnings)
    expect_length(rot, 1)
    if (length(rot)) {
      rec <- rot[[1]]$record
      expect_identical(as.character(rec$kind), "or_rr_fit")
      expect_identical(as.character(rec$method), m)
      expect_identical(as.character(rec$direction), "or_to_rr")
      pair <- if (m == "metaumbrella_exp") "n_exp == n_nexp \\(here both are 40\\)" else
        "n_cases == n_controls \\(here both are 5\\)"
      expect_match(conditionMessage(rot[[1]]), paste0("not identified when ", pair))
    }
  }
  # convert_df() collects it: the refused row is in the record, and the row beside it keeps its
  # risk ratio, that of the trial 4/40 against 1/39
  dat <- data.frame(study_id = 1:2, or = 4.22, or_ci_lo = 0.45, or_ci_up = 39.59,
                    n_exp = 40, n_nexp = c(40, 39))
  res <- suppressWarnings(suppressMessages(convert_df(dat, measure = "rr", or_to_rr = "metaumbrella_exp",
                                                      verbose = FALSE)))
  ref <- attr(res, "or_rr_fit_refused")
  expect_true(is.data.frame(ref))
  expect_identical(as.character(ref$cause[ref$row == 1]), "rotation")
  s <- .c6_summ(dat, measure = "rr", or_to_rr = "metaumbrella_exp")
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], (4 / 40) / (1 / 39), tolerance = 1e-10)
})

test_that("jH-08 (C7's H-C7-2): the regression routes say that sd_iv and unit_increase_iv are read under mathur only", {
  num <- function(x) unlist(x[vapply(x, is.numeric, TRUE)])
  calls <- list(
    function(...) es_from_linreg_t(linreg_t = c(2.5, 1.8), n_sample = 100, n_covariates = 2, ...),
    function(...) es_from_linreg_b_se(linreg_b = c(1.5, 0.9), linreg_b_se = 0.6, n_sample = 100,
                                      n_covariates = 2, ...),
    function(...) es_from_linreg_b_ci(linreg_b = c(1.5, 0.9), linreg_b_ci_lo = c(0.3, -0.2),
                                      linreg_b_ci_up = c(2.7, 2.0), n_sample = 100, n_covariates = 2, ...),
    function(...) es_from_linreg_b_pval(linreg_b = c(1.5, 0.9), linreg_b_pval = c(0.01, 0.2), n_sample = 100,
                                        n_covariates = 2, ...))
  for (k in seq_along(calls)) {
    lab <- paste("route", k)
    plain <- .c6_warnings(calls[[k]]())
    given <- .c6_warnings(calls[[k]](sd_iv = c(3, NA), unit_increase_iv = c(NA, 2)))
    msgs <- vapply(given$warnings, conditionMessage, "")
    expect_true(any(grepl("'sd_iv' and 'unit_increase_iv' are read only under cor_to_smd = \"mathur\", so the values given on rows 1, 2 are not used",
                          msgs, fixed = TRUE)), info = lab)
    expect_equal(num(given$value), num(plain$value), info = lab)   # nothing is read, nothing moves
    under <- .c6_warnings(calls[[k]](sd_iv = 3, unit_increase_iv = 1, cor_to_smd = "mathur"))
    expect_false(any(grepl("read only under", vapply(under$warnings, conditionMessage, ""))), info = lab)
  }
  # convert_df() names the rows of the data
  dat <- data.frame(study_id = 1:4, linreg_t = c(NA, 2.5, NA, 1.8), linreg_b = c(1.5, NA, NA, NA),
                    linreg_b_se = c(0.6, NA, NA, NA), n_sample = 100, n_covariates = 2,
                    sd_iv = c(3, NA, NA, 3), pearson_r = c(NA, NA, 0.3, NA))
  r <- .c6_warnings(convert_df(dat, measure = "rp", verbose = FALSE))
  msgs <- vapply(r$warnings, conditionMessage, "")
  expect_true(any(grepl("so the value given on row 4 is not used", msgs, fixed = TRUE)))
  expect_true(any(grepl("so the value given on row 1 is not used", msgs, fixed = TRUE)))
  expect_false(any(grepl("given on row 2 ", msgs, fixed = TRUE)))
  # the pages say so
  for (fn in c("es_from_linreg_t", "es_from_linreg_b_se", "es_from_linreg_b_ci", "es_from_linreg_b_pval")) {
    rox <- .c6_fun("es_from_REGRESSION.R", fn)
    if (is.null(rox)) next
    # re-pinned on 2026-12-03 (the help pages in the maintainer's style): "is ignored (with a warning)"
    expect_true(grepl("used only by `cor_to_smd = \"mathur\"`. A value given under another formula is ignored (with a warning)",
                      rox, fixed = TRUE), info = fn)
  }
})

test_that("jI-04: the metaumbrella search and the imputed SE of es_from_or() do not stop or stall at registry sizes", {
  # the search can be skipped: .or_to_rr() never reads a searched table (this call errors on
  # 0222fd2, before any large call below can run there)
  for (f in c(".estimate_n_from_or_and_n_exp", ".estimate_n_from_or_and_n_cases")) {
    fn <- get(f, asNamespace("metaConvert"))
    t0 <- proc.time()[["elapsed"]]
    tab <- if (f == ".estimate_n_from_or_and_n_exp") fn(1.25, 0.001, 4e8, 4e8 - 1e5, search = FALSE) else
      fn(1.25, 0.001, 4e8, 1.6e9, search = FALSE)
    expect_lt(proc.time()[["elapsed"]] - t0, 2)
    expect_false(isTRUE(attr(tab, "solved")), info = f)
    expect_true(all(is.na(unlist(tab))), info = f)
    # the default still searches, as the callers that read the searched table expect
    s <- fn(2, 1 / 12 + 1 / 38 + 1 / 6 + 1 / 44, 50, 50)
    expect_true(all(is.finite(unlist(s))), info = f)
  }
  # a row of 400 million per group: the risk ratio is NA, quickly (the search used to enumerate
  # 0:n_exp in some ten vectors and stopped the run under 4 Gb from 50 million)
  t0 <- proc.time()[["elapsed"]]
  r <- suppressWarnings(es_from_or_ci(or = 1.25, or_ci_lo = 1.17, or_ci_up = 1.33, n_exp = 4e8,
                                      n_nexp = 4e8 - 1e5, or_to_rr = "metaumbrella_exp"))
  expect_lt(proc.time()[["elapsed"]] - t0, 3)
  expect_true(is.na(r$logrr))
  # the imputed SE of es_from_or(): computed in blocks, the same mean as in one block
  n <- 1500001
  ce <- 1:(n - 1); cn <- n - ce
  ctl <- round(4 * n / (1 + cn * 1.25 / ce)); ctl[ctl < 1 | ctl > 4 * n - 1] <- NA
  ref <- sqrt(mean(1 / ce + 1 / cn + 1 / ctl + 1 / (4 * n - ctl), na.rm = TRUE))
  expect_equal(.se_from_or(c(1.25, n, 4 * n))$se, ref, tolerance = 1e-13)
  # and not at all above 100 million cases, with a warning, while the other rows keep theirs
  t0 <- proc.time()[["elapsed"]]
  r <- .c6_warnings(es_from_or(or = c(1.25, 2), n_cases = c(1.5e9, 40), n_controls = c(6e9, 60)))
  expect_lt(proc.time()[["elapsed"]] - t0, 3)
  expect_true(is.na(r$value$logor_se[1]))
  expect_true(is.finite(r$value$logor_se[2]))
  expect_true(any(vapply(r$warnings, function(w) grepl("not computed above 100 million cases",
                                                      conditionMessage(w), fixed = TRUE), TRUE)))
})
