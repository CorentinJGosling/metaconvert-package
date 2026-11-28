# Broad audit of 59f8bb0 (2026-11-16), corrector K6: continuous routes, correlations,
# regression. Every block fails on audit/2026-11-16-audit-large/tree_59f8bb0 and passes on the
# corrected tree (audit/2026-11-16-audit-large/fix/K6/proof_pre.txt, proof_new.txt).

skip_on_cran()

.k6_q <- function(x) suppressWarnings(suppressMessages(x))
.k6_summ <- function(dat, ...) {
  out <- NULL
  utils::capture.output(out <- .k6_q(summary(.k6_q(convert_df(dat, verbose = FALSE, ...)),
                                             flags = TRUE, guidance = TRUE)))
  out
}
# Hedges' J, exact, written out here (gamma form)
.k6_j <- function(df) gamma(df / 2) / (sqrt(df / 2) * gamma((df - 1) / 2))
# The roxygen block that documents a function, read from the R/ sources of the package loaded
.k6_rox <- function(file, fun) {
  path <- system.file("R", file, package = "metaConvert")
  if (!nzchar(path)) return(NULL)
  x <- readLines(path, warn = FALSE)
  i <- grep(paste0("^", fun, " *<- *function"), x)[1]
  j <- i - 1
  while (j > 0 && grepl("^#'", x[j])) j <- j - 1
  gsub("[[:space:]]+", " ", paste(sub("^#' ?", "", x[(j + 1):(i - 1)]), collapse = " "))
}

test_that("hE-01: no zero standard error from SDs of 0 on the sisters of es_from_means_sd()", {
  # every SD of the row at 0: the variance of the difference is 0, so there is no standard
  # error (es_from_means_sd() rule): NA, not 0 with a zero-width interval
  a <- .k6_q(es_from_ancova_means_sd(20, 20, 10, 8, 0, 0, .5, 1))
  expect_equal(a$md, 2)
  expect_true(is.na(a$md_se)); expect_true(is.na(a$md_ci_lo)); expect_true(is.na(a$md_ci_up))
  b <- .k6_q(es_from_means_sd_pre_post(10, 12, 0, 0, 10, 10.5, 0, 0, 20, 20, .6, .6))
  expect_equal(b$md, 1.5); expect_true(is.na(b$md_se)); expect_true(is.na(b$md_ci_lo))
  cc <- .k6_q(es_from_mean_change_sd(2, 0, 0.5, 0, .6, .6, 20, 20))
  expect_equal(cc$md, 1.5); expect_true(is.na(cc$md_se))
  d1 <- .k6_q(es_from_means_sd_pre_post_single_group(10, 12, 0, 0, 20, .6))
  expect_equal(d1$mdw, 2); expect_true(is.na(d1$mdw_se)); expect_true(is.na(d1$mdw_ci_lo))
  e1 <- .k6_q(es_from_mean_change_sd_single_group(2, 0, 20, .6))
  expect_equal(e1$mdw, 2); expect_true(is.na(e1$mdw_se))
  # one SD of 0 is data (the other arm's variance remains), as in es_from_means_sd()
  f1 <- .k6_q(es_from_mean_change_sd(2, 0, 0.5, 3, .6, .6, 20, 20))
  expect_equal(f1$md_se, sqrt(9 / 20))
  # through convert_df(correct_inputs = FALSE), which keeps the SDs of 0: no estimate
  x <- data.frame(study_id = c("pp", "chg"), mean_pre_exp = c(10, NA), mean_exp = c(12, NA),
                  mean_pre_sd_exp = c(0, NA), mean_sd_exp = c(0, NA), mean_pre_nexp = c(10, NA),
                  mean_nexp = c(10.5, NA), mean_pre_sd_nexp = c(0, NA), mean_sd_nexp = c(0, NA),
                  mean_change_exp = c(NA, 2), mean_change_sd_exp = c(NA, 0),
                  mean_change_nexp = c(NA, .5), mean_change_sd_nexp = c(NA, 0),
                  n_exp = 20, n_nexp = 20)
  s <- .k6_summ(x, measure = "md", correct_inputs = FALSE, selection_auto = "paired")
  expect_true(all(is.na(s$se_crude) | s$se_crude > 0))
  expect_true(all(is.na(s$es_crude)))
  s2 <- .k6_summ(data.frame(study_id = "a", mean_change_exp = 2, mean_change_sd_exp = 0,
                            n_exp = 20), measure = "mdw", correct_inputs = FALSE)
  expect_true(is.na(s2$es_crude))
})

test_that("hE-02: two groups of one participant give no d from eta-squared, a point-biserial r or a regression coefficient", {
  # F = eta^2 df / (1 - eta^2), h = df / n1 + df / n2 and the within variance / (N - 2) do not
  # exist at N - 2 = 0: no estimate, not d = 0 with the two-group SE
  for (a in list(.k6_q(es_from_etasq(0.2, 1, 1)), .k6_q(es_from_etasq(0.9, 1, 1)),
                 .k6_q(es_from_pt_bis_r(c(.5, -.9), 1, 1)),
                 .k6_q(es_from_beta_unstd(0.7, 0.98, 1, 1)),
                 .k6_q(es_from_beta_std(0.35, 0.98, 1, 1)))) {
    expect_true(all(is.na(a$d))); expect_true(all(is.na(a$d_se)))
    expect_true(all(is.na(a$logor))); expect_true(all(is.na(a$logor_se)))
  }
  # one degree of freedom left: the estimate is kept, d = sqrt(eta^2 / (1 - eta^2) df (1/n1 + 1/n2))
  expect_equal(.k6_q(es_from_etasq(0.2, 2, 1))$d, sqrt(0.2 / 0.8 * 1 * (1 / 2 + 1)))
  expect_equal(.k6_q(es_from_pt_bis_r(0.5, 2, 1))$d, 0.5 * sqrt(1 / 2 + 1) / sqrt(0.75))
  # through convert_df() + summary(), under d and or
  x <- data.frame(study_id = c("etasq", "beta_unstd", "pt_bis_r"), n_exp = 1, n_nexp = 1,
                  etasq = c(.2, NA, NA), beta_unstd = c(NA, .7, NA), sd_dv = c(NA, .98, NA),
                  pt_bis_r = c(NA, NA, .5))
  for (m in c("d", "or")) {
    s <- .k6_summ(x, measure = m)
    expect_true(all(is.na(s$es_crude)), info = m)
  }
})

test_that("hE-03: a mean difference whose standard error the study reports needs no group size", {
  z <- qnorm(.975)
  a <- .k6_q(es_from_md_se(md = 2, md_se = 0.5, n_exp = NA, n_nexp = NA))
  expect_equal(c(a$md, a$md_se, a$md_ci_lo, a$md_ci_up), c(2, 0.5, 2 - z * 0.5, 2 + z * 0.5))
  expect_true(is.na(a$d))   # no size, no SD, no standardized difference
  expect_equal(.k6_q(es_from_means_se(12, 0.4, 10, 0.3, NA, NA))$md_se, sqrt(.4^2 + .3^2))
  expect_equal(.k6_q(es_from_means_se(12, 0.4, 10, 0.3, NA, NA, reverse_means = TRUE))$md, -2)
  expect_equal(.k6_q(es_from_ancova_md_se(2, 0.5, n_exp = NA, n_nexp = NA))$md_se, 0.5)
  expect_equal(.k6_q(es_from_ancova_means_se(NA, NA, 12, 10, 0.4, 0.3))$md_se, 0.5)
  b <- .k6_q(es_from_mean_change_se(2, 0.4, 0.5, 0.3, n_exp = NA, n_nexp = NA))
  expect_equal(c(b$md, b$md_se), c(1.5, 0.5))
  cc <- .k6_q(es_from_mean_change_se_single_group(2, 0.4, n_exp = NA))
  expect_equal(c(cc$mdw, cc$mdw_se, cc$mdw_ci_lo), c(2, 0.4, 2 - z * 0.4))
  # pre/post means and SEs: se_pre^2 + se_post^2 - 2 r se_pre se_post
  d1 <- .k6_q(es_from_means_se_pre_post_single_group(10, 12, 0.3, 0.4, n_exp = NA, r_pre_post_exp = .5))
  expect_equal(d1$mdw_se, sqrt(.09 + .16 - 2 * .5 * .3 * .4))
  e1 <- .k6_q(es_from_means_se_pre_post(10, 12, 0.3, 0.4, 10, 10.5, 0.3, 0.3, NA, NA, .5, .5))
  expect_equal(e1$md_se, sqrt(.09 + .16 - .12 + .09 + .09 - .09))
  f1 <- .k6_q(es_from_plot_means(n_exp = NA, n_nexp = NA, plot_mean_exp = 12, plot_mean_nexp = 10,
                                 plot_mean_se_lo_exp = 11.6, plot_mean_se_up_exp = 12.4,
                                 plot_mean_se_lo_nexp = 9.7, plot_mean_se_up_nexp = 10.3))
  expect_equal(f1$md_se, 0.5)
  # with the sizes, the interval stays on t with the df of the design
  g1 <- .k6_q(es_from_md_se(md = 2, md_se = 0.5, n_exp = 30, n_nexp = 30))
  expect_equal(c(g1$md_se, g1$md_ci_lo), c(0.5, 2 - qt(.975, 58) * 0.5))
  # a negative covariate count still gives no adjusted md (A-01)
  expect_true(is.na(.k6_q(es_from_ancova_md_se(2, 0.5, n_cov_ancova = -1, n_exp = NA, n_nexp = NA))$md))
  # through convert_df() + summary(): the value a user md with the same SE gives
  x <- data.frame(study_id = c("means_se", "ancova_means_se", "change_se", "md_se", "user"),
    mean_exp = c(12, NA, NA, NA, NA), mean_nexp = c(10, NA, NA, NA, NA),
    mean_se_exp = c(.4, NA, NA, NA, NA), mean_se_nexp = c(.3, NA, NA, NA, NA),
    ancova_mean_exp = c(NA, 12, NA, NA, NA), ancova_mean_nexp = c(NA, 10, NA, NA, NA),
    ancova_mean_se_exp = c(NA, .4, NA, NA, NA), ancova_mean_se_nexp = c(NA, .3, NA, NA, NA),
    mean_change_exp = c(NA, NA, 2.5, NA, NA), mean_change_se_exp = c(NA, NA, .4, NA, NA),
    mean_change_nexp = c(NA, NA, .5, NA, NA), mean_change_se_nexp = c(NA, NA, .3, NA, NA),
    md = c(NA, NA, NA, 2, NA), md_se = c(NA, NA, NA, .5, NA),
    user_es_crude = c(NA, NA, NA, NA, 2), user_se_crude = c(NA, NA, NA, NA, .5),
    user_es_original_measure_crude = c(NA, NA, NA, NA, "md"))
  s <- .k6_summ(x, measure = "md", selection_auto = "paired")
  es <- ifelse(is.na(s$es_crude), s$es_adjusted, s$es_crude)
  se <- ifelse(is.na(s$se_crude), s$se_adjusted, s$se_crude)
  expect_equal(es, rep(2, 5))
  expect_equal(se, rep(0.5, 5))
  expect_equal(s$es_ci_lo_crude[4], s$es_ci_lo_crude[5])
  expect_false(any(grepl("CI width", c(s$flags_crude, s$flags_adjusted))))
  s2 <- .k6_summ(data.frame(study_id = c("chg", "pp"), mean_change_exp = c(2, NA),
                            mean_change_se_exp = c(.4, NA), mean_pre_exp = c(NA, 10),
                            mean_exp = c(NA, 12), mean_pre_se_exp = c(NA, .3),
                            mean_se_exp = c(NA, .4), r_pre_post_exp = c(NA, .5)),
                 measure = "mdw")
  expect_equal(s2$es_crude, c(2, 2))
  expect_equal(s2$se_crude, c(0.4, sqrt(.09 + .16 - .12)))
})

test_that("hE-05: a group of one participant gives the mean difference no standard error on the endpoint routes", {
  a <- .k6_q(es_from_means_sd(10, 2, 8, 2.5, 1, 20))
  expect_equal(a$md, 2); expect_true(is.na(a$md_se)); expect_true(is.na(a$md_ci_lo))
  expect_equal(a$d, 2 / 2.5)   # standardized by the other group's SD
  b <- .k6_q(es_from_ancova_means_sd(1, 20, 10, 8, 2, 2.5, .5, 1))
  expect_equal(b$md, 2); expect_true(is.na(b$md_se))
  cc <- .k6_q(es_from_means_se(10, 2, 8, 2.5 / sqrt(20), 1, 20))
  expect_true(is.na(cc$md_se))
  s <- .k6_summ(data.frame(study_id = "a", n_exp = 1, n_nexp = 20, mean_exp = 10, mean_nexp = 8,
                           mean_sd_exp = 2, mean_sd_nexp = 2.5), measure = "md")
  expect_true(is.na(s$es_crude))
})

test_that("hE-09: the SD of a group of one participant is not read, so a blank cell gives the d of the other group's SD", {
  j19 <- .k6_j(19)
  for (sd1 in c(NA, 2, 7)) {
    a <- .k6_q(es_from_means_sd(10, sd1, 8, 2.5, 1, 20))
    lab <- paste("SD of the group of one:", sd1)
    expect_equal(a$d, (10 - 8) / 2.5, info = lab)
    expect_equal(a$g, j19 * 0.8, info = lab)
    expect_equal(a$d_se, sqrt(1 + 1 / 20 + 0.8^2 / (2 * 21)), info = lab)
    expect_equal(a$md, 2, info = lab)
  }
  # the ANCOVA sister: pooled residual SD = the other group's, d on the marginal scale
  for (sd1 in c(NA, 2)) {
    b <- .k6_q(es_from_ancova_means_sd(1, 20, 10, 8, sd1, 2.5, .5, 1))
    expect_equal(b$d, 2 / (2.5 / sqrt(1 - .25)), info = paste("SD of the group of one:", sd1))
  }
  # Glass's delta with a control group of one participant has no standardizer
  expect_true(is.na(.k6_q(es_from_means_sd(10, 2, 8, 2.5, 20, 1, smd_denom = "glass"))$d))
  # through convert_df() + summary(): the blank cell gives the estimate the typed SD gives
  x <- data.frame(study_id = c("blank", "typed"), n_exp = 1, n_nexp = 20, mean_exp = 10,
                  mean_nexp = 8, mean_sd_exp = c(NA, 7), mean_sd_nexp = 2.5)
  s <- .k6_summ(x, measure = "g")
  expect_equal(s$es_crude, rep(j19 * 0.8, 2))
  expect_equal(s$se_crude, rep(j19 * sqrt(1 + 1 / 20 + 0.64 / 42), 2))
})

test_that("hE-10: Glass's delta with a control group of two keeps d and its standard error", {
  vd <- 1 / 20 + 1 / 2 + 0.8^2 / (2 * 2)   # metafor SMD1, correct = FALSE, vtype LS2
  a <- .k6_q(es_from_means_sd(10, 2, 8, 2.5, 20, 2, smd_denom = "glass"))
  expect_equal(c(a$d, a$d_se), c(0.8, sqrt(vd)))
  expect_true(is.na(a$g))   # J(1) does not exist
  expect_equal(a$logor_se, sqrt(vd) * pi / sqrt(3))
  if (requireNamespace("metafor", quietly = TRUE)) {
    m <- metafor::escalc("SMD1", m1i = 10, sd1i = 2, n1i = 20, m2i = 8, sd2i = 2.5, n2i = 2,
                         correct = FALSE, vtype = "LS2")
    expect_equal(c(a$d, a$d_se), c(as.numeric(m$yi), sqrt(as.numeric(m$vi))), tolerance = 1e-10)
  }
  # the variance of d of the other convention is var(g) / J^2, which does not exist at one df
  expect_true(is.na(.k6_q(es_from_means_sd(10, 2, 8, 2.5, 20, 2, smd_denom = "glass",
                                           smd_var = "hedges_olkin"))$d_se))
  x <- data.frame(study_id = "a", n_exp = 20, n_nexp = 2, mean_exp = 10, mean_nexp = 8,
                  mean_sd_exp = 2, mean_sd_nexp = 2.5)
  s <- .k6_summ(x, measure = "d", smd_denom = "glass")
  expect_equal(c(s$es_crude, s$se_crude), c(0.8, sqrt(vd)))
  s2 <- .k6_summ(x, measure = "or", smd_denom = "glass")
  expect_equal(c(log(s2$es_crude), s2$se_crude), c(0.8, sqrt(vd)) * pi / sqrt(3))
})

test_that("hD-03: under smd_var = 'hedges_olkin' r and z keep the 'borenstein' variance at one degree of freedom", {
  routes <- list(
    mean_change = function(sv) es_from_mean_change_sd(mean_change_exp = 4, mean_change_sd_exp = 5,
      mean_change_nexp = 1, mean_change_sd_nexp = 4.5, n_exp = 2, n_nexp = 2,
      r_pre_post_exp = .6, r_pre_post_nexp = .6, smd_var = sv),
    pre_post_one = function(sv) es_from_means_sd_pre_post_single_group(10, 13, 4, 5, 2, .6, smd_var = sv),
    paired_t = function(sv) es_from_paired_t(3, 1, 2, 2, .6, .6, smd_var = sv),
    paired_t_one = function(sv) es_from_paired_t_single_group(1, 2, .6, smd_var = sv),
    ancova_t = function(sv) es_from_ancova_t(ancova_t = 2.2, cov_outcome_r = .4, n_cov_ancova = 17,
                                             n_exp = 10, n_nexp = 10, smd_var = sv),
    cohen_d = function(sv) es_from_cohen_d(cohen_d = .5, n_exp = 2, n_nexp = 1, smd_var = sv),
    glass = function(sv) es_from_means_sd(10, 2, 8, 2.5, 20, 2, smd_denom = "glass", smd_var = sv))
  for (k in names(routes)) {
    ho <- .k6_q(routes[[k]]("hedges_olkin")); bo <- .k6_q(routes[[k]]("borenstein"))
    for (v in c("r", "r_se", "r_ci_lo", "r_ci_up", "z", "z_se", "z_ci_lo", "z_ci_up")) {
      expect_true(is.finite(bo[[v]]), info = paste(k, v))
      expect_equal(ho[[v]], bo[[v]], info = paste(k, v))
    }
  }
  # the values of the audit (the default convention, unchanged)
  mc <- .k6_q(routes$mean_change("hedges_olkin"))
  expect_equal(c(mc$r_se, mc$z_se), c(0.5879, 0.7214), tolerance = 1e-3)
  an <- .k6_q(routes$ancova_t("hedges_olkin"))
  expect_equal(c(an$r, an$r_se, an$z, an$z_se), c(0.538, 0.2047, 0.6013, 0.288), tolerance = 1e-3)
  # d, g and the log OR keep the convention smd_var selects (no J at one df: no SE)
  expect_true(is.na(mc$d_se)); expect_true(is.na(mc$logor_se))
  # through convert_df() + summary() under measure = "z"
  x <- data.frame(study_id = c("chg", "anc"), n_exp = c(2, 10), n_nexp = c(2, 10),
                  mean_change_exp = c(4, NA), mean_change_sd_exp = c(5, NA),
                  mean_change_nexp = c(1, NA), mean_change_sd_nexp = c(4.5, NA),
                  r_pre_post_exp = c(.6, NA), r_pre_post_nexp = c(.6, NA),
                  ancova_t = c(NA, 2.2), cov_outcome_r = c(NA, .4), n_cov_ancova = c(NA, 17))
  s_ho <- .k6_summ(x, measure = "z", smd_var = "hedges_olkin", split_adjusted = FALSE)
  s_bo <- .k6_summ(x, measure = "z", split_adjusted = FALSE)
  expect_true(all(is.finite(s_bo$es)))
  expect_equal(s_ho$es, s_bo$es)
  expect_equal(s_ho$se, s_bo$se)
})

test_that("hX-02: the regression routes return no r or z column other than their partial correlation", {
  t <- 4.516741
  a <- .k6_q(es_from_linreg_t(linreg_t = t, n_sample = 30, n_covariates = 0))
  expect_equal(a$rp, t / sqrt(t^2 + 28))
  expect_equal(a$zp, atanh(t / sqrt(t^2 + 28)))
  for (v in c("r", "r_se", "r_ci_lo", "r_ci_up", "z", "z_se", "z_ci_lo", "z_ci_up")) {
    expect_true(is.na(a[[v]]) || isTRUE(all.equal(a[[v]], a[[sub("^(r|z)", "\\1p", v)]])), info = v)
  }
  b <- .k6_q(es_from_linreg_b_se(linreg_b = 1.5, linreg_b_se = 0.6, n_sample = 4, n_covariates = 0))
  expect_true(is.na(b$r) || abs(b$r) <= 1)
  expect_true(is.na(b$r) || isTRUE(all.equal(b$r, b$rp)))
})

test_that("hI-04: the paired d page says its convert_df() rule holds for the default hierarchy", {
  rox <- .k6_rox("es_from_PAIRED_D.R", "es_from_paired_d_single_group")
  skip_if(is.null(rox), "no R sources in an installed package")
  expect_true(grepl("With the default hierarchy, [convert_df()] uses it only for a row", rox, fixed = TRUE))
  # what the sentence describes: es_selected = "minimum" can select the route beside the means
  rows <- data.frame(study_id = "a", n_exp = 30, mean_pre_exp = 20, mean_exp = 24,
                     mean_pre_sd_exp = 5, mean_sd_exp = 5.5, paired_d_exp = 0.45,
                     paired_d_type = "change_score")
  s1 <- .k6_summ(rows, measure = "dw")
  s2 <- .k6_summ(rows, measure = "dw", es_selected = "minimum")
  expect_equal(s1$info_used_crude, "means_sd_pre_post_single_group")
  expect_equal(s2$info_used_crude, "paired_d_single_group")
})

test_that("hI-05: the linreg_t page says the converted d carries the variance of the partial correlation", {
  rox <- .k6_rox("es_from_REGRESSION.R", "es_from_linreg_t")
  skip_if(is.null(rox), "no R sources in an installed package")
  expect_false(grepl("correlation as in [es_from_pearson_r()]", rox, fixed = TRUE))
  expect_true(grepl("Their standard errors carry the variances given above, not those of a bivariate correlation of `n_sample` participants",
                    rox, fixed = TRUE))
  # what the sentence describes: same d, a standard error larger by sqrt((n - 1) / (n - q - 2))
  l <- .k6_q(es_from_linreg_t(linreg_t = 1.2, n_sample = 25, n_covariates = 5))
  p <- .k6_q(es_from_pearson_r(pearson_r = l$rp, n_sample = 25))
  expect_equal(l$d, p$d)
  expect_equal(l$d_se / p$d_se, sqrt(24 / 18), tolerance = 1e-6)
})
