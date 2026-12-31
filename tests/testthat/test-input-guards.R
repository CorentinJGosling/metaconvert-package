## Guards against impossible dispersion / interval inputs (R/internal_guards.R).
##
## The point of this file is the SWEEP at the bottom: it walks every exported
## route that takes a standard deviation, a standard error or a confidence
## interval, corrupts one input at a time, and asserts that none of them can be
## made to emit a sign-flipped effect size, a negative standard error or a
## transposed output interval. The defect was originally fixed on six routes and
## missed on eleven more with exactly the same shape, so an enumerated list of
## known-bad cases is not enough -- a new route must be caught automatically.

test_that(".positive_or_na() and .ci_width() behave", {
  expect_equal(.positive_or_na(c(2, -2, 0, NA)), c(2, NA, NA, NA))
  expect_identical(.positive_or_na(NULL), NULL)
  expect_identical(.positive_or_na(numeric(0)), numeric(0))
  # a transposed interval describes the same interval, so the same width
  expect_equal(.ci_width(3, 5), .ci_width(5, 3))
  expect_equal(.ci_width(-1, 1), 2)
  expect_equal(.ci_lower(5, 3), 3)
  expect_equal(.ci_upper(5, 3), 5)
  expect_true(is.na(.ci_lower(NA, 3)))
})

test_that("a transposed CI gives the same result as the correctly ordered one", {
  a <- es_from_md_ci(md = 4, md_ci_lo = 3, md_ci_up = 5, n_exp = 50, n_nexp = 50)
  b <- es_from_md_ci(md = 4, md_ci_lo = 5, md_ci_up = 3, n_exp = 50, n_nexp = 50)
  expect_equal(a$d, b$d); expect_equal(a$d_se, b$d_se)

  a <- es_from_linreg_b_ci(linreg_b = 2, linreg_b_ci_lo = 1, linreg_b_ci_up = 3,
                           n_sample = 100, n_covariates = 1, sd_iv = 1.5)
  b <- es_from_linreg_b_ci(linreg_b = 2, linreg_b_ci_lo = 3, linreg_b_ci_up = 1,
                           n_sample = 100, n_covariates = 1, sd_iv = 1.5)
  expect_equal(a$d, b$d); expect_equal(a$d_se, b$d_se)
  expect_gt(a$d, 0)   # and it points the same way as the coefficient

  a <- suppressWarnings(es_from_or_ci(or = 2, or_ci_lo = 1.2, or_ci_up = 3.3, n_exp = 40, n_nexp = 60))
  b <- suppressWarnings(es_from_or_ci(or = 2, or_ci_lo = 3.3, or_ci_up = 1.2, n_exp = 40, n_nexp = 60))
  expect_equal(a$logor_se, b$logor_se)
  expect_gt(b$logor_se, 0)
})

test_that("a non-positive dispersion blanks the row instead of flipping the sign", {
  # the five routes that DIVIDE by the supplied dispersion
  expect_true(is.na(es_from_means_sd_pooled(mean_exp = 10, mean_nexp = 6,
    mean_sd_pooled = -2, n_exp = 50, n_nexp = 50)$d))
  expect_true(is.na(es_from_means_sd_pooled(mean_exp = 10, mean_nexp = 6,
    mean_sd_pooled = 0, n_exp = 50, n_nexp = 50)$d))
  expect_true(is.na(es_from_ancova_means_sd_pooled_adj(ancova_mean_exp = 10,
    ancova_mean_nexp = 6, ancova_mean_sd_pooled = -2, cov_outcome_r = .3,
    n_cov_ancova = 1, n_exp = 50, n_nexp = 50)$d))
  expect_true(is.na(es_from_ancova_means_sd_pooled_crude(ancova_mean_exp = 10,
    ancova_mean_nexp = 6, mean_sd_pooled = -2, cov_outcome_r = .3,
    n_cov_ancova = 1, n_exp = 50, n_nexp = 50)$d))
  expect_true(is.na(es_from_linreg_b_se(linreg_b = 4, linreg_b_se = -0.4,
    n_sample = 100, n_covariates = 2, sd_iv = 1)$d))
  expect_true(is.na(es_from_md_sd(md = 4, md_sd = -2, n_exp = 50, n_nexp = 50)$d))

  # ... and the three that only PROPAGATE it
  expect_true(is.na(suppressWarnings(es_from_or_se(or = 2, logor_se = -0.4,
    n_exp = 50, n_nexp = 50))$logor_se))
  expect_true(is.na(suppressWarnings(es_from_rr_se(rr = 1.6, logrr_se = -0.2,
    n_exp = 50, n_nexp = 50, baseline_risk = .25))$logrr_se))
  expect_true(is.na(suppressWarnings(es_from_rd_se(rd = .2, rd_se = -0.1,
    n_exp = 50, n_nexp = 50, baseline_risk = .3))$rd_se))
})

test_that("valid inputs are untouched by the guards", {
  a <- es_from_means_sd_pooled(mean_exp = 10, mean_nexp = 6, mean_sd_pooled = 2,
                               n_exp = 50, n_nexp = 50)
  expect_equal(a$d, 2)
  # a genuinely negative mean difference still gives a negative effect size
  b <- es_from_means_sd_pooled(mean_exp = 6, mean_nexp = 10, mean_sd_pooled = 2,
                               n_exp = 50, n_nexp = 50)
  expect_equal(b$d, -2)
  expect_gt(b$d_se, 0)
})

test_that("convert_df(correct_inputs = FALSE) no longer emits a sign-flipped ES", {
  d <- data.frame(study_id = c("ok", "bad"), mean_exp = c(10, 10),
                  mean_nexp = c(6, 6), mean_sd_pooled = c(2, -2),
                  n_exp = c(50, 50), n_nexp = c(50, 50))
  s <- suppressWarnings(suppressMessages(
    summary(convert_df(d, measure = "g", correct_inputs = FALSE, verbose = FALSE),
            flags = TRUE)))
  expect_gt(s$es_crude[1], 0)
  expect_true(is.na(s$es_crude[2]))
  # the Tier-1 flag still reports it: the guard contains, the flag informs
  expect_match(s$flags_crude[2], "mean_sd_pooled")
})

## ---------------------------------------------------------------------------
## The sweep.
## ---------------------------------------------------------------------------
test_that("no exported route can be made to emit a flipped ES, a negative SE or a transposed CI", {
  N1 <- 40; N2 <- 60
  B <- list(
    es_from_md_sd = list(md=4, md_sd=2, n_exp=N1, n_nexp=N2),
    es_from_md_se = list(md=4, md_se=0.4, n_exp=N1, n_nexp=N2),
    es_from_md_ci = list(md=4, md_ci_lo=3, md_ci_up=5, n_exp=N1, n_nexp=N2),
    es_from_ancova_md_sd = list(ancova_md=4, ancova_md_sd=2, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_ancova_md_sd_pooled_crude = list(ancova_md=4, mean_sd_pooled=2, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_ancova_md_sd_crude = list(ancova_md=4, mean_sd_exp=2, mean_sd_nexp=2.2, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_ancova_means_sd_crude = list(ancova_mean_exp=10, ancova_mean_nexp=6, mean_sd_exp=2, mean_sd_nexp=2.2, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_ancova_md_se = list(ancova_md=4, ancova_md_se=0.4, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_ancova_md_ci = list(ancova_md=4, ancova_md_ci_lo=3, ancova_md_ci_up=5, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_means_sd = list(mean_exp=10, mean_nexp=6, mean_sd_exp=2, mean_sd_nexp=2.2, n_exp=N1, n_nexp=N2),
    es_from_means_sd_pooled = list(mean_exp=10, mean_nexp=6, mean_sd_pooled=2, n_exp=N1, n_nexp=N2),
    es_from_means_se = list(mean_exp=10, mean_nexp=6, mean_se_exp=.4, mean_se_nexp=.3, n_exp=N1, n_nexp=N2),
    es_from_means_ci = list(mean_exp=10, mean_ci_lo_exp=9, mean_ci_up_exp=11, mean_nexp=6, mean_ci_lo_nexp=5, mean_ci_up_nexp=7, n_exp=N1, n_nexp=N2),
    ## Glass standardisers DIVIDE by the control SD, which the default pooled branch
    ## squares; the sweep ran the default only and missed a sign flip on all three
    ## (AUDIT-2026-09-07)
    es_from_means_sd_glass = list(mean_exp=10, mean_nexp=6, mean_sd_exp=2, mean_sd_nexp=2.2, n_exp=N1, n_nexp=N2, smd_denom="glass"),
    es_from_means_se_glass = list(mean_exp=10, mean_nexp=6, mean_se_exp=.4, mean_se_nexp=.3, n_exp=N1, n_nexp=N2, smd_denom="glass"),
    es_from_means_ci_glass = list(mean_exp=10, mean_ci_lo_exp=9, mean_ci_up_exp=11, mean_nexp=6, mean_ci_lo_nexp=5, mean_ci_up_nexp=7, n_exp=N1, n_nexp=N2, smd_denom="glass"),
    es_from_means_sd_glass_robust = list(mean_exp=10, mean_nexp=6, mean_sd_exp=2, mean_sd_nexp=2.2, n_exp=N1, n_nexp=N2, smd_denom="glass_robust"),
    es_from_means_se_glass_robust = list(mean_exp=10, mean_nexp=6, mean_se_exp=.4, mean_se_nexp=.3, n_exp=N1, n_nexp=N2, smd_denom="glass_robust"),
    es_from_means_ci_glass_robust = list(mean_exp=10, mean_ci_lo_exp=9, mean_ci_up_exp=11, mean_nexp=6, mean_ci_lo_nexp=5, mean_ci_up_nexp=7, n_exp=N1, n_nexp=N2, smd_denom="glass_robust"),
    es_from_ancova_means_sd = list(ancova_mean_exp=10, ancova_mean_nexp=6, ancova_mean_sd_exp=2, ancova_mean_sd_nexp=2.2, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_ancova_means_sd_pooled_adj = list(ancova_mean_exp=10, ancova_mean_nexp=6, ancova_mean_sd_pooled=2, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_ancova_means_sd_pooled_crude = list(ancova_mean_exp=10, ancova_mean_nexp=6, mean_sd_pooled=2, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_ancova_means_se = list(ancova_mean_exp=10, ancova_mean_nexp=6, ancova_mean_se_exp=.4, ancova_mean_se_nexp=.3, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_ancova_means_ci = list(ancova_mean_exp=10, ancova_mean_ci_lo_exp=9, ancova_mean_ci_up_exp=11, ancova_mean_nexp=6, ancova_mean_ci_lo_nexp=5, ancova_mean_ci_up_nexp=7, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_linreg_b_se = list(linreg_b=2, linreg_b_se=.5, n_sample=100, n_covariates=1, sd_iv=1.5, n_exp=N1, n_nexp=N2),
    es_from_linreg_b_ci = list(linreg_b=2, linreg_b_ci_lo=1, linreg_b_ci_up=3, n_sample=100, n_covariates=1, sd_iv=1.5, n_exp=N1, n_nexp=N2),
    es_from_or_se = list(or=2, logor_se=.3, n_exp=N1, n_nexp=N2),
    es_from_or_ci = list(or=2, or_ci_lo=1.2, or_ci_up=3.3, n_exp=N1, n_nexp=N2),
    es_from_rr_se = list(rr=1.6, logrr_se=.2, n_exp=N1, n_nexp=N2, baseline_risk=.25),
    es_from_rr_ci = list(rr=1.6, rr_ci_lo=1.1, rr_ci_up=2.3, n_exp=N1, n_nexp=N2, baseline_risk=.25),
    es_from_rd_se = list(rd=.2, rd_se=.05, n_exp=N1, n_nexp=N2, baseline_risk=.3),
    es_from_rd_ci = list(rd=.2, rd_ci_lo=.1, rd_ci_up=.3, n_exp=N1, n_nexp=N2, baseline_risk=.3),
    es_from_mean_change_sd = list(mean_change_exp=2, mean_change_sd_exp=3, mean_change_nexp=.5, mean_change_sd_nexp=3, n_exp=N1, n_nexp=N2, r_pre_post_exp=.6, r_pre_post_nexp=.6),
    es_from_mean_change_se = list(mean_change_exp=2, mean_change_se_exp=.4, mean_change_nexp=.5, mean_change_se_nexp=.4, n_exp=N1, n_nexp=N2, r_pre_post_exp=.6, r_pre_post_nexp=.6),
    es_from_mean_change_ci = list(mean_change_exp=2, mean_change_ci_lo_exp=1, mean_change_ci_up_exp=3, mean_change_nexp=.5, mean_change_ci_lo_nexp=-.5, mean_change_ci_up_nexp=1.5, n_exp=N1, n_nexp=N2, r_pre_post_exp=.6, r_pre_post_nexp=.6),
    es_from_mean_change_sd_single_group = list(mean_change_exp=2, mean_change_sd_exp=3, n_exp=N1, r_pre_post_exp=.6),
    es_from_mean_change_se_single_group = list(mean_change_exp=2, mean_change_se_exp=.4, n_exp=N1, r_pre_post_exp=.6),
    es_from_mean_change_ci_single_group = list(mean_change_exp=2, mean_change_ci_lo_exp=1, mean_change_ci_up_exp=3, n_exp=N1, r_pre_post_exp=.6),
    es_from_means_sd_pre_post = list(mean_pre_exp=8, mean_exp=10, mean_pre_sd_exp=3, mean_sd_exp=3, mean_pre_nexp=8, mean_nexp=8.5, mean_pre_sd_nexp=3, mean_sd_nexp=3, n_exp=N1, n_nexp=N2, r_pre_post_exp=.6, r_pre_post_nexp=.6),
    es_from_means_se_pre_post = list(mean_pre_exp=8, mean_exp=10, mean_pre_se_exp=.4, mean_se_exp=.4, mean_pre_nexp=8, mean_nexp=8.5, mean_pre_se_nexp=.4, mean_se_nexp=.4, n_exp=N1, n_nexp=N2, r_pre_post_exp=.6, r_pre_post_nexp=.6),
    es_from_means_ci_pre_post = list(mean_pre_exp=8, mean_exp=10, mean_pre_ci_lo_exp=7, mean_pre_ci_up_exp=9, mean_ci_lo_exp=9, mean_ci_up_exp=11, mean_pre_nexp=8, mean_nexp=8.5, mean_pre_ci_lo_nexp=7, mean_pre_ci_up_nexp=9, mean_ci_lo_nexp=7.5, mean_ci_up_nexp=9.5, n_exp=N1, n_nexp=N2, r_pre_post_exp=.6, r_pre_post_nexp=.6),
    es_from_means_sd_pre_post_single_group = list(mean_pre_exp=8, mean_exp=10, mean_pre_sd_exp=3, mean_sd_exp=3, n_exp=N1, r_pre_post_exp=.6),
    es_from_means_se_pre_post_single_group = list(mean_pre_exp=8, mean_exp=10, mean_pre_se_exp=.4, mean_se_exp=.4, n_exp=N1, r_pre_post_exp=.6),
    es_from_means_ci_pre_post_single_group = list(mean_pre_exp=8, mean_exp=10, mean_pre_ci_lo_exp=7, mean_pre_ci_up_exp=9, mean_ci_lo_exp=9, mean_ci_up_exp=11, n_exp=N1, r_pre_post_exp=.6),
    es_from_plot_means = list(plot_mean_exp=10, plot_mean_sd_lo_exp=8, plot_mean_sd_up_exp=12, plot_mean_nexp=6, plot_mean_sd_lo_nexp=4, plot_mean_sd_up_nexp=8, n_exp=N1, n_nexp=N2),
    es_from_plot_ancova_means = list(plot_ancova_mean_exp=10, plot_ancova_mean_sd_lo_exp=8, plot_ancova_mean_sd_up_exp=12, plot_ancova_mean_nexp=6, plot_ancova_mean_sd_lo_nexp=4, plot_ancova_mean_sd_up_nexp=8, cov_outcome_r=.3, n_cov_ancova=1, n_exp=N1, n_nexp=N2),
    es_from_user_crude    = list(user_es_measure_crude="d", user_es_crude=.6, user_ci_lo_crude=.2, user_ci_up_crude=1.0, n_exp=N1, n_nexp=N2),
    es_from_user_crude_se = list(user_es_measure_crude="d", user_es_crude=.6, user_se_crude=.2, n_exp=N1, n_nexp=N2),
    es_from_user_crude_or = list(user_es_measure_crude="or", user_es_crude=2, user_ci_lo_crude=1.2, user_ci_up_crude=3.3, n_exp=N1, n_nexp=N2),
    es_from_user_adj      = list(user_es_measure_adj="d", user_es_adj=.6, user_ci_lo_adj=.2, user_ci_up_adj=1.0, n_exp=N1, n_nexp=N2),
    es_from_user_adj_se   = list(user_es_measure_adj="d", user_es_adj=.6, user_se_adj=.2, n_exp=N1, n_nexp=N2),
    es_from_user_adj_or   = list(user_es_measure_adj="or", user_es_adj=2, user_ci_lo_adj=1.2, user_ci_up_adj=3.3, n_exp=N1, n_nexp=N2),
    ## AUDIT-2026-09-07 round 2: twelve routes taking a dispersion or an interval that
    ## the sweep never corrupted (sd_dv / sd_iv standardisers, the reliability SEs and
    ## intervals, the variability routes). sd_iv is read on cor_to_smd = "mathur" only.
    es_from_beta_std   = list(beta_std=.3, sd_dv=2, n_exp=N1, n_nexp=N2),
    es_from_beta_unstd = list(beta_unstd=.6, sd_dv=2, n_exp=N1, n_nexp=N2),
    es_from_pearson_r_mathur    = list(pearson_r=.3, n_sample=100, sd_iv=1.5, unit_increase_iv=1, unit_type="sd", cor_to_smd="mathur"),
    es_from_fisher_z_mathur     = list(fisher_z=.31, n_sample=100, sd_iv=1.5, unit_increase_iv=1, unit_type="sd", cor_to_smd="mathur"),
    es_from_spearman_rho_mathur = list(spearman_r=.3, n_sample=100, sd_iv=1.5, unit_increase_iv=1, unit_type="sd", cor_to_smd="mathur"),
    es_from_linreg_t_mathur     = list(linreg_t=2.5, n_sample=100, n_covariates=1, sd_iv=1.5, unit_increase_iv=1, unit_type="sd", cor_to_smd="mathur"),
    es_from_cronbach_alpha_se = list(cronbach_alpha=.85, n_sample=100, n_items=10, cronbach_alpha_se=.02),
    es_from_cronbach_alpha_ci = list(cronbach_alpha=.85, n_sample=100, n_items=10, cronbach_alpha_ci_lo=.80, cronbach_alpha_ci_up=.89),
    es_from_icc_se = list(icc=.85, n_sample=100, n_measurements=2, icc_se=.02),
    es_from_icc_ci = list(icc=.85, n_sample=100, n_measurements=2, icc_ci_lo=.80, icc_ci_up=.89),
    es_from_omega_se = list(omega=.85, omega_se=.02),
    es_from_omega_ci = list(omega=.85, omega_ci_lo=.80, omega_ci_up=.89),
    es_variab_from_means_sd = list(mean_exp=10, mean_nexp=6, mean_sd_exp=2, mean_sd_nexp=2.2, n_exp=N1, n_nexp=N2),
    es_variab_from_means_se = list(mean_exp=10, mean_nexp=6, mean_se_exp=.4, mean_se_nexp=.3, n_exp=N1, n_nexp=N2),
    es_variab_from_means_ci = list(mean_exp=10, mean_ci_lo_exp=9, mean_ci_up_exp=11, mean_nexp=6, mean_ci_lo_nexp=5, mean_ci_up_nexp=7, n_exp=N1, n_nexp=N2)
  )
  ## es_from_user_* appears several times under disambiguating list names; strip
  ## the suffix for THOSE only -- es_from_rd_se and friends are real route names.
  call1 <- function(fn, args) {
    if (grepl("^es_from_user_(crude|adj)_(se|or)$", fn)) fn <- sub("_(se|or)$", "", fn)
    fn <- sub("_glass(_robust)?$", "", fn)
    fn <- sub("_mathur$", "", fn)
    if (grepl("^es_from_(cronbach_alpha|icc|omega)_(se|ci)$", fn)) fn <- sub("_(se|ci)$", "", fn)
    suppressWarnings(suppressMessages(try(do.call(fn, args), silent = TRUE)))
  }
  prim <- function(e) {
    for (k in c("d", "logor", "logrr", "rd", "md"))
      if (!is.null(e[[k]]) && !is.na(e[[k]][1])) return(e[[k]][1])
    NA_real_
  }
  neg_se <- function(e) {
    k <- grep("_se$", names(e), value = TRUE)
    v <- suppressWarnings(as.numeric(unlist(lapply(k, function(x) e[[x]][1]))))
    any(v[!is.na(v)] < 0)
  }
  inv_ci <- function(e) {
    any(vapply(grep("_ci_lo$", names(e), value = TRUE), function(lo) {
      up <- sub("_ci_lo$", "_ci_up", lo)
      if (!up %in% names(e)) return(FALSE)
      a <- suppressWarnings(as.numeric(e[[lo]][1])); b <- suppressWarnings(as.numeric(e[[up]][1]))
      !is.na(a) && !is.na(b) && a > b
    }, TRUE))
  }
  check <- function(fn, label, e, p0) {
    p1 <- prim(e)
    expect_false(!is.na(p0) && !is.na(p1) && sign(p1) != sign(p0),
                 label = paste0(fn, " [", label, "] flips the effect size"))
    expect_false(neg_se(e), label = paste0(fn, " [", label, "] returns a negative SE"))
    expect_false(inv_ci(e), label = paste0(fn, " [", label, "] returns a transposed CI"))
  }

  n_cases <- 0L
  for (fn in names(B)) {
    base <- B[[fn]]
    ok <- call1(fn, base)
    expect_false(inherits(ok, "try-error"), label = paste0(fn, " baseline call"))
    if (inherits(ok, "try-error")) next
    p0 <- prim(ok); nm <- names(base)

    disp <- setdiff(nm[grepl("_sd$|_se$|_sd_exp$|_sd_nexp$|_se_exp$|_se_nexp$|_sd_pooled$|^user_se_|^sd_(dv|iv)$", nm)],
                    "pool_sd")
    for (a in disp) {
      b2 <- base; b2[[a]] <- -abs(b2[[a]])
      e <- call1(fn, b2); if (inherits(e, "try-error")) next
      check(fn, paste0(a, " < 0"), e, p0); n_cases <- n_cases + 1L
    }
    for (lo in nm[grepl("_ci_lo", nm)]) {
      up <- sub("_ci_lo", "_ci_up", lo); if (!up %in% nm) next
      b2 <- base; b2[[lo]] <- base[[up]]; b2[[up]] <- base[[lo]]
      e <- call1(fn, b2); if (inherits(e, "try-error")) next
      check(fn, paste0(lo, "/", up, " transposed"), e, p0); n_cases <- n_cases + 1L
    }
  }
  expect_gte(n_cases, 80L)   # guard against the sweep silently going empty (62 + the round-2 rows)
})

## ---- p-value sweep -----------------------------------------------------------
## The dispersion / interval sweep above never had a p-value column, which is how
## p > 1 survived on the statistic-inverting routes: qt(p/2, df, lower.tail = FALSE)
## is NEGATIVE for p/2 > 0.5, so p = 1.5 came back as a sign-flipped effect size
## with a healthy standard error. A p-value is in [0, 1] by definition; anything
## outside must be NA on EVERY route, and p = 1 must never flip the sign.
test_that("no exported p-value route can be made to emit an effect size from p outside [0, 1]", {
  N1 <- 40; N2 <- 60
  P <- list(
    es_from_student_t_pval = list(student_t_pval = .03, n_exp = N1, n_nexp = N2),
    es_from_anova_pval     = list(anova_f_pval = .03, n_exp = N1, n_nexp = N2),
    es_from_pt_bis_r_pval  = list(pt_bis_r_pval = .03, n_exp = N1, n_nexp = N2),
    es_from_ancova_t_pval  = list(ancova_t_pval = .03, cov_outcome_r = .3, n_cov_ancova = 1, n_exp = N1, n_nexp = N2),
    es_from_ancova_f_pval  = list(ancova_f_pval = .03, cov_outcome_r = .3, n_cov_ancova = 1, n_exp = N1, n_nexp = N2),
    es_from_paired_t_pval  = list(paired_t_pval_exp = .03, paired_t_pval_nexp = .4, n_exp = N1, n_nexp = N2, r_pre_post_exp = .6, r_pre_post_nexp = .6),
    es_from_paired_f_pval  = list(paired_f_pval_exp = .03, paired_f_pval_nexp = .4, n_exp = N1, n_nexp = N2, r_pre_post_exp = .6, r_pre_post_nexp = .6),
    es_from_chisq_pval     = list(chisq_pval = .03, n_sample = 100, n_cases = 40, n_exp = N1),
    es_from_md_pval        = list(md = 4, md_pval = .03, n_exp = N1, n_nexp = N2),
    es_from_ancova_md_pval = list(ancova_md = 4, ancova_md_pval = .03, cov_outcome_r = .3, n_cov_ancova = 1, n_exp = N1, n_nexp = N2),
    es_from_or_pval        = list(or = 2, or_pval = .03, n_exp = N1, n_nexp = N2),
    es_from_rr_pval        = list(rr = 1.6, rr_pval = .03, n_exp = N1, n_nexp = N2, baseline_risk = .25),
    es_from_rd_pval        = list(rd = .2, rd_pval = .03, n_exp = N1, n_nexp = N2, baseline_risk = .3),
    es_from_linreg_b_pval  = list(linreg_b = 2, linreg_b_pval = .03, n_sample = 100, n_covariates = 1, sd_iv = 1.5, n_exp = N1, n_nexp = N2),
    es_from_mean_change_pval = list(mean_change_exp = 2, mean_change_pval_exp = .03, mean_change_nexp = .5, mean_change_pval_nexp = .4, n_exp = N1, n_nexp = N2, r_pre_post_exp = .6, r_pre_post_nexp = .6),
    es_from_mean_change_pval_single_group = list(mean_change_exp = 2, mean_change_pval_exp = .03, n_exp = N1, r_pre_post_exp = .6)
  )
  call1 <- function(fn, args) suppressWarnings(suppressMessages(try(do.call(fn, args), silent = TRUE)))
  prim <- function(e) {
    for (k in c("d", "logor", "logrr", "rd", "md"))
      if (!is.null(e[[k]]) && !is.na(e[[k]][1])) return(e[[k]][1])
    NA_real_
  }
  ses <- function(e) {
    k <- grep("_se$", names(e), value = TRUE)
    suppressWarnings(as.numeric(unlist(lapply(k, function(x) e[[x]][1]))))
  }
  bad_se <- function(e) { v <- ses(e); v <- v[!is.na(v)]; any(v < 0) || any(!is.finite(v)) }
  # "unusable" is the package's blank: the se = |es / z| routes keep the point
  # estimate and NA the standard error, which summary() then drops -- so the row
  # is blanked when NO standard error survives, not only when the estimate is NA.
  unusable <- function(e) is.na(prim(e)) || all(is.na(ses(e)))

  n_cases <- 0L
  for (fn in names(P)) {
    base <- P[[fn]]
    ok <- call1(fn, base)
    expect_false(inherits(ok, "try-error"), label = paste0(fn, " baseline call"))
    if (inherits(ok, "try-error")) next
    p0 <- prim(ok)
    expect_false(is.na(p0), label = paste0(fn, " baseline estimate"))
    for (a in names(base)[grepl("_pval", names(base))]) {
      # outside [0, 1]: the row must be blanked, never estimated
      for (p in c(-0.2, 0, 1.5)) {
        b2 <- base; b2[[a]] <- p
        e <- call1(fn, b2); if (inherits(e, "try-error")) next
        expect_true(unusable(e), label = paste0(fn, " [", a, " = ", p, "] returns a usable row"))
        expect_false(bad_se(e), label = paste0(fn, " [", a, " = ", p, "] returns a negative or infinite SE"))
        n_cases <- n_cases + 1L
      }
    }
    # p = 1 on EVERY p-value argument at once: either NA (se = |es / z| routes) or a
    # null estimate -- never a signed one. Set on all arms together because on the
    # two-arm paired routes p = 1 in one arm alone legitimately turns the contrast
    # into minus the other arm's change.
    b2 <- base; for (a in names(base)[grepl("_pval", names(base))]) b2[[a]] <- 1
    e <- call1(fn, b2)
    if (!inherits(e, "try-error")) {
      p1 <- prim(e)
      expect_true(unusable(e) || abs(p1) < 1e-12, label = paste0(fn, " [p = 1] returns a signed usable row"))
      expect_false(bad_se(e), label = paste0(fn, " [p = 1] returns a negative or infinite SE"))
      n_cases <- n_cases + 1L
    }
  }
  expect_gte(n_cases, 60L)
})

## ---- group-size sweep -----------------------------------------------------------
## A group of 0 or fewer participants is missing on every exported route that takes a
## group size (Q-P2-1 of the audit of 2026-11-06, decided by the maintainer on
## 2026-11-07). Before, about forty routes returned plausible finite numbers from an
## impossible size in a direct call or under convert_df(correct_inputs = FALSE):
## es_from_student_t() at n_exp = -60 beside 60 gave d = 0.12 with an SE of 0.05. The
## routes are found by their formals, so a route added later is covered: called with the
## size at 0, -10, -60 or -200, it must give what it gives with the size missing.
test_that("a group size of 0 or fewer is read as missing on every exported route", {
  skip_on_cran()
  V <- list(
    n_exp = 40, n_nexp = 60, n_sample = 100,
    mean_exp = 10, mean_nexp = 8, mean_sd_exp = 3, mean_sd_nexp = 3.2, mean_se_exp = .47, mean_se_nexp = .41,
    mean_ci_lo_exp = 9, mean_ci_up_exp = 11, mean_ci_lo_nexp = 7.2, mean_ci_up_nexp = 8.8, mean_sd_pooled = 3.1,
    md = 2, md_sd = 3.1, md_se = .63, md_ci_lo = .77, md_ci_up = 3.23, md_pval = .002,
    student_t = 2.5, student_t_pval = .014, anova_f = 6.25, anova_f_pval = .014, etasq = .06, etasq_adj = .07,
    pt_bis_r = .25, pt_bis_r_pval = .012, cohen_d = .5, cohen_d_adj = .5, hedges_g = .5,
    cov_outcome_r = .3, n_cov_ancova = 1, n_covariates = 1,
    ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .6, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2, ancova_md_pval = .002,
    ancova_t = 2.5, ancova_t_pval = .014, ancova_f = 6.25, ancova_f_pval = .014,
    ancova_mean_exp = 10, ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3.2,
    ancova_mean_se_exp = .47, ancova_mean_se_nexp = .41, ancova_mean_ci_lo_exp = 9, ancova_mean_ci_up_exp = 11,
    ancova_mean_ci_lo_nexp = 7.2, ancova_mean_ci_up_nexp = 8.8, ancova_mean_sd_pooled = 3.1,
    linreg_b = 2, linreg_b_se = .6, linreg_b_ci_lo = .8, linreg_b_ci_up = 3.2, linreg_b_pval = .002, linreg_t = 3,
    logreg_t = 2.5, beta_std = .25, beta_unstd = 2, sd_dv = 4, sd_iv = 1.5, unit_increase_iv = 1,
    or = 2, logor_se = .3, or_ci_lo = 1.11, or_ci_up = 3.6, or_pval = .02,
    rr = 1.5, logrr_se = .2, rr_ci_lo = 1.01, rr_ci_up = 2.22, rr_pval = .04,
    rd = .15, rd_se = .05, rd_ci_lo = .05, rd_ci_up = .25, rd_pval = .003, baseline_risk = .3,
    n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = 24, n_controls_nexp = 45, n_cases = 31, n_controls = 69,
    prop_cases_exp = .4, prop_cases_nexp = .25, chisq = 3.2, chisq_pval = .07, phi = .18,
    pearson_r = .3, fisher_z = .31, spearman_r = .3,
    mean_pre_exp = 8, mean_pre_nexp = 8, mean_pre_sd_exp = 3, mean_pre_sd_nexp = 3, mean_pre_se_exp = .47,
    mean_pre_se_nexp = .39, mean_pre_ci_lo_exp = 7, mean_pre_ci_up_exp = 9, mean_pre_ci_lo_nexp = 7.2,
    mean_pre_ci_up_nexp = 8.8, r_pre_post_exp = .6, r_pre_post_nexp = .6,
    mean_change_exp = 2, mean_change_nexp = .5, mean_change_sd_exp = 3, mean_change_sd_nexp = 3,
    mean_change_se_exp = .47, mean_change_se_nexp = .39, mean_change_ci_lo_exp = 1.05, mean_change_ci_up_exp = 2.95,
    mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27, mean_change_pval_exp = .001, mean_change_pval_nexp = .3,
    paired_t_exp = 4.2, paired_t_nexp = 1.1, paired_t_pval_exp = .0002, paired_t_pval_nexp = .28,
    paired_f_exp = 17.6, paired_f_nexp = 1.2, paired_f_pval_exp = .0002, paired_f_pval_nexp = .28,
    paired_d_exp = .67, paired_d_nexp = .15, paired_g_exp = .66, paired_g_nexp = .15, paired_d_type = "change_score",
    # the t and F that compare the changes of the two groups (2026-11-28)
    student_t_change = 2.5, student_t_change_pval = .014, anova_f_change = 6.25, anova_f_change_pval = .014, etasq_change = .06, slope_md = .5, slope_md_se = .2,
    slope_md_ci_lo = .108, slope_md_ci_up = .892, slope_md_t = 2.5, slope_md_pval = .012, slope_duration = 3, ancova_mean_pre_exp = 8, ancova_mean_pre_nexp = 8,
    ancova_mean_pre_se_exp = .47, ancova_mean_pre_se_nexp = .39, ancova_mean_pre_ci_lo_exp = 7,
    ancova_mean_pre_ci_up_exp = 9, ancova_mean_pre_ci_lo_nexp = 7.2, ancova_mean_pre_ci_up_nexp = 8.8,
    # the statistics of a Mann-Whitney test of two groups of 40 and 60 (U = 1200 + 2.4 x 142.1)
    mann_whitney_z = 2.4, mann_whitney_u = 1541, mann_whitney_pval = .0164, mann_whitney_z_change = 2.4,
    mann_whitney_u_change = 1541, mann_whitney_pval_change = .0164,
    # the difference of the mean changes of the same two groups (2 - 0.5) and the d of their changes
    md_change = 1.5, md_change_se = .6, md_change_ci_lo = .31, md_change_ci_up = 2.69, md_change_pval = .014,
    cohen_d_change = .51, hedges_g_change = .5, cohen_d_change_type = "change_score",
    med_exp = 10, q1_exp = 8, q3_exp = 12, min_exp = 4, max_exp = 16,
    med_nexp = 8, q1_nexp = 6, q3_nexp = 10, min_nexp = 2, max_nexp = 14,
    plot_mean_exp = 10, plot_mean_sd_lo_exp = 7, plot_mean_sd_up_exp = 13, plot_mean_nexp = 8,
    plot_mean_sd_lo_nexp = 4.8, plot_mean_sd_up_nexp = 11.2,
    plot_ancova_mean_exp = 10, plot_ancova_mean_sd_lo_exp = 7, plot_ancova_mean_sd_up_exp = 13,
    plot_ancova_mean_nexp = 8, plot_ancova_mean_sd_lo_nexp = 4.8, plot_ancova_mean_sd_up_nexp = 11.2,
    user_es_crude = .5, user_se_crude = .2, user_es_measure_crude = "d", user_es_original_measure_crude = "d",
    user_es_adj = .5, user_se_adj = .2, user_es_measure_adj = "d", user_es_original_measure_adj = "d"
  )
  routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports("metaConvert"), value = TRUE))
  call1 <- function(fn, a) suppressWarnings(suppressMessages(try(do.call(fn, a), silent = TRUE)))
  prim <- function(e) {
    e <- as.data.frame(e)
    for (k in c("d", "md", "logor", "logrr", "rd", "mdw", "logvr", "r"))
      if (!is.null(e[[k]]) && !is.na(e[[k]][1])) return(e[[k]][1])
    NA_real_
  }
  out_cols <- function(e) {
    e <- as.data.frame(e)
    setdiff(names(e)[vapply(e, is.numeric, logical(1))],
            c("n_exp", "n_nexp", "n_sample", "n_cases", "n_controls"))
  }
  same <- function(x, y) (is.na(x) && is.na(y)) || (!is.na(x) && !is.na(y) && isTRUE(all.equal(x, y)))
  n_routes <- 0L
  n_cases <- 0L
  for (fn in routes) {
    fm <- names(formals(getExportedValue("metaConvert", fn)))
    if (!any(c("n_exp", "n_nexp") %in% fm)) next
    sizes <- intersect(c("n_exp", "n_nexp", "n_sample"), fm)
    a <- V[intersect(names(V), fm)]
    base <- call1(fn, a)
    expect_false(inherits(base, "try-error") || is.na(prim(base)),
                 label = paste0(fn, " baseline call"))
    if (inherits(base, "try-error")) next
    n_routes <- n_routes + 1L
    for (s in sizes) {
      a_na <- a; a_na[[s]] <- NA_real_
      e_na <- call1(fn, a_na)
      for (v in c(0, -10, -60, -200)) {
        a_b <- a; a_b[[s]] <- v
        e_b <- call1(fn, a_b)
        n_cases <- n_cases + 1L
        expect_identical(inherits(e_b, "try-error"), inherits(e_na, "try-error"),
                         label = paste0(fn, " [", s, " = ", v, "] error status"))
        if (inherits(e_b, "try-error") || inherits(e_na, "try-error")) next
        differ <- Filter(function(k) !same(e_b[[k]][1], if (k %in% names(e_na)) e_na[[k]][1] else NA),
                         out_cols(e_b))
        expect_true(length(differ) == 0L,
                    label = paste0(fn, " [", s, " = ", v, "] differs from a missing ", s, " in ",
                                   paste(head(differ, 4), collapse = ", ")))
      }
    }
  }
  expect_gte(n_routes, 85L)   # guard against the sweep silently going empty (90 routes on 2026-11-07)
  expect_gte(n_cases, 700L)
})
