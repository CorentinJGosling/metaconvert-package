## =============================================================================
## STUDY 12 -- the I² paradox: equal PRACTICAL heterogeneity, opposite I²
##
## WHY THIS EXISTS
##   Reliability-generalisation (RG) meta-analyses report I² of 90-99% as a matter of
##   routine -- 91.7% on average over the 138 RG datasets re-analysed by
##   López-Ibáñez et al. (2024, Curr Psychol 43:18275) -- and the RG methods literature
##   reads that number at face value: as "true heterogeneity", and as the switch
##   between a fixed-effect model and a varying-coefficient or random-effects one
##   (I² < 25%; Sánchez-Meca et al. 2013, p. 419). The audit in
##   audit/2026-09-24-reliability-meta argues the number describes the studies'
##   PRECISION far more than how much reliability varies. That argument is algebra --
##   I² = tau² / (tau² + v), and v shrinks like 1/n -- and algebra is easy to wave away.
##   This study makes it a measurement, with the package's own routes producing the
##   effect sizes and a standard random-effects fit producing the heterogeneity
##   statistics, exactly as a reviewer would.
##
## DESIGN (ADEMP)
##   Aims   (i)   at EQUAL practical heterogeneity, fixed on each measure's natural
##                scale, I² is near 100% for Cronbach's alpha and moderate for a
##                standardised mean difference or a log odds ratio -- and the ordering
##                follows study size, not how much the true values vary;
##          (ii)  tau and the prediction interval on the natural scale DO track the
##                practical heterogeneity, and do not move with n;
##          (iii) in RG, a miscalibrated within-study variance (Likert items with a
##                floor, study 11) manufactures I² where there is no heterogeneity.
##   DGM    12a: K studies per meta-analysis, all of one size n. True effects
##          theta_j ~ N(mu, tau²) on the ANALYSIS scale, with (mu, tau) solved so that
##          the central 95% of the TRUE natural-scale values is exactly [lo, up]:
##              alpha   ln(1 - alpha)   Bonett, the package default; k = 10 parallel
##                                      items (compound symmetry), so the population
##                                      alpha of study j is exactly 1 - exp(theta_j)
##              smd     d               two arms of n/2, sigma = 1, Hedges' g
##              logor   ln OR           two arms of n/2, control risk 20%
##          Study data come from their EXACT sampling distributions -- a Wishart item
##          covariance matrix; normal means and chi-square variances; binomial counts --
##          so nothing is approximated before the package sees it.
##          12b: tau = 0 exactly, alpha on ordinal items drawn by .rel_draw() (study
##          11's one-factor latent model and response formats, R/09_reliability_dgp.R),
##          so any I² above the sampling floor is manufactured by the within-study
##          variance.
##   Estimands  the practical heterogeneity (the target range, known by construction),
##          tau (known), and the expected I² given the reported variances,
##          tau² / (tau² + v~), v~ the Higgins-Thompson typical within-study variance.
##   Methods    metafor::rma(method = "REML", test = "knha"): I², Q test, tau-hat, and
##          the 95% prediction interval mu-hat +/- t_{K-2} sqrt(tau2-hat + SE²)
##          (Higgins et al. 2009), back-transformed to the natural scale.
##   Performance  mean and 10th/90th percentiles of I²; share of Q tests rejecting at
##          5%; mean tau-hat; mean natural-scale PI width against the true range width;
##          each mean with its Monte Carlo SE (run_meta_study(), R/10_meta_runner.R).
##
## OUTPUT (data/aggregated/, run_meta_study() long format for 12a and 12b)
##   12a_i2_paradox_reps<N>.csv       one row per condition x metric
##   12b_i2_misspecified_reps<N>.csv  idem, plus c_measured and the I² it predicts
##   12c_i2_expected_reps1.csv        the analytic expectation, deterministic
##
## PACKAGE ROUTES, AND THE ONE EXCEPTION
##   alpha: es_from_cronbach_alpha() (Bonett). smd: es_from_means_sd() (g). logor:
##   metafor::escalc(measure = "OR") rather than es_from_2x2(), for runtime only:
##   es_from_2x2() also solves a tetrachoric correlation by ML for every table (~20 ms
##   each, README "The speed problem"), which this study does not use and which would
##   multiply its runtime roughly fifty-fold. The two agree on the log OR and its SE
##   (tests/testthat/test-metafor-agreement.R), and tests/test-study-12-i2-paradox.R
##   re-asserts it on tables drawn by THIS DGM, zero cells included, so the number
##   pooled here is the package's number.
##
## WHAT IT DOES NOT CLAIM
##   It does not say heterogeneity is absent from RG -- it is present by theory. It says
##   I² cannot tell a reader how MUCH, and that the same practical spread reads as
##   "considerable" or "moderate" depending on n alone. The practical-spread labels are
##   the reader's to judge; the ranges themselves are in the output.
## =============================================================================


## ---- scales and targets -------------------------------------------------------

#' Forward (natural -> analysis) and inverse maps for each measure
.i2_scale <- function(measure) {
  switch(measure,
    alpha = list(fwd = function(x) log(1 - x), inv = function(t) 1 - exp(t)),
    smd   = list(fwd = identity, inv = identity),
    logor = list(fwd = log, inv = exp),
    stop("unknown measure: ", measure))
}

#' Analysis-scale (mu, tau) whose true natural-scale 2.5% / 97.5% quantiles are [lo, up]
#'
#' Exact for any monotone map, because quantiles pass through monotone maps. The
#' decreasing Bonett map only swaps which end is which, hence abs().
.i2_mu_tau <- function(measure, lo, up) {
  s <- .i2_scale(measure)
  a <- s$fwd(lo); b <- s$fwd(up)
  c(mu = (a + b) / 2, tau = abs(b - a) / (2 * stats::qnorm(0.975)))
}

#' The practical spreads. "none" is the control: tau = 0, so I² should sit at its
#' sampling floor whatever n is. "narrow" and "wide" are ranges a reader can judge
#' on each measure's own scale; they are NOT claimed to be equally important across
#' measures, which is the point: I² ranks them anyway.
.i2_spreads <- function() {
  data.frame(
    measure = rep(c("alpha", "smd", "logor"), each = 3),
    spread  = rep(c("none", "narrow", "wide"), 3),
    lo = c(0.85, 0.83, 0.80,   0.5, 0.4, 0.2,   1.50, 1.25, 0.75),
    up = c(0.85, 0.87, 0.90,   0.5, 0.6, 0.8,   1.50, 1.80, 3.00),
    stringsAsFactors = FALSE)
}

build_grid_12a <- function() {
  sp <- .i2_spreads()
  ## one n axis for all three measures, spanning two orders of magnitude: I² is a
  ## function of n at fixed tau, and that is only visible if n moves a lot
  g <- merge(sp, data.frame(n = c(50L, 100L, 400L, 1000L, 5000L)), by = NULL)
  g[order(g$measure, match(g$spread, c("none", "narrow", "wide")), g$n), ]
}


## ---- per-study draws (exact sampling distributions) --------------------------

## The alpha arm draws sample alphas of k parallel items exactly, from a Wishart, with
## .alpha_cs_draw() in R/09_reliability_dgp.R; theta is on the Bonett scale, so the
## population alpha of study j is 1 - exp(theta_j).

#' Two-arm summary statistics for true SMDs theta (sigma = 1), n/2 per arm
.i2_draw_smd <- function(theta, n) {
  m <- n %/% 2L; K <- length(theta)
  data.frame(
    mean_exp = stats::rnorm(K, theta, sqrt(1 / m)),
    mean_nexp = stats::rnorm(K, 0, sqrt(1 / m)),
    sd_exp = sqrt(stats::rchisq(K, m - 1L) / (m - 1L)),
    sd_nexp = sqrt(stats::rchisq(K, m - 1L) / (m - 1L)),
    n_arm = m)
}

#' Two-arm event counts for true log ORs theta, control risk cer, n/2 per arm
.i2_draw_logor <- function(theta, n, cer = 0.20) {
  m <- n %/% 2L; K <- length(theta)
  oc <- cer / (1 - cer)
  p_exp <- exp(theta) * oc / (1 + exp(theta) * oc)
  data.frame(n_cases_exp = stats::rbinom(K, m, p_exp),
             n_cases_nexp = stats::rbinom(K, m, cer), n_arm = m)
}

#' Effect sizes and sampling variances for one simulated meta-analysis
.i2_effects <- function(measure, theta, n, k = 10L) {
  switch(measure,
    alpha = {
      e <- es_from_cronbach_alpha(.alpha_cs_draw(1 - exp(theta), n, k), n_sample = n,
                                  n_items = k)
      list(yi = e$alpha, vi = e$alpha_se^2)
    },
    smd = {
      d <- .i2_draw_smd(theta, n)
      e <- es_from_means_sd(mean_exp = d$mean_exp, mean_sd_exp = d$sd_exp,
                            mean_nexp = d$mean_nexp, mean_sd_nexp = d$sd_nexp,
                            n_exp = d$n_arm, n_nexp = d$n_arm)
      list(yi = e$g, vi = e$g_se^2)
    },
    logor = {
      d <- .i2_draw_logor(theta, n)
      e <- .i2_logor(d$n_cases_exp, d$n_cases_nexp, d$n_arm)
      list(yi = e$yi, vi = e$vi)
    })
}

#' log OR and its variance, as metaConvert's es_from_2x2() computes them
#' (metafor's OR: +0.5 to all four cells of a table with any zero cell)
.i2_logor <- function(n_cases_exp, n_cases_nexp, n_arm) {
  e <- metafor::escalc(measure = "OR", ai = n_cases_exp, bi = n_arm - n_cases_exp,
                       ci = n_cases_nexp, di = n_arm - n_cases_nexp)
  list(yi = as.numeric(e$yi), vi = as.numeric(e$vi))
}


## ---- one meta-analysis ----------------------------------------------------------

#' Higgins-Thompson typical within-study variance
.i2_typical_v <- function(vi) {
  w <- 1 / vi; K <- length(vi)
  (K - 1) * sum(w) / (sum(w)^2 - sum(w^2))
}

#' Fit REML + Knapp-Hartung and return the heterogeneity summaries
#'
#' The prediction interval uses t_{K-2} (Higgins et al. 2009) on sqrt(tau2 + SE²),
#' and is returned on the NATURAL scale. For the decreasing Bonett map the bounds
#' swap, hence min/max.
.i2_meta <- function(yi, vi, inv) {
  K <- length(yi)
  ## metafor's defaults first, so the numbers are what a reviewer running rma() gets;
  ## a damped Fisher scoring only as a fallback when the default fails to converge
  fit <- function(ctrl) try(suppressWarnings(metafor::rma(yi = yi, vi = vi, method = "REML",
                                                          test = "knha", control = ctrl)),
                            silent = TRUE)
  f <- fit(list())
  if (inherits(f, "try-error")) f <- fit(list(stepadj = 0.5, maxiter = 1000))
  if (inherits(f, "try-error"))
    return(c(I2 = NA_real_, tau = NA_real_, Q_p = NA_real_, pi_lo = NA_real_,
             pi_up = NA_real_, mu = NA_real_))
  s <- sqrt(f$tau2 + as.numeric(f$se)^2)
  q <- stats::qt(0.975, K - 2)
  lims <- inv(as.numeric(f$b) + c(-1, 1) * q * s)
  c(I2 = f$I2, tau = sqrt(f$tau2), Q_p = f$QEp, pi_lo = min(lims), pi_up = max(lims),
    mu = as.numeric(f$b))
}


## ---- 12a: the paradox -------------------------------------------------------------
##
## run_meta_study() (R/10_meta_runner.R): one replication is one meta-analysis of K
## studies, summarised by the mean of each quantity over the meta-analyses, with its
## Monte Carlo SE.

#' The condition's constants: the analysis-scale (mu, tau) and the back-transform
.i2_setup <- function(cond, shared) {
  mt <- .i2_mu_tau(cond$measure, cond$lo, cond$up)
  list(mt = mt, inv = .i2_scale(cond$measure)$inv,
       report = c(K = shared$K, tau_true = mt[["tau"]],
                  range_width_true = cond$up - cond$lo))
}

#' One meta-analysis of K studies of size n: the REML + Knapp-Hartung fit, one row
.i2_one <- function(cond, ctx) {
  K <- ctx$K; mt <- ctx$mt
  theta <- stats::rnorm(K, mt[["mu"]], mt[["tau"]])
  es <- .i2_effects(cond$measure, theta, cond$n)
  ok <- is.finite(es$yi) & is.finite(es$vi) & es$vi > 0
  vt <- .i2_typical_v(es$vi[ok])
  r <- .i2_meta(es$yi[ok], es$vi[ok], ctx$inv)
  data.frame(method = "REML_HK",
             I2 = r[["I2"]], Q_reject = as.numeric(r[["Q_p"]] < 0.05),
             tau_hat = r[["tau"]], pi_width = r[["pi_up"]] - r[["pi_lo"]],
             I2_expected = 100 * mt[["tau"]]^2 / (mt[["tau"]]^2 + vt),
             v_typical = vt, stringsAsFactors = FALSE)
}

.I2_METRICS <- list(
  I2          = list(label = "I2 (%)", ideal = NA),
  Q_reject    = list(label = "Q test rejects homogeneity at 5%", ideal = NA),
  tau_hat     = list(label = "REML tau (analysis scale)", ideal = NA),
  pi_width    = list(label = "Width of the 95% PI on the natural scale", ideal = NA),
  I2_expected = list(label = "Expected I2, tau2 / (tau2 + typical v) (%)", ideal = NA),
  v_typical   = list(label = "Typical within-study variance (Higgins-Thompson)", ideal = NA),
  c_measured  = list(label = "Variance error c (true / reported within-study variance)",
                     ideal = 1),
  I2_predicted = list(label = "I2 predicted by c alone, 1 - 1/c (%)", ideal = NA))


## ---- 12b: I² manufactured by the within-study variance ---------------------------

build_grid_12b <- function() {
  expand.grid(response = c("cont_normal", "lik5_skew", "lik5_sev", "bin_10"),
              n = c(100L, 400L, 1000L), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

#' The condition's constants: the response format and the loadings
.i2_mis_setup <- function(cond, shared) {
  list(fmt = .response_formats()[[cond$response]],
       lam = .rel_loadings(shared$k, "congeneric"),
       report = c(K = shared$K, n_items = shared$k))
}

#' tau = 0 exactly: every study draws from the same population, so the only
#' between-study spread is sampling error. One meta-analysis of K alphas drawn through
#' study 11's one-factor generator (.rel_draw()), with the sums `.i2_mis_extra()`
#' needs carried in the "." columns.
.i2_mis_one <- function(cond, ctx) {
  K <- ctx$K; k <- ctx$k; n <- cond$n
  a <- vapply(seq_len(K), function(j) {
    S <- .rel_draw(n, ctx$lam, ctx$fmt)
    (k / (k - 1)) * (1 - sum(diag(S)) / sum(S))
  }, numeric(1))
  e <- es_from_cronbach_alpha(a, n_sample = n, n_items = k)
  r <- .i2_meta(e$alpha, e$alpha_se^2, .i2_scale("alpha")$inv)
  data.frame(method = "REML_HK", I2 = r[["I2"]], Q_reject = as.numeric(r[["Q_p"]] < 0.05),
             .n = length(e$alpha), .sum_y = sum(e$alpha), .sum_y2 = sum(e$alpha^2),
             .sum_v = sum(e$alpha_se^2), stringsAsFactors = FALSE)
}

#' `c_measured` is the realised ratio of the empirical variance of the Bonett estimates
#' -- every study of every meta-analysis of the condition -- to the mean variance the
#' closed form reports; study 11c's algebra predicts I² -> 1 - 1/c as K grows.
.i2_mis_extra <- function(x, cond, ctx) {
  N <- sum(x$.n)
  m <- sum(x$.sum_y) / N
  c_meas <- ((sum(x$.sum_y2) - N * m^2) / (N - 1)) / (sum(x$.sum_v) / N)
  data.frame(method = "REML_HK", metric = c("c_measured", "I2_predicted"),
             value = c(c_meas, 100 * max(0, 1 - 1 / c_meas)), mcse = NA_real_,
             n_valid = N, stringsAsFactors = FALSE)
}


## ---- 12c: the analytic expectation (deterministic) --------------------------------

#' E[I²] ~ tau² / (tau² + v) evaluated with the package's own closed-form variances,
#' one row per grid cell of 12a. Deterministic: no draws. It is the prediction 12a is
#' checked against, and the table a reader can recompute by hand.
i2_expected_table <- function() {
  g <- build_grid_12a()
  g$tau <- vapply(seq_len(nrow(g)), function(i)
    .i2_mu_tau(g$measure[i], g$lo[i], g$up[i])[["tau"]], numeric(1))
  g$v <- vapply(seq_len(nrow(g)), function(i) {
    ctr <- .i2_scale(g$measure[i])$inv(.i2_mu_tau(g$measure[i], g$lo[i], g$up[i])[["mu"]])
    switch(g$measure[i],
      alpha = es_from_cronbach_alpha(ctr, n_sample = g$n[i], n_items = 10L)$alpha_se^2,
      smd   = es_from_means_sd(ctr, 1, 0, 1, g$n[i] %/% 2L, g$n[i] %/% 2L)$g_se^2,
      logor = {
        ## expected cell counts through the same route the simulation pools with,
        ## rather than a hand-typed Woolf variance
        m <- g$n[i] %/% 2L; oc <- 0.2 / 0.8; pe <- ctr * oc / (1 + ctr * oc)
        .i2_logor(m * pe, m * 0.2, m)$vi
      })
  }, numeric(1))
  g$I2_analytic <- 100 * g$tau^2 / (g$tau^2 + g$v)
  g
}


## ---- runner ----------------------------------------------------------------------

#' @param nrep meta-analyses per 12a cell (12b uses nrep / 2, at least 200)
#' @param cores parallel workers, over conditions
run_12 <- function(nrep = SIM_DEFAULTS$nrep, cores = SIM_DEFAULTS$cores) {
  load_metaconvert()
  if (!requireNamespace("metafor", quietly = TRUE)) stop("metafor is required for study 12")
  dir.create(dir_agg(), recursive = TRUE, showWarnings = FALSE)
  M_b <- max(200L, as.integer(nrep) %/% 2L)

  message("STUDY 12a: the I² paradox (alpha vs SMD vs log OR at equal practical spread)")
  a <- run_meta_study("12a_i2_paradox", build_grid_12a(), .i2_one,
                      nrep = nrep, cores = cores, setup = .i2_setup,
                      shared = list(K = 20L), metrics = .I2_METRICS,
                      quantiles = list(I2 = c(0.10, 0.90)))

  message("STUDY 12b: I² manufactured by a miscalibrated within-study variance (tau = 0)")
  b <- run_meta_study("12b_i2_misspecified", build_grid_12b(), .i2_mis_one,
                      nrep = M_b, cores = cores, setup = .i2_mis_setup,
                      shared = list(K = 20L, k = 8L), metrics = .I2_METRICS,
                      quantiles = list(I2 = 0.90), extra = .i2_mis_extra)

  message("STUDY 12c: analytic expectation")
  cc <- i2_expected_table()
  f_c <- dir_agg("12c_i2_expected_reps1.csv")
  utils::write.csv(cc, f_c, row.names = FALSE); write_provenance(basename(f_c))

  invisible(list(paradox = a, misspecified = b, expected = cc))
}
