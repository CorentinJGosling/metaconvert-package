## =============================================================================
## STUDY 14 -- the prediction interval of a future population's reliability
##
##   14a  coverage of the back-transformed 95% prediction interval, for the true alpha
##        of a NEW population drawn from the super-population
##   14b  the three shares of populations reaching alpha >= 0.70 that
##        reliability_heterogeneity() returns (parametric, new population, calibrated)
##
## WHY THIS EXISTS
##   The prediction interval is the central recommendation of the reliability vignette
##   and of the COSMIN RCADS synthesis (audit 2026-09-27): I-squared tracks the sample
##   sizes on a Bonett pool (study 12), so the spread a reader needs is the PI's. Its
##   coverage had never been measured. Study 11c's `pi_contains_population_mean` does
##   NOT measure it: 11c scores the PI against the population MEAN, not a future
##   population's value, and is not reused here.
##
## DESIGN (ADEMP)
##   Aims   (i)  coverage of the PI for a new population's alpha, on the alpha scale, by
##               K, the spread, the super-population's shape, the within-study variance
##               error c and the dispersion of the study sizes, for z against t(K - 2)
##               intervals, REML against Paule-Mandel, with and without Knapp-Hartung;
##          (ii) bias and RMSE of the three shares P(alpha >= 0.70).
##   DGM    K studies, n_j log-uniform on [100, 300] ("narrow") or [30, 3000] ("wide",
##          the dispersion Partlett & Riley 2017 show breaks the t(K - 2) interval),
##          k = 10 items. True alpha_j from a super-population with mean 0.75 and SD
##          `spread` on the alpha scale (.pi_superpop() in R/09_reliability_dgp.R), of one
##          of two shapes:
##            normal_bonett  ln(1 - alpha_j) normal: the model's own assumption
##            beta           alpha_j ~ Beta (Bonett 2010's non-normal super-population)
##          The within-study error is drawn ON THE ANALYSIS SCALE:
##            y_j = ln(1 - alpha_j) + e_j,  e_j ~ N(0, c v_j),
##          v_j the (n_j, k) closed-form variance the package reports, and the study's
##          reported alpha is 1 - exp(y_j), handed to es_from_cronbach_alpha(). This keeps
##          the study about the BETWEEN-study part the PI adds, with the within-study
##          miscalibration an explicit factor c (c = 1: calibrated; c = 2: the floor
##          effect of study 11e, band < 0.20).
##   Estimands  a new population's alpha (14a); the true share 1 - F(0.70) (14b), F the
##          super-population CDF.
##   Methods  metafor::rma(), back-transformed by reliability_backtransform():
##            REML_z     REML, z test, PI z-based (metafor's default under test = "z")
##            REML_HK_t  REML, Knapp-Hartung, PI t(K - 2) (pi_type = "riley", the package
##                       default)
##            PM_z, PM_HK_t  the same with Paule-Mandel
##          14b: reliability_heterogeneity() on the REML_HK_t fit.
##   Performance  14a: the CONDITIONAL coverage F(pi_up) - F(pi_lo) averaged over the
##          meta-analyses (exact given the PI, so free of the extra noise of one drawn new
##          population), its MCSE, the mean PI width against the true 95% range, and the
##          paired Monte Carlo SE of each method's difference from REML_HK_t (same
##          studies in every arm). 14b: bias, RMSE, MCSE of the bias.
##
## OUTPUT
##   data/aggregated/14_pi_coverage_reps<N>.csv, run_meta_study() long format
##   (R/10_meta_runner.R): one row per condition x method x metric, the paired
##   differences from REML_HK_t in the rows whose `vs` is REML_HK_t.
## =============================================================================

build_grid_14 <- function() {
  expand.grid(K = c(5L, 10L, 20L, 40L), spread = c(0.03, 0.06),
              superpop = c("normal_bonett", "beta"), c_var = c(1, 2),
              n_disp = c("narrow", "wide"),
              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

#' The condition's constants: the super-population, its true 95% range and the true
#' share at or above 0.70. The mean 0.75 puts the threshold inside the distribution
#' (true shares about 0.95 and 0.80 at the two spreads) rather than in its far tail.
.pi_setup <- function(cond, shared) {
  sp <- .pi_superpop(cond$superpop, cond$spread)
  list(sp = sp,
       report = c(range_true = sp$q(0.975) - sp$q(0.025), share_true = 1 - sp$cdf(0.70)))
}

#' One meta-analysis, four methods on the SAME studies (one row each)
.pi_one <- function(cond, ctx, k = 10L) {
  sp <- ctx$sp
  range_true <- ctx$report[["range_true"]]; share_true <- ctx$report[["share_true"]]
  K <- cond$K
  rng <- if (identical(cond$n_disp, "wide")) c(30, 3000) else c(100, 300)
  n <- round(exp(stats::runif(K, log(rng[1]), log(rng[2]))))
  alpha_true <- sp$draw(K)
  ## the variance the package reports, from the route itself (the Bonett variance is
  ## alpha-free, so the coefficient passed here does not matter)
  v <- es_from_cronbach_alpha(rep(0.75, K), n_sample = n, n_items = k)$alpha_se^2
  y <- log(1 - alpha_true) + stats::rnorm(K, 0, sqrt(cond$c_var * v))
  e <- es_from_cronbach_alpha(1 - exp(y), n_sample = n, n_items = k)
  specs <- list(REML_z = c("REML", "z", "default"), REML_HK_t = c("REML", "knha", "riley"),
                PM_z = c("PM", "z", "default"), PM_HK_t = c("PM", "knha", "riley"))
  do.call(rbind, lapply(names(specs), function(m) {
    s <- specs[[m]]
    f <- try(suppressWarnings(metafor::rma(yi = e$alpha, sei = e$alpha_se, method = s[1],
                                           test = s[2])), silent = TRUE)
    if (inherits(f, "try-error") && s[1] == "REML")
      f <- try(suppressWarnings(metafor::rma(yi = e$alpha, sei = e$alpha_se, method = "REML",
                                             test = s[2], control = list(stepadj = 0.5, maxiter = 1000))),
               silent = TRUE)
    res <- c(pi_lo = NA_real_, pi_up = NA_real_, cond_cov = NA_real_, p_above = NA_real_,
             p_above_new = NA_real_, p_above_cal = NA_real_)
    if (!inherits(f, "try-error")) {
      bt <- suppressWarnings(reliability_backtransform(f, method = "bonett", pi_type = s[3]))
      res[c("pi_lo", "pi_up")] <- c(bt$reliability_pi_lo, bt$reliability_pi_up)
      res["cond_cov"] <- sp$cdf(bt$reliability_pi_up) - sp$cdf(bt$reliability_pi_lo)
      if (identical(m, "REML_HK_t")) {
        h <- suppressWarnings(reliability_heterogeneity(f, threshold = 0.70, method = "bonett",
                                                        pi_type = "riley"))
        res[c("p_above", "p_above_new", "p_above_cal")] <- c(h$p_above, h$p_above_new, h$p_above_calibrated)
      }
    }
    data.frame(method = m,
               pi_cov = res[["cond_cov"]],
               pi_below_90 = as.numeric(res[["cond_cov"]] < 0.90),
               pi_width_rel = (res[["pi_up"]] - res[["pi_lo"]]) / range_true,
               p_above = res[["p_above"]],
               p_above_bias = res[["p_above"]] - share_true,
               p_above_new = res[["p_above_new"]],
               p_above_new_bias = res[["p_above_new"]] - share_true,
               p_above_cal = res[["p_above_cal"]],
               p_above_cal_bias = res[["p_above_cal"]] - share_true,
               stringsAsFactors = FALSE)
  }))
}

.PI_METRICS <- list(
  pi_cov           = list(label = "Coverage of a new population's alpha by the 95% PI", ideal = 0.95),
  pi_below_90      = list(label = "Share of meta-analyses whose PI covers less than 90%", ideal = NA),
  pi_width_rel     = list(label = "PI width relative to the true 95% range", ideal = NA),
  p_above          = list(label = "P(alpha >= 0.70), parametric", ideal = NA),
  p_above_bias     = list(label = "Bias of P(alpha >= 0.70), parametric", ideal = 0),
  p_above_rmse     = list(label = "RMSE of P(alpha >= 0.70), parametric", ideal = 0),
  p_above_new      = list(label = "P(alpha >= 0.70) for a new population", ideal = NA),
  p_above_new_bias = list(label = "Bias of P(alpha >= 0.70) for a new population", ideal = 0),
  p_above_new_rmse = list(label = "RMSE of P(alpha >= 0.70) for a new population", ideal = 0),
  p_above_cal      = list(label = "P(alpha >= 0.70), calibrated estimates", ideal = NA),
  p_above_cal_bias = list(label = "Bias of P(alpha >= 0.70), calibrated estimates", ideal = 0),
  p_above_cal_rmse = list(label = "RMSE of P(alpha >= 0.70), calibrated estimates", ideal = 0))

#' @param nrep meta-analyses per cell
#' @param cores parallel workers over cells
run_14 <- function(nrep = SIM_DEFAULTS$nrep, cores = SIM_DEFAULTS$cores) {
  load_metaconvert()
  if (!requireNamespace("metafor", quietly = TRUE)) stop("metafor is required for study 14")
  message("STUDY 14: prediction-interval coverage for a new population's alpha, and P(alpha >= 0.70)")
  x <- run_meta_study("14_pi_coverage", build_grid_14(), .pi_one,
                      nrep = nrep, cores = cores, setup = .pi_setup,
                      contrasts = list(c("REML_z", "REML_HK_t"), c("PM_z", "REML_HK_t"),
                                       c("PM_HK_t", "REML_HK_t")),
                      metrics = .PI_METRICS,
                      rmse = c("p_above_bias", "p_above_new_bias", "p_above_cal_bias"))
  invisible(x)
}
