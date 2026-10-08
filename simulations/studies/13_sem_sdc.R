## =============================================================================
## STUDY 13 -- the standard error of measurement and the smallest detectable change
##
##   13a  test-retest SEMs, per study: the routes of measure = "sem" built from an ICC
##        (consistency, agreement, agreement with the mean retest difference) and from
##        the SD of the test-retest differences, against a random or a fixed occasion
##        effect
##   13b  internal-consistency SEMs, per study: SD x sqrt(1 - alpha) under Likert
##        formats, a floor included, with df = n - 1 against df = (n - 1)(k - 1)
##   13c  a POOLED smallest detectable change, the case of Wang et al. (BMJ 2026, 94
##        PHQ-9 samples): what the within-study variance does to the pooled SDC, its
##        interval, I-squared, tau and the prediction interval of a new population's SDC
##
## WHY THIS EXISTS
##   measure = "sem" (2026-09-24) pools the SEM on the log scale with a df-based
##   variance, y = ln SEM + 1/(2 df), Var = 1/(2 df), and derives the SDC as a known
##   multiple. Every number behind that design came from one-off audit scripts
##   (audit/2026-09-24-reliability-meta/scripts/05_sem_se_check.R,
##   audit/2026-09-27-cosmin-rcads-coverage/scripts/31, 62 and 63), each run once and
##   quoted: exactly the kind of number study 10 exists to make re-runnable. The report of
##   2026-09-24 ranked this study P0 (RAPPORT section 5.2).
##
## DESIGN (ADEMP)
##   Aims   (i)  is the route's log-scale SE calibrated for each SEM source, and where it
##               is not, by how much (the "c" of study 11: true variance / reported);
##          (ii) is the route's point estimate on the right target: the consistency SEM,
##               the agreement SEM (occasion variance counted as error), or neither;
##          (iii) under df = n - 1 against (n - 1)(k - 1), what a pooled SDC's interval,
##               I-squared, tau and prediction interval become.
##   DGM    13a: y_ij = p_i + o_j + e_ij, two occasions, var(p) = 0.80, occasion share s of
##          the total variance (var(o) = s, var(e) = 0.20 - s), the occasion effect either
##          RANDOM (redrawn in every replication, COSMIN's two-way random model) or FIXED
##          (a shift delta with delta^2/2 = s, a systematic retest effect). Raw data, since
##          the routes read the pooled SD, the mean difference and the SD of differences.
##          13b/13c: study 11's one-factor model and response formats (.rel_draw()), k
##          congeneric items; the reference SEM of each cell is the plim of the same
##          estimator on a reference sample of 200,000 (study 11's .rel_plim() rule).
##          13c adds a between-study spread tau on the log SEM, imposed by rescaling each
##          study's scores by exp(u_j), u_j ~ N(0, tau): alpha is scale-free, so the true
##          log SEM of study j is exactly the reference log SEM + u_j.
##   Estimands  13a: SEM_C = sqrt(var(e)) and SEM_A = sqrt(var(o) + var(e)). 13b: the plim
##          of SD x sqrt(1 - alpha). 13c: the median of the true SDCs (the back-transformed
##          pooled mean on the log scale estimates it) and a new population's true SDC.
##   Methods  the package routes: es_from_sd_reliability(), es_from_sd_diff(), with
##          sem_to_es = "log"; 13c pools with metafor::rma(REML, test = "knha") and maps
##          back with sem_backtransform(pi_type = "riley"), as a reviewer would. An
##          "oracle" arm in 13c pools the same estimates with their TRUE sampling variance
##          (the Monte Carlo variance of the estimator in that format, c / (2(n - 1))), so
##          the cost of each df choice is read against the best a reviewer could do.
##   Performance  bias on the log scale, se_ratio, 95% coverage (the harness); in 13c the
##          pooled SDC's relative bias, CI coverage, the prediction interval's coverage of
##          a new population's SDC, I-squared and tau, with Monte Carlo SEs, and paired
##          Monte Carlo SEs for the differences between arms (same studies, every arm).
##
## CALL THE PACKAGE
##   Every estimate comes from a route of measure = "sem" and every pooled number from
##   metafor plus sem_backtransform(); the targets are variances of the data-generating
##   model, never a re-typed estimator. The data-generating mechanisms (.retest_summaries(),
##   .rel_draw(), .sem_alpha_plim()) live in R/09_reliability_dgp.R.
##
## OUTPUT (data/aggregated/)
##   13a_sem_retest_nrep<N>.csv    run_study(): four routes, each on the SEM it targets
##   13b_sem_alpha_nrep<N>.csv     run_study(): df = n - 1 against (n - 1)(k - 1)
##   13c_sem_pooling_reps<N>.csv   run_meta_study() long format: three arms and their
##                                 paired differences
## =============================================================================


## ---- 13a: test-retest SEMs ------------------------------------------------------

build_grid_13a <- function() {
  expand.grid(n = c(30, 100, 400, 1000), share = c(0, 0.05, 0.10),
              frame = c("random", "fixed"),
              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

#' Two occasions, nrep replications at once (rows are replications): the test-retest
#' design of .retest_summaries() in R/09_reliability_dgp.R, var(p) = 0.80
gen_sem_retest <- function(cond, nrep) {
  .retest_summaries(cond$n, cond$share, cond$frame, nrep)
}

#' Four routes, each scored against the SEM it targets, on the log scale
estimate_sem_retest <- function(dat, cond) {
  q <- function(x) suppressWarnings(x)
  arms <- list(
    icc_consistency = list(q(es_from_sd_reliability(dat$sd_pooled, dat$icc_consistency, dat$n_sample, 2,
                                                    reliability_type = "icc", icc_type = "consistency")),
                           dat$sem_consistency[1]),
    icc_agreement = list(q(es_from_sd_reliability(dat$sd_pooled, dat$icc_agreement, dat$n_sample, 2,
                                                  reliability_type = "icc", icc_type = "agreement")),
                         dat$sem_agreement[1]),
    icc_agreement_dbar = list(q(es_from_sd_reliability(dat$sd_pooled, dat$icc_agreement, dat$n_sample, 2,
                                                       reliability_type = "icc", icc_type = "agreement",
                                                       retest_mean_diff = dat$d_bar)),
                              dat$sem_agreement[1]),
    ## the SD of the differences excludes the occasion effect, which is constant within a
    ## replication: its target is the consistency SEM
    sd_diff = list(q(es_from_sd_diff(sd_diff = dat$sd_diff, n_sample = dat$n_sample)),
                   dat$sem_consistency[1]))
  do.call(rbind, lapply(names(arms), function(m) {
    pc <- as_method(arms[[m]][[1]], "sem", m)
    pc$theta_pop <- log(arms[[m]][[2]])
    pc
  }))
}


## ---- 13b: internal-consistency SEMs ------------------------------------------------

build_grid_13b <- function() {
  expand.grid(response = c("cont_normal", "lik5_sym", "lik5_skew", "lik5_sev", "bin_10"),
              k = c(5L, 10L), n = c(30, 100, 400, 1000),
              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

## The plim of SD x sqrt(1 - alpha) in a cell is .sem_alpha_plim() (R/09_reliability_dgp.R):
## the same estimator on a reference sample of 200,000.
gen_sem_alpha <- function(cond, nrep) {
  fmt <- .all_formats()[[as.character(cond$response)]]
  lam <- .rel_loadings(cond$k, "congeneric")
  out <- vapply(seq_len(nrep), function(i) {
    S <- .rel_draw(cond$n, lam, fmt)
    k <- ncol(S)
    c(alpha = (k / (k - 1)) * (1 - sum(diag(S)) / sum(S)), sd = sqrt(sum(S)))
  }, numeric(2))
  pl <- .sem_alpha_plim(lam, fmt)
  data.frame(alpha = out["alpha", ], scale_sd = out["sd", ], n_sample = cond$n,
             n_items = cond$k, sem_plim = pl[["sem"]])
}

estimate_sem_alpha <- function(dat, cond) {
  do.call(rbind, lapply(c("n", "nk"), function(df) {
    r <- suppressWarnings(es_from_sd_reliability(dat$scale_sd, dat$alpha, dat$n_sample, dat$n_items,
                                                 reliability_type = "alpha", sem_df = df))
    pc <- as_method(r, "sem", paste0("alpha_df_", df))
    pc$theta_pop <- log(dat$sem_plim[1])
    pc
  }))
}


## ---- 13c: a pooled SDC ---------------------------------------------------------------

#' The formats of 13c: PHQ-9-like four-point items, symmetric and under a floor, with the
#' continuous control. Built with study 11's .floor_formats(), so the family is the one
#' 11e calibrated V44 on.
.sem_pool_formats <- function() {
  c(list(cont_normal = .response_formats()$cont_normal),
    .floor_formats(C = 4, delta = c(0, 1.2)))
}

build_grid_13c <- function() {
  expand.grid(response = names(.sem_pool_formats()), K = c(10L, 40L), tau = c(0, 0.10),
              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

#' The constants of one 13c format, each from its own seed so every cell of a format
#' shares them: the reference SEM (the plim, study 11's rule) and the true variance
#' ratio c of ln(SD x sqrt(1 - alpha)), the Monte Carlo variance of the estimator at
#' n = 200 times 2(n - 1), i.e. the factor by which the true sampling variance exceeds
#' the df = n - 1 one (close to constant in n at the sizes 13c draws: 13b).
.sem_format_constants <- function(name, lam, n = 200L, R = 4000L) {
  fmt <- .sem_pool_formats()[[name]]
  set.seed(condition_seed("13c_format_constants", match(name, names(.sem_pool_formats()))),
           kind = "L'Ecuyer-CMRG")
  sem_ref <- .sem_alpha_plim(lam, fmt)[["sem"]]
  y <- vapply(seq_len(R), function(i) {
    S <- .rel_draw(n, lam, fmt); k <- ncol(S)
    a <- (k / (k - 1)) * (1 - sum(diag(S)) / sum(S))
    log(sqrt(sum(S)) * sqrt(1 - a))
  }, numeric(1))
  c(sem_ref = sem_ref, c_ratio = stats::var(y) * 2 * (n - 1))
}

#' The condition's constants, computed BEFORE its seed is set (run_meta_study()'s
#' `setup`): the format, the loadings, and .sem_format_constants(), which draws on its
#' own seed -- so every condition of a format shares the same reference SEM and c
.sem_pool_setup <- function(cond, shared) {
  fmt <- .sem_pool_formats()[[cond$response]]
  lam <- .rel_loadings(9L, "congeneric")
  fc <- .sem_format_constants(cond$response, lam)
  list(fmt = fmt, lam = lam, sem_ref = fc[["sem_ref"]], c_ratio = fc[["c_ratio"]],
       report = c(k_items = 9, c_ratio = fc[["c_ratio"]], sem_ref = fc[["sem_ref"]],
                  sdc_target = 1.96 * sqrt(2) * fc[["sem_ref"]]))
}

#' One meta-analysis of K samples, pooled three ways from the SAME estimates
#'
#' @return one row per arm (run_meta_study()'s contract): the pooled SDC's relative
#'   error against the median true SDC, whether its CI covers that median, whether the
#'   prediction interval covers a NEW population's SDC, the PI width relative to the
#'   target, I² and tau
.sem_pool_one <- function(cond, ctx, k = 9L) {
  K <- cond$K
  sem_ref <- ctx$sem_ref; c_ratio <- ctx$c_ratio
  n <- round(exp(stats::runif(K, log(50), log(1000))))
  u <- stats::rnorm(K + 1L, 0, cond$tau)
  sdc_new <- 1.96 * sqrt(2) * sem_ref * exp(u[K + 1L])
  st <- vapply(seq_len(K), function(j) {
    S <- .rel_draw(n[j], ctx$lam, ctx$fmt)
    c(alpha = (k / (k - 1)) * (1 - sum(diag(S)) / sum(S)), sd = sqrt(sum(S)) * exp(u[j]))
  }, numeric(2))
  target <- 1.96 * sqrt(2) * sem_ref          # the median of the true SDCs
  do.call(rbind, lapply(c("df_n", "df_nk", "oracle"), function(arm) {
    df <- if (identical(arm, "df_nk")) "nk" else "n"
    e <- suppressWarnings(es_from_sd_reliability(st["sd", ], st["alpha", ], n, k,
                                                 reliability_type = "alpha", sem_df = df))
    vi <- if (identical(arm, "oracle")) c_ratio / (2 * (n - 1)) else e$sem_se^2
    ok <- is.finite(e$sem) & is.finite(vi)
    res <- c(sdc = NA_real_, ci_lo = NA_real_, ci_up = NA_real_, pi_lo = NA_real_,
             pi_up = NA_real_, I2 = NA_real_, tau = NA_real_)
    fit <- function(ctrl) try(suppressWarnings(metafor::rma(yi = e$sem[ok], vi = vi[ok], method = "REML",
                                                             test = "knha", control = ctrl)), silent = TRUE)
    f <- fit(list())
    if (inherits(f, "try-error")) f <- fit(list(stepadj = 0.5, maxiter = 1000))
    if (!inherits(f, "try-error")) {
      b <- sem_backtransform(f, level = 0.95, pi_type = "riley")
      res[] <- c(b$sdc, b$sdc_ci_lo, b$sdc_ci_up, b$sdc_pi_lo, b$sdc_pi_up, f$I2, sqrt(f$tau2))
    }
    data.frame(method = arm,
               rel_bias = res[["sdc"]] / target - 1,
               ci_cov = as.numeric(res[["ci_lo"]] <= target & target <= res[["ci_up"]]),
               pi_cov = as.numeric(res[["pi_lo"]] <= sdc_new & sdc_new <= res[["pi_up"]]),
               pi_width_rel = (res[["pi_up"]] - res[["pi_lo"]]) / target,
               I2 = res[["I2"]], tau_hat = res[["tau"]], stringsAsFactors = FALSE)
  }))
}

.SEM_POOL_METRICS <- list(
  rel_bias     = list(label = "Relative bias of the pooled SDC (against the median true SDC)",
                      ideal = 0),
  ci_cov       = list(label = "Coverage of the median true SDC by the 95% CI", ideal = 0.95),
  pi_cov       = list(label = "Coverage of a new population's SDC by the 95% PI", ideal = 0.95),
  pi_width_rel = list(label = "PI width relative to the median true SDC", ideal = NA),
  I2           = list(label = "I2 (%)", ideal = NA),
  tau_hat      = list(label = "REML tau (log SEM scale)", ideal = NA))


## ---- runner ----------------------------------------------------------------------------

run_13 <- function(nrep = SIM_DEFAULTS$nrep, cores = SIM_DEFAULTS$cores) {
  load_metaconvert()
  if (!requireNamespace("metafor", quietly = TRUE)) stop("metafor is required for study 13")

  ## The targets are population SEMs; there is no same-sample statistic to score
  ## against, so the population target is the only one recorded.
  message("STUDY 13a: test-retest SEMs (ICC consistency, agreement, agreement + d, SD of differences)")
  a <- run_study("13a_sem_retest", build_grid_13a(), gen_sem_retest, estimate_sem_retest,
                 nrep, cores, targets = c(population = "theta_pop"))

  message("STUDY 13b: internal-consistency SEMs, df = n - 1 against (n - 1)(k - 1)")
  b <- run_study("13b_sem_alpha", build_grid_13b(), gen_sem_alpha, estimate_sem_alpha,
                 nrep, cores, targets = c(population = "theta_pop"))

  message("STUDY 13c: a pooled SDC (the BMJ case)")
  cc <- run_meta_study("13c_sem_pooling", build_grid_13c(), .sem_pool_one,
                       nrep = nrep, cores = cores, setup = .sem_pool_setup,
                       contrasts = list(c("df_nk", "df_n"), c("df_n", "oracle"),
                                        c("df_nk", "oracle")),
                       metrics = .SEM_POOL_METRICS)

  invisible(list(retest = a, alpha = b, pooling = cc))
}
