## =============================================================================
## STUDY 10 -- the reliability family (ICC, Cronbach's alpha)
##
## WHY THIS EXISTS
##   Until now `simulations/` had ZERO coverage of the psychometric family:
##   grep -i "alpha|icc|omega" over studies/ and R/ returned nothing, while nine
##   studies covered the conversion routes. That gap mattered more than a missing
##   row in a coverage table, because the reliability audit produced several
##   numbers that lived only in commit messages and code comments -- each one a
##   simulation run once and thrown away. Anything asserted that way cannot be
##   re-checked when the code moves underneath it, which is exactly what happened
##   to the "coverage around 0.74-0.76" claim this study now replaces.
##
##   These quantities are made reproducible here, at a fixed seed:
##
##     10a  the ICC(2,1) agreement-type coverage table       (roadmap 1.1)
##     v36_false_positive_rate()  the reliability-induction FP rate (roadmap 2.1)
##     icc_se_by_k()              how far k moves the ICC SE       (V42's premise)
##     10c  Bonett against Fisher TF, the ICC scales          (roadmap 1.5, lot 3)
##
## 10c, AND WHY IT WAITED
##   Roadmap 3.1 also asked for the low-ICC Bonett-vs-Fisher-TF pooling comparison
##   (roadmap 1.5). It was deliberately absent while `icc_to_es = "fisher_tf"` was
##   not implemented: simulating it would have meant re-typing the candidate formula
##   and scoring the package against a private copy of a method it did not ship.
##   The route shipped in lot 3 of the COSMIN audit (2026-09-28), with the Tier-2
##   branch that used to fail open (a false [INVALID] on every ICC above 0.762 at
##   k = 2) given its own Fisher case, so 10c calls the real route. Two parts:
##     10c calibration  the per-study estimate, SE and interval on both scales, for
##                      the agreement estimator ICC(A,1) scored against the agreement
##                      ICC and the consistency estimator ICC(C,1) scored against the
##                      consistency ICC, across rater (occasion) variance;
##     10c pooling      what each scale does to a POOLED ICC: bias, Knapp-Hartung
##                      coverage, and the prediction interval's coverage of a new
##                      study's true ICC, with Monte Carlo uncertainty of the
##                      Fisher - Bonett differences taken on the PAIRED replications.
##   Bhat & Beretvas (2026) derive and test Fisher TF for a one-way ICC of clustered
##   data; its transposition to a two-way test-retest ICC is what 10c measures.
##
## STRUCTURE
##   10a and the 10c calibration use the run_study() harness, because they score an
##   ESTIMATOR against a known target and that is what the harness is for. The 10c
##   pooling part uses run_meta_study() (R/10_meta_runner.R): its unit is a whole
##   meta-analysis. The other two are standalone deterministic functions in the style
##   of 99_route_equivalence.R: they measure a FLAG's behaviour, not an estimate's, so
##   they have no target column and do not fit the generate/estimate contract.
##   The data-generating mechanisms (.icc_twoway_draw(), .icc_ms_draw(),
##   .icc_true_draw()) live in R/09_reliability_dgp.R.
##
## OUTPUT (data/aggregated/)
##   10a_icc_agreement_coverage_nrep<N>.csv   the agreement ICC's closed-form interval,
##                                            scored against the population ICC
##   10b_v36_false_positive_reps400.csv       V36's false-positive rate
##   10c_icc_scale_calibration_nrep<N>.csv    four methods (scale x estimator), each on
##                                            its own target
##   10c_icc_scale_pooling_reps<N>.csv        pooled ICCs, run_meta_study() long format
## =============================================================================


## ---- 10a: data-generating mechanism -----------------------------------------
##
## Two-way random-effects design (.icc_twoway_draw() in R/09_reliability_dgp.R),
## which is what an absolute-agreement ICC(2,1) assumes and what the package's SE
## formula does NOT:
##
##     y_ij = mu + a_i + b_j + e_ij
##       a_i ~ N(0, s2_subj)     subject
##       b_j ~ N(0, s2_rater)    rater      <- the term the SE formula omits
##       e_ij ~ N(0, s2_err)     residual
##
##     ICC(2,1) = s2_subj / (s2_subj + s2_rater + s2_err)
##
## `rater_share` is the fraction of the NON-SUBJECT variance carried by raters.
## At rater_share = 0 the design collapses to one-way and the package formula is
## correct; everything above 0 is the regime the formula approximates away.
##
## The meta-analyst never sees the variance components -- only the ICC estimate,
## n and k -- so that is all `generate()` hands on. The estimate is the
## Shrout & Fleiss (1979) ICC(2,1):
##
##     ICC = (MSR - MSE) / (MSR + (k-1) MSE + k (MSC - MSE) / n)
##
## which is what a primary study would have computed and printed.
gen_icc <- function(cond, nrep) {
  n <- cond$n; k <- cond$k
  out <- vapply(seq_len(nrep), function(i) {
    icc_hat <- .icc_twoway_draw(n, k, cond$icc, cond$rater_share)[["icc_agreement"]]
    ## An ICC estimate can fall outside the parameter space in small samples.
    ## Clamp just inside it: es_from_icc() refuses |icc| >= 1 by design, and a
    ## row NA'd there would be scored as non-estimable rather than as the
    ## extreme value it is.
    c(icc = min(max(icc_hat, -0.999), 0.999), n_sample = n, n_measurements = k)
  }, numeric(3))

  dat <- as.data.frame(t(out))
  ## The estimand, on the analysis scale the package reports. There is no
  ## same-sample target: the ICC is a variance-component ratio, so the "sample value"
  ## IS the estimate being scored. The study records the population target only.
  dat$theta_pop <- log(1 - cond$icc)
  dat
}


## ---- 10a: estimator ----------------------------------------------------------
## One vectorised call to the package route, per the runner's contract. Only the
## agreement type is scored: `icc_type` moves neither the estimate nor the SE (one
## shared formula), so a consistency arm would repeat every number of this one.
## icc_type_is_inert() below shows the identity to the last digit, and
## tests/test-study-10-reliability.R pins it -- it is why flipping the default to
## "consistency" was rejected as a remedy for roadmap 1.1.
estimate_icc <- function(dat, cond) {
  res <- es_from_icc(
    icc = dat$icc, n_sample = dat$n_sample,
    n_measurements = dat$n_measurements, icc_type = "agreement",
    ## the closed-form (n, k) SE is the object under study, so ask for it
    ## explicitly rather than depending on convert_df's default
    agreement_se = "compute"
  )
  pc <- as_method(res, "icc", "agreement")
  pc$route <- "package"
  pc$scale <- "bonett"
  pc
}


build_grid_10a <- function() {
  expand.grid(
    ## n spans the range where the problem is claimed to WORSEN, which is the
    ## whole point: a bounded "0.74-0.76" reads as a fixed penalty, and the
    ## defect is that coverage falls as n grows.
    n           = c(20, 50, 200, 1000),
    k           = c(2, 3),
    icc         = c(0.80),
    ## 0 is the null case the formula is exact for -- it is in the grid so the
    ## comparison is internal and does not rest on trusting the implementation.
    rater_share = c(0, 0.2, 0.5, 0.8),
    KEEP.OUT.ATTRS = FALSE
  )
}


## ---- 10c: the two ICC analysis scales (icc_to_es = "bonett" / "fisher_tf") ---------
##
## The mean squares of the balanced two-way design are drawn from their exact scaled
## chi-square distributions (.icc_ms_draw() in R/09_reliability_dgp.R): exact, not an
## approximation, and it is what lets the pooling part afford whole meta-analyses.
## tests/test-study-10-reliability.R checks the draw against 10a's raw-data generator.
## The two estimators a primary study prints:
##     ICC(A,1) = (MSR - MSE) / (MSR + (k - 1) MSE + k (MSC - MSE) / n)   agreement
##     ICC(C,1) = (MSR - MSE) / (MSR + (k - 1) MSE)                       consistency
## with targets s2_subj / (s2_subj + s2_rater + s2_err) and s2_subj / (s2_subj + s2_err).
## Nothing is clamped: an estimate at or below -1/(k - 1) has no Fisher transform, and
## the route returning NA there is counted as non-estimable, which is part of what is
## being measured.

#' A target on a method's own analysis scale, through the package route itself
#'
#' The transform is not re-typed: es_from_icc() computes the effect size of the TRUE
#' value, so the target moves with the route if the route ever changes.
.icc_scale_target <- function(rho, k, scale) {
  suppressWarnings(es_from_icc(icc = rho, n_measurements = k, icc_type = "consistency",
                               icc_to_es = scale)$icc)
}

gen_icc_scale <- function(cond, nrep) {
  d <- .icc_ms_draw(rep(cond$n, nrep), cond$k, cond$icc, cond$rater_share)
  d$n_sample <- cond$n
  d$n_measurements <- cond$k
  d
}

## Four methods: each scale with each estimator, the agreement estimator scored against
## the agreement ICC and the consistency estimator against the consistency ICC. The
## targets are per method (the runner leaves an estimate()-supplied target alone).
estimate_icc_scale <- function(dat, cond) {
  targets <- c(agreement = cond$icc,
               consistency = .icc_consistency_target(cond$icc, cond$rater_share))
  pieces <- list()
  for (sc in c("bonett", "fisher_tf")) for (est in c("agreement", "consistency")) {
    res <- suppressWarnings(es_from_icc(
      icc = dat[[paste0("icc_", est)]], n_sample = dat$n_sample,
      n_measurements = dat$n_measurements, icc_type = est, icc_to_es = sc,
      agreement_se = "compute"))
    pc <- as_method(res, "icc", paste(sc, est, sep = "_"))
    pc$theta_pop <- .icc_scale_target(targets[[est]], cond$k, sc)
    pc$scale <- sc
    pc$estimator <- est
    pieces[[paste(sc, est)]] <- pc
  }
  do.call(rbind, pieces)
}

build_grid_10c <- function() {
  expand.grid(
    n           = c(20, 50, 200, 1000),
    k           = c(2, 3),
    ## the low ICC is where roadmap 1.5 expected the scales to part: Bonett's variance
    ## 2(1 + (k - 1) rho)^2 / (k (k - 1)(n - 1)) moves with rho, Fisher's does not
    icc         = c(0.2, 0.5, 0.8),
    rater_share = c(0, 0.2, 0.5),
    KEEP.OUT.ATTRS = FALSE
  )
}


## ---- 10c pooling: what each scale does to a pooled ICC -------------------------------

build_grid_10c_pool <- function() {
  expand.grid(icc = c(0.2, 0.5, 0.8), K = c(5L, 20L), tau = c(0, 0.05),
              design = c("consistency", "agreement"),
              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

#' The condition's target: the median of the true ICCs (the pooled mean on either
#' analysis scale back-transforms to a median, not to a mean)
.icc_pool_setup <- function(cond, shared) {
  list(report = c(target_median = .icc_true_median(cond$icc, cond$tau)))
}

#' One meta-analysis, pooled on both scales from the SAME studies
#'
#' K studies of dispersed size, n log-uniform on [30, 500] (Partlett & Riley 2017's
#' point that a pool rarely has equal n), k = 2 occasions. `consistency`: no occasion
#' variance, the consistency estimator. `agreement`: a fifth of the non-subject
#' variance on the occasions, the agreement estimator, which no (n, k) variance covers
#' (10a). REML with Knapp-Hartung, back-transformed by reliability_backtransform() with
#' the t(K - 2) prediction interval, as a reviewer using the package would.
#'
#' @return one row per scale (run_meta_study()'s contract): the pooled ICC's error
#'   against the median true ICC, whether its CI covers that median, whether the
#'   prediction interval covers a NEW study's true ICC, the PI width and I²
.icc_pool_one <- function(cond, ctx, k = 2L) {
  K <- cond$K
  rho <- .icc_true_draw(K + 1L, cond$icc, cond$tau)
  rho_new <- rho[K + 1L]; rho <- rho[seq_len(K)]
  n <- round(exp(stats::runif(K, log(30), log(500))))
  rs <- if (identical(cond$design, "agreement")) 0.2 else 0
  d <- .icc_ms_draw(n, k, rho, rs)
  est <- if (identical(cond$design, "agreement")) d$icc_agreement else d$icc_consistency
  target <- ctx$report[["target_median"]]
  do.call(rbind, lapply(c("bonett", "fisher_tf"), function(sc) {
    e <- suppressWarnings(es_from_icc(icc = est, n_sample = n, n_measurements = k,
                                      icc_type = cond$design, icc_to_es = sc,
                                      agreement_se = "compute"))
    ok <- is.finite(e$icc) & is.finite(e$icc_se) & e$icc_se > 0
    res <- c(est = NA_real_, ci_lo = NA_real_, ci_up = NA_real_, pi_lo = NA_real_,
             pi_up = NA_real_, I2 = NA_real_)
    if (sum(ok) >= 3L) {
      fit <- function(ctrl) try(suppressWarnings(metafor::rma(yi = e$icc[ok], sei = e$icc_se[ok],
                                                               method = "REML", test = "knha",
                                                               control = ctrl)), silent = TRUE)
      f <- fit(list())
      if (inherits(f, "try-error")) f <- fit(list(stepadj = 0.5, maxiter = 1000))
      if (!inherits(f, "try-error")) {
        bt <- suppressWarnings(reliability_backtransform(f, method = sc, n_measurements = k,
                                                         pi_type = "riley"))
        res[] <- c(bt$reliability, bt$reliability_ci_lo, bt$reliability_ci_up,
                   bt$reliability_pi_lo, bt$reliability_pi_up, f$I2)
      }
    }
    data.frame(method = sc,
               bias = res[["est"]] - target,
               ci_cov = as.numeric(res[["ci_lo"]] <= target & target <= res[["ci_up"]]),
               pi_cov = as.numeric(res[["pi_lo"]] <= rho_new & rho_new <= res[["pi_up"]]),
               pi_width = res[["pi_up"]] - res[["pi_lo"]],
               I2 = res[["I2"]], stringsAsFactors = FALSE)
  }))
}

.ICC_POOL_METRICS <- list(
  bias     = list(label = "Bias of the pooled ICC (against the median true ICC)", ideal = 0),
  ci_cov   = list(label = "Coverage of the median true ICC by the 95% CI", ideal = 0.95),
  pi_cov   = list(label = "Coverage of a new study's true ICC by the 95% PI", ideal = 0.95),
  pi_width = list(label = "Width of the 95% prediction interval (ICC scale)", ideal = NA),
  I2       = list(label = "I2 (%)", ideal = NA))


run_10 <- function(nrep = SIM_DEFAULTS$nrep, cores = SIM_DEFAULTS$cores) {
  load_metaconvert()

  ## One target per row: the population ICC. There is no same-sample statistic to score
  ## against (see gen_icc()), so no `sample` rows that would only repeat these.
  message("STUDY 10a: ICC(2,1) agreement-type SE, coverage against rater variance")
  a <- run_study("10a_icc_agreement_coverage", build_grid_10a(),
                 gen_icc, estimate_icc, nrep, cores,
                 targets = c(population = "theta_pop"))

  # 10b SHIPPED WITHOUT A PRODUCER. The CSV was in data/aggregated/ but nothing in the
  # codebase wrote it -- so it could not be regenerated by run_everything(), and under
  # the provenance scheme it could not be recorded either. v36_false_positive_rate() is
  # seeded, and reproduces the shipped file byte-for-byte (md5
  # dcbf27425441079c85b66ad54bdbfbb8), so giving it the writer it always needed changes
  # no number. It is not a run_study() call -- it measures a FLAG, not an estimator, so
  # it has no target column -- hence the explicit write plus write_provenance().
  message("STUDY 10b: V36 reliability-induction false-positive rate")
  reps_10b <- 400L
  b <- v36_false_positive_rate(reps = reps_10b)
  dir.create(dir_agg(), recursive = TRUE, showWarnings = FALSE)
  f_b <- dir_agg(sprintf("10b_v36_false_positive_reps%d.csv", reps_10b))
  utils::write.csv(b, f_b, row.names = FALSE)
  write_provenance(basename(f_b))
  message("  -> ", f_b)

  message("STUDY 10c: Bonett against Fisher TF, per study (calibration)")
  c1 <- run_study("10c_icc_scale_calibration", build_grid_10c(),
                  gen_icc_scale, estimate_icc_scale, nrep, cores,
                  targets = c(population = "theta_pop"))

  message("STUDY 10c: Bonett against Fisher TF, pooled (whole meta-analyses)")
  if (!requireNamespace("metafor", quietly = TRUE)) stop("metafor is required for study 10c")
  c2 <- run_meta_study("10c_icc_scale_pooling", build_grid_10c_pool(), .icc_pool_one,
                       nrep = nrep, cores = cores, setup = .icc_pool_setup,
                       contrasts = list(c("fisher_tf", "bonett")),
                       metrics = .ICC_POOL_METRICS)

  invisible(list(icc_coverage = a, v36_fp = b, scale_calibration = c1, scale_pooling = c2))
}


## =============================================================================
## Deterministic checks -- not run_study(), because they measure a FLAG rather
## than an estimator and so have no target column. Same role as
## ancova_equivalence() in 99_route_equivalence.R.
## =============================================================================

#' Measured false-positive rate of V36 (reliability induction)
#'
#' V36 flags a reliability coefficient reported by two DIFFERENT studies, as a
#' possible sign of reliability induction. Every alpha here is drawn
#' independently, so there is NO induction anywhere and every flag raised is a
#' false positive.
#'
#' The result decides a design question. The roadmap proposed tightening the
#' entropy gate to require 4 decimals; that is refuted by the 4-decimal column,
#' because the driver is POOL SIZE, not precision -- with ~150 plausible
#' three-decimal values in [.78, .93] a 30-study pool has C(30,2)/150 ~ 3
#' expected collisions, so a match is the norm. No decimal gate fixes a birthday
#' problem, which is why the message was reworded instead.
#'
#' `n_round` matters more than it looks: round sample sizes (multiples of 50)
#' collide with each other as readily as two-decimal alphas do, and the
#' 2-decimal clause of the gate keys on an identical n_sample.
#'
#' @param k pool sizes to test
#' @param dp decimal places the coefficient is reported to
#' @param n_round whether sample sizes are round numbers
#' @param reps pools per cell
#' @return a data.frame: pool_fp = share of pools with at least one flag,
#'   row_fp = share of rows flagged
v36_false_positive_rate <- function(k = c(10, 30, 100), dp = c(2, 3, 4),
                                    n_round = c(TRUE, FALSE), reps = 400L) {
  load_metaconvert()
  grid <- expand.grid(k = k, dp = dp, n_round = n_round, KEEP.OUT.ATTRS = FALSE)
  out <- vector("list", nrow(grid))

  for (g in seq_len(nrow(grid))) {
    kk <- grid$k[g]; dd <- grid$dp[g]; nr <- grid$n_round[g]
    set.seed(condition_seed("10_v36_false_positive", g), kind = "L'Ecuyer-CMRG")
    pools <- 0L; rows <- 0L

    for (r in seq_len(reps)) {
      a <- round(stats::runif(kk, 0.78, 0.93), dd)
      n <- if (nr) sample(seq(50, 500, by = 50), kk, TRUE) else sample(50:500, kk, TRUE)
      d <- data.frame(study_id = paste0("S", seq_len(kk)),
                      cronbach_alpha = a, n_sample = n, n_items = 10)
      ## Tier 1 directly: V36 is an input-data check, so the whole effect-size
      ## machinery is irrelevant to it. Going through convert_df() + summary()
      ## instead makes the same sweep ~100x slower for an identical answer.
      iss <- suppressWarnings(
        metaConvert:::.validate_input_data(d, verbose = FALSE))$issues
      ## the message lost its capitals on 2026-10-08 (public-text rules), so match it
      ## without regard to case
      hit <- grepl("prompt to check the primary sources", iss, ignore.case = TRUE)
      if (any(hit)) pools <- pools + 1L
      rows <- rows + sum(hit)
    }
    out[[g]] <- data.frame(k = kk, dp = dd, n_round = nr,
                           pool_fp = pools / reps,
                           row_fp = rows / (reps * kk))
  }
  do.call(rbind, out)
}


#' How far the measurement count moves the ICC standard error
#'
#' The premise behind V42. V37 (its alpha counterpart) was written for an
#' 8-vs-18 item-count mix-up, which moves the alpha SE by 1.039x -- far under
#' D2's 3x outlier gate, so nothing else in the package can see it. This
#' quantifies the same thing for k, and the answer is rho-dependent, which is
#' why the roadmap's single "1.435x" could not be reproduced as a single number.
#'
#' Deterministic: no simulation, just the closed-form SE evaluated across k.
#'
#' @param rho ICC values to evaluate
#' @param k measurement counts
#' @param n sample size
#' @return a data.frame with the max/min SE ratio across k, per rho
icc_se_by_k <- function(rho = c(0.3, 0.5, 0.7, 0.8, 0.9),
                        k = 2:10, n = 100) {
  load_metaconvert()
  out <- lapply(rho, function(rr) {
    se <- vapply(k, function(kk) {
      es_from_icc(rr, n, kk, agreement_se = "compute")$icc_se
    }, numeric(1))
    data.frame(rho = rr, k_min = min(k), k_max = max(k), n = n,
               se_at_k_min = se[1], se_at_k_max = se[length(se)],
               ratio_max_min = max(se) / min(se))
  })
  do.call(rbind, out)
}


#' The identity that killed one of roadmap 1.1's two proposed remedies
#'
#' Flipping the default `icc_type` from "agreement" to "consistency" was offered
#' as a fix for the anti-conservative agreement SE. It cannot be one: the two
#' types share a single SE formula, so the change is numerically inert and only
#' relabels rows. Asserting that in a comment is weaker than showing it, and the
#' difference is exactly 0 rather than merely small.
#'
#' @return a data.frame of the paired estimates and their differences
icc_type_is_inert <- function() {
  load_metaconvert()
  cells <- expand.grid(icc = c(-0.2, 0.5, 0.8, 0.95), n = c(30, 120),
                       k = c(2, 3, 5), KEEP.OUT.ATTRS = FALSE)
  res <- lapply(seq_len(nrow(cells)), function(i) {
    p <- cells[i, ]
    A <- es_from_icc(p$icc, p$n, p$k, icc_type = "agreement",
                     agreement_se = "compute")
    C <- es_from_icc(p$icc, p$n, p$k, icc_type = "consistency",
                     agreement_se = "compute")
    data.frame(icc = p$icc, n = p$n, k = p$k,
               es_diff = abs(A$icc - C$icc),
               se_diff = abs(A$icc_se - C$icc_se))
  })
  do.call(rbind, res)
}
