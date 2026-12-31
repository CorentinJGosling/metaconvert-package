#' Convert a risk difference and its standard error
#'
#' Converts a risk difference and its standard error into a number needed to treat, and into
#' an odds ratio and a risk ratio when `baseline_risk` is given
#'
#' @param rd Risk difference, entered as the risk of the non-exposed group minus that of the
#'   exposed group so that a protective effect gives a positive number needed to treat
#'   (NNT = 1/RD). An RD of the exposed group minus the non-exposed group is entered with
#'   its sign changed (see Details)
#' @param rd_se Standard error of the risk difference
#' @param n_exp Number of participants in the exposed group, not used in the computation
#' @param n_nexp Number of participants in the non-exposed group, not used in the
#'   computation
#' @param n_cases Number of cases in the two groups together, not used in the computation
#' @param n_controls Number of controls in the two groups together, not used in the
#'   computation
#' @param n_sample Total number of participants, not used in the computation
#' @param baseline_risk Proportion of cases in the non-exposed group, needed to convert the
#'   risk difference into an odds ratio and a risk ratio
#' @param reverse_rd If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the risk difference (RD) and its standard error into a number
#' needed to treat (NNT). With `baseline_risk`, it also gives an odds ratio (OR) and a risk
#' ratio (RR).
#'
#' ## Number needed to treat
#' \deqn{nnt = \frac{1}{rd}}{nnt = 1 / rd}
#' \deqn{nnt\_se = \frac{rd\_se}{rd^2}}{nnt_se = rd_se / rd^2}
#'
#' ## Odds ratio and risk ratio
#' The risk of the exposed group is \eqn{pt = baseline\_risk - rd}{pt = baseline_risk - rd}.
#' The standard errors come from the delta method, with the baseline risk taken as a fixed
#' constant
#' \deqn{or = \frac{pt \times (1 - baseline\_risk)}{baseline\_risk \times (1 - pt)}}{or = pt (1 - baseline_risk) / (baseline_risk (1 - pt))}
#' \deqn{logor\_se = \frac{rd\_se}{pt \times (1 - pt)}}{logor_se = rd_se / (pt (1 - pt))}
#' \deqn{rr = 1 - \frac{rd}{baseline\_risk}}{rr = 1 - rd / baseline_risk}
#' \deqn{logrr\_se = \frac{rd\_se}{|baseline\_risk - rd|}}{logrr_se = rd_se / |baseline_risk - rd|}
#'
#' ## Direction
#' `reverse_rd` reverses the effect sizes after their conversion. With `baseline_risk`, the
#' odds ratio and the risk ratio are therefore those of the RD as entered.
#'
#' For example, beside a baseline risk of 0.2, an RD of 0.10 with `reverse_rd = TRUE` gives a
#' risk ratio of 2, while an RD entered as -0.10 gives 1.5
#'
#' ## No standardized mean difference or correlation
#' A risk difference is not converted into a Cohen's d, a Hedges' g or a correlation. That
#' would need an odds ratio rebuilt from an assumed baseline risk, and with that risk taken
#' as known the standard errors would be too small.
#'
#' From binary data, the package gives a Cohen's d, a Hedges' g and a correlation only
#' through an odds ratio or a 2x2 table. To obtain them from a risk difference, convert it
#' to an odds ratio first, with the baseline risk, and use [es_from_or_se()].
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab RD\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + RR + NNT\cr
#'  \tab \cr
#'  \code{required input data} \tab rd + rd_se\cr
#'  \tab \cr
#' }
#'
#' @export es_from_rd_se
#'
#' @md
#'
#' @examples
#' es_from_rd_se(rd = 0.15, rd_se = 0.05, baseline_risk = 0.30)
es_from_rd_se <- function(rd, rd_se,
                          baseline_risk,
                          n_exp, n_nexp, n_cases, n_controls, n_sample,
                          reverse_rd) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("rd", "rd_se", "baseline_risk", "n_exp", "n_nexp", "n_cases", "n_controls",
                        "n_sample"), environment(), "es_from_rd_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)

  if (missing(rd)) rd <- rep(NA_real_, length(rd_se))
  if (missing(rd_se)) rd_se <- rep(NA_real_, length(rd))
  # Propagated unchanged into rd_se, nnt_se and the OR/RR conversions; a
  # non-positive value becomes a negative sampling variance. See
  # R/internal_guards.R.
  rd_se <- .positive_or_na(rd_se)
  if (missing(baseline_risk)) baseline_risk <- rep(NA_real_, length(rd))
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  if (missing(n_exp)) n_exp <- rep(NA_real_, length(rd))
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, length(rd))
  if (missing(n_cases)) n_cases <- rep(NA_real_, length(rd))
  if (missing(n_controls)) n_controls <- rep(NA_real_, length(rd))
  if (missing(n_sample)) n_sample <- rep(NA_real_, length(rd))
  if (missing(reverse_rd)) reverse_rd <- rep(FALSE, length(rd))
  .a <- list(rd = rd, rd_se = rd_se, baseline_risk = baseline_risk,
             n_exp = n_exp, n_nexp = n_nexp, n_cases = n_cases,
             n_controls = n_controls, n_sample = n_sample, reverse_rd = reverse_rd)
  .a <- .recycle_rows(.a, do.call(.n_rows, .a), "es_from_rd_se")
  list2env(.a, environment())
  reverse_rd <- .read_flag_argument(reverse_rd, "reverse_rd", "es_from_rd_se")
  # A risk difference is a difference of two probabilities, inside [-1, 1]: 15 (a
  # percentage typed for 0.15) gave an NNT of 0.067 that took 99.99% of the weight of a
  # measure = "nnt" pool (audit 2026-11-02b, B-03). es_from_rd_ci() and
  # es_from_rd_pval() delegate here.
  rd_out <- !is.na(rd) & (!is.finite(rd) | abs(rd) > 1)
  rd[rd_out] <- NA_real_
  rd_se[rd_out] <- NA_real_

  # OR -------
  # A risk difference converts to the ratio family (OR + RR + NNT) only. It is not
  # converted to a standardized mean difference or correlation, because RD -> SMD/r/z
  # is not identified without an assumed baseline_risk, and treating
  # baseline_risk as a fixed known constant yields anti-conservative SEs. The
  # standardized families are reached in metaConvert only through the odds ratio
  # or a raw 2x2 table (the Cox transform); see es_from_or_se() / es_from_2x2().
  treatment_risk <- baseline_risk - rd
  # Near a treatment risk of 0 or 1 the delta-method SEs of log(OR) and log(RR), which
  # divide by it, become very large but stay exact for the values given (rd = 0.2727
  # with baseline_risk = 0.273: SE(logOR) = 447, almost no weight). A refusal "within
  # the rounding of the reported values" was tried and withdrawn (audit 2026-10-07):
  # stored values lose their trailing zeros, so rd = 0.20 with baseline_risk = 0.25 was
  # read as rounded to +/- 0.05 and a treatment risk of 0.05 was refused.
  valid_pt <- !is.na(treatment_risk) & treatment_risk > 0 & treatment_risk < 1 &
              !is.na(baseline_risk) & baseline_risk > 0 & baseline_risk < 1

  or <- ifelse(valid_pt,
    (treatment_risk * (1 - baseline_risk)) / (baseline_risk * (1 - treatment_risk)),
    NA_real_
  )
  logOR <- suppressWarnings(log(or))
  # delta method
  logor_se <- ifelse(valid_pt, rd_se / abs(treatment_risk * (1 - treatment_risk)), NA_real_)

  es <- data.frame(
    logor = ifelse(reverse_rd, -logOR, logOR),
    logor_se = logor_se
  )
  es$logor_ci_lo <- es$logor - qnorm(.975) * logor_se
  es$logor_ci_up <- es$logor + qnorm(.975) * logor_se

  # RR -------
  valid_pt_rr <- !is.na(treatment_risk) & treatment_risk >= 0 & treatment_risk <= 1 &
                 !is.na(baseline_risk) & baseline_risk > 0 & baseline_risk <= 1
  rr <- ifelse(valid_pt_rr,
    treatment_risk / baseline_risk,
    NA_real_
  )
  rr <- ifelse(!is.na(rr) & rr > 0, rr, NA_real_)
  logRR <- suppressWarnings(log(rr))
  logrr_se <- ifelse(!is.na(rr) & !is.na(treatment_risk) & treatment_risk > 0,
    rd_se / abs(treatment_risk),
    NA_real_
  )

  es$logrr <- ifelse(reverse_rd, -logRR, logRR)
  es$logrr_se <- logrr_se
  es$logrr_ci_lo <- es$logrr - qnorm(.975) * logrr_se
  es$logrr_ci_up <- es$logrr + qnorm(.975) * logrr_se

  # RD -------
  es$rd <- ifelse(reverse_rd, -rd, rd)
  es$rd_se <- rd_se
  es$rd_ci_lo <- es$rd - qnorm(.975) * rd_se
  es$rd_ci_up <- es$rd + qnorm(.975) * rd_se

  # NNT -------
  es$nnt <- ifelse(rd == 0, NA, 1 / rd)
  es$nnt <- ifelse(reverse_rd, -es$nnt, es$nnt)
  es$nnt_se <- ifelse(rd == 0, NA, rd_se / rd^2)
  rd_ci_lo_raw <- rd - qnorm(.975) * rd_se
  rd_ci_up_raw <- rd + qnorm(.975) * rd_se
  # Non-strict: a bound landing exactly on 0 is still the Altman discontinuity, and
  # the reciprocal of +0 is a literal Inf where the neighbouring input returns NA.
  crosses_zero <- (rd_ci_lo_raw <= 0 & rd_ci_up_raw >= 0) | rd == 0
  es$nnt_ci_lo <- ifelse(crosses_zero, NA,
                          ifelse(reverse_rd, -1 / rd_ci_lo_raw, 1 / rd_ci_up_raw))
  es$nnt_ci_up <- ifelse(crosses_zero, NA,
                          ifelse(reverse_rd, -1 / rd_ci_up_raw, 1 / rd_ci_lo_raw))

  es$info_used <- "rd_se"
  return(es)
}


#' Convert a risk difference and its 95% CI
#'
#' Computes the standard error of a risk difference from its 95% CI, then the effect sizes
#' as [es_from_rd_se()] does
#'
#' @param rd Risk difference, entered as the risk of the non-exposed group minus that of the
#'   exposed group so that a protective effect gives a positive number needed to treat
#'   (NNT = 1/RD). An RD of the exposed group minus the non-exposed group is entered with
#'   its sign changed (see Details of [es_from_rd_se()])
#' @param rd_ci_lo Lower bound of the 95% CI of the risk difference
#' @param rd_ci_up Upper bound of the 95% CI of the risk difference
#' @param n_exp Number of participants in the exposed group, not used in the computation
#' @param n_nexp Number of participants in the non-exposed group, not used in the
#'   computation
#' @param n_cases Number of cases in the two groups together, not used in the computation
#' @param n_controls Number of controls in the two groups together, not used in the
#'   computation
#' @param n_sample Total number of participants, not used in the computation
#' @param baseline_risk Proportion of cases in the non-exposed group
#' @param reverse_rd If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function computes the standard error of the risk difference from its 95% CI
#' (Cochrane Handbook, section 6.3.1), then the effect sizes as [es_from_rd_se()]
#' \deqn{rd\_se = \frac{rd\_ci\_up - rd\_ci\_lo}{2 \times qnorm(.975)}}{rd_se = (rd_ci_up - rd_ci_lo) / (2 * qnorm(.975))}
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab RD\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + RR + NNT\cr
#'  \tab \cr
#'  \code{required input data} \tab rd + rd_ci_lo + rd_ci_up\cr
#'  \tab \cr
#' }
#'
#' @export es_from_rd_ci
#'
#' @md
#'
#' @examples
#' es_from_rd_ci(
#'   rd = 0.15, rd_ci_lo = 0.05, rd_ci_up = 0.25,
#'   baseline_risk = 0.30
#' )
es_from_rd_ci <- function(rd, rd_ci_lo, rd_ci_up,
                          baseline_risk,
                          n_exp, n_nexp, n_cases, n_controls, n_sample,
                          reverse_rd,
                          ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("rd", "rd_ci_lo", "rd_ci_up", "baseline_risk", "n_exp", "n_nexp", "n_cases", "n_controls",
                        "n_sample"), environment(), "es_from_rd_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)

  if (missing(rd)) rd <- rep(NA_real_, length(rd_ci_lo))
  if (missing(rd_ci_lo)) rd_ci_lo <- rep(NA_real_, length(rd))
  if (missing(rd_ci_up)) rd_ci_up <- rep(NA_real_, length(rd))
  if (missing(baseline_risk)) baseline_risk <- rep(NA_real_, length(rd))
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  if (missing(n_exp)) n_exp <- rep(NA_real_, length(rd))
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, length(rd))
  if (missing(n_cases)) n_cases <- rep(NA_real_, length(rd))
  if (missing(n_controls)) n_controls <- rep(NA_real_, length(rd))
  if (missing(n_sample)) n_sample <- rep(NA_real_, length(rd))
  if (missing(reverse_rd)) reverse_rd <- rep(FALSE, length(rd))
  .a <- list(rd = rd, rd_ci_lo = rd_ci_lo, rd_ci_up = rd_ci_up,
             baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
             n_cases = n_cases, n_controls = n_controls, n_sample = n_sample,
             reverse_rd = reverse_rd, ci_level = ci_level)
  .a <- .recycle_rows(.a, do.call(.n_rows, .a), "es_from_rd_ci")
  list2env(.a, environment())
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  reverse_rd <- .read_flag_argument(reverse_rd, "reverse_rd", "es_from_rd_ci")

  rd_se <- .ci_width(rd_ci_lo, rd_ci_up) / (2 * qnorm(p_ci))

  es <- es_from_rd_se(
    rd = rd, rd_se = rd_se,
    baseline_risk = baseline_risk,
    n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls,
    n_sample = n_sample,
    reverse_rd = reverse_rd
  )

  # An interval that gives no standard error (an infinite bound, or two equal bounds) lends the
  # NNT none either: the NNT of rd stayed, without an SE, where a missing bound gives none
  # (audit 2026-11-15, the non-finite sweep of jC-03).
  es <- .blank_nnt(es, is.na(.positive_or_na(rd_se)))
  es$info_used <- "rd_ci"
  return(es)
}


#' Convert a risk difference and its p-value
#'
#' Computes the standard error of a risk difference from its p-value, then the effect sizes
#' as [es_from_rd_se()] does
#'
#' @param rd Risk difference, entered as the risk of the non-exposed group minus that of the
#'   exposed group so that a protective effect gives a positive number needed to treat
#'   (NNT = 1/RD). An RD of the exposed group minus the non-exposed group is entered with
#'   its sign changed (see Details of [es_from_rd_se()])
#' @param rd_pval P-value of the risk difference
#' @param n_exp Number of participants in the exposed group, not used in the computation
#' @param n_nexp Number of participants in the non-exposed group, not used in the
#'   computation
#' @param n_cases Number of cases in the two groups together, not used in the computation
#' @param n_controls Number of controls in the two groups together, not used in the
#'   computation
#' @param n_sample Total number of participants, not used in the computation
#' @param baseline_risk Proportion of cases in the non-exposed group
#' @param reverse_rd If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes the standard error of the risk difference from its p-value
#' (Cochrane Handbook, section 6.3.1), then the effect sizes as [es_from_rd_se()]
#' \deqn{rd\_se = \left|\frac{rd}{qnorm(rd\_pval / 2, lower.tail = FALSE)}\right|}{rd_se = abs(rd / qnorm(rd_pval / 2, lower.tail = FALSE))}
#'
#' @references
#' Higgins, J. P., Thomas, J., Chandler, J., Cumpston, M., Li, T., Page, M. J., & Welch, V. A. (Eds.). (2019). Cochrane handbook for systematic reviews of interventions. John Wiley & Sons.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab RD\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + RR + NNT\cr
#'  \tab \cr
#'  \code{required input data} \tab rd + rd_pval\cr
#'  \tab \cr
#' }
#'
#' @export es_from_rd_pval
#'
#' @md
#'
#' @examples
#' es_from_rd_pval(
#'   rd = 0.15, rd_pval = 0.01,
#'   baseline_risk = 0.30
#' )
es_from_rd_pval <- function(rd, rd_pval,
                            baseline_risk,
                            n_exp, n_nexp, n_cases, n_controls, n_sample,
                            reverse_rd) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("rd", "rd_pval", "baseline_risk", "n_exp", "n_nexp", "n_cases", "n_controls",
                        "n_sample"), environment(), "es_from_rd_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # The direction is the risk difference's, so the flag is that of the 'rd' column (maintainer,
  # QH9 of the broad audit of 59f8bb0, hF-04; reverse_rd_pval is gone).
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)

  if (missing(rd)) rd <- rep(NA_real_, length(rd_pval))
  if (missing(rd_pval)) rd_pval <- rep(NA_real_, length(rd))
  if (missing(baseline_risk)) baseline_risk <- rep(NA_real_, length(rd))
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  if (missing(n_exp)) n_exp <- rep(NA_real_, length(rd))
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, length(rd))
  if (missing(n_cases)) n_cases <- rep(NA_real_, length(rd))
  if (missing(n_controls)) n_controls <- rep(NA_real_, length(rd))
  if (missing(n_sample)) n_sample <- rep(NA_real_, length(rd))
  if (missing(reverse_rd)) reverse_rd <- rep(FALSE, length(rd))
  .a <- list(rd = rd, rd_pval = rd_pval, baseline_risk = baseline_risk,
             n_exp = n_exp, n_nexp = n_nexp, n_cases = n_cases,
             n_controls = n_controls, n_sample = n_sample,
             reverse_rd = reverse_rd)
  .a <- .recycle_rows(.a, do.call(.n_rows, .a), "es_from_rd_pval")
  list2env(.a, environment())
  reverse_rd <- .read_flag_argument(reverse_rd, "reverse_rd", "es_from_rd_pval")

  rd_pval <- .pval_or_na(rd_pval)  # p <= 0 or p >= 1: no finite se, see .pval_or_na()
  z_rd <- qnorm(rd_pval / 2, lower.tail = FALSE)
  rd_se <- abs(rd / z_rd)

  es <- es_from_rd_se(
    rd = rd, rd_se = rd_se,
    baseline_risk = baseline_risk,
    n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls,
    n_sample = n_sample,
    reverse_rd = reverse_rd
  )

  es <- .blank_nnt(es, is.na(rd_se))
  es$info_used <- "rd_pval"
  return(es)
}
