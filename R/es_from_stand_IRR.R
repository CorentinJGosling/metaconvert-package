#' Convert the numbers of cases and the person-time of two groups
#'
#' Computes the incidence rate ratio of two groups from their numbers of cases and their
#' person-time, with the incidence rate difference and the number needed to treat
#'
#' @param n_cases_exp Number of cases in the exposed group
#' @param n_cases_nexp Number of cases in the non-exposed group
#' @param time_exp Disease-free person-time of observation in the exposed group
#' @param time_nexp Disease-free person-time of observation in the non-exposed group
#' @param baseline_rate Incidence rate of events per person-time in the non-exposed group.
#'   When it is missing, n_cases_nexp / time_nexp is used
#' @param reverse_irr If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes the incidence rate ratio (IRR) of two groups from their numbers of
#' cases and their disease-free person-time (Cochrane Handbook, section 6.7.1)
#' \deqn{logirr = log(\frac{n\_cases\_exp / time\_exp}{n\_cases\_nexp / time\_nexp})}
#' \deqn{logirr\_se = \sqrt{\frac{1}{n\_cases\_exp} + \frac{1}{n\_cases\_nexp}}}
#'
#' When a group has no event, 0.5 is added to both counts, as
#' `metafor::escalc(measure = "IRR")` does by default. The incidence rate difference and the
#' NNT below use the same corrected counts.
#'
#' ## Incidence rate difference and NNT
#' The person-time NNT follows Mayne et al. (2006), with `baseline_rate` the incidence rate of
#' the non-exposed group. The incidence rate difference is in the `rd` columns
#' \deqn{ird = baseline\_rate \times (1 - irr)}
#' \deqn{nnt = \frac{1}{ird}}
#'
#' Without `baseline_rate`, the standard error of the rate difference comes from the two
#' observed rates (first formula). With a `baseline_rate` entered by the user, it comes from
#' the delta method (second formula)
#' \deqn{ird\_se = \sqrt{\frac{n\_cases\_exp}{time\_exp^2} + \frac{n\_cases\_nexp}{time\_nexp^2}}}
#' \deqn{ird\_se = baseline\_rate \times IRR \times logirr\_se}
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
#'  \code{natural effect size measure} \tab IRR + IRD (returned in the \code{rd} columns) + NNT\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab N/A\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Incidence Rate Ratio'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_cases_time
#'
#' @references
#' Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' Mayne, T. J., Whalen, E., & Vu, A. (2006). Annualized was found better than absolute risk reduction in the calculation of number needed to treat in chronic conditions. Journal of Clinical Epidemiology, 59(3), 217-223. https://doi.org/10.1016/j.jclinepi.2005.07.006
#'
#' @md
#'
#' @examples
#' es_from_cases_time(
#'   n_cases_exp = 241, n_cases_nexp = 554,
#'   time_exp = 12.764, time_nexp = 19.743
#' )
es_from_cases_time <- function(n_cases_exp, n_cases_nexp, time_exp, time_nexp,
                                baseline_rate, reverse_irr) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("n_cases_exp", "n_cases_nexp", "time_exp", "time_nexp",
                        "baseline_rate"), environment(), "es_from_cases_time")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (missing(reverse_irr)) reverse_irr <- rep(FALSE, length(n_cases_exp))
  reverse_irr <- .read_flag_argument(reverse_irr, "reverse_irr", "es_from_cases_time")
  if (missing(baseline_rate)) baseline_rate <- rep(NA_real_, length(n_cases_exp))
  # A scalar baseline_rate (one external control-arm rate for a whole review) made
  # provided_baseline length 1, and the two ifelse() selectors below returned length-1
  # vectors that were recycled: every row got row 1's rate difference, SE and NNT
  # while logirr stayed correct (AUDIT-2026-09-07). Recycle every per-row argument.
  .a <- .recycle_rows(list(n_cases_exp = n_cases_exp, n_cases_nexp = n_cases_nexp,
                           time_exp = time_exp, time_nexp = time_nexp,
                           baseline_rate = baseline_rate, reverse_irr = reverse_irr),
                      .n_rows(n_cases_exp, n_cases_nexp, time_exp, time_nexp, baseline_rate,
                              reverse_irr), "es_from_cases_time")
  list2env(.a, environment())

  # Direct-call guards (the pipeline refuses these at Tier-1): a non-positive
  # person-time, a negative count or a non-positive baseline rate is not data. Without
  # them time_exp = 0 returned logirr = Inf with nnt = 0 and rd = -Inf, and a negative
  # count NaN plus a stray base-R warning (AUDIT-2026-09-07 minor).
  time_exp <- .positive_or_na(time_exp)
  time_nexp <- .positive_or_na(time_nexp)
  # A count that is not a finite number is no count, as a negative one, the rule of
  # .count_or_na() on the OR / RR routes and of es_from_2x2() on a table: an infinite count
  # gave logirr = Inf beside a finite SE, rd = -Inf and nnt = 0 (audit 2026-11-15, jC-03).
  n_cases_exp <- .count_or_na(n_cases_exp)
  n_cases_nexp <- .count_or_na(n_cases_nexp)
  baseline_rate <- .positive_or_na(baseline_rate)

  # IRR (log scale)
  #
  # Zero events in either arm: +0.5 to BOTH counts, the metafor::escalc(measure =
  # "IRR") default (add = 1/2, to = "only0") and the rate analogue of the +0.5 the
  # 2x2 route applies to an empty cell. Without it the ratio is 0 or Inf, logirr is
  # -Inf / Inf, the standard error is Inf, and .extract_es() then ships the row as an
  # estimate of 0 with an infinite variance. Verified against metafor 5.0.1 for 0 vs 14
  # events over equal person-time: metaConvert -Inf / Inf, metafor -3.36730 / 1.43839.
  # The rate difference and the NNT below use the SAME corrected counts. Their Poisson
  # variance is finite at a zero count, but a zero arm contributes exactly 0 to it --
  # the argument that moved the 2x2 risk difference onto the corrected cells applies
  # here unchanged. On the raw counts the single-zero SE was 3.4% small and a
  # double-zero table returned NA where metafor::escalc(measure = "IRD") keeps it.
  zero_cell <- !is.na(n_cases_exp) & !is.na(n_cases_nexp) &
               (n_cases_exp == 0 | n_cases_nexp == 0)
  cases_exp_irr <- ifelse(zero_cell, n_cases_exp + 0.5, n_cases_exp)
  cases_nexp_irr <- ifelse(zero_cell, n_cases_nexp + 0.5, n_cases_nexp)
  logirr_raw <- log((cases_exp_irr / time_exp) / (cases_nexp_irr / time_nexp))
  logirr_se <- sqrt(1 / cases_exp_irr + 1 / cases_nexp_irr)
  logirr_se[is.na(time_exp) | is.na(time_nexp)] <- NA_real_   # no rate without a person-time

  es <- data.frame(
    logirr = ifelse(reverse_irr, -logirr_raw, logirr_raw),
    logirr_se = logirr_se
  )

  es$logirr_ci_lo <- es$logirr - es$logirr_se * qnorm(.975)
  es$logirr_ci_up <- es$logirr + es$logirr_se * qnorm(.975)

  # Person-time NNT (Mayne et al. 2006)
  provided_baseline <- !is.na(baseline_rate)
  baseline_rate <- ifelse(is.na(baseline_rate), n_cases_nexp / time_nexp, baseline_rate)

  irr <- exp(logirr_raw)

  # Sample-derived baseline: the rate difference c/t2 - a/t1 on the corrected counts,
  # i.e. metafor's IRD (add = 1/2, to = "only0") with the sign convention of the
  # package's rd (control minus exposed). External baseline: the delta-method form on
  # the (corrected, hence finite) ratio.
  ird <- ifelse(provided_baseline,
                baseline_rate * (1 - irr),
                cases_nexp_irr / time_nexp - cases_exp_irr / time_exp)

  # delta method if baseline_rate given, poisson variance otherwise
  ird_se <- ifelse(
    provided_baseline,
    baseline_rate * irr * logirr_se,
    sqrt(cases_exp_irr / time_exp^2 + cases_nexp_irr / time_nexp^2)
  )

  # A derived rate-difference SE of exactly 0 is a zero sampling variance -- an
  # infinite inverse-variance weight, or an rma() abort. It is the person-time mirror
  # of the guard in es_from_2x2(), es_from_or_se() and es_from_rr_se(): here it arises
  # at baseline_rate = 0, where ird_se = baseline_rate * irr * logirr_se collapses,
  # and .baseline_risk_or_na() deliberately keeps 0 legal. Given the delta method's own
  # assumption that the rate is a known constant, ird = 0 IS the correct conditional
  # point estimate there; what is wrong is shipping it as a poolable row, so the row
  # declines both. Keyed on the SE and never on ird itself: a genuinely null rate
  # difference has ird = 0 with a perfectly good standard error and must survive.
  # See R/internal_guards.R.
  degenerate_rd <- !is.na(ird_se) & ird_se <= 0
  ird_se <- .positive_or_na(ird_se)
  ird <- ifelse(degenerate_rd, NA_real_, ird)

  es$rd <- ifelse(reverse_irr, -ird, ird)
  es$rd_se <- ird_se
  es$rd_ci_lo <- es$rd - qnorm(.975) * ird_se
  es$rd_ci_up <- es$rd + qnorm(.975) * ird_se

  es$nnt <- ifelse(ird == 0, NA, 1 / ird)
  es$nnt <- ifelse(reverse_irr, -es$nnt, es$nnt)
  es$nnt_se <- ifelse(ird == 0, NA, ird_se / ird^2)
  ird_ci_lo <- ird - qnorm(.975) * ird_se
  ird_ci_up <- ird + qnorm(.975) * ird_se
  crosses_zero <- (ird_ci_lo < 0 & ird_ci_up > 0) | ird == 0
  es$nnt_ci_lo <- ifelse(crosses_zero, NA,
                          ifelse(reverse_irr, -1 / ird_ci_lo, 1 / ird_ci_up))
  es$nnt_ci_up <- ifelse(crosses_zero, NA,
                          ifelse(reverse_irr, -1 / ird_ci_up, 1 / ird_ci_lo))

  es$info_used <- "cases_time"
  return(es)
}
