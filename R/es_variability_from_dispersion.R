#' Convert means and SDs into variability ratios
#'
#' @param mean_exp Mean of the exposed group
#' @param mean_nexp Mean of the non-exposed group
#' @param mean_sd_exp SD of the exposed group
#' @param mean_sd_nexp SD of the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param reverse_means_variability If `TRUE`, the direction of the effect sizes is
#'   reversed
#'
#' @details
#' The function computes the log variability ratio (VR) and the log coefficient of variation
#' ratio (CVR) of two groups (Senior et al., 2020, formulas 5, 6, 15 and 16). Their intervals
#' use the normal distribution.
#'
#' The log VR and its standard error are
#' \deqn{logvr = log(\frac{mean\_sd\_exp}{mean\_sd\_nexp}) + \frac{1}{2 * (n\_exp - 1)} - \frac{1}{2 * (n\_nexp - 1)}}
#' \deqn{logvr\_se = \sqrt{\frac{1}{2} * (\frac{n\_nexp}{(n\_nexp - 1)^2} + \frac{n\_exp}{(n\_exp - 1)^2})}}
#'
#' The log CVR uses the coefficients of variation of the two groups
#' \deqn{cvt = mean\_sd\_exp / mean\_exp}
#' \deqn{cvc = mean\_sd\_nexp / mean\_nexp}
#' \deqn{logcvr = log(\frac{cvt}{cvc}) + \frac{1}{2} * (\frac{1}{n\_exp - 1} - \frac{1}{n\_nexp - 1}) + \frac{1}{2} * (\frac{mean\_sd\_nexp^2}{n\_nexp * mean\_nexp^2} - \frac{mean\_sd\_exp^2}{n\_exp * mean\_exp^2})}
#' \deqn{vt\_exp = \frac{mean\_sd\_exp^2}{n\_exp * mean\_exp^2} + \frac{mean\_sd\_exp^4}{2 * n\_exp^2 * mean\_exp^4} + \frac{n\_exp}{2 * (n\_exp - 1)^2}}
#' \deqn{vt\_nexp = \frac{mean\_sd\_nexp^2}{n\_nexp * mean\_nexp^2} + \frac{mean\_sd\_nexp^4}{2 * n\_nexp^2 * mean\_nexp^4} + \frac{n\_nexp}{2 * (n\_nexp - 1)^2}}
#' \deqn{logcvr\_se = \sqrt{vt\_exp + vt\_nexp}}
#'
#' @references
#' Senior, A. M., Viechtbauer, W., & Nakagawa, S. (2020). Revisiting and expanding the meta-analysis of variation: The log coefficient of variation ratio. Research Synthesis Methods, 11(4), 553-567. https://doi.org/10.1002/jrsm.1423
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
#'  \code{natural effect size measure} \tab VR + CVR\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab No conversion performed\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Variability indices'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_variab_from_means_sd
#'
#' @md
#'
#' @examples
#' es_variab_from_means_sd(
#'   n_exp = 55, n_nexp = 55,
#'   mean_exp = 2.3, mean_sd_exp = 1.2,
#'   mean_nexp = 1.9, mean_sd_nexp = 0.9
#' )
es_variab_from_means_sd <- function(mean_exp, mean_nexp, mean_sd_exp, mean_sd_nexp,
                                    n_exp, n_nexp, reverse_means_variability) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_exp", "mean_nexp", "mean_sd_exp", "mean_sd_nexp", "n_exp",
                        "n_nexp"), environment(), "es_variab_from_means_sd")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("mean_exp", "mean_nexp", "mean_sd_exp", "mean_sd_nexp", "n_exp", "n_nexp",
                        "reverse_means_variability"),
                        environment(), "es_variab_from_means_sd")
  if (missing(reverse_means_variability)) reverse_means_variability <- rep(FALSE, length(mean_sd_exp))
  reverse_means_variability <- .read_flag_argument(reverse_means_variability, "reverse_means_variability",
                                                   "es_variab_from_means_sd")
  if (length(reverse_means_variability) == 1) reverse_means_variability = c(rep(reverse_means_variability, length(mean_sd_exp)))
  if (length(reverse_means_variability) != length(mean_sd_exp)) stop("The length of the 'reverse_means_variability' argument is incorrectly specified.")
  # log() of a non-positive SD is NaN / -Inf beside a finite SE (R/internal_guards.R)
  mean_sd_exp <- .positive_or_na(mean_sd_exp)
  mean_sd_nexp <- .positive_or_na(mean_sd_nexp)
  # Var(ln s) exists only for n >= 2. At n = 0 the term n/(n - 1)^2 vanishes, so an arm
  # with no participant added no uncertainty and the row got the smallest SE of the pool
  # (n = 1 gave Inf, n < 0 NaN); metafor's VR / CVR refuse such arms (audit 2026-11-02b
  # A-03). The route contains it whatever Tier-1 does (correct_inputs = FALSE keeps it).
  n_exp <- ifelse(is.finite(n_exp) & n_exp >= 2, n_exp, NA_real_)
  n_nexp <- ifelse(is.finite(n_nexp) & n_nexp >= 2, n_nexp, NA_real_)

  es <- data.frame(logcvr = rep(NA, length(mean_sd_exp)))
  # es$logcvr = log(mean_sd_exp/mean_exp) + 1/(2 * (n_exp - 1)) - log(mean_sd_nexp/mean_nexp) - 1/(2 * (n_nexp - 1))
  # yi <- log(sd1i/m1i) + 1/(2 * (n1i - 1)) - log(sd2i/m2i) -
  #   1/(2 * (n2i - 1))

  # The coefficient of variation needs a ratio-scale outcome with a positive mean. Two
  # negative means cancelled in CVT / CVC (means -2 and -3 gave the logcvr of 2 and 3)
  # and a zero or mixed-sign pair gave NaN beside a finite SE; metafor's CVR returns NA
  # in all three cases (audit 2026-10-07). logvr below does not use the means.
  cv_ok <- !is.na(mean_exp) & !is.na(mean_nexp) & mean_exp > 0 & mean_nexp > 0
  mean_exp_cv <- ifelse(cv_ok, mean_exp, NA_real_)
  mean_nexp_cv <- ifelse(cv_ok, mean_nexp, NA_real_)

  # lnCVRIND2 (equation 6) Nakagawa 202
  CVT = mean_sd_exp / mean_exp_cv
  CVC = mean_sd_nexp / mean_nexp_cv
  logcvr <- suppressWarnings(
    log(CVT / CVC) +
      1/2 * (1/(n_exp-1) - 1/(n_nexp-1)) +
      1/2 * (mean_sd_nexp^2 / (n_nexp * mean_nexp_cv^2) - mean_sd_exp^2 / (n_exp * mean_exp_cv^2))
  )
  es$logcvr <- ifelse(reverse_means_variability, -logcvr, logcvr)

  # s2IND2 (equation 16) Senior et al. 2020.
  # Note the 1/2 factor on the Var(ln s) term: for a normal sample
  # Var(ln s) is about trigamma((n-1)/2)/4, which is about 0.5 * n/(n-1)^2, and the
  # same quantity in logvr_se below is written 1/2 * n/(n-1)^2. Without the 1/2 the
  # lnCVR variance is about twice too large, making the SE about 40% too wide and the
  # inverse-variance weights about 2x off.
  es$logcvr_se <- sqrt(
    mean_sd_exp^2 / (n_exp * mean_exp_cv^2) +
    mean_sd_exp^4 / (2 * n_exp^2 * mean_exp_cv^4) +
    0.5 * n_exp / ((n_exp - 1)^2) +
    mean_sd_nexp^2 / (n_nexp * mean_nexp_cv^2) +
    mean_sd_nexp^4 / (2 * n_nexp^2 * mean_nexp_cv^4) +
    0.5 * n_nexp / ((n_nexp - 1)^2))

  es$logcvr_ci_lo <- es$logcvr - qnorm(.975) * es$logcvr_se
  es$logcvr_ci_up <- es$logcvr + qnorm(.975) * es$logcvr_se

  logvr <- suppressWarnings(
    log(mean_sd_exp / mean_sd_nexp) + 1 / (2 * (n_exp - 1)) - 1 / (2 * (n_nexp - 1))
  )
  es$logvr <- ifelse(reverse_means_variability, -logvr, logvr)
  es$logvr_se <- sqrt(1/2 * (n_nexp/((n_nexp - 1)^2) + n_exp/((n_exp - 1)^2)))
  # es$logvr_se <- sqrt(1 / (2 * (n_exp - 1)) + 1 / (2 * (n_nexp - 1)))
  es$logvr_ci_lo <- es$logvr - qnorm(.975) * es$logvr_se
  es$logvr_ci_up <- es$logvr + qnorm(.975) * es$logvr_se

  es$info_used <- "variability_means_sd"

  return(es)
}

#' Convert means and standard errors into variability ratios
#'
#' @param mean_exp Mean of the exposed group
#' @param mean_nexp Mean of the non-exposed group
#' @param mean_se_exp Standard error of the mean of the exposed group
#' @param mean_se_nexp Standard error of the mean of the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param reverse_means_variability If `TRUE`, the direction of the effect sizes is
#'   reversed
#'
#' @details
#' The function converts the standard error of each mean into an SD, then computes the
#' effect sizes as [es_variab_from_means_sd()] (Senior et al., 2020)
#' \deqn{SD = SE \times \sqrt{n}}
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
#'  \code{natural effect size measure} \tab VR + CVR\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab No conversion performed\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Variability indices'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Senior, A. M., Viechtbauer, W., & Nakagawa, S. (2020). Revisiting and expanding the meta-analysis of variation: The log coefficient of variation ratio. Research Synthesis Methods, 11(4), 553-567. https://doi.org/10.1002/jrsm.1423
#'
#' @export es_variab_from_means_se
#'
#' @md
#'
#' @examples
#' es_variab_from_means_se(
#'   mean_exp = 42, mean_se_exp = 11,
#'   mean_nexp = 42, mean_se_nexp = 15,
#'   n_exp = 43, n_nexp = 34
#' )
es_variab_from_means_se <- function(mean_exp, mean_nexp, mean_se_exp, mean_se_nexp,
                                    n_exp, n_nexp, reverse_means_variability) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_exp", "mean_nexp", "mean_se_exp", "mean_se_nexp", "n_exp",
                        "n_nexp"), environment(), "es_variab_from_means_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("mean_exp", "mean_nexp", "mean_se_exp", "mean_se_nexp", "n_exp", "n_nexp",
                        "reverse_means_variability"),
                        environment(), "es_variab_from_means_se")
  if (missing(reverse_means_variability)) reverse_means_variability <- rep(FALSE, length(mean_se_exp))
  reverse_means_variability <- .read_flag_argument(reverse_means_variability, "reverse_means_variability",
                                                   "es_variab_from_means_se")
  # n >= 2 per arm, as in es_variab_from_means_sd() (and no sqrt() of a negative n)
  n_exp <- ifelse(is.finite(n_exp) & n_exp >= 2, n_exp, NA_real_)
  n_nexp <- ifelse(is.finite(n_nexp) & n_nexp >= 2, n_nexp, NA_real_)

  sd_exp <- .positive_or_na(mean_se_exp) * sqrt(n_exp)
  sd_nexp <- .positive_or_na(mean_se_nexp) * sqrt(n_nexp)

  es <- es_variab_from_means_sd(
    mean_exp = mean_exp, mean_nexp = mean_nexp,
    mean_sd_exp = sd_exp, mean_sd_nexp = sd_nexp,
    n_exp = n_exp, n_nexp = n_nexp, reverse_means_variability = reverse_means_variability
  )
  es$info_used <- "variability_means_se"

  return(es)
}

#' Convert means and 95% CIs into variability ratios
#'
#' @param mean_exp Mean of the exposed group
#' @param mean_nexp Mean of the non-exposed group
#' @param mean_ci_lo_exp Lower bound of the 95% CI of the mean of the exposed group
#' @param mean_ci_up_exp Upper bound of the 95% CI of the mean of the exposed group
#' @param mean_ci_lo_nexp Lower bound of the 95% CI of the mean of the non-exposed group
#' @param mean_ci_up_nexp Upper bound of the 95% CI of the mean of the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param reverse_means_variability If `TRUE`, the direction of the effect sizes is
#'   reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of each mean into a standard error, then computes the
#' effect sizes as [es_variab_from_means_se()] (Senior et al., 2020)
#' \deqn{SE = \frac{ci\_up - ci\_lo}{2 \times qt(0.975, n - 1)}}
#'
#' @references
#' Senior, A. M., Viechtbauer, W., & Nakagawa, S. (2020). Revisiting and expanding the meta-analysis of variation: The log coefficient of variation ratio. Research Synthesis Methods, 11(4), 553-567. https://doi.org/10.1002/jrsm.1423
#'
#' @export es_variab_from_means_ci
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
#'  \code{natural effect size measure} \tab VR + CVR\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab No conversion performed\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Variability indices'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' es_variab_from_means_ci(
#'   mean_exp = 42, mean_ci_lo_exp = 32, mean_ci_up_exp = 52,
#'   mean_nexp = 42, mean_ci_lo_nexp = 37, mean_ci_up_nexp = 47,
#'   n_exp = 43, n_nexp = 34
#' )
es_variab_from_means_ci <- function(mean_exp, mean_nexp,
                                    mean_ci_lo_exp, mean_ci_up_exp,
                                    mean_ci_lo_nexp, mean_ci_up_nexp,
                                    n_exp, n_nexp, reverse_means_variability,
                                    ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_exp", "mean_nexp", "mean_ci_lo_exp", "mean_ci_up_exp", "mean_ci_lo_nexp",
                        "mean_ci_up_nexp", "n_exp", "n_nexp"), environment(), "es_variab_from_means_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("mean_exp", "mean_nexp", "mean_ci_lo_exp", "mean_ci_up_exp", "mean_ci_lo_nexp",
                        "mean_ci_up_nexp", "n_exp", "n_nexp", "reverse_means_variability",
                        "ci_level"),
                        environment(), "es_variab_from_means_ci")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  if (missing(reverse_means_variability)) reverse_means_variability <- rep(FALSE, length(mean_ci_up_exp))
  reverse_means_variability <- .read_flag_argument(reverse_means_variability, "reverse_means_variability",
                                                   "es_variab_from_means_ci")
  # n >= 2 per arm, as in es_variab_from_means_sd() (and no qt() at df <= 0)
  n_exp <- ifelse(is.finite(n_exp) & n_exp >= 2, n_exp, NA_real_)
  n_nexp <- ifelse(is.finite(n_nexp) & n_nexp >= 2, n_nexp, NA_real_)

  # .ci_width(): a transposed interval is the same interval
  se_exp <- .ci_width(mean_ci_lo_exp, mean_ci_up_exp) / (2 * qt(p_ci, n_exp - 1))
  se_nexp <- .ci_width(mean_ci_lo_nexp, mean_ci_up_nexp) / (2 * qt(p_ci, n_nexp - 1))

  es <- es_variab_from_means_se(
    mean_exp = mean_exp, mean_nexp = mean_nexp,
    mean_se_exp = se_exp, mean_se_nexp = se_nexp,
    n_exp = n_exp, n_nexp = n_nexp, reverse_means_variability = reverse_means_variability
  )
  es$info_used <- "variability_means_ci"

  return(es)
}
