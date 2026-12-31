################# DIFFERENCE BETWEEN TWO GROUPS IN SLOPE ##############
# The group by time coefficient of a mixed model (or growth model) in which time is a number: the
# difference between the two groups in points per unit of time. Four routes, by the dispersion the
# study prints (SE, CI, t, p-value).
#
#   MD = slope x duration                 SE(MD) = SE(slope) x duration
#   d  = MD / SD                          SE(d)  = SE(slope) x duration / SD
#
# SD: the baseline SD, pooled within the two groups (Feingold 2009). The variance of d is that of
# Feingold (2015, equation 11), which reads the SD as known, so no term in d^2 is added and smd_var
# is not read, and the interval is that of the same article, with the quantile of the normal
# distribution (equations 4, 5, 7 and 8). The SE of the slope is read from an interval, or a p-value,
# with the same quantile (the maintainer, 2026-12-31: the formula of the reference, as published).
#
# The slope is never read as a difference of the changes, and its test never gives a d alone:
# without the duration there is no effect, without the baseline SDs only the mean difference.

#' The four routes of a difference in slope, as their rows' info_used
#' @noRd
.slope_routes <- function() c("slope_md_se", "slope_md_ci", "slope_md_t", "slope_md_pval")

#' The SD of the baseline scores of one group, as the row gives it: its SD, else the SE or the CI of
#' the baseline mean
#' @noRd
.baseline_sd <- function(x, arm) {
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, nrow(x))
  .time_point_sd(num(paste0("mean_pre_sd_", arm)), num(paste0("mean_pre_se_", arm)), num(paste0("mean_pre_ci_lo_", arm)),
                 num(paste0("mean_pre_ci_up_", arm)), .size_or_na(num(paste0("n_", arm))), .ci_p_of(x))$value
}

#' Worker of the four routes of a difference in slope
#'
#' @param se the standard error of the slope, per row
#' @noRd
.slope_worker <- function(slope_md, se, slope_duration, sd_exp, sd_nexp, n_exp, n_nexp,
                          smd_to_cor, reverse, info) {
  n_row <- length(slope_md)
  full <- function(v) suppressWarnings(as.numeric(if (is.null(v)) rep(NA_real_, n_row) else v))
  reverse <- .read_flag_argument(if (is.null(reverse)) rep(FALSE, n_row) else reverse, "reverse_slope_md",
                                 paste0("es_from_", info))
  slope <- full(slope_md)
  slope[!is.finite(slope)] <- NA_real_
  se <- .positive_or_na(full(se))
  se[!is.finite(se)] <- NA_real_
  dur <- .positive_or_na(full(slope_duration))
  dur[!is.finite(dur)] <- NA_real_
  ne <- full(n_exp); nn <- full(n_nexp)

  # the effect at the end of the period, with its standard error or not at all
  md <- slope * dur
  md_se <- se * dur
  md[is.na(md_se)] <- NA_real_
  md_se[is.na(md)] <- NA_real_
  sd_pre <- .crude_sd_pooled(ne, nn, full(sd_exp), full(sd_nexp))
  d <- md / sd_pre

  z975 <- stats::qnorm(.975)
  es <- .es_from_d(d = d, d_se = md_se / sd_pre, n_exp = ne, n_nexp = nn, smd_to_cor = smd_to_cor,
                   reverse = reverse)
  # the normal quantile of the reference on the d, and on the g, its multiple
  for (k in c("d", "g")) {
    es[[paste0(k, "_ci_lo")]] <- es[[k]] - z975 * es[[paste0(k, "_se")]]
    es[[paste0(k, "_ci_up")]] <- es[[k]] + z975 * es[[paste0(k, "_se")]]
    es <- .ci_crit_set(es, k, ifelse(is.na(es[[k]]), NA_real_, z975))
  }
  es$md <- ifelse(reverse, -md, md)
  es$md_se <- md_se
  es$md_ci_lo <- es$md - z975 * md_se
  es$md_ci_up <- es$md + z975 * md_se
  es <- .ci_crit_set(es, "md", ifelse(is.na(md), NA_real_, z975))
  es$info_used <- info
  es
}

#' Convert a difference between two groups in slope and its standard error
#'
#' @param slope_md Difference between the slopes of the two groups, exposed minus non-exposed, in
#'   points per unit of time: the group by time coefficient of a mixed model in which time is a
#'   number
#' @param slope_md_se Standard error of the difference in slope
#' @param slope_duration Length of the period, in the unit of time of the slope: 36 for a slope per
#'   month over 36 months, 3 for a slope per visit over four visits
#' @param mean_pre_sd_exp Standard deviation of the exposed group at baseline
#' @param mean_pre_sd_nexp Standard deviation of the non-exposed group at baseline
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param reverse_slope_md If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' Trials with several visits often report one number per outcome, the group by time coefficient of
#' a mixed model or of a growth model in which time is a number. It is a difference between the two
#' groups per week, per month or per visit. The function returns the difference reached at the end
#' of the period, as a mean difference (MD), a Cohen's d (D) and a Hedges' g (G). The odds ratio (OR)
#' and the correlations (R, Z) are converted from the Cohen's d as in [es_from_cohen_d()].
#'
#' ## Mean difference
#'
#' The slope and its standard error are multiplied by the length of the period:
#' \deqn{MD = slope\_md \times slope\_duration}
#' \deqn{SE_{MD} = slope\_md\_se \times slope\_duration}
#'
#' `slope_duration` is written in the unit of time of the slope. A slope per month over three years
#' has a duration of 36. A slope per visit over four visits has a duration of 3, since three
#' intervals separate the first visit from the last.
#'
#' ## Cohen's d
#'
#' The mean difference is divided by the standard deviation at baseline, pooled over the two groups
#' (Feingold, 2009):
#' \deqn{SD = \sqrt{\frac{(n\_exp - 1) \times mean\_pre\_sd\_exp^2 + (n\_nexp - 1) \times mean\_pre\_sd\_nexp^2}{n\_exp + n\_nexp - 2}}}
#' \deqn{d = \frac{slope\_md \times slope\_duration}{SD}}
#' \deqn{SE_d = \frac{slope\_md\_se \times slope\_duration}{SD}}
#' \deqn{95\% \, CI = d \pm 1.96 \times SE_d}
#'
#' The standard error and the interval are those of Feingold (2015). They read the standard
#' deviation as known, so the interval is a little too narrow for a large effect in a small trial.
#' `smd_var` does not change them.
#'
#' When the study reports only the standard deviation of the whole sample at baseline, it can be
#' entered for both groups.
#'
#' ## Hedges' g
#'
#' Cohen's d and its standard error are multiplied by the usual small-sample correction, with
#' `n_exp + n_nexp - 2` degrees of freedom (see [es_from_hedges_g()]).
#'
#' ## Missing values
#'
#' A row without `slope_duration` gives no effect size. A row without the baseline standard
#' deviations, or without the number of participants of each group, gives a mean difference only.
#' The test of the slope alone is never converted.
#'
#' The slope is linear over the whole period. The function does not read a quadratic trend, a slope
#' on a log scale (Poisson or logistic models), or the slope of each group on its own.
#'
#' @return
#' A data frame with one row per comparison. Columns `d`, `g`, `md`, `logor`, `r` and `z` contain the
#' effect sizes, and the columns ending in `_se`, `_ci_lo` and `_ci_up` their standard errors and 95%
#' confidence intervals. `info_used` contains the name of the calculation method.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab MD + D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Two groups: difference in slope'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Feingold, A. (2009). Effect sizes for growth-modeling analysis for controlled clinical trials in
#' the same metric as for classical analysis. Psychological Methods, 14(1), 43-53.
#' \doi{10.1037/a0014699}
#'
#' Feingold, A. (2015). Confidence interval estimation for standardized effect sizes in multilevel
#' and latent growth modeling. Journal of Consulting and Clinical Psychology, 83(1), 157-168.
#' \doi{10.1037/a0037721}
#'
#' @seealso [es_from_md_change_se()] for the difference of the whole changes, and
#'   [es_from_means_sd_pre_post()] for the means of the two groups at the first and last visit
#'
#' @export es_from_slope_md_se
#'
#' @md
#'
#' @examples
#' # 1.43 points per visit (SE = 0.22) over four visits, SDs of 3.5 and 4.8 at baseline
#' es_from_slope_md_se(
#'   slope_md = 1.43, slope_md_se = 0.22, slope_duration = 3,
#'   mean_pre_sd_exp = 3.5, mean_pre_sd_nexp = 4.8,
#'   n_exp = 25, n_nexp = 25
#' )
es_from_slope_md_se <- function(slope_md, slope_md_se, slope_duration,
                                mean_pre_sd_exp, mean_pre_sd_nexp, n_exp, n_nexp,
                                smd_to_cor = "viechtbauer", reverse_slope_md) {
  if (.numeric_inputs(c("slope_md", "slope_md_se", "slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp",
                        "n_exp", "n_nexp"), environment(), "es_from_slope_md_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  .recycle_present_args(c("slope_md", "slope_md_se", "slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp",
                          "n_exp", "n_nexp", "smd_to_cor", "reverse_slope_md"),
                        environment(), "es_from_slope_md_se")
  .slope_worker(
    slope_md = slope_md, se = slope_md_se,
    slope_duration = if (missing(slope_duration)) NULL else slope_duration,
    sd_exp = if (missing(mean_pre_sd_exp)) NULL else mean_pre_sd_exp,
    sd_nexp = if (missing(mean_pre_sd_nexp)) NULL else mean_pre_sd_nexp,
    n_exp = if (missing(n_exp)) NULL else n_exp, n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    smd_to_cor = smd_to_cor, reverse = if (missing(reverse_slope_md)) NULL else reverse_slope_md,
    info = "slope_md_se")
}

#' Convert a difference between two groups in slope and its confidence interval
#'
#' @param slope_md Difference between the slopes of the two groups, exposed minus non-exposed, in
#'   points per unit of time: the group by time coefficient of a mixed model in which time is a
#'   number
#' @param slope_md_ci_lo Lower bound of the confidence interval of the difference in slope
#' @param slope_md_ci_up Upper bound of the confidence interval of the difference in slope
#' @param slope_duration Length of the period, in the unit of time of the slope: 36 for a slope per
#'   month over 36 months, 3 for a slope per visit over four visits
#' @param mean_pre_sd_exp Standard deviation of the exposed group at baseline
#' @param mean_pre_sd_nexp Standard deviation of the non-exposed group at baseline
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param reverse_slope_md If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Level of the confidence interval, in percent (95 by default)
#'
#' @details
#' The width of the interval gives the standard error of the slope, with the quantile of the normal
#' distribution of its level:
#' \deqn{slope\_md\_se = \frac{slope\_md\_ci\_up - slope\_md\_ci\_lo}{2 \times qnorm(1 - (1 - ci\_level / 100) / 2)}}
#'
#' The effect sizes are then those of [es_from_slope_md_se()], whose page describes the length of the
#' period, the standard deviation that standardizes the difference and the variance.
#'
#' @inherit es_from_slope_md_se return references
#'
#' @export es_from_slope_md_ci
#'
#' @md
#'
#' @examples
#' # 0.10 point per month (95% CI -0.03 to 0.23) over 36 months
#' es_from_slope_md_ci(
#'   slope_md = 0.10, slope_md_ci_lo = -0.03, slope_md_ci_up = 0.23, slope_duration = 36,
#'   mean_pre_sd_exp = 7.7, mean_pre_sd_nexp = 5.8,
#'   n_exp = 36, n_nexp = 36
#' )
es_from_slope_md_ci <- function(slope_md, slope_md_ci_lo, slope_md_ci_up, slope_duration,
                                mean_pre_sd_exp, mean_pre_sd_nexp, n_exp, n_nexp,
                                smd_to_cor = "viechtbauer", reverse_slope_md, ci_level = 95) {
  if (.numeric_inputs(c("slope_md", "slope_md_ci_lo", "slope_md_ci_up", "slope_duration", "mean_pre_sd_exp",
                        "mean_pre_sd_nexp", "n_exp", "n_nexp"), environment(), "es_from_slope_md_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  .recycle_present_args(c("slope_md", "slope_md_ci_lo", "slope_md_ci_up", "slope_duration", "mean_pre_sd_exp",
                          "mean_pre_sd_nexp", "n_exp", "n_nexp", "smd_to_cor", "reverse_slope_md", "ci_level"),
                        environment(), "es_from_slope_md_ci")
  .slope_worker(
    slope_md = slope_md, se = .ci_width(slope_md_ci_lo, slope_md_ci_up) / (2 * stats::qnorm(.ci_p(ci_level))),
    slope_duration = if (missing(slope_duration)) NULL else slope_duration,
    sd_exp = if (missing(mean_pre_sd_exp)) NULL else mean_pre_sd_exp,
    sd_nexp = if (missing(mean_pre_sd_nexp)) NULL else mean_pre_sd_nexp,
    n_exp = if (missing(n_exp)) NULL else n_exp, n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    smd_to_cor = smd_to_cor, reverse = if (missing(reverse_slope_md)) NULL else reverse_slope_md,
    info = "slope_md_ci")
}

#' Convert a difference between two groups in slope and its t statistic
#'
#' @param slope_md Difference between the slopes of the two groups, exposed minus non-exposed, in
#'   points per unit of time: the group by time coefficient of a mixed model in which time is a
#'   number
#' @param slope_md_t t (or z) statistic of the difference in slope
#' @param slope_duration Length of the period, in the unit of time of the slope: 36 for a slope per
#'   month over 36 months, 3 for a slope per visit over four visits
#' @param mean_pre_sd_exp Standard deviation of the exposed group at baseline
#' @param mean_pre_sd_nexp Standard deviation of the non-exposed group at baseline
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param reverse_slope_md If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The statistic gives the standard error of the slope:
#' \deqn{slope\_md\_se = \left| \frac{slope\_md}{slope\_md\_t} \right|}
#'
#' The effect sizes are then those of [es_from_slope_md_se()], whose page describes the length of the
#' period, the standard deviation that standardizes the difference and the variance. Their sign is
#' that of `slope_md`. The statistic is never converted without the slope.
#'
#' @inherit es_from_slope_md_se return references
#'
#' @export es_from_slope_md_t
#'
#' @md
#'
#' @examples
#' # 2.36 points per visit (t = 6.3) over four visits
#' es_from_slope_md_t(
#'   slope_md = 2.36, slope_md_t = 6.3, slope_duration = 3,
#'   mean_pre_sd_exp = 4.2, mean_pre_sd_nexp = 5.8,
#'   n_exp = 25, n_nexp = 25
#' )
es_from_slope_md_t <- function(slope_md, slope_md_t, slope_duration,
                               mean_pre_sd_exp, mean_pre_sd_nexp, n_exp, n_nexp,
                               smd_to_cor = "viechtbauer", reverse_slope_md) {
  if (.numeric_inputs(c("slope_md", "slope_md_t", "slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp",
                        "n_exp", "n_nexp"), environment(), "es_from_slope_md_t")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  .recycle_present_args(c("slope_md", "slope_md_t", "slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp",
                          "n_exp", "n_nexp", "smd_to_cor", "reverse_slope_md"),
                        environment(), "es_from_slope_md_t")
  .slope_worker(
    slope_md = slope_md, se = abs(slope_md / slope_md_t),
    slope_duration = if (missing(slope_duration)) NULL else slope_duration,
    sd_exp = if (missing(mean_pre_sd_exp)) NULL else mean_pre_sd_exp,
    sd_nexp = if (missing(mean_pre_sd_nexp)) NULL else mean_pre_sd_nexp,
    n_exp = if (missing(n_exp)) NULL else n_exp, n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    smd_to_cor = smd_to_cor, reverse = if (missing(reverse_slope_md)) NULL else reverse_slope_md,
    info = "slope_md_t")
}

#' Convert a difference between two groups in slope and its p-value
#'
#' @param slope_md Difference between the slopes of the two groups, exposed minus non-exposed, in
#'   points per unit of time: the group by time coefficient of a mixed model in which time is a
#'   number
#' @param slope_md_pval Two-tailed p-value of the difference in slope
#' @param slope_duration Length of the period, in the unit of time of the slope: 36 for a slope per
#'   month over 36 months, 3 for a slope per visit over four visits
#' @param mean_pre_sd_exp Standard deviation of the exposed group at baseline
#' @param mean_pre_sd_nexp Standard deviation of the non-exposed group at baseline
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param reverse_slope_md If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The p-value gives the standard error of the slope, with the normal distribution:
#' \deqn{slope\_md\_se = \left| \frac{slope\_md}{qnorm(slope\_md\_pval / 2)} \right|}
#'
#' The effect sizes are then those of [es_from_slope_md_se()], whose page describes the length of the
#' period, the standard deviation that standardizes the difference and the variance.
#'
#' A p-value printed as a threshold (p < 0.001) is entered as that threshold, and gives a standard
#' error that is too large. [convert_df()] adds a flag to such a row. A p-value of 0 or of 1 gives no
#' effect size.
#'
#' @inherit es_from_slope_md_se return references
#'
#' @export es_from_slope_md_pval
#'
#' @md
#'
#' @examples
#' # 0.98 point per visit (p = .009) over four visits
#' es_from_slope_md_pval(
#'   slope_md = 0.98, slope_md_pval = .009, slope_duration = 3,
#'   mean_pre_sd_exp = 10.47, mean_pre_sd_nexp = 10.47,
#'   n_exp = 60, n_nexp = 60
#' )
es_from_slope_md_pval <- function(slope_md, slope_md_pval, slope_duration,
                                  mean_pre_sd_exp, mean_pre_sd_nexp, n_exp, n_nexp,
                                  smd_to_cor = "viechtbauer", reverse_slope_md) {
  if (.numeric_inputs(c("slope_md", "slope_md_pval", "slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp",
                        "n_exp", "n_nexp"), environment(), "es_from_slope_md_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  .recycle_present_args(c("slope_md", "slope_md_pval", "slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp",
                          "n_exp", "n_nexp", "smd_to_cor", "reverse_slope_md"),
                        environment(), "es_from_slope_md_pval")
  p <- .pval_or_na(suppressWarnings(as.numeric(slope_md_pval)))
  .slope_worker(
    slope_md = slope_md, se = abs(slope_md / stats::qnorm(p / 2, lower.tail = FALSE)),
    slope_duration = if (missing(slope_duration)) NULL else slope_duration,
    sd_exp = if (missing(mean_pre_sd_exp)) NULL else mean_pre_sd_exp,
    sd_nexp = if (missing(mean_pre_sd_nexp)) NULL else mean_pre_sd_nexp,
    n_exp = if (missing(n_exp)) NULL else n_exp, n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    smd_to_cor = smd_to_cor, reverse = if (missing(reverse_slope_md)) NULL else reverse_slope_md,
    info = "slope_md_pval")
}
