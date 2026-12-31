#' Convert the means and error bars read from a plot
#'
#' @param plot_mean_exp,plot_mean_nexp Means of the exposed and non-exposed groups, read
#'   from a plot
#' @param plot_mean_sd_lo_exp,plot_mean_sd_lo_nexp,plot_mean_sd_up_exp,plot_mean_sd_up_nexp
#'   Lower and upper ends of the error bars of one SD around the means of the exposed and
#'   non-exposed groups
#' @param plot_mean_se_lo_exp,plot_mean_se_lo_nexp,plot_mean_se_up_exp,plot_mean_se_up_nexp
#'   Lower and upper ends of the error bars of one SE around the means of the two groups
#' @param plot_mean_ci_lo_exp,plot_mean_ci_lo_nexp,plot_mean_ci_up_exp,plot_mean_ci_up_nexp
#'   Lower and upper ends of the error bars of the 95% confidence intervals of the means of
#'   the two groups
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param reverse_plot_means If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants. With one group size, it gives the size of
#'   the other group when at least two participants are left
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function reads a standard deviation from the error bars of each group, then
#' estimates a mean difference (MD), a Cohen's d (D) and a Hedges' g (G). The odds ratio
#' (OR) and the correlations (R, Z) are converted from the Cohen's d.
#'
#' Each group uses its SD bars when the plot shows them, else its SE bars, else its CI bars.
#' A plot with SD bars for one group and SE or CI bars for the other can therefore be used.
#'
#' The SD of a group is the mean of the distances from its mean to the two ends of its SD
#' bar, as in
#' \deqn{mean\_sd\_exp = \frac{(plot\_mean\_exp - plot\_mean\_sd\_lo\_exp) + (plot\_mean\_sd\_up\_exp - plot\_mean\_exp)}{2}}
#' or the distance to the only end when one end is given. The SE bars and the other group
#' are handled in the same way.
#'
#' When only one end of a bar is shown, leave the other end blank
#'
#' The flags of [summary.metaConvert()] point out an end entered equal to the plotted mean.
#' A mean printed with fewer decimals than its bars can bring this note on a correct bar.
#'
#' The SDs then go through the calculations of [es_from_means_sd()], the SEs through those
#' of [es_from_means_se()] and the CIs through those of [es_from_means_ci()]
#'
#' @export es_from_plot_means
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
#'  \code{natural effect size measure} \tab MD + D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'From a plot: Raw means'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' es_from_plot_means(
#'   n_exp = 35, n_nexp = 35,
#'   plot_mean_exp = 89, plot_mean_nexp = 104,
#'   plot_mean_sd_lo_exp = 69, plot_mean_sd_lo_nexp = 83,
#'   plot_mean_sd_up_exp = 109, plot_mean_sd_up_nexp = 125
#' )
es_from_plot_means <- function(n_exp, n_nexp,
                               plot_mean_exp, plot_mean_nexp,
                               plot_mean_sd_lo_exp, plot_mean_sd_lo_nexp,
                               plot_mean_sd_up_exp, plot_mean_sd_up_nexp,
                               plot_mean_se_lo_exp, plot_mean_se_lo_nexp,
                               plot_mean_se_up_exp, plot_mean_se_up_nexp,
                               plot_mean_ci_lo_exp, plot_mean_ci_lo_nexp,
                               plot_mean_ci_up_exp, plot_mean_ci_up_nexp,
                               smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_plot_means,
                               n_sample,
                               ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("n_exp", "n_nexp", "plot_mean_exp", "plot_mean_nexp", "plot_mean_sd_lo_exp",
                        "plot_mean_sd_lo_nexp", "plot_mean_sd_up_exp", "plot_mean_sd_up_nexp", "plot_mean_se_lo_exp",
                        "plot_mean_se_lo_nexp", "plot_mean_se_up_exp", "plot_mean_se_up_nexp", "plot_mean_ci_lo_exp",
                        "plot_mean_ci_lo_nexp", "plot_mean_ci_up_exp", "plot_mean_ci_up_nexp",
                        "n_sample"), environment(), "es_from_plot_means")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # an omitted group size is missing, so that n_sample with the other one completes it (fC-02)
  if (missing(n_exp)) n_exp <- NA_real_
  if (missing(n_nexp)) n_nexp <- NA_real_
  # Every supplied per-row argument, the reverse flag included, is recycled before the
  # missing bars are filled from length(n_exp): a reverse_plot_means vector beside scalar
  # means was refused (audit 2026-11-02b MAIN-02).
  .recycle_present_args(c("n_exp", "n_nexp", "plot_mean_exp", "plot_mean_nexp",
                          "plot_mean_sd_lo_exp", "plot_mean_sd_lo_nexp",
                          "plot_mean_sd_up_exp", "plot_mean_sd_up_nexp",
                          "plot_mean_se_lo_exp", "plot_mean_se_lo_nexp",
                          "plot_mean_se_up_exp", "plot_mean_se_up_nexp",
                          "plot_mean_ci_lo_exp", "plot_mean_ci_lo_nexp",
                          "plot_mean_ci_up_exp", "plot_mean_ci_up_nexp",
                          "smd_to_cor", "smd_var", "reverse_plot_means", "n_sample",
                          "ci_level"),
                        environment(), "es_from_plot_means")
  # n_sample with one group size gives the other (.fill_one_arm(), gF-01)
  if (!missing(n_sample)) {
    .one <- .fill_one_arm(n_exp, n_nexp, n_sample)
    n_exp <- .one$n_exp; n_nexp <- .one$n_nexp
  }
  if (missing(plot_mean_sd_lo_exp)) plot_mean_sd_lo_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_sd_lo_nexp)) plot_mean_sd_lo_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_sd_up_exp)) plot_mean_sd_up_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_sd_up_nexp)) plot_mean_sd_up_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_se_lo_exp)) plot_mean_se_lo_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_se_lo_nexp)) plot_mean_se_lo_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_se_up_exp)) plot_mean_se_up_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_se_up_nexp)) plot_mean_se_up_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_ci_lo_exp)) plot_mean_ci_lo_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_ci_lo_nexp)) plot_mean_ci_lo_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_ci_up_exp)) plot_mean_ci_up_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_mean_ci_up_nexp)) plot_mean_ci_up_nexp <- rep(NA_real_, length(n_exp))

  if (missing(reverse_plot_means)) reverse_plot_means <- rep(FALSE, length(n_exp))
  reverse_plot_means <- .read_flag_argument(reverse_plot_means, "reverse_plot_means", "es_from_plot_means")
  # per-row arguments are recycled to the row count (see .recycle_rows())
  .a <- .recycle_rows(list(
    n_exp = n_exp, n_nexp = n_nexp, plot_mean_exp = plot_mean_exp, plot_mean_nexp = plot_mean_nexp,
    plot_mean_sd_lo_exp = plot_mean_sd_lo_exp, plot_mean_sd_lo_nexp = plot_mean_sd_lo_nexp,
    plot_mean_sd_up_exp = plot_mean_sd_up_exp, plot_mean_sd_up_nexp = plot_mean_sd_up_nexp,
    plot_mean_se_lo_exp = plot_mean_se_lo_exp, plot_mean_se_lo_nexp = plot_mean_se_lo_nexp,
    plot_mean_se_up_exp = plot_mean_se_up_exp, plot_mean_se_up_nexp = plot_mean_se_up_nexp,
    plot_mean_ci_lo_exp = plot_mean_ci_lo_exp, plot_mean_ci_lo_nexp = plot_mean_ci_lo_nexp,
    plot_mean_ci_up_exp = plot_mean_ci_up_exp, plot_mean_ci_up_nexp = plot_mean_ci_up_nexp,
    reverse_plot_means = reverse_plot_means, ci_level = ci_level),
    .n_rows(n_exp, n_nexp, plot_mean_exp, plot_mean_nexp,
            plot_mean_sd_lo_exp, plot_mean_sd_lo_nexp, plot_mean_sd_up_exp, plot_mean_sd_up_nexp,
            plot_mean_se_lo_exp, plot_mean_se_lo_nexp, plot_mean_se_up_exp, plot_mean_se_up_nexp,
            plot_mean_ci_lo_exp, plot_mean_ci_lo_nexp, plot_mean_ci_up_exp, plot_mean_ci_up_nexp),
    "es_from_plot_means")
  list2env(.a, environment())
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)

  ## SD and SE ------ the mean of the half-widths each bar shows (.bar_half_width(), the one reading
  ## of a plotted bar, shared with pool_arms() and the input checks)
  mean_sd_exp <- .bar_half_width(plot_mean_exp, plot_mean_sd_lo_exp, plot_mean_sd_up_exp)
  mean_sd_nexp <- .bar_half_width(plot_mean_nexp, plot_mean_sd_lo_nexp, plot_mean_sd_up_nexp)
  mean_se_exp <- .bar_half_width(plot_mean_exp, plot_mean_se_lo_exp, plot_mean_se_up_exp)
  mean_se_nexp <- .bar_half_width(plot_mean_nexp, plot_mean_se_lo_nexp, plot_mean_se_up_nexp)

  ## CI ------ the SE each interval implies, on the df es_from_means_ci() uses
  mean_se_ci_exp  <- .ci_width(plot_mean_ci_lo_exp, plot_mean_ci_up_exp) / (2 * qt(p_ci, n_exp - 1))
  mean_se_ci_nexp <- .ci_width(plot_mean_ci_lo_nexp, plot_mean_ci_up_nexp) / (2 * qt(p_ci, n_nexp - 1))

  # Each arm resolves its own SD -- an SD bar, else an SE bar (SE * sqrt(n)), else a
  # CI bar -- so a figure drawing SD whiskers on one arm and SE whiskers on the other
  # is usable. The SD -> SE -> CI fallback used to be resolved per ROW through three
  # complete route calls, so mixed bar types returned NA although both arms carried a
  # dispersion (AUDIT-2026-09-07 minor). Same-type rows are unchanged to the bit:
  # es_from_means_se() and es_from_means_ci() reduce to es_from_means_sd() by exactly
  # these two conversions.
  sd_bar_exp  <- .positive_or_na(mean_sd_exp)
  sd_bar_nexp <- .positive_or_na(mean_sd_nexp)
  sd_exp <- ifelse(!is.na(sd_bar_exp), sd_bar_exp,
              ifelse(!is.na(mean_se_exp), .positive_or_na(mean_se_exp) * sqrt(n_exp),
                     .positive_or_na(mean_se_ci_exp) * sqrt(n_exp)))
  sd_nexp <- ifelse(!is.na(sd_bar_nexp), sd_bar_nexp,
              ifelse(!is.na(mean_se_nexp), .positive_or_na(mean_se_nexp) * sqrt(n_nexp),
                     .positive_or_na(mean_se_ci_nexp) * sqrt(n_nexp)))

  es <- es_from_means_sd(
    n_exp = n_exp, n_nexp = n_nexp,
    mean_exp = plot_mean_exp, mean_sd_exp = sd_exp,
    mean_nexp = plot_mean_nexp, mean_sd_nexp = sd_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_means = reverse_plot_means
  )
  # Two arms read from SE bars give the mean difference and its SE without any group size,
  # as es_from_means_se() does (broad audit of 59f8bb0, hE-03, .md_from_reported_se())
  se_only_exp <- ifelse(is.na(sd_bar_exp), .positive_or_na(mean_se_exp), NA_real_)
  se_only_nexp <- ifelse(is.na(sd_bar_nexp), .positive_or_na(mean_se_nexp), NA_real_)
  es <- .md_from_reported_se(
    es, ifelse(reverse_plot_means, plot_mean_nexp - plot_mean_exp, plot_mean_exp - plot_mean_nexp),
    sqrt(se_only_exp^2 + se_only_nexp^2), use = is.na(n_exp) | is.na(n_nexp))

  es$info_used <- "means_plot"

  return(es)
}

#' Convert the adjusted means and error bars read from a plot
#'
#' @param plot_ancova_mean_exp,plot_ancova_mean_nexp Adjusted means of the exposed and
#'   non-exposed groups, read from a plot
#' @param plot_ancova_mean_sd_lo_exp,plot_ancova_mean_sd_lo_nexp,plot_ancova_mean_sd_up_exp,plot_ancova_mean_sd_up_nexp
#'   Lower and upper ends of the error bars of one SD around the adjusted means of the
#'   exposed and non-exposed groups
#' @param plot_ancova_mean_se_lo_exp,plot_ancova_mean_se_lo_nexp,plot_ancova_mean_se_up_exp,plot_ancova_mean_se_up_nexp
#'   Lower and upper ends of the error bars of one SE around the adjusted means of the two
#'   groups
#' @param plot_ancova_mean_ci_lo_exp,plot_ancova_mean_ci_lo_nexp,plot_ancova_mean_ci_up_exp,plot_ancova_mean_ci_up_nexp
#'   Lower and upper ends of the error bars of the 95% confidence intervals of the adjusted
#'   means of the two groups
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups (the multiple correlation when the model has several covariates). A correlation
#'   in the whole sample, or the square root of the R-squared of the model, biases the effect
#'   size and its standard error without changing the p-value, so no check can detect it
#' @param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param reverse_plot_ancova_means If `TRUE`, the direction of the effect sizes is
#'   reversed
#' @param n_sample Total number of participants. With one group size, it gives the size of
#'   the other group when at least two participants are left
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function reads a standard deviation from the error bars of each group, then
#' estimates a mean difference (MD), a Cohen's d (D) and a Hedges' g (G) adjusted for the
#' covariates. The odds ratio (OR) and the correlations (R, Z) are converted from the
#' Cohen's d.
#'
#' Each group uses its SD bars when the plot shows them, else its SE bars, else its CI bars.
#' A plot with SD bars for one group and SE or CI bars for the other can therefore be used.
#'
#' The SD of a group is the mean of the distances from its mean to the two ends of its SD
#' bar, as in
#' \deqn{ancova\_mean\_sd\_exp = \frac{(plot\_ancova\_mean\_exp - plot\_ancova\_mean\_sd\_lo\_exp) + (plot\_ancova\_mean\_sd\_up\_exp - plot\_ancova\_mean\_exp)}{2}}
#' or the distance to the only end when one end is given. The SE bars and the other group
#' are handled in the same way.
#'
#' When only one end of a bar is shown, leave the other end blank
#'
#' The flags of [summary.metaConvert()] point out an end entered equal to the plotted mean.
#' A mean printed with fewer decimals than its bars can bring this note on a correct bar.
#'
#' The SDs then go through the calculations of [es_from_ancova_means_sd()], the SEs through
#' those of [es_from_ancova_means_se()] and the CIs through those of
#' [es_from_ancova_means_ci()]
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
#'  \code{natural effect size measure} \tab MD + D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Adjusted: From plot: adjusted means'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_plot_ancova_means
#'
#' @md
#'
#' @examples
#' es_from_plot_ancova_means(
#'   n_exp = 35, n_nexp = 35,
#'   cov_outcome_r = 0.2, n_cov_ancova = 4,
#'   plot_ancova_mean_exp = 89, plot_ancova_mean_nexp = 104,
#'   plot_ancova_mean_sd_lo_exp = 69, plot_ancova_mean_sd_lo_nexp = 83,
#'   plot_ancova_mean_sd_up_exp = 109, plot_ancova_mean_sd_up_nexp = 125
#' )
es_from_plot_ancova_means <- function(n_exp, n_nexp,
                                      plot_ancova_mean_exp, plot_ancova_mean_nexp,
                                      plot_ancova_mean_sd_lo_exp, plot_ancova_mean_sd_lo_nexp,
                                      plot_ancova_mean_sd_up_exp, plot_ancova_mean_sd_up_nexp,
                                      plot_ancova_mean_se_lo_exp, plot_ancova_mean_se_lo_nexp,
                                      plot_ancova_mean_se_up_exp, plot_ancova_mean_se_up_nexp,
                                      plot_ancova_mean_ci_lo_exp, plot_ancova_mean_ci_lo_nexp,
                                      plot_ancova_mean_ci_up_exp, plot_ancova_mean_ci_up_nexp,
                                      cov_outcome_r, n_cov_ancova,
                                      smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_plot_ancova_means,
                                      n_sample,
                                      ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("n_exp", "n_nexp", "plot_ancova_mean_exp", "plot_ancova_mean_nexp",
                        "plot_ancova_mean_sd_lo_exp", "plot_ancova_mean_sd_lo_nexp", "plot_ancova_mean_sd_up_exp",
                        "plot_ancova_mean_sd_up_nexp", "plot_ancova_mean_se_lo_exp", "plot_ancova_mean_se_lo_nexp",
                        "plot_ancova_mean_se_up_exp", "plot_ancova_mean_se_up_nexp", "plot_ancova_mean_ci_lo_exp",
                        "plot_ancova_mean_ci_lo_nexp", "plot_ancova_mean_ci_up_exp", "plot_ancova_mean_ci_up_nexp",
                        "cov_outcome_r", "n_cov_ancova", "n_sample"), environment(), "es_from_plot_ancova_means")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # an omitted group size is missing, so that n_sample with the other one completes it (fC-02)
  if (missing(n_exp)) n_exp <- NA_real_
  if (missing(n_nexp)) n_nexp <- NA_real_
  # an omitted covariate count is 0, as a blank cell in convert_df() and on the 16 ANCOVA
  # routes (audit 2026-11-15, jE-03)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("n_exp", "n_nexp", "plot_ancova_mean_exp", "plot_ancova_mean_nexp",
                        "plot_ancova_mean_sd_lo_exp", "plot_ancova_mean_sd_lo_nexp",
                        "plot_ancova_mean_sd_up_exp", "plot_ancova_mean_sd_up_nexp",
                        "plot_ancova_mean_se_lo_exp", "plot_ancova_mean_se_lo_nexp",
                        "plot_ancova_mean_se_up_exp", "plot_ancova_mean_se_up_nexp",
                        "plot_ancova_mean_ci_lo_exp", "plot_ancova_mean_ci_lo_nexp",
                        "plot_ancova_mean_ci_up_exp", "plot_ancova_mean_ci_up_nexp", "cov_outcome_r",
                        "n_cov_ancova", "smd_to_cor", "smd_var", "reverse_plot_ancova_means",
                        "n_sample",
                        "ci_level"),
                        environment(), "es_from_plot_ancova_means")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  # n_sample with one group size gives the other (.fill_one_arm(), gF-01)
  if (!missing(n_sample)) {
    .one <- .fill_one_arm(n_exp, n_nexp, n_sample)
    n_exp <- .one$n_exp; n_nexp <- .one$n_nexp
  }
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(plot_ancova_mean_sd_lo_exp)) plot_ancova_mean_sd_lo_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_sd_lo_nexp)) plot_ancova_mean_sd_lo_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_sd_up_exp)) plot_ancova_mean_sd_up_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_sd_up_nexp)) plot_ancova_mean_sd_up_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_se_lo_exp)) plot_ancova_mean_se_lo_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_se_lo_nexp)) plot_ancova_mean_se_lo_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_se_up_exp)) plot_ancova_mean_se_up_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_se_up_nexp)) plot_ancova_mean_se_up_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_ci_lo_exp)) plot_ancova_mean_ci_lo_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_ci_lo_nexp)) plot_ancova_mean_ci_lo_nexp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_ci_up_exp)) plot_ancova_mean_ci_up_exp <- rep(NA_real_, length(n_exp))
  if (missing(plot_ancova_mean_ci_up_nexp)) plot_ancova_mean_ci_up_nexp <- rep(NA_real_, length(n_exp))

  if (missing(reverse_plot_ancova_means)) reverse_plot_ancova_means <- rep(FALSE, length(n_exp))
  reverse_plot_ancova_means <- .read_flag_argument(reverse_plot_ancova_means, "reverse_plot_ancova_means",
                                                   "es_from_plot_ancova_means")

  ## SD and SE ------ the mean of the half-widths each bar shows (.bar_half_width())
  ancova_mean_sd_exp <- .bar_half_width(plot_ancova_mean_exp, plot_ancova_mean_sd_lo_exp, plot_ancova_mean_sd_up_exp)
  ancova_mean_sd_nexp <- .bar_half_width(plot_ancova_mean_nexp, plot_ancova_mean_sd_lo_nexp,
                                         plot_ancova_mean_sd_up_nexp)
  ancova_mean_se_exp <- .bar_half_width(plot_ancova_mean_exp, plot_ancova_mean_se_lo_exp, plot_ancova_mean_se_up_exp)
  ancova_mean_se_nexp <- .bar_half_width(plot_ancova_mean_nexp, plot_ancova_mean_se_lo_nexp,
                                         plot_ancova_mean_se_up_nexp)

  ## CI ------ the SE each interval implies, on the df es_from_ancova_means_ci() uses
  df_model <- n_exp + n_nexp - 2 - .q_or_na(n_cov_ancova)
  ancova_se_ci_exp  <- .ci_width(plot_ancova_mean_ci_lo_exp, plot_ancova_mean_ci_up_exp) / (2 * qt(p_ci, df_model))
  ancova_se_ci_nexp <- .ci_width(plot_ancova_mean_ci_lo_nexp, plot_ancova_mean_ci_up_nexp) / (2 * qt(p_ci, df_model))

  # Per-arm SD resolution, as in es_from_plot_means() above (SD bar, else SE bar, else
  # CI bar), so mixed bar types across the two arms are usable.
  sd_bar_exp  <- .positive_or_na(ancova_mean_sd_exp)
  sd_bar_nexp <- .positive_or_na(ancova_mean_sd_nexp)
  sd_exp <- ifelse(!is.na(sd_bar_exp), sd_bar_exp,
              ifelse(!is.na(ancova_mean_se_exp), .positive_or_na(ancova_mean_se_exp) * sqrt(n_exp),
                     .positive_or_na(ancova_se_ci_exp) * sqrt(n_exp)))
  sd_nexp <- ifelse(!is.na(sd_bar_nexp), sd_bar_nexp,
              ifelse(!is.na(ancova_mean_se_nexp), .positive_or_na(ancova_mean_se_nexp) * sqrt(n_nexp),
                     .positive_or_na(ancova_se_ci_nexp) * sqrt(n_nexp)))

  es <- es_from_ancova_means_sd(
    n_exp = n_exp, n_nexp = n_nexp,
    ancova_mean_exp = plot_ancova_mean_exp,
    ancova_mean_sd_exp = sd_exp,
    ancova_mean_nexp = plot_ancova_mean_nexp,
    ancova_mean_sd_nexp = sd_nexp,
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_means = reverse_plot_ancova_means
  )
  # two arms read from SE bars: as es_from_ancova_means_se() (hE-03, .md_from_reported_se());
  # a negative covariate count still gives no md (A-01)
  se_only_exp <- ifelse(is.na(sd_bar_exp), .positive_or_na(ancova_mean_se_exp), NA_real_)
  se_only_nexp <- ifelse(is.na(sd_bar_nexp), .positive_or_na(ancova_mean_se_nexp), NA_real_)
  es <- .md_from_reported_se(
    es, ifelse(reverse_plot_ancova_means, plot_ancova_mean_nexp - plot_ancova_mean_exp,
               plot_ancova_mean_exp - plot_ancova_mean_nexp),
    sqrt(se_only_exp^2 + se_only_nexp^2),
    use = (is.na(n_exp) | is.na(n_nexp)) & !(!is.na(n_cov_ancova) & n_cov_ancova < 0))
  es$info_used <- "ancova_means_plot"

  return(es)
}

# m1 = rnorm(40, 50, 10)
# m2 = rnorm(40, 40, 10)
# sd = c(rnorm(15, 10, 2), rep(NA, 25))
# se = c(rep(NA, 15), rnorm(15, 8, 2), rep(NA, 10))
# ci = c(rep(NA, 30), abs(rnorm(10, 4, 1)))
# n_exp = runif(40, 10, 50)
# n_nexp = runif(40, 10, 50)
# reverse_means = rep(NA, 40)
# dat = data.frame(
#   n_exp = runif(40, 10, 50),
#   n_nexp = runif(40, 10, 50),
#   plot_mean_exp = m1,
#   plot_mean_nexp = m2,
#   plot_mean_sd_lo_exp = c(m1 - sd),
#   plot_mean_sd_lo_nexp = c(m2 - sd),
#   plot_mean_sd_up_exp = c(m1 + sd),
#   plot_mean_sd_up_nexp = c(m2 + sd),
#   plot_mean_se_lo_exp = c( m1 - se),
#   plot_mean_se_lo_nexp = c(m2 - se),
#   plot_mean_se_up_exp = c(m1 + se),
#   plot_mean_se_up_nexp = c(m2 + se),
#   plot_mean_ci_lo_exp = c(m1 - ci),
#   plot_mean_ci_lo_nexp = m2 - ci,
#   plot_mean_ci_up_exp = m1 + ci,
#   plot_mean_ci_up_nexp = m2 + ci)
#
# m1 = rnorm(40, 50, 10)
# m2 = rnorm(40, 40, 10)
# sd = c(rnorm(15, 10, 2), rep(NA, 25))
# se = c(rep(NA, 15), rnorm(15, 8, 2), rep(NA, 10))
# ci = c(rep(NA, 30), abs(rnorm(10, 4, 1)))
#
#   n_exp = runif(40, 10, 50)
#   n_nexp = runif(40, 10, 50)
#   plot_mean_exp = m1
#   plot_mean_nexp = m2
#   plot_mean_sd_lo_exp = c(m1 - sd)
#   plot_mean_sd_lo_nexp = c(m2 - sd)
#   plot_mean_sd_up_exp = c(m1 + sd)
#   plot_mean_sd_up_nexp = c(m2 + sd)
#   plot_mean_se_lo_exp = c( m1 - se)
#   plot_mean_se_lo_nexp = c(m2 - se)
#   plot_mean_se_up_exp = c(m1 + se)
#   plot_mean_se_up_nexp = c(m2 + se)
#   plot_mean_ci_lo_exp = c(m1 - ci)
#   plot_mean_ci_lo_nexp = m2 - ci
#   plot_mean_ci_up_exp = m1 + ci
#   plot_mean_ci_up_nexp = m2 + ci
#
#   res = es_from_plot_means(n_exp = dat$n_exp, n_nexp=dat$n_nexp,
#                      plot_mean_exp=dat$plot_mean_exp,
#                      plot_mean_nexp = dat$plot_mean_nexp,
#                      plot_mean_sd_lo_exp=dat$plot_mean_sd_lo_exp, plot_mean_sd_lo_nexp=dat$plot_mean_sd_lo_nexp,
#                      plot_mean_sd_up_exp=dat$plot_mean_sd_up_exp, plot_mean_sd_up_nexp=dat$plot_mean_sd_up_nexp,
#                      plot_mean_se_lo_exp=dat$plot_mean_se_lo_exp, plot_mean_se_lo_nexp=dat$plot_mean_se_lo_nexp,
#                      plot_mean_se_up_exp=dat$plot_mean_se_up_exp, plot_mean_se_up_nexp=dat$plot_mean_se_up_nexp,
#                      plot_mean_ci_lo_exp=dat$plot_mean_ci_lo_exp, plot_mean_ci_lo_nexp=dat$plot_mean_ci_lo_nexp,
#                      plot_mean_ci_up_exp=dat$plot_mean_ci_up_exp, plot_mean_ci_up_nexp=dat$plot_mean_ci_up_nexp,
#                      reverse_plot_means)
