#' Convert means and error bars read from a plot into several effect size measures
#'
#' @param plot_mean_exp mean of participants in the experimental/exposed group (extracted from a plot).
#' @param plot_mean_nexp mean of participants in the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_mean_sd_lo_exp lower bound of an error bar depicting -1 SD from the mean of the experimental/exposed group (extracted from a plot).
#' @param plot_mean_sd_lo_nexp lower bound of an error bar depicting -1 SD from the mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_mean_sd_up_exp upper bound of an error bar depicting +1 SD from the mean of the experimental/exposed group (extracted from a plot).
#' @param plot_mean_sd_up_nexp upper bound of an error bar depicting +1 SD from the mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_mean_se_lo_exp lower bound of an error bar depicting -1 SE from the mean of the experimental/exposed group (extracted from a plot).
#' @param plot_mean_se_lo_nexp lower bound of an error bar depicting -1 SE from the mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_mean_se_up_exp upper bound of an error bar depicting +1 SE from the mean of the experimental/exposed group (extracted from a plot).
#' @param plot_mean_se_up_nexp upper bound of an error bar depicting +1 SE from the mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_mean_ci_lo_exp lower bound of an error bar depicting the 95% CI of the mean of the experimental/exposed group (extracted from a plot).
#' @param plot_mean_ci_lo_nexp lower bound of an error bar depicting the 95% CI of the mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_mean_ci_up_exp upper bound of an error bar depicting the 95% CI of the mean of the experimental/exposed group (extracted from a plot).
#' @param plot_mean_ci_up_nexp upper bound of an error bar depicting the 95% CI of the mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param smd_to_cor formula used to convert the standardized mean difference into a
#'   correlation: `"viechtbauer"` (default; biserial correlation) or `"lipsey_cooper"`
#'   (point-biserial correlation). See [es_from_cohen_d()] for the formulas and for the
#'   scale of the returned `z`.
#' @param smd_var sampling-variance formula for the standardized mean difference:
#'   `"borenstein"` (default) or `"hedges_olkin"` (alias `"viechtbauer"`). The two differ
#'   by the squared small-sample correction factor J^2 (about 10% on the standard
#'   error with 10 participants, under 2% from 50),
#'   `"hedges_olkin"` giving the larger value. Only the standard error changes; the
#'   effect size is the same.
#' @param reverse_plot_means a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function converts the bounds of the error bars read from a plot into standard deviations.
#' Then, a mean difference (MD), Cohen's d (D), and Hedges' g (G) are estimated.
#' Odds ratio (OR) and correlation coefficients (R/Z) are converted from the Cohen's d value.
#'
#' To convert the bound of an error bar into a standard deviation,
#' this function always prioritizes information from the \code{plot_mean_sd_*} arguments,
#' then those from the \code{plot_mean_se_*} arguments,
#' then those from the \code{plot_mean_ci_*} arguments. The priority is applied
#' per arm: a figure drawing SD whiskers on one arm and SE (or CI) whiskers on
#' the other is usable, each arm's standard deviation being resolved from its own bar.
#'
#' 1. If the bounds of the standard deviations are provided, the following formulas are used:
#'    \deqn{mean\_sd\_lo\_exp = plot\_mean\_exp - plot\_mean\_sd\_lo\_exp}
#'    \deqn{mean\_sd\_up\_exp = plot\_mean\_sd\_up\_exp - plot\_mean\_exp}
#'    \deqn{mean\_sd\_exp = \frac{mean\_sd\_lo\_exp + mean\_sd\_up\_exp}{2}}
#'    \deqn{mean\_sd\_lo\_nexp = plot\_mean\_nexp - plot\_mean\_sd\_lo\_nexp}
#'    \deqn{mean\_sd\_up\_nexp = plot\_mean\_sd\_up\_nexp - plot\_mean\_nexp}
#'    \deqn{mean\_sd\_nexp = \frac{mean\_sd\_lo\_nexp + mean\_sd\_up\_nexp}{2}}
#'
#'    If only one bound (e.g., the upper bound) is provided, it is the only information
#'    used to estimate the standard deviation. Calculations of
#'    \code{\link{es_from_means_sd}} are then applied.
#'
#' 2. If the bounds of the standard errors are provided, the following formulas are used:
#'    \deqn{mean\_se\_lo\_exp = plot\_mean\_exp - plot\_mean\_se\_lo\_exp}
#'    \deqn{mean\_se\_up\_exp = plot\_mean\_se\_up\_exp - plot\_mean\_exp}
#'    \deqn{mean\_se\_exp = \frac{mean\_se\_lo\_exp + mean\_se\_up\_exp}{2}}
#'    \deqn{mean\_se\_lo\_nexp = plot\_mean\_nexp - plot\_mean\_se\_lo\_nexp}
#'    \deqn{mean\_se\_up\_nexp = plot\_mean\_se\_up\_nexp - plot\_mean\_nexp}
#'    \deqn{mean\_se\_nexp = \frac{mean\_se\_lo\_nexp + mean\_se\_up\_nexp}{2}}
#'
#'    If only one bound is provided, it is the only information used to estimate the
#'    standard error. Calculations of \code{\link{es_from_means_se}()} are then applied.
#'
#' 3. If the bounds of the 95% confidence intervals are provided, the calculations
#'    of the \code{\link{es_from_means_ci}} are used.
#'
#' @export es_from_plot_means
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
                               smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_plot_means) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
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
                          "smd_to_cor", "smd_var", "reverse_plot_means"),
                        environment(), "es_from_plot_means")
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
  reverse_plot_means[is.na(reverse_plot_means)] <- FALSE
  # per-row arguments are recycled to the row count (see .recycle_rows())
  .a <- .recycle_rows(list(
    n_exp = n_exp, n_nexp = n_nexp, plot_mean_exp = plot_mean_exp, plot_mean_nexp = plot_mean_nexp,
    plot_mean_sd_lo_exp = plot_mean_sd_lo_exp, plot_mean_sd_lo_nexp = plot_mean_sd_lo_nexp,
    plot_mean_sd_up_exp = plot_mean_sd_up_exp, plot_mean_sd_up_nexp = plot_mean_sd_up_nexp,
    plot_mean_se_lo_exp = plot_mean_se_lo_exp, plot_mean_se_lo_nexp = plot_mean_se_lo_nexp,
    plot_mean_se_up_exp = plot_mean_se_up_exp, plot_mean_se_up_nexp = plot_mean_se_up_nexp,
    plot_mean_ci_lo_exp = plot_mean_ci_lo_exp, plot_mean_ci_lo_nexp = plot_mean_ci_lo_nexp,
    plot_mean_ci_up_exp = plot_mean_ci_up_exp, plot_mean_ci_up_nexp = plot_mean_ci_up_nexp,
    reverse_plot_means = reverse_plot_means),
    .n_rows(n_exp, n_nexp, plot_mean_exp, plot_mean_nexp,
            plot_mean_sd_lo_exp, plot_mean_sd_lo_nexp, plot_mean_sd_up_exp, plot_mean_sd_up_nexp,
            plot_mean_se_lo_exp, plot_mean_se_lo_nexp, plot_mean_se_up_exp, plot_mean_se_up_nexp,
            plot_mean_ci_lo_exp, plot_mean_ci_lo_nexp, plot_mean_ci_up_exp, plot_mean_ci_up_nexp),
    "es_from_plot_means")
  list2env(.a, environment())

  ## SD ------
  #### exp
  mean_sd_exp_lo <- plot_mean_exp - plot_mean_sd_lo_exp
  mean_sd_exp_up <- plot_mean_sd_up_exp - plot_mean_exp
  mean_sd_exp_transit <- apply(cbind(mean_sd_exp_lo, mean_sd_exp_up), 1, mean, na.rm = TRUE)
  mean_sd_exp <- ifelse(is.na(mean_sd_exp_lo) &
                          is.na(mean_sd_exp_up), NA_real_,
                        mean_sd_exp_transit)
  #### nexp
  mean_sd_nexp_lo <- plot_mean_nexp - plot_mean_sd_lo_nexp
  mean_sd_nexp_up <- plot_mean_sd_up_nexp - plot_mean_nexp
  mean_sd_nexp_transit <- apply(cbind(mean_sd_nexp_lo, mean_sd_nexp_up), 1, mean, na.rm = TRUE)
  mean_sd_nexp <- ifelse(is.na(mean_sd_nexp_lo) &
                           is.na(mean_sd_nexp_up), NA_real_,
                         mean_sd_nexp_transit)

  ## SE ------
  #### exp

  mean_se_exp_lo <- plot_mean_exp - plot_mean_se_lo_exp
  mean_se_exp_up <- plot_mean_se_up_exp - plot_mean_exp
  mean_se_exp_transit <- apply(cbind(mean_se_exp_lo, mean_se_exp_up), 1, mean, na.rm = TRUE)
  mean_se_exp <- ifelse(is.na(mean_se_exp_lo) & is.na(mean_se_exp_up),
                        NA_real_, mean_se_exp_transit)
  #### nexp
  mean_se_nexp_lo <- plot_mean_nexp - plot_mean_se_lo_nexp
  mean_se_nexp_up <- plot_mean_se_up_nexp - plot_mean_nexp
  mean_se_nexp_transit <- apply(cbind(mean_se_nexp_lo, mean_se_nexp_up), 1, mean, na.rm = TRUE)
  mean_se_nexp <- ifelse(is.na(mean_se_nexp_lo) & is.na(mean_se_nexp_up), NA_real_,
                         mean_se_nexp_transit)

  ## CI ------ the SE each interval implies, on the df es_from_means_ci() uses
  mean_se_ci_exp  <- .ci_width(plot_mean_ci_lo_exp, plot_mean_ci_up_exp) / (2 * qt(.975, n_exp - 1))
  mean_se_ci_nexp <- .ci_width(plot_mean_ci_lo_nexp, plot_mean_ci_up_nexp) / (2 * qt(.975, n_nexp - 1))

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

  es$info_used <- "means_plot"

  return(es)
}

#' Convert adjusted means and error bars read from a plot into several effect size measures
#'
#' @param plot_ancova_mean_exp adjusted mean of participants in the experimental/exposed group (extracted from a plot).
#' @param plot_ancova_mean_nexp adjusted mean of participants in the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_ancova_mean_sd_lo_exp lower bound of an error bar depicting -1 SD from the adjusted mean of the experimental/exposed group (extracted from a plot).
#' @param plot_ancova_mean_sd_lo_nexp lower bound of an error bar depicting -1 SD from the adjusted mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_ancova_mean_sd_up_exp upper bound of an error bar depicting +1 SD from the adjusted mean of the experimental/exposed group (extracted from a plot).
#' @param plot_ancova_mean_sd_up_nexp upper bound of an error bar depicting +1 SD from the adjusted mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_ancova_mean_se_lo_exp lower bound of an error bar depicting -1 SE from the adjusted mean of the experimental/exposed group (extracted from a plot).
#' @param plot_ancova_mean_se_lo_nexp lower bound of an error bar depicting -1 SE from the adjusted mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_ancova_mean_se_up_exp upper bound of an error bar depicting +1 SE from the adjusted mean of the experimental/exposed group (extracted from a plot).
#' @param plot_ancova_mean_se_up_nexp upper bound of an error bar depicting +1 SE from the adjusted mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_ancova_mean_ci_lo_exp lower bound of an error bar depicting the 95% CI of the adjusted mean of the experimental/exposed group (extracted from a plot).
#' @param plot_ancova_mean_ci_lo_nexp lower bound of an error bar depicting the 95% CI of the adjusted mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param plot_ancova_mean_ci_up_exp upper bound of an error bar depicting the 95% CI of the adjusted mean of the experimental/exposed group (extracted from a plot).
#' @param plot_ancova_mean_ci_up_nexp upper bound of an error bar depicting the 95% CI of the adjusted mean of the non-experimental/non-exposed group (extracted from a plot).
#' @param cov_outcome_r pooled within-group correlation between the outcome and the
#'   covariate(s), or the multiple correlation when the ANCOVA model has several
#'   covariates. It is the R in \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not supply the
#'   total-sample correlation, or the square root of the model R-squared (which also
#'   absorbs the group effect). Either one biases the effect size and its standard error
#'   by the same factor; the p-value is unchanged, so no quality flag can detect the
#'   error.
#' @param n_cov_ancova number of covariates in the ANCOVA model.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param smd_to_cor formula used to convert the standardized mean difference into a
#'   correlation: `"viechtbauer"` (default; biserial correlation) or `"lipsey_cooper"`
#'   (point-biserial correlation). See [es_from_cohen_d()] for the formulas and for the
#'   scale of the returned `z`.
#' @param smd_var sampling-variance formula for the standardized mean difference:
#'   `"borenstein"` (default) or `"hedges_olkin"` (alias `"viechtbauer"`). The two differ
#'   by the squared small-sample correction factor J^2 (about 10% on the standard
#'   error with 10 participants, under 2% from 50),
#'   `"hedges_olkin"` giving the larger value. Only the standard error changes; the
#'   effect size is the same.
#' @param reverse_plot_ancova_means a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function converts the bounds of the error bars read from a plot into standard deviations.
#' Then, a mean difference (MD), Cohen's d (D), and Hedges' g (G) are estimated.
#' Odds ratio (OR) and correlation coefficients (R/Z) are converted from the Cohen's d value.
#'
#' To convert the bound of an error bar into a standard deviation,
#' this function always prioritizes information from the \code{plot_ancova_mean_sd_*} arguments,
#' then those from the \code{plot_ancova_mean_se_*} arguments,
#' then those from the \code{plot_ancova_mean_ci_*} arguments. The priority is applied
#' per arm: a figure drawing SD whiskers on one arm and SE (or CI) whiskers on
#' the other is usable, each arm's standard deviation being resolved from its own bar.
#'
#' 1. If the bounds of the standard deviations are provided, the following formulas are used:
#'    \deqn{ancova\_mean\_sd\_lo\_exp = plot\_ancova\_mean\_exp - plot\_ancova\_mean\_sd\_lo\_exp}
#'    \deqn{ancova\_mean\_sd\_up\_exp = plot\_ancova\_mean\_sd\_up\_exp - plot\_ancova\_mean\_exp}
#'    \deqn{ancova\_mean\_sd\_exp = \frac{ancova\_mean\_sd\_lo\_exp + ancova\_mean\_sd\_up\_exp}{2}}
#'    \deqn{ancova\_mean\_sd\_lo\_nexp = plot\_ancova\_mean\_nexp - plot\_ancova\_mean\_sd\_lo\_nexp}
#'    \deqn{ancova\_mean\_sd\_up\_nexp = plot\_ancova\_mean\_sd\_up\_nexp - plot\_ancova\_mean\_nexp}
#'    \deqn{ancova\_mean\_sd\_nexp = \frac{ancova\_mean\_sd\_lo\_nexp + ancova\_mean\_sd\_up\_nexp}{2}}
#'
#'    Calculations of the \code{\link{es_from_ancova_means_sd}} are then applied.
#'
#' 2. If the bounds of the standard errors are provided, the following formulas are used:
#'    \deqn{ancova\_mean\_se\_lo\_exp = plot\_ancova\_mean\_exp - plot\_ancova\_mean\_se\_lo\_exp}
#'    \deqn{ancova\_mean\_se\_up\_exp = plot\_ancova\_mean\_se\_up\_exp - plot\_ancova\_mean\_exp}
#'    \deqn{ancova\_mean\_se\_exp = \frac{ancova\_mean\_se\_lo\_exp + ancova\_mean\_se\_up\_exp}{2}}
#'    \deqn{ancova\_mean\_se\_lo\_nexp = plot\_ancova\_mean\_nexp - plot\_ancova\_mean\_se\_lo\_nexp}
#'    \deqn{ancova\_mean\_se\_up\_nexp = plot\_ancova\_mean\_se\_up\_nexp - plot\_ancova\_mean\_nexp}
#'    \deqn{ancova\_mean\_se\_nexp = \frac{ancova\_mean\_se\_lo\_nexp + ancova\_mean\_se\_up\_nexp}{2}}
#'
#'    Calculations of the \code{\link{es_from_ancova_means_se}} are then applied.
#'
#' 3. If the bounds of the 95% confidence intervals are provided, the calculations
#'    of the \code{\link{es_from_ancova_means_ci}()} are used.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
                                      smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_plot_ancova_means) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("n_exp", "n_nexp", "plot_ancova_mean_exp", "plot_ancova_mean_nexp",
                        "plot_ancova_mean_sd_lo_exp", "plot_ancova_mean_sd_lo_nexp",
                        "plot_ancova_mean_sd_up_exp", "plot_ancova_mean_sd_up_nexp",
                        "plot_ancova_mean_se_lo_exp", "plot_ancova_mean_se_lo_nexp",
                        "plot_ancova_mean_se_up_exp", "plot_ancova_mean_se_up_nexp",
                        "plot_ancova_mean_ci_lo_exp", "plot_ancova_mean_ci_lo_nexp",
                        "plot_ancova_mean_ci_up_exp", "plot_ancova_mean_ci_up_nexp", "cov_outcome_r",
                        "n_cov_ancova", "smd_to_cor", "smd_var", "reverse_plot_ancova_means"),
                        environment(), "es_from_plot_ancova_means")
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
  reverse_plot_ancova_means[is.na(reverse_plot_ancova_means)] <- FALSE

  ## SD ------
  #### exp
  ancova_mean_sd_exp_lo <- plot_ancova_mean_exp - plot_ancova_mean_sd_lo_exp
  ancova_mean_sd_exp_up <- plot_ancova_mean_sd_up_exp - plot_ancova_mean_exp
  ancova_mean_sd_exp_transit <- apply(cbind(ancova_mean_sd_exp_lo, ancova_mean_sd_exp_up), 1, mean, na.rm = TRUE)
  ancova_mean_sd_exp <- ifelse(is.na(ancova_mean_sd_exp_lo) & is.na(ancova_mean_sd_exp_up), NA_real_, ancova_mean_sd_exp_transit)
  #### nexp
  ancova_mean_sd_nexp_lo <- plot_ancova_mean_nexp - plot_ancova_mean_sd_lo_nexp
  ancova_mean_sd_nexp_up <- plot_ancova_mean_sd_up_nexp - plot_ancova_mean_nexp
  ancova_mean_sd_nexp_transit <- apply(cbind(ancova_mean_sd_nexp_lo, ancova_mean_sd_nexp_up), 1, mean, na.rm = TRUE)
  ancova_mean_sd_nexp <- ifelse(is.na(ancova_mean_sd_nexp_lo) & is.na(ancova_mean_sd_nexp_up), NA_real_, ancova_mean_sd_nexp_transit)

  ## SE ------
  #### exp
  ancova_mean_se_exp_lo <- plot_ancova_mean_exp - plot_ancova_mean_se_lo_exp
  ancova_mean_se_exp_up <- plot_ancova_mean_se_up_exp - plot_ancova_mean_exp
  ancova_mean_se_exp_transit <- apply(cbind(ancova_mean_se_exp_lo, ancova_mean_se_exp_up), 1, mean, na.rm = TRUE)
  ancova_mean_se_exp <- ifelse(is.na(ancova_mean_se_exp_lo) & is.na(ancova_mean_se_exp_up), NA_real_, ancova_mean_se_exp_transit)
  # ancova_mean_sd_conv_exp = ancova_mean_se_exp * sqrt(n_exp)
  # ancova_mean_sd_conv_exp = ancova_mean_se_exp * sqrt(n_exp - 1)
  #### nexp
  ancova_mean_se_nexp_lo <- plot_ancova_mean_nexp - plot_ancova_mean_se_lo_nexp
  ancova_mean_se_nexp_up <- plot_ancova_mean_se_up_nexp - plot_ancova_mean_nexp
  ancova_mean_se_nexp_transit <- apply(cbind(ancova_mean_se_nexp_lo, ancova_mean_se_nexp_up), 1, mean, na.rm = TRUE)
  ancova_mean_se_nexp <- ifelse(is.na(ancova_mean_se_nexp_lo) & is.na(ancova_mean_se_nexp_up), NA_real_, ancova_mean_se_nexp_transit)
  # ancova_mean_sd_conv_nexp = ancova_mean_se_nexp * sqrt(n_nexp - 1)
  # ancova_mean_sd_conv_nexp = ancova_mean_se_nexp * sqrt(n_nexp)

  ## CI ------ the SE each interval implies, on the df es_from_ancova_means_ci() uses
  df_model <- n_exp + n_nexp - 2 - .q_or_na(n_cov_ancova)
  ancova_se_ci_exp  <- .ci_width(plot_ancova_mean_ci_lo_exp, plot_ancova_mean_ci_up_exp) / (2 * qt(.975, df_model))
  ancova_se_ci_nexp <- .ci_width(plot_ancova_mean_ci_lo_nexp, plot_ancova_mean_ci_up_nexp) / (2 * qt(.975, df_model))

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
