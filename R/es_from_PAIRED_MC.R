#' Convert the mean changes and SDs of two groups
#'
#' @param mean_change_exp Mean change of the exposed group
#' @param mean_change_sd_exp SD of the change scores of the exposed group
#' @param mean_change_nexp Mean change of the non-exposed group
#' @param mean_change_sd_nexp SD of the change scores of the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is
#'   0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Formula that standardizes the change, `"cooper"` (the default) or
#'   `"morris_dz"`. `"cooper"`, also called `"morris_drm"`, uses the pre-post correlation,
#'   and `"morris_dz"` divides by the SD of the change without it (see Details)
#' @param pool_sd With `FALSE` (the default), the change of each group is divided by the SD
#'   of that group before the difference. With `TRUE`, the difference is divided by one SD
#'   pooled across the groups (see Details)
#' @param reverse_mean_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes a Cohen's d (D) and a Hedges' g (G) from the mean changes of two
#' groups and the SDs of their change scores. The odds ratio (OR) and the correlations (R,
#' Z) are converted from the Cohen's d as in [es_from_cohen_d()].
#'
#' ## Standardizers
#' Change data give no separate baseline and follow-up SDs, so only two formulas of
#' `pre_post_to_smd` are available (Morris and DeShon, 2002)
#' \deqn{d_z = \frac{mean\_change}{sd\_change} \qquad d_{rm} = d_z \times \sqrt{2(1 - r\_pre\_post)}}
#'
#' `"cooper"` (the default, also `"morris_drm"`) gives \eqn{d_{rm}}, so the effect size
#' depends directly on the pre-post correlation. A wrong correlation biases the effect size
#' itself, not only its standard error.
#'
#' When the correlation is not reported, use `"morris_dz"` or a sensitivity analysis over
#' several plausible values, such as 0.3, 0.5 and 0.7. The two formulas are not on the same
#' scale and should not be combined in one meta-analysis (Morris and DeShon, 2002).
#'
#' With `pool_sd = FALSE` each group is standardized by the SD of its own change, and with
#' `pool_sd = TRUE` by one SD of the change pooled across the groups.
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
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
#'  \code{required input data} \tab See 'Paired: Mean change and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mean_change_sd
#'
#' @md
#'
#' @examples
#' es_from_mean_change_sd(
#'   n_exp = 36, n_nexp = 35,
#'   mean_change_exp = 8.4, mean_change_sd_exp = 9.13,
#'   mean_change_nexp = 2.43, mean_change_sd_nexp = 6.61,
#'   r_pre_post_exp = 0.2, r_pre_post_nexp = 0.2
#' )
es_from_mean_change_sd <- function(mean_change_exp, mean_change_sd_exp,
                                   mean_change_nexp, mean_change_sd_nexp,
                                   r_pre_post_exp, r_pre_post_nexp,
                                   n_exp, n_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                   pre_post_to_smd = "cooper",
                                   pool_sd = FALSE,
                                   reverse_mean_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_change_exp", "mean_change_sd_exp", "mean_change_nexp", "mean_change_sd_nexp",
                        "r_pre_post_exp", "r_pre_post_nexp", "n_exp",
                        "n_nexp"), environment(), "es_from_mean_change_sd")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # Every per-row argument is recycled first: the zero baseline slots below are sized
  # from length(mean_change_exp), so a scalar change beside vector arms (or a vector
  # reverse flag beside scalar changes) was refused downstream (audit 2026-11-02b MAIN-02).
  .recycle_present_args(c("mean_change_exp", "mean_change_sd_exp", "mean_change_nexp",
                          "mean_change_sd_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "n_exp", "n_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "pool_sd", "reverse_mean_change"),
                        environment(), "es_from_mean_change_sd")
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change <- .read_flag_argument(reverse_mean_change, "reverse_mean_change", "es_from_mean_change_sd")
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(mean_change_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_change_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "mean_change",
    func_name = "es_from_mean_change_sd"
  )

  es <- es_from_means_sd_pre_post(
    mean_pre_exp = rep(0, length(mean_change_exp)),
    mean_exp = mean_change_exp,
    mean_pre_sd_exp = rep(0, length(mean_change_exp)),
    mean_sd_exp = mean_change_sd_exp,
    mean_pre_nexp = rep(0, length(mean_change_exp)),
    mean_nexp = mean_change_nexp,
    mean_pre_sd_nexp = rep(0, length(mean_change_exp)),
    mean_sd_nexp = mean_change_sd_nexp,
    n_exp = n_exp,
    n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp,
    r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    pool_sd = pool_sd,
    reverse_means_pre_post = reverse_mean_change
  )

  es$info_used <- "mean_change_sd"

  return(es)
}
#' Convert the mean changes and standard errors of two groups
#'
#' @param mean_change_exp Mean change of the exposed group
#' @param mean_change_se_exp Standard error of the mean change of the exposed group
#' @param mean_change_nexp Mean change of the non-exposed group
#' @param mean_change_se_nexp Standard error of the mean change of the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is
#'   0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Formula that standardizes the change, `"cooper"` (the default) or
#'   `"morris_dz"`. `"cooper"`, also called `"morris_drm"`, uses the pre-post correlation,
#'   and `"morris_dz"` divides by the SD of the change without it (see Details)
#' @param pool_sd With `FALSE` (the default), the change of each group is divided by the SD
#'   of that group before the difference. With `TRUE`, the difference is divided by one SD
#'   pooled across the groups (see Details)
#' @param reverse_mean_change If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants. With one group size, it gives the size of
#'   the other group when at least two participants are left
#'
#' @details
#' The function converts the standard error of each mean change into an SD, then computes
#' the effect sizes as [es_from_mean_change_sd()]
#' \deqn{SD = SE \times \sqrt{n}}
#'
#' The two formulas of `pre_post_to_smd` (Morris and DeShon, 2002) and the two settings of
#' `pool_sd` are described in [es_from_mean_change_sd()].
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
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
#'  \code{required input data} \tab See 'Paired: Mean change and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mean_change_se
#'
#' @md
#'
#' @examples
#' es_from_mean_change_se(
#'   n_exp = 36, n_nexp = 35,
#'   mean_change_exp = 8.4, mean_change_se_exp = 9.13,
#'   mean_change_nexp = 2.43, mean_change_se_nexp = 6.61,
#'   r_pre_post_exp = 0.2, r_pre_post_nexp = 0.2
#' )
es_from_mean_change_se <- function(mean_change_exp, mean_change_se_exp,
                                   mean_change_nexp, mean_change_se_nexp,
                                   r_pre_post_exp, r_pre_post_nexp,
                                   n_exp, n_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                   pre_post_to_smd = "cooper",
                                   pool_sd = FALSE,
                                   reverse_mean_change, n_sample) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_change_exp", "mean_change_se_exp", "mean_change_nexp", "mean_change_se_nexp",
                        "r_pre_post_exp", "r_pre_post_nexp", "n_exp", "n_nexp",
                        "n_sample"), environment(), "es_from_mean_change_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # an omitted group size is missing, so that n_sample with the other one completes it (fC-02)
  if (missing(n_exp)) n_exp <- NA_real_
  if (missing(n_nexp)) n_nexp <- NA_real_
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_change_exp", "mean_change_se_exp", "mean_change_nexp",
                          "mean_change_se_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "n_exp", "n_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "pool_sd", "reverse_mean_change", "n_sample"),
                        environment(), "es_from_mean_change_se")
  # n_sample with one group size gives the other (.fill_one_arm(), gF-01)
  if (!missing(n_sample)) {
    .one <- .fill_one_arm(n_exp, n_nexp, n_sample)
    n_exp <- .one$n_exp; n_nexp <- .one$n_nexp
  }
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change <- .read_flag_argument(reverse_mean_change, "reverse_mean_change", "es_from_mean_change_se")
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(mean_change_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_change_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "mean_change",
    func_name = "es_from_mean_change_se"
  )

  es <- es_from_means_se_pre_post(
    mean_pre_exp = rep(0, length(mean_change_exp)),
    mean_exp = mean_change_exp,
    mean_pre_se_exp = rep(0, length(mean_change_exp)),
    mean_se_exp = mean_change_se_exp,
    mean_pre_nexp = rep(0, length(mean_change_exp)),
    mean_nexp = mean_change_nexp,
    mean_pre_se_nexp = rep(0, length(mean_change_exp)),
    mean_se_nexp = mean_change_se_nexp,
    n_exp = n_exp,
    n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp,
    r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    pool_sd = pool_sd,
    reverse_means_pre_post = reverse_mean_change
  )

  es$info_used <- "mean_change_se"

  return(es)
}
#' Convert the mean changes and 95% CIs of two groups
#'
#' @param mean_change_exp Mean change of the exposed group
#' @param mean_change_ci_lo_exp Lower bound of the 95% CI of the mean change of the exposed
#'   group
#' @param mean_change_ci_up_exp Upper bound of the 95% CI of the mean change of the exposed
#'   group
#' @param mean_change_nexp Mean change of the non-exposed group
#' @param mean_change_ci_lo_nexp Lower bound of the 95% CI of the mean change of the
#'   non-exposed group
#' @param mean_change_ci_up_nexp Upper bound of the 95% CI of the mean change of the
#'   non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is
#'   0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param max_asymmetry Largest asymmetry of a reported 95% CI, in percent (default 10). A
#'   larger asymmetry raises a warning and does not change the computation (the asymmetry is
#'   the difference between the two half-widths, in percent of their mean)
#' @param pool_sd With `FALSE` (the default), the change of each group is divided by the SD
#'   of that group before the difference. With `TRUE`, the difference is divided by one SD
#'   pooled across the groups (see Details)
#' @param reverse_mean_change If `TRUE`, the direction of the effect sizes is reversed
#' @param pre_post_to_smd Formula that standardizes the change, `"cooper"` (the default) or
#'   `"morris_dz"`. `"cooper"`, also called `"morris_drm"`, uses the pre-post correlation,
#'   and `"morris_dz"` divides by the SD of the change without it (see Details)
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of each mean change into a standard error, then
#' computes the effect sizes as [es_from_mean_change_se()]
#' \deqn{SE = \frac{ci\_up - ci\_lo}{2 \times qt(0.975, n - 1)}}
#'
#' The two formulas of `pre_post_to_smd` (Morris and DeShon, 2002) and the two settings of
#' `pool_sd` are described in [es_from_mean_change_sd()].
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @export es_from_mean_change_ci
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
#'  \code{required input data} \tab See 'Paired: Mean change and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' es_from_mean_change_ci(
#'   n_exp = 36, n_nexp = 35,
#'   mean_change_exp = 8.4,
#'   mean_change_ci_lo_exp = 6.4, mean_change_ci_up_exp = 10.4,
#'   mean_change_nexp = 2.43,
#'   mean_change_ci_lo_nexp = 1.43, mean_change_ci_up_nexp = 3.43,
#'   r_pre_post_exp = 0.2, r_pre_post_nexp = 0.2
#' )
es_from_mean_change_ci <- function(mean_change_exp,
                                   mean_change_ci_lo_exp, mean_change_ci_up_exp,
                                   mean_change_nexp,
                                   mean_change_ci_lo_nexp, mean_change_ci_up_nexp,
                                   r_pre_post_exp, r_pre_post_nexp,
                                   n_exp, n_nexp, max_asymmetry = 10,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein", pre_post_to_smd = "cooper",
                                   pool_sd = FALSE, reverse_mean_change,
                                   ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_change_exp", "mean_change_ci_lo_exp", "mean_change_ci_up_exp", "mean_change_nexp",
                        "mean_change_ci_lo_nexp", "mean_change_ci_up_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                        "n_exp", "n_nexp"), environment(), "es_from_mean_change_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_change_exp", "mean_change_ci_lo_exp", "mean_change_ci_up_exp",
                          "mean_change_nexp", "mean_change_ci_lo_nexp", "mean_change_ci_up_nexp",
                          "r_pre_post_exp", "r_pre_post_nexp", "n_exp", "n_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "pool_sd",
                          "reverse_mean_change",
                          "ci_level"),
                        environment(), "es_from_mean_change_ci")
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change <- .read_flag_argument(reverse_mean_change, "reverse_mean_change", "es_from_mean_change_ci")
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(mean_change_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_change_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "mean_change",
    func_name = "es_from_mean_change_ci"
  )

  # The intervals are checked here, under the names the caller typed: the pre/post route
  # named the follow-up mean it receives each change as (audit 2026-11-15, jE-06).
  .warn_ci_asymmetry(mean_change_exp, mean_change_ci_lo_exp, mean_change_ci_up_exp,
                     "mean_change_exp", max_asymmetry)
  .warn_ci_asymmetry(mean_change_nexp, mean_change_ci_lo_nexp, mean_change_ci_up_nexp,
                     "mean_change_nexp", max_asymmetry)

  es <- es_from_means_ci_pre_post(
    mean_pre_exp = rep(0, length(mean_change_exp)),
    mean_pre_ci_lo_exp = rep(0, length(mean_change_exp)),
    mean_pre_ci_up_exp = rep(0, length(mean_change_exp)),

    mean_pre_nexp = rep(0, length(mean_change_exp)),
    mean_pre_ci_lo_nexp = rep(0, length(mean_change_exp)),
    mean_pre_ci_up_nexp = rep(0, length(mean_change_exp)),

    mean_exp = mean_change_exp, mean_ci_lo_exp = mean_change_ci_lo_exp, mean_ci_up_exp = mean_change_ci_up_exp,
    mean_nexp = mean_change_nexp, mean_ci_lo_nexp = mean_change_ci_lo_nexp, mean_ci_up_nexp = mean_change_ci_up_nexp,
    n_exp = n_exp,
    n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp,
    r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    pool_sd = pool_sd,
    max_asymmetry = Inf,
    reverse_means_pre_post = reverse_mean_change, ci_level = ci_level
  )

  es$info_used <- "mean_change_ci"

  return(es)
}


#' Convert the mean changes and p-values of two groups
#'
#' @param mean_change_exp Mean change of the exposed group
#' @param mean_change_pval_exp Two-sided p-value of the mean change of the exposed group
#' @param mean_change_nexp Mean change of the non-exposed group
#' @param mean_change_pval_nexp Two-sided p-value of the mean change of the non-exposed
#'   group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is
#'   0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pool_sd With `FALSE` (the default), the change of each group is divided by the SD
#'   of that group before the difference. With `TRUE`, the difference is divided by one SD
#'   pooled across the groups (see Details)
#' @param reverse_mean_change If `TRUE`, the direction of the effect sizes is reversed
#' @param pre_post_to_smd Formula that standardizes the change, `"cooper"` (the default) or
#'   `"morris_dz"`. `"cooper"`, also called `"morris_drm"`, uses the pre-post correlation,
#'   and `"morris_dz"` divides by the SD of the change without it (see Details)
#'
#' @details
#' The function converts the p-value of each mean change into a standard error, then
#' computes the effect sizes as [es_from_mean_change_se()]
#' \deqn{t = qt(p / 2, n - 1, lower.tail = FALSE) \qquad SE = |mean\_change / t|}
#'
#' The two formulas of `pre_post_to_smd` (Morris and DeShon, 2002) and the two settings of
#' `pool_sd` are described in [es_from_mean_change_sd()].
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @export es_from_mean_change_pval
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
#'  \code{required input data} \tab See 'Paired: Mean change and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' es_from_mean_change_pval(
#'   n_exp = 36, n_nexp = 35,
#'   mean_change_exp = 8.4, mean_change_pval_exp = 0.13,
#'   mean_change_nexp = 2.43, mean_change_pval_nexp = 0.61,
#'   r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8
#' )
es_from_mean_change_pval <- function(mean_change_exp, mean_change_pval_exp,
                                   mean_change_nexp, mean_change_pval_nexp,
                                   r_pre_post_exp, r_pre_post_nexp,
                                   n_exp, n_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein", pre_post_to_smd = "cooper",
                                   pool_sd = FALSE, reverse_mean_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_change_exp", "mean_change_pval_exp", "mean_change_nexp", "mean_change_pval_nexp",
                        "r_pre_post_exp", "r_pre_post_nexp", "n_exp",
                        "n_nexp"), environment(), "es_from_mean_change_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before qt() can recycle the p-values silently
  # (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("mean_change_exp", "mean_change_pval_exp", "mean_change_nexp",
                          "mean_change_pval_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "n_exp", "n_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "pool_sd", "reverse_mean_change"),
                        environment(), "es_from_mean_change_pval")
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change <- .read_flag_argument(reverse_mean_change, "reverse_mean_change", "es_from_mean_change_pval")
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(mean_change_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_change_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "mean_change",
    func_name = "es_from_mean_change_pval"
  )

  # p <= 0 or p >= 1: no finite se (se = |change / t|), see .pval_or_na()
  mean_change_pval_exp <- .pval_or_na(mean_change_pval_exp)
  mean_change_pval_nexp <- .pval_or_na(mean_change_pval_nexp)
  t_exp <- qt(p = mean_change_pval_exp / 2, df = n_exp - 1, lower.tail = FALSE)
  t_nexp <- qt(p = mean_change_pval_nexp / 2, df = n_nexp - 1, lower.tail = FALSE)

  mean_change_se_exp <- abs(mean_change_exp / t_exp)
  mean_change_se_nexp <- abs(mean_change_nexp / t_nexp)

  es <- es_from_means_se_pre_post(
    mean_pre_exp = rep(0, length(mean_change_exp)),
    mean_exp = mean_change_exp,
    mean_pre_se_exp = rep(0, length(mean_change_exp)),
    mean_se_exp = mean_change_se_exp,
    mean_pre_nexp = rep(0, length(mean_change_exp)),
    mean_nexp = mean_change_nexp,
    mean_pre_se_nexp = rep(0, length(mean_change_exp)),
    mean_se_nexp = mean_change_se_nexp,
    n_exp = n_exp,
    n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp,
    r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    pool_sd = pool_sd,
    reverse_means_pre_post = reverse_mean_change
  )

  es$info_used <- "mean_change_pval"

  return(es)
}
