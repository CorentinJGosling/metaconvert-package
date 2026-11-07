#' Convert mean changes and standard deviations of two independent groups into standard effect size measures
#'
#' @param mean_change_exp mean change of participants in the experimental/exposed group.
#' @param mean_change_sd_exp standard deviation of the mean change (i.e., SD of the difference scores)
#'   for participants in the experimental/exposed group.
#' @param mean_change_nexp mean change of participants in the non-experimental/non-exposed group.
#' @param mean_change_sd_nexp standard deviation of the mean change for participants in the
#'   non-experimental/non-exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. Used only by `"morris_drm"` (alias `"cooper"`, the
#'   default). If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. Used only by `"morris_drm"` (alias `"cooper"`,
#'   the default). If missing, 0.8 is assumed.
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
#' @param pre_post_to_smd formula used to standardize the change: `"cooper"` (default,
#'   an alias of `"morris_drm"`, which uses the pre-post correlation) or `"morris_dz"`
#'   (standardized by the SD of the change; the correlation is not used). See Details.
#' @param pool_sd logical. If `FALSE` (default), each arm's change is standardized by
#'   that arm's own SD and the two standardized changes are subtracted. If `TRUE`, the
#'   difference in mean change is divided by one SD pooled across the two arms. See
#'   Details.
#' @param reverse_mean_change a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function computes a Cohen's d (D) and Hedges' g (G) from the mean change and standard deviation
#' of change scores of two independent groups. Odds ratio (OR) and correlation coefficients (R/Z) are
#' then converted from Cohen's d.
#'
#' Two formulas can be used to obtain the SMD (Morris & DeShon, 2002):
#' \deqn{d_{z} = \frac{mean\_change}{sd\_change}}
#' \deqn{d_{rm} = d_{z} \times \sqrt{2 \times (1 - r\_pre\_post)}}
#' The `"morris_drm"` formula (default, alias `"cooper"`) requires the pre-post
#' correlation; `"morris_dz"` does not. d_rm and d_z are not on the same scale and should
#' not be combined in the same meta-analysis (Morris & DeShon, 2002). Under
#' `"morris_drm"`, the effect size depends directly on the pre-post correlation entered,
#' and 0.8 is assumed when it is missing; if the correlation is unknown, `"morris_dz"`
#' can be used instead. The `"bonett"` and `"morris_dav"` formulas require separate
#' pre/post SDs, so they are not available for mean change data.
#'
#' Internally, this function calls [es_from_means_sd_pre_post()] with:
#' \deqn{mean\_pre\_exp = 0}
#' \deqn{mean\_pre\_sd\_exp = 0}
#' \deqn{mean\_exp = mean\_change\_exp}
#' \deqn{mean\_sd\_exp = mean\_change\_sd\_exp}
#' \deqn{mean\_pre\_nexp = 0}
#' \deqn{mean\_pre\_sd\_nexp = 0}
#' \deqn{mean\_nexp = mean\_change\_nexp}
#' \deqn{mean\_sd\_nexp = mean\_change\_sd\_nexp}
#'
#' To know more about the calculations, see \code{\link{es_from_means_sd_pre_post}} function.
#'
#' The two settings of `pool_sd` estimate the same quantity
#' when the arms' true SDs are equal, as randomization implies at baseline, and differ
#' otherwise; the literature does not agree on which to prefer. `pool_sd = FALSE` is
#' Morris's (2008) \eqn{d_{ppc1}}, from Becker (1988): it makes no assumption about the
#' arms' SDs, and Viechtbauer (see the metafor-project page on Morris, 2008) describes it
#' as the more broadly applicable of the two. `pool_sd = TRUE` is Morris's (2008)
#' \eqn{d_{ppc2}} (his eq. 8-9), which he recommends: it is more efficient, but it
#' assumes that the two arms' true standardizing SDs are equal.
#'
#' @references
#' Becker, B. J. (1988). Synthesizing standardized mean-change measures. British Journal of Mathematical and Statistical Psychology, 41, 257-278.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
#'
#' Cooper, H., Hedges, L.V., & Valentine, J.C. (Eds.). (2019). The handbook of research synthesis and meta-analysis. Russell Sage Foundation.
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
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
  reverse_mean_change[is.na(reverse_mean_change)] <- FALSE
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
#' Convert mean changes and standard errors of two independent groups into standard effect size measures
#'
#' @param mean_change_exp mean change of participants in the experimental/exposed group.
#' @param mean_change_se_exp standard error of the mean change for participants in the experimental/exposed group.
#' @param mean_change_nexp mean change of participants in the non-experimental/non-exposed group.
#' @param mean_change_se_nexp standard error of the mean change for participants in the non-experimental/non-exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. Used only by `"morris_drm"` (alias `"cooper"`, the
#'   default). If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. Used only by `"morris_drm"` (alias `"cooper"`,
#'   the default). If missing, 0.8 is assumed.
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
#' @param pre_post_to_smd formula used to standardize the change: `"cooper"` (default,
#'   an alias of `"morris_drm"`, which uses the pre-post correlation) or `"morris_dz"`
#'   (standardized by the SD of the change; the correlation is not used). See Details.
#' @param pool_sd logical. If `FALSE` (default), each arm's change is standardized by
#'   that arm's own SD and the two standardized changes are subtracted. If `TRUE`, the
#'   difference in mean change is divided by one SD pooled across the two arms. See
#'   Details.
#' @param reverse_mean_change a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function converts the mean change and standard errors of two independent groups into a Cohen's d.
#' The Cohen's d is then converted to other effect size measures.
#'
#' Internally, this function calls [es_from_means_se_pre_post()] with:
#' \deqn{mean\_pre\_exp = 0}
#' \deqn{mean\_pre\_se\_exp = 0}
#' \deqn{mean\_exp = mean\_change\_exp}
#' \deqn{mean\_se\_exp = mean\_change\_se\_exp}
#' \deqn{mean\_pre\_nexp = 0}
#' \deqn{mean\_pre\_se\_nexp = 0}
#' \deqn{mean\_nexp = mean\_change\_nexp}
#' \deqn{mean\_se\_nexp = mean\_change\_se\_nexp}
#'
#' To know more about the calculations, see \code{\link{es_from_means_se_pre_post}} function.
#'
#' The two settings of `pool_sd` estimate the same quantity
#' when the arms' true SDs are equal, as randomization implies at baseline, and differ
#' otherwise; the literature does not agree on which to prefer. `pool_sd = FALSE` is
#' Morris's (2008) \eqn{d_{ppc1}}, from Becker (1988): it makes no assumption about the
#' arms' SDs, and Viechtbauer (see the metafor-project page on Morris, 2008) describes it
#' as the more broadly applicable of the two. `pool_sd = TRUE` is Morris's (2008)
#' \eqn{d_{ppc2}} (his eq. 8-9), which he recommends: it is more efficient, but it
#' assumes that the two arms' true standardizing SDs are equal.
#'
#' @references
#' Becker, B. J. (1988). Synthesizing standardized mean-change measures. British Journal of Mathematical and Statistical Psychology, 41, 257-278.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
#'
#' Cooper, H., Hedges, L.V., & Valentine, J.C. (Eds.). (2019). The handbook of research synthesis and meta-analysis. Russell Sage Foundation.
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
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
                                   reverse_mean_change) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_change_exp", "mean_change_se_exp", "mean_change_nexp",
                          "mean_change_se_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "n_exp", "n_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "pool_sd", "reverse_mean_change"),
                        environment(), "es_from_mean_change_se")
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change[is.na(reverse_mean_change)] <- FALSE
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
#' Convert mean changes and 95% CI of two independent groups into standard effect size measures
#'
#' @param mean_change_exp mean change of participants in the experimental/exposed group.
#' @param mean_change_ci_lo_exp lower bound of the 95% CI around the mean change of the experimental/exposed group.
#' @param mean_change_ci_up_exp upper bound of the 95% CI around the mean change of the experimental/exposed group.
#' @param mean_change_nexp mean change of participants in the non-experimental/non-exposed group.
#' @param mean_change_ci_lo_nexp lower bound of the 95% CI around the mean change of the non-experimental/non-exposed group.
#' @param mean_change_ci_up_nexp upper bound of the 95% CI around the mean change of the non-experimental/non-exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. Used only by `"morris_drm"` (alias `"cooper"`, the
#'   default). If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. Used only by `"morris_drm"` (alias `"cooper"`,
#'   the default). If missing, 0.8 is assumed.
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
#' @param max_asymmetry tolerance, in percent, for the asymmetry of a reported 95% CI
#'   around its mean (default 10). A larger asymmetry raises a warning; the computation is
#'   unchanged.
#' @param pool_sd logical. If `FALSE` (default), each arm's change is standardized by
#'   that arm's own SD and the two standardized changes are subtracted. If `TRUE`, the
#'   difference in mean change is divided by one SD pooled across the two arms. See
#'   Details.
#' @param reverse_mean_change a logical value indicating whether the direction of generated effect sizes should be flipped.
#' @param pre_post_to_smd formula used to standardize the change: `"cooper"` (default,
#'   an alias of `"morris_drm"`, which uses the pre-post correlation) or `"morris_dz"`
#'   (standardized by the SD of the change; the correlation is not used). See Details.
#'
#' @details
#' This function converts the mean change and 95% CI of two independent groups into a Cohen's d.
#' The Cohen's d is then converted to other effect size measures.
#'
#' Internally, this function calls [es_from_means_ci_pre_post()] with:
#' \deqn{mean\_pre\_exp = 0}
#' \deqn{mean\_pre\_ci\_lo\_exp = 0}
#' \deqn{mean\_pre\_ci\_up\_exp = 0}
#'
#' \deqn{mean\_exp = mean\_change\_exp}
#' \deqn{mean\_ci\_lo\_exp = mean\_change\_ci\_lo\_exp}
#' \deqn{mean\_ci\_up\_exp = mean\_change\_ci\_up\_exp}
#'
#' \deqn{mean\_pre\_nexp = 0}
#' \deqn{mean\_pre\_ci\_lo\_nexp = 0}
#' \deqn{mean\_pre\_ci\_up\_nexp = 0}
#'
#' \deqn{mean\_nexp = mean\_change\_nexp}
#' \deqn{mean\_ci\_lo\_nexp = mean\_change\_ci\_lo\_nexp}
#' \deqn{mean\_ci\_up\_nexp = mean\_change\_ci\_up\_nexp}
#'
#' To know more about the calculations, see \code{\link{es_from_means_sd_pre_post}} function.
#'
#' The two settings of `pool_sd` estimate the same quantity
#' when the arms' true SDs are equal, as randomization implies at baseline, and differ
#' otherwise; the literature does not agree on which to prefer. `pool_sd = FALSE` is
#' Morris's (2008) \eqn{d_{ppc1}}, from Becker (1988): it makes no assumption about the
#' arms' SDs, and Viechtbauer (see the metafor-project page on Morris, 2008) describes it
#' as the more broadly applicable of the two. `pool_sd = TRUE` is Morris's (2008)
#' \eqn{d_{ppc2}} (his eq. 8-9), which he recommends: it is more efficient, but it
#' assumes that the two arms' true standardizing SDs are equal.
#'
#' @references
#' Becker, B. J. (1988). Synthesizing standardized mean-change measures. British Journal of Mathematical and Statistical Psychology, 41, 257-278.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
#'
#' Cooper, H., Hedges, L.V., & Valentine, J.C. (Eds.). (2019). The handbook of research synthesis and meta-analysis. Russell Sage Foundation.
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @export es_from_mean_change_ci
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
                                   pool_sd = FALSE, reverse_mean_change) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_change_exp", "mean_change_ci_lo_exp", "mean_change_ci_up_exp",
                          "mean_change_nexp", "mean_change_ci_lo_nexp", "mean_change_ci_up_nexp",
                          "r_pre_post_exp", "r_pre_post_nexp", "n_exp", "n_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "pool_sd",
                          "reverse_mean_change"),
                        environment(), "es_from_mean_change_ci")
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change[is.na(reverse_mean_change)] <- FALSE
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
    max_asymmetry = max_asymmetry,
    reverse_means_pre_post = reverse_mean_change
  )

  es$info_used <- "mean_change_ci"

  return(es)
}


#' Convert mean changes and p-values of two independent groups into standard effect size measures
#'
#' @param mean_change_exp mean change of participants in the experimental/exposed group.
#' @param mean_change_pval_exp p-value of the mean change for participants in the experimental/exposed group.
#' @param mean_change_nexp mean change of participants in the non-experimental/non-exposed group.
#' @param mean_change_pval_nexp p-value of the mean change for participants in the non-experimental/non-exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. Used only by `"morris_drm"` (alias `"cooper"`, the
#'   default). If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. Used only by `"morris_drm"` (alias `"cooper"`,
#'   the default). If missing, 0.8 is assumed.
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
#' @param pool_sd logical. If `FALSE` (default), each arm's change is standardized by
#'   that arm's own SD and the two standardized changes are subtracted. If `TRUE`, the
#'   difference in mean change is divided by one SD pooled across the two arms. See
#'   Details.
#' @param reverse_mean_change a logical value indicating whether the direction of generated effect sizes should be flipped.
#' @param pre_post_to_smd formula used to standardize the change: `"cooper"` (default,
#'   an alias of `"morris_drm"`, which uses the pre-post correlation) or `"morris_dz"`
#'   (standardized by the SD of the change; the correlation is not used). See Details.
#'
#' @details
#' This function converts the mean change and associated p-values of two independent groups into a Cohen's d.
#' The Cohen's d is then converted to other effect size measures.
#'
#' To start, this function estimates the mean change standard errors from the p-values:
#' \deqn{t\_exp <- qt(p = mean\_change\_pval\_exp / 2, df = n\_exp - 1, lower.tail = FALSE)}
#' \deqn{t\_nexp <- qt(p = mean\_change\_pval\_nexp / 2, df = n\_nexp - 1, lower.tail = FALSE)}
#' \deqn{mean\_change\_se\_exp <- |\frac{mean\_change\_exp}{t\_exp}|}
#' \deqn{mean\_change\_se\_nexp <- |\frac{mean\_change\_nexp}{t\_nexp}|}
#'
#' It then calls [es_from_means_se_pre_post()] with:
#' \deqn{mean\_pre\_exp = 0}
#' \deqn{mean\_pre\_se\_exp = 0}
#' \deqn{mean\_exp = mean\_change\_exp}
#' \deqn{mean\_se\_exp = mean\_change\_se\_exp}
#' \deqn{mean\_pre\_nexp = 0}
#' \deqn{mean\_pre\_se\_nexp = 0}
#' \deqn{mean\_nexp = mean\_change\_nexp}
#' \deqn{mean\_se\_nexp = mean\_change\_se\_nexp}
#'
#' To know more about other calculations, see \code{\link{es_from_means_sd_pre_post}} function.
#'
#' The two settings of `pool_sd` estimate the same quantity
#' when the arms' true SDs are equal, as randomization implies at baseline, and differ
#' otherwise; the literature does not agree on which to prefer. `pool_sd = FALSE` is
#' Morris's (2008) \eqn{d_{ppc1}}, from Becker (1988): it makes no assumption about the
#' arms' SDs, and Viechtbauer (see the metafor-project page on Morris, 2008) describes it
#' as the more broadly applicable of the two. `pool_sd = TRUE` is Morris's (2008)
#' \eqn{d_{ppc2}} (his eq. 8-9), which he recommends: it is more efficient, but it
#' assumes that the two arms' true standardizing SDs are equal.
#'
#' @references
#' Becker, B. J. (1988). Synthesizing standardized mean-change measures. British Journal of Mathematical and Statistical Psychology, 41, 257-278.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
#'
#' Cooper, H., Hedges, L.V., & Valentine, J.C. (Eds.). (2019). The handbook of research synthesis and meta-analysis. Russell Sage Foundation.
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @export es_from_mean_change_pval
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
  reverse_mean_change[is.na(reverse_mean_change)] <- FALSE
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
