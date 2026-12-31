################# ADJUSTED MEANS OF TWO GROUPS AT BASELINE AND AT THE END ##############
# The estimated means of a mixed model at two times, all adjusted for the same covariate(s):
# ancova_mean_pre_exp / _nexp for the baseline, ancova_mean_exp / _nexp for the end, with their SEs
# or CIs. The effect is the difference between the two groups in change.
#
#   MD = (end - baseline of the exposed group) - (end - baseline of the non-exposed group)
#
# The SE of an adjusted mean is free of the part of the variance the covariate explains, so
#   SD at each time = SE sqrt(n) / sqrt(1 - R^2)          R = cov_outcome_r
# The unadjusted SDs of the baseline scores, when they are entered, are the baseline SDs, and give
#   1 - R^2 = pooled(SE_baseline^2 n) / pooled(SD_baseline^2)      where cov_outcome_r is blank
# The covariate does not cancel in the SE of the MD, unlike in that of one time point: the
# correlation between the two times is that of the scores, not that of the residuals of the model.
# The means, these SDs and r_pre_post then go to es_from_means_sd_pre_post(), with one SD pooled
# over the two groups (the SEs come from one model) and its published variances.

#' The two routes of the adjusted means at both times, as their rows' info_used
#' @noRd
.ancova_pre_post_routes <- function() c("ancova_means_se_pre_post", "ancova_means_ci_pre_post")

#' 1 - R^2 of an adjusted baseline: from the correlation, else from the unadjusted baseline SDs
#'
#' @param r the correlation with the covariate(s), NA where it is blank
#' @param se_e,se_n standard errors of the adjusted baseline means
#' @param sd_e,sd_n unadjusted SDs of the baseline scores
#' @return the proportion of the variance the covariate leaves, NA where neither gives it. The SE of
#'   a model above the raw one, by rounding or chance, reads as a covariate that explains nothing
#' @noRd
.ancova_pre_residual <- function(r, se_e, se_n, sd_e, sd_n, n_exp, n_nexp) {
  raw <- .crude_sd_pooled(n_exp, n_nexp, sd_e, sd_n)^2
  res <- .crude_sd_pooled(n_exp, n_nexp, .positive_or_na(se_e) * sqrt(n_exp), .positive_or_na(se_n) * sqrt(n_nexp))^2
  ifelse(!is.na(r), 1 - r^2, pmin(1, res / raw))
}

#' Convert the adjusted means at baseline and at the end, and their standard errors, of two groups
#'
#' @param ancova_mean_pre_exp Adjusted mean of the exposed group at baseline
#' @param ancova_mean_exp Adjusted mean of the exposed group at the end
#' @param ancova_mean_pre_se_exp Standard error of the adjusted baseline mean of the exposed group
#' @param ancova_mean_se_exp Standard error of the adjusted end mean of the exposed group
#' @param ancova_mean_pre_nexp Adjusted mean of the non-exposed group at baseline
#' @param ancova_mean_nexp Adjusted mean of the non-exposed group at the end
#' @param ancova_mean_pre_se_nexp Standard error of the adjusted baseline mean of the non-exposed
#'   group
#' @param ancova_mean_se_nexp Standard error of the adjusted end mean of the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param cov_outcome_r Correlation between the outcome and the covariates within the groups (the
#'   multiple correlation when the model has several covariates). It is not needed beside
#'   `mean_pre_sd_exp` and `mean_pre_sd_nexp`
#' @param r_pre_post_exp Pre-post correlation of the scores in the exposed group (0.8 when missing)
#' @param r_pre_post_nexp Pre-post correlation of the scores in the non-exposed group (0.8 when
#'   missing)
#' @param mean_pre_sd_exp Unadjusted standard deviation of the exposed group at baseline (optional)
#' @param mean_pre_sd_nexp Unadjusted standard deviation of the non-exposed group at baseline
#'   (optional)
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#' @param pre_post_to_smd Standardizer of the difference in change: `"bonett"` (the default, the SD
#'   of the baseline), `"morris_drm"`, `"morris_dz"` or `"morris_dav"` (see
#'   [es_from_means_sd_pre_post()])
#' @param reverse_ancova_means If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' A mixed model often gives the estimated mean of each group before and after the treatment, both
#' adjusted for the same covariate (age, IQ). The function returns the difference between the two
#' groups in change:
#' \deqn{md = (ancova\_mean\_exp - ancova\_mean\_pre\_exp) - (ancova\_mean\_nexp - ancova\_mean\_pre\_nexp)}
#'
#' The standard error of an adjusted mean leaves out what the covariate explains, so each one gives
#' the SD of the scores as
#' \deqn{sd = \frac{ancova\_mean\_se * \sqrt{n}}{\sqrt{1 - cov\_outcome\_r^2}}}
#'
#' When the unadjusted SDs of the two groups at baseline are given, they are the baseline SDs. They
#' also give the correlation with the covariate where `cov_outcome_r` is missing, since the SDs
#' and the standard errors of the baseline differ by what the covariate explains.
#'
#' The four means, these SDs and the pre-post correlations then go through
#' [es_from_means_sd_pre_post()], with one SD pooled over the two groups (`pool_sd = TRUE`), because
#' the standard errors come from one model. Its standard errors are used unchanged.
#'
#' Without `cov_outcome_r` and without the unadjusted baseline SDs, the function returns no effect
#' size.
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
#'  \code{required input data} \tab See 'Adjusted: Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Bonett, D. G. (2008). Confidence intervals for standardized linear contrasts of means. Psychological Methods, 13(2), 99-109.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386.
#'
#' @seealso [es_from_ancova_means_se()] for the adjusted means at the end only
#'
#' @export es_from_ancova_means_se_pre_post
#'
#' @md
#'
#' @examples
#' es_from_ancova_means_se_pre_post(
#'   ancova_mean_pre_exp = 48.2, ancova_mean_exp = 39.1,
#'   ancova_mean_pre_se_exp = 1.4, ancova_mean_se_exp = 1.6,
#'   ancova_mean_pre_nexp = 47.5, ancova_mean_nexp = 43.9,
#'   ancova_mean_pre_se_nexp = 1.5, ancova_mean_se_nexp = 1.6,
#'   n_exp = 40, n_nexp = 38, cov_outcome_r = 0.5,
#'   r_pre_post_exp = 0.7, r_pre_post_nexp = 0.7
#' )
es_from_ancova_means_se_pre_post <- function(ancova_mean_pre_exp, ancova_mean_exp,
                                             ancova_mean_pre_se_exp, ancova_mean_se_exp,
                                             ancova_mean_pre_nexp, ancova_mean_nexp,
                                             ancova_mean_pre_se_nexp, ancova_mean_se_nexp,
                                             n_exp, n_nexp, cov_outcome_r,
                                             r_pre_post_exp, r_pre_post_nexp,
                                             mean_pre_sd_exp, mean_pre_sd_nexp,
                                             smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                             pre_post_to_smd = "bonett", reverse_ancova_means) {
  num <- c("ancova_mean_pre_exp", "ancova_mean_exp", "ancova_mean_pre_se_exp", "ancova_mean_se_exp",
           "ancova_mean_pre_nexp", "ancova_mean_nexp", "ancova_mean_pre_se_nexp", "ancova_mean_se_nexp",
           "n_exp", "n_nexp", "cov_outcome_r", "r_pre_post_exp", "r_pre_post_nexp", "mean_pre_sd_exp",
           "mean_pre_sd_nexp")
  if (.numeric_inputs(num, environment(), "es_from_ancova_means_se_pre_post")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (missing(n_exp)) n_exp <- NA_real_
  if (missing(n_nexp)) n_nexp <- NA_real_
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  if (missing(mean_pre_sd_exp)) mean_pre_sd_exp <- NA_real_
  if (missing(mean_pre_sd_nexp)) mean_pre_sd_nexp <- NA_real_
  if (missing(r_pre_post_exp)) r_pre_post_exp <- NA_real_
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- NA_real_
  if (missing(reverse_ancova_means)) reverse_ancova_means <- FALSE
  n_exp <- .size_or_na(n_exp); n_nexp <- .size_or_na(n_nexp)
  .recycle_present_args(c(num, "smd_to_cor", "smd_var", "pre_post_to_smd", "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_se_pre_post")
  reverse_ancova_means <- .read_flag_argument(reverse_ancova_means, "reverse_ancova_means",
                                              "es_from_ancova_means_se_pre_post")
  cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8

  se0e <- .positive_or_na(ancova_mean_pre_se_exp); se1e <- .positive_or_na(ancova_mean_se_exp)
  se0n <- .positive_or_na(ancova_mean_pre_se_nexp); se1n <- .positive_or_na(ancova_mean_se_nexp)
  raw_e <- .positive_or_na(mean_pre_sd_exp); raw_n <- .positive_or_na(mean_pre_sd_nexp)
  # one unadjusted SD alone describes one group: it is not read
  raw <- !is.na(raw_e) & !is.na(raw_n)
  raw_e[!raw] <- NA_real_; raw_n[!raw] <- NA_real_
  left <- .ancova_pre_residual(cov_outcome_r, se0e, se0n, raw_e, raw_n, n_exp, n_nexp)
  sd_of <- function(se, n) se * sqrt(n) / sqrt(left)
  # (the four standard errors are needed even where the unadjusted SDs replace the baseline ones)
  all4 <- !is.na(se0e) & !is.na(se1e) & !is.na(se0n) & !is.na(se1n)

  es <- es_from_means_sd_pre_post(
    mean_pre_exp = ancova_mean_pre_exp, mean_exp = ancova_mean_exp,
    mean_pre_sd_exp = ifelse(!all4, NA_real_, ifelse(raw, raw_e, sd_of(se0e, n_exp))),
    mean_sd_exp = ifelse(all4, sd_of(se1e, n_exp), NA_real_),
    mean_pre_nexp = ancova_mean_pre_nexp, mean_nexp = ancova_mean_nexp,
    mean_pre_sd_nexp = ifelse(!all4, NA_real_, ifelse(raw, raw_n, sd_of(se0n, n_nexp))),
    mean_sd_nexp = ifelse(all4, sd_of(se1n, n_nexp), NA_real_),
    n_exp = n_exp, n_nexp = n_nexp, r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd, pool_sd = TRUE,
    reverse_means_pre_post = reverse_ancova_means
  )
  # the difference and its SE need no group size when the correlation with the covariate is known
  arm <- function(a, b, r) a^2 + b^2 - .pre_post_cross(.guard_r_pre_post(r), a, b)
  v <- (arm(se0e, se1e, r_pre_post_exp) + arm(se0n, se1n, r_pre_post_nexp)) / (1 - cov_outcome_r^2)
  md <- (ancova_mean_exp - ancova_mean_pre_exp) - (ancova_mean_nexp - ancova_mean_pre_nexp)
  es <- .md_from_reported_se(es, ifelse(reverse_ancova_means, -md, md), sqrt(ifelse(v > 0, v, NA_real_)),
                             use = is.na(n_exp) | is.na(n_nexp))
  # a difference without a standard error, or the reverse, is no estimate
  gone <- is.na(es$md) | is.na(es$md_se)
  for (k in c("md", "md_se", "md_ci_lo", "md_ci_up")) es[[k]][gone] <- NA_real_

  es$info_used <- "ancova_means_se_pre_post"
  es
}

#' Convert the adjusted means at baseline and at the end, and their 95% CIs, of two groups
#'
#' @inheritParams es_from_ancova_means_se_pre_post
#' @param ancova_mean_pre_ci_lo_exp Lower bound of the 95% CI of the adjusted baseline mean of the
#'   exposed group
#' @param ancova_mean_pre_ci_up_exp Upper bound of the 95% CI of the adjusted baseline mean of the
#'   exposed group
#' @param ancova_mean_ci_lo_exp Lower bound of the 95% CI of the adjusted end mean of the exposed
#'   group
#' @param ancova_mean_ci_up_exp Upper bound of the 95% CI of the adjusted end mean of the exposed
#'   group
#' @param ancova_mean_pre_ci_lo_nexp Lower bound of the 95% CI of the adjusted baseline mean of the
#'   non-exposed group
#' @param ancova_mean_pre_ci_up_nexp Upper bound of the 95% CI of the adjusted baseline mean of the
#'   non-exposed group
#' @param ancova_mean_ci_lo_nexp Lower bound of the 95% CI of the adjusted end mean of the
#'   non-exposed group
#' @param ancova_mean_ci_up_nexp Upper bound of the 95% CI of the adjusted end mean of the
#'   non-exposed group
#' @param n_cov_ancova Number of covariates in the model, 0 when missing
#' @param ci_level Confidence level, in percent, of the intervals entered when they are not 95%
#'   ones (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of each adjusted mean into a standard error, as
#' [es_from_ancova_means_ci()] does for the means at the end
#' \deqn{se = \frac{ci\_up - ci\_lo}{2 * qt(0.975, df = n\_exp + n\_nexp - 2 - n\_cov\_ancova)}}
#'
#' It then computes the effect sizes as [es_from_ancova_means_se_pre_post()], whose page gives the
#' formulas.
#'
#' @inherit es_from_ancova_means_se_pre_post return references
#'
#' @export es_from_ancova_means_ci_pre_post
#'
#' @md
#'
#' @examples
#' es_from_ancova_means_ci_pre_post(
#'   ancova_mean_pre_exp = 48.2, ancova_mean_exp = 39.1,
#'   ancova_mean_pre_ci_lo_exp = 45.4, ancova_mean_pre_ci_up_exp = 51.0,
#'   ancova_mean_ci_lo_exp = 35.9, ancova_mean_ci_up_exp = 42.3,
#'   ancova_mean_pre_nexp = 47.5, ancova_mean_nexp = 43.9,
#'   ancova_mean_pre_ci_lo_nexp = 44.5, ancova_mean_pre_ci_up_nexp = 50.5,
#'   ancova_mean_ci_lo_nexp = 40.7, ancova_mean_ci_up_nexp = 47.1,
#'   n_exp = 40, n_nexp = 38, cov_outcome_r = 0.5, n_cov_ancova = 1,
#'   r_pre_post_exp = 0.7, r_pre_post_nexp = 0.7
#' )
es_from_ancova_means_ci_pre_post <- function(ancova_mean_pre_exp, ancova_mean_exp,
                                             ancova_mean_pre_ci_lo_exp, ancova_mean_pre_ci_up_exp,
                                             ancova_mean_ci_lo_exp, ancova_mean_ci_up_exp,
                                             ancova_mean_pre_nexp, ancova_mean_nexp,
                                             ancova_mean_pre_ci_lo_nexp, ancova_mean_pre_ci_up_nexp,
                                             ancova_mean_ci_lo_nexp, ancova_mean_ci_up_nexp,
                                             n_exp, n_nexp, cov_outcome_r, n_cov_ancova,
                                             r_pre_post_exp, r_pre_post_nexp,
                                             mean_pre_sd_exp, mean_pre_sd_nexp,
                                             smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                             pre_post_to_smd = "bonett", reverse_ancova_means,
                                             ci_level = 95) {
  num <- c("ancova_mean_pre_exp", "ancova_mean_exp", "ancova_mean_pre_ci_lo_exp", "ancova_mean_pre_ci_up_exp",
           "ancova_mean_ci_lo_exp", "ancova_mean_ci_up_exp", "ancova_mean_pre_nexp", "ancova_mean_nexp",
           "ancova_mean_pre_ci_lo_nexp", "ancova_mean_pre_ci_up_nexp", "ancova_mean_ci_lo_nexp",
           "ancova_mean_ci_up_nexp", "n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova", "r_pre_post_exp",
           "r_pre_post_nexp", "mean_pre_sd_exp", "mean_pre_sd_nexp")
  if (.numeric_inputs(num, environment(), "es_from_ancova_means_ci_pre_post")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  if (missing(mean_pre_sd_exp)) mean_pre_sd_exp <- NA_real_
  if (missing(mean_pre_sd_nexp)) mean_pre_sd_nexp <- NA_real_
  if (missing(r_pre_post_exp)) r_pre_post_exp <- NA_real_
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- NA_real_
  if (missing(reverse_ancova_means)) reverse_ancova_means <- FALSE
  if (missing(n_cov_ancova)) n_cov_ancova <- 0
  n_cov_ancova[is.na(n_cov_ancova)] <- 0
  n_exp <- .size_or_na(n_exp); n_nexp <- .size_or_na(n_nexp)
  .recycle_present_args(c(num, "smd_to_cor", "smd_var", "pre_post_to_smd", "reverse_ancova_means", "ci_level"),
                        environment(), "es_from_ancova_means_ci_pre_post")
  reverse_ancova_means <- .read_flag_argument(reverse_ancova_means, "reverse_ancova_means",
                                              "es_from_ancova_means_ci_pre_post")
  q_ci <- suppressWarnings(stats::qt(.ci_p(ci_level), n_exp + n_nexp - 2 - .q_or_na(n_cov_ancova)))
  se <- function(lo, up) .ci_width(lo, up) / (2 * q_ci)

  es <- es_from_ancova_means_se_pre_post(
    ancova_mean_pre_exp = ancova_mean_pre_exp, ancova_mean_exp = ancova_mean_exp,
    ancova_mean_pre_se_exp = se(ancova_mean_pre_ci_lo_exp, ancova_mean_pre_ci_up_exp),
    ancova_mean_se_exp = se(ancova_mean_ci_lo_exp, ancova_mean_ci_up_exp),
    ancova_mean_pre_nexp = ancova_mean_pre_nexp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_pre_se_nexp = se(ancova_mean_pre_ci_lo_nexp, ancova_mean_pre_ci_up_nexp),
    ancova_mean_se_nexp = se(ancova_mean_ci_lo_nexp, ancova_mean_ci_up_nexp),
    n_exp = n_exp, n_nexp = n_nexp, cov_outcome_r = cov_outcome_r, r_pre_post_exp = r_pre_post_exp,
    r_pre_post_nexp = r_pre_post_nexp, mean_pre_sd_exp = mean_pre_sd_exp, mean_pre_sd_nexp = mean_pre_sd_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse_ancova_means = reverse_ancova_means
  )
  es$info_used <- "ancova_means_ci_pre_post"
  es
}
