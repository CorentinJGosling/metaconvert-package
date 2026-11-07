#' Convert pre-post means and standard deviations of two independent groups into several effect size measures
#'
#' @param mean_pre_exp mean of the experimental/exposed group at baseline
#' @param mean_exp mean of the experimental/exposed group at follow up
#' @param mean_pre_sd_exp standard deviation of the experimental/exposed group at baseline
#' @param mean_sd_exp standard deviation of the experimental/exposed group at follow up
#' @param mean_pre_nexp mean of the non-experimental/non-exposed group at baseline
#' @param mean_nexp mean of the non-experimental/non-exposed group at follow up
#' @param mean_pre_sd_nexp standard deviation of the non-experimental/non-exposed group at baseline
#' @param mean_sd_nexp standard deviation of the non-experimental/non-exposed group at follow up
#' @param n_exp number of participants in the experimental/exposed group
#' @param n_nexp number of participants in the non-experimental/non-exposed group
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. If missing, 0.8 is assumed.
#' @param pre_post_to_smd formula used to standardize the pre-post change: `"bonett"`
#'   (default), `"morris_drm"` (alias `"cooper"`), `"morris_dz"` or `"morris_dav"`.
#'   See Details.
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
#' @param reverse_means_pre_post a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function converts pre-post means of two independent groups into a Cohen's d (D) and Hedges' g (G).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' Four approaches can be used to compute the Cohen's d.
#'
#' In these approaches, the standard deviation of the difference within each group first needs to be obtained:
#' \deqn{adj\_exp = 2*r\_pre\_post\_exp*mean\_pre\_sd\_exp*mean\_sd\_exp}
#' \deqn{sd\_change\_exp = \sqrt{mean\_pre\_sd\_exp^2 + mean\_sd\_exp^2 - adj\_exp}}
#' \deqn{adj\_nexp = 2*r\_pre\_post\_nexp*mean\_pre\_sd\_nexp*mean\_sd\_nexp}
#' \deqn{sd\_change\_nexp = \sqrt{mean\_pre\_sd\_nexp^2 + mean\_sd\_nexp^2 - adj\_nexp}}
#'
#' 1. In the approach described by Bonett (\code{pre_post_to_smd = "bonett"}), one Cohen's d per group is obtained by
#' standardizing the pre-post mean difference by the standard deviation at baseline (Bonett, 2008):
#' \deqn{cohen\_d\_exp = \frac{mean\_exp - mean\_pre\_exp}{mean\_pre\_sd\_exp}}
#' \deqn{cohen\_d\_nexp = \frac{mean\_nexp - mean\_pre\_nexp}{mean\_pre\_sd\_nexp}}
#'
#' 2. In the approach described by Cooper (\code{pre_post_to_smd = "cooper"} or \code{"morris_drm"}), the following
#' formulas are used (Cooper et al., 2019; Morris & DeShon, 2002):
#' \deqn{cohen\_d\_exp = \frac{mean\_exp - mean\_pre\_exp}{sd\_change\_exp} * \sqrt{2 * (1 - r\_pre\_post\_exp)}}
#' \deqn{cohen\_d\_nexp = \frac{mean\_nexp - mean\_pre\_nexp}{sd\_change\_nexp} * \sqrt{2 * (1 - r\_pre\_post\_nexp)}}
#'
#' 3. In the approach described by Morris & DeShon (\code{pre_post_to_smd = "morris_dz"}), the pre-post mean difference
#' is standardized by the standard deviation of the change (Morris & DeShon, 2002):
#' \deqn{cohen\_d\_exp = \frac{mean\_exp - mean\_pre\_exp}{sd\_change\_exp}}
#' \deqn{cohen\_d\_nexp = \frac{mean\_nexp - mean\_pre\_nexp}{sd\_change\_nexp}}
#'
#' 4. In the approach described by Morris (\code{pre_post_to_smd = "morris_dav"}), the pre-post mean
#' difference is standardized by the average of the baseline and follow up SDs (Morris, 2008).
#' Morris (2008, p. 384) advised against this standardizer because he did not know its sampling
#' variance; the variance used here is the heteroscedasticity-robust form of Bonett (2008, eq. 10/19):
#' \deqn{cohen\_d\_exp = \frac{mean\_exp - mean\_pre\_exp}{\sqrt{(mean\_pre\_sd\_exp^2 + mean\_sd\_exp^2)/2}}}
#' \deqn{cohen\_d\_nexp = \frac{mean\_nexp - mean\_pre\_nexp}{\sqrt{(mean\_pre\_sd\_nexp^2 + mean\_sd\_nexp^2)/2}}}
#'
#' Last, the two within-group Cohen's d (change from baseline to follow-up) are combined into one Cohen's d:
#' \deqn{cohen\_d = d\_exp - d\_nexp}
#' \deqn{cohen\_d\_se = \sqrt{cohen\_d\_se\_exp^2 + cohen\_d\_se\_nexp^2}}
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
#' With `pre_post_to_smd = "bonett"`, `pool_sd = TRUE` pools only the baseline SD. The
#' leading term of the sampling variance is then
#' \eqn{(SD_{change,exp}^2/n_{exp} + SD_{change,nexp}^2/n_{nexp})/SD_{baseline,pooled}^2},
#' so the two arms may differ in change variance and in size. The point estimate and the
#' selected small-sample variance convention are unaffected.
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d()].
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
#'  \code{required input data} \tab See 'Paired: pre-post means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Becker, B. J. (1988). Synthesizing standardized mean-change measures. British Journal of Mathematical and Statistical Psychology, 41, 257-278.
#'
#' Bonett, D. G. (2008). Confidence intervals for standardized linear contrasts of means. Psychological Methods, 13(2), 99-109.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
#'
#' Cooper, H., Hedges, L.V., & Valentine, J.C. (Eds.). (2019). The handbook of research synthesis and meta-analysis. Russell Sage Foundation.
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @export es_from_means_sd_pre_post
#'
#' @md
#'
#' @examples
#' es_from_means_sd_pre_post(
#'   n_exp = 36, n_nexp = 35,
#'   mean_pre_exp = 98, mean_exp = 102,
#'   mean_pre_sd_exp = 16, mean_sd_exp = 17,
#'   mean_pre_nexp = 96, mean_nexp = 102,
#'   mean_pre_sd_nexp = 14, mean_sd_nexp = 15,
#'   r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8
#' )
es_from_means_sd_pre_post <- function(mean_pre_exp, mean_exp, mean_pre_sd_exp, mean_sd_exp,
                                      mean_pre_nexp, mean_nexp, mean_pre_sd_nexp, mean_sd_nexp,
                                      n_exp, n_nexp, r_pre_post_exp, r_pre_post_nexp,
                                      smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                      pre_post_to_smd = "bonett",
                                      pool_sd = FALSE,
                                      reverse_means_pre_post) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # The per-row method arguments are recycled with the data: a pre_post_to_smd or
  # smd_var of a length other than 1 or the row count went into data.frame() below,
  # which recycles any divisor of the row count without a word (audit 2026-11-02b A-05).
  .recycle_present_args(c("mean_pre_exp", "mean_exp", "mean_pre_sd_exp", "mean_sd_exp",
                          "mean_pre_nexp", "mean_nexp", "mean_pre_sd_nexp", "mean_sd_nexp",
                          "n_exp", "n_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "pool_sd",
                          "reverse_means_pre_post"),
                        environment(), "es_from_means_sd_pre_post")
  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("bonett", "morris_drm", "morris_dz", "morris_dav"),
    context = "pre_post_means",
    func_name = "es_from_means_sd_pre_post"
  )

  if (missing(reverse_means_pre_post)) reverse_means_pre_post <- rep(FALSE, length(mean_pre_exp))
  reverse_means_pre_post[is.na(reverse_means_pre_post)] <- FALSE
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8
  # Every accumulator below and the ifelse() sign flips are sized from
  # length(mean_pre_exp), so a scalar first argument beside vector siblings collapsed
  # d/g/md onto row 1 on every row while the SEs stayed per-row (inherited by the
  # mean-change wrappers, which pass rep(0, length(mean_change_exp))). Recycle first.
  n_row <- .n_rows(mean_pre_exp, mean_exp, mean_pre_sd_exp, mean_sd_exp,
                   mean_pre_nexp, mean_nexp, mean_pre_sd_nexp, mean_sd_nexp,
                   n_exp, n_nexp, r_pre_post_exp, r_pre_post_nexp, reverse_means_pre_post)
  .a <- .recycle_rows(list(
    mean_pre_exp = mean_pre_exp, mean_exp = mean_exp, mean_pre_sd_exp = mean_pre_sd_exp,
    mean_sd_exp = mean_sd_exp, mean_pre_nexp = mean_pre_nexp, mean_nexp = mean_nexp,
    mean_pre_sd_nexp = mean_pre_sd_nexp, mean_sd_nexp = mean_sd_nexp, n_exp = n_exp,
    n_nexp = n_nexp, r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    reverse_means_pre_post = reverse_means_pre_post), n_row, "es_from_means_sd_pre_post")
  list2env(.a, environment())
  # An SD that is negative or not finite is impossible and is read as missing BEFORE the
  # row is found eligible: under 'bonett' the endpoint SD enters the variance only, so
  # mean_sd_exp = -4 or Inf gave d, g, r and the log OR (without a standard error) where
  # an SD left blank gives nothing (audit 2026-11-07, mM-05). Zero is kept: the
  # mean-change routes call this function with both baseline SDs set to 0.
  mean_pre_sd_exp <- .nonneg_or_na(mean_pre_sd_exp)
  mean_sd_exp <- .nonneg_or_na(mean_sd_exp)
  mean_pre_sd_nexp <- .nonneg_or_na(mean_pre_sd_nexp)
  mean_sd_nexp <- .nonneg_or_na(mean_sd_nexp)

  g <- g_se <- g_ci_lo <- g_ci_up <-
    d <- d_se <- d_ci_lo <- d_ci_up <- rep(NA, length(mean_pre_exp))

  nn_miss <- which(!is.na(mean_pre_exp) & !is.na(mean_pre_sd_exp) &
    !is.na(mean_pre_nexp) & !is.na(mean_pre_sd_nexp) &
    !is.na(mean_exp) & !is.na(mean_sd_exp) &
    !is.na(mean_nexp) & !is.na(mean_sd_nexp) &
    !is.na(r_pre_post_exp) & !is.na(r_pre_post_nexp) &
    !is.na(n_exp) & !is.na(n_nexp))

  dat_smd_pre_post <- data.frame(
    mean_pre_exp = mean_pre_exp, mean_pre_sd_exp = mean_pre_sd_exp,
    mean_exp = mean_exp, mean_sd_exp = mean_sd_exp,
    mean_pre_nexp = mean_pre_nexp, mean_pre_sd_nexp = mean_pre_sd_nexp,
    mean_nexp = mean_nexp, mean_sd_nexp = mean_sd_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    pre_post_to_smd = pre_post_to_smd,
    pool_sd = pool_sd,
    smd_var = .normalize_smd_var(smd_var)
  )
  if (length(nn_miss) != 0) {
    smd_pp <- t(mapply(.pre_post_to_smd,
      mean_pre_exp = dat_smd_pre_post$mean_pre_exp[nn_miss],
      mean_pre_sd_exp = dat_smd_pre_post$mean_pre_sd_exp[nn_miss],
      mean_exp = dat_smd_pre_post$mean_exp[nn_miss],
      mean_sd_exp = dat_smd_pre_post$mean_sd_exp[nn_miss],
      mean_pre_nexp = dat_smd_pre_post$mean_pre_nexp[nn_miss],
      mean_pre_sd_nexp = dat_smd_pre_post$mean_pre_sd_nexp[nn_miss],
      mean_nexp = dat_smd_pre_post$mean_nexp[nn_miss],
      mean_sd_nexp = dat_smd_pre_post$mean_sd_nexp[nn_miss],
      n_exp = dat_smd_pre_post$n_exp[nn_miss],
      n_nexp = dat_smd_pre_post$n_nexp[nn_miss],
      r_pre_post_exp = dat_smd_pre_post$r_pre_post_exp[nn_miss],
      r_pre_post_nexp = dat_smd_pre_post$r_pre_post_nexp[nn_miss],
      pre_post_to_smd = dat_smd_pre_post$pre_post_to_smd[nn_miss],
      pool_sd = dat_smd_pre_post$pool_sd[nn_miss],
      smd_var = dat_smd_pre_post$smd_var[nn_miss]
    ))

    d[nn_miss] <- smd_pp[, 1]
    d_se[nn_miss] <- sqrt(smd_pp[, 2])
    d_ci_lo[nn_miss] <- smd_pp[, 3]
    d_ci_up[nn_miss] <- smd_pp[, 4]
    g[nn_miss] <- smd_pp[, 5]
    g_se[nn_miss] <- sqrt(smd_pp[, 6])
    g_ci_lo[nn_miss] <- smd_pp[, 7]
    g_ci_up[nn_miss] <- smd_pp[, 8]
  }

  es <- .es_from_d(
    d = d, d_se = d_se, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_means_pre_post
  )

  # d/g CIs from .pre_post_to_smd
  es$d <- ifelse(reverse_means_pre_post, -d, d)
  es$d_se <- d_se
  es$d_ci_lo <- ifelse(reverse_means_pre_post, -d_ci_up, d_ci_lo)
  es$d_ci_up <- ifelse(reverse_means_pre_post, -d_ci_lo, d_ci_up)

  es$g <- ifelse(reverse_means_pre_post, -g, g)
  es$g_se <- g_se
  es$g_ci_lo <- ifelse(reverse_means_pre_post, -g_ci_up, g_ci_lo)
  es$g_ci_up <- ifelse(reverse_means_pre_post, -g_ci_lo, g_ci_up)
  es <- .blank_unsupported_se(es, !is.na(d) & is.na(d_se))

  # The md arithmetic sits outside the SMD kernel, so it needs the kernel's own SD
  # predicate applied here: a negative SD flips the sign of the -2*r*sd_pre*sd_post
  # cross term and yields a positive, plausible md_se that is up to 2.2x too large,
  # while d/g are already NA'd. Zero is kept, because the mean-change wrappers zero
  # both pre slots by construction (R/internal_guards.R).
  md_sd_pre_exp <- .nonneg_or_na(mean_pre_sd_exp)
  md_sd_exp <- .nonneg_or_na(mean_sd_exp)
  md_sd_pre_nexp <- .nonneg_or_na(mean_pre_sd_nexp)
  md_sd_nexp <- .nonneg_or_na(mean_sd_nexp)

  md_exp <- mean_exp - mean_pre_exp
  # the guarded r and the zero-aware cross term, as the SMD kernel: an impossible r
  # gave d_se = NA beside a finite, wrong md_se (AUDIT-2026-09-07)
  md_var_exp <- (md_sd_pre_exp^2 + md_sd_exp^2 -
    .pre_post_cross(.guard_r_pre_post(r_pre_post_exp), md_sd_pre_exp, md_sd_exp)) / n_exp

  md_nexp <- mean_nexp - mean_pre_nexp
  md_var_nexp <- (md_sd_pre_nexp^2 + md_sd_nexp^2 -
    .pre_post_cross(.guard_r_pre_post(r_pre_post_nexp), md_sd_pre_nexp, md_sd_nexp)) / n_nexp

  es$md <- ifelse(reverse_means_pre_post, md_nexp - md_exp, md_exp - md_nexp)
  # An arm of one participant has no SD, so its change variance does not exist: the SMD
  # kernel already refuses such an arm (n >= 2 per arm), and md_se was computed from the
  # SD of a single participant beside d = NA (audit 2026-11-02b A-02). md itself is kept.
  n_ok <- is.finite(n_exp) & n_exp >= 2 & is.finite(n_nexp) & n_nexp >= 2
  df_md <- ifelse(n_ok, n_exp + n_nexp - 2, NA_real_)
  es$md_se <- ifelse(n_ok, sqrt(md_var_exp + md_var_nexp), NA_real_)
  es$md_ci_lo <- es$md - es$md_se * qt(.975, df_md)
  es$md_ci_up <- es$md + es$md_se * qt(.975, df_md)

  es$info_used <- "means_sd_pre_post"

  return(es)
}

#' Convert pre-post means and standard errors of two independent groups into several effect size measures
#'
#' @param mean_pre_exp mean of the experimental/exposed group at baseline
#' @param mean_pre_se_exp standard error of the experimental/exposed group at baseline
#' @param mean_exp mean of the experimental/exposed group at follow up
#' @param mean_se_exp standard error of the experimental/exposed group at follow up
#' @param mean_pre_nexp mean of the non-experimental/non-exposed group at baseline
#' @param mean_pre_se_nexp standard error of the non-experimental/non-exposed group at baseline
#' @param mean_nexp mean of the non-experimental/non-exposed group at follow up
#' @param mean_se_nexp standard error of the non-experimental/non-exposed group at follow up
#' @param n_exp number of participants in the experimental/exposed group
#' @param n_nexp number of participants in the non-experimental/non-exposed group
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. If missing, 0.8 is assumed.
#' @param pre_post_to_smd formula used to standardize the pre-post change: `"bonett"`
#'   (default), `"morris_drm"` (alias `"cooper"`), `"morris_dz"` or `"morris_dav"`.
#'   See Details.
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
#' @param reverse_means_pre_post a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function converts the pre/post standard errors of two independent groups into standard deviations (Section 6.5.2.2 in the Cochrane Handbook).
#' \deqn{mean\_pre\_sd\_exp = mean\_pre\_se\_exp * \sqrt{n\_exp}}
#' \deqn{mean\_pre\_sd\_nexp = mean\_pre\_se\_nexp * \sqrt{n\_nexp}}
#' \deqn{mean\_sd\_exp = mean\_se\_exp * \sqrt{n\_exp}}
#' \deqn{mean\_sd\_nexp = mean\_se\_nexp * \sqrt{n\_nexp}}
#'
#' Then, calculations of the \code{\link{es_from_means_sd_pre_post}()} are applied.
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
#' With `pre_post_to_smd = "bonett"`, `pool_sd = TRUE` pools only the baseline SD. The
#' leading term of the sampling variance is then
#' \eqn{(SD_{change,exp}^2/n_{exp} + SD_{change,nexp}^2/n_{nexp})/SD_{baseline,pooled}^2},
#' so the two arms may differ in change variance and in size. The point estimate and the
#' selected small-sample variance convention are unaffected.
#'
#' @references
#' Becker, B. J. (1988). Synthesizing standardized mean-change measures. British Journal of Mathematical and Statistical Psychology, 41, 257-278.
#'
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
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
#'  \code{required input data} \tab See 'Paired: pre-post means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_means_se_pre_post
#'
#' @md
#'
#' @examples
#' es_from_means_se_pre_post(
#'   n_exp = 36, n_nexp = 35,
#'   mean_pre_exp = 98, mean_exp = 102,
#'   mean_pre_se_exp = 2.67, mean_se_exp = 2.83,
#'   mean_pre_nexp = 96, mean_nexp = 102,
#'   mean_pre_se_nexp = 2.37, mean_se_nexp = 2.54,
#'   r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8
#' )
es_from_means_se_pre_post <- function(mean_pre_exp, mean_exp, mean_pre_se_exp, mean_se_exp,
                                      mean_pre_nexp, mean_nexp, mean_pre_se_nexp, mean_se_nexp,
                                      n_exp, n_nexp, r_pre_post_exp, r_pre_post_nexp,
                                      smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                      pre_post_to_smd = "bonett",
                                      pool_sd = FALSE,
                                      reverse_means_pre_post) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_pre_exp", "mean_exp", "mean_pre_se_exp", "mean_se_exp",
                          "mean_pre_nexp", "mean_nexp", "mean_pre_se_nexp", "mean_se_nexp",
                          "n_exp", "n_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "pool_sd",
                          "reverse_means_pre_post"),
                        environment(), "es_from_means_se_pre_post")
  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("bonett", "morris_drm", "morris_dz", "morris_dav"),
    context = "pre_post_means",
    func_name = "es_from_means_se_pre_post"
  )


  if (missing(reverse_means_pre_post)) reverse_means_pre_post <- rep(FALSE, length(mean_pre_exp))
  reverse_means_pre_post[is.na(reverse_means_pre_post)] <- FALSE
  if (length(reverse_means_pre_post) == 1) reverse_means_pre_post <- c(rep(reverse_means_pre_post, length(mean_pre_exp)))
  if (length(reverse_means_pre_post) != length(mean_pre_exp)) stop("The length of the 'reverse_means_pre_post' argument is incorrectly specified.")
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  # A reported standard error must be strictly positive, so a negative one is blanked
  # before it becomes an SD (R/internal_guards.R). The two BASELINE slots are left to
  # the weaker >= 0 predicate applied downstream, because es_from_mean_change_se()
  # passes mean_pre_se = 0 by construction and .positive_or_na() would wipe the whole
  # mean-change family.
  sd_pre_exp <- mean_pre_se_exp * sqrt(n_exp)
  sd_exp <- .positive_or_na(mean_se_exp) * sqrt(n_exp)
  sd_pre_nexp <- mean_pre_se_nexp * sqrt(n_nexp)
  sd_nexp <- .positive_or_na(mean_se_nexp) * sqrt(n_nexp)

  es <- es_from_means_sd_pre_post(
    mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
    mean_pre_sd_exp = sd_pre_exp, mean_sd_exp = sd_exp,
    mean_pre_nexp = mean_pre_nexp, mean_nexp = mean_nexp,
    mean_pre_sd_nexp = sd_pre_nexp, mean_sd_nexp = sd_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    pool_sd = pool_sd,
    reverse_means_pre_post = reverse_means_pre_post
  )

  es$info_used <- "means_se_pre_post"

  return(es)
}

#' Convert pre-post means and 95% CIs of two independent groups into several effect size measures
#'
#' @param mean_pre_exp mean of the experimental/exposed group at baseline
#' @param mean_exp mean of the experimental/exposed group at follow up
#' @param mean_pre_nexp mean of the non-experimental/non-exposed group at baseline
#' @param mean_nexp mean of the non-experimental/non-exposed group at follow up
#' @param mean_pre_ci_lo_exp lower bound of the 95% CI of the mean of the experimental/exposed group at baseline
#' @param mean_pre_ci_up_exp upper bound of the 95% CI of the mean of the experimental/exposed group at baseline
#' @param mean_ci_lo_exp lower bound of the 95% CI of the mean of the experimental/exposed group at follow up
#' @param mean_ci_up_exp upper bound of the 95% CI of the mean of the experimental/exposed group at follow up
#' @param mean_pre_ci_lo_nexp lower bound of the 95% CI of the mean of the non-experimental/non-exposed group at baseline
#' @param mean_pre_ci_up_nexp upper bound of the 95% CI of the mean of the non-experimental/non-exposed group at baseline
#' @param mean_ci_lo_nexp lower bound of the 95% CI of the mean of the non-experimental/non-exposed group at follow up
#' @param mean_ci_up_nexp upper bound of the 95% CI of the mean of the non-experimental/non-exposed group at follow up
#' @param n_exp number of participants in the experimental/exposed group
#' @param n_nexp number of participants in the non-experimental/non-exposed group
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. If missing, 0.8 is assumed.
#' @param pre_post_to_smd formula used to standardize the pre-post change: `"bonett"`
#'   (default), `"morris_drm"` (alias `"cooper"`), `"morris_dz"` or `"morris_dav"`.
#'   See Details.
#' @param max_asymmetry tolerance, in percent, for the asymmetry of a reported 95% CI
#'   around its mean (default 10). A larger asymmetry raises a warning; the computation is
#'   unchanged.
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
#' @param reverse_means_pre_post a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function converts the bounds of the 95% CI of the pre/post means of two independent groups into standard errors (Section 6.5.2.2 in the Cochrane Handbook).
#' \deqn{mean\_pre\_se\_exp = \frac{mean\_pre\_ci\_up\_exp - mean\_pre\_ci\_lo\_exp}{2 * qt{(0.975, df = n\_exp - 1)}}}
#' \deqn{mean\_pre\_se\_nexp = \frac{mean\_pre\_ci\_up\_nexp - mean\_pre\_ci\_lo\_nexp}{2 * qt{(0.975, df = n\_nexp - 1)}}}
#' \deqn{mean\_se\_exp = \frac{mean\_ci\_up\_exp - mean\_ci\_lo\_exp}{2 * qt{(0.975, df = n\_exp - 1)}}}
#' \deqn{mean\_se\_nexp = \frac{mean\_ci\_up\_nexp - mean\_ci\_lo\_nexp}{2 * qt{(0.975, df = n\_nexp - 1)}}}
#'
#' Then, calculations of the \code{\link{es_from_means_se_pre_post}} are applied.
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
#' With `pre_post_to_smd = "bonett"`, `pool_sd = TRUE` pools only the baseline SD. The
#' leading term of the sampling variance is then
#' \eqn{(SD_{change,exp}^2/n_{exp} + SD_{change,nexp}^2/n_{nexp})/SD_{baseline,pooled}^2},
#' so the two arms may differ in change variance and in size. The point estimate and the
#' selected small-sample variance convention are unaffected.
#'
#' @references
#' Becker, B. J. (1988). Synthesizing standardized mean-change measures. British Journal of Mathematical and Statistical Psychology, 41, 257-278.
#'
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
#'
#' @export es_from_means_ci_pre_post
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
#'  \code{required input data} \tab See 'Paired: pre-post means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' es_from_means_ci_pre_post(
#'   n_exp = 36, n_nexp = 35,
#'   mean_pre_exp = 98,
#'   mean_pre_ci_lo_exp = 88,
#'   mean_pre_ci_up_exp = 108,
#'   mean_exp = 102,
#'   mean_ci_lo_exp = 92,
#'   mean_ci_up_exp = 112,
#'   mean_pre_nexp = 96,
#'   mean_pre_ci_lo_nexp = 86,
#'   mean_pre_ci_up_nexp = 106,
#'   mean_nexp = 102,
#'   mean_ci_lo_nexp = 92,
#'   mean_ci_up_nexp = 112,
#'   r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8
#' )
es_from_means_ci_pre_post <- function(mean_pre_exp, mean_exp,
                                      mean_pre_ci_lo_exp, mean_pre_ci_up_exp,
                                      mean_ci_lo_exp, mean_ci_up_exp,
                                      mean_pre_nexp, mean_nexp,
                                      mean_pre_ci_lo_nexp, mean_pre_ci_up_nexp,
                                      mean_ci_lo_nexp, mean_ci_up_nexp,
                                      n_exp, n_nexp, r_pre_post_exp, r_pre_post_nexp,
                                      smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                      pre_post_to_smd = "bonett", max_asymmetry = 10,
                                      pool_sd = FALSE,
                                      reverse_means_pre_post) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_pre_exp", "mean_exp", "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp",
                          "mean_ci_lo_exp", "mean_ci_up_exp", "mean_pre_nexp", "mean_nexp",
                          "mean_pre_ci_lo_nexp", "mean_pre_ci_up_nexp", "mean_ci_lo_nexp",
                          "mean_ci_up_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                          "r_pre_post_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "pool_sd", "reverse_means_pre_post"),
                        environment(), "es_from_means_ci_pre_post")

  if (missing(reverse_means_pre_post)) reverse_means_pre_post <- rep(FALSE, length(mean_pre_exp))
  reverse_means_pre_post[is.na(reverse_means_pre_post)] <- FALSE
  if (length(reverse_means_pre_post) == 1) reverse_means_pre_post <- c(rep(reverse_means_pre_post, length(mean_pre_exp)))
  if (length(reverse_means_pre_post) != length(mean_pre_exp)) stop("The length of the 'reverse_means_pre_post' argument is incorrectly specified.")
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  .check_ci_asymmetry <- function(val, lo, up, label) {
    half_up <- abs(up - val)
    half_lo <- abs(val - lo)
    denom <- pmax(half_up, half_lo)
    asym_pct <- ifelse(denom == 0, 0, abs(half_up - half_lo) / denom * 100)
    bad <- which(!is.na(asym_pct) & asym_pct > max_asymmetry)
    if (length(bad) > 0) {
      warning(sprintf("Asymmetric CI detected for '%s' in row(s) %s (asymmetry > %s%%)",
                      label, paste(bad, collapse = ", "), max_asymmetry), call. = FALSE)
    }
  }
  .check_ci_asymmetry(mean_pre_exp, mean_pre_ci_lo_exp, mean_pre_ci_up_exp, "mean_pre_exp")
  .check_ci_asymmetry(mean_exp, mean_ci_lo_exp, mean_ci_up_exp, "mean_exp")
  .check_ci_asymmetry(mean_pre_nexp, mean_pre_ci_lo_nexp, mean_pre_ci_up_nexp, "mean_pre_nexp")
  .check_ci_asymmetry(mean_nexp, mean_ci_lo_nexp, mean_ci_up_nexp, "mean_nexp")

  df_exp <- n_exp - 1
  df_nexp <- n_nexp - 1

  # .ci_width() rather than a raw subtraction: a transposed bound describes the same
  # interval, so it must give the same standard error instead of a negative one that
  # sign-flips the md cross term downstream (R/internal_guards.R).
  se_pre_exp <- .ci_width(mean_pre_ci_lo_exp, mean_pre_ci_up_exp) / (2 * qt(0.975, df_exp))
  se_exp <- .ci_width(mean_ci_lo_exp, mean_ci_up_exp) / (2 * qt(0.975, df_exp))
  se_pre_nexp <- .ci_width(mean_pre_ci_lo_nexp, mean_pre_ci_up_nexp) / (2 * qt(0.975, df_nexp))
  se_nexp <- .ci_width(mean_ci_lo_nexp, mean_ci_up_nexp) / (2 * qt(0.975, df_nexp))

  es <- es_from_means_se_pre_post(
    mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
    mean_pre_se_exp = se_pre_exp, mean_se_exp = se_exp,
    mean_pre_nexp = mean_pre_nexp, mean_nexp = mean_nexp,
    mean_pre_se_nexp = se_pre_nexp, mean_se_nexp = se_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    pool_sd = pool_sd,
    reverse_means_pre_post = reverse_means_pre_post
  )

  es$info_used <- "means_ci_pre_post"

  return(es)
}
