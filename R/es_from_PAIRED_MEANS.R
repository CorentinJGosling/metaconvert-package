#' Convert the pre-post means and SDs of two groups
#'
#' @param mean_pre_exp Mean of the exposed group at baseline
#' @param mean_exp Mean of the exposed group at follow-up
#' @param mean_pre_sd_exp SD of the exposed group at baseline
#' @param mean_sd_exp SD of the exposed group at follow-up
#' @param mean_pre_nexp Mean of the non-exposed group at baseline
#' @param mean_nexp Mean of the non-exposed group at follow-up
#' @param mean_pre_sd_nexp SD of the non-exposed group at baseline
#' @param mean_sd_nexp SD of the non-exposed group at follow-up
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
#' @param pre_post_to_smd Formula that standardizes the pre-post change, `"bonett"` (the
#'   default), `"morris_drm"` (also `"cooper"`), `"morris_dz"` or `"morris_dav"` (see
#'   Details)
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
#' @param reverse_means_pre_post If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes the standardized change of each group, from baseline to
#' follow-up, and returns their difference as a Cohen's d (D) and a Hedges' g (G). The
#' odds ratio (OR) and the correlations (R, Z) are converted from the Cohen's d as in
#' [es_from_cohen_d()].
#'
#' ## Standardizers
#' The four formulas of `pre_post_to_smd` divide the change of each group by a different
#' SD. Two of them use the SD of the change, computed with the pre-post correlation
#' \deqn{sd\_change\_exp = \sqrt{mean\_pre\_sd\_exp^2 + mean\_sd\_exp^2 - 2 * r\_pre\_post\_exp * mean\_pre\_sd\_exp * mean\_sd\_exp}}
#'
#' | `pre_post_to_smd` | The change is divided by | Source |
#' |---|---|---|
#' | `"bonett"` | The SD at baseline | Bonett (2008) |
#' | `"morris_drm"`, also `"cooper"` | The SD of the change divided by \eqn{\sqrt{2(1 - r)}} | Morris and DeShon (2002), Cooper et al. (2019) |
#' | `"morris_dz"` | The SD of the change | Morris and DeShon (2002) |
#' | `"morris_dav"` | The square root of the mean of the baseline and follow-up variances | Morris (2008) |
#'
#' Morris (2008, p. 384) advised against `"morris_dav"` because its sampling variance was
#' not known. The variance used here is the form of Bonett (2008, eq. 10 and 19) that
#' allows unequal variances.
#'
#' The difference of the two standardized changes is the Cohen's d, and its variance is the
#' sum of their variances
#' \deqn{cohen\_d = d\_exp - d\_nexp \qquad cohen\_d\_se = \sqrt{cohen\_d\_se\_exp^2 + cohen\_d\_se\_nexp^2}}
#'
#' ## One SD per group or one pooled SD
#' The two settings of `pool_sd` estimate the same quantity when the true SDs of the groups
#' are equal, as randomization implies at baseline. The literature does not agree on which
#' to prefer.
#'
#' With `"bonett"`, `pool_sd = FALSE` gives the \eqn{d_{ppc1}} of Morris (2008), from
#' Becker (1988), and makes no assumption about the SDs of the groups. Viechtbauer describes
#' it as the more broadly applicable of the two (see the metafor-project page on Morris,
#' 2008).
#'
#' With `"bonett"`, `pool_sd = TRUE` gives the \eqn{d_{ppc2}} of Morris (2008, eq. 8-9).
#' Morris recommends it because it is more efficient, but it assumes equal true SDs in the
#' two groups.
#'
#' Under the three other formulas, `pool_sd = TRUE` pools in the same way the SD that the
#' formula divides by
#'
#' With `pre_post_to_smd = "bonett"`, `pool_sd = TRUE` pools only the baseline SD. The
#' variance of the effect size still lets the two groups differ in the variance of their
#' changes and in size.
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_pre_exp", "mean_exp", "mean_pre_sd_exp", "mean_sd_exp", "mean_pre_nexp", "mean_nexp",
                        "mean_pre_sd_nexp", "mean_sd_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_means_sd_pre_post")) {
    return(.route_empty(sys.function(), environment()))
  }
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
  reverse_means_pre_post <- .read_flag_argument(reverse_means_pre_post, "reverse_means_pre_post",
                                                "es_from_means_sd_pre_post")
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
    d <- d_se <- d_ci_lo <- d_ci_up <- crit_k <- rep(NA, length(mean_pre_exp))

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
  # the kernel on rows i, with the variance convention sv
  kernel <- function(i, sv) {
    t(mapply(.pre_post_to_smd,
      mean_pre_exp = dat_smd_pre_post$mean_pre_exp[i],
      mean_pre_sd_exp = dat_smd_pre_post$mean_pre_sd_exp[i],
      mean_exp = dat_smd_pre_post$mean_exp[i],
      mean_sd_exp = dat_smd_pre_post$mean_sd_exp[i],
      mean_pre_nexp = dat_smd_pre_post$mean_pre_nexp[i],
      mean_pre_sd_nexp = dat_smd_pre_post$mean_pre_sd_nexp[i],
      mean_nexp = dat_smd_pre_post$mean_nexp[i],
      mean_sd_nexp = dat_smd_pre_post$mean_sd_nexp[i],
      n_exp = dat_smd_pre_post$n_exp[i],
      n_nexp = dat_smd_pre_post$n_nexp[i],
      r_pre_post_exp = dat_smd_pre_post$r_pre_post_exp[i],
      r_pre_post_nexp = dat_smd_pre_post$r_pre_post_nexp[i],
      pre_post_to_smd = dat_smd_pre_post$pre_post_to_smd[i],
      pool_sd = dat_smd_pre_post$pool_sd[i],
      smd_var = sv
    ))
  }
  if (length(nn_miss) != 0) {
    smd_pp <- kernel(nn_miss, dat_smd_pre_post$smd_var[nn_miss])

    d[nn_miss] <- smd_pp[, 1]
    d_se[nn_miss] <- sqrt(smd_pp[, 2])
    d_ci_lo[nn_miss] <- smd_pp[, 3]
    d_ci_up[nn_miss] <- smd_pp[, 4]
    g[nn_miss] <- smd_pp[, 5]
    g_se[nn_miss] <- sqrt(smd_pp[, 6])
    g_ci_lo[nn_miss] <- smd_pp[, 7]
    g_ci_up[nn_miss] <- smd_pp[, 8]
    crit_k[nn_miss] <- smd_pp[, 9]   # the kernel's quantile (interface I-A6)
  }

  # r and z read the "borenstein" variance of d whatever smd_var says, as on the endpoint
  # routes (QJ2, jE-05, see .vd_for_cor())
  vd_cor <- .vd_for_cor(d_se, dat_smd_pre_post$smd_var,
                        function(i) kernel(i, "LS2")[, 2], d = d)
  es <- .es_from_d(
    d = d, d_se = d_se, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_means_pre_post,
    vd_cor = vd_cor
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
  es <- .ci_crit_set(es, "d", crit_k)
  es <- .ci_crit_set(es, "g", crit_k)
  # a d without a variance in either convention lends none (vd_cor is NA where d_se is,
  # except under "hedges_olkin" at one df, where r and z keep the "borenstein" variance,
  # hD-03)
  es <- .blank_unsupported_se(es, !is.na(d) & is.na(vd_cor))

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
  # Two change variances of 0 (every SD of the row at 0) give no standard error rather than
  # 0, a zero-width interval and an infinite weight, as es_from_means_sd() refuses its own
  # (broad audit of 59f8bb0, hE-01; the mean-change routes come through here)
  n_ok <- n_ok & !is.na(md_var_exp + md_var_nexp) & (md_var_exp + md_var_nexp) > 0
  df_md <- ifelse(n_ok, n_exp + n_nexp - 2, NA_real_)
  es$md_se <- ifelse(n_ok, sqrt(md_var_exp + md_var_nexp), NA_real_)
  es$md_ci_lo <- es$md - es$md_se * qt(.975, df_md)
  es$md_ci_up <- es$md + es$md_se * qt(.975, df_md)
  es <- .ci_crit_set(es, "md", qt(.975, df_md))   # interface I-A6

  es$info_used <- "means_sd_pre_post"

  return(es)
}

#' Convert the pre-post means and standard errors of two groups
#'
#' @param mean_pre_exp Mean of the exposed group at baseline
#' @param mean_pre_se_exp Standard error of the mean of the exposed group at baseline
#' @param mean_exp Mean of the exposed group at follow-up
#' @param mean_se_exp Standard error of the mean of the exposed group at follow-up
#' @param mean_pre_nexp Mean of the non-exposed group at baseline
#' @param mean_pre_se_nexp Standard error of the mean of the non-exposed group at baseline
#' @param mean_nexp Mean of the non-exposed group at follow-up
#' @param mean_se_nexp Standard error of the mean of the non-exposed group at follow-up
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
#' @param pre_post_to_smd Formula that standardizes the pre-post change, `"bonett"` (the
#'   default), `"morris_drm"` (also `"cooper"`), `"morris_dz"` or `"morris_dav"` (see
#'   Details)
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
#' @param reverse_means_pre_post If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants. With one group size, it gives the size of
#'   the other group when at least two participants are left
#'
#' @details
#' The function converts the standard error of each mean into an SD (Cochrane Handbook,
#' section 6.5.2.2), then computes the effect sizes as [es_from_means_sd_pre_post()]
#' \deqn{SD = SE \times \sqrt{n}}
#'
#' The four formulas of `pre_post_to_smd` and the two settings of `pool_sd` are described
#' in [es_from_means_sd_pre_post()]. Under the default `"bonett"`, `pool_sd = FALSE` gives
#' the \eqn{d_{ppc1}} of Morris (2008) and `pool_sd = TRUE` his \eqn{d_{ppc2}}.
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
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
                                      reverse_means_pre_post, n_sample) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_pre_exp", "mean_exp", "mean_pre_se_exp", "mean_se_exp", "mean_pre_nexp", "mean_nexp",
                        "mean_pre_se_nexp", "mean_se_nexp", "n_exp", "n_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                        "n_sample"), environment(), "es_from_means_se_pre_post")) {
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
  .recycle_present_args(c("mean_pre_exp", "mean_exp", "mean_pre_se_exp", "mean_se_exp",
                          "mean_pre_nexp", "mean_nexp", "mean_pre_se_nexp", "mean_se_nexp",
                          "n_exp", "n_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "pool_sd",
                          "reverse_means_pre_post", "n_sample"),
                        environment(), "es_from_means_se_pre_post")
  # n_sample with one group size gives the other (.fill_one_arm(), gF-01)
  if (!missing(n_sample)) {
    .one <- .fill_one_arm(n_exp, n_nexp, n_sample)
    n_exp <- .one$n_exp; n_nexp <- .one$n_nexp
  }
  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("bonett", "morris_drm", "morris_dz", "morris_dav"),
    context = "pre_post_means",
    func_name = "es_from_means_se_pre_post"
  )


  if (missing(reverse_means_pre_post)) reverse_means_pre_post <- rep(FALSE, length(mean_pre_exp))
  reverse_means_pre_post <- .read_flag_argument(reverse_means_pre_post, "reverse_means_pre_post",
                                                "es_from_means_se_pre_post")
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
  # The mean difference and its SE need no group size: with SD = SE sqrt(n), the change
  # variance (sd_pre^2 + sd_post^2 - 2 r sd_pre sd_post) / n is
  # se_pre^2 + se_post^2 - 2 r se_pre se_post, the SE of a mean change itself on the
  # mean-change route, which passes a baseline SE of 0 (hE-03, .md_from_reported_se())
  chg_var <- function(se_pre, se_post, r) {
    se_pre <- .nonneg_or_na(se_pre); se_post <- .positive_or_na(se_post)
    se_pre^2 + se_post^2 - .pre_post_cross(.guard_r_pre_post(r), se_pre, se_post)
  }
  md_var <- chg_var(mean_pre_se_exp, mean_se_exp, r_pre_post_exp) +
    chg_var(mean_pre_se_nexp, mean_se_nexp, r_pre_post_nexp)
  md_raw <- (mean_exp - mean_pre_exp) - (mean_nexp - mean_pre_nexp)
  es <- .md_from_reported_se(es, ifelse(reverse_means_pre_post, -md_raw, md_raw),
                             sqrt(ifelse(md_var > 0, md_var, NA_real_)),
                             use = is.na(n_exp) | is.na(n_nexp))

  es$info_used <- "means_se_pre_post"

  return(es)
}

#' Convert the pre-post means and 95% CIs of two groups
#'
#' @param mean_pre_exp Mean of the exposed group at baseline
#' @param mean_exp Mean of the exposed group at follow-up
#' @param mean_pre_nexp Mean of the non-exposed group at baseline
#' @param mean_nexp Mean of the non-exposed group at follow-up
#' @param mean_pre_ci_lo_exp Lower bound of the 95% CI of the mean of the exposed group at
#'   baseline
#' @param mean_pre_ci_up_exp Upper bound of the 95% CI of the mean of the exposed group at
#'   baseline
#' @param mean_ci_lo_exp Lower bound of the 95% CI of the mean of the exposed group at
#'   follow-up
#' @param mean_ci_up_exp Upper bound of the 95% CI of the mean of the exposed group at
#'   follow-up
#' @param mean_pre_ci_lo_nexp Lower bound of the 95% CI of the mean of the non-exposed
#'   group at baseline
#' @param mean_pre_ci_up_nexp Upper bound of the 95% CI of the mean of the non-exposed
#'   group at baseline
#' @param mean_ci_lo_nexp Lower bound of the 95% CI of the mean of the non-exposed group at
#'   follow-up
#' @param mean_ci_up_nexp Upper bound of the 95% CI of the mean of the non-exposed group at
#'   follow-up
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
#' @param pre_post_to_smd Formula that standardizes the pre-post change, `"bonett"` (the
#'   default), `"morris_drm"` (also `"cooper"`), `"morris_dz"` or `"morris_dav"` (see
#'   Details)
#' @param max_asymmetry Largest asymmetry of a reported 95% CI, in percent (default 10). A
#'   larger asymmetry raises a warning and does not change the computation (the asymmetry is
#'   the difference between the two half-widths, in percent of their mean)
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
#' @param reverse_means_pre_post If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of each mean into a standard error (Cochrane Handbook,
#' section 6.5.2.2), then computes the effect sizes as [es_from_means_se_pre_post()]
#' \deqn{SE = \frac{ci\_up - ci\_lo}{2 \times qt(0.975, n - 1)}}
#'
#' The four formulas of `pre_post_to_smd` and the two settings of `pool_sd` are described
#' in [es_from_means_sd_pre_post()]. Under the default `"bonett"`, `pool_sd = FALSE` gives
#' the \eqn{d_{ppc1}} of Morris (2008) and `pool_sd = TRUE` his \eqn{d_{ppc2}}.
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
#'
#' @export es_from_means_ci_pre_post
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
                                      reverse_means_pre_post,
                                      ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_pre_exp", "mean_exp", "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp", "mean_ci_lo_exp",
                        "mean_ci_up_exp", "mean_pre_nexp", "mean_nexp", "mean_pre_ci_lo_nexp", "mean_pre_ci_up_nexp",
                        "mean_ci_lo_nexp", "mean_ci_up_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_means_ci_pre_post")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_pre_exp", "mean_exp", "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp",
                          "mean_ci_lo_exp", "mean_ci_up_exp", "mean_pre_nexp", "mean_nexp",
                          "mean_pre_ci_lo_nexp", "mean_pre_ci_up_nexp", "mean_ci_lo_nexp",
                          "mean_ci_up_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                          "r_pre_post_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "pool_sd", "reverse_means_pre_post",
                          "ci_level"),
                        environment(), "es_from_means_ci_pre_post")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)

  if (missing(reverse_means_pre_post)) reverse_means_pre_post <- rep(FALSE, length(mean_pre_exp))
  reverse_means_pre_post <- .read_flag_argument(reverse_means_pre_post, "reverse_means_pre_post",
                                                "es_from_means_ci_pre_post")
  if (length(reverse_means_pre_post) == 1) reverse_means_pre_post <- c(rep(reverse_means_pre_post, length(mean_pre_exp)))
  if (length(reverse_means_pre_post) != length(mean_pre_exp)) stop("The length of the 'reverse_means_pre_post' argument is incorrectly specified.")
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  # the percentage of the input check of convert_df() (jE-10, see .warn_ci_asymmetry())
  .warn_ci_asymmetry(mean_pre_exp, mean_pre_ci_lo_exp, mean_pre_ci_up_exp, "mean_pre_exp", max_asymmetry)
  .warn_ci_asymmetry(mean_exp, mean_ci_lo_exp, mean_ci_up_exp, "mean_exp", max_asymmetry)
  .warn_ci_asymmetry(mean_pre_nexp, mean_pre_ci_lo_nexp, mean_pre_ci_up_nexp, "mean_pre_nexp", max_asymmetry)
  .warn_ci_asymmetry(mean_nexp, mean_ci_lo_nexp, mean_ci_up_nexp, "mean_nexp", max_asymmetry)

  df_exp <- n_exp - 1
  df_nexp <- n_nexp - 1

  # .ci_width() rather than a raw subtraction: a transposed bound describes the same
  # interval, so it must give the same standard error instead of a negative one that
  # sign-flips the md cross term downstream (R/internal_guards.R).
  se_pre_exp <- .ci_width(mean_pre_ci_lo_exp, mean_pre_ci_up_exp) / (2 * qt(p_ci, df_exp))
  se_exp <- .ci_width(mean_ci_lo_exp, mean_ci_up_exp) / (2 * qt(p_ci, df_exp))
  se_pre_nexp <- .ci_width(mean_pre_ci_lo_nexp, mean_pre_ci_up_nexp) / (2 * qt(p_ci, df_nexp))
  se_nexp <- .ci_width(mean_ci_lo_nexp, mean_ci_up_nexp) / (2 * qt(p_ci, df_nexp))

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
