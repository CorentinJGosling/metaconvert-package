#' Convert the pre-post means and SDs of a single group
#'
#' @param mean_pre_exp Mean of the group at baseline
#' @param mean_exp Mean of the group at follow-up
#' @param mean_pre_sd_exp SD of the group at baseline
#' @param mean_sd_exp SD of the group at follow-up
#' @param n_exp Number of participants in the group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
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
#' @param reverse_means_pre_post If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes the standardized change of one group, from baseline to follow-up,
#' as a within-group Cohen's d (Dw) and Hedges' g (Gw). The odds ratio (OR) and the
#' correlations (R, Z) are converted from the Cohen's d as in [es_from_cohen_d()].
#'
#' ## Standardizers
#' The four formulas of `pre_post_to_smd` divide the change by a different SD. Two of them
#' use the SD of the change, computed with the pre-post correlation
#' \deqn{sd\_change = \sqrt{mean\_pre\_sd\_exp^2 + mean\_sd\_exp^2 - 2 * r\_pre\_post\_exp * mean\_pre\_sd\_exp * mean\_sd\_exp}}
#'
#' | `pre_post_to_smd` | The change is divided by | Source | Same as metafor |
#' |---|---|---|---|
#' | `"bonett"` | The SD at baseline | Bonett (2008) | `"SMCRH"` |
#' | `"morris_drm"`, also `"cooper"` | The SD of the change divided by \eqn{\sqrt{2(1 - r)}} | Morris and DeShon (2002), Cooper et al. (2019) | None |
#' | `"morris_dz"` | The SD of the change | Morris and DeShon (2002) | `"SMCC"` |
#' | `"morris_dav"` | The square root of the mean of the baseline and follow-up variances | Bonett (2008, eq. 10) | `"SMCRPH"` |
#'
#' For the three formulas that metafor computes, the Hedges' g is that of metafor. Its
#' standard error is that of metafor under `smd_var = "hedges_olkin"`, and the default
#' `"borenstein"` gives a smaller one.
#'
#' The variance used for `"morris_dav"` allows unequal baseline and follow-up SDs. The form
#' that assumes equal SDs (`"SMCRP"` in metafor) understates the variance when the two
#' differ.
#'
#' The Hedges' g is the Cohen's d times the small-sample correction J, on \eqn{n - 1}
#' degrees of freedom, or on \eqn{2(n - 1)/(1 + r^2)} for `"morris_dav"`.
#'
#' ## Mean difference
#' The within-group mean difference (MDw) is the follow-up mean minus the baseline mean
#' \deqn{md\_w = mean\_exp - mean\_pre\_exp \qquad var(md\_w) = sd\_change^2 / n\_exp}
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab MDw + Dw + Gw\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: pre-post means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Bonett, D. G. (2008). Confidence intervals for standardized linear contrasts of means. Psychological Methods, 13(2), 99-109.
#'
#' Cooper, H., Hedges, L.V., & Valentine, J.C. (Eds.). (2019). The handbook of research synthesis and meta-analysis. Russell Sage Foundation.
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @export es_from_means_sd_pre_post_single_group
#'
#' @md
#'
#' @examples
#' es_from_means_sd_pre_post_single_group(
#'   n_exp = 36,
#'   mean_pre_exp = 98, mean_exp = 102,
#'   mean_pre_sd_exp = 16, mean_sd_exp = 17,
#'   r_pre_post_exp = 0.8
#' )
es_from_means_sd_pre_post_single_group <- function(mean_pre_exp, mean_exp,
                                                    mean_pre_sd_exp, mean_sd_exp,
                                                    n_exp, r_pre_post_exp = 0.8,
                                                    pre_post_to_smd = "bonett",
                                                    smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                                    reverse_means_pre_post) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_pre_exp", "mean_exp", "mean_pre_sd_exp", "mean_sd_exp", "n_exp",
                        "r_pre_post_exp"), environment(), "es_from_means_sd_pre_post_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  # Every per-row argument, the reverse flag and the method arguments included, is
  # recycled first: a reverse vector beside scalar means was refused (MAIN-02), and a
  # pre_post_to_smd or smd_var of another length went into data.frame() below, which
  # recycles any divisor of the row count silently (A-05; audit 2026-11-02b).
  .recycle_present_args(c("mean_pre_exp", "mean_exp", "mean_pre_sd_exp", "mean_sd_exp",
                          "n_exp", "r_pre_post_exp", "pre_post_to_smd", "smd_to_cor",
                          "smd_var", "reverse_means_pre_post"),
                        environment(), "es_from_means_sd_pre_post_single_group")
  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("bonett", "morris_drm", "morris_dz", "morris_dav"),
    context = "pre_post_means",
    func_name = "es_from_means_sd_pre_post_single_group"
  )

  if (missing(reverse_means_pre_post)) reverse_means_pre_post <- rep(FALSE, length(mean_pre_exp))
  reverse_means_pre_post <- .read_flag_argument(reverse_means_pre_post, "reverse_means_pre_post",
                                                "es_from_means_sd_pre_post_single_group")
  if (length(reverse_means_pre_post) == 1) reverse_means_pre_post <- c(rep(reverse_means_pre_post, length(mean_pre_exp)))
  if (length(reverse_means_pre_post) != length(mean_pre_exp)) stop("The length of the 'reverse_means_pre_post' argument is incorrectly specified.")

  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  # The mdw block below indexes the raw arguments with nn_miss, whereas the SMD block
  # reads a data.frame() that has already recycled its length-1 columns. Without this,
  # an explicitly length-1 n_exp / r_pre_post_exp / SD -- the natural way to pass one
  # value common to every study -- leaves mdw_se and the mdw CI NA on every row but the
  # first while mdw itself stays populated, so rma() thins the pool without comment.
  # Same idiom, and the same failure, as es_from_cronbach_alpha() / es_from_pearson_r().
  len <- max(length(mean_pre_exp), length(mean_exp),
             length(mean_pre_sd_exp), length(mean_sd_exp),
             length(n_exp), length(r_pre_post_exp))
  rec <- function(v, nm) {
    if (length(v) == 1) return(rep(v, len))
    if (length(v) != len) {
      stop(paste0("The length of the '", nm, "' argument is incorrectly specified."))
    }
    v
  }
  mean_pre_exp <- rec(mean_pre_exp, "mean_pre_exp")
  mean_exp <- rec(mean_exp, "mean_exp")
  mean_pre_sd_exp <- rec(mean_pre_sd_exp, "mean_pre_sd_exp")
  mean_sd_exp <- rec(mean_sd_exp, "mean_sd_exp")
  n_exp <- rec(n_exp, "n_exp")
  r_pre_post_exp <- rec(r_pre_post_exp, "r_pre_post_exp")
  reverse_means_pre_post <- rec(reverse_means_pre_post, "reverse_means_pre_post")
  # A negative or non-finite SD is missing before the row is found eligible, as in the
  # two-group route: under 'bonett' the endpoint SD enters the variance only, so -4 gave
  # d and g without a standard error where a blank SD gives nothing (audit 2026-11-07,
  # mM-05). Zero is kept: the mean-change routes set the baseline SD to 0.
  mean_pre_sd_exp <- .nonneg_or_na(mean_pre_sd_exp)
  mean_sd_exp <- .nonneg_or_na(mean_sd_exp)

  g <- g_se <- g_var <- g_ci_lo <- g_ci_up <-
    d <- d_se <- d_var <- d_ci_lo <- d_ci_up <-
    mdw <- mdw_se <- mdw_ci_lo <- mdw_ci_up <- crit_k <- crit_mdw <- rep(NA, length(mean_pre_exp))

  nn_miss <- which(!is.na(mean_pre_exp) & !is.na(mean_pre_sd_exp) &
    !is.na(mean_exp) & !is.na(mean_sd_exp) &
    !is.na(r_pre_post_exp) & !is.na(n_exp))

  dat_smd_pre_post <- data.frame(
    mean_pre = mean_pre_exp, mean_pre_sd = mean_pre_sd_exp,
    mean_post = mean_exp, mean_post_sd = mean_sd_exp,
    n = n_exp,
    r_pre_post = r_pre_post_exp,
    pre_post_to_smd = pre_post_to_smd,
    smd_var = .normalize_smd_var(smd_var)
  )

  # the kernel on rows i, with the variance convention sv
  kernel <- function(i, sv) {
    t(mapply(.single_group_pre_post_to_smd,
      mean_pre = dat_smd_pre_post$mean_pre[i],
      mean_post = dat_smd_pre_post$mean_post[i],
      mean_pre_sd = dat_smd_pre_post$mean_pre_sd[i],
      mean_post_sd = dat_smd_pre_post$mean_post_sd[i],
      n = dat_smd_pre_post$n[i],
      r_pre_post = dat_smd_pre_post$r_pre_post[i],
      pre_post_to_smd = dat_smd_pre_post$pre_post_to_smd[i],
      smd_var = sv
    ))
  }
  if (length(nn_miss) != 0) {
    smd_pp <- kernel(nn_miss, dat_smd_pre_post$smd_var[nn_miss])

    d[nn_miss] <- smd_pp[, 1]
    d_var[nn_miss] <- smd_pp[, 2]
    d_se[nn_miss] <- sqrt(smd_pp[, 2])
    d_ci_lo[nn_miss] <- smd_pp[, 3]
    d_ci_up[nn_miss] <- smd_pp[, 4]
    g[nn_miss] <- smd_pp[, 5]
    g_var[nn_miss] <- smd_pp[, 6]
    g_se[nn_miss] <- sqrt(smd_pp[, 6])
    g_ci_lo[nn_miss] <- smd_pp[, 7]
    g_ci_up[nn_miss] <- smd_pp[, 8]
    crit_k[nn_miss] <- smd_pp[, 9]   # the kernel's quantile (interface I-A6)

    # The mdw arithmetic sits outside the SMD kernel, so it needs the kernel's own SD
    # predicate applied here: a negative SD leaves the two squared terms untouched but
    # flips the sign of the -2*r*sd_pre*sd_post cross term, turning 2*s^2*(1-r) into
    # 2*s^2*(1+r). The resulting mdw_se is positive and plausible-looking but too
    # LARGE, by sqrt((1+r)/(1-r)) at equal arm SDs -- exactly 3x at the package's
    # default r_pre_post = 0.8, 1.73x at r = 0.5, and unbounded as r -> 1 (4.36x at
    # 0.9). Checked by evaluating the mdw_var line with the guard bypassed:
    # sd_pre = 4, sd_post = 4, n = 50, r = 0.8 gives 1.073313 against the correct
    # 0.357771. dw/gw are already NA'd by the kernel. Zero is kept, because the
    # mean-change wrappers zero the pre slot by construction (R/internal_guards.R).
    mdw_sd_pre <- .nonneg_or_na(mean_pre_sd_exp[nn_miss])
    mdw_sd_post <- .nonneg_or_na(mean_sd_exp[nn_miss])

    mdw[nn_miss] <- mean_exp[nn_miss] - mean_pre_exp[nn_miss]
    # the guarded r (|r| >= 1 -> NA) and the zero-aware cross term, as the kernel
    mdw_var <- (mdw_sd_pre^2 + mdw_sd_post^2 -
                .pre_post_cross(.guard_r_pre_post(r_pre_post_exp[nn_miss]),
                                mdw_sd_pre, mdw_sd_post)) / n_exp[nn_miss]
    # A group of one participant has no SD, so its change variance does not exist: the
    # kernel's n >= 2 predicate (dw = NA there) applies to mdw too. The SE used to be
    # computed from the SD of a single participant, with a NaN interval, and the row was
    # pooled under measure = "mdw" (audit 2026-11-02b A-02). mdw itself is kept.
    n_ok <- is.finite(n_exp[nn_miss]) & n_exp[nn_miss] >= 2
    mdw_var[!n_ok] <- NA_real_
    # A change variance of 0 (both SDs of the row at 0, or a change SD of 0) gives no
    # standard error rather than 0, a zero-width interval and an infinite weight, as
    # es_from_means_sd() refuses its own (broad audit of 59f8bb0, hE-01)
    mdw_var[!is.na(mdw_var) & mdw_var <= 0] <- NA_real_
    n_ok <- n_ok & !is.na(mdw_var)
    df_mdw <- ifelse(n_ok, n_exp[nn_miss] - 1, NA_real_)
    mdw_se[nn_miss] <- sqrt(mdw_var)
    mdw_ci_lo[nn_miss] <- mdw[nn_miss] - qt(0.975, df_mdw) * mdw_se[nn_miss]
    mdw_ci_up[nn_miss] <- mdw[nn_miss] + qt(0.975, df_mdw) * mdw_se[nn_miss]
    crit_mdw[nn_miss] <- qt(0.975, df_mdw)   # interface I-A6
  }

  # r and z read the "borenstein" variance of d whatever smd_var says, as on the endpoint
  # routes (QJ2, jE-05, see .vd_for_cor())
  vd_cor <- .vd_for_cor(d_se, dat_smd_pre_post$smd_var,
                        function(i) kernel(i, "LS2")[, 2], d = d)
  es <- .es_from_d(
    d = d, d_se = d_se, n_exp = n_exp, n_nexp = n_exp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_means_pre_post,
    vd_cor = vd_cor
  )

  # replace d/g from .es_from_d by the pre/post values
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
  # a d without a variance in either convention lends none (hD-03, see the two-group route)
  es <- .blank_unsupported_se(es, !is.na(d) & is.na(vd_cor))

  es$mdw <- ifelse(reverse_means_pre_post, -mdw, mdw)
  es$mdw_se <- mdw_se
  es$mdw_ci_lo <- ifelse(reverse_means_pre_post, -mdw_ci_up, mdw_ci_lo)
  es$mdw_ci_up <- ifelse(reverse_means_pre_post, -mdw_ci_lo, mdw_ci_up)
  es <- .ci_crit_set(es, "mdw", crit_mdw)

  es$info_used <- "means_sd_pre_post_single_group"

  return(es)
}

#' Convert the pre-post means and standard errors of a single group
#'
#' @param mean_pre_exp Mean of the group at baseline
#' @param mean_exp Mean of the group at follow-up
#' @param mean_pre_se_exp Standard error of the mean of the group at baseline
#' @param mean_se_exp Standard error of the mean of the group at follow-up
#' @param n_exp Number of participants in the group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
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
#' @param reverse_means_pre_post If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the standard error of each mean into an SD (Cochrane Handbook,
#' section 6.5.2.2), then computes the effect sizes as
#' [es_from_means_sd_pre_post_single_group()]
#' \deqn{SD = SE \times \sqrt{n}}
#'
#' The four formulas of `pre_post_to_smd` are described in
#' [es_from_means_sd_pre_post_single_group()].
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab MDw + Dw + Gw\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: pre-post means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_means_se_pre_post_single_group
#'
#' @md
#'
#' @examples
#' es_from_means_se_pre_post_single_group(
#'   n_exp = 36,
#'   mean_pre_exp = 98, mean_exp = 102,
#'   mean_pre_se_exp = 2.67, mean_se_exp = 2.83,
#'   r_pre_post_exp = 0.8
#' )
es_from_means_se_pre_post_single_group <- function(mean_pre_exp, mean_exp,
                                                    mean_pre_se_exp, mean_se_exp,
                                                    n_exp, r_pre_post_exp = 0.8,
                                                    pre_post_to_smd = "bonett",
                                                    smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                                    reverse_means_pre_post) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_pre_exp", "mean_exp", "mean_pre_se_exp", "mean_se_exp", "n_exp",
                        "r_pre_post_exp"), environment(), "es_from_means_se_pre_post_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_pre_exp", "mean_exp", "mean_pre_se_exp", "mean_se_exp",
                          "n_exp", "r_pre_post_exp", "pre_post_to_smd", "smd_to_cor",
                          "smd_var", "reverse_means_pre_post"),
                        environment(), "es_from_means_se_pre_post_single_group")
  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("bonett", "morris_drm", "morris_dz", "morris_dav"),
    context = "pre_post_means",
    func_name = "es_from_means_se_pre_post_single_group"
  )

  if (missing(reverse_means_pre_post)) reverse_means_pre_post <- rep(FALSE, length(mean_pre_exp))
  reverse_means_pre_post <- .read_flag_argument(reverse_means_pre_post, "reverse_means_pre_post",
                                                "es_from_means_se_pre_post_single_group")
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  # A reported standard error must be strictly positive, so a negative one is blanked
  # before it becomes an SD (R/internal_guards.R). The BASELINE slot is left to the
  # weaker >= 0 predicate applied downstream, because es_from_mean_change_se_single_group()
  # passes mean_pre_se_exp = 0 by construction.
  sd_pre <- mean_pre_se_exp * sqrt(n_exp)
  sd_post <- .positive_or_na(mean_se_exp) * sqrt(n_exp)

  es <- es_from_means_sd_pre_post_single_group(
    mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
    mean_pre_sd_exp = sd_pre, mean_sd_exp = sd_post,
    n_exp = n_exp,
    r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    reverse_means_pre_post = reverse_means_pre_post
  )
  # The mean change and its SE need no group size: with SD = SE sqrt(n), the change
  # variance is se_pre^2 + se_post^2 - 2 r se_pre se_post, the SE of the mean change itself
  # on the mean-change route, which passes a baseline SE of 0 (hE-03,
  # .md_from_reported_se(), as the two-group route)
  se_pre_g <- .nonneg_or_na(mean_pre_se_exp)
  se_post_g <- .positive_or_na(mean_se_exp)
  mdw_var <- se_pre_g^2 + se_post_g^2 -
    .pre_post_cross(.guard_r_pre_post(r_pre_post_exp), se_pre_g, se_post_g)
  mdw_raw <- mean_exp - mean_pre_exp
  es <- .md_from_reported_se(es, ifelse(reverse_means_pre_post, -mdw_raw, mdw_raw),
                             sqrt(ifelse(mdw_var > 0, mdw_var, NA_real_)),
                             use = is.na(n_exp), col = "mdw")

  es$info_used <- "means_se_pre_post_single_group"

  return(es)
}

#' Convert the pre-post means and 95% CIs of a single group
#'
#' @param mean_pre_exp Mean of the group at baseline
#' @param mean_exp Mean of the group at follow-up
#' @param mean_pre_ci_lo_exp Lower bound of the 95% CI of the mean at baseline
#' @param mean_pre_ci_up_exp Upper bound of the 95% CI of the mean at baseline
#' @param mean_ci_lo_exp Lower bound of the 95% CI of the mean at follow-up
#' @param mean_ci_up_exp Upper bound of the 95% CI of the mean at follow-up
#' @param n_exp Number of participants in the group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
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
#' @param max_asymmetry Largest asymmetry of a reported 95% CI, in percent (default 10). A
#'   larger asymmetry raises a warning and does not change the computation (the asymmetry is
#'   the difference between the two half-widths, in percent of their mean)
#' @param reverse_means_pre_post If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of each mean into a standard error (Cochrane Handbook,
#' section 6.5.2.2), then computes the effect sizes as
#' [es_from_means_se_pre_post_single_group()]
#' \deqn{SE = \frac{ci\_up - ci\_lo}{2 \times qt(0.975, n - 1)}}
#'
#' The four formulas of `pre_post_to_smd` are described in
#' [es_from_means_sd_pre_post_single_group()].
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022.
#'
#' @export es_from_means_ci_pre_post_single_group
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab MDw + Dw + Gw\cr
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
#' es_from_means_ci_pre_post_single_group(
#'   n_exp = 36,
#'   mean_pre_exp = 98,
#'   mean_pre_ci_lo_exp = 88, mean_pre_ci_up_exp = 108,
#'   mean_exp = 102,
#'   mean_ci_lo_exp = 92, mean_ci_up_exp = 112,
#'   r_pre_post_exp = 0.8
#' )
es_from_means_ci_pre_post_single_group <- function(mean_pre_exp, mean_exp,
                                                    mean_pre_ci_lo_exp, mean_pre_ci_up_exp,
                                                    mean_ci_lo_exp, mean_ci_up_exp,
                                                    n_exp, r_pre_post_exp = 0.8,
                                                    pre_post_to_smd = "bonett",
                                                    smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                                    max_asymmetry = 10,
                                                    reverse_means_pre_post,
                                                   ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_pre_exp", "mean_exp", "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp", "mean_ci_lo_exp",
                        "mean_ci_up_exp", "n_exp",
                        "r_pre_post_exp"), environment(), "es_from_means_ci_pre_post_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_pre_exp", "mean_exp", "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp",
                          "mean_ci_lo_exp", "mean_ci_up_exp", "n_exp", "r_pre_post_exp",
                          "pre_post_to_smd", "smd_to_cor", "smd_var", "reverse_means_pre_post",
                          "ci_level"),
                        environment(), "es_from_means_ci_pre_post_single_group")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)

  if (missing(reverse_means_pre_post)) reverse_means_pre_post <- rep(FALSE, length(mean_pre_exp))
  reverse_means_pre_post <- .read_flag_argument(reverse_means_pre_post, "reverse_means_pre_post",
                                                "es_from_means_ci_pre_post_single_group")
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_pre_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  # the percentage of the input check of convert_df() (jE-10, see .warn_ci_asymmetry())
  .warn_ci_asymmetry(mean_pre_exp, mean_pre_ci_lo_exp, mean_pre_ci_up_exp, "mean_pre_exp", max_asymmetry)
  .warn_ci_asymmetry(mean_exp, mean_ci_lo_exp, mean_ci_up_exp, "mean_exp", max_asymmetry)

  df <- n_exp - 1

  # .ci_width() rather than a raw subtraction: a transposed bound describes the same
  # interval, so it must give the same standard error instead of a negative one that
  # sign-flips the mdw cross term downstream (R/internal_guards.R).
  se_pre <- .ci_width(mean_pre_ci_lo_exp, mean_pre_ci_up_exp) / (2 * qt(p_ci, df))
  se_post <- .ci_width(mean_ci_lo_exp, mean_ci_up_exp) / (2 * qt(p_ci, df))

  es <- es_from_means_se_pre_post_single_group(
    mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
    mean_pre_se_exp = se_pre, mean_se_exp = se_post,
    n_exp = n_exp,
    r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    reverse_means_pre_post = reverse_means_pre_post
  )

  es$info_used <- "means_ci_pre_post_single_group"

  return(es)
}

#' Convert the mean change and SD of a single group
#'
#' @param mean_change_exp Mean change of the group
#' @param mean_change_sd_exp SD of the change scores of the group
#' @param n_exp Number of participants in the group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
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
#' @param reverse_mean_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes a within-group Cohen's d (Dw), Hedges' g (Gw) and mean difference
#' (MDw) from the mean change of one group and the SD of its change scores. The odds ratio
#' (OR) and the correlations (R, Z) are converted from the Cohen's d as in
#' [es_from_cohen_d()].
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
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab MDw + Dw + Gw\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: Mean change and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mean_change_sd_single_group
#'
#' @md
#'
#' @examples
#' es_from_mean_change_sd_single_group(
#'   n_exp = 36,
#'   mean_change_exp = 8.4, mean_change_sd_exp = 9.13,
#'   r_pre_post_exp = 0.2
#' )
es_from_mean_change_sd_single_group <- function(mean_change_exp, mean_change_sd_exp,
                                                 n_exp, r_pre_post_exp = 0.8,
                                                 smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                                 pre_post_to_smd = "cooper",
                                                 reverse_mean_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_change_exp", "mean_change_sd_exp", "n_exp",
                        "r_pre_post_exp"), environment(), "es_from_mean_change_sd_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  # every per-row argument recycled first: the zero baseline slots below are sized from
  # length(mean_change_exp) (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_change_exp", "mean_change_sd_exp", "n_exp", "r_pre_post_exp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "reverse_mean_change"),
                        environment(), "es_from_mean_change_sd_single_group")
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change <- .read_flag_argument(reverse_mean_change, "reverse_mean_change",
                                             "es_from_mean_change_sd_single_group")
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_change_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "mean_change",
    func_name = "es_from_mean_change_sd_single_group"
  )

  es <- es_from_means_sd_pre_post_single_group(
    mean_pre_exp = rep(0, length(mean_change_exp)),
    mean_exp = mean_change_exp,
    mean_pre_sd_exp = rep(0, length(mean_change_exp)),
    mean_sd_exp = mean_change_sd_exp,
    n_exp = n_exp,
    r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    reverse_means_pre_post = reverse_mean_change
  )

  es$info_used <- "mean_change_sd_single_group"

  return(es)
}

#' Convert the mean change and standard error of a single group
#'
#' @param mean_change_exp Mean change of the group
#' @param mean_change_se_exp Standard error of the mean change of the group
#' @param n_exp Number of participants in the group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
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
#' @param reverse_mean_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the standard error of the mean change into an SD, then computes
#' the effect sizes as [es_from_mean_change_sd_single_group()]
#' \deqn{SD = SE \times \sqrt{n}}
#'
#' The two formulas of `pre_post_to_smd` (Morris and DeShon, 2002) are described in
#' [es_from_mean_change_sd_single_group()].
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
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab MDw + Dw + Gw\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: Mean change and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mean_change_se_single_group
#'
#' @md
#'
#' @examples
#' es_from_mean_change_se_single_group(
#'   n_exp = 36,
#'   mean_change_exp = 8.4, mean_change_se_exp = 1.52,
#'   r_pre_post_exp = 0.2
#' )
es_from_mean_change_se_single_group <- function(mean_change_exp, mean_change_se_exp,
                                                 n_exp, r_pre_post_exp = 0.8,
                                                 smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                                 pre_post_to_smd = "cooper",
                                                 reverse_mean_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_change_exp", "mean_change_se_exp", "n_exp",
                        "r_pre_post_exp"), environment(), "es_from_mean_change_se_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_change_exp", "mean_change_se_exp", "n_exp", "r_pre_post_exp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "reverse_mean_change"),
                        environment(), "es_from_mean_change_se_single_group")
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change <- .read_flag_argument(reverse_mean_change, "reverse_mean_change",
                                             "es_from_mean_change_se_single_group")
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_change_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "mean_change",
    func_name = "es_from_mean_change_se_single_group"
  )

  es <- es_from_means_se_pre_post_single_group(
    mean_pre_exp = rep(0, length(mean_change_exp)),
    mean_exp = mean_change_exp,
    mean_pre_se_exp = rep(0, length(mean_change_exp)),
    mean_se_exp = mean_change_se_exp,
    n_exp = n_exp,
    r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    reverse_means_pre_post = reverse_mean_change
  )

  es$info_used <- "mean_change_se_single_group"

  return(es)
}

#' Convert the mean change and 95% CI of a single group
#'
#' @param mean_change_exp Mean change of the group
#' @param mean_change_ci_lo_exp Lower bound of the 95% CI of the mean change
#' @param mean_change_ci_up_exp Upper bound of the 95% CI of the mean change
#' @param n_exp Number of participants in the group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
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
#' @param max_asymmetry Largest asymmetry of a reported 95% CI, in percent (default 10). A
#'   larger asymmetry raises a warning and does not change the computation (the asymmetry is
#'   the difference between the two half-widths, in percent of their mean)
#' @param reverse_mean_change If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of the mean change into a standard error, then
#' computes the effect sizes as [es_from_mean_change_se_single_group()]
#' \deqn{SE = \frac{ci\_up - ci\_lo}{2 \times qt(0.975, n - 1)}}
#'
#' The two formulas of `pre_post_to_smd` (Morris and DeShon, 2002) are described in
#' [es_from_mean_change_sd_single_group()].
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @export es_from_mean_change_ci_single_group
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab MDw + Dw + Gw\cr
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
#' es_from_mean_change_ci_single_group(
#'   n_exp = 36,
#'   mean_change_exp = 8.4,
#'   mean_change_ci_lo_exp = 6.4, mean_change_ci_up_exp = 10.4,
#'   r_pre_post_exp = 0.2
#' )
es_from_mean_change_ci_single_group <- function(mean_change_exp,
                                                 mean_change_ci_lo_exp, mean_change_ci_up_exp,
                                                 n_exp, r_pre_post_exp = 0.8,
                                                 max_asymmetry = 10,
                                                 smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                                 pre_post_to_smd = "cooper",
                                                 reverse_mean_change,
                                                ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_change_exp", "mean_change_ci_lo_exp", "mean_change_ci_up_exp", "n_exp",
                        "r_pre_post_exp"), environment(), "es_from_mean_change_ci_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_change_exp", "mean_change_ci_lo_exp", "mean_change_ci_up_exp",
                          "n_exp", "r_pre_post_exp", "smd_to_cor", "smd_var",
                          "pre_post_to_smd", "reverse_mean_change",
                          "ci_level"),
                        environment(), "es_from_mean_change_ci_single_group")
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change <- .read_flag_argument(reverse_mean_change, "reverse_mean_change",
                                             "es_from_mean_change_ci_single_group")
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_change_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "mean_change",
    func_name = "es_from_mean_change_ci_single_group"
  )

  # The interval is checked here, under the name the caller typed: the pre/post route
  # named the follow-up mean it receives the change as (audit 2026-11-15, jE-06).
  .warn_ci_asymmetry(mean_change_exp, mean_change_ci_lo_exp, mean_change_ci_up_exp,
                     "mean_change_exp", max_asymmetry)

  es <- es_from_means_ci_pre_post_single_group(
    mean_pre_exp = rep(0, length(mean_change_exp)),
    mean_pre_ci_lo_exp = rep(0, length(mean_change_exp)),
    mean_pre_ci_up_exp = rep(0, length(mean_change_exp)),
    mean_exp = mean_change_exp,
    mean_ci_lo_exp = mean_change_ci_lo_exp,
    mean_ci_up_exp = mean_change_ci_up_exp,
    n_exp = n_exp,
    r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    max_asymmetry = Inf,
    reverse_means_pre_post = reverse_mean_change, ci_level = ci_level
  )

  es$info_used <- "mean_change_ci_single_group"

  return(es)
}

#' Convert the mean change and p-value of a single group
#'
#' @param mean_change_exp Mean change of the group
#' @param mean_change_pval_exp Two-sided p-value of the mean change of the group
#' @param n_exp Number of participants in the group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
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
#' @param reverse_mean_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the p-value of the mean change into a standard error, then
#' computes the effect sizes as [es_from_mean_change_se_single_group()]
#' \deqn{t = qt(p / 2, n - 1, lower.tail = FALSE) \qquad SE = |mean\_change / t|}
#'
#' The two formulas of `pre_post_to_smd` (Morris and DeShon, 2002) are described in
#' [es_from_mean_change_sd_single_group()].
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @export es_from_mean_change_pval_single_group
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab MDw + Dw + Gw\cr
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
#' es_from_mean_change_pval_single_group(
#'   n_exp = 36,
#'   mean_change_exp = 8.4, mean_change_pval_exp = 0.13,
#'   r_pre_post_exp = 0.8
#' )
es_from_mean_change_pval_single_group <- function(mean_change_exp, mean_change_pval_exp,
                                                   n_exp, r_pre_post_exp = 0.8,
                                                   smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                                   pre_post_to_smd = "cooper",
                                                   reverse_mean_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_change_exp", "mean_change_pval_exp", "n_exp",
                        "r_pre_post_exp"), environment(), "es_from_mean_change_pval_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  # every per-row argument recycled before qt() can recycle the p-value silently
  # (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("mean_change_exp", "mean_change_pval_exp", "n_exp", "r_pre_post_exp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "reverse_mean_change"),
                        environment(), "es_from_mean_change_pval_single_group")
  if (missing(reverse_mean_change)) reverse_mean_change <- rep(FALSE, length(mean_change_exp))
  reverse_mean_change <- .read_flag_argument(reverse_mean_change, "reverse_mean_change",
                                             "es_from_mean_change_pval_single_group")
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(mean_change_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "mean_change",
    func_name = "es_from_mean_change_pval_single_group"
  )

  mean_change_pval_exp <- .pval_or_na(mean_change_pval_exp)  # see .pval_or_na()
  t_stat <- qt(p = mean_change_pval_exp / 2, df = n_exp - 1, lower.tail = FALSE)
  mean_change_se <- abs(mean_change_exp / t_stat)

  es <- es_from_means_se_pre_post_single_group(
    mean_pre_exp = rep(0, length(mean_change_exp)),
    mean_exp = mean_change_exp,
    mean_pre_se_exp = rep(0, length(mean_change_exp)),
    mean_se_exp = mean_change_se,
    n_exp = n_exp,
    r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    reverse_means_pre_post = reverse_mean_change
  )

  es$info_used <- "mean_change_pval_single_group"

  return(es)
}

#' Convert the paired t statistic of a single group
#'
#' @param paired_t_exp Paired t statistic of the group, of the follow-up minus the baseline
#'   (see Details)
#' @param n_exp Number of participants in the group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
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
#' @param reverse_paired_t If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the paired t statistic of one group into a within-group Cohen's d
#' (Dw) and Hedges' g (Gw). The odds ratio (OR) and the correlations (R, Z) are converted
#' from the Cohen's d as in [es_from_cohen_d()].
#'
#' ## Sign of the t
#' The t is that of the follow-up minus the baseline. SPSS prints the t of the baseline minus
#' the follow-up when the baseline is entered first in the pair, so change its sign before
#' entering it.
#'
#' In [convert_df()], a t of the opposite sign to the mean change of its group gives no effect
#' size when it is above 2 in absolute value. Below, it keeps its effect size and the row carries a note.
#'
#' ## Standardizers
#' With `"cooper"` (the default, also `"morris_drm"`), the change is standardized on the
#' raw-score metric (Morris and DeShon, 2002). The estimate depends on the pre-post
#' correlation (0.8 when missing)
#' \deqn{d\_rm = paired\_t\_exp \times \sqrt{\frac{2(1 - r)}{n\_exp}} \qquad var(d\_rm) = \frac{2(1 - r)}{n\_exp} + \frac{d\_rm^2}{2 n\_exp}}
#'
#' With `"morris_dz"`, the change is divided by the SD of the change, and the pre-post
#' correlation is not used
#' \deqn{d\_z = \frac{paired\_t\_exp}{\sqrt{n\_exp}} \qquad var(d\_z) = \frac{1}{n\_exp} + \frac{d\_z^2}{2 n\_exp}}
#'
#' The Hedges' g is the Cohen's d times the small-sample correction J, and these variances
#' are those of the default `smd_var`. With `smd_var = "hedges_olkin"`, the variance of g
#' takes g in place of d in these formulas.
#'
#' ## Mean difference
#' The t statistic alone does not give the mean change, so `mdw` is `NA`. Use
#' [es_from_mean_change_sd_single_group()] when the mean change and its SD are reported.
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab Dw + Gw\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: Paired F- or t-test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_paired_t_single_group
#'
#' @md
#'
#' @examples
#' es_from_paired_t_single_group(
#'   paired_t_exp = 2.5,
#'   n_exp = 20,
#'   r_pre_post_exp = 0.7
#' )
es_from_paired_t_single_group <- function(paired_t_exp, n_exp, r_pre_post_exp = 0.8,
                                          smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                          pre_post_to_smd = "cooper",
                                          reverse_paired_t) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("paired_t_exp", "n_exp", "r_pre_post_exp"), environment(), "es_from_paired_t_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (missing(reverse_paired_t)) reverse_paired_t <- rep(FALSE, length(paired_t_exp))
  reverse_paired_t <- .read_flag_argument(reverse_paired_t, "reverse_paired_t", "es_from_paired_t_single_group")
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(paired_t_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8
  # A scalar reverse_paired_t (the natural "no row is reversed" call) made
  # ifelse(reverse_paired_t, -d, d) length 1, which was then recycled over the frame:
  # every row got row 1's d and g beside its own SE. The one route among 93 that
  # lacked the recycling line its siblings have (AUDIT-2026-09-07).
  # The method arguments are per-row too: a pre_post_to_smd or smd_var of length 2 over
  # 3 rows was recycled by rep_len() inside .paired_t_to_smd() (audit 2026-11-02b A-05).
  .a <- list(paired_t_exp = paired_t_exp, n_exp = n_exp,
             r_pre_post_exp = r_pre_post_exp, reverse_paired_t = reverse_paired_t,
             pre_post_to_smd = pre_post_to_smd, smd_var = smd_var, smd_to_cor = smd_to_cor)
  .a <- .recycle_rows(.a, do.call(.n_rows, unname(.a)), "es_from_paired_t_single_group")
  list2env(.a, environment())

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "paired_t",
    func_name = "es_from_paired_t_single_group"
  )

  r_pre_post_exp <- .guard_r_pre_post(r_pre_post_exp)

  # The morris_dz and morris_drm arithmetic is delegated to
  # .single_group_pre_post_to_smd() rather than written out again here, so that all
  # pre-post routes share one implementation. The n >= 2 guard and the qt(.975, n - 1)
  # intervals come from the kernel too. See .paired_t_to_smd() for how a paired t,
  # which carries no pre/post SDs, is expressed as an equivalent single-group problem.
  res <- .paired_t_to_smd(paired_t_exp, n_exp, r_pre_post_exp, pre_post_to_smd,
                          smd_var = .normalize_smd_var(smd_var))

  d       <- res[, "d"]
  d_var   <- res[, "var_d"]
  d_se    <- sqrt(d_var)
  d_ci_lo <- res[, "d_ci_lo"]
  d_ci_up <- res[, "d_ci_up"]
  g       <- res[, "g"]
  g_se    <- sqrt(res[, "var_g"])
  g_ci_lo <- res[, "g_ci_lo"]
  g_ci_up <- res[, "g_ci_up"]

  # md not recoverable from the t statistic alone
  md <- rep(NA_real_, length(paired_t_exp))
  md_se <- rep(NA_real_, length(paired_t_exp))
  md_ci_lo <- rep(NA_real_, length(paired_t_exp))
  md_ci_up <- rep(NA_real_, length(paired_t_exp))

  # r and z read the "borenstein" variance of d whatever smd_var says, as on the endpoint
  # routes (QJ2, jE-05, see .vd_for_cor())
  vd_cor <- .vd_for_cor(d_se, smd_var, function(i)
    .paired_t_to_smd(paired_t_exp[i], n_exp[i], r_pre_post_exp[i], pre_post_to_smd[i],
                     smd_var = "LS2")[, "var_d"], d = d)
  es <- .es_from_d(
    d = d, d_se = d_se, n_exp = n_exp, n_nexp = n_exp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_paired_t,
    vd_cor = vd_cor
  )

  es$d <- ifelse(reverse_paired_t, -d, d)
  es$d_se <- d_se
  es$d_ci_lo <- ifelse(reverse_paired_t, -d_ci_up, d_ci_lo)
  es$d_ci_up <- ifelse(reverse_paired_t, -d_ci_lo, d_ci_up)

  es$g <- ifelse(reverse_paired_t, -g, g)
  es$g_se <- g_se
  es$g_ci_lo <- ifelse(reverse_paired_t, -g_ci_up, g_ci_lo)
  es$g_ci_up <- ifelse(reverse_paired_t, -g_ci_lo, g_ci_up)
  es <- .ci_crit_set(es, "d", res[, "crit"])   # the kernel's quantile (interface I-A6)
  es <- .ci_crit_set(es, "g", res[, "crit"])
  # a d without a variance in either convention lends none (hD-03, see
  # es_from_means_sd_pre_post())
  es <- .blank_unsupported_se(es, !is.na(d) & is.na(vd_cor))

  # Named mdw, like the within-group mean difference of the sibling routes (these
  # columns were md; audit 2026-10-07). Not recoverable from the t statistic alone, so
  # always NA.
  es$mdw <- md
  es$mdw_se <- md_se
  es$mdw_ci_lo <- md_ci_lo
  es$mdw_ci_up <- md_ci_up

  es$info_used <- "paired_t_single_group"

  return(es)
}
