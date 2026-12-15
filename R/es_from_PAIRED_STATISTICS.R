#' Convert the paired t statistics of two groups
#'
#' @param paired_t_exp Paired t statistic of the exposed group, of the follow-up minus the
#'   baseline (see Details)
#' @param paired_t_nexp Paired t statistic of the non-exposed group, of the follow-up minus the
#'   baseline
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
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
#' The function converts the paired t statistic of each group into a within-group Cohen's
#' d, and returns their difference as a Cohen's d (D) and a Hedges' g (G). The odds ratio
#' (OR) and the correlations (R, Z) are converted from the Cohen's d as in
#' [es_from_cohen_d()].
#'
#' ## Sign of the t
#' The t of each group is that of the follow-up minus the baseline. SPSS prints the t of the
#' baseline minus the follow-up when the baseline is entered first in the pair, so change its
#' sign before entering it.
#'
#' In [convert_df()], a t of the opposite sign to the mean change of its group gives no effect
#' size when it is above 2 in absolute value. Below, it keeps its effect size and the row carries a note.
#'
#' ## Standardizers
#' The estimates follow Borenstein (2009, table 12.2). The variances follow Morris and
#' DeShon (2002), and they differ from those of the table except at a pre-post correlation
#' of 0.5
#' \deqn{d\_exp = paired\_t\_exp \times \sqrt{\frac{2(1 - r\_pre\_post\_exp)}{n\_exp}} \qquad var(d\_exp) = \frac{2(1 - r\_pre\_post\_exp)}{n\_exp} + \frac{d\_exp^2}{2 n\_exp}}
#' \deqn{cohen\_d = d\_exp - d\_nexp \qquad var(cohen\_d) = var(d\_exp) + var(d\_nexp)}
#'
#' Under the default `"cooper"`, the effect size depends strongly on the pre-post
#' correlation (0.8 when missing). Run sensitivity analyses with other plausible values.
#'
#' With `pre_post_to_smd = "morris_dz"`, each change is divided by the SD of the change, and
#' the pre-post correlation is not used (Morris and DeShon, 2002)
#' \deqn{d\_exp = \frac{paired\_t\_exp}{\sqrt{n\_exp}}}
#'
#' ## One SD per group
#' The function has no `pool_sd` argument, because a paired t statistic gives the ratio of
#' the mean change to the SD of the change in each group, not the ratio of the two SDs. Each
#' group is standardized by its own SD, and the result equals the pooled version only when
#' the SDs of the groups are equal.
#'
#' When the SDs of the groups are reported, prefer [es_from_means_sd_pre_post()] or
#' [es_from_mean_change_sd()].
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
#'  \code{natural effect size measure} \tab D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: Paired F- or t-test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @export es_from_paired_t
#'
#' @md
#'
#' @examples
#' es_from_paired_t(paired_t_exp = 2.1, paired_t_nexp = 4.2, n_exp = 20, n_nexp = 22)
es_from_paired_t <- function(paired_t_exp, paired_t_nexp, n_exp, n_nexp,
                             r_pre_post_exp, r_pre_post_nexp,
                             smd_to_cor = "viechtbauer", smd_var = "borenstein",
                             pre_post_to_smd = "cooper",
                             reverse_paired_t) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("paired_t_exp", "paired_t_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_paired_t")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # per-row arguments are recycled to the row count (see .recycle_rows()): a scalar
  # paired_t_exp beside a vector n used to truncate g to row 1 through ifelse(). The two
  # correlations and the reverse flag are per-row too: a vector r beside a scalar t gave
  # every row row 1's g and g interval (and a length-2 r was recycled over 3 rows); the
  # paired t_pval / F / F_pval routes delegate here, so they are covered as well.
  # The method arguments are per-row too: a pre_post_to_smd of length 2 over 3 rows
  # was recycled by rep_len() inside .paired_t_to_smd() (audit 2026-11-02b A-05).
  .recycle_present_args(c("paired_t_exp", "paired_t_nexp", "n_exp", "n_nexp",
                          "r_pre_post_exp", "r_pre_post_nexp", "smd_to_cor", "smd_var",
                          "pre_post_to_smd", "reverse_paired_t"),
                        environment(), "es_from_paired_t")
  if (missing(reverse_paired_t)) reverse_paired_t <- rep(FALSE, length(paired_t_exp))
  reverse_paired_t <- .read_flag_argument(reverse_paired_t, "reverse_paired_t", "es_from_paired_t")
  if (length(reverse_paired_t) == 1) reverse_paired_t = c(rep(reverse_paired_t, length(paired_t_exp)))
  if (length(reverse_paired_t) != length(paired_t_exp)) stop("The length of the 'reverse_paired_t' argument is incorrectly specified.")

  pre_post_to_smd <- .validate_pre_post_to_smd(
    pre_post_to_smd,
    allowed_methods = c("morris_drm", "morris_dz"),
    context = "paired_t",
    func_name = "es_from_paired_t"
  )

  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(paired_t_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(paired_t_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  r_pre_post_exp <- .guard_r_pre_post(r_pre_post_exp)
  r_pre_post_nexp <- .guard_r_pre_post(r_pre_post_nexp)

  # The morris_dz and morris_drm arithmetic is delegated to
  # .single_group_pre_post_to_smd() rather than written out again here, so that the
  # paired-t and mean-change routes return identical SEs by construction rather than by
  # both copies being kept in step.
  smd_var_k <- .normalize_smd_var(smd_var)
  res_exp  <- .paired_t_to_smd(paired_t_exp,  n_exp,  r_pre_post_exp,  pre_post_to_smd, smd_var_k)
  res_nexp <- .paired_t_to_smd(paired_t_nexp, n_nexp, r_pre_post_nexp, pre_post_to_smd, smd_var_k)

  d_exp <- res_exp[, "d"];   d_var_exp <- res_exp[, "var_d"]
  d_nexp <- res_nexp[, "d"]; d_var_nexp <- res_nexp[, "var_d"]
  g_exp <- res_exp[, "g"];   g_var_exp <- res_exp[, "var_g"]
  g_nexp <- res_nexp[, "g"]; g_var_nexp <- res_nexp[, "var_g"]

  d <- d_exp - d_nexp
  d_se <- sqrt(d_var_exp + d_var_nexp)

  # r and z read the "borenstein" variance of d whatever smd_var says, as on the endpoint
  # routes (QJ2, jE-05, see .vd_for_cor())
  vd_cor <- .vd_for_cor(d_se, smd_var_k, function(i) {
    method <- rep_len(pre_post_to_smd, length(d))[i]   # a default method is length 1
    ls2 <- function(t, n, r) .paired_t_to_smd(t[i], n[i], r[i], method,
                                              smd_var = "LS2")[, "var_d"]
    ls2(paired_t_exp, n_exp, r_pre_post_exp) + ls2(paired_t_nexp, n_nexp, r_pre_post_nexp)
  }, d = d)
  es <- .es_from_d(
    d = d, d_se = d_se, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_paired_t,
    vd_cor = vd_cor
  )

  es$g <- ifelse(reverse_paired_t, g_nexp - g_exp, g_exp - g_nexp)
  es$g_se <- sqrt(g_var_exp + g_var_nexp)
  es$g_ci_lo <- es$g - qt(.975, n_exp + n_nexp - 2) * es$g_se
  es$g_ci_up <- es$g + qt(.975, n_exp + n_nexp - 2) * es$g_se
  es <- .ci_crit_set(es, "g", suppressWarnings(qt(.975, n_exp + n_nexp - 2)))   # I-A6
  # a d without a variance in either convention lends none (hD-03, see
  # es_from_means_sd_pre_post())
  es <- .blank_unsupported_se(es, !is.na(d) & is.na(vd_cor))

  es$info_used <- "paired_t"
  return(es)
}

#' Convert the p-values of the paired t tests of two groups
#'
#' @param paired_t_pval_exp Two-sided p-value of the paired t test of the exposed group
#' @param paired_t_pval_nexp Two-sided p-value of the paired t test of the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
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
#' @param reverse_paired_t_pval If `TRUE`, the direction of the effect sizes is reversed
#' @param reverse_paired_t_pval_exp If `TRUE`, the exposed group changed in the negative
#'   direction. A two-sided p-value has no sign, so this flag is the only way to give the
#'   direction of that group (see Details)
#' @param reverse_paired_t_pval_nexp If `TRUE`, the non-exposed group changed in the
#'   negative direction (see Details)
#'
#' @details
#' The function converts the p-value of each paired t test into a t statistic, then
#' computes the effect sizes as [es_from_paired_t()] (Borenstein, 2009, table 12.2)
#' \deqn{paired\_t = qt(p / 2, n - 1, lower.tail = FALSE)}
#'
#' The two formulas of `pre_post_to_smd` (Morris and DeShon, 2002) are described in
#' [es_from_paired_t()]
#'
#' ## Direction of the change
#' A two-sided p-value has no sign, so only the size of the change of each group is
#' recovered. The function assumes that both groups moved in the same direction, and no check
#' of the package can detect when they did not.
#'
#' If the non-exposed group moved the other way, the correct contrast is
#' \eqn{|d\_exp| + |d\_nexp|} and the function returns \eqn{|d\_exp| - |d\_nexp|}. This is
#' 0 when the two groups changed by the same amount, and of the wrong sign when the non-exposed
#' group changed more.
#'
#' Mark a group that moved down with `reverse_paired_t_pval_exp` or
#' `reverse_paired_t_pval_nexp`. These flags flip the sign of the t of that group before the
#' difference, in a direct call as in [convert_df()].
#'
#' `reverse_paired_t_pval` flips the whole contrast, so it cannot express two groups moving
#' apart. When signed t statistics are reported, use [es_from_paired_t()].
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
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
#'  \code{natural effect size measure} \tab D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: Paired F- or t-test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_paired_t_pval
#'
#' @md
#'
#' @examples
#' es_from_paired_t_pval(paired_t_pval_exp = 0.4, paired_t_pval_nexp = 0.01, n_exp = 19, n_nexp = 22)
es_from_paired_t_pval <- function(paired_t_pval_exp, paired_t_pval_nexp, n_exp, n_nexp,
                                  r_pre_post_exp, r_pre_post_nexp,
                                  smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                  pre_post_to_smd = "cooper",
                                  reverse_paired_t_pval,
                                  reverse_paired_t_pval_exp,
                                  reverse_paired_t_pval_nexp) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("paired_t_pval_exp", "paired_t_pval_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_paired_t_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument, the three direction flags included, recycled first: a flag
  # vector beside scalar p-values was refused (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("paired_t_pval_exp", "paired_t_pval_nexp", "n_exp", "n_nexp",
                          "r_pre_post_exp", "r_pre_post_nexp", "smd_to_cor", "smd_var",
                          "pre_post_to_smd", "reverse_paired_t_pval",
                          "reverse_paired_t_pval_exp", "reverse_paired_t_pval_nexp"),
                        environment(), "es_from_paired_t_pval")
  if (missing(reverse_paired_t_pval)) reverse_paired_t_pval <- rep(FALSE, length(paired_t_pval_exp))
  reverse_paired_t_pval <- .read_flag_argument(reverse_paired_t_pval, "reverse_paired_t_pval",
                                               "es_from_paired_t_pval")
  reverse_paired_t_pval_exp <- .arm_direction_flag(
    if (missing(reverse_paired_t_pval_exp)) NULL else reverse_paired_t_pval_exp,
    length(paired_t_pval_exp), "reverse_paired_t_pval_exp"
  )
  reverse_paired_t_pval_nexp <- .arm_direction_flag(
    if (missing(reverse_paired_t_pval_nexp)) NULL else reverse_paired_t_pval_nexp,
    length(paired_t_pval_exp), "reverse_paired_t_pval_nexp"
  )
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(paired_t_pval_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(paired_t_pval_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  # p <= 0 inverts to t = Inf; p = 1 is the ordinary t = 0 and is kept (see .pval_or_na()).
  paired_t_pval_exp <- .pval_or_na(paired_t_pval_exp, se_from_ratio = FALSE)
  paired_t_pval_nexp <- .pval_or_na(paired_t_pval_nexp, se_from_ratio = FALSE)
  paired_t_exp <- qt(p = paired_t_pval_exp / 2, df = n_exp - 1, lower.tail = FALSE)

  paired_t_nexp <- qt(p = paired_t_pval_nexp / 2, df = n_nexp - 1, lower.tail = FALSE)

  # A two-sided p-value is unsigned, so both quantiles above are |t|. The per-arm flags
  # are the only way to say that an arm moved down; without them the contrast
  # d_exp - d_nexp assumes the two arms moved the same way (see the details section).
  paired_t_exp <- ifelse(reverse_paired_t_pval_exp, -paired_t_exp, paired_t_exp)
  paired_t_nexp <- ifelse(reverse_paired_t_pval_nexp, -paired_t_nexp, paired_t_nexp)

  es <- es_from_paired_t(
    paired_t_exp = paired_t_exp, paired_t_nexp = paired_t_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    reverse_paired_t = reverse_paired_t_pval
  )

  es$info_used <- "paired_t_pval"
  return(es)
}

#' Convert the paired F statistics of two groups
#'
#' @param paired_f_exp F statistic of the paired ANOVA of the exposed group
#' @param paired_f_nexp F statistic of the paired ANOVA of the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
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
#' @param reverse_paired_f If `TRUE`, the direction of the effect sizes is reversed
#' @param reverse_paired_f_exp If `TRUE`, the exposed group changed in the negative
#'   direction. A paired F statistic has no sign, so this flag is the only way to give the
#'   direction of that group (see Details)
#' @param reverse_paired_f_nexp If `TRUE`, the non-exposed group changed in the negative
#'   direction (see Details)
#'
#' @details
#' The function converts the F statistic of each paired ANOVA into a t statistic, then
#' computes the effect sizes as [es_from_paired_t()] (Borenstein, 2009, table 12.2)
#' \deqn{paired\_t = \sqrt{paired\_f}}
#'
#' The two formulas of `pre_post_to_smd` (Morris and DeShon, 2002) are described in
#' [es_from_paired_t()]
#'
#' ## Direction of the change
#' A paired F statistic is the square of the paired t and has no sign, so only the size of
#' the change of each group is recovered. The function assumes that both groups moved in the
#' same direction, and no check of the package can detect when they did not.
#'
#' If the non-exposed group moved the other way, the correct contrast is
#' \eqn{|d\_exp| + |d\_nexp|} and the function returns \eqn{|d\_exp| - |d\_nexp|}. This is
#' 0 when the two groups changed by the same amount, and of the wrong sign when the non-exposed
#' group changed more.
#'
#' Mark a group that moved down with `reverse_paired_f_exp` or `reverse_paired_f_nexp`.
#' These flags flip the sign of the t of that group before the difference, in a direct call
#' as in [convert_df()].
#'
#' `reverse_paired_f` flips the whole contrast, so it cannot express two groups moving apart.
#' When signed t statistics are reported, use [es_from_paired_t()].
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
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
#'  \code{natural effect size measure} \tab D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: Paired F- or t-test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_paired_f
#'
#' @md
#'
#' @examples
#' es_from_paired_f(paired_f_exp = 2.1, paired_f_nexp = 4.2, n_exp = 20, n_nexp = 22)
es_from_paired_f <- function(paired_f_exp, paired_f_nexp, n_exp, n_nexp,
                             r_pre_post_exp, r_pre_post_nexp,
                             smd_to_cor = "viechtbauer", smd_var = "borenstein",
                             pre_post_to_smd = "cooper",
                             reverse_paired_f,
                             reverse_paired_f_exp,
                             reverse_paired_f_nexp) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("paired_f_exp", "paired_f_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_paired_f")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument, the three direction flags included, recycled first: a flag
  # vector beside scalar F values was refused (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("paired_f_exp", "paired_f_nexp", "n_exp", "n_nexp",
                          "r_pre_post_exp", "r_pre_post_nexp", "smd_to_cor", "smd_var",
                          "pre_post_to_smd", "reverse_paired_f", "reverse_paired_f_exp",
                          "reverse_paired_f_nexp"),
                        environment(), "es_from_paired_f")
  paired_f_exp <- .nonneg_or_na(paired_f_exp)   # an F cannot be negative
  paired_f_nexp <- .nonneg_or_na(paired_f_nexp)
  if (missing(reverse_paired_f)) reverse_paired_f <- rep(FALSE, length(paired_f_exp))
  reverse_paired_f <- .read_flag_argument(reverse_paired_f, "reverse_paired_f", "es_from_paired_f")
  reverse_paired_f_exp <- .arm_direction_flag(
    if (missing(reverse_paired_f_exp)) NULL else reverse_paired_f_exp,
    length(paired_f_exp), "reverse_paired_f_exp"
  )
  reverse_paired_f_nexp <- .arm_direction_flag(
    if (missing(reverse_paired_f_nexp)) NULL else reverse_paired_f_nexp,
    length(paired_f_exp), "reverse_paired_f_nexp"
  )
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(paired_f_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(paired_f_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8


  paired_t_exp <- sqrt(paired_f_exp)

  paired_t_nexp <- sqrt(paired_f_nexp)

  # An F is the square of the t, so both square roots above are |t|. The per-arm flags
  # are the only way to say that an arm moved down; without them the contrast
  # d_exp - d_nexp assumes the two arms moved the same way (see the details section).
  paired_t_exp <- ifelse(reverse_paired_f_exp, -paired_t_exp, paired_t_exp)
  paired_t_nexp <- ifelse(reverse_paired_f_nexp, -paired_t_nexp, paired_t_nexp)

  es <- es_from_paired_t(
    paired_t_exp = paired_t_exp, paired_t_nexp = paired_t_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp,
    r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    reverse_paired_t = reverse_paired_f
  )

  es$info_used <- "paired_f"
  return(es)
}

#' Convert the p-values of the paired F tests of two groups
#'
#' @param paired_f_pval_exp P-value of the F test of the paired ANOVA of the exposed group
#' @param paired_f_pval_nexp P-value of the F test of the paired ANOVA of the non-exposed
#'   group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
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
#' @param reverse_paired_f_pval If `TRUE`, the direction of the effect sizes is reversed
#' @param reverse_paired_f_pval_exp If `TRUE`, the exposed group changed in the negative
#'   direction. A p-value has no sign, so this flag is the only way to give the direction
#'   of that group (see Details)
#' @param reverse_paired_f_pval_nexp If `TRUE`, the non-exposed group changed in the
#'   negative direction (see Details)
#'
#' @details
#' The function converts the p-value of each paired ANOVA into a t statistic, then computes
#' the effect sizes as [es_from_paired_t()] (Borenstein, 2009, table 12.2)
#' \deqn{paired\_t = qt(p / 2, n - 1, lower.tail = FALSE)}
#'
#' The two formulas of `pre_post_to_smd` (Morris and DeShon, 2002) are described in
#' [es_from_paired_t()]
#'
#' ## Direction of the change
#' A p-value has no sign, so only the size of the change of each group is recovered. The
#' function assumes that both groups moved in the same direction, and no check of the package
#' can detect when they did not.
#'
#' If the non-exposed group moved the other way, the correct contrast is
#' \eqn{|d\_exp| + |d\_nexp|} and the function returns \eqn{|d\_exp| - |d\_nexp|}. This is
#' 0 when the two groups changed by the same amount, and of the wrong sign when the non-exposed
#' group changed more.
#'
#' Mark a group that moved down with `reverse_paired_f_pval_exp` or
#' `reverse_paired_f_pval_nexp`. These flags flip the sign of the t of that group before the
#' difference, in a direct call as in [convert_df()].
#'
#' `reverse_paired_f_pval` flips the whole contrast, so it cannot express two groups moving
#' apart. When signed t statistics are reported, use [es_from_paired_t()].
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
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
#'  \code{natural effect size measure} \tab D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: Paired F- or t-test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_paired_f_pval
#'
#' @md
#'
#' @examples
#' es_from_paired_f_pval(paired_f_pval_exp = 0.4, paired_f_pval_nexp = 0.01, n_exp = 19, n_nexp = 22)
es_from_paired_f_pval <- function(paired_f_pval_exp, paired_f_pval_nexp, n_exp, n_nexp,
                                  r_pre_post_exp, r_pre_post_nexp,
                                  smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                  pre_post_to_smd = "cooper",
                                  reverse_paired_f_pval,
                                  reverse_paired_f_pval_exp,
                                  reverse_paired_f_pval_nexp) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("paired_f_pval_exp", "paired_f_pval_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_paired_f_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument, the three direction flags included, recycled first: a flag
  # vector beside scalar p-values was refused (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("paired_f_pval_exp", "paired_f_pval_nexp", "n_exp", "n_nexp",
                          "r_pre_post_exp", "r_pre_post_nexp", "smd_to_cor", "smd_var",
                          "pre_post_to_smd", "reverse_paired_f_pval",
                          "reverse_paired_f_pval_exp", "reverse_paired_f_pval_nexp"),
                        environment(), "es_from_paired_f_pval")
  if (missing(reverse_paired_f_pval)) reverse_paired_f_pval <- rep(FALSE, length(paired_f_pval_exp))
  reverse_paired_f_pval <- .read_flag_argument(reverse_paired_f_pval, "reverse_paired_f_pval",
                                               "es_from_paired_f_pval")
  # A two-sided p-value is unsigned, so the per-arm flags are the only way to say that an
  # arm moved down. They are handed straight to es_from_paired_t_pval(), which flips that
  # arm's recovered t before the contrast is formed (see the details section).
  reverse_paired_f_pval_exp <- .arm_direction_flag(
    if (missing(reverse_paired_f_pval_exp)) NULL else reverse_paired_f_pval_exp,
    length(paired_f_pval_exp), "reverse_paired_f_pval_exp"
  )
  reverse_paired_f_pval_nexp <- .arm_direction_flag(
    if (missing(reverse_paired_f_pval_nexp)) NULL else reverse_paired_f_pval_nexp,
    length(paired_f_pval_exp), "reverse_paired_f_pval_nexp"
  )
  if (missing(r_pre_post_nexp)) r_pre_post_nexp <- rep(0.8, length(paired_f_pval_exp))
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8
  if (missing(r_pre_post_exp)) r_pre_post_exp <- rep(0.8, length(paired_f_pval_exp))
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  es <- es_from_paired_t_pval(
    paired_t_pval_exp = paired_f_pval_exp,
    paired_t_pval_nexp = paired_f_pval_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp,
    r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor,
    smd_var = smd_var,
    pre_post_to_smd = pre_post_to_smd,
    reverse_paired_t_pval = reverse_paired_f_pval,
    reverse_paired_t_pval_exp = reverse_paired_f_pval_exp,
    reverse_paired_t_pval_nexp = reverse_paired_f_pval_nexp
  )

  es$info_used <- "paired_f_pval"
  return(es)
}
