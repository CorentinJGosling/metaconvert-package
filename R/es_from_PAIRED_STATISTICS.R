#' Convert the paired t statistics of two independent groups into several effect size measures
#'
#' @param paired_t_exp Paired t-test value of the experimental/exposed group.
#' @param paired_t_nexp Paired t-test value of the non-experimental/non-exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. If missing, 0.8 is assumed.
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
#' @param reverse_paired_t a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function converts the paired t statistics of two independent groups into a Cohen's d (D) and Hedges' g (G) (Borenstein, 2009, table 12.2).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' Cohen's d is obtained with the following formulas (Borenstein, 2009, table 12.2,
#' for the estimates; Morris & DeShon, 2002, for the variances, which differ from those of
#' that table except at a pre-post correlation of 0.5):
#' \deqn{cohen\_d\_exp = paired\_t\_exp * \sqrt{\frac{2 * (1 - r\_pre\_post\_exp)}{n\_exp}}}
#' \deqn{cohen\_d\_nexp = paired\_t\_nexp * \sqrt{\frac{2 * (1 - r\_pre\_post\_nexp)}{n\_nexp}}}
#' \deqn{cohen\_d\_se\_exp = \sqrt{\frac{2 * (1 - r\_pre\_post\_exp)}{n\_exp} + \frac{d\_exp^2}{2 * n\_exp}}}
#' \deqn{cohen\_d\_se\_nexp = \sqrt{\frac{2 * (1 - r\_pre\_post\_nexp)}{n\_nexp} + \frac{d\_nexp^2}{2 * n\_nexp}}}
#' \deqn{cohen\_d = d\_exp - d\_nexp}
#' \deqn{d\_se = \sqrt{cohen\_d\_se\_exp^2 + cohen\_d\_se\_nexp^2}}
#'
#' When \code{pre_post_to_smd = "morris_dz"}, the mean difference is standardized by the standard deviation
#' of the change score and the pre-post correlation is not used (Morris & DeShon, 2002):
#' \deqn{cohen\_d\_exp = \frac{paired\_t\_exp}{\sqrt{n\_exp}}}
#' \deqn{cohen\_d\_nexp = \frac{paired\_t\_nexp}{\sqrt{n\_nexp}}}
#'
#' The Cohen's d obtained from a paired t-test strongly depends on the pre-post correlation.
#' When \code{r_pre_post_exp} / \code{r_pre_post_nexp} are missing, 0.8 is assumed; run
#' sensitivity analyses with other plausible values.
#'
#' There is no `pool_sd` argument: a paired t statistic gives each arm's ratio of mean change
#' to SD of change, but not the ratio of the two arms' SDs, so an SD pooled across arms
#' cannot be recovered. Each arm is standardized by its own SD and the two values are
#' subtracted; this matches the pooled version only when the arms' SDs are equal.
#' `summary(..., flags = TRUE)` adds an informational flag when such rows are pooled with
#' rows that use a pooled SD. If the arm SDs are reported, prefer
#' [es_from_means_sd_pre_post()] or [es_from_mean_change_sd()].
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
  reverse_paired_t[is.na(reverse_paired_t)] <- FALSE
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

  es <- .es_from_d(
    d = d, d_se = d_se, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_paired_t
  )

  es$g <- ifelse(reverse_paired_t, g_nexp - g_exp, g_exp - g_nexp)
  es$g_se <- sqrt(g_var_exp + g_var_nexp)
  es$g_ci_lo <- es$g - qt(.975, n_exp + n_nexp - 2) * es$g_se
  es$g_ci_up <- es$g + qt(.975, n_exp + n_nexp - 2) * es$g_se
  es <- .blank_unsupported_se(es, !is.na(d) & is.na(d_se))

  es$info_used <- "paired_t"
  return(es)
}

#' Convert the p-values of paired t tests of two independent groups into several effect size measures
#'
#' @param paired_t_pval_exp P-value of the paired t-test value of the experimental/exposed group.
#' @param paired_t_pval_nexp P-value of the paired t-test value of the non-experimental/non-exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. If missing, 0.8 is assumed.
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
#' @param reverse_paired_t_pval a logical value indicating whether the direction of generated effect sizes should be flipped.
#' @param reverse_paired_t_pval_exp logical; \code{TRUE} if the experimental/exposed group
#'   changed in the negative direction. A two-sided p-value has no sign, so this is the
#'   only way to give that arm's direction (see Details).
#' @param reverse_paired_t_pval_nexp logical; \code{TRUE} if the non-experimental/non-exposed
#'   group changed in the negative direction (see Details).
#'
#' @details
#' This function converts the p-values of the paired t tests of two independent groups into a Cohen's d (D) and Hedges' g (G) (Borenstein, 2009, table 12.2).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' To estimate Cohen's d, the p-values are first converted into paired t-test values:
#' \deqn{paired\_t\_exp = qt(\frac{paired\_t\_pval\_exp}{2}, df = n\_exp - 1, lower.tail = FALSE)}
#' \deqn{paired\_t\_nexp = qt(\frac{paired\_t\_pval\_nexp}{2}, df = n\_nexp - 1, lower.tail = FALSE)}
#'
#' which are then converted into a Cohen's d (Borenstein, 2009, table 12.2):
#' \deqn{cohen\_d\_exp = paired\_t\_exp * \sqrt{\frac{2 * (1 - r\_pre\_post\_exp)}{n\_exp}}}
#' \deqn{cohen\_d\_nexp = paired\_t\_nexp * \sqrt{\frac{2 * (1 - r\_pre\_post\_nexp)}{n\_nexp}}}
#'
#' A two-sided p-value carries no sign: the quantile above returns \eqn{|t|}, so only
#' the size of each arm's change is recovered, and the function assumes that both arms
#' moved in the same direction. The between-group estimate is
#' \eqn{cohen\_d = d\_exp - d\_nexp}. If the control arm in fact moved the other way (it
#' deteriorated while the treatment arm improved, an ordinary trial result), the correct
#' contrast is \eqn{|d\_exp| + |d\_nexp|}, and the function returns
#' \eqn{\frac{|d\_exp| - |d\_nexp|}{|d\_exp| + |d\_nexp|}}{(|d_exp| - |d_nexp|)/(|d_exp| + |d_nexp|)}
#' of it: zero when the two arms changed by the same amount, and the wrong sign when the
#' control arm changed more. The reported statistics cannot reveal this, and no quality
#' flag detects it.
#'
#' Mark an arm that moved down with `reverse_paired_t_pval_exp` or
#' `reverse_paired_t_pval_nexp`: they flip the sign of that arm's t before the contrast is
#' formed, on a direct call as in [convert_df()]. `reverse_paired_t_pval` flips the whole
#' contrast instead, so it cannot express two arms moving apart. When signed t values are
#' reported, use [es_from_paired_t()]; the [es_from_mean_change_pval()] family carries the
#' direction in the sign of the mean change.
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d()].
#'
#' @note
#' Both arms are assumed to have changed in the same direction, and a two-sided p-value can neither
#' confirm nor refute that. Use \code{\link{es_from_paired_t}()} with signed t values, the
#' \code{es_from_mean_change_*} family, or the per-arm \code{reverse_paired_t_pval_exp} /
#' \code{reverse_paired_t_pval_nexp} flags when the arms diverge.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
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
  reverse_paired_t_pval[is.na(reverse_paired_t_pval)] <- FALSE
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

#' Convert the paired F statistics of two independent groups into several effect size measures
#'
#' @param paired_f_exp Paired ANOVA F value of the experimental/exposed group.
#' @param paired_f_nexp Paired ANOVA F value of the non-experimental/non-exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. If missing, 0.8 is assumed.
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
#' @param reverse_paired_f a logical value indicating whether the direction of generated effect sizes should be flipped.
#' @param reverse_paired_f_exp logical; \code{TRUE} if the experimental/exposed group
#'   changed in the negative direction. A paired F value has no sign, so this is the only
#'   way to give that arm's direction (see Details).
#' @param reverse_paired_f_nexp logical; \code{TRUE} if the non-experimental/non-exposed
#'   group changed in the negative direction (see Details).
#'
#' @details
#' This function converts the paired F statistics of two independent groups into a Cohen's d (D) and Hedges' g (G) (Borenstein, 2009, table 12.2).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' To estimate Cohen's d, the paired F values are first converted into paired t-test values:
#' \deqn{paired\_t\_exp = \sqrt{paired\_f\_exp}}
#' \deqn{paired\_t\_nexp = \sqrt{paired\_f\_nexp}}
#'
#' A paired F value carries no sign: it is the square of the paired t, so the square
#' roots above return \eqn{|t|}: only the size of each arm's change is recovered, and the
#' function assumes that both arms moved in the same direction. The between-group
#' estimate is \eqn{cohen\_d = d\_exp - d\_nexp}. If the control arm in fact moved the
#' other way (it deteriorated while the treatment arm improved, an ordinary trial result),
#' the correct contrast is \eqn{|d\_exp| + |d\_nexp|}, and the function returns
#' \eqn{\frac{|d\_exp| - |d\_nexp|}{|d\_exp| + |d\_nexp|}}{(|d_exp| - |d_nexp|)/(|d_exp| + |d_nexp|)}
#' of it: zero when the two arms changed by the same amount, and the wrong sign when the
#' control arm changed more. The reported statistics cannot reveal this, and no quality
#' flag detects it.
#'
#' Mark an arm that moved down with `reverse_paired_f_exp` or `reverse_paired_f_nexp`:
#' they flip the sign of that arm's t before the contrast is formed, on a direct call as
#' in [convert_df()]. `reverse_paired_f` flips the whole contrast instead, so it cannot
#' express two arms moving apart. When signed t values are reported, use
#' [es_from_paired_t()]; the `es_from_mean_change_*` family carries the direction in the
#' sign of the mean change.
#'
#' The remaining effect size measures are then derived as in [es_from_paired_t()].
#'
#' @note
#' Both arms are assumed to have changed in the same direction, and a paired F value can neither
#' confirm nor refute that. Use \code{\link{es_from_paired_t}()} with signed t values, the
#' \code{es_from_mean_change_*} family, or the per-arm \code{reverse_paired_f_exp} /
#' \code{reverse_paired_f_nexp} flags when the arms diverge.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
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
  reverse_paired_f[is.na(reverse_paired_f)] <- FALSE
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

#' Convert the p-values of paired F tests of two independent groups into several effect size measures
#'
#' @param paired_f_pval_exp P-value of the paired ANOVA F of the experimental/exposed group.
#' @param paired_f_pval_nexp P-value of the paired ANOVA F of the non-experimental/non-exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param r_pre_post_exp correlation between baseline and follow-up scores in the
#'   experimental/exposed group. If missing, 0.8 is assumed.
#' @param r_pre_post_nexp correlation between baseline and follow-up scores in the
#'   non-experimental/non-exposed group. If missing, 0.8 is assumed.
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
#' @param reverse_paired_f_pval a logical value indicating whether the direction of generated effect sizes should be flipped.
#' @param reverse_paired_f_pval_exp logical; \code{TRUE} if the experimental/exposed group
#'   changed in the negative direction. A two-sided p-value has no sign, so this is the
#'   only way to give that arm's direction (see Details).
#' @param reverse_paired_f_pval_nexp logical; \code{TRUE} if the non-experimental/non-exposed
#'   group changed in the negative direction (see Details).
#'
#' @details
#' This function converts the p-values of the paired F tests of two independent groups into a Cohen's d (D) and Hedges' g (G) (Borenstein, 2009, table 12.2).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' To estimate Cohen's d, the p-values are first converted into paired t-test values:
#' \deqn{paired\_t\_exp = qt(\frac{paired\_f\_pval\_exp}{2}, df = n\_exp - 1, lower.tail = FALSE)}
#' \deqn{paired\_t\_nexp = qt(\frac{paired\_f\_pval\_nexp}{2}, df = n\_nexp - 1, lower.tail = FALSE)}
#'
#' which are then converted into a Cohen's d (Borenstein, 2009, table 12.2):
#' \deqn{cohen\_d\_exp = paired\_t\_exp * \sqrt{\frac{2 * (1 - r\_pre\_post\_exp)}{n\_exp}}}
#' \deqn{cohen\_d\_nexp = paired\_t\_nexp * \sqrt{\frac{2 * (1 - r\_pre\_post\_nexp)}{n\_nexp}}}
#'
#' A two-sided p-value carries no sign: the quantile above returns \eqn{|t|}, so only
#' the size of each arm's change is recovered, and the function assumes that both arms
#' moved in the same direction. The between-group estimate is
#' \eqn{cohen\_d = d\_exp - d\_nexp}. If the control arm in fact moved the other way (it
#' deteriorated while the treatment arm improved, an ordinary trial result), the correct
#' contrast is \eqn{|d\_exp| + |d\_nexp|}, and the function returns
#' \eqn{\frac{|d\_exp| - |d\_nexp|}{|d\_exp| + |d\_nexp|}}{(|d_exp| - |d_nexp|)/(|d_exp| + |d_nexp|)}
#' of it: zero when the two arms changed by the same amount, and the wrong sign when the
#' control arm changed more. The reported statistics cannot reveal this, and no quality
#' flag detects it.
#'
#' Mark an arm that moved down with `reverse_paired_f_pval_exp` or
#' `reverse_paired_f_pval_nexp`: they flip the sign of that arm's t before the contrast is
#' formed, on a direct call as in [convert_df()]. `reverse_paired_f_pval` flips the whole
#' contrast instead, so it cannot express two arms moving apart. When signed t values are
#' reported, use [es_from_paired_t()]; the [es_from_mean_change_pval()] family carries the
#' direction in the sign of the mean change.
#'
#' The remaining effect size measures are then derived as in [es_from_paired_t()].
#'
#' @note
#' Both arms are assumed to have changed in the same direction, and a two-sided p-value can neither
#' confirm nor refute that. Use \code{\link{es_from_paired_t}()} with signed t values, the
#' \code{es_from_mean_change_*} family, or the per-arm \code{reverse_paired_f_pval_exp} /
#' \code{reverse_paired_f_pval_nexp} flags when the arms diverge.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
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
  reverse_paired_f_pval[is.na(reverse_paired_f_pval)] <- FALSE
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
