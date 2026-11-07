#' Convert an eta-squared value to various effect size measures
#'
#' @param etasq eta-squared of the group effect in a one-way, two-group ANOVA,
#'   \eqn{SS_{effect} / SS_{total}} (see Details).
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
#' @param reverse_etasq a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function first computes a Cohen's d (D) and Hedges' g (G)
#' from the eta squared of a binary predictor (ANOVA model).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' In a one-way, two-group ANOVA, eta-squared equals the partial eta-squared
#' \eqn{SS_{effect} / (SS_{effect} + SS_{error})}, so either label is correct here. The
#' model must be one-way: a partial eta-squared from a factorial ANOVA has fewer error
#' degrees of freedom than \eqn{n\_exp + n\_nexp - 2} and is defined on that model's
#' residual SD, so it would be overstated here. Use the group means and SDs instead. For
#' an ANCOVA, use [es_from_etasq_adj()], which requires the partial form.
#'
#' To estimate Cohen's d, the exact one-way, two-group identity
#' \eqn{\eta^2 = F / (F + df_{err})} is inverted (with \eqn{df_{err} = n\_exp + n\_nexp - 2})
#' and the result fed to Cohen's d from F (Borenstein, 2009, table 12.1):
#' \deqn{d = \sqrt{\frac{etasq}{1 - etasq} * (n\_exp + n\_nexp - 2) * (\frac{1}{n\_exp} + \frac{1}{n\_nexp})}}
#'
#' Because this expression carries both arm sizes it is exact for unequal groups, and
#' returns the same value as \code{\link{es_from_anova_f}()} and
#' \code{\link{es_from_pt_bis_r}()} applied to the same study.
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
#'  \code{required input data} \tab See 'ANOVA, t-test, or point-bis correlation'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' Cohen, J. (1988). Statistical power analysis for the behavioral sciences. Routledge.
#'
#' @export es_from_etasq
#'
#' @md
#'
#' @examples
#' es_from_etasq(etasq = 0.28, n_exp = 20, n_nexp = 22)
es_from_etasq <- function(etasq, n_exp, n_nexp, smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_etasq) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("etasq", "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_etasq"),
                        environment(), "es_from_etasq")
  etasq <- .etasq_or_na(etasq)   # eta-squared lies in [0, 1)
  if (missing(reverse_etasq)) reverse_etasq <- rep(FALSE, length(etasq))
  reverse_etasq[is.na(reverse_etasq)] <- FALSE


  # Invert the exact one-way, two-group identity eta^2 = F / (F + df_err) with
  # df_err = n_exp + n_nexp - 2, then apply Cohen's d from F (table 12.1 in Cooper):
  #   F = etasq * df_err / (1 - etasq)
  #   d = sqrt(F * (n_exp + n_nexp) / (n_exp * n_nexp))
  # which collapses to the single expression below. This carries both arm sizes, so
  # it is exact for unequal groups; the former closed form 2 * sqrt(etasq/(1 - etasq))
  # is its equal-n, large-n limit (it replaces sqrt(df_err * (1/n_exp + 1/n_nexp)) by
  # the constant 2) and understated d by up to 39% at n_exp/n_nexp = 10/90. This now
  # agrees exactly with es_from_anova_f() and es_from_pt_bis_r(), which invert the
  # same information, and with es_from_etasq_adj(), which already went through F.
  df_err <- n_exp + n_nexp - 2
  d <- sqrt(etasq / (1 - etasq) * df_err * (1 / n_exp + 1 / n_nexp))

  es <- .es_from_d(
    d = d, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_etasq
  )

  es$info_used <- "etasq"

  return(es)
}

#' Convert an adjusted eta-squared value (i.e., from an ANCOVA) to various effect size measures
#'
#' @param etasq_adj partial eta-squared of the group effect in the ANCOVA,
#'   \eqn{\eta_p^2 = SS_{group} / (SS_{group} + SS_{error})}, the value most software
#'   (SPSS, `car`, `effectsize`) prints for an ANCOVA term. Do not supply the classical
#'   eta-squared (see Details).
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param cov_outcome_r pooled within-group correlation between the outcome and the
#'   covariate(s), or the multiple correlation when the ANCOVA model has several
#'   covariates. It is the R in \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not supply the
#'   total-sample correlation, or the square root of the model R-squared (which also
#'   absorbs the group effect). Either one biases the effect size and its standard error
#'   by the same factor; the p-value is unchanged, so no quality flag can detect the
#'   error.
#' @param n_cov_ancova number of covariates in the ANCOVA model.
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
#' @param reverse_etasq a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function converts the adjusted (partial) eta-squared of a binary predictor
#' (ANCOVA model) into the ANCOVA F-statistic it implies, and then relies on the
#' calculations of the \code{\link{es_from_ancova_f}()} function. The returned
#' Cohen's d (D) and Hedges' g (G) are therefore on the marginal (unadjusted) SD scale,
#' like those of the other `es_from_ancova_*` functions, and not on the residual
#' (covariate-adjusted) SD scale on which a partial eta-squared is defined.
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' To convert the adjusted eta-squared into an ANCOVA F-statistic,
#' the partial-eta-squared identity \eqn{\eta_p^2 = F / (F + df)} is inverted
#' (this is why a partial eta-squared, not a classical one, is required):
#' \deqn{df = n\_exp + n\_nexp - 2 - n\_cov\_ancova}
#' \deqn{ancova\_f = \frac{etasq\_adj * df}{1 - etasq\_adj}}
#'
#' In an ANCOVA, the classical eta-squared \eqn{SS_{group} / SS_{total}} is smaller than
#' the partial one, because the total sum of squares also contains the covariate
#' variance. Inverted, it gives too small an F and biases the effect size toward zero. In
#' a one-way ANOVA without covariates the two coincide (see [es_from_etasq()]).
#'
#' Cohen's d is then (Borenstein, 2009, table 12.3):
#' \deqn{cohen\_d = \sqrt{ancova\_f * \frac{(n\_exp+n\_nexp)}{n\_exp*n\_nexp}} * \sqrt{1 - cov\_outcome\_r^2}}
#'
#' The back-transformation to the marginal SD scale requires `cov_outcome_r`: when it is
#' missing, the effect size estimates are returned as NA, because the adjusted
#' eta-squared alone does not give the marginal scale.
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d_adj()].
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
#'  \code{required input data} \tab See 'Adjusted: ANCOVA statistics, eta-squared'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @note
#' `etasq_adj` must be the partial eta-squared: a classical eta-squared pulls the effect
#' size toward zero. A partial eta-squared is a direct function of the t statistic, so
#' this function behaves exactly like [es_from_ancova_t()]: it has to assume that the two
#' groups were balanced on the covariate. Prefer [es_from_ancova_means_sd()] when
#' adjusted means are reported.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' Lai, K., & Kelley, K. (2012). Accuracy in parameter estimation for ANCOVA and ANOVA contrasts: Sample size planning via narrow confidence intervals. British Journal of Mathematical and Statistical Psychology, 65(2), 350-370.
#'
#' @export es_from_etasq_adj
#'
#' @md
#'
#' @examples
#' es_from_etasq_adj(etasq_adj = 0.28, n_cov_ancova = 3, cov_outcome_r = 0.2, n_exp = 20, n_nexp = 22)
es_from_etasq_adj <- function(etasq_adj, n_exp, n_nexp, n_cov_ancova, cov_outcome_r,
                              smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_etasq) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("etasq_adj", "n_exp", "n_nexp", "n_cov_ancova", "cov_outcome_r",
                          "smd_to_cor", "smd_var", "reverse_etasq"),
                        environment(), "es_from_etasq_adj")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  etasq_adj <- .etasq_or_na(etasq_adj)   # eta-squared lies in [0, 1)
  if (missing(reverse_etasq)) reverse_etasq <- rep(FALSE, length(etasq_adj))
  reverse_etasq[is.na(reverse_etasq)] <- FALSE

  # A partial eta-squared from an ANCOVA is natively defined on the residual
  # (covariate-adjusted) SD scale. Convert it back to the ANCOVA F-statistic it
  # implies (eta_p^2 = F / (F + df_err), so F = eta_p^2 * df_err / (1 - eta_p^2))
  # and delegate to es_from_ancova_f(), which back-transforms the point estimate
  # to the marginal (unadjusted-SD) scale via sqrt(1 - cov_outcome_r^2)
  # (table 12.3 in Cooper). This keeps a single source of truth for the ANCOVA
  # family: the point estimate, the (1 - cov_outcome_r^2)-shrunk sampling
  # variance and the df = N - 2 - n_cov_ancova CIs are mutually consistent, and
  # etasq_adj agrees exactly with es_from_ancova_f fed the algebraically
  # equivalent statistic. When cov_outcome_r is NA the marginal scale is not
  # identified and the output degrades to NA (rather than silently emitting a
  # residual-scale value).
  df_err <- n_exp + n_nexp - 2 - n_cov_ancova
  f_implied <- etasq_adj * df_err / (1 - etasq_adj)

  es <- es_from_ancova_f(
    ancova_f = f_implied, cov_outcome_r = cov_outcome_r,
    n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_f = reverse_etasq
  )

  es$info_used <- "etasq_adj"

  return(es)
}
