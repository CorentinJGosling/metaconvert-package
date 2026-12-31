#' Convert an eta-squared
#'
#' @param etasq Eta-squared of the group effect in a one-way ANOVA of two groups,
#'   \eqn{SS_{effect} / SS_{total}} (see Details)
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param reverse_etasq If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes a Cohen's d (D) and a Hedges' g (G) from the eta-squared of a
#' two-group ANOVA. The odds ratio (OR) and the correlations (R, Z) are converted from the
#' Cohen's d as in [es_from_cohen_d()].
#'
#' The identity \eqn{\eta^2 = F / (F + df)}, with \eqn{df = n\_exp + n\_nexp - 2}, is
#' inverted, and the F is converted into a d (Borenstein, 2009, table 12.1)
#' \deqn{d = \sqrt{\frac{etasq}{1 - etasq} * (n\_exp + n\_nexp - 2) * (\frac{1}{n\_exp} + \frac{1}{n\_nexp})}}
#'
#' The expression carries both group sizes, so it is exact for unequal groups. It gives the
#' same value as [es_from_anova_f()] and [es_from_pt_bis_r()].
#'
#' ## One-way model only
#' In a one-way ANOVA of two groups, eta-squared equals the partial eta-squared, so either
#' label is correct here. A partial eta-squared from a factorial ANOVA has fewer error
#' degrees of freedom and is defined on the residual SD of that model, so the effect size
#' computed here from it would be too large.
#'
#' Use the group means and SDs instead, and for an ANCOVA use [es_from_etasq_adj()] with the
#' partial form. The partial eta-squared of a group by time interaction goes in
#' [es_from_etasq_change()].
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
#'  \code{required input data} \tab See 'ANOVA, t-test, or point-bis correlation'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_etasq
#'
#' @md
#'
#' @examples
#' es_from_etasq(etasq = 0.28, n_exp = 20, n_nexp = 22)
es_from_etasq <- function(etasq, n_exp, n_nexp, smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_etasq) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("etasq", "n_exp", "n_nexp"), environment(), "es_from_etasq")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("etasq", "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_etasq"),
                        environment(), "es_from_etasq")
  etasq <- .etasq_or_na(etasq)   # eta-squared lies in [0, 1)
  if (missing(reverse_etasq)) reverse_etasq <- rep(FALSE, length(etasq))
  reverse_etasq <- .read_flag_argument(reverse_etasq, "reverse_etasq", "es_from_etasq")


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
  # Two groups of one participant leave the F no error df: F = etasq df_err / (1 - etasq)
  # does not exist, and the product above gave d = 0 for any eta-squared, which entered the
  # pool with the two-group SE (broad audit of 59f8bb0, hE-02). No estimate, as for the
  # means of two groups of one.
  df_err <- ifelse(!is.na(df_err) & df_err > 0, df_err, NA_real_)
  d <- sqrt(etasq / (1 - etasq) * df_err * (1 / n_exp + 1 / n_nexp))

  es <- .es_from_d(
    d = d, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_etasq
  )

  es$info_used <- "etasq"

  return(es)
}

#' Convert a partial eta-squared from an ANCOVA
#'
#' @param etasq_adj Partial eta-squared of the group effect in the ANCOVA,
#'   \eqn{\eta_p^2 = SS_{group} / (SS_{group} + SS_{error})}, the value most software prints
#'   for an ANCOVA term (SPSS, `car`, `effectsize`). Do not enter the classical eta-squared
#'   (see Details)
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups (the multiple correlation when the model has several covariates). A correlation
#'   in the whole sample, or the square root of the R-squared of the model, biases the effect
#'   size and its standard error without changing the p-value, so no check can detect it
#' @param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param reverse_etasq If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the partial eta-squared into the ANCOVA F statistic it implies,
#' then computes the effect sizes as [es_from_ancova_f()]
#' \deqn{df = n\_exp + n\_nexp - 2 - n\_cov\_ancova \qquad ancova\_f = \frac{etasq\_adj \times df}{1 - etasq\_adj}}
#'
#' The Cohen's d (D) and the Hedges' g (G) are on the scale of the unadjusted SD, like
#' those of the other `es_from_ancova_*` functions, not on the residual SD scale of the
#' partial eta-squared (Borenstein, 2009, table 12.3)
#' \deqn{cohen\_d = \sqrt{ancova\_f * \frac{(n\_exp+n\_nexp)}{n\_exp*n\_nexp}} * \sqrt{1 - cov\_outcome\_r^2}}
#'
#' Without `cov_outcome_r` the estimates are `NA`, because the partial eta-squared alone
#' does not give the unadjusted scale.
#'
#' ## Partial, not classical
#' In an ANCOVA the classical eta-squared \eqn{SS_{group} / SS_{total}} is smaller than the
#' partial one, because the total sum of squares also contains the covariate variance.
#' Inverted, it gives too small an F and pulls the effect size toward 0.
#'
#' In a one-way ANOVA without covariates the two coincide (see [es_from_etasq()]).
#'
#' ## Balance on the covariate
#' A partial eta-squared is a function of the t statistic, so this function behaves like
#' [es_from_ancova_t()] and assumes that the groups were balanced on the covariate (Lai and
#' Kelley, 2012). Prefer [es_from_ancova_means_sd()] when adjusted means are reported.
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
#'  \code{required input data} \tab See 'Adjusted: ANCOVA statistics, eta-squared'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("etasq_adj", "n_exp", "n_nexp", "n_cov_ancova",
                        "cov_outcome_r"), environment(), "es_from_etasq_adj")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # an omitted covariate count is 0, as a blank cell in convert_df() and on the 16 ANCOVA
  # routes (audit 2026-11-15, jE-03)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("etasq_adj", "n_exp", "n_nexp", "n_cov_ancova", "cov_outcome_r",
                          "smd_to_cor", "smd_var", "reverse_etasq"),
                        environment(), "es_from_etasq_adj")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  etasq_adj <- .etasq_or_na(etasq_adj)   # eta-squared lies in [0, 1)
  if (missing(reverse_etasq)) reverse_etasq <- rep(FALSE, length(etasq_adj))
  reverse_etasq <- .read_flag_argument(reverse_etasq, "reverse_etasq", "es_from_etasq_adj")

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
