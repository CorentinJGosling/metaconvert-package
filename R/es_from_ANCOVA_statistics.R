#' Convert the t statistic of an ANCOVA
#'
#' @param ancova_t a t-statistic from an ANCOVA (binary predictor)
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups, or the multiple correlation when the model has several covariates. It is the R
#'   of \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not enter the correlation in the whole
#'   sample or the square root of the R-squared of the model. Both bias the effect size and
#'   its standard error without changing the p-value, so no check can detect the error
#' @param n_cov_ancova Number of covariates in the ANCOVA model
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`). It changes
#'   only the standard error, by about 10% with 10 participants and less than 2% from 50
#' @param reverse_ancova_t If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' This function first computes an "adjusted" Cohen's d (D), and
#' Hedges' g (G) from the t-value of an ANCOVA (binary predictor).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' Cohen's d is (Borenstein, 2009, table 12.3):
#' \deqn{cohen\_d =  ancova\_t* \sqrt{\frac{(n\_exp+n\_nexp)}{n\_exp*n\_nexp}}\sqrt{1 - cov\_outcome\_r^2}}
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d_adj()].
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` names the
#' input used.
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
#' A test statistic says nothing about how far apart the two groups were on the
#' covariate, so this function assumes they were balanced. When they were not, the
#' effect size and its standard error are both attenuated.
#'
#' \code{\link{es_from_ancova_means_sd}()} and \code{\link{es_from_ancova_md_sd}()} are
#' unaffected; prefer them when adjusted means, or an adjusted mean difference with
#' the residual standard deviation, are reported. See Lai and Kelley (2012).
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' Lai, K., & Kelley, K. (2012). Accuracy in parameter estimation for ANCOVA and ANOVA contrasts: Sample size planning via narrow confidence intervals. British Journal of Mathematical and Statistical Psychology, 65(2), 350-370.
#'
#' @export es_from_ancova_t
#'
#' @md
#'
#' @examples
#' es_from_ancova_t(ancova_t = 2, cov_outcome_r = 0.2, n_cov_ancova = 3, n_exp = 20, n_nexp = 20)
es_from_ancova_t <- function(ancova_t, cov_outcome_r, n_cov_ancova, n_exp, n_nexp,
                             smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_t) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("ancova_t", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                          "smd_to_cor", "smd_var", "reverse_ancova_t"),
                        environment(), "es_from_ancova_t")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_t)) reverse_ancova_t <- rep(FALSE, length(ancova_t))
  reverse_ancova_t[is.na(reverse_ancova_t)] <- FALSE

  d <- ancova_t * sqrt(1/n_exp + 1/n_nexp) * sqrt(1 - cov_outcome_r^2)

  es <- .es_from_d(
    d = d, adjusted = TRUE, cov_outcome_r = cov_outcome_r,
    n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_ancova_t
  )

  es$info_used <- "ancova_t"

  return(es)
}

#' Convert the F statistic of an ANCOVA
#'
#' @param ancova_f a F-statistic from an ANCOVA (binary predictor)
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups, or the multiple correlation when the model has several covariates. It is the R
#'   of \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not enter the correlation in the whole
#'   sample or the square root of the R-squared of the model. Both bias the effect size and
#'   its standard error without changing the p-value, so no check can detect the error
#' @param n_cov_ancova Number of covariates in the ANCOVA model
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`). It changes
#'   only the standard error, by about 10% with 10 participants and less than 2% from 50
#' @param reverse_ancova_f If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' This function first computes an "adjusted" Cohen's d (D), and
#' Hedges' g (G) from the F-value of an ANCOVA (binary predictor).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' Cohen's d is (Borenstein, 2009, table 12.3):
#' \deqn{cohen\_d =  \sqrt{ancova\_f * \frac{(n\_exp+n\_nexp)}{n\_exp*n\_nexp}} * \sqrt{1 - cov\_outcome\_r^2}}
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d_adj()].
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` names the
#' input used.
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
#' @note
#' This function has to assume that the two groups were balanced on the covariate; when
#' they were not, the effect size and its standard error are both attenuated. Prefer
#' \code{\link{es_from_ancova_means_sd}()} when adjusted means are reported.
#'
#' @export es_from_ancova_f
#'
#' @md
#'
#' @examples
#' es_from_ancova_f(ancova_f = 4, cov_outcome_r = 0.2, n_cov_ancova = 3, n_exp = 20, n_nexp = 20)
es_from_ancova_f <- function(ancova_f, cov_outcome_r, n_cov_ancova, n_exp, n_nexp,
                             smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_f) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("ancova_f", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                          "smd_to_cor", "smd_var", "reverse_ancova_f"),
                        environment(), "es_from_ancova_f")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  ancova_f <- .nonneg_or_na(ancova_f)   # an F cannot be negative
  if (missing(reverse_ancova_f)) reverse_ancova_f <- rep(FALSE, length(ancova_f))
  reverse_ancova_f[is.na(reverse_ancova_f)] <- FALSE

  t <- sqrt(ancova_f)

  es <- es_from_ancova_t(
    ancova_t = t, cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_t = reverse_ancova_f
  )

  es$info_used <- "ancova_f"

  return(es)
}

#' Convert the p-value of an ANCOVA t test
#'
#' @param ancova_t_pval a two-tailed p-value of a t-test in an ANCOVA (binary predictor)
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups, or the multiple correlation when the model has several covariates. It is the R
#'   of \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not enter the correlation in the whole
#'   sample or the square root of the R-squared of the model. Both bias the effect size and
#'   its standard error without changing the p-value, so no check can detect the error
#' @param n_cov_ancova Number of covariates in the ANCOVA model
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`). It changes
#'   only the standard error, by about 10% with 10 participants and less than 2% from 50
#' @param reverse_ancova_t_pval If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' This function converts the p-value of an ANCOVA (binary predictor) into a t value,
#' and then relies on the calculations of the \code{\link{es_from_ancova_t}()} function.
#'
#' The p-value is converted into a t-value with (Borenstein, 2009, table 12.3):
#' \deqn{df = n\_exp + n\_nexp - 2 - n\_cov\_ancova}
#' \deqn{t = | qt(ancova\_t\_pval/2, df = df) |}
#' Then, calculations of the \code{\link{es_from_ancova_t}()} are applied.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` names the
#' input used.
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
#' This function has to assume that the two groups were balanced on the covariate; when
#' they were not, the effect size and its standard error are both attenuated. Prefer
#' \code{\link{es_from_ancova_means_sd}()} when adjusted means are reported.
#'
#' @export es_from_ancova_t_pval
#'
#' @md
#'
#' @examples
#' es_from_ancova_t_pval(
#'   ancova_t_pval = 0.05, cov_outcome_r = 0.2,
#'   n_cov_ancova = 3, n_exp = 20, n_nexp = 20
#' )
es_from_ancova_t_pval <- function(ancova_t_pval, cov_outcome_r, n_cov_ancova, n_exp, n_nexp,
                                  smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_t_pval) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before qt() can recycle the p-value silently
  # (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("ancova_t_pval", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                          "smd_to_cor", "smd_var", "reverse_ancova_t_pval"),
                        environment(), "es_from_ancova_t_pval")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_t_pval)) reverse_ancova_t_pval <- rep(FALSE, length(ancova_t_pval))
  reverse_ancova_t_pval[is.na(reverse_ancova_t_pval)] <- FALSE

  ancova_t_pval <- .pval_or_na(ancova_t_pval, se_from_ratio = FALSE)  # p <= 0 -> NA
  t_inv <- abs(qt(
    p = ancova_t_pval / 2,
    df = n_exp + n_nexp - 2 - n_cov_ancova,
    lower.tail = FALSE
  ))

  es <- es_from_ancova_t(
    ancova_t = t_inv, cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_t = reverse_ancova_t_pval
  )

  es$info_used <- "ancova_t_pval"

  return(es)
}

#' Convert the p-value of an ANCOVA F test
#'
#' @param ancova_f_pval a two-tailed p-value of an F-test in an ANCOVA (binary predictor)
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups, or the multiple correlation when the model has several covariates. It is the R
#'   of \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not enter the correlation in the whole
#'   sample or the square root of the R-squared of the model. Both bias the effect size and
#'   its standard error without changing the p-value, so no check can detect the error
#' @param n_cov_ancova Number of covariates in the ANCOVA model
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`). It changes
#'   only the standard error, by about 10% with 10 participants and less than 2% from 50
#' @param reverse_ancova_f_pval If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' This function converts the p-value of an ANCOVA (binary predictor) into a t value,
#' and then relies on the calculations of the \code{\link{es_from_ancova_t}()} function.
#'
#' The p-value is converted into a t-value with (Borenstein, 2009, table 12.3):
#' \deqn{df = n\_exp + n\_nexp - 2 - n\_cov\_ancova}
#' \deqn{t = | qt(ancova\_f\_pval/2, df = df) |}
#' Then, calculations of the \code{\link{es_from_ancova_t}()} are applied.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` names the
#' input used.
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
#' This function has to assume that the two groups were balanced on the covariate; when
#' they were not, the effect size and its standard error are both attenuated. Prefer
#' \code{\link{es_from_ancova_means_sd}()} when adjusted means are reported.
#'
#' @export es_from_ancova_f_pval
#'
#' @md
#'
#' @examples
#' es_from_ancova_f_pval(
#'   ancova_f_pval = 0.05, cov_outcome_r = 0.2,
#'   n_cov_ancova = 3, n_exp = 20, n_nexp = 20
#' )
es_from_ancova_f_pval <- function(ancova_f_pval, cov_outcome_r, n_cov_ancova, n_exp, n_nexp,
                                  smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_f_pval) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before qt() can recycle the p-value silently
  # (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("ancova_f_pval", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                          "smd_to_cor", "smd_var", "reverse_ancova_f_pval"),
                        environment(), "es_from_ancova_f_pval")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_f_pval)) reverse_ancova_f_pval <- rep(FALSE, length(ancova_f_pval))
  reverse_ancova_f_pval[is.na(reverse_ancova_f_pval)] <- FALSE

  ancova_f_pval <- .pval_or_na(ancova_f_pval, se_from_ratio = FALSE)  # p <= 0 -> NA
  t_inv <- abs(qt(
    p = ancova_f_pval / 2,
    df = n_exp + n_nexp - 2 - n_cov_ancova,
    lower.tail = FALSE
  ))

  es <- es_from_ancova_t(
    ancova_t = t_inv, cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_t = reverse_ancova_f_pval
  )

  es$info_used <- "ancova_f_pval"

  return(es)
}
