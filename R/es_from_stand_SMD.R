#' Convert a Cohen's d
#'
#' @param cohen_d Cohen's d (i.e., standardized mean difference) value.
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see Details)
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`). It changes
#'   only the standard error, by about 10% with 10 participants and less than 2% from 50
#' @param reverse_d If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample total number of participants, used when an arm size is missing: with
#'   one arm size, the other arm is `n_sample` minus it; with `n_sample` alone, the sample
#'   is read as two groups of `n_sample / 2`, which gives the smallest standard error that
#'   this total allows.
#'
#' @details
#' This function estimates the standard error of a Cohen's d value and computes a Hedges' g (G).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' The standard error of Cohen's d is (Borenstein, 2009, formula 12.13):
#' \deqn{cohen\_d\_se =\sqrt{\frac{n\_exp+n\_nexp}{n\_exp*n\_nexp} + \frac{cohen\_d^2}{2*(n\_exp+n\_nexp)}}}
#' \deqn{cohen\_d\_ci\_lo = cohen\_d - cohen\_d\_se * qt(.975, df = n\_exp+n\_nexp-2)}
#' \deqn{cohen\_d\_ci\_up = cohen\_d + cohen\_d\_se * qt(.975, df = n\_exp+n\_nexp-2)}
#'
#' Hedges' g and its standard error are (Hedges, 1981):
#' \deqn{df = n\_exp + n\_nexp - 2}
#' \deqn{J = exp(lgamma(\frac{df}{2}) - 0.5 * \log(\frac{df}{2}) - lgamma(\frac{df - 1}{2}))}
#' \deqn{hedges\_g = cohen\_d * J}
#' \deqn{hedges\_g\_se = \sqrt{cohen\_d\_se^2 * J^2}}
#' \deqn{hedges\_g\_ci\_lo = hedges\_g - hedges\_g\_se * qt(.975, df = n\_exp+n\_nexp-2)}
#' \deqn{hedges\_g\_ci\_up = hedges\_g + hedges\_g\_se * qt(.975, df = n\_exp+n\_nexp-2)}
#'
#' The log odds ratio and its standard error are (Borenstein, 2009, formulas 12.34 and 12.35):
#' \deqn{logor = \frac{cohen\_d * \pi}{\sqrt{3}}}
#' \deqn{logor\_se = \sqrt{\frac{cohen\_d\_se^2 * \pi^2}{3}}}
#' \deqn{logor\_lo = logor - logor\_se * qnorm(.975)}
#' \deqn{logor\_up = logor + logor\_se * qnorm(.975)}
#' This conversion assumes that responses within the two groups follow logistic distributions.
#'
#' Two formulas are available for the correlation coefficient and its standard error.
#'
#' A. The biserial correlation (\code{smd_to_cor = "viechtbauer"}) is obtained with
#' formulas 5, 8, 12, 17, 18 and 19 of Jacobs and Viechtbauer (2017):
#' \deqn{df = n\_exp + n\_nexp - 2}
#' \deqn{h = \frac{df}{n\_exp} + \frac{df}{n\_nexp}}
#' \deqn{r.pb = \frac{cohen\_d}{\sqrt{cohen\_d^2 + h}}}
#' \deqn{p = \frac{n\_exp}{n\_exp + n\_nexp}}
#' \deqn{q = 1 - p}
#' \deqn{f = dnorm(qnorm(1-p))}
#' \deqn{R = \frac{\sqrt{p*q}}{f} * r.pb}
#' \deqn{R\_var = \frac{1}{n\_exp + n\_nexp - 1} * (\frac{p*q}{f^2} - (\frac{3}{2} + (1 - \frac{p*qnorm(1-p)}{f})(1 + \frac{q*qnorm(1-p)}{f})) R^2 + R^4)}
#' \deqn{R\_se = \sqrt{R\_var}}
#' The confidence interval of \eqn{R} is built on the variance-stabilizing transform
#' \eqn{W} of Jacobs and Viechtbauer (2017), whose variance is \eqn{1/(n - 1)}, and
#' back-transformed:
#' \deqn{a = \frac{\sqrt{f}}{(p*q)^\frac{1}{4}}}
#' \deqn{W = \frac{a}{2} * \log(\frac{1+a*R}{1-a*R})}
#' \deqn{W\_lo = W - \frac{qnorm(.975)}{\sqrt{n\_exp + n\_nexp - 1}}, \quad W\_up = W + \frac{qnorm(.975)}{\sqrt{n\_exp + n\_nexp - 1}}}
#' \deqn{R\_ci\_lo = \frac{1}{a} * tanh(\frac{W\_lo}{a})}
#' \deqn{R\_ci\_up = \frac{1}{a} * tanh(\frac{W\_up}{a})}
#' The Z column is Fisher's z of the biserial correlation, with the delta-method standard
#' error (as metafor's measure "ZBIS"):
#' \deqn{Z = atanh(R)}
#' \deqn{Z\_se = \frac{R\_se}{1 - R^2}}
#' \deqn{Z\_ci\_lo = Z - qnorm(.975) * Z\_se}
#' \deqn{Z\_ci\_up = Z + qnorm(.975) * Z\_se}
#' A biserial correlation estimates the correlation with the continuous variable assumed
#' to underlie the two groups, so it is comparable with a product-moment correlation
#' (Jacobs and Viechtbauer, 2017). For a very large d it can fall outside -1 to 1; it is
#' then kept, without an interval, and Z is \code{NA}. `smd_to_cor = "lipsey_cooper"`
#' (B below) gives the point-biserial correlation, which stays within -1 to 1.
#'
#' B. The point-biserial correlation (\code{smd_to_cor = "lipsey_cooper"}) is obtained
#' with formulas 12.40 to 12.42 of Borenstein (2009), also given in chapter 7 of
#' Borenstein et al. (2009):
#' \deqn{p = \frac{n\_exp}{n\_exp + n\_nexp}}
#' \deqn{R = \frac{cohen\_d}{\sqrt{cohen\_d^2 + 1 / (p * (1 - p))}}}
#' \deqn{a = \frac{(n\_exp + n\_nexp)^2}{(n\_exp*n\_nexp)}}
#' \deqn{var\_R = \frac{a^2 * cohen\_d\_se^2}{(cohen\_d^2 + a)^3}}
#' \deqn{R\_se = \sqrt{R\_var}}
#' \deqn{Z = atanh(R)}
#' \deqn{Z\_var = \frac{cohen\_d\_se^2}{cohen\_d^2 + 1 / (p * (1 - p))}}
#' \deqn{Z\_se = \sqrt{Z\_var}}
#' \deqn{Z\_ci\_lo = Z - qnorm(.975) * Z\_se}
#' \deqn{Z\_ci\_up = Z + qnorm(.975) * Z\_se}
#' The interval of \eqn{R} is the back-transformed interval of \eqn{Z}, so it stays
#' between -1 and 1:
#' \deqn{R\_ci\_lo = tanh(Z\_ci\_lo)}
#' \deqn{R\_ci\_up = tanh(Z\_ci\_up)}
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R. (2009). Introduction to meta-analysis. John Wiley & Sons.
#'
#' Hedges LV (1981): Distribution theory for Glass's estimator of effect size and related estimators. Journal of Educational and Behavioral Statistics, 6, 107-28
#'
#' Jacobs, P., & Viechtbauer, W. (2017). Estimation of the biserial correlation and its sampling variance for use in meta-analysis. Research synthesis methods, 8(2), 161-180.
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
#'  \code{converted effect size measure} \tab OR + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Cohen's d or Hedges' g'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_cohen_d
#'
#' @md
#'
#' @examples
#' es_from_cohen_d(cohen_d = 1, n_exp = 20, n_nexp = 20)
es_from_cohen_d <- function(cohen_d, n_exp, n_nexp, smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_d,
                            n_sample) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("cohen_d", "n_exp", "n_nexp", "reverse_d", "n_sample"),
                        environment(), "es_from_cohen_d")
  if (missing(reverse_d)) reverse_d <- rep(FALSE, length(cohen_d))
  reverse_d[is.na(reverse_d)] <- FALSE
  # The arms completed from n_sample, then guarded (see .smd_native_arms())
  .ar <- .smd_native_arms(cohen_d, n_exp, n_nexp, n_sample)

  es <- .es_from_d(
    d = cohen_d, n_exp = .ar$n_exp, n_nexp = .ar$n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_d
  )

  es$info_used <- "cohen_d"
  return(es)
}

# The arm sizes the cohen_d, hedges_g and cohen_d_adj columns read (maintainer's answer QA
# of 2026-11-07, audit kM-01): n_sample with one arm gives the other arm, n_sample alone two
# groups of n_sample / 2 (.fill_arms(), the rule of the user routes, which read a d or a g
# entered without a standard error as these columns). The standard error is built from the
# arm sizes alone, so an arm that is not above 0, entered or derived (n_sample - n_exp), is
# missing: an arm of 0 gave an SE of Inf, a negative one a NaN with R's warning (S12; audit
# 2026-11-06, with nA-05). `es` only sets the length when a size is not supplied.
.smd_native_arms <- function(es, n_exp, n_nexp, n_sample) {
  len <- length(es)
  if (missing(n_exp)) n_exp <- rep(NA_real_, len)
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, len)
  if (missing(n_sample)) n_sample <- rep(NA_real_, len)
  ar <- .fill_arms(n_exp, n_nexp, n_sample)
  list(n_exp = .positive_or_na(ar$n_exp), n_nexp = .positive_or_na(ar$n_nexp))
}

#' Convert an adjusted Cohen's d
#'
#' @param cohen_d_adj adjusted Cohen's d, standardized on the marginal (unadjusted)
#'   within-group SD, the scale used throughout the \code{es_from_ancova_*} family, so
#'   that adjusted and unadjusted studies remain poolable. If your source standardized on
#'   the residual (covariate-adjusted) SD, as software reporting an ANCOVA effect size
#'   typically does, multiply it by \code{sqrt(1 - cov_outcome_r^2)} first, or use
#'   \code{\link{es_from_ancova_md_sd}()} instead.
#' @param n_cov_ancova Number of covariates
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups, or the multiple correlation when the model has several covariates. Here it
#'   changes only the standard error (see Details)
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`). It changes
#'   only the standard error, by about 10% with 10 participants and less than 2% from 50
#' @param reverse_d If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample total number of participants, used when an arm size is missing, as in
#'   [es_from_cohen_d()]: with one arm size, the other arm is `n_sample` minus it; with
#'   `n_sample` alone, the sample is read as two groups of `n_sample / 2`, which gives the
#'   smallest standard error that this total allows.
#'
#' @details
#' This function estimates the standard error of an adjusted Cohen's d value and Hedges' g (G), and
#' converts an odds ratio (OR) and correlation coefficients (R/Z).
#'
#' The standard error of Cohen's d is (Borenstein, 2009, table 12.3):
#' \deqn{d\_se =\sqrt{\frac{n\_exp+n\_nexp}{n\_exp*n\_nexp} * (1 - cov\_outcome\_r^2) + \frac{cohen\_d\_adj^2}{2*(n\_exp+n\_nexp)}}}
#'
#' Because `cohen_d_adj` is already standardized on the
#' marginal SD, `cov_outcome_r` does not rescale it. It enters the sampling variance only,
#' through the \eqn{(1 - R^2)} factor of eq. 12.26 of Borenstein (2009). A misspecified value
#' therefore leaves the effect size exactly unchanged but changes its standard error, and
#' with it the p-value: supplying 0.9 where the truth is 0 multiplies `d_se` by 0.48 and
#' the t statistic by 2.07, roughly quadrupling the study's inverse-variance weight.
#' [es_from_ancova_means_sd_pooled_crude()] is the only other function that works this
#' way; in the residual-SD `es_from_ancova_*` functions, a wrong value moves the estimate
#' and its standard error by the same factor. The input check of [convert_df()] warns
#' when `cov_outcome_r` is missing, not when it is wrong.
#'
#' The remaining measures are derived as in [es_from_cohen_d()], with two differences.
#' The error degrees of freedom are `n_exp + n_nexp - 2 - n_cov_ancova`; they set Hedges'
#' small-sample correction and every t-based confidence interval. And the correlation
#' variances inherit the \eqn{(1 - cov\_outcome\_r^2)} factor above, so `r_se` and `z_se`
#' reflect the precision gained by the covariate adjustment. The correlation point
#' estimates do not depend on `n_cov_ancova`: `cohen_d_adj` is on the marginal SD scale,
#' so it maps to the marginal correlation that a two-group study would report. Under
#' `smd_to_cor = "lipsey_cooper"` this is the \eqn{r = d / \sqrt{d^2 + a}} of Borenstein (2009), with
#' \eqn{a = (n\_exp+n\_nexp)^2 / (n\_exp*n\_nexp)}; the default `"viechtbauer"` gives the
#' biserial correlation instead.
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
#'  \code{converted effect size measure} \tab OR + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Adjusted: Cohen's d'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_cohen_d_adj
#'
#' @md
#'
#' @examples
#' es_from_cohen_d_adj(cohen_d_adj = 1, n_cov_ancova = 4, cov_outcome_r = .30, n_exp = 20, n_nexp = 20)
es_from_cohen_d_adj <- function(cohen_d_adj, n_cov_ancova, cov_outcome_r, n_exp, n_nexp,
                                smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_d,
                                n_sample) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("cohen_d_adj", "n_cov_ancova", "cov_outcome_r", "n_exp", "n_nexp", "reverse_d",
                          "n_sample"),
                        environment(), "es_from_cohen_d_adj")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_d)) reverse_d <- rep(FALSE, length(cohen_d_adj))
  reverse_d[is.na(reverse_d)] <- FALSE
  # the arms completed from n_sample, an arm of 0 or fewer missing (see .smd_native_arms())
  .ar <- .smd_native_arms(cohen_d_adj, n_exp, n_nexp, n_sample)

  es <- .es_from_d(
    d = cohen_d_adj, adjusted = TRUE, n_cov_ancova = n_cov_ancova,
    cov_outcome_r = cov_outcome_r,
    n_exp = .ar$n_exp, n_nexp = .ar$n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_d
  )

  es$info_used <- "cohen_d_adj"
  return(es)
}

#' Convert a Hedges' g
#'
#' @param hedges_g Hedges' g value
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`). It changes
#'   only the standard error, by about 10% with 10 participants and less than 2% from 50
#' @param reverse_g a logical value indicating whether the direction of the \code{hedges_g} value should be flipped.
#' @param n_sample total number of participants, used when an arm size is missing, as in
#'   [es_from_cohen_d()]: with one arm size, the other arm is `n_sample` minus it; with
#'   `n_sample` alone, the sample is read as two groups of `n_sample / 2`, which gives the
#'   smallest standard error that this total allows.
#'
#' @details
#' This function estimates the standard error of the Hedges' g and the Cohen's d (D).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' The standard error of Hedges' g is (Hedges, 1981):
#' \deqn{df = n\_exp + n\_nexp - 2}
#' \deqn{hedges\_g\_se = \sqrt{cohen\_d\_se^2 * J^2}}
#' \deqn{hedges\_g\_ci\_lo = hedges\_g - hedges\_g\_se * qt(.975, df = n\_exp+n\_nexp-2)}
#' \deqn{hedges\_g\_ci\_up = hedges\_g + hedges\_g\_se * qt(.975, df = n\_exp+n\_nexp-2)}
#'
#' Cohen's d is recovered with (Hedges, 1981):
#' \deqn{J = exp(lgamma(\frac{df}{2}) - 0.5 * \log(\frac{df}{2}) - lgamma(\frac{df - 1}{2}))}
#' \deqn{cohen\_d = \frac{hedges\_g}{J}}
#' \deqn{cohen\_d\_se = \sqrt{(\frac{n\_exp+n\_nexp}{n\_exp*n\_nexp} + \frac{cohen\_d^2}{2*(n\_exp+n\_nexp)})}}
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d()].
#'
#' @references
#' Hedges LV (1981): Distribution theory for Glass's estimator of effect size and related estimators. Journal of Educational and Behavioral Statistics, 6, 107-28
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
#'  \code{converted effect size measure} \tab OR + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Cohen's d or Hedges' g'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_hedges_g
#'
#' @md
#'
#' @examples
#' es_from_hedges_g(hedges_g = 0.243, n_exp = 20, n_nexp = 20)
es_from_hedges_g <- function(hedges_g, n_exp, n_nexp, smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_g,
                             n_sample) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("hedges_g", "n_exp", "n_nexp", "reverse_g", "n_sample"),
                        environment(), "es_from_hedges_g")
  if (missing(reverse_g)) reverse_g <- rep(FALSE, length(hedges_g))
  reverse_g[is.na(reverse_g)] <- FALSE
  if (length(reverse_g) == 1) reverse_g = c(rep(reverse_g, length(hedges_g)))
  if (length(reverse_g) != length(hedges_g)) stop("The length of the 'reverse_g' argument is incorrectly specified.")
  # the arms completed from n_sample, an arm of 0 or fewer missing (see .smd_native_arms()):
  # Hedges' correction is taken on the df of those arms
  .ar <- .smd_native_arms(hedges_g, n_exp, n_nexp, n_sample)
  n_exp <- .ar$n_exp
  n_nexp <- .ar$n_nexp

  df <- n_exp + n_nexp - 2

  hedges_g <- ifelse(reverse_g, -hedges_g, hedges_g)

  J <- .d_j(df)
  d <- hedges_g / J

  es <- .es_from_d(d = d, n_exp = n_exp, n_nexp = n_nexp, smd_to_cor = smd_to_cor, smd_var = smd_var)

  es$info_used <- "hedges_g"
  return(es)
}
