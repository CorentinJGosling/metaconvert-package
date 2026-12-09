#' Convert a Cohen's d
#'
#' @param cohen_d Value of the Cohen's d
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see Details)
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param reverse_d If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants, used when a group size is missing (the
#'   other group is then `n_sample` minus the one given). With `n_sample` alone, the sample
#'   is taken as two groups of `n_sample / 2` (the split with the smallest standard error for
#'   this total)
#'
#' @details
#' The function computes the standard error of the Cohen's d (D) and the Hedges' g (G).
#' The odds ratio (OR) and the correlations (R, Z) are converted from the Cohen's d.
#'
#' The Cohen's d entered here compares the two groups at the end of the study. A Cohen's d
#' of the changes from baseline goes in the column `cohen_d_change` of [convert_df()],
#' with the type of its standard deviation (see [es_from_cohen_d_change()]).
#'
#' The intervals of D and G use the t distribution with \eqn{n\_exp + n\_nexp - 2} degrees
#' of freedom. Those of the log odds ratio and of Z use the normal distribution.
#'
#' ## Standard error and Hedges' g
#' The standard error is that of Borenstein (2009, formula 12.13). The Hedges' g is the
#' Cohen's d times the correction J of Hedges (1981)
#' \deqn{cohen\_d\_se =\sqrt{\frac{n\_exp+n\_nexp}{n\_exp*n\_nexp} + \frac{cohen\_d^2}{2*(n\_exp+n\_nexp)}}}
#' \deqn{df = n\_exp + n\_nexp - 2}
#' \deqn{J = exp(lgamma(\frac{df}{2}) - 0.5 * \log(\frac{df}{2}) - lgamma(\frac{df - 1}{2}))}
#' \deqn{hedges\_g = cohen\_d * J}
#' \deqn{hedges\_g\_se = \sqrt{cohen\_d\_se^2 * J^2}}
#'
#' ## Odds ratio
#' The log odds ratio is that of Borenstein (2009, formulas 12.34 and 12.35). It assumes
#' that the responses in the two groups follow logistic distributions
#' \deqn{logor = \frac{cohen\_d * \pi}{\sqrt{3}}}
#' \deqn{logor\_se = \sqrt{\frac{cohen\_d\_se^2 * \pi^2}{3}}}
#'
#' ## Biserial correlation
#' `smd_to_cor = "viechtbauer"` gives the biserial correlation of Jacobs and Viechtbauer
#' (2017, formulas 5, 8, 12, 17, 18 and 19). It estimates the correlation with the
#' continuous variable assumed to underlie the two groups, so it is comparable with a
#' product-moment correlation
#' \deqn{df = n\_exp + n\_nexp - 2}
#' \deqn{h = \frac{df}{n\_exp} + \frac{df}{n\_nexp}}
#' \deqn{r.pb = \frac{cohen\_d}{\sqrt{cohen\_d^2 + h}}}
#' \deqn{p = \frac{n\_exp}{n\_exp + n\_nexp}}
#' \deqn{q = 1 - p}
#' \deqn{f = dnorm(qnorm(1-p))}
#' \deqn{R = \frac{\sqrt{p*q}}{f} * r.pb}
#' \deqn{R\_var = \frac{1}{n\_exp + n\_nexp - 1} * (\frac{p*q}{f^2} - (\frac{3}{2} + (1 - \frac{p*qnorm(1-p)}{f})(1 + \frac{q*qnorm(1-p)}{f})) R^2 + R^4)}
#' \deqn{R\_se = \sqrt{R\_var}}
#'
#' The interval of R is built on the variance-stabilizing transform W of Jacobs and
#' Viechtbauer (2017), with variance \eqn{1/(n - 1)}, and back-transformed
#' \deqn{a = \frac{\sqrt{f}}{(p*q)^\frac{1}{4}}}
#' \deqn{W = \frac{a}{2} * \log(\frac{1+a*R}{1-a*R})}
#' \deqn{W\_lo = W - \frac{qnorm(.975)}{\sqrt{n\_exp + n\_nexp - 1}}, \quad W\_up = W + \frac{qnorm(.975)}{\sqrt{n\_exp + n\_nexp - 1}}}
#' \deqn{R\_ci\_lo = \frac{1}{a} * tanh(\frac{W\_lo}{a})}
#' \deqn{R\_ci\_up = \frac{1}{a} * tanh(\frac{W\_up}{a})}
#'
#' The Z column is the Fisher's z of R, with the standard error of the delta method, as the
#' measure `"ZBIS"` of metafor
#' \deqn{Z = atanh(R)}
#' \deqn{Z\_se = \frac{R\_se}{1 - R^2}}
#'
#' For a very large d, R can fall outside -1 to 1. It is then kept without an interval, and
#' Z is `NA`.
#'
#' ## Point-biserial correlation
#' `smd_to_cor = "lipsey_cooper"` gives the point-biserial correlation of formulas 12.40 to
#' 12.42 of Borenstein (2009), also given in chapter 7 of
#' Borenstein et al. (2009). It stays within -1 to 1
#' \deqn{p = \frac{n\_exp}{n\_exp + n\_nexp}}
#' \deqn{R = \frac{cohen\_d}{\sqrt{cohen\_d^2 + 1 / (p * (1 - p))}}}
#' \deqn{a = \frac{(n\_exp + n\_nexp)^2}{(n\_exp*n\_nexp)}}
#' \deqn{var\_R = \frac{a^2 * cohen\_d\_se^2}{(cohen\_d^2 + a)^3}}
#' \deqn{R\_se = \sqrt{R\_var}}
#' \deqn{Z = atanh(R)}
#' \deqn{Z\_var = \frac{cohen\_d\_se^2}{cohen\_d^2 + 1 / (p * (1 - p))}}
#' \deqn{Z\_se = \sqrt{Z\_var}}
#'
#' The interval of R is the back-transformed interval of Z
#' \deqn{R\_ci\_lo = tanh(Z\_ci\_lo)}
#' \deqn{R\_ci\_up = tanh(Z\_ci\_up)}
#'
#' These are large-sample formulas. A point-biserial correlation entered in `pt_bis_r`
#' is therefore returned a little closer to 0, more so in a small sample.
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
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("cohen_d", "n_exp", "n_nexp", "n_sample"), environment(), "es_from_cohen_d")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("cohen_d", "n_exp", "n_nexp", "reverse_d", "n_sample"),
                        environment(), "es_from_cohen_d")
  if (missing(reverse_d)) reverse_d <- rep(FALSE, length(cohen_d))
  reverse_d <- .read_flag_argument(reverse_d, "reverse_d", "es_from_cohen_d")
  # The arms completed from n_sample, then guarded (see .smd_native_arms())
  .ar <- .smd_native_arms(cohen_d, n_exp, n_nexp, n_sample)

  es <- .es_from_d(
    d = cohen_d, n_exp = .ar$n_exp, n_nexp = .ar$n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_d
  )

  es$info_used <- "cohen_d"
  # the rows read as two groups of n_sample / 2 (see .smd_native_arms(), jA-11)
  attr(es, "arms_from_n_sample") <- .ar$equal_split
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
  # `equal_split`: the two groups are n_sample / 2 each, read from n_sample alone. The routes
  # return it as attr(, "arms_from_n_sample"), for the note convert_df() writes on such a row
  # (maintainer's answer QJ11 of 2026-11-16, audit jA-11: the SE, and under r and z the
  # correlation, assume two equal groups, which the same value entered by the user is told)
  list(n_exp = .positive_or_na(ar$n_exp), n_nexp = .positive_or_na(ar$n_nexp),
       equal_split = rep_len(is.na(n_exp) & is.na(n_nexp) & !is.na(ar$n_exp) & !is.na(ar$n_nexp) &
                               ar$n_exp > 0, len))
}

#' Convert an adjusted Cohen's d
#'
#' @param cohen_d_adj Adjusted Cohen's d, standardized by the unadjusted SD within the
#'   groups (as in the `es_from_ancova_*` functions) so that it can be pooled with
#'   unadjusted studies. A d standardized by the residual SD (the usual output of ANCOVA
#'   software) must first be multiplied by `sqrt(1 - cov_outcome_r^2)`, or entered through
#'   [es_from_ancova_md_sd()]
#' @param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups, or the multiple correlation when the model has several covariates. Here it
#'   changes only the standard error (see Details)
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
#' @param reverse_d If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants, used as in [es_from_cohen_d()] when a group
#'   size is missing (the other group is then `n_sample` minus the one given). With `n_sample`
#'   alone, the sample is taken as two groups of `n_sample / 2` (the split with the smallest
#'   standard error for this total)
#'
#' @details
#' The function computes the standard error of the adjusted Cohen's d (D) and the Hedges' g
#' (G). The odds ratio (OR) and the correlations (R, Z) are converted from the Cohen's d as
#' in [es_from_cohen_d()].
#'
#' ## Standard error
#' The standard error is that of Borenstein (2009, table 12.3)
#' \deqn{d\_se =\sqrt{\frac{n\_exp+n\_nexp}{n\_exp*n\_nexp} * (1 - cov\_outcome\_r^2) + \frac{cohen\_d\_adj^2}{2*(n\_exp+n\_nexp)}}}
#'
#' The d is already standardized by the unadjusted SD, so `cov_outcome_r` does not rescale
#' it. It enters only the variance, through the factor \eqn{(1 - R^2)} of eq. 12.26 of
#' Borenstein (2009).
#'
#' A wrong `cov_outcome_r` therefore leaves the effect size unchanged but changes its
#' standard error, its p-value and its weight. No check can detect a wrong value, and a row
#' without `cov_outcome_r` gives no effect size.
#'
#' ## Degrees of freedom and correlations
#' The error degrees of freedom are `n_exp + n_nexp - 2 - n_cov_ancova`. They set the
#' small-sample correction of the Hedges' g and the t-based intervals.
#'
#' The variances of the correlations carry the same factor \eqn{(1 - R^2)}, so `r_se` and
#' `z_se` reflect the precision gained by the adjustment. The correlations themselves do not
#' depend on `n_cov_ancova`, because the d is on the scale of the unadjusted SD.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("cohen_d_adj", "n_cov_ancova", "cov_outcome_r", "n_exp", "n_nexp",
                        "n_sample"), environment(), "es_from_cohen_d_adj")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # an omitted count is 0, as on the ANCOVA routes and as convert_df() reads a blank (jE-03)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("cohen_d_adj", "n_cov_ancova", "cov_outcome_r", "n_exp", "n_nexp", "reverse_d",
                          "n_sample"),
                        environment(), "es_from_cohen_d_adj")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_d)) reverse_d <- rep(FALSE, length(cohen_d_adj))
  reverse_d <- .read_flag_argument(reverse_d, "reverse_d", "es_from_cohen_d_adj")
  # the arms completed from n_sample, an arm of 0 or fewer missing (see .smd_native_arms())
  .ar <- .smd_native_arms(cohen_d_adj, n_exp, n_nexp, n_sample)

  es <- .es_from_d(
    d = cohen_d_adj, adjusted = TRUE, n_cov_ancova = n_cov_ancova,
    cov_outcome_r = cov_outcome_r,
    n_exp = .ar$n_exp, n_nexp = .ar$n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_d
  )

  es$info_used <- "cohen_d_adj"
  # the rows read as two groups of n_sample / 2 (see .smd_native_arms(), jA-11)
  attr(es, "arms_from_n_sample") <- .ar$equal_split
  return(es)
}

#' Convert a Hedges' g
#'
#' @param hedges_g Value of the Hedges' g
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
#' @param reverse_g If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants, used as in [es_from_cohen_d()] when a group
#'   size is missing (the other group is then `n_sample` minus the one given). With `n_sample`
#'   alone, the sample is taken as two groups of `n_sample / 2` (the split with the smallest
#'   standard error for this total)
#'
#' @details
#' The function recovers the Cohen's d (D) from the Hedges' g (G) and computes their
#' standard errors. The odds ratio (OR) and the correlations (R, Z) are converted from the
#' Cohen's d as in [es_from_cohen_d()].
#'
#' The Cohen's d is the Hedges' g divided by the correction J of Hedges (1981), and the
#' standard errors are those of [es_from_cohen_d()]
#' \deqn{df = n\_exp + n\_nexp - 2}
#' \deqn{J = exp(lgamma(\frac{df}{2}) - 0.5 * \log(\frac{df}{2}) - lgamma(\frac{df - 1}{2}))}
#' \deqn{cohen\_d = \frac{hedges\_g}{J} \qquad hedges\_g\_se = cohen\_d\_se \times J}
#'
#' @references
#' Hedges LV (1981): Distribution theory for Glass's estimator of effect size and related estimators. Journal of Educational and Behavioral Statistics, 6, 107-28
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("hedges_g", "n_exp", "n_nexp", "n_sample"), environment(), "es_from_hedges_g")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("hedges_g", "n_exp", "n_nexp", "reverse_g", "n_sample"),
                        environment(), "es_from_hedges_g")
  if (missing(reverse_g)) reverse_g <- rep(FALSE, length(hedges_g))
  reverse_g <- .read_flag_argument(reverse_g, "reverse_g", "es_from_hedges_g")
  if (length(reverse_g) == 1) reverse_g = c(rep(reverse_g, length(hedges_g)))
  if (length(reverse_g) != length(hedges_g)) stop("The length of the 'reverse_g' argument is incorrectly specified.")
  # the arms completed from n_sample, an arm of 0 or fewer missing (see .smd_native_arms()):
  # Hedges' correction is taken on the df of those arms
  .ar <- .smd_native_arms(hedges_g, n_exp, n_nexp, n_sample)
  n_exp <- .ar$n_exp
  n_nexp <- .ar$n_nexp

  df <- n_exp + n_nexp - 2

  hedges_g <- ifelse(reverse_g, -hedges_g, hedges_g)

  # Hedges' correction on the rows that carry a g only: convert_df() calls this route on every
  # row with its n_sample, and an alpha, ICC, SEM or proportion run with a sample of 3 or fewer
  # was warned that Hedges' J is undefined for a g nobody entered (broad audit of 59f8bb0,
  # hG-02). .es_from_d() takes J on the rows with a d the same way.
  J <- .d_j(ifelse(is.na(hedges_g), NA_real_, df))
  d <- hedges_g / J

  es <- .es_from_d(d = d, n_exp = n_exp, n_nexp = n_nexp, smd_to_cor = smd_to_cor, smd_var = smd_var)

  es$info_used <- "hedges_g"
  # the rows read as two groups of n_sample / 2 (see .smd_native_arms(), jA-11)
  attr(es, "arms_from_n_sample") <- .ar$equal_split
  return(es)
}
