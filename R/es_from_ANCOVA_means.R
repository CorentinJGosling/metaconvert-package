#' Convert means and standard deviations of two independent groups obtained from an ANCOVA model into several effect size measures
#'
#' @param ancova_mean_exp adjusted mean of participants in the experimental/exposed group.
#' @param ancova_mean_nexp adjusted mean of participants in the non-experimental/non-exposed group.
#' @param ancova_mean_sd_exp covariate-adjusted standard deviation in the experimental/exposed group.
#' @param ancova_mean_sd_nexp covariate-adjusted standard deviation in the non-experimental/non-exposed group.
#' @param cov_outcome_r pooled within-group correlation between the outcome and the
#'   covariate(s), or the multiple correlation when the ANCOVA model has several
#'   covariates. It is the R in \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not supply the
#'   total-sample correlation, or the square root of the model R-squared (which also
#'   absorbs the group effect). Either one biases the effect size and its standard error
#'   by the same factor; the p-value is unchanged, so no quality flag can detect the
#'   error.
#' @param n_cov_ancova number of covariates in the ANCOVA model.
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
#' @param reverse_ancova_means a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function first computes an "adjusted" mean difference (MD),
#' Cohen's d (D) and Hedges' g (G) from the adjusted means and standard deviations.
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' This function starts by estimating the non-adjusted standard deviation of the two groups (Borenstein, 2009, eq. 12.24):
#' \deqn{mean\_sd\_exp = \frac{ancova\_mean\_sd\_exp}{\sqrt{1 - cov\_outcome\_r^2}}}
#' \deqn{mean\_sd\_nexp = \frac{ancova\_mean\_sd\_nexp}{\sqrt{1 - cov\_outcome\_r^2}}}
#'
#' The mean difference and its standard error are (authors' calculations):
#' \deqn{md = ancova\_mean\_exp - ancova\_mean\_nexp}
#' \deqn{md\_se = \sqrt{\frac{ancova\_mean\_sd\_exp^2}{n\_exp} + \frac{ancova\_mean\_sd\_nexp^2}{n\_nexp}}}
#' \deqn{md\_ci\_lo = md - md\_se * qt(.975, n\_exp+n\_nexp-2-n\_cov\_ancova)}
#' \deqn{md\_ci\_up = md + md\_se * qt(.975, n\_exp+n\_nexp-2-n\_cov\_ancova)}
#'
#' Cohen's d and its standard error are (Borenstein, 2009, table 12.3):
#' \deqn{mean\_sd\_pooled = \sqrt{\frac{(n\_exp - 1) * mean\_sd\_exp^2 + (n\_nexp - 1) * mean\_sd\_nexp^2}{n\_exp+n\_nexp-2}}}
#' \deqn{cohen\_d =  \frac{ancova\_mean\_exp - ancova\_mean\_nexp}{mean\_sd\_pooled}}
#' \deqn{cohen\_d\_se = \sqrt{\frac{(n\_exp+n\_nexp)*(1-cov\_outcome\_r^2)}{n\_exp*n\_nexp} + \frac{cohen\_d^2}{2(n\_exp+n\_nexp)}}}
#' \deqn{cohen\_d\_ci\_lo = cohen\_d - cohen\_d\_se * qt(.975, n\_exp + n\_nexp - 2 - n\_cov\_ancova)}
#' \deqn{cohen\_d\_ci\_up = cohen\_d + cohen\_d\_se * qt(.975, n\_exp + n\_nexp - 2 - n\_cov\_ancova)}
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
#'  \code{natural effect size measure} \tab MD + D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Adjusted: Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @note
#' The standard error assumes the two groups were balanced on the covariate; when they
#' were not, it is slightly too small and the study carries a little too much weight.
#' The effect size itself is unaffected. See Lai and Kelley (2012).
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' Lai, K., & Kelley, K. (2012). Accuracy in parameter estimation for ANCOVA and ANOVA contrasts: Sample size planning via narrow confidence intervals. British Journal of Mathematical and Statistical Psychology, 65(2), 350-370.
#'
#' @export es_from_ancova_means_sd
#'
#' @md
#'
#' @examples
#' es_from_ancova_means_sd(
#'   n_exp = 55, n_nexp = 55,
#'   ancova_mean_exp = 2.3, ancova_mean_sd_exp = 1.2,
#'   ancova_mean_nexp = 1.9, ancova_mean_sd_nexp = 0.9,
#'   cov_outcome_r = 0.2, n_cov_ancova = 3
#' )
#'
es_from_ancova_means_sd <- function(n_exp, n_nexp,
                                    ancova_mean_exp, ancova_mean_nexp,
                                    ancova_mean_sd_exp, ancova_mean_sd_nexp,
                                    cov_outcome_r, n_cov_ancova,
                                    smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_means) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized from
  # it: a scalar ancova_mean_exp gave every row row 1's md and md interval (2026-11-02).
  .recycle_present_args(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_nexp",
                        "ancova_mean_sd_exp", "ancova_mean_sd_nexp", "cov_outcome_r",
                        "n_cov_ancova", "smd_to_cor", "smd_var", "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_sd")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means[is.na(reverse_ancova_means)] <- FALSE
  if (length(reverse_ancova_means) == 1) reverse_ancova_means = c(rep(reverse_ancova_means, length(ancova_mean_exp)))
  if (length(reverse_ancova_means) != length(ancova_mean_exp)) stop("The length of the 'reverse_ancova_means' argument is incorrectly specified.")

  # A negative SD is impossible; it was squared away below into an ordinary-looking
  # estimate, where es_from_means_sd() refuses it (audit 2026-10-07). Zero is kept for
  # one arm, as there.
  ancova_mean_sd_exp <- .nonneg_or_na(ancova_mean_sd_exp)
  ancova_mean_sd_nexp <- .nonneg_or_na(ancova_mean_sd_nexp)
  # The count is handed down as received: es_from_ancova_means_sd_pooled_adj() and
  # .es_from_d() refuse a negative one (and a model without residual df) on d, and
  # .blank_ancova_md_no_df() below applies the same rule to md (audit 2026-11-02b A-01).
  # .q_or_na() here used to turn a negative count into an unknown one, so d was kept.
  q_raw <- n_cov_ancova
  n_cov_ancova <- .q_or_na(n_cov_ancova)   # see .q_or_na()
  df <- n_exp + n_nexp - 2 - n_cov_ancova
  df <- ifelse(!is.na(df) & df > 0, df, NA_real_)
  ancova_mean_sd_pooled <- sqrt(((n_exp - 1) * ancova_mean_sd_exp^2 +
    (n_nexp - 1) * ancova_mean_sd_nexp^2) / (n_exp + n_nexp - 2))

  es <- es_from_ancova_means_sd_pooled_adj(
    ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_sd_pooled = ancova_mean_sd_pooled, cov_outcome_r = cov_outcome_r,
    n_cov_ancova = q_raw, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_means = reverse_ancova_means
  )


  es$md <- ifelse(reverse_ancova_means,
                  ancova_mean_nexp - ancova_mean_exp,
                  ancova_mean_exp - ancova_mean_nexp)
  es$md_se <- sqrt(ancova_mean_sd_exp^2/n_exp + ancova_mean_sd_nexp^2/n_nexp)
  es$md_ci_lo <- es$md - qt(.975, df) * es$md_se
  es$md_ci_up <- es$md + qt(.975, df) * es$md_se
  es <- .blank_ancova_md_no_df(es, n_exp, n_nexp, q_raw)

  es$info_used <- "ancova_means_sd"

  return(es)
}
#' Convert means and standard errors of two independent groups obtained from an ANCOVA model into several effect size measures
#'
#' @param ancova_mean_exp adjusted mean of participants in the experimental/exposed group.
#' @param ancova_mean_nexp adjusted mean of participants in the non-experimental/non-exposed group.
#' @param ancova_mean_se_exp standard error of the adjusted mean of the experimental/exposed group.
#' @param ancova_mean_se_nexp standard error of the adjusted mean of the non-experimental/non-exposed group.
#' @param cov_outcome_r pooled within-group correlation between the outcome and the
#'   covariate(s), or the multiple correlation when the ANCOVA model has several
#'   covariates. It is the R in \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not supply the
#'   total-sample correlation, or the square root of the model R-squared (which also
#'   absorbs the group effect). Either one biases the effect size and its standard error
#'   by the same factor; the p-value is unchanged, so no quality flag can detect the
#'   error.
#' @param n_cov_ancova number of covariates in the ANCOVA model.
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
#' @param reverse_ancova_means a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function converts the adjusted means standard errors of two independent groups
#' into standard deviations,
#' and then relies on the calculations of the \code{\link{es_from_ancova_means_sd}} function.
#'
#' The standard errors are converted into standard deviations with:
#' \deqn{ancova\_mean\_sd\_exp = ancova\_mean\_se\_exp * \sqrt{n\_exp}}
#' \deqn{ancova\_mean\_sd\_nexp = ancova\_mean\_se\_nexp * \sqrt{n\_nexp}}
#' Calculations of the \code{\link{es_from_ancova_means_sd}()} are then applied.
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
#'  \code{required input data} \tab See 'Adjusted: Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' @note
#' This function has to assume that the two groups were balanced on the covariate; when
#' they were not, the effect size and its standard error are both attenuated, though less
#' than in the functions built from a test statistic. Prefer
#' \code{\link{es_from_ancova_means_sd}()} when the adjusted standard deviations are
#' reported. 
#'
#' @export es_from_ancova_means_se
#'
#' @md
#'
#' @examples
#' es_from_ancova_means_se(
#'   n_exp = 55, n_nexp = 55,
#'   ancova_mean_exp = 2.3, ancova_mean_se_exp = 1.2,
#'   ancova_mean_nexp = 1.9, ancova_mean_se_nexp = 0.9,
#'   cov_outcome_r = 0.2, n_cov_ancova = 3
#' )
es_from_ancova_means_se <- function(n_exp, n_nexp,
                                    ancova_mean_exp, ancova_mean_nexp,
                                    ancova_mean_se_exp, ancova_mean_se_nexp,
                                    cov_outcome_r, n_cov_ancova,
                                    smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_means) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  .recycle_present_args(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_nexp",
                        "ancova_mean_se_exp", "ancova_mean_se_nexp", "cov_outcome_r",
                        "n_cov_ancova", "smd_to_cor", "smd_var", "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_se")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means[is.na(reverse_ancova_means)] <- FALSE



  # the SE guard of es_from_means_se(): a non-positive SE is NA (audit 2026-10-07)
  ancova_mean_sd_exp <- .positive_or_na(ancova_mean_se_exp) * sqrt(n_exp)
  ancova_mean_sd_nexp <- .positive_or_na(ancova_mean_se_nexp) * sqrt(n_nexp)


  es <- es_from_ancova_means_sd(
    n_exp = n_exp, n_nexp = n_nexp,
    ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_sd_exp = ancova_mean_sd_exp, ancova_mean_sd_nexp = ancova_mean_sd_nexp,
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_means = reverse_ancova_means
  )

  es$info_used <- "ancova_means_se"

  return(es)
}
#' Convert means and 95% CIs of two independent groups obtained from an ANCOVA model into several effect size measures
#'
#' @param ancova_mean_exp adjusted mean of participants in the experimental/exposed group.
#' @param ancova_mean_nexp adjusted mean of participants in the non-experimental/non-exposed group.
#' @param ancova_mean_ci_lo_exp lower bound of the adjusted 95% CI of the mean of the experimental/exposed group
#' @param ancova_mean_ci_up_exp upper bound of the adjusted 95% CI of the mean of the experimental/exposed group
#' @param ancova_mean_ci_lo_nexp lower bound of the adjusted 95% CI of the mean of the non-experimental/non-exposed group.
#' @param ancova_mean_ci_up_nexp upper bound of the adjusted 95% CI of the mean of the non-experimental/non-exposed group.
#' @param cov_outcome_r pooled within-group correlation between the outcome and the
#'   covariate(s), or the multiple correlation when the ANCOVA model has several
#'   covariates. It is the R in \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not supply the
#'   total-sample correlation, or the square root of the model R-squared (which also
#'   absorbs the group effect). Either one biases the effect size and its standard error
#'   by the same factor; the p-value is unchanged, so no quality flag can detect the
#'   error.
#' @param n_cov_ancova number of covariates in the ANCOVA model.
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
#' @param reverse_ancova_means a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function converts the adjusted means 95% CI of two independent groups
#' into a standard error,
#' and then relies on the calculations of the \code{\link{es_from_ancova_means_se}()} function.
#'
#' The 95% CIs are converted into standard errors with the t distribution on the error
#' degrees of freedom of the ANCOVA (Borenstein, 2009, table 12.3):
#' \deqn{ancova\_mean\_se\_exp = \frac{ancova\_mean\_ci\_up\_exp - ancova\_mean\_ci\_lo\_exp}{2 * qt(0.975, df = n\_exp + n\_nexp - 2 - n\_cov\_ancova)}}
#' \deqn{ancova\_mean\_se\_nexp = \frac{ancova\_mean\_ci\_up\_nexp - ancova\_mean\_ci\_lo\_nexp}{2 * qt(0.975, df = n\_exp + n\_nexp - 2 - n\_cov\_ancova)}}
#' Calculations of the \code{\link{es_from_ancova_means_se}()} are then applied.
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
#'  \code{required input data} \tab See 'Adjusted: Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @note
#' This function has to assume that the two groups were balanced on the covariate; when
#' they were not, the effect size and its standard error are both attenuated, though less
#' than in the functions built from a test statistic. Prefer
#' \code{\link{es_from_ancova_means_sd}()} when the adjusted standard deviations are
#' reported.
#'
#' @export es_from_ancova_means_ci
#'
#' @md
#'
#' @examples
#' es_from_ancova_means_ci(
#'   n_exp = 55, n_nexp = 55, cov_outcome_r = 0.5, n_cov_ancova = 4,
#'   ancova_mean_exp = 25, ancova_mean_ci_lo_exp = 15, ancova_mean_ci_up_exp = 35,
#'   ancova_mean_nexp = 18, ancova_mean_ci_lo_nexp = 12, ancova_mean_ci_up_nexp = 24
#' )
es_from_ancova_means_ci <- function(n_exp, n_nexp,
                                    ancova_mean_exp, ancova_mean_ci_lo_exp, ancova_mean_ci_up_exp,
                                    ancova_mean_nexp, ancova_mean_ci_lo_nexp, ancova_mean_ci_up_nexp,
                                    cov_outcome_r, n_cov_ancova,
                                    smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_means) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  .recycle_present_args(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_ci_lo_exp",
                        "ancova_mean_ci_up_exp", "ancova_mean_nexp", "ancova_mean_ci_lo_nexp",
                        "ancova_mean_ci_up_nexp", "cov_outcome_r", "n_cov_ancova",
                        "smd_to_cor", "smd_var", "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_ci")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means[is.na(reverse_ancova_means)] <- FALSE

  q_raw <- n_cov_ancova   # handed down as received (see es_from_ancova_means_sd())
  n_cov_ancova <- .q_or_na(n_cov_ancova)   # see .q_or_na()
  df_model <- n_exp + n_nexp - 2 - n_cov_ancova

  # .ci_width(): a transposed interval is the same interval, as in es_from_means_ci()
  ancova_se_exp <- .ci_width(ancova_mean_ci_lo_exp, ancova_mean_ci_up_exp) / (2 * qt(0.975, df_model))
  ancova_se_nexp <- .ci_width(ancova_mean_ci_lo_nexp, ancova_mean_ci_up_nexp) / (2 * qt(0.975, df_model))

  es <- es_from_ancova_means_se(
    n_exp = n_exp, n_nexp = n_nexp,
    ancova_mean_exp = ancova_mean_exp,
    ancova_mean_se_exp = ancova_se_exp,
    ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_se_nexp = ancova_se_nexp,
    cov_outcome_r = cov_outcome_r, n_cov_ancova = q_raw,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_means = reverse_ancova_means
  )

  es$info_used <- "ancova_means_ci"

  return(es)
}
#' Convert means and adjusted pooled standard deviation of two independent groups obtained from an ANCOVA model into several effect size measures
#'
#' @param ancova_mean_exp adjusted mean of participants in the experimental/exposed group.
#' @param ancova_mean_nexp adjusted mean of participants in the non-experimental/non-exposed group.
#' @param ancova_mean_sd_pooled adjusted pooled standard deviation.
#' @param cov_outcome_r pooled within-group correlation between the outcome and the
#'   covariate(s), or the multiple correlation when the ANCOVA model has several
#'   covariates. It is the R in \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not supply the
#'   total-sample correlation, or the square root of the model R-squared (which also
#'   absorbs the group effect). Either one biases the effect size and its standard error
#'   by the same factor; the p-value is unchanged, so no quality flag can detect the
#'   error.
#' @param n_cov_ancova number of covariates in the ANCOVA model.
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
#' @param reverse_ancova_means a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function converts the adjusted pooled standard deviations of two independent groups
#' into a crude pooled standard deviation,
#' and then relies on the calculations of the \code{\link{es_from_ancova_means_sd_pooled_crude}()} function.
#'
#' The adjusted pooled SD is converted into a crude pooled SD with eq. 12.24 of
#' Borenstein (2009):
#' \deqn{mean\_sd\_pooled =  \frac{ancova\_mean\_sd\_pooled}{\sqrt{1 - cov\_outcome\_r^2}}}
#'
#' Calculations of the \code{\link{es_from_ancova_means_sd_pooled_crude}()} are then applied.
#'
#' The mean difference does not need the correlation: its standard error is the adjusted
#' pooled SD times \eqn{\sqrt{1/n\_exp + 1/n\_nexp}}, so it is returned when
#' \code{cov_outcome_r} is missing. Only the standardized effect sizes need it.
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
#'  \code{required input data} \tab See 'Adjusted: Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_ancova_means_sd_pooled_adj
#'
#' @md
#'
#' @examples
#' es_from_ancova_means_sd_pooled_adj(
#'   ancova_mean_exp = 98, ancova_mean_nexp = 87,
#'   ancova_mean_sd_pooled = 17, cov_outcome_r = 0.2,
#'   n_cov_ancova = 3, n_exp = 20, n_nexp = 20
#' )
es_from_ancova_means_sd_pooled_adj <- function(ancova_mean_exp, ancova_mean_nexp,
                                               ancova_mean_sd_pooled, cov_outcome_r,
                                               n_cov_ancova, n_exp, n_nexp,
                                               smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_means) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("ancova_mean_exp", "ancova_mean_nexp", "ancova_mean_sd_pooled", "cov_outcome_r",
                        "n_cov_ancova", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                        "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_sd_pooled_adj")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means[is.na(reverse_ancova_means)] <- FALSE
  if (length(reverse_ancova_means) == 1) reverse_ancova_means = c(rep(reverse_ancova_means, length(ancova_mean_exp)))
  if (length(reverse_ancova_means) != length(ancova_mean_exp)) stop("The length of the 'reverse_ancova_means' argument is incorrectly specified.")

  # Divides by the supplied SD, so a non-positive one sign-flips d while md keeps
  # its own sign. See R/internal_guards.R.
  ancova_mean_sd_pooled <- .positive_or_na(ancova_mean_sd_pooled)

  sd_within <- ancova_mean_sd_pooled / sqrt(1 - cov_outcome_r^2)

  d <- (ancova_mean_exp - ancova_mean_nexp) / sd_within

  es <- .es_from_d(
    d = d, cov_outcome_r = cov_outcome_r,
    adjusted = TRUE,
    n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_ancova_means
  )

  es$info_used <- "ancova_means_sd_pooled_adj"

  es$md <- ifelse(reverse_ancova_means,
    ancova_mean_nexp - ancova_mean_exp,
    ancova_mean_exp - ancova_mean_nexp
  )
  # The SE of a difference of adjusted means is the residual SD times sqrt(1/n1 + 1/n2)
  # (es_from_ancova_md_sd(), es_from_ancova_means_sd()). Written through sd_within it was
  # sqrt(N/(n1 n2) (1 - R^2) sd_within^2), in which R cancels exactly, but a missing
  # cov_outcome_r made it NA and the row was lost under measure = "md" (audit 2026-11-02b
  # A-04). Only the standardized estimate needs R (the marginal SD).
  es$md_se <- ancova_mean_sd_pooled * sqrt(1 / n_exp + 1 / n_nexp)
  df_md <- n_exp + n_nexp - 2 - .q_or_na(n_cov_ancova)
  df_md <- ifelse(!is.na(df_md) & df_md > 0, df_md, NA_real_)
  es$md_ci_lo <- es$md - qt(.975, df_md) * es$md_se
  es$md_ci_up <- es$md + qt(.975, df_md) * es$md_se
  # no residual df, or a negative covariate count: md as d (audit 2026-11-02b A-01)
  es <- .blank_ancova_md_no_df(es, n_exp, n_nexp, n_cov_ancova)

  return(es)
}

#' Convert adjusted means obtained from an ANCOVA model and crude pooled standard deviation of two independent groups into several effect size measures
#'
#' @param ancova_mean_exp adjusted mean of participants in the experimental/exposed group.
#' @param ancova_mean_nexp adjusted mean of participants in the non-experimental/non-exposed group.
#' @param mean_sd_pooled crude pooled standard deviation.
#' @param cov_outcome_r pooled within-group correlation between the outcome and the
#'   covariate(s), or the multiple correlation when the ANCOVA model has several
#'   covariates: the R in \eqn{MSE_{ANCOVA} = MSW (1 - R^2)}. Do not supply the
#'   total-sample correlation, or the square root of the model R-squared (which also
#'   absorbs the group effect). Here it affects the standard error only (see Details).
#' @param n_cov_ancova number of covariates in the ANCOVA model.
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
#' @param reverse_ancova_means a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function first computes an "adjusted" mean difference (MD) and Cohen's d (D)
#' from the adjusted means and crude pooled standard deviation of two independent groups.
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' Cohen's d is:
#' \deqn{d =  \frac{ancova\_mean\_exp - ancova\_mean\_nexp}{mean\_sd\_pooled}}
#'
#' The mean difference and its standard error are:
#' \deqn{md =  ancova\_mean\_exp - ancova\_mean\_nexp}
#' \deqn{md\_se =  \sqrt{\frac{n\_exp + n\_nexp}{n\_exp * n\_nexp} * (1 - cov\_outcome\_r^2) * mean\_sd\_pooled^2}}
#'
#' Here you supply an SD that is already marginal
#' (`mean_sd_pooled`), so `cov_outcome_r` does not rescale it. It enters the sampling
#' variance only, through the \eqn{(1 - R^2)} factor of eq. 12.26 of Borenstein (2009). A misspecified
#' value therefore leaves the effect size exactly unchanged but changes its standard
#' error; nothing cancels, so the p-value moves. Supplying 0.9 where the truth is 0
#' multiplies `d_se` by 0.48 and the t statistic by 2.07, a roughly 4-fold inflation of
#' the study's inverse-variance weight. In the residual-SD `es_from_ancova_*` functions,
#' by contrast, the estimate and the SE move by the same factor and the p-value is
#' unaffected. [es_from_cohen_d_adj()] is the only other function that works this way.
#' The input check of [convert_df()] warns when `cov_outcome_r` is missing, not when it
#' is wrong.
#'
#' Then, calculations of the \code{\link{es_from_ancova_means_sd}()} and \code{\link{es_from_cohen_d_adj}()} are applied.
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
#'  \code{required input data} \tab See 'Adjusted: Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_ancova_means_sd_pooled_crude
#'
#' @md
#'
#' @examples
#' es_from_ancova_means_sd_pooled_crude(
#'   ancova_mean_exp = 29, ancova_mean_nexp = 34,
#'   mean_sd_pooled = 7, cov_outcome_r = 0.2,
#'   n_cov_ancova = 3, n_exp = 20, n_nexp = 20
#' )
es_from_ancova_means_sd_pooled_crude <- function(ancova_mean_exp, ancova_mean_nexp,
                                                 mean_sd_pooled, cov_outcome_r, n_cov_ancova,
                                                 n_exp, n_nexp, smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_means) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("ancova_mean_exp", "ancova_mean_nexp", "mean_sd_pooled", "cov_outcome_r",
                        "n_cov_ancova", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                        "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_sd_pooled_crude")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means[is.na(reverse_ancova_means)] <- FALSE
  if (length(reverse_ancova_means) == 1) reverse_ancova_means = c(rep(reverse_ancova_means, length(ancova_mean_exp)))
  if (length(reverse_ancova_means) != length(ancova_mean_exp)) stop("The length of the 'reverse_ancova_means' argument is incorrectly specified.")

  # Divides by the supplied SD, so a non-positive one sign-flips d while md keeps
  # its own sign. See R/internal_guards.R.
  mean_sd_pooled <- .positive_or_na(mean_sd_pooled)

  d <- (ancova_mean_exp - ancova_mean_nexp) / mean_sd_pooled

  es <- .es_from_d(
    d = d, cov_outcome_r = cov_outcome_r,
    adjusted = TRUE,
    n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_ancova_means
  )

  es$info_used <- "ancova_means_sd_pooled"

  es$md <- ifelse(reverse_ancova_means,
    ancova_mean_nexp - ancova_mean_exp,
    ancova_mean_exp - ancova_mean_nexp
  )

  es$md_se <- sqrt((n_exp + n_nexp) / (n_exp * n_nexp) * (1 - cov_outcome_r^2) * mean_sd_pooled^2)
  df_md <- n_exp + n_nexp - 2 - .q_or_na(n_cov_ancova)
  df_md <- ifelse(!is.na(df_md) & df_md > 0, df_md, NA_real_)
  es$md_ci_lo <- es$md - qt(.975, df_md) * es$md_se
  es$md_ci_up <- es$md + qt(.975, df_md) * es$md_se
  # no residual df, or a negative covariate count: md as d (audit 2026-11-02b A-01)
  es <- .blank_ancova_md_no_df(es, n_exp, n_nexp, n_cov_ancova)

  return(es)
}
