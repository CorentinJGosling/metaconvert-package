#' Convert an adjusted mean difference and adjusted standard deviation between two independent groups obtained from an ANCOVA model into several effect size measures
#'
#' @param ancova_md adjusted mean difference between two independent groups
#' @param ancova_md_sd covariate-adjusted pooled within-group standard deviation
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
#' @param reverse_ancova_md a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function first computes an "adjusted" Cohen's d (D), Hedges' g (G)
#' from the adjusted mean difference (MD).
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' The standard error of the adjusted MD and its confidence interval are:
#' \deqn{md\_se = ancova\_md\_sd * \sqrt{\frac{1}{n\_exp} + \frac{1}{n\_nexp}}}
#' \deqn{md\_lo = md - md\_se * qt(.975, n\_exp + n\_nexp-2-n\_cov\_ancova)}
#' \deqn{md\_up = md + md\_se * qt(.975, n\_exp + n\_nexp-2-n\_cov\_ancova)}
#'
#' Cohen's d is standardized on the unadjusted pooled SD, recovered with eq. 12.24 of
#' Borenstein (2009):
#' \deqn{md\_sd = \frac{ancova\_md\_sd}{\sqrt{1 - cov\_outcome\_r^2}}}
#'
#' Cohen's d is then (Borenstein, 2009, table 12.3):
#' \deqn{d = \frac{ancova\_md}{md\_sd}}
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
#'  \code{required input data} \tab See 'Adjusted: Mean difference and dispersion'\cr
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
#' @export es_from_ancova_md_sd
#'
#' @md
#'
#' @examples
#' es_from_ancova_md_sd(
#'   ancova_md = 4, ancova_md_sd = 2,
#'   cov_outcome_r = 0.5, n_cov_ancova = 5,
#'   n_exp = 20, n_nexp = 22
#' )
es_from_ancova_md_sd <- function(ancova_md, ancova_md_sd,
                                 cov_outcome_r, n_cov_ancova,
                                 n_exp, n_nexp,
                                 smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                 reverse_ancova_md) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("ancova_md", "ancova_md_sd", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                        "smd_to_cor", "smd_var", "reverse_ancova_md"),
                        environment(), "es_from_ancova_md_sd")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_md)) reverse_ancova_md <- rep(FALSE, length(ancova_md))
  reverse_ancova_md[is.na(reverse_ancova_md)] <- FALSE
  if (length(reverse_ancova_md) == 1) reverse_ancova_md = c(rep(reverse_ancova_md, length(ancova_md)))
  if (length(reverse_ancova_md) != length(ancova_md)) stop("The length of the 'reverse_ancova_md' argument is incorrectly specified.")

  # A standard deviation cannot be negative or zero, and there is no sensible recovery
  # from one: dividing by it sign-flips (or blows up) d while md keeps its own sign.
  # Blank the row instead of returning a confidently wrong effect size. See
  # R/internal_guards.R.
  ancova_md_sd <- .positive_or_na(ancova_md_sd)

  md_sd <- ancova_md_sd / sqrt(1 - cov_outcome_r^2)

  d <- ancova_md / md_sd

  es <- .es_from_d(
    d = d, cov_outcome_r = cov_outcome_r,
    adjusted = TRUE,
    n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_ancova_md
  )

  es$info_used <- "ancova_md_sd"

  es$md <- ifelse(reverse_ancova_md, -ancova_md, ancova_md)
  es$md_se <- ancova_md_sd * sqrt(1 / n_exp + 1 / n_nexp)
  q_raw <- n_cov_ancova
  n_cov_ancova <- .q_or_na(n_cov_ancova)   # see .q_or_na()
  # qt() at df <= 0 is NaN with a warning; the row is blanked just below anyway
  df_md <- n_exp + n_nexp - 2 - n_cov_ancova
  df_md <- ifelse(!is.na(df_md) & df_md > 0, df_md, NA_real_)
  es$md_ci_lo <- es$md - qt(.975, df_md) * es$md_se
  es$md_ci_up <- es$md + qt(.975, df_md) * es$md_se
  # no residual df, or a negative covariate count: md as d (audit 2026-11-02b A-01)
  es <- .blank_ancova_md_no_df(es, n_exp, n_nexp, q_raw)

  return(es)
}


#' Convert an adjusted mean difference and standard error between two independent groups obtained from an ANCOVA model into several effect size measures
#'
#' @param ancova_md adjusted mean difference between two independent groups
#' @param ancova_md_se covariate-adjusted standard error of the mean difference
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
#' @param reverse_ancova_md a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function converts the mean difference (MD) standard error into a standard deviation,
#' and then relies on the calculations of the \code{\link{es_from_ancova_md_sd}} function.
#'
#' The standard error is converted into a standard deviation with:
#' \deqn{ancova\_md\_sd =\frac{ancova\_md\_se}{\sqrt{1 / n\_exp + 1 / n\_nexp}}}
#' Calculations of the \code{\link{es_from_ancova_md_sd}()} are then applied.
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
#'  \code{required input data} \tab See 'Adjusted: Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @note
#' This function has to assume that the two groups were balanced on the covariate; when
#' they were not, the effect size and its standard error are both attenuated. Prefer
#' \code{\link{es_from_ancova_md_sd}()} when the residual standard deviation is
#' reported.
#'
#' @export es_from_ancova_md_se
#'
#' @md
#'
#' @examples
#' es_from_ancova_md_se(
#'   ancova_md = 4, ancova_md_se = 2,
#'   cov_outcome_r = 0.5, n_cov_ancova = 5,
#'   n_exp = 20, n_nexp = 22
#' )
es_from_ancova_md_se <- function(ancova_md, ancova_md_se,
                                 cov_outcome_r, n_cov_ancova,
                                 n_exp, n_nexp,
                                 smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                 reverse_ancova_md) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first, reverse flag included (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("ancova_md", "ancova_md_se", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                        "smd_to_cor", "smd_var", "reverse_ancova_md"),
                        environment(), "es_from_ancova_md_se")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_md)) reverse_ancova_md <- rep(FALSE, length(ancova_md))
  reverse_ancova_md[is.na(reverse_ancova_md)] <- FALSE
  if (length(reverse_ancova_md) == 1) reverse_ancova_md = c(rep(reverse_ancova_md, length(ancova_md)))
  if (length(reverse_ancova_md) != length(ancova_md)) stop("The length of the 'reverse_ancova_md' argument is incorrectly specified.")

  ancova_md_se <- .positive_or_na(ancova_md_se)
  ancova_md_sd <- ancova_md_se / sqrt(1/n_exp + 1/n_nexp)

  es <- es_from_ancova_md_sd(ancova_md = ancova_md,
                             ancova_md_sd = ancova_md_sd,
                             cov_outcome_r = cov_outcome_r,
                             n_cov_ancova = n_cov_ancova,
                             n_exp = n_exp, n_nexp = n_nexp,
                             smd_to_cor = smd_to_cor, smd_var = smd_var,
                             reverse_ancova_md = reverse_ancova_md)

  es$info_used <- "ancova_md_se"

  return(es)
}


#' Convert an adjusted mean difference and its 95% CI between two independent groups obtained from an ANCOVA model into several effect size measures
#'
#' @param ancova_md adjusted mean difference between two independent groups
#' @param ancova_md_ci_lo lower bound of the covariate-adjusted 95% CI of the mean difference
#' @param ancova_md_ci_up upper bound of the covariate-adjusted 95% CI of the mean difference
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
#' @param reverse_ancova_md a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function converts the mean difference (MD) 95% CI into a standard error,
#' and then relies on the calculations of the \code{\link{es_from_ancova_md_se}} function.
#'
#' The 95% CI is converted into a standard error with the t distribution on the error
#' degrees of freedom of the ANCOVA (Borenstein, 2009, table 12.3):
#' \deqn{md\_se = \frac{ancova\_md\_ci\_up - ancova\_md\_ci\_lo}{(2 * qt(0.975, n\_exp + n\_nexp - 2 - n\_cov\_ancova))}}
#' Calculations of the \code{\link{es_from_ancova_md_se}()} are then applied.
#'
#' @note
#' This function has to assume that the two groups were balanced on the covariate; when
#' they were not, the effect size and its standard error are both attenuated. Prefer
#' \code{\link{es_from_ancova_md_sd}()} when the residual standard deviation is
#' reported.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_ancova_md_ci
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
#'  \code{required input data} \tab See 'Adjusted: Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' es_from_ancova_md_ci(
#'   ancova_md = 4, ancova_md_ci_lo = 2,
#'   ancova_md_ci_up = 6,
#'   cov_outcome_r = 0.5, n_cov_ancova = 5,
#'   n_exp = 20, n_nexp = 22
#' )
es_from_ancova_md_ci <- function(ancova_md, ancova_md_ci_lo, ancova_md_ci_up,
                                 cov_outcome_r, n_cov_ancova,
                                 n_exp, n_nexp,
                                 smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                 reverse_ancova_md) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first, reverse flag included (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("ancova_md", "ancova_md_ci_lo", "ancova_md_ci_up", "cov_outcome_r",
                        "n_cov_ancova", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                        "reverse_ancova_md"),
                        environment(), "es_from_ancova_md_ci")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_md)) reverse_ancova_md <- rep(FALSE, length(ancova_md))
  reverse_ancova_md[is.na(reverse_ancova_md)] <- FALSE
  if (length(reverse_ancova_md) == 1) reverse_ancova_md = c(rep(reverse_ancova_md, length(ancova_md)))
  if (length(reverse_ancova_md) != length(ancova_md)) stop("The length of the 'reverse_ancova_md' argument is incorrectly specified.")

  # A transposed CI (ci_lo > ci_up) describes the same interval, so its width is the
  # same. Taken as ci_up - ci_lo the width is negative, which flows into a negative SE,
  # then a negative SD, and finally a sign-flipped d while md keeps its original sign:
  # an effect size pointing the opposite way to the mean difference it came from. See
  # R/internal_guards.R.
  # The refused count (.q_or_na()) serves the local qt() only: the count as received goes
  # on to es_from_ancova_md_se(), whose .blank_ancova_md_no_df() must see a negative one
  # to blank md as its siblings do. Passed as NA, md came back without an SE (audit
  # 2026-11-06, nB-07; A-01 of 2026-11-02).
  q_use <- .q_or_na(n_cov_ancova)   # see .q_or_na()
  ancova_md_se <- .ci_width(ancova_md_ci_lo, ancova_md_ci_up) / (2 * qt(0.975, n_exp + n_nexp - 2 - q_use))

  es <- es_from_ancova_md_se(ancova_md = ancova_md,
                             ancova_md_se = ancova_md_se,
                             cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
                             n_exp = n_exp, n_nexp = n_nexp,
                             smd_to_cor = smd_to_cor, smd_var = smd_var,
                             reverse_ancova_md = reverse_ancova_md)

  es$info_used <- "ancova_md_ci"

  return(es)
}

#' Convert an adjusted mean difference and its p-value between two independent groups obtained from an ANCOVA model into several effect size measures
#'
#' @param ancova_md adjusted mean difference between two independent groups
#' @param ancova_md_pval p-value (two-tailed) of the adjusted mean difference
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
#' @param reverse_ancova_md a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function converts the mean difference (MD) p-value into a standard error,
#' and then relies on the calculations of the \code{\link{es_from_ancova_md_se}()} function.
#'
#' The p-value is converted into a t statistic on the error degrees of freedom of the
#' ANCOVA (Borenstein, 2009, table 12.3), and then into a standard error:
#' \deqn{t = qt(p = \frac{ancova\_md\_pval}{2}, df = n\_exp + n\_nexp - 2 - n\_cov\_ancova)}
#' \deqn{ancova\_md\_se = | \frac{ancova\_md}{t} |}
#' Calculations of the \code{\link{es_from_ancova_md_se}()} are then applied.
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
#'  \code{required input data} \tab See 'Adjusted: Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @note
#' This function has to assume that the two groups were balanced on the covariate; when
#' they were not, the effect size and its standard error are both attenuated. Prefer
#' \code{\link{es_from_ancova_md_sd}()} when the residual standard deviation is
#' reported.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_ancova_md_pval
#'
#' @md
#'
#' @examples
#' es_from_ancova_md_pval(
#'   ancova_md = 4, ancova_md_pval = 0.05,
#'   cov_outcome_r = 0.5, n_cov_ancova = 5,
#'   n_exp = 20, n_nexp = 22
#' )
es_from_ancova_md_pval <- function(ancova_md, ancova_md_pval,
                                   cov_outcome_r, n_cov_ancova,
                                   n_exp, n_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                   reverse_ancova_md) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before qt() can recycle the p-value silently
  # (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("ancova_md", "ancova_md_pval", "cov_outcome_r", "n_cov_ancova",
                        "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_ancova_md"),
                        environment(), "es_from_ancova_md_pval")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_md)) reverse_ancova_md <- rep(FALSE, length(ancova_md))
  reverse_ancova_md[is.na(reverse_ancova_md)] <- FALSE
  if (length(reverse_ancova_md) == 1) reverse_ancova_md = c(rep(reverse_ancova_md, length(ancova_md)))
  if (length(reverse_ancova_md) != length(ancova_md)) stop("The length of the 'reverse_ancova_md' argument is incorrectly specified.")

  ancova_md_pval <- .pval_or_na(ancova_md_pval)  # see .pval_or_na()
  # the count as received goes on to es_from_ancova_md_se(), see es_from_ancova_md_ci()
  # (audit 2026-11-06, nB-07)
  q_use <- .q_or_na(n_cov_ancova)                # see .q_or_na()
  t <- qt(p = ancova_md_pval / 2,
          df = n_exp + n_nexp - 2 - q_use,
          lower.tail = FALSE)

  ancova_md_se <- abs(ancova_md / t)

  es <- es_from_ancova_md_se(ancova_md = ancova_md,
                             ancova_md_se = ancova_md_se,
                             cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
                             n_exp = n_exp, n_nexp = n_nexp,
                             smd_to_cor = smd_to_cor, smd_var = smd_var,
                             reverse_ancova_md = reverse_ancova_md)

  es$info_used <- "ancova_md_pval"

  return(es)
}
