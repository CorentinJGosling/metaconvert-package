#' Convert the ANCOVA means and SDs of two groups
#'
#' @param ancova_mean_exp Adjusted mean of the exposed group
#' @param ancova_mean_nexp Adjusted mean of the non-exposed group
#' @param ancova_mean_sd_exp Adjusted (residual) SD of the exposed group
#' @param ancova_mean_sd_nexp Adjusted (residual) SD of the non-exposed group
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups (the multiple correlation when the model has several covariates). A correlation
#'   in the whole sample, or the square root of the R-squared of the model, biases the effect
#'   size and its standard error without changing the p-value, so no check can detect it
#' @param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing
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
#' @param reverse_ancova_means If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes an adjusted mean difference (MD), Cohen's d (D) and Hedges' g (G)
#' from the adjusted means and SDs of two groups. The odds ratio (OR) and the correlations
#' (R, Z) are converted from the Cohen's d as in [es_from_cohen_d_adj()].
#'
#' ## Mean difference
#' The mean difference uses the adjusted SDs. Its interval uses the t distribution with
#' \eqn{n\_exp + n\_nexp - 2 - n\_cov\_ancova} degrees of freedom, as do those of D and G
#' \deqn{md = ancova\_mean\_exp - ancova\_mean\_nexp}
#' \deqn{md\_se = \sqrt{\frac{ancova\_mean\_sd\_exp^2}{n\_exp} + \frac{ancova\_mean\_sd\_nexp^2}{n\_nexp}}}
#'
#' ## Standardized effect sizes
#' The adjusted SDs are brought back to the unadjusted scale (Borenstein, 2009, eq. 12.24),
#' and the Cohen's d is standardized by their pooled value (Borenstein, 2009, table 12.3)
#' \deqn{mean\_sd\_exp = \frac{ancova\_mean\_sd\_exp}{\sqrt{1 - cov\_outcome\_r^2}}}
#' \deqn{mean\_sd\_pooled = \sqrt{\frac{(n\_exp - 1) * mean\_sd\_exp^2 + (n\_nexp - 1) * mean\_sd\_nexp^2}{n\_exp+n\_nexp-2}}}
#' \deqn{cohen\_d =  \frac{ancova\_mean\_exp - ancova\_mean\_nexp}{mean\_sd\_pooled}}
#' \deqn{cohen\_d\_se = \sqrt{\frac{(n\_exp+n\_nexp)*(1-cov\_outcome\_r^2)}{n\_exp*n\_nexp} + \frac{cohen\_d^2}{2(n\_exp+n\_nexp)}}}
#'
#' ## Balance on the covariate
#' The standard error assumes that the groups were balanced on the covariate. When they were
#' not, it is slightly too small and the study gets a little too much weight, while the
#' effect size is unaffected (Lai and Kelley, 2012).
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_nexp", "ancova_mean_sd_exp",
                        "ancova_mean_sd_nexp", "cov_outcome_r",
                        "n_cov_ancova"), environment(), "es_from_ancova_means_sd")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # an omitted covariate count is 0, as a blank cell in convert_df(): 13 of the 16 ANCOVA
  # routes stopped on R's own error, 3 read it as 0 (audit 2026-11-15, jE-03)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  # A scalar argument beside vector siblings is recycled before anything is sized from
  # it: a scalar ancova_mean_exp gave every row row 1's md and md interval (2026-11-02).
  .recycle_present_args(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_nexp",
                        "ancova_mean_sd_exp", "ancova_mean_sd_nexp", "cov_outcome_r",
                        "n_cov_ancova", "smd_to_cor", "smd_var", "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_sd")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means <- .read_flag_argument(reverse_ancova_means, "reverse_ancova_means", "es_from_ancova_means_sd")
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
  # A group of one participant has no SD: its weight n - 1 is 0 whether or not an SD was
  # entered for it, as in es_from_means_sd() (broad audit of 59f8bb0, hE-09, I-4)
  .ss <- function(n, s) ifelse(!is.na(n) & n == 1, 0, (n - 1) * s^2)
  ancova_mean_sd_pooled <- sqrt((.ss(n_exp, ancova_mean_sd_exp) +
    .ss(n_nexp, ancova_mean_sd_nexp)) / (n_exp + n_nexp - 2))

  es <- es_from_ancova_means_sd_pooled_adj(
    ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_sd_pooled = ancova_mean_sd_pooled, cov_outcome_r = cov_outcome_r,
    n_cov_ancova = q_raw, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_means = reverse_ancova_means
  )


  es$md <- ifelse(reverse_ancova_means,
                  ancova_mean_nexp - ancova_mean_exp,
                  ancova_mean_exp - ancova_mean_nexp)
  # md_se as in es_from_means_sd(): no standard error from two SDs of 0 (an infinite
  # weight; hE-01) nor from the SD of a group of one participant, which does not exist
  # (A-02; hE-05). md is kept. Broad audit of 59f8bb0, I-4.
  md_var <- ancova_mean_sd_exp^2/n_exp + ancova_mean_sd_nexp^2/n_nexp
  n_ok <- !is.na(n_exp) & n_exp >= 2 & !is.na(n_nexp) & n_nexp >= 2
  es$md_se <- ifelse(n_ok & !is.na(md_var) & md_var > 0, sqrt(md_var), NA_real_)
  es$md_ci_lo <- es$md - qt(.975, df) * es$md_se
  es$md_ci_up <- es$md + qt(.975, df) * es$md_se
  es <- .ci_crit_set(es, "md", qt(.975, df))   # interface I-A6
  es <- .blank_ancova_md_no_df(es, n_exp, n_nexp, q_raw)

  es$info_used <- "ancova_means_sd"

  return(es)
}
#' Convert the ANCOVA means and standard errors of two groups
#'
#' @param ancova_mean_exp Adjusted mean of the exposed group
#' @param ancova_mean_nexp Adjusted mean of the non-exposed group
#' @param ancova_mean_se_exp Standard error of the adjusted mean of the exposed group
#' @param ancova_mean_se_nexp Standard error of the adjusted mean of the non-exposed group
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups (the multiple correlation when the model has several covariates). A correlation
#'   in the whole sample, or the square root of the R-squared of the model, biases the effect
#'   size and its standard error without changing the p-value, so no check can detect it
#' @param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing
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
#' @param reverse_ancova_means If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants. With one group size, it gives the size of
#'   the other group when at least two participants are left
#'
#' @details
#' The function converts the standard error of each adjusted mean into an SD (Cochrane
#' Handbook, section 6.5.2.2), then computes the effect sizes as [es_from_ancova_means_sd()]
#' \deqn{ancova\_mean\_sd\_exp = ancova\_mean\_se\_exp * \sqrt{n\_exp}}
#'
#' ## Balance on the covariate
#' The function has to assume that the groups were balanced on the covariate. When they were
#' not, the effect size and its standard error are both attenuated, though less than in the
#' functions built from a test statistic.
#'
#' Prefer [es_from_ancova_means_sd()] when the adjusted SDs are reported.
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
                                    smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_means,
                                    n_sample) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_nexp", "ancova_mean_se_exp",
                        "ancova_mean_se_nexp", "cov_outcome_r", "n_cov_ancova",
                        "n_sample"), environment(), "es_from_ancova_means_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # an omitted group size is missing, so that n_sample with the other one completes it (fC-02)
  if (missing(n_exp)) n_exp <- NA_real_
  if (missing(n_nexp)) n_nexp <- NA_real_
  if (missing(n_cov_ancova)) n_cov_ancova <- 0   # as convert_df() reads a blank (jE-03)
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  .recycle_present_args(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_nexp",
                        "ancova_mean_se_exp", "ancova_mean_se_nexp", "cov_outcome_r",
                        "n_cov_ancova", "smd_to_cor", "smd_var", "reverse_ancova_means",
                        "n_sample"),
                        environment(), "es_from_ancova_means_se")
  # n_sample with one group size gives the other (.fill_one_arm(), gF-01)
  if (!missing(n_sample)) {
    .one <- .fill_one_arm(n_exp, n_nexp, n_sample)
    n_exp <- .one$n_exp; n_nexp <- .one$n_nexp
  }
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means <- .read_flag_argument(reverse_ancova_means, "reverse_ancova_means", "es_from_ancova_means_se")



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
  # the difference of the adjusted means and its SE need no group size,
  # sqrt(se_exp^2 + se_nexp^2) (hE-03, .md_from_reported_se()); a negative covariate count
  # still gives no md (A-01)
  es <- .md_from_reported_se(
    es, ifelse(reverse_ancova_means, ancova_mean_nexp - ancova_mean_exp,
               ancova_mean_exp - ancova_mean_nexp),
    sqrt(.positive_or_na(ancova_mean_se_exp)^2 + .positive_or_na(ancova_mean_se_nexp)^2),
    use = (is.na(n_exp) | is.na(n_nexp)) & !(!is.na(n_cov_ancova) & n_cov_ancova < 0))

  es$info_used <- "ancova_means_se"

  return(es)
}
#' Convert the ANCOVA means and 95% CIs of two groups
#'
#' @param ancova_mean_exp Adjusted mean of the exposed group
#' @param ancova_mean_nexp Adjusted mean of the non-exposed group
#' @param ancova_mean_ci_lo_exp Lower bound of the 95% CI of the adjusted mean of the
#'   exposed group
#' @param ancova_mean_ci_up_exp Upper bound of the 95% CI of the adjusted mean of the
#'   exposed group
#' @param ancova_mean_ci_lo_nexp Lower bound of the 95% CI of the adjusted mean of the
#'   non-exposed group
#' @param ancova_mean_ci_up_nexp Upper bound of the 95% CI of the adjusted mean of the
#'   non-exposed group
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups (the multiple correlation when the model has several covariates). A correlation
#'   in the whole sample, or the square root of the R-squared of the model, biases the effect
#'   size and its standard error without changing the p-value, so no check can detect it
#' @param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing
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
#' @param reverse_ancova_means If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of each adjusted mean into a standard error, with the t
#' distribution on the error degrees of freedom of the ANCOVA (Borenstein, 2009, table 12.3).
#' It then computes the effect sizes as [es_from_ancova_means_se()]
#' \deqn{ancova\_mean\_se\_exp = \frac{ancova\_mean\_ci\_up\_exp - ancova\_mean\_ci\_lo\_exp}{2 * qt(0.975, df = n\_exp + n\_nexp - 2 - n\_cov\_ancova)}}
#'
#' ## Balance on the covariate
#' The function has to assume that the groups were balanced on the covariate. When they were
#' not, the effect size and its standard error are both attenuated, though less than in the
#' functions built from a test statistic.
#'
#' Prefer [es_from_ancova_means_sd()] when the adjusted SDs are reported.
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
                                    smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_means,
                                    ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_ci_lo_exp", "ancova_mean_ci_up_exp",
                        "ancova_mean_nexp", "ancova_mean_ci_lo_nexp", "ancova_mean_ci_up_nexp", "cov_outcome_r",
                        "n_cov_ancova"), environment(), "es_from_ancova_means_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0   # as convert_df() reads a blank (jE-03)
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  .recycle_present_args(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_ci_lo_exp",
                        "ancova_mean_ci_up_exp", "ancova_mean_nexp", "ancova_mean_ci_lo_nexp",
                        "ancova_mean_ci_up_nexp", "cov_outcome_r", "n_cov_ancova",
                        "smd_to_cor", "smd_var", "reverse_ancova_means",
                        "ci_level"),
                        environment(), "es_from_ancova_means_ci")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means <- .read_flag_argument(reverse_ancova_means, "reverse_ancova_means", "es_from_ancova_means_ci")

  q_raw <- n_cov_ancova   # handed down as received (see es_from_ancova_means_sd())
  n_cov_ancova <- .q_or_na(n_cov_ancova)   # see .q_or_na()
  df_model <- n_exp + n_nexp - 2 - n_cov_ancova

  # .ci_width(): a transposed interval is the same interval, as in es_from_means_ci()
  ancova_se_exp <- .ci_width(ancova_mean_ci_lo_exp, ancova_mean_ci_up_exp) / (2 * qt(p_ci, df_model))
  ancova_se_nexp <- .ci_width(ancova_mean_ci_lo_nexp, ancova_mean_ci_up_nexp) / (2 * qt(p_ci, df_model))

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
#' Convert the ANCOVA means and the adjusted pooled SD of two groups
#'
#' @param ancova_mean_exp Adjusted mean of the exposed group
#' @param ancova_mean_nexp Adjusted mean of the non-exposed group
#' @param ancova_mean_sd_pooled Adjusted (residual) SD pooled across the two groups
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups (the multiple correlation when the model has several covariates). A correlation
#'   in the whole sample, or the square root of the R-squared of the model, biases the effect
#'   size and its standard error without changing the p-value, so no check can detect it
#' @param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing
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
#' @param reverse_ancova_means If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function brings the adjusted pooled SD back to the unadjusted scale (Borenstein, 2009,
#' eq. 12.24), then computes the effect sizes as [es_from_ancova_means_sd_pooled_crude()]
#' \deqn{mean\_sd\_pooled =  \frac{ancova\_mean\_sd\_pooled}{\sqrt{1 - cov\_outcome\_r^2}}}
#'
#' The mean difference does not need the correlation. Its standard error is the adjusted
#' pooled SD times \eqn{\sqrt{1/n\_exp + 1/n\_nexp}}, so it is returned when `cov_outcome_r`
#' is missing, and only the standardized effect sizes need it.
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("ancova_mean_exp", "ancova_mean_nexp", "ancova_mean_sd_pooled", "cov_outcome_r",
                        "n_cov_ancova", "n_exp", "n_nexp"), environment(), "es_from_ancova_means_sd_pooled_adj")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0   # as convert_df() reads a blank (jE-03)
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  # An omitted correlation is unknown: the mean difference does not need it and is
  # returned, as the page says, where the omitted argument stopped the function (jE-03).
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("ancova_mean_exp", "ancova_mean_nexp", "ancova_mean_sd_pooled", "cov_outcome_r",
                        "n_cov_ancova", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                        "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_sd_pooled_adj")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means <- .read_flag_argument(reverse_ancova_means, "reverse_ancova_means",
                                              "es_from_ancova_means_sd_pooled_adj")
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
  es <- .ci_crit_set(es, "md", qt(.975, df_md))   # interface I-A6
  # no residual df, or a negative covariate count: md as d (audit 2026-11-02b A-01)
  es <- .blank_ancova_md_no_df(es, n_exp, n_nexp, n_cov_ancova)

  return(es)
}

#' Convert the ANCOVA means and the crude pooled SD of two groups
#'
#' @param ancova_mean_exp Adjusted mean of the exposed group
#' @param ancova_mean_nexp Adjusted mean of the non-exposed group
#' @param mean_sd_pooled Unadjusted SD pooled across the two groups
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups (the multiple correlation when the model has several covariates). Here it
#'   changes only the standard error (see Details)
#' @param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing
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
#' @param reverse_ancova_means If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes an adjusted mean difference (MD), Cohen's d (D) and Hedges' g (G)
#' from the adjusted means and an unadjusted pooled SD. The odds ratio (OR) and the
#' correlations (R, Z) are converted from the Cohen's d as in [es_from_cohen_d_adj()]
#' \deqn{d =  \frac{ancova\_mean\_exp - ancova\_mean\_nexp}{mean\_sd\_pooled}}
#' \deqn{md\_se =  \sqrt{\frac{n\_exp + n\_nexp}{n\_exp * n\_nexp} * (1 - cov\_outcome\_r^2) * mean\_sd\_pooled^2}}
#'
#' ## The role of `cov_outcome_r`
#' The SD is already unadjusted, so `cov_outcome_r` does not rescale it. It enters only the
#' variance, through the factor \eqn{(1 - R^2)} of eq. 12.26 of Borenstein (2009).
#'
#' A wrong `cov_outcome_r` therefore leaves the effect size unchanged but changes its
#' standard error, its p-value and its weight. No check can detect a wrong value, and a row
#' without `cov_outcome_r` gives no effect size.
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("ancova_mean_exp", "ancova_mean_nexp", "mean_sd_pooled", "cov_outcome_r", "n_cov_ancova",
                        "n_exp", "n_nexp"), environment(), "es_from_ancova_means_sd_pooled_crude")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0   # as convert_df() reads a blank (jE-03)
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  # An omitted correlation is unknown, as cov_outcome_r = NA: d and md do not need it and are
  # returned without their standard errors, where the omitted argument stopped the function on
  # R's error (maintainer, QH5 of the broad audit of 59f8bb0, hD-05)
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("ancova_mean_exp", "ancova_mean_nexp", "mean_sd_pooled", "cov_outcome_r",
                        "n_cov_ancova", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                        "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_sd_pooled_crude")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_means)) reverse_ancova_means <- rep(FALSE, length(ancova_mean_exp))
  reverse_ancova_means <- .read_flag_argument(reverse_ancova_means, "reverse_ancova_means",
                                              "es_from_ancova_means_sd_pooled_crude")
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
  es <- .ci_crit_set(es, "md", qt(.975, df_md))   # interface I-A6
  # no residual df, or a negative covariate count: md as d (audit 2026-11-02b A-01)
  es <- .blank_ancova_md_no_df(es, n_exp, n_nexp, n_cov_ancova)

  return(es)
}

#' Convert the ANCOVA means and the crude SDs of two groups
#'
#' @param ancova_mean_exp Adjusted mean of the exposed group
#' @param ancova_mean_nexp Adjusted mean of the non-exposed group
#' @param mean_sd_exp Unadjusted SD of the exposed group
#' @param mean_sd_nexp Unadjusted SD of the non-exposed group
#' @param cov_outcome_r Correlation between the outcome and the covariates within the
#'   groups (the multiple correlation when the model has several covariates). Here it
#'   changes only the standard error (see Details)
#' @param n_cov_ancova Number of covariates in the ANCOVA model, 0 when missing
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
#' @param reverse_ancova_means If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function pools the two unadjusted SDs, then computes the effect sizes as
#' [es_from_ancova_means_sd_pooled_crude()]
#' \deqn{mean\_sd\_pooled = \sqrt{\frac{(n\_exp - 1) * mean\_sd\_exp^2 + (n\_nexp - 1) * mean\_sd\_nexp^2}{n\_exp+n\_nexp-2}}}
#' \deqn{d =  \frac{ancova\_mean\_exp - ancova\_mean\_nexp}{mean\_sd\_pooled}}
#'
#' ## The SDs to enter
#' `mean_sd_exp` and `mean_sd_nexp` are the SDs of the outcome itself in each group. The
#' adjusted SDs of the model go in [es_from_ancova_means_sd()].
#'
#' ## The role of `cov_outcome_r`
#' The SDs are already unadjusted, so `cov_outcome_r` does not rescale them. It enters only the
#' variance, through the factor \eqn{(1 - R^2)} of eq. 12.26 of Borenstein (2009).
#'
#' A wrong `cov_outcome_r` therefore leaves the effect size unchanged but changes its
#' standard error, its p-value and its weight. In [convert_df()], a row without
#' `cov_outcome_r` gives no effect size.
#'
#' ## Place in the hierarchy
#' When a row gives another input that leads to the effect size, [convert_df()] uses that
#' input first.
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
#' @export es_from_ancova_means_sd_crude
#'
#' @md
#'
#' @examples
#' es_from_ancova_means_sd_crude(
#'   n_exp = 20, n_nexp = 20,
#'   ancova_mean_exp = 29, ancova_mean_nexp = 34,
#'   mean_sd_exp = 6.5, mean_sd_nexp = 7.5,
#'   cov_outcome_r = 0.2, n_cov_ancova = 3
#' )
es_from_ancova_means_sd_crude <- function(n_exp, n_nexp,
                                          ancova_mean_exp, ancova_mean_nexp,
                                          mean_sd_exp, mean_sd_nexp,
                                          cov_outcome_r, n_cov_ancova,
                                          smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_ancova_means) {
  if (.numeric_inputs(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_nexp", "mean_sd_exp", "mean_sd_nexp",
                        "cov_outcome_r", "n_cov_ancova"), environment(), "es_from_ancova_means_sd_crude")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  if (missing(reverse_ancova_means)) reverse_ancova_means <- FALSE
  reverse_ancova_means <- .read_flag_argument(reverse_ancova_means, "reverse_ancova_means",
                                              "es_from_ancova_means_sd_crude")
  .recycle_present_args(c("n_exp", "n_nexp", "ancova_mean_exp", "ancova_mean_nexp", "mean_sd_exp",
                        "mean_sd_nexp", "cov_outcome_r", "n_cov_ancova", "smd_to_cor", "smd_var",
                        "reverse_ancova_means"),
                        environment(), "es_from_ancova_means_sd_crude")

  es <- es_from_ancova_means_sd_pooled_crude(
    ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
    mean_sd_pooled = .crude_sd_pooled(n_exp, n_nexp, mean_sd_exp, mean_sd_nexp),
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_means = reverse_ancova_means
  )
  es$info_used <- "ancova_means_sd_crude"
  es
}
