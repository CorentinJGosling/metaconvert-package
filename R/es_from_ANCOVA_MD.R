#' Convert an ANCOVA mean difference and its adjusted SD
#'
#' @param ancova_md Adjusted mean difference between the two groups
#' @param ancova_md_sd Adjusted (residual) SD pooled within the groups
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
#' @param reverse_ancova_md If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes an adjusted Cohen's d (D) and Hedges' g (G) from the adjusted mean
#' difference (MD). The odds ratio (OR) and the correlations (R, Z) are converted from the
#' Cohen's d as in [es_from_cohen_d_adj()].
#'
#' ## Mean difference
#' The interval of the mean difference uses the t distribution with
#' \eqn{n\_exp + n\_nexp - 2 - n\_cov\_ancova} degrees of freedom
#' \deqn{md\_se = ancova\_md\_sd * \sqrt{\frac{1}{n\_exp} + \frac{1}{n\_nexp}}}
#'
#' ## Cohen's d
#' The unadjusted pooled SD is recovered with eq. 12.24 of Borenstein (2009), and the
#' Cohen's d is standardized by it (Borenstein, 2009, table 12.3)
#' \deqn{md\_sd = \frac{ancova\_md\_sd}{\sqrt{1 - cov\_outcome\_r^2}}}
#' \deqn{d = \frac{ancova\_md}{md\_sd}}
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
#'  \code{required input data} \tab See 'Adjusted: Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("ancova_md", "ancova_md_sd", "cov_outcome_r", "n_cov_ancova", "n_exp",
                        "n_nexp"), environment(), "es_from_ancova_md_sd")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # an omitted covariate count is 0, as a blank cell in convert_df(): 13 of the 16 ANCOVA
  # routes stopped on R's own error, 3 read it as 0 (audit 2026-11-15, jE-03)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  # An omitted correlation is unknown: the mean difference and its standard error do not need
  # it and are returned, as with cov_outcome_r = NA (Q-C6-2).
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("ancova_md", "ancova_md_sd", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                        "smd_to_cor", "smd_var", "reverse_ancova_md"),
                        environment(), "es_from_ancova_md_sd")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_md)) reverse_ancova_md <- rep(FALSE, length(ancova_md))
  reverse_ancova_md <- .read_flag_argument(reverse_ancova_md, "reverse_ancova_md", "es_from_ancova_md_sd")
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
  es <- .ci_crit_set(es, "md", qt(.975, df_md))   # interface I-A6
  # no residual df, or a negative covariate count: md as d (audit 2026-11-02b A-01)
  es <- .blank_ancova_md_no_df(es, n_exp, n_nexp, q_raw)

  return(es)
}


#' Convert an ANCOVA mean difference and its standard error
#'
#' @param ancova_md Adjusted mean difference between the two groups
#' @param ancova_md_se Standard error of the adjusted mean difference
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
#' @param reverse_ancova_md If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants. With one group size, it gives the size of
#'   the other group when at least two participants are left
#'
#' @details
#' The function converts the standard error of the adjusted mean difference into an SD, then
#' computes the effect sizes as [es_from_ancova_md_sd()]
#' \deqn{ancova\_md\_sd =\frac{ancova\_md\_se}{\sqrt{1 / n\_exp + 1 / n\_nexp}}}
#'
#' ## Balance on the covariate
#' The function has to assume that the groups were balanced on the covariate. When they were
#' not, the effect size and its standard error are both attenuated.
#'
#' Prefer [es_from_ancova_md_sd()] when the residual SD is reported.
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
#'  \code{required input data} \tab See 'Adjusted: Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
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
                                 reverse_ancova_md, n_sample) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("ancova_md", "ancova_md_se", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                        "n_sample"), environment(), "es_from_ancova_md_se")) {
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
  # An omitted correlation is unknown: the mean difference and its standard error do not need
  # it and are returned, as with cov_outcome_r = NA (Q-C6-2).
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  # every per-row argument recycled first, reverse flag included (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("ancova_md", "ancova_md_se", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                        "smd_to_cor", "smd_var", "reverse_ancova_md", "n_sample"),
                        environment(), "es_from_ancova_md_se")
  # n_sample with one group size gives the other (.fill_one_arm(), gF-01)
  if (!missing(n_sample)) {
    .one <- .fill_one_arm(n_exp, n_nexp, n_sample)
    n_exp <- .one$n_exp; n_nexp <- .one$n_nexp
  }
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_md)) reverse_ancova_md <- rep(FALSE, length(ancova_md))
  reverse_ancova_md <- .read_flag_argument(reverse_ancova_md, "reverse_ancova_md", "es_from_ancova_md_se")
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
  # the adjusted md and the SE the study reports need no group size (hE-03,
  # .md_from_reported_se()); a negative covariate count still gives no md (A-01)
  es <- .md_from_reported_se(es, ifelse(reverse_ancova_md, -ancova_md, ancova_md),
                             ancova_md_se,
                             use = (is.na(n_exp) | is.na(n_nexp)) &
                               !(!is.na(n_cov_ancova) & n_cov_ancova < 0))

  es$info_used <- "ancova_md_se"

  return(es)
}


#' Convert an ANCOVA mean difference and its 95% CI
#'
#' @param ancova_md Adjusted mean difference between the two groups
#' @param ancova_md_ci_lo Lower bound of the 95% CI of the adjusted mean difference
#' @param ancova_md_ci_up Upper bound of the 95% CI of the adjusted mean difference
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
#' @param reverse_ancova_md If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of the adjusted mean difference into a standard error,
#' with the t distribution on the error degrees of freedom of the ANCOVA (Borenstein, 2009,
#' table 12.3). It then computes the effect sizes as [es_from_ancova_md_se()]
#' \deqn{md\_se = \frac{ancova\_md\_ci\_up - ancova\_md\_ci\_lo}{(2 * qt(0.975, n\_exp + n\_nexp - 2 - n\_cov\_ancova))}}
#'
#' ## Balance on the covariate
#' The function has to assume that the groups were balanced on the covariate. When they were
#' not, the effect size and its standard error are both attenuated.
#'
#' Prefer [es_from_ancova_md_sd()] when the residual SD is reported.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_ancova_md_ci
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
                                 reverse_ancova_md,
                                 ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("ancova_md", "ancova_md_ci_lo", "ancova_md_ci_up", "cov_outcome_r", "n_cov_ancova", "n_exp",
                        "n_nexp"), environment(), "es_from_ancova_md_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0   # as convert_df() reads a blank (jE-03)
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  # An omitted correlation is unknown: the mean difference and its standard error do not need
  # it and are returned, as with cov_outcome_r = NA (Q-C6-2).
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  # every per-row argument recycled first, reverse flag included (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("ancova_md", "ancova_md_ci_lo", "ancova_md_ci_up", "cov_outcome_r",
                        "n_cov_ancova", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                        "reverse_ancova_md",
                        "ci_level"),
                        environment(), "es_from_ancova_md_ci")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_md)) reverse_ancova_md <- rep(FALSE, length(ancova_md))
  reverse_ancova_md <- .read_flag_argument(reverse_ancova_md, "reverse_ancova_md", "es_from_ancova_md_ci")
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
  ancova_md_se <- .ci_width(ancova_md_ci_lo, ancova_md_ci_up) / (2 * qt(p_ci, n_exp + n_nexp - 2 - q_use))

  es <- es_from_ancova_md_se(ancova_md = ancova_md,
                             ancova_md_se = ancova_md_se,
                             cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
                             n_exp = n_exp, n_nexp = n_nexp,
                             smd_to_cor = smd_to_cor, smd_var = smd_var,
                             reverse_ancova_md = reverse_ancova_md)

  es$info_used <- "ancova_md_ci"

  return(es)
}

#' Convert an ANCOVA mean difference and its p-value
#'
#' @param ancova_md Adjusted mean difference between the two groups
#' @param ancova_md_pval Two-sided p-value of the adjusted mean difference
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
#' @param reverse_ancova_md If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the p-value into a t statistic on the error degrees of freedom of
#' the ANCOVA (Borenstein, 2009, table 12.3), and the t statistic into a standard error. It
#' then computes the effect sizes as [es_from_ancova_md_se()]
#' \deqn{t = qt(p = \frac{ancova\_md\_pval}{2}, df = n\_exp + n\_nexp - 2 - n\_cov\_ancova)}
#' \deqn{ancova\_md\_se = | \frac{ancova\_md}{t} |}
#'
#' ## Balance on the covariate
#' The function has to assume that the groups were balanced on the covariate. When they were
#' not, the effect size and its standard error are both attenuated.
#'
#' Prefer [es_from_ancova_md_sd()] when the residual SD is reported.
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
#'  \code{required input data} \tab See 'Adjusted: Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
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
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("ancova_md", "ancova_md_pval", "cov_outcome_r", "n_cov_ancova", "n_exp",
                        "n_nexp"), environment(), "es_from_ancova_md_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0   # as convert_df() reads a blank (jE-03)
  n_cov_ancova[is.na(n_cov_ancova)] <- 0   # NA in a direct call reads as 0 too (Q-C6-1)
  # An omitted correlation is unknown: the mean difference and its standard error do not need
  # it and are returned, as with cov_outcome_r = NA (Q-C6-2).
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  # every per-row argument recycled before qt() can recycle the p-value silently
  # (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("ancova_md", "ancova_md_pval", "cov_outcome_r", "n_cov_ancova",
                        "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_ancova_md"),
                        environment(), "es_from_ancova_md_pval")
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_md)) reverse_ancova_md <- rep(FALSE, length(ancova_md))
  reverse_ancova_md <- .read_flag_argument(reverse_ancova_md, "reverse_ancova_md", "es_from_ancova_md_pval")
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

# An adjusted difference, or two adjusted means, with the unadjusted SDs of the outcome (2026-12-29).
# Added after every other route, so that no row that had an estimate changes: convert_df() puts them
# behind all the routes that give the measure (list L37), and "minimum" / "maximum" select one only
# where no other route gives it (.generate_df()).

#' The routes of this kind, as their rows' info_used
#' @noRd
.ancova_crude_sd_routes <- function() c("ancova_md_sd_pooled", "ancova_means_sd_crude", "ancova_md_sd_crude")

#' Convert an ANCOVA mean difference and the crude pooled SD
#'
#' @param ancova_md Adjusted mean difference between the two groups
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
#' @param reverse_ancova_md If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes an adjusted mean difference (MD), Cohen's d (D) and Hedges' g (G)
#' from the adjusted mean difference and an unadjusted pooled SD. The odds ratio (OR) and the
#' correlations (R, Z) are converted from the Cohen's d as in [es_from_cohen_d_adj()]
#' \deqn{d =  \frac{ancova\_md}{mean\_sd\_pooled}}
#' \deqn{md\_se =  \sqrt{\frac{n\_exp + n\_nexp}{n\_exp * n\_nexp} * (1 - cov\_outcome\_r^2) * mean\_sd\_pooled^2}}
#'
#' The interval of the mean difference uses the t distribution with
#' \eqn{n\_exp + n\_nexp - 2 - n\_cov\_ancova} degrees of freedom.
#'
#' ## The SD to enter
#' `mean_sd_pooled` is the SD of the outcome itself, pooled within the groups. The SD of the
#' residuals of the model goes in [es_from_ancova_md_sd()].
#'
#' ## The role of `cov_outcome_r`
#' The SD is already unadjusted, so `cov_outcome_r` does not rescale it. It enters only the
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
#'  \code{required input data} \tab See 'Adjusted: Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_ancova_md_sd_pooled_crude
#'
#' @md
#'
#' @examples
#' es_from_ancova_md_sd_pooled_crude(
#'   ancova_md = 3, mean_sd_pooled = 10,
#'   cov_outcome_r = 0.6, n_cov_ancova = 1,
#'   n_exp = 20, n_nexp = 20
#' )
es_from_ancova_md_sd_pooled_crude <- function(ancova_md, mean_sd_pooled,
                                              cov_outcome_r, n_cov_ancova,
                                              n_exp, n_nexp,
                                              smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                              reverse_ancova_md) {
  # (the readings of the arguments are those of es_from_ancova_md_sd())
  if (.numeric_inputs(c("ancova_md", "mean_sd_pooled", "cov_outcome_r", "n_cov_ancova", "n_exp",
                        "n_nexp"), environment(), "es_from_ancova_md_sd_pooled_crude")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0
  n_cov_ancova[is.na(n_cov_ancova)] <- 0
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  .recycle_present_args(c("ancova_md", "mean_sd_pooled", "cov_outcome_r", "n_cov_ancova", "n_exp", "n_nexp",
                        "smd_to_cor", "smd_var", "reverse_ancova_md"),
                        environment(), "es_from_ancova_md_sd_pooled_crude")
  cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  if (missing(reverse_ancova_md)) reverse_ancova_md <- rep(FALSE, length(ancova_md))
  reverse_ancova_md <- .read_flag_argument(reverse_ancova_md, "reverse_ancova_md",
                                           "es_from_ancova_md_sd_pooled_crude")
  if (length(reverse_ancova_md) == 1) reverse_ancova_md = c(rep(reverse_ancova_md, length(ancova_md)))
  if (length(reverse_ancova_md) != length(ancova_md)) stop("The length of the 'reverse_ancova_md' argument is incorrectly specified.")

  mean_sd_pooled <- .positive_or_na(mean_sd_pooled)

  es <- .es_from_d(
    d = ancova_md / mean_sd_pooled, cov_outcome_r = cov_outcome_r,
    adjusted = TRUE,
    n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_ancova_md
  )

  es$info_used <- "ancova_md_sd_pooled"

  es$md <- ifelse(reverse_ancova_md, -ancova_md, ancova_md)
  es$md_se <- sqrt((n_exp + n_nexp) / (n_exp * n_nexp) * (1 - cov_outcome_r^2) * mean_sd_pooled^2)
  df_md <- n_exp + n_nexp - 2 - .q_or_na(n_cov_ancova)
  df_md <- ifelse(!is.na(df_md) & df_md > 0, df_md, NA_real_)
  es$md_ci_lo <- es$md - qt(.975, df_md) * es$md_se
  es$md_ci_up <- es$md + qt(.975, df_md) * es$md_se
  es <- .ci_crit_set(es, "md", qt(.975, df_md))   # interface I-A6
  # no residual df, or a negative covariate count: md as d (audit 2026-11-02b A-01)
  .blank_ancova_md_no_df(es, n_exp, n_nexp, n_cov_ancova)
}

#' Convert an ANCOVA mean difference and the crude SDs of two groups
#'
#' @param ancova_md Adjusted mean difference between the two groups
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
#' @param reverse_ancova_md If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function pools the two unadjusted SDs, then computes the effect sizes as
#' [es_from_ancova_md_sd_pooled_crude()]
#' \deqn{mean\_sd\_pooled = \sqrt{\frac{(n\_exp - 1) * mean\_sd\_exp^2 + (n\_nexp - 1) * mean\_sd\_nexp^2}{n\_exp+n\_nexp-2}}}
#' \deqn{d =  \frac{ancova\_md}{mean\_sd\_pooled}}
#'
#' ## The SDs to enter
#' `mean_sd_exp` and `mean_sd_nexp` are the SDs of the outcome itself in each group. The SD of
#' the residuals of the model goes in [es_from_ancova_md_sd()].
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
#'  \code{required input data} \tab See 'Adjusted: Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_ancova_md_sd_crude
#'
#' @md
#'
#' @examples
#' es_from_ancova_md_sd_crude(
#'   ancova_md = 3, mean_sd_exp = 9, mean_sd_nexp = 11,
#'   cov_outcome_r = 0.6, n_cov_ancova = 1,
#'   n_exp = 20, n_nexp = 20
#' )
es_from_ancova_md_sd_crude <- function(ancova_md, mean_sd_exp, mean_sd_nexp,
                                       cov_outcome_r, n_cov_ancova,
                                       n_exp, n_nexp,
                                       smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                       reverse_ancova_md) {
  if (.numeric_inputs(c("ancova_md", "mean_sd_exp", "mean_sd_nexp", "cov_outcome_r", "n_cov_ancova", "n_exp",
                        "n_nexp"), environment(), "es_from_ancova_md_sd_crude")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (missing(n_cov_ancova)) n_cov_ancova <- 0
  if (missing(cov_outcome_r)) cov_outcome_r <- NA_real_
  if (missing(reverse_ancova_md)) reverse_ancova_md <- FALSE
  reverse_ancova_md <- .read_flag_argument(reverse_ancova_md, "reverse_ancova_md", "es_from_ancova_md_sd_crude")
  .recycle_present_args(c("ancova_md", "mean_sd_exp", "mean_sd_nexp", "cov_outcome_r", "n_cov_ancova",
                        "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_ancova_md"),
                        environment(), "es_from_ancova_md_sd_crude")

  es <- es_from_ancova_md_sd_pooled_crude(
    ancova_md = ancova_md, mean_sd_pooled = .crude_sd_pooled(n_exp, n_nexp, mean_sd_exp, mean_sd_nexp),
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_ancova_md = reverse_ancova_md
  )
  es$info_used <- "ancova_md_sd_crude"
  es
}

#' The SD pooled within two groups, from the SD of each (as in es_from_means_sd())
#'
#' A negative SD is missing, a group of one participant has no SD and no weight, and two SDs of 0
#' give no pooled SD.
#' @noRd
.crude_sd_pooled <- function(n_exp, n_nexp, sd_exp, sd_nexp) {
  ss <- function(n, s) ifelse(!is.na(n) & n == 1, 0, (n - 1) * .nonneg_or_na(s)^2)
  .positive_or_na(suppressWarnings(sqrt((ss(n_exp, sd_exp) + ss(n_nexp, sd_nexp)) / (n_exp + n_nexp - 2))))
}
