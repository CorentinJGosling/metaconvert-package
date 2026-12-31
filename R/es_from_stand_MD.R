#' Convert a mean difference and the pooled SD of two groups
#'
#' @param md Mean difference between the two groups
#' @param md_sd Pooled SD of the outcome in the two groups. It standardizes the mean
#'   difference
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
#' @param reverse_md If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function divides the mean difference by the pooled SD to give a Cohen's d (D) and a
#' Hedges' g (G). The odds ratio (OR) and the correlations (R, Z) are converted from the
#' Cohen's d as in [es_from_cohen_d()]
#' \deqn{d = \frac{md}{md\_sd}}
#'
#' The formula is exact only when `md_sd` was estimated with equal variances in the two
#' groups.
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
#'  \code{converted effect size measure} \tab OR + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_md_sd
#'
#' @md
#'
#' @examples
#' es_from_md_sd(md = 4, md_sd = 2, n_exp = 20, n_nexp = 22)
es_from_md_sd <- function(md, md_sd, n_exp, n_nexp, smd_to_cor = "viechtbauer",
                          smd_var = "borenstein", reverse_md) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("md", "md_sd", "n_exp", "n_nexp"), environment(), "es_from_md_sd")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("md", "md_sd", "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_md"),
                        environment(), "es_from_md_sd")
  if (missing(reverse_md)) reverse_md <- rep(FALSE, length(md))
  reverse_md <- .read_flag_argument(reverse_md, "reverse_md", "es_from_md_sd")
  if (length(reverse_md) == 1) reverse_md = c(rep(reverse_md, length(md)))
  if (length(reverse_md) != length(md)) stop("The length of the 'reverse_md' argument is incorrectly specified.")

  # A standard deviation cannot be negative or zero; dividing by one sign-flips (or
  # blows up) d while md keeps its own sign. Blank the row rather than return a
  # confidently wrong effect size. See R/internal_guards.R.
  md_sd <- .positive_or_na(md_sd)

  d <- md / md_sd

  # P4: the default d_se is left to .es_from_d, which computes the large-sample
  # variance under the requested smd_var convention (the "borenstein" branch is
  # the exact formula previously hard-coded here, so defaults are unchanged).
  es <- .es_from_d(
    d = d, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_md
  )

  es$info_used <- "md_sd"

  es$md <- ifelse(reverse_md, -md, md)
  es$md_se <- ifelse(!is.na(es$md), md_sd * sqrt(1 / n_exp + 1 / n_nexp), NA)
  md_crit <- qt(.975, n_exp + n_nexp - 2)
  es$md_ci_lo <- ifelse(!is.na(es$md), es$md - md_crit * es$md_se, NA)
  es$md_ci_up <- ifelse(!is.na(es$md), es$md + md_crit * es$md_se, NA)
  es <- .ci_crit_set(es, "md", md_crit)   # interface I-A6

  return(es)
}

#' Convert a mean difference and its standard error
#'
#' @param md Mean difference between the two groups
#' @param md_se Standard error of the mean difference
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
#' @param reverse_md If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants. With one group size, it gives the size of
#'   the other group when at least two participants are left
#'
#' @details
#' The function converts the standard error of the mean difference into an SD (Cochrane
#' Handbook, section 6.5.2.3), then computes the effect sizes as [es_from_md_sd()]
#' \deqn{md\_sd = \frac{md\_se}{\sqrt{1/n\_exp + 1/n\_nexp}}}
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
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
#'  \code{converted effect size measure} \tab OR + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_md_se
#'
#' @md
#'
#' @examples
#' es_from_md_se(md = 4, md_se = 2, n_exp = 20, n_nexp = 22)
es_from_md_se <- function(md, md_se, n_exp, n_nexp, smd_to_cor = "viechtbauer",
                          smd_var = "borenstein", reverse_md, n_sample) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("md", "md_se", "n_exp", "n_nexp", "n_sample"), environment(), "es_from_md_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # an omitted group size is missing, so that n_sample with the other one completes it (fC-02)
  if (missing(n_exp)) n_exp <- NA_real_
  if (missing(n_nexp)) n_nexp <- NA_real_
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("md", "md_se", "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_md",
                          "n_sample"),
                        environment(), "es_from_md_se")
  if (missing(reverse_md)) reverse_md <- rep(FALSE, length(md))
  reverse_md <- .read_flag_argument(reverse_md, "reverse_md", "es_from_md_se")
  # n_sample with one group size gives the other (.fill_one_arm()): the row is the study
  # written with its two sizes, whose md interval is on t, not the one of a row without
  # sizes (second round of the broad audit of 59f8bb0, gF-01). n_sample alone is not split.
  if (!missing(n_sample)) {
    .one <- .fill_one_arm(n_exp, n_nexp, n_sample)
    n_exp <- .one$n_exp; n_nexp <- .one$n_nexp
  }

  md_se <- .positive_or_na(md_se)
  md_sd <- md_se / sqrt(1 / n_exp + 1 / n_nexp)

  es <- es_from_md_sd(
    md = md, md_sd = md_sd,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_md = reverse_md
  )
  # the md and the SE the study reports need no group size (hE-03, .md_from_reported_se())
  es <- .md_from_reported_se(es, ifelse(reverse_md, -md, md), md_se,
                             use = is.na(n_exp) | is.na(n_nexp))

  es$info_used <- "md_se"

  return(es)
}

#' Convert a mean difference and its 95% CI
#'
#' @param md Mean difference between the two groups
#' @param md_ci_lo Lower bound of the 95% CI of the mean difference
#' @param md_ci_up Upper bound of the 95% CI of the mean difference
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
#' @param max_asymmetry Not used by this function. The asymmetry of the intervals is
#'   checked by \code{\link{convert_df}} (see its \code{max_asymmetry} argument)
#' @param reverse_md If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of the mean difference into a standard error (Cochrane
#' Handbook, section 6.5.2.3), then computes the effect sizes as [es_from_md_se()]
#' \deqn{md\_se = \frac{md\_ci\_up - md\_ci\_lo}{2 * qt(0.975, df = n\_exp + n\_nexp - 2)}}
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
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
#'  \code{converted effect size measure} \tab OR + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_md_ci
#'
#' @md
#'
#' @examples
#' es_from_md_ci(md = 4, md_ci_lo = 2, md_ci_up = 6, n_exp = 20, n_nexp = 22)
es_from_md_ci <- function(md, md_ci_lo, md_ci_up, n_exp, n_nexp,
                          smd_to_cor = "viechtbauer", smd_var = "borenstein",
                          max_asymmetry = 10, reverse_md,
                          ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("md", "md_ci_lo", "md_ci_up", "n_exp", "n_nexp"), environment(), "es_from_md_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("md", "md_ci_lo", "md_ci_up", "n_exp", "n_nexp", "smd_to_cor",
                          "smd_var", "reverse_md",
                          "ci_level"),
                        environment(), "es_from_md_ci")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  if (missing(reverse_md)) reverse_md <- rep(FALSE, length(md))
  reverse_md <- .read_flag_argument(reverse_md, "reverse_md", "es_from_md_ci")



  # A transposed CI describes the same interval, so its width is the same; taken as
  # ci_up - ci_lo it would be negative and sign-flip d while md keeps its own sign.
  # See R/internal_guards.R.
  md_se <- .ci_width(md_ci_lo, md_ci_up) / (2 * qt(p_ci, n_exp + n_nexp - 2))

  es <- es_from_md_se(
    md = md, md_se = md_se,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_md = reverse_md
  )

  es$info_used <- "md_ci"

  return(es)
}

#' Convert a mean difference and its p-value
#'
#' @param md Mean difference between the two groups
#' @param md_pval Two-sided p-value of the mean difference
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
#' @param reverse_md If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the two-sided p-value into a t statistic, and the t statistic into
#' a standard error (Cochrane Handbook, section 6.5.2.3). It then computes the effect sizes
#' as [es_from_md_se()]
#' \deqn{t = qt(\frac{md\_pval}{2}, df = n\_exp + n\_nexp - 2, lower.tail = FALSE)}
#' \deqn{md\_se = |\frac{md}{t}|}
#'
#' @references
#' Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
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
#'  \code{converted effect size measure} \tab OR + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Mean difference and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_md_pval
#'
#' @md
#'
#' @examples
#' es_from_md_pval(md = 4, md_pval = 0.024, n_exp = 20, n_nexp = 22)
es_from_md_pval <- function(md, md_pval, n_exp, n_nexp, smd_to_cor = "viechtbauer",
                            smd_var = "borenstein", reverse_md) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("md", "md_pval", "n_exp", "n_nexp"), environment(), "es_from_md_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before qt() can recycle the p-value silently
  # (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("md", "md_pval", "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_md"),
                        environment(), "es_from_md_pval")
  if (missing(reverse_md)) reverse_md <- rep(FALSE, length(md))
  reverse_md <- .read_flag_argument(reverse_md, "reverse_md", "es_from_md_pval")

  md_pval <- .pval_or_na(md_pval)  # p <= 0 or p >= 1: no finite se, see .pval_or_na()
  t <- qt(p = md_pval / 2, df = n_exp + n_nexp - 2, lower.tail = FALSE)

  md_se <- abs(md / t)

  es <- es_from_md_se(
    md = md, md_se = md_se,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_md = reverse_md
  )

  es$info_used <- "md_pval"

  return(es)
}

