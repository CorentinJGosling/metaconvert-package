#' Convert a Student's t statistic
#'
#' @param student_t Student's t statistic of the comparison, with equal variances (see
#'   Details)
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
#' @param reverse_student_t If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the Student's t statistic into a Cohen's d (D) and a Hedges' g (G)
#' (Borenstein, 2009, table 12.1). The odds ratio (OR) and the correlations (R, Z) are
#' converted from the Cohen's d as in [es_from_cohen_d()]
#' \deqn{cohen\_d = student\_t * \sqrt{\frac{(n\_exp+n\_nexp)}{n\_exp*n\_nexp}}}
#'
#' ## Student's t, not Welch's t
#' The formula inverts the t test with pooled variance, so `student_t` must be the t with
#' equal variances, not the Welch t that `t.test()` gives by default. A Welch t uses
#' \eqn{\sqrt{s_1^2/n_1 + s_2^2/n_2}} in place of \eqn{s_{pooled}\sqrt{1/n_1 + 1/n_2}}.
#'
#' When both the group sizes and the variances differ, a Welch t gives a biased d, upwards or
#' downwards depending on the group with the larger variance. The bias vanishes with equal
#' groups or equal variances.
#'
#' A Welch t cannot be converted from the t and the group sizes alone, because the pooled SD
#' needs the SDs of the two groups. Use [es_from_means_sd()] with them.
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
#'  \code{required input data} \tab See 'ANOVA, t-test, or point-bis correlation'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_student_t
#'
#' @md
#'
#' @examples
#' es_from_student_t(student_t = 2.1, n_exp = 20, n_nexp = 22)
es_from_student_t <- function(student_t, n_exp, n_nexp,
                              smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_student_t) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("student_t", "n_exp", "n_nexp"), environment(), "es_from_student_t")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("student_t", "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_student_t"),
                        environment(), "es_from_student_t")
  if (missing(reverse_student_t)) reverse_student_t <- rep(FALSE, length(student_t))
  reverse_student_t <- .read_flag_argument(reverse_student_t, "reverse_student_t", "es_from_student_t")


  d <- student_t * sqrt(1 / n_exp + 1 / n_nexp)

  es <- .es_from_d(
    d = d, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_student_t
  )

  es$info_used <- "student_t"
  return(es)
}

#' Convert the p-value of a Student's t test
#'
#' @param student_t_pval Two-sided p-value of a Student's t test. A one-sided p-value must
#'   first be multiplied by 2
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
#' @param reverse_student_t_pval If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the two-sided p-value into a t statistic on
#' \eqn{n\_exp + n\_nexp - 2} degrees of freedom (Borenstein, 2009, table 12.1), then
#' computes the effect sizes as [es_from_student_t()]
#' \deqn{student\_t = qt(\frac{student\_t\_pval}{2}, df = n\_exp + n\_nexp - 2, lower.tail = FALSE)}
#'
#' A two-sided p-value has no direction, so the t and the effect sizes are positive. Set
#' `reverse_student_t_pval` to `TRUE` when the non-exposed group has the higher mean.
#'
#' The t must come from a Student's t test with equal variances, as in [es_from_student_t()].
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
#'  \code{required input data} \tab See 'ANOVA, t-test, or point-bis correlation'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_student_t_pval
#'
#' @md
#'
#' @examples
#' es_from_student_t_pval(student_t_pval = 0.24, n_exp = 20, n_nexp = 22)
es_from_student_t_pval <- function(student_t_pval, n_exp, n_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_student_t_pval) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("student_t_pval", "n_exp", "n_nexp"), environment(), "es_from_student_t_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before qt() can recycle the p-value silently
  # (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("student_t_pval", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                          "reverse_student_t_pval"),
                        environment(), "es_from_student_t_pval")
  if (missing(reverse_student_t_pval)) reverse_student_t_pval <- rep(FALSE, length(student_t_pval))
  reverse_student_t_pval <- .read_flag_argument(reverse_student_t_pval, "reverse_student_t_pval",
                                                "es_from_student_t_pval")

  # p <= 0 inverts to t = Inf (d = Inf, se = Inf); p = 1 is the ordinary t = 0 and is kept.
  student_t_pval <- .pval_or_na(student_t_pval, se_from_ratio = FALSE)
  t <- qt(p = student_t_pval / 2, df = n_exp + n_nexp - 2, lower.tail = FALSE)

  es <- es_from_student_t(
    student_t = t, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_student_t = reverse_student_t_pval
  )

  es$info_used <- "student_t_pval"

  return(es)
}

#' Convert the F statistic of a one-way ANOVA
#'
#' @param anova_f F statistic of a one-way ANOVA of two groups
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
#' @param reverse_anova_f If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the F statistic into a t statistic (Borenstein, 2009, table 12.1),
#' then computes the effect sizes as [es_from_student_t()]
#' \deqn{student\_t = \sqrt{anova\_f}}
#'
#' The identity \eqn{\sqrt{F} = |t|}{sqrt(F) = |t|} holds only for an F test with one
#' numerator degree of freedom (a one-way ANOVA of exactly two groups). An omnibus F of a
#' factor with three or
#' more levels gives a meaningless effect size, and the function cannot detect it.
#'
#' The square root drops the sign of the effect, so the effect sizes are positive. Set
#' `reverse_anova_f` to `TRUE` when the non-exposed group has the higher mean.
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
#'  \code{required input data} \tab See 'ANOVA, t-test, or point-bis correlation'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_anova_f
#'
#' @md
#'
#' @examples
#' es_from_anova_f(anova_f = 2.01, n_exp = 20, n_nexp = 22)
es_from_anova_f <- function(anova_f, n_exp, n_nexp, smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_anova_f) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("anova_f", "n_exp", "n_nexp"), environment(), "es_from_anova_f")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("anova_f", "n_exp", "n_nexp", "smd_to_cor", "smd_var", "reverse_anova_f"),
                        environment(), "es_from_anova_f")
  anova_f <- .nonneg_or_na(anova_f)   # an F cannot be negative
  if (missing(reverse_anova_f)) reverse_anova_f <- rep(FALSE, length(anova_f))
  reverse_anova_f <- .read_flag_argument(reverse_anova_f, "reverse_anova_f", "es_from_anova_f")

  t <- sqrt(anova_f)

  es <- es_from_student_t(
    student_t = t, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_student_t = reverse_anova_f
  )

  es$info_used <- "anova_f"

  return(es)
}

#' Convert the p-value of a one-way ANOVA
#'
#' @param anova_f_pval P-value of a one-way ANOVA of two groups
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
#' @param reverse_anova_f_pval If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the p-value into a t statistic on \eqn{n\_exp + n\_nexp - 2}
#' degrees of freedom (Borenstein, 2009, table 12.1), then computes the effect sizes as
#' [es_from_student_t()]
#' \deqn{student\_t = qt(\frac{anova\_f\_pval}{2}, df = n\_exp + n\_nexp - 2, lower.tail = FALSE)}
#'
#' As in [es_from_anova_f()], the conversion holds only for an F test with one numerator
#' degree of freedom. The p-value of an omnibus F of a factor with three or more levels is
#' treated here as that of a two-group comparison, and the result is wrong.
#'
#' The p-value has no direction, so the effect sizes are positive. Set
#' `reverse_anova_f_pval` to `TRUE` when the non-exposed group has the higher mean.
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
#'  \code{required input data} \tab See 'ANOVA, t-test, or point-bis correlation'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_anova_pval
#'
#' @md
#'
#' @examples
#' es_from_anova_pval(anova_f_pval = 0.0012, n_exp = 20, n_nexp = 22)
es_from_anova_pval <- function(anova_f_pval, n_exp, n_nexp, smd_to_cor = "viechtbauer",
                               smd_var = "borenstein", reverse_anova_f_pval) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("anova_f_pval", "n_exp", "n_nexp"), environment(), "es_from_anova_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before the p-value is inverted (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("anova_f_pval", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                          "reverse_anova_f_pval"),
                        environment(), "es_from_anova_pval")
  if (missing(reverse_anova_f_pval)) reverse_anova_f_pval <- rep(FALSE, length(anova_f_pval))
  reverse_anova_f_pval <- .read_flag_argument(reverse_anova_f_pval, "reverse_anova_f_pval", "es_from_anova_pval")


  es <- es_from_student_t_pval(
    student_t_pval = anova_f_pval, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_student_t_pval = reverse_anova_f_pval
  )

  es$info_used <- "anova_f_pval"

  return(es)
}
