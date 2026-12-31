################# t AND F COMPARING THE CHANGES OF TWO GROUPS ##############
# A Student's t that compares the mean changes of two independent groups, the F of the
# group by time interaction of a mixed ANOVA with two groups and two time points (its
# square, Huck & McLean 1975), and their two-sided p-values. Four routes.
#
# No arithmetic of their own: the statistic is brought to a t, written as the d of the
# change scores it implies,
#   d_z = t sqrt(1 / n_exp + 1 / n_nexp)
# and handed to es_from_mean_change_sd() as a mean change of d_z in the exposed group and of
# 0 in the other, both SDs of the change at 1, with one SD pooled across the groups. The
# standardization (d_z, or d_rm = d_z sqrt(2 (1 - r)) under "cooper"), the variances, the
# intervals, their quantile (interface I-A6) and the guards are those of that calculation by
# construction.
#
# The t carries one SD of the change, pooled over the two groups: the routes give the pooled
# value whatever pool_sd says (option (a), decided by the maintainer on 2026-11-24).
#
# The mean difference of that calculation is in SD units and never leaves this file: md is
# the difference of the two mean changes when the row gives them, with the standard error
# |md / t|, and missing otherwise.
#
# This file holds its own helpers on purpose: internal_guards.R and
# internal_multiple_formulas.R are in the provenance of the simulation aggregates.

#' The five routes of this file, as their rows' info_used
#'
#' Read by the checks that need to know that a route pools one SD of the change whatever
#' pool_sd says (the note on the pooled standardizer, E14 under morris_dz).
#' @noRd
.change_t_routes <- function() {
  c("student_t_change", "anova_f_change", "student_t_change_pval", "anova_f_change_pval", "etasq_change")
}

#' The measures the five routes give, as convert_df() stores them (the columns of their
#' output: d, g, the correlations and the log odds ratio from .es_from_d(), and md)
#'
#' Read by convert_df() to show the warning and the flag of a sign contradiction only where
#' the route is read. tests/testthat/test-change-t-routes.R compares it with the columns the
#' routes return.
#' @noRd
.change_t_measures <- function() c("d", "g", "md", "r", "z", "logor")

#' A t of the changes whose sign contradicts the two mean changes entered beside it
#'
#' t = (change_exp - change_nexp) / SE with SE > 0, so a t and a difference of the mean
#' changes of opposite signs cannot both be right. A t of 0 or a difference of 0 is no
#' contradiction (values printed with few decimals). One predicate, read by the route.
#' @param t the signed t
#' @param mc_exp,mc_nexp the mean changes of the two groups
#' @return logical vector, FALSE where a value is missing
#' @noRd
.change_t_sign_conflict <- function(t, mc_exp, mc_nexp) {
  diff <- mc_exp - mc_nexp
  out <- is.finite(t) & is.finite(diff) & t != 0 & diff != 0 & sign(t) != sign(diff)
  out %in% TRUE
}

#' pre_post_to_smd of a t or F of the changes: "morris_drm" or "morris_dz"
#' @noRd
.validate_change_t_method <- function(pre_post_to_smd, fn) {
  tryCatch(
    .validate_pre_post_to_smd(pre_post_to_smd,
                              allowed_methods = c("morris_drm", "morris_dz"),
                              context = "change_t", func_name = fn),
    error = function(e) {
      stop(paste0(
        sub("\\s+$", "", conditionMessage(e)), "\n\n",
        "A t or F comparing the changes of two groups can be returned on two metrics:\n\n",
        "  - 'morris_drm' (alias: 'cooper'): raw-score metric (default)\n",
        "      d_rm = t * sqrt(1/n_exp + 1/n_nexp) * sqrt(2*(1-r))\n",
        "  - 'morris_dz': change-score metric\n",
        "      d_z = t * sqrt(1/n_exp + 1/n_nexp)\n\n",
        "Other methods not applicable:\n",
        "  - 'bonett', 'morris_dav': require the separate pre and post SDs, which a\n",
        "    t or F of the changes does not carry."
      ), call. = FALSE)
    })
}

#' Worker of the four routes
#'
#' @param t the statistic as a t (signed for the t route, its absolute value otherwise),
#'   NA where the statistic is missing or cannot be read
#' @param signed TRUE for the t route, whose sign is a source of direction
#' @param reverse the reverse flag of the route (NULL when missing)
#' @param info the info_used of the route, `stat_col` the column the warning names
#' @noRd
.change_t_worker <- function(t, signed, n_exp, n_nexp, mean_change_exp, mean_change_nexp,
                             r_pre_post_exp, r_pre_post_nexp, smd_to_cor, smd_var,
                             pre_post_to_smd, reverse, info, stat_col) {
  n_row <- length(t)
  full <- function(v, fill) if (is.null(v)) rep(fill, n_row) else v
  # a flag given as text is read as convert_df() reads its cell (yC-01, 2026-11-29)
  reverse <- .read_flag_argument(full(reverse, FALSE), paste0("reverse_", stat_col),
                                 paste0("es_from_", info))
  mce <- suppressWarnings(as.numeric(full(mean_change_exp, NA_real_)))
  mcn <- suppressWarnings(as.numeric(full(mean_change_nexp, NA_real_)))
  n_exp <- full(n_exp, NA_real_)
  n_nexp <- full(n_nexp, NA_real_)
  r_pre_post_exp <- full(r_pre_post_exp, NA_real_)
  r_pre_post_nexp <- full(r_pre_post_nexp, NA_real_)

  # an infinite statistic is no statistic (a p-value of 0 is refused before this)
  t <- ifelse(is.finite(t), t, NA_real_)
  diff <- ifelse(is.finite(mce) & is.finite(mcn), mce - mcn, NA_real_)

  # The direction of the comparison: the sign of the difference of the two mean changes
  # when the row gives them and it is not 0, else the sign of the t, else positive (an F or
  # a p-value has no sign). A t whose sign contradicts the mean changes gives nothing.
  conflict <- if (signed) .change_t_sign_conflict(t, mce, mcn) else rep(FALSE, n_row)
  from_diff <- !is.na(diff) & diff != 0
  sgn <- ifelse(from_diff, sign(diff), if (signed) ifelse(!is.na(t) & t < 0, -1, 1) else 1)
  t_dir <- sgn * abs(t)
  t_dir[conflict] <- NA_real_

  d_z <- t_dir * sqrt(1 / n_exp + 1 / n_nexp)

  es <- es_from_mean_change_sd(
    mean_change_exp = d_z, mean_change_sd_exp = rep(1, n_row),
    mean_change_nexp = rep(0, n_row), mean_change_sd_nexp = rep(1, n_row),
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    pool_sd = TRUE, reverse_mean_change = reverse
  )

  # The mean difference: that of the calculation above is d_z, in SD units, and is replaced.
  # With the two mean changes the row gives their difference, with the standard error
  # |md / t| and an interval on t with n_exp + n_nexp - 2 degrees of freedom. A t of 0, or a
  # difference of 0, gives no standard error (md is kept). A group of fewer than 2 gives no
  # standard error either, as on the other routes of a change.
  md <- ifelse(reverse, -diff, diff)
  md[is.na(t_dir)] <- NA_real_
  n_ok <- is.finite(n_exp) & is.finite(n_nexp) & n_exp >= 2 & n_nexp >= 2
  md_se <- suppressWarnings(abs(md / t_dir))
  md_se[!(n_ok & is.finite(md_se) & md_se > 0)] <- NA_real_
  crit <- suppressWarnings(stats::qt(.975, ifelse(n_ok, n_exp + n_nexp - 2, NA_real_)))
  es$md <- md
  es$md_se <- md_se
  es$md_ci_lo <- md - crit * md_se
  es$md_ci_up <- md + crit * md_se
  # the quantile of the md interval (interface I-A6); those of d and g are the kernel's
  es <- .ci_crit_set(es, "md", ifelse(is.na(md_se), NA_real_, crit))

  es$info_used <- info
  # the rows whose t contradicts the mean changes, for the record of the inputs that give no
  # estimate (read by convert_df(), never recomputed there)
  attr(es, "sign_conflict") <- conflict
  # Why a mean difference the row gives has no standard error, for the same record: "t0" (a t or
  # an F of 0, a p-value of 1, a d of 0), "diff0" (a difference of 0 between the two mean changes),
  # "small_n" (a group of fewer than 2), NA where the standard error is given or no mean difference
  # is. The first two hold whatever the group sizes, so they are read before the third. The record
  # copied the size condition of this route and said nothing of a t of 0 beside a group size
  # between 1 and 2 (yD-01 of the verification of the change-t and Mann-Whitney batches, lot 3 of
  # 2.0.2).
  attr(es, "md_no_se") <- ifelse(!is.finite(md) | is.finite(md_se), NA_character_,
                          ifelse(t_dir %in% 0, "t0",
                          ifelse(md %in% 0, "diff0",
                          ifelse(!n_ok, "small_n", NA_character_))))
  if (any(conflict)) {
    rows <- which(conflict)
    .mcv_row_warning(rows, function(r) paste0(
      "On row(s) ", paste(r, collapse = ", "), ", the sign of '", stat_col, "' disagrees ",
      "with the sign of 'mean_change_exp' - 'mean_change_nexp'. One of them is wrong, so ",
      "these rows give no effect size from this statistic."),
      record = data.frame(row = rows, kind = "change_sign_conflict", route = info,
                          stringsAsFactors = FALSE))
  }
  es
}


#' Convert a Student's t of the changes of two groups
#'
#' @param student_t_change Student's t statistic that compares the mean changes of the two
#'   groups, with equal variances (see Details)
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param mean_change_exp Mean change of the exposed group, when the study reports it (see
#'   Details)
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is
#'   0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Formula that standardizes the change, `"cooper"` (the default) or
#'   `"morris_dz"`. `"cooper"`, also called `"morris_drm"`, uses the pre-post correlation,
#'   and `"morris_dz"` divides by the SD of the change without it (see Details)
#' @param reverse_student_t_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function reads the Student's t statistic of a test that compares the changes from
#' baseline to follow-up of two independent groups. It returns a Cohen's d (D) and a Hedges'
#' g (G), and the odds ratio (OR) and the correlations (R, Z) are converted from the Cohen's
#' d as in [es_from_cohen_d()].
#'
#' The F statistic of the group by time interaction of a mixed ANOVA with two groups and two
#' time points is the square of this t (Huck and McLean, 1975). Enter it in
#' [es_from_anova_f_change()].
#'
#' ## Standardizers
#' The t gives the difference between the two mean changes divided by the SD of the change
#' (Morris and DeShon, 2002)
#' \deqn{d_z = student\_t\_change \times \sqrt{\frac{1}{n\_exp} + \frac{1}{n\_nexp}}}
#' \deqn{d_{rm} = d_z \times \sqrt{2(1 - r\_pre\_post)}}
#'
#' `"morris_dz"` returns \eqn{d_z}. `"cooper"` (the default, also `"morris_drm"`) returns
#' \eqn{d_{rm}}, with the mean of the two pre-post correlations weighted by the degrees of
#' freedom of the groups.
#'
#' Under `"cooper"` the effect size depends directly on the pre-post correlation, so a wrong
#' correlation biases the effect size itself. When the correlation is not reported, use
#' `"morris_dz"` or a sensitivity analysis over several plausible values.
#'
#' ## One SD for the two groups
#' The t is computed with one SD of the change pooled across the two groups (Morris, 2008).
#' It does not give the SD of each group.
#'
#' The effect size is therefore the one [es_from_mean_change_sd()] gives with
#' `pool_sd = TRUE`, whatever the `pool_sd` argument of [convert_df()]. The two settings of
#' `pool_sd` agree only when the SDs of the two groups are equal.
#'
#' ## Mean difference
#' When the two mean changes are entered, the function also returns their difference (MD)
#' \deqn{md = mean\_change\_exp - mean\_change\_nexp \qquad md\_se = |md / student\_t\_change|}
#'
#' Its 95% CI uses a t distribution with \eqn{n\_exp + n\_nexp - 2} degrees of freedom.
#' Without the two mean changes, no mean difference is returned.
#'
#' ## Direction of the effect
#' When the two mean changes are entered and differ, the effect sizes take the sign of their
#' difference. Otherwise they take the sign of the t.
#'
#' `reverse_student_t_change` then reverses every effect size. A t and a difference of the
#' mean changes of opposite signs cannot both be right. Such a row gives no effect size and is
#' listed in a warning.
#'
#' ## Student's t, not Welch's t
#' The formula inverts the t test with pooled variance. A Welch t (the default of
#' `t.test()`) gives a biased effect size when both the group sizes and the SDs of the
#' change differ (see [es_from_student_t()]).
#'
#' @references
#' Huck, S. W., & McLean, R. A. (1975). Using a repeated measures ANOVA to analyze the data from a pretest-posttest design: A potentially confusing task. Psychological Bulletin, 82(4), 511-518. https://doi.org/10.1037/h0076767
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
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
#'  \code{required input data} \tab See 'Two groups: t or F comparing the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_student_t_change
#'
#' @md
#'
#' @examples
#' # the t of the changes alone, on the SD of the change
#' es_from_student_t_change(
#'   student_t_change = -2.6, n_exp = 30, n_nexp = 34,
#'   pre_post_to_smd = "morris_dz"
#' )
#' # with the two mean changes, which also give the mean difference
#' es_from_student_t_change(
#'   student_t_change = -2.6, n_exp = 30, n_nexp = 34,
#'   mean_change_exp = -6.1, mean_change_nexp = -2.4,
#'   r_pre_post_exp = 0.6, r_pre_post_nexp = 0.6
#' )
es_from_student_t_change <- function(student_t_change, n_exp, n_nexp,
                                     mean_change_exp, mean_change_nexp,
                                     r_pre_post_exp, r_pre_post_nexp,
                                     smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                     pre_post_to_smd = "cooper",
                                     reverse_student_t_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("student_t_change", "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp",
                        "r_pre_post_exp", "r_pre_post_nexp"), environment(), "es_from_student_t_change")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("student_t_change", "n_exp", "n_nexp", "mean_change_exp",
                          "mean_change_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_student_t_change"),
                        environment(), "es_from_student_t_change")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_student_t_change")

  .change_t_worker(
    t = suppressWarnings(as.numeric(student_t_change)), signed = TRUE,
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_student_t_change)) NULL else reverse_student_t_change,
    info = "student_t_change", stat_col = "student_t_change"
  )
}

#' Convert the p-value of a t test of the changes of two groups
#'
#' @param student_t_change_pval Two-sided p-value of a Student's t test that compares the
#'   mean changes of the two groups. A one-sided p-value must first be multiplied by 2
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param mean_change_exp Mean change of the exposed group, when the study reports it (see
#'   Details)
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is
#'   0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Formula that standardizes the change, `"cooper"` (the default) or
#'   `"morris_dz"`. `"cooper"`, also called `"morris_drm"`, uses the pre-post correlation,
#'   and `"morris_dz"` divides by the SD of the change without it (see
#'   [es_from_student_t_change()])
#' @param reverse_student_t_change_pval If `TRUE`, the direction of the effect sizes is
#'   reversed
#'
#' @details
#' The function converts the two-sided p-value into a t statistic on
#' \eqn{n\_exp + n\_nexp - 2} degrees of freedom, then computes the effect sizes as
#' [es_from_student_t_change()]
#' \deqn{student\_t\_change = qt(\frac{student\_t\_change\_pval}{2}, df = n\_exp + n\_nexp - 2, lower.tail = FALSE)}
#'
#' ## Direction of the effect
#' A two-sided p-value has no direction. When the two mean changes are entered and differ,
#' the effect sizes take the sign of their difference, and they are positive otherwise.
#'
#' `reverse_student_t_change_pval` then reverses every effect size. Without the mean
#' changes it is the only source of direction.
#'
#' The standardizers, the single SD pooled across the two groups and the mean difference
#' are described in [es_from_student_t_change()].
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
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
#'  \code{required input data} \tab See 'Two groups: t or F comparing the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_student_t_change_pval
#'
#' @md
#'
#' @examples
#' es_from_student_t_change_pval(
#'   student_t_change_pval = 0.012, n_exp = 30, n_nexp = 34,
#'   mean_change_exp = -6.1, mean_change_nexp = -2.4
#' )
es_from_student_t_change_pval <- function(student_t_change_pval, n_exp, n_nexp,
                                          mean_change_exp, mean_change_nexp,
                                          r_pre_post_exp, r_pre_post_nexp,
                                          smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                          pre_post_to_smd = "cooper",
                                          reverse_student_t_change_pval) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("student_t_change_pval", "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp",
                        "r_pre_post_exp", "r_pre_post_nexp"), environment(), "es_from_student_t_change_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before qt() can recycle the p-value silently
  # (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("student_t_change_pval", "n_exp", "n_nexp", "mean_change_exp",
                          "mean_change_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_student_t_change_pval"),
                        environment(), "es_from_student_t_change_pval")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_student_t_change_pval")

  .change_t_worker(
    t = .change_t_from_pval(student_t_change_pval,
                            if (missing(n_exp)) NULL else n_exp,
                            if (missing(n_nexp)) NULL else n_nexp),
    signed = FALSE,
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_student_t_change_pval)) NULL else reverse_student_t_change_pval,
    info = "student_t_change_pval", stat_col = "student_t_change_pval"
  )
}

#' The t a two-sided p-value of a test of the changes gives, on n_exp + n_nexp - 2 df
#'
#' p <= 0 inverts to an infinite t and p > 1 is no p-value: both are missing. p = 1 is the
#' ordinary t = 0 and is kept (.pval_or_na(se_from_ratio = FALSE)).
#' @noRd
.change_t_from_pval <- function(p, n_exp, n_nexp) {
  p <- .pval_or_na(suppressWarnings(as.numeric(p)), se_from_ratio = FALSE)
  if (is.null(n_exp) || is.null(n_nexp)) return(rep(NA_real_, length(p)))
  df <- n_exp + n_nexp - 2
  df <- ifelse(is.finite(df) & df > 0, df, NA_real_)
  suppressWarnings(stats::qt(p = p / 2, df = df, lower.tail = FALSE))
}

#' Convert the group by time F of a mixed ANOVA
#'
#' @param anova_f_change F statistic of the group by time interaction of a mixed ANOVA with
#'   two groups and two time points
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param mean_change_exp Mean change of the exposed group, when the study reports it (see
#'   Details)
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is
#'   0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Formula that standardizes the change, `"cooper"` (the default) or
#'   `"morris_dz"`. `"cooper"`, also called `"morris_drm"`, uses the pre-post correlation,
#'   and `"morris_dz"` divides by the SD of the change without it (see
#'   [es_from_student_t_change()])
#' @param reverse_anova_f_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the F statistic into a t statistic, then computes the effect sizes
#' as [es_from_student_t_change()]
#' \deqn{student\_t\_change = \sqrt{anova\_f\_change}}
#'
#' In a mixed ANOVA with two groups and two time points, the F of the group by time
#' interaction is the square of the Student's t that compares the changes of the two groups
#' (Huck and McLean, 1975). The F of the main effect of the group or of the time is another
#' statistic and gives a wrong effect size here.
#'
#' The identity holds only for an F with one numerator degree of freedom. The function
#' cannot detect the F of a design with three or more groups or time points.
#'
#' ## Direction of the effect
#' The square root drops the sign of the effect. When the two mean changes are entered and
#' differ, the effect sizes take the sign of their difference, and they are positive
#' otherwise.
#'
#' `reverse_anova_f_change` then reverses every effect size. Without the mean changes it is
#' the only source of direction.
#'
#' The standardizers, the single SD pooled across the two groups and the mean difference
#' are described in [es_from_student_t_change()].
#'
#' @references
#' Huck, S. W., & McLean, R. A. (1975). Using a repeated measures ANOVA to analyze the data from a pretest-posttest design: A potentially confusing task. Psychological Bulletin, 82(4), 511-518. https://doi.org/10.1037/h0076767
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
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
#'  \code{required input data} \tab See 'Two groups: t or F comparing the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_anova_f_change
#'
#' @md
#'
#' @examples
#' es_from_anova_f_change(
#'   anova_f_change = 6.76, n_exp = 30, n_nexp = 34,
#'   mean_change_exp = -6.1, mean_change_nexp = -2.4
#' )
es_from_anova_f_change <- function(anova_f_change, n_exp, n_nexp,
                                   mean_change_exp, mean_change_nexp,
                                   r_pre_post_exp, r_pre_post_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                   pre_post_to_smd = "cooper",
                                   reverse_anova_f_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("anova_f_change", "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_anova_f_change")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("anova_f_change", "n_exp", "n_nexp", "mean_change_exp",
                          "mean_change_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_anova_f_change"),
                        environment(), "es_from_anova_f_change")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_anova_f_change")
  # an F cannot be negative
  f_stat <- .nonneg_or_na(suppressWarnings(as.numeric(anova_f_change)))

  .change_t_worker(
    t = sqrt(f_stat), signed = FALSE,
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_anova_f_change)) NULL else reverse_anova_f_change,
    info = "anova_f_change", stat_col = "anova_f_change"
  )
}

#' Convert the p-value of the group by time F of a mixed ANOVA
#'
#' @param anova_f_change_pval P-value of the F of the group by time interaction of a mixed
#'   ANOVA with two groups and two time points
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param mean_change_exp Mean change of the exposed group, when the study reports it (see
#'   Details)
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is
#'   0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Formula that standardizes the change, `"cooper"` (the default) or
#'   `"morris_dz"`. `"cooper"`, also called `"morris_drm"`, uses the pre-post correlation,
#'   and `"morris_dz"` divides by the SD of the change without it (see
#'   [es_from_student_t_change()])
#' @param reverse_anova_f_change_pval If `TRUE`, the direction of the effect sizes is
#'   reversed
#'
#' @details
#' The function converts the p-value into a t statistic on \eqn{n\_exp + n\_nexp - 2}
#' degrees of freedom, then computes the effect sizes as [es_from_student_t_change()]
#' \deqn{student\_t\_change = qt(\frac{anova\_f\_change\_pval}{2}, df = n\_exp + n\_nexp - 2, lower.tail = FALSE)}
#'
#' The p-value must be that of the group by time interaction of a mixed ANOVA with two
#' groups and two time points, as in [es_from_anova_f_change()] (Huck and McLean, 1975). It
#' equals the two-sided p-value of the Student's t that compares the changes of the two
#' groups.
#'
#' ## Direction of the effect
#' The p-value has no direction. When the two mean changes are entered and differ, the
#' effect sizes take the sign of their difference, and they are positive otherwise.
#'
#' `reverse_anova_f_change_pval` then reverses every effect size. Without the mean changes
#' it is the only source of direction.
#'
#' The standardizers, the single SD pooled across the two groups and the mean difference
#' are described in [es_from_student_t_change()].
#'
#' @references
#' Huck, S. W., & McLean, R. A. (1975). Using a repeated measures ANOVA to analyze the data from a pretest-posttest design: A potentially confusing task. Psychological Bulletin, 82(4), 511-518. https://doi.org/10.1037/h0076767
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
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
#'  \code{required input data} \tab See 'Two groups: t or F comparing the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_anova_f_change_pval
#'
#' @md
#'
#' @examples
#' es_from_anova_f_change_pval(
#'   anova_f_change_pval = 0.012, n_exp = 30, n_nexp = 34,
#'   reverse_anova_f_change_pval = TRUE
#' )
es_from_anova_f_change_pval <- function(anova_f_change_pval, n_exp, n_nexp,
                                        mean_change_exp, mean_change_nexp,
                                        r_pre_post_exp, r_pre_post_nexp,
                                        smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                        pre_post_to_smd = "cooper",
                                        reverse_anova_f_change_pval) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("anova_f_change_pval", "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp",
                        "r_pre_post_exp", "r_pre_post_nexp"), environment(), "es_from_anova_f_change_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before the p-value is inverted (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("anova_f_change_pval", "n_exp", "n_nexp", "mean_change_exp",
                          "mean_change_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_anova_f_change_pval"),
                        environment(), "es_from_anova_f_change_pval")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_anova_f_change_pval")

  .change_t_worker(
    t = .change_t_from_pval(anova_f_change_pval,
                            if (missing(n_exp)) NULL else n_exp,
                            if (missing(n_nexp)) NULL else n_nexp),
    signed = FALSE,
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_anova_f_change_pval)) NULL else reverse_anova_f_change_pval,
    info = "anova_f_change_pval", stat_col = "anova_f_change_pval"
  )
}

#' Convert the partial eta squared of the group by time interaction of a mixed ANOVA
#'
#' @param etasq_change Partial eta squared of the group by time interaction of a mixed ANOVA
#'   with two groups and two time points. The eta squared of a comparison at one time point
#'   goes in [es_from_etasq()] or [es_from_etasq_adj()]
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param mean_change_exp Mean change of the exposed group, when the study reports it (see
#'   Details)
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is
#'   0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Formula that standardizes the change, `"cooper"` (the default) or
#'   `"morris_dz"`. `"cooper"`, also called `"morris_drm"`, uses the pre-post correlation,
#'   and `"morris_dz"` divides by the SD of the change without it (see
#'   [es_from_student_t_change()])
#' @param reverse_etasq_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the partial eta squared into the F of the interaction, then computes
#' the effect sizes as [es_from_anova_f_change()]
#' \deqn{df = n\_exp + n\_nexp - 2}
#' \deqn{anova\_f\_change = \frac{etasq\_change * df}{1 - etasq\_change}}
#'
#' This inverts the identity \eqn{\eta_p^2 = F / (F + df)} of an F with one numerator degree
#' of freedom. The function cannot detect the eta squared of a design with three or more
#' groups or time points.
#'
#' Enter the F itself in [es_from_anova_f_change()] when the study prints it. An eta squared
#' is printed with fewer significant digits: .047 stands for any F from 6.10 to 6.23 with 125
#' degrees of freedom, and .01 for any F from 0.63 to 1.90.
#'
#' A generalized eta squared, or an eta squared computed on the total sum of squares, is
#' smaller than the partial one and gives an effect size that is too small.
#'
#' ## Direction of the effect
#' An eta squared has no sign. When the two mean changes are entered and
#' differ, the effect sizes take the sign of their difference, and they are positive
#' otherwise.
#'
#' `reverse_etasq_change` then reverses every effect size. Without the mean changes it is
#' the only source of direction.
#'
#' The standardizers, the single SD pooled across the two groups and the mean difference
#' are described in [es_from_student_t_change()].
#'
#' @references
#' Huck, S. W., & McLean, R. A. (1975). Using a repeated measures ANOVA to analyze the data from a pretest-posttest design: A potentially confusing task. Psychological Bulletin, 82(4), 511-518. https://doi.org/10.1037/h0076767
#'
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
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
#'  \code{required input data} \tab See 'Two groups: t or F comparing the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_etasq_change
#'
#' @md
#'
#' @examples
#' es_from_etasq_change(
#'   etasq_change = 0.098, n_exp = 30, n_nexp = 34,
#'   mean_change_exp = -6.1, mean_change_nexp = -2.4
#' )
es_from_etasq_change <- function(etasq_change, n_exp, n_nexp,
                                 mean_change_exp, mean_change_nexp,
                                 r_pre_post_exp, r_pre_post_nexp,
                                 smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                 pre_post_to_smd = "cooper",
                                 reverse_etasq_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("etasq_change", "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_etasq_change")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("etasq_change", "n_exp", "n_nexp", "mean_change_exp",
                          "mean_change_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_etasq_change"),
                        environment(), "es_from_etasq_change")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_etasq_change")
  # an eta squared is at least 0 and below 1
  eta <- .etasq_or_na(suppressWarnings(as.numeric(etasq_change)))
  df <- if (missing(n_exp) || missing(n_nexp)) rep(NA_real_, length(eta)) else n_exp + n_nexp - 2
  f_stat <- ifelse(is.finite(df) & df > 0, eta * df / (1 - eta), NA_real_)

  .change_t_worker(
    t = sqrt(f_stat), signed = FALSE,
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_etasq_change)) NULL else reverse_etasq_change,
    info = "etasq_change", stat_col = "etasq_change"
  )
}
