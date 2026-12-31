################# d, g AND MEAN DIFFERENCE OF THE CHANGES OF TWO GROUPS ##############
# A Cohen's d or a Hedges' g that compares the mean changes of two independent groups, and the
# difference of their mean changes with its standard error, its 95% CI or its p-value. Five
# routes, decided by the maintainer on 2026-12-01 (audit/2026-12-01-change-d/DECISIONS.md).
#
# No arithmetic of their own: the value is written as the t of the changes it implies and handed
# to the worker of the routes of the t of the changes (.change_t_worker(), R/es_from_CHANGE_T.R).
# The standardization, the variances, the intervals and their quantile (interface I-A6), the
# guards, the single SD of the change pooled over the two groups (option (a) of 2026-11-24) and
# the check of the sign against the two mean changes are therefore those of
# es_from_student_t_change() by construction.
#   a d of the SD of the change ("change_score"):  t = d / sqrt(1/n_exp + 1/n_nexp)
#   a d of an SD of the raw scores ("raw_score"):  t = d / (sqrt(2 (1 - r)) sqrt(1/n_exp + 1/n_nexp))
#   a g is first brought to d by J(n_exp + n_nexp - 2), the J of the pooled kernel
#   a mean difference of the changes:              t = md_change / SE, the SE read as
#                                                  es_from_md_se(), es_from_md_ci() and
#                                                  es_from_md_pval() read it
# r is the mean of the two pre-post correlations weighted by the degrees of freedom of the groups,
# 0.8 when missing: the one the pooled kernel reads, so that a "raw_score" value comes back as
# entered under "cooper" (d_rm).
#
# The mean difference of the md_change routes is that of the md routes called on md_change: a md
# stays a md whatever the design, so a row moved from md to md_change keeps its md and its
# standard error, and a md of 0 keeps the standard error that |md / t| would lose.
#
# This file holds its own helpers on purpose: internal_guards.R and internal_multiple_formulas.R
# are in the provenance of the simulation aggregates.

#' The two routes of a d or g comparing the changes of two groups, as their rows' info_used
#' @noRd
.change_d_routes <- function() c("cohen_d_change", "hedges_g_change")

#' The three routes of a mean difference of the changes of two groups, as their rows' info_used
#' @noRd
.md_change_routes <- function() c("md_change_se", "md_change_ci", "md_change_pval")

#' The routes of a statistic comparing the changes of two groups that carries one SD of the
#' change pooled over the two groups: the t and F of the changes, the mean difference of the
#' changes and the d or g of the changes
#'
#' Read by the checks after the computation and by the guidance wherever the t of the changes
#' is read (E14, E15, F1, E6, E7, cD-02, yA-01, yF-01, the r-dependence of a route), so that
#' the five routes of this file are read as the t is.
#' @noRd
.change_pooled_routes <- function() c(.change_t_routes(), .md_change_routes(), .change_d_routes())

#' The routes of the changes of two groups whose value is signed, so that a value and a
#' difference of the two mean changes of opposite signs cannot both be right
#'
#' Their record of a sign contradiction (attr "sign_conflict") is read by convert_df() to write
#' the input flag of the row.
#' @noRd
.change_signed_routes <- function() c("student_t_change", .md_change_routes(), .change_d_routes())

#' The column a signed route of the changes reads its value from
#' @noRd
.change_signed_col <- function(route) {
  ifelse(route %in% .md_change_routes(), "md_change", route)
}

#' Resolve cohen_d_change_type inside a route, and say which rows it leaves without an estimate
#'
#' The labels are those of paired_d_type (.paired_d_type_map). One warning per call, with the same
#' text on the two routes when no label is unreadable (convert_df() stores the column normalised
#' and shows a repeated warning once).
#' @param type the cells, one per row
#' @param has_value logical, TRUE where the row reports a d or g of the changes
#' @return character vector: "change_score", "raw_score" or NA
#' @noRd
.change_d_type_or_warn <- function(type, has_value) {
  r <- .label_resolve(type, .paired_d_type_map)
  no_type <- has_value & is.na(r$out)
  if (any(no_type)) {
    unread <- unique(r$raw[r$bad & has_value])
    warning(
      if (length(unread)) paste0("Unrecognised 'cohen_d_change_type' value(s) '",
                                 paste(unread, collapse = "', '"), "', read as missing. "),
      "No effect size is computed from a d or g comparing the changes of two groups ",
      "('cohen_d_change', 'hedges_g_change') where 'cohen_d_change_type' is missing: state how ",
      "the reported value was standardized, 'change_score' (by the SD of the change, d_z) or ",
      "'raw_score' (by an SD of the raw scores: baseline, follow-up, average or pooled SD, or ",
      "d_rm).", call. = FALSE)
  }
  r$out
}

#' The pre-post correlation the pooled kernel reads: the mean of the two correlations weighted
#' by the degrees of freedom of the groups, each 0.8 when missing and missing outside (-1, 1)
#' @noRd
.change_d_r_avg <- function(n_exp, n_nexp, r_pre_post_exp, r_pre_post_nexp) {
  r_e <- suppressWarnings(as.numeric(r_pre_post_exp))
  r_n <- suppressWarnings(as.numeric(r_pre_post_nexp))
  r_e[is.na(r_e)] <- 0.8
  r_n[is.na(r_n)] <- 0.8
  r_e <- .guard_r_pre_post(r_e)
  r_n <- .guard_r_pre_post(r_n)
  ((n_exp - 1) * r_e + (n_nexp - 1) * r_n) / (n_exp + n_nexp - 2)
}

#' Worker of the two routes of a d or g of the changes
#' @noRd
.change_d_worker <- function(es, hedges, n_exp, n_nexp, type, mean_change_exp, mean_change_nexp,
                             r_pre_post_exp, r_pre_post_nexp, smd_to_cor, smd_var,
                             pre_post_to_smd, reverse, info) {
  n_row <- length(es)
  full <- function(v, fill) if (is.null(v)) rep(fill, n_row) else v
  es <- suppressWarnings(as.numeric(es))
  es[!is.finite(es)] <- NA_real_
  ne <- suppressWarnings(as.numeric(full(n_exp, NA_real_)))
  nn <- suppressWarnings(as.numeric(full(n_nexp, NA_real_)))
  type <- .change_d_type_or_warn(full(type, NA_character_), has_value = !is.na(es))
  ok <- is.finite(ne) & is.finite(nn) & ne >= 2 & nn >= 2
  # a g is the d of the pooled kernel corrected by J on n_exp + n_nexp - 2 degrees of freedom,
  # so the d it gives back is the kernel's (the groups of fewer than 2 give no estimate anyway)
  d <- if (isTRUE(hedges)) es / .d_j(ifelse(ok, ne + nn - 2, NA_real_)) else es
  r_avg <- .change_d_r_avg(ne, nn, full(r_pre_post_exp, NA_real_), full(r_pre_post_nexp, NA_real_))
  se1 <- sqrt(1 / ne + 1 / nn)
  t <- ifelse(type %in% "change_score", d / se1,
              ifelse(type %in% "raw_score", d / (sqrt(2 * (1 - r_avg)) * se1), NA_real_))
  t[!ok] <- NA_real_
  .change_t_worker(
    t = t, signed = TRUE, n_exp = ne, n_nexp = nn,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = reverse, info = info, stat_col = info
  )
}

#' Worker of the three routes of a mean difference of the changes
#'
#' @param kind "se", "ci" or "pval"
#' @param disp the dispersion of the md: list(se), list(lo, up, level) or list(p)
#' @noRd
.md_change_worker <- function(md_change, kind, disp, n_exp, n_nexp, mean_change_exp,
                              mean_change_nexp, r_pre_post_exp, r_pre_post_nexp, smd_to_cor,
                              smd_var, pre_post_to_smd, reverse, info) {
  n_row <- length(md_change)
  full <- function(v, fill) if (is.null(v)) rep(fill, n_row) else v
  # a flag given as text is read as convert_df() reads its cell (yC-01, 2026-11-29)
  reverse <- .read_flag_argument(full(reverse, FALSE), "reverse_md_change", paste0("es_from_", info))
  md <- suppressWarnings(as.numeric(md_change))
  md[!is.finite(md)] <- NA_real_
  ne <- suppressWarnings(as.numeric(full(n_exp, NA_real_)))
  nn <- suppressWarnings(as.numeric(full(n_nexp, NA_real_)))
  # The md, its standard error and its interval of the md route called on md_change: a md stays a
  # md whatever the design. Its d and g are those of an endpoint md and are not read (the warnings
  # of that conversion are not this route's)
  m <- suppressWarnings(switch(kind,
    se = es_from_md_se(md = md, md_se = suppressWarnings(as.numeric(disp$se)),
                       n_exp = ne, n_nexp = nn, smd_to_cor = smd_to_cor, smd_var = smd_var,
                       reverse_md = reverse),
    ci = es_from_md_ci(md = md, md_ci_lo = suppressWarnings(as.numeric(disp$lo)),
                       md_ci_up = suppressWarnings(as.numeric(disp$up)),
                       n_exp = ne, n_nexp = nn, smd_to_cor = smd_to_cor, smd_var = smd_var,
                       reverse_md = reverse, ci_level = disp$level),
    pval = es_from_md_pval(md = md, md_pval = suppressWarnings(as.numeric(disp$p)),
                           n_exp = ne, n_nexp = nn, smd_to_cor = smd_to_cor, smd_var = smd_var,
                           reverse_md = reverse)))
  se <- suppressWarnings(as.numeric(m$md_se))
  # the t of the changes, signed by the md as entered (the reverse flag is the worker's)
  t <- ifelse(is.finite(se) & se > 0, md / se, NA_real_)
  out <- .change_t_worker(
    t = t, signed = TRUE, n_exp = ne, n_nexp = nn,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = reverse, info = info, stat_col = "md_change"
  )
  # A row whose md contradicts the two mean changes gives nothing, md included
  keep <- !(attr(out, "sign_conflict") %in% TRUE)
  for (cc in c("md", "md_se", "md_ci_lo", "md_ci_up")) {
    out[[cc]] <- ifelse(keep, suppressWarnings(as.numeric(m[[cc]])), NA_real_)
  }
  crit <- .ci_crit_get(m, "md")
  crit[!keep] <- NA_real_
  out <- .ci_crit_set(out, "md", crit)
  out
}

#' Convert a Cohen's d of the changes of two groups
#'
#' @param cohen_d_change Cohen's d that compares the mean changes from baseline to follow-up of
#'   the two groups, as reported by the study (see `cohen_d_change_type`)
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param cohen_d_change_type Standard deviation behind the reported value, `"change_score"` for
#'   the SD of the change or `"raw_score"` for an SD of the raw scores (see Details). There is no
#'   default, and a value without a type gives no effect size
#' @param mean_change_exp Mean change of the exposed group, when the study reports it (see
#'   Details)
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the exposed
#'   group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Standardizer of the effect size returned, `"cooper"` (the default) for
#'   the raw-score metric or `"morris_dz"` for the SD of the change. `"cooper"` is also called
#'   `"morris_drm"`, and a reported value of the other type is converted with the pre-post
#'   correlation (see Details)
#' @param reverse_cohen_d_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function reads a Cohen's d that a study reports for the difference between the mean
#' changes of two independent groups. It returns a Cohen's d (D) and a Hedges' g (G), and the
#' odds ratio (OR) and the correlations (R, Z) are converted from the Cohen's d as in
#' [es_from_cohen_d()].
#'
#' A Cohen's d that compares the two groups at the end of the study goes in [es_from_cohen_d()].
#' A within-group d of the change of one group goes in [es_from_paired_d()].
#'
#' ## Two kinds of standard deviation
#' Studies divide the difference between the two mean changes by the SD of the change or by an
#' SD of the raw scores
#' \deqn{d\_z = \frac{mean\_change\_exp - mean\_change\_nexp}{SD\_change} \qquad d\_raw = \frac{mean\_change\_exp - mean\_change\_nexp}{SD\_raw}}
#'
#' The SD of the raw scores can be the baseline SD, the follow-up SD, their average or pooled
#' value, or the SD of the change rescaled to the raw-score metric (the d_rm of Morris and
#' DeShon, 2002). With equal SDs at baseline and follow-up, \eqn{d\_z = d\_raw / \sqrt{2 (1 - r)}}.
#'
#' The two agree only at a pre-post correlation of 0.5, and at 0.8 a d_z of 1.0 is 0.63 on the
#' raw-score metric. Nothing in the value tells which one a study used, so `cohen_d_change_type`
#' has no default.
#'
#' ## Calculations
#' The reported value is converted to the Student's t statistic of the changes it implies, and
#' the calculations of [es_from_student_t_change()] are applied to that t. With d the reported
#' value, \eqn{N = n\_exp + n\_nexp} and \eqn{m = 1/n\_exp + 1/n\_nexp}, the estimates and their
#' variances are these.
#'
#' | `cohen_d_change_type` | `pre_post_to_smd` | Estimate | Variance |
#' |---|---|---|---|
#' | `"change_score"` | `"morris_dz"` | d | \eqn{m + d^2/(2N)} |
#' | `"change_score"` | `"cooper"` | \eqn{d\_rm = d \sqrt{2(1 - r)}} | \eqn{2(1 - r) m + d\_rm^2/(2N)} |
#' | `"raw_score"` | `"cooper"` | d | \eqn{2(1 - r) m + d^2/(2N)} |
#' | `"raw_score"` | `"morris_dz"` | \eqn{d\_z = d / \sqrt{2(1 - r)}} | \eqn{m + d\_z^2/(2N)} |
#'
#' These are the variances of d under the default `smd_var = "borenstein"`, and the variance of
#' g is \eqn{J^2} times that of d. The correlation r is the mean of the two pre-post
#' correlations weighted by the degrees of freedom of the groups, and 0.8 is used for a missing
#' one.
#'
#' The pre-post correlation enters every case but the first. Run sensitivity analyses with other
#' plausible values.
#'
#' A `"raw_score"` value is taken as d_rm, whichever SD of the raw scores the study used. Its
#' conversion to the change-score metric and its standard error are therefore exact only when
#' the baseline and follow-up SDs are equal.
#'
#' ## One SD for the two groups
#' A d of the changes is computed with one SD pooled across the two groups. The effect size is
#' therefore the one [es_from_mean_change_sd()] gives with `pool_sd = TRUE`, whatever the
#' `pool_sd` argument of [convert_df()].
#'
#' ## Mean difference
#' When the two mean changes are entered, the function also returns their difference (MD). Its
#' standard error is \eqn{|md / t|}, with t the Student's t statistic that the reported value
#' implies.
#'
#' Under `"raw_score"` this standard error depends on the pre-post correlation. Without the two
#' mean changes, no mean difference is returned.
#'
#' ## Direction of the effect
#' When the two mean changes are entered and differ, the effect sizes take the sign of their
#' difference. Otherwise they take the sign of the reported value.
#'
#' `reverse_cohen_d_change` then reverses every effect size. A value and a difference of the mean
#' changes of opposite signs cannot both be right. Such a row gives no effect size and is listed
#' in a warning.
#'
#' @references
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
#'  \code{required input data} \tab See 'Two groups: Cohen's d or Hedges' g of the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_cohen_d_change
#'
#' @md
#'
#' @examples
#' # a d of the SD of the change, returned on the change-score metric
#' es_from_cohen_d_change(
#'   cohen_d_change = 0.39, n_exp = 12, n_nexp = 12,
#'   cohen_d_change_type = "change_score", pre_post_to_smd = "morris_dz"
#' )
#' # a d of the pooled baseline SD, with the two mean changes
#' es_from_cohen_d_change(
#'   cohen_d_change = 0.34, n_exp = 25, n_nexp = 23,
#'   cohen_d_change_type = "raw_score",
#'   mean_change_exp = 3.62, mean_change_nexp = -1.22,
#'   r_pre_post_exp = 0.88, r_pre_post_nexp = 0.88
#' )
es_from_cohen_d_change <- function(cohen_d_change, n_exp, n_nexp, cohen_d_change_type,
                                   mean_change_exp, mean_change_nexp,
                                   r_pre_post_exp, r_pre_post_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                   pre_post_to_smd = "cooper",
                                   reverse_cohen_d_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("cohen_d_change", "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_cohen_d_change")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("cohen_d_change", "n_exp", "n_nexp", "cohen_d_change_type",
                          "mean_change_exp", "mean_change_nexp", "r_pre_post_exp",
                          "r_pre_post_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_cohen_d_change"),
                        environment(), "es_from_cohen_d_change")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_cohen_d_change")
  .change_d_worker(
    es = cohen_d_change, hedges = FALSE,
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    type = if (missing(cohen_d_change_type)) NULL else cohen_d_change_type,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_cohen_d_change)) NULL else reverse_cohen_d_change,
    info = "cohen_d_change"
  )
}

#' Convert a Hedges' g of the changes of two groups
#'
#' @param hedges_g_change Hedges' g that compares the mean changes from baseline to follow-up of
#'   the two groups, as reported by the study (see `cohen_d_change_type`)
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param cohen_d_change_type Standard deviation behind the reported value, `"change_score"` for
#'   the SD of the change or `"raw_score"` for an SD of the raw scores (see
#'   [es_from_cohen_d_change()]). There is no default, and a value without a type gives no
#'   effect size
#' @param mean_change_exp Mean change of the exposed group, when the study reports it
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the exposed
#'   group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Standardizer of the effect size returned, `"cooper"` (the default) for
#'   the raw-score metric or `"morris_dz"` for the SD of the change (see
#'   [es_from_cohen_d_change()])
#' @param reverse_hedges_g_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function brings the Hedges' g back to the Cohen's d it corrects, with the correction J on
#' \eqn{n\_exp + n\_nexp - 2} degrees of freedom, then computes the effect sizes as
#' [es_from_cohen_d_change()]
#' \deqn{cohen\_d\_change = \frac{hedges\_g\_change}{J(n\_exp + n\_nexp - 2)}}
#'
#' The two kinds of standard deviation, the calculations, the single SD pooled across the two
#' groups, the mean difference and the direction of the effect are described in
#' [es_from_cohen_d_change()]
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
#'  \code{required input data} \tab See 'Two groups: Cohen's d or Hedges' g of the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_hedges_g_change
#'
#' @md
#'
#' @examples
#' es_from_hedges_g_change(
#'   hedges_g_change = 0.38, n_exp = 12, n_nexp = 12,
#'   cohen_d_change_type = "change_score", pre_post_to_smd = "morris_dz"
#' )
es_from_hedges_g_change <- function(hedges_g_change, n_exp, n_nexp, cohen_d_change_type,
                                    mean_change_exp, mean_change_nexp,
                                    r_pre_post_exp, r_pre_post_nexp,
                                    smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                    pre_post_to_smd = "cooper",
                                    reverse_hedges_g_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("hedges_g_change", "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_hedges_g_change")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("hedges_g_change", "n_exp", "n_nexp", "cohen_d_change_type",
                          "mean_change_exp", "mean_change_nexp", "r_pre_post_exp",
                          "r_pre_post_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_hedges_g_change"),
                        environment(), "es_from_hedges_g_change")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_hedges_g_change")
  .change_d_worker(
    es = hedges_g_change, hedges = TRUE,
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    type = if (missing(cohen_d_change_type)) NULL else cohen_d_change_type,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_hedges_g_change)) NULL else reverse_hedges_g_change,
    info = "hedges_g_change"
  )
}

#' Convert the mean difference of the changes of two groups, with its standard error
#'
#' @param md_change Difference between the mean changes from baseline to follow-up of the two
#'   groups, exposed minus non-exposed, in the units of the score
#' @param md_change_se Standard error of `md_change`
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param mean_change_exp Mean change of the exposed group, when the study reports it (see
#'   Details)
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the exposed
#'   group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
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
#' @param reverse_md_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function reads the difference between the mean changes (from baseline to follow-up) of
#' two independent groups, with its standard error. Studies often report it as the group by time
#' interaction of a mixed model.
#'
#' The function returns the mean difference (MD), a Cohen's d (D) and a Hedges' g (G), and the
#' odds ratio (OR) and the correlations (R, Z) are converted from the Cohen's d as in
#' [es_from_cohen_d()]
#'
#' A difference between the two groups at the end of the study goes in [es_from_md_se()].
#' Entered there, a difference of the changes gives a Cohen's d standardized by the SD of the
#' change. This d is \eqn{1 / \sqrt{2 (1 - r)}}{1 / sqrt(2 (1 - r))} times the d on the raw-score
#' metric that the other functions of the changes return.
#'
#' ## Mean difference
#' The mean difference and its standard error are returned as [es_from_md_se()] returns them.
#' Without the two group sizes, the 95% CI uses the normal distribution.
#'
#' ## Standardized mean difference
#' The difference and its standard error give the Student's t statistic of the changes
#' \deqn{student\_t\_change = \frac{md\_change}{md\_change\_se}}
#'
#' The Cohen's d and the Hedges' g are then computed from this t as
#' [es_from_student_t_change()] computes them. They need the two group sizes.
#'
#' `"morris_dz"` returns the d of the SD of the change, and `"cooper"` (the default) brings it to
#' the raw-score metric with the pre-post correlation. The t is computed with one SD of the
#' change pooled across the two groups, so the effect size is the pooled one whatever the
#' `pool_sd` argument of [convert_df()].
#'
#' ## Direction of the effect
#' The effect sizes take the sign of `md_change`, and `reverse_md_change` reverses them. When the
#' two mean changes are entered and their difference has the opposite sign of `md_change`, one of
#' them is wrong. The row then gives no effect size and is listed in a warning.
#'
#' @references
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
#'  \code{required input data} \tab See 'Two groups: mean difference of the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_md_change_se
#'
#' @md
#'
#' @examples
#' es_from_md_change_se(
#'   md_change = 4.84, md_change_se = 2.03, n_exp = 25, n_nexp = 23,
#'   pre_post_to_smd = "morris_dz"
#' )
es_from_md_change_se <- function(md_change, md_change_se, n_exp, n_nexp,
                                 mean_change_exp, mean_change_nexp,
                                 r_pre_post_exp, r_pre_post_nexp,
                                 smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                 pre_post_to_smd = "cooper",
                                 reverse_md_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("md_change", "md_change_se", "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp",
                        "r_pre_post_exp", "r_pre_post_nexp"), environment(), "es_from_md_change_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("md_change", "md_change_se", "n_exp", "n_nexp", "mean_change_exp",
                          "mean_change_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "reverse_md_change"),
                        environment(), "es_from_md_change_se")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_md_change_se")
  .md_change_worker(
    md_change = md_change, kind = "se",
    disp = list(se = if (missing(md_change_se)) rep(NA_real_, length(md_change)) else md_change_se),
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_md_change)) NULL else reverse_md_change,
    info = "md_change_se"
  )
}

#' Convert the mean difference of the changes of two groups, with its 95% CI
#'
#' @param md_change Difference between the mean changes from baseline to follow-up of the two
#'   groups, exposed minus non-exposed, in the units of the score
#' @param md_change_ci_lo Lower bound of the 95% CI of `md_change`
#' @param md_change_ci_up Upper bound of the 95% CI of `md_change`
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param mean_change_exp Mean change of the exposed group, when the study reports it
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the exposed
#'   group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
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
#'   `"morris_dz"` (see [es_from_md_change_se()])
#' @param reverse_md_change If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI into a standard error as [es_from_md_ci()] does, on a t
#' distribution with \eqn{n\_exp + n\_nexp - 2} degrees of freedom, then computes the effect sizes
#' as [es_from_md_change_se()]
#' \deqn{md\_change\_se = \frac{md\_change\_ci\_up - md\_change\_ci\_lo}{2 \times qt(0.975, df = n\_exp + n\_nexp - 2)}}
#'
#' The mean difference, its standardization and the direction of the effect are described in
#' [es_from_md_change_se()]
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
#'  \code{required input data} \tab See 'Two groups: mean difference of the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_md_change_ci
#'
#' @md
#'
#' @examples
#' es_from_md_change_ci(
#'   md_change = 4.84, md_change_ci_lo = 0.76, md_change_ci_up = 8.92,
#'   n_exp = 25, n_nexp = 23
#' )
es_from_md_change_ci <- function(md_change, md_change_ci_lo, md_change_ci_up, n_exp, n_nexp,
                                 mean_change_exp, mean_change_nexp,
                                 r_pre_post_exp, r_pre_post_nexp,
                                 smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                 pre_post_to_smd = "cooper",
                                 reverse_md_change,
                                 ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("md_change", "md_change_ci_lo", "md_change_ci_up", "n_exp", "n_nexp", "mean_change_exp",
                        "mean_change_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_md_change_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("md_change", "md_change_ci_lo", "md_change_ci_up", "n_exp", "n_nexp",
                          "mean_change_exp", "mean_change_nexp", "r_pre_post_exp",
                          "r_pre_post_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_md_change",
                          "ci_level"),
                        environment(), "es_from_md_change_ci")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_md_change_ci")
  na <- rep(NA_real_, length(md_change))
  .md_change_worker(
    md_change = md_change, kind = "ci",
    disp = list(lo = if (missing(md_change_ci_lo)) na else md_change_ci_lo,
                up = if (missing(md_change_ci_up)) na else md_change_ci_up, level = ci_level),
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_md_change)) NULL else reverse_md_change,
    info = "md_change_ci"
  )
}

#' Convert the mean difference of the changes of two groups, with its p-value
#'
#' @param md_change Difference between the mean changes from baseline to follow-up of the two
#'   groups, exposed minus non-exposed, in the units of the score
#' @param md_change_pval Two-sided p-value of `md_change`. A one-sided p-value must first be
#'   multiplied by 2
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param mean_change_exp Mean change of the exposed group, when the study reports it
#' @param mean_change_nexp Mean change of the non-exposed group, when the study reports it
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the exposed
#'   group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, used only by `"cooper"` (the default, also called `"morris_drm"`). It is 0.8
#'   when missing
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
#'   `"morris_dz"` (see [es_from_md_change_se()])
#' @param reverse_md_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the p-value into a standard error as [es_from_md_pval()] does, on a t
#' distribution with \eqn{n\_exp + n\_nexp - 2} degrees of freedom, then computes the effect sizes
#' as [es_from_md_change_se()]
#' \deqn{md\_change\_se = \left| \frac{md\_change}{qt(md\_change\_pval / 2, df = n\_exp + n\_nexp - 2)} \right|}
#'
#' A p-value of 1 gives no standard error, because it implies a difference of 0. The mean
#' difference, its standardization and the direction of the effect are described in
#' [es_from_md_change_se()].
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
#'  \code{required input data} \tab See 'Two groups: mean difference of the changes'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_md_change_pval
#'
#' @md
#'
#' @examples
#' es_from_md_change_pval(
#'   md_change = 4.84, md_change_pval = 0.021, n_exp = 25, n_nexp = 23
#' )
es_from_md_change_pval <- function(md_change, md_change_pval, n_exp, n_nexp,
                                   mean_change_exp, mean_change_nexp,
                                   r_pre_post_exp, r_pre_post_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                   pre_post_to_smd = "cooper",
                                   reverse_md_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("md_change", "md_change_pval", "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp",
                        "r_pre_post_exp", "r_pre_post_nexp"), environment(), "es_from_md_change_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before the p-value is inverted (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("md_change", "md_change_pval", "n_exp", "n_nexp", "mean_change_exp",
                          "mean_change_nexp", "r_pre_post_exp", "r_pre_post_nexp",
                          "smd_to_cor", "smd_var", "pre_post_to_smd", "reverse_md_change"),
                        environment(), "es_from_md_change_pval")
  pre_post_to_smd <- .validate_change_t_method(pre_post_to_smd, "es_from_md_change_pval")
  .md_change_worker(
    md_change = md_change, kind = "pval",
    disp = list(p = if (missing(md_change_pval)) rep(NA_real_, length(md_change)) else md_change_pval),
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    mean_change_exp = if (missing(mean_change_exp)) NULL else mean_change_exp,
    mean_change_nexp = if (missing(mean_change_nexp)) NULL else mean_change_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_md_change)) NULL else reverse_md_change,
    info = "md_change_pval"
  )
}
