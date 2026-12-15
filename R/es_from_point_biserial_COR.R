#' Convert a point-biserial correlation
#'
#' Converts a point-biserial correlation into a Cohen's d and a Hedges' g with the group
#' sizes, then into an odds ratio and a correlation
#'
#' @param pt_bis_r Point-biserial correlation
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
#' @param reverse_pt_bis_r If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the point-biserial correlation into a Cohen's d (D) and a Hedges' g
#' (G), with the group sizes (Viechtbauer, 2021). The odds ratio (OR) and the correlations
#' (R, Z) are converted from the Cohen's d as in [es_from_cohen_d()]
#' \deqn{m = n\_exp + n\_nexp - 2}
#' \deqn{h = \frac{m}{n\_exp} + \frac{m}{n\_nexp}}
#' \deqn{d = \frac{pt\_bis\_r * \sqrt{h}}{\sqrt{1 - pt\_bis\_r^2}}}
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
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'ANOVA, t-test, or point-bis correlation'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Viechtbauer (2021). Accessed at: https://stats.stackexchange.com/questions/526789/convert-correlation-r-to-cohens-d-unequal-groups-of-known-size
#'
#' @export es_from_pt_bis_r
#'
#' @md
#'
#' @examples
#' es_from_pt_bis_r(pt_bis_r = 0.2, n_exp = 121, n_nexp = 121)
es_from_pt_bis_r <- function(pt_bis_r, n_exp, n_nexp, smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_pt_bis_r) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("pt_bis_r", "n_exp", "n_nexp"), environment(), "es_from_pt_bis_r")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("pt_bis_r", "n_exp", "n_nexp", "reverse_pt_bis_r"),
                        environment(), "es_from_pt_bis_r")
  if (missing(reverse_pt_bis_r)) reverse_pt_bis_r <- rep(FALSE, length(pt_bis_r))
  reverse_pt_bis_r <- .read_flag_argument(reverse_pt_bis_r, "reverse_pt_bis_r", "es_from_pt_bis_r")
  if (length(reverse_pt_bis_r) == 1) reverse_pt_bis_r = c(rep(reverse_pt_bis_r, length(pt_bis_r)))
  if (length(reverse_pt_bis_r) != length(pt_bis_r)) stop("The length of the 'reverse_pt_bis_r' argument is incorrectly specified.")

  # |r| >= 1 makes sqrt(1 - r^2) zero or NaN: r = 1 returned d = Inf with se = Inf,
  # |r| > 1 leaked a bare "NaNs produced" warning. Direct-call backstop for the V11
  # bound convert_df() applies (AUDIT-2026-09-07).
  pt_bis_r[!is.na(pt_bis_r) & abs(pt_bis_r) >= 1] <- NA_real_

  df <- n_exp + n_nexp - 2
  # Two groups of one participant: the pooled SD has no df, h = 0 and d came back 0 for any
  # r, with the two-group SE (broad audit of 59f8bb0, hE-02, hF-02). No estimate, as on
  # es_from_pt_bis_r_pval(), whose t has no df there either.
  df <- ifelse(!is.na(df) & df > 0, df, NA_real_)
  h <- df / n_exp + df / n_nexp
  p <- n_exp / (n_exp + n_nexp)
  q <- n_nexp / (n_exp + n_nexp)

  d <- pt_bis_r * sqrt(h) / sqrt(1 - pt_bis_r^2)
  d <- ifelse(reverse_pt_bis_r, -d, d)
  es <- .es_from_d(d = d, n_exp = n_exp, n_nexp = n_nexp,
                   smd_to_cor = smd_to_cor, smd_var = smd_var)

  es$info_used <- "pt_bis_r"

  return(es)
}

#' Convert the p-value of a point-biserial correlation
#'
#' Converts the two-sided p-value of a point-biserial correlation into a Student's t, then
#' computes the effect sizes as [es_from_student_t()] does
#'
#' @param pt_bis_r_pval Two-sided p-value of a point-biserial correlation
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
#' @param reverse_pt_bis_r_pval If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the two-sided p-value into a Student's t (Lipsey and Wilson, 2001),
#' then computes the effect sizes as [es_from_student_t()]
#' \deqn{t = qt(\frac{pt\_bis\_r\_pval}{2}, df = n\_exp + n\_nexp - 2, lower.tail = FALSE)}
#'
#' The p-value has no direction, so the effect sizes are positive. Set
#' `reverse_pt_bis_r_pval` to `TRUE` when the non-exposed group has the higher mean.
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
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'ANOVA, t-test, or point-bis correlation'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Lipsey, M. W., & Wilson, D. B. (2001). Practical meta-analysis. Sage Publications, Inc.
#'
#' @export es_from_pt_bis_r_pval
#'
#' @md
#'
#' @examples
#' es_from_pt_bis_r_pval(pt_bis_r_pval = 0.2, n_exp = 121, n_nexp = 121)
es_from_pt_bis_r_pval <- function(pt_bis_r_pval, n_exp, n_nexp,
                                  smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_pt_bis_r_pval) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("pt_bis_r_pval", "n_exp", "n_nexp"), environment(), "es_from_pt_bis_r_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # Every per-row argument recycled first: qt() recycled a length-2 p-value over three
  # rows without a word, row 3 taking row 1's p (audit 2026-11-02b, MAIN-01).
  .recycle_present_args(c("pt_bis_r_pval", "n_exp", "n_nexp", "reverse_pt_bis_r_pval"),
                        environment(), "es_from_pt_bis_r_pval")
  if (missing(reverse_pt_bis_r_pval)) reverse_pt_bis_r_pval <- rep(FALSE, length(n_exp))
  reverse_pt_bis_r_pval <- .read_flag_argument(reverse_pt_bis_r_pval, "reverse_pt_bis_r_pval",
                                               "es_from_pt_bis_r_pval")

  pt_bis_r_pval <- .pval_or_na(pt_bis_r_pval, se_from_ratio = FALSE)  # p <= 0 -> NA
  t <- qt(p = pt_bis_r_pval / 2, df = n_exp + n_nexp - 2, lower.tail = FALSE)

  es <- es_from_student_t(
    student_t = t, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_student_t = reverse_pt_bis_r_pval
  )

  es$info_used <- "pt_bis_r_pval"

  return(es)
}
