#' Convert the means and SDs of two groups
#'
#' @param mean_exp Mean of the exposed group
#' @param mean_nexp Mean of the non-exposed group
#' @param mean_sd_exp SD of the exposed group
#' @param mean_sd_nexp SD of the non-exposed group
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
#' @param smd_denom SD that standardizes the mean difference
#'   - `"pooled"` (the default) uses the pooled SD and gives Cohen's d and Hedges' g
#'   - `"glass"` (also `"control"`) uses the SD of the non-exposed group and gives Glass's
#'     delta
#'   - `"glass_robust"` (also `"control_robust"`) gives Glass's delta with a sampling
#'     variance that allows unequal SDs in the two groups. `smd_var` has no effect then
#' @param reverse_means If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes the mean difference (MD), the Cohen's d (D) and the Hedges' g (G)
#' of two groups. The odds ratio (OR) and the correlations (R, Z) are converted from the
#' Cohen's d as in [es_from_cohen_d()].
#'
#' ## Mean difference
#' The mean difference and its standard error follow Borenstein (2009, formulas 12.1 to 12.6)
#' \deqn{md = mean\_exp - mean\_nexp}
#' \deqn{md\_se = \sqrt{\frac{mean\_sd\_exp^2}{n\_exp} + \frac{mean\_sd\_nexp^2}{n\_nexp}}}
#'
#' Its interval uses the Welch-Satterthwaite degrees of freedom that match this standard
#' error, as `stats::t.test(var.equal = FALSE)` does
#' \deqn{df = \frac{(s_e^2/n\_exp + s_n^2/n\_nexp)^2}{(s_e^2/n\_exp)^2/(n\_exp - 1) + (s_n^2/n\_nexp)^2/(n\_nexp - 1)}}
#'
#' ## Cohen's d
#' The Cohen's d and its standard error follow Borenstein (2009, formulas 12.10 to 12.18),
#' and its interval uses \eqn{n\_exp + n\_nexp - 2} degrees of freedom
#' \deqn{mean\_sd\_pooled = \sqrt{\frac{(n\_exp - 1) * sd\_exp^2 + (n\_nexp - 1) * sd\_nexp^2}{n\_exp+n\_nexp-2}}}
#' \deqn{cohen\_d =  \frac{mean\_exp - mean\_nexp}{mean\_sd\_pooled}}
#' \deqn{cohen\_d\_se = \sqrt{\frac{(n\_exp+n\_nexp)}{n\_exp*n\_nexp} + \frac{cohen\_d^2}{2(n\_exp+n\_nexp)}}}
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
#'  \code{required input data} \tab See 'Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_means_sd
#'
#' @md
#'
#' @examples
#' es_from_means_sd(
#'   n_exp = 55, n_nexp = 55,
#'   mean_exp = 2.3, mean_sd_exp = 1.2,
#'   mean_nexp = 1.9, mean_sd_nexp = 0.9
#' )
es_from_means_sd <- function(mean_exp, mean_sd_exp, mean_nexp, mean_sd_nexp, n_exp, n_nexp,
                             smd_to_cor = "viechtbauer", smd_var = "borenstein",
                             smd_denom = "pooled", reverse_means) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_exp", "mean_sd_exp", "mean_nexp", "mean_sd_nexp", "n_exp",
                        "n_nexp"), environment(), "es_from_means_sd")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # Recycle BEFORE the smd_denom loop below subsets by row index: a length-1 n_exp (or
  # arm SD) beside a vector of means used to give c(n, NA, NA, ...) after [sel], so
  # every standardised output was NA from row 2 on while md stayed populated -- a
  # 2.0.0 regression of the smd_denom refactor, inherited by es_from_means_se(),
  # es_from_means_ci(), es_from_plot_means() and the median routes (AUDIT-2026-09-07).
  # The reverse flag and the per-row method arguments are recycled with the data (audit
  # 2026-11-02b): a reverse_means vector beside scalar means was refused (MAIN-02), and a
  # smd_var of length 2 over 3 rows was subset by row index below, so row 3 read NA, i.e.
  # the default convention, without a word (A-05).
  .recycle_present_args(c("mean_exp", "mean_sd_exp", "mean_nexp", "mean_sd_nexp", "n_exp",
                          "n_nexp", "smd_to_cor", "smd_var", "smd_denom", "reverse_means"),
                        environment(), "es_from_means_sd")
  n_row <- .n_rows(mean_exp, mean_sd_exp, mean_nexp, mean_sd_nexp, n_exp, n_nexp)
  .a <- .recycle_rows(list(mean_exp = mean_exp, mean_sd_exp = mean_sd_exp,
                           mean_nexp = mean_nexp, mean_sd_nexp = mean_sd_nexp,
                           n_exp = n_exp, n_nexp = n_nexp), n_row, "es_from_means_sd")
  list2env(.a, environment())
  if (missing(reverse_means)) reverse_means <- rep(FALSE, n_row)
  reverse_means <- .read_flag_argument(reverse_means, "reverse_means", "es_from_means_sd")
  if (length(reverse_means) == 1) reverse_means = c(rep(reverse_means, n_row))
  if (length(reverse_means) != n_row) stop("The length of the 'reverse_means' argument is incorrectly specified.")

  # Arm SDs are contained here, not only at the pooled-SD twin (audit 2026-09-13, P2-7/P2-8):
  # a negative or non-finite arm SD is arithmetically impossible and is refused as NA
  # (an Inf SD gave d = 0 with an ordinary finite SE; a negative one, which the combined
  # median route can recreate from a transposed q1/q3, was squared away inside the pooled
  # SD and returned a plausible d). A zero arm SD is kept, as metafor's SMD keeps it: the
  # pooled SD is then the other arm's. A pooled SD of exactly 0 (both arms zero, e.g. a
  # floor-effect IQR of 0 in both groups) is refused below, as es_from_means_sd_pooled()
  # already refuses the same pooled SD, instead of reaching summary() as d = +/-Inf.
  mean_sd_exp <- ifelse(is.finite(mean_sd_exp) & mean_sd_exp >= 0, mean_sd_exp, NA_real_)
  mean_sd_nexp <- ifelse(is.finite(mean_sd_nexp) & mean_sd_nexp >= 0, mean_sd_nexp, NA_real_)

  # smd_denom may be a single value or specified per row (like smd_var / smd_to_cor).
  # A blank or NA cell defaults to "pooled". Each row is standardised by its own choice,
  # so a mixed column cannot collapse to the first row's value, which is what
  # match.arg(...[1]) would do by taking the first element and applying it to every row.
  smd_denom_in <- as.character(smd_denom)
  if (length(smd_denom_in) == 1) smd_denom_in <- rep(smd_denom_in, n_row)
  if (length(smd_denom_in) != n_row) stop("The length of the 'smd_denom' argument is incorrectly specified.")
  smd_denom_in[is.na(smd_denom_in)] <- "pooled"
  smd_denom <- .normalize_smd_denom(smd_denom_in) # "glass" -> "control", etc.
  if (any(is.na(smd_denom))) {
    stop(paste0(
      "'", paste(unique(smd_denom_in[is.na(smd_denom)]), collapse = "', '"),
      "' not in tolerated values for the 'smd_denom' argument. Possible inputs are: ",
      "'pooled' (the default), 'glass' (alias 'control') or 'glass_robust' (alias 'control_robust')."
    ), call. = FALSE)
  }

  # recycle the other per-row method arguments so they can be subset alongside the rows
  if (length(smd_var) == 1) smd_var <- rep(smd_var, n_row)
  if (length(smd_to_cor) == 1) smd_to_cor <- rep(smd_to_cor, n_row)

  # A group of one participant has no SD: its weight n - 1 in the pooled SD is 0, so the
  # SMD is standardized by the SD of the other group alone, whether or not an SD was
  # entered for that participant. 0 x NA is NA in R, so a blank cell (the natural entry,
  # since that SD does not exist) gave no d, while any number typed there gave the same d
  # (broad audit of 59f8bb0, hE-09, interface I-4).
  .ss <- function(n, s) ifelse(!is.na(n) & n == 1, 0, (n - 1) * s^2)
  es <- NULL
  crit_d <- crit_g <- rep(NA_real_, n_row)
  for (dn in c("pooled", "control", "control_robust")) {
    sel <- which(smd_denom == dn)
    if (length(sel) == 0) next
    if (dn == "pooled") {
      pooled_sd <- .positive_or_na(sqrt((.ss(n_exp[sel], mean_sd_exp[sel]) +
        .ss(n_nexp[sel], mean_sd_nexp[sel])) / (n_exp[sel] + n_nexp[sel] - 2)))
      d <- (mean_exp[sel] - mean_nexp[sel]) / pooled_sd
      es_sel <- .es_from_d(
        d = d, n_exp = n_exp[sel], n_nexp = n_nexp[sel],
        smd_to_cor = smd_to_cor[sel], smd_var = smd_var[sel], reverse = reverse_means[sel]
      )
    } else {
      # Glass's delta: standardise by the control (non-experimental) endpoint SD.
      es_sel <- .glass_from_means(
        mean_exp = mean_exp[sel], mean_sd_exp = mean_sd_exp[sel],
        mean_nexp = mean_nexp[sel], mean_sd_nexp = mean_sd_nexp[sel],
        n_exp = n_exp[sel], n_nexp = n_nexp[sel],
        smd_to_cor = smd_to_cor[sel], smd_var = smd_var[sel],
        reverse = reverse_means[sel], robust = (dn == "control_robust")
      )
    }
    es_sel$.row_order <- sel
    # rbind() drops the recorded quantiles (interface I-A6): kept per row, set back below
    crit_d[sel] <- .ci_crit_get(es_sel, "d")
    crit_g[sel] <- .ci_crit_get(es_sel, "g")
    es <- if (is.null(es)) es_sel else rbind(es, es_sel)
  }
  es <- es[order(es$.row_order), , drop = FALSE]
  es$.row_order <- NULL
  rownames(es) <- NULL
  es <- .ci_crit_set(es, "d", crit_d)
  es <- .ci_crit_set(es, "g", crit_g)

  es$info_used <- "means_sd"

  es$md <- ifelse(reverse_means, mean_nexp - mean_exp, mean_exp - mean_nexp)
  # the SD of a group of one is not needed, since it does not exist (hE-09, see above)
  one_exp <- !is.na(n_exp) & n_exp == 1
  one_nexp <- !is.na(n_nexp) & n_nexp == 1
  es$md <- ifelse(!is.na(es$md) & (!is.na(mean_sd_exp) | one_exp) &
    (!is.na(mean_sd_nexp) | one_nexp) & !is.na(n_exp) & !is.na(n_nexp),
  es$md, NA
  )
  # Unpooled (Welch) SE for the mean difference; pair it with the Welch-Satterthwaite df
  # (not the pooled n1 + n2 - 2) so the CI is coherent with the unequal-variance SE. This
  # matches stats::t.test(var.equal = FALSE). Falls back to the pooled df when the
  # Welch df is undefined (e.g. both arm SDs zero, or an arm n < 2).
  se_e2 <- mean_sd_exp^2 / n_exp
  se_n2 <- mean_sd_nexp^2 / n_nexp
  md_df <- (se_e2 + se_n2)^2 / (se_e2^2 / (n_exp - 1) + se_n2^2 / (n_nexp - 1))
  md_df <- ifelse(is.finite(md_df) & md_df > 0, md_df, n_exp + n_nexp - 2)
  # Both arm SDs zero (a floor-effect IQR of 0 in both groups) gives md_se = 0, a
  # zero-width interval and an infinite weight, which measure = "md" then selected; the
  # SMD is already refused for that pooled SD (audit 2026-10-07)
  # A group of one participant has no SD, so its variance does not exist: md is kept and
  # md_se is not, as on the pre/post and change routes (A-02). It was computed with the SD
  # entered for that participant, which carried most of the variance (broad audit of
  # 59f8bb0, hE-05, interface I-4).
  n_ok <- !is.na(n_exp) & n_exp >= 2 & !is.na(n_nexp) & n_nexp >= 2
  es$md_se <- ifelse(!is.na(es$md) & n_ok & (se_e2 + se_n2) > 0, sqrt(se_e2 + se_n2), NA)
  md_df <- ifelse(n_ok, md_df, NA_real_)   # no t quantile without a standard error
  es$md_ci_lo <- ifelse(!is.na(es$md), es$md - qt(.975, md_df) * es$md_se, NA)
  es$md_ci_up <- ifelse(!is.na(es$md), es$md + qt(.975, md_df) * es$md_se, NA)
  es <- .ci_crit_set(es, "md", qt(.975, md_df))   # interface I-A6

  return(es)
}

#' Convert the means and standard errors of two groups
#'
#' @param mean_exp Mean of the exposed group
#' @param mean_nexp Mean of the non-exposed group
#' @param mean_se_exp Standard error of the mean of the exposed group
#' @param mean_se_nexp Standard error of the mean of the non-exposed group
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
#' @param smd_denom SD that standardizes the mean difference
#'   - `"pooled"` (the default) uses the pooled SD and gives Cohen's d and Hedges' g
#'   - `"glass"` (also `"control"`) uses the SD of the non-exposed group and gives Glass's
#'     delta
#'   - `"glass_robust"` (also `"control_robust"`) gives Glass's delta with a sampling
#'     variance that allows unequal SDs in the two groups. `smd_var` has no effect then
#' @param reverse_means If `TRUE`, the direction of the effect sizes is reversed
#' @param n_sample Total number of participants. With one group size, it gives the size of
#'   the other group when at least two participants are left
#'
#' @details
#' The function converts the standard error of each mean into an SD (Cochrane Handbook,
#' section 6.5.2.2), then computes the effect sizes as [es_from_means_sd()]
#' \deqn{mean\_sd\_exp = mean\_se\_exp * \sqrt{n\_exp}}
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
#'  \code{required input data} \tab See 'Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' @export es_from_means_se
#'
#' @md
#'
#' @examples
#' es_from_means_se(
#'   mean_exp = 48, mean_se_exp = 2.8,
#'   mean_nexp = 42, mean_se_nexp = 2.5,
#'   n_exp = 43, n_nexp = 34
#' )
es_from_means_se <- function(mean_exp, mean_se_exp, mean_nexp, mean_se_nexp, n_exp, n_nexp,
                             smd_to_cor = "viechtbauer", smd_var = "borenstein",
                             smd_denom = "pooled", reverse_means, n_sample) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_exp", "mean_se_exp", "mean_nexp", "mean_se_nexp", "n_exp", "n_nexp",
                        "n_sample"), environment(), "es_from_means_se")) {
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
  .recycle_present_args(c("mean_exp", "mean_se_exp", "mean_nexp", "mean_se_nexp", "n_exp",
                          "n_nexp", "smd_to_cor", "smd_var", "smd_denom", "reverse_means",
                          "n_sample"),
                        environment(), "es_from_means_se")
  # n_sample with one group size gives the other (.fill_one_arm(), gF-01)
  if (!missing(n_sample)) {
    .one <- .fill_one_arm(n_exp, n_nexp, n_sample)
    n_exp <- .one$n_exp; n_nexp <- .one$n_nexp
  }
  if (missing(reverse_means)) reverse_means <- rep(FALSE, length(mean_exp))
  reverse_means <- .read_flag_argument(reverse_means, "reverse_means", "es_from_means_se")

  # A negative SE is impossible, and under smd_denom = "glass" the control SD it
  # becomes is DIVIDED by, so it sign-flipped the Glass delta beside a healthy positive
  # SE (the pooled branch squares it, which is why the guard sweep saw nothing).
  sd_exp <- .positive_or_na(mean_se_exp) * sqrt(n_exp)
  sd_nexp <- .positive_or_na(mean_se_nexp) * sqrt(n_nexp)

  es <- es_from_means_sd(
    n_exp = n_exp, n_nexp = n_nexp,
    mean_exp = mean_exp, mean_sd_exp = sd_exp,
    mean_nexp = mean_nexp, mean_sd_nexp = sd_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, smd_denom = smd_denom,
    reverse_means = reverse_means
  )
  # the mean difference and its SE need no group size, sqrt(se_exp^2 + se_nexp^2)
  # (hE-03, .md_from_reported_se())
  es <- .md_from_reported_se(
    es, ifelse(reverse_means, mean_nexp - mean_exp, mean_exp - mean_nexp),
    sqrt(.positive_or_na(mean_se_exp)^2 + .positive_or_na(mean_se_nexp)^2),
    use = is.na(n_exp) | is.na(n_nexp))

  es$info_used <- "means_se"

  return(es)
}

#' Convert the means and the pooled SD of two groups
#'
#' @param mean_exp Mean of the exposed group
#' @param mean_nexp Mean of the non-exposed group
#' @param mean_sd_pooled SD pooled across the two groups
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
#' @param reverse_means If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes the mean difference (MD), the Cohen's d (D) and the Hedges' g (G)
#' from the means of two groups and their pooled SD. The odds ratio (OR) and the
#' correlations (R, Z) are converted from the Cohen's d as in [es_from_cohen_d()].
#'
#' The mean difference follows Borenstein (2009, formulas 12.1 to 12.6) and the Cohen's d
#' formulas 12.10 to 12.18 of the same chapter. Their intervals use
#' \eqn{n\_exp + n\_nexp - 2} degrees of freedom
#' \deqn{md = mean\_exp - mean\_nexp}
#' \deqn{md\_se = \sqrt{\frac{n\_exp+n\_nexp}{n\_exp*n\_nexp} * mean\_sd\_pooled^2}}
#' \deqn{cohen\_d =  \frac{mean\_exp - mean\_nexp}{mean\_sd\_pooled}}
#' \deqn{cohen\_d\_se = \sqrt{\frac{(n\_exp+n\_nexp)}{n\_exp*n\_nexp} + \frac{cohen\_d^2}{2(n\_exp+n\_nexp)}}}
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
#'  \code{required input data} \tab See 'Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' @export es_from_means_sd_pooled
#'
#' @md
#'
#' @examples
#' es_from_means_sd_pooled(
#'   n_exp = 55, n_nexp = 55,
#'   mean_exp = 2.3, mean_nexp = 1.9,
#'   mean_sd_pooled = 0.9
#' )
es_from_means_sd_pooled <- function(mean_exp, mean_nexp, mean_sd_pooled, n_exp, n_nexp,
                                    smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_means) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_exp", "mean_nexp", "mean_sd_pooled", "n_exp",
                        "n_nexp"), environment(), "es_from_means_sd_pooled")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("mean_exp", "mean_nexp", "mean_sd_pooled", "n_exp", "n_nexp",
                          "smd_to_cor", "smd_var", "reverse_means"),
                        environment(), "es_from_means_sd_pooled")
  if (missing(reverse_means)) reverse_means <- rep(FALSE, length(mean_exp))
  reverse_means <- .read_flag_argument(reverse_means, "reverse_means", "es_from_means_sd_pooled")
  if (length(reverse_means) == 1) reverse_means = c(rep(reverse_means, length(mean_exp)))
  if (length(reverse_means) != length(mean_exp)) stop("The length of the 'reverse_means' argument is incorrectly specified.")

  # Unlike es_from_means_sd(), which pools the two arm SDs and so squares them on
  # the way, this route divides by the supplied SD directly: a negative one
  # sign-flips d while md keeps its own sign. See R/internal_guards.R.
  mean_sd_pooled <- .positive_or_na(mean_sd_pooled)

  d <- (mean_exp - mean_nexp) / mean_sd_pooled

  es <- .es_from_d(
    d = d, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_means
  )

  es$info_used <- "means_sd_pooled"

  es$md <- ifelse(reverse_means, mean_nexp - mean_exp, mean_exp - mean_nexp)
  es$md <- ifelse(!is.na(es$md) & !is.na(mean_sd_pooled) &
    !is.na(n_exp) & !is.na(n_nexp),
  es$md, NA
  )
  es$md_se <- ifelse(!is.na(es$md), sqrt((n_exp + n_nexp) / (n_exp * n_nexp) * mean_sd_pooled^2), NA)
  es$md_ci_lo <- ifelse(!is.na(es$md), es$md - qt(.975, n_exp + n_nexp - 2) * es$md_se, NA)
  es$md_ci_up <- ifelse(!is.na(es$md), es$md + qt(.975, n_exp + n_nexp - 2) * es$md_se, NA)
  es <- .ci_crit_set(es, "md", suppressWarnings(qt(.975, n_exp + n_nexp - 2)))   # I-A6

  return(es)
}

#' Convert the means and 95% CIs of two groups
#'
#' @param mean_exp Mean of the exposed group
#' @param mean_nexp Mean of the non-exposed group
#' @param mean_ci_lo_exp Lower bound of the 95% CI of the mean of the exposed group
#' @param mean_ci_up_exp Upper bound of the 95% CI of the mean of the exposed group
#' @param mean_ci_lo_nexp Lower bound of the 95% CI of the mean of the non-exposed group
#' @param mean_ci_up_nexp Upper bound of the 95% CI of the mean of the non-exposed group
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
#' @param smd_denom SD that standardizes the mean difference
#'   - `"pooled"` (the default) uses the pooled SD and gives Cohen's d and Hedges' g
#'   - `"glass"` (also `"control"`) uses the SD of the non-exposed group and gives Glass's
#'     delta
#'   - `"glass_robust"` (also `"control_robust"`) gives Glass's delta with a sampling
#'     variance that allows unequal SDs in the two groups. `smd_var` has no effect then
#' @param max_asymmetry Not used by this function. The asymmetry of the intervals is
#'   checked by \code{\link{convert_df}} (see its \code{max_asymmetry} argument)
#' @param reverse_means If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function converts the 95% CI of each mean into a standard error, with the t
#' distribution on n - 1 degrees of freedom in each group
#' (Cochrane Handbook, section 6.5.2.2). It then computes the effect sizes as
#' [es_from_means_se()]
#' \deqn{SE = \frac{ci\_up - ci\_lo}{2 \times qt(0.975, n - 1)}}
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
#'  \code{required input data} \tab See 'Means and dispersion'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' @export es_from_means_ci
#'
#' @md
#'
#' @examples
#' es_from_means_ci(
#'   n_exp = 55, n_nexp = 55,
#'   mean_exp = 25, mean_ci_lo_exp = 15, mean_ci_up_exp = 35,
#'   mean_nexp = 18, mean_ci_lo_nexp = 12, mean_ci_up_nexp = 24
#' )
es_from_means_ci <- function(mean_exp, mean_ci_lo_exp, mean_ci_up_exp,
                             mean_nexp, mean_ci_lo_nexp, mean_ci_up_nexp,
                             n_exp, n_nexp, smd_to_cor = "viechtbauer",
                             smd_var = "borenstein", smd_denom = "pooled",
                             max_asymmetry = 10,
                             reverse_means,
                             ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mean_exp", "mean_ci_lo_exp", "mean_ci_up_exp", "mean_nexp", "mean_ci_lo_nexp",
                        "mean_ci_up_nexp", "n_exp", "n_nexp"), environment(), "es_from_means_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mean_exp", "mean_ci_lo_exp", "mean_ci_up_exp", "mean_nexp",
                          "mean_ci_lo_nexp", "mean_ci_up_nexp", "n_exp", "n_nexp",
                          "smd_to_cor", "smd_var", "smd_denom", "reverse_means",
                          "ci_level"),
                        environment(), "es_from_means_ci")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  if (missing(reverse_means)) reverse_means <- rep(FALSE, length(mean_exp))
  reverse_means <- .read_flag_argument(reverse_means, "reverse_means", "es_from_means_ci")

  df_exp <- n_exp - 1
  df_nexp <- n_nexp - 1

  # .ci_width(): a transposed interval is the same interval (it used to give a
  # negative SE, which the Glass branch then divided by)
  se_exp <- .ci_width(mean_ci_lo_exp, mean_ci_up_exp) / (2 * qt(p_ci, df_exp))
  se_nexp <- .ci_width(mean_ci_lo_nexp, mean_ci_up_nexp) / (2 * qt(p_ci, df_nexp))

  es <- es_from_means_se(
    n_exp = n_exp, n_nexp = n_nexp,
    mean_exp = mean_exp,
    mean_se_exp = se_exp,
    mean_nexp = mean_nexp, mean_se_nexp = se_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, smd_denom = smd_denom,
    reverse_means = reverse_means
  )

  es$info_used <- "means_ci"

  return(es)
}
