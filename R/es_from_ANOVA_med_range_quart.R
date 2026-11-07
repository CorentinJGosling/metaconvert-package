# Bounds-safe lookup into a Wan (2014) / Hozo (2005) constant table. At index 0 R
# drops the element (and does negative indexing at index < 0), which shortens the
# result vector, so the enclosing ifelse() recycles a constant onto the wrong, valid
# row and corrupts a neighbouring study's SD and effect size. Mapping every
# out-of-range index to NA keeps the result the same length as the input, so each row
# keeps its own constant and an out-of-range row is NA (n <= 1 for the IQR/quartile
# tables, n <= 0 for the range table). This complements the Tier-1 V16 check in
# internal_flags.R, which flags n == 1 rows as invalid (within-group variance undefined).
.wan_table_lookup <- function(tbl, idx) {
  idx <- as.integer(idx)
  idx[!is.na(idx) & (idx < 1L | idx > length(tbl))] <- NA_integer_
  tbl[idx]
}

# Wan et al. (2014) constants: the expected range of n standard normal values (Table 1,
# n = 1..50) and the expected IQR of n = 4Q + 1 of them (Table 2, Q = 1..50).
.wan_range_table <- c(
  0.000, 1.128, 1.693, 2.059, 2.326, 2.534, 2.704,
  2.847, 2.970, 3.078, 3.173, 3.259, 3.336, 3.407,
  3.472, 3.532, 3.588, 3.640, 3.689, 3.735, 3.778,
  3.819, 3.858, 3.895, 3.931, 3.964, 3.997, 4.027,
  4.057, 4.086, 4.113, 4.139, 4.165, 4.189, 4.213,
  4.236, 4.259, 4.280, 4.301, 4.322, 4.341, 4.361,
  4.379, 4.398, 4.415, 4.433, 4.450, 4.466, 4.482,
  4.498
)
.wan_iqr_table <- c(
  0.990, 1.144, 1.206, 1.239, 1.260,
  1.274, 1.284, 1.292, 1.298, 1.303,
  1.307, 1.311, 1.313, 1.316, 1.318,
  1.320, 1.322, 1.323, 1.324, 1.326,
  1.327, 1.328, 1.329, 1.330, 1.330,
  1.331, 1.332, 1.332, 1.333, 1.333,
  1.334, 1.334, 1.335, 1.335, 1.336,
  1.336, 1.336, 1.337, 1.337, 1.337,
  1.338, 1.338, 1.338, 1.338, 1.339,
  1.339, 1.339, 1.339, 1.339, 1.340
)

# The estimator of the recreated MEAN (audit 2026-11-02b, Q1 / A-08, the maintainer's
# decision): "luo" (default) = Luo, Wan, Liu & Tong (2018), weights optimised in n, the
# default of meta::metacont(method.mean = "Luo"); "wan" = the formulas used before, Wan et
# al. (2014) Table 3: (q1 + m + q3)/3, (a + 2 q1 + 2 m + 2 q3 + b)/8 and Hozo et al.'s
# (2005) (a + 2m + b)/4 + (a - 2m + b)/(4n). The SDs (Wan 2014) do not depend on it.
# Case and spaces are folded; anything else is a one-line error naming the argument as
# the caller typed it (convert_df() and pool_arms() call this too, with their own name).
.med_to_mean_values <- function() c("luo", "wan")
.validate_med_to_mean <- function(x, arg_name = "med_to_mean") {
  key <- tolower(gsub("[[:space:]]+", "", as.character(x)))
  bad <- is.na(key) | !key %in% .med_to_mean_values()
  if (length(x) == 0L || any(bad)) {
    shown <- if (length(x) == 0L) "an empty value" else
      paste0("'", paste(unique(as.character(x)[bad]), collapse = "', '"), "'")
    stop(sprintf("'%s' must be \"luo\" or \"wan\", not %s.", arg_name, shown), call. = FALSE)
  }
  key
}

# One arm's mean and SD recreated from its quantiles: the estimators of the three median
# methods below, one arm at a time (SD: Wan et al. 2014; mean: see .validate_med_to_mean()).
# pool_arms() calls them too, at each arm's own sample size, before it pools or splits an
# arm summarised by quantiles: the SD (and the mean) depends on n, so the conversion has to
# come first. `method` may be one value or one per row.
# Quantiles out of order (min <= q1 <= median <= q3 <= max violated by the cells given,
# ties allowed) give no mean and no SD: which value is wrong cannot be told, and an
# estimate from a summary known to be wrong is worse than none (decided by the maintainer,
# 2026-11-05, S1). This covers a negative spread (q3 < q1, max < min: a transposed
# summary; on the five-number route the two spreads are averaged, so a transposed q1/q3
# beside a positive range left a small positive SD about half the time and an inflated d,
# audit 2026-11-02b A-06) and a median outside its quartiles or its range, which before
# gave a mean and SD.
# Row-wise choice between the two mean estimators, and the estimates blanked where the
# cells are out of order, both sized to the longest input (ifelse() would size them to
# `method` or to the test, which can be length 1 beside vector quantiles).
.pick_med_mean <- function(method, wan, luo) {
  k <- max(length(method), length(wan), length(luo))
  ifelse(rep_len(method == "wan", k), rep_len(wan, k), rep_len(luo, k))
}
# TRUE where the cells given (in ascending order of their definition, NA cells skipped)
# decrease somewhere.
.quantiles_unordered <- function(...) {
  cols <- lapply(list(...), as.numeric)
  k <- max(lengths(cols))
  if (k == 0) return(logical(0))
  m <- matrix(unlist(lapply(cols, rep_len, k)), nrow = k)
  apply(m, 1, function(r) {
    r <- r[!is.na(r)]
    length(r) > 1 && is.unsorted(r)
  })
}
.blank_unordered <- function(mean, sd, ...) {
  bad <- .quantiles_unordered(...)
  mean[rep_len(bad, length(mean))] <- NA_real_
  sd[rep_len(bad, length(sd))] <- NA_real_
  list(mean = mean, sd = sd)
}
.mean_sd_from_quarts <- function(q1, med, q3, n, method = "luo") {
  method <- .validate_med_to_mean(method, "method")
  Q <- (n - 1) / 4
  cor <- ifelse(Q <= 50,
    .wan_table_lookup(.wan_iqr_table, ceiling(Q)),
    (2 * qnorm((0.75 * n - 0.125) / (n + 0.25)))
  )
  w <- 0.7 + 0.39 / n
  mean <- .pick_med_mean(method,
    wan = (q1 + med + q3) / 3,
    luo = w * (q1 + q3) / 2 + (1 - w) * med
  )
  .blank_unordered(mean, (q3 - q1) / cor, q1, med, q3)
}
.mean_sd_from_range <- function(min, med, max, n, method = "luo") {
  method <- .validate_med_to_mean(method, "method")
  cor <- ifelse(n <= 50, .wan_table_lookup(.wan_range_table, n), 2 * qnorm((n - 0.375) / (n + 0.25)))
  w <- 4 / (4 + n^0.75)
  mean <- .pick_med_mean(method,
    wan = (min + 2 * med + max) / 4 + (min - 2 * med + max) / (4 * n),
    luo = w * (min + max) / 2 + (1 - w) * med
  )
  .blank_unordered(mean, (max - min) / cor, min, med, max)
}
.mean_sd_from_five <- function(min, q1, med, q3, max, n, method = "luo") {
  method <- .validate_med_to_mean(method, "method")
  cor_m <- ifelse(n <= 50,
    .wan_table_lookup(.wan_range_table, n),
    2 * qnorm((n - 0.375) / (n + 0.25))
  )
  Q <- (n - 1) / 4
  cor_q <- ifelse(Q <= 50,
    .wan_table_lookup(.wan_iqr_table, ceiling(Q)),
    (2 * qnorm((0.75 * n - 0.125) / (n + 0.25)))
  )
  w1 <- 2.2 / (2.2 + n^0.75)
  w2 <- 0.7 - 0.72 / n^0.55
  mean <- .pick_med_mean(method,
    wan = (min + 2 * q1 + 2 * med + 2 * q3 + max) / 8,
    luo = w1 * (min + max) / 2 + w2 * (q1 + q3) / 2 + (1 - w1 - w2) * med
  )
  .blank_unordered(mean, ((max - min) / cor_m + (q3 - q1) / cor_q) / 2,
                   min, q1, med, q3, max)
}

# The mean and SD of one arm from whatever quantiles it carries, trying the estimators in
# the order the default hierarchy tries the median methods (quartiles, then range, then
# the five-number summary) and keeping the first with a finite mean and a positive SD; a
# zero SD is kept only when no estimator gives a positive one (a zero SD in one arm is
# kept by es_from_means_sd(), as by metafor). The returned `method` names the estimator
# used; the argument `method` is the estimator of the mean ("luo" or "wan"). Every cell of
# the arm is read for the ordering, so a minimum above Q1 blocks the quartile estimator
# too (S1, 2026-11-05).
.mean_sd_from_quantiles <- function(min, q1, med, q3, max, n, method = "luo") {
  unordered <- .quantiles_unordered(min, q1, med, q3, max)
  est <- list(med_quarts = .mean_sd_from_quarts(q1, med, q3, n, method = method),
              med_min_max = .mean_sd_from_range(min, med, max, n, method = method),
              med_min_max_quarts = .mean_sd_from_five(min, q1, med, q3, max, n, method = method))
  k <- max(length(min), length(q1), length(med), length(q3), length(max), length(n))
  mean <- sd <- rep(NA_real_, k)
  method <- rep(NA_character_, k)
  for (positive in c(TRUE, FALSE)) {
    for (nm in names(est)) {
      e <- est[[nm]]
      ok <- is.na(mean) & is.finite(e$mean) & is.finite(e$sd) &
        (if (positive) e$sd > 0 else e$sd == 0) & !rep_len(unordered, k)
      ok[is.na(ok)] <- FALSE
      mean[ok] <- e$mean[ok]
      sd[ok] <- e$sd[ok]
      method[ok] <- nm
    }
  }
  list(mean = mean, sd = sd, method = method)
}

#' Convert median and interquartile range of two independent groups into several effect size measures
#'
#' @param q1_exp first quartile of the experimental/exposed group.
#' @param med_exp median value of the experimental/exposed group.
#' @param q3_exp third quartile of the experimental/exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param q1_nexp first quartile of the non-experimental/non-exposed group.
#' @param med_nexp median value of the non-experimental/non-exposed group.
#' @param q3_nexp third quartile of the non-experimental/non-exposed group.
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
#' @param reverse_med a logical value indicating whether the direction of generated effect sizes should be flipped.
#' @param med_to_mean estimator of the means recreated from the medians and quartiles:
#'   `"luo"` (default; Luo et al., 2018) or `"wan"` (Wan et al., 2014). The standard
#'   deviations do not depend on this choice.
#'
#' @details
#' This function first computes a Cohen's d (D), Hedges' g (G) and mean difference (MD)
#' from the medians and interquartile ranges of two independent groups.
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' This function first recreates the means and SDs of the two groups. By default
#' (`med_to_mean = "luo"`), the means are those of Luo et al. (2018), whose weight depends
#' on the group size:
#' \deqn{mean\_exp = w\_exp * \frac{q1\_exp + q3\_exp}{2} + (1 - w\_exp) * med\_exp}
#' \deqn{w\_exp = 0.7 + \frac{0.39}{n\_exp}}
#' and likewise for the non-experimental group. With `med_to_mean = "wan"`, the means are
#' those of Wan et al. (2014):
#' \deqn{mean\_exp = \frac{q1\_exp + med\_exp + q3\_exp}{3}}
#' \deqn{mean\_nexp = \frac{q1\_nexp + med\_nexp + q3\_nexp}{3}}
#' The standard deviations are those of Wan et al. (2014) in both cases:
#' \deqn{mean\_sd\_exp = \frac{q3\_exp - q1\_exp}{2*qnorm(\frac{0.75*n\_exp - 0.125}{n\_exp+0.25})}}
#' \deqn{mean\_sd\_nexp = \frac{q3\_nexp - q1\_nexp}{2*qnorm(\frac{0.75*n\_nexp - 0.125}{n\_nexp+0.25})}}
#'
#' The denominator shown above is a large-sample approximation. When \eqn{Q = (n - 1)/4}
#' is no greater than 50, that is, for group sample sizes up to 201, the tabulated
#' constant of Wan et al. (2014) is used in its place. Wan's Table 2 is indexed by
#' \eqn{Q} and assumes \eqn{n = 4Q + 1}; for any other \eqn{n} the paper gives no rule,
#' and this function (like the \pkg{meta} package) reads the entry at
#' \eqn{\lceil Q \rceil}, i.e. the constant of the next tabulated sample size. That
#' constant is slightly larger than the closed form above, so the recreated SD is
#' smaller at such \eqn{n}: by 8% at \eqn{n = 6}, 3.6% at \eqn{n = 10} and 0.5% at
#' \eqn{n = 20}.
#'
#' A group whose quartiles and median are out of order (the first quartile above the
#' median, or the median above the third quartile) gives no mean and no SD, so no effect
#' size: one of the three values is wrong, and which one cannot be told.
#'
#' From these means and SDs, the function computes MD, D and G with the formulas
#' described in \code{\link{es_from_means_sd}()}.
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d()].
#'
#' @references
#' Luo, D., Wan, X., Liu, J., & Tong, T. (2018). Optimally estimating the sample mean from the sample size, median, mid-range, and/or mid-quartile range. Statistical Methods in Medical Research, 27(6), 1785-1805. https://doi.org/10.1177/0962280216669183
#'
#' Wan, X., Wang, W., Liu, J. et al. Estimating the sample mean and standard deviation from the sample size, median, range and/or interquartile range. BMC Med Res Methodol 14, 135 (2014). https://doi.org/10.1186/1471-2288-14-135
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
#'
#' @export es_from_med_quarts
#'
#' @md
#'
#' @examples
#' es_from_med_quarts(
#'   q1_exp = 1335, med_exp = 1400,
#'   q3_exp = 1765, n_exp = 40,
#'   q1_nexp = 1481, med_nexp = 1625,
#'   q3_nexp = 1800, n_nexp = 40
#' )
es_from_med_quarts <- function(q1_exp, med_exp, q3_exp, n_exp,
                               q1_nexp, med_nexp, q3_nexp, n_nexp,
                               smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_med,
                               med_to_mean = "luo") {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # Every per-row argument is recycled first (length 1 to the row count, any other
  # mismatch an error naming it): a length-2 median beside length-3 quartiles used to be
  # recycled by R with only its generic warning (audit 2026-11-02b MAIN-02).
  .recycle_present_args(c("q1_exp", "med_exp", "q3_exp", "n_exp", "q1_nexp", "med_nexp",
                          "q3_nexp", "n_nexp", "smd_to_cor", "smd_var", "reverse_med",
                          "med_to_mean"),
                        environment(), "es_from_med_quarts")
  med_to_mean <- .validate_med_to_mean(med_to_mean)
  if (missing(reverse_med)) reverse_med <- rep(FALSE, length(q1_exp))
  reverse_med[is.na(reverse_med)] <- FALSE

  a_exp <- .mean_sd_from_quarts(q1_exp, med_exp, q3_exp, n_exp, method = med_to_mean)
  a_nexp <- .mean_sd_from_quarts(q1_nexp, med_nexp, q3_nexp, n_nexp, method = med_to_mean)

  es <- es_from_means_sd(
    mean_exp = a_exp$mean, mean_nexp = a_nexp$mean,
    mean_sd_exp = a_exp$sd, mean_sd_nexp = a_nexp$sd,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_means = reverse_med
  )

  es$info_used <- "med_quarts"

  return(es)
}

#' Convert median, range and interquartile range of two independent groups into several effect size measures
#'
#' @param min_exp minimum value of the experimental/exposed group.
#' @param q1_exp first quartile of the experimental/exposed group.
#' @param med_exp median value of the experimental/exposed group.
#' @param q3_exp third quartile of the experimental/exposed group.
#' @param max_exp maximum value of the experimental/exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param min_nexp minimum value of the non-experimental/non-exposed group.
#' @param q1_nexp first quartile of the non-experimental/non-exposed group.
#' @param med_nexp median value of the non-experimental/non-exposed group.
#' @param q3_nexp third quartile of the non-experimental/non-exposed group.
#' @param max_nexp maximum value of the non-experimental/non-exposed group.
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
#' @param reverse_med a logical value indicating whether the direction of generated effect sizes should be flipped.
#' @param med_to_mean estimator of the means recreated from the five-number summaries:
#'   `"luo"` (default; Luo et al., 2018) or `"wan"` (Wan et al., 2014). The standard
#'   deviations do not depend on this choice.
#'
#' @details
#' This function first computes a Cohen's d (D), Hedges' g (G) and mean difference (MD)
#' from the medians, ranges, and interquartile ranges of two independent groups.
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' This function first recreates the means and SDs of the two groups. By default
#' (`med_to_mean = "luo"`), the means are those of Luo et al. (2018), whose weights depend
#' on the group size:
#' \deqn{mean\_exp = w_1 * \frac{min\_exp + max\_exp}{2} + w_2 * \frac{q1\_exp + q3\_exp}{2} + (1 - w_1 - w_2) * med\_exp}
#' \deqn{w_1 = \frac{2.2}{2.2 + n\_exp^{0.75}}, \quad w_2 = 0.7 - \frac{0.72}{n\_exp^{0.55}}}
#' and likewise for the non-experimental group. With `med_to_mean = "wan"`, the means are
#' those of Wan et al. (2014):
#' \deqn{mean\_exp = \frac{min\_exp + 2*q1\_exp + 2*med\_exp + 2*q3\_exp + max\_exp}{8}}
#' \deqn{mean\_nexp = \frac{min\_nexp + 2*q1\_nexp + 2*med\_nexp + 2*q3\_nexp + max\_nexp}{8}}
#' The standard deviations are those of Wan et al. (2014) in both cases:
#' \deqn{mean\_sd\_exp = \frac{max\_exp - min\_exp}{4*qnorm(\frac{n\_exp-0.375}{n\_exp+0.25})} + \frac{q3\_exp-q1\_exp}{4*qnorm(\frac{0.75*n\_exp-0.125}{n\_exp+0.25})}}
#' \deqn{mean\_sd\_nexp = \frac{max\_nexp - min\_nexp}{4*qnorm(\frac{n\_nexp-0.375}{n\_nexp+0.25})} + \frac{q3\_nexp-q1\_nexp}{4*qnorm(\frac{0.75*n\_nexp-0.125}{n\_nexp+0.25})}}
#'
#' The two normal-quantile factors shown above are large-sample approximations, and each
#' is replaced by a tabulated constant of Wan et al. (2014) at small samples: the range
#' factor for group sample sizes no greater than 50, and the interquartile factor when
#' \eqn{Q = (n - 1)/4} is no greater than 50, that is, for group sample sizes up to 201.
#' The interquartile table assumes \eqn{n = 4Q + 1}; for any other \eqn{n} the entry at
#' \eqn{\lceil Q \rceil} is read (as in the \pkg{meta} package), see
#' \code{\link{es_from_med_quarts}}. A group whose five values are out of order (each of
#' the minimum, first quartile, median, third quartile and maximum should be at least the
#' one before it) gives \code{NA}. A group whose range and interquartile range are both
#' zero has a recreated SD of zero, which enters the pooled SD as such. When both groups
#' are in this case, the pooled SD is zero, and the row gives no standardized effect size
#' and no standard error for the mean difference.
#'
#' From these means and SDs, the function computes MD, D and G with the formulas
#' described in \code{\link{es_from_means_sd}()}.
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d()].
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab \cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab MD + D + G\cr
#'  \tab OR + R + Z \cr
#'  \code{required input data} \tab See 'Median, range and/or IQR'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Luo, D., Wan, X., Liu, J., & Tong, T. (2018). Optimally estimating the sample mean from the sample size, median, mid-range, and/or mid-quartile range. Statistical Methods in Medical Research, 27(6), 1785-1805. https://doi.org/10.1177/0962280216669183
#'
#' Wan, X., Wang, W., Liu, J. et al. Estimating the sample mean and standard deviation from the sample size, median, range and/or interquartile range. BMC Med Res Methodol 14, 135 (2014). https://doi.org/10.1186/1471-2288-14-135
#'
#' @export es_from_med_min_max_quarts
#'
#' @md
#'
#' @examples
#' es_from_med_min_max_quarts(
#'   min_exp = 1102, q1_exp = 1335,
#'   med_exp = 1400, q3_exp = 1765,
#'   max_exp = 1899, n_exp = 40,
#'   min_nexp = 1181, q1_nexp = 1481,
#'   med_nexp = 1625, q3_nexp = 1800,
#'   max_nexp = 1910, n_nexp = 40
#' )
es_from_med_min_max_quarts <- function(q1_exp, med_exp, q3_exp,
                                       min_exp, max_exp, n_exp,
                                       q1_nexp, med_nexp, q3_nexp,
                                       min_nexp, max_nexp, n_nexp,
                                       smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_med,
                                       med_to_mean = "luo") {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # per-row arguments recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("q1_exp", "med_exp", "q3_exp", "min_exp", "max_exp", "n_exp",
                          "q1_nexp", "med_nexp", "q3_nexp", "min_nexp", "max_nexp", "n_nexp",
                          "smd_to_cor", "smd_var", "reverse_med", "med_to_mean"),
                        environment(), "es_from_med_min_max_quarts")
  med_to_mean <- .validate_med_to_mean(med_to_mean)
  if (missing(reverse_med)) reverse_med <- rep(FALSE, length(min_exp))
  reverse_med[is.na(reverse_med)] <- FALSE

  a_exp <- .mean_sd_from_five(min_exp, q1_exp, med_exp, q3_exp, max_exp, n_exp, method = med_to_mean)
  a_nexp <- .mean_sd_from_five(min_nexp, q1_nexp, med_nexp, q3_nexp, max_nexp, n_nexp, method = med_to_mean)

  es <- es_from_means_sd(
    mean_exp = a_exp$mean, mean_nexp = a_nexp$mean,
    mean_sd_exp = a_exp$sd, mean_sd_nexp = a_nexp$sd,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_means = reverse_med
  )

  es$info_used <- "med_min_max_quarts"

  return(es)
}

#' Convert median and range of two independent groups into several effect size measures
#'
#' @param min_exp minimum value of the experimental/exposed group.
#' @param med_exp median value of the experimental/exposed group.
#' @param max_exp maximum value of the experimental/exposed group.
#' @param n_exp number of participants in the experimental/exposed group.
#' @param min_nexp minimum value of the non-experimental/non-exposed group.
#' @param med_nexp median value of the non-experimental/non-exposed group.
#' @param max_nexp maximum value of the non-experimental/non-exposed group.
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
#' @param reverse_med a logical value indicating whether the direction of generated effect sizes should be flipped.
#' @param med_to_mean estimator of the means recreated from the medians and ranges:
#'   `"luo"` (default; Luo et al., 2018) or `"wan"` (the formula of Hozo et al., 2005;
#'   Wan et al., 2014, recommend it without its second term, which is negligible in large
#'   samples). The standard deviations do not depend on this choice.
#'
#' @details
#' This function first computes a Cohen's d (D), Hedges' g (G)
#' and mean difference (MD) from the medians and ranges of two independent groups.
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' This function first recreates the means and SDs of the two groups. By default
#' (`med_to_mean = "luo"`), the means are those of Luo et al. (2018), whose weight depends
#' on the group size:
#' \deqn{mean\_exp = w\_exp * \frac{min\_exp + max\_exp}{2} + (1 - w\_exp) * med\_exp}
#' \deqn{w\_exp = \frac{4}{4 + n\_exp^{0.75}}}
#' and likewise for the non-experimental group. With `med_to_mean = "wan"`, the means are
#' those of Hozo et al. (2005):
#' \deqn{mean\_exp = \frac{min\_exp + 2*med\_exp + max\_exp}{4} + \frac{min\_exp - 2*med\_exp + max\_exp}{4*n\_exp}}
#' \deqn{mean\_nexp = \frac{min\_nexp + 2*med\_nexp + max\_nexp}{4} + \frac{min\_nexp - 2*med\_nexp + max\_nexp}{4*n\_nexp}}
#' The standard deviations are those of Wan et al. (2014) in both cases:
#' \deqn{mean\_sd\_exp = \frac{max\_exp - min\_exp}{2*qnorm((n\_exp-0.375) / (n\_exp+0.25))}}
#' \deqn{mean\_sd\_nexp = \frac{max\_nexp - min\_nexp}{2*qnorm((n\_nexp-0.375) / (n\_nexp+0.25))}}
#'
#' The denominator shown above is a large-sample approximation. For group sample sizes
#' no greater than 50, the tabulated constant of Wan et al. (2014) is used in its place.
#'
#' A group whose minimum, median and maximum are out of order gives no mean and no SD, so
#' no effect size.
#'
#' From these means and SDs, the function computes MD, D and G with the formulas
#' described in \code{\link{es_from_means_sd}()}.
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d()].
#'
#' The authors of the Cochrane Handbook stated
#' "As a general rule, we recommend that ranges should not be used
#' to estimate SDs." (see section 6.5.2.6).
#' It is thus a good practice to explore the consequences of
#' the use of this conversion in sensitivity analyses.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab \cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab MD + D + G\cr
#'  \tab OR + R + Z \cr
#'  \code{required input data} \tab See 'Median, range and/or IQR'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Luo, D., Wan, X., Liu, J., & Tong, T. (2018). Optimally estimating the sample mean from the sample size, median, mid-range, and/or mid-quartile range. Statistical Methods in Medical Research, 27(6), 1785-1805. https://doi.org/10.1177/0962280216669183
#'
#' Hozo, S. P., Djulbegovic, B., & Hozo, I. (2005). Estimating the mean and variance from the median, range, and the size of a sample. BMC Medical Research Methodology, 5, 13. https://doi.org/10.1186/1471-2288-5-13
#'
#' Wan, X., Wang, W., Liu, J. et al. Estimating the sample mean and standard deviation from the sample size, median, range and/or interquartile range. BMC Med Res Methodol 14, 135 (2014). https://doi.org/10.1186/1471-2288-14-135
#'
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' @export es_from_med_min_max
#'
#' @md
#'
#' @examples
#' es_from_med_min_max(
#'   min_exp = 1335, med_exp = 1400,
#'   max_nexp = 1765, n_exp = 40,
#'   min_nexp = 1481, med_nexp = 1625,
#'   max_exp = 1800, n_nexp = 40
#' )
es_from_med_min_max <- function(min_exp, med_exp, max_exp, n_exp,
                                min_nexp, med_nexp, max_nexp, n_nexp,
                                smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_med,
                                med_to_mean = "luo") {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # per-row arguments recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("min_exp", "med_exp", "max_exp", "n_exp", "min_nexp", "med_nexp",
                          "max_nexp", "n_nexp", "smd_to_cor", "smd_var", "reverse_med",
                          "med_to_mean"),
                        environment(), "es_from_med_min_max")
  med_to_mean <- .validate_med_to_mean(med_to_mean)
  if (missing(reverse_med)) reverse_med <- rep(FALSE, length(min_exp))
  reverse_med[is.na(reverse_med)] <- FALSE

  a_exp <- .mean_sd_from_range(min_exp, med_exp, max_exp, n_exp, method = med_to_mean)
  a_nexp <- .mean_sd_from_range(min_nexp, med_nexp, max_nexp, n_nexp, method = med_to_mean)

  es <- es_from_means_sd(
    mean_exp = a_exp$mean, mean_nexp = a_nexp$mean,
    mean_sd_exp = a_exp$sd, mean_sd_nexp = a_nexp$sd,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_means = reverse_med
  )

  es$info_used <- "med_min_max"

  return(es)
}
