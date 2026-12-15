################# MANN-WHITNEY TEST OF TWO GROUPS ##############
# The z, the U and the two-sided p-value of a Mann-Whitney test (the Wilcoxon rank-sum test of
# two independent groups), and the z, the U and the two-sided p-value of such a test on the
# changes of the two groups. Six routes, decided by the maintainer on 2026-11-25
# (audit/2026-11-25-mann-whitney/DECISIONS.md) and, for the U and the p-value of the changes, on
# 2026-12-01 (audit/2026-12-01-change-d/DECISIONS.md).
#
# No arithmetic of their own: the statistic is brought to |z| (the U by the normal approximation
# of Siegel 1956, eq. 6.8, without the corrections for ties and for continuity; the p-value by
# the normal quantile), then to the correlation r = |z| / sqrt(N) of Fritz et al. (2012), which
# es_from_pt_bis_r() reads as a point-biserial correlation (McGrath & Meyer 2006, note 4). The
# statistic of the changes goes, as the t that this r gives on N - 2 degrees of freedom, to
# es_from_student_t_change(). The |z| is read by one function (.mann_whitney_read_z()) for the
# six routes. The variances, the intervals, their quantile (interface I-A6) and
# the guards are those of these routes by construction. No route gives a mean difference: a
# statistic of ranks carries no unit of the score.
#
# Direction (decision 3): the sign of a printed z depends on the software and on the order of the
# groups, and the U printed is often the smaller of the two, so the effect sizes are positive and
# the reverse_* column of the route alone reverses them, as es_from_anova_f() does.
#
# This file holds its own helpers on purpose: internal_guards.R and
# internal_multiple_formulas.R are in the provenance of the simulation aggregates.

#' The six routes of this file, as their rows' info_used
#'
#' Read by the checks after the computation: the routes of a rank test are compared with no other
#' route but for their direction when the test is significant (decision 6 c).
#' @noRd
.mann_whitney_routes <- function() {
  c("mann_whitney_z", "mann_whitney_u", "mann_whitney_pval", .mann_whitney_change_routes())
}

#' The three routes of a Mann-Whitney test of the changes of two groups, read as the t of the
#' changes they give (es_from_student_t_change(), pre_post_to_smd and the pre-post correlation)
#' @noRd
.mann_whitney_change_routes <- function() {
  c("mann_whitney_z_change", "mann_whitney_u_change", "mann_whitney_pval_change")
}

#' The statistic column each route reads (the route's name)
#' @noRd
.mann_whitney_stat_cols <- function() .mann_whitney_routes()

#' The measures the six routes give, as convert_df() stores them (the columns of their
#' output: d, g, the correlations and the log odds ratio, no md)
#' @noRd
.mann_whitney_measures <- function() c("d", "g", "r", "z", "logor")

#' The two largest |z| a Mann-Whitney test of two groups reaches by its normal approximation
#'
#' `no_ties`, sqrt(3 n_exp n_nexp / (N + 1)): the |z| of U = 0 (complete separation) without tied
#' scores. `max`, sqrt(N - 1): the |z| corrected for ties is sqrt(N - 1) times the correlation
#' between the group and the ranks, so no z without the continuity correction exceeds it, ties
#' included (audit/2026-11-25-mann-whitney/PLAN.md, section 1). NA without two groups of 1 or more.
#' One function, read by the routes and by the input checks (decision 7).
#' @noRd
.mann_whitney_z_bounds <- function(n_exp, n_nexp) {
  ok <- is.finite(n_exp) & is.finite(n_nexp) & n_exp >= 1 & n_nexp >= 1
  N <- n_exp + n_nexp
  list(no_ties = ifelse(ok, sqrt(3 * n_exp * n_nexp / (N + 1)), NA_real_),
       max = ifelse(ok, sqrt(N - 1), NA_real_))
}

#' |z| of a Mann-Whitney statistic, and the smallest |z| its printing allows
#'
#' `kind` "z": |z|; "u": |U - n_exp n_nexp / 2| / sqrt(n_exp n_nexp (N + 1) / 12) (Siegel 1956,
#' eq. 6.8), U and n_exp n_nexp - U giving the same |z|, NA for a U below 0 or above
#' n_exp n_nexp; "p": qnorm(p / 2, lower.tail = FALSE), NA for p <= 0 or p > 1 (p = 1 gives 0).
#' `low` is the |z| at the end of the rounding of the printed value nearer to 0 (half a unit of
#' its last decimal, .print_pad(), for a z; half a unit of its last significant digit,
#' .mann_whitney_p_pad(), for a p-value), read against the bounds, so that a value at a bound to
#' its printed decimals is not refused.
#' @return list(z, low), numeric vectors
#' @noRd
.mann_whitney_abs_z <- function(stat, kind, n_exp, n_nexp) {
  s <- suppressWarnings(as.numeric(stat))
  s[!is.finite(s)] <- NA_real_
  n <- length(s)
  if (identical(kind, "z")) {
    z <- abs(s)
    low <- pmax(0, z - .print_pad(s))
  } else if (identical(kind, "u")) {
    m <- n_exp * n_nexp
    sig <- sqrt(n_exp * n_nexp * (n_exp + n_nexp + 1) / 12)
    ok <- is.finite(s) & is.finite(m) & s >= 0 & s <= m & is.finite(sig) & sig > 0
    z <- ifelse(ok, abs(s - m / 2) / sig, NA_real_)
    low <- z
  } else {
    p <- .pval_or_na(s, se_from_ratio = FALSE)
    z <- suppressWarnings(stats::qnorm(p / 2, lower.tail = FALSE))
    # the rounding of the printed p-value is read on its significant digits: .print_pad() reads
    # at most 10 decimals, so below 1e-10 it left |z| near 6.5 whatever the p-value, and a
    # p-value beyond sqrt(N - 1) kept its estimate (yB-01 of the verification of the change-t and
    # Mann-Whitney batches, 2026-11-29)
    p_hi <- pmin(1, p + .mann_whitney_p_pad(p))
    low <- suppressWarnings(stats::qnorm(p_hi / 2, lower.tail = FALSE))
  }
  list(z = as.numeric(rep_len(z, n)), low = as.numeric(rep_len(low, n)))
}

#' Where a |z| sits against the bounds of .mann_whitney_z_bounds(), read at the end of its
#' rounding nearer to 0: "above_max" (beyond sqrt(N - 1)), "above_no_ties" (beyond the |z| of
#' complete separation without ties) or NA
#' @noRd
.mann_whitney_z_zone <- function(low, n_exp, n_nexp) {
  b <- .mann_whitney_z_bounds(n_exp, n_nexp)
  tol <- 1e-9
  ifelse(is.finite(low) & is.finite(b$max) & low > b$max * (1 + tol), "above_max",
         ifelse(is.finite(low) & is.finite(b$no_ties) & low > b$no_ties * (1 + tol),
                "above_no_ties", NA_character_))
}

#' The largest group for which an exact p-value is read through the exact distribution of U
#'
#' Software computes an exact p-value for small groups only (wilcox.test() of R below 50 per
#' group), and up to 100 per group the normal reading of an exact p-value gives a z within 4% of
#' the z of its U, even at p = 1e-12 (audit/2026-11-25-mann-whitney/mesure_06_pval_exact.txt).
#' The exact distribution costs 0.08 s per pair of sizes at 100 and 100, 16 s at 300 and 300.
#' @noRd
.mann_whitney_exact_max_n <- 100

#' Half a unit of the last significant digit of a stored p-value
#'
#' An exact p-value can be far smaller than 1e-10 (2 / choose(60, 30) = 1.7e-17), and the pad of
#' .print_pad() reads at most 10 decimals (.count_decimals()), so below 1e-9 it is wider than the
#' p-value itself and a p-value of 1e-30 at 40 and 60 was read within the rounding of the smallest
#' exact one, 1.5e-28. The significant digits of the stored value give the same pad as its
#' decimals above 1e-9 (0.00016: 5e-06) and the right one below.
#' @noRd
.mann_whitney_p_pad <- function(p) {
  vapply(p, function(v) {
    if (!is.finite(v) || v <= 0) return(NA_real_)
    k <- 1L
    while (k < 15L && abs(signif(v, k) - v) > 1e-12 * v) k <- k + 1L
    0.5 * 10^(floor(log10(v)) - k + 1)
  }, numeric(1))
}

#' The U an exact two-sided p-value of a Mann-Whitney test gives back
#'
#' Question 7 of the batch, the maintainer's answer of 2026-11-29 (option B): an exact p-value,
#' from the exact distribution of U without tied scores (the default of wilcox.test() of R below
#' 50 per group, the "Exact Sig." of SPSS), is lighter-tailed than the normal approximation near a
#' complete separation of the groups, so read through the normal quantile it gives a z too large
#' (5.34 for 2.90 at 8 and 8, U = 0). Here the p-value is placed on the exact distribution,
#' 2 P(U <= u) (stats::pwilcox()). A value of that distribution within the rounding of the printed
#' p-value (.mann_whitney_p_pad()) gives its U, the nearest on the log scale when several do; otherwise the
#' U is interpolated between its two neighbours on the log scale (a p-value computed with tied
#' scores, U then a half-integer). One function, read by the route and by the input check
#' (decision 7: one function for a bound).
#' @return list(u, status): `u` the U (NA where not read), `status` "ok", "below_min" (the
#'   p-value, at the end of its rounding farther from 0, is below 2 / choose(N, n_exp), the
#'   smallest exact p-value of two such groups), "not_read" (a group above
#'   .mann_whitney_exact_max_n or not a whole number: the p-value is read through the normal
#'   approximation) or NA (no usable p-value or sizes)
#' @noRd
.mann_whitney_exact_u <- function(p, n_exp, n_nexp) {
  n <- length(p)
  p <- .pval_or_na(suppressWarnings(as.numeric(p)), se_from_ratio = FALSE)
  n_exp <- rep_len(suppressWarnings(as.numeric(n_exp)), n)
  n_nexp <- rep_len(suppressWarnings(as.numeric(n_nexp)), n)
  u <- rep(NA_real_, n)
  status <- rep(NA_character_, n)
  ok <- is.finite(p) & is.finite(n_exp) & is.finite(n_nexp) & n_exp >= 1 & n_nexp >= 1
  whole <- ok & abs(n_exp - round(n_exp)) < 1e-8 & abs(n_nexp - round(n_nexp)) < 1e-8
  small <- whole & n_exp <= .mann_whitney_exact_max_n & n_nexp <= .mann_whitney_exact_max_n
  status[ok & !small] <- "not_read"
  if (!any(small)) return(list(u = u, status = status))
  pad <- .mann_whitney_p_pad(p)
  key <- paste(round(n_exp), round(n_nexp))
  for (kk in unique(key[small])) {
    rows <- which(small & key == kk)
    m <- round(n_exp[rows[1]]); k <- round(n_nexp[rows[1]])
    us <- 0:floor(m * k / 2)
    pe <- pmin(1, 2 * stats::pwilcox(us, m, k))
    # the grid up to the first U whose two-sided p-value is 1: strictly increasing there
    last <- if (any(pe >= 1)) which(pe >= 1)[1] else length(pe)
    lx <- log(pe[seq_len(last)]); uy <- us[seq_len(last)]
    for (i in rows) {
      if (p[i] + pad[i] < pe[1]) { status[i] <- "below_min"; next }
      status[i] <- "ok"
      # a value of the exact distribution within the rounding of the printed p-value: its U (the
      # nearest on the log scale); otherwise the U interpolated between the two neighbours
      near <- which(pe >= p[i] - pad[i] & pe <= p[i] + pad[i])
      u[i] <- if (length(near)) us[near[which.min(abs(log(pe[near]) - log(p[i])))]] else
        if (p[i] >= 1) m * k / 2 else
        stats::approx(lx, uy, xout = log(p[i]), rule = 2, ties = "ordered")$y
    }
  }
  list(u = u, status = status)
}

#' A Mann-Whitney test significant at 5%: |z| of 1.96 or more (a U or a p-value giving such a z)
#'
#' One function for the condition of the two checks of direction (decisions 3 and 6 c): the input
#' check of the medians against the route, and the opposition of a route of ranks to another
#' route by the checks after the computation.
#' @param abs_z the |z| the route read (attr "abs_z" of its output)
#' @noRd
.mann_whitney_significant <- function(abs_z) {
  z <- suppressWarnings(as.numeric(abs_z))
  is.finite(z) & z >= stats::qnorm(0.975) * (1 - 1e-9)
}

#' The input check of the direction of a rank test (decision 3 of the maintainer, 2026-11-25)
#'
#' The effect size of a rank test is positive unless its reverse_* column says otherwise, so a
#' forgotten reverse_* gives the wrong sign with nothing else to show it. Where the test is
#' significant at 5% (.mann_whitney_significant(), on the |z| the route read), the medians of the
#' two groups that go the other way are named, read in the direction reverse_med gives them. The
#' means and the mean changes are not read (yG-05 of the verification of 2026-11-29, decided by the
#' maintainer on 2026-12-01): when the two groups differ in shape, the means and the ranks go two
#' ways on correct data, and at a test significant at 1% the means still named 1.4% to 9.8% of
#' correct rows from 50 to 500 per group, a lognormal group against a normal one
#' (audit/2026-11-30-v202/lot2/02_yG05_means_1pct_new.txt). So the z of the changes, beside which
#' no median of the changes is entered, has no such check. Read on what the routes returned (their
#' d and attr "abs_z"), never on a copy of their conditions.
#' @param frames the route frames of the hierarchy (the routes of a rank test among them)
#' @param x the data the routes read
#' @param measure the measure as convert_df() stores it
#' @return data.frame(row, note)
#' @noRd
.mann_whitney_sign_notes <- function(frames, x, measure) {
  out <- data.frame(row = integer(0), note = character(0), stringsAsFactors = FALSE)
  if (!length(measure) || !measure %in% .mann_whitney_measures() || !length(frames)) return(out)
  n <- nrow(x)
  num <- function(cc) if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
  fmt <- function(v) format(signif(v, 7), trim = TRUE, scientific = FALSE)
  # The difference is read in the direction the row gives it: reverse_med reverses the medians as it
  # reverses their own routes (lot 2 of 2.0.2, yG-01 of the verification of 2026-11-29: a review whose
  # low scores are better, with reverse_med = TRUE on its medians, had every correct significant row
  # named)
  rev_med <- if ("reverse_med" %in% names(x)) x[["reverse_med"]] %in% TRUE else rep(FALSE, n)
  a <- num("med_exp"); b <- num("med_nexp")
  gap <- ifelse(is.finite(a) & is.finite(b), a - b, NA_real_)
  gap_o <- ifelse(rev_med, -gap, gap)
  src <- paste0("'med_exp' - 'med_nexp'", "%s", ifelse(rev_med, ", read with 'reverse_med' = TRUE", ""))
  for (fr in frames) {
    m <- .frame_method(fr)
    # the routes of the endpoint comparison (the routes of the changes have no median beside them)
    if (is.na(m) || !m %in% setdiff(.mann_whitney_routes(), .mann_whitney_change_routes()) ||
        nrow(fr) != n) next
    az <- attr(fr, "abs_z")
    if (length(az) != n) next
    d <- suppressWarnings(as.numeric(fr$d))
    sig <- .mann_whitney_significant(az) & is.finite(d) & d != 0
    for (i in which(sig & is.finite(gap_o) & gap_o != 0 & sign(gap_o) != sign(d))) {
      out[nrow(out) + 1L, ] <- list(i, sprintf(paste0(
        "[UNUSUAL] Direction of '%s': the effect size is %s while %s, and the test is ",
        "significant (|z| = %.2f). The sign of a rank test is read from 'reverse_%s' alone: ",
        "check it, unless the two groups differ in shape, as skewed or zero-inflated scores can"),
        m, if (d[i] > 0) "positive" else "negative",
        sprintf(src[i], paste0(" = ", fmt(gap[i]))), az[i], m))
    }
  }
  out
}

#' The |z| a route of a rank test reads from its statistic, on the six routes
#'
#' The z as entered, the U by the normal approximation (Siegel 1956, eq. 6.8) and the p-value by
#' the normal quantile (.mann_whitney_abs_z()), an exact p-value through the exact distribution of
#' U (.mann_whitney_exact_u()). Beyond sqrt(N - 1) at the end of the rounding of its printing no
#' test of these two groups gives the statistic: NA. Within that rounding a |z| above the bound is
#' read at the bound. One function, read by the routes of the endpoint comparison and by those of
#' the changes (2026-12-01: it was written out in the worker of the first, and the z of the changes
#' repeated it).
#' @param exact NULL, or a logical vector: TRUE where a p-value is exact
#' @noRd
.mann_whitney_read_z <- function(stat, kind, n_exp, n_nexp, exact = NULL) {
  n_row <- length(stat)
  az <- .mann_whitney_abs_z(stat, kind, n_exp, n_nexp)
  if (identical(kind, "p") && !is.null(exact)) {
    # an exact p-value (mann_whitney_pval_exact = TRUE) is read through the exact distribution of
    # U: the U it gives back is then read as the U route reads it (Siegel 1956, eq. 6.8), whose
    # |z| never exceeds that of complete separation. Below the smallest exact p-value of the two
    # groups no U gives it: no estimate. Above .mann_whitney_exact_max_n per group the normal
    # reading stays (question 7 of the batch, 2026-11-29)
    ex_rows <- which(as.logical(rep_len(exact, n_row)) %in% TRUE)
    if (length(ex_rows)) {
      ex <- .mann_whitney_exact_u(stat[ex_rows], n_exp[ex_rows], n_nexp[ex_rows])
      zu <- .mann_whitney_abs_z(ex$u, "u", n_exp[ex_rows], n_nexp[ex_rows])$z
      read <- ex$status %in% c("ok", "below_min")
      az$z[ex_rows[read]] <- ifelse(ex$status[read] == "ok", zu[read], NA_real_)
      az$low[ex_rows[read]] <- az$z[ex_rows[read]]
    }
  }
  zone <- .mann_whitney_z_zone(az$low, n_exp, n_nexp)
  b <- .mann_whitney_z_bounds(n_exp, n_nexp)
  ifelse(zone %in% "above_max", NA_real_, pmin(az$z, b$max))
}

#' Worker of the three routes of the endpoint comparison
#' @noRd
.mann_whitney_worker <- function(stat, kind, n_exp, n_nexp, smd_to_cor, smd_var, reverse, info,
                                 exact = NULL) {
  n_row <- length(stat)
  if (is.null(n_exp)) n_exp <- rep(NA_real_, n_row)
  if (is.null(n_nexp)) n_nexp <- rep(NA_real_, n_row)
  # a flag given as text is read as convert_df() reads its cell (yC-01, 2026-11-29)
  reverse <- if (is.null(reverse)) rep(FALSE, n_row) else
    .read_flag_argument(reverse, paste0("reverse_", info), paste0("es_from_", info))
  abs_z <- .mann_whitney_read_z(stat, kind, n_exp, n_nexp, exact)
  N <- n_exp + n_nexp
  r <- abs_z / sqrt(N)
  r[!is.finite(r)] <- NA_real_
  es <- es_from_pt_bis_r(pt_bis_r = r, n_exp = n_exp, n_nexp = n_nexp,
                         smd_to_cor = smd_to_cor, smd_var = smd_var,
                         reverse_pt_bis_r = reverse)
  es$info_used <- info
  # the |z| each row was read with (NA where the route gives no estimate), for the checks of
  # direction (.mann_whitney_significant()), read by convert_df(), never recomputed there
  abs_z[!is.finite(suppressWarnings(as.numeric(es$d)))] <- NA_real_
  attr(es, "abs_z") <- abs_z
  es
}

#' Convert the z of a Mann-Whitney test
#'
#' @param mann_whitney_z z statistic of a Mann-Whitney test (also called the Wilcoxon rank-sum
#'   test) that compares the two groups. Its sign is ignored (see Details)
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
#' @param reverse_mann_whitney_z If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function reads the z statistic of a Mann-Whitney test. It returns a Cohen's d (D) and a
#' Hedges' g (G), and the odds ratio (OR) and the correlations (R, Z) are converted from the
#' Cohen's d as in [es_from_cohen_d()].
#'
#' ## From the z to the Cohen's d
#' The z gives a correlation between the group and the ranks of the scores (Fritz et al., 2012),
#' with N the total number of participants
#' \deqn{r = \frac{|mann\_whitney\_z|}{\sqrt{N}}}
#'
#' This correlation is converted into a Cohen's d as a point-biserial correlation (McGrath and
#' Meyer, 2006), as in [es_from_pt_bis_r()]. The standard error is that of a Cohen's d of two
#' groups (Borenstein et al., 2009).
#'
#' ## What the effect size estimates
#' The Cohen's d of the ranks equals the Cohen's d of the scores only when the scores are normal
#' in both groups. It is too large when the scores are skewed or have heavy tails, because the
#' ranks are not moved by the extreme scores that widen the SD.
#'
#' It is too small for a large effect when the two groups differ much in size, and slightly too
#' small when many scores are tied and the z was not corrected for ties. A Mann-Whitney test is
#' often reported because the scores are not normal, so this effect size is best kept for a
#' sensitivity analysis.
#'
#' A z above \eqn{\sqrt{N - 1}} cannot come from such a test, and gives no effect size
#'
#' ## Direction of the effect
#' The sign of a printed z depends on the software and on the order of the groups, so the
#' function ignores it. The effect sizes are positive, and `reverse_mann_whitney_z` gives them
#' their sign.
#'
#' Set `reverse_mann_whitney_z` to `TRUE` when the effect size must be negative. By default this is
#' when the non-exposed group has the higher scores, as the medians or the text of the study show.
#'
#' In a review that reverses its effect sizes with `reverse_means` or `reverse_med`, this is when
#' the exposed group has the higher scores
#'
#' @references
#' Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R. (2009). Introduction to meta-analysis. Wiley. https://doi.org/10.1002/9780470743386
#'
#' Fritz, C. O., Morris, P. E., & Richler, J. J. (2012). Effect size estimates: Current use, calculations, and interpretation. Journal of Experimental Psychology: General, 141(1), 2-18. https://doi.org/10.1037/a0024338
#'
#' McGrath, R. E., & Meyer, G. J. (2006). When effect sizes disagree: The case of r and d. Psychological Methods, 11(4), 386-401. https://doi.org/10.1037/1082-989X.11.4.386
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
#'  \code{required input data} \tab See 'Two groups: Mann-Whitney test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mann_whitney_z
#'
#' @md
#'
#' @examples
#' # the exposed group has the lower scores
#' es_from_mann_whitney_z(
#'   mann_whitney_z = -2.2, n_exp = 7, n_nexp = 5,
#'   reverse_mann_whitney_z = TRUE
#' )
es_from_mann_whitney_z <- function(mann_whitney_z, n_exp, n_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                   reverse_mann_whitney_z) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mann_whitney_z", "n_exp", "n_nexp"), environment(), "es_from_mann_whitney_z")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mann_whitney_z", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                          "reverse_mann_whitney_z"),
                        environment(), "es_from_mann_whitney_z")
  .mann_whitney_worker(
    stat = mann_whitney_z, kind = "z",
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var,
    reverse = if (missing(reverse_mann_whitney_z)) NULL else reverse_mann_whitney_z,
    info = "mann_whitney_z")
}

#' Convert the U statistic of a Mann-Whitney test
#'
#' @param mann_whitney_u U statistic of a Mann-Whitney test that compares the two groups. It counts
#'   the pairs in which a participant of one group has the higher score, and it is not the Wilcoxon
#'   W printed by SPSS (see Details)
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
#' @param reverse_mann_whitney_u If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the U statistic into a z statistic by the normal approximation of the
#' test (Siegel, 1956), then computes the effect sizes as [es_from_mann_whitney_z()]
#' \deqn{z = \frac{mann\_whitney\_u - n\_exp \times n\_nexp / 2}{\sqrt{n\_exp \times n\_nexp \times (n\_exp + n\_nexp + 1) / 12}}}
#'
#' A U and \eqn{n\_exp \times n\_nexp - U} give the same effect size, so either of the two U of a
#' test can be entered.
#'
#' The z is corrected neither for tied scores nor for continuity. Without the correction for ties,
#' it is slightly smaller than the z of a test corrected for them.
#'
#' ## U, not a sum of ranks
#' The Wilcoxon W printed by SPSS is the sum of the ranks of one group, not the U. SPSS sums the
#' ranks of the smaller group (or of the group named last when the two groups have the same size).
#'
#' The U of that group, with n its number of participants, is
#' \deqn{U = W - \frac{n (n + 1)}{2}}
#'
#' The W printed by `wilcox.test()` in R is the U. A U above \eqn{n\_exp \times n\_nexp} cannot
#' come from two groups of these sizes, and gives no effect size (the input checks of
#' [convert_df()] flag it as a probable W).
#'
#' A W below \eqn{n\_exp \times n\_nexp} is taken as a U. The input checks of [convert_df()] flag
#' it only when the z or the p-value of the same test is entered too and the W gives the larger z.
#'
#' A W entered alone gives a wrong effect size, without a note. A W that gives a smaller z than the
#' z or the p-value entered beside it is not flagged either.
#'
#' ## Direction of the effect
#' The U does not say which group has the higher scores. The effect sizes are positive, and
#' `reverse_mann_whitney_u` gives them their sign (see [es_from_mann_whitney_z()]).
#'
#' @references
#' Siegel, S. (1956). Nonparametric statistics for the behavioral sciences. McGraw-Hill.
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
#'  \code{required input data} \tab See 'Two groups: Mann-Whitney test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mann_whitney_u
#'
#' @md
#'
#' @examples
#' es_from_mann_whitney_u(mann_whitney_u = 6, n_exp = 7, n_nexp = 5)
es_from_mann_whitney_u <- function(mann_whitney_u, n_exp, n_nexp,
                                   smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                   reverse_mann_whitney_u) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mann_whitney_u", "n_exp", "n_nexp"), environment(), "es_from_mann_whitney_u")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mann_whitney_u", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                          "reverse_mann_whitney_u"),
                        environment(), "es_from_mann_whitney_u")
  .mann_whitney_worker(
    stat = mann_whitney_u, kind = "u",
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var,
    reverse = if (missing(reverse_mann_whitney_u)) NULL else reverse_mann_whitney_u,
    info = "mann_whitney_u")
}

#' Convert the p-value of a Mann-Whitney test
#'
#' @param mann_whitney_pval Two-sided p-value of a Mann-Whitney test that compares the two
#'   groups. A one-sided p-value must first be multiplied by 2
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
#' @param mann_whitney_pval_exact If `TRUE`, the p-value is an exact p-value, computed from the
#'   exact distribution of U rather than from its normal approximation (see Details). With `FALSE`
#'   or a missing value, the p-value is taken as that of the normal approximation
#' @param reverse_mann_whitney_pval If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the two-sided p-value into a z statistic, then computes the effect sizes
#' as [es_from_mann_whitney_z()]
#' \deqn{z = qnorm(\frac{mann\_whitney\_pval}{2}, lower.tail = FALSE)}
#'
#' ## Exact p-values
#' With small groups a study may report the exact p-value of the test rather than that of its
#' normal approximation. The function `wilcox.test()` of R does so by default below 50
#' participants per group, and SPSS prints it as "Exact Sig."
#'
#' The two are close in most cases. Near a complete separation of the groups, the exact p-value is
#' much smaller, and converted through the normal distribution it gives a z that is too large.
#'
#' With `mann_whitney_pval_exact = TRUE`, the p-value is placed on the exact distribution of U
#' without tied scores, and the U found there is converted as in [es_from_mann_whitney_u()].
#'
#' The U is that of the p-value of this distribution that matches the printed p-value to its last
#' printed digit. A p-value computed with tied scores can fall between two p-values of the
#' distribution, and the U is then interpolated between them.
#'
#' A p-value below the smallest exact p-value of the two groups cannot come from such a test, and
#' gives no effect size
#'
#' Above 100 participants in a group, the exact distribution is not used. The exact p-value is
#' then close to its normal approximation.
#'
#' Without `mann_whitney_pval_exact`, a z above \eqn{\sqrt{N - 1}} cannot come from the normal
#' approximation, so such a p-value gives no effect size. A z between the largest z without tied
#' scores and \eqn{\sqrt{N - 1}} gives an effect size that is probably too large, and the input
#' checks of [convert_df()] flag it.
#'
#' ## Direction of the effect
#' The p-value has no direction. The effect sizes are positive, and `reverse_mann_whitney_pval`
#' gives them their sign (see [es_from_mann_whitney_z()]).
#'
#' @references
#' Fritz, C. O., Morris, P. E., & Richler, J. J. (2012). Effect size estimates: Current use, calculations, and interpretation. Journal of Experimental Psychology: General, 141(1), 2-18. https://doi.org/10.1037/a0024338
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
#'  \code{required input data} \tab See 'Two groups: Mann-Whitney test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mann_whitney_pval
#'
#' @md
#'
#' @examples
#' es_from_mann_whitney_pval(mann_whitney_pval = 0.028, n_exp = 7, n_nexp = 5)
#'
#' # an exact p-value of a complete separation of two groups of 8 (U = 0)
#' es_from_mann_whitney_pval(
#'   mann_whitney_pval = 0.00016, n_exp = 8, n_nexp = 8,
#'   mann_whitney_pval_exact = TRUE
#' )
es_from_mann_whitney_pval <- function(mann_whitney_pval, n_exp, n_nexp,
                                      smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                      mann_whitney_pval_exact, reverse_mann_whitney_pval) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mann_whitney_pval", "n_exp", "n_nexp"), environment(), "es_from_mann_whitney_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before the p-value is inverted (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("mann_whitney_pval", "n_exp", "n_nexp", "smd_to_cor", "smd_var",
                          "reverse_mann_whitney_pval", "mann_whitney_pval_exact"),
                        environment(), "es_from_mann_whitney_pval")
  exact <- NULL
  if (!missing(mann_whitney_pval_exact) && !is.null(mann_whitney_pval_exact)) {
    exact <- .read_flag_argument(mann_whitney_pval_exact, "mann_whitney_pval_exact",
                                 "es_from_mann_whitney_pval")
    exact[is.na(exact)] <- FALSE
  }
  .mann_whitney_worker(
    stat = mann_whitney_pval, kind = "p",
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var,
    reverse = if (missing(reverse_mann_whitney_pval)) NULL else reverse_mann_whitney_pval,
    info = "mann_whitney_pval", exact = exact)
}

#' Convert the z of a Mann-Whitney test of the changes
#'
#' @param mann_whitney_z_change z statistic of a Mann-Whitney test that compares the changes
#'   from baseline of the two groups. Its sign is ignored (see Details)
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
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
#' @param reverse_mann_whitney_z_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function reads the z statistic of a Mann-Whitney test that compares the changes from
#' baseline to follow-up of two independent groups. The z gives a correlation as in
#' [es_from_mann_whitney_z()], and this correlation gives the Student's t statistic of the
#' changes, with N the total number of participants
#' \deqn{r = \frac{|mann\_whitney\_z\_change|}{\sqrt{N}} \qquad t = \frac{r \sqrt{N - 2}}{\sqrt{1 - r^2}}}
#'
#' The effect sizes are then computed from this t as [es_from_student_t_change()] does, on the SD
#' of the change (`"morris_dz"`) or on the raw-score metric with the pre-post correlation
#' (`"cooper"`). No mean difference is returned, because a statistic of ranks has no unit.
#'
#' The effect size is that of the ranks of the changes. It equals that of the changes only when they
#' are normal in both groups (see [es_from_mann_whitney_z()]).
#'
#' ## Direction of the effect
#' The function ignores the sign of a printed z. The effect sizes are positive, and
#' `reverse_mann_whitney_z_change` gives them their sign.
#'
#' Set `reverse_mann_whitney_z_change` to `TRUE` when the effect size must be negative. By default
#' this is when the non-exposed group has the larger changes, post minus pre, as its mean or median
#' change shows.
#'
#' In a review that reverses its effect sizes with `reverse_mean_change`, this is when the exposed
#' group has the larger changes. When the score falls in both groups, the group with the smaller
#' fall has the larger change.
#'
#' @references
#' Fritz, C. O., Morris, P. E., & Richler, J. J. (2012). Effect size estimates: Current use, calculations, and interpretation. Journal of Experimental Psychology: General, 141(1), 2-18. https://doi.org/10.1037/a0024338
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
#'  \code{natural effect size measure} \tab D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Two groups: Mann-Whitney test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mann_whitney_z_change
#'
#' @md
#'
#' @examples
#' es_from_mann_whitney_z_change(
#'   mann_whitney_z_change = 2.2, n_exp = 7, n_nexp = 5,
#'   pre_post_to_smd = "morris_dz"
#' )
es_from_mann_whitney_z_change <- function(mann_whitney_z_change, n_exp, n_nexp,
                                          r_pre_post_exp, r_pre_post_nexp,
                                          smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                          pre_post_to_smd = "cooper",
                                          reverse_mann_whitney_z_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mann_whitney_z_change", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_mann_whitney_z_change")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mann_whitney_z_change", "n_exp", "n_nexp", "r_pre_post_exp",
                          "r_pre_post_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_mann_whitney_z_change"),
                        environment(), "es_from_mann_whitney_z_change")
  pre_post_to_smd <- .validate_mann_whitney_change_method(pre_post_to_smd,
                                                          "es_from_mann_whitney_z_change", "z")
  .mann_whitney_change_worker(
    stat = mann_whitney_z_change, kind = "z",
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_mann_whitney_z_change)) NULL else reverse_mann_whitney_z_change,
    info = "mann_whitney_z_change")
}

#' pre_post_to_smd of a statistic of a Mann-Whitney test of the changes: "morris_drm" or
#' "morris_dz"
#' @noRd
.validate_mann_whitney_change_method <- function(pre_post_to_smd, fn, what) {
  tryCatch(
    .validate_pre_post_to_smd(pre_post_to_smd, allowed_methods = c("morris_drm", "morris_dz"),
                              context = "change_t", func_name = fn),
    error = function(e) {
      stop(paste0(
        sub("\\s+$", "", conditionMessage(e)), "\n\n",
        "A Mann-Whitney ", what, " comparing the changes of two groups can be returned on two metrics:\n\n",
        "  - 'morris_drm' (alias: 'cooper'): raw-score metric (default)\n",
        "  - 'morris_dz': change-score metric\n\n",
        "Other methods not applicable:\n",
        "  - 'bonett', 'morris_dav': require the separate pre and post SDs, which a\n",
        "    statistic of the changes does not carry."
      ), call. = FALSE)
    })
}

#' Worker of the three routes of a Mann-Whitney test of the changes
#'
#' The |z| (.mann_whitney_read_z()) gives r = |z| / sqrt(N), and r the t of the changes on N - 2
#' degrees of freedom, handed to es_from_student_t_change() without mean changes (the sign comes
#' from the reverse_* column alone).
#' @param exact NULL, or a logical vector: TRUE where a p-value is exact
#' @noRd
.mann_whitney_change_worker <- function(stat, kind, n_exp, n_nexp, r_pre_post_exp,
                                        r_pre_post_nexp, smd_to_cor, smd_var, pre_post_to_smd,
                                        reverse, info, exact = NULL) {
  n_row <- length(stat)
  ne <- if (is.null(n_exp)) rep(NA_real_, n_row) else n_exp
  nn <- if (is.null(n_nexp)) rep(NA_real_, n_row) else n_nexp
  rev <- if (is.null(reverse)) rep(FALSE, n_row) else
    .read_flag_argument(reverse, paste0("reverse_", info), paste0("es_from_", info))
  abs_z <- .mann_whitney_read_z(stat, kind, ne, nn, exact)
  N <- ne + nn
  df <- N - 2
  r <- abs_z / sqrt(N)
  # the t of the changes that this correlation gives on N - 2 degrees of freedom
  t <- ifelse(is.finite(r) & r < 1 & is.finite(df) & df > 0, r * sqrt(df) / sqrt(1 - r^2), NA_real_)
  args <- list(student_t_change = t, n_exp = ne, n_nexp = nn,
               smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
               reverse_student_t_change = rev)
  if (!is.null(r_pre_post_exp)) args$r_pre_post_exp <- r_pre_post_exp
  if (!is.null(r_pre_post_nexp)) args$r_pre_post_nexp <- r_pre_post_nexp
  es <- do.call(es_from_student_t_change, args)
  es$info_used <- info
  attr(es, "sign_conflict") <- NULL
  abs_z[!is.finite(suppressWarnings(as.numeric(es$d)))] <- NA_real_
  attr(es, "abs_z") <- abs_z
  es
}

#' Convert the U of a Mann-Whitney test of the changes
#'
#' @param mann_whitney_u_change U statistic of a Mann-Whitney test that compares the changes from
#'   baseline of the two groups. U and \eqn{n\_exp \times n\_nexp - U} give the same effect size
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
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
#'   `"morris_dz"` (see [es_from_mann_whitney_z_change()])
#' @param reverse_mann_whitney_u_change If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the U into a z statistic as [es_from_mann_whitney_u()] does, by the normal
#' approximation without the corrections for ties and for continuity, then computes the effect
#' sizes as [es_from_mann_whitney_z_change()]
#' \deqn{z = \frac{U - n\_exp \times n\_nexp / 2}{\sqrt{n\_exp \times n\_nexp \times (n\_exp + n\_nexp + 1) / 12}}}
#'
#' What the effect size estimates and the direction of the effect are described in
#' [es_from_mann_whitney_z_change()]. A U above \eqn{n\_exp \times n\_nexp} cannot come from
#' such a test, and gives no effect size.
#'
#' The Wilcoxon W printed by SPSS is a sum of ranks, not the U, and the page of
#' [es_from_mann_whitney_u()] gives the U of a W
#'
#' @references
#' Fritz, C. O., Morris, P. E., & Richler, J. J. (2012). Effect size estimates: Current use, calculations, and interpretation. Journal of Experimental Psychology: General, 141(1), 2-18. https://doi.org/10.1037/a0024338
#'
#' Siegel, S. (1956). Nonparametric statistics for the behavioral sciences. McGraw-Hill.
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
#'  \code{required input data} \tab See 'Two groups: Mann-Whitney test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mann_whitney_u_change
#'
#' @md
#'
#' @examples
#' es_from_mann_whitney_u_change(
#'   mann_whitney_u_change = 6, n_exp = 7, n_nexp = 5,
#'   pre_post_to_smd = "morris_dz"
#' )
es_from_mann_whitney_u_change <- function(mann_whitney_u_change, n_exp, n_nexp,
                                          r_pre_post_exp, r_pre_post_nexp,
                                          smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                          pre_post_to_smd = "cooper",
                                          reverse_mann_whitney_u_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mann_whitney_u_change", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_mann_whitney_u_change")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b MAIN-02)
  .recycle_present_args(c("mann_whitney_u_change", "n_exp", "n_nexp", "r_pre_post_exp",
                          "r_pre_post_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "reverse_mann_whitney_u_change"),
                        environment(), "es_from_mann_whitney_u_change")
  pre_post_to_smd <- .validate_mann_whitney_change_method(pre_post_to_smd,
                                                          "es_from_mann_whitney_u_change", "U")
  .mann_whitney_change_worker(
    stat = mann_whitney_u_change, kind = "u",
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_mann_whitney_u_change)) NULL else reverse_mann_whitney_u_change,
    info = "mann_whitney_u_change")
}

#' Convert the p-value of a Mann-Whitney test of the changes
#'
#' @param mann_whitney_pval_change Two-sided p-value of a Mann-Whitney test that compares the
#'   changes from baseline of the two groups. A one-sided p-value must first be multiplied by 2
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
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
#'   `"morris_dz"` (see [es_from_mann_whitney_z_change()])
#' @param mann_whitney_pval_change_exact If `TRUE`, the p-value is an exact p-value, computed from
#'   the exact distribution of U (see [es_from_mann_whitney_pval()]). With `FALSE` or a missing
#'   value, the p-value is taken as that of the normal approximation
#' @param reverse_mann_whitney_pval_change If `TRUE`, the direction of the effect sizes is
#'   reversed
#'
#' @details
#' The function converts the p-value into a z statistic as [es_from_mann_whitney_pval()] does, then
#' computes the effect sizes as [es_from_mann_whitney_z_change()]
#' \deqn{|z| = qnorm(\frac{mann\_whitney\_pval\_change}{2}, lower.tail = FALSE)}
#'
#' When `mann_whitney_pval_change_exact` is `TRUE`, the p-value is placed on the exact
#' distribution of U, as in [es_from_mann_whitney_pval()]. What the effect size estimates and the
#' direction of the effect are described in
#' [es_from_mann_whitney_z_change()].
#'
#' @references
#' Fritz, C. O., Morris, P. E., & Richler, J. J. (2012). Effect size estimates: Current use, calculations, and interpretation. Journal of Experimental Psychology: General, 141(1), 2-18. https://doi.org/10.1037/a0024338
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
#'  \code{required input data} \tab See 'Two groups: Mann-Whitney test'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_mann_whitney_pval_change
#'
#' @md
#'
#' @examples
#' es_from_mann_whitney_pval_change(
#'   mann_whitney_pval_change = 0.028, n_exp = 7, n_nexp = 5,
#'   pre_post_to_smd = "morris_dz"
#' )
es_from_mann_whitney_pval_change <- function(mann_whitney_pval_change, n_exp, n_nexp,
                                             r_pre_post_exp, r_pre_post_nexp,
                                             smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                             pre_post_to_smd = "cooper",
                                             mann_whitney_pval_change_exact,
                                             reverse_mann_whitney_pval_change) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("mann_whitney_pval_change", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_mann_whitney_pval_change")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled before the p-value is inverted (audit 2026-11-02b MAIN-01)
  .recycle_present_args(c("mann_whitney_pval_change", "n_exp", "n_nexp", "r_pre_post_exp",
                          "r_pre_post_nexp", "smd_to_cor", "smd_var", "pre_post_to_smd",
                          "mann_whitney_pval_change_exact", "reverse_mann_whitney_pval_change"),
                        environment(), "es_from_mann_whitney_pval_change")
  pre_post_to_smd <- .validate_mann_whitney_change_method(pre_post_to_smd,
                                                          "es_from_mann_whitney_pval_change", "p-value")
  exact <- NULL
  if (!missing(mann_whitney_pval_change_exact) && !is.null(mann_whitney_pval_change_exact)) {
    exact <- .read_flag_argument(mann_whitney_pval_change_exact, "mann_whitney_pval_change_exact",
                                 "es_from_mann_whitney_pval_change")
    exact[is.na(exact)] <- FALSE
  }
  .mann_whitney_change_worker(
    stat = mann_whitney_pval_change, kind = "p",
    n_exp = if (missing(n_exp)) NULL else n_exp,
    n_nexp = if (missing(n_nexp)) NULL else n_nexp,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_mann_whitney_pval_change)) NULL else reverse_mann_whitney_pval_change,
    info = "mann_whitney_pval_change", exact = exact)
}
