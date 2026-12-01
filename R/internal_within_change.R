################# THE PRE-POST CORRELATION A WITHIN-GROUP ROW STATES ITSELF ##############
# On a within-group row, the pre and post SDs and one statistic of the change leave a
# single unknown, the pre-post correlation:
#   SD_chg = |change| sqrt(n) / |t| = |change| / |d_z|   (or the SD of the change reported)
#   r_row  = (s0^2 + s1^2 - SD_chg^2) / (2 s0 s1)
# The default correlation (0.8) is then no longer an assumption the row needs: its own
# data say what it is. The routes of such a row (pre/post means, mean change, paired t,
# within-group d or g) differ only by the correlation each was computed with, so the
# checks that compare routes have nothing to report between them once r_row is a
# possible correlation, and something precise to report when it is not.
#
# This file reads the change statistics of the exposed arm (the single-group routes read
# no other) and returns, for each, the SD of the change it implies with the interval the
# printed precision leaves open. Nothing here changes an estimate. A file of its own:
# internal_multiple_formulas.R, internal_guards.R and internal_labels.R are in the
# provenance of the simulation aggregates.

#' Printed decimals of stored numbers
#'
#' The decimals R stores, 0 for a whole number, NA for a missing value. A trailing zero
#' is not stored (0.20 arrives as 0.2), so the precision of a set of values printed
#' together is the largest of the set: see .printed_dec_max().
#' @noRd
.printed_dec <- function(v) {
  v <- suppressWarnings(as.numeric(v))
  out <- rep(NA_real_, length(v))
  ok <- which(is.finite(v))
  if (!length(ok)) return(out)
  # One call for the whole vector, each value written on its own (formatC works element by
  # element): fixed notation, 15 significant digits, trailing zeros dropped. The same string
  # format(z, scientific = FALSE, drop0trailing = TRUE, digits = 15) gives value by value
  # (checked identical on 580000 stored values), which a vapply over format() took 18 times as
  # long to give: the cost of summary(flags = TRUE) grew with the size of the data (eG-04 of
  # the verification of 2026-11-23)
  s <- trimws(formatC(v[ok], digits = 15, format = "fg"))
  dot <- grepl(".", s, fixed = TRUE)
  s[dot] <- sub("\\.?0+$", "", s[dot])
  out[ok] <- pmin(ifelse(grepl(".", s, fixed = TRUE), nchar(sub(".*\\.", "", s)), 0), 10)
  out
}

#' Row-wise largest number of printed decimals over several vectors (NA when all missing)
#' @noRd
.printed_dec_max <- function(...) {
  ps <- lapply(list(...), .printed_dec)
  ps <- ps[lengths(ps) > 0L]
  if (!length(ps)) return(numeric(0))
  # pmax over the vectors (the apply() over a matrix it replaces signalled a warning per row
  # with no value, eG-04)
  out <- do.call(pmax, c(ps, list(na.rm = TRUE)))
  out[!is.finite(out)] <- NA_real_
  out
}

#' The p-values that are as often a bound as a value ("p < 0.001" entered 0.001)
#' @noRd
.pval_is_bound <- function(p) {
  conv <- c(0.1, 0.05, 0.01, 0.005, 0.001, 0.0005, 0.0001)
  is.finite(p) & (p <= 0.001 | vapply(p, function(z) any(abs(z - conv) < 1e-12), logical(1)))
}

#' A mean change entered beside pre/post means that is not the difference of those means
#'
#' TRUE where the entered change and the difference of the two means differ by more than 5% of
#' that difference and more than the rounding of the printed values (`chg_pad` half a unit of
#' the change's last decimal, `D_pad` a unit of the means', the two means being rounded). One
#' rule for the within-group mean change (E11 under mdw) and for each group of a two-group row
#' under the change-SD standardizer (cD-02 of the verification of 2026-11-26), which also
#' decides whether a change statistic says anything of the row's correlation (`same_chg` of
#' .within_change_stats()).
#' @param chg,D the entered change and the difference of the means (signed or not, as the caller
#'   reads them)
#' @noRd
.change_off_means <- function(chg, D, chg_pad, D_pad) {
  pad <- function(v) ifelse(is.finite(v), v, 0)
  abs(chg - D) > pmax(0.05 * abs(D), pad(chg_pad) + pad(D_pad))
}

#' The message of a mean change that is not the difference of its pre/post means
#'
#' E11 (mdw) and the two-group rows under the change-SD standardizer (cD-02): the entered change,
#' the difference of the means, and the group for a row of two groups. The severity follows the
#' gap (bD-05 of the verification of 2026-11-27, A, decided by the maintainer on 2026-11-27): a gap
#' under twice the SE of the group's baseline mean, s0 / sqrt(n), is the one a change of the
#' completers beside the baseline mean of all participants assessed at baseline gives (under
#' missingness completely at random their baseline means differ by an SD of
#' s0 sqrt(1 / n_c - 1 / N)), and is [UNUSUAL] with that sentence; a larger gap is [DISCORDANT].
#' Without the SE (`se0` NA) [DISCORDANT]. "Assessed at baseline" and not "randomised" (aD-03 of
#' the verification of the seventh round, the maintainer's answer of 2026-11-28): the sentence is
#' also given under mdw, where most studies have one group and no randomisation.
#' @param chg,D the entered change and the difference of the means, as printed
#' @param group NULL, "exp" or "nexp"
#' @param se0 the SE of the group's baseline mean, s0 / sqrt(n) with the SD and the size the route
#'   reads (NA when unknown)
#' @param gap the gap the rule read (.change_off_means(): magnitudes or signed values); |chg - D|
#'   by default
#' @noRd
.change_off_means_msg <- function(chg, D, group = NULL, se0 = NA_real_, gap = NULL) {
  num <- function(v) format(round(v, 3), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
  if (is.null(gap)) gap <- abs(chg - D)
  small <- length(se0) == 1L && is.finite(se0) && se0 > 0 && is.finite(gap) && gap < 2 * se0
  paste0(if (small) "[UNUSUAL] " else "[DISCORDANT] ",
         "Mean change differs from the pre/post means: ", num(chg), " against ", num(D),
         if (is.null(group)) "" else if (identical(group, "exp")) " (exposed group)" else " (non-exposed group)",
         if (small) paste0(" - a change of the completers beside the baseline mean of all participants ",
                           "assessed at baseline gives such a gap, check which participants each value describes") else "")
}

#' The change statistics of a within-group row, as SDs of the change
#'
#' One column per statistic, in the order they are preferred for the correlation of the
#' row (the most direct first). `sdc` is the SD of the change the statistic implies,
#' `sdc_lo` / `sdc_hi` what the printed precision leaves open; `dz`, `dz_lo`, `dz_hi` the
#' change-score d (|change| / SD_chg) on the same footing. A paired t, F or p-value and a
#' within-group d or g give `dz` without any mean; their `sdc` needs the mean change, read
#' from the pre/post means when the row has them, from the reported change otherwise.
#' A p-value is a bound as often as a value, so those that look like one (0.001 and
#' below, or a conventional threshold) only cap the SD of the change from above.
#'
#' @param x the raw data of the object
#' @param idx row map from the result rows to the rows of `x`
#' @param n_arm,mean_pre,mean_post group size and pre/post means, one per result row
#' @param arm "exp" (the single-group routes read the exposed arm) or "nexp": the columns of
#'   the other group of a two-group row (E14 reads the correlation of each group, fG-03 of the
#'   verification of 2026-11-22)
#' @return list of n x K matrices (present, sdc, sdc_lo, sdc_hi, dz, dz_lo, dz_hi,
#'   chg_ok) and of length-K vectors (stat, route, label, sd_type, bound_ok)
#' @noRd
.within_change_stats <- function(x, idx, n_arm, mean_pre, mean_post, arm = "exp") {
  n <- length(idx)
  num <- function(nm) {
    nm <- sub("_exp$", paste0("_", arm), nm)
    if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]])))[idx] else rep(NA_real_, n)
  }
  stat <- c("chg_sd", "chg_se", "chg_ci", "paired_t", "paired_d", "paired_g", "paired_f",
            "chg_p", "paired_t_p", "paired_f_p")
  route <- c("mean_change_sd_single_group", "mean_change_se_single_group",
             "mean_change_ci_single_group", "paired_t_single_group",
             "paired_d_single_group", "paired_g_single_group", NA_character_,
             "mean_change_pval_single_group", NA_character_, NA_character_)
  label <- c("the SD of the change", "the standard error of the change",
             "the confidence interval of the change", "the paired t",
             "the within-group d of the change-score type", "the within-group g of the change-score type",
             "the paired F", "the p-value of the change", "the p-value of the paired t",
             "the p-value of the paired F")
  K <- length(stat)
  mk <- function(v = NA_real_) matrix(v, nrow = n, ncol = K, dimnames = list(NULL, stat))
  present <- mk(FALSE); sdc <- mk(); sdc_lo <- mk(); sdc_hi <- mk()
  dz <- mk(); dz_lo <- mk(); dz_hi <- mk(); chg_ok <- mk(NA)
  out <- list(stat = stat, route = route, label = label,
              sd_type = stat %in% c("chg_sd", "chg_se", "chg_ci", "chg_p"),
              present = present, sdc = sdc, sdc_lo = sdc_lo, sdc_hi = sdc_hi,
              dz = dz, dz_lo = dz_lo, dz_hi = dz_hi, chg_ok = chg_ok)
  if (!n) return(out)

  n_ok <- is.finite(n_arm) & n_arm >= 2
  sqn <- sqrt(ifelse(n_ok, n_arm, NA_real_))
  df1 <- ifelse(n_ok, n_arm - 1, NA_real_)

  # the mean change: |post - pre| from the two printed means, and the one the row reports
  D <- abs(mean_post - mean_pre)
  D_pad <- 10^(-.printed_dec_max(mean_pre, mean_post))
  mc <- num("mean_change_exp")
  mc_sd <- num("mean_change_sd_exp"); mc_se <- num("mean_change_se_exp")
  mc_lo <- num("mean_change_ci_lo_exp"); mc_up <- num("mean_change_ci_up_exp")
  chg <- abs(mc)
  chg_pad <- 0.5 * 10^(-.printed_dec_max(mc, mc_sd, mc_se, mc_lo, mc_up))
  # the statistics of the change itself are read with the change the row reports (their
  # routes are), the paired statistics with the difference of the means when there is one
  cm <- ifelse(is.finite(chg), chg, D); cm_pad <- ifelse(is.finite(chg), chg_pad, D_pad)
  dm <- ifelse(is.finite(D), D, chg); dm_pad <- ifelse(is.finite(D), D_pad, chg_pad)
  # a reported change that is not the difference of the two means (another sample, another
  # time point) is not the change of these SDs: such a statistic says nothing of r. The rounding of
  # the change is read on the change alone (bD-04 of the verification of 2026-11-27: read on the
  # change, its SD, SE and interval together, a change printed 0.4 beside an SD printed 8.55 had a
  # pad of 0.005, and the correct 0.37 of its means was "differs"); a decimal lost when stored (0.40
  # arrives as 0.4) only widens it. The statistics of the change keep the pad of the set
  same_chg <- ifelse(is.finite(chg) & is.finite(D),
                     !.change_off_means(chg, D, 0.5 * 10^(-.printed_dec(mc)), D_pad), NA)
  out$same_chg <- same_chg

  put <- function(k, ok, s, lo, hi, z, z_lo, z_hi) {
    ok <- ok %in% TRUE
    present[, k] <<- ok
    sdc[ok, k] <<- s[ok]; sdc_lo[ok, k] <<- pmax(lo[ok], 0); sdc_hi[ok, k] <<- hi[ok]
    dz[ok, k] <<- z[ok]; dz_lo[ok, k] <<- pmax(z_lo[ok], 0); dz_hi[ok, k] <<- z_hi[ok]
  }
  # a statistic given as an SD of the change (s, with its interval)
  from_sd <- function(k, ok, s, lo, hi) {
    lo <- pmax(lo, 0)
    put(k, ok & is.finite(s) & s > 0, s, lo, hi, cm / s,
        pmax(cm - cm_pad, 0) / hi, ifelse(lo > 0, (cm + cm_pad) / lo, Inf))
    chg_ok[, k] <<- same_chg
  }
  # a statistic given as a t (v, with its interval): d_z = t / sqrt(n)
  from_t <- function(k, ok, v, v_lo, v_hi, delta, delta_pad) {
    v_lo <- pmax(v_lo, 0)
    put(k, ok & is.finite(v) & v > 0, delta * sqn / v,
        ifelse(is.finite(v_hi), pmax(delta - delta_pad, 0) * sqn / v_hi, 0),
        ifelse(v_lo > 0, (delta + delta_pad) * sqn / v_lo, Inf),
        v / sqn, v_lo / sqn, v_hi / sqn)
  }

  # SD, SE and confidence interval of the change (the three mean-change routes)
  sd_pad <- 0.5 * 10^(-.printed_dec_max(mc_sd, mc))
  from_sd("chg_sd", n_ok, mc_sd, mc_sd - sd_pad, mc_sd + sd_pad)
  se_pad <- 0.5 * 10^(-.printed_dec(mc_se))
  from_sd("chg_se", n_ok, mc_se * sqn, (mc_se - se_pad) * sqn, (mc_se + se_pad) * sqn)
  w <- abs(mc_up - mc_lo); w_pad <- 10^(-.printed_dec_max(mc_lo, mc_up))
  crit <- suppressWarnings(stats::qt(0.975, df1))
  # the route reads the interval on t with n - 1 degrees of freedom; a study that built it
  # on 1.96 had a larger SD, which the upper end allows for
  from_sd("chg_ci", n_ok, w / (2 * crit) * sqn, (w - w_pad) / (2 * crit) * sqn,
          (w + w_pad) / (2 * stats::qnorm(0.975)) * sqn)

  # paired t
  tt <- abs(num("paired_t_exp")); t_pad <- 0.5 * 10^(-.printed_dec(tt))
  from_t("paired_t", n_ok, tt, tt - t_pad, tt + t_pad, dm, dm_pad)

  # within-group d or g of the change-score type (d = g / J(n - 1))
  type <- if ("paired_d_type" %in% colnames(x)) as.character(x[["paired_d_type"]])[idx] else rep(NA_character_, n)
  is_chg <- type %in% "change_score"
  pd <- abs(num("paired_d_exp")); pd_pad <- 0.5 * 10^(-pmax(2, .printed_dec(pd), na.rm = TRUE))
  from_t("paired_d", n_ok & is_chg, pd * sqn, (pd - pd_pad) * sqn, (pd + pd_pad) * sqn, dm, dm_pad)
  jj <- suppressWarnings(.d_j(df1))
  pg <- abs(num("paired_g_exp")); pg_pad <- 0.5 * 10^(-pmax(2, .printed_dec(pg), na.rm = TRUE))
  from_t("paired_g", n_ok & is_chg & is.finite(jj), pg / jj * sqn, (pg - pg_pad) / jj * sqn,
         (pg + pg_pad) / jj * sqn, dm, dm_pad)

  # paired F (t = sqrt(F))
  ff <- num("paired_f_exp"); f_pad <- 0.5 * 10^(-.printed_dec(ff))
  from_t("paired_f", n_ok & is.finite(ff) & ff > 0, sqrt(pmax(ff, 0)),
         sqrt(pmax(ff - f_pad, 0)), sqrt(pmax(ff + f_pad, 0)), dm, dm_pad)

  # p-values: t = qt(p / 2, n - 1). A p-value that may be a bound gives no lower end.
  from_p <- function(k, p, delta, delta_pad, is_sd) {
    ok <- n_ok & is.finite(p) & p > 0 & p <= 1
    pp <- 0.5 * 10^(-.printed_dec(p))
    tq <- function(q) suppressWarnings(stats::qt(pmin(pmax(q, 0), 1) / 2, df1, lower.tail = FALSE))
    v <- tq(p); v_lo <- tq(pmin(p + pp, 1))
    v_hi <- ifelse(.pval_is_bound(p) | p - pp <= 0, Inf, tq(p - pp))
    from_t(k, ok, v, v_lo, v_hi, delta, delta_pad)
    if (is_sd) chg_ok[, k] <<- same_chg
  }
  from_p("chg_p", num("mean_change_pval_exp"), cm, cm_pad, TRUE)
  from_p("paired_t_p", num("paired_t_pval_exp"), dm, dm_pad, FALSE)
  from_p("paired_f_p", num("paired_f_pval_exp"), dm, dm_pad, FALSE)

  out$present <- present; out$sdc <- sdc; out$sdc_lo <- sdc_lo; out$sdc_hi <- sdc_hi
  out$dz <- dz; out$dz_lo <- dz_lo; out$dz_hi <- dz_hi; out$chg_ok <- chg_ok
  # a statistic whose lower end is open (a p-value read as a bound, or an SD smaller than
  # its own rounding) caps the SD of the change from above and gives no value of r
  out$open <- present & is.finite(sdc) & !(sdc_lo > 0)
  out
}

#' What the printed precision leaves open on the pre and post SDs of a within-group row
#'
#' Each SD is read as .time_point_sd() reads it: the SD when the time point reports one,
#' else its SE times sqrt(n), else its 95% CI (width over 2 qt(.975, n - 1), times
#' sqrt(n)). The pad is half a unit of the printed decimals of what was read, carried
#' through the same conversion: an SE printed to one decimal at n = 100 leaves +-0.5 on
#' the SD, the two bounds of an interval a full unit on its width. Values of one kind
#' printed together share their precision (the largest of the set: a trailing zero is not
#' stored).
#'
#' @param x the raw data of the object
#' @param idx row map from the result rows to the rows of `x`
#' @param n_arm group size, one per result row
#' @param arm "exp", or "nexp" for the other group of a two-group row (E14, fG-03)
#' @return list(pre, post): the pad of each SD, NA where the time point has no dispersion
#' @noRd
.within_sd_pad <- function(x, idx, n_arm, arm = "exp") {
  n <- length(idx)
  num <- function(nm) {
    nm <- sub("_exp$", paste0("_", arm), nm)
    if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]])))[idx] else rep(NA_real_, n)
  }
  cells <- lapply(c(pre = "mean_pre", post = "mean"), function(s) {
    list(sd = num(paste0(s, "_sd_exp")), se = num(paste0(s, "_se_exp")),
         lo = num(paste0(s, "_ci_lo_exp")), up = num(paste0(s, "_ci_up_exp")))
  })
  if (!n) return(list(pre = numeric(0), post = numeric(0)))
  n_ok <- is.finite(n_arm) & n_arm >= 2
  sqn <- sqrt(ifelse(n_ok, n_arm, NA_real_))
  q <- suppressWarnings(stats::qt(0.975, ifelse(n_ok, n_arm - 1, NA_real_)))
  pad_sd <- 0.5 * 10^(-.printed_dec_max(cells$pre$sd, cells$post$sd))
  pad_se <- 0.5 * 10^(-.printed_dec_max(cells$pre$se, cells$post$se)) * sqn
  pad_ci <- 10^(-.printed_dec_max(cells$pre$lo, cells$pre$up, cells$post$lo, cells$post$up)) /
    (2 * q) * sqn
  lapply(cells, function(cc) {
    # the precedence of .time_point_sd(): an SD, else a positive SE, else a positive width
    is_sd <- !is.na(cc$sd)
    is_se <- !is_sd & !is.na(.positive_or_na(cc$se))
    is_ci <- !is_sd & !is_se & !is.na(.positive_or_na(.ci_width(cc$lo, cc$up)))
    ifelse(is_sd, pad_sd, ifelse(is_se, pad_se, ifelse(is_ci, pad_ci, NA_real_)))
  })
}

#' The smallest or the largest correlation the rounding of a row allows
#'
#' r = (a^2 + b^2 - c^2) / (2 a b) over the box a in s0 +- p0, b in s1 +- p1, at one SD of
#' the change c = `sdc` (r falls as c rises, so the smallest r is read at the upper end of
#' c and the largest at the lower end). Along a with b fixed, r is convex (b > c) or
#' increasing (b <= c), and the same along b: the largest value is at a corner, the
#' smallest at a corner or where an edge has its minimum, a = sqrt(b^2 - c^2) (r = a / b
#' there), or the same with a and b exchanged.
#' @param end "min" or "max"
#' @noRd
.r_box <- function(s0, s1, p0, p1, sdc, end = c("min", "max")) {
  end <- match.arg(end)
  rf <- function(a, b) (a^2 + b^2 - sdc^2) / (2 * a * b)
  a_lo <- pmax(s0 - p0, s0 * 1e-6); a_hi <- s0 + p0
  b_lo <- pmax(s1 - p1, s1 * 1e-6); b_hi <- s1 + p1
  v <- list(rf(a_lo, b_lo), rf(a_lo, b_hi), rf(a_hi, b_lo), rf(a_hi, b_hi))
  if (end == "max") return(Reduce(pmax, v))
  edge <- function(fixed, lo, hi) {
    other <- sqrt(pmax(fixed^2 - sdc^2, 0))
    ifelse(fixed > sdc & other >= lo & other <= hi, other / fixed, Inf)
  }
  Reduce(pmin, c(v, list(edge(b_lo, a_lo, a_hi), edge(b_hi, a_lo, a_hi),
                         edge(a_lo, b_lo, b_hi), edge(a_hi, b_lo, b_hi))))
}

#' The correlation of a row as it is advised for r_pre_post_exp
#'
#' Two decimals when that value is below 1 and within `tol` of the correlations the
#' rounding of the row's own values allows ([lo, hi]): the distance at which the check of
#' a supplied correlation stays silent. Otherwise as many decimals as keep it below 1 in
#' absolute value and inside [lo, hi] (0.996, not 1.00), so that passing it reproduces the
#' row. NA for a correlation of 1 or more in absolute value: no such value can be passed
#' (the paired variance is 0 there and the routes give no estimate).
#' @noRd
.r_advice_txt <- function(r, lo, hi, tol = 0.03) {
  if (!is.finite(r) || abs(r) >= 1) return(NA_character_)
  inside <- function(x, e) {
    (!is.finite(lo) || x >= lo - e) && (!is.finite(hi) || x <= hi + e)
  }
  fmt <- function(x, d) formatC(x + 0, format = "f", digits = d)
  x <- round(r, 2)
  if (abs(x) < 1 && inside(x, tol)) return(fmt(x, 2))
  for (d in 3:6) {
    x <- round(r, d)
    if (abs(x) < 1 && inside(x, 1e-12)) return(fmt(x, d))
  }
  for (d in 3:6) {
    x <- round(r, d)
    if (abs(x) < 1) return(fmt(x, d))
  }
  NA_character_
}

#' The correlation a change estimate was brought to the SD of the scores with, as printed
#'
#' The rule of .r_advice_txt() (no 1.00 for a correlation below 1) for a correlation that sets a
#' factor sqrt(2 (1 - r)): the fewest decimals, two at least, at which the factor computed from
#' the printed number gives back the factor used to half a unit of the fourth significant digit
#' of `v`, the scaled value the message prints. Near 1 two decimals are far from it: 0.99 for
#' 0.99486 moves the factor by 39% (dD-01 of the verification of 2026-11-25); a correlation
#' entered 0.994 or 0.855 is printed as entered.
#' A value set by two correlations (two groups each brought back with its own, or one group left as
#' it stands beside a group brought back) is not one factor times a number: the caller gives a
#' tolerance on the correlation itself (`tol_abs`), half a unit of the fourth significant digit of
#' the value over the sum of what each correlation moves it by, so that the two printed
#' correlations together give the value back (cD-01 of the verification of 2026-11-26).
#' @param r the correlations used (vector)
#' @param v the scaled values printed beside them (recycled)
#' @param tol_abs NULL, or the largest distance of the printed correlation from `r` (recycled; NA
#'   where the one-factor reading holds)
#' @return character vector, NA where r is not a correlation below 1 in absolute value
#' @noRd
.r_scale_txt <- function(r, v, tol_abs = NULL) {
  r <- suppressWarnings(as.numeric(r))
  v <- rep_len(suppressWarnings(as.numeric(v)), length(r))
  ta <- if (is.null(tol_abs)) rep(NA_real_, length(r)) else rep_len(suppressWarnings(as.numeric(tol_abs)), length(r))
  vapply(seq_along(r), function(k) {
    rk <- r[k]
    if (!is.finite(rk) || abs(rk) >= 1) return(NA_character_)
    vk <- v[k]
    # the printed value is v at four significant digits: x must give it back, so the room is half a unit
    # of the fourth digit less the distance of v to its printing, as on the branch of two correlations
    # (lot 2 of 2.0.2, aD-01 of the verification of 2026-11-28: 0.8636 gave 0.06044 for a printed 0.06043)
    tol <- if (is.finite(vk) && vk != 0) {
      half <- 0.5 * 10^(floor(log10(abs(vk))) - 3)
      0.9 * max(half - abs(vk - signif(vk, 4)), 0) / abs(vk)
    } else 5e-4
    for (d in 2:8) {
      x <- round(rk, d)
      ok <- if (is.finite(ta[k])) abs(x - rk) <= ta[k] + 1e-15 else
        abs(sqrt((1 - x) / (1 - rk)) - 1) <= tol + 1e-12
      if (abs(x) < 1 && ok) {
        return(formatC(x + 0, format = "f", digits = d))
      }
    }
    formatC(rk + 0, format = "f", digits = 8)
  }, "")
}

#' The correlation of each row from its pre/post SDs and its change statistics
#'
#' @param cs the result of .within_change_stats()
#' @param s0,s1 the pre and post SDs of each row (the ones the pre/post route used)
#' @param s_pad,s_pad1 what the printed precision leaves open on the pre SD and on the
#'   post SD (.within_sd_pad()); `s_pad1` defaults to `s_pad`
#' @return list: n x K matrices `r`, `r_lo`, `r_hi`, `judged` (the statistic can be read
#'   against these SDs), `coherent` (a correlation in [-1, 1] gives it, within rounding),
#'   `too_small` / `too_large` (the SD of the change is below |s0 - s1| or above s0 + s1);
#'   per row, `prim` (the statistic the correlation of the row is read from, the most
#'   direct coherent one), `r_row`, `r_row_lo`, `r_row_hi`, `sdc_min`, `sdc_max` (the
#'   SDs of the change the two SDs allow). `r_lo` / `r_hi` carry the rounding of the
#'   statistic and of the two SDs (.r_box()).
#' @noRd
.within_row_r <- function(cs, s0, s1, s_pad, s_pad1 = s_pad) {
  force(s_pad1)
  n <- nrow(cs$present); K <- ncol(cs$present)
  mk <- function(v = NA_real_) matrix(v, nrow = n, ncol = K, dimnames = dimnames(cs$present))
  r <- mk(); r_lo <- mk(); r_hi <- mk()
  judged <- mk(FALSE); coherent <- mk(NA); too_small <- mk(FALSE); too_large <- mk(FALSE)
  prim <- rep(NA_integer_, n)
  r_row <- r_row_lo <- r_row_hi <- rep(NA_real_, n)
  sd_ok <- is.finite(s0) & is.finite(s1) & s0 > 0 & s1 > 0
  s_pad[!is.finite(s_pad)] <- 0
  s_pad1[!is.finite(s_pad1)] <- 0
  A <- s0^2 + s1^2; B <- s0 * s1
  sdc_min <- pmax(abs(s0 - s1) - s_pad - s_pad1, 0)
  sdc_max <- s0 + s1 + s_pad + s_pad1
  for (k in seq_len(K)) {
    # read against these SDs: the statistic gives an SD of the change (a paired t without
    # any mean change gives none)
    ok <- cs$present[, k] & sd_ok & is.finite(cs$sdc[, k])
    # a statistic of the change itself is read against these SDs only when its change is
    # the difference of these means (unknown counts as the same: no means to compare)
    if (cs$sd_type[k]) ok <- ok & !(cs$chg_ok[, k] %in% FALSE)
    judged[, k] <- ok
    r[ok, k] <- ((A - cs$sdc[, k]^2) / (2 * B))[ok]
    # the rounding of the two SDs as well as that of the statistic
    if (any(ok)) {
      r_lo[ok, k] <- .r_box(s0[ok], s1[ok], s_pad[ok], s_pad1[ok], cs$sdc_hi[ok, k], "min")
      r_hi[ok, k] <- .r_box(s0[ok], s1[ok], s_pad[ok], s_pad1[ok], cs$sdc_lo[ok, k], "max")
    }
    too_small[, k] <- ok & cs$sdc_hi[, k] < sdc_min
    too_large[, k] <- ok & cs$sdc_lo[, k] > sdc_max
    coherent[ok, k] <- !(too_small[ok, k] | too_large[ok, k])
  }
  for (i in which(rowSums(judged) > 0)) {
    # the most direct statistic that gives a value of r (not a p-value read as a bound)
    cand <- which(judged[i, ] & (coherent[i, ] %in% TRUE) & !cs$open[i, ] & is.finite(r[i, ]))
    if (!length(cand)) next
    k <- cand[1]
    prim[i] <- k
    r_row[i] <- r[i, k]; r_row_lo[i] <- r_lo[i, k]; r_row_hi[i] <- r_hi[i, k]
  }
  list(r = r, r_lo = r_lo, r_hi = r_hi, judged = judged, coherent = coherent,
       too_small = too_small, too_large = too_large, prim = prim,
       r_row = r_row, r_row_lo = r_row_lo, r_row_hi = r_row_hi,
       sdc_min = sdc_min, sdc_max = sdc_max, sd_ok = sd_ok)
}

#' Do two change statistics of one row give the same SD of the change?
#'
#' Within what their printed precision leaves open, or 5%. Read on the SD of the change
#' when both give one, on the change-score d otherwise.
#' @noRd
.within_stats_agree <- function(cs, i, k, l) {
  ov <- function(v1, lo1, hi1, v2, lo2, hi2) {
    if (!is.finite(v1) || !is.finite(v2) || is.na(lo1) || is.na(lo2) || is.na(hi1) || is.na(hi2)) return(NA)
    lo1 <- min(lo1, 0.95 * v1); hi1 <- max(hi1, 1.05 * v1)
    lo2 <- min(lo2, 0.95 * v2); hi2 <- max(hi2, 1.05 * v2)
    lo1 <= hi2 && lo2 <= hi1
  }
  a <- ov(cs$sdc[i, k], cs$sdc_lo[i, k], cs$sdc_hi[i, k], cs$sdc[i, l], cs$sdc_lo[i, l], cs$sdc_hi[i, l])
  if (!is.na(a)) return(a)
  b <- ov(cs$dz[i, k], cs$dz_lo[i, k], cs$dz_hi[i, k], cs$dz[i, l], cs$dz_lo[i, l], cs$dz_hi[i, l])
  isTRUE(b)
}

#' The cross-method statistics of one row once some pairs of routes are accounted for
#'
#' The checks that compare routes read the smallest and the largest estimate of a row and
#' the deviation of every estimate from their median. When a dedicated check has dealt
#' with a pair of routes (an entered effect against the pre/post means, two routes that
#' differ only by the correlation the row itself states), that pair is not theirs any
#' more, whichever of the routes happens to be the smallest or the largest: the pair
#' compared is the one with the largest difference among those still open, and the
#' dispersion that of the routes with a pair still open.
#'
#' @param v,se,lo,up estimate, standard error and interval of each route of the row
#' @param routes route names
#' @param handled logical matrix, TRUE where the pair of routes is accounted for
#' @return NULL when no pair is open, else the statistics of .generate_df() on the open
#'   pairs: n_est, min / max (info, es, se), overlap, diff, dispersion
#' @noRd
.within_e_stats <- function(v, se, lo, up, routes, handled) {
  ok <- which(is.finite(v) & is.finite(se))
  if (length(ok) < 2L) return(NULL)
  best <- NULL
  open_routes <- integer(0)
  for (ia in seq_len(length(ok) - 1L)) for (ib in (ia + 1L):length(ok)) {
    a <- ok[ia]; b <- ok[ib]
    if (isTRUE(handled[a, b])) next
    open_routes <- c(open_routes, a, b)
    gap <- abs(v[a] - v[b])
    # routes that agree on the estimate are separated on the lower bound of their
    # intervals, as .generate_df() does
    gap_lo <- if (is.finite(lo[a]) && is.finite(lo[b])) abs(lo[a] - lo[b]) else 0
    if (is.null(best) || gap > best$gap + 1e-12 ||
        (abs(gap - best$gap) <= 1e-12 && gap_lo > best$gap_lo)) {
      best <- list(a = a, b = b, gap = gap, gap_lo = gap_lo)
    }
  }
  if (is.null(best)) return(NULL)
  a <- best$a; b <- best$b
  first_min <- if (abs(v[a] - v[b]) > 1e-12) v[a] < v[b] else
    isTRUE(lo[a] <= lo[b]) || !is.finite(lo[a]) || !is.finite(lo[b])
  mn <- if (first_min) a else b
  mx <- if (first_min) b else a
  known <- all(is.finite(c(lo[mn], up[mn], lo[mx], up[mx])))
  inter <- max(0, min(up[mn], up[mx]) - max(lo[mn], lo[mx]))
  union <- max(up[mn], up[mx]) - min(lo[mn], lo[mx])
  open_routes <- unique(open_routes)
  full <- open_routes[is.finite(lo[open_routes]) & is.finite(up[open_routes])]
  list(n_est = length(open_routes),
       min_info = unname(routes[mn]), max_info = unname(routes[mx]),
       min_es = unname(v[mn]), max_es = unname(v[mx]),
       min_se = unname(se[mn]), max_se = unname(se[mx]),
       overlap = if (!known) NA_real_ else if (union > 0) unname(inter / union) else 1,
       diff = unname(v[mx] - v[mn]),
       dispersion = .dispersion_stat(unname(v[full])))
}
