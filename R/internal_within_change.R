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
#' the change's last decimal, `D_pad` half a unit of each mean's own last decimal, summed). One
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
         # (or a change estimated by a model, a least-squares mean, beside the observed means: the
         # maintainer's answer 6 of 2026-12-07)
         if (small) paste0(" - a change of the completers beside the baseline mean of all participants ",
                           "assessed at baseline, or a change estimated by a model (least-squares mean), gives ",
                           "such a gap, check which participants each value describes") else "")
}

#' The messages of the groups whose entered change is not the difference of their pre/post means
#'
#' cD-02, on the change statistics `.within_change_stats()` read for one group of several rows
#' (`same_chg`): the message of `.change_off_means_msg()` where the change differs, NA elsewhere.
#' Shared by the rows read under the change-SD standardizer and the others (2.0.3, the false
#' alarms of pre/post rows: under the baseline or average-SD standardizer a change of the
#' completers was seen on a third of the rows of two groups only, by the checks between estimates).
#' @param cs the result of `.within_change_stats()` for these rows and this group
#' @param mean_pre,mean_post,mean_change the group's pre/post means and entered change, as printed
#' @param arm "exp" or "nexp"
#' @param se0 the SE of the group's baseline mean, s0 / sqrt(n), with the SD and the size the routes read
#' @return a character vector, one element per row
#' @noRd
.change_off_msgs <- function(cs, mean_pre, mean_post, mean_change, arm, se0) {
  out <- rep(NA_character_, length(mean_pre))
  if (is.null(cs$same_chg)) return(out)
  d_pp <- mean_post - mean_pre
  for (h in which(cs$same_chg %in% FALSE)) {
    # the severity reads the gap the rule read (the magnitudes) against twice the SE of the
    # group's baseline mean (bD-05)
    out[h] <- .change_off_means_msg(mean_change[h], d_pp[h], arm, se0 = se0[h],
                                    gap = abs(abs(mean_change[h]) - abs(d_pp[h])))
  }
  out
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
  # each mean read at its own printing (2.0.3, answer B of lot 1: read at the finest decimal of the
  # row, a baseline mean printed 50 beside a follow-up mean printed 53.33 was read to 0.01, and the
  # correct mean change of 69 to 96% of trials whose baseline means are printed as integers was named)
  D_pad <- .print_pad(mean_pre) + .print_pad(mean_post)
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
  p_ci <- .ci_p_of(x)[idx]   # the level of the entered intervals ('ci_level')
  crit <- suppressWarnings(stats::qt(p_ci, df1))
  # the route reads the interval on t with n - 1 degrees of freedom; a study that built it
  # on 1.96 had a larger SD, which the upper end allows for
  from_sd("chg_ci", n_ok, w / (2 * crit) * sqn, (w - w_pad) / (2 * crit) * sqn,
          (w + w_pad) / (2 * stats::qnorm(p_ci)) * sqn)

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
  q <- suppressWarnings(stats::qt(.ci_p_of(x)[idx], ifelse(n_ok, n_arm - 1, NA_real_)))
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

################# THE PRE-POST CORRELATION OF A ROW OF TWO GROUPS (M1, 2.0.2) ##############
# A statistic that compares the changes of two groups (the t or F of the changes, their p-values,
# the difference of the mean changes with its SE, interval or p-value, the d or g of the changes of
# the change-score type) gives one SD of the change pooled over the two groups,
#   S_c = |md| / (|t| sqrt(1/n_exp + 1/n_nexp))    (= SE / sqrt(1/n_exp + 1/n_nexp), = |md| / |d|).
# Beside the pre and post SDs of the two groups and one correlation common to the two groups, the
# pooled variance of the change is sum_j (n_j - 1) (s0_j^2 + s1_j^2 - 2 r s0_j s1_j) / (N - 2), so
#   r_row = (sum_j w_j (s0_j^2 + s1_j^2) - (N - 2) S_c^2) / (2 sum_j w_j s0_j s1_j),  w_j = n_j - 1.
# The analogue of E12 for two groups (M1 of the music-therapy audit of 2026-12-03, asked by the
# maintainer: audit/2026-12-03-musique-changements/RAPPORT.md, section 5). Nothing here changes an
# estimate.

#' The statistics of the changes of two groups, as one SD of the change pooled over the groups
#'
#' One column per statistic, the most direct first. `sdc` is the pooled SD of the change the
#' statistic implies, `sdc_lo` / `sdc_hi` what its printed precision (and that of the difference of
#' the changes it is read with) leaves open. A t, an F, their p-values and a d or g of the changes
#' need the difference of the changes: the one the route reads (the two mean changes entered), else
#' the difference the study prints beside them (`md_change`: a t of a model is that model's), else the
#' difference of the pre/post means. A difference of the mean changes (`md_change`) brings its own. A statistic whose difference is not the difference of the pre/post means beside it (beyond
#' 5% and the rounding, .change_off_means()) says nothing of these SDs (`chg_ok` FALSE). A p-value
#' that may be a bound gives no lower end (`open`).
#' @param x the raw data; `idx` the row of `x` for each result row
#' @param n_e,n_n the group sizes, `D_pp` / `D_pp_pad` the difference of the changes of the pre/post
#'   means and the rounding of the four means (NA without them)
#' @return list of n x K matrices (present, sdc, sdc_lo, sdc_hi, chg_ok, open) and of length-K
#'   vectors (stat, col, label)
#' @noRd
.two_group_change_stats <- function(x, idx, n_e, n_n, D_pp, D_pp_pad) {
  n <- length(idx)
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]])))[idx] else rep(NA_real_, n)
  stat <- c("md_se", "md_ci", "t", "f", "d", "g", "md_p", "t_p", "f_p", "eta")
  col <- c("md_change_se", "md_change_ci_lo", "student_t_change", "anova_f_change", "cohen_d_change",
           "hedges_g_change", "md_change_pval", "student_t_change_pval", "anova_f_change_pval", "etasq_change")
  label <- c("the SE of the difference of the changes", "the confidence interval of the difference of the changes",
             "the t of the changes", "the F of the changes", "the d of the changes", "the g of the changes",
             "the p-value of the difference of the changes", "the p-value of the t of the changes",
             "the p-value of the F of the changes", "the eta squared of the interaction")
  K <- length(stat)
  mk <- function(v = NA_real_) matrix(v, nrow = n, ncol = K, dimnames = list(NULL, stat))
  out <- list(stat = stat, col = col, label = label, present = mk(FALSE), sdc = mk(), sdc_lo = mk(),
              sdc_hi = mk(), chg_ok = mk(NA), open = mk(FALSE))
  if (!n) return(out)
  ok_n <- is.finite(n_e) & is.finite(n_n) & n_e >= 2 & n_n >= 2
  m <- ifelse(ok_n, 1 / n_e + 1 / n_n, NA_real_)
  sm <- sqrt(m)
  df <- ifelse(ok_n, n_e + n_n - 2, NA_real_)
  # the difference of the changes a t, F, p-value or d is read with: the mean changes entered (the
  # route reads them), else the difference of the pre/post means
  mce <- num("mean_change_exp"); mcn <- num("mean_change_nexp")
  D_mc <- mce - mcn
  D_mc_pad <- .print_pad_vec(mce) + .print_pad_vec(mcn)
  mdc <- num("md_change")
  ok_md <- ifelse(is.finite(mdc) & is.finite(D_pp), !.change_off_means(mdc, D_pp, .print_pad_vec(mdc), D_pp_pad), NA)
  D <- ifelse(is.finite(D_mc), D_mc, ifelse(is.finite(mdc), mdc, D_pp))
  D_pad <- ifelse(is.finite(D_mc), D_mc_pad, ifelse(is.finite(mdc), .print_pad_vec(mdc), D_pp_pad))
  ok_D <- ifelse(is.finite(D_mc), ifelse(is.finite(D_pp), !.change_off_means(D_mc, D_pp, D_mc_pad, D_pp_pad), NA),
                 ok_md)
  put <- function(k, ok, s, lo, hi, chg_ok, open = FALSE) {
    ok <- ok %in% TRUE & is.finite(s) & s > 0
    out$present[ok, k] <<- TRUE
    out$sdc[ok, k] <<- s[ok]; out$sdc_lo[ok, k] <<- pmax(lo[ok], 0); out$sdc_hi[ok, k] <<- hi[ok]
    out$chg_ok[ok, k] <<- rep_len(chg_ok, n)[ok]
    out$open[ok, k] <<- rep_len(open, n)[ok] | !(pmax(lo, 0)[ok] > 0)
  }
  # an SE or an interval of the difference: S_c = SE / sqrt(m), whatever the difference
  se <- num("md_change_se"); se_pad <- .print_pad_vec(se)
  put("md_se", ok_n & is.finite(mdc), se / sm, (se - se_pad) / sm, (se + se_pad) / sm, ok_md)
  lo <- num("md_change_ci_lo"); up <- num("md_change_ci_up"); w <- abs(up - lo)
  w_pad <- .print_pad_vec(lo) + .print_pad_vec(up)
  p_ci <- .ci_p_of(x)[idx]   # the level of the entered intervals ('ci_level')
  crit <- suppressWarnings(stats::qt(p_ci, df))
  # the route reads the interval on t with N - 2 df; a study that built it on 1.96 had a larger SD
  put("md_ci", ok_n & is.finite(mdc), w / (2 * crit) / sm, (w - w_pad) / (2 * crit) / sm,
      (w + w_pad) / (2 * stats::qnorm(p_ci)) / sm, ok_md)
  # a statistic read as a t: S_c = |difference| / (|t| sqrt(m))
  from_t <- function(k, v, v_lo, v_hi, dd, dd_pad, chg_ok, open = FALSE) {
    v <- abs(v); v_lo <- pmax(v_lo, 0)
    put(k, ok_n & is.finite(dd) & dd != 0, abs(dd) / (v * sm),
        ifelse(is.finite(v_hi), pmax(abs(dd) - dd_pad, 0) / (v_hi * sm), 0),
        ifelse(v_lo > 0, (abs(dd) + dd_pad) / (v_lo * sm), Inf), chg_ok, open)
  }
  tt <- abs(num("student_t_change")); t_pad <- .print_pad_vec(tt)
  from_t("t", tt, tt - t_pad, tt + t_pad, D, D_pad, ok_D)
  ff <- num("anova_f_change"); f_pad <- .print_pad_vec(ff)
  from_t("f", sqrt(pmax(ff, 0)), sqrt(pmax(ff - f_pad, 0)), sqrt(pmax(ff + f_pad, 0)), D, D_pad, ok_D)
  # a d or g of the changes of the change-score type is t sqrt(m)
  type <- if ("cohen_d_change_type" %in% colnames(x)) as.character(x[["cohen_d_change_type"]])[idx] else rep(NA_character_, n)
  cs_type <- type %in% "change_score"
  dd <- abs(num("cohen_d_change")); dd_pad <- 0.5 * 10^(-pmax(2, .printed_dec(dd), na.rm = TRUE))
  from_t("d", ifelse(cs_type, dd / sm, NA), (dd - dd_pad) / sm, (dd + dd_pad) / sm, D, D_pad, ok_D)
  jj <- suppressWarnings(.d_j(df))
  gg <- abs(num("hedges_g_change")); gg_pad <- 0.5 * 10^(-pmax(2, .printed_dec(gg), na.rm = TRUE))
  from_t("g", ifelse(cs_type, gg / jj / sm, NA), (gg - gg_pad) / jj / sm, (gg + gg_pad) / jj / sm, D, D_pad, ok_D)
  # p-values: t = qt(p / 2, N - 2); a p-value that may be a bound gives no lower end
  from_p <- function(k, p, dd, dd_pad, chg_ok) {
    okp <- is.finite(p) & p > 0 & p <= 1
    pp <- 0.5 * 10^(-.printed_dec(p))
    tq <- function(q) suppressWarnings(stats::qt(pmin(pmax(q, 0), 1) / 2, df, lower.tail = FALSE))
    v <- ifelse(okp, tq(p), NA); v_lo <- tq(pmin(p + pp, 1))
    v_hi <- ifelse(.pval_is_bound(p) | p - pp <= 0, Inf, tq(p - pp))
    from_t(k, v, v_lo, v_hi, dd, dd_pad, chg_ok, open = .pval_is_bound(p))
  }
  from_p("md_p", num("md_change_pval"), mdc, .print_pad_vec(mdc), ok_md)
  from_p("t_p", num("student_t_change_pval"), D, D_pad, ok_D)
  from_p("f_p", num("anova_f_change_pval"), D, D_pad, ok_D)
  # a partial eta squared of the interaction: F = eta (N - 2) / (1 - eta)
  eta <- num("etasq_change"); eta <- ifelse(eta >= 0 & eta < 1, eta, NA); eta_pad <- .print_pad_vec(eta)
  t_eta <- function(e) sqrt(pmax(e, 0) * df / (1 - e))
  from_t("eta", t_eta(eta), t_eta(eta - eta_pad), ifelse(eta + eta_pad < 1, t_eta(pmin(eta + eta_pad, 1)), Inf), D, D_pad,
         ok_D)
  out
}

# .print_pad() over a vector, NA kept
.print_pad_vec <- function(v) {
  v <- suppressWarnings(as.numeric(v))
  ifelse(is.finite(v), vapply(v, function(z) if (is.finite(z)) .print_pad(z) else NA_real_, numeric(1)), NA_real_)
}

#' The correlation of a row of two groups from its pooled SD of the change and its four SDs
#'
#' One correlation common to the two groups (the routes of the changes read one: the df-weighted
#' mean of the two, .change_d_r_avg()). Its interval carries the rounding of the statistic (its
#' sdc_lo / sdc_hi) and of the four SDs: r falls as S_c rises, and over the box of the SDs the
#' smallest and the largest value are read on a grid of five points per SD (r is not monotone in
#' each SD).
#' @param S,S_lo,S_hi the pooled SD of the change and its interval
#' @param s0e,s1e,s0n,s1n the pre and post SDs of the two groups; `p0e`... their pads
#' @param n_e,n_n the group sizes
#' @return list(r, r_lo, r_hi, S_min, S_max (the pooled SDs of the change a correlation of 1 and of
#'   -1 give, rounding included), too_small, too_large)
#' @noRd
.two_group_row_r <- function(S, S_lo, S_hi, s0e, s1e, s0n, s1n, p0e, p1e, p0n, p1n, n_e, n_n) {
  we <- n_e - 1; wn <- n_n - 1; W <- we + wn
  rf <- function(a, b, c, d, s) {
    (we * (a^2 + b^2) + wn * (c^2 + d^2) - W * s^2) / (2 * (we * a * b + wn * c * d))
  }
  r <- rf(s0e, s1e, s0n, s1n, S)
  pz <- function(p) ifelse(is.finite(p), p, 0)
  steps <- c(-1, -0.5, 0, 0.5, 1)
  grid <- as.matrix(expand.grid(steps, steps, steps, steps))
  r_lo <- r_hi <- S_min <- S_max <- rep(NA_real_, length(S))
  for (i in which(is.finite(r))) {
    a <- pmax(s0e[i] + grid[, 1] * pz(p0e[i]), 1e-9); b <- pmax(s1e[i] + grid[, 2] * pz(p1e[i]), 1e-9)
    c <- pmax(s0n[i] + grid[, 3] * pz(p0n[i]), 1e-9); d <- pmax(s1n[i] + grid[, 4] * pz(p1n[i]), 1e-9)
    r_lo[i] <- if (is.finite(S_hi[i])) min(rf(a, b, c, d, S_hi[i])) else -Inf
    r_hi[i] <- max(rf(a, b, c, d, S_lo[i]))
    S_min[i] <- min(sqrt((we[i] * (a - b)^2 + wn[i] * (c - d)^2) / W[i]))
    S_max[i] <- max(sqrt((we[i] * (a + b)^2 + wn[i] * (c + d)^2) / W[i]))
  }
  list(r = r, r_lo = r_lo, r_hi = r_hi, S_min = S_min, S_max = S_max,
       too_small = is.finite(S_hi) & S_hi < S_min, too_large = is.finite(S_lo) & S_lo > S_max)
}

#' The pre-post correlation a row of two groups states with a statistic of its changes (M1)
#'
#' E12 for two groups (M1 of the music-therapy audit of 2026-12-03). A row with the pre and post SDs
#' of the two groups and one statistic comparing their changes (.two_group_change_stats()) states one
#' correlation common to the two groups (.two_group_row_r()). As in E12: `[DISCORDANT]` where no
#' correlation from -1 to 1 gives the statistic beside these SDs, `[UNUSUAL]` where the correlation
#' is outside what samples of this size give for a true correlation in `r_row_range` (Fisher z,
#' qnorm(0.999) / sqrt(N - `df_off`)), and `[INFO]` where the correlation the calculation reads (the
#' df-weighted mean of the correlations of the two groups, as the routes of the changes read it) is
#' more than `tol` outside the row's interval. On a row whose estimate reads no correlation the note
#' says so where another route of the row reads one (E12's fE-01 / eF-07), and is not written
#' otherwise. The note is left out of a row with a statistic of
#' each group's changes (an SD, SE, interval or p-value of a mean change, a paired t), whose groups
#' have their own correlations (.flag_group_row_r()). Nothing changes an estimate.
#' @param raw_data,row_idx_map the input data and the row of it for each result row
#' @param info_used the route each row ends with; `crude_row` the rows of the crude scope
#' @param r_used the correlation the calculation reads, one per row (NA where none)
#' @param r_entered TRUE where the user entered the correlations of the two groups
#' @param reads_r TRUE / FALSE / NA, whether the estimate of each row reads a correlation
#' @param other_reads TRUE where another route of the row that reads a correlation gives an estimate
#' @param r_row_range,df_off,tol the band and the tolerance of the note
#' @return list of character vectors, one per result row
#' @noRd
.flag_two_group_row_r <- function(raw_data, row_idx_map, crude_row, r_used, r_entered, reads_r,
                                  info_used = NULL, other_reads = NULL,
                                  r_row_range = c(0, 0.99), df_off = 3, tol = 0.03) {
  n <- length(row_idx_map)
  out <- vector("list", n)
  for (i in seq_len(n)) out[[i]] <- character(0)
  if (!n || is.null(raw_data)) return(out)
  num <- function(nm) if (nm %in% colnames(raw_data)) suppressWarnings(as.numeric(as.character(raw_data[[nm]])))[row_idx_map] else rep(NA_real_, n)
  n_e <- num("n_exp"); n_n <- num("n_nexp")
  m0e <- num("mean_pre_exp"); m1e <- num("mean_exp"); m0n <- num("mean_pre_nexp"); m1n <- num("mean_nexp")
  D_pp <- (m1e - m0e) - (m1n - m0n)
  D_pad <- .print_pad_vec(m0e) + .print_pad_vec(m1e) + .print_pad_vec(m0n) + .print_pad_vec(m1n)
  cs <- .two_group_change_stats(raw_data, row_idx_map, n_e, n_n, D_pp, D_pad)
  if (!any(cs$present)) return(out)
  sd <- .pre_post_mixed_dispersion(raw_data, arms = c("exp", "nexp"), all_rows = TRUE)$sd
  s0e <- sd$pre_exp[row_idx_map]; s1e <- sd$post_exp[row_idx_map]
  s0n <- sd$pre_nexp[row_idx_map]; s1n <- sd$post_nexp[row_idx_map]
  pe <- .within_sd_pad(raw_data, row_idx_map, n_e, arm = "exp")
  pn <- .within_sd_pad(raw_data, row_idx_map, n_n, arm = "nexp")
  # a row with a statistic of the changes of each group states a correlation for each group
  # (.flag_group_row_r()): the note on the correlation of the two groups is left to them, the two
  # checks are not (until 2.0.3 such a row was not read at all, so a correct t in each group hid a
  # wrong F of the changes)
  per_group <- c("mean_change_sd", "mean_change_se", "mean_change_ci_lo", "mean_change_pval", "paired_t")
  has_group <- Reduce(`|`, lapply(per_group, function(s) is.finite(num(paste0(s, "_exp"))) &
                                    is.finite(num(paste0(s, "_nexp")))))
  ok_sd <- is.finite(s0e) & is.finite(s1e) & is.finite(s0n) & is.finite(s1n) & s0e > 0 & s1e > 0 & s0n > 0 & s1n > 0
  sig3 <- function(v) format(signif(v, 3), trim = TRUE, scientific = FALSE)
  fmt_r <- function(v) format(round(v, 4), nsmall = 2, trim = TRUE, scientific = FALSE)
  for (i in which(crude_row & ok_sd & rowSums(cs$present) > 0)) {
    cand <- which(cs$present[i, ] & !(cs$chg_ok[i, ] %in% FALSE))
    if (!length(cand)) next
    rr <- lapply(cand, function(k) .two_group_row_r(cs$sdc[i, k], cs$sdc_lo[i, k], cs$sdc_hi[i, k],
                                                     s0e[i], s1e[i], s0n[i], s1n[i], pe$pre[i], pe$post[i],
                                                     pn$pre[i], pn$post[i], n_e[i], n_n[i]))
    # A difference of the mean changes can be a model's, adjusted for the baseline, whose SE is that of
    # a residual SD s1 sqrt(1 - rho^2), always below the SD of the changes: such an SE reads as a
    # correlation near 1, or below the smallest SD of the changes the SDs allow (measured on a grid, 15.6%
    # of correct adjusted differences at a correlation of 0.95 in groups of 10, audit/2026-12-03-m1m2).
    # For these three statistics a too small SD of the change is named only below the residual SD of
    # such a model at the largest correlation the band admits.
    N <- n_e[i] + n_n[i]
    zq <- stats::qnorm(0.999) / sqrt(N - df_off)
    b_lo <- tanh(atanh(r_row_range[1]) - zq); b_hi <- tanh(atanh(r_row_range[2]) + zq)
    s1p <- sqrt(((n_e[i] - 1) * s1e[i]^2 + (n_n[i] - 1) * s1n[i]^2) / (N - 2))
    model_ok <- function(k) cs$stat[k] %in% c("md_se", "md_ci", "md_p") &&
      !(cs$sdc_hi[i, k] < s1p * sqrt(1 - b_hi^2))
    # a statistic that no correlation gives (rounding included): the discordance of the row itself
    bad <- which(vapply(seq_along(cand), function(j) {
      z <- rr[[j]]
      isTRUE(z$too_large) || (isTRUE(z$too_small) && !model_ok(cand[j]))
    }, logical(1)))
    lab <- function(k) paste0("'", cs$col[k], "'")
    if (length(bad)) {
      j <- bad[1]; k <- cand[j]; z <- rr[[j]]
      out[[i]] <- c(out[[i]], paste0(
        "[DISCORDANT] Change statistic not compatible with the pre/post SDs of the two groups: ",
        lab(k), " gives an SD of the change of ", sig3(cs$sdc[i, k]), " for the two groups, where their pre and ",
        "post SDs allow ", sig3(z$S_min), " to ", sig3(z$S_max), " for any pre-post correlation",
        if (is.finite(z$r)) paste0(" (implied correlation ", sprintf("%.2f", z$r + 0), ")") else "",
        " - check whether an SE was entered as an SD, whether the statistic or the SDs belong to another ",
        "outcome or time point, and the group sizes"))
      next
    }
    # the most direct statistic with a closed interval gives the correlation of the row
    use <- which(!cs$open[i, cand])
    if (!length(use)) next
    j <- use[1]; k <- cand[j]; z <- rr[[j]]
    src <- paste0(" (pre/post SDs and ", cs$label[k], ")")
    below <- z$r_hi < b_lo
    if (isTRUE(z$too_small) && model_ok(k)) next
    if (below || (z$r_lo > b_hi && !model_ok(k))) {
      r_unu <- .r_advice_txt(z$r, z$r_lo, z$r_hi)
      if (is.na(r_unu)) r_unu <- paste0(if (z$r > 0) "1" else "-1", " (reached only within the rounding of the printed values)")
      out[[i]] <- c(out[[i]], paste0(
        "[UNUSUAL] Pre-post correlation of ", r_unu, " from the data of the two groups", src,
        ": possible, but ", if (below) "below" else "above", " what groups of ", n_e[i], " and ", n_n[i],
        " give for a true correlation of ",
        if (below) paste0(format(r_row_range[1], trim = TRUE), " or more") else
          paste0(format(r_row_range[2], trim = TRUE), " or less"),
        if (below) " - check whether the statistic or the SDs belong to another outcome or time point" else
          " - check whether the SE of the changes was entered as their SD, and whether the statistic belongs to another outcome or time point"))
      next
    }
    # the note: the correlation the calculation reads is outside the row's own, on a row whose
    # estimate reads one
    if (has_group[i] || !is.finite(r_used[i])) next
    if (r_used[i] >= z$r_lo - tol && r_used[i] <= z$r_hi + tol) next
    r_adv <- .r_advice_txt(z$r, z$r_lo, z$r_hi)
    r_txt <- if (!is.na(r_adv)) r_adv else if (z$r > 0) "1 or more" else "-1 or less"
    if (reads_r[i] %in% FALSE) {
      if (!(other_reads[i] %in% TRUE) || is.null(info_used) || is.na(info_used[i])) next
      out[[i]] <- c(out[[i]], paste0(
        "[INFO] Pre-post correlation of the two groups from their own data: ", r_txt, src,
        " - the estimate of this row (from ", info_used[i], ") uses no correlation, which the other ",
        "routes of the row read (", fmt_r(r_used[i]), " here)"))
      next
    }
    out[[i]] <- c(out[[i]], if (r_entered[i] %in% TRUE) {
      paste0("[INFO] Pre-post correlation of the two groups from their own data: ", r_txt, src,
             ", where 'r_pre_post_exp' and 'r_pre_post_nexp' give ", fmt_r(r_used[i]))
    } else if (!is.na(r_adv)) {
      paste0("[INFO] Pre-post correlation of the two groups from their own data: ", r_adv, src,
             " - r_pre_post_exp = r_pre_post_nexp = ", r_adv, " passes it to the calculation, which uses ",
             fmt_r(r_used[i]), " here")
    } else {
      paste0("[INFO] Pre-post correlation of the two groups from their own data: ", r_txt, src,
             ", reached only within the rounding of the printed values - no correlation to pass in ",
             "r_pre_post_exp and r_pre_post_nexp, the calculation uses ", fmt_r(r_used[i]), " here")
    })
  }
  out
}

#' The change statistics of one group on some rows, those already read taken as they are
#'
#' @param read list of list(rows, cs), what .within_change_stats() gave on some of the rows
#' @param on the rows wanted
#' @param raw_data,row_idx_map,n_g,pre,post,arm the arguments of .within_change_stats(), one value per result row
#' @return the list of .within_change_stats() with one line per result row (nothing present on the
#'   others), or NULL when no row is wanted
#' @noRd
.change_stats_rows <- function(read, on, raw_data, row_idx_map, n_g, pre, post, arm) {
  rest <- setdiff(on, unlist(lapply(read, `[[`, "rows")))
  if (length(rest)) {
    read <- c(read, list(list(rows = rest, cs = .within_change_stats(raw_data, row_idx_map[rest], n_g[rest], pre[rest],
                                                                     post[rest], arm = arm))))
  }
  if (!length(on) || !length(read)) return(NULL)
  full <- read[[1]]$cs
  for (nm in names(full)) {
    v <- full[[nm]]
    if (!is.matrix(v)) next
    m <- matrix(if (is.logical(v) && nm != "chg_ok") FALSE else NA, nrow = length(row_idx_map), ncol = ncol(v), dimnames = dimnames(v))
    for (p in read) m[p$rows, ] <- p$cs[[nm]]
    full[[nm]] <- m
  }
  full
}

#' The pre-post correlation each group of a two-group row states with a statistic of its own change
#'
#' E12 group by group. A paired t or F, their p-values, the SD, SE, interval or p-value of a mean
#' change, or a within-group d or g of the change-score type (.within_change_stats()), read against
#' the pre and post SDs of the same group (.within_row_r()). `[DISCORDANT]` where no correlation from
#' -1 to 1 gives the statistic, `[UNUSUAL]` where the correlation is outside what a sample of this
#' size gives for a true one in `r_row_range` (Fisher z, as in E12), `[INFO]` where it is within that
#' sample band but above the upper limit of `r_row_range` itself. A lower correlation is not
#' noted: E14 already reads it.
#'
#' The mean change of a trial of two groups is often a model's (a least-squares mean, adjusted for the
#' baseline). The SE, interval and p-value of such a change are those of a residual SD
#' s1 sqrt(1 - rho^2), always below the SD of the change: as in .flag_two_group_row_r(), a too small SD
#' of the change is named from these statistics only below the residual SD at the largest correlation
#' the band admits.
#' @param raw_data,row_idx_map the input data and the row of it for each result row
#' @param crude_row the rows of the crude scope
#' @param r_entered list(exp, nexp), TRUE where the user entered the correlation of the group
#' @param r_row_range,tol the band, and the distance at which an entered correlation is the row's own
#' @param cs_read list(exp, nexp) of list(rows, cs): the change statistics the caller already read
#' @return list of character vectors, one per result row
#' @noRd
.flag_group_row_r <- function(raw_data, row_idx_map, crude_row, r_entered = NULL,
                              r_row_range = c(0, 0.99), tol = 0.03, cs_read = NULL) {
  n <- length(row_idx_map)
  out <- rep(list(character(0)), n)
  if (!n || is.null(raw_data)) return(out)
  num <- function(nm) if (nm %in% colnames(raw_data)) suppressWarnings(as.numeric(as.character(raw_data[[nm]])))[row_idx_map] else rep(NA_real_, n)
  sig3 <- function(v) format(signif(v, 3), trim = TRUE, scientific = FALSE)
  sds <- NULL
  for (g in c("exp", "nexp")) {
    n_g <- num(paste0("n_", g))
    has_stat <- Reduce(`|`, lapply(paste0(c("mean_change_sd_", "mean_change_se_", "mean_change_ci_lo_", "mean_change_pval_", "paired_t_",
                                            "paired_f_", "paired_t_pval_", "paired_f_pval_", "paired_d_", "paired_g_"), g),
                                   function(nm) is.finite(num(nm))))
    cs <- .change_stats_rows(cs_read[[g]], which(has_stat & crude_row & !is.na(row_idx_map)), raw_data, row_idx_map, n_g,
                             num(paste0("mean_pre_", g)), num(paste0("mean_", g)), g)
    if (is.null(cs) || !any(cs$present)) next
    if (is.null(sds)) sds <- .pre_post_mixed_dispersion(raw_data, arms = c("exp", "nexp"), all_rows = TRUE)$sd
    s0 <- sds[[paste0("pre_", g)]][row_idx_map]; s1 <- sds[[paste0("post_", g)]][row_idx_map]
    pad <- .within_sd_pad(raw_data, row_idx_map, n_g, arm = g)
    rr <- .within_row_r(cs, s0, s1, pad$pre, pad$post)
    r_in <- num(paste0("r_pre_post_", g))
    ent <- if (is.null(r_entered[[g]])) rep(FALSE, n) else r_entered[[g]] %in% TRUE
    who <- if (g == "exp") "exposed group" else "non-exposed group"
    for (i in which(crude_row & rowSums(rr$judged) > 0)) {
      zq <- if (isTRUE(n_g[i] > 3)) stats::qnorm(0.999) / sqrt(n_g[i] - 3) else Inf
      b_lo <- tanh(atanh(r_row_range[1]) - zq); b_hi <- tanh(atanh(r_row_range[2]) + zq)
      # an SE, an interval or a p-value a model of this group can give (see above)
      model_ok <- function(k) cs$stat[k] %in% c("chg_se", "chg_ci", "chg_p") &&
        !(cs$sdc_hi[i, k] < s1[i] * sqrt(1 - b_hi^2))
      bad <- which(rr$too_large[i, ] | (rr$too_small[i, ] & !vapply(seq_along(cs$stat), model_ok, NA)))
      if (length(bad)) {
        k <- bad[1]; val <- cs$sdc[i, k]
        sdc_txt <- if (rr$too_small[i, k]) {
          if (cs$open[i, k] %in% TRUE || cs$sdc_hi[i, k] > 1.05 * val) paste0("at most ", sig3(cs$sdc_hi[i, k])) else sig3(val)
        } else if (cs$sdc_lo[i, k] < 0.95 * val) paste0("at least ", sig3(cs$sdc_lo[i, k])) else sig3(val)
        out[[i]] <- c(out[[i]], paste0(
          "[DISCORDANT] Change statistic not compatible with the pre/post SDs of the ", who, ": ", cs$label[k],
          if (identical(cs$stat[k], "chg_sd")) " is " else " gives an SD of the change of ", sdc_txt,
          ", where pre and post SDs of ", sig3(s0[i]), " and ", sig3(s1[i]), " allow ", sig3(abs(s0[i] - s1[i])),
          " to ", sig3(s0[i] + s1[i]), " for any pre-post correlation",
          if (is.finite(rr$r[i, k])) paste0(" (implied correlation ", sprintf("%.2f", round(rr$r[i, k], 2) + 0), ")") else "",
          " - check whether an SE was entered as an SD, whether the statistic or the SDs belong to another ",
          "outcome or time point, and the size of the group"))
        next
      }
      k <- rr$prim[i]
      if (is.na(k)) next
      below <- rr$r_row_hi[i] < b_lo
      above <- rr$r_row_lo[i] > b_hi && !model_ok(k)
      # the note: a correlation above the upper limit of the range itself, which no user entered
      high <- !below && !above && rr$r_row[i] > r_row_range[2] && !model_ok(k) &&
        !(ent[i] && is.finite(r_in[i]) && r_in[i] >= rr$r_row_lo[i] - tol)
      if (!below && !above && !high) next
      adv <- .r_advice_txt(rr$r_row[i], rr$r_row_lo[i], rr$r_row_hi[i])
      r_txt <- if (!is.na(adv)) adv else paste0(if (rr$r_row[i] > 0) "1" else "-1",
                                                " (reached only within the rounding of the printed values)")
      head <- paste0("Pre-post correlation of ", r_txt, " in the ", who, ", from its own data (pre/post SDs and ",
                     cs$label[k], ")")
      out[[i]] <- c(out[[i]], if (high) paste0(
        "[INFO] ", head, ": at the upper limit of 'r_row_range' (", format(r_row_range[2], trim = TRUE),
        ") or above, which a sample of ", sig3(n_g[i]), " can give - usual for a measure such as body weight, rare for a ",
        "questionnaire: check the statistic and the SDs",
        if (!is.na(adv)) paste0(". r_pre_post_", g, " = ", adv, " passes this correlation to the calculation") else ""
      ) else paste0(
        "[UNUSUAL] ", head, ": possible, but ", if (below) "below" else "above", " what a sample of ", sig3(n_g[i]),
        " gives for a true correlation of ",
        if (below) paste0(format(r_row_range[1], trim = TRUE), " or more - check whether the statistic or the SDs belong ",
                          "to another outcome or time point, and whether an SE was entered as an SD") else
          paste0(format(r_row_range[2], trim = TRUE), " or less - check whether the SE of the change was entered as its ",
                 "SD, and whether the statistic belongs to another outcome or time point")))
    }
  }
  out
}

# ---- The sign of a change statistic of one group (2.0.3, lot 3, uC-01) ---------------------------

#' The signed statistics of the change of one group that a mean change of the same group pins, with
#' the reverse flag of the routes that read them
#' @noRd
.paired_sign_stats <- function() {
  data.frame(stem = c("paired_t", "paired_d", "paired_g"),
             flag = c("reverse_paired_t", "reverse_paired_d", "reverse_paired_g"),
             stringsAsFactors = FALSE)
}

#' The sign of values as their routes read them: the value as entered, reversed where the reverse
#' flag of the routes is set. NA for a missing, infinite or null value (a value of 0 has no
#' direction, and a value printed with few decimals can round to 0).
#' @param v the values, `flag` the reverse flag of the routes (logical, NA read as FALSE)
#' @noRd
.dir_sign <- function(v, flag) {
  s <- ifelse(is.finite(v) & v != 0, sign(v), NA_real_)
  ifelse(flag %in% TRUE, -s, s)
}

#' The sign of a column of the data as its routes read it (.dir_sign())
#' @noRd
.route_sign <- function(x, col, flag) {
  n <- nrow(x)
  v <- if (col %in% names(x)) suppressWarnings(as.numeric(x[[col]])) else rep(NA_real_, n)
  f <- if (flag %in% names(x)) x[[flag]] %in% TRUE else rep(FALSE, n)
  .dir_sign(v, f)
}

#' The t of a paired t, or of a within-group d or g, of one group, as the sign checks read it: the
#' t as entered, a d times sqrt(n), a g brought to d by J(n - 1) first. A d or g of the raw-score
#' type is the change-score d times sqrt(2 (1 - r)), below it for r above 0.5: read as a change-score
#' d, its t is the smaller and the rule the more cautious (M2's reading). A d or g without its type
#' gives no estimate and no t. One reading for the rule against the mean change of the group and for
#' the check against its pre/post means (the round of the audit of 2.0.3, sC-01: the gate of the
#' first is that of the second)
#' @param x the data, `g` the group ("exp" or "nexp")
#' @return a list of three numeric vectors named by the stems of .paired_sign_stats()
#' @noRd
.paired_stat_t <- function(x, g) {
  n <- nrow(x)
  num <- function(cc) if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
  ptype <- if ("paired_d_type" %in% names(x)) .normalise_paired_d_type(x$paired_d_type) else rep(NA_character_, n)
  nn <- num(paste0("n_", g))
  nn[!(is.finite(nn) & nn > 0)] <- NA_real_
  n_ok <- is.finite(nn) & nn >= 2
  jj <- suppressWarnings(.d_j(ifelse(n_ok, nn - 1, NA_real_)))
  list(paired_t = num(paste0("paired_t_", g)),
       paired_d = ifelse(is.na(ptype), NA_real_, num(paste0("paired_d_", g)) * sqrt(nn)),
       paired_g = ifelse(is.na(ptype), NA_real_, num(paste0("paired_g_", g)) / jj * sqrt(nn)))
}

#' A paired t, or a within-group d or g, whose sign contradicts the mean change of the same group
#' entered on the row (2.0.3, lot 3, uC-01, decided by the maintainer on 2026-12-07): t = change /
#' SE with SE > 0, so one of the two is wrong, as for the t of the changes of two groups. Each sign
#' is read as its routes read it (its reverse flag). One predicate, read by convert_df() and by the
#' check against the pre/post means (which does not repeat such a statistic).
#'
#' The round of the audit of 2.0.3 (decided by the maintainer on 2026-12-10):
#'   * sC-01: a mean change estimated by a model (a least-squares mean, a change adjusted for
#'     baseline) or on other participants, beside the t of the raw change, takes the other sign on
#'     correct rows when the change is small (never with |t| above 2 in 80 000 simulated trials). The
#'     routes of the statistic give nothing on the row only beyond the gate of the check against the
#'     pre/post means, 2 |t| > 4 (`gate`): below it the estimate is kept and convert_df() writes a note.
#'   * sC-09: where the two reverse flags differ and the mean change gives no effect size of the
#'     measure on the row (`mc_gives`, read on the frames of its routes), the signs cannot be compared:
#'     a flag set to correct the sign of one printed value is read as the routes read it, a flag set
#'     to reverse the scale as printed, and nothing on the row says which (`kind` "flags": no
#'     blanking, a note that names the two flags). Where the mean change gives an effect size, its
#'     flag is the one its routes read, and the rule stands.
#' @param mc_gives NULL (the mean change read as giving an effect size everywhere), or a list with
#'   `exp` and `nexp`: logical vectors, a route of the mean change of that group gives the measure
#' @return a data.frame, one line per row, group and statistic: `row`, `group`, `col`, `kind`
#'   ("conflict": the signs disagree as the routes read them; "flags": the flags differ and the
#'   mean change gives no effect size), `gate` (2 |t| > 4) and `t`
#' @noRd
.paired_sign_conflicts <- function(x, mc_gives = NULL) {
  st <- .paired_sign_stats()
  n <- nrow(x)
  flg <- function(cc) if (cc %in% names(x)) x[[cc]] %in% TRUE else rep(FALSE, n)
  out <- list()
  for (g in c("exp", "nexp")) {
    mc <- .route_sign(x, paste0("mean_change_", g), "reverse_mean_change")
    f_mc <- flg("reverse_mean_change")
    gives <- if (is.null(mc_gives) || is.null(mc_gives[[g]])) rep(TRUE, n) else mc_gives[[g]] %in% TRUE
    tt <- .paired_stat_t(x, g)
    for (k in seq_len(nrow(st))) {
      col <- paste0(st$stem[k], "_", g)
      s <- .route_sign(x, col, st$flag[k])
      both <- !is.na(s) & !is.na(mc)
      undec <- both & (flg(st$flag[k]) != f_mc) & !gives
      hit <- which(undec | (both & s != mc))
      if (length(hit)) {
        t_k <- tt[[st$stem[k]]][hit]
        out[[length(out) + 1L]] <- data.frame(row = hit, group = g, col = col,
                                              kind = ifelse(undec[hit], "flags", "conflict"),
                                              gate = is.finite(t_k) & 2 * abs(t_k) > 4, t = t_k,
                                              stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(out)) {
    return(data.frame(row = integer(0), group = character(0), col = character(0), kind = character(0),
                      gate = logical(0), t = numeric(0), stringsAsFactors = FALSE))
  }
  do.call(rbind, out)
}

#' The message of such a statistic: one text for the flag convert_df() writes and for the record of
#' the inputs that give no estimate. The column of the statistic is quoted first, so the message goes
#' to the crude scope.
#' @param x the data the routes read, `i` the row, `col` the column of the statistic
#' @noRd
.paired_sign_conflict_msg <- function(x, i, col) {
  st <- .paired_sign_stats()
  g <- sub("^.*_", "", col)
  flag <- st$flag[match(sub(paste0("_", g, "$"), "", col), st$stem)]
  mcc <- paste0("mean_change_", g)
  num <- function(cc) if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]][i])) else NA_real_
  rev <- function(cc) cc %in% names(x) && isTRUE(x[[cc]][i])
  fmt <- function(v) format(v, digits = 7, scientific = FALSE, trim = TRUE)
  sprintf("[INVALID] Sign of '%s' (%s) disagrees with '%s' (%s)%s: one of them is wrong",
          col, fmt(num(col)), mcc, fmt(num(mcc)),
          if (!identical(rev(flag), rev("reverse_mean_change"))) {
            paste0(", as '", flag, "' and 'reverse_mean_change' read them")
          } else "")
}

#' The note of such a statistic within the gate (2 |t| at most 4: sC-01 of the audit of 2.0.3,
#' decided by the maintainer on 2026-12-10): the estimate of the statistic is kept, and the note names
#' the two values and the two readings. Written by convert_df() where the route of the statistic gives
#' the measure requested
#' @param t the t of the statistic as .paired_stat_t() reads it
#' @noRd
.paired_sign_small_msg <- function(x, i, col, t) {
  st <- .paired_sign_stats()
  g <- sub("^.*_", "", col)
  flag <- st$flag[match(sub(paste0("_", g, "$"), "", col), st$stem)]
  mcc <- paste0("mean_change_", g)
  num <- function(cc) if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]][i])) else NA_real_
  rev <- function(cc) cc %in% names(x) && isTRUE(x[[cc]][i])
  fmt <- function(v) format(v, digits = 7, scientific = FALSE, trim = TRUE)
  sprintf(paste0("[INFO] Sign of '%s' (%s) differs from '%s' (%s)%s, a small change (|t| = %s, not above 2): ",
                 "a change estimated by a model (a least-squares mean, a change adjusted for baseline) or on ",
                 "other participants, beside a statistic of the raw change, can do this, or one of the two values ",
                 "has the wrong sign. The effect size from '%s' is kept"),
          col, fmt(num(col)), mcc, fmt(num(mcc)),
          if (!identical(rev(flag), rev("reverse_mean_change"))) {
            paste0(", as '", flag, "' and 'reverse_mean_change' read them")
          } else "", formatC(abs(t), format = "f", digits = 2), col)
}

#' The note of a statistic of the change of one group whose reverse flag differs from that of its
#' reference, where the reference gives no effect size of the measure on the row (sC-09, sC-10 of the
#' audit of 2.0.3, decided by the maintainer on 2026-12-10): the two signs are not compared, and the
#' note names the two flags and how to set them
#' @param col the column of the statistic, `flag` its reverse flag
#' @param ref "change" (the mean change of the group, the rule of convert_df()) or "means" (the change
#'   of its pre/post means, the check of .paired_sign_vs_means())
#' @noRd
.paired_sign_flags_msg <- function(x, i, col, flag, ref) {
  g <- sub("^.*_", "", col)
  num <- function(cc) if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]][i])) else NA_real_
  rev <- function(cc) cc %in% names(x) && isTRUE(x[[cc]][i])
  fmt <- function(v) format(signif(v, 7), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
  tf <- function(b) if (b) "TRUE" else "FALSE"
  if (ref == "change") {
    rcol <- paste0("mean_change_", g)
    rtxt <- sprintf("'%s' (%s)", rcol, fmt(num(rcol)))
    rflag <- "reverse_mean_change"
    gone <- sprintf("'%s' gives", rcol)
  } else {
    rtxt <- sprintf("'mean_%s' - 'mean_pre_%s' (%s)", g, g,
                    fmt(num(paste0("mean_", g)) - num(paste0("mean_pre_", g))))
    rflag <- "reverse_means_pre_post"
    gone <- "the pre/post means give"
  }
  sprintf(paste0("[INFO] Signs not compared: '%s' (%s) is read with '%s' = %s, %s with '%s' = %s, and %s no ",
                 "effect size on this row. If a flag reverses the scale, set the two flags alike. If it ",
                 "corrects the sign of one printed value, leave them as they are"),
          col, fmt(num(col)), flag, tf(rev(flag)), rtxt, rflag, tf(rev(rflag)), gone)
}

#' A signed statistic of the change of one group (a paired t, a within-group d or g, a mean change
#' with its dispersion) whose sign, as its routes read it, contradicts the change of the pre/post
#' means of the same group, beyond the rounding of the two means and beyond a gap chance explains
#' (2.0.3, lot 3, uC-01). The pre/post means can describe other participants than the change (the
#' completers beside the baseline mean of all participants), so the message is [UNUSUAL] and the
#' data are kept. A statistic that contradicts the mean change of its group is named by
#' .paired_sign_conflicts() and not repeated here.
#' The gate is that of M2: the gap between the statistic and the change of the means, read in
#' standard errors of the statistic, beyond 4 (2 |t| > 4 for a t, a d or a g, |change - D| > 4 SE for
#' a mean change). Measured on a grid (audit/2026-12-07-fausses-alertes-prepost, MESURES.md section
#' 10): no correct row named; sign errors beside means without SDs seen on 46% of the rows (82% for a
#' change of half an SD, every row from 200 participants); the gate of bD-05 (2 SEs of the baseline
#' mean) saw fewer of them (36% beside means with SDs) and named more completers' rows of a paired t.
#' The round of the audit of 2.0.3 (sC-10, sC-04, decided by the maintainer on 2026-12-10): it is
#' called by convert_df() after the routes. Where the reverse flag of the statistic differs from
#' 'reverse_means_pre_post' and the pre/post means of the group give no effect size of the measure on
#' the row (`pp_gives`, read on the frames of their routes), the signs are not compared and the row
#' carries a note that names the two flags (.paired_sign_flags_msg()). Where the means give one, the
#' rule stands and the message names the two flags when they differ, without the sentences on the
#' participants and on SPSS, which describe values entered with opposite signs.
#' @param pp_gives NULL (the pre/post means read as giving an effect size everywhere), or a list with
#'   `exp` and `nexp`: logical vectors, a route of the pre/post means of that group gives the measure
#' @param conf the result of .paired_sign_conflicts() on the row (computed when NULL): a statistic it
#'   names against its mean change is not read here
#' @return a list with one character vector per row
#' @noRd
.paired_sign_vs_means <- function(x, measure = NULL, pp_gives = NULL, conf = NULL) {
  n <- nrow(x)
  out <- vector("list", n)
  num <- function(cc) if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
  flg <- function(cc) if (cc %in% names(x)) x[[cc]] %in% TRUE else rep(FALSE, n)
  in_m <- function(ms) is.null(measure) || !nzchar(measure) || measure %in% ms
  two <- c("d", "g", "r", "z", "or", "logor")
  if (is.null(conf)) conf <- .paired_sign_conflicts(x)
  fmt <- function(v) format(signif(v, 7), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
  for (g in c("exp", "nexp")) {
    m0 <- num(paste0("mean_pre_", g)); m1 <- num(paste0("mean_", g))
    D <- m1 - m0
    pad <- .print_pad(m0) + .print_pad(m1)
    f_pp <- flg("reverse_means_pre_post")
    dsg <- .dir_sign(D, f_pp)
    ppg <- if (is.null(pp_gives) || is.null(pp_gives[[g]])) rep(TRUE, n) else pp_gives[[g]] %in% TRUE
    nn <- num(paste0("n_", g))
    nn[!(is.finite(nn) & nn > 0)] <- NA_real_
    n_ok <- is.finite(nn) & nn >= 2
    # the standard error of the mean change, as its routes read it: its SD, else its SE, else its
    # interval on t(n - 1), else its p-value (a bound such as 0.001 gives none)
    mcv <- num(paste0("mean_change_", g))
    q <- suppressWarnings(stats::qt(.ci_p_of(x), ifelse(n_ok, nn - 1, NA_real_)))
    se_mc <- .positive_or_na(num(paste0("mean_change_sd_", g))) / sqrt(nn)
    se_mc <- ifelse(is.finite(se_mc), se_mc, .positive_or_na(num(paste0("mean_change_se_", g))))
    w <- .ci_width(num(paste0("mean_change_ci_lo_", g)), num(paste0("mean_change_ci_up_", g)))
    se_mc <- ifelse(is.finite(se_mc), se_mc, ifelse(is.finite(w) & w > 0, w / (2 * q), NA_real_))
    p <- num(paste0("mean_change_pval_", g))
    tp <- ifelse(is.finite(p) & p > 0 & p < 1 & !.pval_is_bound(p),
                 suppressWarnings(stats::qt(p / 2, ifelse(n_ok, nn - 1, NA_real_), lower.tail = FALSE)), NA_real_)
    se_mc <- ifelse(is.finite(se_mc), se_mc, ifelse(is.finite(tp) & tp > 0, abs(mcv) / tp, NA_real_))
    m_t <- c(two, if (g == "exp") c("dw", "gw"))
    # the t of a paired t, d or g as the rule against the mean change reads it (.paired_stat_t())
    tt <- .paired_stat_t(x, g)
    st <- list(
      list(col = paste0("paired_t_", g), flag = "reverse_paired_t", meas = m_t, t = tt$paired_t),
      list(col = paste0("paired_d_", g), flag = "reverse_paired_d", meas = m_t, t = tt$paired_d),
      list(col = paste0("paired_g_", g), flag = "reverse_paired_g", meas = m_t, t = tt$paired_g),
      list(col = paste0("mean_change_", g), flag = "reverse_mean_change",
           meas = c(two, "md", if (g == "exp") c("dw", "gw", "mdw")), t = mcv / se_mc))
    for (s in st) {
      if (!in_m(s$meas) || !s$col %in% names(x)) next
      v <- num(s$col)
      f_s <- flg(s$flag)
      ssg <- .dir_sign(v, f_s)
      is_mc <- startsWith(s$col, "mean_change_")
      gap_t <- if (is_mc) (abs(mcv) + abs(D)) / se_mc else 2 * abs(s$t)
      # the flags differ and the pre/post means give no effect size: the signs are not compared (sC-10)
      fd <- f_s != f_pp
      undec <- fd & !ppg
      # beyond the rounding of the two means (1e-9: 49.87 - 49.88 is a hair beyond 0.01 in floating point)
      base <- is.finite(s$t) & !is.na(ssg) & !is.na(dsg) & abs(D) - pad > 1e-9 & is.finite(gap_t) & gap_t > 4
      on <- base & !undec & ssg != dsg
      inf <- base & undec
      named <- conf$row[conf$col == s$col]
      on[named] <- FALSE; inf[named] <- FALSE
      for (i in which(on)) {
        out[[i]] <- c(out[[i]], if (fd[i]) {
          sprintf("[UNUSUAL] Sign of '%s' (%s) disagrees with 'mean_%s' - 'mean_pre_%s' = %s, as '%s' and 'reverse_means_pre_post' read them: one of them is wrong",
                  s$col, fmt(v[i]), g, g, fmt(D[i]), s$flag)
        } else {
          sprintf(paste0(
            "[UNUSUAL] Sign of '%s' (%s) disagrees with 'mean_%s' - 'mean_pre_%s' = %s: one of them is ",
            "wrong, unless they describe different participants (the change of the completers beside the ",
            "baseline mean of all participants)%s"), s$col, fmt(v[i]), g, g, fmt(D[i]),
            if (startsWith(s$col, "paired_t_")) {
              ". SPSS prints the t of the baseline minus the follow-up when the baseline is entered first"
            } else "")
        })
      }
      for (i in which(inf)) out[[i]] <- c(out[[i]], .paired_sign_flags_msg(x, i, s$col, s$flag, "means"))
    }
  }
  out
}

#' The (B) messages on a mean change that a check after the computation already names
#'
#' L of lot 3 (decided by the maintainer on 2026-12-08): on a row where the check of lot 1 (cD-02 on a
#' row of two groups, E11 under mdw) already names a group's change against its pre/post means
#' ("Mean change differs from the pre/post means: <change> against <difference>"), the message of
#' `.paired_sign_vs_means()` on the 'mean_change_' column of that group is not repeated in the flags.
#' It is dropped only where the two name the same value (E11 under mdw names the value entered by the
#' user, which may not be 'mean_change_exp'), and it stays in attr(, "input_validation"), like V66
#' beside B1b. A paired t, d or g keeps its message.
#' @param v_flags the input messages of the row, as merged into the flags
#' @param others the messages of the checks after the computation on the same row
#' @return v_flags without the repeated messages
#' @noRd
.drop_named_change_sign <- function(v_flags, others) {
  if (!length(v_flags) || !length(others)) return(v_flags)
  named <- regmatches(others, regexec("Mean change differs from the pre/post means: (-?[0-9.]+) against ",
                                      others))
  keep <- lengths(named) == 2L
  if (!any(keep)) return(v_flags)
  n_val <- suppressWarnings(as.numeric(vapply(named[keep], `[`, "", 2L)))
  # no group in the message: E11 under mdw, which reads the exposed group
  n_grp <- ifelse(grepl("(non-exposed group)", others[keep], fixed = TRUE), "nexp", "exp")
  b <- regmatches(v_flags, regexec(
    "^[[]UNUSUAL[]] Sign of 'mean_change_(exp|nexp)' [(](-?[0-9.]+)[)] disagrees with 'mean_", v_flags))
  drop <- vapply(b, function(m) {
    if (length(m) != 3L) return(FALSE)
    v <- suppressWarnings(as.numeric(m[3L]))
    # the lot 1 message prints the change to 3 decimals, (B) to 7 significant digits
    any(n_grp == m[2L] & is.finite(n_val) & is.finite(v) & abs(n_val - v) <= 5e-4 + 1e-9)
  }, logical(1))
  v_flags[!drop]
}
