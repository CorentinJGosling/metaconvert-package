# Which 2x2 table is behind a printed odds ratio or risk ratio? -------------------------------
#
# or_to_rr = "metaumbrella_exp" / "metaumbrella_cases" and rr_to_or = "metaumbrella" read one
# ratio off a 2x2 table rebuilt from the other ratio, its precision and two margins. With all
# four margins the table is solved exactly (.solve_2x2_from_or(), .solve_2x2_from_rr()). With
# two, it used to be searched: one candidate per cell of a margin, and the candidate whose
# variance was closest to the reported one was taken. That search never checked that its
# table gave back the reported ratio, and the variance is U-shaped along the tables that keep
# a ratio, so one variance matches two tables (a rare-event and a common-event one). Shea 2004
# in Deb 2023 (OR 4.22 [0.45, 39.59], arms 40 and 39, trial 4/40 against 1/39, RR 3.90): the
# search returned 39/40 against 35/39 (OR 4.46), RR 1.09 (constat of 2026-11-14, measures in
# audit/2026-11-14-or-to-rr/, the maintainer's decisions of 2026-11-15).
#
# The rule now. A table is kept when it gives back what the study printed, each value within
# the rounding of its own decimals (a whole number to its last nonzero digit):
#   - an odds ratio and its interval (kind "ci"): the estimate and both bounds by one of the
#     usual ways of printing a 2x2 result, W the sample OR (0.5 added to every cell when one
#     is 0) with the Woolf interval (RevMan, metafor, the Wald interval of a logistic model),
#     E the conditional MLE with the exact interval (fisher.test()), S the sample OR with the
#     exact interval (Stata cc, SAS exact), P the sample OR with the profile-likelihood
#     interval (confint() of a logistic model);
#   - an odds ratio and its standard error (kind "se"): the Woolf reading (a standard error is
#     the Woolf one); a regression statistic (kind "t"): the Wald statistic of that reading;
#   - an odds ratio and its p-value (kind "pval"): the estimate, and the p-value of the Wald,
#     Pearson (with or without Yates' correction), Fisher or likelihood-ratio test (a bound
#     such as 0.001 or 0.05 is read as "at most");
#   - an odds ratio alone (kind "or", es_from_or()): the estimate.
# A risk ratio is read the Katz way (the log interval of RevMan, metafor and most software).
# When no table gives the printed values back (an adjusted ratio, or one converted from
# another measure), or when the tables that do give risk ratios (odds ratios) more than 10%
# apart, no ratio is returned, with a warning naming what would identify the table: no
# estimate rather than a wrong one, the rule of the median ordering (S1). Measured on tables
# of 40/39, 40/30 and 100/99 printed each of the four ways at 2 decimals: no ratio kept more
# than 10% from the true one, refusals 15-21% at 40 per arm and 34-42% at 100; at three
# significant digits 1.3% and 6.7% (audit/2026-11-15-diff-audit/fix/C1/, 08 and 12).
#
# Two implementations are covered on the exact and profile intervals: a precise root (Stata,
# SAS) and R's. fisher.test() solves its roots with uniroot()'s default tolerance on t in
# (0, 1), the bound being t or 1/t, so its error is up to that tolerance below 1 and that
# tolerance times the bound squared above (0.19 on Shea's upper bound of 39.59); confint() of a
# glm interpolates a spline over the profile (relative error up to 8e-4 measured). Their
# windows are widened by those amounts (audit/2026-11-14-or-to-rr/scripts/07_precision.R).
# A wider window lets more tables fit, which can only refuse more rows, never keep a wrong one.

# ---- what the route was given --------------------------------------------------------------
# A route that converts its statistic into a standard error before calling es_from_or_se() or
# es_from_rr_se() leaves a record of the values as printed; the core route takes it (once,
# when its length is the number of rows) and hands each row's values to the reconstruction.
# Without a record the core route's own ratio and standard error are the printed values.
# `route` names the exported function that left the record, for the refusals (I-2 of the
# audit of 2026-11-15). `p` is the probability of the quantile the interval was built with, .975
# for a 95% one (.ci_p(), the ci_level of the row).
.or_rr_fit_env <- new.env(parent = emptyenv())

.fit_rec <- function(kind, est, est_log = FALSE, lo = NA_real_, lo_log = FALSE,
                     up = NA_real_, up_log = FALSE, se = NA_real_, stat = NA_real_,
                     route = NA_character_, rev = FALSE, p = .975) {
  n <- length(est)
  f <- function(x) if (length(x) == n) x else rep_len(x, n)
  lo <- f(as.numeric(lo)); lo_log <- f(as.logical(lo_log))
  up <- f(as.numeric(up)); up_log <- f(as.logical(up_log))
  # a transposed interval is the same interval (.ci_width()): the bounds are read in order,
  # compared on the natural scale (audit of 2026-11-15, jI-08)
  nat <- function(v, l) ifelse(l %in% TRUE, exp(v), v)
  swap <- !is.na(lo) & !is.na(up) & nat(lo, lo_log) > nat(up, up_log)
  if (any(swap)) {
    tl <- lo; tll <- lo_log
    lo[swap] <- up[swap]; lo_log[swap] <- up_log[swap]
    up[swap] <- tl[swap]; up_log[swap] <- tll[swap]
  }
  list(n = n, kind = f(kind), est = f(as.numeric(est)), est_log = f(as.logical(est_log)),
       lo = lo, lo_log = lo_log, up = up, up_log = up_log,
       se = f(as.numeric(se)), stat = f(as.numeric(stat)), route = route[1],
       rev = f(as.logical(rev) %in% TRUE), p = f(as.numeric(p)))
}

# set a record for the next core call; returns the previous one, to restore on exit
.fit_rec_set <- function(slot, rec) {
  old <- if (exists(slot, envir = .or_rr_fit_env, inherits = FALSE)) .or_rr_fit_env[[slot]] else NULL
  assign(slot, rec, envir = .or_rr_fit_env)
  invisible(old)
}

.fit_rec_take <- function(slot, n) {
  if (!exists(slot, envir = .or_rr_fit_env, inherits = FALSE)) return(NULL)
  rec <- .or_rr_fit_env[[slot]]
  assign(slot, NULL, envir = .or_rr_fit_env)
  if (!is.null(rec) && identical(as.integer(rec$n), as.integer(n))) rec else NULL
}

# evaluate `expr` with a record set in `slot` (no record when `slot` is NULL)
.with_fit_rec <- function(slot, rec, expr) {
  if (is.null(slot)) return(expr)
  old <- .fit_rec_set(slot, rec)
  on.exit(.fit_rec_set(slot, old))
  expr
}

# the record slot of a user type that reaches es_from_or_se() / es_from_rr_se()
.fit_slot_of <- function(es_type) {
  if (es_type %in% c("or", "logor")) "or" else if (es_type %in% c("rr", "logrr")) "rr" else NULL
}

# a user ratio as entered: on the log scale when typed as a log, its interval when both
# bounds are given and apart, else its standard error (always on the log scale)
# (or its p-value, where that is what gave the standard error: `pval`, missing elsewhere)
.fit_rec_user <- function(entered, es, lo, up, se, rev = FALSE, pval = NA_real_, p = .975) {
  is_log <- entered %in% c("logor", "logrr")
  has_p <- !is.na(rep_len(pval, length(es)))
  has_ci <- is.finite(lo) & is.finite(up) & lo != up & !has_p
  .fit_rec(ifelse(has_p, "pval", ifelse(has_ci, "ci", "se")), est = es, est_log = is_log, stat = pval,
           lo = ifelse(has_ci, lo, NA_real_), lo_log = is_log,
           up = ifelse(has_ci, up, NA_real_), up_log = is_log, se = se, rev = rev, p = p)
}

# one row of a record, as the list handed to .or_to_rr() / .rr_to_or()
.fit_rec_rows <- function(rec) {
  lapply(seq_len(rec$n), function(i) {
    list(kind = rec$kind[i], est = rec$est[i], est_log = isTRUE(rec$est_log[i]),
         lo = rec$lo[i], lo_log = isTRUE(rec$lo_log[i]),
         up = rec$up[i], up_log = isTRUE(rec$up_log[i]),
         se = rec$se[i], stat = rec$stat[i], rev = isTRUE(rec$rev[i]), p = rec$p[i])
  })
}

# Does the measure asked of convert_df() read the ratio a reconstruction converts? An odds
# ratio needs its risk ratio under "rr" only, a risk ratio its odds ratio under "or" only:
# the risk difference and the NNT come from the ratio and baseline_risk, the d, g, r and z
# from an odds ratio (a risk ratio gives none of them). convert_df() sets skip_or_to_rr /
# skip_rr_to_or in .mcv_notices from it; es_from_or_se() and es_from_rr_se() then leave the
# converted ratio missing, rebuild nothing and refuse nothing. A direct call is unchanged.
.or_rr_fit_needed <- function(measure) {
  m <- if (length(measure) == 1L && !is.na(measure)) tolower(trimws(as.character(measure)))
       else NA_character_
  if (is.na(m)) return(c(or_to_rr = TRUE, rr_to_or = TRUE))
  c(or_to_rr = m %in% c("rr", "logrr"), rr_to_or = m %in% c("or", "logor"))
}

.fit_skip <- function(direction) {
  isTRUE(get0(paste0("skip_", direction), envir = .mcv_notices, ifnotfound = FALSE))
}

# ---- the four margins of a 2x2 table --------------------------------------------------------
# The one rule for the margins (I-1 of the broad audit of 59f8bb0, hA-04, hF-01). A 2x2 table
# has four margins, the arms n_exp, n_nexp and the outcomes n_cases, n_controls, with
# n_exp + n_nexp = n_cases + n_controls. The total of the table is:
#   (2) the sum of the two arms when both are known: n_sample is then not read, whether it is
#       equal, larger (a trial with more arms) or smaller (an analysis subset);
#   (3) otherwise the sum of the two outcomes when both are known;
#   (4) otherwise n_sample (QJ7 of the audit of 2026-11-15, jF-07).
# The missing member of each pair is that total minus the other member (1: three margins give
# the fourth), kept when it is above 0 for an arm and 0 or more for an outcome. Outcome margins
# whose total does not exceed a known group leave the other group with 0 or fewer participants
# (.margins_void(), audit 2026-11-07b, kC-01): they are set aside, before the completion (the
# entered ones) and after it (those completed from an n_sample smaller than a group), and the
# rows are returned in `void` for the caller's warning (.warn_void_margins()).
# hA-04: the routes completed an outcome from n_sample before the two arms did, so a row of a
# trial with more arms (n_sample = 500 beside arms 120 / 80 and n_controls = 159) had 341 cases
# and no risk ratio, and an analysis subset (n_sample = 180) a table solved on 21 cases, RR 1.948
# for 1.818. Every route that reads the margins calls this function (the five OR routes, the
# three RR routes, the phi and chi-square routes), and so does the guidance of summary(): the
# rule is written here only.
# @return list(n_exp, n_nexp, n_cases, n_controls, n_sample = the total of the table, NA when
#   none is known, void = rows whose outcome margins were set aside)
.complete_margins <- function(n_exp, n_nexp, n_cases, n_controls, n_sample) {
  n <- max(length(n_exp), length(n_nexp), length(n_cases), length(n_controls), length(n_sample))
  num <- function(x) {
    x <- if (is.null(x) || !length(x)) rep(NA_real_, n) else rep_len(x, n)
    suppressWarnings(as.numeric(x))
  }
  n_exp <- num(n_exp); n_nexp <- num(n_nexp)
  n_cases <- num(n_cases); n_controls <- num(n_controls); n_sample <- num(n_sample)
  void <- .margins_void(n_cases, n_controls, n_exp, n_nexp)
  n_cases[void] <- NA_real_
  n_controls[void] <- NA_real_
  # two outcome margins of 0 give no total (S12 of 2026-11-05, as .margin_total() reads them)
  tot_out <- n_cases + n_controls
  total <- ifelse(!is.na(n_exp) & !is.na(n_nexp), n_exp + n_nexp,
                  ifelse(!is.na(tot_out) & tot_out > 0, tot_out, n_sample))
  fill <- function(x, y, arm) {
    v <- total - y
    ok <- !is.na(v) & (if (arm) v > 0 else v >= 0)
    ifelse(is.na(x) & ok, v, x)
  }
  e <- fill(n_exp, n_nexp, TRUE); ne <- fill(n_nexp, n_exp, TRUE)
  ca <- fill(n_cases, n_controls, FALSE); co <- fill(n_controls, n_cases, FALSE)
  void2 <- .margins_void(ca, co, e, ne)
  ca[void2] <- NA_real_
  co[void2] <- NA_real_
  total <- ifelse(!is.na(e) & !is.na(ne), e + ne, total)
  list(n_exp = e, n_nexp = ne, n_cases = ca, n_controls = co, n_sample = total,
       void = void | void2)
}

# ---- printed precision -------------------------------------------------------------------
# decimals of a stored value; a whole number is read to its last nonzero digit, -1 for 450
# (printed for 447.9 with two significant digits, or for 450.0: the wider reading)
.fit_dec <- function(x) {
  vapply(x, function(v) {
    if (length(v) != 1L || is.na(v) || !is.finite(v)) return(NA_integer_)
    if (v == round(v)) {
      k <- 0L
      a <- abs(v)
      while (a > 0 && a %% 10 == 0 && k < 15L) { a <- a / 10; k <- k + 1L }
      return(-k)
    }
    .count_decimals(v)
  }, integer(1))
}

# Half a unit of the last decimal of each value, read on its own: 39.6 beside 4.22 is read to
# 0.05, not to 0.005 (a window narrower than the rounding drops the true table, audit of
# 2026-11-15, jI-03). A stored value loses its trailing zeros (0.20 arrives as 0.2), which
# makes its window wider than its rounding, never narrower. No floor of 2 decimals here,
# unlike the checks: a narrower window could drop the true table, a wider one only refuses
# more rows. Given several values, the finest of them.
.fit_pad <- function(x) {
  d <- .fit_dec(x)
  d <- d[!is.na(d)]
  if (!length(d)) return(NA_real_)
  0.5 * 10^(-max(d))
}

# natural-scale window of a printed member (on the log scale when it was printed as a log)
.fit_win <- function(v, is_log, pad) {
  if (length(v) != 1L || !is.finite(v) || !is.finite(pad)) return(c(NA_real_, NA_real_))
  rel <- 1e-9 * max(1, abs(v))
  if (isTRUE(is_log)) exp(c(v - pad - rel, v + pad + rel)) else c(v - pad - rel, v + pad + rel)
}

# the windows of the printed estimate and of the bounds of an interval (kind "ci"), each value
# within the rounding of its own decimals; with no estimate printed, it lies inside the
# interval
.fit_windows <- function(fit, ci) {
  w_est <- .fit_win(fit$est, fit$est_log, .fit_pad(fit$est))
  w_lo <- if (ci) .fit_win(fit$lo, fit$lo_log, .fit_pad(fit$lo)) else c(NA_real_, NA_real_)
  w_up <- if (ci) .fit_win(fit$up, fit$up_log, .fit_pad(fit$up)) else c(NA_real_, NA_real_)
  if (anyNA(w_est) && ci && !anyNA(w_lo) && !anyNA(w_up)) w_est <- c(w_lo[1], w_up[2])
  # A value the user printed in the other direction (reverse_user_es_crude / _adj, the
  # maintainer's answer to wB-01 of the verification of 2026-12-04): the route reads 1/x and
  # the windows are those of the values as printed, carried through 1/x, so the reversed
  # ratio keeps the precision of its printing. The lower bound of the ratio is 1/(the upper
  # bound printed), and a window that reaches 0 has no upper limit once inverted.
  if (isTRUE(fit$rev)) {
    inv <- function(w) if (anyNA(w)) w else c(1 / w[2], if (w[1] > 0) 1 / w[1] else Inf)
    return(list(est = inv(w_est), lo = inv(w_up), up = inv(w_lo)))
  }
  list(est = w_est, lo = w_lo, up = w_up)
}

# The mid-p exact and Cornfield intervals (OpenEpi, Epi Info, Stata cc) are not read: the
# maintainer kept the four printings W, S, E, P on 2026-11-15. Set to TRUE to read them too
# (measured: about 3 more points of refusals, and no ratio kept wrong on those printings).
.fit_more_methods <- FALSE

.fit_tol_r <- 1.5 * .Machine$double.eps^0.25   # uniroot()'s default tolerance, with a margin
.fit_w_exact <- function(B) .fit_tol_r * pmax(1, B)^2
.fit_w_prof <- function(B) 3e-3 * B

# ---- the four printed triplets of a table ---------------------------------------------------
# rows of a table in either orientation: x11 + x12 = r1, x21 + x22 = r2; the odds ratio is
# x11 x22 / (x12 x21) in both, and every statistic used below is symmetric in the transpose

.fit_woolf <- function(x11, x12, x21, x22, z) {
  k <- 0.5 * (x11 == 0 | x12 == 0 | x21 == 0 | x22 == 0)
  o <- (x11 + k) * (x22 + k) / ((x12 + k) * (x21 + k))
  s <- sqrt(1 / (x11 + k) + 1 / (x12 + k) + 1 / (x21 + k) + 1 / (x22 + k))
  list(or = o, se = s, lo = o * exp(-z * s), up = o * exp(z * s))
}

# ---- vectorised statistics of candidate tables ----------------------------------------------
# The a-cell of the table that keeps the margins (rows r1, r2, first column m) and has odds
# ratio psi: the root of the quadratic of .solve_2x2_from_or() inside the support, NA if none
.fit_f11 <- function(r1, r2, m, psi) {
  n <- max(length(r1), length(r2), length(m), length(psi))
  r1 <- rep_len(r1, n); r2 <- rep_len(r2, n); m <- rep_len(m, n); psi <- rep_len(psi, n)
  lo <- pmax(0, m - r2); hi <- pmin(r1, m)
  A <- 1 - psi; B <- psi * (m + r1) + r2 - m; C <- -psi * m * r1
  D <- B^2 - 4 * A * C
  sq <- sqrt(pmax(D, 0))
  den <- -B - sq
  r_1 <- ifelse(den != 0, 2 * C / den, NA_real_)          # stable form of (-B + sq) / (2A)
  r_2 <- ifelse(abs(A) > 1e-12, (-B - sq) / (2 * A), NA_real_)
  r_3 <- ifelse(abs(A) > 1e-12, (-B + sq) / (2 * A), -C / B)
  inside <- function(r) !is.na(r) & is.finite(r) & r > lo & r < hi
  out <- ifelse(inside(r_1), r_1, ifelse(inside(r_3), r_3, ifelse(inside(r_2), r_2, NA_real_)))
  out[!is.finite(D) | D < 0 | !is.finite(psi) | psi <= 0] <- NA_real_
  out
}

# profile deviance of the log odds ratio at psi (NA where the fitted table does not exist)
.fit_dev <- function(x11, x12, x21, x22, psi) {
  r1 <- x11 + x12; r2 <- x21 + x22; m <- x11 + x21
  f11 <- .fit_f11(r1, r2, m, psi)
  t <- function(x, f) ifelse(x > 0, x * log(x / f), 0)
  2 * (t(x11, f11) + t(x12, r1 - f11) + t(x21, m - f11) + t(x22, r2 - m + f11))
}

# Cornfield's statistic at psi, (x11 - A(psi) - shift) / sqrt(V(psi)); it falls as psi rises
.fit_corn <- function(x11, x12, x21, x22, psi, shift) {
  r1 <- x11 + x12; r2 <- x21 + x22; m <- x11 + x21
  f11 <- .fit_f11(r1, r2, m, psi)
  (x11 - f11 - shift) * sqrt(1 / f11 + 1 / (r1 - f11) + 1 / (m - f11) + 1 / (r2 - m + f11))
}

# p-values of the Pearson, Yates and likelihood-ratio tests (columns), vectorised
.fit_p_tests <- function(x11, x12, x21, x22) {
  cbind(.fit_p_test(x11, x12, x21, x22, "pearson"), .fit_p_test(x11, x12, x21, x22, "yates"),
        .fit_p_test(x11, x12, x21, x22, "lr"))
}

# one of them, for the searches that read one test at a time
.fit_p_test <- function(x11, x12, x21, x22, test) {
  r1 <- x11 + x12; r2 <- x21 + x22; m <- x11 + x21; N <- r1 + r2
  if (test == "lr") {
    t <- function(x, e) ifelse(x > 0, x * log(x / e), 0)
    g2 <- 2 * (t(x11, r1 * m / N) + t(x12, r1 * (N - m) / N) + t(x21, r2 * m / N) +
                 t(x22, r2 * (N - m) / N))
    return(stats::pchisq(g2, 1, lower.tail = FALSE))
  }
  den <- r1 * r2 * m * (N - m)
  dif <- abs(x11 * x22 - x12 * x21) / N
  if (test == "yates") dif <- dif - pmin(0.5, dif)
  stats::pchisq(dif^2 * N^3 / den, 1, lower.tail = FALSE)
}

# Fisher's two-sided p-value of one table (R's rule: tables no more probable than it)
.fit_p_fisher <- function(x11, r1, r2, m) {
  s <- max(0, m - r2):min(r1, m)
  d <- stats::dhyper(s, r1, r2, m)
  min(1, sum(d[d <= d[s == x11] * (1 + 1e-7)]))
}

# does a printed p-value (a bound when it looks like one) match any of these?
.fit_p_hit <- function(pv, p) {
  pad <- .fit_pad(p) + 1e-12
  hit <- if (.pval_is_bound(p)) pv <= p + pad else abs(pv - p) <= pad
  !is.na(hit) & hit
}

# ---- the candidate tables, run by run ------------------------------------------------------
# Rows of a table in either orientation: x11 + x12 = r1, x21 + x22 = r2, column total
# m = x11 + x21. The candidate tables are not enumerated. For each value of x11, the tables
# that matter form runs of consecutive x21, and every reading used below is monotone in x21
# along a run, for a fixed x11:
#   - the sample odds ratio, the Woolf bounds and the risk ratio fall (cells of at least 1);
#   - the profile deviance at a fixed odds ratio falls below the estimate and rises above it;
#   - the conditional mean and the exact tails rise with m (the noncentral hypergeometric is
#     stochastically increasing in m), so the conditional MLE falls;
#   - the Pearson, Yates and likelihood-ratio statistics fall towards OR = 1 on each side of
#     it, and so does the Woolf Wald statistic while |log OR| <= 2;
#   - the Woolf variance is convex, with its minimum at x21 = r2 / 2.
# A reading is then a sub-run found by bisection, and a row costs about r1 log(r2)
# evaluations of a formula, against one per table before (r1 x r2 x the relative width of
# the printed window / 6 tables). Checked on every table of nine pairs of margins
# (audit/2026-11-15-diff-audit/fix/C1/02_monotone_checks.R). Exact tails and conditional
# means are evaluated only where the support of the table has at most 2000 values, as before:
# the conditional MLE costs one or two means of that support per x11 next to C, read together
# (about r1 x 2000 operations; .fit_gallop_first_v()), and the exact bounds one tail per
# table of the sets found. Fisher's p-value is not monotone (discrete), so it is read table by
# table, and so is the Woolf Wald statistic beyond |log OR| = 2: a row that would read more
# than .fit_max_tables tables that way (a tenth of it, or .fit_max_work values of support,
# for Fisher's test) is refused as too large to rebuild, and so is a margin above
# .fit_max_margin.
.fit_max_margin <- 5e6
.fit_max_tables <- 2e6
.fit_max_work <- 2e7
# the largest support (number of values of x11 given the margins and m) on which the exact
# tails and the conditional MLE are read. Beyond it a table printed with an exact interval is
# not read, and a row whose values no Woolf reading gives back is refused as too large rather
# than kept on another reading (broad audit of 59f8bb0, hA-05)
.fit_exact_support <- 2000

# gA-01 (verification of the broad audit, 2026-11-17). A table beyond .fit_exact_support is
# not read by its exact interval, so the reconstruction asks whether its exact interval could be
# the printed one, from its cells (.fit_width_unread()). With S = 1/a + 1/b + 1/c + 1/d and
# q = sqrt(S), the log-width of the exact interval over the Woolf one (2 z q) lies between
# 1 + q / (2 z) - 0.104 S and 1 + q / (2 z) + 0.121 S: the term q / (2 z) is the discreteness
# of the exact tails (each bound moves out by half a step of the first cell, S / 2 on the log
# scale). The mid-p width lies between 1 and 1 + 0.171 S times the Woolf one, and the
# conditional MLE within 0.256 S of the sample odds ratio on the log scale. Measured on 22 800
# tables with both rows (or every margin) of at least 1000 or 2000 and every cell from 1 up
# (q from 0.004 to 1.5, support 3 to 907 393), the intervals solved to 1e-12 on the log scale
# (audit/2026-11-16-audit-large/fix2/L1/01_width_ratio.R, out/02_envelope*.txt). The bounds
# keep about twice the measured distance to the limit 1 + q / (2 z). The tables the bounds are
# read on have both rows above 2000, so q stays below 1.42. Before, a table beyond the support
# was admitted when its Woolf width was 0.7 to 1.8 times the printed one (a prefilter measured
# on small tables), and rows whose own table was read and gave the values back were refused
# (RR 3.65 on 2105/6104 against 163/1726 printed by fisher.test(), gA-01).
.fit_unread_k0 <- 1 / (2 * stats::qnorm(.975))
.fit_unread_exact <- c(lo = 0.2, hi = 0.25)
.fit_unread_midp <- c(lo = 0.05, hi = 0.35)
.fit_unread_cmle <- 0.5
.fit_unread_q_max <- 1.5

# smallest x in [lo, hi] where pred is TRUE, for pred FALSE then TRUE along x (hi + 1 when
# none), vectorised over runs: pred(i, x) evaluates the runs i at the positions x
.fit_first_true <- function(lo, hi, pred) {
  a <- lo
  b <- hi + 1
  act <- which(a < b)
  while (length(act)) {
    m <- a[act] + (b[act] - a[act]) %/% 2
    p <- pred(act, m)
    p <- !is.na(p) & p
    b[act[p]] <- m[p]
    a[act[!p]] <- m[!p] + 1
    act <- act[a[act] < b[act]]
  }
  b
}

# largest x in [lo, hi] where pred is TRUE, for pred TRUE then FALSE (lo - 1 when none)
.fit_last_true <- function(lo, hi, pred) {
  .fit_first_true(lo, hi, function(i, x) { p <- pred(i, x); is.na(p) | !p }) - 1
}

# The same search, outwards from s for each run (the walk of the conditional MLE), a few
# evaluations when the answer is near s: from s the step doubles down the run while pred
# holds (up the run while it does not), then a bisection closes the last step. The runs step
# together, and pred(i, x) evaluates the runs i at the positions x in one call (the
# conditional means of all of them), so a row costs a few dozen calls rather than one per
# step and run. `neg` reads the negation of pred (TRUE then FALSE, for the last TRUE); p0,
# when given, is pred at the start s of each run (NA when not known).
.fit_gallop_first_v <- function(lo, hi, s, pred, neg = FALSE, p0 = NULL) {
  n <- length(lo)
  res <- hi + 1
  if (!n) return(res)
  ev <- function(i, x) { p <- pred(i, x); (!is.na(p) & p) != neg }
  s <- pmin(pmax(s, lo), hi)
  live <- which(lo <= hi)
  a <- b <- step <- numeric(n)
  phase <- integer(n)   # 1 galloping down, 2 galloping up, 3 bisecting, 0 done
  if (length(live)) {
    known <- if (is.null(p0)) rep(NA, n) else rep_len(p0, n)
    t0 <- rep(NA, n)
    k <- live[!is.na(known[live])]
    t0[k] <- (known[k] %in% TRUE) != neg
    k <- live[is.na(known[live])]
    if (length(k)) t0[k] <- ev(k, s[k])
    up <- live[t0[live]]
    dn <- live[!t0[live]]
    b[up] <- s[up]; a[up] <- lo[up]; step[up] <- 1; phase[up] <- 1L
    a[dn] <- s[dn] + 1; b[dn] <- hi[dn] + 1; step[dn] <- 1; phase[dn] <- 2L
  }
  repeat {
    p1 <- which(phase == 1L); p2 <- which(phase == 2L); p3 <- which(phase == 3L)
    # the steps that leave the range go to the bisection, those that ended it are done
    q1 <- b[p1] - step[p1]
    out1 <- q1 < lo[p1]; phase[p1[out1]] <- 3L
    p1 <- p1[!out1]; q1 <- q1[!out1]
    q2 <- a[p2] + step[p2] - 1
    out2 <- q2 > hi[p2]; phase[p2[out2]] <- 3L
    p2 <- p2[!out2]; q2 <- q2[!out2]
    fin <- p3[a[p3] >= b[p3]]
    res[fin] <- b[fin]; phase[fin] <- 0L
    p3 <- p3[a[p3] < b[p3]]
    q3 <- a[p3] + (b[p3] - a[p3]) %/% 2
    idx <- c(p1, p2, p3)
    if (!length(idx)) {
      fin <- which(phase == 3L)
      if (!length(fin)) break
      next
    }
    v <- ev(idx, c(q1, q2, q3))
    v1 <- v[seq_along(p1)]; v2 <- v[length(p1) + seq_along(p2)]
    v3 <- v[length(p1) + length(p2) + seq_along(p3)]
    # down: a TRUE moves the end down and doubles the step, a FALSE ends the gallop
    b[p1[v1]] <- q1[v1]; step[p1[v1]] <- step[p1[v1]] * 2
    a[p1[!v1]] <- q1[!v1] + 1; phase[p1[!v1]] <- 3L
    # up: a TRUE ends the gallop, a FALSE moves the start up and doubles the step
    b[p2[v2]] <- q2[v2]; phase[p2[v2]] <- 3L
    a[p2[!v2]] <- q2[!v2] + 1; step[p2[!v2]] <- step[p2[!v2]] * 2
    b[p3[v3]] <- q3[v3]; a[p3[!v3]] <- q3[!v3] + 1
  }
  res
}

.fit_gallop_last_v <- function(lo, hi, s, pred, p0 = NULL) {
  .fit_gallop_first_v(lo, hi, s, pred, neg = TRUE, p0 = p0) - 1
}

# A set of tables: runs of x21 (lo to hi) at one x11 each. g is the place of a run in the
# order the tables were read in: 0 the tables whose sample OR lies in the window (by x11,
# then x21), 1 the tables with an empty cell (zi: their place), 2 the tables found by their
# conditional MLE only (st: where the walk along x21 started, down then up).
.fit_runs <- function(x = numeric(0), lo = numeric(0), hi = numeric(0), g = 0L,
                      zi = NA_real_, st = NA_real_) {
  n <- length(x)
  k <- which(lo <= hi)
  list(x = x[k], lo = lo[k], hi = hi[k], g = rep_len(g, n)[k], zi = rep_len(zi, n)[k],
       st = rep_len(st, n)[k])
}

.fit_runs_c <- function(...) {
  rs <- list(...)
  out <- lapply(c("x", "lo", "hi", "g", "zi", "st"), function(f) unlist(lapply(rs, `[[`, f)))
  names(out) <- c("x", "lo", "hi", "g", "zi", "st")
  if (is.null(out$x)) return(.fit_runs())
  out
}

.fit_runs_n <- function(s) sum(s$hi - s$lo + 1)

# the runs k of a set
.fit_runs_sub <- function(s, k) {
  list(x = s$x[k], lo = s$lo[k], hi = s$hi[k], g = s$g[k], zi = s$zi[k], st = s$st[k])
}

# runs cut where pred(x11, x21) changes: the sub-runs of s where a predicate holds that is
# TRUE from some x21 on (dir = "up") or up to some x21 (dir = "down"). The ends of each run
# are read first: a run that fails at the end where the predicate holds last is dropped, a
# run that holds at both ends is kept whole, and only the others are bisected.
.fit_runs_keep <- function(s, pred, dir) {
  if (!length(s$x)) return(s)
  ev <- function(x, y) { p <- pred(x, y); !is.na(p) & p }
  up <- dir == "up"
  s <- .fit_runs_sub(s, which(ev(s$x, if (up) s$hi else s$lo)))
  if (!length(s$x)) return(s)
  m <- which(!ev(s$x, if (up) s$lo else s$hi))
  if (length(m)) {
    xm <- s$x[m]
    if (up) {
      s$lo[m] <- .fit_first_true(s$lo[m] + 1, s$hi[m], function(i, y) pred(xm[i], y))
    } else {
      s$hi[m] <- .fit_last_true(s$lo[m], s$hi[m] - 1, function(i, y) pred(xm[i], y))
    }
  }
  s
}

# runs split at x21 = cut (one value per run): the part up to cut and the part after it
.fit_runs_split <- function(s, cut) {
  list(.fit_runs(s$x, s$lo, pmin(s$hi, cut), s$g, s$zi, s$st),
       .fit_runs(s$x, pmax(s$lo, cut + 1), s$hi, s$g, s$zi, s$st))
}

# the tables of a set, one row each (for the readings read table by table)
.fit_runs_tables <- function(s) {
  len <- s$hi - s$lo + 1
  if (!length(len) || !sum(len)) {
    return(data.frame(x = numeric(0), y = numeric(0), g = integer(0), zi = numeric(0),
                      st = numeric(0)))
  }
  data.frame(x = rep(s$x, len), y = sequence(len, from = s$lo), g = rep(s$g, len),
             zi = rep(s$zi, len), st = rep(s$st, len))
}

# exact tails and conditional means of the noncentral hypergeometric of x11 given the row
# margins and the column total m (lchoose computed once per row)
.fit_nchg_row <- function(r1, r2) {
  env <- new.env(parent = emptyenv())
  # lchoose(n, k) for the k asked, from a table of every k when n is not too large
  lch <- function(n, k, nm) {
    if (n > 2e6) return(lchoose(n, k))
    if (is.null(env[[nm]])) assign(nm, lchoose(n, 0:n), envir = env)
    env[[nm]][k + 1]
  }
  p_at <- function(m, psi) {
    s <- max(0, m - r2):min(r1, m)
    if (!is.finite(psi)) return(list(s = s, p = as.numeric(s == max(s))))
    if (psi <= 0) return(list(s = s, p = as.numeric(s == min(s))))
    lw <- lch(r1, s, "c1") + lch(r2, m - s, "c2") + s * log(psi)
    w <- exp(lw - max(lw))
    list(s = s, p = w / sum(w))
  }
  list(
    size = function(m) pmin(r1, m) - pmax(0, m - r2) + 1,
    # the conditional means for many column totals at once (psi above 0 and finite). One
    # total at a time: a matrix of the padded supports was slower and gave the same bits
    # (audit/2026-11-15-diff-audit/fix/C1/10_bench_mean.R)
    mean_many = function(m, psi) {
      lp <- log(psi)
      vapply(m, function(mm) {
        s <- max(0, mm - r2):min(r1, mm)
        lw <- lch(r1, s, "c1") + lch(r2, mm - s, "c2") + s * lp
        w <- exp(lw - max(lw))
        sum(s * (w / sum(w)))
      }, numeric(1))
    },
    upper = function(x11, m, psi, mid = FALSE) {
      q <- p_at(m, psi)
      if (mid) sum(q$p[q$s > x11]) + 0.5 * sum(q$p[q$s == x11]) else sum(q$p[q$s >= x11])
    },
    lower = function(x11, m, psi, mid = FALSE) {
      q <- p_at(m, psi)
      if (mid) sum(q$p[q$s < x11]) + 0.5 * sum(q$p[q$s == x11]) else sum(q$p[q$s <= x11])
    }
  )
}

# the place of a set of tables in the order they were read: g, then x11 (or zi), then x21
# (down from st, then up, for g = 2)
.fit_order_key <- function(g, x, y, zi, st, r2) {
  k2 <- ifelse(g == 1, zi, x)
  k3 <- ifelse(g == 2, ifelse(y <= st, st - y, r2 + 1 + y), ifelse(g == 1, 0, y))
  order(g, k2, k3)
}

# the first table of a set in the order of reading
.fit_first_table <- function(s, r2) {
  if (!length(s$x)) return(NULL)
  y <- ifelse(s$g == 2 & s$lo <= s$st, pmin(s$hi, s$st), s$lo)
  t <- data.frame(x = s$x, y = y, g = s$g, zi = s$zi, st = s$st)
  t[.fit_order_key(t$g, t$x, t$y, t$zi, t$st, r2)[1], , drop = FALSE]
}

# Among a set, the table whose variance (var_of: Woolf or Katz, a function of x and y) is
# nearest `v`, the first in the order of reading on a tie (the first table when `v` is not
# finite). The variance is convex or concave in x21 along a run, with its turning point at
# `turn` (one per run): the nearest table is at an end of the run, beside the turning point
# or beside a root of var = v (`roots`, two per run).
.fit_pick <- function(s, v, var_of, turn, roots, r2) {
  if (!length(s$x)) return(NULL)
  if (!is.finite(v)) return(.fit_first_table(s, r2))
  rt <- roots(s)
  y <- c(s$lo, s$hi, floor(turn), ceiling(turn), floor(rt[, 1]), ceiling(rt[, 1]),
         floor(rt[, 2]), ceiling(rt[, 2]))
  idx <- rep(seq_along(s$x), 8L)
  y <- pmin(pmax(y, s$lo[idx]), s$hi[idx])
  ok <- which(is.finite(y))
  gval <- rep(NA_real_, length(y))
  gval[ok] <- (var_of(s$x[idx[ok]], y[ok]) - v)^2
  if (!any(is.finite(gval))) return(.fit_first_table(s, r2))
  b <- which(is.finite(gval) & gval == min(gval[is.finite(gval)]))
  t <- data.frame(x = s$x[idx[b]], y = y[b], g = s$g[idx[b]], zi = s$zi[idx[b]],
                  st = s$st[idx[b]])
  t[.fit_order_key(t$g, t$x, t$y, t$zi, t$st, r2)[1], , drop = FALSE]
}

# The tables with an empty cell of the margins n1, n2 (cells x, y in the first column), in
# the order they are read: (0, y) and (n1, y) for y = 0 to n2, then (x, 0) and (x, n2) for
# x = 1 to n1 - 1, without the two tables of an empty column. `val` is the ratio read on them
# (0.5 added to every cell): it falls along y on the first two and rises along x on the
# other two, so the ones in the window w are found by bisection.
.fit_zero_tables <- function(n1, n2, val, w) {
  one <- function(len, f, rising) {
    if (len <= 0) return(numeric(0))
    lo <- 0; hi <- len - 1
    if (rising) {
      a <- .fit_first_true(lo, hi, function(i, k) f(k) >= w[1])
      b <- .fit_last_true(lo, hi, function(i, k) f(k) <= w[2])
    } else {
      a <- .fit_first_true(lo, hi, function(i, k) f(k) <= w[2])
      b <- .fit_last_true(lo, hi, function(i, k) f(k) >= w[1])
    }
    if (a > b) numeric(0) else seq(a, b)
  }
  ya <- one(n2, function(k) val(0, k + 1), FALSE) + 1        # (0, 1..n2)
  yb <- one(n2, function(k) val(n1, k), FALSE)               # (n1, 0..n2 - 1)
  xc <- one(n1 - 1, function(k) val(k + 1, 0), TRUE) + 1     # (1..n1 - 1, 0)
  xd <- one(n1 - 1, function(k) val(k + 1, n2), TRUE) + 1    # (1..n1 - 1, n2)
  first <- data.frame(x = c(rep(0, length(ya)), rep(n1, length(yb))), y = c(ya, yb),
                      side = c(rep(0, length(ya)), rep(1, length(yb))))
  first <- first[order(first$y, first$side), c("x", "y"), drop = FALSE]
  out <- rbind(first, data.frame(x = xc, y = rep(0, length(xc))),
               data.frame(x = xd, y = rep(n2, length(xd))))
  rownames(out) <- NULL
  out
}

# Tables read one by one (a reading with no monotone form along x21), at most .fit_max_tables
# of them: the runs (of one table each) where `pred` holds, or NULL when the set is too large
.fit_read_tables <- function(s, pred) {
  n <- .fit_runs_n(s)
  if (n > .fit_max_tables) return(NULL)
  t <- .fit_runs_tables(s)
  if (!nrow(t)) return(.fit_runs())
  k <- which(pred(t$x, t$y))
  .fit_runs(t$x[k], t$y[k], t$y[k], t$g[k], t$zi[k], t$st[k])
}

# the p-values of the Wald, Pearson, Yates and likelihood-ratio tests of the tables (x, y):
# `tab(x, y)` gives the cells as .fit_p_tests() reads them (rows x11 + x12 and x21 + x22),
# `wald(x, y)` the Wald statistic
.fit_p_four <- function(x, y, tab, wald) {
  k <- tab(x, y)
  cbind(2 * pnorm(-abs(wald(x, y))), .fit_p_tests(k[[1]], k[[2]], k[[3]], k[[4]]))
}

# the k-th column of .fit_p_four() alone (1 Wald, 2 Pearson, 3 Yates, 4 likelihood ratio),
# with the same arithmetic: a search reads one test at a time
.fit_p_one <- function(x, y, k, tab, wald) {
  if (k == 1) return(2 * pnorm(-abs(wald(x, y))))
  q <- tab(x, y)
  .fit_p_test(q[[1]], q[[2]], q[[3]], q[[4]], c("pearson", "yates", "lr")[k - 1])
}

# The tables of a set whose p-value, by one of the four tests, is the printed one (a bound
# read as "at most"). Each statistic falls towards the ratio 1 on each side of it, so along
# a run of x21 a p-value rises up to `cut` (the last x21 on the side of a ratio above 1) and
# falls after it; the Wald statistic only while `wald_mono` (|log OR| <= 2 on the window).
# NULL when the tables read one by one are too many.
.fit_p_runs <- function(s, p, tab, wald, cut, wald_mono) {
  pad <- .fit_pad(p) + 1e-12
  bound <- .pval_is_bound(p)
  pieces <- .fit_runs_split(s, cut)
  hit <- .fit_runs()
  for (k in 1:4) {
    pv <- function(x, y) .fit_p_one(x, y, k, tab, wald)
    if (k == 1 && !wald_mono) {
      h <- .fit_read_tables(s, function(x, y) .fit_p_hit(pv(x, y), p))
      if (is.null(h)) return(NULL)
      hit <- .fit_runs_c(hit, h)
      next
    }
    for (side in 1:2) {
      # the p-value rises along x21 on the first piece and falls on the second
      rise <- side == 1
      h <- .fit_runs_keep(pieces[[side]], function(x, y) pv(x, y) - p <= pad,
                          if (rise) "down" else "up")
      if (!bound) {
        h <- .fit_runs_keep(h, function(x, y) p - pv(x, y) <= pad, if (rise) "up" else "down")
      }
      hit <- .fit_runs_c(hit, h)
    }
  }
  hit
}

# the tables (x, y) one of whose four p-values is the printed one
.fit_p_any <- function(x, y, p, tab, wald) {
  if (!length(x)) return(logical(0))
  pv <- .fit_p_four(x, y, tab, wald)
  rowSums(matrix(.fit_p_hit(pv, p), nrow = nrow(pv))) > 0
}

# Fisher's two-sided p-value of a table (.fit_p_fisher()), the hypergeometric of its margins
# computed once for all the tables that share them
.fit_fisher_cache <- function() {
  cache <- new.env(parent = emptyenv())
  function(x11, r1, r2, m) {
    vapply(seq_along(x11), function(j) {
      key <- paste(r1[j], r2[j], m[j])
      q <- cache[[key]]
      if (is.null(q)) {
        s <- max(0, m[j] - r2[j]):min(r1[j], m[j])
        q <- list(s = s, d = stats::dhyper(s, r1[j], r2[j], m[j]))
        assign(key, q, envir = cache)
      }
      min(1, sum(q$d[q$d <= q$d[q$s == x11[j]] * (1 + 1e-7)]))
    }, numeric(1))
  }
}

# Fisher's test, table by table, on `cand` (the tables outside the band of H, in the order
# of reading): with H not empty the first table that fits makes the answer ambiguous; with H
# empty the first one is kept, and any other one outside its 10% band makes it ambiguous.
# `work(x, y)` is the cost of the tables (their supports): above .fit_max_work, or with more
# than a tenth of .fit_max_tables tables, too large.
.fit_fisher_stage <- function(cand, H, hit_fn, ratio_at, r2, status_of, work) {
  n <- .fit_runs_n(cand)
  if (!n) return(list(status = status_of(H), H = H))
  if (n > .fit_max_tables / 10) return(list(status = "too_large", H = H))
  t <- .fit_runs_tables(cand)
  if (sum(work(t$x, t$y)) > .fit_max_work) return(list(status = "too_large", H = H))
  t <- t[.fit_order_key(t$g, t$x, t$y, t$zi, t$st, r2), , drop = FALSE]
  hit <- hit_fn(t$x, t$y)
  if (!any(hit)) return(list(status = status_of(H), H = H))
  if (.fit_runs_n(H)) return(list(status = "ambiguous", H = H))
  j <- which(hit)[1]
  H <- .fit_runs(t$x[j], t$y[j], t$y[j], t$g[j], t$zi[j], t$st[j])
  r1 <- ratio_at(t$x[j], t$y[j])
  rest <- which(hit)[-1]
  rr <- ratio_at(t$x[rest], t$y[rest])
  out <- rr < r1 / 1.10 * (1 - 1e-12) | rr > r1 * 1.10 * (1 + 1e-12)
  list(status = if (any(out)) "ambiguous" else "ok", H = H)
}

# the probability of the quantile of the interval of a row (.975 for a 95% one), and the normal
# quantiles its Woolf or Katz interval is read on: the exact one, and the ones used by hand, at 2
# and 3 decimals (1.96 for 95%, 2.58 and 2.576 for 99%, 1.64 and 1.645 for 90%)
.fit_p <- function(fit) if (is.null(fit$p) || is.na(fit$p)) .975 else fit$p
.fit_z <- function(p) { z <- stats::qnorm(p); unique(c(z, round(z, 2), round(z, 3))) }

# ---- odds ratio: the tables that give the printed values back --------------------------------
# The readings run in stages, the cheap ones first, and the set of tables found stops at the
# first disagreement beyond 10%: nothing can then undo "ambiguous". After the Woolf and
# profile readings, the costlier ones (Cornfield, the exact intervals, Fisher's test) are read
# only on the tables whose ratio lies outside the 10% band of the tables already found: a
# table inside it is skipped, so the table kept is within 10% of every table found.
#
# @param r1,r2 the row margins (the arm sizes, or the numbers of cases and controls)
# @param orient "exp" or "cases": which cells of the rows are a, b, c, d
# @param v the reported variance of the log odds ratio, for the choice among the tables
# @return list(status = "ok" / "ambiguous" / "none" / "too_large", table = the cells of the
#   table kept or NULL, rr = the range of the risk ratios of the tables found)
.fit_or_tables <- function(fit, r1, r2, orient, v = NA_real_) {
  # `detail` "read" on a refusal as too large: a table read by its exact interval gives the
  # values back, others could and are not read (gA-01, for the text of the refusal)
  res <- function(status, table = NULL, rr = c(NA_real_, NA_real_), detail = NA_character_) {
    list(status = status, table = table, rr = rr, detail = detail)
  }
  if (!is.finite(r1) || !is.finite(r2)) return(res("none"))
  r1 <- round(r1); r2 <- round(r2)
  if (r1 < 1 || r2 < 1) return(res("none"))
  if (max(r1, r2) > .fit_max_margin) return(res("too_large"))
  kind <- fit$kind
  if (is.null(kind) || is.na(kind)) kind <- "se"
  ci <- identical(kind, "ci")
  win <- .fit_windows(fit, ci)
  w_est <- win$est; w_lo <- win$lo; w_up <- win$up
  has_lo <- !anyNA(w_lo); has_up <- !anyNA(w_up)
  if (anyNA(w_est)) return(res("none"))
  w_est[1] <- max(w_est[1], 0)
  if (w_est[2] <= 0) return(res("none"))
  in_w <- function(x, w) !is.na(x) & x >= w[1] & x <= w[2]

  # hA-02 (broad audit of 59f8bb0). x11 walks the first row, and the walk of the conditional
  # MLE reads, for each x11, a support of at most the second margin: with a first margin of
  # 200 000 and a second of 1500 every x11 was read (13 s a row by default, 74 s under
  # metaumbrella_exp). Above .fit_exact_support, a first margin larger than the second is
  # walked as the second row of the table turned 180 degrees, (a, b, c, d) -> (d, c, b, a):
  # the odds ratio, its intervals, the conditional MLE, the p-values and the variances are those
  # of the same table, and the risk ratio still falls along x21, so every reading below is
  # unchanged. The cells are read back in the order of the rows given (`cells()`). Only the
  # order in which tables are read changes, on these rows only.
  rot <- r1 > r2 && r1 > .fit_exact_support
  if (rot) { r0 <- r1; r1 <- r2; r2 <- r0 }
  cells <- function(x, y) {
    if (rot) {
      # x is d and y the cell beside a in its row: b (arms) or c (cases and controls)
      if (orient == "exp") list(a = r2 - y, b = y, c = r1 - x, d = x)
      else list(a = r2 - y, b = r1 - x, c = y, d = x)
    } else if (orient == "exp") list(a = x, b = r1 - x, c = y, d = r2 - y)
    else list(a = x, b = y, c = r1 - x, d = r2 - y)
  }
  rr_at <- function(x, y) { k <- cells(x, y); .fit_rr_of(k$a, k$b, k$c, k$d) }
  wo_at <- function(x, y, z) .fit_woolf(x, r1 - x, y, r2 - y, z)
  tab <- function(x, y) list(x, r1 - x, y, r2 - y)
  wald <- function(x, y) { w <- wo_at(x, y, 1); log(w$or) / w$se }
  # the same on the tables with every cell above 0 (k = 0 in .fit_woolf(), same arithmetic):
  # the odds ratio, and a Woolf bound (sgn -1 the lower, 1 the upper)
  or_run <- function(x, y) x * (r2 - y) / ((r1 - x) * y)
  bound_run <- function(x, y, z, sgn) {
    or_run(x, y) * exp(sgn * z * sqrt(1 / x + 1 / (r1 - x) + 1 / y + 1 / (r2 - y)))
  }

  # -- C: for each x11, the run of x21 that the window gives on the continuous scale; S: the
  # tables of C (every cell above 0) whose sample OR lies in the window
  x11 <- seq_len(r1 - 1)
  c_of <- function(psi) x11 * r2 / (x11 + psi * (r1 - x11))
  c_lo <- pmax(1, ceiling(c_of(w_est[2]) - 1e-9))
  c_hi <- pmin(r2 - 1, floor(if (w_est[1] > 0) c_of(w_est[1]) + 1e-9 else r2 - 1))
  C <- .fit_runs(x11, c_lo, c_hi)
  S <- .fit_runs_keep(C, function(x, y) or_run(x, y) <= w_est[2], "up")
  S <- .fit_runs_keep(S, function(x, y) or_run(x, y) >= w_est[1], "down")
  # the tables with an empty cell, read the W way (0.5 added to every cell)
  Z <- .fit_zero_tables(r1, r2, function(x, y) wo_at(x, y, 1)$or, w_est)
  z_take <- function(k) .fit_runs(Z$x[k], Z$y[k], Z$y[k], 1L, k)
  Zr <- z_take(seq_len(nrow(Z)))

  # -- the set found so far, its range of risk ratios, the tables outside its 10% band
  H <- .fit_runs()
  rng <- function(s) {
    if (!length(s$x)) return(c(NA_real_, NA_real_))
    c(min(rr_at(s$x, s$hi)), max(rr_at(s$x, s$lo)))
  }
  bad <- function(s) {
    r <- rng(s)
    .fit_runs_n(s) > 1 && r[2] / r[1] > 1.10 + 1e-12
  }
  status_of <- function(s) if (!.fit_runs_n(s)) "none" else if (bad(s)) "ambiguous" else "ok"
  open <- function(s) {
    if (!.fit_runs_n(H) || !length(s$x)) return(s)
    r <- rng(H)
    hi_t <- r[1] * 1.10 * (1 + 1e-12); lo_t <- r[2] / 1.10 * (1 - 1e-12)
    .fit_runs_c(.fit_runs_keep(s, function(x, y) rr_at(x, y) > hi_t, "down"),
                .fit_runs_keep(s, function(x, y) rr_at(x, y) < lo_t, "up"))
  }
  done <- function(status, detail = NA_character_) {
    if (status != "ok") return(res(status, NULL, rng(H), detail))
    var_of <- function(x, y) { k <- cells(x, y); .fit_woolf(k$a, k$b, k$c, k$d, 1)$se^2 }
    roots <- function(s) {
      tt <- v - (1 / s$x + 1 / (r1 - s$x))
      disc <- r2^2 - 4 * r2 / tt
      sq <- ifelse(is.finite(tt) & tt > 0 & disc >= 0, sqrt(pmax(disc, 0)), NA_real_)
      cbind((r2 - sq) / 2, (r2 + sq) / 2)
    }
    best <- .fit_pick(H, v, var_of, rep(r2 / 2, length(H$x)), roots, r2)
    k <- cells(best$x, best$y)
    res("ok", data.frame(n_cases_exp = k$a, n_cases_nexp = k$c, n_controls_exp = k$b,
                         n_controls_nexp = k$d), rng(H))
  }

  # -- E: the tables whose conditional MLE lies in the window: for each x11 a run of x21 (the
  # MLE falls along x21), walked from the middle of the window, for the x11 whose first table
  # has at most 2000 values of support (and, for an interval, a Woolf width the printed one
  # can have). Only the tables E adds to S are returned: those of C that S does not hold (read
  # in the order of C), and those beyond C (read after every table of C and every table with
  # an empty cell). With `open_only`, the tables beyond C are searched only where they lie
  # outside the 10% band of the tables found (an interval read after the found tables).
  nc <- .fit_nchg_row(r1, r2)
  # `skip` (returned): the x11 whose first table the width prefilter admits are not walked when
  # that table is beyond .fit_exact_support values of support (hA-05), so the tables of E may
  # be incomplete. gA-01: `skip` holds the tables E could add on them. Their conditional MLE
  # lies in the window, so their sample OR lies within exp(.fit_unread_cmle S) of it, S at most
  # `s_max` (.fit_width_unread()): for each such x11 the run of x21 of those sample ORs. The
  # caller keeps the ones whose cells allow the printed width (`unread()`), outside the band.
  e_sets <- function(width_ok = NULL, open_only = FALSE, s_max = .fit_unread_q_max^2) {
    lo_e <- w_est[1] - .fit_w_exact(w_est[2]); hi_e <- w_est[2] + .fit_w_exact(w_est[2])
    mid <- sqrt(max(w_est[1], 1e-12) * w_est[2])
    st <- pmin(pmax(1, round(c_of(mid))), r2 - 1)
    ok <- if (is.null(width_ok)) rep(TRUE, length(x11)) else
      width_ok(x11, r1 - x11, st, r2 - st, loose = TRUE)
    small <- nc$size(x11 + st) <= .fit_exact_support
    xs <- x11[ok & !small]
    skip <- .fit_runs()
    if (length(xs)) {
      reach <- exp(.fit_unread_cmle * s_max)
      c_xs <- function(psi) xs * r2 / (xs + psi * (r1 - xs))
      skip <- .fit_runs(xs, pmax(1, ceiling(c_xs(hi_e * reach) - 1e-9)),
                        pmin(r2 - 1, floor(if (lo_e > 0) c_xs(lo_e / reach) + 1e-9 else r2 - 1)))
    }
    none <- list(inC = .fit_runs(), out = .fit_runs(), skip = skip)
    ok <- ok & small
    a <- x11[ok]; st <- st[ok]
    if (!length(a)) return(none)
    # E is the x21 where the MLE is at most hi_e (from some x21 on) and at least lo_e (up to
    # some x21): its part in [u, v], searched from the end of [u, v] nearest C. The tables
    # (aa, cc) are read together, one call of the conditional means per step of the search.
    in_hi <- function(cc, aa) {
      if (hi_e >= Inf) return(rep(TRUE, length(cc)))
      nc$mean_many(aa + cc, hi_e) >= aa - 1e-12
    }
    in_lo <- function(cc, aa) {
      if (lo_e <= 0) return(rep(TRUE, length(cc)))
      nc$mean_many(aa + cc, lo_e) <= aa + 1e-12
    }
    ph <- function(A) function(i, x) in_hi(x, A[i])
    pl <- function(A) function(i, x) in_lo(x, A[i])
    mc <- match(a, C$x); ms <- match(a, S$x)
    clo <- C$lo[mc]; chi <- C$hi[mc]; slo <- S$lo[ms]; shi <- S$hi[ms]
    # with open_only, the x21 outside the band of the tables found: up to p1 (risk ratio
    # above the band) and from p2 (below it)
    p1 <- rep(r2 - 1, length(a)); p2 <- rep(1, length(a))
    if (open_only && .fit_runs_n(H)) {
      r <- rng(H)
      hi_t <- r[1] * 1.10 * (1 + 1e-12); lo_t <- r[2] / 1.10 * (1 - 1e-12)
      ones <- rep(1, length(a)); ends <- rep(r2 - 1, length(a))
      p1 <- .fit_last_true(ones, ends, function(i, y) rr_at(a[i], y) > hi_t)
      p2 <- .fit_first_true(ones, ends, function(i, y) rr_at(a[i], y) < lo_t)
    }
    # the parts of x21 searched, in the order they were read (by x11, then part). An x11 with
    # no table of C is walked from st over the whole range (part 0). The others are searched
    # below C from the upper end (`top`) and above C from the lower end, in two parts each
    # with open_only (inside and outside the band of the tables found).
    free <- which(is.na(mc)); jf <- which(!is.na(mc))
    below <- clo - 1; above <- chi + 1
    if (open_only && .fit_runs_n(H)) {
      m1 <- pmin(p1, below); m2 <- pmin(p1, r2 - 1)
      pj <- rep(jf, 4); part <- rep(1:4, each = length(jf))
      pu <- c(rep(1, length(jf)), pmax(p2, 1, m1 + 1)[jf], above[jf], pmax(p2, above, m2 + 1)[jf])
      pv <- c(m1[jf], below[jf], m2[jf], rep(r2 - 1, length(jf)))
    } else {
      pj <- rep(jf, 2); part <- rep(1:2, each = length(jf))
      pu <- c(rep(1, length(jf)), above[jf]); pv <- c(below[jf], rep(r2 - 1, length(jf)))
    }
    ptop <- part <= if (open_only && .fit_runs_n(H)) 2 else 1
    k <- which(pu <= pv)
    pj <- pj[k]; part <- part[k]; pu <- pu[k]; pv <- pv[k]; ptop <- ptop[k]
    plo <- pv + 1; phi <- pv   # empty until found
    aa <- a[pj]
    tp <- which(ptop); bt <- which(!ptop)
    # The conditional MLE of a table lies between 1 and its sample OR (checked on every table
    # of fourteen pairs of margins, audit/2026-11-15-diff-audit/fix/C1/11_cmle_shrink.R), so a
    # part whose first table has a sample OR beyond the window on the side of 1, by more than
    # a relative 1e-6, holds no table of E.
    tp <- tp[!(hi_e * (1 + 1e-6) < pmin(1, or_run(aa[tp], pv[tp])))]
    bt <- bt[!(lo_e * (1 - 1e-6) > pmax(1, or_run(aa[bt], pu[bt])))]
    # A top part holds tables only if its upper end is at most hi_e, a bottom part only if its
    # lower end is at least lo_e. The predicates are monotone in x21, so the part of an x11
    # nearest C is read first and the other one only when that one holds tables.
    first_of <- function(k, key) {
      k <- k[order(pj[k], key)]
      list(lead = k[!duplicated(pj[k])], rest = k[duplicated(pj[k])])
    }
    ft <- first_of(tp, -pv[tp])
    lead <- ft$lead[in_hi(pv[ft$lead], aa[ft$lead])]
    rest <- ft$rest[pj[ft$rest] %in% pj[lead]]
    tp <- sort(c(lead, rest[in_hi(pv[rest], aa[rest])]))
    fb <- first_of(bt, pu[bt])
    lead <- fb$lead[in_lo(pu[fb$lead], aa[fb$lead])]
    rest <- fb$rest[pj[fb$rest] %in% pj[lead]]
    bt <- sort(c(lead, rest[in_lo(pu[rest], aa[rest])]))
    if (length(tp)) {
      end_lo <- in_lo(pv[tp], aa[tp])
      plo[tp] <- .fit_gallop_first_v(pu[tp], pv[tp], pv[tp], ph(aa[tp]), p0 = TRUE)
      phi[tp] <- pv[tp]
      g <- which(!end_lo)
      if (length(g)) {
        t2 <- tp[g]
        phi[t2] <- .fit_gallop_last_v(pu[t2], pv[t2], pv[t2], pl(aa[t2]), p0 = FALSE)
      }
    }
    if (length(bt)) {
      end_hi <- in_hi(pu[bt], aa[bt])
      phi[bt] <- .fit_gallop_last_v(pu[bt], pv[bt], pu[bt], pl(aa[bt]), p0 = TRUE)
      plo[bt] <- pu[bt]
      g <- which(!end_hi)
      if (length(g)) {
        b2 <- bt[g]
        plo[b2] <- .fit_gallop_first_v(pu[b2], pv[b2], pu[b2], ph(aa[b2]), p0 = FALSE)
      }
    }
    if (length(free)) {
      af <- a[free]; ones <- rep(1, length(free)); ends <- rep(r2 - 1, length(free))
      flo <- .fit_gallop_first_v(ones, ends, st[free], ph(af))
      fhi <- .fit_gallop_last_v(ones, ends, st[free], pl(af))
      pj <- c(pj, free); part <- c(part, rep(0L, length(free)))
      plo <- c(plo, flo); phi <- c(phi, fhi)
    }
    o <- order(pj, part)
    o <- o[plo[o] <= phi[o]]
    # the tables of C outside S, one by one (a table or two at most per x11)
    na_s <- is.na(ms[jf])
    f_hi <- ifelse(na_s, chi[jf], slo[jf] - 1)
    s_lo <- ifelse(na_s, 1, shi[jf] + 1); s_hi <- ifelse(na_s, 0, chi[jf])
    len <- as.vector(rbind(pmax(0, f_hi - clo[jf] + 1), pmax(0, s_hi - s_lo + 1)))
    tj <- rep(as.vector(rbind(jf, jf)), len)
    tc <- sequence(len, from = as.vector(rbind(clo[jf], s_lo)))
    k <- if (length(tc)) which(in_hi(tc, a[tj]) & in_lo(tc, a[tj])) else integer(0)
    list(inC = .fit_runs(a[tj][k], tc[k], tc[k]),
         out = .fit_runs(a[pj[o]], plo[o], phi[o], 2L, NA_real_, st[pj[o]]),
         skip = skip)
  }
  wald_mono <- w_est[1] >= exp(-2) && w_est[2] <= exp(2)

  if (kind == "or" || (kind == "pval" && !is.finite(fit$stat))) {
    H <- .fit_runs_c(S, Zr)
    if (bad(H)) return(done("ambiguous"))
    es <- e_sets()
    H <- .fit_runs_c(H, es$inC, es$out)
    return(done(status_of(H)))
  }
  if (kind %in% c("se", "t")) {
    if (kind == "se") {
      sw <- .fit_win(fit$se, FALSE, .fit_pad(fit$se))
      stat <- function(x, y) wo_at(x, y, 1)$se
      cut <- rep(floor(r2 / 2), length(S$x))   # the Woolf SE falls up to r2 / 2, then rises
    } else {
      sw <- .fit_win(abs(fit$stat), FALSE, .fit_pad(fit$stat))
      stat <- function(x, y) abs(wald(x, y))
      cut <- floor(S$x * r2 / r1)              # |z| falls towards OR = 1, then rises
    }
    if (kind == "t" && !wald_mono) {
      hit <- .fit_read_tables(S, function(x, y) in_w(stat(x, y), sw))
      if (is.null(hit)) return(res("too_large"))
    } else {
      pieces <- .fit_runs_split(S, cut)
      hit <- .fit_runs()
      for (side in 1:2) {
        fall <- side == 1
        h <- .fit_runs_keep(pieces[[side]], function(x, y) stat(x, y) <= sw[2],
                            if (fall) "up" else "down")
        h <- .fit_runs_keep(h, function(x, y) stat(x, y) >= sw[1], if (fall) "down" else "up")
        hit <- .fit_runs_c(hit, h)
      }
    }
    zs <- if (nrow(Z)) which(in_w(stat(Z$x, Z$y), sw)) else integer(0)
    H <- .fit_runs_c(hit, z_take(zs))
    return(done(status_of(H)))
  }
  if (kind == "pval") {
    p <- fit$stat
    p_runs <- function(s) .fit_p_runs(s, p, tab, wald, floor(s$x * r2 / r1), wald_mono)
    hit <- p_runs(S)
    if (is.null(hit)) return(res("too_large"))
    zs <- if (nrow(Z)) which(.fit_p_any(Z$x, Z$y, p, tab, wald)) else integer(0)
    H <- .fit_runs_c(hit, z_take(zs))
    if (bad(H)) return(done("ambiguous"))
    es <- e_sets()
    he <- p_runs(.fit_runs_c(es$inC, es$out))
    if (is.null(he)) return(res("too_large"))
    H <- .fit_runs_c(H, he)
    if (bad(H)) return(done("ambiguous"))
    fisher <- .fit_fisher_cache()
    fs <- .fit_fisher_stage(
      open(.fit_runs_c(S, Zr, es$inC, es$out)), H,
      function(x, y) .fit_p_hit(fisher(x, rep(r1, length(x)), rep(r2, length(x)), x + y), p),
      rr_at, r2, status_of, function(x, y) nc$size(x + y))
    if (fs$status == "too_large") return(res("too_large"))
    H <- fs$H
    return(done(fs$status))
  }

  # kind "ci": the estimate and both printed bounds by one of W, P, C, S, E, M
  # W, the Woolf interval at the exact normal quantile, then at 1.96 (or that of its level)
  p_ci <- .fit_p(fit)
  tail_ci <- if (p_ci == .975) 0.025 else 1 - p_ci
  for (z in .fit_z(p_ci)) {
    hit <- S
    if (has_lo) {
      hit <- .fit_runs_keep(hit, function(x, y) bound_run(x, y, z, -1) <= w_lo[2], "up")
      hit <- .fit_runs_keep(hit, function(x, y) bound_run(x, y, z, -1) >= w_lo[1], "down")
    }
    if (has_up) {
      hit <- .fit_runs_keep(hit, function(x, y) bound_run(x, y, z, 1) <= w_up[2], "up")
      hit <- .fit_runs_keep(hit, function(x, y) bound_run(x, y, z, 1) >= w_up[1], "down")
    }
    zs <- if (nrow(Z)) {
      wo <- wo_at(Z$x, Z$y, z)
      which((!has_lo | in_w(wo$lo, w_lo)) & (!has_up | in_w(wo$up, w_up)))
    } else integer(0)
    H <- .fit_runs_c(H, hit, z_take(zs))
    if (bad(H)) return(done("ambiguous"))
  }
  # a table found by the Woolf reading (hA-05: without one, an exact reading that could not be
  # made leaves the row refused)
  w_found <- .fit_runs_n(H) > 0
  # P, the profile-likelihood interval: the deviance falls to 0 at the estimate and crosses
  # qchisq(.95, 1) at each bound; then C, Cornfield's interval, with and without the
  # continuity correction (Stata cc, Epi Info), when .fit_more_methods. Each bound is read
  # as two conditions at the ends of its window, one holding up to some x21 and one from
  # some x21 on.
  bounded <- function(s, lo_down, lo_up, up_down, up_up) {
    if (has_lo) s <- .fit_runs_keep(.fit_runs_keep(s, lo_down, "down"), lo_up, "up")
    if (has_up) s <- .fit_runs_keep(.fit_runs_keep(s, up_down, "down"), up_up, "up")
    s
  }
  q <- if (p_ci == .975) stats::qchisq(.95, 1) else stats::qnorm(p_ci)^2
  e_or <- or_run
  dv <- function(x, y, psi) .fit_dev(x, r1 - x, y, r2 - y, psi)
  wl <- w_lo + c(-1, 1) * .fit_w_prof(w_lo[2]); wu <- w_up + c(-1, 1) * .fit_w_prof(w_up[2])
  readings <- list(function(s) bounded(s,
    function(x, y) {
      d1 <- if (wl[1] > 0) dv(x, y, wl[1]) else rep(Inf, length(x))
      wl[1] < e_or(x, y) & !is.na(d1) & d1 >= q
    },
    function(x, y) {
      d2 <- ifelse(wl[2] < e_or(x, y), dv(x, y, wl[2]), 0)
      !is.na(d2) & d2 <= q
    },
    function(x, y) {
      d1 <- ifelse(wu[1] > e_or(x, y), dv(x, y, wu[1]), 0)
      !is.na(d1) & d1 <= q
    },
    function(x, y) {
      d2 <- ifelse(wu[2] > e_or(x, y), dv(x, y, wu[2]), NA_real_)
      !is.na(d2) & d2 >= q
    }))
  if (.fit_more_methods) {
    zc <- qnorm(p_ci)
    wlc <- w_lo + c(-1, 1) * .fit_w_exact(w_lo[2]); wuc <- w_up + c(-1, 1) * .fit_w_exact(w_up[2])
    cr <- function(x, y, psi, h) .fit_corn(x, r1 - x, y, r2 - y, psi, h)
    for (shift in c(0.5, 0)) readings[[length(readings) + 1L]] <- local({
      sh <- shift
      function(s) bounded(s,
        function(x, y) {
          g1 <- if (wlc[1] > 0) cr(x, y, wlc[1], sh) else rep(Inf, length(x))
          !is.na(g1) & g1 >= zc
        },
        function(x, y) { g2 <- cr(x, y, wlc[2], sh); !is.na(g2) & g2 <= zc },
        function(x, y) {
          g1 <- if (wuc[1] > 0) cr(x, y, wuc[1], -sh) else rep(Inf, length(x))
          !is.na(g1) & g1 >= -zc
        },
        function(x, y) { g2 <- cr(x, y, wuc[2], -sh); !is.na(g2) & g2 <= -zc })
    })
  }
  for (read in readings) {
    hit <- read(open(S))
    if (.fit_runs_n(hit)) {
      H <- .fit_runs_c(H, hit)
      if (bad(H)) return(done("ambiguous"))
    }
  }
  # S, E and M, the exact intervals: L solves P(X >= x11) = 0.025, U solves P(X <= x11) =
  # 0.025 (`tail_ci` at another level), the mid-p version counting half the probability of x11
  # (OpenEpi, Epi Info). Read on the tables of S and E with at most 2000 values of support and a Woolf interval of a
  # width the printed one can have (.fit_width_ok()).
  width_ok <- .fit_width_ok(w_lo, w_up, has_lo, has_up, p_ci)
  # the tables of a set that pass a test of their Woolf width (`test`: width_ok, or the test of
  # the tables not read, .fit_width_unread()$ok), its two halves ("ge" and "le") read as runs:
  # the Woolf width falls up to x21 = r2 / 2 and rises after it
  by_width <- function(cand, test) {
    part <- function(nm) function(x, y) test(x, r1 - x, y, r2 - y, part = nm)
    wpieces <- .fit_runs_split(cand, rep(floor(r2 / 2), length(cand$x)))
    .fit_runs_c(
      .fit_runs_keep(.fit_runs_keep(wpieces[[1]], part("ge"), "down"), part("le"), "up"),
      .fit_runs_keep(.fit_runs_keep(wpieces[[2]], part("ge"), "up"), part("le"), "down"))
  }
  # the tables of a set whose Woolf width the printed one can have
  wide_ok <- function(cand) by_width(cand, width_ok)
  ms <- .fit_exact_support - 1
  readable <- function(cand) {
    if (min(r1, r2) > ms) {
      # the support is at most .fit_exact_support up to m = ms and from m = N - ms
      cand <- .fit_runs_c(.fit_runs(cand$x, cand$lo, pmin(cand$hi, ms - cand$x), cand$g,
                                    cand$zi, cand$st),
                          .fit_runs(cand$x, pmax(cand$lo, r1 + r2 - ms - cand$x), cand$hi,
                                    cand$g, cand$zi, cand$st))
    }
    wide_ok(cand)
  }
  # the tables of a set beyond the support (the complement of the support test of readable())
  beyond <- function(cand) {
    if (min(r1, r2) <= ms) return(.fit_runs())
    .fit_runs(cand$x, pmax(cand$lo, ms + 1 - cand$x), pmin(cand$hi, r1 + r2 - ms - 1 - cand$x),
              cand$g, cand$zi, cand$st)
  }
  # hA-05, gA-01: is there a table the exact readings could admit and could not read? The
  # tables of `cand` beyond the support and every table of `skip` (the x11 the walk of the
  # conditional MLE did not read, e_sets()), when their cells allow an exact interval of the
  # printed width (.fit_width_unread(): about 1 + q / (2 z) times the Woolf width, where the
  # prefilter of the readings takes 0.7 to 1.8 times)
  wu <- .fit_width_unread(w_lo, w_up, has_lo, has_up, p_ci)
  unread <- function(cand, skip = .fit_runs()) {
    .fit_runs_n(by_width(beyond(cand), wu$ok)) > 0 || .fit_runs_n(by_width(skip, wu$ok)) > 0
  }
  wle <- w_lo + c(-1, 1) * .fit_w_exact(w_lo[2]); wue <- w_up + c(-1, 1) * .fit_w_exact(w_up[2])
  xfit <- function(s, mid) {
    if (!length(s$x)) return(s)
    # the lower bound in its window: P(X >= x11) at its two ends; the upper: P(X <= x11).
    # These tails rise (P(X >= x11)) or fall (P(X <= x11)) with x21.
    down <- function(x, y) vapply(seq_along(x), function(j) {
      m <- x[j] + y[j]
      (!has_lo || wle[1] <= 0 || nc$upper(x[j], m, wle[1], mid) <= tail_ci) &&
        (!has_up || wue[1] <= 0 || nc$lower(x[j], m, wue[1], mid) >= tail_ci)
    }, logical(1))
    up <- function(x, y) vapply(seq_along(x), function(j) {
      m <- x[j] + y[j]
      (!has_lo || nc$upper(x[j], m, wle[2], mid) >= tail_ci) &&
        (!has_up || nc$lower(x[j], m, wue[2], mid) <= tail_ci)
    }, logical(1))
    .fit_runs_keep(.fit_runs_keep(s, up, "up"), down, "down")
  }
  fits <- function(s) {
    f <- xfit(s, FALSE)
    if (.fit_more_methods) f <- .fit_runs_c(f, xfit(s, TRUE))
    f
  }
  # hA-05. Beyond .fit_exact_support values of support the exact readings are not made, so a
  # table printed with an exact interval (fisher.test()) is never found, and another table that
  # the widened profile window admits was kept as if it were the only one (RR 3.11 for 4.83 on
  # 2148/3600 against 362/2933 printed by fisher.test() at 3 decimals). Without a table found
  # by the Woolf reading, a row whose exact readings could not all be made is refused as too
  # large: a table not read that could give the values back (unread()), outside the band of
  # the tables found (or anywhere, when none is found).
  if (.fit_runs_n(H)) {
    # a table outside the band of the tables found that fits makes the answer ambiguous:
    # those of S first, then those E adds
    if (.fit_runs_n(fits(open(readable(S))))) return(done("ambiguous"))
    es <- e_sets(width_ok, open_only = TRUE, s_max = wu$s_max)
    eo <- .fit_runs_c(es$inC, es$out)
    if (.fit_runs_n(fits(open(readable(eo))))) return(done("ambiguous"))
    if (!w_found && unread(open(.fit_runs_c(S, eo)), open(es$skip))) return(done("too_large"))
    return(done("ok"))
  }
  es <- e_sets(width_ok, s_max = wu$s_max)
  cand <- .fit_runs_c(S, es$inC, es$out)
  f <- fits(readable(cand))
  if (!.fit_runs_n(f)) return(done(if (unread(cand, es$skip)) "too_large" else "none"))
  t1 <- .fit_first_table(f, r2)
  H <- .fit_runs(t1$x, t1$y, t1$y, t1$g, t1$zi, t1$st)
  if (.fit_runs_n(open(f))) return(done("ambiguous"))
  # the table kept was read by its exact interval: the refusal says so (gA-01)
  if (unread(open(cand), open(es$skip))) return(done("too_large", detail = "read"))
  done("ok")
}

# A prefilter for the exact readings. On tables with every cell above 0, the log-width of the
# exact, mid-p, profile and Cornfield intervals lies between 0.81 and 1.58 times the Woolf
# one (2500 tables, arms 3 to 5000, scripts/12_width_ratio.R); a table whose Woolf width
# cannot reach the printed width within 0.7 to 1.8 of it (0.5 to 2.2 for `loose`, used on the
# first table of a walk) is not read further. The printed width is taken at the ends of the
# windows of its bounds. `part` "ge" and "le" are the two halves of the test (the Woolf width
# not too small, not too large). At another level than 95% (`p`, the probability of the quantile)
# the ratio was measured between 0.99 and 1.8 for the exact and profile intervals at levels of
# 68 to 99.9% (1200 tables a level, arms 3 to 1500, 2026-12-31): 0.5 to 2.2 are used, and 0.4 to 3
# for `loose`.
.fit_width_ok <- function(w_lo, w_up, has_lo, has_up, p = .975) {
  if (!has_lo || !has_up || w_lo[1] <= 0 || w_lo[2] <= 0) {
    return(function(x11, x12, x21, x22, loose = FALSE, part = "both") rep(TRUE, length(x11)))
  }
  wlo <- w_lo + c(-1, 1) * .fit_w_exact(w_lo[2])
  wup <- w_up + c(-1, 1) * .fit_w_exact(w_up[2])
  p_min <- log(max(wup[1], 1e-300) / wlo[2])
  p_max <- if (wlo[1] > 0) log(wup[2] / wlo[1]) else Inf
  function(x11, x12, x21, x22, loose = FALSE, part = "both") {
    ww <- 2 * qnorm(p) * sqrt(1 / x11 + 1 / x12 + 1 / x21 + 1 / x22)
    lo_r <- if (p != .975) (if (loose) 0.4 else 0.5) else if (loose) 0.5 else 0.7
    hi_r <- if (p != .975) (if (loose) 3 else 2.2) else if (loose) 2.2 else 1.8
    switch(part, both = ww * hi_r >= p_min & ww * lo_r <= p_max, ge = ww * hi_r >= p_min,
           le = ww * lo_r <= p_max)
  }
}

# The tables not read by their exact interval (gA-01): can their exact interval be the printed
# one? Its log-width is the Woolf one, 2 z q, times a ratio the cells bound (.fit_unread_exact,
# and .fit_unread_midp when .fit_more_methods): a table is admitted when that range of widths
# meets the printed width, taken at the ends of the windows of its bounds as in .fit_width_ok().
# Both 2 z q times the lower ratio and 2 z q times the upper one rise with q up to
# .fit_unread_q_max (the first up to q = 1.78), so along x21 each half of the test holds up to
# or from some x21, on each side of r2 / 2. Without both bounds every table is admitted, and so it
# is at another level than 95% (`p`), at which the constants were not measured: that can only
# refuse more rows.
# @return list(ok = function(x11, x12, x21, x22, part = "both" / "ge" / "le"), s_max = the
#   largest S of an admitted table, for the reach of the conditional MLE in e_sets())
.fit_width_unread <- function(w_lo, w_up, has_lo, has_up, p = .975) {
  q_max <- .fit_unread_q_max
  if (!has_lo || !has_up || w_lo[1] <= 0 || w_lo[2] <= 0 || p != .975) {
    return(list(ok = function(x11, x12, x21, x22, part = "both") rep(TRUE, length(x11)),
                s_max = q_max^2))
  }
  wlo <- w_lo + c(-1, 1) * .fit_w_exact(w_lo[2])
  wup <- w_up + c(-1, 1) * .fit_w_exact(w_up[2])
  p_min <- log(max(wup[1], 1e-300) / wlo[2])
  p_max <- if (wlo[1] > 0) log(wup[2] / wlo[1]) else Inf
  z2 <- 2 * qnorm(.975)
  k0 <- .fit_unread_k0
  ce <- .fit_unread_exact; cm <- .fit_unread_midp
  lo_w <- function(q) {
    r <- 1 + k0 * q - ce[["lo"]] * q^2
    z2 * q * (if (.fit_more_methods) pmin(r, 1 - cm[["lo"]] * q^2) else r)
  }
  hi_w <- function(q) {
    r <- 1 + k0 * q + ce[["hi"]] * q^2
    z2 * q * (if (.fit_more_methods) pmax(r, 1 + cm[["hi"]] * q^2) else r)
  }
  ok <- function(x11, x12, x21, x22, part = "both") {
    q <- sqrt(1 / x11 + 1 / x12 + 1 / x21 + 1 / x22)
    switch(part, both = hi_w(q) >= p_min & lo_w(q) <= p_max, ge = hi_w(q) >= p_min,
           le = lo_w(q) <= p_max)
  }
  q_hi <- if (!is.finite(p_max) || lo_w(q_max) <= p_max) q_max else if (p_max <= 0) 0 else
    stats::uniroot(function(q) lo_w(q) - p_max, c(0, q_max), tol = 1e-12)$root
  list(ok = ok, s_max = q_hi^2)
}

# the risk ratio of a table as es_from_2x2() computes it (0.5 added on a zero cell)
.fit_rr_of <- function(a, b, c, d) {
  k <- 0.5 * (a == 0 | b == 0 | c == 0 | d == 0)
  ((a + k) / (a + b + 2 * k)) / ((c + k) / (c + d + 2 * k))
}

.fit_default_rec <- function(est, se) {
  list(kind = "se", est = est, est_log = FALSE, lo = NA_real_, lo_log = FALSE,
       up = NA_real_, up_log = FALSE, se = se, stat = NA_real_)
}

#' Choose the 2x2 table behind a printed odds ratio, or say why none can be chosen
#'
#' @param fit the row's printed values (.fit_rec_rows()), or NULL for an odds ratio and its
#'   standard error as given
#' @param orient "exp" when r1, r2 are the arm sizes, "cases" when they are the numbers of
#'   cases and controls
#' @return list(status = "ok" / "ambiguous" / "none" / "too_large", table = the cells as
#'   .or_to_rr() reads them, rr = the range of risk ratios of the fitting tables found).
#'   Among tables within 10% of each other, the one whose Woolf variance is nearest the
#'   reported one is kept (the first found, on a tie).
#' @noRd
.fit_or_select <- function(fit, or, logor_se, r1, r2, orient) {
  if (is.null(fit)) fit <- .fit_default_rec(or, logor_se)
  out <- .fit_or_tables(fit, r1, r2, orient, v = logor_se^2)
  # .or_to_rr() signals a refusal with its status alone (.fit_signal()): the detail of the
  # refusal travels as an attribute of the status (gA-01)
  if (!is.null(out$detail) && !is.na(out$detail)) attr(out$status, "detail") <- out$detail
  out
}

# ---- risk ratio: the tables that give the printed values back --------------------------------
# rr_to_or = "metaumbrella" with the numbers of cases (M1) and controls (M0): a + c = M1,
# b + d = M0, the arms free. The risk ratio is read the Katz way only. For each a (cases
# exposed), the tables are runs of b (controls exposed): the risk ratio, the odds ratio and
# the Katz bounds fall along b, the Katz variance is concave (largest at a + b = c + d), and
# the Wald, Pearson, Yates and likelihood-ratio statistics fall towards a ratio of 1 on each
# side of it.
.fit_katz <- function(a, b, c, d, z) {
  k <- 0.5 * (a == 0 | b == 0 | c == 0 | d == 0)
  a <- a + k; b <- b + k; c <- c + k; d <- d + k
  r <- (a / (a + b)) / (c / (c + d))
  s <- sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
  list(rr = r, se = s, lo = r * exp(-z * s), up = r * exp(z * s))
}

# @return list(status, table, or = the range of the odds ratios of the tables found)
.fit_rr_tables <- function(fit, M1, M0, v = NA_real_) {
  res <- function(status, table = NULL, or = c(NA_real_, NA_real_)) {
    list(status = status, table = table, or = or)
  }
  if (!is.finite(M1) || !is.finite(M0)) return(res("none"))
  M1 <- round(M1); M0 <- round(M0)
  if (M1 < 1 || M0 < 1) return(res("none"))
  if (max(M1, M0) > .fit_max_margin) return(res("too_large"))
  kind <- fit$kind
  if (is.null(kind) || is.na(kind)) kind <- "se"
  ci <- identical(kind, "ci")
  win <- .fit_windows(fit, ci)
  w_est <- win$est; w_lo <- win$lo; w_up <- win$up
  if (anyNA(w_est) || w_est[2] <= 0) return(res("none"))
  w_est[1] <- max(w_est[1], 0)
  in_w <- function(x, w) !is.na(x) & x >= w[1] & x <= w[2]

  ka <- function(a, b, z) .fit_katz(a, b, M1 - a, M0 - b, z)
  or_at <- function(a, b) .fit_woolf(a, b, M1 - a, M0 - b, 1)$or
  tab <- function(a, b) list(a, b, M1 - a, M0 - b)
  wald <- function(a, b) { k <- ka(a, b, 1); log(k$rr) / k$se }

  # every cell above 0: for a given a (c = M1 - a), the RR falls as b rises
  as <- seq_len(M1 - 1)
  cs <- M1 - as
  b_of <- function(psi) as * (cs + M0 - psi * cs) / (as + psi * cs)
  b_lo <- pmax(1, ceiling(b_of(w_est[2]) - 1e-9))
  b_hi <- pmin(M0 - 1, floor(if (w_est[1] > 0) b_of(w_est[1]) + 1e-9 else M0 - 1))
  S <- .fit_runs(as, b_lo, b_hi)
  S <- .fit_runs_keep(S, function(x, y) ka(x, y, 1)$rr <= w_est[2], "up")
  S <- .fit_runs_keep(S, function(x, y) ka(x, y, 1)$rr >= w_est[1], "down")
  Z <- .fit_zero_tables(M1, M0, function(x, y) ka(x, y, 1)$rr, w_est)
  z_take <- function(k) .fit_runs(Z$x[k], Z$y[k], Z$y[k], 1L, k)

  H <- .fit_runs()
  rng <- function(s) {
    if (!length(s$x)) return(c(NA_real_, NA_real_))
    c(min(or_at(s$x, s$hi)), max(or_at(s$x, s$lo)))
  }
  bad <- function(s) { r <- rng(s); .fit_runs_n(s) > 1 && r[2] / r[1] > 1.10 + 1e-12 }
  status_of <- function(s) if (!.fit_runs_n(s)) "none" else if (bad(s)) "ambiguous" else "ok"
  open <- function(s) {
    if (!.fit_runs_n(H) || !length(s$x)) return(s)
    r <- rng(H)
    hi_t <- r[1] * 1.10 * (1 + 1e-12); lo_t <- r[2] / 1.10 * (1 - 1e-12)
    .fit_runs_c(.fit_runs_keep(s, function(x, y) or_at(x, y) > hi_t, "down"),
                .fit_runs_keep(s, function(x, y) or_at(x, y) < lo_t, "up"))
  }
  done <- function(status) {
    if (status != "ok") return(res(status, NULL, rng(H)))
    var_of <- function(a, b) ka(a, b, 1)$se^2
    turn <- (M1 - H$x + M0 - H$x) / 2              # a + b = c + d
    roots <- function(s) {
      tt <- (1 / s$x + 1 / (M1 - s$x)) - v           # 1 / (a + b) + 1 / (c + d)
      N <- M1 + M0
      disc <- N^2 - 4 * N / tt
      sq <- ifelse(is.finite(tt) & tt > 0 & disc >= 0, sqrt(pmax(disc, 0)), NA_real_)
      cbind((N - sq) / 2 - s$x, (N + sq) / 2 - s$x)
    }
    best <- .fit_pick(H, v, var_of, turn, roots, M0)
    res("ok", data.frame(n_cases_exp = best$x, n_cases_nexp = M1 - best$x,
                         n_controls_exp = best$y, n_controls_nexp = M0 - best$y), rng(H))
  }

  if (kind == "or" || (kind == "pval" && !is.finite(fit$stat))) {
    H <- .fit_runs_c(S, z_take(seq_len(nrow(Z))))
    return(done(status_of(H)))
  }
  if (kind %in% c("se", "t")) {
    if (kind == "se") {
      sw <- .fit_win(fit$se, FALSE, .fit_pad(fit$se))
      stat <- function(a, b) ka(a, b, 1)$se
      cut <- floor((M1 - S$x + M0 - S$x) / 2)       # the Katz SE rises up to a + b = c + d
      fall <- c(FALSE, TRUE)
    } else {
      sw <- .fit_win(abs(fit$stat), FALSE, .fit_pad(fit$stat))
      stat <- function(a, b) abs(wald(a, b))
      cut <- floor(S$x * M0 / M1)                   # |z| falls towards RR = 1, then rises
      fall <- c(TRUE, FALSE)
    }
    pieces <- .fit_runs_split(S, cut)
    hit <- .fit_runs()
    for (side in 1:2) {
      f <- fall[side]
      h <- .fit_runs_keep(pieces[[side]], function(x, y) stat(x, y) <= sw[2],
                          if (f) "up" else "down")
      h <- .fit_runs_keep(h, function(x, y) stat(x, y) >= sw[1], if (f) "down" else "up")
      hit <- .fit_runs_c(hit, h)
    }
    zs <- if (nrow(Z)) which(in_w(stat(Z$x, Z$y), sw)) else integer(0)
    H <- .fit_runs_c(hit, z_take(zs))
    return(done(status_of(H)))
  }
  if (kind == "pval") {
    p <- fit$stat
    hit <- .fit_p_runs(S, p, tab, wald, floor(S$x * M0 / M1), TRUE)
    zs <- if (nrow(Z)) which(.fit_p_any(Z$x, Z$y, p, tab, wald)) else integer(0)
    H <- .fit_runs_c(hit, z_take(zs))
    if (bad(H)) return(done("ambiguous"))
    fisher <- .fit_fisher_cache()
    fs <- .fit_fisher_stage(
      open(.fit_runs_c(S, z_take(seq_len(nrow(Z))))), H,
      function(a, b) .fit_p_hit(fisher(a, a + b, M1 - a + M0 - b, rep(M1, length(a))), p),
      or_at, M0, status_of,
      function(a, b) pmin(a + b, M1) - pmax(0, M1 - (M1 - a + M0 - b)) + 1)
    if (fs$status == "too_large") return(res("too_large"))
    H <- fs$H
    return(done(fs$status))
  }
  for (z in .fit_z(.fit_p(fit))) {
    hit <- S
    if (!anyNA(w_lo)) {
      hit <- .fit_runs_keep(hit, function(x, y) ka(x, y, z)$lo <= w_lo[2], "up")
      hit <- .fit_runs_keep(hit, function(x, y) ka(x, y, z)$lo >= w_lo[1], "down")
    }
    if (!anyNA(w_up)) {
      hit <- .fit_runs_keep(hit, function(x, y) ka(x, y, z)$up <= w_up[2], "up")
      hit <- .fit_runs_keep(hit, function(x, y) ka(x, y, z)$up >= w_up[1], "down")
    }
    zs <- if (nrow(Z)) {
      k <- ka(Z$x, Z$y, z)
      which((anyNA(w_lo) | in_w(k$lo, w_lo)) & (anyNA(w_up) | in_w(k$up, w_up)))
    } else integer(0)
    H <- .fit_runs_c(H, hit, z_take(zs))
    if (bad(H)) break
  }
  done(status_of(H))
}

#' Choose the 2x2 table behind a printed risk ratio, or say why none can be chosen
#' @noRd
.fit_rr_select <- function(fit, rr, logrr_se, n_cases, n_controls) {
  if (is.null(fit)) fit <- .fit_default_rec(rr, logrr_se)
  .fit_rr_tables(fit, n_cases, n_controls, v = logrr_se^2)
}

# ---- saying why no ratio is returned -----------------------------------------------------
# .or_to_rr() / .rr_to_or() run once per row; they signal the refusal with this condition
# (status "none", "ambiguous", "too_large" or "rotation"), and es_from_or_se() /
# es_from_rr_se() gather the rows into one warning per method and cause (.fit_warn()).
.fit_signal <- function(status, method, value = NA_real_, kind = NA_character_) {
  # the detail a status of .fit_or_select() carries ("read", gA-01), for the text
  detail <- attr(status, "detail", exact = TRUE)
  if (is.null(detail)) detail <- NA_character_
  status <- as.character(status)
  cond <- structure(class = c("mcv_fit_refusal", "warning", "condition"),
                    list(message = paste0("2x2 reconstruction refused (", method, ", ", status, ")"),
                         call = NULL, status = status, method = method, value = value,
                         kind = kind, detail = detail))
  warning(cond)
}

# the rows a warning names, every one up to ten, then how many others
.fit_rows_txt <- function(rows) {
  rows <- sort(unique(rows))
  if (length(rows) == 1L) return(paste0("row ", rows))
  if (length(rows) <= 10L) return(paste0("rows ", paste(rows, collapse = ", ")))
  paste0("rows ", paste(rows[1:10], collapse = ", "), " and ", length(rows) - 10L, " other rows")
}

# Why a ratio was refused, and what gives it: c(cause = , remedy = ), the two sentences of
# the warning (.fit_refusal_msg()) and of the guidance of summary() (.guidance_fit_refusal(),
# R/internal_guidance.R), one text for both (H-C4-2 of the audit of 2026-11-15). `direction`
# "or_to_rr" or "rr_to_or", `method` the option, `cause` the status, `se_read` TRUE when the
# values read were a ratio and its standard error, `value` the size of the equal margins of a
# rotation (none named when NA), `detail` "read" for a refusal as too large where a table read
# by its exact interval gives the values back (gA-01: the text then does not say that an
# exact interval was too large to be computed; without the detail, as in the guidance, the
# text lists every cause).
.fit_refusal_why <- function(direction, method, cause, se_read = FALSE, value = NA,
                             detail = NA_character_) {
  or_rr <- identical(direction, "or_to_rr")
  exp_m <- isTRUE(method == "metaumbrella_exp")
  ratio <- if (or_rr) "odds ratio" else "risk ratio"
  other <- if (or_rr) "risk ratio" else "odds ratio"
  opt <- if (or_rr) "or_to_rr" else "rr_to_or"
  margins <- if (or_rr && exp_m) "these group sizes" else "these numbers of cases and controls"
  fix <- if (or_rr && exp_m) "'n_cases', 'n_controls' or 'baseline_risk'" else "'n_exp' or 'n_nexp'"
  cause <- if (length(cause) != 1L || is.na(cause)) "none" else cause
  if (cause == "ambiguous") {
    c(cause = paste0("several 2x2 tables with ", margins, " give back the ", ratio, " and its ",
                     "precision as entered, and their ", other, "s differ by more than 10%."),
      remedy = paste0("Supply ", fix, " to identify the table, or use ", opt, " = 'transpose' if ",
                      "the outcome is rare."))
  } else if (cause == "too_large" && identical(as.character(detail), "read")) {
    c(cause = paste0("a 2x2 table with ", margins, " gives back the ", ratio, " and its ",
                     "precision as entered, but other tables with these margins and a ", other,
                     " more than 10% away cannot be ruled out, because their first cell can ",
                     "take more than 2000 values and their exact interval is not computed."),
      remedy = paste0("Supply ", fix, " to identify the table exactly, or use ", opt,
                      " = 'transpose' if the outcome is rare."))
  } else if (cause == "too_large") {
    c(cause = paste0("the 2x2 table is too large to be searched from the ", ratio, " and its ",
                     "precision (a margin above ", .fit_max_margin / 1e6, " million, too many ",
                     "tables to read one by one, or an exact interval too large to be computed ",
                     "and no Woolf interval that gives the values back)."),
      remedy = paste0("Supply ", fix, " to identify the table exactly, or use ", opt,
                      " = 'transpose' if the outcome is rare."))
  } else if (cause == "rotation") {
    pair <- if (exp_m) "n_exp == n_nexp" else "n_cases == n_controls"
    vals <- unique(value[!is.na(value)])
    c(cause = paste0("the 2x2 reconstruction is not identified when ", pair,
                     if (length(vals)) paste0(" (here both are ", paste(vals, collapse = ", "), ")"),
                     ". Rotating the table 180 degrees leaves the odds ratio and its standard ",
                     "error unchanged but gives a different risk ratio, so the two candidate ",
                     "tables are exactly tied and the answer would be settled by enumeration ",
                     "order rather than by the data."),
      remedy = paste0("Supply ", fix, " to identify the table exactly, or use another ",
                      "'or_to_rr' method."))
  } else {
    c(cause = paste0("no 2x2 table with ", margins, " gives back the ", ratio, " and its ",
                     "precision as entered, as happens with an adjusted ", ratio, " or one ",
                     "converted from another measure.",
                     if (se_read) paste0(" A standard error computed from a confidence interval ",
                                         "is not a printed value and no table gives it back: ",
                                         "enter the interval itself.")),
      remedy = paste0("Supply 'baseline_risk' and use ", opt, " = 'grant', or use ", opt,
                      " = 'transpose' if the outcome is rare."))
  }
}

# The text of a refusal, for the rows `rows` (the other arguments as in .fit_refusal_why()):
# the option and the rows, the cause, the missing ratio, the remedy.
.fit_refusal_msg <- function(rows, direction, method, cause, se_read = FALSE, value = NA,
                             detail = NA_character_) {
  why <- .fit_refusal_why(direction, method, cause, se_read, value, detail)
  opt <- if (direction == "or_to_rr") "or_to_rr" else "rr_to_or"
  other <- if (direction == "or_to_rr") "risk ratio" else "odds ratio"
  paste0(opt, " = '", method, "': for ", .fit_rows_txt(rows), ", ", why[["cause"]],
         " The ", other, " is returned as NA. ", why[["remedy"]])
}

# One warning per method and cause, naming the rows (positions in the vectors of the core
# route), as a row-naming warning (.mcv_row_warning(), R/internal_guards.R) with a record a
# collector such as convert_df() can keep: kind "or_rr_fit", row, route (the exported
# function that left the record of the printed values, else the core route), direction,
# method, cause (I-2 of the audit of 2026-11-15), detail (NA, or "read" for a refusal as too
# large where a table read by its exact interval gives the values back, gA-01).
.fit_warn <- function(hits, direction, route) {
  if (!length(hits)) return(invisible(NULL))
  st <- vapply(hits, `[[`, character(1), "status")
  me <- vapply(hits, `[[`, character(1), "method")
  rw <- vapply(hits, `[[`, numeric(1), "row")
  va <- vapply(hits, function(h) as.numeric(h$value), numeric(1))
  se_read <- vapply(hits, function(h) identical(h$kind, "se"), logical(1))
  # one text per detail of a cause (gA-01), the record keeps the cause
  de <- vapply(hits, function(h) if (is.null(h$detail)) NA_character_ else as.character(h$detail),
               character(1))
  key <- paste(me, st, de)
  for (g in unique(key)) {
    sel <- key == g
    method <- me[sel][1]; cause <- st[sel][1]; detail <- de[sel][1]
    rows <- rw[sel]; vals <- va[sel]; ser <- any(se_read[sel])
    build <- local({
      m <- method; ca <- cause; v <- vals; s <- ser; dt <- detail
      function(r) .fit_refusal_msg(r, direction, m, ca, s, v, dt)
    })
    .mcv_row_warning(rows, build, data.frame(
      kind = "or_rr_fit", row = rows, route = route, direction = direction, method = method,
      cause = cause, detail = detail, stringsAsFactors = FALSE))
  }
  invisible(NULL)
}

# run the per-row conversion, gathering the refusals of the rows `idx` (positions), with the
# kind of values each row was read from and, for a rotation, the size of its equal margins
.fit_mapply <- function(FUN, idx, ...) {
  k <- 0L
  hits <- list()
  dots <- list(...)
  res <- withCallingHandlers(
    t(mapply(function(...) { k <<- k + 1L; FUN(...) }, ...)),
    mcv_fit_refusal = function(w) {
      kind <- if (!is.null(dots$fit)) dots$fit[[k]]$kind else w$kind
      value <- if (identical(w$status, "rotation")) {
        nm <- if (w$method == "metaumbrella_exp") "n_exp" else "n_cases"
        if (!is.null(dots[[nm]])) dots[[nm]][k] else w$value
      } else w$value
      hits[[length(hits) + 1L]] <<- list(row = as.numeric(idx[k]), status = w$status,
                                         method = w$method, value = as.numeric(value),
                                         kind = if (is.null(kind)) NA_character_ else kind,
                                         detail = if (is.null(w$detail)) NA_character_ else w$detail)
      invokeRestart("muffleWarning")
    }
  )
  attr(res, "fit_hits") <- hits
  res
}
