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
# the rounding of its decimals:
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
# estimate rather than a wrong one, the rule of the median ordering (S1). Measured on every
# table of 40/39, 40/30 and 100/99 printed each of the four ways at 2 decimals: no ratio kept
# more than 25% from the true one, refusals 11-17% at 40 per arm and 32-34% at 100.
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
.or_rr_fit_env <- new.env(parent = emptyenv())

.fit_rec <- function(kind, est, est_log = FALSE, lo = NA_real_, lo_log = FALSE,
                     up = NA_real_, up_log = FALSE, se = NA_real_, stat = NA_real_) {
  n <- length(est)
  f <- function(x) if (length(x) == n) x else rep_len(x, n)
  list(n = n, kind = f(kind), est = f(as.numeric(est)), est_log = f(as.logical(est_log)),
       lo = f(as.numeric(lo)), lo_log = f(as.logical(lo_log)),
       up = f(as.numeric(up)), up_log = f(as.logical(up_log)),
       se = f(as.numeric(se)), stat = f(as.numeric(stat)))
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
.fit_rec_user <- function(entered, es, lo, up, se) {
  is_log <- entered %in% c("logor", "logrr")
  has_ci <- is.finite(lo) & is.finite(up) & lo != up
  .fit_rec(ifelse(has_ci, "ci", "se"), est = es, est_log = is_log,
           lo = ifelse(has_ci, lo, NA_real_), lo_log = is_log,
           up = ifelse(has_ci, up, NA_real_), up_log = is_log, se = se)
}

# one row of a record, as the list handed to .or_to_rr() / .rr_to_or()
.fit_rec_rows <- function(rec) {
  lapply(seq_len(rec$n), function(i) {
    list(kind = rec$kind[i], est = rec$est[i], est_log = isTRUE(rec$est_log[i]),
         lo = rec$lo[i], lo_log = isTRUE(rec$lo_log[i]),
         up = rec$up[i], up_log = isTRUE(rec$up_log[i]),
         se = rec$se[i], stat = rec$stat[i])
  })
}

# ---- printed precision -------------------------------------------------------------------
# decimals of a stored value, 0 for a whole number (a bound printed 0 or 3)
.fit_dec <- function(x) {
  vapply(x, function(v) {
    if (length(v) != 1L || is.na(v) || !is.finite(v)) return(NA_integer_)
    if (v == round(v)) return(0L)
    .count_decimals(v)
  }, integer(1))
}

# Half a unit of the finest decimal printed among `x` (the common precision of a triplet, the
# rule of V4 and A6: a stored 0.20 arrives as 0.2), plus a relative floor for values carried
# at full precision. No floor of 2 decimals here, unlike the checks: a narrower window could
# drop the true table, a wider one only refuses more rows.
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
  k <- ifelse(x11 == 0 | x12 == 0 | x21 == 0 | x22 == 0, 0.5, 0)
  o <- (x11 + k) * (x22 + k) / ((x12 + k) * (x21 + k))
  s <- sqrt(1 / (x11 + k) + 1 / (x12 + k) + 1 / (x21 + k) + 1 / (x22 + k))
  list(or = o, se = s, lo = o * exp(-z * s), up = o * exp(z * s))
}

# noncentral hypergeometric of x11 given the margins: a closure over the table
.fit_nchg <- function(x11, r1, r2, m) {
  s <- max(0, m - r2):min(r1, m)
  lb <- lchoose(r1, s) + lchoose(r2, m - s)
  p_at <- function(psi) {
    if (!is.finite(psi)) return(as.numeric(s == max(s)))
    if (psi <= 0) return(as.numeric(s == min(s)))
    lw <- lb + s * log(psi)
    w <- exp(lw - max(lw))
    w / sum(w)
  }
  list(
    upper = function(psi) sum(p_at(psi)[s >= x11]),
    lower = function(psi) sum(p_at(psi)[s <= x11]),
    upper_mid = function(psi) { p <- p_at(psi); sum(p[s > x11]) + 0.5 * sum(p[s == x11]) },
    lower_mid = function(psi) { p <- p_at(psi); sum(p[s < x11]) + 0.5 * sum(p[s == x11]) },
    mean = function(psi) sum(s * p_at(psi)),
    size = length(s)
  )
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
  r1 <- x11 + x12; r2 <- x21 + x22; m <- x11 + x21; N <- r1 + r2
  den <- r1 * r2 * m * (N - m)
  dif <- abs(x11 * x22 - x12 * x21) / N
  yat <- pmin(0.5, dif)
  p_pear <- stats::pchisq(dif^2 * N^3 / den, 1, lower.tail = FALSE)
  p_yat <- stats::pchisq((dif - yat)^2 * N^3 / den, 1, lower.tail = FALSE)
  t <- function(x, e) ifelse(x > 0, x * log(x / e), 0)
  g2 <- 2 * (t(x11, r1 * m / N) + t(x12, r1 * (N - m) / N) + t(x21, r2 * m / N) +
               t(x22, r2 * (N - m) / N))
  cbind(p_pear, p_yat, stats::pchisq(g2, 1, lower.tail = FALSE))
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

# The rows of a set of candidate tables that give the printed values back, found stage by
# stage, the cheap vectorised readings first. The set stops growing as soon as the ratios it
# holds disagree by more than 10%: the answer is then "ambiguous" whatever the other tables
# do. A table whose ratio lies within 10% of every table already found cannot change the
# answer either, so the costly readings skip it (the table kept is then within 10% of every
# table that gives the values back).
.fit_acc <- function(ratio) {
  env <- new.env(parent = emptyenv())
  env$hit <- logical(length(ratio))
  env$bad <- function() {
    i <- which(env$hit)
    length(i) > 1L && max(ratio[i]) / min(ratio[i]) > 1.10 + 1e-12
  }
  env$add <- function(rows) {
    env$hit[rows] <- TRUE
    invisible(env$bad())
  }
  env$open <- function(rows) {
    rows <- rows[!env$hit[rows]]
    i <- which(env$hit)
    if (!length(i)) return(rows)
    lo <- max(ratio[i]) / 1.10; hi <- min(ratio[i]) * 1.10
    rows[ratio[rows] < lo * (1 - 1e-12) | ratio[rows] > hi * (1 + 1e-12)]
  }
  env$status <- function() {
    if (!any(env$hit)) "none" else if (env$bad()) "ambiguous" else "ok"
  }
  env
}

# ---- odds ratio: the tables that give the printed values back --------------------------------
# Candidates are walked along the odds ratio, not enumerated: for each x11 the sample OR is
# monotone in x21, so only the x21 values whose OR falls in the printed window are read; the
# conditional MLE is monotone in x21 too and never farther from 1 than the sample OR (400 of
# 400 tables, 07_precision.R). Exact tails are evaluated where the support of the table has
# at most 2000 values: an exact interval is a small-sample method, and beyond that its cost
# grows with the square of the arms.
#
# @param r1,r2 the row margins (the arm sizes, or the numbers of cases and controls)
# @param orient "exp" or "cases": which cells of the rows are a, b, c, d
# @return list(status = "ok" / "ambiguous" / "none", a, b, c, d, rr) of the tables found
.fit_or_tables <- function(fit, r1, r2, orient) {
  none <- list(status = "none", a = numeric(0), b = numeric(0), c = numeric(0),
               d = numeric(0), rr = numeric(0))
  if (!is.finite(r1) || !is.finite(r2)) return(none)
  r1 <- round(r1); r2 <- round(r2)
  if (r1 < 1 || r2 < 1) return(none)
  kind <- fit$kind
  if (is.null(kind) || is.na(kind)) kind <- "se"

  pad_est <- if (identical(kind, "ci")) {
    .fit_pad(c(if (!fit$est_log) fit$est, if (!fit$lo_log) fit$lo, if (!fit$up_log) fit$up))
  } else {
    .fit_pad(fit$est)
  }
  pad_log <- if (identical(kind, "ci")) {
    .fit_pad(c(if (fit$est_log) fit$est, if (fit$lo_log) fit$lo, if (fit$up_log) fit$up))
  } else {
    .fit_pad(fit$est)
  }
  w_est <- .fit_win(fit$est, fit$est_log, if (fit$est_log) pad_log else pad_est)
  if (anyNA(w_est) && identical(kind, "ci")) {
    # no estimate printed: it lies inside its interval
    wl <- .fit_win(fit$lo, fit$lo_log, if (fit$lo_log) pad_log else pad_est)
    wu <- .fit_win(fit$up, fit$up_log, if (fit$up_log) pad_log else pad_est)
    if (!anyNA(wl) && !anyNA(wu)) w_est <- c(wl[1], wu[2])
  }
  if (anyNA(w_est)) return(none)
  w_est[1] <- max(w_est[1], 0)
  if (w_est[2] <= 0) return(none)
  use_e <- kind %in% c("ci", "pval", "or")

  # -- candidates with every cell above 0, along the sample OR
  x11s <- seq_len(r1 - 1)
  c_of <- function(psi) x11s * r2 / (x11s + psi * (r1 - x11s))
  c_lo <- pmax(1, ceiling(c_of(w_est[2]) - 1e-9))
  c_hi <- pmin(r2 - 1, floor(if (w_est[1] > 0) c_of(w_est[1]) + 1e-9 else r2 - 1))
  ok <- c_lo <= c_hi
  cand <- if (any(ok)) {
    len <- c_hi[ok] - c_lo[ok] + 1
    data.frame(x11 = rep(x11s[ok], len), x21 = sequence(len, from = c_lo[ok]), src = "s")
  } else NULL

  # -- tables with a zero cell, read the W way (0.5 added to every cell)
  zg <- unique(rbind(
    expand.grid(x11 = c(0, r1), x21 = 0:r2),
    expand.grid(x11 = 0:r1, x21 = c(0, r2))
  ))
  zg <- zg[(zg$x11 + zg$x21) > 0 & (zg$x11 + zg$x21) < r1 + r2, , drop = FALSE]
  if (nrow(zg)) {
    zw <- .fit_woolf(zg$x11, r1 - zg$x11, zg$x21, r2 - zg$x21, qnorm(.975))
    zg <- zg[zw$or >= w_est[1] & zw$or <= w_est[2], , drop = FALSE]
    if (nrow(zg)) cand <- rbind(cand, data.frame(x11 = zg$x11, x21 = zg$x21, src = "z"))
  }

  # The candidates as vectors. The ones along the conditional MLE are added later, and only
  # when the answer is not settled by then, so `tb` is rebuilt with the tables found kept.
  tb <- NULL
  acc <- NULL
  derive <- function(cd) {
    key <- paste(cd$x11, cd$x21)
    uk <- unique(key)
    by_s <- as.logical(tapply(cd$src %in% c("s", "z"), key, any)[uk])
    by_e <- as.logical(tapply(cd$src == "e", key, any)[uk])
    cd <- cd[!duplicated(key), c("x11", "x21")]
    t <- list(key = uk, x11 = cd$x11, x21 = cd$x21, x12 = r1 - cd$x11, x22 = r2 - cd$x21)
    if (orient == "exp") {
      t$a <- t$x11; t$b <- t$x12; t$c <- t$x21; t$d <- t$x22
    } else {
      t$a <- t$x11; t$c <- t$x12; t$b <- t$x21; t$d <- t$x22
    }
    arm_ok <- (t$a + t$b) > 0 & (t$c + t$d) > 0
    t$zero <- pmin(t$x11, t$x12, t$x21, t$x22) == 0
    t$rr <- .fit_rr_of(t$a, t$b, t$c, t$d)
    t$wo1 <- .fit_woolf(t$x11, t$x12, t$x21, t$x22, 1)
    t$sample_ok <- arm_ok & by_s & t$wo1$or >= w_est[1] & t$wo1$or <= w_est[2]
    t$e_ok <- arm_ok & by_e
    t
  }
  set_cands <- function(cd) {
    old_keys <- if (is.null(tb)) character(0) else tb$key[acc$hit]
    tb <<- derive(cd)
    acc <<- .fit_acc(tb$rr)
    if (length(old_keys)) acc$add(which(tb$key %in% old_keys))
  }
  cand_all <- cand
  if (is.null(cand_all)) cand_all <- data.frame(x11 = numeric(0), x21 = numeric(0), src = character(0))
  if (!nrow(cand_all) && !use_e) return(none)
  set_cands(cand_all)
  out <- function() {
    i <- which(acc$hit)
    list(status = acc$status(), a = tb$a[i], b = tb$b[i], c = tb$c[i], d = tb$d[i], rr = tb$rr[i])
  }
  in_w <- function(x, w) !is.na(x) & x >= w[1] & x <= w[2]

  # -- the tables along the conditional MLE (E), added when the answer is still open. With
  # `width_ok`, only the x11 whose first table has a Woolf interval of a width the printed one
  # can have (see .fit_width_ok()).
  add_e <- function(width_ok = NULL) {
    lo_e <- w_est[1] - .fit_w_exact(w_est[2])
    hi_e <- w_est[2] + .fit_w_exact(w_est[2])
    mid <- sqrt(max(w_est[1], 1e-12) * w_est[2])
    c0 <- round(c_of(mid))
    e_x11 <- integer(0); e_x21 <- integer(0)
    for (j in seq_along(x11s)) {
      a <- x11s[j]
      start <- min(max(1, c0[j]), r2 - 1)
      m0 <- a + start
      if (min(r1, m0) - max(0, m0 - r2) + 1 > 2000) next
      if (!is.null(width_ok) && !width_ok(a, r1 - a, start, r2 - start, loose = TRUE)) next
      # the cMLE of (a, c) is <= psi exactly when E_psi[X | m] >= a, and >= psi when <= a
      at <- function(cc) .fit_nchg(a, r1, r2, a + cc)
      in_hi <- function(h) hi_e >= Inf || h$mean(hi_e) >= a - 1e-12
      in_lo <- function(h) lo_e <= 0 || h$mean(lo_e) <= a + 1e-12
      cc <- start
      while (cc >= 1) {                       # down: the cMLE rises
        h <- at(cc)
        if (!in_hi(h)) break
        if (in_lo(h)) { e_x11 <- c(e_x11, a); e_x21 <- c(e_x21, cc) }
        cc <- cc - 1
      }
      cc <- start + 1
      while (cc <= r2 - 1) {                  # up: the cMLE falls
        h <- at(cc)
        if (!in_lo(h)) break
        if (in_hi(h)) { e_x11 <- c(e_x11, a); e_x21 <- c(e_x21, cc) }
        cc <- cc + 1
      }
    }
    if (length(e_x11)) {
      cand_all <<- rbind(cand_all, data.frame(x11 = e_x11, x21 = e_x21, src = "e"))
      set_cands(cand_all)
    }
  }

  if (kind == "or") {
    if (acc$add(which(tb$sample_ok))) return(out())
    add_e()
    acc$add(which(tb$sample_ok | tb$e_ok))
    return(out())
  }
  if (kind %in% c("se", "t")) {
    hit <- if (kind == "se") {
      in_w(tb$wo1$se, .fit_win(fit$se, FALSE, .fit_pad(fit$se)))
    } else {
      in_w(abs(log(tb$wo1$or) / tb$wo1$se), .fit_win(abs(fit$stat), FALSE, .fit_pad(fit$stat)))
    }
    acc$add(which(tb$sample_ok & hit))
    return(out())
  }
  if (kind == "pval") {
    p <- fit$stat
    if (!is.finite(p)) {
      if (acc$add(which(tb$sample_ok))) return(out())
      add_e()
      acc$add(which(tb$sample_ok | tb$e_ok))
      return(out())
    }
    p_hits <- function(rows) {
      if (!length(rows)) return(rows)
      wo <- tb$wo1
      pv <- cbind(2 * pnorm(-abs(log(wo$or[rows]) / wo$se[rows])),
                  .fit_p_tests(tb$x11[rows], tb$x12[rows], tb$x21[rows], tb$x22[rows]))
      rows[rowSums(matrix(.fit_p_hit(pv, p), nrow = nrow(pv))) > 0]
    }
    if (acc$add(p_hits(which(tb$sample_ok)))) return(out())
    add_e()
    if (acc$add(p_hits(which(tb$e_ok)))) return(out())
    for (i in acc$open(which(tb$sample_ok | tb$e_ok))) {
      if (!length(acc$open(i))) next
      pf <- .fit_p_fisher(tb$x11[i], r1, r2, tb$x11[i] + tb$x21[i])
      if (.fit_p_hit(pf, p) && acc$add(i)) break
    }
    return(out())
  }

  # kind "ci": the estimate and both printed bounds by one of W, P, C, S, E, M
  w_lo <- .fit_win(fit$lo, fit$lo_log, if (fit$lo_log) pad_log else pad_est)
  w_up <- .fit_win(fit$up, fit$up_log, if (fit$up_log) pad_log else pad_est)
  has_lo <- !anyNA(w_lo); has_up <- !anyNA(w_up)
  # W, the Woolf interval at 1.96 or at the exact normal quantile
  for (z in c(qnorm(.975), 1.96)) {
    wo <- .fit_woolf(tb$x11, tb$x12, tb$x21, tb$x22, z)
    hit <- tb$sample_ok & (!has_lo | in_w(wo$lo, w_lo)) & (!has_up | in_w(wo$up, w_up))
    if (acc$add(which(hit))) return(out())
  }
  # P, the profile-likelihood interval: the deviance falls to 0 at the estimate and crosses
  # qchisq(.95, 1) at each bound
  rows <- acc$open(which(tb$sample_ok & !tb$zero))
  if (length(rows)) {
    q <- stats::qchisq(.95, 1)
    s1 <- tb$x11[rows]; s2 <- tb$x12[rows]; s3 <- tb$x21[rows]; s4 <- tb$x22[rows]
    e <- tb$wo1$or[rows]
    dv <- function(psi) .fit_dev(s1, s2, s3, s4, psi)
    ok <- rep(TRUE, length(rows))
    if (has_lo) {
      w <- w_lo + c(-1, 1) * .fit_w_prof(w_lo[2])
      d1 <- if (w[1] > 0) dv(w[1]) else rep(Inf, length(rows))
      d2 <- ifelse(w[2] < e, dv(w[2]), 0)
      ok <- ok & w[1] < e & !is.na(d1) & d1 >= q & !is.na(d2) & d2 <= q
    }
    if (has_up) {
      w <- w_up + c(-1, 1) * .fit_w_prof(w_up[2])
      d1 <- ifelse(w[1] > e, dv(w[1]), 0)
      d2 <- ifelse(w[2] > e, dv(w[2]), NA_real_)
      ok <- ok & !is.na(d1) & d1 <= q & !is.na(d2) & d2 >= q
    }
    if (acc$add(rows[ok])) return(out())
  }
  # C, Cornfield's interval, with and without the continuity correction (Stata cc, Epi Info)
  if (.fit_more_methods) {
    zc <- qnorm(.975)
    for (shift in c(0.5, 0)) {
      rows <- acc$open(which(tb$sample_ok & !tb$zero))
      if (!length(rows)) break
      s1 <- tb$x11[rows]; s2 <- tb$x12[rows]; s3 <- tb$x21[rows]; s4 <- tb$x22[rows]
      ok <- rep(TRUE, length(rows))
      if (has_lo) {
        w <- w_lo + c(-1, 1) * .fit_w_exact(w_lo[2])
        g1 <- if (w[1] > 0) .fit_corn(s1, s2, s3, s4, w[1], shift) else rep(Inf, length(rows))
        g2 <- .fit_corn(s1, s2, s3, s4, w[2], shift)
        ok <- ok & !is.na(g1) & g1 >= zc & !is.na(g2) & g2 <= zc
      }
      if (has_up) {
        w <- w_up + c(-1, 1) * .fit_w_exact(w_up[2])
        g1 <- if (w[1] > 0) .fit_corn(s1, s2, s3, s4, w[1], -shift) else rep(Inf, length(rows))
        g2 <- .fit_corn(s1, s2, s3, s4, w[2], -shift)
        ok <- ok & !is.na(g1) & g1 >= -zc & !is.na(g2) & g2 <= -zc
      }
      if (acc$add(rows[ok])) return(out())
    }
  }
  # S, E and M, the exact intervals: L solves P(X >= x11) = 0.025, U solves P(X <= x11) =
  # 0.025, the mid-p version counting half the probability of x11 (OpenEpi, Epi Info). One
  # table at a time, among the tables that can still change the answer and whose Woolf
  # interval has a width the printed one can have.
  width_ok <- .fit_width_ok(w_lo, w_up, has_lo, has_up)
  add_e(width_ok)
  m_all <- tb$x11 + tb$x21
  size <- pmin(r1, m_all) - pmax(0, m_all - r2) + 1
  rows <- which((tb$sample_ok | tb$e_ok) & !tb$zero & size <= 2000)
  rows <- rows[width_ok(tb$x11[rows], tb$x12[rows], tb$x21[rows], tb$x22[rows])]
  for (i in acc$open(rows)) {
    if (!length(acc$open(i))) next
    h <- .fit_nchg(tb$x11[i], r1, r2, m_all[i])
    bounds_ok <- function(up_tail, lo_tail) {
      ok <- TRUE
      if (has_lo) {
        w <- w_lo + c(-1, 1) * .fit_w_exact(w_lo[2])
        ok <- (w[1] <= 0 || up_tail(w[1]) <= 0.025) && up_tail(w[2]) >= 0.025
      }
      if (ok && has_up) {
        w <- w_up + c(-1, 1) * .fit_w_exact(w_up[2])
        ok <- (w[1] <= 0 || lo_tail(w[1]) >= 0.025) && lo_tail(w[2]) <= 0.025
      }
      ok
    }
    cmle_ok <- tb$e_ok[i] && {
      w <- w_est + c(-1, 1) * .fit_w_exact(w_est[2])
      (w[1] <= 0 || h$mean(w[1]) <= tb$x11[i] + 1e-12) && h$mean(w[2]) >= tb$x11[i] - 1e-12
    }
    if (!(tb$sample_ok[i] || cmle_ok)) next
    hit <- bounds_ok(h$upper, h$lower) ||
      (.fit_more_methods && bounds_ok(h$upper_mid, h$lower_mid))
    if (hit && acc$add(i)) break
  }
  out()
}

# A prefilter for the exact readings. On tables with every cell above 0, the log-width of the
# exact, mid-p, profile and Cornfield intervals lies between 0.81 and 1.58 times the Woolf
# one (2500 tables, arms 3 to 5000, scripts/12_width_ratio.R); a table whose Woolf width
# cannot reach the printed width within 0.7 to 1.8 of it (0.5 to 2.2 for `loose`, used on the
# first table of a walk) is not read further. The printed width is taken at the ends of the
# windows of its bounds.
.fit_width_ok <- function(w_lo, w_up, has_lo, has_up) {
  if (!has_lo || !has_up || w_lo[1] <= 0 || w_lo[2] <= 0) {
    return(function(x11, x12, x21, x22, loose = FALSE) rep(TRUE, length(x11)))
  }
  wlo <- w_lo + c(-1, 1) * .fit_w_exact(w_lo[2])
  wup <- w_up + c(-1, 1) * .fit_w_exact(w_up[2])
  p_min <- log(max(wup[1], 1e-300) / wlo[2])
  p_max <- if (wlo[1] > 0) log(wup[2] / wlo[1]) else Inf
  function(x11, x12, x21, x22, loose = FALSE) {
    ww <- 2 * qnorm(.975) * sqrt(1 / x11 + 1 / x12 + 1 / x21 + 1 / x22)
    lo_r <- if (loose) 0.5 else 0.7
    hi_r <- if (loose) 2.2 else 1.8
    ww * hi_r >= p_min & ww * lo_r <= p_max
  }
}

# the risk ratio of a table as es_from_2x2() computes it (0.5 added on a zero cell)
.fit_rr_of <- function(a, b, c, d) {
  k <- ifelse(a == 0 | b == 0 | c == 0 | d == 0, 0.5, 0)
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
#' @return list(status = "ok" / "ambiguous" / "none", table = the cells as .or_to_rr() reads
#'   them, rr = the range of risk ratios of the fitting tables found)
#' @noRd
.fit_or_select <- function(fit, or, logor_se, r1, r2, orient) {
  if (is.null(fit)) fit <- .fit_default_rec(or, logor_se)
  f <- .fit_or_tables(fit, r1, r2, orient)
  if (f$status != "ok") {
    return(list(status = f$status, table = NULL,
                rr = if (length(f$rr)) range(f$rr) else c(NA_real_, NA_real_)))
  }
  # every table found within 10% of the others: the one whose Woolf variance is nearest the
  # reported one, the old criterion, now among tables that give the printed values back
  wo <- .fit_woolf(f$a, f$b, f$c, f$d, 1)
  pick <- if (is.finite(logor_se)) which.min((wo$se^2 - logor_se^2)^2) else 1L
  list(status = "ok", rr = range(f$rr),
       table = data.frame(n_cases_exp = f$a[pick], n_cases_nexp = f$c[pick],
                          n_controls_exp = f$b[pick], n_controls_nexp = f$d[pick]))
}

# ---- risk ratio: the tables that give the printed values back --------------------------------
# rr_to_or = "metaumbrella" with the numbers of cases (M1) and controls (M0): a + c = M1,
# b + d = M0, the arms free. The risk ratio is read the Katz way only.
.fit_katz <- function(a, b, c, d, z) {
  k <- ifelse(a == 0 | b == 0 | c == 0 | d == 0, 0.5, 0)
  a <- a + k; b <- b + k; c <- c + k; d <- d + k
  r <- (a / (a + b)) / (c / (c + d))
  s <- sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
  list(rr = r, se = s, lo = r * exp(-z * s), up = r * exp(z * s))
}

# @return list(status, a, b, c, d, or) of the tables found
.fit_rr_tables <- function(fit, M1, M0) {
  none <- list(status = "none", a = numeric(0), b = numeric(0), c = numeric(0),
               d = numeric(0), or = numeric(0))
  if (!is.finite(M1) || !is.finite(M0)) return(none)
  M1 <- round(M1); M0 <- round(M0)
  if (M1 < 1 || M0 < 1) return(none)
  kind <- fit$kind
  if (is.null(kind) || is.na(kind)) kind <- "se"
  nat <- function(v, l) if (!isTRUE(l)) v
  lgv <- function(v, l) if (isTRUE(l)) v
  pad_n <- if (kind == "ci") .fit_pad(c(nat(fit$est, fit$est_log), nat(fit$lo, fit$lo_log),
                                         nat(fit$up, fit$up_log))) else .fit_pad(fit$est)
  pad_l <- if (kind == "ci") .fit_pad(c(lgv(fit$est, fit$est_log), lgv(fit$lo, fit$lo_log),
                                         lgv(fit$up, fit$up_log))) else .fit_pad(fit$est)
  w_est <- .fit_win(fit$est, fit$est_log, if (fit$est_log) pad_l else pad_n)
  if (anyNA(w_est) && kind == "ci") {
    wl <- .fit_win(fit$lo, fit$lo_log, if (fit$lo_log) pad_l else pad_n)
    wu <- .fit_win(fit$up, fit$up_log, if (fit$up_log) pad_l else pad_n)
    if (!anyNA(wl) && !anyNA(wu)) w_est <- c(wl[1], wu[2])
  }
  if (anyNA(w_est) || w_est[2] <= 0) return(none)
  w_est[1] <- max(w_est[1], 0)

  # every cell above 0: for a given a (c = M1 - a), the RR falls as b rises
  as <- seq_len(M1 - 1)
  cs <- M1 - as
  b_of <- function(psi) as * (cs + M0 - psi * cs) / (as + psi * cs)
  b_lo <- pmax(1, ceiling(b_of(w_est[2]) - 1e-9))
  b_hi <- pmin(M0 - 1, floor(if (w_est[1] > 0) b_of(w_est[1]) + 1e-9 else M0 - 1))
  ok <- b_lo <= b_hi
  cand <- if (any(ok)) {
    len <- b_hi[ok] - b_lo[ok] + 1
    data.frame(a = rep(as[ok], len), b = sequence(len, from = b_lo[ok]))
  } else NULL
  zg <- unique(rbind(expand.grid(a = c(0, M1), b = 0:M0), expand.grid(a = 0:M1, b = c(0, M0))))
  cand <- unique(rbind(cand, zg))
  a <- cand$a; b <- cand$b; c <- M1 - a; d <- M0 - b
  keep <- (a + b) > 0 & (c + d) > 0
  a <- a[keep]; b <- b[keep]; c <- c[keep]; d <- d[keep]
  if (!length(a)) return(none)
  k1 <- .fit_katz(a, b, c, d, 1)
  in_w <- function(x, w) !is.na(x) & x >= w[1] & x <= w[2]
  rr_ok <- in_w(k1$rr, w_est)
  or_t <- .fit_woolf(a, b, c, d, 1)$or
  acc <- .fit_acc(or_t)
  out <- function() {
    i <- which(acc$hit)
    list(status = acc$status(), a = a[i], b = b[i], c = c[i], d = d[i], or = or_t[i])
  }
  if (kind == "or") { acc$add(which(rr_ok)); return(out()) }
  if (kind == "se") {
    acc$add(which(rr_ok & in_w(k1$se, .fit_win(fit$se, FALSE, .fit_pad(fit$se)))))
    return(out())
  }
  if (kind == "t") {
    acc$add(which(rr_ok & in_w(abs(log(k1$rr) / k1$se),
                               .fit_win(abs(fit$stat), FALSE, .fit_pad(fit$stat)))))
    return(out())
  }
  if (kind == "pval") {
    p <- fit$stat
    rows <- which(rr_ok)
    if (!is.finite(p)) { acc$add(rows); return(out()) }
    pv <- cbind(2 * pnorm(-abs(log(k1$rr) / k1$se)), .fit_p_tests(a, b, c, d))
    hit <- rowSums(matrix(.fit_p_hit(pv, p), nrow = nrow(pv))) > 0
    if (acc$add(rows[hit[rows]])) return(out())
    for (i in acc$open(rows)) {
      if (!length(acc$open(i))) next
      if (.fit_p_hit(.fit_p_fisher(a[i], a[i] + b[i], c[i] + d[i], M1), p) && acc$add(i)) break
    }
    return(out())
  }
  w_lo <- .fit_win(fit$lo, fit$lo_log, if (fit$lo_log) pad_l else pad_n)
  w_up <- .fit_win(fit$up, fit$up_log, if (fit$up_log) pad_l else pad_n)
  for (z in c(qnorm(.975), 1.96)) {
    k <- .fit_katz(a, b, c, d, z)
    hit <- rr_ok & (anyNA(w_lo) | in_w(k$lo, w_lo)) & (anyNA(w_up) | in_w(k$up, w_up))
    if (acc$add(which(hit))) break
  }
  out()
}

#' Choose the 2x2 table behind a printed risk ratio, or say why none can be chosen
#' @noRd
.fit_rr_select <- function(fit, rr, logrr_se, n_cases, n_controls) {
  if (is.null(fit)) fit <- .fit_default_rec(rr, logrr_se)
  f <- .fit_rr_tables(fit, n_cases, n_controls)
  if (f$status != "ok") {
    return(list(status = f$status, table = NULL,
                or = if (length(f$or)) range(f$or) else c(NA_real_, NA_real_)))
  }
  ka <- .fit_katz(f$a, f$b, f$c, f$d, 1)
  pick <- if (is.finite(logrr_se)) which.min((ka$se^2 - logrr_se^2)^2) else 1L
  list(status = "ok", or = range(f$or),
       table = data.frame(n_cases_exp = f$a[pick], n_cases_nexp = f$c[pick],
                          n_controls_exp = f$b[pick], n_controls_nexp = f$d[pick]))
}

# ---- saying why no ratio is returned -----------------------------------------------------
# .or_to_rr() / .rr_to_or() run once per row; they signal the refusal with this condition and
# es_from_or_se() / es_from_rr_se() gather the rows into one warning per method and cause.
.fit_signal <- function(status, method) {
  cond <- structure(class = c("mcv_fit_refusal", "warning", "condition"),
                    list(message = paste0("2x2 reconstruction refused (", method, ", ", status, ")"),
                         call = NULL, status = status, method = method))
  warning(cond)
}

.fit_rows_txt <- function(rows) {
  rows <- sort(unique(rows))
  if (length(rows) == 1L) return(paste0("row ", rows))
  shown <- if (length(rows) > 10L) c(rows[1:10], "...") else rows
  paste0("rows ", paste(shown, collapse = ", "))
}

.fit_warn <- function(hits, direction) {
  if (!length(hits)) return(invisible(NULL))
  st <- vapply(hits, `[[`, character(1), "status")
  me <- vapply(hits, `[[`, character(1), "method")
  rw <- vapply(hits, `[[`, numeric(1), "row")
  for (g in unique(paste(me, st))) {
    sel <- paste(me, st) == g
    method <- me[sel][1]; status <- st[sel][1]; rows <- .fit_rows_txt(rw[sel])
    if (direction == "or_to_rr") {
      margins <- if (method == "metaumbrella_exp") "these group sizes" else
        "these numbers of cases and controls"
      fix <- if (method == "metaumbrella_exp") "'n_cases', 'n_controls' or 'baseline_risk'" else
        "'n_exp' or 'n_nexp'"
      msg <- if (status == "ambiguous") {
        paste0("or_to_rr = '", method, "': for ", rows, ", several 2x2 tables with ", margins,
               " give back the odds ratio and its precision as entered, and their risk ratios ",
               "differ by more than 10%. The risk ratio is returned as NA. Supply ", fix,
               " to identify the table, or use or_to_rr = 'transpose' if the outcome is rare.")
      } else {
        paste0("or_to_rr = '", method, "': for ", rows, ", no 2x2 table with ", margins,
               " gives back the odds ratio and its precision as entered, as happens with an ",
               "adjusted odds ratio or one converted from another measure. The risk ratio is ",
               "returned as NA. Supply 'baseline_risk' and use or_to_rr = 'grant', or use ",
               "or_to_rr = 'transpose' if the outcome is rare.")
      }
    } else {
      msg <- if (status == "ambiguous") {
        paste0("rr_to_or = '", method, "': for ", rows, ", several 2x2 tables with these ",
               "numbers of cases and controls give back the risk ratio and its precision as ",
               "entered, and their odds ratios differ by more than 10%. The odds ratio is ",
               "returned as NA. Supply 'n_exp' or 'n_nexp' to identify the table, or use ",
               "rr_to_or = 'transpose' if the outcome is rare.")
      } else {
        paste0("rr_to_or = '", method, "': for ", rows, ", no 2x2 table with these numbers ",
               "of cases and controls gives back the risk ratio and its precision as entered, ",
               "as happens with an adjusted risk ratio or one converted from another measure. ",
               "The odds ratio is returned as NA. Supply 'baseline_risk' and use rr_to_or = ",
               "'grant', or use rr_to_or = 'transpose' if the outcome is rare.")
      }
    }
    warning(msg, call. = FALSE)
  }
  invisible(NULL)
}

# run the per-row conversion, gathering the refusals of the rows `idx` (dataset rows)
.fit_mapply <- function(FUN, idx, ...) {
  k <- 0L
  hits <- list()
  res <- withCallingHandlers(
    t(mapply(function(...) { k <<- k + 1L; FUN(...) }, ...)),
    mcv_fit_refusal = function(w) {
      hits[[length(hits) + 1L]] <<- list(row = as.numeric(idx[k]), status = w$status,
                                         method = w$method)
      invokeRestart("muffleWarning")
    }
  )
  attr(res, "fit_hits") <- hits
  res
}
