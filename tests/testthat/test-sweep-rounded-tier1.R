## Permanent sweep: correct data printed in integers, to one and to two decimals, raise no
## [INVALID], no [UNUSUAL] or [DISCORDANT] of an arithmetic check and set no value to missing
## at Tier 1 from the rounding alone (the integer-pad family of nD-01, mD-04 and Q2 = B; audit of
## the diff 079b3b0..0e78fae, corrector F3; the Tier-1 generators of
## audit/2026-11-07b-diff-audit/scripts/main/22_rounded_correct_sweep.R, on a smaller grid):
##  G1 two arms of integer sum scores (10 items 0-4, with and without a floor effect): mean, SD,
##     five-number summary, baseline and change, score range 0-40 (V24, V28, V29, V67, V12,
##     V30, V18, V21);
##  G2 2x2 tables with and without an empty cell, the chi-square or the phi printed (V48, V5, V7);
##  G3 a user mean difference or OR with its SE and its interval printed at p decimals (V4, V11
##     at Tier 1; A6 is Tier 2's sweep);
##  G6 a reported SEM, SDC, SD of the differences or limits of agreement beside the scale SD (V56);
##  G7 plotted SD and SE bars with both ends, narrow enough to show one end at the mean by rounding
##     (V63 and its sister of an end at the plotted mean, fB-03 of the verification of 2026-11-22).
## Three generators approach the bounds that G1 and G3 never reach (audit of the diff
## 0e78fae..0222fd2, jB-10: the pads of V28, V67 (c) and V3 could be removed without the sweep
## failing):
##  G1x samples of two points at the ends of the possible score range, whose SD is the largest
##     their mean allows (V67 (c), attained);
##  G1y narrow samples sitting on their minimum, the minimum and maximum printed with one
##     decimal fewer than the mean (V28: a mean below its minimum as printed);
##  G3b a mean difference printed one decimal finer than its interval, its lower bound a little
##     under half a unit of the interval's last decimal below it (V3: a value outside its interval
##     as printed).
## One generator pins the levels of V30, which G1 almost never reaches (broad audit of 59f8bb0,
## hC-07: the sweep passed with the threshold of V30 lowered from 3 to 2 significant digits):
##  G1t a baseline SD repeated at the endpoint by construction, on one group or both, with 1 to 4
##     significant digits at the row's precision, each row against the decided level (one group
##     needs 4 for the alarm since QH3 of 2026-11-22, both groups 3). A guard
##     pin: the rule holds on 59f8bb0, and the block fails on a copy of the tree with the threshold
##     lowered (audit/2026-11-16-audit-large/fix/K3/).
## Every message of .validate_input_data() is read: a tagged one, or one setting a value to
## missing, fails the sweep, and so does the note of an asymmetric interval (V4) on the
## intervals of G3 printed in integers or to two decimals (on one decimal the triplet is read at
## two, the floor decided against stored trailing zeros, E-05 and P5, so the note there is the
## price of that rule and is not counted). Two exceptions are not a misread rounding: the
## cross-row checks (identical blocks between rows, V23 / V65) are switched off, and a repeated
## baseline SD of 3 significant digits or more, read at the precision of its row, stays
## [UNUSUAL] as decided (Q9, jB-07; a repeated mean no longer counts, QJ12 of 2026-11-16). The
## distributional band of the range/SD ratio reads the rounding too since the answers of
## 2026-11-13, so it is no longer an exception. Fails on 0e78fae through V30 (kM-11), V56 (kM-10)
## and V29's band. A value and its two bounds printed at one precision keep their order (rounding is
## monotone), hence G3b for V3; V2's pad is not read, because two bounds rounded at one precision
## never invert.

skip_on_cran()

.rnd_run <- function(df, measure) {
  res <- suppressWarnings(suppressMessages(
    convert_df(df, measure = measure, verbose = FALSE, flag_options = list(enable_cross_row = FALSE))))
  attr(res, "input_validation")
}
.rnd_tally <- function(msgs, data = NULL, asym = FALSE) {
  # the precision a row is printed at: the most decimals of its means and SDs, before and after,
  # in both arms (a stored 5.10 arrives as 5.1, so one value alone does not say it; jB-07)
  v30_cols <- c("mean_pre_exp", "mean_exp", "mean_pre_sd_exp", "mean_sd_exp",
                "mean_pre_nexp", "mean_nexp", "mean_pre_sd_nexp", "mean_sd_nexp")
  dec <- function(v) if (abs(v - round(v)) < 1e-9) 0L else
    nchar(sub(".*[.]", "", format(v, scientific = FALSE, digits = 15, drop0trailing = TRUE)))
  row_dp <- function(i) {
    if (is.null(data)) return(0L)
    v <- unlist(lapply(intersect(v30_cols, names(data)), function(cc) data[[cc]][i]))
    v <- v[is.finite(v)]
    if (length(v) == 0) 0L else max(vapply(v, dec, integer(1)))
  }
  sig_at <- function(v, dp) nchar(sub("^0+", "", gsub("[^0-9]", "", formatC(abs(v), format = "f", digits = dp))))
  m <- unlist(lapply(seq_along(msgs), function(i) {
    s <- unlist(strsplit(msgs[[i]], "; ", fixed = TRUE)); s <- s[nzchar(s)]
    v30 <- grepl("^\\[UNUSUAL\\] Baseline SD copied into endpoint slot", s)
    # A baseline SD repeated at the endpoint stays [UNUSUAL] when a tied SD has 3 significant
    # digits or more at the precision of its row (Q9 of 2026-11-03, QI = A for two arms, jB-07):
    # a decided rule, not a rounding the check misreads. A repeated mean does not make it one
    # (QJ12 of 2026-11-16). The SDs are read from the message, the precision from the data.
    dp_i <- row_dp(i)
    sig3 <- vapply(s, function(z) {
      v <- as.numeric(sub(".* = ", "", regmatches(z, gregexpr("'mean_pre_sd_(exp|nexp)' = [0-9.]+", z))[[1]]))
      length(v) > 0 && any(vapply(v, sig_at, integer(1), dp = dp_i) >= 3)
    }, logical(1))
    s[!(v30 & sig3)]
  }))
  hit <- grepl("^\\[(INVALID|UNUSUAL|DISCORDANT)\\]", m) | grepl("set to missing", m) |
    (asym & grepl("^\\[INFO\\] Asymmetric CI", m))
  sort(table(substr(m[hit], 1, 90)), decreasing = TRUE)
}
.rnd_expect_none <- function(msgs, label, data = NULL, asym = FALSE) {
  tb <- .rnd_tally(msgs, data, asym)
  expect_identical(length(tb), 0L,
                   info = paste0(label, ": ", paste(sprintf("%d x %s", as.integer(tb), names(tb)), collapse = " | ")))
}

# G1: integer sum scores, rounded at p decimals (the five-number summary keeps its integers)
.rnd_g1 <- function(p) {
  set.seed(20261107 + p)
  rows <- list()
  for (rep in 1:20) for (n in c(5, 10, 30, 100, 300)) {
    pr <- if (rep %% 2 == 0) c(.55, .25, .12, .05, .03) else c(.1, .2, .3, .25, .15)
    draw <- function(shift) {
      base <- replicate(n, sum(sample(0:4, 10, TRUE, prob = pr)))
      post <- pmin(40, pmax(0, round(base * 0.8 + stats::rnorm(n, shift, 3))))
      list(base = base, post = post)
    }
    e <- draw(2); cc <- draw(0)
    ch_e <- e$post - e$base; ch_c <- cc$post - cc$base
    # a zero SD is a degenerate sample, which V10 names whatever the rounding
    if (any(c(stats::sd(e$post), stats::sd(cc$post), stats::sd(e$base), stats::sd(cc$base),
              stats::sd(ch_e), stats::sd(ch_c)) == 0)) next
    q <- function(v) unname(stats::quantile(v, c(0, .25, .5, .75, 1), type = 7))
    qe <- q(e$post); qc <- q(cc$post)
    rows[[length(rows) + 1]] <- data.frame(
      study_id = paste0("g1_", rep, "_", n), n_exp = n, n_nexp = n,
      mean_exp = round(mean(e$post), p), mean_sd_exp = round(stats::sd(e$post), p),
      mean_nexp = round(mean(cc$post), p), mean_sd_nexp = round(stats::sd(cc$post), p),
      min_exp = qe[1], q1_exp = round(qe[2], p), med_exp = round(qe[3], p), q3_exp = round(qe[4], p), max_exp = qe[5],
      min_nexp = qc[1], q1_nexp = round(qc[2], p), med_nexp = round(qc[3], p), q3_nexp = round(qc[4], p),
      max_nexp = qc[5],
      mean_pre_exp = round(mean(e$base), p), mean_pre_sd_exp = round(stats::sd(e$base), p),
      mean_pre_nexp = round(mean(cc$base), p), mean_pre_sd_nexp = round(stats::sd(cc$base), p),
      mean_change_exp = round(mean(ch_e), p), mean_change_sd_exp = round(stats::sd(ch_e), p),
      mean_change_nexp = round(mean(ch_c), p), mean_change_sd_nexp = round(stats::sd(ch_c), p),
      score_min_possible = 0, score_max_possible = 40)
  }
  do.call(rbind, rows)
}
# G1x: every sample of n scores at the two ends of the possible range 0-40 (k at 40, n - k at 0),
# whose SD is the largest its mean allows on that range; mean and SD at p decimals (V67 (c))
.rnd_g1x <- function(p) {
  rows <- list()
  for (n in c(5, 6, 7, 8, 10, 12, 15, 20, 30)) for (k in seq_len(n - 1)) {
    v <- c(rep(0, n - k), rep(40, k)); w <- c(rep(0, k), rep(40, n - k))
    rows[[length(rows) + 1]] <- data.frame(
      study_id = paste0("g1x_", n, "_", k), n_exp = n, n_nexp = n,
      mean_exp = round(mean(v), p), mean_sd_exp = round(stats::sd(v), p),
      mean_nexp = round(mean(w), p), mean_sd_nexp = round(stats::sd(w), p),
      score_min_possible = 0, score_max_possible = 40)
  }
  do.call(rbind, rows)
}
# G1y: narrow samples whose mass sits on their minimum; the minimum and maximum printed at p
# decimals, the mean and SD at p + 1 (a mean that lies below its minimum as printed, V28)
.rnd_g1y <- function(p) {
  set.seed(20261116 + p)
  rows <- list()
  for (rep in 1:60) for (n in c(5, 10, 30)) {
    a <- stats::runif(1, 1, 9)
    v <- a + stats::rbeta(n, 0.5, 3); w <- a + stats::rbeta(n, 0.5, 3)
    # a zero SD is a degenerate sample, which V10 names whatever the rounding, and two SDs ten
    # times apart are V12's own case (a small sample drawn almost entirely on its minimum)
    s_vw <- c(stats::sd(v), stats::sd(w))
    if (any(round(s_vw, p + 1) == 0) || max(s_vw) / min(s_vw) > 3) next
    rows[[length(rows) + 1]] <- data.frame(
      study_id = paste0("g1y_", rep, "_", n), n_exp = n, n_nexp = n,
      mean_exp = round(mean(v), p + 1), mean_sd_exp = round(stats::sd(v), p + 1),
      min_exp = round(min(v), p), max_exp = round(max(v), p),
      mean_nexp = round(mean(w), p + 1), mean_sd_nexp = round(stats::sd(w), p + 1),
      min_nexp = round(min(w), p), max_nexp = round(max(w), p))
  }
  do.call(rbind, rows)
}
# G2: 2x2 tables, many with an empty cell; the chi-square printed at p decimals, or the phi
# at p + 1 (a phi is printed with decimals: one stored as an integer is -1, 0 or 1)
.rnd_g2 <- function(p, phi = FALSE) {
  set.seed(20261108 + p)
  rows <- list()
  for (rep in 1:150) {
    n1 <- sample(c(10, 20, 40, 80, 200), 1); n2 <- sample(c(10, 20, 40, 80, 200), 1)
    a <- if (rep %% 3 == 0) 0 else stats::rbinom(1, n1, stats::runif(1, .05, .9))
    cc <- if (rep %% 5 == 0) 0 else stats::rbinom(1, n2, stats::runif(1, .05, .9))
    b <- n1 - a; d <- n2 - cc; N <- n1 + n2; m1 <- a + cc; m0 <- b + d
    if (m1 == 0 || m0 == 0) next
    ph <- (a * d - b * cc) / sqrt(n1 * n2 * m1 * m0)
    rows[[length(rows) + 1]] <- if (phi) {
      data.frame(study_id = paste0("g2b_", rep), n_exp = n1, n_nexp = n2, n_cases = m1, n_controls = m0,
                 phi = round(ph, p + 1))
    } else {
      data.frame(study_id = paste0("g2_", rep), n_exp = n1, n_nexp = n2, n_cases = m1, n_controls = m0,
                 chisq = round(N * ph^2, p), reverse_chisq = ph < 0)
    }
  }
  do.call(rbind, rows)
}
# G3: a user mean difference or odds ratio, its SE at 2 decimals, the value and the interval
# at p decimals
.rnd_g3 <- function(p, kind) {
  set.seed(20261109 + p)
  k <- 150
  if (kind == "md") {
    md <- stats::runif(k, -12, 12); se <- stats::runif(k, 0.4, 4)
    data.frame(study_id = paste0("g3md_", 1:k), user_es_crude = round(md, p),
               user_es_original_measure_crude = "md", user_se_crude = round(se, 2),
               user_ci_lo_crude = round(md - 1.96 * se, p), user_ci_up_crude = round(md + 1.96 * se, p),
               n_exp = 50, n_nexp = 50)
  } else {
    lor <- stats::runif(k, -1, 3); se <- stats::runif(k, 0.2, 0.9)
    data.frame(study_id = paste0("g3or_", 1:k), user_es_crude = round(exp(lor), p),
               user_es_original_measure_crude = "or", user_se_crude = round(se, 2),
               user_ci_lo_crude = round(exp(lor - 1.96 * se), p), user_ci_up_crude = round(exp(lor + 1.96 * se), p),
               n_exp = 100, n_nexp = 100)
  }
}
# G3b: a mean difference printed with p + 1 decimals and its interval with p, the lower bound 0.35 to
# 0.45 unit of the interval's last decimal below it, the upper one 3 to 8 units above. The lower bound
# rounds up past the estimate on about one row in twenty, by one unit of the estimate's last decimal
# exactly, which V3's pad (one unit of the finest decimal of the triplet) admits (V3: a value outside
# its interval). Closer than 0.35 unit the crossing reaches two units and V3 fires on correct data,
# the price of reading a triplet at its finest precision.
.rnd_g3b <- function(p) {
  set.seed(20261117 + p)
  k <- 150; u <- 10^(-p)
  md <- stats::runif(k, -5, 5)
  data.frame(study_id = paste0("g3b_", 1:k), md = round(md, p + 1),
             md_ci_lo = round(md - stats::runif(k, 0.35, 0.45) * u, p),
             md_ci_up = round(md + stats::runif(k, 3, 8) * u, p), n_exp = 50, n_nexp = 50)
}
# G1t: a baseline SD repeated at the endpoint by construction, on one group or on both, printed in
# integers, to one or to two decimals, with 1, 2 or 3 significant digits at the row's precision
# (broad audit of 59f8bb0, hC-07: G1 almost never draws a tie of 2 significant digits, and the sweep
# passed with the threshold of V30 lowered from 3 to 2). The level each row must get is the decided
# rule (Q9, QI = A, jB-07, QH3): a tie on one group is read only at 2 decimals or more; [INFO] when
# every tied SD has fewer than 3 significant digits (both groups) or fewer than 4 (one group, the
# maintainer's QH3 = A of 2026-11-22, hC-06), [UNUSUAL] otherwise. The means move between the two
# time points (a repeated mean is not part of this generator).
.rnd_g1t <- function() {
  # tied SD values per precision, with their significant digits at that precision (a stored 5 at
  # one decimal is 5.0, two digits)
  ties <- list(`0` = list(v = c(4, 12, 123), sig = c(1, 2, 3)),
               `1` = list(v = c(5, 3.7, 12.3), sig = c(2, 2, 3)),
               `2` = list(v = c(0.07, 0.85, 1.25, 12.34), sig = c(1, 2, 3, 4)))
  # the second group's tie, one printing unit above: the same number of significant digits
  rows <- list()
  for (p in 0:2) for (j in seq_along(ties[[as.character(p)]]$v)) for (arms in c("one", "both")) {
    u <- 10^(-p); v <- ties[[as.character(p)]]$v[j]; sg <- ties[[as.character(p)]]$sig[j]
    # the means of the row at exactly p decimals (none ends in 0, which a stored value loses)
    m <- switch(as.character(p), `0` = c(20, 23, 21, 22), `1` = c(20.4, 23.4, 21.1, 22.6),
                `2` = c(2.04, 2.34, 2.11, 2.26))
    # a tie of one arm whose mean does not repeat is a note where chance explains it, more than 0.5% of correct rows
    # at a pre-post correlation of 0.95 (lot 2 of 2.0.3, uE-03, the maintainer's G = b of 2026-12-08): the one-arm
    # rows are at 10 per group, where a tie of 12.34 printed to two decimals is still the alarm
    nn <- if (arms == "one") 10 else 30
    chance <- u / (sqrt(2 * pi) * v * sqrt((1 - 0.95^2) / (nn - 1))) > 0.005
    rows[[length(rows) + 1]] <- data.frame(
      study_id = sprintf("g1t_%d_%d_%s", p, j, arms), n_exp = nn, n_nexp = nn,
      mean_pre_exp = m[1], mean_exp = m[2], mean_pre_nexp = m[3], mean_nexp = m[4],
      mean_pre_sd_exp = v, mean_sd_exp = v,
      mean_pre_sd_nexp = round(v + u, p),
      mean_sd_nexp = round(if (arms == "both") v + u else v + 2 * u, p),
      expect = if (arms == "one" && p < 2) "none" else if (sg < (if (arms == "one") 4 else 3)) "INFO" else
        if (arms == "one" && chance) "INFO" else "UNUSUAL")
  }
  do.call(rbind, rows)
}
# G6: the SEM a reported value gives beside the scale SD, the two printed at p decimals
.rnd_g6 <- function(p) {
  set.seed(20261110 + p)
  k <- 150
  sd <- stats::runif(k, 2, 15); icc <- sample(c(0.05, 0.2, 0.5, 0.8), k, TRUE)
  sem <- sd * sqrt(1 - icc)
  kind <- rep(c("sem", "sdc", "sd_diff", "loa"), length.out = k)
  data.frame(study_id = paste0("g6_", 1:k), scale_sd = round(sd, p),
             sem = ifelse(kind == "sem", round(sem, p), NA),
             sdc = ifelse(kind == "sdc", round(1.96 * sqrt(2) * sem, p), NA),
             sdc_level = ifelse(kind == "sdc", 95, NA),
             sd_diff = ifelse(kind == "sd_diff", round(sqrt(2) * sem, p), NA),
             loa_lo = ifelse(kind == "loa", round(-1.96 * sqrt(2) * sem, p), NA),
             loa_up = ifelse(kind == "loa", round(1.96 * sqrt(2) * sem, p), NA),
             n_sample = 60, sem_basis = "test_retest")
}

# G7: plotted error bars of correct data, both ends printed at p decimals, the half-width from 0.55 to
# 4 printing units (third correction round of the broad audit of 59f8bb0, fB-03: a bar with one end
# at the plotted mean and the other not is named, and a bar narrower than one unit can show one end at
# the mean by rounding alone). SD and SE bars of plotted means, SE bars of plotted ANCOVA means.
.rnd_g7 <- function(p) {
  set.seed(20261122 + p)
  k <- 150; u <- 10^(-p)
  m1 <- stats::runif(k, 5, 20); m2 <- m1 - stats::runif(k, 0.5, 2)
  h1 <- stats::runif(k, 0.55, 4) * u; h2 <- stats::runif(k, 0.55, 4) * u
  typ <- rep(c("plot_mean_sd", "plot_mean_se", "plot_ancova_mean_se"), length.out = k)
  d <- data.frame(study_id = paste0("g7_", 1:k), n_exp = 30, n_nexp = 30)
  for (cc in c("plot_mean_exp", "plot_mean_nexp", "plot_ancova_mean_exp", "plot_ancova_mean_nexp",
               paste0(rep(unique(typ), each = 4), c("_lo_exp", "_up_exp", "_lo_nexp", "_up_nexp")))) d[[cc]] <- NA_real_
  for (i in seq_len(k)) {
    mc <- if (typ[i] == "plot_ancova_mean_se") "plot_ancova_mean" else "plot_mean"
    d[i, paste0(mc, "_exp")] <- round(m1[i], p); d[i, paste0(mc, "_nexp")] <- round(m2[i], p)
    d[i, paste0(typ[i], "_lo_exp")] <- round(m1[i] - h1[i], p); d[i, paste0(typ[i], "_up_exp")] <- round(m1[i] + h1[i], p)
    d[i, paste0(typ[i], "_lo_nexp")] <- round(m2[i] - h2[i], p); d[i, paste0(typ[i], "_up_nexp")] <- round(m2[i] + h2[i], p)
  }
  d$cov_outcome_r <- ifelse(typ == "plot_ancova_mean_se", 0.5, NA)
  d$n_cov_ancova <- ifelse(typ == "plot_ancova_mean_se", 1, NA)
  d
}

test_that("fB-03, sweep G7: correct plotted bars printed in integers or decimals raise no Tier-1 alarm", {
  for (p in 0:2) .rnd_expect_none(.rnd_run(.rnd_g7(p), "md"), sprintf("G7, %d decimals", p))
})

test_that("sweep G1: correct sum scores printed in integers or decimals raise no arithmetic Tier-1 alarm (V30 included, kM-11)", {
  for (p in 0:2) {
    d <- .rnd_g1(p)
    .rnd_expect_none(.rnd_run(d, "md"), sprintf("G1, %d decimals", p), data = d)
  }
})

test_that("hC-07, sweep G1t: a baseline SD repeated at the endpoint gets the decided level, whatever its digits and precision (V30)", {
  d <- .rnd_g1t()
  iv <- .rnd_run(d[, setdiff(names(d), "expect")], "md")
  got <- ifelse(grepl("[UNUSUAL] Baseline SD copied", iv, fixed = TRUE), "UNUSUAL",
                ifelse(grepl("[INFO] Baseline SD repeated", iv, fixed = TRUE), "INFO", "none"))
  expect_identical(got, d$expect, info = paste(sprintf("%s: %s, expected %s", d$study_id, got, d$expect)[got != d$expect],
                                               collapse = " | "))
  # and no other alarm on these correct rows (the [UNUSUAL] of 3 significant digits is the decided one)
  .rnd_expect_none(iv, "G1t", data = d)
})

test_that("sweep G1x, G1y: samples at the bounds of V67 (c) and V28, printed in integers or decimals, raise no arithmetic alarm (jB-10)", {
  for (p in 0:2) {
    d <- .rnd_g1x(p)
    .rnd_expect_none(.rnd_run(d, "md"), sprintf("G1x, %d decimals", p), data = d)
    d <- .rnd_g1y(p)
    .rnd_expect_none(.rnd_run(d, "md"), sprintf("G1y, minimum and maximum at %d decimals", p), data = d)
  }
})

test_that("sweep G2: correct 2x2 tables with their chi-square or phi raise no Tier-1 alarm (V48, V5, V7)", {
  for (p in 0:2) {
    .rnd_expect_none(.rnd_run(.rnd_g2(p), "or"), sprintf("G2 chi-square, %d decimals", p))
    .rnd_expect_none(.rnd_run(.rnd_g2(p, phi = TRUE), "or"), sprintf("G2 phi, %d decimals", p + 1))
  }
})

test_that("sweep G3: a user mean difference or OR with a rounded interval raises no Tier-1 alarm, nor an asymmetry note in integers or two decimals (jB-10)", {
  for (p in 0:2) for (kind in c("md", "or")) {
    if (kind == "or" && p == 0) next
    .rnd_expect_none(.rnd_run(.rnd_g3(p, kind), kind), sprintf("G3 %s, %d decimals", kind, p),
                     asym = p != 1)
  }
  # G3b draws its two half-widths apart to reach the crossing of V3, so its intervals are asymmetric, which V4 says since
  # 2026-12-30: that alert is set aside here
  for (p in 0:2) {
    m <- lapply(.rnd_run(.rnd_g3b(p), "md"), function(v) gsub("\\[UNUSUAL\\] Asymmetric CI[^;]*", "[INFO] asymmetric", v))
    .rnd_expect_none(m, sprintf("G3b, interval at %d decimals", p))
  }
})

# G3c: a symmetric interval of a mean difference or an SMD, the estimate and the interval printed with
# 0 to 3 decimals each, the estimate a whole number, or with at least as many as the interval or two fewer: rounding alone never
# gives the asymmetry alert
test_that("sweep G3c: a symmetric interval whose estimate has another number of decimals raises no asymmetry alert", {
  set.seed(20261230)
  for (pi in 0:3) for (pe in unique(c(pi:3, max(0, pi - 2)))) for (kind in c("md", "g")) {
    k <- 60; es <- stats::runif(k, -2, 2); hw <- stats::runif(k, 0.06, 1.5)
    d <- data.frame(study_id = paste0("g3c_", 1:k), user_es_crude = round(es, pe), user_ci_lo_crude = round(es - hw, pi),
                    user_ci_up_crude = round(es + hw, pi), user_es_original_measure_crude = kind, n_exp = 50, n_nexp = 50)
    m <- .rnd_run(d[d$user_ci_lo_crude < d$user_ci_up_crude, ], kind)
    expect_false(any(grepl("[UNUSUAL] Asymmetric CI", unlist(m), fixed = TRUE)), info = paste(kind, pi, pe))
  }
})

test_that("sweep G6: a correct SEM, SDC, SD of the differences or limits of agreement beside the scale SD raise no V56 alarm (kM-10)", {
  for (p in 0:2) .rnd_expect_none(.rnd_run(.rnd_g6(p), "sem"), sprintf("G6, %d decimals", p))
})

# G1s: a pre/post SD that is the other SDs of its row divided by about the square root of n (V72,
# 2.0.3: an SE entered as an SD). Three SDs of 11, 12 and 13, the fourth drawn from its true value
# just at the gate of the check (the median of the others over 2 exp(w), w = qnorm(.999) /
# sqrt(n - 1)) to half a unit of the printed decimal above it, then printed: a value that is not
# named as it is must not be named once rounded down (the check reads the SD at the high end of its
# rounding, answer 2a of the maintainer, 2026-12-07). n of 10, 25 and 50 per group, where the second
# gate (the SD times sqrt(n) near the others) holds; the small SD in each of the four columns.
.rnd_g1s <- function(p) {
  set.seed(20261207 + p)
  cols <- c("mean_pre_sd_exp", "mean_sd_exp", "mean_pre_sd_nexp", "mean_sd_nexp")
  rows <- list()
  for (n in c(10, 25, 50)) for (j in 1:4) for (rep in 1:25) {
    g <- 12 / (2 * exp(stats::qnorm(0.999) * sqrt(1 / (n - 1))))
    s <- c(11, 12, 13)[sample(3)]
    v <- numeric(4); v[j] <- round(stats::runif(1, g, g + 0.5 * 10^(-p)), p); v[-j] <- s
    d <- data.frame(study_id = sprintf("g1s_%d_%d_%d", n, j, rep), n_exp = n, n_nexp = n,
                    mean_pre_exp = 50, mean_exp = 53, mean_pre_nexp = 50.5, mean_nexp = 51)
    for (k in 1:4) d[[cols[k]]] <- v[k]
    rows[[length(rows) + 1]] <- d
  }
  do.call(rbind, rows)
}

test_that("sweep G1s: an SD just above the gate of the SD check, printed in integers or decimals, is not named (V72, answer 2a)", {
  for (p in 0:2) {
    d <- .rnd_g1s(p)
    .rnd_expect_none(.rnd_run(d, "md"), sprintf("G1s, %d decimals", p), data = d)
  }
})
