## Permanent sweep: correct data printed in integers, to one and to two decimals, raise no
## [INVALID], no [UNUSUAL] or [DISCORDANT] of an arithmetic check and set no value to missing
## at Tier 1 from the rounding alone (the integer-pad family of nD-01, mD-04 and Q2 = B; audit of
## the diff 079b3b0..0e78fae, corrector F3; the Tier-1 generators of
## audit/2026-11-07b-diff-audit/scripts/main/22_rounded_correct_sweep.R, on a smaller grid):
##  G1 two arms of integer sum scores (10 items 0-4, with and without a floor effect): mean, SD,
##     five-number summary, baseline and change, score range 0-40 (V24, V28, V29, V67, V12,
##     V30, V18, V21);
##  G2 2x2 tables with and without an empty cell, the chi-square or the phi printed (V48, V5, V7);
##  G3 a user mean difference or OR with its SE and its interval printed at p decimals (V2, V3,
##     V4, V11 at Tier 1; A6 is Tier 2's sweep);
##  G6 a reported SEM, SDC, SD of the differences or limits of agreement beside the scale SD (V56).
## Every message of .validate_input_data() is read: a tagged one, or one setting a value to
## missing, fails the sweep, with two exceptions that are not a misread rounding: the
## cross-row checks (identical blocks between rows, V23 / V65) are switched off, and a repeated
## baseline SD, or a repeated mean, of 3 significant digits or more stays [UNUSUAL] as decided
## (Q9, and the maintainer's answers of 2026-11-13). The distributional band of the range/SD
## ratio reads the rounding too since those answers, so it is no longer an exception. Fails on
## 0e78fae through V30 (kM-11), V56 (kM-10) and V29's band.

skip_on_cran()

.rnd_run <- function(df, measure) {
  res <- suppressWarnings(suppressMessages(
    convert_df(df, measure = measure, verbose = FALSE, flag_options = list(enable_cross_row = FALSE))))
  attr(res, "input_validation")
}
.rnd_tally <- function(msgs, data = NULL) {
  # a tied arm whose mean repeats too with 3 significant digits or more, read from the data
  # (V30's other signature; an integer mean repeating by chance does not count)
  sig <- function(v) nchar(sub("^0+", "", gsub("[^0-9]", "", format(abs(v), scientific = FALSE,
                                                                       digits = 15, drop0trailing = TRUE))))
  arm_tie <- function(sfx) {
    cols <- paste0(c("mean_pre_sd_", "mean_sd_", "mean_pre_", "mean_"), sfx)
    if (is.null(data) || !all(cols %in% names(data))) return(rep(FALSE, length(msgs)))
    v <- lapply(cols, function(cc) data[[cc]])
    !is.na(v[[1]]) & !is.na(v[[2]]) & v[[1]] == v[[2]] & !is.na(v[[3]]) & !is.na(v[[4]]) & v[[3]] == v[[4]] &
      vapply(v[[3]], function(z) !is.na(z) && sig(z) >= 3, logical(1))
  }
  mean_tie <- arm_tie("exp") | arm_tie("nexp")
  m <- unlist(lapply(seq_along(msgs), function(i) {
    s <- unlist(strsplit(msgs[[i]], "; ", fixed = TRUE)); s <- s[nzchar(s)]
    v30 <- grepl("^\\[UNUSUAL\\] Baseline SD copied into endpoint slot", s)
    # A baseline SD repeated at the endpoint stays [UNUSUAL] when the SD has 3 significant
    # digits or more (Q9 of 2026-11-03), or when the same arm repeats its mean too (Q9, and QI
    # = A for two arms): decided rules, not a rounding the check misreads. The SDs are read from
    # the message, the means from the data.
    sig3 <- vapply(s, function(z) {
      v <- sub(".* = ", "", regmatches(z, gregexpr("'mean_pre_sd_(exp|nexp)' = [0-9.]+", z))[[1]])
      length(v) > 0 && all(nchar(sub("^0+", "", gsub("[^0-9]", "", v))) >= 3)
    }, logical(1))
    s[!(v30 & (sig3 | mean_tie[i]))]
  }))
  hit <- grepl("^\\[(INVALID|UNUSUAL|DISCORDANT)\\]", m) | grepl("set to missing", m)
  sort(table(substr(m[hit], 1, 90)), decreasing = TRUE)
}
.rnd_expect_none <- function(msgs, label, data = NULL) {
  tb <- .rnd_tally(msgs, data)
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

test_that("sweep G1: correct sum scores printed in integers or decimals raise no arithmetic Tier-1 alarm (V30 included, kM-11)", {
  for (p in 0:2) {
    d <- .rnd_g1(p)
    .rnd_expect_none(.rnd_run(d, "md"), sprintf("G1, %d decimals", p), data = d)
  }
})

test_that("sweep G2: correct 2x2 tables with their chi-square or phi raise no Tier-1 alarm (V48, V5, V7)", {
  for (p in 0:2) {
    .rnd_expect_none(.rnd_run(.rnd_g2(p), "or"), sprintf("G2 chi-square, %d decimals", p))
    .rnd_expect_none(.rnd_run(.rnd_g2(p, phi = TRUE), "or"), sprintf("G2 phi, %d decimals", p + 1))
  }
})

test_that("sweep G3: a user mean difference or OR with a rounded interval raises no Tier-1 alarm", {
  for (p in 0:2) for (kind in c("md", "or")) {
    if (kind == "or" && p == 0) next
    .rnd_expect_none(.rnd_run(.rnd_g3(p, kind), kind), sprintf("G3 %s, %d decimals", kind, p))
  }
})

test_that("sweep G6: a correct SEM, SDC, SD of the differences or limits of agreement beside the scale SD raise no V56 alarm (kM-10)", {
  for (p in 0:2) .rnd_expect_none(.rnd_run(.rnd_g6(p), "sem"), sprintf("G6, %d decimals", p))
})
