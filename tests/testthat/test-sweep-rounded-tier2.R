# Sweep: correct data printed in integers, to one and to two decimals, must give no tagged
# message from a post-computation check that compares printed values (audit 2026-11-07b,
# the Tier-2 generators of its sweep of rounded correct data, with the answer QK). Each
# generator draws correct summary data, prints them at a precision, and runs them through
# convert_df() + summary():
#  G3 a user mean difference or odds ratio with its SE (2 decimals) and its interval printed
#     at p decimals: the CI-width check (A6), the other checks of the row;
#  G4 a user NNT printed to the nearest integer, or rounded up, beside a baseline risk
#     printed to 2 decimals (the minimum possible NNT, B5: the pad of the entered NNT);
#  G4b an NNT computed from a 2x2 table, so with no pad of its own, beside its baseline risk
#     printed to 2 decimals (B5: the pad of the baseline risk, which G4's NNT pad hid);
#  G4e the same with an empty exposed cell, the table entered by its proportions, its phi or
#     its chi-square (B5: the gap of the continuity correction, which only the cells gave; since
#     the fourth round, read on the record of the table the phi or chi-square route rebuilt);
#  G4f G4b's full tables entered by their phi or chi-square (B5: no gap of the correction on a
#     table the route rebuilt without an empty cell, the rounding of the printed risk only);
#  G4c a user risk difference printed to 2 decimals beside a baseline risk printed to 3 or 4
#     decimals, the risk of the exposed group near 0 (B5 under nnt, and the same bound read on
#     the risk difference under rd: the pad of the entered risk difference);
#  G4d a risk difference printed to 3 or 4 decimals beside a baseline risk printed to 2
#     decimals, the risk of the exposed group near 0, large groups (B6c under rd and B5 under
#     nnt: the pad of the printed baseline risk, which G4c's finer baseline risk hid);
#  G5 one group, pre / post means and SDs with the SD of the change and the correlation of
#     the row (the within-group checks E11 / E12) under mdw and dw;
#  G5y the same with small SDs printed in integers beside a low correlation at a large n,
#     where only the rounding of the two SDs keeps the correlation of the row within what
#     the sample allows (E12: the rounding of the pre and post SDs, which G5 did not reach).
# The generators G4b and G5y were added after the audit of 2026-11-15 (jB-10) found the two
# pads they read undetected: each fails on a copy of the package with that pad removed. G4c
# was added after the broad audit of 59f8bb0 (hB-07) found the pad of an entered risk
# difference undetected in the same way.
# A tagged message is an [INVALID], [UNUSUAL] or [DISCORDANT] flag. The one exception, by
# decision (P5 of 2026-10-08, kept by QK): a user interval with a decimal keeps the floor of
# two decimals in A6, so an odds ratio printed to one decimal may carry A6 and nothing else.
skip_on_cran()

.sw2_tagged <- function(x) {
  m <- unlist(strsplit(ifelse(is.na(x), "", x), "; ", fixed = TRUE))
  m[grepl("^\\[(INVALID|UNUSUAL|DISCORDANT)\\]", m)]
}
.sw2_flags <- function(df, measure) {
  r <- suppressWarnings(suppressMessages(convert_df(df, measure = measure, verbose = FALSE)))
  s <- suppressWarnings(suppressMessages(summary(r, flag_options = list(enable_cross_row = FALSE))))
  as.character(s$flags_crude)
}

test_that("sweep G3: a user md or OR with its SE and an interval printed at 0, 1 or 2 decimals", {
  set.seed(20261107)
  k <- 150
  for (p in 0:2) {
    # a mean difference of at most 2.4 SDs of the SD its SE implies at 50 / 50 (5 SE): the magnitude
    # check of md reads it in SDs since QH13 of the broad audit of 59f8bb0 (2026-11-22), and md 12 with
    # SE 0.4, 6 SDs, is no correct row (re-pinned: md and se were drawn apart, md up to 12)
    se <- runif(k, 0.4, 4); md <- runif(k, -1, 1) * pmin(12, 12 * se)
    df <- data.frame(study_id = paste0("md", seq_len(k)), user_es_crude = round(md, p),
                     user_es_original_measure_crude = "md", user_se_crude = round(se, 2),
                     user_ci_lo_crude = round(md - 1.96 * se, p), user_ci_up_crude = round(md + 1.96 * se, p),
                     n_exp = 50, n_nexp = 50)
    tg <- .sw2_tagged(.sw2_flags(df, "md"))
    expect_identical(tg, character(0), info = paste("md, p =", p, paste(head(tg, 3), collapse = " | ")))
    # odds ratios of arms of 100 whose SE is one the arms allow (above 2 sqrt(2 / 100)); printed
    # in integers, an OR whose interval stays above 1.5 (a bound printed 0 is not an OR)
    lor <- if (p == 0) runif(k, 1.5, 3.5) else runif(k, -1, 3)
    se_l <- if (p == 0) runif(k, 0.3, 0.5) else runif(k, 0.3, 0.9)
    df_or <- data.frame(study_id = paste0("or", seq_len(k)), user_es_crude = round(exp(lor), p),
                        user_es_original_measure_crude = "or", user_se_crude = round(se_l, 2),
                        user_ci_lo_crude = round(exp(lor - 1.96 * se_l), p),
                        user_ci_up_crude = round(exp(lor + 1.96 * se_l), p), n_exp = 100, n_nexp = 100)
    tg_or <- .sw2_tagged(.sw2_flags(df_or, "or"))
    if (p == 1) tg_or <- tg_or[!grepl("^\\[DISCORDANT\\] CI width inconsistent with SE", tg_or)]
    expect_identical(tg_or, character(0), info = paste("or, p =", p, paste(head(tg_or, 3), collapse = " | ")))
  }
})

test_that("sweep G4: a user NNT printed as an integer beside its baseline risk", {
  set.seed(20261108)
  k <- 200
  for (mode in c("nearest", "ceiling")) {
    br <- runif(k, 0.05, 0.6); rrr <- runif(k, 0.3, 0.99)
    rd <- br * rrr; nnt <- 1 / rd; se_rd <- rd / runif(k, 2.5, 6)
    df <- data.frame(study_id = paste0("g4_", seq_len(k)),
                     user_es_crude = if (mode == "nearest") round(nnt) else ceiling(nnt),
                     user_es_original_measure_crude = "nnt", user_se_crude = round(se_rd / rd^2, 2),
                     baseline_risk = round(br, 2), n_exp = 200, n_nexp = 200)
    tg <- .sw2_tagged(.sw2_flags(df, "nnt"))
    expect_identical(tg, character(0), info = paste(mode, paste(head(tg, 3), collapse = " | ")))
  }
})

test_that("sweep G4b: an NNT computed from a 2x2 table beside its baseline risk printed to 2 decimals", {
  # 1 or 2 events among about 1000 exposed: the risk difference sits just below the risk of the
  # non-exposed group, so the NNT sits just above its floor, 1 / risk, and only the rounding of
  # the printed risk keeps a correct table above it
  set.seed(20261116)
  k <- 200
  nn <- sample(250:350, k, TRUE); ne <- sample(900:1100, k, TRUE)
  cn <- vapply(nn, function(x) sample(round(0.05 * x):round(0.6 * x), 1), numeric(1))
  ce <- sample(1:2, k, TRUE)
  df <- data.frame(study_id = paste0("g4b_", seq_len(k)), n_cases_exp = ce, n_controls_exp = ne - ce,
                   n_cases_nexp = cn, n_controls_nexp = nn - cn, baseline_risk = round(cn / nn, 2))
  tg <- .sw2_tagged(.sw2_flags(df, "nnt"))
  expect_identical(tg, character(0), info = paste(head(tg, 3), collapse = " | "))
})

test_that("sweep G4e: a table with an empty exposed cell entered by its proportions, its phi or its chi-square", {
  # 0 events among the exposed, the NNT computed with 0.5 added to every cell, beside the control
  # risk printed to 2 decimals: the table is entered by the proportion of cases of each group, by
  # its phi with the four margins, or by its chi-square with the margins and reverse_chisq (fA-01 of
  # the verification of 2026-11-22: the cells allowed the gap of the correction, these three did
  # not). Phi and chi-square are printed towards 0, so that the printing does not cross the bound
  # the margins allow
  set.seed(20261122)
  k <- 120
  ne <- sample(80:200, k, TRUE); nn <- sample(30:90, k, TRUE)
  cn <- vapply(nn, function(x) sample(round(0.05 * x):round(0.3 * x), 1), numeric(1))
  br <- round(cn / nn, 2)
  phi <- -(ne * cn) / sqrt(ne * nn * cn * (ne + nn - cn))
  chi <- (ne + nn) * phi^2
  base <- data.frame(study_id = paste0("g4e_", seq_len(k)), n_exp = ne, n_nexp = nn, baseline_risk = br)
  margins <- transform(base, n_cases = cn, n_controls = ne + nn - cn)
  sets <- list(
    prop = transform(base, prop_cases_exp = 0, prop_cases_nexp = round(cn / nn, 4)),
    phi = transform(margins, phi = sign(phi) * floor(abs(phi) * 1e4) / 1e4),
    chisq = transform(margins, chisq = floor(chi * 1e3) / 1e3, reverse_chisq = TRUE))
  for (nm in names(sets)) {
    tg <- .sw2_tagged(.sw2_flags(sets[[nm]], "nnt"))
    expect_identical(tg, character(0), info = paste(nm, paste(head(tg, 3), collapse = " | ")))
  }
})

test_that("sweep G4f: a full table entered by its phi or its chi-square beside its baseline risk printed to 2 decimals", {
  # G4b's tables (1 or 2 events among about 1000 exposed, no empty cell) entered by their phi with the
  # four margins, or by their chi-square with the margins and reverse_chisq: the table the route
  # rebuilds has no empty cell, so B5 allows no gap of the correction there (eF-05 of the verification
  # of 2026-11-23, decided by the maintainer on 2026-11-24), only the rounding of the printed risk.
  # Phi and chi-square printed to 6 and 4 decimals, towards 0, so that the table rebuilt is the table
  set.seed(20261125)
  k <- 100
  nn <- sample(250:350, k, TRUE); ne <- sample(900:1100, k, TRUE)
  cn <- vapply(nn, function(x) sample(round(0.05 * x):round(0.6 * x), 1), numeric(1))
  ce <- sample(1:2, k, TRUE)
  m1 <- ce + cn; m0 <- ne + nn - m1
  phi <- (ce * (nn - cn) - (ne - ce) * cn) / sqrt(ne * nn * m1 * m0)
  base <- data.frame(study_id = paste0("g4f_", seq_len(k)), n_exp = ne, n_nexp = nn, n_cases = m1, n_controls = m0,
                     baseline_risk = round(cn / nn, 2))
  sets <- list(phi = transform(base, phi = sign(phi) * floor(abs(phi) * 1e6) / 1e6),
               chisq = transform(base, chisq = floor((ne + nn) * phi^2 * 1e4) / 1e4, reverse_chisq = TRUE))
  for (nm in names(sets)) {
    tg <- .sw2_tagged(.sw2_flags(sets[[nm]], "nnt"))
    expect_identical(tg, character(0), info = paste(nm, paste(head(tg, 3), collapse = " | ")))
  }
})

test_that("sweep G4c: a user risk difference printed to 2 decimals beside a finer baseline risk", {
  # broad audit of 59f8bb0, hB-07: the pad of an entered risk difference (B5, jB-03) had no
  # generator, so removing it left this sweep green while a correct row became [INVALID]. The
  # risk of the exposed group is close to 0, so the risk difference sits just below the baseline
  # risk and only its own rounding keeps a correct value within it; read under nnt (B5) and under
  # rd (the same bound read on the risk difference)
  set.seed(20261117)
  k <- 200
  br <- runif(k, 0.05, 0.6); pt <- runif(k, 0, 0.006)
  rd <- br - pt
  df <- data.frame(study_id = paste0("g4c_", seq_len(k)), user_es_crude = round(rd, 2),
                   user_es_original_measure_crude = "rd", user_se_crude = round(rd / runif(k, 3, 6), 3),
                   baseline_risk = round(br, sample(3:4, k, TRUE)), n_exp = 300, n_nexp = 300)
  for (m in c("nnt", "rd")) {
    tg <- .sw2_tagged(.sw2_flags(df, m))
    expect_identical(tg, character(0), info = paste(m, paste(head(tg, 3), collapse = " | ")))
  }
  # the generator reaches the case: some printed risk differences lie above their baseline risk
  expect_true(any(round(rd, 2) > round(br, 4)))
})

test_that("sweep G4d: a risk difference printed to 3 or 4 decimals beside a baseline risk printed to 2", {
  # verification of 2026-11-17, gD-08: the pad of the baseline risk read by B6c (and by B5 under
  # nnt) had no generator where it is the pad that matters: G4c prints the baseline risk finer
  # than the risk difference. Here the baseline risk is printed to 2 decimals and the risk
  # difference finer, the risk of the exposed group close to 0, so a correct risk difference can
  # exceed its printed baseline risk by up to half a unit of its last decimal. The groups are
  # large, so the margin of the 0.5 continuity correction, 0.5 / (n_nexp + 1), stays well below
  # that pad and cannot hide its removal. Entered as the rd column with its SE (the route B6c
  # reads), under rd and under nnt.
  set.seed(20261122)
  k <- 300
  br <- runif(k, 0.05, 0.6); pt <- runif(k, 0, 0.004)
  rd <- round(br - pt, sample(3:4, k, TRUE))
  df <- data.frame(study_id = paste0("g4d_", seq_len(k)), rd = rd, rd_se = round(rd / runif(k, 3, 6), 4),
                   baseline_risk = round(br, 2), n_exp = 2000, n_nexp = 2000)
  for (m in c("rd", "nnt")) {
    tg <- .sw2_tagged(.sw2_flags(df, m))
    expect_identical(tg, character(0), info = paste(m, paste(head(tg, 3), collapse = " | ")))
  }
  # the generator reaches the case: some printed risk differences lie above their printed baseline
  # risk by more than the margin of the continuity correction (0.5 / 2001)
  expect_true(sum(rd - round(br, 2) > 0.5 / 2001) >= 10)
})

test_that("sweep G5: one group pre / post means, SDs and the SD of the change, printed rounded", {
  set.seed(20261109)
  rows <- list()
  for (rep in 1:12) for (n in c(10, 30, 100)) for (r in c(0.3, 0.6, 0.85)) {
    # pre ~ N(50, 10), post ~ N(45, 11), correlation r
    z1 <- rnorm(n); z2 <- rnorm(n)
    x <- cbind(50 + 10 * z1, 45 + 11 * (r * z1 + sqrt(1 - r^2) * z2))
    ch <- x[, 2] - x[, 1]
    rows[[length(rows) + 1]] <- list(id = paste0("g5_", rep, "_", n, "_", r), n = n, x = x, ch = ch)
  }
  for (p in 0:1) {
    df <- do.call(rbind, lapply(rows, function(w) data.frame(
      study_id = w$id, n_exp = w$n,
      mean_pre_exp = round(mean(w$x[, 1]), p), mean_pre_sd_exp = round(sd(w$x[, 1]), p),
      mean_exp = round(mean(w$x[, 2]), p), mean_sd_exp = round(sd(w$x[, 2]), p),
      mean_change_exp = round(mean(w$ch), p), mean_change_sd_exp = round(sd(w$ch), p),
      r_pre_post_exp = round(cor(w$x[, 1], w$x[, 2]), 2))))
    for (m in c("mdw", "dw")) {
      tg <- .sw2_tagged(.sw2_flags(df, m))
      expect_identical(tg, character(0), info = paste(m, "p =", p, paste(head(tg, 3), collapse = " | ")))
    }
  }
})

test_that("sweep G5y: small pre / post SDs printed in integers beside a low correlation at a large n", {
  # SDs of 1.5 to 3.5 printed in integers move the correlation the row's own values give by 0.2
  # or more, which at n = 500 lies beyond what the sample allows for a true correlation of 0:
  # only the rounding of the two SDs keeps such a row unflagged. The change is printed to one
  # decimal, so its own rounding does not cover it.
  set.seed(20261118)
  rows <- list()
  for (rep in 1:6) for (n in c(50, 200, 500)) for (r in c(0, 0.2, 0.5)) {
    z1 <- rnorm(n); z2 <- rnorm(n)
    s0 <- runif(1, 1.5, 3.5); s1 <- runif(1, 1.5, 3.5)
    x <- cbind(20 + s0 * z1, 19 + s1 * (r * z1 + sqrt(1 - r^2) * z2))
    rows[[length(rows) + 1]] <- list(id = paste0("g5y_", rep, "_", n, "_", r), n = n, x = x, ch = x[, 2] - x[, 1])
  }
  df <- do.call(rbind, lapply(rows, function(w) data.frame(
    study_id = w$id, n_exp = w$n,
    mean_pre_exp = round(mean(w$x[, 1])), mean_pre_sd_exp = round(sd(w$x[, 1])),
    mean_exp = round(mean(w$x[, 2])), mean_sd_exp = round(sd(w$x[, 2])),
    mean_change_exp = round(mean(w$ch), 1), mean_change_sd_exp = round(sd(w$ch), 1))))
  for (m in c("mdw", "dw")) {
    tg <- .sw2_tagged(.sw2_flags(df, m))
    expect_identical(tg, character(0), info = paste(m, paste(head(tg, 3), collapse = " | ")))
  }
})
