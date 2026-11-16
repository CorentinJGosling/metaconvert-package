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
#  G5 one group, pre / post means and SDs with the SD of the change and the correlation of
#     the row (the within-group checks E11 / E12) under mdw and dw;
#  G5y the same with small SDs printed in integers beside a low correlation at a large n,
#     where only the rounding of the two SDs keeps the correlation of the row within what
#     the sample allows (E12: the rounding of the pre and post SDs, which G5 did not reach).
# The generators G4b and G5y were added after the audit of 2026-11-15 (jB-10) found the two
# pads they read undetected: each fails on a copy of the package with that pad removed.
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
    md <- runif(k, -12, 12); se <- runif(k, 0.4, 4)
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
