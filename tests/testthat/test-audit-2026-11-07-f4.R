# Input checks (Tier 1) of the audit of the diff 8b318e1..079b3b0 (audit/2026-11-07-diff-audit,
# corrector F4). Every block fails on tree_079b3b0. The expected values are computed by hand
# (the formula is written beside each one) or read off the native column the user value is
# compared with.
skip_on_cran()

.f4_q <- function(expr) suppressWarnings(suppressMessages(expr))
.f4_conv <- function(d, m, ...) .f4_q(convert_df(d, measure = m, verbose = FALSE, ...))
.f4_iv <- function(d, m, ...) attr(.f4_conv(d, m, ...), "input_validation")
.f4_sum <- function(d, m, ...) .f4_q(summary(.f4_conv(d, m, ...), flags = TRUE))
.f4_vid <- function(d, m = NULL, ...) metaConvert:::.validate_input_data(d, measure = m, verbose = FALSE, ...)$issues

test_that("mD-01 / mD-02 / mD-03: a user value outside the domain of its type is refused as the native column is, typed or with a blank label, and with its interval", {
  # Every type a user value can be entered as, classified: bounded (with the native column
  # whose range check it must reproduce, or the bound derived by hand where there is none)
  # or unbounded. A type added to the user routes without a decision here fails the block.
  types <- union(metaConvert:::.known_es_types(), metaConvert:::.user_other_measures())
  unbounded <- c("d", "g", "md", "logor", "logrr", "z", "logirr", "dw", "gw", "mdw", "loghr",
                 "zp", "logvr", "logcvr", "sem")
  dom <- list(
    r     = list(native = "pearson_r",      vals = c(-1.5, -0.5, 0.5, 1.5)),
    rp    = list(native = "pearson_r",      vals = c(-1.3, 0.4, 1.3)),   # a correlation too
    rd    = list(native = "rd",             vals = c(-15, -0.2, 0.3, 15)),
    prop  = list(native = "prop",           vals = c(-0.1, 0.3, 1.2)),
    alpha = list(native = "cronbach_alpha", vals = c(-0.3, 0.8, 1.05)),
    omega = list(native = "omega",          vals = c(-0.2, 0.8, 1.1)),
    icc   = list(native = "icc",            vals = c(-1.5, -0.3, 0.8, 1.1)),
    or    = list(native = "or",             vals = c(-2, 0, 2)),
    rr    = list(native = "rr",             vals = c(-2, 0, 2)),
    irr   = list(native = "or",             vals = c(-2, 0, 2)),   # a ratio, positive
    hr    = list(native = "or",             vals = c(-2, 0, 2)),
    nnt   = list(native = NA,               vals = c(-3, -0.5, 0.5, 4)))
  expect_setequal(c(names(dom), unbounded), types)
  # the measures under which a blank label is passed through as the measure itself
  blank_ok <- c("r", "rp", "rd", "nnt", "prop", "alpha", "omega", "icc")
  opts <- list(alpha_to_es = "raw", omega_to_es = "raw", icc_to_es = "raw")
  for (t in names(dom)) {
    for (v in dom[[t]]$vals) {
      native_bad <- if (is.na(dom[[t]]$native)) abs(v) < 1 else {
        nd <- data.frame(v); names(nd) <- dom[[t]]$native
        grepl("Out-of-range", .f4_vid(nd), fixed = TRUE)
      }
      for (lab in c(t, NA)) {
        if (is.na(lab) && !t %in% blank_ok) next
        d <- data.frame(n_sample = 100, user_es_crude = v, user_se_crude = 0.05,
                        user_ci_lo_crude = v - 0.01, user_ci_up_crude = v + 0.01,
                        user_es_original_measure_crude = lab)
        out <- do.call(metaConvert:::.validate_input_data,
                       c(list(d, measure = t, verbose = FALSE), opts))
        hit <- grepl("[INVALID] Out-of-range", out$issues, fixed = TRUE)
        expect_identical(hit, native_bad, info = sprintf("%s typed '%s' = %g", t, lab, v))
        if (native_bad) {
          # the value goes with its interval: no route rebuilds it from the bounds
          expect_true(is.na(out$data$user_es_crude) && is.na(out$data$user_ci_lo_crude) &&
                        is.na(out$data$user_ci_up_crude), info = sprintf("%s '%s' = %g", t, lab, v))
          expect_match(out$issues, "set to missing with its interval", fixed = TRUE)
          if (is.na(lab)) expect_match(out$issues, sprintf("with no type entered, read as '%s', the measure requested", t),
                                       fixed = TRUE)
        }
      }
    }
  }
  # through convert_df(): the blank-label RD of 15 (an RD entered as a percentage) is not
  # pooled, as the same value typed 'rd' was not
  d <- data.frame(study_id = c("a", "b"), n_sample = 100, user_es_crude = c(15, 0.3), user_se_crude = 0.05,
                  user_es_original_measure_crude = NA)
  s <- .f4_sum(d, "rd")
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], 0.3)
  # an omega of -0.2 and an ICC of -1.5 under the raw scale (mD-02), an OR of -2 (mD-03)
  d <- data.frame(study_id = c("a", "b"), n_sample = 100, user_es_crude = c(-0.2, 0.8), user_se_crude = 0.05,
                  user_es_original_measure_crude = "omega")
  expect_true(is.na(.f4_sum(d, "omega", omega_to_es = "raw")$es_crude[1]))
  d$user_es_crude <- c(-1.5, 0.8); d$user_es_original_measure_crude <- "icc"
  expect_true(is.na(.f4_sum(d, "icc", icc_to_es = "raw")$es_crude[1]))
  d$user_es_crude <- c(-2, 2); d$user_se_crude <- 0.3; d$user_es_original_measure_crude <- "odds ratio"
  expect_match(.f4_iv(d, "or")[1],
               "[INVALID] Out-of-range odds ratio: 'user_es_crude' = -2 entered as 'or' (valid: > 0), set to missing",
               fixed = TRUE)
  # an ICC with its number of measurements is bounded by V41's floor, as the native column:
  # a consistency ICC of 3 measurements by -1/(3 - 1) = -0.5
  nat <- .f4_vid(data.frame(icc = -0.6, n_measurements = 3, icc_type = "consistency"), "icc")
  expect_match(nat, "below the lower bound", fixed = TRUE)
  usr <- .f4_vid(data.frame(user_es_crude = -0.6, user_se_crude = 0.05, user_es_original_measure_crude = "icc",
                            n_measurements = 3, icc_type = "consistency"), "icc", icc_to_es = "raw")
  expect_match(usr, "(valid: [-0.5, 1])", fixed = TRUE)
  # an omega interval below 0 is named (V66), as the native omega_ci_lo is
  iv66 <- .f4_vid(data.frame(user_es_crude = 0.10, user_ci_lo_crude = -0.05, user_ci_up_crude = 0.25,
                             user_es_original_measure_crude = "omega", n_sample = 100), "omega")
  expect_match(iv66, "[UNUSUAL] Reported CI bound outside the valid range of an omega coefficient: 'user_ci_lo_crude' = -0.05 (valid: [0, 1])",
               fixed = TRUE)
  # a proportion interval beyond 1 with a blank label under prop (V66, mD-01)
  iv66b <- .f4_vid(data.frame(user_es_crude = 0.882, user_ci_lo_crude = 0.729, user_ci_up_crude = 1.036,
                              n_sample = 50), "prop")
  expect_match(iv66b, "outside the valid range of a proportion: 'user_ci_up_crude' = 1.036", fixed = TRUE)
})

test_that("mE-09: a user correlation of exactly 1 is set to missing with its interval, so that no route rebuilds it from the bounds", {
  d <- data.frame(study_id = "a", user_es_crude = 1, user_ci_lo_crude = 0.85, user_ci_up_crude = 0.99,
                  user_es_original_measure_crude = "r", n_sample = 50)
  s <- .f4_sum(d, "r")
  # before: tanh(mean(atanh(c(0.85, 0.99)))) = 0.9604 from the two bounds alone
  expect_true(is.na(s$es_crude) && is.na(s$se_crude))
  expect_match(attr(.f4_conv(d, "r"), "input_validation"),
               "[INVALID] Perfect correlation: 'user_es_crude' = 1 (entered as 'r') implies SE = 0 (infinite precision), set to missing with its interval",
               fixed = TRUE)
  # a Fisher z whose tanh is 1, a partial r of -1, and a blank label under r
  for (case in list(list(v = 20, lab = "z", m = "z"), list(v = -1, lab = "rp", m = "rp"),
                    list(v = 1, lab = NA, m = "r"))) {
    d2 <- data.frame(study_id = "a", user_es_crude = case$v,
                     user_ci_lo_crude = if (case$v > 0) 0.85 else -0.99,
                     user_ci_up_crude = if (case$v > 0) 0.99 else -0.85,
                     user_es_original_measure_crude = case$lab, n_sample = 50)
    out <- .f4_vid(d2[, -1], case$m)
    expect_match(out, "Perfect correlation", fixed = TRUE)
    expect_match(out, "set to missing with its interval", fixed = TRUE)
    expect_true(is.na(.f4_sum(d2, case$m)$es_crude), info = paste(case$lab, case$m))
  }
  # without an interval the message is unchanged
  iv1 <- .f4_vid(data.frame(user_es_crude = 1, user_se_crude = 0.1, user_es_original_measure_crude = "r",
                            n_sample = 50), "r")
  expect_true(endsWith(iv1, "(entered as 'r') implies SE = 0 (infinite precision), set to missing"))
})

test_that("mD-04 / mD-06 (Q2 = B): an [INVALID] arithmetic check, and V4, take the rounding of an integer for a value stored as one", {
  set.seed(20261107)
  # (1) scanner: no top-level step of .validate_input_data() that writes an [INVALID]
  # message prices the rounding of a value with .count_decimals() itself, which reads an
  # integer as one decimal (0.05). .print_pad() or .triplet_precision() give the pad. The
  # proportion check against its counts is one exception: a proportion stored as an
  # integer is 0 or 1, an exact value, never a rounded one. The phi of V48 is the other (audit
  # 2026-11-07b, kB-04, re-pinned): a phi stored as an integer is -1, 0 or 1, and the
  # chi-square of the same block keeps .print_pad().
  b <- as.list(body(metaConvert:::.validate_input_data))[-1]
  txt <- vapply(b, function(s) paste(deparse(s, width.cutoff = 500L), collapse = "\n"), "")
  v48 <- grepl("exceeds the largest value a 2x2 table with these margins", txt, fixed = TRUE)
  expect_equal(sum(v48), 1L)
  expect_true(grepl("pad <- .print_pad(v)", txt[v48], fixed = TRUE))
  expect_equal(lengths(regmatches(txt[v48], gregexpr(".count_decimals", txt[v48], fixed = TRUE))), 1L)
  # any use of .count_decimals, called or passed to vapply()
  hit <- grepl("[INVALID]", txt, fixed = TRUE) & grepl(".count_decimals", txt, fixed = TRUE) &
    !grepl("Proportion inconsistent with counts", txt, fixed = TRUE) & !v48
  expect_equal(sum(hit), 0L)
  # (2) correct data printed in integers raise no [INVALID] of those checks
  # V48: 2x2 tables, many with an empty cell, the chi-square printed as an integer
  tab <- do.call(rbind, lapply(1:400, function(j) {
    n1 <- sample(10:50, 1); n2 <- sample(10:50, 1)
    a <- sample(0:n1, 1); cc <- if (j %% 2) 0 else sample(0:n2, 1)
    if (j %% 4 == 0) { a <- 0; cc <- sample(1:n2, 1) }
    b1 <- n1 - a; d1 <- n2 - cc; N <- n1 + n2; m1 <- a + cc
    if (m1 == 0 || m1 == N) return(NULL)
    chi <- N * (a * d1 - b1 * cc)^2 / (n1 * n2 * m1 * (N - m1))
    data.frame(n_exp = n1, n_nexp = n2, n_sample = N, n_cases = m1, chisq = round(chi),
               reverse_chisq = (a * d1 - b1 * cc) < 0)
  }))
  tab <- rbind(tab, data.frame(n_exp = 20, n_nexp = 20, n_sample = 40, n_cases = 9, chisq = 12,
                               reverse_chisq = FALSE))   # 9 / 11 against 0 / 20: chi-square 11.613
  expect_false(any(grepl("[INVALID] 'chisq'", .f4_vid(tab, "or"), fixed = TRUE)))
  # V28 / V29 / V67 / V2 / V3: samples on a bounded score, every statistic printed as an integer
  smp <- do.call(rbind, lapply(1:400, function(j) {
    n <- sample(2:30, 1)
    y <- if (j %% 3) sample(0:60, n, replace = TRUE) else c(rep(0, n %/% 2), rep(60, n - n %/% 2))
    m <- mean(y); s <- stats::sd(y)
    if (!is.finite(s) || s == 0) return(NULL)
    h <- stats::qt(0.975, n - 1) * s / sqrt(n)
    data.frame(n_exp = n, mean_exp = round(m), mean_sd_exp = round(s), min_exp = round(min(y)),
               max_exp = round(max(y)), score_min_possible = 0, score_max_possible = 60,
               mean_ci_lo_exp = round(m - h), mean_ci_up_exp = round(m + h))
  }))
  smp <- smp[smp$mean_sd_exp > 0, ]
  iv <- .f4_vid(smp, "md")
  expect_false(any(grepl("[INVALID]", iv, fixed = TRUE)))
  # V4 on every branch: symmetric intervals printed as integers carry no asymmetry note
  md <- do.call(rbind, lapply(1:300, function(j) {
    est <- stats::runif(1, -15, 15); h <- stats::runif(1, 1, 10)
    data.frame(md = round(est), md_ci_lo = round(est - h), md_ci_up = round(est + h), n_exp = 50, n_nexp = 50)
  }))
  expect_false(any(grepl("Asymmetric CI", .f4_vid(md, "md"), fixed = TRUE)))
  orr <- do.call(rbind, lapply(1:300, function(j) {
    lo <- log(stats::runif(1, 2, 10)); se <- stats::runif(1, 0.2, 0.6)
    data.frame(or = round(exp(lo)), or_ci_lo = round(exp(lo - 1.96 * se)), or_ci_up = round(exp(lo + 1.96 * se)))
  }))
  orr <- orr[orr$or_ci_lo > 0, ]
  expect_false(any(grepl("Asymmetric CI", .f4_vid(orr, "or"), fixed = TRUE)))
  # (3) the errors each check targets are still caught
  # a chi-square beyond its table by more than the rounding of an integer
  expect_match(.f4_vid(data.frame(n_exp = 20, n_sample = 40, n_cases = 9, chisq = 13), "or"),
               "[INVALID] 'chisq' = 13 exceeds", fixed = TRUE)
  # an interval asymmetric beyond the integer rounding, and one member with a decimal keeps
  # the two-decimal floor
  expect_match(.f4_vid(data.frame(md = 5, md_ci_lo = 2, md_ci_up = 12), "md"), "Asymmetric CI for 'md'", fixed = TRUE)
  expect_match(.f4_vid(data.frame(md = 5, md_ci_lo = 2, md_ci_up = 9.5), "md"), "Asymmetric CI for 'md'", fixed = TRUE)
  # and the finding's case: 5 [2, 9] (5.4 [2.3, 8.5] printed in integers) carries no note
  expect_false(grepl("Asymmetric", .f4_vid(data.frame(md = 5, md_ci_lo = 2, md_ci_up = 9), "md"), fixed = TRUE))
  # through convert_df(): the table 9/11 against 0/20 keeps its odds ratio,
  # (9.5 x 20.5) / (11.5 x 0.5) = 33.87 on the corrected cells
  d <- data.frame(study_id = "s", n_exp = 20, n_nexp = 20, n_sample = 40, n_cases = 9, chisq = 12)
  expect_equal(.f4_sum(d, "or")$es_crude, (9.5 * 20.5) / (11.5 * 0.5), tolerance = 1e-3)
})

test_that("mD-05: the range/SD ratio and the SD ratio between arms are printed at a precision that keeps them outside the bound they crossed", {
  # xi(30) = 2 qnorm(29.625 / 30.25) = 4.0806, the floor 0.5 xi = 2.0403
  xi <- 2 * stats::qnorm(29.625 / 30.25)
  # min and max printed to two decimals (re-pinned on 2026-11-13: the band reads the rounding of
  # min, max and SD since the maintainer's answer to question 3 of F3, and integers 0 / 10 allow a
  # ratio up to 11 / 4.945 = 2.22, inside the band; at 0.01 / 10.01 the rounding allows at most
  # 10.01 / 4.945 = 2.024, still below 2.0403)
  iv <- .f4_vid(data.frame(n_exp = 30, mean_exp = 5, mean_sd_exp = 4.95, min_exp = 0.01, max_exp = 10.01), "md")
  expect_match(iv, sprintf("(max - min)/SD = 2.02 (expected ~4.1 for n = 30, accepted band %.2f to %.2f)",
                           0.5 * xi, 2.5 * xi), fixed = TRUE)
  expect_false(grepl("accepted band 2.0 to", iv, fixed = TRUE))
  # (3.51 against 0.5 since the threshold is 7, after 2.0.3)
  iv2 <- .f4_vid(data.frame(mean_sd_exp = 0.5, mean_sd_nexp = 3.51), "md")
  expect_match(iv2, "(ratio: 7.02, threshold: 7.00)", fixed = TRUE)
})

test_that("mD-07: under correct_inputs = FALSE a row whose ICC label disagrees with n_measurements keeps its estimate, and its missing standard error is named", {
  d <- data.frame(study_id = c("a", "b"), icc = c(0.9, 0.8), n_sample = c(NA, 50), n_measurements = 2,
                  icc_type = c("ICC(2,3)", "ICC(2,1)"))
  res <- .f4_conv(d, "icc", correct_inputs = FALSE)
  iv <- attr(res, "input_validation")[1]
  expect_match(iv, "kept as entered", fixed = TRUE)
  expect_match(iv, "the closed-form ICC variance cannot be computed for this row because 'n_sample' is missing",
               fixed = TRUE)
  # and under TRUE the row gives no estimate, with no such note
  iv1 <- attr(.f4_conv(d, "icc"), "input_validation")[1]
  expect_false(grepl("cannot be computed", iv1, fixed = TRUE))
})

test_that("mD-08: a label / n_measurements clash takes the ICC out, not the k of the SEM reported on the same row", {
  d <- data.frame(study_id = c("a", "b"), icc = c(0.9, 0.8), n_sample = 50, n_measurements = c(3, 3),
                  icc_type = c("ICC(2,4)", "ICC(2,1)"), sem = c(3, 4), sem_basis = "test_retest")
  s <- .f4_sum(d, "sem", sem_df = "nk")
  # df = (50 - 1)(3 - 1) = 98, SE of the log SEM 1 / sqrt(2 x 98)
  expect_equal(s$se_crude, rep(1 / sqrt(2 * 98), 2), tolerance = 1e-8)
  iv <- attr(.f4_conv(d, "sem", sem_df = "nk"), "input_validation")[1]
  expect_match(iv, paste0("gives no estimate ('icc' set to missing), while the SEM or SDC reported on the row keeps ",
                          "'n_measurements' = 3"), fixed = TRUE)
  # under measure = "icc" the row still gives no estimate, and the guidance names the clash
  s2 <- .f4_q(summary(.f4_conv(d[, 1:5], "icc"), flags = TRUE, guidance = TRUE))
  expect_true(is.na(s2$es_crude[1]))
  expect_match(s2$es_guidance_crude[1], "give two different numbers of measurements", fixed = TRUE)
  # the SD x sqrt(1 - ICC) route of the row gives no SEM either: k is unknown for its step-down
  d3 <- data.frame(study_id = c("a", "b"), icc = c(0.9, 0.8), n_sample = 50, n_measurements = 3,
                   icc_type = c("ICC(2,4)", "ICC(2,1)"), scale_sd = 10)
  expect_true(is.na(.f4_sum(d3, "sem")$es_crude[1]))
})

test_that("mD-11: the ICC label clash prints n_measurements as entered, and under FALSE does not call a k below 2 converted", {
  d <- data.frame(study_id = c("a", "b"), icc = c(0.9, 0.8), n_sample = 50, n_measurements = c(-3, 2),
                  icc_type = c("ICC(2,3)", "ICC(2,1)"))
  iv <- attr(.f4_conv(d, "icc"), "input_validation")[1]
  expect_match(iv, "[INVALID] 'n_measurements' = -3 disagrees with the 'icc_type' value 'ICC(2,3)'", fixed = TRUE)
  expect_false(grepl("'n_measurements' = NA", iv, fixed = TRUE))
  for (k in c(0, 1)) {
    d$n_measurements <- c(k, 2)
    res <- .f4_conv(d, "icc", correct_inputs = FALSE)
    iv0 <- attr(res, "input_validation")[1]
    expect_false(grepl("converted to a single measurement with", iv0, fixed = TRUE))
    expect_match(iv0, sprintf("kept as entered, but with 'n_measurements' = %g the average-measures ICC cannot be converted", k),
                 fixed = TRUE)
    expect_true(is.na(.f4_q(summary(res))$es_crude[1]))
  }
})

test_that("mD-13: the ICC label clash message reads the label through .group_label(), so a '; ' in it cannot split the flags", {
  d <- data.frame(study_id = c("a", "b"), icc = c(0.9, 0.8), n_sample = 50, n_measurements = 2,
                  icc_type = c("ICC(2,3); absolute agreement", "ICC(2,1)"))
  f <- .f4_sum(d, "icc")$flags_crude[1]
  expect_length(strsplit(f, "; ", fixed = TRUE)[[1]], 1)
  expect_match(f, "the 'icc_type' value 'ICC(2,3), absolute agreement'", fixed = TRUE)
})

test_that("mD-09: V46 names the cause an interval is not read for, not the analysis scale", {
  d <- data.frame(study_id = "s", cronbach_alpha = 0.85, cronbach_alpha_ci_lo = 0.85, cronbach_alpha_ci_up = 0.85,
                  n_items = 5, n_sample = 80)
  for (sc in c("raw", "bonett")) {
    iv <- attr(.f4_conv(d, "alpha", alpha_to_es = sc, correct_inputs = FALSE), "input_validation")
    expect_false(grepl("analysis scale cannot read", iv, fixed = TRUE))
    expect_match(iv, "reported with a confidence interval that has zero width, which gives no standard error", fixed = TRUE)
  }
  # an interval that does not contain its estimate (kept under FALSE), and a bound above 1
  d$cronbach_alpha_ci_lo <- 0.70; d$cronbach_alpha_ci_up <- 0.80
  iv <- attr(.f4_conv(d, "alpha", alpha_to_es = "raw", correct_inputs = FALSE), "input_validation")
  expect_match(iv, "a confidence interval that does not contain the estimate", fixed = TRUE)
  d$cronbach_alpha_ci_lo <- 0.80; d$cronbach_alpha_ci_up <- 1.05
  iv <- attr(.f4_conv(d, "alpha", correct_inputs = FALSE), "input_validation")
  expect_match(iv, "a confidence interval that has a bound outside the range of the coefficient", fixed = TRUE)
  # a bound of 1 on the Bonett scale keeps its own reading
  d$cronbach_alpha_ci_lo <- 0.80; d$cronbach_alpha_ci_up <- 1
  iv <- attr(.f4_conv(d, "alpha"), "input_validation")
  expect_match(iv, "the bonett analysis scale cannot read (a bound of 1 has no transform there)", fixed = TRUE)
})

test_that("mD-10 (Q3 = B): under scale_metric = 'item_mean' without the range of one item, the floor check reads the possible range of the score when the mean lies inside it", {
  d <- data.frame(cronbach_alpha = 0.85, n_sample = 200, n_items = 10, scale_mean = 1.4, scale_metric = "item_mean",
                  score_min_possible = 1, score_max_possible = 5)
  # position (1.4 - 1) / (5 - 1) = 0.10, below 0.20
  expect_match(.f4_vid(d, "alpha"),
               "[UNUSUAL] Floor effect in the response distribution ('scale_mean' implies a standardised distance to the nearer endpoint of 0.10, below 0.20)",
               fixed = TRUE)
  # the same as with item_min / item_max
  d2 <- d[, setdiff(names(d), c("score_min_possible", "score_max_possible"))]
  d2$item_min <- 1; d2$item_max <- 5
  expect_identical(.f4_vid(d, "alpha"), .f4_vid(d2, "alpha"))
  # a mean outside the range (the range of the sum of the items): silent, no [INVALID]
  d$score_min_possible <- 10; d$score_max_possible <- 50
  expect_false(grepl("Floor effect|Scale mean outside", .f4_vid(d, "alpha")))
})

test_that("mD-12: under correct_inputs = FALSE an average-measures ICC above 1 with its n_measurements is not told it needs n_measurements", {
  d <- data.frame(study_id = c("a", "b"), icc = c(1.2, 0.8), n_sample = 50, n_measurements = 3,
                  icc_type = c("agreement_average", "agreement"))
  iv <- attr(.f4_conv(d, "icc", correct_inputs = FALSE), "input_validation")[1]
  expect_match(iv, "[INVALID] Out-of-range ICC: 'icc' = 1.2 (valid: <= 1)", fixed = TRUE)
  expect_false(grepl("needs 'n_measurements'", iv, fixed = TRUE))
  # without n_measurements the message stays
  d$n_measurements <- NA
  expect_match(attr(.f4_conv(d, "icc", correct_inputs = FALSE), "input_validation")[1],
               "needs 'n_measurements' to be stepped down", fixed = TRUE)
})

test_that("mB-04 (Tier 1): an arm larger than the total takes the margins the total would be rebuilt from", {
  d <- data.frame(study_id = "a", or = 2, logor_se = 0.3, n_exp = 40, n_cases = 5, n_controls = 20)
  res <- .f4_conv(d, "g")
  # re-pinned on 2026-11-17 (broad audit of 59f8bb0, hC-03): the total was derived from the margins
  # (5 + 20), so the message compares the columns entered and names it without quotes
  expect_match(attr(res, "input_validation"),
               "[INVALID] Inconsistent input: 'n_exp' = 40 exceeds 'n_cases' + 'n_controls' = 25, the total of the table (n_sample was not entered), so 'n_exp', 'n_cases' and 'n_controls' are set to missing, as is n_sample (derived from n_cases + n_controls)",
               fixed = TRUE)
  # before: g = d x J(23) = 0.36953 from the total 5 + 20 refused here; the same row without
  # margins gives none
  expect_true(is.na(.f4_q(summary(res))$es_crude))
  expect_true(is.na(.f4_q(summary(.f4_conv(d[, c("study_id", "or", "logor_se", "n_exp")], "g")))$es_crude))
})

test_that("mB-01 (Q6 = C, Tier 1): a user d, g, r or z given an SE from the group sizes or n_sample says so, also where a zero SE or a zero-width interval was set to missing", {
  info_d <- "SE computed from the group sizes, assuming two independent groups"
  info_r <- "SE computed from n_sample, as for a Pearson correlation"
  base <- data.frame(study_id = "a", user_es_original_measure_crude = "d", user_es_crude = 0.5, n_exp = 40, n_nexp = 60)
  # sqrt(1/40 + 1/60 + 0.5^2 / (2 x 100)) = 0.2071634
  se_d <- sqrt(1 / 40 + 1 / 60 + 0.25 / 200)
  for (v in list(list(), list(user_se_crude = 0), list(user_ci_lo_crude = 0.5, user_ci_up_crude = 0.5))) {
    d <- base
    for (nm in names(v)) d[[nm]] <- v[[nm]]
    for (ci in c(TRUE, FALSE)) {
      s <- .f4_sum(d, "d", correct_inputs = ci)
      expect_equal(s$se_crude, se_d, tolerance = 1e-6)
      expect_match(s$flags_crude, paste0("[INFO] 'user_es_crude' entered as 'd' has neither a usable standard error ",
                                         "nor a usable confidence interval: ", info_d), fixed = TRUE)
    }
  }
  # the zero SE keeps its own message beside the note
  d <- base; d$user_se_crude <- 0
  expect_match(.f4_iv(d, "d"), "[INVALID] Zero SE: 'user_se_crude' = 0", fixed = TRUE)
  # a user r of 0.3 at n = 100: (1 - 0.09) / sqrt(99) = 0.0914584
  r <- data.frame(study_id = "a", user_es_original_measure_crude = "r", user_es_crude = 0.3, n_sample = 100)
  s <- .f4_sum(r, "r")
  expect_equal(s$se_crude, 0.91 / sqrt(99), tolerance = 1e-6)
  expect_match(s$flags_crude, info_r, fixed = TRUE)
  # every between-group measure the native column reaches, one of each family
  # d under or: the log OR of a d is d x pi / sqrt(3), its SE too
  s <- .f4_sum(base, "or")
  expect_equal(s$se_crude, se_d * pi / sqrt(3), tolerance = 1e-6)
  expect_match(s$flags_crude, info_d, fixed = TRUE)
  # r under d: the SE the native column 'pearson_r' gives the d of r = 0.3 at n = 100
  s <- .f4_sum(r, "d")
  expect_equal(s$se_crude, .f4_q(es_from_pearson_r(pearson_r = 0.3, n_sample = 100))$d_se, tolerance = 1e-6)
  expect_match(s$flags_crude, info_r, fixed = TRUE)
  # a blank label under d or r is read as the measure requested, and says so
  for (cs in list(list(d = base, m = "d", se = se_d, info = info_d),
                  list(d = r, m = "r", se = 0.91 / sqrt(99), info = info_r))) {
    db <- cs$d; db$user_es_original_measure_crude <- NA
    s <- .f4_sum(db, cs$m)
    expect_equal(s$se_crude, cs$se, tolerance = 1e-6)
    expect_match(s$flags_crude, sprintf("'user_es_crude' with no type entered, read as '%s', has neither", cs$m),
                 fixed = TRUE)
    expect_match(s$flags_crude, cs$info, fixed = TRUE)
  }
  # not where the row has its own SE or interval, no sizes, a blank label under or, or a
  # within-group measure (no estimate there)
  d <- base; d$user_se_crude <- 0.2
  expect_false(grepl(info_d, .f4_iv(d, "d"), fixed = TRUE))
  d <- base; d$user_ci_lo_crude <- 0.1; d$user_ci_up_crude <- 0.9
  expect_false(grepl(info_d, .f4_iv(d, "d"), fixed = TRUE))
  expect_false(grepl(info_d, .f4_iv(base[, c("study_id", "user_es_original_measure_crude", "user_es_crude")], "d"),
                     fixed = TRUE))
  d <- base; d$user_es_original_measure_crude <- NA
  expect_false(grepl("SE computed", .f4_iv(d, "or"), fixed = TRUE))
  for (m in c("dw", "gw")) expect_false(grepl("SE computed", .f4_iv(base, m), fixed = TRUE), info = m)
  # the adjusted scope: a d or a g only with 'cov_outcome_r', as the column 'cohen_d_adj'; an r
  # or a z as in the crude scope
  a <- data.frame(study_id = c("with R", "without R"), user_es_original_measure_adj = "d", user_es_adj = 0.5,
                  n_exp = 40, n_nexp = 60, cov_outcome_r = c(0.5, NA), n_cov_ancova = 1)
  iva <- .f4_iv(a, "d")
  expect_match(iva[1], paste0("[INFO] 'user_es_adj' entered as 'd' has neither a usable standard error nor a usable ",
                              "confidence interval: SE computed from the group sizes and 'cov_outcome_r'"), fixed = TRUE)
  expect_false(grepl("SE computed", iva[2], fixed = TRUE))
  ra <- data.frame(study_id = "a", user_es_original_measure_adj = "r", user_es_adj = 0.3, n_sample = 100)
  expect_match(.f4_iv(ra, "r"), "[INFO] 'user_es_adj' entered as 'r' has neither", fixed = TRUE)
})

test_that("mC-04 (Q1, V49): a two-way mixed model with average measures is said to be read as a consistency ICC, a two-way random one as an agreement ICC", {
  d <- data.frame(study_id = "a", icc = 0.9, n_sample = 100, n_measurements = 3,
                  icc_type = "Two-Way Mixed, Average Measures")
  iv <- .f4_iv(d, "icc")
  expect_match(iv, paste0("[UNUSUAL] Incomplete 'icc_type' value 'Two-Way Mixed, Average Measures' - it is read as a ",
                          "consistency ICC (the definition usually computed under a two-way mixed model) of average measures."),
               fixed = TRUE)
  expect_match(iv, "so that an agreement ICC is not read as a consistency one", fixed = TRUE)
  d$icc_type <- "Two-Way Random, Average Measures"
  expect_match(.f4_iv(d, "icc"),
               "it is read as an absolute-agreement ICC (the default definition) of average measures.", fixed = TRUE)
})
