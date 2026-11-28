## Audit of the diff 079b3b0..0e78fae (2026-11-07b), Tier-1 input checks (corrector F3): kB-03,
## kB-04, kB-05 (QG), kB-10 (QC), kM-10, kM-11 (QI). Every block fails on 0e78fae
## (audit/2026-11-07b-diff-audit/fix/F3/proof_pre.txt). Expected values are computed here by hand:
## the bounds of phi from the margins, the Hasselblad-Hedges d with the exact J, positions on the
## item scale, SEMs from an SDC, an SD of the differences or limits of agreement.

skip_on_cran()

.f3q <- function(expr) suppressMessages(suppressWarnings(expr))
.f3iv <- function(d, measure, ...) {
  attr(.f3q(convert_df(d, measure = measure, verbose = FALSE, ...)), "input_validation")
}
.f3sm <- function(d, measure, ...) {
  .f3q(summary(.f3q(convert_df(d, measure = measure, verbose = FALSE, ...))))
}
.f3vid <- function(d, measure, ...) {
  .f3q(metaConvert:::.validate_input_data(d, measure = measure, verbose = FALSE, ...))$issues
}
.f3has <- function(x, p) grepl(p, x, fixed = TRUE)

test_that("kB-03: the lower bound of a user ICC is V41's floor, never below -1", {
  # k = 2, agreement (the default), n = 30: -1 / (k - 1 - k / n) = -1 / (1 - 2 / 30) = -1.0714,
  # below -1, so the bound is -1
  expect_lt(-1 / (1 - 2 / 30), -1)
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "icc", user_es_crude = -1.05,
                  user_se_crude = 0.05, n_sample = 30, n_measurements = 2)
  iv <- .f3iv(d, "icc", icc_to_es = "raw")
  expect_match(iv, "[INVALID] Out-of-range ICC: 'user_es_crude' = -1.05 entered as 'icc' (valid: [-1, 1]), set to missing",
               fixed = TRUE)
  expect_true(is.na(.f3sm(d, "icc", icc_to_es = "raw")$es_crude))
  d2 <- d; d2$user_es_crude <- -1.2
  expect_match(.f3iv(d2, "icc", icc_to_es = "raw"), "(valid: [-1, 1])", fixed = TRUE)
  expect_false(.f3has(.f3iv(d2, "icc", icc_to_es = "raw"), "-1.071"))
  # a floor above -1 is unchanged: consistency, k = 3: -1 / (k - 1) = -0.5
  d3 <- data.frame(user_es_original_measure_crude = "icc", user_es_crude = -0.6, user_se_crude = 0.05,
                   n_sample = 30, n_measurements = 3, icc_type = "consistency")
  expect_match(.f3vid(d3, "icc", icc_to_es = "raw"), "(valid: [-0.5, 1])", fixed = TRUE)
  # agreement, k = 3, n = 30: -1 / (2 - 0.1) = -0.5263
  d4 <- d3; d4$icc_type <- "agreement"
  expect_match(.f3vid(d4, "icc", icc_to_es = "raw"), sprintf("(valid: [%s, 1])", format(signif(-1 / 1.9, 4))),
               fixed = TRUE)
})

test_that("kB-04: a phi of 1 or -1 that its margins cannot attain is named and set to missing", {
  # 30 / 50 out of 100: largest positive phi sqrt(p_min (1 - p_max) / ((1 - p_min) p_max))
  pmx <- sqrt(0.3 * 0.5 / (0.7 * 0.5))
  d <- data.frame(study_id = "a", phi = 1, n_exp = 30, n_cases = 50, n_sample = 100)
  iv <- .f3iv(d, "d")
  expect_match(iv, sprintf(paste0("[INVALID] 'phi' = 1 exceeds the largest value a 2x2 table with these margins ",
                                  "admits (max phi = %.3f at n_exp = 30, n_cases = 50, n_sample = 100), set to missing"),
                           pmx), fixed = TRUE)
  # 30 / 40: most negative phi -min(sqrt(p1 p2 / ((1 - p1)(1 - p2))), sqrt((1 - p1)(1 - p2) / (p1 p2)))
  pmn <- min(sqrt(0.3 * 0.4 / (0.7 * 0.6)), sqrt(0.7 * 0.6 / (0.3 * 0.4)))
  iv2 <- .f3iv(data.frame(study_id = "a", phi = -1, n_exp = 30, n_cases = 40, n_sample = 100), "d")
  expect_match(iv2, sprintf("[INVALID] 'phi' = -1 is below the most negative value a 2x2 table with these margins admits (min phi = %.3f",
                            -pmn), fixed = TRUE)
  # attainable: equal margins admit a phi of 1 (the diagonal table), and a phi printed with
  # decimals keeps the pad of its decimals
  expect_false(.f3has(.f3iv(data.frame(study_id = "a", phi = 1, n_exp = 50, n_cases = 50, n_sample = 100), "d"),
                      "'phi'"))
  expect_false(.f3has(.f3iv(data.frame(study_id = "a", phi = 0.7, n_exp = 30, n_cases = 50, n_sample = 100), "d"),
                      "'phi'"))
  expect_match(.f3iv(data.frame(study_id = "a", phi = 0.75, n_exp = 30, n_cases = 50, n_sample = 100), "d"),
               "'phi' = 0.75 exceeds", fixed = TRUE)
  # a chi-square printed as an integer keeps the integer pad: 9 / 11 against 0 / 20 gives 11.613
  expect_false(.f3has(.f3iv(data.frame(study_id = "s", n_exp = 20, n_nexp = 20, n_sample = 40, n_cases = 9,
                                       chisq = 12), "or"), "'chisq'"))
})

test_that("kB-05 (QG): under scale_metric = 'item_mean', a mean inside the range and inside the range divided by n_items is not banded", {
  d <- data.frame(study_id = "a", cronbach_alpha = 0.85, n_sample = 200, n_items = 9, scale_mean = 1,
                  scale_metric = "item_mean", score_min_possible = 0, score_max_possible = 27)
  # 1 lies in [0, 27] and in [0, 27 / 9] = [0, 3]: the range may be that of the sum or of one item
  expect_false(any(.f3has(.f3iv(d, "alpha"), "effect in the response distribution")))
  expect_false(any(.f3has(.f3vid(d, "alpha"), "effect in the response distribution")))
  # the item reading stays where the mean falls outside the divided range: the PHQ-9 item range
  # 0-3 entered, item mean 0.5 (outside [0, 3 / 9]): position 0.5 / 3 = 0.167, below 0.20
  d2 <- d; d2$score_max_possible <- 3; d2$scale_mean <- 0.5
  expect_match(.f3iv(d2, "alpha"),
               sprintf("[UNUSUAL] Floor effect in the response distribution ('scale_mean' implies a standardised distance to the nearer endpoint of %.2f, below 0.20)",
                       0.5 / 3), fixed = TRUE)
  # and the sheet says so
  sh <- data_extraction_sheet(measure = "alpha")
  expect_match(as.character(sh$score_min_possible[1]), "divided by n_items", fixed = TRUE)
})

test_that("kB-10 (QC): when an arm exceeds n_sample but the margins add up to the two arms, the margins are kept and n_sample is named", {
  d <- data.frame(study_id = "a", or = 2, logor_se = 0.3, n_exp = 60, n_nexp = 40, n_sample = 55,
                  n_cases = 50, n_controls = 50)
  # Hasselblad-Hedges d = log(OR) sqrt(3) / pi on N = 100 = 60 + 40 = 50 + 50, J exact on 98 df
  J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
  s <- .f3sm(d, "g")
  expect_equal(s$es_crude, log(2) * sqrt(3) / pi * J(98), tolerance = 1e-8)
  expect_equal(s$se_crude, 0.3 * sqrt(3) / pi * J(98), tolerance = 1e-8)
  iv <- .f3iv(d, "g")
  # re-pinned on 2026-11-13: only n_sample is set to missing, the arm is kept with the margins
  # (the maintainer's answer to question 1 of F3); re-pinned on 2026-11-16: the 'n_sample' entered
  # is set aside and the total of the arms is used in its place (QJ24 of the audit of the diff
  # 0e78fae..0222fd2, jB-01)
  expect_match(iv, paste0("[INVALID] Inconsistent input: 'n_sample' = 55, but 'n_cases' + 'n_controls' = 100 = ",
                          "'n_exp' + 'n_nexp'. The margins and the two arms agree, so the 'n_sample' entered is set ",
                          "aside and the total of the arms is used"), fixed = TRUE)
  # the margins still go with the refused total when they do not add up to the arms (mB-04)
  d2 <- d; d2$n_cases <- 30; d2$n_controls <- 25
  expect_match(.f3iv(d2, "g"), "as are 'n_cases' and 'n_controls', from which a total would be rebuilt", fixed = TRUE)
  expect_true(is.na(.f3sm(d2, "g")$es_crude))
})

test_that("kM-10: V56 reads the rounding of each reported value in SEM units, with the pad of an integer", {
  # SD 2.3 printed 2, ICC 0.2: SEM 2.3 sqrt(0.8) = 2.057, SDC95 5.702 printed 6, giving an SEM of
  # 6 / (1.96 sqrt 2) = 2.165, within the rounding of 6 (+/- 0.5 / 2.772) and of 2 (+/- 0.5)
  sem_t <- 2.3 * sqrt(0.8)
  expect_lt(abs(6 / (1.96 * sqrt(2)) - 2) , 0.5 / (1.96 * sqrt(2)) + 0.5)
  d <- data.frame(study_id = "a", scale_sd = 2, sdc = 6, sdc_level = 95, n_sample = 60, sem_basis = "test_retest")
  expect_false(any(.f3has(.f3iv(d, "sem"), "SEM above the score SD")))
  # limits of agreement +/- 1.96 sqrt(2) SEM = +/- 5.70 printed -6 and 6: SEM 12 / 3.92 / sqrt 2 = 2.165
  expect_equal(round(1.96 * sqrt(2) * sem_t, 2), 5.70)
  d2 <- data.frame(study_id = "a", scale_sd = 2, loa_lo = -6, loa_up = 6, n_sample = 60, sem_basis = "test_retest")
  expect_false(any(.f3has(.f3iv(d2, "sem"), "SEM above the score SD")))
  # the SD of the differences, sqrt(2) SEM = 2.909 printed 3
  d3 <- data.frame(study_id = "a", scale_sd = 2, sd_diff = 3, n_sample = 60, sem_basis = "test_retest")
  expect_false(any(.f3has(.f3iv(d3, "sem"), "SEM above the score SD")))
  # still caught: an SDC entered as an SEM, in integers and with one decimal
  for (dd in list(data.frame(study_id = "a", scale_sd = 2, sem = 6, n_sample = 60),
                  data.frame(study_id = "a", scale_sd = 2.3, sem = 5.7, n_sample = 60)))
    expect_match(.f3iv(dd, "sem"), "[UNUSUAL] SEM above the score SD: 'sem' gives", fixed = TRUE)
  # an SDC whose rounding (+/- 0.05 in SDC units, 0.018 in SEM units) cannot reach the SD:
  # 6.1 / 2.772 = 2.2006 against an SD of 2.15 (+/- 0.005)
  expect_gt(6.05 / (1.96 * sqrt(2)), 2.155)
  d4 <- data.frame(study_id = "a", scale_sd = 2.15, sdc = 6.1, sdc_level = 95, n_sample = 60)
  expect_match(.f3iv(d4, "sem"), "[UNUSUAL] SEM above the score SD: 'sdc' gives an SEM of 2.201", fixed = TRUE)
})

test_that("kM-11 (QI = A): a baseline SD repeated on both arms is [INFO] when the SDs have fewer than 3 significant digits and the means move", {
  d <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_pre_exp = 20, mean_pre_sd_exp = 5, mean_exp = 15,
                  mean_sd_exp = 5, mean_pre_nexp = 21, mean_pre_sd_nexp = 6, mean_nexp = 19, mean_sd_nexp = 6)
  iv <- .f3iv(d, "md")
  expect_match(iv, paste0("[INFO] Baseline SD repeated in the endpoint slot ('mean_sd_exp' = 'mean_pre_sd_exp' = 5 ",
                          "and 'mean_sd_nexp' = 'mean_pre_sd_nexp' = 6). SDs printed with fewer than 3 significant ",
                          "digits can repeat by chance between two correlated timepoints, but verify the endpoint ",
                          "(post-treatment) SDs were not overwritten with the baseline SDs"), fixed = TRUE)
  expect_false(.f3has(iv, "[UNUSUAL] Baseline SD copied"))
  # [UNUSUAL] otherwise: an SD of 3 significant digits on one arm (row 2 re-pinned on 2026-11-13 from
  # 20 -> 20 to 20.5 -> 20.5: the maintainer's answer to question 2 of F3 read a repeated mean by its
  # significant digits; re-pinned on 2026-11-16, QJ12 of the audit of the diff 0e78fae..0222fd2,
  # jB-06: a repeated mean counts only when the SD of its arm is 100 printing units of it or more,
  # and 20.5 beside an SD of 5 is 50 units of 0.1, so row 2 is a note)
  v <- .f3vid(data.frame(mean_pre_sd_exp = c(12.5, 5, 6.25), mean_sd_exp = c(12.5, 5, 6.25),
                         mean_pre_sd_nexp = c(6, 6, 5.8), mean_sd_nexp = c(6, 6, 5.8),
                         mean_pre_exp = c(20, 20.5, 24.5), mean_exp = c(15, 20.5, 24.5),
                         mean_pre_nexp = c(21, 21, 25.3), mean_nexp = c(19, 19, 25.3)), "md")
  for (i in c(1, 3)) expect_true(startsWith(v[i], "[UNUSUAL] Baseline SD copied into endpoint slot"), info = as.character(i))
  expect_true(startsWith(v[2], "[INFO] Baseline SD repeated in the endpoint slot"))
  expect_match(v[3], "both group means are identical across timepoints", fixed = TRUE)
  # a lone arm keeps the wording of Q9, with the 4 significant digits a tie on one arm needs since the
  # maintainer's QH3 = A (broad audit of 59f8bb0, hC-06, 2026-11-22, re-pinned)
  v1 <- .f3vid(data.frame(mean_pre_sd_exp = 0.85, mean_sd_exp = 0.85, mean_pre_sd_nexp = 1, mean_sd_nexp = 1.1), "md")
  expect_match(v1, "). An SD printed with fewer than 4 significant digits can repeat", fixed = TRUE)
})
