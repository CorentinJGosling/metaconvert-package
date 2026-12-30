## The smallest standard error a d or g of two independent groups allows (metaDETECT bench,
## 2026-11-03): J(N - 2) sqrt(1/n_exp + 1/n_nexp), the J^2 convention of Borenstein being
## the smallest of the usual ones, or 2 J(N - 2) / sqrt(N) with the total alone. Read on a
## d or g the user entered (crude scope): [UNUSUAL] below se_two_group_floor_margin (0.7)
## times the floor, [INFO] below se_two_group_floor_info (0.8) times it. The rows are the
## bench's (Brignell 2022, Linden 2023, Darling 2021), the SE read off the interval, with wider intervals
## of our own where a note is expected (the limit was 0.6 until 2026-12-30).

.tg_summary <- function(d, measure = "g", ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE), flags = TRUE, ...)))
}
.tg_flags <- function(s) if ("flags_crude" %in% names(s)) s$flags_crude else s$flags
.tg_unusual <- "[UNUSUAL] SE below the minimum for two independent groups"
.tg_info <- "[INFO] SE close to the minimum for two independent groups"
.tg_J <- function(N) exp(lgamma((N - 2) / 2) - log(sqrt((N - 2) / 2)) - lgamma((N - 3) / 2))
.tg_se <- function(lo, up) (up - lo) / (2 * stats::qnorm(.975))

test_that("an SE far below the two-group floor is unusual, one close to it is a note", {
  d <- data.frame(
    study_id = c("Aman2017a", "Invented 1", "Invented 2"),
    n_exp = c(60, 66, 146), n_nexp = c(61, 18, 128),
    user_es_crude = c(-0.10, -0.93, -0.11),
    user_ci_lo_crude = c(-0.22, -1.3127, -0.2882),
    user_ci_up_crude = c(0.02, -0.5473, 0.0682),
    user_es_original_measure_crude = "g")
  s <- .tg_summary(d)
  fl <- .tg_flags(s)
  se <- .tg_se(d$user_ci_lo_crude, d$user_ci_up_crude)
  floor <- .tg_J(d$n_exp + d$n_nexp) * sqrt(1 / d$n_exp + 1 / d$n_nexp)
  expect_equal(round(se / floor, 2), c(0.34, 0.74, 0.75))
  expect_identical(fl[1], paste0(
    "[UNUSUAL] SE below the minimum for two independent groups: SE = 0.0612, floor = 0.181 ",
    "for n_exp = 60, n_nexp = 61 (ratio 0.34). Only an adjusted analysis (a covariate ",
    "correlated 0.94 or more with the outcome), change scores (a pre-post correlation of ",
    "about 0.94 or more) or a crossover analysis gives an SE this small: check the interval ",
    "and the group sizes (from user_input_crude)"))
  expect_match(fl[2], paste0(
    "[INFO] SE close to the minimum for two independent groups: SE = 0.195, floor = 0.263 ",
    "for n_exp = 66, n_nexp = 18 (ratio 0.74). Possible after adjustment for a covariate ",
    "correlated 0.67 or more with the outcome, on change scores with a pre-post correlation ",
    "of about 0.73 or more, or in a crossover trial, otherwise check the interval and the ",
    "group sizes (from user_input_crude)"), fixed = TRUE)
  expect_false(grepl(.tg_unusual, fl[2], fixed = TRUE))
  expect_match(fl[3], "floor = 0.121 for n_exp = 146, n_nexp = 128 (ratio 0.75)", fixed = TRUE)
  expect_match(fl[3], .tg_info, fixed = TRUE)
  # the estimates and their SEs are the entered ones
  expect_equal(s$es_crude, d$user_es_crude)
  expect_equal(s$se_crude, se, tolerance = 1e-12)
})

test_that("with the total alone the floor is 2 J / sqrt(N), and the arms are preferred", {
  d <- data.frame(study_id = c("total", "arms"), n_sample = c(100, 100),
                  n_exp = c(NA, 90), n_nexp = c(NA, 10),
                  user_es_crude = c(0.20, 0.20), user_ci_lo_crude = c(0.05, -0.20),
                  user_ci_up_crude = c(0.35, 0.60), user_es_original_measure_crude = "g")
  fl <- .tg_flags(.tg_summary(d))
  f1 <- .tg_J(100) * 2 / sqrt(100)
  expect_match(fl[1], sprintf("floor = %s for N = 100 (ratio %.2f)",
                              formatC(f1, digits = 3, format = "fg", flag = "#"),
                              .tg_se(0.05, 0.35) / f1), fixed = TRUE)
  expect_match(fl[1], .tg_unusual, fixed = TRUE)
  # 90 / 10: floor 0.351, SE 0.204, ratio 0.58, read on the arms and not on N
  f2 <- .tg_J(100) * sqrt(1 / 90 + 1 / 10)
  expect_match(fl[2], sprintf("floor = %s for n_exp = 90, n_nexp = 10 (ratio %.2f)",
                              formatC(f2, digits = 3, format = "fg", flag = "#"),
                              .tg_se(-0.20, 0.60) / f2), fixed = TRUE)
})

test_that("a d is read against the same floor, J included", {
  d <- data.frame(study_id = "d", n_exp = 20, n_nexp = 20, user_es_crude = 0.5,
                  user_ci_lo_crude = 0.30, user_ci_up_crude = 0.70,
                  user_es_original_measure_crude = "d")
  fl <- .tg_flags(.tg_summary(d, measure = "d"))
  f <- .tg_J(40) * sqrt(2 / 20)
  expect_match(fl, sprintf("floor = %s for n_exp = 20, n_nexp = 20",
                           formatC(f, digits = 3, format = "fg", flag = "#")), fixed = TRUE)
})

test_that("correct intervals of two independent groups are never read below the floor", {
  # every usual variance convention, printed to 2 decimals: Borenstein's J^2 form, Hedges
  # and Olkin's (metafor), RevMan's g^2 / (2 (N - 3.94)), and a t-based interval
  grid <- expand.grid(n1 = c(4, 10, 30, 120, 800), n2 = c(4, 25, 300), g = c(0, 0.4, 1.5, -3))
  N <- grid$n1 + grid$n2; J <- .tg_J(N); L <- 1 / grid$n1 + 1 / grid$n2
  se_list <- list(borenstein = J * sqrt(L + (grid$g / J)^2 / (2 * N)),
                  hedges_olkin = sqrt(L + grid$g^2 / (2 * N)),
                  revman = sqrt(L + grid$g^2 / (2 * (N - 3.94))))
  for (nm in names(se_list)) {
    for (crit in c(stats::qnorm(.975), 0)) {
      cv <- if (crit > 0) crit else stats::qt(.975, N - 2)
      d <- data.frame(study_id = seq_len(nrow(grid)), n_exp = grid$n1, n_nexp = grid$n2,
                      user_es_crude = grid$g,
                      user_ci_lo_crude = round(grid$g - cv * se_list[[nm]], 2),
                      user_ci_up_crude = round(grid$g + cv * se_list[[nm]], 2),
                      user_es_original_measure_crude = "g")
      fl <- .tg_flags(.tg_summary(d))
      expect_false(any(grepl("minimum for two independent groups", fl, fixed = TRUE)),
                   info = paste(nm, if (crit > 0) "z" else "t"))
    }
  }
})

test_that("an ANCOVA g reaches the note only with a strong covariate, and the alarm with one above 0.71", {
  # SE^2 = J^2 ((1 - R^2)(1/n1 + 1/n2) + d^2/(2N)) at 50 / 50, d = 0.5
  J <- .tg_J(100)
  se <- J * sqrt((1 - c(0.5, 0.7, 0.75)^2) * (2 / 50) + 0.25 / 200)
  d <- data.frame(study_id = c("R0.5", "R0.7", "R0.75"), n_exp = 50, n_nexp = 50,
                  user_es_crude = 0.5 * J, user_ci_lo_crude = 0.5 * J - 1.96 * se,
                  user_ci_up_crude = 0.5 * J + 1.96 * se, user_es_original_measure_crude = "g")
  fl <- .tg_flags(.tg_summary(d))
  expect_false(grepl("minimum for two independent groups", fl[1], fixed = TRUE))
  expect_match(fl[2], .tg_info, fixed = TRUE)
  # sqrt(1 - 0.75^2) = 0.66 is under the 0.7 of 2026-12-30 (0.6 before): the message names the adjustment first
  expect_match(fl[3], .tg_unusual, fixed = TRUE)
  expect_match(fl[3], "Only an adjusted analysis (a covariate correlated 0.7", fixed = TRUE)
})

test_that("only a d or g the user entered in the crude scope is read", {
  base <- data.frame(n_exp = 60, n_nexp = 61, user_es_crude = -0.10,
                     user_ci_lo_crude = -0.22, user_ci_up_crude = 0.02)
  # a blank type keeps the value as the measure requested: read
  fl <- .tg_flags(.tg_summary(cbind(study_id = "blank", base)))
  expect_match(fl, .tg_unusual, fixed = TRUE)
  # a value typed as another measure has the SE of its conversion
  d_or <- data.frame(study_id = "or", n_exp = 60, n_nexp = 61, user_es_crude = 1.5,
                     user_ci_lo_crude = 1.4, user_ci_up_crude = 1.6,
                     user_es_original_measure_crude = "or")
  expect_false(grepl("minimum for two independent groups", .tg_flags(.tg_summary(d_or)),
                     fixed = TRUE))
  # the adjusted scope (an ANCOVA or a regression the study reports)
  d_adj <- data.frame(study_id = "adj", n_exp = 60, n_nexp = 61, user_es_adj = -0.10,
                      user_ci_lo_adj = -0.22, user_ci_up_adj = 0.02,
                      user_es_original_measure_adj = "g")
  s_adj <- .tg_summary(d_adj)
  expect_false(any(grepl("minimum for two independent groups",
                         unlist(s_adj[grep("^flags", names(s_adj))]), fixed = TRUE)))
  # a within-group measure is a paired design
  d_w <- data.frame(study_id = "gw", n_exp = 60, user_es_crude = 0.5, user_ci_lo_crude = 0.45,
                    user_ci_up_crude = 0.55, user_es_original_measure_crude = "gw")
  expect_false(any(grepl("minimum for two independent groups",
                         .tg_flags(.tg_summary(d_w, measure = "gw")), fixed = TRUE)))
  # a route of the package builds its own SE
  d_m <- data.frame(study_id = "means", n_exp = 60, n_nexp = 61, mean_exp = 10, mean_nexp = 11,
                    mean_sd_exp = 4, mean_sd_nexp = 4)
  expect_false(grepl("minimum for two independent groups", .tg_flags(.tg_summary(d_m)),
                     fixed = TRUE))
})

test_that("the implausibly small SE of F1 is not repeated on a row this check read", {
  d <- data.frame(study_id = "tiny", n_exp = 60, n_nexp = 61, user_es_crude = 0.10,
                  user_ci_lo_crude = 0.08, user_ci_up_crude = 0.12,
                  user_es_original_measure_crude = "g")
  fl <- .tg_flags(.tg_summary(d))
  expect_match(fl, .tg_unusual, fixed = TRUE)
  expect_false(grepl("Implausibly small SE", fl, fixed = TRUE))
  # switched off, F1 reports it as before (SE 0.0102 below 0.5 / sqrt(121))
  fl0 <- .tg_flags(.tg_summary(d, flag_options = list(se_two_group_floor = FALSE)))
  expect_match(fl0, "Implausibly small SE for N=121", fixed = TRUE)
  expect_false(grepl("two independent groups", fl0, fixed = TRUE))
})

test_that("the two thresholds are options, validated like the others", {
  d <- data.frame(study_id = c("Aman2017a", "Wood2019"), n_exp = c(60, 66), n_nexp = c(61, 18),
                  user_es_crude = c(-0.10, -0.93), user_ci_lo_crude = c(-0.22, -1.2436),
                  user_ci_up_crude = c(0.02, -0.6164), user_es_original_measure_crude = "g")
  fl <- .tg_flags(.tg_summary(d, flag_options = list(se_two_group_floor_margin = 0.75)))
  expect_match(fl[2], .tg_unusual, fixed = TRUE)
  fl <- .tg_flags(.tg_summary(d, flag_options = list(se_two_group_floor_margin = 0.5, se_two_group_floor_info = 0.6)))
  expect_false(grepl("two independent groups", fl[2], fixed = TRUE))
  expect_match(fl[1], .tg_unusual, fixed = TRUE)
  expect_warning(suppressMessages(
    summary(convert_df(d, measure = "g", verbose = FALSE), flags = TRUE,
            flag_options = list(se_two_group_floor_margin = -1))),
    "se_two_group_floor_margin")
  expect_true(all(c("se_two_group_floor", "se_two_group_floor_margin", "se_two_group_floor_info")
                  %in% names(.default_flag_options())))
})
