# M1 of the music-therapy audit of 2026-12-03 (audit/2026-12-03-musique-changements/RAPPORT.md, section 5,
# asked by the maintainer for a lot of 2.0.2, with a measure on a grid before the thresholds:
# audit/2026-12-03-m1m2): the pre-post correlation a row of two groups states with a statistic comparing its
# changes, read against the pre/post SDs of the two groups with E12's rules. Nothing changes an estimate. The
# real rows are those of the music-therapy sheet (Song 2026, the SSIS social skills; the rcs row of 203126;
# Sharda 2018, the CCC-2). Every block fails on a1d3d98 but the specificity pin.
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))
flags_of <- function(x, ...) {
  s <- q(summary(convert_df(x, measure = "g", verbose = FALSE, pre_post_to_smd = "bonett", pool_sd = TRUE, ...),
                 flags = TRUE))
  s$flags_crude
}
song <- data.frame(n_exp = 60, n_nexp = 60, mean_pre_exp = 12.15, mean_exp = 16.78, mean_pre_nexp = 12,
                   mean_nexp = 12.45, mean_pre_sd_exp = 2.26, mean_sd_exp = 2.34, mean_pre_sd_nexp = 1.81,
                   mean_sd_nexp = 1.98, mean_change_exp = 4.63, mean_change_nexp = 0.45, anova_f_change = 37.66,
                   md_change = 4.18)
sharda <- data.frame(n_exp = 24, n_nexp = 23, mean_pre_exp = 76.84, mean_exp = 80.46, mean_pre_nexp = 77.65,
                     mean_nexp = 76.43, mean_pre_sd_exp = 14.44, mean_pre_sd_nexp = 13.35, mean_ci_lo_exp = 74.03,
                     mean_ci_up_exp = 86.89, mean_ci_lo_nexp = 71.41, mean_ci_up_nexp = 81.45,
                     mean_change_exp = 3.62, mean_change_nexp = -1.22, md_change = 4.84, md_change_ci_lo = 0.76,
                     md_change_ci_up = 8.92)

test_that("M1: a statistic of the changes that needs a negative correlation is unusual (Song 2026)", {
  f <- flags_of(song)
  expect_match(f, paste0("[UNUSUAL] Pre-post correlation of -0.57 from the data of the two groups (pre/post SDs ",
                         "and the F of the changes): possible, but below what groups of 60 and 60 give for a ",
                         "true correlation of 0 or more"), fixed = TRUE)
  # E12's band: qnorm(0.999) / sqrt(N - 3) around 0 on Fisher's z, -0.28 for groups of 60 and 60, so a
  # correlation of -0.25 is not named (at qnorm(0.99) the band would end at -0.21 and name it). The means and SDs
  # are printed to two decimals: printed to one, or as whole numbers, their rounding alone moves this correlation
  # by more than the gap between the two bands.
  s <- c(10.01, 10.02, 9.99, 10.03)
  S <- sqrt((sum(s^2) + 2 * 0.25 * (s[1] * s[2] + s[3] * s[4])) / 2)
  x <- data.frame(n_exp = 60, n_nexp = 60, mean_pre_exp = 50.12, mean_exp = 47.12, mean_pre_nexp = 50.21,
                  mean_nexp = 50.21, mean_pre_sd_exp = s[1], mean_sd_exp = s[2], mean_pre_sd_nexp = s[3],
                  mean_sd_nexp = s[4], student_t_change = -round(3 / (S * sqrt(1 / 60 + 1 / 60)), 3))
  f <- flags_of(x)
  expect_false(grepl("[UNUSUAL] Pre-post correlation", f, fixed = TRUE))
  expect_match(f, "Pre-post correlation of the two groups from their own data: -0.25", fixed = TRUE)
})

test_that("M1: a statistic that no correlation gives is discordant (the rcs row of 203126)", {
  x <- data.frame(n_exp = 9, n_nexp = 10, mean_pre_exp = 33.8, mean_exp = 61.7, mean_pre_nexp = 35.4,
                  mean_nexp = 35.2, mean_pre_sd_exp = 23.3, mean_sd_exp = 18.1, mean_pre_sd_nexp = 23.3,
                  mean_sd_nexp = 22, anova_f_change_pval = 0.38)
  expect_match(flags_of(x), paste0("[DISCORDANT] Change statistic not compatible with the pre/post SDs of the two ",
                                   "groups: 'anova_f_change_pval' gives an SD of the change of 67.9 for the two ",
                                   "groups, where their pre and post SDs allow 3.61 to 43.6"), fixed = TRUE)
})

test_that("M1: the note gives the row's own correlation where it is not the one used (Sharda 2018)", {
  # the row ends on the difference of the changes, which reads the correlation
  f <- flags_of(sharda, es_selected = "hierarchy", hierarchy = "md_change_ci")
  expect_match(f, paste0("[INFO] Pre-post correlation of the two groups from their own data: 0.88 (pre/post SDs ",
                         "and the confidence interval of the difference of the changes) - r_pre_post_exp = ",
                         "r_pre_post_nexp = 0.88 passes it to the calculation, which uses 0.80 here"), fixed = TRUE)
  # in the default order it ends on the endpoint means, which read none
  expect_match(flags_of(sharda), paste0("0.88 (pre/post SDs and the confidence interval of the difference of the ",
                                        "changes) - the estimate of this row (from means_ci) uses no correlation, ",
                                        "which the other routes of the row read (0.80 here)"), fixed = TRUE)
  # entered: silent at the row's own correlation, named at another
  x <- cbind(sharda, r_pre_post_exp = 0.88, r_pre_post_nexp = 0.88)
  expect_false(grepl("Pre-post correlation of the two groups", flags_of(x, es_selected = "hierarchy",
                                                                         hierarchy = "md_change_ci"), fixed = TRUE))
  x$r_pre_post_exp <- x$r_pre_post_nexp <- 0.5
  expect_match(flags_of(x, es_selected = "hierarchy", hierarchy = "md_change_ci"),
               "where 'r_pre_post_exp' and 'r_pre_post_nexp' give 0.50", fixed = TRUE)
})

test_that("M1: silent on a correct row at the correlation used, and on rows it does not read", {
  # the design of the equivalence test at r = 0.8: 30 and 34, means 50 to 44 and 51 to 49, SDs 10 and 12
  sdc_e <- sqrt(2 * 100 * 0.2); sdc_n <- sqrt(2 * 144 * 0.2)
  Sc <- sqrt((29 * sdc_e^2 + 33 * sdc_n^2) / 62); t_ <- -4 / (Sc * sqrt(1 / 30 + 1 / 34))
  x <- data.frame(n_exp = 30, n_nexp = 34, mean_pre_exp = 50, mean_exp = 44, mean_pre_nexp = 51, mean_nexp = 49,
                  mean_pre_sd_exp = 10, mean_sd_exp = 10, mean_pre_sd_nexp = 12, mean_sd_nexp = 12,
                  student_t_change = round(t_, 2))
  expect_false(grepl("Pre-post correlation|Change statistic not compatible", flags_of(x)))
  # each group's own change statistics: left to them
  y <- cbind(x, mean_change_exp = -6, mean_change_nexp = -2, mean_change_sd_exp = round(sdc_e, 2),
             mean_change_sd_nexp = round(sdc_n, 2))
  y$student_t_change <- 1     # a t no correlation of these SDs gives
  expect_false(grepl("of the two groups", flags_of(y), fixed = TRUE))
  # a t beside mean changes that are not the changes of the pre/post means (-10 against -4, beyond the
  # rounding of whole numbers) says nothing of these SDs
  z <- cbind(x, mean_change_exp = -12, mean_change_nexp = -2)
  z$student_t_change <- -0.5
  expect_false(grepl("of the two groups", flags_of(z), fixed = TRUE))
})

test_that("M1: a model's SE of the difference (adjusted for the baseline) is not read as an impossible SD", {
  # SDs 9.1 before and 11.1 after in both groups: the SD of the changes is at least 1.9 for any correlation,
  # while an ANCOVA at a correlation near 0.99 has a residual SD near 1.6
  x <- data.frame(n_exp = 20, n_nexp = 24, mean_pre_exp = 50.1, mean_exp = 45.1, mean_pre_nexp = 50.2, mean_nexp = 48.2,
                  mean_pre_sd_exp = 9.1, mean_sd_exp = 11.1, mean_pre_sd_nexp = 9.1, mean_sd_nexp = 11.1,
                  md_change = -3, md_change_se = round(1.6 * sqrt(1 / 20 + 1 / 24), 2))
  expect_false(grepl("Change statistic not compatible|Pre-post correlation of", flags_of(x)))
  # the same SD from a t of the changes is impossible: the t is the t of the changes
  y <- x[, setdiff(names(x), c("md_change", "md_change_se"))]
  y$student_t_change <- round(-3 / (1.6 * sqrt(1 / 20 + 1 / 24)), 2)
  expect_match(flags_of(y), "[DISCORDANT] Change statistic not compatible with the pre/post SDs of the two groups: 'student_t_change'", fixed = TRUE)
  # a t of a model beside the model's difference (Yum 2024: 0.81 / 0.78) is read with that difference, which is
  # not the difference of the pre/post means: no reading
  yum <- data.frame(n_exp = 27, n_nexp = 34, mean_exp = 30.8, mean_sd_exp = 4.8, mean_nexp = 29.9,
                    mean_sd_nexp = 4.8, mean_pre_exp = 32.1, mean_pre_sd_exp = 4.2, mean_pre_nexp = 31.6,
                    mean_pre_sd_nexp = 5.3, student_t_change = 1.04, md_change = 0.81, md_change_se = 0.78,
                    md_change_ci_lo = -0.72, md_change_ci_up = 2.34, md_change_pval = 0.3)
  expect_false(grepl("of the two groups", flags_of(yum), fixed = TRUE))
})

