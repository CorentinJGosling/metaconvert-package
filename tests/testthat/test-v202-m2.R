# M2 of the music-therapy audit of 2026-12-03 (audit/2026-12-03-musique-changements/RAPPORT.md, section 5,
# audit/2026-12-03-m1m2), with the maintainer's answers of 2026-12-03: a gap read in standard errors of
# md_change, beyond 4 (the smallest gate that names at most 1% of correct rows in every cell of the grid).
# Where the two mean changes are not entered, V70 and the sign check of the routes of the changes read the
# difference of the changes of the pre/post means. Beside entered mean changes, V70 takes the same gate when
# md_change has a standard error, an interval or a p-value, and keeps its rule (5% and the rounding)
# otherwise. Nothing changes an estimate. Every block fails on 904f8e2.
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))
flags_of <- function(x, ...) {
  s <- q(summary(convert_df(x, measure = "g", verbose = FALSE, pre_post_to_smd = "bonett", pool_sd = TRUE, ...),
                 flags = TRUE))
  s$flags_crude
}
m2_base <- function() {
  data.frame(n_exp = 30, n_nexp = 30, mean_pre_exp = 50.1, mean_exp = 46.1, mean_pre_nexp = 50.2, mean_nexp = 49.2,
             mean_pre_sd_exp = 10.1, mean_sd_exp = 10.2, mean_pre_sd_nexp = 10.3, mean_sd_nexp = 10.4)
}

test_that("M2: a difference of the mean changes far from the pre/post means, without mean changes", {
  base <- m2_base()  # the changes of the pre/post means differ by -3
  # 4.5 standard errors from -3, of the other sign: named as a sign contradiction
  x <- cbind(base, md_change = 1.5, md_change_se = 1)
  expect_match(flags_of(x), paste0("[UNUSUAL] Sign of 'md_change' (1.5) disagrees with the difference of the changes ",
                                   "of the pre/post means, ('mean_exp' - 'mean_pre_exp') - ('mean_nexp' - ",
                                   "'mean_pre_nexp') = -3: one of them is wrong"), fixed = TRUE)
  x <- cbind(base, md_change = -7.5, md_change_se = 1)
  expect_match(flags_of(x), "[UNUSUAL] 'md_change' = -7.5 differs from the difference of the changes of the pre/post means, ('mean_exp' - 'mean_pre_exp') - ('mean_nexp' - 'mean_pre_nexp') = -3, by 4.5 standard errors of 'md_change'", fixed = TRUE)
  # 3.5 standard errors: silent at a gate of 4 (a gate of 3 would name it)
  x <- cbind(base, md_change = -6.5, md_change_se = 1)
  expect_false(grepl("difference of the changes of the pre/post means", flags_of(x), fixed = TRUE))
  # within one standard error (a model's estimate, adjusted for the baseline): silent (Yum 2024, 0.5 SE)
  x <- cbind(base, md_change = -1.5, md_change_se = 1)
  expect_false(grepl("difference of the changes of the pre/post means", flags_of(x), fixed = TRUE))
  # the interval and the p-value give the standard error when no SE is entered
  x <- cbind(base, md_change = -7.5, md_change_ci_lo = -9.5, md_change_ci_up = -5.5)
  expect_match(flags_of(x), "'md_change' = -7.5 differs from the difference of the changes of the pre/post means", fixed = TRUE)
  # a p-value of 0.14 for -0.5 on 58 df: t = 1.5, SE 1/3, so -0.5 is 7.5 standard errors from -3
  x <- cbind(base, md_change = -0.5, md_change_pval = 2 * pt(1.5, 58, lower.tail = FALSE))
  expect_match(flags_of(x), "'md_change' = -0.5 differs from the difference of the changes of the pre/post means, ('mean_exp' - 'mean_pre_exp') - ('mean_nexp' - 'mean_pre_nexp') = -3, by 7.5 standard errors", fixed = TRUE)
  # a p-value printed as a bound (0.001) gives no standard error: silent (read as exact it would give
  # t = 3.47, SE 0.14, and -0.5 would be 17 standard errors from -3)
  x <- cbind(base, md_change = -0.5, md_change_pval = 0.001)
  expect_false(grepl("difference of the changes of the pre/post means", flags_of(x), fixed = TRUE))
  # with the mean changes entered the pre/post means are not read (V70 reads the mean changes)
  x <- cbind(base, mean_change_exp = -4, mean_change_nexp = -1, md_change = -7.5, md_change_se = 1)
  expect_false(grepl("of the pre/post means", flags_of(x), fixed = TRUE))
})

test_that("M2: V70 beside entered mean changes reads the gap in standard errors when md_change has one", {
  base <- cbind(m2_base(), mean_change_exp = -4, mean_change_nexp = -1)  # the mean changes differ by -3
  # 4.5 standard errors: named, with the gap in standard errors
  f <- flags_of(cbind(base, md_change = -7.5, md_change_se = 1))
  expect_match(f, paste0("[UNUSUAL] 'md_change' = -7.5 differs from 'mean_change_exp' - 'mean_change_nexp' = -3 ",
                         "by 4.5 standard errors of 'md_change'. The estimate of the change is computed from 'md_change': ",
                         "check which of the two the study prints"), fixed = TRUE)
  # 2 standard errors (67% beyond the 5% rule): silent, the gap a model's estimate gives
  expect_false(grepl("differs from 'mean_change_exp'", flags_of(cbind(base, md_change = -5, md_change_se = 1)),
                     fixed = TRUE))
  # the interval gives the standard error: 3.5 standard errors, silent
  expect_false(grepl("differs from 'mean_change_exp'",
                     flags_of(cbind(base, md_change = -6.5, md_change_ci_lo = -8.5, md_change_ci_up = -4.5)),
                     fixed = TRUE))
  # without a standard error, an interval or a p-value: V70's rule (5% and the rounding)
  expect_match(flags_of(cbind(base, md_change = -5)),
               paste0("[UNUSUAL] 'md_change' = -5 differs from 'mean_change_exp' - 'mean_change_nexp' = -3 ",
                      "beyond the rounding of the printed values"), fixed = TRUE)
})

test_that("M2: a t, d or g of the changes of the sign opposite to the pre/post means", {
  base <- m2_base()
  expect_match(flags_of(cbind(base, student_t_change = 2.5)),
               "[UNUSUAL] Sign of 'student_t_change' (2.5) disagrees with the difference of the changes of the pre/post means", fixed = TRUE)
  expect_match(flags_of(cbind(base, cohen_d_change = 0.6, cohen_d_change_type = "change_score")),
               "[UNUSUAL] Sign of 'cohen_d_change' (0.6) disagrees", fixed = TRUE)
  # a t of 2 against the pre/post means: the two differences are 4 standard errors apart, silent
  # (a gate of 3 would name it)
  expect_false(grepl("Sign of 'student_t_change'", flags_of(cbind(base, student_t_change = 2)), fixed = TRUE))
  # with the mean changes entered the route refuses the t itself ([INVALID], unchanged)
  expect_match(flags_of(cbind(base, mean_change_exp = -4, mean_change_nexp = -1, student_t_change = 2)),
               "[INVALID] Sign of 'student_t_change' (2) disagrees with 'mean_change_exp'", fixed = TRUE)
})
