# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## The SE of a d or g entered by the user against the smallest SE of two independent groups, when the entered
## value is not the estimate of the row (es_selected = "hierarchy", 'user_input_crude' after another method):
## the way to have a printed interval checked without letting it replace the calculated effect size.

.uf_run <- function(d, ..., measure = "g", hierarchy = "student_t_change > user_input_crude") {
  as.data.frame(suppressWarnings(suppressMessages(summary(convert_df(
    d, measure = measure, verbose = FALSE, es_selected = "hierarchy", hierarchy = hierarchy), ...))))
}
.uf_msg <- function(s) grep("minimum for two independent groups", unlist(strsplit(s$flags_crude, "; ", fixed = TRUE)), value = TRUE)
.uf_d <- data.frame(study_id = "study 1", n_exp = 5, n_nexp = 5, student_t_change = 3.51, user_es_original_measure_crude = "d",
                    user_es_crude = 2.22, user_ci_lo_crude = 1.90, user_ci_up_crude = 2.53)

test_that("the interval of an entered d is checked though another method gives the estimate", {
  s <- .uf_run(.uf_d)
  expect_identical(s$info_used_crude, "student_t_change")
  ref <- .uf_run(.uf_d[, 1:4], hierarchy = "student_t_change")
  expect_equal(c(s$es_crude, s$se_crude), c(ref$es_crude, ref$se_crude))
  h <- .uf_msg(s)
  expect_length(h, 1)
  expect_match(h, "^\\[UNUSUAL\\] SE below the minimum for two independent groups: SE = 0\\.14")
  expect_match(h, "from user_input_crude", fixed = TRUE)
})

test_that("it is written once when the entered value is the estimate", {
  s <- .uf_run(.uf_d, hierarchy = "user_input_crude > student_t_change")
  expect_identical(s$info_used_crude, "user_input_crude")
  expect_length(.uf_msg(s), 1)
})

test_that("a wide enough interval, another type and the switch stay silent", {
  # d 2.22, SE 0.82 at 5 and 5
  expect_length(.uf_msg(.uf_run(transform(.uf_d, user_ci_lo_crude = 0.61, user_ci_up_crude = 3.83))), 0)
  # a within-group d has another SE
  expect_length(.uf_msg(.uf_run(transform(.uf_d, user_es_original_measure_crude = "dw"))), 0)
  expect_length(.uf_msg(.uf_run(.uf_d, flag_options = list(se_two_group_floor = FALSE))), 0)
  # no entered value, or no interval
  expect_length(.uf_msg(.uf_run(transform(.uf_d, user_es_crude = NA_real_, user_ci_lo_crude = NA_real_, user_ci_up_crude = NA_real_))), 0)
  expect_length(.uf_msg(.uf_run(transform(.uf_d, user_ci_lo_crude = NA_real_, user_ci_up_crude = NA_real_))), 0)
})

test_that("rows are read one by one, and under d and g only", {
  d <- rbind(.uf_d, transform(.uf_d, study_id = "study 2", user_ci_lo_crude = 0.61, user_ci_up_crude = 3.83),
             transform(.uf_d, study_id = "study 3", student_t_change = NA_real_))
  s <- .uf_run(d)
  expect_identical(vapply(s$flags_crude, function(f) sum(lengths(regmatches(f, gregexpr("SE below the minimum", f)))), 1L, USE.NAMES = FALSE),
                   c(1L, 0L, 1L))
  expect_length(.uf_msg(.uf_run(.uf_d, measure = "d")), 1)
  expect_length(.uf_msg(.uf_run(.uf_d, measure = "r")), 0)
})
