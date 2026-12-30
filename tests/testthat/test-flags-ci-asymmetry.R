## An estimate that is not in the middle of its interval, on a scale whose usual interval is
## symmetric (a mean, a mean difference, an SMD, a Fisher z), is an alert from 'ci_asymmetry_max'
## percent (20) beyond the rounding of the printed values. The other scales keep the note of
## 'max_asymmetry'. Invented numbers.

.ca_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

.ca_row <- function(e, lo, up, m = "g") data.frame(study_id = "a", n_exp = 60, n_nexp = 60, user_es_original_measure_crude = m,
                                                   user_es_crude = e, user_ci_lo_crude = lo, user_ci_up_crude = up)

test_that("an estimate off the middle of its interval is an alert for an SMD", {
  expect_false(grepl("Asymmetric", .ca_fl(.ca_row(.45, .10, .80))))
  expect_match(.ca_fl(.ca_row(.45, .10, .62)),
               "[UNUSUAL] Asymmetric CI for 'user_es_crude' (>20% asymmetry): 0.45 is not in the middle of [0.1, 0.62]", fixed = TRUE)
  expect_match(.ca_fl(.ca_row(-3.15, -7.02, -.93, "md"), "md"), "[UNUSUAL] Asymmetric CI", fixed = TRUE)
})

test_that("the rounding is allowed for, at the precision printed", {
  # one decimal: 0.4 [0.1, 0.8] can be 0.44 [0.05, 0.84]
  expect_false(grepl("Asymmetric", .ca_fl(.ca_row(.4, .1, .8))))
  # the same values with a second decimal cannot
  expect_match(.ca_fl(.ca_row(.41, .12, .81)), "[UNUSUAL] Asymmetric CI", fixed = TRUE)
  # whole numbers
  expect_false(grepl("[UNUSUAL] Asymmetric", .ca_fl(.ca_row(-4, -7, 0, "md"), "md"), fixed = TRUE))
})

test_that("the threshold is an option, and the option is checked", {
  d <- .ca_row(.45, .10, .69)
  expect_match(.ca_fl(d), "[UNUSUAL] Asymmetric CI", fixed = TRUE)
  expect_false(grepl("Asymmetric", .ca_fl(d, flag_options = list(ci_asymmetry_max = 60))))
  expect_warning(convert_df(d, measure = "g", verbose = FALSE, flag_options = list(ci_asymmetry_max = -1)), "ci_asymmetry_max")
})

test_that("a correlation, a proportion and a ratio keep the note", {
  # the interval of r = 0.8, n = 20, built on the Fisher z scale: 0.55 to 0.92
  r <- data.frame(study_id = "a", n_sample = 20, user_es_original_measure_crude = "r", user_es_crude = .8, user_ci_lo_crude = .55,
                  user_ci_up_crude = .92)
  expect_false(grepl("Asymmetric", .ca_fl(r, "r")))
  p <- data.frame(study_id = "a", n_sample = 40, user_es_original_measure_crude = "prop", user_es_crude = .05, user_ci_lo_crude = .012,
                  user_ci_up_crude = .18)
  expect_false(grepl("Asymmetric", .ca_fl(p, "prop")))
  o <- .ca_fl(.ca_row(2, 1.1, 2.6, "or"), "or")
  expect_match(o, "[INFO] Asymmetric CI", fixed = TRUE)
  expect_false(grepl("[UNUSUAL] Asymmetric", o, fixed = TRUE))
})
