## Magnitude and standard error of a within-group SMD. The change of one group over time
## is routinely several SDs (a pain score going from 7 to 2 with an SD of 1), so the ceiling
## of 3 that suits a difference between two groups has its own option for dw / gw
## (smd_within_max, not checked by default). The ceiling on the standard error takes the
## one-sample form with its d^2 term, 2.5 sqrt(1 / n + d^2 / (2 n)).

.wm_summary <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
}
.wm_user <- function(measure, es, lo, up, n) {
  data.frame(study_id = paste0("s", seq_along(es)), n_exp = n,
             user_es_original_measure_crude = measure, user_es_crude = es,
             user_ci_lo_crude = lo, user_ci_up_crude = up)
}

test_that("a large within-group SMD is not unusual by default, and the ceiling is an option", {
  d <- .wm_user("gw", c(5.16, 12.27, 0.8), c(4.0, 10.55, 0.5), c(6.3, 13.98, 1.1), c(40, 100, 60))
  s <- .wm_summary(d, "gw")
  expect_false(any(grepl("Large SMD", s$flags_crude)))
  s3 <- .wm_summary(d, "gw", flag_options = list(smd_within_max = 3))
  expect_match(s3$flags_crude[1], "[UNUSUAL] Large SMD: |gw| = 5.16 (threshold: 3) (from user_input_crude)",
               fixed = TRUE)
  expect_match(s3$flags_crude[2], "Large SMD: |gw| = 12.27 (threshold: 3)", fixed = TRUE)
  expect_false(grepl("Large SMD", s3$flags_crude[3]))
  # dw the same, and smd_max does not reach the within-group measures
  dw <- d; dw$user_es_original_measure_crude <- "dw"
  expect_false(any(grepl("Large SMD", .wm_summary(dw, "dw", flag_options = list(smd_max = 1))$flags_crude)))
  expect_match(.wm_summary(dw, "dw", flag_options = list(smd_within_max = 10))$flags_crude[2],
               "Large SMD: |dw| = 12.27 (threshold: 10)", fixed = TRUE)
})

test_that("the between-group ceiling is unchanged", {
  d <- data.frame(study_id = c("a", "b"), n_exp = 30, n_nexp = 30,
                  user_es_original_measure_crude = "g", user_es_crude = c(3.95, 1.2),
                  user_ci_lo_crude = c(3.1, 0.65), user_ci_up_crude = c(4.8, 1.75))
  s <- .wm_summary(d, "g")
  expect_match(s$flags_crude[1], "[UNUSUAL] Large SMD: |g| = 3.95 (threshold: 3) (from user_input_crude)",
               fixed = TRUE)
  expect_false(grepl("Large SMD", s$flags_crude[2]))
  # and smd_within_max does not reach it
  expect_match(.wm_summary(d, "g", flag_options = list(smd_within_max = 10))$flags_crude[1],
               "Large SMD: |g| = 3.95 (threshold: 3)", fixed = TRUE)
})

test_that("the SE ceiling of a within-group SMD carries the d^2 term", {
  # Frimpong 2019: gw = 12.27 [10.55, 13.98], n = 100. sqrt(1/n + d^2/(2n)) = 0.873, the
  # published SE 0.875; the flat ceiling was max(0.6, 8 / sqrt(100)) = 0.80
  f <- .wm_user("gw", 12.27, 10.55, 13.98, 100)
  s <- .wm_summary(f, "gw")
  expect_equal(s$se_crude, (13.98 - 10.55) / (2 * stats::qnorm(.975)), tolerance = 1e-12)
  expect_equal(sqrt(1 / 100 + 12.27^2 / 200), 0.873, tolerance = 1e-3)
  expect_false(grepl("Implausibly large SE", s$flags_crude))
  # an SD entered as the SE of a moderate effect: 1.0 at n = 50 against 2.5 x 0.150 = 0.375
  e <- .wm_user("gw", 0.5, 0.5 - 1.96, 0.5 + 1.96, 50)
  expect_match(.wm_summary(e, "gw")$flags_crude,
               "[UNUSUAL] Implausibly large SE for N=50: SE=1.000 (ceiling ~0.38) (from user_input_crude)",
               fixed = TRUE)
  # a correct SE at that effect and size is far below
  ok <- .wm_user("dw", 0.5, 0.5 - 1.96 * 0.15, 0.5 + 1.96 * 0.15, 50)
  expect_false(grepl("Implausibly large SE", .wm_summary(ok, "dw")$flags_crude))
  # a pre/post route at a pre-post correlation of 0 stays under the ceiling
  pp <- data.frame(study_id = "pp", n_exp = 25, mean_pre_exp = 30, mean_pre_sd_exp = 6,
                   mean_exp = 27, mean_sd_exp = 7, r_pre_post_exp = 0)
  for (pm in c("bonett", "morris_dz", "morris_drm", "morris_dav")) {
    expect_false(grepl("Implausibly large SE",
                       .wm_summary(pp, "gw", pre_post_to_smd = pm)$flags_crude), info = pm)
  }
})
