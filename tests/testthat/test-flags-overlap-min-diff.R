## A minimum difference between the two estimates for the CI-overlap checks. A low overlap
## already needs estimates a quarter of a standard error apart; with a few hundred
## participants that is still a difference of no consequence. The minimum is stated on the
## analysis scale: 0.1 for an SMD, 0.03 for a correlation, 0.05 on the log scale for a
## ratio, 0.01 for a proportion or a risk difference, 5% of the larger absolute value for a
## mean difference. The rows are those of published meta-analyses.

.md_summary <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
}
.md_user <- function(measure, es, lo, up) {
  data.frame(user_es_original_measure_crude = measure, user_es_crude = es,
             user_ci_lo_crude = lo, user_ci_up_crude = up)
}
.md_overlap <- "CI overlap between min"

test_that("a correlation: a Spearman rho beside a published r 0.011 away is not reported", {
  turk <- cbind(data.frame(study_id = "Turkyilmaz 2008", spearman_r = 0.764, n_sample = 300),
                .md_user("r", 0.79, 0.75, 0.83))
  s <- .md_summary(turk, "r")
  # 2 sin(pi rho / 6) = 0.779 against 0.79, intervals overlapping at 69.72%
  expect_equal(as.numeric(s$min_es_value_crude), 0.779, tolerance = 1e-3)
  expect_equal(as.numeric(s$overlap_min_max_crude), 0.697, tolerance = 1e-3)
  expect_identical(s$flags_crude, "")
  zita <- cbind(data.frame(study_id = "Zita Gomes 2017", spearman_r = 0.76, n_sample = 133),
                .md_user("r", 0.79, 0.71, 0.85))
  expect_identical(.md_summary(zita, "r")$flags_crude, "")
  # the minimum is an option: at 0.01 both are reported as before
  for (d in list(turk, zita)) {
    expect_match(.md_summary(d, "r", flag_options = list(overlap_min_diff_r = 0.01))$flags_crude,
                 "Low CI overlap between min/max estimates", fixed = TRUE)
  }
  # the same rows analysed as Fisher's z use the same minimum
  expect_false(grepl(.md_overlap, .md_summary(turk, "z")$flags_crude))
})

test_that("an SMD: two routes 0.087 apart are not reported", {
  chen <- cbind(data.frame(study_id = "Chen 2025", n_exp = 62, n_nexp = 41, mean_exp = 3.68,
                           mean_sd_exp = 4.397, mean_nexp = 4.76, mean_sd_nexp = 4.346,
                           student_t_pval = 0.43, reverse_student_t_pval = TRUE),
                .md_user("g", -0.24, -0.64, 0.15))
  s <- .md_summary(chen, "g")
  expect_equal(as.numeric(s$max_es_value_crude) - as.numeric(s$min_es_value_crude), 0.087,
               tolerance = 5e-3)
  expect_false(grepl(.md_overlap, s$flags_crude))
  expect_match(.md_summary(chen, "g", flag_options = list(overlap_min_diff_smd = 0.05))$flags_crude,
               "Low CI overlap between min/max estimates: 80.35%", fixed = TRUE)
})

test_that("a ratio: the minimum is on the log scale, and real errors stay reported", {
  # Riker 2009: 34 deaths entered where the primary study has 31 (log difference 0.09)
  riker <- cbind(data.frame(study_id = "Riker 2009", n_cases_exp = 55, n_controls_exp = 189,
                            n_cases_nexp = 31, n_controls_nexp = 91),
                 .md_user("rr", 0.81, 0.56, 1.17))
  s <- .md_summary(riker, "rr")
  expect_equal(log(as.numeric(s$max_es_value_crude)) - log(as.numeric(s$min_es_value_crude)),
               0.09, tolerance = 2e-2)
  expect_match(s$flags_crude, "Low CI overlap between min/max estimates: 78.26%", fixed = TRUE)
  jakob <- cbind(data.frame(study_id = "Jakob 2012", n_cases_exp = 68, n_controls_exp = 181,
                            n_cases_nexp = 53, n_controls_nexp = 198),
                 .md_user("rr", 1.00, 0.75, 1.33))
  expect_match(.md_summary(jakob, "rr")$flags_crude,
               "Low CI overlap between min/max estimates: 39.77%", fixed = TRUE)
  # the same verdict on the log scale, where the difference is already a log difference
  expect_match(.md_summary(riker, "logrr")$flags_crude, "Low CI overlap", fixed = TRUE)
  # 0.09 is under a minimum of 0.1
  expect_false(grepl(.md_overlap, .md_summary(
    riker, "rr", flag_options = list(overlap_min_diff_logor = 0.1))$flags_crude))
  # an odds ratio 0.03 away from its table on the log scale, at n = 4000 per arm
  big <- cbind(data.frame(study_id = "large", n_cases_exp = 1200, n_controls_exp = 2800,
                          n_cases_nexp = 1000, n_controls_nexp = 3000),
               .md_user("or", 1.325, 1.22, 1.44))
  sb <- .md_summary(big, "or")
  expect_lt(abs(log(as.numeric(sb$max_es_value_crude)) - log(as.numeric(sb$min_es_value_crude))), 0.05)
  expect_lt(as.numeric(sb$overlap_min_max_crude), 0.85)
  expect_false(grepl(.md_overlap, sb$flags_crude))
})

test_that("a zero overlap needs the minimum too, and a mean difference reads it as a share", {
  # two correlations 0.02 apart with intervals that do not touch (n = 20000)
  r0 <- cbind(data.frame(study_id = "tight", pearson_r = 0.50, n_sample = 20000),
              .md_user("r", 0.52, 0.511, 0.529))
  s <- .md_summary(r0, "r")
  expect_identical(as.numeric(s$overlap_min_max_crude), 0)
  expect_false(grepl(.md_overlap, s$flags_crude))
  expect_match(.md_summary(r0, "r", flag_options = list(overlap_min_diff_r = 0))$flags_crude,
               "Zero CI overlap between min and max estimates", fixed = TRUE)
  # a mean difference of 100.0 against 103.0 (3%) with narrow intervals: under the 5% share
  m <- cbind(data.frame(study_id = "md", n_exp = 2000, n_nexp = 2000, mean_exp = 603,
                        mean_sd_exp = 20, mean_nexp = 500, mean_sd_nexp = 20),
             .md_user("md", 100, 98.8, 101.2))
  sm <- .md_summary(m, "md")
  expect_identical(as.numeric(sm$overlap_min_max_crude), 0)
  expect_false(grepl(.md_overlap, sm$flags_crude))
  # 110 against 100 is 9% of the larger: reported
  m$mean_exp <- 610
  expect_match(.md_summary(m, "md")$flags_crude, "Zero CI overlap", fixed = TRUE)
  # a proportion: 0.305 against 0.300 is under 0.01, 0.33 is not
  p <- cbind(data.frame(study_id = "p", n_cases = 6100, n_sample = 20000),
             .md_user("prop", 0.300, 0.2975, 0.3025))
  expect_false(grepl(.md_overlap, .md_summary(p, "prop")$flags_crude))
  p$n_cases <- 6600
  expect_match(.md_summary(p, "prop")$flags_crude, "Zero CI overlap", fixed = TRUE)
})
