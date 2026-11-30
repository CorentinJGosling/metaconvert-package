## A standard error of zero is an infinite inverse-variance weight. Every route refuses
## one (.positive_or_na(); the user routes and the correlation routes since the
## 2026-10-07 audit), which keeps the row out of the pool, but the refusal used to be
## silent: the Tier-2 "SE is zero" check only sees an SE a route returns, so once the
## routes stopped returning it, d = 1.37 [1.37, 1.37] (example 2 of the validation-set
## supplement) and a correlation of exactly 1 lost their only flag, and a zero standard
## error or a zero-width interval entered in any other column had never had one.
## The input checks now name every such value before any effect size exists, and set it
## to missing (correct_inputs = TRUE). Expected values come from the inputs themselves,
## a hand formula, metafor, or the same study entered without the invalid value.

# Long-running file (about 22 s): run locally and by checks.R, which set NOT_CRAN = "true",
# and skipped on CRAN to keep the check time reasonable (the maintainer's answer to point 14
# of the change-t batch, 2026-11-29).
skip_on_cran()

.zs_summary <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
}
.zs_issues <- function(d, correct_inputs = TRUE) {
  x <- suppressWarnings(suppressMessages(metaConvert:::.check_data(d)))
  suppressWarnings(suppressMessages(
    metaConvert:::.validate_input_data(x, verbose = FALSE, correct_inputs = correct_inputs)))
}
.z975 <- stats::qnorm(.975)

# Example 2 of the validation-set supplement: technology-aided interventions for autism,
# Cohen's d as published, three intervals collapsed onto their estimate (rows 6, 11, 19).
.ex2_asd <- function() {
  data.frame(
    study_id = c(
      "Conaughton et al. (2017)", "Faja et al. (2008)", "Faja et al. (2012)",
      "Fletcher-Watson et al. (2016)", "Fridenson-Hayo et al. (2017)",
      "Golan et al. (2010)", "Golan & Baron-Cohen (2006) - Experiment 1",
      "Hatfield et al. (2017)",
      "Hopkins et al. (2011) - Kaufman Brief Intelligence Test > 70",
      "Hopkins et al. (2011) - Kaufman Brief Intelligence Test < 70",
      "Jouen et al. (2017)", "Kumazaki et al. (2019)",
      "Lopata, Thomeer, Rodgers, Donnelly, & McDonald (2016)",
      "Parsons et al. (2019)", "Spaniol et al. (2018)", "Tanaka et al. (2010)",
      "De Vries et al. (2014) - Cognitive flexibility training",
      "De Vries et al. (2014) - Working memory training",
      "Whitehouse et al. (2017)"),
    user_es_crude = c(0.84, -0.47, 0.09, 0.08, 0.39, 1.37, 0.18, 0.10, 0.98,
                      0.62, 0.38, 0.94, 0.15, 0.10, 0.40, -0.11, -0.17, 0.29, -0.03),
    user_ci_lo_crude = c(-0.05, -1.07, -0.21, 0.05, 0.12, 1.37, -0.07, 0.01, 0.31,
                         0.44, 0.38, 0.54, -0.48, -0.10, 0.00, -0.25, -0.71, 0.10, -0.03),
    user_ci_up_crude = c(1.74, 0.13, 0.39, 0.11, 0.66, 1.37, 0.44, 0.19, 1.66,
                         0.80, 0.38, 1.33, 0.78, 0.31, 0.79, 0.03, 0.37, 0.47, -0.03),
    user_es_original_measure_crude = "d",
    stringsAsFactors = FALSE)
}
.ex2_zero <- c(6L, 11L, 19L)

test_that("example 2: the three zero-width intervals are named and kept out of the pool", {
  d <- .ex2_asd()
  s <- .zs_summary(d, "d")
  expect_identical(s$flags_crude[.ex2_zero], sprintf(paste0(
    "[INVALID] Zero-width CI for 'user_es_crude': lower = upper = %s implies SE = 0 ",
    "(infinite precision), set to missing"), c("1.37", "0.38", "-0.03")))
  expect_true(all(is.na(s$es_crude[.ex2_zero])))
  expect_true(all(is.na(s$se_crude[.ex2_zero])))
  # the Tier-2 flag is for a zero SE a route returns: none is returned here
  expect_false(any(grepl("SE is zero", s$flags_crude)))

  # the other 16 rows are computed from their own interval, as reported
  ok <- setdiff(seq_len(nrow(d)), .ex2_zero)
  expect_equal(s$es_crude[ok], d$user_es_crude[ok])
  expect_equal(s$se_crude[ok], (d$user_ci_up_crude[ok] - d$user_ci_lo_crude[ok]) / (2 * .z975),
               tolerance = 1e-12)
  expect_equal(s$es_ci_lo_crude[ok], d$user_ci_lo_crude[ok])
  expect_equal(s$es_ci_up_crude[ok], d$user_ci_up_crude[ok])
  expect_false(any(grepl("Zero-width|Zero SE", s$flags_crude[ok])))

  # and identical, flags included, to the same data with the three intervals left blank
  d_blank <- d
  d_blank[.ex2_zero, c("user_ci_lo_crude", "user_ci_up_crude")] <- NA
  s_blank <- .zs_summary(d_blank, "d")
  for (cc in c("es_crude", "se_crude", "es_ci_lo_crude", "es_ci_up_crude", "info_used_crude")) {
    expect_identical(s[[cc]], s_blank[[cc]], info = cc)
  }
  expect_identical(s$flags_crude[ok], s_blank$flags_crude[ok])
})

test_that("example 2: no zero or infinite weight reaches aggregate_df() or a pooled model", {
  s <- .zs_summary(.ex2_asd(), "d")
  se_ok <- s$se_crude[!is.na(s$se_crude)]
  expect_true(all(is.finite(se_ok) & se_ok > 0))

  # Golan 2010 (zero-width) clustered with Golan & Baron-Cohen 2006 (a valid row): the
  # cluster is the valid row alone, never an infinite weight
  s$cluster <- s$study_id
  s$cluster[s$study_id %in% c("Golan et al. (2010)",
                              "Golan & Baron-Cohen (2006) - Experiment 1")] <- "Golan"
  for (dep in c("outcomes", "subgroups")) {
    a <- suppressWarnings(aggregate_df(s, dependence = dep, agg_fact = "cluster",
                                       es = "es_crude", se = "se_crude"))
    expect_true(all(is.na(a$se) | (is.finite(a$se) & a$se > 0)), info = dep)
    expect_equal(a$es[a$cluster == "Golan"], 0.18, info = dep)
    expect_equal(a$se[a$cluster == "Golan"], (0.44 - (-0.07)) / (2 * .z975),
                 tolerance = 1e-12, info = dep)
  }

  m <- metafor::rma(yi = es_crude, sei = se_crude, data = s[!is.na(s$es_crude), ],
                    method = "REML")
  expect_equal(m$k, 16L)
  expect_true(all(is.finite(stats::weights(m))))
})

test_that("example 2 under correct_inputs = FALSE: named, kept in the data, still unpooled", {
  d <- .ex2_asd()
  s <- .zs_summary(d, "d", correct_inputs = FALSE)
  expect_identical(s$flags_crude[6],
    "[INVALID] Zero-width CI for 'user_es_crude': lower = upper = 1.37 implies SE = 0 (infinite precision)")
  expect_true(all(is.na(s$es_crude[.ex2_zero])))
  expect_equal(s$user_ci_lo_crude[.ex2_zero], d$user_ci_lo_crude[.ex2_zero])
  # the route guard is unconditional: a direct call returns no zero SE either
  u <- es_from_user_crude(user_es_crude = 1.37, user_ci_lo_crude = 1.37, user_ci_up_crude = 1.37,
                          user_es_original_measure_crude = "d",
                          user_es_target_measure_crude = "d")
  expect_true(is.na(u$d_se))
})

test_that("each route names its zero SE or zero-width interval and keeps its valid rows", {
  # user d
  s <- .zs_summary(data.frame(study_id = c("zero", "ok"), user_es_crude = 0.5,
                              user_ci_lo_crude = c(0.5, 0.1), user_ci_up_crude = c(0.5, 0.9),
                              user_es_original_measure_crude = "d"), "d")
  expect_identical(s$flags_crude[1], paste0("[INVALID] Zero-width CI for 'user_es_crude': ",
    "lower = upper = 0.5 implies SE = 0 (infinite precision), set to missing"))
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], 0.5)
  expect_equal(s$se_crude[2], 0.8 / (2 * .z975), tolerance = 1e-12)

  # user hr: the interval is read on the log scale
  s <- .zs_summary(data.frame(study_id = c("zero", "ok"), user_es_crude = 1.5,
                              user_ci_lo_crude = c(1.5, 1.1), user_ci_up_crude = c(1.5, 2.0),
                              user_es_original_measure_crude = "hr"), "hr")
  expect_match(s$flags_crude[1], "Zero-width CI for 'user_es_crude': lower = upper = 1.5 ",
               fixed = TRUE)
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], 1.5)
  expect_equal(s$se_crude[2], (log(2) - log(1.1)) / (2 * .z975), tolerance = 1e-12)

  # user SE of 0
  s <- .zs_summary(data.frame(study_id = c("zero", "ok"), user_es_crude = 0.5,
                              user_se_crude = c(0, 0.2), user_es_original_measure_crude = "d"), "d")
  # re-pinned 2026-11-02 (audit FX4a, Q4): V10 says that the value is set to missing
  expect_identical(s$flags_crude[1], paste0("[INVALID] Zero SE: 'user_se_crude' = 0 ",
    "(the effect size or its precision cannot be validly computed), set to missing"))
  expect_true(is.na(s$es_crude[1]))
  expect_equal(c(s$es_crude[2], s$se_crude[2]), c(0.5, 0.2))

  # md with a zero-width interval; md_ci reads it on the t quantile of n_exp + n_nexp - 2
  s <- .zs_summary(data.frame(study_id = c("zero", "ok"), md = 2, md_ci_lo = c(2, 1),
                              md_ci_up = c(2, 3), n_exp = 30, n_nexp = 30), "md")
  expect_identical(s$flags_crude[1], paste0("[INVALID] Zero-width CI for 'md': lower = upper ",
    "= 2 implies SE = 0 (infinite precision), set to missing"))
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], 2)
  expect_equal(s$se_crude[2], 2 / (2 * stats::qt(.975, 58)), tolerance = 1e-12)

  # md with a zero SE
  s <- .zs_summary(data.frame(study_id = c("zero", "ok"), md = 2, md_se = c(0, 0.5),
                              n_exp = 30, n_nexp = 30), "md")
  expect_identical(s$flags_crude[1], paste0("[INVALID] Zero SE: 'md_se' = 0 ",
    "(the effect size or its precision cannot be validly computed), set to missing"))
  expect_true(is.na(s$es_crude[1]))
  expect_equal(c(s$es_crude[2], s$se_crude[2]), c(2, 0.5))

  # odds ratio and risk ratio with a zero-width interval
  for (m in c("or", "rr")) {
    d <- data.frame(study_id = c("zero", "ok"), est = 2, lo = c(2, 1.2), up = c(2, 3.3),
                    n_exp = 50, n_nexp = 50)
    names(d)[2:4] <- c(m, paste0(m, "_ci_lo"), paste0(m, "_ci_up"))
    s <- .zs_summary(d, m)
    expect_identical(s$flags_crude[1], sprintf(paste0("[INVALID] Zero-width CI for '%s': ",
      "lower = upper = 2 implies SE = 0 (infinite precision), set to missing"), m), info = m)
    expect_true(is.na(s$es_crude[1]), info = m)
    expect_equal(s$es_crude[2], 2, info = m)
    expect_equal(s$se_crude[2], (log(3.3) - log(1.2)) / (2 * .z975), tolerance = 1e-12, info = m)
  }
})

test_that("adjusted inputs are named in the adjusted flags only", {
  s <- .zs_summary(data.frame(study_id = c("zero", "ok"), user_es_adj = 0.5,
                              user_ci_lo_adj = c(0.5, 0.1), user_ci_up_adj = c(0.5, 0.9),
                              user_es_original_measure_adj = "d"), "d")
  expect_match(s$flags_adjusted[1], "Zero-width CI for 'user_es_adj'", fixed = TRUE)
  expect_false(grepl("Zero-width", s$flags_crude[1]))
  expect_true(is.na(s$es_adjusted[1]))
  expect_equal(s$se_adjusted[2], 0.8 / (2 * .z975), tolerance = 1e-12)

  s <- .zs_summary(data.frame(study_id = c("zero", "ok"), user_es_adj = 0.5,
                              user_se_adj = c(0, 0.2), user_es_original_measure_adj = "d"), "d")
  expect_match(s$flags_adjusted[1], "Zero SE: 'user_se_adj' = 0", fixed = TRUE)
  expect_false(grepl("Zero SE", s$flags_crude[1]))

  s <- .zs_summary(data.frame(study_id = c("zero", "ok"), ancova_md = 2,
                              ancova_md_ci_lo = c(2, 1), ancova_md_ci_up = c(2, 3),
                              n_exp = 30, n_nexp = 30, cov_outcome_r = 0.5, n_cov_ancova = 1), "d")
  expect_match(s$flags_adjusted[1], "Zero-width CI for 'ancova_md'", fixed = TRUE)
  expect_false(grepl("Zero-width", s$flags_crude[1]))
  expect_true(is.na(s$es_adjusted[1]))
  expect_false(is.na(s$es_adjusted[2]))
})

test_that("every registered standard error is named when it is 0 (scanner)", {
  # Derived from the extraction sheet, so a standard-error column added later is covered
  # without anyone remembering this file.
  cols <- colnames(data_extraction_sheet(measure = "all"))
  se_cols <- grep("_se($|_(exp|nexp|crude|adj)$)", cols, value = TRUE)
  expect_gt(length(se_cols), 15)
  for (cc in se_cols) {
    d <- data.frame(study_id = c("zero", "ok"))
    d[[cc]] <- c(0, 0.5)
    v <- .zs_issues(d)
    expect_identical(v$issues[1], sprintf(paste0("[INVALID] Zero SE: '%s' = 0 (the effect ",
      "size or its precision cannot be validly computed), set to missing"), cc), info = cc)
    expect_false(grepl("Zero SE", v$issues[2]), info = cc)
    expect_true(is.na(v$data[[cc]][1]), info = cc)
    expect_equal(v$data[[cc]][2], 0.5, info = cc)
    v_keep <- .zs_issues(d, correct_inputs = FALSE)
    expect_equal(v_keep$data[[cc]][1], 0, info = cc)
    expect_match(v_keep$issues[1], "Zero SE", fixed = TRUE, info = cc)
  }
})

test_that("every registered pair of bounds is named when its width is 0 (scanner)", {
  # Every confidence interval, plotted SE or SD bar and pair of limits of agreement of
  # the extraction sheet. Only the bounds are set to missing: the estimate is kept.
  cols <- colnames(data_extraction_sheet(measure = "all"))
  lo_cols <- grep("(ci_lo|_se_lo|_sd_lo|^loa_lo)", cols, value = TRUE)
  up_cols <- sub("_lo", "_up", lo_cols)
  expect_gt(length(lo_cols), 30)
  expect_true(all(up_cols %in% cols))
  val_of <- function(lo) {
    # the value an interval belongs to, when the sheet has one
    v <- sub("_ci_lo", "", sub("ci_lo_", "", sub("_se_lo", "", sub("_sd_lo", "", lo))))
    if (grepl("^user_ci_lo_", lo)) v <- sub("user_ci_lo_", "user_es_", lo)
    if (v != lo && v %in% cols) v else NA_character_   # the limits of agreement have none
  }
  for (k in seq_along(lo_cols)) {
    lo <- lo_cols[k]; up <- up_cols[k]; vc <- val_of(lo)
    d <- data.frame(study_id = c("zero", "ok"))
    if (!is.na(vc)) d[[vc]] <- 0.5
    d[[lo]] <- c(0.5, 0.3)
    d[[up]] <- c(0.5, 0.7)
    v <- .zs_issues(d)
    expect_match(v$issues[1], "[INVALID] Zero-width", fixed = TRUE, info = lo)
    expect_match(v$issues[1], "= 0.5", fixed = TRUE, info = lo)
    expect_match(v$issues[1], "set to missing", fixed = TRUE, info = lo)
    expect_false(grepl("Zero-width", v$issues[2]), info = lo)
    expect_true(is.na(v$data[[lo]][1]) && is.na(v$data[[up]][1]), info = lo)
    expect_equal(c(v$data[[lo]][2], v$data[[up]][2]), c(0.3, 0.7), info = lo)
    if (!is.na(vc)) expect_equal(v$data[[vc]][1], 0.5, info = lo)
    v_keep <- .zs_issues(d, correct_inputs = FALSE)
    expect_match(v_keep$issues[1], "[INVALID] Zero-width", fixed = TRUE, info = lo)
    expect_false(grepl("set to missing", v_keep$issues[1]), info = lo)
    expect_equal(v_keep$data[[lo]][1], 0.5, info = lo)
  }
})

test_that("a reliability coefficient keeps its interval-free SE when its interval has no width", {
  # alpha and the ICC: the closed form takes over, as when no interval is reported
  s <- .zs_summary(data.frame(study_id = c("zero", "none"), cronbach_alpha = 0.85,
                              cronbach_alpha_ci_lo = c(0.85, NA), cronbach_alpha_ci_up = c(0.85, NA),
                              n_sample = c(200, 210), n_items = 10), "alpha")
  ref <- es_from_cronbach_alpha(0.85, 200, 10)
  expect_match(s$flags_crude[1], paste0("[INVALID] Zero-width CI for 'cronbach_alpha': ",
    "lower = upper = 0.85 implies SE = 0 (infinite precision), so the interval is set to ",
    "missing and the coefficient kept"), fixed = TRUE)
  expect_equal(c(s$es_crude[1], s$se_crude[1]), c(ref$alpha, ref$alpha_se), tolerance = 1e-12)

  s <- .zs_summary(data.frame(study_id = c("zero", "none"), icc = 0.8, icc_ci_lo = c(0.8, NA),
                              icc_ci_up = c(0.8, NA), n_sample = c(100, 120), n_measurements = 2,
                              icc_type = "consistency"), "icc")
  ref <- es_from_icc(0.8, 100, 2, icc_type = "consistency")
  expect_match(s$flags_crude[1], "Zero-width CI for 'icc'", fixed = TRUE)
  expect_equal(c(s$es_crude[1], s$se_crude[1]), c(ref$icc, ref$icc_se), tolerance = 1e-12)

  # the SEM falls back on its df, as with no interval
  s <- .zs_summary(data.frame(study_id = c("zero", "none"), sem = 2, sem_ci_lo = c(2, NA),
                              sem_ci_up = c(2, NA), n_sample = c(100, 120)), "sem")
  ref <- es_from_sem(sem = 2, n_sample = 100)
  expect_match(s$flags_crude[1], "Zero-width CI for 'sem'", fixed = TRUE)
  expect_equal(c(s$es_crude[1], s$se_crude[1]), c(ref$sem, ref$sem_se), tolerance = 1e-12)
})

test_that("a perfect correlation is named instead of vanishing", {
  # (1 - r^2)^2 / (n - 1) = 0: the routes keep r without a standard error, so the row is
  # unpooled; it carried the Tier-2 "SE is zero" flag before they did
  d <- data.frame(study_id = c("p1", "pm1", "s1", "pb1", "ok"),
                  pearson_r = c(1, -1, NA, NA, 0.3), spearman_r = c(NA, NA, 1, NA, NA),
                  pt_bis_r = c(NA, NA, NA, 1, NA), n_sample = 50)
  s <- .zs_summary(d, "r")
  expect_identical(s$flags_crude[1], paste0("[INVALID] Perfect correlation: 'pearson_r' = 1 ",
    "implies SE = 0 (infinite precision), set to missing. Verify the value - a reported 1.00 ",
    "is usually a rounded 0.99x"))
  expect_match(s$flags_crude[2], "'pearson_r' = -1 implies SE = 0", fixed = TRUE)
  expect_match(s$flags_crude[2], "a reported -1.00 is usually a rounded -0.99x", fixed = TRUE)
  expect_match(s$flags_crude[3], "Perfect correlation: 'spearman_r' = 1", fixed = TRUE)
  expect_match(s$flags_crude[4], "Perfect correlation: 'pt_bis_r' = 1", fixed = TRUE)
  expect_true(all(is.na(s$es_crude[1:4])))
  expect_equal(s$es_crude[5], 0.3)
  expect_equal(s$se_crude[5], (1 - 0.3^2) / sqrt(49), tolerance = 1e-12)
  expect_false(grepl("Perfect correlation", s$flags_crude[5]))

  # a Fisher z is read as its correlation, tanh(z)
  s <- .zs_summary(data.frame(study_id = c("z30", "ok"), fisher_z = c(30, 0.5), n_sample = 50), "z")
  expect_match(s$flags_crude[1], "Perfect correlation: 'fisher_z' = 30 gives r = tanh(z) = 1",
               fixed = TRUE)
  expect_true(is.na(s$es_crude[1]))
  expect_equal(c(s$es_crude[2], s$se_crude[2]), c(0.5, 1 / sqrt(47)), tolerance = 1e-12)
})

test_that("a reliability of exactly 1 is still not called a zero SE, and V40 no longer says it is pooled", {
  # the boundary rows of the 2.1.0 round-2 audit: no zero input, so no new flag either
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(1, 0.9), n_sample = 100, n_items = 10)
  for (sc in c("raw", "hakstian_whalen", "bonett")) {
    s <- .zs_summary(d, "alpha", alpha_to_es = sc)
    expect_true(is.na(s$es_crude[1]), info = sc)
    expect_false(grepl("SE is zero|Zero SE|Zero-width", s$flags_crude[1]), info = sc)
    expect_match(s$flags_crude[1], "= 1 exactly", fixed = TRUE, info = sc)
  }
  s <- .zs_summary(data.frame(study_id = c("a", "b"), omega = c(1, 0.9), n_sample = 100,
                              n_items = 10), "omega", omega_to_es = "raw",
                   omega_se_source = "closed_form")
  expect_false(grepl("SE is zero|Zero SE|Zero-width", s$flags_crude[1]))
  s <- .zs_summary(data.frame(study_id = c("a", "b"), icc = c(1, 0.8), n_sample = 100,
                              n_measurements = 2), "icc")
  expect_false(grepl("SE is zero|Zero SE|Zero-width", s$flags_crude[1]))

  # A zero SE or a zero-width interval beside alpha = 1 gives the route no variance, so
  # the row is dropped: V40 used to call such a row pooled at 1
  for (extra in list(list(cronbach_alpha_se = c(0, NA)),
                     list(cronbach_alpha_ci_lo = c(1, NA), cronbach_alpha_ci_up = c(1, NA)))) {
    s <- .zs_summary(cbind(d, as.data.frame(extra)), "alpha", alpha_to_es = "raw")
    expect_true(is.na(s$es_crude[1]))
    expect_false(grepl("enters the pool at 1", s$flags_crude[1]))
    expect_match(s$flags_crude[1], "drops out of the pool", fixed = TRUE)
    expect_false(grepl("SE is zero", s$flags_crude[1]))
  }
  # a usable reported interval still keeps the boundary row on the raw scale
  s <- .zs_summary(cbind(d, cronbach_alpha_ci_lo = c(0.98, NA), cronbach_alpha_ci_up = c(1, NA)),
                   "alpha", alpha_to_es = "raw")
  expect_match(s$flags_crude[1], "enters the pool at 1", fixed = TRUE)
})

test_that("the Tier-2 zero-SE flag still names the route of a computed zero SE", {
  f <- metaConvert:::.flag_plausibility(es = c(0.5, 0.5), se = c(0, 0.1), measure = "d",
                                        opts = metaConvert:::.default_flag_options(),
                                        n_sample = c(NA, NA),
                                        info_used = c("means_sd", "means_sd"))
  expect_true("[INVALID] SE is zero (from means_sd)" %in% f[[1]])
  expect_false(any(grepl("SE is zero", f[[2]])))
})
