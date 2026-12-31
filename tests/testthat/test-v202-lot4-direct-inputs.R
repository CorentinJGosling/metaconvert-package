# Lot 4 of 2.0.2 (2026-12-04): the reading of the inputs of a direct call of an exported route, with the
# maintainer's answers of 2026-12-04 (audit/2026-11-30-v202/lot4/PLAN.md):
#   1 = A: a numeric input given as text or as a factor stops the call, naming the argument (yC-02);
#   2 = A: inputs of length 0 give a table of 0 rows with the columns of the route (x2);
#   3 = (c): a U further from n_exp x n_nexp / 2 than the z or the p-value of the same test allows is named,
#       the Wilcoxon W of SPSS entered as U (yG-02, V71), and the page says what is not seen;
#   4: the rule of 1 for five psychometric functions.
# The 88 direction flags read as the logical columns are swept in test-sweep-direction.R. convert_df() types its
# columns before the routes and is not changed. Every block fails on b1b4e75 (audit/2026-11-30-v202/lot4/pre_tree).
skip_on_cran()

q4 <- function(e) suppressWarnings(suppressMessages(e))
ns4 <- asNamespace("metaConvert")
routes4 <- sort(grep("^es_from_|^es_variab_", getNamespaceExports(ns4), value = TRUE))
utils4 <- c("compute_sem", "compute_sdc", "es_disattenuate", "reliability_change_score", "alpha_stratified")
# the formals that are not numeric inputs: the direction flags, the options, the labels. A formal added later is
# read as numeric by the sweep below and fails it until it is declared here or reads text as a number.
not_numeric4 <- c(
  "agreement_se", "alpha_se_source", "alpha_to_es", "cor_to_smd", "icc_se_scale", "icc_to_es", "med_to_mean",
  "omega_estimator", "omega_matrix", "omega_se_source", "omega_to_es", "omega_type", "or_to_cor", "or_to_rr",
  "pool_sd", "pre_post_to_smd", "prop_to_es", "reliability_type", "rr_to_or", "sem_df", "sem_to_es", "smd_denom",
  "smd_to_cor", "smd_var", "table_2x2_to_cor", "unit_type", "user_es_target_measure_crude",
  "user_es_target_measure_adj", "yates_chisq", "mann_whitney_pval_exact", "mann_whitney_pval_change_exact",
  "measure", "max_asymmetry", "level", "missing_as_zero",
  "alpha_type", "icc_type", "cohen_d_change_type", "paired_d_type", "sem_basis", "sdc_level", "ci_level",
  "user_es_measure_crude", "user_es_measure_adj", "user_es_original_measure_crude", "user_es_original_measure_adj")

test_that("lot 4, yC-02: every numeric input of every exported route given as text or as a factor stops the call", {
  problems <- character(0)
  n_inputs <- 0L
  for (fn in c(routes4, utils4)) {
    f <- get(fn, envir = ns4)
    fm <- setdiff(names(formals(f)), "...")
    num <- fm[!grepl("^reverse_", fm) & !fm %in% not_numeric4]
    for (a in num) {
      n_inputs <- n_inputs + 1L
      for (kind in c("text", "factor")) {
        arg <- list(if (kind == "text") "2.5" else factor("2.5"))
        names(arg) <- a
        msg <- tryCatch({ q4(do.call(f, arg)); "no error" }, error = function(e) conditionMessage(e))
        want <- sprintf("%s(): the '%s' argument must be numeric, and it was given as %s ('2.5').", fn, a,
                        if (kind == "text") "text" else "a factor")
        if (!identical(msg, want)) problems <- c(problems, sprintf("%s(%s) as %s: %s", fn, a, kind, msg))
      }
    }
  }
  expect_gt(n_inputs, 600)
  expect_identical(problems, character(0))
  # the declared non-numeric formals all exist (no stale name)
  all_fm <- unique(unlist(lapply(c(routes4, utils4), function(fn) names(formals(get(fn, envir = ns4))))))
  expect_identical(setdiff(not_numeric4, all_fm), character(0))
})

test_that("lot 4, yC-02: the cards of the plan stop where they gave another value or none", {
  # a factor was read by the code of its level: d = 1 for a factor "0.5"
  expect_error(es_from_cohen_d(cohen_d = factor("0.5"), n_exp = 40, n_nexp = 60),
               "es_from_cohen_d(): the 'cohen_d' argument must be numeric, and it was given as a factor ('0.5').",
               fixed = TRUE)
  # a rate in text was not read and the route took the rate of the sample (NNT -28.6 for -35.7)
  expect_error(es_from_cases_time(n_cases_exp = 16, n_cases_nexp = 15, time_exp = 100, time_nexp = 120,
                                  baseline_rate = ".1"),
               "the 'baseline_rate' argument must be numeric, and it was given as text ('.1')", fixed = TRUE)
  expect_error(es_from_sem(sem = factor("3"), n_sample = 100), "the 'sem' argument must be numeric", fixed = TRUE)
  expect_error(compute_sem(sd = factor("10"), icc = 0.85, n_sample = 100),
               "compute_sem(): the 'sd' argument must be numeric, and it was given as a factor ('10').", fixed = TRUE)
  expect_error(es_disattenuate(r = "0.3", reliability_x = 0.8, reliability_y = 0.9, n_sample = 100),
               "es_disattenuate(): the 'r' argument must be numeric", fixed = TRUE)
  # numbers, integers and a logical NA go on as before
  a <- es_from_cohen_d(cohen_d = 0.5, n_exp = 40L, n_nexp = 60L)
  expect_equal(a$d, 0.5)
  b <- q4(es_from_cohen_d(cohen_d = c(0.5, NA), n_exp = 40, n_nexp = 60))
  expect_equal(nrow(b), 2L)
  # convert_df() types its columns before the routes: a statistic stored as text is read as a number there
  x <- data.frame(study_id = "a", n_exp = 40, n_nexp = 60, student_t = "2.5", stringsAsFactors = FALSE)
  s <- q4(summary(convert_df(x, measure = "d", verbose = FALSE)))
  expect_equal(s$es_crude, es_from_student_t(student_t = 2.5, n_exp = 40, n_nexp = 60)$d, tolerance = 1e-12)
})

test_that("lot 4, x2: inputs of length 0 give a table of 0 rows with the columns of the route", {
  src <- readLines(test_path("test-sweep-direction.R"))
  end <- grep("^test_that", src)[1] - 1
  eval(parse(text = src[grep("^q <- ", src):end]))
  V4 <- c(V, list(cronbach_alpha = .85, n_items = 10, icc = .8, n_measurements = 2, omega = .85, omega_se = .02,
                  sem = 3, sdc = 8, sd_diff = 4, scale_sd = 10, reliability = .85))
  envs <- list(.mcv_notices, .icc_notices, .or_rr_fit_env, .linreg_stat_env)
  before <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  problems <- character(0)
  n_routes <- 0L
  for (fn in routes4) {
    f <- get(fn, envir = ns4)
    fm <- names(formals(f))
    a <- V4[intersect(names(V4), fm)]
    if (!length(a)) next
    full <- tryCatch(q4(as.data.frame(do.call(f, a))), error = function(e) NULL)
    if (is.null(full)) { problems <- c(problems, paste(fn, "full row")); next }
    n_routes <- n_routes + 1L
    a0 <- lapply(names(a), function(k) {
      v <- a[[k]]
      if (is.numeric(v) && !grepl("^reverse_", k) && !k %in% not_numeric4) v[0] else v
    })
    names(a0) <- names(a)
    z <- tryCatch(do.call(f, a0), error = function(e) conditionMessage(e))
    if (is.character(z)) { problems <- c(problems, paste(fn, z)); next }
    if (nrow(z) != 0L || !identical(names(z), names(full))) problems <- c(problems, paste(fn, "columns or rows"))
  }
  after <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  expect_identical(problems, character(0))
  expect_gt(n_routes, 110)
  # the session is left as it was (the table of 0 rows is built by a silent call)
  expect_identical(after, before)
  # an input of length 0 beside one of length 2 stays the recycling error
  expect_error(es_from_student_t(student_t = numeric(0), n_exp = c(20, 30), n_nexp = 30), "the length of")
})

test_that("lot 4, yG-02 (V71): a U further from n_exp n_nexp / 2 than the z or the p-value of the same test", {
  f71 <- function(x) q4(summary(convert_df(x, measure = "g", verbose = FALSE), flags = TRUE))$flags_crude
  # the card of yG-02: 20 and 20, the U of the exposed group 120 (p = 0.031); SPSS's W of the non-exposed group,
  # the one with the lower ranks, is 120 + 210 = 330, below 400 (V69 does not see it)
  # (W_bound: "p < 0.05" entered as 0.05, a bound, which read as exact would name the row; U_near: 0.28 SD of U
  # beyond what the p-value allows, under the margin of 0.5)
  x <- data.frame(study_id = c("W_p", "U_p", "W_z", "U_z", "W_bound", "W_alone", "U_near"), n_exp = 20, n_nexp = 20,
                  mann_whitney_u = c(330, 120, 330, 120, 330, 330, 109),
                  mann_whitney_pval = c(.031, .031, NA, NA, .05, NA, .031),
                  mann_whitney_z = c(NA, NA, -2.16, -2.16, NA, NA, NA))
  f <- f71(x)
  expect_match(f[1], paste0("[UNUSUAL] 'mann_whitney_u' = 330 is further from n_exp x n_nexp / 2 = 200 than ",
                            "'mann_whitney_pval' = 0.031 allows: |z| = 3.52 from the U, 2.16 from the other ",
                            "statistic. A Wilcoxon W of SPSS (the sum of the ranks of one group) entered as U gives ",
                            "such a gap: U = W - n (n + 1) / 2, n the size of the group whose ranks are summed"),
               fixed = TRUE)
  expect_match(f[3], "'mann_whitney_u' = 330 is further from n_exp x n_nexp / 2 = 200 than 'mann_whitney_z' = -2.16",
               fixed = TRUE)
  # the correct U, a p-value printed as a bound, and a W entered alone: silent
  for (k in c(2, 4, 5, 6, 7)) expect_false(grepl("is further from n_exp x n_nexp / 2", f[k], fixed = TRUE))
  # the U of the changes is read the same way
  xc <- data.frame(study_id = "c", n_exp = 20, n_nexp = 20, mann_whitney_u_change = 330,
                   mann_whitney_pval_change = .031)
  expect_match(f71(xc), "'mann_whitney_u_change' = 330 is further from n_exp x n_nexp / 2 = 200 than 'mann_whitney_pval_change' = 0.031",
               fixed = TRUE)
  # ties and the continuity correction make the printed |z| larger: a tie-corrected z beside its U stays silent
  xt <- data.frame(study_id = "t", n_exp = 30, n_nexp = 30, mann_whitney_u = 300, mann_whitney_z = -2.60)
  expect_false(grepl("is further from", f71(xt), fixed = TRUE))
  # the page says what the check does not see
  # (read from the sources: an installed package has no man/ folder)
  rd_path <- system.file("man", "es_from_mann_whitney_u.Rd", package = "metaConvert")
  skip_if_not(nzchar(rd_path), "man/ is not available on an installed package")
  page <- paste(readLines(rd_path, warn = FALSE), collapse = " ")
  expect_match(page, "entered alone gives a wrong effect size, without a note", fixed = TRUE)
})
