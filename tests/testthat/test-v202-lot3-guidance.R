# Lot 3 of 2.0.2 (2026-12-02): the guidance and the records of the inputs that give no estimate.
# Seven points of the list of 2.0.2 (audit/2026-11-16-audit-large/BACKLOG_2.0.2.md), the plan in
# audit/2026-11-30-v202/lot3/PLAN.md, the maintainer's answers of 2026-12-02 (1: every advice
# "only add" replayed; 2: a line cor_out_of_range of the record, with its note; 3: V16 by the
# values whose calculation reads the SD of the group). Every block fails on the tree before the
# lot (audit/2026-11-30-v202/lot3/pre_tree, dev/2.0.2 3467dc4).
skip_on_cran()

.l3_run <- function(d, measure, ...) {
  r <- suppressWarnings(suppressMessages(convert_df(d, measure = measure, ...)))
  s <- suppressWarnings(suppressMessages(summary(r, flags = TRUE, guidance = TRUE)))
  list(res = r, s = s)
}

test_that("aB-03: an advice 'only add' whose route, completed, gives nothing is withdrawn and its cause said", {
  # a group of 2 entered, the other size missing, under g: each group of a change is corrected by
  # J(n - 1), which does not exist at one degree of freedom, whatever n_exp is added
  d <- data.frame(study_id = c("se", "ci"), n_nexp = 2, mean_change_exp = -6, mean_change_nexp = -2,
                  mean_change_se_exp = c(8 / sqrt(30), NA), mean_change_se_nexp = c(7 / sqrt(2), NA),
                  mean_change_ci_lo_exp = c(NA, -9), mean_change_ci_up_exp = c(NA, -3),
                  mean_change_ci_lo_nexp = c(NA, -65), mean_change_ci_up_nexp = c(NA, 61))
  o <- .l3_run(d, "g")
  gd <- o$s$es_guidance_crude
  expect_true(all(is.na(o$s$es_crude)))
  expect_false(any(grepl("only add 'n_exp'", gd, fixed = TRUE)))
  expect_true(grepl("Mean change + SEs of two groups gives no effect size even with 'n_exp' added", gd[1], fixed = TRUE))
  expect_true(grepl("Mean change + CIs of two groups gives no effect size even with 'n_exp' added", gd[2], fixed = TRUE))
  expect_true(all(grepl("with 'n_nexp' = 2 under measure = 'g': each group is corrected by Hedges' J(n - 1)", gd, fixed = TRUE)))
  # the size the replay built is not cited as a group of 2
  expect_false(any(grepl("exposed group of 2", gd, fixed = TRUE)))
  # the sister advices that read the same group of 2 are replayed too, and withdrawn
  expect_false(grepl("Mean change + SDs of two groups: add", gd[1], fixed = TRUE))
  # a group of 2 the row gives through n_sample and the other group is cited by those columns
  d5 <- data.frame(study_id = "s", mean_change_exp = -6, mean_change_nexp = -2, mean_change_sd_exp = 8,
                   mean_change_sd_nexp = 7, n_nexp = 30, n_sample = 32)
  g5 <- .l3_run(d5, "g")$s$es_guidance_crude[1]
  expect_true(grepl("with 'n_sample' = 32 and 'n_nexp' = 30 (an exposed group of 2) under measure = 'g'", g5, fixed = TRUE))
  # followed, the advice would have given nothing: the same cause on the completed row
  d2 <- d; d2$n_exp <- 30
  o2 <- .l3_run(d2, "g")
  expect_true(all(is.na(o2$s$es_crude)))
  expect_true(all(grepl("J(n - 1)", o2$s$es_guidance_crude, fixed = TRUE)))
  # an advice that works is kept: the same rows under d (no J), and a single-group route under gw
  # beside a non-exposed group of 2, which it does not read (the replay builds no group of 2 from it)
  o3 <- .l3_run(d, "d")
  expect_true(all(grepl("only add 'n_exp'", o3$s$es_guidance_crude, fixed = TRUE)))
  sg <- data.frame(study_id = "sg", n_nexp = 2, mean_change_exp = -6, mean_change_se_exp = 1.2)
  o4 <- .l3_run(sg, "gw")
  expect_true(grepl("only add 'n_exp'", o4$s$es_guidance_crude[1], fixed = TRUE))
  sg$n_exp <- 30
  expect_true(is.finite(.l3_run(sg, "gw")$s$es_crude[1]))
})

test_that("aB-04: a user value under z marks no note of the session that it does not show", {
  ns <- asNamespace("metaConvert")
  e <- get(".mcv_notices", envir = ns)
  saved <- as.list(e, all.names = TRUE)
  on.exit({
    rm(list = ls(e, all.names = TRUE), envir = e)
    for (nm in names(saved)) assign(nm, saved[[nm]], envir = e)
  }, add = TRUE)
  rm(list = ls(e, all.names = TRUE), envir = e)
  shown <- function(d, measure) {
    m <- character(0)
    withCallingHandlers(suppressWarnings(convert_df(d, measure = measure)),
                        message = function(x) { m <<- c(m, conditionMessage(x)); invokeRestart("muffleMessage") })
    m
  }
  # an adjusted g without cov_outcome_r under z, whose d has a biserial correlation above 1
  m1 <- shown(data.frame(study_id = "a", user_es_adj = 2.2, user_es_original_measure_adj = "g",
                         n_exp = 5, n_nexp = 5, n_cov_ancova = 2), "z")
  expect_false(isTRUE(get0("viechtbauer_biserial_out_of_range", envir = e)) && !any(grepl("biserial", m1)))
  # the note is shown on the next run that meets such a d
  m2 <- shown(data.frame(study_id = "b", cohen_d = 3, n_exp = 10, n_nexp = 10), "z")
  expect_true(any(grepl("biserial", m2)))
})

test_that("Q-R2-1: a native d under z whose biserial correlation exceeds 1 has a line of the record and a note", {
  d <- data.frame(study_id = "a", cohen_d_adj = 2.5, n_exp = 5, n_nexp = 5, n_cov_ancova = 2)
  # without cov_outcome_r: the advice to add it is withdrawn, the cause is said
  o <- .l3_run(d, "z")
  gd <- o$s$es_guidance_adjusted[1]
  expect_false(grepl("only add 'cov_outcome_r'", gd, fixed = TRUE))
  expect_true(grepl("even with 'cov_outcome_r' added", gd, fixed = TRUE))
  expect_true(grepl("biserial correlation outside -1 to 1, which has no Fisher's z", gd, fixed = TRUE))
  # with it: the record names the cause, and the row carries the note
  d$cov_outcome_r <- 0.5
  o2 <- .l3_run(d, "z")
  ne <- attr(o2$res, "no_estimate")
  expect_true(any(ne$cause == "cor_out_of_range" & ne$method == "cohen_d_adj"))
  expect_true(grepl("[INFO] Under measure = 'z' with 'n_exp' = 5 and 'n_nexp' = 5, the standardized mean difference",
                    attr(o2$res, "input_validation")[1], fixed = TRUE))
  expect_false(grepl("for a reason the input checks do not name", o2$s$es_guidance_adjusted[1], fixed = TRUE))
  # a statistic of a group of 2 on one degree of freedom (the rows convert_df()'s notice alone named)
  ci <- data.frame(study_id = "c", n_exp = 2, n_nexp = 60, mean_change_exp = 2, mean_change_nexp = .5,
                   mean_change_ci_lo_exp = 1.05, mean_change_ci_up_exp = 2.95,
                   mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27)
  o3 <- .l3_run(ci, "z")
  expect_true(any(attr(o3$res, "no_estimate")$cause == "cor_out_of_range"))
  # the cause is the value, not the sizes it cites: the advices that read those sizes stay (fC-03,
  # whose row this is: replayed on that row with its correlations, the advice of the SEs was withdrawn)
  o4 <- .l3_run(transform(ci, r_pre_post_exp = .6, r_pre_post_nexp = .6), "z")
  expect_true(grepl("Under measure = 'z' with 'n_exp' = 2 and 'n_nexp' = 60", o4$s$es_guidance_crude, fixed = TRUE))
  expect_true(grepl("add 'mean_change_se_exp' + 'mean_change_se_nexp'", o4$s$es_guidance_crude, fixed = TRUE))
  # under d the same row has its estimate, and under r no line is written
  expect_true(is.finite(.l3_run(d, "d")$s$es_adjusted[1]))
  expect_false(any(attr(.l3_run(d, "r")$res, "no_estimate")$cause %in% "cor_out_of_range"))
  # a correlation of exactly -1 or 1 (the tetrachoric correlation of a table with an empty cell, here
  # rebuilt from a phi) is no biserial correlation beyond 1
  ph <- data.frame(study_id = "p", phi = -sqrt(1 / 3), n_exp = 10, n_nexp = 10, n_cases = 5, n_controls = 15)
  expect_false(any(attr(.l3_run(ph, "z")$res, "no_estimate")$cause %in% "cor_out_of_range"))
})

test_that("yG-07: a route the record names is not offered, and a t of 0 under md is not told to add mean changes", {
  # (a) a t of the changes whose sign contradicts the mean changes, without group sizes
  d <- data.frame(study_id = "a", student_t_change = -2.3, mean_change_exp = 4.1, mean_change_nexp = 0)
  for (m in c("d", "md")) {
    gd <- .l3_run(d, m)$s$es_guidance_crude[1]
    expect_false(grepl("Two-group t of the mean changes [complete input]: only add", gd, fixed = TRUE))
    expect_true(grepl("Two-group t of the mean changes gives no effect size. Sign of 'student_t_change' (-2.3)",
                      gd, fixed = TRUE))
  }
  dd <- data.frame(study_id = "a", cohen_d_change = -0.5, cohen_d_change_type = "change_score",
                   mean_change_exp = 4.1, mean_change_nexp = 0)
  gd <- .l3_run(dd, "d")$s$es_guidance_crude[1]
  expect_false(grepl("only add 'n_exp' + 'n_nexp'", gd, fixed = TRUE))
  expect_true(grepl("Sign of 'cohen_d_change' (-0.5) disagrees", gd, fixed = TRUE))
  # (b) a t of 0 under md without the mean changes: their difference has no standard error
  d0 <- data.frame(study_id = "b", student_t_change = 0, n_exp = 30, n_nexp = 30)
  gd0 <- .l3_run(d0, "md")$s$es_guidance_crude[1]
  expect_false(grepl("only add 'mean_change_exp'", gd0, fixed = TRUE))
  expect_true(grepl("even with 'mean_change_exp' and 'mean_change_nexp' added", gd0, fixed = TRUE))
  expect_true(grepl("a statistic of exactly no difference", gd0, fixed = TRUE))
  # the mean changes the replay built are not cited
  expect_false(grepl("'mean_change_exp' =", gd0, fixed = TRUE))
})

test_that("yE-01: an [UNUSUAL] that keeps the data is no cause, and V24 cites the quantiles of its group", {
  cc <- metaConvert:::.guidance_complete_cause
  cols <- c("min_exp", "q1_exp", "med_exp", "q3_exp", "max_exp", "n_exp")
  v68 <- "[UNUSUAL] Range/IQR ratio implausible: ('max_exp' - 'min_exp') / ('q3_exp' - 'q1_exp') = 44.20 (expected ~2.4 for n = 12, accepted up to 25.04). Possible misplaced decimal in the minimum or the maximum, or a very skewed score"
  expect_true(is.na(cc(cols, v68)))
  # the two facts of the input written for this, kept
  v16 <- "[UNUSUAL] n_exp = 1: a group of a single participant - verify the group size"
  expect_identical(cc(cols, v16), v16)
  pr <- "[UNUSUAL] Proportion not achievable for any integer count: 'prop_cases_nexp' = 0.25 with n_nexp = 2 (nearest achievable: 1/2 = 0.5). x"
  expect_identical(cc("prop_cases_nexp", pr), pr)
  v24 <- "[INVALID] Non-monotonic quantile summary for 'exp' (need min<=Q1<=median<=Q3<=max): Q3 (50) < median (70)"
  expect_identical(cc(cols, c(v68, v24)), v24)
  # the cards: five numbers with a maximum of 390 under z; quantiles out of order kept under
  # correct_inputs = FALSE, under md and g
  dA <- data.frame(study_id = "A", n_exp = 12, n_nexp = 40,
                   min_exp = 89, q1_exp = 90, med_exp = 91, q3_exp = 92, max_exp = 390,
                   min_nexp = 30, q1_nexp = 40, med_nexp = 41, q3_nexp = 42, max_nexp = 50)
  gA <- .l3_run(dA, "z")$s$es_guidance_crude[1]
  expect_false(grepl("Range/IQR", gA, fixed = TRUE))
  expect_true(grepl("biserial correlation outside -1 to 1", gA, fixed = TRUE))
  dB <- data.frame(study_id = "B", n_exp = 12, n_nexp = 40,
                   min_exp = 1, q1_exp = 9, med_exp = 10, q3_exp = 11, max_exp = 89.4,
                   min_nexp = 30, q1_nexp = 40, med_nexp = 70, q3_nexp = 50, max_nexp = 62)
  for (m in c("md", "g")) {
    gB <- .l3_run(dB, m, correct_inputs = FALSE)$s$es_guidance_crude[1]
    expect_false(grepl("Range/IQR", gB, fixed = TRUE))
    expect_true(grepl("Non-monotonic quantile summary for 'nexp'", gB, fixed = TRUE))
  }
})

test_that("yD-01: the record reads why the route gives the mean difference no standard error", {
  w <- function(...) suppressWarnings(es_from_student_t_change(...))
  expect_identical(attr(w(student_t_change = 0, n_exp = 1.5, n_nexp = 30, mean_change_exp = -6.1,
                          mean_change_nexp = -2.4), "md_no_se"), "t0")
  expect_identical(attr(w(student_t_change = 2, n_exp = 30, n_nexp = 30, mean_change_exp = 1,
                          mean_change_nexp = 1), "md_no_se"), "diff0")
  expect_identical(attr(w(student_t_change = 2, n_exp = 1.5, n_nexp = 30, mean_change_exp = 3,
                          mean_change_nexp = 1), "md_no_se"), "small_n")
  expect_identical(attr(w(student_t_change = 2, n_exp = 30, n_nexp = 30, mean_change_exp = 3,
                          mean_change_nexp = 1), "md_no_se"), NA_character_)
  # a t of 0 beside a group size between 1 and 2: the cause holds whatever the size
  d <- data.frame(study_id = "a", student_t_change = 0, n_exp = 1.5, n_nexp = 30,
                  mean_change_exp = -6.1, mean_change_nexp = -2.4)
  o <- .l3_run(d, "md")
  expect_identical(attr(o$res, "no_estimate")$cause, "change_t_no_md_se")
  expect_false(grepl("for a reason the input checks do not name", o$s$es_guidance_crude[1], fixed = TRUE))
  # a difference of 0 is said as such, on a d of the changes too
  d2 <- data.frame(study_id = "b", cohen_d_change = 0.4, cohen_d_change_type = "change_score",
                   n_exp = 30, n_nexp = 30, mean_change_exp = 1, mean_change_nexp = 1)
  ne2 <- attr(.l3_run(d2, "md")$res, "no_estimate")
  expect_true(any(grepl("a difference of 0 between the two mean changes", ne2$note, fixed = TRUE)))
})

test_that("yG-04: V16 writes the SD sentence only beside a value whose calculation reads the SD of the group", {
  iv <- function(d) attr(suppressWarnings(suppressMessages(convert_df(d, measure = "d"))), "input_validation")[1]
  base <- list(study_id = "a", n_exp = 1, n_nexp = 30)
  unusual <- "[UNUSUAL] n_exp = 1: a group of a single participant"
  invalid <- "[INVALID] n_exp = 1: the SD of a single participant"
  rows <- list(
    "z + medians" = c(base, mann_whitney_z = 1.2, med_exp = 10, med_nexp = 8),
    "t + means without SD" = c(base, student_t = 1.2, mean_exp = 10, mean_nexp = 8),
    "z + mean_age_exp" = c(base, mann_whitney_z = 1.2, mean_age_exp = 40))
  for (nm in names(rows)) {
    v <- iv(as.data.frame(rows[[nm]]))
    expect_true(grepl(unusual, v, fixed = TRUE), info = nm)
    expect_false(grepl(invalid, v, fixed = TRUE), info = nm)
  }
  # a dispersion or a paired statistic of the group keeps the [INVALID]
  keep <- list(
    "means + SDs" = c(base, mean_exp = 10, mean_nexp = 8, mean_sd_exp = 2, mean_sd_nexp = 2),
    "quartiles" = c(base, med_exp = 10, q1_exp = 9, q3_exp = 11, med_nexp = 8, q1_nexp = 7, q3_nexp = 9),
    "paired t" = c(base, paired_t_exp = 2.1, paired_t_nexp = 1.1),
    "change p-value" = c(base, mean_change_exp = 1, mean_change_nexp = .5, mean_change_pval_exp = .2,
                         mean_change_pval_nexp = .3))
  for (nm in names(keep)) {
    expect_true(grepl(invalid, iv(as.data.frame(keep[[nm]])), fixed = TRUE), info = nm)
  }
})
