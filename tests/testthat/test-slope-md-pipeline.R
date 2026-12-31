# The difference in slope (slope_md) through convert_df(), the flags, the guidance, the sheets and
# pool_arms() (2026-12-31). The numbers themselves: test-slope-md.R.

.sp_q <- function(expr) suppressWarnings(suppressMessages(expr))
.sp_run <- function(d, m = "g", ...) {
  .sp_q(summary(convert_df(d, measure = m, verbose = FALSE, ...), flags = TRUE, guidance = TRUE, digits = 8))
}
.sp_num <- function(v) suppressWarnings(as.numeric(as.character(v)))
.sp_cols <- c("slope_md", "slope_md_se", "slope_md_ci_lo", "slope_md_ci_up", "slope_md_t", "slope_md_pval",
              "slope_duration")
# a trial of the test-slope-md.R file, with cells changed
.sp_row <- function(...) {
  a <- data.frame(study_id = "a", slope_md = 1.43, slope_md_se = .22, slope_duration = 3, mean_pre_sd_exp = 3.5,
                  mean_pre_sd_nexp = 4.8, n_exp = 25, n_nexp = 25)
  z <- list(...); for (k in names(z)) a[[k]] <- z[[k]]
  a
}

# rows given as lists of changed cells, converted together
.sp_many <- function(cells, m = "g") {
  r <- lapply(cells, function(z) do.call(.sp_row, z))
  cols <- unique(unlist(lapply(r, names)))
  d <- do.call(rbind, lapply(seq_along(r), function(k) {
    b <- r[[k]]; b[setdiff(cols, names(b))] <- NA; b$study_id <- paste0("s", k)
    b[cols]
  }))
  s <- .sp_run(d, m)
  expect_identical(nrow(s), length(cells))
  s
}

test_that("convert_df() gives what the functions give, under each measure of a slope, without a flag", {
  d <- data.frame(study_id = c("a", "b", "c", "d1", "d2"), slope_md = c(1.43, 2.36, .10, .36, .98),
                  slope_md_se = c(.22, .38, NA, NA, NA), slope_md_ci_lo = c(NA, NA, -.03, NA, NA),
                  slope_md_ci_up = c(NA, NA, .23, NA, NA), slope_md_pval = c(NA, NA, NA, .02, .009),
                  slope_duration = c(3, 3, 36, 3, 3), mean_pre_sd_exp = c(3.5, 4.2, 7.7, 10.46, 10.47),
                  mean_pre_sd_nexp = c(4.8, 5.8, 5.8, 10.46, 10.47), n_exp = c(25, 25, 36, 60, 60),
                  n_nexp = c(25, 25, 36, 60, 60))
  f <- rbind(with(d[1:2, ], es_from_slope_md_se(slope_md, slope_md_se, slope_duration, mean_pre_sd_exp, mean_pre_sd_nexp, n_exp, n_nexp)),
             with(d[3, ], es_from_slope_md_ci(slope_md, slope_md_ci_lo, slope_md_ci_up, slope_duration, mean_pre_sd_exp, mean_pre_sd_nexp, n_exp, n_nexp)),
             with(d[4:5, ], es_from_slope_md_pval(slope_md, slope_md_pval, slope_duration, mean_pre_sd_exp, mean_pre_sd_nexp, n_exp, n_nexp)))
  for (m in c("d", "g", "md", "logor", "r", "z")) {
    s <- .sp_run(d, m)
    expect_identical(as.character(s$info_used_crude), c("slope_md_se", "slope_md_se", "slope_md_ci", "slope_md_pval", "slope_md_pval"), info = m)
    expect_equal(.sp_num(s$es_crude), f[[m]], tolerance = 1e-6, info = m)
    expect_equal(.sp_num(s$se_crude), f[[paste0(m, "_se")]], tolerance = 1e-6, info = m)
    expect_equal(.sp_num(s$es_ci_lo_crude), f[[paste0(m, "_ci_lo")]], tolerance = 1e-6, info = m)
    expect_equal(.sp_num(s$es_ci_up_crude), f[[paste0(m, "_ci_up")]], tolerance = 1e-6, info = m)
    expect_false(any(nzchar(s$flags_crude) & !is.na(s$flags_crude)), info = m)
    expect_true(all(is.na(.sp_num(s$es_adjusted))), info = m)
  }
  for (m in c("rr", "rd", "nnt", "irr", "logvr", "dw", "mdw")) expect_true(all(is.na(.sp_num(.sp_run(d, m)$es_crude))), info = m)
  # no correlation is read: the default one is not announced
  expect_false(any(grepl("r_pre_post", testthat::capture_messages(suppressWarnings(convert_df(d, measure = "g"))))))
  # the t, the direction and the baseline SD given by an SE or a CI of the baseline mean
  h <- qt(.975, 24) * 4.8 / 5
  v <- .sp_num(.sp_many(list(
    list(), list(slope_md_se = NA_real_, slope_md_t = 6.5), list(reverse_slope_md = TRUE),
    list(mean_pre_sd_exp = NA_real_, mean_pre_se_exp = 3.5 / 5),
    list(mean_pre_sd_nexp = NA_real_, mean_pre_ci_lo_nexp = 20 - h, mean_pre_ci_up_nexp = 20 + h)))$es_crude)
  expect_equal(v, v[1] * c(1, 1, -1, 1, 1), tolerance = 1e-6)
})

test_that("a slope comes after every other method, and a sensitivity analysis can leave it out", {
  sl <- .sp_row()
  rows <- list(
    data.frame(mean_exp = 12, mean_nexp = 10, mean_sd_exp = 4, mean_sd_nexp = 4),
    data.frame(mean_change_exp = 5, mean_change_nexp = 2, mean_change_sd_exp = 4, mean_change_sd_nexp = 4),
    data.frame(md_change = 4, md_change_se = 1.2), data.frame(student_t_change = 2.2),
    data.frame(mann_whitney_z = 2.1), data.frame(mann_whitney_pval_change = .03),
    data.frame(ancova_md = 3, ancova_md_se = 1.2, cov_outcome_r = .5, n_cov_ancova = 1),
    data.frame(user_es_original_measure_adj = "g", user_es_adj = .5, user_se_adj = .3),
    data.frame(user_es_original_measure_crude = "g", user_es_crude = .5, user_se_crude = .3))
  cols <- unique(c(names(sl), unlist(lapply(rows, names))))
  dat <- do.call(rbind, lapply(seq_along(rows), function(k) {
    b <- cbind(sl, rows[[k]]); b[setdiff(cols, names(b))] <- NA; b$study_id <- paste0("s", k)
    b[cols]
  }))
  no <- dat; no[c("slope_md", "slope_md_se", "slope_duration")] <- NULL
  for (es in c("auto", "minimum", "maximum")) {
    a1 <- .sp_run(dat, "g", split_adjusted = FALSE, es_selected = es)
    a0 <- .sp_run(no, "g", split_adjusted = FALSE, es_selected = es)
    expect_false(anyNA(.sp_num(a0$es)))
    expect_identical(as.character(a1$info_used), as.character(a0$info_used), info = es)
    expect_equal(.sp_num(a1$es), .sp_num(a0$es), info = es)
  }
  for (m in c("d", "g", "md", "or", "r", "z", "rr")) {
    o <- vapply(.sp_q(convert_df(sl, measure = m, verbose = FALSE)), function(z) as.character(unique(z$info_used)[1]), "")
    k <- match(c("slope_md_se", "slope_md_ci", "slope_md_t", "slope_md_pval"), o)
    expect_identical(k, k[1] + 0:3, info = m)
    # after the ordered categories; only the routes that never give the measure come behind
    if (m != "rr") {
      expect_identical(unname(o[k[1] - 1L]), "ordinal_counts", info = m)
      expect_true(all(grepl("^(rr|rd|cases_time|variability)", o[-seq_len(k[4])])), info = paste(m, paste(o[-seq_len(k[4])], collapse = " ")))
    }
  }
  h <- .sp_run(cbind(sl, rows[[1]]), "g", es_selected = "hierarchy", hierarchy = "slope_md_se > means_sd")
  expect_identical(as.character(h$info_used_crude), "slope_md_se")
})

test_that("the flags name the cell that is missing, and no effect comes from the test alone", {
  s <- .sp_many(list(
    list(slope_duration = NA_real_), list(mean_pre_sd_exp = NA_real_),
    list(mean_pre_sd_exp = NA_real_, mean_pre_sd_nexp = NA_real_, slope_duration = NA_real_),
    list(n_nexp = NA_real_), list(slope_md_se = NA_real_),
    list(slope_md = NA_real_, slope_md_se = NA_real_, slope_md_t = 6.5),
    list(slope_duration = 0), list(slope_duration = -3), list(mean_pre_sd_nexp = NA_real_)))
  f <- s$flags_crude
  expect_true(all(is.na(.sp_num(s$es_crude))))
  expect_match(f[1], "[INFO] 'slope_md' gives no effect size: 'slope_duration' is missing", fixed = TRUE)
  expect_match(f[2], "gives no effect size: 'mean_pre_sd_exp' is missing", fixed = TRUE)
  expect_match(f[3], "'slope_duration', 'mean_pre_sd_exp' and 'mean_pre_sd_nexp' are missing", fixed = TRUE)
  expect_match(f[4], "'n_nexp' is missing", fixed = TRUE)
  expect_match(f[5], "its dispersion ('slope_md_se', its CI, 'slope_md_t' or 'slope_md_pval') is missing", fixed = TRUE)
  expect_match(f[6], "[INFO] 'slope_md' is missing: 'slope_md_t' alone gives no effect size", fixed = TRUE)
  for (k in 7:8) {
    expect_match(f[k], "[INVALID] Out-of-range length of the period of the slope: 'slope_duration'", fixed = TRUE)
    expect_false(grepl("is missing", f[k]))
  }
  # the guidance names the same cell
  expect_match(s$es_guidance_crude[1], "only add 'slope_duration'", fixed = TRUE)
  expect_match(s$es_guidance_crude[9], "only add 'mean_pre_sd_nexp'", fixed = TRUE)
  # the mean difference needs neither the SDs nor the group sizes
  s <- .sp_run(.sp_row(mean_pre_sd_exp = NA_real_, mean_pre_sd_nexp = NA_real_), "md")
  expect_equal(c(.sp_num(s$es_crude), .sp_num(s$se_crude)), c(4.29, .66), tolerance = 1e-6)
  expect_false(grepl("missing", s$flags_crude))
})

test_that("a duration that does not fit the means of the row is flagged, a right one is not", {
  pp <- function(dur) list(slope_duration = dur, mean_pre_exp = 20, mean_exp = 30.4, mean_pre_nexp = 20, mean_nexp = 26)
  ch <- function(dur, me = 10.4) list(slope_duration = dur, mean_change_exp = me, mean_change_nexp = 6)
  # 1.43 x 3 = 4.29 for a difference of the changes of 4.4; the mean changes are read when there are
  # no pre/post means; one group's means only give nothing to read
  f <- .sp_many(list(pp(3), pp(36), pp(12), pp(1), ch(3), ch(36), ch(3, 1.6),
                     list(slope_duration = 36, mean_pre_exp = 20, mean_exp = 30.4)))$flags_crude
  expect_identical(grepl("does not fit the difference of the changes", f), c(FALSE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE))
  expect_match(f[2], "'slope_md' x 'slope_duration' = 1.43 x 36 = 51.48 does not fit the difference of the changes of the pre/post means, 4.4, which this slope reaches in 3.1 units of time", fixed = TRUE)
  expect_match(f[6], "'mean_change_exp' - 'mean_change_nexp', 4.4", fixed = TRUE)
  expect_match(f[7], "the two have opposite signs", fixed = TRUE)
})

test_that("a slope typed as a whole change, a t of the other sign and two dispersions that differ are flagged", {
  z <- .36 / .1547
  s <- .sp_many(list(
    list(md_change = 1.43, md_change_se = .22), list(md_change = 1.43, md_change_se = .22, slope_duration = 1),
    list(md_change = 4.29, md_change_se = .66), list(slope_md_t = -6.5), list(slope_md_pval = .04),
    list(slope_md_ci_lo = 1.21, slope_md_ci_up = 1.65), list(slope_md_t = 6.46), list(slope_md_pval = .001)))
  f <- s$flags_crude
  expect_identical(grepl("'slope_md' and 'md_change' hold the same number, 1.43", f, fixed = TRUE), seq_along(f) == 1)
  expect_identical(as.character(s$info_used_crude[1]), "md_change_se")
  expect_identical(grepl("Sign of 'slope_md_t' (-6.5) disagrees with 'slope_md' = 1.43", f, fixed = TRUE), seq_along(f) == 4)
  expect_gt(.sp_num(s$es_crude[4]), 0)
  # (the t and the p-value as printed, and a p-value that is a threshold, are not flagged)
  expect_identical(grepl("[DISCORDANT] The dispersions of 'slope_md' do not go together", f, fixed = TRUE), seq_along(f) %in% 5:6)
  # a correct slope repeated with its t, CI and p-value has no flag
  expect_identical(.sp_run(.sp_row(slope_md = .36, slope_md_se = .155, slope_md_t = 2.33, slope_md_ci_lo = .06,
                                  slope_md_ci_up = .66, slope_md_pval = round(2 * pnorm(-z), 3)))$flags_crude, "")
})

test_that("the sheets, see_input_data() and pool_arms() know the slope", {
  for (m in c("d", "g", "md", "all")) {
    sh <- .sp_q(data_extraction_sheet(measure = m, verbose = FALSE))
    expect_true(all(c(.sp_cols, "reverse_slope_md", "mean_pre_sd_exp", "mean_pre_sd_nexp") %in% names(sh)), info = m)
  }
  expect_match(sh$slope_duration, "36 for a slope per month over 36 months", fixed = TRUE)
  expect_match(sh$slope_md, "md_change", fixed = TRUE)
  for (m in c("gw", "mdw", "rr", "logvr")) {
    expect_false(any(.sp_cols %in% names(.sp_q(data_extraction_sheet(measure = m, verbose = FALSE)))), info = m)
  }
  tab <- .sp_q(see_input_data(measure = "all", verbose = FALSE))
  row <- tab[tab$hierarch_name %in% c("slope_md_se", "slope_md_ci", "slope_md_t", "slope_md_pval"), ]
  expect_identical(nrow(row), 4L)
  expect_identical(as.character(row$corresponding_R_function), paste0("es_from_", row$hierarch_name, "()"))
  expect_identical(unique(as.character(row$natural_effect_size_measure)), "D+G+MD")
  d <- data.frame(study_id = "s", side = "exp", slope_md = c(1.4, 1.6), slope_md_se = .22, slope_md_ci_lo = 1, slope_md_ci_up = 2,
                  slope_md_t = 6, slope_md_pval = .01, slope_duration = 3, mean_pre_sd_exp = 4, mean_pre_sd_nexp = 5,
                  n_exp = c(20, 22), n_nexp = 24)
  st <- setdiff(.sp_cols, c("slope_md", "slope_duration"))
  for (h in c("pool", "split")) {
    w <- character(0)
    p <- withCallingHandlers(suppressMessages(pool_arms(d, "study_id", "side", method = h, verbose = FALSE)),
                             warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
    expect_true(all(is.na(p[st])), info = h)
    expect_true(any(grepl("slope_md_se", w, fixed = TRUE)), info = h)
    expect_true(all(p$slope_duration == 3), info = h)
    # as md_change, the point estimate has no n and stays under the split
    expect_identical(all(is.na(p$slope_md)), h == "pool")
    expect_true(all(is.na(.sp_num(.sp_run(p[setdiff(names(p), "side")])$es_crude))), info = h)
  }
})
