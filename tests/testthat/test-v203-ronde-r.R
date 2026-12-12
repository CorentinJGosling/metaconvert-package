# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## The round r of 2.0.3 (audit/2026-12-11-verif-s/RAPPORT.md, rA-01 and rA-02; the maintainer's decision of 2026-12-11;
## audit/2026-12-08-v203-cran/ronde_r). convert_df() read as "giving the measure" the frames of routes the hierarchy of
## the measure does not hold: the single-group routes under d, g, r, z and or (their frames carry d, g, r, z and logor
## columns), and the two-group routes under dw and gw (their frames carry d and g, which dw and gw read). A frame is now
## read only where the hierarchy holds its route. Every block fails on db0f385 (ronde_r/copy_pre, a copy of
## audit/2026-12-11-verif-s/tree_s; ronde_r/proof_pre.txt) and passes after the round.
##   1 rA-01: a paired t keeps its estimate beside a mean change that only a single-group route reads (rule A)
##   2 rA-01: the same beside pre/post means that only a single-group route reads (rule B)
##   3 rA-02: no note on a row of one group under a measure of two groups, which has no estimate
##   4 the sister in .prefer_change_record(): the mean changes are not read first on a row of two groups whose only
##     pre/post means are those of the exposed group
##   5 the mirror under dw and gw: no message on a statistic of the non-exposed group, which no route of dw or gw reads
##   6 a scan of the messages against the routes of the object, under every measure the routes give

.rr_run <- function(d, measure, ...) {
  w <- character(0)
  res <- withCallingHandlers(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)),
                             warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  s <- suppressWarnings(suppressMessages(summary(res, flags = TRUE)))
  fl <- if ("flags_crude" %in% names(s)) s$flags_crude else s$flags
  es <- if ("es_crude" %in% names(s)) s$es_crude else s$es
  route <- if ("info_used_crude" %in% names(s)) s$info_used_crude else s$info_used
  list(res = res, s = s, es = es, route = route, warn = w,
       flags = lapply(strsplit(fl, "; ", fixed = TRUE), function(f) f[!is.na(f)]),
       iv = unlist(strsplit(attr(res, "input_validation"), "; ", fixed = TRUE)))
}
# every message of a row that names the sign of a statistic, from the flags and from the input checks
.rr_sign <- function(r, i = 1) {
  m <- unique(c(r$flags[[i]], r$iv[!is.na(r$iv)]))
  m[grepl("Sign", m, fixed = TRUE)]
}
.rr_flags_note <- function(col, v, ref, rv, rflag, gone) {
  sprintf(paste0("[INFO] Signs not compared: '%s' (%s) is read with 'reverse_paired_t' = TRUE, %s (%s) with '%s' = FALSE, ",
                 "and %s no effect size on this row. If a flag reverses the scale, set the two flags alike. If it ",
                 "corrects the sign of one printed value, leave them as they are"), col, v, ref, rv, rflag, gone)
}
.rr_note_exp <- .rr_flags_note("paired_t_exp", "-3.08", "'mean_change_exp'", "-5.57", "reverse_mean_change",
                               "'mean_change_exp' gives")
.rr_note_nexp <- .rr_flags_note("paired_t_nexp", "-0.48", "'mean_change_nexp'", "-0.85", "reverse_mean_change",
                                "'mean_change_nexp' gives")
.rr_note_pp <- .rr_flags_note("paired_t_exp", "-3.08", "'mean_exp' - 'mean_pre_exp'", "-5.57", "reverse_means_pre_post",
                              "the pre/post means give")

# the card of rA-01 (the verification's search/37_rA01_card.R): 30 + 30, the user reverses the scale with
# reverse_paired_t only (the case of sC-09)
.rr_card <- data.frame(study_id = "A", n_exp = 30, n_nexp = 30, paired_t_exp = -3.08, paired_t_nexp = -0.48,
                       reverse_paired_t = TRUE, mean_change_exp = -5.57, mean_change_nexp = -0.85)
.rr_alone <- .rr_card[, setdiff(names(.rr_card), c("mean_change_exp", "mean_change_nexp"))]

test_that("1 rA-01: a paired t keeps its estimate beside a mean change only a single-group route reads (d, g, r, z, or)", {
  for (m in c("d", "g", "r", "z", "or")) {
    est <- .rr_run(.rr_alone, m)$es
    expect_true(is.finite(est), info = m)
    cards <- list(sd = transform(.rr_card, mean_change_sd_exp = 10.1),
                  se = transform(.rr_card, mean_change_se_exp = 1.84),
                  mirror = transform(.rr_card, mean_change_sd_nexp = 9.7))
    for (k in names(cards)) {
      r <- .rr_run(cards[[k]], m)
      lab <- paste(m, k)
      expect_equal(r$es, est, tolerance = 1e-12, info = lab)
      expect_identical(r$route, "paired_t", info = lab)
      expect_true(.rr_note_exp %in% r$flags[[1]], info = lab)
      expect_true(.rr_note_nexp %in% r$flags[[1]], info = lab)
      expect_false(any(grepl("[INVALID] Sign of", .rr_sign(r), fixed = TRUE)), info = lab)
      expect_false(any(grepl("the sign of a paired t", r$warn, fixed = TRUE)), info = lab)
      expect_false("paired_sign_conflict" %in% attr(r$res, "no_estimate")$cause, info = lab)
    }
  }
  # the verification's values under g and d
  expect_equal(.rr_run(transform(.rr_card, mean_change_sd_exp = 10.1), "g")$es, 0.29238, tolerance = 1e-4)
  expect_equal(.rr_run(transform(.rr_card, mean_change_sd_exp = 10.1), "d")$es, 0.30022, tolerance = 1e-4)
  # under gw the single-group routes are the hierarchy: the mean change gives gw, the rule stands (as on db0f385)
  r <- .rr_run(transform(.rr_card, mean_change_sd_exp = 10.1), "gw")
  expect_equal(r$es, -0.33968, tolerance = 1e-4)
  expect_identical(r$route, "mean_change_sd_single_group")
  expect_true(any(startsWith(.rr_sign(r), "[INVALID] Sign of 'paired_t_exp' (-3.08) disagrees with 'mean_change_exp' (-5.57)")))
  expect_true(any(grepl("the sign of a paired t", r$warn, fixed = TRUE)))
  # beyond the gate, a t of the exposed group from 2.25 to 6 keeps its estimate (it was lost from 2.25 on db0f385)
  for (t in c(2.25, 3, 6)) {
    expect_true(is.finite(.rr_run(transform(.rr_card, paired_t_exp = -t, mean_change_sd_exp = 10.1), "g")$es), info = paste("t", t))
  }
})

test_that("2 rA-01 (rule B): a paired t beside pre/post means only a single-group route reads gives a note", {
  pp <- data.frame(study_id = "B", n_exp = 30, n_nexp = 30, paired_t_exp = -3.08, paired_t_nexp = -0.48,
                   reverse_paired_t = TRUE, mean_pre_exp = 50.20, mean_exp = 44.63, mean_pre_nexp = 50.9,
                   mean_nexp = 50.05)
  for (m in c("d", "g", "r", "z", "or")) {
    est <- .rr_run(.rr_alone, m)$es
    cards <- list(exp_sd = transform(pp, mean_pre_sd_exp = 10.2, mean_sd_exp = 10.9),
                  mirror = transform(pp, mean_pre_sd_nexp = 9.8, mean_sd_nexp = 10.1))
    for (k in names(cards)) {
      r <- .rr_run(cards[[k]], m)
      lab <- paste(m, k)
      expect_equal(r$es, est, tolerance = 1e-12, info = lab)
      expect_true(.rr_note_pp %in% r$flags[[1]], info = lab)
      expect_false(any(grepl("[UNUSUAL] Sign of", .rr_sign(r), fixed = TRUE)), info = lab)
    }
  }
})

test_that("3 rA-02: a row of one group has no note under a measure of two groups, and keeps it under dw and gw", {
  one <- data.frame(study_id = "C", n_exp = 20, paired_t_exp = -0.32, mean_change_exp = 0.63)
  for (m in c("d", "g", "r", "z", "or")) {
    r <- .rr_run(one, m)
    expect_true(is.na(r$es), info = m)
    expect_identical(.rr_sign(r), character(0), info = m)
    expect_false(any(grepl("the sign of a paired t", r$warn, fixed = TRUE)), info = m)
  }
  # beyond the gate, the same: no [INVALID] and no warning on a statistic no route of the measure reads
  beyond <- data.frame(study_id = "C2", n_exp = 25, paired_t_exp = 3.08, mean_change_exp = -5.57)
  for (m in c("d", "g")) {
    r <- .rr_run(beyond, m)
    expect_identical(.rr_sign(r), character(0), info = m)
    expect_false(any(grepl("the sign of a paired t", r$warn, fixed = TRUE)), info = m)
  }
  # under dw and gw, the behaviour of db0f385: the estimate of the paired t is kept, with the note
  note <- paste0("[INFO] Sign of 'paired_t_exp' (-0.32) differs from 'mean_change_exp' (0.63), a small change ",
                 "(|t| = 0.32, not above 2): a change estimated by a model (a least-squares mean, a change adjusted ",
                 "for baseline) or on other participants, beside a statistic of the raw change, can do this, or one ",
                 "of the two values has the wrong sign. The effect size from 'paired_t_exp' is kept")
  for (m in c("dw", "gw")) {
    r <- .rr_run(one, m)
    expect_equal(r$es, c(dw = -0.0452548, gw = -0.0434406)[[m]], tolerance = 1e-6, info = m)
    expect_identical(r$route, "paired_t_single_group", info = m)
    expect_identical(.rr_sign(r), note, info = m)
  }
  for (m in c("dw", "gw")) {
    r <- .rr_run(beyond, m)
    expect_true(is.na(r$es), info = m)
    expect_true(any(startsWith(.rr_sign(r), "[INVALID] Sign of 'paired_t_exp' (3.08) disagrees")), info = m)
    expect_true("paired_sign_conflict" %in% attr(r$res, "no_estimate")$cause, info = m)
  }
})

test_that("4 the sister: the mean changes are not read first on a row whose only pre/post means are the exposed group's", {
  b <- data.frame(study_id = "D", n_exp = 30, n_nexp = 30, paired_t_exp = 3.08, paired_t_nexp = 0.48,
                  mean_change_exp = 5.57, mean_change_nexp = 0.85, mean_change_pval_exp = 0.001,
                  mean_change_pval_nexp = 0.64)
  p <- transform(b, mean_pre_exp = 50.2, mean_exp = 55.77, mean_pre_sd_exp = 10.2, mean_sd_exp = 10.9)
  for (m in c("d", "g")) {
    r0 <- .rr_run(b, m, pre_post_to_smd = "morris_dz")
    r <- .rr_run(p, m, pre_post_to_smd = "morris_dz")
    expect_identical(r$route, "paired_t", info = m)
    expect_equal(r$es, r0$es, tolerance = 1e-12, info = m)
    expect_false(attr(r$res, "prefer_change")$rows[1], info = m)
    # with the pre/post means of both groups, the two-group route gives: the row is read as decided (QH6)
    r2 <- .rr_run(transform(p, mean_pre_nexp = 50.9, mean_nexp = 51.75, mean_pre_sd_nexp = 9.8, mean_sd_nexp = 10.1),
                  m, pre_post_to_smd = "morris_dz")
    expect_true(attr(r2$res, "prefer_change")$rows[1], info = m)
  }
  expect_equal(.rr_run(p, "g", pre_post_to_smd = "morris_dz")$es, 0.4622915, tolerance = 1e-6)
  # the other half: a mean change only the single-group route reads (the p-value of the exposed group alone) beside
  # the pre/post means of both groups is not a mean change the hierarchy of g reads first
  q <- data.frame(study_id = "D2", n_exp = 30, n_nexp = 30, mean_change_exp = 5.57, mean_change_pval_exp = 0.001,
                  mean_pre_exp = 50.2, mean_exp = 55.77, mean_pre_sd_exp = 10.2, mean_sd_exp = 10.9,
                  mean_pre_nexp = 50.9, mean_nexp = 51.75, mean_pre_sd_nexp = 9.8, mean_sd_nexp = 10.1)
  for (m in c("d", "g")) {
    expect_false(attr(.rr_run(q, m, pre_post_to_smd = "morris_dz")$res, "prefer_change")$rows[1], info = m)
  }
  # one group under dw and gw: the single-group routes are the hierarchy, the row is read as before
  o <- data.frame(study_id = "D1", n_exp = 30, paired_t_exp = 3.08, mean_change_exp = 5.57, mean_change_pval_exp = 0.001,
                  mean_pre_exp = 50.2, mean_exp = 55.77, mean_pre_sd_exp = 10.2, mean_sd_exp = 10.9)
  for (m in c("dw", "gw")) {
    r <- .rr_run(o, m, pre_post_to_smd = "morris_dz")
    expect_true(attr(r$res, "prefer_change")$rows[1], info = m)
    expect_identical(r$route, "mean_change_pval_single_group", info = m)
  }
})

test_that("5 the mirror: under dw and gw no message names a statistic of the non-exposed group", {
  within <- data.frame(study_id = "E", n_exp = 20, n_nexp = 20, paired_t_exp = 3.39, paired_t_nexp = -0.32,
                       mean_change_exp = 5.1, mean_change_nexp = 0.63)
  beyond <- transform(within, paired_t_nexp = -3.08, mean_change_nexp = 5.57)
  for (m in c("dw", "gw")) {
    for (d in list(within, beyond)) {
      r <- .rr_run(d, m)
      r0 <- .rr_run(d[, setdiff(names(d), c("paired_t_nexp", "mean_change_nexp"))], m)
      expect_equal(r$es, r0$es, tolerance = 1e-12, info = m)
      expect_identical(r$route, "paired_t_single_group", info = m)
      expect_false(any(grepl("_nexp'", .rr_sign(r), fixed = TRUE)), info = m)
      expect_false(any(grepl("the sign of a paired t", r$warn, fixed = TRUE)), info = m)
    }
  }
  # under d and g the statistic of the non-exposed group is read, and named as before
  r <- .rr_run(within, "g")
  expect_true(any(startsWith(.rr_sign(r), "[INFO] Sign of 'paired_t_nexp' (-0.32) differs from 'mean_change_nexp'")))
  r <- .rr_run(beyond, "g")
  expect_true(any(startsWith(.rr_sign(r), "[INVALID] Sign of 'paired_t_nexp' (-3.08) disagrees")))
  # rule B: the size of the exposed group is blank beside n_sample, so the two-group pre/post route completes it and
  # gives d and g, while the single-group route, the one dw and gw read, gives nothing: the signs are not compared there
  pp <- data.frame(study_id = "E2", n_sample = 60, n_nexp = 30, paired_t_exp = -3.08, reverse_paired_t = TRUE,
                   mean_pre_exp = 50.2, mean_exp = 44.63, mean_pre_se_exp = 1.86, mean_se_exp = 1.99,
                   mean_pre_nexp = 50.9, mean_nexp = 50.05, mean_pre_se_nexp = 1.79, mean_se_nexp = 1.84)
  for (m in c("dw", "gw")) {
    r <- .rr_run(pp, m)
    expect_true(is.na(r$es), info = m)
    expect_identical(.rr_sign(r), .rr_note_pp, info = m)
    # with the size of the exposed group entered, the single-group route gives, and the rule stands (as on db0f385)
    r <- .rr_run(transform(pp, n_exp = 30), m)
    expect_identical(r$route, "means_se_pre_post_single_group", info = m)
    expect_true(any(startsWith(.rr_sign(r), "[UNUSUAL] Sign of 'paired_t_exp' (-3.08) disagrees")), info = m)
  }
  # under g the two-group route gives: the rule stands
  expect_true(any(startsWith(.rr_sign(.rr_run(pp, "g")), "[UNUSUAL] Sign of 'paired_t_exp' (-3.08) disagrees")))
})

test_that("6 scan: every message on the sign of a statistic agrees with the routes the object holds", {
  # The routes of each statistic and of each reference, by group (names as info_used). What the object holds and gives
  # is read on its frames (.frame_gives(), as summary() reads them), never on a condition of a route.
  st_routes <- function(col) {
    stem <- sub("_(exp|nexp)$", "", col)
    if (endsWith(col, "_exp")) c(stem, paste0(stem, "_single_group")) else stem
  }
  ref_routes <- function(kind, g) {
    two <- if (kind == "change") c("mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval") else
      c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post")
    if (g == "exp") c(two, paste0(two, "_single_group")) else two
  }
  fr_of <- function(res, routes) Filter(function(fr) is.data.frame(fr) && any(fr$info_used %in% routes), res)
  gives <- function(res, routes, m) {
    ms <- if (m == "or") "logor" else m
    any(vapply(fr_of(res, routes), function(fr) isTRUE(metaConvert:::.frame_gives(fr, ms)[1]), logical(1)))
  }
  base2 <- data.frame(study_id = "F", n_exp = 30, n_nexp = 30, paired_t_exp = -3.08, paired_t_nexp = -0.48,
                      mean_change_exp = -5.57, mean_change_nexp = -0.85)
  rows <- list(
    transform(base2, reverse_paired_t = TRUE, mean_change_sd_exp = 10.1),
    transform(base2, reverse_paired_t = TRUE, mean_change_se_exp = 1.84),
    transform(base2, reverse_paired_t = TRUE, mean_change_sd_nexp = 9.7),
    transform(base2, reverse_paired_t = TRUE, mean_change_sd_exp = 10.1, mean_change_sd_nexp = 9.7),
    data.frame(study_id = "F5", n_exp = 30, n_nexp = 30, paired_t_exp = -3.08, paired_t_nexp = -0.48,
               reverse_paired_t = TRUE, mean_pre_exp = 50.2, mean_exp = 44.63, mean_pre_nexp = 50.9, mean_nexp = 50.05,
               mean_pre_sd_exp = 10.2, mean_sd_exp = 10.9),
    transform(base2, paired_t_exp = 3.08, paired_t_nexp = 0.48, mean_change_sd_exp = 10.1),
    data.frame(study_id = "G", n_exp = 20, paired_t_exp = -0.32, mean_change_exp = 0.63),
    data.frame(study_id = "H", n_exp = 25, paired_t_exp = 3.08, mean_change_exp = -5.57),
    data.frame(study_id = "I", n_exp = 25, paired_t_exp = -3.08, reverse_paired_t = TRUE, mean_change_exp = -5.57,
               mean_change_sd_exp = 10.1),
    data.frame(study_id = "J", n_exp = 20, n_nexp = 20, paired_t_exp = 3.39, paired_t_nexp = -0.32,
               mean_change_exp = 5.1, mean_change_nexp = 0.63),
    data.frame(study_id = "K", n_exp = 20, n_nexp = 20, paired_t_exp = 3.39, paired_t_nexp = -3.08,
               mean_change_exp = 5.1, mean_change_nexp = 5.57, mean_change_sd_exp = 8, mean_change_sd_nexp = 8),
    data.frame(study_id = "L", n_sample = 60, n_nexp = 30, paired_t_exp = -3.08, reverse_paired_t = TRUE,
               mean_pre_exp = 50.2, mean_exp = 44.63, mean_pre_se_exp = 1.86, mean_se_exp = 1.99,
               mean_pre_nexp = 50.9, mean_nexp = 50.05, mean_pre_se_nexp = 1.79, mean_se_nexp = 1.84))
  n_msg <- 0
  for (k in seq_along(rows)) for (m in c("d", "g", "md", "r", "z", "or", "dw", "gw", "mdw")) {
    r <- .rr_run(rows[[k]], m)
    for (msg in .rr_sign(r)) {
      n_msg <- n_msg + 1
      lab <- sprintf("row %d, %s: %s", k, m, substr(msg, 1, 90))
      col <- sub("^.*?Signs? (of|not compared:) '([a-z_]+)'.*$", "\\2", msg, perl = TRUE)
      g <- sub("^.*_", "", col)
      held <- length(fr_of(r$res, st_routes(col))) > 0
      # a message on a statistic: the object holds a route of it
      expect_true(held, info = lab)
      ref <- if (grepl("'mean_change_", msg, fixed = TRUE)) "change" else "means"
      if (grepl(" is kept$", msg) || (startsWith(msg, "[INFO] Signs not compared") && ref == "change")) {
        # rule A writes its notes where the estimate of the statistic is kept: a route of it gives the measure
        expect_true(gives(r$res, st_routes(col), m), info = lab)
      }
      flags_differ <- grepl("read with", msg, fixed = TRUE) || grepl("read them", msg, fixed = TRUE)
      if (startsWith(msg, "[INFO] Signs not compared")) {
        # the reference gives no effect size: no route of it the object holds gives one
        expect_false(gives(r$res, ref_routes(ref, g), m), info = lab)
      } else if (flags_differ && grepl("^\\[(INVALID|UNUSUAL)\\]", msg)) {
        # the flags differ and the signs were compared: a route of the reference gives an effect size
        expect_true(gives(r$res, ref_routes(ref, g), m), info = lab)
      }
    }
  }
  expect_gt(n_msg, 20)
})
