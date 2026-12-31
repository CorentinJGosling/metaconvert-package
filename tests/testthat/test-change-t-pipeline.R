## The t and F that compare the changes of two groups, through convert_df(), summary(), the
## checks, the guidance, pool_arms(), the sheets and es_formulas() (2026-11-28).
## The columns student_t_change, anova_f_change and their p-values did not exist before this
## batch: on the tree before it every block fails (the rows have no estimate, the columns are on
## no sheet, the functions do not exist). The expected numbers are formulas written here.

skip_on_cran()

.cp_q <- function(e) suppressWarnings(suppressMessages(e))
.cp_run <- function(d, measure = "g", ..., flags = TRUE, guidance = TRUE, sum_args = list()) {
  r <- .cp_q(convert_df(d, measure = measure, verbose = FALSE, ...))
  s <- .cp_q(do.call(summary, c(list(r, flags = flags, guidance = guidance), sum_args)))
  list(r = r, s = s)
}
.cp_flags <- function(s, i = 1) trimws(strsplit(ifelse(is.na(s$flags_crude[i]), "", s$flags_crude[i]), "; ", fixed = TRUE)[[1]])
.cp_j <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
# one comparison, t = -2.6 at 30 and 34 participants, entered by each of the four statistics
.cp_p <- 2 * stats::pt(2.6, 62, lower.tail = FALSE)
.cp_four <- function() {
  data.frame(study_id = c("t", "f", "pt", "pf"), n_exp = 30, n_nexp = 34,
             student_t_change = c(-2.6, NA, NA, NA), anova_f_change = c(NA, 6.76, NA, NA),
             student_t_change_pval = c(NA, NA, .cp_p, NA), anova_f_change_pval = c(NA, NA, NA, .cp_p),
             stringsAsFactors = FALSE)
}
.cp_routes <- c("student_t_change", "anova_f_change", "student_t_change_pval", "anova_f_change_pval")

test_that("convert_df() reads the four statistics under d, g, md, or, r and z, as the direct calls do", {
  d <- .cp_four()
  d$mean_change_exp <- -6.1; d$mean_change_nexp <- -2.4
  d_z <- -2.6 * sqrt(1 / 30 + 1 / 34)
  d_rm <- d_z * sqrt(2 * (1 - 0.8))
  d_se <- sqrt(0.4 * (1 / 30 + 1 / 34) + d_rm^2 / 128)
  J <- .cp_j(62)
  exp_es <- list(d = d_rm, g = J * d_rm, md = -3.7, or = exp(d_rm * pi / sqrt(3)))
  exp_se <- list(d = d_se, g = J * d_se, md = 3.7 / 2.6, or = d_se * pi / sqrt(3))
  for (m in c("d", "g", "md", "or", "r", "z")) {
    x <- .cp_run(d, m)
    expect_identical(as.character(x$s$info_used_crude), .cp_routes, info = m)
    # the four statistics describe one comparison: one estimate, one standard error
    expect_equal(x$s$es_crude, rep(x$s$es_crude[1], 4), tolerance = 1e-8, info = m)
    expect_equal(x$s$se_crude, rep(x$s$se_crude[1], 4), tolerance = 1e-8, info = m)
    if (m %in% names(exp_es)) {
      expect_equal(x$s$es_crude[1], exp_es[[m]], tolerance = 1e-8, info = m)
      expect_equal(x$s$se_crude[1], exp_se[[m]], tolerance = 1e-8, info = m)
    }
    # the value of the route called directly
    ref <- es_from_student_t_change(-2.6, 30, 34, mean_change_exp = -6.1, mean_change_nexp = -2.4)
    col <- if (m == "or") "logor" else m
    expect_equal(if (m == "or") log(x$s$es_crude[1]) else x$s$es_crude[1], ref[[col]], tolerance = 1e-10, info = m)
    expect_equal(x$s$se_crude[1], ref[[paste0(col, "_se")]], tolerance = 1e-10, info = m)
    expect_lt(x$s$es_crude[1], if (m == "or") 1 else 0)
    # the package's own intervals raise no check of their width
    expect_false(any(grepl("CI width inconsistent", x$s$flags_crude)), info = m)
  }
  # under morris_dz the estimate is d_z, with the standard error of a Student's t
  z <- .cp_run(d, "d", pre_post_to_smd = "morris_dz")
  expect_equal(z$s$es_crude, rep(d_z, 4), tolerance = 1e-8)
  expect_equal(z$s$se_crude, rep(sqrt(1 / 30 + 1 / 34 + d_z^2 / 128), 4), tolerance = 1e-8)
  # a baseline standardizer becomes "cooper" for these rows, as for mean changes
  b <- .cp_run(d, "d", pre_post_to_smd = "bonett")
  expect_equal(b$s$es_crude, rep(d_rm, 4), tolerance = 1e-8)
  expect_message(suppressWarnings(convert_df(d, measure = "d", pre_post_to_smd = "bonett")),
                 "requires separate pre/post SDs")
  # the pre-post correlations of the row, and the r_pre_post argument where the row has none
  d$r_pre_post_exp <- 0.6; d$r_pre_post_nexp <- 0.7
  rb <- (29 * 0.6 + 33 * 0.7) / 62
  expect_equal(.cp_run(d, "d")$s$es_crude, rep(d_z * sqrt(2 * (1 - rb)), 4), tolerance = 1e-8)
  d$r_pre_post_exp <- d$r_pre_post_nexp <- NULL
  expect_equal(.cp_run(d, "d", r_pre_post = 0.5)$s$es_crude, rep(d_z, 4), tolerance = 1e-8)
  # a per-row standardizer column is read
  d$pre_post_to_smd <- c("morris_dz", "cooper", "morris_dz", "bonett")
  expect_equal(.cp_run(d, "d")$s$es_crude, c(d_z, d_rm, d_z, d_rm), tolerance = 1e-8)
})

test_that("the hierarchy has 104 methods, the four followed by the eta squared, the md and the d of the changes, and no selection moves", {
  d <- .cp_four()
  r <- .cp_q(convert_df(d, measure = "d", verbose = FALSE))
  # 104 since the adjusted means at both times, 102 since the routes of a slope (2026-12-31), 98 since the eta squared of an interaction (2026-12-31), 97 since the ordered categories, 96 since the adjusted results with unadjusted SDs (2026-12-29);
  # 93 since the routes of the d, the md and the U and p of a Mann-Whitney test of the changes
  # (2026-12-01), 86 since the four routes of a Mann-Whitney test (2026-11-29)
  expect_length(r, 104L)
  ord <- vapply(r, function(fr) as.character(unique(fr$info_used)[1]), "")
  k <- match(.cp_routes, ord)
  expect_identical(k, k[1] + 0:3)
  expect_identical(unname(ord[k[1] - 1L]), "mean_change_pval")
  # then the eta squared of the interaction, the mean difference and the d or g of the changes
  # (2026-12-01), then the OR routes
  expect_identical(unname(ord[k[4] + 1:6]), c("etasq_change", "md_change_se", "md_change_ci", "md_change_pval",
                                              "cohen_d_change", "hedges_g_change"))
  expect_identical(unname(ord[k[4] + 7L]), "or_se")
  for (m in c("g", "md", "or", "r", "z", "rr", "rd", "nnt", "irr", "logvr")) {
    expect_length(.cp_q(convert_df(d, measure = m, verbose = FALSE)), 104L)
  }
  for (m in c("dw", "gw", "mdw")) expect_length(.cp_q(convert_df(d, measure = m, verbose = FALSE)), 11L)
  # a row that had an estimate keeps it: the mean changes with their SDs come before the t
  d2 <- data.frame(study_id = "a", n_exp = 30, n_nexp = 34, mean_change_exp = -6.1, mean_change_nexp = -2.4,
                   mean_change_sd_exp = 5.5, mean_change_sd_nexp = 5.9, student_t_change = -2.6,
                   anova_f_change = 6.76, paired_t_exp = -6, paired_t_nexp = -2.2)
  for (m in c("d", "g", "md", "or", "r", "z")) {
    with_t <- .cp_run(d2, m, flags = FALSE, guidance = FALSE)$s
    without <- .cp_run(d2[, setdiff(names(d2), c("student_t_change", "anova_f_change"))], m,
                       flags = FALSE, guidance = FALSE)$s
    expect_identical(as.character(with_t$info_used_crude), as.character(without$info_used_crude), info = m)
    expect_equal(with_t$es_crude, without$es_crude, tolerance = 1e-12, info = m)
    expect_equal(with_t$se_crude, without$se_crude, tolerance = 1e-12, info = m)
    expect_false(as.character(with_t$info_used_crude) %in% .cp_routes)
  }
  # with a user hierarchy the routes are named like the others
  h <- .cp_run(d2, "d", es_selected = "hierarchy", hierarchy = "anova_f_change > student_t_change",
               flags = FALSE, guidance = FALSE)$s
  expect_identical(as.character(h$info_used_crude), "anova_f_change")
  # the rows whose mean changes are read before their pre/post means count these routes as
  # statistics of the change
  expect_true(all(.cp_routes %in% attr(r, "prefer_change")$change))
})

test_that("under dw, gw, mdw, rr, rd and nnt the statistics give nothing and are not proposed", {
  d <- .cp_four()
  d$mean_change_exp <- -6.1; d$mean_change_nexp <- -2.4
  for (m in c("dw", "gw", "mdw", "rr", "rd", "nnt")) {
    x <- .cp_run(d, m)
    expect_true(all(is.na(x$s$es_crude)), info = m)
    expect_false(any(grepl("Two-group t|interaction F", x$s$es_guidance_crude)), info = m)
    expect_false(any(grepl("student_t_change|anova_f_change", x$s$flags_crude)), info = m)
  }
  # no pre-post correlation is read from them under the within-group measures: no note on r
  bare <- .cp_four()
  for (m in c("dw", "gw", "mdw")) {
    x <- .cp_run(bare, m)
    expect_false(any(grepl("Default r_pre_post", x$s$flags_crude)), info = m)
    expect_false(any(attr(x$r, "r_defaulted")), info = m)
  }
  # and the guidance offers them where they give the measure
  one <- data.frame(study_id = "a", student_t_change = -2.6)
  expect_match(.cp_run(one, "g")$s$es_guidance_crude, "Two-group t of the mean changes: add 'n_exp' \\+ 'n_nexp'|Two-group t of the mean changes \\[complete input\\]: only add 'n_exp' \\+ 'n_nexp'")
})

test_that("reverse_* through convert_df(): each column reverses its own route, under every measure", {
  base <- .cp_four()
  base$mean_change_exp <- -6.1; base$mean_change_nexp <- -2.4
  for (k in seq_along(.cp_routes)) {
    rv <- base
    rv[[paste0("reverse_", .cp_routes[k])]] <- c(TRUE, TRUE, TRUE, TRUE)
    for (m in c("d", "g", "md", "or", "r", "z")) {
      a <- .cp_run(base, m, flags = FALSE, guidance = FALSE)$s
      b <- .cp_run(rv, m, flags = FALSE, guidance = FALSE)$s
      flip <- function(v) if (m == "or") 1 / v else -v
      # the row of the route is reversed, with its bounds exchanged and its standard error kept
      expect_equal(b$es_crude[k], flip(a$es_crude[k]), tolerance = 1e-10, info = paste(.cp_routes[k], m))
      expect_equal(b$se_crude[k], a$se_crude[k], tolerance = 1e-12, info = paste(.cp_routes[k], m))
      expect_equal(b$es_ci_lo_crude[k], flip(a$es_ci_up_crude[k]), tolerance = 1e-10, info = paste(.cp_routes[k], m))
      expect_equal(b$es_ci_up_crude[k], flip(a$es_ci_lo_crude[k]), tolerance = 1e-10, info = paste(.cp_routes[k], m))
      # the three other rows read another column and do not move
      expect_equal(b$es_crude[-k], a$es_crude[-k], tolerance = 1e-12, info = paste(.cp_routes[k], m))
    }
  }
  # NA and FALSE are "not reversed", and "yes" is read as TRUE like in every reverse_* column
  na <- base; na$reverse_student_t_change <- c(NA, NA, NA, NA)
  expect_equal(.cp_run(na, "g", flags = FALSE)$s$es_crude, .cp_run(base, "g", flags = FALSE)$s$es_crude, tolerance = 1e-12)
  yes <- base; yes$reverse_anova_f_change <- c("no", "yes", "no", "no")
  expect_equal(.cp_run(yes, "g", flags = FALSE)$s$es_crude[2], -.cp_run(base, "g", flags = FALSE)$s$es_crude[2], tolerance = 1e-12)
  # the registered types
  cd <- .check_data(base, split_adjusted = TRUE, main_es = TRUE, format = "wide", yates_chisq = FALSE)
  for (cl in .cp_routes) {
    expect_type(cd[[cl]], "double")
    expect_type(cd[[paste0("reverse_", cl)]], "logical")
  }
})

test_that("the reverse flag of another route does not reach these routes, and E5 names two directions", {
  # an endpoint t reversed beside the t of the changes: each route reads its own flag
  d <- data.frame(study_id = "a", n_exp = 40, n_nexp = 40, student_t = 2.2, reverse_student_t = TRUE,
                  student_t_change = 2.4, r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  rv <- .cp_q(summary(.cp_q(convert_df(d, measure = "g", verbose = FALSE, main_es = FALSE)), flags = FALSE))
  es <- stats::setNames(rv$es, as.character(rv$info_used))
  expect_lt(es[["student_t"]], 0)
  expect_gt(es[["student_t_change"]], 0)
  expect_equal(es[["student_t_change"]], .cp_j(78) * 2.4 * sqrt(2 / 40), tolerance = 1e-8)
  # and the reverse: reverse_student_t_change leaves the endpoint t alone
  d$reverse_student_t <- FALSE; d$reverse_student_t_change <- TRUE
  rv2 <- .cp_q(summary(.cp_q(convert_df(d, measure = "g", verbose = FALSE, main_es = FALSE)), flags = FALSE))
  es2 <- stats::setNames(rv2$es, as.character(rv2$info_used))
  expect_gt(es2[["student_t"]], 0); expect_lt(es2[["student_t_change"]], 0)
  # mean changes reversed and the t of the same changes not reversed: two directions for one row
  e5 <- data.frame(study_id = "e5", n_exp = 40, n_nexp = 40, mean_change_exp = -6, mean_change_nexp = -2,
                   mean_change_sd_exp = 6, mean_change_sd_nexp = 6, student_t_change = -2.98,
                   reverse_mean_change = TRUE, reverse_student_t_change = FALSE,
                   r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  f <- .cp_flags(.cp_run(e5, "g")$s)
  expect_true(any(grepl("^\\[DISCORDANT\\] Direction disagreement: .* min: student_t_change, max: mean_change_sd", f)))
  # the two flags agreeing: no direction disagreement
  e5$reverse_student_t_change <- TRUE
  expect_false(any(grepl("Direction disagreement", .cp_flags(.cp_run(e5, "g")$s))))
})

test_that("direction in the pipeline: mean changes, then the t, positive for an F or a p-value", {
  d <- data.frame(study_id = paste0("s", 1:6), n_exp = 30, n_nexp = 34,
                  student_t_change = c(NA, NA, NA, 2.6, -2.6, NA),
                  anova_f_change = c(6.76, 6.76, 6.76, NA, NA, NA),
                  anova_f_change_pval = c(NA, NA, NA, NA, NA, .cp_p),
                  mean_change_exp = c(NA, -6.1, 6.1, 3, 3, -6.1), mean_change_nexp = c(NA, -2.4, 2.4, 3, 3, -2.4),
                  reverse_anova_f_change_pval = c(NA, NA, NA, NA, NA, TRUE))
  s <- .cp_run(d, "g", flags = FALSE, guidance = FALSE)$s
  expect_identical(sign(s$es_crude), c(1, -1, 1, 1, -1, 1))
  expect_equal(abs(s$es_crude), rep(abs(s$es_crude[1]), 6), tolerance = 1e-8)
  # an F or a p-value entered without the mean changes carries the reminder on unsigned statistics
  expect_warning(convert_df(d[1, ], measure = "g", verbose = TRUE), "do not forget to properly set up the direction")
  expect_warning(convert_df(d[6, ], measure = "g", verbose = TRUE), "do not forget to properly set up the direction")
  # not the signed t
  w <- character(0)
  withCallingHandlers(suppressMessages(convert_df(d[4, c("study_id", "n_exp", "n_nexp", "student_t_change")], measure = "g")),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("do not forget to properly set up the direction", w)))
})

test_that("a t whose sign contradicts the mean changes: no estimate, a warning, [INVALID], a named cause", {
  d <- data.frame(study_id = c("bad", "ok"), n_exp = 30, n_nexp = 30, student_t_change = c(-2.3, 2.3),
                  mean_change_exp = 4.1, mean_change_nexp = 0)
  msg <- "[INVALID] Sign of 'student_t_change' (-2.3) disagrees with 'mean_change_exp' - 'mean_change_nexp' (4.1): one of them is wrong"
  for (m in c("d", "g", "md", "or", "r", "z")) {
    w <- character(0)
    r <- withCallingHandlers(convert_df(d, measure = m, verbose = FALSE),
                             warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    expect_true(any(grepl("On row\\(s\\) 1, the sign of 'student_t_change' disagrees", w)), info = m)
    s <- .cp_q(summary(r, flags = TRUE, guidance = TRUE))
    expect_true(is.na(s$es_crude[1]), info = m)
    expect_true(is.finite(s$es_crude[2]), info = m)
    expect_true(msg %in% .cp_flags(s, 1), info = m)
    # written once, in the crude scope only, and not on the consistent row
    expect_identical(sum(.cp_flags(s, 1) == msg), 1L, info = m)
    expect_false(grepl("Sign of", ifelse(is.na(s$flags_adjusted[1]), "", s$flags_adjusted[1])), info = m)
    expect_false(any(grepl("Sign of", .cp_flags(s, 2))), info = m)
    # the cause is in the record of the inputs that give no estimate, and the guidance reads it
    ne <- attr(r, "no_estimate")
    expect_identical(ne$cause[ne$row == 1 & ne$method == "student_t_change"], "change_sign_conflict", info = m)
    expect_identical(ne$note[ne$row == 1 & ne$method == "student_t_change"], msg, info = m)
    expect_match(s$es_guidance_crude[1], "Two-group t of the mean changes [complete input] gives no effect size. Sign of 'student_t_change' (-2.3) disagrees",
                 fixed = TRUE, info = m)
    # the data are kept: which of the two is wrong cannot be told
    rd <- attr(r, "raw_data")
    expect_identical(c(rd$student_t_change[1], rd$mean_change_exp[1], rd$mean_change_nexp[1]), c(-2.3, 4.1, 0), info = m)
  }
  # under a measure the route does not give, neither the warning nor the flag
  for (m in c("rr", "dw", "nnt")) {
    w <- character(0)
    r <- withCallingHandlers(convert_df(d, measure = m, verbose = FALSE),
                             warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    expect_false(any(grepl("the sign of 'student_t_change'", w)), info = m)
    expect_false(any(grepl("Sign of", attr(r, "input_validation"))), info = m)
  }
  # another route gives the row its estimate: the contradiction is still named, the record has
  # no line (the row has an estimate), the guidance is empty
  d2 <- cbind(d[1, ], mean_exp = 12, mean_sd_exp = 5, mean_nexp = 10, mean_sd_nexp = 5)
  x <- .cp_run(d2, "g")
  expect_identical(as.character(x$s$info_used_crude), "means_sd")
  expect_true(msg %in% .cp_flags(x$s, 1))
  expect_identical(nrow(attr(x$r, "no_estimate")), 0L)
  # under correct_inputs = FALSE the same message, the same absence of estimate
  x2 <- .cp_run(d, "g", correct_inputs = FALSE)
  expect_true(msg %in% .cp_flags(x2$s, 1)); expect_true(is.na(x2$s$es_crude[1]))
  # a t of 0 or a difference of 0 is no contradiction
  d3 <- data.frame(study_id = c("t0", "d0"), n_exp = 30, n_nexp = 30, student_t_change = c(0, -2.3),
                   mean_change_exp = c(4.1, 2), mean_change_nexp = c(0, 2))
  x3 <- .cp_run(d3, "g")
  expect_false(any(grepl("Sign of", x3$s$flags_crude)))
  expect_true(all(is.finite(x3$s$es_crude)))
})

test_that("the input checks know the four columns: a negative F, p = 0, p above 1, infinite, a bound", {
  d <- data.frame(study_id = paste0("s", 1:7), n_exp = 30, n_nexp = 34,
                  anova_f_change = c(-4, NA, NA, NA, NA, Inf, NA),
                  student_t_change_pval = c(NA, 0, 1.5, NA, NA, NA, 0.001),
                  anova_f_change_pval = c(NA, NA, NA, 0, 0.03, NA, NA),
                  student_t_change = NA_real_)
  x <- .cp_run(d, "g")
  f <- x$s$flags_crude
  expect_match(f[1], "[INVALID] Negative input: 'anova_f_change'", fixed = TRUE)
  expect_match(f[2], "[INVALID] 'student_t_change_pval' = 0: a p-value of 0 inverts to an infinite test statistic", fixed = TRUE)
  expect_match(f[3], "'student_t_change_pval' = 1.5", fixed = TRUE)
  expect_match(f[3], "[INVALID]", fixed = TRUE)
  expect_match(f[4], "[INVALID] 'anova_f_change_pval' = 0: a p-value of 0 inverts to an infinite test statistic", fixed = TRUE)
  expect_match(f[6], "[INVALID] Non-finite input: 'anova_f_change' = Inf", fixed = TRUE)
  expect_true(all(is.na(x$s$es_crude[c(1, 2, 3, 4, 6)])))
  expect_true(all(is.finite(x$s$es_crude[c(5, 7)])))
  # set to missing under correct_inputs = TRUE, and the guidance says which column
  rd <- attr(x$r, "raw_data")
  expect_true(is.na(rd$anova_f_change[1])); expect_true(is.na(rd$student_t_change_pval[2]))
  expect_true(is.na(rd$student_t_change_pval[3])); expect_true(is.na(rd$anova_f_change_pval[4]))
  expect_match(x$s$es_guidance_crude[1], "'anova_f_change'", fixed = TRUE)
  # a p-value that is as often a bound as a value is named on the row whose route reads it
  expect_match(f[7], "[INFO] 'student_t_change_pval' = 0.001 sets the effect size", fixed = TRUE)
  expect_match(f[7], "if the study printed p < 0.001, the value is a bound", fixed = TRUE)
  expect_false(grepl("is a bound", f[5]))
  # under correct_inputs = FALSE the values are kept and the routes still give nothing from them
  k <- .cp_run(d, "g", correct_inputs = FALSE)
  expect_true(all(is.na(k$s$es_crude[c(1, 2, 3, 4, 6)])))
  expect_identical(attr(k$r, "raw_data")$anova_f_change[1], -4)
  # p = 1 is the ordinary t = 0: an effect of 0 with its standard error, and no flag
  p1 <- .cp_run(data.frame(study_id = "p1", n_exp = 30, n_nexp = 34, student_t_change_pval = 1), "d")
  expect_equal(p1$s$es_crude, 0, tolerance = 1e-12)
  expect_true(is.finite(p1$s$se_crude))
  expect_false(grepl("INVALID", ifelse(is.na(p1$s$flags_crude), "", p1$s$flags_crude)))
})

test_that("the pre-post correlation: the note of a default r, its absence when r is entered", {
  d <- .cp_four()
  x <- .cp_run(d, "g")
  expect_true(all(grepl("[INFO] Default r_pre_post = 0.8 used ('r_pre_post_exp' and 'r_pre_post_nexp' not provided by user)",
                        x$s$flags_crude, fixed = TRUE)))
  expect_true(all(attr(x$r, "r_defaulted")))
  d$r_pre_post_exp <- 0.6; d$r_pre_post_nexp <- 0.7
  y <- .cp_run(d, "g")
  expect_false(any(grepl("Default r_pre_post", y$s$flags_crude)))
  expect_false(any(attr(y$r, "r_defaulted")))
  # one group without its correlation is named alone
  d$r_pre_post_nexp <- NA
  z <- .cp_run(d, "g")
  expect_true(all(grepl("Default r_pre_post = 0.8 used ('r_pre_post_nexp' not provided by user)", z$s$flags_crude, fixed = TRUE)))
  # the lists the checks read: these routes are routes of a change, which read r unless the
  # standardizer is the SD of the change
  expect_true(all(.route_uses_r(.cp_routes)))
  expect_false(any(.route_uses_r(.cp_routes, r_free = TRUE)))
  expect_true(all(.cp_routes %in% .e14_change_routes()))
  expect_true(all(c("student_t_change", "anova_f_change", "student_t_change_pval", "anova_f_change_pval") %in%
                    .r_consuming_columns()))
})

test_that("a value entered beside the t: not compared at a default r under cooper, compared under morris_dz and with r entered", {
  d <- data.frame(study_id = "u", n_exp = 40, n_nexp = 40, student_t_change = 2.2,
                  user_es_crude = 1.6, user_se_crude = 0.25, user_es_original_measure_crude = "g")
  # (re-pinned by eA2 of 2.0.3: a value of no known plan on a row whose routes the checks read by group is read by the
  # vote, which does not pair it with a route at the imputed correlation, the rule of a row of two plans decided on
  # 2026-11-23. Before, the value and the t were the two ends of the row and were compared at the default r with the
  # note on r. A question to the maintainer, the answers to lot 1 of 2.0.3)
  f1 <- .cp_flags(.cp_run(d, "g")$s)
  expect_false(any(grepl("^\\[DISCORDANT\\] (Zero CI overlap|Large min-max difference)", f1)))
  # under the SD of the change the route reads no correlation: the same checks, no note
  f2 <- .cp_flags(.cp_run(d, "g", pre_post_to_smd = "morris_dz")$s)
  hit2 <- grep("^\\[DISCORDANT\\] (Zero CI overlap|Large min-max difference)", f2, value = TRUE)
  expect_length(hit2, 2L)
  expect_false(any(grepl("r-sensitive", f2, fixed = TRUE)))
  # with the correlation entered: no note either
  d$r_pre_post_exp <- 0.8; d$r_pre_post_nexp <- 0.8
  f3 <- .cp_flags(.cp_run(d, "g")$s)
  expect_true(any(grepl("Zero CI overlap", f3)))
  expect_false(any(grepl("r-sensitive", f3, fixed = TRUE)))
})

test_that("endpoint means beside the t of the changes: two estimands, read by their gap against chance", {
  d <- data.frame(study_id = c("ok", "bad"), n_exp = 40, n_nexp = 40,
                  mean_exp = 12, mean_sd_exp = 5, mean_nexp = 10, mean_sd_nexp = 5,
                  student_t_change = c(2.2, 9.5), r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  x <- .cp_run(d, "g")
  expect_identical(as.character(x$s$info_used_crude), c("means_sd", "means_sd"))
  expect_identical(as.numeric(x$s$n_estimations_crude), c(2, 2))
  f_ok <- .cp_flags(x$s, 1); f_bad <- .cp_flags(x$s, 2)
  # the consistent row: no alert, and the two routes are not opposed by the checks of one estimand
  expect_false(any(grepl("^\\[(DISCORDANT|UNUSUAL|INVALID)\\]", f_ok)))
  # the row whose t is that of another comparison: the message of two estimands, and only it
  e14 <- grep("^\\[DISCORDANT\\] Endpoint and change estimates differ beyond chance", f_bad, value = TRUE)
  expect_length(e14, 1L)
  expect_match(e14, "(means_sd) and", fixed = TRUE)
  expect_match(e14, "(student_t_change)", fixed = TRUE)
  expect_false(any(grepl("High dispersion|Zero CI overlap|Low CI overlap|Large min-max", f_bad)))
  # the gap in chance units: |g_endpoint - g_change| over sqrt(1/40 + 1/40)
  J <- .cp_j(78)
  g_end <- J * 2 / 5; g_chg <- J * 9.5 * sqrt(2 / 40)
  expect_match(e14, sprintf("%.1f times", abs(g_chg - g_end) / sqrt(2 / 40)), fixed = TRUE)
  # under the SD of the change with the correlation entered, the t is brought to the SD of the scores
  z <- .cp_flags(.cp_run(d, "g", pre_post_to_smd = "morris_dz")$s, 2)
  e14z <- grep("Endpoint and change estimates differ beyond chance", z, value = TRUE)
  expect_length(e14z, 1L)
  expect_match(e14z, "the change estimate brought to the SD of the scores with the pre-post correlation of the row (0.50)", fixed = TRUE)
  # without any known correlation under morris_dz the pair is not compared
  d0 <- d[, setdiff(names(d), c("r_pre_post_exp", "r_pre_post_nexp"))]
  z0 <- .cp_flags(.cp_run(d0, "g", pre_post_to_smd = "morris_dz")$s, 2)
  expect_false(any(grepl("differ beyond chance|High dispersion|CI overlap|Large min-max", z0)))
})

test_that("under morris_dz one group outside the band of correlations leaves the whole t as it stands", {
  # the SDs of the row give the exposed group a correlation of 0.9996 (an SD of the change of 0.2
  # beside SDs of 4.9 and 5.1), above what 40 participants give for a true correlation of 0.99
  d <- data.frame(study_id = "out", n_exp = 40, n_nexp = 40,
                  mean_exp = 12, mean_sd_exp = 5.1, mean_nexp = 10, mean_sd_nexp = 5.3,
                  mean_pre_sd_exp = 4.9, mean_pre_sd_nexp = 5.2,
                  mean_change_sd_exp = 0.2, mean_change_sd_nexp = 5, student_t_change = 9.5)
  for (ps in c(FALSE, TRUE)) {
    f <- .cp_flags(.cp_run(d, "g", pre_post_to_smd = "morris_dz", pool_sd = ps)$s)
    e14 <- grep("Endpoint and change estimates differ beyond chance", f, value = TRUE)
    expect_length(e14, 1L)
    expect_match(e14, "^\\[UNUSUAL\\]")
    # one SD of the change is pooled over the two groups whatever pool_sd says, so the route is
    # compared as it stands as a whole, never "that group"
    expect_match(e14, "so the change estimate is compared as it stands", fixed = TRUE, info = paste(ps))
    expect_false(grepl("that group is compared as it stands", e14, fixed = TRUE), info = paste(ps))
    expect_false(grepl("brought to the SD of the scores", e14, fixed = TRUE), info = paste(ps))
    expect_match(e14, "(exposed group)", fixed = TRUE, info = paste(ps))
    # the estimates compared are the route's own
    expect_match(e14, sprintf("and %s (student_t_change)", format(signif(.cp_j(78) * 9.5 * sqrt(2 / 40), 4))), fixed = TRUE)
  }
  # the same row with the correlations inside the band: brought to the SD of the scores
  d$mean_change_sd_exp <- 5
  f <- .cp_flags(.cp_run(d, "g", pre_post_to_smd = "morris_dz")$s)
  expect_true(any(grepl("the change estimate brought to the SD of the scores", f, fixed = TRUE)))
})

test_that("pool_sd = FALSE: the note of a pooled standardizer, in its two forms, by pool, and not under TRUE", {
  alone <- "[INFO] Pooled standardizer: a t or F comparing the two groups' changes does not identify the SD of each group (from %s), so this row divides the difference by one SD pooled across the groups although pool_sd = FALSE. The two constructions coincide only when a study's group SDs are equal"
  mixed <- "[INFO] Pooled standardizer: a t or F comparing the two groups' changes does not identify the SD of each group (from %s), so this row divides the difference by one SD pooled across the groups, while other rows in this pool standardize each group by its own SD (pool_sd = FALSE). The two constructions coincide only when a study's group SDs are equal"
  d <- .cp_four()
  d$r_pre_post_exp <- 0.6; d$r_pre_post_nexp <- 0.6
  x <- .cp_run(d, "g")
  for (k in 1:4) expect_true(sprintf(alone, .cp_routes[k]) %in% .cp_flags(x$s, k), info = .cp_routes[k])
  # the note on the two standardizations of a pre/post row is not written for these routes: they
  # give one value under both settings of pool_sd
  expect_false(any(grepl("Standardizations disagree", x$s$flags_crude, fixed = TRUE)))
  # beside rows that standardize each group by its own SD
  per_arm <- data.frame(study_id = c("mc", "pt"), n_exp = 30, n_nexp = 34,
                        mean_change_exp = c(-6.1, NA), mean_change_nexp = c(-2.4, NA),
                        mean_change_sd_exp = c(5.5, NA), mean_change_sd_nexp = c(5.9, NA),
                        paired_t_exp = c(NA, -6), paired_t_nexp = c(NA, -2.2),
                        r_pre_post_exp = 0.6, r_pre_post_nexp = 0.6, stringsAsFactors = FALSE)
  all_cols <- union(names(d), names(per_arm))
  fill <- function(z) { z[setdiff(all_cols, names(z))] <- NA; z[all_cols] }
  both <- rbind(fill(d), fill(per_arm))
  y <- .cp_run(both, "g")
  for (k in 1:4) expect_true(sprintf(mixed, .cp_routes[k]) %in% .cp_flags(y$s, k), info = .cp_routes[k])
  # the rows of the other routes do not carry it
  expect_false(any(grepl("Pooled standardizer", y$s$flags_crude[5:6])))
  # an endpoint row beside the t is no row standardized group by group
  endp <- data.frame(study_id = "ep", n_exp = 30, n_nexp = 34, mean_exp = 12, mean_sd_exp = 5,
                     mean_nexp = 10, mean_sd_nexp = 5)
  w <- .cp_run(rbind(fill(d[1, ]), fill(endp)), "g")
  expect_true(sprintf(alone, "student_t_change") %in% .cp_flags(w$s, 1))
  # by pool: the t rows of pool A stand alone, those of pool B sit beside the per-group rows
  both$outcome <- c("A", "A", "B", "B", "B", "B")
  g <- .cp_run(both, "g", flag_options = list(flag_group = "outcome"),
               sum_args = list(flag_options = list(flag_group = "outcome")))
  expect_true(any(startsWith(.cp_flags(g$s, 1), sub("\\. The two constructions.*$", "", sprintf(alone, "student_t_change")))))
  expect_false(any(grepl("while other rows in this pool", .cp_flags(g$s, 1), fixed = TRUE)))
  expect_true(any(grepl("while other rows in this pool standardize each group by its own SD", .cp_flags(g$s, 3), fixed = TRUE)))
  # under pool_sd = TRUE every row that can be pooled is: no note
  p <- .cp_run(both[, setdiff(names(both), "outcome")], "g", pool_sd = TRUE)
  expect_false(any(grepl("Pooled standardizer", p$s$flags_crude)))
  # and the estimate does not depend on pool_sd
  expect_equal(p$s$es_crude[1:4], y$s$es_crude[1:4], tolerance = 1e-12)
  expect_equal(p$s$se_crude[1:4], y$s$se_crude[1:4], tolerance = 1e-12)
  # there, the paired t row is told that the other rows use a pooled SD: the t of the changes is one
  only_t <- rbind(fill(d[1, ]), fill(per_arm[2, ]))
  pt <- .cp_run(only_t, "g", pool_sd = TRUE)
  expect_true(any(grepl("while other rows in this pool use an SD pooled across arms", .cp_flags(pt$s, 2), fixed = TRUE)))
  # the note is a cross-row one: silenced with them, and written under d and g only
  off <- .cp_run(d, "g", flag_options = list(enable_cross_row = FALSE),
                 sum_args = list(flag_options = list(enable_cross_row = FALSE)))
  expect_false(any(grepl("Pooled standardizer", off$s$flags_crude)))
  expect_false(any(grepl("Pooled standardizer", .cp_run(d, "md")$s$flags_crude)))
})

test_that("mixed standardizers: a t of the changes under morris_dz is on the metric of the change", {
  d <- data.frame(study_id = c("t", "ep"), n_exp = 30, n_nexp = 34, student_t_change = c(-2.6, NA),
                  mean_exp = c(NA, 12), mean_sd_exp = c(NA, 5), mean_nexp = c(NA, 10), mean_sd_nexp = c(NA, 5))
  f <- .cp_run(d, "g", pre_post_to_smd = "morris_dz")$s$flags_crude
  expect_match(f[1], "[INFO] Mixed SMD standardizers: this row is on the change-SD metric (d_z) (from student_t_change)", fixed = TRUE)
  expect_match(f[2], "[INFO] Mixed SMD standardizers: this row is on a raw-score-SD metric", fixed = TRUE)
  # under cooper the t is brought to the raw-score metric: no mix
  expect_false(any(grepl("Mixed SMD standardizers", .cp_run(d, "g")$s$flags_crude)))
})

test_that("the standard error floor reads the correlation of a t of the changes under cooper", {
  # d_rm at r = 0.995: its standard error carries sqrt(2 (1 - r)) = 0.1, and falls below the floor
  # of a two-group d or g at that sample size (0.5 / sqrt(N)), which the floor follows down
  d <- data.frame(study_id = "a", n_exp = 100, n_nexp = 100, student_t_change = 0.5,
                  r_pre_post_exp = 0.995, r_pre_post_nexp = 0.995)
  x <- .cp_run(d, "g")
  d_rm <- 0.5 * sqrt(2 / 100) * sqrt(0.01)
  expect_equal(x$s$se_crude, .cp_j(198) * sqrt(0.01 * (2 / 100) + d_rm^2 / 400), tolerance = 1e-8)
  expect_lt(x$s$se_crude, 0.5 / sqrt(200))
  expect_false(grepl("Implausibly small SE", ifelse(is.na(x$s$flags_crude), "", x$s$flags_crude), fixed = TRUE))
  # with the correlations left to the default of 0.8 the same statistic is above the floor too
  y <- .cp_run(d[, 1:4], "g")
  expect_false(grepl("Implausibly small SE", ifelse(is.na(y$s$flags_crude), "", y$s$flags_crude), fixed = TRUE))
})

test_that("guidance: the group sizes, the mean changes under md, a group of one, a t of 0 under md", {
  # the statistic alone: the two group sizes are asked for
  for (k in seq_along(.cp_routes)) {
    one <- stats::setNames(data.frame("a", c(-2.6, 6.76, .cp_p, .cp_p)[k]), c("study_id", .cp_routes[k]))
    g <- .cp_run(one, "g")$s$es_guidance_crude
    expect_match(g, "only add 'n_exp' + 'n_nexp'", fixed = TRUE, info = .cp_routes[k])
    one$n_exp <- 30
    expect_match(.cp_run(one, "g")$s$es_guidance_crude, "only add 'n_nexp'", fixed = TRUE, info = .cp_routes[k])
    # following the advice gives the estimate
    one$n_nexp <- 34
    expect_true(is.finite(.cp_run(one, "g")$s$es_crude), info = .cp_routes[k])
  }
  labs <- c("Two-group t of the mean changes", "Group by time interaction F of a mixed ANOVA",
            "Two-group t of the mean changes, p-value", "Group by time interaction F of a mixed ANOVA, p-value")
  expect_identical(unname(.method_descriptions()[.cp_routes]), labs)
  # under md the routes give the difference of the two mean changes: a complete row without them
  # is told so, and following the advice gives the estimate
  d <- .cp_four()
  m <- .cp_run(d, "md")
  expect_true(all(is.na(m$s$es_crude)))
  for (k in 1:4) {
    expect_identical(m$s$es_guidance_crude[k],
                     paste0(labs[k], " [complete input]: only add 'mean_change_exp' + 'mean_change_nexp'"))
  }
  d$mean_change_exp <- -6.1; d$mean_change_nexp <- -2.4
  m2 <- .cp_run(d, "md")
  expect_equal(m2$s$es_crude, rep(-3.7, 4), tolerance = 1e-10)
  expect_true(all(is.na(m2$s$es_guidance_crude) | !nzchar(m2$s$es_guidance_crude)))
  # one mean change entered: the other is asked for
  d1 <- .cp_four()[1, ]; d1$mean_change_exp <- -6.1
  expect_match(.cp_run(d1, "md")$s$es_guidance_crude, "only add 'mean_change_nexp'", fixed = TRUE)
  # a group of one participant: no estimate, and the cause is the message on that group (since the
  # answer to question 5 of the Mann-Whitney batch, 2026-11-29, a row with no summary of that group
  # says only that the group has one participant, not that its SD is undefined)
  o <- .cp_run(data.frame(study_id = "one", n_exp = 1, n_nexp = 34, student_t_change = -2.6), "g")
  expect_true(is.na(o$s$es_crude))
  expect_match(o$s$es_guidance_crude, "Two-group t of the mean changes [complete input] gives no effect size. n_exp = 1: a group of a single participant - verify the group size",
               fixed = TRUE)
  # under md, a t of 0 or a difference of 0 leaves the mean difference without a standard error
  z <- data.frame(study_id = c("t0", "d0", "p1"), n_exp = 30, n_nexp = 34,
                  student_t_change = c(0, -2.6, NA), student_t_change_pval = c(NA, NA, 1),
                  mean_change_exp = c(-6.1, 3, -6.1), mean_change_nexp = c(-2.4, 3, -2.4))
  zz <- .cp_run(z, "md")
  expect_true(all(is.na(zz$s$es_crude)))
  ne <- attr(zz$r, "no_estimate")
  expect_identical(ne$cause, rep("change_t_no_md_se", 3))
  expect_match(ne$note[1], "a statistic of exactly no difference (a t or an F of 0, a p-value of 1) gives it no standard error", fixed = TRUE)
  expect_match(ne$note[2], "a difference of 0 between the two mean changes gives it no standard error", fixed = TRUE)
  expect_true(all(grepl("[complete input] gives no effect size. 'student_t_change", zz$s$es_guidance_crude, fixed = TRUE)))
  expect_true(all(grepl("(it gives a standardized mean difference under measure = 'd')", ne$note, fixed = TRUE)))
  expect_true(all(is.finite(.cp_run(z, "d")$s$es_crude)))
  # a group of 2 keeps its g (one SD pooled on n_exp + n_nexp - 2 degrees of freedom): no line
  two <- .cp_run(data.frame(study_id = "two", n_exp = 2, n_nexp = 34, student_t_change = -2.6), "g")
  expect_true(is.finite(two$s$es_crude))
  expect_identical(nrow(attr(two$r, "no_estimate")), 0L)
})

test_that("guidance: an advice on these routes is replayed with values the row allows", {
  # the routes the replay calls, and the standardizer convert_df() gives them
  expect_true(all(paste0("es_from_", .cp_routes) %in% .guidance_pre_post_restricted()$routes))
  expect_identical(unname(.guidance_route_of()[.cp_routes]), paste0("es_from_", .cp_routes))
  for (k in seq_along(.cp_routes)) {
    row <- stats::setNames(list(c(-2.6, 6.76, .cp_p, .cp_p)[k], 30), c(.cp_routes[k], "n_exp"))
    # the size asked for, built around the row: the advice gives the measure and is kept
    expect_true(.guidance_replay_gives(.cp_routes[k], row, "n_nexp", "g"), info = .cp_routes[k])
    # beside a group of one participant nothing can be given: the advice would be withdrawn
    row$n_exp <- 1
    expect_false(.guidance_replay_gives(.cp_routes[k], row, "n_nexp", "g"), info = .cp_routes[k])
  }
  # the two mean changes asked for under md beside a negative t are built on its side
  v <- .guidance_replay_values(c("mean_change_exp", "mean_change_nexp"), list(student_t_change = -2.6, n_exp = 30, n_nexp = 34))
  expect_lt(v$mean_change_exp - v$mean_change_nexp, 0)
  expect_true(.guidance_replay_gives("student_t_change", list(student_t_change = -2.6, n_exp = 30, n_nexp = 34),
                                     c("mean_change_exp", "mean_change_nexp"), "md"))
  v1 <- .guidance_replay_values("mean_change_nexp", list(student_t_change = -2.6, mean_change_exp = -1, n_exp = 30, n_nexp = 34))
  expect_gt(v1$mean_change_nexp, -1)
  expect_true(.guidance_replay_gives("student_t_change", list(student_t_change = -2.6, mean_change_exp = -1, n_exp = 30, n_nexp = 34),
                                     "mean_change_nexp", "md"))
  # and a t asked for beside two mean changes has the sign of their difference
  v2 <- .guidance_replay_values("student_t_change", list(mean_change_exp = -6, mean_change_nexp = -2))
  expect_lt(v2$student_t_change, 0)
})

test_that("pool_arms(): the statistics of a comparison are not pooled, and not kept beside a divided arm", {
  d <- data.frame(study_id = c("s1", "s1"), n_exp = c(20, 25), n_nexp = c(40, 40),
                  mean_change_exp = c(-6, -5), mean_change_sd_exp = c(5, 5.5),
                  mean_change_nexp = c(-2, -2), mean_change_sd_nexp = c(6, 6),
                  student_t_change = c(-2.6, -2.1), anova_f_change = c(6.76, 4.41),
                  student_t_change_pval = c(0.012, 0.04), anova_f_change_pval = c(0.012, 0.04),
                  reverse_student_t_change = c(FALSE, FALSE), stringsAsFactors = FALSE)
  d$pool_side <- "exp"
  w <- character(0)
  p <- withCallingHandlers(pool_arms(d, "study_id", "pool_side", method = "pool"),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_identical(nrow(p), 1L)
  for (cl in .cp_routes) {
    expect_true(is.na(p[[cl]]), info = cl)
    expect_true(any(grepl(paste0("'", cl, "'"), w, fixed = TRUE) | grepl(paste0("\\b", cl, "\\b"), w)), info = cl)
  }
  # the pooled row still has its estimate from the pooled mean changes
  expect_true(is.finite(.cp_run(p, "g", flags = FALSE, guidance = FALSE)$s$es_crude))
  expect_false(.cp_run(p, "g", flags = FALSE, guidance = FALSE)$s$info_used_crude %in% .cp_routes)
  # split: the shared group (the one pool_side does not name) is divided, so a statistic computed
  # on its whole size goes
  w2 <- character(0)
  s <- withCallingHandlers(pool_arms(d, "study_id", "pool_side", method = "split"),
                           warning = function(c) { w2 <<- c(w2, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_identical(nrow(s), 2L)
  expect_identical(s$n_nexp, c(20, 20))
  for (cl in .cp_routes) {
    expect_true(all(is.na(s[[cl]])), info = cl)
    expect_true(any(grepl(cl, w2, fixed = TRUE)), info = cl)
  }
  # the direction flags of a comparison are settings: kept as entered
  expect_identical(as.logical(s$reverse_student_t_change), c(FALSE, FALSE))
  expect_true(all(.cp_routes %in% .pool_comparison_cols()))
})

test_that("the sheets and the table of input data list the columns where a route reads them", {
  cols <- c(.cp_routes, paste0("reverse_", .cp_routes))
  sheet <- function(m, type) names(suppressMessages(data_extraction_sheet(measure = m, type_of_measure = type,
                                                                          extension = "data.frame", verbose = FALSE)))
  for (m in c("d", "g", "md")) for (ty in c("natural", "natural+converted")) {
    expect_true(all(cols %in% sheet(m, ty)), info = paste(m, ty))
  }
  for (m in c("or", "r", "z")) {
    expect_true(all(cols %in% sheet(m, "natural+converted")), info = m)
    expect_false(any(cols %in% sheet(m, "natural")), info = m)
  }
  expect_true(all(cols %in% sheet("all", "natural")))
  # two groups: not on the within-group sheets, nor where no route gives the measure
  for (m in c("dw", "gw", "mdw", "rr", "rd", "nnt", "irr", "prop", "alpha")) {
    expect_false(any(cols %in% sheet(m, "natural+converted")), info = m)
  }
  # each column has its own description, the flags as logical and the statistics as numeric
  sh <- suppressMessages(data_extraction_sheet(measure = "d", extension = "data.frame", verbose = FALSE))
  for (cl in .cp_routes) {
    expect_match(as.character(sh[[cl]][1]), "- numeric$", info = cl)
    expect_match(as.character(sh[[paste0("reverse_", cl)]][1]), "- logical$", info = cl)
  }
  expect_match(as.character(sh$student_t_change[1]), "comparing the mean changes")
  expect_match(as.character(sh$anova_f_change[1]), "group by time interaction")
  # the table of input data: one row per route, under the card of the input page
  tab <- suppressMessages(see_input_data(measure = "all", extension = "data.frame"))
  expect_identical(nrow(tab), 104L)
  rows <- tab[match(.cp_routes, tab$hierarch_name), ]
  expect_false(anyNA(rows$hierarch_name))
  expect_identical(as.character(rows$list_input_data),
                   rep("Two groups: t or F comparing the changes. https://metaconvert.org/input.html", 4))
  expect_identical(as.character(rows$corresponding_R_function), paste0("es_from_", .cp_routes, "()"))
  expect_identical(as.character(rows$natural_effect_size_measure), rep("D+G+MD", 4))
  expect_identical(as.character(rows$adjusted_input_data), rep("Non-adjusted", 4))
  for (m in c("d", "g", "md")) {
    expect_true(all(.cp_routes %in% suppressMessages(see_input_data(measure = m, extension = "data.frame"))$hierarch_name), info = m)
  }
  expect_true(all(.cp_routes %in% suppressMessages(see_input_data(measure = "or", type_of_measure = "natural+converted",
                                                                  extension = "data.frame"))$hierarch_name))
})

test_that("es_formulas() varies the standardizer, the variance and the correlation formula for these rows", {
  d <- .cp_four()
  d$r_pre_post_exp <- 0.6; d$r_pre_post_nexp <- 0.6
  r <- .cp_q(convert_df(d, measure = "g", verbose = FALSE))
  ef <- as.data.frame(.cp_q(es_formulas(r)))
  expect_true(all(c("pre_post_to_smd", "smd_var") %in% ef$parameter))
  pp <- ef[ef$parameter == "pre_post_to_smd", ]
  expect_true(all(1:4 %in% pp$row_id))
  # d_z against d_rm at r = 0.6: the ratio of the two estimates is sqrt(2 (1 - 0.6))
  one <- pp[pp$row_id == 1, ]
  es_dz <- one$es[one$formula == "morris_dz"]; es_rm <- one$es[one$formula %in% c("morris_drm", "bonett")][1]
  expect_equal(es_rm / es_dz, sqrt(0.8), tolerance = 1e-3)
  rz <- .cp_q(convert_df(d, measure = "z", verbose = FALSE))
  efz <- as.data.frame(.cp_q(es_formulas(rz)))
  expect_true("smd_to_cor" %in% efz$parameter)
  expect_true(all(1:4 %in% efz$row_id[efz$parameter == "smd_to_cor"]))
})
