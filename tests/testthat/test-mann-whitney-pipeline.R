## The Mann-Whitney routes through convert_df(), summary(), the checks, the guidance, pool_arms(),
## the sheets and es_formulas() (2026-11-29).
## The columns mann_whitney_z, mann_whitney_u, mann_whitney_pval and mann_whitney_z_change did not
## exist before this batch: on the tree before it every block fails (the rows have no estimate, the
## columns are on no sheet, the functions do not exist). The expected numbers are formulas written
## here.

skip_on_cran()

.mp_q <- function(e) suppressWarnings(suppressMessages(e))
.mp_run <- function(d, measure = "g", ..., flags = TRUE, guidance = TRUE, sum_args = list()) {
  r <- .mp_q(convert_df(d, measure = measure, verbose = FALSE, ...))
  s <- .mp_q(do.call(summary, c(list(r, flags = flags, guidance = guidance), sum_args)))
  list(r = r, s = s)
}
.mp_flags <- function(s, i = 1) trimws(strsplit(ifelse(is.na(s$flags_crude[i]), "", s$flags_crude[i]), "; ", fixed = TRUE)[[1]])
.mp_j <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
.mp_routes <- c("mann_whitney_z", "mann_whitney_u", "mann_whitney_pval", "mann_whitney_z_change")
# one test, z = 2.2 at 7 and 5 participants (Sandiford), entered by each of the statistics
.mp_U <- 35 / 2 - 2.2 * sqrt(35 * 13 / 12)
.mp_four <- function() {
  data.frame(study_id = c("z", "u", "p", "zc"), n_exp = 7, n_nexp = 5,
             mann_whitney_z = c(-2.2, NA, NA, NA), mann_whitney_u = c(NA, .mp_U, NA, NA),
             mann_whitney_pval = c(NA, NA, 2 * stats::pnorm(-2.2), NA),
             mann_whitney_z_change = c(NA, NA, NA, 2.2), stringsAsFactors = FALSE)
}
.mp_d <- function(abs_z, ne, nn) {
  N <- ne + nn; m <- N - 2; r <- abs_z / sqrt(N)
  r * sqrt(m / ne + m / nn) / sqrt(1 - r^2)
}

test_that("convert_df() reads the four statistics under d, g, or, r and z, as the direct calls do", {
  d <- .mp_four()
  d_exp <- .mp_d(2.2, 7, 5)
  for (m in c("d", "g", "or", "r", "z")) {
    x <- .mp_run(d, m, pre_post_to_smd = "morris_dz", flags = FALSE, guidance = FALSE)
    expect_identical(as.character(x$s$info_used_crude), .mp_routes, info = m)
    direct <- list(es_from_mann_whitney_z(-2.2, 7, 5), es_from_mann_whitney_u(.mp_U, 7, 5),
                   es_from_mann_whitney_pval(2 * stats::pnorm(-2.2), 7, 5),
                   es_from_mann_whitney_z_change(2.2, 7, 5, pre_post_to_smd = "morris_dz"))
    col <- switch(m, d = "d", g = "g", or = "logor", r = "r", z = "z")
    want <- vapply(direct, function(e) e[[col]], 1)
    got <- if (m == "or") log(x$s$es_crude) else x$s$es_crude
    expect_equal(got, want, tolerance = 1e-10, info = m)
  }
  expect_equal(.mp_run(d, "d", flags = FALSE, guidance = FALSE)$s$es_crude[1:3], rep(d_exp, 3), tolerance = 1e-10)
  # under the default standardizer the z of the changes is on the raw-score metric, r = 0.8
  expect_equal(.mp_run(d, "d", flags = FALSE, guidance = FALSE)$s$es_crude[4], d_exp * sqrt(0.4), tolerance = 1e-10)
  # the |z| each route read, on each row of the data
  rec <- attr(.mp_q(convert_df(d, measure = "g", verbose = FALSE)), "mann_whitney_z")
  # (and the U and the p-value of a test of the changes, 2026-12-01)
  expect_identical(names(rec), c(.mp_routes, "mann_whitney_u_change", "mann_whitney_pval_change"))
  expect_equal(rec$mann_whitney_z, c(2.2, NA, NA, NA))
  expect_equal(rec$mann_whitney_u[2], 2.2, tolerance = 1e-12)
  expect_equal(rec$mann_whitney_pval[3], 2.2, tolerance = 1e-10)
  expect_equal(rec$mann_whitney_z_change, c(NA, NA, NA, 2.2))
})

test_that("the hierarchy has 104 methods, the routes of ranks at the end, and no selection moves", {
  d <- .mp_four()
  for (m in c("d", "g", "md", "or", "r", "z")) {
    r <- .mp_q(convert_df(d, measure = m, verbose = FALSE))
    # 104 since the adjusted means at both times, 102 since the routes of a slope, after them all (2026-12-31); 98 since the eta squared of an interaction (2026-12-31); 97 since the ordered categories, 96
    # since the adjusted results with unadjusted SDs (2026-12-29), both after the ranks;
    # 93 since the routes of the d, the md and the U and p of a Mann-Whitney test of the changes
    # (2026-12-01), 86 before
    expect_length(r, 104L)
    ord <- vapply(r, function(fr) as.character(unique(fr$info_used)[1]), "")
    k <- match(.mp_routes, ord)
    expect_identical(k, k[1] + 0:3, info = m)
    # right after every route that gives the measure: the adjusted user value, or the ANCOVA routes
    # (the last of these are the adjusted means at both times, 2026-12-31)
    prev <- unname(ord[k[1] - 1L])
    expect_true(prev %in% c("user_input_adj", "ancova_means_plot", "ancova_means_ci_pre_post"), info = paste(m, prev))
  }
  # below the line under the measures they do not give, and the within-group lists keep their 11
  for (m in c("rr", "rd", "nnt", "irr", "logvr")) {
    r <- .mp_q(convert_df(d, measure = m, verbose = FALSE))
    expect_length(r, 104L)
    ord <- vapply(r, function(fr) as.character(unique(fr$info_used)[1]), "")
    expect_identical(unname(tail(ord, 10)), c(.mp_routes, "mann_whitney_u_change", "mann_whitney_pval_change",
                                               metaConvert:::.slope_routes()), info = m)
  }
  for (m in c("dw", "gw", "mdw")) expect_length(.mp_q(convert_df(d, measure = m, verbose = FALSE)), 11L)
  # a row that had an estimate keeps it, whatever comes after it: endpoint means, a 2x2 table, a
  # correlation, an ANCOVA, a user value, each beside a Mann-Whitney z of the same comparison
  rows <- list(
    data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_exp = 12, mean_nexp = 10, mean_sd_exp = 4, mean_sd_nexp = 4),
    data.frame(study_id = "a", n_cases_exp = 12, n_controls_exp = 18, n_cases_nexp = 6, n_controls_nexp = 24, n_exp = 30, n_nexp = 30),
    data.frame(study_id = "a", pearson_r = 0.3, n_sample = 60, n_exp = 30, n_nexp = 30),
    data.frame(study_id = "a", n_exp = 30, n_nexp = 30, ancova_t = 2.4, n_cov_ancova = 1, cov_outcome_r = 0.5),
    data.frame(study_id = "a", n_exp = 30, n_nexp = 30, user_es_crude = 0.4, user_se_crude = 0.26,
               user_es_original_measure_crude = "g"))
  for (b in rows) for (m in c("d", "g", "or", "r", "z")) for (sa in c("crude", "paired", "adjusted")) {
    with_mw <- b; with_mw$mann_whitney_z <- 3.1; with_mw$mann_whitney_z_change <- 3.1
    a1 <- .mp_run(with_mw, m, selection_auto = sa, flags = FALSE, guidance = FALSE, split_adjusted = FALSE)$s
    a0 <- .mp_run(b, m, selection_auto = sa, flags = FALSE, guidance = FALSE, split_adjusted = FALSE)$s
    info <- paste(names(b)[2], m, sa)
    expect_identical(as.character(a1$info_used), as.character(a0$info_used), info = info)
    expect_equal(a1$es, a0$es, tolerance = 1e-12, info = info)
    expect_equal(a1$se, a0$se, tolerance = 1e-12, info = info)
  }
  # with a user hierarchy the routes are named like the others
  h <- .mp_run(cbind(rows[[1]], mann_whitney_u = 600), "d", es_selected = "hierarchy",
               hierarchy = "mann_whitney_u > means_sd", flags = FALSE, guidance = FALSE)$s
  expect_identical(as.character(h$info_used_crude), "mann_whitney_u")
  # the z of the changes is not read before the pre/post means (QH6): not a route of the change family
  r <- .mp_q(convert_df(d, measure = "g", verbose = FALSE))
  expect_false(any(.mp_routes %in% attr(r, "prefer_change")$change))
})

test_that("under md, dw, gw, mdw, rr, rd and nnt the statistics give nothing and are not proposed", {
  d <- .mp_four()
  for (m in c("md", "dw", "gw", "mdw", "rr", "rd", "nnt")) {
    x <- .mp_run(d, m)
    expect_true(all(is.na(x$s$es_crude)), info = m)
    expect_false(any(grepl("Mann-Whitney", x$s$es_guidance_crude)), info = m)
    expect_false(any(grepl("rank test", x$s$flags_crude)), info = m)
  }
  # and the guidance offers them where they give the measure
  one <- data.frame(study_id = "a", mann_whitney_u = 6)
  expect_match(.mp_run(one, "g")$s$es_guidance_crude, "Mann-Whitney U \\[complete input\\]: only add 'n_exp' \\+ 'n_nexp'")
  one_zc <- data.frame(study_id = "a", mann_whitney_z_change = 2.2, n_exp = 7)
  expect_match(.mp_run(one_zc, "z")$s$es_guidance_crude, "Mann-Whitney z of the changes \\[complete input\\]: only add 'n_nexp'")
})

test_that("reverse_* through convert_df(): each column reverses its own route, under every measure", {
  base <- .mp_four()
  for (k in seq_along(.mp_routes)) {
    rv <- base
    rv[[paste0("reverse_", .mp_routes[k])]] <- TRUE
    for (m in c("d", "g", "or", "r", "z")) {
      a <- .mp_run(base, m, flags = FALSE, guidance = FALSE)$s
      b <- .mp_run(rv, m, flags = FALSE, guidance = FALSE)$s
      # every row has its estimate, from its own route
      expect_true(all(is.finite(a$es_crude)) && all(is.finite(b$es_crude)), info = paste(.mp_routes[k], m))
      expect_identical(as.character(b$info_used_crude), .mp_routes, info = paste(.mp_routes[k], m))
      for (i in seq_along(.mp_routes)) {
        info <- paste(.mp_routes[k], m, i)
        if (m == "or") {
          expect_equal(log(b$es_crude[i]), if (i == k) -log(a$es_crude[i]) else log(a$es_crude[i]), tolerance = 1e-10, info = info)
          expect_equal(log(b$es_ci_lo_crude[i]), if (i == k) -log(a$es_ci_up_crude[i]) else log(a$es_ci_lo_crude[i]),
                       tolerance = 1e-10, info = info)
        } else {
          expect_equal(b$es_crude[i], if (i == k) -a$es_crude[i] else a$es_crude[i], tolerance = 1e-10, info = info)
          expect_equal(b$es_ci_lo_crude[i], if (i == k) -a$es_ci_up_crude[i] else a$es_ci_lo_crude[i],
                       tolerance = 1e-10, info = info)
        }
        expect_equal(b$se_crude[i], a$se_crude[i], tolerance = 1e-12, info = info)
      }
    }
  }
  # NA is FALSE, and the flag of another route does not reach these routes
  na <- base; na$reverse_mann_whitney_z <- NA; na$reverse_student_t <- TRUE; na$reverse_pt_bis_r <- TRUE
  expect_equal(.mp_run(na, "g", flags = FALSE, guidance = FALSE)$s$es_crude,
               .mp_run(base, "g", flags = FALSE, guidance = FALSE)$s$es_crude, tolerance = 1e-12)
  # the flag of a rank test does not reach a parametric route of its row
  mix <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_exp = 12, mean_nexp = 10, mean_sd_exp = 4,
                    mean_sd_nexp = 4, mann_whitney_z = 2, reverse_mann_whitney_z = TRUE)
  s <- .mp_run(mix, "g", flags = FALSE, guidance = FALSE)$s
  expect_identical(as.character(s$info_used_crude), "means_sd")
  expect_gt(s$es_crude, 0)
})

test_that("the input checks: a U above n_exp n_nexp, a z above sqrt(N - 1), p = 0, p above 1, a negative U, infinite", {
  v <- function(d, ...) attr(.mp_q(convert_df(d, measure = "g", verbose = FALSE, ...)), "input_validation")
  d <- data.frame(study_id = "a", n_exp = 7, n_nexp = 5, mann_whitney_u = 40)
  msg <- v(d)
  expect_match(msg, "[INVALID] 'mann_whitney_u' = 40 is above n_exp x n_nexp = 35, the largest U two groups of 7 and 5 allow, set to missing. A sum of ranks, such as the Wilcoxon W of SPSS, entered as U gives such a value", fixed = TRUE)
  msg_f <- v(d, correct_inputs = FALSE)
  expect_match(msg_f, "the largest U two groups of 7 and 5 allow. A sum of ranks", fixed = TRUE)
  x <- .mp_run(d, "g", correct_inputs = FALSE)
  expect_true(is.na(x$s$es_crude))
  expect_true(any(grepl("mann_whitney_u", x$s$es_guidance_crude)))
  z <- data.frame(study_id = "a", n_exp = 7, n_nexp = 5, mann_whitney_z = c(3.9, -3.32), mann_whitney_z_change = c(NA, 3.9))
  mz <- v(z)
  expect_match(mz[1], "[INVALID] 'mann_whitney_z' = 3.9: |z| is above sqrt(N - 1) = 3.32, the largest Mann-Whitney z two groups of 7 and 5 allow, set to missing", fixed = TRUE)
  # a z at the bound to its printed decimals is not refused
  expect_false(grepl("'mann_whitney_z'", mz[2], fixed = TRUE))
  expect_match(mz[2], "[INVALID] 'mann_whitney_z_change' = 3.9: |z| is above sqrt(N - 1)", fixed = TRUE)
  p <- data.frame(study_id = c("a", "b", "c"), n_exp = 7, n_nexp = 5, mann_whitney_pval = c(0, 1.2, -0.01),
                  mann_whitney_u = c(NA, NA, -2))
  mp <- v(p)
  expect_match(mp[1], "[INVALID] 'mann_whitney_pval' = 0: a p-value of 0 inverts to an infinite test statistic", fixed = TRUE)
  expect_match(mp[2], "'mann_whitney_pval'", fixed = TRUE)
  expect_match(mp[2], "[INVALID]", fixed = TRUE)
  expect_match(mp[3], "'mann_whitney_u'", fixed = TRUE)
  inf <- data.frame(study_id = "a", n_exp = 7, n_nexp = 5, mann_whitney_z = Inf)
  expect_match(v(inf, correct_inputs = FALSE), "Non-finite", fixed = TRUE)
  expect_true(is.na(.mp_run(inf, "g", correct_inputs = FALSE)$s$es_crude))
})

test_that("an exact p-value beyond the normal approximation: no estimate above sqrt(N - 1), an overstated one below", {
  d <- data.frame(study_id = c("a", "b"), n_exp = c(10, 6), n_nexp = c(10, 6), mann_whitney_pval = c(1.1e-05, 0.0022))
  x <- .mp_run(d, "g")
  msg <- attr(x$r, "input_validation")
  expect_match(msg[1], "[UNUSUAL] 'mann_whitney_pval' = 0.000011 gives |z| = 4.40, above sqrt(N - 1) = 4.36, the largest z the normal approximation of a Mann-Whitney test of two groups of 10 and 10 reaches: probably an exact p-value near complete separation. It gives no effect size, enter U or z if the study reports them", fixed = TRUE)
  expect_match(msg[2], "[UNUSUAL] 'mann_whitney_pval' = 0.0022 gives |z| = 3.06, above 2.88, the largest z a Mann-Whitney test of two groups of 6 and 6 reaches without tied scores: probably an exact p-value near complete separation, which overstates the effect size", fixed = TRUE)
  # the data are kept, the first row has no estimate and its cause is that message, the second keeps its estimate
  expect_equal(attr(x$r, "raw_data")$mann_whitney_pval, c(1.1e-05, 0.0022))
  expect_true(is.na(x$s$es_crude[1]))
  expect_match(x$s$es_guidance_crude[1], "exact p-value near complete separation", fixed = TRUE)
  expect_true(is.finite(x$s$es_crude[2]))
  expect_equal(x$s$es_crude[2], es_from_mann_whitney_pval(0.0022, 6, 6)$g, tolerance = 1e-12)
  # the bound of the route and that of the check are one function: the route refuses exactly the rows named
  rt <- es_from_mann_whitney_pval(c(1.1e-05, 0.0022), c(10, 6), c(10, 6))
  expect_identical(is.na(rt$d), c(TRUE, FALSE))
  # a z in the zone of tied scores is legitimate (a test corrected for many ties): not named
  zt <- data.frame(study_id = "a", n_exp = 6, n_nexp = 6, mann_whitney_z = 3.1)
  expect_false(grepl("mann_whitney_z", attr(.mp_q(convert_df(zt, measure = "g", verbose = FALSE)), "input_validation")))
})

test_that("the direction of a significant test against the medians (the means and the mean changes are not read)", {
  v <- function(d, m = "g") attr(.mp_q(convert_df(d, measure = m, verbose = FALSE)), "input_validation")
  base <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mann_whitney_u = 300, med_exp = 12, med_nexp = 15)
  # U = 300 at 30 and 30: |z| = 2.22, significant, effect positive, medians -3
  for (m in c("d", "g", "or", "r", "z")) {
    expect_match(v(base, m), "[UNUSUAL] Direction of 'mann_whitney_u': the effect size is positive while 'med_exp' - 'med_nexp' = -3, and the test is significant (|z| = 2.22). The sign of a rank test is read from 'reverse_mann_whitney_u' alone: check it, unless the two groups differ in shape, as skewed or zero-inflated scores can", fixed = TRUE, info = m)
  }
  expect_identical(v(base, "md"), "")
  # with the reverse flag the effect is negative, as the medians: nothing
  rv <- base; rv$reverse_mann_whitney_u <- TRUE
  expect_identical(v(rv), "")
  # not significant: nothing (U = 360, |z| = 1.33)
  ns <- base; ns$mann_whitney_u <- 360
  expect_identical(v(ns), "")
  # equal medians: nothing
  eq <- base; eq$med_nexp <- 12
  expect_identical(v(eq), "")
  # Re-pinned on purpose (lot 2 of 2.0.2, yG-05, decided by the maintainer on 2026-12-01): the means are
  # not read, read by a route or not (when the groups differ in shape the means and the ranks go two ways
  # on correct data, 1.4% to 9.8% of correct rows named even at 1%), nor the mean changes beside the z of
  # the changes
  mm <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mann_whitney_z = 2.5, mean_exp = 10, mean_nexp = 12)
  expect_false(grepl("Direction of 'mann_whitney_z'", v(mm), fixed = TRUE))
  # the means read by a route (with their SDs): the checks after the computation compare the two
  mm_read <- mm; mm_read$mean_sd_exp <- 4; mm_read$mean_sd_nexp <- 4
  expect_false(grepl("Direction of 'mann_whitney_z'", v(mm_read), fixed = TRUE))
  # the z of the changes against the mean changes
  zc <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mann_whitney_z_change = 2.5,
                   mean_change_exp = -3, mean_change_nexp = 1)
  expect_false(grepl("Direction of 'mann_whitney_z_change'", v(zc), fixed = TRUE))
  # one function for the condition: the check reads the |z| the route read
  expect_identical(.mann_whitney_significant(2.22), TRUE)
})

test_that("the checks after the computation: no route of ranks against another, but its direction when significant", {
  # the means and the z of one sample, which differ beyond the overlap threshold: no Low CI overlap,
  # no E14, no dispersion or range message
  d <- data.frame(study_id = "a", n_exp = 12, n_nexp = 12, mean_exp = 12, mean_nexp = 10, mean_sd_exp = 3,
                  mean_sd_nexp = 3, mann_whitney_z = 2.6)
  for (m in c("d", "g", "or", "r", "z")) {
    f <- .mp_flags(.mp_run(d, m)$s)
    expect_false(any(grepl("CI overlap|dispersion|min-max|differ beyond chance|Direction disagreement", f)),
                 info = paste(m, paste(f, collapse = " | ")))
  }
  # a forgotten reverse_* on a significant test: E5 names the two directions
  rv <- d; rv$reverse_mann_whitney_z <- TRUE
  f <- .mp_flags(.mp_run(rv, "g")$s)
  expect_true(any(grepl("^\\[DISCORDANT\\] Direction disagreement", f)))
  expect_true(any(grepl("mann_whitney_z", f[grepl("Direction disagreement", f)])))
  # the same with a test that is not significant: E5 does not read the pair
  ns <- rv; ns$mann_whitney_z <- 1.5
  expect_false(any(grepl("Direction disagreement", .mp_flags(.mp_run(ns, "g")$s))))
  # without the record of the |z| (an object of an earlier version), E5 does not read such a pair
  r <- .mp_q(convert_df(rv, measure = "g", verbose = FALSE))
  attr(r, "mann_whitney_z") <- NULL
  s <- .mp_q(summary(r))
  expect_false(any(grepl("Direction disagreement", .mp_flags(s))))
  # two parametric routes of the row are still compared with each other
  two <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_exp = 12, mean_nexp = 10, mean_sd_exp = 3,
                    mean_sd_nexp = 3, student_t = -2.5, mann_whitney_z = 2.6)
  expect_true(any(grepl("Direction disagreement", .mp_flags(.mp_run(two, "g")$s))))
})

test_that("the note of a rank test on every row its route gives, under the measures it gives", {
  d <- .mp_four()
  for (m in c("d", "g", "or", "r", "z")) {
    s <- .mp_run(d, m)$s
    for (i in 1:4) {
      expect_true(any(grepl(paste0("^\\[INFO\\] Effect size from a rank test \\(from ", .mp_routes[i], "\\): the conversion assumes normal scores"),
                            .mp_flags(s, i))), info = paste(m, i))
    }
  }
  # not on a row whose estimate comes from another route
  mix <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_exp = 12, mean_nexp = 10, mean_sd_exp = 4,
                    mean_sd_nexp = 4, mann_whitney_z = 2)
  expect_false(any(grepl("rank test", .mp_flags(.mp_run(mix, "g")$s))))
  # and on every row of the route view
  sv <- .mp_run(mix, "g", main_es = FALSE)$s
  expect_match(sv$flags[sv$info_used %in% "mann_whitney_z"], "Effect size from a rank test", fixed = TRUE)
  expect_false(grepl("rank test", sv$flags[sv$info_used %in% "means_sd"], fixed = TRUE))
})

test_that("the z of the changes: the note of a default r, the pooled standardizer, the r-free metric", {
  zc <- data.frame(study_id = c("a", "b"), n_exp = 30, n_nexp = 30, mann_whitney_z_change = 2.5,
                   mean_change_exp = c(NA, -6), mean_change_sd_exp = c(NA, 5), mean_change_nexp = c(NA, -2),
                   mean_change_sd_nexp = c(NA, 6))
  s <- .mp_run(zc[1, ], "g")$s
  expect_true(any(grepl("Default r_pre_post = 0.8 used", .mp_flags(s))))
  expect_true(any(grepl("^\\[INFO\\] Pooled standardizer: a Mann-Whitney test comparing the two groups' changes does not identify the SD of each group \\(from mann_whitney_z_change\\)", .mp_flags(s))))
  # with r entered: no note on r
  zr <- zc[1, ]; zr$r_pre_post_exp <- 0.6; zr$r_pre_post_nexp <- 0.6
  expect_false(any(grepl("Default r_pre_post", .mp_flags(.mp_run(zr, "g")$s))))
  # under pool_sd = TRUE no note of the pooled standardizer
  expect_false(any(grepl("Pooled standardizer", .mp_flags(.mp_run(zc[1, ], "g", pool_sd = TRUE)$s))))
  # the bonett standardizer of the row is replaced by cooper, as for every statistic of the changes
  m <- character(0)
  withCallingHandlers(suppressWarnings(convert_df(zc[1, ], measure = "g", verbose = TRUE)),
                      message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") })
  expect_true(any(grepl("pre_post_to_smd = 'bonett' requires separate pre/post SDs", m, fixed = TRUE)))
  # under morris_dz the estimate does not read r
  a <- .mp_run(zc[1, ], "d", pre_post_to_smd = "morris_dz", flags = FALSE, guidance = FALSE)$s
  b <- .mp_run(zr, "d", pre_post_to_smd = "morris_dz", flags = FALSE, guidance = FALSE)$s
  expect_equal(a$es_crude, b$es_crude, tolerance = 1e-12)
  expect_equal(a$es_crude, .mp_d(2.5, 30, 30), tolerance = 1e-10)
})

test_that("the reminder of the direction, under the measures the routes give", {
  d <- .mp_four()
  w <- function(m) {
    out <- character(0)
    withCallingHandlers(suppressMessages(convert_df(d, measure = m, verbose = TRUE)),
                        warning = function(c) { out <<- c(out, conditionMessage(c)); invokeRestart("muffleWarning") })
    out
  }
  for (m in c("d", "g", "or", "r", "z")) {
    expect_true(any(grepl("The sign of a Mann-Whitney z, U or p-value is not read", w(m), fixed = TRUE)), info = m)
  }
  for (m in c("md", "rr")) expect_false(any(grepl("Mann-Whitney", w(m), fixed = TRUE)), info = m)
  # the reminder of the other statistics without a sign is not shown for them alone
  expect_false(any(grepl("cannot be negative", w("g"), fixed = TRUE)))
})

test_that("guidance: the group sizes, a statistic refused, a complete row without an estimate", {
  one <- data.frame(study_id = c("z", "p"), mann_whitney_z = c(2.2, NA), mann_whitney_pval = c(NA, 0.03), n_exp = c(7, NA))
  s <- .mp_run(one, "g")$s
  expect_match(s$es_guidance_crude[1], "Mann-Whitney z [complete input]: only add 'n_nexp'", fixed = TRUE)
  expect_match(s$es_guidance_crude[2], "Mann-Whitney p-value [complete input]: only add 'n_exp' + 'n_nexp'", fixed = TRUE)
  # a z above its bound under correct_inputs = FALSE: the cause is named
  big <- data.frame(study_id = "a", n_exp = 7, n_nexp = 5, mann_whitney_z = 3.9)
  g <- .mp_run(big, "g", correct_inputs = FALSE)$s$es_guidance_crude
  expect_match(g, "Mann-Whitney z [complete input] gives no effect size", fixed = TRUE)
  expect_match(g, "sqrt(N - 1)", fixed = TRUE)
})

test_that("pool_arms(): the statistics of a comparison are not pooled, and not kept beside a divided arm", {
  d <- data.frame(study_id = c("s1", "s1"), n_exp = c(20, 25), n_nexp = c(40, 40),
                  mean_exp = c(12, 13), mean_sd_exp = c(4, 4), mean_nexp = c(10, 10), mean_sd_nexp = c(4, 4),
                  mann_whitney_z = c(2.1, 2.4), mann_whitney_u = c(250, 300), mann_whitney_pval = c(0.036, 0.016),
                  mann_whitney_z_change = c(2, 2.2), reverse_mann_whitney_z = c(FALSE, FALSE), stringsAsFactors = FALSE)
  d$pool_side <- "exp"
  w <- character(0)
  p <- withCallingHandlers(pool_arms(d, "study_id", "pool_side", method = "pool"),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_identical(nrow(p), 1L)
  for (cl in .mp_routes) {
    expect_true(is.na(p[[cl]]), info = cl)
    expect_true(any(grepl(cl, w, fixed = TRUE)), info = cl)
  }
  expect_false(.mp_run(p, "g", flags = FALSE, guidance = FALSE)$s$info_used_crude %in% .mp_routes)
  w2 <- character(0)
  s <- withCallingHandlers(pool_arms(d, "study_id", "pool_side", method = "split"),
                           warning = function(c) { w2 <<- c(w2, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_identical(nrow(s), 2L)
  for (cl in .mp_routes) {
    expect_true(all(is.na(s[[cl]])), info = cl)
    expect_true(any(grepl(cl, w2, fixed = TRUE)), info = cl)
  }
  expect_identical(as.logical(s$reverse_mann_whitney_z), c(FALSE, FALSE))
  expect_true(all(.mp_routes %in% .pool_comparison_cols()))
})

test_that("the sheets and the table of input data list the columns where a route reads them", {
  cols <- c(.mp_routes, paste0("reverse_", .mp_routes))
  sheet <- function(m, type) names(suppressMessages(data_extraction_sheet(measure = m, type_of_measure = type,
                                                                          extension = "data.frame", verbose = FALSE)))
  for (m in c("d", "g")) for (ty in c("natural", "natural+converted")) {
    expect_true(all(cols %in% sheet(m, ty)), info = paste(m, ty))
  }
  for (m in c("or", "r", "z")) {
    expect_true(all(cols %in% sheet(m, "natural+converted")), info = m)
    expect_false(any(cols %in% sheet(m, "natural")), info = m)
  }
  expect_true(all(cols %in% sheet("all", "natural")))
  # no mean difference, two groups: not on the md sheets nor on the within-group ones
  for (m in c("md", "dw", "gw", "mdw", "rr", "rd", "nnt", "irr", "prop", "alpha")) {
    expect_false(any(cols %in% sheet(m, "natural+converted")), info = m)
  }
  sh <- suppressMessages(data_extraction_sheet(measure = "d", extension = "data.frame", verbose = FALSE))
  for (cl in .mp_routes) {
    expect_match(as.character(sh[[cl]][1]), "- numeric$", info = cl)
    expect_match(as.character(sh[[paste0("reverse_", cl)]][1]), "- logical$", info = cl)
  }
  expect_match(as.character(sh$mann_whitney_u[1]), "Wilcoxon W of SPSS is a sum of ranks", fixed = TRUE)
  tab <- suppressMessages(see_input_data(measure = "all", extension = "data.frame"))
  expect_identical(nrow(tab), 104L)
  rows <- tab[match(.mp_routes, tab$hierarch_name), ]
  expect_false(anyNA(rows$hierarch_name))
  expect_identical(as.character(rows$list_input_data),
                   rep("Two groups: Mann-Whitney test. https://metaconvert.org/input.html", 4))
  expect_identical(as.character(rows$corresponding_R_function), paste0("es_from_", .mp_routes, "()"))
  expect_identical(as.character(rows$natural_effect_size_measure), rep("D+G", 4))
  # by measure, as the sheets: d and g on both tables, or, r and z on the converted one, never md
  sid <- function(m, ty) sum(grepl("^mann_whitney", suppressMessages(see_input_data(measure = m, type_of_measure = ty,
                                                                              extension = "data.frame", verbose = FALSE))$hierarch_name))
  # (six since the U and the p-value of a test of the changes, 2026-12-01)
  for (m in c("d", "g")) for (ty in c("natural", "natural+converted")) expect_identical(sid(m, ty), 6L, info = paste(m, ty))
  for (m in c("or", "r", "z")) {
    expect_identical(sid(m, "natural+converted"), 6L, info = m)
    expect_identical(sid(m, "natural"), 0L, info = m)
  }
  expect_identical(sid("md", "natural+converted"), 0L)
  # the type of each column is that of .check_data(), and a near name is named
  chk <- .check_data(data.frame(study_id = "a", mann_whitney_u = 6, reverse_mann_whitney_u = "TRUE"))
  expect_true(is.numeric(chk$mann_whitney_u))
  expect_true(is.logical(chk$reverse_mann_whitney_u))
  w <- character(0)
  withCallingHandlers(.check_data(data.frame(study_id = "a", `Mann-Whitney U` = 6, mann.whitney.z = 2, check.names = FALSE)),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("mann_whitney_u", w, fixed = TRUE)))
  expect_true(any(grepl("mann_whitney_z", w, fixed = TRUE)))
})

test_that("es_formulas() varies the correlation and the variance formulas for these rows", {
  d <- .mp_four()
  r <- .mp_q(convert_df(d, measure = "z", verbose = FALSE))
  ef <- as.data.frame(.mp_q(es_formulas(r)))
  expect_true("smd_to_cor" %in% ef$parameter)
  expect_true(all(1:4 %in% ef$row_id[ef$parameter == "smd_to_cor"]))
  rg <- .mp_q(convert_df(d, measure = "g", verbose = FALSE))
  efg <- as.data.frame(.mp_q(es_formulas(rg)))
  expect_true(all(c("smd_var", "pre_post_to_smd") %in% efg$parameter))
  expect_true(4 %in% efg$row_id[efg$parameter == "pre_post_to_smd"])
})

test_that("a group of one participant: the SD sentence only where the row reports a summary of that group (question 5)", {
  # The maintainer's answer of 2026-11-29 to question 5 of the batch: a rank test beside groups of
  # 1 and 5 keeps its estimate, and the row carried "[INVALID] n_exp = 1: the SD of a single
  # participant is undefined", about an SD it does not have. The SD sentence stays where the row
  # reports a mean, an SD, an SE, an interval, an error bar, a quantile or a paired statistic of
  # that group; elsewhere the message says only that the group has one participant.
  sd_txt <- "[INVALID] n_exp = 1: the SD of a single participant is undefined (df = 0) - verify the group size"
  one_txt <- "[UNUSUAL] n_exp = 1: a group of a single participant - verify the group size"
  stat_rows <- list(
    mw = data.frame(study_id = "mw", n_exp = 1, n_nexp = 5, mann_whitney_z = 1.2),
    u = data.frame(study_id = "u", n_exp = 1, n_nexp = 5, mann_whitney_u = 1),
    t = data.frame(study_id = "t", n_exp = 1, n_nexp = 34, student_t = 2.6),
    pb = data.frame(study_id = "pb", n_exp = 1, n_nexp = 34, pt_bis_r = 0.3))
  for (k in names(stat_rows)) {
    x <- .mp_run(stat_rows[[k]], "d", guidance = FALSE)
    f <- .mp_flags(x$s)
    expect_true(one_txt %in% f, info = k)
    expect_false(any(grepl("SD of a single participant", f, fixed = TRUE)), info = k)
    # the estimate is kept, as before
    expect_true(is.finite(x$s$es_crude), info = k)
  }
  # the rank test of the batch: d of r = 1.2 / sqrt(6) on 4 degrees of freedom
  expect_equal(.mp_run(stat_rows$mw, "d", guidance = FALSE)$s$es_crude, .mp_d(1.2, 1, 5), tolerance = 1e-10)
  # the other group: n_nexp = 1
  x <- .mp_run(data.frame(study_id = "n", n_exp = 5, n_nexp = 1, mann_whitney_z = 1.2), "d", guidance = FALSE)
  expect_true(sub("n_exp", "n_nexp", one_txt, fixed = TRUE) %in% .mp_flags(x$s))
  # a dispersion or a paired statistic of the group of one on the row: the SD sentence, whatever the
  # statistic beside it (lot 3 of 2.0.2, yG-04, the maintainer's answer A of 2026-12-02: read in the
  # table of the methods, the values whose calculation reads the SD of the group; a mean, a median
  # or a mean change alone give the note on the size of the group, which question 5 had given the
  # SD sentence)
  sums <- list(sd = data.frame(study_id = "s", n_exp = 1, n_nexp = 20, mean_exp = 10, mean_nexp = 8,
                               mean_sd_exp = 2, mean_sd_nexp = 2.5),
               quart = data.frame(study_id = "q", n_exp = 1, n_nexp = 5, mann_whitney_z = 1.2, med_exp = 4,
                                  q1_exp = 3, q3_exp = 5, med_nexp = 3),
               paired = data.frame(study_id = "p", n_exp = 1, n_nexp = 5, mann_whitney_z = 1.2, paired_t_exp = 2))
  for (k in names(sums)) {
    f <- .mp_flags(.mp_run(sums[[k]], "d", guidance = FALSE)$s)
    expect_true(sd_txt %in% f, info = k)
    expect_false(one_txt %in% f, info = k)
  }
  alone <- list(mean = data.frame(study_id = "m", n_exp = 1, n_nexp = 20, mean_exp = 10, mean_nexp = 8,
                                  mean_sd_nexp = 2.5),
                med = data.frame(study_id = "q", n_exp = 1, n_nexp = 5, mann_whitney_z = 1.2, med_exp = 4,
                                 med_nexp = 3),
                chg = data.frame(study_id = "c", n_exp = 1, n_nexp = 5, mann_whitney_z = 1.2,
                                 mean_change_exp = -2, mean_change_nexp = -1))
  for (k in names(alone)) {
    f <- .mp_flags(.mp_run(alone[[k]], "d", guidance = FALSE)$s)
    expect_true(one_txt %in% f, info = k)
    expect_false(sd_txt %in% f, info = k)
  }
  # a summary of the OTHER group does not bring the SD sentence on the group of one
  f <- .mp_flags(.mp_run(data.frame(study_id = "o", n_exp = 1, n_nexp = 5, mann_whitney_z = 1.2, med_nexp = 3),
                         "d", guidance = FALSE)$s)
  expect_true(one_txt %in% f)
  # the guidance of a complete row that gives no estimate names the group of one as its cause
  x <- .mp_run(data.frame(study_id = "one", n_exp = 1, n_nexp = 34, student_t_change = -2.6), "g")
  expect_true(is.na(x$s$es_crude))
  expect_identical(x$s$es_guidance_crude,
                   paste0("Two-group t of the mean changes [complete input] gives no effect size. ", sub("[UNUSUAL] ", "", one_txt, fixed = TRUE)))
  # the columns read as a value whose calculation reads the SD of the group (lot 3 of 2.0.2, answer A:
  # a mean or a median alone is no longer one)
  cn <- c("mean_exp", "mean_sd_nexp", "mean_change_sd_exp", "plot_mean_sd_lo_exp", "q1_exp", "paired_t_exp",
          "ancova_mean_se_exp", "n_exp", "n_cases_exp", "r_pre_post_exp", "reverse_paired_t_pval_exp",
          "prop_cases_exp", "time_exp", "mann_whitney_z", "med_nexp")
  expect_setequal(.v16_group_summary_cols(cn, "exp"),
                  c("mean_change_sd_exp", "plot_mean_sd_lo_exp", "q1_exp", "paired_t_exp", "ancova_mean_se_exp"))
  expect_setequal(.v16_group_summary_cols(cn, "nexp"), "mean_sd_nexp")
})

test_that("mann_whitney_pval_exact through convert_df(): the exact reading, its input check and the sheets (question 7)", {
  # The maintainer's answer of 2026-11-29 (option B). Rows: an exact p-value of U = 0 at 8 and 8;
  # an exact p-value below the smallest of 8 and 8; the same p-values without the column; an exact
  # p-value of U = 0 at 10 and 10, beyond sqrt(N - 1) when read through the normal approximation.
  p0 <- signif(2 / choose(16, 8), 2)
  p10 <- signif(2 / choose(20, 10), 2)
  d <- data.frame(study_id = c("ex", "low", "norm", "ex10", "norm10"), n_exp = c(8, 8, 8, 10, 10),
                  n_nexp = c(8, 8, 8, 10, 10), mann_whitney_pval = c(p0, 1e-6, p0, p10, p10),
                  mann_whitney_pval_exact = c("yes", "TRUE", NA, "1", "no"), stringsAsFactors = FALSE)
  for (m in c("d", "g", "or", "r", "z")) {
    x <- .mp_run(d, m)
    direct <- es_from_mann_whitney_pval(d$mann_whitney_pval, d$n_exp, d$n_nexp,
                                        mann_whitney_pval_exact = c(TRUE, TRUE, FALSE, TRUE, FALSE))
    col <- c(d = "d", g = "g", or = "logor", r = "r", z = "z")[[m]]
    want <- direct[[col]]; if (m == "or") want <- exp(want)
    expect_equal(x$s$es_crude, want, tolerance = 1e-10, info = m)
  }
  x <- .mp_run(d, "g")
  # the exact rows give the g of their U: U = 0
  expect_equal(x$s$es_crude[c(1, 4)], c(es_from_mann_whitney_u(0, 8, 8)$g, es_from_mann_whitney_u(0, 10, 10)$g),
               tolerance = 1e-12)
  iv <- attr(x$r, "input_validation")
  # an exact row read through the exact distribution has no note of the normal approximation
  expect_false(grepl("normal approximation|without tied scores", iv[1]))
  expect_false(grepl("normal approximation|without tied scores", iv[4]))
  # below the smallest exact p-value: no estimate, named, the data kept
  expect_true(is.na(x$s$es_crude[2]))
  low_txt <- paste0("[INVALID] 'mann_whitney_pval' = 0.000001 is below 0.000155, the smallest exact p-value a ",
                    "Mann-Whitney test of two groups of 8 and 8 gives, so this exact p-value ",
                    "('mann_whitney_pval_exact' = TRUE) gives no effect size. Check the p-value and the group ",
                    "sizes, or leave 'mann_whitney_pval_exact' blank if the p-value is not exact")
  expect_match(iv[2], low_txt, fixed = TRUE)
  expect_equal(attr(x$r, "raw_data")$mann_whitney_pval[2], 1e-6)
  expect_match(x$s$es_guidance_crude[2], "Mann-Whitney p-value [complete input] gives no effect size. 'mann_whitney_pval' = 0.000001 is below",
               fixed = TRUE)
  # without the column: the notes of the normal approximation, which now say how to read an exact p-value
  expect_match(iv[3], "which overstates the effect size. Enter U or z if the study reports them, or set 'mann_whitney_pval_exact' to TRUE if the p-value is exact",
               fixed = TRUE)
  expect_match(iv[5], "It gives no effect size, enter U or z if the study reports them, or set 'mann_whitney_pval_exact' to TRUE if the p-value is exact",
               fixed = TRUE)
  expect_true(is.na(x$s$es_crude[5]))
  # an exact row above 100 participants per group is read through the normal approximation, with its
  # notes, which then do not advise the column it already has
  big <- data.frame(study_id = "b", n_exp = 150, n_nexp = 150, mann_whitney_pval = 1e-60, mann_whitney_pval_exact = TRUE)
  ivb <- attr(.mp_run(big, "g")$r, "input_validation")
  expect_false(grepl("set 'mann_whitney_pval_exact' to TRUE", ivb, fixed = TRUE))
  # the column is logical after .check_data(), a blank is FALSE
  chk <- .check_data(data.frame(study_id = c("a", "b"), mann_whitney_pval = 0.01, mann_whitney_pval_exact = c("TRUE", NA)))
  expect_identical(chk$mann_whitney_pval_exact, c(TRUE, FALSE))
  # on the sheets of the p-value route, logical, never asked for by the guidance
  sh <- names(suppressMessages(data_extraction_sheet(measure = "g", type_of_measure = "natural", extension = "data.frame",
                                                     verbose = FALSE)))
  expect_true("mann_whitney_pval_exact" %in% sh)
  shd <- suppressMessages(data_extraction_sheet(measure = "d", extension = "data.frame", verbose = FALSE))
  expect_match(as.character(shd$mann_whitney_pval_exact[1]), "- logical$")
  g <- .mp_run(data.frame(study_id = "a", n_exp = 8, mann_whitney_pval = 0.01), "g")$s$es_guidance_crude
  expect_false(grepl("mann_whitney_pval_exact", g, fixed = TRUE))
})
