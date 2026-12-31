# The short round after the verification of the change-t and Mann-Whitney batches (ids "y",
# audit/2026-11-29-verif-lots/RAPPORT.md), with the maintainer's answer of 2026-11-29 ("oui aux
# recommandations"): yB-01, yC-01 (with the routes of a paired d or g, and those of a paired t
# p-value and a paired F, which read their flags the same way), yD-03, yG-03, yG-06, yH-02, yH-03.
# Every block fails on the tree the verification froze (audit/2026-11-29-verif-lots/tree_lots).
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))
iv_of <- function(res) unlist(attr(res, "input_validation"))

test_that("yB-01: an exact p-value far below 1e-10 read normally gives no estimate beyond sqrt(N - 1)", {
  # the p-value wilcox.test() prints for a complete separation of 23 and 23, and of 30 and 30
  for (cs in list(c(23, 2.429e-13), c(30, 1.691e-17), c(20, 1.451e-11))) {
    r <- q(es_from_mann_whitney_pval(cs[2], cs[1], cs[1]))
    expect_true(is.na(r$d), info = paste(cs, collapse = " "))
    expect_true(is.na(r$g), info = paste(cs, collapse = " "))
  }
  # the U of the same samples, and the exact reading, give the d of complete separation
  d_u <- es_from_mann_whitney_u(0, 23, 23)$d
  expect_equal(es_from_mann_whitney_pval(2.429e-13, 23, 23, mann_whitney_pval_exact = TRUE)$d, d_u,
               tolerance = 1e-9)
  # convert_df(): the input check names both rows as the route refuses them
  dat <- data.frame(study_id = c("a", "b"), n_exp = c(23, 30), n_nexp = c(23, 30),
                    mann_whitney_pval = c(2.429e-13, 1.691e-17))
  res <- q(convert_df(dat, measure = "g", verbose = FALSE))
  expect_true(all(is.na(q(summary(res))$es_crude)))
  iv <- attr(res, "input_validation")
  for (i in 1:2) expect_true(any(grepl("above sqrt(N - 1)", iv[[i]], fixed = TRUE)), info = paste(i))
  # a reduced grid: the U of every exact p-value below 1e-6 for six pairs of sizes, printed to
  # four significant digits (the fourth nonzero, so the stored value keeps them). The route gives
  # no estimate exactly where the |z| of the end of that rounding nearer to 0 is above sqrt(N - 1)
  # (decision 7 of the batch), computed here apart from the package
  n_rows <- 0L
  bad <- character(0)
  for (mk in list(c(20, 16), c(20, 20), c(23, 23), c(30, 30), c(40, 35), c(49, 49))) {
    m <- mk[1]; k <- mk[2]
    for (u in 0:(m * k / 2)) {
      p_ex <- min(1, 2 * stats::pwilcox(u, m, k))
      if (p_ex >= 1e-6) break
      p <- signif(p_ex, 4)
      if (abs(signif(p, 3) - p) <= 1e-12 * p) next
      low <- stats::qnorm((p + 0.5 * 10^(floor(log10(p)) - 3)) / 2, lower.tail = FALSE)
      refused <- low > sqrt(m + k - 1) * (1 + 1e-9)
      got <- is.na(q(es_from_mann_whitney_pval(p, m, k))$d)
      n_rows <- n_rows + 1L
      if (!identical(got, refused)) bad <- c(bad, sprintf("%d/%d U = %d p = %g", m, k, u, p))
    }
  }
  expect_gt(n_rows, 200)
  expect_identical(bad, character(0))
})

test_that("yC-01: a direction flag given as text is read as convert_df() reads its cell", {
  cases <- list(
    list(fn = "es_from_student_t_change", a = list(student_t_change = 2.5, n_exp = 20, n_nexp = 22,
         mean_change_exp = 5, mean_change_nexp = 1), r = "reverse_student_t_change"),
    list(fn = "es_from_student_t_change_pval", a = list(student_t_change_pval = .014, n_exp = 20, n_nexp = 22),
         r = "reverse_student_t_change_pval"),
    list(fn = "es_from_anova_f_change", a = list(anova_f_change = 6.25, n_exp = 20, n_nexp = 22),
         r = "reverse_anova_f_change"),
    list(fn = "es_from_anova_f_change_pval", a = list(anova_f_change_pval = .014, n_exp = 20, n_nexp = 22),
         r = "reverse_anova_f_change_pval"),
    list(fn = "es_from_etasq_change", a = list(etasq_change = .06, n_exp = 20, n_nexp = 22),
         r = "reverse_etasq_change"),
    list(fn = "es_from_slope_md_se", a = list(slope_md = 1.43, slope_md_se = .22, slope_duration = 3,
         mean_pre_sd_exp = 3.5, mean_pre_sd_nexp = 4.8, n_exp = 25, n_nexp = 25), r = "reverse_slope_md"),
    list(fn = "es_from_ancova_means_se_pre_post", a = list(ancova_mean_pre_exp = 20, ancova_mean_exp = 14,
         ancova_mean_pre_se_exp = 1, ancova_mean_se_exp = 1.1, ancova_mean_pre_nexp = 20, ancova_mean_nexp = 18,
         ancova_mean_pre_se_nexp = 1, ancova_mean_se_nexp = 1.1, n_exp = 30, n_nexp = 30, cov_outcome_r = .4),
         r = "reverse_ancova_means"),
    list(fn = "es_from_slope_md_pval", a = list(slope_md = .36, slope_md_pval = .02, slope_duration = 3,
         mean_pre_sd_exp = 10, mean_pre_sd_nexp = 11, n_exp = 60, n_nexp = 60), r = "reverse_slope_md"),
    list(fn = "es_from_mann_whitney_z", a = list(mann_whitney_z = 2.4, n_exp = 40, n_nexp = 60),
         r = "reverse_mann_whitney_z"),
    list(fn = "es_from_mann_whitney_u", a = list(mann_whitney_u = 1541, n_exp = 40, n_nexp = 60),
         r = "reverse_mann_whitney_u"),
    list(fn = "es_from_mann_whitney_pval", a = list(mann_whitney_pval = .0164, n_exp = 40, n_nexp = 60),
         r = "reverse_mann_whitney_pval"),
    list(fn = "es_from_mann_whitney_z_change", a = list(mann_whitney_z_change = 2.4, n_exp = 40, n_nexp = 60),
         r = "reverse_mann_whitney_z_change"),
    list(fn = "es_from_paired_d", a = list(paired_d_exp = .67, paired_d_nexp = .15, n_exp = 30, n_nexp = 30,
         paired_d_type = "change_score"), r = "reverse_paired_d"),
    list(fn = "es_from_paired_g", a = list(paired_g_exp = .66, paired_g_nexp = .15, n_exp = 30, n_nexp = 30,
         paired_d_type = "change_score"), r = "reverse_paired_g"),
    list(fn = "es_from_paired_d_single_group", a = list(paired_d_exp = .67, n_exp = 30,
         paired_d_type = "change_score"), r = "reverse_paired_d"),
    list(fn = "es_from_paired_g_single_group", a = list(paired_g_exp = .66, n_exp = 30,
         paired_d_type = "change_score"), r = "reverse_paired_g"),
    list(fn = "es_from_paired_t_pval", a = list(paired_t_pval_exp = .0002, paired_t_pval_nexp = .28,
         n_exp = 30, n_nexp = 30), r = "reverse_paired_t_pval_exp"),
    list(fn = "es_from_paired_f", a = list(paired_f_exp = 17.6, paired_f_nexp = 1.2, n_exp = 30, n_nexp = 30),
         r = "reverse_paired_f_exp"),
    list(fn = "es_from_paired_f_pval", a = list(paired_f_pval_exp = .0002, paired_f_pval_nexp = .28,
         n_exp = 30, n_nexp = 30), r = "reverse_paired_f_pval_exp"))
  for (cs in cases) {
    f <- get(cs$fn, envir = asNamespace("metaConvert"))
    call_with <- function(v) { a <- cs$a; a[[cs$r]] <- v; q(do.call(f, a))$d }
    d_true <- call_with(TRUE); d_false <- call_with(FALSE)
    expect_false(isTRUE(all.equal(d_true, d_false)), info = cs$fn)
    for (v in list("yes", "Y", "1", " TRUE ", factor("t"))) {
      expect_equal(call_with(v), d_true, tolerance = 1e-12, info = paste(cs$fn, as.character(v)))
    }
    for (v in list("no", "0", factor("FALSE"))) {
      expect_equal(call_with(v), d_false, tolerance = 1e-12, info = paste(cs$fn, as.character(v)))
    }
    # a word that is neither TRUE nor FALSE is read as FALSE, with one warning naming the argument
    a <- cs$a; a[[cs$r]] <- "maybe"
    expect_warning(d_w <- suppressMessages(do.call(f, a)$d),
                   paste0("'", cs$r, "' value 'maybe' (row 1) is neither TRUE nor FALSE"), fixed = TRUE)
    expect_equal(d_w, d_false, tolerance = 1e-12, info = cs$fn)
  }
  # a vector of words gives each row its own direction
  two <- q(es_from_mann_whitney_z(c(2.4, 2.4), c(40, 40), c(60, 60), reverse_mann_whitney_z = c("yes", "no")))$d
  expect_equal(two[1], -two[2], tolerance = 1e-12)
  # yC-03: the column of an exact p-value given as a word that is neither is said too
  expect_warning(d_e <- suppressMessages(es_from_mann_whitney_pval(0.00016, 8, 8, mann_whitney_pval_exact = "maybe")$d),
                 "'mann_whitney_pval_exact' value 'maybe' (row 1) is neither TRUE nor FALSE", fixed = TRUE)
  expect_equal(d_e, q(es_from_mann_whitney_pval(0.00016, 8, 8))$d, tolerance = 1e-12)
  expect_equal(q(es_from_mann_whitney_pval(0.00016, 8, 8, mann_whitney_pval_exact = "yes"))$d,
               es_from_mann_whitney_u(0, 8, 8)$d, tolerance = 1e-9)
})

test_that("yD-03: under es_selected = 'minimum' / 'maximum' a rank test is an end only where nothing else gives the measure", {
  dat <- data.frame(study_id = "s", n_exp = 30, n_nexp = 32, mean_exp = 1.46, mean_nexp = 1.37,
                    mean_sd_exp = 1.05, mean_sd_nexp = 0.91, mann_whitney_z = 0.11,
                    reverse_mann_whitney_z = TRUE)
  g_means <- es_from_means_sd(mean_exp = 1.46, mean_nexp = 1.37, mean_sd_exp = 1.05, mean_sd_nexp = 0.91,
                              n_exp = 30, n_nexp = 32)
  for (sel in c("auto", "minimum", "maximum")) {
    s <- q(summary(q(convert_df(dat, measure = "g", es_selected = sel, verbose = FALSE))))
    expect_equal(s$es_crude, g_means$g, tolerance = 1e-9, info = sel)
    expect_identical(as.character(s$info_used_crude), "means_sd", info = sel)
    expect_equal(s$se_crude, g_means$g_se, tolerance = 1e-9, info = sel)
    # the diagnostic columns keep every route: the rank test is still the minimum there
    expect_identical(as.character(s$min_info_crude), "mann_whitney_z", info = sel)
  }
  # a row of a rank test alone keeps it, and so does a row whose other route gives nothing
  for (dd in list(dat[, c("study_id", "n_exp", "n_nexp", "mann_whitney_z", "reverse_mann_whitney_z")],
                  transform(dat, mean_sd_exp = NA))) {
    for (sel in c("minimum", "maximum")) {
      s <- q(summary(q(convert_df(dd, measure = "g", es_selected = sel, verbose = FALSE))))
      expect_identical(as.character(s$info_used_crude), "mann_whitney_z", info = sel)
      expect_equal(s$es_crude, -es_from_mann_whitney_z(0.11, 30, 32)$g, tolerance = 1e-9, info = sel)
    }
  }
  # two other routes: the ends are read among them
  dat2 <- transform(dat, student_t = 1.2)
  g_t <- es_from_student_t(student_t = 1.2, n_exp = 30, n_nexp = 32)$g
  s_min <- q(summary(q(convert_df(dat2, measure = "g", es_selected = "minimum", verbose = FALSE))))
  s_max <- q(summary(q(convert_df(dat2, measure = "g", es_selected = "maximum", verbose = FALSE))))
  expect_equal(c(s_min$es_crude, s_max$es_crude), sort(c(g_means$g, g_t)), tolerance = 1e-9)
  expect_false(any(c(s_min$info_used_crude, s_max$info_used_crude) %in% "mann_whitney_z"))
})

test_that("yG-03: the guidance reads a group of one participant under both texts of the input check", {
  # a group of one participant that the study does not describe yet: no route reads the SD, SE or
  # interval of that group, so the guidance does not ask for them (the text before question 5)
  x2 <- data.frame(study_id = "s", n_exp = 1, n_nexp = 20, mean_nexp = 10, mean_sd_nexp = 5)
  for (m in c("d", "md")) {
    gd <- q(summary(q(convert_df(x2, measure = m, verbose = FALSE)), guidance = TRUE))$es_guidance_crude
    expect_match(gd, "Means + SDs of two groups: add 'mean_exp';", fixed = TRUE, info = m)
    expect_false(grepl("'mean_sd_exp'|'mean_se_exp'", gd), info = m)
  }
  x3 <- data.frame(study_id = "s", n_exp = 1, n_nexp = 20, mean_change_nexp = 10, mean_change_sd_nexp = 5)
  gd <- q(summary(q(convert_df(x3, measure = "d", verbose = FALSE)), guidance = TRUE))$es_guidance_crude
  expect_match(gd, "Mean change + SDs of two groups: add 'mean_change_exp';", fixed = TRUE)
  expect_false(grepl("'mean_change_sd_exp'|'mean_change_se_exp'|'mean_change_pval_exp'", gd))
  # the two texts of the check, read by one helper
  x1 <- data.frame(study_id = "s", n_exp = 1, n_nexp = 20, mean_exp = 4, mean_sd_exp = 2, mean_nexp = 10,
                   mean_sd_nexp = 5)
  m1 <- iv_of(q(convert_df(x1, measure = "d", verbose = FALSE)))
  m2 <- iv_of(q(convert_df(x2, measure = "d", verbose = FALSE)))
  expect_true(any(grepl("^\\[INVALID\\] n_exp = 1: the SD of a single participant", m1)))
  expect_true(any(grepl("^\\[UNUSUAL\\] n_exp = 1: a group of a single participant", m2)))
  expect_identical(.v16_one_arms(m1), "exp")
  expect_identical(.v16_one_arms(m2), "exp")
  expect_identical(.v16_one_arms(c("[UNUSUAL] n_nexp = 1: a group of a single participant - verify")), "nexp")
  expect_identical(.v16_one_arms(c("[INVALID] n_exp = 0", NA)), character(0))
})

test_that("yG-06: an exact reading is advised only where the exact distribution gives the p-value back", {
  dat <- data.frame(study_id = c("a", "b", "c", "d"), n_exp = c(5, 8, 8, 150), n_nexp = c(5, 8, 8, 150),
                    mann_whitney_pval = c(0.0036, 0.00008, 0.00016, 1e-80))
  res <- q(convert_df(dat, measure = "g", verbose = FALSE))
  iv <- attr(res, "input_validation")
  adv <- "set 'mann_whitney_pval_exact' to TRUE"
  # 5 and 5: below the smallest exact p-value, 0.00794: not exact, the estimate kept
  expect_false(any(grepl(adv, iv[[1]], fixed = TRUE)))
  expect_true(any(grepl("below 0.00794, the smallest exact p-value of these groups, so it is not exact: probably a p-value corrected for many tied scores",
                        iv[[1]], fixed = TRUE)))
  expect_false(any(grepl("probably an exact p-value", iv[[1]], fixed = TRUE)))
  # 8 and 8, beyond sqrt(N - 1) and below the smallest exact p-value: no estimate, said so
  expect_false(any(grepl(adv, iv[[2]], fixed = TRUE)))
  expect_true(any(grepl("and it is below 0.000155, the smallest exact p-value of these groups. It gives no effect size, check the p-value and the group sizes",
                        iv[[2]], fixed = TRUE)))
  # 8 and 8, the exact p-value of U = 0: the advice stays, and followed it gives the d of U = 0
  expect_true(any(grepl(adv, iv[[3]], fixed = TRUE)))
  expect_true(any(grepl("probably an exact p-value", iv[[3]], fixed = TRUE)))
  # 150 and 150: the column changes nothing above 100 per group, so it is not advised
  expect_true(any(grepl("probably an exact p-value", iv[[4]], fixed = TRUE)))
  expect_false(any(grepl(adv, iv[[4]], fixed = TRUE)))
  es <- q(summary(res))$es_crude
  expect_true(is.finite(es[1]) && is.na(es[2]) && is.finite(es[3]) && is.na(es[4]))
})

test_that("yH-02 and yH-03: the sheet and the page say the rule of the code", {
  sh <- q(data_extraction_sheet(measure = "d", extension = "data.frame", verbose = FALSE))
  expect_match(as.character(sh$reverse_mann_whitney_z_change[1]),
               "by default when the non-exposed group has the larger changes, post minus pre", fixed = TRUE)
  expect_false(grepl("changes more", as.character(sh$reverse_mann_whitney_z_change[1]), fixed = TRUE))
  root <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  rd_f <- file.path(root, "man", "es_from_mann_whitney_z_change.Rd"); news_f <- file.path(root, "NEWS.md")
  skip_if_not(file.exists(rd_f) && file.exists(news_f), "no sources in an installed package")
  rd <- paste(readLines(rd_f, warn = FALSE), collapse = " ")
  expect_match(rd, "has the larger changes, post minus pre", fixed = TRUE)
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zC-10): the same rule in plainer words
  expect_match(rd, "When the score falls in both groups, the group with the smaller fall has the larger change",
               fixed = TRUE)
  news <- paste(readLines(news_f, warn = FALSE), collapse = " ")
  # re-pinned on 2026-12-03 (the maintainer: NEWS in the style of 2.0.0, a few short lines per version): the
  # detailed sentence pinned here left NEWS, the false wording stays absent
  expect_false(grepl("flags a minimum or a maximum", news, fixed = TRUE))
})
