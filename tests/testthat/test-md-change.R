## The difference of the mean changes of two groups (md_change, with its SE, its 95% CI or its p-value;
## es_from_md_change_se(), _ci(), _pval(), R/es_from_CHANGE_D.R, 2026-12-01), part C of the batch.
## The value is written as the t of the changes it implies, t = md / SE with the SE read as the md
## routes read it, and handed to the worker of es_from_student_t_change(); the md, its SE and its
## interval are those of the md routes called on md_change. The columns did not exist before this
## batch: on the tree before it every block fails or errors.

skip_on_cran()

.mc_q <- function(e) suppressWarnings(suppressMessages(e))
.mc_run <- function(d, measure = "g", ..., flags = TRUE, guidance = TRUE) {
  r <- .mc_q(convert_df(d, measure = measure, verbose = FALSE, ...))
  list(r = r, s = .mc_q(summary(r, flags = flags, guidance = guidance)))
}
.mc_flags <- function(s, i = 1) trimws(strsplit(ifelse(is.na(s$flags_crude[i]), "", s$flags_crude[i]), "; ", fixed = TRUE)[[1]])
.mc_smd <- c("d", "d_se", "d_ci_lo", "d_ci_up", "g", "g_se", "g_ci_lo", "g_ci_up",
             "r", "r_se", "z", "z_se", "logor", "logor_se")
.mc_md <- c("md", "md_se", "md_ci_lo", "md_ci_up")
# Sharda et al. (2018), Transl Psychiatry 8:231, Table 2 (EBIACT-RCT 159473): the difference of the
# changes (music minus non-music) with its 95% CI, five outcomes, and the two mean changes
.mc_sharda <- data.frame(
  outcome = c("CCC-2", "SRS-II", "PPVT-4", "FQoL", "VABS-MB"),
  n_exp = c(25, 26, 26, 26, 26), n_nexp = c(23, 25, 25, 25, 24),
  md_change = c(4.84, 0.65, 0.03, 7.06, 0.08), hw = c(4.08, 3.45, 4.35, 6.27, 0.65),
  mean_change_exp = c(3.62, -0.79, 0.47, 2.94, -0.38), mean_change_nexp = c(-1.22, -1.44, 0.44, -4.12, -0.46),
  stringsAsFactors = FALSE)

test_that("the md of the changes gives the t of the changes and the md of the md routes (Sharda 2018, five rows)", {
  s <- .mc_sharda
  for (pp in c("cooper", "morris_dz")) for (i in seq_len(nrow(s))) {
    lo <- s$md_change[i] - s$hw[i]; up <- s$md_change[i] + s$hw[i]
    a <- es_from_md_change_ci(md_change = s$md_change[i], md_change_ci_lo = lo, md_change_ci_up = up,
                              n_exp = s$n_exp[i], n_nexp = s$n_nexp[i],
                              mean_change_exp = s$mean_change_exp[i], mean_change_nexp = s$mean_change_nexp[i],
                              pre_post_to_smd = pp)
    m <- es_from_md_ci(md = s$md_change[i], md_ci_lo = lo, md_ci_up = up, n_exp = s$n_exp[i], n_nexp = s$n_nexp[i])
    se <- (up - lo) / (2 * stats::qt(0.975, s$n_exp[i] + s$n_nexp[i] - 2))
    t <- es_from_student_t_change(student_t_change = s$md_change[i] / se, n_exp = s$n_exp[i],
                                  n_nexp = s$n_nexp[i], mean_change_exp = s$mean_change_exp[i],
                                  mean_change_nexp = s$mean_change_nexp[i], pre_post_to_smd = pp)
    expect_equal(unlist(a[.mc_smd]), unlist(t[.mc_smd]), tolerance = 1e-10, info = paste(pp, i))
    expect_equal(unlist(a[.mc_md]), unlist(m[.mc_md]), tolerance = 1e-12, info = paste(pp, i))
    expect_identical(a$info_used, "md_change_ci")
  }
  # under the default standardizer, the d of an endpoint md is 1 / sqrt(2 (1 - 0.8)) = 1.581 times larger
  i <- 1
  lo <- s$md_change[i] - s$hw[i]; up <- s$md_change[i] + s$hw[i]
  a <- es_from_md_change_ci(s$md_change[i], lo, up, s$n_exp[i], s$n_nexp[i])
  e <- es_from_md_ci(md = s$md_change[i], md_ci_lo = lo, md_ci_up = up, n_exp = s$n_exp[i], n_nexp = s$n_nexp[i])
  expect_equal(e$d / a$d, 1 / sqrt(0.4), tolerance = 1e-10)
  expect_equal(a$md_se, 2.0269, tolerance = 1e-4)
})

test_that("the SE and the p-value are read as es_from_md_se() and es_from_md_pval() read them", {
  for (pp in c("cooper", "morris_dz")) {
    a <- es_from_md_change_se(md_change = -3.1, md_change_se = 1.4, n_exp = 30, n_nexp = 28,
                              r_pre_post_exp = 0.6, r_pre_post_nexp = 0.7, pre_post_to_smd = pp)
    t <- es_from_student_t_change(student_t_change = -3.1 / 1.4, n_exp = 30, n_nexp = 28,
                                  r_pre_post_exp = 0.6, r_pre_post_nexp = 0.7, pre_post_to_smd = pp)
    m <- es_from_md_se(md = -3.1, md_se = 1.4, n_exp = 30, n_nexp = 28)
    expect_equal(unlist(a[.mc_smd]), unlist(t[.mc_smd]), tolerance = 1e-10, info = pp)
    expect_equal(unlist(a[.mc_md]), unlist(m[.mc_md]), tolerance = 1e-12, info = pp)
    b <- es_from_md_change_pval(md_change = -3.1, md_change_pval = 0.031, n_exp = 30, n_nexp = 28,
                                pre_post_to_smd = pp)
    tp <- es_from_student_t_change(student_t_change = -stats::qt(0.031 / 2, 56, lower.tail = FALSE),
                                   n_exp = 30, n_nexp = 28, pre_post_to_smd = pp)
    mp <- es_from_md_pval(md = -3.1, md_pval = 0.031, n_exp = 30, n_nexp = 28)
    expect_equal(unlist(b[.mc_smd]), unlist(tp[.mc_smd]), tolerance = 1e-10, info = pp)
    expect_equal(unlist(b[.mc_md]), unlist(mp[.mc_md]), tolerance = 1e-12, info = pp)
  }
  # the quantile of each interval is recorded (interface I-A6): that of the md route for md
  a <- es_from_md_change_se(md_change = 2, md_change_se = 0.8, n_exp = 20, n_nexp = 20)
  expect_equal(attr(a, "ci_crit")$md, stats::qt(0.975, 38), tolerance = 1e-12)
  expect_equal((a$md_ci_up - a$md_ci_lo) / (2 * a$md_se), stats::qt(0.975, 38), tolerance = 1e-12)
})

test_that("a md of 0 keeps its SE; without sizes the md and its SE come back on 1.96; a p-value of 1 gives no SE", {
  z <- es_from_md_change_se(md_change = 0, md_change_se = 1.5, n_exp = 20, n_nexp = 22,
                            pre_post_to_smd = "morris_dz")
  expect_equal(c(z$md, z$md_se), c(0, 1.5))
  expect_equal(z$d, 0)
  # no group size: the md and its SE as the study reports them (hE-03), no d
  n0 <- es_from_md_change_se(md_change = 4.84, md_change_se = 2.03)
  expect_equal(c(n0$md, n0$md_se, n0$md_ci_lo), c(4.84, 2.03, 4.84 - stats::qnorm(0.975) * 2.03),
               tolerance = 1e-12)
  expect_true(is.na(n0$d))
  # the CI and the p-value need both sizes, as md_ci and md_pval
  expect_true(is.na(es_from_md_change_ci(4.84, 0.76, 8.92)$md_se))
  # a p-value of 1 implies a difference of 0: no SE (the rule of md_pval)
  p1 <- es_from_md_change_pval(md_change = 2, md_change_pval = 1, n_exp = 20, n_nexp = 20)
  expect_true(is.na(p1$md_se) && is.na(p1$d))
})

test_that("each reverse flag reverses every effect size, the md included; a contradiction with the mean changes gives nothing", {
  for (rt in c("md_change_se", "md_change_ci", "md_change_pval")) {
    fn <- get(paste0("es_from_", rt))
    disp <- switch(rt, md_change_se = list(md_change_se = 1.1),
                   md_change_ci = list(md_change_ci_lo = 0.3, md_change_ci_up = 4.7),
                   md_change_pval = list(md_change_pval = 0.04))
    base <- c(list(md_change = 2.5), disp, list(n_exp = 25, n_nexp = 23, r_pre_post_exp = 0.6,
                                                 r_pre_post_nexp = 0.6))
    a0 <- do.call(fn, base)
    a1 <- do.call(fn, c(base, list(reverse_md_change = TRUE)))
    aN <- do.call(fn, c(base, list(reverse_md_change = NA)))
    for (cc in c("md", "d", "g", "r", "z", "logor")) {
      expect_equal(a1[[cc]], -a0[[cc]], tolerance = 1e-12, info = paste(rt, cc))
      expect_equal(a1[[paste0(cc, "_se")]], a0[[paste0(cc, "_se")]], tolerance = 1e-12, info = paste(rt, cc))
      expect_equal(c(a1[[paste0(cc, "_ci_lo")]], a1[[paste0(cc, "_ci_up")]]),
                   -c(a0[[paste0(cc, "_ci_up")]], a0[[paste0(cc, "_ci_lo")]]), tolerance = 1e-12,
                   info = paste(rt, cc))
      expect_equal(aN[[cc]], a0[[cc]], tolerance = 1e-12, info = paste(rt, cc))
    }
    v <- do.call(fn, c(lapply(base, function(x) rep(x, 2)), list(reverse_md_change = c(TRUE, FALSE))))
    expect_equal(v$md, c(a1$md, a0$md), tolerance = 1e-12)
    # a md of the opposite sign of the difference of the mean changes: nothing, md included
    w <- NULL
    cf <- withCallingHandlers(do.call(fn, c(base, list(mean_change_exp = -1, mean_change_nexp = 1))),
                              warning = function(c) { w <<- c; invokeRestart("muffleWarning") })
    expect_true(attr(cf, "sign_conflict"))
    expect_true(is.na(cf$md) && is.na(cf$md_se) && is.na(cf$d))
    expect_match(conditionMessage(w), "the sign of 'md_change' disagrees", fixed = TRUE)
    expect_identical(w$record$route, rt)
    # the same sign: the md as entered, the sign from the difference of the mean changes
    ok <- do.call(fn, c(base, list(mean_change_exp = 3, mean_change_nexp = 1)))
    expect_equal(ok$md, 2.5)
    expect_false(attr(ok, "sign_conflict"))
  }
})

test_that("convert_df(): md_change under every measure, the md as from md, and the pooled note", {
  s <- .mc_sharda
  d <- data.frame(study_id = s$outcome, n_exp = s$n_exp, n_nexp = s$n_nexp, md_change = s$md_change,
                  md_change_ci_lo = s$md_change - s$hw, md_change_ci_up = s$md_change + s$hw,
                  mean_change_exp = s$mean_change_exp, mean_change_nexp = s$mean_change_nexp,
                  stringsAsFactors = FALSE)
  e_md <- .mc_run(transform(d, md = md_change, md_ci_lo = md_change_ci_lo, md_ci_up = md_change_ci_up,
                            md_change = NA, md_change_ci_lo = NA, md_change_ci_up = NA), "md",
                  flags = FALSE, guidance = FALSE)$s
  x <- .mc_run(d, "md", flags = FALSE, guidance = FALSE)$s
  # a row moved from md to md_change keeps its md and its SE
  expect_equal(x$es_crude, e_md$es_crude, tolerance = 1e-12)
  expect_equal(x$se_crude, e_md$se_crude, tolerance = 1e-12)
  expect_identical(as.character(x$info_used_crude), rep("md_change_ci", 5))
  for (m in c("d", "g", "r", "z", "or")) {
    xm <- .mc_run(d, m, flags = FALSE, guidance = FALSE)$s
    direct <- lapply(seq_len(nrow(s)), function(i) es_from_md_change_ci(
      s$md_change[i], s$md_change[i] - s$hw[i], s$md_change[i] + s$hw[i], s$n_exp[i], s$n_nexp[i],
      mean_change_exp = s$mean_change_exp[i], mean_change_nexp = s$mean_change_nexp[i]))
    col <- switch(m, or = "logor", m)
    got <- if (m == "or") log(xm$es_crude) else xm$es_crude
    expect_equal(got, vapply(direct, function(e) e[[col]], 1), tolerance = 1e-10, info = m)
  }
  # not read under the within-group measures, below the line under rr, rd, nnt
  for (m in c("dw", "gw", "mdw", "rr", "rd", "nnt")) {
    expect_true(all(is.na(.mc_run(d, m, flags = FALSE, guidance = FALSE)$s$es_crude)), info = m)
  }
  # the note of the single SD pooled over the two groups (E15)
  f <- .mc_flags(.mc_run(d[1, ], "g")$s)
  expect_true(any(grepl("^\\[INFO\\] Pooled standardizer: a mean difference of the changes with its standard error does not identify the SD of each group \\(from md_change_ci\\)", f)))
})

test_that("Tier 1: the value against the two mean changes, the sign, p = 1, a zero SE, the interval", {
  d <- data.frame(study_id = c("a", "b", "c", "d", "e", "f"), n_exp = 25, n_nexp = 23,
                  md_change = c(4.84, 4.84, 2, 2, 2, 5.85),
                  md_change_se = c(2.03, 2.03, NA, 0, NA, 2.03),
                  md_change_pval = c(NA, NA, 1, NA, NA, NA),
                  md_change_ci_lo = c(NA, NA, NA, NA, 3, NA), md_change_ci_up = c(NA, NA, NA, NA, 1, NA),
                  mean_change_exp = c(4.62, -1, NA, NA, NA, 4.62), mean_change_nexp = c(-1.22, 2, NA, NA, NA, -1.22),
                  stringsAsFactors = FALSE)
  x <- .mc_run(d, "g")
  iv <- attr(x$r, "input_validation")
  # (a) a md that is not the difference of the mean changes, beyond 5% and the rounding, but within
  # 0.5 standard error of md_change (2.03): silent, the estimate kept. Re-pinned 2026-12-03 (2.0.2, the
  # maintainer's answer on M2): where md_change has a standard error V70 reads the gap in standard errors,
  # beyond 4 (test-v202-m2.R); the 5% rule stays for a md_change without one.
  expect_false(any(grepl("differs from 'mean_change_exp'", .mc_flags(x$s, 1), fixed = TRUE)))
  expect_true(is.finite(x$s$es_crude[1]))
  # within the rounding, nothing (5.85 against 5.84)
  expect_false(any(grepl("differs from 'mean_change_exp'", .mc_flags(x$s, 6), fixed = TRUE)))
  # (b) a md of the opposite sign: no estimate, the [INVALID] of the route, said once
  f2 <- .mc_flags(x$s, 2)
  expect_identical(sum(grepl("[INVALID] Sign of 'md_change' (4.84) disagrees with 'mean_change_exp' - 'mean_change_nexp' (-3): one of them is wrong",
                             f2, fixed = TRUE)), 1L)
  expect_false(any(grepl("differs from 'mean_change_exp'", f2, fixed = TRUE)))
  expect_true(is.na(x$s$es_crude[2]))
  expect_match(x$s$es_guidance_crude[2], "Sign of 'md_change'", fixed = TRUE)
  rec <- attr(x$r, "no_estimate")
  expect_true(any(rec$row == 2 & rec$cause == "change_sign_conflict"))
  # (c) a p-value of 1 beside a md: the rule of md_pval, set to missing
  expect_true(any(grepl("[INVALID] 'md_change_pval' = 1: the standard error is read as |estimate| / z",
                        .mc_flags(x$s, 3), fixed = TRUE)))
  # (d) a standard error of 0 (V10)
  expect_true(any(grepl("'md_change_se'", .mc_flags(x$s, 4), fixed = TRUE)))
  # (e) an inverted interval (V2)
  expect_true(any(grepl("Inverted CI for 'md_change'", .mc_flags(x$s, 5), fixed = TRUE)))
  # a p-value of 0 is no p-value
  x0 <- .mc_run(data.frame(study_id = "a", n_exp = 20, n_nexp = 20, md_change = 2, md_change_pval = 0), "g")
  expect_true(any(grepl("[INVALID] 'md_change_pval' = 0", .mc_flags(x0$s), fixed = TRUE)))
})

test_that("the md of the changes against a d of the changes of the raw-score type: not compared under an imputed r", {
  d <- data.frame(study_id = c("a", "b", "c"), n_exp = 25, n_nexp = 23, md_change = 4.84,
                  md_change_ci_lo = 0.76, md_change_ci_up = 8.92,
                  cohen_d_change = 0.34, cohen_d_change_type = "raw_score",
                  mean_change_exp = 3.62, mean_change_nexp = -1.22,
                  r_pre_post_exp = c(NA, 0.3, 0.879), r_pre_post_nexp = c(NA, 0.3, 0.879),
                  stringsAsFactors = FALSE)
  for (pp in c("cooper", "morris_dz")) {
    s <- .mc_run(d, "g", pre_post_to_smd = pp)$s
    # (a) imputed r: the pair differs by the correlation alone, so it is not compared
    expect_false(any(grepl("^\\[DISCORDANT\\]", .mc_flags(s, 1))), info = pp)
    # (b) r entered at 0.3: compared, and named
    expect_true(any(grepl("^\\[DISCORDANT\\] Low CI overlap", .mc_flags(s, 2))), info = pp)
    # (c) r entered at the one that reconciles them: no alert
    expect_false(any(grepl("^\\[DISCORDANT\\]", .mc_flags(s, 3))), info = pp)
  }
})

test_that("pool_arms(), the sheets, the table of input data and the guidance", {
  pa <- data.frame(study_id = "s", pool_side = c("exp", "exp"), n_exp = c(10, 12), n_nexp = 20,
                   md_change = c(2, 3), md_change_se = c(1, 1.1), md_change_ci_lo = c(0, 1),
                   md_change_ci_up = c(4, 5), md_change_pval = c(.05, .01), stringsAsFactors = FALSE)
  cols <- c("md_change", "md_change_se", "md_change_ci_lo", "md_change_ci_up", "md_change_pval")
  w <- character(0)
  p <- withCallingHandlers(pool_arms(pa, "study_id", "pool_side", method = "pool"),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  for (cl in cols) {
    expect_true(is.na(p[[cl]]), info = cl)
    expect_true(any(grepl(cl, w, fixed = TRUE)), info = cl)
  }
  w2 <- character(0)
  sp <- withCallingHandlers(pool_arms(pa, "study_id", "pool_side", method = "split"),
                            warning = function(c) { w2 <<- c(w2, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_identical(sp$md_change, c(2, 3))
  for (cl in cols[-1]) {
    expect_true(all(is.na(sp[[cl]])), info = cl)
    expect_true(any(grepl(cl, w2, fixed = TRUE)), info = cl)
  }
  # the sheets: d, g, md, or, r, z and all, not the within-group ones
  sheet <- function(m, ty) names(suppressMessages(data_extraction_sheet(measure = m, type_of_measure = ty,
                                                                        extension = "data.frame", verbose = FALSE)))
  cl6 <- c(cols, "reverse_md_change")
  for (m in c("d", "g", "md")) expect_true(all(cl6 %in% sheet(m, "natural")), info = m)
  for (m in c("or", "r", "z")) expect_true(all(cl6 %in% sheet(m, "natural+converted")), info = m)
  expect_true(all(cl6 %in% sheet("all", "natural")))
  for (m in c("dw", "gw", "mdw", "rr", "nnt")) expect_false(any(cl6 %in% sheet(m, "natural+converted")), info = m)
  sh <- suppressMessages(data_extraction_sheet(measure = "md", extension = "data.frame", verbose = FALSE))
  expect_match(as.character(sh$md_change[1]), "not a difference at the end of the study, which goes in md")
  tab <- suppressMessages(see_input_data(measure = "all", extension = "data.frame"))
  rows <- tab[match(.md_change_routes(), tab$hierarch_name), ]
  expect_identical(as.character(rows$list_input_data),
                   rep("Two groups: mean difference of the changes. https://metaconvert.org/input.html", 3))
  expect_identical(as.character(rows$natural_effect_size_measure), rep("D+G+MD", 3))
  # the guidance: under md the SE needs no group size, under g it needs both
  d <- data.frame(study_id = "a", md_change = 2, md_change_se = 0.8, stringsAsFactors = FALSE)
  expect_true(is.finite(.mc_run(d, "md")$s$es_crude))
  gg <- .mc_run(d, "g")$s$es_guidance_crude
  expect_match(gg, "Difference of the mean changes + its SE [complete input]: only add 'n_exp' + 'n_nexp'", fixed = TRUE)
  d2 <- data.frame(study_id = "a", md_change = 2, n_exp = 20, n_nexp = 20, stringsAsFactors = FALSE)
  expect_match(.mc_run(d2, "g")$s$es_guidance_crude, "Difference of the mean changes + its SE: add 'md_change_se'", fixed = TRUE)
  # under md the SE needs no group size, as md_se (hE-03): only the SE is asked
  d3 <- data.frame(study_id = "a", md_change = 2, stringsAsFactors = FALSE)
  g3 <- .mc_run(d3, "md")$s$es_guidance_crude
  expect_match(g3, "Difference of the mean changes + its SE: add 'md_change_se'", fixed = TRUE)
  expect_false(grepl("Difference of the mean changes + its SE: add 'md_change_se' + 'n_exp'", g3, fixed = TRUE))
})
