# Sweep of the direction flags (from the audit of 2026-11-07, scripts/main/05_direction_sweep.R;
# a permanent test since the audit of 2026-11-07b). A guard pin: nothing was found on 0e78fae.
#  (1) Every exported route with a reverse_* formal, found by its formals: setting a flag of the
#      comparison to TRUE gives the mirror estimate (every signed effect negated, its interval
#      [lo, up] -> [-up, -lo], every SE unchanged); for a proportion, the complement (1 - p).
#      A flag of one arm (reverse_*_exp / _nexp) reverses that arm's change only, so the two
#      arms reversed one at a time give opposite estimates with the same SE, and both reversed
#      give the mirror. One declared exception: reverse_chisq / reverse_chisq_pval sign the
#      chi-square before the 2x2 table is rebuilt (the maintainer's decision of 2026-09-24),
#      and with unequal margins the two tables are not mirror images: only the sign is checked.
#      The same flags given as the vector c(TRUE, FALSE) on two identical rows give each row
#      its own direction (jC-08 of the audit of 2026-11-15: a flag decided by row 1 alone passed).
#  (2) pool_arms(), by its table of rules (.pool_direction_cols()): a flag that differs between
#      the rows pooled sets the columns it governs to NA and names them, the same flag on every
#      row pools them, and the columns it does not govern are untouched. The table itself is
#      checked against the routes: every registered flag that a route reads beside an arm
#      column pool_arms() combines is in it (jC-08: a flag removed from the table passed).
#  (3) The reader of the checks after the computation (.route_reversed()) takes the flag of the
#      ratio the logistic-regression route read on the row, as the route recorded it (fF-01 of
#      the verification of 2026-11-22: a copy of the route's rule read 'reverse_or' beside an
#      odds ratio of 0 or an infinite one, which the route does not read).
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))

# one value per input column (the inputs of every route, consistent with one another)
V <- list(
  n_exp = 40, n_nexp = 60, n_sample = 100,
  mean_exp = 10, mean_nexp = 8, mean_sd_exp = 3, mean_sd_nexp = 3.2, mean_se_exp = .47, mean_se_nexp = .41,
  mean_ci_lo_exp = 9, mean_ci_up_exp = 11, mean_ci_lo_nexp = 7.2, mean_ci_up_nexp = 8.8, mean_sd_pooled = 3.1,
  md = 2, md_sd = 3.1, md_se = .63, md_ci_lo = .77, md_ci_up = 3.23, md_pval = .002,
  student_t = 2.5, student_t_pval = .014, anova_f = 6.25, anova_f_pval = .014, etasq = .06, etasq_adj = .07,
  student_t_change = 2.5, student_t_change_pval = .014, anova_f_change = 6.25, anova_f_change_pval = .014, etasq_change = .06, slope_md = .5, slope_md_se = .2,
  slope_md_ci_lo = .108, slope_md_ci_up = .892, slope_md_t = 2.5, slope_md_pval = .012, slope_duration = 3, ancova_mean_pre_exp = 8, ancova_mean_pre_nexp = 8,
  ancova_mean_pre_se_exp = .47, ancova_mean_pre_se_nexp = .39, ancova_mean_pre_ci_lo_exp = 7,
  ancova_mean_pre_ci_up_exp = 9, ancova_mean_pre_ci_lo_nexp = 7.2, ancova_mean_pre_ci_up_nexp = 8.8,
  # the statistics of a Mann-Whitney test of two groups of 40 and 60 (U = 1200 + 2.4 x 142.1)
  # one table of ordered categories (better, the same, worse), as a matrix: a row is a table
  counts_exp = matrix(c(16, 15, 9), 1), counts_nexp = matrix(c(15, 25, 20), 1), n_improved = 1,
  mann_whitney_z = 2.4, mann_whitney_u = 1541, mann_whitney_pval = .0164, mann_whitney_z_change = 2.4,
  mann_whitney_u_change = 1541, mann_whitney_pval_change = .0164,
  # the difference of the mean changes of the same two groups (2 - 0.5) and the d of their changes
  md_change = 1.5, md_change_se = .6, md_change_ci_lo = .31, md_change_ci_up = 2.69, md_change_pval = .014,
  cohen_d_change = .51, hedges_g_change = .5, cohen_d_change_type = "change_score",
  pt_bis_r = .25, pt_bis_r_pval = .012, cohen_d = .5, cohen_d_adj = .5, hedges_g = .5,
  cov_outcome_r = .3, n_cov_ancova = 1, n_covariates = 1,
  ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .6, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2, ancova_md_pval = .002,
  ancova_t = 2.5, ancova_t_pval = .014, ancova_f = 6.25, ancova_f_pval = .014,
  ancova_mean_exp = 10, ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3.2,
  ancova_mean_se_exp = .47, ancova_mean_se_nexp = .41, ancova_mean_ci_lo_exp = 9, ancova_mean_ci_up_exp = 11,
  ancova_mean_ci_lo_nexp = 7.2, ancova_mean_ci_up_nexp = 8.8, ancova_mean_sd_pooled = 3.1,
  linreg_b = 2, linreg_b_se = .6, linreg_b_ci_lo = .8, linreg_b_ci_up = 3.2, linreg_b_pval = .002, linreg_t = 3,
  logreg_t = 2.5, beta_std = .25, beta_unstd = 2, sd_dv = 4, sd_iv = 1.5, unit_increase_iv = 1,
  or = 2, logor_se = .3, or_ci_lo = 1.11, or_ci_up = 3.6, or_pval = .02,
  rr = 1.5, logrr_se = .2, rr_ci_lo = 1.01, rr_ci_up = 2.22, rr_pval = .04,
  rd = .15, rd_se = .05, rd_ci_lo = .05, rd_ci_up = .25, rd_pval = .003, baseline_risk = .3,
  n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = 24, n_controls_nexp = 45, n_cases = 31, n_controls = 69,
  prop_cases_exp = .4, prop_cases_nexp = .25, chisq = 3.2, chisq_pval = .07, phi = .18,
  pearson_r = .3, fisher_z = .31, spearman_r = .3,
  mean_pre_exp = 8, mean_pre_nexp = 8, mean_pre_sd_exp = 3, mean_pre_sd_nexp = 3, mean_pre_se_exp = .47,
  mean_pre_se_nexp = .39, mean_pre_ci_lo_exp = 7, mean_pre_ci_up_exp = 9, mean_pre_ci_lo_nexp = 7.2,
  mean_pre_ci_up_nexp = 8.8, r_pre_post_exp = .6, r_pre_post_nexp = .6,
  mean_change_exp = 2, mean_change_nexp = .5, mean_change_sd_exp = 3, mean_change_sd_nexp = 3,
  mean_change_se_exp = .47, mean_change_se_nexp = .39, mean_change_ci_lo_exp = 1.05, mean_change_ci_up_exp = 2.95,
  mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27, mean_change_pval_exp = .001, mean_change_pval_nexp = .3,
  paired_t_exp = 4.2, paired_t_nexp = 1.1, paired_t_pval_exp = .0002, paired_t_pval_nexp = .28,
  paired_f_exp = 17.6, paired_f_nexp = 1.2, paired_f_pval_exp = .0002, paired_f_pval_nexp = .28,
  paired_d_exp = .67, paired_d_nexp = .15, paired_g_exp = .66, paired_g_nexp = .15, paired_d_type = "change_score",
  med_exp = 10, q1_exp = 8, q3_exp = 12, min_exp = 4, max_exp = 16,
  med_nexp = 8, q1_nexp = 6, q3_nexp = 10, min_nexp = 2, max_nexp = 14,
  plot_mean_exp = 10, plot_mean_sd_lo_exp = 7, plot_mean_sd_up_exp = 13, plot_mean_nexp = 8,
  plot_mean_sd_lo_nexp = 4.8, plot_mean_sd_up_nexp = 11.2,
  plot_ancova_mean_exp = 10, plot_ancova_mean_sd_lo_exp = 7, plot_ancova_mean_sd_up_exp = 13,
  plot_ancova_mean_nexp = 8, plot_ancova_mean_sd_lo_nexp = 4.8, plot_ancova_mean_sd_up_nexp = 11.2,
  user_es_crude = .5, user_se_crude = .2, user_es_measure_crude = "d", user_es_original_measure_crude = "d",
  user_es_adj = .5, user_se_adj = .2, user_es_measure_adj = "d", user_es_original_measure_adj = "d",
  prop = .3, time_exp = 100, time_nexp = 120, baseline_rate = .1)

ns <- asNamespace("metaConvert")
routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports(ns), value = TRUE))
signed <- "^(d|g|md|r|z|logor|logrr|logirr|loghr|rd|nnt|mdw|dw|gw|logvr|logcvr|rp|zp|md_adj)$"
sign_only <- c("reverse_chisq", "reverse_chisq_pval")
call1 <- function(fn, a) q(as.data.frame(do.call(fn, a)))
eqv <- function(x, y) (is.na(x) && is.na(y)) ||
  (!is.na(x) && !is.na(y) && isTRUE(all.equal(x, y, tolerance = 1e-9)))
est_of <- function(base) {
  e <- names(base)[grepl(signed, names(base))]
  e[vapply(e, function(k) is.numeric(base[[k]]) && !is.na(base[[k]][1]), logical(1))]
}
# the problems of `b` against the mirror of `a` (or against `a` itself with sgn = 1)
mirror_problems <- function(a, b, est, sgn = -1) {
  out <- character(0)
  for (k in est) {
    if (!eqv(sgn * a[[k]][1], b[[k]][1])) out <- c(out, sprintf("%s %.4g -> %.4g", k, a[[k]][1], b[[k]][1]))
    se <- paste0(k, "_se")
    if (se %in% names(a) && !eqv(a[[se]][1], b[[se]][1])) out <- c(out, paste(se, "moves"))
    lo <- paste0(k, "_ci_lo"); up <- paste0(k, "_ci_up")
    if (lo %in% names(a) && up %in% names(a)) {
      ok <- if (sgn < 0) eqv(-a[[up]][1], b[[lo]][1]) && eqv(-a[[lo]][1], b[[up]][1]) else
        eqv(a[[lo]][1], b[[lo]][1]) && eqv(a[[up]][1], b[[up]][1])
      if (!ok) out <- c(out, paste(k, "interval not mirrored"))
    }
  }
  out
}

test_that("direction sweep: every reverse_* flag of every exported route gives the mirror estimate", {
  n_flags <- 0L
  problems <- character(0)
  for (fn in routes) {
    fm <- names(formals(get(fn, envir = ns)))
    rev <- grep("^reverse", fm, value = TRUE)
    if (!length(rev)) next
    a <- V[intersect(names(V), fm)]
    for (r in rev) a[[r]] <- FALSE
    base <- call1(fn, a)
    est <- est_of(base)
    if (!length(est)) {
      # a proportion: the complement
      expect_true("prop" %in% names(base), info = fn)
      for (r in rev) {
        a2 <- a; a2[[r]] <- TRUE
        b <- call1(fn, a2)
        n_flags <- n_flags + 1L
        expect_equal(b$prop, 1 - base$prop, tolerance = 1e-9, info = paste(fn, r))
        expect_equal(b$prop_se, base$prop_se, tolerance = 1e-9, info = paste(fn, r))
        expect_equal(c(b$prop_ci_lo, b$prop_ci_up), 1 - c(base$prop_ci_up, base$prop_ci_lo),
                     tolerance = 1e-9, info = paste(fn, r))
      }
      next
    }
    arm <- rev[grepl("_(exp|nexp)$", rev)]
    cmp <- setdiff(rev, arm)
    for (r in cmp) {
      # A route that reads an odds ratio or a risk ratio (es_from_logreg_t()) takes the flag of the
      # ratio it reads (QH9 of the broad audit of 59f8bb0, 2026-11-22): each of the two flags is read
      # with the inputs of its own ratio only, so a flag that ignores its ratio is still seen
      a_r <- a; base_r <- base; est_r <- est
      if (all(c("reverse_or", "reverse_rr") %in% rev) && r %in% c("reverse_or", "reverse_rr")) {
        a_r <- a[setdiff(names(a), if (r == "reverse_rr") c("or", "logor") else c("rr", "logrr"))]
        base_r <- call1(fn, a_r); est_r <- est_of(base_r)
      }
      a2 <- a_r; a2[[r]] <- TRUE
      b <- call1(fn, a2)
      n_flags <- n_flags + 1L
      if (r %in% sign_only) {
        for (k in est_r) expect_true(sign(b[[k]][1]) == -sign(base_r[[k]][1]), info = paste(fn, r, k))
      } else {
        p <- mirror_problems(base_r, b, est_r)
        if (length(p)) problems <- c(problems, paste(fn, r, paste(p, collapse = " | ")))
      }
    }
    for (stem in unique(sub("_(exp|nexp)$", "", arm))) {
      fe <- paste0(stem, "_exp"); fx <- paste0(stem, "_nexp")
      if (!all(c(fe, fx) %in% arm)) {
        problems <- c(problems, paste(fn, stem, "has one arm flag only"))
        next
      }
      ae <- a; ae[[fe]] <- TRUE
      ax <- a; ax[[fx]] <- TRUE
      ab <- a; ab[[fe]] <- TRUE; ab[[fx]] <- TRUE
      be <- call1(fn, ae); bx <- call1(fn, ax); bb <- call1(fn, ab)
      n_flags <- n_flags + 2L
      p <- c(mirror_problems(base, bb, est), mirror_problems(be, bx, est))
      if (length(p)) problems <- c(problems, paste(fn, stem, paste(p, collapse = " | ")))
    }
  }
  expect_gt(n_flags, 90)
  expect_identical(problems, character(0))
})

test_that("direction sweep: a vector flag c(TRUE, FALSE) gives each row its own direction (jC-08)", {
  # two identical rows, the flag TRUE on one and FALSE on the other: each row is the one-row
  # call with its own flag, on every numeric column (a route that reads the flag of row 1 only
  # gives row 2 the direction of row 1)
  n_pairs <- 0L
  problems <- character(0)
  for (fn in routes) {
    fm <- names(formals(get(fn, envir = ns)))
    rev <- grep("^reverse", fm, value = TRUE)
    if (!length(rev)) next
    a <- V[intersect(names(V), fm)]
    for (r in rev) a[[r]] <- FALSE
    one_F <- call1(fn, a)
    a2 <- lapply(a, function(v) if (is.matrix(v)) v[c(1, 1), , drop = FALSE] else rep(v, 2))
    for (r in rev) {
      a1 <- a; a1[[r]] <- TRUE
      one_T <- call1(fn, a1)
      for (pat in list(c(TRUE, FALSE), c(FALSE, TRUE))) {
        a3 <- a2; a3[[r]] <- pat
        two <- call1(fn, a3)
        n_pairs <- n_pairs + 1L
        for (row in 1:2) {
          ref <- if (pat[row]) one_T else one_F
          num <- names(ref)[vapply(ref, is.numeric, logical(1))]
          bad <- num[!vapply(num, function(k) eqv(ref[[k]][1], two[[k]][row]), logical(1))]
          if (length(bad)) {
            problems <- c(problems, sprintf("%s %s c(%s) row %d: %s", fn, r,
                                            paste(pat, collapse = ","), row, paste(bad, collapse = ", ")))
          }
        }
      }
    }
  }
  expect_gt(n_pairs, 180)
  expect_identical(problems, character(0))
})

test_that("direction sweep: a flag given as text is read as the logical columns are (yC-01, lot 4 of 2.0.2)", {
  # The vocabulary of the logical columns ("yes", "no", ...), given to a route in a direct call:
  # "yes" gives what TRUE gives and "no" what FALSE gives, on every flag that changes an estimate;
  # an unreadable word gives what FALSE gives, with a warning naming the argument. yC-01 of the
  # verification of the change-t and Mann-Whitney batches (2026-11-29): eighteen flags read "yes" as
  # FALSE; lot 4 of 2.0.2 (2026-12-04): the 88 others gave no estimate on a text
  n_flags <- 0L
  n_read <- 0L
  problems <- character(0)
  for (fn in routes) {
    fm <- names(formals(get(fn, envir = ns)))
    rev <- grep("^reverse", fm, value = TRUE)
    if (!length(rev)) next
    a <- V[intersect(names(V), fm)]
    for (r in rev) a[[r]] <- FALSE
    for (r in rev) {
      aT <- a; aT[[r]] <- TRUE
      bF <- call1(fn, a); bT <- call1(fn, aT)
      est <- est_of(bF)
      if (!length(est)) est <- intersect("prop", names(bF))
      same <- function(b, ref) all(vapply(est, function(k) eqv(ref[[k]][1], b[[k]][1]), logical(1)))
      if (same(bT, bF)) next
      n_flags <- n_flags + 1L
      for (txt in c("yes", "no")) {
        aX <- a; aX[[r]] <- txt
        bX <- tryCatch(call1(fn, aX), error = function(e) NULL)
        want <- if (txt == "yes") bT else bF
        if (is.null(bX) || !same(bX, want)) problems <- c(problems, sprintf("%s %s = '%s'", fn, r, txt))
        if (txt == "yes" && !is.null(bX) && same(bX, want)) n_read <- n_read + 1L
      }
      aM <- a; aM[[r]] <- "maybe"
      w <- character(0)
      bM <- withCallingHandlers(tryCatch(as.data.frame(do.call(fn, aM)), error = function(e) NULL),
                                warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
                                message = function(m) invokeRestart("muffleMessage"))
      if (is.null(bM) || !same(bM, bF) || !any(grepl(paste0("'", r, "'"), w, fixed = TRUE))) {
        problems <- c(problems, sprintf("%s %s = 'maybe'", fn, r))
      }
    }
  }
  expect_gt(n_flags, 110)
  expect_identical(n_read, n_flags)
  expect_identical(problems, character(0))
})

test_that("direction sweep: pool_arms() pools a statistic only when its direction flag agrees across the rows", {
  # The table is checked against the routes, not read alone (jC-08): every registered reverse_*
  # flag that an exported route reads beside an arm column pool_arms() combines is in it.
  registered <- grep("^reverse_", colnames(q(.check_data(data.frame(study_id = "a", n_exp = 10)))),
                     value = TRUE)
  combined <- unique(unlist(lapply(c("exp", "nexp"), function(s) {
    p <- .pool_cols(s)
    setdiff(unlist(p, use.names = FALSE), c(p$na_cols, p$cis, p$n))
  })))
  # A route that reads a statistic of the comparison which the pooling sets to NA
  # (.pool_comparison_cols()) gives nothing on a pooled row whatever its flag, so its flag sets
  # the direction of no column that survives the pooling: the rule .pool_direction_cols() states
  # for the flags it leaves out. Read from the code, not from a list of routes (the t and F of
  # the changes of two groups, 2026-11-28, read the two mean changes beside their statistic).
  comp <- .pool_comparison_cols()
  reads <- lapply(stats::setNames(routes, routes), function(fn) names(formals(get(fn, envir = ns))))
  # (the two matrices of the ordered categories are one column per category in convert_df())
  reads$es_from_ordinal_counts <- c(reads$es_from_ordinal_counts, .ordinal_cols("exp"), .ordinal_cols("nexp"))
  governing <- unique(unlist(lapply(reads, function(fm) {
    if (length(intersect(fm, combined)) && !length(intersect(fm, comp))) intersect(grep("^reverse_", fm, value = TRUE), registered)
  })))
  # the rule removes no flag the table holds: each one is read by a route with no such statistic
  expect_identical(setdiff(names(.pool_direction_cols("exp")), governing), character(0))
  expect_gt(length(governing), 5)
  expect_identical(setdiff(governing, names(.pool_direction_cols("exp"))), character(0))
  fill <- function(col, side) {
    st <- sub(paste0("_", side, "$"), "", col)
    if (grepl("^n_cases", st)) return(c(5, 7))
    if (grepl("^n_controls", st)) return(c(15, 13))
    if (grepl("^prop_cases", st)) return(c(0.25, 0.35))
    if (grepl("^time", st)) return(c(100, 120))
    if (grepl("_sd_lo$", st)) return(c(8, 10))
    if (grepl("_sd_up$", st)) return(c(12, 14))
    if (grepl("_se_lo$", st)) return(c(9.6, 11.5))
    if (grepl("_se_up$", st)) return(c(10.4, 12.5))
    if (grepl("_ci_lo$", st)) return(c(9, 11))
    if (grepl("_ci_up$", st)) return(c(11, 13))
    if (grepl("_sd$", st)) return(c(2, 2.5))
    if (grepl("_se$", st)) return(c(0.4, 0.5))
    c(10, 12)
  }
  n_rules <- 0L
  for (side in c("exp", "nexp")) {
    rules <- .pool_direction_cols(side)
    other <- if (side == "exp") "nexp" else "exp"
    for (fl in names(rules)) {
      x <- data.frame(study_id = "a", pool_side = side, n_exp = c(20, 25), n_nexp = c(20, 25))
      x[[paste0("n_", other)]] <- 30
      for (cc in rules[[fl]]) x[[cc]] <- fill(cc, side)
      x$keep_me <- c(1, 1)            # a column no flag governs
      same <- x; same[[fl]] <- c(TRUE, TRUE)
      diffr <- x; diffr[[fl]] <- c(TRUE, FALSE)
      p_same <- q(pool_arms(same, "study_id", "pool_side", method = "pool"))
      w <- character(0)
      p_diff <- withCallingHandlers(pool_arms(diffr, "study_id", "pool_side", method = "pool"),
                                    warning = function(e) {
                                      w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
                                    })
      n_rules <- n_rules + 1L
      gov <- intersect(rules[[fl]], names(p_same))
      pooled <- gov[!is.na(unlist(p_same[1, gov]))]
      expect_true(length(pooled) > 0, info = paste(side, fl))
      expect_true(all(is.na(unlist(p_diff[1, gov]))), info = paste(side, fl))
      expect_true(any(grepl(paste0("'", fl, "' (row 1 = TRUE, row 2 = FALSE)"), w, fixed = TRUE)),
                  info = paste(side, fl))
      ungov <- setdiff(names(x), c(gov, fl, "pool_side"))
      for (cc in intersect(ungov, names(p_same))) {
        expect_identical(p_diff[[cc]], p_same[[cc]], info = paste(side, fl, cc))
      }
    }
  }
  expect_equal(n_rules, 2L * length(.pool_direction_cols("exp")))
})

test_that("direction sweep: the post-computation checks read the flag the logistic-regression route read (fF-01)", {
  # (3) of the third round of the broad audit of 59f8bb0 (verification of 2026-11-22, fF-01): the
  # reader of the checks after the computation (.route_reversed(), B5's side and D2's table) takes
  # the flag of the ratio es_from_logreg_t() read on the row, from the route's record
  # (attr(<metaConvert>, "logreg_ratio_read")), on every arrangement of the two ratios, the
  # degenerate cells kept under correct_inputs = FALSE included: the flag is reversed by the reader
  # exactly where the route's estimate is the mirror of the one without the flag
  cells <- list(or_only = list(or = 2), rr_only = list(rr = 1.5), both = list(or = 2, rr = 1.5),
                logor_only = list(logor = log(2)), rr_or_zero = list(rr = 1.5, or = 0),
                rr_or_inf = list(rr = 1.5, or = Inf), rr_logor_minf = list(rr = 1.5, logor = -Inf))
  est_lr <- function(o) {
    fr <- Filter(function(f) "info_used" %in% names(f) && identical(as.character(f$info_used[1]), "logreg_t"),
                 unclass(o))[[1]]
    v <- c(fr$logor[1], fr$logrr[1])
    v[is.finite(v)][1]
  }
  n_cases <- 0L
  for (k in names(cells)) for (fl in c("reverse_or", "reverse_rr")) {
    d0 <- data.frame(c(list(study_id = "a", n_exp = 100, n_nexp = 100, n_cases = 40, n_controls = 160,
                            logreg_t = 2.5), cells[[k]]))
    d1 <- d0; d1[[fl]] <- TRUE
    o0 <- q(convert_df(d0, measure = "logor", correct_inputs = FALSE, verbose = FALSE))
    o1 <- q(convert_df(d1, measure = "logor", correct_inputs = FALSE, verbose = FALSE))
    e0 <- est_lr(o0); e1 <- est_lr(o1)
    if (!length(e0) || !length(e1) || is.na(e0) || is.na(e1)) next
    n_cases <- n_cases + 1L
    route_rev <- isTRUE(all.equal(e1, -e0, tolerance = 1e-9)) && abs(e0) > 1e-12
    read_rev <- .route_reversed("logreg_t", attr(o1, "raw_data"), 1L,
                                ratio_read = attr(o1, "logreg_ratio_read"))
    expect_identical(read_rev, route_rev, info = paste(k, fl))
  }
  expect_gt(n_cases, 10)
})
