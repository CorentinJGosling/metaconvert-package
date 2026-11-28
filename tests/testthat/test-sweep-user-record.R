# Permanent sweep of the record of the user routes (interface I-1 of the audit of 2026-11-15,
# the known point Q-F4b-2): attr(convert_df(), "user_no_se") says what the route made of every
# value entered in user_es_crude / user_es_adj, with its standard error or without, and the
# input note, the guidance and the checks read it instead of restating the route's conditions.
# On a grid read from the package (every measure convert_df() accepts, every type of
# .known_es_types() and .user_other_measures() and the empty label, sizes, variance modes and
# both scopes on each row), five properties of the record are checked:
#  1. every value of a read scope has exactly one line, and nothing else has one;
#  2. `estimate` is what summary() gives on the user route (an estimate and an SE, both finite);
#  3. `reason` is never NA (nor "other") when `estimate` is FALSE;
#  4. adding the columns of `needs` gives the estimate (a 2x2 table the reconstruction refuses
#     aside: eB-02 of the verification of 2026-11-23, dB-01 and dB-02 of that of 2026-11-25);
#  6. every (type, measure) pair of the table of the help page (.user_type_gives) gives an
#     estimate from a complete row, and no pair outside it ever does;
#  8. a value without a standard error whose cause reads the sizes (Hedges' correction on 1 df or
#     less, a correlation of n_sample 3 or less, a model without residual df) and whose `needs`
#     does not name the study's standard error: that standard error, added, gives no estimate
#     (cB-01 of the verification of 2026-11-26).
# (Assertion 5, the guidance, is a block of its own, written by the guidance's owner.)
skip_on_cran()

.ur_q <- function(e) suppressWarnings(suppressMessages(e))
# (with the empty label, and one label that names no measure)
.ur_types <- c(metaConvert:::.known_es_types(), metaConvert:::.user_other_measures(), NA, "xyz")
# the measures of convert_df(): a ratio by its natural name (convert_df() takes its log)
.ur_measures <- unique(sub("^log(or|rr|irr|hr)$", "\\1",
                           c(metaConvert:::.known_es_types(), metaConvert:::.user_other_measures())))
.ur_target <- function(m) if (m %in% c("or", "rr", "irr", "hr")) paste0("log", m) else m
# a value, its SE and a 95% interval, per type
.ur_vals <- function(tp) {
  switch(tp,
    d = , g = , dw = , gw = c(0.5, 0.2, 0.108, 0.892),
    md = , mdw = c(2, 0.8, 0.432, 3.568),
    r = , rp = c(0.3, 0.1, 0.10, 0.48),
    z = , zp = c(0.31, 0.11, 0.094, 0.526),
    or = , rr = , irr = , hr = c(2, 0.3, 1.11, 3.60),
    logor = , logrr = , logirr = , loghr = c(0.693, 0.3, 0.105, 1.281),
    rd = c(0.15, 0.05, 0.052, 0.248),
    nnt = c(6.67, 2.2, 4, 19),
    logvr = , logcvr = c(0.2, 0.15, -0.094, 0.494),
    prop = c(0.3, 0.05, 0.2, 0.4),
    alpha = , omega = , icc = c(0.85, 0.02, 0.81, 0.89),
    sem = c(3, 0.3, 2.4, 3.6),
    stop("no value for ", tp))
}
# (df1a, two groups of 2 beside the covariate of the grid, is 1 residual df in the adjusted scope
# and 2 in the crude one, read without a standard error only: an adjusted md, d or g there under g
# was asked for cov_outcome_r, which added gave no g, cG-01 of the verification of 2026-11-26)
# (five, two groups of 5 beside a value of 2.6 without a standard error, mode "big": under z its d has
# a biserial correlation above 1, which holds whatever cov_outcome_r is added, so the adjusted scope is
# not asked for it, bB-02 of the verification of 2026-11-27)
.ur_sizes <- list(both = c(40, 45, NA), ns = c(NA, NA, 85), none = c(NA, NA, NA),
                  df1 = c(2, 1, NA), df1a = c(2, 2, NA), five = c(5, 5, NA))
# The null and the bounds of the range of each type (those of the values -1, 0 and 1 that its
# range admits, read from .user_out_of_domain()) and its usual value, with its SE, every size
# and two baseline risks, under every value of the two conversion options of a ratio (or_to_rr,
# rr_to_or, read from .method_option_values()): the values where a conversion is lost for a
# cause of its own, an infinite NNT, a risk of the exposed group outside 0 to 1, a table with
# no real solution (broad audit of 59f8bb0, hB-03: the grid drew none of them, and the record
# said "other" there). Assertion 3.
.ur_edges <- function() {
  mo <- metaConvert:::.method_option_values()
  k_max <- max(length(mo$or_to_rr), length(mo$rr_to_or))
  out <- NULL
  for (tp in setdiff(.ur_types[!is.na(.ur_types)], "xyz")) {
    v <- c(-1, 0, 1)
    v <- unique(c(v[!metaConvert:::.user_out_of_domain(tp, v)], .ur_vals(tp)[1]))
    ks <- if (tp %in% c("or", "logor", "rr", "logrr")) seq_len(k_max) else 1L
    # (a baseline risk of 1, which the conversions read as missing, beside the types that read one:
    # fA-03 of the verification of 2026-11-22, a reason of its own, not a missing baseline risk; and
    # no baseline risk beside a ratio, whose null value of 1 gives an NNT of no baseline risk: dB-01 of
    # the verification of 2026-11-25, the record asked for one)
    brs <- if (tp %in% c("or", "logor", "rr", "logrr")) c(0.2, 0.6, 1, NA) else
      if (tp %in% c("rd", "nnt")) c(0.2, 0.6, 1) else c(0.2, 0.6)
    for (br in brs) for (k in if (is.na(br) || br == 1) 1L else ks) {
      out <- rbind(out, data.frame(type = tp, val = v, br = br,
                                   or_to_rr = mo$or_to_rr[min(k, length(mo$or_to_rr))],
                                   rr_to_or = mo$rr_to_or[min(k, length(mo$rr_to_or))],
                                   stringsAsFactors = FALSE))
    }
  }
  out
}
# The grid: every type x size with an SE or an interval, every type without either at three
# sizes, then a complete row per type (every size, the margins, baseline_risk, the ANCOVA
# inputs, an SE and an interval, the conversions that need no table: assertion 6).
.ur_build <- function(measure) {
  # (without either at the sizes of one degree of freedom too: a model without residual df, or a
  # Hedges' correction on 1 df, holds whatever the standard error, dB-02 of the verification of
  # 2026-11-25: the record of an md asked for its standard error, which added gave nothing)
  g <- rbind(expand.grid(type = .ur_types, size = setdiff(names(.ur_sizes), c("df1a", "five")), mode = c("se", "ci"),
                         stringsAsFactors = FALSE),
             # (a large d or g at 5 + 5, without either: bB-02)
             expand.grid(type = c("d", "g", NA), size = "five", mode = "big", stringsAsFactors = FALSE),
             expand.grid(type = .ur_types, size = c("both", "ns", "df1"), mode = "none", stringsAsFactors = FALSE),
             # (df1a for the types whose standardized measures read the residual df, and the empty label)
             expand.grid(type = c("d", "g", "md", "r", "z", "or", NA), size = "df1a", mode = "none",
                         stringsAsFactors = FALSE),
             expand.grid(type = setdiff(.ur_types[!is.na(.ur_types)], "xyz"), size = "both", mode = "full",
                         stringsAsFactors = FALSE))
  n <- nrow(g)
  d <- data.frame(study_id = sprintf("s%04d", seq_len(n)), stringsAsFactors = FALSE)
  v <- t(vapply(ifelse(is.na(g$type), measure, ifelse(g$type == "xyz", "d", g$type)), .ur_vals,
                numeric(4)))
  v[g$mode == "big", 1] <- 2.6
  for (sfx in c("crude", "adj")) {
    d[[paste0("user_es_", sfx)]] <- v[, 1]
    d[[paste0("user_se_", sfx)]] <- ifelse(g$mode %in% c("se", "full"), v[, 2], NA)
    d[[paste0("user_ci_lo_", sfx)]] <- ifelse(g$mode %in% c("ci", "full"), v[, 3], NA)
    d[[paste0("user_ci_up_", sfx)]] <- ifelse(g$mode %in% c("ci", "full"), v[, 4], NA)
    d[[paste0("user_es_original_measure_", sfx)]] <- g$type
  }
  sz <- t(vapply(g$size, function(s) .ur_sizes[[s]], numeric(3)))
  d$n_exp <- sz[, 1]; d$n_nexp <- sz[, 2]; d$n_sample <- sz[, 3]
  full <- g$mode == "full"
  d$n_sample[full] <- 85
  d$n_cases <- ifelse(full, 30, NA); d$n_controls <- ifelse(full, 55, NA)
  d$baseline_risk <- ifelse(full, 0.2, NA)
  d$cov_outcome_r <- ifelse(full, 0.4, NA)
  d$n_cov_ancova <- 1
  d$or_to_rr <- ifelse(full, "grant", NA); d$rr_to_or <- ifelse(full, "grant", NA)
  d$n_items <- 10; d$n_measurements <- 2
  # the edge rows (.ur_edges()): every size, the margins, a baseline risk, both scopes
  e <- .ur_edges()
  de <- data.frame(study_id = sprintf("e%04d", seq_len(nrow(e))), stringsAsFactors = FALSE)
  for (sfx in c("crude", "adj")) {
    de[[paste0("user_es_", sfx)]] <- e$val
    de[[paste0("user_se_", sfx)]] <- vapply(e$type, function(tp) .ur_vals(tp)[2], numeric(1))
    de[[paste0("user_ci_lo_", sfx)]] <- NA_real_
    de[[paste0("user_ci_up_", sfx)]] <- NA_real_
    de[[paste0("user_es_original_measure_", sfx)]] <- e$type
  }
  de$n_exp <- 40; de$n_nexp <- 45; de$n_sample <- 85; de$n_cases <- 30; de$n_controls <- 55
  de$baseline_risk <- e$br; de$cov_outcome_r <- 0.4; de$n_cov_ancova <- 1
  de$or_to_rr <- e$or_to_rr; de$rr_to_or <- e$rr_to_or
  de$n_items <- 10; de$n_measurements <- 2
  d <- rbind(d, de[names(d)])
  g <- rbind(g, data.frame(type = e$type, size = "both", mode = "edge", stringsAsFactors = FALSE))
  list(d = d, g = g)
}
.ur_run <- function(d, measure, ...) {
  res <- .ur_q(convert_df(d, measure = measure, verbose = FALSE, ...))
  list(res = res, s = .ur_q(summary(res, flags = FALSE, guidance = FALSE)))
}
# a value of `col` consistent with the sizes the row already has (the input checks clear sizes
# that contradict one another), for assertion 4
.ur_fill <- function(row, col, measure, type) {
  ns <- row$n_sample; ne <- row$n_exp; nn <- row$n_nexp
  tot <- if (!is.na(ns)) ns else if (!is.na(ne) && !is.na(nn)) ne + nn else NA
  switch(col,
    n_exp = if (!is.na(ns) && !is.na(nn)) ns - nn else if (!is.na(ns)) ceiling(ns / 2) else 40,
    n_nexp = if (!is.na(ns) && !is.na(ne)) ns - ne else if (!is.na(ns)) ns - ceiling(ns / 2) else 45,
    n_sample = if (!is.na(ne) && !is.na(nn)) ne + nn else if (!is.na(ne)) ne + 45 else 85,
    n_cases = if (!is.na(tot)) max(1, floor(tot / 3)) else 30,
    n_controls = if (!is.na(tot)) tot - max(1, floor(tot / 3)) else 55,
    baseline_risk = 0.2, cov_outcome_r = 0.4, unit_increase_iv = 1, sd_iv = 2,
    if (startsWith(col, "user_es_original_measure_")) measure else
      if (startsWith(col, "user_se_")) .ur_vals(if (is.na(type)) measure else type)[2] else
        stop("no value for the column ", col))
}

.ur_cache <- new.env()
.ur_check <- function(measure) {
  if (!is.null(.ur_cache[[measure]])) return(.ur_cache[[measure]])
  b <- .ur_build(measure)
  d <- b$d; g <- b$g
  out <- .ur_run(d, measure)
  rec <- attr(out$res, "user_no_se"); s <- out$s
  bad <- list(a1 = character(0), a2 = character(0), a3 = character(0), a4 = character(0),
              a6 = character(0), a7 = character(0), a8 = character(0))
  tag <- function(i, sc) sprintf("%s %s row %d (%s, %s, %s)", measure, sc, i, g$type[i], g$size[i], g$mode[i])
  read <- c(crude = FALSE, adjusted = FALSE)
  for (sc in c("crude", "adjusted")) {
    sfx <- if (sc == "crude") "crude" else "adj"
    r <- rec[rec$scope == sc, , drop = FALSE]
    # the values the routes received: the input checks set some to missing (a correlation of
    # 1 or -1 of the edge rows, with its interval)
    entered <- !is.na(attr(out$res, "raw_data")[[paste0("user_es_", sfx)]])
    cnt <- tabulate(r$row, nbins = nrow(d))
    for (i in which(cnt != entered)) bad$a1 <- c(bad$a1, paste(tag(i, sc), "lines:", cnt[i]))
    read[sc] <- !all(r$reason %in% c("scope_not_read", "no_user_route"))
    ss <- paste0("_", sc)
    fin <- is.finite(s[[paste0("es", ss)]][r$row]) & is.finite(s[[paste0("se", ss)]][r$row]) &
      s[[paste0("info_used", ss)]][r$row] %in% paste0("user_input_", sfx)
    for (k in which(r$estimate != fin)) {
      bad$a2 <- c(bad$a2, sprintf("%s: record %s, summary %s", tag(r$row[k], sc), r$estimate[k], fin[k]))
    }
    # (how many values were compared, against how many were entered: every one, with its SE or not)
    bad$n2 <- c(bad$n2, setNames(c(nrow(r), sum(entered)), paste(sc, c("compared", "entered"))))
    for (k in which(!r$estimate & (is.na(r$reason) | r$reason == "other"))) {
      bad$a3 <- c(bad$a3, sprintf("%s: reason %s", tag(r$row[k], sc), r$reason[k]))
    }
    # 7: the quantile of the interval the route built (`ci_crit`, interface I-A6 of the second
    # correction round of the broad audit): (a) it gives the width of the interval the route
    # returns for the measure requested, 2 x ci_crit x SE; (b) an interval entered on the type
    # requested is handed back, so it has none; (c) a standard error entered on that type gives
    # the Wald interval; (d) a d or g without one, read as the native column, has its quantile
    fr <- Filter(function(f) identical(as.character(unique(f$info_used)[1]), paste0("user_input_", sfx)),
                 unclass(out$res))
    if (length(fr) && "ci_crit" %in% names(r)) {
      v <- .ur_q(metaConvert:::.extract_es(fr[[1]], attr(out$res, "measure"), exp = FALSE))
      w <- as.numeric(v$value_ci_up) - as.numeric(v$value_ci_lo)
      tg <- vapply(g$type[r$row], function(tp) if (is.na(tp)) NA_character_ else .ur_target(tp), character(1))
      same <- !is.na(tg) & tg == .ur_target(measure) & !g$type[r$row] %in% c("r", "rp", "nnt")
      for (k in seq_len(nrow(r))) {
        i <- r$row[k]; cc <- r$ci_crit[k]
        if (is.finite(cc) && !isTRUE(abs(w[i] - 2 * cc * as.numeric(v$se_value)[i]) <= 1e-8 * max(1, abs(w[i])))) {
          bad$a7 <- c(bad$a7, sprintf("%s: ci_crit %g, width %g", tag(i, sc), cc, w[i]))
        }
        if (!r$estimate[k] || !same[k]) next
        if (g$mode[i] %in% c("ci", "full") && !is.na(cc)) bad$a7 <- c(bad$a7, sprintf("%s: entered interval, ci_crit %g", tag(i, sc), cc))
        if (g$mode[i] %in% "se" && !isTRUE(abs(cc - qnorm(.975)) < 1e-10)) {
          bad$a7 <- c(bad$a7, sprintf("%s: entered SE, ci_crit %s", tag(i, sc), format(cc)))
        }
        if (g$mode[i] %in% "none" && g$type[i] %in% c("d", "g") && !is.finite(cc)) {
          bad$a7 <- c(bad$a7, sprintf("%s: native column, ci_crit NA", tag(i, sc)))
        }
      }
      bad$n7 <- c(bad$n7, sum(is.finite(r$ci_crit)))
    }
    # (a scope the measure does not read has no user route in the hierarchy, but its lines have
    # the column)
    if (!"ci_crit" %in% names(rec)) bad$a7 <- c(bad$a7, sprintf("%s %s: no ci_crit in the record", measure, sc))
    # 6: the complete rows, against the table (alpha, omega and icc are refused on the default
    # Bonett scale: see the block on the analysis scales below)
    if (read[sc]) {
      for (k in which(r$row %in% which(g$mode == "full"))) {
        tp <- g$type[r$row[k]]
        expect <- metaConvert:::.user_type_gives_target(tp, .ur_target(measure))
        ok <- if (expect) r$estimate[k] || (tp == measure && r$reason[k] %in% "scale_blocked") else
          !r$estimate[k] && r$reason[k] %in% c("unreachable", "other_measure")
        if (!ok) bad$a6 <- c(bad$a6, sprintf("%s: table %s, record %s (%s)", tag(r$row[k], sc), expect,
                                             r$estimate[k], r$reason[k]))
      }
    }
  }
  # 4: the columns of `needs` added to the rows that name some. The SE and the label a value
  # lacks are asked alike under every measure: they are re-run under three measures only, and
  # every other column under every measure that names it (the run is the cost of the sweep)
  r <- rec[!rec$estimate & !is.na(rec$needs) & !rec$row %in% which(g$mode == "full"), , drop = FALSE]
  # (dw: the study's own SE a within-group value lacks, H-C4-1; g: Hedges' correction on 1 df, which
  # holds whatever is added, cG-01 of the verification of 2026-11-26, and the study's SE a g at 1 df
  # under g needs, cB-01)
  if (!measure %in% c("d", "or", "prop", "dw", "g")) r <- r[!grepl("^user_", r$needs), , drop = FALSE]
  # 8: the values without a standard error whose cause reads the sizes and whose `needs` does not
  # name the study's standard error, re-run with it, on copies of their rows after those of 4
  rv <- rec[!rec$estimate & !rec$has_var & !rec$row %in% which(g$mode == "full") &
              rec$reason %in% c("df_le_1", "within_df_le_1", "small_n", "no_residual_df") &
              !grepl("user_se_", rec$needs, fixed = TRUE), , drop = FALSE]
  bad$n8 <- nrow(rv)
  if (nrow(r) || nrow(rv)) {
    rows <- unique(r$row)
    d2 <- d[rows, , drop = FALSE]
    for (k in seq_len(nrow(r))) {
      i <- match(r$row[k], rows)
      for (cl in trimws(strsplit(r$needs[k], "+", fixed = TRUE)[[1]])) {
        if (!cl %in% names(d2)) d2[[cl]] <- NA
        d2[[cl]][i] <- .ur_fill(d2[i, , drop = FALSE], cl, measure, g$type[r$row[k]])
      }
    }
    rows_v <- unique(rv$row)
    d3 <- d[rows_v, , drop = FALSE]
    for (k in seq_len(nrow(rv))) {
      sfx <- if (rv$scope[k] == "crude") "crude" else "adj"
      i <- match(rv$row[k], rows_v)
      d3[[paste0("user_se_", sfx)]][i] <- .ur_fill(d3[i, , drop = FALSE], paste0("user_se_", sfx), measure,
                                                    g$type[rv$row[k]])
    }
    for (cl in setdiff(names(d2), names(d3))) d3[[cl]] <- NA
    n4 <- nrow(d2)
    rec2 <- attr(.ur_run(rbind(d2, d3[names(d2)]), measure)$res, "user_no_se")
    for (k in seq_len(nrow(rv))) {
      r3 <- rec2[rec2$row == n4 + match(rv$row[k], rows_v) & rec2$scope == rv$scope[k], , drop = FALSE]
      if (nrow(r3) != 1 || r3$estimate) {
        bad$a8 <- c(bad$a8, sprintf("%s: %s, needs %s, the study's SE added gives %s", tag(rv$row[k], rv$scope[k]),
                                    rv$reason[k], rv$needs[k], if (nrow(r3)) r3$estimate else "no line"))
      }
    }
    bad$needs_seen <- unique(r$reason)
    for (k in seq_len(nrow(r))) {
      i <- match(r$row[k], rows)
      r2 <- rec2[rec2$row == i & rec2$scope == r$scope[k], , drop = FALSE]
      # (nor a reason that asks for another column: `needs` names every column the estimate needs,
      # so a value without SE whose conversion reads a baseline risk, margins or a size is asked for
      # both at once, eB-02 of the verification of 2026-11-23; nor any other reason: `needs` names the
      # columns whose addition gives the estimate, so a cause that holds whatever is added is said in
      # their place, the NNT of a ratio of 1 and a model without residual df, dB-01 and dB-02 of the
      # verification of 2026-11-25; a refused 2x2 table depends on the values entered, not on a
      # missing column)
      if (nrow(r2) != 1 || (!r2$estimate && !startsWith(r2$reason, "table_"))) {
        bad$a4 <- c(bad$a4, sprintf("%s: %s, adding %s gives %s", tag(r$row[k], r$scope[k]), r$reason[k],
                                    r$needs[k], if (nrow(r2)) paste(r2$estimate, r2$reason) else "no line"))
      }
    }
  }
  bad$read <- read
  bad$reasons <- table(rec$reason)
  .ur_cache[[measure]] <- bad
  bad
}
.ur_all <- function(key) unlist(lapply(.ur_measures, function(m) .ur_check(m)[[key]]))

test_that("record sweep 1: one line per value entered, in each scope, under every measure", {
  expect_true(length(.ur_measures) >= 23)
  expect_true(length(.ur_types) >= 28)
  expect_identical(head(.ur_all("a1"), 20), character(0))
})

test_that("record sweep 2: 'estimate' is what summary() gives on the user route", {
  expect_identical(head(.ur_all("a2"), 20), character(0))
  # and every value entered was compared, with its standard error or without
  n2 <- do.call(rbind, lapply(.ur_measures, function(m) .ur_check(m)$n2))
  expect_identical(n2[, grepl("compared", colnames(n2))], n2[, grepl("entered", colnames(n2))],
                   ignore_attr = TRUE)
})

test_that("record sweep 3: every value without an estimate has a reason, never 'other'", {
  expect_identical(head(.ur_all("a3"), 20), character(0))
  # the grid reaches the causes of the record (at least these, under some measure)
  seen <- unique(unlist(lapply(.ur_measures, function(m) names(.ur_check(m)$reasons))))
  # (with the causes of the broad audit of 59f8bb0: hB-03 on the edge rows, hB-10 for an
  # adjusted md without cov_outcome_r)
  want <- c("label_unknown", "other_measure", "label_blank_refused", "scale_blocked",
            "unreachable", "no_se", "no_sizes", "no_arms", "no_margins", "no_baseline_risk",
            "df_le_1", "small_n", "within_df_le_1", "within_measure", "scope_not_read",
            "no_user_route", "null_effect_nnt", "exposed_risk_out_of_range",
            "dipietrantonj_no_solution", "no_cov_outcome_r", "baseline_risk_out_of_range")
  expect_true(all(want %in% seen), info = paste(setdiff(want, seen), collapse = ", "))
})

test_that("record sweep 4: adding the columns of 'needs' gives the estimate", {
  expect_identical(head(.ur_all("a4"), 20), character(0))
  # the causes whose columns were added, under some measure
  seen <- unique(unlist(lapply(.ur_measures, function(m) .ur_check(m)$needs_seen)))
  expect_true(all(c("no_sizes", "no_arms", "no_margins", "no_baseline_risk", "no_se",
                    "label_blank_refused", "within_measure") %in% seen), info = paste(seen, collapse = ", "))
})

test_that("record sweep 8: a cause of the sizes whose 'needs' names no SE holds with the study's SE", {
  expect_identical(head(.ur_all("a8"), 20), character(0))
  # (lines read, over every measure: the grid reaches these causes without a standard error)
  expect_gt(sum(.ur_all("n8")), 50L)
})

test_that("record sweep 7: the quantile of each interval the route built is recorded, and none for an interval entered", {
  expect_identical(head(.ur_all("a7"), 20), character(0))
  # (lines with a quantile, over every measure)
  expect_gt(sum(.ur_all("n7")), 500L)
})

test_that("record sweep 6: the table of the measures each type gives is exact on complete rows", {
  expect_identical(head(.ur_all("a6"), 20), character(0))
  # every measure reads the crude user route but sem, which reads none
  read <- vapply(.ur_measures, function(m) .ur_check(m)$read[["crude"]], logical(1))
  expect_identical(names(read)[!read], "sem")
  # on the identity scales, a reliability typed as itself is passed through under its own measure
  for (m in c("alpha", "omega", "icc")) {
    d <- data.frame(study_id = "a", user_es_crude = 0.85, user_se_crude = 0.02,
                    user_es_original_measure_crude = m, n_sample = 85, n_items = 10, n_measurements = 2)
    res <- .ur_q(convert_df(d, measure = m, verbose = FALSE, alpha_to_es = "raw", omega_to_es = "raw",
                            icc_to_es = "raw"))
    expect_true(attr(res, "user_no_se")$estimate, info = m)
  }
})
