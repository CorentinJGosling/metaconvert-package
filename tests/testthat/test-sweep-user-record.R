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
#  4. adding the columns of `needs` gives the estimate, or a reason of its own;
#  6. every (type, measure) pair of the table of the help page (.user_type_gives) gives an
#     estimate from a complete row, and no pair outside it ever does.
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
.ur_sizes <- list(both = c(40, 45, NA), ns = c(NA, NA, 85), none = c(NA, NA, NA),
                  df1 = c(2, 1, NA))
# The grid: every type x size with an SE or an interval, every type without either at two
# sizes, then a complete row per type (every size, the margins, baseline_risk, the ANCOVA
# inputs, an SE and an interval, the conversions that need no table: assertion 6).
.ur_build <- function(measure) {
  g <- rbind(expand.grid(type = .ur_types, size = names(.ur_sizes), mode = c("se", "ci"),
                         stringsAsFactors = FALSE),
             expand.grid(type = .ur_types, size = c("both", "ns"), mode = "none", stringsAsFactors = FALSE),
             expand.grid(type = setdiff(.ur_types[!is.na(.ur_types)], "xyz"), size = "both", mode = "full",
                         stringsAsFactors = FALSE))
  n <- nrow(g)
  d <- data.frame(study_id = sprintf("s%04d", seq_len(n)), stringsAsFactors = FALSE)
  v <- t(vapply(ifelse(is.na(g$type), measure, ifelse(g$type == "xyz", "d", g$type)), .ur_vals,
                numeric(4)))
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
              a6 = character(0))
  tag <- function(i, sc) sprintf("%s %s row %d (%s, %s, %s)", measure, sc, i, g$type[i], g$size[i], g$mode[i])
  read <- c(crude = FALSE, adjusted = FALSE)
  for (sc in c("crude", "adjusted")) {
    sfx <- if (sc == "crude") "crude" else "adj"
    r <- rec[rec$scope == sc, , drop = FALSE]
    entered <- !is.na(d[[paste0("user_es_", sfx)]])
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
  # (dw: the study's own SE a within-group value lacks, H-C4-1)
  if (!measure %in% c("d", "or", "prop", "dw")) r <- r[!grepl("^user_", r$needs), , drop = FALSE]
  if (nrow(r)) {
    rows <- unique(r$row)
    d2 <- d[rows, , drop = FALSE]
    for (k in seq_len(nrow(r))) {
      i <- match(r$row[k], rows)
      for (cl in trimws(strsplit(r$needs[k], "+", fixed = TRUE)[[1]])) {
        if (!cl %in% names(d2)) d2[[cl]] <- NA
        d2[[cl]][i] <- .ur_fill(d2[i, , drop = FALSE], cl, measure, g$type[r$row[k]])
      }
    }
    rec2 <- attr(.ur_run(d2, measure)$res, "user_no_se")
    bad$needs_seen <- unique(r$reason)
    for (k in seq_len(nrow(r))) {
      i <- match(r$row[k], rows)
      r2 <- rec2[rec2$row == i & rec2$scope == r$scope[k], , drop = FALSE]
      if (nrow(r2) != 1 || (!r2$estimate && identical(r2$reason, r$reason[k]))) {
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
  expect_true(all(c("label_unknown", "other_measure", "label_blank_refused", "scale_blocked",
                    "unreachable", "no_se", "no_sizes", "no_arms", "no_margins", "no_baseline_risk",
                    "df_le_1", "small_n", "within_df_le_1", "within_measure", "scope_not_read",
                    "no_user_route") %in% seen),
              info = paste(setdiff(c("label_unknown", "other_measure", "label_blank_refused",
                                     "scale_blocked", "unreachable", "no_se", "no_sizes", "no_arms",
                                     "no_margins", "no_baseline_risk", "df_le_1", "small_n",
                                     "within_df_le_1", "within_measure", "scope_not_read",
                                     "no_user_route"), seen), collapse = ", "))
})

test_that("record sweep 4: adding the columns of 'needs' gives the estimate or a reason of its own", {
  expect_identical(head(.ur_all("a4"), 20), character(0))
  # the causes whose columns were added, under some measure
  seen <- unique(unlist(lapply(.ur_measures, function(m) .ur_check(m)$needs_seen)))
  expect_true(all(c("no_sizes", "no_arms", "no_margins", "no_baseline_risk", "no_se",
                    "label_blank_refused", "within_measure") %in% seen), info = paste(seen, collapse = ", "))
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
