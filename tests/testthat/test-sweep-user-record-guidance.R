# Permanent sweep of the guidance of the user values (assertion 5 of the record sweep, interface I-1
# of the audit of 2026-11-15, the known point Q-F4b-2). The guidance of a user value without an
# estimate reads what the user route recorded (attr(convert_df(), "user_no_se"): the reason, the
# columns that would give the estimate, the degrees of freedom), and on a grid read from the package
# (every measure convert_df() accepts, every type of .known_es_types() and .user_other_measures(),
# the empty label and one label that names no measure, four size configurations, a value with a
# standard error or without, both scopes on each row) two properties are checked:
#  5a. the guidance says the value "cannot be converted" exactly when the route found its type
#      unable to give the measure requested (reason "unreachable", or a value without a standard
#      error under dw, gw or mdw whose type gives that measure with none: the help table);
#  5b. every column the guidance asks to add is one the record names in `needs` (the study's
#      standard error and its interval being one source of variance);
#  5e. the measure requested is named as convert_df() is asked for it ('or'), never by the log scale
#      it is stored on ('logor': eB-06 of the verification of 2026-11-23);
#  5f. a value without a standard error whose cause reads the sizes is offered the study's standard
#      error exactly where the record names it in `needs` (cB-01 of the verification of 2026-11-26).
# It is a file of its own because the record sweep (test-sweep-user-record.R) already takes about a
# minute; the grid is the same in kind, without the complete rows (which have an estimate).
skip_on_cran()

.ug_q <- function(e) suppressWarnings(suppressMessages(e))
.ug_types <- c(metaConvert:::.known_es_types(), metaConvert:::.user_other_measures(), NA, "xyz")
.ug_measures <- unique(sub("^log(or|rr|irr|hr)$", "\\1",
                           c(metaConvert:::.known_es_types(), metaConvert:::.user_other_measures())))
.ug_vals <- function(tp) {
  switch(tp,
    d = , g = , dw = , gw = c(0.5, 0.2), md = , mdw = c(2, 0.8), r = , rp = c(0.3, 0.1),
    z = , zp = c(0.31, 0.11), or = , rr = , irr = , hr = c(2, 0.3),
    logor = , logrr = , logirr = , loghr = c(0.693, 0.3), rd = c(0.15, 0.05), nnt = c(6.67, 2.2),
    logvr = , logcvr = c(0.2, 0.15), prop = c(0.3, 0.05), alpha = , omega = , icc = c(0.85, 0.02),
    sem = c(3, 0.3), stop("no value for ", tp))
}
.ug_sizes <- list(both = c(40, 45, NA), ns = c(NA, NA, 85), none = c(NA, NA, NA), df1 = c(2, 1, NA))
.ug_build <- function(measure) {
  # every type with a standard error; without one, the types the route reads without one (a d,
  # g, r or z, and the empty label) and one other (an odds ratio): the rest give "no_se" alike
  g <- rbind(expand.grid(type = .ug_types, size = names(.ug_sizes), mode = "se", stringsAsFactors = FALSE),
             expand.grid(type = c("d", "g", "r", "z", "or", NA), size = names(.ug_sizes), mode = "none",
                         stringsAsFactors = FALSE))
  v <- t(vapply(ifelse(is.na(g$type), measure, ifelse(g$type == "xyz", "d", g$type)), .ug_vals, numeric(2)))
  d <- data.frame(study_id = sprintf("s%04d", seq_len(nrow(g))), stringsAsFactors = FALSE)
  for (sfx in c("crude", "adj")) {
    d[[paste0("user_es_", sfx)]] <- v[, 1]
    d[[paste0("user_se_", sfx)]] <- ifelse(g$mode == "se", v[, 2], NA)
    d[[paste0("user_es_original_measure_", sfx)]] <- g$type
  }
  sz <- t(vapply(g$size, function(s) .ug_sizes[[s]], numeric(3)))
  d$n_exp <- sz[, 1]; d$n_nexp <- sz[, 2]; d$n_sample <- sz[, 3]
  d$n_cov_ancova <- 1; d$n_items <- 10; d$n_measurements <- 2
  list(d = d, g = g)
}
# the columns a piece of guidance asks to add: the quoted names after each "add ", up to the end of
# that clause
.ug_asked <- function(txt) {
  if (is.na(txt) || !nzchar(txt)) return(character(0))
  parts <- regmatches(txt, gregexpr("add [^.;]*", txt))[[1]]
  parts <- sub(", or .*$", "", parts)
  unique(gsub("'", "", unlist(regmatches(parts, gregexpr("'[A-Za-z0-9_.]+'", parts))), fixed = TRUE))
}
.ug_check <- function(measure) {
  b <- .ug_build(measure)
  res <- .ug_q(convert_df(b$d, measure = measure, verbose = FALSE))
  s <- .ug_q(summary(res, flags = FALSE, guidance = TRUE))
  rec <- attr(res, "user_no_se")
  target <- attr(res, "measure")
  bad <- list(a = character(0), b = character(0), e = character(0), f = character(0), n = 0L,
              nf = 0L, nf_named = 0L, reasons = unique(rec$reason[!rec$estimate]))
  for (k in which(!rec$estimate)) {
    sc <- rec$scope[k]; i <- rec$row[k]
    es <- s[[paste0("es_", sc)]][i]
    if (!is.na(es)) next
    gd <- as.character(s[[paste0("es_guidance_", sc)]][i])
    bad$n <- bad$n + 1L
    tag <- sprintf("%s %s row %d (%s, %s, %s): %s", measure, sc, i, b$g$type[i], b$g$size[i], b$g$mode[i],
                   rec$reason[k])
    unreach <- rec$reason[k] %in% "unreachable"
    # the record keeps 'within_measure' only for a type that gives the measure (H-C4-1): a type the
    # table refuses is 'unreachable', and the guidance then says it cannot be converted
    if (rec$reason[k] %in% "within_measure" && !metaConvert:::.user_type_gives_target(rec$type[k], target)) {
      bad$a <- c(bad$a, paste(tag, "| within_measure for a type that does not give the measure"))
    }
    if (grepl("cannot be converted", gd, fixed = TRUE) != unreach) {
      bad$a <- c(bad$a, paste(tag, "|", substr(gd, 1, 140)))
    }
    # 5e: the measure requested is named as convert_df() is asked for it ('or'), never by the log
    # scale it is stored on (eB-06 of the verification of 2026-11-23); a label typed 'logor' is
    # quoted as typed
    if (grepl("(to|no|measure =) 'log(or|rr|irr|hr)'", gd)) bad$e <- c(bad$e, paste(tag, "|", substr(gd, 1, 140)))
    sfx <- if (sc == "crude") "crude" else "adj"
    # 5f: a value without a standard error whose cause reads the sizes (Hedges' correction on 1 df
    # or less, a correlation of n_sample 3 or less, a model without residual df): the guidance
    # offers the study's standard error exactly where the record names it in `needs`, read on the
    # route with the row's sizes (cB-01 of the verification of 2026-11-26: it said only "check the
    # group sizes", and a correlation's offer was read on a row without sizes)
    if (!isTRUE(rec$has_var[k]) &&
        rec$reason[k] %in% c("df_le_1", "within_df_le_1", "small_n", "no_residual_df")) {
      named <- grepl(paste0("user_se_", sfx), rec$needs[k], fixed = TRUE)
      said <- grepl(paste0("'user_se_", sfx, "'"), gd, fixed = TRUE)
      bad$nf <- bad$nf + 1L
      bad$nf_named <- bad$nf_named + named
      if (!identical(named, said)) bad$f <- c(bad$f, paste(tag, "| needs", rec$needs[k], "|", substr(gd, 1, 160)))
    }
    allowed <- c(if (!is.na(rec$needs[k])) trimws(strsplit(rec$needs[k], "+", fixed = TRUE)[[1]]),
                 paste0(c("user_se_", "user_ci_lo_", "user_ci_up_"), sfx),
                 # the p-value of an adjusted ratio or risk difference gives its SE too (2026-12-31)
                 if (sfx == "adj" && rec$type[k] %in% metaConvert:::.user_pval_types) "user_pval_adj")
    extra <- setdiff(.ug_asked(gd), allowed)
    if (length(extra)) bad$b <- c(bad$b, paste(tag, "| asks", paste(extra, collapse = ", "), "|",
                                               substr(gd, 1, 140)))
  }
  bad
}
.ug_cache <- new.env()
.ug_get <- function(m) {
  if (is.null(.ug_cache[[m]])) .ug_cache[[m]] <- .ug_check(m)
  .ug_cache[[m]]
}

test_that("record sweep 5a: 'cannot be converted' exactly for a type that does not give the measure", {
  expect_true(length(.ug_measures) >= 23)
  n_read <- sum(vapply(.ug_measures, function(m) .ug_get(m)$n, integer(1)))
  expect_gt(n_read, 1000L)
  # the causes the grid reaches (at least these, under some measure)
  seen <- unique(unlist(lapply(.ug_measures, function(m) .ug_get(m)$reasons)))
  expect_true(all(c("unreachable", "within_measure", "no_se", "no_sizes", "no_arms", "no_margins",
                    "no_baseline_risk", "df_le_1", "within_df_le_1", "small_n", "label_unknown",
                    "label_blank_refused", "other_measure", "scale_blocked", "scope_not_read",
                    "no_user_route") %in% seen), info = paste(seen, collapse = ", "))
  a <- unlist(lapply(.ug_measures, function(m) .ug_get(m)$a))
  expect_identical(head(a, 20), character(0))
})

test_that("record sweep 5b: every column the guidance asks to add is in the record's 'needs'", {
  b <- unlist(lapply(.ug_measures, function(m) .ug_get(m)$b))
  expect_identical(head(b, 20), character(0))
})

test_that("record sweep 5f: a cause of the sizes offers the study's SE exactly where the record names it", {
  f <- unlist(lapply(.ug_measures, function(m) .ug_get(m)$f))
  expect_identical(head(f, 20), character(0))
  # (both sides read: lines whose needs name the SE, and lines whose needs do not)
  nf <- sum(vapply(.ug_measures, function(m) .ug_get(m)$nf, integer(1)))
  named <- sum(vapply(.ug_measures, function(m) .ug_get(m)$nf_named, integer(1)))
  expect_gt(named, 10L)
  expect_gt(nf - named, 10L)
})

test_that("record sweep 5e: the guidance names the measure requested, not the log scale it is stored on", {
  e <- unlist(lapply(.ug_measures, function(m) .ug_get(m)$e))
  expect_identical(head(e, 20), character(0))
})

test_that("record sweep 5d: a value its baseline risk cannot convert is asked for no column, with or without an SE", {
  # (fA-06 and fA-03 of the verification of 2026-11-22: a risk of the exposed group outside 0 to 1,
  # or a baseline risk of 1 that the conversions read as missing, holds whatever the standard error,
  # and the guidance asked for one, or for the baseline risk the row had). Every binary type whose
  # conversion reads the baseline risk, under every measure it converts to, beside a baseline risk
  # that leaves the exposed risk outside 0 to 1 and beside a baseline risk of 1, with its standard
  # error and without; and the control, a baseline risk that converts, whose advice gives the estimate.
  conv <- list(rr = c("rd", "nnt"), rd = c("or", "rr"), nnt = c("or", "rr"), or = c("rd", "nnt"))
  bad_v <- list(rr = 4, rd = 0.4, nnt = 2.5, or = NA)
  defects <- character(0)
  for (tp in names(conv)) for (m in conv[[tp]]) for (br in c(0.3, 1)) for (se in c(NA, 0.2)) {
    v <- if (br == 1) .ug_vals(tp)[1] else bad_v[[tp]]
    if (is.na(v)) next
    d <- data.frame(study_id = "a", user_es_crude = v, user_se_crude = se,
                    user_es_original_measure_crude = tp, baseline_risk = br, n_exp = 100, n_nexp = 100)
    res <- .ug_q(convert_df(d, measure = m, verbose = FALSE))
    rec <- attr(res, "user_no_se")
    g <- .ug_q(summary(res, flags = FALSE, guidance = TRUE))$es_guidance_crude
    tag <- sprintf("%s %g under %s, baseline risk %g, SE %s: %s | %s", tp, v, m, br, se,
                   paste(rec$reason, collapse = ","), substr(g, 1, 120))
    if (isTRUE(rec$estimate) || length(.ug_asked(g)) ||
        !rec$reason %in% c("exposed_risk_out_of_range", "baseline_risk_out_of_range") ||
        !grepl("'baseline_risk'", g, fixed = TRUE)) defects <- c(defects, tag)
  }
  # the control: at a baseline risk of 0.3, a risk ratio of 2 without its SE is asked for it, and
  # the SE added gives the risk difference 0.3 (1 - 2) = -0.3
  d <- data.frame(study_id = "a", user_es_crude = 2, user_es_original_measure_crude = "rr", baseline_risk = 0.3)
  g <- .ug_q(summary(.ug_q(convert_df(d, measure = "rd", verbose = FALSE)), guidance = TRUE))$es_guidance_crude
  if (!"user_se_crude" %in% .ug_asked(g)) defects <- c(defects, paste("control: no SE asked |", g))
  d$user_se_crude <- 0.2
  e <- .ug_q(summary(.ug_q(convert_df(d, measure = "rd", verbose = FALSE))))$es_crude
  if (!isTRUE(abs(e + 0.3) < 1e-8)) defects <- c(defects, paste("control: SE added gives", e))
  expect_identical(defects, character(0))
})

test_that("record sweep 5c: a value outside the range of its type is said so, not 'cannot be converted'", {
  # under correct_inputs = TRUE the input checks clear such a value before the route; kept, the
  # route refuses it (reason "out_of_domain") and the guidance gives the range the route read
  out <- list(r = 1.2, rd = 1.5, prop = 1.2, alpha = 1.2, omega = 1.2, icc = -0.6, nnt = 0.5, or = -2)
  defects <- character(0)
  # (a ratio without its label is refused before its range is read: typed only)
  for (tp in names(out)) for (lab in if (tp == "or") tp else c(tp, NA)) {
    d <- data.frame(study_id = "a", user_es_crude = out[[tp]], user_se_crude = 0.1,
                    user_es_original_measure_crude = lab, n_sample = 30, n_measurements = 3,
                    icc_type = "consistency")
    res <- .ug_q(convert_df(d, measure = tp, verbose = FALSE, correct_inputs = FALSE, alpha_to_es = "raw",
                            omega_to_es = "raw", icc_to_es = "raw"))
    rec <- attr(res, "user_no_se")
    g <- .ug_q(summary(res, flags = FALSE, guidance = TRUE))$es_guidance_crude
    if (!any(rec$reason %in% "out_of_domain") || grepl("cannot be converted", g, fixed = TRUE) ||
        !grepl("lies outside the range of", g, fixed = TRUE)) {
      defects <- c(defects, sprintf("%s (label %s): reason %s | %s", tp, lab, paste(rec$reason, collapse = ","),
                                    substr(g, 1, 120)))
    }
  }
  expect_identical(defects, character(0))
})
