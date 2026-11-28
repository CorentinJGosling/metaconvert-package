# Permanent sweep of the margin rule (I-1 of the broad audit of 59f8bb0: hA-04, hF-01).
#
# A 2x2 table has four margins, the arms n_exp, n_nexp and the outcomes n_cases, n_controls. Its
# total is the sum of the two arms when both are given, else the sum of the two outcomes, else
# n_sample, and that total gives the missing member of each pair (.complete_margins()). So one
# table entered in any of its writings (two arms and one outcome, one arm and two outcomes, the
# four margins, one arm and one outcome beside n_sample) gives one estimate, whatever an n_sample
# that is not the total of the table (a trial with more arms, an analysis subset).
#
# The routes are found by their formals (every exported route with n_cases or n_controls), the
# statistics they read come from one table, printed as a study prints them, and every output
# column is compared. A route that is not a 2x2 route is declared below with its reason.
# On 59f8bb0 this fails: n_sample completed an outcome before the two arms did (hA-04), and the
# phi and chi-square routes had neither n_nexp nor n_controls (hF-01).
skip_on_cran()

# exposed 30 of 120, non-exposed 11 of 80: 41 cases, 159 controls, 200 participants
.mt_cells <- c(a = 30, b = 90, c = 11, d = 69)
.mt_margins <- c(n_exp = 120, n_nexp = 80, n_cases = 41, n_controls = 159)
.mt_sizes <- c("n_exp", "n_nexp", "n_cases", "n_controls", "n_sample")

# exported functions with n_cases or n_controls that are not 2x2 routes, each with its reason
.mt_not_tables <- c(
  es_from_prop_single_group_counts = paste(
    "a proportion of one group: n_cases and n_sample are its events and its size,",
    "not margins of a 2x2 table"))

.mt_routes <- function() {
  ns <- asNamespace("metaConvert")
  ex <- sort(getNamespaceExports("metaConvert"))
  ex <- ex[vapply(ex, function(f) {
    fn <- get(f, envir = ns)
    is.function(fn) && any(c("n_cases", "n_controls") %in% names(formals(fn)))
  }, logical(1))]
  setdiff(ex, names(.mt_not_tables))
}

# the statistics of the table, rounded as a study prints them
.mt_stats <- local({
  a <- .mt_cells[["a"]]; b <- .mt_cells[["b"]]; c <- .mt_cells[["c"]]; d <- .mt_cells[["d"]]
  z <- qnorm(.975)
  or <- a * d / (b * c); se <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)
  rr <- (a / (a + b)) / (c / (c + d)); kse <- sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
  N <- a + b + c + d
  phi <- (a * d - b * c) / sqrt((a + b) * (c + d) * (a + c) * (b + d))
  rd <- c / (c + d) - a / (a + b)
  rdse <- sqrt((a / (a + b)) * (b / (a + b)) / (a + b) + (c / (c + d)) * (d / (c + d)) / (c + d))
  list(or = round(or, 2), or_ci_lo = round(or * exp(-z * se), 2),
       or_ci_up = round(or * exp(z * se), 2), logor_se = round(se, 3),
       or_pval = signif(2 * pnorm(-log(or) / se), 2), logreg_t = round(log(or) / se, 2),
       rr = round(rr, 2), rr_ci_lo = round(rr * exp(-z * kse), 2),
       rr_ci_up = round(rr * exp(z * kse), 2), logrr_se = round(kse, 3),
       rr_pval = signif(2 * pnorm(-log(rr) / kse), 2),
       phi = round(phi, 4), chisq = round(N * phi^2, 3),
       chisq_pval = signif(pchisq(N * phi^2, 1, lower.tail = FALSE), 3),
       rd = round(rd, 4), rd_se = round(rdse, 4), rd_ci_lo = round(rd - z * rdse, 4),
       rd_ci_up = round(rd + z * rdse, 4), rd_pval = signif(2 * pnorm(-abs(rd) / rdse), 3),
       baseline_risk = round(c / (c + d), 4))
})

# the statistic arguments of a route: those of the table it has formals for; a user route reads
# an odds ratio or a risk ratio typed with its interval
.mt_inputs <- function(fm) {
  s <- .mt_stats
  sc <- intersect(c("crude", "adj"), sub("^user_es_", "", fm[grepl("^user_es_(crude|adj)$", fm)]))
  if (length(sc)) {
    one <- function(type, target, est, lo, up) {
      a <- list(est, lo, up, type, target)
      names(a) <- paste0(c("user_es_", "user_ci_lo_", "user_ci_up_", "user_es_original_measure_",
                           "user_es_target_measure_"), sc[1])
      c(a, list(baseline_risk = s$baseline_risk))
    }
    return(list(or = one("or", "rr", s$or, s$or_ci_lo, s$or_ci_up),
                rr = one("rr", "or", s$rr, s$rr_ci_lo, s$rr_ci_up)))
  }
  list(stat = s[intersect(names(s), fm)])
}

# the options the margins can matter to, each run beside the default one
.mt_options <- function(fm) {
  o <- list(default = list(), exp = list(or_to_rr = "metaumbrella_exp"),
            lipsey = list(or_to_cor = "lipsey_cooper"))
  o[vapply(o, function(x) all(names(x) %in% fm), logical(1))]
}

# a size the route has no formal for is not passed (the first block names such a route), so
# the writing that needs it gives another estimate and is named too
.mt_call <- function(route, args) {
  fn <- get(route, envir = asNamespace("metaConvert"))
  args <- args[names(args) %in% names(formals(fn))]
  out <- suppressWarnings(suppressMessages(do.call(fn, args)))
  out <- as.data.frame(out)
  out[, vapply(out, is.numeric, logical(1)), drop = FALSE]
}

.mt_with <- function(base, sizes, n_sample = NA) {
  a <- c(base, as.list(.mt_margins[sizes]))
  if (!is.na(n_sample)) a$n_sample <- n_sample
  a
}

.mt_same <- function(x, y) {
  isTRUE(all.equal(x, y, tolerance = 1e-8, check.attributes = FALSE))
}

test_that("hA-04 / hF-01 sweep: every 2x2 route takes the five sizes", {
  routes <- .mt_routes()
  expect_gte(length(routes), 15L)
  for (r in routes) {
    fm <- names(formals(get(r, envir = asNamespace("metaConvert"))))
    expect_true(all(.mt_sizes %in% fm),
                info = paste0(r, " lacks ", paste(setdiff(.mt_sizes, fm), collapse = ", ")))
  }
})

test_that("hA-04 / hF-01 sweep: one table gives one estimate in every writing of its margins", {
  identified <- list(
    "two arms + n_cases" = c("n_exp", "n_nexp", "n_cases"),
    "two arms + n_controls" = c("n_exp", "n_nexp", "n_controls"),
    "four margins" = c("n_exp", "n_nexp", "n_cases", "n_controls"),
    "n_exp + two outcomes" = c("n_exp", "n_cases", "n_controls"),
    "n_nexp + two outcomes" = c("n_nexp", "n_cases", "n_controls"))
  with_total <- list(c("n_exp", "n_cases"), c("n_exp", "n_controls"),
                     c("n_nexp", "n_cases"), c("n_nexp", "n_controls"))
  n_samples <- c(NA, 200, 500, 180)   # absent, the total, a larger trial, an analysis subset
  bad <- character(0)
  n_checked <- 0L
  for (r in .mt_routes()) {
    fm <- names(formals(get(r, envir = asNamespace("metaConvert"))))
    for (fam in names(inp <- .mt_inputs(fm))) {
      for (opt in names(op <- .mt_options(fm))) {
        base <- c(inp[[fam]], op[[opt]])
        ref <- .mt_call(r, .mt_with(base, c("n_exp", "n_nexp", "n_cases", "n_controls")))
        main <- intersect(c("logor", "logrr", "g", "rd"), names(ref))
        if (!any(is.finite(unlist(ref[main])))) {
          bad <- c(bad, paste(r, fam, opt, "gives no estimate from the four margins"))
          next
        }
        tag <- function(w) paste0(r, " [", fam, ", ", opt, "] ", w)
        for (w in names(identified)) for (ns in n_samples) {
          out <- .mt_call(r, .mt_with(base, identified[[w]], ns))
          n_checked <- n_checked + 1L
          if (!.mt_same(out, ref)) bad <- c(bad, tag(paste0(w, ", n_sample ", ns)))
        }
        for (w in with_total) {
          out <- .mt_call(r, .mt_with(base, w, 200))
          n_checked <- n_checked + 1L
          if (!.mt_same(out, ref)) bad <- c(bad, tag(paste(paste(w, collapse = " + "), "+ n_sample 200")))
        }
      }
    }
  }
  expect_gt(n_checked, 500L)
  expect_equal(length(bad), 0L, info = paste(head(bad, 30), collapse = "\n"))
})

test_that("hM-01 / hF-01 sweep (K2): convert_df() passes the five sizes, one table in every writing", {
  # The same writings as above, through convert_df() + summary(): every route found by its formals
  # gives its statistics in the columns of the sheet (the arguments of a route are columns of the
  # same name), one row per writing and n_sample, all routes in one run per measure. On 59f8bb0
  # convert_df() passed no n_sample to the three RR routes (hM-01) and neither n_nexp nor
  # n_controls to phi and the chi-square (hF-01), so their rows lost the estimate the four margins
  # give, or got another one.
  writings <- list(
    "two arms + n_cases" = c("n_exp", "n_nexp", "n_cases"),
    "two arms + n_controls" = c("n_exp", "n_nexp", "n_controls"),
    "four margins" = c("n_exp", "n_nexp", "n_cases", "n_controls"),
    "n_exp + two outcomes" = c("n_exp", "n_cases", "n_controls"),
    "n_nexp + two outcomes" = c("n_nexp", "n_cases", "n_controls"))
  rows <- list()
  for (r in .mt_routes()) {
    fm <- names(formals(get(r, envir = asNamespace("metaConvert"))))
    for (fam in names(inp <- .mt_inputs(fm))) {
      base <- inp[[fam]]
      base <- base[!grepl("^user_es_target_measure_", names(base))]
      key <- paste(r, fam)
      add <- function(w, sizes, ns) {
        a <- c(base, as.list(.mt_margins[sizes]), list(n_sample = ns))
        rows[[length(rows) + 1]] <<- c(list(key = key, writing = paste(w, "| n_sample", ns)), a)
      }
      add("reference", c("n_exp", "n_nexp", "n_cases", "n_controls"), NA)
      for (w in names(writings)) for (ns in c(NA, 200, 500, 180)) add(w, writings[[w]], ns)
      for (w in list(c("n_exp", "n_cases"), c("n_exp", "n_controls"), c("n_nexp", "n_cases"),
                     c("n_nexp", "n_controls"))) add(paste(w, collapse = " + "), w, 200)
    }
  }
  nm <- unique(unlist(lapply(rows, names)))
  d <- do.call(rbind, lapply(rows, function(x) {
    x[setdiff(nm, names(x))] <- NA
    as.data.frame(x[nm], stringsAsFactors = FALSE)
  }))
  d$study_id <- sprintf("s%04d", seq_len(nrow(d)))
  sheet <- setdiff(names(d), c("key", "writing"))
  sizes <- intersect(.mt_sizes, sheet)
  bad <- character(0)
  n_ref <- 0L
  n_user_adj <- 0L
  n_cleared <- 0L
  # Under correct_inputs = TRUE the input checks may set a size of a writing to missing (an
  # n_sample that is not n_cases + n_controls, for one): such a row is read by the checks, not by
  # the margin rule, and is compared under correct_inputs = FALSE only, where every size reaches
  # the routes. Every other row is compared under both.
  for (ci in c(TRUE, FALSE)) for (m in c("or", "rr", "g")) {
    res <- suppressWarnings(suppressMessages(convert_df(d[, sheet], measure = m, verbose = FALSE,
                                                        correct_inputs = ci)))
    s <- suppressWarnings(suppressMessages(summary(res, flags = FALSE, guidance = FALSE)))
    # Each route is read in its own scope: es_from_user_adj gives its estimate in the adjusted
    # columns (gH-05 of the verification of 2026-11-17: reading es_crude alone skipped it, and a
    # mutation that passed it no n_controls left every test green)
    adj <- is.na(s$es_crude)
    v <- cbind(ifelse(adj, s$es_adjusted, s$es_crude), ifelse(adj, s$se_adjusted, s$se_crude))
    used <- ifelse(adj, s$info_used_adjusted, s$info_used_crude)
    raw <- attr(res, "raw_data")
    cleared <- rowSums(!is.na(d[, sizes]) & is.na(raw[, sizes])) > 0
    if (ci && m == "or") n_cleared <- sum(cleared)
    # convert_df() copies the record of the empty cell of the table each phi or chi-square route
    # rebuilt onto the rows of the data (I-G1 of the fourth correction round, eF-05): the full
    # table in every writing on the rows of the route, no table on the rows of the other routes.
    # The record does not depend on the measure, so it is read once per setting of correct_inputs.
    if (m == "or") {
      tec <- attr(res, "table_empty_cell")
      if (!is.data.frame(tec) || nrow(tec) != nrow(d)) {
        bad <- c(bad, sprintf("no record of the empty cell aligned on the %d rows (correct_inputs %s)",
                              nrow(d), ci))
      } else {
        for (col in c("phi", "chisq", "chisq_pval")) {
          own <- d$key == paste0("es_from_", col, " stat")
          got <- tec[[col]]
          off <- which(!(ci & cleared) & !((own & got %in% FALSE) | (!own & is.na(got))))
          if (length(off)) {
            bad <- c(bad, sprintf("record of the empty cell, column %s (correct_inputs %s): %s", col, ci,
                                  paste(head(paste0(d$key[off], ", ", d$writing[off], ": ", got[off]), 5),
                                        collapse = " | ")))
          }
        }
      }
    }
    for (k in unique(d$key)) {
      i <- which(d$key == k)
      ref <- i[d$writing[i] == "reference | n_sample NA"]
      if (!all(is.finite(v[ref, ]))) {
        # every route of a 2x2 table reaches the odds ratio and the risk ratio, so a reference
        # without an estimate is a defect there; under g the risk-ratio routes give none by design
        if (m %in% c("or", "rr")) {
          bad <- c(bad, sprintf("%s under %s (correct_inputs %s): the reference table gives no estimate",
                                k, m, ci))
        }
        next
      }
      n_ref <- n_ref + 1L
      if (grepl("^es_from_user_adj ", k)) n_user_adj <- n_user_adj + 1L
      for (j in setdiff(i, ref)) {
        if (ci && cleared[j]) next
        if (!isTRUE(all.equal(v[j, ], v[ref, ], tolerance = 1e-8)) ||
            !identical(used[j], used[ref])) {
          bad <- c(bad, sprintf("%s under %s (correct_inputs %s), %s: %s (%s) against %s (%s)", k, m, ci,
                                d$writing[j], paste(signif(v[j, ], 6), collapse = " / "),
                                used[j], paste(signif(v[ref, ], 6), collapse = " / "),
                                used[ref]))
        }
      }
    }
  }
  expect_gt(n_ref, 40L)
  # the user routes of the adjusted scope are read (two families under or and rr, both settings of
  # correct_inputs, and the odds ratio under g)
  expect_gt(n_user_adj, 7L)
  # (the rows the checks clear are a minority: most writings reach the routes as entered)
  expect_lt(n_cleared, nrow(d) / 2)
  expect_equal(length(bad), 0L, info = paste(head(bad, 30), collapse = "\n"))
})

test_that("hA-04 sweep: a complete pair is the total, whatever n_sample says", {
  partial <- list("two arms" = c("n_exp", "n_nexp"), "two outcomes" = c("n_cases", "n_controls"))
  bad <- character(0)
  for (r in .mt_routes()) {
    fm <- names(formals(get(r, envir = asNamespace("metaConvert"))))
    for (fam in names(inp <- .mt_inputs(fm))) {
      for (opt in names(op <- .mt_options(fm))) {
        base <- c(inp[[fam]], op[[opt]])
        for (w in names(partial)) {
          ref <- .mt_call(r, .mt_with(base, partial[[w]]))
          for (ns in c(200, 500, 180)) {
            out <- .mt_call(r, .mt_with(base, partial[[w]], ns))
            if (!.mt_same(out, ref)) {
              bad <- c(bad, paste0(r, " [", fam, ", ", opt, "] ", w, ", n_sample ", ns))
            }
          }
        }
      }
    }
  }
  expect_equal(length(bad), 0L, info = paste(head(bad, 30), collapse = "\n"))
})

test_that("eF-05 sweep (I-G1): one table gives one record of its empty cell in every writing of its margins", {
  # The phi and chi-square routes record whether the 2x2 table they rebuild has a cell of 0
  # (attr(, "table_empty_cell"), read by summary()'s checks in place of the cells the row does not
  # show; fourth correction round of the broad audit of 59f8bb0). The record is a property of the
  # table, so every writing of its margins that identifies it gives the same record: FALSE for the
  # table of this sweep, TRUE for 0 of 120 against 11 of 69, and NA where no table is rebuilt (a
  # pair of margins or the total missing: the phi is then read as a Pearson r). A record read on the
  # margins as entered instead of the table would differ between the writings.
  phi_stats <- function(a, b, c, d) {
    m <- matrix(c(a, b, c, d), 2, byrow = TRUE)
    x2 <- unname(suppressWarnings(stats::chisq.test(m, correct = FALSE)$statistic))
    phi <- (a * d - b * c) / sqrt((a + b) * (c + d) * (a + c) * (b + d))
    list(stats = list(phi = round(phi, 4), chisq = round(x2, 3),
                      chisq_pval = signif(stats::pchisq(x2, 1, lower.tail = FALSE), 3),
                      reverse_chisq = phi < 0, reverse_chisq_pval = phi < 0),
         margins = c(n_exp = a + b, n_nexp = c + d, n_cases = a + c, n_controls = b + d))
  }
  tables <- list(full = list(cells = unname(.mt_cells), empty = FALSE),
                 empty = list(cells = c(0, 120, 11, 69), empty = TRUE))
  identified <- list(c("n_exp", "n_nexp", "n_cases"), c("n_exp", "n_nexp", "n_controls"),
                     c("n_exp", "n_nexp", "n_cases", "n_controls"), c("n_exp", "n_cases", "n_controls"),
                     c("n_nexp", "n_cases", "n_controls"))
  with_total <- list(c("n_exp", "n_cases"), c("n_exp", "n_controls"), c("n_nexp", "n_cases"),
                     c("n_nexp", "n_controls"))
  no_table <- list(c("n_exp", "n_nexp"), c("n_cases", "n_controls"))
  rec <- function(r, args) {
    fn <- get(r, envir = asNamespace("metaConvert"))
    out <- suppressWarnings(suppressMessages(do.call(fn, args[names(args) %in% names(formals(fn))])))
    v <- attr(out, "table_empty_cell")
    if (is.null(v)) "none" else v
  }
  # the routes that carry the record, found on the table of this sweep entered by its four margins
  carriers <- Filter(function(r) {
    fm <- names(formals(get(r, envir = asNamespace("metaConvert"))))
    !identical(rec(r, c(.mt_inputs(fm)[[1]], as.list(.mt_margins))), "none")
  }, .mt_routes())
  expect_identical(sort(carriers), c("es_from_chisq", "es_from_chisq_pval", "es_from_phi"))
  bad <- character(0)
  n_checked <- 0L
  for (tn in names(tables)) {
    tb <- tables[[tn]]
    st <- phi_stats(tb$cells[1], tb$cells[2], tb$cells[3], tb$cells[4])
    for (r in carriers) {
      chk <- function(sizes, ns, want) {
        a <- c(st$stats, as.list(st$margins[sizes]))
        if (!is.na(ns)) a$n_sample <- ns
        got <- rec(r, a)
        n_checked <<- n_checked + 1L
        if (!identical(got, want)) {
          bad <<- c(bad, sprintf("%s, %s table, %s + n_sample %s: %s, not %s", r, tn,
                                 paste(sizes, collapse = " + "), ns, paste(got, collapse = " "), want))
        }
      }
      for (w in identified) for (ns in c(NA, 200, 500, 180)) chk(w, ns, tb$empty)
      for (w in with_total) chk(w, 200, tb$empty)
      for (w in no_table) chk(w, NA, NA)
      chk(character(0), 200, NA)
    }
  }
  expect_gt(n_checked, 150L)
  expect_equal(length(bad), 0L, info = paste(head(bad, 30), collapse = "\n"))
})
