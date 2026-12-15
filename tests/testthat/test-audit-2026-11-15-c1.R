# Audit of the diff 0e78fae..0222fd2 (2026-11-15), corrector C1: the 2x2 table behind a printed
# odds ratio or risk ratio (R/internal_or_rr_fit.R) and the OR / RR routes. Every block fails on
# 0222fd2 (audit/2026-11-15-diff-audit/fix/C1/proof_pre.txt). Expected values come from the true
# tables, computed here by hand.
skip_on_cran()

.c1_catch <- function(expr) {
  ws <- list()
  val <- withCallingHandlers(expr,
    warning = function(w) { ws[[length(ws) + 1L]] <<- w; invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  list(val = val, warnings = ws, text = vapply(ws, conditionMessage, character(1)))
}

# the roxygen of a file of R/, lines joined (the source tree under pkgload; an installed package
# has no R/ sources, and the block is skipped)
.c1_rox <- function(file) {
  path <- system.file("R", file, package = "metaConvert")
  skip_if(!nzchar(path), "no R sources in an installed package")
  src <- readLines(path, warn = FALSE)
  gsub("\\s+", " ", paste(sub("^#' ?", "", src[grepl("^#'", src)]), collapse = " "))
}

# the Woolf printing of a table (a and b the first row, c and d the second)
.c1_woolf <- function(a, b, c, d) {
  o <- a * d / (b * c); s <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)
  c(o, o * exp(-qnorm(.975) * s), o * exp(qnorm(.975) * s))
}
.c1_katz <- function(a, b, c, d) {
  r <- (a / (a + b)) / (c / (c + d)); s <- sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
  c(r, r * exp(-qnorm(.975) * s), r * exp(qnorm(.975) * s))
}

test_that("jI-04: a row of 5000 cases and 200 000 controls is rebuilt in a few seconds", {
  # a first call compiles the functions, so that their compilation is not timed
  invisible(suppressWarnings(suppressMessages(
    es_from_or_ci(or = 1.71, or_ci_lo = 1.2, or_ci_up = 2.4, n_cases = 150, n_controls = 450))))
  t0 <- proc.time()
  x <- suppressWarnings(suppressMessages(
    es_from_or_ci(or = 1.25, or_ci_lo = 1.17, or_ci_up = 1.33, n_cases = 5e3, n_controls = 2e5)))
  t1 <- proc.time() - t0
  # about 0.35 s of CPU here (0.06 s before the commit 0222fd2, 12 to 19 s on it); the bound is
  # ten times the time measured, for a slow machine
  expect_lt(t1[["user.self"]] + t1[["sys.self"]], 4)
  # the risk ratio of a table with 5000 cases whose odds ratio is 1.25 lies below it
  expect_true(is.finite(x$logrr) && exp(x$logrr) > 1 && exp(x$logrr) < 1.25)
})

test_that("jI-04: a table too large to rebuild does not stop convert_df(), and the other row keeps its estimate", {
  # a margin above five million: no search, a missing risk ratio and a warning that says why
  r <- .c1_catch(es_from_or_ci(or = 1.25, or_ci_lo = 1.17, or_ci_up = 1.33, n_exp = 6e6, n_nexp = 5.9e6,
                               or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(r$val$logrr))
  expect_true(is.finite(r$val$logor))
  expect_true(any(grepl("too large to be searched", r$text, fixed = TRUE)))
  rec <- do.call(rbind, lapply(r$warnings, function(w) w$record))
  expect_identical(rec$cause, "too_large")
  # beside an ordinary row (Shea 2004, 4 of 40 against 1 of 39, RR 3.9)
  dat <- data.frame(study_id = c("big", "shea"), or = c(1.25, 4.22), or_ci_lo = c(1.17, 0.45),
                    or_ci_up = c(1.33, 39.59), n_exp = c(6e6, 40), n_nexp = c(5.9e6, 39))
  out <- .c1_catch(summary(convert_df(dat, measure = "rr", or_to_rr = "metaumbrella_exp", verbose = FALSE)))
  s <- out$val
  expect_true(is.na(s$es_crude[s$study_id == "big"]))
  expect_equal(s$es_crude[s$study_id == "shea"], (4 / 40) / (1 / 39), tolerance = 1e-10)
  expect_true(any(grepl("too large to be searched", out$text, fixed = TRUE)))
})

test_that("jI-03: each printed value is read to the rounding of its own decimals", {
  # Shea 2004: 4 of 40 against 1 of 39 (5 cases, 74 controls), RR 3.9, printed the Woolf way
  p <- .c1_woolf(4, 36, 1, 38)
  rr <- (4 / 40) / (1 / 39)
  for (k in c(3, 7)) {
    q <- signif(p, k)   # 4.22 [0.450, 39.6] at three significant digits
    x <- suppressWarnings(suppressMessages(es_from_or_ci(
      or = q[1], or_ci_lo = q[2], or_ci_up = q[3], n_exp = 40, n_nexp = 39, or_to_rr = "metaumbrella_exp")))
    expect_equal(exp(x$logrr), rr, tolerance = 1e-10)
    # the default method, from the numbers of cases and controls
    y <- suppressWarnings(suppressMessages(es_from_or_ci(
      or = q[1], or_ci_lo = q[2], or_ci_up = q[3], n_cases = 5, n_controls = 74)))
    expect_equal(exp(y$logrr), rr, tolerance = 1e-10)
  }
  # RR to OR: 12 of 40 against 3 of 39 (15 cases, 64 controls), printed the Katz way at three
  # significant digits, 3.90 [1.19, 12.8]
  q <- signif(.c1_katz(12, 28, 3, 36), 3)
  z <- suppressWarnings(suppressMessages(es_from_rr_ci(
    rr = q[1], rr_ci_lo = q[2], rr_ci_up = q[3], n_cases = 15, n_controls = 64)))
  expect_equal(exp(z$logor), 12 * 36 / (28 * 3), tolerance = 1e-10)
})

test_that("jI-03: a whole number is read to its last nonzero digit, and two tables are refused", {
  # 38 of 40 against 7 of 39 prints 87 [17, 450] (upper bound 447.9), and so does 33 of 40
  # against 2 of 39 (upper bound 449.7): read as 445 to 455, 450 admits both, whose risk
  # ratios (5.29 and 16.09) are more than 10% apart
  t1 <- .c1_woolf(38, 2, 7, 32); t2 <- .c1_woolf(33, 7, 2, 37)
  expect_equal(round(t1[1:2]), c(87, 17)); expect_equal(round(t2[1:2]), c(87, 17))
  expect_true(abs(t1[3] - 450) <= 5 && abs(t1[3] - 450) > 0.5 && abs(t2[3] - 450) <= 0.5)
  r <- .c1_catch(es_from_or_ci(or = 87, or_ci_lo = 17, or_ci_up = 450, n_exp = 40, n_nexp = 39,
                               or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(r$val$logrr))
  expect_true(any(grepl("several 2x2 tables with these group sizes", r$text, fixed = TRUE)))
  # 0.0455 [0.0142, 0.146] at 40 and 39: two tables, risk ratios 0.189 and 0.236
  r <- .c1_catch(es_from_or_ci(or = 0.0455, or_ci_lo = 0.0142, or_ci_up = 0.146, n_exp = 40, n_nexp = 39,
                               or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(r$val$logrr))
  expect_true(any(grepl("several 2x2 tables with these group sizes", r$text, fixed = TRUE)))
})

test_that("jI-05, jI-06 (QJ6): the pages and the warning say what the search assumes and reads", {
  for (f in c("es_from_stand_OR.R", "es_from_stand_RR.R")) {
    rox <- .c1_rox(f)
    expect_false(grepl("No table gives back an adjusted", rox, fixed = TRUE))
    expect_true(grepl("computed from a confidence interval is not a printed value", rox, fixed = TRUE))
    expect_true(grepl("own decimals", rox, fixed = TRUE))
  }
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the same sentence, in a new order
  expect_true(grepl("An adjusted odds ratio, or one converted from another measure, is often reproduced by no table, because the search assumes a crude odds ratio",
                    .c1_rox("es_from_stand_OR.R"), fixed = TRUE))
  # Shea's standard error computed from its interval is read as printed and refused, with a
  # sentence that says to enter the interval
  r <- .c1_catch(es_from_or_se(or = 4.22, logor_se = (log(39.59) - log(0.45)) / (2 * qnorm(.975)),
                               n_exp = 40, n_nexp = 39, or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(r$val$logrr))
  expect_true(any(grepl("A standard error computed from a confidence interval is not a printed value",
                        r$text, fixed = TRUE)))
})

test_that("jI-07 (I-2): a refusal is a row warning with its record, and every row beyond ten is counted", {
  r <- .c1_catch(es_from_or_se(or = rep(2.5, 12), logor_se = 0.01, n_exp = 40, n_nexp = 39,
                               or_to_rr = "metaumbrella_exp"))
  w <- Filter(function(w) inherits(w, "mcv_row_warning"), r$warnings)
  expect_length(w, 1)
  rec <- w[[1]]$record
  expect_true(all(c("kind", "row", "route", "direction", "method", "cause") %in% names(rec)))
  expect_identical(unique(rec$kind), "or_rr_fit")
  expect_identical(rec$row, as.numeric(1:12))
  expect_identical(unique(rec$route), "es_from_or_se")
  expect_identical(unique(rec$direction), "or_to_rr")
  expect_identical(unique(rec$method), "metaumbrella_exp")
  expect_identical(unique(rec$cause), "none")
  expect_true(grepl("rows 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 and 2 other rows", w[[1]]$message, fixed = TRUE))
  # the route named is the exported function called, in both directions
  r <- .c1_catch(es_from_or_ci(or = 0.0455, or_ci_lo = 0.0142, or_ci_up = 0.146, n_exp = 40, n_nexp = 39,
                               or_to_rr = "metaumbrella_exp"))
  rec <- do.call(rbind, lapply(r$warnings, function(w) w$record))
  expect_identical(rec$route, "es_from_or_ci"); expect_identical(rec$cause, "ambiguous")
  r <- .c1_catch(es_from_rr_ci(rr = 2.6, rr_ci_lo = 2.59, rr_ci_up = 2.61, n_cases = 40, n_controls = 360))
  rec <- do.call(rbind, lapply(r$warnings, function(w) w$record))
  expect_identical(rec$route, "es_from_rr_ci"); expect_identical(rec$direction, "rr_to_or")
})

test_that("jI-07 (I-3): a measure that does not read the converted ratio skips the reconstruction", {
  need <- metaConvert:::.or_rr_fit_needed
  expect_identical(need("logrr"), c(or_to_rr = TRUE, rr_to_or = FALSE))
  expect_identical(need("rr"), c(or_to_rr = TRUE, rr_to_or = FALSE))
  expect_identical(need("logor"), c(or_to_rr = FALSE, rr_to_or = TRUE))
  expect_identical(need("d"), c(or_to_rr = FALSE, rr_to_or = FALSE))
  expect_identical(need(NA), c(or_to_rr = TRUE, rr_to_or = TRUE))
  env <- metaConvert:::.mcv_notices
  old <- mget(c("skip_or_to_rr", "skip_rr_to_or"), envir = env, ifnotfound = list(NULL, NULL))
  on.exit({
    for (nm in names(old)) {
      if (is.null(old[[nm]])) { if (exists(nm, envir = env, inherits = FALSE)) rm(list = nm, envir = env) }
      else assign(nm, old[[nm]], envir = env)
    }
  })
  assign("skip_or_to_rr", TRUE, envir = env)
  r <- .c1_catch(es_from_or_ci(or = 0.0455, or_ci_lo = 0.0142, or_ci_up = 0.146, n_exp = 40, n_nexp = 39,
                               or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(r$val$logrr)); expect_true(is.finite(r$val$logor))
  expect_false(any(grepl("2x2", r$text, fixed = TRUE)))
  assign("skip_rr_to_or", TRUE, envir = env)
  r <- .c1_catch(es_from_rr_ci(rr = 2.64, rr_ci_lo = 1.35, rr_ci_up = 5.13, n_cases = 40, n_controls = 360))
  expect_true(is.na(r$val$logor)); expect_true(is.finite(r$val$logrr))
})

test_that("jI-08: an interval entered upside down is read in order", {
  # Shea 2004: RR 3.9 with its bounds in either order
  x <- suppressWarnings(suppressMessages(es_from_or_ci(
    or = 4.22, or_ci_lo = 39.59, or_ci_up = 0.45, n_exp = 40, n_nexp = 39, or_to_rr = "metaumbrella_exp")))
  expect_equal(exp(x$logrr), (4 / 40) / (1 / 39), tolerance = 1e-10)
  # 29 of 200 against 11 of 200 (40 cases, 360 controls): RR 2.64 [1.35, 5.13], OR 2.914
  y <- suppressWarnings(suppressMessages(es_from_rr_ci(
    rr = 2.64, rr_ci_lo = 5.13, rr_ci_up = 1.35, n_cases = 40, n_controls = 360)))
  expect_equal(exp(y$logor), 29 * 189 / (171 * 11), tolerance = 1e-10)
  # the record of a user value orders the bounds too
  rec <- metaConvert:::.fit_rec_user("or", 4.22, 39.59, 0.45, NA_real_)
  expect_identical(c(rec$lo, rec$up), c(0.45, 39.59))
})

test_that("jF-07 (QJ7): n_sample completes the margins of both conversions", {
  # 47 of 120 against 13 of 44: 60 cases, 104 controls, n_sample 164; OR 1.5353, RR 1.3256
  x <- suppressWarnings(suppressMessages(es_from_or_se(
    or = 1.54, logor_se = 0.38, n_sample = 164, n_exp = 120, n_cases = 60)))
  expect_equal(exp(x$logrr), (47 / 120) / (13 / 44), tolerance = 2e-3)
  y <- suppressWarnings(suppressMessages(es_from_rr_se(
    rr = 1.3256, logrr_se = 0.25, n_sample = 164, n_exp = 120, n_cases = 60)))
  expect_equal(exp(y$logor), 47 * 31 / (73 * 13), tolerance = 2e-3)
})

test_that("jF-05 (QJ19): the examples of the OR and RR pages give the conversion they show", {
  rox_or <- .c1_rox("es_from_stand_OR.R"); rox_rr <- .c1_rox("es_from_stand_RR.R")
  expect_true(grepl("or = 2.43, or_pval = 0.012, n_cases = 45, n_controls = 155", rox_or, fixed = TRUE))
  expect_true(grepl("or = 2.43, logreg_t = 2.50, n_cases = 45, n_controls = 155", rox_or, fixed = TRUE))
  expect_true(grepl("rr = 2.64, logreg_t = 2.85, n_exp = 200, n_nexp = 200, n_cases = 40", rox_or, fixed = TRUE))
  expect_true(grepl("rr = 2.64, rr_ci_lo = 1.35, rr_ci_up = 5.13", rox_rr, fixed = TRUE))
  expect_true(grepl("rr = 2.64, rr_pval = 0.004", rox_rr, fixed = TRUE))
  # 30 of 100 against 15 of 100 (45 cases, 155 controls): OR 2.43, Wald z 2.50, Wald p 0.012
  wz <- log(30 * 85 / (70 * 15)) / sqrt(1 / 30 + 1 / 70 + 1 / 15 + 1 / 85)
  expect_equal(round(30 * 85 / (70 * 15), 2), 2.43)
  expect_equal(round(wz, 2), 2.50)
  expect_equal(signif(2 * pnorm(-abs(wz)), 2), 0.012)
  a <- suppressWarnings(suppressMessages(es_from_or_pval(or = 2.43, or_pval = 0.012, n_cases = 45, n_controls = 155)))
  b <- suppressWarnings(suppressMessages(es_from_logreg_t(or = 2.43, logreg_t = 2.50, n_cases = 45, n_controls = 155)))
  expect_equal(exp(c(a$logrr, b$logrr)), c(2, 2), tolerance = 1e-10)
  # 29 of 200 against 11 of 200 (40 cases, 360 controls): RR 2.64, OR 2.914
  or_t <- 29 * 189 / (171 * 11)
  c1 <- suppressWarnings(suppressMessages(es_from_logreg_t(rr = 2.64, logreg_t = 2.85, n_exp = 200, n_nexp = 200, n_cases = 40)))
  c2 <- suppressWarnings(suppressMessages(es_from_rr_ci(rr = 2.64, rr_ci_lo = 1.35, rr_ci_up = 5.13, n_cases = 40, n_controls = 360)))
  c3 <- suppressWarnings(suppressMessages(es_from_rr_pval(rr = 2.64, rr_pval = 0.004, n_cases = 40, n_controls = 360)))
  expect_equal(exp(c(c1$logor, c2$logor, c3$logor)), rep(or_t, 3), tolerance = 1e-10)
})

test_that("jF-01, jF-02, jF-04, jF-08, jF-11, jE-08: the help pages of the OR and RR routes", {
  rox_or <- .c1_rox("es_from_stand_OR.R"); rox_rr <- .c1_rox("es_from_stand_RR.R")
  # jF-01: no pointer to a Note section, and an example whose imputed standard error is the wider
  expect_false(grepl("see Note", rox_or, fixed = TRUE))
  expect_true(grepl("es_from_or_se(or = 0.5, logor_se = 0.2, n_cases = 210, n_controls = 220)", rox_or, fixed = TRUE))
  g <- suppressWarnings(suppressMessages(es_from_or(or = 0.5, n_cases = 210, n_controls = 220)))
  expect_gt(g$logor_se, 0.2)
  # jF-02: the reconstruction is no longer said to be metaumbrella's
  for (rox in list(rox_or, rox_rr)) {
    expect_false(grepl("as in the metaumbrella package", rox, fixed = TRUE))
    expect_false(grepl("as the metaumbrella package does", rox, fixed = TRUE))
  }
  # jF-04: the p-value formulas carry a plain-text form
  expect_true(grepl("{logor_se = abs(log(or) / qnorm(or_pval / 2, lower.tail = FALSE))}", rox_or, fixed = TRUE))
  expect_true(grepl("{logrr_se = abs(log(rr) / qnorm(rr_pval / 2, lower.tail = FALSE))}", rox_rr, fixed = TRUE))
  # jF-08: n_sample alone gives lipsey_cooper two equal groups, on the five OR pages
  # (re-pinned in the broad audit of 59f8bb0, K1: the sentence is now part of the first one of the
  # shared text of the margin rule, I-1, "Total number of participants, read alone as ...";
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the last sentence of that text)
  expect_gte(lengths(regmatches(rox_or, gregexpr("`n_sample` alone is taken as two groups of equal size", rox_or,
                                                  fixed = TRUE))), 5)
  expect_gte(lengths(regmatches(rox_or, gregexpr("or_to_cor = \"lipsey_cooper\"", rox_or, fixed = TRUE))), 5)
  expect_true(grepl("or `n_sample` alone for two equal groups", rox_or, fixed = TRUE))
  # jF-11: baseline_risk does not replace the margins on es_from_or() (re-pinned in the broad audit of
  # 59f8bb0, hI-06: the margins that give the standard error are not only n_cases and n_controls)
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zB-41): "the last two" names
  # the risk difference and the NNT; re-pinned by the round of the audit of 2.0.3 (sF-02): without the
  # margins the risk ratio of "grant" has no standard error either, so the sentence names all three
  expect_false(grepl("the last two also need the margins", rox_or, fixed = TRUE))
  expect_true(grepl("and all three also need the margins that give the standard error (see Standard error)",
                    rox_or, fixed = TRUE))
  # jE-08: no reference the page does not cite
  expect_false(grepl("Statistical inference for generalized Yule coefficients", rox_or, fixed = TRUE))
  expect_true(grepl("discussed by Veroniki et al. (2013)", rox_or, fixed = TRUE))
})

test_that("H-C4-2: the warning and the guidance of a refused table give one cause and one remedy", {
  why_of <- metaConvert:::.fit_refusal_why
  for (dir in c("or_to_rr", "rr_to_or")) for (cause in c("none", "ambiguous", "too_large", "rotation")) {
    method <- if (dir == "or_to_rr") "metaumbrella_exp" else "metaumbrella"
    other <- if (dir == "or_to_rr") "risk ratio" else "odds ratio"
    why <- why_of(dir, method, cause)
    expect_identical(names(why), c("cause", "remedy"))
    # the warning: the option and the rows, the cause, the missing ratio, the remedy
    expect_identical(metaConvert:::.fit_refusal_msg(c(2, 5), dir, method, cause),
                     paste0(dir, " = '", method, "': for rows 2, 5, ", why[["cause"]], " The ", other,
                            " is returned as NA. ", why[["remedy"]]))
    # the guidance of summary() says the same two sentences
    g <- metaConvert:::.guidance_fit_refusal(cause, dir, method, "The ratio entered")
    expect_true(grepl(why[["cause"]], g, fixed = TRUE))
    expect_true(grepl(sub("\\.$", "", why[["remedy"]]), g, fixed = TRUE))
  }
})

test_that("H-C6-3: es_from_or() imputes a standard error only where its table is not solved, and names the rows it leaves without one", {
  calls <- 0L
  real <- metaConvert:::.se_from_or
  # the size above which no standard error is imputed, lowered to 1000 cases for the test
  local_mocked_bindings(.se_from_or = function(x) { calls <<- calls + 1L; real(x) },
                        .se_from_or_max_cases = 1000, .package = "metaConvert")
  r <- .c1_catch(es_from_or(or = c(1.5, 1.5, 1.5), n_cases = c(2000, 2000, 300), n_controls = c(6000, 6000, 900),
                            n_exp = c(4000, NA, NA), n_nexp = c(4000, NA, NA)))
  # row 1: the four margins solve the table (in whole counts), whose Woolf SE is the standard error,
  # with no enumeration
  a <- round(uniroot(function(a) a * (2000 + a) / ((4000 - a) * (2000 - a)) - 1.5, c(1, 1999), tol = 1e-12)$root)
  expect_equal(r$val$logor_se[1], sqrt(1 / a + 1 / (4000 - a) + 1 / (2000 - a) + 1 / (2000 + a)), tolerance = 1e-8)
  expect_identical(calls, 2L)
  # row 2: above the size, no standard error, and a warning that names the row
  expect_true(is.na(r$val$logor_se[2]))
  w <- Filter(function(w) grepl("entered without its interval", conditionMessage(w), fixed = TRUE), r$warnings)
  expect_length(w, 1)
  expect_s3_class(w[[1]], "mcv_row_warning")
  expect_identical(as.numeric(w[[1]]$rows), 2)
  expect_true(grepl("^For row 2: ", conditionMessage(w[[1]])))
  # row 3: the mean of Var(logOR) over the tables of every split of the 300 cases
  cx <- 1:299
  ctl <- round(900 / (1 + (300 - cx) * 1.5 / cx))
  ctl[ctl < 1 | ctl > 899] <- NA
  expect_equal(r$val$logor_se[3], sqrt(mean(1 / cx + 1 / (300 - cx) + 1 / ctl + 1 / (900 - ctl), na.rm = TRUE)),
               tolerance = 1e-12)
})

test_that("jC-03 (sisters on the OR / RR routes, H-C7-1): a statistic that gives no standard error leaves no NNT", {
  q <- function(e) suppressWarnings(suppressMessages(e))
  nnt_cols <- c("nnt", "nnt_se", "nnt_ci_lo", "nnt_ci_up")
  # what a missing bound or statistic gives: no NNT
  same_as_na <- function(x, y) {
    expect_true(all(is.na(unlist(x[nnt_cols]))))
    expect_identical(x[nnt_cols], y[nnt_cols])
  }
  same_as_na(q(es_from_or_ci(or = 2.5, or_ci_lo = Inf, or_ci_up = 4, baseline_risk = 0.2)),
             q(es_from_or_ci(or = 2.5, or_ci_lo = NA, or_ci_up = 4, baseline_risk = 0.2)))
  same_as_na(q(es_from_or_ci(logor = log(2.43), logor_ci_lo = -Inf, logor_ci_up = log(4.84), baseline_risk = 0.15)),
             q(es_from_or_ci(logor = log(2.43), logor_ci_lo = NA, logor_ci_up = log(4.84), baseline_risk = 0.15)))
  same_as_na(q(es_from_rr_ci(rr = 0.8, rr_ci_lo = Inf, rr_ci_up = 0.95, baseline_risk = 0.2)),
             q(es_from_rr_ci(rr = 0.8, rr_ci_lo = NA, rr_ci_up = 0.95, baseline_risk = 0.2)))
  same_as_na(q(es_from_logreg_t(or = 2.5, logreg_t = Inf, baseline_risk = 0.2)),
             q(es_from_logreg_t(or = 2.5, logreg_t = NA, baseline_risk = 0.2)))
  same_as_na(q(es_from_logreg_t(rr = 2, logreg_t = -Inf, baseline_risk = 0.15)),
             q(es_from_logreg_t(rr = 2, logreg_t = NA, baseline_risk = 0.15)))
  # two equal bounds, or a statistic of 0 beside a ratio other than 1, give no standard error either
  expect_true(is.na(q(es_from_or_ci(or = 2.43, or_ci_lo = 2.43, or_ci_up = 2.43, baseline_risk = 0.15))$nnt))
  expect_true(is.na(q(es_from_rr_ci(rr = 2, rr_ci_lo = 2, rr_ci_up = 2, baseline_risk = 0.15))$nnt))
  expect_true(is.na(q(es_from_logreg_t(or = 2.5, logreg_t = 0, baseline_risk = 0.2))$nnt))
  # a finite statistic keeps its NNT and its standard error: br 0.2, risk of the exposed 0.5 / 1.3
  x <- q(es_from_logreg_t(or = 2.5, logreg_t = 2, baseline_risk = 0.2))
  expect_equal(x$nnt, 1 / (0.2 - 0.5 / 1.3), tolerance = 1e-10)
  expect_true(is.finite(x$nnt_se) && x$nnt_se > 0)
})
