# Corrections K1 of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/, ids "h"): the
# 2x2 table behind a printed ratio and the binary routes. Every block fails on
# audit/2026-11-16-audit-large/tree_59f8bb0 (fix/K1/proof_pre.txt) and passes on the working
# tree; expected values are computed by hand below, never by the routes under test.
skip_on_cran()

.k1_q <- function(e) suppressWarnings(suppressMessages(e))
.k1_warn <- function(e) {
  w <- character(0)
  v <- withCallingHandlers(suppressMessages(e), warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
  })
  list(value = v, warnings = w)
}
# Hedges' J, exact (gamma form)
.k1_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))

# The table of hA-04: exposed 30 of 120, non-exposed 11 of 80 (41 cases, 159 controls).
.k1_a <- 30; .k1_b <- 90; .k1_c <- 11; .k1_d <- 69
.k1_rr <- (30 / 120) / (11 / 80)
.k1_woolf <- sqrt(1 / 30 + 1 / 90 + 1 / 11 + 1 / 69)
.k1_katz <- sqrt(1 / 30 - 1 / 120 + 1 / 11 - 1 / 80)

test_that("hA-04: an n_sample that is not the sum of the two arms completes no margin (direct calls)", {
  # OR 2.09 [0.98, 4.47] is the Woolf printing of the table: its standard error, and the risk
  # ratio's, rescaled by the table's Katz / Woolf ratio
  rep_se <- (log(4.47) - log(0.98)) / (2 * qnorm(.975))
  for (ns in list(NULL, 200, 500, 180)) {
    lab <- paste("n_sample", if (is.null(ns)) "absent" else ns)
    a <- list(or = 2.09, or_ci_lo = 0.98, or_ci_up = 4.47, n_exp = 120, n_nexp = 80, n_controls = 159)
    if (!is.null(ns)) a$n_sample <- ns
    r <- .k1_q(do.call(es_from_or_ci, a))
    expect_equal(exp(r$logrr), .k1_rr, tolerance = 1e-8, info = lab)
    expect_equal(r$logrr_se, .k1_katz * rep_se / .k1_woolf, tolerance = 1e-8, info = lab)
    # the odds ratio alone: the Woolf standard error of the solved table
    a <- list(or = 2.09, n_exp = 120, n_nexp = 80, n_controls = 159)
    if (!is.null(ns)) a$n_sample <- ns
    expect_equal(.k1_q(do.call(es_from_or, a))$logor_se, .k1_woolf, tolerance = 1e-8, info = lab)
    # one arm and the two outcome margins
    a <- list(or = 2.09, or_ci_lo = 0.98, or_ci_up = 4.47, n_exp = 120, n_cases = 41,
              n_controls = 159)
    if (!is.null(ns)) a$n_sample <- ns
    expect_equal(exp(.k1_q(do.call(es_from_or_ci, a))$logrr), .k1_rr, tolerance = 1e-8, info = lab)
    # the risk ratio and its standard error give the odds ratio of the table, its standard
    # error rescaled by the Woolf / Katz ratio
    a <- list(rr = 1.82, logrr_se = 0.322, n_exp = 120, n_nexp = 80, n_controls = 159)
    if (!is.null(ns)) a$n_sample <- ns
    r <- .k1_q(do.call(es_from_rr_se, a))
    expect_equal(exp(r$logor), 30 * 69 / (90 * 11), tolerance = 1e-8, info = lab)
    expect_equal(r$logor_se, 0.322 * .k1_woolf / .k1_katz, tolerance = 1e-8, info = lab)
    # a Wald statistic of a log-binomial regression
    a <- list(rr = 1.82, logreg_t = 1.86, n_exp = 120, n_nexp = 80, n_controls = 159)
    if (!is.null(ns)) a$n_sample <- ns
    expect_equal(exp(.k1_q(do.call(es_from_logreg_t, a))$logor), 30 * 69 / (90 * 11),
                 tolerance = 1e-8, info = lab)
  }
  # the RR row of hM-01 in a direct call: n_sample with one margin of each pair (QJ7)
  r <- .k1_q(es_from_rr_se(rr = 2, logrr_se = 0.2828427, n_exp = 100, n_cases = 45, n_sample = 200))
  expect_equal(exp(r$logor), 30 * 85 / (70 * 15), tolerance = 1e-8)
  expect_equal(r$logor_se, sqrt(1 / 30 + 1 / 70 + 1 / 15 + 1 / 85), tolerance = 1e-6)
})

test_that("hA-04: the same rows through convert_df() and summary()", {
  rep_se <- (log(4.47) - log(0.98)) / (2 * qnorm(.975))
  for (ns in c(NA, 500, 180)) {
    lab <- paste("n_sample", ns)
    d <- data.frame(study_id = "s", or = 2.09, or_ci_lo = 0.98, or_ci_up = 4.47, n_exp = 120,
                    n_nexp = 80, n_controls = 159)
    if (!is.na(ns)) d$n_sample <- ns
    s <- .k1_q(summary(convert_df(d, measure = "rr", verbose = FALSE)))
    expect_equal(s$es_crude, .k1_rr, tolerance = 1e-8, info = lab)
    expect_equal(s$se_crude, .k1_katz * rep_se / .k1_woolf, tolerance = 1e-8, info = lab)
    d <- data.frame(study_id = "s", or = 2.09, n_exp = 120, n_nexp = 80, n_controls = 159)
    if (!is.na(ns)) d$n_sample <- ns
    s <- .k1_q(summary(convert_df(d, measure = "or", verbose = FALSE)))
    expect_equal(s$se_crude, .k1_woolf, tolerance = 1e-8, info = lab)
    # an odds ratio typed by the user, with its interval
    d <- data.frame(study_id = "s", user_es_crude = 2.09, user_ci_lo_crude = 0.98,
                    user_ci_up_crude = 4.47, user_es_original_measure_crude = "or",
                    n_exp = 120, n_nexp = 80, n_controls = 159)
    if (!is.na(ns)) d$n_sample <- ns
    s <- .k1_q(summary(convert_df(d, measure = "rr", verbose = FALSE)))
    expect_equal(s$es_crude, .k1_rr, tolerance = 1e-8, info = lab)
  }
})

# The table of hF-01: exposed 28 of 50, non-exposed 12 of 50 (40 cases, 60 controls).
.k1_f_or <- 28 * 38 / (22 * 12)
.k1_f_phi <- (28 * 38 - 22 * 12) / sqrt(50 * 50 * 40 * 60)
.k1_f_dse <- sqrt(1 / 28 + 1 / 22 + 1 / 12 + 1 / 38) * sqrt(3) / pi

test_that("hF-01: phi, chi-square and its p-value rebuild the table from whichever member of each pair is given", {
  g <- log(.k1_f_or) * sqrt(3) / pi * .k1_J(98)
  g_se <- .k1_f_dse * .k1_J(98)
  chi <- 100 * .k1_f_phi^2
  writings <- list(list(n_exp = 50, n_cases = 40, n_sample = 100),
                   list(n_nexp = 50, n_controls = 60, n_sample = 100),
                   list(n_nexp = 50, n_cases = 40, n_sample = 100),
                   list(n_exp = 50, n_controls = 60, n_sample = 100),
                   list(n_exp = 50, n_nexp = 50, n_controls = 60),
                   list(n_exp = 50, n_nexp = 50, n_controls = 60, n_sample = 500),
                   list(n_cases = 40, n_controls = 60, n_nexp = 50))
  for (k in writings) {
    lab <- paste(names(k), unlist(k), collapse = " ")
    for (r in list(.k1_q(do.call(es_from_phi, c(list(phi = .k1_f_phi), k))),
                   .k1_q(do.call(es_from_chisq, c(list(chisq = chi), k))),
                   .k1_q(do.call(es_from_chisq_pval,
                                 c(list(chisq_pval = pchisq(chi, 1, lower.tail = FALSE)), k))))) {
      expect_equal(exp(r$logor), .k1_f_or, tolerance = 1e-6, info = lab)
      expect_equal(r$g, g, tolerance = 1e-6, info = lab)
      expect_equal(r$g_se, g_se, tolerance = 1e-6, info = lab)
      expect_equal(exp(r$logrr), (28 / 50) / (12 / 50), tolerance = 1e-6, info = lab)
    }
  }
  # the tetrachoric correlation of the table, as metafor computes it
  skip_if_not_installed("mvtnorm")
  r_tet <- metafor::escalc("RTET", ai = 28, bi = 22, ci = 12, di = 38)$yi
  r <- .k1_q(es_from_phi(phi = .k1_f_phi, n_nexp = 50, n_controls = 60, n_sample = 100))
  expect_equal(r$r, as.numeric(r_tet), tolerance = 1e-4)
})

test_that("hF-01: without a margin of each pair the phi is read as a Pearson r, and the note names the margins", {
  rm(list = ls(.mcv_notices), envir = .mcv_notices)
  m <- character(0)
  r <- withCallingHandlers(es_from_phi(phi = 0.3, n_nexp = 50, n_sample = 100),
                           message = function(x) { m <<- c(m, conditionMessage(x))
                           invokeRestart("muffleMessage") })
  expect_equal(r$r, 0.3, tolerance = 1e-12)
  expect_equal(r$r_se, (1 - 0.09) / sqrt(99), tolerance = 1e-10)
  expect_true(any(grepl("one group size ('n_exp' or 'n_nexp'), one outcome margin", m, fixed = TRUE)))
  expect_false(any(grepl("n_cases / n_exp are missing", m, fixed = TRUE)))
  # the two arms alone give the total of the table, as .check_data() derives it
  r2 <- .k1_q(es_from_phi(phi = 0.3, n_exp = 60, n_nexp = 40))
  expect_equal(r2$r_se, (1 - 0.09) / sqrt(99), tolerance = 1e-10)
})

test_that("hC-08: a phi or a chi-square beside a margin of 0 rebuilds no table and says so", {
  cases <- list(list(n_exp = 60, n_cases = 0, n_sample = 100),
                list(n_exp = 60, n_controls = 0, n_sample = 100),
                list(n_exp = 60, n_nexp = 40, n_cases = 100),
                list(n_exp = 100, n_cases = 30, n_sample = 100))
  for (k in cases) {
    lab <- paste(names(k), unlist(k), collapse = " ")
    for (call in list(list(es_from_phi, list(phi = 0.3)), list(es_from_phi, list(phi = -0.3)),
                      list(es_from_chisq, list(chisq = 9)),
                      list(es_from_chisq_pval, list(chisq_pval = 0.0027)))) {
      o <- .k1_warn(do.call(call[[1]], c(call[[2]], k)))
      expect_true(all(is.na(c(o$value$logor, o$value$logrr, o$value$g, o$value$r, o$value$rd))),
                  info = lab)
      expect_true(any(grepl("a margin of the 2x2 table is 0", o$warnings, fixed = TRUE)), info = lab)
    }
  }
  # under correct_inputs = FALSE, the row keeps its values and gives no estimate
  d <- data.frame(study_id = c("a", "b"), phi = c(0.3, -0.3), n_exp = 60, n_sample = 100, n_cases = 0)
  s <- .k1_q(summary(convert_df(d, measure = "or", verbose = FALSE, correct_inputs = FALSE)))
  expect_true(all(is.na(s$es_crude)))
})

# ---- the roxygen of a route (the source tree under pkgload; skipped on an installed package) ----
.k1_block <- function(file, object) {
  root <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  skip_if(!(length(root) == 1L && nzchar(root) && file.exists(file.path(root, "R", file))),
          "no R sources in an installed package")
  L <- readLines(file.path(root, "R", file), warn = FALSE)
  rox <- grepl("^#'", L)
  r <- rle(rox); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
  for (k in which(r$values)) {
    nxt <- if (ends[k] < length(L)) L[ends[k] + 1L] else ""
    if (grepl(paste0("^", object, "[[:space:]]*<-[[:space:]]*function"), nxt)) {
      return(gsub("[[:space:]]+", " ", paste(sub("^#' ?", "", L[starts[k]:ends[k]]),
                                             collapse = " ")))
    }
  }
  stop("no roxygen block for ", object)
}
# the causes of the refusals a call records (row warnings of kind "or_rr_fit")
.k1_causes <- function(expr) {
  cs <- character(0)
  v <- withCallingHandlers(suppressMessages(expr), warning = function(w) {
    if (inherits(w, "mcv_row_warning") && !is.null(w$record)) cs <<- c(cs, w$record$cause)
    invokeRestart("muffleWarning")
  })
  list(value = v, causes = cs)
}

test_that("hA-05: an exact interval that cannot be read on a large table keeps no table that only the profile reading admits", {
  # fisher.test() of 2148/3600 against 362/2933 prints 10.506 [9.224, 11.977] (conditional
  # MLE); of 2379/3820 against 274/3979 the sample OR 22.324 [19.397, 25.725]
  cases <- list(list(or = 10.506, lo = 9.224, up = 11.977, n_cases = 2510, n_controls = 4023,
                     rr = (2148 / 3600) / (362 / 2933)),
                list(or = 22.324, lo = 19.397, up = 25.725, n_cases = 2653, n_controls = 5146,
                     rr = (2379 / 3820) / (274 / 3979)))
  for (k in cases) {
    o <- .k1_causes(es_from_or_ci(or = k$or, or_ci_lo = k$lo, or_ci_up = k$up,
                                  n_cases = k$n_cases, n_controls = k$n_controls))
    expect_true(is.na(o$value$logrr) || abs(exp(o$value$logrr) / k$rr - 1) < 0.10)
    expect_true("too_large" %in% o$causes)
    d <- data.frame(study_id = "s1", or = k$or, or_ci_lo = k$lo, or_ci_up = k$up,
                    n_cases = k$n_cases, n_controls = k$n_controls)
    w <- character(0)
    s <- withCallingHandlers(suppressMessages(summary(convert_df(d, measure = "rr", verbose = FALSE))),
                             warning = function(x) { w <<- c(w, conditionMessage(x))
                             invokeRestart("muffleWarning") })
    expect_true(is.na(s$es_crude) || abs(s$es_crude / k$rr - 1) < 0.10)
    expect_true(any(grepl("exact interval too large to be computed", w, fixed = TRUE)))
  }
  # the page says it
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the detail is left to the warning
  expect_match(.k1_block("es_from_stand_OR.R", "es_from_or_se"),
               "The risk ratio is also `NA` when the margins are too large to complete the search",
               fixed = TRUE)
})

test_that("hA-02: a row with one large and one small margin is read in bounded time, same ratio", {
  # fisher.test() of 250 000 of 10^6 against 206 of 1500, at two decimals
  ft <- fisher.test(matrix(c(250000, 206, 750000, 1294), 2))
  or <- round(unname(ft$estimate), 2); lo <- round(ft$conf.int[1], 2); up <- round(ft$conf.int[2], 2)
  true_rr <- (250000 / 1e6) / (206 / 1500)
  bound <- 60   # about 20 times the time of this tree, a sixth of 59f8bb0's (331 s)
  timed <- function(expr) {
    setTimeLimit(elapsed = bound, transient = TRUE)
    on.exit(setTimeLimit(elapsed = Inf, transient = FALSE))
    t0 <- proc.time()[["elapsed"]]
    v <- .k1_q(expr)
    list(value = v, sec = proc.time()[["elapsed"]] - t0)
  }
  o <- timed(es_from_or_ci(or = or, or_ci_lo = lo, or_ci_up = up, n_exp = 1e6, n_nexp = 1500,
                           or_to_rr = "metaumbrella_exp"))
  expect_lt(o$sec, bound)
  expect_lt(abs(exp(o$value$logrr) / true_rr - 1), 0.10)
  # the adjusted OR of the fiche is refused (no table gives it back), in bounded time too
  o <- timed(es_from_or_ci(or = 2.31, or_ci_lo = 1.52, or_ci_up = 3.51, n_exp = 1e6,
                           n_nexp = 1500, or_to_rr = "metaumbrella_exp"))
  expect_lt(o$sec, bound)
  expect_true(is.na(o$value$logrr))
})

test_that("hA-03: the pages say which table is kept when only an exact reading gives the values back", {
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style)
  expect_match(.k1_block("es_from_stand_OR.R", "es_from_or_se"),
               "(or from the first table found, when only an exact interval or Fisher's test reproduces the values)",
               fixed = TRUE)
  expect_match(.k1_block("es_from_stand_RR.R", "es_from_rr_se"),
               "(or from the first table found, when only Fisher's test reproduces the values)",
               fixed = TRUE)
})

test_that("hX-09: the or_to_cor fallback note names the rows of the data", {
  dat <- data.frame(user_es_crude = c(.5, .3, .4, 2, 1.8), user_se_crude = c(.2, .09, .2, .3, .25),
                    user_es_original_measure_crude = c("d", "r", "d", "or", "or"),
                    n_exp = c(40, NA, 30, 50, 45), n_nexp = c(60, NA, 30, 50, 45),
                    n_sample = c(100, 80, 60, 100, 90))
  m <- character(0)
  r <- withCallingHandlers(suppressWarnings(convert_df(dat, measure = "r")),
                           message = function(x) { m <<- c(m, conditionMessage(x))
                           invokeRestart("muffleMessage") })
  note <- m[grepl("or_to_cor = 'bonett'", m, fixed = TRUE)]
  expect_length(note, 1L)
  expect_match(note, "row(s) 4, 5 do not carry", fixed = TRUE)
  # the same odds ratios in the native column are named by the same rows
  dat2 <- data.frame(or = c(NA, NA, NA, 2, 1.8), logor_se = c(NA, NA, NA, .3, .25),
                     n_exp = c(40, NA, 30, 50, 45), n_nexp = c(60, NA, 30, 50, 45))
  m <- character(0)
  r <- withCallingHandlers(suppressWarnings(es_from_or_se(or = dat2$or, logor_se = dat2$logor_se,
                                                          n_exp = dat2$n_exp, n_nexp = dat2$n_nexp)),
                           message = function(x) { m <<- c(m, conditionMessage(x))
                           invokeRestart("muffleMessage") })
  expect_true(any(grepl("row(s) 4, 5 do not carry", m, fixed = TRUE)))
})

test_that("hF-08: baseline_risk is named among the inputs that solve the table under metaumbrella_exp", {
  b <- .k1_block("es_from_stand_OR.R", "es_from_or_se")
  expect_match(b, "(`n_cases`, `n_controls` or `baseline_risk` beside `n_exp` and `n_nexp`",
               fixed = TRUE)
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style)
  expect_match(b, "With `or_to_rr = \"metaumbrella_exp\"`, it gives the number of cases that solves",
               fixed = TRUE)
  # what it says: the equal arms refused without baseline_risk are solved with it
  r0 <- .k1_q(es_from_or_se(or = 2.56, logor_se = 0.47, n_exp = 50, n_nexp = 50,
                            or_to_rr = "metaumbrella_exp"))
  r1 <- .k1_q(es_from_or_se(or = 2.56, logor_se = 0.47, n_exp = 50, n_nexp = 50,
                            baseline_risk = 0.25, or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(r0$logrr))
  expect_false(is.na(r1$logrr))
})

test_that("hI-01: the OR pages no longer say that Hedges' g needs n_sample or the two group sizes", {
  for (f in c("es_from_or_se", "es_from_or_ci", "es_from_or_pval", "es_from_or", "es_from_logreg_t")) {
    b <- .k1_block("es_from_stand_OR.R", f)
    expect_false(grepl("Hedges' g needs it, or the two group sizes", b, fixed = TRUE), info = f)
    expect_match(b, "The total of the 2x2 table is the sum of the two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`",
                 fixed = TRUE, info = f)
  }
  # the routes give g on the total of n_cases and n_controls: d x J(198)
  r <- .k1_q(es_from_or_se(or = 2.43, logor_se = 0.355, n_cases = 45, n_controls = 155,
                           or_to_rr = "transpose"))
  expect_equal(r$g, log(2.43) * sqrt(3) / pi * .k1_J(198), tolerance = 1e-8)
  # the rule is said on the RR, phi and chi-square pages too
  for (fb in list(c("es_from_stand_RR.R", "es_from_rr_se"), c("es_from_stand_RR.R", "es_from_rr_ci"),
                  c("es_from_stand_RR.R", "es_from_rr_pval"), c("es_from_PHI_CHISQ.R", "es_from_phi"),
                  c("es_from_PHI_CHISQ.R", "es_from_chisq"),
                  c("es_from_PHI_CHISQ.R", "es_from_chisq_pval"))) {
    expect_match(.k1_block(fb[1], fb[2]),
                 "The total of the 2x2 table is the sum of the two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`",
                 fixed = TRUE, info = fb[2])
  }
})

test_that("hI-02: the imputed standard error is not computed above 100 million cases, and the warning says so", {
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the page no longer says it,
  # the warning of the route does (checked below)
  expect_false(grepl("Above 100 million cases this average is not computed",
                     .k1_block("es_from_stand_OR.R", "es_from_or"), fixed = TRUE))
  w <- character(0)
  r <- withCallingHandlers(es_from_or(or = 2, n_cases = 1.5e8, n_controls = 2e8,
                                      or_to_rr = "transpose"),
                           warning = function(x) { w <<- c(w, conditionMessage(x))
                           invokeRestart("muffleWarning") },
                           message = function(x) invokeRestart("muffleMessage"))
  expect_true(is.na(r$logor_se))
  expect_true(any(grepl("100 million", w, fixed = TRUE)))
})

test_that("hI-06: ?es_from_or no longer says that baseline_risk needs n_cases and n_controls", {
  b <- .k1_block("es_from_stand_OR.R", "es_from_or")
  expect_false(grepl("so `n_cases` and `n_controls` are needed beside it", b, fixed = TRUE))
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zB-41): "the last two" names
  # the risk difference and the NNT; re-pinned by the round of the audit of 2.0.3 (sF-02): all three
  expect_match(b, "and all three also need the margins that give the standard error (see Standard error)",
               fixed = TRUE)
  # what it says: n_cases with n_sample gives the standard error, the RD and the NNT
  r <- .k1_q(es_from_or(or = 2.43, baseline_risk = 0.15, or_to_rr = "grant", n_cases = 45,
                        n_sample = 200))
  expect_true(is.finite(r$logor_se) && is.finite(r$rd) && is.finite(r$nnt))
})

test_that("hX-04 (prop_to_es): the option is read under its name, folded, a factor by its label", {
  ref <- es_from_prop_single_group(prop = 0.3, n_sample = 100, prop_to_es = "logit")
  expect_equal(es_from_prop_single_group(prop = 0.3, n_sample = 100, prop_to_es = " Logit "), ref)
  expect_equal(es_from_prop_single_group(prop = 0.3, n_sample = 100,
                                         prop_to_es = factor("logit")), ref)
  expect_equal(es_from_prop_single_group_counts(n_cases = 30, n_sample = 100,
                                                prop_to_es = factor("LOGIT"))$prop, ref$prop)
  expect_error(es_from_prop_single_group(prop = 0.3, n_sample = 100,
                                         prop_to_es = c("raw", "logit")),
               "The 'prop_to_es' argument must be a single value. Possible inputs are: 'raw', 'logit', 'freeman_tukey'.",
               fixed = TRUE)
  expect_error(es_from_prop_single_group(prop = 0.3, n_sample = 100, prop_to_es = NA),
               "'NA' not in tolerated values for the 'prop_to_es' argument. Possible inputs are:",
               fixed = TRUE)
})
