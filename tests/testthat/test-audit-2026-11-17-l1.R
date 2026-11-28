# Correction L1 of the second round of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/,
# verification ids "g"): the 2x2 table behind a printed odds ratio (gA-01). Every block fails or
# errors on audit/2026-11-16-audit-large/verif/tree_work (fix2/L1/proof_pre.txt) and passes on the
# working tree. The risk ratios expected are those of the true tables; the rows of the grid were
# read without the package (fix2/L1/14_grid_bruteforce.R): every table of their margins that gives
# the printed values back has a risk ratio within 10% of the true one, or one does not.
skip_on_cran()

.l1_run <- function(expr) {
  causes <- character(0); w <- character(0)
  v <- withCallingHandlers(suppressMessages(expr), warning = function(x) {
    if (inherits(x, "mcv_row_warning") && !is.null(x$record)) causes <<- c(causes, x$record$cause)
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  list(value = v, causes = causes, warnings = w)
}
.l1_rr <- function(a, b, c, d) (a / (a + b)) / (c / (c + d))
.l1_near <- function(rr, true) is.finite(rr) & abs(log(rr / true)) < log(1.1)

test_that("gA-01: the row of the fiche keeps its risk ratio, in a direct call and through convert_df()", {
  # fisher.test() of 2105/6104 against 163/1726 prints the conditional MLE 5.046 [4.254, 6.017],
  # and the sample OR is 5.047; the true risk ratio is 3.6517
  true_rr <- .l1_rr(2105, 3999, 163, 1563)
  for (est in c(5.046, 5.047)) {
    lab <- paste("estimate", est)
    o <- .l1_run(es_from_or_ci(or = est, or_ci_lo = 4.254, or_ci_up = 6.017, n_cases = 2268,
                               n_controls = 5562))
    expect_true(.l1_near(exp(o$value$logrr), true_rr), info = lab)
    expect_false("too_large" %in% o$causes, info = lab)
    d <- data.frame(study_id = "s1", or = est, or_ci_lo = 4.254, or_ci_up = 6.017,
                    n_cases = 2268, n_controls = 5562)
    o2 <- .l1_run(summary(convert_df(d, measure = "rr", verbose = FALSE)))
    expect_true(.l1_near(o2$value$es_crude, true_rr), info = lab)
    expect_identical(o2$value$info_used_crude, "or_ci")
    expect_false(any(grepl("too large", o2$warnings, fixed = TRUE)), info = lab)
  }
})

test_that("gA-01: on a fixed grid of large tables, no risk ratio the data identify is refused and none is kept wrong", {
  # true tables of the draws of the verification (verif/scripts/A/10_too_large.R), printed with
  # the sample OR and fisher.test()'s exact interval (S), its conditional MLE (E, E4 at four
  # significant digits), the profile interval (P); arms (exp) or cases and controls (cases).
  # keep: the tables that give the values back all have a risk ratio within 10% of the true one;
  # refuse: 59f8bb0 kept a risk ratio more than 10% off; ambiguous: tables of these margins with
  # a risk ratio far from the true one give the values back by their exact interval
  g <- read.csv(text = "
what,orient,a,b,c,d,or,lo,up
keep,exp,1283,4721,71,2283,8.739,6.839,11.316
keep,exp,1330,5761,160,1988,2.868,2.413,3.428
keep,cases,1694,5927,306,3410,3.185,2.797,3.635
keep,cases,2680,1962,1972,4052,2.806,2.591,3.041
keep,cases,3469,3163,1214,2749,2.483,2.286,2.699
keep,exp,982,6639,33,2262,10.14,7.142,14.86
keep,exp,507,3315,40,3648,13.948,10.213,19.609
keep,exp,208,1944,110,4997,4.859,3.815,6.217
keep,cases,984,5505,1443,6446,0.7985,0.7299,0.8733
keep,cases,2636,5237,901,3829,2.139,1.961,2.335
refuse,exp,2761,4697,80,2154,15.827,12.593,20.131
refuse,cases,1997,4420,49,4470,41.207,30.914,56.051
refuse,cases,2896,1982,178,3019,24.782,21.062,29.281
ambiguous,exp,417,1692,180,7565,10.358,8.602,12.503
ambiguous,exp,478,2635,79,7372,16.916,13.252,21.836", stringsAsFactors = FALSE)
  g$true_rr <- .l1_rr(g$a, g$b, g$c, g$d)
  ex <- g$orient == "exp"
  g$n_exp <- ifelse(ex, g$a + g$b, NA); g$n_nexp <- ifelse(ex, g$c + g$d, NA)
  g$n_cases <- ifelse(ex, NA, g$a + g$c); g$n_controls <- ifelse(ex, NA, g$b + g$d)
  rr <- rep(NA_real_, nrow(g))
  for (o in c("exp", "cases")) {
    k <- which(g$orient == o)
    r <- .l1_run(es_from_or_ci(or = g$or[k], or_ci_lo = g$lo[k], or_ci_up = g$up[k],
                               n_exp = g$n_exp[k], n_nexp = g$n_nexp[k], n_cases = g$n_cases[k],
                               n_controls = g$n_controls[k],
                               or_to_rr = if (o == "exp") "metaumbrella_exp" else "metaumbrella_cases"))
    rr[k] <- exp(r$value$logrr)
  }
  keep <- g$what == "keep"
  expect_true(all(.l1_near(rr[keep], g$true_rr[keep])), info = paste(which(keep)[!.l1_near(rr[keep], g$true_rr[keep])], collapse = " "))
  expect_true(all(is.na(rr) | .l1_near(rr, g$true_rr)))
  # through convert_df(), each row with its method
  d <- data.frame(study_id = paste0("s", seq_len(nrow(g))), or = g$or, or_ci_lo = g$lo, or_ci_up = g$up,
                  n_exp = g$n_exp, n_nexp = g$n_nexp, n_cases = g$n_cases, n_controls = g$n_controls,
                  or_to_rr = ifelse(ex, "metaumbrella_exp", "metaumbrella_cases"), stringsAsFactors = FALSE)
  s <- .l1_run(summary(convert_df(d, measure = "rr", verbose = FALSE)))$value
  expect_true(all(.l1_near(s$es_crude[keep], g$true_rr[keep])))
  expect_true(all(is.na(s$es_crude) | .l1_near(s$es_crude, g$true_rr)))
})

test_that("gA-01: a refusal where a table read by its exact interval gives the values back says so", {
  # 417/2109 against 180/7745 (RR 8.51), printed with the sample OR and fisher.test()'s exact
  # interval, 10.358 [8.602, 12.503]. Tables of these group sizes with a risk ratio near 1.6 give
  # the values back too by their exact interval, and their first cell can take more than 2000
  # values: the row is refused, and the warning does not say that an exact interval of the row
  # could not be computed
  o <- .l1_run(es_from_or_ci(or = 10.358, or_ci_lo = 8.602, or_ci_up = 12.503, n_exp = 2109,
                             n_nexp = 7745, or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(o$value$logrr))
  expect_true("too_large" %in% o$causes)
  txt <- paste(o$warnings, collapse = " ")
  expect_match(txt, paste0("a 2x2 table with these group sizes gives back the odds ratio and its precision as ",
                           "entered, but other tables with these margins and a risk ratio more than 10% away ",
                           "cannot be ruled out"), fixed = TRUE)
  expect_false(grepl("too large to be computed", txt, fixed = TRUE))
  d <- data.frame(study_id = "s1", or = 10.358, or_ci_lo = 8.602, or_ci_up = 12.503, n_exp = 2109, n_nexp = 7745)
  o2 <- .l1_run(summary(convert_df(d, measure = "rr", or_to_rr = "metaumbrella_exp", verbose = FALSE)))
  expect_true(is.na(o2$value$es_crude))
  txt <- paste(o2$warnings, collapse = " ")
  expect_match(txt, "cannot be ruled out, because their first cell can take more than 2000 values", fixed = TRUE)
  expect_false(grepl("too large to be computed", txt, fixed = TRUE))
  # without the detail (the guidance reads the cause alone) the text lists every cause
  why <- .fit_refusal_why("or_to_rr", "metaumbrella_exp", "too_large")
  expect_match(why[["cause"]], "too large to be searched", fixed = TRUE)
})

test_that("gA-01: the cells of a table bound the width of its exact interval, so the true table is never ruled out", {
  # tables with both rows above 2000 (the ones not read exactly) and a smallest cell of 1 to
  # 600: their own exact interval, as fisher.test() prints it at four significant digits, is
  # admitted by the test of their cells; a table whose Woolf width is far from it is not
  tabs <- rbind(c(1, 2999, 1500, 2500), c(2, 3200, 4000, 900), c(5, 2995, 2500, 2600),
                c(30, 2970, 400, 2600), c(200, 2900, 2500, 3100), c(600, 2400, 1900, 2300),
                c(2105, 163, 3999, 1563))
  for (i in seq_len(nrow(tabs))) {
    t <- tabs[i, ]
    ci <- signif(stats::fisher.test(matrix(t, 2, byrow = TRUE))$conf.int, 4)
    win <- function(v) v + c(-1, 1) * 0.5 * 10^(floor(log10(v)) - 3)
    wu <- .fit_width_unread(win(ci[1]), win(ci[2]), TRUE, TRUE)
    expect_true(wu$ok(t[1], t[2], t[3], t[4]), info = paste(t, collapse = "/"))
  }
  # a table of the same margins whose Woolf width is 15% below that of the fiche's table: its
  # exact interval cannot be 4.254 to 6.017 (the old prefilter took 0.7 to 1.8 times)
  wu <- .fit_width_unread(c(4.2535, 4.2545), c(6.0165, 6.0175), TRUE, TRUE)
  s_true <- sum(1 / c(2105, 3999, 163, 1563))
  q <- sqrt(s_true) * 0.85
  # cells with that Woolf width: one small cell s and three large ones
  small <- 1 / (q^2 - 3 / 1e6)
  expect_false(wu$ok(small, 1e6, 1e6, 1e6))
  expect_true(wu$s_max < 1.2 * s_true)
})

test_that("gA-01: the page says when a table not read by its exact interval is ruled out", {
  root <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  f <- file.path(root, "R", "es_from_stand_OR.R")
  skip_if_not(length(root) == 1L && nzchar(root) && file.exists(f), "no R sources in an installed package")
  L <- readLines(f, warn = FALSE)
  txt <- gsub("[[:space:]]+", " ", paste(sub("^#' ?", "", L[grepl("^#'", L)]), collapse = " "))
  expect_match(txt, paste0("no Woolf interval gives the values back and the exact interval cannot be ",
                           "computed on tables that could give them back. Such a table counts when its ",
                           "risk ratio is more than 10% from that of a table found, or when no table is found"),
               fixed = TRUE)
  expect_match(txt, paste0("A table is then ruled out when its cells cannot give an exact interval of the ",
                           "printed width"), fixed = TRUE)
})
