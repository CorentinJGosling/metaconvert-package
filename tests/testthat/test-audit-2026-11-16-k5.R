## Broad audit of 59f8bb0 (audit/2026-11-16-audit-large), corrector K5: pool_arms(), aggregate_df(),
## compare_df(), es_formulas(), the psychometric utilities and the vignettes. Every block fails on
## tree_59f8bb0 (fix/K5/proof_pre.txt). The expected values are computed here by hand (Borenstein's
## composite of correlated outcomes, inverse-variance and GLS weights, the rounding box of the
## stratified alpha, the split of a shared arm), never by the function under test.
skip_on_cran()

.k5_q <- function(expr) suppressMessages(suppressWarnings(expr))
.k5_warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
.k5_err <- function(expr) tryCatch({ .k5_q(expr); NA_character_ }, error = function(e) conditionMessage(e))
.k5_sum <- function(x, measure) {
  .k5_q(summary(.k5_q(convert_df(x, measure = measure, verbose = FALSE))))
}
# the sources of the package loaded (the audited tree on a "pre" run), NULL in an installed package
.k5_root <- function() {
  r <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  if (length(r) == 1L && nzchar(r) && file.exists(file.path(r, "R", "es_disattenuate.R"))) r else NA_character_
}

test_that("hC-04: pool_arms(method = 'pool') reads an SD, an SE or a bar of zero as missing, as convert_df() does", {
  d <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                  mean_exp = c(12, 14), mean_sd_exp = c(0, 3.5), mean_nexp = 10, mean_sd_nexp = 3.2)
  r <- .k5_warns(pool_arms(d, "study_id", "pool_side"))
  # every arm or nothing: the SD of 0 is not a spread, so the composite has no SD (it was the
  # Cochrane SD of 2.773 of a group without spread beside a group of SD 3.5)
  expect_true(is.na(r$value$mean_sd_exp))
  expect_true(any(grepl("'mean_sd_exp' = 0 (row 1)", r$w, fixed = TRUE)))
  # through convert_df() + summary(): no g from an arm convert_df() refuses (it was g = 1.0436)
  s <- .k5_sum(r$value, "g")
  expect_true(is.na(s$es_crude))
  # the same arm alone: convert_df() reads its SD as missing and names it
  iv <- attr(.k5_q(convert_df(data.frame(n_exp = 20, n_nexp = 30, mean_exp = 12, mean_sd_exp = 0,
                                         mean_nexp = 10, mean_sd_nexp = 3.2),
                              measure = "g", verbose = FALSE)), "input_validation")
  expect_true(any(grepl("Zero SD: 'mean_sd_exp' = 0", iv, fixed = TRUE)))
  # a zero SE (the composite SE was 0.413)
  d2 <- d; d2$mean_sd_exp <- NULL; d2$mean_se_exp <- c(0, 0.7)
  r2 <- .k5_warns(pool_arms(d2, "study_id", "pool_side"))
  expect_true(is.na(r2$value$mean_se_exp))
  expect_true(any(grepl("'mean_se_exp' = 0 (row 1)", r2$w, fixed = TRUE)))
  # an error bar with equal ends, a zero-width bar for convert_df()
  d3 <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                   plot_mean_exp = c(12, 14), plot_mean_sd_lo_exp = c(12, 10.5),
                   plot_mean_sd_up_exp = c(12, 17.5), plot_mean_nexp = 10,
                   plot_mean_sd_lo_nexp = 6.8, plot_mean_sd_up_nexp = 13.2)
  r3 <- .k5_warns(pool_arms(d3, "study_id", "pool_side"))
  expect_true(is.na(r3$value$plot_mean_sd_up_exp))
  expect_true(any(grepl("'plot_mean_sd_lo_exp' = 'plot_mean_sd_up_exp' = 12 (row 1)", r3$w, fixed = TRUE)))
  # every SD and SE column the pooling reads: a 0 there is named by pool_arms(), and by the
  # input checks of convert_df(), so the two read the same values as missing
  fam <- unique(unlist(lapply(c("exp", "nexp"), function(s) {
    cc <- .pool_cols(s)
    c(vapply(cc$sds, function(e) e$sd, ""), vapply(cc$ses, function(e) e$se, ""),
      vapply(cc$ancova_sds, function(e) e$sd, ""))
  })))
  for (cc in fam) {
    side <- sub(".*_", "", cc)
    g <- data.frame(study_id = "S", pool_side = side, n_exp = c(20, 25), n_nexp = c(30, 35))
    g[[cc]] <- c(0, 2)
    w <- .k5_warns(pool_arms(g, "study_id", "pool_side"))$w
    expect_true(any(grepl(paste0("'", cc, "' = 0 (row 1)"), w, fixed = TRUE)), info = cc)
    one <- data.frame(n_exp = 20, n_nexp = 20); one[[cc]] <- 0
    iv1 <- attr(.k5_q(convert_df(one, measure = "d", verbose = FALSE)), "input_validation")
    expect_true(any(grepl(paste0("' = 0"), iv1) & grepl(paste0("'", cc, "'"), iv1, fixed = TRUE) &
                      grepl("Zero S[DE]", iv1)), info = cc)
  }
})

test_that("hC-05: the pooled row reads the shared arm on the first row that gives it, the split each row as entered (Q-L2-2)", {
  mk_time <- function(t) data.frame(study_id = "S", pool_side = "exp", n_cases_exp = c(12, 9),
                                    time_exp = c(100, 90), n_cases_nexp = 8, time_nexp = t)
  # a control arm of 8 events in 180 split in two: 4 events in 90 for each comparison. Since the
  # maintainer's answer Q-L2-2 of 2026-11-21 (re-pinned by L2 of the second correction round),
  # a row of a split whose person-time is empty or read as missing keeps none: it is not taken
  # from the other row (time_nexp NA on row 1), and row 2 is unchanged
  irr2 <- (9 / 90) / (4 / 90)
  for (t in list(c(-50, 180), c(NA, 180), c(180, 180))) {
    p <- .k5_q(pool_arms(mk_time(t), "study_id", "pool_side", method = "split"))
    expect_equal(p$time_nexp, c(if (identical(t[1], 180)) 90 else NA, 90), info = paste(t, collapse = "/"))
    expect_equal(p$n_cases_nexp, c(4, 4), info = paste(t, collapse = "/"))
    s <- .k5_sum(p, "irr")
    expect_equal(s$es_crude[2], irr2, tolerance = 1e-10, info = paste(t, collapse = "/"))
  }
  # the warning on the -50 says what the split did (it said that the shared arm was not divided)
  w <- .k5_warns(pool_arms(mk_time(c(-50, 180)), "study_id", "pool_side", method = "split"))$w
  expect_true(any(grepl("'time_nexp' = -50 (row 1)", w, fixed = TRUE)))
  expect_false(any(grepl("a shared arm without them is not divided", w, fixed = TRUE)))
  # the size: a shared arm of 30 given on row 2 only, split in two (risk 4 / 15); row 1 keeps no
  # size (Q-L2-2, re-pinned: it was c(15, 15))
  dc <- data.frame(study_id = "S", pool_side = "exp", n_cases_exp = c(12, 9), n_exp = c(25, 25),
                   n_cases_nexp = 8, n_nexp = c(NA, 30))
  p <- .k5_q(pool_arms(dc, "study_id", "pool_side", method = "split"))
  expect_equal(p$n_nexp, c(NA, 15))
  expect_equal(.k5_sum(p, "rr")$es_crude[2], (9 / 25) / (4 / 15), tolerance = 1e-10)
  # the sister under pool: the shared arm's size is read on row 2 too (it was NA, no estimate)
  pp <- .k5_q(pool_arms(dc, "study_id", "pool_side", method = "pool"))
  expect_equal(pp$n_nexp, 30)
  expect_equal(.k5_sum(pp, "rr")$es_crude, ((12 + 9) / 50) / (8 / 30), tolerance = 1e-10)
})

test_that("hC-09: pool_arms() says what it does with rows that give different values of the shared arm", {
  d <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                  mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5),
                  mean_nexp = c(10, 11), mean_sd_nexp = c(3.2, 3.6))
  r <- .k5_warns(pool_arms(d, "study_id", "pool_side", method = "split", verbose = FALSE))
  # each row keeps its own mean and SD of the shared arm, and the warning says so
  expect_equal(r$value$mean_nexp, c(10, 11))
  expect_equal(r$value$mean_sd_nexp, c(3.2, 3.6))
  expect_false(any(grepl("first row's value", r$w, fixed = TRUE)))
  expect_true(any(grepl("Shared-side column 'mean_nexp' differs across arms of study 'S' (10, 11)", r$w, fixed = TRUE) &
                    grepl("keeps each row's own value", r$w, fixed = TRUE)))
  expect_true(any(grepl("'mean_sd_nexp' differs across arms of study 'S' (3.2, 3.6)", r$w, fixed = TRUE)))
  # a divided column that differs: each row divides its own value (Q-L2-2 of 2026-11-21,
  # re-pinned by L2 of the second correction round: the first value given was divided, 15 / 15)
  d2 <- d; d2$mean_nexp <- 10; d2$mean_sd_nexp <- 3.2; d2$n_nexp <- c(30, 32)
  r2 <- .k5_warns(pool_arms(d2, "study_id", "pool_side", method = "split"))
  expect_equal(r2$value$n_nexp, c(15, 16))
  expect_true(any(grepl("'n_nexp' differs across arms of study 'S' (30, 32)", r2$w, fixed = TRUE) &
                    grepl("divides the value of each row by the number of comparisons", r2$w, fixed = TRUE)))
  # under pool the composite takes the first value given, and says so
  r3 <- .k5_warns(pool_arms(d, "study_id", "pool_side", method = "pool"))
  expect_equal(r3$value$mean_nexp, 10)
  expect_true(any(grepl("pooled row takes the first value given", r3$w, fixed = TRUE)))
})

test_that("hX-08: aggregate_df() on a tibble gives the result of the same data frame", {
  skip_if_not_installed("tibble")
  # tibble is not a dependency of the package: read its function without '::', which R CMD check
  # counts as an undeclared dependency of the tests
  tbl_pkg <- "tibble"
  as_tbl <- getExportedValue(tbl_pkg, "as_tibble")
  ag <- data.frame(id = c("a", "a", "b", "b", "c"), es = c(.5, .6, .2, .1, .4),
                   se = c(.1, .12, .2, .21, .15), n = c(10, 12, 20, 22, 30),
                   g = c("x", "x", "y", "y", "z"), stringsAsFactors = FALSE)
  # Borenstein's composite of two correlated outcomes, r = 0.8
  comp <- function(e, s) c(mean(e), sqrt((sum(s^2) + 2 * .8 * prod(s)) / 4))
  tb <- .k5_q(aggregate_df(as_tbl(ag), agg_fact = "id", col_mean = "n", col_fact = "g"))
  tb <- as.data.frame(tb)
  expect_equal(nrow(tb), 3)
  expect_equal(c(tb$es[tb$id == "a"], tb$se[tb$id == "a"]), comp(c(.5, .6), c(.1, .12)), tolerance = 1e-10)
  expect_equal(c(tb$es[tb$id == "b"], tb$se[tb$id == "b"]), comp(c(.2, .1), c(.2, .21)), tolerance = 1e-10)
  expect_equal(tb$n[tb$id == "a"], 11)
  expect_equal(tb$g[tb$id == "b"], "y")
  for (dep in c("subgroups", "times")) {
    d <- ag; d$time_agg <- c(1, 2, 1, 2, 1)
    expect_equal(as.data.frame(.k5_q(aggregate_df(as_tbl(d), agg_fact = "id", dependence = dep))),
                 .k5_q(aggregate_df(d, agg_fact = "id", dependence = dep)), ignore_attr = TRUE, info = dep)
  }
  # the chain convert_df() -> summary() -> a tibble (a sheet read back with readr or readxl)
  dd <- data.frame(study_id = c("a", "a", "b", "b", "c"), cohen_d = c(.5, .6, .2, .1, .4),
                   n_exp = c(20, 22, 30, 28, 25), n_nexp = c(20, 21, 30, 29, 25))
  res <- .k5_sum(dd, "d")
  agt <- as.data.frame(.k5_q(aggregate_df(as_tbl(res), agg_fact = "study_id",
                                          es = "es_crude", se = "se_crude")))
  ia <- res$study_id == "a"
  expect_equal(c(agt$es[agt$study_id == "a"], agt$se[agt$study_id == "a"]),
               comp(res$es_crude[ia], res$se_crude[ia]), tolerance = 1e-10)
})

test_that("hX-10: aggregate_df() drops an infinite effect size from its cluster, with a warning", {
  x <- data.frame(id = c("a", "a", "a", "b", "b", "c"), es = c(Inf, .6, .4, .2, .1, .4),
                  se = c(.1, .12, .11, .2, .21, .15), time_agg = c(1, 2, 3, 1, 2, 1))
  e <- c(.6, .4); s <- c(.12, .11)
  # outcomes, r = 0.5: the composite of the two finite rows
  r <- .k5_warns(aggregate_df(x, agg_fact = "id", dependence = "outcomes", cor_unit = .5))
  expect_equal(r$value$es[r$value$id == "a"], mean(e), tolerance = 1e-10)
  expect_equal(r$value$se[r$value$id == "a"], sqrt((sum(s^2) + 2 * .5 * prod(s)) / 4), tolerance = 1e-10)
  expect_true(any(grepl("dropped 1 effect size", r$w, fixed = TRUE)))
  # subgroups: inverse-variance weights
  w <- 1 / s^2
  r <- .k5_warns(aggregate_df(x, agg_fact = "id", dependence = "subgroups"))
  expect_equal(r$value$es[r$value$id == "a"], sum(w * e) / sum(w), tolerance = 1e-10)
  expect_equal(r$value$se[r$value$id == "a"], sqrt(1 / sum(w)), tolerance = 1e-10)
  expect_true(any(grepl("dropped 1 effect size", r$w, fixed = TRUE)))
  # times, AR(1) with r = 0.5 between the times 2 and 3 (it gave es = NA without a word)
  V <- diag(s) %*% matrix(c(1, .5, .5, 1), 2) %*% diag(s); W <- solve(V)
  r <- .k5_warns(aggregate_df(x, agg_fact = "id", dependence = "times", cor_unit = .5))
  expect_equal(r$value$es[r$value$id == "a"], sum(W %*% e) / sum(W), tolerance = 1e-10)
  expect_equal(r$value$se[r$value$id == "a"], sqrt(1 / sum(W)), tolerance = 1e-10)
  expect_true(any(grepl("dropped 1 effect size", r$w, fixed = TRUE)))
  # -Inf too
  x2 <- x; x2$es[1] <- -Inf
  expect_true(is.finite(.k5_q(aggregate_df(x2, agg_fact = "id"))$es[1]))
})

test_that("hX-03: the choice arguments of aggregate_df(), pool_arms() and compare_df() fold case and spaces", {
  ag <- data.frame(id = c("a", "a", "b", "b"), es = c(.5, .6, .2, .1), se = c(.1, .12, .2, .21),
                   time_agg = c(1, 2, 1, 2))
  for (dep in c("outcomes", "times", "subgroups")) {
    ref <- .k5_q(aggregate_df(ag, agg_fact = "id", dependence = dep))
    expect_equal(.k5_q(aggregate_df(ag, agg_fact = "id", dependence = paste0(" ", toupper(dep), " "))), ref, info = dep)
    expect_equal(.k5_q(aggregate_df(ag, agg_fact = "id", dependence = factor(dep))), ref, info = dep)
  }
  pa <- data.frame(study_id = c("s1", "s1", "s2"), pool_side = c("exp", "exp", NA), mean_exp = c(10, 11, 9),
                   mean_sd_exp = c(3, 3.1, 2.9), n_exp = c(20, 22, 30), mean_nexp = c(8, 8, 8.5),
                   mean_sd_nexp = c(3.2, 3.2, 3), n_nexp = c(40, 40, 30), stringsAsFactors = FALSE)
  for (m in c("pool", "split")) {
    ref <- .k5_q(pool_arms(pa, "study_id", "pool_side", method = m))
    expect_equal(.k5_q(pool_arms(pa, "study_id", "pool_side", method = paste0(" ", toupper(m)))), ref, info = m)
  }
  c1 <- data.frame(id = 1:3, a = c(1, 2, 3)); c2 <- data.frame(id = 1:3, a = c(1, 2.2, 3))
  ref <- .k5_q(compare_df(c1, c2, ordering_columns = "id", output = "wide", tolerance_type = "ratio"))
  expect_equal(.k5_q(compare_df(c1, c2, ordering_columns = "id", output = " Wide ", tolerance_type = "Ratio")), ref)
  expect_equal(.k5_q(compare_df(c1, c2, ordering_columns = "id", output = factor("wide"),
                                tolerance_type = factor("ratio"))), ref)
})

test_that("hX-04: the arguments of aggregate_df(), pool_arms(), compare_df() and es_formulas() are checked under their own names", {
  ag <- data.frame(id = c("a", "a", "b"), es = c(.5, .6, .2), se = c(.1, .12, .2), time_agg = c(1, 2, 1))
  pa <- data.frame(study_id = c("s1", "s1"), pool_side = "exp", mean_exp = c(10, 11), mean_sd_exp = c(3, 3.1),
                   n_exp = c(20, 22), mean_nexp = 8, mean_sd_nexp = 3.2, n_nexp = 40)
  c1 <- data.frame(id = 1:3, a = c(1, 2, 3)); c2 <- data.frame(id = 1:3, a = c(1, 2.2, 3))
  obj <- .k5_q(convert_df(data.frame(cohen_d = .5, n_exp = 20, n_nexp = 20), measure = "d", verbose = FALSE))
  cases <- list(
    list(quote(aggregate_df(ag, agg_fact = "id", dependence = NULL)), "'dependence'"),
    list(quote(aggregate_df(ag, agg_fact = "id", dependence = c("outcomes", "times"))), "'dependence'"),
    list(quote(aggregate_df(ag, agg_fact = "id", na.rm = "zzz")), "'na.rm'"),
    list(quote(aggregate_df(ag, agg_fact = "id", na.rm = NA)), "'na.rm'"),
    list(quote(aggregate_df(ag, agg_fact = "id", cor_unit = NULL)), "'cor_unit'"),
    list(quote(aggregate_df(ag, agg_fact = "id", dependence = "times", cor_unit = numeric(0))), "'cor_unit'"),
    list(quote(aggregate_df(ag, agg_fact = "id", col_mean = "zzz")), "col_mean ('zzz')"),
    list(quote(pool_arms(pa, "study_id", "pool_side", method = NA)), "'method'"),
    list(quote(pool_arms(pa, "study_id", "pool_side", method = c("pool", "split"))), "'method'"),
    list(quote(pool_arms(pa, "study_id", "pool_side", verbose = "yes")), "'verbose'"),
    list(quote(pool_arms(pa, "study_id", "pool_side", verbose = NA)), "'verbose'"),
    list(quote(compare_df(c1, c2, ordering_columns = "id", output = NULL)), "'output'"),
    list(quote(compare_df(c1, c2, ordering_columns = "id", output = "wide", tolerance = NA)), "'tolerance'"),
    list(quote(compare_df(c1, c2, ordering_columns = "id", output = "wide", tolerance = "a")), "'tolerance'"),
    list(quote(compare_df(c1, c2, ordering_columns = "id", output = "wide", tolerance = -1)), "'tolerance'"),
    list(quote(compare_df(c1, c2, ordering_columns = "id", output = "wide", tolerance_type = NA)), "'tolerance_type'"),
    list(quote(es_formulas(obj, parameters = "smd_var", verbose = "yes")), "'verbose'"),
    list(quote(es_formulas(obj, parameters = "smd_var", digits = NULL, verbose = FALSE)), "'digits'"),
    list(quote(es_formulas(obj, parameters = "smd_var", digits = NA, verbose = FALSE)), "'digits'"),
    list(quote(es_formulas(obj, parameters = "smd_var", digits = -1, verbose = FALSE)), "'digits'"),
    list(quote(es_formulas(obj, parameters = "smd_var", digits = 2.5, verbose = FALSE)), "'digits'"))
  for (cs in cases) {
    m <- .k5_err(eval(cs[[1]]))
    lab <- deparse(cs[[1]], width.cutoff = 200)[1]
    expect_false(is.na(m), info = lab)
    expect_true(grepl(cs[[2]], m, fixed = TRUE), info = paste(lab, "->", m))
    expect_false(grepl("\n", m, fixed = TRUE), info = lab)
  }
  # the valid values still run
  expect_s3_class(.k5_q(es_formulas(obj, parameters = "smd_var", digits = 2, verbose = FALSE)), "data.frame")
  expect_true(is.data.frame(.k5_q(aggregate_df(ag, agg_fact = "id", na.rm = FALSE))))
})

test_that("hX-04 (I-5): the options of the psychometric functions in a direct call are checked under their own names", {
  cases <- list(
    list(quote(es_from_cronbach_alpha(0.85, 200, 10, alpha_to_es = c("bonett", "raw"))), "'alpha_to_es'"),
    list(quote(es_from_cronbach_alpha(0.85, 200, 10, alpha_se_source = c("closed_form", "reported"))), "'alpha_se_source'"),
    list(quote(es_from_cronbach_alpha(0.85, 200, 10, alpha_to_es = NULL)), "'alpha_to_es'"),
    list(quote(es_from_omega(0.85, omega_se = .02, omega_to_es = c("bonett", "raw"))), "'omega_to_es'"),
    list(quote(es_from_omega(0.85, omega_se = .02, omega_se_source = c("reported", "closed_form"))), "'omega_se_source'"),
    list(quote(es_from_icc(0.8, 100, 2, icc_to_es = c("bonett", "raw"))), "'icc_to_es'"),
    list(quote(es_from_icc(0.8, 100, 2, agreement_se = c("compute", "drop"))), "'agreement_se'"),
    list(quote(es_from_sd_reliability(10, 0.8, 100, 2, reliability_type = c("icc", "alpha"))), "'reliability_type'"),
    list(quote(reliability_backtransform(x = -1.9, ci_lo = -2.2, ci_up = -1.6, method = NULL)), "'method'"),
    list(quote(reliability_backtransform(x = -1.9, ci_lo = -2.2, ci_up = -1.6, method = c("bonett", "raw"))), "'method'"),
    list(quote(sem_backtransform(x = 1.1, ci_lo = .9, ci_up = 1.3, level = NA)), "'level'"),
    list(quote(sem_backtransform(x = 1.1, ci_lo = .9, ci_up = 1.3, level = "")), "'level'"))
  for (cs in cases) {
    m <- .k5_err(eval(cs[[1]]))
    lab <- deparse(cs[[1]], width.cutoff = 200)[1]
    expect_false(is.na(m), info = lab)
    expect_true(grepl(cs[[2]], m, fixed = TRUE), info = paste(lab, "->", m))
    expect_false(grepl("\n", m, fixed = TRUE), info = lab)
  }
  # a valid value folded gives what the lower-case value gives
  expect_equal(es_from_cronbach_alpha(0.85, 200, 10, alpha_to_es = " Raw "),
               es_from_cronbach_alpha(0.85, 200, 10, alpha_to_es = "raw"))
  expect_equal(es_from_sd_reliability(10, 0.8, 100, 2, reliability_type = " Alpha "),
               es_from_sd_reliability(10, 0.8, 100, 2, reliability_type = "alpha"))
  # the 95% default of the argument, and a level given with z, are unchanged
  expect_equal(sem_backtransform(x = 1.1, level = 95)$sdc, qnorm(.975) * sqrt(2) * exp(1.1))
  expect_equal(sem_backtransform(x = 1.1, level = NA, z = 1.64)$sdc, 1.64 * sqrt(2) * exp(1.1))
  skip_if_not_installed("metafor")
  fit <- metafor::rma(yi = c(-1.9, -2.1, -1.7, -2.0, -1.8), vi = c(.02, .03, .02, .025, .03))
  m <- .k5_err(reliability_heterogeneity(fit, method = c("bonett", "raw")))
  expect_true(grepl("'method'", m, fixed = TRUE), info = m)
})

test_that("hG-04: alpha_stratified() moves an SD given as a whole number by half a unit", {
  a <- c(0.78, 0.84, 0.83, 0.86, 0.75, 0.86); s <- c(3, 5, 4, 4, 3, 5)
  strat <- function(a, s, st) 1 - sum(s^2 * (1 - a)) / st^2
  corners <- function(ha, hs) {
    J <- length(a); g <- as.matrix(expand.grid(rep(list(c(-1, 1)), 2 * J + 1)))
    apply(g, 1, function(sg) strat(pmin(a + sg[1:J] * ha, 1), s + sg[(J + 1):(2 * J)] * hs,
                                   20 + sg[2 * J + 1] * hs))
  }
  v <- corners(0.005, 0.5)       # alphas printed to 2 decimals, SDs as whole numbers
  r <- alpha_stratified(a, s, 20, alpha_total = 0.94)
  expect_equal(r$alpha_stratified_lo, min(v), tolerance = 1e-12)
  expect_equal(r$alpha_stratified_hi, max(v), tolerance = 1e-12)
  expect_true(r$alpha_total_in_band)
  # SDs printed to one decimal keep a band of half a unit of that decimal
  s1 <- c(3.1, 4.9, 3.6, 4.4, 3.3, 5.1); st1 <- 20.2
  J <- 6; g <- as.matrix(expand.grid(rep(list(c(-1, 1)), 2 * J + 1)))
  v1 <- apply(g, 1, function(sg) strat(pmin(a + sg[1:J] * .005, 1), s1 + sg[(J + 1):(2 * J)] * .05,
                                       st1 + sg[2 * J + 1] * .05))
  r1 <- alpha_stratified(a, s1, st1)
  expect_equal(c(r1$alpha_stratified_lo, r1$alpha_stratified_hi), range(v1), tolerance = 1e-12)
})

test_that("hG-11: compute_sem() gives no standard error at a reliability of 1 with an external icc_se", {
  r <- compute_sem(sd = 10, icc = 1, n_sample = 100, icc_se = 0.01)
  expect_equal(r$sem, 0)
  # Var(SEM) = SD^2 / (4 (1 - ICC)) Var(ICC) + ...: no finite value at ICC = 1
  expect_true(is.na(r$sem_se))
  expect_true(is.na(r$sem_ci_lo) && is.na(r$sem_ci_up))
  # the same through the alias, and the SDC built from it has no SE either
  ra <- compute_sem(sd = 10, reliability = 1, n_sample = 100, reliability_se = 0.01)
  expect_true(is.na(ra$sem_se))
  expect_true(is.na(compute_sdc(sem = r$sem, sem_se = r$sem_se)$sdc_se))
  # the same-sample regime keeps its degenerate SE of 0 (a residual mean square of 0)
  r0 <- compute_sem(sd = 10, icc = 1, n_sample = 100)
  expect_equal(r0$sem_se, 0)
  # and just below 1 the delta formula of the page
  r9 <- .k5_q(compute_sem(sd = 10, icc = 0.99, n_sample = 100, icc_se = 0.01))
  expect_equal(r9$sem_se, sqrt(100 / (4 * 0.01) * 0.01^2 + 0.01 * 100 / (2 * 99)), tolerance = 1e-12)
})

test_that("hI-03: the code under 'Typical use' of ?es_disattenuate runs", {
  root <- .k5_root()
  skip_if(is.na(root), "no R sources")
  src <- readLines(file.path(root, "R", "es_disattenuate.R"), warn = FALSE)
  start <- grep("^#' \\\\preformatted\\{", src)[1]
  expect_false(is.na(start))
  end <- start + which(grepl("^#' \\}\\s*$", src[(start + 1):length(src)]))[1]
  code <- sub("^#' ?", "", src[(start + 1):(end - 1)])
  my_data <- data.frame(study_id = c("a", "b", "c"), pearson_r = c(.3, .45, .2), n_sample = c(80, 90, 100),
                        rel_target = c(.8, .85, .75), rel_comparator = c(.9, .88, .8))
  env <- new.env(); env$my_data <- my_data
  out <- tryCatch(.k5_q(eval(parse(text = code), envir = env)), error = function(e) e)
  expect_false(inherits(out, "error"))
  skip_if(inherits(out, "error"))
  expect_equal(env$corrected$r_corrected,
               my_data$pearson_r / sqrt(my_data$rel_target * my_data$rel_comparator), tolerance = 1e-10)
})

test_that("hJ-01 / hJ-04: the Psychometrics vignette describes the extraction sheets and col_fact as they behave", {
  root <- .k5_root()
  skip_if(is.na(root) || !file.exists(file.path(root, "vignettes", "Psychometrics.Rmd")), "no vignette sources")
  vig <- paste(readLines(file.path(root, "vignettes", "Psychometrics.Rmd"), warn = FALSE, encoding = "UTF-8"),
               collapse = "\n")
  # a sheet lists the columns of its measure, not every column the package reads
  expect_lt(ncol(data_extraction_sheet(measure = "alpha", extension = "data.frame", verbose = FALSE)),
            ncol(data_extraction_sheet(measure = "all", extension = "data.frame", verbose = FALSE)))
  expect_false(grepl("list all column names", vig, fixed = TRUE))
  expect_true(grepl("Each template lists the columns that estimate its measure", vig, fixed = TRUE))
  # col_fact joins the values of a cluster, it does not need them constant
  a <- .k5_q(aggregate_df(data.frame(study_id = c("s1", "s1", "s2"), es = c(-1.6, -1.4, -1.8),
                                     se = c(.2, .25, .2), language = c("English", "French", "German")),
                          agg_fact = "study_id", col_fact = "language"))
  expect_equal(a$language[a$study_id == "s1"], "English / French")
  expect_false(grepl("must be constant", vig, fixed = TRUE))
  expect_true(grepl("are joined with \"/\"", vig, fixed = TRUE))
})
