# Audit of 2026-11-02, fixes of the orchestration family (FX5): convert_df(),
# .check_data(), pool_arms(), aggregate_df(), compare_df(), data_extraction_sheet(),
# es_formulas(). Every block fails on d2d8d14 (audit/2026-11-02-audit/fix/FX5/proof_pre.txt).
# Expected values are computed by hand (closed forms, raw data, the gamma form of
# Hedges' J) or by the same call on input the earlier code already read correctly.
skip_on_cran()   # about 35 s (the sweep over every accepted formula-option spelling)

.fx5_s <-function(...) suppressWarnings(suppressMessages(summary(convert_df(..., verbose = FALSE))))
.fx5_j <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
# roxygen sources of the tree under test (the namespace path of a load_all() is its
# source directory; an installed package has no R/ directory, and the doc block skips)
.fx5_src <- function(file) {
  p <- file.path(getNamespaceInfo(asNamespace("metaConvert"), "path"), "R", file)
  if (!file.exists(p)) return(NULL)
  paste(readLines(p, warn = FALSE), collapse = "\n")
}
.fx5_walk <- function(e, keep, acc = character(0)) {
  if (is.call(e)) {
    hit <- keep(e)
    if (!is.null(hit)) acc <- c(acc, hit)
    for (i in seq_along(e)) {
      if (identical(e[[i]], quote(expr = ))) next
      acc <- .fx5_walk(e[[i]], keep, acc)
    }
  }
  acc
}

test_that("G-02 / H-07: discard is read like the logical columns, and the removal is announced", {
  d <- data.frame(study_id = c("keep", "drop", "keep2"), n_exp = 30, n_nexp = 30,
                  cohen_d = c(.4, 9, .5))
  for (code in list(1, "1", "YES", "y", "true", "T", TRUE, "yes", "removed")) {
    dd <- d
    dd$discard <- c(NA, as.character(code), NA)
    s <- .fx5_s(dd, measure = "d")
    expect_equal(nrow(s), 2L, info = paste("discard =", code))
    expect_equal(s$es_crude, c(.4, .5), info = paste("discard =", code))
  }
  dd <- d; dd$discard <- c(NA, 1, NA)
  expect_warning(convert_df(dd, measure = "d", verbose = FALSE), "Row\\(s\\) 2 .*'discard'")
  # a column that marks nothing removes nothing
  dd$discard <- c(0, "no", NA)
  expect_equal(nrow(.fx5_s(dd, measure = "d")), 3L)
})

test_that("G-03: a column named like an argument that applies to every row is not read", {
  pp <- data.frame(study_id = c("a", "b"), n_exp = 20, n_nexp = 22,
                   mean_pre_exp = 10, mean_exp = 14, mean_pre_sd_exp = 4, mean_sd_exp = 5,
                   mean_pre_nexp = 10, mean_nexp = 11, mean_pre_sd_nexp = 3, mean_sd_nexp = 6,
                   r_pre_post_exp = .5, r_pre_post_nexp = .5)
  ref <- .fx5_s(pp, measure = "d", selection_auto = "paired", pool_sd = FALSE)
  pp2 <- pp; pp2$pool_sd <- c(TRUE, FALSE)
  expect_warning(convert_df(pp2, measure = "d", selection_auto = "paired", pool_sd = FALSE,
                            verbose = FALSE), "'pool_sd'")
  got <- .fx5_s(pp2, measure = "d", selection_auto = "paired", pool_sd = FALSE)
  expect_equal(got$es_crude, ref$es_crude)
  expect_equal(got$se_crude, ref$se_crude)
  expect_equal(got$pool_sd, c(TRUE, FALSE))      # the user's column is given back
  # the sweep: one column per argument read inside the route calls, each with a value
  # that would change the result (or stop the run) if it were read
  al <- data.frame(study_id = c("a", "b"), cronbach_alpha = .8, n_sample = 120, n_items = 10,
                   omega = .85, omega_se = .02, icc = .7, n_measurements = 2,
                   prop = .3, sem = 2, sem_se = .2, scale_sd = 5)
  cases <- list(
    list(col = "alpha_to_es", val = "raw", measure = "alpha"),
    list(col = "alpha_se_source", val = "reported", measure = "alpha"),
    list(col = "omega_to_es", val = "raw", measure = "omega"),
    list(col = "omega_se_source", val = "closed_form", measure = "omega"),
    list(col = "icc_to_es", val = "raw", measure = "icc"),
    list(col = "icc_agreement_se", val = "drop", measure = "icc"),
    list(col = "prop_to_es", val = "logit", measure = "prop"),
    list(col = "sem_to_es", val = "raw", measure = "sem"),
    list(col = "sem_df", val = "nk", measure = "sem"),
    list(col = "max_asymmetry", val = 0, measure = "alpha"))
  for (cs in cases) {
    a0 <- .fx5_s(al, measure = cs$measure)
    a1 <- al; a1[[cs$col]] <- cs$val
    got <- tryCatch(.fx5_s(a1, measure = cs$measure), error = function(e) NULL)
    expect_false(is.null(got), info = cs$col)
    if (!is.null(got)) expect_equal(got$es, a0$es, info = cs$col)
  }
  # every formal read inside a with(x, ...) route call is in the set-aside list
  in_with <- .fx5_walk(body(convert_df), function(e) {
    if (identical(e[[1]], as.name("with")) && length(e) >= 3) all.names(e[[3]], functions = FALSE)
  })
  read_in_with <- intersect(unique(in_with), names(formals(convert_df)))
  allowed <- c(metaConvert:::.convert_df_with_arguments(),
               names(metaConvert:::.method_option_values()))
  expect_equal(setdiff(read_in_with, allowed), character(0))
})

test_that("G-12: a Date or POSIXct column of the user does not stop convert_df()", {
  d <- data.frame(study_id = c("a", "b"), n_exp = 30, n_nexp = 30, cohen_d = c(.4, .5))
  d$date_extraction <- as.Date(c("2026-01-05", "2026-02-11"))
  d$stamp <- as.POSIXct(c("2026-01-05 10:00", "2026-02-11 11:30"), tz = "UTC")
  s <- .fx5_s(d, measure = "d")
  expect_equal(s$es_crude, c(.4, .5))
  expect_s3_class(s$date_extraction, "Date")
})

test_that("G-13: yates_chisq is read as the column of the same name reads it", {
  chi <- data.frame(study_id = "chi", n_sample = 90, n_exp = 45, n_cases = 40, chisq = 5)
  yes <- .fx5_s(chi, measure = "r", yates_chisq = TRUE)$es_crude
  no <- .fx5_s(chi, measure = "r", yates_chisq = FALSE)$es_crude
  expect_false(isTRUE(all.equal(yes, no)))
  for (v in list("yes", "Y", 1, "true")) {
    expect_equal(.fx5_s(chi, measure = "r", yates_chisq = v)$es_crude, yes, info = v)
  }
  expect_equal(.fx5_s(chi, measure = "r", yates_chisq = "no")$es_crude, no)
  expect_error(convert_df(chi, measure = "r", yates_chisq = "banana", verbose = FALSE),
               "'yates_chisq' argument")
  expect_error(convert_df(chi, measure = "r", yates_chisq = NA, verbose = FALSE),
               "'yates_chisq' argument")
  expect_error(convert_df(chi, measure = "r", yates_chisq = c(TRUE, FALSE), verbose = FALSE),
               "'yates_chisq' argument")
})

test_that("G-14 / H-17: an invalid argument stops on one line that names it", {
  d <- data.frame(study_id = "a", n_exp = 20, n_nexp = 20, mean_exp = 1, mean_nexp = 0,
                  mean_sd_exp = 1.2, mean_sd_nexp = 1)
  bad <- list(pool_sd = "banana", pool_sd = NA, correct_inputs = "banana", correct_inputs = NA,
              split_adjusted = NA, main_es = NA, verbose = "yes", selection_auto = NA,
              format_adjusted = NA, es_selected = NA,
              alpha_se_source = "banana", omega_se_source = "banana",
              alpha_to_es = c("bonett", "raw"), omega_to_es = c("bonett", "raw"),
              icc_to_es = c("bonett", "raw"), prop_to_es = c("raw", "logit"),
              sem_to_es = "ln", sem_df = "k",
              pre_post_to_smd = "morris_dzz", cor_to_smd = "banana", smd_var = NA,
              smd_denom = NA, unit_type = NA, or_to_rr = c("grant", "transpose"))
  for (i in seq_along(bad)) {
    arg <- names(bad)[i]
    args <- list(x = d, measure = "d")
    args[[arg]] <- bad[[i]]
    msg <- tryCatch({do.call(convert_df, args); NA_character_},
                    error = function(e) conditionMessage(e))
    expect_false(is.na(msg), info = arg)
    expect_match(msg, paste0("'", arg, "' argument"), fixed = TRUE, info = arg)
    expect_false(grepl("\n", msg, fixed = TRUE), info = arg)
  }
  # the H-17 message, with the alias the list used to omit
  expect_error(convert_df(d, measure = "d", pre_post_to_smd = "morris_dzz"),
               "not in tolerated values for the 'pre_post_to_smd' argument. Possible inputs are: 'bonett', 'morris_drm' (alias 'cooper')",
               fixed = TRUE)
})

test_that("C-11b / Q3 / G-16: the formula-option columns are folded, read as factors, and an unreadable cell gives no estimate", {
  r <- .3
  cooper <- 2 * r / sqrt(1 - r^2)                      # Cooper's r -> d
  base <- data.frame(study_id = c("a", "b"), n_sample = 80, pearson_r = r)
  vb <- .fx5_s(base, measure = "d")$es_crude[1]       # the default (viechtbauer) row
  # a factor column with a blank cell (G-16): the blank takes the argument
  f <- base; f$cor_to_smd <- factor(c("cooper", NA))
  expect_equal(.fx5_s(f, measure = "d")$es_crude, c(cooper, vb), tolerance = 1e-10)
  # case and spaces folded (Q3)
  f$cor_to_smd <- c(" Cooper", "VIECHTBAUER")
  expect_equal(.fx5_s(f, measure = "d")$es_crude, c(cooper, vb), tolerance = 1e-10)
  # pre_post_to_smd as a factor without any blank (G-16) reaches the routes as labels
  pp <- data.frame(study_id = c("a", "b"), n_exp = 20, n_nexp = 22,
                   mean_pre_exp = 10, mean_exp = 14, mean_pre_sd_exp = 4, mean_sd_exp = 5,
                   mean_pre_nexp = 10, mean_nexp = 11, mean_pre_sd_nexp = 4, mean_sd_nexp = 5,
                   r_pre_post_exp = .5, r_pre_post_nexp = .5)
  pt <- pp; pt$pre_post_to_smd <- c("morris_dz", "morris_drm")
  pf <- pp; pf$pre_post_to_smd <- factor(c("Morris_DZ", "morris_drm"))
  expect_equal(.fx5_s(pf, measure = "d", selection_auto = "paired")$es_crude,
               .fx5_s(pt, measure = "d", selection_auto = "paired")$es_crude)
  # unit_type 'SD' is 'sd' (Mathur & VanderWeele 2020, eq. 1.2: d = r Delta / (s_x sqrt(1 - r^2)),
  # Delta = 1 SD here, so d = r / sqrt(1 - r^2))
  m <- data.frame(study_id = c("a", "b"), pearson_r = r, n_sample = 100, sd_iv = 10,
                  unit_increase_iv = 1, unit_type = c("SD", " sd"))
  expect_equal(.fx5_s(m, measure = "d", cor_to_smd = "mathur")$es_crude,
               rep(r / sqrt(1 - r^2), 2), tolerance = 1e-10)
  # an unreadable cell: no estimate on that row only, a warning naming column, row, value
  u <- data.frame(study_id = c("a", "b", "c"), n_sample = 80, pearson_r = r,
                  cor_to_smd = c("cooper", "Cooperr", NA))
  expect_warning(convert_df(u, measure = "d", verbose = FALSE),
                 "'cor_to_smd' column: 'Cooperr' \\(row 2\\)")
  s <- .fx5_s(u, measure = "d")
  expect_equal(s$es_crude[c(1, 3)], c(cooper, vb), tolerance = 1e-10)
  expect_true(is.na(s$es_crude[2]))
  u2 <- data.frame(study_id = c("a", "b"), pearson_r = r, n_sample = 100, sd_iv = 10,
                   unit_increase_iv = 1, unit_type = c("sd", "banana"))
  s2 <- .fx5_s(u2, measure = "d", cor_to_smd = "mathur")
  expect_true(is.na(s2$es_crude[2]))                 # not read as raw units any more
  # every accepted spelling, upper-cased, goes through the routes without stopping
  rows <- data.frame(study_id = "x", n_exp = 30, n_nexp = 30, n_cases = 20, n_controls = 40,
                     or = 2, logor_se = .4, rr = 1.6, logrr_se = .3, pearson_r = .3,
                     n_sample = 60, sd_iv = 2, unit_increase_iv = 1,
                     mean_exp = 1, mean_nexp = 0, mean_sd_exp = 1, mean_sd_nexp = 1.1,
                     mean_pre_exp = 0, mean_pre_nexp = 0, mean_pre_sd_exp = 1, mean_pre_sd_nexp = 1)
  opts <- metaConvert:::.method_option_values()
  reader <- c(rr_to_or = "or", or_to_rr = "rr", or_to_cor = "r", smd_to_cor = "r")
  for (opt in names(opts)) for (v in opts[[opt]]) {
    rr <- rows; rr[[opt]] <- toupper(v)
    ms <- if (opt %in% names(reader)) reader[[opt]] else "d"
    res <- tryCatch(suppressWarnings(suppressMessages(convert_df(rr, measure = ms, verbose = FALSE))),
                    error = function(e) conditionMessage(e))
    expect_s3_class(res, "metaConvert")
    expect_true(is.list(res), info = paste(opt, v))
  }
})

test_that("G-06: the split rescales a between-group Hedges' g by J(N_new - 2) / J(N_old - 2)", {
  d <- data.frame(study_id = "T", pool_side = "exp", n_exp = c(8, 8, 8), n_nexp = 9,
                  hedges_g = c(.6, .9, .3), cohen_d = c(.5, .8, .2))
  sp <- suppressWarnings(pool_arms(d, "study_id", "pool_side", "split"))
  expect_equal(sp$n_nexp, c(3, 3, 3))
  expect_equal(sp$hedges_g, c(.6, .9, .3) * .fx5_j(8 + 3 - 2) / .fx5_j(8 + 9 - 2), tolerance = 1e-12)
  expect_equal(sp$cohen_d, c(.5, .8, .2))            # d does not contain n
  # the d behind the g is the study's: convert_df() divides out J at the divided n
  g <- .fx5_s(sp, measure = "d", es_selected = "hierarchy", hierarchy = "hedges_g")
  expect_equal(g$es_crude, c(.6, .9, .3) / .fx5_j(15), tolerance = 1e-10)
})

test_that("G-07: the split names the overall margins it sets to NA", {
  d <- data.frame(study_id = "T", pool_side = "exp", n_exp = c(50, 50), n_nexp = 60,
                  or = c(2, 1.6), logor_se = c(.4, .42), n_cases = c(40, 36), n_controls = c(70, 74))
  expect_warning(sp <- pool_arms(d, "study_id", "pool_side", "split"), "n_cases, n_controls")
  expect_true(all(is.na(sp$n_cases)))
  # with the cells, they are recomputed from the divided cells and nothing is said of them
  d2 <- data.frame(study_id = "T", pool_side = "exp", n_exp = c(50, 50), n_nexp = 60,
                   n_cases_exp = c(20, 16), n_controls_exp = c(30, 34),
                   n_cases_nexp = 20, n_controls_nexp = 40, n_cases = c(40, 36), n_controls = c(70, 74))
  w <- character(0)
  sp2 <- withCallingHandlers(pool_arms(d2, "study_id", "pool_side", "split"),
                             warning = function(cond) { w <<- c(w, conditionMessage(cond)); invokeRestart("muffleWarning") })
  expect_equal(sp2$n_cases, c(20 + 10, 16 + 10))
  expect_false(any(grepl("n_cases", w)))
})

test_that("G-08: pooling arms computes the composite pre-post correlation exactly", {
  set.seed(20261102)
  mk <- function(n, mu0, mu1, r) {
    z1 <- rnorm(n); z2 <- r * z1 + sqrt(1 - r^2) * rnorm(n)
    cbind(mu0 + 2 * z1, mu1 + 3 * z2)
  }
  A <- mk(25, 10, 14, .4); B <- mk(30, 11, 13, .2); C <- mk(28, 10, 11, .3)
  st <- function(M) list(n = nrow(M), m0 = mean(M[, 1]), m1 = mean(M[, 2]),
                         s0 = sd(M[, 1]), s1 = sd(M[, 2]), r = cor(M)[1, 2])
  a <- st(A); b <- st(B); cc <- st(C)
  dat <- data.frame(study_id = "T", pool_side = "exp", n_exp = c(a$n, b$n),
                    mean_pre_exp = c(a$m0, b$m0), mean_exp = c(a$m1, b$m1),
                    mean_pre_sd_exp = c(a$s0, b$s0), mean_sd_exp = c(a$s1, b$s1),
                    r_pre_post_exp = c(a$r, b$r), n_nexp = cc$n, mean_pre_nexp = cc$m0,
                    mean_nexp = cc$m1, mean_pre_sd_nexp = cc$s0, mean_sd_nexp = cc$s1,
                    r_pre_post_nexp = cc$r)
  po <- suppressWarnings(pool_arms(dat, "study_id", "pool_side", "pool"))
  AB <- rbind(A, B)
  expect_equal(po$r_pre_post_exp, cor(AB)[1, 2], tolerance = 1e-10)
  expect_equal(po$mean_pre_sd_exp, sd(AB[, 1]), tolerance = 1e-10)
  # an arm without its correlation leaves it NA, as before
  dat$r_pre_post_exp[2] <- NA
  po2 <- suppressWarnings(pool_arms(dat, "study_id", "pool_side", "pool"))
  expect_true(is.na(po2$r_pre_post_exp))
})

test_that("G-09: aggregate_df() summarises the moderators over the rows it combines", {
  x <- data.frame(study = c("A", "A", "A", "B", "B"), es = c(.4, .6, NA, .3, .2),
                  se = c(.1, .2, .15, .1, 0), n = c(100, 25, 400, 80, 20),
                  age = c(10, 14, 40, 12, 50), outcome = c("anx", "dep", "sleep", "anx", "mood"))
  for (dep in c("subgroups", "outcomes")) {
    r <- suppressWarnings(aggregate_df(x, dependence = dep, agg_fact = "study", col_sum = "n",
                                       col_mean = "age", col_fact = "outcome"))
    expect_equal(r$n[r$study == "A"], 125, info = dep)
    expect_equal(r$age[r$study == "A"], 12, info = dep)
    expect_equal(r$outcome[r$study == "A"], "anx / dep", info = dep)
    # B keeps its single usable row (the SE of 0 is dropped)
    expect_equal(r$n[r$study == "B"], 80, info = dep)
    expect_equal(r$es[r$study == "B"], .3, info = dep)
  }
  # a cluster with no usable row is kept, with NA moderators
  x2 <- data.frame(study = c("A", "A", "B", "B"), es = c(NA, NA, .3, .2), se = .1, n = c(10, 20, 30, 40))
  r2 <- suppressWarnings(aggregate_df(x2, dependence = "subgroups", agg_fact = "study", col_sum = "n"))
  expect_equal(nrow(r2), 2L)
  expect_true(is.na(r2$n[r2$study == "A"]))
  expect_equal(r2$n[r2$study == "B"], 70)
})

test_that("H-11: aggregate_df(dependence = 'outcomes') refuses the correlation -1/(k - 1)", {
  two <- data.frame(id = c(1, 1), es = c(.3, .5), se = c(.1, .1))
  expect_warning(r <- aggregate_df(two, dependence = "outcomes", cor_unit = -1, agg_fact = "id"),
                 "greater than -1")
  expect_true(is.na(r$se))
  three <- data.frame(id = 1, es = c(.3, .5, .4), se = .1)
  expect_warning(r3 <- aggregate_df(three, dependence = "outcomes", cor_unit = -.5, agg_fact = "id"),
                 "greater than -0.5")
  expect_true(is.na(r3$se))
  # just above the bound it is combined (Borenstein et al. ch. 24)
  r4 <- aggregate_df(three, dependence = "outcomes", cor_unit = -.4, agg_fact = "id")
  expect_equal(r4$se, sqrt((1 / 3)^2 * (3 * .01 + 6 * -.4 * .01)), tolerance = 1e-12)
})

test_that("G-10: compare_df(ordering_columns = ) compares the labels of factor columns", {
  f1 <- data.frame(id = c("s1", "s2"), outcome = factor(c("anxiety", "depression")), n_exp = c(20, 30))
  f2 <- data.frame(id = c("s1", "s2"), outcome = factor(c("anxiety", "sleep")), n_exp = c(20, 30))
  w <- compare_df(f1, f2, ordering_columns = "id", output = "wide")
  expect_equal(NROW(w), 1L)
  expect_equal(as.character(w$outcome_new), "depression")
  expect_equal(as.character(w$outcome_old), "sleep")
  g1 <- data.frame(id = c("s1", "s2"), outcome = factor(c("a", "b"), levels = c("a", "b")))
  g2 <- data.frame(id = c("s1", "s2"), outcome = factor(c("a", "b"), levels = c("b", "a", "z")))
  expect_message(w2 <- compare_df(g1, g2, ordering_columns = "id", output = "wide"), "identical")
  expect_equal(NROW(w2), 0L)
})

test_that("G-11: the extraction sheets offer only columns a method of the measure reads", {
  for (m in c("dw", "gw", "mdw")) {
    sh <- names(data_extraction_sheet(m, verbose = FALSE))
    expect_false(any(grepl("^plot_|paired_f|paired_t_pval|mean_sd_pooled|reverse_means$", sh)), info = m)
    expect_equal(setdiff(grep("_nexp$", sh, value = TRUE), "n_nexp"), character(0), info = m)
    expect_true(all(c("mean_pre_exp", "mean_exp", "mean_change_sd_exp", "paired_t_exp",
                      "paired_d_exp", "paired_d_type", "r_pre_post_exp") %in% sh), info = m)
  }
  # every column of the dw sheet is read by a within-group route or by the user route
  read_sg <- unique(.fx5_walk(body(convert_df), function(e) {
    if (is.name(e[[1]]) && grepl("_single_group$", as.character(e[[1]])))
      all.names(e, functions = FALSE)
  }))
  # re-pinned 2026-12-03 (2.0.2): the user route also reads its direction flag, reverse_user_es_crude
  user <- c(grep("^(reverse_)?user_", names(data_extraction_sheet("dw", verbose = FALSE)), value = TRUE),
            "n_exp", "n_nexp", "n_sample")
  ids <- c("study_id", "author", "year", "predictor", "outcome", "info_expected")
  # re-pinned 2026-11-03 (metaDETECT point 3): read by the checks, not by a method (the
  # range bounds the pre/post means and SDs, the instrument groups the SDs)
  checks <- c("instrument", "score_min_possible", "score_max_possible")
  expect_equal(setdiff(names(data_extraction_sheet("dw", verbose = FALSE)), c(read_sg, user, ids, checks)),
               character(0))
  # the person-time columns are not offered for a risk ratio, which no route builds from them
  irr <- c("reverse_irr", "time_exp", "time_nexp", "baseline_rate")
  for (tm in c("natural", "natural+converted")) {
    expect_equal(intersect(names(data_extraction_sheet("rr", tm, verbose = FALSE)), irr), character(0))
    expect_equal(intersect(names(data_extraction_sheet("nnt", tm, verbose = FALSE)), irr), irr)
    expect_equal(intersect(names(data_extraction_sheet("rd", tm, verbose = FALSE)), irr), irr)
  }
  # the variability flag only where a variability-ratio route reads it
  for (m in c("d", "md", "r", "or", "dw"))
    expect_false("reverse_means_variability" %in%
                   names(data_extraction_sheet(m, "natural+converted", verbose = FALSE)), info = m)
  for (m in c("logvr", "logcvr", "all"))
    expect_true("reverse_means_variability" %in% names(data_extraction_sheet(m, verbose = FALSE)), info = m)
  # H-07: the discard column is described on the complete sheet
  all <- data_extraction_sheet("all", verbose = FALSE)
  expect_true("discard" %in% names(all))
  expect_match(all$discard, "logical")
})

test_that("C-06: an r entered by the user reaches Mathur's d with the row's own sd_iv and unit", {
  u <- data.frame(study_id = c("u", "p"), user_es_original_measure_crude = c("r", NA),
                  user_es_crude = c(.35, NA), user_se_crude = c(.07789, NA),
                  pearson_r = c(NA, .35), n_sample = 120, sd_iv = 4, unit_increase_iv = 1,
                  unit_type = "raw_scale")
  s <- .fx5_s(u, measure = "d", cor_to_smd = "mathur")
  # Mathur & VanderWeele (2020) eq. 1.2: d = r Delta / (s_x sqrt(1 - r^2)), Delta = 1 unit
  expect_equal(s$es_crude, rep(.35 / (4 * sqrt(1 - .35^2)), 2), tolerance = 1e-8)
})

test_that("Q1: med_to_mean reaches the median methods, pool_arms() and es_formulas()", {
  q <- data.frame(study_id = "q", n_exp = 41, n_nexp = 41,
                  q1_exp = 10, med_exp = 11, q3_exp = 16, q1_nexp = 9, med_nexp = 10, q3_nexp = 12)
  w <- 0.7 + 0.39 / 41                                       # Luo et al. (2018), quartiles
  luo <- w * ((10 + 16) / 2 - (9 + 12) / 2) + (1 - w) * (11 - 10)
  wan <- (10 + 11 + 16) / 3 - (9 + 10 + 12) / 3              # Wan et al. (2014)
  expect_equal(.fx5_s(q, measure = "md")$es_crude, luo, tolerance = 1e-10)
  expect_equal(.fx5_s(q, measure = "md", med_to_mean = "WAN")$es_crude, wan, tolerance = 1e-10)
  expect_error(convert_df(q, measure = "md", med_to_mean = "hozo"), "med_to_mean")
  res <- suppressWarnings(suppressMessages(convert_df(q, measure = "md", med_to_mean = "wan",
                                                      verbose = FALSE)))
  expect_equal(attr(res, "conversion_args")$med_to_mean, "wan")
  ef <- suppressWarnings(suppressMessages(es_formulas(res, verbose = FALSE)))
  expect_true("med_to_mean" %in% ef$parameter)
  # pool_arms(): an arm given by its median and range (Hozo et al. 2005 under "wan",
  # Luo et al. 2018 by default, mean weight 4 / (4 + n^0.75))
  pa <- data.frame(study_id = "T", pool_side = "exp", n_exp = c(12, 12), n_nexp = 20,
                   min_exp = c(0, 1), med_exp = c(2, 3), max_exp = c(10, 9),
                   mean_nexp = 5, mean_sd_nexp = 2)
  hozo <- (0 + 2 * 2 + 10) / 4 + (0 - 2 * 2 + 10) / (4 * 12)
  wl <- 4 / (4 + 12^0.75); luo_r <- wl * (0 + 10) / 2 + (1 - wl) * 2
  expect_warning(sp_w <- pool_arms(pa, "study_id", "pool_side", "split", med_to_mean = "wan"),
                 "Hozo et al. 2005")
  expect_equal(sp_w$mean_exp[1], hozo, tolerance = 1e-12)
  expect_warning(sp_l <- pool_arms(pa, "study_id", "pool_side", "split"), "Luo et al. 2018")
  expect_equal(sp_l$mean_exp[1], luo_r, tolerance = 1e-12)
  expect_error(pool_arms(pa, "study_id", "pool_side", "split", med_to_mean = "x"), "med_to_mean")
  # H-14: the help page attributes each mean to its authors
  pa_src <- .fx5_src("main_pool_arms.R")
  skip_if(is.null(pa_src), "no R sources")
  expect_match(pa_src, "uses Hozo et al. (2005) for a range", fixed = TRUE)
  expect_match(pa_src, "Hozo, S. P., Djulbegovic, B., & Hozo, I.", fixed = TRUE)
})

test_that("FX4a E-19: convert_df() passes icc_agreement_se to the input checks", {
  d <- data.frame(study_id = c("A", "B"), icc = c(0.80, 0.75), n_measurements = 2, n_sample = 60)
  iv_drop <- attr(suppressWarnings(convert_df(d, measure = "icc", icc_agreement_se = "drop",
                                              verbose = FALSE)), "input_validation")
  iv_comp <- attr(suppressWarnings(convert_df(d, measure = "icc", verbose = FALSE)),
                  "input_validation")
  expect_true(grepl("left out of the pool", iv_drop[1], fixed = TRUE))
  expect_false(grepl("left out of the pool", iv_comp[1], fixed = TRUE))
})

test_that("FX2 C-02 / C-03: the q = 0 note of n_cov_ancova reads the adjusted label as the user route does", {
  d <- data.frame(study_id = c("or1", "or2", "g"), n_exp = 50, n_nexp = 50,
                  user_es_adj = c(1.8, 1.8, .4), user_se_adj = c(.3, .3, .2),
                  user_es_original_measure_adj = c("odds ratio", "OR ", "g"))
  iv <- attr(suppressWarnings(convert_df(d, measure = "or", verbose = FALSE)), "input_validation")
  expect_false(grepl("'n_cov_ancova' not provided", iv[1], fixed = TRUE))
  expect_false(grepl("'n_cov_ancova' not provided", iv[2], fixed = TRUE))
  # an adjusted g does use the adjusted degrees of freedom, and is still told about q = 0
  iv_g <- attr(suppressWarnings(convert_df(d, measure = "g", verbose = FALSE)), "input_validation")
  expect_true(grepl("'n_cov_ancova' not provided", iv_g[3], fixed = TRUE))
})

test_that("H-06: see_input_data() names the cards of the web page, not numbered sections", {
  t <- suppressMessages(see_input_data(verbose = FALSE))
  expect_false(any(grepl("^Section [0-9]", t$list_input_data)))
  expect_equal(unique(t$list_input_data[t$hierarch_name == "mean_change_sd"]),
               "Paired: Mean change and dispersion. https://metaconvert.org/input.html")
  expect_equal(unique(t$list_input_data[t$hierarch_name == "means_sd_pre_post"]),
               "Paired: pre-post means and dispersion. https://metaconvert.org/input.html")
  expect_equal(unique(t$list_input_data[t$hierarch_name == "student_t"]),
               "ANOVA, t-test, or point-bis correlation. https://metaconvert.org/input.html")
})

test_that("G-01 / G-05 / H-15 / B-09 / B-10 / D-11 / H-09 / H-10 / H-11: help pages say what the code does", {
  cdf <- .fx5_src("main_convert_df.R")
  skip_if(is.null(cdf), "no R sources")
  expect_match(cdf, "a group size is not the sum of its two cells is invalid", fixed = TRUE)
  expect_false(grepl("sum of its four cells", cdf, fixed = TRUE))
  expect_false(grepl("requires baseline_rate", cdf, fixed = TRUE))
  expect_match(cdf, "the control rate is taken from the", fixed = TRUE)
  expect_match(cdf, "in a case-control study the", fixed = TRUE)
  expect_false(grepl("df = n - 1, conservative)", cdf, fixed = TRUE))
  # C-10 (FX2's handoff): the z of an SMD row is Fisher's z of its correlation
  expect_false(grepl("variance-stabilizing transform of the biserial", cdf, fixed = TRUE))
  expect_match(cdf, "binary items that few respondents endorse", fixed = TRUE)
  # the OR list names the pre/post, paired and ANCOVA inputs that produce an OR (Q11 A)
  expect_match(cdf, "#' 11.\tAdjusted (ANCOVA) estimates", fixed = TRUE)
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the items name the column
  expect_match(cdf, "#' 17. Adjusted effect size entered in `user_es_adj`", fixed = TRUE)
  # (re-pinned on 2026-11-29: the routes of a Mann-Whitney test come after them, above the line,
  # and on 2026-12-29: the adjusted results with unadjusted SDs, then the ordered categories, after these)
  expect_match(cdf, "SMD_paired, SMD_adjusted,\n              RANK,\n              ANCOVA_crude_sd,\n              ORDINAL,\n              #not used\n              IRR, VAR)", fixed = TRUE)
  agg <- .fx5_src("main_aggregate_df.R")
  expect_match(agg, "first-order autoregressive", fixed = TRUE)
  # re-pinned on 2026-11-14: the rewritten help page states it in a sentence of its own,
  # so the pin reads the roxygen with its line breaks collapsed
  expect_match(gsub("\n#'\\s*", " ", agg), "Some weights can be negative", fixed = TRUE)
  expect_false(grepl("the lower bound itself is allowed", agg, fixed = TRUE))
})
