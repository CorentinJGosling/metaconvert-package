## =============================================================================
## The viewer reads run_meta_study() files (app/app.R, .meta_wide()).
##
## The meta-analysis-level studies (10c pooling, 11c, 12a, 12b, 13c, 14) write one row
## per condition x method x metric. The viewer spreads that back into its own shape:
## one column per measure (with <measure>_mcse), the measures and their reference
## values read from the file, and the paired differences offered as a second view,
## "difference from <method>". What these tests protect: that every such file is
## discovered and labelled, that the spread loses nothing, that the page opens on each
## method's own result, and that the server renders those studies end to end.
## =============================================================================

.app_file_m <- file.path(.sim_root, "app", "app.R")
.app_env_m <- local({
  e <- new.env(parent = globalenv())
  for (ex in parse(.app_file_m)) {
    if (is.call(ex) && length(ex) >= 3 &&
        as.character(ex[[1]])[1] %in% c("<-", "=") && is.name(ex[[2]])) {
      tryCatch(eval(ex, envir = e), error = function(err) NULL)
    }
  }
  e
})
.getm <- function(nm) get(nm, envir = .app_env_m)

.meta_files <- function() {
  f <- list.files(file.path(.sim_root, "data", "aggregated"), pattern = "_reps[0-9]+[.]csv$",
                  full.names = TRUE)
  f[vapply(f, function(p) all(c("method", "metric", "value", "mcse") %in%
                                names(utils::read.csv(p, nrows = 1))), logical(1))]
}


test_that("every run_meta_study() file is discovered, labelled, and nothing else is added", {
  fl <- .getm("FILES")
  mf <- .meta_files()
  skip_if(!length(mf), "no meta-analysis-level aggregate present")
  stems <- sub("_reps[0-9]+[.]csv$", "", basename(mf))
  expect_true(all(stems %in% fl$stem))
  expect_true(all(fl$kind[fl$stem %in% stems] == "meta"))
  expect_true(all(stems %in% names(.getm("STUDY_LABELS"))))
  # the derived _reps tables (a gate, a deterministic check) are not grids of methods
  for (s in c("10b_v36_false_positive", "11a_benchmark_gate", "11d_bonett_se_by_k",
              "12c_i2_expected", "11e_floor_verdict"))
    expect_false(s %in% fl$stem, info = s)
})


test_that("the spread keeps every value and reads the measures from the file", {
  p <- file.path(.sim_root, "data", "aggregated", "14_pi_coverage_reps1000.csv")
  skip_if(!file.exists(p), "study 14 not run")
  d <- utils::read.csv(p, stringsAsFactors = FALSE)
  w <- .getm(".meta_wide")(d)
  expect_true(isTRUE(attr(w, "meta")))
  cc <- c("K", "spread", "superpop", "c_var", "n_disp")
  expect_equal(.getm("condition_cols")(w), cc)
  expect_setequal(unique(w$target), c("pooled", "difference from REML_HK_t"))
  # one row per condition x method x view, and each long value lands in its cell
  expect_equal(nrow(unique(w[c(cc, "method", "target")])), nrow(w))
  for (r in c(1, 50, nrow(d))) {
    x <- d[r, ]
    tgt <- .getm(".meta_target")(x$vs)
    hit <- w[w$K == x$K & w$spread == x$spread & w$superpop == x$superpop &
               w$c_var == x$c_var & w$n_disp == x$n_disp & w$method == x$method &
               w$target == tgt, ]
    expect_equal(hit[[x$metric]], x$value)
    expect_equal(hit[[paste0(x$metric, "_mcse")]], x$mcse)
  }
  m <- attr(w, "metrics")
  expect_equal(m$pi_cov$ref, 0.95)
  expect_true(is.na(m$pi_width_rel$ref))
  expect_equal(m$pi_cov$mcse, "pi_cov_mcse")
  expect_equal(.getm(".meta_default_metric")(m), "pi_cov")
})


test_that("a meta study opens on each method's own result", {
  d <- .getm("default_target")
  o <- .getm("target_order")
  tg <- c("difference from REML_HK_t", "pooled")
  expect_equal(d(tg, "14_pi_coverage"), "pooled")
  expect_equal(o(tg), c("pooled", "difference from REML_HK_t"))
  # and the run_study() studies are unaffected
  expect_equal(o(c("own", "sample", "population")), c("population", "sample", "own"))
})


test_that("the server renders a meta-analysis-level study end to end", {
  for (pk in c("shiny", "bslib", "ggplot2", "DT")) skip_if_not_installed(pk)
  p <- file.path(.sim_root, "data", "aggregated", "14_pi_coverage_reps1000.csv")
  skip_if(!file.exists(p), "study 14 not run")
  # app.R attaches these with library(); the server's code resolves through them
  suppressPackageStartupMessages({
    library(shiny); library(bslib); library(ggplot2); library(DT)
  })
  server <- .getm("server")
  shiny::testServer(server, {
    session$setInputs(study = "14_pi_coverage", nrep = "1000", target = "pooled",
                      metric = "pi_cov", methods = c("REML_z", "REML_HK_t", "PM_z", "PM_HK_t"),
                      xvar = "K", facet_row = "(none)", facet_col = "(none)", free_y = FALSE)
    expect_true(is_meta())
    expect_equal(metric_def()$ref, 0.95)
    expect_gt(nrow(dat()), 0)
    expect_true("pi_cov" %in% available_metrics())
    r <- rank_df()
    expect_setequal(r$method, c("REML_z", "REML_HK_t", "PM_z", "PM_HK_t"))
    expect_true(is.list(output$main_plot))
    # the paired view: the reference method has no row, the line is at 0
    session$setInputs(target = "difference from REML_HK_t")
    expect_equal(metric_def()$ref, 0)
    expect_false("REML_HK_t" %in% dat()$method)
    expect_setequal(rank_df()$method, c("REML_z", "PM_z", "PM_HK_t"))
    # and back to a run_study() study, with the ADEMP measures
    session$setInputs(study = "10a_icc_agreement_coverage", target = "population",
                      metric = "coverage", methods = "agreement", xvar = "n")
    expect_false(is_meta())
    expect_equal(metric_def()$ref, 0.95)
    expect_gt(nrow(dat()), 0)
  })
})
