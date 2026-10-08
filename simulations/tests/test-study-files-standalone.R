## =============================================================================
## Every study file can be sourced on its own, over the harness in R/.
##
## Until the reliability data-generating mechanisms moved to R/09_reliability_dgp.R,
## studies 12 and 13 called generators defined in study 11's file. They ran only because
## run_all.R sources every study, and a reader opening 13_sem_sdc.R could not find the
## generator it used. This is a SCANNER, not a pin: it reads each study file's functions,
## lists the functions they call, and requires every one to be defined in that file, in
## R/, in base R, or to be a metaConvert export (namespace-qualified calls -- metafor::,
## MASS::, metaConvert::: -- are explicit and allowed). A study added later is covered
## without anyone remembering it exists.
## =============================================================================

## Known and declared: studies 05 and 06 draw their 2x2 tables with study 04's
## generator. Moving it to R/ means re-running 04 and 05 (about 70 minutes) for numbers
## that cannot change, so it waits for the next regeneration of those studies. The
## list is exact: a NEW cross-study call still fails the test.
.CROSS_STUDY_DECLARED <- list(
  "05_rr_to_or.R" = c("gen_2x2_rr", "build_grid_04", "vw_bias_ratio"),
  "06_or_se_imputation.R" = "gen_2x2_rr")

test_that("each study file needs only R/ and itself", {
  skip_if_not_installed("codetools")
  harness <- new.env(parent = baseenv())
  for (f in sort(list.files(file.path(.sim_root, "R"), pattern = "[.]R$", full.names = TRUE)))
    sys.source(f, envir = harness)

  base_pkgs <- c("base", "stats", "utils", "methods", "graphics", "grDevices", "parallel",
                 "tools")
  known <- unique(c(unlist(lapply(base_pkgs, getNamespaceExports)),
                    ls(harness, all.names = TRUE)))
  pkg_ok <- isTRUE(get0("METACONVERT_AVAILABLE", ifnotfound = FALSE))
  if (pkg_ok) known <- c(known, getNamespaceExports("metaConvert"))

  studies <- list.files(file.path(.sim_root, "studies"), pattern = "[.]R$", full.names = TRUE)
  expect_gt(length(studies), 10L)
  for (sf in studies) {
    e <- new.env(parent = harness)
    sys.source(sf, envir = e)
    own <- ls(e, all.names = TRUE)
    called <- unique(unlist(lapply(own, function(nm) {
      obj <- get(nm, envir = e)
      if (is.function(obj)) codetools::findGlobals(obj, merge = FALSE)$functions
      else character(0)
    })))
    missing <- setdiff(called, c(own, known))
    ## without the package loaded, its exported routes cannot be told apart from a
    ## missing helper; they are recognisable by name
    if (!pkg_ok) missing <- missing[!grepl("^(es_from_|reliability_|sem_|compute_)", missing)]
    declared <- .CROSS_STUDY_DECLARED[[basename(sf)]]
    expect_equal(sort(setdiff(missing, declared)), character(0), info = basename(sf))
    # and a declared exception that has been fixed must leave the list
    expect_true(all(declared %in% missing), info = paste(basename(sf), "declared but unused"))
  }
})


test_that("the reliability generators are found in R/, not in another study", {
  # the case the scanner above was written for, stated directly
  for (fn in c(".rel_draw", ".response_formats", ".floor_formats", ".rel_loadings",
               ".rel_coefficients", ".icc_ms_draw", ".icc_twoway_draw", ".pi_superpop",
               ".retest_summaries", ".sem_alpha_plim", ".alpha_cs_draw"))
    expect_true(exists(fn, envir = .GlobalEnv), info = fn)
  r9 <- readLines(file.path(.sim_root, "R", "09_reliability_dgp.R"), warn = FALSE)
  for (sf in list.files(file.path(.sim_root, "studies"), pattern = "[.]R$", full.names = TRUE)) {
    defs <- regmatches(readLines(sf, warn = FALSE),
                       regexpr("^[.]?[A-Za-z][A-Za-z0-9_.]*(?= *<- *function)",
                               readLines(sf, warn = FALSE), perl = TRUE))
    lib <- regmatches(r9, regexpr("^[.]?[A-Za-z][A-Za-z0-9_.]*(?= *<- *function)", r9, perl = TRUE))
    # a study must not redefine a library generator (one copy, one truth)
    expect_equal(intersect(defs, lib), character(0), info = basename(sf))
  }
})
