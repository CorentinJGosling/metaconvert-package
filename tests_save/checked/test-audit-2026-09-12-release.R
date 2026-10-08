.audit_checks_env <- function() {
  env <- new.env(parent = globalenv())
  sys.source(testthat::test_path("..", "..", "checks.R"), envir = env)
  env
}

test_that("a failed simulation child stops check_all before later suites", {
  env <- .audit_checks_env()
  env$system2 <- function(...) 1L
  env$check_main <- function() stop("main should not run")
  expect_error(env$check_all(), "Simulation.*status 1")
})

test_that("test summaries propagate both failed expectations and test errors", {
  env <- .audit_checks_env()
  dat <- data.frame(passed = 1L, failed = 1L, error = FALSE, skipped = FALSE,
                     file = "fixture.R", test = "deliberate failure")
  expect_error(suppressMessages(env$.report("FIXTURE", dat)), "FIXTURE.*failed")
  dat$failed <- 0L
  dat$error <- TRUE
  expect_error(suppressMessages(env$.report("FIXTURE", dat)), "FIXTURE.*failed")
})

test_that("release sequence refuses package check errors and warnings", {
  env <- .audit_checks_env()
  env$check_deps <- env$check_sims <- env$check_main <- env$check_archived <- function() NULL
  env$check_nosuggests <- function() stop("noSuggests should not run")
  for (field in c("errors", "warnings")) {
    result <- list(errors = character(), warnings = character(), notes = character())
    result[[field]] <- "deliberate check failure"
    env$check_cran <- local({ r <- result; function() r })
    expect_error(env$check_before_cran(), "CRAN.*failed")
  }
})

test_that("archive discovery includes nested test files exactly once", {
  env <- .audit_checks_env()
  root <- testthat::test_path("..", "..")
  found <- env$.archived_test_files(file.path(root, "tests_save", "checked"))
  expected <- list.files(file.path(root, "tests_save", "checked"),
                         pattern = "^test[-_].*\\.[rR]$", recursive = TRUE, full.names = TRUE)
  expect_setequal(normalizePath(found), normalizePath(expected))
  expect_false(anyDuplicated(found) > 0L)
  expect_true(any(grepl("agg_arms", found)))
})

test_that("release checks resolve the current checkout rather than a developer's path", {
  root <- testthat::test_path("..", "..")
  project <- tempfile("metaconvert-checkout-")
  dir.create(project)
  withr::defer({
    resolved <- normalizePath(project, winslash = "/")
    temp_root <- paste0(normalizePath(tempdir(), winslash = "/"), "/metaconvert-checkout-")
    stopifnot(startsWith(resolved, temp_root))
    unlink(resolved, recursive = TRUE)
  })
  writeLines(c("Package: metaConvert", "Version: 2.0.1"), file.path(project, "DESCRIPTION"))
  file.copy(file.path(root, "checks.R"), file.path(project, "checks.R"))
  env <- new.env(parent = globalenv())
  withr::with_dir(project, sys.source("checks.R", envir = env))
  expect_equal(normalizePath(env$PKG_ROOT), normalizePath(project))
})
