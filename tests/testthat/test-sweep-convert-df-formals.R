# Permanent sweep: convert_df() passes to each exported route it calls every formal of that route
# that is a column of the extraction sheet or an argument of convert_df() (broad audit of 59f8bb0,
# hM-01: the three risk-ratio routes took n_sample, which completes the margins of their table,
# and convert_df() did not pass it, so a row a direct call converts lost its estimate in the
# pipeline; the phi and chi-square routes are the same case once they read n_nexp and n_controls,
# hF-01). The calls are read from the body of convert_df(), the formals from the routes, the
# columns from data_extraction_sheet(measure = "all"), so a route, a formal or a column added
# later is covered. A formal left out on purpose is declared below with its reason; a declared
# exception that no longer applies fails too, so the list cannot rot.
skip_on_cran()

.cf_ns <- asNamespace("metaConvert")
.cf_routes <- grep("^es_from_|^es_variab_", getNamespaceExports(.cf_ns), value = TRUE)

# A formal of a route left out of its call on purpose. `when`: the argument of the call that
# selects the case (NULL for every call of the route).
.cf_exceptions <- list(
  list(route = "es_from_sd_reliability", when = c(reliability_type = "icc"),
       formals = c("alpha_type", "omega_matrix", "omega_type"),
       reason = "the call for the ICC reads the label of the ICC, not those of alpha or omega"),
  list(route = "es_from_sd_reliability", when = c(reliability_type = "alpha"),
       formals = c("icc_type", "omega_matrix", "omega_type", "retest_mean_diff"),
       reason = paste("the call for alpha reads the label of alpha; the occasion mean difference",
                      "serves the agreement ICC only")),
  list(route = "es_from_sd_reliability", when = c(reliability_type = "omega"),
       formals = c("icc_type", "alpha_type", "retest_mean_diff"),
       reason = paste("the call for omega reads the labels of omega; the occasion mean difference",
                      "serves the agreement ICC only")),
  list(route = "es_from_2x2", when = NULL, formals = "table_2x2_to_cor",
       reason = "convert_df() accepts 'tetrachoric' only, the default of the route"),
  list(route = "es_from_2x2_sum", when = NULL, formals = "table_2x2_to_cor",
       reason = "convert_df() accepts 'tetrachoric' only, the default of the route"),
  list(route = "es_from_2x2_prop", when = NULL, formals = "table_2x2_to_cor",
       reason = "convert_df() accepts 'tetrachoric' only, the default of the route"),
  list(route = "es_from_user_crude", when = NULL, formals = "measure",
       reason = "former name of user_es_target_measure_crude, which convert_df() passes"),
  list(route = "es_from_user_adj", when = NULL, formals = "measure",
       reason = "former name of user_es_target_measure_adj, which convert_df() passes"))

# The exported functions convert_df() does not call, on purpose
.cf_direct_only <- c(
  # its counts are two matrices: convert_df() reads them in one column per category and computes
  # the effect with the calculation of this function, .ordinal_effects() (2026-12-29)
  "es_from_ordinal_counts")

# every call of an exported route in the body of convert_df()
.cf_calls <- function() {
  calls <- list()
  walk <- function(e) {
    if (is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% .cf_routes) {
      calls[[length(calls) + 1L]] <<- e
    }
    if (is.call(e) || is.pairlist(e)) {
      l <- as.list(e)
      for (i in seq_along(l)) {
        # (an empty argument cannot be read)
        ok <- tryCatch({ x <- l[[i]]; is.call(x) || is.pairlist(x) }, error = function(err) FALSE)
        if (ok) walk(l[[i]])
      }
    }
  }
  walk(body(convert_df))
  calls
}

test_that("convert_df() formals sweep: every column or argument a route reads is passed, or declared (hM-01, hF-01)", {
  cols <- names(suppressWarnings(suppressMessages(
    data_extraction_sheet(measure = "all", extension = "data.frame", verbose = FALSE))))
  expect_gt(length(cols), 200L)
  cdf <- names(formals(convert_df))
  calls <- .cf_calls()
  expect_gt(length(calls), 90L)
  # every exported route is called by convert_df(), or declared
  called <- unique(vapply(calls, function(e) as.character(e[[1]]), ""))
  expect_identical(setdiff(.cf_routes, called), .cf_direct_only)
  bad <- character(0)
  used <- rep(FALSE, length(.cf_exceptions))
  for (e in calls) {
    fn <- as.character(e[[1]])
    f <- get(fn, envir = .cf_ns)
    m <- tryCatch(match.call(f, e), error = function(err) NULL)
    if (is.null(m)) {
      bad <- c(bad, paste(fn, ": the call cannot be matched to the formals"))
      next
    }
    args <- as.list(m)[-1]
    left <- setdiff(names(formals(f)), names(args))
    # the formals that are a column of the sheet or an argument of convert_df()
    left <- left[left %in% c(cols, cdf)]
    for (k in seq_along(.cf_exceptions)) {
      x <- .cf_exceptions[[k]]
      if (x$route != fn) next
      if (!is.null(x$when) && !all(vapply(names(x$when), function(a) {
        identical(tryCatch(eval(args[[a]], baseenv()), error = function(err) NULL), x$when[[a]])
      }, logical(1)))) next
      hit <- intersect(left, x$formals)
      if (length(hit)) used[k] <- TRUE
      left <- setdiff(left, x$formals)
    }
    if (length(left)) bad <- c(bad, sprintf("%s does not receive %s", fn, paste(left, collapse = ", ")))
  }
  expect_identical(bad, character(0))
  # every declared exception still describes a formal left out
  unused <- vapply(.cf_exceptions[!used], function(x) paste(x$route, paste(x$formals, collapse = "/")), "")
  expect_identical(unused, character(0))
})
