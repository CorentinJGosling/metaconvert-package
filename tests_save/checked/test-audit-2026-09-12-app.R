# Evaluate the real aggregation handler/exporter without launching the app.
.audit_app_env <- function(input, dat) {
  app_path <- testthat::test_path("..", "..", "app", "app.R")
  skip_if_not(file.exists(app_path), "The optional local app is not included in this checkout.")
  expressions <- parse(app_path)
  env <- new.env(parent = globalenv())
  env$input <- input
  env$dataLoad_agg <- function() dat
  env$eventReactive <- function(eventExpr, valueExpr, ...) valueExpr
  env$renderText <- function(expr, ...) expr
  env$renderUI <- function(expr, ...) expr
  env$selectInput <- function(inputId, label, choices, ...) choices
  env$moderator_ui <- list()
  env$output <- list()
  walk <- function(node) {
    if (missing(node)) return(invisible(NULL))
    if (!is.call(node) && !is.expression(node)) return(invisible(NULL))
    if (is.call(node) && as.character(node[[1]])[1] %in% c("<-", "=")) {
      lhs <- paste(deparse(node[[2]]), collapse = "")
      if (grepl("^\\.aggregation_", lhs)) eval(node, env)
      if (lhs == "aggregated_shiny") env$handler <- node[[3]]
      if (lhs == "output$output_R_agg") env$exporter <- node[[3]]
      if (lhs %in% c("output$mean_list", "output$sum_list", "output$fact_list")) {
        env$moderator_ui[[lhs]] <- node[[3]]
      }
    }
    invisible(lapply(as.list(node), walk))
  }
  walk(expressions)
  env
}

test_that("app correlation slider changes the actual aggregation variance", {
  dat <- data.frame(study = "A", es = c(.2, .4), se = c(.1, .2))
  for (rho in c(0, .5, .9)) {
    input <- list(run_agg = 1, aggregating = "out", agg = "study", es = "es", se = "se",
                   slider_within_cor = rho, mean_cols = NULL, sum_cols = NULL, fact_cols = NULL)
    env <- .audit_app_env(input, dat)
    ans <- eval(env$handler, env)
    expect_equal(ans$es, .3)
    expect_equal(ans$se^2, (.1^2 + .2^2 + 2 * rho * .1 * .2) / 4)
  }
})

test_that("app moderator selectors offer only columns that can be returned", {
  dat <- data.frame(study = "A", es = .2, se = .1, row_index = 1, agg = "x",
                     age = 50, n = 100, label = "one")
  env <- .audit_app_env(list(agg = "study"), dat)
  for (selector in env$moderator_ui) {
    expect_setequal(eval(selector, env), c("age", "n", "label"))
  }
})

test_that("exported app code parses and reproduces selected columns and moderators", {
  dat <- data.frame(study = "A", es = c(.2, .4), se = c(.1, .2),
                     age = c(20, 40), n = c(10, 20), label = c("one", "two"))
  for (mode in c("out", "subgroups")) {
    input <- list(run_agg = 1, aggregating = mode, agg = "study", es = "es", se = "se",
                   slider_within_cor = .5, mean_cols = "age", sum_cols = "n", fact_cols = "label")
    env <- .audit_app_env(input, dat)
    env$data <- dat
    generated <- eval(env$exporter, env)
    expect_equal(eval(parse(text = generated), env), eval(env$handler, env))
  }
})
