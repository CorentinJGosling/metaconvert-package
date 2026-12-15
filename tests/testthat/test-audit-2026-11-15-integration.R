# Integration of the corrections of the audit of the diff 0e78fae..0222fd2 (audit/2026-11-15-diff-audit): the
# handoffs the main session applied between the correctors' files. Every block fails on tree_0222fd2
# (fix/run_test_tree.R pre) and passes on the corrected tree, except the guard named as such.
skip_on_cran()

.int_root <- function() getNamespaceInfo(asNamespace("metaConvert"), "path")
.int_src <- function(...) {
  p <- file.path(.int_root(), ...)
  if (!file.exists(p)) skip(paste("source file not available:", paste(..., sep = "/")))
  readLines(p, warn = FALSE, encoding = "UTF-8")
}
.int_sum <- function(res) {
  out <- NULL
  invisible(capture.output(out <- suppressMessages(suppressWarnings(summary(res, guidance = TRUE)))))
  out
}

test_that("H-C5-2: pool_arms() reads its numeric columns with the reading of .check_data()", {
  # one function for both: the same cell gives the same number and the same message
  expect_true(exists(".read_numeric_cells", envir = asNamespace("metaConvert"), inherits = FALSE))
  w <- character(0)
  v <- withCallingHandlers(metaConvert:::.pool_read_numeric(data.frame(n_exp = c("20,5", "N/A", "30"))),
                           warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  expect_identical(v$n_exp, c(20.5, NA, 30))
  expect_identical(w, "pool_arms(): A ',' has been converted to a '.' in column 'n_exp' (row(s) 1).")
  expect_error(metaConvert:::.pool_read_numeric(data.frame(n_exp = c("2", "abc"))),
               "pool_arms(): Non-numeric characters ('abc') in the numeric column 'n_exp' (row(s) 2).", fixed = TRUE)
})

test_that("H-C6-1 (jE-04 on ?convert_df): d_ppc1 and d_ppc2 of Morris (2008) only under pre_post_to_smd = 'bonett'", {
  x <- paste(.int_src("R", "main_convert_df.R"), collapse = "\n")
  expect_false(grepl("`pool_sd = FALSE` is the \\eqn{d_{ppc1}}", x, fixed = TRUE))
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zA-22 and zA-31): the two sentences say "this is",
  # the formulas carry a console form, and they are read on the joined roxygen lines
  flat <- gsub("\\s+", " ", gsub("\n#'\\s?", " ", x))
  expect_true(grepl("Under `pre_post_to_smd = \"bonett\"`, this is the \\eqn{d_{ppc1}}{d_ppc1} of Morris (2008)", flat, fixed = TRUE))
  expect_true(grepl("Under `\"bonett\"`, this is the \\eqn{d_{ppc2}}{d_ppc2} of Morris (2008)", flat, fixed = TRUE))
})

test_that("H-C6-2 and H-C3-1 (jD-08, jD-10): the README and the Tutorial vignette describe what the calls return", {
  for (f in c("README.Rmd", "README.md")) {
    x <- .int_src(f)
    expect_false(any(grepl("every column the package recognises", x, fixed = TRUE)), info = f)
    expect_true(any(grepl("the columns that can estimate a Hedges' g, with a description of each", x, fixed = TRUE)),
                info = f)
  }
  x <- .int_src("vignettes", "Tutorial.Rmd")
  # "identify all types of input data": the natural sheet lists 10 of the 72 inputs that give an OR
  expect_true(any(grepl("see_input_data(measure = \"or\", type_of_measure = \"natural+converted\")", x, fixed = TRUE)))
  expect_false(any(grepl("type_of_measure = \"natural\",", x, fixed = TRUE)))
  n_all <- nrow(see_input_data(measure = "or", type_of_measure = "natural+converted", extension = "data.frame"))
  n_nat <- nrow(see_input_data(measure = "or", type_of_measure = "natural", extension = "data.frame"))
  expect_gt(n_all, n_nat)
})

test_that("guard (integration of C4 with C2): a user d without variance and without sizes is told both ways out", {
  # Golan et al. (2010), example 2 of the validation-set supplement: d 1.37 [1.37, 1.37], no group sizes.
  # The interval has zero width and is set to missing; the study's own SE or a usable interval gives the
  # estimate, as do the two group sizes (0222fd2 said both; the first corrected tree said only the sizes).
  d <- data.frame(study_id = "Golan", user_es_crude = 1.37, user_ci_lo_crude = 1.37, user_ci_up_crude = 1.37,
                  user_es_original_measure_crude = "d")
  s <- .int_sum(suppressWarnings(convert_df(d, measure = "d", verbose = FALSE)))
  g <- s$es_guidance_crude
  expect_true(is.na(s$es_crude))
  expect_match(g, "add 'n_exp' + 'n_nexp'", fixed = TRUE)
  expect_match(g, "or the standard error ('user_se_crude') or the interval ('user_ci_lo_crude' + 'user_ci_up_crude') the study reports",
               fixed = TRUE)
})
