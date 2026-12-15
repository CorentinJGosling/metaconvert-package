## The preparation of 2.0.3 for CRAN (audit/2026-12-08-v203-cran/PROMPT_PREPARATION.md, phase 1): the findings of the
## submission audit of 2.0.2 that change a behaviour or an exported function (tA-01, tB-03, tM-05) and the risk
## difference of see_input_data() (zA-60 of the documentation audit, option (a) of the maintainer, 2026-12-09), and the
## path compare_df(output = "xlsx") names for a full file path (the maintainer's request of 2026-12-10).
## Every block fails on the tree before them (audit/2026-12-08-v203-cran/prep/pre_tree, proof_pre.txt).

skip_on_cran()

.prep_numeric <- function(x) {
  x <- as.data.frame(x)
  unlist(x[setdiff(names(x)[vapply(x, is.numeric, logical(1))],
                   c("n_exp", "n_nexp", "n_sample", "n_cases", "n_controls"))])
}

test_that("tA-01: data_extraction_sheet() and see_input_data() replace an existing file only with overwrite = TRUE", {
  d <- tempfile("prep_")
  dir.create(d)
  old <- setwd(d)
  on.exit({ setwd(old); unlink(d, recursive = TRUE) }, add = TRUE)
  # the defaults write nothing
  expect_s3_class(data_extraction_sheet(measure = "md"), "data.frame")
  expect_s3_class(see_input_data(measure = "md"), "data.frame")
  expect_length(list.files(d), 0)
  for (fn in c("data_extraction_sheet", "see_input_data")) {
    f <- get(fn)
    nm <- paste0("sheet_", fn)
    path <- paste0(nm, ".csv")
    # a new file is written as before
    suppressMessages(f(measure = "md", name = nm, extension = ".csv"))
    expect_true(file.exists(path))
    writeLines("kept", path)
    expect_error(f(measure = "md", name = nm, extension = ".csv"),
                 paste0(fn, "(): the file '", path, "' already exists. Use overwrite = TRUE to replace it."),
                 fixed = TRUE)
    expect_identical(readLines(path), "kept")
    suppressMessages(f(measure = "md", name = nm, extension = ".csv", overwrite = TRUE))
    expect_false(identical(readLines(path), "kept"))
    suppressMessages(f(measure = "md", name = paste0(nm, "_x"), extension = ".xlsx"))
    expect_true(file.exists(paste0(nm, "_x.xlsx")))
    expect_error(f(measure = "md", name = paste0(nm, "_x"), extension = ".xlsx"), "already exists", fixed = TRUE)
  }
  expect_error(data_extraction_sheet(measure = "md", overwrite = NA), "'overwrite'", fixed = TRUE)
})

test_that("tA-01: compare_df(output = 'xlsx') replaces an existing file only with overwrite = TRUE", {
  p1 <- df.compare1[order(df.compare1$author), ]
  p2 <- df.compare2[order(df.compare2$year), ]
  f <- tempfile(fileext = ".xlsx")
  on.exit(unlink(f), add = TRUE)
  writeLines("kept", f)
  expect_error(compare_df(p1, p2, ordering_columns = c("author", "year"), output = "xlsx", file_name = f),
               paste0("compare_df(): the file '", f, "' already exists. Use overwrite = TRUE to replace it."),
               fixed = TRUE)
  expect_identical(readLines(f), "kept")
  suppressMessages(compare_df(p1, p2, ordering_columns = c("author", "year"), output = "xlsx", file_name = f,
                              overwrite = TRUE))
  expect_false(identical(suppressWarnings(readLines(f, n = 1)), "kept"))
  # the other outputs write nothing and ignore overwrite
  w <- suppressMessages(compare_df(p1, p2, ordering_columns = c("author", "year"), output = "wide", overwrite = TRUE))
  expect_equal(nrow(w), 8)
})

test_that("compare_df(output = 'xlsx') names a full path as given, and a relative one after the working directory", {
  # the maintainer's request of 2026-12-10: the message put getwd() before a full path
  p1 <- df.compare1[order(df.compare1$author), ]
  p2 <- df.compare2[order(df.compare2$year), ]
  grab <- function(expr) {
    m <- character(0)
    withCallingHandlers(expr, message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") })
    m
  }
  f <- tempfile(fileext = ".xlsx")
  on.exit(unlink(f), add = TRUE)
  m <- grab(compare_df(p1, p2, ordering_columns = c("author", "year"), output = "xlsx", file_name = f))
  expect_true(file.exists(f))
  expect_true(paste0("File generated at '", f, "'\n") %in% m)
  expect_false(any(grepl(getwd(), m, fixed = TRUE)))
  # a relative name is shown after the working directory, where the file is written
  d <- tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  old <- setwd(d)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  m <- grab(compare_df(p1, p2, ordering_columns = c("author", "year"), output = "xlsx", file_name = "cmp"))
  expect_true(file.exists(file.path(d, "cmp.xlsx")))
  expect_true(paste0("File generated at '", getwd(), "/cmp.xlsx'\n") %in% m)
  # the other forms of a full path are shown as given too
  for (p in c("/data/cmp.xlsx", "~/cmp.xlsx", "\\\\server\\share\\cmp.xlsx", "D:cmp.xlsx")) {
    expect_identical(.shown_path(p), p)
  }
  expect_identical(.shown_path("cmp.xlsx"), paste0(getwd(), "/cmp.xlsx"))
})

test_that("tB-03: a group larger than n_sample gives no estimate, and the warning names the values and the order", {
  # the call of the audit, written for es_from_pearson_r(pearson_r, sd_iv, n_sample) of 2.0.0
  expect_warning(r <- es_from_pearson_r(0.3, 10, 150), "'n_exp' = 150 beside 'n_sample' = 10", fixed = TRUE)
  expect_true(all(is.na(.prep_numeric(r))))
  expect_warning(es_from_pearson_r(0.3, 10, 150),
                 "order of the arguments in a call written by position: es_from_pearson_r(pearson_r, n_sample, n_exp, n_nexp, ...)",
                 fixed = TRUE)
  # a row of a vector: only that row is emptied, the other keeps its values
  expect_warning(v <- es_from_pearson_r(c(0.3, 0.3), n_sample = c(10, 100), n_exp = c(150, 40)), "row(s) 1 ",
                 fixed = TRUE)
  ok <- es_from_pearson_r(0.3, n_sample = 100, n_exp = 40)
  expect_true(all(is.na(.prep_numeric(v[1, ]))))
  expect_equal(.prep_numeric(v[2, ]), .prep_numeric(ok))
  expect_equal(ok$r_se, (1 - 0.3^2) / sqrt(99))
  # what stays: n_exp + n_nexp different from n_sample (a trial of several groups), a group equal to n_sample
  expect_no_warning(a <- es_from_pearson_r(0.3, n_sample = 100, n_exp = 40, n_nexp = 40))
  expect_equal(a$r_se, ok$r_se)
  expect_true(is.finite(a$d))
  expect_no_warning(b <- es_from_pearson_r(0.3, n_sample = 100, n_exp = 100))
  expect_true(is.finite(b$r_se))
  # the n_nexp side, and a route that calls another one names the row once, under its own name
  w <- character(0)
  z <- withCallingHandlers(es_from_fisher_z(0.3, n_sample = 10, n_nexp = 150),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_true(all(is.na(.prep_numeric(z))))
  expect_length(w, 1)
  expect_match(w, "^es_from_fisher_z\\(\\): .*'n_nexp' = 150 beside 'n_sample' = 10")
})

test_that("tB-03: no exported route gives an estimate computed on n_sample when a group is larger than it", {
  # the routes are found by their formals, with the values of the size sweep of test-input-guards.R: one group at 150
  # beside n_sample = 10 (the other group missing, then given), then n_sample = 12. No output may move with n_sample;
  # the routes of the rule give nothing and say so once, under their own name, and no other route says it
  src <- readLines(test_path("test-input-guards.R"))
  i0 <- max(grep("^  V <- list\\($", src))
  i1 <- grep("^  \\)$", src); i1 <- i1[i1 > i0][1]
  V <- eval(parse(text = paste(src[i0:i1], collapse = "\n"))[[1]][[3]])
  # the routes that computed an estimate on n_sample in that case (audit/2026-12-08-v203-cran/prep/10_tb03_sweep.R),
  # and es_from_or(), which hands its sizes to es_from_or_se()
  rule <- c("es_from_pearson_r", "es_from_fisher_z", "es_from_spearman_rho", "es_from_linreg_t",
            "es_from_linreg_b_se", "es_from_linreg_b_ci", "es_from_linreg_b_pval", "es_from_or_se", "es_from_or_ci",
            "es_from_or_pval", "es_from_or", "es_from_logreg_t", "es_from_user_crude", "es_from_user_adj")
  routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports("metaConvert"), value = TRUE))
  q <- function(fn, a) {
    w <- character(0)
    r <- withCallingHandlers(suppressMessages(try(do.call(fn, a), silent = TRUE)),
                             warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    list(r = r, w = grep("a group cannot be larger than the whole sample", w, value = TRUE, fixed = TRUE))
  }
  same <- function(x, y) (is.na(x) && is.na(y)) || (!is.na(x) && !is.na(y) && isTRUE(all.equal(x, y)))
  n_routes <- 0L
  seen <- character(0)
  for (fn in routes) {
    fm <- names(formals(getExportedValue("metaConvert", fn)))
    if (!("n_sample" %in% fm) || !any(c("n_exp", "n_nexp") %in% fm)) next
    n_routes <- n_routes + 1L
    a <- V[intersect(names(V), fm)]
    for (s in intersect(c("n_exp", "n_nexp"), fm)) {
      for (other in c(TRUE, FALSE)) {
        b <- a; b[[s]] <- 150; b$n_sample <- 10
        if (!other) b[setdiff(intersect(c("n_exp", "n_nexp"), fm), s)] <- NULL
        b12 <- b; b12$n_sample <- 12
        e10 <- q(fn, b); e12 <- q(fn, b12)
        if (inherits(e10$r, "try-error") || inherits(e12$r, "try-error")) next
        lab <- paste0(fn, " [", s, " = 150, n_sample = 10, other group ", if (other) "given" else "missing", "]")
        x10 <- .prep_numeric(e10$r); x12 <- .prep_numeric(e12$r)
        moved <- names(x10)[!mapply(same, x10, x12[names(x10)])]
        expect_identical(moved, character(0), label = paste(lab, "moves with n_sample"))
        if (fn %in% rule) {
          seen <- union(seen, fn)
          expect_true(all(is.na(x10)), label = paste(lab, "gives no estimate"))
          expect_length(e10$w, 1)
          expect_true(startsWith(e10$w[1], paste0(fn, "(): ")), label = paste(lab, "names the route called"))
        } else {
          expect_length(e10$w, 0)
        }
      }
    }
  }
  expect_setequal(seen, rule)
  expect_gte(n_routes, 30L)   # 34 routes take n_sample and a group size (2026-12-09)
})

test_that("tB-03: convert_df() keeps its reading under correct_inputs = TRUE, and under FALSE the row gives no estimate", {
  d <- data.frame(study_id = c("a", "b"), pearson_r = c(0.3, 0.3), n_sample = c(10, 100), n_exp = c(150, 40))
  s_t <- suppressMessages(suppressWarnings(summary(convert_df(d, measure = "r", verbose = FALSE))))
  s_f <- suppressMessages(suppressWarnings(summary(convert_df(d, measure = "r", correct_inputs = FALSE,
                                                                 verbose = FALSE))))
  # under TRUE the input checks set both sizes to missing first; under FALSE the route refuses the row
  expect_true(is.na(s_t$es_crude[1]))
  expect_true(is.na(s_f$es_crude[1]))
  expect_equal(s_f$es_crude[2], s_t$es_crude[2])
  expect_true(is.finite(s_f$es_crude[2]))
  # a value entered by the user: no estimate, a reason in the record, and the guidance says it
  u <- data.frame(study_id = "u", user_es_crude = 0.5, user_se_crude = 0.2, user_es_original_measure_crude = "d",
                  n_sample = 10, n_exp = 150)
  o <- suppressWarnings(convert_df(u, measure = "g", correct_inputs = FALSE, verbose = FALSE))
  rec <- attr(o, "user_no_se")
  expect_identical(rec$reason, "arm_above_total")
  expect_false(rec$estimate)
  g <- suppressMessages(suppressWarnings(summary(o, guidance = TRUE)))
  expect_true(is.na(g$es_crude))
  expect_match(g$es_guidance_crude, "'n_exp' = 150 is larger than 'n_sample' = 10", fixed = TRUE)
})

test_that("tM-05: es_from_chisq() has no internal arguments, and gives what it gave", {
  expect_identical(names(formals(es_from_chisq)),
                   c("chisq", "n_sample", "n_cases", "n_exp", "yates_chisq", "reverse_chisq", "n_nexp", "n_controls"))
  e <- es_from_chisq(chisq = 4.21, n_sample = 78, n_cases = 51, n_exp = 50)
  expect_equal(e$logor, 1.045969, tolerance = 1e-6)
  expect_equal(e$logor_se, 0.496797, tolerance = 1e-6)
  expect_identical(e$info_used, "chisq")
  # the fallback without margins still names the route the user called, and its info_used
  m <- character(0)
  p <- withCallingHandlers(es_from_chisq_pval(chisq_pval = 0.2, n_sample = 42),
                           message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") },
                           warning = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("^es_from_chisq_pval\\(\\): the 2x2 table could not be reconstructed", m)))
  expect_identical(p$info_used, "chisq_pval")
  expect_true(is.finite(p$r))
})

test_that("zA-60: see_input_data(measure = 'rd') gives the table of 'nnt', and the message no longer refuses it", {
  for (tm in c("natural", "natural+converted")) {
    expect_identical(see_input_data(measure = "rd", type_of_measure = tm),
                     see_input_data(measure = "nnt", type_of_measure = tm))
  }
  expect_true("rd" %in% eval(formals(see_input_data)$measure))
  msg <- tryCatch(see_input_data(measure = "dw"), error = function(e) conditionMessage(e))
  expect_false(grepl("risk difference", msg, fixed = TRUE))
  expect_match(msg, "\"rd\"", fixed = TRUE)
})
