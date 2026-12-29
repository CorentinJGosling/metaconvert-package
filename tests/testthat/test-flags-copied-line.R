# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## A line copied from one outcome to another inside one study (flag_options$outcome_id), and a baseline mean
## and SD repeated together at the end point.

.cl_flags <- function(d, ..., measure = "g") {
  s <- as.data.frame(suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...)))))
  strsplit(s$flags_crude, "; ", fixed = TRUE)
}
.cl_hit <- function(d, id = "outcome", ...) {
  f <- .cl_flags(d, flag_options = c(list(outcome_id = id), list(...)))
  vapply(f, function(x) paste(grep("inside study", x, value = TRUE), collapse = " | "), character(1))
}
.cl_d <- data.frame(study_id = "study 1", outcome = c("composite score", "digit sequencing"), n_exp = 7, n_nexp = 7,
                    mean_exp = -0.69, mean_sd_exp = 1.36, mean_nexp = -1.4, mean_sd_nexp = 1.43)

test_that("the same means and SDs under two outcomes of one study are unusual once the outcome is named", {
  h <- .cl_hit(.cl_d)
  expect_true(all(startsWith(h, "[UNUSUAL] Identical endpoint summary statistics")))
  expect_match(h[1], "row 2 ('digit sequencing' for 'composite score')", fixed = TRUE)
  expect_match(h[2], "row 1 ('composite score' for 'digit sequencing')", fixed = TRUE)
  expect_match(h[1], "'mean_exp'=-0.69", fixed = TRUE)
  # the estimates do not move
  s0 <- suppressWarnings(suppressMessages(summary(convert_df(.cl_d, measure = "g", verbose = FALSE))))
  s1 <- suppressWarnings(suppressMessages(summary(convert_df(.cl_d, measure = "g", verbose = FALSE,
                                                             flag_options = list(outcome_id = "outcome")))))
  expect_identical(s0[, c("es_crude", "se_crude")], s1[, c("es_crude", "se_crude")])
})

test_that("without the option, or under one outcome label, it is silent", {
  expect_false(any(grepl("inside study", unlist(.cl_flags(.cl_d)))))
  # one result entered twice, a total and its only subscale under one label
  expect_true(all(.cl_hit(transform(.cl_d, outcome = "memory")) == ""))
  # a row without its label says nothing of its outcome
  expect_true(all(.cl_hit(transform(.cl_d, outcome = c("composite score", NA))) == ""))
  expect_true(all(.cl_hit(.cl_d, enable_cross_row = FALSE) == ""))
})

test_that("short numbers, and one number out of four that differs, are silent", {
  # two numbers with decimals out of four
  expect_true(all(.cl_hit(transform(.cl_d, mean_exp = 12, mean_nexp = 14)) == ""))
  expect_true(all(.cl_hit(transform(.cl_d, mean_exp = 12, mean_nexp = 14), templated_min_match = 2) != ""))
  expect_true(all(.cl_hit(transform(.cl_d, mean_sd_nexp = c(1.43, 1.44))) == ""))
  # four numbers with decimals, but two values only, or of one digit
  expect_true(all(.cl_hit(transform(.cl_d, mean_exp = 0.75, mean_sd_exp = 0.12, mean_nexp = 0.75, mean_sd_nexp = 0.12)) == ""))
  expect_true(all(.cl_hit(transform(.cl_d, mean_exp = 0.7, mean_sd_exp = 0.1, mean_nexp = 0.8, mean_sd_nexp = 0.2)) == ""))
})

test_that("several columns name the outcome, such as the outcome and the time point", {
  d <- transform(.cl_d, outcome = "memory", time = c("8 weeks", "6 months"))
  expect_true(all(.cl_hit(d) == ""))
  h <- .cl_hit(d, id = c("outcome", "time"))
  expect_match(h[1], "row 2 ('memory / 6 months' for 'memory / 8 weeks')", fixed = TRUE)
})

test_that("a baseline shared by two time points or two outcomes is not a copied line", {
  d <- transform(.cl_d, mean_pre_exp = 2.31, mean_pre_sd_exp = 1.12, mean_pre_nexp = 2.44, mean_pre_sd_nexp = 1.27,
                 mean_exp = c(1.52, 1.21), mean_nexp = c(2.12, 2.05))
  expect_true(all(.cl_hit(d) == ""))
  # the changes are read as the end points are
  e <- data.frame(study_id = "study 1", outcome = c("a", "b"), n_exp = 20, n_nexp = 20, mean_change_exp = 1.52,
                  mean_change_sd_exp = 2.13, mean_change_nexp = 0.41, mean_change_sd_nexp = 2.21)
  expect_true(all(grepl("Identical change summary statistics", .cl_hit(e))))
})

test_that("the check between two studies is unchanged", {
  d <- transform(.cl_d, study_id = c("study 1", "study 2"))
  f <- .cl_flags(d); g <- .cl_flags(d, flag_options = list(outcome_id = "outcome"))
  expect_identical(f, g)
  expect_true(all(vapply(f, function(x) any(grepl("Identical endpoint summary statistics shared with", x)), NA)))
})

test_that("a wrong outcome_id is said", {
  run <- function(...) suppressMessages(convert_df(.cl_d, measure = "g", verbose = FALSE, flag_options = list(...)))
  expect_warning(run(outcome_id = "Outcome"), "outcome_id.*absent from the data: 'Outcome'")
  expect_warning(run(outcome_id = 3), "outcome_id")
  expect_warning(suppressMessages(summary(convert_df(.cl_d, measure = "g", verbose = FALSE),
                                          flag_options = list(outcome_id = "outcome"))), "convert_df")
})

# ---- the baseline mean and SD repeated together at the end point ----
.cl_bl <- function(m, s, n = 20, m2 = 43.46, s2 = 9.82, both = FALSE) {
  d <- data.frame(study_id = "study 1", n_exp = n, n_nexp = n, mean_exp = m, mean_sd_exp = s, mean_pre_exp = m, mean_pre_sd_exp = s,
                  mean_nexp = m2, mean_sd_nexp = s2, mean_pre_nexp = if (both) m2 else m2 - 0.33, mean_pre_sd_nexp = if (both) s2 else s2 + 0.41)
  substr(grep("Baseline SD", .cl_flags(d)[[1]], value = TRUE), 1, 9)
}

test_that("a baseline SD repeated with its mean is unusual when chance does not explain it", {
  expect_identical(.cl_bl(47.51, 8.56), "[UNUSUAL]")
  expect_identical(.cl_bl(4.75, 1.23, m2 = 4.41, s2 = 1.42), "[UNUSUAL]")
  # the SD alone, as before
  d <- data.frame(study_id = "study 1", n_exp = 20, n_nexp = 20, mean_exp = 45.13, mean_sd_exp = 8.56, mean_pre_exp = 47.51,
                  mean_pre_sd_exp = 8.56, mean_nexp = 43.46, mean_sd_nexp = 9.82, mean_pre_nexp = 43.1, mean_pre_sd_nexp = 10.2)
  expect_identical(substr(grep("Baseline SD", .cl_flags(d)[[1]], value = TRUE), 1, 6), "[INFO]")
})

test_that("numbers too short for that keep the note", {
  # a temperature of 36.8 (0.4) in both groups, a questionnaire printed to one decimal in both groups
  expect_match(.cl_bl(36.8, 0.4, m2 = 36.9, s2 = 0.4, both = TRUE), "^\\[INFO\\]")
  expect_match(.cl_bl(4.7, 1.2, m2 = 4.4, s2 = 1.4, both = TRUE), "^\\[INFO\\]")
  # 4.75 (1.23) in groups of 200: the mean and the SD move less than their last decimal
  expect_match(.cl_bl(4.75, 1.23, n = 200, m2 = 4.41, s2 = 1.42), "^\\[INFO\\]")
})

test_that("an SD is read with the decimals of the SDs, and a mean with those of the means", {
  # a group that does not change, 2.60 (0.4), beside one that does: an SD of 0.4 often repeats, one of 0.41 seldom
  row <- function(s1, s2, m = 2.48) data.frame(
    study_id = "study 1", n_exp = 20, n_nexp = 20, mean_exp = m, mean_sd_exp = s1, mean_pre_exp = 2.5, mean_pre_sd_exp = s1,
    mean_nexp = 2.6, mean_sd_nexp = s2, mean_pre_nexp = 2.6, mean_pre_sd_nexp = s2)
  bl <- function(d) grep("Baseline SD", .cl_flags(d)[[1]], value = TRUE)
  expect_match(bl(row(0.4, 0.4)), "^\\[INFO\\]")
  expect_match(bl(row(0.41, 0.41)), "^\\[UNUSUAL\\]")
  # 0.40 is stored as 0.4, and the other SDs of the row say how it was printed
  expect_match(bl(row(0.4, 0.43)), "^\\[UNUSUAL\\]")
  # one group, whose mean changes: 12.3 repeats by chance in a group of 20, 12.34 does not
  one <- function(s) transform(row(s, 11.9), mean_exp = 45.13, mean_pre_exp = 47.51, mean_nexp = 43.46, mean_pre_nexp = 43.1, mean_pre_sd_nexp = 11.2)
  expect_match(bl(one(12.3)), "^\\[INFO\\] .*In a group of 20, an SD printed to 1 decimal can repeat by chance")
  expect_match(bl(one(12.34)), "^\\[UNUSUAL\\]")
})

test_that("the two levels of a repeated baseline are in the help and in NEWS.md, with rows that get them", {
  root <- Find(function(d) file.exists(file.path(d, "man", "summary.metaConvert.Rd")), c(testthat::test_path("..", ".."), system.file(package = "metaConvert")))
  skip_if(is.null(root), "no sources")
  rd <- gsub("\\\\s+", " ", paste(readLines(file.path(root, "man", "summary.metaConvert.Rd"), warn = FALSE), collapse = " "))
  expect_match(rd, "Baseline values repeated at the end point", fixed = TRUE)
  expect_match(rd, "A mean of 47.51 with an SD of 8.56, repeated in a group of 20, is flagged. A mean of 36.82 with an SD of 0.41 is only noted", fixed = TRUE)
  expect_identical(.cl_bl(47.51, 8.56), "[UNUSUAL]")
  expect_match(.cl_bl(36.82, 0.41), "^\\[INFO\\]")
  # a mean that repeats without its SD is silent
  d <- data.frame(study_id = "study 1", n_exp = 20, n_nexp = 20, mean_exp = 47.51, mean_sd_exp = 8.91, mean_pre_exp = 47.51, mean_pre_sd_exp = 8.56,
                  mean_nexp = 43.46, mean_sd_nexp = 9.82, mean_pre_nexp = 43.13, mean_pre_sd_nexp = 10.23)
  expect_length(grep("Baseline SD", .cl_flags(d)[[1]]), 0)
  news <- readLines(file.path(root, "NEWS.md"), warn = FALSE)
  expect_match(news[seq_len(grep("^# metaConvert 2.0.3", news) - 1L)], "baseline mean and SD repeated", all = FALSE)
})

test_that("correct rows whose group does not change are not called copies", {
  # everything printed to one decimal, then smaller SDs printed to one decimal beside means of two
  for (dg in 1:2) {
    set.seed(3)
    d <- do.call(rbind, lapply(1:250, function(k) {
      n <- sample(c(10, 25, 60, 150), 1)
      arm <- function() {
        b <- stats::rnorm(n); y <- 0.95 * b + sqrt(1 - 0.95^2) * stats::rnorm(n)
        round(c(mean(b), stats::sd(b), mean(y), stats::sd(y)) * c(1.3, 0.6)[dg] + c(10, 0, 10, 0), c(dg, 1, dg, 1))
      }
      e <- arm(); u <- arm()
      data.frame(study_id = paste("study", k), n_exp = n, n_nexp = n, mean_pre_exp = e[1], mean_pre_sd_exp = e[2], mean_exp = e[3],
                 mean_sd_exp = e[4], mean_pre_nexp = u[1], mean_pre_sd_nexp = u[2], mean_nexp = u[3], mean_sd_nexp = u[4])
    }))
    f <- .cl_flags(d, flag_options = list(enable_cross_row = FALSE))
    note <- vapply(f, function(x) any(grepl("^\\[INFO\\] Baseline SD repeated", x)), NA)
    high <- vapply(f, function(x) any(grepl("^\\[UNUSUAL\\] Baseline SD copied", x)), NA)
    expect_gt(sum(note), 20)
    expect_lte(sum(high), 2)
  }
})
