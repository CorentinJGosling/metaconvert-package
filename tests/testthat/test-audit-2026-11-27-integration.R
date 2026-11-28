skip_on_cran()

# The seventh correction round of the broad audit (constats b of the verification of 2026-11-27), main session:
# interface I-J1 (the sizes a route read) and NEWS (bH-01, bH-02).

test_that("I-J1: .n_sample_fill_routes() names exactly the routes whose body completes a group from n_sample", {
  ns <- asNamespace("metaConvert")
  fs <- ls(ns, pattern = "^es_from_")
  body_txt <- function(f) paste(deparse(get(f, ns)), collapse = "\n")
  direct <- fs[vapply(fs, function(f) {
    t <- body_txt(f)
    grepl(".fill_one_arm(", t, fixed = TRUE) && !grepl("min_arm = NULL", t, fixed = TRUE)
  }, logical(1))]
  # the info_used each of these routes writes on its rows
  info_of <- function(f) {
    m <- regmatches(body_txt(f), regexpr("info_used <- \"[a-z0-9_]+\"", body_txt(f)))
    sub("^info_used <- \"([a-z0-9_]+)\"$", "\\1", m)
  }
  found <- unname(vapply(direct, function(f) { i <- info_of(f); if (length(i)) i[1] else f }, character(1)))
  expect_setequal(found, metaConvert:::.n_sample_fill_routes())
  # and each route of the list does complete a group: one group and n_sample give the md of both groups
  a <- es_from_means_se(mean_exp = 12, mean_nexp = 10, mean_se_exp = 0.5, mean_se_nexp = 0.6,
                        n_exp = 30, n_sample = 70)
  b <- es_from_means_se(mean_exp = 12, mean_nexp = 10, mean_se_exp = 0.5, mean_se_nexp = 0.6,
                        n_exp = 30, n_nexp = 40)
  expect_equal(a$d, b$d)
  sz <- metaConvert:::.route_read_sizes(c("means_se", "means_sd", "means_se", "means_ci"),
                                        n_exp = c(30, 30, 30, 30), n_nexp = NA, n_sample = c(70, 70, 31, 70))
  expect_equal(sz$n_nexp, c(40, NA, NA, NA))
  expect_equal(sz$n_exp, c(30, 30, 30, 30))
})

.i7_f <- function(d, m, ...) {
  utils::capture.output(s <- suppressWarnings(summary(convert_df(d, measure = m, verbose = FALSE, ...), flags = TRUE)))
  paste(c(s$flags_crude, s$flags), collapse = "; ")
}
.i7_msgs <- function(f) unlist(strsplit(f, "; ", fixed = TRUE))
.i7_news <- function() {
  p <- file.path(getNamespaceInfo(asNamespace("metaConvert"), "path"), "NEWS.md")
  if (!file.exists(p)) skip("NEWS.md not available")
  paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}

test_that("bH-01: NEWS says that a mean change off its pre/post means is flagged under morris_dz, the only standardizer it is", {
  news <- .i7_news()
  expect_true(grepl(paste0("Under `pre_post_to_smd = \"morris_dz\"` (a change standardized by the SD of the change), a ",
                           "change estimate is brought to the SD of the scores"), news, fixed = TRUE))
  expect_true(grepl("and a mean change that is not the difference of its pre/post means is flagged", news, fixed = TRUE))
  expect_false(grepl("A change estimate standardized by the SD of the change is brought", news, fixed = TRUE))
  # the code: a change of 16 for a difference of means of 58 - 50 = 8 is named under morris_dz only, under d, g, r, or
  d <- data.frame(study_id = "c", n_exp = 120, n_nexp = 120, mean_pre_exp = 50, mean_pre_sd_exp = 10.2, mean_exp = 58,
                  mean_sd_exp = 10.6, mean_pre_nexp = 50.3, mean_pre_sd_nexp = 10.1, mean_nexp = 52.1,
                  mean_sd_nexp = 10.4, mean_change_exp = 16, mean_change_sd_exp = 12.8, mean_change_nexp = 1.8,
                  mean_change_sd_nexp = 6.5)
  for (m in c("d", "g", "r", "or")) {
    expect_match(.i7_f(d, m, pre_post_to_smd = "morris_dz"),
                 "Mean change differs from the pre/post means: 16 against 8 (exposed group)", fixed = TRUE)
    for (st in c("bonett", "cooper", "morris_dav", "morris_drm")) {
      expect_false(grepl("Mean change differs", .i7_f(d, m, pre_post_to_smd = st), fixed = TRUE))
    }
  }
})

test_that("bH-02: NEWS names the checks of range and overlap, which never oppose a binary and a continuous method", {
  news <- .i7_news()
  expect_false(grepl("the checks of dispersion, range and overlap", news, fixed = TRUE))
  expect_true(grepl(paste0("Within one row, the checks of range and overlap between methods that estimate the same ",
                           "thing do not compare a binary method with a continuous one"), news, fixed = TRUE))
  base <- data.frame(study_id = "b", n_exp = 100, n_nexp = 100, mean_exp = 55, mean_sd_exp = 10, mean_nexp = 50,
                     mean_sd_nexp = 10, n_cases_exp = 71, n_controls_exp = 29, n_cases_nexp = 20, n_controls_nexp = 80)
  rc <- "Low CI overlap|Zero CI overlap|Large min-max difference"
  # a row of one plan whose two ends are continuous (the 2x2 between them): the ends are compared, the 2x2 is not
  m1 <- grep(rc, .i7_msgs(.i7_f(transform(base, student_t = 1.3 / sqrt(2 / 100)), "d")), value = TRUE)
  expect_true(any(grepl("min: means_sd, max: student_t", m1, fixed = TRUE)))
  # a row split by data type (endpoint means against the 2x2: d 0.5 and 1.258), and a row of two plans: nothing
  for (d in list(base, transform(base, mean_pre_exp = 50, mean_pre_sd_exp = 10, mean_pre_nexp = 50,
                                 mean_pre_sd_nexp = 10))) {
    for (m in c("d", "or")) {
      mm <- grep(rc, .i7_msgs(.i7_f(d, m)), value = TRUE)
      expect_false(any(grepl("2x2", mm, fixed = TRUE) & grepl("means_sd", mm, fixed = TRUE)))
    }
  }
  for (m in c("d", "or")) expect_length(grep(rc, .i7_msgs(.i7_f(base, m)), value = TRUE), 0L)
})

test_that("bE-01, bF-06: NEWS says the two changes of pool_arms(), and the code does what it says", {
  news <- .i7_news()
  expect_true(grepl("gives another size of the shared arm or, with pooling, reads another one", news, fixed = TRUE))
  # re-pinned in the eighth round (aE-04): the sentence says the rule as the code holds it, an SE beside an interval
  # without an SD included
  expect_true(grepl(paste0("`pool_arms(method = \"pool\")` pools arms that give different kinds of dispersion for one ",
                           "mean (an SD, an SE or a confidence interval) when every arm gives one"), news, fixed = TRUE))
  # bF-06: arm A SD 5 (n 40), arm B SE 6 / sqrt(20) (n 20), control SD 5.5 (n 50); by hand (Cochrane) n 60, mean 11,
  # SD sqrt((39 x 25 + 19 x 36 + 40 x 20 / 60 x 9) / 59), md 5, SE sqrt(SD^2 / 60 + 5.5^2 / 50)
  s_ab <- sqrt((39 * 25 + 19 * 36 + (40 * 20 / 60) * 3^2) / 59)
  d <- data.frame(study_id = "T", pool_side = "exp", n_exp = c(40, 20), n_nexp = 50, mean_exp = c(12, 9), mean_nexp = 6,
                  mean_sd_exp = c(5, NA), mean_se_exp = c(NA, 6 / sqrt(20)), mean_sd_nexp = 5.5)
  p <- suppressWarnings(pool_arms(d, study_id = "study_id", pool_side = "pool_side"))
  utils::capture.output(s <- suppressWarnings(summary(convert_df(p, measure = "md", verbose = FALSE))))
  expect_equal(s$es_crude, 5, tolerance = 1e-10)
  expect_equal(s$se_crude, sqrt(s_ab^2 / 60 + 5.5^2 / 50), tolerance = 1e-8)
  # bE-01: arms 25 / 25 kept and 30 marked, n_sample 120 on every row, the control left empty: no estimate, named
  e <- data.frame(study_id = "S", ps = "exp", n_exp = c(25, 25, 30), n_nexp = NA, n_sample = 120,
                  mean_exp = c(12, 14, 13), mean_sd_exp = c(3, 4, 5), mean_nexp = 10, mean_sd_nexp = 3.5,
                  discard = c(NA, NA, "yes"))
  w <- character(0)
  p2 <- withCallingHandlers(pool_arms(e, "study_id", "ps"),
                            warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_true(all(is.na(p2$n_nexp[is.na(p2$discard)])))
  expect_true(any(grepl("marked in 'discard'", w, fixed = TRUE)))
})

test_that("bD-01: a row that reports an SE in every cell and an SD in one is read with its SEs, as its route reads it", {
  # mean changes: the SE route reads SE x sqrt(n) in both groups; by hand (cooper, r 0.8) the two standardizations are
  # (10 / (0.37 sqrt 30) - 1 / (1.46 sqrt 30)) sqrt(0.4) and 9 / sqrt((0.37^2 + 1.46^2) x 30 / 2) sqrt(0.4)
  v_own <- (10 / (0.37 * sqrt(30)) - 1 / (1.46 * sqrt(30))) * sqrt(0.4)
  v_pool <- 9 / sqrt((0.37^2 + 1.46^2) * 30 / 2) * sqrt(0.4)
  d <- data.frame(n_exp = 30, n_nexp = 30, mean_change_exp = 10, mean_change_nexp = 1,
                  mean_change_sd_exp = 2.0, mean_change_se_exp = 0.37, mean_change_se_nexp = 1.46)
  f <- .i7_f(d, "d")
  expect_match(f, sprintf("d = %.2f with each arm standardized by its own SD (pool_sd = FALSE, from mean_change_se), %.3f",
                          v_own, v_pool), fixed = TRUE)
  # pre/post means: four SEs and a baseline SD of 5.0 in the exposed group; the note is the one of the same row without
  # the SD (the SE route reads 0.95 sqrt 30 there)
  pp <- data.frame(n_exp = 30, n_nexp = 30, mean_pre_exp = 50, mean_exp = 60, mean_pre_nexp = 50, mean_nexp = 51,
                   mean_pre_sd_exp = c(5.0, NA), mean_pre_se_exp = 0.95, mean_se_exp = 1.10,
                   mean_pre_se_nexp = 2.19, mean_se_nexp = 2.37)
  s <- summary(convert_df(pp, measure = "d", verbose = FALSE), flags = TRUE)
  m <- regmatches(s$flags_crude, regexpr("Standardizations disagree[^;]*", s$flags_crude))
  expect_length(m, 2L)
  expect_identical(m[1], m[2])
})
