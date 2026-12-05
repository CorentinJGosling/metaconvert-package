## Fourth correction round of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/fix4), corrector N4:
## pool_arms(). One block per finding of the verification of the third round (verif3/RAPPORT.md, ids "e"):
## eE-01 (a size entered outranks a size read from n_sample, whatever the order of the rows), eE-04 (the
## maintainer's "yes, under condition" of 2026-11-24: no size is read from n_sample in a study where a row
## gives both group sizes beside another n_sample), eE-02 (a study with one row to pool or split is passed
## through as entered), eE-03 (the page, the warning and the comments no longer say "as convert_df() reads
## it"), Q-M4-2 under pool (a group of 1 read from n_sample is named) and Q-N4-2 (the maintainer's answer B
## of 2026-11-25, added by the main session: a study with one row is returned before any reading). Every
## block fails on verif3/tree_fix3 (fix4/N4/proof_pre.txt, fix4/integration/qn42/proof_pre.txt). The expected values are computed here without pool_arms():
## the Cochrane composite of Table 6.5.a by hand, Hedges' g with the exact J and Borenstein's variance by
## hand, and metafor::escalc("SMD") for the card of eE-01.
skip_on_cran()

.n4_q <- function(expr) suppressMessages(suppressWarnings(expr))
.n4_warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
# the estimates only: no flags nor guidance, which these blocks do not read
.n4_sum <- function(x, measure = "g") {
  .n4_q(summary(.n4_q(convert_df(x, measure = measure, verbose = FALSE)), flags = FALSE, guidance = FALSE))
}
.n4_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
# Hedges' g and its SE from two arms with the pooled SD (Borenstein's variance), by hand
.n4_g <- function(m1, s1, n1, m2, s2, n2) {
  df <- n1 + n2 - 2
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / df)
  d <- (m1 - m2) / sp
  c(g = .n4_J(df) * d, se = .n4_J(df) * sqrt(1 / n1 + 1 / n2 + d^2 / (2 * (n1 + n2))))
}
# the Cochrane composite of two arms (Handbook Table 6.5.a), by hand
.n4_comp <- function(n1, m1, s1, n2, m2, s2) {
  N <- n1 + n2; M <- (n1 * m1 + n2 * m2) / N
  c(n = N, m = M, s = sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2 + n1 * n2 / N * (m1 - m2)^2) / (N - 1)))
}
# a three-arm trial: two experimental arms (20, mean 12, SD 3; 25, mean 14, SD 4) and one shared control (40, mean
# 10, SD 3.5), whose total is 85
.n4_trial <- function(...) {
  d <- data.frame(study_id = "S", ps = "exp", mean_exp = c(12, 14), mean_sd_exp = c(3, 4), mean_nexp = 10,
                  mean_sd_nexp = 3.5)
  extra <- list(...)
  for (nm in names(extra)) d[[nm]] <- extra[[nm]]
  d
}

test_that("eE-01: a size of the shared arm entered on a row outranks a size read from n_sample, in either order", {
  cp <- .n4_comp(20, 12, 3, 25, 14, 4)
  ref <- .n4_g(cp[["m"]], cp[["s"]], 45, 10, 3.5, 40)
  e <- metafor::escalc("SMD", m1i = cp[["m"]], sd1i = cp[["s"]], n1i = 45, m2i = 10, sd2i = 3.5, n2i = 40)
  expect_equal(ref[["g"]], as.numeric(e$yi), tolerance = 1e-10)
  expect_equal(unname(ref), c(0.855759, 0.225117), tolerance = 1e-6)
  # the card: the control's size (40) entered on row 2 only, n_sample = 85 (the trial's total) on both rows
  d <- .n4_trial(n_exp = c(20, 25), n_nexp = c(NA, 40), n_sample = c(85, 85))
  for (dd in list(d, d[2:1, ])) {
    r <- .n4_warns(pool_arms(dd, "study_id", "ps", method = "pool"))
    expect_equal(c(r$value$n_exp, r$value$n_nexp, r$value$n_sample), c(45, 40, 85))
    s <- .n4_sum(r$value)
    expect_equal(c(s$es_crude, s$se_crude), unname(ref), tolerance = 1e-10)
    # no value read from n_sample is shown as given, and the row not read is named with its cause
    expect_false(any(grepl("(65, 40)", r$w, fixed = TRUE) | grepl("(40, 65)", r$w, fixed = TRUE)))
    expect_true(any(grepl("gives the two group sizes (25 and 40) beside 'n_sample' = 85", r$w, fixed = TRUE) &
                      grepl("is not read as 'n_sample' minus the other group", r$w, fixed = TRUE) &
                      grepl("takes the size of the shared arm from the rows that enter it", r$w, fixed = TRUE)))
  }
  # split: row 1 does not receive 85 - 20 = 65, it keeps no size of the shared arm and no estimate, and says so
  rs <- .n4_warns(pool_arms(d, "study_id", "ps", method = "split"))
  expect_equal(rs$value$n_nexp, c(NA, 20))
  ss <- .n4_sum(rs$value)
  expect_true(is.na(ss$es_crude[1]))
  expect_equal(c(ss$es_crude[2], ss$se_crude[2]), unname(.n4_g(14, 4, 25, 10, 3.5, 20)), tolerance = 1e-10)
  expect_true(any(grepl("the size left empty in 'n_nexp' on row 1 is not read", rs$w, fixed = TRUE) &
                    grepl("'n_sample' was set to NA on row 1", rs$w, fixed = TRUE)))
  expect_false(any(grepl("(65, 40)", rs$w, fixed = TRUE)))
  # the row that enters 40 gives no n_sample: 85 - 20 = 65 is then refused by the size entered alone
  d2 <- .n4_trial(n_exp = c(20, 25), n_nexp = c(NA, 40), n_sample = c(85, NA))
  for (dd in list(d2, d2[2:1, ])) {
    r <- .n4_warns(pool_arms(dd, "study_id", "ps", method = "pool"))
    expect_equal(r$value$n_nexp, 40)
    expect_equal(.n4_sum(r$value)$es_crude, ref[["g"]], tolerance = 1e-10)
    expect_true(any(grepl("would give the shared arm 65 on row", r$w, fixed = TRUE) &
                      grepl("a size read from 'n_sample' is used only when it equals every size of that arm entered",
                            r$w, fixed = TRUE)))
  }
  r2s <- .n4_q(pool_arms(d2, "study_id", "ps", method = "split"))
  expect_equal(r2s$n_nexp, c(NA, 20))
  # the neighbours of the size read on row 1 (n_sample 55, 60, 65 minus 20): only the one equal to the 40
  # entered is read
  for (n1 in c(55, 60, 65)) {
    dn <- .n4_trial(n_exp = c(20, 25), n_nexp = c(NA, 40), n_sample = c(n1, NA))
    expect_equal(.n4_q(pool_arms(dn, "study_id", "ps", method = "split"))$n_nexp, if (n1 == 60) c(20, 20) else c(NA, 20))
  }
  # the neighbour that agrees (60 - 20 = 40 beside the 40 entered): read, under both methods
  d3 <- .n4_trial(n_exp = c(20, 25), n_nexp = c(NA, 40), n_sample = c(60, NA))
  r3 <- .n4_warns(pool_arms(d3, "study_id", "ps", method = "split"))
  expect_equal(r3$value$n_nexp, c(20, 20))
  expect_equal(.n4_sum(r3$value)$es_crude, c(.n4_g(12, 3, 20, 10, 3.5, 20)[["g"]], .n4_g(14, 4, 25, 10, 3.5, 20)[["g"]]),
               tolerance = 1e-10)
  expect_false(any(grepl("not read as 'n_sample'", r3$w, fixed = TRUE)))
  expect_equal(.n4_sum(.n4_q(pool_arms(d3, "study_id", "ps", method = "pool")))$es_crude, ref[["g"]], tolerance = 1e-10)
  # two rows that read different sizes of the shared arm, nothing entered: the pooled row cannot take one of them
  # (the first would depend on the order), the split divides each row's own and says where each comes from
  d4 <- .n4_trial(n_exp = c(20, 25), n_sample = c(60, 70))
  for (dd in list(d4, d4[2:1, ])) {
    r <- .n4_warns(pool_arms(dd, "study_id", "ps", method = "pool"))
    expect_true(is.null(r$value$n_nexp) || is.na(r$value$n_nexp))
    expect_true(is.na(.n4_sum(r$value)$es_crude))
    expect_true(any(grepl("different sizes", r$w, fixed = TRUE) & grepl("none of them is used", r$w, fixed = TRUE)))
  }
  r4s <- .n4_warns(pool_arms(d4, "study_id", "ps", method = "split"))
  expect_equal(r4s$value$n_nexp, c(20, 22))
  expect_true(any(grepl("(40 read from 'n_sample' on row 1, 45 read from 'n_sample' on row 2)", r4s$w, fixed = TRUE)))
  # a row of a split that leaves the shared size empty while another row gives it only through its n_sample
  d5 <- .n4_trial(n_exp = c(20, 25), n_sample = c(60, NA))
  r5 <- .n4_warns(pool_arms(d5, "study_id", "ps", method = "split"))
  expect_true(any(grepl("row 2 leaves 'n_nexp' of the shared arm empty while row 1 gives it through its 'n_sample'",
                        r5$w, fixed = TRUE)))
})

test_that("eE-04: no group size is read from n_sample in a study where a row gives both sizes beside another n_sample", {
  cp <- .n4_comp(20, 12, 3, 25, 14, 4)
  # the card: n_exp left blank on row 2, n_nexp 40 and n_sample 85 on both rows: 85 - 40 = 45 is two arms
  d <- .n4_trial(n_exp = c(20, NA), n_nexp = 40, n_sample = 85)
  rp <- .n4_warns(pool_arms(d, "study_id", "ps", method = "pool"))
  expect_true(is.na(rp$value$n_exp))
  expect_true(is.na(.n4_sum(rp$value)$es_crude))
  expect_true(any(grepl("cannot be pooled and were set to NA", rp$w, fixed = TRUE) &
                    grepl("n_exp", rp$w, fixed = TRUE)))
  expect_true(any(grepl("row 1 gives the two group sizes (20 and 40) beside 'n_sample' = 85", rp$w, fixed = TRUE) &
                    grepl("the size left empty in 'n_exp' on row 2 is not read", rp$w, fixed = TRUE)))
  rs <- .n4_warns(pool_arms(d, "study_id", "ps", method = "split"))
  expect_equal(rs$value$n_exp, c(20, NA))
  ss <- .n4_sum(rs$value)
  expect_true(is.na(ss$es_crude[2]))
  expect_equal(ss$es_crude[1], .n4_g(12, 3, 20, 10, 3.5, 20)[["g"]], tolerance = 1e-10)
  # the neighbours of row 1's n_sample: 59 and 61 contradict 20 + 40, 60 does not and row 2 reads 65 - 40 = 25
  for (n1 in c(59, 60, 61)) {
    dn <- .n4_trial(n_exp = c(20, NA), n_nexp = 40, n_sample = c(n1, 65))
    p <- .n4_q(pool_arms(dn, "study_id", "ps", method = "pool"))
    if (n1 == 60) {
      expect_equal(p$n_exp, 45)
      expect_equal(.n4_sum(p)$es_crude, .n4_g(cp[["m"]], cp[["s"]], 45, 10, 3.5, 40)[["g"]], tolerance = 1e-10)
    } else expect_true(is.na(p$n_exp))
  }
  # the consistent variant keeps the reading of fB-04 (its card: g 0.490055 / 0.294732)
  dc <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, NA), n_nexp = 40, n_sample = c(60, 65),
                   cohen_d = c(0.5, 0.3))
  rc <- .n4_q(pool_arms(dc, "study_id", "ps", method = "split"))
  sc <- .n4_sum(rc)
  expect_equal(sc$es_crude, c(0.5 * .n4_J(38), 0.3 * .n4_J(43)), tolerance = 1e-10)
  expect_equal(sc$es_crude, c(0.490055, 0.294732), tolerance = 1e-6)
  expect_equal(sc$se_crude, .n4_J(c(38, 43)) * sqrt(1 / c(20, 25) + 1 / 20 + c(0.5, 0.3)^2 / (2 * c(40, 45))),
               tolerance = 1e-10)
  # a row whose two 2x2 cells give its size (5 + 15 = 20) contradicts n_sample the same way
  dx <- .n4_trial(n_cases_exp = c(5, NA), n_controls_exp = c(15, NA), n_nexp = 40, n_sample = 85)
  rx <- .n4_warns(pool_arms(dx, "study_id", "ps", method = "pool"))
  expect_true(is.null(rx$value$n_exp) || is.na(rx$value$n_exp))
  expect_true(is.na(.n4_sum(rx$value)$es_crude))
  expect_true(any(grepl("row 1 gives the two group sizes (20 and 40)", rx$w, fixed = TRUE)))
})

test_that("eE-02: a study with one row to pool or split is passed through as entered, with no size read from n_sample", {
  row <- data.frame(study_id = c("S", "T"), ps = c("exp", NA), n_exp = 20, n_sample = 50,
                    mean_exp = 12, mean_sd_exp = 3, mean_nexp = 10, mean_sd_nexp = 3.5)
  ref <- .n4_sum(row[, setdiff(names(row), "ps")])
  expect_true(all(is.na(ref$es_crude)))
  for (m in c("pool", "split")) {
    r <- .n4_warns(pool_arms(row, "study_id", "ps", method = m))
    expect_true(is.null(r$value$n_nexp) || all(is.na(r$value$n_nexp)))
    expect_true(is.na(.n4_sum(r$value)$es_crude[1]))
    expect_true(any(grepl("Passing through unchanged", r$w, fixed = TRUE)))
  }
  # (a size of 0 on such a row: see the block Q-N4-2, which re-pins what this block said of it)
})

test_that("Q-N4-2: a study with one row to pool or split is returned as entered, before any reading", {
  # the maintainer's answer B of 2026-11-25: the row of the question (n_exp 0, n_nexp 30, n_sample 50), and one-row
  # studies with a negative SD, an infinite value, an SD of 0 beside a person-time below 0
  d0 <- data.frame(study_id = "S", ps = "exp", n_exp = 0, n_nexp = 30, n_sample = 50,
                   mean_exp = 12, mean_sd_exp = 3, mean_nexp = 10, mean_sd_nexp = 3.5)
  rows <- list(d0,
               transform(d0, n_exp = 20, mean_sd_exp = -3),
               transform(d0, n_exp = 20, mean_exp = Inf),
               transform(d0, n_exp = 20, mean_sd_nexp = 0, time_exp = -1))
  for (m in c("pool", "split")) {
    for (d in rows) {
      r <- .n4_warns(pool_arms(d, "study_id", "ps", method = m))
      keep <- setdiff(names(d), "ps")
      expect_setequal(names(r$value), keep)
      expect_equal(r$value[keep], d[keep], ignore_attr = TRUE)
      # the one-row note is the only warning: pool_arms() reads and names nothing on such a row
      expect_equal(length(r$w), 1L)
      expect_true(grepl("has only 1 row with pool_side = 'exp'. Passing through unchanged.", r$w[1], fixed = TRUE))
    }
  }
  # the input checks of convert_df() name the cell, set it to missing under correct_inputs = TRUE and keep it under
  # FALSE
  v0 <- .n4_q(pool_arms(d0, "study_id", "ps", method = "pool"))
  for (ci in c(TRUE, FALSE)) {
    res <- .n4_q(convert_df(v0, measure = "g", correct_inputs = ci, verbose = FALSE))
    fl <- .n4_q(summary(res, flags = TRUE, guidance = FALSE))$flags_crude
    expect_true(grepl("[INVALID] Zero sample size: 'n_exp' = 0", fl, fixed = TRUE))
    if (ci) expect_true(is.na(attr(res, "raw_data")$n_exp)) else expect_equal(attr(res, "raw_data")$n_exp, 0)
  }
  # a study with two rows beside it is read as before: its size of 0 is read as missing and named, the one-row
  # study's is neither
  dE <- rbind(transform(d0[c(1, 1), ], n_exp = c(20, 0), n_nexp = 40, n_sample = NA),
              transform(d0, study_id = "T", n_sample = NA))
  for (m in c("pool", "split")) {
    r <- .n4_warns(pool_arms(dE, "study_id", "ps", method = m))
    expect_equal(r$value$n_exp[r$value$study_id == "T"], 0)
    expect_true(any(grepl(paste0("Sample sizes of 0 or fewer participants on the rows to ", m, ": 'n_exp' = 0 (row 2). "),
                          r$w, fixed = TRUE)))
    expect_false(any(grepl("(row 3)", r$w, fixed = TRUE)))
    expect_false(any(grepl("A study with one row to", r$w, fixed = TRUE)))
  }
})

test_that("eE-03: the page, the warning and the comments say what pool_arms() does, not that convert_df() reads every row so", {
  # the warning on a size of 0 read from n_sample
  do <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 0), n_nexp = 40, n_sample = c(60, 65), cohen_d = c(0.5, 0.3))
  w <- .n4_warns(pool_arms(do, "study_id", "ps", method = "split"))$w
  expect_true(any(grepl("is read as 'n_sample' minus the size of the other group ('n_exp' = 25 on row 2).", w, fixed = TRUE)))
  expect_false(any(grepl("as convert_df() reads the row", w, fixed = TRUE)))
  # the sources of the tree the package is loaded from (an installed package has none)
  root <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  f <- file.path(root, "R", "main_pool_arms.R")
  skip_if_not(file.exists(f), "no R sources in an installed package")
  src <- readLines(f, warn = FALSE)
  # code, comments and page: the claim on a row that gives n_sample is gone (the sentences that say a bar or
  # a value of 0 is read "as convert_df() reads it" are true and stay)
  all_txt <- gsub("#'?", " ", gsub("\\s+", " ", paste(src, collapse = " ")))
  all_txt <- gsub("\\s+", " ", all_txt)
  expect_false(grepl("as convert_df() reads the row", all_txt, fixed = TRUE))
  expect_false(grepl("size of one group is read as [convert_df()] reads it", all_txt, fixed = TRUE))
  rox <- gsub("\\s+", " ", paste(sub("^#' ?", "", grep("^#'", src, value = TRUE)), collapse = " "))
  expect_false(grepl("read as [convert_df()] reads it", rox, fixed = TRUE))
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): same rule, shorter wording
  expect_true(grepl(paste0("a group size left blank on a row that gives `n_sample` and the other group size ",
                           "is taken as `n_sample` minus that size."), rox, fixed = TRUE))
  expect_true(grepl(paste0("It is not done when the study shows that `n_sample` is the total of a trial with more than ",
                           "two arms (for example a row that gives both group sizes beside an `n_sample` that is not ",
                           "their sum)."), rox, fixed = TRUE))
})

test_that("Q-M4-2 (pool): a group of fewer than 2 participants read from n_sample is named before the pooling counts it", {
  # n_sample 41 beside a shared control of 40: row 1's arm is read as 1 participant
  d <- .n4_trial(n_nexp = 40, n_sample = c(41, 65))
  r <- .n4_warns(pool_arms(d, "study_id", "ps", method = "pool"))
  expect_true(any(grepl("gives a group of fewer than 2 participants on the rows to pool", r$w, fixed = TRUE) &
                    grepl("'n_exp' = 1 on row 1 of study 'S' ('n_sample' = 41 beside a group of 40)", r$w, fixed = TRUE)))
  # what the warning says is what is done: the composite of 1 + 25 against 40
  cp <- .n4_comp(1, 12, 3, 25, 14, 4)
  expect_equal(r$value$n_exp, 26)
  expect_equal(.n4_sum(r$value)$es_crude, .n4_g(cp[["m"]], cp[["s"]], 26, 10, 3.5, 40)[["g"]], tolerance = 1e-10)
  # the shared arm read as 1
  rs <- .n4_warns(pool_arms(.n4_trial(n_exp = c(20, 25), n_sample = c(21, NA)), "study_id", "ps", method = "pool"))
  expect_true(any(grepl("'n_nexp' = 1 on row 1 of study 'S'", rs$w, fixed = TRUE)))
  # the neighbour: a group of 2 is not named, and the split leaves the group of 1 to the input check of convert_df()
  r2 <- .n4_warns(pool_arms(.n4_trial(n_nexp = 40, n_sample = c(42, 65)), "study_id", "ps", method = "pool"))
  expect_false(any(grepl("fewer than 2 participants", r2$w, fixed = TRUE)))
  r1s <- .n4_warns(pool_arms(d, "study_id", "ps", method = "split"))
  expect_false(any(grepl("fewer than 2 participants", r1s$w, fixed = TRUE)))
})
