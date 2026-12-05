## Fifth correction round of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/fix5), corrector P4:
## pool_arms(). One block per finding of the verification of the fourth round (verif4/RAPPORT.md, ids "d"):
## dE-01 (pool_arms() stopped on an internal error of R when the conversion of the quantiles added columns to one
## study only), dE-02 and dE-04 (the maintainer's answers of 2026-11-26, both "yes": a refusal of eE-01 and a row
## marked in 'discard' show that n_sample is the total of the trial, so no size of the study is read from it),
## dE-03 (the warning of a refusal names the 2x2 cells that give a size, not a blank column) and dH-07 (Q-N4-2 on a
## study whose second row is marked in 'discard'). Every block fails on verif4/tree_fix4 (fix5/P4/proof_pre.txt). The
## expected values are computed here without pool_arms(): Luo's mean and Wan's SD of each arm by hand, the Cochrane
## composite of Table 6.5.a by hand, Hedges' g with the exact J and Borenstein's variance by hand, and
## metafor::escalc("SMD") for the composite of dE-01.
skip_on_cran()

.p4_q <- function(expr) suppressMessages(suppressWarnings(expr))
.p4_warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
# the estimates only: no flags nor guidance, which these blocks do not read (but dH-07's)
.p4_sum <- function(x, measure = "g") {
  .p4_q(summary(.p4_q(convert_df(x, measure = measure, verbose = FALSE)), flags = FALSE, guidance = FALSE))
}
.p4_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
# Hedges' g and its SE from two arms with the pooled SD (Borenstein's variance), by hand
.p4_g <- function(m1, s1, n1, m2, s2, n2) {
  df <- n1 + n2 - 2
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / df)
  d <- (m1 - m2) / sp
  c(g = .p4_J(df) * d, se = .p4_J(df) * sqrt(1 / n1 + 1 / n2 + d^2 / (2 * (n1 + n2))))
}
# the Cochrane composite of two arms (Handbook Table 6.5.a), by hand
.p4_comp <- function(n1, m1, s1, n2, m2, s2) {
  N <- n1 + n2; M <- (n1 * m1 + n2 * m2) / N
  c(n = N, m = M, s = sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2 + n1 * n2 / N * (m1 - m2)^2) / (N - 1)))
}
# a three-arm trial: arms 20 (mean 12, SD 3) and 25 (14, 4) against one shared control (40, mean 10, SD 3.5), whose
# total is 85; with the true sizes the pooled g is 0.855759 and the split ones 0.601368 / 1.037636
.p4_trial <- function(...) {
  d <- data.frame(study_id = "S", ps = "exp", mean_exp = c(12, 14), mean_sd_exp = c(3, 4), mean_nexp = 10,
                  mean_sd_nexp = 3.5)
  extra <- list(...)
  for (nm in names(extra)) d[[nm]] <- extra[[nm]]
  d
}
.p4_true <- function() {
  cp <- .p4_comp(20, 12, 3, 25, 14, 4)
  list(pool = .p4_g(cp[["m"]], cp[["s"]], 45, 10, 3.5, 40),
       split = rbind(.p4_g(12, 3, 20, 10, 3.5, 20), .p4_g(14, 4, 25, 10, 3.5, 20)))
}

test_that("dE-01: a study whose quartiles are converted sits beside a study that adds no column, and pool_arms() returns each study as alone", {
  # Luo's mean (w = 0.7 + 0.39 / n) and Wan's SD from the quartiles, Wan et al. (2014) Table 2 read at
  # Q = ceiling((n - 1) / 4) as the meta package does: n = 20 -> 1.260, n = 25 -> 1.274, n = 40 -> 1.303
  luo <- function(q1, m, q3, n) { w <- 0.7 + 0.39 / n; w * (q1 + q3) / 2 + (1 - w) * m }
  a1 <- c(luo(10, 12, 14, 20), 4 / 1.260); a2 <- c(luo(11, 13, 15, 25), 4 / 1.274); ct <- c(luo(9, 10, 11.5, 40), 2.5 / 1.303)
  cp <- .p4_comp(20, a1[1], a1[2], 25, a2[1], a2[2])
  ref_pool <- .p4_g(cp[["m"]], cp[["s"]], 45, ct[1], ct[2], 40)
  e <- metafor::escalc("SMD", m1i = cp[["m"]], sd1i = cp[["s"]], n1i = 45, m2i = ct[1], sd2i = ct[2], n2i = 40)
  expect_equal(ref_pool[["g"]], as.numeric(e$yi), tolerance = 1e-10)
  ref_split <- rbind(.p4_g(a1[1], a1[2], 20, ct[1], ct[2], 20), .p4_g(a2[1], a2[2], 25, ct[1], ct[2], 20))
  expect_equal(c(ref_pool[["g"]], ref_split[, "g"]), c(0.889355, 0.681042, 1.038595), tolerance = 1e-6)
  # the card of the finding: the quartile study Q (no mean or SD column in the sheet) beside a one-row study O
  q2 <- data.frame(study_id = "Q", ps = "exp", n_exp = c(20, 25), n_nexp = 40, q1_exp = c(10, 11), med_exp = c(12, 13),
                   q3_exp = c(14, 15), q1_nexp = 9, med_nexp = 10, q3_nexp = 11.5)
  one <- data.frame(study_id = "O", ps = "exp", n_exp = 30, n_nexp = 30, q1_exp = 10, med_exp = 12, q3_exp = 14,
                    q1_nexp = 9, med_nexp = 10, q3_nexp = 11.5)
  # a three-arm trial reported by its 2x2 counts (no quantile), and a study left with one row by 'discard'
  cnt <- data.frame(study_id = "C", ps = "exp", n_exp = c(20, 25), n_nexp = 40, n_cases_exp = c(5, 8),
                    n_controls_exp = c(15, 17), n_cases_nexp = 10, n_controls_nexp = 30)
  dsc <- transform(q2, study_id = "D", discard = c(FALSE, TRUE))
  fill <- function(...) {
    l <- list(...); cols <- unique(unlist(lapply(l, names)))
    do.call(rbind, lapply(l, function(d) { for (cc in setdiff(cols, names(d))) d[[cc]] <- NA; d[, cols] }))
  }
  sheets <- list(one = fill(q2, one), counts = fill(q2, cnt), discard = fill(q2, dsc))
  for (m in c("pool", "split")) {
    for (nm in names(sheets)) {
      d <- sheets[[nm]]
      r <- .p4_warns(pool_arms(d, "study_id", "ps", method = m))
      expect_s3_class(r$value, "data.frame")
      q <- r$value$study_id == "Q"
      expect_equal(sum(q), if (m == "pool") 1L else 2L)
      s <- .p4_sum(r$value)
      sq <- s$es_crude[s$study_id == "Q"]
      expect_equal(sq, if (m == "pool") ref_pool[["g"]] else unname(ref_split[, "g"]), tolerance = 1e-10)
      expect_equal(s$se_crude[s$study_id == "Q"], if (m == "pool") ref_pool[["se"]] else unname(ref_split[, "se"]),
                   tolerance = 1e-10)
      # the other studies come back as alone
      for (st in setdiff(unique(d$study_id), "Q")) {
        alone <- .p4_q(pool_arms(d[d$study_id == st, ], "study_id", "ps", method = m))
        got <- r$value[r$value$study_id == st, names(alone), drop = FALSE]
        expect_equal(got, alone, ignore_attr = TRUE)
      }
      # the one-row study is returned as entered (Q-N4-2), with the columns the conversion added left NA
      if (nm == "one") {
        o <- r$value[r$value$study_id == "O", ]
        keep <- setdiff(names(one), "ps")
        expect_equal(o[keep], one[keep], ignore_attr = TRUE)
        expect_true(all(is.na(o[c("mean_exp", "mean_sd_exp", "mean_nexp", "mean_sd_nexp")])))
      }
      if (nm == "counts") {
        sc <- s[s$study_id == "C", ]
        expect_equal(nrow(sc), if (m == "pool") 1L else 2L)
      }
    }
  }
  # the pooled odds ratio of the counts study, by hand: (13 / 32) / (10 / 30)
  sc <- .p4_sum(.p4_q(pool_arms(sheets$counts, "study_id", "ps", method = "pool")), "or")
  expect_equal(sc$es_crude[sc$study_id == "C"], (13 / 32) / (10 / 30), tolerance = 1e-10)
})

test_that("dE-02: a size of the shared arm refused because the study gives another shows the trial's total, and no other size of the study is read from n_sample", {
  tr <- .p4_true()
  expect_equal(c(tr$pool[["g"]], tr$split[, "g"]), c(0.855759, 0.601368, 1.037636), tolerance = 1e-6)
  # the card: n_sample 85 (the trial's total) on both rows, row 1 leaves the control blank, row 2 its arm; 85 - 20 = 65
  # is refused for the control of row 1 since row 2 enters 40, and row 2's arm is not read as 85 - 40 = 45 either
  d <- .p4_trial(n_exp = c(20, NA), n_nexp = c(NA, 40), n_sample = 85)
  for (dd in list(d, d[2:1, ])) {
    lab2 <- which(is.na(dd$n_exp))
    r <- .p4_warns(pool_arms(dd, "study_id", "ps", method = "pool"))
    expect_true(is.na(r$value$n_exp))
    expect_true(is.na(.p4_sum(r$value)$es_crude))
    expect_true(any(grepl("would give the shared arm 65 on row", r$w, fixed = TRUE) &
                      grepl(paste0("This shows that 'n_sample' is not the total of one comparison in this study ",
                                   "(it can be the total of a trial with more than two arms), so the size left empty ",
                                   "in 'n_exp' on row ", lab2, " is not read as 'n_sample' minus the other group either"),
                            r$w, fixed = TRUE) &
                      grepl("The pooled arm then has no size.", r$w, fixed = TRUE)))
    rs <- .p4_warns(pool_arms(dd, "study_id", "ps", method = "split"))
    expect_true(is.na(rs$value$n_exp[lab2]))
    expect_true(is.na(rs$value$n_nexp[-lab2]))
    expect_true(all(is.na(.p4_sum(rs$value)$es_crude)))
    expect_true(any(grepl(paste0("'n_exp' on row ", lab2, " is not read"), rs$w, fixed = TRUE) &
                      grepl("'n_sample' was set to NA on rows 1, 2", rs$w, fixed = TRUE)))
    expect_true(all(is.na(rs$value$n_sample)))
  }
  # the same trial written with the control entered on both rows (the card of eE-04) gives the same result: one rule
  # whichever way the sheet states the trial's total, on the neighbours of row 1's n_sample too
  for (n1 in c(59, 60, 61)) {
    a <- .p4_trial(n_exp = c(20, NA), n_nexp = c(NA, 40), n_sample = c(n1, 65))
    b <- .p4_trial(n_exp = c(20, NA), n_nexp = 40, n_sample = c(n1, 65))
    for (m in c("pool", "split")) {
      sa <- .p4_sum(.p4_q(pool_arms(a, "study_id", "ps", method = m)))
      sb <- .p4_sum(.p4_q(pool_arms(b, "study_id", "ps", method = m)))
      if (n1 == 60) {
        # the consistent neighbour keeps the reading of fB-04: 60 - 20 = 40 and 65 - 40 = 25
        expect_equal(sa$es_crude, if (m == "pool") tr$pool[["g"]] else unname(tr$split[, "g"]), tolerance = 1e-10)
        expect_equal(sa$se_crude, if (m == "pool") tr$pool[["se"]] else unname(tr$split[, "se"]), tolerance = 1e-10)
      } else {
        expect_true(is.na(sa$es_crude[length(sa$es_crude)]))
      }
      # the comparison of row 2 (the pooled row under the pooling): row 1 differs under the split, where it enters
      # the control on one sheet and not on the other
      expect_equal(tail(sa$es_crude, 1), tail(sb$es_crude, 1), tolerance = 1e-10)
    }
  }
  # the control given by the 2x2 cells of row 2 (n_nexp blank) is the same evidence
  dc <- .p4_trial(n_exp = c(20, NA), n_nexp = NA_real_, n_sample = 85, n_cases_nexp = c(NA, 10),
                  n_controls_nexp = c(NA, 30), n_cases_exp = c(5, 8), n_controls_exp = c(15, 17))
  dc$n_cases_exp[2] <- NA; dc$n_controls_exp[2] <- NA
  rc <- .p4_warns(pool_arms(dc, "study_id", "ps", method = "pool"))
  expect_true(is.na(rc$value$n_exp))
  expect_true(any(grepl("the size left empty in 'n_exp' on row 2 is not read", rc$w, fixed = TRUE)))
  # fB-04's card (n_nexp 40 shared, n_sample 60 / 65, cohen_d 0.5 / 0.3) keeps its completion: g 0.490055 / 0.294732
  fb <- data.frame(study_id = "S", ps = "exp", n_nexp = 40, n_sample = c(60, 65), cohen_d = c(0.5, 0.3))
  for (dd in list(fb, fb[2:1, ])) {
    s <- .p4_sum(.p4_q(pool_arms(dd, "study_id", "ps", method = "split")))
    expect_equal(sort(s$es_crude), sort(c(0.5 * .p4_J(38), 0.3 * .p4_J(43))), tolerance = 1e-10)
  }
  expect_equal(c(0.5 * .p4_J(38), 0.3 * .p4_J(43)), c(0.490055, 0.294732), tolerance = 1e-6)
})

test_that("dE-04: the two sizes of a row marked in 'discard' show the trial's total, and no size of the study is read from it", {
  tr <- .p4_true()
  # the card: a four-arm trial, arms 20 (12, 3), 25 (14, 4), 30 (13, 5), shared control 40 (10, 3.5), total 115 on every
  # row; the comparison of the arm of 30 is marked and gives its two sizes, the two kept leave their arm blank
  d <- data.frame(study_id = "S", ps = "exp", n_exp = c(NA, NA, 30), n_nexp = 40, n_sample = 115,
                  mean_exp = c(12, 14, 13), mean_sd_exp = c(3, 4, 5), mean_nexp = 10, mean_sd_nexp = 3.5,
                  discard = c(NA, NA, "yes"))
  # the composite of two arms of 115 - 40 = 75, which the rows kept read before
  cp75 <- .p4_comp(75, 12, 3, 75, 14, 4)
  expect_equal(.p4_g(cp75[["m"]], cp75[["s"]], 150, 10, 3.5, 40)[["g"]], 0.823062, tolerance = 1e-6)
  for (ord in list(1:3, c(3, 1, 2), c(2, 3, 1))) {
    dd <- d[ord, ]
    lab3 <- which(!is.na(dd$discard))
    for (m in c("pool", "split")) {
      r <- .p4_warns(pool_arms(dd, "study_id", "ps", method = m))
      kept <- is.na(r$value$discard)
      expect_true(all(is.na(r$value$n_exp[kept])))
      # the marked row comes back unchanged and convert_df() removes it
      expect_equal(r$value$n_exp[!kept], 30)
      expect_equal(r$value$n_sample[!kept], 115)
      s <- .p4_sum(r$value)
      expect_equal(nrow(s), if (m == "pool") 1L else 2L)
      expect_true(all(is.na(s$es_crude)))
      expect_true(any(grepl(paste0("row ", lab3, " (marked in 'discard') gives the two group sizes (30 and 40) beside ",
                                   "'n_sample' = 115"), r$w, fixed = TRUE) &
                        grepl("is not read as 'n_sample' minus the other group", r$w, fixed = TRUE)))
    }
  }
  # as the same sheet without the mark, under the pooling
  du <- d; du$discard <- NA
  su <- .p4_sum(.p4_q(pool_arms(du, "study_id", "ps", method = "pool")))
  expect_true(is.na(su$es_crude))
  # the consistent neighbour: each row gives its own comparison's total (60, 65, and 70 beside 30 + 40 on the marked
  # row), and the rows kept read 20 and 25
  dc <- d; dc$n_sample <- c(60, 65, 70)
  sp <- .p4_sum(.p4_q(pool_arms(dc, "study_id", "ps", method = "pool")))
  expect_equal(c(sp$es_crude, sp$se_crude), unname(tr$pool), tolerance = 1e-10)
  ss <- .p4_sum(.p4_q(pool_arms(dc, "study_id", "ps", method = "split")))
  expect_equal(ss$es_crude, unname(tr$split[, "g"]), tolerance = 1e-10)
  # a marked row whose n_sample is its own total (70 = 30 + 40) beside the trial's total on the rows kept: no evidence
  # from it, and the rows kept read as on a sheet without that row
  dn <- d; dn$n_sample <- c(115, 115, 70)
  rn <- .p4_q(pool_arms(dn, "study_id", "ps", method = "pool"))
  ro <- .p4_q(pool_arms(d[1:2, setdiff(names(d), "discard")], "study_id", "ps", method = "pool"))
  expect_equal(rn$n_exp[is.na(rn$discard)], ro$n_exp)
})

test_that("dE-04 (the same evidence in eE-01's test): a size of the shared arm given on a row marked in 'discard' outranks a size read from n_sample", {
  # arms 20 and 25 kept with n_sample 85 and the control blank; the marked comparison of the arm of 30 enters the
  # control, 40: 85 - 20 = 65 and 85 - 25 = 60 contradict it, so neither is read, under both methods
  d <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 25, 30), n_nexp = c(NA, NA, 40), n_sample = c(85, 85, NA),
                  mean_exp = c(12, 14, 13), mean_sd_exp = c(3, 4, 5), mean_nexp = 10, mean_sd_nexp = 3.5,
                  discard = c(NA, NA, "yes"))
  for (m in c("pool", "split")) {
    r <- .p4_warns(pool_arms(d, "study_id", "ps", method = m))
    kept <- is.na(r$value$discard)
    expect_true(all(is.na(r$value$n_nexp[kept])))
    expect_true(all(is.na(.p4_sum(r$value)$es_crude)))
    expect_true(any(grepl("would give the shared arm 65 on row 1 and 60 on row 2 ('n_nexp'), while the study enters 'n_nexp' = 40 on row 3 (marked in 'discard')",
                          r$w, fixed = TRUE)))
  }
  # the neighbour that agrees with the marked row (n_sample 60 and 65: 40 and 40) is read
  d2 <- d; d2$n_sample <- c(60, 65, NA)
  s2 <- .p4_sum(.p4_q(pool_arms(d2, "study_id", "ps", method = "split")))
  expect_equal(s2$es_crude, unname(.p4_true()$split[, "g"]), tolerance = 1e-10)
})

test_that("dE-03: the warning of a refusal names the 2x2 cells that give a size, never a value of a blank column", {
  # arms 20 and 25, the shared control given by its cells (10 / 30) on row 2 only, n_sample 85 on row 1
  d <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 25), n_nexp = NA_real_, n_sample = c(85, NA),
                  n_cases_exp = c(5, 8), n_controls_exp = c(15, 17), n_cases_nexp = c(NA, 10), n_controls_nexp = c(NA, 30))
  for (m in c("pool", "split")) {
    r <- .p4_warns(pool_arms(d, "study_id", "ps", method = m))
    expect_false(any(grepl("enters 'n_nexp' = 40", r$w, fixed = TRUE)))
    expect_true(any(grepl(paste0("would give the shared arm 65 on row 1 ('n_nexp'), while the 2x2 cells 'n_cases_nexp' + ",
                                 "'n_controls_nexp' = 40 on row 2 give the size of that arm"), r$w, fixed = TRUE)))
  }
  # the estimate is unchanged: the pooled odds ratio (13 / 32) / (10 / 30)
  s <- .p4_sum(.p4_q(pool_arms(d, "study_id", "ps", method = "pool")), "or")
  expect_equal(s$es_crude, (13 / 32) / (10 / 30), tolerance = 1e-10)
  # a column and the cells together: each named as given
  d3 <- rbind(d, d[2, ]); d3$n_exp[3] <- 30; d3$n_nexp[3] <- 40; d3$n_cases_nexp[3] <- NA; d3$n_controls_nexp[3] <- NA
  d3$n_cases_exp[3] <- 9; d3$n_controls_exp[3] <- 21
  w3 <- .p4_warns(pool_arms(d3, "study_id", "ps", method = "pool"))$w
  expect_true(any(grepl(paste0("while the study enters 'n_nexp' = 40 on row 3 and the 2x2 cells 'n_cases_nexp' + ",
                               "'n_controls_nexp' = 40 on row 2 give the size of that arm"), w3, fixed = TRUE)))
})

test_that("dH-07: a study whose second row is marked in 'discard' is a study with one row, returned as entered (Q-N4-2)", {
  d <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 25), n_nexp = 40, mean_exp = c(12, 14),
                  mean_sd_exp = c(-3, 4), mean_nexp = 10, mean_sd_nexp = 3.5, discard = c(FALSE, TRUE))
  for (m in c("pool", "split")) {
    r <- .p4_warns(pool_arms(d, "study_id", "ps", method = m))
    kept <- !(r$value$discard %in% TRUE)
    # the row kept comes back with its SD of -3, which pool_arms() neither reads nor names
    expect_equal(r$value$mean_sd_exp[kept], -3)
    keep <- setdiff(names(d), "ps")
    expect_equal(r$value[kept, keep], d[1, keep], ignore_attr = TRUE)
    expect_false(any(grepl("mean_sd_exp", r$w, fixed = TRUE) & !grepl("discard", r$w, fixed = TRUE)))
    expect_true(any(grepl("has only 1 row with pool_side = 'exp'. Passing through unchanged.", r$w, fixed = TRUE)))
    expect_false(any(grepl("read as missing", r$w, fixed = TRUE)))
    # convert_df() names the cell
    fl <- .p4_q(summary(.p4_q(convert_df(r$value, measure = "g", verbose = FALSE)), flags = TRUE, guidance = FALSE))$flags_crude
    expect_true(any(grepl("[INVALID] Negative input: 'mean_sd_exp'", fl, fixed = TRUE)))
  }
})

test_that("dE-02 / dE-04: the page of pool_arms() says the two new kinds of evidence of a trial's total", {
  # the sources of the tree the package is loaded from (an installed package has none)
  root <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  f <- file.path(root, "R", "main_pool_arms.R")
  skip_if_not(file.exists(f), "no R sources in an installed package")
  src <- readLines(f, warn = FALSE)
  rox <- gsub("\\s+", " ", paste(sub("^#' ?", "", grep("^#'", src, value = TRUE)), collapse = " "))
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the page states the rule once and says
  # that a warning gives the reason of each size left blank. The two kinds of evidence are in those warnings,
  # pinned by the dE-02 and dE-04 blocks of this file (the row marked in 'discard' that gives both group sizes,
  # the size of the shared arm entered on a marked row)
  expect_true(grepl(paste0("It is not done when the study shows that `n_sample` is the total of a trial with more than ",
                           "two arms"), rox, fixed = TRUE))
  expect_true(grepl("Each size left blank is listed in a warning (with the reason)", rox, fixed = TRUE))
  expect_true(grepl(paste0("Their group sizes still count when the function checks whether `n_sample` is the total of ",
                           "the trial"), rox, fixed = TRUE))
  # the sentence the page replaced said that an entered size refuses only the shared arm
  expect_false(grepl("is not used either when another row enters a different size of that arm", rox, fixed = TRUE))
})
