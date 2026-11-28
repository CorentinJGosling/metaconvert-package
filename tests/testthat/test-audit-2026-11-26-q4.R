## Sixth correction round of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/fix6), corrector Q4:
## pool_arms(). One finding of the verification of the fifth round (verif5/RAPPORT.md, ids "c"): cE-01, a row marked
## in 'discard' that gives its own arm and n_sample, the shared arm blank on it, was not read by eE-01's test, so its
## n_sample minus its arm could contradict the shared arm the study gives (the evidence that n_sample is the total of
## the trial) while the rows kept still read their arm from that total, in silence. Every block fails on
## verif5/tree_fix5 (fix6/Q4/proof_pre.txt). The expected values are computed here without pool_arms(): the Cochrane
## composite of Table 6.5.a by hand, Hedges' g with the exact J and Borenstein's variance by hand.
skip_on_cran()

.q4_q <- function(expr) suppressMessages(suppressWarnings(expr))
.q4_warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
# the estimates only: no flags nor guidance, which these blocks do not read
.q4_sum <- function(x, measure = "g") {
  .q4_q(summary(.q4_q(convert_df(x, measure = measure, verbose = FALSE)), flags = FALSE, guidance = FALSE))
}
.q4_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
# Hedges' g and its SE from two arms with the pooled SD (Borenstein's variance), by hand
.q4_g <- function(m1, s1, n1, m2, s2, n2) {
  df <- n1 + n2 - 2
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / df)
  d <- (m1 - m2) / sp
  c(g = .q4_J(df) * d, se = .q4_J(df) * sqrt(1 / n1 + 1 / n2 + d^2 / (2 * (n1 + n2))))
}
# the Cochrane composite of two arms (Handbook Table 6.5.a), by hand
.q4_comp <- function(n1, m1, s1, n2, m2, s2) {
  N <- n1 + n2; M <- (n1 * m1 + n2 * m2) / N
  c(n = N, m = M, s = sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2 + n1 * n2 / N * (m1 - m2)^2) / (N - 1)))
}
# The card of cE-01: a four-arm trial, arms 20 (mean 12, SD 3), 25 (14, 4), 30 (13, 5) and a shared control 40 (10,
# 3.5), whose total is 115 on every row. The comparisons of the arms of 20 and 25 are kept, leave their arm blank and
# enter the control; the comparison of the arm of 30 is marked in 'discard', gives its arm and 115, and leaves the
# control blank. 115 - 30 = 85 contradicts the control 40 the study gives.
.q4_card <- function() {
  data.frame(study_id = "S", ps = "exp", n_exp = c(NA, NA, 30), n_nexp = c(40, 40, NA), n_sample = 115,
             mean_exp = c(12, 14, 13), mean_sd_exp = c(3, 4, 5), mean_nexp = 10, mean_sd_nexp = 3.5,
             discard = c(NA, NA, "yes"), stringsAsFactors = FALSE)
}
# every order of three rows, and three orders that put the marked third row at each position
.q4_orders <- list(1:3, c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
.q4_orders3 <- list(1:3, c(2, 3, 1), c(3, 1, 2))
# with the true sizes: the pooled g 0.855759 (SE 0.225117), the split g 0.601368 / 1.037636
.q4_true <- function() {
  cp <- .q4_comp(20, 12, 3, 25, 14, 4)
  list(pool = .q4_g(cp[["m"]], cp[["s"]], 45, 10, 3.5, 40),
       split = rbind(.q4_g(12, 3, 20, 10, 3.5, 20), .q4_g(14, 4, 25, 10, 3.5, 20)))
}

test_that("cE-01: a row marked in 'discard' that gives its arm beside the trial's total, the shared arm blank on it, shows that total, and no size of the study is read from it", {
  d <- .q4_card()
  tr <- .q4_true()
  expect_equal(unname(tr$pool), c(0.855759, 0.225117), tolerance = 1e-6)
  expect_equal(unname(tr$split[, "g"]), c(0.601368, 1.037636), tolerance = 1e-6)
  # what the rows kept read before: their arm as 115 - 40 = 75, the composite of 75 + 75 against 40
  cp75 <- .q4_comp(75, 12, 3, 75, 14, 4)
  wrong <- .q4_g(cp75[["m"]], cp75[["s"]], 150, 10, 3.5, 40)
  expect_equal(unname(wrong), c(0.823062, 0.182200), tolerance = 1e-6)
  # the same sheet without the mark reads nothing and gives no estimate
  du <- d; du$discard <- NA
  expect_true(is.na(.q4_sum(.q4_q(pool_arms(du, "study_id", "ps", method = "pool")))$es_crude))
  for (ord in .q4_orders) {
    dd <- d[ord, ]
    lab3 <- which(!is.na(dd$discard))
    labs_k <- which(is.na(dd$discard))
    for (m in c("pool", "split")) {
      r <- .q4_warns(pool_arms(dd, "study_id", "ps", method = m))
      kept <- is.na(r$value$discard)
      # no size of the study is read from 115
      expect_true(all(is.na(r$value$n_exp[kept])))
      # the marked row comes back unchanged and convert_df() removes it
      expect_equal(r$value$n_exp[!kept], 30)
      expect_true(is.na(r$value$n_nexp[!kept]))
      expect_equal(r$value$n_sample[!kept], 115)
      s <- .q4_sum(r$value)
      expect_equal(nrow(s), if (m == "pool") 1L else 2L)
      expect_true(all(is.na(s$es_crude)))
      expect_false(any(abs(s$es_crude - wrong[["g"]]) < 1e-6, na.rm = TRUE))
      # the warning names the marked row as the evidence, then the sizes not read
      wv <- r$w[grepl("Study 'S': row ", r$w, fixed = TRUE)]
      expect_length(wv, 1L)
      expect_true(grepl(paste0("row ", lab3, " (marked in 'discard') gives 30 in 'n_exp' beside 'n_sample' = 115, ",
                               "so 'n_sample' minus that group would give the shared arm 85 there ('n_nexp'), ",
                               "while the study enters 'n_nexp' = 40 on row ", labs_k[1], " and 'n_nexp' = 40 on row ",
                               labs_k[2], ". This shows that 'n_sample' is not the total of one comparison in this ",
                               "study"), wv, fixed = TRUE))
      expect_true(grepl(paste0("so the size left empty in 'n_exp' on row ", labs_k[1], " and 'n_exp' on row ",
                               labs_k[2], " is not read as 'n_sample' minus the other group. "), wv, fixed = TRUE))
      expect_true(grepl(if (m == "pool") "The pooled arm then has no size." else
                          paste0("so 'n_sample' was set to NA on rows ", labs_k[1], ", ", labs_k[2], "."), wv,
                        fixed = TRUE))
    }
  }
  # the test the finding gives
  p <- .q4_q(pool_arms(d, "study_id", "ps", method = "pool"))
  expect_true(is.na(p$n_exp[!(p$discard %in% "yes")]))
  expect_warning(pool_arms(d, "study_id", "ps"), "is not read as .n_sample. minus the other group")
  # as the same marked row giving its two sizes (30 and 40) beside 115: the same estimates under both methods
  db <- d; db$n_nexp[3] <- 40
  for (m in c("pool", "split")) {
    a <- .q4_sum(.q4_q(pool_arms(d, "study_id", "ps", method = m)))
    b <- .q4_sum(.q4_q(pool_arms(db, "study_id", "ps", method = m)))
    expect_identical(is.na(a$es_crude), is.na(b$es_crude))
  }
})

test_that("cE-01: the marked row giving its arm by its 2x2 cells is the same evidence, and so is the same row with several control arms", {
  d <- .q4_card()
  d$n_exp[3] <- NA
  d$n_cases_exp <- c(NA, NA, 9)
  d$n_controls_exp <- c(NA, NA, 21)
  for (ord in .q4_orders3) {
    dd <- d[ord, ]
    lab3 <- which(!is.na(dd$discard))
    for (m in c("pool", "split")) {
      r <- .q4_warns(pool_arms(dd, "study_id", "ps", method = m))
      kept <- is.na(r$value$discard)
      expect_true(all(is.na(r$value$n_exp[kept])))
      expect_true(all(is.na(.q4_sum(r$value)$es_crude)))
      expect_true(any(grepl(paste0("row ", lab3, " (marked in 'discard') gives 30 by its 2x2 cells 'n_cases_exp' + ",
                                   "'n_controls_exp' beside 'n_sample' = 115, so 'n_sample' minus that group would ",
                                   "give the shared arm 85 there ('n_nexp')"), r$w, fixed = TRUE)))
    }
  }
  # the control given by the 2x2 cells of the rows kept, the marked row its arm in the column: the cells are named
  dc <- .q4_card()
  dc$n_nexp <- NA
  dc$n_cases_nexp <- c(10, 10, NA)
  dc$n_controls_nexp <- c(30, 30, NA)
  for (m in c("pool", "split")) {
    r <- .q4_warns(pool_arms(dc, "study_id", "ps", method = m))
    expect_true(all(is.na(r$value$n_exp[is.na(r$value$discard)])))
    expect_true(any(grepl(paste0("would give the shared arm 85 there ('n_nexp'), while the 2x2 cells 'n_cases_nexp' + ",
                                 "'n_controls_nexp' = 40 on row 1 and 'n_cases_nexp' + 'n_controls_nexp' = 40 on row 2 ",
                                 "give the size of that arm"), r$w, fixed = TRUE)))
  }
  # the other side: three control arms share one experimental arm (pool_side 'nexp'), the marked row gives its control
  # arm 30 beside 115 and leaves the experimental arm blank, the rows kept enter it (40)
  dn <- data.frame(study_id = "S", ps = "nexp", n_nexp = c(NA, NA, 30), n_exp = c(40, 40, NA), n_sample = 115,
                   mean_nexp = c(12, 14, 13), mean_sd_nexp = c(3, 4, 5), mean_exp = 10, mean_sd_exp = 3.5,
                   discard = c(NA, NA, "yes"), stringsAsFactors = FALSE)
  for (m in c("pool", "split")) {
    r <- .q4_warns(pool_arms(dn, "study_id", "ps", method = m))
    kept <- is.na(r$value$discard)
    expect_true(all(is.na(r$value$n_nexp[kept])))
    expect_true(all(is.na(.q4_sum(r$value)$es_crude)))
    expect_true(any(grepl(paste0("row 3 (marked in 'discard') gives 30 in 'n_nexp' beside 'n_sample' = 115, so ",
                                 "'n_sample' minus that group would give the shared arm 85 there ('n_exp'), while the ",
                                 "study enters 'n_exp' = 40 on row 1 and 'n_exp' = 40 on row 2"), r$w, fixed = TRUE)))
  }
})

test_that("cE-01: a marked row whose n_sample is the total of its own comparison shows nothing, and the consistent neighbours keep fB-04's reading", {
  tr <- .q4_true()
  # (i) every row with its comparison's total (60, 65, and 70 = 30 + 40 on the marked row): the rows kept read 20 and
  # 25, the marked row at each position
  dc <- .q4_card(); dc$n_sample <- c(60, 65, 70)
  for (ord in .q4_orders3) {
    dd <- dc[ord, ]
    rp <- .q4_warns(pool_arms(dd, "study_id", "ps", method = "pool"))
    sp <- .q4_sum(rp$value)
    expect_equal(c(sp$es_crude, sp$se_crude), unname(tr$pool), tolerance = 1e-10)
    expect_false(any(grepl("is not read as 'n_sample'", rp$w, fixed = TRUE)))
    rs <- .q4_q(pool_arms(dd, "study_id", "ps", method = "split"))
    ss <- .q4_sum(rs)
    kp <- rs[is.na(rs$discard), ]
    expect_equal(ss$es_crude[order(kp$mean_exp)], unname(tr$split[, "g"]), tolerance = 1e-10)
  }
  # (ii) fB-04's card (the control 40 entered, n_sample 60 / 65, cohen_d 0.5 / 0.3, the arms blank) with a marked
  # comparison that gives its arm 30 and its own total 70, the control blank on it: 70 - 30 = 40 agrees, and the split
  # reads 20 and 25 as without the marked row, g 0.490055 / 0.294732 (J(38) 0.5 and J(43) 0.3 by hand)
  g_hand <- c(0.5 * .q4_J(38), 0.3 * .q4_J(43))
  expect_equal(g_hand, c(0.490055, 0.294732), tolerance = 1e-6)
  fb <- data.frame(study_id = "F", ps = "exp", n_exp = c(NA, NA, 30), n_nexp = c(40, 40, NA),
                   n_sample = c(60, 65, 70), cohen_d = c(0.5, 0.3, 0.4), discard = c(NA, NA, "yes"))
  for (ord in .q4_orders3) {
    r <- .q4_warns(pool_arms(fb[ord, ], "study_id", "ps", method = "split"))
    kp <- r$value[is.na(r$value$discard), ]
    expect_equal(sort(kp$n_exp), c(20, 25))
    s <- .q4_sum(r$value)
    expect_equal(s$es_crude[order(-kp$cohen_d)], g_hand, tolerance = 1e-10)
    expect_false(any(grepl("is not read as 'n_sample'", r$w, fixed = TRUE)))
  }
  # (iii) the marked row with its own total (70) beside the trial's total on the rows kept: no evidence from it, and the
  # rows kept read as on the sheet without that row (the decided residual of eE-04)
  dn <- .q4_card(); dn$n_sample[3] <- 70
  for (m in c("pool", "split")) {
    rn <- .q4_q(pool_arms(dn, "study_id", "ps", method = m))
    ro <- .q4_q(pool_arms(.q4_card()[1:2, setdiff(names(dn), "discard")], "study_id", "ps", method = m))
    expect_equal(rn$n_exp[is.na(rn$discard)], ro$n_exp)
  }
})
