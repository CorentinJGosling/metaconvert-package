## Seventh correction round of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/fix7), corrector R4:
## pool_arms(). Two findings of the verification of the sixth round (verif6/RAPPORT.md, ids "b"), both decided by the
## maintainer on 2026-11-27 (verif6/DECISIONS_B.md):
## - bE-01 = A: a row marked in 'discard' that reads the shared arm from its n_sample, with nothing that gives that arm,
##   is read as the same sheet without the mark (dE-04): its reading enters the pooling's "disagree" rule, and the
##   split's warning on a shared size that differs across rows names it;
## - bF-06 = yes: pool_arms(method = "pool") pools an arm that reports an SD with an arm that reports an SE or a 95%
##   confidence interval, the SD of each arm read as convert_df() reads a row of mixed dispersions, every arm or nothing.
## Every block fails on verif6/tree_fix6 (fix7/R4/proof_pre.txt) unless it says it is a guard pin (then proved by a
## mutation, fix7/R4/mutations.md). The expected values are computed here without pool_arms(): the Cochrane composite
## of Table 6.5.a by hand, Hedges' g with the exact J and Borenstein's variance by hand, the md and its SE by hand.
skip_on_cran()

.r4_q <- function(expr) suppressMessages(suppressWarnings(expr))
.r4_warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
# the estimates of the rows kept (convert_df() removes the marked rows), no flags nor guidance
.r4_sum <- function(x, measure = "g") {
  if ("discard" %in% names(x)) x <- x[!(x$discard %in% "yes"), , drop = FALSE]
  .r4_q(summary(.r4_q(convert_df(x, measure = measure, verbose = FALSE)), flags = FALSE, guidance = FALSE))
}
.r4_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
# Hedges' g and its SE from two arms with the pooled SD (Borenstein's variance), by hand
.r4_g <- function(m1, s1, n1, m2, s2, n2) {
  df <- n1 + n2 - 2
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / df)
  d <- (m1 - m2) / sp
  c(g = .r4_J(df) * d, se = .r4_J(df) * sqrt(1 / n1 + 1 / n2 + d^2 / (2 * (n1 + n2))))
}
# the Cochrane composite of k arms (Handbook Table 6.5.a), by hand
.r4_comp <- function(n, m, s) {
  N <- sum(n); M <- sum(n * m) / N
  c(n = N, m = M, s = sqrt((sum((n - 1) * s^2) + sum(n * (m - M)^2)) / (N - 1)))
}
.r4_perms <- list(1:3, c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))

# The card of bE-01: a four-arm trial, arms 25 (mean 12, SD 3) and 25 (14, 4) kept, an arm of 30 (13, 5) marked in
# 'discard', a shared control of 40 (10, 3.5) left blank on every row, and n_sample 120 (the trial's total) on every
# row. The rows kept read the control as 120 - 25 = 95, the marked row as 120 - 30 = 90.
.r4_card <- function() {
  data.frame(study_id = "S", ps = "exp", n_exp = c(25, 25, 30), n_nexp = NA, n_sample = 120,
             mean_exp = c(12, 14, 13), mean_sd_exp = c(3, 4, 5), mean_nexp = 10, mean_sd_nexp = 3.5,
             discard = c(NA, NA, "yes"), stringsAsFactors = FALSE)
}
# the warning of pool_arms() on a sheet whose pattern it names, with the marked row's words taken out
.r4_one <- function(w, pat) {
  x <- w[grepl(pat, w, fixed = TRUE)]
  if (length(x) != 1L) return(NA_character_)
  x
}

test_that("bE-01: under pool, the size of the shared arm a marked row reads from its n_sample enters the 'disagree' rule, as on the same sheet without the mark", {
  d <- .r4_card()
  # the hand values: the true sizes (control 40) and the control read as 95, which the pooled row took before
  cp <- .r4_comp(c(25, 25), c(12, 14), c(3, 4))
  expect_equal(unname(.r4_g(cp[["m"]], cp[["s"]], 50, 10, 3.5, 40)), c(0.830857, 0.219246), tolerance = 1e-6)
  wrong <- .r4_g(cp[["m"]], cp[["s"]], 50, 10, 3.5, 95)
  expect_equal(unname(wrong), c(0.840783, 0.180676), tolerance = 1e-6)
  for (ord in .r4_perms) {
    dd <- d[ord, ]
    lab3 <- which(!is.na(dd$discard))
    lk <- which(is.na(dd$discard))
    r <- .r4_warns(pool_arms(dd, "study_id", "ps", method = "pool"))
    kept <- !(r$value$discard %in% "yes")
    # the pooled row has no shared arm, and no estimate
    expect_true(is.na(r$value$n_nexp[kept]))
    expect_true(is.na(r$value$n_sample[kept]))
    s <- .r4_sum(r$value)
    expect_equal(nrow(s), 1L)
    expect_true(is.na(s$es_crude))
    # the refusal names the three readings, the marked row as such, in the order of the rows
    vals <- c(95, 95, 90)[ord]
    expect_true(any(grepl(paste0("'n_sample' minus the other group gives the shared arm ('n_nexp') different sizes, ",
                                 paste0(vals, " on row ", 1:3, ifelse(1:3 == lab3, " (marked in 'discard')", ""),
                                        collapse = " and "),
                                 ", and the pooled row has one shared arm, so none of them is used. The pooled row ",
                                 "has no size of the shared arm."), r$w, fixed = TRUE)))
    # the same sheet without the mark: the same refusal, the same output row for the rows kept
    du <- dd; du$discard <- NA
    ru <- .r4_warns(pool_arms(du, "study_id", "ps", method = "pool"))
    expect_true(is.na(ru$value$n_nexp))
    wu <- .r4_one(ru$w, "none of them is used")
    wm <- .r4_one(r$w, "none of them is used")
    expect_identical(sub(" (marked in 'discard')", "", wm, fixed = TRUE), wu)
  }
  # the test the finding gives
  expect_warning(p <- pool_arms(d, "study_id", "ps"), "none of them is used")
  expect_true(is.na(p$n_nexp[is.na(p$discard)]))
})

test_that("bE-01: the example of Q-Q4-1, carte B and carte D give no pooled estimate, named as without the mark", {
  # Q-Q4-1: arms 20 and 25 kept, each at its comparison's total (60, 65), so they read the true control 40; the marked
  # arm of 30 at the trial's total 115 reads 85
  q41 <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 25, 30), n_nexp = NA, n_sample = c(60, 65, 115),
                    mean_exp = c(12, 14, 13), mean_sd_exp = c(3, 4, 5), mean_nexp = 10, mean_sd_nexp = 3.5,
                    discard = c(NA, NA, "yes"), stringsAsFactors = FALSE)
  # carte B: one row kept reads (20 at 115: 95), the other gives no n_sample, the marked arm of 30 at 115 reads 85
  cb <- transform(q41, n_sample = c(115, NA, 115))
  # carte D: arms 25 / 25 kept at the trial's total 120 (95), the marked row at its own total 70 reads the true 40
  cd <- transform(.r4_card(), n_sample = c(120, 120, 70))
  cards <- list(q41 = list(d = q41, v = c(40, 40, 85)), B = list(d = cb, v = c(95, NA, 85)),
                D = list(d = cd, v = c(95, 95, 40)))
  for (nm in names(cards)) for (ord in .r4_perms) {
    dd <- cards[[nm]]$d[ord, ]
    v <- cards[[nm]]$v[ord]
    lab3 <- which(!is.na(dd$discard))
    r <- .r4_warns(pool_arms(dd, "study_id", "ps", method = "pool"))
    kept <- !(r$value$discard %in% "yes")
    expect_true(is.na(r$value$n_nexp[kept]), info = nm)
    expect_true(is.na(.r4_sum(r$value)$es_crude), info = nm)
    i <- which(!is.na(v))
    expect_true(any(grepl(paste0("('n_nexp') different sizes, ",
                                 paste0(v[i], " on row ", i, ifelse(i == lab3, " (marked in 'discard')", ""),
                                        collapse = " and "), ", and the pooled row has one shared arm"),
                          r$w, fixed = TRUE)), info = paste(nm, paste(ord, collapse = "")))
    # as without the mark
    du <- dd; du$discard <- NA
    expect_true(is.na(.r4_q(pool_arms(du, "study_id", "ps", method = "pool"))$n_nexp), info = nm)
  }
})

test_that("bE-01: under split, the warning on a shared size that differs across rows names the size a marked row reads", {
  for (cfg in list(list(d = .r4_card(), v = c(95, 95, 90), n = c(25, 25), m = c(12, 14), s = c(3, 4)),
                   list(d = transform(.r4_card(), n_exp = c(20, 25, 30), n_sample = c(60, 65, 115)),
                        v = c(40, 40, 85), n = c(20, 25), m = c(12, 14), s = c(3, 4)))) {
    for (ord in .r4_perms) {
      dd <- cfg$d[ord, ]
      v <- cfg$v[ord]
      lab3 <- which(!is.na(dd$discard))
      lk <- which(is.na(dd$discard))
      r <- .r4_warns(pool_arms(dd, "study_id", "ps", method = "split"))
      kept <- !(r$value$discard %in% "yes")
      # each row kept divides its own reading between the two comparisons kept, the remainder to the first row
      sh <- v[lk][1]
      each <- floor(sh / 2) + c(sh %% 2, 0)
      expect_equal(r$value$n_nexp[kept], each)
      ko <- ord[lk]   # the arms kept, in the order of the sheet
      g <- vapply(1:2, function(j) .r4_g(cfg$m[ko[j]], cfg$s[ko[j]], cfg$n[ko[j]], 10, 3.5, each[j])[["g"]], 0)
      expect_equal(.r4_sum(r$value)$es_crude, g, tolerance = 1e-10)
      # the warning: the readings of the rows kept, then the marked row's, and what becomes of it
      x <- .r4_one(r$w, "differs across arms")
      expect_false(is.na(x))
      expect_true(grepl(paste0("Shared-side column 'n_nexp' differs across arms of study 'S' (", sh,
                               " read from 'n_sample' on rows ", lk[1], ", ", lk[2], ", ", v[lab3],
                               " read from 'n_sample' on row ", lab3, " marked in 'discard'). The split divides the ",
                               "value of each row by the number of comparisons. The row marked in 'discard' is left ",
                               "out of the split."), x, fixed = TRUE))
      # without the mark, the same warning names the same three readings
      du <- dd; du$discard <- NA
      xu <- .r4_one(.r4_warns(pool_arms(du, "study_id", "ps", method = "split"))$w, "differs across arms")
      for (val in unique(v)) expect_true(grepl(paste0(val, " read from 'n_sample' on row"), xu, fixed = TRUE))
    }
  }
})

test_that("bE-01 (guard pin): a marked row that reads the size the rows kept read changes nothing, nor do the consistent neighbours of fB-04", {
  # arms 20 and 25 kept at their comparison's totals (60, 65), the marked arm of 30 at its own total 70: the three rows
  # read the true control 40
  d <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 25, 30), n_nexp = NA, n_sample = c(60, 65, 70),
                  mean_exp = c(12, 14, 13), mean_sd_exp = c(3, 4, 5), mean_nexp = 10, mean_sd_nexp = 3.5,
                  discard = c(NA, NA, "yes"), stringsAsFactors = FALSE)
  cp <- .r4_comp(c(20, 25), c(12, 14), c(3, 4))
  gp <- .r4_g(cp[["m"]], cp[["s"]], 45, 10, 3.5, 40)
  expect_equal(unname(gp), c(0.855759, 0.225117), tolerance = 1e-6)
  for (ord in .r4_perms) {
    dd <- d[ord, ]
    r <- .r4_warns(pool_arms(dd, "study_id", "ps", method = "pool"))
    expect_equal(r$value$n_nexp[!(r$value$discard %in% "yes")], 40)
    s <- .r4_sum(r$value)
    expect_equal(s$es_crude, gp[["g"]], tolerance = 1e-10)
    expect_equal(s$se_crude, gp[["se"]], tolerance = 1e-10)
    expect_false(any(grepl("none of them is used|differs across arms|not read as", r$w)))
    rs <- .r4_warns(pool_arms(dd, "study_id", "ps", method = "split"))
    expect_equal(rs$value$n_nexp[!(rs$value$discard %in% "yes")], c(20, 20))
    expect_false(any(grepl("none of them is used|differs across arms|not read as", rs$w)))
  }
  # fB-04: the shared arm given (40), each comparison's total, cohen_d 0.5 / 0.3
  d1 <- data.frame(study_id = "S", ps = "exp", n_nexp = 40, n_sample = c(60, 65), cohen_d = c(0.5, 0.3))
  s1 <- .r4_sum(.r4_q(pool_arms(d1, "study_id", "ps", method = "split")))
  expect_equal(s1$es_crude, c(0.5 * .r4_J(38), 0.3 * .r4_J(43)), tolerance = 1e-10)
  expect_equal(s1$es_crude, c(0.490055, 0.294732), tolerance = 1e-6)
})

# The card of bF-06 (verif6/scripts/F/18_pool_arms_mixed.R): arm A n 40, mean 12, SD 5; arm B n 20, mean 9, SE 6 /
# sqrt(20), so an SD of 6; the shared control n 50, mean 6, SD 5.5. The Cochrane composite: n 60, mean 11, SD 5.4911.
.r4_card18 <- function() {
  data.frame(study_id = "T", pool_side = "exp", n_exp = c(40, 20), n_nexp = 50, mean_exp = c(12, 9), mean_nexp = 6,
             mean_sd_exp = c(5, NA), mean_se_exp = c(NA, 6 / sqrt(20)), mean_sd_nexp = 5.5)
}

test_that("bF-06: an arm that reports an SD is pooled with an arm that reports an SE, the SD of each read as convert_df() reads a mixed row", {
  cp <- .r4_comp(c(40, 20), c(12, 9), c(5, 6))
  expect_equal(unname(cp), c(60, 11, 5.491133), tolerance = 1e-6)
  md_se <- sqrt(cp[["s"]]^2 / 60 + 5.5^2 / 50)
  expect_equal(md_se, 1.052398, tolerance = 1e-6)
  gh <- .r4_g(cp[["m"]], cp[["s"]], 60, 6, 5.5, 50)
  expect_equal(unname(gh), c(0.903556, 0.199672), tolerance = 1e-6)
  for (ord in list(1:2, 2:1)) {
    d <- .r4_card18()[ord, ]
    r <- .r4_warns(pool_arms(d, "study_id", "pool_side", method = "pool"))
    # the pooled arm carries the composite SD and the SE it gives, so that convert_df() reads it by its SD
    expect_equal(r$value$mean_sd_exp, cp[["s"]], tolerance = 1e-10)
    expect_equal(r$value$mean_se_exp, cp[["s"]] / sqrt(60), tolerance = 1e-10)
    expect_equal(r$value$n_exp, 60)
    expect_equal(r$value$mean_exp, 11)
    # nothing is named as lost
    expect_false(any(grepl("cannot be pooled", r$w, fixed = TRUE)))
    s_md <- .r4_sum(r$value, "md")
    expect_equal(s_md$es_crude, 5, tolerance = 1e-10)
    expect_equal(s_md$se_crude, md_se, tolerance = 1e-10)
    expect_equal(s_md$info_used_crude, "means_sd")
    s_g <- .r4_sum(r$value, "g")
    expect_equal(s_g$es_crude, gh[["g"]], tolerance = 1e-10)
    expect_equal(s_g$se_crude, gh[["se"]], tolerance = 1e-10)
  }
  # the mirror: two control arms share one exposed arm (pool_side 'nexp')
  dm <- data.frame(study_id = "T", pool_side = "nexp", n_nexp = c(40, 20), n_exp = 50, mean_nexp = c(12, 9),
                   mean_exp = 6, mean_sd_nexp = c(5, NA), mean_se_nexp = c(NA, 6 / sqrt(20)), mean_sd_exp = 5.5)
  rm <- .r4_warns(pool_arms(dm, "study_id", "pool_side", method = "pool"))
  expect_equal(rm$value$mean_sd_nexp, cp[["s"]], tolerance = 1e-10)
  expect_false(any(grepl("cannot be pooled", rm$w, fixed = TRUE)))
  expect_equal(c(.r4_sum(rm$value, "md")$es_crude, .r4_sum(rm$value, "md")$se_crude), c(-5, md_se), tolerance = 1e-10)
  # the same arms entered with their two SDs: the same pooled row (a study whose every arm gives an SD is unchanged)
  ds <- transform(.r4_card18(), mean_sd_exp = c(5, 6), mean_se_exp = NA)
  ps <- .r4_q(pool_arms(ds, "study_id", "pool_side", method = "pool"))
  expect_equal(ps$mean_sd_exp, cp[["s"]], tolerance = 1e-10)
  expect_equal(.r4_sum(ps, "md")$se_crude, md_se, tolerance = 1e-10)
  # an arm without any dispersion: every arm or nothing, the SD named as lost
  dn <- transform(.r4_card18(), mean_se_exp = NA)
  rn <- .r4_warns(pool_arms(dn, "study_id", "pool_side", method = "pool"))
  expect_true(is.na(rn$value$mean_sd_exp))
  expect_true(any(grepl("cannot be pooled and were set to NA: mean_sd_exp", rn$w, fixed = TRUE)))
  expect_true(is.na(.r4_sum(rn$value, "md")$es_crude))
  # the split is unchanged: each row read as entered, the control divided (25 each)
  sp <- .r4_sum(.r4_q(pool_arms(.r4_card18(), "study_id", "pool_side", method = "split")), "md")
  expect_equal(sp$es_crude, c(6, 3))
  expect_equal(sp$se_crude, c(sqrt(5^2 / 40 + 5.5^2 / 25), sqrt(6^2 / 20 + 5.5^2 / 25)), tolerance = 1e-10)
})

test_that("bF-06: an arm that reports a confidence interval is read on t(n - 1), and the three kinds mix in one study", {
  q19 <- qt(0.975, 19) * 6 / sqrt(20)
  d <- data.frame(study_id = "T", pool_side = "exp", n_exp = c(40, 20), n_nexp = 50, mean_exp = c(12, 9), mean_nexp = 6,
                  mean_sd_exp = c(5, NA), mean_ci_lo_exp = c(NA, 9 - q19), mean_ci_up_exp = c(NA, 9 + q19),
                  mean_sd_nexp = 5.5)
  cp <- .r4_comp(c(40, 20), c(12, 9), c(5, 6))
  r <- .r4_warns(pool_arms(d, "study_id", "pool_side", method = "pool"))
  expect_equal(r$value$mean_sd_exp, cp[["s"]], tolerance = 1e-10)
  expect_true(is.na(r$value$mean_ci_lo_exp))
  # the interval is in the SD, so it is not named as lost
  expect_false(any(grepl("cannot be pooled", r$w, fixed = TRUE)))
  s <- .r4_sum(r$value, "md")
  expect_equal(c(s$es_crude, s$se_crude), c(5, sqrt(cp[["s"]]^2 / 60 + 5.5^2 / 50)), tolerance = 1e-10)
  # three arms: an SD, an SE, an interval (on t(n - 1) at n = 30)
  q29 <- qt(0.975, 29) * 4.5 / sqrt(30)
  d3 <- data.frame(study_id = "T", pool_side = "exp", n_exp = c(40, 20, 30), n_nexp = 50, mean_exp = c(12, 9, 14),
                   mean_nexp = 6, mean_sd_exp = c(5, NA, NA), mean_se_exp = c(NA, 6 / sqrt(20), NA),
                   mean_ci_lo_exp = c(NA, NA, 14 - q29), mean_ci_up_exp = c(NA, NA, 14 + q29), mean_sd_nexp = 5.5)
  c3 <- .r4_comp(c(40, 20, 30), c(12, 9, 14), c(5, 6, 4.5))
  for (ord in list(1:3, c(3, 1, 2), c(2, 3, 1))) {
    r3 <- .r4_warns(pool_arms(d3[ord, ], "study_id", "pool_side", method = "pool"))
    expect_equal(r3$value$mean_sd_exp, c3[["s"]], tolerance = 1e-10)
    expect_equal(r3$value$mean_se_exp, c3[["s"]] / sqrt(90), tolerance = 1e-10)
    expect_false(any(grepl("cannot be pooled", r3$w, fixed = TRUE)))
    s3 <- .r4_sum(r3$value, "g")
    expect_equal(s3$es_crude, .r4_g(c3[["m"]], c3[["s"]], 90, 6, 5.5, 50)[["g"]], tolerance = 1e-10)
  }
})

test_that("bF-06: the baseline means and the mean changes are read the same way, and the pooled row is the one entered with its SDs", {
  # mean changes: arm A n 30, change 5, SD 4; arm B n 25, change 3, SE 0.9 (SD 4.5); control n 40, change 1, SD 3.5
  dc <- data.frame(study_id = "C", pool_side = "exp", n_exp = c(30, 25), n_nexp = 40,
                   mean_change_exp = c(5, 3), mean_change_sd_exp = c(4, NA), mean_change_se_exp = c(NA, 0.9),
                   mean_change_nexp = 1, mean_change_sd_nexp = 3.5)
  cc <- .r4_comp(c(30, 25), c(5, 3), c(4, 0.9 * sqrt(25)))
  r <- .r4_warns(pool_arms(dc, "study_id", "pool_side", method = "pool"))
  expect_equal(r$value$mean_change_sd_exp, cc[["s"]], tolerance = 1e-10)
  expect_false(any(grepl("cannot be pooled", r$w, fixed = TRUE)))
  s <- .r4_sum(r$value, "md")
  expect_equal(s$es_crude, cc[["m"]] - 1, tolerance = 1e-10)
  expect_equal(s$se_crude, sqrt(cc[["s"]]^2 / 55 + 3.5^2 / 40), tolerance = 1e-10)
  # baseline and endpoint means: arm A gives SDs, arm B SEs at both time points
  dp <- data.frame(study_id = "P", pool_side = "exp", n_exp = c(30, 25), n_nexp = 40,
                   mean_pre_exp = c(20, 21), mean_pre_sd_exp = c(5, NA), mean_pre_se_exp = c(NA, 1.1),
                   mean_exp = c(15, 17), mean_sd_exp = c(6, NA), mean_se_exp = c(NA, 1.2),
                   mean_pre_nexp = 20.5, mean_pre_sd_nexp = 5.2, mean_nexp = 19, mean_sd_nexp = 5.8)
  c0 <- .r4_comp(c(30, 25), c(20, 21), c(5, 1.1 * 5))
  c1 <- .r4_comp(c(30, 25), c(15, 17), c(6, 1.2 * 5))
  rp <- .r4_warns(pool_arms(dp, "study_id", "pool_side", method = "pool"))
  expect_equal(c(rp$value$mean_pre_sd_exp, rp$value$mean_sd_exp), c(c0[["s"]], c1[["s"]]), tolerance = 1e-10)
  expect_false(any(grepl("mean_pre_sd_exp|mean_pre_se_exp|mean_sd_exp|mean_se_exp", rp$w)))
  # convert_df() reads the pooled row as the same row entered with the composite SDs (and no SE)
  hand <- data.frame(study_id = "P", n_exp = 55, n_nexp = 40, mean_pre_exp = c0[["m"]], mean_pre_sd_exp = c0[["s"]],
                     mean_exp = c1[["m"]], mean_sd_exp = c1[["s"]], mean_pre_nexp = 20.5, mean_pre_sd_nexp = 5.2,
                     mean_nexp = 19, mean_sd_nexp = 5.8)
  for (ms in c("md", "g")) {
    a <- .r4_sum(rp$value, ms)
    b <- .r4_q(summary(.r4_q(convert_df(hand, measure = ms, verbose = FALSE)), flags = FALSE, guidance = FALSE))
    expect_equal(a$es_crude, b$es_crude, tolerance = 1e-10)
    expect_equal(a$se_crude, b$se_crude, tolerance = 1e-10)
    expect_false(is.na(a$es_crude))
  }
})

test_that("bF-06: the page of pool_arms() says the rule", {
  root <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  f <- file.path(root, "R", "main_pool_arms.R")
  skip_if_not(file.exists(f), "no R sources in an installed package")
  src <- readLines(f, warn = FALSE)
  rox <- gsub("\\s+", " ", paste(sub("^#' ?", "", grep("^#'", src, value = TRUE)), collapse = " "))
  # re-pinned in the eighth round (aE-04): the rule as the code holds it (an SE beside an interval without an SD too)
  expect_true(grepl(paste0("When the arms give different kinds of dispersion for one mean (an SD, an SE or a confidence ",
                           "interval) and every arm gives one, the SD of each arm is read from what it gives, as ",
                           "[convert_df()] reads such a row, and these SDs are pooled. This holds for the endpoint means, ",
                           "the baseline means and the mean changes"), rox, fixed = TRUE))
  expect_true(grepl(paste0("With pooling, a size of the shared arm read this way is not used when another row reads a ",
                           "different one, even when that row is marked in `discard`."), rox, fixed = TRUE))
  expect_true(grepl(paste0("With splitting, each row divides the size it reads. A warning names these sizes when two ",
                           "rows read different ones, even when one of them is marked in `discard`."), rox, fixed = TRUE))
})
