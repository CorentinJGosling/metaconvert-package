## Verification of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/verif), second correction
## round, corrector L2: pool_arms(). One block per finding (gE-01, gE-02, gE-04, gE-05, gE-06, gE-07),
## with the maintainer's answers of 2026-11-21 (fix2/DECISIONS_FIX2.md: Q-L2-2, the split reads each
## row as entered; Q-L2-1, an SD of 0 kept beside the equal quantiles that give it, which the input
## check of convert_df() accepts). Every block fails or errors on verif/tree_work
## (fix2/L2/proof_pre.txt). The expected values are
## computed here without pool_arms(): Hedges' g by hand, the Cochrane formula of Table 6.5.a by hand,
## and the median estimators of the package (.mean_sd_from_quarts()) with es_from_means_sd(), the
## columns the split rows are read with.
skip_on_cran()

.l2_q <- function(expr) suppressMessages(suppressWarnings(expr))
.l2_warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
.l2_sum <- function(x, measure = "g") {
  .l2_q(summary(.l2_q(convert_df(x, measure = measure, verbose = FALSE))))
}
# Hedges' g and its SE with the pooled SD (Borenstein's variance), by hand
.l2_g <- function(m1, s1, n1, m2, s2, n2) {
  m1 <- unname(m1); s1 <- unname(s1); m2 <- unname(m2); s2 <- unname(s2)
  df <- n1 + n2 - 2
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / df)
  d <- (m1 - m2) / sp
  J <- exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
  c(g = J * d, se = J * sqrt(1 / n1 + 1 / n2 + d^2 / (2 * (n1 + n2))))
}
# the Cochrane composite of two arms (Table 6.5.a), by hand
.l2_coch <- function(n, m, s) {
  N <- sum(n); M <- sum(n * m) / N
  c(N = N, M = M, S = sqrt(((n[1] - 1) * s[1]^2 + (n[2] - 1) * s[2]^2 +
                              n[1] * n[2] / N * (m[1] - m[2])^2) / (N - 1)))
}

test_that("gE-04 (Q-L2-2): the split converts each row's quartiles at that row's size and names a size left empty, the pooled row at the size of the row that gives it", {
  qd <- function(nn) data.frame(study_id = "S", pool_side = "exp", n_exp = c(30, 25), mean_exp = c(12, 14),
                                mean_sd_exp = c(3, 3.5), n_nexp = nn, q1_nexp = 8, med_nexp = 10, q3_nexp = 12.5)
  # the control converted at its undivided n = 30 (the median routes' own estimators), then read at 15
  cv <- .mean_sd_from_quarts(8, 10, 12.5, 30, method = "luo")
  ref <- es_from_means_sd(n_exp = c(30, 25), mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5), n_nexp = 15,
                          mean_nexp = cv$mean, mean_sd_nexp = cv$sd)
  # and by hand: Luo's mean, Wan's SD = IQR / 1.292, the expected IQR of 4Q + 1 normal values at
  # Q = ceiling(29 / 4) = 8 (Wan et al. 2014, Table 2); the closed approximation of that constant,
  # 2 qnorm((0.75 n - 0.125) / (n + 0.25)) = 1.2847 at n = 30, gives 0.5642 / 1.0699, the fiche's
  w <- 0.7 + 0.39 / 30
  m_h <- w * (8 + 12.5) / 2 + (1 - w) * 10
  s_h <- (12.5 - 8) / 1.292
  expect_equal(c(.l2_g(12, 3, 30, m_h, s_h, 15)[["g"]], .l2_g(14, 3.5, 25, m_h, s_h, 15)[["g"]]), ref$g,
               tolerance = 1e-10)
  expect_equal(ref$g, c(0.565422, 1.07213), tolerance = 1e-5)
  # the size on both rows: both rows converted at 30 and split to 15, no warning on empty cells
  r <- .l2_warns(pool_arms(qd(c(30, 30)), "study_id", "pool_side", method = "split"))
  expect_equal(r$value$n_nexp, c(15, 15))
  expect_equal(r$value$mean_sd_nexp, rep(cv$sd, 2), tolerance = 1e-12)
  expect_false(any(grepl("enter them on every row", r$w, fixed = TRUE)))
  s <- .l2_sum(r$value)
  expect_equal(s$es_crude, ref$g, tolerance = 1e-10)
  expect_equal(s$se_crude, ref$g_se, tolerance = 1e-10)
  # the size on one row only: the other row is read as entered (no size, no conversion, no
  # estimate), and the warning names the size it leaves empty
  for (j in 1:2) {
    nn <- c(30, 30); nn[j] <- NA
    r <- .l2_warns(pool_arms(qd(nn), "study_id", "pool_side", method = "split"))
    other <- 3 - j
    expect_true(is.na(r$value$n_nexp[j]) && is.na(r$value$mean_nexp[j]), info = paste("row", j))
    expect_equal(r$value$n_nexp[other], 15, info = paste("row", j))
    expect_true(any(grepl(paste0("row ", j, " leaves 'n_nexp' of the shared arm empty while row ", other,
                                 " gives it"), r$w, fixed = TRUE)), info = paste("row", j))
    expect_true(any(grepl("enter them on every row", r$w, fixed = TRUE)), info = paste("row", j))
    expect_false(any(grepl("no sample size", r$w, fixed = TRUE)), info = paste("row", j))
    s <- .l2_sum(r$value)
    expect_true(is.na(s$es_crude[j]), info = paste("row", j))
    expect_equal(s$es_crude[other], ref$g[other], tolerance = 1e-10, info = paste("row", j))
  }
  # two different sizes: each row converts its quartiles at its own size and divides that size
  cv32 <- .mean_sd_from_quarts(8, 10, 12.5, 32, method = "luo")
  r <- .l2_warns(pool_arms(qd(c(32, 30)), "study_id", "pool_side", method = "split"))
  expect_equal(r$value$n_nexp, c(16, 15))
  expect_equal(r$value$mean_sd_nexp, c(cv32$sd, cv$sd), tolerance = 1e-12)
  ref32 <- es_from_means_sd(n_exp = 30, mean_exp = 12, mean_sd_exp = 3, n_nexp = 16,
                            mean_nexp = cv32$mean, mean_sd_nexp = cv32$sd)
  expect_equal(.l2_sum(r$value)$es_crude, c(ref32$g, ref$g[2]), tolerance = 1e-10)
  expect_true(any(grepl("'n_nexp' differs across arms of study 'S' (32, 30). The split divides the value of each row",
                        r$w, fixed = TRUE)))
  # pool: the quartiles on row 1, the size on row 2 only (no estimate before)
  dq <- qd(c(NA, 30)); dq$q1_nexp <- c(8, NA); dq$med_nexp <- c(10, NA); dq$q3_nexp <- c(12.5, NA)
  p <- .l2_q(pool_arms(dq, "study_id", "pool_side", method = "pool"))
  expect_equal(p$n_nexp, 30)
  expect_equal(p$mean_nexp, cv$mean, tolerance = 1e-12)
  expect_equal(p$mean_sd_nexp, cv$sd, tolerance = 1e-12)
  cc <- .l2_coch(c(30, 25), c(12, 14), c(3, 3.5))
  expect_equal(.l2_sum(p)$es_crude, unname(.l2_g(cc["M"], cc["S"], 55, cv$mean, cv$sd, 30)["g"]),
               tolerance = 1e-10)
})

test_that("gE-01: an error bar of zero or negative width given by one end is read as missing and named, every arm or nothing", {
  base <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                     plot_mean_exp = c(12, 14), plot_mean_nexp = 10, plot_mean_sd_up_nexp = 13.2)
  # the upper end equal to the plotted mean, the lower end blank (the fiche): an SD of 0
  d <- base; d$plot_mean_sd_up_exp <- c(12, 17.5)
  r <- .l2_warns(pool_arms(d, "study_id", "pool_side"))
  expect_true(is.na(r$value$plot_mean_sd_up_exp))
  expect_true(any(grepl("'plot_mean_sd_up_exp' = 12 beside 'plot_mean_exp' = 12, a half-width of 0 (row 1)",
                        r$w, fixed = TRUE)))
  expect_true(is.na(.l2_sum(r$value)$es_crude))          # it was g = 1.0436
  # the same arm alone: convert_df() reads that SD of 0 as missing too
  one <- data.frame(n_exp = 20, n_nexp = 30, plot_mean_exp = 12, plot_mean_sd_up_exp = 12,
                    plot_mean_nexp = 10, plot_mean_sd_up_nexp = 13.2)
  expect_true(is.na(.l2_sum(one)$es_crude))
  # the lower end alone, an SE bar, an ANCOVA SD bar, two ends the wrong way round
  d2 <- base; d2$plot_mean_sd_lo_exp <- c(12, 10.5)
  r2 <- .l2_warns(pool_arms(d2, "study_id", "pool_side"))
  expect_true(is.na(r2$value$plot_mean_sd_lo_exp))
  expect_true(any(grepl("'plot_mean_sd_lo_exp' = 12 beside 'plot_mean_exp' = 12", r2$w, fixed = TRUE)))
  d3 <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                   plot_mean_exp = c(12, 14), plot_mean_se_up_exp = c(12, 14.7),
                   plot_mean_nexp = 10, plot_mean_se_up_nexp = 10.6)
  r3 <- .l2_warns(pool_arms(d3, "study_id", "pool_side"))
  expect_true(is.na(r3$value$plot_mean_se_up_exp))
  expect_true(any(grepl("'plot_mean_se_up_exp' = 12 beside 'plot_mean_exp' = 12", r3$w, fixed = TRUE)))
  expect_true(is.na(.l2_sum(r3$value)$es_crude))
  d4 <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30, cov_outcome_r = 0.5,
                   plot_ancova_mean_exp = c(12, 14), plot_ancova_mean_sd_up_exp = c(12, 17.5),
                   plot_ancova_mean_nexp = 10, plot_ancova_mean_sd_up_nexp = 13.2)
  r4 <- .l2_warns(pool_arms(d4, "study_id", "pool_side"))
  expect_true(is.na(r4$value$plot_ancova_mean_sd_up_exp))
  expect_true(any(grepl("'plot_ancova_mean_sd_up_exp' = 12 beside 'plot_ancova_mean_exp' = 12", r4$w, fixed = TRUE)))
  d5 <- base; d5$plot_mean_sd_lo_exp <- c(14, 10.5); d5$plot_mean_sd_up_exp <- c(10, 17.5)
  r5 <- .l2_warns(pool_arms(d5, "study_id", "pool_side"))
  expect_true(is.na(r5$value$plot_mean_sd_up_exp))
  expect_true(any(grepl("a mean half-width of -2 (row 1)", r5$w, fixed = TRUE)))
  # the warning names the cause in its general sentence
  expect_true(any(grepl("an error bar of zero or negative width", r$w, fixed = TRUE)))
  # a one-ended bar above the mean is still pooled: SD 2.5 beside 3.5 (Cochrane by hand)
  d6 <- base; d6$plot_mean_sd_up_exp <- c(14.5, 17.5)
  p6 <- .l2_q(pool_arms(d6, "study_id", "pool_side"))
  cc <- .l2_coch(c(20, 25), c(12, 14), c(2.5, 3.5))
  expect_equal(p6$plot_mean_sd_up_exp - p6$plot_mean_exp, unname(cc["S"]), tolerance = 1e-10)
  expect_equal(.l2_sum(p6)$es_crude, unname(.l2_g(cc["M"], cc["S"], 45, 10, 3.2, 30)["g"]), tolerance = 1e-10)
  # under split the same bar is named as well (one rule for both methods), the row keeps its own arm
  rs <- .l2_warns(pool_arms(d, "study_id", "pool_side", method = "split"))
  expect_true(is.na(rs$value$plot_mean_sd_up_exp[1]))
  expect_true(any(grepl("'plot_mean_sd_up_exp' = 12 beside 'plot_mean_exp' = 12", rs$w, fixed = TRUE)))
})

test_that("gE-02: the SD (or SE) of an arm given by an error bar is the mean of its two half-widths, as convert_df() reads it", {
  d <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                  plot_mean_exp = c(12, 14), plot_mean_sd_lo_exp = c(9, 10.5), plot_mean_sd_up_exp = c(14, 17.5),
                  plot_mean_nexp = 10, plot_mean_sd_lo_nexp = 6.8, plot_mean_sd_up_nexp = 13.2)
  p <- .l2_q(pool_arms(d, "study_id", "pool_side"))
  cc <- .l2_coch(c(20, 25), c(12, 14), c(2.5, 3.5))   # 9 / 12 / 14 is an SD of 2.5, not 2
  expect_equal(p$plot_mean_sd_up_exp - p$plot_mean_exp, unname(cc["S"]), tolerance = 1e-10)
  expect_equal(unname(cc["S"]), 3.2235, tolerance = 1e-4)
  s <- .l2_sum(p)
  expect_equal(s$es_crude, unname(.l2_g(cc["M"], cc["S"], 45, 10, 3.2, 30)["g"]), tolerance = 1e-10)
  expect_equal(s$es_crude, 0.9580, tolerance = 1e-4)        # it was 0.9863
  # the SE bars: each arm's SE is the mean of its two half-widths, its SD SE x sqrt(n)
  ds <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                   plot_mean_exp = c(12, 14), plot_mean_se_lo_exp = c(11.4, 13.2), plot_mean_se_up_exp = c(12.4, 14.6),
                   plot_mean_nexp = 10, plot_mean_se_lo_nexp = 9.4, plot_mean_se_up_nexp = 10.6)
  ps <- .l2_q(pool_arms(ds, "study_id", "pool_side"))
  cs <- .l2_coch(c(20, 25), c(12, 14), c(0.5 * sqrt(20), 0.7 * sqrt(25)))
  expect_equal(ps$plot_mean_se_up_exp - ps$plot_mean_exp, unname(cs["S"]) / sqrt(45), tolerance = 1e-10)
  # the reading of the pooling is the route's own: for a bar on both arms, the SD the route reads is
  # md / d (equal SDs, so the pooled SD is that SD)
  set.seed(20261117)
  for (k in 1:40) {
    m <- round(runif(1, 5, 20), 1)
    lo <- if (k %% 4 == 1) NA_real_ else m - round(runif(1, 0.5, 4), 1)
    up <- if (k %% 4 == 2) NA_real_ else m + round(runif(1, 0.5, 4), 1)
    rt <- es_from_plot_means(n_exp = 20, n_nexp = 20, plot_mean_exp = m + 3, plot_mean_nexp = m,
                             plot_mean_sd_lo_exp = lo + 3, plot_mean_sd_up_exp = up + 3,
                             plot_mean_sd_lo_nexp = lo, plot_mean_sd_up_nexp = up)
    # one reading for the route and the pooling since the integration (.bar_half_width()), checked
    # against the route and against the mean of the half-widths shown, written by hand
    hand <- mean(c(m - lo, up - m), na.rm = TRUE)
    expect_equal(.bar_half_width(m, lo, up), 3 / rt$d, tolerance = 1e-10, info = paste(lo, m, up))
    expect_equal(.bar_half_width(m, lo, up), hand, tolerance = 1e-12, info = paste(lo, m, up))
  }
})

test_that("gE-05 (Q-L2-2): the split reads each row as entered, takes nothing from another row, and names what a row leaves empty", {
  d <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(30, 25), mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5),
                  n_nexp = 30, mean_nexp = c(10, NA), mean_sd_nexp = c(3.2, NA))
  r <- .l2_warns(pool_arms(d, "study_id", "pool_side", method = "split"))
  expect_equal(r$value$mean_nexp, c(10, NA))
  expect_equal(r$value$mean_sd_nexp, c(3.2, NA))
  expect_true(any(grepl(paste0("Study 'S': row 2 leaves 'mean_nexp', 'mean_sd_nexp' of the shared arm empty while row 1 ",
                               "gives them. Each row of a split is read as entered, so these values are not taken ",
                               "from another row: enter them on every row."), r$w, fixed = TRUE)))
  s <- .l2_sum(r$value)
  h1 <- .l2_g(12, 3, 30, 10, 3.2, 15)
  expect_equal(s$es_crude[1], unname(h1["g"]), tolerance = 1e-10)
  expect_true(is.na(s$es_crude[2]))                                   # what the warning says
  # entered on both rows: no warning, row 2's g by hand (1.1556)
  d1 <- d; d1$mean_nexp <- 10; d1$mean_sd_nexp <- 3.2
  r1 <- .l2_warns(pool_arms(d1, "study_id", "pool_side", method = "split"))
  expect_false(any(grepl("enter them on every row", r1$w, fixed = TRUE)))
  expect_equal(.l2_sum(r1$value)$es_crude[2], unname(.l2_g(14, 3.5, 25, 10, 3.2, 15)["g"]), tolerance = 1e-10)
  # a row that gives its own value keeps it (Q-K5-1), and its empty SD is named
  d2 <- d; d2$mean_nexp <- c(10, 11)
  r2 <- .l2_warns(pool_arms(d2, "study_id", "pool_side", method = "split"))
  expect_equal(r2$value$mean_nexp, c(10, 11))
  expect_equal(r2$value$mean_sd_nexp, c(3.2, NA))
  expect_true(any(grepl("row 2 leaves 'mean_sd_nexp' of the shared arm empty while row 1 gives it", r2$w, fixed = TRUE)))
  # the size on row 1, the cells on row 2: each row divides what it gives
  db <- data.frame(study_id = "S", pool_side = "exp", n_exp = 40, n_cases_exp = c(12, 9), n_controls_exp = c(28, 31),
                   n_nexp = c(40, NA), n_cases_nexp = c(NA, 8), n_controls_nexp = c(NA, 32))
  rb <- .l2_warns(pool_arms(db, "study_id", "pool_side", method = "split"))
  expect_equal(rb$value$n_nexp, c(20, NA))
  expect_equal(rb$value$n_cases_nexp, c(NA, 4))
  expect_equal(rb$value$n_controls_nexp, c(NA, 16))
  expect_true(any(grepl("row 1 leaves 'n_cases_nexp', 'n_controls_nexp' of the shared arm empty while row 2 gives them",
                        rb$w, fixed = TRUE) & grepl("row 2 leaves 'n_nexp'", rb$w, fixed = TRUE)))
  sb <- .l2_sum(rb$value, "rr")
  expect_true(is.na(sb$es_crude[1]))
  expect_equal(sb$es_crude[2], (9 / 40) / (4 / 20), tolerance = 1e-10)
  # the person-time on row 2 only: row 1 has no rate of the shared arm
  dt <- data.frame(study_id = "S", pool_side = "exp", n_cases_exp = c(12, 9), time_exp = c(100, 90),
                   n_cases_nexp = 8, time_nexp = c(NA, 180))
  rt <- .l2_warns(pool_arms(dt, "study_id", "pool_side", method = "split"))
  expect_equal(rt$value$time_nexp, c(NA, 90))
  expect_equal(rt$value$n_cases_nexp, c(4, 4))
  st <- .l2_sum(rt$value, "irr")
  expect_true(is.na(st$es_crude[1]))
  expect_equal(st$es_crude[2], (9 / 90) / (4 / 90), tolerance = 1e-10)
  # an SE of the shared arm on both rows, its size on row 2 only: row 2 rescaled to n = 15, row 1
  # not divided, so its SE cannot be rescaled and is set to NA (named), no estimate there
  d4 <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(30, 25), mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5),
                   n_nexp = c(NA, 30), mean_nexp = 10, mean_se_nexp = 3.2 / sqrt(30))
  r4 <- .l2_warns(pool_arms(d4, "study_id", "pool_side", method = "split"))
  expect_equal(r4$value$mean_se_nexp, c(NA, 3.2 / sqrt(15)), tolerance = 1e-12)
  expect_true(any(grepl("the split cannot divide the shared arm on a row that gives no size of it ('n_nexp')",
                        r4$w, fixed = TRUE) & grepl("'mean_se_nexp' on row 1", r4$w, fixed = TRUE)))
  s4 <- .l2_sum(r4$value)
  expect_true(is.na(s4$es_crude[1]))
  expect_equal(s4$es_crude[2], unname(.l2_g(14, 3.5, 25, 10, 3.2, 15)["g"]), tolerance = 1e-10)
  # the pooled row still reads the shared arm on the first row that gives it (unchanged)
  pp <- .l2_q(pool_arms(d, "study_id", "pool_side", method = "pool"))
  expect_equal(c(pp$mean_nexp, pp$mean_sd_nexp), c(10, 3.2))
})

test_that("gE-06: the warning on sizes of 0 or fewer says what the pooling and the split do with the shared arm", {
  d <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(40, 40), n_cases_exp = c(12, 9),
                  n_controls_exp = c(28, 31), n_nexp = c(0, 40), n_cases_nexp = 8, n_controls_nexp = 32)
  r <- .l2_warns(pool_arms(d, "study_id", "pool_side", method = "split"))
  sz <- grep("Sample sizes of 0 or fewer", r$w, value = TRUE)
  expect_length(sz, 1)
  expect_false(grepl("is not divided", sz, fixed = TRUE))
  # re-pinned by fB-05 of the third correction round (fix3/M4/repins.md): the shared arm of row 1 has its
  # 2x2 cells, which the split divides and from which convert_df() takes its size, so it does not "keep no
  # size"; the sentence of a shared arm without cells is checked below on the same rows without them
  expect_true(grepl(paste0("The split reads each row as entered and takes no size from another row, so the shared ",
                           "arm has no size of its own on this row ('n_nexp' of row 1), and convert_df() takes its ",
                           "size from the 2x2 cells that the split divides."), sz, fixed = TRUE))
  expect_false(grepl("keeps no size", sz, fixed = TRUE))
  # what the text says is what is done (Q-L2-2): row 1 keeps no size of the shared arm, each row
  # divides its own counts (4 / 16), from which convert_df() derives the size of 20 again
  expect_equal(r$value$n_nexp, c(NA, 20))
  expect_equal(r$value$n_cases_nexp, c(4, 4))
  expect_equal(.l2_sum(r$value, "rr")$es_crude, c((12 / 40) / (4 / 20), (9 / 40) / (4 / 20)), tolerance = 1e-10)
  # the size read as missing is not named again as a cell left empty
  expect_false(any(grepl("leaves 'n_nexp'", r$w, fixed = TRUE)))
  # pool: the shared arm is not "pooled as an arm that does not report its size"
  rp <- .l2_warns(pool_arms(d, "study_id", "pool_side", method = "pool"))
  szp <- grep("Sample sizes of 0 or fewer", rp$w, value = TRUE)
  expect_false(grepl("pooled as an arm that does not report its size", szp, fixed = TRUE))
  expect_true(grepl("The shared arm takes the size another row of its study gives ('n_nexp' = 40 of row 2 for row 1).", szp, fixed = TRUE))
  expect_equal(rp$value$n_nexp, 40)
  expect_equal(.l2_sum(rp$value, "rr")$es_crude, (21 / 80) / (8 / 40), tolerance = 1e-10)
  # an arm of the side with several arms: pooled without its size (every arm or nothing)
  dc <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(0, 25), mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5),
                   n_nexp = 30, mean_nexp = 10, mean_sd_nexp = 3.2)
  rc <- .l2_warns(pool_arms(dc, "study_id", "pool_side", method = "pool"))
  szc <- grep("Sample sizes of 0 or fewer", rc$w, value = TRUE)
  expect_true(grepl("An arm of the side with several arms is pooled as an arm that does not report its size.", szc, fixed = TRUE))
  expect_true(is.na(rc$value$n_exp) && is.na(rc$value$mean_exp))
  # no row gives the shared size: said, and nothing is divided
  dn <- d; dn$n_nexp <- c(0, -3)
  rn <- .l2_warns(pool_arms(dn, "study_id", "pool_side", method = "split"))
  szn <- grep("Sample sizes of 0 or fewer", rn$w, value = TRUE)
  # re-pinned by fB-05 (fix3/M4/repins.md): the shared 2x2 cells of 8 / 32 give convert_df() the size
  expect_true(grepl("so the shared arm has no size of its own on these rows ('n_nexp' of row 1, 'n_nexp' of row 2), and convert_df() takes its size from the 2x2 cells that the split divides.",
                    szn, fixed = TRUE))
  expect_true(all(is.na(rn$value$n_nexp)))
  # under pool, a shared size no row gives validly: the pooled row's cells give 40
  rpn <- .l2_warns(pool_arms(dn, "study_id", "pool_side", method = "pool"))
  expect_true(any(grepl("No other row of the study gives a size of the shared arm for 'n_nexp' of row 1, 'n_nexp' of row 2, so convert_df() takes the size of that arm from the 2x2 cells of the pooled row (40).",
                        rpn$w, fixed = TRUE)))
  # the same rows without the shared 2x2 cells: no size at all, and the two sentences say so
  dn0 <- dn; dn0$n_cases_nexp <- NA_real_; dn0$n_controls_nexp <- NA_real_
  rn0 <- .l2_warns(pool_arms(dn0, "study_id", "pool_side", method = "split"))
  expect_true(any(grepl("so the shared arm keeps no size on these rows ('n_nexp' of row 1, 'n_nexp' of row 2).",
                        rn0$w, fixed = TRUE)))
  rpn0 <- .l2_warns(pool_arms(dn0, "study_id", "pool_side", method = "pool"))
  expect_true(any(grepl("No other row of the study gives a size of the shared arm for 'n_nexp' of row 1, 'n_nexp' of row 2, so that arm has none.",
                        rpn0$w, fixed = TRUE)))
  # a total of 0: rebuilt from the two group sizes
  dt <- d; dt$n_nexp <- 40; dt$n_sample <- c(0, 80)
  rt <- .l2_warns(pool_arms(dt, "study_id", "pool_side", method = "split"))
  expect_true(any(grepl("A total is rebuilt from the two group sizes where both are known.", rt$w, fixed = TRUE)))
  expect_equal(rt$value$n_sample, c(60, 60))
  # the sister sentence of the values read as missing, under pool: the shared arm reads them on a
  # row that gives them (its SD of 0 on row 1, 3.2 on row 2: the pooled row takes 3.2)
  dv <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(30, 25), mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5),
                   n_nexp = 30, mean_nexp = 10, mean_sd_nexp = c(0, 3.2))
  rv <- .l2_warns(pool_arms(dv, "study_id", "pool_side", method = "pool"))
  expect_equal(rv$value$mean_sd_nexp, 3.2)
  expect_true(any(grepl("the shared arm takes them from a row of the study that gives them", rv$w, fixed = TRUE)))
  expect_false(any(grepl("the arm is pooled as an arm that does not report them", rv$w, fixed = TRUE)))
  # under split, each row as entered: row 1 keeps no SD of the shared arm, and the text says so
  rvs <- .l2_warns(pool_arms(dv, "study_id", "pool_side", method = "split"))
  expect_equal(rvs$value$mean_sd_nexp, c(NA, 3.2))
  expect_true(any(grepl("each row is split as entered, without them, since the split takes no value of the shared arm from another row",
                        rvs$w, fixed = TRUE)))
  expect_false(any(grepl("are read on a row of the study that gives them", rvs$w, fixed = TRUE)))
})

test_that("gE-07 (Q-L2-1): an arm converted to an SD of 0 keeps the quantiles that give it, and its comparison keeps its estimate", {
  d <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), q1_exp = c(0, 1), med_exp = c(0, 3),
                  q3_exp = c(0, 6), n_nexp = 40, q1_nexp = 2, med_nexp = 5, q3_nexp = 9)
  c1 <- .mean_sd_from_quarts(0, 0, 0, 20, method = "luo"); c2 <- .mean_sd_from_quarts(1, 3, 6, 25, method = "luo")
  cc <- .mean_sd_from_quarts(2, 5, 9, 40, method = "luo")
  expect_equal(c(c1$mean, c1$sd), c(0, 0))
  # what the median route keeps: the SD of 0 of one group, the control converted at 40 and read at 20
  ref <- es_from_means_sd(n_exp = c(20, 25), mean_exp = c(c1$mean, c2$mean), mean_sd_exp = c(0, c2$sd), n_nexp = 20,
                          mean_nexp = cc$mean, mean_sd_nexp = cc$sd)
  # by hand: Luo's means, Wan's SDs = IQR / the expected IQR of 4Q + 1 normal values (Wan et al.
  # 2014, Table 2) at Q = ceiling((n - 1) / 4), 1.303 for the control at n = 40 (Q = 10) and 1.274
  # for arm 2 at n = 25 (Q = 6), then Hedges' g with the control read at its divided n = 20
  luo <- function(q1, m, q3, n) { w <- 0.7 + 0.39 / n; w * (q1 + q3) / 2 + (1 - w) * m }
  m0 <- luo(2, 5, 9, 40); s0 <- (9 - 2) / 1.303
  g_h <- c(.l2_g(0, 0, 20, m0, s0, 20)[["g"]], .l2_g(luo(1, 3, 6, 25), (6 - 1) / 1.274, 25, m0, s0, 20)[["g"]])
  expect_equal(ref$g, g_h, tolerance = 1e-10)
  expect_equal(g_h, c(-1.381611, -0.424627), tolerance = 1e-6)
  # the fiche's -1.37897 took the closed approximation 2 qnorm((0.75 n - 0.125) / (n + 0.25)) =
  # 1.3005 of the table's 1.303 at n = 40 (the SD 5.3825 for 5.3722)
  s0c <- (9 - 2) / (2 * qnorm((0.75 * 40 - 0.125) / (40 + 0.25)))
  expect_equal(.l2_g(0, 0, 20, m0, s0c, 20)[["g"]], -1.37897, tolerance = 1e-5)
  r <- .l2_warns(pool_arms(d, "study_id", "pool_side", method = "split", verbose = FALSE))
  expect_false(any(grepl("has an SD of 0", r$w, fixed = TRUE)))
  # the equal quartiles stay beside the SD of 0 (the condition under which convert_df() keeps it)
  expect_equal(r$value$mean_sd_exp[1], 0)
  expect_equal(c(r$value$q1_exp[1], r$value$q3_exp[1]), c(0, 0))
  s <- .l2_sum(r$value)
  expect_equal(s$es_crude, ref$g, tolerance = 1e-10)
  expect_equal(s$se_crude, ref$g_se, tolerance = 1e-10)
  # the shared arm without spread under split: its equal quartiles stay on the divided rows, exact
  # at any size, and both comparisons keep their estimate
  dz <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5),
                   n_nexp = 40, q1_nexp = 0, med_nexp = 0, q3_nexp = 0)
  rz <- .l2_warns(pool_arms(dz, "study_id", "pool_side", method = "split"))
  expect_equal(rz$value$mean_sd_nexp, c(0, 0))
  expect_equal(rz$value$q1_nexp, c(0, 0))
  expect_equal(rz$value$q3_nexp, c(0, 0))
  refz <- es_from_means_sd(n_exp = c(20, 25), mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5), n_nexp = 20,
                           mean_nexp = 0, mean_sd_nexp = 0)
  expect_equal(.l2_sum(rz$value)$es_crude, refz$g, tolerance = 1e-10)
  # pool: the arm of SD 0 enters the Cochrane SD and the pooled row has its estimate
  rp <- .l2_warns(pool_arms(d, "study_id", "pool_side", method = "pool"))
  expect_false(any(grepl("has an SD of 0", rp$w, fixed = TRUE)))
  N <- 45; M <- (20 * c1$mean + 25 * c2$mean) / N
  S <- sqrt((24 * c2$sd^2 + 20 * 25 / N * (c1$mean - c2$mean)^2) / (N - 1))
  expect_equal(.l2_sum(rp$value)$es_crude, unname(.l2_g(M, S, 45, cc$mean, cc$sd, 40)["g"]), tolerance = 1e-10)
  # pool, a shared arm of equal quartiles: the pooled row keeps them beside its SD of 0
  rpz <- .l2_warns(pool_arms(dz, "study_id", "pool_side", method = "pool"))
  expect_equal(c(rpz$value$mean_sd_nexp, rpz$value$q1_nexp, rpz$value$q3_nexp), c(0, 0, 0))
  cz <- .l2_coch(c(20, 25), c(12, 14), c(3, 3.5))
  refpz <- es_from_means_sd(n_exp = 45, mean_exp = cz[["M"]], mean_sd_exp = cz[["S"]], n_nexp = 40,
                            mean_nexp = 0, mean_sd_nexp = 0)
  expect_equal(.l2_sum(rpz$value)$es_crude, refpz$g, tolerance = 1e-10)
  # pool, every pooled arm without spread at one value: the pooled arm too, its quartiles written
  da <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), q1_exp = 2, med_exp = 2, q3_exp = 2,
                   n_nexp = 40, mean_nexp = 5, mean_sd_nexp = 3)
  rpa <- .l2_warns(pool_arms(da, "study_id", "pool_side", method = "pool"))
  expect_equal(c(rpa$value$mean_exp, rpa$value$mean_sd_exp, rpa$value$q1_exp, rpa$value$q3_exp), c(2, 0, 2, 2))
  refa <- es_from_means_sd(n_exp = 45, mean_exp = 2, mean_sd_exp = 0, n_nexp = 40, mean_nexp = 5, mean_sd_nexp = 3)
  expect_equal(.l2_sum(rpa$value)$es_crude, refa$g, tolerance = 1e-10)
  # an SD of 0 entered beside equal quartiles is not read as missing by pool_arms() either, as
  # convert_df() keeps it; without the quartiles it still is (hC-04)
  de <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 25), mean_exp = c(0, 3), mean_sd_exp = c(0, 3.5),
                   q1_exp = c(0, NA), q3_exp = c(0, NA), n_nexp = 30, mean_nexp = 5, mean_sd_nexp = 3)
  re <- .l2_warns(pool_arms(de, "study_id", "pool_side", method = "pool"))
  expect_false(any(grepl("'mean_sd_exp' = 0 (row 1)", re$w, fixed = TRUE)))
  ce <- .l2_coch(c(20, 25), c(0, 3), c(0, 3.5))
  expect_equal(re$value$mean_sd_exp, ce[["S"]], tolerance = 1e-12)
  de$q1_exp <- NULL; de$q3_exp <- NULL
  expect_true(any(grepl("'mean_sd_exp' = 0 (row 1)", .l2_warns(pool_arms(de, "study_id", "pool_side"))$w, fixed = TRUE)))
})
