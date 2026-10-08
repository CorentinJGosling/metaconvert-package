## =============================================================================
## THE RELIABILITY TABLES OF README.md, REBUILT FROM THE AGGREGATES
##
## Every table in the README's sections on studies 10 to 14 is computed here from the
## CSV in data/aggregated/ it reports, and pinned like the study-09 tables: the README
## carries a `<!-- pinned: id -->` marker above it, published_table() in
## 08_published_numbers.R dispatches the ids below to these functions, and
## tests/test-published-numbers.R compares each table with its recipe. To rebuild one:
##
##     source("run_all.R"); published_table("study14a-pi-coverage")
##
## reliability_paired() is the other half: the paired difference between two methods of
## a run_study() part (10c calibration, 13a, 13b) needs every replication of both
## methods, which the aggregates do not keep, so it reads data/raw/ (regenerable, not
## versioned: run the study first). It replaces the one-off audit script that printed
## those differences for the README's prose.
##
## PROVENANCE. Listed in PROVENANCE_EXCLUDED (07_provenance.R): this file only READS
## aggregates, so it cannot change one, and its references to 08_published_numbers.R
## must not make that file a dependency of every aggregate.
## =============================================================================

#' The pinned reliability tables: id -> the document each lives in
reliability_table_ids <- function() {
  ids <- c("study10a-coverage", "study11a-by-k", "study11a-by-format", "study11b-loadings",
           "study11e-predictors", "study11e-bands", "study12a-i2", "study12b-i2",
           "study13a-retest", "study13b-alpha", "study13c-pooled-sdc",
           "study14a-pi-coverage", "study14b-shares")
  stats::setNames(rep("README.md", length(ids)), ids)
}

#' Recompute one pinned reliability table from its aggregate
reliability_table <- function(id) {
  f <- switch(id,
    "study10a-coverage"    = .rt_10a,
    "study11a-by-k"        = .rt_11a_by_k,
    "study11a-by-format"   = .rt_11a_by_format,
    "study11b-loadings"    = .rt_11b,
    "study11e-predictors"  = .rt_11e_predictors,
    "study11e-bands"       = .rt_11e_bands,
    "study12a-i2"          = .rt_12a,
    "study12b-i2"          = .rt_12b,
    "study13a-retest"      = .rt_13a,
    "study13b-alpha"       = .rt_13b,
    "study13c-pooled-sdc"  = .rt_13c,
    "study14a-pi-coverage" = .rt_14a,
    "study14b-shares"      = .rt_14b,
    stop("no recipe for reliability table '", id, "'"))
  f()
}


## ---- helpers -----------------------------------------------------------------

.rt_read <- function(f) utils::read.csv(dir_agg(f), stringsAsFactors = FALSE)

## The typographic characters of the tables, built so this file stays ASCII.
.RT_DASH  <- intToUtf8(0x2013)     # en dash, in ranges
.RT_ARROW <- intToUtf8(0x2192)     # right arrow, "as n grows"
.RT_ALPHA <- intToUtf8(0x3B1)
.RT_TAU   <- intToUtf8(0x3C4)
.RT_CHI2  <- paste0(intToUtf8(0x3C7), intToUtf8(0xB2))

## fixed decimals, and never a "-0.000" for a value that rounds to zero
.rt_f <- function(x, d) formatC(ifelse(abs(x) < 0.5 * 10^-d, 0, x), format = "f", digits = d)

## a range "lo<dash>hi" at d decimals, collapsed to one value when both print alike
.rt_range <- function(x, d, suffix = "") {
  lo <- .rt_f(min(x), d); hi <- .rt_f(max(x), d)
  if (identical(lo, hi)) paste0(lo, suffix) else paste0(lo, .RT_DASH, hi, suffix)
}

## a proportion printed without its leading zero (".962"), as in the coverage literature
.rt_p <- function(x, d = 3) sub("^0[.]", ".", .rt_f(x, d))

## one value of a run_meta_study() long file
.rt_meta <- function(d, method, metric, vs = NA, field = "value") {
  sel <- d$method == method & d$metric == metric &
    (if (is.na(vs)) is.na(d$vs) else (!is.na(d$vs) & d$vs == vs))
  d[[field]][sel]
}


## ---- study 10 ----------------------------------------------------------------

## 10a: the agreement ICC's closed-form interval, k = 2, ICC 0.8, rater variance half
## the non-subject variance; and the control without rater variance
.rt_10a <- function() {
  d <- .rt_read("10a_icc_agreement_coverage_nrep1000.csv")
  d <- d[d$method == "agreement" & d$target == "population" & d$k == 2 & d$icc == 0.8, ]
  a <- d[d$rater_share == 0.5, ]; a <- a[order(a$n), ]
  z <- d[d$rater_share == 0, ];   z <- z[match(a$n, z$n), ]
  data.frame(n = a$n, `empirical SD` = .rt_f(a$emp_se, 3),
             `95% coverage` = .rt_f(a$coverage, 3), `SE ratio` = .rt_f(a$se_ratio, 3),
             `coverage, no rater variance` = .rt_f(z$coverage, 3),
             check.names = FALSE, stringsAsFactors = FALSE)
}


## ---- study 11 ----------------------------------------------------------------

## 11a: the alpha - omega differential by item count, paired over replications
.rt_11a_by_k <- function() {
  d <- .rt_read("11a_delta_paired_reps1000.csv")
  ks <- sort(unique(d$k))
  data.frame(k = ks,
             `max abs delta se_ratio` = vapply(ks, function(k) .rt_f(max(abs(d$delta_se_ratio[d$k == k])), 3), ""),
             `max abs delta coverage` = vapply(ks, function(k) .rt_f(max(abs(d$delta_coverage[d$k == k])), 3), ""),
             `mean paired r` = vapply(ks, function(k) .rt_f(mean(d$cor_paired[d$k == k]), 3), ""),
             check.names = FALSE, stringsAsFactors = FALSE)
}

## 11a: response format is the axis, at k = 8, n = 200. The excess kurtosis is the exact
## marginal value of the format, not a simulated one.
.rt_11a_by_format <- function() {
  d <- .rt_read("11a_delta_paired_reps1000.csv")
  d <- d[d$k == 8 & d$n == 200, ]
  fm <- .response_formats()
  rows <- c(cont_normal = "continuous normal (bound)", lik5_sym = "5-pt symmetric",
            lik7_skew = "7-pt floor-skew", lik5_skew = "5-pt floor-skew (BAT-like)",
            lik5_sev = "5-pt severe floor (65% bottom)", bin_10 = "binary, 10% endorsement",
            cont_kurt8 = paste0("continuous ", .RT_CHI2, "(1.5) (bound)"))
  kurt <- vapply(names(rows), function(r) {
    f <- fm[[r]]
    if (identical(f$kind, "ordinal")) .rel_moments(f$p)[["exkurt"]]
    else if (is.na(f$df)) 0 else 12 / f$df
  }, numeric(1))
  x <- d[match(names(rows), d$response), ]
  data.frame(format = unname(rows),
             `excess kurtosis` = ifelse(kurt > 0.005, paste0("+", .rt_f(kurt, 2)), .rt_f(kurt, 2)),
             `se_ratio (alpha / omega)` = paste(.rt_f(x$se_ratio_alpha, 3), "/", .rt_f(x$se_ratio_omega, 3)),
             `centred coverage (alpha / omega)` = paste(.rt_p(x$cov_centred_alpha), "/", .rt_p(x$cov_centred_omega)),
             check.names = FALSE, stringsAsFactors = FALSE)
}

## 11b: the omega arm against the loading shape
.rt_11b <- function() {
  d <- .rt_read("11b_loading_shape_nrep1000.csv")
  d <- d[d$method == "omega" & d$target == "centred", ]
  rows <- c(tau_equiv = "tau-equivalent (all .70)",
            congeneric = paste0("congeneric (.40", .RT_DASH, ".90)"),
            extreme = paste0("extreme (.25", .RT_DASH, ".95)"))
  x <- d[match(names(rows), d$shape), ]
  data.frame(loadings = unname(rows),
             `se_ratio omega` = .rt_f(x$se_ratio, 3), `coverage omega` = .rt_p(x$coverage),
             check.names = FALSE, stringsAsFactors = FALSE)
}

## 11e: which reported quantity identifies the variance error c. Spearman's rho is the
## study's own summary (rel_floor_verdict(): within each coefficient x n, then averaged
## over the four); R2 is one regression of log c over all 80 cells.
.rt_11e_predictors <- function() {
  fd <- .rt_read("11e_floor_detector_reps1000.csv")
  vd <- .rt_read("11e_floor_verdict_reps1000.csv")
  lc <- log(fd$c_variance_error)
  r2_c  <- summary(stats::lm(lc ~ C, data = fd))$r.squared
  r2_fp <- summary(stats::lm(lc ~ floor_position, data = fd))$r.squared
  r2_sd <- summary(stats::lm(lc ~ floor_position + sd_over_max, data = fd))$r.squared
  r2_fc <- summary(stats::lm(lc ~ floor_position + C, data = fd))$r.squared
  none <- intToUtf8(0x2014)          # an em dash: not computed for an increment
  data.frame(predictor = c("number of response categories", "floor_position",
                           paste0("+ total-score SD (Bhatia", .RT_DASH, "Davis normalised)"),
                           "+ category count on top of floor_position"),
             `Spearman rho with c` = c(.rt_f(mean(vd$rho_categories), 2),
                                       .rt_f(mean(vd$rho_floor_position), 2), none, none),
             `R2 (log c)` = c(.rt_f(r2_c, 2), .rt_f(r2_fp, 2),
                              sprintf("%s (+%s)", .rt_f(r2_sd, 2), .rt_f(r2_sd - r2_fp, 3)),
                              sprintf("%s (+%s)", .rt_f(r2_fc, 2), .rt_f(r2_fc - r2_fp, 2))),
             check.names = FALSE, stringsAsFactors = FALSE)
}

## 11e: the bands of floor_position that V44 reads, for each coefficient over both n
## (the per-coefficient ranges V44's message quotes)
.rt_11e_bands <- function() {
  fd <- .rt_read("11e_floor_detector_reps1000.csv")
  cut <- c(-Inf, 0.20, 0.28, 0.40, Inf)
  lab <- c("< 0.20", paste0("0.20 ", .RT_DASH, " 0.28"), paste0("0.28 ", .RT_DASH, " 0.40"), "> 0.40")
  b <- cut(fd$floor_position, cut, labels = lab, right = FALSE)
  rng <- function(l, coef, col, d, p = FALSE) {
    x <- fd[[col]][b == l & fd$method == coef]
    f <- if (p) .rt_p else function(v, dd) .rt_f(v, dd)
    paste(f(min(x), d), .RT_DASH, f(max(x), d))
  }
  out <- data.frame(lab,
                    vapply(lab, rng, "", coef = "alpha", col = "c_variance_error", d = 2),
                    vapply(lab, rng, "", coef = "omega", col = "c_variance_error", d = 2),
                    vapply(lab, rng, "", coef = "alpha", col = "coverage_centred", d = 3, p = TRUE),
                    vapply(lab, rng, "", coef = "omega", col = "coverage_centred", d = 3, p = TRUE),
                    vapply(lab, function(l) paste(sort(unique(fd$C[b == l])), collapse = ", "), ""),
                    stringsAsFactors = FALSE, row.names = NULL)
  names(out) <- c("floor_position", "c, alpha", "c, omega", "centred coverage, alpha",
                  "centred coverage, omega", "category counts in band")
  out
}


## ---- study 12 ----------------------------------------------------------------

## 12a: mean I2 (10th-90th percentile) by the true natural-scale range and n
.rt_12a <- function() {
  d <- .rt_read("12a_i2_paradox_reps1000.csv")
  ns <- c(100, 400, 1000, 5000)
  rows <- list(
    list(paste0(.RT_ALPHA, " .83", .RT_DASH, ".87 (negligible)"), "alpha", "narrow"),
    list(paste0(.RT_ALPHA, " .80", .RT_DASH, ".90 (all \"sufficient\")"), "alpha", "wide"),
    list(paste0("d 0.2", .RT_DASH, "0.8 (small to large)"), "smd", "wide"),
    list(paste0("OR 0.75", .RT_DASH, "3.0 (harm to strong benefit)"), "logor", "wide"))
  cell <- function(meas, sp, n) {
    x <- d[d$measure == meas & d$spread == sp & d$n == n, ]
    sprintf("%s (%s%s%s)", .rt_f(.rt_meta(x, "REML_HK", "I2"), 0),
            .rt_f(.rt_meta(x, "REML_HK", "I2_p10"), 0), .RT_DASH,
            .rt_f(.rt_meta(x, "REML_HK", "I2_p90"), 0))
  }
  out <- do.call(rbind, lapply(rows, function(r)
    data.frame(range = r[[1]], t(vapply(ns, function(n) cell(r[[2]], r[[3]], n), "")),
               stringsAsFactors = FALSE)))
  none <- vapply(ns, function(n) {
    x <- d[d$spread == "none" & d$n == n & d$metric == "I2" & is.na(d$vs), "value"]
    .rt_range(x, 0)
  }, "")
  out <- rbind(out, data.frame(range = paste0("none (", .RT_TAU, " = 0), any measure"),
                               t(none), stringsAsFactors = FALSE))
  names(out) <- c("true 95% range", paste("n =", ns))
  out
}

## 12b: I2 manufactured by the within-study variance (tau = 0), ranges over n
.rt_12b <- function() {
  d <- .rt_read("12b_i2_misspecified_reps500.csv")
  rows <- c(cont_normal = "continuous normal (control)", lik5_skew = "5-point, floor-skewed (BAT-like)",
            lik5_sev = "5-point, severe floor (65% bottom)", bin_10 = "binary, 10% endorsement")
  v <- function(r, m) d$value[d$response == r & d$metric == m & is.na(d$vs)]
  data.frame(`response format` = unname(rows),
             `c (measured)` = vapply(names(rows), function(r) .rt_range(v(r, "c_measured"), 2), ""),
             `mean I2` = vapply(names(rows), function(r) .rt_range(v(r, "I2"), 0, "%"), ""),
             `Q rejects at 5%` = vapply(names(rows), function(r) .rt_range(100 * v(r, "Q_reject"), 0, "%"), ""),
             check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
}


## ---- study 13 ----------------------------------------------------------------

## 13a: each route's coverage at n = 30 and n = 1000, and its log-scale bias at n = 1000
.rt_13a <- function() {
  d <- .rt_read("13a_sem_retest_nrep1000.csv")
  d <- d[d$target == "population", ]
  routes <- c(icc_consistency = "SD x sqrt(1 - ICC_C), consistency (SEM_C)",
              sd_diff = "SD of the differences / sqrt(2) (SEM_C)",
              icc_agreement = "SD x sqrt(1 - ICC_A), agreement (SEM_A)",
              icc_agreement_dbar = "sqrt(SD^2 + dbar^2 / 2) x sqrt(1 - ICC_A) (SEM_A)")
  sc <- list(c("fixed", 0.10), c("random", 0.05), c("random", 0.10))
  cell <- function(m, fr, s) {
    x <- d[d$method == m & d$frame == fr & abs(d$share - as.numeric(s)) < 1e-9, ]
    sprintf("%s %s %s (bias %s)", .rt_f(x$coverage[x$n == 30], 2), .RT_ARROW,
            .rt_f(x$coverage[x$n == 1000], 2), .rt_f(x$bias[x$n == 1000], 3))
  }
  out <- data.frame(route = unname(routes),
                    t(vapply(names(routes), function(m)
                      vapply(sc, function(s) cell(m, s[1], s[2]), ""), character(3))),
                    stringsAsFactors = FALSE, row.names = NULL)
  names(out) <- c("route (target)", "fixed shift, s = 0.10", "random occasions, s = 0.05",
                  "random occasions, s = 0.10")
  out
}

## 13b: se_ratio (coverage) ranges over k and n, df = n - 1 against (n - 1)(k - 1)
.rt_13b <- function() {
  d <- .rt_read("13b_sem_alpha_nrep1000.csv")
  d <- d[d$target == "population", ]
  rows <- c(cont_normal = "continuous normal", lik5_sym = "5-point symmetric",
            lik5_skew = "5-point skewed", lik5_sev = "5-point, severe floor",
            bin_10 = "binary, 10% endorsement")
  cell <- function(r, m) {
    x <- d[d$response == r & d$method == m, ]
    sprintf("%s (%s)", .rt_range(x$se_ratio, 2), .rt_range(x$coverage, 3))
  }
  data.frame(`response format` = unname(rows),
             `sem_df = "n": se_ratio (coverage)` = vapply(names(rows), cell, "", m = "alpha_df_n"),
             `sem_df = "nk": se_ratio (coverage)` = vapply(names(rows), cell, "", m = "alpha_df_nk"),
             check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
}

## 13c: a pooled SDC under the three within-study variances, every condition
.rt_13c <- function() {
  d <- .rt_read("13c_sem_pooling_reps1000.csv")
  fm <- c(cont_normal = "continuous", q4_d00 = "4-point symmetric", q4_d12 = "4-point floor")
  g <- unique(d[c("response", "K", "tau")])
  g <- g[order(match(g$response, names(fm)), g$K, g$tau), ]
  three <- function(x, metric, d0) paste(vapply(c("df_n", "df_nk", "oracle"), function(a)
    .rt_f(.rt_meta(x, a, metric), d0), ""), collapse = " / ")
  out <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
    x <- d[d$response == g$response[i] & d$K == g$K[i] & d$tau == g$tau[i], ]
    data.frame(condition = sprintf("%s, K = %d, %s = %s", fm[[g$response[i]]], g$K[i], .RT_TAU,
                                   format(g$tau[i])),
               ci = three(x, "ci_cov", 3), pi = three(x, "pi_cov", 3), i2 = three(x, "I2", 0),
               stringsAsFactors = FALSE)
  }))
  names(out) <- c("format, K, tau", "CI coverage n / nk / oracle",
                  "PI coverage n / nk / oracle", "I2 n / nk / oracle")
  out
}


## ---- study 14 ----------------------------------------------------------------

## 14a: PI coverage of a new population's alpha by K, mean over the 16 other cells,
## and the range of the paired REML z - t(K - 2) difference with its largest MCSE
.rt_14a <- function() {
  d <- .rt_read("14_pi_coverage_reps1000.csv")
  Ks <- sort(unique(d$K))
  own <- d[is.na(d$vs) & d$metric == "pi_cov", ]
  ct <- d[!is.na(d$vs) & d$metric == "pi_cov" & d$method == "REML_z" & d$vs == "REML_HK_t", ]
  m <- function(meth, K) .rt_f(mean(own$value[own$method == meth & own$K == K]), 3)
  out <- data.frame(K = Ks,
                    a = vapply(Ks, m, "", meth = "REML_z"), b = vapply(Ks, m, "", meth = "REML_HK_t"),
                    c = vapply(Ks, m, "", meth = "PM_z"), e = vapply(Ks, m, "", meth = "PM_HK_t"),
                    f = vapply(Ks, function(K) {
                      x <- ct[ct$K == K, ]
                      sprintf("%s to %s (MCSE %s)", .rt_f(max(x$value), 3), .rt_f(min(x$value), 3),
                              formatC(signif(max(x$mcse), 1), format = "fg", digits = 1))
                    }, ""), stringsAsFactors = FALSE)
  names(out) <- c("K", "REML, z", "REML + HK, t(K - 2)", "PM, z", "PM + HK, t(K - 2)",
                  "paired z - t(K - 2)")
  out
}

## 14b: the three shares P(alpha >= 0.70), mean bias (RMSE) over the cells of each K
.rt_14b <- function() {
  d <- .rt_read("14_pi_coverage_reps1000.csv")
  d <- d[is.na(d$vs) & d$method == "REML_HK_t", ]
  Ks <- sort(unique(d$K))
  cell <- function(p, K) {
    x <- d[d$K == K, ]
    sprintf("%s (%s)", .rt_f(mean(x$value[x$metric == paste0(p, "_bias")]), 3),
            .rt_f(mean(x$value[x$metric == paste0(p, "_rmse")]), 3))
  }
  out <- data.frame(K = Ks, a = vapply(Ks, cell, "", p = "p_above"),
                    b = vapply(Ks, cell, "", p = "p_above_new"),
                    c = vapply(Ks, cell, "", p = "p_above_cal"), stringsAsFactors = FALSE)
  names(out) <- c("K", "p_above bias (RMSE)", "p_above_new bias (RMSE)",
                  "p_above_calibrated bias (RMSE)")
  out
}


## ---- paired differences from the per-replication files -----------------------

#' Paired difference between two methods of a run_study() part, from data/raw/
#'
#' Within each condition, the mean over replications of method a minus method b -- of
#' the coverage indicator, or of the error est - target -- with its Monte Carlo SE
#' (sd of the paired differences / sqrt(n)). With `by`, the conditions are averaged
#' with equal weight within each level of `by` (MCSE sqrt(sum mcse^2) / n_conditions).
#'
#' @param raw_file  e.g. "13a_sem_retest_raw_nrep1000.rds" (in data/raw/)
#' @param a,b       method labels; the difference is a - b
#' @param what      "coverage" or "bias"
#' @param target    the target column the difference is scored against
#' @param by        optional condition columns to average within
#' @param overall   TRUE: one row, the equal-weight mean over every condition
reliability_paired <- function(raw_file, a, b, what = c("coverage", "bias"),
                               target = "theta_pop", by = NULL, overall = FALSE) {
  what <- match.arg(what)
  f <- dir_raw(raw_file)
  if (!file.exists(f))
    stop(raw_file, " is not in data/raw/: run the study first (data/raw/ is regenerable ",
         "and not versioned)")
  rw <- readRDS(f)
  cc <- names(rw)[seq_len(match("method", names(rw)) - 1L)]
  v <- function(z) if (what == "coverage")
    as.numeric(z$ci_lo <= z[[target]] & z[[target]] <= z$ci_up) else z$est - z[[target]]
  key <- do.call(paste, c(unname(as.list(rw[cc])), list(sep = "\r")))
  per <- do.call(rbind, lapply(split(seq_len(nrow(rw)), key), function(ii) {
    d <- rw[ii, ]
    x <- d[d$method == a, ]; y <- d[d$method == b, ]
    stopifnot(nrow(x) == nrow(y))
    ok <- is.finite(v(x)) & is.finite(v(y))
    dd <- v(x)[ok] - v(y)[ok]
    data.frame(d[1, cc, drop = FALSE], diff = mean(dd),
               mcse = stats::sd(dd) / sqrt(length(dd)), n = length(dd), row.names = NULL)
  }))
  if (overall)
    return(data.frame(diff = mean(per$diff), mcse = sqrt(sum(per$mcse^2)) / nrow(per),
                      conditions = nrow(per), min_diff = min(per$diff), max_diff = max(per$diff)))
  if (is.null(by)) return(per[do.call(order, per[cc]), ])
  g <- do.call(paste, c(unname(as.list(per[by])), list(sep = "\r")))
  do.call(rbind, lapply(split(seq_len(nrow(per)), g), function(ii)
    data.frame(per[ii[1], by, drop = FALSE], diff = mean(per$diff[ii]),
               mcse = sqrt(sum(per$mcse[ii]^2)) / length(ii), conditions = length(ii),
               row.names = NULL)))
}
