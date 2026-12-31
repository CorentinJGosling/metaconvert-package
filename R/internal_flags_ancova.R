################# AN ANCOVA AGAINST THE MEANS AND SDs OF ITS OWN ROW ##############
# With the baseline score as the only covariate, the F of an ANCOVA of two groups depends on the four
# means, the four SDs, the two sizes and one unknown, the within-group correlation r between the baseline
# score and the outcome:
#   F(r) = (d1 - r (s1 / s0) d0)^2 / (s1^2 (1 - r^2) df / (df - 1) (1 / n1 + 1 / n2 + d0^2 / (df s0^2)))
# with d1, d0 the differences of the means at the end point and at baseline, s1, s0 the SDs pooled over the
# groups and df = n1 + n2 - 2. At the r of the sample it is the F of lm(). A row then gives the range of F
# its own numbers allow, and the direction of the adjusted difference, without any correlation entered.
#
# These checks are run on the input data (.validate_input_data()), because an adjusted statistic without
# 'cov_outcome_r' gives no estimate and the comparison of the estimates of a row then never reads it. Each
# message quotes an adjusted column first, which sends it to the adjusted scope (.v_flag_matches_scope()).
# Nothing here changes an estimate.

#' The SD pooled over two groups
#' @noRd
.pool2 <- function(s1, s2, n1, n2) sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))

#' The F of an ANCOVA of two groups with the baseline score as covariate, at a correlation r
#'
#' @param r the within-group correlation between the covariate and the outcome (vector)
#' @param n1,n2 the group sizes
#' @param d_post,d_pre the differences of the means at the end point and at baseline
#' @param s_post,s_pre the SDs pooled over the groups
#' @param pad_post,pad_pre what the rounding of the means leaves open on the two differences
#' @param end "at" (the printed values), "min" or "max" (the smallest or largest F the rounding of the
#'   means allows; the SDs are passed at the end that goes with it)
#' @noRd
.ancova_f_at <- function(r, n1, n2, d_post, d_pre, s_post, s_pre, pad_post = 0, pad_pre = 0,
                         end = c("at", "min", "max")) {
  end <- match.arg(end)
  df <- n1 + n2 - 2
  num <- abs(d_post - r * s_post / s_pre * d_pre)
  w <- pad_post + abs(r) * s_post / s_pre * pad_pre
  if (end == "min") num <- pmax(num - w, 0)
  if (end == "max") num <- num + w
  num^2 / (s_post^2 * (1 - r^2) * df / (df - 1) * (1 / n1 + 1 / n2 + d_pre^2 / (df * s_pre^2)))
}

#' The two groups of each row at the two time points, as the ANCOVA checks read them
#'
#' Each SD is read in its own cell (an SD, else an SE, else a 95% CI), so that a row without baseline
#' scores keeps its endpoint SDs. The pads are what the printed decimals leave open.
#' @param x the input data
#' @return a list of vectors, one element per row
#' @noRd
.ancova_row_terms <- function(x) {
  n <- nrow(x)
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, n)
  n1 <- num("n_exp"); n2 <- num("n_nexp")
  m1 <- num("mean_exp"); m2 <- num("mean_nexp"); p1 <- num("mean_pre_exp"); p2 <- num("mean_pre_nexp")
  p_ci <- .ci_p_of(x)   # the level of the entered intervals ('ci_level')
  sd_of <- function(stem, arm, nn) {
    q <- stats::qt(p_ci, ifelse(is.finite(nn) & nn >= 2, nn - 1, NA_real_))
    ci <- .positive_or_na((num(paste0(stem, "_ci_up_", arm)) - num(paste0(stem, "_ci_lo_", arm))) / (2 * q)) * sqrt(nn)
    se <- .positive_or_na(num(paste0(stem, "_se_", arm))) * sqrt(nn)
    s <- .positive_or_na(num(paste0(stem, "_sd_", arm)))
    ifelse(is.finite(s), s, ifelse(is.finite(se), se, ci))
  }
  sd <- list(post_exp = sd_of("mean", "exp", n1), post_nexp = sd_of("mean", "nexp", n2),
             pre_exp = sd_of("mean_pre", "exp", n1), pre_nexp = sd_of("mean_pre", "nexp", n2))
  idx <- seq_len(n)
  w1 <- .within_sd_pad(x, idx, n1, arm = "exp"); w2 <- .within_sd_pad(x, idx, n2, arm = "nexp")
  ok_n <- is.finite(n1) & is.finite(n2) & n1 >= 3 & n2 >= 3
  pos <- function(v) is.finite(v) & v > 0
  z0 <- function(v) ifelse(is.finite(v), v, 0)
  pool <- function(a, b) ifelse(ok_n, suppressWarnings(.pool2(a, b, n1, n2)), NA_real_)
  s1 <- pool(sd$post_exp, sd$post_nexp); s0 <- pool(sd$pre_exp, sd$pre_nexp)
  # a number loses its trailing zeros (13.00 is stored as 13): the four means of a row share the largest
  # number of decimals among them
  pad <- 0.5 * 10^-.printed_dec_max(m1, m2, p1, p2)
  of <- function(v) ifelse(is.finite(v), pad, 0)
  list(n1 = n1, n2 = n2, d1 = m1 - m2, d0 = p1 - p2, s1 = s1, s0 = s0,
       pad1 = of(m1) + of(m2), pad0 = of(p1) + of(p2),
       s1_lo = pool(pmax(sd$post_exp - z0(w1$post), 0), pmax(sd$post_nexp - z0(w2$post), 0)),
       s1_up = pool(sd$post_exp + z0(w1$post), sd$post_nexp + z0(w2$post)),
       post_ok = ok_n & is.finite(m1 - m2) & pos(sd$post_exp) & pos(sd$post_nexp) & pos(s1),
       pre_ok = ok_n & is.finite(p1 - p2) & pos(sd$pre_exp) & pos(sd$pre_nexp) & pos(s0),
       n_cov = num("n_cov_ancova"), r = num("cov_outcome_r"))
}

#' The adjusted statistic of each row read as an F, with what its rounding leaves open
#'
#' One per row, the first it has among an F, a t (its square), their exact p-value, an adjusted difference
#' with its SE or CI, a partial eta-squared and the exact p-value of the difference (.ancova_t_table(); a
#' p-value that may be a bound says nothing). The SEs of two adjusted means are left out: they do not always give that of their difference.
#' @return a data.frame(col, txt, f, lo, up), one row per row of x
#' @noRd
.ancova_as_f <- function(x) {
  tv <- .ancova_t_table(x)
  rank <- match(tv$col, c("ancova_f", "ancova_t", "ancova_f_pval", "ancova_t_pval", "ancova_md", "etasq_adj",
                          "ancova_md_pval"))
  tv <- tv[order(rank, na.last = NA), , drop = FALSE]
  tv <- tv[match(seq_len(nrow(x)), tv$row), , drop = FALSE]
  data.frame(col = tv$col, txt = tv$txt, f = tv$t^2, lo = tv$lo^2, up = tv$up^2)
}

#' The correlation at which the means and SDs of a row give an F
#'
#' The root nearest the range read, a positive one first (a covariate that is the baseline score of the
#' outcome correlates positively with it). NA when no correlation between -1 and 1 gives this F.
#' @noRd
.ancova_r_needed <- function(f, n1, n2, d1, d0, s1, s0, near = c(-0.2, 0.95)) {
  r <- tanh(seq(-5, 5, length.out = 4001))
  h <- .ancova_f_at(r, n1, n2, d1, d0, s1, s0) - f
  k <- which(h[-1] * h[-length(h)] <= 0)
  if (!length(k)) return(NA_real_)
  root <- r[k] - h[k] * (r[k + 1] - r[k]) / ifelse(h[k + 1] == h[k], 1, h[k + 1] - h[k])
  gap <- pmax(near[1] - root, root - near[2], 0) + ifelse(root < 0, 1, 0)
  root[which.min(gap)]
}

#' An F of the ANCOVA that the means and SDs of its row do not give
#'
#' The F of an ANCOVA with one covariate (or an unknown number), or the F that its t, its exact p-value, its
#' adjusted difference with an SE, a CI or an exact p-value, or its partial eta-squared gives, against the range its row
#' allows for a correlation in `r_range`, or around 'cov_outcome_r' when the row gives it (0.15 on Fisher's
#' z on each side: 0.61 to 0.77 at 0.70, 0.966 to 0.981 at 0.975). Too large: beyond `hi_mult` times the
#' largest F and above `f_min`. Too small: under `lo_mult` times the smallest F, itself above `lo_min`. The
#' rounding of the F, the means and the SDs is allowed for.
#'
#' Severity: an F grows without limit as r nears 1, so a too large F is never impossible and is
#' [UNUSUAL], with the correlation it needs. [DISCORDANT] where no correlation gives the F, and where the
#' row's own 'cov_outcome_r' contradicts it, with the baseline score as the only covariate ('n_cov_ancova' = 1).
#' With a blank 'n_cov_ancova' the row is [UNUSUAL] at most: the other covariates of a correct model change its F.
#' @param x the input data
#' @param r_range,hi_mult,lo_mult,f_min,lo_min the limits (flag_options `ancova_f_*`)
#' @return list of character vectors, one per row
#' @noRd
.flag_ancova_f <- function(x, tm = .ancova_row_terms(x), r_range = c(-0.20, 0.95), hi_mult = 1.25,
                           lo_mult = 0.5, f_min = 0.5, lo_min = 3.9) {
  n <- nrow(x)
  out <- rep(list(character(0)), n)
  st <- .ancova_as_f(x)
  known <- tm$n_cov %in% 1
  one <- is.na(tm$n_cov) | known
  sig3 <- function(v) if (is.finite(v) && v < 0.005) "0" else format(signif(v, 3), trim = TRUE, scientific = FALSE)
  for (i in which(!is.na(st$col) & tm$post_ok & tm$pre_ok & one)) {
    r_in <- tm$r[i]
    given <- is.finite(r_in) && abs(r_in) < 1
    rg <- if (given) tanh(atanh(r_in) + c(-0.15, 0.15)) else r_range
    r <- seq(rg[1], rg[2], length.out = 301)
    at <- function(end, s1) .ancova_f_at(r, tm$n1[i], tm$n2[i], tm$d1[i], tm$d0[i], s1, tm$s0[i], tm$pad1[i], tm$pad0[i], end)
    f_at <- at("at", tm$s1[i])
    lowest <- min(at("min", tm$s1_up[i]))
    highest <- if (tm$s1_lo[i] > 0) max(at("max", tm$s1_lo[i])) else Inf
    high <- st$lo[i] > hi_mult * highest && st$f[i] > f_min
    low <- st$up[i] < lo_mult * lowest && lowest > lo_min
    if (!isTRUE(high) && !isTRUE(low)) next
    need <- .ancova_r_needed(st$f[i], tm$n1[i], tm$n2[i], tm$d1[i], tm$d0[i], tm$s1[i], tm$s0[i], near = rg)
    need_txt <- if (is.na(need)) "no correlation gives it" else paste0(
      "it needs a correlation of ", if (abs(need) > 0.9995) paste0(if (need < 0) "below -" else "above ", "0.999") else
        format(round(need, 3), nsmall = 2, trim = TRUE))
    is_f <- identical(st$col[i], "ancova_f")
    is_md <- st$col[i] %in% c("ancova_md", "ancova_md_pval")
    what <- switch(st$col[i], ancova_md = "the difference, its SE or CI", ancova_md_pval = "the p-value of the difference", "the F")
    out[[i]] <- paste0(
      if (known[i] && (is.na(need) || given)) "[DISCORDANT]" else "[UNUSUAL]", " F of the ANCOVA too ", if (high) "large" else "small",
      " for the means and SDs of its row: ", st$txt[i],
      if (is_f) "" else paste0(" (F = ", sig3(st$f[i]), ")"),
      ", where the baseline and endpoint means and SDs give an F of ", sig3(min(f_at)), " to ", sig3(max(f_at)), " ",
      if (given) paste0("at 'cov_outcome_r' = ", format(round(r_in, 4), trim = TRUE), " (read from ", sprintf("%.2f", rg[1]),
                        " to ", sprintf("%.2f", rg[2]), ")") else
        paste0("for a correlation between the baseline score and the outcome of ", format(rg[1], trim = TRUE), " to ",
               format(rg[2], trim = TRUE)),
      " - ", need_txt, ". Check ", what, ", the means, the SDs (an SE entered as an SD",
      if (identical(st$col[i], "ancova_md")) ", or the reverse" else "", ") and the group sizes. With no error, ",
      "another covariate than the baseline score, several covariates (then fill 'n_cov_ancova'), ",
      if (is_md) "a mixed model on several time points" else "an F of the interaction or of time", ", a multilevel model or cluster-robust SEs give this")
  }
  out
}

#' An adjusted result read in the direction that the means of its row exclude
#'
#' The adjusted difference d1 - r (s1 / s0) d0, in endpoint SDs, over the same range of r. Its direction
#' is settled when it keeps one sign, `min_d` SDs from 0 at least, at every r of the range. Without the
#' baseline scores the difference at baseline is unknown: it is taken within three standard errors of 0. The
#' adjusted statistics are read as their routes read them: an F, a p-value and a partial eta-squared have no sign
#' and stand for a higher score in the exposed group unless their reverse column is TRUE, a t, a difference, two
#' adjusted means and an adjusted d (with 'reverse_d') have their own, and the means have 'reverse_means'. A
#' statistic within one standard error of 0, or an adjusted difference or d under `min_d` SDs or under its own
#' SE, says nothing of the direction.
#'
#' With the baseline score as the only covariate the row is [DISCORDANT]. With several covariates, or an
#' unknown number, it is [UNUSUAL]: the groups can differ on a covariate the row does not give.
#' @noRd
.flag_ancova_direction <- function(x, tm = .ancova_row_terms(x), r_range = c(-0.20, 0.95), min_d = 0.1) {
  n <- nrow(x)
  out <- rep(list(character(0)), n)
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, n)
  rev <- function(nm) if (nm %in% colnames(x)) ifelse(x[[nm]] %in% TRUE, -1, 1) else rep(1, n)
  # the direction of the means
  se_u <- sqrt(1 / tm$n1 + 1 / tm$n2)
  e1 <- tm$d1 / tm$s1; p1 <- tm$pad1 / tm$s1
  e0 <- ifelse(tm$pre_ok, tm$d0 / tm$s0, 0); p0 <- ifelse(tm$pre_ok, tm$pad0 / tm$s0, 3 * se_u)
  lo <- up <- NULL
  for (r in seq(r_range[1], r_range[2], length.out = 24)) {
    v <- e1 - r * e0; w <- p1 + abs(r) * p0
    lo <- if (is.null(lo)) v - w else pmin(lo, v - w); up <- if (is.null(up)) v + w else pmax(up, v + w)
  }
  s_means <- ifelse(tm$post_ok & lo > min_d, 1, ifelse(tm$post_ok & up < -min_d, -1, NA)) * rev("reverse_means")
  if (!any(is.finite(s_means))) return(out)
  # the adjusted statistics: their sign as read, and whether they say something of it
  df <- tm$n1 + tm$n2 - 2 - ifelse(is.finite(tm$n_cov), tm$n_cov, 1)
  t_of_p <- function(p) { z <- rep(NA_real_, n); k <- which(is.finite(p) & p > 0 & p < 1 & is.finite(df) & df >= 1)
    z[k] <- stats::qt(p[k] / 2, df[k], lower.tail = FALSE); z }
  f <- num("ancova_f"); tt <- num("ancova_t"); md <- num("ancova_md")
  a1 <- num("ancova_mean_exp"); a2 <- num("ancova_mean_nexp")
  # a difference below its SE has no direction to read; without its SE, its size decides
  tv <- .ancova_t_table(x)
  t_col <- function(cols) { v <- tv[tv$col %in% cols, , drop = FALSE]; v$t[match(seq_len(n), v$row)] }
  t_md <- t_col(c("ancova_md", "ancova_md_sd")); t_md <- ifelse(is.finite(t_md), t_md, t_of_p(num("ancova_md_pval")))
  t_am <- t_col(c("ancova_mean_exp", "ancova_mean_sd_exp", "ancova_mean_sd_pooled"))
  above <- function(t) !is.finite(t) | t > 1
  unsigned <- list(ancova_f = f > 1, ancova_f_pval = t_of_p(num("ancova_f_pval")) > 1, ancova_t_pval = t_of_p(num("ancova_t_pval")) > 1,
                   etasq_adj = t_col("etasq_adj") > 1)
  # the SE of an adjusted d near 0, the largest one (r = 0) without the correlation
  d <- num("cohen_d_adj"); se_d <- se_u * sqrt(1 - ifelse(is.finite(tm$r) & abs(tm$r) < 1, tm$r, 0)^2)
  signed <- list(
    list(v = tt, ok = abs(tt) > 1, rv = "reverse_ancova_t", txt = function(i) paste0("'ancova_t' = ", format(tt[i], trim = TRUE))),
    list(v = md, ok = abs(md) / tm$s1 > min_d & above(t_md), rv = "reverse_ancova_md", txt = function(i) paste0("'ancova_md' = ", format(md[i], trim = TRUE))),
    list(v = a1 - a2, ok = abs(a1 - a2) / tm$s1 > min_d & above(t_am), rv = "reverse_ancova_means",
         txt = function(i) paste0("'ancova_mean_exp' - 'ancova_mean_nexp' = ", format(round(a1[i] - a2[i], 6), trim = TRUE))),
    list(v = d, ok = abs(d) > pmax(min_d, se_d), rv = "reverse_d", txt = function(i) paste0("'cohen_d_adj' = ", format(d[i], trim = TRUE))))
  for (i in which(is.finite(s_means))) {
    where <- paste0("the ", if (tm$pre_ok[i]) "baseline and endpoint means and SDs" else "endpoint means and SDs",
                    " of the row give a ", if (tm$d1[i] > 0) "higher" else "lower",
                    " score in the exposed group whatever the correlation with the covariate")
    # covariates that differ between the groups can turn the direction over
    q <- tm$n_cov[i]
    sev <- if (is.finite(q) && q <= 1) "[DISCORDANT]" else "[UNUSUAL]"
    others <- if (is.finite(q) && q <= 1) "" else if (is.finite(q)) {
      paste0(". With no error, the ", format(q, trim = TRUE), " covariates of 'n_cov_ancova' give this when the groups differ on them")
    } else ". With no error, other covariates than the baseline score give this when the groups differ on them (then fill 'n_cov_ancova')"
    no_sign <- names(unsigned)[vapply(names(unsigned), function(k) isTRUE(unsigned[[k]][i]) &&
                                        rev(paste0("reverse_", k))[i] != s_means[i], logical(1))]
    if (length(no_sign)) {
      many <- length(no_sign) > 1L
      cols <- function(pre) paste0("'", pre, no_sign, "'", collapse = " and ")
      up_read <- rev(paste0("reverse_", no_sign[1]))[i] > 0
      out[[i]] <- c(out[[i]], paste0(
        sev, " Direction of the adjusted result: ", cols(""), if (many) " have" else " has", " no sign and ",
        if (many) "are" else "is", " read as a ", if (up_read) "higher" else "lower", " score in the exposed group, where ", where,
        if (rev("reverse_means")[i] < 0) " (and 'reverse_means' reverses them)" else "",
        " - set ", cols("reverse_"), " to ", if (up_read) "TRUE" else "FALSE", ", or check the means", others))
    }
    for (sg in signed) {
      if (!isTRUE(sg$ok[i]) || sign(sg$v[i]) * rev(sg$rv)[i] == s_means[i]) next
      out[[i]] <- c(out[[i]], paste0(
        sev, " Direction of the adjusted result: ", sg$txt(i),
        if (rev(sg$rv)[i] < 0) paste0(" (reversed by '", sg$rv, "')") else "", ", where ", where,
        if (rev("reverse_means")[i] < 0) " (and 'reverse_means' reverses them)" else "",
        " - check the sign, the labels of the two groups and '", sg$rv, "'", others))
    }
  }
  out
}

#' The columns of the adjusted statistics these checks read
#' @noRd
.ancova_stat_cols <- function() {
  c("ancova_f", "ancova_f_pval", "ancova_t", "ancova_t_pval", "ancova_md", "ancova_mean_exp", "etasq_adj", "cohen_d_adj")
}

#' The columns of the adjusted baseline means
#' @noRd
.ancova_pre_cols <- function() {
  c(outer(c("ancova_mean_pre_", "ancova_mean_pre_se_", "ancova_mean_pre_ci_lo_", "ancova_mean_pre_ci_up_"),
          c("exp", "nexp"), paste0))
}

#' The standard errors of the adjusted baseline means against the unadjusted baseline SDs of the row
#'
#' A covariate explains a part of the variance, so SE sqrt(n) is at most the SD of the scores. Well
#' above it (30%, beyond the chance of 10 participants per group and an unbalanced covariate), an SD
#' was probably entered as an SE, and the effect of the change would be read with an SD at the end
#' that is sqrt(n) times too large.
#' @noRd
.flag_ancova_pre_se <- function(x, tol = 1.3) {
  n <- nrow(x)
  out <- rep(list(character(0)), n)
  if (!n || !any(.ancova_pre_cols() %in% colnames(x))) return(out)
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, n)
  n1 <- num("n_exp"); n2 <- num("n_nexp")
  q <- .q_or_na(ifelse(is.na(num("n_cov_ancova")), 0, num("n_cov_ancova")))
  t_ci <- suppressWarnings(stats::qt(.ci_p_of(x), n1 + n2 - 2 - q))
  se <- function(arm) {
    v <- .positive_or_na(num(paste0("ancova_mean_pre_se_", arm)))
    ifelse(is.na(v), .ci_width(num(paste0("ancova_mean_pre_ci_lo_", arm)), num(paste0("ancova_mean_pre_ci_up_", arm))) / (2 * t_ci), v)
  }
  sd0 <- .crude_sd_pooled(n1, n2, .baseline_sd(x, "exp"), .baseline_sd(x, "nexp"))
  sd_a <- .crude_sd_pooled(n1, n2, se("exp") * sqrt(n1), se("nexp") * sqrt(n2))
  for (i in which(is.finite(sd0) & is.finite(sd_a) & sd_a > tol * sd0)) {
    col <- if (is.na(num("ancova_mean_pre_se_exp")[i])) "ancova_mean_pre_ci_lo_exp" else "ancova_mean_pre_se_exp"
    out[[i]] <- paste0(
      "[DISCORDANT] '", col, "': the dispersions of the adjusted baseline means give an SD of ", format(signif(sd_a[i], 3)),
      ", above the unadjusted baseline SD of the row (", format(signif(sd0[i], 3)), "), which an adjusted mean cannot exceed ",
      "beyond chance - check whether an SD was entered as a standard error")
  }
  out
}

#' The checks of the adjusted statistics of a set of rows
#' @param x the rows of the input data with an adjusted statistic
#' @param opts the flag_options `ancova_f_*` the user gave (the defaults fill the others)
#' @return list of character vectors, one per row
#' @noRd
.flag_ancova_rows <- function(x, opts = list()) {
  o <- .default_flag_options()
  o[names(opts)] <- opts
  tm <- .ancova_row_terms(x)
  Map(c, .flag_ancova_f(x, tm, o$ancova_f_r_range, o$ancova_f_hi_mult, o$ancova_f_lo_mult, o$ancova_f_min, o$ancova_f_lo_min),
      .flag_ancova_direction(x, tm, o$ancova_f_r_range))
}

#' The adjusted statistics of each row that give a t whatever the correlation with the covariate
#'
#' An F, a t, an exact p-value, a partial eta-squared, an adjusted difference with its SE or CI, two
#' adjusted means with theirs, and either with a residual SD. Each is the adjusted difference over its standard error, in which the factor
#' sqrt(1 - r^2) of the residual SD cancels, so they are compared without cov_outcome_r. `lo` and `up`: what
#' the printed decimals leave open. `means`: read from the SEs of the two adjusted means or from a residual
#' SD, which a model with more than two groups or several time points does not combine into the SE of the
#' difference.
#' @param x the rows of the input data
#' @return a data.frame(row, col, t, lo, up, means, txt), several lines per row of x, in order of precision
#' @noRd
.ancova_t_table <- function(x) {
  n <- nrow(x)
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, n)
  n1 <- num("n_exp"); n2 <- num("n_nexp"); q <- num("n_cov_ancova")
  df <- n1 + n2 - 2 - ifelse(is.finite(q) & q > 0, q, 1)
  df <- ifelse(is.finite(df) & df >= 1, df, NA_real_)
  rows <- list()
  add <- function(col, t, lo, up, txt, means = FALSE) {
    rows[[length(rows) + 1L]] <<- data.frame(row = seq_len(n), col = col, t = t, lo = lo, up = up, means = means, txt = txt)
  }
  show <- function(nm, v, tail = "") paste0("'", nm, "' = ", vapply(v, function(z) format(z, digits = 7), character(1)), tail)
  ratio <- function(col, est, se, pe, ps, txt, means = FALSE) {
    a <- abs(est); se <- .positive_or_na(se)
    add(col, a / se, pmax(a - pe, 0) / (se + ps), ifelse(se > ps, (a + pe) / (se - ps), Inf), txt, means)
  }
  f <- num("ancova_f"); f[f %in% f[is.finite(f) & f < 0]] <- NA; pf <- .print_pad_vec(f)
  add("ancova_f", sqrt(f), sqrt(pmax(f - pf, 0)), sqrt(f + pf), show("ancova_f", f))
  tt <- num("ancova_t"); pt <- .print_pad_vec(tt)
  add("ancova_t", abs(tt), pmax(abs(tt) - pt, 0), abs(tt) + pt, show("ancova_t", tt))
  e <- num("etasq_adj"); e[!is.finite(e) | e < 0 | e >= 1] <- NA; pe <- .print_pad_vec(e)
  te <- function(v) sqrt(pmax(v, 0) * df / (1 - pmin(v, 1)))
  add("etasq_adj", te(e), te(e - pe), te(e + pe), show("etasq_adj", e))
  p_ci <- .ci_p_of(x)   # the level of the entered intervals ('ci_level')
  z_ci <- ifelse(p_ci %in% .975, 1.96, stats::qnorm(p_ci))
  half <- function(lo, up, d) (up - lo) / (2 * stats::qt(p_ci, ifelse(is.finite(d) & d >= 1, d, NA_real_)))
  pad2 <- function(lo, up) (.print_pad_vec(lo) + .print_pad_vec(up)) / (2 * z_ci)
  md <- num("ancova_md"); pmd <- .print_pad_vec(md); se <- num("ancova_md_se")
  ratio("ancova_md", md, se, pmd, .print_pad_vec(se), show("ancova_md", md, " with its SE"))
  lo <- num("ancova_md_ci_lo"); up <- num("ancova_md_ci_up")
  ratio("ancova_md", ifelse(is.finite(se), NA_real_, md), half(lo, up, df), pmd, pad2(lo, up), show("ancova_md", md, " with its CI"))
  p_t <- function(v) { z <- rep(NA_real_, n); k <- which(is.finite(v) & is.finite(df))
    z[k] <- stats::qt(pmin(pmax(v[k], 0), 1) / 2, df[k], lower.tail = FALSE); z }
  for (cc in c("ancova_f_pval", "ancova_t_pval", "ancova_md_pval")) {
    p <- num(cc); p[!is.finite(p) | p <= 0 | p >= 1 | .pval_is_bound(p)] <- NA; pp <- .print_pad_vec(p)
    add(cc, p_t(p), p_t(p + pp), p_t(p - pp), show(cc, p))
  }
  a1 <- num("ancova_mean_exp"); a2 <- num("ancova_mean_nexp"); m <- a1 - a2
  pm <- .print_pad_vec(a1) + .print_pad_vec(a2)
  s1 <- num("ancova_mean_se_exp"); s2 <- num("ancova_mean_se_nexp")
  # the CIs of the adjusted means are on the df of the model, as es_from_ancova_means_ci() reads them
  c1 <- half(num("ancova_mean_ci_lo_exp"), num("ancova_mean_ci_up_exp"), df)
  c2 <- half(num("ancova_mean_ci_lo_nexp"), num("ancova_mean_ci_up_nexp"), df)
  by_se <- is.finite(s1) & is.finite(s2)
  ratio("ancova_mean_exp", m, ifelse(by_se, sqrt(s1^2 + s2^2), sqrt(c1^2 + c2^2)), pm,
        ifelse(by_se, .print_pad_vec(s1) + .print_pad_vec(s2), 0),
        paste0("the adjusted means with their ", ifelse(by_se, "SEs", "CIs")), means = TRUE)
  # a residual SD: the SE of the difference is SD * sqrt(1 / n1 + 1 / n2), as the routes of these columns take it
  k <- ifelse(is.finite(n1) & is.finite(n2) & n1 >= 2 & n2 >= 2, sqrt(1 / n1 + 1 / n2), NA_real_)
  g1 <- .positive_or_na(num("ancova_mean_sd_exp")); g2 <- .positive_or_na(num("ancova_mean_sd_nexp"))
  sp <- .positive_or_na(num("ancova_mean_sd_pooled")); sd_md <- .positive_or_na(num("ancova_md_sd"))
  ratio("ancova_mean_sd_exp", m, sqrt(((n1 - 1) * g1^2 + (n2 - 1) * g2^2) / (n1 + n2 - 2)) * k, pm,
        pmax(.print_pad_vec(g1), .print_pad_vec(g2)) * k, "the adjusted means with their SDs", means = TRUE)
  ratio("ancova_mean_sd_pooled", m, sp * k, pm, .print_pad_vec(sp) * k, "the adjusted means with their pooled SD", means = TRUE)
  ratio("ancova_md_sd", md, sd_md * k, pmd, .print_pad_vec(sd_md) * k, show("ancova_md", md, " with its residual SD"), means = TRUE)
  all <- do.call(rbind, rows)
  all[is.finite(all$t), , drop = FALSE]
}

#' .ancova_t_table() as a list, one data.frame per row of x
#' @noRd
.ancova_t_values <- function(x) {
  all <- .ancova_t_table(x)
  split(all, factor(all$row, levels = seq_len(nrow(x))))
}

#' The adjusted statistics of a row without 'cov_outcome_r'
#'
#' Without the correlation between the covariate(s) and the outcome no adjusted effect size is computed, and
#' nothing said so. An [INFO] names the statistics the correlation would open. Two statistics are compared
#' without choosing a correlation: those of .ancova_t_values() between themselves, on their d at r = 0 with
#' the rule of the estimates of a row (0.1 SD at least and an overlap of the intervals under
#' 85%, and 10% at least), and an adjusted d, d = t sqrt(1 / n1 + 1 / n2) sqrt(1 - r^2), against them: at a correlation of 0 to
#' 0.99 that makes them agree the note gives it, elsewhere the row is [DISCORDANT]. Beside two adjusted means
#' or a residual SD only a ratio of two is reported (they do not make the SE of the difference in every model).
#'
#' Written by convert_df() after the routes, which say whether the row has an adjusted effect size.
#' @param x the input data, as the routes read them
#' @param measure the measure requested
#' @param has_adj per row, whether an adjusted route gives this measure
#' @param opts the flag_options (overlap_min, overlap_min_diff_smd)
#' @return list of character vectors, one per row
#' @noRd
.ancova_unused_notes <- function(x, measure, has_adj, opts = list()) {
  n <- nrow(x)
  out <- rep(list(character(0)), n)
  has <- function(nm) if (nm %in% colnames(x)) !is.na(x[[nm]]) else rep(FALSE, n)
  if (!measure %in% c(.change_t_measures(), "or") || !n) return(out)
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, n)
  n1 <- num("n_exp"); n2 <- num("n_nexp")
  sizes <- is.finite(n1) & is.finite(n2) & n1 >= 2 & n2 >= 2
  means2 <- has("ancova_mean_exp") & has("ancova_mean_nexp")
  mean_disp <- (has("ancova_mean_se_exp") & has("ancova_mean_se_nexp")) | (has("ancova_mean_ci_lo_exp") & has("ancova_mean_ci_lo_nexp"))
  # the unadjusted SD of the outcome, pooled or one per group (the md it gives needs the correlation too)
  raw_any <- has("mean_sd_pooled") | (has("mean_sd_exp") & has("mean_sd_nexp"))
  raw_sd <- means2 & raw_any
  resid_sd <- (has("ancova_mean_sd_exp") & has("ancova_mean_sd_nexp")) | has("ancova_mean_sd_pooled")
  md_raw <- has("ancova_md") & raw_any
  # the adjusted baseline means: the change needs the correlation, or the unadjusted baseline SDs
  both_t <- means2 & has("ancova_mean_pre_exp") & has("ancova_mean_pre_nexp")
  opens <- if (measure == "md") list(ancova_md = md_raw, ancova_mean_exp = raw_sd, ancova_mean_pre_exp = both_t) else list(
    ancova_f = has("ancova_f"), ancova_t = has("ancova_t"), ancova_f_pval = has("ancova_f_pval"),
    ancova_t_pval = has("ancova_t_pval"), etasq_adj = has("etasq_adj"), cohen_d_adj = has("cohen_d_adj"),
    ancova_md = has("ancova_md") & (has("ancova_md_se") | has("ancova_md_ci_lo") | has("ancova_md_pval") | has("ancova_md_sd") | md_raw),
    ancova_mean_exp = means2 & (mean_disp | raw_sd | resid_sd),
    plot_ancova_mean_exp = has("plot_ancova_mean_exp") & has("plot_ancova_mean_nexp"))
  no_r <- !has("cov_outcome_r") & sizes
  on <- which(no_r & Reduce(`|`, opens))
  if (!length(on)) return(out)
  o_min <- if (is.numeric(opts$overlap_min)) opts$overlap_min else .default_flag_options()$overlap_min
  o_dif <- if (is.numeric(opts$overlap_min_diff_smd)) opts$overlap_min_diff_smd else .default_flag_options()$overlap_min_diff_smd
  # two d of one row, `k` the SE of a d of 0: TRUE where the checks of the estimates would report them
  apart <- function(gap, k) gap >= o_dif && (2 * 1.96 * k - gap) / (2 * 1.96 * k + gap) < o_min
  tv <- if (measure == "md") NULL else .ancova_t_values(x[on, , drop = FALSE])
  da <- abs(num("cohen_d_adj")); pd <- .print_pad_vec(da)
  imp <- .ancova_r_implied(x[on, , drop = FALSE])
  num2 <- function(v) format(signif(v, 2), trim = TRUE, scientific = FALSE)
  for (j in seq_along(on)) {
    i <- on[j]
    agree <- ""
    v <- tv[[j]]
    k <- sqrt(1 / n1[i] + 1 / n2[i])
    if (!is.null(v) && nrow(v) > 1L) {
      # the pair furthest apart, among those the rounding does not explain
      best <- 0; pair <- NULL
      for (a in seq_len(nrow(v) - 1L)) for (b in (a + 1L):nrow(v)) {
        gap <- max(v$lo[a] - v$up[b], v$lo[b] - v$up[a], 0)
        # (a partial eta-squared or a p-value read with other degrees of freedom stays under 10%)
        if (!apart(gap * k, k) || gap < 0.1 * max(v$t[a], v$t[b])) next
        if ((v$means[a] || v$means[b]) && max(v$t[a], v$t[b]) < 2 * min(v$t[a], v$t[b])) next
        if (gap > best) { best <- gap; pair <- c(a, b) }
      }
      if (length(pair)) out[[i]] <- c(out[[i]], paste0(
        "[DISCORDANT] Adjusted statistics that do not go together ('", v$col[pair[1]], "'): ", v$txt[pair[1]], " and ", v$txt[pair[2]],
        " give a t of ", sprintf("%.2f", v$t[pair[1]]), " and ", sprintf("%.2f", v$t[pair[2]]),
        ", and no correlation with the covariate reconciles them, since it cancels between them - check that they are of the same ",
        "comparison and time point, the group sizes, and whether an SD was entered as an SE"))
      if (length(pair)) v <- v[0, , drop = FALSE]
    }
    if (!is.null(v) && nrow(v) && is.finite(da[i]) && da[i] > 0) {
      w <- which(!v$means)[1]; if (is.na(w)) w <- 1L
      top <- v$t[w] * k
      if (apart(da[i] - pd[i] - v$up[w] * k, k)) {
        out[[i]] <- c(out[[i]], paste0(
          "[DISCORDANT] Adjusted statistics that do not go together ('cohen_d_adj'): no correlation with the covariate reconciles ",
          "'cohen_d_adj' = ", format(num("cohen_d_adj")[i], digits = 7), " with ", v$txt[w], ", which gives a d of ", num2(top),
          " at most - check both, and whether the d is that of the change or of the baseline-adjusted comparison"))
      } else if (apart(v$lo[w] * k * sqrt(1 - 0.99^2) - da[i] - pd[i], k)) {
        out[[i]] <- c(out[[i]], paste0(
          "[DISCORDANT] Adjusted statistics that do not go together ('cohen_d_adj'): no correlation with the covariate up to 0.99 ",
          "reconciles 'cohen_d_adj' = ", format(num("cohen_d_adj")[i], digits = 7), " with ", v$txt[w], ", which gives a d of ", num2(top),
          " at a correlation of 0 and of ", num2(top * sqrt(1 - 0.99^2)), " at 0.99 - check both"))
      } else {
        r <- sqrt(max(0, 1 - (da[i] / top)^2))
        agree <- if (!is.finite(r) || da[i] > 0.97 * top) {
          paste0(" - 'cohen_d_adj' is what '", v$col[w], "' gives at a correlation of 0: it was probably divided by the residual SD ",
                 "or computed from the test, and says nothing of the correlation")
        } else paste0(" - 'cohen_d_adj' and '", v$col[w], "' agree at a correlation of ", format(round(r, 3), trim = TRUE),
                      " if the d is divided by the unadjusted SD, to check in the report")
      }
    }
    if (has_adj[i]) next
    cols <- names(opens)[vapply(opens, function(z) z[i], logical(1))]
    # what the SE of the adjusted difference and the unadjusted SDs of the row say of the correlation
    if (is.finite(imp$r[j]) && !grepl("agree at", agree, fixed = TRUE)) {
      agree <- paste0(agree, " - ", imp$txt[j], " and the endpoint SDs of the row correspond to a correlation of about ",
                      sprintf("%.2f", imp$r[j]), ", to check in the report")
    }
    out[[i]] <- c(paste0(
      "[INFO] 'cov_outcome_r' is missing: no adjusted effect size is computed from ", paste0("'", cols, "'", collapse = ", "),
      ". Enter the within-group correlation between the covariate(s) and the outcome, or for a single covariate its F in 'cov_ancova_f' ",
      "or its t in 'cov_ancova_t'",
      if (both_t[i]) paste0(". For the change since the adjusted baseline means, the unadjusted SDs of the baseline scores ",
                            "('mean_pre_sd_exp' and 'mean_pre_sd_nexp') do as well") else "", agree), out[[i]])
  }
  out
}

#' The within-group correlation of the covariate from its own F or t
#'
#' In an ANCOVA with one covariate, the t of its slope gives the within-group correlation between the
#' covariate and the outcome exactly: r = t / sqrt(t^2 + df), df = n_exp + n_nexp - 3. An F gives |r|. Only with
#' 'n_cov_ancova' = 1: among several covariates, the F of one gives a partial correlation, not the multiple
#' correlation 'cov_outcome_r' stands for. An entered 'cov_outcome_r' is kept, and compared on sqrt(1 - r^2), the
#' factor of the adjusted effect sizes (0.93 for 0.975 changes them by 65%, 0.30 for 0.20 by 3%). With several
#' covariates, or an unknown number, it is only read as too low: the multiple correlation is at least the partial
#' correlation of each covariate (the residual sum of squares of the model without it is at most that of the
#' groups alone), and with an unknown number the degrees of freedom of one covariate give the smallest one.
#' @param x the rows of the input data
#' @param tol the relative difference of sqrt(1 - r^2) accepted
#' @return list(r = the correlation to fill in, NA where there is none, msg = list of messages per row)
#' @noRd
.cov_r_from_statistic <- function(x, tol = 0.10) {
  n <- nrow(x)
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, n)
  f <- num("cov_ancova_f"); tt <- num("cov_ancova_t")
  f[!is.finite(f) | f < 0] <- NA; tt[!is.finite(tt)] <- NA
  out <- list(r = rep(NA_real_, n), msg = rep(list(character(0)), n))
  adj <- rep(FALSE, n)
  for (cc in intersect(c(.ancova_stat_cols(), "plot_ancova_mean_exp"), colnames(x))) adj <- adj | !is.na(x[[cc]])
  on <- which(adj & (!is.na(f) | !is.na(tt)))
  if (!length(on)) return(out)
  q <- num("n_cov_ancova"); r_in <- num("cov_outcome_r")
  df <- num("n_exp") + num("n_nexp") - 3
  r_of <- function(t, d) t / sqrt(t^2 + d)
  show <- function(v) format(v, digits = 7, trim = TRUE)
  k <- function(r) sqrt(1 - r^2)
  for (i in on) {
    col <- if (is.na(f[i])) "cov_ancova_t" else "cov_ancova_f"
    val <- if (is.na(f[i])) tt[i] else f[i]
    lead <- paste0("'", col, "' = ", show(val))
    given <- is.finite(r_in[i])
    one <- q[i] %in% 1
    if (!one) out$msg[[i]] <- paste0(
      "[INFO] '", col, "' is not ", if (given) "compared with 'cov_outcome_r'" else "used", ": ",
      if (is.na(q[i]) || q[i] < 1) "enter 1 in 'n_cov_ancova' if this covariate is the only one of the model" else
        paste0("with ", show(q[i]), " covariates in 'n_cov_ancova', the statistic of one of them does not give the multiple correlation ",
               "'cov_outcome_r' stands for"))
    if (!one && !given) next
    df_i <- if (!one && is.finite(q[i]) && q[i] > 1) df[i] - q[i] + 1 else df[i]
    if (!is.finite(df_i) || df_i < 1) next
    if (!is.na(f[i]) && !is.na(tt[i])) {
      a <- abs(tt[i]); pt <- .print_pad(tt[i]); pf <- .print_pad(f[i])
      if (f[i] - pf > (a + pt)^2 * 1.02 || f[i] + pf < max(a - pt, 0)^2 * 0.98) {
        out$msg[[i]] <- paste0(
          "[DISCORDANT] 'cov_ancova_f' = ", show(f[i]), " and 'cov_ancova_t' = ", show(tt[i]), ": the square of the t is ",
          show(signif(tt[i]^2, 4)), ", so neither is used for 'cov_outcome_r' - check that they are of the same covariate and model")
        next
      }
    }
    # the t has the sign of the correlation, the F has none
    r <- if (!is.na(tt[i])) r_of(tt[i], df_i) else r_of(sqrt(f[i]), df_i)
    if (!given) {
      out$r[i] <- r
      out$msg[[i]] <- paste0(
        "[INFO] 'cov_outcome_r' = ", show(round(r, 3)), " computed from ", lead, " (", show(df[i]), " degrees of freedom)",
        if (is.na(tt[i])) ". An F has no sign and the correlation is taken as positive, which changes no adjusted effect size" else "")
    } else if (abs(r_in[i]) < 1) {
      # the correlations the printed decimals leave open on the two sides
      s <- sqrt(if (is.na(f[i])) tt[i]^2 else f[i]); ps <- if (is.na(f[i])) .print_pad(tt[i]) else .print_pad(f[i]) / (2 * max(s, 0.1))
      a <- k(r_of(c(max(s - ps, 0), s + ps), df_i))
      # (two decimals at least: 0.80 is stored as 0.8)
      pr <- min(.print_pad(r_in[i]), 0.005)
      b <- k(pmin(pmax(abs(r_in[i]) + c(-pr, pr), 0), 1 - 1e-9))
      if ((one && min(a) > max(b) * (1 + tol)) || min(b) > max(a) * (1 + tol)) {
        out$msg[[i]] <- paste0(
          "[DISCORDANT] 'cov_outcome_r' = ", show(r_in[i]), " is used, where ", lead, " gives ", if (one) "" else "at least ",
          show(round(abs(r), 3)), " (", if (one) paste0(show(df_i), " degrees of freedom") else "whatever the number of covariates",
          "), with which the adjusted effect size would be ", if (one) "" else "at least ",
          sprintf("%.0f%%", 100 * abs(k(r) / k(r_in[i]) - 1)), if (k(r) < k(r_in[i])) " smaller" else " larger",
          " - check that 'cov_outcome_r' is the within-group correlation, and that the statistic is that of the covariate")
      }
    }
  }
  out
}

#' The correlation with the covariate(s) that a row implies
#'
#' The SE of the adjusted difference (entered, from its CI, or from the SEs of the two adjusted means) is
#' that of the unadjusted SD reduced by the covariates:
#'   SE^2 = s^2 (1 - r^2) (N - 2) / (N - 2 - q) (1 / n1 + 1 / n2 + d0^2 / ((N - 2) s0^2))
#' with s the endpoint SD pooled over the groups and, for one covariate that is the baseline score, d0 and
#' s0 the difference and the SD at baseline. The squared SEs of the two adjusted means add up to less: each
#' mean is moved to the overall baseline mean, and their covariance, left out of the sum, holds the rest of the
#' last term, whose share is then (n1^2 + n2^2) / (n1 + n2)^2. Exact on the data of an ANCOVA. Shown in the note of a missing
#' 'cov_outcome_r', for the user to check, never used: the SE of a mixed model or of a trial with more than
#' two groups follows another formula. NA where the rounding leaves more than 0.2 between the limits, and
#' where the SE is above that of an analysis without covariates.
#' @param x the rows of the input data
#' @return data.frame(r, lo, up, txt), one row per row of x
#' @noRd
.ancova_r_implied <- function(x) {
  n <- nrow(x)
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, n)
  tm <- .ancova_row_terms(x)
  q <- ifelse(is.finite(tm$n_cov) & tm$n_cov >= 1, tm$n_cov, 1)
  N2 <- tm$n1 + tm$n2 - 2
  df <- ifelse(is.finite(N2 - q) & N2 - q >= 1, N2 - q, NA_real_)
  p_ci <- .ci_p_of(x)   # the level of the entered intervals ('ci_level')
  w_ci <- 2 * ifelse(p_ci %in% .975, 1.96, stats::qnorm(p_ci))
  half <- function(lo, up, d) (num(up) - num(lo)) / (2 * stats::qt(p_ci, ifelse(is.finite(d) & d >= 1, d, NA_real_)))
  pads <- function(...) Reduce(`+`, lapply(c(...), function(nm) .print_pad_vec(num(nm))))
  se <- num("ancova_md_se"); pd <- pads("ancova_md_se"); txt <- ifelse(is.finite(se), "the SE of 'ancova_md'", NA_character_)
  put <- function(v, p, t) { i <- which(!is.finite(se) & is.finite(v)); se[i] <<- v[i]; pd[i] <<- p[i]; txt[i] <<- t }
  put(half("ancova_md_ci_lo", "ancova_md_ci_up", df), pads("ancova_md_ci_lo", "ancova_md_ci_up") / w_ci, "the CI of 'ancova_md'")
  put(sqrt(num("ancova_mean_se_exp")^2 + num("ancova_mean_se_nexp")^2), pads("ancova_mean_se_exp", "ancova_mean_se_nexp") / sqrt(2),
      "the SEs of the adjusted means")
  # (on the df of the model, as es_from_ancova_means_ci() reads them)
  put(sqrt(half("ancova_mean_ci_lo_exp", "ancova_mean_ci_up_exp", df)^2 +
             half("ancova_mean_ci_lo_nexp", "ancova_mean_ci_up_nexp", df)^2),
      pads("ancova_mean_ci_lo_exp", "ancova_mean_ci_up_exp", "ancova_mean_ci_lo_nexp", "ancova_mean_ci_up_nexp") / (w_ci * sqrt(2)),
      "the CIs of the adjusted means")
  share <- ifelse(txt %in% c("the SEs of the adjusted means", "the CIs of the adjusted means"),
                  (tm$n1^2 + tm$n2^2) / (tm$n1 + tm$n2)^2, 1)
  imb <- ifelse(tm$pre_ok & q == 1, share * tm$d0^2 / (N2 * tm$s0^2), 0)
  r_at <- function(se, s) {
    v <- 1 - se^2 * df / (N2 * s^2 * (1 / tm$n1 + 1 / tm$n2 + imb))
    ifelse(is.finite(v) & v >= 0, sqrt(pmax(v, 0)), NA_real_)
  }
  r <- r_at(se, tm$s1)
  lo <- r_at(se + pd, tm$s1_lo); up <- r_at(pmax(se - pd, 0), tm$s1_up)
  lo[is.finite(r) & is.na(lo)] <- 0
  ok <- tm$post_ok & is.finite(se) & se > 0 & is.finite(r) & is.finite(up) & up - lo <= 0.2 & r <= 0.99
  data.frame(r = ifelse(ok, r, NA_real_), lo = lo, up = up, txt = txt)
}
