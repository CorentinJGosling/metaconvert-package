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
  sd_of <- function(stem, arm, nn) {
    q <- stats::qt(0.975, ifelse(is.finite(nn) & nn >= 2, nn - 1, NA_real_))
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
  list(n1 = n1, n2 = n2, d1 = m1 - m2, d0 = p1 - p2, s1 = s1, s0 = s0,
       pad1 = z0(.print_pad_vec(m1)) + z0(.print_pad_vec(m2)),
       pad0 = z0(.print_pad_vec(p1)) + z0(.print_pad_vec(p2)),
       s1_lo = pool(pmax(sd$post_exp - z0(w1$post), 0), pmax(sd$post_nexp - z0(w2$post), 0)),
       s1_up = pool(sd$post_exp + z0(w1$post), sd$post_nexp + z0(w2$post)),
       post_ok = ok_n & is.finite(m1 - m2) & pos(sd$post_exp) & pos(sd$post_nexp) & pos(s1),
       pre_ok = ok_n & is.finite(p1 - p2) & pos(sd$pre_exp) & pos(sd$pre_nexp) & pos(s0),
       n_cov = num("n_cov_ancova"), r = num("cov_outcome_r"))
}

#' The adjusted statistics of each row read as an F, with what their rounding leaves open
#'
#' The first one the row has among an F, a t (its square), and an exact p-value of either (a p-value that
#' may be a bound, .pval_is_bound(), says nothing).
#' @return a data.frame(col, val, f, lo, up)
#' @noRd
.ancova_as_f <- function(x, tm) {
  n <- nrow(x)
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, n)
  out <- data.frame(col = rep(NA_character_, n), val = NA_real_, f = NA_real_, lo = NA_real_, up = NA_real_)
  put <- function(ok, col, val, f, lo, up) {
    i <- which(is.na(out$col) & ok %in% TRUE)
    out$col[i] <<- col; out$val[i] <<- val[i]; out$f[i] <<- f[i]; out$lo[i] <<- lo[i]; out$up[i] <<- up[i]
  }
  f <- num("ancova_f"); pf <- .print_pad_vec(f)
  put(is.finite(f) & f >= 0, "ancova_f", f, f, pmax(f - pf, 0), f + pf)
  tt <- num("ancova_t"); a <- abs(tt); pt <- .print_pad_vec(tt)
  put(is.finite(tt), "ancova_t", tt, tt^2, pmax(a - pt, 0)^2, (a + pt)^2)
  df <- tm$n1 + tm$n2 - 3
  for (col in c("ancova_f_pval", "ancova_t_pval")) {
    p <- num(col)
    ok <- is.finite(p) & p > 0 & p < 1 & !.pval_is_bound(p) & is.finite(df) & df >= 1
    q <- function(v) { z <- rep(NA_real_, n); z[ok] <- stats::qf(pmin(pmax(v[ok], 0), 1), 1, df[ok], lower.tail = FALSE); z }
    pp <- .print_pad_vec(p)
    put(ok, col, p, q(p), q(p + pp), q(p - pp))
  }
  out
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
#' F, t or exact p-value of an ANCOVA with one covariate (or an unknown number) against the range its row
#' allows for a correlation in `r_range`, or around 'cov_outcome_r' when the row gives it (0.15 on Fisher's
#' z on each side: 0.61 to 0.77 at 0.70, 0.966 to 0.981 at 0.975). Too large: beyond `hi_mult` times the
#' largest F and above `f_min`. Too small: under `lo_mult` times the smallest F, itself above `lo_min`. The
#' rounding of the F, the means and the SDs is allowed for.
#'
#' Severity: an F grows without limit as r nears 1, so a too large F is never impossible and is
#' [UNUSUAL], with the correlation it needs. [DISCORDANT] where no correlation gives the F, and where the
#' row's own 'cov_outcome_r' contradicts it.
#' @param x the input data
#' @param r_range,hi_mult,lo_mult,f_min,lo_min the limits (flag_options `ancova_f_*`)
#' @return list of character vectors, one per row
#' @noRd
.flag_ancova_f <- function(x, tm = .ancova_row_terms(x), r_range = c(-0.20, 0.95), hi_mult = 1.25,
                           lo_mult = 0.5, f_min = 0.5, lo_min = 3.9) {
  n <- nrow(x)
  out <- rep(list(character(0)), n)
  st <- .ancova_as_f(x, tm)
  one <- is.na(tm$n_cov) | tm$n_cov == 1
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
    out[[i]] <- paste0(
      if (is.na(need) || given) "[DISCORDANT]" else "[UNUSUAL]", " F of the ANCOVA too ", if (high) "large" else "small",
      " for the means and SDs of its row: '", st$col[i], "' = ", format(st$val[i], trim = TRUE, digits = 7),
      if (is_f) "" else paste0(" (F = ", sig3(st$f[i]), ")"),
      ", where the baseline and endpoint means and SDs give an F of ", sig3(min(f_at)), " to ", sig3(max(f_at)), " ",
      if (given) paste0("at 'cov_outcome_r' = ", format(round(r_in, 4), trim = TRUE), " (read from ", sprintf("%.2f", rg[1]),
                        " to ", sprintf("%.2f", rg[2]), ")") else
        paste0("for a correlation between the baseline score and the outcome of ", format(rg[1], trim = TRUE), " to ",
               format(rg[2], trim = TRUE)),
      " - ", need_txt, ". Check the F, the means, the SDs (an SE entered as an SD) and the group sizes. With no error, ",
      "another covariate than the baseline score, several covariates (then fill 'n_cov_ancova'), or an F of the interaction or of time ",
      "gives this")
  }
  out
}

#' An adjusted result read in the direction that the means of its row exclude
#'
#' The adjusted difference d1 - r (s1 / s0) d0, in endpoint SDs, over the same range of r. Its direction
#' is settled when it keeps one sign, `min_d` SDs from 0 at least, at every r of the range. Without the
#' baseline scores the difference at baseline is unknown: it is taken within three standard errors of 0. The
#' adjusted statistics are read as their routes read them: an F and a p-value have no sign and stand for a
#' higher score in the exposed group unless their reverse column is TRUE, a t, a difference and two adjusted means
#' have their own, and the means have 'reverse_means'. A statistic within one standard error of 0, or an
#' adjusted difference under `min_d` SDs, says nothing of the direction.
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
  unsigned <- list(ancova_f = f > 1, ancova_f_pval = t_of_p(num("ancova_f_pval")) > 1, ancova_t_pval = t_of_p(num("ancova_t_pval")) > 1)
  signed <- list(
    list(v = tt, ok = abs(tt) > 1, rv = "reverse_ancova_t", txt = function(i) paste0("'ancova_t' = ", format(tt[i], trim = TRUE))),
    list(v = md, ok = abs(md) / tm$s1 > min_d, rv = "reverse_ancova_md", txt = function(i) paste0("'ancova_md' = ", format(md[i], trim = TRUE))),
    list(v = a1 - a2, ok = abs(a1 - a2) / tm$s1 > min_d, rv = "reverse_ancova_means",
         txt = function(i) paste0("'ancova_mean_exp' - 'ancova_mean_nexp' = ", format(round(a1[i] - a2[i], 6), trim = TRUE))))
  for (i in which(is.finite(s_means))) {
    where <- paste0("the ", if (tm$pre_ok[i]) "baseline and endpoint means and SDs" else "endpoint means and SDs",
                    " of the row give a ", if (tm$d1[i] > 0) "higher" else "lower",
                    " score in the exposed group whatever the correlation with the covariate")
    no_sign <- names(unsigned)[vapply(names(unsigned), function(k) isTRUE(unsigned[[k]][i]) &&
                                        rev(paste0("reverse_", k))[i] != s_means[i], logical(1))]
    if (length(no_sign)) {
      many <- length(no_sign) > 1L
      cols <- function(pre) paste0("'", pre, no_sign, "'", collapse = " and ")
      up_read <- rev(paste0("reverse_", no_sign[1]))[i] > 0
      out[[i]] <- c(out[[i]], paste0(
        "[DISCORDANT] Direction of the adjusted result: ", cols(""), if (many) " have" else " has", " no sign and ",
        if (many) "are" else "is", " read as a ", if (up_read) "higher" else "lower", " score in the exposed group, where ", where,
        if (rev("reverse_means")[i] < 0) " (and 'reverse_means' reverses them)" else "",
        " - set ", cols("reverse_"), " to ", if (up_read) "TRUE" else "FALSE", ", or check the means"))
    }
    for (sg in signed) {
      if (!isTRUE(sg$ok[i]) || sign(sg$v[i]) * rev(sg$rv)[i] == s_means[i]) next
      out[[i]] <- c(out[[i]], paste0(
        "[DISCORDANT] Direction of the adjusted result: ", sg$txt(i),
        if (rev(sg$rv)[i] < 0) paste0(" (reversed by '", sg$rv, "')") else "", ", where ", where,
        if (rev("reverse_means")[i] < 0) " (and 'reverse_means' reverses them)" else "",
        " - check the sign, the labels of the two groups and '", sg$rv, "'"))
    }
  }
  out
}

#' The columns of the adjusted statistics these checks read
#' @noRd
.ancova_stat_cols <- function() {
  c("ancova_f", "ancova_f_pval", "ancova_t", "ancova_t_pval", "ancova_md", "ancova_mean_exp")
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
