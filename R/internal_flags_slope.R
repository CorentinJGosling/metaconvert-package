################# INPUT CHECKS OF A DIFFERENCE IN SLOPE ##############
# The rows that carry slope_md (R/es_from_SLOPE.R): the cells a row still needs, the length of the
# period read against the changes of the means, the same number typed as a slope and as a difference
# of the whole changes, and the dispersions printed beside one slope read against each other.

#' Checks of the columns of a difference in slope
#'
#' Six messages at most, each routed to the crude scope by its first quoted column:
#'   - the empty cells without which the slope gives no effect size under `measure` (the duration, a
#'     dispersion, and, but under md, the baseline SDs and the group sizes), or the slope itself
#'     beside its test: the test alone is never converted;
#'   - slope x duration far from the difference of the changes of the row's means (its pre/post means,
#'     else its mean changes): a wrong duration, or another unit of time than that of the slope. The
#'     gap is read in standard errors of that difference, from the SDs of the row at a pre-post
#'     correlation of 0.5, beyond 1.5 of them and 0.2 baseline SD. Measured on simulated trials of 3
#'     to 7 visits (15 to 100 per group, linear and non-linear courses, up to 25% of dropouts): 3% of
#'     correct rows, 50% of slopes entered with a duration of one visit, 92% of durations 4 times too
#'     long and 98% of durations 12 times too long (a slope per month read per year);
#'   - the same number in slope_md and in md_change, unless the period lasts one unit of time;
#'   - a t whose sign contradicts the slope;
#'   - two dispersions of one slope whose standard errors differ by more than 25% beyond their
#'     rounding (a p-value printed as a bound is not read).
#' @param x the rows of the input data, as the routes read them
#' @param measure the measure requested, NA when unknown
#' @param issues the messages already written on each row: a cell named [INVALID] is not called empty
#' @return list of character vectors, one per row
#' @noRd
.flag_slope_rows <- function(x, measure = NA_character_, issues = NULL) {
  n <- nrow(x)
  out <- rep(list(character(0)), n)
  cols <- c("slope_md", "slope_md_se", "slope_md_ci_lo", "slope_md_ci_up", "slope_md_t", "slope_md_pval")
  num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, n)
  v <- lapply(stats::setNames(cols, cols), num)
  if (!n || !any(vapply(v, function(z) any(!is.na(z)), logical(1)))) return(out)
  is_md <- identical(measure, "md")
  show <- function(z) format(signif(z, 7), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
  ok <- is.finite
  slope <- v$slope_md; dur <- num("slope_duration")
  ne <- num("n_exp"); nn <- num("n_nexp"); p_ci <- .ci_p_of(x)
  sd0 <- function(arm, size) .time_point_sd(num(paste0("mean_pre_sd_", arm)), num(paste0("mean_pre_se_", arm)),
                                            num(paste0("mean_pre_ci_lo_", arm)), num(paste0("mean_pre_ci_up_", arm)), size, p_ci)$value
  sd1 <- function(arm, size) .time_point_sd(num(paste0("mean_sd_", arm)), num(paste0("mean_se_", arm)),
                                            num(paste0("mean_ci_lo_", arm)), num(paste0("mean_ci_up_", arm)), size, p_ci)$value
  s0e <- sd0("exp", ne); s0n <- sd0("nexp", nn)

  # the standard errors of the slope the row gives, with the rounding of what is printed
  z_ci <- stats::qnorm(p_ci)
  pad <- function(z) .print_pad_vec(z)
  se_of <- function(col) {
    a <- abs(slope); pa <- pad(slope)
    if (col == "slope_md_se") return(list(se = .positive_or_na(v$slope_md_se), rel = pad(v$slope_md_se) / v$slope_md_se))
    if (col == "slope_md_ci_lo") {
      w <- .ci_width(v$slope_md_ci_lo, v$slope_md_ci_up)
      return(list(se = .positive_or_na(w / (2 * z_ci)), rel = (pad(v$slope_md_ci_lo) + pad(v$slope_md_ci_up)) / w))
    }
    st <- if (col == "slope_md_t") abs(v$slope_md_t) else {
      p <- v$slope_md_pval
      stats::qnorm(ifelse(ok(p) & p > 0 & p < 1 & !.pval_is_bound(p), p, NA_real_) / 2, lower.tail = FALSE)
    }
    pst <- if (col == "slope_md_t") pad(v$slope_md_t) else {
      p <- v$slope_md_pval; pp <- pad(p)
      (stats::qnorm(pmax(p - pp, 1e-12) / 2, lower.tail = FALSE) - stats::qnorm(pmin(p + pp, 1 - 1e-9) / 2, lower.tail = FALSE)) / 2
    }
    list(se = .positive_or_na(a / st), rel = pa / a + pst / st)
  }
  ses <- suppressWarnings(lapply(stats::setNames(cols[c(2, 3, 5, 6)], cols[c(2, 3, 5, 6)]), se_of))
  has_disp <- ok(v$slope_md_se) | (ok(v$slope_md_ci_lo) & ok(v$slope_md_ci_up)) | ok(v$slope_md_t) | ok(v$slope_md_pval)

  # the difference of the changes of the means, and its standard error at a correlation of 0.5
  m <- lapply(list(e0 = "mean_pre_exp", e1 = "mean_exp", n0 = "mean_pre_nexp", n1 = "mean_nexp",
                   ce = "mean_change_exp", cn = "mean_change_nexp"), num)
  D_pp <- (m$e1 - m$e0) - (m$n1 - m$n0); D_ch <- m$ce - m$cn
  D <- ifelse(ok(D_pp), D_pp, D_ch)
  D_pad <- ifelse(ok(D_pp), pad(m$e0) + pad(m$e1) + pad(m$n0) + pad(m$n1), pad(m$ce) + pad(m$cn))
  s1e <- sd1("exp", ne); s1n <- sd1("nexp", nn)
  s1e <- ifelse(ok(s1e), s1e, s0e); s1n <- ifelse(ok(s1n), s1n, s0n)
  se_D <- sqrt((s0e^2 + s1e^2 - s0e * s1e) / ne + (s0n^2 + s1n^2 - s0n * s1n) / nn)
  M <- slope * dur
  sp0 <- sqrt((s0e^2 + s0n^2) / 2)
  off <- ok(M) & ok(D) & dur > 0 & ok(se_D) & abs(M - D) > pmax(1.5 * se_D, 0.2 * sp0, D_pad + pad(slope) * dur)

  chg <- num("md_change")
  same <- ok(slope) & ok(chg) & slope != 0 & abs(slope - chg) < 1e-9 * pmax(1, abs(slope)) & !(dur %in% 1)
  sign_off <- ok(slope) & ok(v$slope_md_t) & slope * v$slope_md_t < 0

  for (i in which(Reduce(`|`, lapply(v, function(z) !is.na(z))))) {
    msg <- character(0)
    if (!ok(slope[i])) {
      if (has_disp[i]) {
        cc <- c("slope_md_se", "slope_md_ci_lo", "slope_md_t", "slope_md_pval")
        cc <- cc[vapply(cc, function(k) ok(v[[k]][i]), logical(1))]
        msg <- paste0("[INFO] 'slope_md' is missing: ", paste0("'", cc, "'", collapse = ", "),
                      " alone gives no effect size. Enter the difference between the two groups in slope")
      }
    } else {
      miss <- c(if (!ok(dur[i])) "'slope_duration'",
                if (!has_disp[i]) "its dispersion ('slope_md_se', its CI, 'slope_md_t' or 'slope_md_pval')",
                if (!is_md && !ok(s0e[i])) "'mean_pre_sd_exp'", if (!is_md && !ok(s0n[i])) "'mean_pre_sd_nexp'",
                if (!is_md && !ok(ne[i])) "'n_exp'", if (!is_md && !ok(nn[i])) "'n_nexp'")
      said <- if (is.null(issues)) character(0) else grep("[INVALID]", issues[[i]], value = TRUE, fixed = TRUE)
      miss <- miss[!vapply(gsub("^its .*", "'slope_md_", miss), function(k) any(grepl(k, said, fixed = TRUE)), logical(1))]
      if (length(miss)) {
        msg <- paste0("[INFO] 'slope_md' gives no effect size: ",
                      if (length(miss) > 1) paste0(paste(miss[-length(miss)], collapse = ", "), " and ") else "",
                      miss[length(miss)], if (length(miss) > 1) " are" else " is", " missing",
                      if ("'slope_duration'" %in% miss) paste0(". 'slope_duration' is the length of the period in the unit of ",
                                                               "time of the slope (36 for a slope per month over 36 months)") else "")
      }
    }
    if (isTRUE(off[i])) {
      from <- if (ok(D_pp[i])) "of the pre/post means" else "'mean_change_exp' - 'mean_change_nexp'"
      imp <- D[i] / slope[i]
      msg <- c(msg, paste0(
        "[UNUSUAL] 'slope_md' x 'slope_duration' = ", show(slope[i]), " x ", show(dur[i]), " = ", show(signif(M[i], 4)),
        " does not fit the difference of the changes ", from, ", ", show(signif(D[i], 4)),
        if (ok(imp) && imp > 0) paste0(", which this slope reaches in ", show(signif(imp, 2)), " units of time - check the duration ",
                                       "and its unit, which is that of the slope") else
          " - the two have opposite signs, so check the direction of the slope and of the means"))
    }
    if (isTRUE(same[i])) {
      msg <- c(msg, paste0(
        "[UNUSUAL] 'slope_md' and 'md_change' hold the same number, ", show(slope[i]), ". 'slope_md' is a difference per unit ",
        "of time and 'md_change' the difference of the whole changes, which is read first: keep the one the study reports"))
    }
    if (isTRUE(sign_off[i])) {
      msg <- c(msg, paste0("[UNUSUAL] Sign of 'slope_md_t' (", show(v$slope_md_t[i]), ") disagrees with 'slope_md' = ",
                           show(slope[i]), ", whose sign is that of the effect size - check both"))
    }
    s_i <- vapply(ses, function(s) s$se[i], numeric(1)); r_i <- vapply(ses, function(s) s$rel[i], numeric(1))
    w <- which(ok(s_i) & ok(r_i))
    if (length(w) > 1L) {
      a <- w[which.min(s_i[w])]; b <- w[which.max(s_i[w])]
      if (s_i[b] * (1 - min(r_i[b], .9)) > 1.25 * s_i[a] * (1 + r_i[a])) {
        lab <- function(k) paste0("'", names(ses)[k], "' = ", show(v[[names(ses)[k]]][i]))
        msg <- c(msg, paste0("[DISCORDANT] The dispersions of 'slope_md' do not go together: ", lab(a), " gives it a standard ",
                             "error of ", show(signif(s_i[a], 3)), " and ", lab(b), " one of ", show(signif(s_i[b], 3)),
                             " - check that both are those of the slope"))
      }
    }
    out[[i]] <- msg
  }
  out
}
