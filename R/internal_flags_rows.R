################# THE VALUES OF ONE ROW AGAINST EACH OTHER ##############
# Six checks of the input data of one row, run by .validate_input_data(). Each compares numbers that
# come from the same participants and the same outcome, so that a disagreement beyond the printed decimals
# is an error of one of them, however small its effect on the estimate:
#   the SD, the SE (or the 95% CI) and the size of one group (.flag_arm_dispersion());
#   the percentage, the number of events and the size of one group (.flag_arm_proportion());
#   the SD of the change and that of the scores, where the baseline SD is not known (.flag_change_sd());
#   the mean change and the mean at the end point (.flag_change_is_endpoint());
#   an entered d or g and the means and SDs of its row (.flag_entered_smd());
#   an entered mean difference and the means of its row (.flag_entered_md()).
# The thresholds were chosen on 6,549 rows of 234 published reviews checked against the trials and on
# 56,865 corrected comparisons of randomised trials. Nothing here changes an estimate. The first quoted column
# of a message sends it to its scope (.v_flag_matches_scope()).

#' The options of these checks, read by convert_df() only
#' @noRd
.row_check_options <- function() c("sd_se_n_ratio", "prop_n_ratio", "change_sd_ratio_max", "entered_smd_gap")

#' Read a numeric column of the input data, missing where the column is absent
#' @noRd
.row_num <- function(x, nm) {
  if (nm %in% colnames(x)) suppressWarnings(as.numeric(as.character(x[[nm]]))) else rep(NA_real_, nrow(x))
}

#' -1 where a reverse_* column is TRUE, 1 elsewhere
#' @noRd
.row_reverse <- function(x, nm) {
  if (!nm %in% colnames(x)) return(rep(1, nrow(x)))
  ifelse(toupper(trimws(as.character(x[[nm]]))) %in% c("TRUE", "T", "1"), -1, 1)
}

#' The SD of a mean as the routes read it, with what its printed decimals leave open
#'
#' The SD column, else the SE times sqrt(n), else the width of the 95% CI (t quantile).
#' @param stem "mean", "mean_pre" or "mean_change", `arm` "exp" or "nexp", `n` the group size
#' @return list(sd, pad, src): the SD, half its last printed unit and the column it comes from
#' @noRd
.row_sd <- function(x, stem, arm, n) {
  col <- function(what) paste0(stem, "_", what, "_", arm)
  pos <- function(v) ifelse(is.finite(v) & v > 0, v, NA_real_)
  s <- pos(.row_num(x, col("sd")))
  se <- pos(.row_num(x, col("se")))
  lo <- .row_num(x, col("ci_lo")); up <- .row_num(x, col("ci_up"))
  q <- stats::qt(0.975, ifelse(is.finite(n) & n >= 2, n - 1, NA_real_))
  w <- pos(up - lo) / (2 * q)
  rt <- sqrt(ifelse(is.finite(n) & n > 0, n, NA_real_))
  use <- ifelse(is.finite(s), "sd", ifelse(is.finite(se * rt), "se", ifelse(is.finite(w * rt), "ci", NA)))
  list(sd = ifelse(use %in% "sd", s, ifelse(use %in% "se", se * rt, w * rt)),
       pad = ifelse(use %in% "sd", .print_pad(s), ifelse(use %in% "se", .print_pad(se) * rt,
                    (.print_pad(lo) + .print_pad(up)) / (2 * q) * rt)),
       src = ifelse(use %in% "sd", col("sd"), ifelse(use %in% "se", col("se"), ifelse(use %in% "ci", col("ci_lo"), NA))))
}

#' Half the last printed unit of values printed together
#'
#' A stored 0.9 may have been printed 0.90: values of one table, or of one estimate and its interval, have the
#' decimals of the most precise of them.
#' @param ... vectors of one length
#' @return numeric vector, the pad of each of them
#' @noRd
.common_pad <- function(...) do.call(pmin, c(lapply(list(...), function(v) ifelse(is.finite(v), .print_pad(v), Inf))))

#' A number as it was entered, for a message
#' @noRd
.row_fmt <- function(v, digits = 7) format(signif(v, digits), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)

#' The SD, the SE and the size of one group
#'
#' (SD / SE)^2 is the number of participants the two were computed on. The same number entered as SD and
#' SE is one of the two typed twice. A number of participants below `sd_se_n_ratio` times the size of the
#' row in both groups means that the size is not that of the participants measured, or that an SD or an SE
#' is wrong. One group alone is not read: adjusted means often have one common SE, or SEs built on one
#' pooled SD, which gives a smaller number in one group and a larger one in the other. Every reading leaves
#' the row the benefit of the rounding, and an interval is read with the normal and the t quantile.
#'
#' On the corrected comparisons (616 pairs of groups with both), no SD is the number of its SE and 4 pairs
#' of 2 reports are below 0.9. Six reports had a wrong size at 0.85 to 0.89.
#' @param ratio opts$sd_se_n_ratio (0 switches the check off)
#' @return list of character vectors, one per row
#' @noRd
.flag_arm_dispersion <- function(x, ratio = 0.9) {
  n <- nrow(x)
  flags <- rep(list(character(0)), n)
  if (!n || !is.finite(ratio) || ratio <= 0) return(flags)
  sizes <- list(exp = .row_num(x, "n_exp"), nexp = .row_num(x, "n_nexp"))
  for (stem in c("mean", "mean_pre", "mean_change", "ancova_mean")) {
    arm <- lapply(c(exp = "exp", nexp = "nexp"), function(a) {
      col <- function(what) paste0(stem, "_", what, "_", a)
      N <- sizes[[a]]
      s <- .row_num(x, col("sd")); se <- .row_num(x, col("se"))
      lo <- .row_num(x, col("ci_lo")); up <- .row_num(x, col("ci_up"))
      by_se <- is.finite(se) & se > 0
      hw <- (up - lo) / 2
      ok <- is.finite(s) & s > 0 & is.finite(N) & N >= 3 & (by_se | (is.finite(hw) & hw > 0))
      zq <- stats::qnorm(0.975); tq <- suppressWarnings(stats::qt(0.975, pmax(N - 1, 1)))
      # the largest quantile gives the smallest SE, hence the largest number of participants
      v <- ifelse(by_se, se, hw / tq)
      pad <- ifelse(by_se, .print_pad(se), (.print_pad(lo) + .print_pad(up)) / 2 / tq)
      ps <- .print_pad(s)
      most <- ifelse(v - pad > 0, ((s + ps) / (v - pad))^2, Inf)
      vz <- ifelse(by_se, se, hw / zq)
      same <- abs(s - v) <= ps + pad | abs(s - vz) <= ps + pad
      list(ok = ok, small = ok & most < ratio * N, same = ok & same & most < ratio * N, s = s,
           v = ifelse(by_se, se, vz), implied = (s / ifelse(by_se, se, vz))^2, by_se = by_se,
           sd_col = col("sd"), se_col = ifelse(by_se, col("se"), col("ci_lo")), N = N, n_col = paste0("n_", a))
    })
    same_any <- (arm$exp$same %in% TRUE) | (arm$nexp$same %in% TRUE)
    both <- (arm$exp$small %in% TRUE) & (arm$nexp$small %in% TRUE)
    one <- function(k, i) paste0(
      "'", k$sd_col, "' = ", .row_fmt(k$s[i]), " and ",
      if (k$by_se[i]) paste0("'", k$se_col[i], "' = ") else "the SE of its interval, ", .row_fmt(k$v[i], 3))
    for (i in which(same_any)) {
      hit <- Filter(function(k) isTRUE(k$same[i]), arm)
      flags[[i]] <- c(flags[[i]], paste0(
        "[DISCORDANT] SD and SE that are the same number: ", paste(vapply(hit, one, "", i = i), collapse = ", "),
        ". An SE is the SD divided by the root of the group size (", hit[[1]]$n_col, " = ", .row_fmt(hit[[1]]$N[i]),
        "): one of the two was entered in both places. If it is the SE, the SD is ",
        paste(vapply(hit, function(k) .row_fmt(k$v[i] * sqrt(k$N[i]), 3), ""), collapse = " and ")))
    }
    for (i in which(both & !same_any)) {
      flags[[i]] <- c(flags[[i]], paste0(
        "[DISCORDANT] SDs and SEs of smaller groups: ", one(arm$exp, i), " give ", .row_fmt(round(arm$exp$implied[i])),
        " participants (n_exp = ", .row_fmt(arm$exp$N[i]), "), ", one(arm$nexp, i), " give ",
        .row_fmt(round(arm$nexp$implied[i])), " (n_nexp = ", .row_fmt(arm$nexp$N[i]),
        "). The sizes may be those of the participants randomised instead of measured, or an SD or an SE is wrong"))
    }
  }
  flags
}

#' The percentage, the number of events and the size of one group
#'
#' A percentage printed with a number of events gives the size it was computed on. Below `prop_n_ratio`
#' times the size of the row in both groups, the percentages are those of fewer participants than the
#' sizes entered. A percentage cut instead of rounded is accepted, and so is one rounded to a whole percent.
#'
#' On 5,816 corrected comparisons with both, 56 rows of 22 reports are below 0.95. Before correction, 9 of
#' 36 rows had a wrong size.
#' @noRd
.flag_arm_proportion <- function(x, ratio = 0.95) {
  n <- nrow(x)
  flags <- rep(list(character(0)), n)
  if (!n || !is.finite(ratio) || ratio <= 0 ||
      !all(c("prop_cases_exp", "prop_cases_nexp", "n_cases_exp", "n_cases_nexp") %in% colnames(x))) return(flags)
  arm <- lapply(c(exp = "exp", nexp = "nexp"), function(a) {
    p <- .row_num(x, paste0("prop_cases_", a)); k <- .row_num(x, paste0("n_cases_", a)); N <- .row_num(x, paste0("n_", a))
    ok <- is.finite(p) & p > 0 & p <= 1 & is.finite(k) & k > 0 & is.finite(N) & N >= k
    # a percentage loses its zeros in the data (0.40): one whole percent at most
    u <- pmin(0.01, 10^(-vapply(p, .count_decimals, numeric(1))))
    list(small = ok & p - k / N > 0.5001 * u & k / p <= ratio * N, p = p, k = k, N = N)
  })
  for (i in which((arm$exp$small %in% TRUE) & (arm$nexp$small %in% TRUE))) {
    one <- function(a) paste0("'prop_cases_", a, "' = ", .row_fmt(arm[[a]]$p[i], 4), " with ", .row_fmt(arm[[a]]$k[i]),
                              " events gives ", .row_fmt(round(arm[[a]]$k[i] / arm[[a]]$p[i])), " participants (n_", a, " = ",
                              .row_fmt(arm[[a]]$N[i]), ")")
    flags[[i]] <- paste0("[DISCORDANT] Proportions of smaller groups: ", one("exp"), ", ", one("nexp"),
                         ". The sizes may be those of the participants randomised instead of measured, or a number is wrong")
  }
  flags
}

#' The SD of the change where the row gives one SD of the scores only
#'
#' SD_change^2 = SD_pre^2 + SD_post^2 - 2 r SD_pre SD_post, so an SD of the change k times the SD at one
#' time point needs an SD at least k - 1 times as large at the other. With both SDs the correlation they
#' give is read elsewhere. With one, the ratio is compared with `change_sd_ratio_max` in both groups,
#' and with 1.5 times it where one group only has both SDs. The rounding is left to the row.
#'
#' On 857 corrected comparisons with the three SDs, this ratio is above 2 in both groups in 2 rows, whose SDs
#' are wrong or odd as printed. Its median is 0.77, and it is above 1.54 in 5% of the groups.
#' @noRd
.flag_change_sd <- function(x, ratio_max = 2) {
  n <- nrow(x)
  flags <- rep(list(character(0)), n)
  if (!n || !is.finite(ratio_max)) return(flags)
  arm <- lapply(c(exp = "exp", nexp = "nexp"), function(a) {
    N <- .row_num(x, paste0("n_", a))
    ch <- .row_sd(x, "mean_change", a, N); po <- .row_sd(x, "mean", a, N); pr <- .row_sd(x, "mean_pre", a, N)
    use_po <- is.finite(po$sd)
    one_only <- xor(is.finite(po$sd), is.finite(pr$sd))
    ref <- ifelse(use_po, po$sd, pr$sd); rp <- ifelse(use_po, po$pad, pr$pad)
    least <- ifelse(is.finite(ch$sd) & one_only, (ch$sd - ch$pad) / (ref + rp), NA_real_)
    list(least = least, r = ch$sd / ref, ch = ch$sd, ref = ref, N = N, src = ch$src,
         ref_src = ifelse(use_po, po$src, pr$src), post = use_po)
  })
  e <- arm$exp$least; m <- arm$nexp$least
  hit <- ifelse(is.finite(e) & is.finite(m), pmin(e, m) > ratio_max, pmax(e, m, na.rm = TRUE) > 1.5 * ratio_max)
  hit[!is.finite(e) & !is.finite(m)] <- FALSE
  for (i in which(hit %in% TRUE)) {
    on <- Filter(function(k) is.finite(k$least[i]), arm)
    k1 <- on[[1]]
    root <- vapply(on, function(k) k$r[i] / sqrt(k$N[i]), 0)
    flags[[i]] <- paste0(
      "[UNUSUAL] SD of the change too large: ",
      paste(vapply(on, function(k) paste0(.row_fmt(k$ch[i], 3), " (from '", k$src[i], "') against ", .row_fmt(k$ref[i], 3),
                                          " (from '", k$ref_src[i], "'), ", .row_fmt(k$r[i], 2), " times"), ""), collapse = ", and "),
      ". It needs an SD at least ", .row_fmt(min(vapply(on, function(k) k$r[i], 0)) - 1, 2), " times as large ",
      if (k1$post[i]) "at baseline" else "at the end point",
      if (all(is.finite(root)) && all(root > 0.4 & root < 1.6)) paste0(
        ". The ratio is close to the root of the group size: an SE entered as the SD of the scores, ",
        "or an SD of the change taken for an SE and multiplied by this root") else ": one of the two may be wrong")
  }
  flags
}

#' A mean at the end point entered as a mean change
#'
#' The two means are the same number in both groups, the row not giving the baseline mean of each group
#' (with it, the mean change is compared with the difference of the means). A mean of 0 is not read.
#' On 1,879 corrected comparisons with both, no row has it.
#' @noRd
.flag_change_is_endpoint <- function(x) {
  n <- nrow(x)
  flags <- rep(list(character(0)), n)
  if (!n || !all(c("mean_exp", "mean_change_exp") %in% colnames(x))) return(flags)
  v <- function(nm) .row_num(x, nm)
  me <- v("mean_exp"); mn <- v("mean_nexp"); ce <- v("mean_change_exp"); cn <- v("mean_change_nexp")
  known <- is.finite(v("mean_pre_exp")) & (is.finite(v("mean_pre_nexp")) | (!is.finite(mn) & !is.finite(cn)))
  lone <- !is.finite(mn) & !is.finite(cn)
  same_e <- is.finite(me) & is.finite(ce) & me == ce & me != 0
  same_n <- is.finite(mn) & is.finite(cn) & mn == cn & mn != 0
  se <- v("mean_sd_exp") == v("mean_change_sd_exp"); sn <- v("mean_sd_nexp") == v("mean_change_sd_nexp")
  for (i in which(!known & same_e & (same_n | lone))) {
    sds <- isTRUE(se[i]) && (lone[i] || isTRUE(sn[i]))
    flags[[i]] <- paste0(
      "[UNUSUAL] Same means at the end point and for the change: 'mean_change_exp' = 'mean_exp' = ", .row_fmt(me[i]),
      if (lone[i]) "" else paste0(", 'mean_change_nexp' = 'mean_nexp' = ", .row_fmt(mn[i])),
      if (sds) ", with the same SDs" else "",
      ". A final value was entered as a change, or a change as a final value")
  }
  flags
}

#' An entered d or g and the means and SDs of its row
#'
#' The d or g entered in 'cohen_d', 'hedges_g' or 'user_es_crude' and the means, SDs and sizes of a row
#' come from the same participants and the same outcome: they agree up to the rounding of the printed
#' values and to the SD a review divides by. The difference of the means is therefore divided by the
#' SD pooled over the groups, their average, that of each group, and that of the baseline, with and without
#' Hedges' correction, each at both ends of its rounding. A value outside all of these by more than
#' `gap_max` does not come from the data of the row. An interval does not count: the two estimates
#' share their sampling error.
#'
#' A value the changes of the row give back (the mean changes, or the pre/post means, over the SD of the
#' change, of the baseline or of the end point) is that of the changes: a note, and the value is
#' not compared with the endpoint means.
#'
#' Where half or more of the rows of a pool (three at least) disagree, the review uses another formula,
#' another time point or another sign throughout. The rows get a note.
#'
#' @param group_key the pool of each row
#' @param measure the measure requested (folded), read for a value entered without a type
#' @return list of character vectors, one per row
#' @noRd
.flag_entered_smd <- function(x, gap_max = 0.05, group_key = NULL, measure = NA_character_) {
  n <- nrow(x)
  flags <- rep(list(character(0)), n)
  if (!n || !is.finite(gap_max)) return(flags)
  if (!any(c("cohen_d", "hedges_g", "user_es_crude") %in% colnames(x))) return(flags)
  if (is.null(group_key)) group_key <- rep("all", n)
  n1 <- .row_num(x, "n_exp"); n2 <- .row_num(x, "n_nexp")
  m1 <- .row_num(x, "mean_exp"); m2 <- .row_num(x, "mean_nexp")
  s1 <- .row_sd(x, "mean", "exp", n1); s2 <- .row_sd(x, "mean", "nexp", n2)
  read <- is.finite(m1) & is.finite(m2) & is.finite(s1$sd) & is.finite(s2$sd) & is.finite(n1) & is.finite(n2) &
    n1 >= 2 & n2 >= 2 & n1 + n2 > 4
  if (!any(read)) return(flags)
  p1 <- .row_sd(x, "mean_pre", "exp", n1); p2 <- .row_sd(x, "mean_pre", "nexp", n2)
  c1 <- .row_sd(x, "mean_change", "exp", n1); c2 <- .row_sd(x, "mean_change", "nexp", n2)
  J <- 1 - 3 / (4 * (n1 + n2) - 9)
  pooled <- function(a, b) sqrt(((n1 - 1) * a^2 + (n2 - 1) * b^2) / (n1 + n2 - 2))
  avg <- function(a, b) sqrt((a^2 + b^2) / 2)
  # the ends a difference D (known to +/- hd) over an SD s (+/- hs) can take, on the absolute scale and signed
  ends <- function(D, hd, s, hs, sg) {
    lo <- pmax(abs(D) - hd, 0) / (s + hs) * J
    up <- (abs(D) + hd) / ifelse(s - hs > 0, s - hs, NA_real_)
    crossing <- abs(D) <= hd
    list(lo = lo, up = up, slo = ifelse(crossing, -up, ifelse(sg * D > 0, lo, -up)),
         sup = ifelse(crossing, up, ifelse(sg * D > 0, up, -lo)), mid = sg * D / s)
  }
  # the distance of a value e (+/- he) to the nearest of the ends, unsigned or signed
  away <- function(set, e, he, signed) {
    d <- rep(Inf, n)
    for (k in set) {
      v <- if (signed) pmax(k$slo - (e + he), (e - he) - k$sup, 0) else pmax(k$lo - (abs(e) + he), (abs(e) - he) - k$up, 0)
      d <- pmin(d, ifelse(is.finite(v), v, Inf))
    }
    d
  }
  sg_m <- .row_reverse(x, "reverse_means"); sg_p <- .row_reverse(x, "reverse_means_pre_post")
  sg_c <- .row_reverse(x, "reverse_mean_change")
  # the two means of a table, or its two SDs, are printed with the same decimals
  both <- function(a, b) ifelse(a$src == sub("_nexp$", "_exp", b$src), pmin(a$pad, b$pad), pmax(a$pad, b$pad))
  D <- m1 - m2; hD <- 2 * .common_pad(m1, m2); hs <- both(s1, s2); hp <- pmax(p1$pad, p2$pad)
  hc <- pmax(c1$pad, c2$pad)
  sds <- list(list(pooled(s1$sd, s2$sd), hs), list(avg(s1$sd, s2$sd), hs), list(s2$sd, hs), list(s1$sd, hs),
              list(pooled(p1$sd, p2$sd), hp))
  end_set <- lapply(sds, function(k) ends(D, hD, k[[1]], k[[2]], sg_m))
  pre1 <- .row_num(x, "mean_pre_exp"); pre2 <- .row_num(x, "mean_pre_nexp")
  Dp <- D - (pre1 - pre2); hDp <- hD + 2 * .common_pad(pre1, pre2)
  mc1 <- .row_num(x, "mean_change_exp"); mc2 <- .row_num(x, "mean_change_nexp")
  Dc <- mc1 - mc2; hDc <- 2 * .common_pad(mc1, mc2)
  chg_sd <- list(list(pooled(c1$sd, c2$sd), hc), sds[[1]], sds[[5]])
  chg_set <- c(lapply(chg_sd, function(k) ends(Dp, hDp, k[[1]], k[[2]], sg_p)),
               lapply(chg_sd, function(k) ends(Dc, hDc, k[[1]], k[[2]], sg_c)))
  # the SD an SE entered in its place would give
  as_se <- list(ends(D, hD, pooled(s1$sd * sqrt(n1), s2$sd * sqrt(n2)), hs * sqrt(pmax(n1, n2)), sg_m))

  type_u <- if ("user_es_original_measure_crude" %in% colnames(x)) {
    tt <- .user_normalise_type(x$user_es_original_measure_crude)
    ifelse(tt$blank, measure, tt$type)
  } else rep(measure, n)
  entered <- list(user_es_crude = list(rev = "reverse_user_es_crude", ok = type_u %in% c("d", "g")),
                  cohen_d = list(rev = "reverse_d", ok = rep(TRUE, n)),
                  hedges_g = list(rev = "reverse_g", ok = rep(TRUE, n)))
  others <- c(cohen_d_change = "reverse_cohen_d_change", hedges_g_change = "reverse_hedges_g_change",
              cohen_d_adj = "reverse_d")
  tab <- lapply(names(entered), function(cc) {
    e <- .row_num(x, cc) * .row_reverse(x, entered[[cc]]$rev)
    on <- read & entered[[cc]]$ok & is.finite(e)
    he <- if (cc == "user_es_crude") .common_pad(e, .row_num(x, "user_ci_lo_crude"), .row_num(x, "user_ci_up_crude")) else .print_pad(e)
    un <- away(end_set, e, he, FALSE); sn <- away(end_set, e, he, TRUE)
    chg <- away(chg_set, e, he, TRUE)
    # of the changes, with the other sign
    chg_turned <- chg > gap_max & away(chg_set, e, he, FALSE) <= 0.02
    # the same value in the column of another analysis: the report's own estimate, on the changes or adjusted
    other <- rep("", n)
    for (oc in names(others)) {
      v <- .row_num(x, oc) * .row_reverse(x, others[[oc]])
      same <- !nzchar(other) & is.finite(v) & is.finite(e) & abs(e - v) <= pmin(he, .print_pad(v)) + 1e-9
      other[which(same)] <- oc
    }
    data.frame(i = seq_len(n), col = cc, e = e, on = on, un = un, sn = sn, chg = chg, chg_turned = chg_turned, other = other,
               turned = .row_reverse(x, entered[[cc]]$rev) < 0,
               se_like = away(as_se, e, he, TRUE) <= 0.005 & abs(e) >= 0.1, stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, tab)
  tab <- tab[tab$on, , drop = FALSE]
  if (!nrow(tab)) return(flags)
  tab$off <- tab$sn > gap_max
  # a value of the changes: within 0.02 of what they give, the threshold of the sign convention
  tab$of_change <- tab$off & (tab$chg <= 0.02 | nzchar(tab$other))
  tab$off[tab$off & (tab$chg <= gap_max | nzchar(tab$other))] <- FALSE
  gk <- group_key[tab$i]
  for (j in which(tab$off | tab$of_change)) {
    i <- tab$i[j]
    val <- paste0("'", tab$col[j], "' = ", if (tab$turned[j]) paste0(.row_fmt(-tab$e[j]), " (reversed)") else .row_fmt(tab$e[j]))
    if (tab$of_change[j]) {
      flags[[i]] <- c(flags[[i]], paste0(
        "[INFO] Entered SMD of another analysis: ", val, " is ",
        if (nzchar(tab$other[j])) paste0("the value of '", tab$other[j], "'") else "what the changes of the row give",
        ", not what its end-point means give (", .row_fmt(round(end_set[[1]]$mid[i], 3)), ")"))
      next
    }
    same_pool <- which(gk == gk[j])
    k_off <- length(unique(tab$i[same_pool][tab$off[same_pool]])); k_all <- length(unique(tab$i[same_pool]))
    lo <- min(vapply(end_set, function(k) k$slo[i], 0), na.rm = TRUE)
    up <- max(vapply(end_set, function(k) k$sup[i], 0), na.rm = TRUE)
    given <- paste0(.row_fmt(round(end_set[[1]]$mid[i], 3)), " (", .row_fmt(round(lo, 3)), " to ", .row_fmt(round(up, 3)),
                    " with their rounding and the usual SDs)")
    flags[[i]] <- c(flags[[i]], if (k_off >= 3L && k_off >= k_all / 2) {
      paste0("[INFO] Entered SMDs of another convention: ", val, " while the means and SDs of the row give ", given,
             ", as for ", k_off, " of the ", k_all, " rows of the pool with both. The review may use another formula, ",
             "time point or sign throughout")
    } else {
      paste0("[DISCORDANT] Entered SMD that the means do not give: ", val, " while the means and SDs of the row give ", given,
             if (tab$un[j] <= gap_max) ". The sign is the opposite one" else
               if (tab$chg_turned[j]) ". It is what the changes of the row give with the other sign" else
                 if (tab$se_like[j]) ". It is what they give when the SDs are read as SEs" else
                 paste0(". Both should come from the same participants and outcome: one of them is of another time point, subgroup or ",
                         "analysis, or is wrong, unless the report itself prints the two so"))
    })
  }
  flags
}

#' An entered mean difference and the means of its row
#'
#' The same reading as that of an entered d or g (.flag_entered_smd()): the difference in 'md', or in
#' 'user_es_crude' as an md, is that of the means of the row up to the rounding. The distance is given in SDs of
#' the outcome, so that one limit serves the two. The difference of the changes, or the value of another analysis
#' of the row ('md_change', 'ancova_md'), is noted.
#'
#' On 726 corrected comparisons with both, 25 rows of 13 reports are further than 0.05 SD. Most of those read in the
#' report are the difference of a model, printed beside the raw means and entered as a crude one. Before correction,
#' 13 of 28 rows had a wrong value, and 4 of these had no other alert.
#' @noRd
.flag_entered_md <- function(x, gap_max = 0.05, group_key = NULL, measure = NA_character_) {
  n <- nrow(x)
  flags <- rep(list(character(0)), n)
  if (!n || !is.finite(gap_max) || !any(c("md", "user_es_crude") %in% colnames(x))) return(flags)
  if (is.null(group_key)) group_key <- rep("all", n)
  v <- function(nm) .row_num(x, nm)
  m1 <- v("mean_exp"); m2 <- v("mean_nexp")
  s1 <- .row_sd(x, "mean", "exp", v("n_exp"))$sd; s2 <- .row_sd(x, "mean", "nexp", v("n_nexp"))$sd
  s <- sqrt((s1^2 + s2^2) / 2)
  D <- (m1 - m2) * .row_reverse(x, "reverse_means"); hD <- 2 * .common_pad(m1, m2)
  read <- is.finite(D) & is.finite(s) & s > 0
  if (!any(read)) return(flags)
  p1 <- v("mean_pre_exp"); p2 <- v("mean_pre_nexp"); c1 <- v("mean_change_exp"); c2 <- v("mean_change_nexp")
  Dp <- ((m1 - p1) - (m2 - p2)) * .row_reverse(x, "reverse_means_pre_post"); hDp <- hD + 2 * .common_pad(p1, p2)
  Dc <- (c1 - c2) * .row_reverse(x, "reverse_mean_change"); hDc <- 2 * .common_pad(c1, c2)
  type_u <- if ("user_es_original_measure_crude" %in% colnames(x)) {
    tt <- .user_normalise_type(x$user_es_original_measure_crude)
    ifelse(tt$blank, measure, tt$type)
  } else rep(measure, n)
  others <- c(md_change = "reverse_md_change", ancova_md = "reverse_ancova_md")
  tab <- do.call(rbind, lapply(c("md", "user_es_crude"), function(cc) {
    rv <- .row_reverse(x, paste0("reverse_", cc))
    e <- v(cc) * rv
    he <- if (cc == "md") .common_pad(e, v("md_ci_lo"), v("md_ci_up")) else .common_pad(e, v("user_ci_lo_crude"), v("user_ci_up_crude"))
    away <- function(t, h) {
      d <- pmax(abs(e - t) - he - h, 0) / s
      ifelse(is.finite(d), d, Inf)
    }
    other <- rep("", n)
    for (oc in names(others)) {
      o <- v(oc) * .row_reverse(x, others[[oc]])
      other[which(!nzchar(other) & is.finite(o) & is.finite(e) & abs(e - o) <= pmin(he, .print_pad(o)) + 1e-9)] <- oc
    }
    data.frame(i = seq_len(n), col = cc, e = e, on = read & is.finite(e) & (cc == "md" | type_u %in% "md"), off = away(D, hD) > gap_max,
               turned = rv < 0, un = away(-D, hD), chg = pmin(away(Dp, hDp), away(Dc, hDc)), other = other, stringsAsFactors = FALSE)
  }))
  tab <- tab[tab$on & tab$off, , drop = FALSE]
  if (!nrow(tab)) return(flags)
  noted <- tab$chg <= 0.02 | nzchar(tab$other)
  with_both <- read & (is.finite(v("md")) | (is.finite(v("user_es_crude")) & type_u %in% "md"))
  for (j in seq_len(nrow(tab))) {
    i <- tab$i[j]
    val <- paste0("'", tab$col[j], "' = ", if (tab$turned[j]) paste0(.row_fmt(-tab$e[j]), " (reversed)") else .row_fmt(tab$e[j]))
    if (noted[j]) {
      flags[[i]] <- c(flags[[i]], paste0(
        "[INFO] Entered mean difference of another analysis: ", val, " is ",
        if (nzchar(tab$other[j])) paste0("the value of '", tab$other[j], "'") else "what the changes of the row give",
        ", not the difference of its end-point means (", .row_fmt(signif(D[i], 4)), ")"))
      next
    }
    k_off <- length(unique(tab$i[!noted & group_key[tab$i] == group_key[i]]))
    k_all <- sum(with_both & group_key == group_key[i])
    given <- paste0(.row_fmt(signif(D[i], 4)), " (", .row_fmt(signif(max(abs(tab$e[j] - D[i]) - hD[i], 0) / s[i], 2)), " SD away)")
    flags[[i]] <- c(flags[[i]], if (k_off >= 3L && k_off >= k_all / 2) {
      paste0("[INFO] Entered mean differences of another convention: ", val, " while the means of the row give ", given, ", as for ",
             k_off, " of the ", k_all, " rows of the pool with both. The review may use an adjusted difference, another time point or sign throughout")
    } else {
      paste0("[DISCORDANT] Entered mean difference that the means do not give: ", val, " while the means of the row give ", given,
             if (tab$un[j] <= gap_max) ". The sign is the opposite one" else
               paste0(". Both should come from the same participants and outcome: one of them is adjusted (its columns are ",
                      "then those of 'ancova_md'), of another time point or subgroup, or is wrong, unless the report itself prints the two so"))
    })
  }
  flags
}

#' Whether the SE or the interval of a group gives back its SD (V12)
#' @param sd_col the column of the SD, `i` the row
#' @noRd
.sd_given_back <- function(x, sd_col, i) {
  arm <- if (grepl("_nexp$", sd_col)) "nexp" else "exp"
  stem <- sub("_sd_(exp|nexp)$", "", sd_col)
  v <- function(nm) .row_num(x[i, , drop = FALSE], nm)
  N <- v(paste0("n_", arm)); s <- v(sd_col); se <- v(paste0(stem, "_se_", arm))
  if (!is.finite(N) || N < 3 || !is.finite(s)) return(FALSE)
  q <- c(stats::qnorm(0.975), stats::qt(0.975, N - 1))
  back <- if (is.finite(se) && se > 0) se * sqrt(N) else
    (v(paste0(stem, "_ci_up_", arm)) - v(paste0(stem, "_ci_lo_", arm))) / (2 * q) * sqrt(N)
  isTRUE(any(back > 0 & abs(log(back / s)) < 0.05))
}

#' The routes a message on two methods names
#' @noRd
.msg_routes <- function(msg, routes) {
  routes[vapply(routes, function(r) grepl(paste0("(?<![A-Za-z0-9_])", r, "(?![A-Za-z0-9_])"), msg, perl = TRUE), logical(1))]
}

#' The messages that compare the methods of a row, once an entered d or g was read against its means
#'
#' A value the means do not give (.flag_entered_smd()) is named once: the low overlap of its interval with
#' that of the means says the same thing less clearly. A value of the changes is not compared with the
#' endpoint means.
#' @param msgs the messages of the row
#' @noRd
.settle_entered_smd <- function(msgs) {
  hit <- grepl("^\\[(DISCORDANT|INFO)\\] Entered (SMD|mean difference) (that the means|of another analysis)", msgs)
  if (!any(hit)) return(msgs)
  end_rt <- c("means_sd", "means_se", "means_ci", "means_sd_pooled")
  # a value of the changes with the other sign keeps the messages that compare its direction
  hit <- hit & !grepl("the changes of the row give with the other sign", msgs, fixed = TRUE)
  for (m in msgs[hit]) {
    col <- sub("^[^']*'([^']+)'.*$", "\\1", m)
    rt <- if (identical(col, "user_es_crude")) "user_input_crude" else if (identical(col, "md")) c("md_sd", "md_se", "md_ci", "md_pval") else col
    named <- vapply(msgs, function(z) {
      if (!grepl("^\\[(INFO|DISCORDANT)\\] ", z) || grepl("\\] Entered (SMD|mean diff)", z)) return(FALSE)
      if (!(.sign_convention_dropped(sub("^\\[INFO\\]", "[DISCORDANT]", z)))) return(FALSE)
      length(.msg_routes(z, rt)) == 1L && length(.msg_routes(z, end_rt)) >= 1L
    }, logical(1))
    drop <- if (startsWith(m, "[INFO]")) {
      named | (any(named) & grepl("^\\[DISCORDANT\\] High dispersion", msgs))
    } else named & grepl("Low CI overlap", msgs, fixed = TRUE)
    msgs <- msgs[!drop]
  }
  msgs
}

#' A ratio that is the inverse of the one its row gives
#'
#' The odds, risk, rate or hazard ratio a study prints for the other reference category is exactly the inverse
#' of the one of its table, with the same interval width. The two agree: the methods of the row are not
#' reported as discordant, and a note names the column that puts them in one direction.
#' @param mn,mx,mn_se,mx_se,mn_rt,mx_rt the smallest and largest estimates of each row, their SEs and routes
#' @param used the route that gives the estimate of the row
#' @param raw the input data, `idx` the row of `raw` of each row
#' @return character vector, the note of each row, NA where the row has none
#' @noRd
.inverse_ratio <- function(mn, mx, mn_se, mx_se, mn_rt, mx_rt, used, measure, exp, raw, idx) {
  n <- length(mn)
  out <- rep(NA_character_, n)
  if (!length(measure) || !measure %in% c("logor", "logrr", "logirr", "loghr") || is.null(mx) || is.null(mn_rt) ||
      is.null(mx_rt) || is.null(mn_se) || is.null(mx_se)) return(out)
  lg <- function(v) if (isTRUE(exp)) suppressWarnings(log(v)) else v
  l1 <- lg(mn); l2 <- lg(mx)
  col_of <- function(rt) {
    m <- regmatches(rt, regexec("^(or|rr|irr)(_(se|ci|pval))?$", rt))[[1]]
    if (length(m)) return(m[2])
    if (rt %in% c("user_input_crude", "user_input_adj")) return(sub("input", "es", rt))
    NA_character_
  }
  for (i in which(is.finite(l1) & is.finite(l2) & l1 < -0.05 & l2 > 0.05 & is.finite(mn_se) & is.finite(mx_se))) {
    if (mn_se[i] <= 0 || mx_se[i] <= 0 || abs(log(mn_se[i] / mx_se[i])) > log(1.25)) next
    rts <- as.character(c(mn_rt[i], mx_rt[i]))
    cols <- vapply(rts, col_of, "")
    if (all(is.na(cols)) || identical(cols[[1]], cols[[2]])) next
    # what the rounding of the entered ratio leaves open on the log scale
    pad <- vapply(cols[!is.na(cols)], function(cc) {
      at <- function(nm) if (nm %in% colnames(raw)) suppressWarnings(as.numeric(raw[[nm]][idx[i]])) else NA_real_
      v <- at(cc)
      ci <- if (startsWith(cc, "user")) c(sub("_es_", "_ci_lo_", cc), sub("_es_", "_ci_up_", cc)) else paste0(cc, c("_ci_lo", "_ci_up"))
      if (is.finite(v) && v > 0) .common_pad(v, at(ci[1]), at(ci[2])) / v else 0
    }, 0)
    # the rounding must leave the inverse and the ratio itself apart
    tol <- max(0.005, 1.05 * sum(pad))
    if (abs(l1[i] + l2[i]) > tol || min(abs(l1[i]), abs(l2[i])) < 4 * tol) next
    k <- which(!is.na(cols))[1]
    f <- function(v) .row_fmt(signif(if (isTRUE(exp)) v else base::exp(v), 3))
    out[i] <- paste0(
      "[INFO] Ratio that is the inverse of that of the row: ", f(mn[i]), " (", rts[1], ") and ", f(mx[i]), " (", rts[2],
      "), which is one result with the other reference category. The effect size of the row is that of ", used[i],
      ": 'reverse_", cols[[k]], "' = TRUE turns the entered one, if the groups of the row are the right way round")
  }
  out
}
