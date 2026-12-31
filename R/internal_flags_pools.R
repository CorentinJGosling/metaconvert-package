# Six checks between the rows of a pool. Two are described with their functions below: the study entered in
# another unit (.flag_study_unit()) and the SDs that lost their decimal point (.lost_decimal()). The four
# others come from the calibration of metaDETECT on the EBIACT umbrella review (decided by the maintainer for 2.0.3 on 2026-12-12; prototypes in
# audit/2026-12-10-calibration-ebiact/scripts/etape6/, 42_convention.R, 43_cases_vides.R and
# 50_m_signe_retourne.R; the lot in audit/2026-12-08-v203-cran/lot_cal/):
#
#   A  the sign convention of a pool (d, g): a value the user entered that a method of its row
#      gives back with the opposite sign, or only under the SD of the changes, is a convention
#      of the review when the values of its pool that a method gives back (with their own sign
#      under the settings of the analysis included) mostly agree with it; the methods of the row
#      are then not compared (its [DISCORDANT] messages that compare methods leave) and a note
#      says why;
#   D  the 2x2 tables without events: the SE outlier messages of D2 are not given to a log odds
#      ratio or a log risk ratio entered without counts whose SE no table with an event and a
#      non-event in each group reaches, and the large-SE message of F2 is not given to an
#      effect and an SE that are exactly those of a table without any event at the row's group
#      sizes;
#   M  the minority sign of a pool, at two levels: a row whose sign is that of at most a quarter
#      of its pool, as large as the majority, and which agrees clearly better with the other
#      rows once reversed is flagged when reversing it changes the conclusion of the pool, or when
#      it agrees much better ([UNUSUAL]), noted otherwise ([INFO]);
#   PC the SE of an entered d or g below the convention that the other rows of its pool share.
#
# Each is read by .flag_es_quality(), on the comparison representatives, pool by pool
# (flag_group, and the estimation scope under format_adjusted = "long"), under enable_cross_row.
# No estimate and no SE moves.

#' Whether an effect and its SE are those of a 2x2 table without any event
#'
#' The table of the row's two group sizes with no event in either group (or events only),
#' 0.5 added to every cell, has log odds ratio +/- log((n2 + 0.5) / (n1 + 0.5)) and SE
#' sqrt(4 + 1 / (n1 + 0.5) + 1 / (n2 + 0.5)): its effect and its SE are fixed by the group
#' sizes. Under d or g the same table goes through the Cox transform (x sqrt(3) / pi), with or
#' without Hedges' J (1 - 3 / (4 N - 9), on the effect and the SE, or on the effect only).
#' The effect is read within 0.006 + 0.5% of its absolute value, the SE between 0.98 and 1.02 x
#' qt(0.975, n1 + n2 - 2) / qnorm(0.975) times that of the table (an interval built on t). A
#' table with one empty cell is not recognised: hundreds of tables of 30 to 60 per group give an
#' (effect, SE) pair within rounding of an ordinary one (`table_zero()` of
#' 43_cases_vides.R; the reading of one empty cell lost a documented error).
#' @param es effect on the analysis scale (the log odds ratio, not the odds ratio)
#' @param se its SE (log scale for a ratio)
#' @param n1,n2 the group sizes the route of the row read
#' @param measure the measure analysed ("logor", "d", "g"; FALSE for any other)
#' @return logical vector
#' @noRd
.zero_event_table <- function(es, se, n1, n2, measure) {
  n <- length(es)
  out <- rep(FALSE, n)
  if (!length(measure) || !measure %in% c("logor", "d", "g") || !n) return(out)
  n1 <- rep_len(suppressWarnings(as.numeric(n1)), n)
  n2 <- rep_len(suppressWarnings(as.numeric(n2)), n)
  ok <- is.finite(es) & is.finite(se) & se > 0 & is.finite(n1) & is.finite(n2) & n1 >= 1 & n2 >= 1
  for (i in which(ok)) {
    lor <- log((n2[i] + 0.5) / (n1[i] + 0.5))
    slor <- sqrt(4 + 1 / (n1[i] + 0.5) + 1 / (n2[i] + 0.5))
    df <- n1[i] + n2[i] - 2
    tq <- if (df >= 1) stats::qt(0.975, df) / stats::qnorm(0.975) else 1
    cand <- if (identical(measure, "logor")) {
      rbind(c(lor, slor))
    } else {
      k <- sqrt(3) / pi
      N <- n1[i] + n2[i]
      J <- if (N >= 3) 1 - 3 / (4 * N - 9) else NA_real_
      rbind(c(lor * k, slor * k), c(lor * k * J, slor * k * J), c(lor * k * J, slor * k))
    }
    hit <- abs(abs(cand[, 1]) - abs(es[i])) <= 0.006 + 0.005 * abs(es[i]) &
      se[i] >= 0.98 * cand[, 2] & se[i] <= 1.02 * tq * cand[, 2]
    out[i] <- any(hit %in% TRUE)
  }
  out
}

#' Whether the SE of a log ratio entered without counts is above that of every full table
#'
#' The largest SE of a 2x2 table with at least one event and one non-event in each group is
#' sqrt(2 + 1 / (n1 - 1) + 1 / (n2 - 1)) for the log odds ratio (one event in each group) and
#' sqrt(2 - 1 / n1 - 1 / n2) for the log risk ratio (Katz), sqrt(2) without the group sizes. An
#' SE above it comes from a table with an empty cell (and its continuity correction), whose SE is
#' large by construction: the SE outlier messages of D2 say nothing of an error there (`d2v()` of
#' 43_cases_vides.R). Rows that give the cases of a group are read by their table and are left out.
#' @param se the SE the route of the row read (log scale)
#' @param n1,n2 the group sizes the route read
#' @param measure "logor" or "logrr" (FALSE for any other)
#' @param has_counts TRUE where the row gives n_cases_exp or n_cases_nexp
#' @return logical vector
#' @noRd
.se_above_full_table <- function(se, n1, n2, measure, has_counts) {
  n <- length(se)
  out <- rep(FALSE, n)
  if (!length(measure) || !measure %in% c("logor", "logrr") || !n) return(out)
  n1 <- rep_len(suppressWarnings(as.numeric(n1)), n)
  n2 <- rep_len(suppressWarnings(as.numeric(n2)), n)
  n1[!is.finite(n1) | n1 <= 0] <- NA_real_
  n2[!is.finite(n2) | n2 <= 0] <- NA_real_
  smax <- if (identical(measure, "logor")) {
    sqrt(2 + 1 / pmax(n1 - 1, 1) + 1 / pmax(n2 - 1, 1))
  } else {
    sqrt(pmax(2 - 1 / n1 - 1 / n2, 0))
  }
  smax[!is.finite(smax)] <- sqrt(2)
  !(rep_len(has_counts, n) %in% TRUE) & is.finite(se) & se > smax
}

#' DerSimonian-Laird random-effects pool of estimates y with sampling variances v
#' @return list(mu, se, t2, p): the pooled estimate, its SE, tau^2 and the two-sided p-value of
#'   its z test (metafor::rma(method = "DL") gives the same)
#' @noRd
.dl_pool <- function(y, v) {
  w <- 1 / v
  k <- length(y)
  mf <- sum(w * y) / sum(w)
  q <- sum(w * (y - mf)^2)
  cc <- sum(w) - sum(w^2) / sum(w)
  t2 <- if (k > 1 && cc > 0) max(0, (q - (k - 1)) / cc) else 0
  ws <- 1 / (v + t2)
  mu <- sum(ws * y) / sum(ws)
  se <- sqrt(1 / sum(ws))
  list(mu = mu, se = se, t2 = t2, p = 2 * stats::pnorm(-abs(mu / se)))
}

#' M: the minority sign of a pool, at two levels
#'
#' On the rows of one pool (comparison representatives), the effect read on the analysis scale
#' (the log for a ratio). With at least `minority_sign_min_rows` rows of finite non-zero effect,
#' the rows of the minority sign are designated when they are at most `minority_sign_max_share` of
#' these rows and their absolute effect reaches `minority_sign_size_ratio` times the median
#' absolute effect of the majority; nothing when one sign is absent or the two are tied (`signe_min()`
#' of lib6.R). A designated row is then read against the other rows of the pool with a finite SE
#' (at least `minority_sign_min_rows` with it): z = (y - mu) / sqrt(v + tau^2 + se(mu)^2), mu, tau^2
#' and se(mu) the DerSimonian-Laird pool of the other rows, zf the same for -y, and the row is kept
#' when z^2 - zf^2 > `minority_sign_flip_min` (its reversed sign agrees clearly better with the other
#' rows). [UNUSUAL] when reversing it changes the conclusion of the pool, sign(mu) x (p < 0.05) of
#' the DerSimonian-Laird pool of all these rows, or when z^2 - zf^2 > `minority_sign_flip_clear`;
#' [INFO] otherwise (50_m_signe_retourne.R, the
#' definition of the coordination, question 9 of the maintainer).
#' @param es,se effect (natural scale under `exp` for a ratio) and SE of the rows of the pool
#' @param skip TRUE for a row neither read nor designated (an effect and SE of a table without any
#'   event, .zero_event_table())
#' @param mean_sign the sign the two means of each row share (NA: they differ, or are not known). A row
#'   whose means are on the other side of 0 than those of most rows was measured, or entered, on a scale
#'   of the other direction: the message says it. Alone it is no alert (mean changes and z scores do it on
#'   correct rows)
#' @return list of character vectors, one per row
#' @noRd
.flag_minority_sign <- function(es, se, opts, measure, exp = FALSE, skip = NULL,
                                info_used = NULL, mean_sign = NULL) {
  n <- length(es)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)
  if (!isTRUE(opts$enable_cross_row) || !isTRUE(opts$minority_sign) || !n) return(flags)
  if (!length(measure) || !measure %in% c("d", "g", "md", "logor", "logrr")) return(flags)
  on_exp <- isTRUE(exp) && measure %in% c("logor", "logrr")
  y <- suppressWarnings(as.numeric(es))
  if (on_exp) y <- ifelse(is.finite(y) & y > 0, log(y), NA_real_)
  s <- suppressWarnings(as.numeric(se))
  sk <- if (is.null(skip)) rep(FALSE, n) else rep_len(skip, n) %in% TRUE
  kmin <- opts$minority_sign_min_rows
  qmax <- opts$minority_sign_max_share
  fm <- opts$minority_sign_size_ratio
  dmin <- opts$minority_sign_flip_min

  ok <- is.finite(y) & y != 0 & !sk
  i_ok <- which(ok)
  k <- length(i_ok)
  if (k < kmin) return(flags)
  np <- sum(y[i_ok] > 0)
  nn <- sum(y[i_ok] < 0)
  m <- min(np, nn)
  if (m == 0 || np == nn || m > qmax * k + 1e-9) return(flags)
  maj_pos <- np > nn
  mino <- if (maj_pos) y[i_ok] < 0 else y[i_ok] > 0
  med_maj <- stats::median(abs(y[i_ok][!mino]))
  des <- i_ok[mino & abs(y[i_ok]) >= fm * med_maj]
  if (!length(des)) return(flags)
  p_rows <- which(ok & is.finite(s) & s > 0)
  if (length(p_rows) < kmin) return(flags)
  v <- s^2
  full <- .dl_pool(y[p_rows], v[p_rows])
  conc <- function(f) sign(f$mu) * (f$p < 0.05)

  lab <- if (on_exp) sub("^log", "", measure) else measure
  shown <- function(x) if (on_exp) exp(x) else x
  f3 <- function(x) sprintf("%.3f", round(x, 3) + 0)
  f2 <- function(x) sprintf("%.2f", round(x, 2) + 0)
  fp <- function(p) if (p < 0.001) "p < 0.001" else paste0("p = ", formatC(p, digits = 2, format = "fg", flag = "#"))
  pool_txt <- function(f) {
    paste0(f3(shown(f$mu)), " [", f3(shown(f$mu - stats::qnorm(0.975) * f$se)), ", ",
           f3(shown(f$mu + stats::qnorm(0.975) * f$se)), "] (", fp(f$p), ")")
  }
  side_maj <- if (on_exp) (if (maj_pos) "above 1" else "below 1") else (if (maj_pos) "positive" else "negative")
  n_maj <- if (maj_pos) np else nn

  for (r in des) {
    if (!r %in% p_rows) next
    o <- setdiff(p_rows, r)
    a <- .dl_pool(y[o], v[o])
    d <- sqrt(v[r] + a$t2 + a$se^2)
    z <- (y[r] - a$mu) / d
    zf <- (-y[r] - a$mu) / d
    dd <- z^2 - zf^2
    if (!is.finite(dd) || dd <= dmin) next
    y2 <- y[p_rows]
    y2[match(r, p_rows)] <- -y[r]
    flip <- .dl_pool(y2, v[p_rows])
    changed <- !identical(conc(full), conc(flip))
    clear <- dd > opts$minority_sign_flip_clear
    msuf <- if (!is.null(info_used) && length(info_used) >= r) .method_suffix(info_used[r]) else ""
    head <- paste0("Sign opposite to most of the pool: ", lab, " = ", f3(shown(y[r])), ", while ",
                   n_maj, " of the ", k, " rows with an estimate are ", side_maj,
                   ". Reversed, the row would agree better with the other rows: it is ",
                   f2(abs(z)), " standard deviations from their prediction, ", f2(abs(zf)), " once reversed")
    if (length(mean_sign) >= r && is.finite(mean_sign[r])) {
      ms <- mean_sign[-r][is.finite(mean_sign[-r])]
      if (length(ms) >= 3L && mean(ms != mean_sign[r]) >= 0.8) {
        head <- paste0(head, ". Its two means are ", if (mean_sign[r] < 0) "negative" else "positive", " and those of ",
                       sum(ms != mean_sign[r]), " of the ", length(ms), " other rows ",
                       if (mean_sign[r] < 0) "positive" else "negative", ", as on a scale of the other direction")
      }
    }
    flags[[r]] <- if (changed) {
      paste0("[UNUSUAL] ", head, ". Reversing it changes the pooled estimate of these rows from ",
             pool_txt(full), " to ", pool_txt(flip),
             ": check the direction of this row (the groups, the scale or the sign of the value)", msuf)
    } else {
      paste0(if (clear) "[UNUSUAL] " else "[INFO] ", head, ". Reversing it does not change the conclusion of the pool, ",
             pool_txt(full), ": an opposite effect is possible, but check the direction of this row", msuf)
    }
  }
  flags
}

#' A: the methods a value entered by the user is read against
#'
#' The two-group means routes of a d or g: endpoint means, pre/post means and mean changes, with
#' their SD, SE or CI (the prototype's data gave SDs only). The routes of a p-value, of a test
#' statistic or of a rank test are not read: their sign can come from an unsigned entry.
#' @noRd
.sign_convention_routes <- function() {
  c("means_sd", "means_se", "means_ci",
    "means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post",
    "mean_change_sd", "mean_change_se", "mean_change_ci")
}

#' A: the messages a row that follows the sign convention of its pool loses
#'
#' Those that compare two methods of the row, or the entered value with a method: the
#' dispersion of the estimates, the overlap of their intervals, their difference, their
#' direction, their precision, and an endpoint estimate against a change estimate (or the
#' means against the medians) beyond chance. A sign convention explains why the entered
#' value and a method differ. It does not explain a check of the row's own values, so the
#' other [DISCORDANT] messages stay: the interval entered against its SE, the pre-post
#' correlation of the row, a mean change that is not the difference of its pre/post means
#' (the maintainer's answer of 2026-12-13, lot_cal/questions.md Q1; the prototype removed
#' every [DISCORDANT]). The list is positive, so a [DISCORDANT] message added later stays.
#' @param msgs character vector of messages
#' @return logical vector, TRUE for a message the accepted row loses
#' @noRd
.sign_convention_dropped <- function(msgs) {
  grepl(paste0("^\\[DISCORDANT\\] (High dispersion|Zero CI overlap|Low CI overlap|Large min-max difference|",
               "Large difference between|Direction disagreement|Precision disagreement|",
               "(Endpoint and change estimates|Estimates from the means and from the medians|",
               "An endpoint estimate from medians and a change estimate) differ beyond chance)"), msgs)
}

#' A: the sign convention of a pool
#'
#' Rows: the comparison representatives of the crude scope (or of an unsplit object) that carry a
#' value the user entered (route user_input_crude) beside at least one route of
#' .sign_convention_routes() that gives the row an estimate. The routes are read three ways: as
#' convert_df() computed them, and called again (.route_reread(), so through .flags_route_call(): no
#' state of the session changes) under pre_post_to_smd = "morris_dz" with pool_sd = TRUE and with
#' pool_sd = FALSE (the SD of the changes, pooled over the two groups or of each group; endpoint
#' routes read no standardizer of the change and give the same value). The value is given back by a
#' route within `tol` of its estimate, with the opposite sign within `tol` of minus its estimate when
#' its absolute value is above `tol`.
#'
#' Sign of a row: -1 when given back with the opposite sign (any reading) and never with the same
#' sign; +1 when given back with the same sign under a "morris_dz" reading only, and neither by a
#' route read as convert_df() read it nor with the opposite sign; none otherwise (a value the route
#' of the call gives back with its sign is no convention: Dionne-Odom 2020 of validation set no. 1,
#' an SE entered as an SD, is given back by the route that reads the same SDs). Sign of the pool:
#' read on every row a method gives back, as the prototype read it (42_convention.R, signe_pool()):
#' +1 for a row given back with its own sign by any reading, the route of the call included, and
#' never with the opposite sign; -1 for a row given back with the opposite sign only (`ps`). The
#' pool takes the sign of the majority of these rows when they are two or more, +1 for a single row
#' of +1, 0 otherwise. A row is accepted when its sign of a row (`sgn`, above) is +1 in a pool of
#' sign 0 or more, or -1 in a pool of sign -1. A row the route of the call gives back with its sign
#' therefore counts in the sign of the pool but is never accepted (qA-01 of the verification of
#' 2026-12-13: read on the signed rows only, the sign of an ordinary pool came from its sign errors
#' alone, and two of them were accepted as a convention).
#' @param res_n the number of rows of the frame of .flag_es_quality()
#' @param rep_i the comparison representatives (cmp_rep_i), `cmp_map` every row to its slot
#' @param row_idx_map the row of raw_data of each row
#' @param on_scope TRUE for the rows of the scope A reads
#' @param route_es the estimate of every route, aligned with raw_data (summary())
#' @param group_key the pool of each row
#' @param mixed attr(<metaConvert>, "mixed_dispersion") or NULL
#' @return list(accept, note): logical of length res_n, and a list of one note per accepted row
#' @noRd
.sign_convention <- function(res_n, rep_i, cmp_map, row_idx_map, on_scope, route_es, raw_data,
                             group_key, measure, mixed = NULL, tol = 0.02) {
  note <- vector("list", res_n)
  for (i in seq_len(res_n)) note[[i]] <- character(0)
  out <- list(accept = rep(FALSE, res_n), note = note)
  if (!res_n || is.null(route_es) || is.null(raw_data) || !measure %in% c("d", "g")) return(out)
  num <- function(fr) {
    if (is.null(fr) || is.null(fr$value)) return(rep(NA_real_, res_n))
    suppressWarnings(as.numeric(as.character(fr$value)))[row_idx_map]
  }
  u <- num(route_es[["user_input_crude"]])
  rts <- intersect(.sign_convention_routes(), names(route_es))
  if (!length(rts)) return(out)
  call_v <- vapply(rts, function(rt) num(route_es[[rt]]), numeric(res_n))
  if (res_n == 1L) call_v <- matrix(call_v, nrow = 1L, dimnames = list(NULL, rts))
  rows <- rep_i[on_scope[rep_i] & is.finite(u[rep_i]) & !is.na(row_idx_map[rep_i]) &
                  rowSums(is.finite(call_v[rep_i, , drop = FALSE])) > 0]
  if (!length(rows)) return(out)

  # the routes of the change, called again under the SD of the changes (pooled, then of each group),
  # on the rows where convert_df() gave them an estimate
  pp <- rts[vapply(rts, function(rt) {
    f <- .route_function(rt)
    !is.null(f) && "pre_post_to_smd" %in% names(formals(f))
  }, logical(1))]
  el <- expand.grid(k = seq_along(rows), rt = pp, stringsAsFactors = FALSE)
  el <- el[is.finite(call_v[cbind(rows[el$k], match(el$rt, rts))]), , drop = FALSE]
  dz <- list(pooled = rep(NA_real_, nrow(el)), own = rep(NA_real_, nrow(el)))
  if (nrow(el)) {
    for (rd in c("pooled", "own")) {
      dz[[rd]] <- .route_reread(el$rt, raw_data, row_idx_map[rows[el$k]],
                                override = list(pre_post_to_smd = "morris_dz", pool_sd = identical(rd, "pooled")),
                                measure = measure, mixed = mixed)$value
    }
  }

  readings <- c(call = "under the settings of this analysis",
                pooled = "under the SD of the changes pooled over the two groups (pre_post_to_smd = 'morris_dz', pool_sd = TRUE)",
                own = "under the SD of the changes of each group (pre_post_to_smd = 'morris_dz', pool_sd = FALSE)")
  sgn <- rep(NA_real_, length(rows))
  hit_rt <- hit_rd <- rep(NA_character_, length(rows))
  ps <- rep(NA_real_, length(rows))
  eps <- 1e-9
  for (j in seq_along(rows)) {
    i <- rows[j]
    uj <- u[i]
    cand <- data.frame(rt = rts, rd = "call", v = call_v[i, ], stringsAsFactors = FALSE)
    w <- which(el$k == j)
    if (length(w)) {
      cand <- rbind(cand,
                    data.frame(rt = el$rt[w], rd = "pooled", v = dz$pooled[w], stringsAsFactors = FALSE),
                    data.frame(rt = el$rt[w], rd = "own", v = dz$own[w], stringsAsFactors = FALSE))
    }
    cand <- cand[is.finite(cand$v), , drop = FALSE]
    same <- abs(cand$v - uj) <= tol + eps
    opp <- abs(uj) > tol & abs(-cand$v - uj) <= tol + eps
    same_call <- any(same & cand$rd == "call")
    same_dz <- any(same & cand$rd != "call")
    ps[j] <- if (any(same) && !any(opp)) 1 else if (any(opp) && !any(same)) -1 else NA_real_
    if (any(opp) && !any(same)) {
      sgn[j] <- -1
      h <- which(opp)[1]
    } else if (same_dz && !same_call && !any(opp)) {
      sgn[j] <- 1
      h <- which(same & cand$rd != "call")[1]
    } else next
    hit_rt[j] <- cand$rt[h]
    hit_rd[j] <- cand$rd[h]
  }

  # the sign of each pool, on every row of the scope a method gives back (ps, not sgn: qA-01)
  gk <- group_key[rows]
  pool_sign <- rep(0, length(rows))
  for (g in unique(gk)) {
    w <- which(gk == g)
    n_p <- sum(ps[w] %in% 1)
    n_m <- sum(ps[w] %in% -1)
    pool_sign[w] <- if (n_p + n_m >= 2) sign(n_p - n_m) else if (n_p > 0) 1 else 0
  }
  acc <- (sgn %in% 1 & pool_sign >= 0) | (sgn %in% -1 & pool_sign == -1)
  if (!any(acc)) return(out)
  slot_acc <- rep(FALSE, length(rep_i))
  slot_note <- vector("list", length(rep_i))
  for (j in which(acc)) {
    s <- match(rows[j], rep_i)
    slot_acc[s] <- TRUE
    slot_note[[s]] <- if (sgn[j] < 0) {
      paste0("[INFO] Sign convention of the pool: the entered value is given back with the opposite sign by ",
             hit_rt[j], " ", readings[[hit_rd[j]]], ", as are most entered values of this pool that a method ",
             "gives back. The methods of this row are not compared")
    } else {
      paste0("[INFO] Sign convention of the pool: the entered value is given back with its own sign by ",
             hit_rt[j], " ", readings[[hit_rd[j]]], " only, and no majority of this pool gives its entered ",
             "values back with the opposite sign. The methods of this row are not compared")
    }
  }
  for (i in seq_len(res_n)) {
    s <- cmp_map[i]
    if (!is.na(s) && slot_acc[s] && on_scope[i]) {
      out$accept[i] <- TRUE
      out$note[[i]] <- slot_note[[s]]
    }
  }
  out
}

#' PC: an SE below the convention of its pool
#'
#' The SE of a d or g of two independent groups follows from the group sizes and the effect,
#' sqrt(1 / n1 + 1 / n2 + es^2 / (2 (n1 + n2))). A review applies one formula to all its rows, so the
#' ratio of the entered SE to this value is nearly constant in its forest plot (1 for a pooled SD, a
#' little less with Hedges' correction, 0.6 or so for changes at an assumed correlation). A row whose
#' ratio is clearly below that of the others has an interval, or group sizes, that are not those of
#' the analysis: typically group sizes smaller than those the interval was computed on, or the
#' sizes of another comparison. The side above is not read: clustered trials,
#' shared control groups and dropouts widen an interval for good reasons (5 wrong values for 35
#' correct ones on the bench).
#'
#' The median and the share are those of the other rows of the pool. A row is close to the median
#' within 5%, or within what the rounding of its interval gives.
#' @param es,se the effects and SEs of the rows of the pool (comparison representatives)
#' @param n1,n2 the group sizes
#' @param read TRUE for the rows whose d or g the user entered in the crude scope
#' @param unit the unit of the printed interval on the SE scale (NA: the rounding is not known)
#' @param quiet TRUE for a row another check of the SE already flags
#' @return list of character vectors, one per row
#' @noRd
.flag_se_convention <- function(es, se, n1, n2, read, unit, opts, measure, quiet = NULL,
                                info_used = NULL) {
  n <- length(es)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)
  if (!isTRUE(opts$enable_cross_row) || !isTRUE(opts$se_convention) || !n) return(flags)
  if (!length(measure) || !measure %in% c("d", "g") || is.null(read)) return(flags)
  ok <- which(read %in% TRUE & is.finite(es) & is.finite(se) & se > 0 &
                is.finite(n1) & is.finite(n2) & n1 > 1 & n2 > 1)
  if (length(ok) < opts$se_convention_min_rows) return(flags)
  th <- sqrt(1 / n1 + 1 / n2 + es^2 / (2 * (n1 + n2)))
  lr <- log(se / th)
  tol <- ifelse(is.finite(unit), unit / se, 0)
  for (i in ok) {
    if (length(quiet) >= i && isTRUE(quiet[i])) next
    o <- setdiff(ok, i)
    med <- stats::median(lr[o])
    close <- abs(lr[o] - med) < pmax(0.05, 2 * tol[o])
    if (mean(close) < opts$se_convention_share) next
    if (!(lr[i] - med < log(1 - opts$se_convention_gap) - 2 * tol[i])) next
    msuf <- if (!is.null(info_used) && length(info_used) >= i) .method_suffix(info_used[i]) else ""
    flags[[i]] <- paste0(
      "[UNUSUAL] SE below that of the other rows of the pool: SE = ", signif(se[i], 3), " is ",
      sprintf("%.2f", exp(lr[i])), " times the SE of two independent groups of ", format(n1[i], trim = TRUE),
      " and ", format(n2[i], trim = TRUE), ", while ", sum(close), " of the ", length(o),
      " other rows are near ", sprintf("%.2f", exp(med)), " times theirs. One formula usually gives ",
      "all the intervals of a pool: check the interval and the group sizes of this row", msuf)
  }
  flags
}

#' A study in another unit than the rest of a pool of mean differences
#'
#' The SE of a mean difference over sqrt(1 / n1 + 1 / n2) is the SD of its outcome. In a pool of one
#' outcome in one unit it varies little between studies. A study is flagged when the SD of its rows (their
#' geometric mean) is `unit_ratio_max` times that of the other studies (their median) or more, or that
#' many times less, and the other studies, four at least, are all within a factor of 3 of this median. Pools that mix
#' outcomes fail the last condition and are left alone. The rows of one study are read together, as they
#' share their unit, and so that a study of many rows does not become the reference.
#'
#' In 98 pools of one instrument in the corrected comparisons (904 studies), no study is 5 times above the
#' others and 2 are 5 times below. In 62 pools of mean differences of published reviews, none is.
#' @param es,se the estimates and SEs of the rows of the pool
#' @param n1,n2,n_total the sizes of the groups, and of the row
#' @param study the study of each row (a row without one is a study of its own)
#' @return list of character vectors, one per row
#' @noRd
.flag_study_unit <- function(es, se, n1, n2, n_total, study, opts, measure) {
  n <- length(es)
  flags <- rep(list(character(0)), n)
  if (!isTRUE(opts$enable_cross_row) || !identical(measure, "md") || !is.finite(opts$unit_ratio_max) || n < 5L) return(flags)
  k <- ifelse(is.finite(n1) & is.finite(n2) & n1 > 0 & n2 > 0, sqrt(1 / n1 + 1 / n2),
              ifelse(is.finite(n_total) & n_total > 0, 2 / sqrt(n_total), NA_real_))
  l <- log(ifelse(is.finite(se) & se > 0, se, NA_real_) / k)
  st <- as.character(study)
  none <- is.na(st) | !nzchar(trimws(st))
  st[none] <- paste0("\r", which(none))
  ok <- is.finite(l)
  if (length(unique(st[ok])) < 5L) return(flags)
  by <- tapply(l[ok], st[ok], mean)
  size <- tapply(abs(es[ok]), st[ok], stats::median)
  f <- function(v) .row_fmt(v, 2)
  for (s in names(by)) {
    o <- by[names(by) != s]
    med <- stats::median(o)
    if (any(abs(o - med) > log(3)) || abs(by[[s]] - med) < log(opts$unit_ratio_max)) next
    up <- by[[s]] > med
    r_es <- size[[s]] / stats::median(size[names(size) != s])
    rows <- which(ok & st == s)
    msg <- paste0(
      "[UNUSUAL] Study in another unit: the SD of the outcome is ", f(exp(by[[s]])),
      if (length(rows) > 1L) paste0(" in the ", length(rows), " rows of this study") else " in this row",
      ", ", f(exp(abs(by[[s]] - med))), " times ", if (up) "above" else "below", " that of the ", length(o),
      " other studies (", f(exp(med)), ", from ", f(exp(min(o))), " to ", f(exp(max(o))), ")",
      if (is.finite(r_es) && r_es > 0 && (r_es > 2) == up && (r_es > 2 || r_es < 0.5))
        paste0(", and its effects are ", f(max(r_es, 1 / r_es)), " times ", if (up) "larger" else "smaller") else "",
      ". ", if (up) "It may be a percentage, a total instead of a mean, or another scale" else
        "It may be a standardized difference, a proportion or another scale", ", or an SE entered as an SD, or the reverse")
    for (i in rows) flags[[i]] <- msg
  }
  flags
}

#' SDs without decimals beside means that have two
#'
#' 240 for 0.240, read on the row alone: the SDs of both groups are whole numbers of 10 or more and 5 times
#' their means or more, and the means have two decimals or more. It needs no other study, so that a pool where
#' every study has the error is seen too.
#'
#' On 30,782 correct rows (published reviews and corrected comparisons, end points and changes), none. Of 4,905
#' correct rows whose SDs are below 1, 76% are seen once their point is removed.
#' @param m1,m2,s1,s2 the means and SDs of the groups, `stem` the name of their columns
#' @return character vector, the message of each row, NA for a row that is not concerned
#' @noRd
.sd_no_point <- function(m1, m2, s1, s2, stem) {
  out <- rep(NA_character_, length(m1))
  far <- function(s, m) is.finite(s) & is.finite(m) & s >= 10 & s == round(s) & s >= 5 * abs(m)
  for (i in which(far(s1, m1) & far(s2, m2))) {
    k <- max(.count_decimals(m1[i]), .count_decimals(m2[i]))
    if (k < 2) next
    out[i] <- paste0("[UNUSUAL] SD without its decimal point: '", stem, "_sd_exp' = ", .row_fmt(s1[i]), " and '", stem, "_sd_nexp' = ",
                     .row_fmt(s2[i]), " are whole numbers, while the means have ", k, " decimals (", .row_fmt(m1[i]), " and ",
                     .row_fmt(m2[i]), ") and are at least ", .row_fmt(min(c(s1[i] / abs(m1[i]), s2[i] / abs(m2[i]))), 2),
                     " times smaller: check where the point is")
  }
  out
}

#' The SDs of a pool that lost their decimal point
#'
#' 240 for 0.240: the SD of one group is `decimal_sd_ratio` times or more the SDs of two other studies
#' at least whose means are close to its own (within a factor of 3) and not smaller than two thirds of their SDs, and is 5
#' times its own mean or more, in a pool whose means are all on one side of 0. The rows are compared with
#' the studies of the same level, not with the median of the pool, which is wrong when several rows
#' have the error. These rows are flagged and leave the reference of the other checks of the pool, so
#' that the correct rows are not the odd ones.
#'
#' On published reviews: 2 wrong rows and no correct one. On the corrected comparisons: none. The rows whose
#' SDs show it by themselves are those of .sd_no_point().
#' @param m1,m2,s1,s2 the means and SDs of the groups
#' @param study the study of each row
#' @return character vector, the message of each row, NA for a row that is not concerned
#' @noRd
.lost_decimal <- function(m1, m2, s1, s2, study, opts) {
  n <- length(m1)
  out <- rep(NA_character_, n)
  R <- opts$decimal_sd_ratio
  if (!isTRUE(opts$enable_cross_row) || !n || !is.finite(R)) return(out)
  st <- as.character(study)
  none <- is.na(st) | !nzchar(trimws(st))
  st[none] <- paste0("\r", which(none))
  ok <- which(is.finite(m1) & is.finite(m2) & is.finite(s1) & is.finite(s2) & s1 > 0 & s2 > 0)
  if (length(unique(st[ok])) < 3L) return(out)
  m <- c(m1[ok], m2[ok]); s <- c(s1[ok], s2[ok]); i <- c(ok, ok); a <- rep(c("exp", "nexp"), each = length(ok))
  if (!(all(m > 0) || all(m < 0))) return(out)
  m <- abs(m)
  txt <- vector("list", n)
  for (j in which(s / m >= 5)) {
    nb <- which(st[i] != st[i[j]] & m <= 3 * m[j] & m >= m[j] / 3 & s <= s[j] / R & s / m <= 1.5)
    if (length(unique(st[i[nb]])) < 2L) next
    ref <- stats::median(s[nb])
    txt[[i[j]]] <- c(txt[[i[j]]], paste0("'mean_sd_", a[j], "' = ", .row_fmt(s[j]), " (", .row_fmt(s[j] / ref, 2),
                                         " times the ", .row_fmt(ref, 2), " of ", length(unique(st[i[nb]])),
                                         " other studies whose means are close)"))
  }
  hit <- lengths(txt) > 0L
  out[hit] <- vapply(txt[hit], function(v) paste0(
    "[UNUSUAL] SD without its decimal point: ", paste(v, collapse = ", "), ". It is ", "far above the mean of its own group: check where the point is"), "")
  out
}
