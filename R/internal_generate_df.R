.quick_val_ci <- function(value, ci_lo, ci_up) {
  # First check if any inputs are length 0
  if (length(value) == 0 || length(ci_lo) == 0 || length(ci_up) == 0) {
    return(FALSE)
  }

  lengths <- c(length(value), length(ci_lo), length(ci_up))
  if (length(unique(lengths)) > 1) {
    return(FALSE)
  }

  # Proceed with the original logic
  mapply(function(v, l, u) {
    if (is.na(v) || is.na(l) || is.na(u)) return(FALSE)
    return((v - l) > 0 && (u - v) > 0)
  }, value, ci_lo, ci_up)
}

.extract_info <- function(x) {
  row <- which((!is.na(x$d) & !is.na(x$d_se) & .quick_val_ci(x$d, x$d_ci_lo, x$d_ci_up)) |
    (!is.na(x$g) & !is.na(x$g_se) & .quick_val_ci(x$g, x$g_ci_lo, x$g_ci_up)) |
    (!is.na(x$md) & !is.na(x$md_se) & .quick_val_ci(x$md, x$md_ci_lo, x$md_ci_up)) |
    (!is.na(x$r) & !is.na(x$r_se) & .quick_val_ci(x$r, x$r_ci_lo, x$r_ci_up)) |
    (!is.na(x$z) & !is.na(x$z_se) & .quick_val_ci(x$z, x$z_ci_lo, x$z_ci_up)) |
    (!is.na(x$logor) & !is.na(x$logor_se) & .quick_val_ci(x$logor, x$logor_ci_lo, x$logor_ci_up)) |
    (!is.na(x$logrr) & !is.na(x$logrr_se) & .quick_val_ci(x$logrr, x$logrr_ci_lo, x$logrr_ci_up)) |
    (!is.na(x$logirr) & !is.na(x$logirr_se) & .quick_val_ci(x$logirr, x$logirr_ci_lo, x$logirr_ci_up)) |
    (!is.na(x$logcvr) & !is.na(x$logcvr_se) & .quick_val_ci(x$logcvr, x$logcvr_ci_lo, x$logcvr_ci_up)) |
    (!is.na(x$logvr) & !is.na(x$logvr_se) & .quick_val_ci(x$logvr, x$logvr_ci_lo, x$logvr_ci_up)) |
    (!is.na(x$rp) & !is.na(x$rp_se) & .quick_val_ci(x$rp, x$rp_ci_lo, x$rp_ci_up)) |
    (!is.na(x$zp) & !is.na(x$zp_se) & .quick_val_ci(x$zp, x$zp_ci_lo, x$zp_ci_up)) |
    ("nnt_se" %in% colnames(x) & !is.na(x$nnt) & !is.na(x$nnt_se)) |
    ("rd_se" %in% colnames(x) & !is.na(x$rd) & !is.na(x$rd_se)) |
    ("prop_se" %in% colnames(x) & !is.na(x$prop) & !is.na(x$prop_se)) |
    ("alpha_se" %in% colnames(x) & !is.na(x$alpha) & !is.na(x$alpha_se)) |
    ("omega_se" %in% colnames(x) & !is.na(x$omega) & !is.na(x$omega_se)) |
    ("icc_se" %in% colnames(x) & !is.na(x$icc) & !is.na(x$icc_se)))
  info <- rep(NA, nrow(x))
  if (length(row) > 0) {
    info[row] <- x$info_used[row]
  }
  return(info)
}

.add_columns <- function(x, y) {
  cols <- y[which(!y %in% colnames(x))]

  if (length(cols) > 0) {
    x[, cols] <- NA
  }
  return(x)
}

.extract_es <- function(x, measure, exp) {
  if (measure == "d") {
    if ("d" %in% colnames(x)) {
      x$value <- x$d
      x$se_value <- x$d_se
      x$value_ci_lo <- x$d_ci_lo
      x$value_ci_up <- x$d_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "g") {
    if ("g" %in% colnames(x)) {
      x$value <- x$g
      x$se_value <- x$g_se
      x$value_ci_lo <- x$g_ci_lo
      x$value_ci_up <- x$g_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "z") {
    if ("z" %in% colnames(x)) {
      x$value <- x$z
      x$se_value <- x$z_se
      x$value_ci_lo <- x$z_ci_lo
      x$value_ci_up <- x$z_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "r") {
    if ("r" %in% colnames(x)) {
      x$value <- x$r
      x$se_value <- x$r_se
      x$value_ci_lo <- x$r_ci_lo
      x$value_ci_up <- x$r_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "logor") {
    if (exp) {
      if ("logor" %in% colnames(x)) {
        x$value <- exp(as.numeric(as.character(x$logor)))
        x$se_value <- x$logor_se
        x$value_ci_lo <- exp(as.numeric(as.character(x$logor_ci_lo)))
        x$value_ci_up <- exp(as.numeric(as.character(x$logor_ci_up)))
      } else {
        x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
      }
    } else {
      if ("logor" %in% colnames(x)) {
        x$value <- x$logor
        x$se_value <- x$logor_se
        x$value_ci_lo <- x$logor_ci_lo
        x$value_ci_up <- x$logor_ci_up
      } else {
        x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
      }
    }
  } else if (measure == "logrr") {
    if (exp) {
      if ("logrr" %in% colnames(x)) {
        x$value <- exp(as.numeric(as.character(x$logrr)))
        x$se_value <- x$logrr_se
        x$value_ci_lo <- exp(as.numeric(as.character(x$logrr_ci_lo)))
        x$value_ci_up <- exp(as.numeric(as.character(x$logrr_ci_up)))
      } else {
        x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
      }
    } else {
      if ("logrr" %in% colnames(x)) {
        x$value <- x$logrr
        x$se_value <- x$logrr_se
        x$value_ci_lo <- x$logrr_ci_lo
        x$value_ci_up <- x$logrr_ci_up
      } else {
        x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
      }
    }
  } else if (measure == "logirr") {
    if (exp) {
      if ("logirr" %in% colnames(x)) {
        x$value <- exp(as.numeric(as.character(x$logirr)))
        x$se_value <- x$logirr_se
        x$value_ci_lo <- exp(as.numeric(as.character(x$logirr_ci_lo)))
        x$value_ci_up <- exp(as.numeric(as.character(x$logirr_ci_up)))
      } else {
        x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
      }
    } else {
      if ("logirr" %in% colnames(x)) {
        x$value <- x$logirr
        x$se_value <- x$logirr_se
        x$value_ci_lo <- x$logirr_ci_lo
        x$value_ci_up <- x$logirr_ci_up
      } else {
        x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
      }
    }
  } else if (measure == "loghr") {
    if (exp) {
      if ("loghr" %in% colnames(x)) {
        x$value <- exp(as.numeric(as.character(x$loghr)))
        x$se_value <- x$loghr_se
        x$value_ci_lo <- exp(as.numeric(as.character(x$loghr_ci_lo)))
        x$value_ci_up <- exp(as.numeric(as.character(x$loghr_ci_up)))
      } else {
        x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
      }
    } else {
      if ("loghr" %in% colnames(x)) {
        x$value <- x$loghr
        x$se_value <- x$loghr_se
        x$value_ci_lo <- x$loghr_ci_lo
        x$value_ci_up <- x$loghr_ci_up
      } else {
        x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
      }
    }
  } else if (measure == "logcvr") {
    if ("logcvr" %in% colnames(x)) {
      x$value <- x$logcvr
      x$se_value <- x$logcvr_se
      x$value_ci_lo <- x$logcvr_ci_lo
      x$value_ci_up <- x$logcvr_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "logvr") {
    if ("logvr" %in% colnames(x)) {
      x$value <- x$logvr
      x$se_value <- x$logvr_se
      x$value_ci_lo <- x$logvr_ci_lo
      x$value_ci_up <- x$logvr_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "md") {
    if ("md" %in% colnames(x)) {
      x$value <- x$md
      x$se_value <- x$md_se
      x$value_ci_lo <- x$md_ci_lo
      x$value_ci_up <- x$md_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "nnt") {
    if ("nnt" %in% colnames(x)) {
      x$value <- x$nnt
      x$se_value <- if ("nnt_se" %in% colnames(x)) x$nnt_se else rep(NA, nrow(x))
      x$value_ci_lo <- if ("nnt_ci_lo" %in% colnames(x)) x$nnt_ci_lo else rep(NA, nrow(x))
      x$value_ci_up <- if ("nnt_ci_up" %in% colnames(x)) x$nnt_ci_up else rep(NA, nrow(x))
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "rd") {
    if ("rd" %in% colnames(x)) {
      x$value <- x$rd
      x$se_value <- if ("rd_se" %in% colnames(x)) x$rd_se else rep(NA, nrow(x))
      x$value_ci_lo <- if ("rd_ci_lo" %in% colnames(x)) x$rd_ci_lo else rep(NA, nrow(x))
      x$value_ci_up <- if ("rd_ci_up" %in% colnames(x)) x$rd_ci_up else rep(NA, nrow(x))
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "dw") {
    if ("d" %in% colnames(x)) {
      x$value <- x$d
      x$se_value <- x$d_se
      x$value_ci_lo <- x$d_ci_lo
      x$value_ci_up <- x$d_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "gw") {
    if ("g" %in% colnames(x)) {
      x$value <- x$g
      x$se_value <- x$g_se
      x$value_ci_lo <- x$g_ci_lo
      x$value_ci_up <- x$g_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "mdw") {
    if ("mdw" %in% colnames(x)) {
      x$value <- x$mdw
      x$se_value <- x$mdw_se
      x$value_ci_lo <- x$mdw_ci_lo
      x$value_ci_up <- x$mdw_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "rp") {
    if ("rp" %in% colnames(x)) {
      x$value <- x$rp
      x$se_value <- x$rp_se
      x$value_ci_lo <- x$rp_ci_lo
      x$value_ci_up <- x$rp_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "zp") {
    if ("zp" %in% colnames(x)) {
      x$value <- x$zp
      x$se_value <- x$zp_se
      x$value_ci_lo <- x$zp_ci_lo
      x$value_ci_up <- x$zp_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "prop") {
    if ("prop" %in% colnames(x)) {
      x$value <- x$prop
      x$se_value <- x$prop_se
      x$value_ci_lo <- x$prop_ci_lo
      x$value_ci_up <- x$prop_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "omega") {
    if ("omega" %in% colnames(x)) {
      x$value <- x$omega
      x$se_value <- x$omega_se
      x$value_ci_lo <- x$omega_ci_lo
      x$value_ci_up <- x$omega_ci_up
    }
  } else if (measure == "alpha") {
    if ("alpha" %in% colnames(x)) {
      x$value <- x$alpha
      x$se_value <- x$alpha_se
      x$value_ci_lo <- x$alpha_ci_lo
      x$value_ci_up <- x$alpha_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "icc") {
    if ("icc" %in% colnames(x)) {
      x$value <- x$icc
      x$se_value <- x$icc_se
      x$value_ci_lo <- x$icc_ci_lo
      x$value_ci_up <- x$icc_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  } else if (measure == "sem") {
    if ("sem" %in% colnames(x)) {
      x$value <- x$sem
      x$se_value <- x$sem_se
      x$value_ci_lo <- x$sem_ci_lo
      x$value_ci_up <- x$sem_ci_up
    } else {
      x$value <- x$se_value <- x$value_ci_lo <- x$value_ci_up <- rep(NA_real_, nrow(x))
    }
  }
  # Where the standard error came from, for the measures whose routes record it
  # (alpha_se_source, omega_se_source, icc_se_source, sem_se_source): a closed form
  # or df, a reported SE, or a reported CI. .generate_df() carries it to summary()'s
  # se_source column for the route it selects (audit 2026-09-27, A-2).
  if (measure %in% .se_source_measures) {
    src_col <- paste0(measure, "_se_source")
    x$se_source_value <- if (src_col %in% colnames(x)) {
      as.character(x[[src_col]])
    } else {
      rep(NA_character_, nrow(x))
    }
  }
  # The quantile by which the route built the interval of the estimate, which the CI-width
  # check of summary() reads in place of a rule it would guess (interface I-A6 of the second
  # round of the broad audit of 59f8bb0, .ci_crit_set()). .generate_df() carries it for the
  # route each row ends with. A user route is read through its record instead
  # (attr(<object>, "user_no_se")$ci_crit), never through the frame: the interval of a user
  # value is the one the study prints unless the record says the route built it.
  crit_col <- .ci_crit_column[measure]
  x$ci_crit_value <- if (!is.na(crit_col) &&
                         !any(grepl("^user_input", as.character(x$info_used)))) {
    .ci_crit_get(x, crit_col)
  } else {
    rep(NA_real_, nrow(x))
  }
  return(x)
}

# The measures whose routes name the source of their standard error.
.se_source_measures <- c("alpha", "omega", "icc", "sem")

# The estimate column whose recorded quantile (interface I-A6) each measure reads: the
# within-group d and g are in the d and g columns of the single-group routes.
.ci_crit_column <- c(d = "d", g = "g", md = "md", dw = "d", gw = "g", mdw = "mdw")


##########################################################################################
##########################################################################################
##########################################################################################
##########################################################################################
.generate_df <- function(x, main_es = TRUE, list_df_es_enh, list_df, ordering,
                         measure, suffix = "",
                         es_selected,
                         exp, digits, ordering_alt = NULL, prefer = NULL) {
  # se_source exists for the measures whose routes record where their standard error
  # came from. Created before the early return, so a scope with no route (the adjusted
  # one of a reliability measure) still has the column and the long format's rbind()
  # of the two scopes aligns.
  se_src <- measure %in% .se_source_measures
  if (se_src && !paste0("se_source", suffix) %in% colnames(x)) {
    x[, paste0("se_source", suffix)] <- NA_character_
  }
  # the recorded quantile of the interval of the route each row ends with (interface I-A6,
  # see .extract_es()), for the CI-width check of summary(); an internal column, dropped from
  # the output of summary() with dispersion_es_log*. Created here for the same reason as
  # se_source (the long layout binds the two scopes).
  crit_name <- paste0(".ci_crit", suffix)
  if (!crit_name %in% colnames(x)) x[, crit_name] <- NA_real_

  # Early return if ordering is empty (e.g., no adjusted entries for single-group measures)
  if (length(ordering) == 0) return(x)

  # Contract relied upon by the reshape()-based long expansion below: reshape()
  # discards the real row_id (its `timevar` collides with it) and the synthetic
  # 1..n index is renamed back to "row_id" positionally, which is only correct
  # while row_id is exactly seq_len(nrow(x)). .check_data() guarantees this
  # (internal_check_data.R:33, re-sequenced at :264); assert it rather than
  # depend on it silently.
  if (!identical(as.numeric(x$row_id), as.numeric(seq_len(nrow(x))))) {
    stop("internal error: 'row_id' must be seq_len(nrow(x)) when .generate_df() is called")
  }

  list_keep <- do.call(cbind, lapply(list_df, function(x) x$info_used))
  cols_keep <- which(as.character(list_keep[1, ]) %in% ordering)
  list_df_restrict <- list_df[cols_keep]

  # build datasets with all ES / SE / information ----------------------------
  df_value_min_max <- do.call(cbind, lapply(list_df_restrict, function(x) x$value))
  df_se_min_max <- do.call(cbind, lapply(list_df_restrict, function(x) x$se_value))
  df_ci_lo_min_max <- do.call(cbind, lapply(list_df_restrict, function(x) x$value_ci_lo))
  df_ci_up_min_max <- do.call(cbind, lapply(list_df_restrict, function(x) x$value_ci_up))
  df_info_min_max <- do.call(cbind, lapply(list_df_restrict, function(x) x$info_used))


  # select the requested ES to highlight BASED ON HIERARCHY -------------------------------------------------
  # we start by the first ES requested, and if NA, try the second one, etc...
  #
  # Two passes for measure = "nnt". The NNT exemption (a point estimate is accepted
  # without a standard error, because some routes can only produce the estimate)
  # used to apply on the FIRST route that had one, and a row was never revisited: an
  # OR with a CI, an OR with a p-value or an RR with an SE was returned with
  # nnt_se = NA from or_se / logreg_t, which rank above the routes that carry the SE
  # for exactly those rows (AUDIT-2026-09-07). Pass 1 accepts only routes with BOTH
  # a value and an SE, in hierarchy order; pass 2 lets an SE-less estimate fill the
  # rows still empty, so the exemption keeps a bare NNT visible without outranking a
  # poolable one.
  # The ordered categories come after every other route, a bare NNT included: on a row where the
  # routes that rank before them give NNTs without SE only, their NNT, which has its SE, neither
  # takes the place of these nor removes them (2026-12-29).
  passes <- if (measure == "nnt") 1:2 else 1L
  keep_bare <- rep(FALSE, nrow(x))
  is_ord <- as.character(df_info_min_max[1, ]) %in% .ordinal_routes()
  if (measure == "nnt" && any(is_ord)) {
    ahead <- match(as.character(df_info_min_max[1, ]), ordering) < min(match(.ordinal_routes(), ordering))
    keep_bare <- rowSums(!is.na(df_value_min_max[, ahead, drop = FALSE])) > 0 &
      rowSums(!is.na(df_value_min_max[, !is_ord, drop = FALSE]) & !is.na(df_se_min_max[, !is_ord, drop = FALSE])) == 0
  }
  # The rows whose mean changes come before their pre/post means take their own ordering
  # (`ordering_alt`, `prefer`: QH6 of the broad audit of 59f8bb0, hE-04, see .change_first());
  # the other rows keep `ordering`. Under es_selected = "minimum" / "maximum" the choice is
  # replaced below anyway.
  sel_sets <- list(list(rows = rep(TRUE, nrow(x)), ord = ordering))
  if (!is.null(ordering_alt) && !is.null(prefer) && length(prefer) == nrow(x) &&
      any(prefer %in% TRUE) && !identical(ordering_alt, ordering) &&
      setequal(ordering_alt, ordering)) {
    sel_sets <- list(list(rows = !(prefer %in% TRUE), ord = ordering),
                     list(rows = prefer %in% TRUE, ord = ordering_alt))
  }
  for (pass in passes) for (ss in sel_sets) for (i in seq_along(ss$ord)) {
    # i = 1
    # print(i);
    # print(ordering[i]);
    df_temp <- list_df_restrict[[which(df_info_min_max[1, ] == ss$ord[i])[1]]]
    row <- which(
      ss$rows &
      # info non-missing in the selected results
      !is.na(df_temp$value) & (!is.na(df_temp$se_value) | pass == 2) &
      !(pass == 1 & ss$ord[i] %in% .ordinal_routes() & keep_bare) &
      # info missing in user datasets
        is.na(x[, paste0("es", suffix)])
      )

    # print(length(row))
    if (length(row) >= 1) {
      x[row, paste0("es", suffix)] <- df_temp$value[row]
      x[row, paste0("se", suffix)] <- df_temp$se_value[row]
      x[row, paste0("es_ci_lo", suffix)] <- df_temp$value_ci_lo[row]
      x[row, paste0("es_ci_up", suffix)] <- df_temp$value_ci_up[row]
      x[row, paste0("info_used", suffix)] <- df_temp$info_used[row]
      x[row, paste0("measure", suffix)] <- measure
      if (grepl("user_input", unique(df_temp$info_used), fixed = TRUE)) {
        x[row, paste0("measure", suffix)] <- attr(df_temp, "measure")[row]
      }
    }
  }

  # (the natural-scale names of the log ratios under exp = TRUE are given at the end, once
  # the measure column follows the route each row ended with)

  # From there, the info_used+ES+SE+CIs have been inserted
  # this is for info_measure
  # message("OK")
  # Under measure = "nnt" an estimate without a standard error is kept only on rows where
  # no route gives one with its SE: beside a poolable NNT, the bare NNT of the same ratio
  # is a repeat, not a second estimate (audit 2026-10-07).
  nnt_has_se <- rowSums(!is.na(df_value_min_max) & !is.na(df_se_min_max)) > 0 & !keep_bare
  for (col in 1:length(ordering)) {
    # for (col in 1:38) {
    for (row in 1:nrow(df_value_min_max)) {
      # print(col)
      # for a given information, if a calculation (ES or SE) failed, we delete the others (CI are necessarily NA)----------------------------
      if ((!is.na(df_value_min_max[row, col]) & is.na(df_se_min_max[row, col]) &
           (measure != "nnt" | nnt_has_se[row])) |
        (is.na(df_value_min_max[row, col]) & !is.na(df_se_min_max[row, col]))) {
        df_value_min_max[row, col] <- df_se_min_max[row, col] <- NA
      }
      # we identify all information from which we can derive an effect size ----------------------------
      if (!is.na(df_value_min_max[row, col]) & (!is.na(df_se_min_max[row, col]) | measure == "nnt")) {
        x[row, paste0("info_measure", suffix)] <- paste(x[row, paste0("info_measure", suffix)],
                                                        df_info_min_max[row, col], sep = " + ")
      }
    }
  }

  x[, paste0("info_measure", suffix)] <- sub("NA", "", x[, paste0("info_measure", suffix)], fixed = TRUE)
  x[, paste0("info_measure", suffix)] <- ifelse(grepl(" + ", substring(x[, paste0("info_measure", suffix)], 1, 3), fixed = TRUE),
    sub(" \\+ ", "", x[, paste0("info_measure", suffix)]),
    x[, paste0("info_measure", suffix)]
  )

  # This is for "all_info"
  info_list_all <- do.call(cbind, lapply(list_df_es_enh[cols_keep], .extract_info))
  all_info <- apply(info_list_all, 1, function(x) paste(na.omit(x), collapse = " + "))
  all_info[all_info == ""] <- "-- None available --"
  no_avlble <- c("", "-- None available --", NA)

  x[, paste0("all_info", suffix)] <- ifelse(
    x[, paste0("all_info", suffix)] %in% no_avlble & all_info %in% no_avlble,
   "-- None available --",
   ifelse(x[, paste0("all_info", suffix)] %in% no_avlble & !all_info %in% no_avlble,
          all_info,
          ifelse(!x[, paste0("all_info", suffix)] %in% no_avlble & all_info %in% no_avlble,
                 x[, paste0("all_info", suffix)],
                 ifelse(!x[, paste0("all_info", suffix)] %in% no_avlble & !all_info %in% no_avlble,
                        paste0(x[, paste0("all_info", suffix)], " + ", all_info),
                        "Error - contact corentin.gosling@parisnanterre.fr for more information"
                 )
          )
     )
    )

  # This is for "n_estimation"
  x[, paste0("n_estimations", suffix)] <- ncol(df_value_min_max) - rowSums(is.na(df_value_min_max))

  # This is for min_** and max_***
  .minmax_cols <- function(v_mm, lo_mm) {
  col_min <- apply(v_mm, 1, function(x) which.min(x)[1])
  col_max <- apply(v_mm, 1, function(x) which.max(x)[1])

  # `col_min == col_max` means the point estimates cannot separate the routes:
  # either a single route is available, or several returned the SAME value (e.g.
  # `2x2` and `2x2_sum` on one contingency table). We then break the tie on the CI
  # lower bound, so that two routes agreeing on the point estimate but not on the
  # interval are still reported as min/max.
  #
  # That re-derivation must not be allowed to destroy the indices it replaces. The
  # CI bounds can be entirely missing on exactly these rows -- systematically so for
  # an NNT whose risk-difference CI crosses zero, where the Altman (1998) disjoint
  # rule blanks them on purpose -- and which.min() over an all-NA row returns
  # integer(0), whose [1] is NA. Every min_*/max_* diagnostic and diff_min_max was
  # then lost on a row whose min and max are perfectly well defined (both equal to
  # the tied estimate). Keep the pre-tie-break index wherever the CI-based lookup
  # yields NA. The lookup is also restricted to the columns that carry a non-NA
  # point estimate, so a tie is never broken in favour of a route whose value was
  # nulled above.
  cols_equal = which(col_min == col_max)
  if (length(cols_equal) > 0 && ncol(lo_mm) > 1) {
    # drop = FALSE keeps the matrix/data.frame shape when df_ci_lo_min_max
    # has 1 column (e.g. measure = "hr" with only user_input_crude),
    # which otherwise collapses to a vector and breaks apply().
    ci_lo_usable <- data.frame(lo_mm)[cols_equal, , drop = FALSE]
    ci_lo_usable[is.na(data.frame(v_mm)[cols_equal, , drop = FALSE])] <- NA
    tie_min <- apply(ci_lo_usable, 1, function(x) which.min(x)[1])
    tie_max <- apply(ci_lo_usable, 1, function(x) which.max(x)[1])
    col_min[cols_equal] <- ifelse(is.na(tie_min), col_min[cols_equal], tie_min)
    col_max[cols_equal] <- ifelse(is.na(tie_max), col_max[cols_equal], tie_max)
  }
  list(min = col_min, max = col_max)
  }
  mm_cols <- .minmax_cols(df_value_min_max, df_ci_lo_min_max)
  col_min <- mm_cols$min
  col_max <- mm_cols$max
  # The ends that es_selected = "minimum" / "maximum" selects. A rank test gives the d of the
  # ranks, another estimand once the scores are skewed, so there, as in the hierarchy, its route
  # is read only on a row where no other route gives the measure (yD-03 of the verification of
  # the change-t and Mann-Whitney batches, 2026-11-29: under "minimum" a z of 0.11 beside the
  # means of the same row replaced g = 0.091 by -0.027). The min_* / max_* columns keep every
  # route, as the checks read them.
  sel_min <- col_min
  sel_max <- col_max
  # The same rule for the adjusted estimates standardized by an unadjusted SD, which come after
  # every other route, the ranks included, for the ordered categories, which come after them
  # (maintainer, 2026-12-29), and for a difference in slope, the last of all (2026-12-31).
  if (main_es && es_selected %in% c("minimum", "maximum")) {
    v_sel <- as.matrix(df_value_min_max)
    lo_sel <- as.matrix(df_ci_lo_min_max)
    set_aside <- rep(FALSE, nrow(v_sel))
    for (last in list(.slope_routes(), .ordinal_routes(), .ancova_crude_sd_routes(), .mann_whitney_routes())) {
      last_col <- as.character(df_info_min_max[1, ]) %in% last
      if (!any(last_col) || all(last_col)) next
      other <- rowSums(!is.na(v_sel[, !last_col, drop = FALSE])) > 0
      v_sel[other, last_col] <- NA
      lo_sel[other, last_col] <- NA
      set_aside <- set_aside | other
    }
    if (any(set_aside)) {
      sel_cols <- .minmax_cols(v_sel, lo_sel)
      sel_min[set_aside] <- sel_cols$min[set_aside]
      sel_max[set_aside] <- sel_cols$max[set_aside]
    }
  }
  .end_vals <- function(cols) {
    at <- function(df) vapply(seq_along(cols), function(i)
      if (is.na(cols[i])) NA_real_ else as.numeric(as.character(df[i, cols[i]])), numeric(1))
    list(es = at(df_value_min_max), se = at(df_se_min_max), lo = at(df_ci_lo_min_max),
         up = at(df_ci_up_min_max),
         info = vapply(seq_along(cols), function(i)
           if (is.na(cols[i])) NA_character_ else as.character(df_info_min_max[i, cols[i]]),
           character(1)))
  }

  for (i in 1:length(col_min)) {
    x[i, paste0("min_info", suffix)] <- df_info_min_max[i, col_min[i]]
    x[i, paste0("min_es_value", suffix)] <- as.numeric(as.character(df_value_min_max[i, col_min[i]]))
    x[i, paste0("min_es_se", suffix)] <- as.numeric(as.character(df_se_min_max[i, col_min[i]]))
    x[i, paste0("min_es_ci_lo", suffix)] <- as.numeric(as.character(df_ci_lo_min_max[i, col_min[i]]))
    x[i, paste0("min_es_ci_up", suffix)] <- as.numeric(as.character(df_ci_up_min_max[i, col_min[i]]))

    x[i, paste0("max_info", suffix)] <- df_info_min_max[i, col_max[i]]
    x[i, paste0("max_es_value", suffix)] <- as.numeric(as.character(df_value_min_max[i, col_max[i]]))
    x[i, paste0("max_es_se", suffix)] <- as.numeric(as.character(df_se_min_max[i, col_max[i]]))
    x[i, paste0("max_es_ci_lo", suffix)] <- as.numeric(as.character(df_ci_lo_min_max[i, col_max[i]]))
    x[i, paste0("max_es_ci_up", suffix)] <- as.numeric(as.character(df_ci_up_min_max[i, col_max[i]]))
  }

  # This is for "diff_min_max"
  x[, paste0("diff_min_max", suffix)] <- ifelse(x[, paste0("n_estimations", suffix)] > 1,
                                                x[, paste0("max_es_value", suffix)] - x[, paste0("min_es_value", suffix)],
                                                "< 2 types of input data available"
  )

  # This is for "overlap_min_max" -- intersection / union ratio of the two CIs.
  # Always in [0, 1]: correctly handles nested CIs (one CI contained in the
  # other) which the prior |max_lo - min_up| / |max_up - min_lo| formula
  # mis-handled (could return values > 1 or hide nesting at 100%).
  min_lo <- as.numeric(x[, paste0("min_es_ci_lo", suffix)])
  min_up <- as.numeric(x[, paste0("min_es_ci_up", suffix)])
  max_lo <- as.numeric(x[, paste0("max_es_ci_lo", suffix)])
  max_up <- as.numeric(x[, paste0("max_es_ci_up", suffix)])
  # A missing bound makes the overlap UNKNOWN, not zero. The former fallback to 0
  # meant every row whose two routes carry NA CI bounds emitted "[DISCORDANT] Zero
  # CI overlap between min and max estimates" -- again systematic for a
  # non-significant NNT under the Altman (1998) disjoint rule, i.e. a false
  # positive on rows where the two routes agree to the last digit. NA is what
  # .flag_internal_consistency() already skips (E2/E2b test !is.na(overlap)).
  # Under exp = TRUE the stored bounds are exponentiated; intersection-over-union is
  # not invariant under exp(), so the same two routes gave a different verdict at
  # measure = "or" than at "logor". Every other log-calibrated check back-transforms
  # first; so does this one now. An infinite bound (an Inf SE) makes the overlap
  # unknown, not zero, and two coincident point intervals overlap fully
  # (AUDIT-2026-09-07).
  if (isTRUE(exp) && measure %in% c("logor", "logrr", "logirr", "loghr")) {
    pos <- !is.na(min_lo) & !is.na(min_up) & !is.na(max_lo) & !is.na(max_up) &
           min_lo > 0 & min_up > 0 & max_lo > 0 & max_up > 0
    min_lo <- ifelse(pos, log(min_lo), NA_real_); min_up <- ifelse(pos, log(min_up), NA_real_)
    max_lo <- ifelse(pos, log(max_lo), NA_real_); max_up <- ifelse(pos, log(max_up), NA_real_)
  }
  inter_w <- pmax(0, pmin(min_up, max_up) - pmax(min_lo, max_lo))
  union_w <- pmax(min_up, max_up) - pmin(min_lo, max_lo)
  bounds_known <- is.finite(min_lo) & is.finite(min_up) & is.finite(max_lo) & is.finite(max_up)
  overlap_val <- ifelse(!bounds_known, NA_real_,
                        ifelse(union_w > 0, inter_w / union_w, 1))
  x[, paste0("overlap_min_max", suffix)] <- ifelse(
    x[, paste0("n_estimations", suffix)] > 1,
    overlap_val,
    "< 2 types of input data available"
  )
  # This is for dispersion_es
  dat_long = rep(NA, nrow(df_value_min_max))
  i = 0
  for (dat in c("df_value_min_max", "df_se_min_max",
                "df_ci_lo_min_max", "df_ci_up_min_max",
                "df_info_min_max")) {
    # print(dat)
    i = i+1
    df_tot = data.frame(mget(dat))
    df_tot$row_id = x$row_id
    dat_long_transit = reshape(
      df_tot, direction = "long",
      varying = names(df_tot)[which(names(df_tot) != "row_id")],
      times = names(df_tot)[which(names(df_tot) != "row_id")],
      v.names = "es",
      timevar = "row_id")
    colnames(dat_long_transit) <- c(c("info_measure_es_used", "info_measure_se",
                                      "info_measure_ci_lo", "info_measure_ci_up", "info_measure_used")[i],
                                    c("es", "se", "es_ci_lo", "es_ci_up", "info_used")[i],
                                    c("row_id", "row_id2", "row_id3", "row_id4", "row_id5")[i])
    dat_long = cbind(dat_long, dat_long_transit)
  }
  # NNT: a bare estimate only on rows without an estimate carrying its SE (see above)
  long_has_se <- stats::ave(!is.na(dat_long$es) & !is.na(dat_long$se), dat_long$row_id, FUN = any) &
    !keep_bare[as.integer(as.character(dat_long$row_id))]
  # A route with an estimate and an SE is kept whatever its interval: n_estimations counts
  # it, and an interval can be missing by construction (a biserial correlation above 1). The
  # route view gave one row for three routes, and the dispersion left out a route that the
  # minimum and maximum read (broad audit of 59f8bb0, hH-07)
  dat_long = dat_long[(!is.na(dat_long$es) & !is.na(dat_long$se) &
                         measure != "nnt") |
                        (!is.na(dat_long$es) & measure == "nnt" &
                           (!is.na(dat_long$se) | !long_has_se)), ]
  dat_long = dat_long[order(dat_long$row_id),]

  # Cross-method dispersion (E1 signal). Uses the k-robust max-absolute-deviation
  # -from-median (.dispersion_stat) rather than a raw sample SD: sd() shrinks
  # ~1/sqrt(k) as agreeing methods are added, so a lone discordant estimate
  # becomes progressively harder to flag in data-rich rows, and for k = 2 it
  # collapses to |a - b|/sqrt(2), duplicating E3 with a mismatched threshold. The
  # MaxAD is k-invariant and, because diff_max = 2*dispersion_max for every
  # measure, coincides exactly with E3 at k = 2 while complementing it for k > 2.
  res_dispersion = data.frame(tapply(dat_long$es, dat_long$row_id, .dispersion_stat))
  # E1's threshold for the log-ratio family is stated on the LOG scale, but under
  # exp = TRUE the per-method values above are natural-scale ratios, so the MaxAD just
  # computed is not the quantity that threshold names. It cannot be recovered further
  # downstream either: a max-absolute-deviation-from-the-median depends on the median,
  # and the per-method values are not carried past this point -- only their min, max
  # and MaxAD are. The natural-to-log delta approximation that stood in for it,
  # MaxAD / sqrt(min * max), is attained at a DIFFERENT element from the log-scale one
  # in about a fifth of rows, so no scalar divisor can repair it: measured against the
  # exact statistic it overstates by 24% on a 3-method row (2.897 against 2.332) and
  # flips roughly 11% of E1 decisions, a quarter of the flags it raises being spurious.
  # So it is computed here, where the values live, as .dispersion_stat(log(v)).
  # NA unless every value is positive, which on a ratio scale they are.
  res_dispersion_log = data.frame(tapply(dat_long$es, dat_long$row_id, function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 2 || any(v <= 0)) return(NA_real_)
    .dispersion_stat(log(v))
  }))
  dispersion = data.frame(dispersion_es = res_dispersion[,1],
                          dispersion_es_log = res_dispersion_log[,1],
                          row_id = rownames(res_dispersion))

  dat_long = merge(x = dat_long,
                   y = dispersion)

  # Both merges below must pass `by = "row_id"` explicitly. Letting merge() infer the
  # key from intersect(names(x), names(y)) pulls in any user-supplied input column that
  # happens to share a name with the carrier frame: a column called "blank" or
  # "dat_long" then joins on NA, produces a 0-row result, and crashes summary() on the
  # default path.
  # Pre-allocate on x, so that both x_transit (which gets the value) and x_empty (rows
  # with no long-format entry) carry the column and rbind() below still aligns.
  # dispersion_es is already a column of x by this point; this one is new.
  if (!paste0("dispersion_es_log", suffix) %in% colnames(x)) {
    x[, paste0("dispersion_es_log", suffix)] <- NA_real_
  }

  if (main_es == TRUE & nrow(dat_long) != 0) {
    dispersion$row_id = as.numeric(as.character(dispersion$row_id))
    x_transit = merge(x = dispersion[, "row_id", drop = FALSE],
                      y = x, by = "row_id")
    if (nrow(x_transit) == nrow(dispersion) && all(dispersion$row_id == x_transit$row_id)) {
      x_transit[, paste0("dispersion_es", suffix)] <- dispersion$dispersion_es
      x_transit[, paste0("dispersion_es_log", suffix)] <- dispersion$dispersion_es_log
    } else {
      stop("an error occured when estimating the 'dispersion_es' variable")
    }

    x_empty = x[!x$row_id %in% x_transit$row_id, ]

    x = rbind(x_transit, x_empty)

    x = x[order(x$row_id),]

  } else if (nrow(dat_long) != 0) {
    x_transit = merge(x = dat_long[, "row_id", drop = FALSE], y = x, by = "row_id")

    x_transit[, paste0("info_used", suffix)] <- dat_long$info_used
    x_transit[, paste0("es", suffix)] <- dat_long$es
    x_transit[, paste0("se", suffix)] <- dat_long$se
    x_transit[, paste0("es_ci_up", suffix)] <- dat_long$es_ci_up
    x_transit[, paste0("es_ci_lo", suffix)] <- dat_long$es_ci_lo
    x_transit[, paste0("dispersion_es", suffix)] <- dat_long$dispersion_es
    x_transit[, paste0("dispersion_es_log", suffix)] <- dat_long$dispersion_es_log

    x_empty = x[!x$row_id %in% x_transit$row_id, ]

    x = rbind(x_transit, x_empty)

    x = x[order(x$row_id),]

  }

  # INSERT FINAL ES if users prefer using minimum/maximum rather than hierarchy.
  # Guarded on `main_es`: under main_es = FALSE the frame has already been
  # expanded to one row per estimation route above, and overwriting every one of
  # those rows with the single comparison-level min/max would leave the row count
  # inflated while destroying all per-route information (k byte-identical rows
  # per comparison, which silently shrinks the pooled SE by ~sqrt(k)).
  if (!main_es) {
    x[, paste0("es_selected", suffix)] <- "no selection"
  } else if (es_selected %in% c("minimum", "maximum")) {
    # the end of each row, read by row_id (x was reordered by the merges above; row_id is
    # seq_len(nrow(x)) on entry, asserted above, so it indexes the frames of the routes)
    end <- .end_vals(if (es_selected == "minimum") sel_min else sel_max)
    rid_sel <- as.integer(as.character(x$row_id))
    x[, paste0("es_selected", suffix)] <- es_selected
    x[, paste0("es", suffix)] <- end$es[rid_sel]
    x[, paste0("se", suffix)] <- end$se[rid_sel]
    x[, paste0("es_ci_lo", suffix)] <- end$lo[rid_sel]
    x[, paste0("es_ci_up", suffix)] <- end$up[rid_sel]
    x[, paste0("info_used", suffix)] <- end$info[rid_sel]
  } else {
    x[, paste0("es_selected", suffix)] <- "hierarchy"
  }

  # The measure column follows the route each row ended with (audit 2026-11-02b, F-05).
  # The hierarchy pass above wrote it for the route IT selected; under es_selected =
  # "minimum" / "maximum" and in the one-row-per-route view (main_es = FALSE) the final
  # route is another one, and a row that ended on user_input_crude was labelled with the
  # requested measure (or a means_sd row of the route view with the measure entered by the
  # user). A user_input_* route carries the measure the value was entered as, any other
  # route the requested measure; a row without an estimate keeps what it had. Under the
  # hierarchy this rewrites the labels the pass gave, unchanged.
  meas_col <- paste0("measure", suffix)
  sel_m <- as.character(x[, paste0("info_used", suffix)])
  es_m <- suppressWarnings(as.numeric(as.character(x[, paste0("es", suffix)])))
  rid_m <- suppressWarnings(as.integer(as.character(x$row_id)))
  has_m <- !is.na(sel_m) & !is.na(es_m) & sel_m %in% as.character(df_info_min_max[1, ])
  if (any(has_m)) {
    new_m <- as.character(x[, meas_col])
    new_m[has_m] <- measure
    for (u_rt in intersect(unique(sel_m[has_m]), c("user_input_crude", "user_input_adj"))) {
      u_df <- list_df_restrict[[which(as.character(df_info_min_max[1, ]) == u_rt)[1]]]
      u_meas <- attr(u_df, "measure")
      on_u <- which(has_m & sel_m == u_rt & !is.na(rid_m))
      if (!is.null(u_meas) && length(on_u)) {
        u_lab <- as.character(u_meas)[rid_m[on_u]]
        # An empty label is the documented passthrough: the value is on the requested
        # measure, and is labelled so. It was labelled NA, and the route view and the
        # long layout, which drop the rows whose measure is NA, dropped that estimate
        # (audit 2026-11-06, nE-03 / nE-04).
        u_lab[is.na(u_lab) | !nzchar(trimws(u_lab))] <- measure
        new_m[on_u] <- u_lab
      }
    }
    x[, meas_col] <- new_m
  }

  # rename the measure in case of exp selection: the estimate is on the natural scale, so
  # a log ratio (logor, logrr, logirr, loghr) is named by its ratio; loghr -> hr was
  # missing (audit 2026-11-02b, F-04), so a hazard ratio entered as 'loghr' was labelled
  # 'loghr' beside a natural-scale HR. The label is read as the user route reads it
  # (.user_normalise_type()): 'log OR' or 'lnOR' is a log odds ratio, and was left
  # labelled 'log OR' beside a natural-scale odds ratio (audit 2026-11-06, nB-08).
  if (exp & measure %in% c("logrr", "logor", "logirr", "loghr")) {
    m_now <- x[, meas_col]
    nat <- c(logrr = "rr", logor = "or", logirr = "irr", loghr = "hr")
    m_type <- .user_normalise_type(m_now)$type
    hit <- !is.na(m_now) & !is.na(m_type) & m_type %in% names(nat)
    m_now[hit] <- unname(nat[m_type[hit]])
    x[, meas_col] <- m_now
  }

  # this is for securizing certain columns.
  # set NA when n_estimations = 0
  row_miss <- which(x[, paste0("n_estimations", suffix)] == 0)
  x[row_miss, paste0(
    c(
      "overlap_min_max", "diff_min_max",
      "min_info", "min_es_value", "min_es_se", "min_es_ci_lo", "min_es_ci_up",
      "max_info", "max_es_value", "max_es_se", "max_es_ci_lo", "max_es_ci_up"
    ),
    suffix
  )] <- NA
  # set "< 2 types of input data available" when n_estimations = 1
  row_1 <- which(x[, paste0("n_estimations", suffix)] == 1)
  x[row_1, paste0(
    c("dispersion_es",
      "min_info", "min_es_value", "min_es_se", "min_es_ci_lo", "min_es_ci_up",
      "max_info", "max_es_value", "max_es_se", "max_es_ci_lo", "max_es_ci_up"
    ),
    suffix
  )] <- "< 2 types of input data available"

  # The source of the standard error of the route each row ended with, read from the
  # final info_used, so it follows the hierarchy, es_selected = "minimum"/"maximum" and
  # the one-row-per-route expansion of main_es = FALSE alike. A user-input row carries
  # the study's own SE or CI and is labelled so.
  if (se_src) {
    route_names <- as.character(df_info_min_max[1, ])
    src_mat <- do.call(cbind, lapply(list_df_restrict, function(d) {
      if (is.null(d$se_source_value)) rep(NA_character_, nrow(d)) else as.character(d$se_source_value)
    }))
    sel <- as.character(x[, paste0("info_used", suffix)])
    rid <- suppressWarnings(as.integer(as.character(x$row_id)))
    j <- match(sel, route_names)
    src <- rep(NA_character_, nrow(x))
    ok <- !is.na(j) & !is.na(rid) & rid >= 1L & rid <= nrow(src_mat)
    src[ok] <- src_mat[cbind(rid[ok], j[ok])]
    src[is.na(src) & !is.na(sel) & grepl("user_input", sel, fixed = TRUE)] <- "user_input"
    src[is.na(suppressWarnings(as.numeric(as.character(x[, paste0("es", suffix)]))))] <- NA_character_
    x[, paste0("se_source", suffix)] <- src
  }
  # the quantile of the final route's interval, read like se_source (interface I-A6)
  if (!is.na(.ci_crit_column[measure])) {
    route_names <- as.character(df_info_min_max[1, ])
    crit_mat <- do.call(cbind, lapply(list_df_restrict, function(d) {
      if (is.null(d$ci_crit_value)) rep(NA_real_, nrow(d)) else as.numeric(d$ci_crit_value)
    }))
    sel <- as.character(x[, paste0("info_used", suffix)])
    rid <- suppressWarnings(as.integer(as.character(x$row_id)))
    j <- match(sel, route_names)
    crit <- rep(NA_real_, nrow(x))
    ok <- !is.na(j) & !is.na(rid) & rid >= 1L & rid <= nrow(crit_mat)
    crit[ok] <- crit_mat[cbind(rid[ok], j[ok])]
    x[, crit_name] <- crit
  }

  # Note: rounding was moved to summary() so that quality flags operate on
  # full-precision values. See .round_numeric_cols() called after flag checks.

  return(x)
}
