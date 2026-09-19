#' Pool or split arms in multi-arm trials
#'
#' @param x a data.frame in metaConvert wide format (as used by \code{\link{convert_df}}).
#' @param study_id character string: column name identifying which rows belong
#'   to the same multi-arm trial.
#' @param pool_side character string: column name whose values indicate which
#'   side to pool (\code{"exp"} or \code{"nexp"}) or \code{NA} for single-comparison rows
#'   that should be left unchanged.
#'   Tagged rows must have a non-missing \code{study_id}; otherwise the function
#'   stops and reports their row numbers. Untagged rows may have missing IDs and
#'   pass through independently.
#' @param method either \code{"pool"} (Cochrane-recommended pooling of summary
#'   statistics) or \code{"split"} (divide the shared arm's sample size).
#'   See details.
#' @param verbose logical: whether to print warnings about columns set to NA
#'   and non-identical shared-side values. Default is \code{TRUE}.
#'
#' @details
#' Multi-arm trials create dependency when multiple experimental arms share a
#' common control group (or vice versa). This function resolves the dependency
#' before effect size computation with \code{\link{convert_df}}.
#'
#' With \code{method = "pool"} (recommended), the arms to be pooled are combined
#' into a single composite arm using Cochrane Handbook formulas (Table 23.3.a):
#' \itemize{
#'   \item Sample sizes and event counts: summed
#'   \item Means: weighted average by sample size
#'   \item SDs: Cochrane pooling formula
#'   \item SEs: recomputed from pooled SD and pooled n
#'   \item Overall margins \code{n_sample}, \code{n_cases}, \code{n_controls}:
#'     recomputed from the pooled arms
#'   \item CIs, medians, paired statistics: set to NA (cannot be pooled)
#'   \item Comparison-level statistics (\code{student_t}, \code{anova_f},
#'     \code{cohen_d}, \code{md}, \code{or}, \code{rr}, \code{chisq},
#'     \code{pearson_r}, regression coefficients, ANCOVA statistics, the
#'     \code{user_es_*} inputs, ...): set to NA. Each of them describes ONE arm
#'     against the shared arm; keeping the first arm's value beside the pooled
#'     sample size would combine a statistic from one comparison with the sample
#'     size of another (Cochrane Handbook Table 23.3.a pools summary statistics,
#'     not test statistics). The columns set to NA are listed in the warning.
#'   \item Every pooled statistic needs its input for EVERY arm being pooled. An
#'     arm whose event count, mean, SD (or SE) or person-time is missing makes the
#'     corresponding pooled value \code{NA}, named in the warning: a partial sum of
#'     events would count the unreported arm as having none, and one arm's SD is
#'     not the SD of the composite arm. The sample size is still summed.
#' }
#' Returns one row per multi-arm group.
#'
#' With \code{method = "split"}, the shared arm's sample size is divided equally
#' across comparisons (Cochrane Handbook 23.3.4), and its 2x2 counts with it, so
#' that in every output row \code{events + non-events = n} while the column totals
#' are preserved. Each comparison retains its own arm data unchanged, and the
#' shared arm's mean and SD are preserved: a standard error, confidence interval or
#' plot error bar on the shared arm is rescaled by \code{sqrt(n_old / n_new)} so the
#' SD it implies does not change. Comparison-level statistics whose value depends
#' on the shared arm's original n (test statistics, p-values, and the SEs and
#' confidence limits of a contrast, \code{student_t}, \code{md_se}, \code{or_ci_*},
#' \code{chisq}, ...) cannot be made consistent with the divided n and are set to
#' \code{NA}, listed in a warning; the n-free point estimates (\code{cohen_d},
#' \code{md}, \code{or}, \code{pearson_r}, ...) are kept and \code{\link{convert_df}}
#' rebuilds their uncertainty from the divided n. Simpler than pooling but slightly
#' conservative.
#'
#' @return A data.frame suitable for \code{\link{convert_df}}. The
#'   \code{pool_side} column is removed from the output.
#'
#' @references
#' Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA
#' (editors). Cochrane Handbook for Systematic Reviews of Interventions.
#' Chapter 23, Table 23.3.a.
#'
#' @export pool_arms
#'
#' @md
#'
#' @examples
#' # Two experimental arms vs one shared control
#' dat <- data.frame(
#'   study_id = c("Study1", "Study1", "Study2"),
#'   pool_side = c("exp", "exp", NA),
#'   n_exp = c(30, 25, 40),
#'   n_nexp = c(28, 28, 35),
#'   mean_exp = c(12.5, 14.2, 10.0),
#'   mean_sd_exp = c(3.1, 2.8, 4.0),
#'   mean_nexp = c(10.1, 10.1, 9.5),
#'   mean_sd_nexp = c(3.0, 3.0, 3.8)
#' )
#'
#' # Pool experimental arms into one composite arm
#' pooled <- pool_arms(dat, study_id = "study_id",
#'                     pool_side = "pool_side", method = "pool")
#'
#' # Or split the shared control's sample size
#' split_dat <- pool_arms(dat, study_id = "study_id",
#'                        pool_side = "pool_side", method = "split")
#'
pool_arms <- function(x,
                      study_id,
                      pool_side,
                      method = c("pool", "split"),
                      verbose = TRUE) {

  method <- match.arg(method)

  if (!is.data.frame(x)) {
    stop("'x' must be a data.frame.")
  }
  if (!study_id %in% colnames(x)) {
    stop(paste0("Column '", study_id, "' not found in 'x'."))
  }
  if (!pool_side %in% colnames(x)) {
    stop(paste0("Column '", pool_side, "' not found in 'x'."))
  }

  ps_vals <- x[[pool_side]]
  # "" counts as missing (read.csv() empty cell); see the same rule in aggregate_df().
  missing_id <- which(!is.na(ps_vals) &
                        (is.na(x[[study_id]]) | trimws(as.character(x[[study_id]])) == ""))
  if (length(missing_id)) {
    stop(sprintf("Column '%s' has missing study IDs in tagged rows: %s. Supply an ID before pooling or splitting these arms.",
                 study_id, paste(missing_id, collapse = ", ")), call. = FALSE)
  }
  valid_vals <- ps_vals %in% c("exp", "nexp") | is.na(ps_vals)
  if (!all(valid_vals)) {
    bad <- unique(ps_vals[!valid_vals])
    stop(paste0("Column '", pool_side, "' contains invalid values: ",
                paste(bad, collapse = ", "),
                ". Allowed values are 'exp', 'nexp', or NA."))
  }

  # Check: within each study_id group, all non-NA pool_side values must be the
  # same. Split on a character key so a factor study_id does not spawn empty
  # groups for unused levels.
  groups <- split(ps_vals, as.character(x[[study_id]]))
  for (grp_name in names(groups)) {
    v <- groups[[grp_name]]
    vals <- na.omit(v)
    if (length(unique(vals)) > 1) {
      stop(paste0("Study '", grp_name,
                  "' has mixed pool_side values ('exp' and 'nexp'). ",
                  "All rows of a multi-arm trial must pool the same side."))
    }
    # A study with some tagged and some NA rows is ambiguous: the NA rows are
    # routed to pass-through and end up as a separate output row sharing this
    # study_id, silently escaping the pooling/splitting.
    if (verbose && any(is.na(v)) && any(!is.na(v))) {
      warning(paste0("Study '", grp_name, "' has both tagged (pool_side = '",
                     paste(unique(vals), collapse = "/"),
                     "') and untagged (NA) rows. The untagged row(s) are left ",
                     "unchanged and NOT pooled/split with the rest of the ",
                     "study, producing a separate output row with the same ",
                     "study_id. Tag all arms of a multi-arm comparison, or give ",
                     "a genuinely independent row a distinct study_id."))
    }
  }

  # Collision-safe ordering key (avoid clobbering a user column named .orig_row).
  order_key <- ".orig_row"
  while (order_key %in% colnames(x)) order_key <- paste0(order_key, "_")
  x[[order_key]] <- seq_len(nrow(x))

  is_passthrough <- is.na(x[[pool_side]])
  x_pass <- x[is_passthrough, , drop = FALSE]
  x_multi <- x[!is_passthrough, , drop = FALSE]

  if (nrow(x_multi) == 0) {
    res <- x_pass
    res[[pool_side]] <- NULL
    res[[order_key]] <- NULL
    return(res)
  }

  # Split on a character key so a factor study_id does not create empty groups.
  x_split <- split(x_multi, as.character(x_multi[[study_id]]))

  if (method == "pool") {
    processed <- lapply(x_split, function(grp) {
      side <- na.omit(unique(grp[[pool_side]]))[1]
      if (nrow(grp) == 1) {
        if (verbose) {
          warning(paste0("Study '", grp[[study_id]][1],
                         "' has only 1 row with pool_side = '", side,
                         "'. Passing through unchanged."))
        }
        return(grp)
      }
      .pool_one_group(grp, side = side, pool_side_col = pool_side,
                       study_id_col = study_id, verbose = verbose)
    })
  } else {
    processed <- lapply(x_split, function(grp) {
      side <- na.omit(unique(grp[[pool_side]]))[1]
      if (nrow(grp) == 1) {
        if (verbose) {
          warning(paste0("Study '", grp[[study_id]][1],
                         "' has only 1 row with pool_side = '", side,
                         "'. Passing through unchanged."))
        }
        return(grp)
      }
      .split_one_group(grp, side = side, pool_side_col = pool_side,
                        study_id_col = study_id, verbose = verbose)
    })
  }

  x_processed <- do.call(rbind, processed)

  all_cols <- union(colnames(x_pass), colnames(x_processed))
  for (col in setdiff(all_cols, colnames(x_pass))) {
    x_pass[[col]] <- NA
  }
  for (col in setdiff(all_cols, colnames(x_processed))) {
    x_processed[[col]] <- NA
  }

  res <- rbind(x_pass[, all_cols, drop = FALSE],
               x_processed[, all_cols, drop = FALSE])

  res <- res[order(res[[order_key]]), , drop = FALSE]

  res[[pool_side]] <- NULL
  res[[order_key]] <- NULL
  rownames(res) <- seq_len(nrow(res))

  return(res)
}

#########

# Column families to pool for a given side ("exp" or "nexp")
.pool_cols <- function(side) {
  s <- side  # "exp" or "nexp"

  list(
    n = paste0("n_", s),

    means = list(
      list(mean = paste0("mean_", s),        n = paste0("n_", s)),
      list(mean = paste0("mean_pre_", s),     n = paste0("n_", s)),
      list(mean = paste0("mean_change_", s),  n = paste0("n_", s)),
      list(mean = paste0("plot_mean_", s),    n = paste0("n_", s)),
      list(mean = paste0("ancova_mean_", s),  n = paste0("n_", s)),
      list(mean = paste0("plot_ancova_mean_", s), n = paste0("n_", s))
    ),

    sds = list(
      list(sd = paste0("mean_sd_", s),
           mean = paste0("mean_", s),
           n = paste0("n_", s)),
      list(sd = paste0("mean_pre_sd_", s),
           mean = paste0("mean_pre_", s),
           n = paste0("n_", s)),
      list(sd = paste0("mean_change_sd_", s),
           mean = paste0("mean_change_", s),
           n = paste0("n_", s))
    ),

    ses = list(
      list(se = paste0("mean_se_", s),
           sd = paste0("mean_sd_", s),
           n = paste0("n_", s)),
      list(se = paste0("mean_pre_se_", s),
           sd = paste0("mean_pre_sd_", s),
           n = paste0("n_", s)),
      list(se = paste0("mean_change_se_", s),
           sd = paste0("mean_change_sd_", s),
           n = paste0("n_", s)),
      list(se = paste0("ancova_mean_se_", s),
           sd = paste0("ancova_mean_sd_", s),    # note: may not exist directly
           n = paste0("n_", s))
    ),

    cis = c(
      paste0("mean_ci_lo_", s), paste0("mean_ci_up_", s),
      paste0("mean_pre_ci_lo_", s), paste0("mean_pre_ci_up_", s),
      paste0("mean_change_ci_lo_", s), paste0("mean_change_ci_up_", s),
      paste0("ancova_mean_ci_lo_", s), paste0("ancova_mean_ci_up_", s),
      paste0("plot_mean_ci_lo_", s), paste0("plot_mean_ci_up_", s),
      paste0("plot_ancova_mean_ci_lo_", s), paste0("plot_ancova_mean_ci_up_", s)
    ),

    counts = c(
      paste0("n_cases_", s),
      paste0("n_controls_", s)
    ),

    proportions = list(
      list(prop = paste0("prop_cases_", s),
           cases = paste0("n_cases_", s),
           n = paste0("n_", s))
    ),

    time = paste0("time_", s),

    na_cols = c(
      paste0("med_", s), paste0("q1_", s), paste0("q3_", s),
      paste0("min_", s), paste0("max_", s),
      paste0("paired_t_", s), paste0("paired_t_pval_", s),
      paste0("paired_f_", s), paste0("paired_f_pval_", s),
      paste0("r_pre_post_", s),
      paste0("mean_change_pval_", s)
    ),

    # bars: SD derived from bounds, pooled, then reconstructed around the mean
    plot_sds = list(
      list(lo = paste0("plot_mean_sd_lo_", s),
           up = paste0("plot_mean_sd_up_", s),
           mean = paste0("plot_mean_", s),
           n = paste0("n_", s)),
      list(lo = paste0("plot_ancova_mean_sd_lo_", s),
           up = paste0("plot_ancova_mean_sd_up_", s),
           mean = paste0("plot_ancova_mean_", s),
           n = paste0("n_", s))
    ),

    plot_ses = list(
      list(lo = paste0("plot_mean_se_lo_", s),
           up = paste0("plot_mean_se_up_", s),
           mean = paste0("plot_mean_", s),
           sd_lo = paste0("plot_mean_sd_lo_", s),
           sd_up = paste0("plot_mean_sd_up_", s),
           n = paste0("n_", s)),
      list(lo = paste0("plot_ancova_mean_se_lo_", s),
           up = paste0("plot_ancova_mean_se_up_", s),
           mean = paste0("plot_ancova_mean_", s),
           sd_lo = paste0("plot_ancova_mean_sd_lo_", s),
           sd_up = paste0("plot_ancova_mean_sd_up_", s),
           n = paste0("n_", s))
    ),

    # ancova_mean_sd_pooled is shared across arms, handled apart
    ancova_sds = list(
      list(sd = paste0("ancova_mean_sd_", s),
           mean = paste0("ancova_mean_", s),
           n = paste0("n_", s))
    )
  )
}

# Comparison-level statistics: every registered input that describes the exp-vs-nexp
# CONTRAST rather than one arm. pool_arms(method = "pool") starts from the first row
# of the group and overwrites the arm-suffixed families in .pool_cols(); anything not
# in those lists used to survive from arm 1 untouched, so a pooled row carried arm 1's
# student_t beside the composite arm's n_exp and convert_df() built an effect size out
# of a statistic from one comparison and the sample size of another (g = 0.951 where the
# composite arm implies 1.292; AUDIT-2026-09-07 blocker 2). Nothing recomputable from
# the pooled arms belongs here: n_sample / n_cases / n_controls are rebuilt in
# .pool_one_group(), reverse_* flags and per-row method columns are settings, and the
# psychometric coefficients are single-sample quantities that no arm pooling touches.
# tests/testthat/test-audit-2026-09-07-pool-arms.R scans the registered columns of
# .check_data() against this list, so a new comparison-level input has to be added here
# (or to the exclusion list there) on purpose.
.pool_comparison_cols <- function() {
  c(
    # user-entered effect sizes
    "user_es_crude", "user_se_crude", "user_ci_lo_crude", "user_ci_up_crude",
    "user_es_adj", "user_se_adj", "user_ci_lo_adj", "user_ci_up_adj",
    # SMD
    "cohen_d", "hedges_g", "cohen_d_adj",
    # regression
    "beta_std", "beta_unstd", "linreg_t", "linreg_b", "linreg_b_se",
    "linreg_b_ci_lo", "linreg_b_ci_up", "linreg_b_pval", "logreg_t",
    # mean difference
    "md", "md_sd", "md_se", "md_ci_lo", "md_ci_up", "md_pval",
    # t / F / eta / point-biserial
    "student_t", "student_t_pval", "anova_f", "anova_f_pval", "etasq", "etasq_adj",
    "pt_bis_r", "pt_bis_r_pval",
    # ANCOVA
    "ancova_t", "ancova_f", "ancova_t_pval", "ancova_f_pval",
    "ancova_md", "ancova_md_sd", "ancova_md_se", "ancova_md_ci_lo", "ancova_md_ci_up",
    "ancova_md_pval",
    # ratios and differences
    "or", "logor", "logor_se", "or_ci_lo", "or_ci_up", "logor_ci_lo", "logor_ci_up",
    "or_pval",
    "rr", "logrr", "logrr_se", "rr_ci_lo", "rr_ci_up", "logrr_ci_lo", "logrr_ci_up",
    "rr_pval",
    "rd", "rd_se", "rd_ci_lo", "rd_ci_up", "rd_pval",
    # chi-square / phi / correlations
    "chisq", "chisq_pval", "phi",
    "pearson_r", "fisher_z", "spearman_r"
  )
}

# Overall 2x2 margin from its two arm cells: NA unless both cells are known (a
# first-row value would be stale, and .check_data() re-derives it from the cells).
.margin_from_cells <- function(a, b) {
  ifelse(!is.na(a) & !is.na(b), a + b, NA_real_)
}

# Cochrane SD pooling for two arms
.pool_sd_cochrane <- function(n1, sd1, m1, n2, sd2, m2) {
  if (any(is.na(c(n1, sd1, m1, n2, sd2, m2)))) return(NA_real_)
  # (m1 - m2)^2, not m1^2 + m2^2 - 2 m1 m2: the expanded form cancels at a large
  # common offset (means of 1e9 + 12 and 1e9 + 14 gave a pooled SD of 8.34 instead
  # of 2.22; audit 2026-09-19, low-priority item). A location shift must leave the
  # pooled SD unchanged.
  sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2 +
          n1 * n2 / (n1 + n2) * (m1 - m2)^2) /
         (n1 + n2 - 1))
}

# Iterative Cochrane SD pooling for k arms
.pool_sd_cochrane_multi <- function(ns, sds, means) {
  k <- length(ns)
  if (k == 0) return(NA_real_)
  if (k == 1) return(sds[1])

  n_cum <- ns[1]
  sd_cum <- sds[1]
  m_cum <- means[1]

  for (i in 2:k) {
    sd_new <- .pool_sd_cochrane(n_cum, sd_cum, m_cum, ns[i], sds[i], means[i])
    m_new <- (n_cum * m_cum + ns[i] * means[i]) / (n_cum + ns[i])
    n_cum <- n_cum + ns[i]
    sd_cum <- sd_new
    m_cum <- m_new
  }

  return(sd_cum)
}

# Get column value from group, handling missing columns
.get_col <- function(grp, col) {
  if (col %in% colnames(grp)) grp[[col]] else rep(NA_real_, nrow(grp))
}

# Pool one multi-arm group (method = "pool")
.pool_one_group <- function(grp, side, pool_side_col, study_id_col, verbose = TRUE) {

  other_side <- ifelse(side == "exp", "nexp", "exp")
  cols_info <- .pool_cols(side)

  result <- grp[1, , drop = FALSE]
  na_warned <- character(0)

  n_col <- cols_info$n
  if (n_col %in% colnames(grp)) {
    ns <- grp[[n_col]]
    result[[n_col]] <- sum(ns, na.rm = TRUE)
    if (all(is.na(ns))) result[[n_col]] <- NA_real_
  }

  n_pooled <- if (n_col %in% colnames(result)) result[[n_col]] else NA_real_

  for (m_info in cols_info$means) {
    mc <- m_info$mean
    nc <- m_info$n
    if (!mc %in% colnames(grp)) next
    vals <- grp[[mc]]
    weights <- .get_col(grp, nc)
    # A pooled statistic needs the statistic for EVERY arm it pools: a mean of the
    # arms that reported one, assigned to the n of all of them, is not the mean of the
    # composite arm (audit 2026-09-19 F3). Partial input -> NA, named in the warning.
    if (all(is.na(vals))) {
      result[[mc]] <- NA_real_
    } else if (any(is.na(vals))) {
      result[[mc]] <- NA_real_
      if (!mc %in% na_warned) na_warned <- c(na_warned, mc)
    } else if (all(is.na(weights))) {
      result[[mc]] <- mean(vals)
      if (verbose) warning(paste0("No sample sizes for weighting '", mc,
                                   "'. Using unweighted mean."))
    } else if (any(is.na(weights))) {
      result[[mc]] <- NA_real_
      if (!mc %in% na_warned) na_warned <- c(na_warned, mc)
    } else {
      result[[mc]] <- sum(vals * weights) / sum(weights)
    }
  }

  for (sd_info in c(cols_info$sds, cols_info$ancova_sds)) {
    sdc <- sd_info$sd
    mc <- sd_info$mean
    nc <- sd_info$n
    if (!sdc %in% colnames(grp)) next
    sd_vals <- grp[[sdc]]
    m_vals <- .get_col(grp, mc)
    n_vals <- .get_col(grp, nc)
    ok <- !is.na(sd_vals) & !is.na(m_vals) & !is.na(n_vals)
    # The composite SD needs every arm's within-arm sum of squares; with one arm's
    # SD missing, the single reported SD used to be assigned to the FULL pooled n
    # (SD 2 of a 20-participant arm carried onto n = 100; audit 2026-09-19 F3).
    if (all(is.na(sd_vals))) {
      result[[sdc]] <- NA_real_
    } else if (!all(ok)) {
      result[[sdc]] <- NA_real_
      if (!sdc %in% na_warned) na_warned <- c(na_warned, sdc)
    } else if (nrow(grp) == 1) {
      result[[sdc]] <- sd_vals
    } else {
      result[[sdc]] <- .pool_sd_cochrane_multi(n_vals, sd_vals, m_vals)
    }
  }

  for (se_info in cols_info$ses) {
    sec <- se_info$se
    sdc <- se_info$sd
    if (!sec %in% colnames(grp)) next
    sd_pooled <- if (sdc %in% colnames(result)) result[[sdc]] else NA_real_
    # No SD column beside the SE: recover each arm's SD from its own SE
    # (SD = SE * sqrt(n)), Cochrane-pool those, and recompute -- the recovery the
    # plot_ses loop below already performs. Without it a multi-arm study reporting
    # means and standard errors (a very common presentation) came back with
    # mean_se_exp = NA and no warning, and dropped out of the analysis entirely
    # (AUDIT-2026-09-07).
    if (is.na(sd_pooled)) {
      mc <- sub("_se_", "_", sec, fixed = TRUE)
      se_vals <- grp[[sec]]
      m_vals <- .get_col(grp, mc)
      n_vals <- .get_col(grp, se_info$n)
      sds <- se_vals * sqrt(n_vals)
      ok <- !is.na(sds) & !is.na(m_vals) & !is.na(n_vals)
      # every arm, or nothing (F3): a partial set of SEs does not identify the
      # composite SD
      if (all(ok) && nrow(grp) >= 2) {
        sd_pooled <- .pool_sd_cochrane_multi(n_vals, sds, m_vals)
      } else if (all(ok) && nrow(grp) == 1) {
        sd_pooled <- sds
      }
    }
    if (!is.na(sd_pooled) && !is.na(n_pooled) && n_pooled > 0) {
      result[[sec]] <- sd_pooled / sqrt(n_pooled)
    } else {
      if (verbose && any(!is.na(grp[[sec]])) && !sec %in% na_warned) na_warned <- c(na_warned, sec)
      result[[sec]] <- NA_real_
    }
  }

  for (ci_col in cols_info$cis) {
    if (ci_col %in% colnames(grp)) {
      if (verbose && any(!is.na(grp[[ci_col]])) && !ci_col %in% na_warned) {
        na_warned <- c(na_warned, ci_col)
      }
      result[[ci_col]] <- NA_real_
    }
  }

  # Counts: every arm or nothing. `sum(na.rm = TRUE)` counted an arm whose events
  # were not reported as an arm with ZERO events, so 10/20 + NA/80 became 10/100
  # with an ordinary SE and no flag (audit 2026-09-19 F3). The unknown count is
  # propagated instead, and the column named in the warning.
  for (cnt_col in cols_info$counts) {
    if (cnt_col %in% colnames(grp)) {
      vals <- grp[[cnt_col]]
      if (all(is.na(vals))) {
        result[[cnt_col]] <- NA_real_
      } else if (any(is.na(vals))) {
        result[[cnt_col]] <- NA_real_
        if (!cnt_col %in% na_warned) na_warned <- c(na_warned, cnt_col)
      } else {
        result[[cnt_col]] <- sum(vals)
      }
    }
  }

  for (p_info in cols_info$proportions) {
    pc <- p_info$prop
    cc <- p_info$cases
    nc <- p_info$n
    if (!pc %in% colnames(grp)) next
    cases_pooled <- if (cc %in% colnames(result)) result[[cc]] else NA_real_
    if (!is.na(cases_pooled) && !is.na(n_pooled) && n_pooled > 0) {
      result[[pc]] <- cases_pooled / n_pooled
    } else {
      result[[pc]] <- NA_real_
    }
  }

  tc <- cols_info$time
  if (tc %in% colnames(grp)) {
    vals <- grp[[tc]]
    if (all(is.na(vals))) {
      result[[tc]] <- NA_real_
    } else if (any(is.na(vals))) {
      result[[tc]] <- NA_real_                       # every arm or nothing (F3)
      if (!tc %in% na_warned) na_warned <- c(na_warned, tc)
    } else {
      result[[tc]] <- sum(vals)
    }
  }

  # plot SD bars: derive SD, pool, reconstruct bounds
  for (ps_info in cols_info$plot_sds) {
    lo_col <- ps_info$lo
    up_col <- ps_info$up
    m_col <- ps_info$mean
    n_c <- ps_info$n
    if (!lo_col %in% colnames(grp) && !up_col %in% colnames(grp)) next

    # Derive SDs from plot bars: SD = up - mean (or mean - lo)
    m_vals <- .get_col(grp, m_col)
    up_vals <- .get_col(grp, up_col)
    lo_vals <- .get_col(grp, lo_col)
    n_vals <- .get_col(grp, n_c)

    derived_sds <- ifelse(!is.na(up_vals) & !is.na(m_vals),
                          up_vals - m_vals,
                          ifelse(!is.na(m_vals) & !is.na(lo_vals),
                                 m_vals - lo_vals, NA_real_))

    ok <- !is.na(derived_sds) & !is.na(m_vals) & !is.na(n_vals)
    if (all(ok) && nrow(grp) >= 2) {                 # every arm or nothing (F3)
      sd_pooled <- .pool_sd_cochrane_multi(n_vals, derived_sds, m_vals)
      m_pooled <- result[[m_col]]
      if (lo_col %in% colnames(grp)) result[[lo_col]] <- m_pooled - sd_pooled
      if (up_col %in% colnames(grp)) result[[up_col]] <- m_pooled + sd_pooled
    } else {
      if (lo_col %in% colnames(grp)) result[[lo_col]] <- NA_real_
      if (up_col %in% colnames(grp)) result[[up_col]] <- NA_real_
    }
  }

  # plot SE bars: prefer the pooled SD reconstructed from the plot_sd bars;
  # otherwise recover per-arm SDs from the SE bars themselves (SD = SE * sqrt(n)),
  # Cochrane-pool them, and recompute - so a study reporting only SE error bars
  # (a very common case) keeps a usable pooled interval instead of being dropped.
  for (pse_info in cols_info$plot_ses) {
    lo_col <- pse_info$lo
    up_col <- pse_info$up
    m_col <- pse_info$mean
    sd_up_col <- pse_info$sd_up
    n_c <- pse_info$n
    if (!lo_col %in% colnames(grp) && !up_col %in% colnames(grp)) next

    m_pooled <- if (m_col %in% colnames(result)) result[[m_col]] else NA_real_

    # (a) pooled SD already reconstructed from the plot_sd bars this round
    sd_up_val <- if (sd_up_col %in% colnames(result)) result[[sd_up_col]] else NA_real_
    sd_pooled <- if (!is.na(sd_up_val) && !is.na(m_pooled)) sd_up_val - m_pooled else NA_real_

    # (b) otherwise derive per-arm SDs from the SE bars and Cochrane-pool them
    if (is.na(sd_pooled)) {
      m_vals  <- .get_col(grp, m_col)
      up_vals <- .get_col(grp, up_col)
      lo_vals <- .get_col(grp, lo_col)
      n_vals  <- .get_col(grp, n_c)
      se_bars <- ifelse(!is.na(up_vals) & !is.na(m_vals),
                        up_vals - m_vals,
                        ifelse(!is.na(m_vals) & !is.na(lo_vals),
                               m_vals - lo_vals, NA_real_))
      derived_sds <- se_bars * sqrt(n_vals)
      ok <- !is.na(derived_sds) & !is.na(m_vals) & !is.na(n_vals)
      if (all(ok) && nrow(grp) >= 2) {               # every arm or nothing (F3)
        sd_pooled <- .pool_sd_cochrane_multi(n_vals, derived_sds, m_vals)
      } else if (all(ok) && nrow(grp) == 1) {
        sd_pooled <- derived_sds
      }
    }

    if (!is.na(sd_pooled) && !is.na(n_pooled) && n_pooled > 0) {
      se_pooled <- sd_pooled / sqrt(n_pooled)
      if (lo_col %in% colnames(grp)) result[[lo_col]] <- m_pooled - se_pooled
      if (up_col %in% colnames(grp)) result[[up_col]] <- m_pooled + se_pooled
    } else {
      if (lo_col %in% colnames(grp)) result[[lo_col]] <- NA_real_
      if (up_col %in% colnames(grp)) result[[up_col]] <- NA_real_
    }
  }

  for (na_col in cols_info$na_cols) {
    if (na_col %in% colnames(grp)) {
      if (verbose && any(!is.na(grp[[na_col]])) && !na_col %in% na_warned) {
        na_warned <- c(na_warned, na_col)
      }
      result[[na_col]] <- NA_real_
    }
  }

  # Comparison-level statistics describe arm 1 vs the shared arm and cannot survive
  # the pooling of the arms they were built from (see .pool_comparison_cols()).
  for (cmp_col in intersect(.pool_comparison_cols(), colnames(grp))) {
    if (verbose && any(!is.na(grp[[cmp_col]])) && !cmp_col %in% na_warned) {
      na_warned <- c(na_warned, cmp_col)
    }
    result[[cmp_col]] <- NA_real_
  }

  # Overall margins follow the pooled cells. They are not in .pool_cols()$counts (which
  # holds the arm-suffixed cells), so they used to keep the first row's value and the
  # pooled row then tripped V7 ("n_cases + n_controls != n_sample") on its own output.
  for (mg in c("n_cases", "n_controls")) {
    if (!mg %in% colnames(result)) next
    a <- .get_col(result, paste0(mg, "_exp"))
    b <- .get_col(result, paste0(mg, "_nexp"))
    new_val <- .margin_from_cells(a, b)
    if (verbose && is.na(new_val) && any(!is.na(grp[[mg]])) && !mg %in% na_warned) {
      na_warned <- c(na_warned, mg)
    }
    result[[mg]] <- new_val
  }

  # baseline_risk / baseline_rate describe the control arm: unchanged when the
  # experimental arms are pooled, recomputed from the pooled control cells otherwise.
  if (side == "nexp") {
    if ("baseline_risk" %in% colnames(result)) {
      a <- .get_col(result, "n_cases_nexp"); b <- .get_col(result, "n_nexp")
      new_val <- ifelse(!is.na(a) & !is.na(b) & b > 0, a / b, NA_real_)
      if (verbose && is.na(new_val) && any(!is.na(grp[["baseline_risk"]])) &&
          !"baseline_risk" %in% na_warned) na_warned <- c(na_warned, "baseline_risk")
      result[["baseline_risk"]] <- new_val
    }
    if ("baseline_rate" %in% colnames(result)) {
      a <- .get_col(result, "n_cases_nexp"); b <- .get_col(result, "time_nexp")
      new_val <- ifelse(!is.na(a) & !is.na(b) & b > 0, a / b, NA_real_)
      if (verbose && is.na(new_val) && any(!is.na(grp[["baseline_rate"]])) &&
          !"baseline_rate" %in% na_warned) na_warned <- c(na_warned, "baseline_rate")
      result[["baseline_rate"]] <- new_val
    }
  }

  if (verbose && length(na_warned) > 0) {
    warning(paste0("Study '", grp[[study_id_col]][1],
                   "': the following columns cannot be pooled and were set to NA: ",
                   paste(na_warned, collapse = ", ")))
  }

  # shared side taken from first row; warn if values differ across arms
  other_cols <- grep(paste0("_", other_side, "$"), colnames(grp), value = TRUE)
  for (oc in other_cols) {
    vals <- grp[[oc]]
    if (length(unique(na.omit(vals))) > 1 && verbose) {
      warning(paste0("Shared-side column '", oc,
                     "' differs across arms of study '",
                     grp[[study_id_col]][1],
                     "'. Using first row's value."))
    }
  }

  # n_sample follows the pooled n; pooled-SD columns are no longer valid
  n_other <- if (paste0("n_", other_side) %in% colnames(result)) {
    result[[paste0("n_", other_side)]]
  } else {
    NA_real_
  }
  if ("n_sample" %in% colnames(result)) {
    if (!is.na(n_pooled) && !is.na(n_other)) {
      result[["n_sample"]] <- n_pooled + n_other
    } else {
      # Cannot recompute a consistent total; do not keep the stale first-row
      # value (mirrors the split method, which sets NA in the same situation).
      result[["n_sample"]] <- NA_real_
    }
  }
  if ("mean_sd_pooled" %in% colnames(result)) {
    result[["mean_sd_pooled"]] <- NA_real_
  }
  if ("ancova_mean_sd_pooled" %in% colnames(result)) {
    result[["ancova_mean_sd_pooled"]] <- NA_real_
  }

  return(result)
}

# Split one multi-arm group (method = "split")
.split_one_group <- function(grp, side, pool_side_col, study_id_col, verbose = TRUE) {

  other_side <- ifelse(side == "exp", "nexp", "exp")
  k <- nrow(grp)

  # The split method consumes only the first row's shared-side n / counts; if the
  # duplicated shared-arm rows disagree, the extras are silently discarded. Warn,
  # mirroring the pool method (and the @param verbose contract).
  if (verbose) {
    other_cols <- grep(paste0("_", other_side, "$"), colnames(grp), value = TRUE)
    for (oc in other_cols) {
      vals <- grp[[oc]]
      if (length(unique(na.omit(vals))) > 1) {
        warning(paste0("Shared-side column '", oc,
                       "' differs across arms of study '",
                       grp[[study_id_col]][1],
                       "'. Using first row's value."))
      }
    }
  }

  # Divide the shared (other) side's sample size by k
  n_col <- paste0("n_", other_side)
  if (n_col %in% colnames(grp) && !all(is.na(grp[[n_col]]))) {
    n_shared <- grp[[n_col]][1]
    if (!is.na(n_shared)) {
      n_each <- floor(n_shared / k)
      remainder <- n_shared - n_each * k
      grp[[n_col]] <- n_each
      # Distribute remainder to first rows
      if (remainder > 0) {
        grp[[n_col]][seq_len(remainder)] <- n_each + 1
      }
    }
  }

  # Splitting the shared arm's n changes every statistic whose formula contains that
  # n while leaving the arm's mean and SD untouched (Cochrane Handbook 23.3.4). A
  # standard error therefore has to be rescaled, SE_new = SE_old * sqrt(n_old / n_new),
  # so that the SD it implies (SE * sqrt(n)) is preserved; a mean +/- CI and a
  # plot SE bar are rescaled the same way about their mean. Left as they were, the
  # old SE beside the new n implied an SD of sqrt(2) instead of 2 and d = 1.155
  # instead of 1 (audit 2026-09-19 F2).
  if (exists("n_shared", inherits = FALSE) && !is.na(n_shared) && n_shared > 0) {
    n_new <- grp[[n_col]]
    scale <- sqrt(n_shared / n_new)
    for (se_info in .pool_cols(other_side)$ses) {
      sec <- se_info$se
      if (sec %in% colnames(grp)) grp[[sec]] <- grp[[sec]] * scale
    }
    ci_pairs <- list(
      c("mean_ci_lo_", "mean_ci_up_", "mean_"),
      c("mean_pre_ci_lo_", "mean_pre_ci_up_", "mean_pre_"),
      c("mean_change_ci_lo_", "mean_change_ci_up_", "mean_change_"),
      c("ancova_mean_ci_lo_", "ancova_mean_ci_up_", "ancova_mean_"),
      c("plot_mean_ci_lo_", "plot_mean_ci_up_", "plot_mean_"),
      c("plot_ancova_mean_ci_lo_", "plot_ancova_mean_ci_up_", "plot_ancova_mean_"),
      c("plot_mean_se_lo_", "plot_mean_se_up_", "plot_mean_"),
      c("plot_ancova_mean_se_lo_", "plot_ancova_mean_se_up_", "plot_ancova_mean_")
    )
    for (cp in ci_pairs) {
      lo <- paste0(cp[1], other_side); up <- paste0(cp[2], other_side)
      mc <- paste0(cp[3], other_side)
      if (!lo %in% colnames(grp) && !up %in% colnames(grp)) next
      m <- .get_col(grp, mc)
      if (lo %in% colnames(grp)) {
        grp[[lo]] <- ifelse(!is.na(m), m - (m - grp[[lo]]) * scale, NA_real_)
      }
      if (up %in% colnames(grp)) {
        grp[[up]] <- ifelse(!is.na(m), m + (grp[[up]] - m) * scale, NA_real_)
      }
    }
  }

  # Divide the shared side's 2x2 counts by k, COHERENTLY: allocating every count's
  # remainder independently to the first rows produced rows whose cells did not add
  # to their n (n = 10 with 5 events and 6 non-events; audit 2026-09-19 F5), which
  # convert_df() then refused as impossible tables. Allocate n and the events with
  # floor / remainder and derive the non-events as n - events wherever both the n and
  # the events are known, so every row satisfies events + non-events = n while the
  # column totals are preserved. The non-events are allocated on their own only when
  # there is nothing to derive them from.
  cases_col <- paste0("n_cases_", other_side)
  ctrl_col  <- paste0("n_controls_", other_side)
  .allocate <- function(total) {
    each <- floor(total / k)
    out <- rep(each, k)
    remainder <- total - each * k
    if (remainder > 0) out[seq_len(remainder)] <- each + 1
    out
  }
  cases_alloc <- NULL
  if (cases_col %in% colnames(grp) && !all(is.na(grp[[cases_col]]))) {
    cnt_shared <- grp[[cases_col]][1]
    if (!is.na(cnt_shared)) {
      cases_alloc <- .allocate(cnt_shared)
      grp[[cases_col]] <- cases_alloc
    }
  }
  if (ctrl_col %in% colnames(grp) && !all(is.na(grp[[ctrl_col]]))) {
    cnt_shared <- grp[[ctrl_col]][1]
    n_alloc <- if (n_col %in% colnames(grp)) grp[[n_col]] else rep(NA_real_, k)
    if (!is.na(cnt_shared)) {
      if (!is.null(cases_alloc) && all(!is.na(n_alloc)) &&
          isTRUE(all.equal(cnt_shared + sum(cases_alloc), sum(n_alloc)))) {
        grp[[ctrl_col]] <- n_alloc - cases_alloc
      } else {
        grp[[ctrl_col]] <- .allocate(cnt_shared)
      }
    }
  }

  # The shared arm's person-time is divided with its counts: dividing the events
  # alone halved the control rate and doubled every incidence rate ratio
  # (AUDIT-2026-09-07). Continuous, so no floor / remainder handling.
  tc <- paste0("time_", other_side)
  if (tc %in% colnames(grp) && !all(is.na(grp[[tc]]))) {
    t_shared <- grp[[tc]][1]
    if (!is.na(t_shared)) grp[[tc]] <- t_shared / k
  }

  # Comparison-level statistics whose value depends on the shared arm's n (test
  # statistics, p-values, standard errors and confidence limits of a contrast) were
  # computed on the ORIGINAL n and cannot be made consistent with the divided one:
  # a Student t kept beside the halved control n inverted to d = 1.155 where the
  # data give 1 (audit 2026-09-19 F2). They are set to NA (and named in the warning
  # below); the n-free point estimates (cohen_d, md, or, rr, pearson_r, ...) are
  # kept, and convert_df() rebuilds their uncertainty from the divided n.
  n_dependent <- c(
    "user_se_crude", "user_ci_lo_crude", "user_ci_up_crude",
    "user_se_adj", "user_ci_lo_adj", "user_ci_up_adj",
    "linreg_t", "linreg_b_se", "linreg_b_ci_lo", "linreg_b_ci_up", "linreg_b_pval", "logreg_t",
    "md_se", "md_ci_lo", "md_ci_up", "md_pval",
    "student_t", "student_t_pval", "anova_f", "anova_f_pval", "pt_bis_r_pval",
    "ancova_t", "ancova_f", "ancova_t_pval", "ancova_f_pval",
    "ancova_md_se", "ancova_md_ci_lo", "ancova_md_ci_up", "ancova_md_pval",
    "logor_se", "or_ci_lo", "or_ci_up", "logor_ci_lo", "logor_ci_up", "or_pval",
    "logrr_se", "rr_ci_lo", "rr_ci_up", "logrr_ci_lo", "logrr_ci_up", "rr_pval",
    "rd_se", "rd_ci_lo", "rd_ci_up", "rd_pval",
    "chisq", "chisq_pval"
  )
  dropped <- character(0)
  for (cmp_col in intersect(n_dependent, colnames(grp))) {
    if (any(!is.na(grp[[cmp_col]]))) dropped <- c(dropped, cmp_col)
    grp[[cmp_col]] <- NA_real_
  }
  if (verbose && length(dropped)) {
    warning(paste0("Study '", grp[[study_id_col]][1],
                   "': the following comparison-level statistics depend on the ",
                   "shared arm's original sample size and were set to NA after the ",
                   "split: ", paste(dropped, collapse = ", "),
                   ". The point estimates are kept; their uncertainty is rebuilt ",
                   "from the divided n."), call. = FALSE)
  }

  if ("n_sample" %in% colnames(grp)) {
    n_exp_vals <- if ("n_exp" %in% colnames(grp)) grp[["n_exp"]] else NA_real_
    n_nexp_vals <- if ("n_nexp" %in% colnames(grp)) grp[["n_nexp"]] else NA_real_
    grp[["n_sample"]] <- ifelse(!is.na(n_exp_vals) & !is.na(n_nexp_vals),
                                 n_exp_vals + n_nexp_vals, NA_real_)
  }
  # the overall margins follow the divided cells, as n_sample does
  for (mg in c("n_cases", "n_controls")) {
    if (!mg %in% colnames(grp)) next
    grp[[mg]] <- .margin_from_cells(.get_col(grp, paste0(mg, "_exp")),
                                    .get_col(grp, paste0(mg, "_nexp")))
  }

  return(grp)
}
