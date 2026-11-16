#' Pool or split the arms of a study with more than two arms
#'
#' @description
#' In a study with more than two arms, several comparisons can share one control arm
#' (or one experimental arm). These comparisons are then not independent.
#'
#' `pool_arms()` removes this dependency before [convert_df()] computes the effect
#' sizes. It either pools the arms into one arm or splits the shared arm between the
#' comparisons.
#'
#' @param x A data frame in the wide format of [convert_df()]
#' @param study_id Name of the column that identifies the study of each row
#' @param pool_side Name of the column that gives the side with several arms
#'   - `"exp"` means that several experimental arms share one control arm
#'   - `"nexp"` means that several control arms share one experimental arm
#'   - `NA` marks a single comparison. The function returns it unchanged
#'
#'   A row with a value in this column needs a `study_id`
#' @param method `"pool"` (the default) or `"split"`. The Cochrane Handbook recommends
#'   pooling. See Details
#' @param verbose If `TRUE` (the default), a warning says which arms were converted from a
#'   median and which studies have only one row to pool or split. The warnings about a
#'   column set to `NA`, a value read as missing or a value of the shared arm left out are
#'   always given
#' @param med_to_mean Estimator of the mean of an arm reported as a median. `"luo"` (the
#'   default) uses Luo et al. (2018). `"wan"` uses Hozo et al. (2005) for a range and Wan
#'   et al. (2014) otherwise. The SD is always that of Wan et al. (2014)
#'
#' @details
#' ## Pooling the arms (`method = "pool"`)
#'
#' The function combines the arms with the formulas of the Cochrane Handbook (Table
#' 6.5.a). It returns one row per study.
#'
#' - Counts are summed
#' - Means and proportions are averaged with the sample sizes as weights
#' - SDs are pooled with the formula of the Cochrane Handbook, and SEs are recomputed
#'   from the pooled SD
#' - The pre-post correlation of the pooled arm is computed exactly when every arm
#'   reports it with its means and SDs
#' - A statistic is pooled only when every arm reports it. Otherwise it is set to `NA`
#' - Confidence intervals and paired statistics are set to `NA` because they cannot be
#'   pooled
#' - The statistics that compare two arms (`student_t`, `cohen_d`, `or`, ...) are set to
#'   `NA` because each describes one arm against the shared arm
#' - Where a direction flag (`reverse_*`) differs between the rows, the statistics it
#'   governs are set to `NA`
#'
#' ## Splitting the shared arm (`method = "split"`)
#'
#' The sample size and the 2x2 counts of the shared arm are divided equally between the
#' comparisons (Cochrane Handbook, section 23.3.4). Splitting is simpler than pooling
#' but slightly conservative.
#'
#' - The shared arm keeps its mean and its SD. Its SEs, confidence intervals and paired
#'   statistics are rescaled to its new sample size
#' - Test statistics, p-values and the SEs of a contrast depend on the original sample
#'   size. They are set to `NA`
#' - The point estimates converted with the group sizes (`pt_bis_r`, `etasq`, `phi`,
#'   `beta_std`, ...) are set to `NA` too
#' - The other point estimates (`cohen_d`, `md`, `or`, ...) are kept. [convert_df()]
#'   rebuilds their uncertainty from the divided sample sizes
#'
#' ## Arms reported as a median
#'
#' With either method, an arm reported as a median with quartiles or a range, and with
#' neither a mean nor an SD, is first converted to a mean and an SD (see `med_to_mean`).
#' The conversion uses the sample size of the arm before the split or the pooling because
#' these estimates depend on the sample size.
#'
#' The conversion assumes an outcome with a roughly normal distribution. A converted row
#' takes its direction from `reverse_med` when this column is filled.
#'
#' ## Rows marked in `discard`
#'
#' The function excludes these rows from the pooling and from the split. It returns them
#' unchanged, and [convert_df()] then removes them.
#'
#' @return A data frame that [convert_df()] can read. The `pool_side` column is removed
#'
#' @references
#' Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA
#' (editors). Cochrane Handbook for Systematic Reviews of Interventions.
#' Section 6.5.2.10 and Table 6.5.a (combining groups), and section 23.3.4 (studies with
#' more than two intervention groups).
#'
#' Hozo, S. P., Djulbegovic, B., & Hozo, I. Estimating the mean and variance from the
#' median, range, and the size of a sample. BMC Med Res Methodol 5, 13 (2005).
#' https://doi.org/10.1186/1471-2288-5-13
#'
#' Luo, D., Wan, X., Liu, J., & Tong, T. (2018). Optimally estimating the sample mean from the
#' sample size, median, mid-range, and/or mid-quartile range. Statistical Methods in Medical
#' Research, 27(6), 1785-1805. https://doi.org/10.1177/0962280216669183
#'
#' Wan, X., Wang, W., Liu, J. et al. Estimating the sample mean and standard deviation
#' from the sample size, median, range and/or interquartile range. BMC Med Res Methodol
#' 14, 135 (2014). https://doi.org/10.1186/1471-2288-14-135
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
                      verbose = TRUE,
                      med_to_mean = "luo") {

  method <- match.arg(method)
  # the estimator of the means recreated from quantiles, as in convert_df() (Q1)
  if (length(med_to_mean) != 1L) {
    stop("The 'med_to_mean' argument must be a single value: \"luo\" or \"wan\".", call. = FALSE)
  }
  med_to_mean <- .validate_med_to_mean(med_to_mean, "med_to_mean")

  if (!is.data.frame(x)) {
    stop("'x' must be a data.frame.")
  }
  if (!study_id %in% colnames(x)) {
    stop(paste0("Column '", study_id, "' not found in 'x'."))
  }
  if (!pool_side %in% colnames(x)) {
    stop(paste0("Column '", pool_side, "' not found in 'x'."))
  }
  # the numeric columns the function combines, read as convert_df() reads them (jC-06)
  x <- .pool_read_numeric(x)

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
    # study_id, silently escaping the pooling/splitting. Shown whatever `verbose`: the rows
    # are left out of the pooling (QJ21 of the audit of 2026-11-15, the maintainer's answer B:
    # `verbose = FALSE` silences only the two notes that lose nothing, a study with one tagged
    # row and the arms converted from a median).
    if (any(is.na(v)) && any(!is.na(v))) {
      warning(paste0("Study '", grp_name, "' has both tagged (pool_side = '",
                     paste(unique(vals), collapse = "/"),
                     "') and untagged (NA) rows. The untagged row(s) are left ",
                     "unchanged and not pooled or split with the rest of the ",
                     "study, producing a separate output row with the same ",
                     "study_id. Tag all arms of a multi-arm comparison, or give ",
                     "a genuinely independent row a distinct study_id."))
    }
  }

  # Collision-safe ordering key (avoid clobbering a user column named .orig_row).
  order_key <- ".orig_row"
  while (order_key %in% colnames(x)) order_key <- paste0(order_key, "_")
  x[[order_key]] <- seq_len(nrow(x))

  # Rows marked in the discard column are left out of the analysis by convert_df(), so
  # they are left out of the pooling and of the split too (audit 2026-11-06, nA-13), read
  # with .check_data()'s vocabulary. They were treated as one more arm: a marked arm went
  # into the composite arm (md 9.53 where the arms kept give 2.56), a marked first row
  # passed its mark to the composite and convert_df() removed the whole comparison, and
  # under the split the shared arm was divided among the marked rows too (SE +10%). They
  # are set aside before the conversion of the quantiles and the division, and returned
  # unchanged, still marked, for convert_df() to remove with its own warning.
  marked <- if ("discard" %in% colnames(x)) {
    .read_logical_cells(x[["discard"]], discard = TRUE) %in% TRUE
  } else rep(FALSE, nrow(x))
  set_aside <- marked & !is.na(x[[pool_side]])
  if (any(set_aside)) {
    sids <- unique(as.character(x[[study_id]][set_aside]))
    warning(paste0("Row(s) ", paste(which(set_aside), collapse = ", "), " of 'x' (study ",
                   paste0("'", sids, "'", collapse = ", "), ") are marked in the 'discard' ",
                   "column: they are left out of the ", if (method == "pool") "pooling" else "split",
                   " of their study and returned unchanged, for convert_df() to remove them."),
            call. = FALSE)
    # A shared arm whose values sit only on a marked row: the arms kept have none of them,
    # so their comparisons give no effect size from those values. Named, not carried over
    # from the row the user left out.
    for (sid in sids) {
      in_grp <- !is.na(x[[pool_side]]) & as.character(x[[study_id]]) == sid
      kept <- in_grp & !marked
      if (!any(kept)) next
      sd_side <- as.character(na.omit(unique(as.character(x[[pool_side]][in_grp])))[1])
      other <- if (identical(sd_side, "exp")) "nexp" else "exp"
      sh_cols <- grep(paste0("_", other, "$"), setdiff(colnames(x), order_key), value = TRUE)
      only <- sh_cols[vapply(sh_cols, function(cc) {
        any(!is.na(x[[cc]][in_grp & marked])) && all(is.na(x[[cc]][kept]))
      }, logical(1))]
      if (length(only)) {
        warning(paste0("Study '", sid, "': the shared arm's ",
                       paste0("'", only, "'", collapse = ", "), " are given only on the row(s) ",
                       "marked in 'discard' (", paste(which(in_grp & marked), collapse = ", "),
                       "), so the arms kept have none of them and their comparisons give no ",
                       "effect size from these values. Enter the shared arm on the rows kept."),
                call. = FALSE)
      }
    }
  }

  is_passthrough <- is.na(x[[pool_side]]) | set_aside
  x_pass <- x[is_passthrough, , drop = FALSE]
  x_multi <- x[!is_passthrough, , drop = FALSE]

  if (nrow(x_multi) == 0) {
    res <- x_pass
    res[[pool_side]] <- NULL
    res[[order_key]] <- NULL
    return(res)
  }

  # A group size of 0 or fewer (or not finite) is missing, as on every route of convert_df()
  # (Q-P2-1 of the audit of 2026-11-06, decided on 2026-11-07; S12 for the totals). The pooling
  # summed the arm sizes as given, so an arm of n = -10 entered the composite with a negative
  # weight (a pooled mean of 15.33 outside the arms' 12 and 14, md 6.33 with an SE and nothing
  # left for convert_df() to name), an arm of 0 left it in silence, and under the split a shared
  # arm of 0 gave n_sample = n_exp, with which a correlation was pooled (audit 2026-11-07b,
  # kC-03). On the rows pooled or split only: the other rows reach convert_df() as entered,
  # and its input checks name them. Every arm or nothing then applies as for a size not
  # reported.
  bad_n <- character(0)
  for (nc in intersect(c("n_exp", "n_nexp", "n_sample"), colnames(x_multi))) {
    v <- x_multi[[nc]]
    if (!is.numeric(v)) next
    b <- which(!is.na(v) & (v <= 0 | !is.finite(v)))
    if (!length(b)) next
    bad_n <- c(bad_n, paste0("'", nc, "' = ", as.character(v[b]), " (row ",
                             x_multi[[order_key]][b], ")"))
    x_multi[[nc]][b] <- NA_real_
  }
  if (length(bad_n)) {
    warning(paste0("Sample sizes of 0 or fewer participants on the rows to ",
                   if (method == "pool") "pool" else "split", ": ", paste(bad_n, collapse = ", "),
                   ". A group of 0 or fewer participants is not a group, so these sizes were ",
                   "read as missing, as convert_df() reads them: ",
                   if (method == "pool") {
                     "the arm is pooled as an arm that does not report its size, and no total is built from it."
                   } else "a shared arm without a size is not divided, and no total is built from it.",
                   " Correct the sizes."), call. = FALSE)
  }
  # the person-time, SDs, SEs, proportions and infinite values that convert_df() reads as
  # missing, on the same rows (jC-07)
  uv <- .pool_unreadable_values(x_multi, x_multi[[order_key]])
  x_multi <- uv$x
  if (length(uv$bits)) {
    warning(paste0("Values that convert_df() reads as missing on the rows to ",
                   if (method == "pool") "pool" else "split", ": ", paste(uv$bits, collapse = ", "),
                   ". A person-time of 0 or less, a negative SD or SE, a proportion outside 0 to 1 ",
                   "and an infinite value are not data, so these values were read as missing: ",
                   if (method == "pool") {
                     "the arm is pooled as an arm that does not report them."
                   } else "a shared arm without them is not divided.",
                   " Correct the values."), call. = FALSE)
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
                       study_id_col = study_id, verbose = verbose,
                       med_to_mean = med_to_mean, order_key = order_key)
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
                        study_id_col = study_id, verbose = verbose,
                        med_to_mean = med_to_mean, order_key = order_key)
    })
  }

  x_processed <- do.call(rbind, processed)

  # rep(NA, nrow()): the quantile conversion can add mean / SD columns absent from the
  # input, and a bare NA cannot be assigned to a pass-through frame with no rows
  all_cols <- union(colnames(x_pass), colnames(x_processed))
  for (col in setdiff(all_cols, colnames(x_pass))) {
    x_pass[[col]] <- rep(NA, nrow(x_pass))
  }
  for (col in setdiff(all_cols, colnames(x_processed))) {
    x_processed[[col]] <- rep(NA, nrow(x_processed))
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
      # a within-group d or g of an arm, reported by the study: like its paired t, it
      # cannot be pooled across arms without the arms' mean changes and SDs
      paste0("paired_d_", s), paste0("paired_g_", s),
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

# The direction flags that still matter on a pooled row, with the arm-level columns of the
# pooled side each one sets the direction of (Q-P1-3 of the audit of 2026-11-06, decided by
# the maintainer on 2026-11-07). The flags of comparison-level statistics are left out: those
# statistics are set to NA by the pooling anyway (.pool_comparison_cols()), and so are the
# quantiles, which reverse_med reads (.pool_cols()$na_cols). Columns read under two flags go
# when either flag disagrees, since a pooled statistic is computed in one direction or not
# at all: the means and SDs (reverse_means, reverse_means_variability), and the event
# counts, which the 2x2 routes read under reverse_2x2 and the person-time route under
# reverse_irr (a disagreement on reverse_irr blanks the person-time alone).
.pool_direction_cols <- function(s) {
  arm <- function(stem) paste0(stem, c("", "_sd_", "_se_", "_ci_lo_", "_ci_up_"), s)
  plot <- function(stem) paste0(stem, c("", "_sd_lo_", "_sd_up_", "_se_lo_", "_se_up_",
                                        "_ci_lo_", "_ci_up_"), s)
  fix <- function(v) sub("__", "_", v, fixed = TRUE)
  list(
    reverse_means = fix(arm("mean_")),
    reverse_means_variability = fix(arm("mean_")),
    reverse_means_pre_post = fix(arm("mean_pre_")),
    reverse_mean_change = fix(arm("mean_change_")),
    reverse_ancova_means = fix(arm("ancova_mean_")),
    reverse_plot_means = fix(plot("plot_mean_")),
    reverse_plot_ancova_means = fix(plot("plot_ancova_mean_")),
    reverse_2x2 = paste0(c("n_cases_", "n_controls_"), s),
    reverse_prop = paste0("prop_cases_", s),
    reverse_irr = paste0("time_", s)
  )
}

# The numeric columns pool_arms() reads with arithmetic: every column of .pool_cols() on
# both sides, the margins, totals and baseline rates it rebuilds, the covariate count of the
# split's interval rescaling and the Hedges' g it rescales.
.pool_numeric_names <- function() {
  unique(c(unlist(.pool_cols("exp"), use.names = FALSE),
           unlist(.pool_cols("nexp"), use.names = FALSE),
           "n_sample", "n_cases", "n_controls", "baseline_risk", "baseline_rate",
           "n_cov_ancova", "hedges_g"))
}

# These columns read as convert_df() reads them (.check_data()): a factor by its labels, the
# missing-value spellings as NA, a decimal comma as a point with a warning, NaN as NA, and a
# cell that is no number stops, naming the column and the rows. pool_arms() summed and
# weighted a factor by its level codes (arms of 20 and 25 pooled as 1 and 2, n = 3, with no
# message) and stopped on a column of text with R's own error (jC-06 of the audit of
# 2026-11-15), while convert_df() reads the same sheet. The reading is .check_data()'s own,
# .read_numeric_cells() (R/internal_check_data.R), so the two cannot drift apart.
.pool_read_numeric <- function(x) {
  for (cc in intersect(.pool_numeric_names(), colnames(x))) {
    v <- x[[cc]]
    if (is.numeric(v) || (is.logical(v) && all(is.na(v)))) next
    x[[cc]] <- .read_numeric_cells(v, cc, prefix = "pool_arms(): ")
  }
  x
}

# Values of the rows to pool or split that convert_df() reads as missing, beyond the sizes
# (which have their own warning): a person-time of 0 or less, a negative SD or SE (the columns
# of .positive_columns(), the input check of convert_df()), a proportion outside 0 to 1 and an
# infinite value. Combined with the other arms they disappeared into a composite convert_df()
# could no longer name: time_exp = -50 beside 100 pooled to 50 (IRR 4.8 where the two valid
# arms of 100 and 80 give 1.33), time_exp = 0 added its events without time (IRR 2.4), a
# negative SD was squared by the Cochrane pooling, and under the split an infinite shared
# count stopped the run on R's 'missing value where TRUE/FALSE needed' (jC-07 of the audit of
# 2026-11-15, the person-time sister of kC-03). The counts' own negatives keep the warnings of
# the pooling and of the split. Returns the rows with these values set to NA and the bits that
# name them ("'time_exp' = -50 (row 2)").
.pool_unreadable_values <- function(x, labs) {
  cols <- intersect(setdiff(.pool_numeric_names(), c("n_exp", "n_nexp", "n_sample")), colnames(x))
  pos <- .positive_columns()
  bits <- character(0)
  for (cc in cols) {
    v <- x[[cc]]
    if (!is.numeric(v)) next
    bad <- !is.na(v) & !is.finite(v)
    if (grepl("^time_", cc)) bad <- bad | (!is.na(v) & v <= 0)
    if (cc %in% pos && !grepl("^n_(cases|controls)", cc)) bad <- bad | (!is.na(v) & v < 0)
    if (grepl("^prop_cases_", cc)) bad <- bad | (!is.na(v) & (v < 0 | v > 1))
    b <- which(bad)
    if (!length(b)) next
    bits <- c(bits, paste0("'", cc, "' = ", as.character(v[b]), " (row ", labs[b], ")"))
    x[[cc]][b] <- NA_real_
  }
  list(x = x, bits = bits)
}

# Overall 2x2 margin from its two arm cells: NA unless both cells are known (a
# first-row value would be stale, and .check_data() re-derives it from the cells), and
# not negative, the rule of .check_data() (audit 2026-11-07, mA-01): a shared cell of -5
# beside 13 gave a margin of 8 that .check_data() then kept as entered, and that an odds
# ratio without its own SE read as the table's margin. A margin of 0 stays a margin.
.margin_from_cells <- function(a, b) {
  ifelse(!is.na(a) & !is.na(b) & a >= 0 & b >= 0, a + b, NA_real_)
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

# An arm summarised by its median with quartiles and/or range, and no mean or SD, is
# converted to a mean and SD at its OWN sample size before the pooling or the split
# (maintainer's decision, 2026-09-29; the Cochrane Handbook order: convert each arm, then
# combine with Table 6.5.a or split with 23.3.4). The SD the median methods estimate
# (IQR / eta(n), range / xi(n)), and from a range the mean, depend on n: after a split
# the same quantiles describe another arm (range-based SD x 1.32 on an n = 10 -> 5 split),
# and quantiles cannot be pooled at all. Both sides are converted, since no method reads
# one arm as a mean and SD and the other as quantiles; for an arm whose n does not
# change, the result is exactly what the median method computes for it. The estimators
# are the median methods' own (.mean_sd_from_quantiles(), in the order the default
# hierarchy tries them). An arm carrying a mean or an SD is left as it is. `consume`
# names a side whose converted quantile cells are blanked (the pooled side: its
# quantiles cannot be pooled, and they have been used). Returns the group and, per side,
# the estimators used.
.convert_quantile_arms <- function(grp, consume = NULL, med_to_mean = "luo") {
  done <- character(0)
  conv_rows <- rep(FALSE, nrow(grp))
  for (s in c("exp", "nexp")) {
    qc <- paste0(c("min_", "q1_", "med_", "q3_", "max_"), s)
    q <- lapply(qc, function(col) suppressWarnings(as.numeric(.get_col(grp, col))))
    if (all(is.na(q[[3]]))) next
    m <- .get_col(grp, paste0("mean_", s))
    sdv <- .get_col(grp, paste0("mean_sd_", s))
    n <- suppressWarnings(as.numeric(.get_col(grp, paste0("n_", s))))
    # the estimator of the mean chosen by med_to_mean, as the median routes of
    # convert_df() use it (maintainer's decision Q1)
    conv <- .mean_sd_from_quantiles(q[[1]], q[[2]], q[[3]], q[[4]], q[[5]], n,
                                    method = med_to_mean)
    todo <- is.na(m) & is.na(sdv) & !is.na(conv$mean) & !is.na(conv$sd)
    if (!any(todo)) next
    conv_rows <- conv_rows | todo
    m[todo] <- conv$mean[todo]
    sdv[todo] <- conv$sd[todo]
    grp[[paste0("mean_", s)]] <- m
    grp[[paste0("mean_sd_", s)]] <- sdv
    if (identical(consume, s)) {
      for (col in intersect(qc, colnames(grp))) grp[[col]][todo] <- NA
    }
    done <- c(done, paste0("'", s, "' (", paste(unique(conv$method[todo]), collapse = ", "), ")"))
  }
  # The direction of a converted row (audit 2026-11-06, nA-21). The row is computed by the
  # means + SD method after the conversion, which reads reverse_means, while the user
  # marked its direction for the median methods, in reverse_med, which no method of the
  # row reads any more: a row with reverse_med = TRUE came back with the opposite sign
  # (md +5.00 where the same row gives -5.00 without pool_arms()). On the converted rows
  # only, reverse_means takes the value of reverse_med where reverse_med is entered, and
  # reverse_med is then set to FALSE.
  # Where reverse_means was given a different value on such a row (an arm with a mean and
  # an SD marked FALSE beside a quantile arm marked TRUE, a row no method read before),
  # the conflict is returned for the caller to name: an OR of the two would reverse in
  # silence a row the user marked unreversed for its means.
  # Only a reverse_med the user ENTERED is carried over (audit 2026-11-07, mA-07): a blank
  # cell was read as FALSE and overwrote a reverse_means = TRUE the user had entered, so a
  # trial whose shared control arm was given by its quartiles came back unreversed (md +3
  # where the data give -3), and the warning reported a reverse_med = FALSE never entered.
  # A blank reverse_med leaves reverse_means as it is, and a conflict needs both entered.
  rmed <- if ("reverse_med" %in% colnames(grp)) {
    .read_logical_cells(grp[["reverse_med"]])
  } else rep(NA, nrow(grp))
  rm_given <- if ("reverse_means" %in% colnames(grp)) {
    .read_logical_cells(grp[["reverse_means"]])
  } else rep(NA, nrow(grp))
  from_med <- conv_rows & !is.na(rmed)
  conflict <- from_med & !is.na(rm_given) & rm_given != rmed
  if (any(from_med)) {
    if (!"reverse_means" %in% colnames(grp)) grp[["reverse_means"]] <- rep(NA, nrow(grp))
    if (is.factor(grp[["reverse_means"]])) grp[["reverse_means"]] <- as.character(grp[["reverse_means"]])
    grp[["reverse_means"]][from_med] <- rmed[from_med]
    if (is.factor(grp[["reverse_med"]])) grp[["reverse_med"]] <- as.character(grp[["reverse_med"]])
    grp[["reverse_med"]][from_med] <- FALSE
  }
  # the direction each row's means are now read with (blank = FALSE, as .check_data())
  direction <- if ("reverse_means" %in% colnames(grp)) {
    .read_logical_cells(grp[["reverse_means"]]) %in% TRUE
  } else rep(FALSE, nrow(grp))
  # from_med: the rows whose reverse_means now holds the reverse_med the user entered, so
  # that a warning about the direction names the column the user filled (mA-02)
  list(grp = grp, converted = done, rows = conv_rows, conflict = conflict,
       reverse_med = rmed, reverse_means = rm_given, direction = direction,
       from_med = from_med)
}

# The warning for the direction of the converted rows (nA-21): the rows on which
# reverse_med and a reverse_means the user gave disagree. `labs` numbers the rows as in the
# data passed to pool_arms(). When the arms are pooled, rows whose means are then read in
# different directions are handled by .pool_one_group() like any other direction flag that
# disagrees (the pooled means are set to NA and named, Q-P1-3), not here.
.warn_quantile_direction <- function(study, cq, labs) {
  if (is.null(cq$rows) || !any(cq$rows)) return(invisible(NULL))
  bits <- character(0)
  if (any(cq$conflict)) {
    i <- which(cq$conflict)
    bits <- c(bits, paste0("'reverse_med' and 'reverse_means' disagree on row(s) ",
                           paste(labs[i], collapse = ", "), " (reverse_med = ",
                           paste(cq$reverse_med[i], collapse = "/"), ", reverse_means = ",
                           paste(cq$reverse_means[i], collapse = "/"), ") and 'reverse_med' was used"))
  }
  if (!length(bits)) return(invisible(NULL))
  warning(paste0("Study '", study, "': the arms converted from a median with quartiles or ",
                 "range are computed with the means + SD method, which reads 'reverse_means', ",
                 "so the converted rows take the direction set in 'reverse_med'. ",
                 paste(bits, collapse = ", and "),
                 ". Check the direction of these comparisons."), call. = FALSE)
  invisible(NULL)
}

# The mean from a median and range alone was attributed to Wan et al. (2014); with
# med_to_mean = "wan" it is Hozo et al.'s (2005), and by default it is Luo et al.'s (2018)
# (audit 2026-11-02, H-14 and Q1).
.warn_quantiles_converted <- function(study, converted, when, med_to_mean = "luo") {
  src <- if (identical(med_to_mean, "wan")) {
    "the means of Wan et al. 2014, or of Hozo et al. 2005 from a range, and the SDs of Wan et al. 2014"
  } else {
    "the means of Luo et al. 2018 and the SDs of Wan et al. 2014"
  }
  warning(paste0("Study '", study, "': arms summarised by a median with quartiles or range ",
                 "were converted to a mean and SD at their own sample size before ", when,
                 " (", src, ", the estimators of the median methods): ",
                 paste(converted, collapse = ", "), ". convert_df() computes these rows ",
                 "with the means + SD method."), call. = FALSE)
}

# Pool one multi-arm group (method = "pool")
.pool_one_group <- function(grp, side, pool_side_col, study_id_col, verbose = TRUE,
                            med_to_mean = "luo", order_key = NULL) {

  other_side <- ifelse(side == "exp", "nexp", "exp")
  cols_info <- .pool_cols(side)

  # quantile-only arms become means and SDs first, at their own n (see
  # .convert_quantile_arms()); the pooled side's quantiles are consumed
  cq <- .convert_quantile_arms(grp, consume = side, med_to_mean = med_to_mean)
  grp <- cq$grp
  # the note on the conversion loses nothing and follows `verbose`; the direction taken from
  # 'reverse_med' is a choice made for the user and is always said (QJ21)
  if (verbose && length(cq$converted)) {
    .warn_quantiles_converted(grp[[study_id_col]][1], cq$converted, "pooling", med_to_mean)
  }
  labs <- if (!is.null(order_key) && order_key %in% colnames(grp)) grp[[order_key]] else seq_len(nrow(grp))
  .warn_quantile_direction(grp[[study_id_col]][1], cq, labs)

  result <- grp[1, , drop = FALSE]
  na_warned <- character(0)

  n_col <- cols_info$n
  if (n_col %in% colnames(grp)) {
    ns <- grp[[n_col]]
    # An arm whose n is missing but whose own 2x2 cells are both known has
    # n = events + non-events (the closed relation V7 enforces), so it is recovered
    # rather than lost. It is written back into grp so the n-weighted means and SDs
    # below use it too.
    # Only from two cells that are not negative and not both zero, the rule .check_data()
    # applies to the same derivation (audit 2026-11-06, nD-10): -5 + 45 is not an arm of 40.
    ca <- .get_col(grp, paste0("n_cases_", side)); cb <- .get_col(grp, paste0("n_controls_", side))
    cells <- ifelse(!is.na(ca) & !is.na(cb) & ca >= 0 & cb >= 0 & ca + cb > 0, ca + cb, NA_real_)
    ns <- ifelse(is.na(ns), cells, ns)
    grp[[n_col]] <- ns
    # Every arm or nothing, as for the event counts below. sum(na.rm = TRUE) counted an
    # arm whose size was not reported as an arm of ZERO participants while still adding
    # its events: n = (20, NA) with 5 + 5 events pooled to 10 / 20, and the risk ratio
    # came back as 2 although the second arm has at least 5 participants, which caps it
    # at 1.6 (audit 2026-09-23 #1).
    if (all(is.na(ns))) {
      result[[n_col]] <- NA_real_
    } else if (any(is.na(ns))) {
      result[[n_col]] <- NA_real_
      if (!n_col %in% na_warned) na_warned <- c(na_warned, n_col)
    } else {
      result[[n_col]] <- sum(ns)
    }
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
      warning(paste0("No sample sizes for weighting '", mc, "'. Using unweighted mean."))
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
      if (any(!is.na(grp[[sec]])) && !sec %in% na_warned) na_warned <- c(na_warned, sec)
      result[[sec]] <- NA_real_
    }
  }

  for (ci_col in cols_info$cis) {
    if (ci_col %in% colnames(grp)) {
      if (any(!is.na(grp[[ci_col]])) && !ci_col %in% na_warned) {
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
      # a negative count is not a count (convert_df() sets it to missing and names it):
      # summed with the other arms it disappeared into the composite cell, -5 + 5 = 0
      # (audit 2026-11-06, with nD-10); it is unknown here, so the pooled cell is NA
      # and named in the warning below
      if (any(!is.na(vals) & vals < 0)) {
        vals[!is.na(vals) & vals < 0] <- NA
        if (!cnt_col %in% na_warned) na_warned <- c(na_warned, cnt_col)
      }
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
      # Arms given as a proportion and their n (the 2x2_prop input) have no counts to
      # pool: the pooled proportion is the n-weighted mean, every arm or nothing as for
      # the counts. It used to be NA, without a warning (audit 2026-10-07).
      pv <- grp[[pc]]
      nv <- if (nc %in% colnames(grp)) grp[[nc]] else rep(NA_real_, nrow(grp))
      if (!anyNA(pv) && !anyNA(nv) && sum(nv) > 0) {
        result[[pc]] <- sum(pv * nv) / sum(nv)
      } else {
        result[[pc]] <- NA_real_
        if (any(!is.na(pv)) && !pc %in% na_warned) na_warned <- c(na_warned, pc)
      }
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
      if (any(!is.na(grp[[na_col]])) && !na_col %in% na_warned) {
        na_warned <- c(na_warned, na_col)
      }
      result[[na_col]] <- NA_real_
    }
  }

  # The pre-post correlation of the composite arm is an exact function of the arms'
  # statistics, as its SDs are (Cochrane Handbook Table 6.5.a): the pre-post covariance
  # of the pooled sample is the sum of the within-arm covariances and of the products of
  # the arms' deviations from the pooled means,
  #   Cov = [sum (n_j - 1) r_j s_pre,j s_post,j + sum n_j (m_pre,j - M_pre)(m_post,j - M_post)] / (N - 1),
  # and r = Cov / (S_pre S_post) with the Cochrane SDs. Every arm must report its n, pre
  # and post means and SDs and r; otherwise r stays NA (named in the warning). Setting
  # it to NA in every case let convert_df() assume 0.8 and say the user gave none
  # (audit 2026-11-02, G-08).
  r_col <- paste0("r_pre_post_", side)
  if (r_col %in% colnames(grp)) {
    n_j <- .get_col(grp, n_col)
    m0 <- .get_col(grp, paste0("mean_pre_", side)); m1 <- .get_col(grp, paste0("mean_", side))
    s0 <- .get_col(grp, paste0("mean_pre_sd_", side)); s1 <- .get_col(grp, paste0("mean_sd_", side))
    r_j <- suppressWarnings(as.numeric(grp[[r_col]]))
    inp <- cbind(n_j, m0, m1, s0, s1, r_j)
    if (nrow(grp) >= 2 && all(is.finite(inp)) && all(n_j >= 2) && all(abs(r_j) <= 1)) {
      N <- sum(n_j)
      M0 <- sum(n_j * m0) / N; M1 <- sum(n_j * m1) / N
      S0 <- .pool_sd_cochrane_multi(n_j, s0, m0)
      S1 <- .pool_sd_cochrane_multi(n_j, s1, m1)
      cov01 <- (sum((n_j - 1) * r_j * s0 * s1) + sum(n_j * (m0 - M0) * (m1 - M1))) / (N - 1)
      r_pooled <- cov01 / (S0 * S1)
      if (is.finite(r_pooled) && abs(r_pooled) <= 1) {
        result[[r_col]] <- r_pooled
        na_warned <- setdiff(na_warned, r_col)
      }
    }
  }

  # Comparison-level statistics describe arm 1 vs the shared arm and cannot survive
  # the pooling of the arms they were built from (see .pool_comparison_cols()).
  for (cmp_col in intersect(.pool_comparison_cols(), colnames(grp))) {
    if (any(!is.na(grp[[cmp_col]])) && !cmp_col %in% na_warned) {
      na_warned <- c(na_warned, cmp_col)
    }
    result[[cmp_col]] <- NA_real_
  }

  # Direction flags that disagree between the rows pooled (Q-P1-3 of the audit of
  # 2026-11-06, decided by the maintainer on 2026-11-07). The composite row kept the first
  # row's flag in silence, so half of the data was read in the direction the other row
  # refused. Two arms of one trial on one outcome cannot be read in two directions (the
  # Cochrane Handbook combines the groups of a multi-arm trial, sections 6.5.2.10 and
  # 23.3.4, for one outcome measured in one direction): the disagreement is a coding error
  # and which row is right cannot be told, so the pooled statistics each such flag governs
  # are set to NA, every arm or nothing as for the statistics above, and named. After the
  # quantile conversion, which has carried reverse_med into reverse_means on the converted
  # rows. Before the margins below, so that n_cases / n_controls / baseline_risk follow.
  dir_bits <- character(0)
  if (nrow(grp) >= 2) {
    labs_d <- if (!is.null(order_key) && order_key %in% colnames(grp)) grp[[order_key]] else seq_len(nrow(grp))
    dcols <- .pool_direction_cols(side)
    for (fl in intersect(names(dcols), colnames(grp))) {
      v <- .read_logical_cells(grp[[fl]]) %in% TRUE
      if (length(unique(v)) < 2L) next
      gov <- intersect(dcols[[fl]], colnames(grp))
      gov <- gov[vapply(gov, function(cc) any(!is.na(grp[[cc]])), logical(1))]
      if (!length(gov)) next
      for (cc in gov) result[[cc]] <- NA_real_
      # On the arms converted from quantiles, reverse_means holds the reverse_med the user
      # entered: the warning names that column, the one the user filled (audit 2026-11-07,
      # mA-02), not a reverse_means left blank.
      src <- rep(fl, nrow(grp))
      if (fl == "reverse_means" && !is.null(cq$from_med)) src[cq$from_med] <- "reverse_med"
      parts <- vapply(unique(src), function(s) {
        i <- which(src == s)
        paste0("'", s, "' (", paste0("row ", labs_d[i], " = ", v[i], collapse = ", "),
               if (s == "reverse_med") {
                 paste0(", read as 'reverse_means' on the ",
                        if (length(i) > 1L) "arms" else "arm", " converted from quantiles")
               } else "", ")")
      }, character(1))
      dir_bits <- c(dir_bits, paste0(paste(parts, collapse = " and "), " for ",
                                     paste(gov, collapse = ", ")))
    }
  }

  # Overall margins follow the pooled cells. They are not in .pool_cols()$counts (which
  # holds the arm-suffixed cells), so they used to keep the first row's value and the
  # pooled row then tripped V7 ("n_cases + n_controls != n_sample") on its own output.
  for (mg in c("n_cases", "n_controls")) {
    if (!mg %in% colnames(result)) next
    a <- .get_col(result, paste0(mg, "_exp"))
    b <- .get_col(result, paste0(mg, "_nexp"))
    new_val <- .margin_from_cells(a, b)
    if (is.na(new_val) && any(!is.na(grp[[mg]])) && !mg %in% na_warned) {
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
      if (is.na(new_val) && any(!is.na(grp[["baseline_risk"]])) &&
          !"baseline_risk" %in% na_warned) na_warned <- c(na_warned, "baseline_risk")
      result[["baseline_risk"]] <- new_val
    }
    if ("baseline_rate" %in% colnames(result)) {
      a <- .get_col(result, "n_cases_nexp"); b <- .get_col(result, "time_nexp")
      new_val <- ifelse(!is.na(a) & !is.na(b) & b > 0, a / b, NA_real_)
      if (is.na(new_val) && any(!is.na(grp[["baseline_rate"]])) &&
          !"baseline_rate" %in% na_warned) na_warned <- c(na_warned, "baseline_rate")
      result[["baseline_rate"]] <- new_val
    }
  }

  # A standardizer pooled across the two sides cannot be rebuilt from the pooled arm (it
  # would need each arm's own SD): it is blanked further down, and named here.
  for (psd in c("mean_sd_pooled", "ancova_mean_sd_pooled")) {
    if (psd %in% colnames(grp) && any(!is.na(grp[[psd]])) && !psd %in% na_warned) {
      na_warned <- c(na_warned, psd)
    }
  }
  if (length(na_warned) > 0) {
    warning(paste0("Study '", grp[[study_id_col]][1],
                   "': the following columns cannot be pooled and were set to NA: ",
                   paste(na_warned, collapse = ", ")))
  }
  if (length(dir_bits) > 0) {
    warning(paste0("Study '", grp[[study_id_col]][1],
                   "': the rows pooled do not give the comparison the same direction, so ",
                   "the pooled statistics read under each of these flags were set to NA: ",
                   paste(dir_bits, collapse = "; "),
                   ". Give the rows of one comparison the same direction flags."), call. = FALSE)
  }

  # shared side taken from first row; warn if values differ across arms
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

  # n_sample follows the pooled n; pooled-SD columns are no longer valid
  n_other <- if (paste0("n_", other_side) %in% colnames(result)) {
    result[[paste0("n_", other_side)]]
  } else {
    NA_real_
  }
  if ("n_sample" %in% colnames(result)) {
    if (!is.na(n_pooled) && !is.na(n_other)) {
      # only from two arms of more than zero participants (S12, kC-03)
      result[["n_sample"]] <- .total_from_arms(NA_real_, n_pooled, n_other)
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
.split_one_group <- function(grp, side, pool_side_col, study_id_col, verbose = TRUE,
                             med_to_mean = "luo", order_key = NULL) {

  other_side <- ifelse(side == "exp", "nexp", "exp")
  k <- nrow(grp)

  # The split method consumes only the first row's shared-side n / counts; if the
  # duplicated shared-arm rows disagree, the extras are silently discarded. Warn,
  # mirroring the pool method, whatever `verbose` (values are left out, QJ21).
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

  # quantile-only arms become means and SDs first, at their own (undivided) n; see
  # .convert_quantile_arms(). The shared arm's quantiles are blanked below. The note on the
  # conversion follows `verbose`, the direction taken from 'reverse_med' is always said (QJ21).
  cq <- .convert_quantile_arms(grp, med_to_mean = med_to_mean)
  grp <- cq$grp
  if (verbose && length(cq$converted)) {
    .warn_quantiles_converted(grp[[study_id_col]][1], cq$converted, "the split", med_to_mean)
  }
  labs <- if (!is.null(order_key) && order_key %in% colnames(grp)) grp[[order_key]] else seq_len(nrow(grp))
  .warn_quantile_direction(grp[[study_id_col]][1], cq, labs)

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
      # A shared arm smaller than the number of comparisons leaves some of them an arm of 0
      # participants, which is no group (Q-P2-1): its size is set to NA and named, so that no
      # total and no standard error is built from it (audit 2026-11-07b, kC-03: a shared arm of
      # 1 split in two gave n_nexp = 0 and n_sample = n_exp, with which a correlation was pooled).
      empty_rows <- which(grp[[n_col]] <= 0)
      if (length(empty_rows)) {
        grp[[n_col]][empty_rows] <- NA_real_
        labs0 <- if (!is.null(order_key) && order_key %in% colnames(grp)) grp[[order_key]] else seq_len(k)
        warning(paste0("Study '", grp[[study_id_col]][1], "': the shared arm's '", n_col,
                       "' (", n_shared, ") is smaller than the number of comparisons (", k,
                       "), so the split leaves row(s) ", paste(labs0[empty_rows], collapse = ", "),
                       " with no participant in that arm: its size was set to NA, and these ",
                       "comparisons have no total."), call. = FALSE)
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
  quantiles_dropped <- character(0)
  if (exists("n_shared", inherits = FALSE) && !is.na(n_shared) && n_shared > 0) {
    n_new <- grp[[n_col]]
    scale <- sqrt(n_shared / n_new)
    for (se_info in .pool_cols(other_side)$ses) {
      sec <- se_info$se
      if (sec %in% colnames(grp)) grp[[sec]] <- grp[[sec]] * scale
    }
    # An interval is read back by its route as SE = half-width / t(.975, df), on the df
    # the route itself uses, so preserving the SD takes the quantile ratio as well as
    # sqrt(n_old / n_new). Scaling by the square root alone left the shared arm's SD at
    # 2 * t(old) / t(new) = 1.63 instead of 2 on an n = 10 -> 5 split, d = 1.056 instead
    # of 1 and 29% excess weight on the MD (audit 2026-09-23 #2). Three df rules:
    #   "arm":   the arm-level t interval, df = n - 1 (es_from_means_ci() and the
    #            pre/post, mean-change and figure CI routes);
    #   "model": the ANCOVA adjusted-mean interval, read on the model's residual df
    #            n_exp + n_nexp - 2 - q for BOTH arms, so the non-shared arm's interval
    #            moves too (by the quantile ratio only; its own n is unchanged);
    #   "se":    a figure's SE bar, no quantile.
    .q975 <- function(df) ifelse(!is.na(df) & df >= 1, qt(.975, pmax(df, 1)), NA_real_)
    n_own <- .get_col(grp, paste0("n_", side))
    q <- .get_col(grp, "n_cov_ancova")
    q <- .q_or_na(ifelse(is.na(q), 0, q))   # convert_df()'s q = 0 default; q < 0 refused
    ratio <- list(
      arm = .q975(n_new - 1) / .q975(n_shared - 1),
      model = .q975(n_own + n_new - 2 - q) / .q975(n_own + n_shared - 2 - q),
      se = rep(1, k)
    )
    ci_pairs <- list(
      c("mean_ci_lo_", "mean_ci_up_", "mean_", "arm"),
      c("mean_pre_ci_lo_", "mean_pre_ci_up_", "mean_pre_", "arm"),
      c("mean_change_ci_lo_", "mean_change_ci_up_", "mean_change_", "arm"),
      c("plot_mean_ci_lo_", "plot_mean_ci_up_", "plot_mean_", "arm"),
      c("ancova_mean_ci_lo_", "ancova_mean_ci_up_", "ancova_mean_", "model"),
      c("plot_ancova_mean_ci_lo_", "plot_ancova_mean_ci_up_", "plot_ancova_mean_", "model"),
      c("plot_mean_se_lo_", "plot_mean_se_up_", "plot_mean_", "se"),
      c("plot_ancova_mean_se_lo_", "plot_ancova_mean_se_up_", "plot_ancova_mean_", "se")
    )
    .rescale_about_mean <- function(grp, arm, cp, s) {
      lo <- paste0(cp[1], arm); up <- paste0(cp[2], arm); mc <- paste0(cp[3], arm)
      if (!lo %in% colnames(grp) && !up %in% colnames(grp)) return(grp)
      m <- .get_col(grp, mc)
      if (lo %in% colnames(grp)) {
        grp[[lo]] <- ifelse(!is.na(m), m - (m - grp[[lo]]) * s, NA_real_)
      }
      if (up %in% colnames(grp)) {
        grp[[up]] <- ifelse(!is.na(m), m + (grp[[up]] - m) * s, NA_real_)
      }
      grp
    }
    for (cp in ci_pairs) {
      grp <- .rescale_about_mean(grp, other_side, cp, scale * ratio[[cp[4]]])
      if (cp[4] == "model") grp <- .rescale_about_mean(grp, side, cp, ratio[["model"]])
    }

    # The shared arm's OWN test statistics carry its n as well: a paired t is
    # mean_change / (sd_change / sqrt(n)), and the routes read d_z = t / sqrt(n) and a
    # p-value on n - 1 df. Kept as reported beside the divided n, a shared control's d_z
    # came back sqrt(n_old / n_new) times too large (between-group d = 0.646 where the
    # data give 0.75). Rescale them so the arm's mean change and change SD are kept,
    # exactly as its SE is: t_new = t_old * sqrt(n_new / n_old), F = t^2, and a p-value
    # through its t.
    t_ratio <- sqrt(n_new / n_shared)
    pt_col <- paste0("paired_t_", other_side)
    if (pt_col %in% colnames(grp)) grp[[pt_col]] <- grp[[pt_col]] * t_ratio
    pf_col <- paste0("paired_f_", other_side)
    if (pf_col %in% colnames(grp)) grp[[pf_col]] <- grp[[pf_col]] * t_ratio^2
    for (pc in paste0(c("paired_t_pval_", "paired_f_pval_", "mean_change_pval_"), other_side)) {
      if (!pc %in% colnames(grp)) next
      p <- grp[[pc]]
      ok <- !is.na(p) & p > 0 & p <= 1 & !is.na(n_new) & n_new >= 2 & n_shared >= 2
      t_old <- qt(p[ok] / 2, n_shared - 1, lower.tail = FALSE)
      p[ok] <- 2 * pt(t_old * t_ratio[ok], n_new[ok] - 1, lower.tail = FALSE)
      p[!is.na(p) & (is.na(n_new) | n_new < 2)] <- NA_real_   # no df left to read it on
      grp[[pc]] <- p
    }
    # A within-group d of the shared arm reported by the study is a ratio of its mean
    # change to an SD and does not contain n: it is kept. Its Hedges' g does, through
    # the correction J(n - 1) that the route divides out again, so it is rescaled to
    # keep the d behind it: g_new = g_old * J(n_new - 1) / J(n_old - 1).
    pg_col <- paste0("paired_g_", other_side)
    if (pg_col %in% colnames(grp)) {
      j_ratio <- suppressWarnings(.d_j(n_new - 1) / .d_j(n_shared - 1))
      grp[[pg_col]] <- grp[[pg_col]] * j_ratio
    }
    # The same holds for the Hedges' g between the two groups: g = J(N - 2) d, and
    # es_from_hedges_g() divides out J(n_exp + n_nexp - 2) at the divided n, so the g
    # kept as reported came back 3.8% too large at 8 against a shared 9 split in three
    # (audit 2026-11-02, G-06). Rescaled to keep the d behind it:
    # g_new = g_old * J(N_new - 2) / J(N_old - 2). A Cohen's d does not contain n and is
    # kept. A row without its own arm size has no J to divide out and is left as it is.
    if ("hedges_g" %in% colnames(grp)) {
      jg_ratio <- suppressWarnings(.d_j(n_own + n_new - 2) / .d_j(n_own + n_shared - 2))
      ok_g <- is.finite(jg_ratio)
      grp[["hedges_g"]][ok_g] <- grp[["hedges_g"]][ok_g] * jg_ratio[ok_g]
    }

    # The shared arm's quantiles themselves cannot be carried past the split: the median
    # routes estimate its SD as IQR / eta(n) and range / xi(n), and (median + range) its
    # mean with a 1/n term, so at the divided n the same quartiles describe a different
    # arm (range-based SD x 1.32 on an n = 10 -> 5 split, xi(10) / xi(5)), and no
    # rescaling of the quantiles keeps both the mean and the SD. A quantile-only arm was
    # converted to a mean and SD at the undivided n above, so the arm is kept through
    # them; the warning is left for an arm the conversion could not reach (a mean or an
    # SD without the other, or no sample size), which is lost with its quantiles.
    m_sh <- .get_col(grp, paste0("mean_", other_side))
    sd_sh <- .get_col(grp, paste0("mean_sd_", other_side))
    for (qc in paste0(c("med_", "q1_", "q3_", "min_", "max_"), other_side)) {
      if (!qc %in% colnames(grp)) next
      if (any(!is.na(grp[[qc]]) & (is.na(m_sh) | is.na(sd_sh)))) {
        quantiles_dropped <- c(quantiles_dropped, qc)
      }
      grp[[qc]] <- NA_real_
    }
  }
  if (length(quantiles_dropped)) {
    warning(paste0("Study '", grp[[study_id_col]][1],
                   "': the shared arm's median / quartiles / range (",
                   paste(quantiles_dropped, collapse = ", "),
                   ") were set to NA after the split, and could not be converted to a ",
                   "mean and SD first (the arm reports a mean or an SD without the other, ",
                   "or no sample size). The SD (and, from a range, the mean) that the ",
                   "median routes estimate from them depends on the arm's sample size, so ",
                   "read at the divided n they would no longer describe the same arm."),
            call. = FALSE)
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
  # A negative shared count is no count (audit 2026-11-07, mA-01): divided, -5 became
  # -2 / -3, the margins and the non-events (n - events = 27 / 28) were built from it, and
  # the impossible cell no longer reached the input checks of convert_df(). It is not
  # divided: set to NA, and named in a warning.
  neg_shared <- character(0)
  for (cc in c(cases_col, ctrl_col)) {
    if (!cc %in% colnames(grp)) next
    v1 <- suppressWarnings(as.numeric(grp[[cc]][1]))
    if (!is.na(v1) && v1 < 0) {
      neg_shared <- c(neg_shared, paste0("'", cc, "' = ", format(v1)))
      grp[[cc]] <- NA_real_
    }
  }
  if (length(neg_shared)) {
    warning(paste0("Study '", grp[[study_id_col]][1], "': the shared arm's ",
                   paste(neg_shared, collapse = " and "), " cannot be a count of ",
                   "participants, so it was not divided across the comparisons: it was set ",
                   "to NA, and no margin is built from it."), call. = FALSE)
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
    "chisq", "chisq_pval",
    # point estimates whose conversion reads the group sizes: a point-biserial r, an
    # eta-squared, a phi and a standardized (or SD-of-the-outcome scaled) regression
    # coefficient of a binary predictor all carry the original group proportions (d came
    # out about 6.7% too large after a split; audit 2026-10-07)
    "pt_bis_r", "etasq", "etasq_adj", "phi", "beta_std", "beta_unstd"
  )
  dropped <- character(0)
  for (cmp_col in intersect(n_dependent, colnames(grp))) {
    if (any(!is.na(grp[[cmp_col]]))) dropped <- c(dropped, cmp_col)
    grp[[cmp_col]] <- NA_real_
  }
  # The overall margins follow the divided cells, as n_sample does. Without the cells
  # they cannot be divided (they contain the shared arm's events) and are set to NA:
  # named in the warning like the other columns, as the pool method does, because an
  # odds ratio reported with its SE and margins but no cells then has no table to be
  # rebuilt from (audit 2026-11-02, G-07).
  for (mg in c("n_cases", "n_controls")) {
    if (!mg %in% colnames(grp)) next
    new_mg <- .margin_from_cells(.get_col(grp, paste0(mg, "_exp")),
                                 .get_col(grp, paste0(mg, "_nexp")))
    if (any(!is.na(grp[[mg]]) & is.na(new_mg))) dropped <- c(dropped, mg)
    grp[[mg]] <- new_mg
  }
  if (length(dropped)) {
    warning(paste0("Study '", grp[[study_id_col]][1],
                   "': the following columns depend on the shared arm's original ",
                   "sample size and were set to NA after the split: ",
                   paste(dropped, collapse = ", "),
                   ". The other point estimates are kept, with an uncertainty rebuilt ",
                   "from the divided group sizes where their method needs nothing else; ",
                   "a comparison left with none of its inputs has no effect size."),
            call. = FALSE)
  }

  if ("n_sample" %in% colnames(grp)) {
    n_exp_vals <- if ("n_exp" %in% colnames(grp)) grp[["n_exp"]] else NA_real_
    n_nexp_vals <- if ("n_nexp" %in% colnames(grp)) grp[["n_nexp"]] else NA_real_
    # only from two arms of more than zero participants (S12, kC-03)
    grp[["n_sample"]] <- .total_from_arms(rep(NA_real_, k), n_exp_vals, n_nexp_vals)
  }

  return(grp)
}
