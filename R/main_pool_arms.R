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
#'   A row with a value in this column needs a `study_id`. A study with only one such row is
#'   returned unchanged
#' @param method `"pool"` (the default) or `"split"`. The Cochrane Handbook recommends
#'   pooling. See Details
#' @param verbose If `TRUE` (the default), a warning lists the arms converted from a median
#'   and the studies with only one row to pool or split. The other warnings are always given
#' @param med_to_mean Estimator of the mean of an arm reported as a median. `"luo"` (the
#'   default) uses Luo et al. (2018), and `"wan"` uses Hozo et al. (2005) for a range and
#'   Wan et al. (2014) otherwise
#'
#'   The SD is always that of Wan et al. (2014)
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
#' - For the endpoint means, the baseline means and the mean changes, the arms can report
#'   different kinds of dispersion (an SD, an SE or a confidence interval). When every arm
#'   reports one, the SD of each arm is computed from what it reports (as in [convert_df()])
#'   and these SDs are pooled
#' - An interval that is inverted or does not contain its mean is treated as missing (as in
#'   the input checks of [convert_df()])
#' - When every arm reports its pre-post correlation with its means and SDs, the pre-post
#'   correlation of the pooled arm is computed with an exact formula
#' - A statistic is pooled only when every arm reports it. Otherwise it is set to `NA`
#' - When every arm reports only a confidence interval for a mean, the intervals are set to
#'   `NA` because they cannot be pooled
#' - Each interval is read at the level given in `ci_level`. When the rows of a study have
#'   different levels, the intervals of the shared arm are converted to 95%
#' - Paired statistics are set to `NA` because they cannot be pooled
#' - The statistics that compare two arms (`student_t`, `cohen_d`, `or`, ...) are set to
#'   `NA` because each describes one arm against the shared arm
#' - Where a direction flag (`reverse_*`) differs between the rows, the statistics it
#'   governs are set to `NA`
#' - The ordered categories (`n_cat1_exp`, ...) are added up. They are set to `NA` when an arm
#'   lacks one of them, when one is not a whole number, or when `n_cat_improved` differs between
#'   the rows
#' - Each value of the shared arm is taken from the first row that reports it
#'
#' ## Splitting the shared arm (`method = "split"`)
#'
#' The sample size, the 2x2 counts, the ordered categories and the person-time of the shared
#' arm are divided equally between the comparisons (Cochrane Handbook, section 23.3.4).
#' Splitting is simpler than pooling but slightly conservative.
#'
#' - When a value of the shared arm is left empty on a row, it is not filled in from another
#'   row of the study and is listed in a warning
#' - The shared arm keeps its mean and its SD. Its SEs, confidence intervals and paired
#'   statistics are rescaled to its new sample size
#' - Test statistics, p-values and the SEs of a contrast depend on the original sample
#'   size. They are set to `NA`
#' - The point estimates converted with the group sizes (`pt_bis_r`, `etasq`, `phi`,
#'   `beta_std`, ...) are set to `NA` too
#' - The other point estimates (`cohen_d`, `md`, `or`, ...) are kept. [convert_df()]
#'   rebuilds their uncertainty from the divided sample sizes
#' - A Hedges' g (`hedges_g`, `hedges_g_change`) is rescaled to keep the Cohen's d behind
#'   it, because its correction for small samples depends on the sample size
#' - The F or t of a covariate (`cov_ancova_f`, `cov_ancova_t`) is rescaled to keep the
#'   correlation it gives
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
#' When the median, the quartiles and the range of an arm all have one value, the arm has
#' no spread and is given an SD of 0
#'
#' ## Group sizes taken from the total
#'
#' With either method, a group size left blank on a row that gives `n_sample` and the other
#' group size is taken as `n_sample` minus that size. This is done only in a study with
#' several rows to pool or split.
#'
#' It is not done when the study shows that `n_sample` is the total of a trial with more than
#' two arms (for example a row that gives both group sizes beside an `n_sample` that is not
#' their sum). Each size left blank is listed in a warning (with the reason)
#'
#' ## Rows marked in `discard`
#'
#' The function excludes these rows from the pooling and from the split. It returns them
#' unchanged, and [convert_df()] then removes them.
#'
#' Their group sizes still count when the function checks whether `n_sample` is the total of
#' the trial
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
                      method = "pool",
                      verbose = TRUE,
                      med_to_mean = "luo") {

  # Checked under their own names, case and surrounding spaces folded and a factor read by
  # its label, as the options of convert_df() (broad audit of 59f8bb0, hX-03 / hX-04):
  # match.arg() refused 'Pool' without naming the argument, and verbose = 'yes' stopped on an
  # internal error of R.
  method <- .validate_choice_argument(method, "method", c("pool", "split"))
  verbose <- .validate_flag_argument(verbose, "verbose")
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

  # A study with one row to pool or split (the rows marked in 'discard' set aside) is returned as
  # entered, before any reading below (Q-N4-2 of the fourth correction round of the broad audit,
  # decided by the maintainer on 2026-11-25, answer B): its warning says it passes through
  # unchanged, so a size of 0 or fewer, an SD or SE of 0 or less, an infinite value... reach
  # convert_df() as typed, and its input checks name the cell (and keep it under correct_inputs =
  # FALSE). pool_arms() read them as missing there and named them itself, and convert_df() then saw
  # NA. They join the other studies, unread, where the one-row warning is given.
  sid_multi <- as.character(x_multi[[study_id]])
  one_row <- !(sid_multi %in% sid_multi[duplicated(sid_multi)])
  x_single <- x_multi[one_row, , drop = FALSE]
  x_multi <- x_multi[!one_row, , drop = FALSE]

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
  bad_cells <- list()
  for (nc in intersect(c("n_exp", "n_nexp", "n_sample"), colnames(x_multi))) {
    v <- x_multi[[nc]]
    if (!is.numeric(v)) next
    b <- which(!is.na(v) & (v <= 0 | !is.finite(v)))
    if (!length(b)) next
    bad_n <- c(bad_n, paste0("'", nc, "' = ", as.character(v[b]), " (row ",
                             x_multi[[order_key]][b], ")"))
    bad_cells <- c(bad_cells, lapply(b, function(i) list(col = nc, i = i)))
    x_multi[[nc]][b] <- NA_real_
  }
  # A group size a row leaves missing is read as its n_sample minus the other group, before the
  # pooling or the split read the sizes (fB-04 of the verification of the QH answers), within the
  # limits of .pool_complete_arms() (eE-01, eE-02, eE-04 of the verification of the third round):
  # a size it does not read is named, and so is a group of fewer than 2 that the pooling counts
  # (Q-M4-2 under pool).
  # The rows marked in 'discard' are not pooled or split, but their group sizes still show whether
  # n_sample is the total of the trial (dE-04 of the verification of the fourth round, decided by the
  # maintainer on 2026-11-26: a four-arm trial whose discarded comparison gives 30 and 40 beside a
  # total of 115 let the two comparisons kept read their arm as 115 - 40 = 75, g 0.823 for 0.856, SE
  # -19%, in silence, where the same sheet without the mark read nothing and named it).
  labs_multi <- x_multi[[order_key]]
  x_marked <- x[set_aside, , drop = FALSE]
  comp <- .pool_complete_arms(x_multi, study_id, pool_side, method, labs = labs_multi,
                              marked = x_marked, marked_labs = x_marked[[order_key]])
  .warn_completion_refused(comp, x_multi, method, study_id, pool_side, labs_multi)
  if (method == "pool") .warn_completed_small(comp, x_multi, study_id, labs_multi)
  x_multi <- comp$x
  # the cells read from n_sample, and those it was not read into, as "<row>\r<column>", for the
  # warnings of the split on the shared arm (eE-01)
  derived <- unlist(lapply(names(comp$filled), function(cc) {
    paste0(labs_multi[comp$filled[[cc]]], "\r", rep(cc, sum(comp$filled[[cc]])))
  }))
  not_read <- paste0(labs_multi[comp$refused$i], "\r", comp$refused$col)
  # the person-time, SDs, SEs, error bars, proportions and infinite values that convert_df()
  # reads as missing, on the same rows (jC-07, and hC-04 for an SD, an SE or a bar of zero),
  # read before the warning on the sizes, whose sentences read the 2x2 cells that are left
  uv <- .pool_unreadable_values(x_multi, x_multi[[order_key]], method, x_multi[[pool_side]])
  x_multi <- uv$x
  if (length(bad_n)) {
    warning(paste0("Sample sizes of 0 or fewer participants on the rows to ",
                   if (method == "pool") "pool" else "split", ": ", paste(bad_n, collapse = ", "),
                   ". A group of 0 or fewer participants is not a group, so these sizes were ",
                   "read as missing, as convert_df() reads them, and no total is built from them. ",
                   .bad_size_roles(x_multi, bad_cells, method, study_id, pool_side, order_key,
                                   comp$filled),
                   "Correct the sizes."), call. = FALSE)
  }
  if (length(uv$bits)) {
    warning(paste0("Values that convert_df() reads as missing on the rows to ",
                   if (method == "pool") "pool" else "split", ": ", paste(uv$bits, collapse = ", "),
                   ". A person-time of 0 or less, an SD or SE of 0 or less, an error bar of zero ",
                   "or negative width, ",
                   if (method == "pool") "a confidence interval inverted or that does not contain its mean, ",
                   "a proportion outside 0 to 1 and an infinite value are not data, ",
                   "so these values were read as missing: ",
                   # what each method does with them (gE-06, jC-07): the pooled row reads the
                   # shared arm on a row of the study that gives it (hC-05), the split reads each
                   # row as entered (Q-L2-2 of 2026-11-21)
                   if (method == "pool") {
                     paste0("an arm of the side with several arms is pooled as an arm that does ",
                            "not report them, and the shared arm takes them from a row of the ",
                            "study that gives them.")
                   } else {
                     paste0("each row is split as entered, without them, since the split takes ",
                            "no value of the shared arm from another row.")
                   },
                   " Correct the values."), call. = FALSE)
  }
  # the cells read as missing above, which the warning on the cells a row of a split leaves
  # empty does not name again
  blanked <- c(vapply(bad_cells, function(cl) paste0(x_multi[[order_key]][cl$i], "\r", cl$col),
                      character(1)), uv$keys)

  # the studies with one row, unread (Q-N4-2), with the columns the readings may have added
  if (nrow(x_single)) {
    for (col in setdiff(colnames(x_multi), colnames(x_single))) x_single[[col]] <- rep(NA, nrow(x_single))
    for (col in setdiff(colnames(x_single), colnames(x_multi))) x_multi[[col]] <- rep(NA, nrow(x_multi))
    x_multi <- rbind(x_multi, x_single[, colnames(x_multi), drop = FALSE])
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
      # the readings of the shared arm by the marked rows of the study (bE-01), except in a study whose
      # rows show the total of the trial, where a row kept in their place reads nothing either
      st <- as.character(grp[[study_id]][1])
      mrd <- comp$marked_reads
      mrd <- mrd[mrd$study == st & !(mrd$study %in% comp$proof$study), , drop = FALSE]
      .split_one_group(grp, side = side, pool_side_col = pool_side,
                        study_id_col = study_id, verbose = verbose,
                        med_to_mean = med_to_mean, order_key = order_key, blanked = blanked,
                        derived = derived, not_read = not_read, marked_reads = mrd)
    })
  }

  # Each study returns its rows as it would alone, so the groups are bound on the union of their
  # columns (dE-01 of the verification of the fourth round): the conversion of the quantiles adds the
  # mean and SD columns to the studies it converts only, and pool_arms() stopped on an internal error of
  # R ("numbers of columns of arguments do not match") when such a study sat beside a study with one
  # row, a study left with one row by 'discard', or a study of another family (2x2 counts).
  proc_cols <- unique(unlist(lapply(processed, colnames)))
  processed <- lapply(processed, function(g) {
    for (col in setdiff(proc_cols, colnames(g))) g[[col]] <- rep(NA, nrow(g))
    g[, proc_cols, drop = FALSE]
  })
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
      list(mean = paste0("ancova_mean_pre_", s),  n = paste0("n_", s)),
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
           n = paste0("n_", s)),
      # (an adjusted baseline has no SD column)
      list(se = paste0("ancova_mean_pre_se_", s),
           sd = paste0("ancova_mean_pre_sd_", s),
           n = paste0("n_", s))
    ),

    cis = c(
      paste0("mean_ci_lo_", s), paste0("mean_ci_up_", s),
      paste0("mean_pre_ci_lo_", s), paste0("mean_pre_ci_up_", s),
      paste0("mean_change_ci_lo_", s), paste0("mean_change_ci_up_", s),
      paste0("ancova_mean_ci_lo_", s), paste0("ancova_mean_ci_up_", s),
      paste0("ancova_mean_pre_ci_lo_", s), paste0("ancova_mean_pre_ci_up_", s),
      paste0("plot_mean_ci_lo_", s), paste0("plot_mean_ci_up_", s),
      paste0("plot_ancova_mean_ci_lo_", s), paste0("plot_ancova_mean_ci_up_", s)
    ),

    counts = c(
      paste0("n_cases_", s),
      paste0("n_controls_", s),
      .ordinal_cols(s)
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
    "user_es_adj", "user_se_adj", "user_ci_lo_adj", "user_ci_up_adj", "user_pval_adj",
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
    # the t or F that compares the changes of the two groups
    "student_t_change", "student_t_change_pval", "anova_f_change", "anova_f_change_pval", "etasq_change",
    # the difference of the mean changes of the two groups, and a d or g of their changes
    "md_change", "md_change_se", "md_change_ci_lo", "md_change_ci_up", "md_change_pval",
    "cohen_d_change", "hedges_g_change",
    # the difference of the two groups in slope
    "slope_md", "slope_md_se", "slope_md_ci_lo", "slope_md_ci_up", "slope_md_t", "slope_md_pval",
    # the statistics of a Mann-Whitney test of the two groups
    "mann_whitney_z", "mann_whitney_u", "mann_whitney_pval", "mann_whitney_z_change",
    "mann_whitney_u_change", "mann_whitney_pval_change",
    # ANCOVA
    "ancova_t", "ancova_f", "ancova_t_pval", "ancova_f_pval",
    "ancova_md", "ancova_md_sd", "ancova_md_se", "ancova_md_ci_lo", "ancova_md_ci_up",
    "ancova_md_pval", "cov_ancova_f", "cov_ancova_t",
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
    reverse_ancova_means = c(fix(arm("ancova_mean_")), fix(arm("ancova_mean_pre_"))),
    reverse_plot_means = fix(plot("plot_mean_")),
    reverse_plot_ancova_means = fix(plot("plot_ancova_mean_")),
    reverse_2x2 = paste0(c("n_cases_", "n_controls_"), s),
    reverse_ordinal = .ordinal_cols(s),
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
           "n_cov_ancova", "cov_ancova_f", "cov_ancova_t", "hedges_g", "hedges_g_change",
           "n_cat_improved", "ci_level"))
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
.pool_unreadable_values <- function(x, labs, method = "split", side = NULL) {
  # (nor the level of the intervals: an infinite one is no level, convert_df() names it)
  cols <- intersect(setdiff(.pool_numeric_names(), c("n_exp", "n_nexp", "n_sample", "ci_level")), colnames(x))
  pos <- .positive_columns()
  spread <- .pool_spread_cols()
  bits <- character(0)
  keys <- character(0)   # "<row>\r<column>" of each cell read as missing
  for (cc in cols) {
    v <- x[[cc]]
    if (!is.numeric(v)) next
    bad <- !is.na(v) & !is.finite(v)
    if (grepl("^time_", cc)) bad <- bad | (!is.na(v) & v <= 0)
    if (cc %in% pos && !grepl("^n_(cases|controls)", cc)) bad <- bad | (!is.na(v) & v < 0)
    # An SD or SE of exactly 0 too (hC-04 of the broad audit of 59f8bb0): convert_df() reads
    # it as missing on every SD and SE column ("Zero SD"), while the Cochrane pooling took
    # the arm as a group without spread (an arm of SD 0 beside one of SD 3.5 gave a composite
    # SD of 2.77 and a g of 1.04, which nothing named any more)
    # Except an endpoint SD of 0 beside quantiles of the same arm on the same row that all have
    # one value, a group without spread that convert_df() keeps (Q-L2-1 of 2026-11-21,
    # .pool_flat_arm()); beside equal quartiles and a wider range it is read as missing like any
    # other, and an arm left with neither a mean nor an SD is converted by its five numbers below
    # (fB-01 of the verification of the QH answers)
    zero <- !is.na(v) & v == 0
    if (cc %in% c("mean_sd_exp", "mean_sd_nexp")) zero <- zero & !.pool_flat_arm(x, sub("^mean_sd_", "", cc))
    if (cc %in% spread) bad <- bad | zero
    if (grepl("^prop_cases_", cc)) bad <- bad | (!is.na(v) & (v < 0 | v > 1))
    b <- which(bad)
    if (!length(b)) next
    bits <- c(bits, paste0("'", cc, "' = ", as.character(v[b]), " (row ", labs[b], ")"))
    keys <- c(keys, paste0(labs[b], "\r", cc))
    x[[cc]][b] <- NA_real_
  }
  # An error bar that gives its arm no spread, which convert_df() reads as missing (a zero or
  # negative SE or SD, .bar_half_width()), while the pooling read its SD off one end and the
  # mean: two equal ends (hC-04, named whatever the plotted mean, as convert_df() names them),
  # and, beside the plotted mean, one end equal to it with the other end blank or two ends the
  # wrong way round (gE-01 of the verification of the broad audit: an upper end equal to the
  # mean, the lower end blank, was pooled as an arm of SD 0, g 1.0436 where that arm alone gives
  # none).
  for (pr in .pool_bar_pairs()) {
    if (!any(c(pr[1], pr[2]) %in% colnames(x))) next
    lo <- .get_col(x, pr[1]); up <- .get_col(x, pr[2]); m <- .get_col(x, pr[3])
    if (!all(vapply(list(lo, up, m), function(v) is.numeric(v) || all(is.na(v)), logical(1)))) next
    lo <- as.numeric(lo); up <- as.numeric(up); m <- as.numeric(m)
    eq <- is.finite(lo) & is.finite(up) & lo == up
    h <- .bar_half_width(m, lo, up)
    flat <- !eq & is.finite(h) & h <= 0
    for (i in which(eq)) {
      bits <- c(bits, paste0("'", pr[1], "' = '", pr[2], "' = ", as.character(lo[i]), " (row ",
                             labs[i], ")"))
    }
    for (i in which(flat)) {
      ends <- c(if (!is.na(lo[i])) paste0("'", pr[1], "' = ", as.character(lo[i])),
                if (!is.na(up[i])) paste0("'", pr[2], "' = ", as.character(up[i])))
      bits <- c(bits, paste0(paste(ends, collapse = " and "), " beside '", pr[3], "' = ",
                             as.character(m[i]), ", a ", if (length(ends) > 1L) "mean " else "",
                             "half-width of ", format(signif(h[i], 6)), " (row ", labs[i], ")"))
    }
    for (cc in intersect(c(pr[1], pr[2]), colnames(x))) {
      keys <- c(keys, paste0(labs[which(eq | flat)], "\r", cc))
      x[[cc]][eq | flat] <- NA_real_
    }
  }
  # The confidence interval of a mean on the side whose arms are pooled (endpoint means, baseline
  # means, mean changes) that the input checks of convert_df() refuse: inverted (V2) or excluding
  # its mean (V3), beyond the rounding of its values, by the predicates V2 and V3 read
  # (.ci_inverted_beyond_rounding(), .ci_value_outside_beyond_rounding(), R/internal_flags.R).
  # When the arms report different kinds of dispersion the pooling reads an arm's interval as its
  # SD (.pool_mixed_sd(), bF-06), on its width (.ci_width() takes the absolute value), so such an
  # interval gave a composite SD and an estimate that nothing named, where the same arm unpooled
  # gives none under correct_inputs = TRUE and an [INVALID] under FALSE (aE-01 of the verification
  # of the seventh correction round of the broad audit). It is read as missing and named. The
  # pooling only: the split passes each row on as entered and the shared arm keeps its values
  # (.shared_value()), and convert_df() checks them. The mean is kept, as the interval alone is
  # read here; an arm with no other dispersion then has none, and the pooled SD is NA (every arm
  # or nothing).
  if (identical(method, "pool") && length(side) == nrow(x)) {
    for (s in c("exp", "nexp")) {
      on_side <- as.character(side) %in% s
      if (!any(on_side)) next
      for (stem in c("mean_", "mean_pre_", "mean_change_")) {
        vc <- paste0(stem, s); lc <- paste0(stem, "ci_lo_", s); uc <- paste0(stem, "ci_up_", s)
        if (!all(c(vc, lc, uc) %in% colnames(x))) next
        v <- x[[vc]]; lo <- x[[lc]]; up <- x[[uc]]
        if (!all(vapply(list(v, lo, up), function(z) is.numeric(z) || all(is.na(z)), logical(1)))) next
        v <- as.numeric(v); lo <- as.numeric(lo); up <- as.numeric(up)
        inv <- on_side & .ci_inverted_beyond_rounding(v, lo, up)
        outs <- on_side & !inv & .ci_value_outside_beyond_rounding(v, lo, up)
        for (i in which(inv)) {
          bits <- c(bits, paste0("'", lc, "' = ", as.character(lo[i]), " above '", uc, "' = ",
                                 as.character(up[i]), ", an inverted interval (row ", labs[i], ")"))
        }
        for (i in which(outs)) {
          bits <- c(bits, paste0("'", lc, "' = ", as.character(lo[i]), " and '", uc, "' = ",
                                 as.character(up[i]), ", an interval that does not contain '", vc,
                                 "' = ", as.character(v[i]), " (row ", labs[i], ")"))
        }
        bad <- inv | outs
        if (!any(bad)) next
        keys <- c(keys, paste0(labs[which(bad)], "\r", lc), paste0(labs[which(bad)], "\r", uc))
        x[[lc]][bad] <- NA_real_
        x[[uc]][bad] <- NA_real_
      }
    }
  }
  list(x = x, bits = bits, keys = keys)
}

# The spread an error bar gives its arm is read as convert_df() reads it, by the one reading of a
# plotted bar, .bar_half_width() (R/internal_guards.R). The pooling read the upper half-width alone,
# the lower one only when the upper end was blank (gE-02 of the verification of the broad audit:
# the bar 9 / 12 / 14 was an SD of 2 for the pooling and of 2.5 for convert_df(), so the
# composite SD was 3.0691 for 3.2235 and g 0.9863 for 0.9580).

# The SD and SE columns pool_arms() pools on either side (the families of .pool_cols()): the
# columns on which a value of 0 is read as missing, as convert_df() reads it.
# tests/testthat/test-audit-2026-11-16-k5.R checks that convert_df() names a 0 on each of them.
.pool_spread_cols <- function() {
  unique(unlist(lapply(c("exp", "nexp"), function(s) {
    cc <- .pool_cols(s)
    c(vapply(cc$sds, function(e) e$sd, character(1)),
      vapply(cc$ses, function(e) e$se, character(1)),
      vapply(cc$ancova_sds, function(e) e$sd, character(1)))
  })))
}

# The two ends and the plotted mean of each error bar pool_arms() reads (the plot_sds and
# plot_ses families of .pool_cols()), on either side: c(lower end, upper end, plotted mean).
.pool_bar_pairs <- function() {
  unlist(lapply(c("exp", "nexp"), function(s) {
    cc <- .pool_cols(s)
    lapply(c(cc$plot_sds, cc$plot_ses), function(e) c(e$lo, e$up, e$mean))
  }), recursive = FALSE)
}

# The value of the shared arm in a column for the pooled row: that of the first row that gives
# one (hC-05 of the broad audit of 59f8bb0). The pooled row describes the shared arm once, so a
# cell left blank on the first row, or read as missing above, does not leave it unknown when
# another row gives it. The split does not use it since Q-L2-2 of 2026-11-21: each of its rows
# is read as entered (its first version read the first row only, so it divided the events of
# the shared arm and left its person-time whole on the row that gave it, IRR 4.5 for 2.25; the
# rule of hC-05 then read every row on the row that gives the value, which the maintainer
# withdrew so that users enter the shared arm on every row).
.shared_value <- function(v) {
  given <- which(!is.na(v))
  if (length(given)) v[given[1]] else v[1]
}

# What the pooling or the split does with each group size of 0 or fewer read as missing in
# pool_arms() (gE-06 of the verification of the broad audit: the warning said that a shared arm
# without a size is not divided, while the split then read the shared size on a row of the study
# that gives it, hC-05). The pooled row takes a size of the shared arm from the first row of its
# study that gives a valid one, the row .shared_value() reads, or has none; the split reads each
# row as entered (Q-L2-2 of 2026-11-21), so a row whose shared size was read as missing is not
# divided; the arm of a row on the side with several arms is pooled, or split, without its size;
# a total is rebuilt from the two group sizes. `cells` lists the column and the row (in `x`) of
# each size read as missing, `x` holds the rows to pool or split after that reading. Returns the
# sentences, followed by a space.
# Each sentence reads what the row then gives (fB-05 of the verification of the QH answers: the
# sentences said that an arm of the side with several arms is pooled without its size, or keeps
# no size under the split, while the pooling takes its size from its two 2x2 cells, nD-10, and
# convert_df() derives it from them on the row the split returns; the sentences on the shared arm
# said the same of an arm whose 2x2 cells give its size, which the split divides and the pooled
# row takes from the rows that give them). A size read from n_sample (fB-04, `filled`: per size
# column, the rows .pool_complete_arms() completed), the size two 2x2 cells give
# (.pool_cells_n()), the size another row gives (the pooling only), or none.
.bad_size_roles <- function(x, cells, method, study_id, pool_side, order_key, filled = list()) {
  sid <- as.character(x[[study_id]])
  ps <- as.character(x[[pool_side]])
  labs <- x[[order_key]]
  from <- character(0)
  none <- character(0)
  shared_cells <- character(0)
  pooled_cells_n <- numeric(0)
  own_cells <- character(0)
  completed <- character(0)
  own <- FALSE
  total <- FALSE
  # a study with one row to pool or split never reaches here: it is returned as entered, before the
  # sizes are read (Q-N4-2), so its sentence of eE-02 is gone
  for (cl in cells) {
    i <- cl$i
    nc <- cl$col
    if (nc == "n_sample") {
      total <- TRUE
      next
    }
    s <- sub("^n_", "", nc)
    if (isTRUE(filled[[nc]][i])) {
      completed <- c(completed, paste0("'", nc, "' = ", as.character(x[[nc]][i]), " on row ", labs[i]))
      next
    }
    cn <- .pool_cells_n(x[i, , drop = FALSE], s)
    if (s == ps[i]) {
      if (!is.na(cn)) {
        own_cells <- c(own_cells, paste0("row ", labs[i], " (", as.character(cn), ")"))
      } else own <- TRUE
    } else if (method == "split") {
      if (!is.na(cn)) {
        shared_cells <- c(shared_cells, paste0("'", nc, "' of row ", labs[i]))
      } else none <- c(none, paste0("'", nc, "' of row ", labs[i]))
    } else {
      same <- which(sid == sid[i] & !is.na(x[[nc]]))
      # a size entered named before a size read from n_sample (eE-01)
      same <- same[order(filled[[nc]][same] %in% TRUE)]
      if (length(same)) {
        from <- c(from, paste0("'", nc, "' = ", as.character(x[[nc]][same[1]]), " of row ",
                               labs[same[1]],
                               if (isTRUE(filled[[nc]][same[1]])) ", read from its 'n_sample'" else "",
                               " for row ", labs[i]))
      } else {
        # the 2x2 cells of the pooled row, each the first value a row of the study gives (the
        # reading of the shared arm by the pooling, .shared_value())
        in_st <- which(sid == sid[i])
        pc <- data.frame(a = .shared_value(.get_col(x, paste0("n_cases_", s))[in_st]),
                         b = .shared_value(.get_col(x, paste0("n_controls_", s))[in_st]))
        names(pc) <- paste0(c("n_cases_", "n_controls_"), s)
        cnp <- .pool_cells_n(pc, s)
        if (!is.na(cnp)) {
          shared_cells <- c(shared_cells, paste0("'", nc, "' of row ", labs[i]))
          pooled_cells_n <- c(pooled_cells_n, cnp)
        } else none <- c(none, paste0("'", nc, "' of row ", labs[i]))
      }
    }
  }
  out <- character(0)
  if (length(completed)) {
    # pool_arms()'s own reading: the sentence no longer says that convert_df() reads the row so,
    # because the routes of the means, medians, pre/post means and changes do not (eE-03)
    out <- c(out, paste0("The size of ", if (length(completed) > 1L) "these groups" else "this group",
                         " is read as 'n_sample' minus the size of the other group (",
                         paste(completed, collapse = ", "), ")."))
  }
  if (length(from)) {
    out <- c(out, paste0("The shared arm takes the size another row of its study gives (",
                         paste(from, collapse = ", "), ")."))
  }
  if (length(shared_cells)) {
    out <- c(out, if (method == "split") {
      paste0("The split reads each row as entered and takes no size from another row, so the ",
             "shared arm has no size of its own on ", if (length(shared_cells) > 1L) "these rows" else "this row",
             " (", paste(shared_cells, collapse = ", "), "), and convert_df() takes its size from ",
             "the 2x2 cells that the split divides.")
    } else {
      paste0("No other row of the study gives a size of the shared arm for ",
             paste(shared_cells, collapse = ", "), ", so convert_df() takes the size of that arm ",
             "from the 2x2 cells of the pooled row (",
             paste(as.character(unique(pooled_cells_n)), collapse = ", "), ").")
    })
  }
  if (length(none)) {
    out <- c(out, if (method == "split") {
      paste0("The split reads each row as entered and takes no size from another row, so the ",
             "shared arm keeps no size on ", if (length(none) > 1L) "these rows" else "this row",
             " (", paste(none, collapse = ", "), ").")
    } else {
      paste0("No other row of the study gives a size of the shared arm for ",
             paste(none, collapse = ", "), ", so that arm has none.")
    })
  }
  if (length(own_cells)) {
    out <- c(out, if (method == "pool") {
      paste0("On the side with several arms, the arm of ", paste(own_cells, collapse = ", "),
             " is pooled with the size its two 2x2 cells give.")
    } else {
      paste0("On the side with several arms, convert_df() takes the size of the arm of ",
             paste(own_cells, collapse = ", "), " from its two 2x2 cells.")
    })
  }
  if (own) {
    out <- c(out, if (method == "pool") {
      "An arm of the side with several arms is pooled as an arm that does not report its size."
    } else "On the side with several arms, the arm of that row keeps no size.")
  }
  if (total) out <- c(out, "A total is rebuilt from the two group sizes where both are known.")
  if (!length(out)) return("")
  paste0(paste(out, collapse = " "), " ")
}

# The size the two 2x2 cells of arm `s` give on each row of `x`: n_cases_<s> + n_controls_<s> when
# both are finite, not negative and not both 0, NA otherwise. The rule .check_data() applies to
# the same derivation (nD-10 of the audit of 2026-11-06), read by the pooling (an arm whose size is
# missing), by the reading of a group size from n_sample (.pool_complete_arms()) and by the warning
# on sizes of 0 or fewer (.bad_size_roles()), so that the three cannot disagree.
.pool_cells_n <- function(x, s) {
  a <- suppressWarnings(as.numeric(.get_col(x, paste0("n_cases_", s))))
  b <- suppressWarnings(as.numeric(.get_col(x, paste0("n_controls_", s))))
  ifelse(is.finite(a) & is.finite(b) & a >= 0 & b >= 0 & a + b > 0, a + b, NA_real_)
}

# A group size a row of a study leaves missing (blank, or read as missing above), on a row that
# gives n_sample and the size of the other group, is n_sample minus that size when the difference is
# above 0 (.fill_arms(), called here: one known group and n_sample give the other). Before the
# pooling and the split, which read the size of each group: the split rebuilt n_sample from the two
# group sizes, so a row giving n_sample and one group lost the other one, its total and its
# estimate, with no warning (fB-04 of the verification of the QH answers: n_nexp 40 shared,
# n_sample 60 / 65 and cohen_d 0.5 / 0.3 gave g NA / NA where the rows give 0.490055 / 0.294732
# once the shared arm is divided), and the pooling lost the size of the shared arm the same way. A
# size the 2x2 cells of its arm give is not read from n_sample, and the other group can be given by
# its cells: .check_data() derives a size from the cells before any route reads n_sample.
# This is pool_arms()'s own reading, not convert_df()'s: on a row left as entered, the routes of
# convert_df() that call .fill_arms() (Cohen's d, the correlations, the regressions, the odds and
# risk ratios, an md with its SE) read n_sample this way, and those of the means and SDs, the
# medians, the pre/post means and the changes do not (eE-03 of the verification of the third
# round: the page and the warning claimed that convert_df() reads every such row).
# Four limits (eE-01, eE-02, eE-04 of that verification; eE-04 decided by the maintainer on
# 2026-11-24, "oui sous condition"):
# - only in a study with two rows or more to pool or split: a study with one such row is passed
#   through unchanged, as its warning says (eE-02: n_nexp 30 was added to a row said unchanged;
#   since Q-N4-2 such a study is set aside before this function is called, and the test stays);
# - not in a study where a row gives both group sizes (entered or by their cells) beside an
#   n_sample that is not their sum: n_sample is then the total of the trial (V15 calls it often
#   legitimate in a multi-arm trial), and n_sample minus the other group is the size of two arms
#   (eE-04: arms 20 / 25 / shared 40, n_sample 85 on each row, n_exp left blank on row 2, read 45,
#   g 0.9087 for 0.8558, with no warning, where the round before named n_exp);
# - a size of the shared arm read from n_sample is not used when a row of the study enters a size
#   of that arm that differs from it, because a size entered outranks one derived (eE-01: 65 read
#   on row 1 replaced the 40 entered on row 2 under pool, and the pooled control was 65 or 40
#   depending on the order of the rows);
# - under the pooling, not either when two rows read different sizes of the shared arm with
#   nothing entered, since the pooled row describes one shared arm and taking the first would
#   depend on the order of the rows (the recommendation adopted with eE-04). The split divides each
#   row's own size, so two rows may read different ones, as two rows may enter different ones. A row
#   marked in 'discard' that reads the shared arm counts among these rows (bE-01 of the verification
#   of the sixth round, decided by the maintainer on 2026-11-27, answer A), and the split names its
#   reading beside the readings of the rows kept when they differ.
# The evidence that n_sample is the total of the trial is read on every row of the study (the
# maintainer's answers to dE-02 and dE-04 of the verification of the fourth round, 2026-11-26): a row
# that gives both group sizes beside an n_sample that is not their sum (eE-04), the rows marked in
# 'discard' (`marked`, not pooled or split but read here for their sizes, a size given and the
# 'n_sample' beside it; dE-04), and a size of the shared arm read from n_sample that differs from a
# size of that arm the study gives (eE-01's refusal), which shows that this n_sample is not the total
# of that comparison: the study then reads no other size from n_sample either (dE-02: arms 20 / 25,
# control 40 entered on row 2, n_sample 85 on both rows; 85 - 20 = 65 was refused for the control of
# row 1, and row 2's arm was still read as 85 - 40 = 45, g 0.9087 for 0.8558, with no warning naming
# it). Like the eE-04 limit, the refusal holds for the whole study, so the result does not depend on
# the order of the rows. A size a marked row gives counts as a size the study gives in eE-01's test
# too (the evidence of the trial, as its two sizes in eE-04's).
# A marked row is read on both sides of eE-01's test, as a row kept would be (cE-01 of the
# verification of the fifth round): a marked row that gives n_sample and the size of its own arm,
# the shared arm blank on it, reads the shared arm as n_sample minus its arm (the reading of the rows
# kept, `reads()` below, never written on the marked row), and when that size differs from a size of
# the shared arm the study gives, the study reads no size from n_sample. The four-arm trial of dE-04
# whose marked comparison gave its arm 30 and the trial's total 115 but left the control blank: 115 -
# 30 = 85 contradicted the control 40 the rows kept enter, and those rows still read their arm as 115
# - 40 = 75, g 0.823 for 0.856, SE -19%, in silence, where the same sheet without the mark read
# nothing and named it.
# Returns the rows; per size column, the rows completed (`filled`); the sizes not read (`refused`:
# the row in `x`, the column, the value n_sample would give and the cause, "trial_total",
# "entered" or "disagree"); for each study whose rows show the total of the trial, the evidence the
# warning quotes (`proof`: the study, its kind, "both" for a row kept, "marked" for a row marked in
# 'discard', "entered" for a refusal of eE-01 on a row kept, "marked_read" for a marked row whose
# reading of the shared arm contradicts it (cE-01), and for "both", "marked" and "marked_read" the
# row's label in `labs` or `marked_labs`, its sizes and its n_sample); the rows that give each size,
# kept or marked, and whether by the column or by the 2x2 cells (`givers`); the sizes given
# (`given`, entered or by the cells, on the rows of `x`) and n_sample (`ns`) the messages quote; and
# the readings of the shared arm by the marked rows of a study whose rows give no size of that arm
# (`marked_reads`: the study, the size column, the row's label in `marked_labs` and the size), which
# the pooling's "disagree" rule reads and the split's warning on a shared size that differs names
# (bE-01 of the verification of the sixth round).
.pool_complete_arms <- function(x, study_id, pool_side, method, labs = seq_len(nrow(x)),
                                marked = NULL, marked_labs = NULL) {
  kept <- .pool_sizes_given(x)
  ns <- kept$ns
  given <- kept[c("exp", "nexp")]
  sid <- as.character(x[[study_id]])
  ps <- as.character(x[[pool_side]])
  several <- sid %in% sid[duplicated(sid)]
  if (is.null(marked)) marked <- x[0, , drop = FALSE]
  if (is.null(marked_labs)) marked_labs <- seq_len(nrow(marked))
  ev <- .pool_sizes_given(marked)
  ev_sid <- as.character(marked[[study_id]])
  ev_ps <- as.character(marked[[pool_side]])
  # the marked rows of the studies read here only
  ev_in <- ev_sid %in% sid[several]
  both_off <- function(g) {
    !is.na(g$exp) & !is.na(g$nexp) & !is.na(g$ns) & abs(g$exp + g$nexp - g$ns) > 1e-9
  }
  other_total <- both_off(kept)
  ev_total <- both_off(ev) & ev_in
  total_st <- unique(c(sid[other_total & several], ev_sid[ev_total]))
  sides <- c("exp", "nexp")
  # The size n_sample minus the other group gives, per side, on a row that gives n_sample and one
  # group (.fill_arms()), when it is above 0: `v` the size, `cand` the rows where it is read. One
  # reading for the rows kept, which it completes, and for the marked rows, which it never completes
  # but whose reading of the shared arm weighs in eE-01's test (cE-01).
  reads <- function(g, keep) {
    one <- keep & !is.na(g$ns) & xor(is.na(g$exp), is.na(g$nexp))
    fa <- .fill_arms(g$exp, g$nexp, g$ns)
    lapply(setNames(sides, sides), function(s) {
      v <- fa[[paste0("n_", s)]]
      list(v = v, cand = one & is.na(g[[s]]) & is.finite(v) & v > 0)
    })
  }
  kr <- reads(kept, several)
  mr <- if (nrow(marked)) {
    reads(ev, ev_in)
  } else lapply(setNames(sides, sides), function(s) list(v = numeric(0), cand = logical(0)))
  vals <- lapply(kr, `[[`, "v")
  cand <- lapply(kr, `[[`, "cand")
  cause <- lapply(setNames(sides, sides), function(s) {
    out <- rep(NA_character_, nrow(x))
    out[cand[[s]] & sid %in% total_st] <- "trial_total"
    out
  })
  # the marked rows whose reading of the shared arm differs from a size of that arm the study gives
  marked_off <- data.frame(study = character(0), j = integer(0), stringsAsFactors = FALSE)
  # the readings of the shared arm by the marked rows of a study whose rows give no size of that arm
  # (bE-01 of the verification of the sixth round): the pooling's "disagree" rule reads them, and so
  # does the split's warning on a shared size that differs across rows
  marked_reads <- data.frame(study = character(0), col = character(0), lab = numeric(0),
                             value = numeric(0), stringsAsFactors = FALSE)
  for (s in sides) {
    v <- vals[[s]]
    # the shared arm of a row is the side its pool_side does not name
    sh <- cand[[s]] & ps != s & is.na(cause[[s]])
    msh <- mr[[s]]$cand & ev_ps != s & !(ev_sid %in% total_st)
    for (st in unique(c(sid[sh], ev_sid[msh]))) {
      ent <- c(given[[s]][sid == st & !is.na(given[[s]])],
               ev[[s]][ev_in & ev_sid == st & !is.na(ev[[s]])])
      rd <- which(sh & sid == st)
      md <- which(msh & ev_sid == st)
      if (length(ent)) {
        off <- rd[vapply(rd, function(i) any(abs(ent - v[i]) > 1e-9), logical(1))]
        cause[[s]][off] <- "entered"
        moff <- md[vapply(md, function(j) any(abs(ent - mr[[s]]$v[j]) > 1e-9), logical(1))]
        if (length(moff)) {
          marked_off <- rbind(marked_off, data.frame(study = rep(st, length(moff)), j = moff,
                                                     stringsAsFactors = FALSE))
        }
      } else {
        # With nothing that gives the shared arm, a marked row reads it as a row kept would (bE-01,
        # the maintainer's answer A of 2026-11-27: the marked row is read as the same sheet without the
        # mark, dE-04). Under the pooling, two readings that differ leave the pooled row no shared arm,
        # a marked row's reading included: arms 25 / 25 kept and 30 marked beside the trial's total 120,
        # the control blank, read the control 95, 95 and 90, and the pooled row took 95 in silence (g
        # 0.8408 for 0.8309, SE -18%) where the same sheet without the mark refused it. One kept row
        # that reads is enough, beside a marked row that reads another size.
        mv <- mr[[s]]$v[md]
        if (length(md)) {
          marked_reads <- rbind(marked_reads, data.frame(study = rep(st, length(md)), col = paste0("n_", s),
                                                         lab = marked_labs[md], value = mv,
                                                         stringsAsFactors = FALSE))
        }
        rv <- c(v[rd], mv)
        if (method == "pool" && length(rd) && length(rv) > 1L && diff(range(rv)) > 1e-9) {
          cause[[s]][rd] <- "disagree"
        }
      }
    }
  }
  # dE-02: a refusal of eE-01 shows the total of the trial, so no other size of the study is read; a
  # marked row whose reading of the shared arm would be refused shows it the same way (cE-01)
  entered_st <- setdiff(unique(c(unlist(lapply(sides, function(s) sid[cause[[s]] %in% "entered"])),
                                 marked_off$study)),
                        total_st)
  for (s in sides) cause[[s]][cand[[s]] & is.na(cause[[s]]) & sid %in% entered_st] <- "trial_total"
  filled <- list()
  refused <- data.frame(i = integer(0), col = character(0), value = numeric(0),
                        cause = character(0), stringsAsFactors = FALSE)
  for (s in sides) {
    col <- paste0("n_", s)
    v <- vals[[s]]
    add <- cand[[s]] & is.na(cause[[s]])
    filled[[col]] <- add
    no <- which(cand[[s]] & !is.na(cause[[s]]))
    if (length(no)) {
      refused <- rbind(refused, data.frame(i = no, col = col, value = v[no], cause = cause[[s]][no],
                                           stringsAsFactors = FALSE))
    }
    if (!any(add)) next
    if (!col %in% colnames(x)) x[[col]] <- rep(NA_real_, nrow(x))
    x[[col]][add] <- v[add]
  }
  # the evidence of each study whose rows show the total of the trial, a row kept first, then a
  # marked row, then a refusal of eE-01 on a row kept, then the reading of a marked row (cE-01)
  pr <- function(st, kind, lab = NA_real_, e = NA_real_, n = NA_real_, tot = NA_real_) {
    data.frame(study = st, kind = kind, lab = lab, exp = e, nexp = n, ns = tot, stringsAsFactors = FALSE)
  }
  proof <- pr("", "")[0, , drop = FALSE]
  for (st in total_st) {
    j <- which(sid == st & other_total)
    if (length(j)) {
      j <- j[1]
      proof <- rbind(proof, pr(st, "both", labs[j], given$exp[j], given$nexp[j], ns[j]))
    } else {
      j <- which(ev_sid == st & ev_total)[1]
      proof <- rbind(proof, pr(st, "marked", marked_labs[j], ev$exp[j], ev$nexp[j], ev$ns[j]))
    }
  }
  for (st in entered_st) {
    if (any(unlist(lapply(sides, function(s) cause[[s]][sid == st] %in% "entered")))) {
      proof <- rbind(proof, pr(st, "entered"))
    } else {
      j <- marked_off$j[marked_off$study == st][1]
      proof <- rbind(proof, pr(st, "marked_read", marked_labs[j], ev$exp[j], ev$nexp[j], ev$ns[j]))
    }
  }
  # the rows that give each size of the studies read here, kept or marked, by the column or the cells
  gv <- function(g, st_v, lab_v, keep, is_marked) {
    do.call(rbind, lapply(sides, function(s) {
      i <- which(keep & !is.na(g[[s]]))
      data.frame(study = st_v[i], side = rep(s, length(i)), lab = lab_v[i], value = g[[s]][i],
                 cells = g$by_cells[[s]][i], marked = rep(is_marked, length(i)), stringsAsFactors = FALSE)
    }))
  }
  givers <- rbind(gv(kept, sid, labs, rep(TRUE, nrow(x)), FALSE), gv(ev, ev_sid, marked_labs, ev_in, TRUE))
  list(x = x, filled = filled, refused = refused, proof = proof, givers = givers, given = given, ns = ns,
       marked_reads = marked_reads)
}

# The group sizes and the n_sample of each row of `x`, as .pool_complete_arms() reads them: a size
# above 0 and finite as entered, else the size its two 2x2 cells give (.pool_cells_n()), and an
# n_sample above 0 and finite; `by_cells` says, per side, which sizes come from the cells. One reading
# for the rows to pool or split (whose sizes of 0 or fewer pool_arms() has already read as missing)
# and for the rows marked in 'discard', which only this reading sees.
.pool_sizes_given <- function(x) {
  rd <- function(col) {
    v <- suppressWarnings(as.numeric(.get_col(x, col)))
    ifelse(is.finite(v) & v > 0, v, NA_real_)
  }
  ent <- list(exp = rd("n_exp"), nexp = rd("n_nexp"))
  cells <- list(exp = .pool_cells_n(x, "exp"), nexp = .pool_cells_n(x, "nexp"))
  list(exp = ifelse(is.na(ent$exp), cells$exp, ent$exp),
       nexp = ifelse(is.na(ent$nexp), cells$nexp, ent$nexp),
       ns = rd("n_sample"),
       by_cells = list(exp = is.na(ent$exp) & !is.na(cells$exp),
                       nexp = is.na(ent$nexp) & !is.na(cells$nexp)))
}

# The warning on the group sizes .pool_complete_arms() did not read from n_sample, one per study,
# with the cause and what the pooling or the split then does (eE-01, eE-04: the round before named
# no size it could not read, and the pooled row of eE-04's trial lost its arm in silence). `labs`
# numbers the rows of `x` as in the data passed to pool_arms().
.warn_completion_refused <- function(comp, x, method, study_id, pool_side, labs) {
  rf <- comp$refused
  if (!nrow(rf)) return(invisible(NULL))
  sid <- as.character(x[[study_id]])
  ps <- as.character(x[[pool_side]])
  g <- comp$given
  ns <- comp$ns
  at <- function(r) paste0("'", r$col, "' on row ", labs[r$i], collapse = " and ")
  mk <- function(m) ifelse(m, " (marked in 'discard')", "")
  # each size of arm `s` the study gives, named as given: the column, or the two 2x2 cells when the
  # row leaves the column blank (dE-03 of the verification of the fourth round: "the study enters
  # 'n_nexp' = 40 on row 2" was said of a row whose 'n_nexp' is blank)
  giv_txt <- function(st, s) {
    cc <- paste0("n_", s)
    gs <- comp$givers[comp$givers$study == st & comp$givers$side == s, , drop = FALSE]
    gs <- gs[order(gs$lab), , drop = FALSE]
    bc <- gs$cells
    paste(c(if (any(!bc)) {
      paste0("the study enters ", paste0("'", cc, "' = ", as.character(gs$value[!bc]), " on row ",
                                         gs$lab[!bc], mk(gs$marked[!bc]), collapse = " and "))
    }, if (any(bc)) {
      paste0("the 2x2 cells ", paste0("'n_cases_", s, "' + 'n_controls_", s, "' = ", as.character(gs$value[bc]),
                                      " on row ", gs$lab[bc], mk(gs$marked[bc]), collapse = " and "),
             " give the size of that arm")
    }), collapse = " and ")
  }
  for (st in unique(sid[rf$i])) {
    r <- rf[sid[rf$i] == st, , drop = FALSE]
    bits <- character(0)
    tt <- r[r$cause == "trial_total", , drop = FALSE]
    # the evidence that n_sample is the total of the trial: a row, kept or marked in 'discard', that
    # gives both group sizes (eE-04, dE-04), or a refusal of eE-01 below (dE-02), or the same refusal
    # on the reading of a marked row (cE-01)
    pf <- comp$proof[comp$proof$study == st, , drop = FALSE]
    by_row <- nrow(tt) && nrow(pf) && pf$kind[1] %in% c("both", "marked")
    if (by_row) {
      bits <- c(bits, paste0("row ", pf$lab[1], mk(pf$kind[1] == "marked"), " gives the two group sizes (",
                             as.character(pf$exp[1]), " and ", as.character(pf$nexp[1]),
                             ") beside 'n_sample' = ", as.character(pf$ns[1]), ", so 'n_sample' is not ",
                             "the total of one comparison in this study (it can be the total of a trial ",
                             "with more than two arms), and the size left empty in ", at(tt),
                             " is not read as 'n_sample' minus the other group"))
    }
    en <- r[r$cause == "entered", , drop = FALSE]
    if (nrow(en)) {
      cc <- en$col[1]
      bits <- c(bits, paste0("'n_sample' minus the other group would give the shared arm ",
                             paste0(as.character(en$value), " on row ", labs[en$i], collapse = " and "),
                             " ('", cc, "'), while ", giv_txt(st, sub("^n_", "", cc)),
                             ", and a size read from 'n_sample' is used only when it equals every size ",
                             "of that arm entered in the study"))
    }
    # a marked row whose own arm and n_sample give a shared arm the study contradicts (cE-01): the row
    # is not pooled or split, so nothing of it is refused, and the sentence names it as the evidence
    by_marked_read <- nrow(tt) && !by_row && !nrow(en) && nrow(pf) && pf$kind[1] == "marked_read"
    if (by_marked_read) {
      own_s <- if (is.na(pf$exp[1])) "nexp" else "exp"
      sh_s <- setdiff(c("exp", "nexp"), own_s)
      gm <- comp$givers[comp$givers$study == st & comp$givers$side == own_s & comp$givers$marked &
                          comp$givers$lab == pf$lab[1], , drop = FALSE]
      own_n <- pf[[own_s]][1]
      bits <- c(bits, paste0("row ", pf$lab[1], mk(TRUE), " gives ", as.character(own_n),
                             if (nrow(gm) && gm$cells[1]) {
                               paste0(" by its 2x2 cells 'n_cases_", own_s, "' + 'n_controls_", own_s, "'")
                             } else paste0(" in 'n_", own_s, "'"),
                             " beside 'n_sample' = ", as.character(pf$ns[1]), ", so 'n_sample' minus that ",
                             "group would give the shared arm ", as.character(pf$ns[1] - own_n),
                             " there ('n_", sh_s, "'), while ", giv_txt(st, sh_s)))
    }
    if (nrow(tt) && !by_row) {
      # the refusal above is the evidence (dE-02): said in the same sentence group as that refusal;
      # after a marked row (cE-01) nothing else of the study was refused, so no "either"
      tt_txt <- paste0("This shows that 'n_sample' is not the total of one comparison in this study (it ",
                       "can be the total of a trial with more than two arms), so the size left empty in ",
                       at(tt), " is not read as 'n_sample' minus the other group",
                       if (by_marked_read) "" else " either")
      if (length(bits)) bits[length(bits)] <- paste0(bits[length(bits)], ". ", tt_txt) else bits <- tt_txt
    }
    di <- r[r$cause == "disagree", , drop = FALSE]
    if (nrow(di)) {
      # the readings of the rows kept and of the rows marked in 'discard' (bE-01), in the order of the
      # rows, a marked row named as giv_txt() names it
      mdi <- comp$marked_reads
      mdi <- if (is.null(mdi)) di[0, , drop = FALSE] else mdi[mdi$study == st & mdi$col == di$col[1], , drop = FALSE]
      rdg <- data.frame(lab = c(labs[di$i], mdi$lab), value = c(di$value, mdi$value),
                        marked = c(rep(FALSE, nrow(di)), rep(TRUE, nrow(mdi))))
      rdg <- rdg[order(rdg$lab), , drop = FALSE]
      bits <- c(bits, paste0("'n_sample' minus the other group gives the shared arm ('", di$col[1],
                             "') different sizes, ",
                             paste0(as.character(rdg$value), " on row ", rdg$lab, mk(rdg$marked), collapse = " and "),
                             ", and the pooled row has one shared arm, so none of them is used"))
    }
    # what becomes of the rows
    if (method == "split") {
      rows_r <- sort(unique(labs[r$i]))
      what <- paste0("The split rebuilds 'n_sample' from the two group sizes, so 'n_sample' was set ",
                     "to NA on ", if (length(rows_r) > 1L) "rows " else "row ",
                     paste(rows_r, collapse = ", "), ".")
    } else {
      own <- any(r$col == paste0("n_", ps[r$i]))
      shc <- unique(r$col[r$col != paste0("n_", ps[r$i])])
      sh_entered <- length(shc) && any(!is.na(g[[sub("^n_", "", shc[1])]][sid == st]))
      what <- paste0(
        if (own) "The pooled arm then has no size. " else "",
        if (length(shc)) {
          if (sh_entered) "The pooled row takes the size of the shared arm from the rows that enter it. "
          else "The pooled row has no size of the shared arm. "
        } else "")
      what <- trimws(what)
    }
    warning(paste0("Study '", st, "': ", paste(bits, collapse = ". Also, "), ". ", what,
                   if (nzchar(what)) " " else "", "Enter 'n_exp' and 'n_nexp' on every row."),
            call. = FALSE)
  }
  invisible(NULL)
}

# A group of fewer than 2 participants read from n_sample on the rows to pool (Q-M4-2 of the third
# round, taken up under pool with eE-01): .fill_arms() reads it so, as the routes of Cohen's d and
# of the correlations do, and under the split the input check of convert_df() names the row (V16),
# while the pooling added it to the composite arm, or took it as the shared arm, with no message
# (n_sample 41 beside a shared control of 40 gave an arm of 1 in a composite of 26). Named here,
# under the pooling only; the completion itself is the split's.
.warn_completed_small <- function(comp, x, study_id, labs) {
  bits <- character(0)
  for (col in names(comp$filled)) {
    i <- which(comp$filled[[col]] & comp$x[[col]] < 2)
    if (!length(i)) next
    oth <- if (col == "n_exp") "nexp" else "exp"
    bits <- c(bits, paste0("'", col, "' = ", as.character(comp$x[[col]][i]), " on row ", labs[i],
                           " of study '", as.character(x[[study_id]][i]), "' ('n_sample' = ",
                           as.character(comp$ns[i]), " beside a group of ",
                           as.character(comp$given[[oth]][i]), ")"))
  }
  if (!length(bits)) return(invisible(NULL))
  warning(paste0("A group size read as 'n_sample' minus the other group gives a group of fewer than ",
                 "2 participants on the rows to pool: ", paste(bits, collapse = ", "),
                 ". The pooling counts such a group as it is read. Check 'n_sample' on ",
                 if (length(bits) > 1L) "these rows." else "that row."), call. = FALSE)
  invisible(NULL)
}

# The warning on a column of the shared arm whose rows give different values, one per column,
# with the values given. `taken` says what the result does with them, in the words of the
# method (hC-09: "Using first row's value" was said of every column, while the split kept each
# row's own mean and SD).
# A value that no row enters and that rows read from their n_sample (`derived`, "<row>\r<column>",
# `labs` the rows of `grp`) is said so (eE-01: the warning gave "(65, 40)" while 65 was never entered).
# The size of the shared arm a row marked in 'discard' reads from its n_sample (`marked`: the column,
# the row's label and the size, bE-01) is named after the values of the rows kept, and the warning says
# that the marked row is left out.
.warn_shared_differs <- function(study, cols, grp, taken, derived = character(0), labs = NULL,
                                 marked = NULL) {
  for (oc in cols) {
    v <- unique(stats::na.omit(grp[[oc]]))
    txt <- vapply(v, function(val) {
      rows <- which(!is.na(grp[[oc]]) & grp[[oc]] == val)
      if (!is.null(labs) && length(rows) && all(paste0(labs[rows], "\r", oc) %in% derived)) {
        paste0(as.character(val), " read from 'n_sample' on ", if (length(rows) > 1L) "rows " else "row ",
               paste(labs[rows], collapse = ", "))
      } else as.character(val)
    }, character(1))
    mk <- if (is.null(marked)) NULL else marked[marked$col == oc, , drop = FALSE]
    mk_txt <- if (length(mk) && nrow(mk)) {
      mk <- mk[order(mk$lab), , drop = FALSE]
      paste0(as.character(mk$value), " read from 'n_sample' on row ", mk$lab, " marked in 'discard'")
    } else character(0)
    warning(paste0("Shared-side column '", oc, "' differs across arms of study '", study, "' (",
                   paste(c(txt, mk_txt), collapse = ", "), "). ", taken,
                   if (length(mk_txt)) {
                     paste0(" The ", if (length(mk_txt) > 1L) "rows" else "row", " marked in 'discard' ",
                            if (length(mk_txt) > 1L) "are" else "is", " left out of the split.")
                   } else ""), call. = FALSE)
  }
  invisible(NULL)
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
# quantiles cannot be pooled, and they have been used). `shared` names the shared side when
# the arms are pooled: the pooled row takes its size from the first row that gives it
# (.shared_value()), and its quantiles are converted at that size (gE-04 of the verification
# of the broad audit: quartiles on row 1 and the size on row 2 gave no estimate). The split
# does not pass it: each of its rows is read as entered, at its own size (Q-L2-2 of
# 2026-11-21). Returns the group and, per side, the estimators used.
.convert_quantile_arms <- function(grp, consume = NULL, med_to_mean = "luo", shared = NULL) {
  done <- character(0)
  conv_rows <- rep(FALSE, nrow(grp))
  for (s in c("exp", "nexp")) {
    qc <- .quantile_cols(s)
    q <- lapply(qc, function(col) suppressWarnings(as.numeric(.get_col(grp, col))))
    if (all(is.na(q[[3]]))) next
    m <- .get_col(grp, paste0("mean_", s))
    sdv <- .get_col(grp, paste0("mean_sd_", s))
    n <- suppressWarnings(as.numeric(.get_col(grp, paste0("n_", s))))
    if (identical(shared, s)) n <- rep(.shared_value(n), length(n))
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

# The quantile columns of an arm, in the order the median methods read them.
.quantile_cols <- function(s) paste0(c("min_", "q1_", "med_", "q3_", "max_"), s)

# The columns of the shared arm that the pooled row reads on the first row of the study that
# gives them before the quantile conversion: its means, SDs, SEs, confidence intervals, error
# bars, median and quantiles (the families .pool_cols() pools). Under the pooling only: the
# split reads each row as entered (Q-L2-2 of 2026-11-21, which withdrew gE-05 = B).
.shared_fill_cols <- function(s) {
  cc <- .pool_cols(s)
  unique(c(vapply(cc$means, function(e) e$mean, character(1)),
           vapply(c(cc$sds, cc$ancova_sds), function(e) e$sd, character(1)),
           vapply(cc$ses, function(e) e$se, character(1)),
           cc$cis,
           unlist(lapply(c(cc$plot_sds, cc$plot_ses), function(e) c(e$lo, e$up))),
           .quantile_cols(s)))
}

# The pooled row reads the shared arm on the first row that gives each value (.shared_value(),
# hC-05), so a cell of that arm left blank on a row takes that value before the quantile
# conversion, which then sees the arm whole (quartile cells spread over two rows were converted
# on neither). Under the pooling only (Q-L2-2).
.fill_shared_arm <- function(grp, s) {
  for (cc in intersect(.shared_fill_cols(s), colnames(grp))) {
    v <- grp[[cc]]
    blank <- is.na(v)
    if (any(blank) && !all(blank)) {
      v[blank] <- .shared_value(v)
      grp[[cc]] <- v
    }
  }
  grp
}

# The share of each row of a split in a value of the shared arm: the value given on that row
# divided by the number of comparisons k, the remainder to the first rows (row i takes one more
# when i is at most the remainder), so rows that give the same size or count share it exactly
# as one arm divided in k (Cochrane Handbook 23.3.4). NA where the row gives none (Q-L2-2).
.split_share <- function(v) {
  k <- length(v)
  each <- floor(v / k)
  each + as.numeric(seq_len(k) <= v - each * k)
}

# An arm without spread: equal first and third quartiles, or an equal minimum and maximum, on the
# same row, with every other quantile the row gives at the same value (fB-01 of the verification
# of the QH answers: equal quartiles beside a range of 0 to 12 are no group without spread, and
# the five-number route reads them with a positive SD). Its SD is 0 at any size, and convert_df()
# accepts an SD of 0 beside them (the input check of convert_df(), the maintainer's answer Q-L2-1
# of 2026-11-21 to gE-07). The rule is .flat_arm() (R/internal_guards.R), which the input check
# reads too (Q-L2-5: one rule for both); it is called here, never copied.
.pool_flat_arm <- function(x, s) {
  num <- function(cc) suppressWarnings(as.numeric(.get_col(x, paste0(cc, s))))
  # the endpoint mean of the arm is read too, as by the input check (Q-M3-3, third correction round)
  fl <- .flat_arm(num("q1_"), num("q3_"), num("med_"), num("min_"), num("max_"), m = num("mean_"))
  fl$by_q | fl$by_r
}

# The warning on the cells of the shared arm a row of a split leaves empty while another row of
# the study gives them (Q-L2-2 of 2026-11-21: the split takes nothing from another row, so that
# users are explicit, and says so). Every column of the shared arm but its direction flags, and
# the baseline risk and rate when the shared arm is the control. `blanked` lists the cells
# pool_arms() read as missing ("<row>\r<column>"), which their own warnings name. Always shown,
# since the row has no estimate for what needs these cells.
.warn_shared_left_empty <- function(grp, other_side, side, labs, blanked, study, derived = character(0)) {
  cols <- grep(paste0("_", other_side, "$"), colnames(grp), value = TRUE)
  cols <- cols[!grepl("^reverse_", cols)]
  if (side == "exp") cols <- c(cols, intersect(c("baseline_risk", "baseline_rate"), colnames(grp)))
  bits <- character(0)
  for (i in seq_len(nrow(grp))) {
    miss <- character(0)
    givers <- integer(0)
    for (cc in cols) {
      v <- grp[[cc]]
      if (!is.na(v[i]) || paste0(labs[i], "\r", cc) %in% blanked) next
      g <- which(!is.na(v))
      if (!length(g)) next
      miss <- c(miss, cc)
      givers <- union(givers, g)
    }
    if (!length(miss)) next
    givers <- sort(givers)
    # a row that gives a value only through its n_sample (the size of the shared arm read as
    # n_sample minus the other group) is said to (eE-01)
    thru <- vapply(givers, function(j) {
      gv <- miss[vapply(miss, function(cc) !is.na(grp[[cc]][j]), logical(1))]
      length(gv) > 0 && all(paste0(labs[j], "\r", gv) %in% derived)
    }, logical(1))
    bits <- c(bits, paste0("row ", labs[i], " leaves ", paste0("'", miss, "'", collapse = ", "),
                           " of the shared arm empty while ",
                           if (length(givers) > 1L) "rows " else "row ",
                           paste(labs[givers], collapse = ", "),
                           if (length(givers) > 1L) " give " else " gives ",
                           if (length(miss) > 1L) "them" else "it",
                           if (all(thru)) {
                             paste0(" through ", if (length(givers) > 1L) "their" else "its", " 'n_sample'")
                           } else if (any(thru)) {
                             paste0(" (through 'n_sample' on ", if (sum(thru) > 1L) "rows " else "row ",
                                    paste(labs[givers[thru]], collapse = ", "), ")")
                           } else ""))
  }
  if (!length(bits)) return(invisible(NULL))
  # The message does not say which estimate the row loses: a row can still have one from other
  # columns (its own quartiles, converted, beside a mean and SD given on another row).
  warning(paste0("Study '", study, "': ", paste(bits, collapse = ", and "), ". Each row of a split ",
                 "is read as entered, so these values are not taken from another row: enter them on ",
                 "every row."), call. = FALSE)
  invisible(NULL)
}

# The warning on the rows of a split that give no size of the shared arm: the split cannot
# divide that arm there, so its SEs, intervals, error bars and paired statistics, which the
# split rescales with that size, are set to NA (`before` and `after` the rescaling). Kept, they
# gave the comparison the whole shared arm, the dependency the split exists to remove.
.warn_shared_not_divided <- function(before, after, other_side, rows, labs, study) {
  if (!any(rows)) return(invisible(NULL))
  cols <- grep(paste0("_", other_side, "$"), colnames(after), value = TRUE)
  bits <- character(0)
  for (i in which(rows)) {
    lost <- cols[vapply(cols, function(cc) !is.na(before[[cc]][i]) && is.na(after[[cc]][i]), logical(1))]
    if (length(lost)) {
      bits <- c(bits, paste0(paste0("'", lost, "'", collapse = ", "), " on row ", labs[i]))
    }
  }
  if (!length(bits)) return(invisible(NULL))
  warning(paste0("Study '", study, "': the split cannot divide the shared arm on a row that gives ",
                 "no size of it ('n_", other_side, "'), so the values it rescales with that size ",
                 "were set to NA there: ", paste(bits, collapse = ", "),
                 ". Enter the size of the shared arm on every row."), call. = FALSE)
  invisible(NULL)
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

# The SD of each arm pooled for one mean (`stem` "mean_", "mean_pre_" or "mean_change_"), when the arms
# report different kinds of dispersion for it: an SD in one arm, an SE or a 95% confidence interval in
# another (bF-06 of the verification of the sixth round, decided by the maintainer on 2026-11-27). The
# arms are "mixed" as the cells of a row are for convert_df() (.mixed_dispersion()): every arm reports
# a usable dispersion and no single kind is reported by all of them. On such arms each SD is read by
# .time_point_sd() (R/internal_pre_post_dispersion.R), the reading convert_df() applies to each cell of
# a mixed row: the SD, else the SE times sqrt(n), else the interval read on t(n - 1), with the arm's
# size. The pooling stopped there before (the SD loop needed an SD in every arm and the SE loop an SE in
# every arm), so an arm A with n 40 and SD 5 beside an arm B with n 20 and SE 6 / sqrt(20) gave the
# pooled row neither and no estimate, where B's SD is 6 and the composite of Table 6.5.a gives md 5, SE
# 1.0524. Arms that all report one kind keep their own rule (an SD pooled, SEs recovered, intervals not
# pooled). Returns `mixed`, the SD read in each arm (NA where an arm gives none) and `from_ci`, TRUE
# on the arms whose SD was read from their interval. An interval the input checks of convert_df()
# refuse has been read as missing before (.pool_unreadable_values(), aE-01).
.pool_mixed_sd <- function(grp, stem, side) {
  col <- function(cc) suppressWarnings(as.numeric(.get_col(grp, paste0(stem, cc, side))))
  sd <- col("sd_"); se <- col("se_"); lo <- col("ci_lo_"); up <- col("ci_up_")
  n <- suppressWarnings(as.numeric(.get_col(grp, paste0("n_", side))))
  na <- rep(NA_real_, nrow(grp))
  # which kinds each arm reports, as .time_point_sd() reads each one alone
  by_sd <- !is.na(.time_point_sd(sd, na, na, na, n)$value)
  by_se <- !is.na(.time_point_sd(na, se, na, na, n)$value)
  p_ci <- .ci_p_of(grp)   # each arm's interval at its own level ('ci_level')
  by_ci <- !is.na(.time_point_sd(na, na, lo, up, n, p_ci)$value)
  tp <- .time_point_sd(sd, se, lo, up, n, p_ci)
  read <- tp$value
  mixed <- nrow(grp) >= 2L && all(!is.na(read)) && !all(by_sd) && !all(by_se) && !all(by_ci)
  list(mixed = mixed, sd = read, from_ci = tp$kind %in% 3L)
}

# The rows of a study whose intervals have different confidence levels ('ci_level'), before their
# pooling: the pooled row has one level, and its shared arm takes each value from the first row that
# gives it. The arm-level intervals are brought to 95% about their mean, on the quantile their routes
# read them with (t on n - 1, on the residual df of the model for an adjusted mean), which keeps the
# SD each one gives. The intervals of a comparison are set to NA by the pooling. An interval whose
# level is no confidence level gives no SD: it is read as missing, with a warning.
.one_ci_level <- function(grp, labs) {
  if (!"ci_level" %in% colnames(grp)) return(grp)
  p <- .ci_p_of(grp)
  if (all(p %in% .975) || (!anyNA(p) && all(abs(p - p[1]) < 1e-12)) || all(is.na(p))) return(grp)
  q <- .q_or_na(ifelse(is.na(.get_col(grp, "n_cov_ancova")), 0, .get_col(grp, "n_cov_ancova")))
  size <- function(s) {   # the shared arm's size can be given on another row
    v <- .get_col(grp, paste0("n_", s))
    if (length(unique(stats::na.omit(v))) == 1L) v[is.na(v)] <- stats::na.omit(v)[1]
    v
  }
  n_s <- list(exp = size("exp"), nexp = size("nexp"))
  lost <- FALSE
  for (s in c("exp", "nexp")) {
    for (stem in c("mean_", "mean_pre_", "mean_change_", "plot_mean_", "ancova_mean_", "ancova_mean_pre_",
                   "plot_ancova_mean_")) {
      df <- if (grepl("ancova", stem)) n_s$exp + n_s$nexp - 2 - q else n_s[[s]] - 1
      df <- ifelse(is.finite(df) & df >= 1, df, NA_real_)
      k <- ifelse(p %in% .975, 1, stats::qt(.975, df) / stats::qt(p, df))
      m <- .get_col(grp, paste0(stem, s))
      for (b in c("ci_lo_", "ci_up_")) {
        cc <- paste0(stem, b, s)
        if (!cc %in% colnames(grp)) next
        v <- grp[[cc]]
        lost <- lost | (is.na(p) & !is.na(v))
        grp[[cc]] <- ifelse(p %in% .975, v, m + (v - m) * k)
      }
    }
  }
  if (any(lost)) {
    warning(paste0("'ci_level' is not a confidence level on row(s) ", paste(labs[lost], collapse = ", "),
                   " (", paste(grp[["ci_level"]][lost], collapse = ", "), "): the intervals of these ",
                   "rows were read as missing."), call. = FALSE)
  }
  grp[["ci_level"]] <- 95
  grp
}

# Pool one multi-arm group (method = "pool")
.pool_one_group <- function(grp, side, pool_side_col, study_id_col, verbose = TRUE,
                            med_to_mean = "luo", order_key = NULL) {

  other_side <- ifelse(side == "exp", "nexp", "exp")
  cols_info <- .pool_cols(side)

  # the shared arm read the same way on every row (gE-05), then quantile-only arms become means
  # and SDs, at their own n, the shared one at the size of the first row that gives it (gE-04;
  # see .convert_quantile_arms()); the pooled side's quantiles are consumed
  # (the intervals of rows with different levels brought to one level first)
  grp <- .one_ci_level(grp, if (!is.null(order_key) && order_key %in% colnames(grp)) grp[[order_key]] else seq_len(nrow(grp)))
  grp <- .fill_shared_arm(grp, other_side)
  # the pooled arms without spread, and their quantile columns, before the conversion consumes them
  flat_side <- .pool_flat_arm(grp, side)
  q_given <- .quantile_cols(side)[vapply(.quantile_cols(side), function(qc) {
    qc %in% colnames(grp) && any(!is.na(grp[[qc]]))
  }, logical(1))]
  cq <- .convert_quantile_arms(grp, consume = side, med_to_mean = med_to_mean, shared = other_side)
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

  # The shared arm (the other side) is the same arm on every row: each of its columns takes the
  # value of the first row that gives it (.shared_value(), hC-05), before the margins and the
  # total below read it. With pool_side = "exp" the baseline risk and rate describe that arm
  # too. Rows that give different values are named, with the value kept (hC-09).
  other_cols <- grep(paste0("_", other_side, "$"), colnames(grp), value = TRUE)
  shared_cols <- c(other_cols, if (side == "exp") intersect(c("baseline_risk", "baseline_rate"), colnames(grp)))
  differs <- character(0)
  for (oc in shared_cols) {
    if (length(unique(stats::na.omit(grp[[oc]]))) > 1) differs <- c(differs, oc)
    result[[oc]] <- .shared_value(grp[[oc]])
  }
  .warn_shared_differs(grp[[study_id_col]][1], differs, grp,
                       "The pooled row takes the first value given.")

  n_col <- cols_info$n
  if (n_col %in% colnames(grp)) {
    ns <- grp[[n_col]]
    # An arm whose n is missing but whose own 2x2 cells are both known has
    # n = events + non-events (the closed relation V7 enforces), so it is recovered
    # rather than lost. It is written back into grp so the n-weighted means and SDs
    # below use it too.
    # Only from two cells that are not negative and not both zero, the rule .check_data()
    # applies to the same derivation (audit 2026-11-06, nD-10): -5 + 45 is not an arm of 40.
    # One reading of the cells, .pool_cells_n(), which the warning on sizes of 0 or fewer reads
    # too (fB-05).
    cells <- .pool_cells_n(grp, side)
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

  # The arms that report different kinds of dispersion for one mean (an SD in one arm, an SE or a
  # confidence interval in another), for the endpoint means, the baseline means and the mean changes
  # (bF-06 of the verification of the sixth round, the maintainer's answer of 2026-11-27): the SD of
  # each arm is read as convert_df() reads a row of mixed dispersions (.pool_mixed_sd()), every arm or
  # nothing, and pooled. The pooled side then carries this SD and the SE it gives, so that convert_df()
  # reads the pooled row with its SD. The ANCOVA family keeps its rule.
  mixed_sd <- list()
  mixed_ci <- list()   # the arms whose SD was read from their interval, per SD column
  for (sd_info in cols_info$sds) {
    rs <- .pool_mixed_sd(grp, sub(paste0("sd_", side, "$"), "", sd_info$sd), side)
    if (!rs$mixed) next
    m_vals <- .get_col(grp, sd_info$mean)
    n_vals <- .get_col(grp, sd_info$n)
    if (all(!is.na(rs$sd) & !is.na(m_vals) & !is.na(n_vals))) {
      mixed_sd[[sd_info$sd]] <- .pool_sd_cochrane_multi(n_vals, rs$sd, m_vals)
      mixed_ci[[sd_info$sd]] <- rs$from_ci
    }
  }
  for (sdc in names(mixed_sd)) result[[sdc]] <- mixed_sd[[sdc]]

  for (sd_info in c(cols_info$sds, cols_info$ancova_sds)) {
    sdc <- sd_info$sd
    mc <- sd_info$mean
    nc <- sd_info$n
    if (!sdc %in% colnames(grp) || sdc %in% names(mixed_sd)) next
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

  # the intervals of a mean whose SD was read from the dispersion each arm reports (bF-06) are in that
  # SD, so they are not named among the columns lost; an interval column leaves that list only when
  # every arm that gives it had its SD read from it (aE-01: an arm whose SD or SE was read first, or
  # whose interval was refused, does not carry its interval into the composite)
  ci_read <- unlist(lapply(names(mixed_sd), function(sdc) {
    st <- sub(paste0("sd_", side, "$"), "", sdc)
    cis <- paste0(st, c("ci_lo_", "ci_up_"), side)
    cis[vapply(cis, function(cc) all(is.na(.get_col(grp, cc)) | mixed_ci[[sdc]]), logical(1))]
  }))
  for (ci_col in cols_info$cis) {
    if (ci_col %in% colnames(grp)) {
      if (any(!is.na(grp[[ci_col]])) && !ci_col %in% c(na_warned, ci_read)) {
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

  # The ordered categories of the pooled arms are one table: with a category that one arm does not
  # give, or arms that do not count the same categories as improved, no table is left.
  ord_cols <- .ordinal_cols(side)[.ordinal_cols(side) %in% colnames(grp)]
  ord_given <- ord_cols[vapply(ord_cols, function(cc) any(!is.na(grp[[cc]])), logical(1))]
  if (length(ord_given)) {
    limit <- if ("n_cat_improved" %in% colnames(grp)) grp[["n_cat_improved"]] else rep(NA_real_, nrow(grp))
    # (an empty limit is 2 when the seven categories are filled, as convert_df() reads it)
    if (length(ord_given) == 7L) limit[is.na(limit) & rowSums(is.na(grp[ord_cols])) == 0] <- 2
    apart <- length(unique(limit)) > 1L
    # percentages are no counts, and those of two arms can add up to a whole number, which
    # convert_df() would read as participants
    broken <- ord_given[vapply(ord_given, function(cc) any(grp[[cc]] != round(grp[[cc]]), na.rm = TRUE), logical(1))]
    if (apart || length(broken) || any(ord_given %in% na_warned)) {
      for (cc in ord_given) result[[cc]] <- NA_real_
      if (!apart && !length(broken)) na_warned <- union(na_warned, ord_given)
    } else if ("n_cat_improved" %in% colnames(grp)) {
      result[["n_cat_improved"]] <- limit[1]
    }
    if (length(broken)) {
      warning(paste0("Study '", grp[[study_id_col]][1], "': ", paste(broken, collapse = ", "),
                     " of the rows pooled are not whole numbers of participants (percentages?), so their ",
                     "ordered categories were set to NA: ", paste(ord_given, collapse = ", "), "."), call. = FALSE)
    } else if (apart) {
      warning(paste0("Study '", grp[[study_id_col]][1], "': the rows pooled do not count the same ",
                     "categories as improved ('n_cat_improved' = ",
                     paste(ifelse(is.na(limit), "empty", as.character(limit)), collapse = ", "),
                     "), so their ordered categories were set to NA: ", paste(ord_given, collapse = ", "),
                     ". Give the rows of one comparison the same 'n_cat_improved'."), call. = FALSE)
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

    # Each arm's SD as convert_df() reads its bar: the mean of the half-widths shown (gE-02)
    m_vals <- .get_col(grp, m_col)
    up_vals <- .get_col(grp, up_col)
    lo_vals <- .get_col(grp, lo_col)
    n_vals <- .get_col(grp, n_c)

    derived_sds <- .positive_or_na(.bar_half_width(m_vals, lo_vals, up_vals))

    ok <- !is.na(derived_sds) & !is.na(m_vals) & !is.na(n_vals)
    if (all(ok) && nrow(grp) >= 2) {                 # every arm or nothing (F3)
      sd_pooled <- .pool_sd_cochrane_multi(n_vals, derived_sds, m_vals)
      m_pooled <- result[[m_col]]
      if (lo_col %in% colnames(grp)) result[[lo_col]] <- m_pooled - sd_pooled
      if (up_col %in% colnames(grp)) result[[up_col]] <- m_pooled + sd_pooled
    } else {
      # every arm or nothing, and the ends a row gave are named like every other statistic
      # lost (aE-02 of the verification of the seventh correction round: they were set to NA
      # in silence when one arm had no SD bar, or an SE bar instead)
      for (bc in intersect(c(lo_col, up_col), colnames(grp))) {
        result[[bc]] <- NA_real_
        if (any(!is.na(grp[[bc]])) && !bc %in% na_warned) na_warned <- c(na_warned, bc)
      }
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
      # each arm's SE as convert_df() reads its bar (gE-02)
      se_bars <- .positive_or_na(.bar_half_width(m_vals, lo_vals, up_vals))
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
      # named when a row gave them, as for the SD bars above (aE-02)
      for (bc in intersect(c(lo_col, up_col), colnames(grp))) {
        result[[bc]] <- NA_real_
        if (any(!is.na(grp[[bc]])) && !bc %in% na_warned) na_warned <- c(na_warned, bc)
      }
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
  # (audit 2026-11-02, G-08). A correlation of 1 or -1 is not read: convert_df() sets it to
  # missing (V64, a perfect correlation gives the change an SE of 0 or the double of the SD), so
  # the composite r is NA and named, and the row takes the r_pre_post of convert_df(). Read as
  # it stands, an arm at r = -1 doubled the SE of the pooled row without a word (wC-04 of the
  # verification of 2026-12-04).
  r_col <- paste0("r_pre_post_", side)
  if (r_col %in% colnames(grp)) {
    n_j <- .get_col(grp, n_col)
    m0 <- .get_col(grp, paste0("mean_pre_", side)); m1 <- .get_col(grp, paste0("mean_", side))
    s0 <- .get_col(grp, paste0("mean_pre_sd_", side)); s1 <- .get_col(grp, paste0("mean_sd_", side))
    r_j <- suppressWarnings(as.numeric(grp[[r_col]]))
    inp <- cbind(n_j, m0, m1, s0, s1, r_j)
    if (nrow(grp) >= 2 && all(is.finite(inp)) && all(n_j >= 2) && all(abs(r_j) < 1)) {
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
  # A total given on the rows that the pooled row cannot rebuild (below: from the two group sizes),
  # because the pooled row does not have both group sizes and its 2x2 cells, from which convert_df()
  # derives them, do not give them either: set to NA, it was lost in silence. Named, as the split names
  # it (the sister of the split's warning, fB-04 of the verification of the QH answers). A size read from
  # n_sample (.pool_complete_arms()) is already in the pooled sizes.
  if ("n_sample" %in% colnames(grp) && any(!is.na(grp[["n_sample"]])) && !"n_sample" %in% na_warned) {
    known <- function(s) !is.na(.get_col(result, paste0("n_", s))) | !is.na(.pool_cells_n(result, s))
    n_oth <- .get_col(result, paste0("n_", other_side))
    if (is.na(.total_from_arms(NA_real_, n_pooled, n_oth)) && !(known("exp") && known("nexp"))) {
      na_warned <- c(na_warned, "n_sample")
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

  # the shared side was read above, on the first row that gives each value (hC-05)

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

  # A pooled arm of SD 0: every arm pooled was without spread at one same value (an entered SD
  # of 0 elsewhere is read as missing above), so the pooled arm is too, and its quantiles are
  # that value. They are written back beside its SD of 0, which convert_df() accepts only beside
  # them (Q-L2-1 of 2026-11-21). The shared arm keeps the quantiles it reads on its rows.
  sdp <- paste0("mean_sd_", side)
  if (sdp %in% colnames(result) && isTRUE(result[[sdp]] == 0) && all(flat_side)) {
    for (qc in intersect(.quantile_cols(side), q_given)) result[[qc]] <- result[[paste0("mean_", side)]]
  }

  return(result)
}

# Split one multi-arm group (method = "split")
# `derived` and `not_read` list, as "<row>\r<column>", the sizes .pool_complete_arms() read from
# n_sample and those it did not read (eE-01): the first are said to come from n_sample, the second
# are named by their own warning, with the n_sample they leave NA.
.split_one_group <- function(grp, side, pool_side_col, study_id_col, verbose = TRUE,
                             med_to_mean = "luo", order_key = NULL, blanked = character(0),
                             derived = character(0), not_read = character(0),
                             marked_reads = NULL) {

  other_side <- ifelse(side == "exp", "nexp", "exp")
  k <- nrow(grp)

  # Each row of a split is read as entered: a value of the shared arm is never taken from another
  # row of the study (the maintainer's answer Q-L2-2 of 2026-11-21, "nothing is filled, so that
  # users are explicit", which withdraws gE-05 = B and, under the split, hC-05's reading of the
  # shared size, counts and person-time on the row that gives them; the pooled row keeps it).
  # Each row divides its own size, counts and person-time and converts its own quantiles at its
  # own size. A cell a row leaves empty while another row gives it is named below, and the row
  # has no estimate for what needs it. Rows that give different values are named whatever
  # `verbose` (QJ21), with what the split does with them (hC-09).
  other_cols <- grep(paste0("_", other_side, "$"), colnames(grp), value = TRUE)
  divided <- c(paste0(c("n_", "n_cases_", "n_controls_", "time_"), other_side), .ordinal_cols(other_side))
  # the size of the shared arm a row marked in 'discard' reads from its n_sample, with nothing that gives
  # that arm, is compared with the sizes of the rows kept, as the same sheet without the mark compares it
  # (bE-01 of the verification of the sixth round, the maintainer's answer A of 2026-11-27), when a row
  # kept has a size of that arm to compare it with
  mrk <- if (is.null(marked_reads)) NULL else marked_reads[marked_reads$col %in% other_cols, , drop = FALSE]
  differs <- other_cols[vapply(other_cols, function(oc) {
    kv <- stats::na.omit(grp[[oc]])
    length(unique(c(kv, if (length(kv)) mrk$value[mrk$col == oc]))) > 1
  }, logical(1))]
  if (!is.null(mrk)) mrk <- mrk[mrk$col %in% differs, , drop = FALSE]
  labs <- if (!is.null(order_key) && order_key %in% colnames(grp)) grp[[order_key]] else seq_len(nrow(grp))
  .warn_shared_differs(grp[[study_id_col]][1], intersect(differs, divided), grp,
                       "The split divides the value of each row by the number of comparisons.",
                       derived = derived, labs = labs, marked = mrk)
  .warn_shared_differs(grp[[study_id_col]][1], setdiff(differs, divided), grp,
                       paste0("The split keeps each row's own value, so each comparison is ",
                              "computed with the value of its row."))
  # a size not read from n_sample is named by its own warning, which says to enter it (eE-01)
  .warn_shared_left_empty(grp, other_side, side, labs, c(blanked, not_read), grp[[study_id_col]][1],
                          derived = derived)

  # quantile-only arms become means and SDs first, each row at its own (undivided) n; see
  # .convert_quantile_arms(). The shared arm's quantiles are blanked below. The note on the
  # conversion follows `verbose`, the direction taken from 'reverse_med' is always said (QJ21).
  cq <- .convert_quantile_arms(grp, med_to_mean = med_to_mean)
  grp <- cq$grp
  if (verbose && length(cq$converted)) {
    .warn_quantiles_converted(grp[[study_id_col]][1], cq$converted, "the split", med_to_mean)
  }
  .warn_quantile_direction(grp[[study_id_col]][1], cq, labs)

  # Divide each row's own size of the shared (other) side by k, the remainder to the first
  # rows (.split_share(): rows giving the same size get the allocation of one shared arm)
  n_col <- paste0("n_", other_side)
  n_old <- suppressWarnings(as.numeric(.get_col(grp, n_col)))   # each row's own shared size
  empty_rows <- integer(0)
  if (n_col %in% colnames(grp) && any(!is.na(n_old))) {
    grp[[n_col]] <- .split_share(n_old)
    # A shared arm smaller than the number of comparisons leaves some of them an arm of 0
    # participants, which is no group (Q-P2-1): its size is set to NA and named, so that no
    # total and no standard error is built from it (audit 2026-11-07b, kC-03: a shared arm of
    # 1 split in two gave n_nexp = 0 and n_sample = n_exp, with which a correlation was pooled).
    empty_rows <- which(grp[[n_col]] <= 0)
    if (length(empty_rows)) {
      grp[[n_col]][empty_rows] <- NA_real_
      warning(paste0("Study '", grp[[study_id_col]][1], "': the shared arm's '", n_col,
                     "' (", paste(unique(n_old[empty_rows]), collapse = ", "),
                     ") is smaller than the number of comparisons (", k,
                     "), so the split leaves row(s) ", paste(labs[empty_rows], collapse = ", "),
                     " with no participant in that arm: its size was set to NA, and these ",
                     "comparisons have no total."), call. = FALSE)
    }
  }

  # Splitting the shared arm's n changes every statistic whose formula contains that
  # n while leaving the arm's mean and SD untouched (Cochrane Handbook 23.3.4). A
  # standard error therefore has to be rescaled, SE_new = SE_old * sqrt(n_old / n_new),
  # so that the SD it implies (SE * sqrt(n)) is preserved; a mean +/- CI and a
  # plot SE bar are rescaled the same way about their mean. Left as they were, the
  # old SE beside the new n implied an SD of sqrt(2) instead of 2 and d = 1.155
  # instead of 1 (audit 2026-09-19 F2).
  # Row by row, with each row's own size of the shared arm (n_shared, before the division) and
  # its share (n_new). A row with no size of its own is not divided, so the columns rescaled
  # with that size cannot be made consistent with a split: they become NA on that row, named
  # below (kept as entered, they gave a comparison the whole shared arm, the dependency the
  # split removes).
  quantiles_dropped <- character(0)
  n_shared <- n_old
  n_new <- if (n_col %in% colnames(grp)) grp[[n_col]] else rep(NA_real_, k)
  rescaled_before <- grp
  if (k > 0) {   # every row, divided or not (the rows not divided get NA from scale)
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
    # (at the level of the row's intervals, 'ci_level', which the split keeps)
    p_ci <- .ci_p_of(grp)
    .q_ci <- function(df) ifelse(!is.na(df) & df >= 1, qt(p_ci, pmax(df, 1)), NA_real_)
    n_own <- .get_col(grp, paste0("n_", side))
    q <- .get_col(grp, "n_cov_ancova")
    q <- .q_or_na(ifelse(is.na(q), 0, q))   # convert_df()'s q = 0 default; q < 0 refused
    ratio <- list(
      arm = .q_ci(n_new - 1) / .q_ci(n_shared - 1),
      model = .q_ci(n_own + n_new - 2 - q) / .q_ci(n_own + n_shared - 2 - q),
      se = rep(1, k)
    )
    ci_pairs <- list(
      c("mean_ci_lo_", "mean_ci_up_", "mean_", "arm"),
      c("mean_pre_ci_lo_", "mean_pre_ci_up_", "mean_pre_", "arm"),
      c("mean_change_ci_lo_", "mean_change_ci_up_", "mean_change_", "arm"),
      c("plot_mean_ci_lo_", "plot_mean_ci_up_", "plot_mean_", "arm"),
      c("ancova_mean_ci_lo_", "ancova_mean_ci_up_", "ancova_mean_", "model"),
      c("ancova_mean_pre_ci_lo_", "ancova_mean_pre_ci_up_", "ancova_mean_pre_", "model"),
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
    # the other arm's ANCOVA interval moves with the model df of a divided row only (a row
    # without its own shared size is not divided, and its model df is not changed)
    model_own <- ifelse(is.na(n_old), 1, ratio[["model"]])
    for (cp in ci_pairs) {
      grp <- .rescale_about_mean(grp, other_side, cp, scale * ratio[[cp[4]]])
      if (cp[4] == "model") grp <- .rescale_about_mean(grp, side, cp, model_own)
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
      ok <- !is.na(p) & p > 0 & p <= 1 & !is.na(n_new) & n_new >= 2 & !is.na(n_shared) & n_shared >= 2
      t_old <- qt(p[ok] / 2, n_shared[ok] - 1, lower.tail = FALSE)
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
    # and for a Hedges' g of the changes of the two groups, corrected by J on the same
    # n_exp + n_nexp - 2 degrees of freedom (es_from_hedges_g_change()); a Cohen's d of the
    # changes is kept (2026-12-01)
    if ("hedges_g_change" %in% colnames(grp)) {
      jg_ratio <- suppressWarnings(.d_j(n_own + n_new - 2) / .d_j(n_own + n_shared - 2))
      ok_g <- is.finite(jg_ratio)
      grp[["hedges_g_change"]][ok_g] <- grp[["hedges_g_change"]][ok_g] * jg_ratio[ok_g]
    }

    # The F or the t of the covariate of an ANCOVA gives the correlation cov_outcome_r stands for through
    # its degrees of freedom, r^2 = F / (F + df), df = n_exp + n_nexp - 3: rescaled to keep that correlation,
    # which does not depend on n. NA on a row whose sizes do not give it
    df_ratio <- (n_own + n_new - 3) / (n_own + n_shared - 3)
    df_ratio[!is.na(n_old) & !(is.finite(df_ratio) & df_ratio > 0)] <- NA_real_
    df_ratio[is.na(n_old)] <- 1
    if ("cov_ancova_f" %in% colnames(grp)) grp[["cov_ancova_f"]] <- grp[["cov_ancova_f"]] * df_ratio
    if ("cov_ancova_t" %in% colnames(grp)) grp[["cov_ancova_t"]] <- grp[["cov_ancova_t"]] * sqrt(df_ratio)

    # The shared arm's quantiles themselves cannot be carried past the split: the median
    # routes estimate its SD as IQR / eta(n) and range / xi(n), and (median + range) its
    # mean with a 1/n term, so at the divided n the same quartiles describe a different
    # arm (range-based SD x 1.32 on an n = 10 -> 5 split, xi(10) / xi(5)), and no
    # rescaling of the quantiles keeps both the mean and the SD. A quantile-only arm was
    # converted to a mean and SD at the undivided n above, so the arm is kept through
    # them; the warning is left for an arm the conversion could not reach (a mean or an
    # SD without the other, or quantiles out of order or incomplete), which is lost with its
    # quantiles. On the divided rows only: a row without its own size is not divided, and its
    # quantiles, which no method reads without that size, are left as entered. Kept too on a
    # row whose arm has no spread (every quantile it gives at one value, .pool_flat_arm(), with its
    # SD of 0): they give the same mean and the same SD of 0 at any size, and convert_df()
    # accepts that SD of 0 only beside them (Q-L2-1 of 2026-11-21, gE-07).
    m_sh <- .get_col(grp, paste0("mean_", other_side))
    sd_sh <- .get_col(grp, paste0("mean_sd_", other_side))
    drop_q <- !is.na(n_old) & !(.pool_flat_arm(grp, other_side) & sd_sh %in% 0)
    for (qc in .quantile_cols(other_side)) {
      if (!qc %in% colnames(grp)) next
      if (any(drop_q & !is.na(grp[[qc]]) & (is.na(m_sh) | is.na(sd_sh)))) {
        quantiles_dropped <- c(quantiles_dropped, qc)
      }
      grp[[qc]][drop_q] <- NA_real_
    }
  }
  # the columns rescaled with the shared size that a row without its own size loses
  .warn_shared_not_divided(rescaled_before, grp, other_side, is.na(n_old), labs, grp[[study_id_col]][1])
  if (length(quantiles_dropped)) {
    warning(paste0("Study '", grp[[study_id_col]][1],
                   "': the shared arm's median / quartiles / range (",
                   paste(quantiles_dropped, collapse = ", "),
                   ") were set to NA after the split, and could not be converted to a ",
                   "mean and SD first (the arm reports a mean or an SD without the other, ",
                   "or its quantiles are out of order or incomplete). The SD (and, from a range, the mean) that the ",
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
  # Each row divides its own counts (Q-L2-2): rows giving the same table get the allocation of
  # one shared arm, a row that leaves a count empty keeps it empty (named above).
  cases_col <- paste0("n_cases_", other_side)
  ctrl_col  <- paste0("n_controls_", other_side)
  # A negative shared count is no count (audit 2026-11-07, mA-01): divided, -5 became
  # -2 / -3, the margins and the non-events (n - events = 27 / 28) were built from it, and
  # the impossible cell no longer reached the input checks of convert_df(). It is not
  # divided: set to NA on its row, and named in a warning.
  neg_shared <- character(0)
  neg_rows <- integer(0)
  for (cc in c(cases_col, ctrl_col)) {
    if (!cc %in% colnames(grp)) next
    v1 <- suppressWarnings(as.numeric(grp[[cc]]))
    neg <- which(!is.na(v1) & v1 < 0)
    if (length(neg)) {
      neg_shared <- c(neg_shared, paste0("'", cc, "' = ", paste(format(unique(v1[neg])), collapse = "/")))
      neg_rows <- union(neg_rows, neg)
      grp[[cc]][neg] <- NA_real_
    }
  }
  if (length(neg_shared)) {
    warning(paste0("Study '", grp[[study_id_col]][1], "': the shared arm's ",
                   paste(neg_shared, collapse = " and "), " cannot be a count of ",
                   "participants, so it was not divided across the comparisons: it was set ",
                   "to NA on ", if (length(neg_rows) > 1L) "rows " else "row ",
                   paste(labs[sort(neg_rows)], collapse = ", "), ", and no margin is built from it."),
            call. = FALSE)
  }
  cases_old <- suppressWarnings(as.numeric(.get_col(grp, cases_col)))
  ctrl_old <- suppressWarnings(as.numeric(.get_col(grp, ctrl_col)))
  if (cases_col %in% colnames(grp)) grp[[cases_col]] <- .split_share(cases_old)
  if (ctrl_col %in% colnames(grp)) {
    # the non-events of a row whose own table adds up are its divided size minus its divided
    # events, so that events + non-events = n on every row (audit 2026-09-19 F5)
    n_alloc <- if (n_col %in% colnames(grp)) grp[[n_col]] else rep(NA_real_, k)
    cases_new <- if (cases_col %in% colnames(grp)) grp[[cases_col]] else rep(NA_real_, k)
    coherent <- !is.na(cases_old) & !is.na(ctrl_old) & !is.na(n_old) & !is.na(n_alloc) &
      abs(cases_old + ctrl_old - n_old) < 1e-9
    grp[[ctrl_col]] <- ifelse(coherent, n_alloc - cases_new, .split_share(ctrl_old))
  }

  # The ordered categories of the shared arm, divided so that the categories of a row add up to its
  # share of the group: the participants, taken in the order of the categories, go to the rows in
  # turn. A row whose categories are not whole numbers is left as entered, for convert_df() to name.
  ord_cols <- intersect(.ordinal_cols(other_side), colnames(grp))
  for (i in seq_len(k)) {
    v <- as.numeric(unlist(grp[i, ord_cols]))
    given <- which(!is.na(v))
    if (!length(given) || any(v[given] < 0 | v[given] != round(v[given]))) next
    share <- ceiling((cumsum(v[given]) - i + 1) / k)
    grp[i, ord_cols[given]] <- as.list(diff(c(0, share)))
  }

  # The shared arm's person-time is divided with its counts: dividing the events
  # alone halved the control rate and doubled every incidence rate ratio
  # (AUDIT-2026-09-07). Continuous, so no floor / remainder handling; each row its own.
  tc <- paste0("time_", other_side)
  if (tc %in% colnames(grp)) grp[[tc]] <- suppressWarnings(as.numeric(grp[[tc]])) / k

  # Comparison-level statistics whose value depends on the shared arm's n (test
  # statistics, p-values, standard errors and confidence limits of a contrast) were
  # computed on the ORIGINAL n and cannot be made consistent with the divided one:
  # a Student t kept beside the halved control n inverted to d = 1.155 where the
  # data give 1 (audit 2026-09-19 F2). They are set to NA (and named in the warning
  # below); the n-free point estimates (cohen_d, md, or, rr, pearson_r, ...) are
  # kept, and convert_df() rebuilds their uncertainty from the divided n.
  n_dependent <- c(
    "user_se_crude", "user_ci_lo_crude", "user_ci_up_crude",
    "user_se_adj", "user_ci_lo_adj", "user_ci_up_adj", "user_pval_adj",
    "linreg_t", "linreg_b_se", "linreg_b_ci_lo", "linreg_b_ci_up", "linreg_b_pval", "logreg_t",
    "md_se", "md_ci_lo", "md_ci_up", "md_pval",
    "student_t", "student_t_pval", "anova_f", "anova_f_pval", "pt_bis_r_pval",
    # (the t or F that compares the changes of the two groups reads both group sizes too)
    "student_t_change", "student_t_change_pval", "anova_f_change", "anova_f_change_pval", "etasq_change",
    # (and so does the dispersion of the difference of the mean changes, which is kept itself as
    # md is: md_change, and a d of the changes, do not contain n)
    "md_change_se", "md_change_ci_lo", "md_change_ci_up", "md_change_pval",
    # (and that of the difference in slope)
    "slope_md_se", "slope_md_ci_lo", "slope_md_ci_up", "slope_md_t", "slope_md_pval",
    # (and a Mann-Whitney statistic: its z, U and p-value depend on the two group sizes)
    "mann_whitney_z", "mann_whitney_u", "mann_whitney_pval", "mann_whitney_z_change",
    "mann_whitney_u_change", "mann_whitney_pval_change",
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
    ns_given <- suppressWarnings(as.numeric(grp[["n_sample"]]))
    # only from two arms of more than zero participants (S12, kC-03)
    grp[["n_sample"]] <- .total_from_arms(rep(NA_real_, k), n_exp_vals, n_nexp_vals)
    # A total given on a row that the split cannot rebuild, because the row does not give the
    # size of both groups (by their sizes or their 2x2 cells, which convert_df() reads) and the
    # missing one could not be read from n_sample (.pool_complete_arms(): no group given, or
    # n_sample not larger than the group given): set to NA, it was lost in silence (the fallback
    # of fB-04). The rows of a shared arm smaller than the number of comparisons have their own
    # warning above, and so have the rows whose size .pool_complete_arms() did not read (a study
    # whose n_sample is a trial's total, a shared size entered on another row: eE-01, eE-04).
    known <- function(s) !is.na(.get_col(grp, paste0("n_", s))) | !is.na(.pool_cells_n(grp, s))
    lost <- !is.na(ns_given) & is.na(grp[["n_sample"]]) & !(known("exp") & known("nexp"))
    lost[empty_rows] <- FALSE
    # a row whose size was not read from n_sample has its own warning, which says that its
    # n_sample is set to NA (eE-01, eE-04)
    lost[labs %in% as.numeric(sub("\r.*$", "", not_read))] <- FALSE
    if (any(lost)) {
      bits <- vapply(which(lost), function(i) {
        # the size of the group the row gives, before the division (its size or its 2x2 cells):
        # the shared size is n_old, the 2x2 cells are divided after `rescaled_before`
        one_row <- rescaled_before[i, , drop = FALSE]
        gv <- vapply(c("exp", "nexp"), function(s) {
          v <- if (s == other_side) n_old[i] else suppressWarnings(as.numeric(.get_col(one_row, paste0("n_", s))))
          if (is.na(v)) .pool_cells_n(one_row, s) else v
        }, numeric(1))
        gv <- gv[!is.na(gv)]
        paste0("row ", labs[i], " ('n_sample' = ", as.character(ns_given[i]),
               if (length(gv)) paste0(" beside a group of ", as.character(gv[1])) else ", no group size",
               ")")
      }, character(1))
      warning(paste0("Study '", grp[[study_id_col]][1], "': the split rebuilds 'n_sample' from the ",
                     "two group sizes, and ", paste(bits, collapse = ", "), " ",
                     if (sum(lost) > 1L) "do" else "does",
                     " not give them (a group is read as 'n_sample' minus the other group only ",
                     "when 'n_sample' is the larger), so 'n_sample' was set to NA there. Enter ",
                     "'n_exp' and 'n_nexp' on every row."), call. = FALSE)
    }
  }

  return(grp)
}
