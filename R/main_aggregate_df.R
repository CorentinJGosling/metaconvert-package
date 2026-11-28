#' Aggregate dependent effect sizes
#'
#' Combines dependent effect sizes, such as several outcomes, time points or subgroups of
#' one study, into one effect size per cluster before meta-analysis
#'
#' @param x Data frame with a column of effect sizes and a column of standard errors
#' @param dependence Source of the dependence, `"outcomes"` (the default), `"times"` or
#'   `"subgroups"` (see Details)
#' @param agg_fact Name of the column of clusters. Rows with the same value are combined,
#'   and a missing value is refused because its dependence is unknown. The names `es`,
#'   `se` and `row_index` are reserved for the result
#' @param es Name of the column of effect sizes (`"es"` by default)
#' @param se Name of the column of standard errors (`"se"` by default)
#' @param cor_unit Correlation between two effect sizes of a cluster (0.8 by default).
#'   Under `"outcomes"` it applies to any two outcomes, and under `"times"` to two time
#'   points one unit of `time_agg` apart, where a `cor_unit` column of the data takes
#'   precedence. It is ignored under `"subgroups"`
#' @param col_mean Columns summarised by their mean within each cluster
#' @param col_weighted_mean Columns summarised by their weighted mean within each cluster,
#'   with the weights in `weights`
#' @param weights Name of the column of weights of `col_weighted_mean`. With
#'   `na.rm = TRUE`, each moderator uses the rows with both a value and a weight
#' @param col_sum Columns summarised by their sum within each cluster
#' @param col_min Columns summarised by their minimum within each cluster
#' @param col_max Columns summarised by their maximum within each cluster
#' @param col_fact Categorical columns. The distinct values of a cluster are joined with
#'   "/", and a cluster with only missing values gets `NA`. A factor keeps its levels, in
#'   their order, followed by any joined labels
#' @param na.rm If `TRUE` (the default), missing values are ignored in the numeric
#'   summaries of the `col_*` arguments. It does not apply to the effect sizes, because a
#'   row with a missing `es` or `se` is always dropped from its cluster
#'
#' @details
#' `aggregate_df()` combines the effect sizes of each cluster into one effect size and its
#' standard error. Choose `dependence` by the source of the dependence.
#'
#' | `dependence` | Effect sizes combined |
#' |---|---|
#' | `"outcomes"` | Several outcomes of the same participants at one time point, with the correlation `cor_unit` |
#' | `"times"` | The same participants at several time points, given in a `time_agg` column |
#' | `"subgroups"` | Independent subgroups, such as boys and girls |
#'
#' Under `"outcomes"` and `"subgroups"`, the effect sizes are combined with the formulas of
#' Borenstein et al. (2009)
#'
#' Under `"times"`, the effect sizes are combined by generalized least squares under a
#' first-order autoregressive correlation, as `aggregate()` of metafor does with
#' `struct = "CAR"`. Two time points t units of `time_agg` apart are correlated
#' `cor_unit^t`.
#'
#' Some weights can be negative under this model, so the combined value can fall outside
#' the range of the estimates of the cluster
#'
#' For a ratio measure, the column passed to `es` must hold the logarithms of the effect
#' sizes
#'
#' ## Which columns survive
#' `aggregate_df()` returns the `agg_fact` column, the combined effect sizes and their
#' standard errors, and no other column of the input. A moderator that varies within a
#' cluster has no combined value, so the function does not guess one.
#'
#' To keep a moderator, name it in a `col_*` argument, or merge it back afterwards on the
#' `agg_fact` column. Merging is simpler for study-level variables such as the year of
#' publication, the country or the risk of bias.
#'
#' ## Checks
#' A row with a missing or infinite effect size, or with a standard error that is missing or
#' not a positive finite number, is dropped from its cluster with a warning. A cluster
#' with no usable row, or with an invalid correlation structure, gets `NA` with a warning.
#'
#' Under `"outcomes"`, the common correlation must lie above \eqn{-1/(k - 1)} and at most
#' 1, with k the number of outcomes retained. Under `"times"`, the correlation matrix must
#' be finite and positive definite, so negative correlations need integer time
#' differences and repeated time points or a correlation of 1 are refused.
#'
#' Moderator columns must not include the clustering column or the reserved names `es`,
#' `se`, `row_index` and `agg`
#'
#' @return
#' A data frame with the `agg_fact` column, the combined effect size and its standard
#' error, the columns named in the `col_*` arguments, and no other column of the input
#' (see "Which columns survive" in Details)
#'
#' | Column | Content |
#' |---|---|
#' | `row_index` | Row number in the original data |
#' | `es` | Combined effect size |
#' | `se` | Standard error of the combined effect size |
#' | Other columns | Columns named in the `col_*` arguments |
#'
#' @references
#' Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R. (2009). Introduction to meta-analysis. John Wiley & Sons.
#'
#' @export aggregate_df
#'
#' @md
#'
#' @examples
#' # rows of df.haza without a crude effect size are left out of their cluster, and a
#' # warning counts them; ?df.haza describes the three rows the input checks flag
#' res <- summary(convert_df(df.haza, measure = "d"))
#' aggregate_df(res, dependence = "outcomes", cor_unit = 0.8,
#'              agg_fact = "study_id", es = "es_crude", se = "se_crude",
#'              col_fact = c("outcome", "type_publication"))
#'
aggregate_df <- function(x, dependence = "outcomes", cor_unit = 0.8,
                         agg_fact, es = "es", se = "se",
                         col_mean = NA, col_weighted_mean = NA, weights = NA,
                         col_sum = NA, col_min = NA, col_max = NA,
                         col_fact = NA, na.rm = TRUE) {
  # x=x_mult_outcome; dependence = "outcomes"; cor_unit = 0.8;
  # agg_fact = "ID"; es = "value"; se = "se";
  # col_mean = NA; col_weighted_mean = NA; weights = NA;
  # col_sum = NA; col_min = NA; col_max = NA;
  # col_fact = "row_index"; na.rm = TRUE
  # The arguments are checked under their own names, case and surrounding spaces folded and
  # a factor read by its label, as the options of convert_df() (broad audit of 59f8bb0,
  # hX-03 / hX-04: 'Outcomes' stopped, NULL or two values stopped on an internal error of R,
  # and na.rm = 'zzz' was read as FALSE without a word).
  dependence <- .validate_choice_argument(dependence, "dependence",
                                          c("outcomes", "times", "subgroups"))
  na.rm <- .validate_flag_argument(na.rm, "na.rm")
  if (!is.data.frame(x)) {
    stop("'x' must be a data frame.", call. = FALSE)
  }
  # A tibble (readxl, readr) or a data.table is read as a data frame: on a tibble,
  # x[, agg_fact] stays a table of one column, so split() put every cluster with several
  # rows into ONE group (es 0.35 for two clusters of 0.55 and 0.15) and the moderators
  # stopped on an internal error of R (hX-08). .check_data() does the same for convert_df().
  x <- as.data.frame(x)
  # cor_unit is read under "outcomes", and under "times" when the data have no cor_unit
  # column. An empty value (NULL) stopped there on an internal error of R; any other value
  # that is not a correlation keeps the per-cluster NA and its warning (the 2026-09-12 rule,
  # pinned in test-audit-2026-09-12-aggregation.R).
  if ((dependence == "outcomes" || (dependence == "times" && !"cor_unit" %in% colnames(x))) &&
      length(cor_unit) == 0L) {
    stop("The 'cor_unit' argument is empty. It must be a single number, the correlation ",
         "between two effect sizes of a cluster.", call. = FALSE)
  }

  if ((missing(es) & !"es" %in% colnames(x)) | (missing(se) & !"se" %in% colnames(x))) {
    stop(paste0("Please indicate the column names storing information on the effect size values and standard errors using the 'es' & 'se' arguments"))
  }
  if ((missing(es) & "es" %in% colnames(x))) {
    es <- "es"
  }
  if ((missing(se) & "se" %in% colnames(x))) {
    se <- "se"
  }

  if (length(es) > 1 | length(se) > 1) {
    stop("The 'es' and 'se' arguments must each name a single column (es = '",
         paste(es, collapse = "', '"), "', se = '", paste(se, collapse = "', '"), "').",
         call. = FALSE)
  }
  if (!es %in% colnames(x) | !se %in% colnames(x)) {
    stop(paste0("The '", es, "' or the '", se, "' variable has not been found in your dataset"))
  }

  if (length(agg_fact) != 1L || is.na(agg_fact) || !agg_fact %in% names(x)) {
    stop("'agg_fact' must name one column in 'x'.", call. = FALSE)
  }
  if (agg_fact %in% c("es", "se", "row_index")) {
    stop(sprintf("Cluster column '%s' uses a reserved result name; rename it before aggregation.",
                 agg_fact), call. = FALSE)
  }
  # A blank or whitespace-only cell is a missing ID too: read.csv() gives "" for an empty
  # cell, and "" is a valid split() key, so two blank-ID studies were merged into one
  # cluster and relabelled "1" (audit 2026-09-13, P2-11). Only the summary(convert_df())
  # path is protected by .check_data()'s "" -> NA mapping; a frame built by hand is not.
  missing_id <- which(is.na(x[[agg_fact]]) | trimws(as.character(x[[agg_fact]])) == "")
  if (length(missing_id)) {
    stop(sprintf("Column '%s' has missing cluster IDs in rows: %s. Supply an ID for each row before aggregation.",
                 agg_fact, paste(missing_id, collapse = ", ")), call. = FALSE)
  }
  if (anyDuplicated(names(x))) {
    stop("Column names in 'x' must be unique before aggregation.", call. = FALSE)
  }
  moderators <- as.character(na.omit(c(col_mean, col_weighted_mean, col_sum,
                                        col_min, col_max, col_fact)))
  # a column named in a col_* argument or in weights that is not in x stopped on R's
  # "undefined columns selected", which names no argument (hX-04)
  named <- list(col_mean = col_mean, col_weighted_mean = col_weighted_mean, weights = weights,
                col_sum = col_sum, col_min = col_min, col_max = col_max, col_fact = col_fact)
  absent <- vapply(names(named), function(a) {
    miss <- setdiff(as.character(na.omit(named[[a]])), names(x))
    if (length(miss)) paste0(a, " ('", paste(miss, collapse = "', '"), "')") else ""
  }, character(1))
  if (any(nzchar(absent))) {
    stop("Column(s) named in ", paste(absent[nzchar(absent)], collapse = ", "),
         " not found in 'x'.", call. = FALSE)
  }
  collisions <- intersect(moderators, c("es", "se", "row_index", "agg", agg_fact))
  if (length(collisions)) {
    stop(sprintf("Moderator column(s) %s use reserved or already returned names; rename these columns or remove them from col_*.",
                 paste(shQuote(collisions), collapse = ", ")), call. = FALSE)
  }

  # A row whose es or se is missing is left out of its cluster in every mode, whatever
  # na.rm says (na.rm governs the moderator summaries only). With na.rm = TRUE such a
  # row left without the warning the help page announces, and with na.rm = FALSE an
  # es of NA beside a finite se gave the cluster es = NA with a finite se (audit
  # 2026-10-07). One warning for the call; a singleton row passes through unchanged.
  .ids <- as.character(x[[agg_fact]])
  .miss_es <- (is.na(x[[es]]) | is.na(x[[se]])) & .ids %in% .ids[duplicated(.ids)]
  if (any(.miss_es)) {
    warning(sprintf(paste0("aggregate_df: %d row(s) with a missing '%s' or '%s' were left ",
                           "out of their cluster before combination (a cluster with no ",
                           "usable row returns NA)."), sum(.miss_es), es, se),
            call. = FALSE)
  }

  if (dependence == "outcomes") {
    res <- .agg.outcomes(
      x = x, agg_fact = agg_fact, es = es, se = se,
      cor_unit = cor_unit,
      col_mean = col_mean,
      col_weighted_mean = col_weighted_mean, weights = weights,
      col_sum = col_sum, col_min = col_min, col_max = col_max,
      col_fact = col_fact, na.rm = na.rm
    )
  } else if (dependence == "times") {
    res <- .agg.times(
      x = x, agg_fact = agg_fact, es = es, se = se,
      cor_unit = cor_unit,
      col_mean = col_mean,
      col_weighted_mean = col_weighted_mean, weights = weights,
      col_sum = col_sum, col_min = col_min, col_max = col_max,
      col_fact = col_fact, na.rm = na.rm
    )
  } else {
    res <- .agg.subgroups(
      x = x, agg_fact = agg_fact, es = es, se = se,
      col_mean = col_mean,
      col_weighted_mean = col_weighted_mean, weights = weights,
      col_sum = col_sum, col_min = col_min, col_max = col_max,
      col_fact = col_fact, na.rm = na.rm
    )
  }

  # A factor moderator comes back as a factor with its own levels, in its own order, the
  # combined "a / b" labels appended: the aggregated rows carry labels and the singleton
  # rows the factor, and rbind() returned a factor, a character vector or the integer
  # codes depending on which part came first (audit 2026-09-23 #4).
  for (col in intersect(as.character(na.omit(col_fact)), names(res))) {
    if (is.factor(x[[col]])) {
      lab <- as.character(res[[col]])
      res[[col]] <- factor(lab, levels = unique(c(levels(x[[col]]), lab[!is.na(lab)])))
    }
  }

  # The cluster column keeps its type: split() names are character, so a numeric ID
  # came back as character whenever some cluster was aggregated (sorting "10" before
  # "2"), and numeric when none was (audit 2026-10-07).
  if (agg_fact %in% names(res) && is.numeric(x[[agg_fact]]) && !is.numeric(res[[agg_fact]])) {
    res[[agg_fact]] <- if (is.integer(x[[agg_fact]])) {
      as.integer(as.character(res[[agg_fact]]))
    } else {
      as.numeric(as.character(res[[agg_fact]]))
    }
  }

  rownames(res) <- seq_len(nrow(res))
  return(res)
}

# Assign from the original frame: appending canonical names with cbind() lets
# an existing es/se/row_index silently shadow the explicitly selected columns.
.agg_frame <- function(x, es, se) {
  ans <- x
  ans$es <- x[[es]]
  ans$se <- x[[se]]
  ans$row_index <- seq_len(nrow(x))
  ans
}

# The rows a cluster's combination keeps: an effect size and a finite positive SE, the
# rule of .unique_es_subgroups() / _outcomes() / _times(). The moderators are summarised
# over the same rows (audit 2026-11-02, G-09): they were summarised over the whole
# cluster, so a subgroup left out of the combination for its missing es still added its
# 400 participants and its mean age to the cluster's moderators, while
# metafor::aggregate.escalc() drops such a row from every variable.
.agg_usable <- function(x) {
  # a finite estimate too (hX-10 of the broad audit of 59f8bb0): an es of Inf entered the
  # combination and gave the cluster es = Inf beside a finite SE, without a warning, while
  # an SE of Inf was dropped and counted
  !is.na(x$es) & !is.na(x$se) & is.finite(x$es) & is.finite(x$se) & x$se > 0
}

# The moderator summaries of the aggregated clusters, over the rows `x` passed in (the
# usable rows of the clusters with more than one row). A cluster with no usable row is
# absent from these frames; the merge with the combined estimates keeps it (all.x),
# with NA moderators, as its estimate is NA.
.agg_moderator_frames <- function(x, agg_fact, col_mean, col_weighted_mean, weights,
                                  col_sum, col_min, col_max, col_fact, na.rm) {
  out <- list()
  if (nrow(x) == 0) return(out)
  by_agg <- list(agg = x[, agg_fact])
  if (any(!is.na(col_mean))) {
    df_mean <- aggregate.data.frame(x[, col_mean], by = by_agg, FUN = .mean_na, na.rm = na.rm)
    colnames(df_mean) <- c("agg", col_mean)
    out$mean <- df_mean
  }
  if (any(!is.na(col_weighted_mean))) {
    out$w_mean <- .agg_weighted_means(x, agg_fact, col_weighted_mean, weights, na.rm)
  }
  if (any(!is.na(col_sum))) {
    df_sum <- aggregate.data.frame(x[, col_sum], by = by_agg, FUN = .sum_na, na.rm = na.rm)
    colnames(df_sum) <- c("agg", col_sum)
    out$sum <- df_sum
  }
  if (any(!is.na(col_min))) {
    df_min <- aggregate.data.frame(x[, col_min], by = by_agg, FUN = .min_na, na.rm = na.rm)
    colnames(df_min) <- c("agg", col_min)
    out$min <- df_min
  }
  if (any(!is.na(col_max))) {
    df_max <- aggregate.data.frame(x[, col_max], by = by_agg, FUN = .max_na, na.rm = na.rm)
    colnames(df_max) <- c("agg", col_max)
    out$max <- df_max
  }
  if (any(!is.na(col_fact))) {
    df_fact <- aggregate.data.frame(x[, col_fact], by = by_agg, FUN = .agg.fact, na.rm = na.rm)
    colnames(df_fact) <- c("agg", col_fact)
    out$fact <- df_fact
  }
  out
}

# Combined estimates first, so that merge(all.x = TRUE) keeps every cluster.
.agg_merge_parts <- function(agg_bor, mods) {
  parts <- Filter(is.data.frame, c(list(agg_bor), unname(mods)))
  Reduce(function(a, b) merge(a, b, by = "agg", all.x = TRUE), parts)
}

.agg_weighted_means <- function(x, agg_fact, columns, weights, na.rm) {
  groups <- split(seq_len(nrow(x)), as.character(x[[agg_fact]]))
  ans <- data.frame(agg = names(groups), stringsAsFactors = FALSE)
  for (column in columns) {
    ans[[column]] <- vapply(groups, function(idx) {
      value <- x[[column]][idx]
      weight <- x[[weights]][idx]
      if (na.rm) {
        keep <- !is.na(value) & !is.na(weight)
        value <- value[keep]
        weight <- weight[keep]
      }
      if (!length(value) || isTRUE(sum(weight) == 0)) return(NA_real_)
      stats::weighted.mean(value, weight, na.rm = FALSE)
    }, numeric(1))
  }
  ans
}

.agg.subgroups <- function(x, agg_fact, es, se,
                           col_mean = NA, col_weighted_mean = NA, weights = NA,
                           col_sum = NA, col_min = NA, col_max = NA,
                           col_fact = NA, na.rm = TRUE) {
  cols <- c(col_mean, col_weighted_mean, col_sum, col_min, col_max, col_fact)

  dup_col <- ifelse(length(na.omit(cols)) > 0, any(duplicated(na.omit(cols))), FALSE)

  if (dup_col) {
    stop("Each column of your dataset can be aggregated only once.")
  }

  if (any(!is.na(col_weighted_mean) & is.na(weights))) {
    stop("You should specify the 'weights' argument when requesting to calculate a weighted mean for some columns.")
  }

  df_mean <- df_w_mean <- df_sum <- df_min <- df_max <- df_fact <- NA

  dup_row <- duplicated(x[, agg_fact]) | duplicated(x[, agg_fact], fromLast = TRUE)

  x_tot <- .agg_frame(x, es, se)

  x_unique <- x_tot[!dup_row, ]

  x <- x_tot[dup_row, ]

  if (nrow(x) == length(unique(x[, agg_fact]))) {
    # no agg_fact value is repeated: nothing to aggregate. Return the documented shape
    # (row_index, agg_fact, es, se and the requested moderator columns), not every input
    # column with a duplicated 'se' name (AUDIT-2026-09-07).
    warning("No 'agg_fact' value is repeated, so there is nothing to aggregate; the rows are returned unchanged.")
    keep <- intersect(c("row_index", agg_fact, "es", "se", as.character(na.omit(cols))),
                      colnames(x_unique))
    return(x_unique[, unique(keep), drop = FALSE])
  }

  # Split on a character key: split() on a factor keeps an (empty) group for
  # every unused level, which would slip past the guards and inject phantom
  # all-NA rows into the output.
  x_split <- split(x, as.character(x[, agg_fact]))

  agg_bor <- do.call(rbind, lapply(x_split, .unique_es_subgroups, na.rm = na.rm))

  agg_bor$agg <- row.names(agg_bor)
  # agg_bor$agg <- unique(x[, agg_fact])

  # The moderators over the rows the combination keeps (see .agg_usable()). Only the
  # frames actually built are merged: the unused col_* placeholders default to scalar
  # NA, and merging against them used to append an artifact column named 'y'.
  mods <- .agg_moderator_frames(x[.agg_usable(x), , drop = FALSE], agg_fact,
                                col_mean, col_weighted_mean, weights,
                                col_sum, col_min, col_max, col_fact, na.rm)
  df_add <- .agg_merge_parts(agg_bor, mods)

  first <- c(
    which(colnames(df_add) == "row_index"),
    which(colnames(df_add) == "agg")
  )

  df_add_clean <- cbind(df_add[, first], df_add[, -first])

  colnames(df_add_clean)[colnames(df_add_clean) == "agg"] <- agg_fact

  df_return <- rbind(x_unique[, colnames(df_add_clean)], df_add_clean)

  res <- df_return[order(df_return$row_index), ]
  rownames(res) <- 1:nrow(res)

  return(res)
}
.sum_na <- function(x, na.rm) {
  if (sum(is.na(x)) == length(x) & na.rm == TRUE) {
    NA
  } else {
    sum(x, na.rm = na.rm)
  }
}
.mean_na <- function(x, na.rm) {
  if (sum(is.na(x)) == length(x) & na.rm == TRUE) {
    NA
  } else {
    mean(x, na.rm = na.rm)
  }
}
.min_na <- function(x, na.rm) {
  if (sum(is.na(x)) == length(x) & na.rm == TRUE) {
    NA
  } else {
    min(x, na.rm = na.rm)
  }
}
.max_na <- function(x, na.rm) {
  if (sum(is.na(x)) == length(x) & na.rm == TRUE) {
    NA
  } else {
    max(x, na.rm = na.rm)
  }
}

.agg.outcomes <- function(x, agg_fact, es, se,
                          col_mean, col_weighted_mean, weights,
                          col_sum, col_min, col_max,
                          col_fact, cor_unit, na.rm) {
  cols <- c(col_mean, col_weighted_mean, col_sum, col_min, col_max, col_fact)

  dup_col <- ifelse(length(na.omit(cols)) > 0, any(duplicated(na.omit(cols))), FALSE)

  if (dup_col) {
    stop("Each column of your dataset can be aggregated only once.")
  }

  if (any(!is.na(col_weighted_mean) & is.na(weights))) {
    stop("You should specify the 'weights' argument when requesting to calculate a weighted mean for some columns.")
  }

  df_mean <- df_w_mean <- df_sum <- df_min <- df_max <- df_fact <- NA


  dup_row <- duplicated(x[, agg_fact]) | duplicated(x[, agg_fact], fromLast = TRUE)

  x_tot <- .agg_frame(x, es, se)

  x_unique <- x_tot[!dup_row, ]

  x <- x_tot[dup_row, ]

  if (nrow(x) == length(unique(x[, agg_fact]))) {
    # no agg_fact value is repeated: nothing to aggregate. Return the documented shape
    # (row_index, agg_fact, es, se and the requested moderator columns), not every input
    # column with a duplicated 'se' name (AUDIT-2026-09-07).
    warning("No 'agg_fact' value is repeated, so there is nothing to aggregate; the rows are returned unchanged.")
    keep <- intersect(c("row_index", agg_fact, "es", "se", as.character(na.omit(cols))),
                      colnames(x_unique))
    return(x_unique[, unique(keep), drop = FALSE])
  }

  # Split on a character key: split() on a factor keeps an (empty) group for
  # every unused level, which would slip past the guards and inject phantom
  # all-NA rows into the output.
  x_split <- split(x, as.character(x[, agg_fact]))
  # measure = "SMD"
  agg_bor <- do.call(rbind, lapply(x_split, .unique_es_outcomes, cor_unit = cor_unit, na.rm = na.rm))

  agg_bor$agg <- row.names(agg_bor)

  # the moderators over the rows the combination keeps (see .agg.subgroups)
  mods <- .agg_moderator_frames(x[.agg_usable(x), , drop = FALSE], agg_fact,
                                col_mean, col_weighted_mean, weights,
                                col_sum, col_min, col_max, col_fact, na.rm)
  df_add <- .agg_merge_parts(agg_bor, mods)

  first <- c(
    which(colnames(df_add) == "row_index"),
    which(colnames(df_add) == "agg")
  )

  df_add_clean <- cbind(df_add[, first], df_add[, -first])

  colnames(df_add_clean)[colnames(df_add_clean) == "agg"] <- agg_fact

  df_return <- rbind(x_unique[, colnames(df_add_clean)], df_add_clean)

  res <- df_return[order(df_return$row_index), ]
  return(res)
}
.agg.times <- function(x, agg_fact, es, se,
                          col_mean, col_weighted_mean, weights,
                          col_sum, col_min, col_max,
                          col_fact, cor_unit, na.rm) {
  cols <- c(col_mean, col_weighted_mean, col_sum, col_min, col_max, col_fact)

  dup_col <- ifelse(length(na.omit(cols)) > 0, any(duplicated(na.omit(cols))), FALSE)

  if (dup_col) {
    stop("Each column of your dataset can be aggregated only once.")
  }

  if (any(!is.na(col_weighted_mean) & is.na(weights))) {
    stop("You should specify the 'weights' argument when requesting to calculate a weighted mean for some columns.")
  }

  df_mean <- df_w_mean <- df_sum <- df_min <- df_max <- df_fact <- NA


  dup_row <- duplicated(x[, agg_fact]) | duplicated(x[, agg_fact], fromLast = TRUE)

  x_tot <- .agg_frame(x, es, se)

  x_unique <- x_tot[!dup_row, ]

  x <- x_tot[dup_row, ]

  if (nrow(x) == length(unique(x[, agg_fact]))) {
    # no agg_fact value is repeated: nothing to aggregate. Return the documented shape
    # (row_index, agg_fact, es, se and the requested moderator columns), not every input
    # column with a duplicated 'se' name (AUDIT-2026-09-07).
    warning("No 'agg_fact' value is repeated, so there is nothing to aggregate; the rows are returned unchanged.")
    keep <- intersect(c("row_index", agg_fact, "es", "se", as.character(na.omit(cols))),
                      colnames(x_unique))
    return(x_unique[, unique(keep), drop = FALSE])
  }

  # dependence = "times" needs a per-row time index and a within-cluster
  # correlation. Require the time column, and fall back to the cor_unit argument
  # when the data carries no cor_unit column (a cor_unit column takes precedence
  # when present).
  if (!"time_agg" %in% colnames(x)) {
    stop("dependence = 'times' requires a 'time_agg' column giving the time-point (wave) of each effect size.")
  }
  if (!"cor_unit" %in% colnames(x)) {
    x$cor_unit <- cor_unit
  }

  # Split on a character key: split() on a factor keeps an (empty) group for
  # every unused level, which would slip past the guards and inject phantom
  # all-NA rows into the output.
  x_split <- split(x, as.character(x[, agg_fact]))
  agg_bor <- do.call(rbind, lapply(x_split, .unique_es_times, na.rm = na.rm))

  agg_bor$agg <- row.names(agg_bor)

  # the moderators over the rows the combination keeps (see .agg.subgroups)
  mods <- .agg_moderator_frames(x[.agg_usable(x), , drop = FALSE], agg_fact,
                                col_mean, col_weighted_mean, weights,
                                col_sum, col_min, col_max, col_fact, na.rm)
  df_add <- .agg_merge_parts(agg_bor, mods)

  first <- c(
    which(colnames(df_add) == "row_index"),
    which(colnames(df_add) == "agg")
  )

  df_add_clean <- cbind(df_add[, first], df_add[, -first])

  colnames(df_add_clean)[colnames(df_add_clean) == "agg"] <- agg_fact

  df_return <- rbind(x_unique[, colnames(df_add_clean)], df_add_clean)

  res <- df_return[order(df_return$row_index), ]
  return(res)
}

.unique_es_subgroups <- function(x, na.rm = TRUE) {
  row_index <- x$row_index[1]

  # Drop effect sizes with a missing es/se before combining, matching the
  # behaviour of metafor::aggregate.escalc() (which discards NA rows). Without
  # this, a single NA nullifies the whole cluster and can leave an incoherent
  # (es = NA, se = <valid>) pair.
  x <- x[!is.na(x$es) & !is.na(x$se), , drop = FALSE]   # whatever na.rm (see aggregate_df())
  # A non-positive or non-finite SE cannot enter inverse-variance weighting: 1/se^2
  # becomes Inf/NaN, which turns the combined estimate into Inf/Inf = NaN paired with
  # se = 0, which is incoherent. Drop such rows and warn so the loss is visible; se = 0
  # is itself pathological and is flagged upstream by the Tier-2 'SE is zero' check.
  # and an infinite estimate, the rule of .agg_usable() (hX-10)
  bad_se <- !.agg_usable(x)
  if (any(bad_se)) {
    warning(sprintf(
      "aggregate_df: dropped %d effect size(s) with an infinite value or a non-positive/non-finite SE from a subgroup cluster before inverse-variance combination.",
      sum(bad_se)))
    x <- x[!bad_se, , drop = FALSE]
  }
  if (nrow(x) == 0) {
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }

  weights <- 1 / (x$se^2)
  mean_es <- sum(weights * x$es) / sum(weights)
  se <- sqrt(1 / sum(weights))

  data.frame(es = mean_es, se = se, row_index = row_index)
}
.unique_es_outcomes <- function(x, cor_unit, na.rm = TRUE) {
  row_index <- x$row_index[1]

  x <- x[!is.na(x$es) & !is.na(x$se), , drop = FALSE]   # whatever na.rm (see aggregate_df())
  bad_se <- !.agg_usable(x)    # an infinite estimate too (hX-10)
  if (any(bad_se)) {
    warning(sprintf(
      "aggregate_df: dropped %d effect size(s) with an infinite value or a non-positive/non-finite SE from an outcome cluster before combination.",
      sum(bad_se)), call. = FALSE)
    x <- x[!bad_se, , drop = FALSE]
  }
  if (nrow(x) == 0) {
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }

  # The lower bound itself is refused (maintainer's decision Q8, audit 2026-11-02 H-11):
  # at r = -1/(k - 1) the composite variance of k outcomes with equal SEs is exactly 0,
  # an infinite weight in the meta-analysis (metafor::aggregate() refuses that matrix
  # too). A single retained outcome does not use the correlation.
  lower <- if (nrow(x) > 1L) -1 / (nrow(x) - 1L) else -1
  if (!is.numeric(cor_unit) || length(cor_unit) != 1L || !is.finite(cor_unit) ||
      cor_unit > 1 || (if (nrow(x) > 1L) cor_unit <= lower else cor_unit < lower)) {
    warning(sprintf("aggregate_df: the outcome correlation must be finite, greater than %g and at most 1 for %d retained outcomes; that cluster is returned as NA.",
                    lower, nrow(x)), call. = FALSE)
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }

  var_es <- x$se^2
  prod_se <- x$se %*% t(x$se)
  prod_se_r <- prod_se * cor_unit
  prod_se_r[lower.tri(prod_se_r)] <- 0
  diag(prod_se_r) <- 0

  mean_es <- mean(x$es)
  var <- (1 / length(x$es))^2 * (sum(var_es) + 2 * sum(prod_se_r))
  # At the PSD boundary, cancellation can leave a tiny negative roundoff.
  se <- sqrt(max(0, var))

  data.frame(es = mean_es, se = se, row_index = row_index)
}


.unique_es_times <- function(x, na.rm = TRUE) {
  row_index <- x[1, "row_index"]

  # NB: length(unique(.)) - a *count* of distinct values - not unique(.) > 1,
  # which tests the value and errors ("condition has length > 1") when a cluster
  # legitimately carries more than one cor_unit value.
  if (length(unique(x[, "cor_unit"])) > 1) {
    stop("cor_unit values should be constant within a cluster unit when 'dependence=times' is called")
  }
  cor_unit <- unique(x[, "cor_unit"])

  if (!is.numeric(cor_unit) || length(cor_unit) != 1L || !is.finite(cor_unit) ||
      abs(cor_unit) > 1) {
    warning("aggregate_df: the time correlation must be finite and between -1 and 1; that cluster is returned as NA.", call. = FALSE)
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }

  x <- x[!is.na(x[, "es"]) & !is.na(x[, "se"]), , drop = FALSE]   # whatever na.rm (see aggregate_df())
  # the same guard as .unique_es_subgroups(): a non-positive SE makes V singular and
  # used to abort the whole aggregate_df() call, every other cluster included
  bad_se <- !.agg_usable(x)    # an infinite estimate too (hX-10)
  if (any(bad_se)) {
    warning(sprintf(
      "aggregate_df: dropped %d effect size(s) with an infinite value or a non-positive/non-finite SE from a time cluster before GLS combination.",
      sum(bad_se)), call. = FALSE)
    x <- x[!bad_se, , drop = FALSE]
  }
  if (nrow(x) == 0) {
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }

  time <- x[, "time_agg"]
  if (!is.numeric(time) || any(!is.finite(time))) {
    warning("aggregate_df: 'time_agg' must contain finite numeric time points; that cluster is returned as NA.", call. = FALSE)
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }
  lag <- abs(outer(time, time, "-"))
  if (cor_unit < 0 && any(abs(lag - round(lag)) > sqrt(.Machine$double.eps))) {
    warning("aggregate_df: a negative time correlation requires integer time differences; that cluster is returned as NA.", call. = FALSE)
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }
  if (cor_unit < 0) lag <- round(lag)
  # These are exactly singular by construction. With unequal SEs, roundoff in
  # S %*% R %*% S can make chol() see a tiny positive pivot and manufacture a
  # near-zero SE, so refuse the structural singularity before factorisation.
  if (nrow(x) > 1L && (abs(cor_unit) == 1 || any(lag[upper.tri(lag)] == 0))) {
    warning("aggregate_df: the time covariance matrix is singular with perfect correlation or repeated time points; that cluster is returned as NA.", call. = FALSE)
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }
  R <- cor_unit^lag

  # nrow= guards the length-1 case: diag(scalar) would build an identity matrix.
  S <- diag(sqrt(x[, "se"]^2), nrow = nrow(x))
  V <- S %*% R %*% S

  W <- try(chol2inv(chol(V)), silent = TRUE)
  if (inherits(W, "try-error")) {
    # singular V (cor_unit = 1, or duplicated time points): this cluster cannot be
    # combined, the others can -- return NA for it rather than abort the call
    warning("aggregate_df: the covariance matrix of one time cluster is not positive definite (for example, singular with perfect correlation or repeated time points); that cluster is returned as NA.", call. = FALSE)
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }

  sum_W <- sum(W)
  mean_es <- sum(W %*% x[, "es"]) / sum_W
  se <- sqrt(1 / sum_W)

  data.frame(es = mean_es, se = se, row_index = row_index)
}

# One category per cluster: the single value, "a / b" when the rows disagree (sort()
# keeps a factor's level order), NA when every row is missing. Missing rows never enter
# the label, whatever na.rm says -- which is what both branches of the previous version
# did, sort() dropping the NA.
#
# A factor is returned as its LABEL. ifelse() stripped the class and returned the integer
# code, which the row binding with the singleton clusters turned into NA, into a new
# level named "2", or -- with no singleton -- into the numbers 2 / 1 (audit 2026-09-23
# #4); aggregate_df() restores the factor at the end. An all-missing cluster used to come
# back as the string "N/A", a category a meta-regression would fit, while a singleton
# with the same missing value stayed NA.
.agg.fact <- function(x, na.rm = TRUE) {
  vals <- unique(x[!is.na(x)])
  if (length(vals) == 0) return(NA)
  if (length(vals) == 1) return(if (is.factor(vals)) as.character(vals) else vals)
  paste(sort(vals), collapse = " / ")
}
