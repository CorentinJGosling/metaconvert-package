#' Aggregate a dataframe containing dependent effect sizes
#'
#' Combines dependent effect sizes (several outcomes, time points or subgroups of
#' the same study) into one effect size per cluster, usually a study, before
#' meta-analysis.
#'
#' @param x a data frame to aggregate, with a column of effect sizes and a column
#'   of standard errors.
#' @param dependence the source of the dependence: `"outcomes"` (default),
#'   `"times"` or `"subgroups"`. See Details.
#' @param agg_fact name of the column that holds the clusters: all rows with the
#'   same `agg_fact` value are aggregated together. Missing cluster IDs are
#'   refused, with their input row numbers, because their dependence is unknown.
#'   The result names `es`, `se` and `row_index` are reserved; rename a cluster
#'   column that uses one of these names first.
#' @param es name of the column of effect sizes (default `"es"`).
#' @param se name of the column of standard errors (default `"se"`).
#' @param cor_unit correlation between effect sizes from the same cluster (default
#'   0.8). Used when `dependence = "outcomes"`; with `dependence = "times"` it is a
#'   fallback when the data have no `cor_unit` column (see Details); ignored when
#'   `dependence = "subgroups"`.
#' @param col_mean names of the columns to summarise by their mean within each
#'   cluster.
#' @param col_weighted_mean names of the columns to summarise by their weighted mean
#'   within each cluster (weights in `weights`).
#' @param weights name of the column holding the weights of `col_weighted_mean`.
#'   With `na.rm = TRUE`, each moderator uses only rows with both an observed value
#'   and an observed weight.
#' @param col_sum names of the columns to summarise by their sum within each cluster.
#' @param col_min names of the columns to summarise by their minimum within each
#'   cluster.
#' @param col_max names of the columns to summarise by their maximum within each
#'   cluster.
#' @param col_fact names of categorical columns: the distinct values of a cluster
#'   are joined with a "/" character. A cluster whose rows are all missing gets
#'   `NA`, as a singleton with a missing value does. A factor column is returned as
#'   a factor with its own levels, in their original order, followed by any
#'   combined "a / b" labels.
#' @param na.rm a logical value: whether missing values are ignored when computing
#'   the `col_mean`, `col_weighted_mean`, `col_sum`, `col_min` and `col_max`
#'   summaries (default `TRUE`). It does not govern the effect sizes: in every
#'   dependence mode, a row whose `es` or `se` is missing, or whose `se` is not a
#'   finite positive number, is dropped from its cluster with a warning (a cluster
#'   with no usable row returns `NA`).
#'
#' @details
#' `aggregate_df()` combines the effect sizes of each cluster (all rows sharing the
#' same `agg_fact` value, usually a study) into one effect size and its standard
#' error. Choose `dependence` according to where the dependence comes from:
#' - `"outcomes"`: several effect sizes from the same participants at the same
#'   time point (e.g. several outcome measures), combined with the correlation
#'   `cor_unit`;
#' - `"times"`: effect sizes from the same participants at different time points
#'   (e.g. an RCT with several follow-up waves). This requires a `time_agg` column
#'   (the time point of each effect size) and a `cor_unit` column giving the
#'   within-cluster correlation (constant within each cluster; the `cor_unit`
#'   argument is used if the column is absent);
#' - `"subgroups"`: effect sizes from independent subgroups (e.g. one for boys and
#'   one for girls); `cor_unit` is ignored.
#'
#' If you are working with ratio measures, the column passed to `es` must hold the
#' effect sizes on the log scale.
#'
#' **Which columns survive.** `aggregate_df()` returns the aggregating factor, the
#' aggregated effect size and its standard error, and nothing else. Every other
#' column of the input, including the moderators a meta-regression will need, is
#' dropped without warning: a 40-column `summary()` frame comes back with four
#' columns. A column that varies within a cluster has no defined aggregated value,
#' so the function does not guess one. To keep a moderator, either:
#' - name it in `col_mean`, `col_weighted_mean`, `col_sum`, `col_min` or `col_max`
#'   (numeric, summarised across the cluster) or in `col_fact` (categorical); or
#' - merge it back afterwards on the aggregating factor, which is simpler for
#'   study-level variables that cannot vary within a study (publication year,
#'   country, risk-of-bias rating).
#'
#' ## Checks
#' A row whose standard error is missing, non-positive or non-finite is dropped
#' from its cluster with a warning. A cluster whose correlation structure is
#' invalid gets an `NA` estimate and SE, with a warning. For `"outcomes"`, the
#' common correlation must lie between -1/(k-1) and 1, k being the number of
#' outcomes retained (the lower bound itself is allowed). For `"times"`, the
#' correlation matrix must be finite and positive definite: negative correlations
#' require integer time differences, and repeated time points or a correlation of
#' 1 make the matrix singular.
#'
#' Moderator selectors must not include the clustering column or the reserved
#' names `es`, `se`, `row_index` or `agg`. Rename such a moderator before
#' aggregation, or omit a clustering column already returned.
#'
#' @return
#' A data frame containing the aggregating factor, the aggregated effect size and
#' its standard error, plus any columns named in the `col_*` arguments, and
#' no other column of the input. See "Which columns survive" in Details: a
#' moderator must either be named in a `col_*` argument or merged back afterwards
#' on the aggregating factor.
#' \tabular{ll}{
#'  \code{row_index} \tab the row number in the original dataset.\cr
#'  \tab \cr
#'  \code{es} \tab the aggregated effect size value.\cr
#'  \tab \cr
#'  \code{se} \tab the standard error of the aggregated effect size.\cr
#'  \tab \cr
#'  \code{...} \tab any columns indicated in the \code{col_*} arguments.\cr
#'  \tab \cr
#' }
#'
#' @export aggregate_df
#'
#' @md
#'
#' @examples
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
  if (!dependence %in% c("outcomes", "times", "subgroups")) {
    stop(paste0("'", paste(dependence, collapse = "', '"),
                "' not in tolerated values for the 'dependence' argument. Possible inputs are: ",
                "'outcomes', 'times' or 'subgroups'."), call. = FALSE)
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

  if (any(!is.na(col_mean))) {
    df_mean <- aggregate.data.frame(x[, col_mean],
                                    by = list(agg = x[, agg_fact]),
                                    FUN = .mean_na, na.rm = na.rm)
    colnames(df_mean) <- c("agg", col_mean)
  }
  if (any(!is.na(col_weighted_mean))) {
    df_w_mean <- .agg_weighted_means(x, agg_fact, col_weighted_mean, weights, na.rm)
  }

  if (any(!is.na(col_sum))) {
    df_sum <- aggregate.data.frame(x[, col_sum], by = list(agg = x[, agg_fact]),
                                   FUN = .sum_na, na.rm = na.rm)
    colnames(df_sum) <- c("agg", col_sum)
  }

  if (any(!is.na(col_min))) {
    df_min <- aggregate.data.frame(x[, col_min], by = list(agg = x[, agg_fact]),
                                   FUN = .min_na, na.rm = na.rm)
    colnames(df_min) <- c("agg", col_min)
  }

  if (any(!is.na(col_max))) {
    df_max <- aggregate.data.frame(x[, col_max], by = list(agg = x[, agg_fact]),
                                   FUN = .max_na, na.rm = na.rm)
    colnames(df_max) <- c("agg", col_max)
  }

  if (any(!is.na(col_fact))) {
    df_fact <- aggregate.data.frame(x[, col_fact], by = list(agg = x[, agg_fact]),
                                    FUN = .agg.fact, na.rm = na.rm)
    colnames(df_fact) <- c("agg", col_fact)
  }

  # Merge only the frames that were actually built. The unused col_* placeholders
  # default to scalar NA; merging against them used to append an artifact column
  # named 'y' (later stripped with subset(-c(y))) - a landmine that collided with
  # and destroyed any real user column named 'y'.
  parts <- Filter(is.data.frame, list(agg_bor, df_mean, df_w_mean,
                                      df_sum, df_min, df_max, df_fact))
  df_add <- Reduce(function(a, b) merge(a, b), parts)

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

  if (any(!is.na(col_mean))) {
    df_mean <- aggregate.data.frame(x[, col_mean], by = list(agg = x[, agg_fact]), FUN = .mean_na, na.rm = na.rm)
    colnames(df_mean) <- c("agg", col_mean)
  }

  if (any(!is.na(col_weighted_mean))) {
    df_w_mean <- .agg_weighted_means(x, agg_fact, col_weighted_mean, weights, na.rm)
  }

  if (any(!is.na(col_sum))) {
    df_sum <- aggregate.data.frame(x[, col_sum], by = list(agg = x[, agg_fact]),
                                   FUN = .sum_na, na.rm = na.rm)
    colnames(df_sum) <- c("agg", col_sum)
  }

  if (any(!is.na(col_min))) {
    df_min <- aggregate.data.frame(x[, col_min],
                                   by = list(agg = x[, agg_fact]),
                                   FUN = .min_na, na.rm = na.rm)
    colnames(df_min) <- c("agg", col_min)
  }

  if (any(!is.na(col_max))) {
    df_max <- aggregate.data.frame(x[, col_max],
                                   by = list(agg = x[, agg_fact]),
                                   FUN = .max_na, na.rm = na.rm)
    colnames(df_max) <- c("agg", col_max)
  }

  if (any(!is.na(col_fact))) {
    df_fact <- aggregate.data.frame(x[, col_fact],
                                    by = list(agg = x[, agg_fact]),
                                    FUN = .agg.fact, na.rm = na.rm)
    colnames(df_fact) <- c("agg", col_fact)
  }

  # Merge only the frames that were actually built (see .agg.subgroups for the
  # rationale - avoids the 'y' artifact-column collision).
  parts <- Filter(is.data.frame, list(agg_bor, df_mean, df_w_mean,
                                      df_sum, df_min, df_max, df_fact))
  df_add <- Reduce(function(a, b) merge(a, b), parts)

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

  if (any(!is.na(col_mean))) {
    df_mean <- aggregate.data.frame(x[, col_mean], by = list(agg = x[, agg_fact]), FUN = .mean_na, na.rm = na.rm)
    colnames(df_mean) <- c("agg", col_mean)
  }

  if (any(!is.na(col_weighted_mean))) {
    df_w_mean <- .agg_weighted_means(x, agg_fact, col_weighted_mean, weights, na.rm)
  }

  if (any(!is.na(col_sum))) {
    df_sum <- aggregate.data.frame(x[, col_sum], by = list(agg = x[, agg_fact]),
                                   FUN = .sum_na, na.rm = na.rm)
    colnames(df_sum) <- c("agg", col_sum)
  }

  if (any(!is.na(col_min))) {
    df_min <- aggregate.data.frame(x[, col_min],
                                   by = list(agg = x[, agg_fact]),
                                   FUN = .min_na, na.rm = na.rm)
    colnames(df_min) <- c("agg", col_min)
  }

  if (any(!is.na(col_max))) {
    df_max <- aggregate.data.frame(x[, col_max],
                                   by = list(agg = x[, agg_fact]),
                                   FUN = .max_na, na.rm = na.rm)
    colnames(df_max) <- c("agg", col_max)
  }

  if (any(!is.na(col_fact))) {
    df_fact <- aggregate.data.frame(x[, col_fact],
                                    by = list(agg = x[, agg_fact]),
                                    FUN = .agg.fact, na.rm = na.rm)
    colnames(df_fact) <- c("agg", col_fact)
  }

  # Merge only the frames that were actually built (see .agg.subgroups for the
  # rationale - avoids the 'y' artifact-column collision).
  parts <- Filter(is.data.frame, list(agg_bor, df_mean, df_w_mean,
                                      df_sum, df_min, df_max, df_fact))
  df_add <- Reduce(function(a, b) merge(a, b), parts)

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
  bad_se <- !is.finite(x$se) | x$se <= 0
  if (any(bad_se)) {
    warning(sprintf(
      "aggregate_df: dropped %d effect size(s) with a non-positive/non-finite SE from a subgroup cluster before inverse-variance combination.",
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
  bad_se <- !is.finite(x$se) | x$se <= 0
  if (any(bad_se)) {
    warning(sprintf(
      "aggregate_df: dropped %d effect size(s) with a non-positive/non-finite SE from an outcome cluster before combination.",
      sum(bad_se)), call. = FALSE)
    x <- x[!bad_se, , drop = FALSE]
  }
  if (nrow(x) == 0) {
    return(data.frame(es = NA_real_, se = NA_real_, row_index = row_index))
  }

  lower <- if (nrow(x) > 1L) -1 / (nrow(x) - 1L) else -1
  if (!is.numeric(cor_unit) || length(cor_unit) != 1L || !is.finite(cor_unit) ||
      cor_unit < lower || cor_unit > 1) {
    warning(sprintf("aggregate_df: the outcome correlation must be finite and between %g and 1 for %d retained outcomes; that cluster is returned as NA.",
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
  bad_se <- !is.finite(x[, "se"]) | x[, "se"] <= 0
  if (any(bad_se)) {
    warning(sprintf(
      "aggregate_df: dropped %d effect size(s) with a non-positive/non-finite SE from a time cluster before GLS combination.",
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
