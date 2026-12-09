#' Flag the differences between two data frames
#'
#' Compares two datasets extracted independently by two reviewers during a
#' systematic review and returns the rows that differ.
#'
#' @param df_extractor_1 First dataset. Its differences with the second are shown in green
#' @param df_extractor_2 Second dataset. Its differences with the first are shown in red
#' @param tolerance Numeric differences within this tolerance are not flagged (default 0,
#'   every difference is flagged). It does not apply to categorical columns
#' @param tolerance_type How `tolerance` is applied. With `"ratio"` (the default) it is
#'   relative to the value, and with `"difference"` it is an absolute difference
#' @param output Type of object returned (see the Value section), `"html"` (the default),
#'   `"html2"`, `"wide"`, `"long"` or `"xlsx"`
#' @param file_name Name of the Excel file created when `output = "xlsx"` (default
#'   `"comparison.xlsx"`)
#' @param overwrite If `TRUE`, an Excel file of the same name that already exists is replaced
#'   when `output = "xlsx"`. By default it is not, and the function stops with an error that
#'   names the file
#' @param ordering_columns Names of the columns that identify each row (for example the
#'   author and the year), with no missing value. The rows of the two datasets are matched
#'   on them, and without them (the default) the rows are compared in their order
#'
#' @details
#' `compare_df()` wraps several functions of the compareDF package
#'
#' @return
#' The rows that differ between the two datasets (identical rows are removed), in the form
#' set by `output`
#'
#' | `output` | Returns |
#' |---|---|
#' | `"html"` (the default) | An `htmlTable` object, a character string of html shown in the viewer pane. No file is written |
#' | `"html2"` | The same table through the RStudio viewer, useful only when `"html"` did not open the pane |
#' | `"wide"` | A wide data frame with one row per differing row, each compared column duplicated as `<column>_new` (the value in `df_extractor_1`) and `<column>_old` (the value in `df_extractor_2`) |
#' | `"long"` | A long data frame with two rows per differing row, one per extractor (named in `chng_type`), with the differing cells shown |
#' | `"xlsx"` | An Excel file, with a message giving its location. The function returns what `compareDF::create_output_table()` returns for that type, not the difference frame |
#'
#' When the two datasets agree, exactly or within `tolerance`, a message says so and an
#' empty `data.frame()` is returned invisibly.
#'
#' A dataset with a column named `rowname` or `ID_metaConvert` is refused because the
#' function creates columns of these names
#'
#' @md
#'
#' @export compare_df
#'
#' @references
#' Alex Joseph (2022). compareDF: Do a Git Style Diff of the Rows Between Two Dataframes with Similar Structure. R package version 2.3.3. https://CRAN.R-project.org/package=compareDF
#'
#' @examples
#' df.compare1 = df.compare1[order(df.compare1$author), ]
#' df.compare2 = df.compare2[order(df.compare2$year), ]
#'
#' compare_df(
#'   df_extractor_1 = df.compare1,
#'   df_extractor_2 = df.compare2,
#'   ordering_columns = c("author", "year")
#' )
compare_df <- function(df_extractor_1, df_extractor_2,
                       ordering_columns = NULL,
                       tolerance = 0,
                       tolerance_type = "ratio",
                       output = "html",
                       file_name = "comparison.xlsx",
                       overwrite = FALSE) {
  # An unrecognised value used to fall through every branch and fail later with
  # "object 'res' not found", which says nothing about the argument that caused it.
  # Each option is checked under its own name, case and surrounding spaces folded and a
  # factor read by its label (broad audit of 59f8bb0, hX-03 / hX-04): match.arg() refused
  # 'Wide' without naming the argument and took output = NULL as "wide", and tolerance or
  # tolerance_type of NA stopped on an internal error of R.
  output <- .validate_choice_argument(output, "output", c("wide", "long", "html", "html2", "xlsx"))
  tolerance_type <- .validate_choice_argument(tolerance_type, "tolerance_type",
                                              c("ratio", "difference"))
  tolerance <- .validate_number_argument(tolerance, "tolerance", lower = 0)
  # an existing Excel file is replaced only on request, and the check comes before the comparison
  # (tA-01 of the submission audit of 2.0.2)
  overwrite <- .validate_flag_argument(overwrite, "overwrite")
  if (output == "xlsx") {
    if (!grepl(".xlsx", file_name)) {
      file_name <- paste0(file_name, ".xlsx")
    }
    .refuse_existing_file(file_name, overwrite, "compare_df")
  }

  df_extractor_1 = data.frame(df_extractor_1)
  df_extractor_2 = data.frame(df_extractor_2)
  # Factor columns are compared by their values (labels): the row alignment below
  # copies each row into a frame of logical NAs, where a factor became its integer
  # code, so two sheets with different level sets were compared code by code: a real
  # 'depression' / 'sleep' difference was reported as identical, and two equal values
  # as different (audit 2026-11-02, G-10).
  .unfactor <- function(df) {
    df[] <- lapply(df, function(v) if (is.factor(v)) as.character(v) else v)
    df
  }
  df_extractor_1 <- .unfactor(df_extractor_1)
  df_extractor_2 <- .unfactor(df_extractor_2)


  cols_available = unique(append(names(df_extractor_1), names(df_extractor_2)))
  cols_retained = intersect(names(df_extractor_1), names(df_extractor_2))
  cols_unique = cols_available[!cols_available %in% cols_retained]
  if (length(cols_unique) > 0) {
    warning("The columns ", paste(cols_unique, collapse = ", "),
            " were removed from the comparison because they are in only one of the two datasets.",
            call. = FALSE)
  }

  # Two column names are created internally below ('rowname' for compareDF's row key,
  # 'ID_metaConvert' for a multi-column ordering key). A user column with either name
  # was overwritten without notice, so a difference in it was invisible -- and
  # 'rowname' is what tibble::rownames_to_column() produces by default (audit
  # 2026-09-13, P2-6).
  .reserved <- intersect(c("rowname", "ID_metaConvert"),
                         union(names(df_extractor_1), names(df_extractor_2)))
  if (length(.reserved)) {
    stop("Column name(s) ", paste0("'", .reserved, "'", collapse = ", "),
         " are reserved by compare_df(); rename them in both sheets before comparing.",
         call. = FALSE)
  }

  if (!is.null(ordering_columns)) {
    if (!all(ordering_columns %in% cols_retained)) {
      stop("The ordering columns should be present in the two datasets")
    }
    # A missing key never matches itself (`NA == x` is never TRUE), so a row whose key
    # is NA in both sheets was blanked on both sides and its other cells never met:
    # a 2.5-vs-99 difference on such a row returned 0 rows (audit 2026-09-13, P2-4).
    # Refused like a duplicated key, for the same reason: the loss is invisible. Read on
    # the columns the user named, before several of them are pasted into one key, which
    # is never NA ("NA_2000"): with two ordering columns the check could not fire (audit
    # 2026-11-15, jD-06).
    for (.d in list(df_extractor_1, df_extractor_2)) {
      .na_key <- which(rowSums(is.na(.d[, ordering_columns, drop = FALSE])) > 0)
      if (length(.na_key)) {
        stop("'ordering_columns' must not contain missing values, but row(s) ",
             paste(utils::head(.na_key, 5), collapse = ", "),
             if (length(.na_key) > 5) paste0(" (and ", length(.na_key) - 5L, " more)") else "",
             " have an NA key. Fill the key, or drop ordering_columns to compare the ",
             "sheets in their given row order.", call. = FALSE)
      }
    }
    if (length(ordering_columns) > 1) {

      create_unique_id <- function(df, columns) {
        do.call(paste, c(df[, columns, drop = FALSE], sep = "_"))
      }

      df_extractor_1$ID_metaConvert <- create_unique_id(df_extractor_1, ordering_columns)
      df_extractor_2$ID_metaConvert <- create_unique_id(df_extractor_2, ordering_columns)

      ordering_columns = "ID_metaConvert"
      cols_retained = append(cols_retained, ordering_columns)

    }
  }



  if (!is.null(ordering_columns)) {
    # The alignment below matches each dataset's rows to a shared, DE-DUPLICATED list of
    # key values and assigns them one at a time. A key that repeats therefore selects
    # several rows for a single destination: base R assigns the first, warns
    # "replacement element 1 has 2 rows to replace 1 row", and the other rows are
    # silently dropped from the comparison. The warning is opaque and the data loss is
    # invisible, so the ambiguity is refused here instead. ordering_columns exists to
    # line the two sheets up row for row, which a non-unique key cannot do.
    for (.d in list(df_extractor_1, df_extractor_2)) {
      # a missing key is refused above, on the columns the user named
      .k <- if (length(ordering_columns) > 1) {
        do.call(paste, c(.d[, ordering_columns, drop = FALSE], sep = "_"))
      } else .d[, ordering_columns]
      .dup <- unique(.k[duplicated(.k)])
      if (length(.dup)) {
        stop("'ordering_columns' must identify each row uniquely, but ",
             paste0("'", utils::head(.dup, 5), "'", collapse = ", "),
             if (length(.dup) > 5) paste0(" (and ", length(.dup) - 5L, " more)") else "",
             " occur more than once. Add a column that distinguishes them, or drop ",
             "ordering_columns to compare the sheets in their given row order.",
             call. = FALSE)
      }
    }
    df_extractor_1 = suppressWarnings(df_extractor_1[order(df_extractor_1[, ordering_columns]), cols_retained])
    df_extractor_2 = suppressWarnings(df_extractor_2[order(df_extractor_2[, ordering_columns]), cols_retained])

    combined_values <- unique(c(df_extractor_1[, ordering_columns], df_extractor_2[, ordering_columns]))
    combined_values <- combined_values[order(combined_values)]

    insert_blank_rows <- function(df, combined_values, ordering_columns) {
      new_df <- data.frame(matrix(ncol = ncol(df), nrow = length(combined_values)))
      colnames(new_df) <- colnames(df)

      for (i in seq_along(combined_values)) {
        match_row <- which(df[, ordering_columns] == combined_values[i])
        if (length(match_row) > 0) {
          new_df[i, ] <- df[match_row, ]
        }
      }

      return(new_df)
    }

    # Apply the function to both dataframes
    df_extractor_1 <- insert_blank_rows(df_extractor_1, combined_values, ordering_columns)
    df_extractor_2 <- insert_blank_rows(df_extractor_2, combined_values, ordering_columns)
    df_extractor_1$rowname <- 1:nrow(df_extractor_1)
    df_extractor_2$rowname <- 1:nrow(df_extractor_2)

    } else {
    df_extractor_1 = df_extractor_1[, cols_retained]
    df_extractor_2 = df_extractor_2[, cols_retained]
    df_extractor_1$rowname <- 1:nrow(df_extractor_1)
    df_extractor_2$rowname <- 1:nrow(df_extractor_2)
    }


  # compareDF raises an ERROR when the two frames agree (or agree within the
  # tolerance), which is the success case of double data extraction: the documented
  # return value is a frame of the differing rows, i.e. zero rows, not an abort
  # (AUDIT-2026-09-07).
  comp <- tryCatch(
    suppressMessages(compareDF::compare_df(
      df_new = df_extractor_1,
      df_old = df_extractor_2,
      group_col = "rowname",
      exclude = NULL,
      tolerance = tolerance,
      tolerance_type = tolerance_type,
      stop_on_error = TRUE,
      change_markers = c("df_extractor_1", "df_extractor_2", "="),
      round_output_to = 3
    )),
    error = function(e) {
      # compareDF has two "nothing differs" conditions: "are the same" when the frames
      # are identical, and "similar after reordering" when no cell differs but the
      # frames are not identical() -- a numeric column typed as text by one
      # extractor's spreadsheet, or a factor from stringsAsFactors = TRUE. Both are
      # the documented agree case (audit 2026-09-13, P2-5).
      if (grepl("are the same", conditionMessage(e), fixed = TRUE) ||
          grepl("similar after reordering", conditionMessage(e), fixed = TRUE)) NULL else stop(e)
    }
  )
  if (is.null(comp)) {
    message("The two data frames are identical",
            if (tolerance > 0) " (within the requested tolerance)" else "",
            ": no discrepancy to report.")
    return(invisible(data.frame()))
  }

  if (output == "long") {
    res <- comp$comparison_df[order(as.numeric(as.character(comp$comparison_df$rowname))), ]
  } else if (output == "wide") {
    res <- compareDF::create_wide_output(comp)
    res <- res[order(as.numeric(as.character(res$rowname))), ]
  } else if (output == "html") {
    res <- suppressMessages(compareDF::create_output_table(comp, output_type = "html", limit = 5000))
  } else if (output == "html2") {
    # view_html() drives the RStudio viewer pane; outside RStudio getOption("viewer")
    # is NULL and calling it raises "attempt to apply non-function".
    if (is.null(getOption("viewer"))) {
      stop("output = 'html2' needs the RStudio viewer pane; use output = 'html' instead.",
           call. = FALSE)
    }
    res <- suppressMessages(compareDF::view_html(comp))
  } else if (output == "xlsx") {
    message("File generated at '", .shown_path(file_name), "'")
    res <- compareDF::create_output_table(comp,
      output_type = "xlsx",
      file_name = file_name, limit = 5000
    )
  }
  return(res)
}
