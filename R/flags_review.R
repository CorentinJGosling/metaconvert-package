# The two functions that read the flags for a person: review_flags() turns the flags of a data set
# into a list of rows to open, in order, and compare_sources() sets side by side the values that
# several sources (the meta-analyses of an umbrella review) give for one trial and one outcome.
# Neither changes an estimate, an SE or a flag.

# The messages of one cell of a flags column. They are joined by "; ", which no message holds, and
# each starts with its severity.
.split_flags <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  out <- strsplit(x, ";\\s+(?=\\[(INVALID|UNUSUAL|DISCORDANT|INFO)\\])", perl = TRUE)
  lapply(out, function(m) {
    # a column pasted together by hand can leave separators alone
    m <- gsub("^[;[:space:]]+|[;[:space:]]+$", "", m)
    unique(m[nzchar(m)])
  })
}

# The short name of a message: its words up to the first value, without the columns and rows it names,
# so that the same check on two rows has one name
.flag_name <- function(msg) {
  s0 <- sub("^\\[[A-Z]+\\]\\s*", "", msg)
  s <- sub("\\s+shared with .*$", "", s0)
  s <- gsub("\\s+(for|in|of)\\s+(the (instrument|rows|column)\\s+)?'[^']*'", "", s)
  s <- sub("^('[^']*'\\s*=\\s*[-0-9.e+]+,?\\s*(and\\s+)?)+", "An entered value ", s)
  s <- sub("\\s*(:|\\(| - | = |, |\\. |; ).*$", "", s)
  s <- gsub("'", "", s)
  s <- gsub("\\s+", " ", trimws(sub("\\s+(for|in|of|with|N=[0-9]+)( .*)?$", "", s)))
  whole <- c(
    "Sign of an entered value" = "^Sign of '",
    "Difference that the means do not give" = "^'md_change' = .* differs from |^'ancova_md' = .* is not an adjusted",
    "Group of a single participant" = "^'?(n_exp|n_nexp)'? = 1:",
    "Duplicate study_id" = "^Duplicate study_id ",
    "Baseline imbalance" = "standardi[sz]ed baseline imbalance",
    "Ratio of the SDs at baseline and at the end point" = "^'?mean_[a-z_]+'?/'?mean_[a-z_]+'? over ",
    "Group sizes that the SDs and SEs do not give" = "^SDs and SEs of smaller groups",
    "Group sizes that the proportions do not give" = "^Proportions of smaller groups",
    "SD of the change too large" = "^SD of the change too large",
    "Same means at the end point and for the change" = "^Same means at the end point",
    "Entered SMD of another analysis" = "^Entered SMD of another analysis",
    "Entered SMDs of another convention" = "^Entered SMDs of another convention",
    "Entered mean difference of another analysis" = "^Entered mean difference of another analysis",
    "Entered mean differences of another convention" = "^Entered mean differences of another convention",
    "Ratio of the other reference category" = "^Ratio that is the inverse",
    "Study in another unit" = "^Study in another unit")
  for (k in names(whole)) s[grepl(whole[[k]], s0)] <- k
  empty <- !nzchar(s)
  s[empty] <- substr(s0[empty], 1, 60)
  s
}

# What a message is about. Two alerts of one kind often have one cause (an SD typed wrong moves the
# effect of every method that reads it); alerts of two kinds are two reasons to open the report.
.flag_kind <- function(name) {
  kinds <- c(
    "size" = "^Group sizes that",
    "copied" = "^Identical|copied into|^Baseline SD (repeated|copied)|reported by two|same cohort|^Duplicate|^Same means",
    "direction" = "^Sign |^Direction (outlier|conflict)|opposite|declared direction|other reference category",
    "methods" = paste0("^Direction disagreement|CI overlap|^High dispersion|difference between two|min-max difference|",
                       "^Precision disagreement|differ beyond chance|^Mean change differs|^Change statistic|",
                       "^Pre-post correlation|not attainable|^Within-group|^Difference that the means|^Entered (SMD|mean difference)"),
    "interval" = "\\bSE\\b|\\bCI\\b|^Interval|standard error",
    "dispersion" = "\\bSDs?\\b|^Range|quantile|^Mean outside|^Baseline imbalance",
    "size" = "sample size|group size|single participant|^n_|[Pp]roportion|count|^Zero cell|2x2",
    "effect" = "^ES outlier|^Large |^Out-of-range|^Study in another unit")
  out <- rep("other", length(name))
  # two of them can be of one kind: they are read by their rank
  for (k in rev(seq_along(kinds))) out[grepl(kinds[[k]], name, perl = TRUE)] <- names(kinds)[k]
  out
}

#' List the rows to check, from the flags of a data set
#'
#' `summary()` gives the flags row by row. `review_flags()` turns them into a list to work through:
#' one line per row (or per study) to open, the most suspect first, and one line for a finding that
#' concerns a large part of a meta-analysis at once.
#'
#' @param x The object returned by [convert_df()], or its [summary()].
#' @param pool Names of the columns that define a meta-analysis (such as `"outcome"`). By default, the
#'   `flag_group` of the object, and the whole data set without it. A `summary()` does not keep
#'   `flag_group`: name the columns again.
#' @param by `"row"` (the default) gives one line per row, `"study"` one line per `study_id`, for a
#'   report that is opened once for all its rows.
#' @param min_rows,min_share A finding on at least `min_rows` rows and `min_share` of the rows of a
#'   meta-analysis is given once, on a line of its own.
#' @param notes If `TRUE`, the notes (`[INFO]`) follow the alerts, each said once with the number of rows
#'   it concerns.
#' @param ... Arguments of [summary()] (such as `flag_options`) when `x` is the object returned by
#'   [convert_df()].
#'
#' @details
#' The alerts are the flags `[INVALID]`, `[DISCORDANT]` and `[UNUSUAL]`.
#'
#' Order of the rows: each alert has a kind: a copied row, a direction, methods of the row that disagree, an
#' interval, a dispersion, a size or a count, an effect. Two alerts of one kind often have one cause,
#' while alerts of two kinds are two reasons to open the report. The lines of `scope` `"meta-analysis"`
#' come first, then the rows by their number of kinds. Among rows with as many kinds, those with an
#' impossible value (`[INVALID]`) come first, then those with more findings.
#'
#' In 713 forest plots of 234 published meta-analyses checked against the trials, 9 lines of scope
#' `"meta-analysis"` in 10 held a wrong value, as did 3 rows in 4 with alerts of two kinds or more or
#' with an impossible value, and 4 in 10 with alerts of one kind. The figures were close in a second
#' data set, of comparisons extracted from trials (2 in 3, 3 in 4 and 4 in 10).
#'
#' A finding on a large part of a meta-analysis has most often one cause, such as an SE taken for an
#' SD throughout a figure, or a formula of the review. Its line names the rows. These rows have a line
#' of their own only when they have another alert.
#'
#' A row without alert is not a correct row. In the same forest plots, 6 wrong values in 10 had none.
#'
#' @return A data frame with one line per item: `order`; `scope` (`"meta-analysis"`, `"row"`, `"study"` or
#'   `"note"`); `pool`; `rows` (the numbers of the rows of the data, 20 at most); `study_id`; `n_rows`; `n_kinds`
#'   and `kinds`; `checks` (the short names of the findings); `message` (the flags in full, for a line that
#'   gathers several rows the one of the first row).
#' @seealso [summary.metaConvert()] for the meaning of each flag and [compare_sources()] for the same trial
#'   in several meta-analyses.
#' @export review_flags
#' @examples
#' dat <- data.frame(
#'   study_id = paste("Study", 1:6), n_exp = 30, n_nexp = 30,
#'   mean_exp = c(12.1, 13.4, 11.8, 12.6, 14.0, 12.9), mean_sd_exp = c(4.1, 4.4, 3.9, 0.8, 4.2, 4.0),
#'   mean_nexp = c(14.2, 14.9, 13.1, 14.4, 15.8, 14.1), mean_sd_nexp = c(4.3, 4.0, 4.1, 0.7, 4.5, 4.2)
#' )
#' res <- convert_df(dat, measure = "g", verbose = FALSE)
#' review_flags(res)[, c("order", "study_id", "n_kinds", "checks")]
review_flags <- function(x, pool = NULL, by = c("row", "study"), min_rows = 3, min_share = 0.4,
                         notes = FALSE, ...) {
  by <- match.arg(by)
  one_num <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v)
  if (!one_num(min_rows) || min_rows < 2) stop("'min_rows' must be a single number, 2 or more.", call. = FALSE)
  if (!one_num(min_share) || min_share <= 0 || min_share > 1) {
    stop("'min_share' must be a single number above 0 and at most 1.", call. = FALSE)
  }
  if (!is.logical(notes) || length(notes) != 1L || is.na(notes)) stop("'notes' must be TRUE or FALSE.", call. = FALSE)
  if (inherits(x, "metaConvert")) {
    if (is.null(pool)) {
      pool <- list(...)$flag_options$flag_group
      if (is.null(pool)) pool <- attr(x, "flag_options")$flag_group
    }
    x <- suppressMessages(summary(x, ...))
  } else if (!is.data.frame(x)) {
    stop("'x' must be the object returned by convert_df(), or its summary().", call. = FALSE)
  }
  cols <- intersect(c("flags", "flags_crude", "flags_adjusted"), names(x))
  if (!length(cols)) stop("'x' has no column of flags: call summary() with flags = TRUE.", call. = FALSE)
  if (length(absent <- setdiff(pool, names(x)))) {
    stop("'pool' names ", if (length(absent) > 1) "columns" else "a column", " that the data do not have: ",
         paste0("'", absent, "'", collapse = ", "), ".", call. = FALSE)
  }

  n <- nrow(x)
  id <- if ("row_id" %in% names(x)) x$row_id else seq_len(n)
  study <- if ("study_id" %in% names(x)) as.character(x$study_id) else as.character(id)
  key <- if (length(pool)) do.call(paste, c(lapply(x[pool], function(v) trimws(as.character(v))), sep = " | ")) else rep("", n)

  msgs <- Reduce(function(a, b) Map(c, a, b), lapply(cols, function(cc) .split_flags(x[[cc]])))
  msgs <- lapply(msgs, unique)
  fl <- data.frame(i = rep(seq_len(n), lengths(msgs)), msg = as.character(unlist(msgs)), stringsAsFactors = FALSE)
  fl$name <- .flag_name(fl$msg)
  fl$kind <- .flag_kind(fl$name)
  fl$note <- startsWith(fl$msg, "[INFO]")
  A <- fl[!fl$note, , drop = FALSE]

  one <- function(v, sep = ", ", most = 20L) {
    v <- unique(as.character(v))
    paste0(paste(v[seq_len(min(length(v), most))], collapse = sep),
           if (length(v) > most) paste0(" and ", length(v) - most, " others") else "")
  }
  line <- function(d, scope) {
    i <- unique(d$i)
    data.frame(order = NA_integer_, scope = scope, pool = one(key[i]), rows = one(id[i]), study_id = one(study[i]),
               n_rows = length(i), n_kinds = length(unique(d$kind)), kinds = one(d$kind), checks = one(d$name),
               message = if (scope %in% c("meta-analysis", "note")) d$msg[1] else one(d$msg, "; ", most = Inf),
               stringsAsFactors = FALSE)
  }

  # a finding on a large part of a pool, once
  out <- list()
  if (nrow(A)) {
    size <- stats::ave(seq_len(n), key, FUN = length)
    g <- paste(key[A$i], A$name, sep = "\r")
    hit <- stats::ave(A$i, g, FUN = function(v) length(unique(v)))
    big <- hit >= min_rows & hit >= min_share * size[A$i]
    out <- lapply(unique(g[big]), function(k) line(A[g == k, , drop = FALSE], "meta-analysis"))
    if (length(out)) out <- out[order(-vapply(out, function(d) d$n_rows, 0L))]
    A <- A[!big, , drop = FALSE]
  }
  if (nrow(A)) {
    u <- if (by == "row") A$i else match(study[A$i], unique(study))
    L <- lapply(split(A, u), line, scope = by)
    worst <- vapply(L, function(d) if (grepl("[INVALID]", d$message, fixed = TRUE)) 0 else 1, 0)
    n_checks <- vapply(split(A$name, u), function(v) length(unique(v)), 0L)
    out <- c(out, L[order(-vapply(L, function(d) d$n_kinds, 0L), worst, -n_checks, as.numeric(names(L)))])
  }
  if (notes && any(fl$note)) {
    N <- fl[fl$note, , drop = FALSE]
    L <- lapply(split(N, factor(N$name, unique(N$name))), line, scope = "note")
    out <- c(out, L[order(-vapply(L, function(d) d$n_rows, 0L))])
  }
  res <- if (length(out)) do.call(rbind, unname(out)) else line(fl[0, ], "row")[0, ]
  res$order <- seq_len(nrow(res))
  rownames(res) <- NULL
  res
}

#' Compare the values several sources give for one trial
#'
#' An umbrella review, or a living database, holds the same trial several times: in each
#' meta-analysis that included it. The values should agree, whatever their size, so this comparison
#' finds errors that no check inside one meta-analysis can see. `compare_sources()` lists the trials
#' and outcomes whose values are too far apart, or opposite.
#'
#' @param x A data frame with one row per value, such as a [summary()] of [convert_df()].
#' @param trial,outcome,source Names of the columns that hold the trial, the outcome and the source
#'   (the meta-analysis the value comes from).
#' @param intervention Name of the column that holds the intervention or the comparison (optional).
#' @param instrument Name of the column that holds the instrument (optional). Two values measured with
#'   different instruments are then not compared. A blank instrument is compared with all.
#' @param es,se Names of the columns that hold the effect and its standard error. The effects must be on
#'   one additive scale (an SMD, a log odds ratio) and one direction (positive always favours the same
#'   group).
#' @param min_gap,min_z A value is reported when the closest value of another source is at least `min_gap`
#'   away, and `min_z` standard errors away.
#' @param mirror_min,mirror_tol,mirror_se A value of at least `mirror_min` in absolute value is the mirror
#'   of another when their sum is at most `mirror_tol` and their standard errors differ by at most
#'   `mirror_se` (a proportion), while no other source gives a value of its own sign and size.
#' @param all If `TRUE`, the trials and outcomes in agreement are listed too.
#'
#' @details
#' The values of one trial come from the same participants, so chance explains little of their
#' differences. The standard error of a gap is the quadratic mean of those of the two values.
#'
#' Two sources can differ for a good reason: another instrument (give `instrument`), another time
#' point, another control group, a change against an end point. In one umbrella review (359 pairs of a
#' trial and an outcome shared by two meta-analyses or more), 76 pairs were reported, and an error in one
#' of the sources, or in their extraction, was behind 27 of them. It was behind 6 mirrors in 10. In
#' simulations on the same data, a reversed sign was seen in 65% of the cases and an SE entered as an SD
#' in 80%.
#'
#' With two sources, both values are reported because nothing says which is wrong. With three or more,
#' the one that no other source gives is.
#'
#' @return A data frame with one line per trial and outcome, the largest gaps first: the columns that
#'   identify the trial, the outcome (and the intervention); `n_sources` and `n_values`; `finding` (`"mirror"`,
#'   `"gap"`, `"mirror and gap"`, or `""`); `to_check` (the sources whose value is reported); `largest_gap`; `values`
#'   (all of them side by side, with their SE and instrument) and `rows` (the rows of `x` reported).
#' @seealso [review_flags()], and [compare_df()] for two extractions of the same data.
#' @export compare_sources
#' @examples
#' dat <- data.frame(
#'   trial = "Trial A", outcome = "anxiety", review = c("Review 1", "Review 2", "Review 3"),
#'   g = c(0.42, -0.42, 0.45), g_se = c(0.21, 0.21, 0.22)
#' )
#' compare_sources(dat, trial = "trial", outcome = "outcome", source = "review", es = "g", se = "g_se")
compare_sources <- function(x, trial, outcome, source, intervention = NULL, instrument = NULL,
                            es = "es_crude", se = "se_crude", min_gap = 0.5, min_z = 1.5, mirror_min = 0.2,
                            mirror_tol = 0.06, mirror_se = 0.2, all = FALSE) {
  if (!is.data.frame(x)) stop("'x' must be a data frame.", call. = FALSE)
  args <- list(trial = trial, outcome = outcome, source = source, intervention = intervention,
               instrument = instrument, es = es, se = se)
  for (a in names(args)) {
    v <- args[[a]]
    if (is.null(v) && a %in% c("intervention", "instrument")) next
    if (!is.character(v) || length(v) != 1L || is.na(v)) stop("'", a, "' must be the name of one column.", call. = FALSE)
    if (!v %in% names(x)) stop("'", a, "': the data have no column '", v, "'.", call. = FALSE)
  }
  lims <- list(min_gap = min_gap, min_z = min_z, mirror_min = mirror_min, mirror_tol = mirror_tol, mirror_se = mirror_se)
  for (a in names(lims)) {
    v <- lims[[a]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 0) stop("'", a, "' must be a single number, 0 or more.", call. = FALSE)
  }
  if (!is.logical(all) || length(all) != 1L || is.na(all)) stop("'all' must be TRUE or FALSE.", call. = FALSE)
  txt <- function(v) {
    v <- trimws(as.character(v))
    ifelse(is.na(v), "", v)
  }
  y <- suppressWarnings(as.numeric(as.character(x[[es]])))
  s <- suppressWarnings(as.numeric(as.character(x[[se]])))
  src <- txt(x[[source]])
  ins <- if (is.null(instrument)) rep("", nrow(x)) else tolower(txt(x[[instrument]]))
  by <- c(trial, intervention, outcome)
  key <- do.call(paste, c(lapply(x[by], function(v) tolower(txt(v))), sep = "\r"))
  ok <- is.finite(y) & is.finite(s) & s > 0 & nzchar(src) & nzchar(txt(x[[trial]])) & nzchar(txt(x[[outcome]]))
  out <- list()
  for (g in split(which(ok), factor(key[ok], unique(key[ok])))) {
    if (length(unique(src[g])) < 2L) next
    far <- mirror <- logical(length(g))
    gap <- rep(NA_real_, length(g))
    for (h in seq_along(g)) {
      i <- g[h]
      o <- g[src[g] != src[i] & (ins[g] == ins[i] | !nzchar(ins[g]) | !nzchar(ins[i]))]
      if (!length(o)) next
      d <- abs(y[o] - y[i])
      near <- which.min(d)
      gap[h] <- max(d)
      far[h] <- d[near] >= min_gap && d[near] >= min_z * sqrt((s[i]^2 + s[o[near]]^2) / 2)
      mirror[h] <- abs(y[i]) >= mirror_min && !any(d <= mirror_tol) &&
        any(abs(y[o] + y[i]) <= mirror_tol & abs(s[o] - s[i]) <= mirror_se * s[i])
    }
    if (all(is.na(gap))) next
    hit <- far | mirror
    if (!any(hit) && !isTRUE(all)) next
    val <- paste0(src[g], ": ", format(round(y[g], 2), nsmall = 2, trim = TRUE), " (SE ", format(round(s[g], 2), nsmall = 2, trim = TRUE),
                  if (is.null(instrument)) "" else ifelse(nzchar(ins[g]), paste0(", ", txt(x[[instrument]])[g]), ""), ")")
    # two sources that mirror each other when a third gives one of the values: only the other is named
    out[[length(out) + 1L]] <- data.frame(
      x[g[1], by, drop = FALSE], n_sources = length(unique(src[g])), n_values = length(g),
      finding = paste(c("mirror"[any(mirror)], "gap"[any(far & !mirror)]), collapse = " and "),
      to_check = paste(unique(src[g][hit]), collapse = ", "), largest_gap = round(max(gap, na.rm = TRUE), 3),
      values = paste(val, collapse = " | "), rows = paste(g[hit], collapse = ", "), stringsAsFactors = FALSE,
      check.names = FALSE)
  }
  if (!length(out)) {
    res <- data.frame(x[0, by, drop = FALSE], n_sources = integer(0), n_values = integer(0), finding = character(0),
                      to_check = character(0), largest_gap = numeric(0), values = character(0), rows = character(0),
                      check.names = FALSE)
    return(res)
  }
  res <- do.call(rbind, out)
  res <- res[order(!nzchar(res$finding), -res$largest_gap), , drop = FALSE]
  rownames(res) <- NULL
  res
}
